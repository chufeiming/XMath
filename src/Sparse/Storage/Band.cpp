/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Band.cpp
 *  模块:   sparse（L4 稀疏与图） / storage（带状存储）
 *  职责:   带状矩阵的分配、释放、逐元素读写与结构校验
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 带状是"对角线寻址"，不是"行主序的稠密子集"**：元素 `(i,j)` 落在第
 *      `i - j + upper` 条对角线上，地址是 `data[(i - j + upper) * ld + j]`
 *      （08 篇 §2.2）⇒ 同一条对角线上的元素在缓冲里**连续**（列下标 j 递增），
 *      相邻两条对角线之间相隔 `ld` 个 double。
 *
 *      **R2 `ld` 由库计算，不接受调用方给定**：寻址公式里的列下标最大到
 *      `cols - 1` ⇒ 元素最大下标 = `(lower + upper) * ld + (cols - 1)`，而缓冲
 *      长度 = `(lower + upper + 1) * ld` ⇒ **必须 `ld >= cols`** 才不越界、也不与
 *      下一条对角线重叠 ⇒ 契约收紧为 `ld >= max(cols, lower + upper + 1)`
 *      （08 篇 §2.2 订正，负责人裁定）。
 *
 *      **R3 读带外写 0、写带外报错**：读路径上"结构里没有这个元"是**结构性事实**
 *      （值就是 0）⇒ 返回 0 且 XM_OK；写路径上"把值写进不存在的位置"**必然丢失**
 *      ⇒ 报 XM_BAD_PARAM 优于静默丢弃（22 篇 §3.1：失败不写出参）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、core/precision、sparse/formats
 *  导出:   XmSparse_BandAlloc、XmSparse_BandFree、XmSparse_BandGet、
 *          XmSparse_BandSet、XmSparse_ValidateBand
 *  不变量: ① 成功后 ld == max(cols, lower + upper + 1)；② 带外元素读出恒为 0；
 *          ③ 失败路径不写任何出参；④ 带内数据不含 NaN（±Inf 允许）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7 波次 W-D：L4 带状存储第一版）
 *============================================================================*/
#include "XMath/Core/Precision.h"
#include "XMath/Sparse/Formats.h"

#include "Sparse/Internal/XmI_Sparse.h"

#include <cstring>

namespace {

/// 对角线条数（`lower + upper + 1`），带溢出保护
/// @note 成功写 *diags；带宽之和溢出 ⇒ XM_BAD_PARAM（截断的条数会让缓冲算小 ⇒ 越界写）
XmStatus BandDiagCount(int64_t lower, int64_t upper, int64_t* diags)
{
    if ((lower < 0) || (upper < 0)) {
        return XM_BAD_PARAM;
    }
    if (lower > (INT64_MAX - upper - 1)) {
        return XM_BAD_PARAM;
    }
    *diags = lower + upper + 1;
    return XM_OK;
}

/// 行跨度的**契约下界**（= max(cols, lower + upper + 1)）
/// @note 元素最大下标 = (lower + upper) * ld + (cols - 1)，缓冲长度 =
///       (lower + upper + 1) * ld ⇒ 须 ld >= cols 才不越界、不与下一条对角线重叠。
int64_t BandLdMin(int64_t cols, int64_t diags)
{
    return (cols > diags) ? cols : diags;
}

/// 带状缓冲的**元素个数**（可寻址长度）；矩阵无元素时为 0
/// @note 成功写 *len；维度非法 / 行跨度不足 / 长度溢出 ⇒ XM_BAD_PARAM
XmStatus BandBufferLen(int64_t rows, int64_t cols, int64_t lower, int64_t upper, int64_t ld,
                        int64_t* len)
{
    int64_t diags = 0;
    const XmStatus st = BandDiagCount(lower, upper, &diags);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if ((rows <= 0) || (cols <= 0)) {
        *len = 0;   // 无矩阵元素 ⇒ 无可寻址长度（缓冲为空）
        return XM_OK;
    }
    if (ld < diags) {
        return XM_BAD_PARAM;   // 行跨度不足
    }
    if (ld > (INT64_MAX / diags)) {
        return XM_BAD_PARAM;   // 缓冲长度溢出
    }
    *len = diags * ld;
    return XM_OK;
}

/// 带状结构的**形状**检查（Get / Set 用；不做全量 NaN 扫描）
/// @note 只判"能不能安全寻址"：维度 / 带宽非负、行跨度够、缓冲存在性。
/// @note **内容**合法性（带内 NaN）由 `XmSparse_ValidateBand` 负责 ⇒ 逐元素访问
///       不必每次扫全带（那是 O(带面积) 的代价）。
XmStatus BandShapeOk(const XmSparseBand* b)
{
    if (b == nullptr) {
        return XM_BAD_PARAM;
    }
    if (b->structSize != sizeof(XmSparseBand)) {
        return XM_BAD_PARAM;
    }
    if ((b->rows < 0) || (b->cols < 0) || (b->lower < 0) || (b->upper < 0)) {
        return XM_BAD_PARAM;
    }
    int64_t diags = 0;
    const XmStatus st = BandDiagCount(b->lower, b->upper, &diags);
    if (!XM_SUCCEEDED(st)) {
        return XM_BAD_PARAM;
    }
    if (b->ld < BandLdMin(b->cols, diags)) {
        return XM_BAD_PARAM;   // 行跨度不足 ⇒ 寻址会越界
    }
    int64_t len = 0;
    const XmStatus lst = BandBufferLen(b->rows, b->cols, b->lower, b->upper, b->ld, &len);
    if (!XM_SUCCEEDED(lst)) {
        return XM_BAD_PARAM;
    }
    if ((len > 0) && (b->data == nullptr)) {
        return XM_BAD_PARAM;   // 有元素却无缓冲
    }
    return XM_OK;
}

} // namespace

// ── 公共入口 ─────────────────────────────────────────────────────────────────

XmStatus XmSparse_BandAlloc(XmSparseBand* out, int64_t rows, int64_t cols, int64_t lower,
                            int64_t upper)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((rows < 0) || (cols < 0) || (lower < 0) || (upper < 0)) {
        return XM_BAD_PARAM;
    }
    int64_t diags = 0;
    const XmStatus dst = BandDiagCount(lower, upper, &diags);
    if (!XM_SUCCEEDED(dst)) {
        return XM_BAD_PARAM;
    }
    const int64_t ld = BandLdMin(cols, diags);   // **行跨度由库计算**（R2）
    int64_t len = 0;
    const XmStatus lst = BandBufferLen(rows, cols, lower, upper, ld, &len);
    if (!XM_SUCCEEDED(lst)) {
        return XM_BAD_PARAM;
    }
    int64_t bytes = 0;
    const XmStatus bst = xm::sparse::CheckedBytes(len, 8, &bytes);
    if (!XM_SUCCEEDED(bst)) {
        return XM_BAD_PARAM;
    }
    void* raw = nullptr;
    const XmStatus ast = XmMem_Alloc(static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(ast)) {
        return XM_OOM;   // XmMem_Alloc 的唯一失败路径是 XM_OOM
    }
    if (bytes > 0) {
        std::memset(raw, 0, static_cast<size_t>(bytes));
    }
    XmSparseBand tmp = {};
    tmp.structSize = sizeof(XmSparseBand);
    tmp.rows       = rows;
    tmp.cols       = cols;
    tmp.lower      = lower;
    tmp.upper      = upper;
    tmp.ld         = ld;
    tmp.data       = static_cast<double*>(raw);
    tmp.dataOwned  = 1;
    *out = tmp;   // 事务性：成功前不改调用方的结构体
    return XM_OK;
}

void XmSparse_BandFree(XmSparseBand* b)
{
    if (b == nullptr) {
        return;
    }
    if ((b->dataOwned != 0) && (b->data != nullptr)) {
        XmMem_Free(b->data);
    }
    b->data      = nullptr;
    b->dataOwned = 0;
    b->ld        = 0;   // 输出字段清零 ⇒ 释放后的结构不再可寻址
}

XmStatus XmSparse_BandGet(const XmSparseBand* b, int64_t i, int64_t j, double* out)
{
    if ((b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = BandShapeOk(b);
    if (!XM_SUCCEEDED(st)) {
        return XM_BAD_PARAM;
    }
    if ((i < 0) || (i >= b->rows) || (j < 0) || (j >= b->cols)) {
        return XM_BAD_PARAM;   // 索引越界：**不写** *out（22 篇 §3.1）
    }
    const int64_t diag = i - j;   // 对角线号（0 为主对角线）
    if ((diag < -b->upper) || (diag > b->lower)) {
        *out = 0.0;   // 带外元素 = 结构性零（R3）
        return XM_OK;
    }
    const int64_t idx = ((diag + b->upper) * b->ld) + j;
    *out = b->data[idx];
    return XM_OK;
}

XmStatus XmSparse_BandSet(XmSparseBand* b, int64_t i, int64_t j, double value)
{
    if (b == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = BandShapeOk(b);
    if (!XM_SUCCEEDED(st)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(value)) {
        return XM_BAD_PARAM;   // NaN 判坏参数（03 篇 §5.1）；±Inf 允许
    }
    if ((i < 0) || (i >= b->rows) || (j < 0) || (j >= b->cols)) {
        return XM_BAD_PARAM;
    }
    const int64_t diag = i - j;
    if ((diag < -b->upper) || (diag > b->lower)) {
        return XM_BAD_PARAM;   // 带外元素无处可写 ⇒ 报坏参数（R3）
    }
    const int64_t idx = ((diag + b->upper) * b->ld) + j;
    b->data[idx] = value;
    return XM_OK;
}

XmStatus XmSparse_ValidateBand(const XmSparseBand* b)
{
    if (b == nullptr) {
        return XM_BAD_PARAM;
    }
    if (b->structSize != sizeof(XmSparseBand)) {
        return XM_BAD_PARAM;
    }
    if ((b->rows < 0) || (b->cols < 0) || (b->lower < 0) || (b->upper < 0)) {
        return XM_BAD_PARAM;
    }
    int64_t diags = 0;
    const XmStatus dst = BandDiagCount(b->lower, b->upper, &diags);
    if (!XM_SUCCEEDED(dst)) {
        return XM_BAD_PARAM;
    }
    if (b->ld < BandLdMin(b->cols, diags)) {
        return XM_BAD_PARAM;   // 行跨度不足（契约下界）
    }
    int64_t len = 0;
    const XmStatus lst = BandBufferLen(b->rows, b->cols, b->lower, b->upper, b->ld, &len);
    if (!XM_SUCCEEDED(lst)) {
        return XM_BAD_PARAM;
    }
    const bool hasBuffer = (b->data != nullptr);
    const bool needBuffer = (len > 0);
    if (hasBuffer != needBuffer) {
        return XM_BAD_PARAM;   // 缓冲存在性必须与缓冲长度**当且仅当**一致
    }
    if (xm::sparse::HasNaN(b->data, len)) {
        return XM_BAD_PARAM;   // NaN 判坏参数（03 篇 §5.1）；±Inf 允许
    }
    return XM_OK;
}
