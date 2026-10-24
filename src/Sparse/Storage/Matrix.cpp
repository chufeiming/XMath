/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Matrix.cpp
 *  模块:   sparse（L4 稀疏与图） / storage（稀疏矩阵与格式转换）
 *  职责:   CSR / CSC 的分配、释放、结构校验与互转
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 转换是纯函数、失败不半写**：源矩阵只读；目标矩阵在成功前保持调用方
 *      原值（08 篇 §5「事务性」）⇒ 容量不足返回 `XM_OVERFLOW` 并在需求数出参写
 *      需求（22 篇 §3.1），其余失败一律不写任何出参。实现上因此**先做完完整
 *      校验**（维度、格式、值状态、容量）**再动目标**。
 *
 *      **R2 转置用"计数 → 前缀和 → 散射"三趟**：这是 CSR ⇄ CSC 的标准做法
 *      （O(nnz) 时间、O(n) 额外空间）。散射时**外层下标递增**⇒ 目标每个内层
 *      段里的索引天然升序（`sorted = 1`）⇒ 目标结构唯一、可逐位复现。
 *
 *      **R3 "有值 / 仅结构"状态在转换中必须一致**：源 `values == NULL`（仅结构）
 *      时目标也必须为 NULL；源带值时目标必须已分配值数组。理由：转换若把"仅
 *      结构"悄悄变成"带零值"（或反之），目标的数值含义就漂了，而这种漂移在
 *      结构断言里是看不见的。
 *
 *      **R4 查询入口也必须「先算、后写」**：`XmSparse_ConvertAsk` 是**纯查询**
 *      （不分配），但它后面有一段**可能失败**的字节数估算（`TargetBytes` →
 *      `CheckedBytes` 的乘积溢出判 `XM_BAD_PARAM`）。公共头写明「`requiredNnz`
 *      失败时不写」（22 篇 §3.1：除 `XM_OVERFLOW` 写需求数外，其余失败一律不写）
 *      ⇒ ⇒ 两个出参**必须**排在**最后一个失败点之后**。此前实现先把
 *      `*requiredNnz` 写掉、再做可能失败的估算 ⇒ 失败路径已改写出参 ⇒ 与公共头
 *      的承诺相悖（**既有缺陷**，本波由 W-N4i 复核时发现、负责人订正）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、sparse/formats
 *  导出:   XmSparse_MatrixAlloc、XmSparse_MatrixAllocValues、XmSparse_MatrixFree、
 *          XmSparse_ValidateMatrix、XmSparse_ConvertAsk、XmSparse_Convert
 *  不变量: ① 转换成功后目标的索引段严格升序；② 转换前后的非零元位置逐位相同；
 *          ③ 失败时目标矩阵不被写入；④ 查询入口失败时**两个需求数出参都不写**
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 矩阵与格式转换）
 *      2026-10-25  rev2  `XmSparse_ConvertAsk` 失败路径订正：把**可能失败**的字节数
 *                        估算（`TargetBytes` → `CheckedBytes` 溢出判 `XM_BAD_PARAM`）
 *                        提到写调用方出参**之前** ⇒ 失败时 `requiredNnz` /
 *                        `requiredBytes` **一个字节都不写**（22 篇 §3.1；公共头本就
 *                        写明「失败时不写」⇒ 此前是**实现与承诺相悖**）。**公共面
 *                        零变更**（签名 / 稳定级 / 失败码集合均未动）⇒ 无 ABI 影响。
 *============================================================================*/
#include "XMath/Sparse/Formats.h"

#include "Sparse/Internal/XmI_Sparse.h"

#include <cstring>

namespace {

/// 目标侧的索引 + 值字节数（带溢出保护）
XmStatus TargetBytes(int64_t outerLen, int64_t innerLen, int64_t indexWidth, bool hasValues,
                      int64_t* bytes)
{
    int64_t total = 0;
    int64_t part  = 0;
    XmStatus st   = xm::sparse::CheckedBytes(outerLen, indexWidth, &part);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    total += part;
    st = xm::sparse::CheckedBytes(innerLen, indexWidth, &part);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    total += part;
    if (hasValues) {
        st = xm::sparse::CheckedBytes(innerLen, 8, &part);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        total += part;
    }
    *bytes = total;
    return XM_OK;
}

} // namespace

XmStatus XmSparse_MatrixAlloc(XmSparseMatrix* out, XmSparseKind kind, int64_t rows, int64_t cols,
                               int64_t capacityNnz, XmIndexType type)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((rows < 0) || (cols < 0) || (capacityNnz < 0)) {
        return XM_BAD_PARAM;
    }
    if (kind == XM_SPARSE_COO) {
        return XM_BAD_PARAM;      // COO 用 XmSparse_CooAlloc
    }
    if ((kind != XM_SPARSE_CSR) && (kind != XM_SPARSE_CSC)) {
        return XM_UNSUPPORTED;    // BAND / BSR 本批未实现
    }
    if ((type != XM_INDEX_I32) && (type != XM_INDEX_I64)) {
        return XM_BAD_PARAM;
    }

    const int64_t outerLen = (kind == XM_SPARSE_CSR) ? (rows + 1) : (cols + 1);
    XmSparseMatrix tmp = {};
    tmp.structSize = sizeof(XmSparseMatrix);
    tmp.kind       = kind;
    tmp.rows       = rows;
    tmp.cols       = cols;
    tmp.nnz        = capacityNnz;   // **容量语义**：转换入口以入口处的 nnz 判容量
    tmp.sorted     = 0;
    tmp.valuesOwned = 0;
    tmp.values     = nullptr;

    XmStatus st = XmSparse_IndexArrayAlloc(&tmp.rowPtr, outerLen, type);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmSparse_IndexArrayAlloc(&tmp.colIdx, capacityNnz, type);
    if (!XM_SUCCEEDED(st)) {
        XmSparse_IndexArrayFree(&tmp.rowPtr);   // 事务性：失败不留半成品
        return st;
    }
    *out = tmp;
    return XM_OK;
}

XmStatus XmSparse_MatrixAllocValues(XmSparseMatrix* m, int64_t capacityNnz)
{
    if (m == nullptr) {
        return XM_BAD_PARAM;
    }
    if (capacityNnz < 0) {
        return XM_BAD_PARAM;
    }
    if (capacityNnz < m->nnz) {
        return XM_BAD_PARAM;
    }
    if (m->values != nullptr) {
        return XM_OK;   // 幂等：已有值数组则不重复分配
    }
    int64_t bytes = 0;
    const XmStatus st = xm::sparse::CheckedBytes(capacityNnz, 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    void* data = nullptr;
    const XmStatus st2 = XmMem_Alloc(static_cast<size_t>(bytes), &data);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    if (bytes > 0) {
        std::memset(data, 0, static_cast<size_t>(bytes));
    }
    m->values      = static_cast<double*>(data);
    m->valuesOwned = 1;
    return XM_OK;
}

void XmSparse_MatrixFree(XmSparseMatrix* m)
{
    if (m == nullptr) {
        return;
    }
    XmSparse_IndexArrayFree(&m->rowPtr);
    XmSparse_IndexArrayFree(&m->colIdx);
    if ((m->valuesOwned != 0) && (m->values != nullptr)) {
        XmMem_Free(m->values);
    }
    m->values      = nullptr;
    m->valuesOwned = 0;
    m->nnz         = 0;
}

XmStatus XmSparse_ValidateMatrix(const XmSparseMatrix* m)
{
    if (m == nullptr) {
        return XM_BAD_PARAM;
    }
    if (m->structSize != sizeof(XmSparseMatrix)) {
        return XM_BAD_PARAM;
    }
    if (m->kind == XM_SPARSE_COO) {
        return XM_UNSUPPORTED;    // COO 不是矩阵结构（用 XmSparseCoo）
    }
    if ((m->kind != XM_SPARSE_CSR) && (m->kind != XM_SPARSE_CSC)) {
        return XM_UNSUPPORTED;    // BAND / BSR 本批未实现
    }
    if ((m->rows < 0) || (m->cols < 0) || (m->nnz < 0)) {
        return XM_BAD_PARAM;
    }
    if ((m->rows == INT64_MAX) || (m->cols == INT64_MAX)) {
        return XM_BAD_PARAM;       // 指针长度 rows+1 / cols+1 会溢出
    }
    const int64_t ptrLen = (m->kind == XM_SPARSE_CSR) ? (m->rows + 1) : (m->cols + 1);
    if (m->rowPtr.count != ptrLen) {
        return XM_BAD_PARAM;
    }
    if (m->colIdx.count != m->nnz) {
        return XM_BAD_PARAM;
    }
    if ((m->nnz > 0) && (m->colIdx.data == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = xm::sparse::CheckRowPtr(m->rowPtr, m->nnz);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int64_t limit = (m->kind == XM_SPARSE_CSR) ? m->cols : m->rows;
    const XmStatus st2 = xm::sparse::CheckIndexArray(m->colIdx, limit);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    if (xm::sparse::HasNaN(m->values, m->nnz)) {
        return XM_BAD_PARAM;       // NaN 判坏参数（03 篇 §5.1）
    }
    return XM_OK;
}

XmStatus XmSparse_ConvertAsk(const XmSparseMatrix* src, XmSparseKind target, int64_t* requiredNnz,
                              int64_t* requiredBytes)
{
    if ((src == nullptr) || (requiredNnz == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateMatrix(src);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    if ((target != XM_SPARSE_CSR) && (target != XM_SPARSE_CSC) && (target != XM_SPARSE_COO)) {
        return XM_UNSUPPORTED;
    }
    // ── 阶段一：完成**全部可能失败**的计算（此时两个出参一个字节都没写）────
    // 公共头写明「`requiredNnz` 失败时不写」（22 篇 §3.1：除 `XM_OVERFLOW` 写需求数
    // 外，其余失败一律不写）⇒ ⇒ 出参**必须**排在**最后一个失败点之后**。
    // （原实现先把 `*requiredNnz` 写掉、再做可能失败的 `TargetBytes` ⇒
    //   `CheckedBytes` 的乘积溢出判 `XM_BAD_PARAM` 时，失败路径已改写出参。）
    const int64_t width = xm::sparse::IndexWidth(src->rowPtr.indexType);
    const bool hasValues = (src->values != nullptr);
    int64_t bytes = 0;
    XmStatus st = XM_OK;
    if (target == XM_SPARSE_COO) {
        st = TargetBytes(src->nnz, src->nnz, width, hasValues, &bytes);
    } else {
        const int64_t outerLen = (target == XM_SPARSE_CSR) ? (src->rows + 1) : (src->cols + 1);
        st = TargetBytes(outerLen, src->nnz, width, hasValues, &bytes);
    }
    if (!XM_SUCCEEDED(st)) {
        return st;   // 失败：两个出参都不写
    }

    // ── 阶段二：写调用方出参（此后不再有失败点）────────────────────────────
    *requiredNnz = src->nnz;
    if (requiredBytes != nullptr) {
        *requiredBytes = bytes;
    }
    return XM_OK;
}

XmStatus XmSparse_Convert(const XmSparseMatrix* src, XmSparseMatrix* dst, int64_t* written)
{
    if ((src == nullptr) || (dst == nullptr) || (written == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateMatrix(src);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    if (src->kind == dst->kind) {
        return XM_BAD_PARAM;       // 同格式转换无意义
    }
    if ((dst->kind != XM_SPARSE_CSR) && (dst->kind != XM_SPARSE_CSC)) {
        return XM_UNSUPPORTED;
    }
    if ((src->rows != dst->rows) || (src->cols != dst->cols)) {
        return XM_BAD_PARAM;
    }
    const bool srcHasValues = (src->values != nullptr);
    const bool dstHasValues = (dst->values != nullptr);
    if (srcHasValues != dstHasValues) {
        return XM_BAD_PARAM;       // "有值 / 仅结构"状态必须一致
    }
    const int64_t required = src->nnz;
    if (dst->nnz < required) {
        *written = required;       // 两段式：容量不足 ⇒ 写需求数
        return XM_OVERFLOW;
    }
    // 源外层 = 指针所索引的维；源内层 = 索引数组所索引的维
    const int64_t srcOuter = (src->kind == XM_SPARSE_CSR) ? src->rows : src->cols;
    const int64_t srcInner = (src->kind == XM_SPARSE_CSR) ? src->cols : src->rows;
    const int64_t dstPtrLen = srcInner + 1;
    if (dst->rowPtr.count < dstPtrLen) {
        return XM_BAD_PARAM;
    }
    if (dst->colIdx.count < required) {
        return XM_BAD_PARAM;
    }
    if (srcHasValues && (dst->values == nullptr)) {
        return XM_BAD_PARAM;
    }

    // ── 计数（每个内层下标出现多少次）─────────────────────────────────────
    XmArena* arena = nullptr;
    XmStatus st = XmArena_Create(0, &arena);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int64_t* cursor = nullptr;
    int64_t bytes   = 0;
    st = xm::sparse::CheckedBytes(srcInner, 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        XmArena_Destroy(arena);
        return st;
    }
    void* raw = nullptr;
    st = XmArena_Alloc(arena, static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st)) {
        XmArena_Destroy(arena);
        return st;
    }
    cursor = static_cast<int64_t*>(raw);
    for (int64_t i = 0; i < srcInner; ++i) {
        cursor[i] = 0;
    }
    for (int64_t o = 0; o < srcOuter; ++o) {
        const int64_t beg = xm::sparse::IndexGet(src->rowPtr, o);
        const int64_t end = xm::sparse::IndexGet(src->rowPtr, o + 1);
        for (int64_t k = beg; k < end; ++k) {
            const int64_t inner = xm::sparse::IndexGet(src->colIdx, k);
            ++cursor[inner];
        }
    }
    // ── 前缀和（写目标的指针数组）─────────────────────────────────────────
    xm::sparse::IndexSet(dst->rowPtr, 0, 0);
    for (int64_t i = 0; i < srcInner; ++i) {
        xm::sparse::IndexSet(dst->rowPtr, i + 1,
                              xm::sparse::IndexGet(dst->rowPtr, i) + cursor[i]);
    }
    // ── 散射（外层递增 ⇒ 目标段内索引升序）───────────────────────────────
    for (int64_t i = 0; i < srcInner; ++i) {
        cursor[i] = xm::sparse::IndexGet(dst->rowPtr, i);
    }
    for (int64_t o = 0; o < srcOuter; ++o) {
        const int64_t beg = xm::sparse::IndexGet(src->rowPtr, o);
        const int64_t end = xm::sparse::IndexGet(src->rowPtr, o + 1);
        for (int64_t k = beg; k < end; ++k) {
            const int64_t inner = xm::sparse::IndexGet(src->colIdx, k);
            const int64_t pos   = cursor[inner];
            ++cursor[inner];
            xm::sparse::IndexSet(dst->colIdx, pos, o);
            if (srcHasValues) {
                dst->values[pos] = src->values[k];
            }
        }
    }
    dst->nnz    = required;
    dst->sorted = 1;
    *written    = required;
    XmArena_Destroy(arena);
    return XM_OK;
}
