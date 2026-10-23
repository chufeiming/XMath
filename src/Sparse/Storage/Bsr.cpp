/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Bsr.cpp
 *  模块:   sparse（L4 稀疏与图） / storage（块稀疏存储）
 *  职责:   块稀疏矩阵的分配、释放、逐元素读写与结构校验
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 块稀疏是"块级 rowPtr + colIdx + 稠密块"**：块行数 =
 *      `ceil(logicalRows / blockRows)`、块列数 = `ceil(logicalCols / blockCols)`；
 *      逻辑 `(i,j)` 落在块 `(i / blockRows, j / blockCols)`、块内局部坐标
 *      `(i % blockRows, j % blockCols)`；块内偏移 = `li * blockCols + lj`
 *      （**块内行主序**，矩形块亦成立）⇒ 08 篇 §2.2 的索引语义与 CSR 不同 ⇒
 *      **独立结构**（`XmSparseBsr`），不改 `XmSparseMatrix` 布局（零 ABI 破坏）。
 *
 *      **R2 尾部残块按完整块尺寸分配，填充部分恒 0**：逻辑矩阵的行数 / 列数
 *      不是块尺寸的整数倍时，末行 / 末列的块仍是**完整** `blockRows × blockCols`
 *      ⇒ 超出逻辑矩阵的那部分元素是**填充**（值恒 0），**不构成矩阵元素**。
 *
 *      **R3 读不存在的块写 0、写不存在的块报错**：读路径上"结构里没有这个块"是
 *      **结构性事实**（值就是 0）⇒ 返回 0 且 XM_OK；写路径上"把值写进不存在的
 *      块"**必然丢失** ⇒ 报 XM_BAD_PARAM 优于静默丢弃（22 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、core/precision、sparse/formats
 *  导出:   XmSparse_BsrAlloc、XmSparse_BsrFree、XmSparse_BsrGet、XmSparse_BsrSet、
 *          XmSparse_ValidateBsr
 *  不变量: ① 成功后 nnzBlocks == 容量（非零块实数由调用方回填）；② 块行内列索引
 *          严格升序；③ 失败路径不写任何出参；④ 块数据不含 NaN（±Inf 允许）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7 波次 W-D：L4 块稀疏存储第一版）
 *============================================================================*/
#include "XMath/Core/Precision.h"
#include "XMath/Sparse/Formats.h"

#include "Sparse/Internal/XmI_Sparse.h"

#include <cstring>

namespace {

/// 整数乘积（带溢出保护）
/// @note 成功写 *out；负因子或乘积溢出 ⇒ XM_BAD_PARAM（截断的乘积会让分配偏小 ⇒ 越界写）
XmStatus CheckedMul(int64_t a, int64_t b, int64_t* out)
{
    if ((a < 0) || (b < 0)) {
        return XM_BAD_PARAM;
    }
    if ((a != 0) && (b > (INT64_MAX / a))) {
        return XM_BAD_PARAM;
    }
    *out = a * b;
    return XM_OK;
}

/// 向上取整的商（n >= 0、d > 0 ⇒ **不溢出**：不用 (n + d - 1) / d）
int64_t CeilDiv(int64_t n, int64_t d)
{
    return (n / d) + (((n % d) != 0) ? 1 : 0);
}

/// 在块行 `bi` 内查找块列 `bj`（块行内 colIdx **严格升序** ⇒ 可提前退出）
/// @return 块在 colIdx 中的下标；不存在（或结构非法）⇒ -1
int64_t FindBlock(const XmSparseBsr& b, int64_t bi, int64_t bj)
{
    if ((bi < 0) || (b.rowPtr.count <= 0) || (bi >= (b.rowPtr.count - 1))) {
        return -1;
    }
    const int64_t beg = xm::sparse::IndexGet(b.rowPtr, bi);
    const int64_t end = xm::sparse::IndexGet(b.rowPtr, bi + 1);
    if ((beg < 0) || (end < beg) || (end > b.nnzBlocks) || (end > b.colIdx.count)) {
        return -1;   // 结构非法：宁可不找，也不越界读
    }
    for (int64_t k = beg; k < end; ++k) {
        const int64_t c = xm::sparse::IndexGet(b.colIdx, k);
        if (c == bj) {
            return k;
        }
        if (c > bj) {
            return -1;   // 升序 ⇒ 后面的只会更大
        }
    }
    return -1;
}

/// 块稀疏结构的**形状**检查（Get / Set 用；不做全量 NaN 扫描）
/// @note 只判"能不能安全寻址"：块尺寸 / 维度 / 块数、索引数组长度与缓冲存在性。
/// @note **内容**合法性（colIdx 升序、块数据 NaN）由 `XmSparse_ValidateBsr` 负责。
XmStatus BsrShapeOk(const XmSparseBsr* b)
{
    if (b == nullptr) {
        return XM_BAD_PARAM;
    }
    if (b->structSize != sizeof(XmSparseBsr)) {
        return XM_BAD_PARAM;
    }
    if ((b->blockRows <= 0) || (b->blockCols <= 0)) {
        return XM_BAD_PARAM;
    }
    if ((b->logicalRows < 0) || (b->logicalCols < 0) || (b->nnzBlocks < 0)) {
        return XM_BAD_PARAM;
    }
    if ((b->rowPtr.indexType != XM_INDEX_I32) && (b->rowPtr.indexType != XM_INDEX_I64)) {
        return XM_BAD_PARAM;
    }
    if ((b->colIdx.indexType != XM_INDEX_I32) && (b->colIdx.indexType != XM_INDEX_I64)) {
        return XM_BAD_PARAM;
    }
    const int64_t blockRowCount = CeilDiv(b->logicalRows, b->blockRows);
    if (blockRowCount == INT64_MAX) {
        return XM_BAD_PARAM;   // 块行指针长度 +1 会溢出
    }
    if (b->rowPtr.count != (blockRowCount + 1)) {
        return XM_BAD_PARAM;
    }
    if (b->rowPtr.data == nullptr) {
        return XM_BAD_PARAM;
    }
    if (b->colIdx.count < b->nnzBlocks) {
        return XM_BAD_PARAM;   // 已用段长度不得超过容量
    }
    if ((b->nnzBlocks > 0) && (b->colIdx.data == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((b->nnzBlocks > 0) && (b->blockValues == nullptr)) {
        return XM_BAD_PARAM;
    }
    return XM_OK;
}

/// 元素的块内下标（块内行主序：`li * blockCols + lj`）
/// @note 成功写 *idx；乘积溢出 ⇒ XM_BAD_PARAM
XmStatus BlockOffset(int64_t k, int64_t perBlock, int64_t blockCols, int64_t li, int64_t lj,
                     int64_t* idx)
{
    int64_t base = 0;
    const XmStatus st = CheckedMul(k, perBlock, &base);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *idx = base + (li * blockCols) + lj;
    return XM_OK;
}

} // namespace

// ── 公共入口 ─────────────────────────────────────────────────────────────────

XmStatus XmSparse_BsrAlloc(XmSparseBsr* out, int64_t blockRows, int64_t blockCols,
                           int64_t logicalRows, int64_t logicalCols, int64_t capacityNnzBlocks,
                           XmIndexType type)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((blockRows <= 0) || (blockCols <= 0)) {
        return XM_BAD_PARAM;
    }
    if ((logicalRows < 0) || (logicalCols < 0) || (capacityNnzBlocks < 0)) {
        return XM_BAD_PARAM;
    }
    if ((type != XM_INDEX_I32) && (type != XM_INDEX_I64)) {
        return XM_BAD_PARAM;
    }
    const int64_t blockRowCount = CeilDiv(logicalRows, blockRows);
    if (blockRowCount == INT64_MAX) {
        return XM_BAD_PARAM;   // 块行指针长度 +1 会溢出
    }
    int64_t perBlock = 0;
    XmStatus st = CheckedMul(blockRows, blockCols, &perBlock);
    if (!XM_SUCCEEDED(st)) {
        return XM_BAD_PARAM;
    }
    int64_t totalElems = 0;
    st = CheckedMul(capacityNnzBlocks, perBlock, &totalElems);
    if (!XM_SUCCEEDED(st)) {
        return XM_BAD_PARAM;
    }
    int64_t bytes = 0;
    st = xm::sparse::CheckedBytes(totalElems, 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return XM_BAD_PARAM;
    }

    XmSparseBsr tmp = {};
    tmp.structSize        = sizeof(XmSparseBsr);
    tmp.blockRows         = blockRows;
    tmp.blockCols         = blockCols;
    tmp.logicalRows       = logicalRows;
    tmp.logicalCols       = logicalCols;
    tmp.nnzBlocks         = capacityNnzBlocks;   // **容量语义**：实数由调用方回填
    tmp.blockValues       = nullptr;
    tmp.blockValuesOwned  = 0;

    st = XmSparse_IndexArrayAlloc(&tmp.rowPtr, blockRowCount + 1, type);
    if (!XM_SUCCEEDED(st)) {
        return XM_OOM;   // 类型与长度已预校验 ⇒ 此处唯一失败是分配失败
    }
    st = XmSparse_IndexArrayAlloc(&tmp.colIdx, capacityNnzBlocks, type);
    if (!XM_SUCCEEDED(st)) {
        XmSparse_IndexArrayFree(&tmp.rowPtr);   // 事务性：失败不留半成品
        return XM_OOM;
    }
    void* raw = nullptr;
    const XmStatus ast = XmMem_Alloc(static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(ast)) {
        XmSparse_IndexArrayFree(&tmp.rowPtr);
        XmSparse_IndexArrayFree(&tmp.colIdx);
        return XM_OOM;
    }
    if (bytes > 0) {
        std::memset(raw, 0, static_cast<size_t>(bytes));   // 块数据整块清零（R2）
    }
    tmp.blockValues      = static_cast<double*>(raw);
    tmp.blockValuesOwned = 1;
    *out = tmp;   // 事务性：成功前不改调用方的结构体
    return XM_OK;
}

void XmSparse_BsrFree(XmSparseBsr* b)
{
    if (b == nullptr) {
        return;
    }
    XmSparse_IndexArrayFree(&b->rowPtr);
    XmSparse_IndexArrayFree(&b->colIdx);
    if ((b->blockValuesOwned != 0) && (b->blockValues != nullptr)) {
        XmMem_Free(b->blockValues);
    }
    b->blockValues      = nullptr;
    b->blockValuesOwned = 0;
    b->nnzBlocks        = 0;
}

XmStatus XmSparse_BsrGet(const XmSparseBsr* b, int64_t i, int64_t j, double* out)
{
    if ((b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = BsrShapeOk(b);
    if (!XM_SUCCEEDED(st)) {
        return XM_BAD_PARAM;
    }
    if ((i < 0) || (i >= b->logicalRows) || (j < 0) || (j >= b->logicalCols)) {
        return XM_BAD_PARAM;   // 索引越界：**不写** *out（22 篇 §3.1）
    }
    const int64_t bi = i / b->blockRows;
    const int64_t bj = j / b->blockCols;
    const int64_t k  = FindBlock(*b, bi, bj);
    if (k < 0) {
        *out = 0.0;   // 块不存在 = 结构性零（R3）
        return XM_OK;
    }
    int64_t perBlock = 0;
    const XmStatus mst = CheckedMul(b->blockRows, b->blockCols, &perBlock);
    if (!XM_SUCCEEDED(mst)) {
        return XM_BAD_PARAM;
    }
    const int64_t li = i % b->blockRows;
    const int64_t lj = j % b->blockCols;
    int64_t idx = 0;
    const XmStatus ost = BlockOffset(k, perBlock, b->blockCols, li, lj, &idx);
    if (!XM_SUCCEEDED(ost)) {
        return XM_BAD_PARAM;
    }
    *out = b->blockValues[idx];
    return XM_OK;
}

XmStatus XmSparse_BsrSet(XmSparseBsr* b, int64_t i, int64_t j, double value)
{
    if (b == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = BsrShapeOk(b);
    if (!XM_SUCCEEDED(st)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(value)) {
        return XM_BAD_PARAM;   // NaN 判坏参数（03 篇 §5.1）；±Inf 允许
    }
    if ((i < 0) || (i >= b->logicalRows) || (j < 0) || (j >= b->logicalCols)) {
        return XM_BAD_PARAM;
    }
    const int64_t bi = i / b->blockRows;
    const int64_t bj = j / b->blockCols;
    const int64_t k  = FindBlock(*b, bi, bj);
    if (k < 0) {
        return XM_BAD_PARAM;   // 块不存在 ⇒ 无处可写 ⇒ 报坏参数（R3）
    }
    int64_t perBlock = 0;
    const XmStatus mst = CheckedMul(b->blockRows, b->blockCols, &perBlock);
    if (!XM_SUCCEEDED(mst)) {
        return XM_BAD_PARAM;
    }
    const int64_t li = i % b->blockRows;
    const int64_t lj = j % b->blockCols;
    int64_t idx = 0;
    const XmStatus ost = BlockOffset(k, perBlock, b->blockCols, li, lj, &idx);
    if (!XM_SUCCEEDED(ost)) {
        return XM_BAD_PARAM;
    }
    b->blockValues[idx] = value;
    return XM_OK;
}

XmStatus XmSparse_ValidateBsr(const XmSparseBsr* b)
{
    if (b == nullptr) {
        return XM_BAD_PARAM;
    }
    if (b->structSize != sizeof(XmSparseBsr)) {
        return XM_BAD_PARAM;
    }
    if ((b->blockRows <= 0) || (b->blockCols <= 0)) {
        return XM_BAD_PARAM;
    }
    if ((b->logicalRows < 0) || (b->logicalCols < 0) || (b->nnzBlocks < 0)) {
        return XM_BAD_PARAM;
    }
    if ((b->rowPtr.indexType != XM_INDEX_I32) && (b->rowPtr.indexType != XM_INDEX_I64)) {
        return XM_BAD_PARAM;
    }
    if ((b->colIdx.indexType != XM_INDEX_I32) && (b->colIdx.indexType != XM_INDEX_I64)) {
        return XM_BAD_PARAM;
    }
    const int64_t blockRowCount = CeilDiv(b->logicalRows, b->blockRows);
    const int64_t blockColCount = CeilDiv(b->logicalCols, b->blockCols);
    if (blockRowCount == INT64_MAX) {
        return XM_BAD_PARAM;
    }
    if (b->rowPtr.count != (blockRowCount + 1)) {
        return XM_BAD_PARAM;   // 块行指针长度必须等于块行数 + 1
    }
    if (b->rowPtr.data == nullptr) {
        return XM_BAD_PARAM;
    }
    if (b->colIdx.count < b->nnzBlocks) {
        return XM_BAD_PARAM;   // 已用段长度不得超过容量
    }
    if ((b->nnzBlocks > 0) && (b->colIdx.data == nullptr)) {
        return XM_BAD_PARAM;
    }
    const bool hasValues  = (b->blockValues != nullptr);
    const bool needValues = (b->nnzBlocks > 0);
    if (hasValues != needValues) {
        return XM_BAD_PARAM;   // 块值缓冲与块数必须**当且仅当**一致
    }

    // 块行指针：首项为 0、单调不减、末项等于块数、I32 留一格
    int64_t prev = -1;
    for (int64_t i = 0; i < b->rowPtr.count; ++i) {
        const int64_t v = xm::sparse::IndexGet(b->rowPtr, i);
        if (v < 0) {
            return XM_BAD_PARAM;
        }
        if ((b->rowPtr.indexType == XM_INDEX_I32) && (v > xm::sparse::kIndexI32Max)) {
            return XM_BAD_PARAM;   // I32 结构里出现 > INT32_MAX−1 的索引
        }
        if (i == 0) {
            if (v != 0) {
                return XM_BAD_PARAM;   // 首项必须是 0
            }
        } else if (v < prev) {
            return XM_BAD_PARAM;       // 必须单调不减
        }
        prev = v;
    }
    if (prev != b->nnzBlocks) {
        return XM_BAD_PARAM;           // 末项必须等于非零块数
    }

    // 块列索引（已用段）：每个 ∈ [0, 块列数)、块行内**严格升序**、I32 留一格
    for (int64_t bi = 0; bi < blockRowCount; ++bi) {
        const int64_t beg = xm::sparse::IndexGet(b->rowPtr, bi);
        const int64_t end = xm::sparse::IndexGet(b->rowPtr, bi + 1);
        int64_t last = -1;
        for (int64_t k = beg; k < end; ++k) {
            const int64_t c = xm::sparse::IndexGet(b->colIdx, k);
            if (c < 0) {
                return XM_BAD_PARAM;
            }
            if (c >= blockColCount) {
                return XM_BAD_PARAM;   // 块列索引越界
            }
            if ((b->colIdx.indexType == XM_INDEX_I32) && (c > xm::sparse::kIndexI32Max)) {
                return XM_BAD_PARAM;
            }
            if (c <= last) {
                return XM_BAD_PARAM;   // 同一块行内必须严格升序
            }
            last = c;
        }
    }

    // 块数据不得含 NaN（±Inf 允许）
    int64_t perBlock = 0;
    XmStatus st = CheckedMul(b->blockRows, b->blockCols, &perBlock);
    if (!XM_SUCCEEDED(st)) {
        return XM_BAD_PARAM;
    }
    int64_t total = 0;
    st = CheckedMul(b->nnzBlocks, perBlock, &total);
    if (!XM_SUCCEEDED(st)) {
        return XM_BAD_PARAM;
    }
    if (xm::sparse::HasNaN(b->blockValues, total)) {
        return XM_BAD_PARAM;   // NaN 判坏参数（03 篇 §5.1）
    }
    return XM_OK;
}
