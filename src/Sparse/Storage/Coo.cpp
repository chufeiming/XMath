/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Coo.cpp
 *  模块:   sparse（L4 稀疏与图） / storage（三通装配与 COO 转换）
 *  职责:   COO 的分配 / 释放、重复项累加装配与 CSR → COO 转换
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 装配的求和顺序必须钉死**：08 篇 §4.3 定"行序 → 列序 → 插入序"。
 *      实现上：先按 **(行, 列, 插入序)** 三元组做**全序**排序 ⇒ 同一 (行, 列)
 *      的重复项必然按插入序相邻 ⇒ 累加顺序唯一 ⇒ 同一 COO 装配两次**逐位相同**
 *      （幂等，08 篇 §6 锚点 5）。排序键含插入序 ⇒ 结果**不依赖排序算法的稳定性**
 *      （`std::sort` 即可，不必 `stable_sort`）。
 *
 *      **R2 累加从首项起算而不是从 0 起算**：`0.0 + (-0.0) = +0.0`（IEEE 754）
 *      ⇒ 用 0 起算会把"全 -0.0"的单元写成 +0.0，与"按插入序直接相加"不等价。
 *      ⇒ 首项直接赋值，其余项逐个相加。
 *
 *      **R3 装配是全成功或全不写**：三通累加在私有缓冲完成，成功后一次提交
 *      （08 篇 §5「事务性」）⇒ 失败时目标 CSR 保持调用方原值。
 *
 *      **R4 查询入口也必须「先算、后写」**：`XmSparse_AssembleAsk` 是**纯查询**
 *      （不分配目标缓冲），但它后面有一段**可能失败**的字节数估算（`CheckedBytes`
 *      的乘积溢出判 `XM_BAD_PARAM`）。公共头写明「`requiredNnz` 失败时不写」
 *      （22 篇 §3.1：除 `XM_OVERFLOW` 写需求数外，其余失败一律不写）⇒ ⇒ 两个出参
 *      **必须**排在**最后一个失败点之后**。此前实现先把 `*requiredNnz` 写掉、再做
 *      可能失败的估算 ⇒ 失败路径已改写出参 ⇒ 与公共头的承诺相悖（**既有缺陷**，
 *      本波由 W-N5h 全层扫描发现、负责人订正）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、sparse/formats
 *  导出:   XmSparse_CooAlloc、XmSparse_CooFree、XmSparse_CooAllocValues、
 *          XmSparse_AssembleAsk、XmSparse_Assemble、XmSparse_CsrToCoo
 *  不变量: ① 同一 COO 两次装配结果逐位相同；② 输出 CSR 每行的列索引严格升序；
 *          ③ 失败时目标矩阵不被写入；④ 查询入口失败时两个需求数出参都不写
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev2  `XmSparse_AssembleAsk` 失败路径订正：把**可能失败**的字节数
 *                        估算（`CheckedBytes` 乘积溢出判 `XM_BAD_PARAM`）提到写调用方
 *                        出参**之前** ⇒ 失败时 `requiredNnz` / `requiredBytes`
 *                        **一个字节都不写**（22 篇 §3.1；公共头本就写明「失败时不写」
 *                        ⇒ 此前是**实现与承诺相悖**）。**公共面零变更**（签名 / 稳定级 /
 *                        失败码集合均未动）⇒ 无 ABI 影响。
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 装配与 COO）
 *============================================================================*/
#include "XMath/Sparse/Formats.h"

#include "Sparse/Internal/XmI_Sparse.h"

#include <algorithm>
#include <cstring>

namespace {

/// 装配的排序键（行, 列, 插入序）：三元组全序 ⇒ 结果与排序算法无关
struct CooEntry {
    int64_t row;  ///< 行索引
    int64_t col;  ///< 列索引
    int64_t ord;  ///< 插入序（COO 中的原始位置）
};

/// 三元组字典序
bool EntryLess(const CooEntry& a, const CooEntry& b)
{
    if (a.row != b.row) {
        return a.row < b.row;
    }
    if (a.col != b.col) {
        return a.col < b.col;
    }
    return a.ord < b.ord;
}

/// 作用域 Arena（异常禁用 ⇒ 用析构保证释放路径唯一）
class ArenaScope {
public:
    ArenaScope()
    {
        (void)XmArena_Create(0, &m_arena);
    }
    ~ArenaScope()
    {
        XmArena_Destroy(m_arena);
    }
    ArenaScope(const ArenaScope&) = delete;
    ArenaScope& operator=(const ArenaScope&) = delete;

    /// 取 Arena 指针（创建失败时为 NULL）
    XmArena* Get() const
    {
        return m_arena;
    }

private:
    XmArena* m_arena = nullptr;
};

/// 校验 COO 的结构与索引范围
XmStatus ValidateCoo(const XmSparseCoo* coo, int64_t rows, int64_t cols)
{
    if (coo->structSize != sizeof(XmSparseCoo)) {
        return XM_BAD_PARAM;
    }
    if ((rows < 0) || (cols < 0) || (coo->nnz < 0)) {
        return XM_BAD_PARAM;
    }
    if ((coo->rowIdx.count != coo->nnz) || (coo->colIdx.count != coo->nnz)) {
        return XM_BAD_PARAM;
    }
    if ((coo->nnz > 0) && ((coo->rowIdx.data == nullptr) || (coo->colIdx.data == nullptr))) {
        return XM_BAD_PARAM;
    }
    for (int64_t i = 0; i < coo->nnz; ++i) {
        const int64_t r = xm::sparse::IndexGet(coo->rowIdx, i);
        const int64_t c = xm::sparse::IndexGet(coo->colIdx, i);
        if ((r < 0) || (r >= rows) || (c < 0) || (c >= cols)) {
            return XM_BAD_PARAM;   // 行列索引越界（08 篇 §6 锚点 7）
        }
    }
    if (xm::sparse::HasNaN(coo->values, coo->nnz)) {
        return XM_BAD_PARAM;
    }
    return XM_OK;
}

/// 把 COO 的条目排成 (行, 列, 插入序) 全序；entries 由调用方的 Arena 承载
XmStatus SortEntries(const XmSparseCoo* coo, ArenaScope& scope, CooEntry** entries)
{
    *entries = nullptr;
    if (coo->nnz == 0) {
        return XM_OK;
    }
    int64_t bytes = 0;
    const XmStatus st = xm::sparse::CheckedBytes(coo->nnz, static_cast<int64_t>(sizeof(CooEntry)),
                                                  &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    void* raw = nullptr;
    const XmStatus st2 = XmArena_Alloc(scope.Get(), static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    CooEntry* list = static_cast<CooEntry*>(raw);
    for (int64_t i = 0; i < coo->nnz; ++i) {
        list[i].row = xm::sparse::IndexGet(coo->rowIdx, i);
        list[i].col = xm::sparse::IndexGet(coo->colIdx, i);
        list[i].ord = i;
    }
    std::sort(list, list + coo->nnz, EntryLess);
    *entries = list;
    return XM_OK;
}

/// 统计去重后的 (行, 列) 组数
int64_t CountGroups(const CooEntry* list, int64_t nnz)
{
    int64_t groups = 0;
    int64_t i      = 0;
    while (i < nnz) {
        int64_t j = i + 1;
        while ((j < nnz) && (list[j].row == list[i].row) && (list[j].col == list[i].col)) {
            ++j;
        }
        ++groups;
        i = j;
    }
    return groups;
}

} // namespace

XmStatus XmSparse_CooAlloc(XmSparseCoo* out, int64_t nnz, XmIndexType type)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (nnz < 0) {
        return XM_BAD_PARAM;
    }
    if ((type != XM_INDEX_I32) && (type != XM_INDEX_I64)) {
        return XM_BAD_PARAM;
    }
    XmSparseCoo tmp = {};
    tmp.structSize  = sizeof(XmSparseCoo);
    tmp.nnz         = nnz;
    tmp.values      = nullptr;
    tmp.valuesOwned = 0;

    XmStatus st = XmSparse_IndexArrayAlloc(&tmp.rowIdx, nnz, type);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmSparse_IndexArrayAlloc(&tmp.colIdx, nnz, type);
    if (!XM_SUCCEEDED(st)) {
        XmSparse_IndexArrayFree(&tmp.rowIdx);
        return st;
    }
    *out = tmp;
    return XM_OK;
}

void XmSparse_CooFree(XmSparseCoo* coo)
{
    if (coo == nullptr) {
        return;
    }
    XmSparse_IndexArrayFree(&coo->rowIdx);
    XmSparse_IndexArrayFree(&coo->colIdx);
    if ((coo->valuesOwned != 0) && (coo->values != nullptr)) {
        XmMem_Free(coo->values);
    }
    coo->values      = nullptr;
    coo->valuesOwned = 0;
    coo->nnz         = 0;
}

XmStatus XmSparse_CooAllocValues(XmSparseCoo* coo, int64_t capacityNnz)
{
    if (coo == nullptr) {
        return XM_BAD_PARAM;
    }
    if (capacityNnz < 0) {
        return XM_BAD_PARAM;
    }
    if (capacityNnz < coo->nnz) {
        return XM_BAD_PARAM;
    }
    if (coo->values != nullptr) {
        return XM_OK;   // 幂等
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
    coo->values      = static_cast<double*>(data);
    coo->valuesOwned = 1;
    return XM_OK;
}

XmStatus XmSparse_AssembleAsk(const XmSparseCoo* coo, int64_t rows, int64_t cols,
                               int64_t* requiredNnz, int64_t* requiredBytes)
{
    if ((coo == nullptr) || (requiredNnz == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = ValidateCoo(coo, rows, cols);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    ArenaScope scope;
    if (scope.Get() == nullptr) {
        return XM_OOM;
    }
    CooEntry* list = nullptr;
    const XmStatus st = SortEntries(coo, scope, &list);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int64_t groups = CountGroups(list, coo->nnz);

    // ── 阶段一：完成**全部可能失败**的计算（此时两个出参一个字节都没写）────
    // 公共头写明「`requiredNnz` 失败时不写」（22 篇 §3.1：除 `XM_OVERFLOW` 写需求数
    // 外，其余失败一律不写）⇒ ⇒ 出参**必须**排在**最后一个失败点之后**。
    // （原实现先把 `*requiredNnz` 写掉、再做可能失败的字节数估算 ⇒
    //   `CheckedBytes` 的乘积溢出判 `XM_BAD_PARAM` 时，失败路径已改写出参。）
    int64_t bytes = 0;
    if (requiredBytes != nullptr) {
        const XmStatus st2 = xm::sparse::CheckedBytes(rows + 1, 8, &bytes);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
        int64_t part = 0;
        const XmStatus st3 = xm::sparse::CheckedBytes(groups, 8, &part);
        if (!XM_SUCCEEDED(st3)) {
            return st3;
        }
        bytes += part;
        if (coo->values != nullptr) {
            const XmStatus st4 = xm::sparse::CheckedBytes(groups, 8, &part);
            if (!XM_SUCCEEDED(st4)) {
                return st4;
            }
            bytes += part;
        }
    }

    // ── 阶段二：写调用方出参（此后不再有失败点）────────────────────────────
    *requiredNnz = groups;
    if (requiredBytes != nullptr) {
        *requiredBytes = bytes;
    }
    return XM_OK;
}

XmStatus XmSparse_Assemble(const XmSparseCoo* coo, int64_t rows, int64_t cols, XmSparseMatrix* dst,
                            int64_t* written)
{
    if ((coo == nullptr) || (dst == nullptr) || (written == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = ValidateCoo(coo, rows, cols);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    if (dst->kind != XM_SPARSE_CSR) {
        return XM_BAD_PARAM;       // 装配目标恒为 CSR
    }
    if ((dst->rows != rows) || (dst->cols != cols)) {
        return XM_BAD_PARAM;
    }
    const bool hasValues = (coo->values != nullptr);
    if (hasValues != (dst->values != nullptr)) {
        return XM_BAD_PARAM;       // "有值 / 仅结构"状态必须一致
    }
    if (dst->rowPtr.count != (rows + 1)) {
        return XM_BAD_PARAM;
    }
    ArenaScope scope;
    if (scope.Get() == nullptr) {
        return XM_OOM;
    }
    CooEntry* list = nullptr;
    const XmStatus st = SortEntries(coo, scope, &list);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int64_t groups = CountGroups(list, coo->nnz);
    if (dst->nnz < groups) {
        *written = groups;          // 两段式：容量不足 ⇒ 写需求数
        return XM_OVERFLOW;
    }
    if (dst->colIdx.count < groups) {
        return XM_BAD_PARAM;
    }
    if (hasValues && (dst->values == nullptr)) {
        return XM_BAD_PARAM;
    }

    // ── 逐行提交：行指针单调、列索引升序、重复项按插入序累加 ──────────────
    int64_t pos = 0;
    int64_t i   = 0;
    for (int64_t r = 0; r < rows; ++r) {
        xm::sparse::IndexSet(dst->rowPtr, r, pos);
        while ((i < coo->nnz) && (list[i].row == r)) {
            int64_t j = i + 1;
            while ((j < coo->nnz) && (list[j].row == r) && (list[j].col == list[i].col)) {
                ++j;
            }
            xm::sparse::IndexSet(dst->colIdx, pos, list[i].col);
            if (hasValues) {
                double acc = coo->values[list[i].ord];   // 首项直接起算（见 R2）
                for (int64_t k = i + 1; k < j; ++k) {
                    acc += coo->values[list[k].ord];
                }
                dst->values[pos] = acc;
            }
            ++pos;
            i = j;
        }
    }
    xm::sparse::IndexSet(dst->rowPtr, rows, pos);
    dst->nnz    = pos;
    dst->sorted = 1;
    *written    = pos;
    return XM_OK;
}

XmStatus XmSparse_CsrToCoo(const XmSparseMatrix* csr, XmSparseCoo* dst, int64_t* written)
{
    if ((csr == nullptr) || (dst == nullptr) || (written == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateMatrix(csr);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    if (csr->kind != XM_SPARSE_CSR) {
        return XM_BAD_PARAM;       // 本入口只接受 CSR
    }
    const bool hasValues = (csr->values != nullptr);
    if (hasValues != (dst->values != nullptr)) {
        return XM_BAD_PARAM;       // "有值 / 仅结构"状态必须一致
    }
    if (dst->nnz < csr->nnz) {
        *written = csr->nnz;       // 两段式：容量不足 ⇒ 写需求数
        return XM_OVERFLOW;
    }
    if ((dst->rowIdx.count < csr->nnz) || (dst->colIdx.count < csr->nnz)) {
        return XM_BAD_PARAM;
    }
    if (hasValues && (dst->values == nullptr)) {
        return XM_BAD_PARAM;
    }
    int64_t pos = 0;
    for (int64_t r = 0; r < csr->rows; ++r) {
        const int64_t beg = xm::sparse::IndexGet(csr->rowPtr, r);
        const int64_t end = xm::sparse::IndexGet(csr->rowPtr, r + 1);
        for (int64_t k = beg; k < end; ++k) {
            xm::sparse::IndexSet(dst->rowIdx, pos, r);
            xm::sparse::IndexSet(dst->colIdx, pos, xm::sparse::IndexGet(csr->colIdx, k));
            if (hasValues) {
                dst->values[pos] = csr->values[k];
            }
            ++pos;
        }
    }
    dst->nnz = pos;
    *written  = pos;
    return XM_OK;
}
