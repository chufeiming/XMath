/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   IndexArray.cpp
 *  模块:   sparse（L4 稀疏与图） / storage（索引数组与宽度转换）
 *  职责:   索引数组的构造 / 释放 / 宽度转换与溢出判据
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 宽度判据是"留一格"的**：08 篇 §2.1 要求 `rows+1` / `cols` / `nnz`
 *      三项皆 ≤ `INT32_MAX − 1` 才可用 I32。留一格防的是 `ptr[i+1] + 1` 这类
 *      off-by-one 溢出——**索引溢出会静默破坏结果**（写进相邻内存，库内测试仍
 *      可能全绿）⇒ 判据必须落在入口，不能靠调用方自觉。
 *
 *      **R2 I64 → I32 必须"先全检、后全写"**：若边检边写，溢出时目标数组已被
 *      部分改写 ⇒ 调用方读到的是"半新半旧"的索引（08 篇 §6 锚点 1 要求目标数组
 *      **不被部分写入**）⇒ 两遍扫描是纪律，不是性能取舍。
 *
 *      **R3 索引数组的元素宽度由 `indexType` 决定，不是由指针类型决定**：
 *      公共 ABI 用 `void*` 承载（00 篇 §6.1 布局冻结）⇒ 任何裸 `reinterpret_cast`
 *      都会破坏契约（22 篇 §6 禁）⇒ 层内一律走带分派的访问器（XmI_Sparse.h R2）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、sparse/formats
 *  导出:   XmSparse_IndexTypeFor、XmSparse_IndexArrayAlloc、
 *          XmSparse_IndexArrayFree、XmSparse_ConvertIndex
 *  不变量: ① 转换失败时目标数组不被写入；② 分配成功的索引数组元素恒为 0；
 *          ③ I32 判据留一格（各项 ≤ INT32_MAX − 1）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 索引数组与判据）
 *============================================================================*/
#include "XMath/Sparse/Formats.h"

#include "Sparse/Internal/XmI_Sparse.h"

#include <cstring>

namespace xm {
namespace sparse {

XmStatus CheckedBytes(int64_t count, int64_t width, int64_t* bytes)
{
    if (bytes == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((count < 0) || (width < 0)) {
        return XM_BAD_PARAM;
    }
    if ((count != 0) && (width > (INT64_MAX / count))) {
        return XM_BAD_PARAM;   // 乘积溢出：截断的字节数会让后续分配偏小 ⇒ 越界写
    }
    *bytes = count * width;
    return XM_OK;
}

XmStatus CheckIndexArray(const XmIndexArray& a, int64_t limit)
{
    if (a.count < 0) {
        return XM_BAD_PARAM;
    }
    if ((a.count > 0) && (a.data == nullptr)) {
        return XM_BAD_PARAM;
    }
    for (int64_t i = 0; i < a.count; ++i) {
        const int64_t v = IndexGet(a, i);
        if (v < 0) {
            return XM_BAD_PARAM;
        }
        if (v > limit) {
            return XM_BAD_PARAM;
        }
        if ((a.indexType == XM_INDEX_I32) && (v > kIndexI32Max)) {
            return XM_BAD_PARAM;   // I32 结构里的 INT32_MAX：超出留一格上界
        }
    }
    return XM_OK;
}

XmStatus ConvertIndexArray(const XmIndexArray& src, XmIndexArray& dst)
{
    for (int64_t i = 0; i < src.count; ++i) {
        const int64_t v = IndexGet(src, i);
        if ((v < 0) || (v > kIndexI32Max)) {
            return XM_BAD_PARAM;   // 负索引或超出 I32 留一格上界
        }
    }
    for (int64_t i = 0; i < src.count; ++i) {
        IndexSet(dst, i, IndexGet(src, i));
    }
    return XM_OK;
}

XmStatus CheckRowPtr(const XmIndexArray& rowPtr, int64_t nnz)
{
    if ((rowPtr.count <= 0) || (rowPtr.data == nullptr)) {
        return XM_BAD_PARAM;
    }
    int64_t prev = 0;
    for (int64_t i = 0; i < rowPtr.count; ++i) {
        const int64_t v = IndexGet(rowPtr, i);
        if (v < 0) {
            return XM_BAD_PARAM;
        }
        if ((rowPtr.indexType == XM_INDEX_I32) && (v > kIndexI32Max)) {
            return XM_BAD_PARAM;
        }
        if (i == 0) {
            if (v != 0) {
                return XM_BAD_PARAM;   // 行指针首项必须是 0
            }
        } else if (v < prev) {
            return XM_BAD_PARAM;       // 行指针必须单调不减
        }
        prev = v;
    }
    if (prev != nnz) {
        return XM_BAD_PARAM;           // 行指针末项必须等于非零元个数
    }
    return XM_OK;
}

bool HasNaN(const double* values, int64_t count)
{
    if (values == nullptr) {
        return false;
    }
    for (int64_t i = 0; i < count; ++i) {
        if (Xm_IsNaN(values[i])) {
            return true;
        }
    }
    return false;
}

bool HasInf(const double* values, int64_t count)
{
    if (values == nullptr) {
        return false;
    }
    for (int64_t i = 0; i < count; ++i) {
        if (Xm_IsInf(values[i])) {
            return true;
        }
    }
    return false;
}

// ── 确定性二叉堆 ─────────────────────────────────────────────────────────────

void NodeHeap::Init(void* buffer, int64_t capacity)
{
    m_data = static_cast<Entry*>(buffer);
    m_size = 0;
    m_cap  = capacity;
}

bool NodeHeap::Empty() const
{
    return m_size == 0;
}

int64_t NodeHeap::Size() const
{
    return m_size;
}

bool NodeHeap::Less(const Entry& a, const Entry& b)
{
    if (a.key != b.key) {
        return a.key < b.key;
    }
    return a.node < b.node;
}

void NodeHeap::SiftUp(int64_t pos)
{
    while (pos > 0) {
        const int64_t parent = (pos - 1) / 2;
        if (!Less(m_data[pos], m_data[parent])) {
            break;
        }
        const Entry tmp = m_data[pos];
        m_data[pos]     = m_data[parent];
        m_data[parent]  = tmp;
        pos              = parent;
    }
}

void NodeHeap::SiftDown(int64_t pos)
{
    for (;;) {
        const int64_t left  = (2 * pos) + 1;
        const int64_t right = left + 1;
        int64_t best        = pos;
        if ((left < m_size) && Less(m_data[left], m_data[best])) {
            best = left;
        }
        if ((right < m_size) && Less(m_data[right], m_data[best])) {
            best = right;
        }
        if (best == pos) {
            break;
        }
        const Entry tmp = m_data[pos];
        m_data[pos]     = m_data[best];
        m_data[best]    = tmp;
        pos              = best;
    }
}

void NodeHeap::Push(uint64_t key, int64_t node)
{
    if ((m_data == nullptr) || (m_size >= m_cap)) {
        return;   // 容量不足：调用方必须按边数预留容量（PERF：热点按 m+1 预留）
    }
    m_data[m_size].key  = key;
    m_data[m_size].node = node;
    SiftUp(m_size);
    ++m_size;
}

bool NodeHeap::Pop(uint64_t* key, int64_t* node)
{
    if (m_size == 0) {
        return false;
    }
    if (key != nullptr) {
        *key = m_data[0].key;
    }
    if (node != nullptr) {
        *node = m_data[0].node;
    }
    --m_size;
    if (m_size > 0) {
        m_data[0] = m_data[m_size];
        SiftDown(0);
    }
    return true;
}

} // namespace sparse
} // namespace xm

// ── 公共入口 ─────────────────────────────────────────────────────────────────

XmStatus XmSparse_IndexTypeFor(int64_t rows, int64_t cols, int64_t nnz, XmIndexType* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((rows < 0) || (cols < 0) || (nnz < 0)) {
        return XM_BAD_PARAM;
    }
    // 留一格：行指针长度 rows+1、列数、非零元数，三项皆须 ≤ INT32_MAX − 1。
    const bool fits32 = (rows <= (xm::sparse::kIndexI32Max - 1)) &&
                        (cols <= xm::sparse::kIndexI32Max) &&
                        (nnz <= xm::sparse::kIndexI32Max);
    *out = fits32 ? XM_INDEX_I32 : XM_INDEX_I64;
    return XM_OK;
}

XmStatus XmSparse_IndexArrayAlloc(XmIndexArray* out, int64_t count, XmIndexType type)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (count < 0) {
        return XM_BAD_PARAM;
    }
    if ((type != XM_INDEX_I32) && (type != XM_INDEX_I64)) {
        return XM_BAD_PARAM;
    }

    XmIndexArray tmp = {};
    tmp.indexType = type;
    tmp.count     = count;
    tmp.owned     = 1;
    if (count > 0) {
        int64_t bytes = 0;
        const XmStatus st = xm::sparse::CheckedBytes(count, xm::sparse::IndexWidth(type), &bytes);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        void* data = nullptr;
        const XmStatus st2 = XmMem_Alloc(static_cast<size_t>(bytes), &data);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
        std::memset(data, 0, static_cast<size_t>(bytes));
        tmp.data = data;
    }
    *out = tmp;
    return XM_OK;
}

void XmSparse_IndexArrayFree(XmIndexArray* arr)
{
    if (arr == nullptr) {
        return;
    }
    if ((arr->owned != 0) && (arr->data != nullptr)) {
        XmMem_Free(arr->data);
    }
    arr->data  = nullptr;
    arr->count = 0;
    arr->owned = 0;
}

XmStatus XmSparse_ConvertIndex(const XmIndexArray* src, XmIndexArray* dst, XmIndexType target)
{
    if ((src == nullptr) || (dst == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (dst->indexType != target) {
        return XM_BAD_PARAM;   // 目标宽度必须与调用方预分配时一致
    }
    if (dst->count < src->count) {
        return XM_BAD_PARAM;
    }
    if ((src->count > 0) && (src->data == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (target == XM_INDEX_I32) {
        // 先全检：溢出时目标数组保持调用方原值（不被部分写入）
        for (int64_t i = 0; i < src->count; ++i) {
            const int64_t v = xm::sparse::IndexGet(*src, i);
            if ((v < 0) || (v > xm::sparse::kIndexI32Max)) {
                return XM_BAD_PARAM;
            }
        }
    }
    for (int64_t i = 0; i < src->count; ++i) {
        xm::sparse::IndexSet(*dst, i, xm::sparse::IndexGet(*src, i));
    }
    return XM_OK;
}
