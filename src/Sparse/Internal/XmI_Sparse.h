/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Sparse.h
 *  模块:   sparse（L4 稀疏与图） / internal（层内私有辅助）
 *  职责:   索引数组读写与宽度转换、溢出判据、确定性二叉堆与算术辅助
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 私有头不进公共 ABI**：按 01 篇 §7.2，层内私有头带 `XmI` 前缀并置于
 *      `src/Sparse/Internal/`，公共头永不包含它。
 *
 *      **R2 索引宽度是运行时属性 ⇒ 读写一律走带 `indexType` 分派的访问器**：
 *      公共 ABI 用 `void* + indexType` 承载宽度（08 篇 §2.1），层内所有索引访问
 *      都经 `IndexGet` / `IndexSet` ⇒ 宽度信息只在一处分派，不会出现"某处忘了
 *      按宽度解释"的静默错读。
 *
 *      **R3 确定性二叉堆而不是 `std::priority_queue`**：本层唯一的浮点复现风险
 *      点是 Dijkstra 的出队顺序（08 篇 §4.5）⇒ 堆必须按 `(dist, nodeId)` 字典序
 *      出队。`std::priority_queue` 的内部容器会**动态增长**（-fno-exceptions 下
 *      分配失败即 abort ⇒ 违反 08 篇 §5「分配失败返回 XM_OOM」），且其比较器
 *      语义不易审计 ⇒ 本层自持一个**定容、无分配**的堆，比较键是"非负 double
 *      的 IEEE-754 位型"（非负 ⇒ 位型序与数值序一致，22 篇 §4 禁浮点 `==`）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/precision、core/status、sparse/formats
 *  导出:   xm::sparse 命名空间下的索引访问器、溢出判据辅助与 NodeHeap
 *  不变量: ① IndexGet/IndexSet 的读写宽度恒与 `indexType` 一致；
 *          ② NodeHeap 的出队顺序恒为 (key, node) 字典序；③ CheckedBytes 在
 *          乘积溢出 int64 时返回 XM_BAD_PARAM（不产生截断值）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 层内私有辅助）
 *============================================================================*/
#ifndef XMATH_SPARSE_INTERNAL_XMI_SPARSE_H
#define XMATH_SPARSE_INTERNAL_XMI_SPARSE_H

#include <stdint.h>

#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Sparse/Formats.h"

namespace xm {
namespace sparse {

/// I32 索引的留一格上界（08 篇 §2.1：`INT32_MAX − 1`，防 `ptr[i+1] + 1` 类溢出）
constexpr int64_t kIndexI32Max = 2147483646;

/// 索引元素宽度（字节）
inline int64_t IndexWidth(XmIndexType type)
{
    return (type == XM_INDEX_I32) ? 4 : 8;
}

/// 索引数组占用的字节数
inline int64_t IndexBytes(const XmIndexArray& a)
{
    return a.count * IndexWidth(a.indexType);
}

/// 读索引元素（按 `indexType` 分派）
inline int64_t IndexGet(const XmIndexArray& a, int64_t i)
{
    if (a.indexType == XM_INDEX_I32) {
        return static_cast<int64_t>(static_cast<const int32_t*>(a.data)[i]);
    }
    return static_cast<const int64_t*>(a.data)[i];
}

/// 写索引元素（按 `indexType` 分派）
inline void IndexSet(XmIndexArray& a, int64_t i, int64_t v)
{
    if (a.indexType == XM_INDEX_I32) {
        static_cast<int32_t*>(a.data)[i] = static_cast<int32_t>(v);
        return;
    }
    static_cast<int64_t*>(a.data)[i] = v;
}

/// 带溢出保护的字节数换算（count * width）
/// @note 溢出即 XM_BAD_PARAM：返回**截断的**字节数会让后续分配偏小 ⇒ 越界写。
XmStatus CheckedBytes(int64_t count, int64_t width, int64_t* bytes);

/// 校验索引数组：元素 ∈ [0, limit]，且不超过 I32 留一格上界
XmStatus CheckIndexArray(const XmIndexArray& a, int64_t limit);

/// 宽度转换（目标已按目标宽度分配好容量；溢出时不写目标）
XmStatus ConvertIndexArray(const XmIndexArray& src, XmIndexArray& dst);

/// 校验行指针：长度匹配、首项为 0、单调不减、末项等于 nnz
XmStatus CheckRowPtr(const XmIndexArray& rowPtr, int64_t nnz);

/// 值数组是否含 NaN（03 篇 §5.1：NaN 判坏参数）
bool HasNaN(const double* values, int64_t count);

/// 值数组是否含 ±Inf（供调用方按定义域分判）
bool HasInf(const double* values, int64_t count);

/// 确定性二叉堆：键 = 非负 double 的 IEEE-754 位型，值 = 顶点编号
/// @note **定容、无分配**：存储由调用方（Arena）提供 ⇒ 分配失败不会在堆里发生。
/// @note 出队顺序恒为 `(key, node)` 字典序 ⇒ 与堆的内部布局无关（可复现）。
class NodeHeap {
public:
    struct Entry {
        uint64_t key;  ///< 距离的位型（非负 ⇒ 位型序 = 数值序）
        int64_t  node; ///< 顶点编号
    };

    /// 绑定存储（buffer 至少能放 capacity 个 Entry）
    void Init(void* buffer, int64_t capacity);

    /// 是否为空
    bool Empty() const;

    /// 当前元素个数
    int64_t Size() const;

    /// 入堆（键值相同则按节点编号定序）
    void Push(uint64_t key, int64_t node);

    /// 出堆（堆空时返回 false）
    bool Pop(uint64_t* key, int64_t* node);

private:
    static bool Less(const Entry& a, const Entry& b);
    void SiftUp(int64_t pos);
    void SiftDown(int64_t pos);

    Entry*  m_data = nullptr;
    int64_t m_size  = 0;
    int64_t m_cap   = 0;
};

/// 邻接视图：把 CSR 邻接（行指针 + 邻居索引 + 边权）包成统一的只读访问面
/// @note 索引宽度由 `rowPtr` / `colIdx` 各自的 `indexType` 决定 ⇒ 视图对
///       I32 与 I64 邻接**同样适用**（层内不因宽度分叉出两套代码）。
struct GraphView {
    const XmIndexArray* rowPtr = nullptr; ///< 行指针（长度 n+1）
    const XmIndexArray* colIdx = nullptr; ///< 邻居索引（长度 nnz）
    const double*        values = nullptr; ///< 边权（可为 NULL ⇒ 权重取 1.0）
    int64_t              n      = 0;      ///< 顶点数
    int64_t              nnz    = 0;      ///< 邻接条目数

    /// 行起点
    int64_t RowBegin(int64_t r) const;
    /// 行终点（不含）
    int64_t RowEnd(int64_t r) const;
    /// 第 k 个邻居的编号
    int64_t Col(int64_t k) const;
    /// 第 k 条边的权（无值数组时取 1.0）
    double Val(int64_t k) const;
};

/// 由稀疏矩阵（CSR 或 CSC）构造邻接视图
/// @note CSC 的列指针语义与 CSR 的行指针不同 ⇒ 本函数只接受 CSR。
GraphView MakeView(const XmSparseMatrix& m);

/// 构造**反向**邻接视图（每个顶点的入边）；存储落在调用方给的 Arena 上
/// @note 用于有向图的弱连通分量（出边 + 入边都算连通）与入度统计。
XmStatus BuildReverseView(const XmSparseMatrix& m, XmArena* arena, GraphView* out);

} // namespace sparse
} // namespace xm

#endif /* XMATH_SPARSE_INTERNAL_XMI_SPARSE_H */
