/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   GraphShortest.cpp
 *  模块:   sparse（L4 稀疏与图） / path（最短路径）
 *  职责:   Dijkstra（非负权）与 Bellman–Ford（含负环检出）的实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 出队顺序是本层唯一的浮点复现风险点**：优先队列按 **`(dist, nodeId)`
 *      字典序**出队 ⇒ 距离相等时编号小者先出 ⇒ 结果与堆实现无关、逐位可复现
 *      （08 篇 §4.5）。比较键用**非负 double 的 IEEE-754 位型**（非负 ⇒ 位型序
 *      = 数值序）⇒ 绕开 22 篇 §4 禁用的浮点 `==`。
 *
 *      **R2 负权与负环必须可区分**：Dijkstra 遇负权 ⇒ `XM_DOMAIN`（**不是**
 *      "算出负距离"）；Bellman–Ford 检出负环 ⇒ 本层专有码
 *      `XM_SPARSE_NEGATIVE_CYCLE`（与 `XM_DOMAIN` 可区分，08 篇 §6 锚点 16）。
 *
 *      **R3 松弛顺序固定**：Bellman–Ford 按**起点编号升序**遍历每一轮
 *      （08 篇 §4.5）⇒ 浮点加和顺序固定 ⇒ 结果可复现。两段算法的结果缓冲都在
 *      私有缓冲里算好，**成功后才提交**（失败不写出参，22 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/precision、core/status、sparse/graph、sparse/path
 *  导出:   XmSparse_ShortestPathDijkstra、XmSparse_ShortestPathBellmanFord
 *  不变量: ① 不可达顶点距离为 +Inf；② 前驱为 -1 表示无前驱；③ 同输入两次调用
 *          结果逐位相同
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 最短路径）
 *============================================================================*/
#include "XMath/Sparse/Path.h"

#include "Sparse/Internal/XmI_Sparse.h"

#include <bit>
#include <limits>

namespace {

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

/// 从 Arena 取一块 int64 缓冲
XmStatus AllocI64(XmArena* arena, int64_t count, int64_t** out)
{
    int64_t bytes = 0;
    const XmStatus st = xm::sparse::CheckedBytes(count, 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    void* raw = nullptr;
    const XmStatus st2 = XmArena_Alloc(arena, static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    *out = static_cast<int64_t*>(raw);
    return XM_OK;
}

/// 从 Arena 取一块 double 缓冲
XmStatus AllocF64(XmArena* arena, int64_t count, double** out)
{
    int64_t bytes = 0;
    const XmStatus st = xm::sparse::CheckedBytes(count, 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    void* raw = nullptr;
    const XmStatus st2 = XmArena_Alloc(arena, static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    *out = static_cast<double*>(raw);
    return XM_OK;
}

/// 距离的排序键（非负 ⇒ 位型序 = 数值序；NaN 不会出现，见 R1）
uint64_t DistKey(double d)
{
    return std::bit_cast<uint64_t>(d);
}

} // namespace

XmStatus XmSparse_ShortestPathDijkstra(const XmGraph* g, int64_t source, double* distance,
                                        int64_t* predecessor)
{
    if ((g == nullptr) || (g->adjacency == nullptr) || (distance == nullptr) ||
        (predecessor == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateMatrix(g->adjacency);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    const xm::sparse::GraphView view = xm::sparse::MakeView(*g->adjacency);
    const int64_t n                    = view.n;
    if ((source < 0) || (source >= n)) {
        return XM_BAD_PARAM;
    }
    // 权值守卫：NaN 判坏参数；负权判值域外（Dijkstra 不适用）
    for (int64_t r = 0; r < n; ++r) {
        const int64_t beg = view.RowBegin(r);
        const int64_t end = view.RowEnd(r);
        for (int64_t k = beg; k < end; ++k) {
            const double w = view.Val(k);
            if (Xm_IsNaN(w)) {
                return XM_BAD_PARAM;
            }
            if (w < 0.0) {
                return XM_DOMAIN;   // 负权 ⇒ 不是"算出负距离"，是算法不适用
            }
        }
    }

    ArenaScope scope;
    if (scope.Get() == nullptr) {
        return XM_OOM;
    }
    double* dist = nullptr;
    int64_t* pred = nullptr;
    XmStatus st = AllocF64(scope.Get(), n, &dist);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &pred);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t v = 0; v < n; ++v) {
        dist[v] = std::numeric_limits<double>::infinity();
        pred[v] = -1;
    }
    dist[source] = 0.0;

    // 堆容量：每条边至多入堆一次 ⇒ 条目数 + 1 足够
    void* heapRaw = nullptr;
    int64_t bytes = 0;
    st = xm::sparse::CheckedBytes(view.nnz + 1,
                                   static_cast<int64_t>(sizeof(xm::sparse::NodeHeap::Entry)), &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmArena_Alloc(scope.Get(), static_cast<size_t>(bytes), &heapRaw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    xm::sparse::NodeHeap heap;
    heap.Init(heapRaw, view.nnz + 1);
    heap.Push(DistKey(0.0), source);

    uint64_t key  = 0;
    int64_t  node = 0;
    while (heap.Pop(&key, &node)) {
        if (key != DistKey(dist[node])) {
            continue;   // 过期条目（距离已被更短的路径改写）
        }
        const int64_t beg = view.RowBegin(node);
        const int64_t end = view.RowEnd(node);
        for (int64_t k = beg; k < end; ++k) {
            const int64_t v = view.Col(k);
            const double nd  = dist[node] + view.Val(k);
            if (nd < dist[v]) {
                dist[v] = nd;
                pred[v] = node;
                heap.Push(DistKey(nd), v);
            }
        }
    }

    for (int64_t v = 0; v < n; ++v) {
        distance[v]    = dist[v];
        predecessor[v] = pred[v];
    }
    return XM_OK;
}

XmStatus XmSparse_ShortestPathBellmanFord(const XmGraph* g, int64_t source, double* distance,
                                           int64_t* predecessor)
{
    if ((g == nullptr) || (g->adjacency == nullptr) || (distance == nullptr) ||
        (predecessor == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateMatrix(g->adjacency);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    const xm::sparse::GraphView view = xm::sparse::MakeView(*g->adjacency);
    const int64_t n                    = view.n;
    if ((source < 0) || (source >= n)) {
        return XM_BAD_PARAM;
    }
    for (int64_t r = 0; r < n; ++r) {
        const int64_t beg = view.RowBegin(r);
        const int64_t end = view.RowEnd(r);
        for (int64_t k = beg; k < end; ++k) {
            if (Xm_IsNaN(view.Val(k))) {
                return XM_BAD_PARAM;
            }
        }
    }

    ArenaScope scope;
    if (scope.Get() == nullptr) {
        return XM_OOM;
    }
    double* dist = nullptr;
    int64_t* pred = nullptr;
    XmStatus st = AllocF64(scope.Get(), n, &dist);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &pred);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t v = 0; v < n; ++v) {
        dist[v] = std::numeric_limits<double>::infinity();
        pred[v] = -1;
    }
    dist[source] = 0.0;

    // 松弛：按起点编号升序遍历（08 篇 §4.5 的固定顺序）
    for (int64_t iter = 0; iter < (n - 1); ++iter) {
        bool changed = false;
        for (int64_t u = 0; u < n; ++u) {
            if (Xm_IsInf(dist[u])) {
                continue;   // 不可达
            }
            const int64_t beg = view.RowBegin(u);
            const int64_t end = view.RowEnd(u);
            for (int64_t k = beg; k < end; ++k) {
                const int64_t v = view.Col(k);
                const double nd  = dist[u] + view.Val(k);
                if (nd < dist[v]) {
                    dist[v] = nd;
                    pred[v] = u;
                    changed = true;
                }
            }
        }
        if (!changed) {
            break;
        }
    }
    // 负环检出：第 n 轮仍可松弛 ⇒ 存在从源点可达的负环
    for (int64_t u = 0; u < n; ++u) {
        if (Xm_IsInf(dist[u])) {
            continue;
        }
        const int64_t beg = view.RowBegin(u);
        const int64_t end = view.RowEnd(u);
        for (int64_t k = beg; k < end; ++k) {
            const int64_t v = view.Col(k);
            const double nd  = dist[u] + view.Val(k);
            if (nd < dist[v]) {
                return XM_SPARSE_NEGATIVE_CYCLE;   // 专门的失败码（与 XM_DOMAIN 可区分）
            }
        }
    }

    for (int64_t v = 0; v < n; ++v) {
        distance[v]    = dist[v];
        predecessor[v] = pred[v];
    }
    return XM_OK;
}
