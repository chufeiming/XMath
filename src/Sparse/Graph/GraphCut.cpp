/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   GraphCut.cpp
 *  模块:   sparse（L4 稀疏与图） / graph（割点与桥）
 *  职责:   割点与桥的迭代式 Tarjan（判据：low[] 与 DFS 树）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 迭代式，禁深递归**：DFS 树的深度由**用户数据**决定 ⇒ 递归实现的栈深
 *      不可控 ⇒ 百万级顶点上会爆栈，而爆栈在调用方看来像"数值错误"（段错误），
 *      实则是实现选型问题（08 篇 §4.5）。⇒ 本实现用**显式工作栈**（一个 int64
 *      数组）+ 每行的扫描游标把递归帧显式化，**不递归、不为每帧分配内存**。
 *
 *      **R2 判桥必须区分「父边」与「所有连向父亲的边」**：Tarjan 的经典坑。多重图
 *      （本层的邻接允许**重边**）里 u–v 有两条平行边时，删掉任意一条都**不断开**
 *      ⇒ 二者**都不是桥**。⇒ 判桥时**只跳过一条父边**（DFS 树边的那一条），其余
 *      连向父亲的边照常算作回边 ⇒ `low[u] <= disc[parent]` ⇒ 正确地判"不是桥"。
 *
 *      **R3 自环与孤立顶点的判据**：自环**既不是桥**、也**不影响割点**（删掉自环
 *      不改变连通性；自环在 DFS 里只给出 `low[u] <= disc[u]` 的恒等更新）；**孤立
 *      顶点不是割点**（删掉它只是减少一个连通分量 ⇒ 分量数不增）。这两条写进了
 *      公共头注释——调用方要能据此判自己的结果对不对。
 *
 *      **R4 输出顺序固定 ⇒ 结果可复现**：割点按编号升序；桥按 (起点, 终点) 升序且
 *      起点 <= 终点（同一条无向边的两个方向归一为一条）⇒ 同一输入两次调用逐项相同
 *      （08 篇 §1.4：精确整数算法可逐位复现）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、sparse/formats、sparse/graph
 *  导出:   XmSparse_CutVerticesAndBridges、XmSparse_CutResultFree
 *  不变量: ① 割点 / 桥只对**无向图**定义（有向图判坏参数）；② 失败时不写
 *          `result`（22 篇 §3.1）；③ 结果数组由本层拥有并释放
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（L4-T4：L4 稀疏与图层第四波 —— 割点与桥）
 *============================================================================*/
#include "XMath/Sparse/Graph.h"

#include "Sparse/Internal/XmI_Sparse.h"

#include <algorithm>

namespace {

/// 作用域 Arena（异常禁用 ⇒ 用析构保证释放路径唯一；与 GraphComponents.cpp 同款）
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

/// 从 Arena 取一块 int64 缓冲（count == 0 时成功且 *out == NULL）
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

/// 从 Arena 取一块 uint8 缓冲（count == 0 时成功且 *out == NULL）
XmStatus AllocU8(XmArena* arena, int64_t count, uint8_t** out)
{
    int64_t bytes = 0;
    const XmStatus st = xm::sparse::CheckedBytes(count, 1, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    void* raw = nullptr;
    const XmStatus st2 = XmArena_Alloc(arena, static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    *out = static_cast<uint8_t*>(raw);
    return XM_OK;
}

/// 堆上取一块 int64 缓冲（count == 0 时成功且 *out == NULL）
XmStatus AllocHeapI64(int64_t count, int64_t** out)
{
    int64_t bytes = 0;
    const XmStatus st = xm::sparse::CheckedBytes(count, 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    void* raw = nullptr;
    const XmStatus st2 = XmMem_Alloc(static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    *out = static_cast<int64_t*>(raw);
    return XM_OK;
}

/// 一条桥边（归一为 起点 <= 终点）
struct BridgePair {
    int64_t from;  ///< 起点
    int64_t to;    ///< 终点
};

/// 桥边收集区排序谓词（按 (起点, 终点) 升序）
bool BridgeLess(const BridgePair& a, const BridgePair& b)
{
    if (a.from != b.from) {
        return a.from < b.from;
    }
    return a.to < b.to;
}

/// 从 Arena 取一块桥边收集区
XmStatus AllocBridges(XmArena* arena, int64_t count, BridgePair** out)
{
    int64_t bytes = 0;
    const XmStatus st = xm::sparse::CheckedBytes(count, static_cast<int64_t>(sizeof(BridgePair)), &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    void* raw = nullptr;
    const XmStatus st2 = XmArena_Alloc(arena, static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    *out = static_cast<BridgePair*>(raw);
    return XM_OK;
}

/// Tarjan 工作区（全部定容 ⇒ 分配失败只发生在开工前）
struct CutWorkspace {
    int64_t*    disc       = nullptr;  ///< DFS 发现次序（0 = 未访问）
    int64_t*    low        = nullptr;  ///< 可回溯到的最小发现次序
    int64_t*    parent     = nullptr;  ///< DFS 树父节点（-1 = 根）
    int64_t*    cursor     = nullptr;  ///< 每行的邻接扫描游标
    int64_t*    childCount = nullptr;  ///< DFS 树孩子数
    int64_t*    stack      = nullptr;  ///< 显式工作栈
    uint8_t*    skipParent = nullptr;  ///< 是否已跳过一条父边（平行边判据）
    uint8_t*    isCut      = nullptr;  ///< 是否为割点
    BridgePair* bridges    = nullptr;  ///< 桥边收集区
    int64_t     n           = 0;       ///< 顶点数
    int64_t     bridgeCount = 0;       ///< 已收集的桥边数
};

/// 分配工作区（一次失败即整体失败 ⇒ 调用方不必逐块回收）
XmStatus AllocWorkspace(XmArena* arena, int64_t n, CutWorkspace* w)
{
    w->n = n;
    XmStatus st = AllocI64(arena, n, &w->disc);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(arena, n, &w->low);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(arena, n, &w->parent);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(arena, n, &w->cursor);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(arena, n, &w->childCount);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(arena, n, &w->stack);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocU8(arena, n, &w->skipParent);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocU8(arena, n, &w->isCut);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    // 桥边数 <= DFS 树边数 <= n-1 ⇒ n + 1 个槽位足够（留一格防 off-by-one）
    st = AllocBridges(arena, n + 1, &w->bridges);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return XM_OK;
}

/// 迭代式 Tarjan 主循环（显式工作栈；不递归）
///
/// 判据：
///   · 桥：(p, u) 是桥 ⇔ low[u] > disc[p]（p = u 的 DFS 树父）；
///   · 割点（非根）：存在 DFS 树孩子 c 使 low[c] >= disc[u]；
///   · 割点（根）：DFS 树孩子数 >= 2。
void TarjanCut(const xm::sparse::GraphView& view, CutWorkspace* w)
{
    const int64_t n = w->n;
    int64_t timer   = 0;
    // 工作区必须**先清零**：`disc == 0` 是"未访问"的判据、`isCut` 是布尔标记 ⇒
    // 留着 Arena 的未初始化内容 ⇒ 未访问的顶点会被误判为已访问、割点标记会带上
    // 随机位 ⇒ 结果随机漂移（这类缺陷不会编译报错、只会让结果"看起来有点怪"）。
    for (int64_t v = 0; v < n; ++v) {
        w->disc[v]       = 0;
        w->low[v]        = 0;
        w->parent[v]     = -1;
        w->cursor[v]     = 0;
        w->childCount[v] = 0;
        w->skipParent[v] = 0;
        w->isCut[v]      = 0;
    }
    for (int64_t s = 0; s < n; ++s) {
        if (w->disc[s] != 0) {
            continue;
        }
        int64_t top    = 0;
        w->stack[top]  = s;
        ++top;
        w->disc[s]     = ++timer;
        w->low[s]      = w->disc[s];
        w->parent[s]   = -1;
        w->cursor[s]   = view.RowBegin(s);
        w->childCount[s] = 0;
        w->skipParent[s] = 0;
        while (top > 0) {
            const int64_t u   = w->stack[top - 1];
            const int64_t end = view.RowEnd(u);
            if (w->cursor[u] < end) {
                const int64_t v = view.Col(w->cursor[u]);
                ++w->cursor[u];
                if ((v == w->parent[u]) && (w->skipParent[u] == 0)) {
                    // 只跳过**一条**父边；其余连向父亲的边算回边（平行边判据，R2）
                    w->skipParent[u] = 1;
                    continue;
                }
                if (w->disc[v] == 0) {
                    w->parent[v]     = u;
                    ++w->childCount[u];
                    w->disc[v]       = ++timer;
                    w->low[v]        = w->disc[v];
                    w->cursor[v]     = view.RowBegin(v);
                    w->skipParent[v] = 0;
                    w->stack[top]    = v;
                    ++top;
                } else if (w->disc[v] < w->low[u]) {
                    w->low[u] = w->disc[v];   // 回边
                }
            } else {
                // u 收尾：把 low[u] 传给父节点 p，并就地判定桥与割点
                --top;
                const int64_t p = w->parent[u];
                if (p >= 0) {
                    if (w->low[u] > w->disc[p]) {
                        const int64_t a = (p < u) ? p : u;
                        const int64_t b = (p < u) ? u : p;
                        w->bridges[w->bridgeCount].from = a;
                        w->bridges[w->bridgeCount].to   = b;
                        ++w->bridgeCount;
                    }
                    if ((w->parent[p] >= 0) && (w->low[u] >= w->disc[p])) {
                        w->isCut[p] = 1;   // 非根的割点判据
                    }
                    if (w->low[u] < w->low[p]) {
                        w->low[p] = w->low[u];
                    }
                }
            }
        }
        if (w->childCount[s] >= 2) {
            w->isCut[s] = 1;   // 根的割点判据
        }
    }
}

} // namespace

XmStatus XmSparse_CutVerticesAndBridges(const XmGraph* g, XmSparseCutResult* result)
{
    if ((g == nullptr) || (g->adjacency == nullptr) || (result == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (g->directed != 0) {
        return XM_BAD_PARAM;   // 割点 / 桥只对无向图定义（口径同拓扑序对无向图的处理）
    }
    const XmStatus vst = XmSparse_ValidateMatrix(g->adjacency);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    const xm::sparse::GraphView view = xm::sparse::MakeView(*g->adjacency);
    const int64_t n                    = view.n;

    ArenaScope scope;
    if (scope.Get() == nullptr) {
        return XM_OOM;
    }
    CutWorkspace w = {};
    const XmStatus wst = AllocWorkspace(scope.Get(), n, &w);
    if (!XM_SUCCEEDED(wst)) {
        return XM_OOM;
    }

    // 结果数组：堆分配（生命周期超出本调用 ⇒ 由 XmSparse_CutResultFree 释放）
    int64_t* cutV   = nullptr;
    int64_t* bFrom  = nullptr;
    int64_t* bTo    = nullptr;
    XmStatus st = AllocHeapI64(n, &cutV);
    if (!XM_SUCCEEDED(st)) {
        return XM_OOM;
    }
    st = AllocHeapI64(n + 1, &bFrom);
    if (!XM_SUCCEEDED(st)) {
        XmMem_Free(cutV);
        return XM_OOM;
    }
    st = AllocHeapI64(n + 1, &bTo);
    if (!XM_SUCCEEDED(st)) {
        XmMem_Free(cutV);
        XmMem_Free(bFrom);
        return XM_OOM;
    }

    TarjanCut(view, &w);

    // 割点：按编号升序
    int64_t cutCount = 0;
    for (int64_t v = 0; v < n; ++v) {
        if (w.isCut[v] != 0) {
            cutV[cutCount] = v;
            ++cutCount;
        }
    }
    // 桥：按 (起点, 终点) 升序（起点 <= 终点）
    std::sort(w.bridges, w.bridges + w.bridgeCount, BridgeLess);
    for (int64_t i = 0; i < w.bridgeCount; ++i) {
        bFrom[i] = w.bridges[i].from;
        bTo[i]   = w.bridges[i].to;
    }

    XmSparseCutResult out = {};
    out.structSize     = sizeof(XmSparseCutResult);
    out.cutVertexCount = cutCount;
    out.cutVertices    = cutV;
    out.bridgeCount    = w.bridgeCount;
    out.bridgeFrom     = bFrom;
    out.bridgeTo       = bTo;
    *result            = out;
    return XM_OK;
}

void XmSparse_CutResultFree(XmSparseCutResult* result)
{
    if (result == nullptr) {
        return;
    }
    if (result->cutVertices != nullptr) {
        XmMem_Free(result->cutVertices);
        result->cutVertices = nullptr;
    }
    if (result->bridgeFrom != nullptr) {
        XmMem_Free(result->bridgeFrom);
        result->bridgeFrom = nullptr;
    }
    if (result->bridgeTo != nullptr) {
        XmMem_Free(result->bridgeTo);
        result->bridgeTo = nullptr;
    }
    result->cutVertexCount = 0;
    result->bridgeCount    = 0;
}
