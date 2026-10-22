/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   GraphComponents.cpp
 *  模块:   sparse（L4 稀疏与图） / graph（连通分量与拓扑排序）
 *  职责:   弱连通分量（有向 / 无向）与有向图的拓扑排序
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 全部迭代式，禁深递归**（08 篇 §4.5）：连通分量用显式栈、拓扑排序用
 *      显式堆 ⇒ 百万级顶点不会爆栈。爆栈在调用方看来像"数值错误"（段错误），
 *      实则是实现选型问题 ⇒ 在实现层就不留这个坑。
 *
 *      **R2 分量编号与拓扑序都取"最小编号优先"**：连通分量按分量内最小顶点编号
 *      升序编号；拓扑序每次取**编号最小**的零入度顶点 ⇒ 同一输入的结果唯一、
 *      可复现（08 篇 §1.4：精确整数算法可逐位复现）。
 *
 *      **R3 有环 ⇒ XM_DOMAIN 且不写任何出参**（08 篇 §4.5）：拓扑序不存在必须
 *      **可区分于"排序失败"**；失败不写出参（22 篇 §3.1）⇒ 拓扑序在私有缓冲里
 *      排好，确认无环后才提交给调用方。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、sparse/formats、sparse/graph
 *  导出:   XmSparse_GraphComponents、XmSparse_GraphTopologicalOrder
 *  不变量: ① 分量编号从 0 起、按分量内最小顶点编号升序；② 拓扑序满足"每条边
 *          u→v 满足 u 在 v 之前"；③ 失败时不写任何出参
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 连通分量与拓扑序）
 *============================================================================*/
#include "XMath/Sparse/Graph.h"

#include "Sparse/Internal/XmI_Sparse.h"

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

} // namespace

XmStatus XmSparse_GraphComponents(const XmGraph* g, int64_t* component, int64_t* componentCount)
{
    if ((g == nullptr) || (g->adjacency == nullptr) || (component == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateMatrix(g->adjacency);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    const xm::sparse::GraphView out = xm::sparse::MakeView(*g->adjacency);
    const int64_t n                   = out.n;

    ArenaScope scope;
    if (scope.Get() == nullptr) {
        return XM_OOM;
    }
    xm::sparse::GraphView in;
    const bool useIn = (g->directed != 0);
    if (useIn) {
        const XmStatus rst = xm::sparse::BuildReverseView(*g->adjacency, scope.Get(), &in);
        if (!XM_SUCCEEDED(rst)) {
            return rst;
        }
    }

    int64_t* comp = nullptr;
    int64_t* stk  = nullptr;
    XmStatus st   = AllocI64(scope.Get(), n, &comp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &stk);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t v = 0; v < n; ++v) {
        comp[v] = -1;
    }

    int64_t ncomp = 0;
    for (int64_t s = 0; s < n; ++s) {
        if (comp[s] >= 0) {
            continue;
        }
        comp[s] = ncomp;
        int64_t top = 0;
        stk[top]     = s;
        ++top;
        while (top > 0) {
            --top;
            const int64_t u = stk[top];
            // 出边
            const int64_t beg = out.RowBegin(u);
            const int64_t end = out.RowEnd(u);
            for (int64_t k = beg; k < end; ++k) {
                const int64_t v = out.Col(k);
                if (comp[v] < 0) {
                    comp[v] = ncomp;
                    stk[top] = v;
                    ++top;
                }
            }
            // 入边（有向图的弱连通分量必须并上入边）
            if (useIn) {
                const int64_t ib = in.RowBegin(u);
                const int64_t ie = in.RowEnd(u);
                for (int64_t k = ib; k < ie; ++k) {
                    const int64_t v = in.Col(k);
                    if (comp[v] < 0) {
                        comp[v] = ncomp;
                        stk[top] = v;
                        ++top;
                    }
                }
            }
        }
        ++ncomp;
    }

    for (int64_t v = 0; v < n; ++v) {
        component[v] = comp[v];
    }
    if (componentCount != nullptr) {
        *componentCount = ncomp;
    }
    return XM_OK;
}

XmStatus XmSparse_GraphTopologicalOrder(const XmGraph* g, int64_t* order, int64_t* orderCount)
{
    if ((g == nullptr) || (g->adjacency == nullptr) || (order == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (g->directed == 0) {
        return XM_BAD_PARAM;   // 拓扑序只对有向图定义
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
    int64_t* indeg = nullptr;
    int64_t* out   = nullptr;
    XmStatus st   = AllocI64(scope.Get(), n, &indeg);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &out);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t v = 0; v < n; ++v) {
        indeg[v] = 0;
    }
    for (int64_t r = 0; r < n; ++r) {
        const int64_t beg = view.RowBegin(r);
        const int64_t end = view.RowEnd(r);
        for (int64_t k = beg; k < end; ++k) {
            ++indeg[view.Col(k)];
        }
    }

    // 零入度顶点用**编号最小优先**的堆（NodeHeap 的键取编号 ⇒ 字典序 = 编号序）
    void* heapRaw = nullptr;
    int64_t bytes = 0;
    st = xm::sparse::CheckedBytes(n + 1, static_cast<int64_t>(sizeof(xm::sparse::NodeHeap::Entry)),
                                   &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmArena_Alloc(scope.Get(), static_cast<size_t>(bytes), &heapRaw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    xm::sparse::NodeHeap heap;
    heap.Init(heapRaw, n + 1);
    for (int64_t v = 0; v < n; ++v) {
        if (indeg[v] == 0) {
            heap.Push(static_cast<uint64_t>(v), v);
        }
    }

    int64_t pos = 0;
    uint64_t key = 0;
    int64_t node = 0;
    while (heap.Pop(&key, &node)) {
        out[pos] = node;
        ++pos;
        const int64_t beg = view.RowBegin(node);
        const int64_t end = view.RowEnd(node);
        for (int64_t k = beg; k < end; ++k) {
            const int64_t v = view.Col(k);
            --indeg[v];
            if (indeg[v] == 0) {
                heap.Push(static_cast<uint64_t>(v), v);
            }
        }
    }
    if (pos != n) {
        return XM_DOMAIN;   // 有环 ⇒ 拓扑序不存在（不写任何出参）
    }
    for (int64_t v = 0; v < n; ++v) {
        order[v] = out[v];
    }
    if (orderCount != nullptr) {
        *orderCount = pos;
    }
    return XM_OK;
}
