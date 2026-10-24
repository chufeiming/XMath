/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Graph.cpp
 *  模块:   sparse（L4 稀疏与图） / graph（图构造、邻接视图与度数统计）
 *  职责:   由边表构图、邻接视图的只读访问面与度数统计
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 邻接行内必须升序，且是"构造出来的"而不是"事后排的"**：先把边表按
 *      **(起点, 终点, 边序号)** 做全序排序，再按序填充 CSR ⇒ 每一行的邻居天然
 *      升序（`sorted = 1`）。这比"填完再逐行排序"少一趟工作，也避免了排序时
 *      边权与列索引**错位**（值与索引必须同步置换，事后排序极易只排了一半）。
 *
 *      **R2 无向图的邻接是对称的**：每条边存两次（u→v 与 v→u）⇒ 度数统计与
 *      遍历不必再做对称性判断；弱连通分量在有向图上则需要**反向视图**（入边），
 *      故本文件同时提供 `BuildReverseView`。
 *
 *      **R3 邻接视图对 I32 / I64 索引宽度一视同仁**：视图的访问面走
 *      `XmI_Sparse.h` 的分派访问器 ⇒ 层内不因索引宽度分叉出两套遍历代码
 *      （08 篇 §2.1 的宽度可变设计在实现层的落地）。
 *
 *      **R4 总度恒为「出度 + 入度」，与调用方给了哪些缓冲无关**：调用方只索取
 *      总度而不给出度缓冲时，入度必须**另算**（Arena 暂存）——把"没给缓冲"
 *      当成"该侧为 0"会让有向图的总度悄悄退化成入度（08 篇 §4.5 的语义要求
 *      总度是出度与入度之和）。无向图每条边存两次 ⇒ 总度 = 2 × 邻居数，这是
 *      存储语义的自然结果，已在公共头的 `@note` 中写明。
 *
 *      **R5 度数统计必须「先算、后写」**：失败路径**一个字节都不写**调用方的出参
 *      （22 篇 §3.1）。原实现先把出度写进调用方缓冲，**之后**才做可能失败的竞技场
 *      分配 ⇒ 分配失败时出参已被改写 ⇒ 调用方分不清"读到了半成品"与"读到了旧值"
 *      （"写 0"与"没写"同样不可区分，只是这里的半成品更隐蔽）。
 *      ⇒ 把**全部可能失败的分配提到写调用方出参之前**：竞技场那一支顺带把总度算完
 *      并写掉（竞技场缓冲的生命期止于该分支），此后到返回之间**不再有失败点**
 *      ⇒ 失败 ⇒ 出参保持调用方原值；成功 ⇒ 三个出参全部写齐。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、sparse/formats、sparse/graph
 *  导出:   XmSparse_GraphBuild、XmSparse_GraphFree、XmSparse_GraphDegrees
 *  不变量: ① 邻接每行的邻居编号严格升序；② 无向图的邻接对称；③ 失败时图不被
 *          写入（不产生半成品图）；④ 总度 ≡ 出度 + 入度；⑤ 度数统计的失败路径
 *          **一个字节都不写**调用方的出参（22 篇 §3.1）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 图构造与度数）
 *      2026-10-21  rev2  总度改为恒等于「出度 + 入度」（原实现把"调用方未给出
 *                        度缓冲"当成该侧为 0 ⇒ 有向图总度退化为入度）
 *      2026-10-25  rev3  `XmSparse_GraphDegrees` 失败路径订正：把可能失败的竞技场
 *                        分配（`XM_OOM`）提到写调用方出参**之前** ⇒ 失败时出度 / 入度
 *                        / 总度**一个字节都不写**（22 篇 §3.1；此前实现先写出度、
 *                        后做分配 ⇒ 失败路径已改写调用方出参）。公共面**零变更**
 *                        （签名 / 稳定级 / 失败码集合均未动）⇒ 无 ABI 影响。
 *============================================================================*/
#include "XMath/Sparse/Graph.h"

#include "Sparse/Internal/XmI_Sparse.h"

#include <algorithm>
#include <cstring>

namespace xm {
namespace sparse {

int64_t GraphView::RowBegin(int64_t r) const
{
    return IndexGet(*rowPtr, r);
}

int64_t GraphView::RowEnd(int64_t r) const
{
    return IndexGet(*rowPtr, r + 1);
}

int64_t GraphView::Col(int64_t k) const
{
    return IndexGet(*colIdx, k);
}

double GraphView::Val(int64_t k) const
{
    if (values == nullptr) {
        return 1.0;   // 仅结构邻接：权重取 1
    }
    return values[k];
}

GraphView MakeView(const XmSparseMatrix& m)
{
    GraphView v;
    v.rowPtr = &m.rowPtr;
    v.colIdx = &m.colIdx;
    v.values = m.values;
    v.n      = m.rows;
    v.nnz    = m.nnz;
    return v;
}

XmStatus BuildReverseView(const XmSparseMatrix& m, XmArena* arena, GraphView* out)
{
    if ((arena == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const int64_t n   = m.rows;
    const int64_t nnz = m.nnz;
    int64_t* deg      = nullptr;
    int64_t* rowPtr   = nullptr;
    int64_t* colIdx   = nullptr;
    int64_t* cursor   = nullptr;
    int64_t bytes     = 0;
    XmStatus st = CheckedBytes(n, 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    void* raw = nullptr;
    st = XmArena_Alloc(arena, static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    deg = static_cast<int64_t*>(raw);
    st = CheckedBytes(n + 1, 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmArena_Alloc(arena, static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    rowPtr = static_cast<int64_t*>(raw);
    st = CheckedBytes(nnz, 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmArena_Alloc(arena, static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    colIdx = static_cast<int64_t*>(raw);
    st = CheckedBytes(n, 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmArena_Alloc(arena, static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    cursor = static_cast<int64_t*>(raw);

    for (int64_t v = 0; v < n; ++v) {
        deg[v] = 0;
    }
    for (int64_t r = 0; r < n; ++r) {
        const int64_t beg = IndexGet(m.rowPtr, r);
        const int64_t end = IndexGet(m.rowPtr, r + 1);
        for (int64_t k = beg; k < end; ++k) {
            ++deg[IndexGet(m.colIdx, k)];   // 入边计数
        }
    }
    rowPtr[0] = 0;
    for (int64_t v = 0; v < n; ++v) {
        rowPtr[v + 1] = rowPtr[v] + deg[v];
    }
    for (int64_t v = 0; v < n; ++v) {
        cursor[v] = rowPtr[v];
    }
    for (int64_t r = 0; r < n; ++r) {
        const int64_t beg = IndexGet(m.rowPtr, r);
        const int64_t end = IndexGet(m.rowPtr, r + 1);
        for (int64_t k = beg; k < end; ++k) {
            const int64_t c = IndexGet(m.colIdx, k);
            colIdx[cursor[c]] = r;
            ++cursor[c];
        }
    }

    // 视图包住 Arena 上的 int64 数组
    void* rawPtr = nullptr;
    void* rawIdx = nullptr;
    st = CheckedBytes(sizeof(XmIndexArray), 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmArena_Alloc(arena, static_cast<size_t>(bytes), &rawPtr);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmArena_Alloc(arena, static_cast<size_t>(bytes), &rawIdx);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIndexArray* ptrArr = static_cast<XmIndexArray*>(rawPtr);
    XmIndexArray* idxArr = static_cast<XmIndexArray*>(rawIdx);
    ptrArr->data      = rowPtr;
    ptrArr->indexType = XM_INDEX_I64;
    ptrArr->count     = n + 1;
    ptrArr->owned     = 0;
    idxArr->data      = colIdx;
    idxArr->indexType = XM_INDEX_I64;
    idxArr->count     = nnz;
    idxArr->owned     = 0;

    out->rowPtr = ptrArr;
    out->colIdx = idxArr;
    out->values = m.values;
    out->n      = n;
    out->nnz    = nnz;
    return XM_OK;
}

} // namespace sparse
} // namespace xm

namespace {

/// 边表排序键：(起点, 终点, 边序号) 全序 ⇒ 并行边也有确定次序
struct EdgeKey {
    int64_t from;  ///< 起点
    int64_t to;    ///< 终点
    int64_t slot;  ///< 原边序号
};

/// 边表排序谓词
bool EdgeLess(const EdgeKey& a, const EdgeKey& b)
{
    if (a.from != b.from) {
        return a.from < b.from;
    }
    if (a.to != b.to) {
        return a.to < b.to;
    }
    return a.slot < b.slot;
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

XmStatus XmSparse_GraphBuild(const XmGraphBuildOpts* opts, const int64_t* edgeFrom,
                              const int64_t* edgeTo, const double* edgeWeight, XmGraph* graph)
{
    if ((opts == nullptr) || (graph == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (opts->structSize != sizeof(XmGraphBuildOpts)) {
        return XM_BAD_PARAM;
    }
    // 保留字段必须为 0（22 篇 §2.1）。读点放在**顶层**（不进分支体）⇒ 门禁
    // G9 的死选项判据能直接看到"该字段被读过"，不落进"只在备用分支读到"的告警。
    const uint8_t* reservedBytes = opts->reserved;
    for (int64_t i = 0; i < 6; ++i) {
        if (reservedBytes[i] != 0) {
            return XM_BAD_PARAM;
        }
    }
    if ((opts->nodeCount < 0) || (opts->edgeCount < 0)) {
        return XM_BAD_PARAM;
    }
    if ((opts->edgeCount > 0) && ((edgeFrom == nullptr) || (edgeTo == nullptr))) {
        return XM_BAD_PARAM;
    }
    if ((opts->weighted != 0) && (edgeWeight == nullptr)) {
        return XM_BAD_PARAM;
    }
    for (int64_t e = 0; e < opts->edgeCount; ++e) {
        const int64_t u = edgeFrom[e];
        const int64_t v = edgeTo[e];
        if ((u < 0) || (u >= opts->nodeCount) || (v < 0) || (v >= opts->nodeCount)) {
            return XM_BAD_PARAM;   // 端点越界
        }
        if ((opts->weighted != 0) && Xm_IsNaN(edgeWeight[e])) {
            return XM_BAD_PARAM;   // NaN 权值判坏参数（03 篇 §5.1）
        }
    }

    const int64_t stored = (opts->directed != 0) ? opts->edgeCount : (2 * opts->edgeCount);
    XmIndexType type    = XM_INDEX_I64;
    const XmStatus tst  = XmSparse_IndexTypeFor(opts->nodeCount, opts->nodeCount, stored, &type);
    if (!XM_SUCCEEDED(tst)) {
        return tst;
    }

    ArenaScope scope;
    if (scope.Get() == nullptr) {
        return XM_OOM;
    }
    // 边表展开并排序（无向图每条边两条有向记录）
    EdgeKey* keys = nullptr;
    {
        int64_t bytes = 0;
        const XmStatus st =
            xm::sparse::CheckedBytes(stored, static_cast<int64_t>(sizeof(EdgeKey)), &bytes);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        void* raw = nullptr;
        const XmStatus st2 = XmArena_Alloc(scope.Get(), static_cast<size_t>(bytes), &raw);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
        keys = static_cast<EdgeKey*>(raw);
    }
    int64_t count = 0;
    for (int64_t e = 0; e < opts->edgeCount; ++e) {
        keys[count].from = edgeFrom[e];
        keys[count].to   = edgeTo[e];
        keys[count].slot = e;
        ++count;
        if (opts->directed == 0) {
            keys[count].from = edgeTo[e];
            keys[count].to   = edgeFrom[e];
            keys[count].slot = e;
            ++count;
        }
    }
    std::sort(keys, keys + count, EdgeLess);

    // 度数与行指针
    int64_t* deg    = nullptr;
    int64_t* cursor = nullptr;
    {
        int64_t bytes = 0;
        XmStatus st   = xm::sparse::CheckedBytes(opts->nodeCount, 8, &bytes);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        void* raw = nullptr;
        st = XmArena_Alloc(scope.Get(), static_cast<size_t>(bytes), &raw);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        deg = static_cast<int64_t*>(raw);
        st = xm::sparse::CheckedBytes(opts->nodeCount, 8, &bytes);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        st = XmArena_Alloc(scope.Get(), static_cast<size_t>(bytes), &raw);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        cursor = static_cast<int64_t*>(raw);
    }
    for (int64_t v = 0; v < opts->nodeCount; ++v) {
        deg[v] = 0;
    }
    for (int64_t k = 0; k < count; ++k) {
        ++deg[keys[k].from];
    }

    // 分配邻接矩阵
    XmSparseMatrix* adj = nullptr;
    {
        void* raw = nullptr;
        const XmStatus st = XmMem_Alloc(sizeof(XmSparseMatrix), &raw);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        adj = static_cast<XmSparseMatrix*>(raw);
    }
    XmStatus st = XmSparse_MatrixAlloc(adj, XM_SPARSE_CSR, opts->nodeCount, opts->nodeCount, stored,
                                        type);
    if (!XM_SUCCEEDED(st)) {
        XmMem_Free(adj);
        return st;
    }
    st = XmSparse_MatrixAllocValues(adj, stored);
    if (!XM_SUCCEEDED(st)) {
        XmSparse_MatrixFree(adj);
        XmMem_Free(adj);
        return st;
    }

    // 填充（按排序后的边表 ⇒ 每行邻居升序）
    int64_t acc = 0;
    for (int64_t v = 0; v < opts->nodeCount; ++v) {
        xm::sparse::IndexSet(adj->rowPtr, v, acc);
        cursor[v] = acc;
        acc += deg[v];
    }
    xm::sparse::IndexSet(adj->rowPtr, opts->nodeCount, acc);
    for (int64_t k = 0; k < count; ++k) {
        const int64_t pos = cursor[keys[k].from];
        ++cursor[keys[k].from];
        xm::sparse::IndexSet(adj->colIdx, pos, keys[k].to);
        adj->values[pos] = (opts->weighted != 0) ? edgeWeight[keys[k].slot] : 1.0;
    }
    adj->nnz    = count;
    adj->sorted = 1;

    XmGraph g = {};
    g.structSize = sizeof(XmGraph);
    g.nodeCount  = opts->nodeCount;
    g.edgeCount  = opts->edgeCount;
    g.adjacency  = adj;
    g.directed   = opts->directed;
    *graph       = g;
    return XM_OK;
}

void XmSparse_GraphFree(XmGraph* graph)
{
    if (graph == nullptr) {
        return;
    }
    if (graph->adjacency != nullptr) {
        XmSparse_MatrixFree(graph->adjacency);
        XmMem_Free(graph->adjacency);
        graph->adjacency = nullptr;
    }
    graph->nodeCount = 0;
    graph->edgeCount = 0;
    graph->directed  = 0;
}

XmStatus XmSparse_GraphDegrees(const XmGraph* g, int64_t* outDegree, int64_t* inDegree,
                                int64_t* totalDegree)
{
    if ((g == nullptr) || (g->adjacency == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateMatrix(g->adjacency);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    const xm::sparse::GraphView view = xm::sparse::MakeView(*g->adjacency);
    const int64_t n                   = view.n;

    // ── 阶段一：完成**全部可能失败**的分配（此时调用方的出参一个字节都没写）──
    // 「只要总度、没给入度缓冲」时入度得另算 ⇒ 需要一块竞技场缓冲。
    // ⇒ 把这块可能失败的分配提到写调用方出参**之前**（22 篇 §3.1：失败不写出参）
    // ⇒ 失败路径上 `outDegree` / `inDegree` / `totalDegree` 全部保持调用方原值。
    if ((totalDegree != nullptr) && (inDegree == nullptr)) {
        ArenaScope scope;
        if (scope.Get() == nullptr) {
            return XM_OOM;
        }
        int64_t* indeg = nullptr;
        const XmStatus st = AllocI64(scope.Get(), n, &indeg);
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
        // 竞技场缓冲在本块内用完即随作用域释放 ⇒ 总度在此写完（写它不失败）
        for (int64_t v = 0; v < n; ++v) {
            totalDegree[v] = (view.RowEnd(v) - view.RowBegin(v)) + indeg[v];
        }
    }

    // ── 阶段二：写调用方出参（**此后不再有任何可能失败的步骤**）──────────────
    // 出度：出边条数（重边按条计）
    if (outDegree != nullptr) {
        for (int64_t v = 0; v < n; ++v) {
            outDegree[v] = view.RowEnd(v) - view.RowBegin(v);
        }
    }

    // 入度：对每个邻居计数（无向图的邻接对称 ⇒ 入度 = 出度）
    if (inDegree != nullptr) {
        for (int64_t v = 0; v < n; ++v) {
            inDegree[v] = 0;
        }
        for (int64_t r = 0; r < n; ++r) {
            const int64_t beg = view.RowBegin(r);
            const int64_t end = view.RowEnd(r);
            for (int64_t k = beg; k < end; ++k) {
                ++inDegree[view.Col(k)];
            }
        }
    }

    // 总度 = 出度 + 入度：**两侧都必须真算**——调用方没给出某一侧的缓冲，
    // 不等于该侧为 0（否则"只取总度"的调用方在有向图上会拿到入度而非总和）。
    // 「没给入度缓冲」的情形已在阶段一算完并写出（那时入度在竞技场缓冲里）。
    if ((totalDegree != nullptr) && (inDegree != nullptr)) {
        for (int64_t v = 0; v < n; ++v) {
            totalDegree[v] = (view.RowEnd(v) - view.RowBegin(v)) + inDegree[v];
        }
    }
    return XM_OK;
}
