/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   GraphTransitive.cpp
 *  模块:   sparse（L4 稀疏与图） / graph（传递闭包）
 *  职责:   自反传递闭包（位集 Warshall 位并行）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 位并行 Warshall（不是逐点 Floyd）**：传递闭包的朴素代价是 O(V³)；
 *      把"第 k 轮把第 k 行并进所有含 k 位的行"改写成**按字长批量并集**（每个顶点
 *      一行位集）⇒ 代价降到 O(V³/64)。理由是 08 篇 §4.5 的算法表已经把本项的复杂度
 *      钉死为"O(V³/w)（bitset）"⇒ **实现必须与文档口径一致**，否则"文档写的复杂度"
 *      就是一句没人兑现的空话。
 *
 *      **R2 自反口径**：装载邻接时**同时把对角线置 1** ⇒ 算出来的是**自反传递闭包**
 *      （RTC）。理由见公共头盒式头 R6：非自反闭包在自身复合下**不幂等**（单边
 *      u→v 的闭包 R = {(u,v)}，R∘R = ∅ ⊊ R），与"闭包自身仍是传递闭包"直接冲突。
 *
 *      **R3 第 k 轮内行 k 不变 ⇒ 可以先快照再并**：Warshall 的第 k 轮只写"行 u"
 *      （u = k 时是自并 ⇒ 不变）⇒ 行 k 在该轮内是常量 ⇒ 把行 k 快照到临时缓冲后再
 *      做并集，与直接引用行 k **逐位等价**，但避开了"经一个 const 指针写的同一对象"
 *      的别名纠缠。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、sparse/formats、sparse/graph
 *  导出:   XmSparse_TransitiveClosure、XmSparse_ReachabilityFree
 *  不变量: ① 输出位集的对角线恒为 1（自反）；② 输出位集是传递闭包（R∘R = R）；
 *          ③ 失败时不写 `closure`（22 篇 §3.1）；④ `bits` 由本层拥有并释放
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（L4-T4：L4 稀疏与图层第四波 —— 传递闭包）
 *============================================================================*/
#include "XMath/Sparse/Graph.h"

#include "Sparse/Internal/XmI_Sparse.h"

#include <cstring>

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

/// 从 Arena 取一块 uint64 缓冲（count == 0 时返回成功且 *out == NULL）
XmStatus AllocU64(XmArena* arena, int64_t count, uint64_t** out)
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
    *out = static_cast<uint64_t*>(raw);
    return XM_OK;
}

} // namespace

XmStatus XmSparse_TransitiveClosure(const XmGraph* g, XmSparseReachability* closure)
{
    if ((g == nullptr) || (g->adjacency == nullptr) || (closure == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateMatrix(g->adjacency);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    const xm::sparse::GraphView view = xm::sparse::MakeView(*g->adjacency);
    const int64_t n                    = view.n;
    if (n > XM_SPARSE_REACH_MAX_NODES) {
        return XM_UNSUPPORTED;   // 规模超限（08 篇 §4.5 的失败语义表）
    }
    const int64_t words = (n + 63) / 64;

    // ── 临时缓冲（行 k 的快照）──────────────────────────────────────────────
    // 先于位集分配：临时缓冲分配失败时尚无堆内存需要回收。
    ArenaScope scope;
    if (scope.Get() == nullptr) {
        return XM_OOM;
    }
    uint64_t* rowK = nullptr;
    XmStatus st = AllocU64(scope.Get(), words, &rowK);
    if (!XM_SUCCEEDED(st)) {
        return XM_OOM;
    }

    // ── 位集（堆分配：生命周期超出本调用 ⇒ 由 XmSparse_ReachabilityFree 释放）──
    int64_t bytes = 0;
    st = xm::sparse::CheckedBytes(n * words, 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return XM_OOM;
    }
    void* raw = nullptr;
    st = XmMem_Alloc(static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st)) {
        return XM_OOM;
    }
    uint64_t* bits = static_cast<uint64_t*>(raw);
    if (bits != nullptr) {
        std::memset(bits, 0, static_cast<size_t>(bytes));
    }

    // 装载邻接 + 单位阵（自反：R4 段的对角线恒 1）
    for (int64_t u = 0; u < n; ++u) {
        uint64_t* row = bits + (u * words);
        row[u / 64] |= (static_cast<uint64_t>(1) << (u % 64));
        const int64_t beg = view.RowBegin(u);
        const int64_t end = view.RowEnd(u);
        for (int64_t k = beg; k < end; ++k) {
            const int64_t v = view.Col(k);
            row[v / 64] |= (static_cast<uint64_t>(1) << (v % 64));
        }
    }

    // Warshall 位并行：第 k 轮把行 k 并进所有"含第 k 位"的行
    if (words > 0) {
        for (int64_t k = 0; k < n; ++k) {
            std::memcpy(rowK, bits + (k * words), static_cast<size_t>(words) * 8);
            const int64_t kw      = k / 64;
            const uint64_t mask   = static_cast<uint64_t>(1) << (k % 64);
            for (int64_t u = 0; u < n; ++u) {
                uint64_t* row = bits + (u * words);
                if ((row[kw] & mask) == static_cast<uint64_t>(0)) {
                    continue;
                }
                for (int64_t w = 0; w < words; ++w) {
                    row[w] |= rowK[w];
                }
            }
        }
    }

    XmSparseReachability out = {};
    out.structSize  = sizeof(XmSparseReachability);
    out.nodeCount   = n;
    out.wordsPerRow = words;
    out.bits        = bits;
    *closure        = out;
    return XM_OK;
}

void XmSparse_ReachabilityFree(XmSparseReachability* closure)
{
    if (closure == nullptr) {
        return;
    }
    if (closure->bits != nullptr) {
        XmMem_Free(closure->bits);
        closure->bits = nullptr;
    }
    closure->nodeCount   = 0;
    closure->wordsPerRow = 0;
}
