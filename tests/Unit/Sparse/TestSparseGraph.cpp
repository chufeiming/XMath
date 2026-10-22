/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestSparseGraph.cpp
 *  模块:   tests/Unit/Sparse（L4 稀疏与图）/ graph（图算法套件）
 *  职责:   连通分量、拓扑序、度数统计与最短路的对账断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 图算法的参照一律异路**：分量的参照是**并查集**（被测是显式栈 BFS）；
 *      拓扑序的参照是 **DFS 反后序**（被测是 Kahn + 最小编号堆）——两者都**不唯一**
 *      ⇒ 比的不是"序相同"而是"**都合法**"（逐边断言 u 在 v 之前）+ "**对环的
 *      判定一致**"；最短路的参照是**边表顺序松弛**的朴素 Bellman–Ford（被测是
 *      确定性二叉堆的 Dijkstra）。
 *
 *      **R2 分量比较的是"划分"而不是"编号"**：并查集给的是代表元、库内给的是
 *      连续编号 ⇒ 直接比编号必错。可判定的形式是"**任意两点是否同组**在两侧
 *      完全一致"（O(V²) 逐对比较，V 小 ⇒ 可穷举）。
 *
 *      **R3 权重取整数**：最短路的浮点求和顺序在两侧不同 ⇒ 若用非精确可表示的
 *      权重，末位差异会逼人放宽判据（26 篇 A-040）。整数权重 ⇒ 距离**精确**，
 *      可以**逐位**比对。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、Reference/SparseRef.h、XMath/Sparse/Graph.h、
 *          XMath/Sparse/Path.h
 *  导出:   XmTest_SparseGraph_Run
 *  不变量: ① 分量的划分与参照一致；② 拓扑序逐边合法；③ 最短路距离与参照逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W4-L4-01：L4 稀疏与图层第一批 —— 图算法套件）
 *============================================================================*/
#include "Framework/Case.h"

#include "Reference/SparseRef.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Sparse/Graph.h"
#include "XMath/Sparse/Path.h"
#include "XMath/Sparse/Status.h"

#include <cstdio>
#include <vector>

namespace {

/// 哨兵值
constexpr double kSentinel = -98765.4321;

/// 哨兵整数
constexpr int64_t kSentinelI64 = -777777;

/// 构图辅助：把边表装成图
XmStatus MakeGraph(int64_t n, const std::vector<int64_t>& from, const std::vector<int64_t>& to,
                    const std::vector<double>& w, int directed, XmGraph* g)
{
    XmGraphBuildOpts opts = {};
    opts.structSize = sizeof(XmGraphBuildOpts);
    opts.nodeCount  = n;
    opts.edgeCount  = static_cast<int64_t>(from.size());
    opts.directed   = (directed != 0) ? 1 : 0;
    opts.weighted   = 1;
    return XmSparse_GraphBuild(&opts, from.data(), to.data(), w.empty() ? nullptr : w.data(), g);
}

/// 连通分量：与并查集参照比"划分"（任意两点是否同组）
void RunComponents(xmt::Case& c)
{
    xmref::RefRng rng(5150);
    int mismatches = 0;
    int cases      = 0;
    for (int k = 0; k < 500; ++k) {
        const int64_t n = 2 + rng.Below(12);
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        const int64_t m = rng.Below(16);
        for (int64_t e = 0; e < m; ++e) {
            from.push_back(rng.Below(n));
            to.push_back(rng.Below(n));
        }
        std::vector<double> w(from.size(), 1.0);
        XmGraph g = {};
        if (!XM_SUCCEEDED(MakeGraph(n, from, to, w, 0, &g))) {
            continue;
        }
        std::vector<int64_t> comp(static_cast<size_t>(n), kSentinelI64);
        int64_t count = kSentinelI64;
        const XmStatus st = XmSparse_GraphComponents(&g, comp.data(), &count);
        if (!XM_SUCCEEDED(st)) {
            ++mismatches;
            XmSparse_GraphFree(&g);
            continue;
        }
        std::vector<int64_t> ref;
        xmref::RefComponentsUnionFind(n, from, to, ref);
        // 逐对比较划分
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                const bool sameLib = (comp[static_cast<size_t>(i)] == comp[static_cast<size_t>(j)]);
                const bool sameRef = (ref[static_cast<size_t>(i)] == ref[static_cast<size_t>(j)]);
                if (sameLib != sameRef) {
                    ++mismatches;
                    i = n;
                    break;
                }
            }
        }
        // 分量个数与并查集分组数一致
        std::vector<int64_t> roots;
        for (int64_t v = 0; v < n; ++v) {
            bool seen = false;
            for (size_t t = 0; t < roots.size(); ++t) {
                if (roots[t] == ref[static_cast<size_t>(v)]) {
                    seen = true;
                }
            }
            if (!seen) {
                roots.push_back(ref[static_cast<size_t>(v)]);
            }
        }
        if (count != static_cast<int64_t>(roots.size())) {
            ++mismatches;
        }
        ++cases;
        XmSparse_GraphFree(&g);
    }
    char msg[160];
    std::snprintf(msg, sizeof msg,
                  "500 组随机无向图：连通分量的划分与并查集参照逐对一致（不一致 %d 组；有效样例 %d 组）",
                  mismatches, cases);
    std::printf("[SparseGraph] %s\n", msg);
    c.Check(mismatches == 0, msg);
}

/// 拓扑序：逐边合法性（独立检查）+ 环 ⇒ XM_DOMAIN
void RunTopologicalOrder(xmt::Case& c)
{
    xmref::RefRng rng(6060);
    int invalid  = 0;
    int disagree = 0;
    int dags     = 0;
    int cyclic   = 0;
    for (int k = 0; k < 500; ++k) {
        const int64_t n = 2 + rng.Below(10);
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        const int64_t m = rng.Below(14);
        for (int64_t e = 0; e < m; ++e) {
            const int64_t u = rng.Below(n);
            const int64_t v = rng.Below(n);
            if (u == v) {
                continue;
            }
            // 一半的边只允许"从小到大"，制造 DAG；另一半随机 ⇒ 混合
            if (k % 2 == 0) {
                if (u > v) {
                    continue;
                }
            }
            from.push_back(u);
            to.push_back(v);
        }
        std::vector<double> w(from.size(), 1.0);
        XmGraph g = {};
        if (!XM_SUCCEEDED(MakeGraph(n, from, to, w, 1, &g))) {
            continue;
        }
        std::vector<int64_t> order(static_cast<size_t>(n), kSentinelI64);
        int64_t count = kSentinelI64;
        const XmStatus st = XmSparse_GraphTopologicalOrder(&g, order.data(), &count);
        std::vector<int64_t> refOrder;
        const bool refHasOrder = xmref::RefTopologicalOrderDfs(n, from, to, refOrder);
        if (XM_SUCCEEDED(st)) {
            ++dags;
            if (!xmref::RefTopologicalValid(n, order, from, to)) {
                ++invalid;
            }
            if (!refHasOrder) {
                ++disagree;   // 库内说无环、参照说有环 ⇒ 必有一方错
            }
            if (count != n) {
                ++disagree;
            }
        } else {
            ++cyclic;
            if (st != XM_DOMAIN) {
                ++disagree;
            }
            if (refHasOrder) {
                ++disagree;   // 库内说有环、参照说无环
            }
            if (order[0] != kSentinelI64) {
                ++invalid;   // 失败时不得写拓扑序出参
            }
        }
        XmSparse_GraphFree(&g);
    }
    char msg[200];
    std::snprintf(msg, sizeof msg,
                  "500 组随机有向图：拓扑序逐边合法（非法 %d 次）；DAG %d 组 / 有环 %d 组，"
                  "与 DFS 参照的环判定一致（分歧 %d 组）",
                  invalid, dags, cyclic, disagree);
    std::printf("[SparseGraph] %s\n", msg);
    c.Check(invalid == 0, msg);
    c.Check(disagree == 0, msg);
    c.Check(dags > 0 && cyclic > 0, "两种情形都被覆盖（DAG 与有环各至少一组）");
}

/// 度数统计：手工可核对的小图 + 握手定理
void RunDegrees(xmt::Case& c)
{
    // 无向图：0-1, 1-2, 1-3 ⇒ 度 = (1, 3, 1, 1)
    std::vector<int64_t> from;
    std::vector<int64_t> to;
    from.push_back(0);
    to.push_back(1);
    from.push_back(1);
    to.push_back(2);
    from.push_back(1);
    to.push_back(3);
    std::vector<double> w(from.size(), 1.0);
    XmGraph g = {};
    c.Status(MakeGraph(4, from, to, w, 0, &g), XM_OK, "无向图构造成功");
    std::vector<int64_t> od(4, kSentinelI64);
    std::vector<int64_t> id(4, kSentinelI64);
    std::vector<int64_t> td(4, kSentinelI64);
    c.Status(XmSparse_GraphDegrees(&g, od.data(), id.data(), td.data()), XM_OK, "度数统计成功");
    c.Check(od[0] == 1 && od[1] == 3 && od[2] == 1 && od[3] == 1, "无向图出度 = (1,3,1,1)");
    c.Check(id[0] == 1 && id[1] == 3 && id[2] == 1 && id[3] == 1, "无向图入度 = 出度（邻接对称）");
    c.Check(td[0] == 2 && td[1] == 6 && td[2] == 2 && td[3] == 2, "无向图总度 = 出度 + 入度");
    int64_t sum = 0;
    for (int64_t v = 0; v < 4; ++v) {
        sum += od[static_cast<size_t>(v)];
    }
    c.Check(sum == 6, "无向图出度之和 = 2 × 边数（握手定理）");
    XmSparse_GraphFree(&g);

    // 有向图：0→1, 1→2, 2→0 ⇒ 出度 = (1,1,1)，入度 = (1,1,1)
    from.clear();
    to.clear();
    from.push_back(0);
    to.push_back(1);
    from.push_back(1);
    to.push_back(2);
    from.push_back(2);
    to.push_back(0);
    w.assign(3, 1.0);
    XmGraph gd = {};
    c.Status(MakeGraph(3, from, to, w, 1, &gd), XM_OK, "有向图构造成功");
    std::vector<int64_t> od2(3, kSentinelI64);
    std::vector<int64_t> id2(3, kSentinelI64);
    c.Status(XmSparse_GraphDegrees(&gd, od2.data(), id2.data(), nullptr), XM_OK, "有向图度数统计成功");
    c.Check(od2[0] == 1 && od2[1] == 1 && od2[2] == 1, "有向图出度 = (1,1,1)");
    c.Check(id2[0] == 1 && id2[1] == 1 && id2[2] == 1, "有向图入度 = (1,1,1)");
    XmSparse_GraphFree(&gd);
}

/// Dijkstra：与朴素 Bellman–Ford 参照逐位对账
void RunShortestPath(xmt::Case& c)
{
    xmref::RefRng rng(7070);
    int mismatches = 0;
    int cases      = 0;
    int64_t sumDiff = 0;
    for (int k = 0; k < 300; ++k) {
        const int64_t n = 3 + rng.Below(8);
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        const int64_t m = 2 + rng.Below(14);
        for (int64_t e = 0; e < m; ++e) {
            from.push_back(rng.Below(n));
            to.push_back(rng.Below(n));
        }
        std::vector<double> w;
        for (size_t e = 0; e < from.size(); ++e) {
            w.push_back(static_cast<double>(1 + rng.Below(5)));   // 整数权重 ⇒ 距离精确
        }
        XmGraph g = {};
        if (!XM_SUCCEEDED(MakeGraph(n, from, to, w, 1, &g))) {
            continue;
        }
        const int64_t src = rng.Below(n);
        std::vector<double> dist(static_cast<size_t>(n), kSentinel);
        std::vector<int64_t> pred(static_cast<size_t>(n), kSentinelI64);
        const XmStatus st = XmSparse_ShortestPathDijkstra(&g, src, dist.data(), pred.data());
        std::vector<double> ref;
        xmref::RefBellmanFord(n, from, to, w, src, ref);
        if (!XM_SUCCEEDED(st)) {
            ++mismatches;
            XmSparse_GraphFree(&g);
            continue;
        }
        for (int64_t v = 0; v < n; ++v) {
            const double a = dist[static_cast<size_t>(v)];
            const double b = ref[static_cast<size_t>(v)];
            const bool aInf = Xm_IsInf(a);
            const bool bInf = Xm_IsInf(b);
            if (aInf != bInf) {
                ++mismatches;
                break;
            }
            if (!aInf) {
                const double diff = std::fabs(a - b);
                if (diff > 0.0) {
                    ++mismatches;
                    sumDiff += static_cast<int64_t>(diff);
                    break;
                }
            }
        }
        ++cases;
        XmSparse_GraphFree(&g);
    }
    char msg[200];
    std::snprintf(msg, sizeof msg,
                  "300 组随机有向图：Dijkstra 距离与朴素 Bellman–Ford 参照逐位相同"
                  "（不一致 %d 组；有效样例 %d 组；累计差 %.0f）",
                  mismatches, cases, static_cast<double>(sumDiff));
    std::printf("[SparseGraph] %s\n", msg);
    c.Check(mismatches == 0, msg);
}

/// Bellman–Ford：与参照逐位对账（整数权重，允许负权但无负环）
void RunBellmanFord(xmt::Case& c)
{
    xmref::RefRng rng(8080);
    int mismatches = 0;
    int cases      = 0;
    for (int k = 0; k < 300; ++k) {
        const int64_t n = 3 + rng.Below(7);
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        const int64_t m = 2 + rng.Below(10);
        for (int64_t e = 0; e < m; ++e) {
            from.push_back(rng.Below(n));
            to.push_back(rng.Below(n));
        }
        std::vector<double> w;
        for (size_t e = 0; e < from.size(); ++e) {
            w.push_back(static_cast<double>(rng.Below(7) - 3));   // 可为负
        }
        XmGraph g = {};
        if (!XM_SUCCEEDED(MakeGraph(n, from, to, w, 1, &g))) {
            continue;
        }
        const int64_t src = rng.Below(n);
        std::vector<double> dist(static_cast<size_t>(n), kSentinel);
        std::vector<int64_t> pred(static_cast<size_t>(n), kSentinelI64);
        const XmStatus st = XmSparse_ShortestPathBellmanFord(&g, src, dist.data(), pred.data());
        std::vector<double> ref;
        const bool refOk = xmref::RefBellmanFord(n, from, to, w, src, ref);
        if (refOk) {
            if (!XM_SUCCEEDED(st)) {
                ++mismatches;
                XmSparse_GraphFree(&g);
                continue;
            }
            for (int64_t v = 0; v < n; ++v) {
                const double a = dist[static_cast<size_t>(v)];
                const double b = ref[static_cast<size_t>(v)];
                const bool aInf = Xm_IsInf(a);
                const bool bInf = Xm_IsInf(b);
                if (aInf != bInf) {
                    ++mismatches;
                    break;
                }
                if (!aInf && (std::fabs(a - b) > 0.0)) {
                    ++mismatches;
                    break;
                }
            }
        } else {
            // 参照检出负环 ⇒ 库内必须给出**专门的负环码**
            if (st != XM_SPARSE_NEGATIVE_CYCLE) {
                ++mismatches;
            }
        }
        ++cases;
        XmSparse_GraphFree(&g);
    }
    char msg[200];
    std::snprintf(msg, sizeof msg,
                  "300 组随机有向图：Bellman–Ford 与参照的距离/负环判定一致（不一致 %d 组；"
                  "有效样例 %d 组）",
                  mismatches, cases);
    std::printf("[SparseGraph] %s\n", msg);
    c.Check(mismatches == 0, msg);
}

/// 负环 ⇒ 专门的失败码（与 XM_DOMAIN 可区分）；负权 ⇒ Dijkstra 值域外
void RunFailureSemantics(xmt::Case& c)
{
    // 负环：0→1 (w=1), 1→0 (w=-2)
    std::vector<int64_t> from;
    std::vector<int64_t> to;
    std::vector<double> w;
    from.push_back(0);
    to.push_back(1);
    w.push_back(1.0);
    from.push_back(1);
    to.push_back(0);
    w.push_back(-2.0);
    XmGraph g = {};
    c.Status(MakeGraph(2, from, to, w, 1, &g), XM_OK, "负环图构造成功");
    std::vector<double> dist(2, kSentinel);
    std::vector<int64_t> pred(2, kSentinelI64);
    const XmStatus st = XmSparse_ShortestPathBellmanFord(&g, 0, dist.data(), pred.data());
    c.Status(st, XM_SPARSE_NEGATIVE_CYCLE, "负环返回专门的负环码");
    c.Check(st != XM_DOMAIN, "负环码与通用值域外码可区分（08 篇 §6 锚点 16）");
    c.Check(dist[0] == kSentinel, "负环失败时不写距离出参");
    c.Check(pred[0] == kSentinelI64, "负环失败时不写前驱出参");
    XmSparse_GraphFree(&g);

    // 负权 ⇒ Dijkstra 值域外（不是"算出负距离"）
    from.clear();
    to.clear();
    w.clear();
    from.push_back(0);
    to.push_back(1);
    w.push_back(-1.0);
    from.push_back(1);
    to.push_back(2);
    w.push_back(2.0);
    XmGraph g2 = {};
    c.Status(MakeGraph(3, from, to, w, 1, &g2), XM_OK, "负权图构造成功");
    std::vector<double> d2(3, kSentinel);
    std::vector<int64_t> p2(3, kSentinelI64);
    c.Status(XmSparse_ShortestPathDijkstra(&g2, 0, d2.data(), p2.data()), XM_DOMAIN,
             "负权图上 Dijkstra 判值域外");
    c.Check(d2[0] == kSentinel, "负权失败时不写距离出参");
    XmSparse_GraphFree(&g2);

    // 不可达顶点：距离为 +Inf
    from.clear();
    to.clear();
    w.clear();
    from.push_back(0);
    to.push_back(1);
    w.push_back(2.0);
    XmGraph g3 = {};
    c.Status(MakeGraph(3, from, to, w, 1, &g3), XM_OK, "含不可达顶点的图构造成功");
    std::vector<double> d3(3, kSentinel);
    std::vector<int64_t> p3(3, kSentinelI64);
    c.Status(XmSparse_ShortestPathDijkstra(&g3, 0, d3.data(), p3.data()), XM_OK, "最短路成功");
    c.Check(Xm_IsInf(d3[2]), "不可达顶点的距离为 +Inf");
    c.Check(p3[2] == -1, "不可达顶点的前驱为 -1");
    c.Check(d3[1] == 2.0, "可达顶点的距离 = 2");
    XmSparse_GraphFree(&g3);
}

/// 确定性：同一输入两次调用逐位相同（含等长路径的 tie-break 纪律）
void RunDeterminism(xmt::Case& c)
{
    // 菱形图：0→1 (1), 0→2 (1), 1→3 (1), 2→3 (1) ⇒ d(3) 有两条等长路径
    std::vector<int64_t> from;
    std::vector<int64_t> to;
    std::vector<double> w;
    from.push_back(0);
    to.push_back(1);
    w.push_back(1.0);
    from.push_back(0);
    to.push_back(2);
    w.push_back(1.0);
    from.push_back(1);
    to.push_back(3);
    w.push_back(1.0);
    from.push_back(2);
    to.push_back(3);
    w.push_back(1.0);
    XmGraph g = {};
    c.Status(MakeGraph(4, from, to, w, 1, &g), XM_OK, "菱形图构造成功");
    std::vector<double> d1(4, kSentinel);
    std::vector<double> d2(4, kSentinel);
    std::vector<int64_t> p1(4, kSentinelI64);
    std::vector<int64_t> p2(4, kSentinelI64);
    c.Status(XmSparse_ShortestPathDijkstra(&g, 0, d1.data(), p1.data()), XM_OK, "第一次最短路成功");
    c.Status(XmSparse_ShortestPathDijkstra(&g, 0, d2.data(), p2.data()), XM_OK, "第二次最短路成功");
    bool same = true;
    for (int64_t v = 0; v < 4; ++v) {
        if ((d1[static_cast<size_t>(v)] != d2[static_cast<size_t>(v)]) ||
            (p1[static_cast<size_t>(v)] != p2[static_cast<size_t>(v)])) {
            same = false;
        }
    }
    c.Check(same, "等长路径的 tie-break 纪律生效：两次调用逐位相同（前驱也相同）");
    c.Check(d1[3] == 2.0, "菱形图 d(3) = 2");
    XmSparse_GraphFree(&g);
}

/// 最大匹配：范围外 ⇒ **恒定拒绝**（08 篇 §4.6 的"不静默出错结果"）
///
/// 判据要点（每条都锚在一个**可观察的差别**上，不是"没崩就算过"）：
///   ① 恒返回 `XM_NOT_IMPLEMENTED`（**不是** `XM_OK`，也不是"近似匹配"）；
///   ② 恒**不写** `matchingSize`（哨兵值必须原样保留 —— "写 0"与"合法的空匹配"
///      不可区分 ⇒ 失败不写出参，22 篇 §3.1）；
///   ③ `g == NULL` 也安全且**仍然**是同一个码（不因入参非法而改口径）；
///   ④ `matchingSize == NULL` 也安全（恒失败 ⇒ 不需要出参缓冲）。
void RunMaximumMatchingOutOfScope(xmt::Case& c)
{
    std::vector<int64_t> from;
    std::vector<int64_t> to;
    std::vector<double> w;
    from.push_back(0);
    to.push_back(1);
    from.push_back(1);
    to.push_back(2);
    w.push_back(1.0);
    w.push_back(1.0);
    XmGraph g = {};
    c.Status(MakeGraph(3, from, to, w, 0, &g), XM_OK, "三顶点无向图构造成功");

    int64_t msize = kSentinelI64;
    c.Status(XmSparse_MaximumMatching(&g, &msize), XM_NOT_IMPLEMENTED,
             "最大匹配不在本版范围 ⇒ 恒返回 XM_NOT_IMPLEMENTED");
    c.Check(msize == kSentinelI64,
            "最大匹配失败时不写出参：matchingSize 保持调用方原值（哨兵未被覆盖）");

    int64_t msize2 = kSentinelI64;
    c.Status(XmSparse_MaximumMatching(nullptr, &msize2), XM_NOT_IMPLEMENTED,
             "空图的最大匹配请求仍是同一个拒绝码（不因入参非法而改口径）");
    c.Check(msize2 == kSentinelI64, "空图路径同样不写出参");

    c.Status(XmSparse_MaximumMatching(&g, nullptr), XM_NOT_IMPLEMENTED,
             "出参缓冲为 NULL 也安全（恒失败 ⇒ 不需要出参）");

    XmSparse_GraphFree(&g);
}

/// 负路径：空指针 / 源点越界 ⇒ 坏参数
void RunNegPath(xmt::Case& c)
{
    std::vector<int64_t> from;
    std::vector<int64_t> to;
    std::vector<double> w;
    from.push_back(0);
    to.push_back(1);
    w.push_back(1.0);
    XmGraph g = {};
    c.Status(MakeGraph(2, from, to, w, 1, &g), XM_OK, "图构造成功");
    std::vector<double> d(2, kSentinel);
    std::vector<int64_t> p(2, kSentinelI64);
    c.Status(XmSparse_ShortestPathDijkstra(nullptr, 0, d.data(), p.data()), XM_BAD_PARAM,
             "空图判坏参数");
    c.Status(XmSparse_ShortestPathDijkstra(&g, 5, d.data(), p.data()), XM_BAD_PARAM,
             "源点越界判坏参数");
    c.Status(XmSparse_ShortestPathDijkstra(&g, -1, d.data(), p.data()), XM_BAD_PARAM,
             "负源点判坏参数");
    c.Status(XmSparse_ShortestPathDijkstra(&g, 0, nullptr, p.data()), XM_BAD_PARAM,
             "空距离缓冲判坏参数");
    c.Status(XmSparse_GraphComponents(&g, nullptr, nullptr), XM_BAD_PARAM, "空分量缓冲判坏参数");
    c.Status(XmSparse_GraphTopologicalOrder(&g, nullptr, nullptr), XM_BAD_PARAM,
             "空拓扑序缓冲判坏参数");
    std::vector<int64_t> od(2, kSentinelI64);
    std::vector<int64_t> id(2, kSentinelI64);
    c.Status(XmSparse_GraphDegrees(nullptr, od.data(), id.data(), nullptr), XM_BAD_PARAM,
             "空图度数统计判坏参数");
    // 无向图不定义拓扑序
    XmGraph gu = {};
    c.Status(MakeGraph(2, from, to, w, 0, &gu), XM_OK, "无向图构造成功");
    c.Status(XmSparse_GraphTopologicalOrder(&gu, p.data(), nullptr), XM_BAD_PARAM,
             "无向图的拓扑序判坏参数");
    XmSparse_GraphFree(&gu);
    XmSparse_GraphFree(&g);
}

} /* namespace */

int XmTest_SparseGraph_Run(void)
{
    xmt::Case c;
    c.Check(xmref::RefSelfCheck(), "参照侧自校验通过（判据自身可靠）");
    RunComponents(c);
    RunTopologicalOrder(c);
    RunDegrees(c);
    RunShortestPath(c);
    RunBellmanFord(c);
    RunFailureSemantics(c);
    RunDeterminism(c);
    RunMaximumMatchingOutOfScope(c);
    RunNegPath(c);
    return c.Report("SparseGraph");
}
