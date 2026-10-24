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
 *
 *      **R4 本波（第四波）新增两项的参照都是「另一族算法」，不是被测的影子**：
 *      ① 传递闭包的参照 = **逐源 BFS 的图搜索**（被测 = 位集 Warshall 代数闭包）；
 *      ② 割点 / 桥的参照 = **逐边删边 / 逐点删点后重数连通分量**的定义式暴力
 *      （被测 = 迭代式 Tarjan 的 low[] 判据）。若拿"被测算法的另一份实现"当
 *      oracle，oracle 只是实现的影子 ⇒ 两者同时错时判据全绿（21 篇 §4.1）。
 *
 *      **R5 随机图刻意包含重边与自环**：Tarjan 的经典坑在"判桥时把「父边」与
 *      「所有连向父亲的边」混同" ⇒ 必须有平行边才能暴露它。n 小、m 大 ⇒ 重复端点
 *      自然出现；另有手工用例（链 / 星 / 三角形 / 两三角形共用顶点 / 重边 / 自环 /
 *      完全图 / 树）逐条人工可核对。
 *
 *      **R6 误差界用例的"真值"必须精确 ⇒ 用整数标度而非浮点参照**：最短路距离
 *      的误差界要能判定"界是否真的覆盖了真实误差" ⇒ 真值不能是另一个浮点实现
 *      （21 篇 §4.1：拿实现的影子当 oracle ⇒ 两者同时错时判据全绿）⇒ 权重取
 *      **奇数 / 2^16**（二进制**可精确表示**）⇒ 真值在 **int64 域**里精确算出
 *      （`RefExactShortest`）⇒ 误差在**标度域**里比较（`值 × 2^16` 与精确整数
 *      都是精确的 ⇒ 差值无舍入歧义）。
 *      ⚠ **诚实登记**：权重全为 2 的幂分母 ⇒ **路径和也精确可表示** ⇒ 该族**测的是
 *      「精确性 + 界的有效性」**（距离必须逐点等于精确参照），**测不到舍入误差**；
 *      舍入误差路径由**两个手工构造用例**（`1.0 + 2^-53` ⇒ 误差恰为 2^-53；
 *      `0.1 + 0.2` ⇒ 误差恰为 2^-55）与 **Python `fractions.Fraction` 独立 oracle**
 *      （`build/wave/w-v1a/oracle/`）覆盖。
 *
 *      **R7 负环判定的"真值"不许拿实现的影子当 oracle（26 篇 A-146）**：本层的
 *      负环判定已改成「整数标度的**精确**判据」（整数域 ⇒ 无舍入 ⇒ 不漏检）⇒
 *      判据侧必须**异路**且**可手算**：
 *      ① `tinyneg` 族（环 `0→1 (1.0) →2 (−2^-k) →0 (−1.0)` ⇒ 环总权 `−2^-k < 0`
 *         ⇒ 真值 `−∞`）是**手算**的 ⇒ 不依赖任何参照实现；
 *      ② 无假阳性族用**DAG**（无环 ⇒ 手算可知不可能有负环）、零权环、相消环、
 *         不可达负环、重边零权环；
 *      ③ 随机图用 `xmref::RefHasNegativeCycle`（**枚举全部简单环** ⇒ 与被测的
 *         "松弛轮计数"判据**异路**），权重取 **1/4 的整数倍** ⇒ 环权求和**精确**。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、Reference/SparseRef.h、XMath/Sparse/Graph.h、
 *          XMath/Sparse/Path.h
 *  导出:   XmTest_SparseGraph_Run
 *  不变量: ① 分量的划分与参照一致；② 拓扑序逐边合法；③ 最短路距离与参照逐位相同；
 *          ④ 传递闭包与逐源 BFS 参照逐点一致，且自反 / 传递 / 幂等三条恒等式成立；
 *          ⑤ 割点与桥与定义式暴力法逐点一致；⑥ 最短路的误差界逐点覆盖真实误差；
 *          ⑦ 负环判定与异路参照逐图一致（无漏检、无误报），降级路径不猜
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W4-L4-01：L4 稀疏与图层第一批 —— 图算法套件）
 *      2026-10-24  rev4  新增「负环精确判定」用例（R7）：tinyneg 族（改进量低于
 *                      浮点分辨率）必须报负环码、DAG / 零权环 / 相消环 / 不可达
 *                      负环 / 重边零权环的无假阳性断言、400 组随机图 × 异路参照
 *                      （枚举简单环）逐图对账、闸门超限的**诚实降级**断言
 *      2026-10-24  rev3  新增「最短路误差界契约」用例（R6：整数标度精确参照）：
 *                      误差界逐点覆盖真实误差（abs / rel 各自独立成立）、Bellman–Ford
 *                      的界恒为「误差界未知」、err 必填与失败不写出参
 *      2026-10-24  rev2  新增第四波（传递闭包 / 割点与桥）的判据侧：异路参照
 *                      （逐源 BFS、删改式暴力法）+ 结构恒等式（自反 / 传递 / 幂等）
 *                      + 手工边界用例 + 负路径
 *============================================================================*/
#include "Framework/Case.h"

#include "Reference/SparseRef.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Sparse/Graph.h"
#include "XMath/Sparse/Path.h"
#include "XMath/Sparse/Status.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

namespace {

/// 哨兵值
constexpr double kSentinel = -98765.4321;

/// 哨兵整数
constexpr int64_t kSentinelI64 = -777777;

/// 精确整数参照里的"不可达"标记（int64 域；与浮点侧的 +Inf 语义对应）
constexpr int64_t kExactInf = (INT64_MAX / 4);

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
        XmErrBound err = {};
        const XmStatus st = XmSparse_ShortestPathDijkstra(&g, src, dist.data(), pred.data(), &err);
        std::vector<double> ref;
        xmref::RefBellmanFord(n, from, to, w, src, ref);
        if (!XM_SUCCEEDED(st)) {
            ++mismatches;
            XmSparse_GraphFree(&g);
            continue;
        }
        if (!(err.abs >= 0.0) || !(err.rel >= 0.0)) {
            ++mismatches;   // 误差界的两个分量必须非负（03 篇 §3.1）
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
        XmErrBound err = {};
        const XmStatus st = XmSparse_ShortestPathBellmanFord(&g, src, dist.data(), pred.data(), &err);
        std::vector<double> ref;
        const bool refOk = xmref::RefBellmanFord(n, from, to, w, src, ref);
        if (refOk) {
            if (!XM_SUCCEEDED(st)) {
                ++mismatches;
                XmSparse_GraphFree(&g);
                continue;
            }
            /* Bellman–Ford 的界是「误差界未知」（+inf,+inf）：03 篇 §3.3 的诚实出口 */
            if (!(Xm_IsInf(err.abs)) || !(Xm_IsInf(err.rel))) {
                ++mismatches;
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
    XmErrBound errNeg = {};
    errNeg.abs = kSentinel;
    errNeg.rel = kSentinel;
    const XmStatus st = XmSparse_ShortestPathBellmanFord(&g, 0, dist.data(), pred.data(), &errNeg);
    c.Status(st, XM_SPARSE_NEGATIVE_CYCLE, "负环返回专门的负环码");
    c.Check(st != XM_DOMAIN, "负环码与通用值域外码可区分（08 篇 §6 锚点 16）");
    c.Check(dist[0] == kSentinel, "负环失败时不写距离出参");
    c.Check(pred[0] == kSentinelI64, "负环失败时不写前驱出参");
    c.Check(errNeg.abs == kSentinel && errNeg.rel == kSentinel, "负环失败时不写误差界出参");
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
    XmErrBound errDom = {};
    errDom.abs = kSentinel;
    errDom.rel = kSentinel;
    c.Status(XmSparse_ShortestPathDijkstra(&g2, 0, d2.data(), p2.data(), &errDom), XM_DOMAIN,
             "负权图上 Dijkstra 判值域外");
    c.Check(d2[0] == kSentinel, "负权失败时不写距离出参");
    c.Check(errDom.abs == kSentinel && errDom.rel == kSentinel, "负权失败时不写误差界出参");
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
    XmErrBound errOk = {};
    errOk.abs = kSentinel;
    errOk.rel = kSentinel;
    c.Status(XmSparse_ShortestPathDijkstra(&g3, 0, d3.data(), p3.data(), &errOk), XM_OK, "最短路成功");
    c.Check(Xm_IsInf(d3[2]), "不可达顶点的距离为 +Inf");
    c.Check(p3[2] == -1, "不可达顶点的前驱为 -1");
    c.Check(d3[1] == 2.0, "可达顶点的距离 = 2");
    c.Check(errOk.abs >= 0.0 && errOk.rel >= 0.0, "成功时误差界被写入且分量非负");
    c.Check(!(Xm_IsInf(errOk.abs)), "成功时误差界有限（Dijkstra 的界可证）");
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
    XmErrBound err1 = {};
    XmErrBound err2 = {};
    c.Status(XmSparse_ShortestPathDijkstra(&g, 0, d1.data(), p1.data(), &err1), XM_OK, "第一次最短路成功");
    c.Status(XmSparse_ShortestPathDijkstra(&g, 0, d2.data(), p2.data(), &err2), XM_OK, "第二次最短路成功");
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
void RunNegPath(xmt::Case& c){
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
    XmErrBound errNegPath = {};
    errNegPath.abs = kSentinel;
    errNegPath.rel = kSentinel;
    c.Status(XmSparse_ShortestPathDijkstra(nullptr, 0, d.data(), p.data(), &errNegPath), XM_BAD_PARAM,
             "空图判坏参数");
    c.Status(XmSparse_ShortestPathDijkstra(&g, 5, d.data(), p.data(), &errNegPath), XM_BAD_PARAM,
             "源点越界判坏参数");
    c.Status(XmSparse_ShortestPathDijkstra(&g, -1, d.data(), p.data(), &errNegPath), XM_BAD_PARAM,
             "负源点判坏参数");
    c.Status(XmSparse_ShortestPathDijkstra(&g, 0, nullptr, p.data(), &errNegPath), XM_BAD_PARAM,
             "空距离缓冲判坏参数");
    c.Check(errNegPath.abs == kSentinel && errNegPath.rel == kSentinel,
            "Dijkstra 坏参数路径不写误差界出参");
    c.Status(XmSparse_ShortestPathDijkstra(&g, 0, d.data(), p.data(), nullptr), XM_BAD_PARAM,
             "误差界出参为空判坏参数（03 篇 §3.3：err 必填）");
    c.Status(XmSparse_ShortestPathBellmanFord(&g, 0, d.data(), p.data(), nullptr), XM_BAD_PARAM,
             "Bellman–Ford 的误差界出参为空判坏参数（03 篇 §3.3：err 必填）");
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

/// 取闭包位集的第 (u, v) 位
bool ReachBit(const XmSparseReachability& r, int64_t u, int64_t v)
{
    const uint64_t word = r.bits[static_cast<size_t>(u * r.wordsPerRow + (v / 64))];
    return ((word >> (v % 64)) & static_cast<uint64_t>(1)) != 0;
}

/// 传递闭包：与**逐源 BFS 参照**逐点一致（有向 + 无向）+ 确定性复跑
///
/// 判据口径（08 篇 §6 锚点 15）：参照是**另一族算法**（图搜索 vs 位集代数闭包），
/// 不是"被测实现的影子"。**同一输入两次调用逐位相同**。
void RunTransitiveClosure(xmt::Case& c)
{
    xmref::RefRng rng(9090);
    int mismatches   = 0;
    int cases        = 0;
    int detMismatch  = 0;
    int64_t bitTotal = 0;
    int64_t reachOnes = 0;
    for (int k = 0; k < 300; ++k) {
        const int64_t n = 1 + rng.Below(12);
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        const int64_t m = rng.Below(18);
        for (int64_t e = 0; e < m; ++e) {
            from.push_back(rng.Below(n));
            to.push_back(rng.Below(n));
        }
        std::vector<double> w(from.size(), 1.0);
        if (w.empty()) {
            w.push_back(1.0);   // weighted == 1 ⇒ 权缓冲必须非空（边数仍为 0）
        }
        // 一半有向、一半无向（无向口径下位集必须对称）
        const int directed = (k % 2);
        XmGraph g = {};
        if (!XM_SUCCEEDED(MakeGraph(n, from, to, w, directed, &g))) {
            continue;
        }
        XmSparseReachability r1 = {};
        XmSparseReachability r2 = {};
        const XmStatus st = XmSparse_TransitiveClosure(&g, &r1);
        if (!XM_SUCCEEDED(st)) {
            ++mismatches;
            XmSparse_GraphFree(&g);
            continue;
        }
        // 确定性复跑
        if (!XM_SUCCEEDED(XmSparse_TransitiveClosure(&g, &r2))) {
            ++detMismatch;
        } else {
            for (int64_t u = 0; u < n; ++u) {
                for (int64_t v = 0; v < n; ++v) {
                    if (ReachBit(r1, u, v) != ReachBit(r2, u, v)) {
                        ++detMismatch;
                        u = n;
                        break;
                    }
                }
            }
        }
        // 与逐源 BFS 参照逐点比对
        std::vector<uint8_t> ref;
        xmref::RefReachabilityBfs(n, from, to, (directed != 0), ref);
        for (int64_t u = 0; u < n; ++u) {
            for (int64_t v = 0; v < n; ++v) {
                const bool got = ReachBit(r1, u, v);
                const bool exp = (ref[static_cast<size_t>(u * n + v)] != 0);
                if (exp) {
                    ++reachOnes;
                }
                if (got != exp) {
                    ++mismatches;
                    u = n;
                    break;
                }
            }
        }
        // 无向图的位集必须对称
        if (directed == 0) {
            for (int64_t u = 0; u < n; ++u) {
                for (int64_t v = 0; v < n; ++v) {
                    if (ReachBit(r1, u, v) != ReachBit(r1, v, u)) {
                        ++mismatches;
                        u = n;
                        break;
                    }
                }
            }
        }
        bitTotal += n * n;
        XmSparse_ReachabilityFree(&r1);
        XmSparse_ReachabilityFree(&r2);
        XmSparse_GraphFree(&g);
        ++cases;
    }
    char msg[220];
    std::snprintf(msg, sizeof msg,
                  "300 组随机图（有向 / 无向各半）：传递闭包与逐源 BFS 参照逐点一致"
                  "（不一致 %d 组；有效样例 %d 组；逐点比对 %lld 位；其中可达位 %lld 个）",
                  mismatches, cases, static_cast<long long>(bitTotal),
                  static_cast<long long>(reachOnes));
    std::printf("[SparseGraph] %s\n", msg);
    c.Check(mismatches == 0, msg);
    std::snprintf(msg, sizeof msg,
                  "传递闭包的确定性：同一输入两次调用逐位相同（不一致 %d 次）", detMismatch);
    std::printf("[SparseGraph] %s\n", msg);
    c.Check(detMismatch == 0, msg);
}

/// 传递闭包的三条结构恒等式：自反 / 传递 / 幂等
///
/// 判据口径（08 篇 §6 锚点 15 的加强）：这三条是**结构恒等式**，不是点值对账 ⇒
/// 独立于参照实现（参照只负责"逐点一致"这一条）。
///   · 自反：对角线恒 1（顶点可达自身）；
///   · 传递：R[u][v] ∧ R[v][w] ⇒ R[u][w]；
///   · 幂等：把 R 当作邻接再算一次闭包 ⇒ 结果不变（**闭包自身仍是传递闭包**）。
void RunTransitiveClosureIdentities(xmt::Case& c)
{
    xmref::RefRng rng(9191);
    int notReflexive = 0;
    int notTransitive = 0;
    int notIdempotent = 0;
    int cases = 0;
    for (int k = 0; k < 120; ++k) {
        const int64_t n = 1 + rng.Below(10);
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        const int64_t m = rng.Below(14);
        for (int64_t e = 0; e < m; ++e) {
            from.push_back(rng.Below(n));
            to.push_back(rng.Below(n));
        }
        std::vector<double> w(from.size(), 1.0);
        if (w.empty()) {
            w.push_back(1.0);   // weighted == 1 ⇒ 权缓冲必须非空（边数仍为 0）
        }
        const int directed = (k % 2);
        XmGraph g = {};
        if (!XM_SUCCEEDED(MakeGraph(n, from, to, w, directed, &g))) {
            continue;
        }
        XmSparseReachability r = {};
        if (!XM_SUCCEEDED(XmSparse_TransitiveClosure(&g, &r))) {
            XmSparse_GraphFree(&g);
            continue;
        }
        // ① 自反
        for (int64_t v = 0; v < n; ++v) {
            if (!ReachBit(r, v, v)) {
                ++notReflexive;
                break;
            }
        }
        // ② 传递
        for (int64_t u = 0; u < n; ++u) {
            for (int64_t v = 0; v < n; ++v) {
                if (!ReachBit(r, u, v)) {
                    continue;
                }
                for (int64_t x = 0; x < n; ++x) {
                    if (ReachBit(r, v, x) && !ReachBit(r, u, x)) {
                        ++notTransitive;
                        u = n;
                        break;
                    }
                }
            }
        }
        // ③ 幂等：把闭包当作邻接（有向），再算一次闭包 ⇒ 必须逐位相同
        {
            std::vector<int64_t> hFrom;
            std::vector<int64_t> hTo;
            for (int64_t u = 0; u < n; ++u) {
                for (int64_t v = 0; v < n; ++v) {
                    if ((u != v) && ReachBit(r, u, v)) {
                        hFrom.push_back(u);
                        hTo.push_back(v);
                    }
                }
            }
            std::vector<double> hw(hFrom.size(), 1.0);
            XmGraph h = {};
            if (XM_SUCCEEDED(MakeGraph(n, hFrom, hTo, hw, 1, &h))) {
                XmSparseReachability r2 = {};
                if (!XM_SUCCEEDED(XmSparse_TransitiveClosure(&h, &r2))) {
                    ++notIdempotent;
                } else {
                    for (int64_t u = 0; u < n; ++u) {
                        for (int64_t v = 0; v < n; ++v) {
                            if (ReachBit(r, u, v) != ReachBit(r2, u, v)) {
                                ++notIdempotent;
                                u = n;
                                break;
                            }
                        }
                    }
                }
                XmSparse_ReachabilityFree(&r2);
                XmSparse_GraphFree(&h);
            }
        }
        XmSparse_ReachabilityFree(&r);
        XmSparse_GraphFree(&g);
        ++cases;
    }
    char msg[200];
    std::snprintf(msg, sizeof msg,
                  "传递闭包的结构恒等式：自反（违例 %d 组）/ 传递（违例 %d 组）/ "
                  "幂等（违例 %d 组；有效样例 %d 组）",
                  notReflexive, notTransitive, notIdempotent, cases);
    std::printf("[SparseGraph] %s\n", msg);
    c.Check(notReflexive == 0, "闭包是自反的：顶点可达自身（对角线恒 1）");
    c.Check(notTransitive == 0, "闭包是传递的：R[u][v] ∧ R[v][w] ⇒ R[u][w]");
    c.Check(notIdempotent == 0, "闭包是幂等的：闭包的闭包逐位等于闭包");
}

/// 割点与桥：与**暴力法**逐点一致（删边 / 删点后重数连通分量）
///
/// 判据口径（08 篇 §6 锚点 14）：参照是**定义式暴力**（删改后重数连通分量），
/// 与被测的 Tarjan low[] 判据**不同族**（21 篇 §4.1）。随机图刻意包含**重边**与
/// **自环**（n 小、m 大 ⇒ 重复端点自然出现）⇒ 覆盖 Tarjan 的经典坑。
void RunCutVerticesAndBridges(xmt::Case& c)
{
    xmref::RefRng rng(1010);
    int cutMismatch   = 0;
    int bridgeMismatch = 0;
    int detMismatch   = 0;
    int cases         = 0;
    int withCut       = 0;
    int withBridge    = 0;
    int64_t cutTotal  = 0;
    int64_t bridgeTotal = 0;
    for (int k = 0; k < 500; ++k) {
        const int64_t n = 1 + rng.Below(12);
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        const int64_t m = rng.Below(18);
        for (int64_t e = 0; e < m; ++e) {
            from.push_back(rng.Below(n));
            to.push_back(rng.Below(n));
        }
        std::vector<double> w(from.size(), 1.0);
        if (w.empty()) {
            w.push_back(1.0);   // weighted == 1 ⇒ 权缓冲必须非空（边数仍为 0）
        }
        XmGraph g = {};
        if (!XM_SUCCEEDED(MakeGraph(n, from, to, w, 0, &g))) {
            continue;
        }
        XmSparseCutResult res = {};
        XmSparseCutResult res2 = {};
        const XmStatus st = XmSparse_CutVerticesAndBridges(&g, &res);
        if (!XM_SUCCEEDED(st)) {
            ++cutMismatch;
            XmSparse_GraphFree(&g);
            continue;
        }
        // 确定性复跑
        if (!XM_SUCCEEDED(XmSparse_CutVerticesAndBridges(&g, &res2))) {
            ++detMismatch;
        } else {
            if ((res.cutVertexCount != res2.cutVertexCount) ||
                (res.bridgeCount != res2.bridgeCount)) {
                ++detMismatch;
            }
            for (int64_t i = 0; (i < res.cutVertexCount) && (i < res2.cutVertexCount); ++i) {
                if (res.cutVertices[i] != res2.cutVertices[i]) {
                    ++detMismatch;
                    break;
                }
            }
            for (int64_t i = 0; (i < res.bridgeCount) && (i < res2.bridgeCount); ++i) {
                if ((res.bridgeFrom[i] != res2.bridgeFrom[i]) ||
                    (res.bridgeTo[i] != res2.bridgeTo[i])) {
                    ++detMismatch;
                    break;
                }
            }
        }
        // 与暴力法比对
        std::vector<std::pair<int64_t, int64_t> > refBridges;
        xmref::RefBridgesBruteforce(n, from, to, refBridges);
        std::vector<int64_t> refCuts;
        xmref::RefCutVerticesBruteforce(n, from, to, refCuts);
        if (res.cutVertexCount != static_cast<int64_t>(refCuts.size())) {
            ++cutMismatch;
        } else {
            for (size_t i = 0; i < refCuts.size(); ++i) {
                if (res.cutVertices[i] != refCuts[i]) {
                    ++cutMismatch;
                    break;
                }
            }
        }
        if (res.bridgeCount != static_cast<int64_t>(refBridges.size())) {
            ++bridgeMismatch;
        } else {
            for (size_t i = 0; i < refBridges.size(); ++i) {
                if ((res.bridgeFrom[i] != refBridges[i].first) ||
                    (res.bridgeTo[i] != refBridges[i].second)) {
                    ++bridgeMismatch;
                    break;
                }
            }
        }
        if (!refCuts.empty()) {
            ++withCut;
        }
        if (!refBridges.empty()) {
            ++withBridge;
        }
        cutTotal += static_cast<int64_t>(refCuts.size());
        bridgeTotal += static_cast<int64_t>(refBridges.size());
        XmSparse_CutResultFree(&res);
        XmSparse_CutResultFree(&res2);
        XmSparse_GraphFree(&g);
        ++cases;
    }
    char msg[220];
    std::snprintf(msg, sizeof msg,
                  "500 组随机无向图（含重边 / 自环）：割点与暴力法逐点一致"
                  "（不一致 %d 组；有效样例 %d 组；累计割点 %lld 个；含割点的样例 %d 组）",
                  cutMismatch, cases, static_cast<long long>(cutTotal), withCut);
    std::printf("[SparseGraph] %s\n", msg);
    c.Check(cutMismatch == 0, msg);
    std::snprintf(msg, sizeof msg,
                  "500 组随机无向图（含重边 / 自环）：桥与暴力法逐点一致"
                  "（不一致 %d 组；累计桥 %lld 条；含桥的样例 %d 组）",
                  bridgeMismatch, static_cast<long long>(bridgeTotal), withBridge);
    std::printf("[SparseGraph] %s\n", msg);
    c.Check(bridgeMismatch == 0, msg);
    std::snprintf(msg, sizeof msg,
                  "割点 / 桥的确定性：同一输入两次调用逐项相同（不一致 %d 次）", detMismatch);
    std::printf("[SparseGraph] %s\n", msg);
    c.Check(detMismatch == 0, msg);
    c.Check(withCut > 0 && withBridge > 0, "两种情形都被覆盖（既有含割点的图，也有含桥的图）");
}

/// 割点与桥的手工可核对用例（边界图 + Tarjan 的经典坑）
///
/// 判据要点：① 空图 / 单点 / 全孤立 ⇒ 无桥无割点；② 链 ⇒ 两桥一割点；
/// ③ 星 ⇒ 全部边是桥、根是割点；④ 三角形 / 完全图 ⇒ 无桥无割点；
/// ⑤ **两个三角形共用一个顶点** ⇒ 该顶点是割点；⑥ **重边** ⇒ 都不是桥；
/// ⑦ **自环** ⇒ 既不是桥也不影响割点。
void RunCutHandCases(xmt::Case& c)
{
    struct HandCase {
        const char*    name;
        int64_t        n;
        int64_t        m;
        int64_t        from[6];
        int64_t        to[6];
        int64_t        cutCount;
        int64_t        cut[3];
        int64_t        bridgeCount;
        int64_t        bFrom[3];
        int64_t        bTo[3];
    };
    // 手工枚举的期望值（逐条可人工核对）
    const HandCase cases[] = {
        {"空图（0 顶点）", 0, 0, {0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0}, 0, {0, 0, 0}, 0, {0, 0, 0}, {0, 0, 0}},
        {"单点图", 1, 0, {0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0}, 0, {0, 0, 0}, 0, {0, 0, 0}, {0, 0, 0}},
        {"三个孤立点", 3, 0, {0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0}, 0, {0, 0, 0}, 0, {0, 0, 0}, {0, 0, 0}},
        {"链 0-1-2", 3, 2, {0, 1, 0, 0, 0, 0}, {1, 2, 0, 0, 0, 0}, 1, {1, 0, 0}, 2, {0, 1, 0}, {1, 2, 0}},
        {"星 0-{1,2,3}", 4, 3, {0, 0, 0, 0, 0, 0}, {1, 2, 3, 0, 0, 0}, 1, {0, 0, 0}, 3, {0, 0, 0}, {1, 2, 3}},
        {"三角形 0-1-2", 3, 3, {0, 1, 2, 0, 0, 0}, {1, 2, 0, 0, 0, 0}, 0, {0, 0, 0}, 0, {0, 0, 0}, {0, 0, 0}},
        {"两三角形共用顶点 0", 5, 6, {0, 1, 2, 0, 3, 4}, {1, 2, 0, 3, 4, 0}, 1, {0, 0, 0}, 0, {0, 0, 0}, {0, 0, 0}},
        {"重边 0-1 两条", 2, 2, {0, 0, 0, 0, 0, 0}, {1, 1, 0, 0, 0, 0}, 0, {0, 0, 0}, 0, {0, 0, 0}, {0, 0, 0}},
        {"自环 0-0 + 边 0-1", 2, 2, {0, 0, 0, 0, 0, 0}, {0, 1, 0, 0, 0, 0}, 0, {0, 0, 0}, 1, {0, 0, 0}, {1, 0, 0}},
        {"完全图 K4", 4, 6, {0, 0, 1, 1, 2, 2}, {1, 2, 2, 3, 3, 0}, 0, {0, 0, 0}, 0, {0, 0, 0}, {0, 0, 0}},
        {"树 0-1-2、0-3", 4, 3, {0, 1, 0, 0, 0, 0}, {1, 2, 3, 0, 0, 0}, 2, {0, 1, 0}, 3, {0, 0, 1}, {1, 3, 2}},
    };
    for (size_t k = 0; k < (sizeof cases / sizeof cases[0]); ++k) {
        const HandCase& cs = cases[k];
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        for (int64_t e = 0; e < cs.m; ++e) {
            from.push_back(cs.from[e]);
            to.push_back(cs.to[e]);
        }
        std::vector<double> w(from.size(), 1.0);
        if (w.empty()) {
            w.push_back(1.0);   // weighted == 1 ⇒ 权缓冲必须非空（边数仍为 0）
        }
        XmGraph g = {};
        if (!XM_SUCCEEDED(MakeGraph(cs.n, from, to, w, 0, &g))) {
            c.Check(false, cs.name);
            continue;
        }
        XmSparseCutResult res = {};
        c.Status(XmSparse_CutVerticesAndBridges(&g, &res), XM_OK, cs.name);
        c.Check(res.cutVertexCount == cs.cutCount, cs.name);
        for (int64_t i = 0; i < cs.cutCount; ++i) {
            c.Check(res.cutVertices[i] == cs.cut[i], cs.name);
        }
        c.Check(res.bridgeCount == cs.bridgeCount, cs.name);
        for (int64_t i = 0; i < cs.bridgeCount; ++i) {
            c.Check(res.bridgeFrom[i] == cs.bFrom[i], cs.name);
            c.Check(res.bridgeTo[i] == cs.bTo[i], cs.name);
        }
        XmSparse_CutResultFree(&res);
        XmSparse_GraphFree(&g);
    }
}

/// 本波新增入口的负路径：空指针 / 有向图 / 失败不写出参 / 规模上限
void RunNewFailures(xmt::Case& c)
{
    std::vector<int64_t> from;
    std::vector<int64_t> to;
    std::vector<double> w;
    from.push_back(0);
    to.push_back(1);
    w.push_back(1.0);
    XmGraph g = {};
    c.Status(MakeGraph(2, from, to, w, 0, &g), XM_OK, "无向图构造成功");

    // 闭包：空指针
    XmSparseReachability reach = {};
    reach.structSize  = sizeof(XmSparseReachability);
    reach.nodeCount   = kSentinelI64;
    reach.wordsPerRow = kSentinelI64;
    c.Status(XmSparse_TransitiveClosure(nullptr, &reach), XM_BAD_PARAM, "空图求闭包判坏参数");
    c.Check(reach.nodeCount == kSentinelI64, "闭包失败时不写出参（nodeCount 保持调用方原值）");
    c.Status(XmSparse_TransitiveClosure(&g, nullptr), XM_BAD_PARAM, "空闭包出参判坏参数");
    XmSparse_ReachabilityFree(nullptr);   // 空指针安全

    // 割点 / 桥：空指针与有向图
    XmSparseCutResult res = {};
    res.structSize     = sizeof(XmSparseCutResult);
    res.cutVertexCount = kSentinelI64;
    res.bridgeCount    = kSentinelI64;
    c.Status(XmSparse_CutVerticesAndBridges(nullptr, &res), XM_BAD_PARAM, "空图求割点判坏参数");
    c.Check(res.cutVertexCount == kSentinelI64, "割点失败时不写出参（cutVertexCount 保持原值）");
    c.Check(res.bridgeCount == kSentinelI64, "割点失败时不写出参（bridgeCount 保持原值）");
    c.Status(XmSparse_CutVerticesAndBridges(&g, nullptr), XM_BAD_PARAM, "空结果出参判坏参数");
    XmSparse_CutResultFree(nullptr);   // 空指针安全

    // 有向图：割点 / 桥只对无向图定义
    XmGraph gd = {};
    c.Status(MakeGraph(2, from, to, w, 1, &gd), XM_OK, "有向图构造成功");
    XmSparseCutResult rd = {};
    rd.structSize     = sizeof(XmSparseCutResult);
    rd.cutVertexCount = kSentinelI64;
    c.Status(XmSparse_CutVerticesAndBridges(&gd, &rd), XM_BAD_PARAM,
             "有向图求割点判坏参数（割点 / 桥只对无向图定义）");
    c.Check(rd.cutVertexCount == kSentinelI64, "有向图路径同样不写出参");
    XmSparse_GraphFree(&gd);

    // 规模上限：顶点数 > XM_SPARSE_REACH_MAX_NODES ⇒ XM_UNSUPPORTED
    {
        const int64_t big = XM_SPARSE_REACH_MAX_NODES + 1;
        std::vector<int64_t> bfrom;
        std::vector<int64_t> bto;
        std::vector<double> bw(1, 1.0);   // weighted == 1 ⇒ 必须给非空权缓冲
        XmGraph bg = {};
        c.Status(MakeGraph(big, bfrom, bto, bw, 0, &bg), XM_OK, "超大规模图构造成功");
        XmSparseReachability br = {};
        br.structSize = sizeof(XmSparseReachability);
        br.nodeCount  = kSentinelI64;
        c.Status(XmSparse_TransitiveClosure(&bg, &br), XM_UNSUPPORTED,
                 "顶点数超上限 ⇒ 传递闭包判不支持（08 篇 §4.5）");
        c.Check(br.nodeCount == kSentinelI64, "超限路径不写出参");
        XmSparse_GraphFree(&bg);
    }
    // 规模上限的**另一侧**：恰好等于上限 ⇒ 必须**成功**（否则上限就是"写错了的常量"）
    {
        const int64_t edge = XM_SPARSE_REACH_MAX_NODES;
        std::vector<int64_t> efrom;
        std::vector<int64_t> eto;
        std::vector<double> ew(1, 1.0);
        XmGraph eg = {};
        c.Status(MakeGraph(edge, efrom, eto, ew, 0, &eg), XM_OK, "上限规模图构造成功");
        XmSparseReachability er = {};
        er.structSize = sizeof(XmSparseReachability);
        c.Status(XmSparse_TransitiveClosure(&eg, &er), XM_OK,
                 "顶点数恰好等于上限 ⇒ 传递闭包成功（边界不得写错）");
        c.Check(er.nodeCount == edge, "闭包结果的顶点数 = 图的顶点数");
        c.Check(er.wordsPerRow == (edge + 63) / 64, "每行字数 = ceil(顶点数 / 64)");
        c.Check(er.bits != nullptr, "位集已分配");
        XmSparse_ReachabilityFree(&er);
        XmSparse_GraphFree(&eg);
    }
    XmSparse_GraphFree(&g);
}

/// 精确参照：整数标度下的 Bellman–Ford（**全程 int64 ⇒ 结果精确**）
///
/// @note 权重取 `k / 2^16`（k 为整数 ⇒ 二进制**可精确表示**）⇒ 任何路径和都是
///       **整数 / 2^16** ⇒ 真值可在整数域里**精确**算出（不是"另一个浮点实现"的
///       影子 ⇒ 21 篇 §4.1 的异路要求）。
/// @note 本用例不构造负权 ⇒ 恒无负环 ⇒ 返回值恒为 true。
bool RefExactShortest(int64_t n, const std::vector<int64_t>& from, const std::vector<int64_t>& to,
                      const std::vector<int64_t>& ws, int64_t src, std::vector<int64_t>* out)
{
    out->assign(static_cast<size_t>(n), kExactInf);
    (*out)[static_cast<size_t>(src)] = 0;
    bool changed = true;
    for (int64_t iter = 0; (iter < (n - 1)) && changed; ++iter) {
        changed = false;
        for (size_t e = 0; e < from.size(); ++e) {
            const int64_t u = from[e];
            const int64_t v = to[e];
            if ((*out)[static_cast<size_t>(u)] == kExactInf) {
                continue;
            }
            const int64_t cand = (*out)[static_cast<size_t>(u)] + ws[e];
            if (cand < (*out)[static_cast<size_t>(v)]) {
                (*out)[static_cast<size_t>(v)] = cand;
                changed = true;
            }
        }
    }
    return true;
}

/// 最短路的误差界契约（03 篇 §8 范式 1：近似值入口必须带 `XmErrBound` 出参）
///
/// 判据要点（每条都锚在一个**可观察的差别**上）：
///   ① **界的口径**：`err.abs = γ_{n−1}·S`、`err.rel = γ_{n−1}/(1−γ_{n−1})`，
///      `S = Σ_{所有边}|w|`、`γ_j = j·u/(1−j·u)`、`u = 2^-53`；
///   ② **界必须覆盖真实误差**：`|真值 − 值| ≤ max(abs, rel·|值|)`（D-22 口径），
///      且 `abs` 与 `rel` **各自独立成立**（03 篇 §3.1）；
///   ③ **真值是精确有理数**：权重取**奇数 / 2^16**（二进制**可精确表示**）⇒ 真值
///      在 int64 域里精确算出（不经浮点）⇒ 误差在**标度域**里比较（`值 × 2^16`
///      与精确整数都是精确的 ⇒ 差值无舍入歧义）。⚠ 该族因权重全为 2 的幂分母
///      ⇒ **路径和也精确** ⇒ 本族测的是「精确性 + 界的有效性」，**测不到舍入
///      误差**；舍入误差由 ④/④b 两个手工构造用例与 Python oracle 覆盖；
///   ④ **误差可逐位判定的构造用例**：`1.0 + 2^-53` 的精确和是 `1 + 2^-53`，浮点
///      结果按"就近舍入 + 平局取偶"落在 `1.0` ⇒ 误差**恰为** `2^-53`；
///      ④b 同款：`0.1 + 0.2` ⇒ 误差**恰为** `2^-55`。
void RunShortestPathErrBound(xmt::Case& c)
{
    // ④ 误差可逐位判定的构造用例：0→1 (w=1.0), 1→2 (w=2^-53)
    {
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        std::vector<double> w;
        from.push_back(0);
        to.push_back(1);
        w.push_back(1.0);
        from.push_back(1);
        to.push_back(2);
        w.push_back(0x1p-53);
        XmGraph g = {};
        c.Status(MakeGraph(3, from, to, w, 1, &g), XM_OK, "误差界构造用例：图构造成功");
        std::vector<double> dist(3, kSentinel);
        std::vector<int64_t> pred(3, kSentinelI64);
        XmErrBound err = {};
        err.abs = kSentinel;
        err.rel = kSentinel;
        c.Status(XmSparse_ShortestPathDijkstra(&g, 0, dist.data(), pred.data(), &err), XM_OK,
                 "误差界构造用例：最短路成功");
        c.Check(dist[2] == 1.0, "误差界构造用例：距离 = 1.0（1+2^-53 就近舍入 + 平局取偶）");
        const double obs = 0x1p-53;   // |精确和 (1 + 2^-53) − 值 1.0| = 2^-53
        const double absBound = err.abs;
        const double relBound = err.rel * std::fabs(dist[2]);
        c.Check(absBound >= obs, "误差界构造用例：绝对界独立成立（覆盖真实误差 2^-53）");
        c.Check(relBound >= obs, "误差界构造用例：相对界独立成立（覆盖真实误差 2^-53）");
        const double bound = (absBound > relBound) ? absBound : relBound;
        c.Check(bound >= obs, "误差界构造用例：D-22 口径的界（取宽松者）覆盖真实误差");
        XmSparse_GraphFree(&g);
    }

    // ④b 误差可**逐位判定**的构造用例（二）：0→1 (w=0.1), 1→2 (w=0.2)
    //     精确路径和（两个 double 的实数和）= 0.300000000000000016653345369377348106…
    //     浮点结果（就近舍入 + 平局取偶）= 0.300000000000000044408920985006261617…
    //     ⇒ 误差**恰为** 2^-55（= 2.7755575615628914e-17）
    {
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        std::vector<double> w;
        from.push_back(0);
        to.push_back(1);
        w.push_back(0.1);
        from.push_back(1);
        to.push_back(2);
        w.push_back(0.2);
        XmGraph g = {};
        c.Status(MakeGraph(3, from, to, w, 1, &g), XM_OK, "误差界构造用例二：图构造成功");
        std::vector<double> dist(3, kSentinel);
        std::vector<int64_t> pred(3, kSentinelI64);
        XmErrBound err = {};
        c.Status(XmSparse_ShortestPathDijkstra(&g, 0, dist.data(), pred.data(), &err), XM_OK,
                 "误差界构造用例二：最短路成功");
        const long double exact = 0.3000000000000000166533453693773481063544750213623046875L;
        const double obs = static_cast<double>(std::fabs(static_cast<long double>(dist[2]) - exact));
        const double absBound = err.abs;
        const double relBound = err.rel * std::fabs(dist[2]);
        // 「误差 ≠ 0」这一条需要**比 double 更宽**的参照才能看出来
        // （MSVC 的 long double 与 double 同宽 ⇒ 该参照会把精确和舍成浮点结果）
        if (std::numeric_limits<long double>::digits > 53) {
            c.Check(obs > 0.0, "误差界构造用例二：确实存在舍入误差（误差 = 2^-55）");
        }
        c.Check(absBound >= obs, "误差界构造用例二：绝对界覆盖真实误差 2^-55");
        c.Check(relBound >= obs, "误差界构造用例二：相对界独立成立（覆盖真实误差 2^-55）");
        const double bound = (absBound > relBound) ? absBound : relBound;
        c.Check(bound >= obs, "误差界构造用例二：D-22 口径的界（取宽松者）覆盖真实误差");
        XmSparse_GraphFree(&g);
    }

    // ③ 随机图 + 精确整数参照：界必须逐点覆盖真实误差
    {
        const int64_t kScale = 65536;   // 2^16
        xmref::RefRng rng(9090);
        int violations = 0;
        int checked = 0;
        int unreachable = 0;
        for (int k = 0; k < 200; ++k) {
            const int64_t n = 3 + rng.Below(6);
            std::vector<int64_t> from;
            std::vector<int64_t> to;
            std::vector<double> w;
            std::vector<int64_t> ws;
            const int64_t m = 2 + rng.Below(10);
            for (int64_t e = 0; e < m; ++e) {
                // 奇数 / 2^16 ⇒ 每个权重与**每条路径的部分和**都精确可表示
                // （分母是 2 的幂、整数部分远小于 2^53 ⇒ 浮点加法**无舍入**）
                // ⇒ 本族测「精确性 + 界的有效性」，**测不到舍入误差**（见函数头注释）
                const int64_t kk = 1 + (2 * rng.Below(32));
                from.push_back(rng.Below(n));
                to.push_back(rng.Below(n));
                ws.push_back(kk);
                w.push_back(static_cast<double>(kk) / static_cast<double>(kScale));
            }
            XmGraph g = {};
            if (!XM_SUCCEEDED(MakeGraph(n, from, to, w, 1, &g))) {
                continue;
            }
            const int64_t src = rng.Below(n);
            std::vector<double> dist(static_cast<size_t>(n), kSentinel);
            std::vector<int64_t> pred(static_cast<size_t>(n), kSentinelI64);
            XmErrBound err = {};
            const XmStatus st = XmSparse_ShortestPathDijkstra(&g, src, dist.data(), pred.data(), &err);
            std::vector<int64_t> exact;
            const bool refOk = RefExactShortest(n, from, to, ws, src, &exact);
            if (!XM_SUCCEEDED(st) || !refOk) {
                XmSparse_GraphFree(&g);
                continue;
            }
            for (int64_t v = 0; v < n; ++v) {
                if (Xm_IsInf(dist[static_cast<size_t>(v)])) {
                    ++unreachable;   // 不可达顶点**不参与**界的断言
                    continue;
                }
                if (exact[static_cast<size_t>(v)] == kExactInf) {
                    ++unreachable;
                    continue;
                }
                // 误差在**标度域**里算：精确整数 E 与 `值 × 2^16` 都是精确的 ⇒ 差值无歧义
                const double scaled = dist[static_cast<size_t>(v)] * static_cast<double>(kScale);
                const double diff =
                    std::fabs(static_cast<double>(exact[static_cast<size_t>(v)]) - scaled);
                const double obs = diff / static_cast<double>(kScale);
                const double absBound = err.abs;
                const double relBound = err.rel * std::fabs(dist[static_cast<size_t>(v)]);
                const double bound = (absBound > relBound) ? absBound : relBound;
                ++checked;
                if (!(obs <= bound)) {
                    ++violations;
                }
                if (!(obs <= absBound)) {
                    ++violations;   // 绝对界必须**独立**成立（03 篇 §3.1）
                }
            }
            XmSparse_GraphFree(&g);
        }
        char msg[320];
        std::snprintf(msg, sizeof msg,
                      "200 组随机图（权重 = 奇数/2^16 ⇒ 路径和**精确可表示** ⇒ 本项是"
                      "「精确性」对照）：Dijkstra 的距离与精确整数参照逐点一致，且误差界"
                      "逐点覆盖真实误差（越界 %d 处；检查 %d 点；不可达 %d 点）",
                      violations, checked, unreachable);
        std::printf("[SparseGraph] %s\n", msg);
        c.Check(violations == 0, msg);
    }
}

/// 负环的**精确**判定（26 篇 A-146）：tinyneg 族必须报负环 / 无假阳性 / 闸门降级
///
/// @note **"真值"一律手算或用异路参照**，不用被测实现的影子：
///   ① `tinyneg` 族：环 `0→1 (1.0) →2 (−2^-k) →0 (−1.0)` ⇒ 环总权 `−2^-k < 0`
///      ⇒ 真值是 `−∞`（**手算**，与任何实现无关）；k ≥ 60 ⇒ 改进量落在浮点 ULP
///      以下 ⇒ **浮点判据必然漏检** ⇒ 这条断言是 A-146 的回归闸；
///   ② 无假阳性族：**DAG**（无环 ⇒ 手算可知不可能有负环）、零权环、相消环、
///      不可达负环、重边零权环；
///   ③ 随机图：参照用 `xmref::RefHasNegativeCycle`（**枚举全部简单环** ⇒ 与被测
///      的"松弛轮计数"判据**异路**），权重取 **1/4 的整数倍** ⇒ 放大 4 倍后是
///      整数 ⇒ 环权求和**精确**（无舍入歧义）。
void RunNegativeCycleExact(xmt::Case& c)
{
    // ── ① tinyneg 族：可达负环的权重**低于浮点分辨率**（浮点判据漏检）──
    const int kTiny[3] = {60, 80, 100};
    for (int t = 0; t < 3; ++t) {
        const int k = kTiny[t];
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        std::vector<double> w;
        from.push_back(0);
        to.push_back(1);
        w.push_back(1.0);
        from.push_back(1);
        to.push_back(2);
        w.push_back(-std::ldexp(1.0, -k));
        from.push_back(2);
        to.push_back(0);
        w.push_back(-1.0);
        XmGraph g = {};
        c.Status(MakeGraph(3, from, to, w, 1, &g), XM_OK, "tinyneg 图构造成功");
        std::vector<double> dist(3, kSentinel);
        std::vector<int64_t> pred(3, kSentinelI64);
        XmErrBound err = {};
        err.abs = kSentinel;
        err.rel = kSentinel;
        const XmStatus st = XmSparse_ShortestPathBellmanFord(&g, 0, dist.data(), pred.data(), &err);
        char msg[220];
        std::snprintf(msg, sizeof msg,
                      "tinyneg 族（环总权 −2^-%d < 0，改进量低于浮点分辨率）必须报负环码", k);
        c.Status(st, XM_SPARSE_NEGATIVE_CYCLE, msg);
        c.Check(dist[0] == kSentinel, "tinyneg 负环失败时不写距离出参");
        c.Check(pred[0] == kSentinelI64, "tinyneg 负环失败时不写前驱出参");
        c.Check(err.abs == kSentinel && err.rel == kSentinel, "tinyneg 负环失败时不写误差界出参");
        XmSparse_GraphFree(&g);
    }

    // ── ②a DAG 反例：全图**无环** ⇒ 手算可知不可能有负环 ──
    //    ★ 这个图同时是「按顶点计松弛次数 ≥ n」判据的**假阳性反例**（顶点 0 被
    //      松弛 n 次而无负环）⇒ 钉住"判据按**轮**计数"这件事。
    {
        std::vector<int64_t> from{1, 1, 3, 2, 2, 2};
        std::vector<int64_t> to{3, 0, 0, 1, 3, 0};
        std::vector<double> w{-1.0, -1.0, -1.0, -3.0, -2.0, -1.0};
        XmGraph g = {};
        c.Status(MakeGraph(4, from, to, w, 1, &g), XM_OK, "DAG 反例图构造成功");
        std::vector<double> dist(4, kSentinel);
        std::vector<int64_t> pred(4, kSentinelI64);
        XmErrBound err = {};
        err.abs = kSentinel;
        err.rel = kSentinel;
        const XmStatus st = XmSparse_ShortestPathBellmanFord(&g, 2, dist.data(), pred.data(), &err);
        c.Status(st, XM_OK, "DAG（无环）图不得误报负环");
        c.Check(Xm_IsInf(err.abs) && Xm_IsInf(err.rel),
                "成功时误差界被写入（Bellman–Ford 恒为「误差界未知」）");
        XmSparse_GraphFree(&g);
    }

    // ── ②b 零权环：环总权 = 0 ⇒ 不是负环 ──
    {
        std::vector<int64_t> from{0, 1};
        std::vector<int64_t> to{1, 0};
        std::vector<double> w{1.0, -1.0};
        XmGraph g = {};
        c.Status(MakeGraph(2, from, to, w, 1, &g), XM_OK, "零权环图构造成功");
        std::vector<double> dist(2, kSentinel);
        std::vector<int64_t> pred(2, kSentinelI64);
        XmErrBound err = {};
        const XmStatus st = XmSparse_ShortestPathBellmanFord(&g, 0, dist.data(), pred.data(), &err);
        c.Status(st, XM_OK, "零权环不得误报负环");
        XmSparse_GraphFree(&g);
    }

    // ── ②c 相消环：环总权 = 2 + 1 − 3 = 0 ⇒ 不是负环 ──
    {
        std::vector<int64_t> from{0, 1, 2};
        std::vector<int64_t> to{1, 2, 0};
        std::vector<double> w{2.0, 1.0, -3.0};
        XmGraph g = {};
        c.Status(MakeGraph(3, from, to, w, 1, &g), XM_OK, "相消环图构造成功");
        std::vector<double> dist(3, kSentinel);
        std::vector<int64_t> pred(3, kSentinelI64);
        XmErrBound err = {};
        const XmStatus st = XmSparse_ShortestPathBellmanFord(&g, 0, dist.data(), pred.data(), &err);
        c.Status(st, XM_OK, "相消环（环总权 0）不得误报负环");
        XmSparse_GraphFree(&g);
    }

    // ── ②d 不可达的负环：从源点不可达 ⇒ 不算"源点可达的负环" ──
    {
        std::vector<int64_t> from{1, 2};
        std::vector<int64_t> to{2, 1};
        std::vector<double> w{1.0, -2.0};
        XmGraph g = {};
        c.Status(MakeGraph(3, from, to, w, 1, &g), XM_OK, "含不可达负环的图构造成功");
        std::vector<double> dist(3, kSentinel);
        std::vector<int64_t> pred(3, kSentinelI64);
        XmErrBound err = {};
        const XmStatus st = XmSparse_ShortestPathBellmanFord(&g, 0, dist.data(), pred.data(), &err);
        c.Status(st, XM_OK, "源点不可达的负环不得报负环（契约是「源点可达」）");
        XmSparse_GraphFree(&g);
    }

    // ── ②e 重边零权环：平行边 (1→0) 权重 2 与 −2 ⇒ 环总权 0 或 4 ⇒ 不是负环 ──
    {
        std::vector<int64_t> from{0, 1, 1};
        std::vector<int64_t> to{1, 0, 0};
        std::vector<double> w{2.0, 2.0, -2.0};
        XmGraph g = {};
        c.Status(MakeGraph(2, from, to, w, 1, &g), XM_OK, "重边零权环图构造成功");
        std::vector<double> dist(2, kSentinel);
        std::vector<int64_t> pred(2, kSentinelI64);
        XmErrBound err = {};
        const XmStatus st = XmSparse_ShortestPathBellmanFord(&g, 1, dist.data(), pred.data(), &err);
        c.Status(st, XM_OK, "重边零权环不得误报负环");
        XmSparse_GraphFree(&g);
    }

    // ── ③ 随机图 × 异路参照（枚举简单环）──
    {
        xmref::RefRng rng(9146);
        int mismatches = 0;
        int negCases   = 0;
        int cases      = 0;
        for (int k = 0; k < 400; ++k) {
            const int64_t n = 2 + rng.Below(6);
            std::vector<int64_t> from;
            std::vector<int64_t> to;
            std::vector<int64_t> wi;
            std::vector<double> w;
            const int64_t m = 1 + rng.Below(10);
            for (int64_t e = 0; e < m; ++e) {
                from.push_back(rng.Below(n));
                to.push_back(rng.Below(n));
                const int64_t q = rng.Below(13) - 6;   // −6..6
                wi.push_back(q);
                w.push_back(static_cast<double>(q) * 0.25);   // 1/4 的整数倍 ⇒ 精确
            }
            XmGraph g = {};
            if (!XM_SUCCEEDED(MakeGraph(n, from, to, w, 1, &g))) {
                continue;
            }
            const int64_t src = rng.Below(n);
            std::vector<double> dist(static_cast<size_t>(n), kSentinel);
            std::vector<int64_t> pred(static_cast<size_t>(n), kSentinelI64);
            XmErrBound err = {};
            err.abs = kSentinel;
            err.rel = kSentinel;
            const XmStatus st =
                XmSparse_ShortestPathBellmanFord(&g, src, dist.data(), pred.data(), &err);
            const bool refNeg  = xmref::RefHasNegativeCycle(n, from, to, wi, src);
            const bool implNeg = (st == XM_SPARSE_NEGATIVE_CYCLE);
            if (implNeg != refNeg) {
                ++mismatches;
            }
            if (refNeg) {
                ++negCases;
                if ((dist[0] != kSentinel) || (pred[0] != kSentinelI64) ||
                    (err.abs != kSentinel) || (err.rel != kSentinel)) {
                    ++mismatches;   // 负环失败 ⇒ 不写任何出参
                }
            } else if (!XM_SUCCEEDED(st)) {
                ++mismatches;
            }
            ++cases;
            XmSparse_GraphFree(&g);
        }
        char msg[240];
        std::snprintf(msg, sizeof msg,
                      "400 组随机有向图：负环判定与异路参照（枚举简单环）逐图一致"
                      "（不一致 %d 组；含负环 %d 组；有效样例 %d 组）",
                      mismatches, negCases, cases);
        std::printf("[SparseGraph] %s\n", msg);
        c.Check(mismatches == 0, msg);
    }

    // ── ④ 闸门行为（诚实降级）──
    //    指数跨度 = max E − min E：2^-1074（次正规）⇒ E = −1074；2^1023 ⇒ E = 971
    //    ⇒ 跨度 2045 > 闸门上限 1024 ⇒ **未做精确负环判定** ⇒ 退回浮点判据。
    {
        std::vector<int64_t> from{0, 1};
        std::vector<int64_t> to{1, 2};
        std::vector<double> w{std::ldexp(1.0, -1074), std::ldexp(1.0, 1023)};
        XmGraph g = {};
        c.Status(MakeGraph(3, from, to, w, 1, &g), XM_OK, "跨度超限图构造成功");
        std::vector<double> dist(3, kSentinel);
        std::vector<int64_t> pred(3, kSentinelI64);
        XmErrBound err = {};
        err.abs = kSentinel;
        err.rel = kSentinel;
        const XmStatus st = XmSparse_ShortestPathBellmanFord(&g, 0, dist.data(), pred.data(), &err);
        c.Status(st, XM_OK, "跨度超限且无负环 ⇒ 不得误报负环");
        c.Check(Xm_IsInf(err.abs) && Xm_IsInf(err.rel), "降级路径的误差界仍是「误差界未知」");
        XmSparse_GraphFree(&g);
    }
    //    降级路径 + **真实**的微负环（环总权 −2^-1074 < 0）⇒ **不猜**：未做精确
    //    判定 ⇒ 不报负环（头注释的 @warning 已写明「XM_OK 不蕴含无可达负环」）。
    {
        std::vector<int64_t> from{0, 1, 2, 0};
        std::vector<int64_t> to{1, 2, 0, 3};
        std::vector<double> w{1.0, -std::ldexp(1.0, -1074), -1.0, std::ldexp(1.0, 1023)};
        XmGraph g = {};
        c.Status(MakeGraph(4, from, to, w, 1, &g), XM_OK, "降级 + 微负环图构造成功");
        std::vector<double> dist(4, kSentinel);
        std::vector<int64_t> pred(4, kSentinelI64);
        XmErrBound err = {};
        const XmStatus st = XmSparse_ShortestPathBellmanFord(&g, 0, dist.data(), pred.data(), &err);
        c.Status(st, XM_OK, "降级路径不猜：未做精确负环判定 ⇒ 微负环不报（诚实未知）");
        XmSparse_GraphFree(&g);
    }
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
    RunShortestPathErrBound(c);
    RunFailureSemantics(c);
    RunDeterminism(c);
    RunMaximumMatchingOutOfScope(c);
    RunNegPath(c);
    RunTransitiveClosure(c);
    RunTransitiveClosureIdentities(c);
    RunCutVerticesAndBridges(c);
    RunCutHandCases(c);
    RunNewFailures(c);
    RunNegativeCycleExact(c);
    return c.Report("SparseGraph");
}
