/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SparseRef.h
 *  模块:   tests/Unit/Sparse（L4 稀疏与图） / reference（参照侧 oracle）
 *  职责:   与被测实现**异路**的参照算法：稠密累加、朴素 Bellman–Ford、并查集
 *          分量、拓扑序合法性检查、暴力最小带宽
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 参照必须与被测**不同路**，否则 oracle 只是"实现的影子"**：本仓刚
 *      发生过真实事故（26 篇 A-041 / A-050：自研参照侧自己算错、却把正确的
 *      实现判成错）。故本文件里的每条参照都与库内实现**算法不同**：
 *        · 装配参照 = **稠密数组按行主序扫描**（库内 = 排序 + 去重 + 累加）；
 *        · 最短路参照 = **边表顺序松弛**的朴素 Bellman–Ford（库内 = 按起点
 *          升序遍历 CSR + 确定性二叉堆）；
 *        · 分量参照 = **并查集**（库内 = 显式栈 BFS）；
 *        · 带宽参照 = **枚举全部置换**的暴力搜索（库内 = RCM 贪心）；
 *        · **传递闭包参照 = 逐源 BFS 的图搜索**（库内 = 位集 Warshall 代数闭包）；
 *        · **桥 / 割点参照 = 逐边 / 逐点删改后重数连通分量**（库内 = 迭代式
 *          Tarjan 的 low[] 判据）。★ 后者是**另一族算法**（定义式暴力 vs 判据式
 *          推导），不是"Tarjan 的另一份实现"（21 篇 §4.1 的 oracle 分级纪律）。
 *
 *      **R2 参照侧自己也要能失败**：每条参照都带**自校验**（已知常量的闭式
 *      答案、恒等式、单调性），自校验不过 ⇒ 判据自己报错，而不是把被测判红。
 *      这是 26 篇 A-040 的教训："先把数分清是被测对象报的，还是判据自己算的"。
 *
 *      **R3 参照侧不依赖任何外部 oracle**：MPFR / FLINT 在本机不可用于稀疏与图
 *      ⇒ 参照全部自写；为避免浮点求和顺序造成末位差异，**权重与取值一律用
 *      精确可表示的整数/半整数** ⇒ 参照与被测可以**逐位**比对（不是"差不多"）。
 *
 *      **R4 暴力法对「重边」与「自环」的口径**（Tarjan 的经典坑，判据侧必须与
 *      被测同口径，否则是判据自己错）：① **重边**按**边条数**计 —— 删掉其中
 *      **一条**后另一条仍在 ⇒ **都不是桥**；② **自环**删掉不改变连通性 ⇒
 *      **既不是桥**、也**不影响割点**；③ **孤立顶点**删掉只减少一个连通分量
 *      ⇒ 分量数不增 ⇒ **不是割点**（判据用"分量数**增加**"而不是"减少"）。
 *------------------------------------------------------------------------------
 *  依赖:   无（仅标准库）
 *  导出:   xmref 命名空间下的 RefRng、RefAccumulateDense、RefBellmanFord、
 *          RefComponentsUnionFind、RefTopologicalValid、RefTopologicalOrderDfs、
 *          RefMinBandwidth、RefGridEdges、RefReachabilityBfs、RefComponentCount、
 *          RefBridgesBruteforce、RefCutVerticesBruteforce、RefSelfCheck、
 *          RefHasNegativeCycle
 *  不变量: ① RefSelfCheck 恒返回 true（否则判据自身失效）；
 *          ② 参照输出与被测输出在精确整数权重下**逐位相同**
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev2  新增 `RefHasNegativeCycle`（**枚举全部简单环**判负环：
 *                      与被测的"松弛轮计数"判据**异路**；26 篇 A-146 的负环判定
 *                      改成整数域精确判据 ⇒ 判据侧必须异路且可手算）
 *      2026-10-21  rev1  初版（W4-L4-01：L4 稀疏与图层第一批 —— 参照侧 oracle）
 *============================================================================*/
#ifndef XMATH_TESTS_UNIT_SPARSE_REFERENCE_SPARSEREF_H
#define XMATH_TESTS_UNIT_SPARSE_REFERENCE_SPARSEREF_H

#include <algorithm>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace xmref {

/// 确定性 LCG（参照侧的随机源：**不依赖本仓任何 PRNG 层** ⇒ 不被 L8 的实现牵动）
class RefRng {
public:
    /// 以给定种子构造
    explicit RefRng(uint64_t seed)
        : m_state(seed)
    {
    }

    /// 取下一个 64 位值（PCG-LCG 变体：固定乘数 + 固定增量）
    uint64_t Next()
    {
        m_state = (m_state * 6364136223846793005ULL) + 1442695040888963407ULL;
        return m_state;
    }

    /// 取 [0, n) 内的整数（n <= 0 时返回 0）
    int64_t Below(int64_t n)
    {
        if (n <= 0) {
            return 0;
        }
        return static_cast<int64_t>(Next() % static_cast<uint64_t>(n));
    }

private:
    uint64_t m_state;
};

/// 参照：稠密累加（行主序扫描 + **插入序**累加）
/// @note 与库内"排序 + 去重 + 累加"**异路**；重复项按 COO 中的插入序相加。
/// @param dense 输出：长度 rows*cols 的稠密累加结果（0 表示该位置无条目）
inline void RefAccumulateDense(const std::vector<int64_t>& row, const std::vector<int64_t>& col,
                                const std::vector<double>& val, int64_t rows, int64_t cols,
                                std::vector<double>& dense)
{
    dense.assign(static_cast<size_t>(rows * cols), 0.0);
    for (size_t k = 0; k < row.size(); ++k) {
        const size_t idx = static_cast<size_t>(row[k] * cols + col[k]);
        dense[idx] += val[k];
    }
}

/// 参照：朴素 Bellman–Ford（**按边表顺序**松弛，与库内"按起点升序遍历 CSR"异路）
/// @param dist 输出：长度 n 的距离（不可达为 +Inf）
/// @return true = 未检出负环；false = 存在从源点可达的负环
inline bool RefBellmanFord(int64_t n, const std::vector<int64_t>& from,
                            const std::vector<int64_t>& to, const std::vector<double>& w, int64_t src,
                            std::vector<double>& dist)
{
    const double kInf = std::numeric_limits<double>::infinity();
    dist.assign(static_cast<size_t>(n), kInf);
    if ((src < 0) || (src >= n)) {
        return true;
    }
    dist[static_cast<size_t>(src)] = 0.0;
    for (int64_t iter = 0; iter < (n - 1); ++iter) {
        bool changed = false;
        for (size_t e = 0; e < from.size(); ++e) {
            const int64_t u = from[e];
            const int64_t v = to[e];
            if (dist[static_cast<size_t>(u)] == kInf) {
                continue;
            }
            const double nd = dist[static_cast<size_t>(u)] + w[e];
            if (nd < dist[static_cast<size_t>(v)]) {
                dist[static_cast<size_t>(v)] = nd;
                changed = true;
            }
        }
        if (!changed) {
            break;
        }
    }
    for (size_t e = 0; e < from.size(); ++e) {
        const int64_t u = from[e];
        if (dist[static_cast<size_t>(u)] == kInf) {
            continue;
        }
        const double nd = dist[static_cast<size_t>(u)] + w[e];
        if (nd < dist[static_cast<size_t>(to[e])]) {
            return false;   // 仍可松弛 ⇒ 负环
        }
    }
    return true;
}

/// 参照：**枚举全部简单环**判负环（与被测的「松弛轮计数」判据**异路**）
/// @note **完备性**：任何负权闭游走都含**负权简单环** ⇒ 枚举简单环即完备真值。
/// @note **可达性口径**：环的任一顶点可从 `src` 到达即可（环内强连通 ⇒ 等价于
///       环的最小编号顶点可从 `src` 到达）。
/// @note **重边取最小权重**：更轻的平行边使同一条环更可能为负 ⇒ 判定等价。
/// @param w 整数权重（= 真实权重 × 放大倍数 ⇒ 环权求和**精确**，无舍入歧义）
/// @return true = 存在从 `src` 可达的负环
inline bool RefHasNegativeCycle(int64_t n, const std::vector<int64_t>& from,
                                const std::vector<int64_t>& to, const std::vector<int64_t>& w,
                                int64_t src)
{
    if ((src < 0) || (src >= n)) {
        return false;
    }
    // 邻接（重边取最小权重；自环单列）
    std::vector<std::vector<std::pair<int64_t, int64_t> > > adj(static_cast<size_t>(n));
    for (size_t e = 0; e < from.size(); ++e) {
        const int64_t u = from[e];
        const int64_t v = to[e];
        if ((u < 0) || (u >= n) || (v < 0) || (v >= n)) {
            continue;
        }
        bool replaced = false;
        for (size_t i = 0; i < adj[static_cast<size_t>(u)].size(); ++i) {
            if (adj[static_cast<size_t>(u)][i].first == v) {
                if (w[e] < adj[static_cast<size_t>(u)][i].second) {
                    adj[static_cast<size_t>(u)][i].second = w[e];
                }
                replaced = true;
                break;
            }
        }
        if (!replaced) {
            adj[static_cast<size_t>(u)].push_back(std::make_pair(v, w[e]));
        }
    }
    // 可达性（从 src 出发的 BFS）
    std::vector<bool> reach(static_cast<size_t>(n), false);
    {
        std::vector<int64_t> queue;
        queue.push_back(src);
        reach[static_cast<size_t>(src)] = true;
        for (size_t head = 0; head < queue.size(); ++head) {
            const int64_t u = queue[head];
            for (size_t i = 0; i < adj[static_cast<size_t>(u)].size(); ++i) {
                const int64_t v = adj[static_cast<size_t>(u)][i].first;
                if (!reach[static_cast<size_t>(v)]) {
                    reach[static_cast<size_t>(v)] = true;
                    queue.push_back(v);
                }
            }
        }
    }
    // 自环：负权自环即负环（★ 只看**可达**顶点：契约是「源点可达的负环」）
    for (int64_t u = 0; u < n; ++u) {
        if (!reach[static_cast<size_t>(u)]) {
            continue;
        }
        for (size_t i = 0; i < adj[static_cast<size_t>(u)].size(); ++i) {
            if ((adj[static_cast<size_t>(u)][i].first == u) &&
                (adj[static_cast<size_t>(u)][i].second < 0)) {
                return true;
            }
        }
    }
    // 枚举简单环（从环的最小编号顶点出发 ⇒ 每环只枚举一次）
    bool found = false;
    std::vector<bool> onPath(static_cast<size_t>(n), false);
    std::vector<int64_t> path;
    auto dfs = [&](auto&& self, int64_t u, int64_t start, int64_t weight) -> void {
        for (size_t i = 0; i < adj[static_cast<size_t>(u)].size(); ++i) {
            const int64_t v = adj[static_cast<size_t>(u)][i].first;
            const int64_t wv = adj[static_cast<size_t>(u)][i].second;
            if (v == start) {
                if ((weight + wv) < 0) {
                    found = true;
                    return;
                }
                continue;
            }
            if ((v < start) || onPath[static_cast<size_t>(v)]) {
                continue;
            }
            onPath[static_cast<size_t>(v)] = true;
            path.push_back(v);
            self(self, v, start, weight + wv);
            path.pop_back();
            onPath[static_cast<size_t>(v)] = false;
            if (found) {
                return;
            }
        }
    };
    for (int64_t s = 0; (s < n) && !found; ++s) {
        if (!reach[static_cast<size_t>(s)]) {
            continue;
        }
        onPath[static_cast<size_t>(s)] = true;
        path.push_back(s);
        dfs(dfs, s, s, 0);
        path.pop_back();
        onPath[static_cast<size_t>(s)] = false;
    }
    return found;
}

/// 参照：并查集求连通分量（与库内"显式栈 BFS"**异路**）
/// @note 输出的是**代表元**编号（不是库内那种连续编号）⇒ 比较时比较"是否同组"
inline void RefComponentsUnionFind(int64_t n, const std::vector<int64_t>& from,
                                   const std::vector<int64_t>& to, std::vector<int64_t>& comp)
{
    comp.assign(static_cast<size_t>(n), 0);
    for (int64_t v = 0; v < n; ++v) {
        comp[static_cast<size_t>(v)] = v;
    }
    for (size_t e = 0; e < from.size(); ++e) {
        int64_t ra = from[e];
        int64_t rb = to[e];
        while (comp[static_cast<size_t>(ra)] != ra) {
            ra = comp[static_cast<size_t>(ra)];
        }
        while (comp[static_cast<size_t>(rb)] != rb) {
            rb = comp[static_cast<size_t>(rb)];
        }
        if (ra != rb) {
            comp[static_cast<size_t>(rb)] = ra;
        }
    }
    for (int64_t v = 0; v < n; ++v) {
        int64_t root = v;
        while (comp[static_cast<size_t>(root)] != root) {
            root = comp[static_cast<size_t>(root)];
        }
        comp[static_cast<size_t>(v)] = root;
    }
}

/// 参照：拓扑序的**独立合法性检查**（逐边断言 u 出现在 v 之前）
/// @param pos 每个顶点在序中的位置（未出现者填 -1）
inline bool RefTopologicalValid(int64_t n, const std::vector<int64_t>& order,
                                 const std::vector<int64_t>& from, const std::vector<int64_t>& to)
{
    if (static_cast<int64_t>(order.size()) != n) {
        return false;
    }
    std::vector<int64_t> pos(static_cast<size_t>(n), -1);
    for (size_t k = 0; k < order.size(); ++k) {
        const int64_t v = order[k];
        if ((v < 0) || (v >= n) || (pos[static_cast<size_t>(v)] >= 0)) {
            return false;   // 越界或重复
        }
        pos[static_cast<size_t>(v)] = static_cast<int64_t>(k);
    }
    for (size_t e = 0; e < from.size(); ++e) {
        const int64_t pu = pos[static_cast<size_t>(from[e])];
        const int64_t pv = pos[static_cast<size_t>(to[e])];
        if ((pu < 0) || (pv < 0) || (pu >= pv)) {
            return false;
        }
    }
    return true;
}

/// 参照：DFS 反后序拓扑序（与库内"Kahn + 最小编号堆"**异路**）
/// @return false = 图中有环（DFS 遇回边）
inline bool RefTopologicalOrderDfs(int64_t n, const std::vector<int64_t>& from,
                                    const std::vector<int64_t>& to, std::vector<int64_t>& order)
{
    // 邻接表（按目标编号升序 ⇒ 遍历顺序确定）
    std::vector<std::vector<int64_t> > adj(static_cast<size_t>(n));
    for (size_t e = 0; e < from.size(); ++e) {
        adj[static_cast<size_t>(from[e])].push_back(to[e]);
    }
    for (int64_t v = 0; v < n; ++v) {
        std::sort(adj[static_cast<size_t>(v)].begin(), adj[static_cast<size_t>(v)].end());
    }
    std::vector<int64_t> color(static_cast<size_t>(n), 0);   // 0 白 1 灰 2 黑
    std::vector<int64_t> post;
    post.reserve(static_cast<size_t>(n));
    bool cyclic = false;
    // 迭代式 DFS（显式栈，禁深递归）
    struct Frame {
        int64_t node;
        size_t  next;
    };
    std::vector<Frame> stack;
    for (int64_t s = 0; (s < n) && !cyclic; ++s) {
        if (color[static_cast<size_t>(s)] != 0) {
            continue;
        }
        stack.push_back(Frame{s, 0});
        color[static_cast<size_t>(s)] = 1;
        while (!stack.empty()) {
            Frame& f = stack.back();
            const std::vector<int64_t>& row = adj[static_cast<size_t>(f.node)];
            if (f.next < row.size()) {
                const int64_t w = row[f.next];
                ++f.next;
                if (color[static_cast<size_t>(w)] == 1) {
                    cyclic = true;   // 回边 ⇒ 有环
                    break;
                }
                if (color[static_cast<size_t>(w)] == 0) {
                    color[static_cast<size_t>(w)] = 1;
                    stack.push_back(Frame{w, 0});
                }
                continue;
            }
            color[static_cast<size_t>(f.node)] = 2;
            post.push_back(f.node);
            stack.pop_back();
        }
        if (cyclic) {
            break;
        }
    }
    if (cyclic) {
        return false;
    }
    order.assign(post.rbegin(), post.rend());
    return true;
}

/// 参照：**暴力搜索**最小半带宽（枚举全部置换；n <= 7 时可行）
/// @param edges 非零元位置集合（(行, 列) 对）
/// @return 最小半带宽；n > 7 时返回 -1（不可暴力）
inline int64_t RefMinBandwidth(int64_t n, const std::vector<std::pair<int64_t, int64_t> >& edges)
{
    if (n > 7) {
        return -1;
    }
    std::vector<int64_t> perm(static_cast<size_t>(n));
    for (int64_t v = 0; v < n; ++v) {
        perm[static_cast<size_t>(v)] = v;
    }
    int64_t best = -1;
    do {
        int64_t bw = 0;
        for (size_t e = 0; e < edges.size(); ++e) {
            const int64_t d = perm[static_cast<size_t>(edges[e].first)] -
                              perm[static_cast<size_t>(edges[e].second)];
            const int64_t ad = (d < 0) ? (-d) : d;
            if (ad > bw) {
                bw = ad;
            }
        }
        if ((best < 0) || (bw < best)) {
            best = bw;
        }
    } while (std::next_permutation(perm.begin(), perm.end()));
    return best;
}

/// 生成 r×c 网格图的边表（行主序编号 ⇒ 原编号下的带宽为 c）
inline void RefGridEdges(int64_t r, int64_t c, std::vector<int64_t>& from,
                          std::vector<int64_t>& to)
{
    from.clear();
    to.clear();
    const int64_t n = r * c;
    for (int64_t i = 0; i < n; ++i) {
        const int64_t row = i / c;
        const int64_t col = i % c;
        if ((row + 1) < r) {
            from.push_back(i);
            to.push_back(i + c);
        }
        if ((col + 1) < c) {
            from.push_back(i);
            to.push_back(i + 1);
        }
    }
}

/// 参照：**逐源 BFS** 的可达性（与库内"位集 Warshall 代数闭包"**异路**）
/// @param n       顶点数
/// @param from    边起点数组（长度 = 边数）
/// @param to      边终点数组（长度 = 边数）
/// @param directed true = 有向图（只沿 from→to）；false = 无向图（两个方向都算）
/// @param reach   输出：行主序的 n*n 矩阵（reach[u*n+v] 为 0/1）；**自反位恒为 1**
inline void RefReachabilityBfs(int64_t n, const std::vector<int64_t>& from,
                               const std::vector<int64_t>& to, bool directed,
                               std::vector<uint8_t>& reach)
{
    reach.assign(static_cast<size_t>(n * n), static_cast<uint8_t>(0));
    std::vector<std::vector<int64_t> > adj(static_cast<size_t>(n));
    for (size_t e = 0; e < from.size(); ++e) {
        adj[static_cast<size_t>(from[e])].push_back(to[e]);
        if (!directed) {
            adj[static_cast<size_t>(to[e])].push_back(from[e]);
        }
    }
    std::vector<int64_t> queue(static_cast<size_t>(n));
    std::vector<uint8_t> seen(static_cast<size_t>(n));
    for (int64_t s = 0; s < n; ++s) {
        std::fill(seen.begin(), seen.end(), static_cast<uint8_t>(0));
        int64_t head = 0;
        int64_t tail = 0;
        seen[static_cast<size_t>(s)] = static_cast<uint8_t>(1);
        queue[static_cast<size_t>(tail)] = s;
        ++tail;
        while (head < tail) {
            const int64_t u = queue[static_cast<size_t>(head)];
            ++head;
            reach[static_cast<size_t>(s * n + u)] = static_cast<uint8_t>(1);
            for (size_t k = 0; k < adj[static_cast<size_t>(u)].size(); ++k) {
                const int64_t v = adj[static_cast<size_t>(u)][k];
                if (seen[static_cast<size_t>(v)] == static_cast<uint8_t>(0)) {
                    seen[static_cast<size_t>(v)] = static_cast<uint8_t>(1);
                    queue[static_cast<size_t>(tail)] = v;
                    ++tail;
                }
            }
        }
        reach[static_cast<size_t>(s * n + s)] = static_cast<uint8_t>(1);   // 自反
    }
}

/// 参照：连通分量计数（**显式栈 DFS**；与库内 Tarjan 的 low[] 判据异路）
/// @param skipVertex 要删掉的顶点（-1 = 不删；删顶点 = 删掉它的全部关联边）
/// @param skipEdge   要删掉的边序号（-1 = 不删；**只删这一条**，重边各算一条）
inline int64_t RefComponentCount(int64_t n, const std::vector<int64_t>& from,
                                 const std::vector<int64_t>& to, int64_t skipVertex, int64_t skipEdge)
{
    std::vector<std::vector<int64_t> > adj(static_cast<size_t>(n));
    for (size_t e = 0; e < from.size(); ++e) {
        if (static_cast<int64_t>(e) == skipEdge) {
            continue;   // 只删这一条边（重边各算一条 ⇒ 删一条不断开 ⇒ 不是桥）
        }
        const int64_t u = from[e];
        const int64_t v = to[e];
        if ((u == skipVertex) || (v == skipVertex)) {
            continue;   // 删顶点 = 删掉它的全部关联边
        }
        adj[static_cast<size_t>(u)].push_back(v);
        adj[static_cast<size_t>(v)].push_back(u);   // 无向语义
    }
    std::vector<uint8_t> seen(static_cast<size_t>(n), static_cast<uint8_t>(0));
    std::vector<int64_t> stack;
    int64_t count = 0;
    for (int64_t s = 0; s < n; ++s) {
        if ((s == skipVertex) || (seen[static_cast<size_t>(s)] != static_cast<uint8_t>(0))) {
            continue;
        }
        ++count;
        stack.clear();
        stack.push_back(s);
        seen[static_cast<size_t>(s)] = static_cast<uint8_t>(1);
        while (!stack.empty()) {
            const int64_t u = stack.back();
            stack.pop_back();
            for (size_t k = 0; k < adj[static_cast<size_t>(u)].size(); ++k) {
                const int64_t v = adj[static_cast<size_t>(u)][k];
                if (seen[static_cast<size_t>(v)] == static_cast<uint8_t>(0)) {
                    seen[static_cast<size_t>(v)] = static_cast<uint8_t>(1);
                    stack.push_back(v);
                }
            }
        }
    }
    return count;
}

/// 参照：**逐边删边 + 重数连通分量**求桥（与库内 Tarjan 异路）
/// @param bridges 输出：桥边列表（归一为起点 <= 终点；按 (起点, 终点) 升序）
inline void RefBridgesBruteforce(int64_t n, const std::vector<int64_t>& from,
                                 const std::vector<int64_t>& to,
                                 std::vector<std::pair<int64_t, int64_t> >& bridges)
{
    bridges.clear();
    const int64_t base = RefComponentCount(n, from, to, -1, -1);
    for (size_t e = 0; e < from.size(); ++e) {
        const int64_t u = from[e];
        const int64_t v = to[e];
        if (u == v) {
            continue;   // 自环删掉不改变连通性 ⇒ 不是桥
        }
        if (RefComponentCount(n, from, to, -1, static_cast<int64_t>(e)) > base) {
            const int64_t a = (u < v) ? u : v;
            const int64_t b = (u < v) ? v : u;
            bridges.push_back(std::make_pair(a, b));
        }
    }
    std::sort(bridges.begin(), bridges.end());
}

/// 参照：**逐点删点 + 重数连通分量**求割点（与库内 Tarjan 异路）
/// @param cutVertices 输出：割点编号（升序）
inline void RefCutVerticesBruteforce(int64_t n, const std::vector<int64_t>& from,
                                     const std::vector<int64_t>& to, std::vector<int64_t>& cutVertices)
{
    cutVertices.clear();
    const int64_t base = RefComponentCount(n, from, to, -1, -1);
    for (int64_t v = 0; v < n; ++v) {
        // 分量数**增加**才是割点：孤立顶点删掉后分量数**减少** ⇒ 不是割点
        if (RefComponentCount(n, from, to, v, -1) > base) {
            cutVertices.push_back(v);
        }
    }
}

/// 参照侧**自校验**：用已知闭式答案验证参照自身（失败即判据失效）
/// @return true = 参照侧自校验通过
inline bool RefSelfCheck(){
    // ① LCG 的确定性：同种子同序列
    {
        RefRng a(12345);
        RefRng b(12345);
        for (int i = 0; i < 32; ++i) {
            if (a.Next() != b.Next()) {
                return false;
            }
        }
    }
    // ② 稠密累加：1.0 + 2.0 = 3.0（重复项累加）
    {
        std::vector<int64_t> row;
        std::vector<int64_t> col;
        std::vector<double> val;
        row.push_back(0);
        col.push_back(0);
        val.push_back(1.0);
        row.push_back(0);
        col.push_back(0);
        val.push_back(2.0);
        std::vector<double> dense;
        RefAccumulateDense(row, col, val, 1, 1, dense);
        if (dense.size() != 1) {
            return false;
        }
        if (dense[0] != 3.0) {
            return false;
        }
    }
    // ③ Bellman–Ford：2 节点链 0→1，权 2.5 ⇒ d(1) = 2.5
    {
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        std::vector<double> w;
        from.push_back(0);
        to.push_back(1);
        w.push_back(2.5);
        std::vector<double> dist;
        if (!RefBellmanFord(2, from, to, w, 0, dist)) {
            return false;
        }
        if (dist.size() != 2) {
            return false;
        }
        if (dist[1] != 2.5) {
            return false;
        }
        if (!(dist[0] == 0.0)) {
            return false;
        }
    }
    // ④ Bellman–Ford 的负环检出：0→1→0，权 1.0 与 -2.0
    {
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        std::vector<double> w;
        from.push_back(0);
        to.push_back(1);
        w.push_back(1.0);
        from.push_back(1);
        to.push_back(0);
        w.push_back(-2.0);
        std::vector<double> dist;
        if (RefBellmanFord(2, from, to, w, 0, dist)) {
            return false;   // 应当检出负环
        }
    }
    // ⑤ 并查集：0-1、1-2 ⇒ 0 与 2 同组，3 异组
    {
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        from.push_back(0);
        to.push_back(1);
        from.push_back(1);
        to.push_back(2);
        std::vector<int64_t> comp;
        RefComponentsUnionFind(4, from, to, comp);
        if (comp[0] != comp[2]) {
            return false;
        }
        if (comp[0] == comp[3]) {
            return false;
        }
    }
    // ⑥ 暴力带宽：3 节点链 0-1-2 ⇒ 最小带宽 1（路径的带宽下界）
    {
        std::vector<std::pair<int64_t, int64_t> > edges;
        edges.push_back(std::make_pair(0, 1));
        edges.push_back(std::make_pair(1, 2));
        if (RefMinBandwidth(3, edges) != 1) {
            return false;
        }
        // 完全图 K3 ⇒ 带宽必为 2
        std::vector<std::pair<int64_t, int64_t> > full;
        full.push_back(std::make_pair(0, 1));
        full.push_back(std::make_pair(0, 2));
        full.push_back(std::make_pair(1, 2));
        if (RefMinBandwidth(3, full) != 2) {
            return false;
        }
    }
    // ⑦ 拓扑序合法性：链 0→1→2 的序 [0,1,2] 合法，[2,1,0] 不合法
    {
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        from.push_back(0);
        to.push_back(1);
        from.push_back(1);
        to.push_back(2);
        std::vector<int64_t> good;
        good.push_back(0);
        good.push_back(1);
        good.push_back(2);
        std::vector<int64_t> bad;
        bad.push_back(2);
        bad.push_back(1);
        bad.push_back(0);
        if (!RefTopologicalValid(3, good, from, to)) {
            return false;
        }
        if (RefTopologicalValid(3, bad, from, to)) {
            return false;
        }
    }
    // ⑧ 逐源 BFS 可达性：链 0→1→2（有向）⇒ 0 可达 2、2 不可达 0、自反位为 1
    {
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        from.push_back(0);
        to.push_back(1);
        from.push_back(1);
        to.push_back(2);
        std::vector<uint8_t> reach;
        RefReachabilityBfs(3, from, to, true, reach);
        if (reach.size() != 9u) {
            return false;
        }
        if (reach[0] != 1u) {   // (0,0) 自反
            return false;
        }
        if (reach[1] != 1u) {   // (0,1)
            return false;
        }
        if (reach[2] != 1u) {   // (0,2)
            return false;
        }
        if (reach[6] != 0u) {   // (2,0) 不可达
            return false;
        }
        if (reach[8] != 1u) {   // (2,2) 自反
            return false;
        }
        // 无向口径：同一批边 ⇒ 0 与 2 互相可达
        RefReachabilityBfs(3, from, to, false, reach);
        if (reach[6] != 1u) {   // (2,0)
            return false;
        }
    }
    // ⑨ 连通分量计数：3 个点、2 条边（0-1、1-2）⇒ 1 个分量；删掉边 0 后 ⇒ 2 个
    {
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        from.push_back(0);
        to.push_back(1);
        from.push_back(1);
        to.push_back(2);
        if (RefComponentCount(3, from, to, -1, -1) != 1) {
            return false;
        }
        if (RefComponentCount(3, from, to, -1, 0) != 2) {
            return false;
        }
        if (RefComponentCount(3, from, to, 1, -1) != 2) {   // 删中间点 ⇒ 两个孤点
            return false;
        }
    }
    // ⑩ 桥的暴力法：链 0-1-2 ⇒ 两条桥；三角形 ⇒ 没有桥
    {
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        from.push_back(0);
        to.push_back(1);
        from.push_back(1);
        to.push_back(2);
        std::vector<std::pair<int64_t, int64_t> > bridges;
        RefBridgesBruteforce(3, from, to, bridges);
        if (bridges.size() != 2u) {
            return false;
        }
        if ((bridges[0].first != 0) || (bridges[0].second != 1)) {
            return false;
        }
        if ((bridges[1].first != 1) || (bridges[1].second != 2)) {
            return false;
        }
        std::vector<int64_t> triFrom;
        std::vector<int64_t> triTo;
        triFrom.push_back(0);
        triTo.push_back(1);
        triFrom.push_back(1);
        triTo.push_back(2);
        triFrom.push_back(2);
        triTo.push_back(0);
        RefBridgesBruteforce(3, triFrom, triTo, bridges);
        if (!bridges.empty()) {
            return false;
        }
    }
    // ⑪ 割点的暴力法：链 0-1-2 ⇒ 割点 {1}；三角形 ⇒ 无割点；孤立点不是割点
    {
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        from.push_back(0);
        to.push_back(1);
        from.push_back(1);
        to.push_back(2);
        std::vector<int64_t> cuts;
        RefCutVerticesBruteforce(3, from, to, cuts);
        if ((cuts.size() != 1u) || (cuts[0] != 1)) {
            return false;
        }
        std::vector<int64_t> triFrom;
        std::vector<int64_t> triTo;
        triFrom.push_back(0);
        triTo.push_back(1);
        triFrom.push_back(1);
        triTo.push_back(2);
        triFrom.push_back(2);
        triTo.push_back(0);
        RefCutVerticesBruteforce(3, triFrom, triTo, cuts);
        if (!cuts.empty()) {
            return false;
        }
        // 两个孤点：删掉任一个都只是减少一个分量 ⇒ 都不是割点
        std::vector<int64_t> isoFrom;
        std::vector<int64_t> isoTo;
        RefCutVerticesBruteforce(2, isoFrom, isoTo, cuts);
        if (!cuts.empty()) {
            return false;
        }
    }
    // ⑫ 重边的口径：两条平行边 0-1 ⇒ 删掉任意一条仍连通 ⇒ **不是桥**
    {
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        from.push_back(0);
        to.push_back(1);
        from.push_back(0);
        to.push_back(1);
        std::vector<std::pair<int64_t, int64_t> > bridges;
        RefBridgesBruteforce(2, from, to, bridges);
        if (!bridges.empty()) {
            return false;
        }
    }
    return true;
}

} // namespace xmref

#endif /* XMATH_TESTS_UNIT_SPARSE_REFERENCE_SPARSEREF_H */
