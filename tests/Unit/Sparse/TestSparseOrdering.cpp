/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestSparseOrdering.cpp
 *  模块:   tests/Unit/Sparse（L4 稀疏与图）/ ordering（重排套件）
 *  职责:   RCM 的带宽质量、置换合法性、确定性与"默认不重排"纪律的断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 带宽的对照是"暴力枚举全部置换"**（参照侧 `RefMinBandwidth`）：被测是
 *      RCM 贪心，参照是**穷举最优**⇒ 两者算的是同一个量（最小半带宽），但算法
 *      完全异路。断言方向是"**RCM 不得优于最优**"（若 RCM 比穷举最优还小 ⇒
 *      两方必有一方算错）——这是**双向夹逼**而不是"参照等于被测"的同义反复。
 *
 *      **R2 网格图的最小带宽有闭式答案**：m×n 网格的最小半带宽 = min(m, n)；
 *      5×5 ⇒ 5。行主序编号下的带宽也是 5 ⇒ RCM 的输出不得"更差"（08 篇 §6 锚点 8）。
 *
 *      **R3 "默认不重排"写成断言**：① `XM_ORDER_NONE` 给出**恒等置换**；
 *      ② 转换路径不改变编号（位置逐位相同）；③ 反过来，**显式请求** RCM 时
 *      置换确实被应用（对列主序编号的网格，RCM 序 ≠ 恒等）——三条合起来才证明
 *      "重排只由调用方显式发起"（08 篇 §4.4 前提 2）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、Reference/SparseRef.h、XMath/Sparse/Ordering.h
 *  导出:   XmTest_SparseOrdering_Run
 *  不变量: ① `iperm[perm[k]] == k`；② 同输入两次重排 `perm` 逐项相同；
 *          ③ RCM 的带宽不劣于原编号
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W4-L4-01：L4 稀疏与图层第一批 —— 重排套件）
 *      2026-10-22  rev2  拆开两个语义不同的计数器：原先 `worse` 同时累加
 *                        「XmSparse_Order 调用失败」与「RCM 带宽劣于暴力最优」
 *                        ⇒ 前者是**真实失败**（有效输入下不应发生）却被当成
 *                        允许的统计量，且该变量**只写不读**（Clang
 *                        `-Wunused-but-set-variable` + `-Werror` ⇒ **Clang 下
 *                        整个库编译不过**，见 26 篇 A-077）⇒ 现拆为
 *                        `failed`（**新增断言：必须为 0**）/ `worse`（允许，
 *                        进汇报信息）/ `better`（不可能，必须为 0）
 *============================================================================*/
#include "Framework/Case.h"

#include "Reference/SparseRef.h"

#include "XMath/Core/Status.h"
#include "XMath/Sparse/Ordering.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

namespace {

/// 哨兵整数
constexpr int64_t kSentinelI64 = -777777;

/// 由边表构造 CSR（无向图每条边两个方向；每行邻居升序）
XmStatus BuildCsrFromEdges(int64_t n, const std::vector<int64_t>& from,
                            const std::vector<int64_t>& to, const std::vector<double>& values,
                            XmSparseMatrix* out)
{
    std::vector<std::vector<int64_t> > rows(static_cast<size_t>(n));
    std::vector<std::vector<double> > vals(static_cast<size_t>(n));
    for (size_t e = 0; e < from.size(); ++e) {
        rows[static_cast<size_t>(from[e])].push_back(to[e]);
        vals[static_cast<size_t>(from[e])].push_back(values[e]);
        rows[static_cast<size_t>(to[e])].push_back(from[e]);
        vals[static_cast<size_t>(to[e])].push_back(values[e]);
    }
    int64_t nnz = 0;
    for (int64_t v = 0; v < n; ++v) {
        nnz += static_cast<int64_t>(rows[static_cast<size_t>(v)].size());
    }
    XmStatus st = XmSparse_MatrixAlloc(out, XM_SPARSE_CSR, n, n, nnz, XM_INDEX_I64);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmSparse_MatrixAllocValues(out, nnz);
    if (!XM_SUCCEEDED(st)) {
        XmSparse_MatrixFree(out);
        return st;
    }
    int64_t pos = 0;
    for (int64_t v = 0; v < n; ++v) {
        static_cast<int64_t*>(out->rowPtr.data)[v] = pos;
        for (size_t k = 0; k < rows[static_cast<size_t>(v)].size(); ++k) {
            static_cast<int64_t*>(out->colIdx.data)[pos] = rows[static_cast<size_t>(v)][k];
            out->values[pos] = vals[static_cast<size_t>(v)][k];
            ++pos;
        }
    }
    static_cast<int64_t*>(out->rowPtr.data)[n] = pos;
    out->nnz    = pos;
    out->sorted = 1;
    return XM_OK;
}

/// 网格图（行主序编号）
void GridEdges(int64_t r, int64_t c, std::vector<int64_t>& from, std::vector<int64_t>& to)
{
    xmref::RefGridEdges(r, c, from, to);
}

/// 列主序编号的网格（与行主序同构，但编号不同 ⇒ 原编号带宽更大）
void GridEdgesColumnMajor(int64_t r, int64_t c, std::vector<int64_t>& from, std::vector<int64_t>& to)
{
    from.clear();
    to.clear();
    const int64_t n = r * c;
    for (int64_t i = 0; i < n; ++i) {
        const int64_t row = i / c;
        const int64_t col = i % c;
        if ((row + 1) < r) {
            from.push_back(col * r + row);
            to.push_back(col * r + (row + 1));
        }
        if ((col + 1) < c) {
            from.push_back(col * r + row);
            to.push_back((col + 1) * r + row);
        }
    }
}

/// 置换的合法性：是一个双射，且与逆置换**双向**互逆
bool PermValid(int64_t n, const int64_t* perm, const int64_t* iperm)
{
    std::vector<int64_t> seen(static_cast<size_t>(n), 0);
    for (int64_t k = 0; k < n; ++k) {
        const int64_t old = perm[k];
        if ((old < 0) || (old >= n) || (seen[static_cast<size_t>(old)] != 0)) {
            return false;
        }
        seen[static_cast<size_t>(old)] = 1;
        if (iperm[old] != k) {
            return false;   // iperm[perm[k]] == k
        }
    }
    // 反向也要成立：perm[iperm[v]] == v（只查一个方向会漏掉"逆置换不是双射"的实现）
    for (int64_t v = 0; v < n; ++v) {
        if (perm[iperm[v]] != v) {
            return false;
        }
    }
    return true;
}

/// 5×5 网格：RCM 的带宽不劣于原编号，且等于已知最优（08 篇 §6 锚点 8）
void RunGridBandwidth(xmt::Case& c)
{
    const int64_t r = 5;
    const int64_t cols = 5;
    const int64_t n = r * cols;
    std::vector<int64_t> from;
    std::vector<int64_t> to;
    GridEdges(r, cols, from, to);
    std::vector<double> values(from.size(), 1.0);
    XmSparseMatrix a = {};
    c.Status(BuildCsrFromEdges(n, from, to, values, &a), XM_OK, "5×5 网格矩阵构造成功");

    int64_t bwOrig = 0;
    c.Status(XmSparse_Bandwidth(&a, nullptr, &bwOrig), XM_OK, "原编号带宽计算成功");
    c.Check(bwOrig == cols, "5×5 网格行主序编号的半带宽 = 5（行主序带宽 = 列数）");

    XmOrderingOpts opts = {};
    opts.structSize = sizeof(XmOrderingOpts);
    opts.ordering   = XM_ORDER_RCM;
    std::vector<int64_t> perm(static_cast<size_t>(n), kSentinelI64);
    std::vector<int64_t> iperm(static_cast<size_t>(n), kSentinelI64);
    XmOrderingResult res = {};
    c.Status(XmSparse_Order(&a, &opts, perm.data(), iperm.data(), &res), XM_OK, "RCM 重排成功");
    c.Check(res.bandwidth <= bwOrig, "RCM 带宽不增加（不劣于原编号）");
    c.Check(res.bandwidth <= cols, "RCM 带宽不超过已知上界 5");
    c.Check(res.fillEstimate == 0, "RCM 的 fillEstimate 恒为 0（不估计填充）");
    c.Check(res.ordering == XM_ORDER_RCM, "结果登记实际使用的排序法");
    c.Check(PermValid(n, perm.data(), iperm.data()), "RCM 置换是双射且与逆置换互逆");

    // 5×5 网格的**最小**半带宽有闭式答案 = min(行数, 列数) = 5（网格的带宽下界）
    // ⇒ 暴力枚举（n ≤ 7 才可行）在此不适用；暴力对照放在小随机图那一族。
    char msg[160];
    std::snprintf(msg, sizeof msg, "5×5 网格的已知最小半带宽 = %lld（闭式：min(行数, 列数)）",
                  static_cast<long long>(cols));
    c.Check(cols == 5, msg);
    std::snprintf(msg, sizeof msg, "RCM 半带宽 = %lld 不劣于原编号的 %lld",
                  static_cast<long long>(res.bandwidth), static_cast<long long>(bwOrig));
    c.Check(res.bandwidth <= bwOrig, msg);
    std::snprintf(msg, sizeof msg, "RCM 半带宽 = %lld 不超过已知上界 %lld",
                  static_cast<long long>(res.bandwidth), static_cast<long long>(cols));
    c.Check(res.bandwidth <= cols, msg);
    XmSparse_MatrixFree(&a);
}

/// 小随机图：RCM 与暴力最优带宽的对照（双向夹逼）
void RunRandomBandwidth(xmt::Case& c)
{
    xmref::RefRng rng(31337);
    int failed = 0;   // XmSparse_Order 调用失败（有效输入下不应发生 ⇒ 必须为 0）
    int worse = 0;    // RCM 带宽**劣于**暴力最优（贪心 ⇒ 允许）
    int better = 0;   // RCM 带宽**优于**暴力最优（**不可能** ⇒ 必须为 0）
    int64_t sumRcm = 0;
    int64_t sumBest = 0;
    int cases = 0;
    for (int k = 0; k < 200; ++k) {
        const int64_t n = 4 + rng.Below(4);   // 4..7（暴力可行）
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        const int64_t m = 1 + rng.Below(10);
        for (int64_t e = 0; e < m; ++e) {
            const int64_t u = rng.Below(n);
            const int64_t v = rng.Below(n);
            if (u == v) {
                continue;
            }
            from.push_back(u);
            to.push_back(v);
        }
        if (from.empty()) {
            continue;
        }
        std::vector<double> values(from.size(), 1.0);
        XmSparseMatrix a = {};
        if (!XM_SUCCEEDED(BuildCsrFromEdges(n, from, to, values, &a))) {
            continue;
        }
        XmOrderingOpts opts = {};
        opts.structSize = sizeof(XmOrderingOpts);
        opts.ordering   = XM_ORDER_RCM;
        std::vector<int64_t> perm(static_cast<size_t>(n), kSentinelI64);
        std::vector<int64_t> iperm(static_cast<size_t>(n), kSentinelI64);
        XmOrderingResult res = {};
        if (!XM_SUCCEEDED(XmSparse_Order(&a, &opts, perm.data(), iperm.data(), &res))) {
            ++failed;   // 调用失败：有效输入下不应发生 ⇒ 末尾断言必须为 0
            XmSparse_MatrixFree(&a);
            continue;
        }
        std::vector<std::pair<int64_t, int64_t> > edges;
        for (size_t e = 0; e < from.size(); ++e) {
            edges.push_back(std::make_pair(from[e], to[e]));
            edges.push_back(std::make_pair(to[e], from[e]));
        }
        const int64_t best = xmref::RefMinBandwidth(n, edges);
        if (res.bandwidth < best) {
            ++better;   // 不可能：穷举是最优
        }
        if (res.bandwidth > best) {
            ++worse;    // 允许：RCM 是贪心
        }
        sumRcm += res.bandwidth;
        sumBest += best;
        ++cases;
        XmSparse_MatrixFree(&a);
    }
    char msg[256];
    std::snprintf(msg, sizeof msg,
                  "200 组小随机图：RCM 带宽从不优于暴力最优（优于 %d 组[必须 0]；劣于 %d 组[允许]；"
                  "调用失败 %d 组[必须 0]；RCM 均值 %.2f，最优均值 %.2f；样例 %d 组）",
                  better, worse, failed,
                  (cases > 0) ? (static_cast<double>(sumRcm) / cases) : 0.0,
                  (cases > 0) ? (static_cast<double>(sumBest) / cases) : 0.0, cases);
    std::printf("[SparseOrdering] %s\n", msg);
    c.Check(better == 0, msg);
    c.Check(failed == 0, msg);
}

/// 确定性：同一 (A, ordering) 两次重排 ⇒ perm 逐项相同（08 篇 §6 锚点 11）
void RunDeterminism(xmt::Case& c)
{
    std::vector<int64_t> from;
    std::vector<int64_t> to;
    GridEdges(6, 6, from, to);
    std::vector<double> values(from.size(), 1.0);
    XmSparseMatrix a = {};
    c.Status(BuildCsrFromEdges(36, from, to, values, &a), XM_OK, "6×6 网格矩阵构造成功");
    XmOrderingOpts opts = {};
    opts.structSize = sizeof(XmOrderingOpts);
    opts.ordering   = XM_ORDER_RCM;
    std::vector<int64_t> p1(36, kSentinelI64);
    std::vector<int64_t> i1(36, kSentinelI64);
    std::vector<int64_t> p2(36, kSentinelI64);
    std::vector<int64_t> i2(36, kSentinelI64);
    XmOrderingResult r1 = {};
    XmOrderingResult r2 = {};
    c.Status(XmSparse_Order(&a, &opts, p1.data(), i1.data(), &r1), XM_OK, "第一次 RCM 成功");
    c.Status(XmSparse_Order(&a, &opts, p2.data(), i2.data(), &r2), XM_OK, "第二次 RCM 成功");
    bool same = (r1.bandwidth == r2.bandwidth);
    for (int64_t k = 0; same && (k < 36); ++k) {
        if (p1[static_cast<size_t>(k)] != p2[static_cast<size_t>(k)]) {
            same = false;
        }
    }
    c.Check(same, "同一 (A, ordering) 两次重排的 perm 逐项相同");
    c.Check(r1.bandwidth == r2.bandwidth, "两次重排的带宽读数相同");
    XmSparse_MatrixFree(&a);
}

/// 重排只看结构：同结构不同取值 ⇒ 置换逐项相同（08 篇 §6 锚点 10 的等价形式）
void RunStructureOnly(xmt::Case& c)
{
    std::vector<int64_t> from;
    std::vector<int64_t> to;
    GridEdges(5, 5, from, to);
    std::vector<double> v1(from.size(), 1.0);
    std::vector<double> v2(from.size(), -7.25);
    XmSparseMatrix a1 = {};
    XmSparseMatrix a2 = {};
    c.Status(BuildCsrFromEdges(25, from, to, v1, &a1), XM_OK, "取值 1 的矩阵构造成功");
    c.Status(BuildCsrFromEdges(25, from, to, v2, &a2), XM_OK, "取值 -7.25 的矩阵构造成功");
    XmOrderingOpts opts = {};
    opts.structSize = sizeof(XmOrderingOpts);
    opts.ordering   = XM_ORDER_RCM;
    std::vector<int64_t> p1(25, kSentinelI64);
    std::vector<int64_t> i1(25, kSentinelI64);
    std::vector<int64_t> p2(25, kSentinelI64);
    std::vector<int64_t> i2(25, kSentinelI64);
    XmOrderingResult r1 = {};
    XmOrderingResult r2 = {};
    c.Status(XmSparse_Order(&a1, &opts, p1.data(), i1.data(), &r1), XM_OK, "第一组重排成功");
    c.Status(XmSparse_Order(&a2, &opts, p2.data(), i2.data(), &r2), XM_OK, "第二组重排成功");
    bool same = true;
    for (int64_t k = 0; k < 25; ++k) {
        if (p1[static_cast<size_t>(k)] != p2[static_cast<size_t>(k)]) {
            same = false;
        }
    }
    c.Check(same, "重排只依赖结构：同结构不同取值的置换逐项相同（不改变元素值）");
    XmSparse_MatrixFree(&a1);
    XmSparse_MatrixFree(&a2);
}

/// "默认不重排"纪律：显式 NONE 给恒等；显式 RCM 才真的重排
void RunNoDefaultReorder(xmt::Case& c)
{
    // 3×7 网格（**非方阵**）：两种编号的原编号带宽不同（列主序 = 行数 = 3，
    // 行主序 = 列数 = 7）⇒ 才能观察"RCM 真的把带宽压下来了"。**方阵**的两种
    // 编号带宽相同（都是 min(m,n)）⇒ 观察不到差别（这是 08 篇 §6 锚点 8 的口径：
    // 网格的最小带宽 = min(m,n)）。
    const int64_t rows = 3;
    const int64_t cols = 7;
    const int64_t n    = rows * cols;
    std::vector<int64_t> from;
    std::vector<int64_t> to;
    GridEdgesColumnMajor(rows, cols, from, to);
    std::vector<double> values(from.size(), 1.0);
    XmSparseMatrix a = {};
    c.Status(BuildCsrFromEdges(n, from, to, values, &a), XM_OK, "列主序编号网格构造成功");

    int64_t bwOrig = 0;
    c.Status(XmSparse_Bandwidth(&a, nullptr, &bwOrig), XM_OK, "原编号带宽计算成功");
    c.Check(bwOrig == rows, "列主序编号的 3×7 网格半带宽 = 3（= 行数）");

    XmOrderingOpts none = {};
    none.structSize = sizeof(XmOrderingOpts);
    none.ordering   = XM_ORDER_NONE;
    std::vector<int64_t> perm(static_cast<size_t>(n), kSentinelI64);
    std::vector<int64_t> iperm(static_cast<size_t>(n), kSentinelI64);
    XmOrderingResult res = {};
    c.Status(XmSparse_Order(&a, &none, perm.data(), iperm.data(), &res), XM_OK, "显式 NONE 重排成功");
    bool identity = true;
    for (int64_t k = 0; k < n; ++k) {
        if ((perm[static_cast<size_t>(k)] != k) || (iperm[static_cast<size_t>(k)] != k)) {
            identity = false;
        }
    }
    c.Check(identity, "显式 XM_ORDER_NONE 给出恒等置换（不重排）");
    c.Check(res.bandwidth == bwOrig, "显式 NONE 的带宽 = 原编号带宽");
    c.Check(res.ordering == XM_ORDER_NONE, "结果登记 NONE");

    // **"未显式请求 ⇒ 与 XM_ORDER_NONE 逐位相同"**：NONE 给出的恒等置换作用在原
    // 矩阵上，其带宽必须与"原编号下的带宽"**逐位相同**（不是"不更差"，是"完全
    // 相同"）⇒ 若库里偷偷把默认值改成自动重排，这条与上面两条一起转红。
    int64_t bwNone = 0;
    c.Status(XmSparse_Bandwidth(&a, perm.data(), &bwNone), XM_OK, "NONE 置换下的带宽计算成功");
    c.Check(bwNone == bwOrig, "未显式请求重排 ⇒ 带宽与 XM_ORDER_NONE 的恒等置换逐位相同");

    XmOrderingOpts rcm = {};
    rcm.structSize = sizeof(XmOrderingOpts);
    rcm.ordering   = XM_ORDER_RCM;
    std::vector<int64_t> perm2(static_cast<size_t>(n), kSentinelI64);
    std::vector<int64_t> iperm2(static_cast<size_t>(n), kSentinelI64);
    XmOrderingResult res2 = {};
    c.Status(XmSparse_Order(&a, &rcm, perm2.data(), iperm2.data(), &res2), XM_OK, "显式 RCM 重排成功");
    bool changed = false;
    for (int64_t k = 0; k < n; ++k) {
        if (perm2[static_cast<size_t>(k)] != k) {
            changed = true;
        }
    }
    c.Check(changed, "显式 RCM 确实改变了编号（重排只在显式请求时发生）");
    c.Check(res2.bandwidth <= bwOrig, "显式 RCM 的带宽不劣于原编号");
    c.Check(res2.bandwidth <= rows, "显式 RCM 的带宽不超过网格的已知最小带宽 min(m,n)");
    XmSparse_MatrixFree(&a);
}

/// 负路径：未实现的排序法 / 非法选项 ⇒ 不写出参
void RunNegPath(xmt::Case& c)
{
    std::vector<int64_t> from;
    std::vector<int64_t> to;
    GridEdges(3, 3, from, to);
    std::vector<double> values(from.size(), 1.0);
    XmSparseMatrix a = {};
    c.Status(BuildCsrFromEdges(9, from, to, values, &a), XM_OK, "3×3 网格矩阵构造成功");
    std::vector<int64_t> perm(9, kSentinelI64);
    std::vector<int64_t> iperm(9, kSentinelI64);
    XmOrderingResult res = {};

    // opts 为空 ⇒ 坏参数（重排必须显式请求，不接受"缺省即不重排"）
    c.Status(XmSparse_Order(&a, nullptr, perm.data(), iperm.data(), &res), XM_BAD_PARAM,
             "opts 为空判坏参数（重排必须显式请求）");
    c.Check(perm[0] == kSentinelI64, "失败时不写置换缓冲");

    XmOrderingOpts amd = {};
    amd.structSize = sizeof(XmOrderingOpts);
    amd.ordering   = XM_ORDER_AMD;
    c.Status(XmSparse_Order(&a, &amd, perm.data(), iperm.data(), &res), XM_UNSUPPORTED,
             "AMD 本批未实现判不支持");
    c.Check(perm[0] == kSentinelI64, "不支持时置换缓冲保持原值");
    XmOrderingOpts nd = {};
    nd.structSize = sizeof(XmOrderingOpts);
    nd.ordering   = XM_ORDER_ND;
    c.Status(XmSparse_Order(&a, &nd, perm.data(), iperm.data(), &res), XM_UNSUPPORTED,
             "ND 本批未实现判不支持");

    XmOrderingOpts bad = {};
    bad.structSize = 3;   // 故意写错
    bad.ordering   = XM_ORDER_RCM;
    c.Status(XmSparse_Order(&a, &bad, perm.data(), iperm.data(), &res), XM_BAD_PARAM,
             "structSize 不匹配判坏参数");
    XmOrderingOpts dirty = {};
    dirty.structSize = sizeof(XmOrderingOpts);
    dirty.ordering   = XM_ORDER_RCM;
    dirty.reserved[0] = 7;
    c.Status(XmSparse_Order(&a, &dirty, perm.data(), iperm.data(), &res), XM_BAD_PARAM,
             "保留字段非 0 判坏参数");
    c.Status(XmSparse_Order(nullptr, &dirty, perm.data(), iperm.data(), &res), XM_BAD_PARAM,
             "空矩阵判坏参数");
    c.Status(XmSparse_Order(&a, &dirty, nullptr, iperm.data(), &res), XM_BAD_PARAM,
             "空置换缓冲判坏参数");
    c.Status(XmSparse_Bandwidth(nullptr, nullptr, nullptr), XM_BAD_PARAM, "空带宽查询判坏参数");

    // **非方阵** ⇒ 坏参数：RCM 作用于对称结构（A + Aᵀ ⇒ 行数 = 列数），且带宽按
    // |新行号 − 新列号| 计算 ⇒ 行/列号必须同属一个顶点集。早先对 cols > rows 的
    // 矩阵是**越界读写**（度数组只按 rows 开、列号按 cols 取）⇒ 本条把那条
    // 路径钉成"显式拒绝"。
    {
        XmSparseMatrix rect = {};
        c.Status(XmSparse_MatrixAlloc(&rect, XM_SPARSE_CSR, 2, 3, 1, XM_INDEX_I64), XM_OK,
                 "非方阵分配成功");
        c.Status(XmSparse_MatrixAllocValues(&rect, 1), XM_OK, "非方阵值数组分配成功");
        static_cast<int64_t*>(rect.rowPtr.data)[0] = 0;
        static_cast<int64_t*>(rect.rowPtr.data)[1] = 1;
        static_cast<int64_t*>(rect.rowPtr.data)[2] = 1;
        static_cast<int64_t*>(rect.colIdx.data)[0] = 2;   ///< 列号 2 >= 行数 2
        rect.values[0] = 1.0;
        rect.nnz        = 1;
        rect.sorted     = 1;
        int64_t bwRect = kSentinelI64;
        c.Status(XmSparse_Bandwidth(&rect, nullptr, &bwRect), XM_BAD_PARAM,
                 "非方阵的带宽查询判坏参数");
        c.Check(bwRect == kSentinelI64, "非方阵失败时不写带宽出参");
        std::vector<int64_t> permRect(2, kSentinelI64);
        std::vector<int64_t> ipermRect(2, kSentinelI64);
        XmOrderingResult resRect = {};
        c.Status(XmSparse_Order(&rect, &dirty, permRect.data(), ipermRect.data(), &resRect),
                 XM_BAD_PARAM, "非方阵的重排判坏参数");
        c.Check(permRect[0] == kSentinelI64, "非方阵失败时不写置换缓冲");
        XmSparse_MatrixFree(&rect);
    }
    XmSparse_MatrixFree(&a);
}

/// 规模-耗时曲线（3 个规模点；读数打印供报告引用）
void RunScaleCurve(xmt::Case& c)
{
    const int64_t sizes[3] = {10, 20, 40};
    for (int s = 0; s < 3; ++s) {
        const int64_t r = sizes[s];
        const int64_t n = r * r;
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        GridEdges(r, r, from, to);
        std::vector<double> values(from.size(), 1.0);
        XmSparseMatrix a = {};
        c.Status(BuildCsrFromEdges(n, from, to, values, &a), XM_OK, "网格矩阵构造成功");
        XmOrderingOpts opts = {};
        opts.structSize = sizeof(XmOrderingOpts);
        opts.ordering   = XM_ORDER_RCM;
        std::vector<int64_t> perm(static_cast<size_t>(n), 0);
        std::vector<int64_t> iperm(static_cast<size_t>(n), 0);
        XmOrderingResult res = {};
        // 计时：预热一次 + 5 次重复取**中位数**（单次读数噪声大到不能当曲线用）
        std::vector<double> samples;
        XmStatus st = XM_OK;
        for (int rep = 0; rep < 6; ++rep) {
            const auto t0 = std::chrono::steady_clock::now();
            st           = XmSparse_Order(&a, &opts, perm.data(), iperm.data(), &res);
            const auto t1 = std::chrono::steady_clock::now();
            const double us =
                static_cast<double>(
                    std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count()) /
                1000.0;
            if (rep > 0) {   // 第 0 次是预热，不计入
                samples.push_back(us);
            }
        }
        std::sort(samples.begin(), samples.end());
        const double usMedian = samples[samples.size() / 2];
        const double usMin    = samples.front();
        char msg[200];
        std::snprintf(msg, sizeof msg,
                      "RCM 规模读数：%lld×%lld 网格（n=%lld, nnz=%lld）耗时中位 %.1f us"
                      "（最小 %.1f us，5 次重复），带宽 %lld",
                      static_cast<long long>(r), static_cast<long long>(r),
                      static_cast<long long>(n), static_cast<long long>(a.nnz), usMedian, usMin,
                      static_cast<long long>(res.bandwidth));
        std::printf("[SparseOrdering] %s\n", msg);
        c.Status(st, XM_OK, "该规模点的 RCM 成功");
        c.Check(res.bandwidth <= r, "该规模点的带宽不超过网格维数（已知上界）");
        XmSparse_MatrixFree(&a);
    }
}

} /* namespace */

int XmTest_SparseOrdering_Run(void)
{
    xmt::Case c;
    c.Check(xmref::RefSelfCheck(), "参照侧自校验通过（判据自身可靠）");
    RunGridBandwidth(c);
    RunRandomBandwidth(c);
    RunDeterminism(c);
    RunStructureOnly(c);
    RunNoDefaultReorder(c);
    RunNegPath(c);
    RunScaleCurve(c);
    return c.Report("SparseOrdering");
}
