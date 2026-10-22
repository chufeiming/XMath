/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestStatsDescriptive.cpp
 *  模块:   tests/Unit/Stats（L8 随机数与统计） / 描述统计套件
 *  职责:   均值 / 方差 / 分位数 / 协方差等描述统计量的断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **判据分两类，强度不同**：
 *      ① **解析可算**的样本（{2,4,4,4,5,5,7,9}、{1,2,3,4}、等差数列）⇒ 期望值
 *         是**有理数的精确值** ⇒ 容差取 1e-14 相对（覆盖 1e-16 级的舍入传播，
 *         但**不**掩盖"算错一位有效数字"这类缺陷）；
 *      ② **随机样本**（本层的正态采样器）⇒ 期望值只能给**统计容差**（标准误的
 *         4 倍）⇒ 容差是**算出来的**，不是拍的常数（21 篇 §3.1）。
 *
 *      **每个公共 API 都有负路径**（21 篇 §3.2）：空指针 / structSize 不匹配 /
 *      count 非法 / NaN 入参 / ±Inf 入参 / 定义域外 ⇒ 断言错误码**且**出参**未被
 *      写入**（哨兵填充 ⇒ 逐位比对）。
 *
 *      **确定性是本层的核心契约之一**（03 篇 §6）：同一输入两次调用**逐位相同**
 *      ⇒ 用 `Ulp` 断言（距离恰为 0），不用 `Near`（`Near` 允许有容差 ⇒ 抓不住
 *      "两次结果差了一个末位"这类缺陷）。
 *
 *      **分位数的排列不变性是逐位的**：位型全序比较器 ⇒ 同一组数据的不同排列
 *      给出**逐位相同**的分位数 ⇒ 用 `Ulp` 断言。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、XMath/Core/Precision.h、XMath/Core/Status.h、
 *          XMath/Stats/Descriptive.h、XMath/Stats/Distribution.h
 *  导出:   XmTest_StatsDescriptive_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-23  rev2  填充真实断言（W13-L8c：L8 描述统计套件）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Stats/Descriptive.h"
#include "XMath/Stats/Distribution.h"

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace {

/// 套件用的熵（本层的正态采样器用；**只用于随机样本**那条判据）
const uint64_t kEntropy[2] = {UINT64_C(0x2468ACE013579BDF), UINT64_C(0x4B5A69780F1E2D3C)};

/// 建一个已播种的分布层发生器
bool MakeGen(XmStatsGenerator* g)
{
    g->structSize = static_cast<uint32_t>(sizeof(XmStatsGenerator));
    for (int i = 0; i < 3; ++i) {
        g->reserved[i] = 0U;
    }
    g->bitgen.structSize = static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
    g->bitgen.kind = 0U;
    for (int i = 0; i < 7; ++i) {
        g->bitgen.reserved[i] = 0U;
    }
    for (int i = 0; i < 8; ++i) {
        g->bitgen.state[i] = 0ULL;
    }
    for (int i = 0; i < 4; ++i) {
        g->bitgen.aux[i] = 0ULL;
    }
    return XmStats_GeneratorCreate(g, XM_BITGEN_PCG64DXSM, kEntropy, 2U) == XM_OK;
}

/// 由一组样本构造样本视图（只读视图；不拥有数据）
/// @param[in] v 样本值
/// @return 填好的样本视图
XmStatsSampleView MakeView(const std::vector<double>& v)
{
    XmStatsSampleView view = {};
    view.structSize = static_cast<uint32_t>(sizeof(XmStatsSampleView));
    view.count = static_cast<int64_t>(v.size());
    view.values = v.data();
    return view;
}

/// 哨兵值（用于"失败路径不写出参"的逐位比对）
const double kSentinel = -1.2345678901234567e-301;

/// 断言"失败路径没有写任何出参"
/// @param[in,out] c    用例台账
/// @param[in]     tag  用例标签
/// @param[in]     out  汇总出参（失败后应逐位未变）
/// @param[in]     err  误差界出参（失败后应逐位未变）
void CheckUntouched(xmt::Case& c, const char* tag, const XmStatsSummary& out, const XmErrBound& err)
{
    c.Check(out.count == static_cast<int64_t>(0x5A5A5A5A), tag);
    c.Ulp(tag, out.mean, kSentinel, 0.0);
    c.Ulp(tag, out.variance, kSentinel, 0.0);
    c.Ulp(tag, out.stddev, kSentinel, 0.0);
    c.Ulp(tag, out.skewness, kSentinel, 0.0);
    c.Ulp(tag, out.kurtosis, kSentinel, 0.0);
    c.Ulp(tag, out.min, kSentinel, 0.0);
    c.Ulp(tag, out.max, kSentinel, 0.0);
    c.Ulp(tag, err.abs, kSentinel, 0.0);
    c.Ulp(tag, err.rel, kSentinel, 0.0);
}

/// 填一份哨兵汇总（供负路径复用）
XmStatsSummary MakeSentinelSummary()
{
    XmStatsSummary s = {};
    s.structSize = static_cast<uint32_t>(sizeof(XmStatsSummary));
    s.count = static_cast<int64_t>(0x5A5A5A5A);
    s.mean = kSentinel;
    s.variance = kSentinel;
    s.stddev = kSentinel;
    s.skewness = kSentinel;
    s.kurtosis = kSentinel;
    s.min = kSentinel;
    s.max = kSentinel;
    for (int i = 0; i < 8; ++i) {
        s.reserved[i] = 0U;
    }
    return s;
}

/// 填一份哨兵误差界
XmErrBound MakeSentinelBound()
{
    XmErrBound e = {};
    e.abs = kSentinel;
    e.rel = kSentinel;
    return e;
}

/// ── 判据一：解析可算的样本 {2,4,4,4,5,5,7,9} ─────────────────────────────────
/// 均值 5；离差平方和 32 ⇒ 无偏方差 32/7；标准差 sqrt(32/7)；m2 = 4、m3 = 5.25、
/// m4 = 44.5 ⇒ G1 = 0.65625·√56/6、G2 = (7/30)·(9·44.5/16 − 21) = 0.940625。
void RunAnalyticSample(xmt::Case& c)
{
    const std::vector<double> v = {2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0};
    const XmStatsSampleView view = MakeView(v);
    XmStatsSummary s = MakeSentinelSummary();
    XmErrBound err = MakeSentinelBound();

    c.Status(XmStats_Describe(&view, &s, &err), XM_OK, "Describe：解析样本应成功");
    c.Check(s.count == 8, "Describe：count 应回填样本数");
    c.Near("Describe：均值（解析值 5）", s.mean, 5.0, 1.0e-14,
           "解析值：Σx/n = 40/8 = 5（精确有理数；容差覆盖舍入传播）");
    c.Rel("Describe：无偏方差（解析值 32/7）", s.variance, 32.0 / 7.0, 1.0e-14,
          "解析值：Σ(x−x̄)²/(n−1) = 32/7（精确有理数）");
    c.Rel("Describe：标准差（解析值 sqrt(32/7)）", s.stddev, std::sqrt(32.0 / 7.0), 1.0e-14,
          "解析值：sqrt(32/7)（与方差的相对容差同源）");
    c.Ulp("Describe：最小值（样本值，精确）", s.min, 2.0, 0.0);
    c.Ulp("Describe：最大值（样本值，精确）", s.max, 9.0, 0.0);
    c.Rel("Describe：样本偏度 G1（解析值）", s.skewness, 0.65625 * std::sqrt(56.0) / 6.0, 1.0e-14,
          "解析值：g1 = m3/m2^{3/2} = 5.25/8，G1 = g1·√(n(n−1))/(n−2)");
    c.Rel("Describe：超额峰度 G2（解析值）", s.kurtosis, 0.940625, 1.0e-14,
          "解析值：G2 = (n−1)/((n−2)(n−3))·[(n+1)·m4/m2² − 3(n−1)]，m4 = 44.5、m2 = 4");
    c.Check(err.abs >= 0.0, "Describe：err.abs 恒非负");
    c.Check(err.rel >= 0.0, "Describe：err.rel 恒非负");
    c.Check(err.abs > 0.0, "Describe：err.abs 不得为 0（用 0 冒充精确是禁止的，03 篇 §3.1）");
}

/// ── 判据二：对称样本 {1,2,3,4} 的偏度恒为 0 ─────────────────────────────────
void RunSymmetricSample(xmt::Case& c)
{
    const std::vector<double> v = {1.0, 2.0, 3.0, 4.0};
    const XmStatsSampleView view = MakeView(v);
    XmStatsSummary s = MakeSentinelSummary();
    XmErrBound err = MakeSentinelBound();

    c.Status(XmStats_Describe(&view, &s, &err), XM_OK, "Describe：对称样本应成功");
    c.Near("Describe：对称样本的均值（解析值 2.5）", s.mean, 2.5, 1.0e-15,
           "解析值：10/4 = 2.5（精确有理数）");
    c.Rel("Describe：对称样本的无偏方差（解析值 5/3）", s.variance, 5.0 / 3.0, 1.0e-15,
          "解析值：Σ(x−x̄)²/(n−1) = 5/3（精确有理数）");
    c.Ulp("Describe：对称样本的偏度恒为 0（离差立方和精确抵消）", s.skewness, 0.0, 0.0);
    c.Rel("Describe：对称样本的超额峰度（解析值 −1.2）", s.kurtosis, -1.2, 1.0e-13,
          "解析值：m4 = 2.5625、m2 = 1.25 ⇒ G2 = 1.5·(5·1.64 − 9) = −1.2（1.64 不可精确表示 ⇒ 相对 1e-13）");
}

/// ── 判据三：确定性与排列不变性 ──────────────────────────────────────────────
void RunDeterminism(xmt::Case& c)
{
    const std::vector<double> v = {2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0};
    const XmStatsSampleView view = MakeView(v);
    XmStatsSummary a = MakeSentinelSummary();
    XmStatsSummary b = MakeSentinelSummary();
    XmErrBound ea = MakeSentinelBound();
    XmErrBound eb = MakeSentinelBound();

    c.Status(XmStats_Describe(&view, &a, &ea), XM_OK, "Describe（第一次）应成功");
    c.Status(XmStats_Describe(&view, &b, &eb), XM_OK, "Describe（第二次）应成功");
    c.Ulp("Describe：同一输入两次调用 ⇒ 均值逐位相同", a.mean, b.mean, 0.0);
    c.Ulp("Describe：同一输入两次调用 ⇒ 方差逐位相同", a.variance, b.variance, 0.0);
    c.Ulp("Describe：同一输入两次调用 ⇒ 偏度逐位相同", a.skewness, b.skewness, 0.0);
    c.Ulp("Describe：同一输入两次调用 ⇒ 峰度逐位相同", a.kurtosis, b.kurtosis, 0.0);
    c.Ulp("Describe：同一输入两次调用 ⇒ 误差界逐位相同", ea.abs, eb.abs, 0.0);

    /* 排列不变性：补偿求和的顺序 = 输入顺序 ⇒ 结果只保证"相对差 <= 1e-15"，
       不保证逐位相同（12 篇 §6 锚点 17 的口径）。 */
    const std::vector<double> perm = {9.0, 2.0, 5.0, 4.0, 7.0, 4.0, 5.0, 4.0};
    const XmStatsSampleView pview = MakeView(perm);
    XmStatsSummary p = MakeSentinelSummary();
    XmErrBound pe = MakeSentinelBound();
    c.Status(XmStats_Describe(&pview, &p, &pe), XM_OK, "Describe（乱序样本）应成功");
    c.Rel("Describe：乱序输入的均值与原序一致", p.mean, a.mean, 1.0e-15,
          "补偿求和的顺序 = 输入顺序 ⇒ 只保证相对 1e-15（12 篇 §6 锚点 17）");
    c.Rel("Describe：乱序输入的方差与原序一致", p.variance, a.variance, 1.0e-15,
          "同上：补偿求和把求和误差压到 O(u²) ⇒ 相对差 <= 1e-15");
}

/// ── 判据四：误差界只含数值误差（不含抽样误差） ─────────────────────────────
void RunErrorBoundIsNumerical(xmt::Case& c)
{
    const std::vector<double> v = {2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0};
    const XmStatsSampleView view = MakeView(v);
    XmStatsSummary s = MakeSentinelSummary();
    XmErrBound err = MakeSentinelBound();

    c.Status(XmStats_Describe(&view, &s, &err), XM_OK, "Describe（误差界判据）应成功");
    c.Check(err.abs < (1.0e-6 * s.stddev),
            "Describe：err.abs 应远小于样本标准误（界没有被伪装成统计精度，12 篇 §6 锚点 18）");
    c.Check(err.abs < (1.0e-6 * s.stddev),
            "Describe：err.abs 相对标准差的数量级判据（锚点 18 的第二条）");
    c.Ulp("Describe：汇总的相对分量为 0（绝对上界已取各分量最大值）", err.rel, 0.0, 0.0);
}

/// ── 判据五：随机样本的矩对照（统计容差） ───────────────────────────────────
void RunRandomSampleMoments(xmt::Case& c)
{
    XmStatsGenerator g{};
    if (!MakeGen(&g)) {
        c.Check(false, "随机样本判据：发生器应可创建");
        return;
    }
    const int64_t n = 200000;
    std::vector<double> v;
    v.reserve(static_cast<size_t>(n));
    for (int64_t i = 0; i < n; ++i) {
        double s = 0.0;
        if (XmStats_StandardNormal(&g, &s) != XM_OK) {
            c.Check(false, "随机样本判据：采样应成功");
            return;
        }
        v.push_back(s);
    }
    const XmStatsSampleView view = MakeView(v);
    XmStatsSummary s = MakeSentinelSummary();
    XmErrBound err = MakeSentinelBound();
    c.Status(XmStats_Describe(&view, &s, &err), XM_OK, "Describe：随机样本应成功");

    const double dn = static_cast<double>(n);
    const double meanTol = 4.0 / std::sqrt(dn);       ///< 均值的 4 倍标准误
    const double varTol = 4.0 * std::sqrt(2.0 / dn);   ///< 方差的 4 倍标准误
    const double skewTol = 4.0 * std::sqrt(6.0 / dn);  ///< 偏度的 4 倍标准误
    const double kurtTol = 4.0 * std::sqrt(24.0 / dn); ///< 超额峰度的 4 倍标准误
    c.Near("随机样本：均值 ≈ 0（4 倍标准误）", s.mean, 0.0, meanTol,
           "标准正态的均值标准误 = σ/√n = 1/√n（21 篇 §3.1：容差是算出来的）");
    c.Near("随机样本：无偏方差 ≈ 1（4 倍标准误）", s.variance, 1.0, varTol,
           "正态总体方差的标准误 = σ²·√(2/n)");
    c.Near("随机样本：偏度 ≈ 0（4 倍标准误）", s.skewness, 0.0, skewTol,
           "正态总体偏度为 0；样本偏度的标准误 ≈ √(6/n)");
    c.Near("随机样本：超额峰度 ≈ 0（4 倍标准误）", s.kurtosis, 0.0, kurtTol,
           "正态总体超额峰度为 0；样本超额峰度的标准误 ≈ √(24/n)");
    c.Check(err.abs < (1.0e-6 * s.stddev),
            "随机样本：err.abs 仍只含数值误差（远小于标准误）");
}

/// ── 判据六：分位数（类型 7） ───────────────────────────────────────────────
void RunQuantile(xmt::Case& c)
{
    const std::vector<double> sorted = {1.0, 2.0, 3.0, 4.0, 5.0};
    const XmStatsSampleView view = MakeView(sorted);
    double q = 0.0;
    XmErrBound err = MakeSentinelBound();

    c.Status(XmStats_Quantile(&view, 0.0, &q, &err), XM_OK, "Quantile：q=0 应成功");
    c.Ulp("Quantile：q=0 ⇒ 最小值（类型 7 的端点）", q, 1.0, 0.0);
    c.Status(XmStats_Quantile(&view, 1.0, &q, &err), XM_OK, "Quantile：q=1 应成功");
    c.Ulp("Quantile：q=1 ⇒ 最大值（类型 7 的端点）", q, 5.0, 0.0);
    c.Status(XmStats_Quantile(&view, 0.25, &q, &err), XM_OK, "Quantile：q=0.25 应成功");
    c.Ulp("Quantile：q=0.25 ⇒ 落在结点上（h = 1，frac = 0）", q, 2.0, 0.0);
    c.Status(XmStats_Quantile(&view, 0.3, &q, &err), XM_OK, "Quantile：q=0.3 应成功");
    c.Near("Quantile：q=0.3 ⇒ 线性插值 2.2", q, 2.2, 1.0e-15,
           "类型 7：h = 4×0.3 = 1.2 ⇒ x[1] + 0.2·(x[2]−x[1]) = 2 + 0.2 = 2.2");
    c.Status(XmStats_Quantile(&view, 0.5, &q, &err), XM_OK, "Quantile：q=0.5 应成功");
    c.Ulp("Quantile：q=0.5 ⇒ 中位数 3（h = 2，frac = 0）", q, 3.0, 0.0);
    c.Check(err.abs >= 0.0, "Quantile：err.abs 恒非负");
    c.Check(err.rel >= 0.0, "Quantile：err.rel 恒非负");

    /* 不修改调用方的数组（12 篇 §6 锚点 19） */
    std::vector<double> mutableCopy = sorted;
    const XmStatsSampleView mview = MakeView(mutableCopy);
    c.Status(XmStats_Quantile(&mview, 0.37, &q, &err), XM_OK, "Quantile：不得修改调用方数组");
    bool unchanged = true;
    for (size_t i = 0; i < mutableCopy.size(); ++i) {
        if (xmt::UlpDistance(mutableCopy[i], sorted[i]) != 0) {
            unchanged = false;
        }
    }
    c.Check(unchanged, "Quantile：调用前后的数组逐位相等（12 篇 §6 锚点 19）");

    /* 排列不变性：位型全序 ⇒ 逐位相同 */
    const std::vector<double> shuffled = {5.0, 1.0, 4.0, 2.0, 3.0};
    const XmStatsSampleView sview = MakeView(shuffled);
    double q1 = 0.0;
    double q2 = 0.0;
    XmErrBound e1 = MakeSentinelBound();
    XmErrBound e2 = MakeSentinelBound();
    c.Status(XmStats_Quantile(&view, 0.3, &q1, &e1), XM_OK, "Quantile（原序）应成功");
    c.Status(XmStats_Quantile(&sview, 0.3, &q2, &e2), XM_OK, "Quantile（乱序）应成功");
    c.Ulp("Quantile：排列不变 ⇒ 分位数逐位相同", q1, q2, 0.0);
}

/// ── 判据七：协方差 ──────────────────────────────────────────────────────────
void RunCovariance(xmt::Case& c)
{
    const std::vector<double> x = {1.0, 2.0, 3.0, 4.0, 5.0};
    const std::vector<double> y = {2.0, 4.0, 6.0, 8.0, 10.0};  ///< y = 2x ⇒ cov = 4·var(x)
    const XmStatsSampleView xv = MakeView(x);
    const XmStatsSampleView yv = MakeView(y);
    double cov = 0.0;
    XmErrBound err = MakeSentinelBound();

    c.Status(XmStats_Covariance(&xv, &yv, &cov, &err), XM_OK, "Covariance：应成功");
    c.Rel("Covariance：y = 2x ⇒ 协方差 = 2·var(x) = 5", cov, 5.0, 1.0e-14,
          "解析值：cov(x, a·x) = a·var(x)；var(x) = Σ(x−x̄)²/(n−1) = 10/4 = 2.5 ⇒ 2×2.5 = 5");
    c.Check(err.abs >= 0.0, "Covariance：err.abs 恒非负");
    c.Check(err.rel >= 0.0, "Covariance：err.rel 恒非负");

    /* 常数样本的协方差恒为 0 */
    const std::vector<double> flat = {7.0, 7.0, 7.0, 7.0, 7.0};
    const XmStatsSampleView fv = MakeView(flat);
    double covFlat = 0.0;
    XmErrBound ef = MakeSentinelBound();
    c.Status(XmStats_Covariance(&xv, &fv, &covFlat, &ef), XM_OK, "Covariance：常数样本应成功");
    c.Ulp("Covariance：常数样本的协方差恒为 0（离差恒为 0）", covFlat, 0.0, 0.0);

    /* 确定性：两次调用逐位相同 */
    double cov2 = 0.0;
    XmErrBound e2 = MakeSentinelBound();
    c.Status(XmStats_Covariance(&xv, &yv, &cov2, &e2), XM_OK, "Covariance（第二次）应成功");
    c.Ulp("Covariance：同一输入两次调用 ⇒ 逐位相同", cov, cov2, 0.0);

    /* 交换律：cov(x,y) = cov(y,x) */
    double covSwapped = 0.0;
    XmErrBound e3 = MakeSentinelBound();
    c.Status(XmStats_Covariance(&yv, &xv, &covSwapped, &e3), XM_OK, "Covariance（交换）应成功");
    c.Ulp("Covariance：cov(x,y) 与 cov(y,x) 逐位相同", cov, covSwapped, 0.0);
}

/// ── 判据八：负路径 ──────────────────────────────────────────────────────────
void RunNegativePaths(xmt::Case& c)
{
    const std::vector<double> v = {2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0};
    const XmStatsSampleView view = MakeView(v);
    XmStatsSummary s = MakeSentinelSummary();
    XmErrBound err = MakeSentinelBound();
    double q = kSentinel;

    /* 空指针 */
    c.Status(XmStats_Describe(nullptr, &s, &err), XM_BAD_PARAM, "Describe：空 sample ⇒ 坏参数");
    c.Status(XmStats_Describe(&view, nullptr, &err), XM_BAD_PARAM, "Describe：空 out ⇒ 坏参数");
    c.Status(XmStats_Describe(&view, &s, nullptr), XM_BAD_PARAM, "Describe：空 err ⇒ 坏参数");
    CheckUntouched(c, "Describe：空指针失败后出参未被写入", s, err);

    /* structSize 不匹配 */
    XmStatsSampleView bad = view;
    bad.structSize = static_cast<uint32_t>(sizeof(XmStatsSampleView)) + 1U;
    c.Status(XmStats_Describe(&bad, &s, &err), XM_BAD_PARAM, "Describe：structSize 不匹配 ⇒ 坏参数");
    CheckUntouched(c, "Describe：structSize 失败后出参未被写入", s, err);

    /* count <= 0 */
    XmStatsSampleView zero = view;
    zero.count = 0;
    c.Status(XmStats_Describe(&zero, &s, &err), XM_BAD_PARAM, "Describe：count = 0 ⇒ 坏参数");
    XmStatsSampleView neg = view;
    neg.count = -3;
    c.Status(XmStats_Describe(&neg, &s, &err), XM_BAD_PARAM, "Describe：count < 0 ⇒ 坏参数");
    CheckUntouched(c, "Describe：count 非法后出参未被写入", s, err);

    /* values 为空指针 */
    XmStatsSampleView noVals = view;
    noVals.values = nullptr;
    c.Status(XmStats_Describe(&noVals, &s, &err), XM_BAD_PARAM, "Describe：空 values ⇒ 坏参数");

    /* count < 4 ⇒ 域外（偏度需 n >= 3、峰度需 n >= 4） */
    const std::vector<double> tiny = {1.0, 2.0, 3.0};
    const XmStatsSampleView tinyView = MakeView(tiny);
    c.Status(XmStats_Describe(&tinyView, &s, &err), XM_DOMAIN, "Describe：count = 3 ⇒ 域外（超额峰度无定义）");
    CheckUntouched(c, "Describe：域外失败后出参未被写入", s, err);

    /* NaN 入参 ⇒ 坏参数；±Inf 入参 ⇒ 域外 */
    const double nanValue = std::nan("");
    const std::vector<double> withNan = {1.0, 2.0, 3.0, nanValue};
    const XmStatsSampleView nanView = MakeView(withNan);
    c.Status(XmStats_Describe(&nanView, &s, &err), XM_BAD_PARAM, "Describe：样本含 NaN ⇒ 坏参数");
    const double infValue = std::numeric_limits<double>::infinity();
    const std::vector<double> withInf = {1.0, 2.0, 3.0, infValue};
    const XmStatsSampleView infView = MakeView(withInf);
    c.Status(XmStats_Describe(&infView, &s, &err), XM_DOMAIN, "Describe：样本含 +Inf ⇒ 域外");
    CheckUntouched(c, "Describe：异常值失败后出参未被写入", s, err);

    /* 零方差样本 ⇒ 域外（偏度与超额峰度无定义，不冒充 0） */
    const std::vector<double> flat = {3.0, 3.0, 3.0, 3.0};
    const XmStatsSampleView flatView = MakeView(flat);
    c.Status(XmStats_Describe(&flatView, &s, &err), XM_DOMAIN, "Describe：零方差样本 ⇒ 域外");
    CheckUntouched(c, "Describe：零方差失败后出参未被写入", s, err);

    /* Quantile 的负路径 */
    c.Status(XmStats_Quantile(nullptr, 0.5, &q, &err), XM_BAD_PARAM, "Quantile：空 sample ⇒ 坏参数");
    c.Status(XmStats_Quantile(&view, 0.5, nullptr, &err), XM_BAD_PARAM, "Quantile：空 out ⇒ 坏参数");
    c.Status(XmStats_Quantile(&view, 0.5, &q, nullptr), XM_BAD_PARAM, "Quantile：空 err ⇒ 坏参数");
    c.Status(XmStats_Quantile(&view, -0.1, &q, &err), XM_DOMAIN, "Quantile：q < 0 ⇒ 域外");
    c.Status(XmStats_Quantile(&view, 1.1, &q, &err), XM_DOMAIN, "Quantile：q > 1 ⇒ 域外");
    c.Status(XmStats_Quantile(&view, std::nan(""), &q, &err), XM_BAD_PARAM, "Quantile：q 为 NaN ⇒ 坏参数");
    c.Ulp("Quantile：失败路径未写出参（22 篇 §3.1）", q, kSentinel, 0.0);
    c.Status(XmStats_Quantile(&nanView, 0.5, &q, &err), XM_BAD_PARAM, "Quantile：样本含 NaN ⇒ 坏参数");
    c.Status(XmStats_Quantile(&infView, 0.5, &q, &err), XM_DOMAIN, "Quantile：样本含 +Inf ⇒ 域外");
    c.Ulp("Quantile：异常值失败后未写出参", q, kSentinel, 0.0);

    /* Covariance 的负路径 */
    double cov = kSentinel;
    const XmStatsSampleView other = MakeView(std::vector<double>(3, 1.0));
    c.Status(XmStats_Covariance(nullptr, &view, &cov, &err), XM_BAD_PARAM, "Covariance：空 x ⇒ 坏参数");
    c.Status(XmStats_Covariance(&view, nullptr, &cov, &err), XM_BAD_PARAM, "Covariance：空 y ⇒ 坏参数");
    c.Status(XmStats_Covariance(&view, &view, nullptr, &err), XM_BAD_PARAM, "Covariance：空 out ⇒ 坏参数");
    c.Status(XmStats_Covariance(&view, &view, &cov, nullptr), XM_BAD_PARAM, "Covariance：空 err ⇒ 坏参数");
    c.Status(XmStats_Covariance(&view, &other, &cov, &err), XM_BAD_PARAM, "Covariance：长度不同 ⇒ 坏参数");
    c.Ulp("Covariance：失败路径未写出参（22 篇 §3.1）", cov, kSentinel, 0.0);
    const XmStatsSampleView one = MakeView(std::vector<double>(1, 1.0));
    c.Status(XmStats_Covariance(&one, &one, &cov, &err), XM_DOMAIN, "Covariance：count = 1 ⇒ 域外");
    c.Ulp("Covariance：域外失败后未写出参", cov, kSentinel, 0.0);
}

} /* namespace */

extern "C" int XmTest_StatsDescriptive_Run(void)
{
    xmt::Case c;
    RunAnalyticSample(c);
    RunSymmetricSample(c);
    RunDeterminism(c);
    RunErrorBoundIsNumerical(c);
    RunRandomSampleMoments(c);
    RunQuantile(c);
    RunCovariance(c);
    RunNegativePaths(c);
    return c.Report("StatsDescriptive");
}
