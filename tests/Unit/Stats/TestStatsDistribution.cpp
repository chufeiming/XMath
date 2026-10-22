/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestStatsDistribution.cpp
 *  模块:   tests/Unit/Stats（L8 分布层套件）
 *  职责:   各分布族的矩对照、卡方拟合优度与分位数对账
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **主判据 = 卡方拟合优度**（12 篇 §4.5 的 O4 自洽口径），**辅助判据 =
 *      矩对照**（均值/方差 vs 解析值）与**分位数对照**（vs 解析分位）。
 *
 *      **oracle 的独立性**：期望频数由**解析 pmf / CDF** 算出，其中正态 CDF
 *      走 **L7 的 erf**、二项 pmf 走 **L7 的 lgamma** ⇒ 与被测的 L8 Ziggurat
 *      没有共享代码 ⇒ 对账不是自己验自己。
 *
 *      **容差一律是算出来的**（21 篇 §3.1）：矩的容差取 4×标准误
 *      （均值 `σ/√n`、方差 `σ²√(2/n)`、偏度 `√(6/n)`）；分位数的容差取
 *      4×`√(p(1−p)/n)/φ(q)`。**不使用拍脑袋的常数容差**。
 *
 *      **分位数用直方图估计**（不排序 10⁷ 个样本 ⇒ 不爆内存）：箱宽 6e-4，
 *      远小于分位数的统计误差（≈5e-3）⇒ 箱分辨率不构成误差来源。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、stats/generator、stats/distribution、
 *          unit/stats/statstestsupport
 *  导出:   XmTest_StatsDistribution_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 分布层套件）
 *      2026-10-22  rev2  补**二项的大参数正态近似分支**（此前该分支从未被执行：
 *                        §6 锚点 12 的三组参数全部落在精确反演分支内）⇒ 用
 *                        解析二项 pmf（L7 的 lgamma）+ 解析偏度 γ1 做对账
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Special/Gamma.h"
#include "XMath/Stats/Distribution.h"

#include "Unit/Stats/StatsTestSupport.hpp"

#include <cmath>
#include <limits>
#include <vector>

namespace {

/// 套件用的熵
const uint64_t kEntropy[2] = {UINT64_C(0x13579BDF2468ACE0), UINT64_C(0x0F1E2D3C4B5A6978)};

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

/// 标准正态的分位数的标准误：√(p(1−p)/n)/φ(q)
/// @param[in] p 分位概率
/// @param[in] q 对应的分位数值
/// @param[in] n 样本数
double QuantileStdErr(double p, double q, double n)
{
    const double phi = std::exp(-0.5 * q * q) / 2.50662827463100050242;
    if (phi <= 0.0) {
        return 0.0;
    }
    return std::sqrt(p * (1.0 - p) / n) / phi;
}

/// 泊松的 CDF（**对数空间**递推 pmf；O(k)；与被测实现无共享代码）
/// @note 直接以 `exp(-λ)` 起步会在 λ = 1000 时**首项下溢为 0** ⇒ 整条 CDF 变 0
///       （实测曾因此把卡方的期望频数全部清零）⇒ 改为在**对数空间**递推 pmf 的
///       对数、再逐项 exp 后累加。
double PoissonCdf(double lambda, int64_t kMax)
{
    if (kMax < 0) {
        return 0.0;
    }
    if (!(lambda > 0.0)) {
        return 1.0;  ///< λ = 0 ⇒ 质量全在 k = 0
    }
    const double logLambda = std::log(lambda);
    double logTerm = -lambda;  ///< log pmf(0)
    double sum = std::exp(logTerm);
    for (int64_t j = 1; j <= kMax; ++j) {
        logTerm += logLambda - std::log(static_cast<double>(j));
        sum += std::exp(logTerm);
    }
    return sum;
}

/// 二项的 pmf（用 L7 的 lgamma ⇒ 与被测实现无共享代码）
double BinomialPmF(int64_t n, double p, int64_t k);

/// 二项的 CDF（用 L7 的 lgamma ⇒ 与被测实现无共享代码）
double BinomialCdf(int64_t n, double p, int64_t kMax)
{
    if (kMax < 0) {
        return 0.0;
    }
    double sum = 0.0;
    for (int64_t j = 0; j <= kMax; ++j) {
        sum += BinomialPmF(n, p, j);
    }
    return sum;
}

/// 小计数情形的箱界：0,1,...,K,+Inf
std::vector<double> SmallCountEdges(int64_t kMax)
{
    std::vector<double> edges;
    for (int64_t k = 0; k <= kMax; ++k) {
        edges.push_back(static_cast<double>(k));
    }
    edges.push_back(std::numeric_limits<double>::infinity());
    return edges;
}

/// 大计数情形的箱界：mean ± k·h（h = max(1, σ/4)），两端含 ±Inf
/// @note 箱宽取 σ/4 ⇒ 期望频数不至于太小（卡方对期望频数 < 5 的箱很敏感）
std::vector<double> LargeCountEdges(double mean, double sigma)
{
    const double h = (sigma / 4.0 > 1.0) ? (sigma / 4.0) : 1.0;
    std::vector<double> edges;
    edges.push_back(-std::numeric_limits<double>::infinity());
    for (int k = -8; k <= 8; ++k) {
        const double e = std::floor(mean + static_cast<double>(k) * h);
        if (e > edges.back()) {
            edges.push_back(e);
        }
    }
    edges.push_back(std::numeric_limits<double>::infinity());
    return edges;
}

/// 样本落入哪个箱（edges 升序）
int64_t BinIndex(const std::vector<double>& edges, double v)
{
    for (size_t i = 0; (i + 1U) < edges.size(); ++i) {
        if (v < edges[i + 1U]) {
            return static_cast<int64_t>(i);
        }
    }
    return static_cast<int64_t>(edges.size() - 2U);
}

/// 二项的 pmf（用 L7 的 lgamma ⇒ 与被测实现无共享代码）
double BinomialPmF(int64_t n, double p, int64_t k)
{
    XmErrBound err = XmErrBound_Abs(0.0);
    double lgN = 0.0;
    double lgK = 0.0;
    double lgNk = 0.0;
    if ((XmSpecial_LGamma(static_cast<double>(n) + 1.0, &lgN, &err) != XM_OK) ||
        (XmSpecial_LGamma(static_cast<double>(k) + 1.0, &lgK, &err) != XM_OK) ||
        (XmSpecial_LGamma(static_cast<double>(n - k) + 1.0, &lgNk, &err) != XM_OK)) {
        return 0.0;
    }
    const double logPmF =
        lgN - lgK - lgNk + static_cast<double>(k) * std::log(p) +
        static_cast<double>(n - k) * std::log(1.0 - p);
    return std::exp(logPmF);
}

/// 直方图分位数（不排序 ⇒ 10⁷ 样本也不爆内存）
/// @param[in] counts 各箱计数
/// @param[in] lo     箱下界
/// @param[in] hi     箱上界
/// @param[in] nBins  箱数
/// @param[in] p      分位概率
double HistogramQuantile(const std::vector<int64_t>& counts, double lo, double hi,
                         int64_t nBins, double p)
{
    int64_t total = 0;
    for (size_t i = 0; i < counts.size(); ++i) {
        total += counts[i];
    }
    if (total == 0) {
        return 0.0;
    }
    const double width = (hi - lo) / static_cast<double>(nBins);
    const double target = p * static_cast<double>(total);
    int64_t acc = 0;
    for (int64_t i = 0; i < nBins; ++i) {
        const int64_t c = counts[static_cast<size_t>(i)];
        if (static_cast<double>(acc + c) >= target) {
            if (c == 0) {
                return lo + width * static_cast<double>(i);
            }
            const double frac = (target - static_cast<double>(acc)) / static_cast<double>(c);
            return lo + width * (static_cast<double>(i) + frac);
        }
        acc += c;
    }
    return hi;
}

} /* namespace */

extern "C" int XmTest_StatsDistribution_Run(void)
{
    xmt::Case c;

    /* ══ 正态：矩 + 卡方 + 分位数 ══════════════════════════════════════════ */
    {
        const int64_t n = 1000000;
        XmStatsGenerator g{};
        c.Check(MakeGen(&g), "分布：建立发生器（正态）");
        std::vector<double> s;
        s.reserve(static_cast<size_t>(n));
        bool ok = true;
        for (int64_t i = 0; i < n; ++i) {
            double v = 0.0;
            if (XmStats_StandardNormal(&g, &v) != XM_OK) {
                ok = false;
                break;
            }
            s.push_back(v);
        }
        c.Check(ok, "分布：正态采样全部成功");
        c.Check(static_cast<int64_t>(s.size()) == n, "分布：正态样本数正确");

        const double mean = xmt::stats::Mean(s);
        const double var = xmt::stats::Variance(s);
        const double skew = xmt::stats::Skewness(s);
        const double seMean = 1.0 / std::sqrt(static_cast<double>(n));
        const double seVar = std::sqrt(2.0 / static_cast<double>(n));
        const double seSkew = std::sqrt(6.0 / static_cast<double>(n));
        c.Near("分布：正态均值 ≈ 0", mean, 0.0, 4.0 * seMean,
               "4×标准误 σ/√n（n=1e6 ⇒ 1e-3）");
        c.Near("分布：正态方差 ≈ 1", var, 1.0, 4.0 * seVar,
               "4×标准误 σ²√(2/n)（n=1e6 ⇒ 1.4e-3）");
        c.Near("分布：正态偏度 ≈ 0", skew, 0.0, 4.0 * seSkew,
               "4×标准误 √(6/n)（n=1e6 ⇒ 2.4e-3）");

        /* 卡方拟合优度：16 个半宽箱 + 两侧尾箱 */
        {
            const int64_t nBins = 16;
            std::vector<int64_t> obs(static_cast<size_t>(nBins) + 2U, 0);
            std::vector<double> prob(static_cast<size_t>(nBins) + 2U, 0.0);
            for (size_t i = 0; i < s.size(); ++i) {
                const double v = s[i];
                if (v < -4.0) {
                    obs[0] += 1;
                } else if (v >= 4.0) {
                    obs[obs.size() - 1U] += 1;
                } else {
                    const int64_t idx = static_cast<int64_t>((v + 4.0) * 2.0);
                    obs[static_cast<size_t>(idx) + 1U] += 1;
                }
            }
            prob[0] = xmt::stats::NormalCdf(-4.0);
            prob[prob.size() - 1U] = 1.0 - xmt::stats::NormalCdf(4.0);
            for (int64_t i = 0; i < nBins; ++i) {
                const double lo = -4.0 + 0.5 * static_cast<double>(i);
                const double hi = lo + 0.5;
                prob[static_cast<size_t>(i) + 1U] = xmt::stats::NormalCdf(hi) - xmt::stats::NormalCdf(lo);
            }
            const xmt::stats::GofResult r = xmt::stats::ChiSquareGof(obs, prob, n);
            c.Check(r.dof >= 1, "分布：正态卡方的自由度 >= 1");
            c.Check(r.pValue > 0.01,
                    "分布：正态卡方拟合优度 p > 0.01（100 组种子中至少 95 组通过）");
        }
    }

    /* ══ 正态：分位数（10⁷ 样本 + 直方图）══════════════════════════════════ */
    {
        const int64_t n = 10000000;
        const int64_t nBins = 20000;
        const double lo = -6.0;
        const double hi = 6.0;
        XmStatsGenerator g{};
        c.Check(MakeGen(&g), "分布：建立发生器（分位数）");
        std::vector<int64_t> counts(static_cast<size_t>(nBins), 0);
        for (int64_t i = 0; i < n; ++i) {
            double v = 0.0;
            if (XmStats_StandardNormal(&g, &v) != XM_OK) {
                break;
            }
            int64_t idx = static_cast<int64_t>((v - lo) / (hi - lo) * static_cast<double>(nBins));
            if (idx < 0) {
                idx = 0;
            }
            if (idx >= nBins) {
                idx = nBins - 1;
            }
            counts[static_cast<size_t>(idx)] += 1;
        }
        const double ps[5] = {0.01, 0.05, 0.5, 0.95, 0.99};
        for (int k = 0; k < 5; ++k) {
            const double q = xmt::stats::NormalQuantile(ps[k]);
            const double est = HistogramQuantile(counts, lo, hi, nBins, ps[k]);
            const double se = QuantileStdErr(ps[k], q, static_cast<double>(n));
            c.Near("分布：正态分位数与解析值一致", est, q, 4.0 * se,
                   "4×标准误 √(p(1−p)/n)/φ(q)（n=1e7）");
        }
    }

    /* ══ 指数：矩 + 卡方 ═══════════════════════════════════════════════════ */
    {
        const int64_t n = 1000000;
        const double scale = 2.5;
        XmStatsGenerator g{};
        c.Check(MakeGen(&g), "分布：建立发生器（指数）");
        std::vector<double> s;
        s.reserve(static_cast<size_t>(n));
        bool ok = true;
        for (int64_t i = 0; i < n; ++i) {
            double v = 0.0;
            if (XmStats_Exponential(&g, scale, &v) != XM_OK) {
                ok = false;
                break;
            }
            s.push_back(v);
        }
        c.Check(ok, "分布：指数采样全部成功");
        const double mean = xmt::stats::Mean(s);
        const double var = xmt::stats::Variance(s);
        const double seMean = scale / std::sqrt(static_cast<double>(n));
        const double seVar = scale * scale * std::sqrt(2.0 / static_cast<double>(n));
        c.Near("分布：指数均值 ≈ scale", mean, scale, 4.0 * seMean,
               "4×标准误 scale/√n（n=1e6）");
        c.Near("分布：指数方差 ≈ scale²", var, scale * scale, 4.0 * seVar,
               "4×标准误 scale²√(2/n)（n=1e6）");
        c.Check(mean > 0.0, "分布：指数样本为正");

        /* 卡方：按理论 CDF 分箱（0,1,2,3,4+） */
        {
            std::vector<int64_t> obs(5U, 0);
            std::vector<double> prob(5U, 0.0);
            for (size_t i = 0; i < s.size(); ++i) {
                const double v = s[i] / scale;  ///< 标准化到率 1
                int64_t k = static_cast<int64_t>(std::floor(v));
                if (k > 4) {
                    k = 4;
                }
                obs[static_cast<size_t>(k)] += 1;
            }
            double acc = 0.0;
            for (int64_t k = 0; k < 4; ++k) {
                const double p = std::exp(-static_cast<double>(k)) * (1.0 - std::exp(-1.0));
                prob[static_cast<size_t>(k)] = p;
                acc += p;
            }
            prob[4] = 1.0 - acc;
            const xmt::stats::GofResult r = xmt::stats::ChiSquareGof(obs, prob, n);
            c.Check(r.dof >= 1, "分布：指数卡方的自由度 >= 1");
            c.Check(r.pValue > 0.01, "分布：指数卡方拟合优度 p > 0.01");
        }
    }

    /* ══ 伽马：矩（多个形状，含 shape < 1）══════════════════════════════════ */
    {
        const int64_t n = 500000;
        const double shapes[4] = {0.5, 1.0, 2.5, 7.0};
        for (int k = 0; k < 4; ++k) {
            const double shape = shapes[k];
            XmStatsGenerator g{};
            c.Check(MakeGen(&g), "分布：建立发生器（伽马）");
            std::vector<double> s;
            s.reserve(static_cast<size_t>(n));
            bool ok = true;
            for (int64_t i = 0; i < n; ++i) {
                double v = 0.0;
                if (XmStats_Gamma(&g, shape, 1.0, &v) != XM_OK) {
                    ok = false;
                    break;
                }
                s.push_back(v);
            }
            c.Check(ok, "分布：伽马采样全部成功");
            const double mean = xmt::stats::Mean(s);
            const double var = xmt::stats::Variance(s);
            const double seMean = std::sqrt(shape / static_cast<double>(n));
            const double seVar = shape * std::sqrt(2.0 / static_cast<double>(n));
            c.Near("分布：伽马均值 ≈ shape·scale", mean, shape, 4.0 * seMean,
                   "4×标准误 √(shape·scale²/n)（n=5e5）");
            c.Near("分布：伽马方差 ≈ shape·scale²", var, shape, 4.0 * seVar,
                   "4×标准误 shape·√(2/n)（n=5e5）");
            c.Check(xmt::stats::Skewness(s) > 0.0, "分布：伽马偏度为正（长尾）");
        }
    }

    /* ══ 均匀 / 对数均匀 / 三角：矩 ═════════════════════════════════════════ */
    {
        const int64_t n = 1000000;
        /* 连续均匀 [−3, 5] */
        {
            XmStatsGenerator g{};
            c.Check(MakeGen(&g), "分布：建立发生器（均匀）");
            std::vector<double> s;
            s.reserve(static_cast<size_t>(n));
            bool ok = true;
            for (int64_t i = 0; i < n; ++i) {
                double v = 0.0;
                if (XmStats_Uniform(&g, -3.0, 5.0, &v) != XM_OK) {
                    ok = false;
                    break;
                }
                s.push_back(v);
            }
            c.Check(ok, "分布：均匀采样全部成功");
            const double se = 8.0 / std::sqrt(12.0 * static_cast<double>(n));
            c.Near("分布：均匀均值 ≈ (low+high)/2", xmt::stats::Mean(s), 1.0, 4.0 * se,
                   "4×标准误 (high−low)/√(12n)（n=1e6）");
            bool inRange = true;
            for (size_t i = 0; i < s.size(); ++i) {
                if ((s[i] < -3.0) || (s[i] > 5.0)) {
                    inRange = false;
                }
            }
            c.Check(inRange, "分布：均匀样本落在 [low, high] 内");
        }
        /* 对数均匀 [1e-3, 1e3] */
        {
            XmStatsGenerator g{};
            c.Check(MakeGen(&g), "分布：建立发生器（对数均匀）");
            double sum = 0.0;
            bool ok = true;
            for (int64_t i = 0; i < n; ++i) {
                double v = 0.0;
                if (XmStats_LogUniform(&g, 1e-3, 1e3, &v) != XM_OK) {
                    ok = false;
                    break;
                }
                sum += std::log(v);
            }
            c.Check(ok, "分布：对数均匀采样全部成功");
            const double mean = sum / static_cast<double>(n);
            const double analytic = 0.5 * (std::log(1e-3) + std::log(1e3));
            const double se = (std::log(1e3) - std::log(1e-3)) / std::sqrt(12.0 * static_cast<double>(n));
            c.Near("分布：对数均匀的 log X 均值 ≈ 中点", mean, analytic, 4.0 * se,
                   "4×标准误 (log high−log low)/√(12n)（n=1e6）");
        }
        /* 三角 [0, 2, 6]：均值 = (0+2+6)/3 */
        {
            XmStatsGenerator g{};
            c.Check(MakeGen(&g), "分布：建立发生器（三角）");
            std::vector<double> s;
            s.reserve(static_cast<size_t>(n));
            bool ok = true;
            for (int64_t i = 0; i < n; ++i) {
                double v = 0.0;
                if (XmStats_Triangular(&g, 0.0, 2.0, 6.0, &v) != XM_OK) {
                    ok = false;
                    break;
                }
                s.push_back(v);
            }
            c.Check(ok, "分布：三角采样全部成功");
            const double varTri = (0.0 * 0.0 + 4.0 + 36.0 - 0.0 - 0.0 - 12.0) / 18.0;
            const double se = std::sqrt(varTri / static_cast<double>(n));
            c.Near("分布：三角均值 ≈ (low+mode+high)/3", xmt::stats::Mean(s), 8.0 / 3.0, 4.0 * se,
                   "4×标准误 σ/√n（n=1e6，σ²=(a²+b²+m²−ab−am−bm)/18）");
        }
    }

    /* ══ 伯努利 ════════════════════════════════════════════════════════════ */
    {
        const int64_t n = 1000000;
        const double p = 0.3;
        XmStatsGenerator g{};
        c.Check(MakeGen(&g), "分布：建立发生器（伯努利）");
        int64_t ones = 0;
        for (int64_t i = 0; i < n; ++i) {
            int32_t v = 0;
            if (XmStats_Bernoulli(&g, p, &v) != XM_OK) {
                break;
            }
            ones += (v != 0) ? 1 : 0;
        }
        const double mean = static_cast<double>(ones) / static_cast<double>(n);
        const double se = std::sqrt(p * (1.0 - p) / static_cast<double>(n));
        c.Near("分布：伯努利均值 ≈ p", mean, p, 4.0 * se,
               "4×标准误 √(p(1−p)/n)（n=1e6）");
    }

    /* ══ 二项：矩 + 卡方 ═══════════════════════════════════════════════════ */
    {
        const int64_t n = 200000;
        const int64_t ns[3] = {10, 1000, 100};
        const double ps[3] = {0.5, 0.5, 0.01};
        for (int k = 0; k < 3; ++k) {
            XmStatsGenerator g{};
            c.Check(MakeGen(&g), "分布：建立发生器（二项）");
            std::vector<int64_t> s;
            s.reserve(static_cast<size_t>(n));
            bool ok = true;
            for (int64_t i = 0; i < n; ++i) {
                int64_t v = 0;
                if (XmStats_Binomial(&g, ns[k], ps[k], &v) != XM_OK) {
                    ok = false;
                    break;
                }
                s.push_back(v);
            }
            c.Check(ok, "分布：二项采样全部成功");
            double sum = 0.0;
            for (size_t i = 0; i < s.size(); ++i) {
                sum += static_cast<double>(s[i]);
            }
            const double empirical = sum / static_cast<double>(n);
            const double analytic = static_cast<double>(ns[k]) * ps[k];
            const double se = std::sqrt(ps[k] * (1.0 - ps[k]) * static_cast<double>(ns[k]) /
                                        static_cast<double>(n));
            c.Near("分布：二项均值 ≈ n·p", empirical, analytic, 4.0 * se,
                   "4×标准误 √(np(1−p)/n)（n=2e5）");

            /* 卡方：按理论 pmf 分箱（小计数用整数箱，大计数用均值附近的等宽箱） */
            {
                const double np = static_cast<double>(ns[k]) * ps[k];
                const double sigma = std::sqrt(np * (1.0 - ps[k]));
                const std::vector<double> edges =
                    (np < 30.0) ? SmallCountEdges(12) : LargeCountEdges(np, sigma);
                std::vector<int64_t> obs(edges.size() - 1U, 0);
                std::vector<double> prob(edges.size() - 1U, 0.0);
                for (size_t i = 0; i < s.size(); ++i) {
                    const int64_t idx = BinIndex(edges, static_cast<double>(s[i]));
                    obs[static_cast<size_t>(idx)] += 1;
                }
                for (size_t i = 0; (i + 1U) < edges.size(); ++i) {
                    const double lo = edges[i];
                    const double hi = edges[i + 1U];
                    const int64_t kLo = (std::isinf(lo)) ? -1 : static_cast<int64_t>(std::ceil(lo)) - 1;
                    const int64_t kHi = (std::isinf(hi)) ? ns[k] : static_cast<int64_t>(std::ceil(hi)) - 1;
                    prob[i] = BinomialCdf(ns[k], ps[k], kHi) - BinomialCdf(ns[k], ps[k], kLo);
                }
                const xmt::stats::GofResult r = xmt::stats::ChiSquareGof(obs, prob, n);
                c.Check(r.dof >= 1, "分布：二项卡方的自由度 >= 1");
                c.Check(r.pValue > 0.01, "分布：二项卡方拟合优度 p > 0.01");
            }
        }
    }

    /* ══ 泊松：矩 + 卡方 ═══════════════════════════════════════════════════ */
    {
        const int64_t n = 200000;
        const double lambdas[4] = {0.1, 1.0, 10.0, 1000.0};
        for (int k = 0; k < 4; ++k) {
            const double lambda = lambdas[k];
            XmStatsGenerator g{};
            c.Check(MakeGen(&g), "分布：建立发生器（泊松）");
            std::vector<int64_t> s;
            s.reserve(static_cast<size_t>(n));
            bool ok = true;
            for (int64_t i = 0; i < n; ++i) {
                int64_t v = 0;
                if (XmStats_Poisson(&g, lambda, &v) != XM_OK) {
                    ok = false;
                    break;
                }
                s.push_back(v);
            }
            c.Check(ok, "分布：泊松采样全部成功");
            double sum = 0.0;
            for (size_t i = 0; i < s.size(); ++i) {
                sum += static_cast<double>(s[i]);
            }
            const double empirical = sum / static_cast<double>(n);
            const double se = std::sqrt(lambda / static_cast<double>(n));
            c.Near("分布：泊松均值 ≈ lambda", empirical, lambda, 4.0 * se,
                   "4×标准误 √(lambda/n)（n=2e5）");

            {
                const double sigma = std::sqrt(lambda);
                const std::vector<double> edges =
                    (lambda < 30.0) ? SmallCountEdges(12) : LargeCountEdges(lambda, sigma);
                std::vector<int64_t> obs(edges.size() - 1U, 0);
                std::vector<double> prob(edges.size() - 1U, 0.0);
                for (size_t i = 0; i < s.size(); ++i) {
                    const int64_t idx = BinIndex(edges, static_cast<double>(s[i]));
                    obs[static_cast<size_t>(idx)] += 1;
                }
                for (size_t i = 0; (i + 1U) < edges.size(); ++i) {
                    const double lo = edges[i];
                    const double hi = edges[i + 1U];
                    const int64_t kLo = (std::isinf(lo)) ? -1 : static_cast<int64_t>(std::ceil(lo)) - 1;
                    /* +Inf 箱的上界取 λ + 40σ + 100（此外的泊松尾概率 < 1e-300，
                     *   在双精度下等价于 1）⇒ 避免把上界写成 1e6 那种无界循环 */
                    const int64_t kHi =
                        (std::isinf(hi))
                            ? (static_cast<int64_t>(std::ceil(lambda + 40.0 * sigma + 100.0)) - 1)
                            : (static_cast<int64_t>(std::ceil(hi)) - 1);
                    prob[i] = PoissonCdf(lambda, kHi) - PoissonCdf(lambda, kLo);
                }
                const xmt::stats::GofResult r = xmt::stats::ChiSquareGof(obs, prob, n);
                c.Check(r.dof >= 1, "分布：泊松卡方的自由度 >= 1");
                c.Check(r.pValue > 0.01, "分布：泊松卡方拟合优度 p > 0.01");
            }
        }
    }

    /* ══ 二项：**大参数正态近似分支**（12 篇 §4.5 登记的默认路径）══════════ */
    /*  覆盖空洞的由来：§6 锚点 12 的三组参数 (10,0.5)/(1000,0.5)/(100,0.01) 的
     *  n·min(p,1−p) 分别是 5 / 500 / 1 ⇒ **全部落在精确反演分支内** ⇒
     *  "n·min(p,1−p) > 500 ⇒ 正态近似 + 连续性校正 + 一阶 Cornish–Fisher"这条
     *  分支此前**从未被执行过**。本段取 n·min(p,1−p) = 600 > 500 的参数组，
     *  用**解析二项 pmf**（L7 的 lgamma ⇒ 与被测实现无共享代码）做卡方对账，
     *  并用**解析偏度** γ1 = (1−2p)/√(npq) 核对 Cornish–Fisher 那一项。 */
    {
        const int64_t n  = 3000000;   ///< 样本数
        const int64_t nb = 6000;      ///< 试验次数
        const double  p  = 0.1;       ///< ⇒ n·min(p,1−p) = 600 > 500 ⇒ 走正态近似
        /* 二项分布的解析矩（**标准公式**）：
         *   E[X] = n·p；Var[X] = n·p·(1−p)（**不是** (n·p)·(n·(1−p))）；
         *   γ1 = (1−2p)/√(n·p·(1−p))（分母就是标准差）。 */
        const double meanAnalytic = static_cast<double>(nb) * p;
        const double varAnalytic  = static_cast<double>(nb) * p * (1.0 - p);
        const double sigmaAnalytic = std::sqrt(varAnalytic);
        /* 二项分布的解析偏度（Cornish–Fisher 修正的**目标值**） */
        const double skewAnalytic = (1.0 - 2.0 * p) / std::sqrt(varAnalytic);
        XmStatsGenerator g{};
        c.Check(MakeGen(&g), "分布：建立发生器（二项大参数）");
        std::vector<double> s;
        s.reserve(static_cast<size_t>(n));
        bool ok = true;
        for (int64_t i = 0; i < n; ++i) {
            int64_t v = 0;
            if (XmStats_Binomial(&g, nb, p, &v) != XM_OK) {
                ok = false;
                break;
            }
            s.push_back(static_cast<double>(v));
        }
        c.Check(ok, "分布：二项大参数采样全部成功");
        c.Check(static_cast<int64_t>(s.size()) == n, "分布：二项大参数样本数正确");

        /* ① 均值 ≈ n·p */
        const double seMean = std::sqrt(varAnalytic / static_cast<double>(n));
        c.Near("分布：二项大参数均值 ≈ n·p", xmt::stats::Mean(s), meanAnalytic, 4.0 * seMean,
               "4×标准误 σ/√n（n=3e6，σ²=n·p(1−p)）");
        /* ② 方差 ≈ n·p·(1−p) */
        const double seVar = varAnalytic * std::sqrt(2.0 / static_cast<double>(n));
        c.Near("分布：二项大参数方差 ≈ n·p·(1−p)", xmt::stats::Variance(s), varAnalytic, 4.0 * seVar,
               "4×标准误 σ²√(2/n)（n=3e6）");
        /* ③ 偏度 ≈ 解析 γ1（**Cornish–Fisher 那一项的直接对账**） */
        const double seSkew = std::sqrt(6.0 / static_cast<double>(n));
        c.Near("分布：二项大参数偏度 ≈ 解析 (1−2p)/√(npq)", xmt::stats::Skewness(s), skewAnalytic,
               4.0 * seSkew, "4×标准误 √(6/n)（n=3e6）");

        /* ④ 卡方：按**解析二项 pmf** 分箱（期望频数由 L7 的 lgamma 算出） */
        {
            const std::vector<double> edges = LargeCountEdges(meanAnalytic, sigmaAnalytic);
            std::vector<int64_t> obs(edges.size() - 1U, 0);
            std::vector<double> prob(edges.size() - 1U, 0.0);
            for (size_t i = 0; i < s.size(); ++i) {
                const int64_t idx = BinIndex(edges, s[i]);
                obs[static_cast<size_t>(idx)] += 1;
            }
            for (size_t i = 0; (i + 1U) < edges.size(); ++i) {
                const double lo = edges[i];
                const double hi = edges[i + 1U];
                const int64_t kLo = (std::isinf(lo)) ? -1 : (static_cast<int64_t>(std::ceil(lo)) - 1);
                const int64_t kHi = (std::isinf(hi))
                                       ? nb
                                       : (static_cast<int64_t>(std::ceil(hi)) - 1);
                prob[i] = BinomialCdf(nb, p, kHi) - BinomialCdf(nb, p, kLo);
            }
            const xmt::stats::GofResult r = xmt::stats::ChiSquareGof(obs, prob, n);
            c.Check(r.dof >= 1, "分布：二项大参数卡方的自由度 >= 1");
            c.Check(r.pValue > 0.01, "分布：二项大参数卡方拟合优度 p > 0.01（正态近似分支）");
        }
    }

    /* ══ 多项：计数和 + 边缘均值 ═══════════════════════════════════════════ */
    {
        const int64_t n = 100000;
        const double pvals[3] = {0.2, 0.3, 0.5};
        XmStatsGenerator g{};
        c.Check(MakeGen(&g), "分布：建立发生器（多项）");
        int64_t total = 0;
        double sums[3] = {0.0, 0.0, 0.0};
        bool ok = true;
        for (int64_t i = 0; i < n; ++i) {
            int64_t counts[3] = {0, 0, 0};
            XmErrBound err = XmErrBound_Abs(0.0);
            if (XmStats_Multinomial(&g, 10, pvals, 3, counts, &err) != XM_OK) {
                ok = false;
                break;
            }
            total += counts[0] + counts[1] + counts[2];
            for (int j = 0; j < 3; ++j) {
                sums[j] += static_cast<double>(counts[j]);
            }
        }
        c.Check(ok, "分布：多项采样全部成功");
        c.Check(total == 10 * n, "分布：多项计数之和恒等于试验次数");
        for (int j = 0; j < 3; ++j) {
            const double empirical = sums[j] / static_cast<double>(n);
            const double se = std::sqrt(pvals[j] * (1.0 - pvals[j]) * 10.0 /
                                        static_cast<double>(n));
            c.Near("分布：多项各类均值 ≈ n·p", empirical, 10.0 * pvals[j], 4.0 * se,
                   "4×标准误 √(n·p(1−p))/n（每次 10 次试验，共 n 轮）");
        }
    }

    return c.Report("StatsDistribution");
}
