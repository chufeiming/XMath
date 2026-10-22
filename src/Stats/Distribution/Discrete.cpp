/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Discrete.cpp
 *  模块:   stats（L8 随机数与统计） / distribution（离散分布族）
 *  职责:   `XmStats_Bernoulli`、`XmStats_Binomial`、`XmStats_Poisson`、
 *          `XmStats_Multinomial`
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **大参数不连乘**（12 篇 §4.5 / 本轮验收要求）：
 *        · 泊松：λ < 10 走 Knuth 的递推连乘（乘积在 1 附近，不下溢）；
 *          λ >= 10 走 **PTRS**（Hörmann 的变换拒绝法）⇒ 大 λ 既不连乘也不溢出。
 *        · 二项：对称化取 q = min(p, 1−p)（此时 q <= 0.5）；**n·q <= 500** 走
 *          **精确反演**（递推比值，不连乘、不下溢）；**n·q > 500** 走
 *          **正态近似 + 连续性校正 + 一阶 Cornish–Fisher 偏度修正**
 *          （12 篇 §4.5 登记的默认路径）⇒ 大 n 不连乘。⚠ 正态近似**是近似**：
 *          偏度只到一阶修正、**尾部行为不保证**（12 篇 §4.5 明确要求把这一点
 *          写进头注释）。
 *          阈值取"期望成功次数 n·q <= 500"而非方差：pmf(0) = (1−q)^n 在 q <= 0.5 时
 *          >= (0.5)^n = 2^(−2·nq) ⇒ nq <= 500 时 pmf(0) >= 2^(−1000)（仍是正规数，
 *          不下溢）⇒ 反演法全程无下溢。
 *
 *      **反演法用递推比值而非连乘**：`pmf(k+1)/pmf(k) = ((n−k)/(k+1))·(p/(1−p))`
 *      ⇒ 概率始终在 1 附近，不会像连乘那样下溢到 0。
 *
 *      **PTRS 的接受判据需要 ln(k!)**：本层自带 Stirling 展开（含 Bernoulli
 *      修正项）计算它，避免调用 L7 的 lgamma（实测约 7.5 µs/次，放进拒绝
 *      循环不可接受）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、stats/generator、stats/distribution、
 *          stats/internal/xmi_fastmath、stats/internal/xmi_random、
 *          stats/internal/xmi_ziggurat
 *  导出:   XmStats_Bernoulli、XmStats_Binomial、XmStats_Poisson、
 *          XmStats_Multinomial
 *  不变量: ① 失败路径不写任何出参；
 *          ② 同一发生器状态 + 同一参数 ⇒ 同一样本（逐位可复现）
 *  线程:   confined（状态由调用方持有）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 离散分布族）
 *      2026-10-22  rev2  **修二项大参数路径的标准差**：原实现把
 *                        `sigma` 写成 `sqrt((n·p)·(n·(1−p)))`（= n·√(p(1−p))）
 *                        ⇒ 标准差被放大 **√n** 倍 ⇒ 采样分布的方差大了 n 倍；
 *                        再叠加"截断到 [0,n]"把大量质量堆到 0 ⇒ 均值 / 方差 /
 *                        偏度全错（实测 n=6000, p=0.1：均值 1062（应 600）、
 *                        方差 1.55e6（应 540）、偏度 1.16（应 0.034））。
 *                        一并修正 Cornish–Fisher 的偏度分母（改用与 sigma
 *                        同源的 Var = n·p·(1−p)）。
 *                        **触发方**：判据侧发现"二项的大参数正态近似分支**从未被
 *                        测到**"（12 篇 §6 锚点 12 的三组参数全部落在精确反演
 *                        分支内）⇒ 补分支覆盖后暴露。
 *============================================================================*/
#include "XMath/Stats/Distribution.h"

#include "Stats/Internal/XmI_FastMath.hpp"
#include "Stats/Internal/XmI_Random.hpp"
#include "Stats/Internal/XmI_Ziggurat.hpp"

#include <cmath>

namespace xm {
namespace stats {
namespace {

/// ln(k!) 的小值表（k <= 20；用本层的 LogFast 在编译期生成 ⇒ 无手抄常量）
struct LogFactTable {
    double v[21];  ///< v[k] = ln(k!)
};

/// 编译期生成 ln(k!) 表（k = 0..20）
constexpr LogFactTable MakeLogFactTable()
{
    LogFactTable t{};
    t.v[0] = 0.0;
    double acc = 0.0;
    for (int k = 1; k <= 20; ++k) {
        if (k >= 2) {
            acc += LogFast(static_cast<double>(k));
        }
        t.v[k] = acc;
    }
    return t;
}

/// ln(k!) 的小值表（编译期常量）
constexpr LogFactTable kLogFact = MakeLogFactTable();

/// 0.5·ln(2π)（Stirling 展开的常数项）
constexpr double kHalfLn2Pi = 0.91893853320467274178;

/// ln(k!)：小值查表 + Stirling 展开（k > 20）
/// @param[in] k 非负整数
/// @return ln(k!)
double LogFactorial(int64_t k)
{
    if (k < 0) {
        return 0.0;
    }
    if (k <= 20) {
        return kLogFact.v[static_cast<int>(k)];
    }
    const double kk = static_cast<double>(k);
    const double inv = 1.0 / kk;
    const double inv2 = inv * inv;
    /* Stirling 展开到 k⁻⁹（k > 20 时截断误差 < 1e-18） */
    const double corr = inv * (1.0 / 12.0
                               - inv2 * (1.0 / 360.0
                                         - inv2 * (1.0 / 1260.0
                                                   - inv2 * (1.0 / 1680.0
                                                             - inv2 * (1.0 / 1188.0)))));
    return (kk + 0.5) * LogFast(kk) - kk + kHalfLn2Pi + corr;
}

/// 泊松：小 λ 的 Knuth 递推连乘（乘积在 1 附近，不下溢）
/// @param[in,out] bg 比特发生器
/// @param[in]     lam 均值（< 10）
/// @return 样本
int64_t PoissonKnuth(XmStatsBitGenerator* bg, double lam)
{
    const double limit = ExpFast(-lam);
    double p = 1.0;
    int64_t k = 0;
    do {
        ++k;
        p *= NextUnit(bg);
    } while (p > limit);
    return k - 1;
}

/// 泊松：大 λ 的 PTRS（Hörmann 1993 的变换拒绝法）
/// @param[in,out] bg 比特发生器
/// @param[in]     lam 均值（>= 10）
/// @return 样本
int64_t PoissonPtrs(XmStatsBitGenerator* bg, double lam)
{
    const double sqrtLam = std::sqrt(lam);
    const double b = 0.931 + 2.53 * sqrtLam;
    const double a = -0.059 + 0.02483 * b;
    const double invAlpha = 1.1239 + 1.1328 / (b - 3.4);
    const double vr = 0.9277 - 3.6224 / (b - 2.0);
    const double logLam = LogFast(lam);
    for (;;) {
        const double u = NextUnit(bg) - 0.5;  ///< 均匀于 (−0.5, 0.5)
        const double v = NextUnit(bg);        ///< 均匀于 [0, 1)
        const double us = 0.5 - std::fabs(u);
        const double kReal = (2.0 * a / us + b) * u + lam + 0.43;
        const int64_t k = static_cast<int64_t>(std::floor(kReal));
        if ((us >= 0.07) && (v <= vr)) {
            return k;  ///< 快速接受
        }
        if ((k < 0) || ((us < 0.013) && (v > us))) {
            continue;  ///< 落在提议的定义域外 ⇒ 重抽
        }
        /* 完全接受判据：V <= exp(−λ + k·ln λ − ln(k!)) */
        const double lhs = LogFast(v * invAlpha / (a / (us * us) + b));
        const double rhs = -lam + static_cast<double>(k) * logLam - LogFactorial(k);
        if (lhs <= rhs) {
            return k;
        }
    }
}

/// 二项：小参数的精确反演（递推比值，概率不下溢）
/// @param[in,out] bg  比特发生器
/// @param[in]     n   试验次数
/// @param[in]     p   成功概率（调用方保证 p <= 0.5）
/// @return 成功次数
int64_t BinomialInversion(XmStatsBitGenerator* bg, int64_t n, double p)
{
    /* pmf(0) = (1−p)^n；n·p <= 30 且 p <= 0.5 ⇒ 该值不小于 0.5^60，不下溢 */
    double c = ExpFast(static_cast<double>(n) * LogFast(1.0 - p));
    if (!(c > 0.0)) {
        c = 0x1.0p-1074;  ///< 极小兜底（理论不可达）
    }
    double u = NextUnit(bg);
    int64_t k = 0;
    const double ratio = p / (1.0 - p);
    while ((u > c) && (k < n)) {
        u -= c;
        ++k;
        c *= (static_cast<double>(n - k + 1) / static_cast<double>(k)) * ratio;
    }
    return k;
}

/// 二项：大参数的正态近似 + 连续性校正（含一阶 Cornish–Fisher 偏度修正）
/// @param[in,out] bg 比特发生器
/// @param[in]     n  试验次数
/// @param[in]     p  成功概率
/// @return 成功次数（截断到 [0, n]）
int64_t BinomialNormal(XmStatsBitGenerator* bg, int64_t n, double p)
{
    /* 期望成功次数 = n·p、期望失败次数 = n·(1−p) ⇒ 两者之积再除以 n 才是**方差**
     *   Var = n·p·(1−p)（不是 (n·p)·(n·(1−p))：后者多了 n 倍 ⇒ σ 被放大 √n 倍）。
     *   ⚠ 本函数 rev2 之前正是这样写的：σ 放大 √n 倍 ⇒ 采样分布的方差大了 n 倍，
     *   再叠加"截断到 [0,n]"把大量质量堆到 0 ⇒ 均值与方差全错（实测 n=6000,
     *   p=0.1：均值 1062（应 600）、方差 1.55e6（应 540））。该分支此前**从未被
     *   测到**（12 篇 §6 锚点 12 的三组参数全部落在精确反演分支内）⇒ 补分支
     *   覆盖后才暴露。 */
    const double expSucc = static_cast<double>(n) * p;
    const double expFail = static_cast<double>(n) * (1.0 - p);
    const double varBinom = (static_cast<double>(n) > 0.0)
                                ? (expSucc * expFail / static_cast<double>(n))
                                : 0.0;
    const double sigma = std::sqrt(varBinom);
    const double z = zig::SampleNormal(bg);
    /* 一阶 Cornish–Fisher：把偏度 γ1 = (1−2p)/√(n·p·(1−p)) 补进分位数。
     *   分母是**标准差**（与 sigma 同源）⇒ 修正项与尺度自洽。 */
    const double skew = (varBinom > 0.0) ? ((1.0 - 2.0 * p) / std::sqrt(varBinom)) : 0.0;
    const double x = expSucc + sigma * (z + (skew / 6.0) * (z * z - 1.0));
    int64_t k = static_cast<int64_t>(std::floor(x + 0.5));  ///< 连续性校正（就近取整）
    if (k < 0) {
        k = 0;
    }
    if (k > n) {
        k = n;
    }
    return k;
}

} /* namespace */
} /* namespace stats */
} /* namespace xm */

extern "C" {

XmStatus XmStats_Bernoulli(XmStatsGenerator* g, double p, int32_t* out)
{
    if (!xm::stats::GeneratorOk(g) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(p)) {
        return XM_BAD_PARAM;  ///< 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(p)) {
        return XM_DOMAIN;  ///< ±Inf 不在伯努利分布的定义域内
    }
    if ((p < 0.0) || (p > 1.0)) {
        return XM_BAD_PARAM;  ///< p ∉ [0, 1]
    }
    const double u = xm::stats::NextUnit(&g->bitgen);
    *out = (u < p) ? 1 : 0;
    return XM_OK;
}

XmStatus XmStats_Binomial(XmStatsGenerator* g, int64_t n, double p, int64_t* out)
{
    if (!xm::stats::GeneratorOk(g) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (n < 0) {
        return XM_BAD_PARAM;  ///< n < 0
    }
    if (Xm_IsNaN(p)) {
        return XM_BAD_PARAM;  ///< 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(p)) {
        return XM_DOMAIN;  ///< ±Inf 不在二项分布的定义域内
    }
    if ((p < 0.0) || (p > 1.0)) {
        return XM_BAD_PARAM;  ///< p ∉ [0, 1]
    }
    if (n == 0) {
        *out = 0;
        return XM_OK;
    }
    if (p == 0.0) {
        *out = 0;
        return XM_OK;
    }
    if (p == 1.0) {
        *out = n;
        return XM_OK;
    }

    /* 对称化：用较小的成功概率 p' <= 0.5 计算，再取补 */
    const bool mirror = (p > 0.5);
    const double q = mirror ? (1.0 - p) : p;
    const double nqCount = static_cast<double>(n) * q;  ///< 期望成功次数
    int64_t k = 0;
    if (nqCount <= 500.0) {
        /* 精确路径：反演法。
         * 判据取"期望成功次数 <= 500"而非方差：pmf(0) = (1−q)^n 在 q <= 0.5 时
         * >= (0.5)^n = 2^(−2·nq) ⇒ nq <= 500 时 pmf(0) >= 2^(−1000) ≈ 9.3e−302
         * （仍是正规数，不下溢）⇒ 反演法全程无下溢。
         * 代价：反演平均要走 nq 步（nq = 500 时约 500 步 ⇒ 亚微秒/样本）。 */
        k = xm::stats::BinomialInversion(&g->bitgen, n, q);
    } else {
        /* 近似路径：正态近似（12 篇 §4.5 登记的默认路径） */
        k = xm::stats::BinomialNormal(&g->bitgen, n, q);
    }
    *out = mirror ? (n - k) : k;
    return XM_OK;
}

XmStatus XmStats_Poisson(XmStatsGenerator* g, double lambda, int64_t* out)
{
    if (!xm::stats::GeneratorOk(g) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(lambda)) {
        return XM_BAD_PARAM;  ///< 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(lambda)) {
        return XM_DOMAIN;  ///< +Inf 不是有限的泊松参数
    }
    if (lambda < 0.0) {
        return XM_BAD_PARAM;  ///< lambda < 0
    }
    if (lambda == 0.0) {
        *out = 0;
        return XM_OK;
    }
    if (lambda < 10.0) {
        *out = xm::stats::PoissonKnuth(&g->bitgen, lambda);
    } else {
        *out = xm::stats::PoissonPtrs(&g->bitgen, lambda);
    }
    return XM_OK;
}

XmStatus XmStats_Multinomial(XmStatsGenerator* g, int64_t n, const double* pvals,
                              int64_t nvals, int64_t* counts, XmErrBound* err)
{
    if (!xm::stats::GeneratorOk(g) || (counts == nullptr) || (pvals == nullptr) ||
        (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (n < 0) {
        return XM_BAD_PARAM;  ///< n < 0
    }
    if (nvals < 1) {
        return XM_BAD_PARAM;  ///< nvals < 1
    }

    double sum = 0.0;
    for (int64_t i = 0; i < nvals; ++i) {
        if (Xm_IsNaN(pvals[i]) || Xm_IsInf(pvals[i])) {
            return XM_BAD_PARAM;  ///< NaN / ±Inf 的概率
        }
        if (pvals[i] < 0.0) {
            return XM_BAD_PARAM;  ///< 任一 pvals < 0
        }
        sum += pvals[i];
    }
    if (std::fabs(sum - 1.0) > 1e-8) {
        return XM_BAD_PARAM;  ///< pvals 之和必须为 1（容差 1e-8）
    }

    /* 逐类条件二项：第 i 类的条件概率 = p_i / 剩余概率质量 */
    int64_t remaining = n;
    double remainingMass = 1.0;
    for (int64_t i = 0; i < nvals - 1; ++i) {
        int64_t k = 0;
        if (remainingMass > 0.0) {
            const double cond = pvals[i] / remainingMass;
            const XmStatus st = XmStats_Binomial(g, remaining, cond, &k);
            if (st != XM_OK) {
                return st;  ///< 失败不写出参
            }
        }
        counts[i] = k;
        remaining -= k;
        remainingMass -= pvals[i];
    }
    counts[nvals - 1] = remaining;

    /* err 只含**数值误差**（归一化频率的舍入上界），不含抽样误差 */
    double worst = 0.0;
    if (n > 0) {
        for (int64_t i = 0; i < nvals; ++i) {
            const double freq = static_cast<double>(counts[i]) / static_cast<double>(n);
            const double half = Xm_UlpHalf(freq);
            if (half > worst) {
                worst = half;
            }
        }
    }
    err->abs = worst;
    err->rel = 0.0;
    return XM_OK;
}

} /* extern "C" */
