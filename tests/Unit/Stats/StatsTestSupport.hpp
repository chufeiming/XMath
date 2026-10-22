/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   StatsTestSupport.hpp
 *  模块:   tests/Unit/Stats（自研测试框架的 L8 支撑件）
 *  职责:   L8 测试套件共用的统计工具：解析 CDF、卡方拟合优度、样本矩与分位数
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **oracle 的独立性来自"换实现路径"**：本支撑件的正态 CDF 走 **L7 的
 *      `XmSpecial_Erf`**（另一层的独立实现），卡方 p 值走 **L7 的正则化不完全
 *      Γ `XmSpecial_GammaInc`** ⇒ 被测的 L8 Ziggurat 与参照的 L7 erf 之间
 *      **没有共享代码** ⇒ 对账不是"自己验自己"。
 *
 *      **容差的出处一律写死**：矩的容差按标准误 `σ/√n`（正态）或
 *      `√(2/n)·σ²`（方差）取 4σ 判据；分位数的容差按
 *      `√(p(1−p)/n)/φ(q)` 的 4σ 判据 ⇒ 容差是**算出来的**，不是拍的常数。
 *
 *      **卡方自由度的扣除规则**：本支撑件只处理"无拟合参数"的拟合优度 ⇒
 *      `dof = 有效箱数 − 1`（12 篇 §4.8：自由度必须正确扣除拟合参数）。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、XMath/Special/ErrorFunction.h、XMath/Special/Gamma.h
 *  导出:   xmt::stats::NormalCdf、NormalQuantile、ChiSquarePValue、GofResult、
 *          Mean、Variance、Skewness、QuantileSorted、ChiSquareGof
 *  不变量: ① NormalCdf 走 L7 的 erf（与被测实现无共享代码）；
 *          ② 每次统计量计算的求和顺序固定（输入顺序）⇒ 逐位可复现
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 测试支撑件）
 *============================================================================*/
#ifndef XMATH_TESTS_UNIT_STATS_STATSTESTSUPPORT_H
#define XMATH_TESTS_UNIT_STATS_STATSTESTSUPPORT_H

#include "XMath/Special/ErrorFunction.h"
#include "XMath/Special/Gamma.h"

#include <cmath>
#include <cstdint>
#include <vector>

namespace xmt {
namespace stats {

/// 标准正态的 CDF（走 L7 的 erf ⇒ 与被测的 L8 实现无共享代码）
/// @param[in] x 实数
/// @return Φ(x) = 0.5·(1 + erf(x/√2))
inline double NormalCdf(double x)
{
    XmErrBound err = XmErrBound_Abs(0.0);
    double e = 0.0;
    if (XmSpecial_Erf(x * 0.70710678118654752440, &e, &err) != XM_OK) {
        return 0.0;
    }
    return 0.5 * (1.0 + e);
}

/// 标准正态的分位数（对 L7 的 erf 做二分 ⇒ 不写死任何表值）
/// @param[in] p 概率（0 < p < 1）
/// @return q 使 Φ(q) = p
inline double NormalQuantile(double p)
{
    double lo = -12.0;
    double hi = 12.0;
    for (int i = 0; i < 200; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (NormalCdf(mid) < p) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

/// 卡方分布的上尾概率（走 L7 的正则化不完全 Γ ⇒ 与被测实现无共享代码）
/// @param[in] statistic 检验统计量
/// @param[in] dof       自由度（>= 1）
/// @return P(χ²_dof >= statistic)
inline double ChiSquarePValue(double statistic, int64_t dof)
{
    if ((dof < 1) || (statistic < 0.0)) {
        return 0.0;
    }
    XmErrBound err = XmErrBound_Abs(0.0);
    double p = 0.0;
    const double a = 0.5 * static_cast<double>(dof);
    const double x = 0.5 * statistic;
    if (XmSpecial_GammaInc(a, x, &p, &err) != XM_OK) {
        return 0.0;
    }
    const double upper = 1.0 - p;  ///< Q(a, x) = 1 − P(a, x)
    return (upper > 0.0) ? upper : 0.0;
}

/// 卡方拟合优度的结果
struct GofResult {
    double statistic;  ///< χ² 统计量
    int64_t dof;       ///< 自由度（有效箱数 − 1 − 拟合参数数）
    double pValue;     ///< 上尾概率（**不是**误差界）
    int64_t bins;      ///< 参与的箱数（期望频数 >= 5）
};

/// 卡方拟合优度检验（无拟合参数 ⇒ dof = 有效箱数 − 1）
/// @param[in] obs  各箱观测计数
/// @param[in] prob 各箱理论概率（和为 1）
/// @param[in] n    总样本数
inline GofResult ChiSquareGof(const std::vector<int64_t>& obs,
                              const std::vector<double>& prob, int64_t n)
{
    GofResult r;
    r.statistic = 0.0;
    r.dof = 0;
    r.pValue = 0.0;
    r.bins = 0;
    double stat = 0.0;
    int64_t used = 0;
    for (size_t i = 0; i < obs.size(); ++i) {
        const double expected = static_cast<double>(n) * prob[i];
        if (expected < 5.0) {
            continue;  ///< 期望频数不足的箱不参与（12 篇 §4.8 的域纪律）
        }
        const double diff = static_cast<double>(obs[i]) - expected;
        stat += diff * diff / expected;
        ++used;
    }
    r.statistic = stat;
    r.bins = used;
    r.dof = (used > 1) ? (used - 1) : 0;
    r.pValue = (r.dof >= 1) ? ChiSquarePValue(stat, r.dof) : 0.0;
    return r;
}

/// 样本均值（求和顺序 = 输入顺序 ⇒ 逐位可复现）
inline double Mean(const std::vector<double>& x)
{
    if (x.empty()) {
        return 0.0;
    }
    double s = 0.0;
    for (size_t i = 0; i < x.size(); ++i) {
        s += x[i];
    }
    return s / static_cast<double>(x.size());
}

/// 样本方差（无偏，分母 n−1）
inline double Variance(const std::vector<double>& x)
{
    if (x.size() < 2U) {
        return 0.0;
    }
    const double m = Mean(x);
    double s = 0.0;
    for (size_t i = 0; i < x.size(); ++i) {
        const double d = x[i] - m;
        s += d * d;
    }
    return s / static_cast<double>(x.size() - 1U);
}

/// 样本偏度（样本校正：G1 = m3 / m2^{3/2}·√(n(n−1))/(n−2)）
inline double Skewness(const std::vector<double>& x)
{
    const size_t n = x.size();
    if (n < 3U) {
        return 0.0;
    }
    const double m = Mean(x);
    double m2 = 0.0;
    double m3 = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double d = x[i] - m;
        m2 += d * d;
        m3 += d * d * d;
    }
    m2 /= static_cast<double>(n);
    m3 /= static_cast<double>(n);
    if (m2 <= 0.0) {
        return 0.0;
    }
    const double g1 = m3 / (m2 * std::sqrt(m2));
    const double nn = static_cast<double>(n);
    return g1 * std::sqrt(nn * (nn - 1.0)) / (nn - 2.0);
}

/// 已排序数组的分位数（类型 7 线性插值；插值方式必须写进文档，见 12 篇 §4.7）
/// @param[in] sorted 已升序排序的样本
/// @param[in] q     分位（0 <= q <= 1）
inline double QuantileSorted(const std::vector<double>& sorted, double q)
{
    const size_t n = sorted.size();
    if (n == 0U) {
        return 0.0;
    }
    if (n == 1U) {
        return sorted[0];
    }
    const double pos = q * static_cast<double>(n - 1U);
    const double fl = std::floor(pos);
    const size_t lo = static_cast<size_t>(fl);
    if (lo >= (n - 1U)) {
        return sorted[n - 1U];
    }
    const double frac = pos - fl;
    return sorted[lo] + frac * (sorted[lo + 1U] - sorted[lo]);
}

} /* namespace stats */
} /* namespace xmt */

#endif /* XMATH_TESTS_UNIT_STATS_STATSTESTSUPPORT_H */
