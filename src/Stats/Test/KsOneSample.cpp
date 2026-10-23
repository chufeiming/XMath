/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   KsOneSample.cpp
 *  模块:   stats（L8 随机数与统计） / test（统计检验）
 *  职责:   `XmStats_KsOneSample`：单样本 Kolmogorov–Smirnov 检验
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **统计量用双侧的标准形式**：`D = max(D⁺, D⁻)`，其中
 *      `D⁺ = max_i (i/n − F(x_(i)))`、`D⁻ = max_i (F(x_(i)) − (i−1)/n)`，
 *      `x_(i)` 是升序样本 ⇒ 只取 `|F_n(x_i) − F(x_i)|` 的写法在样本点处**漏掉
 *      跳变左侧**的那一半 ⇒ 会把统计量算小 ⇒ p 值偏大 ⇒ 检验变钝。
 *
 *      **p 值用 Kolmogorov 分布的渐近级数**（**不是** Γ / erf ⇒ 不与 L7 冲突）：
 *      `p = 2·Σ_{k≥1} (−1)^{k−1}·exp(−2k²λ²)`，`λ = (√n + 0.12 + 0.11/√n)·D`
 *      （Stephens 小样本修正）。级数的项**单调递减** ⇒ 截断误差 <= 第一个被舍
 *      掉的项 ⇒ 提前退出是**有界**的（不是"差不多就行"）。
 *
 *      **参考分布的 CDF 走 L7 的 erfc / exp**（`XmI_RefDist.hpp`）⇒ 本层**不
 *      自研第二份 erf**（00 篇 §3.2）。
 *
 *      **排序在内部副本上做**：调用方的数组是**只读**的 ⇒ 本入口不修改它。
 *
 *      **排序副本的长度由调用方给定 ⇒ 无可证上界 ⇒ 只能走 ③**（28 篇 D-45）：
 *      副本长度 = 样本长度 = **调用方控制** ⇒ 路线 ①「有界分配」（收窄公共面上界）
 *      在语义上不可能（收窄样本长度上限就是收窄本层的功能面）⇒ 改走 Core 的分配
 *      原语 `XmMem_Alloc` 并**显式判 NULL** ⇒ 分配失败返回 `XM_OOM` 且**不写任何
 *      出参**（22 篇 §3.1）⇒ 而不是让进程终止（`std::vector` + `-fno-exceptions`
 *      ⇒ `std::terminate`）。缓冲由 `Stats/Internal/XmI_SampleBuf.hpp` 持有。
 *      ⇒ 本层的逐处归类、实测读数与未覆盖范围见 12 篇 §7.11。
 *
 *      **小样本 ⇒ 判定不充分**：KS 的渐近 p 值在小样本下不可靠（12 篇 §4.8）⇒
 *      `count < 20` 时给 `XM_CERT_INCONCLUSIVE` 且**不给决策**（而不是拿一个
 *      不可信的 p 值去拒绝或不拒绝）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、core/mem、stats/test、
 *          stats/internal/xmi_sum、stats/internal/xmi_refdist、
 *          stats/internal/xmi_samplebuf
 *  导出:   XmStats_KsOneSample
 *  不变量: ① 失败路径不写任何出参（22 篇 §3.1）；
 *          ② 同一输入两次调用逐位相同；③ pValue ∈ [0,1]；dof >= 1
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（W13-L8c：L8 统计检验的单样本 KS）
 *      2026-10-23  rev2  **排序副本改走 Core 的分配原语**（28 篇 D-45 ③）：原实现用
 *                        `std::vector` ⇒ 分配失败走 `std::terminate`（进程终止）；
 *                        改用 `XmMem_Alloc` 并显式判 NULL ⇒ 分配失败返回 `XM_OOM`
 *                        且不写出参。**计算路径与读数不变**（同一排序、同一比较器、
 *                        同一统计量与 p 值公式）⇒ 逐位相同。
 *============================================================================*/
#include "XMath/Stats/Test.h"

#include "Stats/Internal/XmI_RefDist.hpp"
#include "Stats/Internal/XmI_SampleBuf.hpp"
#include "Stats/Internal/XmI_Sum.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>

namespace xm {
namespace stats {
namespace {

/// IEEE-754 位型的全序比较（`-0.0 < +0.0`；NaN 已被入口拦掉）
bool TotalLess(double a, double b)
{
    const uint64_t ua = std::bit_cast<uint64_t>(a);
    const uint64_t ub = std::bit_cast<uint64_t>(b);
    const uint64_t ka = ((ua & 0x8000000000000000ULL) != 0ULL) ? ~ua
                                                                 : (ua | 0x8000000000000000ULL);
    const uint64_t kb = ((ub & 0x8000000000000000ULL) != 0ULL) ? ~ub
                                                                 : (ub | 0x8000000000000000ULL);
    return ka < kb;
}

/// Kolmogorov 分布的上尾概率（渐近级数）
/// @param[in] lambda 标准化统计量（>= 0）
/// @return `2·Σ_{k≥1} (−1)^{k−1}·exp(−2k²λ²)`，截断到 [0,1]
double KolmogorovUpperTail(double lambda)
{
    if (!(lambda > 0.0)) {
        return 1.0;  ///< D = 0 ⇒ 分布完全一致 ⇒ p = 1
    }
    const double l2 = 2.0 * lambda * lambda;
    xm::stats::CompensatedSum sum;
    for (int k = 1; k <= 10000; ++k) {
        const double kd = static_cast<double>(k);
        const double term = std::exp(-l2 * kd * kd);
        if (!(term > 1.0e-18)) {
            break;  ///< 截断误差 <= 第一个被舍掉的项（交错级数单调递减）
        }
        sum.Add(((k % 2) == 1) ? term : -term);
    }
    double p = 2.0 * sum.Total();
    if (!(p >= 0.0)) {
        p = 0.0;
    }
    if (p > 1.0) {
        p = 1.0;
    }
    return p;
}

} /* namespace */
} /* namespace stats */
} /* namespace xm */

extern "C" {

XmStatus XmStats_KsOneSample(const XmStatsKsSpec* spec, XmStatsTestResult* out, XmErrBound* err,
                             XmCert* cert)
{
    if ((spec == nullptr) || (out == nullptr) || (err == nullptr) || (cert == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (spec->structSize != static_cast<uint32_t>(sizeof(XmStatsKsSpec))) {
        return XM_BAD_PARAM;  ///< 23 篇 §4 第 4 条：版本不匹配
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmStatsTestResult))) {
        return XM_BAD_PARAM;  ///< 同上
    }
    const int64_t n = spec->count;
    if ((n <= 0) || (spec->values == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(spec->alpha) || !(spec->alpha > 0.0) || !(spec->alpha < 1.0)) {
        return XM_BAD_PARAM;
    }
    if (n < 5) {
        return XM_DOMAIN;  ///< 12 篇 §4.8：样本量不足 ⇒ 不给不可信的 p 值
    }
    /* NOTE: 参考分布的**读点提到条件分支之外**（无条件读一次）—— 不是语义需要，
     * 而是为了让"该字段被无条件消费"这件事在**静态判据**里可见（该字段原先只在
     * 分支条件里被读到 ⇒ 判据判为"读点不足以判定"）。取值与判读时机均不变。 */
    const XmStatsRefDist refDist = spec->refDist;

    /* ── 内部副本 + 升序排序（调用方的数组只读） ─────────────────────────── */
    /* 副本长度 = 样本长度 = 调用方控制 ⇒ 无可证上界 ⇒ 走 ③：经 Core 的分配原语
     * 申请并显式判 NULL ⇒ 分配失败返回 XM_OOM（失败不写任何出参，22 篇 §3.1）。 */
    xm::stats::SampleBuf buf;
    const XmStatus allocStatus = buf.Alloc(n);
    if (!XM_SUCCEEDED(allocStatus)) {
        return allocStatus;  ///< XM_OOM：分配失败（或申请量不可表示）
    }
    double* v = buf.Data();
    for (int64_t i = 0; i < n; ++i) {
        const double t = spec->values[i];
        if (Xm_IsNaN(t)) {
            return XM_BAD_PARAM;
        }
        if (Xm_IsInf(t)) {
            return XM_DOMAIN;
        }
        v[i] = t;
    }
    std::sort(v, v + static_cast<size_t>(n), xm::stats::TotalLess);

    /* ── 双侧 KS 统计量 ───────────────────────────────────────────────────── */
    const double dn = static_cast<double>(n);
    double dp = 0.0;
    double dm = 0.0;
    double cdfErrMax = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        double f = 0.0;
        double ferr = 0.0;
        if (xm::stats::RefDistCdf(refDist, v[static_cast<size_t>(i)], &f, &ferr) != XM_OK) {
            return XM_DOMAIN;  ///< 参考分布不支持（RefDistCdf 的越界枚举）
        }
        if (ferr > cdfErrMax) {
            cdfErrMax = ferr;
        }
        const double fn = static_cast<double>(i + 1) / dn;
        const double fnPrev = static_cast<double>(i) / dn;
        const double a = fn - f;
        const double b = f - fnPrev;
        if (a > dp) {
            dp = a;
        }
        if (b > dm) {
            dm = b;
        }
    }
    const double statistic = (dp > dm) ? dp : dm;
    if (!Xm_IsFinite(statistic)) {
        return XM_NUMERIC;
    }

    /* ── p 值：Kolmogorov 渐近级数（Stephens 修正） ─────────────────────── */
    const double sqrtN = std::sqrt(dn);
    const double lambda = (sqrtN + 0.12 + (0.11 / sqrtN)) * statistic;
    const double pValue = xm::stats::KolmogorovUpperTail(lambda);

    /* ── 误差界：经验 CDF 的 `i/n` 舍入 + 参考 CDF 的自报界 ─────────────── */
    const double u = xm::stats::UnitRoundoff;
    XmErrBound bound;
    bound.abs = cdfErrMax + (2.0 * u);
    bound.rel = 2.0 * u;

    /* ── 可判定性：小样本下渐近 p 值不可靠 ⇒ 判定不充分 ─────────────────── */
    XmCert level = XM_CERT_UNVERIFIED;
    if (n < 20) {
        level = XM_CERT_INCONCLUSIVE;
    }
    const bool reject = (level != XM_CERT_INCONCLUSIVE) && (pValue < spec->alpha);

    out->statistic = statistic;
    out->pValue = pValue;
    out->dof = 1;  ///< 单样本 KS 的渐近分布**无参数** ⇒ 自由度记 1
    out->rejected = reject ? 1U : 0U;
    for (int i = 0; i < 7; ++i) {
        out->reserved[i] = 0U;
    }
    *err = bound;
    *cert = level;
    return XM_OK;
}

} /* extern "C" */
