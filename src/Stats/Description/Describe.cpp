/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Describe.cpp
 *  模块:   stats（L8 随机数与统计） / description（描述统计）
 *  职责:   `XmStats_Describe`：均值 / 无偏方差 / 标准差 / 样本偏度 / 超额峰度 / 极值
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **两遍算法 + 补偿求和**（12 篇 §4.7）：第一遍求均值与极值，第二遍用离差
 *      求中心矩。选二遍而非 Welford 的理由是**便于给出误差界**：Welford 的递推
 *      把"中心"与"平方和"耦合在一个状态里，误差界的推导要另走一套推导链。
 *
 *      **求和顺序 = 输入顺序，串行**（03 篇 §8 范式 7）：均值 / 三阶矩 / 四阶矩
 *      全部走**补偿求和（Neumaier）** ⇒ 同一输入两次调用**逐位相同**
 *      （03 篇 §6 的位级可复现承诺）；**禁并行归约**（并行归约的结果依赖线程
 *      调度 ⇒ 破坏位级可复现）。
 *
 *      **误差界只含数值误差（E1 舍入），不含抽样误差**（12 篇 §4.7）：样本方差与
 *      总体方差之差是**抽样误差**——它**不是上界**，塞进 `XmErrBound` 就是把
 *      统计精度伪装成数值精度 ⇒ 本入口不报告它。
 *
 *      **零方差样本被拒绝**（XM_DOMAIN）：偏度与超额峰度在全体取值相同时是 0/0，
 *      无定义 ⇒ 本库**不用 0 冒充**（03 篇 §3.1）。判定用**位型**（全体取值的
 *      规范位型相同 ⇒ 数值全同；-0.0 与 +0.0 归一为同一值），不用浮点 `==`。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、stats/descriptive、
 *          stats/internal/xmi_sum
 *  导出:   XmStats_Describe
 *  不变量: ① 失败路径不写任何出参（22 篇 §3.1）；
 *          ② 同一输入两次调用逐位相同（本入口不含随机成分）；
 *          ③ `err` 的两个分量恒非负，且至少一个有限（03 篇 §3.1）
 *  线程:   immutable（纯函数，无状态；不触碰调用方的数组）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（W13-L8c：L8 描述统计的汇总入口）
 *============================================================================*/
#include "XMath/Stats/Descriptive.h"

#include "Stats/Internal/XmI_Sum.hpp"

#include <bit>
#include <cmath>
#include <cstdint>

namespace xm {
namespace stats {
namespace {

/// 取值的"规范位型"（-0.0 与 +0.0 归一为同一值）
/// @param[in] v 实数（须为有限值）
/// @return 规范位型
uint64_t CanonicalBits(double v)
{
    const uint64_t u = std::bit_cast<uint64_t>(v);
    return (u == 0x8000000000000000ULL) ? 0ULL : u;
}

/// 是否为"精确的 +0.0"（按位型判定，不用浮点 `==`）
/// @param[in] v 实数
/// @return 真 iff v 的位型恰为 +0.0
bool IsExactZero(double v)
{
    return std::bit_cast<uint64_t>(v) == 0ULL;
}

} /* namespace */
} /* namespace stats */
} /* namespace xm */

extern "C" {

XmStatus XmStats_Describe(const XmStatsSampleView* sample, XmStatsSummary* out, XmErrBound* err)
{
    if ((sample == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (sample->structSize != static_cast<uint32_t>(sizeof(XmStatsSampleView))) {
        return XM_BAD_PARAM;  ///< 23 篇 §4 第 4 条：版本不匹配
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmStatsSummary))) {
        return XM_BAD_PARAM;  ///< 同上
    }
    const int64_t n = sample->count;
    if ((n <= 0) || (sample->values == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (n < 4) {
        return XM_DOMAIN;  ///< 样本偏度需 n >= 3、超额峰度需 n >= 4 ⇒ 取两者最大值
    }

    const double* x = sample->values;
    const double dn = static_cast<double>(n);
    const double dn1 = static_cast<double>(n - 1);
    const double dn2 = static_cast<double>(n - 2);
    const double dn3 = static_cast<double>(n - 3);
    const double dn4 = static_cast<double>(n + 1);
    const double u = xm::stats::UnitRoundoff;

    /* ── 第一遍：NaN / ±Inf 守卫、极值、全同值判定、均值 ───────────────────── */
    xm::stats::CompensatedSum sum;
    xm::stats::CompensatedSum sumAbs;
    double vmin = x[0];
    double vmax = x[0];
    const uint64_t firstBits = xm::stats::CanonicalBits(x[0]);
    bool allEqual = true;
    for (int64_t i = 0; i < n; ++i) {
        const double v = x[i];
        if (Xm_IsNaN(v)) {
            return XM_BAD_PARAM;  ///< 03 篇 §5.1：NaN 入参是坏参数
        }
        if (Xm_IsInf(v)) {
            return XM_DOMAIN;  ///< ±Inf 使中心矩无定义
        }
        sum.Add(v);
        sumAbs.Add(std::fabs(v));
        if (v < vmin) {
            vmin = v;
        }
        if (v > vmax) {
            vmax = v;
        }
        if (xm::stats::CanonicalBits(v) != firstBits) {
            allEqual = false;
        }
    }
    if (allEqual) {
        return XM_DOMAIN;  ///< 零方差 ⇒ 偏度与超额峰度无定义（0/0），不冒充 0
    }

    const double mean = sum.Total() / dn;

    /* ── 第二遍：离差与中心矩 ─────────────────────────────────────────────── */
    xm::stats::CompensatedSum q2;
    xm::stats::CompensatedSum q3;
    xm::stats::CompensatedSum q4;
    for (int64_t i = 0; i < n; ++i) {
        const double dv = x[i] - mean;
        const double dv2 = dv * dv;
        q2.Add(dv2);
        q3.Add(dv2 * dv);
        q4.Add(dv2 * dv2);
    }
    const double m2 = q2.Total() / dn;
    const double m3 = q3.Total() / dn;
    const double m4 = q4.Total() / dn;
    if (xm::stats::IsExactZero(m2)) {
        return XM_NUMERIC;  ///< 离差平方下溢 ⇒ 中心矩在 f64 下退化
    }

    const double variance = q2.Total() / dn1;
    const double stddev = std::sqrt(variance);
    const double m2sqrt = std::sqrt(m2);
    /* 样本偏度的**样本校正因子** √(n(n−1))/(n−2)（头文件的契约；与 Excel 的
     * SKEW 同款）⇒ 未乘该因子的 g1 是**有偏**的样本偏度。 */
    const double skewFactor = std::sqrt(dn * dn1) / dn2;
    const double g1raw = m3 / (m2 * m2sqrt);
    const double g1 = skewFactor * g1raw;
    const double kg2 = dn1 / (dn2 * dn3);
    const double g2 = kg2 * ((dn4 * (m4 / (m2 * m2))) - (3.0 * dn1));

    /* ── 误差界（只含数值误差 E1；抽样误差不在界内） ──────────────────────── */
    const double gc = xm::stats::GammaComp(dn);
    const double sabs = sumAbs.Total();
    const double epsM = (gc + u) * sabs / dn;

    /* 中心矩的均值误差传播：离差 d_i = e_i − δ，Σe_i = 0 ⇒
     *   m2 = m2* + δ²，m3 = m3* − 3δ·m2* − δ³，m4 = m4* − 4δ·m3* + 6δ²·m2* − δ⁴
     * ⇒ 一阶交叉项**精确抵消**，只剩二次项。 */
    const double dM2 = (gc + 2.0 * u) * m2 + (epsM * epsM);
    const double dM3 = ((gc + 3.0 * u) * std::fabs(m3)) + (3.0 * epsM * m2)
                       + (epsM * epsM * epsM);
    const double dM4 = ((gc + 4.0 * u) * std::fabs(m4)) + (4.0 * epsM * std::fabs(m3))
                       + (6.0 * epsM * epsM * m2) + (epsM * epsM * epsM * epsM);

    const double epsV = ((gc + 6.0 * u) * variance) + (dn * epsM * epsM / dn1);
    const double epsS = (epsV / (2.0 * stddev)) + (u * stddev);
    const double ag1 = std::fabs(g1);
    const double ag1raw = std::fabs(g1raw);
    /* G1 = 因子·g1raw ⇒ 误差随因子放大；因子自身的舍入另计 2u·|G1| */
    const double epsG1 = (skewFactor * ((dM3 / (m2 * m2sqrt)) + (1.5 * ag1raw * dM2 / m2)))
                         + (2.0 * u * ag1);
    const double epsG2 = kg2 * dn4 * ((dM4 / (m2 * m2)) + (2.0 * m4 * dM2 / (m2 * m2 * m2)));

    XmErrBound bound;
    bound.abs = epsM;
    if (epsV > bound.abs) {
        bound.abs = epsV;
    }
    if (epsS > bound.abs) {
        bound.abs = epsS;
    }
    if (epsG1 > bound.abs) {
        bound.abs = epsG1;
    }
    if (epsG2 > bound.abs) {
        bound.abs = epsG2;
    }
    bound.rel = 0.0;  ///< 汇总取"各分量绝对上界的最大值"⇒ 相对分量为 0 即已足够

    /* ── 一次写满（事务性：此前不做任何写出参） ───────────────────────────── */
    out->count = n;
    out->mean = mean;
    out->variance = variance;
    out->stddev = stddev;
    out->skewness = g1;
    out->kurtosis = g2;
    out->min = vmin;
    out->max = vmax;
    for (int i = 0; i < 8; ++i) {
        out->reserved[i] = 0U;
    }
    *err = bound;
    return XM_OK;
}

} /* extern "C" */
