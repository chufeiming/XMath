/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_RefDist.hpp
 *  模块:   stats（L8 随机数与统计） / internal（层内私有工具）
 *  职责:   KS 检验的内置参考分布 CDF（标准正态 / 均匀 / 指数）与 CDF 的误差界
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **正态 CDF 用 L7 的 erfc 而不是 erf**：Φ(x) 的两种写法在数值上**不等价**
 *      ——`0.5·(1 + erf(x/√2))` 在 x ≫ 0 时是 `1 − 1` 的**灾难性相消**（真值
 *      1 − 1e-17 算成 0），而 `0.5·erfc(−x/√2)` 在**两端**都稳定 ⇒ 选后者。
 *      ⇒ 这**不是**自研第二份 erf：erf / erfc 同属 L7 的误差函数族
 *      （24 篇 §3 已登记的 `Stats/ → Special/` 向下例外）。
 *
 *      **指数 CDF 的相消是已知的、有界的**：`F(x) = 1 − exp(−x)` 在 x 很小时
 *      是相消（真值 ≈ x，算出的绝对误差 ≈ u）⇒ **绝对**误差恒为 O(u)，但
 *      **相对**误差在 x → 0 时无界 ⇒ 本层把指数参考分布的**绝对**误差界如实
 *      记为 u 级，并写进 KS 统计量的误差界（KS 统计量只看**绝对**差）。
 *
 *      **均匀 CDF 是精确的**：分段常数 / 恒等 ⇒ 误差界为 0 是**如实**的
 *      （不是"用 0 冒充精确"：该 CDF 确实没有舍入）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、special/errorfunction、special/elementary、
 *          special/gamma、stats/test
 *  导出:   xm::stats::RefDistCdf
 *  不变量: ① RefDistCdf 只对内置的三种参考分布有定义（其它取值 ⇒ XM_DOMAIN）；
 *          ② 返回的 CDF 值恒在 [0,1] 内
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（W13-L8c：L8 统计检验的参考分布 CDF）
 *============================================================================*/
#ifndef XMATH_STATS_INTERNAL_XMI_REFDIST_H
#define XMATH_STATS_INTERNAL_XMI_REFDIST_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/Elementary.h"
#include "XMath/Special/ErrorFunction.h"
#include "XMath/Stats/Test.h"

#include <cmath>

namespace xm {
namespace stats {

/// 内置参考分布的 CDF
/// @param[in]  dist  参考分布（三选一）
/// @param[in]  x     自变量（有限）
/// @param[out] out   CDF 值（失败时不写）
/// @param[out] errAbs CDF 的**绝对**误差上界（失败时不写）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_OK        求值成功。
/// @retval XM_BAD_PARAM dist 不是内置的三种之一。
/// @retval XM_NUMERIC   参考 CDF 的求值产生非有限结果。
inline XmStatus RefDistCdf(XmStatsRefDist dist, double x, double* out, double* errAbs)
{
    if ((out == nullptr) || (errAbs == nullptr)) {
        return XM_BAD_PARAM;
    }
    const double u = 1.1102230246251565404236316680908203125e-16;
    switch (dist) {
    case XM_REFDIST_NORMAL: {
        /* Φ(x) = 0.5·erfc(−x/√2)：用 erfc ⇒ 两端都无相消 */
        const double arg = -x * 0.70710678118654752440;
        double e = 0.0;
        XmErrBound eb = XmErrBound_Abs(0.0);
        if (XmSpecial_Erfc(arg, &e, &eb) != XM_OK) {
            return XM_NUMERIC;
        }
        const double v = 0.5 * e;
        if (!Xm_IsFinite(v)) {
            return XM_NUMERIC;
        }
        /* erfc 的自报界按 D-22 取宽松者，再叠加 0.5·|erfc| 与乘 0.5 的舍入 */
        const double ebEff = (eb.abs > eb.rel * std::fabs(e)) ? eb.abs : eb.rel * std::fabs(e);
        *out = v;
        *errAbs = (0.5 * ebEff) + (u * std::fabs(v));
        return XM_OK;
    }
    case XM_REFDIST_UNIFORM: {
        double v = 0.0;
        if (x >= 1.0) {
            v = 1.0;
        } else if (x > 0.0) {
            v = x;
        }
        *out = v;
        *errAbs = 0.0;  ///< 分段常数 / 恒等 ⇒ 精确
        return XM_OK;
    }
    case XM_REFDIST_EXPONENTIAL: {
        if (x < 0.0) {
            *out = 0.0;
            *errAbs = 0.0;  ///< 支撑之外 ⇒ 精确的 0
            return XM_OK;
        }
        double e = 0.0;
        XmErrBound eb = XmErrBound_Abs(0.0);
        if (XmSpecial_Exp(-x, &e, &eb) != XM_OK) {
            return XM_NUMERIC;
        }
        const double v = 1.0 - e;
        if (!Xm_IsFinite(v)) {
            return XM_NUMERIC;
        }
        const double ebEff = (eb.abs > eb.rel * std::fabs(e)) ? eb.abs : eb.rel * std::fabs(e);
        /* `1 − e` 的相消：绝对误差以 u 级计（相对误差在 x → 0 时无界） */
        *out = v;
        *errAbs = ebEff + (u * std::fabs(v)) + u;
        return XM_OK;
    }
    default:
        return XM_BAD_PARAM;  ///< 越界的枚举取值（21 篇 §3.2 的构造手法见测试套件）
    }
}

} /* namespace stats */
} /* namespace xm */

#endif /* XMATH_STATS_INTERNAL_XMI_REFDIST_H */
