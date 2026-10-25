/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   LGamma.cpp
 *  模块:   special（L7 特殊函数） / gamma（Γ 族）
 *  职责:   log|Γ(x)| 的 f32 与 f64 两档实现（同一模板实例化）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **`lgamma` 是一等 API**（11 篇 §2.2）：Γ(171) 已超出 double 的表示范围，
 *      只给 Γ 会让调用方无路可走 ⇒ 本族必须独立提供 log|Γ(x)|。
 *
 *      **三条路径**（11 篇 §4.3）：小参数（x <= 1.5）走 log Γ(1+w) 的收敛级数；
 *      中参数（1.5 < x < 8）用 Γ(x) = (x−1)Γ(x−1) 下降递推；大参数（x >= 8）走
 *      Stirling 展开 + 修正项；负半轴走反射公式 Γ(x)Γ(1−x) = π/sin(πx)。
 *
 *      **相消为什么不成问题**：下降递推里 log Γ(x−1) 与 log(x−1) 逐项相消，
 *      但**两者的中间量都在 DD 里**（106 位）⇒ 相消掉的只是低 53 位，剩下
 *      53 位仍然有效 ⇒ 结果的误差是"末位舍入"级别，而不是"丢几十位"。
 *      若把递推放在 double 里做，同样的相消会把有效数字全部丢掉。
 *
 *      **误差界的绝对项按条件数放大**：|Δ log|Γ|| <= |ψ(x)|·|Δx|，极点邻域
 *      |ψ(x)| ≈ 1/|x+n| ⇒ 绝对项如实变宽（11 篇 §4.3）。
 *------------------------------------------------------------------------------
 *  依赖:   special/gamma/internal（Γ 族内核）、special/elementary/internal（DD 算术）、
 *          core/precision、core/status
 *  导出:   XmSpecial_LGamma、XmSpecial_LGammaF
 *  不变量: ① 失败路径不写 value / err；② NaN 入参 ⇒ XM_BAD_PARAM；
 *          ③ 非正整数处 ⇒ XM_DOMAIN；④ 溢出 ⇒ XM_NUMERIC
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O701：L7 特殊函数第一批 —— Γ 族）
 *============================================================================*/
#include "XMath/Special/Gamma.h"

#include "Special/Gamma/Internal/XmI_Gamma.hpp"

#include <cmath>
#include <type_traits>

namespace {

using xm::special::Dd;
using xm::special::DdToDouble;
using xm::special::DdToFloat;
using xm::special::UlpSizeFloat;
using xm::special::ddLGammaAny;

/// double 的单位舍入（u = 2^-53）
constexpr double kUnitRoundoff = 1.11022302462515654e-16;

/// log Γ 级数的截断余项上界（|w| <= 0.5，64 项 ⇒ <= 0.5^66/66 ≈ 2.0e-22）
/// @note 这里取 1e-20 作保守上界（比实际截断大 50 倍，仍远低于末位舍入）
constexpr double kSeriesTruncation = 1e-20;

/// 判定 x 是否为整数（仅在 |x| < 2^53 时有意义；更大的 double 必为整数）
bool IsIntegral(double x)
{
    if (!Xm_IsFinite(x)) {
        return false;
    }
    if (std::fabs(x) >= 9007199254740992.0) {  // 2^53
        return true;
    }
    return x == std::floor(x);
}

/// log|Γ| 的公共模板（f32 / f64 同源）
template <class T>
XmStatus LGammaImpl(T x, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const double xd = static_cast<double>(x);
    if (Xm_IsNaN(xd)) {
        return XM_BAD_PARAM;  // 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(xd)) {
        /* log|Γ(+inf)| 无有限值；Γ(−inf) 无定义 */
        return (xd > 0.0) ? XM_NUMERIC : XM_DOMAIN;
    }
    if ((xd <= 0.0) && IsIntegral(xd)) {
        return XM_DOMAIN;  // Γ 的极点：log|Γ| 在此无有限值
    }

    int sign = 1;
    double amp = 1.0;
    const Dd l = ddLGammaAny(xd, &sign, &amp);
    if (!Xm_IsFinite(l.hi) || !Xm_IsFinite(l.lo)) {
        return XM_NUMERIC;  // |x| 极大时 log|Γ| 溢出
    }

    T v = 0;
    if constexpr (std::is_same_v<T, float>) {
        const float f = DdToFloat(l);
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return XM_NUMERIC;
        }
        v = f;
    } else {
        const double d = DdToDouble(l);
        if (!Xm_IsFinite(d)) {
            return XM_NUMERIC;
        }
        v = d;
    }
    *value = v;

    /* 误差界：末位舍入（由 rel 项覆盖）+ 级数截断（绝对项）+ 条件数放大
     * |Δ log|Γ|| <= |ψ(x)|·|Δx|，其中 |Δx| 取自变量的机器精度尺度 |x|·u
     * ⇒ 极点邻域 |ψ(x)| ≈ 1/|x+n| ⇒ 绝对项如实变宽（11 篇 §4.3） */
    const double cond = std::fabs(xd) * kUnitRoundoff * amp;
    err->abs = kSeriesTruncation + cond;
    err->rel = 8.0 * kUnitRoundoff;
    if constexpr (std::is_same_v<T, float>) {
        /* f32 档的**末位舍入**必须显式计入：rel 分量是 f64 口径的 8u，对 f32 值
         * 而言比 0.5·ulp32 小约 2^24 倍 ⇒ 不补这一项，有效上界（D-22 的
         * max(abs, rel·|value|)）会**小于实际误差** ⇒ f32 档的自报界不成立。
         * ⚠ f64 档不需要这一项：rel = 8u 对 f64 值给出的 8u·|value| 已是
         * 0.5·ulp64(value) 的 8 倍 ⇒ 末位舍入已被 rel 项覆盖。 */
        err->abs += UlpSizeFloat(v) * 0.5;
    }
    return XM_OK;
}

} /* namespace */

extern "C" {

XmStatus XmSpecial_LGamma(double x, double* value, XmErrBound* err)
{
    return LGammaImpl<double>(x, value, err);
}

XmStatus XmSpecial_LGammaF(float x, float* value, XmErrBound* err)
{
    return LGammaImpl<float>(x, value, err);
}

} /* extern "C" */
