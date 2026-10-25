/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Gamma.cpp
 *  模块:   special（L7 特殊函数） / gamma（Γ 族）
 *  职责:   Γ(x) 的 f32 与 f64 两档实现（同一模板实例化）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **Γ 不是"exp(lgamma)"那么简单**：若先取 lgamma 的 double 结果再取指数，
 *      大参数处会把 lgamma 自身的末位误差**指数放大**（lgamma(170) ≈ 700 ⇒
 *      末位 1e-13 的绝对误差在指数里放大成 1e-13 的相对误差 ⇒ 几百个 ulp）。
 *      ⇒ 本实现全程在 DD 里走：log|Γ| 保持 DD 精度，再由**带二进制缩放**的
 *      exp 核（2^k · exp(r)，r = L − k·ln2）求出 ⇒ Γ 的相对误差只来自 DD 舍入
 *      （约 1e-30），与参数大小无关。
 *
 *      **符号来自反射公式**：x < 0 时 Γ(x) = π/(sin(πx)·Γ(1−x))，而 Γ(1−x) > 0
 *      ⇒ Γ(x) 的符号就是 sign(sin(πx))（x ∈ (−1,0) 为负、(−2,−1) 为正）。
 *
 *      **精确路径**：n <= 19 时 (n−1)! < 2^53 可被 double 精确表示 ⇒ 走精确
 *      阶乘路径，误差界为 0（真精确，不是"算得很准"）；20 <= n <= 22 时阶乘已
 *      超出 53 位，DD 仍能精确表示它 ⇒ 结果是**正确舍入**值。
 *------------------------------------------------------------------------------
 *  依赖:   special/gamma/internal（Γ 族内核）、special/elementary/internal（DD 算术）、
 *          core/precision、core/status
 *  导出:   XmSpecial_Gamma、XmSpecial_GammaF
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
using xm::special::ddFactorial;
using xm::special::ddLGammaAny;
using xm::special::ErrBoundRounded;
using xm::special::ErrBoundRoundedFloat;
using xm::special::ExpKernelDd;

/// double 的单位舍入（u = 2^-53）
constexpr double kUnitRoundoff = 1.11022302462515654e-16;

/// Γ 的绝对误差界中的舍入放大系数（DD 舍入 + 末位舍入的合计上界）
constexpr double kRoundingSlack = 8.0;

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

/// 把 DD 结果舍入到目标档（f32 单次舍入 / f64 单次舍入）
/// @return false 表示该档溢出（调用方判 XM_NUMERIC）
template <class T>
bool RoundGammaToTier(Dd approx, T* value)
{
    if constexpr (std::is_same_v<T, float>) {
        const float f = DdToFloat(approx);
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return false;
        }
        *value = f;
    } else {
        const double d = DdToDouble(approx);
        if (!Xm_IsFinite(d)) {
            return false;
        }
        *value = d;
    }
    return true;
}

/// Γ 的公共模板（f32 / f64 同源）
template <class T>
XmStatus GammaImpl(T x, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const double xd = static_cast<double>(x);
    if (Xm_IsNaN(xd)) {
        return XM_BAD_PARAM;  // 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(xd)) {
        /* Γ(+inf) 无有限值（溢出）；Γ(−inf) 无定义（值域外） */
        return (xd > 0.0) ? XM_NUMERIC : XM_DOMAIN;
    }
    if ((xd <= 0.0) && IsIntegral(xd)) {
        return XM_DOMAIN;  // Γ 的极点：值不存在，不返回 ±inf 冒充结果
    }

    /* 精确阶乘路径：Γ(n) = (n−1)!，n <= 22 时阶乘在 DD 里可精确表示 */
    if ((xd >= 1.0) && (xd <= 22.0) && IsIntegral(xd)) {
        const int n = static_cast<int>(xd);
        const Dd fact = ddFactorial(n - 1);
        T v = 0;
        if (!RoundGammaToTier<T>(fact, &v)) {
            return XM_NUMERIC;
        }
        *value = v;
        if constexpr (std::is_same_v<T, float>) {
            /* f32 档的"真精确"门槛是 **24 位**而不是 53 位：10! = 3628800 < 2^24
             * 可被 float 精确表示，11! = 39916800 > 2^24 ⇒ n <= 11 才真精确；
             * n >= 12 的结果是**正确舍入**值（误差 <= 0.5·ulp32）。
             * ⚠ 旧版对 f32 档也填 {0, 0} ⇒ 那是用 0 冒充"精确"（03 篇 §3.1：
             * "上界为 0 的充要条件是可判定为精确"）。 */
            if (n <= 11) {
                err->abs = 0.0;
                err->rel = 0.0;
            } else {
                *err = ErrBoundRoundedFloat(v);
            }
        } else {
            if (n <= 19) {
                /* (n−1)! <= 18! < 2^53 ⇒ double 精确表示 ⇒ 真精确 */
                err->abs = 0.0;
                err->rel = 0.0;
            } else {
                /* 阶乘已超 53 位：DD 精确 ⇒ 结果是正确舍入值 */
                *err = ErrBoundRounded(static_cast<double>(v));
            }
        }
        return XM_OK;
    }

    int sign = 1;
    double amp = 1.0;
    const Dd l = ddLGammaAny(xd, &sign, &amp);
    if (!Xm_IsFinite(l.hi) || !Xm_IsFinite(l.lo)) {
        return XM_NUMERIC;  // 中间量溢出（|x| 极大）
    }
    const Dd g = ExpKernelDd(l);
    T v = 0;
    if (!RoundGammaToTier<T>(g, &v)) {
        return XM_NUMERIC;  // 结果溢出
    }
    if (sign < 0) {
        v = -v;  // 符号来自 sin(πx)（x < 0 时的反射公式）
    }
    *value = v;

    /* 误差界按条件数放大：|ΔΓ| <= |Γ|·(|ψ(x)|·|x|·u + 8u)
     * 极点邻域 |ψ(x)| ≈ 1/|x+n| ⇒ 界如实变宽（11 篇 §4.3 的 E2 放大暴露） */
    const double absVal = std::fabs(static_cast<double>(v));
    const double cond = std::fabs(xd) * kUnitRoundoff * amp;
    err->abs = absVal * (cond + kRoundingSlack * kUnitRoundoff);
    err->rel = kRoundingSlack * kUnitRoundoff;
    if constexpr (std::is_same_v<T, float>) {
        /* f32 档的**末位舍入**必须显式计入：rel 分量是 f64 口径的 8u，对 f32 值
         * 而言比 0.5·ulp32 小约 2^24 倍 ⇒ 不补这一项，有效上界（D-22 的
         * max(abs, rel·|value|)）会**小于实际误差** ⇒ f32 档的自报界不成立。
         * ⚠ f64 档不需要这一项：rel = 8u 对 f64 值给出的 8u·|value| 已是
         * 0.5·ulp64(value) 的 8 倍 ⇒ 末位舍入已被 rel 项覆盖。 */
        err->abs += xm::special::UlpSizeFloat(v) * 0.5;
    }
    return XM_OK;
}

} /* namespace */

extern "C" {

XmStatus XmSpecial_Gamma(double x, double* value, XmErrBound* err)
{
    return GammaImpl<double>(x, value, err);
}

XmStatus XmSpecial_GammaF(float x, float* value, XmErrBound* err)
{
    return GammaImpl<float>(x, value, err);
}

} /* extern "C" */
