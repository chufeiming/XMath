/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   GammaInc.cpp
 *  模块:   special（L7 特殊函数） / gamma（Γ 族）
 *  职责:   正则化下不完全 Γ 函数 P(a,x) 的 f32 与 f64 两档实现（同一模板实例化）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **两条路径与切换点**（11 篇 §3 的"级数 / 连分数"）：x < a+1 走级数
 *      P(a,x) = exp(−x + a·ln x − lgamma(a+1))·Σ x^n/((a+1)(a+2)···(a+n))；
 *      x >= a+1 走连分数（modified Lentz）求 Q(a,x)，再由 P = 1 − Q 得到。
 *      切换点 a+1 正是级数比值 x/(a+n+1) 越过 1 的地方 ⇒ 两条路径都收敛。
 *
 *      **为什么级数路径不写成"exp(−x)·x^a·Σ"**：x^a 在 a 大、x 小时会与
 *      exp(−x) 各自溢出/下溢（exp(−1000) 下溢、x^1000 溢出）⇒ 必须把三个
 *      因子合成**一个指数**再取 exp：exp(−x + a·ln x − lgamma(a+1))。
 *
 *      **P = 1 − Q 的相消是安全的**：连分数路径下 Q <= 0.5 ⇒ 1 − Q 的**绝对**
 *      误差等于 Q 的绝对误差，相对误差只被 1/(1−Q) <= 2 放大 ⇒ 无灾难性相消。
 *
 *      **误差界给真上界**：级数路径的截断余项按"末项 × 比值/(1−比值)"给出；
 *      连分数路径给收敛残差 + 迭代累积项。
 *------------------------------------------------------------------------------
 *  依赖:   special/gamma/internal（Γ 族内核）、special/elementary/internal（DD 算术）、
 *          core/precision、core/status
 *  导出:   XmSpecial_GammaInc、XmSpecial_GammaIncF
 *  不变量: ① 失败路径不写 value / err；② NaN 入参 ⇒ XM_BAD_PARAM；
 *          ③ a <= 0 或 x < 0 ⇒ XM_DOMAIN；④ 结果恒在 [0, 1]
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
using xm::special::ddGammaIncCf;
using xm::special::ddGammaIncSeries;
using xm::special::ddLGammaPositive;
using xm::special::ExpKernelDd;
using xm::special::LogKernel;

/// double 的单位舍入（u = 2^-53）
constexpr double kUnitRoundoff = 1.11022302462515654e-16;

/// 误差界中的舍入放大系数
constexpr double kRoundingSlack = 8.0;

/// 不完全 Γ 的公共模板（f32 / f64 同源）
template <class T>
XmStatus GammaIncImpl(T a, T x, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const double ad = static_cast<double>(a);
    const double xd = static_cast<double>(x);
    if (Xm_IsNaN(ad) || Xm_IsNaN(xd)) {
        return XM_BAD_PARAM;  // 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(ad) || Xm_IsInf(xd)) {
        return XM_DOMAIN;  // 无穷形状/自变量不在本函数的定义域内
    }
    if (ad <= 0.0) {
        return XM_DOMAIN;  // 正则化要求 Γ(a) 有限且为正
    }
    if (xd < 0.0) {
        return XM_DOMAIN;  // 下不完全 Γ 的自变量域是 x >= 0
    }
    if (xd == 0.0) {
        *value = 0;  // P(a,0) = 0
        err->abs = 0.0;
        err->rel = 0.0;
        return XM_OK;
    }

    Dd p{0.0, 0.0};
    double trunc = 0.0;
    if (xd < ad + 1.0) {
        /* 级数路径 */
        p = ddGammaIncSeries(ad, xd, &trunc);
    } else {
        /* 连分数路径：先求 Q(a,x) = exp(−x + a·ln x − lgamma(a))·h，再取 P = 1 − Q */
        int iterations = 0;
        double residual = 0.0;
        const Dd h = ddGammaIncCf(ad, xd, &iterations, &residual);
        const Dd lnx = LogKernel(xd);
        Dd e = ddSub(ddMulDouble(lnx, ad), Dd{xd, 0.0});
        e = ddSub(e, ddLGammaPositive(ad));
        const Dd q = ddMul(ExpKernelDd(e), h);
        p = ddSub(Dd{1.0, 0.0}, q);
        /* 截断界：连分数的收敛残差 + 迭代累积的 DD 舍入 */
        trunc = residual + static_cast<double>(iterations) * 1e-31;
    }
    if (!Xm_IsFinite(p.hi) || !Xm_IsFinite(p.lo)) {
        return XM_NUMERIC;
    }

    T v = 0;
    if constexpr (std::is_same_v<T, float>) {
        const float f = DdToFloat(p);
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return XM_NUMERIC;
        }
        v = f;
    } else {
        const double d = DdToDouble(p);
        if (!Xm_IsFinite(d)) {
            return XM_NUMERIC;
        }
        v = d;
    }
    *value = v;

    const double absVal = std::fabs(static_cast<double>(v));
    err->abs = absVal * (trunc + kRoundingSlack * kUnitRoundoff);
    err->rel = kRoundingSlack * kUnitRoundoff;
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

XmStatus XmSpecial_GammaInc(double a, double x, double* value, XmErrBound* err)
{
    return GammaIncImpl<double>(a, x, value, err);
}

XmStatus XmSpecial_GammaIncF(float a, float x, float* value, XmErrBound* err)
{
    return GammaIncImpl<float>(a, x, value, err);
}

} /* extern "C" */
