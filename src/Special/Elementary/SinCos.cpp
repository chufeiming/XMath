/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SinCos.cpp
 *  模块:   special（L7 特殊函数） / elementary（初等函数族）
 *  职责:   sin / cos / tan / asin / acos / atan / atan2 的 f32 与 f64 两档实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **sin / cos 走正确舍入档**：归约 q = round(x·2/π)、r = x − q·(π/2)，其中
 *      "大段相减"依赖 Sterbenz 定理保证精确、"小段修正"在 DD 里相加 ⇒ 归约误差
 *      |x|·2^-158；随后 sin/cos 用 14/16 项 Taylor 在 |r| <= π/4 上求值。
 *
 *      **tan 由 sin/cos 组合**（不另设多项式）：tan = sin/cos 的误差约为
 *      2^-52·|tan|（极点的条件数放大如实体现在误差界里）。
 *
 *      **反正弦 / 反余弦用 atan2 形式**（asin = atan2(x, √((1−x)(1+x)))）：
 *      π/2 − asin 形式在 x → 1 时相消，而 √((1−x)(1+x)) 的写法让 (1−x) 由
 *      Sterbenz 定理精确 ⇒ 端点附近不损失精度。
 *
 *      **反正切用半角归约 + atanh 级数**：t = x/(1+√(1+x²)) 把 |t| 压到
 *      0.4142 以内，级数 22 项的截断 < 3e-19。
 *------------------------------------------------------------------------------
 *  依赖:   special/elementary/internal（DD 内核）、core/precision、core/status
 *  导出:   XmSpecial_Sin/Cos/Tan/Asin/Acos/Atan/Atan2 及其 F 档
 *  不变量: ① 失败路径不写 value / err；② NaN 入参 ⇒ XM_BAD_PARAM；
 *          ③ |x| > 2^60 的 sin/cos/tan ⇒ XM_UNSUPPORTED（能力边界）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O701：L7 特殊函数第一批 —— 初等函数族）
 *============================================================================*/
#include "XMath/Special/Elementary.h"

#include "Special/Elementary/Internal/XmI_Elementary.hpp"

#include <cmath>
#include <limits>
#include <type_traits>

namespace {

using xm::special::Dd;
using xm::special::DdToDouble;
using xm::special::DdToFloat;
using xm::special::ErrBoundRounded;
using xm::special::ErrBoundUlp;
using xm::special::SinCosKernel;
using xm::special::kPi2Hi;
using xm::special::kReductionMaxArg;

/// 族级档的 ULP 倍数（tan / asin / acos / atan / atan2）
constexpr double kFamilyUlp = 4.0;

/// atan 的半角归约级数核（|t| <= 0.4142）
/// @note 交错级数必须**逐项变号**（atan t = t − t³/3 + t⁵/5 − …）
double AtanSmall(double t)
{
    const double t2 = t * t;
    double term = t;
    double sum = t;
    double sign = -1.0;
    for (int i = 1; i <= 22; ++i) {
        term = term * t2;
        sum += sign * term / static_cast<double>(2 * i + 1);
        sign = -sign;
    }
    return 2.0 * sum;
}

/// atan 的核（|x| 任意；返回 atan(x)，弧度）
double AtanKernel(double x)
{
    const double ax = std::fabs(x);
    if (ax <= 1.0) {
        /* 半角归约：tan(θ/2) = t ⇒ atan(x) = 2·atan(t)，|t| <= 0.4142 */
        return AtanSmall(x / (1.0 + std::sqrt(1.0 + x * x)));
    }
    /* |x| > 1：atan(x) = sign(x)·(π/2 − atan(1/|x|))。
     * 对 x < 0 用恒等式 atan(x) = −π/2 − atan(1/x)（atan(1/x) < 0），
     * **不是** −π/2 + atan(1/x)（那会把 |1/x| 加到 π/2 上，偏差 2e-6 量级）。 */
    const double inv = 1.0 / x;
    const double a = AtanSmall(inv / (1.0 + std::sqrt(1.0 + inv * inv)));
    if (x > 0.0) {
        return kPi2Hi - a;
    }
    return -kPi2Hi - a;
}

/// atan2 的象限处理（y、x 已排除 NaN；返回 (-π, π] 内的值）
double Atan2Kernel(double y, double x)
{
    if (x == 0.0) {
        if (y > 0.0) {
            return kPi2Hi;
        }
        if (y < 0.0) {
            return -kPi2Hi;
        }
        return 0.0;  // atan2(±0, ±0) = ±0（IEEE 754 推荐值）
    }
    const double a = AtanKernel(y / x);
    if (x > 0.0) {
        return a;
    }
    /* x < 0：象限调整要加/减 **π**（不是 π/2）：atan2 的值域是 (-π, π] */
    const double pi = 2.0 * kPi2Hi;
    return (y >= 0.0) ? (a + pi) : (a - pi);
}

/// 把内核结果舍入到目标档并给出族级误差界
template <class T>
bool RoundToTier(double d, T* value, XmErrBound* err, double ulps)
{
    if constexpr (std::is_same_v<T, float>) {
        const float f = static_cast<float>(d);
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return false;
        }
        *value = f;
        *err = xm::special::ErrBoundUlpFloat(f, ulps);
    } else {
        if (!Xm_IsFinite(d)) {
            return false;
        }
        *value = d;
        *err = ErrBoundUlp(d, ulps);
    }
    return true;
}

/// sin / cos 的公共模板
template <class T>
XmStatus SinCosImpl(double x, T* value, XmErrBound* err, bool wantSin)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (std::fabs(x) > kReductionMaxArg) {
        return XM_UNSUPPORTED;  // 大自变量归约未实现 ⇒ 明确的能力边界
    }
    Dd s;
    Dd c;
    SinCosKernel(x, &s, &c);
    const Dd r = wantSin ? s : c;
    if constexpr (std::is_same_v<T, float>) {
        const float f = DdToFloat(r);
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return XM_NUMERIC;
        }
        *value = f;
        *err = xm::special::ErrBoundRoundedFloat(f);
    } else {
        const double d = DdToDouble(r);
        if (!Xm_IsFinite(d)) {
            return XM_NUMERIC;
        }
        *value = d;
        *err = ErrBoundRounded(d);
    }
    return XM_OK;
}

/// tan 的公共模板
template <class T>
XmStatus TanImpl(double x, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (std::fabs(x) > kReductionMaxArg) {
        return XM_UNSUPPORTED;
    }
    Dd s;
    Dd c;
    SinCosKernel(x, &s, &c);
    const double sd = DdToDouble(s);
    const double cd = DdToDouble(c);
    const double t = sd / cd;
    if (!Xm_IsFinite(t)) {
        return XM_NUMERIC;
    }
    /* 极点的条件数放大：Δtan ≈ 2^-52·|tan| ⇒ 误差界按 |tan| 线性放大 */
    const double bound = kFamilyUlp * Xm_UlpSize(t) + std::fabs(t) * 2.220446049250313e-16;
    if constexpr (std::is_same_v<T, float>) {
        const float f = static_cast<float>(t);
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return XM_NUMERIC;
        }
        *value = f;
        XmErrBound eb = xm::special::ErrBoundUlpFloat(f, kFamilyUlp);
        eb.abs = std::fmax(eb.abs, bound);
        eb.rel = (f != 0.0f) ? (eb.abs / std::fabs(static_cast<double>(f))) : 0.0;
        *err = eb;
    } else {
        *value = t;
        XmErrBound eb = ErrBoundUlp(t, kFamilyUlp);
        eb.abs = std::fmax(eb.abs, bound);
        eb.rel = (t != 0.0) ? (eb.abs / std::fabs(t)) : 0.0;
        *err = eb;
    }
    return XM_OK;
}

/// asin / acos 的公共模板
template <class T>
XmStatus AsinAcosImpl(double x, T* value, XmErrBound* err, bool wantAsin)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (x < -1.0 || x > 1.0) {
        return XM_DOMAIN;
    }
    /* s = √((1−x)(1+x))：(1−x) 由 Sterbenz 定理精确，端点附近不损失精度 */
    const double s = std::sqrt((1.0 - x) * (1.0 + x));
    const double a = wantAsin ? Atan2Kernel(x, s) : Atan2Kernel(s, x);
    if (!Xm_IsFinite(a)) {
        return XM_NUMERIC;
    }
    return RoundToTier<T>(a, value, err, kFamilyUlp) ? XM_OK : XM_NUMERIC;
}

/// atan 的公共模板
template <class T>
XmStatus AtanImpl(double x, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    const double a = AtanKernel(x);
    if (!Xm_IsFinite(a)) {
        return XM_NUMERIC;
    }
    return RoundToTier<T>(a, value, err, kFamilyUlp) ? XM_OK : XM_NUMERIC;
}

/// atan2 的公共模板
template <class T>
XmStatus Atan2Impl(double y, double x, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x) || Xm_IsNaN(y)) {
        return XM_BAD_PARAM;
    }
    const double a = Atan2Kernel(y, x);
    if (!Xm_IsFinite(a)) {
        return XM_NUMERIC;
    }
    return RoundToTier<T>(a, value, err, kFamilyUlp) ? XM_OK : XM_NUMERIC;
}

} /* namespace */

extern "C" {

XmStatus XmSpecial_Sin(double x, double* value, XmErrBound* err)
{
    return SinCosImpl<double>(x, value, err, true);
}

XmStatus XmSpecial_SinF(float x, float* value, XmErrBound* err)
{
    return SinCosImpl<float>(static_cast<double>(x), value, err, true);
}

XmStatus XmSpecial_Cos(double x, double* value, XmErrBound* err)
{
    return SinCosImpl<double>(x, value, err, false);
}

XmStatus XmSpecial_CosF(float x, float* value, XmErrBound* err)
{
    return SinCosImpl<float>(static_cast<double>(x), value, err, false);
}

XmStatus XmSpecial_Tan(double x, double* value, XmErrBound* err)
{
    return TanImpl<double>(x, value, err);
}

XmStatus XmSpecial_TanF(float x, float* value, XmErrBound* err)
{
    return TanImpl<float>(static_cast<double>(x), value, err);
}

XmStatus XmSpecial_Asin(double x, double* value, XmErrBound* err)
{
    return AsinAcosImpl<double>(x, value, err, true);
}

XmStatus XmSpecial_AsinF(float x, float* value, XmErrBound* err)
{
    return AsinAcosImpl<float>(static_cast<double>(x), value, err, true);
}

XmStatus XmSpecial_Acos(double x, double* value, XmErrBound* err)
{
    return AsinAcosImpl<double>(x, value, err, false);
}

XmStatus XmSpecial_AcosF(float x, float* value, XmErrBound* err)
{
    return AsinAcosImpl<float>(static_cast<double>(x), value, err, false);
}

XmStatus XmSpecial_Atan(double x, double* value, XmErrBound* err)
{
    return AtanImpl<double>(x, value, err);
}

XmStatus XmSpecial_AtanF(float x, float* value, XmErrBound* err)
{
    return AtanImpl<float>(static_cast<double>(x), value, err);
}

XmStatus XmSpecial_Atan2(double y, double x, double* value, XmErrBound* err)
{
    return Atan2Impl<double>(y, x, value, err);
}

XmStatus XmSpecial_Atan2F(float y, float x, float* value, XmErrBound* err)
{
    return Atan2Impl<float>(static_cast<double>(y), static_cast<double>(x), value, err);
}

} /* extern "C" */
