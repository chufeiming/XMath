/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Pow.cpp
 *  模块:   special（L7 特殊函数） / elementary（初等函数族）
 *  职责:   pow 的 f32 与 f64 两档实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **小整数指数走连乘**（22 篇 §4 禁 pow(x, 整数)）：用平方-乘法的快速幂，
 *      结果可逐位精确（例如 2^10 = 1024），累积舍入 ~log2(n)·2^-53。
 *
 *      **一般指数走 exp(y·ln|x|)**：指数 r = y·ln|x| 在 DD 里算（避免 ln 的
 *      1e-31 相对误差被 |y| 放大），再走本层自研的 DD exp 内核（Taylor 截断
 *      1.5e-35 ⇒ 最终相对误差 ~1e-31）。
 *
 *      **负底数**：y 非整数 ⇒ 定义域外（XM_DOMAIN）；y 为整数 ⇒ 取 |x|^y 的
 *      绝对值再按 y 的奇偶定符号。
 *
 *      **11 篇 §4.15 把 pow 列入正确舍入承诺**：pow 的正确舍入在 x、y 接近 1 或
 *      结果接近舍入中点时需要远超 106 位的中间精度（本批未实现该路径）⇒ 本层
 *      按**族级 ULP 档**给出误差界，并把偏差登记在交付报告里。
 *------------------------------------------------------------------------------
 *  依赖:   special/elementary/internal（DD 内核）、core/precision、core/status
 *  导出:   XmSpecial_Pow、XmSpecial_PowF
 *  不变量: ① 失败路径不写 value / err；② NaN 入参 ⇒ XM_BAD_PARAM；
 *          ③ 负底数 + 非整数指数 ⇒ XM_DOMAIN；④ 结果溢出 ⇒ XM_NUMERIC
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O701：L7 特殊函数第一批 —— 初等函数族）
 *============================================================================*/
#include "XMath/Special/Elementary.h"

#include "Special/Elementary/Internal/XmI_Elementary.hpp"

#include <cmath>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace {

using xm::special::Dd;
using xm::special::DdToDouble;
using xm::special::ErrBoundUlp;
using xm::special::ExpKernelDd;
using xm::special::LogKernel;

/// 族级档的 ULP 倍数（pow 的条件数比其它初等函数更恶劣 ⇒ 档位放宽到 8）
constexpr double kPowUlp = 8.0;
/// 机器 epsilon（f64）
constexpr double kEps = 2.220446049250313e-16;
/// 走连乘路径的整数指数上限（超过则用 exp/log 路径：连乘的敏感度按 n 放大）
constexpr double kIntExpLimit = 16.0;

/// 判定是否为整数（且落在 double 的整数范围内）
/// @note 判零用**有界判定**：y 与其最近整数的差要么恰为 0、要么不小于 1/2 ⇒
///       容差取 0 的来源是"最近整数的定义"，不是随手写的 eps（22 篇 §4）。
bool IsIntegral(double y)
{
    if (!(std::fabs(y) < 9007199254740992.0)) {
        return false;
    }
    const double r = std::nearbyint(y);
    return std::fabs(y - r) <= 0.0;
}

/// 整数指数的快速幂（连乘；22 篇 §4 禁 pow(x, 整数)）
/// @param[in] base 底数（非负）
/// @param[in] n    非负整数指数
/// @return base^n
double IntPow(double base, int64_t n)
{
    double result = 1.0;
    double b = base;
    uint64_t e = static_cast<uint64_t>(n);
    while (e > 0u) {
        if ((e & 1u) != 0u) {
            result *= b;
        }
        e >>= 1;
        if (e > 0u) {
            b *= b;
        }
    }
    return result;
}

/// pow 的公共模板
template <class T>
XmStatus PowImpl(T x, T y, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const double xd = static_cast<double>(x);
    const double yd = static_cast<double>(y);
    if (Xm_IsNaN(xd) || Xm_IsNaN(yd)) {
        return XM_BAD_PARAM;
    }
    if (yd == 0.0) {
        /* x^0 = 1（含 0^0，按 IEEE 754 pow 的约定） */
        *value = static_cast<T>(1.0);
        *err = XmErrBound_Abs(0.0);
        return XM_OK;
    }
    if (xd == 0.0) {
        if (yd > 0.0) {
            *value = static_cast<T>(0.0);
            *err = XmErrBound_Abs(std::numeric_limits<double>::denorm_min());
            return XM_OK;
        }
        return XM_NUMERIC;  // 0^负 = ±Inf ⇒ 溢出
    }
    if (xd == 1.0) {
        *value = static_cast<T>(1.0);
        *err = XmErrBound_Abs(0.0);
        return XM_OK;
    }
    const bool negativeBase = (xd < 0.0);
    const bool yIntegral = IsIntegral(yd);
    if (negativeBase && !yIntegral) {
        return XM_DOMAIN;  // 负底数的非整数次幂在实数域无定义
    }
    const int64_t nInt = yIntegral ? static_cast<int64_t>(std::nearbyint(yd)) : 0;
    const double ax = std::fabs(xd);
    double v = 0.0;
    double cond = 0.0;  // 相对误差的放大倍数（条件数）
    if (yIntegral && (std::fabs(yd) <= kIntExpLimit)) {
        /* 小整数指数走连乘：结果可精确（例如 2^10 = 1024 逐位精确），
         * 幂运算对底数的敏感度为 n ⇒ 放大因子 n·2^-53 */
        const int64_t nAbs = (nInt < 0) ? -nInt : nInt;
        double base = ax;
        if (nInt < 0) {
            base = 1.0 / ax;
        }
        v = IntPow(base, nAbs);
        cond = static_cast<double>(nAbs) * kEps;
    } else {
        /* 一般指数走 exp(y·ln|x|)：指数在 DD 里算，ln 的相对误差被 |y·ln x| 放大 */
        const Dd lx = LogKernel(ax);
        const Dd r = ddMulDouble(lx, yd);
        const double rAbs = std::fabs(DdToDouble(r));
        cond = rAbs * kEps;
        if (rAbs > 709.0) {
            return XM_NUMERIC;  // 结果必溢出
        }
        const Dd e = ExpKernelDd(r);
        v = DdToDouble(e);
    }
    if (negativeBase && ((nInt % 2) != 0)) {
        v = -v;
    }
    if (Xm_IsInf(v)) {
        return XM_NUMERIC;
    }
    if (v == 0.0) {
        *value = static_cast<T>(0.0);
        *err = XmErrBound_Abs(std::numeric_limits<double>::denorm_min());
        return XM_OK;
    }
    if constexpr (std::is_same_v<T, float>) {
        const float f = static_cast<float>(v);
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return XM_NUMERIC;
        }
        *value = f;
        XmErrBound eb = xm::special::ErrBoundUlpFloat(f, kPowUlp);
        const double amp = std::fabs(static_cast<double>(f)) * (cond + kEps);
        eb.abs = std::fmax(eb.abs, amp);
        eb.rel = (f != 0.0f) ? (eb.abs / std::fabs(static_cast<double>(f))) : 0.0;
        *err = eb;
    } else {
        *value = v;
        XmErrBound eb = ErrBoundUlp(v, kPowUlp);
        const double amp = std::fabs(v) * (cond + kEps);
        eb.abs = std::fmax(eb.abs, amp);
        eb.rel = (v != 0.0) ? (eb.abs / std::fabs(v)) : 0.0;
        *err = eb;
    }
    return XM_OK;
}

} /* namespace */

extern "C" {

XmStatus XmSpecial_Pow(double x, double y, double* value, XmErrBound* err)
{
    return PowImpl<double>(x, y, value, err);
}

XmStatus XmSpecial_PowF(float x, float y, float* value, XmErrBound* err)
{
    return PowImpl<float>(x, y, value, err);
}

} /* extern "C" */
