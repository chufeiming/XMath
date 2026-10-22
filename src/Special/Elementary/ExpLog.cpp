/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ExpLog.cpp
 *  模块:   special（L7 特殊函数） / elementary（初等函数族）
 *  职责:   exp / log 的 f32 与 f64 两档实现（同一模板实例化）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **归约 + 级数，不用系统 libm**（03 篇 §6.2）：exp 用 k = round(x·log2e) 把
 *      自变量归约到 |r| <= ln2/2，再以 24 项 Taylor 展开求 exp(r)，最后乘精确的
 *      2^k；log 用 m = x/2^e ∈ [1/√2, √2) 把自变量归约后以 atanh 级数求
 *      log(m) = 2·(s + s³/3 + ...)，s = (m−1)/(m+1)。
 *
 *      **系数与除法必须在 DD 里做**：1/n! 与 1/(2n+1) 在 double 里只有 2^-53 的
 *      相对精度，直接乘进多项式会把"正确舍入"打回 ~1 ulp ⇒ 逐项在 DD 里除出。
 *
 *      **f32 与 f64 同源**（03 篇 §8 范式 6）：同一个模板实例化，同一套归约与
 *      定义域判定；f32 档只在最后一步做**单次**舍入（经 DdToFloat），且溢出判据
 *      按 f32 的量程（exp 上限约 88.7）判定。
 *------------------------------------------------------------------------------
 *  依赖:   special/elementary/internal（DD 内核）、core/precision、core/status
 *  导出:   XmSpecial_Exp、XmSpecial_ExpF、XmSpecial_Log、XmSpecial_LogF
 *  不变量: ① 失败路径不写 value / err；② NaN 入参 ⇒ XM_BAD_PARAM；
 *          ③ 下溢到 0 判 XM_OK；④ 结果溢出判 XM_NUMERIC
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
using xm::special::ErrBoundUnknown;
using xm::special::ExpKernel;
using xm::special::LogKernel;

/// exp 的溢出门限（f64）：ln(DBL_MAX) = 709.782712893384
constexpr double kExpOverflowHi = 709.782712893384;
/// exp 的下溢门限（f64）：ln(最小次正规数 / 2)
constexpr double kExpUnderflowLo = -745.13321910194110842;
/// f32 档的 exp 溢出门限：ln(FLT_MAX)
constexpr double kExpOverflowHiF = 88.72283905206835;

/// 把内核结果舍入到目标档并给出误差界（f32 / f64 唯一的差别在此）
/// @tparam T 目标档（float 或 double）
/// @param[in]  approx 内核给出的 DD 近似
/// @param[out] value  舍入后的结果
/// @param[out] err    误差上界
/// @return false 表示该档溢出（调用方判 XM_NUMERIC）
template <class T>
bool RoundToTier(Dd approx, T* value, XmErrBound* err)
{
    if constexpr (std::is_same_v<T, float>) {
        const float f = DdToFloat(approx);
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return false;
        }
        *value = f;
        *err = xm::special::ErrBoundRoundedFloat(f);
    } else {
        const double d = DdToDouble(approx);
        if (!Xm_IsFinite(d)) {
            return false;
        }
        *value = d;
        *err = ErrBoundRounded(d);
    }
    return true;
}

/// exp 的公共模板（f32 / f64 同源）
template <class T>
XmStatus ExpImpl(T x, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const double xd = static_cast<double>(x);
    if (Xm_IsNaN(xd)) {
        return XM_BAD_PARAM;  // 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(xd)) {
        if (xd > 0.0) {
            /* exp(+inf) = +inf：03 篇 §5.1 说 ±Inf 入参依定义域判定，exp 在 +inf
             * 处有定义 ⇒ 正常返回；误差界填 +inf 表示"未知"（03 篇 §3.3） */
            *value = std::numeric_limits<T>::infinity();
            *err = ErrBoundUnknown();
            return XM_OK;
        }
        /* exp(-inf) = 0：下溢到 0 是正常结果（03 篇 §5.1），不报错 */
        *value = static_cast<T>(0.0);
        *err = XmErrBound_Abs(std::numeric_limits<double>::denorm_min());
        return XM_OK;
    }
    const double overflowHi = std::is_same_v<T, float> ? kExpOverflowHiF : kExpOverflowHi;
    if (xd > overflowHi) {
        return XM_NUMERIC;  // 结果溢出：失败路径不写 value / err
    }
    if (xd < kExpUnderflowLo) {
        *value = static_cast<T>(0.0);
        *err = XmErrBound_Abs(std::numeric_limits<double>::denorm_min());
        return XM_OK;
    }
    const Dd approx = ExpKernel(xd);
    if (!RoundToTier<T>(approx, value, err)) {
        return XM_NUMERIC;
    }
    return XM_OK;
}

/// log 的公共模板（f32 / f64 同源）
template <class T>
XmStatus LogImpl(T x, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const double xd = static_cast<double>(x);
    if (Xm_IsNaN(xd)) {
        return XM_BAD_PARAM;
    }
    if (xd < 0.0) {
        return XM_DOMAIN;  // 实对数的定义域是 x > 0
    }
    if (xd == 0.0) {
        return XM_DOMAIN;  // log(0) 的极限是 -inf，但 0 不在定义域内
    }
    if (Xm_IsInf(xd)) {
        *value = std::numeric_limits<T>::infinity();
        *err = ErrBoundUnknown();
        return XM_OK;
    }
    const Dd approx = LogKernel(xd);
    if (!RoundToTier<T>(approx, value, err)) {
        return XM_NUMERIC;
    }
    return XM_OK;
}

} /* namespace */

extern "C" {

XmStatus XmSpecial_Exp(double x, double* value, XmErrBound* err)
{
    return ExpImpl<double>(x, value, err);
}

XmStatus XmSpecial_ExpF(float x, float* value, XmErrBound* err)
{
    return ExpImpl<float>(x, value, err);
}

XmStatus XmSpecial_Log(double x, double* value, XmErrBound* err)
{
    return LogImpl<double>(x, value, err);
}

XmStatus XmSpecial_LogF(float x, float* value, XmErrBound* err)
{
    return LogImpl<float>(x, value, err);
}

} /* extern "C" */
