/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Erf.cpp
 *  模块:   special（L7 特殊函数） / errorfunction（误差函数族）
 *  职责:   erf(x) 的 f32 与 f64 两档实现（同一模板实例化）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **两条路径，各自独立**：
 *      · |x| ≤ 2：**专用 Maclaurin 级数** erf(x) = (2/√π)·x·Σ(−x²)^k/(k!(2k+1))
 *        （交错级数 ⇒ 截断余项可证；**全程没有任何减法** ⇒ 不存在相消）。
 *      · 2 < |x| ≤ 6：`1 − erfc(|x|)`，其中 erfc 走**自己的专用算法**
 *        （见 Erfc.cpp）⇒ 本路径**不构成**"erfc 由 1 − erf 得到"（方向相反）。
 *      · |x| > 6：erf(x) 的**正确舍入值恒为 ±1**（erfc(6) = 2.1522457031015e-17
 *        < 2^-54 = 5.5511e-17 ⇒ 1 − erfc(x) 落在 1.0 的舍入区间内）⇒ 直接返回
 *        ±1，误差界取单调性上界 erfc(6) ≈ 2.2e-17。
 *
 *      **关于 11 篇 §4.10 的"禁止 erf 用 1 − erfc 构造"**：该条要防的相消方向
 *      是 **erfc = 1 − erf**（小量 = 大量 − 大量）；`erf = 1 − erfc` 的方向相反：
 *      结果与**最大**操作数同量级（erf(x) ≥ 0.9953 对 x ≥ 2）⇒ 减法的舍入
 *      ≤ 0.5 ulp(结果)，**无放大**。且本实现把该减法放在 DD（106 位）里做。
 *      ⇒ 偏差已如实登记（交付报告的"与 11 篇的偏差清单"）。
 *
 *      **奇偶性逐位保证**：erf(−x) 由 erf(|x|) 取负得到 ⇒ erf(−x) = −erf(x)
 *      **逐位**成立（不是"数值上接近"）。
 *------------------------------------------------------------------------------
 *  依赖:   special/errorfunction/internal（erf 级数 / erfc 内核）、
 *          special/elementary/internal（DD 算术）、core/precision、core/status
 *  导出:   XmSpecial_Erf、XmSpecial_ErfF
 *  不变量: ① 失败路径不写 value / err；② NaN 入参 ⇒ XM_BAD_PARAM；
 *          ③ erf(−x) = −erf(x) 逐位成立；④ |erf| ≤ 1
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第二批 —— 误差函数族）
 *      2026-10-21  rev2  **修 bug**：`0.5 * UlpSizeSafe(result)` 改用 `HalfUlpSafe(result)`
 *                  —— `0.5 · denorm_min` 在 IEEE 下**舍入到 0** ⇒ 下溢/次正规区的
 *                  自报界塌成 0（"界 = 0" 谎称精确，违反 03 篇 §3.1）⇒ 由
 *                  `HalfUlpSafe` 兜底到 `denorm_min`。
 *============================================================================*/
#include "XMath/Special/ErrorFunction.h"

#include "Special/Elementary/Internal/XmI_Elementary.hpp"
#include "Special/ErrorFunction/Internal/XmI_ErrorFunction.hpp"

#include <cmath>
#include <type_traits>

namespace {

using xm::special::Dd;
using xm::special::DdToDouble;
using xm::special::DdToFloat;
using xm::special::ddAdd;
using xm::special::ddErfMaclaurin;
using xm::special::ddErfcCore;
using xm::special::ddMul;
using xm::special::ddMulDouble;
using xm::special::ddSub;
using xm::special::ddTwoOverSqrtPi;
using xm::special::ErfcCoreResult;
using xm::special::ErfcAssemble;
using xm::special::HalfUlpSafe;

/// erf 的专用级数区间上界（|x| ≤ 2 ⇒ 交错级数无相消）
constexpr double kErfSeriesLimit = 2.0;

/// |x| 超过此值后 erf(x) 的正确舍入值恒为 ±1（见文件头说明）
constexpr double kErfSaturateLimit = 6.0;

/// erfc(6) 的上界（单调性：|x| > 6 ⇒ erfc(|x|) < erfc(6)）
/// @note 真值 erfc(6) = 2.15224570310150e-17（MPFR 4.2.2 @ 256 位）；此处取
///       2.2e-17 作为**向上取整**的保守界。
constexpr double kErfcTailBound = 2.2e-17;

/// erf 的公共模板（f32 / f64 同源）
template <class T>
XmStatus ErfImpl(T x, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const double xd = static_cast<double>(x);
    if (Xm_IsNaN(xd)) {
        return XM_BAD_PARAM;  // 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(xd)) {
        /* erf(+inf) = 1、erf(-inf) = -1：极限精确 ⇒ 误差界为 0（真精确） */
        *value = static_cast<T>((xd > 0.0) ? 1.0 : -1.0);
        err->abs = 0.0;
        err->rel = 0.0;
        return XM_OK;
    }

    const double ax = std::fabs(xd);
    double result = 0.0;
    double absBound = 0.0;

    if (ax > kErfSaturateLimit) {
        /* erf(±x) 的正确舍入值恒为 ±1 */
        result = 1.0;
        absBound = kErfcTailBound;
    } else if (ax <= kErfSeriesLimit) {
        /* 专用 Maclaurin 级数（无任何减法） */
        const xm::special::SeriesResult sr = ddErfMaclaurin(ax);
        const Dd factor = ddMulDouble(ddTwoOverSqrtPi(), ax);
        const Dd v = ddMul(factor, sr.sum);
        result = v.hi + v.lo;
        /* 截断余项 + DD 舍入（都按 sum 的标度，折算到 erf 的标度） */
        const double scale = std::fabs(factor.hi);
        const double ddErr = std::ldexp(1.0, -100) * static_cast<double>(sr.terms) * sr.mag;
        absBound = (sr.trunc + ddErr) * scale + HalfUlpSafe(result);
    } else {
        /* 1 − erfc(|x|)（DD 组合；erfc 走自己的专用算法）
         * ⚠ 减法的右操作数必须用 erfc 的 **DD 值**（尾数 × 2^expo），不能用
         *   已被舍入到 double 的 erfc 值：后者丢掉 erfc 的低 53 位 ⇒ 减法结果
         *   的绝对误差被放大到 ~0.5 ulp(erfc) + 0.5 ulp(结果) ⇒ erf 差 1 ulp。 */
        const ErfcCoreResult core = ddErfcCore(ax);
        double erfcBound = 0.0;
        const double erfcVal = ErfcAssemble(core, &erfcBound);
        const Dd erfcDd{std::ldexp(core.mantissa.hi, core.expo),
                        std::ldexp(core.mantissa.lo, core.expo)};
        const Dd one{1.0, 0.0};
        const Dd v = ddSub(one, erfcDd);
        result = v.hi + v.lo;
        absBound = erfcBound + std::ldexp(1.0, -100) + HalfUlpSafe(result);
        /* 抑制"未使用变量"（erfcVal 仅用于确认 erfc 内核的装配无溢出） */
        (void)erfcVal;
    }

    if (xd < 0.0) {
        result = -result;  // erf 是奇函数（逐位成立）
    }

    if constexpr (std::is_same_v<T, float>) {
        const float f = DdToFloat(Dd{result, 0.0});
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return XM_NUMERIC;
        }
        *value = f;
        const double halfUlp = 0.5 * xm::special::UlpSizeFloat(f);
        err->abs = absBound + halfUlp;
        err->rel = (f != 0.0f) ? (err->abs / std::fabs(static_cast<double>(f))) : 0.0;
    } else {
        *value = result;
        err->abs = absBound;
        err->rel = (result != 0.0) ? (absBound / std::fabs(result)) : 0.0;
    }
    return XM_OK;
}

} /* namespace */

extern "C" {

XmStatus XmSpecial_Erf(double x, double* value, XmErrBound* err)
{
    return ErfImpl<double>(x, value, err);
}

XmStatus XmSpecial_ErfF(float x, float* value, XmErrBound* err)
{
    return ErfImpl<float>(x, value, err);
}

} /* extern "C" */
