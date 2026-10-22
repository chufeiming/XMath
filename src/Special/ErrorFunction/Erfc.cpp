/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Erfc.cpp
 *  模块:   special（L7 特殊函数） / errorfunction（误差函数族）
 *  职责:   erfc(x) 的 f32 与 f64 两档实现（同一模板实例化）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **erfc 是专用实现，不是 `1 − erf`**（11 篇 §4.10 的硬纪律）：大 x 处
 *      erf → 1，`1 − erf` 是灾难性相消（真值 1e-17 量级、中间量 1 量级 ⇒ 有效
 *      数字全丢，而且**不崩溃、只悄悄给错值**）⇒ 本文件给出 erfc 自己的算法：
 *      · x ∈ [0, 2]：**专用收敛级数** S(x) = Σ(−2x)^k·Γ((k+1)/2)/k!（项的递推
 *        自带 ⇒ 不需要 Γ 表；交错 ⇒ 截断余项可证；因两支子级数衰减率不同，
 *        上界用**三角不等式 + 几何尾巴**而非 Leibniz 单项界）；
 *      · x > 2：**Laplace 连分数**（J-fraction ⇒ 相邻收敛子交错 ⇒ 截断余项由
 *        收敛子之差夹住）。
 *      两条路径**全程不引用 erf 的结果** ⇒ 满足"专用实现"的硬约束。
 *
 *      **x < 0 用 erfc(x) = 2 − erfc(−x)**：安全 —— erfc(−x) 是小量，而结果与
 *      最大操作数（2）同量级 ⇒ 减法**不放大**误差（与"1 − erf"的方向相反）。
 *
 *      **e^{−x²} 必须尾数/指数分离**：x ≳ 27 时 e^{−x²} 落进次正规数区 ⇒ 直接
 *      算会把相对精度打到 2^-21 量级；分离后中间量始终是正规数，末位再一次性
 *      ldexp（该舍入已计入误差界）。
 *
 *      **误差界**：绝对界 = 截断余项 + DD 舍入 + 末位舍入；按 D-22 裁定，调用方
 *      判定时须取 `max(abs, rel·|value|)`。本族刻意让 **abs 单独就覆盖实测误差**
 *      （更保守、调用方更省心），rel 同步给出（两者都有出处，不放宽任一项）。
 *------------------------------------------------------------------------------
 *  依赖:   special/errorfunction/internal（erfc 内核）、special/elementary/internal
 *          （DD 算术）、core/precision、core/status
 *  导出:   XmSpecial_Erfc、XmSpecial_ErfcF
 *  不变量: ① 失败路径不写 value / err；② NaN 入参 ⇒ XM_BAD_PARAM；
 *          ③ erfc(x) ∈ [0, 2]；④ x < 0 时结果 = 2 − erfc(−x)
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第二批 —— 误差函数族）
 *      2026-10-21  rev2  **修 bug**：x < 0 段补上末位舍入项（`absBound += HalfUlpSafe(result)`）
 *                  —— 原先漏该项 ⇒ `result = hi + lo` 把 DD 的 106 位结果再舍入到
 *                  double 一次，这一步的 ≤ 0.5·ulp 误差**不在** `ErfcAssemble` 给的
 *                  界内 ⇒ x < 0 整段「自报界不覆盖实际误差」（实测 x = −1：实际误差
 *                  8.62e-17 而自报界仅 1.39e-17）。**负向对照自证**：删掉本行重编后，
 *                  独立探针在 x < 0 的 7 个采样点（x = −6…−1）报违界、erf 段 0 个
 *                  ⇒ 缺陷范围与修法均被实测锁定（不是"改完看着对"）。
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
using xm::special::ddErfcCore;
using xm::special::ddSub;
using xm::special::ErfcCoreResult;
using xm::special::ErfcAssemble;
using xm::special::HalfUlpSafe;

/// erfc 的公共模板（f32 / f64 同源）
/// @note f32 档与 f64 档**走同一条算法分支**（区间划分、级数/连分数的选择都只
///       依赖 |x|，与目标档无关）⇒ 满足 03 篇 §8 范式 6 的"切换点同构"。
template <class T>
XmStatus ErfcImpl(T x, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const double xd = static_cast<double>(x);
    if (Xm_IsNaN(xd)) {
        return XM_BAD_PARAM;  // 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(xd)) {
        /* erfc(+inf) = 0、erfc(-inf) = 2：极限精确 ⇒ 误差界为 0（真精确） */
        *value = static_cast<T>((xd > 0.0) ? 0.0 : 2.0);
        err->abs = 0.0;
        err->rel = 0.0;
        return XM_OK;
    }

    const double ax = std::fabs(xd);
    if (ax > 1.0e154) {
        /* x² 溢出 ⇒ erfc(ax) = 0（下溢），erfc(x) = 2（下溢到 0 的补） */
        *value = static_cast<T>((xd > 0.0) ? 0.0 : 2.0);
        err->abs = 0.0;
        err->rel = 0.0;
        return XM_OK;
    }

    const ErfcCoreResult core = ddErfcCore(ax);
    double absBound = 0.0;
    const double erfcAbs = ErfcAssemble(core, &absBound);

    double result = erfcAbs;
    if (xd < 0.0) {
        /* erfc(x) = 2 − erfc(−x)：在 DD 里做（结果与最大操作数同量级 ⇒ 无放大） */
        const Dd erfcDd{std::ldexp(core.mantissa.hi, core.expo),
                        std::ldexp(core.mantissa.lo, core.expo)};
        const Dd two{2.0, 0.0};
        const Dd v = ddSub(two, erfcDd);
        const double hi = v.hi;
        const double lo = v.lo;
        result = hi + lo;
        /* 减法自身的舍入（DD 106 位 ⇒ 可忽略；给出保守项） */
        absBound += std::ldexp(1.0, -100) * 2.0;
        /* ⚠ **末位舍入项（不可省）**：`result = hi + lo` 把 DD 的 106 位结果**再舍入
         *   一次到 double** ⇒ 结果本身带 ≤ 0.5·ulp(result) 的舍入误差，而这一步
         *   的误差**不在** `ErfcAssemble` 给的界里（那个界只覆盖 x >= 0 路径的
         *   装配舍入）⇒ 必须在这里补上，否则 x < 0 整段的**自报界不覆盖实际误差**
         *   （实测：x = −1 时实际误差 8.62e-17 而自报界仅 1.39e-17；x = −6 时实际
         *   误差 2.15e-17 而自报界 1.58e-30 —— 真值 2 − 2.152e-17 的正确舍入值
         *   就是 2.0，误差全在这一次舍入上）。f32 / f64 两档共用这一项（它是
         *   double 级的舍入），f32 档另有自己的 0.5·ulp(f32)。 */
        absBound += HalfUlpSafe(result);
    }

    if constexpr (std::is_same_v<T, float>) {
        const float f = DdToFloat(Dd{result, 0.0});
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return XM_NUMERIC;
        }
        *value = f;
        /* f32 档的末位舍入比 f64 粗 ⇒ 界按 f32 的 ULP 口径给出（f64 口径表述） */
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

XmStatus XmSpecial_Erfc(double x, double* value, XmErrBound* err)
{
    return ErfcImpl<double>(x, value, err);
}

XmStatus XmSpecial_ErfcF(float x, float* value, XmErrBound* err)
{
    return ErfcImpl<float>(x, value, err);
}

} /* extern "C" */
