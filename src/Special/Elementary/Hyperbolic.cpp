/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Hyperbolic.cpp
 *  模块:   special（L7 特殊函数） / elementary（初等函数族）
 *  职责:   sinh / cosh / tanh 的 f32 与 f64 两档实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **小自变量用级数、大自变量用指数形式**：sinh/cosh 直接写成 (e^x ± e^−x)/2
 *      在 x → 0 时相消（分子是两个几乎相等的数）⇒ 小自变量改用 Taylor 级数；
 *      大自变量改成 e^x·(1 ∓ e^−2x)/2 的形式，避免 e^−x 与 e^x 同时出现在一个
 *      乘积里而白白损失一半量程。
 *
 *      **tanh 的小自变量走 sinh/cosh 之比**：tanh 的 Taylor 系数按 (2/π)^2n 增长，
 *      收敛极慢（|x| = 0.5 时每项只降一个数量级 ⇒ 要 17 项才到 1e-17）；而
 *      sinh/cosh 的比值在 |x| <= 0.5 处**没有任何相消**（分子 ~ x、分母 ~ 1），
 *      故用比值路径；大自变量用 (1 − e^−2x)/(1 + e^−2x)。
 *
 *      **exp 走本层自研的 DD 内核**（03 篇 §6.2：禁系统 libm 的超越函数）。
 *------------------------------------------------------------------------------
 *  依赖:   special/elementary/internal（DD 内核）、core/precision、core/status
 *  导出:   XmSpecial_Sinh/Cosh/Tanh 及其 F 档
 *  不变量: ① 失败路径不写 value / err；② NaN 入参 ⇒ XM_BAD_PARAM；
 *          ③ 结果溢出 ⇒ XM_NUMERIC；④ 下溢到 0 ⇒ XM_OK
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O701：L7 特殊函数第一批 —— 初等函数族）
 *      2026-10-21  rev2  **修 bug**：sinh/cosh 的小自变量级数把**阶乘分母加到了"和"上**
 *                  （`sum += term/((2i)(2i+1))`，而 term 只乘了 x²）⇒ 实际算成
 *                  x³/6 + x⁵/20 + x⁷/42 + …（sinh(0.5) 相对误差 2.9e-3）。改为分母进
 *                  **项**的递推。详见 `SinhKernel` / `CoshKernel` 处的"历史 bug 登记"。
 *============================================================================*/
#include "XMath/Special/Elementary.h"

#include "Special/Elementary/Internal/XmI_Elementary.hpp"

#include <cmath>
#include <limits>
#include <type_traits>

namespace {

using xm::special::DdToDouble;
using xm::special::ErrBoundUlp;
using xm::special::ErrBoundUnknown;
using xm::special::ExpKernel;

/// 族级档的 ULP 倍数
constexpr double kFamilyUlp = 4.0;
/// 级数与指数形式的切换点（|x| <= 0.5 走级数）
constexpr double kSeriesCut = 0.5;
/// sinh/cosh 溢出门限（f64）：asinh(DBL_MAX) ≈ 710.475859295602
constexpr double kHyperOverflowHi = 710.4;
/// f32 档溢出门限
constexpr double kHyperOverflowHiF = 89.4;

/// exp 的 double 值（走本层 DD 内核；|x| 必须在 [-745, 710] 内）
double ExpD(double x)
{
    return DdToDouble(ExpKernel(x));
}

/// 把内核结果舍入到目标档并给出族级误差界
template <class T>
bool RoundToTier(double d, T* value, XmErrBound* err)
{
    if constexpr (std::is_same_v<T, float>) {
        const float f = static_cast<float>(d);
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return false;
        }
        *value = f;
        *err = xm::special::ErrBoundUlpFloat(f, kFamilyUlp);
    } else {
        if (!Xm_IsFinite(d)) {
            return false;
        }
        *value = d;
        *err = ErrBoundUlp(d, kFamilyUlp);
    }
    return true;
}

/// sinh 的核
double SinhKernel(double x)
{
    const double ax = std::fabs(x);
    if (ax <= kSeriesCut) {
        /* sinh(x) = Σ x^(2n+1)/(2n+1)!（无相消）
         * ⚠ **历史 bug 登记（2026-10-21，W7-O702 的 O1 逐点对账发现）**：阶乘的
         *    递推分母原先被加到**和**上（`sum += term/((2i)(2i+1))`，而 term 只乘
         *    了 x²）⇒ 实际算的是 x³/6 + x⁵/20 + x⁷/42 + … ⇒ sinh(0.5) 得
         *    0.5226143737653407（真值 0.5210953054937474，相对误差 2.9e-3），
         *    cosh(0.5) 得 1.1308120359119127（真值 1.1276259652063807）。
         *    正确写法：分母进**项**的递推（`term = term·x²/((2i)(2i+1))`），
         *    循环变量 i 对应的项是 x^(2i+1)/(2i+1)!。 */
        const double x2 = x * x;
        double term = x;
        double sum = x;
        for (int i = 1; i <= 12; ++i) {
            term = term * x2 / static_cast<double>((2 * i) * (2 * i + 1));
            sum += term;
        }
        return sum;
    }
    const double e = ExpD(ax);
    const double em2 = ExpD(-2.0 * ax);
    const double v = 0.5 * e * (1.0 - em2);
    return (x > 0.0) ? v : -v;
}

/// cosh 的核
double CoshKernel(double x)
{
    const double ax = std::fabs(x);
    if (ax <= kSeriesCut) {
        /* cosh(x) = Σ x^(2n)/(2n)!（无相消）
         * ⚠ 同 SinhKernel 的历史 bug 登记：阶乘分母必须进**项**的递推。 */
        const double x2 = x * x;
        double term = 1.0;
        double sum = 1.0;
        for (int i = 1; i <= 12; ++i) {
            term = term * x2 / static_cast<double>((2 * i - 1) * (2 * i));
            sum += term;
        }
        return sum;
    }
    const double e = ExpD(ax);
    const double em2 = ExpD(-2.0 * ax);
    return 0.5 * e * (1.0 + em2);
}

/// tanh 的核
double TanhKernel(double x)
{
    const double ax = std::fabs(x);
    if (ax <= kSeriesCut) {
        /* 小自变量：sinh/cosh 之比（分子 ~ x、分母 ~ 1 ⇒ 无相消） */
        return SinhKernel(x) / CoshKernel(x);
    }
    const double em2 = ExpD(-2.0 * ax);
    const double v = (1.0 - em2) / (1.0 + em2);
    return (x > 0.0) ? v : -v;
}

/// 双曲函数的公共模板（kind: 0 = sinh, 1 = cosh, 2 = tanh）
template <class T>
XmStatus HyperImpl(double x, T* value, XmErrBound* err, int kind)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsInf(x)) {
        /* sinh(±inf) = ±inf、cosh(±inf) = +inf、tanh(±inf) = ±1 */
        if (kind == 2) {
            const double one = (x > 0.0) ? 1.0 : -1.0;
            return RoundToTier<T>(one, value, err) ? XM_OK : XM_NUMERIC;
        }
        *value = std::numeric_limits<T>::infinity();
        *err = ErrBoundUnknown();
        return XM_OK;
    }
    const double overflowHi = std::is_same_v<T, float> ? kHyperOverflowHiF : kHyperOverflowHi;
    if (std::fabs(x) > overflowHi) {
        return XM_NUMERIC;
    }
    double v = 0.0;
    if (kind == 0) {
        v = SinhKernel(x);
    } else if (kind == 1) {
        v = CoshKernel(x);
    } else {
        v = TanhKernel(x);
    }
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }
    return RoundToTier<T>(v, value, err) ? XM_OK : XM_NUMERIC;
}

} /* namespace */

extern "C" {

XmStatus XmSpecial_Sinh(double x, double* value, XmErrBound* err)
{
    return HyperImpl<double>(x, value, err, 0);
}

XmStatus XmSpecial_SinhF(float x, float* value, XmErrBound* err)
{
    return HyperImpl<float>(static_cast<double>(x), value, err, 0);
}

XmStatus XmSpecial_Cosh(double x, double* value, XmErrBound* err)
{
    return HyperImpl<double>(x, value, err, 1);
}

XmStatus XmSpecial_CoshF(float x, float* value, XmErrBound* err)
{
    return HyperImpl<float>(static_cast<double>(x), value, err, 1);
}

XmStatus XmSpecial_Tanh(double x, double* value, XmErrBound* err)
{
    return HyperImpl<double>(x, value, err, 2);
}

XmStatus XmSpecial_TanhF(float x, float* value, XmErrBound* err)
{
    return HyperImpl<float>(static_cast<double>(x), value, err, 2);
}

} /* extern "C" */
