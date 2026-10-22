/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   LambertW.cpp
 *  模块:   special（L7 特殊函数） / lambertw（Lambert W 函数）
 *  职责:   W₀ / W₋₁ 的 Halley 迭代、初值策略与失败语义
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 迭代写成"无 e^w 形式"**：标准 Halley 分式含 e^w，在 W₋₁ 的尾部
 *      （w ≪ −700）e^w 下溢 ⇒ 分式失去意义。故把分子分母同乘 e^{−2w}，得到
 *          w ← w − 2(w − x·e^{−w})(1+w) / { 2(1+w)² − (w − x·e^{−w})(w+2) }
 *      该形式只需 e^{−w}（w ≪ 0 时它很大但有限）⇒ 尾部仍然可用。
 *
 *      **R2 分支点是病态点**：x = −1/e 处 W′ 无穷 ⇒ Halley 在该点**收敛极慢**
 *      ⇒ 用 Puiseux 展开 `W = −1 ± √(2δ) − δ/3 + …`（δ = 1 + e·x）作初值，
 *      并在该点把误差界显著放大（03 篇 §3.2 的 E2 暴露）。
 *
 *      **R3 迭代未收敛 ⇒ XM_CONVERGENCE 且不写出参**：不返回最后一次迭代值
 *      冒充解（03 篇 §5.1.1）。
 *
 *      **R4 禁 pow(x, 整数)**：迭代式里的 w^n 一律写成乘法（22 篇 §4）。
 *------------------------------------------------------------------------------
 *  依赖:   special/lambertw（公共头）、special/common（层内私有内核）
 *  导出:   XmSpecial_LambertW
 *  不变量: 收敛判据 |Δw| ≤ 8u·max(1,|w|)；迭代上限 100 步
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：Lambert W）
 *      2026-10-22  rev2  **Halley 残差改走 DD**（含 `e^{−w}`）：分支点邻域
 *                     （x = −1/e + 1e−12 / +1e−8）的残差是"两个 ≈ −1 的数相减"
 *                     ⇒ 双精度残差恒有 ~2.2e−16 的相消误差 ⇒ Halley 步的噪声
 *                     被 1/(1+w) 放大（实测值误差 5.9e−11 / 4.4e−13，而自报界
 *                     只有 8ε ≈ 1.78e−15 ⇒ 违界）⇒ 残差与指数双双走 DD。
 *============================================================================*/

#include "XMath/Special/LambertW.h"

#include "Special/Elementary/Internal/XmI_Elementary.hpp"
#include "../Constants/XmI_SpecialCommon.h"

#include <cmath>
#include <limits>

namespace {

using xm::sp::Log;
using xm::sp::RoundNearest;
using xm::special::Dd;
using xm::special::DdToDouble;
using xm::special::ddAdd;
using xm::special::ddDiv;
using xm::special::ddMul;
using xm::special::ddMulDouble;
using xm::special::ddSub;
using xm::special::ExpKernelDd;

/// 迭代上限（超出 ⇒ XM_CONVERGENCE）
constexpr int kMaxIter = 100;

/// −1/e（分支点）：e 的双精度值取倒数，最近双精度
constexpr double kNegInvE = -0.3678794411714423215955237701614608674458111310317678;

/// Halley 迭代一步（无 e^w 形式，见盒式头 R1；**残差走 DD**）
/// @param[in] w  当前迭代值
/// @param[in] x  自变量
/// @param[out] next 下一次迭代值
/// @return 分母的绝对值（用于判退化）
/// @note **rev2：残差必须走 DD（分支点邻域的决定性修复）**。
///       残差 `a = w − x·e^{−w}` 在分支点邻域是 **两个 ≈ −1 的数相减**
///       （w ≈ −1、x·e^{−w} ≈ −1）⇒ 双精度下 a 的绝对误差恒为 ~ε·|x·e^{−w}|
///       ≈ 2.2e−16 ⇒ Halley 步的噪声 `Δw_noise = 2·ε_a·(1+w)/den`，而
///       `den ≈ 2(1+w)²` ⇒ 噪声被**放大 1/(1+w)** 倍。
/// @note **实测（单点扰动取证）**：x = −1/e + 1e−12 处（1+w) ≈ 2.33e−6 ⇒
///       预测噪声 2·2.2e−16/2.33e−6 ≈ 1.9e−10，**实测库值误差 5.9e−11**
///       （自报界只有 8ε ≈ 1.78e−15 ⇒ 违界 3.3e4 倍）；x = −1/e + 1e−8 处
///       预测 6.0e−13、实测 4.4e−13 ⇒ 两条独立证据都指向"残差的双精度相消"。
/// @note **为什么 `e^{−w}` 也必须走 DD**：残差的两个加项里 `x·e^{−w}` 自身的
///       绝对误差 = |x·e^{−w}|·ε ≈ 2.2e−16 ⇒ **只把减法换成 DD 是不够的**
///       （误差从被减数搬到了减数）⇒ 指数本身也必须 DD（`ExpKernelDd`，
///       |x| ≤ 700 上的相对误差 ≤ 1e−28，见 XmI_SpecialCommon.h 的 kExpDdRelTight）。
///       修复后残差的误差 ~1e−28 ⇒ 步的噪声 ~1e−23 ⇒ 实测值误差回到 ~1 ulp。
double HalleyStep(double w, double x, double& next)
{
    const Dd wd{w, 0.0};
    const Dd xd{x, 0.0};
    const Dd emw = ExpKernelDd(ddMulDouble(wd, -1.0)); /* e^{−w}（DD） */
    const Dd a = ddSub(wd, ddMul(xd, emw));            /* ≡ w·e^w − x 的"乘 e^{−w}"形式 */
    const Dd wp1 = ddAdd(wd, Dd{1.0, 0.0});
    const Dd den = ddSub(ddMulDouble(ddMul(wp1, wp1), 2.0), ddMul(a, ddAdd(wd, Dd{2.0, 0.0})));
    const double denAbs = std::fabs(den.hi + den.lo);
    if (!Xm_IsFinite(denAbs)) {
        /* 指数溢出（w ≪ −745 ⇒ e^{−w} 无穷）⇒ 迭代式失去意义 ⇒ 交由调用方
           按"非有限 ⇒ XM_NUMERIC"处理（与 rev1 的行为一致） */
        next = std::numeric_limits<double>::quiet_NaN();
        return denAbs;
    }
    if (!(denAbs > 0.0)) {
        next = w;
        return 0.0;
    }
    const Dd step = ddDiv(ddMulDouble(ddMul(a, wp1), 2.0), den);
    next = DdToDouble(ddSub(wd, step));
    return denAbs;
}

/// 主支初值
double InitialPrincipal(double x)
{
    if (x >= 1.0) {
        const double l = Log(x);
        if (l > 1.0e-3) {
            return l - Log(l);
        }
        return x / (1.0 + x);
    }
    if (x >= 0.0) {
        return x / (1.0 + x);
    }
    /* 负区间：靠近分支点用 Puiseux 展开 */
    const double delta = 1.0 + (xm::sp::kE * x);
    if (delta < 1.0e-6) {
        const double s = std::sqrt(2.0 * delta);
        return -1.0 + s - (delta / 3.0);
    }
    return x / (1.0 + x);
}

/// −1 分支初值
double InitialMinusOne(double x)
{
    const double delta = 1.0 + (xm::sp::kE * x);
    if (delta < 1.0e-6) {
        const double s = std::sqrt(2.0 * delta);
        return -1.0 - s - (delta / 3.0);
    }
    const double ax = -x;
    const double l = Log(ax);
    if (l < -1.0) {
        return l - Log(-l);
    }
    return l - Log(-l);
}

} /* namespace */

XmStatus XmSpecial_LambertW(uint8_t branch, double x, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (branch > static_cast<uint8_t>(XM_W_MINUS_ONE)) {
        return XM_BAD_PARAM;
    }

    const bool minusOne = (branch == static_cast<uint8_t>(XM_W_MINUS_ONE));

    /* 定义域判定（11 篇 §4.12） */
    if (minusOne) {
        if (x >= 0.0) {
            return XM_DOMAIN; /* W₋₁ 只在 [−1/e, 0) 有定义 */
        }
        if (x < kNegInvE) {
            return XM_DOMAIN;
        }
    } else {
        if (x < kNegInvE) {
            return XM_DOMAIN;
        }
    }

    /* x = 0：W₀(0) = 0（W₋₁ 在 0 处无定义，已被上面的域判定拦掉） */
    if (x == 0.0) {
        if (minusOne) {
            return XM_DOMAIN;
        }
        *value = 0.0;
        err->abs = 0.0;
        err->rel = 0.0;
        return XM_OK;
    }

    double w = minusOne ? InitialMinusOne(x) : InitialPrincipal(x);
    if (!Xm_IsFinite(w)) {
        return XM_NUMERIC;
    }

    double lastStep = 0.0;
    bool converged = false;
    int iter = 0;
    for (iter = 0; iter < kMaxIter; ++iter) {
        double next = 0.0;
        const double denAbs = HalleyStep(w, x, next);
        if (denAbs == 0.0) {
            break;
        }
        const double step = next - w;
        w = next;
        lastStep = std::fabs(step);
        if (!Xm_IsFinite(w)) {
            return XM_NUMERIC;
        }
        const double scale = (std::fabs(w) > 1.0) ? std::fabs(w) : 1.0;
        if (lastStep <= (8.0 * XM_REAL_EPSILON * scale)) {
            converged = true;
            break;
        }
    }
    if (!converged) {
        /* 迭代未收敛：按 03 篇 §5.1.1 返回 XM_CONVERGENCE 且**不写出参** */
        return XM_CONVERGENCE;
    }

    /* 残差检验：w·e^w − x（用 e^{−w} 形式避免下溢；**残差走 DD**） */
    /* @note 残差必须与迭代步用**同一套 DD 运算**⇒ 自报界里的"残差项"才是
     *       真实的残差（rev1 用双精度残差 ⇒ 在分支点邻域该值本身就有 ~2.2e−16
     *       的相消误差 ⇒ 它既不能代表真实残差，也不能代表残差的误差）。 */
    const Dd emw = ExpKernelDd(ddMulDouble(Dd{w, 0.0}, -1.0));
    const Dd residualDd = ddMul(ddSub(Dd{w, 0.0}, ddMul(Dd{x, 0.0}, emw)), emw);
    const double residual = std::fabs(residualDd.hi + residualDd.lo);
    const double scaleW = (std::fabs(w) > 1.0) ? std::fabs(w) : 1.0;
    const double relStep = lastStep / scaleW;

    /* 分支点附近：导数发散 ⇒ 误差界显著放大（E2 暴露） */
    const double delta = 1.0 + (xm::sp::kE * x);
    double illCond = 1.0;
    if (delta < 1.0e-6) {
        illCond = 1.0 / std::sqrt(delta);
    }

    const double relBound = (8.0 * XM_REAL_EPSILON) + relStep +
                            (8.0 * XM_REAL_EPSILON * illCond * residual /
                             ((scaleW > 1.0) ? scaleW : 1.0));

    *value = w;
    err->abs = relBound * std::fabs(w);
    err->rel = relBound;
    return XM_OK;
}
