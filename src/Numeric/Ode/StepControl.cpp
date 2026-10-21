/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   StepControl.cpp
 *  模块:   numeric（L6 数值方法） / ode（步长控制）
 *  职责:   PI 步长控制因子的计算（含纯算术实现的分数次幂）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 控制器的两个指数之和 = 1/p（p = 误差估计阶 5 ⇒ 0.2）**：误差估计
 *      Δy = y₅ − y₄ 是 O(h⁵) 的量 ⇒ 步长应按 err^(−1/5) 缩放才能让误差保持
 *      在容差量级。指数取 expo1 = 0.16、beta = 0.04（和恰为 0.2）：expo1 略小于
 *      理想阶，起「安全裕度」作用；beta 项引入上一步的惯性，抑制误差刚下降时的
 *      激进步长跃升（否则会在容差线两侧来回跳）。
 *
 *      **R2 分数次幂必须自研，不能调系统超越函数**：03 篇 §6.2 明文禁依赖系统
 *      libm 的超越函数（`std::pow` 亦在禁列）。本实现把指数写成 25 的整数分之
 *      一：err^(−0.16) = (err^(1/25))^(−4)、errPrev^(0.04) = errPrev^(1/25)；
 *      而 25 次根 = 5 次根做两次 ⇒ 只需一个**纯算术**的 5 次根（frexp 分解 +
 *      牛顿迭代，frexp/ldexp 是位级操作不是超越函数）。
 *
 *      **R3 因子必须限幅**：单步步长跳变会让误差估计失去意义（下一步的误差
 *      与上一步不可比）⇒ 因子钳在 [0.2, 5.0]。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/ode、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::StepControlFactor
 *  不变量: 输出因子恒 ∈ [0.2, 5.0] 且为有限正数
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O604：L6 数值方法层首批落地）
 *============================================================================*/

#include "XMath/Numeric/Ode.h"

#include <cmath>
#include <cstdint>
#include "../Internal/XmI_Numeric.h"


namespace xm {
namespace numeric {

namespace {

/// 5 次根（纯算术实现：frexp 分解 + 牛顿迭代，不调用任何超越函数）
/// @param[in] x 正数
/// @return x^(1/5)；x <= 0 时返回 0
double FifthRoot(double x)
{
    if (!(x > 0.0)) {
        return 0.0;
    }
    int exp2 = 0;
    const double mant = std::frexp(x, &exp2);  /* x = mant·2^exp2，mant ∈ [0.5, 1) */
    /* 指数分解 exp2 = 5q + r（r ∈ [0,5)）：C++ 的整数除法向零取整，负指数需修正 */
    int q = exp2 / 5;
    int r = exp2 - (5 * q);
    if (r < 0) {
        r += 5;
        q -= 1;
    }
    const double target = mant * std::ldexp(1.0, r);  /* ∈ [0.5, 16) */
    /* 牛顿迭代：g ← (4g + target/g⁴)/5（一阶展开作初值，二次收敛） */
    double g = 1.0 + (0.2 * (target - 1.0));
    if (!(g > 0.0)) {
        g = 1.0;
    }
    for (int32_t i = 0; i < 64; ++i) {
        const double g2 = g * g;
        const double g4 = g2 * g2;
        const double next = ((4.0 * g) + (target / g4)) / 5.0;
        if (!(next > 0.0)) {
            break;
        }
        const double delta = std::fabs(next - g);
        g = next;
        if (delta <= (2.0 * kUnitRoundoff * g)) {
            break;
        }
    }
    /* x^(1/5) = target^(1/5)·2^q */
    return std::ldexp(g, q);
}

/// 25 次根（5 次根做两次）
double TwentyFifthRoot(double x)
{
    return FifthRoot(FifthRoot(x));
}

} /* namespace */

void StepControlFactor(double err, double errPrev, double* factor)
{
    if (factor == nullptr) {
        return;
    }
    const double kMinFactor = 0.2;
    const double kMaxFactor = 5.0;
    if (!(err > 0.0)) {
        /* 零误差：理论上因子无界 ⇒ 取上限（步长仍受 R3 限幅） */
        *factor = kMaxFactor;
        return;
    }
    /* err^(−0.16) = (err^(1/25))^(−4)；errPrev^(0.04) = errPrev^(1/25) */
    const double u = TwentyFifthRoot(err);
    double f = 1.0 / (u * u * u * u);
    if (errPrev > 0.0) {
        const double v = TwentyFifthRoot(errPrev);
        f *= v;
    }
    if (!(f > 0.0)) {
        f = kMinFactor;
    }
    if (f < kMinFactor) {
        f = kMinFactor;
    }
    if (f > kMaxFactor) {
        f = kMaxFactor;
    }
    *factor = f;
}

} /* namespace numeric */
} /* namespace xm */
