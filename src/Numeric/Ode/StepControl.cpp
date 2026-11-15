/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   StepControl.cpp
 *  模块:   numeric（L6 数值方法） / ode（步长控制）
 *  职责:   PI 步长控制因子的计算（含纯算术实现的分数次幂）与拒步路径的满阶缩放
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 控制器的两个指数之和 = 1/p（p = 误差估计阶 5 ⇒ 0.2）**：误差估计
 *      Δy = y₅ − y₄ 是 O(h⁵) 的量 ⇒ 步长应按 err^(−1/5) 缩放才能让误差保持
 *      在容差量级。指数取 expo1 = 0.16、beta = 0.04（和恰为 0.2）：expo1 略小于
 *      理想阶，起「安全裕度」作用；beta 项引入上一步的惯性，抑制误差刚下降时的
 *      激进步长跃升（否则会在容差线两侧来回跳）。**历史项取负指数**
 *      （errPrev^(−0.04)）：这是 PI 的标准形，也是 10 篇 §4.6 写死的公式
 *      `h_new = h·safety·e_n^(−k1)·e_{n−1}^(−k2)`；历史误差小时该项若取正指数
 *      会把步长继续放大，正反馈地抵消 expo1 的安全裕度。
 *
 *      **R2 必须有 safety < 1，否则控制器永远骑在容差线上**：没有安全因子时
 *      PI 的不动点恰是 err = 1 ⇒ 估计值在边界上；而误差估计不是步长的光滑
 *      函数（振荡解上实测相位调制达 83%，见 10 篇 §4.6）⇒ 几乎每一步都被推到
 *      线外 ⇒ 拒步率畸高。取 safety = 0.9（Hairer / SciPy 的通行值）后不动点
 *      移到 err = 0.9⁵ = 0.59，给相位调制留出余量。
 *
 *      **R3 拒步路径必须用满阶指数 1/5，不能沿用拆分后的 0.16**：误差估计
 *      O(h⁵) ⇒ 步长按 err^(−1/5) 缩放才能**一次**把估计拉回 1 以下；沿用 0.16
 *      只消掉 80% 的超出量（err ↦ err^0.2）⇒ 一次拒步不够 ⇒ 连续拒步；且在
 *      历史项取负指数的 PI 形下 err ↦ (err/errPrev)^0.2 的不动点 err = 1 是从
 *      下方逼近的 ⇒ **拒步循环永不终止**（实测 200 万次连续拒步）。满阶指数使
 *      拒步后误差直接落到 safety⁵ = 0.59 ⇒ 下一次尝试必被接受。
 *
 *      **R4 分数次幂必须自研，不能调系统超越函数**：03 篇 §6.2 明文禁依赖系统
 *      libm 的超越函数（`std::pow` 亦在禁列）。本实现把指数写成 25 的整数分之
 *      一：err^(−0.16) = (err^(1/25))^(−4)、err^(−0.2) = (err^(1/25))^(−5)、
 *      errPrev^(−0.04) = (errPrev^(1/25))^(−1)；而 25 次根 = 5 次根做两次 ⇒ 只需
 *      一个**纯算术**的 5 次根（frexp 分解 + 牛顿迭代，frexp/ldexp 是位级操作
 *      不是超越函数）。
 *
 *      **R5 因子必须限幅**：单步步长跳变会让误差估计失去意义（下一步的误差
 *      与上一步不可比）⇒ 因子钳在 [0.2, 5.0]。
 *
 *      **R6 阶标度是「参数」而不是「第二套控制器」**：DOP853 路径的误差估计
 *      局部阶实测为 6（全局阶 5）⇒ 其 PI 的阶标度是 1/6，而 RK45 的是 1/5 ⇒
 *      两者不同 ⇒ 把「根次数 d + 两个整数幂」做成**入参**（`StepExponents`），
 *      **实现、限幅、安全因子、拒步满阶路径全部共用** ⇒ 不存在两套控制器
 *      各自漂移的可能。RK45 档（d = 25、幂 4 与 1）与改造前**逐位一致**
 *      （同一表达式、同一求和顺序）。
 *
 *      **R7 阶标度仍是「参数」，不是「第二套控制器」**：新增的 ARK/IMEX 档（阶标度
 *      1/3）**没有**另写一套控制器 ⇒ 只多了① 一个「9 次根」档位（3 次根做两次）
 *      与② 一个「随档走的满阶指数分子」（`StepExponents.fullOrderPow`）⇒ 实现、
 *      限幅、安全因子、拒步满阶路径**全部共用**（R6 的纪律延续）。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/ode、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::StepControlFactor、xm::numeric::StepControlRejectFactor、
 *          xm::numeric::StepControlFactorEx、xm::numeric::StepControlRejectFactorEx
 *  不变量: 输出因子恒 ∈ [0.2, 5.0] 且为有限正数
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O604：L6 数值方法层首批落地）
 *      2026-10-21  rev2  步长控制器修复：补 safety = 0.9、历史项改负指数、
 *                      拒步路径改用满阶指数 1/5（B-11 的 rk45 RHS/步 20.71 ⇒ 7.15）
 *      2026-10-24  rev3  W-K1：阶标度**参数化**（`StepExponents`：根次数 + 两个
 *                      整数幂）⇒ DOP853 路径复用**同一套**控制器（阶标度 1/6）；
 *                      新增 6 次根（纯算术）以支持 30 次根档；RK45 档逐位不变
 *      2026-11-15  rev2  W-R12-ARK（ARK/IMEX 路径落地）：① 拒步路径的**满阶指数
 *                      分子随档走**（移入 `StepExponents.fullOrderPow`）⇒ ARK/IMEX
 *                      的 1/3 档可用**同一套**控制器；**RK45 / DOP853 两档取值
 *                      逐位不变**（25,4,1,5 与 30,4,1,5）；② 新增 **3 次根**与
 *                      **9 次根档**（纯算术，无超越函数；03 篇 §6.2）
 *============================================================================*/

#include "XMath/Numeric/Ode.h"

#include <cmath>
#include <cstdint>
#include "../Internal/XmI_Numeric.h"
#include "XmI_OdeDop853.h"


namespace xm {
namespace numeric {

namespace {

/// 安全因子（< 1）：把 PI 的不动点从 err = 1 移到 err = safety⁵，给误差估计的
/// 相位/噪声扰动留出余量（Hairer dopri5 与 SciPy RK45 的通行取法均为 0.9）
constexpr double kSafety = 0.9;

/// PI 的当前误差指数 k1 = 4/25 = 0.16（以 25 次根的幂次数表达，见盒式头 R4）
constexpr int32_t kCurrentPow = 4;

/// PI 的历史误差指数 k2 = 1/25 = 0.04（以 25 次根的幂次数表达）
constexpr int32_t kHistoryPow = 1;

/// 拒步路径的满阶指数分子（指数 = fullOrderPow / rootDegree）
/// @note **随档走**（W-R12-ARK 档位化）：原先它是文件级常量 5，对 rootDegree = 25
///       成立、对 rootDegree = 30 也恰好成立（5/30 = 1/6）⇒ 但 ARK/IMEX 档需要
///       **1/3**（rootDegree = 9 ⇒ 分子 3）⇒ 分子必须**随档**给出 ⇒ 移入
///       `StepExponents`（层内私有 ⇒ 公共 ABI 零漂移）⇒ RK45 / DOP853 两档的
///       **取值逐位不变**（25,4,1,5 与 30,4,1,5）。
constexpr int32_t kFullOrderPow = 5;

/// RK45 路径的指数档（误差估计的局部阶为 5 ⇒ 阶标度 1/5 = 4/25 + 1/25）
/// @note DOP853 路径用**同一套控制器**，只把阶标度换成 1/6（根次数 30、幂 4 与 1）
///       ⇒ 见 `XmI_OdeDop853.h` 的 `StepExponents` 与 `Dop853.cpp` 的档位定义。
///       ARK/IMEX 路径用**同一套控制器**，只把阶标度换成 1/3（根次数 9、幂 2 与 1）。
constexpr StepExponents kRk45Exponents = {25, kCurrentPow, kHistoryPow, kFullOrderPow};

/// 结构约束（10 篇 §4.6）：PI 的两指数之和 = 满阶指数 ⇒ 编译期钉死
static_assert(kRk45Exponents.currentPow + kRk45Exponents.historyPow ==
                  kRk45Exponents.fullOrderPow,
              "PI 的两指数之和必须等于满阶指数（10 篇 §4.6）");

/// 因子限幅区间
constexpr double kMinFactor = 0.2;
constexpr double kMaxFactor = 5.0;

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

/// 6 次根（纯算术实现：frexp 分解 + 牛顿迭代，不调用任何超越函数）
/// @param[in] x 正数
/// @return x^(1/6)；x <= 0 时返回 0
/// @note 与盒式头 R4 的 5 次根同构：指数分解 exp2 = 6q + r（r ∈ [0,6)）⇒
///       目标值落在 [0.5, 32)；牛顿迭代 g ← (5g + target/g⁵)/6。
double SixthRoot(double x)
{
    if (!(x > 0.0)) {
        return 0.0;
    }
    int exp2 = 0;
    const double mant = std::frexp(x, &exp2);  /* x = mant·2^exp2，mant ∈ [0.5, 1) */
    /* 指数分解 exp2 = 6q + r（r ∈ [0,6)）：C++ 的整数除法向零取整，负指数需修正 */
    int q = exp2 / 6;
    int r = exp2 - (6 * q);
    if (r < 0) {
        r += 6;
        q -= 1;
    }
    const double target = mant * std::ldexp(1.0, r);  /* ∈ [0.5, 32) */
    /* 牛顿迭代：g ← (5g + target/g⁵)/6（一阶展开作初值，二次收敛） */
    double g = 1.0 + ((target - 1.0) / 6.0);
    if (!(g > 0.0)) {
        g = 1.0;
    }
    for (int32_t i = 0; i < 64; ++i) {
        const double g2 = g * g;
        const double g4 = g2 * g2;
        const double g5 = g4 * g;
        const double next = ((5.0 * g) + (target / g5)) / 6.0;
        if (!(next > 0.0)) {
            break;
        }
        const double delta = std::fabs(next - g);
        g = next;
        if (delta <= (2.0 * kUnitRoundoff * g)) {
            break;
        }
    }
    /* x^(1/6) = target^(1/6)·2^q */
    return std::ldexp(g, q);
}

/// 3 次根（纯算术实现：frexp 分解 + 牛顿迭代，不调用任何超越函数）
/// @param[in] x 正数
/// @return x^(1/3)；x <= 0 时返回 0
/// @note 与盒式头 R4 的 5 / 6 次根同构：指数分解 exp2 = 3q + r（r ∈ [0,3)）⇒
///       目标值落在 [0.5, 4)；牛顿迭代 g ← (2g + target/g²)/3。
double ThirdRoot(double x)
{
    if (!(x > 0.0)) {
        return 0.0;
    }
    int exp2 = 0;
    const double mant = std::frexp(x, &exp2);  /* x = mant·2^exp2，mant ∈ [0.5, 1) */
    /* 指数分解 exp2 = 3q + r（r ∈ [0,3)）：C++ 的整数除法向零取整，负指数需修正 */
    int q = exp2 / 3;
    int r = exp2 - (3 * q);
    if (r < 0) {
        r += 3;
        q -= 1;
    }
    const double target = mant * std::ldexp(1.0, r);  /* ∈ [0.5, 4) */
    /* 牛顿迭代：g ← (2g + target/g²)/3（一阶展开作初值，二次收敛） */
    double g = 1.0 + ((target - 1.0) / 3.0);
    if (!(g > 0.0)) {
        g = 1.0;
    }
    for (int32_t i = 0; i < 64; ++i) {
        const double g2 = g * g;
        const double next = ((2.0 * g) + (target / g2)) / 3.0;
        if (!(next > 0.0)) {
            break;
        }
        const double delta = std::fabs(next - g);
        g = next;
        if (delta <= (2.0 * kUnitRoundoff * g)) {
            break;
        }
    }
    /* x^(1/3) = target^(1/3)·2^q */
    return std::ldexp(g, q);
}

/// 按「根次数」取 d 次根（纯算术；本层用 25 / 30 / 6 / 9 四个档）
/// @param[in] x     正数
/// @param[in] degree 根次数（25 / 30 / 6 / 9；其余 ⇒ 0）
/// @return x^(1/degree)；x <= 0 或档位未知时返回 0
/// @note 25 = 5²、30 = 5·6、9 = 3² ⇒ 都可由 5 / 6 / 3 次根复合得到（无超越函数）。
double RootByDegree(double x, int32_t degree)
{
    if (degree == 25) {
        return TwentyFifthRoot(x);
    }
    if (degree == 30) {
        return SixthRoot(FifthRoot(x));  /* x^(1/5) 再 ^(1/6) = x^(1/30) */
    }
    if (degree == 6) {
        return SixthRoot(x);             /* x^(1/6) */
    }
    if (degree == 9) {
        return ThirdRoot(ThirdRoot(x));  /* x^(1/3) 再 ^(1/3) = x^(1/9) */
    }
    return 0.0;
}

/// 把因子钳进 [0.2, 5.0]（R5）
/// @param[in] f 待钳的因子
/// @return 钳位后的因子
double ClampFactor(double f)
{
    if (!(f > 0.0)) {
        return kMinFactor;
    }
    if (f < kMinFactor) {
        return kMinFactor;
    }
    if (f > kMaxFactor) {
        return kMaxFactor;
    }
    return f;
}

} /* namespace */

void StepControlFactorEx(double err, double errPrev, const StepExponents& ex, double* factor)
{
    if (factor == nullptr) {
        return;
    }
    if (!(err > 0.0)) {
        /* 零误差：理论上因子无界 ⇒ 取上限（步长仍受 R5 限幅） */
        *factor = kMaxFactor;
        return;
    }
    /* err^(−k1) = (err^(1/d))^(−currentPow)；errPrev^(−k2) = (errPrev^(1/d))^(−historyPow) */
    const double u = RootByDegree(err, ex.rootDegree);
    double inv = 1.0;
    for (int32_t i = 0; i < ex.currentPow; ++i) {
        inv *= u;
    }
    double f = 1.0 / inv;
    if (errPrev > 0.0) {
        const double v = RootByDegree(errPrev, ex.rootDegree);
        double invPrev = 1.0;
        for (int32_t i = 0; i < ex.historyPow; ++i) {
            invPrev *= v;
        }
        f /= invPrev;
    }
    f *= kSafety;
    *factor = ClampFactor(f);
}

void StepControlRejectFactorEx(double err, const StepExponents& ex, double* factor)
{
    if (factor == nullptr) {
        return;
    }
    if (!(err > 0.0)) {
        /* 退化情形（误差估计为零却被判拒步）：退回最小缩放 */
        *factor = kMinFactor;
        return;
    }
    /* 满阶指数：以根次数 d 的整数幂表达（RK45 档 d = 25 ⇒ 分子 5 ⇒ 1/5；
     * DOP853 档 d = 30 ⇒ 分子 5 ⇒ 1/6；ARK/IMEX 档 d = 9 ⇒ 分子 3 ⇒ 1/3） */
    const double u = RootByDegree(err, ex.rootDegree);
    double inv = 1.0;
    for (int32_t i = 0; i < ex.fullOrderPow; ++i) {
        inv *= u;
    }
    const double f = kSafety / inv;
    *factor = ClampFactor(f);
}

void StepControlFactor(double err, double errPrev, double* factor)
{
    /* RK45 档：误差估计的局部阶为 5 ⇒ 阶标度 1/5 = 4/25 + 1/25（盒式头 R1） */
    StepControlFactorEx(err, errPrev, kRk45Exponents, factor);
}

void StepControlRejectFactor(double err, double* factor)
{
    /* RK45 档：满阶指数 1/5（盒式头 R3） */
    StepControlRejectFactorEx(err, kRk45Exponents, factor);
}

} /* namespace numeric */
} /* namespace xm */
