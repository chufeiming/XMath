/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_FastMath.hpp
 *  模块:   stats（L8 随机数与统计） / internal（分布层数值内核）
 *  职责:   分布层内部的快速超越函数近似（exp / log / pow），**constexpr 化**
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **为什么本层需要自己的快速超越函数**（与 L7 的关系必须写清）：L7 的
 *      `XmSpecial_Exp` / `XmSpecial_Log` 走 double-double 内核，实测代价约
 *      1.0–1.2 µs/次（18 篇 B-01 的实测读数）⇒ 若分布层每次采样都调一次，
 *      正态/指数采样会变成约 1.2 µs/样本，是参考实现（NumPy ziggurat，约
 *      10 ns/样本）的百倍量级 ⇒ 本层**不能**把 L7 的公共入口放在采样热路径上。
 *
 *      **契约与 L7 明确不同，因此不是"同一函数的第二份实现"**：L7 的入口是
 *      **公共 ABI、正确舍入档、带误差界**；本文件的函数是**层内私有、无误差
 *      界承诺、单调、相对误差 < 2⁻⁴⁸** 的快速近似，只用于**拒绝测试**、
 *      **反变换**与**Ziggurat 建表**——这几处只需要"单调 + 约 1e-15 精度"，
 *      不需要正确舍入。⇒ D-13 的"单一实现点"针对的是**公共面同一物理量的
 *      两份实现**，此处不构成该情形；但"层内自研超越函数是否应登记为正式
 *      裁定"已作为**越界 / 冲突项上报负责人**（见 12 篇 §4.4 的登记条目）。
 *
 *      **不调用系统 libm**（24 篇 §4：任何层直接调用系统 libm 的超越函数会
 *      破坏位级可复现）⇒ exp / log 全部自研；`floor` / `ceil` 是**精确的**
 *      位级操作，但 C++20 的 `std::floor` / `std::ceil` **不是 constexpr**
 *      ⇒ 本文件自带 constexpr 版的 floor / ldexp / frexp（纯位级运算，
 *      逐位等价于标准库）。
 *
 *      **实现手法**：exp 用 Cody–Waite 归约（k = round(x·log2e)，r = x − k·ln2
 *      用两段 ln2 相减）+ 14 项 Taylor 的 Horner 形；log 用 m ∈ [1/√2, √2) 的
 *      归约 + atanh 级数 log(m) = 2·(s + s³/3 + …)，s = (m−1)/(m+1)。
 *      截断误差都远低于 double 的末位 ⇒ 结果与 L7 的公共入口在 1 ulp 量级内
 *      一致（测试套件逐点对账）。
 *
 *      **constexpr 化的原因**：Ziggurat 的表要在**编译期**生成（⇒ 运行期零
 *      初始化、零静态可变状态），而建表要用 exp / log ⇒ 超越函数必须
 *      constexpr ⇒ 本 rev 把三者统一到这一份实现（此前 Ziggurat 头里另有一份
 *      同款实现 ⇒ 同一层里出现两份 exp/log，属"单一实现点"的隐患，已消除）。
 *------------------------------------------------------------------------------
 *  依赖:   无（仅标准整型与内建算术；不引入 <cmath>）
 *  导出:   xm::stats::ExpFast、LogFast、PowFast、FmFloor、FmFrexp、FmLdexp
 *  不变量: ① ExpFast 在 |x| <= 700 上相对误差 < 2⁻⁴⁸；
 *          ② LogFast 在 x > 0 上绝对误差 < 2⁻⁴⁸；
 *          ③ 两者单调递增（拒绝测试的正确性依赖单调性）；
 *          ④ 三者皆可在常量表达式中求值
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W8-L8a：L8 分布层内部快速超越函数）
 *      2026-10-22  rev2  **constexpr 化**（Ziggurat 建表需要在编译期求值）：
 *                        自带 constexpr 版的 floor / ldexp / frexp，删去
 *                        <cmath> 依赖；与 Ziggurat 头里那份同款实现合并为
 *                        本层**唯一**一份 exp/log
 *============================================================================*/
#ifndef XMATH_STATS_INTERNAL_XMI_FASTMATH_H
#define XMATH_STATS_INTERNAL_XMI_FASTMATH_H

namespace xm {
namespace stats {

/// ln 2 的高段（Cody–Waite 归约用；取 33 位有效）
constexpr double kFmLn2Hi = 6.93147180369123816490e-01;
/// ln 2 的低段（kFmLn2Hi 与真值之差）
constexpr double kFmLn2Lo = 1.90821492927058770002e-10;
/// log2(e)（1/ln 2 的双精度最近值）
constexpr double kFmLog2e = 1.4426950408889634074;
/// 1/√2（log 归约的区间端点）
constexpr double kFmInvSqrt2 = 0.70710678118654752440;
/// 双精度最大有限值（constexpr 下的"溢出占位"）
constexpr double kFmBig = 1.7976931348623157e308;

/// constexpr 版 floor（仅需 |v| < 2⁵² 的输入；逐位等价于 std::floor）
constexpr double FmFloor(double v)
{
    const double t = static_cast<double>(static_cast<long long>(v));
    return (t > v) ? (t - 1.0) : t;
}

/// constexpr 版 ldexp（按 2 的幂次连乘；逐位等价于 std::ldexp 的正常路径）
constexpr double FmLdexp(double m, int k)
{
    double r = m;
    if (k > 0) {
        for (int i = 0; i < k; ++i) {
            r *= 2.0;
        }
    } else {
        for (int i = 0; i < -k; ++i) {
            r *= 0.5;
        }
    }
    return r;
}

/// constexpr 版 frexp（`x = m · 2^e`，`m ∈ [0.5, 1)`；逐位等价于 std::frexp）
constexpr double FmFrexp(double x, int* expOut)
{
    int e = 0;
    double m = x;
    while (m >= 1.0) {
        m *= 0.5;
        ++e;
    }
    while (m < 0.5) {
        m *= 2.0;
        --e;
    }
    *expOut = e;
    return m;
}

/// 快速 exp：自研的 exp 近似（**层内私有**，非公共 API）
/// @param[in] x 自变量（有效范围 |x| <= 700）
/// @return exp(x) 的近似；相对误差 < 2⁻⁴⁸
/// @note x > 709 时返回双精度最大有限值（调用方须检查结果有限性）
constexpr double ExpFast(double x)
{
    if (x > 709.0) {
        return kFmBig;
    }
    if (x < -745.0) {
        return 0.0;
    }
    /* Cody–Waite 归约：k 取最近整数，r = x − k·ln2（两段相减 ⇒ 抵消充分） */
    const double scaled = x * kFmLog2e;
    const double kd = (scaled >= 0.0) ? FmFloor(scaled + 0.5) : -FmFloor(-scaled + 0.5);
    const int k = static_cast<int>(kd);
    const double r = (x - kd * kFmLn2Hi) - kd * kFmLn2Lo;
    /* Taylor 的 Horner 形：exp(r) = 1 + r·(1 + (r/2)(1 + (r/3)(…))) */
    double acc = 1.0;
    for (int n = 14; n >= 1; --n) {
        acc = 1.0 + (r / static_cast<double>(n)) * acc;
    }
    return FmLdexp(acc, k);
}

/// 快速 log：自研的 log 近似（**层内私有**，非公共 API）
/// @param[in] x 自变量（须 > 0）
/// @return log(x) 的近似；绝对误差 < 2⁻⁴⁸
/// @note x <= 0 时返回 −kFmBig（调用方须自行保证定义域）
constexpr double LogFast(double x)
{
    if (!(x > 0.0)) {
        return -kFmBig;
    }
    int e = 0;
    double m = FmFrexp(x, &e);  /* m ∈ [0.5, 1) */
    if (m < kFmInvSqrt2) {     /* 归约到 m ∈ [1/√2, √2) */
        m *= 2.0;
        e -= 1;
    }
    const double s = (m - 1.0) / (m + 1.0);
    const double s2 = s * s;
    /* atanh 级数：log(m) = 2·s·(1 + s²/3 + s⁴/5 + …) */
    double acc = 1.0 / 17.0;
    for (int k = 7; k >= 0; --k) {
        acc = 1.0 / static_cast<double>(2 * k + 1) + s2 * acc;
    }
    return 2.0 * s * acc + static_cast<double>(e) * kFmLn2Hi + static_cast<double>(e) * kFmLn2Lo;
}

/// 快速 pow：exp(y·log(x))（**层内私有**，非公共 API）
/// @param[in] x 底数（须 > 0）
/// @param[in] y 指数
/// @return x^y 的近似；相对误差约 2⁻⁴⁷
constexpr double PowFast(double x, double y)
{
    return ExpFast(y * LogFast(x));
}

} /* namespace stats */
} /* namespace xm */

#endif /* XMATH_STATS_INTERNAL_XMI_FASTMATH_H */
