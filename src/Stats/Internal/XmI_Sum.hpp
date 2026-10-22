/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Sum.hpp
 *  模块:   stats（L8 随机数与统计） / internal（层内私有工具）
 *  职责:   补偿求和累加器（Neumaier）与层内的浮点误差因子（单位舍入 u、γ_k）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **求和顺序必须固定，且必须写进头注释**（03 篇 §8 范式 7）：描述统计的
 *      均值 / 中心矩都是**归约** ⇒ 归约顺序不同 ⇒ 结果的末位不同 ⇒ 破坏 03 篇
 *      §6 的位级可复现承诺。⇒ 本层一律用**串行**归约（顺序 = 输入顺序），
 *      **禁并行归约**（并行归约的结果依赖线程调度 ⇒ 同一输入两次调用可能不同）。
 *
 *      **补偿求和把求和误差从 O(n·u) 压到 O(u²)**（Neumaier 算法）：朴素求和的
 *      误差是 n·u·Σ|x_i|，补偿求和的误差是 (2u + O(n·u²))·Σ|x_i| ⇒ n = 10⁶ 的
 *      样本上两者相差**四个数量级**。这不是"顺手优化"，而是**精度契约**：本层
 *      的误差界直接按补偿求和的因子给出 ⇒ 界才真正反映实现的精度。
 *
 *      **误差因子分两档**：`γ_k = k·u/(1−k·u)` 是**朴素**求和的累积舍入因子
 *      （用于文档口径与保守上界）；`γ_c = 2u + 2·γ_n·u` 是**补偿**求和的累积
 *      因子（Neumaier 的经典界 `2u + O(n·u²)` 的显式化，Higham《Accuracy and
 *      Stability of Numerical Algorithms》§4.2）。⇒ 两者**不可互换**：用 γ_n
 *      描述补偿求和的误差是把实现的精度**说低**（界仍成立，但失去意义）。
 *------------------------------------------------------------------------------
 *  依赖:   无（仅标准库 <cmath>）
 *  导出:   xm::stats::UnitRoundoff、xm::stats::GammaK、xm::stats::GammaComp、
 *          xm::stats::CompensatedSum
 *  不变量: ① CompensatedSum 的累加顺序 = 调用顺序（串行，无并行归约）；
 *          ② GammaK(k) 随 k 单调递增；k·u >= 1/2 时返回 +inf（该因子不可用）
 *  线程:   immutable（累加器是调用方持有的值对象；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（W13-L8c：L8 描述统计的补偿求和与误差因子）
 *============================================================================*/
#ifndef XMATH_STATS_INTERNAL_XMI_SUM_H
#define XMATH_STATS_INTERNAL_XMI_SUM_H

#include <cmath>

namespace xm {
namespace stats {

/// 单位舍入 u = 2⁻⁵³（f64 档；DBL_EPSILON 的二分之一）
constexpr double UnitRoundoff = 1.1102230246251565404236316680908203125e-16;

/// 朴素求和的累积舍入因子 γ_k = k·u/(1−k·u)
/// @param[in] k 运算次数（非负）
/// @return γ_k；k·u >= 1/2 时返回 +inf（该因子不可用 ⇒ 上界只能给"未知"）
inline double GammaK(double k)
{
    if (!(k >= 0.0)) {
        return 0.0;
    }
    const double ku = k * UnitRoundoff;
    if (!(ku < 0.5)) {
        return HUGE_VAL;
    }
    return ku / (1.0 - ku);
}

/// 补偿求和（Neumaier）的累积舍入因子 γ_c = 2u + 2·γ_n·u
/// @param[in] n 累加项数（>= 1）
/// @return γ_c；n·u >= 1/2 时返回 +inf（因子不可用）
inline double GammaComp(double n)
{
    if (!(n >= 1.0)) {
        return 0.0;
    }
    const double ku = n * UnitRoundoff;
    if (!(ku < 0.5)) {
        return HUGE_VAL;
    }
    const double gn = ku / (1.0 - ku);
    return 2.0 * UnitRoundoff + 2.0 * gn * UnitRoundoff;
}

/// 补偿求和累加器（Neumaier）：把求和误差从 O(n·u) 压到 O(u²)
/// @note 累加**严格串行**：顺序 = 调用顺序 ⇒ 同一输入两次累加逐位相同
///       （03 篇 §6 的位级可复现承诺）。
/// @note 累加器的用法是"值对象"：调用方持有实例 ⇒ **无全局可变状态**
///       （AGENTS.md §3 的硬纪律）。
class CompensatedSum {
public:
    /// 累加一个数（串行；顺序 = 调用顺序）
    /// @param[in] x 待累加的值（须为有限值；±Inf/NaN 由调用方先行拦截）
    void Add(double x)
    {
        const double t = sum_ + x;
        if (std::fabs(sum_) >= std::fabs(x)) {
            comp_ += (sum_ - t) + x;
        } else {
            comp_ += (x - t) + sum_;
        }
        sum_ = t;
    }

    /// 当前总和（补偿项已并入）
    /// @return 累加和
    double Total() const
    {
        return sum_ + comp_;
    }

    /// 清零（复位为 0）
    void Reset()
    {
        sum_ = 0.0;
        comp_ = 0.0;
    }

private:
    double sum_ = 0.0;   ///< 主和（高位部分）
    double comp_ = 0.0;  ///< 补偿项（低位部分）
};

} /* namespace stats */
} /* namespace xm */

#endif /* XMATH_STATS_INTERNAL_XMI_SUM_H */
