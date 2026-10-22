/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   LambertW.h
 *  模块:   special（L7 特殊函数） / lambertw（Lambert W 函数）
 *  职责:   W₀ / W₋₁ 两分支的公共契约面
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 分支是显式入参，不靠"猜"**：W₀ 的定义域是 [−1/e, +∞)，W₋₁ 是
 *      [−1/e, 0)；调用方必须说明要哪一支（11 篇 §4.12）。
 *
 *      **R2 迭代失败必须返回 XM_CONVERGENCE 且不写出参**：迭代类 API 在预算耗尽
 *      时若"返回一个近似值冒充解"，调用方无从察觉它其实没收敛（03 篇 §5.1.1）。
 *
 *      **R3 分支点是病态点**：x = −1/e 处两支重合（值 −1），但 W 在该点的导数
 *      无穷 ⇒ 误差界必须放大（头注释写明）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、core/status（XmStatus）
 *  导出:   XmLambertWBranch、XmSpecial_LambertW
 *  不变量: 同一输入两次调用给出逐位相同的结果与误差界
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：Lambert W 公共契约）
 *============================================================================*/
#ifndef XMATH_SPECIAL_LAMBERTW_H
#define XMATH_SPECIAL_LAMBERTW_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#ifdef __cplusplus
extern "C" {
#endif

/// Lambert W 的分支选择 [STABLE]
typedef enum XmLambertWBranch {
    XM_W_PRINCIPAL = 0,  ///< W₀：主支，定义域 [−1/e, +∞)
    XM_W_MINUS_ONE = 1   ///< W₋₁：定义域 [−1/e, 0)
} XmLambertWBranch;

/**
 * @brief Lambert W 函数 W(x)：满足 W·e^W = x。[STABLE]
 * @param[in]  branch 分支（XM_W_PRINCIPAL 或 XM_W_MINUS_ONE）
 * @param[in]  x     自变量
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN，或分支号非法
 * @retval XM_DOMAIN     x < −1/e；或分支为 W₋₁ 且 x ≥ 0
 * @retval XM_CONVERGENCE 迭代在预算内未收敛（**不写出参**，03 篇 §5.1.1）
 * @retval XM_NUMERIC    结果非有限
 * @note 算法：Halley 迭代（立方收敛）+ 按 x 分档的初值策略（11 篇 §4.12）。
 * @note **分支点是病态点**：x = −1/e 处 W′ 无穷 ⇒ 该点的误差界显著放大。
 * @note 精度档：良态区 ≤ 4 ulp（迭代类：2–4 ulp + 阶数检验，21 篇 §4.4）。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmLambertWBranch
 */
XmStatus XmSpecial_LambertW(uint8_t branch, double x, double* value, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPECIAL_LAMBERTW_H */
