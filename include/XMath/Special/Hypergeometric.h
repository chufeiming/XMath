/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Hypergeometric.h
 *  模块:   special（L7 特殊函数） / hypergeometric（超几何函数族）
 *  职责:   1F1 / 2F1 / 2F2 的公共契约面
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 两条路径必须可区分**：`2F1` 在 c 为非正整数时**没有定义**（分母出现
 *      零）⇒ `XM_DOMAIN`；而 a 或 b 为负整数时函数退化为**多项式**（可精确求值）
 *      ⇒ 两者不得都用"返回 NaN"处理（11 篇 §4.6）。
 *
 *      **R2 分支切割写进契约**：`2F1` 在 x > 1 时主支与解析延拓不同 ⇒ 本接口返回
 *      **主支**（x = 1 处的收敛性按 Re(c−a−b) > 0 判定）。
 *
 *      **R3 收敛域外的变换是实现细节、不是语义变更**：|x| ≥ 1 时用 Pfaff / Euler
 *      变换把自变量映回 |x| < 1 ⇒ 返回值仍是**同一函数的主支值**。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、core/status（XmStatus）
 *  导出:   XmSpecial_Hyp1F1、XmSpecial_Hyp2F1、XmSpecial_Hyp2F2
 *  不变量: 同一输入两次调用给出逐位相同的结果与误差界
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：超几何族公共契约）
 *============================================================================*/
#ifndef XMATH_SPECIAL_HYPERGEOMETRIC_H
#define XMATH_SPECIAL_HYPERGEOMETRIC_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 1F1(a; b; x) —— 第一类合流超几何函数（Kummer）。[STABLE]
 * @param[in]  a     上参数
 * @param[in]  b     下参数（b 为 0 或负整数时无定义）
 * @param[in]  x     自变量（任意实数）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_DOMAIN     b 为 0 或负整数（分母出现零）
 * @retval XM_NUMERIC    结果非有限（x 极大时 1F1 指数增长）
 * @note 精度档：良态区 ≤ 8 ulp；级数路径的条件数被计入 `err.rel`。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_Hyp2F1, XmSpecial_Hyp2F2
 */
XmStatus XmSpecial_Hyp1F1(double a, double b, double x, double* value, XmErrBound* err);

/**
 * @brief 2F1(a, b; c; x) —— 第一类高斯超几何函数。[STABLE]
 * @param[in]  a     上参数
 * @param[in]  b     上参数
 * @param[in]  c     下参数（c 为非正整数时无定义）
 * @param[in]  x     自变量（返回**主支**值）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_DOMAIN     c 为 0 或负整数；或 x = 1 且 c − a − b ≤ 0（发散）
 * @retval XM_NUMERIC    结果非有限
 * @note a 或 b 为负整数时函数退化为**多项式**（终止型）⇒ 与 "c 为非正整数"的
 *       `XM_DOMAIN` **可区分**（11 篇 §4.6、§6 锚点 9）。
 * @note |x| ≥ 1 时内部用 Pfaff / Euler 变换映回 |x| < 1，返回值仍是主支值。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_Hyp1F1
 */
XmStatus XmSpecial_Hyp2F1(double a, double b, double c, double x, double* value, XmErrBound* err);

/**
 * @brief 2F2(a, b; c, d; x) —— 第二类超几何函数。[STABLE]
 * @param[in]  a     上参数
 * @param[in]  b     上参数
 * @param[in]  c     下参数（c 为 0 或负整数时无定义）
 * @param[in]  d     下参数（d 为 0 或负整数时无定义）
 * @param[in]  x     自变量（任意实数）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_DOMAIN     c 或 d 为 0 或负整数
 * @retval XM_NUMERIC    结果非有限
 * @note 精度档：良态区 ≤ 8 ulp。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_Hyp1F1, XmSpecial_Hyp2F1
 */
XmStatus XmSpecial_Hyp2F2(double a, double b, double c, double d, double x, double* value,
                           XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPECIAL_HYPERGEOMETRIC_H */
