/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ExponentialIntegral.h
 *  模块:   special（L7 特殊函数） / expint（指数与三角积分族）
 *  职责:   Ei / E1 / Si / Ci / Fresnel S / C 的公共契约面
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 Ei 的 x = 0 是对数奇点**：`Ei(x) = γ + ln|x| + Σ…` ⇒ x = 0 处**没有
 *      函数值** ⇒ `XM_DOMAIN`，**不得**返回 −inf 冒充（11 篇 §4.9）。
 *
 *      **R2 E1 与 Ei 各自独立实现**：`E1(x) = −Ei(−x)`（x > 0）在数学上成立，
 *      但直接互调会把 Ei 的相消带到 E1 的大 x 尾部 ⇒ E1 走自己的连分数/渐近。
 *
 *      **R3 三条路径的切换点写在契约里**：小 |x| 走级数，大 |x| 走渐近，极大
 *      |x| 走连分数 ⇒ 误差来源不同，认证级别也不同（渐近/连分数的截断**不可证**）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、core/status（XmStatus）
 *  导出:   XmSpecial_Ei、XmSpecial_E1、XmSpecial_Si、XmSpecial_Ci、
 *          XmSpecial_FresnelS、XmSpecial_FresnelC
 *  不变量: 同一输入两次调用给出逐位相同的结果与误差界
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：指数/三角积分族公共契约）
 *============================================================================*/
#ifndef XMATH_SPECIAL_EXPONENTIALINTEGRAL_H
#define XMATH_SPECIAL_EXPONENTIALINTEGRAL_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 指数积分 Ei(x)。[STABLE]
 * @param[in]  x     自变量（x ≠ 0）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_DOMAIN     x = 0（对数奇点，Ei(0) 无定义）
 * @retval XM_NUMERIC    结果非有限
 * @note 路径：|x| ≤ 1 走级数 `γ + ln|x| + Σ x^k/(k·k!)`；|x| > 1 走渐近展开
 *       （截断**不可证** ⇒ 认证级别为 XM_CERT_UNVERIFIED）。
 * @note 精度档：良态区 ≤ 8 ulp。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_E1
 */
XmStatus XmSpecial_Ei(double x, double* value, XmErrBound* err);

/**
 * @brief 指数积分 E1(x) = ∫_x^∞ e^{−t}/t dt（x > 0）。[STABLE]
 * @param[in]  x     自变量（**x > 0**）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_DOMAIN     x ≤ 0
 * @retval XM_NUMERIC    结果非有限
 * @note **独立实现**：不通过 `−Ei(−x)` 构造（11 篇 §4.9），避免相消带入尾部。
 * @note 精度档：良态区 ≤ 8 ulp。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_Ei
 */
XmStatus XmSpecial_E1(double x, double* value, XmErrBound* err);

/**
 * @brief 正弦积分 Si(x) = ∫_0^x sin(t)/t dt。[STABLE]
 * @param[in]  x     自变量（任意实数；奇函数）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_NUMERIC    结果非有限
 * @retval XM_UNSUPPORTED 三角归约有效域外（**能力边界**，2026-10-25 W-N7c-fix）：
 *                        被积函数 `sin(t)/t` 的自变量最大是 |x| ⇒ |x| > 2^53 ⇒
 *                        归约失真 ⇒ 旧实现返回 `XM_OK` 但值是错的（实测
 *                        `Si(1e15)` 得 0.0 且自报界 abs = 0）⇒ 现改为显式失败。
 * @note 精度档：良态区 ≤ 8 ulp。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_Ci
 */
XmStatus XmSpecial_Si(double x, double* value, XmErrBound* err);

/**
 * @brief 余弦积分 Ci(x) = −∫_x^∞ cos(t)/t dt（x > 0）。[STABLE]
 * @param[in]  x     自变量（**x > 0**）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_DOMAIN     x ≤ 0
 * @retval XM_NUMERIC    结果非有限
 * @retval XM_UNSUPPORTED 三角归约有效域外（**能力边界**，2026-10-25 W-N7c-fix）：
 *                        尾部积分路径把 x 喂给三角核（sin x / cos x）⇒
 *                        |x| > 2^53 ⇒ 归约失真 ⇒ 旧实现返回 `XM_OK` 但值是错的
 *                        （实测 `Ci(1e18)` 得 0.7756，真值 −9.93e−19）⇒
 *                        现改为显式失败。
 * @note 精度档：良态区 ≤ 8 ulp。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_Si
 */
XmStatus XmSpecial_Ci(double x, double* value, XmErrBound* err);

/**
 * @brief Fresnel 正弦积分 S(x) = ∫_0^x sin(πt²/2) dt。[STABLE]
 * @param[in]  x     自变量（任意实数；奇函数）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_NUMERIC    结果非有限
 * @retval XM_UNSUPPORTED 三角归约有效域外（**能力边界**，2026-10-25 W-N7c-fix）：
 *                        真正喂给三角核的是**相位** p = (π/2)·x²（不是 x）⇒
 *                        |p| > 2^53 ⇒ 归约失真 ⇒ 旧实现返回 `XM_OK` 但值是错的
 *                        （实测 `FresnelS(1e9)` 得 0.46045（真值 0.5）、
 *                        `FresnelS(1e10)` 得 −7.21e72）⇒ 现改为显式失败。
 *                        换算成自变量：**|x| > sqrt(2^54/π) ≈ 7.5726e7**。
 * @note 精度档：良态区 ≤ 8 ulp。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_FresnelC
 */
XmStatus XmSpecial_FresnelS(double x, double* value, XmErrBound* err);

/**
 * @brief Fresnel 余弦积分 C(x) = ∫_0^x cos(πt²/2) dt。[STABLE]
 * @param[in]  x     自变量（任意实数；偶函数）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_NUMERIC    结果非有限
 * @retval XM_UNSUPPORTED 三角归约有效域外（**能力边界**，2026-10-25 W-N7c-fix）：
 *                        真正喂给三角核的是**相位** p = (π/2)·x²（不是 x）⇒
 *                        |p| > 2^53 ⇒ 归约失真 ⇒ 旧实现返回 `XM_OK` 但值是错的
 *                        （实测 `FresnelC(1e10)` 得 −3.71e76）⇒ 现改为显式失败。
 *                        换算成自变量：**|x| > sqrt(2^54/π) ≈ 7.5726e7**。
 * @note 精度档：良态区 ≤ 8 ulp。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_FresnelS
 */
XmStatus XmSpecial_FresnelC(double x, double* value, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPECIAL_EXPONENTIALINTEGRAL_H */
