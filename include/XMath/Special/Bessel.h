/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Bessel.h
 *  模块:   special（L7 特殊函数） / bessel（贝塞尔函数族）
 *  职责:   J_ν / I_ν / K_ν / Y_ν 的公共契约面（定义域、失败语义、误差界口径）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 定义域写进契约，不靠"返回 ±inf 冒充结果"**：`Y_ν` 与 `K_ν` 在实轴上
 *      只对 x > 0 有定义（`Y_0(0) = −∞` 与 `K_0(0) = +∞` 都是**极限**而非函数值）
 *      ⇒ x ≤ 0 一律 `XM_DOMAIN`（11 篇 §2.3、§5）。
 *
 *      **R2 误差界是强制出参，不是可选附加物**（03 篇 §8 范式 1）：`err` 为空指针
 *      ⇒ `XM_BAD_PARAM`；成功时 `err` 承载**有效上界**（D-22：`max(abs, rel·|值|)`；
 *      `abs` 与 `rel` **各自**是独立上界，判定时**取宽松者**）的**上界**；
 *      ⚠ **2026-10-24 订正（V-3 复核）**：原写 `|真值 − 值| ≤ abs + rel·|值|`
 *      （**加法式**）⇒ 与 03 篇 §3.1 的 D-22 组合语义（max）冲突 ⇒ 已改为 D-22 口径；
 *      给不出界时填 `+inf`（03 篇 §3.3），**不得**填 0 冒充精确。
 *
 *      **R3 失败不写出参**（22 篇 §3.1）：除 `XM_OK` 外的任何返回码下，`value`
 *      与 `err` **保持调用方原值**——写 0 与"合法空结果"不可区分。
 *
 *      **R4 负半轴只在整数阶上有实值**：`J_ν(x)`、`I_ν(x)` 在 x < 0 且 ν 非整数时
 *      取复值 ⇒ 本接口只提供**实值**；非整数阶 + 负 x ⇒ `XM_DOMAIN`，整数阶则用
 *      奇偶关系 `J_{−n}(x) = (−1)^n J_n(x)`、`I_{−n}(x) = I_n(x)` 处理。
 *
 *      **R5 Y_ν 的相消是真问题，契约里说清楚**：`Y_ν` 由反射关系给出时，ν → 0 处
 *      分子是两个大数之差 ⇒ **固有**地损失约 log2(1/|ν|) 位有效数字。本接口在
 *      ν = 0 与整数阶处走**ν-正则级数**（无 1/sin(νπ) 极点），在一般 ν 处走
 *      反射路径并把**放大因子如实计入误差界**（E2 暴露，03 篇 §3.2）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、core/status（XmStatus）
 *  导出:   XmSpecial_BesselJ、XmSpecial_BesselI、XmSpecial_BesselK、XmSpecial_BesselY
 *  不变量: 同一输入两次调用给出**逐位相同**的结果与误差界（03 篇 §6）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：贝塞尔族公共契约）
 *============================================================================*/
#ifndef XMATH_SPECIAL_BESSEL_H
#define XMATH_SPECIAL_BESSEL_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 第一类贝塞尔函数 J_ν(x)。[STABLE]
 * @param[in]  nu   阶（实数）
 * @param[in]  x    自变量（x ≥ 0；x < 0 时仅整数阶有实值）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  `value` 或 `err` 为空指针，或入参含 NaN
 * @retval XM_DOMAIN     x < 0 且 ν 非整数（非实值）；或 x = 0 且 ν < 0（发散）
 * @retval XM_NUMERIC    结果溢出（|J_ν| 超出双精度范围）
 * @note 精度档：良态区 ≤ 8 ulp（族档，21 篇 §4.4）；小 x 大 ν 的级数路径
 *       条件数被如实计入 `err.rel`。
 * @note ν = 0 时 J_0(0) = 1；ν > 0 时 J_ν(0) = 0。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_BesselY, XmSpecial_BesselI, XmSpecial_BesselK
 */
XmStatus XmSpecial_BesselJ(double nu, double x, double* value, XmErrBound* err);

/**
 * @brief 改进第一类贝塞尔函数 I_ν(x)。[STABLE]
 * @param[in]  nu   阶（实数）
 * @param[in]  x    自变量（x ≥ 0；x < 0 时仅整数阶有实值）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  `value` 或 `err` 为空指针，或入参含 NaN
 * @retval XM_DOMAIN     x < 0 且 ν 非整数（非实值）；或 x = 0 且 ν < 0（发散）
 * @retval XM_NUMERIC    结果溢出（I_ν 随 x 指数增长，x ≳ 710 时溢出）
 * @note 精度档：良态区 ≤ 8 ulp；幂级数各项同号 ⇒ 级数路径**无相消**。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_BesselK, XmSpecial_BesselJ
 */
XmStatus XmSpecial_BesselI(double nu, double x, double* value, XmErrBound* err);

/**
 * @brief 第二类（修正）贝塞尔函数 K_ν(x)。[STABLE]
 * @param[in]  nu   阶（实数）
 * @param[in]  x    自变量（**x > 0**）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  `value` 或 `err` 为空指针，或入参含 NaN
 * @retval XM_DOMAIN     x ≤ 0（实轴上 K_ν 只对 x > 0 有定义）
 * @retval XM_NUMERIC    结果非有限
 * @note **K 不得由 I 构造**（11 篇 §4.4 的硬纪律）：K 与 I 在大 ν 处相消 ⇒ 本
 *       实现走积分表示 `K_ν(x) = ∫_0^∞ e^{−x cosh t}·cosh(νt) dt`（无相消）与大
 *       参数渐近展开。
 * @note 精度档：良态区 ≤ 8 ulp。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_BesselI
 */
XmStatus XmSpecial_BesselK(double nu, double x, double* value, XmErrBound* err);

/**
 * @brief 第二类贝塞尔函数 Y_ν(x)（红线项：相消安全实现）。[STABLE]
 * @param[in]  nu   阶（实数）
 * @param[in]  x    自变量（**x > 0**）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  `value` 或 `err` 为空指针，或入参含 NaN
 * @retval XM_DOMAIN     x ≤ 0（实轴上 Y_ν 只对 x > 0 有定义；Y_0(0) = −∞ 是极限）
 * @retval XM_NUMERIC    结果非有限
 * @note **相消安全**：ν = 0 与整数阶走 ν-正则级数（harmonic-number 级数，
 *       不含 1/sin(νπ) 极点）；一般 ν 走反射路径，反射带来的**固有**放大
 *       ~1/|sin(πν)| 被如实计入 `err.rel`（E2 暴露，03 篇 §3.2）⇒ 病态区的
 *       判据是"误差界如实放大"，不是固定 ULP（11 篇 §4.5）。
 * @note 精度档：良态区 ≤ 8 ulp；ν → 0 邻域按条件数放大。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_BesselJ
 */
XmStatus XmSpecial_BesselY(double nu, double x, double* value, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPECIAL_BESSEL_H */
