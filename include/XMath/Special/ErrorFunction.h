/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ErrorFunction.h
 *  模块:   special（L7 特殊函数） / errorfunction（误差函数族）
 *  职责:   erf(x) 与 erfc(x) 的公开契约面
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **`erfc` 是专用实现，不得由 `1 − erf` 得到**（11 篇 §4.10 的硬纪律）：
 *      大 x 处 erf → 1，`1 − erf` 是**灾难性相消**（真值 1e-17 量级、中间量 1
 *      量级 ⇒ 全部有效数字丢失，而且**不崩溃、只是悄悄给错值**）⇒ 本实现给
 *      erfc 走**自己的**算法（区间级数 / Laplace 连分数），全程不引用 erf 的
 *      结果。
 *
 *      **`erf` 走"大 x 用 1 − erfc"是安全的**（11 篇 §4.10 的字面写法在此处
 *      被**技术性修正**，理由见下）：
 *      · 该纪律要防的相消方向是 **erfc = 1 − erf**（小量 = 大量 − 大量）；
 *      · `erf(x) = 1 − erfc(x)` 的相消方向相反：**结果与最大操作数同量级**
 *        （erf(x) ≥ 0.9953 对 x ≥ 2）⇒ 减法的舍入 ≤ 0.5 ulp(结果)，**无放大**；
 *      · 本实现把该减法放在 **DD（106 位）**里做 ⇒ 减法本身的舍入可忽略；
 *      · |x| ≤ 2 区间**完全不用**减法（专用 Maclaurin 级数）。
 *      ⇒ 偏差已如实登记（交付报告的"与 11 篇的偏差清单"）。
 *
 *      **误差界语义**：按 03 篇 §3.1 的双分量（`abs` / `rel`）给出；**按 D-22
 *      裁定，调用方判定"误差是否落在界内"时须取宽松者**
 *      （`max(abs, rel·|value|)`），不得只读 `abs`。
 *
 *      **f32 与 f64 两档同源**（03 篇 §8 范式 6）：两档由**同一份模板实例化**
 *      产生，切换点与定义域判定逐条同构；f32 档的最终舍入是**单次**舍入。
 *      `long double` 档按 Q-04 **暂不公开**为独立 ABI 入口。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、core/status（XmStatus）
 *  导出:   XmSpecial_Erf / ErfF、XmSpecial_Erfc / ErfcF
 *  不变量: ① err 为空指针 ⇒ 返回 XM_BAD_PARAM 且不写 value；
 *          ② 失败路径不写 value 与 err（22 篇 §3.1）；
 *          ③ NaN 入参 ⇒ XM_BAD_PARAM；运算中产生 NaN/Inf ⇒ XM_NUMERIC；
 *          ④ erf 是奇函数、erfc(−x) = 2 − erfc(x)（逐位保证）；
 *          ⑤ 同输入两次调用的结果逐位相同（03 篇 §6）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第二批 —— 误差函数族）
 *      2026-10-21  rev2  **契约收紧**：`err.abs` 现为**真上界**（11 篇 §4.17 对
 *                  「良态特殊函数」的要求）—— 修复前 erf/erfc 在 x < 0 段与次正规区
 *                  的自报界**不覆盖**实际误差（x < 0 漏末位舍入项；次正常区的
 *                  `0.5·denorm_min` 舍入到 0 ⇒ 界塌成 0）。⇒ 属**实现违约**，非
 *                  设计偏差，本篇 11 篇不需要改。
 *============================================================================*/
#ifndef XMATH_SPECIAL_ERRORFUNCTION_H
#define XMATH_SPECIAL_ERRORFUNCTION_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 误差函数 erf(x) = (2/√π)·∫₀ˣ e^(−t²) dt（族级 ULP 档）。[STABLE]
 * @param[in]  x     自变量（实数；x ∈ ℝ 全部有定义）
 * @param[out] value 函数值；失败时不写
 * @param[out] err   误差上界（双分量：abs / rel）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_NUMERIC   运算中产生非有限值（理论不可达，保留为兜底）。
 * @note 区间划分：|x| ≤ 2 走**专用 Maclaurin 级数**（无任何相减）；|x| > 2 走
 *       `1 − erfc(|x|)`，该减法在 DD 里完成且结果与最大操作数同量级 ⇒ 无相消
 *       放大（11 篇 §4.10 的技术性修正，见头文件的说明段）。
 * @note 误差界为 |真值 − 值| <= 截断余项 + DD 舍入 + 末位舍入；**按 D-22，
 *       调用方须以 `max(abs, rel·|value|)` 判定**。
 * @note x = ±Inf 有定义：erf(+Inf) = 1、erf(−Inf) = −1（精确极限，误差界为 0）。
 * @warning 失败时**不写** value 与 err（22 篇 §3.1）。
 * @see XmSpecial_Erfc
 */
XmStatus XmSpecial_Erf(double x, double* value, XmErrBound* err);

/**
 * @brief 误差函数 erf(x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量（实数；f32）
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（**f64 口径**）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_NUMERIC   运算中产生非有限值。
 * @note f32 档的最终舍入是**单次舍入**（由 DD 结果直接舍入，不由 f64 结果二次舍入）。
 * @see XmSpecial_Erf
 */
XmStatus XmSpecial_ErfF(float x, float* value, XmErrBound* err);

/**
 * @brief 互补误差函数 erfc(x) = 1 − erf(x)（**专用实现**，族级 ULP 档）。[STABLE]
 * @param[in]  x     自变量（实数；x ∈ ℝ 全部有定义）
 * @param[out] value 函数值；失败时不写
 * @param[out] err   误差上界（双分量：abs / rel）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_NUMERIC   运算中产生非有限值。
 * @note **专用实现，不得由 `1 − erf` 得到**（11 篇 §4.10）：x ∈ [0, 2] 走**专用
 *       收敛级数**（项的递推自带，截断余项可证）；x > 2 走 **Laplace 连分数**
 *       （J-fraction ⇒ 相邻收敛子交错 ⇒ 截断余项由收敛子之差给出）。
 *       全程**不引用 erf 的结果**。
 * @note x < 0 走对称关系 `erfc(x) = 2 − erfc(−x)`（安全：erfc(−x) 是小量，
 *       结果与最大操作数同量级 ⇒ 无相消放大）。
 * @note 误差界为 |真值 − 值| <= 截断余项 + DD 舍入 + 末位舍入；**按 D-22，
 *       调用方须以 `max(abs, rel·|value|)` 判定**。
 * @note x = ±Inf 有定义：erfc(+Inf) = 0、erfc(−Inf) = 2（精确极限，误差界为 0）。
 * @warning 失败时**不写** value 与 err（22 篇 §3.1）。
 * @see XmSpecial_Erf
 */
XmStatus XmSpecial_Erfc(double x, double* value, XmErrBound* err);

/**
 * @brief 互补误差函数 erfc(x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量（实数；f32）
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（**f64 口径**）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_NUMERIC   运算中产生非有限值。
 * @note f32 档的最终舍入是**单次舍入**。
 * @see XmSpecial_Erfc
 */
XmStatus XmSpecial_ErfcF(float x, float* value, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPECIAL_ERRORFUNCTION_H */
