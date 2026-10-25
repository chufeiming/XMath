/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Ball.h
 *  模块:   verify（横切-V 可验证计算） / ball（球算术）
 *  职责:   球（中心 + 半径）的运算规则、可判定零/号判据与包围盒收缩
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **球的语义是"包含"而不是"可能等于"**：真值必定落在 [center − radius,
 *      center + radius] 内（16 篇 §2.1）。因此球算术的全部价值都押在"半径真的是
 *      上界"这一条上——半径过紧比没有球更坏（它会让调用方拿一个假的界去判定）。
 *
 *      **运算规则里的半径公式是"紧的上界"而不是"等式"**（16 篇 §4.1）：乘法取
 *      `|c₁|·r₂ + |c₂|·r₁ + r₁·r₂` 而不是朴素的 `(|c₁|+r₁)(|c₂|+r₂)`——后者是
 *      "不利用相消"的平凡界（16 篇 §4.3），前者的收缩率严格更优 ⇒ 包围盒收缩率
 *      （性能指标 B-21）是可判定性质量的直接代理。
 *
 *      **每一次运算都要把"中心计算的舍入"吸收进半径**（16 篇 §4.4 规则一）：
 *      f64 的中心 `fl(c₁+c₂)` 与精确中心最多差半个 ULP，若半径不吸收这一项，
 *      算出的球**可能装不住真值**——这不是"紧不紧"的问题，是**对错**的问题。
 *      本层统一用 `Xm_UlpHalf(center)` 作为该项的上界。
 *
 *      **超越函数必须自研**（02 篇 O-1205 / 16 篇 §4.9）：若球算术调用 L7 的
 *      exp/log/sin，而 L7 又要用球算术产出可证误差界 ⇒ 形成 `L7 → Verify → L7`
 *      的环 ⇒ 本层的超越函数是**层内自研**的区间算术内核（见 src/Verify/
 *      IntervalFunc.cpp），源码中**不出现**对 `XMath/Special/` 下任何头的包含。
 *------------------------------------------------------------------------------
 *  依赖:   verify/contract（XmCertResult / XmSign）、core/precision、core/status
 *  导出:   XmBall、XmVerify_BallAdd、XmVerify_BallSub、XmVerify_BallMul、
 *          XmVerify_BallNeg、XmVerify_BallPowInt、XmVerify_BallDiv、
 *          XmVerify_BallSqrt、XmVerify_BallExp、XmVerify_BallLog、
 *          XmVerify_BallSin、XmVerify_BallCos、XmVerify_BallSign
 *  不变量: ① 成功路径 `out->radius >= 0` 且 `out` 的球**包含**真值；
 *          ② 失败路径（返回码非 XM_OK）不写 `out` 与 `res` 的任何字段；
 *          ③ res->cert == XM_CERT_INCONCLUSIVE ⇒ res->sign == XM_SIGN_ANY；
 *          ④ res->empty == 1 ⇒ `out` 未被写入（调用方必须先判 empty）
 *          ⑤ res->degraded ∈ {0, 1}：1 = 本次结果由兜底/退化路径产出（见
 *             `XmCertResult` 的字段说明与 28 篇 D-107）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *      2026-10-24  rev2  5 个球算术入口（BallAdd / BallSub / BallMul / BallNeg /
 *                   BallPowInt）补 `@note`：**登记 `res->cert` 的判定规则与"何时会
 *                   返回 `XM_CERT_INCONCLUSIVE`"**。事由 = 23 篇 §4 纪律 8
 *                   （可判定性同步：判定类函数必须在头注释写明"何时会返回
 *                   `XM_CERT_INCONCLUSIVE`"）+ 03 篇 §4.1（"不知道"必须与"恰好在
 *                   边界上"可区分）；依据 = 契约审计 V1-006 + 负责人裁定。
 *                   ★ **纯注释变更**：零 ABI 漂移、零行为变更（判据逐字取自
 *                   `src/Verify/Internal/XmI_VerifyCommon.h` 的 `ClassifyBall`）。
 *      2026-10-24  rev3  `XmVerify_BallPowInt` 的 `@retval` **逐条登记**实现会返回的
 *                   码：补 `XM_DOMAIN`（触发条件逐字写明：**`n < 0` 且底数球含 0**）
 *                   ⇒ 与实现**逐条一致**（23 篇 §3 第 3 件「失败语义」的冻结要求）。
 *                   `@note` 的"前置条件"段改写：删除「底数球含 0 时的行为**未定义**」
 *                   （该措辞在本次修复后**不再成立**——不存在未定义行为了），改为写明
 *                   **含 0 ⇒ `XM_DOMAIN`**，并说明它**不是** `XM_BAD_PARAM`、**不是**
 *                   `XM_OK` + `INCONCLUSIVE`。事由 = F-01 真缺陷（`n < 0` + 底数含 0
 *                   ⇒ 读未初始化的 `inverted` ⇒ 未定义行为）；依据 = 03 篇 §5.1
 *                   （`XM_DOMAIN` = 数学上不存在）+ 23 篇 §3 第 3 件 + 负责人裁定。
 *                   ★ **纯注释变更**：零 ABI 漂移（行为变更在 `src/Verify/Ball.cpp`）。
 *      2026-10-25  rev4  **正弦 / 余弦的 `@note` 措辞订正**（28 篇 D-102）：原措辞
 *                   「按 **2π 的倍数**分裂成单调段」与实现**不符**——实现的分裂点是
 *                   **极值点**（正弦取 `π/2+kπ`、余弦取 `kπ`，函数值**精确为 ±1**），
 *                   且按 2π 分裂**得不到**单调段 ⇒ 改为写明分裂点的确切位置与**退化
 *                   语义**（分裂点超上限 ⇒ 退回平凡界 `[-1,1]`）⇒ **只改注释 ⇒ 公共
 *                   API 签名与 ABI 零漂移**；**未新增任何失败码**（退化仍返回 `XM_OK`）。
 *      2026-10-25  rev5  **球正弦 / 球余弦补 `res->degraded` 的 `@note`**（28 篇
 *                   D-107）：兜底 / 退化路径（平凡界；或分裂点归属不可判定时的保守
 *                   并入）⇒ `res->degraded == 1` ⇒ 结果仍含真值但不携带真包络信息。
 *                   ★ **纯注释变更**（`degraded` 字节取自 `XmCertResult` 的
 *                   `reserved[3]` ⇒ `sizeof` 与各 offset 不变 ⇒ ABI 基线只需因
 *                   **字段名**变化而由负责人重生成）。
 *============================================================================*/
#ifndef XMATH_VERIFY_BALL_H
#define XMATH_VERIFY_BALL_H

#include "XMath/Verify/Contract.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 球：中心 + 半径（定长 POD，布局冻结）
/// @note 半径恒 >= 0；`radius == 0` 表示"精确点"（真值就等于 center）
/// @note 语义是**包含**：真值必定落在 [center − radius, center + radius] 内
typedef struct XmBall {
    double center;  ///< 球心
    double radius;  ///< 半径；>= 0（0 = 精确点）
} XmBall;

/**
 * @brief 球加法：结果球包含两个球内所有可能真值之和。[STABLE]
 * @param[in]  a    左操作数球（半径须 >= 0 且有限）。
 * @param[in]  b    右操作数球（半径须 >= 0 且有限）。
 * @param[out] out  结果球；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功；`out` 包含真值，`res->err.abs` 是该球的半径。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配、半径为负或非有限、
 *                        球心为 NaN。
 * @note 半径 = `r₁ + r₂` 并**吸收中心计算的舍入**（16 篇 §4.4 规则一）：
 *       结果半径必 >= 朴素界 `r₁ + r₂`（单侧断言见 16 篇 §6 锚点 2）。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入**（中心与半径各一次，已吸收进半径）。
 * @note **`res->cert` 由「结果球」判定**（判据 = `ClassifyBall`，16 篇 §4.2；端点取
 *       **向外舍入**值：下端点 = 向下舍入的 `center − radius`，上端点 = 向上舍入的
 *       `center + radius` ⇒ 判定保守，宁可 BOUNDED 不说 EXACT）：
 *       - 半径为 0（精确点）⇒ `XM_CERT_EXACT`（`res->sign` 取球心符号；球心也为 0
 *         时是 `XM_SIGN_ZERO`）；
 *       - 下端点 > 0（**全在正半轴**）⇒ `XM_CERT_EXACT` + `XM_SIGN_POS`；
 *       - 上端点 < 0（**全在负半轴**）⇒ `XM_CERT_EXACT` + `XM_SIGN_NEG`；
 *       - 下端点 == 0（**触零**：含零但严格符号不可判定）⇒ `XM_CERT_BOUNDED` +
 *         `XM_SIGN_ANY`；
 *       - 上端点 == 0（**触零**）⇒ `XM_CERT_BOUNDED` + `XM_SIGN_ANY`；
 *       - 下端点 < 0 < 上端点（**跨零**）⇒ `XM_CERT_INCONCLUSIVE` + `XM_SIGN_ANY`。
 * @note **何时会返回 `XM_CERT_INCONCLUSIVE`**：**仅**「跨零」这一种 ⇒ 此时**不得**
 *       用球心符号代替真值符号（16 篇 §4.2 的纪律）。`XM_CERT_UNVERIFIED`
 *       **永不出现**（本入口的半径恒为**可证上界**，`res->certified == 1`）。
 * @warning `res->err.abs` 等于结果球的半径，即 `|真值 − out->center| <= radius`；
 *          它是**上界**不是估计值（03 篇 §3.1）。
 * @see XmVerify_BallSub(), XmVerify_BallSign()
 */
XmStatus XmVerify_BallAdd(const XmBall* a, const XmBall* b, XmBall* out, XmCertResult* res);

/**
 * @brief 球减法：结果球包含两个球内所有可能真值之差。[STABLE]
 * @param[in]  a    被减球。
 * @param[in]  b    减球。
 * @param[out] out  结果球；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note 半径 = `r₁ + r₂`（差与和的宽度相同）并吸收中心计算的舍入。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入**；若 `a` 与 `b` 几乎相等，**E2 消去**
 *       的影响由调用方自己的数据决定，本层只保证**界是上界**。
 * @note **`res->cert` 由「结果球」判定**（判据 = `ClassifyBall`，16 篇 §4.2；端点取
 *       **向外舍入**值：下端点 = 向下舍入的 `center − radius`，上端点 = 向上舍入的
 *       `center + radius` ⇒ 判定保守，宁可 BOUNDED 不说 EXACT）：
 *       - 半径为 0（精确点）⇒ `XM_CERT_EXACT`（`res->sign` 取球心符号；球心也为 0
 *         时是 `XM_SIGN_ZERO`）；
 *       - 下端点 > 0（**全在正半轴**）⇒ `XM_CERT_EXACT` + `XM_SIGN_POS`；
 *       - 上端点 < 0（**全在负半轴**）⇒ `XM_CERT_EXACT` + `XM_SIGN_NEG`；
 *       - 下端点 == 0（**触零**：含零但严格符号不可判定）⇒ `XM_CERT_BOUNDED` +
 *         `XM_SIGN_ANY`；
 *       - 上端点 == 0（**触零**）⇒ `XM_CERT_BOUNDED` + `XM_SIGN_ANY`；
 *       - 下端点 < 0 < 上端点（**跨零**）⇒ `XM_CERT_INCONCLUSIVE` + `XM_SIGN_ANY`。
 * @note **何时会返回 `XM_CERT_INCONCLUSIVE`**：**仅**「跨零」这一种 ⇒ 此时**不得**
 *       用球心符号代替真值符号（16 篇 §4.2 的纪律）。`XM_CERT_UNVERIFIED`
 *       **永不出现**（本入口的半径恒为**可证上界**，`res->certified == 1`）。
 * @see XmVerify_BallAdd()
 */
XmStatus XmVerify_BallSub(const XmBall* a, const XmBall* b, XmBall* out, XmCertResult* res);

/**
 * @brief 球乘法：结果球包含两个球内所有可能真值之积。[STABLE]
 * @param[in]  a    左操作数球。
 * @param[in]  b    右操作数球。
 * @param[out] out  结果球；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note 半径 = `|c₁|·r₂ + |c₂|·r₁ + r₁·r₂`（16 篇 §4.1 的**紧**公式，不取朴素界
 *       `(|c₁|+r₁)(|c₂|+r₂)`）⇒ 包围盒收缩率优于朴素界（16 篇 §4.3）。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入**（三项乘加的舍入以相对余量吸收）。
 * @note **`res->cert` 由「结果球」判定**（判据 = `ClassifyBall`，16 篇 §4.2；端点取
 *       **向外舍入**值：下端点 = 向下舍入的 `center − radius`，上端点 = 向上舍入的
 *       `center + radius` ⇒ 判定保守，宁可 BOUNDED 不说 EXACT）：
 *       - 半径为 0（精确点）⇒ `XM_CERT_EXACT`（`res->sign` 取球心符号；球心也为 0
 *         时是 `XM_SIGN_ZERO`）；
 *       - 下端点 > 0（**全在正半轴**）⇒ `XM_CERT_EXACT` + `XM_SIGN_POS`；
 *       - 上端点 < 0（**全在负半轴**）⇒ `XM_CERT_EXACT` + `XM_SIGN_NEG`；
 *       - 下端点 == 0（**触零**：含零但严格符号不可判定）⇒ `XM_CERT_BOUNDED` +
 *         `XM_SIGN_ANY`；
 *       - 上端点 == 0（**触零**）⇒ `XM_CERT_BOUNDED` + `XM_SIGN_ANY`；
 *       - 下端点 < 0 < 上端点（**跨零**）⇒ `XM_CERT_INCONCLUSIVE` + `XM_SIGN_ANY`。
 * @note **何时会返回 `XM_CERT_INCONCLUSIVE`**：**仅**「跨零」这一种 ⇒ 此时**不得**
 *       用球心符号代替真值符号（16 篇 §4.2 的纪律）。`XM_CERT_UNVERIFIED`
 *       **永不出现**（本入口的半径恒为**可证上界**，`res->certified == 1`）。
 * @warning 本层**不承诺**给出紧的球（16 篇 §4.5 第 1 条：依赖问题）——只承诺
 *          "该球包含真值"。
 * @see XmVerify_BallAdd()
 */
XmStatus XmVerify_BallMul(const XmBall* a, const XmBall* b, XmBall* out, XmCertResult* res);

/**
 * @brief 球取相反数（半径不变）。[STABLE]
 * @param[in]  a    操作数球。
 * @param[out] out  结果球；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note 半径**逐位不变**：取负是**精确**运算（IEEE-754 的取负不产生舍入 ⇒ 球心取负
 *       后没有舍入误差需要吸收，半径也不必按公式放宽）⇒ `out->radius` 与
 *       `a->radius` **逐位相同**。
 * @note **`res->cert` 由「结果球」判定**（判据 = `ClassifyBall`，16 篇 §4.2；端点取
 *       **向外舍入**值：下端点 = 向下舍入的 `center − radius`，上端点 = 向上舍入的
 *       `center + radius` ⇒ 判定保守，宁可 BOUNDED 不说 EXACT）：
 *       - 半径为 0（精确点）⇒ `XM_CERT_EXACT`（`res->sign` 取球心符号；球心也为 0
 *         时是 `XM_SIGN_ZERO`）；
 *       - 下端点 > 0（**全在正半轴**）⇒ `XM_CERT_EXACT` + `XM_SIGN_POS`；
 *       - 上端点 < 0（**全在负半轴**）⇒ `XM_CERT_EXACT` + `XM_SIGN_NEG`；
 *       - 下端点 == 0（**触零**：含零但严格符号不可判定）⇒ `XM_CERT_BOUNDED` +
 *         `XM_SIGN_ANY`；
 *       - 上端点 == 0（**触零**）⇒ `XM_CERT_BOUNDED` + `XM_SIGN_ANY`；
 *       - 下端点 < 0 < 上端点（**跨零**）⇒ `XM_CERT_INCONCLUSIVE` + `XM_SIGN_ANY`。
 * @note **何时会返回 `XM_CERT_INCONCLUSIVE`**：**仅**「跨零」这一种 ⇒ 此时**不得**
 *       用球心符号代替真值符号（16 篇 §4.2 的纪律）。`XM_CERT_UNVERIFIED`
 *       **永不出现**（本入口的半径恒为**可证上界**，`res->certified == 1`）。
 * @see XmVerify_BallAdd()
 */
XmStatus XmVerify_BallNeg(const XmBall* a, XmBall* out, XmCertResult* res);

/**
 * @brief 球的整数次幂（幂指数为 32 位整数）。[STABLE]
 * @param[in]  a    底数球。
 * @param[in]  n    幂指数（可为负；`INT32_MIN` 判为坏参数）。
 * @param[out] out  结果球；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配、输入非法或 `n` 为
 *                        `INT32_MIN`（取负会溢出）。
 * @retval XM_DOMAIN     `n < 0`（负幂）且**底数球含 0** ⇒ `x^n` 在数学上**不存在**
 *                        （03 篇 §5.1）⇒ 失败路径**不写** `out` 与 `res`。
 * @note `n == 0` 时结果是**单位球**（球心 1、半径 0，即精确的 1）⇒
 *       `res->cert == XM_CERT_EXACT` + `res->sign == XM_SIGN_POS`（与下述"半径为 0"
 *       的分支一致）。
 * @note `n < 0` 走**除法路径**（先取倒数再取正幂）⇒ **前置条件**：底数球**不含 0**。
 *       **底数球含 0 时返回 `XM_DOMAIN`**（不是 `XM_BAD_PARAM`：参数本身合法，是
 *       `x^n` 在该点**不存在**；也不是 `XM_OK` + `INCONCLUSIVE`：那表示"判不出"，
 *       而此处是"不存在"）⇒ 调用方**不得**传入含 0 的底数球。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入** + **E2 消去**（`|n|` 越大放大越甚）。
 * @note **`res->cert` 由「结果球」判定**（判据 = `ClassifyBall`，16 篇 §4.2；端点取
 *       **向外舍入**值：下端点 = 向下舍入的 `center − radius`，上端点 = 向上舍入的
 *       `center + radius` ⇒ 判定保守，宁可 BOUNDED 不说 EXACT）：
 *       - 半径为 0（精确点）⇒ `XM_CERT_EXACT`（`res->sign` 取球心符号；球心也为 0
 *         时是 `XM_SIGN_ZERO`）；
 *       - 下端点 > 0（**全在正半轴**）⇒ `XM_CERT_EXACT` + `XM_SIGN_POS`；
 *       - 上端点 < 0（**全在负半轴**）⇒ `XM_CERT_EXACT` + `XM_SIGN_NEG`；
 *       - 下端点 == 0（**触零**：含零但严格符号不可判定）⇒ `XM_CERT_BOUNDED` +
 *         `XM_SIGN_ANY`；
 *       - 上端点 == 0（**触零**）⇒ `XM_CERT_BOUNDED` + `XM_SIGN_ANY`；
 *       - 下端点 < 0 < 上端点（**跨零**）⇒ `XM_CERT_INCONCLUSIVE` + `XM_SIGN_ANY`。
 * @note **何时会返回 `XM_CERT_INCONCLUSIVE`**：**仅**「跨零」这一种 ⇒ 此时**不得**
 *       用球心符号代替真值符号（16 篇 §4.2 的纪律）。`XM_CERT_UNVERIFIED`
 *       **永不出现**（本入口的半径恒为**可证上界**，`res->certified == 1`）。
 * @see XmVerify_BallDiv()
 */
XmStatus XmVerify_BallPowInt(const XmBall* a, int32_t n, XmBall* out, XmCertResult* res);

/**
 * @brief 球除法：结果球包含两个球内所有可能真值之商。[STABLE]
 * @param[in]  a    被除球。
 * @param[in]  b    除球。
 * @param[out] out  结果球；成功时写入；**除球含 0 时不写**。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功；`b` 不含 0 时 `out` 有效。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note **除球含 0 不是失败**：返回 XM_OK 且 `res->cert == XM_CERT_INCONCLUSIVE`、
 *       `res->sign == XM_SIGN_ANY`、`res->empty == 1`、`res->err` 为 `{+inf, +inf}`
 *       ⇒ `out` **未被写入**（16 篇 §5 的分档）。
 * @note 半径公式 `(r₁ + |c₁/c₂|·r₂) / (|c₂| − r₂)`（16 篇 §4.1），前置条件是
 *       `|c₂| > r₂`（被除球不含 0）。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入**；分母趋零 ⇒ **E2 消去**放大，
 *       本层如实给出变大的半径，不做任何"看起来合理"的压缩。
 * @see XmVerify_BallMul()
 */
XmStatus XmVerify_BallDiv(const XmBall* a, const XmBall* b, XmBall* out, XmCertResult* res);

/**
 * @brief 球开平方：结果球包含球内所有可能真值的平方根。[STABLE]
 * @param[in]  a    操作数球。
 * @param[out] out  结果球；成功时写入；**跨负半轴时不写**。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功；球全在非负半轴时 `out` 有效。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note **跨负半轴不是失败**：返回 XM_OK 且 `res->cert == XM_CERT_INCONCLUSIVE`、
 *       `res->empty == 1` ⇒ `out` 未被写入（16 篇 §5）。
 * @note 平方根用**区间牛顿迭代 + 有向舍入**求界（每步向上舍入 ⇒ 上界单调下降，
 *       由 AM-GM 保证始终 >= 真值）⇒ 界极紧（二次收敛）。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入**。
 * @see XmVerify_BallLog()
 */
XmStatus XmVerify_BallSqrt(const XmBall* a, XmBall* out, XmCertResult* res);

/**
 * @brief 球指数：结果球包含球内所有可能真值的自然指数。[STABLE]
 * @param[in]  a    操作数球。
 * @param[out] out  结果球；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @retval XM_NUMERIC    结果溢出（真值超出 f64 量程）⇒ 失败路径不写 `out`/`res`。
 * @note 指数函数在 R 上单调增 ⇒ 端点求值即可给出包围（无需分裂）。
 * @note 内核是**层内自研**的区间级数（归约 + 泰勒 + 余项界），**不调用系统
 *       libm 的超越函数**（03 篇 §6.2 与 24 篇 §4 的硬纪律）。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入** + 级数截断余项（已计入半径）。
 * @see XmVerify_BallLog()
 */
XmStatus XmVerify_BallExp(const XmBall* a, XmBall* out, XmCertResult* res);

/**
 * @brief 球自然对数：结果球包含球内所有可能真值的自然对数。[STABLE]
 * @param[in]  a    操作数球。
 * @param[out] out  结果球；成功时写入；**含非正数时不写**。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功；球全在正半轴时 `out` 有效。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note **含非正数不是失败**：返回 XM_OK 且 `res->cert == XM_CERT_INCONCLUSIVE`、
 *       `res->empty == 1` ⇒ `out` 未被写入（16 篇 §5）。
 * @note 内核是**层内自研**的 atanh 级数（含 ln2 的带界常量），不调用系统 libm。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入** + 级数截断余项。
 * @see XmVerify_BallExp()
 */
XmStatus XmVerify_BallLog(const XmBall* a, XmBall* out, XmCertResult* res);

/**
 * @brief 球正弦：结果球包含球内所有可能真值的正弦。[STABLE]
 * @param[in]  a    操作数球。
 * @param[out] out  结果球；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note 正弦**非单调** ⇒ 把自变量区间**分裂成单调段**（分裂点取 `π/2 + kπ`，即正弦的
 *       极值点，其函数值**精确为 ±1**）后逐段求端点，再取包络（16 篇 §4.5 第 3 条）。
 * @note **退化语义**：分裂点数量超过上限时**退回平凡界** `[-1, 1]`（`|sin| <= 1` 是
 *       数学事实）⇒ 结果**永远正确**，但此时**不承诺更紧**（16 篇 §7.5 第 5 条）。
 * @note ★ **`res->degraded`（28 篇 D-107）**：本入口的兜底 / 退化路径（平凡界
 *       `[-1,1]`；或分裂点归属不可判定时的保守并入）⇒ `res->degraded == 1`
 *       ⇒ 结果**仍然包含真值**（不会给错值），但**不携带真包络信息** ⇒ 调用方
 *       据此判断「结果可信但很宽」；正常路径 ⇒ `res->degraded == 0`。
 * @note **归约用的 π 是带界的量**（16 篇 §4.1.1）：π 由 Machin 公式在区间算术中
 *       求出，其区间宽度会计入结果半径 ⇒ 归约本身不引入未登记的误差。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入** + 级数截断余项 + π 的带界宽度。
 * @see XmVerify_BallCos()
 */
XmStatus XmVerify_BallSin(const XmBall* a, XmBall* out, XmCertResult* res);

/**
 * @brief 球余弦：结果球包含球内所有可能真值的余弦。[STABLE]
 * @param[in]  a    操作数球。
 * @param[out] out  结果球；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note 与正弦同构：分裂成单调段（分裂点取 `kπ`，即余弦的极值点，其函数值**精确为
 *       ±1**）后逐段求端点取包络（16 篇 §4.5 第 3 条）；退化语义同正弦。
 * @note ★ **`res->degraded`（28 篇 D-107）**：退化语义同正弦 ⇒ 兜底 / 退化路径
 *       ⇒ `res->degraded == 1`；正常路径 ⇒ `res->degraded == 0`。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入** + 级数截断余项 + π 的带界宽度。
 * @see XmVerify_BallSin()
 */
XmStatus XmVerify_BallCos(const XmBall* a, XmBall* out, XmCertResult* res);

/**
 * @brief 球的零/号可判定判定。[STABLE]
 * @param[in]  b    待判定的球。
 * @param[out] res  可判定性结论；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         判定完成。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配、半径为负或球心为 NaN。
 * @note 判据（16 篇 §4.2）：球全在正半轴 ⇒ `XM_SIGN_POS` + `XM_CERT_EXACT`；
 *       全在负半轴 ⇒ `XM_SIGN_NEG` + `XM_CERT_EXACT`；退化为 {0,0} ⇒
 *       `XM_SIGN_ZERO` + `XM_CERT_EXACT`；端点恰为零 ⇒ `XM_SIGN_ANY` +
 *       `XM_CERT_BOUNDED`；**跨零 ⇒ `XM_SIGN_ANY` + `XM_CERT_INCONCLUSIVE`**。
 * @note 端点比较用的是**向外舍入**的端点 ⇒ "端点恰为零"的判定是保守的（宁可说
 *       BOUNDED 也不说 EXACT）⇒ 不会出现"说成正、实际可能是零"的过判。
 * @warning **跨零时不得用球心符号代替真值符号**（16 篇 §4.2 的纪律）——本接口在
 *          跨零时恒返回 `XM_SIGN_ANY`。
 * @see XmVerify_BallAdd()
 */
XmStatus XmVerify_BallSign(const XmBall* b, XmCertResult* res);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_VERIFY_BALL_H */
