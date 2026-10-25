/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Elementary.h
 *  模块:   special（L7 特殊函数） / elementary（初等函数族）
 *  职责:   正确舍入档的 exp / log / sin / cos / pow 与族级档的其余初等函数
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **全部超越函数自研，不调用系统 libm**（03 篇 §6.2 / D-04）：各家 libm 的
 *      末位 1–2 ulp 差异是常态，直接调用即破坏"同一输入逐位相同"的位级可复现
 *      承诺。本族的多项式系数、归约常量与求值骨架全部在本层内固定。
 *
 *      **exp / log / sin / cos 走正确舍入档（11 篇 §4.15 的 RLIBM 范式）**：逼近
 *      的是"正确舍入结果"而非真值，实现上采用**双双精度**内核（hi+lo 约 106 位）
 *      + 足够高次的 Taylor/级数。**内核逼近残差（实测口径，见
 *      `src/Special/Elementary/Internal/XmI_Elementary.hpp` 各核的 @return）**：
 *      exp 核 <= 2^-99、log 核 <= 2^-104、sin/cos 核 <= 2^-100（相对；sin/cos
 *      另给绝对 <= 2^-100）⇒ f32 档的「跨舍入中点概率」<= 2^-75 ~ 2^-80
 *      ⇒ 「0.5·ulp(值)」的自报界**可由该声明推出**（此前文档写的是 2^-30，
 *      按中点间距 2^-24 只能推出 2^-6 ⇒ **不可证**；该算式已订正）。
 *      断言形态是"与 MPFR 正确舍入结果**逐位相等**"而非"误差 <= 1 ulp"。
 *
 *      **其余函数走族级 ULP 档**（11 篇 §2.1 的"族级默认档：良态特殊函数 2–8
 *      ULP"）：tan / asin /
 *      acos / atan / atan2 / sinh / cosh / tanh / pow 的误差界按 ulp 给出，
 *      档位随实现实测确定并写在本头注释里；**pow 明确不在正确舍入承诺内**
 *      （11 篇 §4.15 把 pow 列入正确舍入，但 pow 的正确舍入在 x、y 接近 1 或
 *      结果接近中点时需要 > 1200 位中间精度，本批未实现该路径 ⇒ 偏差已登记）。
 *
 *      **f32 与 f64 两档同源**（03 篇 §8 范式 6）：两档由**同一份模板实例化**
 *      产生，切换点与定义域判定逐条同构，只有精度目标不同；**正确舍入档**
 *      （exp / log / sin / cos 及其 f32 档）的最终舍入是**单次**舍入（不经 f64
 *      结果二次舍入而来，否则全域有约 8 个点错舍入）。
 *      ⚠ **2026-10-25 登记（X 类残留扫描，W-N5c）**：上述"单次舍入"**只对正确
 *      舍入档成立**。**族级 ULP 档**（tan / asin / acos / atan / atan2 / sinh /
 *      cosh / tanh / pow）的 f32 档是**从 f64 中间结果二次舍入**而来（实现侧
 *      5 处 `static_cast<float>(double)`：`SinCos.cpp:116` / `:192`、
 *      `Hyperbolic.cpp:70`、`Pow.cpp:164`、`Ortho.cpp:419`）⇒ 该带的 f32 结果
 *      相对真值有约 **2^-29** 概率的错舍入 ⇒ 但它们的误差界是**族级 2–8 ULP**
 *      ⇒ **不构成界违反** ⇒ 本头此前的全文件口径表述**过宽**，此处**按档位收窄**
 *      （**纯注释变更 ⇒ ABI 零漂移**）。处置建议见交付报告的「需负责人处置」节。
 *      ⚠ **2026-10-25 登记（诚实登记，AGENTS.md §2 第 5 条）**：f32 档的取整曾
 *      **恒偏小 1 ulp**（方向判据误用 `sign(a.lo)`，W-N5b 取证：端到端公共 f32
 *      入口 1484/3003 点错、自报界被突破 1484 点）⇒ 本头此前承诺的"单次舍入"
 *      **在修好前未落地**；现已修复（W-N5c），并实测升级为**正确舍入**
 *      （与 MPFR 256 位参照逐位相同，样本集见 11 篇 §4.15 与交付报告）。
 *      `long double` 档按 Q-04 **暂不公开**为独立 ABI 入口。
 *
 *      **`XM_NUMERIC` 只在**实际可达**处登记（2026-10-24 rev2）：本文件逐条判读
 *      后的结论是 —— `XM_NUMERIC` 只对 **Pow**（0^负指数 / 指数溢出 / 连乘溢出）
 *      与 **Tanh**（|x| 越量程门限）成立；**其余入口**（Log / Sin / Cos / Tan /
 *      Asin / Acos / Atan / Atan2）的内核结果在各自合法输入域内**恒有限**（Tan
 *      两档另有一处**存疑**登记，见交付报告）⇒ 实现里那条"结果非有限 ⇒
 *      XM_NUMERIC"的分支**当前不可达** ⇒ ⇒ **公共面不承诺**这些入口返回
 *      `XM_NUMERIC`（把它写进 `@retval` 就是**扩大承诺面**，比漏登记更糟 ——
 *      26 篇 A-144 / 28 篇 D-81 反向风险 ①）⇒ 逐条判读表与实测证据见本波交付
 *      报告。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、core/status（XmStatus）
 *  导出:   XmSpecial_Exp / ExpF、Log / LogF、Sin / SinF、Cos / CosF、Tan / TanF、
 *          Pow / PowF、Asin / AsinF、Acos / AcosF、Atan / AtanF、Atan2 / Atan2F、
 *          Sinh / SinhF、Cosh / CoshF、Tanh / TanhF
 *  不变量: ① err 为空指针 ⇒ 返回 XM_BAD_PARAM 且不写 value；
 *          ② 失败路径不写 value 与 err（22 篇 §3.1）；
 *          ③ NaN 入参 ⇒ XM_BAD_PARAM；运算中产生 NaN ⇒ XM_NUMERIC；
 *          ④ 同输入两次调用的结果逐位相同（03 篇 §6）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O701：L7 特殊函数第一批 —— 初等函数族）
 *      2026-10-24  rev2  **补登记 `XM_NUMERIC`**（26 篇 A-144 的反向判据 `--bidir`
 *                      命中本文件 20 条 ⇒ 逐条判读后确认**真缺口 4 条**）：`Pow` /
 *                      `PowF`（0^负指数 / 指数溢出 / 连乘溢出 / f32 档溢出）与
 *                      `Tanh` / `TanhF`（|x| 越量程门限；实现与 sinh / cosh 共用
 *                      同一条门限）各补 1 条 `@retval XM_NUMERIC`，**写清触发条件**；
 *                      其余 16 条（Log / Sin / Cos / Tan / Asin / Acos / Atan /
 *                      Atan2 两档的 `XM_NUMERIC`）判为**静态可达性过近似**（其中
 *                      Tan 两档另记为**存疑**）⇒ **不补**（见"说明"段；实测
 *                      216 万条记录零命中）⇒ **纯注释变更 ⇒ 公共 API 签名与 ABI
 *                      零漂移**。
 *      2026-10-25  rev3  **同步 f32 档取整语义的实测升级**（W-N5c）：f32 档的
 *                      最终舍入由"单次舍入"（修好前**恒偏小 1 ulp** ⇒ 该承诺在
 *                      修好前**未落地**，此处如实登记）升级为**正确舍入**（实测与
 *                      MPFR 256 位参照逐位相同）；并把"说明"段的内核逼近残差
 *                      2^-30 / 跨中点概率 2^-14 订正为**实测口径** 2^-99 ~ 2^-100 /
 *                      2^-75 ~ 2^-80（原算式与"中点间距 2^-24 相对"不自洽 ⇒
 *                      「0.5·ulp」的自报界在旧声明下**不可证**）⇒ **纯注释变更
 *                      ⇒ 公共 API 签名与 ABI 零漂移**（@retval 码集**未变**：
 *                      本批未新增任何失败码）。
 *      2026-10-25  rev4  **收窄"单次舍入"的承诺面**（W-N5c 的 X 类残留扫描）：该句
 *                      原为**全文件口径**，但**族级 ULP 档**（tan / asin / acos /
 *                      atan / atan2 / sinh / cosh / tanh / pow）的 f32 档是**从 f64
 *                      中间结果二次舍入**而来（实现侧 5 处 `static_cast<float>(double)`）
 *                      ⇒ 该带的 f32 结果相对真值有约 2^-29 概率的错舍入 ⇒ 但其误差界
 *                      是**族级 2–8 ULP** ⇒ **不构成界违反** ⇒ 现**按档位收窄**为
 *                      "正确舍入档成立" ⇒ **纯注释变更 ⇒ 公共 API 签名与 ABI 零漂移**
 *                      （@retval 码集未变）。
 *============================================================================*/
#ifndef XMATH_SPECIAL_ELEMENTARY_H
#define XMATH_SPECIAL_ELEMENTARY_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 自然指数 e^x（正确舍入档）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_NUMERIC   结果溢出（x > 709.78 ⇒ e^x 超出 f64 范围）。
 * @note 误差界为 |真值 - 值| <= 0.5·ulp(值)（**正确舍入**）；下溢到 0 判 XM_OK，
 *       此时绝对误差界取最小正次正规数（03 篇 §5.1"下溢是正常结果"）。
 * @warning 结果溢出时**不写** value 与 err（22 篇 §3.1）。
 * @see XmSpecial_Log, XmSpecial_Pow
 */
XmStatus XmSpecial_Exp(double x, double* value, XmErrBound* err);

/**
 * @brief 自然指数 e^x（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（**f64 口径**）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_NUMERIC   结果溢出（f32 档上限约 88.7）。
 * @note f32 档的最终舍入是**单次舍入**（不由 f64 结果二次舍入而来）；自 2026-10-25
 *       起实测为**正确舍入**（与 MPFR 256 位参照逐位相同）。
 * @see XmSpecial_Exp
 */
XmStatus XmSpecial_ExpF(float x, float* value, XmErrBound* err);

/**
 * @brief 自然对数 ln(x)（正确舍入档）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_DOMAIN     x <= 0（实对数的定义域是 x > 0）。
 * @note 误差界为 |真值 - 值| <= 0.5·ulp(值)（**正确舍入**）。
 * @note x = +Inf 有定义，返回 +Inf（03 篇 §5.1：±Inf 入参依定义域判定）。
 * @see XmSpecial_Exp
 */
XmStatus XmSpecial_Log(double x, double* value, XmErrBound* err);

/**
 * @brief 自然对数 ln(x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（f64 口径）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_DOMAIN     x <= 0。
 * @note f32 档的最终舍入是**单次舍入**（不由 f64 结果二次舍入而来）；自 2026-10-25
 *       起实测为**正确舍入**（与 MPFR 256 位参照逐位相同）。
 * @see XmSpecial_Log
 */
XmStatus XmSpecial_LogF(float x, float* value, XmErrBound* err);

/**
 * @brief 正弦 sin(x)（正确舍入档）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK           求值成功。
 * @retval XM_BAD_PARAM    value / err 为空指针，或 x 为 NaN。
 * @retval XM_UNSUPPORTED  |x| > 2^60（超出 Payne–Hanek 归约的有效域；本批未实现
 *                        大自变量高精度归约，**不返回可能错位一个周期的值**）。
 * @note 误差界为 |真值 - 值| <= 0.5·ulp(值)（**正确舍入**）；归约用三段 π/2。
 * @warning 自变量落在 (2^60, +∞) 时返回 XM_UNSUPPORTED —— 这是**能力边界**，不是
 *          数学上无定义。
 * @see XmSpecial_Cos, XmSpecial_Tan
 */
XmStatus XmSpecial_Sin(double x, double* value, XmErrBound* err);

/**
 * @brief 正弦 sin(x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（f64 口径）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK           求值成功。
 * @retval XM_BAD_PARAM    value / err 为空指针，或 x 为 NaN。
 * @retval XM_UNSUPPORTED  |x| > 2^60。
 * @warning ⚠ **已登记的既有缺口（2026-10-25，W-N5c）**：自变量归约的有效域是
 *          **|x| <= 2^53**（`q = round(x·2/π)` 必须是可精确表示的整数）；
 *          `2^53 < |x| <= 2^60` 时实现**仍返回 XM_OK 但结果失真**（实测：f64 档
 *          sin(2e17) 偏 3.3e4 ulp、sin(1e18) 得 7.76e17（真值 −0.993）；f32 档
 *          SinF(5e17f) 得 1.67e9（真值 −0.109））⇒ 该带的**结果未定义**。
 *          本批**只登记不改契约**（`@retval` 码集未变），处置建议见 11 篇与交付报告。
 * @see XmSpecial_Sin
 */
XmStatus XmSpecial_SinF(float x, float* value, XmErrBound* err);

/**
 * @brief 余弦 cos(x)（正确舍入档）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK           求值成功。
 * @retval XM_BAD_PARAM    value / err 为空指针，或 x 为 NaN。
 * @retval XM_UNSUPPORTED  |x| > 2^60。
 * @note 误差界为 |真值 - 值| <= 0.5·ulp(值)（**正确舍入**）。
 * @warning ⚠ **已登记的既有缺口（2026-10-25，W-N5c）**：自变量归约的有效域是
 *          **|x| <= 2^53**（`q = round(x·2/π)` 必须是可精确表示的整数）；
 *          `2^53 < |x| <= 2^60` 时实现**仍返回 XM_OK 但结果失真**（实测：f64 档
 *          sin(2e17) 偏 3.3e4 ulp、sin(1e18) 得 7.76e17（真值 −0.993）；f32 档
 *          SinF(5e17f) 得 1.67e9（真值 −0.109））⇒ 该带的**结果未定义**。
 *          本批**只登记不改契约**（`@retval` 码集未变），处置建议见 11 篇与交付报告。
 * @see XmSpecial_Sin
 */
XmStatus XmSpecial_Cos(double x, double* value, XmErrBound* err);

/**
 * @brief 余弦 cos(x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（f64 口径）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK           求值成功。
 * @retval XM_BAD_PARAM    value / err 为空指针，或 x 为 NaN。
 * @retval XM_UNSUPPORTED  |x| > 2^60。
 * @warning ⚠ **已登记的既有缺口（2026-10-25，W-N5c）**：自变量归约的有效域是
 *          **|x| <= 2^53**（`q = round(x·2/π)` 必须是可精确表示的整数）；
 *          `2^53 < |x| <= 2^60` 时实现**仍返回 XM_OK 但结果失真** ⇒ 该带的
 *          **结果未定义**。本批**只登记不改契约**（`@retval` 码集未变）。
 * @see XmSpecial_Cos
 */
XmStatus XmSpecial_CosF(float x, float* value, XmErrBound* err);

/**
 * @brief 正切 tan(x)（族级 ULP 档）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK           求值成功。
 * @retval XM_BAD_PARAM    value / err 为空指针，或 x 为 NaN。
 * @retval XM_UNSUPPORTED  |x| > 2^60。
 * @note 误差界按族级档给出（<= 4·ulp(值)）；**不在正确舍入承诺内**。
 * @note 极点附近（cos(x) ≈ 0）误差按条件数放大，误差界如实给出。
 * @see XmSpecial_Sin, XmSpecial_Cos
 */
XmStatus XmSpecial_Tan(double x, double* value, XmErrBound* err);

/**
 * @brief 正切 tan(x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（f64 口径）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK           求值成功。
 * @retval XM_BAD_PARAM    value / err 为空指针，或 x 为 NaN。
 * @retval XM_UNSUPPORTED  |x| > 2^60。
 * @see XmSpecial_Tan
 */
XmStatus XmSpecial_TanF(float x, float* value, XmErrBound* err);

/**
 * @brief 幂 x^y（族级 ULP 档）。[STABLE]
 * @param[in]  x     底数
 * @param[in]  y     指数
 * @param[out] value 函数值；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x / y 为 NaN。
 * @retval XM_DOMAIN     x < 0 且 y 不是整数（实幂无定义）。
 * @retval XM_NUMERIC   结果溢出：① x = 0 且 y < 0（0^负指数 = ±Inf）；② 一般指数
 *                       路径满足 |y·ln|x|| > 709（结果必溢出）；③ 小整数指数的连乘
 *                       路径下 |x|^|y| 超出 f64 量程。
 * @note 误差界按族级档给出（<= 8·ulp(值)）；**11 篇 §4.15 的正确舍入承诺本批
 *       未兑现**（pow 的正确舍入需要远超 106 位的中间精度，偏差已登记）。
 * @note 整数指数走连乘（22 篇 §4：禁 pow(x, 整数)）。
 * @see XmSpecial_Exp, XmSpecial_Log
 */
XmStatus XmSpecial_Pow(double x, double y, double* value, XmErrBound* err);

/**
 * @brief 幂 x^y（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     底数
 * @param[in]  y     指数
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（f64 口径）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x / y 为 NaN。
 * @retval XM_DOMAIN     x < 0 且 y 不是整数。
 * @retval XM_NUMERIC   结果溢出：① x = 0 且 y < 0（0^负指数 = ±Inf）；② 一般指数
 *                       路径满足 |y·ln|x|| > 709（结果必溢出）；③ 小整数指数的连乘
 *                       路径下 |x|^|y| 超出 f32 量程（f64 路径下有限但 f32 档溢出）。
 * @see XmSpecial_Pow
 */
XmStatus XmSpecial_PowF(float x, float y, float* value, XmErrBound* err);

/**
 * @brief 反正弦 asin(x)（族级 ULP 档）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值（弧度）；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_DOMAIN     |x| > 1（实反正弦的定义域是 [-1, 1]）。
 * @note 误差界按族级档给出（<= 4·ulp(值)）；|x| 接近 1 时按条件数放大。
 * @see XmSpecial_Acos, XmSpecial_Atan
 */
XmStatus XmSpecial_Asin(double x, double* value, XmErrBound* err);

/**
 * @brief 反正弦 asin(x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（f64 口径）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_DOMAIN     |x| > 1。
 * @see XmSpecial_Asin
 */
XmStatus XmSpecial_AsinF(float x, float* value, XmErrBound* err);

/**
 * @brief 反余弦 acos(x)（族级 ULP 档）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值（弧度）；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_DOMAIN     |x| > 1。
 * @note 误差界按族级档给出（<= 4·ulp(值)）；用 atan2 形式求值，**不使用
 *       π/2 − asin 形式**（后者在 x 接近 1 时相消）。
 * @see XmSpecial_Asin
 */
XmStatus XmSpecial_Acos(double x, double* value, XmErrBound* err);

/**
 * @brief 反余弦 acos(x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（f64 口径）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_DOMAIN     |x| > 1。
 * @see XmSpecial_Acos
 */
XmStatus XmSpecial_AcosF(float x, float* value, XmErrBound* err);

/**
 * @brief 反正切 atan(x)（族级 ULP 档）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值（弧度）；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @note 误差界按族级档给出（<= 4·ulp(值)）。
 * @see XmSpecial_Atan2, XmSpecial_Asin
 */
XmStatus XmSpecial_Atan(double x, double* value, XmErrBound* err);

/**
 * @brief 反正切 atan(x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（f64 口径）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @see XmSpecial_Atan
 */
XmStatus XmSpecial_AtanF(float x, float* value, XmErrBound* err);

/**
 * @brief 二维象限反正切 atan2(y, x)（族级 ULP 档）。[STABLE]
 * @param[in]  y     纵坐标
 * @param[in]  x     横坐标
 * @param[out] value 函数值（弧度，范围 (-π, π]）；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x / y 为 NaN。
 * @note 误差界按族级档给出（<= 4·ulp(值)）。
 * @note 原点 (0, 0) 的返回值取 0（IEEE 754 推荐的 atan2(0,0) = +0）。
 * @see XmSpecial_Atan
 */
XmStatus XmSpecial_Atan2(double y, double x, double* value, XmErrBound* err);

/**
 * @brief 二维象限反正切 atan2(y, x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  y     纵坐标
 * @param[in]  x     横坐标
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（f64 口径）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x / y 为 NaN。
 * @see XmSpecial_Atan2
 */
XmStatus XmSpecial_Atan2F(float y, float x, float* value, XmErrBound* err);

/**
 * @brief 双曲正弦 sinh(x)（族级 ULP 档）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_NUMERIC   结果溢出（|x| > 710.4）。
 * @note 误差界按族级档给出（<= 4·ulp(值)）；小自变量用级数以避免相消。
 * @see XmSpecial_Cosh, XmSpecial_Tanh
 */
XmStatus XmSpecial_Sinh(double x, double* value, XmErrBound* err);

/**
 * @brief 双曲正弦 sinh(x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（f64 口径）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_NUMERIC   结果溢出。
 * @see XmSpecial_Sinh
 */
XmStatus XmSpecial_SinhF(float x, float* value, XmErrBound* err);

/**
 * @brief 双曲余弦 cosh(x)（族级 ULP 档）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_NUMERIC   结果溢出（|x| > 710.4）。
 * @note 误差界按族级档给出（<= 4·ulp(值)）。
 * @see XmSpecial_Sinh
 */
XmStatus XmSpecial_Cosh(double x, double* value, XmErrBound* err);

/**
 * @brief 双曲余弦 cosh(x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（f64 口径）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_NUMERIC   结果溢出。
 * @see XmSpecial_Cosh
 */
XmStatus XmSpecial_CoshF(float x, float* value, XmErrBound* err);

/**
 * @brief 双曲正切 tanh(x)（族级 ULP 档）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_NUMERIC   |x| > 710.4（量程门限；实现与 sinh / cosh **共用同一条**
 *                       溢出门限 ⇒ tanh 在 |x| > 710.4 时同样判 XM_NUMERIC）。
 * @note 误差界按族级档给出（<= 4·ulp(值)）。
 * @see XmSpecial_Sinh, XmSpecial_Cosh
 */
XmStatus XmSpecial_Tanh(double x, double* value, XmErrBound* err);

/**
 * @brief 双曲正切 tanh(x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（f64 口径）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_NUMERIC   |x| > 89.4（f32 档的量程门限；实现与 sinh / cosh **共用同
 *                       一条**溢出门限 ⇒ tanh 在 |x| > 89.4 时同样判 XM_NUMERIC）。
 * @see XmSpecial_Tanh
 */
XmStatus XmSpecial_TanhF(float x, float* value, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPECIAL_ELEMENTARY_H */
