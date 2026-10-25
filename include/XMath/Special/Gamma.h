/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Gamma.h
 *  模块:   special（L7 特殊函数） / gamma（Γ 族）
 *  职责:   Γ(x) / log|Γ(x)| / 正则化下不完全 Γ 的公开契约面
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **`lgamma` 是一等 API，不是"可选的便利函数"**：Γ(171) 已超出 double 的
 *      表示范围 ⇒ 只给 Γ 会逼调用方自己取对数，而 Γ 在该处根本算不出来 ⇒
 *      本族把 log|Γ(x)| 做成与 Γ **并列**的独立入口（11 篇 §2.2 的硬要求）。
 *
 *      **`Γ` 与 `lgamma` 的取整口径不同**：lgamma 返回 log|Γ(x)| 的**正确舍入**
 *      结果（误差 <= 0.5 ulp）；Γ 返回 Γ(x) 的正确舍入结果，但 Γ 是**带符号**
 *      的量（负半轴上 Γ 在 (−1,0) 为负、在 (−2,−1) 为正）⇒ 符号由反射公式
 *      里的 sin(πx) 决定，并在头注释写死。
 *
 *      **Γ(n) 的整数精确路径**：n <= 18 时 (n−1)! < 2^53 可被 double 精确表示
 *      ⇒ 结果逐位精确（误差界为 0）；19 <= n <= 22 时结果为**正确舍入值**
 *      （误差 <= 0.5 ulp）；n > 22 走一般路径。
 *      ⚠ 11 篇 §4.3 写的是"n <= 22 时双精度可精确表示"，该表述与事实不符
 *      （22! = 1.124e21 >> 2^53，精确表示的上界是 n <= 18）⇒ 偏差已登记。
 *
 *      **误差界按条件数如实放大**（11 篇 §4.3 的 E2）：x 接近负整数（Γ 的极点）
 *      时，|ψ(x)| ≈ 1/|x+n| ⇒ 误差界按该因子放大，**不回报就是不诚实**。
 *
 *      **f32 与 f64 两档同源**（03 篇 §8 范式 6）：两档由**同一份模板实例化**
 *      产生，切换点与定义域判定逐条同构；f32 档的最终舍入是**单次**舍入
 *      （从 DD 结果直接舍入，不由 f64 结果二次舍入）。
 *      ⚠ **2026-10-25 登记（诚实登记，AGENTS.md §2 第 5 条）**：f32 档的取整曾
 *      **恒偏小 1 ulp**（方向判据误用 `sign(a.lo)`，W-N5b 取证）⇒ 本头此前承诺的
 *      "单次舍入"**在修好前未落地**；现已修复（W-N5c），实测升级为**正确舍入**。
 *      `long double` 档按 Q-04 **暂不公开**为独立 ABI 入口。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、core/status（XmStatus）
 *  导出:   XmSpecial_Gamma / GammaF、LGamma / LGammaF、GammaInc / GammaIncF
 *  不变量: ① err 为空指针 ⇒ 返回 XM_BAD_PARAM 且不写 value；
 *          ② 失败路径不写 value 与 err（22 篇 §3.1）；
 *          ③ NaN 入参 ⇒ XM_BAD_PARAM；运算中产生 NaN/Inf ⇒ XM_NUMERIC；
 *          ④ 同输入两次调用的结果逐位相同（03 篇 §6）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O701：L7 特殊函数第一批 —— Γ 族）
 *      2026-10-24  rev2  **补登记 `XM_NUMERIC`**（26 篇 A-144 反向判据 `--bidir`
 *                      命中本文件 2 条 ⇒ 逐条判读确认**真缺口 2 条**）：`GammaInc` /
 *                      `GammaIncF` 各补 1 条 `@retval XM_NUMERIC`，写清触发条件
 *                      （x ≳ 1e29 ⇒ exp 因子的指数超出 exp 内核的可表示范围 ⇒
 *                      中间量溢出；实测 x = 2.5e30 命中）⇒ **纯注释变更 ⇒ 公共
 *                      API 签名与 ABI 零漂移**。
 *      2026-10-25  rev3  **补 f32 档自报界的末位舍入项**（W-N5c）：`LGammaF` /
 *                      `GammaIncF` 的自报界此前**完全没有**计入 f32 的末位舍入
 *                      （rel 分量是 f64 口径的 8u，对 f32 值比 0.5·ulp32 小约
 *                      2^24 倍）⇒ 有效上界（D-22 的 max(abs, rel·|value|)）**小于
 *                      实际误差**；现补 0.5·ulp32(值) 项 ⇒ 两入口的 f32 档自报界
 *                      **成立**（实测违反点 = 0）。
 *                      **同批登记 `GammaF` 的两处同族缺口**：① 一般路径（n > 22）
 *                      同样缺 0.5·ulp32(值) 项 ⇒ 已补；② 整数精确路径对 f32 档
 *                      也填 {0, 0} ⇒ 那是用 0 冒充"精确"（03 篇 §3.1）⇒ f32 档
 *                      改为 n <= 11 真精确（(n−1)! <= 10! < 2^24）、12 <= n <= 22
 *                      给 0.5·ulp32。**纯注释 + 误差界数值变更 ⇒ 公共 API 签名
 *                      与 ABI 零漂移**（@retval 码集**未变**）。
 *============================================================================*/
#ifndef XMATH_SPECIAL_GAMMA_H
#define XMATH_SPECIAL_GAMMA_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 欧拉 Γ 函数 Γ(x)（正确舍入档）。[STABLE]
 * @param[in]  x     自变量（实数；非正整数处为极点）
 * @param[out] value 函数值；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_DOMAIN     x 为非正整数（Γ 的极点，值不存在）或 x = −Inf。
 * @retval XM_NUMERIC   结果溢出（|Γ(x)| 超出 f64 范围，如 x = 200）。
 * @note 误差界按**条件数**放大：|ΔΓ| <= |Γ|·(|ψ(x)|·|Δx| + 8·u)，其中 u 为
 *       double 的单位舍入；极点邻域 |ψ(x)| ≈ 1/|x+n| ⇒ 界如实变宽（11 篇 §4.3）。
 * @note x = +Inf 时 Γ 无有限值 ⇒ 返回 XM_NUMERIC。
 * @note n <= 18 的正整数走**精确阶乘路径**（误差界为 0）；19 <= n <= 22 的
 *       结果为正确舍入值（误差 <= 0.5 ulp）。
 * @warning 溢出或极点时**不写** value 与 err（22 篇 §3.1）。
 * @see XmSpecial_LGamma, XmSpecial_GammaInc
 */
XmStatus XmSpecial_Gamma(double x, double* value, XmErrBound* err);

/**
 * @brief 欧拉 Γ 函数 Γ(x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量（实数；非正整数处为极点）
 * @param[out] value 函数值（f32）；失败时不写
 * @param[out] err   误差上界（**f64 口径**）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_DOMAIN     x 为非正整数或 x = −Inf。
 * @retval XM_NUMERIC   结果溢出。
 * @note f32 档的最终舍入是**单次舍入**（不由 f64 结果二次舍入而来）；自 2026-10-25
 *       起实测为**正确舍入**（与 MPFR 256 位参照逐位相同）。
 * @note n <= 11 的正整数在 f32 档是**真精确**（(n−1)! <= 10! < 2^24 ⇒ 可被 float
 *       精确表示，误差界为 0）；12 <= n <= 22 的结果是**正确舍入**值（误差
 *       <= 0.5·ulp32）——**不得**对 f32 档填 {0, 0}（那是用 0 冒充精确）。
 * @note 一般路径（n > 22）的 f32 档误差界 = |值|·(|ψ(x)|·|x|·u + 8u) + 0.5·ulp32(值)
 *       （末位舍入项必须计入：rel 分量是 f64 口径的 8u，对 f32 值而言比 0.5·ulp32
 *       小约 2^24 倍）。
 * @see XmSpecial_Gamma
 */
XmStatus XmSpecial_GammaF(float x, float* value, XmErrBound* err);

/**
 * @brief log|Γ(x)|（**一等 API**，正确舍入档）。[STABLE]
 * @param[in]  x     自变量（实数；非正整数处为极点）
 * @param[out] value log|Γ(x)|；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_DOMAIN     x 为非正整数（Γ 的极点）或 x = −Inf。
 * @retval XM_NUMERIC   结果溢出（|x| 极大时 log|Γ(x)| 超出 f64 范围）。
 * @note 误差界为 |真值 − 值| <= 0.5·ulp(值) + 1e-20 + |ψ(x)|·|x|·u；极点邻域
 *       |ψ(x)| ≈ 1/|x+n| ⇒ 绝对项如实放大。
 * @note x = +Inf 时 log|Γ(x)| 无有限值 ⇒ 返回 XM_NUMERIC。
 * @warning 极点与溢出时**不写** value 与 err（22 篇 §3.1）。
 * @see XmSpecial_Gamma
 */
XmStatus XmSpecial_LGamma(double x, double* value, XmErrBound* err);

/**
 * @brief log|Γ(x)|（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  x     自变量（实数；非正整数处为极点）
 * @param[out] value log|Γ(x)|（f32）；失败时不写
 * @param[out] err   误差上界（**f64 口径**）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 x 为 NaN。
 * @retval XM_DOMAIN     x 为非正整数或 x = −Inf。
 * @retval XM_NUMERIC   结果溢出。
 * @note f32 档的最终舍入是**单次舍入**（不由 f64 结果二次舍入而来）；自 2026-10-25
 *       起实测为**正确舍入**（与 MPFR 256 位参照逐位相同）。
 * @note f32 档的误差界 = 0.5·ulp32(值) + 1e-20 + |ψ(x)|·|x|·u（**末位舍入项必须
 *       计入**：rel 分量是 f64 口径的 8u，对 f32 值而言比 0.5·ulp32 小约 2^24 倍
 *       ⇒ 不补这一项，有效上界会小于实际误差）。
 * @see XmSpecial_LGamma
 */
XmStatus XmSpecial_LGammaF(float x, float* value, XmErrBound* err);

/**
 * @brief 正则化下不完全 Γ 函数 P(a,x) = γ(a,x)/Γ(a)（正确舍入档）。[STABLE]
 * @param[in]  a     形状参数（a > 0）
 * @param[in]  x     自变量（x >= 0）
 * @param[out] value P(a,x)；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 a / x 为 NaN。
 * @retval XM_DOMAIN     a <= 0（正则化要求 Γ(a) 有限且为正）或 x < 0。
 * @retval XM_NUMERIC   内部中间量非有限：x 极大（≳ 1e29）时，两条路径的 exp 因子
 *                       exp(−x + a·ln x − lgamma(·)) 的**指数**超出 exp 内核的
 *                       Taylor 可表示范围 ⇒ 中间量溢出（失败时不写 value 与 err）。
 * @note 两条路径（11 篇 §3 的"级数 / 连分数"）：x < a+1 走级数
 *       P = exp(−x + a·ln x − lgamma(a+1))·Σ x^n/((a+1)···(a+n))；x >= a+1 走
 *       连分数（modified Lentz）求 Q(a,x)，再由 P = 1 − Q 得到。
 * @note 误差界为 |真值 − 值| <= 截断余项上界 + 8·u（级数路径的余项按
 *       "末项 × 比值/(1−比值)"给出，连分数路径给迭代累积界）。
 * @note x = 0 时 P(a,0) = 0（Γ 的下端在 0 处为 0）。
 * @see XmSpecial_Gamma, XmSpecial_LGamma
 */
XmStatus XmSpecial_GammaInc(double a, double x, double* value, XmErrBound* err);

/**
 * @brief 正则化下不完全 Γ 函数 P(a,x)（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in]  a     形状参数（a > 0）
 * @param[in]  x     自变量（x >= 0）
 * @param[out] value P(a,x)（f32）；失败时不写
 * @param[out] err   误差上界（**f64 口径**）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，或 a / x 为 NaN。
 * @retval XM_DOMAIN     a <= 0 或 x < 0。
 * @retval XM_NUMERIC   内部中间量非有限：x 极大（≳ 1e29）时，两条路径的 exp 因子
 *                       exp(−x + a·ln x − lgamma(·)) 的**指数**超出 exp 内核的
 *                       Taylor 可表示范围 ⇒ 中间量溢出（内部按 f64 计算 ⇒ 与 f64
 *                       档同阈值；失败时不写 value 与 err）。
 * @note f32 档的最终舍入是**单次舍入**（不由 f64 结果二次舍入而来）；自 2026-10-25
 *       起实测为**正确舍入**（与 MPFR 256 位参照逐位相同）。
 * @note f32 档的误差界 = |值|·(截断余项上界 + 8·u) + 0.5·ulp32(值)（**末位舍入
 *       项必须计入**：rel 分量是 f64 口径的 8u，对 f32 值而言比 0.5·ulp32 小约
 *       2^24 倍 ⇒ 不补这一项，有效上界会小于实际误差）。
 * @see XmSpecial_GammaInc
 */
XmStatus XmSpecial_GammaIncF(float a, float x, float* value, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPECIAL_GAMMA_H */
