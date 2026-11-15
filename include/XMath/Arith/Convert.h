/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Convert.h
 *  模块:   arith（L0 精确与任意精度算术） / convert（跨类型转换）
 *  职责:   L0 四个精确值类型之间的跨类型转换公共 ABI（含与 f64 的互转）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 转换点必须显式给舍入模式**（`txt/XMath/04_L0精确与任意精度算术设计.md
 *      §4.4` 纪律 7）：本头的**每一个**转换入口都带 `XmRnd` 参数，**不存在**不带
 *      舍入模式的重载（连「默认重载」都没有）⇒ 调用点永远看得见自己用的是哪个
 *      模式，不存在隐式默认。
 *
 *      **R2 精确转换也要带模式，但要写明它何时无损**：有些转换在数学上是**恒精确**
 *      的（如二进有理数 → 有理数），模式不改变结果；这类入口**仍然**带 `XmRnd`，
 *      并在本头逐条写明「模式在本路径上不改变结果」以及「何时无损」——纪律 7 的
 *      目的是让调用点**看得见**转换的语义，而不是为了制造出差异。
 *
 *      **R3 转换的误差界用 `XmErrBound` 表达，且**必填**（03 篇 §8 范式 1 第 2 条
 *      「误差界出参必填，不允许『可空即表示不要』」；§3.3「`value` 与 `err` 均为
 *      必填出参」）：本头的**每一个**转换入口都带 `err` 出参，**传 NULL ⇒
 *      `XM_BAD_PARAM`**。误差界取**三档**（§3.1 / §3.3）：① **未发生任何舍入** ⇒
 *      `{0, 0}`（**只**表示精确）；② 发生舍入且**精度未退化** ⇒ **有限绝对界**
 *      （`abs` 给出、`rel` 恒 0；调用方按 D-22 的 `max(abs, rel×|值|)` 口径折算）；
 *      ③ 该值的精度**曾被降级**（请求 p > 53、实际按 53 位算）⇒ `{+inf, +inf}`
 *      （**误差界未知**，不是「精确」也不是「算得准」）。
 *
 *      **R4 值域外判 `XM_DOMAIN`，不静默截断**：真值超出目标类型的可表示范围
 *      （溢出 / 下溢 / 无穷大）⇒ `XM_DOMAIN`；表示能力边界（幅值上限）⇒
 *      `XM_UNSUPPORTED`；两者必须可区分（04 篇 §4.3 纪律 5 第 5 条）。
 *
 *      **R5 本头不重复声明别处的符号**（04 篇 §6 锚点 22）：`XmBigInt_ToDouble` /
 *      `XmRational_ToDouble` 已在 `XMath/Arith/BigInt.h` / `Rational.h` 声明
 *      （历史落位），本头**不再声明**它们；本头只声明**新增**的跨类型入口。
 *
 *      **R6 出参是「新建句柄」，本层不释放出参原有的句柄**：凡以 `XmBigInt*` /
 *      `XmRational*` / `XmFixed*` / `XmBigReal*` 为出参的入口，成功时都**新建**
 *      句柄并写入出参；调用方复用同一个出参变量前**必须先释放旧句柄**。
 *
 *      **R7 舍入模式的单一权威（2026-10-24 rev2，M4 整改；2026-10-25 rev5 收窄）**：
 *      本头**凡以 `XmBigReal` 为出参**的入口，其 `rnd` **入参**是本次操作的**唯一
 *      权威**——它**覆盖**操作数自身携带的模式（`XmBigReal_GetRnd` 可查），
 *      **不存在**「两个来源取哪个」的歧义；**结果句柄携带的模式恒等于该入参**
 *      （`XmBigReal_GetRnd` 可复核）⇒ 同一输入 + 同一模式 ⇒ 同一结果
 *      （03 篇 §6 的位级可复现）。
 *      ⚠ **收窄理由（2026-10-25 rev5；台账 A-169）**：rev2 的原文是「本头**每个
 *      入口**」⇒ **过宽**：本头有 **5** 个入口的**结果不是 `XmBigReal` 句柄**
 *      （`XmBigReal_ToDouble` / `XmBigReal_ToBigInt` / `XmBigReal_ToRational` /
 *      `XmBigReal_ToFixed` / `XmFixed_ToDouble`）⇒ 它们**没有**「结果句柄携带的
 *      模式」可言 ⇒ R7 对它们**空转** ⇒ 现收窄为「凡以 `XmBigReal` 为**出参**的
 *      入口」。⇒ 收窄**只改承诺面**（原措辞在这 5 个入口上本就无实质约束），
 *      **签名与 ABI 零漂移**。
 *
 *      **R8 本头的模式来源边界（2026-10-25 rev5 补登；台账 A-169）**：本头**每个**
 *      入口都**带** `XmRnd` 入参（盒式头 R1）⇒ 模式**从不**由源句柄继承。
 *      ⇒ 两类入口的模式的**唯一权威**分别是：① 结果是 `XmBigReal` 句柄者 ⇒
 *      **入参 `rnd`**（R7）；② 结果**不是** `XmBigReal` 句柄者（上面那 **5** 个）
 *      ⇒ **入参 `rnd` 仍决定该次转换的舍入行为**（定向模式在此**确实生效**，
 *      见各入口的 `@note`），只是**没有**句柄可以携带模式可查 ⇒ 调用方**不得**
 *      用「结果的模式」反查这 5 个入口的舍入行为（它们的模式语义写在各自的
 *      `@note` 里：有效位长 ≤ 53 时**恒精确**、模式不改变结果）。
 *      ⇒ **本头不存在**「模式继承自源句柄」的入口（与 `BigReal.h` 的 `Neg` /
 *      `Abs` 相反 —— 那两个入口**没有** `XmRnd` 入参，模式继承自源句柄）。
 *
 *      **R9 两构型与「53 位」的读法（2026-11-15 rev6，W-R12-BIGNUM 落地 MPFR 后端）**：
 *      本头描述的是**两个编译构型**的**并集**承诺：① **回退构型**
 *      （未编译 MPFR 后端，本仓默认）⇒ 按 03 篇 §7 退回 f64，实数**实际精度
 *      53 位**；② **MPFR 构型**（已编译 MPFR 后端）⇒ 由 MPFR 后端承担**正确舍入**
 *      的多精度内核，实数**实际精度上限 65536 位**。⇒ 本头各 `@note` 里出现的
 *      「本构型恒为 53」「MPFR 后端未落地」一律指**回退构型**；**唯一权威**是
 *      `XmBigReal_MaxPrecision()` 的返回值。⚠ 注意区分两类「53」：**f64 的 53 位
 *      尾数**（恒定，与构型无关）与**实数的 53 位精度**（随构型而变）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、arith/bigint、arith/rational、arith/fixed、
 *          arith/bigreal
 *  导出:   XmBigReal_ToDouble、XmBigReal_SetFromDouble、XmFixed_ToDouble、
 *          XmBigReal_SetFromBigInt、XmBigReal_SetFromRational、
 *          XmBigReal_SetFromFixed、XmBigReal_ToBigInt、XmBigReal_ToRational、
 *          XmBigReal_ToFixed
 *  不变量: 失败路径不改写任何出参（含 err 与被修改的值）；XM_OVERFLOW 路径写入需求数
 *  线程:   immutable（无全局可变状态；句柄本身不作线程共享）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（W-L1：L0-Arith 跨类型转换族，转换点显式舍入模式）
 *      2026-10-24  rev2  M1/M2/M3/M4 整改：`err` 出参改**必填**（NULL ⇒
 *                      `XM_BAD_PARAM`）；误差界改**三档**（精确 / 有限界 / 退化未知）；
 *                      `XmBigReal_ToDouble` 与 `XmFixed_ToDouble` **新增** `err`
 *                      出参（03 篇 §8 范式 1：近似值入口必须带）；写明舍入模式的
 *                      单一权威（入参覆盖操作数携带的模式；结果携带入参模式）
 *      2026-10-25  rev3  W-N4a：补登记 `XmBigReal_ToDouble` / `XmFixed_ToDouble` 的
 *                      `@retval XM_OOM`（实现真会返回的码）；并写明
 *                      `XmBigReal_SetFromRational` 的零分子（0/1）契约与
 *                      「本函数不存在 `XM_DOMAIN` 路径」（根因修复在调用点，
 *                      签名与既有 `@retval` 行**未动**）
 *      2026-10-25  rev4  W-N4h 补修：写明四个 `SetFrom*` 入口的**模式语义**——
 *                      成功后**结果句柄携带的模式恒等于入参 `rnd`**（R7）；
 *                      并订正 `XmBigReal_SetFromDouble` 的 `@note`（原文
 *                      "精度与模式不变"与"模式被入参覆盖"自相矛盾 ⇒ 改为
 *                      "精度不变、模式变为入参"）。**签名零变更**（零 ABI 漂移）
 *      2026-10-25  rev5  W-N6c（台账 **A-169** 承诺面缺口，**纯注释**）：① R7 由
 *                      「本头每个入口」**收窄**为「凡以 `XmBigReal` 为**出参**的
 *                      入口」——原措辞对 `ToDouble` / `ToBigInt` / `ToRational` /
 *                      `ToFixed` / `XmFixed_ToDouble` 这 **5** 个「结果不是
 *                      `XmBigReal` 句柄」的入口**空转**；② 新增 **R8** 写明本头的
 *                      **模式来源边界**（这 5 个入口的入参 `rnd` 仍决定舍入行为，
 *                      只是**没有**句柄可携带模式可查）。**签名零变更**（零 ABI 漂移）
 *============================================================================*/
#ifndef XMATH_ARITH_CONVERT_H
#define XMATH_ARITH_CONVERT_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Rational.h"
#include "XMath/Arith/Fixed.h"
#include "XMath/Arith/BigReal.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 实数转 double。[STABLE]
 * @param[in]  v   实数句柄。
 * @param[in]  rnd 转换的舍入模式（XM_RND_* 之一；**本次操作的唯一权威**，见盒式头 R7）。
 * @param[out] out 转换结果（失败时不写）。
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1 第 2 条）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空、out 为空、**err 为空**，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_DOMAIN    值域外：真值超出 double 的可表示范围（**上溢**：舍入后
 *                       `> DBL_MAX`；**下溢**：真值落在**次正规区间**，含「舍入后
 *                       为 0」）。次正规区间整体判域外，与 `XmRational_ToDouble`
 *                       的既有口径一致（避免同一数学量在两条路径上给出不同结果）。
 * @retval XM_OOM       内存不足：尾数副本分配失败。
 * @retval XM_NUMERIC   数值失效：内部尾数不变量破缺（**仅 MPFR 构型可达**）。
 * @note **可判定的契约**：`v == 0` ⇒ `*out == 0.0`（**正零**，位模式
 *       `0x0000000000000000`；本层没有 `-0` 形态）。
 * @note **误差界的口径（三档，03 篇 §3.1 / §3.3）**：① **未发生任何舍入** ⇒
 *       `err = {0, 0}`（**只**表示精确）——**判据**（2026-10-24 rev2，V2-003 同口径
 *       复核）：实数的尾数恰有 `prec` 位**有效位** ⇒ 该值能在 f64 中精确表示 ⟺
 *       `prec ≤ 53`（**回退构型恒成立**：实数实际精度 53 位；MPFR 构型下本档的
 *       判据**不**恒成立 ⇒ 落二档，见 R9）且指数
 *       落在 double 的**正规**区间内 ⇒ 本档；② 发生舍入且**精度未退化** ⇒
 *       `err.abs = k·ulp(*out)`（`k` = ½（就近）或 1（定向），
 *       `ulp` = `2^(exp2 − 53)`）、`err.rel = 0`；③ 该值的精度**曾被降级**
 *       （请求 p > 53、实际按 53 位算，见 `XmBigReal_SetPrec`）⇒
 *       `err = {+inf, +inf}`（**误差界未知**）。
 * @note ⚠ **禁止用 0 冒充精确**：MPFR 构型（`prec > 53`）下实数**一般不可判定为
 *       精确** ⇒ 那时本入口必须落在**有限界**档（`prec > 53` ⇒ 舍入必然发生 ⇒
 *       `rounded.exact == false`）⇒ **不得**为了让界好看而写 `{0, 0}`。
 * @note **回退构型下舍入模式不改变结果**：实数实际精度 53 位
 *       ⇒ 幅值在 double 范围内时该值**必被 double 精确表示**（无舍入发生）。
 *       模式仍然**必须**显式给出（纪律 7）：MPFR 构型（p > 53）下它会生效。
 * @warning 失败时不写 out 与 err（22 篇 §3.1）。
 * @see XmBigReal_SetFromDouble(), XmBigInt_ToDouble()
 */
XmStatus XmBigReal_ToDouble(const XmBigReal v, XmRnd rnd, double* out, XmErrBound* err);

/**
 * @brief 由 double 覆写实数的值。[STABLE]
 * @param[in] v   实数句柄（其精度决定结果的精度；就地覆写）。
 * @param[in] x   源值。
 * @param[in] rnd 转换的舍入模式（XM_RND_* 之一；**本次操作的唯一权威**，见盒式头 R7）。
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1 第 2 条）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空、**err 为空**，或 rnd 不是合法的 XmRnd 值，或 x 是 NaN。
 * @retval XM_DOMAIN    x 是 ±Inf（**值域外**）：本类型的表示里**没有**无穷大
 *                       （零是唯一特殊的值）⇒ 无穷大不是本类型的可表示值。
 * @retval XM_OOM       尾数分配失败（此时**值不变**）。
 * @retval XM_NUMERIC   数值失效：内部尾数不变量破缺（**仅 MPFR 构型可达**）。
 * @note NaN 入参判坏参数（03 篇 §5.1：NaN 不携带任何信息）。
 * @note 覆写是**就地**的：成功时 v 的值变为 x 按模式舍入到 v 的精度的结果，
 *       v 的**精度不变**；v 携带的**模式变为本次入参 `rnd`**（R7：入参是本次
 *       操作的**唯一权威**，`XmBigReal_GetRnd` 可复核）。
 * @note **误差界的口径（三档）**：① x 在 v 的精度下**可精确表示** ⇒ `err = {0, 0}`
 *       （**只**表示精确）；② 发生舍入且精度未退化 ⇒ `err.abs = k·ulp_p(结果)`
 *       （`k` = ½（就近）或 1（定向），`ulp_p` = `2^(exp2 − prec)`）、`err.rel = 0`
 *       ——本路径的帧值**就是**真值（无对齐截断）⇒ 误差**只有**末步舍入这一项；
 *       ③ v 的精度**曾被降级** ⇒ `err = {+inf, +inf}`。
 * @warning 失败时不改变 v，也不写 err（22 篇 §3.1）。
 * @see XmBigReal_ToDouble()
 */
XmStatus XmBigReal_SetFromDouble(XmBigReal v, double x, XmRnd rnd, XmErrBound* err);

/**
 * @brief 定标数转 double。[STABLE]
 * @param[in]  v   定标数句柄。
 * @param[in]  rnd 转换的舍入模式（XM_RND_* 之一；**本次操作的唯一权威**，见盒式头 R7）。
 * @param[out] out 转换结果（失败时不写）。
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1 第 2 条）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空、out 为空、**err 为空**，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_OOM       内存不足：定标数尾数分配失败。
 * @note **模式何时生效**：定标数的幅值单位数是 64 位整数 ⇒ **有效位长 > 53**
 *       （有效位 = 剥掉二进制尾随零后的有效数字位）时转换**发生舍入**，此时模式
 *       决定结果；有效位长 ≤ 53 时**恒精确**（模式不改变结果）。
 * @note **误差界的口径（三档）**：① **有效位长 ≤ 53** ⇒ 值**精确可表示**
 *       （f64 有 53 位有效尾数）⇒ `err = {0, 0}`；② 发生舍入 ⇒
 *       `err.abs = k·ulp(*out)`（`k` = ½（就近）或 1（定向），`ulp` = `2^(exp2 − 53)`）、
 *       `err.rel = 0`；③ **不适用**——定标数**没有精度退化**的概念
 *       （它的幅值单位数是 64 位整数，不是「请求的精度」）。
 * @note ⚠ **判据是「有效位长」而不是「|units| ≤ 2^53」**（2026-10-24 rev2，
 *       V2-003 同口径复核）：`units = 2^60` 的有效位长是 **1** ⇒ 值**精确可表示**
 *       ⇒ 落在第一档；若按「`|units| ≤ 2^53`」判，它会被误判成「发生了舍入」
 *       ⇒ **精确信号丢失**（与 `XmBigInt_ToDouble` 的同款修正）。
 * @note **「没有值域外分支」≠「恒精确」（两条独立的性质，不得互相推导）**：
 *       定标数的幅值 ≤ 2^63−1、小数位 ≤ 63 ⇒ 真值必落在 double 的**正规**区间内 ⇒
 *       **本函数不存在 `XM_DOMAIN` 路径**（这是**能力边界**的结果，不是「忘了实现」；
 *       `retvallist` 门禁亦因此不承诺该码）；而 `|units| > 2^53` 时转 double
 *       **必然发生舍入** ⇒ 其 `err` 是**有限界**（第二档），**不是**恒 `{0, 0}`。
 * @warning 失败时不写 out 与 err（22 篇 §3.1）。
 * @see XmBigReal_ToDouble()
 */
XmStatus XmFixed_ToDouble(const XmFixed v, XmRnd rnd, double* out, XmErrBound* err);

/**
 * @brief 由整数覆写实数的值。[STABLE]
 * @param[in] v   实数句柄（其精度决定结果的精度；就地覆写）。
 * @param[in] src 源整数句柄。
 * @param[in] rnd 转换的舍入模式（XM_RND_* 之一；**本次操作的唯一权威**，见盒式头 R7）。
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1 第 2 条）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v / src 为空、**err 为空**，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_OOM       尾数分配失败（此时**值不变**）。
 * @retval XM_NUMERIC   数值失效：内部尾数不变量破缺（**仅 MPFR 构型可达**）。
 * @note **何时无损**：整数的幅值位数 ≤ v 的精度时，该转换**逐位精确**（无舍入
 *       发生）⇒ `err` 为 `{0, 0}` ⇒ 结果可判定为精确（04 篇 §4.4 纪律 8）。
 *       位数 > v 的精度时按模式舍入 ⇒ `err.abs = k·ulp_p(结果)`（`k` = ½（就近）
 *       或 1（定向））、`err.rel = 0`——**本路径是单项**：被丢弃的低位在**保护位
 *       之下** ⇒ 真值落在「帧值 + r」且 `r < ½·ulp_p`，而舍入判定**已把 r 计入**
 *       （粘滞位）⇒ 就近取整的误差 ≤ ½·ulp_p（恰在中点时取偶 ⇒ 误差**恰为**
 *       ½·ulp_p），定向模式的误差 ≤ 1·ulp_p。
 * @note 整数是**精确值** ⇒ 本转换的输入侧没有误差；唯一的误差来源是舍入。
 * @note **退化档**：v 的精度**曾被降级**（请求 p > 53）⇒ `err = {+inf, +inf}`。
 * @note **成功后 v 携带的模式恒等于入参 `rnd`**（R7）：入参是本次操作的唯一权威，
 *       v 携带的旧模式**不参与**本次舍入，也**不残留**在结果句柄上。
 * @warning 失败时不改变 v，也不写 err（22 篇 §3.1）。
 * @see XmBigReal_ToBigInt()
 */
XmStatus XmBigReal_SetFromBigInt(XmBigReal v, const XmBigInt src, XmRnd rnd, XmErrBound* err);

/**
 * @brief 由有理数覆写实数的值。[STABLE]
 * @param[in] v   实数句柄（其精度决定结果的精度；就地覆写）。
 * @param[in] src 源有理数句柄。
 * @param[in] rnd 转换的舍入模式（XM_RND_* 之一；**本次操作的唯一权威**，见盒式头 R7）。
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1 第 2 条）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v / src 为空、**err 为空**，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_OOM       尾数分配失败（此时**值不变**）。
 * @retval XM_NUMERIC   数值失效：内部尾数不变量破缺（**仅 MPFR 构型可达**）。
 * @note **何时无损**：有理数的值是 `分子/分母`；当它在 v 的精度下可精确表示时
 *       （例如分母是 2 的幂且分子位数足够小），本转换**逐位精确** ⇒ `err` 为
 *       `{0, 0}`；否则按模式舍入 ⇒ `err.abs = 2^(帧 LSB) + k·ulp_p(结果)`
 *       （`k` = ½（就近）或 1（定向））、`err.rel = 0`——**本路径是两项**：长除法
 *       的**余数**是真实存在的残差（不被舍入判定完全吸收）⇒ 不可省略第一项。
 * @note 有理数是**精确值** ⇒ 输入侧没有误差；唯一的误差来源是舍入。
 * @note **退化档**：v 的精度**曾被降级**（请求 p > 53）⇒ `err = {+inf, +inf}`。
 * @note **成功后 v 携带的模式恒等于入参 `rnd`**（R7）：入参是本次操作的唯一权威，
 *       v 携带的旧模式**不参与**本次舍入，也**不残留**在结果句柄上。
 * @note **零分子（规范形 0/1）是合法输入**（2026-10-25 rev3，W-N4a 根因修复）：它的
 *       数学值是 0 ⇒ 结果是**精确**的正零（本类型**不存在 -0**；未发生任何舍入 ⇒
 *       `err = {0, 0}`，精度**退化**时按第三档给 `{+inf, +inf}`）⇒ **不判值域外**。
 * @note **本函数不存在 `XM_DOMAIN` 路径**（2026-10-25 rev3）：有理数的分母恒 > 0
 *       （分母为零在构造点就被 `XM_DOMAIN` 拦下 ⇒ 分母为零的有理数**造不出来**）⇒
 *       除帧的「除数为零」守卫在本路径上不可达；零分子在**调用除帧之前**已被拦下
 *       并走「精确 0」路径 ⇒ 合法输入只会得到 `XM_OK`（或 `XM_BAD_PARAM` / `XM_OOM`）。
 * @warning 失败时不改变 v，也不写 err（22 篇 §3.1）。
 * @see XmBigReal_ToRational()
 */
XmStatus XmBigReal_SetFromRational(XmBigReal v, const XmRational src, XmRnd rnd,
                                    XmErrBound* err);

/**
 * @brief 由定标数覆写实数的值。[STABLE]
 * @param[in] v   实数句柄（其精度决定结果的精度；就地覆写）。
 * @param[in] src 源定标数句柄。
 * @param[in] rnd 转换的舍入模式（XM_RND_* 之一；**本次操作的唯一权威**，见盒式头 R7）。
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1 第 2 条）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v / src 为空、**err 为空**，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_OOM       尾数分配失败（此时**值不变**）。
 * @retval XM_NUMERIC   数值失效：内部尾数不变量破缺（**仅 MPFR 构型可达**）。
 * @note **何时无损**：定标数的值是 `units × 2^-frac_bits`，当它在 v 的精度下可
 *       精确表示时本转换**逐位精确** ⇒ `err` 为 `{0, 0}`；否则按模式舍入 ⇒
 *       `err.abs = k·ulp_p(结果)`（`k` = ½（就近）或 1（定向））、`err.rel = 0`
 *       ——**本路径是单项**：帧值**就是**真值（无对齐截断）⇒ 误差只有末步舍入。
 * @note **退化档**：v 的精度**曾被降级**（请求 p > 53）⇒ `err = {+inf, +inf}`。
 * @note **成功后 v 携带的模式恒等于入参 `rnd`**（R7）：入参是本次操作的唯一权威，
 *       v 携带的旧模式**不参与**本次舍入，也**不残留**在结果句柄上。
 * @warning 失败时不改变 v，也不写 err（22 篇 §3.1）。
 * @see XmBigReal_ToFixed()
 */
XmStatus XmBigReal_SetFromFixed(XmBigReal v, const XmFixed src, XmRnd rnd, XmErrBound* err);

/**
 * @brief 实数转整数（**按模式取整**）。[STABLE]
 * @param[in]  v   实数句柄。
 * @param[in]  rnd 取整模式（XM_RND_* 之一；**本次操作的唯一权威**，见盒式头 R7）。
 * @param[out] out 新建的整数句柄（失败时不写）。
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1 第 2 条）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v / out 为空、**err 为空**，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_UNSUPPORTED 取整结果的幅值超出本构型的整数幅值上限
 *                       （`XmBigInt_MaxBits()`，65536 位；表示能力边界）。
 * @retval XM_OOM       尾数分配失败。
 * @retval XM_NUMERIC   数值失效：内部尾数不变量破缺（**仅 MPFR 构型可达**）。
 * @note **各模式的取整含义**：`XM_RND_NEAREST_EVEN` 就近取整（中点取偶）；
 *       `XM_RND_TOWARD_ZERO` 向零截断；`XM_RND_TOWARD_POS` 向 +∞（ceil）；
 *       `XM_RND_TOWARD_NEG` 向 -∞（floor）；`XM_RND_AWAY_FROM_ZERO` 远离零。
 * @note **误差界的口径（三档）**：① 原值**本来就是整数**（取整未发生任何舍入）⇒
 *       `err = {0, 0}`（**只**表示精确）；② 发生取整 ⇒ `err.abs = 1`（整数网格的
 *       ulp = 1；就近取整的实际上界是 ½，定向模式是 1 ⇒ 取 1 是安全值）、
 *       `err.rel = 0`；③ v 的精度**曾被降级** ⇒ `err = {+inf, +inf}`。
 * @warning 失败时不写 out 与 err（22 篇 §3.1）。
 * @see XmBigReal_SetFromBigInt()
 */
XmStatus XmBigReal_ToBigInt(const XmBigReal v, XmRnd rnd, XmBigInt* out, XmErrBound* err);

/**
 * @brief 实数转有理数（**恒精确**）。[STABLE]
 * @param[in]  v   实数句柄。
 * @param[in]  rnd 转换的舍入模式（XM_RND_* 之一；**本路径上不改变结果**；
 *                     **本次操作的唯一权威**，见盒式头 R7）。
 * @param[out] out 新建的有理数句柄（失败时不写）。
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1 第 2 条）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v / out 为空、**err 为空**，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_UNSUPPORTED 分子或分母超出本构型的有理数幅值边界（各 ≤ 64 位，
 *                       `XmRational_MaxBits()`；表示能力边界）。
 * @retval XM_OOM       尾数分配失败。
 * @retval XM_NUMERIC   数值失效：内部尾数不变量破缺（**仅 MPFR 构型可达**）。
 * @note **为什么恒精确**：实数的值是 `M × 2^k`（M 为整数）⇒ 它本身就是有理数
 *       ⇒ 转换**没有舍入**⇒ 模式不改变结果（仍按纪律 7 **显式**给出）。
 * @note **误差界的口径**：本转换**恒精确** ⇒ 未退化时恒为 `err = {0, 0}`
 *       （**只**表示精确）；v 的精度**曾被降级**时为 `err = {+inf, +inf}`。
 * @note **为什么仍要带模式**：纪律 7 的目的是让调用点**看得见**转换语义；未来
 *       若实数的精度超过 53 位（MPFR 构型），本路径可能不再是恒精确 ⇒ 届时
 *       模式的含义需重新定义（**本篇不承诺**那时的行为）。
 * @warning 失败时不写 out 与 err（22 篇 §3.1）。
 * @see XmBigReal_SetFromRational()
 */
XmStatus XmBigReal_ToRational(const XmBigReal v, XmRnd rnd, XmRational* out, XmErrBound* err);

/**
 * @brief 实数转定标数（**按模式舍入**到给定小数位）。[STABLE]
 * @param[in]  v         实数句柄。
 * @param[in]  frac_bits 目标定标数的二进制小数位数，取值 0..63。
 * @param[in]  rnd       舍入模式（XM_RND_* 之一；**本次操作的唯一权威**，见盒式头 R7）。
 * @param[out] out       新建的定标数句柄（失败时不写）。
 * @param[out] err       误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1
 *                       第 2 条）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v / out 为空、**err 为空**，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_UNSUPPORTED frac_bits 超出定标数可表示的小数位数范围（0..63）。
 * @retval XM_NUMERIC    结果的幅值装不下（溢出可检测，**不饱和**）。
 * @retval XM_OOM       尾数分配失败。
 * @note **精度语义**：转换到定标数会**丢掉**小数位以下的部分 ⇒ 一般是有损的 ⇒
 *       `err` 如实反映。
 * @note **误差界的口径（三档）**：① 真值恰是该小数位下的定点数（**未发生任何
 *       舍入**）⇒ `err = {0, 0}`；② 发生舍入 ⇒ `err.abs = 2^-frac_bits`（定点网格
 *       的 ulp；就近取整的实际上界是 ½，取 1 是安全值）、`err.rel = 0`；
 *       ③ v 的精度**曾被降级** ⇒ `err = {+inf, +inf}`。
 * @warning 失败时不写 out 与 err（22 篇 §3.1）。
 * @see XmBigReal_SetFromFixed()
 */
XmStatus XmBigReal_ToFixed(const XmBigReal v, int32_t frac_bits, XmRnd rnd, XmFixed* out,
                            XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_ARITH_CONVERT_H */
