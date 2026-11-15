/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BigReal.h
 *  模块:   arith（L0 精确与任意精度算术） / bigreal（多精度实数）
 *  职责:   XmBigReal 不透明句柄的公共 ABI：精度与舍入模式、算术、比较、文本化
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 精度与舍入模式**随值**携带**，不是全局状态**（`txt/XMath/04_L0精确与
 *      任意精度算术设计.md §2.2` / §2.4 第 2 条）：全局可变精度意味着「同一份输入
 *      在不同调用顺序下给出不同结果」⇒ 违反 03 篇 §6 的位级可复现。故每个实数
 *      自带 `prec` 与 `rnd` 两个字段，运算结果携带**产生它时用的**模式。
 *
 *      **R2 舍入模式是 XMath 自有的五值枚举，与 MPFR 不构成一一对应**
 *      （04 篇 §2.2 的代码块原文）：MPFR 提供 4 种基本模式，`XM_RND_AWAY_FROM_ZERO`
 *      （远离零）由 XMath 自实现 ⇒ **不得**按 MPFR 的枚举值去查表映射。
 *
 *      **R3 缺后端不得改变语义，退化必须可预知**（04 篇 §4.3 纪律 5）：**回退构型**
 *      （未编译 MPFR 后端 ⇒ `src/Arith/Backend/BigRealMpfr.cpp` 不参与编译）按
 *      03 篇 §7「MPFR 缺后端时退回 f64」落地：**实际精度 53 位**。
 *      `XmBigReal_SetPrec(v, p > 上限, rnd)` **调用成功**（降级到上限），
 *      `XmBigReal_GetPrec` 报告实际精度（不是 p）⇒ 降级是**可预知**的，不是静默的；
 *      需要严格 p 位的调用方走 `XmBigReal_SetPrecExact`（达不到 ⇒ `XM_UNSUPPORTED`）。
 *      调用方**在请求前**查 `XmBigReal_MaxPrecision` 即可知道会不会降级
 *      （**两构型皆然**；该值是**唯一权威**，见 R9）。
 *
 *      **R4 可判定性只来自「无舍入发生」**（04 篇 §4.4 纪律 8）：实数的运算结果
 *      **一般不可判定为精确**；本类型**不设** `XmCert` 出参（那属 03 篇 §4 的
 *      取值语义，不在本层发明）⇒ 改由 `XmErrBound` 出参表达，**三档**（03 篇 §3.1
 *      / §3.3；2026-10-24 rev2，M2 整改）：① **未发生任何舍入** ⇒ `{0, 0}`
 *      （**当且仅当**此时结果可判定为精确）；② 发生舍入且**精度未退化** ⇒
 *      **有限绝对界** `{abs, 0}`（`abs` = 对齐残差上界 + 最后一步舍入上界）；
 *      ③ **精度退化**（该值曾被请求超过本构型上限的精度、实际按上限算）⇒
 *      `{+inf, +inf}`（**误差界未知**：请求精度与实际精度之间的偏差没有一般性
 *      上界 ⇒ **不得**给出看似有限实则无依据的界）。
 *      ⇒ `err` 出参**必填**（03 篇 §8 范式 1 第 2 条「误差界出参必填，不允许
 *      『可空即表示不要』」）：传 NULL ⇒ `XM_BAD_PARAM`。
 *
 *      **R5 转换点必须显式给舍入模式**（04 篇 §4.4 纪律 7）：本头不含任何跨类型
 *      转换入口（那些在 `XMath/Arith/Convert.h`）⇒ 但本头的**算术**入口同样带
 *      显式 `XmRnd`：舍入模式是**结果**的属性（同一对操作数在不同模式下给出
 *      不同结果）⇒ 由调用方在调用点指定最不易误解。**不存在**不带模式的变体。
 *
 *      **R6 公共面一律不透明句柄 + 显式释放，禁浅拷贝**（04 篇 §2.4 第 1 条）：
 *      尾数是可写资源，浅拷贝即双重释放 ⇒ 复制必须走 `XmBigReal_Copy`。
 *      出参是**新建句柄**，本层**不释放**出参变量原先持有的句柄（调用方复用出参
 *      变量前须先释放旧句柄，理由与证据见 `BigInt.h` R5）。
 *
 *      **R7 能力边界如实登记**（04 篇 §4.3 纪律 6）：**回退构型**（无 MPFR 后端）
 *      **不承诺** p > 53 的多精度浮点内核——那里的「53 位」是**能力边界**，不是待补
 *      的 bug；**MPFR 构型**（已编译 MPFR 后端）已由 `src/Arith/Backend/BigRealMpfr.cpp`
 *      承担**正确舍入**的多精度内核，上限抬到 65536 位（见 R9）。
 *
 *      **R8 舍入模式的单一权威（2026-10-24 rev2，M4 整改；2026-10-25 rev4 补边界）**：
 *      每个带 `XmRnd` 的入口的**入参**是本次操作的**唯一权威**——它**覆盖**操作数
 *      自身携带的模式（`XmBigReal_GetRnd` 可查）；**结果句柄携带的模式恒等于该入参**
 *      （`XmBigReal_GetRnd` 可复核）。⇒ **不存在**「入参与操作数携带的模式不一致
 *      时以谁为准」的歧义，也**不存在**「结果该带哪个模式」的歧义；
 *      同一输入 + 同一模式 ⇒ 同一结果（03 篇 §6 的位级可复现）。
 *      ⚠ **边界（2026-10-25 rev4 补登；台账 A-169）**：本条**只管「带 `XmRnd` 的
 *      入口」**。本头**唯一**两个**不带** `XmRnd` 的入口是 `XmBigReal_Neg` 与
 *      `XmBigReal_Abs` ⇒ 它们**确实写模式**（结果句柄携带**源句柄**的模式），但
 *      **不受本条覆盖** ⇒ 其模式的唯一权威是**源句柄**（逐入口的 `@note` 已写明）。
 *      除此之外，本头**没有第三种**模式来源（无隐式默认、无全局态）。
 *
 *      **R9 两构型与「53 位」的读法（2026-11-15 rev6，W-R12-BIGNUM 落地 MPFR 后端）**：
 *      本头描述的是**两个编译构型**的**并集**承诺：① **回退构型**
 *      （未编译 MPFR 后端，本仓默认）⇒ 按 03 篇 §7 退回 f64，**实际精度 53 位**；
 *      ② **MPFR 构型**（已编译 MPFR 后端）⇒ 由 MPFR 后端承担**正确舍入**的多精度
 *      内核，**实际精度上限 65536 位**（与 `XmBigInt_MaxBits()` 同量级）。⇒ 本头各
 *      `@note` 里出现的「53 位」「本构型」一律指**回退构型**；**唯一权威**是
 *      `XmBigReal_MaxPrecision()` 的返回值（调用方在请求前查它即可知道会不会降级）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision（XmErrBound）
 *  导出:   XmRnd、XmBigReal、XmBigReal_Release、XmBigReal_Copy、XmBigReal_New、
 *          XmBigReal_SetPrec、XmBigReal_SetPrecExact、XmBigReal_GetPrec、
 *          XmBigReal_GetRnd、XmBigReal_MaxPrecision、XmBigReal_Sign、
 *          XmBigReal_IsZero、XmBigReal_Add、XmBigReal_Sub、XmBigReal_Mul、
 *          XmBigReal_Div、XmBigReal_Cmp、XmBigReal_Neg、XmBigReal_Abs、
 *          XmBigReal_ToStr
 *  不变量: prec 恒 ≥ 2；尾数最高位规范化置 1；零的唯一表示是 sign == 0；
 *          失败路径不改写任何出参（含 err）；XM_OVERFLOW 路径写入需求长度
 *  线程:   immutable（无全局可变状态；句柄本身不作线程共享）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（W-L1：L0-Arith 多精度实数类型 + 舍入模式枚举）
 *      2026-10-24  rev2  M1/M2/M4 整改：算术入口的 `err` 出参改**必填**
 *                      （NULL ⇒ `XM_BAD_PARAM`）；误差界改**三档**（精确 / 有限
 *                      绝对界 / 退化未知）；写明舍入模式的**单一权威**（入参覆盖
 *                      操作数携带的模式；结果携带入参模式）；补写 `SetPrec` 的
 *                      **降级留痕**与 `Copy` 的**自拷贝**口径；`ToStr` 的两段式
 *                      容量口径与 `XmBigInt_ToStr` 对齐（需求长度**不含** `\0`）
 *      2026-10-25  rev3  W-N4a：补登记 `XmBigReal_ToStr` 的 `@retval XM_OOM`
 *                    （**签名与 ABI 零漂移**，只增承诺面、不改既有 `@retval` 行；
 *                    依据：十进制展开缓冲分配失败时实现真会返回 XM_OOM）
 *      2026-10-25  rev4  W-N6c（台账 **A-169** 承诺面缺口，**纯注释**）：① R8 补
 *                    **边界**——本条只管「带 `XmRnd` 的入口」，`Neg` / `Abs` 是
 *                    本头唯二**不带** `XmRnd` 的入口；② `XmBigReal_Neg` 与
 *                    `XmBigReal_Abs` 各补 `@note`：二者**确实写模式**——结果句柄
 *                    携带**源句柄**的模式（源句柄是唯一权威）。**签名与 ABI 零漂移**
 *============================================================================*/
#ifndef XMATH_ARITH_BIGREAL_H
#define XMATH_ARITH_BIGREAL_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 舍入模式（XMath 自有五值枚举）。[STABLE]
 * @note **与 MPFR 不构成一一对应**：MPFR 提供 4 种基本模式，
 *       `XM_RND_AWAY_FROM_ZERO` 由 XMath 自实现（04 篇 §2.2 的代码块原文）。
 * @note 模式**随值携带**（`XmBigReal` 自带 `rnd` 字段）⇒ 不存在环境态的
 *       「当前舍入模式」⇒ 同一输入 + 同一模式 ⇒ 同一结果（03 篇 §6）。
 */
typedef enum XmRnd {
    XM_RND_NEAREST_EVEN   = 0, ///< 就近取整，中点取偶（默认）
    XM_RND_TOWARD_ZERO    = 1, ///< 向零截断
    XM_RND_TOWARD_POS     = 2, ///< 向 +∞
    XM_RND_TOWARD_NEG     = 3, ///< 向 -∞
    XM_RND_AWAY_FROM_ZERO = 4  ///< 远离零（MPFR 无直接对应项，由 XMath 自实现）
} XmRnd;

/// 多精度实数句柄（**布局私有**，只经 `XmBigReal_*` 接口访问）[STABLE]
/// @note 语义：符号 + 尾数 + 二进制指数 + **有效位精度 p** + 舍入模式；
///       `prec ≥ 2`；尾数最高位规范化置 1；`sign == 0` 表示零（**不存在 -0**）。
/// @note **精度随值携带**（不是全局变量）⇒ 无静态全局可变状态（01 篇 §5）。
/// @note **实际精度上限随构型而变**：回退构型 53 位（MPFR 后端未落地 ⇒ 退回 f64，
///       04 篇 §4.3 能力边界表）、MPFR 构型 65536 位 ⇒ **唯一权威**是
///       `XmBigReal_MaxPrecision()` 的返回值（见盒式头 R9）。
typedef struct XmBigRealOpaque* XmBigReal;

/**
 * @brief 释放实数句柄。[STABLE]
 * @param[in] v 待释放句柄；传 NULL 时无操作（空指针安全）。
 * @return XmStatus 恒返回 XM_OK。
 * @note 句柄及其尾数由本层分配与回收，调用方不得自行释放。
 * @warning 释放后的句柄不得再被使用（悬空句柄的使用是未定义行为）。
 * @see XmBigReal_Copy()
 */
XmStatus XmBigReal_Release(XmBigReal v);

/**
 * @brief 显式复制实数（值语义的安全实现，非浅拷贝）。[STABLE]
 * @param[in]  v   源句柄。
 * @param[out] out 新建的副本（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空或 out 为空。
 * @retval XM_OOM       尾数分配失败。
 * @note 副本与源**互不共享**尾数缓冲：修改其一不影响其二（04 篇 §2.4 纪律 1）。
 * @note 副本携带源值的**精度、舍入模式与降级留痕**（三者随值携带）。
 * @note **自拷贝（`XmBigReal_Copy(v, &v)`）未定义**：本层**不检测**该情形；按本层
 *       「出参是新建句柄、本层不释放出参原有句柄」的口径，调用方**必须先释放**旧
 *       句柄再复用同一个出参变量，否则旧句柄**泄漏**（不会双重释放：尾数不被共享）。
 * @see XmBigReal_Release()
 */
XmStatus XmBigReal_Copy(const XmBigReal v, XmBigReal* out);

/**
 * @brief 新建一个取值为零的实数。[STABLE]
 * @param[in]  prec_bits 有效位精度（位），取值 ≥ 2；**大于本构型上限时降级**到上限。
 * @param[in]  rnd       该值携带的舍入模式（XM_RND_* 之一）。
 * @param[out] out       新建句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_BAD_PARAM prec_bits < 2（04 篇 §2.1 的不变量 `prec ≥ 2`）。
 * @retval XM_OOM       尾数分配失败。
 * @note **精度上限与降级**：本构型上限为 **53 位**（`XmBigReal_MaxPrecision()`）；
 *       请求值大于上限时**调用成功**，实际精度降为上限（**可预知降级**，不是静默
 *       降级）⇒ 需严格精度者改用 `XmBigReal_SetPrecExact`。
 * @note **降级留痕（误差界的第三档）**：请求值大于上限而**降级**时，该值被标记为
 *       「精度曾被降级」⇒ 此后它的运算与转换给出的误差界是 `{+inf, +inf}`
 *       （**误差界未知**：请求精度与实际精度之差没有一般性上界，03 篇 §3.3）；
 *       该留痕在按**可满足**的精度重设（`SetPrec(p ≤ 53)` / `SetPrecExact(p ≤ 53)`）
 *       后**清除** ⇒ 误差界回到有限档。
 * @see XmBigReal_MaxPrecision(), XmBigReal_SetPrec()
 */
XmStatus XmBigReal_New(int32_t prec_bits, XmRnd rnd, XmBigReal* out);

/**
 * @brief 设置精度（**允许降级**）并按该模式重新舍入。[STABLE]
 * @param[in] v         实数句柄。
 * @param[in] prec_bits 目标精度（位），取值 ≥ 2。
 * @param[in] rnd       重新舍入所用的模式（XM_RND_* 之一），同时成为该值携带的模式。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空、prec_bits < 2，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_OOM       重新分配尾数失败（此时**值不变**）。
 * @retval XM_NUMERIC   数值失效：内部尾数不变量破缺（**仅 MPFR 构型可达**）。
 * @note **降级语义**（04 篇 §4.3 纪律 5 第 1、3 条）：`prec_bits` 大于本构型上限
 *       （`XmBigReal_MaxPrecision()`，本构型为 53）时**调用成功**，实际精度降为
 *       上限；`XmBigReal_GetPrec` 报告的是**实际**精度（不是请求值）。
 * @note **精确性**：重新舍入**可能**改变值（当原值在新精度下不可精确表示时）。
 * @note **降级留痕**：`prec_bits > 53`（发生降级）⇒ 该值被标记为「精度曾被降级」⇒
 *       此后它的运算与转换给出的误差界是 `{+inf, +inf}`（**误差界未知**，不是
 *       「精确」也不是「算得准」）；`prec_bits ≤ 53`（可满足）⇒ 留痕**清除**，
 *       误差界回到有限档（03 篇 §3.3 的三档口径，见盒式头 R4）。
 * @warning 失败时不改变该值（22 篇 §3.1）。
 * @see XmBigReal_SetPrecExact(), XmBigReal_GetPrec(), XmBigReal_MaxPrecision()
 */
XmStatus XmBigReal_SetPrec(XmBigReal v, int32_t prec_bits, XmRnd rnd);

/**
 * @brief 设置精度（**严格**：达不到即失败，不降级）。[STABLE]
 * @param[in] v         实数句柄。
 * @param[in] prec_bits 目标精度（位），取值 ≥ 2。
 * @param[in] rnd       重新舍入所用的模式（XM_RND_* 之一），同时成为该值携带的模式。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空、prec_bits < 2，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_UNSUPPORTED 本构型达不到该精度（表示能力边界；回退构型 > 53 位即命中，
 *                       MPFR 构型 > 65536 位即命中）。
 * @retval XM_OOM       重新分配尾数失败（此时**值不变**）。
 * @retval XM_NUMERIC   数值失效：内部尾数不变量破缺（**仅 MPFR 构型可达**）。
 * @note 这是 04 篇 §4.3 纪律 5 第 4 条的**显式失败变体**：需要严格 p 位的调用方
 *       走本入口，达不到时**明确失败**而不是悄悄降级。
 * @note 成功时（`prec_bits ≤ 53`，精度**可满足**）⇒ 该值的「降级留痕」被**清除**
 *       ⇒ 其误差界回到有限档（盒式头 R4 的三档口径）。
 * @warning 失败时不改变该值（22 篇 §3.1）。
 * @see XmBigReal_SetPrec(), XmBigReal_MaxPrecision()
 */
XmStatus XmBigReal_SetPrecExact(XmBigReal v, int32_t prec_bits, XmRnd rnd);

/**
 * @brief 取实数的**实际**有效位精度。[STABLE]
 * @param[in]  v         实数句柄。
 * @param[out] prec_bits 实际精度（位），恒 ≥ 2（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空或 prec_bits 为空。
 * @note 报告的是**实际**精度：降级发生后它小于请求值（04 篇 §4.3 纪律 5 第 3 条
 *       的「可预知降级」）。⚠ **降级留痕不可由本 API 读出**：它只体现在**误差界**
 *       上（降级值的后续运算给 `{+inf,+inf}`）⇒ 调用方据此即可判断。
 * @see XmBigReal_MaxPrecision()
 */
XmStatus XmBigReal_GetPrec(const XmBigReal v, int32_t* prec_bits);

/**
 * @brief 取实数携带的舍入模式。[STABLE]
 * @param[in]  v    实数句柄。
 * @param[out] rnd 舍入模式（XM_RND_* 之一；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空或 rnd 为空。
 * @note 该值是**产生该值时使用的模式**（或 `XmBigReal_SetPrec` 设定的新模式）。
 * @see XmBigReal_SetPrec()
 */
XmStatus XmBigReal_GetRnd(const XmBigReal v, int32_t* rnd);

/**
 * @brief 查询本构型可表示的最大有效位精度（能力边界查询）。[STABLE]
 * @param[out] max_prec 精度上限（位；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM max_prec 为空。
 * @note **回退构型恒为 53**（MPFR 后端未落地 ⇒ 按 03 篇 §7 退回 f64）；**MPFR 构型**
 *       恒为 **65536**（见盒式头 R9）。
 *       该查询使降级**可预知**：调用方在请求前即可知道会不会降级。
 * @note MPFR 构型下的上限与回退构型的 53 **不等**——两者不等正是该 API 存在的意义
 *       （04 篇 §6 锚点 14）。
 * @see XmBigReal_SetPrec()
 */
XmStatus XmBigReal_MaxPrecision(int32_t* max_prec);

/**
 * @brief 取实数的符号。[STABLE]
 * @param[in]  v    实数句柄。
 * @param[out] sign 符号：-1（负）、0（零）、+1（正）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空或 sign 为空。
 * @note 零的符号恒为 0（**不存在 -0**）。
 * @see XmBigReal_IsZero()
 */
XmStatus XmBigReal_Sign(const XmBigReal v, int32_t* sign);

/**
 * @brief 判定实数是否为零。[STABLE]
 * @param[in]  v      实数句柄。
 * @param[out] is_zero 结果：0（非零）或 1（零）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空或 is_zero 为空。
 * @see XmBigReal_Sign()
 */
XmStatus XmBigReal_IsZero(const XmBigReal v, int32_t* is_zero);

/**
 * @brief 实数加法。[STABLE]
 * @param[in]  a   左操作数。
 * @param[in]  b   右操作数。
 * @param[in]  rnd 结果的舍入模式（XM_RND_* 之一；**本次操作的唯一权威**，见盒式头 R8）。
 * @param[out] out 结果句柄（失败时不写）。
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1 第 2 条
 *                  「误差界出参必填，不允许『可空即表示不要』」）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out / **err** 为空，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_OOM       尾数分配失败。
 * @retval XM_NUMERIC   数值失效：内部尾数不变量破缺（**仅 MPFR 构型可达**）。
 * @note **结果的精度**取两个操作数精度的**较大者**；操作数自身的舍入误差**不**
 *       计入本次运算的误差界（那是各操作数自己的事）。
 * @note **误差界的口径（三档，03 篇 §3.1 / §3.3）**：① **未发生任何舍入** ⇒
 *       `err = {0, 0}`（**只**表示精确）；② 发生舍入且**精度未退化** ⇒
 *       `err.abs = 2^(帧 LSB) + k·ulp_p(结果)`（`k = ½`（就近）或 `1`（定向））、
 *       `err.rel = 0`——两项分别是「对齐时的截断残差上界」与「最后一步舍入的上界」，
 *       **相加**才是总上界（**不是** 0.5·ulp：保护位带来的残差是真实的）；
 *       ③ 任一操作数的精度**曾被降级**（请求 p > 53、实际按 53 位算）⇒
 *       `err = {+inf, +inf}`（**误差界未知**）。
 * @note **可判定性**（04 篇 §4.4 纪律 8）：本类型的结果**一般不可判定为精确**；
 *       `XM_CERT_EXACT` 只由「无舍入发生」的路径给出——本入口以 `err` 的
 *       `{0, 0}` 表达该事实，**不**另设 `XmCert` 出参。
 * @see XmBigReal_Sub(), XmBigReal_Mul(), XmBigReal_Div()
 */
XmStatus XmBigReal_Add(const XmBigReal a, const XmBigReal b, XmRnd rnd, XmBigReal* out,
                        XmErrBound* err);

/**
 * @brief 实数减法。[STABLE]
 * @param[in]  a   被减数。
 * @param[in]  b   减数。
 * @param[in]  rnd 结果的舍入模式（XM_RND_* 之一；**本次操作的唯一权威**，见盒式头 R8）。
 * @param[out] out 结果句柄（失败时不写）。
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；语义同 `XmBigReal_Add`）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out / **err** 为空，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_OOM       尾数分配失败。
 * @retval XM_NUMERIC   数值失效：内部尾数不变量破缺（**仅 MPFR 构型可达**）。
 * @note 零的相反数仍是零（**不存在 -0**）。
 * @see XmBigReal_Add()
 */
XmStatus XmBigReal_Sub(const XmBigReal a, const XmBigReal b, XmRnd rnd, XmBigReal* out,
                        XmErrBound* err);

/**
 * @brief 实数乘法。[STABLE]
 * @param[in]  a   左操作数。
 * @param[in]  b   右操作数。
 * @param[in]  rnd 结果的舍入模式（XM_RND_* 之一；**本次操作的唯一权威**，见盒式头 R8）。
 * @param[out] out 结果句柄（失败时不写）。
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；语义同 `XmBigReal_Add`）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out / **err** 为空，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_OOM       尾数分配失败。
 * @retval XM_NUMERIC   数值失效：内部尾数不变量破缺（**仅 MPFR 构型可达**）。
 * @note 乘积在**精确整数域**内算出（两个 p 位尾数之积最多 2p 位）⇒ 舍入只发生
 *       在最后一步 ⇒ 结果的舍入误差是该路径上唯一的不确定来源。
 * @see XmBigReal_Add()
 */
XmStatus XmBigReal_Mul(const XmBigReal a, const XmBigReal b, XmRnd rnd, XmBigReal* out,
                        XmErrBound* err);

/**
 * @brief 实数除法。[STABLE]
 * @param[in]  a   被除数。
 * @param[in]  b   除数（**不得为零**）。
 * @param[in]  rnd 结果的舍入模式（XM_RND_* 之一；**本次操作的唯一权威**，见盒式头 R8）。
 * @param[out] out 结果句柄（失败时不写）。
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；语义同 `XmBigReal_Add`）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out / **err** 为空，或 rnd 不是合法的 XmRnd 值。
 * @retval XM_DOMAIN    除数为零（值域外）。
 * @retval XM_OOM       尾数分配失败。
 * @retval XM_NUMERIC   数值失效：内部尾数不变量破缺（**仅 MPFR 构型可达**）。
 * @note 商的计算走**精确长除法**（与整数层的同一个内核）⇒ 只在最后一步舍入。
 * @see XmBigReal_Add()
 */
XmStatus XmBigReal_Div(const XmBigReal a, const XmBigReal b, XmRnd rnd, XmBigReal* out,
                        XmErrBound* err);

/**
 * @brief 实数比较。[STABLE]
 * @param[in]  a    左操作数。
 * @param[in]  b    右操作数。
 * @param[out] sign 比较结果：-1（a < b）、0（a == b）、+1（a > b）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / sign 为空。
 * @note 比较按**数学值**进行（精度不同的两个操作数也可比较），不引入舍入 ⇒
 *       比较结果恒可判定为精确。
 * @see XmBigReal_Add()
 */
XmStatus XmBigReal_Cmp(const XmBigReal a, const XmBigReal b, int32_t* sign);

/**
 * @brief 取相反数。[STABLE]
 * @param[in]  a   原数。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 为空或 out 为空。
 * @retval XM_OOM       尾数分配失败。
 * @note 零的相反数仍是零（**不存在 -0**）；本运算**恒精确**（不设误差界出参）。
 * @note **模式语义（2026-10-25 rev4 补登；台账 A-169）**：本入口**没有 `XmRnd`
 *       入参** ⇒ 盒式头 R8 的「入参是唯一权威」**不适用**；本入口**确实写模式**
 *       ——**结果句柄携带「源句柄 `a` 的模式」**（原样继承，可用
 *       `XmBigReal_GetRnd` 复核）⇒ **源句柄是本入口模式的唯一权威**，调用方
 *       无法在本入口指定模式（要换模式请先 `XmBigReal_SetPrec` / `SetPrecExact`）。
 * @see XmBigReal_Abs()
 */
XmStatus XmBigReal_Neg(const XmBigReal a, XmBigReal* out);

/**
 * @brief 取绝对值。[STABLE]
 * @param[in]  a   原数。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 为空或 out 为空。
 * @retval XM_OOM       尾数分配失败。
 * @note 本运算**恒精确**（不设误差界出参）。
 * @note **模式语义（2026-10-25 rev4 补登；台账 A-169）**：本入口**没有 `XmRnd`
 *       入参** ⇒ 盒式头 R8 的「入参是唯一权威」**不适用**；本入口**确实写模式**
 *       ——**结果句柄携带「源句柄 `a` 的模式」**（原样继承，可用
 *       `XmBigReal_GetRnd` 复核）⇒ **源句柄是本入口模式的唯一权威**，调用方
 *       无法在本入口指定模式（要换模式请先 `XmBigReal_SetPrec` / `SetPrecExact`）。
 * @see XmBigReal_Neg()
 */
XmStatus XmBigReal_Abs(const XmBigReal a, XmBigReal* out);

/**
 * @brief 实数转十进制字符串（**精确展开**，两段式）。[STABLE]
 * @param[in]  v   实数句柄。
 * @param[out] buf 目标缓冲；容量查询时（cap == 0）可传 NULL。
 * @param[in]  cap 缓冲容量（字节）。
 * @param[out] len 实际写入的字符数（不含结尾 '\0'；失败时不写，XM_OVERFLOW 时写需求数）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空、len 为空，或 cap > 0 而 buf 为空。
 * @retval XM_OVERFLOW  容量不足（此时 *len 写入**需求长度**，buf 内容不作保证）。
 * @retval XM_UNSUPPORTED 该值的十进制展开超出本入口的输出能力边界
 *                       （整数部分或小数部分的位数超过上限）。
 * @retval XM_OOM       内存不足：十进制转换缓冲分配失败。
 * @note **为什么是精确展开而不是科学计数法**：本层的身份是**精确值语义底座**，
 *       而实数的值是**二进有理数** ⇒ 它的十进制展开**必为有限** ⇒ 直接给出
 *       精确展开比给一个带舍入的近似串更诚实（近似串会引入第二份「真相」）。
 *       格式：可选负号 + 整数部分 +（可选）小数点 + 小数部分；小数部分**无尾随零**。
 * @note **能力边界**：整数部分与小数部分的位数各不超过 **1024 位**（超出 ⇒
 *       `XM_UNSUPPORTED`）⇒ 幅值极大的实数**无法**文本化（这是能力边界，不是
 *       「忘了实现」）。
 * @note 两段式用法（04 篇 §5）：先以 `cap = 0` 查询需求长度，再以足够容量填充；
 *       本函数**不写**结尾的 '\0'，调用方自行写 `buf[len] = '\0'`。
 * @note **⚠ 容量口径（与 `XmBigInt_ToStr` 同族一致，2026-10-24 rev2 补写）**：
 *       `*len`（含 `XM_OVERFLOW` 时的**需求长度**）**不含**结尾的 '\0' ⇒
 *       调用方若要写 '\0'，**必须分配 `len + 1` 字节**（只按 `len` 分配再写
 *       `buf[len] = '\0'` ⇒ **越界一字节**）。本函数本身**不写** '\0' ⇒ 只取
 *       文本（不需要 C 字符串）时按 `len` 字节分配即可。
 * @warning 除 XM_OVERFLOW 外的一切失败路径**不写** len 与 buf（22 篇 §3.1）。
 * @see XmBigReal_GetPrec()
 */
XmStatus XmBigReal_ToStr(const XmBigReal v, char* buf, size_t cap, size_t* len);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_ARITH_BIGREAL_H */
