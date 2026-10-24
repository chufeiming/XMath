/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BigInt.h
 *  模块:   arith（L0 精确与任意精度算术） / bigint（任意精度整数 + 定长整数溢出契约）
 *  职责:   XmBigInt 不透明句柄的公共 ABI：生命周期、构造、四则、比较、幂、文本化，
 *          以及 XmArith_* 定长整数的溢出契约
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 公共面一律不透明句柄 + 显式释放，禁浅拷贝**（`txt/XMath/04_L0精确与任意
 *      精度算术设计.md §2.4`）：04 篇裁定"值语义**不等于**可 memcpy 浅拷贝"——尾数
 *      是可写资源，浅拷贝即双重释放。故公共面用 `XmBigInt`（不透明指针）+ 显式
 *      `XmBigInt_Release`，复制必须走 `XmBigInt_Copy`（显式复制函数）。代价是调用方
 *      多一次显式释放，收益是公共 ABI 面不含任何布局（00 篇 §6.2）。
 *
 *      **R2 精确类型入口不设误差界出参**（`txt/XMath/03_数值契约与精度策略.md §8`
 *      范式 1 的例外）：本层结果恒精确、误差恒为 0，带上界是伪信息。本头的判定
 *      类结果恒可判定为精确（04 篇 §4.4 纪律 8），故不引入 XmCert 出参。
 *
 *      **R3 内置后端的幅值能力边界如实登记**（04 篇 §1 与 §4.3）：内置后端是
 *      **多字内核**，本构型下公开接口承载的幅值上限为 **65536 位**
 *      （1024 个 64 位字 = 8 KiB/值）。输入侧超界 → XM_UNSUPPORTED（表示能力
 *      边界），运算侧溢出 → XM_NUMERIC（算得动但溢出），两者必须可区分
 *      （03 篇 §7：缺后端时不得静默降级）。`XmBigInt_MaxBits` 把该边界变成
 *      **可预知**的查询，而不是运行期意外。
 *      ⚠ **rev2（台账 A-049）**：本条原写"只承载 64 位幅值"——那是**能力现状**
 *      而非契约，本轮已把内置后端补齐为多字内核 ⇒ 边界由 64 位上移到 65536 位。
 *      **边界仍是一个可查的常量，不是"无限制"**：调用方在请求前即可知道会不会
 *      超界（04 篇 §4.3 纪律 5 第 3 条的同一手法）。
 *
 *      **R4 定长整数的溢出即失败，绝不静默回绕**（04 篇 §4.2 纪律 4）：溢出必须
 *      返回 XM_NUMERIC 且不写出参；禁止"回绕 + 事后比较"（UB 级）与"饱和到
 *      INT64_MAX"（静默改变数学语义）。三档检测（标准函数 / 编译器内建 / 纯 64 位
 *      恒等式）在所有编译器上给出**相同判定**。
 *
 *      **R5 出参是「新建句柄」，本层不释放出参原有的句柄**：凡以 `XmBigInt*` 为
 *      出参的入口（`XmBigInt_Copy` / `FromI64` / `FromU64` / `FromStr` / `Add` /
 *      `Sub` / `Mul` / `Div` / `Mod` / `Neg` / `Abs` / `Pow`）在成功时都**新建**句柄
 *      并写入出参，**不释放出参变量原先持有的句柄**。调用方若复用同一个出参变量，
 *      必须先 `XmBigInt_Release` 旧句柄，否则旧句柄泄漏。
 *      ⚠ 本条是**实测补登**（此前未言明，属契约歧义）：ASan 构型下
 *      `tests/Unit/Verify/TestVerifyInterval.cpp` 把同一个 `XmRational*` 出参写了
 *      两次 ⇒ LeakSanitizer 报 96 字节泄漏（6 次分配）。对照探针实测：该泄漏在
 *      **基线 HEAD 同样复现**（基线与现树均为 48 字节 / 3 次分配，同一分配栈），
 *      **不是本轮多字改动引入**；本条只把此前未言明的契约写进公共头，不改行为。
 *
 *      **R6 精确值 → double 是本层的职责，不是消费方的活**：`XmBigInt_ToDouble`
 *      与 `XmRational_ToDouble` 把「精确值 → f64」这条路径**一次性**补在**定义方**
 *      （02 篇 §4.1：跨路权的能力缺口必须在定义方的路权内改完）。理由是本层是
 *      精确值的**唯一真值源** —— 若让各消费层各自实现一遍转换，同一数学量会在
 *      多处出现**不同**的 f64 值，且漂移不可察。
 *      两条契约**刻意不同**：`XmBigInt_ToDouble` 给**正确舍入**（整数的正确舍入
 *      可判定、可逐位验证）；`XmRational_ToDouble` 给**误差上界**（有理数的正确
 *      舍入需要精确商舍入，实现与证明成本都远高于整数 ⇒ 改承诺一个**可证明、
 *      可实测**的相对误差上界）。整数是特殊的有理数 ⇒ 前者的正确舍入**强于**后者
 *      的上界 ⇒ 两条契约并存不冲突。
 *------------------------------------------------------------------------------
 *  依赖:   core/status
 *  导出:   XmBigInt、XmBigInt_Release、XmBigInt_Copy、XmBigInt_FromI64、
 *          XmBigInt_FromU64、XmBigInt_FromStr、XmBigInt_Sign、XmBigInt_IsZero、
 *          XmBigInt_BitLength、XmBigInt_ToI64、XmBigInt_ToU64、XmBigInt_ToDouble、
 *          XmBigInt_Add、XmBigInt_Sub、XmBigInt_Mul、XmBigInt_Div、XmBigInt_Mod、
 *          XmBigInt_Neg、XmBigInt_Abs、XmBigInt_Pow、XmBigInt_Cmp、XmBigInt_ToStr、
 *          XmBigInt_MaxBits、XmArith_AddI64、XmArith_SubI64、XmArith_MulI64、
 *          XmArith_DivI64
 *  不变量: XmBigInt_Release 对空句柄无操作；失败路径不改写任何出参；
 *          XmBigInt_ToStr 的 XM_OVERFLOW 路径必须写入需求长度；
 *          XmArith_* 溢出时出参保持调用前的哨兵值不变
 *  线程:   immutable（无全局可变状态；句柄本身不作线程共享）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O201：L0-Arith 任意精度整数与定长溢出契约）
 *      2026-10-22  rev2  多字内核（台账 A-049）：幅值能力边界 64 位 → 65536 位
 *                    （签名与布局零变更，只改能力边界与失败语义）
 *                    ＋ 出参所有权契约补登（R5：出参为新建句柄，本层不释放旧句柄）
 *      2026-10-23  rev3  新增 `XmBigInt_ToDouble`（精确值 → f64 的公共入口）：
 *                    契约 = **正确舍入**（round-to-nearest-even）；溢出 ⇒ XM_DOMAIN；
 *                    **零分配** ⇒ 公共面不承诺 XM_OOM（签名与布局零变更）
 *      2026-10-24  rev4  M1/M2/M3 整改：`XmBigInt_ToDouble` **加 `XmErrBound`
 *                    出参**（03 篇 §8 范式 1：近似值入口必须带；**必填**，NULL ⇒
 *                    `XM_BAD_PARAM`）并给出**三档**误差界（精确 `{0,0}` / 有限
 *                    绝对界 `{½·ulp, 2^-53}` / 退化未知 `{+inf,+inf}`）
 *                    ＋ V2-001（**空串**判 `XM_BAD_PARAM`；公共面**零变更** ——
 *                    原 `@retval` 清单里的「s 为空」本就覆盖空串 ⇒ 零 ABI 漂移）
 *                    ＋ V2-003（「精确」的判据改**有效位长** ≤ 53；旧的
 *                    「`|v| ≤ 2^53`」与「`L ≤ 53`」两条**并列矛盾**的表述一并
 *                    作废 ⇒ **签名与 ABI 零漂移**，但**行为**有变：`2^53`、
 *                    `3·2^52`、`2^54`、`5·2^52` 等点由「非零界」改为 `{0,0}`
 *                    （这些点的真误差本来就是 0 ⇒ 是**修正「精确信号丢失」**，
 *                    **不是**数值变化；登记见 04 篇）
 *      2026-10-25  rev5  W-N4a：补登记 `@retval XM_OOM`（**签名与 ABI 零漂移**，
 *                    只增承诺面、不改既有 `@retval` 行）：`XmBigInt_Add` /
 *                    `XmBigInt_Sub` / `XmBigInt_Mul` / `XmBigInt_Div` /
 *                    `XmBigInt_Mod` / `XmBigInt_ToStr` 共 **6** 条
 *                    （依据：实现真会返回 XM_OOM —— 尾数/乘积/商余数尾数分配
 *                    与十进制转换缓冲分配均可失败）
 *============================================================================*/
#ifndef XMATH_ARITH_BIGINT_H
#define XMATH_ARITH_BIGINT_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 任意精度整数句柄（**布局私有**，只经 `XmBigInt_*` 接口访问）[STABLE]
/// @note 语义：符号 + 尾数（小端序，64 位字）；`sign ∈ {-1, 0, +1}`；
///       `sign == 0` 表示数值为零（此时无尾数字）；尾数最高字恒非零。
/// @note 尾数长度可变（**多字**）：本构型的幅值上限为 65536 位（1024 字），
///       由 `XmBigInt_MaxBits()` 查询（04 篇 §4.3 的能力边界纪律）。
/// @note 04 篇 §2.1 的类型不变量在**构造点强制**（04 篇 §4.4 纪律 9），
///       调用方拿不到未规范化的值。
typedef struct XmBigIntOpaque* XmBigInt;

/**
 * @brief 释放整数句柄。[STABLE]
 * @param[in] v 待释放句柄；传 NULL 时无操作（空指针安全）。
 * @return XmStatus 恒返回 XM_OK（释放失败无从表达，且不得吞错）。
 * @note 句柄由本层分配与回收，调用方**不得**自行释放其内部尾数。
 * @warning 释放后的句柄不得再被使用（悬空句柄的使用是未定义行为）。
 * @see XmBigInt_Copy()
 */
XmStatus XmBigInt_Release(XmBigInt v);

/**
 * @brief 显式复制整数（值语义的安全实现，非浅拷贝）。[STABLE]
 * @param[in]  v   源句柄。
 * @param[out] out 新建的副本（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空或 out 为空。
 * @retval XM_OOM       尾数分配失败。
 * @note 副本与源**互不共享**尾数缓冲：修改其一不影响其二（04 篇 §2.4 纪律 1）。
 * @see XmBigInt_Release()
 */
XmStatus XmBigInt_Copy(const XmBigInt v, XmBigInt* out);

/**
 * @brief 由 64 位有符号整数构造。[STABLE]
 * @param[in]  v   源值。
 * @param[out] out 新建句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @retval XM_OOM       尾数分配失败。
 * @note 精确类型入口，误差恒为 0（03 篇 §8 范式 1 的例外：不设误差界出参）。
 * @see XmBigInt_FromU64()
 */
XmStatus XmBigInt_FromI64(int64_t v, XmBigInt* out);

/**
 * @brief 由 64 位无符号整数构造。[STABLE]
 * @param[in]  v   源值。
 * @param[out] out 新建句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @retval XM_OOM       尾数分配失败。
 * @note 幅值上限为 2^64-1（04 篇 §4.3 的"int64 / uint64 范围"）。
 * @see XmBigInt_FromI64()
 */
XmStatus XmBigInt_FromU64(uint64_t v, XmBigInt* out);

/**
 * @brief 由字符串按指定进制构造。[STABLE]
 * @param[in]  s    数字串（可带可选正负号；不允许空白与分隔符）。
 * @param[in]  base 进制，取值 2..36（10 为十进制）。
 * @param[out] out  新建句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM s 为空、base 越界或 out 为空。
 * @retval XM_DOMAIN    串含非法数字字符（不属于该进制），或只有符号没有数字。
 * @retval XM_UNSUPPORTED 数值超出本构型的幅值能力边界（> 65536 位，04 篇 §4.3）。
 * @retval XM_OOM       尾数分配失败。
 * @note 本构型下最多 19729 位十进制（65536 位幅值）；超出返回 XM_UNSUPPORTED 而
 *       **不是**静默截断（03 篇 §7：后端缺失不得改变语义）。
 * @note 解析按**块**推进（每次吃下 base^k 位，k 取使 base^k ≤ 2^32−1 的最大 k），
 *       故代价与「块数 × 字数」成正比，而非与位数成正比的平方。
 * @warning 失败时不写 out（调用方可据此断言出参为哨兵值）。
 * @see XmBigInt_ToStr()
 */
XmStatus XmBigInt_FromStr(const char* s, int32_t base, XmBigInt* out);

/**
 * @brief 取整数的符号。[STABLE]
 * @param[in]  v    整数句柄。
 * @param[out] sign 符号：-1（负）、0（零）、+1（正）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空或 sign 为空。
 * @note 零的符号恒为 0（不存在 -0）。
 * @see XmBigInt_IsZero()
 */
XmStatus XmBigInt_Sign(const XmBigInt v, int32_t* sign);

/**
 * @brief 判定整数是否为零。[STABLE]
 * @param[in]  v      整数句柄。
 * @param[out] is_zero 结果：0（非零）或 1（零）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空或 is_zero 为空。
 * @see XmBigInt_Sign()
 */
XmStatus XmBigInt_IsZero(const XmBigInt v, int32_t* is_zero);

/**
 * @brief 取整数的二进制位长（幅值的最高非零位下标 + 1）。[STABLE]
 * @param[in]  v    整数句柄。
 * @param[out] bits 位长；零的位长为 0（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空或 bits 为空。
 * @note 位长的上界即幅值能力边界（65536 位，见 `XmBigInt_MaxBits()`）。
 * @see XmBigInt_MaxBits()
 */
XmStatus XmBigInt_BitLength(const XmBigInt v, int32_t* bits);

/**
 * @brief 转为 64 位有符号整数。[STABLE]
 * @param[in]  v   整数句柄。
 * @param[out] out 转换结果（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空或 out 为空。
 * @retval XM_NUMERIC    幅值超出 int64 范围（转换溢出）。
 * @note 精确转换：幅值在范围内时结果与数学值逐位相同。
 * @see XmBigInt_ToU64()
 */
XmStatus XmBigInt_ToI64(const XmBigInt v, int64_t* out);

/**
 * @brief 转为 64 位无符号整数。[STABLE]
 * @param[in]  v   整数句柄。
 * @param[out] out 转换结果（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空或 out 为空。
 * @retval XM_NUMERIC    幅值超出 uint64 范围或值为负（转换溢出）。
 * @see XmBigInt_ToI64()
 */
XmStatus XmBigInt_ToU64(const XmBigInt v, uint64_t* out);

/**
 * @brief 大整数转 double（**正确舍入**：round-to-nearest-even）。[STABLE]
 * @param[in]  v   整数句柄。
 * @param[out] out 转换结果（失败时不写；成功时是 `v` 的正确舍入 double）。
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1 第 2 条）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空、out 为空，或 **err 为空**（误差界是**强制契约**的一部分）。
 * @retval XM_DOMAIN    幅值超出 double 可表示范围（`|v| > DBL_MAX`，**含舍入后溢出**）。
 * @note **可判定的契约**：`v == 0` ⇒ `*out == 0.0`（**正零**，位模式
 *       `0x0000000000000000`；本层的零没有 `-0` 形态）；否则 `*out` 是 `v` 的
 *       **正确舍入**（round-to-nearest-even）double —— 恰在半 ulp 上时**中点取偶**。
 * @note **误差界的口径**（03 篇 §3.1 / §3.3）：**有效位长** ≤ 53 ⇒ 精确可表示 ⇒
 *       `err = {0, 0}`（**只**表示精确）；否则（发生舍入）⇒ `err.abs = ½·ulp(*out)`
 *       （正确舍入的误差上界）、`err.rel = 2^-53`（相对误差上界）⇒ 两者**各自独立成立**
 *       （调用方按 D-22 取宽松者 `max(abs, rel×|值|)`）。
 * @note **「精确」的充要判据 = 有效位长**（2026-10-24 rev4，V2-003 裁定）：把 `v` 的
 *       **尾随零比特剥掉**后的**有效位长**（记 `E`）≤ 53 ⇒ 值**精确可表示**；
 *       否则**发生舍入**。理由：f64 有 53 位有效尾数 ⇒ 一个整数能在 f64 中精确
 *       表示 ⟺ 其有效位长 ≤ 53。
 *       ⚠ **位长 `L` 不是判据**：`L ≤ 53` 会漏掉一整类精确值（`2^53`、`2^54`、
 *       `3·2^52`、`5·2^52` … 它们的尾随零多、有效位 ≤ 53 ⇒ 全是精确值）；
 *       `|v| ≤ 2^53` 则**不充分**（`3·2^52 = 13510798882111488` 精确可表示却大于
 *       2^53）**也不必要**（`2^54` 精确可表示）。⇒ 两条旧表述**一并作废**。
 * @note **能力边界**（以位长 `L = XmBigInt_BitLength` 表述）：`L > 1024` ⇒ 必然溢出
 *       ⇒ `XM_DOMAIN`；`L == 1024` ⇒ 按**舍入后**的尾数判定 —— `DBL_MAX + 1` 舍入到
 *       `DBL_MAX` ⇒ **不溢出**（返回 `DBL_MAX`），而 `2^1024 − 1` 舍入到 `2^1024` ⇒
 *       **溢出** ⇒ `XM_DOMAIN`。
 * @note **零分配**：本入口**不分配任何内存**（只读尾数 ⇒ 无 `XM_OOM` 路径 ⇒
 *       公共面因此**不承诺** `XM_OOM`）。
 * @note **正确舍入的独立参照**：Python `fractions.Fraction` 的 `float()`（正确舍入）
 *       离线生成的黄金表（位模式逐条比对），见
 *       `tests/Unit/Arith/TestArithBigIntProps.cpp` 的盒式头（含复算命令）。
 * @warning 失败时不写 out 与 err（调用方可据此断言出参为哨兵值；22 篇 §3.1）。
 * @see XmBigInt_ToI64(), XmBigInt_BitLength()
 */
XmStatus XmBigInt_ToDouble(const XmBigInt v, double* out, XmErrBound* err);

/**
 * @brief 整数加法（精确）。[STABLE]
 * @param[in]  a   左操作数。
 * @param[in]  b   右操作数。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_NUMERIC    结果幅值超出本构型的幅值能力边界（算得动但溢出）。
 * @retval XM_UNSUPPORTED 操作数本身超出本构型的幅值能力边界（表示能力边界）。
 * @retval XM_OOM       内存不足：尾数（limbs）分配失败。
 * @note 误差恒为 0；不做任何舍入（精确类型）。
 * @note 内置后端为**多字**内核（尾数按 64 位字存放，跨字进位/借位）⇒ 操作数与
 *       结果都可超过 64 位（上限见 `XmBigInt_MaxBits()`）。
 * @see XmBigInt_Sub(), XmBigInt_Mul()
 */
XmStatus XmBigInt_Add(const XmBigInt a, const XmBigInt b, XmBigInt* out);

/**
 * @brief 整数减法（精确）。[STABLE]
 * @param[in]  a   被减数。
 * @param[in]  b   减数。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_NUMERIC    结果幅值超出本构型的幅值能力边界（算得动但溢出）。
 * @retval XM_UNSUPPORTED 操作数本身超出本构型的幅值能力边界（表示能力边界）。
 * @retval XM_OOM       内存不足：尾数（limbs）分配失败。
 * @see XmBigInt_Add(), XmBigInt_Neg()
 */
XmStatus XmBigInt_Sub(const XmBigInt a, const XmBigInt b, XmBigInt* out);

/**
 * @brief 整数乘法（精确）。[STABLE]
 * @param[in]  a   左操作数。
 * @param[in]  b   右操作数。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_NUMERIC    结果幅值超出本构型的幅值能力边界（算得动但溢出）。
 * @retval XM_UNSUPPORTED 操作数本身超出本构型的幅值能力边界（表示能力边界）。
 * @retval XM_OOM       内存不足：乘积尾数分配失败。
 * @note 内置回退为朴素 O(n²) 乘法，无 Karatsuba / FFT（04 篇 §4.3 纪律 6）。
 * @see XmBigInt_Add(), XmBigInt_Pow()
 */
XmStatus XmBigInt_Mul(const XmBigInt a, const XmBigInt b, XmBigInt* out);

/**
 * @brief 整数整除（向零截断）。[STABLE]
 * @param[in]  a   被除数。
 * @param[in]  b   除数（不得为零）。
 * @param[out] out 商（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_DOMAIN    除数为零。
 * @retval XM_NUMERIC    商幅值超出本构型的幅值能力边界。
 * @retval XM_OOM       内存不足：商/余数尾数分配失败。
 * @note 截断方向恒为**向零**（与 C 的整数除一致），不随平台变化。
 * @see XmBigInt_Mod()
 */
XmStatus XmBigInt_Div(const XmBigInt a, const XmBigInt b, XmBigInt* out);

/**
 * @brief 整数取余（余数符号随被除数）。[STABLE]
 * @param[in]  a   被除数。
 * @param[in]  b   除数（不得为零）。
 * @param[out] out 余数（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_DOMAIN    除数为零。
 * @retval XM_OOM       内存不足：商/余数尾数分配失败。
 * @note 余数满足 `a = q*b + r` 且 `|r| < |b|`，`r` 与 `a` 同号（向零截断的余数）。
 * @see XmBigInt_Div()
 */
XmStatus XmBigInt_Mod(const XmBigInt a, const XmBigInt b, XmBigInt* out);

/**
 * @brief 取相反数。[STABLE]
 * @param[in]  a   原数。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / out 为空。
 * @retval XM_OOM       尾数分配失败。
 * @note 零的相反数仍是零（不存在 -0）。
 * @see XmBigInt_Abs()
 */
XmStatus XmBigInt_Neg(const XmBigInt a, XmBigInt* out);

/**
 * @brief 取绝对值。[STABLE]
 * @param[in]  a   原数。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / out 为空。
 * @retval XM_OOM       尾数分配失败。
 * @see XmBigInt_Neg()
 */
XmStatus XmBigInt_Abs(const XmBigInt a, XmBigInt* out);

/**
 * @brief 整数幂（非负指数）。[STABLE]
 * @param[in]  a   底数。
 * @param[in]  exp 指数（非负）。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / out 为空。
 * @retval XM_NUMERIC    结果幅值超出本构型的幅值能力边界（算得动但溢出）。
 * @retval XM_OOM       尾数分配失败。
 * @note 指数 0 时结果为 1（含 `0^0 = 1` 的约定）；负指数与分数次幂**不在本层**
 *       语义内（04 篇 §5「未覆盖」条目）。
 * @warning 指数很大时结果几乎必然超出本构型能力边界（返回 XM_NUMERIC）。
 * @see XmBigInt_Mul()
 */
XmStatus XmBigInt_Pow(const XmBigInt a, uint32_t exp, XmBigInt* out);

/**
 * @brief 整数比较。[STABLE]
 * @param[in]  a    左操作数。
 * @param[in]  b    右操作数。
 * @param[out] sign 比较结果：-1（a < b）、0（a == b）、+1（a > b）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / sign 为空。
 * @note 比较是精确的，不引入误差。
 * @see XmBigInt_Sign()
 */
XmStatus XmBigInt_Cmp(const XmBigInt a, const XmBigInt b, int32_t* sign);

/**
 * @brief 整数转十进制字符串（两段式）。[STABLE]
 * @param[in]  v   整数句柄。
 * @param[out] buf 目标缓冲；容量查询时（cap == 0）可传 NULL。
 * @param[in]  cap 缓冲容量（字节）。
 * @param[out] len 实际写入的字符数（不含结尾 '\0'；失败时不写，XM_OVERFLOW 时写需求数）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空、len 为空，或 cap > 0 而 buf 为空。
 * @retval XM_OVERFLOW  容量不足（此时 *len 写入**需求长度**，buf 内容不作保证）。
 * @retval XM_OOM       内存不足：十进制转换缓冲分配失败。
 * @note 两段式用法（04 篇 §5）：先以 `cap = 0` 查询需求长度，再以足够容量填充；
 *       **本函数不写结尾的 '\0'**，调用方自行写 `buf[len] = '\0'`。
 * @note 需求长度**不含**结尾 '\0'。
 * @warning 除 XM_OVERFLOW 外的一切失败路径**不写** len 与 buf（22 篇 §3.1）。
 * @see XmBigInt_FromStr()
 */
XmStatus XmBigInt_ToStr(const XmBigInt v, char* buf, size_t cap, size_t* len);

/**
 * @brief 查询本构型可表示的最大幅值位数（能力边界查询）。[STABLE]
 * @param[out] bits 位数上限（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM bits 为空。
 * @note 该查询把"降级"变成**可预知**的：调用方在请求前即可知道会不会超界
 *       （04 篇 §4.3 纪律 5 第 3 条的同一手法）。
 * @note 本轮所有构型均为内置回退，故恒为 **65536**（= 1024 个 64 位字）；
 *       ⚠ 这是**有限**的上界，不是"无限制"：输入侧超界返回 `XM_UNSUPPORTED`，
 *       运算侧超界返回 `XM_NUMERIC`（04 篇 §4.3 能力边界表）。
 * @see XmBigInt_BitLength()
 */
XmStatus XmBigInt_MaxBits(int32_t* bits);

/**
 * @brief 定长 64 位整数加法（溢出可判定）。[STABLE]
 * @param[in]  a   左操作数。
 * @param[in]  b   右操作数。
 * @param[out] out 结果（失败时不写，保持调用前的哨兵值不变）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @retval XM_NUMERIC    加法溢出（结果超出 int64 范围）。
 * @note 溢出即失败，绝不静默回绕，也**不**饱和到 INT64_MAX（04 篇 §4.2 纪律 4）。
 * @warning 失败时不写 out：调用方可据此断言出参未变。
 * @see XmArith_SubI64(), XmArith_MulI64()
 */
XmStatus XmArith_AddI64(int64_t a, int64_t b, int64_t* out);

/**
 * @brief 定长 64 位整数减法（溢出可判定）。[STABLE]
 * @param[in]  a   被减数。
 * @param[in]  b   减数。
 * @param[out] out 结果（失败时不写，保持调用前的哨兵值不变）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @retval XM_NUMERIC    减法溢出（结果超出 int64 范围）。
 * @note 典型失败用例：INT64_MIN 减 1。
 * @see XmArith_AddI64()
 */
XmStatus XmArith_SubI64(int64_t a, int64_t b, int64_t* out);

/**
 * @brief 定长 64 位整数乘法（溢出可判定）。[STABLE]
 * @param[in]  a   左操作数。
 * @param[in]  b   右操作数。
 * @param[out] out 结果（失败时不写，保持调用前的哨兵值不变）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @retval XM_NUMERIC    乘法溢出（结果超出 int64 范围）。
 * @note 典型失败用例：INT64_MIN 乘 -1；该路径在 UBSan 构型下**不得**报出未定义行为
 *       （04 篇 §6 锚点 3）。
 * @see XmArith_AddI64()
 */
XmStatus XmArith_MulI64(int64_t a, int64_t b, int64_t* out);

/**
 * @brief 定长 64 位整数整除（除数为零与极值溢出可判定）。[STABLE]
 * @param[in]  a   被除数。
 * @param[in]  b   除数。
 * @param[out] out 结果（失败时不写，保持调用前的哨兵值不变）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @retval XM_DOMAIN    除数为零（值域外，不是数值失效）。
 * @retval XM_NUMERIC    INT64_MIN 除以 -1（商超出 int64 范围）。
 * @note 截断方向恒为向零（与 C 的整数除一致）。
 * @see XmArith_AddI64()
 */
XmStatus XmArith_DivI64(int64_t a, int64_t b, int64_t* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_ARITH_BIGINT_H */
