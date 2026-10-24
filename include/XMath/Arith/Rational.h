/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Rational.h
 *  模块:   arith（L0 精确与任意精度算术） / rational（有理数）
 *  职责:   XmRational 不透明句柄的公共 ABI：构造（恒约分）、四则、比较、文本化
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 有理数的约分与分母正性是构造点强制的强制不变量**：04 篇 §4.4 纪律 9
 *      明文"不存在『拿到一个未约分的有理数』这种状态"。故 `XmRational_FromInts` /
 *      `XmRational_FromBigInts` 在返回前即完成 gcd 规约与分母取正，运算结果在
 *      返回前**再次**规约。把不变量交给调用方维护等于没有不变量。
 *
 *      **R2 分母恒正、零的规范形是 0/1**：04 篇 §2.1 的类型不变量。分母取正在
 *      规约**之前**完成（先统一符号再约分），否则 `-3/-6` 这类输入会漏掉一次
 *      符号翻转。零的分子为 0、分母为 1（不保留 `0/5` 这种形态）。
 *
 *      **R3 精确类型入口不设误差界出参**（`txt/XMath/03_数值契约与精度策略.md §8`
 *      范式 1 的例外）：有理数的运算结果恒精确、误差恒为 0，带上界是伪信息；
 *      其可判定性恒为精确（04 篇 §4.4 纪律 8）。
 *
 *      **R4 与整数的互操作经 XmBigInt 而非裸整型**：04 篇 §2.4 第 4 条"分子分母
 *      分离"的收益就是"与整数的互操作无需转换"。故 `XmRational_NumDen` 出参是
 *      两个新建的整数句柄（调用方负责释放），而不是内部缓冲的借用指针。
 *
 *      **R5 有理数的能力边界与整数**刻意分开**（台账 A-049 的连带面）：整数已
 *      放宽到 65536 位，但有理数的内核是**欧几里得规约**，步数随位数增长 ⇒
 *      分子/分母仍限 64 位，且构造入口的**输入**幅值限 128 位（钉住规约步数）。
 *      把两者写成同一个常量就是谎称能力（04 篇 §4.3 纪律 6）。
 *
 *      **R6 出参是「新建句柄」，本层不释放出参原有的句柄**：`XmRational_FromInts` /
 *      `XmRational_FromBigInts` / `XmRational_Copy` / `XmRational_Add` / `Sub` /
 *      `Mul` / `Div` / `Neg` / `Abs` 在成功时都**新建**句柄并写入出参，**不释放出参
 *      变量原先持有的句柄**。调用方若复用同一个出参变量，必须先
 *      `XmRational_Release` 旧句柄，否则旧句柄泄漏（实测证据与基线对照见
 *      `BigInt.h` R5；本条是**契约补登**，此前未言明，不改行为）。
 *
 *      **R7 有理数 → double 的契约给「误差上界」而不是「正确舍入」**：有理数的
 *      正确舍入需要「分子 ÷ 分母」的**精确商**再舍入，实现与证明成本都远高于
 *      整数（整数只要取最高 53 位 + sticky 位）⇒ 本库对外承诺的精度契约是
 *      **误差上界**而非「逐位正确」⇒ 取一个**可证明、可实测、留足余量**的上界
 *      `2^-51`（= 4.44e-16）。⚠ 该余量**不是浪费**：朴素做法
 *      `double(num)/double(den)` 在公开可达域上的实测最坏相对误差已达
 *      **2.9779764319556041e-16 ≈ 2^-51.58** ⇒ 只剩 1.49 倍余量 ⇒ 任何
 *      "再简化一点"的实现都可能**越界**。故本层的实现走**精确长除法**（实测最坏
 *      1.1072851711074701e-16 ≈ 2^-53.00，余量 4.01 倍）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、arith/bigint
 *  导出:   XmRational、XmRational_Release、XmRational_Copy、XmRational_FromInts、
 *          XmRational_FromBigInts、XmRational_NumDen、XmRational_Sign、
 *          XmRational_IsZero、XmRational_Add、XmRational_Sub、XmRational_Mul、
 *          XmRational_Div、XmRational_Neg、XmRational_Abs、XmRational_Cmp、
 *          XmRational_ToStr、XmRational_FromStr、XmRational_MaxBits、
 *          XmRational_ToDouble
 *  不变量: 任意构造路径产出的有理数满足 gcd(|分子|, 分母) == 1 且 分母 > 0；
 *          零的分子为 0、分母为 1；失败路径不改写任何出参
 *  线程:   immutable（无全局可变状态；句柄本身不作线程共享）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O203：L0-Arith 有理数契约）
 *      2026-10-22  rev2  能力边界与整数解耦（台账 A-049）+ 锚点 6 笔误订正
 *                    （6/−4 ⇒ −3/2，分母 2）
 *                    ＋ 出参所有权契约补登（R6：出参为新建句柄，本层不释放旧句柄）
 *      2026-10-23  rev3  新增 `XmRational_ToDouble`（精确值 → f64 的公共入口）：
 *                    契约 = 相对误差 ≤ 2^-51（实测最坏 1.1072851711074701e-16）；
 *                    值域外 ⇒ XM_DOMAIN；**零分配** ⇒ 公共面不承诺 XM_OOM
 *                    （签名与布局零变更）
 *      2026-10-24  rev4  M1/M2/M3 整改：`XmRational_ToDouble` **加 `XmErrBound`
 *                    出参**（03 篇 §8 范式 1：近似值入口必须带；**必填**，NULL ⇒
 *                    `XM_BAD_PARAM`）；误差界**机器化** rev3 已承诺的上界
 *                    ＋ **精确档**（V2-003 同口径复核：`p/q` 精确可表示 ⇒ `{0,0}`）
 *                    ＋ V2-002（**空串**判 `XM_BAD_PARAM`；公共面**零变更** ——
 *                    原 `@retval` 清单里的「s 为空」本就覆盖空串 ⇒ 零 ABI 漂移）
 *      2026-10-25  rev5  W-N4a：补登记 `@retval XM_OOM`（**签名与 ABI 零漂移**，
 *                    只增承诺面、不改既有 `@retval` 行）：`XmRational_Cmp` /
 *                    `XmRational_ToStr` 共 **2** 条（依据：实现真会返回 XM_OOM ——
 *                    交叉乘积尾数分配与十进制转换缓冲分配均可失败）
 *============================================================================*/
#ifndef XMATH_ARITH_RATIONAL_H
#define XMATH_ARITH_RATIONAL_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Arith/BigInt.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 有理数句柄（**布局私有**，只经 `XmRational_*` 接口访问）[STABLE]
/// @note 语义：分子 / 分母 分离；分母恒 > 0；分子分母互素；零的规范形为 0/1。
typedef struct XmRationalOpaque* XmRational;

/**
 * @brief 释放有理数句柄。[STABLE]
 * @param[in] v 待释放句柄；传 NULL 时无操作（空指针安全）。
 * @return XmStatus 恒返回 XM_OK。
 * @note 句柄及其内部整数由本层分配与回收，调用方不得自行释放。
 * @warning 释放后的句柄不得再被使用。
 * @see XmRational_Copy()
 */
XmStatus XmRational_Release(XmRational v);

/**
 * @brief 显式复制有理数（值语义的安全实现）。[STABLE]
 * @param[in]  v   源句柄。
 * @param[out] out 新建的副本（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空或 out 为空。
 * @retval XM_OOM       分子/分母尾数分配失败。
 * @note 副本与源互不共享尾数缓冲。
 * @see XmRational_Release()
 */
XmStatus XmRational_Copy(const XmRational v, XmRational* out);

/**
 * @brief 由 64 位整数对构造有理数（构造时即约分）。[STABLE]
 * @param[in]  num 分子。
 * @param[in]  den 分母（不得为零；负分母会被取正并同时翻转分子符号）。
 * @param[out] out 新建句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @retval XM_DOMAIN    分母为零（值域外）。
 * @retval XM_UNSUPPORTED 规约后的分子或分母超出本构型的幅值能力边界（04 篇 §4.3）。
 * @retval XM_OOM       尾数分配失败。
 * @note 例：`XmRational_FromInts(6, -4, &r)` 得分子 -3、分母 2（既约分数 **−3/2**；
 *       04 篇 §6 锚点 6 的原文"分母为 4"是笔误，负责人已裁定按数学值 −3/2 勘误）。
 * @see XmRational_FromBigInts()
 */
XmStatus XmRational_FromInts(int64_t num, int64_t den, XmRational* out);

/**
 * @brief 由两个整数句柄构造有理数（构造时即约分）。[STABLE]
 * @param[in]  num 分子句柄。
 * @param[in]  den 分母句柄（不得为零）。
 * @param[out] out 新建句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM num / den / out 为空。
 * @retval XM_DOMAIN    分母为零（值域外）。
 * @retval XM_UNSUPPORTED 规约后的分子或分母超出本构型的幅值能力边界（64 位），
 *                       **或**输入幅值超过构造入口的输入上界（分子/分母各 128 位）。
 * @retval XM_OOM       尾数分配失败。
 * @note 输入上界（128 位）钉住**欧几里得规约的步数**：规约步数随输入位数增长，
 *       不设上界则代价不可预知（04 篇 §4.3 纪律 6 的能力边界纪律）。
 * @see XmRational_FromInts()
 */
XmStatus XmRational_FromBigInts(const XmBigInt num, const XmBigInt den, XmRational* out);

/**
 * @brief 取有理数的分子与分母（新建两个整数句柄）。[STABLE]
 * @param[in]  v   有理数句柄。
 * @param[out] num 分子（新建句柄，调用方负责释放；失败时不写）。
 * @param[out] den 分母（新建句柄，调用方负责释放；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v / num / den 为空。
 * @retval XM_OOM       尾数分配失败。
 * @note 分母恒 > 0 且与分子互素（04 篇 §2.1 不变量）。
 * @see XmRational_FromBigInts()
 */
XmStatus XmRational_NumDen(const XmRational v, XmBigInt* num, XmBigInt* den);

/**
 * @brief 取有理数的符号。[STABLE]
 * @param[in]  v    有理数句柄。
 * @param[out] sign 符号：-1（负）、0（零）、+1（正）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 或 sign 为空。
 * @note 零的符号恒为 0。
 * @see XmRational_IsZero()
 */
XmStatus XmRational_Sign(const XmRational v, int32_t* sign);

/**
 * @brief 判定有理数是否为零。[STABLE]
 * @param[in]  v      有理数句柄。
 * @param[out] is_zero 结果：0（非零）或 1（零）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 或 is_zero 为空。
 * @see XmRational_Sign()
 */
XmStatus XmRational_IsZero(const XmRational v, int32_t* is_zero);

/**
 * @brief 有理数加法（精确，结果恒约分）。[STABLE]
 * @param[in]  a   左操作数。
 * @param[in]  b   右操作数。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_UNSUPPORTED 规约后的分子或分母超出本构型表示能力。
 * @retval XM_OOM       尾数分配失败。
 * @note 运算在**精确整数域**内完成（通分用交叉相乘），比较与规约均无舍入。
 * @see XmRational_Sub(), XmRational_Mul()
 */
XmStatus XmRational_Add(const XmRational a, const XmRational b, XmRational* out);

/**
 * @brief 有理数减法（精确，结果恒约分）。[STABLE]
 * @param[in]  a   被减数。
 * @param[in]  b   减数。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_UNSUPPORTED 规约后的分子或分母超出本构型表示能力。
 * @retval XM_OOM       尾数分配失败。
 * @see XmRational_Add()
 */
XmStatus XmRational_Sub(const XmRational a, const XmRational b, XmRational* out);

/**
 * @brief 有理数乘法（精确，结果恒约分）。[STABLE]
 * @param[in]  a   左操作数。
 * @param[in]  b   右操作数。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_UNSUPPORTED 规约后的分子或分母超出本构型表示能力。
 * @retval XM_OOM       尾数分配失败。
 * @see XmRational_Add(), XmRational_Div()
 */
XmStatus XmRational_Mul(const XmRational a, const XmRational b, XmRational* out);

/**
 * @brief 有理数除法（精确，结果恒约分）。[STABLE]
 * @param[in]  a   被除数。
 * @param[in]  b   除数（不得为零）。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_DOMAIN    除数为零（值域外）。
 * @retval XM_UNSUPPORTED 规约后的分子或分母超出本构型表示能力。
 * @retval XM_OOM       尾数分配失败。
 * @see XmRational_Mul()
 */
XmStatus XmRational_Div(const XmRational a, const XmRational b, XmRational* out);

/**
 * @brief 取相反数。[STABLE]
 * @param[in]  a   原数。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 或 out 为空。
 * @retval XM_OOM       尾数分配失败。
 * @note 零的相反数仍是零。
 * @see XmRational_Abs()
 */
XmStatus XmRational_Neg(const XmRational a, XmRational* out);

/**
 * @brief 取绝对值。[STABLE]
 * @param[in]  a   原数。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 或 out 为空。
 * @retval XM_OOM       尾数分配失败。
 * @see XmRational_Neg()
 */
XmStatus XmRational_Abs(const XmRational a, XmRational* out);

/**
 * @brief 有理数比较（精确）。[STABLE]
 * @param[in]  a    左操作数。
 * @param[in]  b    右操作数。
 * @param[out] sign 比较结果：-1（a < b）、0（a == b）、+1（a > b）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / sign 为空。
 * @retval XM_OOM       内存不足：交叉乘积尾数分配失败。
 * @note 比较用**交叉相乘的精确整数**完成，不经过浮点，故不引入任何误差。
 * @see XmRational_Add()
 */
XmStatus XmRational_Cmp(const XmRational a, const XmRational b, int32_t* sign);

/**
 * @brief 有理数转字符串（两段式）。[STABLE]
 * @param[in]  v   有理数句柄。
 * @param[out] buf 目标缓冲；容量查询时（cap == 0）可传 NULL。
 * @param[in]  cap 缓冲容量（字节）。
 * @param[out] len 实际写入的字符数（不含结尾 '\0'；失败时不写，XM_OVERFLOW 时写需求数）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空、len 为空，或 cap > 0 而 buf 为空。
 * @retval XM_OVERFLOW  容量不足（此时 *len 写入**需求长度**）。
 * @retval XM_OOM       内存不足：十进制转换缓冲分配失败。
 * @note 格式：`分子/分母`；分母为 1 时只输出分子（如 `6`）。负号只出现在分子前。
 * @note 两段式用法（04 篇 §5）：先以 `cap = 0` 查询需求长度，再以足够容量填充；
 *       本函数**不写**结尾的 '\0'，调用方自行写 `buf[len] = '\0'`。
 * @warning 除 XM_OVERFLOW 外的一切失败路径**不写** len 与 buf（22 篇 §3.1）。
 * @see XmRational_FromStr()
 */
XmStatus XmRational_ToStr(const XmRational v, char* buf, size_t cap, size_t* len);

/**
 * @brief 由字符串构造有理数（构造时即约分）。[STABLE]
 * @param[in]  s   数字串，格式为 `分子` 或 `分子/分母`（分子可带负号）。
 * @param[out] out 新建句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM s 为空或 out 为空。
 * @retval XM_DOMAIN    分母为零或串含非法字符。
 * @retval XM_UNSUPPORTED 规约后的分子或分母超出本构型表示能力。
 * @retval XM_OOM       尾数分配失败。
 * @note 不接受空白与千分位分隔符（解析规则保持最小集合，避免"看起来一样"的多种写法）。
 * @see XmRational_ToStr()
 */
XmStatus XmRational_FromStr(const char* s, XmRational* out);

/**
 * @brief 查询本构型可表示的分子/分母位数上限（能力边界查询）。[STABLE]
 * @param[out] bits 位数上限（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM bits 为空。
 * @note 本轮所有构型均为内置回退，故恒为 **64**（分子与分母各自的上限）。
 * @note ⚠ 该上限**刻意小于整数的 65536 位**（`XmBigInt_MaxBits()`）：有理数的
 *       内核是欧几里得规约，其步数随位数增长 ⇒ 把两者写成同一个常量就是谎称
 *       能力（04 篇 §4.3 纪律 6）。
 * @see XmRational_FromInts()
 */
XmStatus XmRational_MaxBits(int32_t* bits);

/**
 * @brief 有理数转 double（**近似**：相对误差 ≤ 2^-51）。[STABLE]
 * @param[in]  v   有理数句柄。
 * @param[out] out 转换结果（失败时不写）。
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1 第 2 条）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空、out 为空，或 **err 为空**（误差界是**强制契约**的一部分）。
 * @retval XM_UNSUPPORTED 分子或分母超出本层的幅值能力边界（各 ≤ 64 位，
 *                       `XmRational_MaxBits`）。
 * @retval XM_DOMAIN    值域外：真值超出 double 可表示范围（**上溢** ⇒ 舍入后
 *                       `> DBL_MAX`；**下溢** ⇒ 真值落在次正规区间，含「舍入后
 *                       为 0」），或分母为零。
 * @note **可判定的契约**：`v == 0` ⇒ `*out == 0.0`（**正零**，位模式
 *       `0x0000000000000000`）；否则 `|(*out − 真值)| / |真值| ≤ 2^-51`
 *       （真值为 0 的情形已由上一条覆盖）。
 * @note **误差界的口径**（03 篇 §3.1 / §3.3，**三档**）：① `v == 0`，或 `p/q`
 *       **精确可表示**（**分母是 2 的幂** 且 **分子的有效位长 ≤ 53**）⇒
 *       `err = {0, 0}`（**只**表示精确；真误差恒为 0）；② 否则 ⇒ `err.rel = 2^-51`
 *       （**把本入口已承诺的相对误差上界机器化**，不是新增承诺）、
 *       `err.abs = 2^-50 × |*out|`（同一上界的绝对形式；因子 2 是安全余量：
 *       `|*out|` 与真值之差 ≤ ½ ulp ⇒ `2^-50·|*out| ≥ 2^-51·|真值|`）
 *       ⇒ 两者**各自独立成立**（调用方按 D-22 取宽松者 `max(abs, rel×|值|)`）。
 * @note **「精确」判据与整数**不同**（2026-10-24 rev4，V2-003 同口径复核）**：f64
 *       是**二进有理数** ⇒ `p/q` 能在 f64 中精确表示 ⟺ **分母是 2 的幂** 且
 *       **分子的有效位长 ≤ 53**（有效位 = 剥掉二进制尾随零后的有效数字位；f64 有
 *       53 位有效尾数）。整数的分母恒为 1 ⇒ 它的判据退化为「有效位长 ≤ 53」
 *       ⇒ **两条判据不是同一个**（一个多一条「分母是 2 的幂」的前置条件）
 *       ⇒ **不强行统一**；差异与理由见 04 篇 §5。
 * @note **实现比契约更强**：本入口按**精确整数长除法 + 就近取偶**求值 ⇒ 实测给出
 *       **正确舍入**（round-to-nearest-even）的 double ⇒ 实测最坏相对误差
 *       **1.1072851711074701e-16 ≈ 2^-53.0038**（20 万组随机样本、公开可达域；
 *       套件内 1000 组的**整数判据**给出 1.0755285551056204e-16 ≈ 2^-53.05），
 *       对契约上界 `2^-51 = 4.4408920985006262e-16` 留有 **4.01 倍**余量。
 * @note **⚠ 与朴素做法的差别（判别力用例的由来）**：`double(num)/double(den)`
 *       把分子分母**各自**舍入后再相除 ⇒ **两次舍入** ⇒ 可能与正确舍入差 1 ulp
 *       （实测：`1/(2^53+1)` 朴素给 `0x3CA0000000000000`，正确舍入给
 *       `0x3C9FFFFFFFFFFFFF`）；且分母极大时朴素做法会**溢出成 inf** ⇒ 商变成 0
 *       或 NaN。本入口**不走**该路径。
 * @note **零分配**：本入口**不分配任何内存**（只读分子分母 ⇒ 无 `XM_OOM` 路径 ⇒
 *       公共面因此**不承诺** `XM_OOM`）。
 * @warning 失败时不写 out 与 err（调用方可据此断言出参为哨兵值；22 篇 §3.1）。
 * @see XmBigInt_ToDouble(), XmRational_NumDen()
 */
XmStatus XmRational_ToDouble(const XmRational v, double* out, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_ARITH_RATIONAL_H */
