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
 *------------------------------------------------------------------------------
 *  依赖:   core/status、arith/bigint
 *  导出:   XmRational、XmRational_Release、XmRational_Copy、XmRational_FromInts、
 *          XmRational_FromBigInts、XmRational_NumDen、XmRational_Sign、
 *          XmRational_IsZero、XmRational_Add、XmRational_Sub、XmRational_Mul、
 *          XmRational_Div、XmRational_Neg、XmRational_Abs、XmRational_Cmp、
 *          XmRational_ToStr、XmRational_FromStr、XmRational_MaxBits
 *  不变量: 任意构造路径产出的有理数满足 gcd(|分子|, 分母) == 1 且 分母 > 0；
 *          零的分子为 0、分母为 1；失败路径不改写任何出参
 *  线程:   immutable（无全局可变状态；句柄本身不作线程共享）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O203：L0-Arith 有理数契约）
 *      2026-10-22  rev2  能力边界与整数解耦（台账 A-049）+ 锚点 6 笔误订正
 *                    （6/−4 ⇒ −3/2，分母 2）
 *                    ＋ 出参所有权契约补登（R6：出参为新建句柄，本层不释放旧句柄）
 *============================================================================*/
#ifndef XMATH_ARITH_RATIONAL_H
#define XMATH_ARITH_RATIONAL_H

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

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_ARITH_RATIONAL_H */
