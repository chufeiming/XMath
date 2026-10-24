/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Poly.h
 *  模块:   numtheory（L1 数论·多项式·有限域） / poly（精确多项式算术）
 *  职责:   `Q[x]`（含 `Z[x]`）上的精确多项式算术公共 ABI：构造、算术、求导、幂、
 *          Horner 求值、内容与本原化、符号归一
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 一个类型覆盖 `Z[x]` 与 `Q[x]`，靠的是「系数是有理数」而不是两个类型**：
 *      05 篇 §2.1 裁定「`Z[x]` / `Q[x]` / `F_p[x]` 三者**只差系数环** ⇒ 所有多项式
 *      算法写成同一份骨架，不写两份」。若把整数多项式与有理多项式分成两个公共
 *      类型，就要写两套加乘除求导 ⇒ 两套实现必然漂移（03 篇 §1「同一算法在多档上
 *      是同一份骨架」）。故本头只给一个 `XmPoly`：系数是**有理数**（分子/分母两个
 *      `XmBigInt`），**整系数多项式就是分母恒为 1 的子情形** ⇒ `Z[x]` 的能力**不
 *      需要第二个类型**。
 *
 *      **R2 精确算术入口不带 `XmErrBound*`**：本头的结果恒为**精确有理数** ⇒ 误差
 *      恒为 0 ⇒ 按 03 篇 §8 范式 1 的例外（精确类型不带误差界出参），带上界反而
 *      是伪信息。本头**没有**任何浮点出参 ⇒ 也不存在「带浮点却不带误差界」的缺口。
 *
 *      **R3 失败不写出参，且不留半成品**：所有出参（`XmPoly` / `XmBigInt`）在失败
 *      路径上**保持调用前的值不变**（22 篇 §3.1）⇒ 调用方可以拿哨兵值断言「出参
 *      未被碰过」。多项式句柄是**调用方拥有**的资源：成功路径上出参拿到**新句柄**，
 *      调用方必须用 `XmNumberTheory_PolyRelease` 释放（**本层不释放调用方原有的句柄**，
 *      复用同一变量前请先自行释放，否则泄漏）。
 *
 *      **R4 归一化约定写死在头里**：GCD 首一（monic，见 `PolyFactor.h`）、本原部分
 *      的系数 gcd = 1 且首项系数为正、符号归一把首项系数取正。**归一化不是「实现
 *      细节」而是公共契约** ⇒ 调用方拿到的结果可以直接逐项比对，不需要再问「返回
 *      的首项系数是不是正的」。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、arith/bigint
 *  导出:   XmPoly、XmNumberTheory_PolyNew、XmNumberTheory_PolyFromI64、
 *          XmNumberTheory_PolyRelease、XmNumberTheory_PolyDegree、
 *          XmNumberTheory_PolyCoeff、XmNumberTheory_PolyAdd、XmNumberTheory_PolySub、
 *          XmNumberTheory_PolyMul、XmNumberTheory_PolyNeg、XmNumberTheory_PolyScale、
 *          XmNumberTheory_PolyDivMod、XmNumberTheory_PolyDerivative、
 *          XmNumberTheory_PolyPow、XmNumberTheory_PolyEval、XmNumberTheory_PolyContent、
 *          XmNumberTheory_PolyPrimitivePart、XmNumberTheory_PolyNormalizeSign
 *  不变量: 系数恒满足 den > 0 且 gcd(|num|, den) = 1；多项式末项系数非零；
 *          失败路径不改写任何出参；成功路径上 `XmPoly` 出参是**新建**句柄
 *  线程:   immutable（无全局可变状态；句柄本身不作线程共享）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式与有限域）
 *      2026-10-24  rev2  补登记 `@retval XM_NUMERIC`（26 篇 A-144 反向判据）：逐条读
 *                     实现判读后补 10 条（含触发条件）；另 24 条判为**静态可达性过近似**
 *                     （经由层内 helper 理论可达、实际不可达）⇒ **不补**（公共承诺面不扩大）
 *============================================================================*/
#ifndef XMATH_NUMBERTHEORY_POLY_H
#define XMATH_NUMBERTHEORY_POLY_H

#include "XMath/Core/Status.h"
#include "XMath/Arith/BigInt.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 精确多项式句柄（**布局私有**，只经 `XmNumberTheory_Poly*` 接口访问）[STABLE]
/// @note 语义：`Q[x]` 上的稠密多项式，系数**低次在前**；系数是**有理数**
///       （分子/分母两个 `XmBigInt`，分母恒正且与分子互素）。
/// @note **`Z[x]` 是分母恒为 1 的子情形** ⇒ 整数多项式与有理多项式用**同一个**
///       类型表示（05 篇 §2.1「三者只差系数环 ⇒ 同一份骨架」）。
/// @note 零多项式的次数为 -1，且没有系数（`XmNumberTheory_PolyCoeff` 恒返回
///       `XM_BAD_PARAM`）。
typedef struct XmPolyOpaque* XmPoly;

/**
 * @brief 由有理系数数组构造多项式。[STABLE]
 * @param[in]  nums  分子数组（长度 = count；低次在前；可为 NULL 当 count == 0）。
 * @param[in]  dens  分母数组（长度 = count；低次在前；**每项须非零**）。
 * @param[in]  count 系数个数（**必须 ≥ 0**）。
 * @param[out] out   新建的多项式句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空、count < 0，或（count > 0 时）nums / dens 为空。
 * @retval XM_DOMAIN    某个分母为零。
 * @retval XM_OOM       内存分配失败。
 * @note 每个系数会被**约分并令分母取正**（`den > 0` 且 `gcd(|num|, den) = 1`）⇒
 *       同一多项式的两种写法得到**同一**内部表示。
 * @note 末尾的零系数会被裁掉（零多项式 ⇒ 次数 -1）。
 * @warning 成功时 `*out` 是**新建**句柄；本层**不**释放 `*out` 原先持有的句柄 ⇒
 *          复用同一变量前请先 `XmNumberTheory_PolyRelease`（否则泄漏）。
 * @see XmNumberTheory_PolyFromI64(), XmNumberTheory_PolyRelease()
 */
XmStatus XmNumberTheory_PolyNew(const XmBigInt* nums, const XmBigInt* dens, int32_t count,
                                 XmPoly* out);

/**
 * @brief 由 64 位整数系数数组构造多项式（整系数快路径）。[STABLE]
 * @param[in]  coeffs 系数数组（长度 = count；低次在前；可为 NULL 当 count == 0）。
 * @param[in]  count  系数个数（**必须 ≥ 0**）。
 * @param[out] out    新建的多项式句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空、count < 0，或（count > 0 时）coeffs 为空。
 * @retval XM_OOM       内存分配失败。
 * @note 这是整系数（`Z[x]`）多项式的**便捷入口**；与 `XmNumberTheory_PolyNew` 等价
 *       （分母全为 1），但少一次分子/分母的构造。
 * @note 末尾的零系数会被裁掉。
 * @see XmNumberTheory_PolyNew()
 */
XmStatus XmNumberTheory_PolyFromI64(const int64_t* coeffs, int32_t count, XmPoly* out);

/**
 * @brief 释放多项式句柄。[STABLE]
 * @param[in] p 待释放句柄；传 NULL 时无操作（空指针安全）。
 * @return XmStatus 恒返回 XM_OK（释放失败无从表达，且不得吞错）。
 * @retval XM_OK 恒成功（释放失败无从表达；空指针亦然）。
 * @note 句柄由本层分配与回收，调用方**不得**自行释放其内部资源。
 * @warning 释放后的句柄不得再被使用（悬垂句柄的使用是未定义行为）。
 * @see XmNumberTheory_PolyNew()
 */
XmStatus XmNumberTheory_PolyRelease(XmPoly p);

/**
 * @brief 取多项式的次数。[STABLE]
 * @param[in]  p      多项式句柄。
 * @param[out] degree 次数（零多项式 ⇒ -1；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM p 为空或 degree 为空。
 * @see XmNumberTheory_PolyCoeff()
 */
XmStatus XmNumberTheory_PolyDegree(const XmPoly p, int32_t* degree);

/**
 * @brief 取第 `index` 个系数。[STABLE]
 * @param[in]  p     多项式句柄。
 * @param[in]  index 系数下标（`x^index` 的系数；**必须落在 [0, 次数]**）。
 * @param[out] num   分子（**新建**句柄；失败时不写）。
 * @param[out] den   分母（**新建**句柄；**恒 > 0**；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM p / num / den 为空，或 index 越界。
 * @retval XM_OOM       内存分配失败。
 * @note 分子与分母**互素**且分母为正 ⇒ 系数有**唯一**的表示。
 * @warning 成功时 `*num` / `*den` 是**新建**句柄，调用方必须自行
 *          `XmBigInt_Release`（本层不接管调用方原有的句柄）。
 * @see XmNumberTheory_PolyDegree()
 */
XmStatus XmNumberTheory_PolyCoeff(const XmPoly p, int32_t index, XmBigInt* num, XmBigInt* den);

/**
 * @brief 多项式加法。[STABLE]
 * @param[in]  a   左操作数。
 * @param[in]  b   右操作数。
 * @param[out] out 结果多项式（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_OOM       内存分配失败。
 * @retval XM_NUMERIC   系数相加的中间量（分子与对方分母的交叉乘积）幅值超出本构型的公共能力边界（> 65536 位）⇒ 算得动但溢出。
 * @note 系数逐项相加并约分 ⇒ 结果恒为**精确有理数**（误差恒为 0）。
 * @see XmNumberTheory_PolySub(), XmNumberTheory_PolyMul()
 */
XmStatus XmNumberTheory_PolyAdd(const XmPoly a, const XmPoly b, XmPoly* out);

/**
 * @brief 多项式减法。[STABLE]
 * @param[in]  a   被减数。
 * @param[in]  b   减数。
 * @param[out] out 结果多项式（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_OOM       内存分配失败。
 * @retval XM_NUMERIC   系数相减的中间量（分子与对方分母的交叉乘积）幅值超出本构型的公共能力边界（> 65536 位）⇒ 算得动但溢出。
 * @note 系数逐项相减并约分 ⇒ 结果恒为**精确有理数**（误差恒为 0）。
 * @see XmNumberTheory_PolyAdd(), XmNumberTheory_PolyMul()
 */
XmStatus XmNumberTheory_PolySub(const XmPoly a, const XmPoly b, XmPoly* out);

/**
 * @brief 多项式乘法（卷积）。[STABLE]
 * @param[in]  a   左操作数。
 * @param[in]  b   右操作数。
 * @param[out] out 结果多项式（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_OOM       内存分配失败。
 * @retval XM_NUMERIC   系数相乘的中间量（分子的乘积）幅值超出本构型的公共能力边界（> 65536 位）⇒ 算得动但溢出。
 * @note 逐项相乘后累加，**每个系数都保持约分状态** ⇒ 不产生「整体乘公共分母」的
 *       膨胀（05 篇 §4.2 纪律 7 的已知陷阱）。
 * @see XmNumberTheory_PolyAdd(), XmNumberTheory_PolyPow()
 */
XmStatus XmNumberTheory_PolyMul(const XmPoly a, const XmPoly b, XmPoly* out);

/**
 * @brief 多项式取相反数。[STABLE]
 * @param[in]  a   原多项式。
 * @param[out] out 结果多项式（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / out 为空。
 * @retval XM_OOM       内存分配失败。
 * @note 零多项式的相反数仍是零多项式（不存在 -0）。
 * @see XmNumberTheory_PolyScale()
 */
XmStatus XmNumberTheory_PolyNeg(const XmPoly a, XmPoly* out);

/**
 * @brief 多项式标量乘（标量为有理数 `num/den`）。[STABLE]
 * @param[in]  a   原多项式。
 * @param[in]  num 标量分子（**不得为零**）。
 * @param[in]  den 标量分母（**不得为零**）。
 * @param[out] out 结果多项式（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / num / den / out 为空。
 * @retval XM_DOMAIN    num 或 den 为零。
 * @retval XM_OOM       内存分配失败。
 * @retval XM_NUMERIC   系数与标量相乘的中间量幅值超出本构型的公共能力边界（> 65536 位）⇒ 算得动但溢出。
 * @note 标量为整数时（den == 1）走整数快路径（不产生分母）。
 * @see XmNumberTheory_PolyNeg()
 */
XmStatus XmNumberTheory_PolyScale(const XmPoly a, const XmBigInt num, const XmBigInt den,
                                   XmPoly* out);

/**
 * @brief 多项式带余除法（`Q[x]` 上的精确长除法）。[STABLE]
 * @param[in]  a         被除数。
 * @param[in]  b         除数（**不得为零多项式**）。
 * @param[out] quotient  商（**新建**句柄；失败时不写）。
 * @param[out] remainder 余数（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / quotient / remainder 为空。
 * @retval XM_DOMAIN    b 为零多项式（除以零无定义）。
 * @retval XM_OOM       内存分配失败。
 * @retval XM_NUMERIC   带余除法的中间量（首项系数之商与余式的乘积）幅值超出本构型的公共能力边界（> 65536 位）⇒ 算得动但溢出。
 * @note 恒有 `a = quotient · b + remainder` 且 `deg(remainder) < deg(b)`
 *       （或 `b` 的次数为 -1 时的平凡情形）⇒ 结果可由调用方独立复算。
 * @note 余数在 `Q[x]` 中**唯一**（整系数带余除法的余数不唯一，本接口不提供那种
 *       语义）。
 * @see XmNumberTheory_PolyGcd()
 */
XmStatus XmNumberTheory_PolyDivMod(const XmPoly a, const XmPoly b, XmPoly* quotient,
                                    XmPoly* remainder);

/**
 * @brief 多项式导数。[STABLE]
 * @param[in]  a   原多项式。
 * @param[out] out 导数多项式（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / out 为空。
 * @retval XM_OOM       内存分配失败。
 * @retval XM_NUMERIC   系数与次数相乘的中间量幅值超出本构型的公共能力边界（> 65536 位）⇒ 算得动但溢出。
 * @note 形式导数 `f'(x) = Σ i·a_i·x^(i-1)`；常数与零多项式的导数为零多项式。
 * @see XmNumberTheory_PolyEval()
 */
XmStatus XmNumberTheory_PolyDerivative(const XmPoly a, XmPoly* out);

/**
 * @brief 多项式幂（非负整数指数）。[STABLE]
 * @param[in]  a   底数多项式。
 * @param[in]  exp 指数（**必须 ≥ 0**）。
 * @param[out] out 结果多项式（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / out 为空。
 * @retval XM_OOM       内存分配失败。
 * @retval XM_NUMERIC   幂运算的中间量（平方-乘法的部分积）幅值超出本构型的公共能力边界（> 65536 位）⇒ 算得动但溢出。
 * @note 指数 0 ⇒ 常数多项式 1（**含 `0^0 = 1` 的约定**，与整数幂一致）。
 * @note 采用平方-乘法的快速幂 ⇒ 代价 `O(log exp)` 次乘法。
 * @see XmNumberTheory_PolyMul()
 */
XmStatus XmNumberTheory_PolyPow(const XmPoly a, uint32_t exp, XmPoly* out);

/**
 * @brief 多项式求值（Horner 规则）。[STABLE]
 * @param[in]  a     多项式句柄。
 * @param[in]  x     自变量（**整数**）。
 * @param[out] num   结果的分子（**新建**句柄；失败时不写）。
 * @param[out] den   结果的分母（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / x / num / den 为空，或 a 为零多项式（零多项式无值）。
 * @retval XM_OOM       内存分配失败。
 * @retval XM_NUMERIC   Horner 求值的中间量（累加器与求值点的乘积）幅值超出本构型的公共能力边界（> 65536 位）⇒ 算得动但溢出。
 * @note 求值点是**整数** ⇒ 结果恒为有理数（`Q[x]` 的系数使结果通常**不是**整数）。
 * @note 求值用 Horner 规则（`O(次数)` 次有理数乘加）⇒ 次数大时**不要**先展开幂。
 * @see XmNumberTheory_PolyDerivative()
 */
XmStatus XmNumberTheory_PolyEval(const XmPoly a, const XmBigInt x, XmBigInt* num, XmBigInt* den);

/**
 * @brief 取多项式的内容（content）。[STABLE]
 * @param[in]  a   多项式句柄。
 * @param[out] num 内容的分子（**新建**句柄；失败时不写）。
 * @param[out] den 内容的分母（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / num / den 为空。
 * @retval XM_OOM       内存分配失败。
 * @retval XM_NUMERIC   清分母时的最小公倍数（或系数与倍数之积）幅值超出本构型的公共能力边界（> 65536 位）⇒ 算得动但溢出。
 * @note 内容 `c` 的定义：`a = c · primitive(a)`，其中 `primitive(a)` 是**整系数**
 *       且系数 gcd 为 1、首项系数为正的多项式（见
 *       `XmNumberTheory_PolyPrimitivePart`）。⇒ 内容是**唯一**的有理数。
 * @note 内容是**带符号**的：符号与 `a` 的首项系数一致（首项为负 ⇒ 内容为负）
 *       ⇒ 上面的恒等式 `a = c · primitive(a)` **恒成立**（符号由内容承担，因为
 *       本原部分的首项系数恒为正）。
 * @see XmNumberTheory_PolyPrimitivePart()
 */
XmStatus XmNumberTheory_PolyContent(const XmPoly a, XmBigInt* num, XmBigInt* den);

/**
 * @brief 取多项式的本原部分（primitive part）。[STABLE]
 * @param[in]  a   多项式句柄。
 * @param[out] out 本原部分（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / out 为空。
 * @retval XM_OOM       内存分配失败。
 * @retval XM_NUMERIC   清分母时的最小公倍数（或系数与倍数之积）幅值超出本构型的公共能力边界（> 65536 位）⇒ 算得动但溢出。
 * @note 本原部分恒为**整系数**、系数 gcd 为 1、且**首项系数为正** ⇒ 唯一。
 * @note 零多项式的本原部分为零多项式。
 * @see XmNumberTheory_PolyContent(), XmNumberTheory_PolyNormalizeSign()
 */
XmStatus XmNumberTheory_PolyPrimitivePart(const XmPoly a, XmPoly* out);

/**
 * @brief 符号归一：把首项系数取正。[STABLE]
 * @param[in]  a   多项式句柄。
 * @param[out] out 归一后的多项式（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / out 为空。
 * @retval XM_OOM       内存分配失败。
 * @note 只改**整体符号**：首项系数为负时整体取反；其余不变 ⇒ 归一后 `a` 与 `out`
 *       只差一个整体符号（可由调用方独立复算）。
 * @note 零多项式的首项系数为 0 ⇒ 归一后仍是零多项式。
 * @see XmNumberTheory_PolyPrimitivePart()
 */
XmStatus XmNumberTheory_PolyNormalizeSign(const XmPoly a, XmPoly* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_NUMBERTHEORY_POLY_H */
