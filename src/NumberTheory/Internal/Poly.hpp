/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Poly.hpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / internal（多项式内部表示与共享助手）
 *  职责:   `Q[x]` 多项式的内部表示：有理系数对、稠密系数数组、共享算术原语
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 系数是「分子/分母句柄对」，`Z[x]` 是「分母 ≡ 1」的子情形**：一条
 *      多项式既要覆盖 `Z[x]`（整系数）又要覆盖 `Q[x]`（有理系数），若分成两个
 *      类型就要写两份算术骨架 ⇒ 两份实现必然漂移（05 篇 §2.1「三者只差系数环…
 *      所有多项式算法写成同一份骨架，不写两份」）。故内部只存**一对句柄**：
 *      `den > 0` 且 `gcd(|num|, den) = 1` ⇒ **`Z[x]` 落进来就是 `den ≡ 1`**，
 *      `Q[x]` 不需要第二套容器。系数取自 **L0-Arith 的公共 `XmBigInt`**（不是本层
 *      自带的 `XmIBigInt`）：28 篇 D-40 已裁定「L1 的算术与比较路径下沉到公共
 *      `XmBigInt`」，而 gcd / 移位 / 模幂留在层内 ⇒ 本头正是该裁定的落点。
 *
 *      **R2 分子的整数性检查是「分母是否等于 1」**：`den ≡ 1` 即整系数 ⇒ 算术
 *      原语走**整数快路径**（免去每次约分的 gcd）⇒ 整系数多项式的乘法与除法
 *      不产生任何分母 ⇒ 05 篇 §4.2 纪律 7 警告的「用 LCM 分数做多项式乘法会让
 *      中间系数膨胀」在默认路径上**不会发生**（本层**从不**把整条多项式整体乘
 *      以公共分母）。
 *
 *      **R3 GCD 走「清分母 ⇒ 整系数 PRS ⇒ 回有理」的整数路径**：05 篇 §4.2
 *      纪律 7 明写「`Q[x]` 路径不得用 LCM 分数做乘法，而走『内容 + 首项分解 ⇒
 *      `Z[x]` 的整系数算法 ⇒ 最后一次性转回有理数』」。故 GCD 的实现是：先把两条
 *      输入各自清分母（**一次**，不是每次乘法），取内容得本原部分，在**整系数**
 *      上跑带内容约除的 Euclid（PRS），最后一次性转回有理并首一化。整系数 PRS 的
 *      每一步都除掉内容 ⇒ 中间系数不膨胀。
 *
 *      **R4 值对象是 POD + 显式释放**：本仓禁 placement new（22 篇 §4 的 L004）
 *      ⇒ 裸块里只能放平凡可复制类型 ⇒ 多项式**不得**用带析构的类表示。故内部
 *      多项式是 `XmPolyOpaque`（两个裸指针 + 计数），由 `XmI_PolyFree` 显式释放；
 *      公共句柄 `XmPoly` 指向同一结构 ⇒ **公共 ABI 面不含任何布局**（00 篇 §6.2），
 *      也不泄漏层内前缀（公共头里不出现本头的任何符号）。
 *
 *      **R5 失败路径不留半成品**：所有多项式原语都**先在局部建好、全部成功后
 *      才写进出参** ⇒ 失败时出参保持「空多项式」（`count = 0`）⇒ 调用方统一
 *      用 `XmI_PolyFree` 释放永远是安全的（22 篇 §3.1 的同款纪律：失败不写半成品）。
 *------------------------------------------------------------------------------
 *  依赖:   arith/bigint、core/status、core/mem
 *  导出:   xm::numtheory 命名空间内的 XmI_Rat 系与 XmI_Poly 系助手
 *  不变量: 系数恒满足 den > 0 且 gcd(|num|, den) = 1；多项式末项系数非零
 *          （零多项式的 count = 0）；失败路径不改写出参
 *  线程:   confined（多项式由调用方独占；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式与有限域）
 *============================================================================*/
#ifndef XMATH_NUMBERTHEORY_INTERNAL_POLY_H
#define XMATH_NUMBERTHEORY_INTERNAL_POLY_H

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"
#include "XMath/Arith/BigInt.h"
#include "XMath/NumberTheory/Poly.h"

#include <cstdint>

/**
 * 公共不透明句柄 `XmPoly` 的**布局定义**（公共头只前置声明，本头给布局）。
 * @note 放在**全局作用域**是必须的：公共头的 `typedef struct XmPolyOpaque* XmPoly;`
 *       已把该结构声明在全局作用域，此处若放进 `xm::numtheory` 就是**另一个类型**，
 *       句柄与布局将不再匹配。
 * @note 字段顺序与对齐：两个指针 + 两个 32 位整数 ⇒ 8 字节对齐、`sizeof` = 24。
 */
struct XmPolyOpaque {
    XmBigInt* nums;   ///< 分子数组（长度 = count；每项为 `XmBigInt` 句柄）
    XmBigInt* dens;   ///< 分母数组（长度 = count；每项为 `XmBigInt` 句柄）
    int32_t count;    ///< 系数个数（低次在前）；0 ⇒ 零多项式
    int32_t reserved; ///< 填充（保持 8 字节对齐；恒为 0）
};

namespace xm {
namespace numtheory {

/* ── 整数助手（走公共 `XmBigInt`；gcd 留在层内，见 D-40）────────────────────── */

/// 判定整数是否为 0
bool XmI_BigIsZero(const XmBigInt v);

/// 判定整数是否为 1
bool XmI_BigIsOne(const XmBigInt v);

/// 最大公约数（**恒非负**；Euclid 口径：反复取 `Mod`，与层内的 Stein 二进制 gcd
/// 属**不同算法族** ⇒ 可互为参照）
/// @param[in]  a   左操作数（可负）
/// @param[in]  b   右操作数（可负）
/// @param[out] out 结果句柄（失败时不写）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_BAD_PARAM a / b / out 为空。
/// @note `a = b = 0` ⇒ 结果为 0（约定）。
XmStatus XmI_GcdBig(const XmBigInt a, const XmBigInt b, XmBigInt* out);

/* ── 有理系数原语（分母恒正、已约分）───────────────────────────────────────── */

/// 归一化有理数：分母取正、分子分母互素
/// @param[in]  num   分子（句柄）
/// @param[in]  den   分母（句柄；不得为零）
/// @param[out] outNum 归一后的分子（新建句柄；失败时不写）
/// @param[out] outDen 归一后的分母（新建句柄；失败时不写）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_BAD_PARAM 任一入参为空。
/// @retval XM_DOMAIN    分母为零。
/// @note 分母为 1 时走**整数快路径**（不约分 ⇒ 不必算 gcd）。
XmStatus XmI_RatNorm(const XmBigInt num, const XmBigInt den, XmBigInt* outNum, XmBigInt* outDen);

/// 有理数加法：`an/ad + bn/bd`
XmStatus XmI_RatAdd(const XmBigInt an, const XmBigInt ad, const XmBigInt bn, const XmBigInt bd,
                     XmBigInt* outNum, XmBigInt* outDen);

/// 有理数减法：`an/ad - bn/bd`
XmStatus XmI_RatSub(const XmBigInt an, const XmBigInt ad, const XmBigInt bn, const XmBigInt bd,
                     XmBigInt* outNum, XmBigInt* outDen);

/// 有理数乘法：`an/ad · bn/bd`
XmStatus XmI_RatMul(const XmBigInt an, const XmBigInt ad, const XmBigInt bn, const XmBigInt bd,
                     XmBigInt* outNum, XmBigInt* outDen);

/// 有理数除法：`an/ad ÷ bn/bd`（除数不得为零）
XmStatus XmI_RatDiv(const XmBigInt an, const XmBigInt ad, const XmBigInt bn, const XmBigInt bd,
                     XmBigInt* outNum, XmBigInt* outDen);

/// 有理数幂（指数非负；`0^0 = 1` 的约定与整数幂一致）
XmStatus XmI_RatPow(const XmBigInt an, const XmBigInt ad, uint32_t exp, XmBigInt* outNum,
                     XmBigInt* outDen);

/// 有理数比较：-1 / 0 / +1
int32_t XmI_RatCmp(const XmBigInt an, const XmBigInt ad, const XmBigInt bn, const XmBigInt bd);

/* ── 多项式原语（稠密、低次在前、末项系数非零）────────────────────────────── */

/// 释放多项式（逐个释放系数句柄并回收两个数组）；传空指针是无操作
void XmI_PolyFree(XmPolyOpaque* p);

/// 分配系数数组（`count` 个分子 + `count` 个分母；全部初始化为 NULL）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_BAD_PARAM p 为空或 count < 0。
/// @retval XM_OOM       数组申请失败（此时出参保持调用前状态）。
XmStatus XmI_PolyAlloc(XmPolyOpaque* p, int32_t count);

/// 深拷贝（系数句柄逐个复制；**不复用**句柄 ⇒ 两份多项式互不影响）
XmStatus XmI_PolyCopy(const XmPolyOpaque* src, XmPolyOpaque* dst);

/// 次数（零多项式 ⇒ -1）
int32_t XmI_PolyDegree(const XmPolyOpaque* p);

/// 是否为零多项式
bool XmI_PolyIsZero(const XmPolyOpaque* p);

/// 取系数（`index` 越界 ⇒ XM_BAD_PARAM）
/// @param[out] outNum 分子（新建句柄；失败时不写）
/// @param[out] outDen 分母（新建句柄；失败时不写）
XmStatus XmI_PolyCoeff(const XmPolyOpaque* p, int32_t index, XmBigInt* outNum, XmBigInt* outDen);

/// 写系数（**接管** `num` / `den` 的所有权：调用方交出句柄后不得再释放）
XmStatus XmI_PolySetCoeff(XmPolyOpaque* p, int32_t index, const XmBigInt num, const XmBigInt den);

/// 去掉末端的零系数（保持「末项系数非零」不变式；零多项式 ⇒ count = 0）
void XmI_PolyTrim(XmPolyOpaque* p);

/// 多项式加法
XmStatus XmI_PolyAdd(const XmPolyOpaque* a, const XmPolyOpaque* b, XmPolyOpaque* out);

/// 多项式减法
XmStatus XmI_PolySub(const XmPolyOpaque* a, const XmPolyOpaque* b, XmPolyOpaque* out);

/// 多项式乘法（卷积）
XmStatus XmI_PolyMul(const XmPolyOpaque* a, const XmPolyOpaque* b, XmPolyOpaque* out);

/// 多项式取相反数
XmStatus XmI_PolyNeg(const XmPolyOpaque* a, XmPolyOpaque* out);

/// 多项式标量乘（标量为有理数 `cn/cd`）
XmStatus XmI_PolyScale(const XmPolyOpaque* a, const XmBigInt cn, const XmBigInt cd,
                        XmPolyOpaque* out);

/// 多项式带余除法（除数不得为零；商与余数在 `Q[x]` 中精确）
XmStatus XmI_PolyDivMod(const XmPolyOpaque* a, const XmPolyOpaque* b, XmPolyOpaque* quotient,
                         XmPolyOpaque* remainder);

/// 多项式导数
XmStatus XmI_PolyDeriv(const XmPolyOpaque* a, XmPolyOpaque* out);

/// 多项式求值（Horner；`x` 为有理数 `xn/xd`）
XmStatus XmI_PolyEval(const XmPolyOpaque* a, const XmBigInt xn, const XmBigInt xd, XmBigInt* outNum,
                       XmBigInt* outDen);

/// 清分母：把有理系数多项式整体乘以**分母的最小公倍数** ⇒ 整数系数多项式
/// @param[out] out   整数系数多项式（新建；失败时不写）
/// @param[out] scale 所乘的倍数（新建句柄；失败时不写）
/// @note 这是 05 篇 §4.2 纪律 7 的「内容 + 首项分解」的第一步，**只做一次**。
XmStatus XmI_PolyToInteger(const XmPolyOpaque* a, XmPolyOpaque* out, XmBigInt* scale);

/// 整数系数多项式的内容（各系数绝对值的 gcd；零多项式 ⇒ 0）
XmStatus XmI_PolyContentInt(const XmPolyOpaque* a, XmBigInt* out);

/// 整数系数多项式的本原部分（系数 gcd = 1 且首项系数为正）
XmStatus XmI_PolyPrimitiveInt(const XmPolyOpaque* a, XmPolyOpaque* out);

/// 整系数多项式的**带内容约除 Euclid**（PRS）：返回首一化的 gcd
/// @note 输入必须是整数系数多项式（调用方先清分母）；每一步的余式都除掉内容
///       ⇒ 中间系数不膨胀（05 篇 §4.2 纪律 7）。
XmStatus XmI_PolyGcdInteger(const XmPolyOpaque* a, const XmPolyOpaque* b, XmPolyOpaque* out);

/* ── 公共句柄的封装（句柄 = 内部表示的所有权容器）────────────────────────── */

/// 把内部表示的所有权移交给一个**新建**的公共句柄
/// @param[in,out] impl 内部表示（成功时其内容被搬空，调用方**不得**再释放）
/// @param[out]    out  新建的公共句柄（失败时不写）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_BAD_PARAM impl / out 为空。
/// @retval XM_OOM       句柄分配失败（此时 `impl` 保持原状，调用方仍需释放）。
XmStatus XmI_PolyHandleNew(XmPolyOpaque* impl, XmPoly* out);

/// 释放公共句柄（含内部表示的系数句柄与数组）
void XmI_PolyHandleFree(XmPoly p);

} /* namespace numtheory */
} /* namespace xm */

#endif /* XMATH_NUMBERTHEORY_INTERNAL_POLY_H */
