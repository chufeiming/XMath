/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Types.hpp
 *  模块:   arith（L0 精确与任意精度算术） / internal（内部表示与共享助手声明）
 *  职责:   三个精确值类型的内部表示（Rep）、不变量常量、长度上限常量、
 *          内置回退尾数原语与文本化原语的声明，以及跨 TU 共享的唯一一份助手实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 内部布局自有、公共面不透明**（`txt/XMath/04_L0精确与任意精度算术设计.md
 *      §2.2`）：公共面只有 `XmBigInt` / `XmRational` / `XmFixed` 三个不透明指针，
 *      布局与后端切换只发生在这一层。Rep 结构因此是**实现细节**，不得出现在任何
 *      公共头里（否则公共 ABI 立刻被布局绑死，04 篇 §2.4 第 3 条）。
 *
 *      **R2 共享助手只有一份实现**（04 篇 §6 锚点 24）：凡被两个以上文件用到的
 *      助手，一律提到本层 Internal 头并加 `XmI` 前缀；**禁止**各文件私持一份
 *      `static` 重复实现——两份实现迟早漂移，而漂移的溢出判定会静默给出错误
 *      结果。故「复制 / 加 / 减 / 乘 + 所有权转移」这组助手在此定义一次。
 *
 *      **R3 尾数按「字」规范化**：最高字非零 ⇒「零」有唯一表示（sign=0 且无字），
 *      相等判定与哈希无需特例分支（04 篇 §2）。规范化在**构造点强制**、在运算
 *      返回前**再次**执行（04 篇 §4.4 纪律 9）：不变量交给调用方维护等于没有
 *      不变量。
 *
 *      **R4 内存只走 Core 的分配器**：尾数缓冲经 `XmMem_Alloc` 申请、`XmMem_Free`
 *      归还（01 篇 §5：禁裸内存分配与裸释放）。本头因此**不**含模板、
 *      不含异常、不含静态可变状态。
 *
 *      **R5 能力边界是常量而非运行期状态**：04 篇 §4.3 把"表示能力边界"写成
 *      **可预知的常量**（不是待补的 bug）。固化成常量后，能力查询
 *      （`XmBigInt_MaxBits`）便只是查表 ⇒ 降级**可预知**（04 篇 §4.3 纪律 5）。
 *      ⚠ **rev2 订正**：台账 A-049 登记的"L0-Arith 的内置 BigInt 后端幅值上限
 *      只有 64 位"已在本轮**补齐为多字内核** ⇒ 能力边界由 64 位上移到
 *      `kXmIBigIntPublicMaxLimbs`（1024 字 = 65536 位）。**上限从常量查表，
 *      不从运行期状态推导**这条纪律不变。
 *
 *      **R6 整数与有理数的能力边界**是**两个不同的常量**：整数是任意精度值
 *      语义（幅值上界只受内存与算法代价约束 ⇒ 65536 位）；有理数的内核是
 *      **欧几里得规约**，其步数随位数增长 ⇒ 分子/分母仍限 64 位。把两者写成
 *      同一个常量就是谎称能力（04 篇 §4.3 纪律 6：能力边界不是待补的 bug，
 *      也不是可以随手放宽的承诺）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、arith/bigint（仅类型别名与句柄声明）
 *  导出:   XmBigIntOpaque、XmRationalOpaque、XmFixedOpaque 三个内部布局；
 *          xm::arith 命名空间内的 Rep 结构、不变量常量、尾数原语、文本化原语
 *          与共享助手
 *  不变量: XmBigIntRep 满足 sign==0 ⇒ nlimbs==0、nlimbs>0 ⇒ 最高字非零；
 *          XmRationalRep 恒满足 分母 > 0 且 gcd(|分子|,分母)==1；
 *          XmFixedRep 恒满足 units >= 0、sign==0 ⇒ units==0
 *  线程:   immutable（无全局可变状态；Rep 本身由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O201：L0-Arith 内部表示与尾数原语）
 *      2026-10-22  rev2  多字能力边界（台账 A-049）：幅值上限 64 位 → 65536 位
 *                    （1024 字），新增文本化原语声明与两条边界判定助手
 *============================================================================*/
#ifndef XMATH_ARITH_INTERNAL_TYPES_H
#define XMATH_ARITH_INTERNAL_TYPES_H

#include <stdint.h>

#include "XMath/Arith/BigInt.h"
#include "XMath/Core/Status.h"

namespace xm {
namespace arith {

/// 尾数长度硬上限（字）：2²⁰ 字 = 8 MiB（04 篇 §4.3 的长度上限；**结构性天花板**）
/// @note 这是**分配层面的**天花板（防止一次请求吃掉任意内存），不是公共面承诺的
///       能力边界；公共面的能力边界见 `kXmIBigIntPublicMaxLimbs`。
constexpr int32_t kXmIBigIntMaxLimbs = 1 << 20;

/// 公共 API 的幅值上限（字）：2¹⁰ 字 = 1024 字 = 8 KiB/值
/// @note 这是**公共面承诺的能力边界**（`XmBigInt_MaxBits` 报告的就是它）：
///       超过它 ⇒ 输入侧 `XM_UNSUPPORTED`（表示能力边界）、运算侧 `XM_NUMERIC`
///       （算得动但溢出），两者必须可区分（04 篇 §4.3 纪律 5 第 5 条）。
constexpr int32_t kXmIBigIntPublicMaxLimbs = 1 << 10;

/// 公共 API 的幅值上限（位）：65536 位（= 1024 字 × 64 位）
constexpr int32_t kXmIBigIntMaxBits = kXmIBigIntPublicMaxLimbs * 64;

/// 有理数的分子/分母上限（位）：64
/// @note **与整数的公共上限刻意不同**：有理数的内核是**欧几里得规约**，其步数随
///       位数增长 ⇒ 把有理数放到与整数同一边界会让规约代价失控（盒式头 R6）。
constexpr int32_t kXmIRationalMaxBits = 64;

/// 有理数构造入口的输入上限（字）：2 字 = 128 位
/// @note 规约后的分子/分母仍受 `kXmIRationalMaxBits` 约束；这条上限约束的是
///       **构造入口的输入幅值**，作用是把欧几里得规约的步数钉在可预期的量级内。
constexpr int32_t kXmIRationalMaxInputLimbs = 2;

/// 定标数可表示的最大二进制小数位数（幅值 64 位 ⇒ 缩放后仍需装得下）
constexpr int32_t kXmIFixedMaxFracBits = 63;

/// 任意精度整数内部表示：符号 + 尾数（小端序，64 位字）
struct XmBigIntRep {
    int32_t sign;    ///< -1 / 0 / +1；0 表示数值为零（此时 limbs 为空）
    int32_t nlimbs;  ///< 尾数长度（单位 = 64 位字）；规范化后最高字非零
    uint64_t* limbs; ///< 尾数，小端序（最低位字在前）
};

/// 有理数内部表示：两个整数表示（规约性由构造点保证）
struct XmRationalRep {
    XmBigIntRep num; ///< 分子（可负）
    XmBigIntRep den; ///< 分母（恒 > 0，与分子互素）
};

/// 定标数内部表示：符号 + 固定小数位 + 64 位幅值单位数
struct XmFixedRep {
    int8_t sign;     ///< -1 / 0 / +1
    int32_t fracBits; ///< 二进制小数位数（创建时固定，生命周期内不变）
    int64_t units;   ///< 幅值单位数（以 2^-fracBits 为单位）；值 = sign × units × 2^-fracBits
};

/* ── 尾数原语（内置回退后端；实现在 src/Arith/Backend/BigIntBuiltin.cpp）────
 *
 * 所有权口径：**out 的尾数缓冲由本组函数接管**——函数成功时把 out 换成新分配的
 * 缓冲并释放旧缓冲；失败时 out 保持原样（不写）。故调用方只需保证 out 初始
 * 归零（XmI_BigIntEmptyRep）或传入一个已拥有的 Rep。
 * ──────────────────────────────────────────────────────────────────────── */

/// 释放 Rep 的尾数缓冲并复位为"零"（sign=0、nlimbs=0、limbs=NULL）
void XmI_BigIntReset(XmBigIntRep* rep);

/// 尾数缓冲的**所有权转移**（move；不是浅拷贝，也不是 memcpy 式值语义）
/// 为什么需要它：结构体赋值会复制指针，随后两处各持一份 ⇒ 双重释放。
/// 04 篇 §2.4 纪律 1 禁的正是这种"看起来像拷贝、实际共享可写资源"的做法。
void XmI_BigIntMove(XmBigIntRep* dst, XmBigIntRep* src);

/// 分配 nlimbs 个尾数字并清零（nlimbs <= 0 时得到"零"表示）
XmStatus XmI_BigIntAlloc(int32_t nlimbs, XmBigIntRep* rep);

/// 显式复制 Rep（逐字复制，不做浅拷贝）
XmStatus XmI_BigIntCopyRep(const XmBigIntRep* src, XmBigIntRep* dst);

/// 规范化：去掉高位零字；nlimbs == 0 时 sign 归零
void XmI_BigIntNormalize(XmBigIntRep* rep);

/// 由 64 位幅值设置 Rep（sign 取 ±1；0 ⇒ 零表示）
XmStatus XmI_BigIntSetU64(uint64_t magnitude, int32_t sign, XmBigIntRep* rep);

/// 幅值比较：-1 / 0 / +1（只比较尾数，不看符号）
int32_t XmI_BigIntCmpMag(const XmBigIntRep* a, const XmBigIntRep* b);

/// 幅值加：out = |a| + |b|
XmStatus XmI_BigIntAddMag(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* out);

/// 幅值减：out = |a| - |b|（要求 |a| >= |b|，否则 XM_DOMAIN）
XmStatus XmI_BigIntSubMag(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* out);

/// 幅值乘：out = |a| × |b|（朴素 O(n²)，无 Karatsuba / FFT）
XmStatus XmI_BigIntMulMag(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* out);

/// 幅值整除取余：out_q = |a| / |b|、out_r = |a| % |b|（|b| == 0 ⇒ XM_DOMAIN）
XmStatus XmI_BigIntDivModMag(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* out_q,
                              XmBigIntRep* out_r);

/// 幅值最大公约数：out = gcd(|a|, |b|)（欧几里得辗转相除）
XmStatus XmI_BigIntGcdMag(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* out);

/// 幅值的二进制位长（零 ⇒ 0）
int32_t XmI_BigIntBitLength(const XmBigIntRep* rep);

/* ── 文本化底座（内置回退后端；实现在 src/Arith/Backend/BigIntDecimal.cpp）── */

/**
 * 解析无符号数字串（任意进制 2..36）⇒ 幅值（多字）
 * @param[in]  digits  数字串（**不含**符号；符号由调用方剥离并另行置位）
 * @param[in]  ndigits 数字个数
 * @param[in]  base    进制（2..36）
 * @param[out] out     产出的 Rep（**失败时不写**）
 * @return XM_OK 解析成功。
 * @retval XM_BAD_PARAM digits / out 为空，或 base 越界。
 * @retval XM_DOMAIN    空串或含非法数字字符（不属于该进制）。
 * @retval XM_UNSUPPORTED 幅值超出公共能力边界（kXmIBigIntPublicMaxLimbs）。
 * @retval XM_OOM       分配失败。
 * @note 零的规范形：`sign == 0` 且无尾数字（04 篇 §2.1）。
 */
XmStatus XmI_BigIntParseMagnitude(const char* digits, int32_t ndigits, int32_t base,
                                  XmBigIntRep* out);

/**
 * 把幅值写成十进制数字（**高位在前**、无符号、不含结尾 '\0'）
 * @param[in]  rep    幅值
 * @param[out] digits 目标缓冲；传 NULL 时只报位数（不写任何字符）
 * @param[in]  cap    缓冲容量（字节；digits 为 NULL 时忽略）
 * @param[out] ndigits 十进制位数（不含 '\0'）
 * @return XM_OK 成功。
 * @retval XM_BAD_PARAM rep / ndigits 为空。
 * @retval XM_OOM       分配失败。
 * @note 调用方保证 `digits` 非 NULL 时容量足够（公共 API 层先查容量再填充）。
 */
XmStatus XmI_BigIntToDecimal(const XmBigIntRep* rep, char* digits, int32_t cap, int32_t* ndigits);

/* ── 跨 TU 共享的助手（唯一一份实现；见盒式头 R2）────────────────────────── */

/// 幅值是否装得进**单个** 64 位字（有理数的分子/分母边界）
/// @note 内联而非外置调用：64 位路径每次算术都要问一次边界，外置调用会给热路径
///       加一次函数调用（01 篇 §7 的"共享助手只有一份"并不要求外置定义）。
inline bool XmI_BigIntFitsSingleLimb(const XmBigIntRep* rep)
{
    if (rep == nullptr) {
        return true;
    }
    return rep->nlimbs <= 1;
}

/// 幅值是否落在**公共 API 的能力边界**内（≤ kXmIBigIntPublicMaxLimbs 字）
inline bool XmI_BigIntFitsPublic(const XmBigIntRep* rep)
{
    if (rep == nullptr) {
        return true;
    }
    return rep->nlimbs <= kXmIBigIntPublicMaxLimbs;
}

/// 归零的 Rep（未持有尾数缓冲）
inline XmBigIntRep XmI_BigIntEmptyRep()
{
    XmBigIntRep rep;
    rep.sign = 0;
    rep.nlimbs = 0;
    rep.limbs = nullptr;
    return rep;
}

/// 设置符号（零的统一表示：幅值为空时符号恒归零）
inline void XmI_BigIntSetSign(XmBigIntRep* rep, int32_t sign)
{
    rep->sign = (rep->nlimbs == 0) ? 0 : sign;
}

/// dst ← src 的副本（dst 原有缓冲被释放并接管）
inline XmStatus XmI_BigIntCopyTo(const XmBigIntRep* src, XmBigIntRep* dst)
{
    XmBigIntRep tmp = XmI_BigIntEmptyRep();
    const XmStatus st = XmI_BigIntCopyRep(src, &tmp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigIntMove(dst, &tmp);
    return XM_OK;
}

/// dst ← |a| + |b|（幅值加）
inline XmStatus XmI_BigIntAddMagTo(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* dst)
{
    XmBigIntRep tmp = XmI_BigIntEmptyRep();
    const XmStatus st = XmI_BigIntAddMag(a, b, &tmp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigIntMove(dst, &tmp);
    return XM_OK;
}

/// dst ← |a| - |b|（要求 |a| >= |b|）
inline XmStatus XmI_BigIntSubMagTo(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* dst)
{
    XmBigIntRep tmp = XmI_BigIntEmptyRep();
    const XmStatus st = XmI_BigIntSubMag(a, b, &tmp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigIntMove(dst, &tmp);
    return XM_OK;
}

/// dst ← |a| × |b|（幅值乘）
inline XmStatus XmI_BigIntMulMagTo(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* dst)
{
    XmBigIntRep tmp = XmI_BigIntEmptyRep();
    const XmStatus st = XmI_BigIntMulMag(a, b, &tmp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigIntMove(dst, &tmp);
    return XM_OK;
}

/// dst ← |a| / |b| 的商（整除；|b| == 0 ⇒ XM_DOMAIN）
inline XmStatus XmI_BigIntDivMagTo(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* dst)
{
    XmBigIntRep quot = XmI_BigIntEmptyRep();
    XmBigIntRep rem = XmI_BigIntEmptyRep();
    const XmStatus st = XmI_BigIntDivModMag(a, b, &quot, &rem);
    XmI_BigIntReset(&rem);
    if (!XM_SUCCEEDED(st)) {
        XmI_BigIntReset(&quot);
        return st;
    }
    XmI_BigIntMove(dst, &quot);
    return XM_OK;
}

} /* namespace arith */
} /* namespace xm */

/// 整数句柄的内部布局（公共头里是不透明声明；**布局只此一处定义**）
struct XmBigIntOpaque {
    xm::arith::XmBigIntRep rep; ///< 唯一的状态：符号 + 尾数
};

namespace xm {
namespace arith {

/// 由 Rep 构造整数句柄（所有权转移；句柄的分配与回收只此一处）
XmStatus XmI_BigIntMakeHandle(XmBigIntRep* rep, XmBigInt* out);

} /* namespace arith */
} /* namespace xm */

/* ── 多精度实数（04 篇 §2.1 的第四种精确值类型）─────────────────────────────
 *
 * 追加说明（2026-10-24，W-L1）：本块**只追加**、不改动既有内容（有序数与有理数
 * 的 Rep 与助手一字未动）⇒ 既有类型的内部布局与行为零变更。
 * ──────────────────────────────────────────────────────────────────────────── */

namespace xm {
namespace arith {

/// 多精度实数的公共精度上限（位）：**53**（无 MPFR）/ **65536**（MPFR 构型）
/// @note 这是**能力边界**，不是待补的 bug（04 篇 §4.3 纪律 6 / §4.3 能力边界表）。
///       **无 MPFR 构型**（`XM_HAVE_MPFR=0`）按 03 篇 §7「MPFR 缺后端时退回 f64」
///       落地：实际精度 53 位 ⇒ `XmBigReal_MaxPrecision` 报告 53 ⇒ 降级**可预知**
///       （纪律 5 第 3 条）。
///       **MPFR 构型**（`XM_HAVE_MPFR=1`）由 `src/Arith/Backend/BigRealMpfr.cpp`
///       提供**真多精度**内核 ⇒ 上限取 **65536 位**：① 与本仓整数的幅值上限
///       （`kXmIBigIntMaxBits` = 65536 位）**同量级** ⇒ 两类精确值的内存足迹
///       （每个值 1 KiB 尾数）同阶；② 远低于 MPFR 的 `MPFR_PREC_MAX` ⇒ 上限
///       由**本仓的幅值纪律**而不是第三方库决定；③ 实数的十进制精确展开位数约为
///       位数的 0.301 倍 ⇒ 65536 位 ⇒ 约 19728 位十进制（见 04 篇 §7 的
///       `ToStr` 能力边界登记）。
/// @note ⚠ **上限随构型变化 ⇒ 公共头不得写死 53**：`BigReal.h` 的注释已按
///       「本构型的上限由 `XmBigReal_MaxPrecision()` 查询」口径书写（23 篇 §5：
///       公共面只承诺**可查询**的能力边界，不承诺某个具体数值）。
#if XM_HAVE_MPFR
constexpr int32_t kXmIBigRealMaxPrec = 65536;
#else
constexpr int32_t kXmIBigRealMaxPrec = 53;
#endif

/// 多精度实数的最小精度（位）：2（04 篇 §2.1 的不变量 `prec ≥ 2`）
constexpr int32_t kXmIBigRealMinPrec = 2;

/// 多精度实数的尾数字数（按精度导出）：`(prec + 63) / 64`
/// @note Rep 的布局**不含字数字段**（04 篇 §2.2 的 `XmBigRealRep` 只有 sign /
///       prec / exp2 / limbs / rnd）⇒ 字数由精度唯一确定 ⇒ 零歧义。
constexpr int32_t XmI_BigRealWords(int32_t prec)
{
    return (prec + 63) / 64;
}

/// 多精度实数内部表示：符号 + 精度 + 二进制指数 + 尾数 + 舍入模式 + 降级标志
/// @note 值 = `sign × (limbs 表达的 p 位小数) × 2^exp2`，即
///       `sign × M × 2^(exp2 - p)`（M 为 p 位整数，最高字最高位为 1）。
/// @note **精度与舍入模式随值携带**（04 篇 §2.4 第 2 条）⇒ 无全局可变状态
///       ⇒ 同一输入 + 同一精度 ⇒ 同一结果（03 篇 §6 的位级可复现）。
/// @note **降级标志 `degraded`**（2026-10-24 rev5，W-L1 的 M2 整改追加）：该值曾经
///       被请求过**超过本构型上限**的精度（> 53 位）而按上限（53 位）计算 ⇒ 其
///       「请求的精度」与「实际精度」不一致 ⇒ 误差界**无一般性上界**
///       （03 篇 §3.3 的「误差界未知」出口 ⇒ `{+inf,+inf}`）。⚠ 该标志是**值的历史**
///       而不是**值的性质**：降级后若调用方再按可满足的精度重设（`SetPrec(p ≤ 53)` /
///       `SetPrecExact(p ≤ 53)`），标志即清除 ⇒ 误差界回到有限档。
struct XmBigRealRep {
    int8_t sign;     ///< -1 / 0 / +1（0 表示数值为零；本类型**不存在 -0**）
    int32_t prec;    ///< 有效位精度 p（bit），恒 ≥ 2
    int64_t exp2;    ///< 二进制指数：值 = sign × 0.mantissa × 2^exp2
    uint64_t* limbs; ///< 尾数，p 位，最高位规范化置 1（小端序，64 位字）
    int8_t rnd;      ///< 舍入模式（XmRnd；随值携带）
    int8_t degraded; ///< 0/1：1 = 精度曾被降级（请求 > 53 位、实际按 53 位算）
};

} /* namespace arith */
} /* namespace xm */

#endif /* XMATH_ARITH_INTERNAL_TYPES_H */
