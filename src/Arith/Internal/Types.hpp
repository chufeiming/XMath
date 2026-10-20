/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Types.hpp
 *  模块:   arith（L0 精确与任意精度算术） / internal（内部表示与共享助手声明）
 *  职责:   三个精确值类型的内部表示（Rep）、不变量常量、长度上限常量、
 *          内置回退尾数原语的声明，以及跨 TU 共享的唯一一份助手实现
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
 *      **R5 内置回退的能力边界是常量而非运行期状态**：04 篇 §4.3 把"仅 64 位
 *      范围"写成**能力边界**（不是待补的 bug）。把它固化成常量，能力查询
 *      （`XmBigInt_MaxBits`）便只是查表 ⇒ 降级**可预知**（04 篇 §4.3 纪律 5）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、arith/bigint（仅类型别名与句柄声明）
 *  导出:   XmBigIntOpaque、XmRationalOpaque、XmFixedOpaque 三个内部布局；
 *          xm::arith 命名空间内的 Rep 结构、不变量常量、尾数原语与共享助手
 *  不变量: XmBigIntRep 满足 sign==0 ⇒ nlimbs==0、nlimbs>0 ⇒ 最高字非零；
 *          XmRationalRep 恒满足 分母 > 0 且 gcd(|分子|,分母)==1；
 *          XmFixedRep 恒满足 units >= 0、sign==0 ⇒ units==0
 *  线程:   immutable（无全局可变状态；Rep 本身由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O201：L0-Arith 内部表示与尾数原语）
 *============================================================================*/
#ifndef XMATH_ARITH_INTERNAL_TYPES_H
#define XMATH_ARITH_INTERNAL_TYPES_H

#include <stdint.h>

#include "XMath/Arith/BigInt.h"
#include "XMath/Core/Status.h"

namespace xm {
namespace arith {

/// 尾数长度硬上限（字）：2²⁰ 字 = 8 MiB（04 篇 §4.3 的长度上限）
constexpr int32_t kXmIBigIntMaxLimbs = 1 << 20;

/// 内置回退可表示的最大幅值位数：64（04 篇 §1「内置回退只是 64 位占位实现」）
constexpr int32_t kXmIBigIntMaxBits = 64;

/// 内置回退的尾数字数上限：1 字（幅值 64 位 ⇒ 单字即可承载）
constexpr int32_t kXmIBigIntBuiltinLimbs = 1;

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

/// 幅值是否落在内置回退的能力边界内（单字 ⇒ 64 位）
bool XmI_BigIntFitsBuiltin(const XmBigIntRep* rep);

/* ── 跨 TU 共享的助手（唯一一份实现；见盒式头 R2）────────────────────────── */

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

#endif /* XMATH_ARITH_INTERNAL_TYPES_H */
