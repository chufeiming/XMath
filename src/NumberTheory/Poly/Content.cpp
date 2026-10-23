/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Content.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / poly（内容与本原化）
 *  职责:   多项式的内容（content）、本原部分（primitive part）与符号归一
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 内容的定义必须是「可分解」的，不能是「约掉 gcd」**：`Q[x]` 上的内容
 *      `c` 定义为 `a = c · primitive(a)`，其中 `primitive(a)` 是**整系数**、系数
 *      gcd 为 1、首项为正的多项式 ⇒ `c` 唯一。若把内容定义成「各系数分子 gcd 与
 *      各系数分母 lcm 之比」而不保证约分后的本原部分确实整系数，定义就会在
 *      `Q[x]` 上失效 ⇒ 本实现**先清分母再取内容**，保证内容与本原部分严格互逆。
 *
 *      **R2 本原部分必须首项为正**：整系数多项式的本原部分只差一个 ±1 的单位元
 *      ⇒ 不钉死符号就有两份"本原部分" ⇒ 公共契约规定首项系数为正（与
 *      `XmNumberTheory_PolyGcd` 的首一归一、05 篇 §6 锚点 14 的「primitive part
 *      的符号取正」一致）。
 *
 *      **R3 符号归一只改整体符号**：归一是**乘以 ±1** ⇒ 调用方可以独立复算
 *      「两者的系数只差一个整体符号」⇒ 该操作可被断言钉死，而不必依赖「实现恰好
 *      这么做了」。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/poly、numtheory/poly（公共头）、arith/bigint、
 *          core/status
 *  导出:   XmNumberTheory_PolyContent、XmNumberTheory_PolyPrimitivePart、
 *          XmNumberTheory_PolyNormalizeSign
 *  不变量: 内容与本原部分严格互逆（`a = content · primitive`）；本原部分整系数、
 *          系数 gcd = 1、首项为正；失败路径不改写任何出参
 *  线程:   confined（输出句柄由调用方独占；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式与有限域）
 *============================================================================*/
#include "NumberTheory/Internal/Poly.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Poly.h"

#include <cstdint>

namespace {

using xm::numtheory::XmI_BigIsOne;
using xm::numtheory::XmI_GcdBig;
using xm::numtheory::XmI_PolyAlloc;
using xm::numtheory::XmI_PolyContentInt;
using xm::numtheory::XmI_PolyCopy;
using xm::numtheory::XmI_PolyDegree;
using xm::numtheory::XmI_PolyFree;
using xm::numtheory::XmI_PolyHandleFree;
using xm::numtheory::XmI_PolyHandleNew;
using xm::numtheory::XmI_PolyPrimitiveInt;
using xm::numtheory::XmI_PolyToInteger;
using xm::numtheory::XmI_RatNorm;

/// 把内部表示搬进新建的公共句柄（失败时释放内部表示）
XmStatus Publish(XmPolyOpaque* impl, XmPoly* out)
{
    XmPoly handle = nullptr;
    const XmStatus st = XmI_PolyHandleNew(impl, &handle);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(impl);
        return st;
    }
    *out = handle;
    return XM_OK;
}

} /* namespace */

XmStatus XmNumberTheory_PolyContent(const XmPoly a, XmBigInt* num, XmBigInt* den)
{
    if ((a == nullptr) || (num == nullptr) || (den == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (a->count == 0) {
        /* 零多项式的内容按约定为 0 */
        XmBigInt zero = nullptr;
        XmBigInt one = nullptr;
        XmStatus st = XmBigInt_FromI64(0, &zero);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        st = XmBigInt_FromI64(1, &one);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(zero);
            return st;
        }
        *num = zero;
        *den = one;
        return XM_OK;
    }
    /* 清分母 ⇒ 整数系数 ⇒ 取内容（系数 gcd）；内容 = 该内容 ÷ 清分母倍数 */
    XmPolyOpaque cleared;
    XmBigInt mult = nullptr;
    XmStatus st = XmI_PolyToInteger(a, &cleared, &mult);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmBigInt content = nullptr;
    st = XmI_PolyContentInt(&cleared, &content);
    XmI_PolyFree(&cleared);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(mult);
        return st;
    }
    /* content / mult ⇒ 约分后的有理数 */
    XmBigInt rn = nullptr;
    XmBigInt rd = nullptr;
    st = XmI_RatNorm(content, mult, &rn, &rd);
    (void)XmBigInt_Release(content);
    (void)XmBigInt_Release(mult);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    /* 内容取**带符号**的：符号与首项系数一致 ⇒ 恒有 `a = content · primitive(a)`
       （本原部分的首项系数恒为正 ⇒ 符号只能由内容承担）。*/
    const int32_t deg = XmI_PolyDegree(a);
    int32_t leadSign = 0;
    st = XmBigInt_Sign(a->nums[deg], &leadSign);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(rn);
        (void)XmBigInt_Release(rd);
        return st;
    }
    if (leadSign < 0) {
        XmBigInt neg = nullptr;
        st = XmBigInt_Neg(rn, &neg);
        (void)XmBigInt_Release(rn);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(rd);
            return st;
        }
        rn = neg;
    }
    *num = rn;
    *den = rd;
    return XM_OK;
}

XmStatus XmNumberTheory_PolyPrimitivePart(const XmPoly a, XmPoly* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmPolyOpaque cleared;
    XmBigInt mult = nullptr;
    XmStatus st = XmI_PolyToInteger(a, &cleared, &mult);
    (void)XmBigInt_Release(mult);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmPolyOpaque prim;
    st = XmI_PolyPrimitiveInt(&cleared, &prim);
    XmI_PolyFree(&cleared);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return Publish(&prim, out);
}

XmStatus XmNumberTheory_PolyNormalizeSign(const XmPoly a, XmPoly* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (a->count == 0) {
        XmPolyOpaque impl;
        impl.nums = nullptr;
        impl.dens = nullptr;
        impl.count = 0;
        impl.reserved = 0;
        return Publish(&impl, out);
    }
    const int32_t deg = XmI_PolyDegree(a);
    int32_t sign = 0;
    XmStatus st = XmBigInt_Sign(a->nums[deg], &sign);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (sign >= 0) {
        /* 首项已非负 ⇒ 原样复制 */
        XmPolyOpaque impl;
        st = XmI_PolyCopy(a, &impl);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        return Publish(&impl, out);
    }
    XmPolyOpaque impl;
    impl.nums = nullptr;
    impl.dens = nullptr;
    impl.count = 0;
    impl.reserved = 0;
    st = XmI_PolyAlloc(&impl, a->count);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < a->count; ++i) {
        if (a->nums[i] == nullptr) {
            continue; /* 空槽位 = 零系数 ⇒ 取负仍是零（保持空槽位） */
        }
        XmBigInt n = nullptr;
        XmBigInt d = nullptr;
        st = XmBigInt_Neg(a->nums[i], &n);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&impl);
            return st;
        }
        st = XmBigInt_Copy(a->dens[i], &d);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(n);
            XmI_PolyFree(&impl);
            return st;
        }
        impl.nums[i] = n;
        impl.dens[i] = d;
    }
    return Publish(&impl, out);
}
