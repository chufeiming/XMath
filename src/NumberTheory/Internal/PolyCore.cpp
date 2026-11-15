/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   PolyCore.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / internal（多项式共享算术原语）
 *  职责:   有理系数与多项式的共享算术原语（加减乘除、约分、清分母、本原部分、PRS gcd）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 整系数走快路径，有理系数走约分路径**：两条输入的分母都等于 1 时，
 *      加减乘**不产生分母** ⇒ 免掉每次约分的 gcd（05 篇 §4.2 纪律 7 担心的
 *      「中间系数膨胀」在默认路径上不会发生）。分母非 1 时才做「通分 + 约分」。
 *
 *      **R2 gcd 走「带内容约除的 Euclid」，每一步把余式拉回整系数**：这是
 *      05 篇 §4.2 纪律 7 要求的「内容 + 首项分解 ⇒ `Z[x]` 的整系数算法」的
 *      落地形态——整系数 Euclid 的余式带分母，若不拉回整系数，几步之后系数就会
 *      按次数线性膨胀；每步取内容把余式化成本原整系数 ⇒ 膨胀被掐断。
 *
 *      **R3 失败不留半成品**：每个原语都先把结果建在局部变量里，全部成功后才
 *      写进出参 ⇒ 失败时出参保持「空多项式」⇒ 调用方统一释放永远安全
 *      （22 篇 §3.1 的同款纪律）。
 *
 *      **R4 内存一律走 Core 的分配原语**：本仓以 `-fno-exceptions` 构建 ⇒
 *      标准库容器分配失败会终止进程（不是 `XM_OOM`）⇒ 系数数组走 `XmMem_Alloc`
 *      并**显式判 NULL**（28 篇 D-45 ③）。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/poly、numtheory/internal/alloc、arith/bigint、
 *          core/mem、core/status
 *  导出:   xm::numtheory 命名空间内的 XmI_GcdBig / XmI_Rat* / XmI_Poly*
 *  不变量: 系数恒满足 den > 0 且 gcd(|num|, den) = 1；多项式末项系数非零；
 *          失败路径不改写出参
 *  线程:   confined（多项式由调用方独占；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式与有限域）
 *============================================================================*/
#include "NumberTheory/Internal/Alloc.hpp"
#include "NumberTheory/Internal/Poly.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"

#include <cstddef>
#include <cstring>

namespace xm {
namespace numtheory {
namespace {

/// 造一个值为 1 的整数句柄
XmStatus MakeOne(XmBigInt* out)
{
    return XmBigInt_FromI64(1, out);
}

/// 造一个值为 0 的整数句柄
XmStatus MakeZero(XmBigInt* out)
{
    return XmBigInt_FromI64(0, out);
}

/// 取系数（越界或空 ⇒ 分子与分母均为 NULL，表示「零系数」）
void CoeffRefs(const XmPolyOpaque* p, int32_t index, XmBigInt* num, XmBigInt* den)
{
    *num = nullptr;
    *den = nullptr;
    if ((p == nullptr) || (index < 0) || (index >= p->count)) {
        return;
    }
    *num = p->nums[index];
    *den = p->dens[index];
}

/// 复制一组系数（新建句柄）
/// @note **空槽位 = 零系数**：系数数组里可能出现「空句柄」槽位（`Add` / `Sub` 的
///       两边皆缺、`Mul` 的卷积无贡献、`DivMod` 的商跳位），它表示**该次数的系数
///       为零**。`XmBigInt_Copy` 对空句柄返回 `XM_BAD_PARAM` ⇒ 若不在此处兜底，
///       **含空槽位的多项式无法被复制**（`XmI_PolyCopy` / `XmI_PolyCoeff` 皆会失败）
///       ⇒ 统一归一为 `0/1`。
XmStatus CopyCoeff(const XmBigInt num, const XmBigInt den, XmBigInt* outNum, XmBigInt* outDen)
{
    if ((outNum == nullptr) || (outDen == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (num == nullptr) {
        XmBigInt z = nullptr;
        XmBigInt o = nullptr;
        XmStatus st = MakeZero(&z);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        st = MakeOne(&o);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(z);
            return st;
        }
        *outNum = z;
        *outDen = o;
        return XM_OK;
    }
    XmBigInt n = nullptr;
    XmBigInt d = nullptr;
    XmStatus st = XmBigInt_Copy(num, &n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmBigInt_Copy(den, &d);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(n);
        return st;
    }
    *outNum = n;
    *outDen = d;
    return XM_OK;
}

/// 两数之积（整数快路径：任一为 1 时直接复制）
XmStatus MulInt(const XmBigInt a, const XmBigInt b, XmBigInt* out)
{
    if (XmI_BigIsOne(a)) {
        return XmBigInt_Copy(b, out);
    }
    if (XmI_BigIsOne(b)) {
        return XmBigInt_Copy(a, out);
    }
    return XmBigInt_Mul(a, b, out);
}

/// 整数除法（**整除**才合法；不整除 ⇒ XM_DOMAIN）
XmStatus DivExact(const XmBigInt a, const XmBigInt b, XmBigInt* out)
{
    XmBigInt q = nullptr;
    XmBigInt r = nullptr;
    XmStatus st = XmBigInt_Div(a, b, &q);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmBigInt_Mod(a, b, &r);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(q);
        return st;
    }
    int32_t rz = 0;
    st = XmBigInt_IsZero(r, &rz);
    (void)XmBigInt_Release(r);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(q);
        return st;
    }
    if (rz == 0) {
        (void)XmBigInt_Release(q);
        return XM_DOMAIN; /* 不整除 ⇒ 调用方的前提被破坏 */
    }
    *out = q;
    return XM_OK;
}

} /* namespace */

/* ── 整数助手 ──────────────────────────────────────────────────────────────── */

bool XmI_BigIsZero(const XmBigInt v)
{
    if (v == nullptr) {
        return true;
    }
    int32_t z = 0;
    if (XmBigInt_IsZero(v, &z) != XM_OK) {
        return true;
    }
    /* ⚠ `XmBigInt_IsZero` 写的是 **is_zero 标志**（1 ⇒ 是零），不是符号 */
    return (z != 0);
}

bool XmI_BigIsOne(const XmBigInt v)
{
    if (v == nullptr) {
        return false;
    }
    int64_t value = 0;
    if (XmBigInt_ToI64(v, &value) != XM_OK) {
        return false; /* 幅值超出 int64 ⇒ 显然不是 1 */
    }
    return (value == 1);
}

XmStatus XmI_GcdBig(const XmBigInt a, const XmBigInt b, XmBigInt* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmBigInt x = nullptr;
    XmBigInt y = nullptr;
    XmStatus st = XmBigInt_Abs(a, &x);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmBigInt_Abs(b, &y);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(x);
        return st;
    }
    /* Euclid 口径：反复取余（与层内 Stein 二进制 gcd 属不同算法族 ⇒ 可互校）*/
    while (!XmI_BigIsZero(y)) {
        XmBigInt r = nullptr;
        st = XmBigInt_Mod(x, y, &r);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(x);
            (void)XmBigInt_Release(y);
            return st;
        }
        (void)XmBigInt_Release(x);
        x = y;
        y = r;
    }
    (void)XmBigInt_Release(y);
    *out = x;
    return XM_OK;
}

/* ── 有理系数 ──────────────────────────────────────────────────────────────── */

XmStatus XmI_RatNorm(const XmBigInt num, const XmBigInt den, XmBigInt* outNum, XmBigInt* outDen)
{
    if ((num == nullptr) || (den == nullptr) || (outNum == nullptr) || (outDen == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (XmI_BigIsZero(den)) {
        return XM_DOMAIN;
    }
    XmBigInt n = nullptr;
    XmBigInt d = nullptr;
    XmStatus st = XmBigInt_Copy(num, &n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmBigInt_Copy(den, &d);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(n);
        return st;
    }
    int32_t sign = 0;
    st = XmBigInt_Sign(d, &sign);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(n);
        (void)XmBigInt_Release(d);
        return st;
    }
    if (sign < 0) {
        /* 分母取正 ⇒ 负号只允许出现在分子上 */
        XmBigInt t = nullptr;
        st = XmBigInt_Neg(n, &t);
        (void)XmBigInt_Release(n);
        n = t;
        t = nullptr;
        st = XmBigInt_Neg(d, &t);
        (void)XmBigInt_Release(d);
        d = t;
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(n);
            (void)XmBigInt_Release(d);
            return st;
        }
    }
    if (XmI_BigIsOne(d)) {
        /* 整数快路径：分母已是 1 ⇒ 无需约分 */
        *outNum = n;
        *outDen = d;
        return XM_OK;
    }
    XmBigInt g = nullptr;
    st = XmI_GcdBig(n, d, &g);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(n);
        (void)XmBigInt_Release(d);
        return st;
    }
    if (!XmI_BigIsZero(g)) {
        XmBigInt nq = nullptr;
        XmBigInt dq = nullptr;
        st = DivExact(n, g, &nq);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(n);
            (void)XmBigInt_Release(d);
            (void)XmBigInt_Release(g);
            return st;
        }
        st = DivExact(d, g, &dq);
        (void)XmBigInt_Release(g);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(n);
            (void)XmBigInt_Release(d);
            (void)XmBigInt_Release(nq);
            return st;
        }
        (void)XmBigInt_Release(n);
        (void)XmBigInt_Release(d);
        n = nq;
        d = dq;
    }
    *outNum = n;
    *outDen = d;
    return XM_OK;
}

XmStatus XmI_RatAdd(const XmBigInt an, const XmBigInt ad, const XmBigInt bn, const XmBigInt bd,
                     XmBigInt* outNum, XmBigInt* outDen)
{
    if ((an == nullptr) || (ad == nullptr) || (bn == nullptr) || (bd == nullptr) ||
        (outNum == nullptr) || (outDen == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (XmI_BigIsOne(ad) && XmI_BigIsOne(bd)) {
        XmBigInt s = nullptr;
        const XmStatus st = XmBigInt_Add(an, bn, &s);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmBigInt one = nullptr;
        const XmStatus st2 = MakeOne(&one);
        if (!XM_SUCCEEDED(st2)) {
            (void)XmBigInt_Release(s);
            return st2;
        }
        *outNum = s;
        *outDen = one;
        return XM_OK;
    }
    XmBigInt left = nullptr;
    XmBigInt right = nullptr;
    XmBigInt den = nullptr;
    XmStatus st = MulInt(an, bd, &left);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = MulInt(bn, ad, &right);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(left);
        return st;
    }
    XmBigInt sum = nullptr;
    st = XmBigInt_Add(left, right, &sum);
    (void)XmBigInt_Release(left);
    (void)XmBigInt_Release(right);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = MulInt(ad, bd, &den);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(sum);
        return st;
    }
    st = XmI_RatNorm(sum, den, outNum, outDen);
    (void)XmBigInt_Release(sum);
    (void)XmBigInt_Release(den);
    return st;
}

XmStatus XmI_RatSub(const XmBigInt an, const XmBigInt ad, const XmBigInt bn, const XmBigInt bd,
                     XmBigInt* outNum, XmBigInt* outDen)
{
    if ((an == nullptr) || (ad == nullptr) || (bn == nullptr) || (bd == nullptr) ||
        (outNum == nullptr) || (outDen == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (XmI_BigIsOne(ad) && XmI_BigIsOne(bd)) {
        XmBigInt s = nullptr;
        const XmStatus st = XmBigInt_Sub(an, bn, &s);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmBigInt one = nullptr;
        const XmStatus st2 = MakeOne(&one);
        if (!XM_SUCCEEDED(st2)) {
            (void)XmBigInt_Release(s);
            return st2;
        }
        *outNum = s;
        *outDen = one;
        return XM_OK;
    }
    XmBigInt left = nullptr;
    XmBigInt right = nullptr;
    XmBigInt den = nullptr;
    XmStatus st = MulInt(an, bd, &left);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = MulInt(bn, ad, &right);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(left);
        return st;
    }
    XmBigInt diff = nullptr;
    st = XmBigInt_Sub(left, right, &diff);
    (void)XmBigInt_Release(left);
    (void)XmBigInt_Release(right);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = MulInt(ad, bd, &den);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(diff);
        return st;
    }
    st = XmI_RatNorm(diff, den, outNum, outDen);
    (void)XmBigInt_Release(diff);
    (void)XmBigInt_Release(den);
    return st;
}

XmStatus XmI_RatMul(const XmBigInt an, const XmBigInt ad, const XmBigInt bn, const XmBigInt bd,
                     XmBigInt* outNum, XmBigInt* outDen)
{
    if ((an == nullptr) || (ad == nullptr) || (bn == nullptr) || (bd == nullptr) ||
        (outNum == nullptr) || (outDen == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (XmI_BigIsOne(ad) && XmI_BigIsOne(bd)) {
        XmBigInt s = nullptr;
        const XmStatus st = XmBigInt_Mul(an, bn, &s);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmBigInt one = nullptr;
        const XmStatus st2 = MakeOne(&one);
        if (!XM_SUCCEEDED(st2)) {
            (void)XmBigInt_Release(s);
            return st2;
        }
        *outNum = s;
        *outDen = one;
        return XM_OK;
    }
    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    XmStatus st = XmBigInt_Mul(an, bn, &num);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = MulInt(ad, bd, &den);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(num);
        return st;
    }
    st = XmI_RatNorm(num, den, outNum, outDen);
    (void)XmBigInt_Release(num);
    (void)XmBigInt_Release(den);
    return st;
}

XmStatus XmI_RatDiv(const XmBigInt an, const XmBigInt ad, const XmBigInt bn, const XmBigInt bd,
                     XmBigInt* outNum, XmBigInt* outDen)
{
    if ((an == nullptr) || (ad == nullptr) || (bn == nullptr) || (bd == nullptr) ||
        (outNum == nullptr) || (outDen == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (XmI_BigIsZero(bn)) {
        return XM_DOMAIN;
    }
    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    XmStatus st = MulInt(an, bd, &num);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = MulInt(ad, bn, &den);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(num);
        return st;
    }
    st = XmI_RatNorm(num, den, outNum, outDen);
    (void)XmBigInt_Release(num);
    (void)XmBigInt_Release(den);
    return st;
}

XmStatus XmI_RatPow(const XmBigInt an, const XmBigInt ad, uint32_t exp, XmBigInt* outNum,
                     XmBigInt* outDen)
{
    if ((an == nullptr) || (ad == nullptr) || (outNum == nullptr) || (outDen == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmBigInt accNum = nullptr;
    XmBigInt accDen = nullptr;
    XmStatus st = MakeOne(&accNum);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = MakeOne(&accDen);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(accNum);
        return st;
    }
    XmBigInt baseNum = nullptr;
    XmBigInt baseDen = nullptr;
    st = XmBigInt_Copy(an, &baseNum);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(accNum);
        (void)XmBigInt_Release(accDen);
        return st;
    }
    st = XmBigInt_Copy(ad, &baseDen);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(accNum);
        (void)XmBigInt_Release(accDen);
        (void)XmBigInt_Release(baseNum);
        return st;
    }
    uint32_t e = exp;
    while (e > 0u) {
        if ((e & 1u) != 0u) {
            XmBigInt n = nullptr;
            XmBigInt d = nullptr;
            st = XmI_RatMul(accNum, accDen, baseNum, baseDen, &n, &d);
            (void)XmBigInt_Release(accNum);
            (void)XmBigInt_Release(accDen);
            accNum = n;
            accDen = d;
            if (!XM_SUCCEEDED(st)) {
                (void)XmBigInt_Release(baseNum);
                (void)XmBigInt_Release(baseDen);
                return st;
            }
        }
        e >>= 1u;
        if (e == 0u) {
            break;
        }
        XmBigInt n = nullptr;
        XmBigInt d = nullptr;
        st = XmI_RatMul(baseNum, baseDen, baseNum, baseDen, &n, &d);
        (void)XmBigInt_Release(baseNum);
        (void)XmBigInt_Release(baseDen);
        baseNum = n;
        baseDen = d;
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(accNum);
            (void)XmBigInt_Release(accDen);
            return st;
        }
    }
    (void)XmBigInt_Release(baseNum);
    (void)XmBigInt_Release(baseDen);
    *outNum = accNum;
    *outDen = accDen;
    return XM_OK;
}

int32_t XmI_RatCmp(const XmBigInt an, const XmBigInt ad, const XmBigInt bn, const XmBigInt bd)
{
    if ((an == nullptr) || (ad == nullptr) || (bn == nullptr) || (bd == nullptr)) {
        return 0;
    }
    XmBigInt left = nullptr;
    XmBigInt right = nullptr;
    if (!XM_SUCCEEDED(MulInt(an, bd, &left))) {
        return 0;
    }
    if (!XM_SUCCEEDED(MulInt(bn, ad, &right))) {
        (void)XmBigInt_Release(left);
        return 0;
    }
    int32_t sign = 0;
    const XmStatus st = XmBigInt_Cmp(left, right, &sign);
    (void)XmBigInt_Release(left);
    (void)XmBigInt_Release(right);
    if (!XM_SUCCEEDED(st)) {
        return 0;
    }
    return sign;
}

/* ── 多项式 ────────────────────────────────────────────────────────────────── */

void XmI_PolyFree(XmPolyOpaque* p)
{
    if (p == nullptr) {
        return;
    }
    if (p->nums != nullptr) {
        for (int32_t i = 0; i < p->count; ++i) {
            (void)XmBigInt_Release(p->nums[i]);
        }
        XmMem_Free(p->nums);
    }
    if (p->dens != nullptr) {
        for (int32_t i = 0; i < p->count; ++i) {
            (void)XmBigInt_Release(p->dens[i]);
        }
        XmMem_Free(p->dens);
    }
    p->nums = nullptr;
    p->dens = nullptr;
    p->count = 0;
    p->reserved = 0;
}

XmStatus XmI_PolyAlloc(XmPolyOpaque* p, int32_t count)
{
    if ((p == nullptr) || (count < 0)) {
        return XM_BAD_PARAM;
    }
    p->nums = nullptr;
    p->dens = nullptr;
    p->count = 0;
    p->reserved = 0;
    if (count == 0) {
        return XM_OK;
    }
    int64_t bytes = 0;
    XmStatus st = XmI_CheckedBytes(static_cast<int64_t>(count),
                                   static_cast<int64_t>(sizeof(XmBigInt)), &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    void* raw = nullptr;
    st = XmMem_Alloc(static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    p->nums = static_cast<XmBigInt*>(raw);
    std::memset(p->nums, 0, static_cast<size_t>(bytes));
    st = XmMem_Alloc(static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st)) {
        XmMem_Free(p->nums);
        p->nums = nullptr;
        return st;
    }
    p->dens = static_cast<XmBigInt*>(raw);
    std::memset(p->dens, 0, static_cast<size_t>(bytes));
    p->count = count;
    p->reserved = 0;
    return XM_OK;
}

XmStatus XmI_PolyCopy(const XmPolyOpaque* src, XmPolyOpaque* dst)
{
    if ((src == nullptr) || (dst == nullptr)) {
        return XM_BAD_PARAM;
    }
    dst->nums = nullptr;
    dst->dens = nullptr;
    dst->count = 0;
    dst->reserved = 0;
    if (src->count == 0) {
        return XM_OK;
    }
    XmStatus st = XmI_PolyAlloc(dst, src->count);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < src->count; ++i) {
        XmBigInt n = nullptr;
        XmBigInt d = nullptr;
        st = CopyCoeff(src->nums[i], src->dens[i], &n, &d);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(dst);
            return st;
        }
        dst->nums[i] = n;
        dst->dens[i] = d;
    }
    return XM_OK;
}

int32_t XmI_PolyDegree(const XmPolyOpaque* p)
{
    if ((p == nullptr) || (p->count == 0)) {
        return -1;
    }
    return p->count - 1;
}

bool XmI_PolyIsZero(const XmPolyOpaque* p)
{
    return (p == nullptr) || (p->count == 0);
}

XmStatus XmI_PolyCoeff(const XmPolyOpaque* p, int32_t index, XmBigInt* outNum, XmBigInt* outDen)
{
    if ((p == nullptr) || (outNum == nullptr) || (outDen == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((index < 0) || (index >= p->count)) {
        return XM_BAD_PARAM;
    }
    return CopyCoeff(p->nums[index], p->dens[index], outNum, outDen);
}

XmStatus XmI_PolySetCoeff(XmPolyOpaque* p, int32_t index, const XmBigInt num, const XmBigInt den)
{
    if ((p == nullptr) || (index < 0) || (index >= p->count)) {
        return XM_BAD_PARAM;
    }
    (void)XmBigInt_Release(p->nums[index]);
    (void)XmBigInt_Release(p->dens[index]);
    p->nums[index] = num;
    p->dens[index] = den;
    return XM_OK;
}

void XmI_PolyTrim(XmPolyOpaque* p)
{
    if (p == nullptr) {
        return;
    }
    while (p->count > 0) {
        const int32_t last = p->count - 1;
        if (!XmI_BigIsZero(p->nums[last])) {
            return;
        }
        (void)XmBigInt_Release(p->nums[last]);
        (void)XmBigInt_Release(p->dens[last]);
        p->nums[last] = nullptr;
        p->dens[last] = nullptr;
        p->count = last;
    }
}

XmStatus XmI_PolyAdd(const XmPolyOpaque* a, const XmPolyOpaque* b, XmPolyOpaque* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    out->nums = nullptr;
    out->dens = nullptr;
    out->count = 0;
    out->reserved = 0;
    const int32_t da = XmI_PolyDegree(a);
    const int32_t db = XmI_PolyDegree(b);
    const int32_t n = ((da > db) ? da : db) + 1;
    XmStatus st = XmI_PolyAlloc(out, n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < n; ++i) {
        XmBigInt an = nullptr;
        XmBigInt ad = nullptr;
        XmBigInt bn = nullptr;
        XmBigInt bd = nullptr;
        CoeffRefs(a, i, &an, &ad);
        CoeffRefs(b, i, &bn, &bd);
        if ((an == nullptr) && (bn == nullptr)) {
            continue;
        }
        XmBigInt rn = nullptr;
        XmBigInt rd = nullptr;
        if (an == nullptr) {
            st = CopyCoeff(bn, bd, &rn, &rd);
        } else if (bn == nullptr) {
            st = CopyCoeff(an, ad, &rn, &rd);
        } else {
            st = XmI_RatAdd(an, ad, bn, bd, &rn, &rd);
        }
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(out);
            return st;
        }
        out->nums[i] = rn;
        out->dens[i] = rd;
    }
    XmI_PolyTrim(out);
    return XM_OK;
}

XmStatus XmI_PolySub(const XmPolyOpaque* a, const XmPolyOpaque* b, XmPolyOpaque* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    out->nums = nullptr;
    out->dens = nullptr;
    out->count = 0;
    out->reserved = 0;
    const int32_t da = XmI_PolyDegree(a);
    const int32_t db = XmI_PolyDegree(b);
    const int32_t n = ((da > db) ? da : db) + 1;
    XmStatus st = XmI_PolyAlloc(out, n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < n; ++i) {
        XmBigInt an = nullptr;
        XmBigInt ad = nullptr;
        XmBigInt bn = nullptr;
        XmBigInt bd = nullptr;
        CoeffRefs(a, i, &an, &ad);
        CoeffRefs(b, i, &bn, &bd);
        if ((an == nullptr) && (bn == nullptr)) {
            continue;
        }
        XmBigInt rn = nullptr;
        XmBigInt rd = nullptr;
        if (an == nullptr) {
            XmBigInt neg = nullptr;
            st = XmBigInt_Neg(bn, &neg);
            if (!XM_SUCCEEDED(st)) {
                XmI_PolyFree(out);
                return st;
            }
            rn = neg;
            st = XmBigInt_Copy(bd, &rd);
            if (!XM_SUCCEEDED(st)) {
                (void)XmBigInt_Release(rn);
                XmI_PolyFree(out);
                return st;
            }
        } else if (bn == nullptr) {
            st = CopyCoeff(an, ad, &rn, &rd);
        } else {
            st = XmI_RatSub(an, ad, bn, bd, &rn, &rd);
        }
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(out);
            return st;
        }
        out->nums[i] = rn;
        out->dens[i] = rd;
    }
    XmI_PolyTrim(out);
    return XM_OK;
}

XmStatus XmI_PolyMul(const XmPolyOpaque* a, const XmPolyOpaque* b, XmPolyOpaque* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    out->nums = nullptr;
    out->dens = nullptr;
    out->count = 0;
    out->reserved = 0;
    const int32_t da = XmI_PolyDegree(a);
    const int32_t db = XmI_PolyDegree(b);
    if ((da < 0) || (db < 0)) {
        return XM_OK; /* 零多项式 ⇒ 积为零 */
    }
    const int32_t n = da + db + 1;
    XmStatus st = XmI_PolyAlloc(out, n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i <= da; ++i) {
        XmBigInt an = nullptr;
        XmBigInt ad = nullptr;
        CoeffRefs(a, i, &an, &ad);
        if (an == nullptr) {
            continue;
        }
        for (int32_t j = 0; j <= db; ++j) {
            XmBigInt bn = nullptr;
            XmBigInt bd = nullptr;
            CoeffRefs(b, j, &bn, &bd);
            if (bn == nullptr) {
                continue;
            }
            XmBigInt pn = nullptr;
            XmBigInt pd = nullptr;
            st = XmI_RatMul(an, ad, bn, bd, &pn, &pd);
            if (!XM_SUCCEEDED(st)) {
                XmI_PolyFree(out);
                return st;
            }
            XmBigInt sn = nullptr;
            XmBigInt sd = nullptr;
            const bool empty = (out->nums[i + j] == nullptr);
            if (empty) {
                sn = pn;
                sd = pd;
            } else {
                st = XmI_RatAdd(out->nums[i + j], out->dens[i + j], pn, pd, &sn, &sd);
                (void)XmBigInt_Release(pn);
                (void)XmBigInt_Release(pd);
                if (!XM_SUCCEEDED(st)) {
                    XmI_PolyFree(out);
                    return st;
                }
                /* 旧槽位句柄必须释放后再覆盖（否则每次累加泄漏一对 `XmBigInt`）*/
                (void)XmBigInt_Release(out->nums[i + j]);
                (void)XmBigInt_Release(out->dens[i + j]);
            }
            out->nums[i + j] = sn;
            out->dens[i + j] = sd;
        }
    }
    XmI_PolyTrim(out);
    return XM_OK;
}

XmStatus XmI_PolyNeg(const XmPolyOpaque* a, XmPolyOpaque* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    out->nums = nullptr;
    out->dens = nullptr;
    out->count = 0;
    out->reserved = 0;
    if (a->count == 0) {
        return XM_OK;
    }
    XmStatus st = XmI_PolyAlloc(out, a->count);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < a->count; ++i) {
        if (a->nums[i] == nullptr) {
            continue; /* 空槽位 = 零系数 ⇒ 取相反数仍是零 */
        }
        XmBigInt n = nullptr;
        XmBigInt d = nullptr;
        st = XmBigInt_Neg(a->nums[i], &n);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(out);
            return st;
        }
        st = XmBigInt_Copy(a->dens[i], &d);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(n);
            XmI_PolyFree(out);
            return st;
        }
        out->nums[i] = n;
        out->dens[i] = d;
    }
    return XM_OK;
}

XmStatus XmI_PolyScale(const XmPolyOpaque* a, const XmBigInt cn, const XmBigInt cd, XmPolyOpaque* out)
{
    if ((a == nullptr) || (cn == nullptr) || (cd == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (XmI_BigIsZero(cn) || XmI_BigIsZero(cd)) {
        /* 标量必须非零：公共头 `XmNumberTheory_PolyScale` 已冻结该契约
           （分子或分母为零 ⇒ XM_DOMAIN），此处是它的落点。*/
        return XM_DOMAIN;
    }
    out->nums = nullptr;
    out->dens = nullptr;
    out->count = 0;
    out->reserved = 0;
    if (a->count == 0) {
        return XM_OK;
    }
    XmStatus st = XmI_PolyAlloc(out, a->count);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < a->count; ++i) {
        if (a->nums[i] == nullptr) {
            continue; /* 空槽位 = 零系数 ⇒ 零 × 非零标量仍是零 */
        }
        XmBigInt n = nullptr;
        XmBigInt d = nullptr;
        st = XmI_RatMul(a->nums[i], a->dens[i], cn, cd, &n, &d);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(out);
            return st;
        }
        out->nums[i] = n;
        out->dens[i] = d;
    }
    XmI_PolyTrim(out);
    return XM_OK;
}

XmStatus XmI_PolyDivMod(const XmPolyOpaque* a, const XmPolyOpaque* b, XmPolyOpaque* quotient,
                         XmPolyOpaque* remainder)
{
    if ((a == nullptr) || (b == nullptr) || (quotient == nullptr) || (remainder == nullptr)) {
        return XM_BAD_PARAM;
    }
    quotient->nums = nullptr;
    quotient->dens = nullptr;
    quotient->count = 0;
    quotient->reserved = 0;
    remainder->nums = nullptr;
    remainder->dens = nullptr;
    remainder->count = 0;
    remainder->reserved = 0;
    const int32_t db = XmI_PolyDegree(b);
    if (db < 0) {
        return XM_DOMAIN; /* 除以零多项式 */
    }
    int32_t da = XmI_PolyDegree(a);
    if (da < db) {
        XmStatus st = XmI_PolyCopy(a, remainder);
        return st;
    }
    /* 工作副本：r = a；q = 0 */
    XmPolyOpaque r;
    XmPolyOpaque q;
    XmStatus st = XmI_PolyCopy(a, &r);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_PolyAlloc(&q, da - db + 1);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&r);
        return st;
    }
    /* 除数首项系数 */
    XmBigInt lcNum = nullptr;
    XmBigInt lcDen = nullptr;
    st = CopyCoeff(b->nums[db], b->dens[db], &lcNum, &lcDen);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&r);
        XmI_PolyFree(&q);
        return st;
    }
    while (true) {
        const int32_t dr = XmI_PolyDegree(&r);
        if (dr < db) {
            break;
        }
        const int32_t shift = dr - db;
        /* c = lc(r) / lc(b) */
        XmBigInt rcNum = nullptr;
        XmBigInt rcDen = nullptr;
        st = XmI_PolyCoeff(&r, dr, &rcNum, &rcDen);
        if (!XM_SUCCEEDED(st)) {
            break;
        }
        XmBigInt cn = nullptr;
        XmBigInt cd = nullptr;
        st = XmI_RatDiv(rcNum, rcDen, lcNum, lcDen, &cn, &cd);
        (void)XmBigInt_Release(rcNum);
        (void)XmBigInt_Release(rcDen);
        if (!XM_SUCCEEDED(st)) {
            break;
        }
        /* q[shift] = c（**不转移 `cn`/`cd` 的所有权**：本轮还要用它们做乘法，
           提前释放 ⇒ 后续 `XmI_RatMul` 读到已释放的句柄 ⇒ use-after-free。
           另注：每次迭代的 `shift` 严格递减（`r` 的首项被精确消去 ⇒ 次数必降）
           ⇒ 同一 `shift` 不会被访问两次 ⇒ 这里的「累加」分支实际是防御性的。）*/
        {
            XmBigInt qn = nullptr;
            XmBigInt qd = nullptr;
            if (q.nums[shift] == nullptr) {
                st = CopyCoeff(cn, cd, &qn, &qd);
            } else {
                st = XmI_RatAdd(q.nums[shift], q.dens[shift], cn, cd, &qn, &qd);
                /* 旧槽位句柄必须释放后再覆盖（否则每次累加泄漏一对 `XmBigInt`）*/
                (void)XmBigInt_Release(q.nums[shift]);
                (void)XmBigInt_Release(q.dens[shift]);
                q.nums[shift] = nullptr;
                q.dens[shift] = nullptr;
            }
            if (!XM_SUCCEEDED(st)) {
                /* ★ `cn` / `cd` 是本轮**借来**的（后面还要参与 `r -= c·x^shift·b`）
                   ⇒ 失败出口必须**就地归还**；否则下面那句统一释放被 `break` 跳过
                   ⇒ 每轮泄漏一对 `XmBigInt`（22 篇 §3.1：内部工作区的资源在**每一个**
                   出口都要回收；D-22 的上界纪律同理适用于资源）。 */
                (void)XmBigInt_Release(cn);
                (void)XmBigInt_Release(cd);
                break;
            }
            q.nums[shift] = qn;
            q.dens[shift] = qd;
        }
        /* r -= c · x^shift · b */
        for (int32_t i = 0; i <= db; ++i) {
            const int32_t idx = i + shift;
            XmBigInt bn = nullptr;
            XmBigInt bd = nullptr;
            CoeffRefs(b, i, &bn, &bd);
            if (bn == nullptr) {
                continue;
            }
            XmBigInt pn = nullptr;
            XmBigInt pd = nullptr;
            st = XmI_RatMul(cn, cd, bn, bd, &pn, &pd);
            if (!XM_SUCCEEDED(st)) {
                break;
            }
            XmBigInt rn = nullptr;
            XmBigInt rd = nullptr;
            if (r.nums[idx] == nullptr) {
                /* r 的该系数为 **0**（空槽位）⇒ 新系数 = 0 − c·b_i = **−c·b_i**
                   （**符号必须取反**：直接写 `+c·b_i` 是错的）。分母恒正 ⇒ 只取负
                   分子。*/
                XmBigInt negNum = nullptr;
                st = XmBigInt_Neg(pn, &negNum);
                (void)XmBigInt_Release(pn);
                if (!XM_SUCCEEDED(st)) {
                    (void)XmBigInt_Release(pd);
                    break;
                }
                st = XmBigInt_Copy(pd, &rd);
                (void)XmBigInt_Release(pd);
                if (!XM_SUCCEEDED(st)) {
                    (void)XmBigInt_Release(negNum);
                    break;
                }
                rn = negNum;
            } else {
                st = XmI_RatSub(r.nums[idx], r.dens[idx], pn, pd, &rn, &rd);
                (void)XmBigInt_Release(pn);
                (void)XmBigInt_Release(pd);
                if (!XM_SUCCEEDED(st)) {
                    break;
                }
                /* 旧槽位句柄必须释放后再覆盖（否则每次迭代泄漏一对 `XmBigInt`）*/
                (void)XmBigInt_Release(r.nums[idx]);
                (void)XmBigInt_Release(r.dens[idx]);
            }
            r.nums[idx] = rn;
            r.dens[idx] = rd;
        }
        (void)XmBigInt_Release(cn);
        (void)XmBigInt_Release(cd);
        if (!XM_SUCCEEDED(st)) {
            break;
        }
        XmI_PolyTrim(&r);
    }
    (void)XmBigInt_Release(lcNum);
    (void)XmBigInt_Release(lcDen);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&r);
        XmI_PolyFree(&q);
        return st;
    }
    XmI_PolyTrim(&q);
    *quotient = q;
    *remainder = r;
    return XM_OK;
}

XmStatus XmI_PolyDeriv(const XmPolyOpaque* a, XmPolyOpaque* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    out->nums = nullptr;
    out->dens = nullptr;
    out->count = 0;
    out->reserved = 0;
    const int32_t da = XmI_PolyDegree(a);
    if (da < 1) {
        return XM_OK; /* 常数或零 ⇒ 导数为零 */
    }
    XmStatus st = XmI_PolyAlloc(out, da);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmBigInt one = nullptr;
    st = MakeOne(&one);
    if (!XM_SUCCEEDED(st)) {
        /* ★ `out` 的系数数组已由 `XmI_PolyAlloc` 申请 ⇒ 失败路径必须自行释放。*/
        XmI_PolyFree(out);
        return st;
    }
    for (int32_t i = 1; i <= da; ++i) {
        if (a->nums[i] == nullptr) {
            continue; /* 空槽位 = 零系数 ⇒ 导数贡献为 0（该槽位保持「零」） */
        }
        XmBigInt k = nullptr;
        st = XmBigInt_FromI64(static_cast<int64_t>(i), &k);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(one);
            XmI_PolyFree(out);
            return st;
        }
        XmBigInt n = nullptr;
        XmBigInt d = nullptr;
        /* 标量是整数 i ⇒ 分母取 1（**不得**传 NULL：原语对空分母返回 BAD_PARAM）*/
        st = XmI_RatMul(a->nums[i], a->dens[i], k, one, &n, &d);
        (void)XmBigInt_Release(k);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(one);
            XmI_PolyFree(out);
            return st;
        }
        out->nums[i - 1] = n;
        out->dens[i - 1] = d;
    }
    (void)XmBigInt_Release(one);
    XmI_PolyTrim(out);
    return XM_OK;
}

XmStatus XmI_PolyEval(const XmPolyOpaque* a, const XmBigInt xn, const XmBigInt xd, XmBigInt* outNum,
                       XmBigInt* outDen)
{
    if ((a == nullptr) || (xn == nullptr) || (xd == nullptr) || (outNum == nullptr) ||
        (outDen == nullptr)) {
        return XM_BAD_PARAM;
    }
    const int32_t da = XmI_PolyDegree(a);
    if (da < 0) {
        return XM_BAD_PARAM; /* 零多项式无值 */
    }
    XmBigInt accNum = nullptr;
    XmBigInt accDen = nullptr;
    /* Horner 的累加器初值必须是 **0**（不是 1）：`acc = ((0·x + a_da)·x + …)·x + a_0`
       才等于 f(x)；初值取 1 会多算一层 x（05 篇 §4.2 的求值口径）。*/
    XmStatus st = MakeZero(&accNum);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = MakeOne(&accDen);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(accNum);
        return st;
    }
    for (int32_t i = da; i >= 0; --i) {
        XmBigInt mn = nullptr;
        XmBigInt md = nullptr;
        st = XmI_RatMul(accNum, accDen, xn, xd, &mn, &md);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(accNum);
            (void)XmBigInt_Release(accDen);
            return st;
        }
        (void)XmBigInt_Release(accNum);
        (void)XmBigInt_Release(accDen);
        accNum = mn;
        accDen = md;
        if (a->nums[i] != nullptr) {
            XmBigInt sn = nullptr;
            XmBigInt sd = nullptr;
            st = XmI_RatAdd(accNum, accDen, a->nums[i], a->dens[i], &sn, &sd);
            (void)XmBigInt_Release(accNum);
            (void)XmBigInt_Release(accDen);
            accNum = sn;
            accDen = sd;
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
        }
    }
    *outNum = accNum;
    *outDen = accDen;
    return XM_OK;
}

XmStatus XmI_PolyToInteger(const XmPolyOpaque* a, XmPolyOpaque* out, XmBigInt* scale)
{
    if ((a == nullptr) || (out == nullptr) || (scale == nullptr)) {
        return XM_BAD_PARAM;
    }
    out->nums = nullptr;
    out->dens = nullptr;
    out->count = 0;
    out->reserved = 0;
    if (a->count == 0) {
        XmStatus st = MakeOne(scale);
        return st;
    }
    /* L = 分母的最小公倍数 */
    XmBigInt lcm = nullptr;
    XmStatus st = MakeOne(&lcm);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < a->count; ++i) {
        if (a->dens[i] == nullptr) {
            continue;
        }
        XmBigInt g = nullptr;
        st = XmI_GcdBig(lcm, a->dens[i], &g);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(lcm);
            return st;
        }
        XmBigInt q = nullptr;
        XmBigInt rem = nullptr;
        st = XmBigInt_Div(lcm, g, &q);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(g);
            (void)XmBigInt_Release(lcm);
            return st;
        }
        st = XmBigInt_Mod(lcm, g, &rem);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(q);
            (void)XmBigInt_Release(g);
            (void)XmBigInt_Release(lcm);
            return st;
        }
        int32_t rz = 0;
        st = XmBigInt_IsZero(rem, &rz);
        (void)XmBigInt_Release(rem);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(q);
            (void)XmBigInt_Release(g);
            (void)XmBigInt_Release(lcm);
            return st;
        }
        if (rz == 0) {
            (void)XmBigInt_Release(q);
            (void)XmBigInt_Release(g);
            (void)XmBigInt_Release(lcm);
            return XM_NUMERIC;
        }
        XmBigInt next = nullptr;
        st = XmBigInt_Mul(q, a->dens[i], &next);
        (void)XmBigInt_Release(q);
        (void)XmBigInt_Release(g);
        (void)XmBigInt_Release(lcm);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        lcm = next;
    }
    /* 逐系数乘以 L / den_i（整除 ⇒ 整数系数） */
    st = XmI_PolyAlloc(out, a->count);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(lcm);
        return st;
    }
    for (int32_t i = 0; i < a->count; ++i) {
        if (a->nums[i] == nullptr) {
            continue;
        }
        XmBigInt factor = nullptr;
        st = DivExact(lcm, a->dens[i], &factor);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(out);
            (void)XmBigInt_Release(lcm);
            return st;
        }
        XmBigInt scaled = nullptr;
        st = XmBigInt_Mul(a->nums[i], factor, &scaled);
        (void)XmBigInt_Release(factor);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(out);
            (void)XmBigInt_Release(lcm);
            return st;
        }
        XmBigInt one = nullptr;
        st = MakeOne(&one);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(scaled);
            XmI_PolyFree(out);
            (void)XmBigInt_Release(lcm);
            return st;
        }
        out->nums[i] = scaled;
        out->dens[i] = one;
    }
    XmI_PolyTrim(out);
    *scale = lcm; /* 所有权移交：调用方负责释放 */
    return XM_OK;
}

XmStatus XmI_PolyContentInt(const XmPolyOpaque* a, XmBigInt* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 内容 = 各系数绝对值的 gcd；**零系数（空槽位）不参与** ⇒ 累加器必须从
       **首个非空**系数起步（从 `nums[0]` 起步会在常数项为零时取到空句柄 ⇒
       `XmBigInt_Abs` 返回 `XM_BAD_PARAM`）。*/
    int32_t first = -1;
    for (int32_t i = 0; i < a->count; ++i) {
        if (a->nums[i] != nullptr) {
            first = i;
            break;
        }
    }
    if (first < 0) {
        return MakeZero(out); /* 全零 ⇒ 内容为 0 */
    }
    if (!XmI_BigIsOne(a->dens[first])) {
        return XM_DOMAIN; /* 非整系数多项式 */
    }
    XmBigInt g = nullptr;
    XmStatus st = XmBigInt_Abs(a->nums[first], &g);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = first + 1; i < a->count; ++i) {
        if (a->nums[i] == nullptr) {
            continue;
        }
        if (!XmI_BigIsOne(a->dens[i])) {
            (void)XmBigInt_Release(g);
            return XM_DOMAIN; /* 非整系数多项式 */
        }
        XmBigInt h = nullptr;
        st = XmI_GcdBig(g, a->nums[i], &h);
        (void)XmBigInt_Release(g);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        g = h;
    }
    *out = g;
    return XM_OK;
}

XmStatus XmI_PolyPrimitiveInt(const XmPolyOpaque* a, XmPolyOpaque* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    out->nums = nullptr;
    out->dens = nullptr;
    out->count = 0;
    out->reserved = 0;
    if (a->count == 0) {
        return XM_OK;
    }
    XmBigInt content = nullptr;
    XmStatus st = XmI_PolyContentInt(a, &content);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_PolyAlloc(out, a->count);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(content);
        return st;
    }
    for (int32_t i = 0; i < a->count; ++i) {
        if (a->nums[i] == nullptr) {
            continue;
        }
        XmBigInt q = nullptr;
        st = DivExact(a->nums[i], content, &q);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(content);
            XmI_PolyFree(out);
            return st;
        }
        XmBigInt one = nullptr;
        st = MakeOne(&one);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(q);
            (void)XmBigInt_Release(content);
            XmI_PolyFree(out);
            return st;
        }
        out->nums[i] = q;
        out->dens[i] = one;
    }
    (void)XmBigInt_Release(content);
    /* 符号归一：首项系数取正 */
    const int32_t deg = XmI_PolyDegree(out);
    if (deg >= 0) {
        int32_t sign = 0;
        st = XmBigInt_Sign(out->nums[deg], &sign);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(out);
            return st;
        }
        if (sign < 0) {
            for (int32_t i = 0; i < out->count; ++i) {
                if (out->nums[i] == nullptr) {
                    continue;
                }
                XmBigInt neg = nullptr;
                st = XmBigInt_Neg(out->nums[i], &neg);
                if (!XM_SUCCEEDED(st)) {
                    XmI_PolyFree(out);
                    return st;
                }
                (void)XmBigInt_Release(out->nums[i]);
                out->nums[i] = neg;
            }
        }
    }
    return XM_OK;
}

XmStatus XmI_PolyGcdInteger(const XmPolyOpaque* a, const XmPolyOpaque* b, XmPolyOpaque* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    out->nums = nullptr;
    out->dens = nullptr;
    out->count = 0;
    out->reserved = 0;
    XmPolyOpaque cur;
    XmPolyOpaque nxt;
    XmStatus st = XmI_PolyCopy(a, &cur);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_PolyCopy(b, &nxt);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&cur);
        return st;
    }
    /* 带内容约除的 Euclid：每步把余式拉回**整系数本原部分** ⇒ 中间系数不膨胀 */
    while (nxt.count != 0) {
        XmPolyOpaque q;
        XmPolyOpaque r;
        st = XmI_PolyDivMod(&cur, &nxt, &q, &r);
        XmI_PolyFree(&q);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&cur);
            XmI_PolyFree(&nxt);
            return st;
        }
        XmI_PolyFree(&cur);
        cur = nxt;
        nxt = r;
        if (nxt.count == 0) {
            break;
        }
        /* 清分母 ⇒ 整系数 ⇒ 取内容 ⇒ 本原部分 */
        XmPolyOpaque cleared;
        XmBigInt mult = nullptr;
        st = XmI_PolyToInteger(&nxt, &cleared, &mult);
        (void)XmBigInt_Release(mult);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&cur);
            XmI_PolyFree(&nxt);
            return st;
        }
        XmPolyOpaque prim;
        st = XmI_PolyPrimitiveInt(&cleared, &prim);
        XmI_PolyFree(&cleared);
        XmI_PolyFree(&nxt);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&cur);
            return st;
        }
        nxt = prim;
    }
    XmI_PolyFree(&nxt);
    /* 首一化：除以首项系数 ⇒ 得到唯一的 monic gcd */
    const int32_t deg = XmI_PolyDegree(&cur);
    if (deg < 0) {
        XmI_PolyFree(&cur);
        /* gcd(0, 0) = 0 ⇒ **必须把零多项式写进出参**：不写 ⇒ 调用方拿到的是
           **未初始化**的句柄（发布即 UB），而不是"空结果"。*/
        out->nums = nullptr;
        out->dens = nullptr;
        out->count = 0;
        out->reserved = 0;
        return XM_OK;
    }
    XmBigInt lcNum = nullptr;
    XmBigInt lcDen = nullptr;
    st = CopyCoeff(cur.nums[deg], cur.dens[deg], &lcNum, &lcDen);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&cur);
        return st;
    }
    /* 乘以 1/lc = lcDen/lcNum ⇒ 首项系数恰为 1 */
    st = XmI_PolyScale(&cur, lcDen, lcNum, out);
    (void)XmBigInt_Release(lcNum);
    (void)XmBigInt_Release(lcDen);
    XmI_PolyFree(&cur);
    return st;
}

/* ── 公共句柄的封装 ────────────────────────────────────────────────────────── */

XmStatus XmI_PolyHandleNew(XmPolyOpaque* impl, XmPoly* out)
{
    if ((impl == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(sizeof(XmPolyOpaque), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmPolyOpaque* handle = static_cast<XmPolyOpaque*>(raw);
    handle->nums = impl->nums;
    handle->dens = impl->dens;
    handle->count = impl->count;
    handle->reserved = 0;
    impl->nums = nullptr;
    impl->dens = nullptr;
    impl->count = 0;
    impl->reserved = 0;
    *out = handle;
    return XM_OK;
}

void XmI_PolyHandleFree(XmPoly p)
{
    if (p == nullptr) {
        return;
    }
    XmI_PolyFree(p);
    XmMem_Free(p);
}

} /* namespace numtheory */
} /* namespace xm */
