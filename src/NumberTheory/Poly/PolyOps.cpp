/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   PolyOps.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / poly（精确多项式算术）
 *  职责:   `Poly.h` 的公共入口：构造、算术、带余除法、导数、幂、Horner 求值
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 公共入口只做「搬把手」**：所有数学都在 `Internal/PolyCore.cpp` 的
 *      层内原语里完成，公共入口只负责「校验入参 → 调用原语 → 把内部表示的所有权
 *      搬进新建句柄」。这样做的理由是**失败语义只有一处**：所有失败路径都**不写**
 *      出参（22 篇 §3.1），而中间产物一律在局部 ⇒ 调用方拿到的要么是完整结果、
 *      要么是原封不动的哨兵值。
 *
 *      **R2 出参是「新建句柄」**：本层**不**释放调用方出参变量原先持有的句柄 ⇒
 *      调用方复用同一变量前必须自己先 `XmNumberTheory_PolyRelease`（否则泄漏）。
 *      这条契约与 L0-Arith 的 `XmBigInt_Add` 等同款（`BigInt.h` 盒式头 R5）。
 *
 *      **R3 精确结果不带误差界**：本文件的出参恒为**精确有理数**（误差恒为 0）
 *      ⇒ 按 03 篇 §8 范式 1 的例外不设 `XmErrBound*`（带上界是伪信息）。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/poly、numtheory/poly（公共头）、arith/bigint、
 *          core/mem、core/status
 *  导出:   XmNumberTheory_PolyNew、XmNumberTheory_PolyFromI64、
 *          XmNumberTheory_PolyRelease、XmNumberTheory_PolyDegree、
 *          XmNumberTheory_PolyCoeff、XmNumberTheory_PolyAdd、XmNumberTheory_PolySub、
 *          XmNumberTheory_PolyMul、XmNumberTheory_PolyNeg、XmNumberTheory_PolyScale、
 *          XmNumberTheory_PolyDivMod、XmNumberTheory_PolyDerivative、
 *          XmNumberTheory_PolyPow、XmNumberTheory_PolyEval
 *  不变量: 失败路径不改写任何出参；成功路径上 `XmPoly` 出参是**新建**句柄
 *  线程:   confined（输出句柄由调用方独占；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式与有限域）
 *============================================================================*/
#include "NumberTheory/Internal/Poly.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Poly.h"

#include <cstdint>

namespace {

using xm::numtheory::XmI_PolyAdd;
using xm::numtheory::XmI_PolyAlloc;
using xm::numtheory::XmI_PolyCoeff;
using xm::numtheory::XmI_PolyCopy;
using xm::numtheory::XmI_PolyDegree;
using xm::numtheory::XmI_PolyDeriv;
using xm::numtheory::XmI_PolyDivMod;
using xm::numtheory::XmI_PolyEval;
using xm::numtheory::XmI_PolyFree;
using xm::numtheory::XmI_PolyHandleFree;
using xm::numtheory::XmI_PolyHandleNew;
using xm::numtheory::XmI_PolyMul;
using xm::numtheory::XmI_PolyNeg;
using xm::numtheory::XmI_PolyScale;
using xm::numtheory::XmI_PolySub;
using xm::numtheory::XmI_PolyTrim;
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

XmStatus XmNumberTheory_PolyNew(const XmBigInt* nums, const XmBigInt* dens, int32_t count,
                                 XmPoly* out)
{
    if ((out == nullptr) || (count < 0)) {
        return XM_BAD_PARAM;
    }
    if ((count > 0) && ((nums == nullptr) || (dens == nullptr))) {
        return XM_BAD_PARAM;
    }
    XmPolyOpaque impl;
    impl.nums = nullptr;
    impl.dens = nullptr;
    impl.count = 0;
    impl.reserved = 0;
    XmStatus st = XmI_PolyAlloc(&impl, count);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < count; ++i) {
        XmBigInt n = nullptr;
        XmBigInt d = nullptr;
        st = XmI_RatNorm(nums[i], dens[i], &n, &d);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&impl);
            return st;
        }
        impl.nums[i] = n;
        impl.dens[i] = d;
    }
    XmI_PolyTrim(&impl);
    return Publish(&impl, out);
}

XmStatus XmNumberTheory_PolyFromI64(const int64_t* coeffs, int32_t count, XmPoly* out)
{
    if ((out == nullptr) || (count < 0)) {
        return XM_BAD_PARAM;
    }
    if ((count > 0) && (coeffs == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmPolyOpaque impl;
    impl.nums = nullptr;
    impl.dens = nullptr;
    impl.count = 0;
    impl.reserved = 0;
    XmStatus st = XmI_PolyAlloc(&impl, count);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < count; ++i) {
        XmBigInt n = nullptr;
        XmBigInt d = nullptr;
        st = XmBigInt_FromI64(coeffs[i], &n);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&impl);
            return st;
        }
        st = XmBigInt_FromI64(1, &d);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(n);
            XmI_PolyFree(&impl);
            return st;
        }
        impl.nums[i] = n;
        impl.dens[i] = d;
    }
    XmI_PolyTrim(&impl);
    return Publish(&impl, out);
}

XmStatus XmNumberTheory_PolyRelease(XmPoly p)
{
    XmI_PolyHandleFree(p);
    return XM_OK;
}

XmStatus XmNumberTheory_PolyDegree(const XmPoly p, int32_t* degree)
{
    if ((p == nullptr) || (degree == nullptr)) {
        return XM_BAD_PARAM;
    }
    *degree = XmI_PolyDegree(p);
    return XM_OK;
}

XmStatus XmNumberTheory_PolyCoeff(const XmPoly p, int32_t index, XmBigInt* num, XmBigInt* den)
{
    if ((p == nullptr) || (num == nullptr) || (den == nullptr)) {
        return XM_BAD_PARAM;
    }
    return XmI_PolyCoeff(p, index, num, den);
}

XmStatus XmNumberTheory_PolyAdd(const XmPoly a, const XmPoly b, XmPoly* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmPolyOpaque impl;
    impl.nums = nullptr;
    impl.dens = nullptr;
    impl.count = 0;
    impl.reserved = 0;
    const XmStatus st = XmI_PolyAdd(a, b, &impl);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return Publish(&impl, out);
}

XmStatus XmNumberTheory_PolySub(const XmPoly a, const XmPoly b, XmPoly* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmPolyOpaque impl;
    impl.nums = nullptr;
    impl.dens = nullptr;
    impl.count = 0;
    impl.reserved = 0;
    const XmStatus st = XmI_PolySub(a, b, &impl);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return Publish(&impl, out);
}

XmStatus XmNumberTheory_PolyMul(const XmPoly a, const XmPoly b, XmPoly* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmPolyOpaque impl;
    impl.nums = nullptr;
    impl.dens = nullptr;
    impl.count = 0;
    impl.reserved = 0;
    const XmStatus st = XmI_PolyMul(a, b, &impl);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return Publish(&impl, out);
}

XmStatus XmNumberTheory_PolyNeg(const XmPoly a, XmPoly* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmPolyOpaque impl;
    impl.nums = nullptr;
    impl.dens = nullptr;
    impl.count = 0;
    impl.reserved = 0;
    const XmStatus st = XmI_PolyNeg(a, &impl);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return Publish(&impl, out);
}

XmStatus XmNumberTheory_PolyScale(const XmPoly a, const XmBigInt num, const XmBigInt den, XmPoly* out)
{
    if ((a == nullptr) || (num == nullptr) || (den == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmPolyOpaque impl;
    impl.nums = nullptr;
    impl.dens = nullptr;
    impl.count = 0;
    impl.reserved = 0;
    const XmStatus st = XmI_PolyScale(a, num, den, &impl);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return Publish(&impl, out);
}

XmStatus XmNumberTheory_PolyDivMod(const XmPoly a, const XmPoly b, XmPoly* quotient,
                                    XmPoly* remainder)
{
    if ((a == nullptr) || (b == nullptr) || (quotient == nullptr) || (remainder == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmPolyOpaque q;
    XmPolyOpaque r;
    q.nums = nullptr;
    q.dens = nullptr;
    q.count = 0;
    q.reserved = 0;
    r.nums = nullptr;
    r.dens = nullptr;
    r.count = 0;
    r.reserved = 0;
    const XmStatus st = XmI_PolyDivMod(a, b, &q, &r);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&q);
        XmI_PolyFree(&r);
        return st;
    }
    XmPoly qh = nullptr;
    XmPoly rh = nullptr;
    const XmStatus st2 = XmI_PolyHandleNew(&q, &qh);
    if (!XM_SUCCEEDED(st2)) {
        XmI_PolyFree(&q);
        XmI_PolyFree(&r);
        return st2;
    }
    const XmStatus st3 = XmI_PolyHandleNew(&r, &rh);
    if (!XM_SUCCEEDED(st3)) {
        XmI_PolyHandleFree(qh);
        XmI_PolyFree(&r);
        return st3;
    }
    *quotient = qh;
    *remainder = rh;
    return XM_OK;
}

XmStatus XmNumberTheory_PolyDerivative(const XmPoly a, XmPoly* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmPolyOpaque impl;
    impl.nums = nullptr;
    impl.dens = nullptr;
    impl.count = 0;
    impl.reserved = 0;
    const XmStatus st = XmI_PolyDeriv(a, &impl);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return Publish(&impl, out);
}

XmStatus XmNumberTheory_PolyPow(const XmPoly a, uint32_t exp, XmPoly* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 平方-乘法：结果自 1 起，底数自 a 起 */
    XmPolyOpaque result;
    result.nums = nullptr;
    result.dens = nullptr;
    result.count = 0;
    result.reserved = 0;
    XmPolyOpaque base;
    base.nums = nullptr;
    base.dens = nullptr;
    base.count = 0;
    base.reserved = 0;
    XmStatus st = XmI_PolyCopy(a, &base);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    /* 单位元 1 */
    XmBigInt one = nullptr;
    st = XmBigInt_FromI64(1, &one);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&base);
        return st;
    }
    st = XmI_PolyAlloc(&result, 1);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(one);
        XmI_PolyFree(&base);
        return st;
    }
    result.nums[0] = one;
    XmBigInt den = nullptr;
    st = XmBigInt_FromI64(1, &den);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&result);
        XmI_PolyFree(&base);
        return st;
    }
    result.dens[0] = den;
    uint32_t e = exp;
    while (e > 0u) {
        if ((e & 1u) != 0u) {
            XmPolyOpaque prod;
            prod.nums = nullptr;
            prod.dens = nullptr;
            prod.count = 0;
            prod.reserved = 0;
            st = XmI_PolyMul(&result, &base, &prod);
            if (!XM_SUCCEEDED(st)) {
                XmI_PolyFree(&result);
                XmI_PolyFree(&base);
                return st;
            }
            XmI_PolyFree(&result);
            result = prod;
        }
        e >>= 1u;
        if (e == 0u) {
            break;
        }
        XmPolyOpaque sq;
        sq.nums = nullptr;
        sq.dens = nullptr;
        sq.count = 0;
        sq.reserved = 0;
        st = XmI_PolyMul(&base, &base, &sq);
        XmI_PolyFree(&base);
        base = sq;
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&result);
            return st;
        }
    }
    XmI_PolyFree(&base);
    return Publish(&result, out);
}

XmStatus XmNumberTheory_PolyEval(const XmPoly a, const XmBigInt x, XmBigInt* num, XmBigInt* den)
{
    if ((a == nullptr) || (x == nullptr) || (num == nullptr) || (den == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmBigInt one = nullptr;
    XmStatus st = XmBigInt_FromI64(1, &one);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmBigInt rn = nullptr;
    XmBigInt rd = nullptr;
    st = XmI_PolyEval(a, x, one, &rn, &rd);
    (void)XmBigInt_Release(one);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *num = rn;
    *den = rd;
    return XM_OK;
}
