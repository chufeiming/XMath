/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Gcd.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / poly（GCD、公因式与结果式）
 *  职责:   `Q[x]` 上的最大公约数、最小公倍数与结果式
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 GCD 的路径是「清分母 ⇒ 整系数 PRS ⇒ 回有理并首一」**：05 篇 §4.2
 *      纪律 7 明写「`Q[x]` 路径**不得**用 LCM 分数做乘法，而走『内容 + 首项分解
 *      ⇒ `Z[x]` 的整系数算法 ⇒ 最后一次性转回有理数』」。本实现严格照此：清分母
 *      **只做一次**，Euclid 的每一步把余式拉回**本原整系数**（内容约除）⇒ 中间
 *      系数不膨胀；最后一次性转回有理并首一化（首一是 `Q[x]` 上唯一的归一化）。
 *
 *      **R2 首一化是归一化，不是"顺手"**：清分母后的整系数 GCD 只在 ±1 的倍数
 *      意义上确定；不首一化 ⇒ 调用方拿到两份结果无法逐项比对 ⇒ 公共契约规定
 *      GCD / LCM 一律首一（首项系数 = 1）。
 *
 *      **R3 结果式用 Euclid 递推而不是 Sylvester 行列式**：05 篇 §4.2 纪律 10
 *      指出「Sylvester 矩阵是 (deg f + deg g)² 阶，朴素行列式有**系数膨胀**
 *      ⇒ 因此结果式计算在实现上必须走**子式算法**而非裸行列式展开」。本实现用
 *      Euclid 递推（`Res(a, b) = (-1)^(m·n) · lc(b)^(m-k) · Res(b, a mod b)`），
 *      代价 `O(min(m, n))` 次多项式除法，**不做**任何行列式展开。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/poly、numtheory/polyfactor（公共头）、arith/bigint、
 *          core/status
 *  导出:   XmNumberTheory_PolyGcd、XmNumberTheory_PolyLcm、
 *          XmNumberTheory_PolyResultant
 *  不变量: GCD / LCM 恒首一；失败路径不改写任何出参
 *  线程:   confined（输出句柄由调用方独占；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式与有限域）
 *============================================================================*/
#include "NumberTheory/Internal/Poly.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Poly.h"
#include "XMath/NumberTheory/PolyFactor.h"

#include <cstdint>

namespace {

using xm::numtheory::XmI_BigIsOne;
using xm::numtheory::XmI_PolyCoeff;
using xm::numtheory::XmI_PolyCopy;
using xm::numtheory::XmI_PolyDegree;
using xm::numtheory::XmI_PolyDivMod;
using xm::numtheory::XmI_PolyFree;
using xm::numtheory::XmI_PolyGcdInteger;
using xm::numtheory::XmI_PolyHandleFree;
using xm::numtheory::XmI_PolyHandleNew;
using xm::numtheory::XmI_PolyMul;
using xm::numtheory::XmI_PolyScale;
using xm::numtheory::XmI_PolyToInteger;
using xm::numtheory::XmI_RatMul;
using xm::numtheory::XmI_RatPow;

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

/// 首一化：乘以首项系数的倒数（首项系数恰为 1）
XmStatus Monic(const XmPolyOpaque* a, XmPolyOpaque* out)
{
    const int32_t deg = XmI_PolyDegree(a);
    if (deg < 0) {
        out->nums = nullptr;
        out->dens = nullptr;
        out->count = 0;
        out->reserved = 0;
        return XM_OK;
    }
    XmBigInt lcNum = nullptr;
    XmBigInt lcDen = nullptr;
    XmStatus st = XmI_PolyCoeff(a, deg, &lcNum, &lcDen);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_PolyScale(a, lcDen, lcNum, out);
    (void)XmBigInt_Release(lcNum);
    (void)XmBigInt_Release(lcDen);
    return st;
}

/// 判定多项式是否为整系数（分母恒为 1）
bool IsIntegerCoeff(const XmPolyOpaque* a)
{
    for (int32_t i = 0; i < a->count; ++i) {
        if (a->nums[i] == nullptr) {
            continue;
        }
        if (!XmI_BigIsOne(a->dens[i])) {
            return false;
        }
    }
    return true;
}

} /* namespace */

XmStatus XmNumberTheory_PolyGcd(const XmPoly a, const XmPoly b, XmPoly* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 清分母（各一次）⇒ 整系数输入 */
    XmPolyOpaque ia;
    XmBigInt ma = nullptr;
    XmStatus st = XmI_PolyToInteger(a, &ia, &ma);
    (void)XmBigInt_Release(ma);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmPolyOpaque ib;
    XmBigInt mb = nullptr;
    st = XmI_PolyToInteger(b, &ib, &mb);
    (void)XmBigInt_Release(mb);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&ia);
        return st;
    }
    /* 整系数带内容约除 Euclid ⇒ 首一的 Q[x] GCD */
    XmPolyOpaque g;
    st = XmI_PolyGcdInteger(&ia, &ib, &g);
    XmI_PolyFree(&ia);
    XmI_PolyFree(&ib);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return Publish(&g, out);
}

XmStatus XmNumberTheory_PolyLcm(const XmPoly a, const XmPoly b, XmPoly* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((a->count == 0) || (b->count == 0)) {
        /* 任一为零 ⇒ 最小公倍数为零 */
        XmPolyOpaque zero;
        zero.nums = nullptr;
        zero.dens = nullptr;
        zero.count = 0;
        zero.reserved = 0;
        return Publish(&zero, out);
    }
    XmPoly g = nullptr;
    XmStatus st = XmNumberTheory_PolyGcd(a, b, &g);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmPolyOpaque prod;
    st = XmI_PolyMul(a, b, &prod);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyHandleFree(g);
        return st;
    }
    /* lcm = a·b / gcd（整除 ⇒ 精确） */
    XmPolyOpaque quot;
    XmPolyOpaque rem;
    st = XmI_PolyDivMod(&prod, g, &quot, &rem);
    XmI_PolyFree(&prod);
    XmI_PolyHandleFree(g);
    XmI_PolyFree(&rem);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&quot);
        return st;
    }
    XmPolyOpaque monic;
    st = Monic(&quot, &monic);
    XmI_PolyFree(&quot);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return Publish(&monic, out);
}

XmStatus XmNumberTheory_PolyResultant(const XmPoly a, const XmPoly b, XmBigInt* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!IsIntegerCoeff(a) || !IsIntegerCoeff(b)) {
        return XM_DOMAIN; /* 结果式对有理系数多项式不再是整数 */
    }
    const int32_t da = XmI_PolyDegree(a);
    const int32_t db = XmI_PolyDegree(b);
    if ((da < 0) || (db < 0)) {
        /* 含零多项式 ⇒ 结果式为 0 */
        XmBigInt zero = nullptr;
        const XmStatus st = XmBigInt_FromI64(0, &zero);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        *out = zero;
        return XM_OK;
    }
    /* Euclid 递推：Res(cur, nxt) = (-1)^(m·n) · lc(nxt)^(m-k) · Res(nxt, cur mod nxt) */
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
    XmBigInt accNum = nullptr;
    XmBigInt accDen = nullptr;
    st = XmBigInt_FromI64(1, &accNum);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&cur);
        XmI_PolyFree(&nxt);
        return st;
    }
    st = XmBigInt_FromI64(1, &accDen);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(accNum);
        XmI_PolyFree(&cur);
        XmI_PolyFree(&nxt);
        return st;
    }
    bool zeroResult = false;
    while (XmI_PolyDegree(&nxt) > 0) {
        const int32_t m = XmI_PolyDegree(&cur);
        const int32_t n = XmI_PolyDegree(&nxt);
        XmPolyOpaque quot;
        XmPolyOpaque rem;
        st = XmI_PolyDivMod(&cur, &nxt, &quot, &rem);
        XmI_PolyFree(&quot);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&rem);
            break;
        }
        if (rem.count == 0) {
            /* 有公因子 ⇒ 结果式为 0 */
            XmI_PolyFree(&rem);
            zeroResult = true;
            break;
        }
        const int32_t k = XmI_PolyDegree(&rem);
        /* 因子：lc(nxt)^(m-k) 与符号 (-1)^(m·n) */
        XmBigInt lcNum = nullptr;
        XmBigInt lcDen = nullptr;
        st = XmI_PolyCoeff(&nxt, n, &lcNum, &lcDen);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&rem);
            break;
        }
        XmBigInt powNum = nullptr;
        XmBigInt powDen = nullptr;
        st = XmI_RatPow(lcNum, lcDen, static_cast<uint32_t>(m - k), &powNum, &powDen);
        (void)XmBigInt_Release(lcNum);
        (void)XmBigInt_Release(lcDen);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&rem);
            break;
        }
        XmBigInt nextNum = nullptr;
        XmBigInt nextDen = nullptr;
        st = XmI_RatMul(accNum, accDen, powNum, powDen, &nextNum, &nextDen);
        (void)XmBigInt_Release(powNum);
        (void)XmBigInt_Release(powDen);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&rem);
            break;
        }
        (void)XmBigInt_Release(accNum);
        (void)XmBigInt_Release(accDen);
        accNum = nextNum;
        accDen = nextDen;
        if (((m * n) % 2) != 0) {
            XmBigInt neg = nullptr;
            st = XmBigInt_Neg(accNum, &neg);
            if (!XM_SUCCEEDED(st)) {
                XmI_PolyFree(&rem);
                break;
            }
            (void)XmBigInt_Release(accNum);
            accNum = neg;
        }
        XmI_PolyFree(&cur);
        cur = nxt;
        nxt = rem;
    }
    if (XM_SUCCEEDED(st) && !zeroResult) {
        /* 基例：deg(nxt) == 0 ⇒ Res(cur, nxt) = nxt_0^deg(cur) */
        XmBigInt c0 = nullptr;
        XmBigInt c0d = nullptr;
        st = XmI_PolyCoeff(&nxt, 0, &c0, &c0d);
        if (XM_SUCCEEDED(st)) {
            XmBigInt powNum = nullptr;
            XmBigInt powDen = nullptr;
            st = XmI_RatPow(c0, c0d, static_cast<uint32_t>(XmI_PolyDegree(&cur)), &powNum, &powDen);
            (void)XmBigInt_Release(c0);
            (void)XmBigInt_Release(c0d);
            if (XM_SUCCEEDED(st)) {
                XmBigInt nextNum = nullptr;
                XmBigInt nextDen = nullptr;
                st = XmI_RatMul(accNum, accDen, powNum, powDen, &nextNum, &nextDen);
                (void)XmBigInt_Release(powNum);
                (void)XmBigInt_Release(powDen);
                if (XM_SUCCEEDED(st)) {
                    (void)XmBigInt_Release(accNum);
                    (void)XmBigInt_Release(accDen);
                    accNum = nextNum;
                    accDen = nextDen;
                }
            }
        }
    }
    XmI_PolyFree(&nxt);
    XmI_PolyFree(&cur);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(accNum);
        (void)XmBigInt_Release(accDen);
        return st;
    }
    if (zeroResult) {
        (void)XmBigInt_Release(accNum);
        (void)XmBigInt_Release(accDen);
        XmBigInt zero = nullptr;
        st = XmBigInt_FromI64(0, &zero);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        *out = zero;
        return XM_OK;
    }
    if (!XmI_BigIsOne(accDen)) {
        (void)XmBigInt_Release(accNum);
        (void)XmBigInt_Release(accDen);
        return XM_NUMERIC; /* 整系数输入的结果式必为整数；不是整数即内部不一致 */
    }
    *out = accNum;
    (void)XmBigInt_Release(accDen);
    return XM_OK;
}
