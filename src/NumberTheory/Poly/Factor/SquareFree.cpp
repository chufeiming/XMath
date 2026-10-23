/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SquareFree.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / poly/factor（平方自由分解与有理根）
 *  职责:   `Q[x]` 上的平方自由分解（Yun 算法）与有理根枚举
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 平方自由分解是因式分解的**前置件**，不是可选项**：05 篇 §4.2 纪律 8
 *      明写「**必须先做**平方自由分解，否则后续算法的前提（无重因子）不成立」⇒
 *      本文件把它单独暴露成一个**可独立验证**的入口（各部分两两互素、乘积复原
 *      原多项式），使后续 Berlekamp / Cantor–Zassenhaus 有稳定的前置契约。
 *
 *      **R2 算法是 Yun 的 Euclid 变体**：`c = gcd(f, f')`、`w = f/c`，然后反复
 *      `y = gcd(w, c)`、`z = w/y`；`z` 即「重数恰为当前 `i`」的因子之积。
 *      ⚠ 循环的终止条件是「`w` 不是**单位元**」而不是「`w` 为空」——常数多项式
 *      1 是一个**非零**多项式，若按"空"判定就会**死循环**（这正是本条被单列的
 *      原因：单位元与非零多项式是两件事）。
 *
 *      **R3 有理根用「有理根定理 + 精确代入」**：既约分数根 `p/q` 必满足
 *      `p | 常数项` 且 `q | 首项系数` ⇒ 候选集有限可枚举；判定用**齐次 Horner**
 *      （全程整数运算，**不经浮点**）⇒ 结果可判定、无误差。排序用**欧几里得
 *      分数比较**（交叉相乘会溢出 ⇒ 不许用）。
 *
 *      **R4 能力边界如实登记**：候选枚举要求常数项与首项系数的**绝对值装得进
 *      int64**（因数枚举走试除）⇒ 超出返回 `XM_UNSUPPORTED`（**能力缺失**，与
 *      「算错了」可区分）。这不是"静默截断"（03 篇 §7）。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/poly、numtheory/internal/alloc、
 *          numtheory/polyfactor（公共头）、arith/bigint、core/status
 *  导出:   XmNumberTheory_PolyRationalRoots、XmNumberTheory_PolySquareFree
 *  不变量: 平方自由分解的各部分两两互素、乘积复原原多项式（差一个整体有理因子）；
 *          有理根**逐位精确**（整数运算判定）；失败路径不改写出参
 *  线程:   confined（输出句柄由调用方独占；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式与有限域）
 *============================================================================*/
#include "NumberTheory/Internal/Alloc.hpp"
#include "NumberTheory/Internal/Poly.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Poly.h"
#include "XMath/NumberTheory/PolyFactor.h"

#include <cstdint>

namespace {

using xm::numtheory::XmI_Buffer;
using xm::numtheory::XmI_BigIsOne;
using xm::numtheory::XmI_BigIsZero;
using xm::numtheory::XmI_PolyCoeff;
using xm::numtheory::XmI_PolyCopy;
using xm::numtheory::XmI_PolyDegree;
using xm::numtheory::XmI_PolyDeriv;
using xm::numtheory::XmI_PolyDivMod;
using xm::numtheory::XmI_PolyFree;
using xm::numtheory::XmI_PolyGcdInteger;
using xm::numtheory::XmI_PolyHandleFree;
using xm::numtheory::XmI_PolyHandleNew;
using xm::numtheory::XmI_PolyToInteger;

/// 多项式是否为**单位元** 1（与"零多项式"是两件事）
bool IsUnit(const XmPolyOpaque* p)
{
    if ((p == nullptr) || (p->count != 1)) {
        return false;
    }
    if (!XmI_BigIsOne(p->dens[0])) {
        return false;
    }
    int64_t value = 0;
    if (XmBigInt_ToI64(p->nums[0], &value) != XM_OK) {
        return false;
    }
    return (value == 1);
}

/// 比较两个正分数 `ua/ub` 与 `uc/ud`（欧几里得口径；**不做交叉相乘** ⇒ 不溢出）
int32_t CmpPosFrac(uint64_t ua, uint64_t ub, uint64_t uc, uint64_t ud)
{
    const uint64_t qa = ua / ub;
    const uint64_t qc = uc / ud;
    if (qa != qc) {
        return (qa < qc) ? -1 : 1;
    }
    uint64_t a = ua % ub;
    uint64_t b = ub;
    uint64_t c = uc % ud;
    uint64_t d = ud;
    int32_t sign = 1;
    while (true) {
        if ((a == 0) && (c == 0)) {
            return 0;
        }
        if (a == 0) {
            return sign; /* 小数部分已耗尽 ⇒ 本者更小 */
        }
        if (c == 0) {
            return -sign;
        }
        const uint64_t q1 = b / a;
        const uint64_t q2 = d / c;
        if (q1 != q2) {
            /* 取倒数 ⇒ 比较方向翻转：ub/ra 更大 ⇒ ra/ub 更小 */
            return sign * ((q1 < q2) ? 1 : -1);
        }
        const uint64_t r1 = b % a;
        const uint64_t r2 = d % c;
        b = a;
        a = r1;
        d = c;
        c = r2;
        sign = -sign;
    }
}

/// 比较两个分数 `a/b` 与 `c/d`（b, d > 0；a, c 可为负）⇒ -1 / 0 / +1
int32_t CmpFrac(int64_t a, int64_t b, int64_t c, int64_t d)
{
    const bool aneg = (a < 0);
    const bool cneg = (c < 0);
    if (aneg != cneg) {
        return aneg ? -1 : 1;
    }
    const uint64_t ua = (a < 0) ? (static_cast<uint64_t>(-(a + 1)) + 1u) : static_cast<uint64_t>(a);
    const uint64_t uc = (c < 0) ? (static_cast<uint64_t>(-(c + 1)) + 1u) : static_cast<uint64_t>(c);
    const int32_t cmp = CmpPosFrac(ua, static_cast<uint64_t>(b), uc, static_cast<uint64_t>(d));
    return aneg ? -cmp : cmp;
}

/// 判正因数（试除分解 ⇒ 生成全部正因数）
XmStatus EnumerateDivisors(int64_t n, XmI_Buffer<int64_t>* out)
{
    if (n <= 0) {
        return XM_BAD_PARAM;
    }
    int64_t rest = n;
    int64_t primes[16];
    int64_t powers[16];
    int32_t primeCount = 0;
    for (int64_t d = 2; (d * d) <= rest; ++d) {
        if ((rest % d) != 0) {
            continue;
        }
        if (primeCount >= 16) {
            return XM_UNSUPPORTED;
        }
        primes[primeCount] = d;
        int64_t e = 0;
        while ((rest % d) == 0) {
            rest /= d;
            ++e;
        }
        powers[primeCount] = e;
        ++primeCount;
    }
    if (rest > 1) {
        if (primeCount >= 16) {
            return XM_UNSUPPORTED;
        }
        primes[primeCount] = rest;
        powers[primeCount] = 1;
        ++primeCount;
    }
    XmStatus st = out->PushBack(1);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < primeCount; ++i) {
        const int32_t base = static_cast<int32_t>(out->Size());
        int64_t power = 1;
        for (int64_t e = 0; e <= powers[i]; ++e) {
            if (e > 0) {
                power *= primes[i];
            }
            for (int32_t j = 0; j < base; ++j) {
                const int64_t v = out->Data()[static_cast<size_t>(j)] * power;
                st = out->PushBack(v);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
            }
        }
    }
    return XM_OK;
}

/// 齐次 Horner：判定整系数多项式 A 在 `p/q` 处是否为零根（**全程整数**）
/// @param[in] coeffs A 的系数（低次在前；长度 = n + 1）
/// @param[in] n      A 的次数
/// @param[in] p     根的分子
/// @param[in] q     根的分母（> 0）
/// @return true 表示 `A(p/q) == 0`
bool IsRootAt(const XmBigInt* coeffs, int32_t n, const XmBigInt p, const XmBigInt q)
{
    XmBigInt r = nullptr;
    XmBigInt s = nullptr;
    XmBigInt next = nullptr;
    XmStatus st = XmBigInt_Copy(coeffs[n], &r);
    if (!XM_SUCCEEDED(st)) {
        return false;
    }
    st = XmBigInt_Copy(q, &s);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(r);
        return false;
    }
    for (int32_t i = n - 1; i >= 0; --i) {
        st = XmBigInt_Mul(r, p, &next);
        if (!XM_SUCCEEDED(st)) {
            break;
        }
        (void)XmBigInt_Release(r);
        r = next;
        next = nullptr;
        XmBigInt scaled = nullptr;
        st = XmBigInt_Mul(coeffs[i], s, &scaled);
        if (!XM_SUCCEEDED(st)) {
            break;
        }
        st = XmBigInt_Add(r, scaled, &next);
        (void)XmBigInt_Release(scaled);
        if (!XM_SUCCEEDED(st)) {
            break;
        }
        (void)XmBigInt_Release(r);
        r = next;
        next = nullptr;
        st = XmBigInt_Mul(s, q, &next);
        if (!XM_SUCCEEDED(st)) {
            break;
        }
        (void)XmBigInt_Release(s);
        s = next;
        next = nullptr;
    }
    const bool isRoot = XM_SUCCEEDED(st) && XmI_BigIsZero(r);
    (void)XmBigInt_Release(r);
    (void)XmBigInt_Release(s);
    (void)XmBigInt_Release(next);
    return isRoot;
}

} /* namespace */

XmStatus XmNumberTheory_PolySquareFree(const XmPoly a, XmPoly* parts, int32_t cap, int32_t* count)
{
    if ((a == nullptr) || (count == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (cap < 0) {
        return XM_BAD_PARAM;
    }
    /* 两段式房规：`cap == 0` 是**显式查询模式** ⇒ 缓冲可为 NULL（与
       `XmNumberTheory_Factor` 同款）；`cap > 0` 时缓冲必须给。*/
    if ((cap > 0) && (parts == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (a->count == 0) {
        *count = 0; /* 零多项式：分解为空 */
        return XM_OK;
    }
    if (XmI_PolyDegree(a) == 0) {
        *count = 0; /* 常数多项式：分解为空（公共头已冻结该语义） */
        return XM_OK;
    }
    /* Yun：c = gcd(f, f')；w = f/c */
    XmPolyOpaque deriv;
    XmStatus st = XmI_PolyDeriv(a, &deriv);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmPolyOpaque ia;
    XmBigInt ma = nullptr;
    st = XmI_PolyToInteger(a, &ia, &ma);
    (void)XmBigInt_Release(ma);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&deriv);
        return st;
    }
    XmPolyOpaque id;
    XmBigInt md = nullptr;
    st = XmI_PolyToInteger(&deriv, &id, &md);
    (void)XmBigInt_Release(md);
    XmI_PolyFree(&deriv);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&ia);
        return st;
    }
    XmPolyOpaque c;
    st = XmI_PolyGcdInteger(&ia, &id, &c);
    XmI_PolyFree(&ia);
    XmI_PolyFree(&id);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmPolyOpaque w;
    XmPolyOpaque rem;
    st = XmI_PolyDivMod(a, &c, &w, &rem);
    /* ⚠ `c` **不能**在这里释放**：它还要在下面的迭代里当除数用
       （`XmI_PolyGcdInteger(&w, &c, &y)` 与 `XmI_PolyDivMod(&c, &y, …)`）
       ⇒ 提前释放 = use-after-free：释放后 `c.count` 归零 ⇒
       `gcd(w, c)` 恒返回 `w` ⇒ `w` 永不缩小 ⇒ **迭代不终止**（死循环）。
       `c` 的释放点在迭代内（`XmI_PolyFree(&c); c = cquot;`）与函数末尾。*/
    XmI_PolyFree(&rem);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&w);
        XmI_PolyFree(&c);
        return st;
    }
    XmI_Buffer<XmPolyOpaque> collected;
    auto releaseAll = [&collected]() {
        for (size_t i = 0; i < collected.Size(); ++i) {
            XmI_PolyFree(&collected[i]);
        }
    };
    /* 迭代：y = gcd(w, c)；z = w/y；w = y；c = c/y
       ⚠ 终止条件是「w 不是单位元 1」——常数 1 是**非零**多项式。 */
    while (!IsUnit(&w)) {
        XmPolyOpaque y;
        st = XmI_PolyGcdInteger(&w, &c, &y);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&w);
            XmI_PolyFree(&c);
            releaseAll();
            return st;
        }
        XmPolyOpaque quot;
        XmPolyOpaque rem2;
        st = XmI_PolyDivMod(&w, &y, &quot, &rem2);
        XmI_PolyFree(&rem2);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&w);
            XmI_PolyFree(&y);
            XmI_PolyFree(&c);
            releaseAll();
            return st;
        }
        st = collected.PushBack(quot);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&quot);
            XmI_PolyFree(&w);
            XmI_PolyFree(&y);
            XmI_PolyFree(&c);
            releaseAll();
            return st;
        }
        XmI_PolyFree(&w);
        w = y;
        XmPolyOpaque cquot;
        XmPolyOpaque crem;
        st = XmI_PolyDivMod(&c, &y, &cquot, &crem);
        XmI_PolyFree(&crem);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&w);
            XmI_PolyFree(&c);
            releaseAll();
            return st;
        }
        XmI_PolyFree(&c);
        c = cquot;
    }
    XmI_PolyFree(&w);
    /* 收尾：剩余的 c 是最后一个重数的因子之积（非单位元时才登记）*/
    if (!IsUnit(&c)) {
        st = collected.PushBack(c);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&c);
            releaseAll();
            return st;
        }
        c.nums = nullptr;
        c.dens = nullptr;
        c.count = 0;
        c.reserved = 0;
    }
    XmI_PolyFree(&c);
    const int32_t need = static_cast<int32_t>(collected.Size());
    if (cap == 0) {
        *count = need;
        releaseAll();
        return XM_OK;
    }
    if (cap < need) {
        *count = need;
        releaseAll();
        return XM_OVERFLOW;
    }
    /* 全部成功后才写调用方的数组（失败不留半成品）*/
    XmI_Buffer<XmPoly> handles;
    st = handles.Resize(static_cast<size_t>(need));
    if (!XM_SUCCEEDED(st)) {
        releaseAll();
        return st;
    }
    for (int32_t i = 0; i < need; ++i) {
        XmPoly handle = nullptr;
        st = XmI_PolyHandleNew(&collected[static_cast<size_t>(i)], &handle);
        if (!XM_SUCCEEDED(st)) {
            for (size_t j = 0; j < collected.Size(); ++j) {
                XmI_PolyFree(&collected[j]);
            }
            for (int32_t j = 0; j < i; ++j) {
                XmI_PolyHandleFree(handles[static_cast<size_t>(j)]);
            }
            return st;
        }
        handles[static_cast<size_t>(i)] = handle;
    }
    for (int32_t i = 0; i < need; ++i) {
        parts[i] = handles[static_cast<size_t>(i)];
    }
    *count = need;
    return XM_OK;
}

XmStatus XmNumberTheory_PolyRationalRoots(const XmPoly a, XmBigInt* nums, XmBigInt* dens, int32_t cap,
                                           int32_t* count)
{
    if ((a == nullptr) || (count == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (cap < 0) {
        return XM_BAD_PARAM;
    }
    /* 两段式房规：`cap == 0` 是**显式查询模式** ⇒ 缓冲可为 NULL（与
       `XmNumberTheory_Factor` 同款）；`cap > 0` 时缓冲必须给。*/
    if ((cap > 0) && ((nums == nullptr) || (dens == nullptr))) {
        return XM_BAD_PARAM;
    }
    if (a->count == 0) {
        return XM_DOMAIN; /* 零多项式：每个数都是根 ⇒ 无有限解 */
    }
    XmPolyOpaque ia;
    XmBigInt mult = nullptr;
    XmStatus st = XmI_PolyToInteger(a, &ia, &mult);
    (void)XmBigInt_Release(mult);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int32_t n = XmI_PolyDegree(&ia);
    if (n < 1) {
        XmI_PolyFree(&ia);
        *count = 0; /* 非零常数多项式：无根 */
        return XM_OK;
    }
    int64_t a0 = 0;
    int64_t an = 0;
    /* ⚠ 常数项可能为 0（多项式含根 0）⇒ 有理根定理的「p | 常数项」此时**不给出
       任何约束**（每个 p 都整除 0）⇒ 必须先把 x 的幂剥掉：设 x^m0 是最大的
       x 幂因子 ⇒ 0 是一个根（只报一次），其余根由 f/x^m0 决定。*/
    int32_t m0 = 0;
    while ((m0 < ia.count) && XmI_BigIsZero(ia.nums[m0])) {
        ++m0;
    }
    if (m0 >= ia.count) {
        XmI_PolyFree(&ia);
        *count = 0;
        return XM_OK; /* 防御：清分母后不应出现零多项式 */
    }
    st = XmBigInt_ToI64(ia.nums[m0], &a0);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&ia);
        return XM_UNSUPPORTED; /* 能力边界：常数项超出可枚举范围 */
    }
    st = XmBigInt_ToI64(ia.nums[n], &an);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&ia);
        return XM_UNSUPPORTED;
    }
    XmI_Buffer<int64_t> divA0;
    XmI_Buffer<int64_t> divAn;
    st = EnumerateDivisors((a0 < 0) ? -a0 : a0, &divA0);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&ia);
        return st;
    }
    st = EnumerateDivisors((an < 0) ? -an : an, &divAn);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&ia);
        return st;
    }
    XmI_Buffer<int64_t> rootNum;
    XmI_Buffer<int64_t> rootDen;
    /* 根 0（若多项式含 x 因子）先入列；它与枚举出的根不同源 ⇒ 不会重复。*/
    if (m0 > 0) {
        st = rootNum.PushBack(0);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&ia);
            return st;
        }
        st = rootDen.PushBack(1);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&ia);
            return st;
        }
    }
    for (size_t i = 0; i < divA0.Size(); ++i) {
        for (size_t j = 0; j < divAn.Size(); ++j) {
            for (int32_t sign = 0; sign < 2; ++sign) {
                const int64_t p = (sign == 0) ? divA0[i] : -divA0[i];
                const int64_t q = divAn[j];
                XmBigInt bp = nullptr;
                XmBigInt bq = nullptr;
                st = XmBigInt_FromI64(p, &bp);
                if (!XM_SUCCEEDED(st)) {
                    XmI_PolyFree(&ia);
                    return st;
                }
                st = XmBigInt_FromI64(q, &bq);
                if (!XM_SUCCEEDED(st)) {
                    (void)XmBigInt_Release(bp);
                    XmI_PolyFree(&ia);
                    return st;
                }
                /* 判根在**剥掉 x 因子后的**多项式上做（等价：p ≠ 0 ⇒ f(p/q)=0 ⟺ g(p/q)=0）*/
                const bool isRoot = IsRootAt(&ia.nums[m0], n - m0, bp, bq);
                (void)XmBigInt_Release(bp);
                (void)XmBigInt_Release(bq);
                if (!isRoot) {
                    continue;
                }
                /* 约分（既约分数的唯一表示：分母恒正、负号只落在分子上）*/
                int64_t rp = p;
                int64_t rq = q;
                int64_t x = (rp < 0) ? -rp : rp;
                int64_t y = rq;
                while (y != 0) {
                    const int64_t tmp = x % y;
                    x = y;
                    y = tmp;
                }
                const int64_t g = (x == 0) ? 1 : x;
                rp /= g;
                rq /= g;
                /* ⚠ 归一的是**分母**的符号（分母恒正 ⇒ 负号只允许落在分子上）；
                   早前这里写成"rp < 0 就把 rp 与 rq 同时取反"⇒ 分母会变负 ⇒
                   负根被写成 1/(-1)（与"分母恒正"的公共契约相悖）。*/
                if (rq < 0) {
                    rp = -rp;
                    rq = -rq;
                }
                bool dup = false;
                for (size_t k = 0; k < rootNum.Size(); ++k) {
                    if ((rootNum[k] == rp) && (rootDen[k] == rq)) {
                        dup = true;
                        break;
                    }
                }
                if (dup) {
                    continue;
                }
                st = rootNum.PushBack(rp);
                if (!XM_SUCCEEDED(st)) {
                    XmI_PolyFree(&ia);
                    return st;
                }
                st = rootDen.PushBack(rq);
                if (!XM_SUCCEEDED(st)) {
                    XmI_PolyFree(&ia);
                    return st;
                }
            }
        }
    }
    XmI_PolyFree(&ia);
    /* 按数值升序排序（插入排序；比较用欧几里得分数比较 ⇒ 全程整数、无溢出）*/
    for (size_t i = 1; i < rootNum.Size(); ++i) {
        const int64_t num = rootNum[i];
        const int64_t den = rootDen[i];
        size_t j = i;
        while ((j > 0u) && (CmpFrac(num, den, rootNum[j - 1u], rootDen[j - 1u]) < 0)) {
            rootNum[j] = rootNum[j - 1u];
            rootDen[j] = rootDen[j - 1u];
            --j;
        }
        rootNum[j] = num;
        rootDen[j] = den;
    }
    const int32_t need = static_cast<int32_t>(rootNum.Size());
    if (cap == 0) {
        *count = need;
        return XM_OK;
    }
    if (cap < need) {
        *count = need;
        return XM_OVERFLOW;
    }
    /* 全部成功后才写调用方的数组（失败不留半成品）*/
    XmI_Buffer<XmBigInt> numHandles;
    XmI_Buffer<XmBigInt> denHandles;
    st = numHandles.Resize(rootNum.Size());
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = denHandles.Resize(rootNum.Size());
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (size_t i = 0; i < rootNum.Size(); ++i) {
        st = XmBigInt_FromI64(rootNum[i], &numHandles[i]);
        if (!XM_SUCCEEDED(st)) {
            for (size_t j = 0; j < i; ++j) {
                (void)XmBigInt_Release(numHandles[j]);
                (void)XmBigInt_Release(denHandles[j]);
            }
            return st;
        }
        st = XmBigInt_FromI64(rootDen[i], &denHandles[i]);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(numHandles[i]);
            for (size_t j = 0; j < i; ++j) {
                (void)XmBigInt_Release(numHandles[j]);
                (void)XmBigInt_Release(denHandles[j]);
            }
            return st;
        }
    }
    for (size_t i = 0; i < rootNum.Size(); ++i) {
        nums[i] = numHandles[i];
        dens[i] = denHandles[i];
    }
    *count = need;
    return XM_OK;
}
