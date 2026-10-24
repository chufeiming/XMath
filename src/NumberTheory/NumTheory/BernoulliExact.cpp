/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BernoulliExact.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / numtheory（广义 Bernoulli 数与闭式）
 *  职责:   广义 Bernoulli 数 B_{n,χ}、实 Dirichlet L 的精确闭式值 L(1-n,χ)、
 *          ζ 的精确闭式值 ζ(1-n)（**不是** ζ/η/L 的数值求值）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本实现用的公式（写明适用前提，不静默换公式）**：对**实**字符 χ（模 f）
 *      与 **n ≥ 1**，
 *      `B_{n,χ} = f^(n-1) · Σ_{a=1}^{f} χ(a) · B_n(a/f)`（B_n(x) 为 **Bernoulli
 *      多项式**，B_1(x) = x - 1/2）⇒ 用 B_n(x) = Σ_{j=0}^{n} C(n,j)·B_j·x^(n-j)
 *      展开并交换求和次序得
 *      `B_{n,χ} = (1/f) · Σ_{j=0}^{n} C(n,j)·B_j·f^j·S_{n-j}`，
 *      其中 `S_k = Σ_{a=1}^{f} χ(a)·a^k`（**整数幂和**）。
 *      ⇒ 整条链路是「整数幂和 + 整数公共分母 + 末尾一次约分」，**全程零浮点**。
 *
 *      **R2 适用前提（三条，缺一公式即不成立）**：① χ 是**实**字符（取值
 *      ∈ {0,+1,-1}）；② **n ≥ 1**（n = 0 时公式含 1/n，落在闭式适用范围之外）；
 *      ③ f 是该字符的模数（取值表覆盖 1..f，未覆盖的项按 0 处理）。
 *      ⇒ 复字符 ⇒ `XM_UNSUPPORTED`（本层只支持实字符，05 篇 §4.4 纪律 18）。
 *
 *      **R3 B_1 约定的符号差是数学事实，不是实现 bug**：第一约定下 B_1 = -1/2，
 *      而公式里的 B_1(x) = x - 1/2 ⇒ 平凡字符（f = 1）下 B_{1,χ} = B_1(1) = **+1/2**
 *      ⇒ L(0, χ₀) = -B_{1,χ}/1 = **-1/2** = ζ(0) ✓（这正是 ζ(0) 取 -1/2 的来源，
 *      也是 ζ 的闭式在 n = 1 处必须**单独取 -1/2** 的原因，见公共头 R5）。
 *
 *      **R4 公共分母口径 ⇒ 精确一次约分**：各项 B_j 的分母取**最小公倍数** D 作公共
 *      分母 ⇒ 累加过程**只做整数乘加**（无中途 gcd）⇒ 末尾**一次** gcd 收尾 ⇒
 *      既避免逐步约分的反复大整数除法，也避免"分子分母错配"这类实现缺陷
 *      （第一批切片实测抓到的 D1 类缺陷的同款防线）。
 *
 *      **R5 能力边界必须显式**：下标上界（`XM_NUMBERTHEORY_CHAR_MAX_BERNULLI_INDEX`）、
 *      模数上界（`XM_NUMBERTHEORY_CHAR_MAX_CONDUCTOR`）与「结果装不进 `XmRational`」
 *      三者一律返回 `XM_UNSUPPORTED`（**能力边界**，不是"算坏了"）⇒ 计算量与输入
 *      规模**有界**，不会悄悄变慢。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/char、numtheory/internal/types（层内大整数与
 *          Bernoulli 主路径）、numtheory/numtheory（公共头）、arith/rational、
 *          core/status
 *  导出:   XmNumberTheory_GeneralizedBernoulli、XmNumberTheory_ZetaClosedForm、
 *          XmNumberTheory_DirichletLClosedForm
 *  不变量: 输出恒为**精确有理数**（分子分母互素、分母为正）；失败路径不改写任何
 *          出参；成功路径上出参是**新建**句柄（调用方负责释放）
 *  线程:   confined（输出句柄由调用方独占；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（L1 数论第三批切片：广义 Bernoulli 数与精确闭式值）
 *============================================================================*/
#include "NumberTheory/Internal/Char.hpp"

#include "NumberTheory/Internal/Types.hpp"

#include "XMath/Arith/Rational.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Bernoulli.h"
#include "XMath/NumberTheory/NumTheory.h"

#include <cstdint>

namespace {

using xm::numtheory::XmI_Buffer;
using xm::numtheory::XmI_BernoulliExact;
using xm::numtheory::XmI_BigAdd;
using xm::numtheory::XmI_BigCopyValue;
using xm::numtheory::XmI_BigDivMod;
using xm::numtheory::XmI_BigFromI64;
using xm::numtheory::XmI_BigFromU64;
using xm::numtheory::XmI_BigGcd;
using xm::numtheory::XmI_BigMul;
using xm::numtheory::XmI_BigPow;
using xm::numtheory::XmI_BigSub;
using xm::numtheory::XmI_BigToI64;
using xm::numtheory::XmIBigInt;

/// 需要的 Bernoulli 项数上限：{0, 1} ∪ {偶数 2..N}
constexpr int32_t kMaxBernoulliTerms = 2 + (XM_NUMBERTHEORY_CHAR_MAX_BERNULLI_INDEX / 2);

/// 一个 Bernoulli 数（分子 / 分母，**已约分**、分母为正）
struct BernoulliPair {
    xm::numtheory::XmIBigInt num; ///< 分子
    xm::numtheory::XmIBigInt den; ///< 分母（> 0）
};

/// 组合数 C(n, j)（n ≤ 64 ⇒ 精确装得进 int64；C(64,32) ≈ 1.83e18 < 2^63）
/// @param[in] n 上标
/// @param[in] j 下标（0 ≤ j ≤ n）
/// @return C(n, j)
int64_t Binomial(int32_t n, int32_t j)
{
    int64_t acc = 1;
    for (int32_t i = 0; i < j; ++i) {
        acc = (acc * static_cast<int64_t>(n - i)) / static_cast<int64_t>(i + 1);
    }
    return acc;
}

/// 把层内有理数（num / den，已约分、分母为正）发布成公共句柄
/// @param[in]  num 分子
/// @param[in]  den 分母（> 0）
/// @param[out] out 新建句柄（失败时不写）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_UNSUPPORTED 分子或分母装不进 64 位（`XmRational` 的幅值上限）⇒
///                  **能力边界**，不是算错。
/// @retval XM_OOM       内存分配失败。
XmStatus PublishRational(const XmIBigInt& num, const XmIBigInt& den, XmRational* out)
{
    int64_t num64 = 0;
    int64_t den64 = 0;
    if (!XM_SUCCEEDED(XmI_BigToI64(num, &num64))) {
        return XM_UNSUPPORTED;
    }
    if (!XM_SUCCEEDED(XmI_BigToI64(den, &den64))) {
        return XM_UNSUPPORTED;
    }
    return XmRational_FromInts(num64, den64, out);
}

/// 约分：num / den ⇒ num' / den'（分母恒正）
/// @param[in]  num 分子（可正可负）
/// @param[in]  den 分母（> 0）
/// @param[out] out_num 约分后的分子
/// @param[out] out_den 约分后的分母
/// @return XmStatus 成功返回 XM_OK。
XmStatus ReduceFraction(const XmIBigInt& num, const XmIBigInt& den, XmIBigInt* out_num,
                         XmIBigInt* out_den)
{
    XmIBigInt g;
    XmStatus st = XmI_BigGcd(num, den, &g);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt qn;
    XmIBigInt r;
    st = XmI_BigDivMod(num, g, &qn, &r);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt qd;
    st = XmI_BigDivMod(den, g, &qd, &r);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigCopyValue(qn, out_num);
    XmI_BigCopyValue(qd, out_den);
    return XM_OK;
}

/// 计算广义 Bernoulli 数 B_{n,χ}（层内精确有理，**未发布**）
/// @param[in]  n       下标（n ≥ 1）
/// @param[in]  c       字符（层内表示；real == 1）
/// @param[out] out_num 分子（已约分）
/// @param[out] out_den 分母（已约分、> 0）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_UNSUPPORTED 层内大整数触顶（容量边界）。
/// @retval XM_OOM       内存分配失败。
XmStatus ComputeGeneralizedBernoulli(int32_t n, const XmDirichletCharOpaque* c, XmIBigInt* out_num,
                                     XmIBigInt* out_den)
{
    const uint32_t f = c->conductor;
    const uint32_t count = c->count;

    /* ── 1) 需要的 Bernoulli 数 + 公共分母 D ───────────────────────────────── */
    int32_t js[kMaxBernoulliTerms];
    int32_t nj = 0;
    js[nj++] = 0;
    js[nj++] = 1;
    for (int32_t j = 2; j <= n; j += 2) {
        js[nj++] = j;
    }

    XmI_Buffer<BernoulliPair> terms;
    XmStatus st = terms.Resize(static_cast<size_t>(nj));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt dcommon;
    st = XmI_BigFromU64(1u, &dcommon);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < nj; ++i) {
        st = XmI_BernoulliExact(js[i], &terms[static_cast<size_t>(i)].num,
                                &terms[static_cast<size_t>(i)].den);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        /* D = lcm(D, den_i) = (D / gcd(D, den_i)) · den_i */
        XmIBigInt g;
        st = XmI_BigGcd(dcommon, terms[static_cast<size_t>(i)].den, &g);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt q;
        XmIBigInt r;
        st = XmI_BigDivMod(dcommon, g, &q, &r);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt t;
        st = XmI_BigMul(q, terms[static_cast<size_t>(i)].den, &t);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmI_BigCopyValue(t, &dcommon);
    }

    /* ── 2) 幂和 S_k = Σ_{a=1}^{f} χ(a)·a^k（整数；k = 0..n）─────────────── */
    XmI_Buffer<XmIBigInt> sums;
    st = sums.Resize(static_cast<size_t>(n) + 1u);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (uint32_t a = 1u; a <= f; ++a) {
        const int32_t v = ((a - 1u) < count) ? c->values[a - 1u] : 0;
        if (v == 0) {
            continue;
        }
        XmIBigInt abig;
        st = XmI_BigFromU64(static_cast<uint64_t>(a), &abig);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt p;
        st = XmI_BigFromU64(1u, &p);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        for (int32_t k = 0; k <= n; ++k) {
            XmIBigInt t;
            st = (v > 0) ? XmI_BigAdd(sums[static_cast<size_t>(k)], p, &t)
                         : XmI_BigSub(sums[static_cast<size_t>(k)], p, &t);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            XmI_BigCopyValue(t, &sums[static_cast<size_t>(k)]);
            if (k < n) {
                XmIBigInt q;
                st = XmI_BigMul(p, abig, &q);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
                XmI_BigCopyValue(q, &p);
            }
        }
    }

    /* ── 3) 累加 N = Σ_j C(n,j)·B_j·(D/den_j)·f^j·S_{n-j}（整数）─────────── */
    XmIBigInt nsum;
    st = XmI_BigFromU64(0u, &nsum);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt fbig;
    st = XmI_BigFromU64(static_cast<uint64_t>(f), &fbig);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < nj; ++i) {
        const int32_t j = js[i];
        XmIBigInt comb;
        st = XmI_BigFromI64(Binomial(n, j), &comb);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt ddiv;
        XmIBigInt drem;
        st = XmI_BigDivMod(dcommon, terms[static_cast<size_t>(i)].den, &ddiv, &drem);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt fpow;
        st = XmI_BigPow(fbig, static_cast<uint32_t>(j), &fpow);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt t1;
        st = XmI_BigMul(comb, terms[static_cast<size_t>(i)].num, &t1);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt t2;
        st = XmI_BigMul(t1, ddiv, &t2);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt t3;
        st = XmI_BigMul(t2, fpow, &t3);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt t4;
        st = XmI_BigMul(t3, sums[static_cast<size_t>(n - j)], &t4);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt acc;
        st = XmI_BigAdd(nsum, t4, &acc);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmI_BigCopyValue(acc, &nsum);
    }

    /* ── 4) B_{n,χ} = N / (D·f) ⇒ 约分 ───────────────────────────────────── */
    XmIBigInt denf;
    st = XmI_BigMul(dcommon, fbig, &denf);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return ReduceFraction(nsum, denf, out_num, out_den);
}

} /* namespace */

XmStatus XmNumberTheory_GeneralizedBernoulli(int32_t n, const XmDirichletChar chi,
                                              XmRational* out)
{
    if ((chi == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (n < 0) {
        return XM_BAD_PARAM;
    }
    if (n == 0) {
        return XM_DOMAIN;
    }
    if (chi->real == 0) {
        return XM_UNSUPPORTED;
    }
    if (n > XM_NUMBERTHEORY_CHAR_MAX_BERNULLI_INDEX) {
        return XM_UNSUPPORTED;
    }
    if (chi->conductor > XM_NUMBERTHEORY_CHAR_MAX_CONDUCTOR) {
        return XM_UNSUPPORTED;
    }
    XmIBigInt num;
    XmIBigInt den;
    const XmStatus st = ComputeGeneralizedBernoulli(n, chi, &num, &den);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return PublishRational(num, den, out);
}

XmStatus XmNumberTheory_DirichletLClosedForm(const XmDirichletChar chi, int32_t n, XmRational* out)
{
    if ((chi == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (n < 0) {
        return XM_BAD_PARAM;
    }
    if (n == 0) {
        return XM_DOMAIN;
    }
    if (chi->real == 0) {
        return XM_UNSUPPORTED;
    }
    if (n > XM_NUMBERTHEORY_CHAR_MAX_BERNULLI_INDEX) {
        return XM_UNSUPPORTED;
    }
    if (chi->conductor > XM_NUMBERTHEORY_CHAR_MAX_CONDUCTOR) {
        return XM_UNSUPPORTED;
    }
    XmIBigInt num;
    XmIBigInt den;
    XmStatus st = ComputeGeneralizedBernoulli(n, chi, &num, &den);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    /* L(1-n, χ) = -B_{n,χ} / n */
    XmIBigInt nbig;
    st = XmI_BigFromI64(static_cast<int64_t>(n), &nbig);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt den2;
    st = XmI_BigMul(den, nbig, &den2);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt nnum;
    st = XmI_BigSub(XmIBigInt(), num, &nnum); /* 0 - num = -num */
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt rnum;
    XmIBigInt rden;
    st = ReduceFraction(nnum, den2, &rnum, &rden);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return PublishRational(rnum, rden, out);
}

XmStatus XmNumberTheory_ZetaClosedForm(int32_t n, XmRational* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (n < 0) {
        return XM_BAD_PARAM;
    }
    if (n == 0) {
        return XM_DOMAIN; /* ζ(1) 是极点 */
    }
    if (n == 1) {
        /* ζ(0) = -1/2（**不是** -B_1/1 = +1/2：第一约定下 B_1 = -1/2 ⇒ 见公共头 R5）*/
        return XmRational_FromInts(-1LL, 2LL, out);
    }
    int32_t max_index = 0;
    XmStatus st = XmNumberTheory_BernoulliMaxIndex(&max_index);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (n > max_index) {
        return XM_UNSUPPORTED;
    }
    XmIBigInt bnum;
    XmIBigInt bden;
    st = xm::numtheory::XmI_BernoulliExact(n, &bnum, &bden);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    /* ζ(1-n) = -B_n / n */
    XmIBigInt nbig;
    st = XmI_BigFromI64(static_cast<int64_t>(n), &nbig);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt den2;
    st = XmI_BigMul(bden, nbig, &den2);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt nnum;
    st = XmI_BigSub(XmIBigInt(), bnum, &nnum);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt rnum;
    XmIBigInt rden;
    st = ReduceFraction(nnum, den2, &rnum, &rden);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return PublishRational(rnum, rden, out);
}
