/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BernoulliExact.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / bernoulli（Bernoulli 数原语）
 *  职责:   Bernoulli 数 B_n 的**精确有理**计算（主路径与第二条独立路径），
 *          以及公共入口 `XmNumberTheory_BernoulliNum` / `...MaxIndex`
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 主路径用「公共分母口径」的递推，全程只有整数运算**：生成函数恒等式
 *      `Σ_{k=0}^{n} C(n+1,k) B_k = 0`（n >= 1）给出
 *      `B_n = -(1/(n+1)) Σ_{k=0}^{n-1} C(n+1,k) B_k`。
 *      若逐个维护「各自约分后的分母」，每次相加都要做一次 gcd；而用**公共分母
 *      D**（口径 `(n+1)!`，**不约分**）则整个递推**只有整数加/乘**，最后**一次**
 *      gcd 收尾 ⇒ 既快又少出错面。公共分母的口径代价是中间量位数变大
 *      （n = 34 时 D = 35! ≈ 2^133 位），但本层的内部整数是任意精度 ⇒ 代价可接受。
 *
 *      **R2 第二条路径必须与主路径「结构独立」**：主路径是**二项式递推**，
 *      第二条路径是**组合三角形**（Entringer 三角给出切线数 T_{2m-1}）+
 *      **切线数–Bernoulli 恒等式** `B_{2m} = (-1)^{m-1}·2m·T_{2m-1} /
 *      (2^{2m}·(2^{2m}-1))`。两者不共用任何中间结构 ⇒ 互校才有意义。
 *      ⚠ 但两条路径**共用内部整数基底** ⇒ 基底出错会让两条路径**同时**错 ⇒
 *      基底另有独立自检（`XmI_BigSelfCheck`），这是 A-043 教训的直接落点。
 *
 *      **R3 B_1 的约定写死在代码里，且两处一致**：第一约定（由 `x/(e^x-1)` 生成）
 *      给出 `B_1 = -1/2`；两处路径都从同一个常量出发 ⇒ 不存在"主路径用第一
 *      约定、交叉路径用第二约定"这种**最容易被忽略**的静默分歧。
 *
 *      **R4 能力边界是「公共表示装得下」，且可预知**：公共面用 `XmRational`
 *      （其分子/分母上限**恒为 64 位**——与 `XmBigInt` 的幅值上限（由
 *      `XmBigInt_MaxBits` 报告）是**两个不同的上限**，不可混写）⇒ B_n 的**约分后**
 *      分子/分母必须装得下。
 *      装不下 ⇒ `XM_UNSUPPORTED`（表示能力边界，**不是**"算错了"），且该边界
 *      由 `XmNumberTheory_BernoulliMaxIndex` **显式查询**给出。
 *
 *      **R5 失败不写出参**：`XM_BAD_PARAM`（n < 0 / out 为空）与
 *      `XM_UNSUPPORTED`（内部越界或公共表示装不下）都**不写** out。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/types、numtheory/bernoulli（公共头）、
 *          arith/rational、core/status
 *  导出:   XmNumberTheory_BernoulliNum、XmNumberTheory_BernoulliMaxIndex、
 *          xm::numtheory::XmI_BernoulliExact、XmI_BernoulliViaTangent
 *  不变量: 返回值恒满足 gcd(|num|, den) == 1 且 den > 0；B_1 = -1/2；
 *          B_{2k+1} = 0（k >= 1）；失败路径不改写出参
 *  线程:   confined（无全局可变状态；输出句柄由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L1 数论第一批切片：Bernoulli 数原语，D-30 归位点）
 *============================================================================*/
#include "NumberTheory/Internal/Types.hpp"

#include "XMath/Arith/Rational.h"
#include "XMath/NumberTheory/Bernoulli.h"

#include <cstddef>

namespace xm {
namespace numtheory {
namespace {

/// 把 (num, den) 约分，并令分母为正（不改变数值）
XmStatus ReduceFraction(XmIBigInt num, XmIBigInt den, XmIBigInt* out_num, XmIBigInt* out_den)
{
    if (den.sign <= 0) {
        return XM_DOMAIN;
    }
    XmIBigInt g;
    XmStatus st = XmI_BigGcd(num, den, &g);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (XmI_BigIsZero(g)) {
        /* 分子为 0 ⇒ 分数为 0 ⇒ 规范形 0/1 */
        const XmStatus st2 = XmI_BigFromU64(1u, out_den);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
        out_num->sign = 0;
        out_num->len = 0u;
        return XM_OK;
    }
    /* ⚠ **两次除法必须用四组独立变量**：分子与分母各要「商 + 余数」，
     * 复用同一对变量会让第二次除法覆盖第一次的商 ⇒ 分子分母被写反。
     * （这是本轮实测抓到的真缺陷：B_2 曾被打印成 6/0。） */
    XmIBigInt num_q;
    XmIBigInt num_r;
    st = XmI_BigDivMod(num, g, &num_q, &num_r);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (!XmI_BigIsZero(num_r)) {
        return XM_NUMERIC; /* g 不整除分子 ⇒ gcd 不变量被破坏 */
    }
    XmIBigInt den_q;
    XmIBigInt den_r;
    st = XmI_BigDivMod(den, g, &den_q, &den_r);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (!XmI_BigIsZero(den_r)) {
        return XM_NUMERIC;
    }
    XmI_BigCopyValue(num_q, out_num);
    XmI_BigCopyValue(den_q, out_den);
    return XM_OK;
}
/// **递推的一步**：把序列从 B_0..B_{m-1} 推进到 B_0..B_m
/// @param[in,out] nums   分子序列（未约分口径；元素 [0..m-1] 已是 B_0..B_{m-1}）
/// @param[in,out] common 公共分母（未约分口径；口径为 (m+1)!）
/// @note 递推式（生成函数恒等式 `Σ_{k=0}^{m} C(m+1,k) B_k = 0`）：
///       `S = Σ_{k=0}^{m-1} C(m+1,k)·N[k]`、`B_m = -S / ((m+1)·D)`；
///       新公共分母 `D' = (m+1)·D`，旧分子整体乘 `(m+1)`，新分子 `N[m] = -S`。
XmStatus BernoulliStep(XmI_Buffer<XmIBigInt>* nums, XmIBigInt* common, int32_t m)
{
    /* 二项式系数用**连乘递推**（C(m+1,k+1) = C(m+1,k)·(m+1-k)/(k+1)）⇒ 每步
     * O(m) 次大整数乘/除，而不是每个 k 重算一遍（O(m²)） */
    XmIBigInt sum;
    XmStatus st = XmI_BigFromU64(0u, &sum);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt comb;
    st = XmI_BigFromU64(1u, &comb);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t k = 0; k < m; ++k) {
        XmIBigInt term;
        st = XmI_BigMul(comb, (*nums)[static_cast<size_t>(k)], &term);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt t2;
        st = XmI_BigAdd(sum, term, &t2);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmI_BigCopyValue(t2, &sum);
        if (k + 1 < m) {
            XmIBigInt num;
            st = XmI_BigFromU64(static_cast<uint64_t>(m) + 1u - static_cast<uint64_t>(k), &num);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            XmIBigInt prod;
            st = XmI_BigMul(comb, num, &prod);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            XmIBigInt den;
            st = XmI_BigFromU64(static_cast<uint64_t>(k) + 1u, &den);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            XmIBigInt q;
            XmIBigInt r;
            st = XmI_BigDivMod(prod, den, &q, &r);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            if (!XmI_BigIsZero(r)) {
                return XM_NUMERIC; /* 整除失败 ⇒ 内部不变量被破坏 */
            }
            XmI_BigCopyValue(q, &comb);
        }
    }
    XmIBigInt scale;
    st = XmI_BigFromU64(static_cast<uint64_t>(m) + 1u, &scale);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t k = 0; k < m; ++k) {
        XmIBigInt t2;
        st = XmI_BigMul((*nums)[static_cast<size_t>(k)], scale, &t2);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmI_BigCopyValue(t2, &(*nums)[static_cast<size_t>(k)]);
    }
    XmIBigInt negsum;
    st = XmI_BigSub(XmIBigInt(), sum, &negsum);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigCopyValue(negsum, &(*nums)[static_cast<size_t>(m)]);
    XmIBigInt newcommon;
    st = XmI_BigMul(*common, scale, &newcommon);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigCopyValue(newcommon, common);
    return XM_OK;
}

} /* namespace */

XmStatus XmI_BernoulliExact(int32_t n, XmIBigInt* num, XmIBigInt* den)
{
    if (n < 0) {
        return XM_BAD_PARAM;
    }
    if (n == 0) {
        const XmStatus st = XmI_BigFromU64(1u, num);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        const XmStatus st2 = XmI_BigFromU64(1u, den);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
        return XM_OK;
    }
    if (n == 1) {
        /* 第一约定：B_1 = -1/2 */
        const XmStatus st = XmI_BigFromI64(-1LL, num);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        const XmStatus st2 = XmI_BigFromU64(2u, den);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
        return XM_OK;
    }
    if ((n % 2) == 1) {
        /* B_{2k+1} = 0（k >= 1） */
        const XmStatus st = XmI_BigFromU64(0u, num);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        const XmStatus st2 = XmI_BigFromU64(1u, den);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
        return XM_OK;
    }

    /* ── 主路径：公共分母口径的递推 ───────────────────────────────────────── */
    /* D = 公共分母（口径 (n+1)!，不约分）；N[k] = B_k 在该口径下的分子 */
    XmI_Buffer<XmIBigInt> numers;
    XmStatus st = numers.Resize(static_cast<size_t>(n) + 1u);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt common;
    st = XmI_BigFromU64(1u, &common);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_BigFromU64(1u, &numers[0]);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t m = 1; m <= n; ++m) {
        st = BernoulliStep(&numers, &common, m);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
    }
    return ReduceFraction(numers[static_cast<size_t>(n)], common, num, den);
}

XmStatus XmI_BernoulliMaxFittingIndex(int32_t* max_index)
{
    /* 单趟递推：从 B_0 起逐个检查"约分后能否装进 64 位"，遇到第一个装不下的
     * 就停 ⇒ 上界是**连续前缀**（承诺 B_0..B_max 全部可精确表示）。 */
    if (max_index == nullptr) {
        return XM_BAD_PARAM;
    }
    constexpr int32_t kScanCap = 512; /* 扫描上限：防止实现有 bug 时无限膨胀 */
    XmI_Buffer<XmIBigInt> nums;
    XmStatus st = nums.Resize(1u);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt common;
    st = XmI_BigFromU64(1u, &common);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_BigFromU64(1u, &nums[0]);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t last = 0;
    for (int32_t m = 1; m <= kScanCap; ++m) {
        /* 序列按需增长（懒分配）⇒ 扫描实际停在"装不进 64 位"处时只付已用那么多 */
        st = nums.Resize(static_cast<size_t>(m) + 1u);
        if (!XM_SUCCEEDED(st)) {
            /* ⚠ **分配失败必须上报**，**不可**当成"扫描到此为止"⇒ 否则公共入口
             * 会把"内存不足"伪装成"能力上界 = 0"（22 篇 §3.1 的失败语义）。 */
            return st;
        }
        if (BernoulliStep(&nums, &common, m) != XM_OK) {
            break; /* 内部能力边界（尾数上限）⇒ 前缀到此为止 */
        }
        XmIBigInt num;
        XmIBigInt den;
        if (ReduceFraction(nums[static_cast<size_t>(m)], common, &num, &den) != XM_OK) {
            break;
        }
        int64_t num64 = 0;
        int64_t den64 = 0;
        if (XmI_BigToI64(num, &num64) != XM_OK) {
            break;
        }
        if (XmI_BigToI64(den, &den64) != XM_OK) {
            break;
        }
        last = m;
    }
    *max_index = last;
    return XM_OK;
}

XmStatus XmI_BernoulliViaTangent(int32_t n, XmIBigInt* num, XmIBigInt* den)
{
    if (n < 0) {
        return XM_BAD_PARAM;
    }
    if (n == 0) {
        const XmStatus st = XmI_BigFromU64(1u, num);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        const XmStatus st2 = XmI_BigFromU64(1u, den);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
        return XM_OK;
    }
    if (n == 1) {
        const XmStatus st = XmI_BigFromI64(-1LL, num);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        const XmStatus st2 = XmI_BigFromU64(2u, den);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
        return XM_OK;
    }
    if ((n % 2) == 1) {
        const XmStatus st = XmI_BigFromU64(0u, num);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        const XmStatus st2 = XmI_BigFromU64(1u, den);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
        return XM_OK;
    }

    /* ── Entringer 三角：E(0,0)=1；E(n,0)=0 (n>=1)；E(n,k)=E(n,k-1)+E(n-1,n-k) ── */
    const int32_t last = n - 1; /* 需要 T_{n-1}（n = 2m ⇒ n-1 = 2m-1） */
    XmI_Buffer<XmIBigInt> row;
    XmStatus st = row.Resize(1u);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    row[0].sign = 1;
    row[0].mag[0] = 1u;
    row[0].len = 1u;
    XmIBigInt tangent; /* T_last */
    for (int32_t r = 1; r <= last; ++r) {
        XmI_Buffer<XmIBigInt> next;
        st = next.Resize(static_cast<size_t>(r) + 1u);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        next[0].sign = 0;
        next[0].len = 0u;
        for (int32_t k = 1; k <= r; ++k) {
            XmIBigInt sum;
            st = XmI_BigAdd(next[static_cast<size_t>(k - 1)], row[static_cast<size_t>(r - k)], &sum);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            XmI_BigCopyValue(sum, &next[static_cast<size_t>(k)]);
        }
        row.Swap(next);
        XmI_BigCopyValue(row[static_cast<size_t>(r)], &tangent);
    }

    /* B_{2m} = (-1)^{m-1} · 2m · T_{2m-1} / (2^{2m} · (2^{2m}-1)) */
    const int32_t m = n / 2;
    XmIBigInt two_m;
    st = XmI_BigFromU64(static_cast<uint64_t>(n), &two_m);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt numer;
    st = XmI_BigMul(two_m, tangent, &numer);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if ((m % 2) == 0) {
        /* (-1)^{m-1} = -1（m 为偶数） */
        XmIBigInt neg;
        st = XmI_BigSub(XmIBigInt(), numer, &neg);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmI_BigCopyValue(neg, &numer);
    }
    XmIBigInt p;
    st = XmI_BigFromU64(2u, &p);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt pow2n;
    st = XmI_BigPow(p, static_cast<uint32_t>(n), &pow2n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt one;
    st = XmI_BigFromU64(1u, &one);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt pow2n_m1;
    st = XmI_BigSub(pow2n, one, &pow2n_m1);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt denom;
    st = XmI_BigMul(pow2n, pow2n_m1, &denom);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return ReduceFraction(numer, denom, num, den);
}

} /* namespace numtheory */
} /* namespace xm */

/* ── 公共入口 ─────────────────────────────────────────────────────────────── */

XmStatus XmNumberTheory_BernoulliNum(int32_t n, XmRational* out)
{
    if ((n < 0) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    xm::numtheory::XmIBigInt num;
    xm::numtheory::XmIBigInt den;
    const XmStatus st = xm::numtheory::XmI_BernoulliExact(n, &num, &den);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int64_t num64 = 0;
    int64_t den64 = 0;
    const XmStatus st2 = xm::numtheory::XmI_BigToI64(num, &num64);
    if (!XM_SUCCEEDED(st2)) {
        return XM_UNSUPPORTED; /* 公共表示装不下 ⇒ 表示能力边界 */
    }
    const XmStatus st3 = xm::numtheory::XmI_BigToI64(den, &den64);
    if (!XM_SUCCEEDED(st3)) {
        return XM_UNSUPPORTED;
    }
    return XmRational_FromInts(num64, den64, out);
}

XmStatus XmNumberTheory_BernoulliMaxIndex(int32_t* max_index)
{
    if (max_index == nullptr) {
        return XM_BAD_PARAM;
    }
    return xm::numtheory::XmI_BernoulliMaxFittingIndex(max_index);
}
