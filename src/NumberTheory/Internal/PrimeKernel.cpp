/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   PrimeKernel.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / internal（素性与分解核）
 *  职责:   强 Miller–Rabin（12 底数集）、Lucas 判据、BPSW 路径、Pollard rho
 *          （Brent 变体）、小素数试除，以及 64 位定点核
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 确定性底数集是「证明」而非「高置信」**：底数集 {2,3,5,7,11,13,17,19,
 *      23,29,31,37} 在 `n < 3317044064679887385961981` 内给出**证明性**判定
 *      （复合数必有见证底数）⇒ 该区间内 cert 可标 EXACT。阈值**以上**的概率
 *      路径给不出误差上界 ⇒ 只能标 UNVERIFIED（05 篇 §4.1 纪律 1–2）。
 *
 *      **R2 Pollard rho 的随机性被「种子化」压成确定性**：随机多项式与随机起点
 *      是 rho 的标准做法，但**随机源不可复现**会让同一输入的**耗时**不可复现
 *      （03 篇 §6 的可复现承诺虽针对结果，但"同一输入两次跑出不同耗时"同样是
 *      不可复现的副作用）⇒ 种子由 **n 派生**（SplitMix64），同一 n 的轨迹
 *      **逐次一致** ⇒ 结果与耗时都可复现，且**输出仍按升序排列**（纪律 5）。
 *
 *      **R3 rho 的迭代预算是硬上限，超限返回 XM_CONVERGENCE（由调用方映射）**：
 *      rho 找到最小质因子 p 的期望迭代数 ≈ √p（**期望值不是上界**）⇒ 必须设
 *      上限；超限**绝不**可以返回"这是素数"（素性是 MR/BPSW 的职责，纪律 3）。
 *
 *      **R4 分解核走 64 位定点路径**：05 篇 §4.5 的能力边界表写明「整数分解
 *      （>64 位）不支持 ⇒ XM_UNSUPPORTED」⇒ rho 与试除都按 uint64 实现
 *      （快且无分配），而**素性核**用内部任意精度实现（素性判定必须覆盖任何
 *      可表示的幅值）。
 *
 *      **R5 模乘的溢出安全**：`a·b` 在 uint64 内会溢出 ⇒ 有 128 位中间量时用
 *      `unsigned __int128`（GCC/Clang），否则退回**无溢出的移位—加法**路径；
 *      两条路径都**不依赖**"回绕 + 事后比较"（04 篇 §4.2 纪律 4 禁的静默错误）。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/types、core/status
 *  导出:   xm::numtheory 命名空间内的 XmI_MillerRabinBase / XmI_IsPrime* /
 *          XmI_LucasTest / XmI_SplitMix64 / XmI_MulModU64 / XmI_GcdU64 /
 *          XmI_PollardRhoU64 / XmI_TrialDivideSmallU64
 *  不变量: 失败路径不改写任何出参；rho 的迭代次数恒不超过 max_iter
 *  线程:   confined（无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L1 数论第一批切片：内部精确算术与数论核）
 *============================================================================*/
#include "NumberTheory/Internal/Types.hpp"

#include <cstddef>

namespace xm {
namespace numtheory {
namespace {

/// 确定性 Miller–Rabin 的底数集（前 12 个素数）
constexpr int32_t kXmIMrBases = 12;
constexpr uint64_t kXmIMrBase[kXmIMrBases] = {2u,  3u,  5u,  7u, 11u, 13u,
                                              17u, 19u, 23u, 29u, 31u, 37u};

/// Lucas 判据的 Selfridge 候选（绝对值取素数；**符号取成 D ≡ 1 (mod 4)**，
/// 以保证 Q = (1−D)/4 为整数）
constexpr int32_t kXmILucasCand = 30;
constexpr uint64_t kXmILucasAbs[kXmILucasCand] = {
    5u,  7u,  11u, 13u, 17u, 19u, 23u, 29u, 31u, 37u, 41u, 43u, 47u, 53u, 59u,
    61u, 67u, 71u, 73u, 79u, 83u, 89u, 97u, 101u, 103u, 107u, 109u, 113u, 127u,
    131u};

/// 无溢出的模加：(a + b) mod m（要求 a, b < m 且 m > 0）
uint64_t AddModU64(uint64_t a, uint64_t b, uint64_t m)
{
    /* a, b < m ⇒ a + b 可能越过 2^64 ⇒ 用"减 m 的补数"写法避免溢出 */
    return (a >= (m - b)) ? (a - (m - b)) : (a + b);
}

/// 2×2 矩阵（元素为任意精度整数，模 n 归约）
struct Mat2 {
    XmIBigInt a00;
    XmIBigInt a01;
    XmIBigInt a10;
    XmIBigInt a11;
};

/// 矩阵乘法（模 n）
XmStatus MatMul(const Mat2& x, const Mat2& y, const XmIBigInt& n, Mat2* out)
{
    XmIBigInt t0;
    XmIBigInt t1;
    XmIBigInt t2;
    XmIBigInt t3;
    XmIBigInt p0;
    XmIBigInt p1;
    XmStatus st = XmI_BigModMul(x.a00, y.a00, n, &t0);
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigModMul(x.a01, y.a10, n, &t1);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigAdd(t0, t1, &t0);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigModMul(x.a00, y.a01, n, &t2);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigModMul(x.a01, y.a11, n, &t3);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigAdd(t2, t3, &t2);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigModMul(x.a10, y.a00, n, &t1);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigModMul(x.a11, y.a10, n, &t3);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigAdd(t1, t3, &t1);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigModMul(x.a10, y.a01, n, &t2);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigModMul(x.a11, y.a11, n, &t3);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigAdd(t2, t3, &t2);
    }
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigCopyValue(t0, &out->a00);
    XmI_BigCopyValue(t2, &out->a01);
    XmI_BigCopyValue(t1, &out->a10);
    XmI_BigCopyValue(t3, &out->a11);
    return XM_OK;
}

/// 矩阵幂（base^exp mod n）；exp 为任意精度非负整数
XmStatus MatPow(const Mat2& base, const XmIBigInt& exp, const XmIBigInt& n, Mat2* out)
{
    Mat2 acc;
    XmStatus st = XmI_BigFromU64(1u, &acc.a00);
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigFromU64(0u, &acc.a01);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigFromU64(0u, &acc.a10);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigFromU64(1u, &acc.a11);
    }
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    Mat2 b;
    XmI_BigCopyValue(base.a00, &b.a00);
    XmI_BigCopyValue(base.a01, &b.a01);
    XmI_BigCopyValue(base.a10, &b.a10);
    XmI_BigCopyValue(base.a11, &b.a11);
    const int32_t bits = XmI_BigBitLength(exp);
    for (int32_t i = bits - 1; i >= 0; --i) {
        Mat2 sq;
        st = MatMul(acc, acc, n, &sq);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmI_BigCopyValue(sq.a00, &acc.a00);
        XmI_BigCopyValue(sq.a01, &acc.a01);
        XmI_BigCopyValue(sq.a10, &acc.a10);
        XmI_BigCopyValue(sq.a11, &acc.a11);
        const uint32_t idx = static_cast<uint32_t>(i);
        const uint32_t word = idx / 32u;
        const uint32_t off = idx % 32u;
        if (((exp.mag[static_cast<size_t>(word)] >> off) & 1u) != 0u) {
            Mat2 t;
            st = MatMul(acc, b, n, &t);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            XmI_BigCopyValue(t.a00, &acc.a00);
            XmI_BigCopyValue(t.a01, &acc.a01);
            XmI_BigCopyValue(t.a10, &acc.a10);
            XmI_BigCopyValue(t.a11, &acc.a11);
        }
    }
    XmI_BigCopyValue(acc.a00, &out->a00);
    XmI_BigCopyValue(acc.a01, &out->a01);
    XmI_BigCopyValue(acc.a10, &out->a10);
    XmI_BigCopyValue(acc.a11, &out->a11);
    return XM_OK;
}

/// 由 n-1 取出 d（奇部分）与 s（2 的幂次）：n-1 = d·2^s
XmStatus SplitNMinusOne(const XmIBigInt& n, XmIBigInt* d, int32_t* s)
{
    XmIBigInt one;
    XmStatus st = XmI_BigFromU64(1u, &one);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt nm1;
    st = XmI_BigSub(n, one, &nm1);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t count = 0;
    while (XmI_BigIsEven(nm1)) {
        XmIBigInt half;
        st = XmI_BigShr(nm1, 1u, &half);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        nm1 = half;
        ++count;
    }
    XmI_BigCopyValue(nm1, d);
    *s = count;
    return XM_OK;
}

} /* namespace */

/* ── 素性判据核 ───────────────────────────────────────────────────────────── */

XmStatus XmI_MillerRabinBase(const XmIBigInt& n, const XmIBigInt& d, int32_t s,
                              const XmIBigInt& a, int32_t* outcome)
{
    XmIBigInt amod;
    XmIBigInt q;
    XmIBigInt r;
    XmStatus st = XmI_BigDivMod(a, n, &q, &r);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigCopyValue(r, &amod);
    if (XmI_BigIsZero(amod)) {
        *outcome = kXmIMrSkip;
        return XM_OK;
    }
    XmIBigInt one;
    st = XmI_BigFromU64(1u, &one);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt nm1;
    st = XmI_BigSub(n, one, &nm1);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt x;
    st = XmI_BigModPow(amod, d, n, &x);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if ((XmI_BigCmp(x, one) == 0) || (XmI_BigCmp(x, nm1) == 0)) {
        *outcome = kXmIMrPass;
        return XM_OK;
    }
    for (int32_t i = 1; i < s; ++i) {
        XmIBigInt sq;
        st = XmI_BigModMul(x, x, n, &sq);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmI_BigCopyValue(sq, &x);
        if (XmI_BigCmp(x, nm1) == 0) {
            *outcome = kXmIMrPass;
            return XM_OK;
        }
        if (XmI_BigCmp(x, one) == 0) {
            /* x ≡ 1 但此前不是 n-1 ⇒ 后续平方恒为 1 ⇒ 该底数给出见证 */
            *outcome = kXmIMrFail;
            return XM_OK;
        }
    }
    *outcome = kXmIMrFail;
    return XM_OK;
}

XmStatus XmI_IsPrimeDeterministic(const XmIBigInt& n, int32_t* is_prime)
{
    XmIBigInt one;
    XmStatus st = XmI_BigFromU64(1u, &one);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt two;
    st = XmI_BigFromU64(2u, &two);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (XmI_BigCmp(n, two) < 0) {
        *is_prime = 0;
        return XM_OK;
    }
    if (XmI_BigCmp(n, two) == 0) {
        *is_prime = 1;
        return XM_OK;
    }
    if (XmI_BigIsEven(n)) {
        *is_prime = 0;
        return XM_OK;
    }
    /* 小素数预筛：既是加速也是"小合数"的快速判定 */
    for (int32_t i = 0; i < kXmIMrBases; ++i) {
        XmIBigInt p;
        st = XmI_BigFromU64(kXmIMrBase[i], &p);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        if (XmI_BigCmp(n, p) == 0) {
            *is_prime = 1;
            return XM_OK;
        }
        XmIBigInt q;
        XmIBigInt r;
        st = XmI_BigDivMod(n, p, &q, &r);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        if (XmI_BigIsZero(r)) {
            *is_prime = 0;
            return XM_OK;
        }
    }
    XmIBigInt d;
    int32_t s = 0;
    st = SplitNMinusOne(n, &d, &s);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < kXmIMrBases; ++i) {
        XmIBigInt a;
        int32_t outcome = kXmIMrSkip;
        st = XmI_BigFromU64(kXmIMrBase[i], &a);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        st = XmI_MillerRabinBase(n, d, s, a, &outcome);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        if (outcome == kXmIMrFail) {
            *is_prime = 0;
            return XM_OK;
        }
    }
    *is_prime = 1;
    return XM_OK;
}

bool XmI_LucasTest(const XmIBigInt& n)
{
    /* n 必须是奇数且 > 3（调用方保证） */
    XmIBigInt d;
    for (int32_t i = 0; i < kXmILucasCand; ++i) {
        const uint64_t p = kXmILucasAbs[i];
        XmIBigInt cand;
        if (XmI_BigFromU64(p, &cand) != XM_OK) {
            return false;
        }
        if ((p % 4u) != 1u) {
            cand.sign = -1;
        }
        if (XmI_BigJacobi(cand, n) != -1) {
            continue;
        }
        XmI_BigCopyValue(cand, &d);
        break;
    }
    if (d.sign == 0) {
        return false; /* 找不到 Jacobi = -1 的 D ⇒ 判为合数 */
    }
    /* P = 1、Q = (1 - D) / 4（D ≡ 1 mod 4 ⇒ 整除；用带符号的精确整除） */
    XmIBigInt one;
    if (XmI_BigFromU64(1u, &one) != XM_OK) {
        return false;
    }
    XmIBigInt numer;
    if (XmI_BigSub(one, d, &numer) != XM_OK) {
        return false;
    }
    XmIBigInt four;
    if (XmI_BigFromU64(4u, &four) != XM_OK) {
        return false;
    }
    XmIBigInt qq;
    XmIBigInt rem;
    if (XmI_BigDivMod(numer, four, &qq, &rem) != XM_OK) {
        return false;
    }
    if (!XmI_BigIsZero(rem)) {
        return false; /* D 不满足 D ≡ 1 (mod 4) ⇒ 判据不适用 */
    }
    /* Q 与 n 必须互素，否则 Lucas 判据退化 */
    XmIBigInt g;
    if (XmI_BigGcd(qq, n, &g) != XM_OK) {
        return false;
    }
    if (XmI_BigCmp(g, one) != 0) {
        return false;
    }
    /* M = [[P, -Q], [1, 0]] = [[1, -Q], [1, 0]]；M^(n+1) 的左下角 = U_{n+1} */
    Mat2 m;
    if ((XmI_BigFromU64(1u, &m.a00) != XM_OK) || (XmI_BigFromU64(0u, &m.a10) != XM_OK) ||
        (XmI_BigFromU64(0u, &m.a11) != XM_OK)) {
        return false;
    }
    {
        XmIBigInt negq;
        if (XmI_BigSub(XmIBigInt(), qq, &negq) != XM_OK) {
            return false;
        }
        XmIBigInt qmod;
        XmIBigInt qd;
        if (XmI_BigDivMod(negq, n, &qd, &qmod) != XM_OK) {
            return false;
        }
        XmI_BigCopyValue(qmod, &m.a01);
    }
    XmIBigInt nexp;
    if (XmI_BigAdd(n, one, &nexp) != XM_OK) {
        return false;
    }
    Mat2 r;
    if (MatPow(m, nexp, n, &r) != XM_OK) {
        return false;
    }
    return XmI_BigIsZero(r.a10);
}

XmStatus XmI_IsPrimeProbable(const XmIBigInt& n, int32_t* is_prime)
{
    XmIBigInt one;
    XmStatus st = XmI_BigFromU64(1u, &one);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt two;
    st = XmI_BigFromU64(2u, &two);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (XmI_BigCmp(n, two) < 0) {
        *is_prime = 0;
        return XM_OK;
    }
    if (XmI_BigCmp(n, two) == 0) {
        *is_prime = 1;
        return XM_OK;
    }
    if (XmI_BigIsEven(n)) {
        *is_prime = 0;
        return XM_OK;
    }
    XmIBigInt d;
    int32_t s = 0;
    st = SplitNMinusOne(n, &d, &s);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt a;
    int32_t outcome = kXmIMrSkip;
    st = XmI_BigFromU64(2u, &a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_MillerRabinBase(n, d, s, a, &outcome);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (outcome == kXmIMrFail) {
        *is_prime = 0;
        return XM_OK;
    }
    *is_prime = XmI_LucasTest(n) ? 1 : 0;
    return XM_OK;
}

/* ── 64 位定点核 ──────────────────────────────────────────────────────────── */

uint64_t XmI_SplitMix64(uint64_t* state)
{
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

uint64_t XmI_MulModU64(uint64_t a, uint64_t b, uint64_t m)
{
#if defined(__SIZEOF_INT128__)
    /* 用 `__uint128_t`（实现提供的**类型别名**）而不是 `__int128` **关键字**：
     * 后者会被 -Wpedantic 判红（本仓开了 -Wpedantic -Werror）⇒ 别名不触发。
     * 与本仓 L8 的 XmI_U128 同一手法（src/Stats/Internal/XmI_Prng.hpp）。 */
    const __uint128_t p = static_cast<__uint128_t>(a) * static_cast<__uint128_t>(b);
    return static_cast<uint64_t>(p % static_cast<__uint128_t>(m));
#else
    /* 移位—加法回退路径：全程无溢出（加法用 AddModU64 的补数写法） */
    uint64_t r = 0u;
    a %= m;
    while (b != 0u) {
        if ((b & 1u) != 0u) {
            r = AddModU64(r, a, m);
        }
        b >>= 1;
        a = AddModU64(a, a, m);
    }
    return r;
#endif
}

uint64_t XmI_GcdU64(uint64_t a, uint64_t b)
{
    while (b != 0u) {
        const uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

bool XmI_PollardRhoU64(uint64_t n, uint64_t seed, uint64_t max_iter, uint64_t* out)
{
    if ((n < 4u) || (max_iter == 0u)) {
        return false;
    }
    if ((n & 1u) == 0u) {
        *out = 2u;
        return true;
    }
    uint64_t state = seed;
    const uint64_t c = (XmI_SplitMix64(&state) % (n - 1u)) + 1u;
    uint64_t x = (XmI_SplitMix64(&state) % (n - 2u)) + 2u;
    uint64_t y = x;
    uint64_t g = 1u;
    uint64_t r = 1u;
    uint64_t q = 1u;
    uint64_t ys = x;
    uint64_t iter = 0u;
    const uint64_t batch = 128u;
    while (g == 1u) {
        x = y;
        for (uint64_t i = 0u; i < r; ++i) {
            y = AddModU64(XmI_MulModU64(y, y, n), c, n);
            ++iter;
            if (iter > max_iter) {
                return false;
            }
        }
        uint64_t k = 0u;
        while ((k < r) && (g == 1u)) {
            ys = y;
            const uint64_t lim = ((r - k) < batch) ? (r - k) : batch;
            for (uint64_t i = 0u; i < lim; ++i) {
                y = AddModU64(XmI_MulModU64(y, y, n), c, n);
                ++iter;
                if (iter > max_iter) {
                    return false;
                }
                const uint64_t diff = (x > y) ? (x - y) : (y - x);
                q = XmI_MulModU64(q, diff, n);
            }
            g = XmI_GcdU64(q, n);
            k += lim;
        }
        if (r > (max_iter / 2u)) {
            r = max_iter; /* 预算封顶：避免 r·2 溢出且不做无界增长 */
        } else {
            r *= 2u;
        }
    }
    if (g == n) {
        do {
            ys = AddModU64(XmI_MulModU64(ys, ys, n), c, n);
            ++iter;
            const uint64_t diff = (x > ys) ? (x - ys) : (ys - x);
            g = XmI_GcdU64(diff, n);
        } while ((g == 1u) && (iter <= max_iter));
    }
    if ((g <= 1u) || (g == n)) {
        return false;
    }
    *out = g;
    return true;
}

XmStatus XmI_TrialDivideSmallU64(uint64_t* n, uint32_t limit, XmI_Buffer<uint64_t>* factors,
                                 uint32_t* found)
{
    uint32_t count = 0u;
    if ((limit < 2u) || (n == nullptr) || (*n < 2u) || (factors == nullptr) || (found == nullptr)) {
        if (found != nullptr) {
            *found = 0u;
        }
        return XM_OK;
    }
    /* 素数筛（只到 limit，规模极小 ⇒ 直接用字节向量）
     * 为什么不用"试除 p 是否被更小的素数整除"来判素：那个写法会把 p=3 误判
     * （3 能被 3 整除）⇒ 筛是这里唯一不会漏也不会多的写法。 */
    XmI_Buffer<uint8_t> is_prime;
    XmStatus st = is_prime.Resize(static_cast<size_t>(limit) + 1u);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (uint32_t k = 2u; k <= limit; ++k) {
        is_prime[k] = 1u;
    }
    is_prime[0] = 0u;
    is_prime[1] = 0u;
    for (uint64_t p = 2u; p <= static_cast<uint64_t>(limit); ++p) {
        if (is_prime[static_cast<size_t>(p)] == 0u) {
            continue;
        }
        while (((*n) % p) == 0u) {
            st = factors->PushBack(p);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            *n /= p;
            ++count;
        }
        if (p <= (static_cast<uint64_t>(limit) / p)) {
            for (uint64_t k = p * p; k <= static_cast<uint64_t>(limit); k += p) {
                is_prime[static_cast<size_t>(k)] = 0u;
            }
        }
    }
    *found = count;
    return XM_OK;
}

} /* namespace numtheory */
} /* namespace xm */
