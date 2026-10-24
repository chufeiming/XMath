/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SpecialRefDirichletL.cpp
 *  模块:   tests/Unit/Special/Reference（O1 强 oracle：MPFR 参照实现）
 *  职责:   实 Dirichlet L 函数的独立高精度参照实现（256 位）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 参照的路径（与被测不同源）**：见 SpecialRefDirichletL.h 的 R2 ——
 *      本文件用**标准 Hurwitz 口径**的 Euler–Maclaurin 算 `ζ(s, a)`，
 *      `L(s,χ) = p^{−s}·Σ_{r=1}^{p} χ(r)·ζ(s, r/p)`；被测侧走**步长 p 口径**
 *      ⇒ 索引约定不同 ⇒ 错位会被抓住。
 *
 *      **R2 主字符走 `mpfr_zeta` 闭式**（见头文件 R3）⇒ 与 EM 链互校。
 *
 *      **R3 Bernoulli 数在 256 位上现算**：`B_m = −(1/(m+1))·Σ_{k<m} C(m+1,k)·B_k`
 *      （第一约定 `B_1 = −1/2`，与库内 `XM_BERNOULLI_B1_NUM` 一致）⇒ 参照侧
 *      **不抄任何双精度的系数表**（抄表会把双精度的舍入带进参照）。
 *
 *      **R4 工作精度与项数**：256 位；主和 120 项 + 40 层修正项 ⇒ 截断余项
 *      ~ (2πY)^{−80} ≲ 1e−100 ⇒ **远低于 2^−256 ≈ 1e−77** ⇒ 参照自身的
 *      噪声不会淹没被测误差。
 *------------------------------------------------------------------------------
 *  依赖:   SpecialRefDirichletL.h、<mpfr.h>
 *  导出:   XmRefDirichletL、XmRefDirichletLPrincipal、XmRefDirichletLDecimal、
 *          XmRefDirichletLSelfCheckMaxRelDiff
 *  不变量: 参照值恒为正确舍入到 double 的值；失败时不写出参
 *  线程:   每次调用独立取用的 MPFR 变量（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（L7：Dirichlet L 的 f64 数值入口的 O1 参照）
 *      2026-10-24  rev2  抽出 `ComputeL256` 共用内核 + 增 `XmRefDirichletLDecimal`
 *                        （256 位 → 十进制展开，供黄金字面量逐位复现）
 *============================================================================*/

#include "SpecialRefDirichletL.h"

#include <mpfr.h>

#include <cmath>
#include <cstddef>

namespace {

/// 参照的工作精度（位）
constexpr int kRefPrec = 256;

/// 主和项数
constexpr int kRefTerms = 120;

/// 修正项层数
constexpr int kRefCorrections = 40;

/// Bernoulli 系数表 `B_{2k}/(2k)!`（下标 k = 0..kRefCorrections）
/// @note 用 `mpfr_t` 数组持有（**不用 double 表**：抄双精度的表会把双精度的
///       舍入带进参照 ⇒ 参照就不再独立）。
struct BernoulliCoef
{
    mpfr_t v[kRefCorrections + 1];

    BernoulliCoef()
    {
        for (int k = 0; k <= kRefCorrections; ++k) {
            mpfr_init2(v[k], kRefPrec);
            mpfr_set_zero(v[k], 0);
        }
        Compute();
    }

    ~BernoulliCoef()
    {
        for (int k = 0; k <= kRefCorrections; ++k) {
            mpfr_clear(v[k]);
        }
    }

    BernoulliCoef(const BernoulliCoef&) = delete;
    BernoulliCoef& operator=(const BernoulliCoef&) = delete;

    /// 现算 `B_0..B_{2K}`，再折成 `B_{2k}/(2k)!`
    void Compute()
    {
        const int maxIndex = 2 * kRefCorrections;
        mpfr_t b[2 * kRefCorrections + 1];
        mpfr_t sum;
        mpfr_t binom;
        mpfr_t tmp;
        mpfr_inits2(kRefPrec, sum, binom, tmp, nullptr);
        for (int m = 0; m <= maxIndex; ++m) {
            mpfr_init2(b[m], kRefPrec);
            mpfr_set_zero(b[m], 0);
        }
        /* B_0 = 1；B_1 = −1/2（第一约定，与库内一致） */
        mpfr_set_ui(b[0], 1u, MPFR_RNDN);
        if (maxIndex >= 1) {
            mpfr_set_d(b[1], -0.5, MPFR_RNDN);
        }
        for (int m = 2; m <= maxIndex; ++m) {
            mpfr_set_zero(sum, 0);
            /* MPFR **没有**二项式函数（实测 `mpfr.h` 内无 `bin` 族符号）⇒
               用递推 `C(n,k+1) = C(n,k)·(n−k)/(k+1)` 逐个现算 */
            mpfr_set_ui(binom, 1u, MPFR_RNDN); /* C(m+1, 0) */
            for (int k = 0; k <= m - 1; ++k) {
                mpfr_mul(tmp, binom, b[k], MPFR_RNDN);
                mpfr_add(sum, sum, tmp, MPFR_RNDN);
                mpfr_mul_ui(tmp, binom, static_cast<unsigned long>(m + 1 - k), MPFR_RNDN);
                mpfr_div_ui(tmp, tmp, static_cast<unsigned long>(k + 1), MPFR_RNDN);
                mpfr_set(binom, tmp, MPFR_RNDN);
            }
            mpfr_div_ui(tmp, sum, static_cast<unsigned long>(m + 1), MPFR_RNDN);
            mpfr_neg(b[m], tmp, MPFR_RNDN);
        }
        /* 折成 B_{2k}/(2k)! */
        for (int k = 0; k <= kRefCorrections; ++k) {
            mpfr_t fac;
            mpfr_init2(fac, kRefPrec);
            mpfr_fac_ui(fac, static_cast<unsigned long>(2 * k), MPFR_RNDN);
            if (k == 0) {
                mpfr_set(v[0], b[0], MPFR_RNDN);
            } else {
                mpfr_div(v[k], b[2 * k], fac, MPFR_RNDN);
            }
            mpfr_clear(fac);
        }
        for (int m = 0; m <= maxIndex; ++m) {
            mpfr_clear(b[m]);
        }
        mpfr_clears(sum, binom, tmp, nullptr);
    }
};

/// Bernoulli 系数表（**函数内静态**：一次算好，全程只读 ⇒ 无共享可变状态**）
/// @note 用函数内静态而非全局变量：避免"静态全局可变状态"（AGENTS.md 禁项）。
const BernoulliCoef& Coef()
{
    static const BernoulliCoef kCoef;
    return kCoef;
}

/// Hurwitz ζ(s, a) 的 Euler–Maclaurin 值（**标准 Hurwitz 口径**，256 位）
/// @param[out] out ζ(s, a)
/// @param[in]  s   自变量（s ≠ 1）
/// @param[in]  a   偏移（0 < a ≤ 1）
/// @return 是否成功
bool HurwitzEm(mpfr_t out, const mpfr_t s, const mpfr_t a)
{
    const BernoulliCoef& coef = Coef();
    mpfr_t sum;
    mpfr_t term;
    mpfr_t tmp;
    mpfr_t x;
    mpfr_t y;
    mpfr_t rising;
    mpfr_t npow;
    mpfr_inits2(kRefPrec, sum, term, tmp, x, y, rising, npow, nullptr);
    mpfr_set_zero(sum, 0);

    /* 主和：k = 0..N−1，(k+a)^{−s} */
    for (int k = 0; k < kRefTerms; ++k) {
        mpfr_set_si(x, static_cast<long>(k), MPFR_RNDN);
        mpfr_add(x, x, a, MPFR_RNDN);
        mpfr_neg(tmp, s, MPFR_RNDN);
        mpfr_pow(term, x, tmp, MPFR_RNDN); /* x^{−s} */
        mpfr_add(sum, sum, term, MPFR_RNDN);
    }

    /* 尾和（k = N..∞）：标准 Hurwitz 口径的参数是 `N + a` */
    mpfr_set_si(y, static_cast<long>(kRefTerms), MPFR_RNDN);
    mpfr_add(y, y, a, MPFR_RNDN);

    /* (N+a)^{1−s}/(s−1) */
    mpfr_ui_sub(tmp, 1u, s, MPFR_RNDN);
    mpfr_pow(term, y, tmp, MPFR_RNDN);
    mpfr_sub_d(tmp, s, 1.0, MPFR_RNDN);
    mpfr_div(term, term, tmp, MPFR_RNDN);
    mpfr_add(sum, sum, term, MPFR_RNDN);

    /* ½·(N+a)^{−s} */
    mpfr_neg(tmp, s, MPFR_RNDN);
    mpfr_pow(term, y, tmp, MPFR_RNDN);
    mpfr_div_2ui(term, term, 1, MPFR_RNDN);
    mpfr_add(sum, sum, term, MPFR_RNDN);

    /* 修正项：Σ_k [B_{2k}/(2k)!]·(s)_{2k−1}·(N+a)^{1−s−2k} */
    mpfr_ui_sub(tmp, 1u, s, MPFR_RNDN);
    mpfr_pow(npow, y, tmp, MPFR_RNDN);
    mpfr_set_ui(rising, 1u, MPFR_RNDN);
    for (int m = 1; m <= (2 * kRefCorrections) - 1; ++m) {
        mpfr_add_ui(tmp, s, static_cast<unsigned long>(m - 1), MPFR_RNDN);
        mpfr_mul(rising, rising, tmp, MPFR_RNDN);
        if ((m % 2) == 1) {
            mpfr_mul(tmp, y, y, MPFR_RNDN);
            mpfr_div(npow, npow, tmp, MPFR_RNDN);
            const int k = (m + 1) / 2;
            mpfr_mul(term, coef.v[k], rising, MPFR_RNDN);
            mpfr_mul(term, term, npow, MPFR_RNDN);
            mpfr_add(sum, sum, term, MPFR_RNDN);
        }
    }

    mpfr_set(out, sum, MPFR_RNDN);
    mpfr_clears(sum, term, tmp, x, y, rising, npow, nullptr);
    return true;
}

/// 取 χ(n)（按 `XmRefDirichletCharTable` 的语义）
/// @param[in] table 字符表
/// @param[in] n     自变量（≥ 1）
/// @return χ(n)
int32_t CharAt(const XmRefDirichletCharTable* table, int64_t n)
{
    const uint32_t f = table->conductor;
    if (f == 0u) {
        return 0;
    }
    const uint64_t idx = static_cast<uint64_t>(n - 1) % static_cast<uint64_t>(f);
    if (idx >= static_cast<uint64_t>(table->count)) {
        return 0;
    }
    return table->values[idx];
}

/// 分解模数 f 的**不同素因子**（用于主字符闭式）
/// @param[in]  f    模数
/// @param[out] out  素因子数组（容量 ≥ 16）
/// @return 素因子个数（可能超过 16 ⇒ 写数组时截断）
int DistinctPrimes(uint32_t f, uint32_t* out)
{
    int n = 0;
    uint32_t m = f;
    for (uint32_t p = 2u; (p * p) <= m; ++p) {
        if ((m % p) == 0u) {
            if (n < 16) {
                out[n] = p;
            }
            ++n;
            while ((m % p) == 0u) {
                m /= p;
            }
        }
    }
    if (m > 1u) {
        if (n < 16) {
            out[n] = m;
        }
        ++n;
    }
    return n;
}

/// 主字符的取值表（`χ(n) = 1` 当 `gcd(n,f) = 1`）
/// @param[in]  f      模数（≤ 8）
/// @param[out] values 取值表（长度 = f）
void PrincipalValues(uint32_t f, int32_t* values)
{
    for (uint32_t i = 0u; i < f; ++i) {
        uint32_t a = i + 1u;
        uint32_t b = f;
        while (b != 0u) {
            const uint32_t t = a % b;
            a = b;
            b = t;
        }
        values[i] = (a == 1u) ? 1 : 0;
    }
}

} /* namespace */

namespace {

/// 计算 `L(s, χ)` 的 256 位值（**共用内核**：双精度入口与十进制展开入口都走它）
/// @param[out] out  结果（256 位）
/// @param[in]  table 字符表
/// @param[in]  s    自变量（256 位）
/// @return 是否成功
bool ComputeL256(mpfr_t out, const XmRefDirichletCharTable* table, const mpfr_t s)
{
    mpfr_t a;
    mpfr_t zeta;
    mpfr_t total;
    mpfr_t pPow;
    mpfr_t pBase;
    mpfr_t term;
    mpfr_inits2(kRefPrec, a, zeta, total, pPow, pBase, term, nullptr);
    mpfr_set_zero(total, 0);

    const uint32_t p = table->conductor;
    for (uint32_t r = 1u; r <= p; ++r) {
        const int32_t cv = CharAt(table, static_cast<int64_t>(r));
        if (cv == 0) {
            continue;
        }
        mpfr_set_ui(a, static_cast<unsigned long>(r), MPFR_RNDN);
        mpfr_div_ui(a, a, static_cast<unsigned long>(p), MPFR_RNDN);
        if (!HurwitzEm(zeta, s, a)) {
            mpfr_clears(a, zeta, total, pPow, pBase, term, nullptr);
            return false;
        }
        mpfr_mul_si(term, zeta, static_cast<long>(cv), MPFR_RNDN);
        mpfr_add(total, total, term, MPFR_RNDN);
    }

    /* L = p^{−s}·Σ_r χ(r)·ζ(s, r/p) */
    mpfr_set_ui(pBase, static_cast<unsigned long>(p), MPFR_RNDN);
    mpfr_neg(term, s, MPFR_RNDN);
    mpfr_pow(pPow, pBase, term, MPFR_RNDN);
    mpfr_mul(total, total, pPow, MPFR_RNDN);

    mpfr_set(out, total, MPFR_RNDN);
    mpfr_clears(a, zeta, total, pPow, pBase, term, nullptr);
    return true;
}

} /* namespace */

int XmRefDirichletL(const XmRefDirichletCharTable* table, double s, double* out)
{
    if ((table == nullptr) || (out == nullptr)) {
        return 0;
    }
    if (!(s > 0.0) || (s == 1.0) || !std::isfinite(s)) {
        return 0;
    }
    if ((table->conductor == 0u) || (table->count < 0) ||
        (static_cast<uint32_t>(table->count) > table->conductor)) {
        return 0;
    }

    mpfr_t ms;
    mpfr_t total;
    mpfr_inits2(kRefPrec, ms, total, nullptr);
    mpfr_set_d(ms, s, MPFR_RNDN);
    const bool ok = ComputeL256(total, table, ms);
    if (ok) {
        *out = mpfr_get_d(total, MPFR_RNDN);
    }
    mpfr_clears(ms, total, nullptr);
    return ok ? 1 : 0;
}

int XmRefDirichletLDecimal(const XmRefDirichletCharTable* table, double s, char* buf, size_t bufLen,
                           int digits)
{
    if ((table == nullptr) || (buf == nullptr) || (bufLen == 0u) || (digits < 1)) {
        return 0;
    }
    if (!(s > 0.0) || (s == 1.0) || !std::isfinite(s)) {
        return 0;
    }
    if ((table->conductor == 0u) || (table->count < 0) ||
        (static_cast<uint32_t>(table->count) > table->conductor)) {
        return 0;
    }

    mpfr_t ms;
    mpfr_t total;
    mpfr_inits2(kRefPrec, ms, total, nullptr);
    mpfr_set_d(ms, s, MPFR_RNDN);
    bool ok = ComputeL256(total, table, ms);
    if (ok) {
        /* MPFR 的 `%Rg` 与 C99 一致：`digits` 位**有效**十进制；负号另计 */
        const int n = mpfr_snprintf(buf, bufLen, "%.*Rg", digits, total);
        if ((n < 0) || (static_cast<size_t>(n) >= bufLen)) {
            ok = false;
        }
    }
    mpfr_clears(ms, total, nullptr);
    return ok ? 1 : 0;
}

int XmRefDirichletLPrincipal(uint32_t f, double s, double* out)
{
    if ((out == nullptr) || (f == 0u)) {
        return 0;
    }
    if (!(s > 0.0) || (s == 1.0) || !std::isfinite(s)) {
        return 0;
    }
    mpfr_t ms;
    mpfr_t z;
    mpfr_t prod;
    mpfr_t term;
    mpfr_t tmp;
    mpfr_t pBase;
    mpfr_inits2(kRefPrec, ms, z, prod, term, tmp, pBase, nullptr);
    mpfr_set_d(ms, s, MPFR_RNDN);
    mpfr_zeta(z, ms, MPFR_RNDN);
    mpfr_set_ui(prod, 1u, MPFR_RNDN);

    uint32_t primes[16];
    const int nPrimes = DistinctPrimes(f, primes);
    for (int i = 0; i < nPrimes; ++i) {
        mpfr_set_ui(pBase, static_cast<unsigned long>(primes[i]), MPFR_RNDN);
        mpfr_neg(tmp, ms, MPFR_RNDN);
        mpfr_pow(term, pBase, tmp, MPFR_RNDN);
        mpfr_ui_sub(term, 1u, term, MPFR_RNDN); /* 1 − p^{−s} */
        mpfr_mul(prod, prod, term, MPFR_RNDN);
    }
    mpfr_mul(prod, prod, z, MPFR_RNDN);
    *out = mpfr_get_d(prod, MPFR_RNDN);
    mpfr_clears(ms, z, prod, term, tmp, pBase, nullptr);
    return 1;
}

double XmRefDirichletLSelfCheckMaxRelDiff(void)
{
    /* 主字符的两种算法（EM 路径 vs mpfr_zeta 闭式）在若干点上必须一致 */
    static const uint32_t kModuli[3] = {1u, 4u, 5u};
    static const double kS[3] = {2.0, 2.5, 0.75};
    double worst = 0.0;
    for (int c = 0; c < 3; ++c) {
        const uint32_t f = kModuli[c];
        int32_t values[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        PrincipalValues(f, values);
        XmRefDirichletCharTable table;
        table.conductor = f;
        table.count = static_cast<int32_t>(f);
        table.values = values;
        double em = 0.0;
        double closed = 0.0;
        if (XmRefDirichletL(&table, kS[c], &em) == 0) {
            continue;
        }
        if (XmRefDirichletLPrincipal(f, kS[c], &closed) == 0) {
            continue;
        }
        const double diff = std::fabs(em - closed);
        const double scale = std::fmax(std::fabs(em), std::fabs(closed));
        const double rel = (scale > 0.0) ? (diff / scale) : diff;
        if (rel > worst) {
            worst = rel;
        }
    }
    return worst;
}
