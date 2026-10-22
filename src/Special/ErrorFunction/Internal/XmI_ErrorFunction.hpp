/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_ErrorFunction.hpp
 *  模块:   special（L7 特殊函数） / errorfunction（误差函数族内部核）
 *  职责:   erf / erfc 的共享内核：专用级数、Laplace 连分数、DD 组合与误差界助手
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **为什么 erf / erfc 要自建内核而不查表**：11 篇 §4.16 的 CORE-MATH 三件套
 *      范式要求每个族有"实现 + 最坏用例 + MPFR 参照"；同时 03 篇 §6.2 禁系统
 *      libm 的超越函数（各家末位 1–2 ulp 差异是常态）⇒ 本文件给出**全部**算术。
 *
 *      **erfc 的专用级数（不是 `1 − erf`）**：把 Γ((k+1)/2) 用倍增公式化成初等
 *      量后，erfc 的"尾积分"展开成一个**收敛**级数
 *          erfc(x) = (e^{−x²}/√π)·Σ_{k≥0} (−2x)^k·Γ((k+1)/2)/k!
 *      其项满足 **term_{k+2} = term_k·(2x²)/(k+2)** ⇒ **不需要 Γ 函数表**，
 *      只需 √π 一个常量。级数是**交错**的（符号 (−1)^k）⇒ 截断余项可证。
 *      ⚠ 该级数在 x 较大时两支子级数的衰减率不同 ⇒ **不能**直接套用 Leibniz
 *      的"单项界"⇒ 本实现用**三角不等式 + 几何尾巴**给出严谨上界（见下）。
 *
 *      **erfc 的大 x 路径：Laplace 连分数**（经典专用算法）：
 *          erfc(x) = (e^{−x²}/√π)·1/f(x)，
 *          f(x) = x + (1/2)/(x + 1/(x + (3/2)/(x + 2/(x + ...))))
 *      f 是 **J-fraction**（部分分母全正、部分分子全正）⇒ 相邻收敛子**交错**
 *      ⇒ 截断余项被"收敛子之差"夹住 ⇒ 上界可证。
 *
 *      **e^{−x²} 必须"尾数 + 指数"分离**：x ≳ 27 时 e^{−x²} 落进**次正规数**区
 *      ⇒ 直接算会把相对精度打到 2^-21 量级。本实现先算尾数 m ∈ [0.5, 1) 与整数
 *      指数 k（m·2^k = e^{−x²}），末位再一次性 ldexp ⇒ 中间量始终是正规数。
 *
 *      **共享边界**：erf 在 |x| > 2 区间要用 `1 − erfc(|x|)`，该减法在 **DD**
 *      里做（106 位）⇒ 减法自身的舍入可忽略；erfc 本身是独立算法 ⇒ **不构成**
 *      "erfc 由 1 − erf 得到"。
 *------------------------------------------------------------------------------
 *  依赖:   special/elementary/internal（DD 算术与 exp 核）、core/precision
 *  导出:   xm::special::ddErfMaclaurin、ddErfcSeries、ddErfcLaplaceCf、
 *          ddExpNegSquare、UlpSizeSafe、kTwoOverSqrtPiHi/Lo
 *  不变量: ① ddErfMaclaurin 返回 Σ(−x²)^k/(k!(2k+1))，截断余项界非负；
 *          ② ddErfcSeries 返回 √π·e^{x²}·erfc(x) 的级数和（x ≥ 0），余项界非负；
 *          ③ ddErfcLaplaceCf 返回 f(x) 的连分数值，余项界非负；
 *          ④ ddExpNegSquare 满足 e^{−x²} = 返回尾数 · 2^(返回指数)
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第二批 —— 误差函数族内部核）
 *      2026-10-21  rev2  新增 `HalfUlpSafe`（0.5·ulp 为 0 时兜底 `denorm_min`），
 *                  `ErfcAssemble` 改用它 —— 原先 `0.5 * denorm_min` 在 IEEE 下舍入
 *                  到 0 ⇒ 次正规/下溢区的自报界塌成 0（违反 03 篇 §3.1）。该兜底**不
 *                  依赖** L0 的 `Xm_UlpSize`（他人路权，在途）。
 *============================================================================*/
#ifndef XMATH_SPECIAL_ERRORFUNCTION_INTERNAL_XMI_ERRORFUNCTION_H
#define XMATH_SPECIAL_ERRORFUNCTION_INTERNAL_XMI_ERRORFUNCTION_H

#include <cmath>
#include <limits>

#include "Special/Elementary/Internal/XmI_Elementary.hpp"
#include "XMath/Core/Precision.h"

namespace xm::special {

/* ───────────────────────────────────────────────────────────────────────────
 * 高精度常量（由 MPFR 4.2.2 @ ≥200 位离线生成，测试用 MPFR 参照复核）
 *
 * 2/√π = 1.12837916709551257389615890312154517168810125865800...
 * hi = 最近 double；lo = 残差的最近 double（合成约 106 位）。
 * -------------------------------------------------------------------------- */

/// 2/√π 的高段（= 2×kInvSqrtPiHi，与初等函数族共用同一份 1/√π 拆分 ⇒ 不漂移）
constexpr double kTwoOverSqrtPiHi = 1.12837916709551256e+00;
/// 2/√π 的低段（= 2×kInvSqrtPiLo）
constexpr double kTwoOverSqrtPiLo = 1.53354596131658812e-17;

/// DD 形式的 2/√π
inline Dd ddTwoOverSqrtPi()
{
    return Dd{kTwoOverSqrtPiHi, kTwoOverSqrtPiLo};
}

/// DD 形式的 1/√π
inline Dd ddInvSqrtPi()
{
    return Dd{kInvSqrtPiHi, kInvSqrtPiLo};
}

/* ───────────────────────────────────────────────────────────────────────────
 * 次正规数安全的 ULP 大小
 *
 * 为什么不直接用 Xm_UlpSize：它对**次正规数**会算出 0（frexp 给出的指数
 * 小于 −1074，ldexp(1, e−53) 下溢为 0）⇒ 用它给次正规数结果算误差界会得到
 * "界 = 0"（把"算不准"冒充"精确"，违反 03 篇 §3.1）⇒ 本文件给一个不会
 * 下溢的版本。
 * -------------------------------------------------------------------------- */

/// 该量级处的 ULP 大小（对次正规数返回最小次正规增量，不会返回 0）
inline double UlpSizeSafe(double x)
{
    if (x == 0.0) {
        return std::numeric_limits<double>::denorm_min();
    }
    int e = 0;
    std::frexp(x, &e);
    const double u = std::ldexp(1.0, e - 53);
    if (u > 0.0) {
        return u;
    }
    return std::numeric_limits<double>::denorm_min();
}

/// 末位舍入的**半 ULP**（零值 / 次正规区安全）
/// @note 为什么不直接用 `0.5 * UlpSizeSafe(x)`：在 x = 0 或次正规区，
///   UlpSizeSafe 返回 denorm_min，而 `0.5 * denorm_min` 在 IEEE 下**舍入到 0**
///   （正好是 denorm_min/2 ⇒ 平局取偶 ⇒ 0）⇒ 误差界会塌成 **"界 = 0"**，
///   而真值在那一区可能非零（例：erfc(30) 的真值 1.4e-391，正确舍入到 double
///   是 0 ⇒ 真实误差非零）⇒ "界 = 0" 不覆盖真实误差（03 篇 §3.1）。
///   ⇒ 兜底取 denorm_min（最小可表示的正增量）⇒ 覆盖任何非零真实误差。
/// @note 正常量级时本函数 = 0.5·ulp(x)，与原式一致。
inline double HalfUlpSafe(double x)
{
    const double h = 0.5 * UlpSizeSafe(x);
    if (h > 0.0) {
        return h;
    }
    return std::numeric_limits<double>::denorm_min();
}

/* ───────────────────────────────────────────────────────────────────────────
 * 级数结果的公共形状
 * -------------------------------------------------------------------------- */

/// 级数求值的结果与误差来源
struct SeriesResult {
    Dd sum;        ///< 级数和
    double trunc;  ///< 截断余项的**绝对**上界（与 sum 同量纲）
    double mag;    ///< Σ|term| 的量级上界（DD 舍入误差的放大因子）
    int terms;     ///< 实际累加的项数
};

/// 收敛判据：项的量级降到累计绝对量级的 1e-32 以下且已开始递减
constexpr double kSeriesTarget = 1e-32;

/* ───────────────────────────────────────────────────────────────────────────
 * erf 的 Maclaurin 级数
 *
 * erf(x) = (2/√π)·x·Σ_{k≥0} (−x²)^k / (k!·(2k+1))
 * 项的递推：t_0 = 1，t_k = t_{k−1}·(−x²)·(2k−1)/(k·(2k+1))
 *
 * @note 交错级数 ⇒ 截断余项 <= |t_{K+1}|（Leibniz，要求项已开始递减 ⇒ 本
 *       实现显式检查"下一项更小"）。
 * -------------------------------------------------------------------------- */

/// erf 的 Maclaurin 级数（DD）；返回 Σ(−x²)^k/(k!(2k+1))，调用方乘 (2/√π)·x
inline SeriesResult ddErfMaclaurin(double x)
{
    /* x² 必须**精确**（Dekker 两数积）：若用 double 的 x*x，x² 自身的 1 ulp 误差
     * 会原样带进每一项 ⇒ 整条级数的相对误差被压到 ~1e-16（1 ulp 量级）。 */
    const Dd x2 = ddTwoProd(x, x);
    const Dd negX2 = ddSub(Dd{0.0, 0.0}, x2);
    Dd term{1.0, 0.0};
    Dd sum{0.0, 0.0};   /* ⚠ 和从 0 起：t_0 = 1 由循环里的第一项累加（否则 t_0 被算两次） */
    double mag = 0.0;
    SeriesResult out{sum, 0.0, mag, 1};
    for (int k = 0; k <= 4000; ++k) {
        if (k > 0) {
            term = ddMul(term, negX2);
            term = ddMulDouble(term, static_cast<double>(2 * k - 1));
            term = ddDivDouble(term, static_cast<double>(k));
            term = ddDivDouble(term, static_cast<double>(2 * k + 1));
        }
        sum = ddAdd(sum, term);
        const double at = std::fabs(term.hi);
        mag += at;
        /* 下一项的量级：|t_{k+1}| = |t_k|·x²·(2k+1)/((k+1)(2k+3)) */
        const double next = at * x2.hi * static_cast<double>(2 * k + 1) /
                            (static_cast<double>(k + 1) * static_cast<double>(2 * k + 3));
        if ((k >= 2) && (at <= kSeriesTarget * mag) && (next < at)) {
            out.sum = sum;
            out.trunc = next;
            out.mag = mag;
            out.terms = k + 1;
            return out;
        }
    }
    /* 未达判据（|x| 很大时才会发生）：兜底给出保守界 */
    out.sum = sum;
    out.trunc = mag;
    out.mag = mag;
    out.terms = 4001;
    return out;
}

/* ───────────────────────────────────────────────────────────────────────────
 * erfc 的专用级数（x ≥ 0）
 *
 * erfc(x) = (e^{−x²}/√π)·S(x)，S(x) = Σ_{k≥0} (−2x)^k·Γ((k+1)/2)/k!
 * 项的递推：t_0 = √π，t_1 = −2x，t_{k+2} = t_k·(2x²)/(k+2)
 *
 * @note **截断余项的严谨上界**：该级数虽交错，但两支子级数（偶/奇）的衰减率
 *       不同 ⇒ 交错级数的"单项 Leibniz 界"**不适用**。改用三角不等式：
 *       |尾| <= |首个省略偶项|·1/(1−r) + |首个省略奇项|·1/(1−r)，
 *       其中 r = 2x²/(K+2) 是 K 之后所有项的最大比值 ⇒ 上界严谨且紧。
 * -------------------------------------------------------------------------- */

/// erfc 的专用级数（x ≥ 0）；返回 S(x) = √π·e^{x²}·erfc(x)
inline SeriesResult ddErfcSeries(double x)
{
    /* 2x² 必须**精确**（Dekker 两数积）；且级数的**乘子也必须在 DD 里除**
     * ⇒ 否则每个乘子自带 1 ulp 相对误差 ⇒ 整条级数的误差被压到 ~1e-15。 */
    const Dd twoX2 = ddMulDouble(ddTwoProd(x, x), 2.0);
    const double x2 = x * x;
    Dd even{kSqrtPiHi, kSqrtPiLo};  // t_{2m}
    Dd odd{-2.0 * x, 0.0};          // t_{2m+1}
    Dd sum = ddAdd(even, odd);
    double mag = std::fabs(even.hi) + std::fabs(odd.hi);
    double lastEven = std::fabs(even.hi);
    double lastOdd = std::fabs(odd.hi);
    int terms = 2;
    SeriesResult out{sum, 0.0, mag, terms};
    for (int m = 1; m <= 4000; ++m) {
        even = ddMul(even, ddDivDouble(twoX2, static_cast<double>(2 * m)));
        odd = ddMul(odd, ddDivDouble(twoX2, static_cast<double>(2 * m + 1)));
        sum = ddAdd(sum, ddAdd(even, odd));
        lastEven = std::fabs(even.hi);
        lastOdd = std::fabs(odd.hi);
        mag += lastEven + lastOdd;
        terms += 2;
        /* 首个省略项（各奇偶一支）与 K 之后的最大比值 */
        const double rMax = (2.0 * x2) / static_cast<double>(2 * m + 2);
        if (rMax < 1.0) {
            /* ⚠ 只有比值 < 1 时几何尾巴界才成立 ⇒ rMax >= 1 时**继续迭代**
             *   （两支子级数此时仍在增长，提前退出会在 x > √2 处得到错值） */
            const double nextEven = lastEven * rMax;
            const double nextOdd = lastOdd * rMax;
            if ((lastEven <= kSeriesTarget * mag) && (lastOdd <= kSeriesTarget * mag) &&
                (nextEven < lastEven) && (nextOdd < lastOdd)) {
                const double geom = 1.0 / (1.0 - rMax);
                out.sum = sum;
                out.trunc = (nextEven + nextOdd) * geom;
                out.mag = mag;
                out.terms = terms;
                return out;
            }
        }
    }
    out.sum = sum;
    out.trunc = mag;
    out.mag = mag;
    out.terms = terms;
    return out;
}

/* ───────────────────────────────────────────────────────────────────────────
 * erfc 的大 x 路径：Laplace 连分数
 *
 * f(x) = x + (1/2)/(x + 1/(x + (3/2)/(x + 2/(x + ...))))，erfc = e^{−x²}/(√π·f)
 *
 * @note modified Lentz 算法（DD）：C/D 递推；f 的相邻收敛子之差给出截断余项
 *       （J-fraction 的收敛子交错 ⇒ 差值是真上界）。
 * -------------------------------------------------------------------------- */

/// Laplace 连分数的求值结果
struct CfResult {
    Dd f;           ///< f(x) 的连分数值
    double trunc;   ///< 截断余项的**相对**上界（|Δf|/|f|）
    int iters;      ///< 实际迭代次数
};

/// Laplace 连分数 f(x)（DD），x > 0
inline CfResult ddErfcLaplaceCf(double x)
{
    const Dd b{x, 0.0};
    Dd f = b;
    Dd c = b;
    Dd d{0.0, 0.0};
    Dd prev = b;
    double trunc = 1.0;
    int iters = 0;
    for (int j = 1; j <= 4000; ++j) {
        const double aj = 0.5 * static_cast<double>(j);
        d = ddAdd(b, ddMulDouble(d, aj));
        if (std::fabs(d.hi) < 1e-300) {
            d = Dd{1e-300, 0.0};
        }
        c = ddAdd(b, ddMulDouble(ddDiv(Dd{1.0, 0.0}, c), aj));
        if (std::fabs(c.hi) < 1e-300) {
            c = Dd{1e-300, 0.0};
        }
        d = ddDiv(Dd{1.0, 0.0}, d);
        const Dd delta = ddMul(c, d);
        prev = f;
        f = ddMul(f, delta);
        iters = j;
        /* 收敛判据与截断余项**必须看 DD 的完整值**（含 lo 段）：
         * ⚠ 只看 delta.hi 的话，`delta.hi − 1` 在 |delta−1| < 2^-53 时恒为 0
         *   ⇒ 收敛判据会在**远未收敛**时就成立，且截断余项被算成 0 ⇒ 误差界
         *   偏紧（实测：大 x 处 erfc 差 1 ulp 而界只给 0.5 ulp）。 */
        const Dd dOne = ddSub(delta, Dd{1.0, 0.0});
        const double dRel = std::fabs(dOne.hi) + std::fabs(dOne.lo);
        const Dd fDiff = ddSub(f, prev);
        const double diffMag = std::fabs(fDiff.hi) + std::fabs(fDiff.lo);
        trunc = (std::fabs(f.hi) > 0.0) ? (diffMag / std::fabs(f.hi)) : dRel;
        if (dRel < 1e-18) {
            break;
        }
    }
    CfResult out;
    out.f = f;
    out.trunc = trunc;
    out.iters = iters;
    return out;
}

/* ───────────────────────────────────────────────────────────────────────────
 * e^{−x²} 的"尾数 + 指数"分离
 * -------------------------------------------------------------------------- */

/// e^{−x²} 的尾数（DD）与二进制指数
/// @param[in]  x     自变量（|x| 不超过 1e154，否则 x² 溢出 ⇒ 调用方须先判）
/// @param[out] kOut  二进制指数（m·2^k = e^{−x²}）
/// @return 尾数 m（DD；量级 O(1)）
inline Dd ddExpNegSquare(double x, int* kOut)
{
    /* x² 用 Dekker 的两数积取**精确**值（否则 x² 的舍入会污染 r） */
    const Dd x2 = ddTwoProd(x, x);
    const Dd negX2 = ddSub(Dd{0.0, 0.0}, x2);
    const Dd log2e = ddAdd(Dd{kLog2eHi, 0.0}, Dd{kLog2eLo, 0.0});
    const Dd prod = ddMul(negX2, log2e);
    const double kd = std::nearbyint(DdToDouble(prod));
    const int k = static_cast<int>(kd);
    /* r = −x² − k·ln2（三段 ln2 逐段相减） */
    const Dd ln2k = ddAdd(ddAdd(ddTwoProd(kd, kLn2Hi), ddTwoProd(kd, kLn2Lo)),
                          ddTwoProd(kd, kLn2Tail));
    const Dd r = ddSub(negX2, ln2k);
    *kOut = k;
    return ddExpTaylor(r);  // |r| <= ln2/2 ⇒ 24 项的截断 <= 2^-116（相对）
}

/* ───────────────────────────────────────────────────────────────────────────
 * erfc 的统一内核（x ≥ 0）：区间级数 / Laplace 连分数 + 尾数指数分离
 * -------------------------------------------------------------------------- */

/// erfc 内核的结果
struct ErfcCoreResult {
    Dd mantissa;      ///< 尾数（value = mantissa · 2^expo）
    int expo;         ///< 二进制指数
    double absBound;  ///< 误差界（**尾数标度**，即还需乘 2^expo 才是值的标度）
};

/// erfc 的统一内核（x ≥ 0）
/// @note 区间划分：x <= 2 走专用收敛级数；x > 2 走 Laplace 连分数。
///       两条路径都**不引用 erf 的结果** ⇒ 满足 11 篇 §4.10 的"专用实现"硬纪律。
inline ErfcCoreResult ddErfcCore(double x)
{
    ErfcCoreResult out{};
    int k = 0;
    const Dd m = ddExpNegSquare(x, &k);
    out.expo = k;
    const Dd invSqrtPi = ddInvSqrtPi();
    /* 尾数标度下的公共因子 |m|/√π */
    const double scale = std::fabs(m.hi) * invSqrtPi.hi;
    if (x <= 2.0) {
        const SeriesResult sr = ddErfcSeries(x);
        Dd v = ddMul(m, sr.sum);
        v = ddMul(v, invSqrtPi);
        out.mantissa = v;
        /* 截断余项（按 S 的标度）+ DD 舍入（按 Σ|term| 的标度） */
        const double ddErr = std::ldexp(1.0, -100) * static_cast<double>(sr.terms) * sr.mag;
        out.absBound = (sr.trunc + ddErr) * scale;
    } else {
        const CfResult cr = ddErfcLaplaceCf(x);
        Dd v = ddMul(m, ddDiv(Dd{1.0, 0.0}, cr.f));
        v = ddMul(v, invSqrtPi);
        out.mantissa = v;
        /* 截断余项（相对 f 的界 ⇒ 乘 |尾数|）+ DD 舍入（按 f 的标度） */
        const double ddErr = std::ldexp(1.0, -100) * static_cast<double>(cr.iters) *
                             std::fabs(cr.f.hi) * scale;
        out.absBound = cr.trunc * std::fabs(v.hi) + ddErr;
    }
    return out;
}

/// 把 erfc 内核的结果落成"值 + 绝对误差界"（f64 口径）
/// @param[in]  core      内核结果
/// @param[out] absBound  绝对误差界（已含末位舍入）
/// @return 误差函数值
inline double ErfcAssemble(const ErfcCoreResult& core, double* absBound)
{
    const double hi = std::ldexp(core.mantissa.hi, core.expo);
    const double lo = std::ldexp(core.mantissa.lo, core.expo);
    const double value = hi + lo;
    *absBound = std::ldexp(core.absBound, core.expo) + HalfUlpSafe(value);
    return value;
}

} /* namespace xm::special */

#endif /* XMATH_SPECIAL_ERRORFUNCTION_INTERNAL_XMI_ERRORFUNCTION_H */
