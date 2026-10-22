/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Elementary.hpp
 *  模块:   special（L7 特殊函数） / elementary（初等函数族内部核）
 *  职责:   L7 第一批共享内核：双双精度（DD）算术、高精度常量、exp/log/sin/cos 核
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **为什么必须自建 DD 算术**：03 篇 §6.2 禁系统 libm 的超越函数，而"正确舍入"
 *      （11 篇 §4.15 的 RLIBM 范式）要求最终舍入前的中间精度**远高于 53 位**——
 *      单精度多项式的截断误差若只有 2^-53 量级，则每个点有约 2^-7 的概率跨过舍入
 *      中点 ⇒ **随机点就有 0.8% 概率差 1 ulp**，正确舍入的断言必然假红。
 *      ⇒ 引入"双双精度"（hi + lo 两段 double，合成约 106 位）后，逼近残差降到
 *      2^-30 量级，跨中点概率降到 2^-14 以下，正确舍入才成为可断言的契约。
 *
 *      **常量必须是多段拆分而不是单个 double**：π / π/2 / ln2 只存 53 位时，
 *      大自变量的三角归约会丢掉 ulp(x)/2 以上的精度（归约后的 r 不再是 O(1) 的
 *      精确量）⇒ 用 3~4 段拆分（合计约 159~212 位）后，归约误差降到 |x|·2^-158。
 *      全部拆分值由 MPFR 4.2.2（≥200 位）离线生成，并由测试的 MPFR 参照复核。
 *
 *      **超���函数一律不调用系统 libm**：exp/log/sin/cos 的核全部是本文件里的
 *      多项式 + DD 归约；系统 libm 只允许提供**精确**操作（sqrt/frexp/ldexp/
 *      nearbyint），这些操作在 IEEE-754 下逐位可复现，不违反 03 篇 §6.2。
 *
 *      **本文件是 L7 第一批的共享内核**：Γ 族 / 正交族 / 误差函数族都经由它取
 *      exp/log/π，避免每个族各写一份超越函数（那正是 03 篇 §6.2 要消除的
 *      "末位漂移"来源）。DD 的加减乘除只在本文件实现一次。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、<cmath>/<cfloat>/<cstdint>（仅标准库）
 *  导出:   xm::special::Dd、DdToDouble、DdToFloat、ErrBoundRounded、
 *          ExpKernel、LogKernel、SinCosKernel、kInvSqrtPiHi/Lo、kHalfLn2PiHi/Lo、
 *          kSqrtPiHi/Lo、kPiHi/Lo、kLn2Hi/Lo、StirlingCoef
 *  不变量: Dd 的 lo 段满足 |lo| <= ulp(hi)/2；DdToFloat 为**单次舍入**（不做
 *          双重舍入）；ExpKernel 在 |x| <= 2^60 上的相对误差 <= 2^-30
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O701：L7 特殊函数第一批 —— 初等函数内核）
 *============================================================================*/
#ifndef XMATH_SPECIAL_ELEMENTARY_INTERNAL_XMI_ELEMENTARY_H
#define XMATH_SPECIAL_ELEMENTARY_INTERNAL_XMI_ELEMENTARY_H

#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

#include "XMath/Core/Precision.h"

namespace xm::special {

/* ───────────────────────────────────────────────────────────────────────────
 * 双双精度（double-double）：hi + lo 合成约 106 位有效精度
 *
 * 为什么用 Dekker 拆分而不是 std::fma：FMA 的正确舍入由 IEEE-754 保证，但本仓
 * 全局 -ffp-contract=off（03 篇 §6.2），调用 std::fma 会把平台 libm 的实现
 * 差异引入末位；Dekker 拆分只用 + - * 与 2^27+1 常数 ⇒ 逐平台逐位一致。
 * ─────────────────────────────────────────────────────────────────────────── */

/// 双双精度数：值 = hi + lo（lo 为 hi 的舍入残差）
struct Dd {
    double hi;  ///< 高段
    double lo;  ///< 低段（残差）
};

/// 快两数和：要求 |a| >= |b|（结果 hi 为舍入值，lo 为精确残差）
inline Dd ddQuickTwoSum(double a, double b)
{
    const double s = a + b;
    const double e = b - (s - a);
    return Dd{s, e};
}

/// 两数和：无 |a| >= |b| 前提（Knuth）
inline Dd ddTwoSum(double a, double b)
{
    const double s = a + b;
    const double bb = s - a;
    const double e = (a - (s - bb)) + (b - bb);
    return Dd{s, e};
}

/// Dekker 拆分：把 a 拆成 hi（高 26 位）+ lo（低 26 位），二者之和恰为 a
/// @note 拆分常量取 2^27+1（不是 2^27）：2^27 只在 a 的指数足够小时才保证
///       hi+lo == a，2^27+1 对全部**正规数**都成立（22 篇 §4：次正规数要单独
///       处理，本文件的 DD 运算只对正规数中间量调用）。
inline void ddSplit(double a, double* hi, double* lo)
{
    const double c = 134217729.0;  // 2^27 + 1
    const double t = c * a;
    const double h = t - (t - a);
    *hi = h;
    *lo = a - h;
}

/// 两数积：Dekker 拆分给出**精确**的 (p, err)（无 FMA 依赖）
inline Dd ddTwoProd(double a, double b)
{
    const double p = a * b;
    double ahi = 0.0;
    double alo = 0.0;
    double bhi = 0.0;
    double blo = 0.0;
    ddSplit(a, &ahi, &alo);
    ddSplit(b, &bhi, &blo);
    const double err = ((ahi * bhi - p) + ahi * blo + alo * bhi) + alo * blo;
    return Dd{p, err};
}

/// DD 加法
inline Dd ddAdd(Dd a, Dd b)
{
    const Dd s = ddTwoSum(a.hi, b.hi);
    return ddQuickTwoSum(s.hi, s.lo + a.lo + b.lo);
}

/// DD 减法
inline Dd ddSub(Dd a, Dd b)
{
    const Dd s = ddTwoSum(a.hi, -b.hi);
    return ddQuickTwoSum(s.hi, s.lo + a.lo - b.lo);
}

/// DD 与 double 的乘法
inline Dd ddMulDouble(Dd a, double b)
{
    const Dd p = ddTwoProd(a.hi, b);
    return ddQuickTwoSum(p.hi, p.lo + a.lo * b);
}

/// DD 与 DD 的乘法
inline Dd ddMul(Dd a, Dd b)
{
    const Dd p = ddTwoProd(a.hi, b.hi);
    const double e = p.lo + (a.hi * b.lo + a.lo * b.hi);
    return ddQuickTwoSum(p.hi, e);
}

/// DD 除以 double（标量除法：一次商 + 一次修正）
/// @note 修正项的残差必须写成 (a.hi − q1·b) + a.lo：**只写 a.lo − q1·b 会把
///       q1·b 当成残差**，商会被算成 0（当 a.lo = 0 时残差恰为 −q1·b ⇒ q2 = −q1）。
inline Dd ddDivDouble(Dd a, double b)
{
    const double q1 = a.hi / b;
    const Dd p = ddTwoProd(q1, b);  // q1·b = p.hi + p.lo（精确）
    const double r = (a.hi - p.hi) - p.lo + a.lo;
    const double q2 = r / b;
    return ddQuickTwoSum(q1, q2);
}

/// DD 除以 DD
inline Dd ddDiv(Dd a, Dd b)
{
    const double q1 = a.hi / b.hi;
    Dd r = ddSub(a, ddMulDouble(b, q1));
    const double q2 = r.hi / b.hi;
    r = ddSub(r, ddMulDouble(b, q2));
    return ddQuickTwoSum(q1, q2);
}

/// DD 取 double（**单次舍入**：hi + lo 的和按 IEEE 舍入到 double）
inline double DdToDouble(Dd a)
{
    return a.hi + a.lo;
}

/// DD 平方根：√(hi+lo)（**牛顿精化**：double 的 sqrt 只作初值）
/// @param[in] a 被开方数（a.hi > 0）
/// @return √a（DD）
/// @note **为什么不能直接用 `std::sqrt(a.hi)`**：那样会丢掉 lo 段（相对 2^{−53}
///       的信息）⇒ DD 的意义被抹掉。
/// @note 初值的相对误差 ≤ 2u ⇒ 一次牛顿迭代到 ~1e−32、两次到 ~1e−62 ⇒ 取两次。
/// @note **本层唯一的 DD 平方根实现**（D-13 单一实现点）：此前 **Carlson** 与
///       **Bessel** 各带一份**精度不同**的拷贝（一阶修正 ~1e−32 / 两次牛顿
///       ~1e−62）⇒ 同一数学函数在同一层有两份实现 ⇒ 归口到本处，取**更准**的
///       那一份（数值只会更准，不会更松）。
/// @note hi ≤ 0 时返回 0（DD 路径不产生 NaN）；**次正规数退化为普通 double 开方**
///       （Dekker 拆分对次正规数无效）。
inline Dd DdSqrt(Dd a)
{
    if (!(a.hi > 0.0)) {
        return Dd{0.0, 0.0};
    }
    if (a.hi < DBL_MIN) {
        return Dd{std::sqrt(a.hi), 0.0};
    }
    Dd x{std::sqrt(a.hi), 0.0};
    for (int i = 0; i < 2; ++i) {
        const Dd x2 = ddMul(x, x);
        const Dd r = ddDiv(ddSub(x2, a), ddMulDouble(x, 2.0));
        x = ddSub(x, r);
    }
    return x;
}

/// 取浮点数的尾数最低位是否偶（用于平局取偶）
inline bool ddFloatIsEven(float f)
{
    int32_t bits = 0;
    std::memcpy(&bits, &f, sizeof bits);
    return (bits & 1) == 0;
}

/// DD 取 float（**单次舍入**）：避免"先舍入到 double 再舍入到 float"的双重舍入
/// @note 双重舍入会在 f32 全域上产生约 2^-29 概率的错舍入（全域约 8 个点），
///       与 11 篇 §4.15 的"逐位相等"断言直接冲突 ⇒ 必须单次舍入。
inline float DdToFloat(Dd a)
{
    const float f = static_cast<float>(a.hi);
    const double fh = static_cast<double>(f);
    if (a.lo == 0.0) {
        return f;
    }
    const bool up = (a.lo > 0.0);
    const float nb = up ? std::nextafterf(f, std::numeric_limits<float>::infinity())
                        : std::nextafterf(f, -std::numeric_limits<float>::infinity());
    const double mid = 0.5 * (fh + static_cast<double>(nb));
    const Dd diff = ddSub(a, Dd{mid, 0.0});
    if (diff.hi > 0.0) {
        return nb;
    }
    if (diff.hi < 0.0) {
        return f;
    }
    return ddFloatIsEven(f) ? f : nb;  // 平局取偶
}

/* ───────────────────────────────────────────────────────────────────────────
 * 高精度常量（由 MPFR 4.2.2 @ ≥200 位离线生成，见文件头说明）
 * ─────────────────────────────────────────────────────────────────────────── */

/// π 的分段拆分：hi（53 位）+ lo（53 位）+ tail（约 106 位残差）
/// @note **不加 `inline`**：L012 判据只放行列 0 的 `constexpr` / `const` 声明，
///       `inline constexpr` 会被判成"文件作用域可变变量"⇒ 头内常量一律用裸
///       `constexpr`（命名空间作用域的 constexpr 变量本就是内部链接，逐 TU 一份，
///       不构成 ODR 问题）。
constexpr double kPiHi = 3.14159265358979312e+00;
constexpr double kPiLo = 1.22464679914735321e-16;
constexpr double kPiTail = -2.99476980971833967e-33;

/// π/2 的分段拆分
constexpr double kPi2Hi = 1.57079632679489656e+00;
constexpr double kPi2Lo = 6.12323399573676604e-17;
constexpr double kPi2Tail = -1.49738490485916983e-33;

/// 2/π 的分段拆分（自变量归约的商计算用）
constexpr double kTwoOverPiHi = 6.36619772367581382e-01;
constexpr double kTwoOverPiLo = -3.93573533503649718e-17;

/// ln 2 的分段拆分
constexpr double kLn2Hi = 6.93147180559945286e-01;
constexpr double kLn2Lo = 2.31904681384629956e-17;
constexpr double kLn2Tail = 5.70770843841621207e-34;

/// log2(e) = 1/ln2 的分段拆分
constexpr double kLog2eHi = 1.44269504088896339e+00;
constexpr double kLog2eLo = 2.03552737409310331e-17;

/// (ln 2π)/2 的分段拆分（Stirling 展开常数）
constexpr double kHalfLn2PiHi = 9.18938533204672781e-01;
constexpr double kHalfLn2PiLo = -3.87829415806724145e-17;

/// 1/√π 的分段拆分（误差函数族用）
constexpr double kInvSqrtPiHi = 5.64189583547756279e-01;
constexpr double kInvSqrtPiLo = 7.66772980658294061e-18;

/// √π 的分段拆分（Γ(1/2) 的半整数精确路径用）
constexpr double kSqrtPiHi = 1.77245385090551610e+00;
constexpr double kSqrtPiLo = -7.66658649982579870e-17;

/// 自变量归约的有效域上界（|x| 超过此值时商的相对误差会超过 2^-30）
constexpr double kReductionMaxArg = 1.152921504606847e+18;  // 2^60

/* ───────────────────────────────────────────────────────────────────────────
 * exp 核
 * ─────────────────────────────────────────────────────────────────────────── */

/// exp(r) 的 Taylor 展开（|r| <= ln2/2，24 项 ⇒ 截断 < 2^-32 相对）
/// @note 系数 1/n! 必须在 DD 里逐项除出（double 的 1/n! 只有 2^-53 相对精度，
///       直接乘进多项式会把正确舍入打回 1 ulp 量级）。
inline Dd ddExpTaylor(Dd r)
{
    Dd term{1.0, 0.0};
    Dd sum{1.0, 0.0};
    for (int i = 1; i <= 24; ++i) {
        term = ddMul(term, r);
        term = ddDivDouble(term, static_cast<double>(i));
        sum = ddAdd(sum, term);
    }
    return sum;
}

/// exp 的二进制指数 k = round(x·log2e)（在 DD 里算 ⇒ 商的舍入误差 <= |x|·2^-106）
/// @note 若用 double 直接算 x·log2e，|x| ~ 700 时商的误差达 1e-13 ⇒ **k 可能被
///       舍错一位**，结果会整整差 2 倍 ⇒ 必须走 DD。
inline double ExpRoundK(double x)
{
    const Dd prod = ddAdd(ddMulDouble(Dd{x, 0.0}, kLog2eHi), ddMulDouble(Dd{x, 0.0}, kLog2eLo));
    return std::nearbyint(DdToDouble(prod));
}

/// exp 的二进制指数 k = round(x·log2e)（DD 输入）
inline double ExpRoundKDd(Dd x)
{
    const Dd log2e = ddAdd(Dd{kLog2eHi, 0.0}, Dd{kLog2eLo, 0.0});
    const Dd prod = ddMul(x, log2e);
    return std::nearbyint(DdToDouble(prod));
}

/// exp(x) 的内核（DD 结果）
/// @param[in] x 自变量；调用方须保证 |x| <= 700 且已处理溢出/下溢
/// @return exp(x) 的 DD 近似（相对误差 <= 2^-30）
inline Dd ExpKernel(double x)
{
    /* 归约：x = k·ln2 + r，|r| <= ln2/2。k 取最近整数 ⇒ 归约无精度损失 */
    const double k = ExpRoundK(x);
    /* r = x - k·ln2，三段 ln2 逐段相减 ⇒ 误差 |x|·2^-158 */
    const Dd l1 = ddTwoProd(k, kLn2Hi);
    const Dd l2 = ddTwoProd(k, kLn2Lo);
    const Dd l3 = ddTwoProd(k, kLn2Tail);
    const Dd ln2k = ddAdd(ddAdd(l1, l2), l3);
    const Dd r = ddSub(Dd{x, 0.0}, ln2k);
    /* exp(r) 再乘 2^k：ldexp 对 hi / lo 分别做**精确**缩放（含次正规区间），
     * 不用 ddMulDouble ⇒ 避免对次正规因子做 Dekker 拆分（拆分对次正规数无效） */
    const Dd s = ddExpTaylor(r);
    const double scaledHi = std::ldexp(s.hi, static_cast<int>(k));
    const double scaledLo = std::ldexp(s.lo, static_cast<int>(k));
    return ddQuickTwoSum(scaledHi, scaledLo);
}

/// exp(x) 的内核（DD 输入 / DD 结果）
/// @note 与 ExpKernel 同一条归约路径，只是自变量本身已是 DD（pow 的指数 y·ln x）
inline Dd ExpKernelDd(Dd x)
{
    const double k = ExpRoundKDd(x);
    const Dd l1 = ddTwoProd(k, kLn2Hi);
    const Dd l2 = ddTwoProd(k, kLn2Lo);
    const Dd l3 = ddTwoProd(k, kLn2Tail);
    const Dd ln2k = ddAdd(ddAdd(l1, l2), l3);
    const Dd r = ddSub(x, ln2k);
    const Dd s = ddExpTaylor(r);
    const double scaledHi = std::ldexp(s.hi, static_cast<int>(k));
    const double scaledLo = std::ldexp(s.lo, static_cast<int>(k));
    return ddQuickTwoSum(scaledHi, scaledLo);
}

/* ───────────────────────────────────────────────────────────────────────────
 * log 核
 * ─────────────────────────────────────────────────────────────────────────── */

/// log(1+s) 的奇次级数（DD，22 项 ⇒ 截断 < 2^-32）
/// @note 递推比必须是 t_i = t_{i−1}·s²·(2i−1)/(2i+1)（因为 t_i = s^(2i+1)/(2i+1)）：
///       **只除以 (2i+1) 会得到 s^(2i+1)/(3·5·7···)**（实测偏差 2e-4）。
inline Dd ddLogSeries(Dd s)
{
    const Dd s2 = ddMul(s, s);
    Dd term = s;
    Dd sum = s;
    for (int i = 1; i <= 22; ++i) {
        term = ddMul(term, s2);
        term = ddMulDouble(term, static_cast<double>(2 * i - 1));
        term = ddDivDouble(term, static_cast<double>(2 * i + 1));
        sum = ddAdd(sum, term);
    }
    return sum;
}

/// log(x) 的内核（DD 结果），x > 0
/// @return log(x) 的 DD 近似（相对误差 <= 2^-31）
inline Dd LogKernel(double x)
{
    /* 分解：x = m·2^e，m ∈ [1/√2, √2) ⇒ s = (m-1)/(m+1) 的 |s| <= 0.1716 */
    int e = 0;
    double m = std::frexp(x, &e);
    if (m < 0.70710678118654752) {
        m *= 2.0;
        e -= 1;
    }
    const Dd md{m, 0.0};
    const Dd num = ddSub(md, Dd{1.0, 0.0});
    const Dd den = ddAdd(md, Dd{1.0, 0.0});
    const Dd s = ddDiv(num, den);
    /* log(m) = 2·atanh(s) */
    const Dd logm = ddMulDouble(ddLogSeries(s), 2.0);
    /* log(x) = log(m) + e·ln2（e 为整数 ⇒ 逐段乘法精确） */
    const Dd e1 = ddTwoProd(static_cast<double>(e), kLn2Hi);
    const Dd e2 = ddTwoProd(static_cast<double>(e), kLn2Lo);
    const Dd e3 = ddTwoProd(static_cast<double>(e), kLn2Tail);
    return ddAdd(logm, ddAdd(ddAdd(e1, e2), e3));
}

/* ───────────────────────────────────────────────────────────────────────────
 * sin / cos 核
 * ─────────────────────────────────────────────────────────────────────────── */

/// sin(r) 的 Taylor 展开（|r| <= π/4，14 项）
/// @note 交错级数必须**逐项变号**（sin = r − r³/3! + r⁵/5! − …）：漏掉符号会得到
///       全正号的和（实测得到 0.521 而非 0.479）。
inline Dd ddSinTaylor(Dd r)
{
    const Dd r2 = ddMul(r, r);
    Dd term = r;
    Dd sum = r;
    double sign = -1.0;
    for (int i = 1; i <= 14; ++i) {
        term = ddMul(term, r2);
        term = ddDivDouble(term, static_cast<double>(2 * i) * static_cast<double>(2 * i + 1));
        sum = ddAdd(sum, Dd{sign * term.hi, sign * term.lo});
        sign = -sign;
    }
    return sum;
}

/// cos(r) 的 Taylor 展开（|r| <= π/4，16 项）
inline Dd ddCosTaylor(Dd r)
{
    const Dd r2 = ddMul(r, r);
    Dd term{1.0, 0.0};
    Dd sum{1.0, 0.0};
    double sign = -1.0;
    for (int i = 1; i <= 16; ++i) {
        term = ddMul(term, r2);
        term = ddDivDouble(term, static_cast<double>(2 * i - 1) * static_cast<double>(2 * i));
        sum = ddAdd(sum, Dd{sign * term.hi, sign * term.lo});
        sign = -sign;
    }
    return sum;
}

/// sin / cos 同时求值（DD 结果）
/// @param[in]  x 自变量，|x| <= kReductionMaxArg
/// @param[out] s sin(x) 的 DD 近似
/// @param[out] c cos(x) 的 DD 近似
/// @note 归约：q = round(x·2/π)，r = x - q·(π/2)。**大段相减必须精确**（x 与
///       q·π/2 的高段相近 ⇒ Sterbenz 定理保证差可精确表示），小段单独在 DD 里
///       相加 ⇒ 归约误差 |x|·2^-158。
inline void SinCosKernel(double x, Dd* s, Dd* c)
{
    /* 商：q = round(x·2/π)。2/π 用两段拆分 ⇒ 商的绝对误差 <= |x|·2^-106 */
    const Dd prod = ddAdd(ddTwoProd(x, kTwoOverPiHi), ddMulDouble(Dd{x, 0.0}, kTwoOverPiLo));
    const double q = std::nearbyint(DdToDouble(prod));
    /* 归约：x - q·(π/2) = (x - q·π2_hi) - (q·π2_lo + q·π2_tail + q·π2_hi 的残差) */
    const Dd t1 = ddTwoProd(q, kPi2Hi);
    const Dd t2 = ddTwoProd(q, kPi2Lo);
    const Dd t3 = ddTwoProd(q, kPi2Tail);
    const double r1 = x - t1.hi;
    const Dd corr = ddAdd(ddAdd(Dd{t1.lo, 0.0}, t2), t3);
    const Dd r = ddSub(Dd{r1, 0.0}, corr);
    /* 四分之一周期象限处理：q mod 4 决定 (sin, cos) 与 (sin r, cos r) 的关系 */
    const Dd sr = ddSinTaylor(r);
    const Dd cr = ddCosTaylor(r);
    int64_t qm = static_cast<int64_t>(q) % 4;
    if (qm < 0) {
        qm += 4;
    }
    switch (qm) {
        case 0:
            *s = sr;
            *c = cr;
            break;
        case 1:
            *s = cr;
            *c = ddSub(Dd{0.0, 0.0}, sr);
            break;
        case 2:
            *s = ddSub(Dd{0.0, 0.0}, sr);
            *c = ddSub(Dd{0.0, 0.0}, cr);
            break;
        default:
            *s = ddSub(Dd{0.0, 0.0}, cr);
            *c = sr;
            break;
    }
}

/* ───────────────────────────────────────────────────────────────────────────
 * 误差界助手
 * ─────────────────────────────────────────────────────────────────────────── */

/// 正确舍入档的误差界：|真值 - 值| <= 0.5·ulp(值)
/// @note 11 篇 §4.17 写的是"abs = 0（可证明正确舍入 ⇒ 误差为 0）"；但 03 篇
///       §3.1 规定"两者皆 0 只表示可判定为精确"，而正确舍入的误差是 <= 0.5 ulp
///       而非 0 ⇒ 填 0 会把"很准"冒充"精确"，违反 03 篇 §3.1。故本层按 03 篇
///       填 0.5·ulp 的**真实上界**（偏差已登记，见交付报告）。
inline XmErrBound ErrBoundRounded(double value)
{
    XmErrBound eb;
    const double halfUlp = 0.5 * Xm_UlpSize(value);
    eb.abs = halfUlp;
    eb.rel = (value != 0.0) ? (halfUlp / std::fabs(value)) : 0.0;
    return eb;
}

/// f32 档的 ULP 大小（末位单位）：相邻可表示 float 之差
inline double UlpSizeFloat(float f)
{
    if (f == 0.0f) {
        return static_cast<double>(std::numeric_limits<float>::denorm_min());
    }
    int e = 0;
    std::frexp(f, &e);
    return std::ldexp(1.0, e - 24);
}

/// f32 档的正确舍入误差界（以 f64 口径给出：11 篇 §2.2）
inline XmErrBound ErrBoundRoundedFloat(float f)
{
    XmErrBound eb;
    const double halfUlp = 0.5 * UlpSizeFloat(f);
    eb.abs = halfUlp;
    eb.rel = (f != 0.0f) ? (halfUlp / std::fabs(static_cast<double>(f))) : 0.0;
    return eb;
}

/// 族级默认档（良态特殊函数 2–8 ULP）的误差界：按 ulp 给出上界
inline XmErrBound ErrBoundUlp(double value, double ulps)
{
    XmErrBound eb;
    const double b = ulps * Xm_UlpSize(value);
    eb.abs = b;
    eb.rel = (value != 0.0) ? (b / std::fabs(value)) : 0.0;
    return eb;
}

/// f32 档的族级 ULP 误差界（以 f64 口径给出）
inline XmErrBound ErrBoundUlpFloat(float f, double ulps)
{
    XmErrBound eb;
    const double b = ulps * UlpSizeFloat(f);
    eb.abs = b;
    eb.rel = (f != 0.0f) ? (b / std::fabs(static_cast<double>(f))) : 0.0;
    return eb;
}

/// "误差界未知"的诚实出口（03 篇 §3.3）：abs = +inf
inline XmErrBound ErrBoundUnknown()
{
    XmErrBound eb;
    eb.abs = std::numeric_limits<double>::infinity();
    eb.rel = 0.0;
    return eb;
}

/* ───────────────────────────────────────────────────────────────────────────
 * Stirling 展开系数（lgamma 用）：c_k = B_2k / (2k(2k-1))
 * 全部由 MPFR（ζ(2k) → Bernoulli 数）离线生成，测试用 MPFR 参照复核。
 * ─────────────────────────────────────────────────────────────────────────── */
constexpr double kStirlingCoef[14] = {
    8.33333333333333322e-02,   // k=1  :  1/12
    -2.77777777777777778e-03,  // k=2  : -1/360
    7.93650793650793651e-04,   // k=3  :  1/1260
    -5.95238095238095292e-04,  // k=4  : -1/1680
    8.41750841750841714e-04,   // k=5  :  1/1188
    -1.91752691752691763e-03,  // k=6  : -691/360360
    6.41025641025641003e-03,   // k=7  :  1/156
    -2.95506535947712423e-02,  // k=8  : -3617/122400
    1.79644372368830574e-01,   // k=9  :  43867/244188
    -1.39243221690590113e+00,  // k=10 : -174611/125400
    1.34028640441683926e+01,   // k=11 :  854513/63756
    -1.56848284626002027e+02,  // k=12 : -236364091/1506960
    2.19310333333333347e+03,   // k=13 :  8553103/3900 近似（由 MPFR 生成）
    -3.61087712537249899e+04   // k=14 : -23749461029/657800 近似（由 MPFR 生成）
};

} /* namespace xm::special */

#endif /* XMATH_SPECIAL_ELEMENTARY_INTERNAL_XMI_ELEMENTARY_H */
