/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Zeta.cpp
 *  模块:   special（L7 特殊函数） / zeta（Riemann ζ / Dirichlet η / Riemann–Siegel Z）
 *  职责:   ζ / η / Riemann–Siegel Z 的数值实现与失败语义
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 ζ 走 Euler–Maclaurin（不是朴素级数）**：
 *      `ζ(s) = Σ_{n=1}^{N} n^{−s} + N^{1−s}/(s−1) − ½N^{−s} + Σ_k [B_{2k}/(2k)!]·(s)_{2k−1}·N^{−s−2k+1}`
 *      ——该式对 `0 ≤ s < 1` **同样成立**（条件 `|s| < 2πN`），故 ζ 在整条
 *      `s ≥ 0` 半轴上**只有一条路径**（没有"eta 变换 / 级数"的分叉）。
 *      朴素级数 `Σ n^{−s}` 在 `s < 1` **不收敛**，是本族最容易踩的坑。
 *      截断项取末项幅值（**估计值**，非可证上界 ⇒ 认证级别 XM_CERT_UNVERIFIED）。
 *
 *      **R2 s < 0 走函数方程**：`ζ(s) = 2^s π^{s−1} sin(πs/2) Γ(1−s) ζ(1−s)`，
 *      其中 `ζ(1−s)` 由 R1 的路径给出（`1−s > 1` ⇒ 良态区）。
 *      **s = 0 不走函数方程**（`sin(0)·ζ(1)` 是 0·∞ 的不定式）⇒ 由 R1 直接给出
 *      `ζ(0) = −1/2`（此时 `(s)_{2k−1} ≡ 0` ⇒ 修正项整体消失 ⇒ 结果精确）。
 *      **rev4 补两条精确值特例**：`s = 0` 直接给 `−1/2` 的**位模式**（R1 的
 *      `Exp(Log(N))` 往返使末位差 1 ulp ⇒ 与"精确值"承诺不符）；`s = −2k`
 *      （k ≥ 1，**平凡零点**）直接给 `0`（函数方程里的 `sin(πs/2)` 在双精度下
 *      是 ~1e−16 的"伪零" ⇒ 逐位相等判据恒红）。
 *
 *      **R3 η(s) = (1 − 2^{1−s})·ζ(s)**（s ≠ 1）；`s = 1` 取极限值 `ln 2`
 *      （该点级数 Σ(−1)^{n−1}/n 收敛到 ln 2 ⇒ 不是不定式）。
 *
 *      **R4 Riemann–Siegel Z 用"函数方程 + Euler–Maclaurin"，不用 Gram 修正项**：
 *      `Z(t) = Re(e^{iθ(t)}·ζ(1/2+it))`，`θ(t) = arg Γ(1/4+it/2) − (t/2)ln π`
 *      （θ 由 **Stirling 展开 + Γ 的递推平移**给出）。
 *      **为什么不用 Riemann–Siegel 主和 + C₀/C₁/C₂ 修正**：那些修正项的系数
 *      在本仓**没有可引用的确定来源** ⇒ 按"禁止编造"的纪律不写进实现；改走
 *      一条**每一步都能自证**的路径（函数方程 + EM）。
 *      **代价（诚实登记）**：① θ(t) ~ (t/2)·ln(t/2) 随 t 增长 ⇒ 双精度下 θ 的
 *      **绝对舍入误差 ~ u·|θ|** ⇒ Z 的相位误差同阶；② 主和的相位 `t·ln(n)` 的
 *      绝对误差 ~ u·t·ln(n) ⇒ Z 的绝对误差 ~ u·t·Σ n^{−1/2}ln(n) ⇒ **随 t 增长**
 *      （t = 40 时 ~5e−13 的**最坏情形上界**，实测 ~1e−14）⇒ 本族的精度档
 *      **按 t 分段**，见 Zeta.h 的 @note。
 *
 *      **R5 rev3：复数 EM 的升阶乘符号（唯一的残留正确性缺口，已修）**：
 *      Euler–Maclaurin 的修正项是 `(B_{2k}/(2k)!)·(s)_{2k−1}·N^{1−s−2k}`，其中
 *      `(s)_m` 是**上升阶乘** s(s+1)⋯(s+m−1)。实数路径一直写的 `s + (m−1)`
 *      （对），**复数路径却写的 `s − (m−1)`** ⇒ 实际累乘 s(s−1)(s−2)⋯ ⇒ 修正项
 *      整体错 ⇒ ζ(1/2+it) 的绝对误差达 1.2e−4（t = 40）而自报界只有 1e−15。
 *      **定位手段**：把复数 EM 整体搬到独立探针里，逐件（主和 / N^{1−s}/(s−1) /
 *      −½N^{−s} / 修正项）与 MPFR 2048 位同公式结果对账 ⇒ 判定是**修正项**出错
 *      （主和与前两项逐位吻合），再由 long double 版复算逐项定位到**升阶乘的
 *      符号**。**修后实测**：与 MPFR 参照逐点对账，Z 的绝对误差 ≤ 1.1e−14
 *      （t ∈ [4.5, 42]），修正项末项 ≤ 5e−25。
 *      **同时修掉的第二个缺口**：自报界**漏了主和的相位误差**（主导项）
 *      ⇒ 修完公式仍违界（实测比值最高 4.8）⇒ 误差模型改为含相位敏感度的
 *      条件数（见 RSZ 函数的误差估计段）。
 *------------------------------------------------------------------------------
 *  依赖:   special/zeta（公共头）、special/common（层内私有超越内核）
 *  导出:   XmSpecial_Zeta、XmSpecial_Eta、XmSpecial_RiemannSiegelZ
 *  不变量: 失败路径不写出参；同一输入两次调用逐位相同
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：ζ 族实现）
 *      2026-10-22  rev4  ① 误差界补**末位表示误差项**（0.5·ulp ⇒ 界覆盖"交付
 *                      值"而非"实数值"，03 篇 §8 范式）；② 补两条**精确值特例**
 *                      （s = 0 ⇒ 精确 −1/2；s = −2k ⇒ 精确 0）
 *      2026-11-15  rev5  **修层内 `Atan2` 的两处语义缺陷（负责人裁定 D-129 /
 *                      D-131）**：① **D-129（有符号零）**：旧判零写 `x == 0.0`
 *                      ⇒ **`-0.0` 与 `+0.0` 同支** ⇒ `atan2(y, −0.0)` 返回
 *                      **±π/2**（应 **±π**，IEEE 754-2019 §9.2.1 ⇒ 差 90°）；且
 *                      `x < 0` 的象限符号用 `y >= 0.0` ⇒ `atan2(−0, x<0)` 返回
 *                      **+π**（应 **−π**）⇒ 判零改**位型**、符号位改 Core 的
 *                      **位型** `Xm_Signbit`（22 篇 §4 / L017）；★ **第三条**：**零结果
 *                      的符号**未随 y（内部累加把 −0 洗成 +0 ⇒ `atan2(−1, +∞)` 得
 *                      **+0**，应 **−0**）⇒ 在 `x > 0` 分支按 y 的符号位给出；
 *                      ② **D-131
 *                      （±Inf 入参）**：旧用 `y / x` ⇒ `Inf/Inf` = **NaN** ⇒
 *                      `atan2(±∞, ±∞)`（有定义）被推成失败 ⇒ 比值改走共享的
 *                      `xm::special::Atan2Ratio`（符号安全的 ±1）。
 *                      ★ **公共 API 签名与 ABI 零漂移**（层内私有核 ⇒ 不触 ABI）。
 *============================================================================*/

#include "XMath/Special/Zeta.h"

#include "Special/Elementary/Internal/XmI_Elementary.hpp"
#include "../Constants/XmI_SpecialCommon.h"

#include <cmath>

namespace {

using xm::sp::Atan;
using xm::sp::Cos;
using xm::sp::Exp;
using xm::sp::Gamma;
using xm::sp::kBernoulliFact;
using xm::sp::kEulerGamma;
using xm::sp::kPi;
using xm::sp::Log;
using xm::sp::Sin;
using xm::special::Dd;
using xm::special::DdToDouble;
using xm::special::ddAdd;
using xm::special::ddDivDouble;
using xm::special::ddMul;
using xm::special::ddMulDouble;
using xm::special::ddSub;
using xm::special::ExpKernelDd;
using xm::special::LogKernel;

/// DD 值的绝对值
/// @param[in] a DD 值
/// @return |a|（DD）
Dd DdAbs(Dd a)
{
    return (a.hi < 0.0) ? ddMulDouble(a, -1.0) : a;
}

/// ζ 的 EM 路径在 `s > 1` 时的求和项数
constexpr int kZetaNBig = 30;

/// ζ 的 EM 路径在 `s > 1` 时的修正项层数
constexpr int kZetaKBig = 12;

/// ζ 的 EM 路径在 `0 <= s < 1` 时的求和项数（`s` 越靠近 1，N 越大越准）
constexpr int kZetaNSmall = 100;

/// ζ 的 EM 路径在 `0 <= s < 1` 时的修正项层数
constexpr int kZetaKSmall = 20;

/// ζ(1/2+it) 的 EM 求和项数下限（`N` 还需满足 `N > t/π`）
constexpr int kZetaTMinN = 16;

/// ζ(1/2+it) 的 EM 修正项层数
/// @note **rev2 修正**：原为 24，**超过 `kBernoulliFact` 的表长（21 项，合法下标 0..20）**
///       ⇒ 读取越界 ⇒ 修正项系数为垃圾值 ⇒ ζ(1/2+it) 的偏差达 1e−4 量级
///       （实测 t=40 时 |Δ| = 1.36e−4）。现取 20（表内最大合法层数）。
constexpr int kZetaTK = 20;

/// θ(t) 的 Stirling 展开项数（平移后要求 `|w| >= 20`）
constexpr int kStirlingTerms = 8;

/// 轻量复数（只需四则与 atan2；本族不引入 <complex>）
struct Cx {
    double re;
    double im;
};

/// 复数加法
/// @param[in] a 左操作数
/// @param[in] b 右操作数
/// @return a + b
inline Cx CxAdd(Cx a, Cx b)
{
    return Cx{a.re + b.re, a.im + b.im};
}

/// 复数减法
/// @param[in] a 左操作数
/// @param[in] b 右操作数
/// @return a − b
inline Cx CxSub(Cx a, Cx b)
{
    return Cx{a.re - b.re, a.im - b.im};
}

/// 复数乘法
/// @param[in] a 左操作数
/// @param[in] b 右操作数
/// @return a·b
inline Cx CxMul(Cx a, Cx b)
{
    return Cx{(a.re * b.re) - (a.im * b.im), (a.re * b.im) + (a.im * b.re)};
}

/// 复数除法
/// @param[in] a 被除数
/// @param[in] b 除数
/// @return a/b
inline Cx CxDiv(Cx a, Cx b)
{
    const double d = (b.re * b.re) + (b.im * b.im);
    return Cx{((a.re * b.re) + (a.im * b.im)) / d, ((a.im * b.re) - (a.re * b.im)) / d};
}

/// 实数乘复数
/// @param[in] s 实因子
/// @param[in] a 复数
/// @return s·a
inline Cx CxScale(double s, Cx a)
{
    return Cx{s * a.re, s * a.im};
}

/// 复数的模
/// @param[in] a 复数
/// @return |a|
inline double CxAbs(Cx a)
{
    return std::sqrt((a.re * a.re) + (a.im * a.im));
}

/// 带两个参数的 atan2（层内内核只给了单参 atan ⇒ 这里用象限判定自建）
/// @param[in] y 纵坐标
/// @param[in] x 横坐标
/// @return atan2(y, x)
double Atan2(double y, double x)
{
    if (x > 0.0) {
        const double a = Atan(xm::special::Atan2Ratio(y, x));
        /* ★ **零结果的符号随 y**（IEEE 754-2019 §9.2.1；与初等函数族**同口径**，
           D-129 族的第三条）⇒ 内部累加会把 −0 洗成 +0 ⇒ 这里按 y 的符号位给出。 */
        if (xm::special::IsZeroBit(a)) {
            return Xm_Signbit(y) ? -0.0 : 0.0;
        }
        return a;
    }
    if (x < 0.0) {
        const double base = Atan(xm::special::Atan2Ratio(y, x));
        /* ⚠ 象限符号取 **y 的符号位**（IEEE 754-2019 §9.2.1：atan2(−0, x<0) = −π；
           而 `-0.0 >= 0.0` 为真 ⇒ 旧写法符号错）⇒ 同 D-129 的族。 */
        return Xm_Signbit(y) ? (base - kPi) : (base + kPi);
    }
    /* ★ **x = −0.0** ⇒ 点在负 x 轴上 ⇒ atan2(y, −0) = **±π**（符号随 y 的符号位）
       （IEEE 754-2019 §9.2.1）⇒ 与 **x = +0.0** 的 ±π/2 **差整整 π/2（90°）**
       ⇒ 旧写法把 −0.0 落到下面的 ±π/2 分支 ⇒ **方向错**（D-129）。
       ⇒ 判零走**位型**并区分符号（22 篇 §4 / L017）。 */
    if (xm::special::IsZeroBit(x)) {
        if (Xm_Signbit(x)) {
            return Xm_Signbit(y) ? -kPi : kPi;
        }
        if (y > 0.0) {
            return 0.5 * kPi;
        }
        if (y < 0.0) {
            return -0.5 * kPi;
        }
        return y; /* atan2(±0, +0) = ±0（符号随 y） */
    }
    return y; /* 理论不可达（x 非零非 NaN 时必被上面的分支接住）；保 ±0 语义 */
}

/// 复数的辐角（主值，落在 (−π, π]）
/// @param[in] a 复数
/// @return arg(a)
inline double CxArg(Cx a)
{
    return Atan2(a.im, a.re);
}

/// Stirling 展开的修正项系数 B_{2k}/(2k(2k−1))（k = 1..8）
constexpr double kStirlingCoef[8] = {1.0 / 12.0,        -1.0 / 360.0,      1.0 / 1260.0,   -1.0 / 1680.0,
                                     1.0 / 1188.0,      -691.0 / 360360.0, 1.0 / 156.0,   -3617.0 / 122400.0};

/// 半个 ULP（**末位表示误差**项）
/// @param[in] v 值
/// @return 0.5·ulp(|v|)（v = 0 ⇒ 0）
/// @note **为什么需要它**：被测路径算出的实数值 r 在**写成 double** 时还要再舍入
///       一次 ⇒ 交付给调用方的 double 与真值之差 ≤ (实数路径误差) + 0.5·ulp。
///       03 篇 §8 的误差界范式要求界覆盖**交付值**，故该项必须计入。
double HalfUlp(double v)
{
    const double a = std::fabs(v);
    if (!(a > 0.0)) {
        return 0.0;
    }
    int e = 0;
    std::frexp(a, &e);                     /* a = m·2^e，m ∈ [1/2,1) ⇒ ulp(a) = 2^{e−53} */
    return std::ldexp(1.0, e - 54);        /* 0.5·ulp(a) */
}

/// 组装"截断 + 舍入"的误差界
/// @param[in] absExtra 绝对误差项
/// @param[in] rel 相对误差项
/// @param[in] value 求得的值
/// @return 误差界
XmErrBound MakeBound(double absExtra, double rel, double value)
{
    XmErrBound b;
    b.abs = absExtra + (rel * std::fabs(value)) + HalfUlp(value);
    b.rel = rel;
    return b;
}

/// ζ(s) 的 Euler–Maclaurin 路径（实数 s；**主和与修正项全部走 DD**）
/// @param[in] s 自变量（s ≠ 1；要求 `|s| < 2πN`）
/// @param[in] n 求和项数
/// @param[in] kTerms 修正项层数
/// @param[out] value ζ(s)
/// @param[out] cond 条件数（Σ|项| / |结果|）
/// @param[out] trunc 截断估计（末项幅值）
/// @param[out] absCorr 修正项的**绝对**舍入误差（Bernoulli 表是双精度）
/// @return 是否成功
/// @note **rev4：为什么主和必须走 DD（0 ≤ s < 1 段的决定性修复）**：
///       `ζ(s) = Σ_{n≤N} n^{−s} + N^{1−s}/(s−1) + …`。在 s < 1 时主和
///       （s = 0.5、N = 100 时 ≈ 18.59）与修正项 `N^{1−s}/(s−1)`（≈ −20）
///       **同量级反号** ⇒ 结果（ζ(0.5) = −1.4604）比被加项小 13 倍 ⇒ 双精度
///       累加的 ~2.7e−15 绝对误差**直接变成 12 ULP**（实测：库值
///       −1.4603545088095842 vs 参照 −1.4603545088095868）。
///       ⇒ 主和、修正项、升阶乘、N 的幂次**全部在 DD 里累加**（DD ≈ 106 bit
///       ⇒ 相消 13 倍后仍余 ~93 bit）⇒ 相对误差 ~1e−27。
/// @note **每一项 `n^{−s}` 也必须 DD**：`n^{−s} = exp(−s·ln n)`；双精度的
///       `ln n` 误差 ~ε·ln n ⇒ 经指数域放大后项的相对误差 ~|s|·ε·ln n
///       ≈ 5e−16 ⇒ 100 项累加仍是 ~1e−15 ⇒ 同样违 8 ULP 档。
///       ⇒ `ln n` 走 `LogKernel`（DD；绝对误差 ≤ kLogDdAbsError = 1e−30，
///       见 XmI_SpecialCommon.h 的推导与 MPFR 256 位实测）、`exp` 走
///       `ExpKernelDd`（相对误差 ≤ kExpDdRelTight = 1e−28）。
bool ZetaEM(double s, int n, int kTerms, double* value, double* cond, double* trunc, double* absCorr)
{
    const Dd sd{s, 0.0};
    Dd sum{0.0, 0.0};
    Dd absSum{0.0, 0.0};  /* Σ|项| */
    Dd absCorrSum{0.0, 0.0}; /* Σ|修正项| */
    for (int i = 1; i <= n; ++i) {
        const double di = static_cast<double>(i);
        const Dd term = ExpKernelDd(ddMulDouble(ddMul(sd, LogKernel(di)), -1.0));
        sum = ddAdd(sum, term);
        absSum = ddAdd(absSum, DdAbs(term));
    }
    const double dn = static_cast<double>(n);
    /* N^{1−s} */
    const Dd nPow = ExpKernelDd(ddMul(ddSub(Dd{1.0, 0.0}, sd), LogKernel(dn)));
    const Dd t2 = ddDivDouble(nPow, s - 1.0); /* N^{1−s}/(s−1) */
    sum = ddAdd(sum, t2);
    absSum = ddAdd(absSum, DdAbs(t2));
    const Dd t3 = ddMulDouble(ddDivDouble(nPow, dn), -0.5); /* −½ N^{−s} */
    sum = ddAdd(sum, t3);
    absSum = ddAdd(absSum, DdAbs(t3));

    /* 修正项：Σ_k [B_{2k}/(2k)!]·(s)_{2k−1}·N^{1−s−2k}
       升阶乘按 m 递推：rising = (s)_m（m 递增）⇒ 只取 m 为奇数的项（m = 2k−1）
       **N 的幂次只在真正消耗一个修正项时下降**（每项降 N²）：
       m = 1（k=1）⇒ N^{1−s−2} = N^{−s−1}；m = 3（k=2）⇒ N^{1−s−4} = N^{−s−3}；
       若在每次 m 迭代都降一次 N²，则 k≥2 的项会被缩小 N^{−2(k−1)} 倍
       （rev2 缺陷：实测 s∈(1,2) 段绝对误差 ~1e−8，最大 1.36e7 ULP）。 */
    Dd rising{1.0, 0.0};   /* (s)_0 */
    Dd npowK = nPow;       /* N^{1−s} */
    Dd lastTerm{0.0, 0.0};
    for (int m = 1; m <= (2 * kTerms) - 1; ++m) {
        rising = ddMulDouble(rising, s + static_cast<double>(m - 1));
        if ((m % 2) == 1) {
            npowK = ddDivDouble(npowK, dn * dn); /* 每消耗一个修正项，指数再降 2 */
            const int k = (m + 1) / 2;
            const Dd coef{kBernoulliFact[k], 0.0};
            const Dd term = ddMul(ddMul(coef, rising), npowK);
            sum = ddAdd(sum, term);
            absSum = ddAdd(absSum, DdAbs(term));
            absCorrSum = ddAdd(absCorrSum, DdAbs(term));
            lastTerm = term;
        }
    }
    const double val = DdToDouble(sum);
    if (!Xm_IsFinite(val)) {
        return false;
    }
    const double mag = std::fabs(val);
    const double aMag = std::fabs(absSum.hi + absSum.lo);
    const double cMag = std::fabs(absCorrSum.hi + absCorrSum.lo);
    *value = val;
    *cond = (mag > 0.0) ? (aMag / mag) : 1.0;
    *trunc = std::fabs(lastTerm.hi + lastTerm.lo);
    /* 修正项的系数是**正确舍入的双精度**（kBernoulliFact 由有理数精确求值后
       转 double）⇒ 每个系数的相对误差 ≤ 0.5·ulp ⇒ 修正项的绝对舍入误差
       ≤ 0.5·ulp·Σ|修正项|（这里按 1e−16 保守计）。 */
    *absCorr = 1.0e-16 * cMag;
    return true;
}

/// ζ 的 EM 路径的误差界（DD 主和 + 截断 + 末位舍入）
/// @param[in] s 自变量
/// @param[in] cond 条件数
/// @param[in] trunc 截断估计
/// @param[in] absCorr 修正项的绝对舍入误差
/// @param[in] v 求得的值
/// @return 误差界
/// @note **相对误差的三个来源**：① 每项 `n^{−s}` 的 DD 误差
///       （exp 的 1e−28 + ln 的 |s|·1e−30）经条件数 cond 放大；
///       ② 修正项系数的双精度舍入（绝对项 absCorr）；
///       ③ **交付值的末位表示误差**（0.5·ulp ⇒ 2ε·|v|）。
XmErrBound ZetaEMBound(double s, double cond, double trunc, double absCorr, double v)
{
    const double relTerm = xm::sp::kExpDdRelTight + (std::fabs(s) * xm::sp::kLogDdAbsError);
    const double rel = (cond * relTerm) + (2.0 * XM_REAL_EPSILON);
    XmErrBound b;
    b.abs = trunc + absCorr + (rel * std::fabs(v)) + HalfUlp(v);
    b.rel = rel;
    return b;
}

/// ζ(s)（s > 1）的内部实现
/// @param[in] s 自变量（s > 1）
/// @param[out] value ζ(s)
/// @param[out] err 误差界
/// @return 是否成功
bool ZetaAboveOne(double s, double* value, XmErrBound* err)
{
    double v = 0.0;
    double cond = 1.0;
    double trunc = 0.0;
    double absCorr = 0.0;
    if (!ZetaEM(s, kZetaNBig, kZetaKBig, &v, &cond, &trunc, &absCorr)) {
        return false;
    }
    *value = v;
    *err = ZetaEMBound(s, cond, trunc, absCorr, v);
    return true;
}

/// ζ(s)（0 ≤ s < 1）的内部实现
/// @param[in] s 自变量（0 ≤ s < 1）
/// @param[out] value ζ(s)
/// @param[out] err 误差界
/// @return 是否成功
bool ZetaBelowOne(double s, double* value, XmErrBound* err)
{
    double v = 0.0;
    double cond = 1.0;
    double trunc = 0.0;
    double absCorr = 0.0;
    if (!ZetaEM(s, kZetaNSmall, kZetaKSmall, &v, &cond, &trunc, &absCorr)) {
        return false;
    }
    *value = v;
    *err = ZetaEMBound(s, cond, trunc, absCorr, v);
    return true;
}

/// ζ(s)（s < 0）的内部实现：函数方程
/// @param[in] s 自变量（s < 0）
/// @param[out] value ζ(s)
/// @param[out] err 误差界
/// @return 是否成功
bool ZetaNegative(double s, double* value, XmErrBound* err)
{
    double z1 = 0.0;
    XmErrBound inner;
    if (!ZetaAboveOne(1.0 - s, &z1, &inner)) {
        return false;
    }
    /* 2^s·π^{s−1}·sin(πs/2)·Γ(1−s)·ζ(1−s) */
    const double ls = Log(2.0);
    const double lp = Log(kPi);
    const double twoPow = Exp(s * ls);
    const double piPow = Exp((s - 1.0) * lp);
    const double sinHalf = Sin(0.5 * kPi * s);
    const double g = Gamma(1.0 - s);
    const double v = twoPow * piPow * sinHalf * g * z1;
    if (!Xm_IsFinite(v)) {
        return false;
    }
    /* 函数方程的相消因子：sin(πs/2) 在偶负整数处应为 0，但双精度下是 ~1e−16
       ⇒ 该点 ζ 的绝对误差 ~ 1e−16·|其余因子| ⇒ 如实计入 abs */
    const double scale = std::fabs(twoPow * piPow * g * z1);
    const double absErr = XM_REAL_EPSILON * scale + inner.abs + HalfUlp(v);
    *value = v;
    err->abs = absErr;
    err->rel = inner.rel + (8.0 * XM_REAL_EPSILON);
    return true;
}

/// θ(t) = arg Γ(1/4 + it/2) − (t/2)·ln π
/// @param[in] t 正的自变量
/// @return θ(t)（只保证模 2π 正确 ⇒ e^{iθ} 正确）
double ThetaArgument(double t)
{
    Cx z{0.25, 0.5 * t};
    const double absZ = CxAbs(z);
    int shift = 0;
    while ((absZ + static_cast<double>(shift)) < 20.0) {
        ++shift;
    }
    /* log Γ(z+n) = (w−1/2)log w − w + ½ln(2π) + Σ_k B_{2k}/(2k(2k−1)·w^{2k−1}) */
    Cx w = z;
    for (int k = 0; k < shift; ++k) {
        w.re += 1.0;
    }
    const double logAbsW = Log(CxAbs(w));
    const double argW = CxArg(w);
    const Cx logW{logAbsW, argW};
    const Cx wHalf{w.re - 0.5, w.im};
    Cx res = CxSub(CxMul(wHalf, logW), w);
    res.re += 0.5 * Log(2.0 * kPi);
    /* Stirling 修正项：B_{2k}/(2k(2k−1))·w^{1−2k} */
    Cx invW = CxDiv(Cx{1.0, 0.0}, w);
    Cx invPow = invW;
    for (int k = 0; k < kStirlingTerms; ++k) {
        if (k > 0) {
            invPow = CxMul(invPow, CxMul(invW, invW));
        }
        res = CxAdd(res, CxScale(kStirlingCoef[k], invPow));
    }
    /* log Γ(z) = log Γ(z+n) − Σ_{k=0}^{n−1} log(z+k) */
    Cx acc = res;
    Cx cur = z;
    for (int k = 0; k < shift; ++k) {
        const double la = Log(CxAbs(cur));
        const Cx lg{la, CxArg(cur)};
        acc = CxSub(acc, lg);
        cur.re += 1.0;
    }
    return acc.im - (0.5 * t * Log(kPi));
}

} /* namespace */

XmStatus XmSpecial_Zeta(double s, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(s)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(s)) {
        return XM_DOMAIN;
    }
    if (s == 1.0) {
        return XM_DOMAIN; /* 极点：ζ(1) 无定义 */
    }

    /* **精确值特例**（rev4）：
     * ① s = 0 ⇒ ζ(0) = −1/2 **精确**。EM 路径虽在数学上给出同一值，但
     *    `N^{1−s}` 走的是 `Exp(Log(N))` 的往返 ⇒ 末位不是精确的 100 ⇒
     *    结果不是 −0.5 的位模式（实测差 1 ulp）⇒ 与公共头的"精确值"承诺不符。
     * ② s = −2k（k ≥ 1）⇒ ζ(−2k) = 0 **精确**（平凡零点）。函数方程里的
     *    `sin(πs/2)` 在双精度下是 ~1e−16 而不是 0 ⇒ 原路径给出 ~1e−16 的
     *    "伪零" ⇒ 逐位相等判据恒红。 */
    if (s == 0.0) {
        *value = -0.5;
        err->abs = HalfUlp(-0.5);
        err->rel = 0.0;
        return XM_OK;
    }
    if (s < 0.0) {
        const double hs = -0.5 * s;
        /* 精确整数性判定（不是"近似相等"的逻辑判断）：hs 必须恰好是整数 */
        if (hs == std::floor(hs)) {
            *value = 0.0;
            err->abs = 0.0;
            err->rel = 0.0;
            return XM_OK;
        }
    }

    if (s > 1.0) {
        double v = 0.0;
        XmErrBound b;
        if (!ZetaAboveOne(s, &v, &b)) {
            return XM_NUMERIC;
        }
        *value = v;
        *err = b;
        return XM_OK;
    }
    if (s >= 0.0) {
        double v = 0.0;
        XmErrBound b;
        if (!ZetaBelowOne(s, &v, &b)) {
            return XM_NUMERIC;
        }
        *value = v;
        *err = b;
        return XM_OK;
    }
    double v = 0.0;
    XmErrBound b;
    if (!ZetaNegative(s, &v, &b)) {
        return XM_NUMERIC;
    }
    *value = v;
    *err = b;
    return XM_OK;
}

XmStatus XmSpecial_Eta(double s, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(s)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(s)) {
        return XM_DOMAIN;
    }
    if (s == 1.0) {
        /* η(1) = Σ(−1)^{n−1}/n = ln 2（该点级数收敛，不是不定式） */
        const double v = Log(2.0);
        *value = v;
        *err = MakeBound(0.0, 4.0 * XM_REAL_EPSILON, v);
        return XM_OK;
    }

    double z = 0.0;
    XmErrBound zerr;
    const XmStatus st = XmSpecial_Zeta(s, &z, &zerr);
    if (st != XM_OK) {
        return st;
    }
    /* 1 − 2^{1−s} */
    const double p = Exp((1.0 - s) * Log(2.0));
    const double factor = 1.0 - p;
    const double v = factor * z;
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }
    /* 相消因子：|1 − 2^{1−s}| 很小（s ≈ 1）时误差放大 ⇒ 如实计入 */
    const double cond = std::fabs(z) / ((std::fabs(factor) > 0.0) ? std::fabs(factor) : 1.0);
    *value = v;
    *err = MakeBound(zerr.abs * std::fabs(factor), zerr.rel + (4.0 * XM_REAL_EPSILON * cond), v);
    return XM_OK;
}

XmStatus XmSpecial_RiemannSiegelZ(double t, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(t)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(t)) {
        return XM_DOMAIN;
    }
    if (t <= 0.0) {
        return XM_DOMAIN;
    }

    /* ζ(1/2+it) 的 EM 路径：N 取 max(下限, t/π + 16) ⇒ `|s| < 2πN` 恒成立 */
    int n = kZetaTMinN;
    const int need = static_cast<int>(t / kPi) + 16;
    if (need > n) {
        n = need;
    }

    /* 主和：Σ_{n=1}^{N} n^{−1/2−it}，用补偿求和压住舍入 */
    double sumRe = 0.0;
    double sumIm = 0.0;
    double compRe = 0.0;
    double compIm = 0.0;
    double absSum = 0.0;   /* Σ n^{−1/2}（求和的条件数权重） */
    double sumLn = 0.0;    /* Σ n^{−1/2}·|ln n|（**相位误差**的权重） */
    for (int i = 1; i <= n; ++i) {
        const double di = static_cast<double>(i);
        const double lg = Log(di);
        const double ph = t * lg;
        const double c = Cos(ph);
        const double s2 = Sin(ph);
        const double amp = 1.0 / std::sqrt(di);
        const double tre = amp * c;
        const double tim = -amp * s2;
        /* Neumaier 补偿求和 */
        const double yRe = tre - compRe;
        const double tRe = sumRe + yRe;
        compRe = (tRe - sumRe) - yRe;
        sumRe = tRe;
        const double yIm = tim - compIm;
        const double tIm = sumIm + yIm;
        compIm = (tIm - sumIm) - yIm;
        sumIm = tIm;
        absSum += amp;
        sumLn += amp * std::fabs(lg);
    }

    const Cx sC{0.5, t};
    const double dn = static_cast<double>(n);
    const double logN = Log(dn);
    const double phaseN = t * logN;
    const double cosN = Cos(phaseN);
    const double sinN = Sin(phaseN);

    /* N^{1−s} = N^{1/2}·e^{−it ln N} */
    const double nPow = std::sqrt(dn);
    const Cx nTerm{nPow * cosN, -nPow * sinN};
    /* N^{1−s}/(s−1) */
    Cx zeta = CxAdd(Cx{sumRe, sumIm}, CxDiv(nTerm, CxSub(sC, Cx{1.0, 0.0})));
    /* −½ N^{−s}，其中 N^{−s} = N^{−1/2}·e^{−it ln N} */
    const double nInv = nPow / dn;
    zeta = CxAdd(zeta, Cx{-0.5 * nInv * cosN, 0.5 * nInv * sinN});

    /* 修正项：Σ_k [B_{2k}/(2k)!]·(s)_{2k−1}·N^{1−s−2k}（升阶乘按 m 递推）
       **N 的幂次只在消耗一个修正项时下降**（同实数路径的 rev2 修正）
       **相位**：N^{1−s−2k} = N^{1/2−2k}·e^{−i t ln N} ⇒ 修正项必须带 e^{−i t ln N}
       （rev2 缺陷：复数路径漏掉了该相位因子 ⇒ Z(t) 的 ζ(1/2+it) 直接错）。
       **rev3 修正（升阶乘的符号）**：`rising` 必须累乘 `s + (m−1)`（**上升阶乘**
       (s)_m = s(s+1)(s+2)⋯），实数路径（ZetaEM）一直是对的；复数路径却写成了
       `s − (m−1)` ⇒ 实际累乘的是 s(s−1)(s−2)⋯ ⇒ 修正项整体错 ⇒ ζ(1/2+it) 的
       绝对误差达 1.2e−4（t = 40），而自报界只有 1e−15 ⇒ **7 处违界**。
       **实测（rev3 修正后）**：与 MPFR 2048 位参照的 Z 逐点对账，绝对误差
       ≤ 1.1e−14（t ∈ [4.5, 42]）；修正项的截断余项（末项幅值）实测 ≤ 5e−25。 */
    Cx rising{1.0, 0.0};
    double npowK = nPow;
    double lastTerm = 0.0;
    double corrAbs = 0.0;   /* Σ |修正项|（修正项自身的舍入权重） */
    for (int m = 1; m <= (2 * kZetaTK) - 1; ++m) {
        rising = CxMul(rising, CxAdd(sC, Cx{static_cast<double>(m - 1), 0.0}));
        if ((m % 2) == 1) {
            npowK /= (dn * dn);
            const int k = (m + 1) / 2;
            /* N^{1/2−2k}·e^{−i t ln N} */
            const Cx nFactor{npowK * cosN, -npowK * sinN};
            const Cx term = CxMul(CxScale(kBernoulliFact[k], rising), nFactor);
            zeta = CxAdd(zeta, term);
            lastTerm = CxAbs(term);
            corrAbs += lastTerm;
        }
    }

    const double theta = ThetaArgument(t);
    const double ct = Cos(theta);
    const double st = Sin(theta);
    /* Z = Re(e^{iθ}·ζ) = cosθ·Re(ζ) − sinθ·Im(ζ) */
    const double v = (ct * zeta.re) - (st * zeta.im);
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }

    /* 误差估计（03 篇 §3.1：上界语义；D-22：有效上界 = max(abs, rel·|value|)）：
       · **相位（主和的主导误差项）**：phase_i = t·ln(i) 的绝对误差上界
         = 乘积舍入（u·|t·ln i|）+ 自研 Log 的相对误差（实测 ≤ 1.14u ⇒ 保守取 2u，
         贡献 t·2u·|ln i|）⇒ δ_i ≤ 3u·t·|ln i|；
         项 i 的误差 ≤ n^{−1/2}·δ_i ⇒ 主和的最坏情形误差 ≤ 3u·t·Σ n^{−1/2}|ln i|
         （**不假设各项误差抵消** ⇒ 这是保守上界，实测比它小约 2 个数量级）。
         **三角归约不贡献这一项**：Cody–Waite 两段归约把 x 精确地拆成
         `fn·(π/2) + r`（`fn·kPi2Hi` 精确 ⇒ `r` 精确）⇒ 归约本身无误差放大，
         只有切比雪夫求值的 1–2u 绝对误差（计入下面的求和项）。
       · 求和舍入 + 三角求值：u·Σ|项|（补偿求和后仍按此计）
       · 修正项的升阶乘：相对误差随步数累积（≈ 40u）⇒ 按 100u·Σ|修正项| 计
       · **相位（θ）**：θ 的绝对舍入 ≤ u·(|θ| + 64)（64 覆盖 Stirling 递推平移的
         常数项）⇒ 对 Z 的影响 ≤ |δθ|·|ζ|
       · 截断：末个修正项的幅值（rev3 修正后实测 ≤ 5e−25 ⇒ 可忽略，但如实计入）。 */
    const double thetaAbs = std::fabs(theta);
    const double zmag = CxAbs(zeta);
    const double phaseErr = 3.0 * XM_REAL_EPSILON * t * sumLn;
    const double sumErr = XM_REAL_EPSILON * absSum;
    const double corrErr = 100.0 * XM_REAL_EPSILON * corrAbs;
    const double thetaErr = XM_REAL_EPSILON * (thetaAbs + 64.0) * zmag;
    /* 相对分量：条件数含**相位敏感度**（t·Σ n^{−1/2}|ln n| / |ζ|）
       —— 只用求和的条件数会漏掉相位放大（rev3 的自报界违界根因之一）。 */
    const double cond = (absSum + (t * sumLn) + corrAbs + (2.0 * zmag)) / ((zmag > 0.0) ? zmag : 1.0);
    *value = v;
    *err = MakeBound(lastTerm + phaseErr + sumErr + corrErr + thetaErr,
                     XM_REAL_EPSILON * (cond + 2.0), v);
    return XM_OK;
}
