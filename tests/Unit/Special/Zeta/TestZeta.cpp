/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestZeta.cpp
 *  模块:   tests/Unit/Special（L7 特殊函数族）
 *  职责:   ζ 族（ζ / η / Riemann–Siegel Z）的负路径 / 性质 / 确定性 /
 *          最坏用例断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本套件不含 MPFR**：MPFR 参照在独立可执行文件里（`Reference/`）⇒ 主
 *      测试二进制零外部依赖。逐点对账在 `Reference/TestSpecialRefAdv.cpp`。
 *
 *      **R2 参照路径 ≠ 被测路径**（11 篇 §4.16 的三件套精神）：参照侧对实 s
 *      用 **MPFR 内建的 `mpfr_zeta`**（正确舍入）、对 η 用 **mpfr_zeta + 因子**、
 *      对复 s 用 **Euler 变换的交错级数**；被测侧一律走 **Euler–Maclaurin**
 *      （主和 + 修正项）⇒ 两条完全不同的路径 ⇒ 对账能查出 EM 公式的错误
 *      （**本套件的存在价值恰在这里**：ζ(1/2+it) 的复数 EM 路径曾把上升阶乘
 *      写成 s·(s−1)·(s−2)⋯，值错 1.2e−4 而自报界只有 1e−15）。
 *
 *      **R3 最坏用例**：① **s = 0 与 s = 1 附近**（s = 0 是 ζ 的精确值 −1/2；
 *      s = 1 是极点 ⇒ XM_DOMAIN；s = 1 ± 1e−8 是相消区）；② **s = 0 的
 *      负半轴延拓**（s = −2 ⇒ 精确 0；s = −1 ⇒ −1/12）；③ **Z(t) 的零点
 *      邻域**（t = 14.134725141734693… 是 ζ 的第一个零点 ⇒ Z ≈ 0 ⇒ 相对
 *      误差放大）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Special/Zeta.h
 *  导出:   XmTest_SpecialZeta_Run
 *  不变量: ① 失败路径不写出参；② 同输入两次调用逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第三批 —— ζ 族测试）
 *      2026-10-22  rev2  判据修正两处（**均为判据侧缺陷**，附推导）：
 *                      ① s = 1 附近的"发散"判据由 `|ζ| > 1e6` 改为与渐近式
 *                         `ζ(s) = 1/(s−1) + γ + O(s−1)` 直接对账（|差| ≤ 1e−3）
 *                         —— 原阈值在 s = 1 ∓ 1e−6 处恰落在真值**内侧**
 *                         （真值 999999.42 < 1e6）⇒ 恒红；
 *                      ② 函数方程在**平凡零点**（s = −4）处改用绝对口径
 *                         —— 右端 `sin(πs/2)` 在浮点下是伪零 ⇒ 相对判据不适用。
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/Zeta.h"

#include <cmath>
#include <limits>

namespace {

/// 哨兵值：用于验证"失败路径不写出参"（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// ζ 的第一个非平凡零点（高精度字面量；用于 Z 的零点邻域用例）
constexpr double kFirstZero = 14.134725141734693790457251983562470270784257115699243175685;

/// Euler–Mascheroni 常数 γ（**只用于 s→1 的渐近式核对**，不进公共 API）
/// @note 取自库内 `XmSpecial_ConstEuler` 的十进制真值串（120 位小数）的**前 100 位**
///       ⇒ 与被测族共用同一个常量真值，不引入新的外部依赖。
/// @note **为什么截到 100 位**：完整字面量（121 位小数）单行长 127 ⇒ 违 120 列
///       行宽（lint L003）；本常量只用于 `|ζ − (1/(s−1)+γ)| < 1e−3` 的量级核对
///       ⇒ 100 位（远超所需的有效位）不影响任何判定，且**仍是真值的前缀**。
constexpr double kEulerGamma =
    0.5772156649015328606065120900824024310421593359399235988057672348848677267776646709369470632917467495;

/// long double 的 Γ（Lanczos g=7 / n=9 近似）
/// @note **只用于函数方程的性质核对**（O4 自洽），不进公共 API；用 `exp/log`
///       而非 `pow`（22 篇：禁 `pow(x, 整数)`）。
/// @note 反射分支处理 z < 0.5（含负半轴上的 Γ(1−s)）。
long double GammaLanczosLD(long double z)
{
    static const long double kC[9] = {0.99999999999980993L,    676.5203681218851L,
                                      -1259.1392167224028L,     771.32342877765313L,
                                      -176.61502916214059L,     12.507343278686905L,
                                      -0.13857109526572012L,   9.9843695780195716e-6L,
                                      1.5056327351493116e-7L};
    const long double pi = 3.14159265358979323846264338327950288419716939937510L;
    if (z < 0.5L) {
        return pi / (std::sin(pi * z) * GammaLanczosLD(1.0L - z));
    }
    const long double zz = z - 1.0L;
    long double x = kC[0];
    for (int i = 1; i < 9; ++i) {
        x += kC[i] / (zz + static_cast<long double>(i));
    }
    const long double t = zz + 7.5L;
    return std::sqrt(2.0L * pi) * std::exp((zz + 0.5L) * std::log(t)) * std::exp(-t) * x;
}

/// 可复现的伪随机点（splitmix64）
double NextPoint(uint64_t* state, double lo, double hi)
{
    *state += 0x9E3779B97F4A7C15ULL;
    uint64_t z = *state;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z = z ^ (z >> 31);
    const double u = static_cast<double>(z >> 11) / 9007199254740992.0;
    return lo + u * (hi - lo);
}

/// 负路径：极点、定义域外、空指针、失败不写出参（22 篇 §3.1）
void RunNegPath(xmt::Case& c)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    double v = kSentinel;
    XmErrBound eb{1.0, 1.0};

    /* 空指针 ⇒ 坏参数 */
    c.Status(XmSpecial_Zeta(2.0, nullptr, &eb), XM_BAD_PARAM, "Zeta 空 value 判坏参数");
    c.Status(XmSpecial_Zeta(2.0, &v, nullptr), XM_BAD_PARAM, "Zeta 空 err 判坏参数");
    c.Status(XmSpecial_Eta(2.0, nullptr, &eb), XM_BAD_PARAM, "Eta 空 value 判坏参数");
    c.Status(XmSpecial_RiemannSiegelZ(2.0, nullptr, &eb), XM_BAD_PARAM, "Z(t) 空 value 判坏参数");
    c.Status(XmSpecial_RiemannSiegelZ(2.0, &v, nullptr), XM_BAD_PARAM, "Z(t) 空 err 判坏参数");

    /* NaN ⇒ 坏参数 */
    c.Status(XmSpecial_Zeta(nan, &v, &eb), XM_BAD_PARAM, "Zeta(NaN) 判坏参数");
    c.Status(XmSpecial_Eta(nan, &v, &eb), XM_BAD_PARAM, "Eta(NaN) 判坏参数");
    c.Status(XmSpecial_RiemannSiegelZ(nan, &v, &eb), XM_BAD_PARAM, "Z(t=NaN) 判坏参数");

    /* 定义域外：ζ(1) 是极点（不返回 ±inf 冒充结果） */
    v = kSentinel;
    eb.abs = 1.0;
    eb.rel = 1.0;
    c.Status(XmSpecial_Zeta(1.0, &v, &eb), XM_DOMAIN, "Zeta(1) 判定义域外（极点）");
    c.Check(v == kSentinel, "Zeta(1) 不写 value");
    c.Check(eb.abs == 1.0 && eb.rel == 1.0, "Zeta(1) 不写 err");

    /* Z(t) 只在 t > 0 有定义（t = 0 是极点） */
    c.Status(XmSpecial_RiemannSiegelZ(0.0, &v, &eb), XM_DOMAIN, "Z(0) 判定义域外");
    c.Check(v == kSentinel, "Z(0) 不写 value");
    c.Status(XmSpecial_RiemannSiegelZ(-1.0, &v, &eb), XM_DOMAIN, "Z(t<0) 判定义域外");
    c.Check(v == kSentinel, "Z(t<0) 不写 value");

    /* ±Inf 入参 ⇒ 定义域外 */
    const double inf = std::numeric_limits<double>::infinity();
    c.Status(XmSpecial_Zeta(inf, &v, &eb), XM_DOMAIN, "Zeta(+Inf) 判定义域外");
    c.Check(v == kSentinel, "Zeta(+Inf) 不写 value");
    c.Status(XmSpecial_RiemannSiegelZ(inf, &v, &eb), XM_DOMAIN, "Z(t=+Inf) 判定义域外");
    c.Check(v == kSentinel, "Z(t=+Inf) 不写 value");

    /* ★ 2026-10-24（V2-004）：公共头补登记 `XM_DOMAIN` 后，把「±Inf ⇒ 值域外」
     * 的行为**锁进断言**（此前 Eta 的 ±Inf 路径**零覆盖**）⇒ 头注释与实现不得漂移。 */
    v = kSentinel;
    eb.abs = 1.0;
    eb.rel = 1.0;
    c.Status(XmSpecial_Eta(inf, &v, &eb), XM_DOMAIN, "Eta(+Inf) 判定义域外");
    c.Check(v == kSentinel, "Eta(+Inf) 不写 value");
    c.Check(eb.abs == 1.0 && eb.rel == 1.0, "Eta(+Inf) 不写 err");
    c.Status(XmSpecial_Eta(-inf, &v, &eb), XM_DOMAIN, "Eta(-Inf) 判定义域外");
    c.Check(v == kSentinel, "Eta(-Inf) 不写 value");
    c.Check(eb.abs == 1.0 && eb.rel == 1.0, "Eta(-Inf) 不写 err");
    c.Status(XmSpecial_Zeta(-inf, &v, &eb), XM_DOMAIN, "Zeta(-Inf) 判定义域外");
    c.Check(v == kSentinel, "Zeta(-Inf) 不写 value");
    c.Status(XmSpecial_RiemannSiegelZ(-inf, &v, &eb), XM_DOMAIN, "Z(t=-Inf) 判定义域外");
    c.Check(v == kSentinel, "Z(t=-Inf) 不写 value");
}

/// 精确值与恒等式（11 篇 §6 锚点 14 / 18）
void RunExactValues(xmt::Case& c)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};

    /* ζ(0) = −1/2（精确值，逐位相等） */
    c.Status(XmSpecial_Zeta(0.0, &v, &eb), XM_OK, "Zeta(0) 成功");
    c.Check(v == -0.5, "ζ(0) = -1/2（逐位相等）");

    /* ζ(−2) = 0（精确值，逐位相等） */
    c.Status(XmSpecial_Zeta(-2.0, &v, &eb), XM_OK, "Zeta(-2) 成功");
    c.Check(v == 0.0, "ζ(-2) = 0（逐位相等）");

    /* ζ(−1) = −1/12 */
    c.Status(XmSpecial_Zeta(-1.0, &v, &eb), XM_OK, "Zeta(-1) 成功");
    c.Rel("ζ(-1) = -1/12", v, -1.0 / 12.0, 1e-15, "11 篇 §6 锚点 14：容差 1e-15");

    /* ζ(2) = π²/6、ζ(4) = π⁴/90、ζ(6) = π⁶/945 */
    {
        const long double pi = 3.14159265358979323846264338327950288419716939937510L;
        const long double p2 = pi * pi;
        const long double p4 = p2 * p2;
        const long double p6 = p4 * p2;
        c.Status(XmSpecial_Zeta(2.0, &v, &eb), XM_OK, "Zeta(2) 成功");
        c.Rel("ζ(2) = π²/6", v, static_cast<double>(p2 / 6.0L), 1e-14,
              "11 篇 §6 锚点 14：容差 1e-14");
        c.Status(XmSpecial_Zeta(4.0, &v, &eb), XM_OK, "Zeta(4) 成功");
        c.Rel("ζ(4) = π⁴/90", v, static_cast<double>(p4 / 90.0L), 1e-14,
              "11 篇 §6 锚点 14：容差 1e-14");
        c.Status(XmSpecial_Zeta(6.0, &v, &eb), XM_OK, "Zeta(6) 成功");
        c.Rel("ζ(6) = π⁶/945", v, static_cast<double>(p6 / 945.0L), 1e-14,
              "11 篇 §6 锚点 14：容差 1e-14");
    }

    /* η(1) = ln 2（级数路径；11 篇 §6 锚点 18） */
    c.Status(XmSpecial_Eta(1.0, &v, &eb), XM_OK, "Eta(1) 成功");
    c.Rel("η(1) = ln 2", v, 0.69314718055994530941723212145817656807550013436026, 1e-15,
          "11 篇 §6 锚点 18：容差 1e-15");

    /* η(−1) = 1/4（**延拓路径**；两条路径都被覆盖） */
    c.Status(XmSpecial_Eta(-1.0, &v, &eb), XM_OK, "Eta(-1) 成功");
    c.Check(v == 0.25, "η(-1) = 1/4（逐位相等）");

    /* η 与 ζ 的关系：η(s) = (1 − 2^{1−s})·ζ(s) */
    {
        const double kS[] = {0.5, 2.0, 3.0, -0.5, -3.0};
        for (int i = 0; i < 5; ++i) {
            const double s = kS[i];
            double z = 0.0;
            double e = 0.0;
            XmErrBound eb1{0.0, 0.0};
            c.Status(XmSpecial_Zeta(s, &z, &eb1), XM_OK, "Zeta(s) 成功");
            c.Status(XmSpecial_Eta(s, &e, &eb1), XM_OK, "Eta(s) 成功");
            const long double factor =
                1.0L - std::exp((1.0L - static_cast<long double>(s)) *
                                std::log(2.0L));
            c.RelT("η(s) = (1 − 2^(1−s))·ζ(s)", s, e, static_cast<double>(factor * z), 1e-13,
                   "O4 自洽：η 与 ζ 的关系，容差 1e-13");
        }
    }
}

/// 性质：单调性、渐近一致性、函数方程
void RunProperties(xmt::Case& c)
{
    /* ζ(s) 对 s > 1 严格递减 */
    {
        double prev = 0.0;
        bool mono = true;
        for (int i = 0; i <= 20; ++i) {
            const double s = 1.25 + (0.25 * static_cast<double>(i));
            double v = 0.0;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_Zeta(s, &v, &eb), XM_OK, "Zeta 成功");
            if (i > 0 && !(v < prev)) {
                mono = false;
            }
            prev = v;
        }
        c.Check(mono, "ζ(s) 对 s > 1 严格递减");
    }

    /* 函数方程：ζ(s) = 2^s·π^(s−1)·sin(πs/2)·Γ(1−s)·ζ(1−s)（s < 0） */
    {
        const double kS[] = {-0.5, -1.0, -2.5, -4.0};
        for (int i = 0; i < 4; ++i) {
            const double s = kS[i];
            double z = 0.0;
            double zc = 0.0;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_Zeta(s, &z, &eb), XM_OK, "Zeta(s) 成功");
            c.Status(XmSpecial_Zeta(1.0 - s, &zc, &eb), XM_OK, "Zeta(1-s) 成功");
            const long double sl = static_cast<long double>(s);
            const long double pi = 3.14159265358979323846264338327950288419716939937510L;
            /* Γ(1−s) 用 long double 的 Lanczos 近似（O2 自洽，仅用于性质核对） */
            const long double g = GammaLanczosLD(1.0L - sl);
            const long double rhs = std::exp(sl * std::log(2.0L)) *
                                   std::exp((sl - 1.0L) * std::log(pi)) *
                                   std::sin(pi * sl / 2.0L) * g * static_cast<long double>(zc);
            /* **rev2 判据修正**：s = −4 是**平凡零点**（ζ(−4) = 0）⇒ 右端的
             * `sin(πs/2)` 在浮点下只能是 ~1e−22 的"伪零"⇒ **相对判据在真值本身
             * 为 0 处不适用**（0 与 1e−22 的相对差恒为 1）⇒ 那是判据侧缺陷。
             * 现按右端的量级分流：右端在浮点下不可分辨于 0 ⇒ 用**绝对判据**
             * （1e−18，覆盖"右端的伪零 + 被测的精确 0"）；否则用相对判据。 */
            const double rhsD = static_cast<double>(rhs);
            if (std::fabs(rhsD) < 1.0e-15) {
                c.NearT("函数方程 ζ(s) = 2^s π^(s-1) sin(πs/2) Γ(1-s) ζ(1-s)（平凡零点，绝对口径）",
                        s, z, rhsD, 1.0e-18, "O4 自洽：平凡零点上右端浮点不可分辨 ⇒ 绝对口径 1e-18");
            } else {
                c.RelT("函数方程 ζ(s) = 2^s π^(s-1) sin(πs/2) Γ(1-s) ζ(1-s)", s, z,
                       rhsD, 1e-12, "O4 自洽：函数方程，容差 1e-12");
            }
        }
    }
}

/// 最坏用例：s = 1 附近 / 负半轴延拓 / Z 的零点邻域
void RunWorstCases(xmt::Case& c)
{
    /* ① s = 1 附近：极点邻域的相消区 */
    {
        const double kS[] = {1.0 + 1.0e-8, 1.0 - 1.0e-8, 0.999999, 1.000001};
        for (int i = 0; i < 4; ++i) {
            const double s = kS[i];
            double v = 0.0;
            XmErrBound eb{0.0, 0.0};
            const XmStatus st = XmSpecial_Zeta(s, &v, &eb);
            c.StatusT("Zeta 在 s=1 附近成功", s, st, XM_OK);
            c.Check(std::isfinite(v), "ζ 在 s=1 附近为有限");
            /* ζ(s) = 1/(s−1) + γ − γ₁(s−1) + …（Laurence 展开）
             * **rev2 修判据**：原判据是 `|ζ| > 1e6`，但 s = 1 − 1e−6 时
             * ζ = −1e6 + 0.5772… ⇒ |ζ| = 999999.42 **< 1e6** ⇒ 判据在真值
             * 恰好落在阈值内侧时恒红 ⇒ 那是判据侧缺陷。
             * 现改为**与渐近式直接对账**：|ζ − (1/(s−1) + γ)| ≤ 1e−3。
             * 该判据仍能咬住真缺陷：若 ζ 的极点项、γ 项或符号有一处错，
             * 偏差会是 O(1) 量级（1/(s−1) ~ 1e6 ⇒ 相对 1e−6）⇒ 必然越界。 */
            const double asym = (1.0 / (s - 1.0)) + kEulerGamma;
            c.Check(std::fabs(v - asym) < 1.0e-3, "ζ 在 s=1 附近符合 1/(s−1)+γ 的渐近式");
        }
    }

    /* ② 负半轴延拓：ζ(−n) 的精确零与闭式 */
    {
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        for (int n = 2; n <= 8; n += 2) {
            c.Status(XmSpecial_Zeta(-static_cast<double>(n), &v, &eb), XM_OK, "Zeta(-n) 成功");
            c.Check(v == 0.0, "ζ(-2k) = 0（逐位相等）");
        }
    }

    /* ③ Z(t) 的零点邻域：t = ζ 的第一个零点 ⇒ Z ≈ 0（相对误差放大区） */
    {
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_RiemannSiegelZ(kFirstZero, &v, &eb), XM_OK, "Z(第一个零点) 成功");
        c.Check(std::fabs(v) < 1.0e-6, "Z 在 ζ 的第一个零点处 ≈ 0");
        /* 零点附近 ±1e−3 处 Z 仍很小（零点是一阶零点 ⇒ Z' ≠ 0） */
        double vp = 0.0;
        double vm = 0.0;
        c.Status(XmSpecial_RiemannSiegelZ(kFirstZero + 1.0e-3, &vp, &eb), XM_OK, "Z(t0+δ) 成功");
        c.Status(XmSpecial_RiemannSiegelZ(kFirstZero - 1.0e-3, &vm, &eb), XM_OK, "Z(t0-δ) 成功");
        c.Check(std::fabs(vp) < 1.0e-2, "Z 在零点附近保持很小（一阶零点）");
    }
}

/// 确定性：同一输入两次调用逐位相同（03 篇 §6）
void RunReproducibility(xmt::Case& c)
{
    const double kS[] = {-4.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, 10.0};
    for (int i = 0; i < 8; ++i) {
        const double s = kS[i];
        double a = 0.0;
        double b = 0.0;
        XmErrBound e1{0.0, 0.0};
        XmErrBound e2{0.0, 0.0};
        if (XmSpecial_Zeta(s, &a, &e1) == XM_OK) {
            c.Status(XmSpecial_Zeta(s, &b, &e2), XM_OK, "Zeta 第二次调用成功");
            c.Check(a == b, "Zeta 两次调用逐位相同");
        }
        if (XmSpecial_Eta(s, &a, &e1) == XM_OK) {
            c.Status(XmSpecial_Eta(s, &b, &e2), XM_OK, "Eta 第二次调用成功");
            c.Check(a == b, "Eta 两次调用逐位相同");
        }
    }
    const double kT[] = {1.0, 5.0, 14.0, 20.0, 40.0};
    for (int i = 0; i < 5; ++i) {
        const double t = kT[i];
        double a = 0.0;
        double b = 0.0;
        XmErrBound e1{0.0, 0.0};
        XmErrBound e2{0.0, 0.0};
        c.Status(XmSpecial_RiemannSiegelZ(t, &a, &e1), XM_OK, "Z(t) 第一次调用成功");
        c.Status(XmSpecial_RiemannSiegelZ(t, &b, &e2), XM_OK, "Z(t) 第二次调用成功");
        c.Check(a == b, "Z(t) 两次调用逐位相同");
    }
}

/// 误差界语义（D-22）：有效上界 = max(abs, rel·|value|)
void RunErrBoundSemantics(xmt::Case& c)
{
    uint64_t state = 0x2E2E1234CAFEBABEULL;
    int checked = 0;
    for (int i = 0; i < 150; ++i) {
        const double s = NextPoint(&state, -10.0, 10.0);
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        if (XmSpecial_Zeta(s, &v, &eb) != XM_OK) {
            continue;
        }
        ++checked;
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "误差界的两个分量皆非负");
        const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
        c.Check(effective >= 0.0 && std::isfinite(effective), "有效上界为有限非负量");
    }
    c.Check(checked > 120, "随机点上覆盖了足够多的成功点");
}

} /* namespace */

int XmTest_SpecialZeta_Run(void)
{
    xmt::Case c;
    RunNegPath(c);
    RunExactValues(c);
    RunProperties(c);
    RunWorstCases(c);
    RunReproducibility(c);
    RunErrBoundSemantics(c);
    return c.Report("SpecialZeta");
}
