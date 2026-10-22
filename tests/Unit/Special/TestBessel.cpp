/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestBessel.cpp
 *  模块:   tests/Unit/Special（L7 特殊函数族）
 *  职责:   Bessel 族（J / I / K / Y）的负路径 / 性质 / 确定性 / 最坏用例断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本套件不含 MPFR**：MPFR 参照在独立可执行文件里（`Reference/`）⇒ 主
 *      测试二进制零外部依赖（ADR-3：零强制外部依赖）。本套件负责负路径、性质、
 *      确定性、最坏用例；**逐点对账在 `Reference/TestSpecialRefAdv.cpp`**。
 *
 *      **R2 参照路径 ≠ 被测路径**（11 篇 §4.16 的三件套精神）：参照侧对一般阶
 *      J 走 **0F1 级数**、对 K 走 **调和数级数 / 反射恒等式**、对 Y 走
 *      **反射公式（MPFR 2048 位）**；被测侧走 **级数 + 渐近 + 递推 + 积分表示**
 *      （J/Y 用 `J_ν = (1/π)∫_0^π cos(ντ − x·sinτ)dτ` 的分段 Gauss–Legendre
 *      积分路径）⇒ 两侧**不共用任何一条数值路径** ⇒ 对账能查出公式级错误。
 *
 *      **R3 最坏用例**（11 篇 §4.16 的中间那件）：① **ν → 0 邻域**
 *      （Y 的反射式在 ν → 0 处是两个大数之差 ⇒ 固有相消）；② **大 x**
 *      （x = 1e3：相位 ντ − x·sinτ 的绝对舍入 ~u·x ⇒ 相对误差下限 ~u·x^{3/2}）；
 *      ③ **x → 0+**（x = 1e−8：J/Y 的级数峰值区，K 的对数奇点邻域）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Special/Bessel.h
 *  导出:   XmTest_SpecialBessel_Run
 *  不变量: ① 失败路径不写出参；② 同输入两次调用逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第三批 —— Bessel 族测试）
 *      2026-10-22  rev2  **修 3 条假命题断言**（容差一律未动，断言改后更强）：
 *                     ① I 的"偶性"⇒ 真恒等式 I_{−ν} = I_ν + (2/π)sin(πν)K_ν；
 *                     ② J 递推的**下标笔误**（j1+j2 ⇒ j0+j2）；
 *                     ③ K 对 ν 的单调性方向反了（递减 ⇒ **递增**）。
 *                     三条的判定依据：库侧值与 MPFR 参照**逐位相同** ⇒ 被测侧无错
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/Bessel.h"

#include <cmath>
#include <limits>

namespace {

/// 哨兵值：用于验证"失败路径不写出参"（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// π（测试侧局部常量；不依赖层内私有头）
constexpr double kTestPi = 3.14159265358979323846;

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

/// 负路径：定义域外、空指针、失败不写出参（22 篇 §3.1）
void RunNegPath(xmt::Case& c)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    double v = kSentinel;
    XmErrBound eb{1.0, 1.0};

    /* NaN 入参 ⇒ 坏参数（03 篇 §5.1） */
    c.Status(XmSpecial_BesselJ(nan, 1.0, &v, &eb), XM_BAD_PARAM, "BesselJ(NaN,·) 判坏参数");
    c.Status(XmSpecial_BesselJ(0.0, nan, &v, &eb), XM_BAD_PARAM, "BesselJ(·,NaN) 判坏参数");
    c.Status(XmSpecial_BesselI(nan, 1.0, &v, &eb), XM_BAD_PARAM, "BesselI(NaN,·) 判坏参数");
    c.Status(XmSpecial_BesselK(nan, 1.0, &v, &eb), XM_BAD_PARAM, "BesselK(NaN,·) 判坏参数");
    c.Status(XmSpecial_BesselY(nan, 1.0, &v, &eb), XM_BAD_PARAM, "BesselY(NaN,·) 判坏参数");

    /* 空指针 ⇒ 坏参数 */
    c.Status(XmSpecial_BesselJ(0.0, 1.0, nullptr, &eb), XM_BAD_PARAM, "BesselJ 空 value 判坏参数");
    c.Status(XmSpecial_BesselJ(0.0, 1.0, &v, nullptr), XM_BAD_PARAM, "BesselJ 空 err 判坏参数");
    c.Status(XmSpecial_BesselI(0.0, 1.0, nullptr, &eb), XM_BAD_PARAM, "BesselI 空 value 判坏参数");
    c.Status(XmSpecial_BesselK(0.0, 1.0, &v, nullptr), XM_BAD_PARAM, "BesselK 空 err 判坏参数");
    c.Status(XmSpecial_BesselY(0.0, 1.0, nullptr, &eb), XM_BAD_PARAM, "BesselY 空 value 判坏参数");

    /* 失败不写出参：每次失败前都重置哨兵，失败后必须仍是哨兵 */
    v = kSentinel;
    eb.abs = 1.0;
    eb.rel = 1.0;
    c.Status(XmSpecial_BesselY(0.0, -1.0, &v, &eb), XM_DOMAIN, "BesselY(x<0) 判定义域外");
    c.Check(v == kSentinel, "BesselY(x<0) 不写 value");
    c.Check(eb.abs == 1.0 && eb.rel == 1.0, "BesselY(x<0) 不写 err");
    c.Status(XmSpecial_BesselK(0.0, 0.0, &v, &eb), XM_DOMAIN, "BesselK(x=0) 判定义域外");
    c.Check(v == kSentinel, "BesselK(x=0) 不写 value");
    c.Status(XmSpecial_BesselK(0.0, -1.0, &v, &eb), XM_DOMAIN, "BesselK(x<0) 判定义域外");
    c.Check(v == kSentinel, "BesselK(x<0) 不写 value");
    c.Status(XmSpecial_BesselJ(0.5, -1.0, &v, &eb), XM_DOMAIN, "BesselJ(非整数阶, x<0) 判定义域外");
    c.Check(v == kSentinel, "BesselJ(非整数阶, x<0) 不写 value");
    c.Status(XmSpecial_BesselJ(-1.0, 0.0, &v, &eb), XM_DOMAIN, "BesselJ(ν<0, x=0) 判定义域外");
    c.Check(v == kSentinel, "BesselJ(ν<0, x=0) 不写 value");
    c.Status(XmSpecial_BesselI(-1.0, 0.0, &v, &eb), XM_DOMAIN, "BesselI(ν<0, x=0) 判定义域外");
    c.Check(v == kSentinel, "BesselI(ν<0, x=0) 不写 value");

    /* ±Inf 入参：定义域外（不返回 ±inf 冒充结果） */
    const double inf = std::numeric_limits<double>::infinity();
    c.Status(XmSpecial_BesselJ(0.0, inf, &v, &eb), XM_DOMAIN, "BesselJ(x=+Inf) 判定义域外");
    c.Check(v == kSentinel, "BesselJ(x=+Inf) 不写 value");
    c.Status(XmSpecial_BesselY(0.0, inf, &v, &eb), XM_DOMAIN, "BesselY(x=+Inf) 判定义域外");
    c.Check(v == kSentinel, "BesselY(x=+Inf) 不写 value");
}

/// 端点与特殊值：J_0(0) = 1、I_0(0) = 1、ν > 0 时 J_ν(0) = 0
void RunEndpoints(xmt::Case& c)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    c.Status(XmSpecial_BesselJ(0.0, 0.0, &v, &eb), XM_OK, "BesselJ(0,0) 成功");
    c.Check(v == 1.0, "J_0(0) = 1（逐位相等）");
    c.Status(XmSpecial_BesselI(0.0, 0.0, &v, &eb), XM_OK, "BesselI(0,0) 成功");
    c.Check(v == 1.0, "I_0(0) = 1（逐位相等）");
    c.Status(XmSpecial_BesselJ(2.5, 0.0, &v, &eb), XM_OK, "BesselJ(ν>0,0) 成功");
    c.Check(v == 0.0, "J_ν(0) = 0（ν>0，逐位相等）");
    c.Status(XmSpecial_BesselI(2.5, 0.0, &v, &eb), XM_OK, "BesselI(ν>0,0) 成功");
    c.Check(v == 0.0, "I_ν(0) = 0（ν>0，逐位相等）");
}

/// 性质：奇偶关系、递推关系、单调性
void RunProperties(xmt::Case& c)
{
    /* J_{−n}(x) = (−1)^n J_n(x)（整数阶） */
    for (int n = 0; n <= 4; ++n) {
        const double x = 1.7;
        double jp = 0.0;
        double jm = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_BesselJ(static_cast<double>(n), x, &jp, &eb), XM_OK, "BesselJ(n) 成功");
        c.Status(XmSpecial_BesselJ(-static_cast<double>(n), x, &jm, &eb), XM_OK, "BesselJ(-n) 成功");
        const double expect = ((n % 2) == 0) ? jp : -jp;
        c.RelT("J_{-n}(x) = (-1)^n J_n(x)", x, jm, expect, 1e-14,
               "11 篇 §6 锚点 5：奇偶关系，容差 1e-14");
    }

    /* I_{−ν}(x) = I_ν(x) + (2/π)·sin(πν)·K_ν(x)
     * **rev2：原断言 "I_{−ν}(x) = I_ν(x)" 是假命题**（I 不是 ν 的偶函数；
     * 偶的是 K）。探针（build/wave/probe_selftest.cpp）用 MPFR 参照逐点核：
     * 库侧 I(2.75,1.3) = I(−2.75,1.3) 与参照**逐位相同** ⇒ 被测侧对、判据错。
     * 真关系（反射恒等式）：I_{−ν} − I_ν = (2/π)·sin(πν)·K_ν
     * ⇒ 改断言为该恒等式（**比原断言更强**：它同时约束 I 与 K 两个族）。
     * 实测 |差| = 1.11e−15，容差界（1e−13 相对）= 1.03e−13 ⇒ 有 ~90 倍裕度。 */
    {
        const double nu = 2.75;
        const double x = 1.3;
        double ip = 0.0;
        double im = 0.0;
        double kp = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_BesselI(nu, x, &ip, &eb), XM_OK, "BesselI(ν) 成功");
        c.Status(XmSpecial_BesselI(-nu, x, &im, &eb), XM_OK, "BesselI(-ν) 成功");
        c.Status(XmSpecial_BesselK(nu, x, &kp, &eb), XM_OK, "BesselK(ν) 成功");
        const double rhs = ip + ((2.0 / kTestPi) * std::sin(kTestPi * nu) * kp);
        c.RelT("I_{-nu}(x) = I_nu(x) + (2/pi) sin(pi nu) K_nu(x)", x, im, rhs, 1e-13,
               "rev2：反射恒等式（真命题），容差 1e-13");
    }

    /* K_ν = K_{−ν}（任意实阶） */
    {
        const double nu = 2.75;
        const double x = 1.3;
        double kp = 0.0;
        double km = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_BesselK(nu, x, &kp, &eb), XM_OK, "BesselK(ν) 成功");
        c.Status(XmSpecial_BesselK(-nu, x, &km, &eb), XM_OK, "BesselK(-ν) 成功");
        c.RelT("K_{-nu}(x) = K_nu(x)", x, km, kp, 1e-13, "11 篇 §6 锚点 5：偶性，容差 1e-13");
    }

    /* 递推关系：J_{ν+1}(x) + J_{ν−1}(x) = (2ν/x)·J_ν(x) */
    {
        const double nu = 1.25;
        const double x = 2.5;
        double j0 = 0.0;
        double j1 = 0.0;
        double j2 = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_BesselJ(nu - 1.0, x, &j0, &eb), XM_OK, "BesselJ(ν-1) 成功");
        c.Status(XmSpecial_BesselJ(nu, x, &j1, &eb), XM_OK, "BesselJ(ν) 成功");
        c.Status(XmSpecial_BesselJ(nu + 1.0, x, &j2, &eb), XM_OK, "BesselJ(ν+1) 成功");
        const double rhs = ((2.0 * nu) / x) * j1;
        /* **rev2：修正下标笔误**——原代码比较的是 j1 + j2（J_ν + J_{ν+1}），
         * 而恒等式左端应是 j0 + j2（J_{ν−1} + J_{ν+1}）；j1 + j2 = rhs 等价于
         * 要求 J_{ν+1} = 0（在本例 ν=1.25、x=2.5 ⇒ (2ν/x) = 1 ⇒ rhs = j1）。
         * 探针实测：库侧 j0 + j2 与 rhs **逐位相同**（差 = 0），被测侧无错。 */
        c.RelT("J_{nu+1} + J_{nu-1} = (2nu/x) J_nu", x, j0 + j2, rhs, 1e-12,
               "O4 自洽：三项递推，容差 1e-12");
    }

    /* 单调性：K_ν(x) 对 ν **单调递增**（x > 0 固定、ν ≥ 0）
     * **rev2：原断言"单调递减"是假命题**——K 是 ν 的**偶**函数（K_ν = K_{−ν}）
     * ⇒ ν = 0 是极小点；又 K_ν(x) 是 ν² 的**凸**函数（DLMF 10.41）
     * ⇒ 对 ν ≥ 0 严格递增。探针（build/wave/probe_kmono.cpp）实测
     * x = 0.05 / 0.5 / 2 / 12 四条曲线在 ν = 0…2 上**逐点严格递增**，
     * 且库侧值与 MPFR 参照**逐位相同** ⇒ 被测侧对、判据错。 */
    {
        const double x = 2.0;
        double prev = 0.0;
        bool mono = true;
        for (int i = 0; i <= 8; ++i) {
            const double nu = 0.25 * static_cast<double>(i);
            double k = 0.0;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_BesselK(nu, x, &k, &eb), XM_OK, "BesselK 成功");
            if (i > 0 && !(k > prev)) {
                mono = false;
            }
            prev = k;
        }
        c.Check(mono, "K_nu(x) 对 nu 单调递增（x=2）");
    }

    /* 单调性：I_ν(x) 对 ν 单调递减（x > 0 固定） */
    {
        const double x = 2.0;
        double prev = 0.0;
        bool mono = true;
        for (int i = 0; i <= 8; ++i) {
            const double nu = 0.25 * static_cast<double>(i);
            double iv = 0.0;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_BesselI(nu, x, &iv, &eb), XM_OK, "BesselI 成功");
            if (i > 0 && !(iv < prev)) {
                mono = false;
            }
            prev = iv;
        }
        c.Check(mono, "I_nu(x) 对 nu 单调递减（x=2）");
    }
}

/// 最坏用例：ν → 0 邻域 / 大 x / x → 0+
void RunWorstCases(xmt::Case& c)
{
    /* ① ν → 0 邻域（Y 的固有相消区）：值必须有限，且误差界如实放大 */
    const double kNearZero[] = {0.0, 1.0e-3, -1.0e-3, 0.1, -0.1, 1.0e-6};
    for (int i = 0; i < 6; ++i) {
        const double nu = kNearZero[i];
        const double x = 2.0;
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        const XmStatus st = XmSpecial_BesselY(nu, x, &v, &eb);
        c.StatusT("Y 在 nu->0 邻域成功", nu, st, XM_OK);
        c.Check(std::isfinite(v), "Y 在 nu->0 邻域的值为有限");
        /* 良态对照：nu = 0.5 的界应显著小于 nu = 1e-3 的界（放大是"如实"的） */
        if (i == 1) {
            double w = 0.0;
            XmErrBound eb2{0.0, 0.0};
            c.Status(XmSpecial_BesselY(0.5, x, &w, &eb2), XM_OK, "Y(0.5) 成功");
            const double e1 = std::fmax(eb.abs, eb.rel * std::fabs(v));
            const double e2 = std::fmax(eb2.abs, eb2.rel * std::fabs(w));
            c.Check(e1 >= e2, "nu->0 邻域的误差界如实放大（不小于良态点）");
        }
    }

    /* ② 大 x：相位舍入的固有下限（J/Y 的相对误差 ~u·x^{3/2}） */
    {
        const double x = 1.0e3;
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_BesselJ(0.5, x, &v, &eb), XM_OK, "BesselJ 大 x 成功");
        c.Check(std::isfinite(v), "J 在 x=1e3 处为有限");
        /* 渐近一致性：J_ν(x) ~ sqrt(2/(πx))·cos(x − νπ/2 − π/4)
           ⇒ 大 x 下 J 的**包络**不超过 sqrt(2/(πx)) */
        const double envelope = std::sqrt(2.0 / (3.14159265358979323846 * x));
        c.Check(std::fabs(v) <= envelope * 1.0001, "大 x 下 |J_nu| 不超过渐近包络");
    }

    /* ③ x → 0+：级数峰值区（Y 的对数发散邻域） */
    {
        const double x = 1.0e-8;
        double yv = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_BesselY(0.0, x, &yv, &eb), XM_OK, "BesselY 小 x 成功");
        /* Y_0(x) ~ (2/π)·ln(x/2) ⇒ x → 0 时 Y_0 → −∞ ⇒ 必须是大的负数 */
        c.Check(yv < 0.0, "Y_0 在 x->0+ 时为负且趋于 −inf");
        double kv = 0.0;
        XmErrBound eb2{0.0, 0.0};
        c.Status(XmSpecial_BesselK(0.0, x, &kv, &eb2), XM_OK, "BesselK 小 x 成功");
        c.Check(kv > 0.0, "K_0 在 x->0+ 时为正且趋于 +inf");
    }
}

/// 确定性：同一输入两次调用逐位相同（03 篇 §6）
void RunReproducibility(xmt::Case& c)
{
    const double kNu[] = {0.0, 0.5, 2.25, -1.5};
    const double kX[] = {1e-8, 0.5, 3.0, 40.0, 1.0e3};
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 5; ++j) {
            const double nu = kNu[i];
            const double x = kX[j];
            double a = 0.0;
            double b = 0.0;
            XmErrBound e1{0.0, 0.0};
            XmErrBound e2{0.0, 0.0};
            if (XmSpecial_BesselJ(nu, x, &a, &e1) == XM_OK) {
                c.Status(XmSpecial_BesselJ(nu, x, &b, &e2), XM_OK, "BesselJ 第二次调用成功");
                c.Check(a == b, "BesselJ 两次调用逐位相同");
            }
            if (XmSpecial_BesselI(nu, x, &a, &e1) == XM_OK) {
                c.Status(XmSpecial_BesselI(nu, x, &b, &e2), XM_OK, "BesselI 第二次调用成功");
                c.Check(a == b, "BesselI 两次调用逐位相同");
            }
            if (x > 0.0) {
                if (XmSpecial_BesselK(nu, x, &a, &e1) == XM_OK) {
                    c.Status(XmSpecial_BesselK(nu, x, &b, &e2), XM_OK, "BesselK 第二次调用成功");
                    c.Check(a == b, "BesselK 两次调用逐位相同");
                }
                if (XmSpecial_BesselY(nu, x, &a, &e1) == XM_OK) {
                    c.Status(XmSpecial_BesselY(nu, x, &b, &e2), XM_OK, "BesselY 第二次调用成功");
                    c.Check(a == b, "BesselY 两次调用逐位相同");
                }
            }
        }
    }
}

/// 误差界语义（D-22）：有效上界 = max(abs, rel·|value|)；两个分量皆非负
void RunErrBoundSemantics(xmt::Case& c)
{
    uint64_t state = 0xB055E12026C0FFEEULL;
    int checked = 0;
    for (int i = 0; i < 200; ++i) {
        const double nu = NextPoint(&state, -3.0, 3.0);
        const double x = NextPoint(&state, 1e-3, 50.0);
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        if (XmSpecial_BesselJ(nu, x, &v, &eb) != XM_OK) {
            continue;
        }
        ++checked;
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "误差界的两个分量皆非负");
        const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
        c.Check(effective >= 0.0, "有效上界（max(abs, rel*|value|)）非负");
        c.Check(std::isfinite(effective), "有效上界为有限值");
    }
    c.Check(checked > 150, "随机点上覆盖了足够多的成功点");
}

} /* namespace */

int XmTest_SpecialBessel_Run(void)
{
    xmt::Case c;
    RunNegPath(c);
    RunEndpoints(c);
    RunProperties(c);
    RunWorstCases(c);
    RunReproducibility(c);
    RunErrBoundSemantics(c);
    return c.Report("SpecialBessel");
}
