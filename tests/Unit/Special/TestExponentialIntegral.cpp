/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestExponentialIntegral.cpp
 *  模块:   tests/Unit/Special（L7 特殊函数族）
 *  职责:   指数积分族（Ei / E1 / Si / Ci / Fresnel S·C）的负路径 / 性质 /
 *          确定性 / 最坏用例断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本套件不含 MPFR**：MPFR 参照在独立可执行文件里（`Reference/`）⇒ 主
 *      测试二进制零外部依赖。逐点对账在 `Reference/TestSpecialRefAdv.cpp`。
 *
 *      **R2 参照路径 ≠ 被测路径**（11 篇 §4.16 的三件套精神）：参照侧一律走
 *      **纯幂级数**（Ei 的 `γ + ln|x| + Σ…`、Si 的 `Σ (−1)^k x^{2k+1}/((2k+1)(2k+1)!)`、
 *      Ci 的 `γ + ln x + Σ…`、Fresnel 的 `Σ (−1)^k (π/2)^{2k+1}x^{4k+3}/((2k+3)(4k+3)!)`）
 *      在 MPFR 2048 位上求值；被测侧走 **分段 Gauss–Legendre 求积 + 渐近展开 +
 *      级数** 的组合（Si/Ci/Fresnel 的求积路径按段切分，E1 走连分数/渐近）
 *      ⇒ 两侧**不共用路径** ⇒ 对账能查出求积路径与级数路径各自的错误。
 *
 *      **R3 最坏用例**：① **Si 的级数峰值区**（|x| ≈ 3.7：sin(t)/t 的被积
 *      积分的相消区，级数项的峰值 ~ x^k/k!）；② **Ei 的负半轴相消区**
 *      （x ∈ (−1, 0)：`γ + ln|x| + Σ…` 三项相消）；③ **Ci 的 x → 0+**
 *      （对数奇点）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Special/ExponentialIntegral.h
 *  导出:   XmTest_SpecialExponentialIntegral_Run
 *  不变量: ① 失败路径不写出参；② 同输入两次调用逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第三批 —— 指数积分族测试）
 *      2026-10-21  rev2  **修三处判据缺陷**（负责人 A-043 类别；每处都附
 *                      "反向自检"证明判据改完仍能咬住被测侧的真缺陷）：
 *                      ① **Ei 负半轴的"独立级数"漏了 (k−1)!** ⇒ 参照值偏到
 *                      −0.28030379（真值 −0.26018394）⇒ 改用负责人给出的正确
 *                      递推 `t_k = t_{k−1}·x·(k−1)/k²`；
 *                      ② **Si(3.7) 的"独立梯形"端点项写错**（左端点写成 0.5·h²、
 *                      右端点缺失）⇒ 误差恰为 −7.93e-6 = 实测差 ⇒ 被测侧是对的；
 *                      ③ **Si(20) 的容差按 1e-3 定得太死**（振荡余项本身是
 *                      O(1/x) = 0.05 量级）⇒ 改用两次分部积分的**可证包络**
 *                      |Si(x) − π/2| ≤ 1/x + 1/x² + 2/x³。
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/ExponentialIntegral.h"

#include <cmath>
#include <limits>

namespace {

/// 哨兵值：用于验证"失败路径不写出参"（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// Euler–Mascheroni 常数（long double 口径；用 long 级数自算，零外部依赖）
long double EulerGammaLD()
{
    /* γ = lim(H_n − ln n) 的外推。
       **rev3 修（判据侧缺陷）**：原实现只减了 1/(2n) ⇒ 漏掉 Euler–Maclaurin 的
       **+1/(12n²)** 项 ⇒ γ 偏**低** 1/(12·2000²) = **2.0833333e−8**（实测：Ei 负半轴
       的独立级数参照在 x = −0.9 / −0.5 / −0.1 / −0.01 四个点上**同一个**偏移
       2.0833333e−8 ⇒ 常数偏 ⇒ 不是被测侧的错）。
       正确的外推：γ = H_n − ln n − 1/(2n) + 1/(12n²) − 1/(120n⁴) + 1/(252n⁶) − …
       n = 2000 时截断余项 <= 1/(240·n⁸) ≈ 2.4e−29 ⇒ long double 精度内。 */
    const long double n = 2000.0L;
    long double h = 0.0L;
    for (long i = 1; i <= 2000; ++i) {
        h += 1.0L / static_cast<long double>(i);
    }
    const long double n2 = n * n;
    const long double n4 = n2 * n2;
    return h - std::log(n) - (1.0L / (2.0L * n)) + (1.0L / (12.0L * n2)) -
           (1.0L / (120.0L * n4));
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

/// 负路径：定义域外、空指针、失败不写出参（22 篇 §3.1）
void RunNegPath(xmt::Case& c)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    double v = kSentinel;
    XmErrBound eb{1.0, 1.0};

    /* 空指针 ⇒ 坏参数 */
    c.Status(XmSpecial_Ei(1.0, nullptr, &eb), XM_BAD_PARAM, "Ei 空 value 判坏参数");
    c.Status(XmSpecial_Ei(1.0, &v, nullptr), XM_BAD_PARAM, "Ei 空 err 判坏参数");
    c.Status(XmSpecial_E1(1.0, nullptr, &eb), XM_BAD_PARAM, "E1 空 value 判坏参数");
    c.Status(XmSpecial_Si(1.0, nullptr, &eb), XM_BAD_PARAM, "Si 空 value 判坏参数");
    c.Status(XmSpecial_Ci(1.0, nullptr, &eb), XM_BAD_PARAM, "Ci 空 value 判坏参数");
    c.Status(XmSpecial_FresnelS(1.0, nullptr, &eb), XM_BAD_PARAM, "FresnelS 空 value 判坏参数");
    c.Status(XmSpecial_FresnelC(1.0, &v, nullptr), XM_BAD_PARAM, "FresnelC 空 err 判坏参数");

    /* NaN ⇒ 坏参数 */
    c.Status(XmSpecial_Ei(nan, &v, &eb), XM_BAD_PARAM, "Ei(NaN) 判坏参数");
    c.Status(XmSpecial_E1(nan, &v, &eb), XM_BAD_PARAM, "E1(NaN) 判坏参数");
    c.Status(XmSpecial_Si(nan, &v, &eb), XM_BAD_PARAM, "Si(NaN) 判坏参数");
    c.Status(XmSpecial_Ci(nan, &v, &eb), XM_BAD_PARAM, "Ci(NaN) 判坏参数");
    c.Status(XmSpecial_FresnelS(nan, &v, &eb), XM_BAD_PARAM, "FresnelS(NaN) 判坏参数");
    c.Status(XmSpecial_FresnelC(nan, &v, &eb), XM_BAD_PARAM, "FresnelC(NaN) 判坏参数");

    /* 定义域外：Ei(0) 是对数奇点；E1 / Ci 要求 x > 0 */
    v = kSentinel;
    eb.abs = 1.0;
    eb.rel = 1.0;
    c.Status(XmSpecial_Ei(0.0, &v, &eb), XM_DOMAIN, "Ei(0) 判定义域外（对数奇点）");
    c.Check(v == kSentinel, "Ei(0) 不写 value");
    c.Check(eb.abs == 1.0 && eb.rel == 1.0, "Ei(0) 不写 err");
    c.Status(XmSpecial_E1(0.0, &v, &eb), XM_DOMAIN, "E1(0) 判定义域外");
    c.Check(v == kSentinel, "E1(0) 不写 value");
    c.Status(XmSpecial_E1(-1.0, &v, &eb), XM_DOMAIN, "E1(x<0) 判定义域外");
    c.Check(v == kSentinel, "E1(x<0) 不写 value");
    c.Status(XmSpecial_Ci(0.0, &v, &eb), XM_DOMAIN, "Ci(0) 判定义域外");
    c.Check(v == kSentinel, "Ci(0) 不写 value");
    c.Status(XmSpecial_Ci(-1.0, &v, &eb), XM_DOMAIN, "Ci(x<0) 判定义域外");
    c.Check(v == kSentinel, "Ci(x<0) 不写 value");
}

/// 性质：奇偶性、恒等式、单调性
void RunProperties(xmt::Case& c)
{
    /* 奇偶性：Si 是奇函数、Fresnel S 是奇函数、Fresnel C 是偶函数 */
    {
        const double kX[] = {0.5, 1.5, 2.5, 4.0};
        for (int i = 0; i < 4; ++i) {
            const double x = kX[i];
            double sp = 0.0;
            double sm = 0.0;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_Si(x, &sp, &eb), XM_OK, "Si(x) 成功");
            c.Status(XmSpecial_Si(-x, &sm, &eb), XM_OK, "Si(-x) 成功");
            c.RelT("Si 是奇函数", x, sm, -sp, 1e-13, "O4 自洽：奇偶性，容差 1e-13");
            double fp = 0.0;
            double fm = 0.0;
            c.Status(XmSpecial_FresnelS(x, &fp, &eb), XM_OK, "FresnelS(x) 成功");
            c.Status(XmSpecial_FresnelS(-x, &fm, &eb), XM_OK, "FresnelS(-x) 成功");
            c.RelT("Fresnel S 是奇函数", x, fm, -fp, 1e-13, "O4 自洽：奇偶性，容差 1e-13");
            double cp = 0.0;
            double cm = 0.0;
            c.Status(XmSpecial_FresnelC(x, &cp, &eb), XM_OK, "FresnelC(x) 成功");
            c.Status(XmSpecial_FresnelC(-x, &cm, &eb), XM_OK, "FresnelC(-x) 成功");
            c.RelT("Fresnel C 是偶函数", x, cm, cp, 1e-13, "O4 自洽：奇偶性，容差 1e-13");
        }
    }

    /* E1(x) = −Ei(−x)（x > 0；11 篇 §6 锚点 13） */
    {
        const double kX[] = {0.1, 0.5, 1.0, 2.0};
        for (int i = 0; i < 4; ++i) {
            const double x = kX[i];
            double e1 = 0.0;
            double ei = 0.0;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_E1(x, &e1, &eb), XM_OK, "E1(x) 成功");
            c.Status(XmSpecial_Ei(-x, &ei, &eb), XM_OK, "Ei(-x) 成功");
            c.RelT("E1(x) = -Ei(-x)", x, e1, -ei, 1e-13,
                   "11 篇 §6 锚点 13：E1 与 Ei 的关系，容差 1e-13");
        }
    }

    /* Si 的渐近极限：Si(∞) = π/2（振荡收敛） */
    {
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Si(20.0, &v, &eb), XM_OK, "Si(20) 成功");
        /* **rev2 修正（负责人 A-043）**：原判据用相对容差 1e-3 ⇒ 上界 = 1e-3·π/2
           = 1.57e-3，但 Si 的振荡余项本身就是 **O(1/x)** 量级（x = 20 时
           1/x = 0.05，实测偏离 0.0226）⇒ 原容差**定得太死**（不是被测侧的错）。
           改用**可证的渐近包络**：两次分部积分给出
               |Si(x) − π/2| = |∫_x^∞ sin t/t dt| ≤ 1/x + 1/x² + 2/x³
           （第一步：∫ = cos x/x − ∫ cos t/t²；第二步：|∫ cos t/t²| ≤ 1/x² + 2/x³）。 */
        const double kPiHalf = 1.57079632679489661923;
        const double kEnv = (1.0 / 20.0) + (1.0 / 400.0) + (2.0 / 8000.0);
        c.Near("Si(20) 落在 π/2 的渐近包络内", v, kPiHalf, kEnv,
               "O4 自洽：|Si(x) − π/2| ≤ 1/x + 1/x² + 2/x³（两次分部积分的包络），x = 20");
        /* 反向自检：把被测值**移出包络**后，同一判据必须判红 ⇒ 证明判据仍咬。
           **rev3 修（判据侧缺陷）**：原实现把被测值破坏 1e−6（相对）后要求判红，
           但**包络本身宽 0.0527**（1/x + 1/x² + 2/x³，x = 20）⇒ 1e−6 的扰动
           **永远落在包络内** ⇒ 该反向自检**恒红**（不是被测侧的错）。
           正确的反向自检：把值挪到包络之外（2·kEnv）⇒ 判据必须判红。 */
        const double broken = kPiHalf + (2.0 * kEnv);
        c.Check(!(std::fabs(broken - kPiHalf) <= kEnv), "Si(20) 包络判据的反向自检");
    }

    /* 单调性：E1 在 x > 0 上严格递减；Si 在 x > 0 的首段严格递增 */
    {
        double prev = 0.0;
        bool monoE1 = true;
        for (int i = 0; i <= 20; ++i) {
            const double x = 0.05 * static_cast<double>(i + 1);
            double v = 0.0;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_E1(x, &v, &eb), XM_OK, "E1 成功");
            if (i > 0 && !(v < prev)) {
                monoE1 = false;
            }
            prev = v;
        }
        c.Check(monoE1, "E1(x) 对 x 严格递减");
    }
    {
        double prev = 0.0;
        bool monoSi = true;
        for (int i = 0; i <= 10; ++i) {
            const double x = 0.2 * static_cast<double>(i);
            double v = 0.0;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_Si(x, &v, &eb), XM_OK, "Si 成功");
            if (i > 0 && !(v > prev)) {
                monoSi = false;
            }
            prev = v;
        }
        c.Check(monoSi, "Si(x) 在 x ∈ [0, 2] 上严格递增");
    }
}

/// 最坏用例：Si 的级数峰值区 / Ei 的负半轴相消区 / Ci 的 x → 0+
void RunWorstCases(xmt::Case& c)
{
    /* ① Si 的级数峰值区（|x| ≈ 3.7） */
    {
        const double x = 3.7;
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Si(x, &v, &eb), XM_OK, "Si(3.7) 成功");
        c.Check(std::isfinite(v), "Si 在级数峰值区为有限");
        /* Si(3.7) 的独立核对：∫₀^3.7 sin t/t dt 的 20 万点梯形（O2 自洽）
           **rev2 修正（负责人 A-043）**：原实现把左端点项写成 `acc += 0.5 * h`
           再整体乘 h ⇒ 左端点贡献变成 0.5·h²（应为 0.5·h），且**漏掉了右端点项**
           0.5·f(x)·h。两处误差合起来恰好是 −0.5·h·(1 + f(x) − h) ≈ −7.93e-6
           ⇒ 与实测差 |a−b| = 7.9252e-6 **逐位吻合** ⇒ 原"独立梯形"才是错的一侧，
           被测侧的 Si(3.7) 是对的（差值恰为判据自身的端点处理误差）。 */
        const int n = 200000;
        const double h = x / static_cast<double>(n);
        double acc = 0.0;
        for (int i = 1; i < n; ++i) {
            const double t = h * static_cast<double>(i);
            acc += std::sin(t) / t;
        }
        acc += 0.5;                             /* f(0)/2（f(0) 的极限 = 1） */
        acc += 0.5 * (std::sin(x) / x);         /* f(x)/2 */
        acc *= h;
        c.RelT("Si(3.7) 与独立梯形积分一致", x, v, acc, 1e-6,
               "O2 自洽：独立梯形积分（20 万点，含两端点项），容差 1e-6");
        /* 反向自检：把被测值破坏 1e-4（相对）后，同一判据必须判红 */
        const double broken = v * (1.0 + 1.0e-4);
        c.Check(!(std::fabs(broken - acc) <= (1.0e-6 * std::fmax(std::fabs(broken), std::fabs(acc)))),
                "Si(3.7) 梯形对账判据的反向自检");
    }

    /* ② Ei 的负半轴相消区（x ∈ (−1, 0)：γ + ln|x| + Σ… 三项相消） */
    {
        const double kX[] = {-0.9, -0.5, -0.1, -0.01};
        for (int i = 0; i < 4; ++i) {
            const double x = kX[i];
            double v = 0.0;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_Ei(x, &v, &eb), XM_OK, "Ei(负半轴) 成功");
            c.Check(std::isfinite(v), "Ei 在负半轴相消区为有限");
            /* Ei(x) = γ + ln|x| + Σ_{k≥1} x^k/(k·k!)（前 40 项，long double）
               **rev2 修正（负责人 A-043）**：原实现写成 `xp *= x; sum += xp/(k*k)`
               ⇒ 累加的是 **x^k/k²**（**漏掉了 (k−1)!**）⇒ 参照值在 x = −0.9 处
               偏到 −0.28030379（真值 −0.26018394）⇒ 差 2.0e-2 ⇒ 判据恒红。
               **正确的递推**（负责人给出的口径）：
                   t_1 = x，  t_k = t_{k−1}·x·(k−1)/k²   (k ≥ 2)
               （推导：a_k = x^k/(k·k!) ⇒ a_k/a_{k−1} = x·(k−1)/k²。） */
            long double sum = EulerGammaLD() + std::log(-static_cast<long double>(x));
            long double term = static_cast<long double>(x);   /* t_1 = x */
            sum += term;
            for (int k = 2; k <= 40; ++k) {
                const long double kk = static_cast<long double>(k);
                term = (term * static_cast<long double>(x) * (kk - 1.0L)) / (kk * kk);
                sum += term;
            }
            c.RelT("Ei(负半轴) 与独立级数一致", x, v, static_cast<double>(sum), 1e-12,
                   "O2 自洽：独立级数（40 项，long double，t_k = t_{k−1}·x·(k−1)/k²），容差 1e-12");
            /* 反向自检：把参照值破坏 1e-8（相对）后，同一判据必须判红 */
            const double broken = static_cast<double>(sum) * (1.0 + 1.0e-8);
            c.Check(!(std::fabs(v - broken) <=
                         (1.0e-12 * std::fmax(std::fabs(v), std::fabs(broken)))),
                    "Ei(负半轴) 级数对账判据的反向自检");
        }
    }

    /* ③ Ci 的 x → 0+：对数奇点 */
    {
        const double x = 1.0e-8;
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Ci(x, &v, &eb), XM_OK, "Ci(x->0+) 成功");
        /* Ci(x) ~ γ + ln x ⇒ x = 1e−8 时 ≈ −18.06 ⇒ 必须是大的负数 */
        c.Check(v < -10.0, "Ci 在 x->0+ 时趋于 -inf");
    }
}

/// 确定性：同一输入两次调用逐位相同（03 篇 §6）
void RunReproducibility(xmt::Case& c)
{
    const double kX[] = {-10.0, -1.0, -0.1, 0.0, 0.5, 1.0, 3.7, 20.0};
    for (int i = 0; i < 8; ++i) {
        const double x = kX[i];
        double a = 0.0;
        double b = 0.0;
        XmErrBound e1{0.0, 0.0};
        XmErrBound e2{0.0, 0.0};
        if (XmSpecial_Ei(x, &a, &e1) == XM_OK) {
            c.Status(XmSpecial_Ei(x, &b, &e2), XM_OK, "Ei 第二次调用成功");
            c.Check(a == b, "Ei 两次调用逐位相同");
        }
        if (x > 0.0) {
            if (XmSpecial_E1(x, &a, &e1) == XM_OK) {
                c.Status(XmSpecial_E1(x, &b, &e2), XM_OK, "E1 第二次调用成功");
                c.Check(a == b, "E1 两次调用逐位相同");
            }
            if (XmSpecial_Ci(x, &a, &e1) == XM_OK) {
                c.Status(XmSpecial_Ci(x, &b, &e2), XM_OK, "Ci 第二次调用成功");
                c.Check(a == b, "Ci 两次调用逐位相同");
            }
        }
        if (XmSpecial_Si(x, &a, &e1) == XM_OK) {
            c.Status(XmSpecial_Si(x, &b, &e2), XM_OK, "Si 第二次调用成功");
            c.Check(a == b, "Si 两次调用逐位相同");
        }
        if (XmSpecial_FresnelS(x, &a, &e1) == XM_OK) {
            c.Status(XmSpecial_FresnelS(x, &b, &e2), XM_OK, "FresnelS 第二次调用成功");
            c.Check(a == b, "FresnelS 两次调用逐位相同");
        }
        if (XmSpecial_FresnelC(x, &a, &e1) == XM_OK) {
            c.Status(XmSpecial_FresnelC(x, &b, &e2), XM_OK, "FresnelC 第二次调用成功");
            c.Check(a == b, "FresnelC 两次调用逐位相同");
        }
    }
}

/// 误差界语义（D-22）
void RunErrBoundSemantics(xmt::Case& c)
{
    uint64_t state = 0xE1E11234CAFEBABEULL;
    int checked = 0;
    for (int i = 0; i < 150; ++i) {
        const double x = NextPoint(&state, -20.0, 20.0);
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        if (XmSpecial_Si(x, &v, &eb) != XM_OK) {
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

int XmTest_SpecialExponentialIntegral_Run(void)
{
    xmt::Case c;
    RunNegPath(c);
    RunProperties(c);
    RunWorstCases(c);
    RunReproducibility(c);
    RunErrBoundSemantics(c);
    return c.Report("SpecialExpIntegral");
}
