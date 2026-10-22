/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestHypergeometric.cpp
 *  模块:   tests/Unit/Special（L7 特殊函数族）
 *  职责:   超几何族（1F1 / 2F1 / 2F2）的负路径 / 性质 / 确定性 / 最坏用例断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本套件不含 MPFR**：MPFR 参照在独立可执行文件里（`Reference/`）⇒ 主
 *      测试二进制零外部依赖。逐点对账在 `Reference/TestSpecialRefAdv.cpp`。
 *
 *      **R2 参照路径 ≠ 被测路径**（11 篇 §4.16 的三件套精神）：参照侧一律走
 *      **纯幂级数** `Σ (a)_k(b)_k/((c)_k(d)_k)·x^k/k!`（MPFR 2048 位，
 *      逐项在 MPFR 里算升阶乘）；被测侧走 **级数 + 变换（Pfaff / Euler）
 *      + 连乘式 + 渐近** 四条路径的组合 ⇒ 两侧**不共用路径** ⇒ 对账能查出
 *      公式级错误（尤其是"变换"路径的分支选择与连乘式的终止判据）。
 *
 *      **R3 最坏用例**：① **|x| → 1**（2F1 在 x = 1 的收敛边界；
 *      x = 1 − 1e−12 时级数的项峰值与相消最烈）；② **大 |x|**（1F1 在
 *      x = 100 时的指数增长与渐近切换）；③ **终止型**（a 或 b 为负整数 ⇒
 *      级数终止 ⇒ 必须是**精确的多项式值**）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Special/Hypergeometric.h
 *  导出:   XmTest_SpecialHypergeometric_Run
 *  不变量: ① 失败路径不写出参；② 同输入两次调用逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第三批 —— 超几何族测试）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/Hypergeometric.h"

#include <cmath>
#include <limits>

namespace {

/// 哨兵值：用于验证"失败路径不写出参"（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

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
    c.Status(XmSpecial_Hyp1F1(1.0, 2.0, 0.5, nullptr, &eb), XM_BAD_PARAM, "Hyp1F1 空 value 判坏参数");
    c.Status(XmSpecial_Hyp1F1(1.0, 2.0, 0.5, &v, nullptr), XM_BAD_PARAM, "Hyp1F1 空 err 判坏参数");
    c.Status(XmSpecial_Hyp2F1(1.0, 2.0, 3.0, 0.5, nullptr, &eb), XM_BAD_PARAM, "Hyp2F1 空 value 判坏参数");
    c.Status(XmSpecial_Hyp2F2(1.0, 2.0, 3.0, 4.0, 0.5, nullptr, &eb), XM_BAD_PARAM, "Hyp2F2 空 value 判坏参数");
    c.Status(XmSpecial_Hyp2F2(1.0, 2.0, 3.0, 4.0, 0.5, &v, nullptr), XM_BAD_PARAM, "Hyp2F2 空 err 判坏参数");

    /* NaN ⇒ 坏参数 */
    c.Status(XmSpecial_Hyp1F1(nan, 2.0, 0.5, &v, &eb), XM_BAD_PARAM, "Hyp1F1(a=NaN) 判坏参数");
    c.Status(XmSpecial_Hyp1F1(1.0, 2.0, nan, &v, &eb), XM_BAD_PARAM, "Hyp1F1(x=NaN) 判坏参数");
    c.Status(XmSpecial_Hyp2F1(1.0, 2.0, 3.0, nan, &v, &eb), XM_BAD_PARAM, "Hyp2F1(x=NaN) 判坏参数");
    c.Status(XmSpecial_Hyp2F2(1.0, 2.0, 3.0, 4.0, nan, &v, &eb), XM_BAD_PARAM, "Hyp2F2(x=NaN) 判坏参数");

    /* 定义域外：分母参数为 0 或负整数 ⇒ 分母出现零（11 篇 §4.6） */
    v = kSentinel;
    eb.abs = 1.0;
    eb.rel = 1.0;
    c.Status(XmSpecial_Hyp1F1(1.0, 0.0, 0.5, &v, &eb), XM_DOMAIN, "Hyp1F1(b=0) 判定义域外");
    c.Check(v == kSentinel, "Hyp1F1(b=0) 不写 value");
    c.Check(eb.abs == 1.0 && eb.rel == 1.0, "Hyp1F1(b=0) 不写 err");
    c.Status(XmSpecial_Hyp1F1(1.0, -2.0, 0.5, &v, &eb), XM_DOMAIN, "Hyp1F1(b=-2) 判定义域外");
    c.Check(v == kSentinel, "Hyp1F1(b=-2) 不写 value");
    c.Status(XmSpecial_Hyp2F1(1.0, 2.0, 0.0, 0.5, &v, &eb), XM_DOMAIN, "Hyp2F1(c=0) 判定义域外");
    c.Check(v == kSentinel, "Hyp2F1(c=0) 不写 value");
    c.Status(XmSpecial_Hyp2F1(1.0, 2.0, -3.0, 0.5, &v, &eb), XM_DOMAIN, "Hyp2F1(c=-3) 判定义域外");
    c.Check(v == kSentinel, "Hyp2F1(c=-3) 不写 value");
    c.Status(XmSpecial_Hyp2F2(1.0, 2.0, 0.0, 4.0, 0.5, &v, &eb), XM_DOMAIN, "Hyp2F2(c=0) 判定义域外");
    c.Check(v == kSentinel, "Hyp2F2(c=0) 不写 value");
    c.Status(XmSpecial_Hyp2F2(1.0, 2.0, 3.0, -1.0, 0.5, &v, &eb), XM_DOMAIN, "Hyp2F2(d=-1) 判定义域外");
    c.Check(v == kSentinel, "Hyp2F2(d=-1) 不写 value");
}

/// 性质：特殊点精确值、变换恒等式、奇偶性
void RunProperties(xmt::Case& c)
{
    /* 1F1(a; b; 0) = 1（任何 a、b） */
    {
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Hyp1F1(2.5, 3.5, 0.0, &v, &eb), XM_OK, "Hyp1F1(x=0) 成功");
        c.Check(v == 1.0, "1F1(a;b;0) = 1（逐位相等）");
    }

    /* 1F1(a; b; x) 的 Kummer 变换：1F1(a;b;x) = e^x·1F1(b−a;b;−x) */
    {
        const double a = 1.5;
        const double b = 4.25;
        const double x = 2.0;
        double lhs = 0.0;
        double rhs = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Hyp1F1(a, b, x, &lhs, &eb), XM_OK, "Hyp1F1(a,b,x) 成功");
        c.Status(XmSpecial_Hyp1F1(b - a, b, -x, &rhs, &eb), XM_OK, "Hyp1F1(b-a,b,-x) 成功");
        /* e^x 用 long double 自算（O2 中等强度，零外部依赖） */
        const long double ex = std::exp(static_cast<long double>(x));
        c.RelT("Kummer 变换 1F1(a;b;x) = e^x 1F1(b-a;b;-x)", x, lhs,
               static_cast<double>(ex * static_cast<long double>(rhs)), 1e-12,
               "O4 自洽：Kummer 变换，容差 1e-12");
    }

    /* 2F1(a,b;c;x) 的 Pfaff 变换：2F1(a,b;c;x) = (1−x)^{−a}·2F1(a,c−b;c;x/(x−1)) */
    {
        const double a = 1.25;
        const double b = 2.5;
        const double cc = 5.5;
        const double x = 0.4;
        double lhs = 0.0;
        double rhs = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Hyp2F1(a, b, cc, x, &lhs, &eb), XM_OK, "Hyp2F1(a,b,c,x) 成功");
        c.Status(XmSpecial_Hyp2F1(a, cc - b, cc, x / (x - 1.0), &rhs, &eb), XM_OK, "Hyp2F1(Pfaff) 成功");
        const long double expect =
            std::pow(1.0L - static_cast<long double>(x), -static_cast<long double>(a)) *
            static_cast<long double>(rhs);
        c.RelT("Pfaff 变换 2F1(a,b;c;x) = (1-x)^-a 2F1(a,c-b;c;x/(x-1))", x, lhs,
               static_cast<double>(expect), 1e-11, "O4 自洽：Pfaff 变换，容差 1e-11");
    }

    /* 2F1 的欧拉变换：2F1(a,b;c;x) = (1−x)^{c−a−b}·2F1(c−a,c−b;c;x) */
    {
        const double a = 1.25;
        const double b = 2.5;
        const double cc = 5.5;
        const double x = 0.4;
        double lhs = 0.0;
        double rhs = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Hyp2F1(a, b, cc, x, &lhs, &eb), XM_OK, "Hyp2F1(a,b,c,x) 成功");
        c.Status(XmSpecial_Hyp2F1(cc - a, cc - b, cc, x, &rhs, &eb), XM_OK, "Hyp2F1(Euler) 成功");
        const long double expect =
            std::pow(1.0L - static_cast<long double>(x),
                     static_cast<long double>(cc - a - b)) *
            static_cast<long double>(rhs);
        c.RelT("Euler 变换 2F1(a,b;c;x) = (1-x)^(c-a-b) 2F1(c-a,c-b;c;x)", x, lhs,
               static_cast<double>(expect), 1e-11, "O4 自洽：Euler 变换，容差 1e-11");
    }

    /* 2F1 的对称性：2F1(a,b;c;x) = 2F1(b,a;c;x) */
    {
        const double x = 0.3;
        double lhs = 0.0;
        double rhs = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Hyp2F1(1.5, 2.5, 4.5, x, &lhs, &eb), XM_OK, "Hyp2F1(a,b,c,x) 成功");
        c.Status(XmSpecial_Hyp2F1(2.5, 1.5, 4.5, x, &rhs, &eb), XM_OK, "Hyp2F1(b,a,c,x) 成功");
        c.RelT("2F1(a,b;c;x) = 2F1(b,a;c;x)", x, lhs, rhs, 1e-13,
               "O4 自洽：分子的对称性，容差 1e-13");
    }

    /* 终止型：a 为负整数 ⇒ 2F1 退化为多项式（**精确值**，逐位相等） */
    {
        /* 2F1(−2, 3; 5; x) = 1 − (6/5)x + **(2/5)x²**
           **rev3 修正（判据侧缺陷）**：原期望值写成 `1 − (6/5)x + (3/5)x²`，
           而 x² 项的系数是 (a)₂(b)₂/((c)₂·2!) = (−2)(−1)·3·4/((5)(6)·2)
           = 24/60 = **2/5**（不是 3/5）⇒ 原期望值在 x = 0.25 处给 0.7375，
           真值是 1 − 0.3 + 0.025 = **0.725** ⇒ 被测侧一直是对的。 */
        const double x = 0.25;
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Hyp2F1(-2.0, 3.0, 5.0, x, &v, &eb), XM_OK, "Hyp2F1(终止型) 成功");
        const double expect = 1.0 - ((6.0 / 5.0) * x) + ((2.0 / 5.0) * x * x);
        c.RelT("2F1(-2,3;5;x) 的终止型精确值", x, v, expect, 1e-15,
               "11 篇 §6 锚点 9：终止型是精确多项式，容差 1e-15");
    }

    /* 1F1 的 b = a 时与指数的关系：1F1(a;a;x) = e^x */
    {
        const double a = 2.5;
        const double x = 1.5;
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Hyp1F1(a, a, x, &v, &eb), XM_OK, "Hyp1F1(a,a,x) 成功");
        const long double ex = std::exp(static_cast<long double>(x));
        c.RelT("1F1(a;a;x) = e^x", x, v, static_cast<double>(ex), 1e-13,
               "O4 自洽：1F1(a;a;x) = e^x，容差 1e-13");
    }
}

/// 最坏用例：|x| → 1 / 大 |x| / 终止型
void RunWorstCases(xmt::Case& c)
{
    /* ① |x| → 1：2F1 在 x = 1 的收敛边界 */
    {
        const double x = 1.0 - 1.0e-12;
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        const XmStatus st = XmSpecial_Hyp2F1(0.5, 0.5, 1.0, x, &v, &eb);
        c.StatusT("Hyp2F1 在 x->1 成功", x, st, XM_OK);
        c.Check(std::isfinite(v), "2F1 在 x->1 时为有限");
        /* **rev2 修（判据侧缺陷，负责人 A-050 同类）**：2F1(1/2,1/2;1;x) = (2/π)·K(x)
           （K 为**参数制**的完全椭圆积分一型）⇒ x → 1 时是**对数发散**：
           K(1−ε) = ln(4/√ε) + O(ε·ln ε) ⇒ ε = 1e−12 时
           2F1 ≈ (2/π)·ln(4·10⁶) = **9.678**。
           原判据写成"(1−x)^{−1/2} 量级 ⇒ 值应 > 1e4"，而 (1−x)^{−1/2} 是
           **另一个**函数（2F1(1/2,1;1;x)）⇒ **判据把函数认错了**（不是被测侧的错）。
           改用 K 的对数渐近给出的**可证带** [ln(4/√ε)−1, ln(4/√ε)+1]（±1 的裕度
           覆盖 O(ε ln ε) 的余项）。 */
        const long double eps = 1.0e-12L;
        const long double lg = std::log(4.0L / std::sqrt(eps)); /* = ln(4e6) ≈ 15.2018 */
        const long double k2OverPi = 2.0L / 3.14159265358979323846L;
        const long double lo = k2OverPi * (lg - 1.0L);
        const long double hi = k2OverPi * (lg + 1.0L);
        c.Check((static_cast<long double>(v) > lo) && (static_cast<long double>(v) < hi),
                "2F1(1/2,1/2;1;x->1) 按 (2/π)·ln(4/sqrt(1-x)) 对数发散（K 的渐近带）");
        /* 反向自检：把被测值挪出该带之后，同一判据必须判红 ⇒ 证明判据仍咬 */
        const double broken = static_cast<double>(hi) * (1.0 + 1.0e-3);
        c.Check(!((static_cast<long double>(broken) > lo) &&
                  (static_cast<long double>(broken) < hi)),
                "2F1(1/2,1/2;1;x->1) 对数发散判据的反向自检");
    }

    /* ② 大 |x|：1F1 的指数增长与渐近切换 */
    {
        const double x = 100.0;
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Hyp1F1(2.0, 3.0, x, &v, &eb), XM_OK, "Hyp1F1 大 x 成功");
        c.Check(std::isfinite(v) && (v > 0.0), "1F1 在 x=100 处为有限的正数");
        /* 1F1(2;3;x) 有闭式：**2(e^x·(x−1) + 1)/x²**
           **rev3 修正（判据侧缺陷）**：原期望值写成 `2(e^x − 1 − x)/x²`，
           而 (a)ₖ/(b)ₖ = 2/(k+2) ⇒
             1F1(2;3;x) = Σ 2xᵏ/((k+2)k!) = (2/x²)∫_0^1 t·e^{xt}dt
                        = (2/x²)·[e^{xt}(xt−1)/x²]... ⇒ **2(e^x(x−1)+1)/x²**
           （用 1/k! 与 j! 的换元复核：Σ_{k≥0} 2xᵏ/((k+2)k!) = (2/x²)Σ_{j≥2}xʲ/j!
           的写法**不成立**（j·(j−2)! ≠ j!，差一个 (j−1)）⇒ 原来的闭式从根上错了）。
           复核：x = 1 时真值 = 2，闭式给 2(e^0·0+1)/1 = 2 ✓；x = 100 时
           2(e^100·99+1)/10⁴ = 5.3224719407959481e+41 ⇒ 与被测值逐位相符。
           反向自检：闭式错一个因子 ⇒ 相对差 99 ⇒ 必然越界。 */
        const long double xl = 100.0L;
        const long double expect =
            2.0L * (std::exp(xl) * (xl - 1.0L) + 1.0L) / (xl * xl);
        c.RelT("1F1(2;3;x) 的闭式 2(e^x(x-1)+1)/x^2", x, v, static_cast<double>(expect), 1e-12,
               "O4 自洽：1F1 的闭式，容差 1e-12");
    }

    /* ③ 终止型（1F1 的 a 为负整数 ⇒ 级数终止） */
    {
        const double x = 0.75;
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Hyp1F1(-3.0, 5.0, x, &v, &eb), XM_OK, "Hyp1F1(终止型) 成功");
        /* 1F1(−3;5;x) = 1 + (−3/5)x + ((−3)(−2)/((5)(6)·2))x² + ((−3)(−2)(−1)/((5)(6)(7)·6))x³
           = 1 − 0.6x + 0.1x² − (1/210)x³ */
        const double expect = 1.0 - (0.6 * x) + (0.1 * x * x) - (x * x * x / 210.0);
        c.RelT("1F1(-3;5;x) 的终止型精确值", x, v, expect, 1e-14,
               "11 篇 §6 锚点 9：终止型是精确多项式，容差 1e-14");
    }
}

/// 确定性：同一输入两次调用逐位相同（03 篇 §6）
void RunReproducibility(xmt::Case& c)
{
    uint64_t state = 0xA5A5F00DCAFEBABEULL;
    for (int i = 0; i < 60; ++i) {
        const double a = NextPoint(&state, -4.0, 4.0);
        const double b = NextPoint(&state, 0.5, 6.0);
        const double cparam = NextPoint(&state, 0.5, 6.0);
        const double dparam = NextPoint(&state, 0.5, 6.0);
        const double x = NextPoint(&state, -5.0, 5.0);
        double p = 0.0;
        double q = 0.0;
        XmErrBound e1{0.0, 0.0};
        XmErrBound e2{0.0, 0.0};
        if (XmSpecial_Hyp1F1(a, b, x, &p, &e1) == XM_OK) {
            c.Status(XmSpecial_Hyp1F1(a, b, x, &q, &e2), XM_OK, "Hyp1F1 第二次调用成功");
            c.Check(p == q, "Hyp1F1 两次调用逐位相同");
        }
        if (XmSpecial_Hyp2F1(a, b, cparam, x, &p, &e1) == XM_OK) {
            c.Status(XmSpecial_Hyp2F1(a, b, cparam, x, &q, &e2), XM_OK, "Hyp2F1 第二次调用成功");
            c.Check(p == q, "Hyp2F1 两次调用逐位相同");
        }
        if (XmSpecial_Hyp2F2(a, b, cparam, dparam, x, &p, &e1) == XM_OK) {
            c.Status(XmSpecial_Hyp2F2(a, b, cparam, dparam, x, &q, &e2), XM_OK,
                     "Hyp2F2 第二次调用成功");
            c.Check(p == q, "Hyp2F2 两次调用逐位相同");
        }
    }
}

/// 误差界语义（D-22）
void RunErrBoundSemantics(xmt::Case& c)
{
    uint64_t state = 0xBEEF1234CAFEBABEULL;
    int checked = 0;
    for (int i = 0; i < 100; ++i) {
        const double a = NextPoint(&state, -2.0, 2.0);
        const double b = NextPoint(&state, 0.5, 5.0);
        const double x = NextPoint(&state, -3.0, 3.0);
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        if (XmSpecial_Hyp1F1(a, b, x, &v, &eb) != XM_OK) {
            continue;
        }
        ++checked;
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "误差界的两个分量皆非负");
        const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
        c.Check(effective >= 0.0 && std::isfinite(effective), "有效上界为有限非负量");
    }
    c.Check(checked > 80, "随机点上覆盖了足够多的成功点");
}

} /* namespace */

int XmTest_SpecialHypergeometric_Run(void)
{
    xmt::Case c;
    RunNegPath(c);
    RunProperties(c);
    RunWorstCases(c);
    RunReproducibility(c);
    RunErrBoundSemantics(c);
    return c.Report("SpecialHypergeometric");
}
