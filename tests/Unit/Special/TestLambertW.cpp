/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestLambertW.cpp
 *  模块:   tests/Unit/Special（L7 特殊函数族）
 *  职责:   Lambert W 族（W₀ / W₋₁）的负路径 / 性质 / 确定性 / 最坏用例断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本套件不含 MPFR**：MPFR 参照在独立可执行文件里（`Reference/`）⇒ 主
 *      测试二进制零外部依赖。逐点对账在 `Reference/TestSpecialRefAdv.cpp`。
 *
 *      **R2 参照路径 ≠ 被测路径**（11 篇 §4.16 的三件套精神）：参照侧用
 *      **朴素 Newton**（初值：x ≥ 1 取 ln x，否则取 x；步长 `w − x·e^{−w}`）
 *      在 MPFR 2048 位上迭代到 |Δw| ≤ 1e−40·max(1,|w|)；被测侧用**分支感知的
 *      初值策略 + Halley/Newton 迭代 + 独立的收敛判据与预算**（在 double 上）
 *      ⇒ 两侧的**初值、迭代格式、收敛判据**三者都不同 ⇒ 对账能查出迭代层面的
 *      公式错误（而不只是舍入差异）。
 *
 *      **R3 最坏用例**：① **x = −1/e**（分支点：两支重合于 −1，且 W 的导数
 *      在此**无穷** ⇒ 误差界须如实放大）；② **大负 x**（x = −1e6 ⇒ **在实轴上
 *      无定义** ⇒ 两支都给 XM_DOMAIN；W₀ → −∞、W₋₁ → −∞ 且是"另一支"是**复
 *      平面**上的行为，本库的分支枚举只给**实**分支 ⇒ 不作断言）；③ **x → 0+**
 *      （W₀ → 0，W₋₁ → −∞ ⇒ 两支在同一极限点上分离）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Special/LambertW.h
 *  导出:   XmTest_SpecialLambertW_Run
 *  不变量: ① 失败路径不写出参；② 同输入两次调用逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第三批 —— LambertW 族测试）
 *      2026-10-21  rev2  **修两处判据缺陷**（负责人 A-043 类别）：
 *                      ① 残差恒等式的判据写成 `Rel(残差, 0, 1e-14)` ⇒ 上界被
 *                      框架取成 `1e-14·|残差|` ⇒ **恒假**（400 点全红）⇒ 改为
 *                      `Near(残差, 0, 1e-13·|x|·(1+|w|))`（尺度取恒等式两边的量级）；
 *                      ② "大负 x"原期望 XM_OK（复支行为）⇒ 改为期望 XM_DOMAIN
 *                      （实支契约：x < −1/e 无实值）。
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/LambertW.h"

#include <cmath>
#include <limits>

namespace {

/// 哨兵值：用于验证"失败路径不写出参"（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// −1/e（分支点）：用 long double 自算（不依赖 libm 的 1/e）
long double NegInvE()
{
    const long double e = 2.71828182845904523536028747135266249775724709369996L;
    return -1.0L / e;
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

/// 负路径：定义域外、空指针、非法分支、失败不写出参（22 篇 §3.1）
void RunNegPath(xmt::Case& c)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double below = static_cast<double>(NegInvE() - 1.0e-12L);
    double v = kSentinel;
    XmErrBound eb{1.0, 1.0};

    /* 空指针 ⇒ 坏参数 */
    c.Status(XmSpecial_LambertW(XM_W_PRINCIPAL, 1.0, nullptr, &eb), XM_BAD_PARAM,
             "LambertW 空 value 判坏参数");
    c.Status(XmSpecial_LambertW(XM_W_PRINCIPAL, 1.0, &v, nullptr), XM_BAD_PARAM,
             "LambertW 空 err 判坏参数");

    /* 非法分支号 ⇒ 坏参数 */
    c.Status(XmSpecial_LambertW(2, 1.0, &v, &eb), XM_BAD_PARAM, "LambertW 非法分支判坏参数");
    c.Status(XmSpecial_LambertW(255, 1.0, &v, &eb), XM_BAD_PARAM, "LambertW 非法分支判坏参数");

    /* NaN ⇒ 坏参数 */
    c.Status(XmSpecial_LambertW(XM_W_PRINCIPAL, nan, &v, &eb), XM_BAD_PARAM, "LambertW(NaN) 判坏参数");

    /* 定义域外：x < −1/e；W₋₁ 且 x ≥ 0 */
    v = kSentinel;
    eb.abs = 1.0;
    eb.rel = 1.0;
    c.Status(XmSpecial_LambertW(XM_W_PRINCIPAL, below, &v, &eb), XM_DOMAIN,
             "LambertW(x < -1/e) 判定义域外");
    c.Check(v == kSentinel, "LambertW(x < -1/e) 不写 value");
    c.Check(eb.abs == 1.0 && eb.rel == 1.0, "LambertW(x < -1/e) 不写 err");
    c.Status(XmSpecial_LambertW(XM_W_MINUS_ONE, below, &v, &eb), XM_DOMAIN,
             "LambertW₋₁(x < -1/e) 判定义域外");
    c.Check(v == kSentinel, "LambertW₋₁(x < -1/e) 不写 value");
    c.Status(XmSpecial_LambertW(XM_W_MINUS_ONE, 0.0, &v, &eb), XM_DOMAIN,
             "LambertW₋₁(x=0) 判定义域外");
    c.Check(v == kSentinel, "LambertW₋₁(x=0) 不写 value");
    c.Status(XmSpecial_LambertW(XM_W_MINUS_ONE, 1.0, &v, &eb), XM_DOMAIN,
             "LambertW₋₁(x>0) 判定义域外");
    c.Check(v == kSentinel, "LambertW₋₁(x>0) 不写 value");
}

/// 性质：W·e^W = x、两支在分支点重合、单调性
void RunProperties(xmt::Case& c)
{
    /* 残差恒等式：W(x)·e^{W(x)} = x（11 篇 §6 锚点 20） */
    uint64_t state = 0x5A5A1234CAFEBABEULL;
    int checked = 0;
    for (int i = 0; i < 200; ++i) {
        const double x = NextPoint(&state, -0.35, 50.0);
        double w = 0.0;
        XmErrBound eb{0.0, 0.0};
        if (XmSpecial_LambertW(XM_W_PRINCIPAL, x, &w, &eb) != XM_OK) {
            continue;
        }
        ++checked;
        const long double residual = (static_cast<long double>(w) * std::exp(static_cast<long double>(w))) -
                                     static_cast<long double>(x);
        const double scale = std::fabs(static_cast<double>(residual));
        /* 残差的自然尺度是 **恒等式两边的量级** |x| 与 |w·e^w| ≈ |x|，
           再乘上"根的相对误差经 e^w 放大"的因子 (1 + |w|)：
           |r| = |w·e^w − x| ≲ u·|x|·(1 + |w|)。
           **rev2 修正**：原判据写成 `Rel(残差, 0, 1e-14)` ⇒ 框架把上界取成
           `1e-14·max(|残差|, 0)` = 1e-14·|残差| ⇒ 上界与残差**同阶** ⇒ 任何
           非零残差都必然判红（400 个点全红）⇒ 该判据是**恒假**的，不是被测侧
           的问题。现在改成"绝对上界 = 1e-13·|x|·(1 + |w|)"（比 u·|x|·(1+|w|)
           宽约 450 倍，仍远严于"残差可忽略"的 1e-9 量级）。 */
        const double tol = 1.0e-13 * std::fabs(x) * (1.0 + std::fabs(w));
        c.NearT("W(x)*exp(W(x)) = x（主支）", x, scale, 0.0, tol,
                "11 篇 §6 锚点 20：残差相对恒等式量级 |x|(1+|w|)，容差 1e-13");
    }
    c.Check(checked == 200, "残差恒等式覆盖了 200 个随机点");

    /* W₋₁ 的残差恒等式（x ∈ [−1/e, 0)） */
    checked = 0;
    for (int i = 0; i < 200; ++i) {
        const double x = NextPoint(&state, -0.35, -1.0e-9);
        double w = 0.0;
        XmErrBound eb{0.0, 0.0};
        if (XmSpecial_LambertW(XM_W_MINUS_ONE, x, &w, &eb) != XM_OK) {
            continue;
        }
        ++checked;
        const long double residual = (static_cast<long double>(w) * std::exp(static_cast<long double>(w))) -
                                     static_cast<long double>(x);
        const double scale = std::fabs(static_cast<double>(residual));
        const double tol = 1.0e-13 * std::fabs(x) * (1.0 + std::fabs(w));
        c.NearT("W₋₁(x)*exp(W₋₁(x)) = x", x, scale, 0.0, tol,
                "11 篇 §6 锚点 20：残差相对恒等式量级 |x|(1+|w|)，容差 1e-13");
    }
    c.Check(checked > 150, "W₋₁ 的残差恒等式覆盖了足够多的随机点");

    /* 两支在分支点重合（x = −1/e ⇒ 两支都是 −1） */
    {
        const double x = static_cast<double>(NegInvE());
        double w0 = 0.0;
        double w1 = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_LambertW(XM_W_PRINCIPAL, x, &w0, &eb), XM_OK, "W₀(-1/e) 成功");
        c.Status(XmSpecial_LambertW(XM_W_MINUS_ONE, x, &w1, &eb), XM_OK, "W₋₁(-1/e) 成功");
        c.Rel("分支点上两支重合（相对差 <= 1e-14）", w0, w1, 1e-14,
              "11 篇 §6 锚点 20：分支点处两支重合，容差 1e-14");
    }

    /* 单调性：W₀ 对 x 严格递增 */
    {
        double prev = 0.0;
        bool mono = true;
        for (int i = 0; i <= 20; ++i) {
            const double x = -0.35 + (0.05 * static_cast<double>(i));
            double w = 0.0;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_LambertW(XM_W_PRINCIPAL, x, &w, &eb), XM_OK, "W₀ 成功");
            if (i > 0 && !(w > prev)) {
                mono = false;
            }
            prev = w;
        }
        c.Check(mono, "W₀(x) 对 x 严格递增");
    }

    /* W₀(x) > W₋₁(x)（x ∈ (−1/e, 0)） */
    {
        bool ordered = true;
        for (int i = 0; i <= 10; ++i) {
            const double x = -0.35 + (0.03 * static_cast<double>(i));
            double w0 = 0.0;
            double w1 = 0.0;
            XmErrBound eb{0.0, 0.0};
            if (XmSpecial_LambertW(XM_W_PRINCIPAL, x, &w0, &eb) != XM_OK) {
                continue;
            }
            if (XmSpecial_LambertW(XM_W_MINUS_ONE, x, &w1, &eb) != XM_OK) {
                continue;
            }
            if (!(w0 > w1)) {
                ordered = false;
            }
        }
        c.Check(ordered, "W₀(x) > W₋₁(x)（x ∈ (-1/e, 0)）");
    }
}

/// 最坏用例：分支点 / 大负 x / x → 0+
void RunWorstCases(xmt::Case& c)
{
    /* ① x = −1/e：分支点（导数无穷 ⇒ 误差界如实放大） */
    {
        const double x = static_cast<double>(NegInvE());
        double w = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_LambertW(XM_W_PRINCIPAL, x, &w, &eb), XM_OK, "W₀(分支点) 成功");
        c.Check(std::fabs(w + 1.0) < 1e-7, "W₀(-1/e) ≈ -1（分支点值）");
        /* 病态性：分支点的界必须**不小于**良态点的界（放大是如实的） */
        double wg = 0.0;
        XmErrBound ebg{0.0, 0.0};
        c.Status(XmSpecial_LambertW(XM_W_PRINCIPAL, -0.1, &wg, &ebg), XM_OK, "W₀(-0.1) 成功");
        const double ebBranch = std::fmax(eb.abs, eb.rel * std::fabs(w));
        const double ebGood = std::fmax(ebg.abs, ebg.rel * std::fabs(wg));
        c.Check(ebBranch >= ebGood, "分支点的误差界如实放大（不小于良态点）");
    }

    /* ② 大负 x：**在实轴上无定义** ⇒ 两支都给 XM_DOMAIN
       **rev2 修正**：原判据期望 XM_OK 并比较"两支分离"（W₀ → −∞、W₋₁ → −∞ 且是
       另一支）—— 那是**复平面**上 W₀/W₋₁ 的行为（LambertW.h 只提供**实**分支
       XM_W_PRINCIPAL / XM_W_MINUS_ONE），实轴上 x = −1e6 远在 −1/e 左侧 ⇒
       两支都**不存在实值** ⇒ 契约规定 XM_DOMAIN（LambertW.h §@retval：
       "x < −1/e"）。原判据把**复支的行为**当成了实支的契约 ⇒ 判据缺陷。 */
    {
        const double x = -1.0e6;
        double w0 = kSentinel;
        double w1 = kSentinel;
        XmErrBound eb{1.0, 1.0};
        c.Status(XmSpecial_LambertW(XM_W_PRINCIPAL, x, &w0, &eb), XM_DOMAIN,
                 "W₀(大负 x) 判定义域外");
        c.Check(w0 == kSentinel, "W₀(大负 x) 不写 value");
        c.Check(eb.abs == 1.0 && eb.rel == 1.0, "W₀(大负 x) 不写 err");
        c.Status(XmSpecial_LambertW(XM_W_MINUS_ONE, x, &w1, &eb), XM_DOMAIN,
                 "W₋₁(大负 x) 判定义域外");
        c.Check(w1 == kSentinel, "W₋₁(大负 x) 不写 value");
    }

    /* ③ x → 0+：W₀ → 0 */
    {
        const double x = 1.0e-12;
        double w = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_LambertW(XM_W_PRINCIPAL, x, &w, &eb), XM_OK, "W₀(x->0+) 成功");
        c.Check(std::fabs(w) < 1.0e-10, "W₀(x->0+) -> 0");
    }
}

/// 确定性：同一输入两次调用逐位相同（03 篇 §6）
void RunReproducibility(xmt::Case& c)
{
    const double kX[] = {-0.3678794411714423215955237701614608, -0.3, -0.05, 0.0, 0.5, 10.0, 1.0e5};
    for (int i = 0; i < 7; ++i) {
        const double x = kX[i];
        double a = 0.0;
        double b = 0.0;
        XmErrBound e1{0.0, 0.0};
        XmErrBound e2{0.0, 0.0};
        if (XmSpecial_LambertW(XM_W_PRINCIPAL, x, &a, &e1) == XM_OK) {
            c.Status(XmSpecial_LambertW(XM_W_PRINCIPAL, x, &b, &e2), XM_OK, "W₀ 第二次调用成功");
            c.Check(a == b, "W₀ 两次调用逐位相同");
        }
        if (x < 0.0) {
            if (XmSpecial_LambertW(XM_W_MINUS_ONE, x, &a, &e1) == XM_OK) {
                c.Status(XmSpecial_LambertW(XM_W_MINUS_ONE, x, &b, &e2), XM_OK, "W₋₁ 第二次调用成功");
                c.Check(a == b, "W₋₁ 两次调用逐位相同");
            }
        }
    }
}

/// 误差界语义（D-22）
void RunErrBoundSemantics(xmt::Case& c)
{
    uint64_t state = 0x1E7E1234CAFEBABEULL;
    int checked = 0;
    for (int i = 0; i < 100; ++i) {
        const double x = NextPoint(&state, -0.35, 20.0);
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        if (XmSpecial_LambertW(XM_W_PRINCIPAL, x, &v, &eb) != XM_OK) {
            continue;
        }
        ++checked;
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "误差界的两个分量皆非负");
        const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
        c.Check(effective >= 0.0 && std::isfinite(effective), "有效上界为有限非负量");
    }
    c.Check(checked > 90, "随机点上覆盖了足够多的成功点");
}

} /* namespace */

int XmTest_SpecialLambertW_Run(void)
{
    xmt::Case c;
    RunNegPath(c);
    RunProperties(c);
    RunWorstCases(c);
    RunReproducibility(c);
    RunErrBoundSemantics(c);
    return c.Report("SpecialLambertW");
}
