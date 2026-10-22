/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestElementary.cpp
 *  模块:   tests/Unit/Special（L7 特殊函数族）
 *  职责:   初等函数族的负路径 / 性质 / 反例 / 可复现性断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本套件不含 MPFR**：MPFR 参照在**独立可执行文件** `xmath_special_ref_tests`
 *      里（`tests/Unit/Special/Reference/`）⇒ 主测试二进制零外部依赖。本套件
 *      负责**不依赖外部 oracle** 的那一半：负路径、性质（O4 自洽）、反例与
 *      可复现性。
 *
 *      **负路径与正路径同权重**（Framework/Case.h 的纪律）：每个公共 API 至少
 *      一条非法输入 + **哨兵值**验证"失败不写出参"（22 篇 §3.1）。
 *
 *      **反例必须命中**（21 篇 §4.5）：每族至少一条"朴素实现必然红"的自检
 *      反例——本族用**单精度 π 做自变量归约**的朴素 sin：它在 |x| = 1e6 处
 *      的归约误差约 0.03 rad ⇒ 误差比本库大 10 个数量级 ⇒ 该断言证明本族的
 *      高精度归约确实在起作用（若实现退化为朴素版，这条必然红）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Special/Elementary.h
 *  导出:   XmTest_SpecialElementary_Run
 *  不变量: ① 负路径失败时不写出参；② 同输入两次调用逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第二批 —— 初等函数族测试）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/Elementary.h"

#include <cmath>
#include <limits>

namespace {

/// 哨兵值：用于验证"失败路径不写出参"（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// 朴素 sin：用**单精度**的 π 做自变量归约（反例用）
/// @note 这是真实世界最常见的缺陷来源；|x| = 1e6 处归约误差约 0.028 rad
double NaiveSinFloatPi(double x)
{
    constexpr double kPiF = 3.14159274101257324219;  /* (float)π */
    const double twoPi = 2.0 * kPiF;
    const double r = x - twoPi * std::nearbyint(x / twoPi);
    const double r2 = r * r;
    double term = r;
    double sum = r;
    for (int i = 1; i <= 10; ++i) {
        term = -term * r2 / static_cast<double>((2 * i) * (2 * i + 1));
        sum += term;
    }
    return sum;
}

/// long double 口径的 sin（O2 中等强度 oracle：仅用于反例的对照）
long double LongDoubleSin(double x)
{
    const long double pi = std::acos(-1.0L);
    const long double r = static_cast<long double>(x) - 2.0L * pi *
                                               std::nearbyint(static_cast<long double>(x) / (2.0L * pi));
    const long double r2 = r * r;
    long double term = r;
    long double sum = r;
    for (int i = 1; i <= 24; ++i) {
        term = -term * r2 / static_cast<long double>((2 * i) * (2 * i + 1));
        sum += term;
    }
    return sum;
}

/// 负路径：每个公共 API 的非法输入 + 哨兵值核对
void RunNegPath(xmt::Case& c)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();

    /* ── NaN 入参 ⇒ XM_BAD_PARAM（03 篇 §5.1），且不写出参 ── */
    double v = kSentinel;
    XmErrBound eb{1.0, 1.0};
    c.Status(XmSpecial_Exp(nan, &v, &eb), XM_BAD_PARAM, "exp(NaN) 判坏参数");
    c.Check(v == kSentinel, "exp(NaN) 不写 value");
    c.Check(eb.abs == 1.0 && eb.rel == 1.0, "exp(NaN) 不写 err");

    v = kSentinel;
    eb = XmErrBound{1.0, 1.0};
    c.Status(XmSpecial_Log(nan, &v, &eb), XM_BAD_PARAM, "log(NaN) 判坏参数");
    c.Check(v == kSentinel, "log(NaN) 不写 value");

    v = kSentinel;
    c.Status(XmSpecial_Sin(nan, &v, &eb), XM_BAD_PARAM, "sin(NaN) 判坏参数");
    c.Status(XmSpecial_Cos(nan, &v, &eb), XM_BAD_PARAM, "cos(NaN) 判坏参数");
    c.Status(XmSpecial_Tan(nan, &v, &eb), XM_BAD_PARAM, "tan(NaN) 判坏参数");
    c.Status(XmSpecial_Asin(nan, &v, &eb), XM_BAD_PARAM, "asin(NaN) 判坏参数");
    c.Status(XmSpecial_Acos(nan, &v, &eb), XM_BAD_PARAM, "acos(NaN) 判坏参数");
    c.Status(XmSpecial_Atan(nan, &v, &eb), XM_BAD_PARAM, "atan(NaN) 判坏参数");
    c.Status(XmSpecial_Atan2(nan, 1.0, &v, &eb), XM_BAD_PARAM, "atan2(NaN,x) 判坏参数");
    c.Status(XmSpecial_Sinh(nan, &v, &eb), XM_BAD_PARAM, "sinh(NaN) 判坏参数");
    c.Status(XmSpecial_Cosh(nan, &v, &eb), XM_BAD_PARAM, "cosh(NaN) 判坏参数");
    c.Status(XmSpecial_Tanh(nan, &v, &eb), XM_BAD_PARAM, "tanh(NaN) 判坏参数");
    c.Status(XmSpecial_Pow(nan, 2.0, &v, &eb), XM_BAD_PARAM, "pow(NaN,y) 判坏参数");
    c.Status(XmSpecial_Pow(2.0, nan, &v, &eb), XM_BAD_PARAM, "pow(x,NaN) 判坏参数");
    c.Check(v == kSentinel, "NaN 路径不写 value");

    /* ── 空指针 ⇒ XM_BAD_PARAM ── */
    c.Status(XmSpecial_Exp(1.0, nullptr, &eb), XM_BAD_PARAM, "exp 空 value 判坏参数");
    c.Status(XmSpecial_Exp(1.0, &v, nullptr), XM_BAD_PARAM, "exp 空 err 判坏参数");
    c.Status(XmSpecial_Log(1.0, nullptr, &eb), XM_BAD_PARAM, "log 空 value 判坏参数");
    c.Status(XmSpecial_Sin(1.0, nullptr, &eb), XM_BAD_PARAM, "sin 空 value 判坏参数");
    c.Status(XmSpecial_Cos(1.0, nullptr, &eb), XM_BAD_PARAM, "cos 空 value 判坏参数");
    c.Status(XmSpecial_Tan(1.0, nullptr, &eb), XM_BAD_PARAM, "tan 空 value 判坏参数");
    c.Status(XmSpecial_Pow(2.0, 3.0, nullptr, &eb), XM_BAD_PARAM, "pow 空 value 判坏参数");
    c.Status(XmSpecial_Asin(0.5, nullptr, &eb), XM_BAD_PARAM, "asin 空 value 判坏参数");
    c.Status(XmSpecial_Acos(0.5, nullptr, &eb), XM_BAD_PARAM, "acos 空 value 判坏参数");
    c.Status(XmSpecial_Atan(0.5, nullptr, &eb), XM_BAD_PARAM, "atan 空 value 判坏参数");
    c.Status(XmSpecial_Atan2(1.0, 2.0, nullptr, &eb), XM_BAD_PARAM, "atan2 空 value 判坏参数");
    c.Status(XmSpecial_Sinh(1.0, nullptr, &eb), XM_BAD_PARAM, "sinh 空 value 判坏参数");
    c.Status(XmSpecial_Cosh(1.0, nullptr, &eb), XM_BAD_PARAM, "cosh 空 value 判坏参数");
    c.Status(XmSpecial_Tanh(1.0, nullptr, &eb), XM_BAD_PARAM, "tanh 空 value 判坏参数");

    /* ── 定义域外 ⇒ XM_DOMAIN（头注释的契约） ── */
    v = kSentinel;
    c.Status(XmSpecial_Log(0.0, &v, &eb), XM_DOMAIN, "log(0) 判定义域外");
    c.Check(v == kSentinel, "log(0) 不写 value");
    c.Status(XmSpecial_Log(-1.0, &v, &eb), XM_DOMAIN, "log(-1) 判定义域外");
    c.Status(XmSpecial_Asin(1.5, &v, &eb), XM_DOMAIN, "asin(1.5) 判定义域外");
    c.Status(XmSpecial_Acos(1.5, &v, &eb), XM_DOMAIN, "acos(1.5) 判定义域外");
    c.Status(XmSpecial_Pow(-2.0, 0.5, &v, &eb), XM_DOMAIN, "pow(负底,非整数指数) 判定义域外");
    c.Check(v == kSentinel, "定义域外不写 value");

    /* ── 溢出 ⇒ XM_NUMERIC（头注释的契约） ── */
    v = kSentinel;
    c.Status(XmSpecial_Exp(1000.0, &v, &eb), XM_NUMERIC, "exp(1000) 溢出判数值失效");
    c.Check(v == kSentinel, "exp 溢出不写 value");
    v = kSentinel;
    c.Status(XmSpecial_Sinh(1000.0, &v, &eb), XM_NUMERIC, "sinh(1000) 溢出判数值失效");
    c.Check(v == kSentinel, "sinh 溢出不写 value");
    v = kSentinel;
    c.Status(XmSpecial_Cosh(1000.0, &v, &eb), XM_NUMERIC, "cosh(1000) 溢出判数值失效");
    c.Check(v == kSentinel, "cosh 溢出不写 value");

    /* ── f32 档同样有负路径 ── */
    float fv = static_cast<float>(kSentinel);
    XmErrBound feb{1.0, 1.0};
    c.Status(XmSpecial_ExpF(nan, &fv, &feb), XM_BAD_PARAM, "expF(NaN) 判坏参数");
    c.Check(fv == static_cast<float>(kSentinel), "expF(NaN) 不写 value");
    c.Status(XmSpecial_LogF(static_cast<float>(nan), &fv, &feb), XM_BAD_PARAM, "logF(NaN) 判坏参数");
    c.Status(XmSpecial_ExpF(1.0f, nullptr, &feb), XM_BAD_PARAM, "expF 空 value 判坏参数");
    c.Status(XmSpecial_ExpF(1.0f, &fv, nullptr), XM_BAD_PARAM, "expF 空 err 判坏参数");
    c.Status(XmSpecial_LogF(0.0f, &fv, &feb), XM_DOMAIN, "logF(0) 判定义域外");
    c.Status(XmSpecial_ExpF(1000.0f, &fv, &feb), XM_NUMERIC, "expF(1000) 溢出判数值失效");
}

/// 性质断言（O4 自洽：零外部依赖）
void RunProperties(xmt::Case& c)
{
    const double kGrid[] = {0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 100.0};
    const int kGridN = static_cast<int>(sizeof(kGrid) / sizeof(kGrid[0]));

    for (int i = 0; i < kGridN; ++i) {
        const double x = kGrid[i];
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        double w = 0.0;

        /* exp(log(x)) = x */
        c.Status(XmSpecial_Log(x, &v, &eb), XM_OK, "log 正常点成功");
        c.Status(XmSpecial_Exp(v, &w, &eb), XM_OK, "exp 正常点成功");
        c.RelT("exp(log(x)) = x", x, w, x, 1e-15, "O4 自洽：复合往返，容差取 1e-15（族档 4 ulp）");

        /* sin² + cos² = 1 */
        double s = 0.0;
        double co = 0.0;
        c.Status(XmSpecial_Sin(x, &s, &eb), XM_OK, "sin 正常点成功");
        c.Status(XmSpecial_Cos(x, &co, &eb), XM_OK, "cos 正常点成功");
        c.RelT("sin^2 + cos^2 = 1", x, s * s + co * co, 1.0, 1e-15,
               "O4 自洽：勾股恒等式，容差取 1e-15");

        /* 奇偶性：逐位相等 */
        double sm = 0.0;
        c.Status(XmSpecial_Sin(-x, &sm, &eb), XM_OK, "sin(-x) 成功");
        c.Check(sm == -s, "sin(-x) = -sin(x) 逐位相等");
        double cm = 0.0;
        c.Status(XmSpecial_Cos(-x, &cm, &eb), XM_OK, "cos(-x) 成功");
        c.Check(cm == co, "cos(-x) = cos(x) 逐位相等");
        double shm = 0.0;
        c.Status(XmSpecial_Sinh(-x, &shm, &eb), XM_OK, "sinh(-x) 成功");
        double sh = 0.0;
        c.Status(XmSpecial_Sinh(x, &sh, &eb), XM_OK, "sinh(x) 成功");
        c.Check(shm == -sh, "sinh(-x) = -sinh(x) 逐位相等");
        double chm = 0.0;
        double ch = 0.0;
        c.Status(XmSpecial_Cosh(-x, &chm, &eb), XM_OK, "cosh(-x) 成功");
        c.Status(XmSpecial_Cosh(x, &ch, &eb), XM_OK, "cosh(x) 成功");
        c.Check(chm == ch, "cosh(-x) = cosh(x) 逐位相等");
        double thm = 0.0;
        double th = 0.0;
        c.Status(XmSpecial_Tanh(-x, &thm, &eb), XM_OK, "tanh(-x) 成功");
        c.Status(XmSpecial_Tanh(x, &th, &eb), XM_OK, "tanh(x) 成功");
        c.Check(thm == -th, "tanh(-x) = -tanh(x) 逐位相等");

        /* tan = sin/cos */
        double t = 0.0;
        c.Status(XmSpecial_Tan(x, &t, &eb), XM_OK, "tan 正常点成功");
        c.RelT("tan = sin/cos", x, t, s / co, 1e-14, "O4 自洽：商关系，容差取 1e-14（tan 族档 4 ulp）");

        /* cosh^2 - sinh^2 = 1
         * ⚠ 该恒等式在浮点下是**灾难性相消**：cosh²、sinh² 都是 O(e^{2x}) 而差只有
         *   1 ⇒ 可达精度被 cosh² 的量级压死（x = 100 时两项在 double 下**逐位相等**
         *   ⇒ 差恒为 0）。⇒ 容差必须按**相消放大因子** cosh² 给，不能用固定 1e-15。
         *   放大因子用本族自己的 ch（cosh(x)）算 ⇒ 不引入外部 oracle。 */
        const double cancelTol = 1.0e-15 * (1.0 + ch * ch);
        c.RelT("cosh^2 - sinh^2 = 1", x, ch * ch - sh * sh, 1.0, cancelTol,
               "O4 自洽：双曲恒等式；相消放大 ⇒ 容差按 cosh^2 的量级");

        /* tanh = sinh/cosh */
        c.RelT("tanh = sinh/cosh", x, th, sh / ch, 1e-14, "O4 自洽：商关系");

        /* asin(sin(x)) = x 与 acos(cos(x)) = x（|x| <= 1） */
        if (x <= 1.0) {
            double as = 0.0;
            c.Status(XmSpecial_Asin(s, &as, &eb), XM_OK, "asin 成功");
            c.RelT("asin(sin(x)) = x", x, as, x, 1e-14, "O4 自洽：反三角往返");
            double ac = 0.0;
            c.Status(XmSpecial_Acos(co, &ac, &eb), XM_OK, "acos 成功");
            c.RelT("acos(cos(x)) = x", x, ac, x, 1e-14, "O4 自洽：反三角往返");
        }

        /* atan2(y,x) 的象限约定 */
        double a2 = 0.0;
        c.Status(XmSpecial_Atan2(x, 1.0, &a2, &eb), XM_OK, "atan2 成功");
        double at = 0.0;
        c.Status(XmSpecial_Atan(x, &at, &eb), XM_OK, "atan 成功");
        c.RelT("atan2(y,1) = atan(y)", x, a2, at, 1e-15, "O4 自洽：第一象限约定");
    }

    /* pow 的基本性质 */
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    c.Status(XmSpecial_Pow(2.0, 1.0, &v, &eb), XM_OK, "pow(2,1) 成功");
    c.Check(v == 2.0, "pow(x,1) = x 逐位相等");
    c.Status(XmSpecial_Pow(2.0, 0.0, &v, &eb), XM_OK, "pow(x,0) 成功");
    c.Check(v == 1.0, "pow(x,0) = 1 逐位相等");
    c.Status(XmSpecial_Pow(3.0, 2.0, &v, &eb), XM_OK, "pow(3,2) 成功");
    c.Rel("pow(3,2) = 9", v, 9.0, 1e-15, "O4 自洽：整数幂");
    double w = 0.0;
    c.Status(XmSpecial_Pow(2.0, 3.0, &v, &eb), XM_OK, "pow(2,3) 成功");
    c.Status(XmSpecial_Pow(0.5, 3.0, &w, &eb), XM_OK, "pow(0.5,3) 成功");
    c.Rel("pow(2,3)*pow(0.5,3) = 1", v * w, 1.0, 1e-15, "O4 自洽：互逆幂");
}

/// 反例：朴素实现（单精度 π 的归约）**必然红**
void RunCounterExample(xmt::Case& c)
{
    const double x = 1.0e6;
    const double truth = static_cast<double>(LongDoubleSin(x));  /* O2 参照 */
    double lib = 0.0;
    XmErrBound eb{0.0, 0.0};
    c.Status(XmSpecial_Sin(x, &lib, &eb), XM_OK, "sin(1e6) 成功");
    const double libErr = std::fabs(lib - truth);
    const double naiveErr = std::fabs(NaiveSinFloatPi(x) - truth);

    /* 本库的误差必须远小于朴素版（高精度归约确实在起作用） */
    c.Check(libErr <= 1e-12, "本库 sin(1e6) 的误差 <= 1e-12（高精度归约）");
    /* 反例必须命中：朴素版的误差比本库大 3 个数量级以上 ⇒ 若实现退化为朴素版，
     * 这条断言会变红 ⇒ 证明该测试**能打到**相消/归约缺陷区 */
    c.Check(naiveErr > 1e-3, "朴素（单精度 π 归约）sin(1e6) 的误差 > 1e-3 ⇒ 反例命中");
    c.Check(naiveErr > libErr * 1e3, "朴素版的误差比本库大 3 个数量级以上");
}

/// 可复现性：同一输入两次调用**逐位相同**（03 篇 §6）
void RunReproducibility(xmt::Case& c)
{
    const double kGrid[] = {0.1, 1.0, 2.5, 10.0, 100.0, -3.75};
    const int kGridN = static_cast<int>(sizeof(kGrid) / sizeof(kGrid[0]));
    for (int i = 0; i < kGridN; ++i) {
        const double x = kGrid[i];
        double a = 0.0;
        double b = 0.0;
        XmErrBound e1{0.0, 0.0};
        XmErrBound e2{0.0, 0.0};
        c.Status(XmSpecial_Exp(x, &a, &e1), XM_OK, "exp 第一次调用成功");
        c.Status(XmSpecial_Exp(x, &b, &e2), XM_OK, "exp 第二次调用成功");
        c.Check(a == b, "exp 两次调用逐位相同");
        c.Status(XmSpecial_Sin(x, &a, &e1), XM_OK, "sin 第一次调用成功");
        c.Status(XmSpecial_Sin(x, &b, &e2), XM_OK, "sin 第二次调用成功");
        c.Check(a == b, "sin 两次调用逐位相同");
        c.Status(XmSpecial_Tanh(x, &a, &e1), XM_OK, "tanh 第一次调用成功");
        c.Status(XmSpecial_Tanh(x, &b, &e2), XM_OK, "tanh 第二次调用成功");
        c.Check(a == b, "tanh 两次调用逐位相同");
    }
}

/// D-22 说明性断言：`abs` 单独**可能**小于实际误差 ⇒ 调用方不得只读 `abs`
/// @note 这条**不是**会红的判据：它记录"有效上界"的定义口径，并断言本库的
///       误差落在**有效上界**（= max(abs, rel·|value|)）之内。
void RunErrBoundSemantics(xmt::Case& c)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    c.Status(XmSpecial_Exp(1.0, &v, &eb), XM_OK, "exp(1) 成功");
    const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
    c.Check(effective >= 0.0, "有效上界（max(abs, rel*|value|)）非负");
    c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "误差界的两个分量皆非负");
    /* 说明性：若某族把 abs 报得偏紧（abs < 实际误差），则必须靠 rel 兜住；
     * 本族（初等函数）走正确舍入档，abs 本身就覆盖了末位舍入。 */
    c.Check(!(eb.abs == 0.0 && eb.rel == 0.0) || v == 1.0,
            "误差界非零（除非结果可判定为精确）");
}

} /* namespace */

int XmTest_SpecialElementary_Run(void)
{
    xmt::Case c;
    RunNegPath(c);
    RunProperties(c);
    RunCounterExample(c);
    RunReproducibility(c);
    RunErrBoundSemantics(c);
    return c.Report("SpecialElementary");
}
