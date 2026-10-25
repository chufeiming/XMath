/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestGamma.cpp
 *  模块:   tests/Unit/Special（L7 特殊函数族）
 *  职责:   Γ 族的负路径 / 验收锚点 / 性质 / 反例 / 可复现性断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本套件不含 MPFR**：MPFR 参照在独立可执行文件里（`Reference/`）⇒ 主
 *      测试二进制零外部依赖。本套件负责 11 篇 §6 的 Γ 族验收锚点 1–4 与
 *      负路径、性质、反例、可复现性。
 *
 *      **锚点逐条对应 11 篇 §6**：
 *      1. Γ(n) 在 n = 1..22 恒等于 (n−1)! 的双精度精确值（**逐位相等**）；
 *      2. Γ(x+1) = x·Γ(x) 在 1000 个随机 x 上相对差 <= 1e-14（O4 自洽）；
 *      3. lgamma(200) 有限且与 log(199!) 的 long double 口径相对差 <= 1e-15；
 *         **同时** Gamma(200) 返回 XM_NUMERIC（溢出）且不写出参 ⇒ **lgamma
 *         作为一等 API 的存在性被断言**；
 *      4. Γ 在 x 接近负整数时，**误差界如实放大**（不得给小幅界）。
 *
 *      **反例必须命中**（11 篇 §6 锚点 3 的"lgamma 一等 API"存在性）：朴素
 *      `lgamma(x) = log(gamma(x))` 在 x = 200 处必然溢出（Γ(200) = 1.12e374
 *      超出 f64 范围；实测 Γ(171.5) = 9.48e307 尚不溢出，Γ(172) 起溢出）⇒ 断言
 *      "朴素实现失效"必红 ⇒ 证明"lgamma 必须是一等 API"这条契约**不是**空话。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Special/Gamma.h
 *  导出:   XmTest_SpecialGamma_Run
 *  不变量: ① 失败路径不写出参；② 同输入两次调用逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第二批 —— Γ 族测试）
 *      2026-10-25  rev2  **补 f32 档（`XmSpecial_LGammaF` / `XmSpecial_GammaIncF`）
 *                      的负路径断言**（W-N4e）：两条 f32 档入口此前在 `tests/` 全树
 *                      **零出现** ⇒ 逐条补齐 NaN / 空出参 ⇒ `XM_BAD_PARAM`、极点
 *                      （非正整数）⇒ `XM_DOMAIN`、`a <= 0` / `x < 0` ⇒
 *                      `XM_DOMAIN`、结果溢出 ⇒ `XM_NUMERIC`、中间量溢出 ⇒
 *                      `XM_NUMERIC` ⇒ 并补"失败不写 value 与 err"（`Gamma.h:549`
 *                      明文）与"成功时恒写入 err"⇒ **只改测试 ⇒ 公共 API 签名与
 *                      ABI 零漂移**。
 *      2026-10-25  rev3  **补 f32 档的取整与自报界回归锚**（W-N5c）：① 三个 f32
 *                      入口的**逐位已知答案**（期望位模式由 MPFR 256 位直接舍入到
 *                      float 算出）；② **末位舍入项必须计入自报界**（abs >=
 *                      0.5·ulp32）—— 这条正是 `LGammaF` / `GammaIncF` / `GammaF`
 *                      此前真实存在的缺口；③ f32 档的"真精确"门槛是 24 位
 *                      （n <= 11 精确，n >= 12 必须是正确舍入值）。**只改测试 ⇒
 *                      公共 API 签名与 ABI 零漂移**。
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/Gamma.h"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

namespace {

/// 哨兵值：用于验证"失败路径不写出参"（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// float 的位模式（逐位比较；**不用**浮点 == 作逻辑判断：22 篇 §4）
uint32_t FloatBits(float f)
{
    uint32_t b = 0;
    std::memcpy(&b, &f, sizeof b);
    return b;
}

/// f32 档的半个 ulp（末位舍入项的尺度）
double HalfUlpF32(float f)
{
    if (f == 0.0f) {
        return static_cast<double>(std::numeric_limits<float>::denorm_min()) * 0.5;
    }
    int e = 0;
    std::frexp(f, &e);
    return std::ldexp(1.0, e - 25);
}

/// x 是否是**整数**（有界零判定：trunc 精确 ⇒ 整数的差恰为 0；22 篇 §4 的
/// 「判零必须走有界判定」在此以 eps = 0 表达"结构性的精确整数"）
bool IsIntegralArg(double x)
{
    return std::fabs(x - std::trunc(x)) <= 0.0;
}

/// x 是否落在 Γ 的 f32 档"真精确"区间（整数 1..11 ⇒ (n−1)! 可被 float 精确表示）
/// @note 该区间的误差界**合法地**是 {0, 0}（真精确，不是"用 0 冒充精确"）；
///       区间外（一般路径与 n >= 12）必须含末位舍入项。
bool IsExactFactorialArgF32(double x)
{
    if ((x < 1.0) || (x > 11.0)) {
        return false;
    }
    return IsIntegralArg(x);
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

/// 负路径
void RunNegPath(xmt::Case& c)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    double v = kSentinel;
    XmErrBound eb{1.0, 1.0};

    c.Status(XmSpecial_Gamma(nan, &v, &eb), XM_BAD_PARAM, "Gamma(NaN) 判坏参数");
    c.Check(v == kSentinel, "Gamma(NaN) 不写 value");
    c.Check(eb.abs == 1.0 && eb.rel == 1.0, "Gamma(NaN) 不写 err");
    c.Status(XmSpecial_LGamma(nan, &v, &eb), XM_BAD_PARAM, "LGamma(NaN) 判坏参数");
    c.Status(XmSpecial_GammaInc(nan, 1.0, &v, &eb), XM_BAD_PARAM, "GammaInc(NaN,x) 判坏参数");
    c.Status(XmSpecial_GammaInc(1.0, nan, &v, &eb), XM_BAD_PARAM, "GammaInc(a,NaN) 判坏参数");
    c.Status(XmSpecial_Gamma(1.0, nullptr, &eb), XM_BAD_PARAM, "Gamma 空 value 判坏参数");
    c.Status(XmSpecial_Gamma(1.0, &v, nullptr), XM_BAD_PARAM, "Gamma 空 err 判坏参数");
    c.Status(XmSpecial_LGamma(1.0, nullptr, &eb), XM_BAD_PARAM, "LGamma 空 value 判坏参数");
    c.Status(XmSpecial_GammaInc(1.0, 1.0, nullptr, &eb), XM_BAD_PARAM, "GammaInc 空 value 判坏参数");

    /* 非正整数是 Γ 的极点 ⇒ 定义域外（不返回 ±inf 冒充结果） */
    v = kSentinel;
    c.Status(XmSpecial_Gamma(0.0, &v, &eb), XM_DOMAIN, "Gamma(0) 判定义域外");
    c.Check(v == kSentinel, "Gamma(0) 不写 value");
    c.Status(XmSpecial_Gamma(-3.0, &v, &eb), XM_DOMAIN, "Gamma(-3) 判定义域外");
    c.Check(v == kSentinel, "Gamma(-3) 不写 value");
    c.Status(XmSpecial_LGamma(-2.0, &v, &eb), XM_DOMAIN, "LGamma(-2) 判定义域外");
    c.Check(v == kSentinel, "LGamma(-2) 不写 value");

    /* 定义域外（不完全 Γ 要求 a > 0、x >= 0） */
    c.Status(XmSpecial_GammaInc(0.0, 1.0, &v, &eb), XM_DOMAIN, "GammaInc(a=0) 判定义域外");
    c.Status(XmSpecial_GammaInc(1.0, -1.0, &v, &eb), XM_DOMAIN, "GammaInc(x<0) 判定义域外");

    /* 溢出 ⇒ XM_NUMERIC 且不写出参（锚点 3 的一半） */
    v = kSentinel;
    c.Status(XmSpecial_Gamma(200.0, &v, &eb), XM_NUMERIC, "Gamma(200) 溢出判数值失效");
    c.Check(v == kSentinel, "Gamma(200) 溢出不写 value");
    c.Check(eb.abs == 1.0 && eb.rel == 1.0, "Gamma(200) 溢出不写 err");

    /* f32 档同样有负路径 */
    float fv = static_cast<float>(kSentinel);
    XmErrBound feb{1.0, 1.0};
    c.Status(XmSpecial_GammaF(nan, &fv, &feb), XM_BAD_PARAM, "GammaF(NaN) 判坏参数");
    c.Check(fv == static_cast<float>(kSentinel), "GammaF(NaN) 不写 value");
    c.Status(XmSpecial_GammaF(0.0f, &fv, &feb), XM_DOMAIN, "GammaF(0) 判定义域外");
    c.Status(XmSpecial_GammaF(1.0f, nullptr, &feb), XM_BAD_PARAM, "GammaF 空 value 判坏参数");
}

/// f32 档（`XmSpecial_LGammaF` / `XmSpecial_GammaIncF`）的负路径与档级契约
/// @note **为什么 f32 档必须单独断言**（不能靠 f64 档的断言顺带覆盖）：两档是同
///       一份模板的**不同实例化**，但 f32 档有**自己的**状态码契约 —— ① 舍入到
///       f32 档时可因 **f32 量程**失败 ⇒ `XM_NUMERIC`（f64 档同一输入有限）；
///       ② 极点 / 定义域判定虽同构，但失败码仍需各自钉住 ⇒ f64 的断言证明不了
///       f32 档的任���一条失败码。
/// @note **"失败不写出参"用哨兵法**（`Gamma.h:549` 明文）：value 与 err 的初值取
///       **不可能是合法结果**的哨兵（err 用负值：误差界的分量按契约恒非负）。
void RunNegPathF32(xmt::Case& c)
{
    const float nanf = std::numeric_limits<float>::quiet_NaN();
    const float sentF = static_cast<float>(kSentinel);
    /* err 的"未写入"哨兵：误差界分量按契约恒非负 ⇒ 负值即"没写" */
    const XmErrBound ebUnwritten{-1.0, -1.0};

    /* ── XmSpecial_LGammaF ── */
    {
        float v = sentF;
        XmErrBound eb = ebUnwritten;
        c.Status(XmSpecial_LGammaF(nanf, &v, &eb), XM_BAD_PARAM, "LGammaF(NaN) 判坏参数");
        c.Check(v == sentF, "LGammaF(NaN) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "LGammaF(NaN) 不写 err");
        v = sentF;
        eb = ebUnwritten;
        c.Status(XmSpecial_LGammaF(1.0f, nullptr, &eb), XM_BAD_PARAM, "LGammaF 空 value 判坏参数");
        v = sentF;
        eb = ebUnwritten;
        c.Status(XmSpecial_LGammaF(1.0f, &v, nullptr), XM_BAD_PARAM, "LGammaF 空 err 判坏参数");
        /* 极点：非正整数处 log|Γ| 无有限值 ⇒ XM_DOMAIN */
        v = sentF;
        eb = ebUnwritten;
        c.Status(XmSpecial_LGammaF(-2.0f, &v, &eb), XM_DOMAIN, "LGammaF(-2) 判定义域外");
        c.Check(v == sentF, "LGammaF 极点不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel,
                "LGammaF 极点不写 err");
        v = sentF;
        eb = ebUnwritten;
        c.Status(XmSpecial_LGammaF(0.0f, &v, &eb), XM_DOMAIN, "LGammaF(0) 判定义域外");
        c.Check(v == sentF, "LGammaF(0) 不写 value");
        /* 结果溢出：log|Γ(3e38)| 在 f64 档有限、在 f32 档超出量程 ⇒ XM_NUMERIC */
        v = sentF;
        eb = ebUnwritten;
        c.Status(XmSpecial_LGammaF(3.0e38f, &v, &eb), XM_NUMERIC, "LGammaF 结果溢出判数值失效");
        c.Check(v == sentF, "LGammaF 溢出不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "LGammaF 溢出不写 err");
        /* 对照：同一输入在 f64 档**有限** ⇒ 该失败码是 f32 档自有契约 */
        double dv = 0.0;
        XmErrBound deb{1.0, 1.0};
        c.Status(XmSpecial_LGamma(3.0e38, &dv, &deb), XM_OK, "LGamma(3e38) 在 f64 档成功（对照）");
        /* 成功路径：err 恒写入 */
        v = 0.0f;
        eb = ebUnwritten;
        c.Status(XmSpecial_LGammaF(5.0f, &v, &eb), XM_OK, "LGammaF(5) 成功");
        c.Check(std::isfinite(static_cast<double>(v)), "LGammaF(5) 有限");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "LGammaF 成功时恒写入 err");
    }

    /* ── XmSpecial_GammaIncF ── */
    {
        float v = sentF;
        XmErrBound eb = ebUnwritten;
        c.Status(XmSpecial_GammaIncF(nanf, 1.0f, &v, &eb), XM_BAD_PARAM,
                 "GammaIncF(NaN,x) 判坏参数");
        c.Check(v == sentF, "GammaIncF(NaN,x) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel,
                "GammaIncF(NaN,x) 不写 err");
        v = sentF;
        eb = ebUnwritten;
        c.Status(XmSpecial_GammaIncF(1.0f, nanf, &v, &eb), XM_BAD_PARAM,
                 "GammaIncF(a,NaN) 判坏参数");
        c.Check(v == sentF, "GammaIncF(a,NaN) 不写 value");
        v = sentF;
        eb = ebUnwritten;
        c.Status(XmSpecial_GammaIncF(1.0f, 1.0f, nullptr, &eb), XM_BAD_PARAM,
                 "GammaIncF 空 value 判坏参数");
        v = sentF;
        eb = ebUnwritten;
        c.Status(XmSpecial_GammaIncF(1.0f, 1.0f, &v, nullptr), XM_BAD_PARAM,
                 "GammaIncF 空 err 判坏参数");
        /* 定义域：a <= 0（正则化要求 Γ(a) 有限且为正）、x < 0 */
        v = sentF;
        eb = ebUnwritten;
        c.Status(XmSpecial_GammaIncF(0.0f, 1.0f, &v, &eb), XM_DOMAIN,
                 "GammaIncF(a=0) 判定义域外");
        c.Check(v == sentF, "GammaIncF(a=0) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel,
                "GammaIncF(a=0) 不写 err");
        v = sentF;
        eb = ebUnwritten;
        c.Status(XmSpecial_GammaIncF(1.0f, -1.0f, &v, &eb), XM_DOMAIN,
                 "GammaIncF(x<0) 判定义域外");
        c.Check(v == sentF, "GammaIncF(x<0) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel,
                "GammaIncF(x<0) 不写 err");
        /* 中间量溢出：x 极大时 exp 因子的指数超出 exp 内核的可表示范围 ⇒ XM_NUMERIC
         * （内部按 f64 计算 ⇒ 与 f64 档同阈值；`Gamma.h:160-163` 明文） */
        v = sentF;
        eb = ebUnwritten;
        c.Status(XmSpecial_GammaIncF(1.0f, 1.0e30f, &v, &eb), XM_NUMERIC,
                 "GammaIncF 中间量溢出判数值失效");
        c.Check(v == sentF, "GammaIncF 中间量溢出不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel,
                "GammaIncF 中间量溢出不写 err");
        /* 成功路径：err 恒写入 */
        v = 0.0f;
        eb = ebUnwritten;
        c.Status(XmSpecial_GammaIncF(1.0f, 1.0f, &v, &eb), XM_OK, "GammaIncF(1,1) 成功");
        c.Check(std::isfinite(static_cast<double>(v)), "GammaIncF(1,1) 有限");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "GammaIncF 成功时恒写入 err");
    }
}

/// 锚点 1：Γ(n) 在 n = 1..22 恒等于 (n−1)! 的**双精度精确值**（逐位相等）
void RunAnchorExactFactorial(xmt::Case& c)
{
    double fact = 1.0;
    for (int n = 1; n <= 22; ++n) {
        if (n > 1) {
            fact *= static_cast<double>(n - 1);
        }
        double v = 0.0;
        XmErrBound eb{1.0, 1.0};
        c.Status(XmSpecial_Gamma(static_cast<double>(n), &v, &eb), XM_OK, "Gamma(正整数) 成功");
        c.Check(v == fact, "Gamma(n) = (n-1)! 逐位相等");
    }
}

/// 锚点 2：Γ(x+1) = x·Γ(x)（1000 个随机 x，O4 自洽）
void RunAnchorFunctionalEquation(xmt::Case& c)
{
    uint64_t state = 0x1234ABCD5678EF01ULL;
    int checks = 0;
    for (int i = 0; i < 1000; ++i) {
        const double x = NextPoint(&state, 0.05, 20.0);
        double g = 0.0;
        double g1 = 0.0;
        XmErrBound eb{0.0, 0.0};
        if (XmSpecial_Gamma(x, &g, &eb) != XM_OK) {
            continue;
        }
        if (XmSpecial_Gamma(x + 1.0, &g1, &eb) != XM_OK) {
            continue;
        }
        c.RelT("Gamma(x+1) = x*Gamma(x)", x, g1, x * g, 1e-14, "11 篇 §6 锚点 2：容差 1e-14");
        ++checks;
    }
    c.Check(checks == 1000, "锚点 2 覆盖了 1000 个随机点");
}

/// 锚点 3：lgamma(200) 有限且与 log(199!) 一致；Gamma(200) 溢出
void RunAnchorLgammaIsFirstClass(xmt::Case& c)
{
    double lg = 0.0;
    XmErrBound eb{0.0, 0.0};
    c.Status(XmSpecial_LGamma(200.0, &lg, &eb), XM_OK, "LGamma(200) 成功（不溢出）");
    c.Check(std::isfinite(lg), "LGamma(200) 有限");

    /* log(199!) 用 long double 自算（O2 中等强度：级数/连乘，零外部依赖） */
    long double lf = 0.0L;
    for (int i = 1; i <= 199; ++i) {
        lf += std::log(static_cast<long double>(i));
    }
    c.Rel("LGamma(200) 与 log(199!) 一致", lg, static_cast<double>(lf), 1e-15,
          "11 篇 §6 锚点 3：long double 口径，容差 1e-15");

    /* 同时 Gamma(200) 必须溢出 ⇒ lgamma 作为一等 API 的存在性被断言 */
    double g = kSentinel;
    c.Status(XmSpecial_Gamma(200.0, &g, &eb), XM_NUMERIC, "Gamma(200) 溢出（lgamma 的存在理由）");
    c.Check(g == kSentinel, "Gamma(200) 溢出不写 value");
}

/// 锚点 4：Γ 接近负整数（极点邻域）时误差界**如实放大**
void RunAnchorIllConditionedBound(xmt::Case& c)
{
    const double kNear = -10.0 + 1.0e-12;
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    c.Status(XmSpecial_Gamma(kNear, &v, &eb), XM_OK, "Gamma(负整数邻域) 成功");
    const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
    c.Check(effective > 1.0e-6 * std::fabs(v),
            "Γ 极点邻域的误差界如实放大（> 1e-6 量级）");
    /* 锚点 4 的字面口径：**err.abs** 必须大于 |value| 的 1e-6 量级（放大记在 abs
     * 分量上，rel 分量保持固定的相对档）⇒ 不得只读 rel。 */
    c.Check(eb.abs > 1.0e-6 * std::fabs(v), "Γ 极点邻域的 err.abs 如实放大（锚点 4 字面口径）");
    /* 阴性对照：良态点（x = -5.5，远离极点）的界必须**小得多**⇒ 放大是"如实"的，
     * 不是"一律给大界"。 */
    double w = 0.0;
    XmErrBound eb2{0.0, 0.0};
    c.Status(XmSpecial_Gamma(-5.5, &w, &eb2), XM_OK, "Gamma(良态点) 成功");
    c.Check(eb2.abs < eb.abs, "良态点的误差界显著小于极点邻域 ⇒ 放大是如实的");
}

/// 性质：反射公式 Γ(x)·Γ(1−x) = π/sin(πx)（O4 自洽，负半轴的核心恒等式）
void RunProperties(xmt::Case& c)
{
    const double kGrid[] = {-0.5, -1.5, -2.5, -3.5, -0.25, -0.75};
    const int kGridN = static_cast<int>(sizeof(kGrid) / sizeof(kGrid[0]));
    for (int i = 0; i < kGridN; ++i) {
        const double x = kGrid[i];
        double g = 0.0;
        double g1 = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Gamma(x, &g, &eb), XM_OK, "Gamma(负半轴) 成功");
        c.Status(XmSpecial_Gamma(1.0 - x, &g1, &eb), XM_OK, "Gamma(1-x) 成功");
        /* π/sin(πx)：用 long double 自算（O2） */
        const long double pi = std::acos(-1.0L);
        const long double sp = std::sin(pi * static_cast<long double>(x));
        const long double rhs = static_cast<long double>(pi) / sp;
        c.RelT("Gamma(x)*Gamma(1-x) = pi/sin(pi*x)", x, g * g1, static_cast<double>(rhs), 1e-13,
               "O4 自洽：反射公式，容差 1e-13");
    }
}

/// 反例：朴素 `lgamma = log(gamma)` 在 x = 200 处**必然失效**
/// @note Γ(200) = 1.12e374 超出 f64 范围（实测：Γ(171.5) = 9.48e307 仍不溢出，
///       Γ(172) 起返回 XM_NUMERIC）⇒ 朴素实现在这里拿不到有限值。
void RunCounterExample(xmt::Case& c)
{
    const double x = 200.0;
    double g = kSentinel;
    XmErrBound eb{0.0, 0.0};
    c.Status(XmSpecial_Gamma(x, &g, &eb), XM_NUMERIC, "Gamma(200) 溢出（朴素 lgamma 的死因）");
    c.Check(g == kSentinel, "Gamma(200) 溢出不写 value");

    /* 朴素实现：log(gamma(x)) ⇒ 在这里拿不到有限值 */
    const double naive = std::log(g);  /* g 未被写 ⇒ 仍是哨兵 ⇒ 朴素实现失效 */
    c.Check(!std::isfinite(naive), "朴素 lgamma = log(gamma) 在 x=200 处失效 ⇒ 反例命中");

    /* 本库的 lgamma 必须是有限值（这就是"一等 API"的价值） */
    double lg = 0.0;
    c.Status(XmSpecial_LGamma(x, &lg, &eb), XM_OK, "LGamma(200) 成功");
    c.Check(std::isfinite(lg), "LGamma(200) 有限");
    c.Check(lg > 0.0, "LGamma(200) 为正（log|Γ(200)| > 0）");
}

/// 可复现性
void RunReproducibility(xmt::Case& c)
{
    const double kGrid[] = {0.5, 1.5, 5.5, 20.5, -0.5, -2.5, 170.0};
    const int kGridN = static_cast<int>(sizeof(kGrid) / sizeof(kGrid[0]));
    for (int i = 0; i < kGridN; ++i) {
        const double x = kGrid[i];
        double a = 0.0;
        double b = 0.0;
        XmErrBound e1{0.0, 0.0};
        XmErrBound e2{0.0, 0.0};
        c.Status(XmSpecial_Gamma(x, &a, &e1), XM_OK, "Gamma 第一次调用成功");
        c.Status(XmSpecial_Gamma(x, &b, &e2), XM_OK, "Gamma 第二次调用成功");
        c.Check(a == b, "Gamma 两次调用逐位相同");
        c.Status(XmSpecial_LGamma(x, &a, &e1), XM_OK, "LGamma 第一次调用成功");
        c.Status(XmSpecial_LGamma(x, &b, &e2), XM_OK, "LGamma 第二次调用成功");
        c.Check(a == b, "LGamma 两次调用逐位相同");
    }
}

/// D-22 说明性断言：有效上界 = max(abs, rel·|value|)；**不得只读 abs**
void RunErrBoundSemantics(xmt::Case& c)
{
    /* 说明性用例：lgamma(1.0) = 0 ⇒ abs 分量可能单独小于实际误差 ⇒
     * 调用方必须用 max(abs, rel·|value|) 判定（本条记录该口径，不判红）。 */
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    c.Status(XmSpecial_LGamma(1.0, &v, &eb), XM_OK, "LGamma(1) 成功");
    const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
    c.Check(effective >= 0.0, "有效上界（max(abs, rel*|value|)）非负");
    c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "误差界的两个分量皆非负");
}

/// f32 档的取整回归与自报界口径（W-N5c）
/// @note ① **逐位已知答案**（期望位模式由 MPFR 4.2.2 @ 256 位**直接**舍入到
///       float 算出，2026-10-25 实测；原始读数见交付报告）；
///       ② **末位舍入项必须计入自报界**（D-22 的有效上界 = max(abs, rel·|value|)；
///       f32 档的 rel 分量是 f64 口径的 8u，比 0.5·ulp32 小约 2^24 倍 ⇒ 不补
///       这一项，有效上界就**小于实际误差** ⇒ 这是 `LGammaF` / `GammaIncF`
///       此前真实存在的缺口）；
///       ③ f32 档的"真精确"门槛是 **24 位**（10! < 2^24 <= 11!）⇒ n <= 11 才是
///       真精确，n >= 12 必须是**正确舍入**值（**不得**填 {0, 0}：那是用 0 冒充
///       精确，03 篇 §3.1）。
void RunF32RoundingAndBounds(xmt::Case& c)
{
    struct Item {
        const char* name;
        float x;
        uint32_t expect;
    };
    const Item kGamma[] = {
        {"GammaF(0.5f)", 0.5f, 0x3FE2DFC5u},  {"GammaF(-0.5f)", -0.5f, 0xC062DFC5u},
        {"GammaF(0.25f)", 0.25f, 0x406809FEu}, {"GammaF(1.0f)", 1.0f, 0x3F800000u},
        {"GammaF(0.1f)", 0.1f, 0x41183754u},   {"GammaF(3.0f)", 3.0f, 0x40000000u},
        {"GammaF(12.5f)", 12.5f, 0x4D028106u},
    };
    for (const Item& it : kGamma) {
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_GammaF(it.x, &v, &eb), XM_OK, "GammaF 正常点成功");
        c.Check(FloatBits(v) == it.expect, it.name);
        if (!IsExactFactorialArgF32(static_cast<double>(it.x))) {
            c.Check(eb.abs >= HalfUlpF32(v), "GammaF 的自报界含末位舍入项");
        }
    }
    const Item kLGamma[] = {
        {"LGammaF(0.5f)", 0.5f, 0x3F128682u},   {"LGammaF(-0.5f)", -0.5f, 0x3FA1FC4Du},
        {"LGammaF(0.25f)", 0.25f, 0x3FA4DDECu}, {"LGammaF(1.0f)", 1.0f, 0x00000000u},
        {"LGammaF(0.1f)", 0.1f, 0x40102C72u},   {"LGammaF(3.0f)", 3.0f, 0x3F317218u},
        {"LGammaF(12.5f)", 12.5f, 0x4195DFF2u},
    };
    for (const Item& it : kLGamma) {
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_LGammaF(it.x, &v, &eb), XM_OK, "LGammaF 正常点成功");
        c.Check(FloatBits(v) == it.expect, it.name);
        c.Check(eb.abs >= HalfUlpF32(v), "LGammaF 的自报界含末位舍入项");
    }
    struct Item2 {
        const char* name;
        float x;
        uint32_t expect;
    };
    const Item2 kGInc[] = {
        {"GammaIncF(2, 0.5f)", 0.5f, 0x3DB8BCE1u},  {"GammaIncF(2, 0.25f)", 0.25f, 0x3CD9147Au},
        {"GammaIncF(2, 1.0f)", 1.0f, 0x3E874A9Du},  {"GammaIncF(2, 0.1f)", 0.1f, 0x3B9950F5u},
        {"GammaIncF(2, 3.0f)", 3.0f, 0x3F4D049Eu},  {"GammaIncF(2, 12.5f)", 12.5f, 0x3F7FFCB4u},
    };
    for (const Item2& it : kGInc) {
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_GammaIncF(2.0f, it.x, &v, &eb), XM_OK, "GammaIncF 正常点成功");
        c.Check(FloatBits(v) == it.expect, it.name);
        c.Check(eb.abs >= HalfUlpF32(v), "GammaIncF 的自报界含末位舍入项");
    }
    /* f32 档的"真精确"门槛：(n−1)! 必须能被 float 精确表示（24 位） */
    {
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_GammaF(11.0f, &v, &eb), XM_OK, "GammaF(11) 成功");
        c.Check(eb.abs == 0.0 && eb.rel == 0.0, "GammaF(11) 在 f32 档真精确（10! < 2^24）");
        c.Status(XmSpecial_GammaF(12.0f, &v, &eb), XM_OK, "GammaF(12) 成功");
        c.Check(eb.abs > 0.0, "GammaF(12) 在 f32 档不是精确值（11! > 2^24）⇒ 界必须非零");
        c.Check(eb.abs >= HalfUlpF32(v), "GammaF(12) 的界含末位舍入项");
    }
}

} /* namespace */

int XmTest_SpecialGamma_Run(void)
{
    xmt::Case c;
    RunNegPath(c);
    RunNegPathF32(c);
    RunAnchorExactFactorial(c);
    RunAnchorFunctionalEquation(c);
    RunAnchorLgammaIsFirstClass(c);
    RunAnchorIllConditionedBound(c);
    RunProperties(c);
    RunCounterExample(c);
    RunReproducibility(c);
    RunErrBoundSemantics(c);
    RunF32RoundingAndBounds(c);
    return c.Report("SpecialGamma");
}
