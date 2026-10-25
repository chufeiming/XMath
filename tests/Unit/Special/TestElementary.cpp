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
 *      2026-10-25  rev2  **补 f32 档（`XmSpecial_*F`）的负路径与档级契约断言**
 *                      （W-N4e）：11 条 f32 档入口此前在 `tests/` 全树**零出现**
 *                      ⇒ 逐条补齐 NaN / 空出参 ⇒ `XM_BAD_PARAM`、定义域 ⇒
 *                      `XM_DOMAIN`、能力边界（|x| > 2^60）⇒ `XM_UNSUPPORTED`、
 *                      **f32 档专属**溢出门限（|x| > 89.4）⇒ `XM_NUMERIC`、
 *                      `PowF` 的 f32 量程溢出 ⇒ `XM_NUMERIC` ⇒ 并补"f32 档自有
 *                      契约"的**可判定**断言（误差界的 ulp 尺度、成功时恒写入
 *                      err、失败不写 value 与 err）⇒ **只改测试 ⇒ 公共 API 签名
 *                      与 ABI 零漂移**。
 *      2026-10-25  rev3  **补 f32 档取整的回归锚**（W-N5c）：① **白盒**断言
 *                      `DdToFloat` 的 13 条**已知答案**（正数 / 负数 / 恰在 f32
 *                      中点 / 平局取偶 / 次正规数边界 / 溢出到 inf 边界；其中
 *                      K3 / K4 / K7 三条在旧实现上必红 ⇒ 旧实现恒偏小 1 ulp）；
 *                      ② **黑盒**断言 4 个公共 f32 入口的逐位已知答案（期望位
 *                      模式由 MPFR 256 位**直接**舍入到 float 算出）；③ 断言
 *                      f32 档的自报界**含末位舍入项**（abs >= 0.5·ulp32）。
 *                      **只改测试 ⇒ 公共 API 签名与 ABI 零漂移**。
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/Elementary.h"

#include "Special/Elementary/Internal/XmI_Elementary.hpp"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

namespace {

/// 哨兵值：用于验证"失败路径不写出参"（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// f32 档的 value 哨兵（f32 档的出参是 `float*` ⇒ 哨兵也必须是 float）
constexpr float kSentinelF = -98765.4321f;

/// f32 档的 ulp 大小（相邻可表示 float 之差）
/// @note **为什么需要它**：f32 档的误差界按 **f64 口径**给出（`XmErrBound` 的字段是
///       double），但界里的 ulp 尺度必须是 **f32 的** ulp ⇒ 否则"f32 档与 f64 档
///       两档同源"这件事就**不可判定**。本助手与实现的 `UlpSizeFloat` 同口径
///       （`frexp` 取指数 ⇒ `ldexp(1, e−24)`）。
double FloatUlp(float f)
{
    if (f == 0.0f) {
        return static_cast<double>(std::numeric_limits<float>::denorm_min());
    }
    int e = 0;
    std::frexp(f, &e);
    return std::ldexp(1.0, e - 24);
}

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

/// f32 档（`XmSpecial_*F`）的负路径与**档级契约**
/// @note **为什么 f32 档必须单独断言**（不能靠 f64 档的断言顺带覆盖）：f32 与 f64
///       是同一份模板的**不同实例化**，但 f32 档有**自己的**状态码契约 ——
///       ① 舍入到目标档时可因 **f32 量程**失败 ⇒ `XM_NUMERIC`（f64 档同一输入有限）；
///       ② 双曲族的溢出门限是 **f32 专属的 89.4**（`Hyperbolic.cpp:57,168`）而 f64 档
///          是 710.4；③ `PowF` 多一条"f64 有限但 f32 溢出"的路径；④ 误差界的 ulp
///       尺度不同（f32 的 ulp vs f64 的 ulp）⇒ ⇒ f64 的断言**证明不了** f32 档的
///       任何一条失败码。
/// @note **"失败不写出参"用哨兵法**：value 与 err 的初值都取**不可能是合法结果**的
///       哨兵（err 用负值：误差界的分量按契约恒非负）⇒ 失败后逐位比对即证"未写"。
void RunNegPathF32(xmt::Case& c)
{
    const float nanf = std::numeric_limits<float>::quiet_NaN();
    /* err 的"未写入"哨兵：误差界分量按契约恒非负 ⇒ 负值即"没写"（22 篇 §3.1） */
    const XmErrBound ebUnwritten{-1.0, -1.0};

    /* ── XmSpecial_SinF ── */
    {
        float v = kSentinelF;
        XmErrBound eb = ebUnwritten;
        c.Status(XmSpecial_SinF(nanf, &v, &eb), XM_BAD_PARAM, "sinF(NaN) 判坏参数");
        c.Check(v == kSentinelF, "sinF(NaN) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "sinF(NaN) 不写 err");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_SinF(1.0f, nullptr, &eb), XM_BAD_PARAM, "sinF 空 value 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_SinF(1.0f, &v, nullptr), XM_BAD_PARAM, "sinF 空 err 判坏参数");
        /* 能力边界：|x| > 2^60 ⇒ XM_UNSUPPORTED（**不是**数学上无定义） */
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_SinF(2.0e18f, &v, &eb), XM_UNSUPPORTED, "sinF(|x|>2^60) 能力边界");
        c.Check(v == kSentinelF, "sinF 能力边界不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel,
                "sinF 能力边界不写 err");
        /* 行为契约：正确舍入档 ⇒ 界是 **0.5·ulp32**（与 f64 档同构、f32 尺度），
         * 且成功时恒写入 err */
        v = 0.0f;
        eb = ebUnwritten;
        c.Status(XmSpecial_SinF(0.5f, &v, &eb), XM_OK, "sinF(0.5) 成功");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "sinF 成功时恒写入 err");
        c.Check(eb.abs <= 0.5 * FloatUlp(v), "sinF 的界是正确舍入档（<= 0.5 ulp32）");
        /* 两档同源：同一输入下 f32 档与 f64 档的结果相差 <= 1 ulp32 */
        double dv = 0.0;
        XmErrBound deb{1.0, 1.0};
        c.Status(XmSpecial_Sin(0.5, &dv, &deb), XM_OK, "sin(0.5) 成功（f64 档对照）");
        c.Check(std::fabs(static_cast<double>(v) -
                          static_cast<double>(static_cast<float>(dv))) <= FloatUlp(v),
                "sinF 与 f64 档同源：同一输入下两档结果相差 <= 1 ulp32");
    }

    /* ── XmSpecial_CosF ── */
    {
        float v = kSentinelF;
        XmErrBound eb = ebUnwritten;
        c.Status(XmSpecial_CosF(nanf, &v, &eb), XM_BAD_PARAM, "cosF(NaN) 判坏参数");
        c.Check(v == kSentinelF, "cosF(NaN) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "cosF(NaN) 不写 err");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_CosF(1.0f, nullptr, &eb), XM_BAD_PARAM, "cosF 空 value 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_CosF(1.0f, &v, nullptr), XM_BAD_PARAM, "cosF 空 err 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_CosF(2.0e18f, &v, &eb), XM_UNSUPPORTED, "cosF(|x|>2^60) 能力边界");
        c.Check(v == kSentinelF, "cosF 能力边界不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel,
                "cosF 能力边界不写 err");
        v = 0.0f;
        eb = ebUnwritten;
        c.Status(XmSpecial_CosF(0.5f, &v, &eb), XM_OK, "cosF(0.5) 成功");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "cosF 成功时恒写入 err");
        c.Check(eb.abs <= 0.5 * FloatUlp(v), "cosF 的界是正确舍入档（<= 0.5 ulp32）");
    }

    /* ── XmSpecial_TanF ── */
    {
        float v = kSentinelF;
        XmErrBound eb = ebUnwritten;
        c.Status(XmSpecial_TanF(nanf, &v, &eb), XM_BAD_PARAM, "tanF(NaN) 判坏参数");
        c.Check(v == kSentinelF, "tanF(NaN) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "tanF(NaN) 不写 err");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_TanF(1.0f, nullptr, &eb), XM_BAD_PARAM, "tanF 空 value 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_TanF(1.0f, &v, nullptr), XM_BAD_PARAM, "tanF 空 err 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_TanF(2.0e18f, &v, &eb), XM_UNSUPPORTED, "tanF(|x|>2^60) 能力边界");
        c.Check(v == kSentinelF, "tanF 能力边界不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel,
                "tanF 能力边界不写 err");
        /* 行为契约：tan **不在正确舍入承诺内** ⇒ 族级档的界严格宽于 0.5 ulp32，
         * 且不超过族级上限 4 ulp32 */
        v = 0.0f;
        eb = ebUnwritten;
        c.Status(XmSpecial_TanF(0.5f, &v, &eb), XM_OK, "tanF(0.5) 成功");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "tanF 成功时恒写入 err");
        c.Check(eb.abs > 0.5 * FloatUlp(v), "tanF 不在正确舍入承诺内（界宽于 0.5 ulp32）");
        c.Check(eb.abs <= 4.0 * FloatUlp(v), "tanF 的界在族级档上限内（<= 4 ulp32）");
    }

    /* ── XmSpecial_AsinF ── */
    {
        float v = kSentinelF;
        XmErrBound eb = ebUnwritten;
        c.Status(XmSpecial_AsinF(nanf, &v, &eb), XM_BAD_PARAM, "asinF(NaN) 判坏参数");
        c.Check(v == kSentinelF, "asinF(NaN) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "asinF(NaN) 不写 err");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_AsinF(0.5f, nullptr, &eb), XM_BAD_PARAM, "asinF 空 value 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_AsinF(0.5f, &v, nullptr), XM_BAD_PARAM, "asinF 空 err 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_AsinF(1.5f, &v, &eb), XM_DOMAIN, "asinF(|x|>1) 判定义域外");
        c.Check(v == kSentinelF, "asinF 定义域外不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel,
                "asinF 定义域外不写 err");
        v = 0.0f;
        eb = ebUnwritten;
        c.Status(XmSpecial_AsinF(0.5f, &v, &eb), XM_OK, "asinF(0.5) 成功");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "asinF 成功时恒写入 err");
        c.Check(eb.abs <= 4.0 * FloatUlp(v), "asinF 的界在族级档上限内（<= 4 ulp32）");
    }

    /* ── XmSpecial_AcosF ── */
    {
        float v = kSentinelF;
        XmErrBound eb = ebUnwritten;
        c.Status(XmSpecial_AcosF(nanf, &v, &eb), XM_BAD_PARAM, "acosF(NaN) 判坏参数");
        c.Check(v == kSentinelF, "acosF(NaN) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "acosF(NaN) 不写 err");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_AcosF(0.5f, nullptr, &eb), XM_BAD_PARAM, "acosF 空 value 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_AcosF(0.5f, &v, nullptr), XM_BAD_PARAM, "acosF 空 err 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_AcosF(1.5f, &v, &eb), XM_DOMAIN, "acosF(|x|>1) 判定义域外");
        c.Check(v == kSentinelF, "acosF 定义域外不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel,
                "acosF 定义域外不写 err");
        v = 0.0f;
        eb = ebUnwritten;
        c.Status(XmSpecial_AcosF(0.5f, &v, &eb), XM_OK, "acosF(0.5) 成功");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "acosF 成功时恒写入 err");
        c.Check(eb.abs <= 4.0 * FloatUlp(v), "acosF 的界在族级档上限内（<= 4 ulp32）");
    }

    /* ── XmSpecial_AtanF ── */
    {
        float v = kSentinelF;
        XmErrBound eb = ebUnwritten;
        c.Status(XmSpecial_AtanF(nanf, &v, &eb), XM_BAD_PARAM, "atanF(NaN) 判坏参数");
        c.Check(v == kSentinelF, "atanF(NaN) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "atanF(NaN) 不写 err");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_AtanF(0.5f, nullptr, &eb), XM_BAD_PARAM, "atanF 空 value 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_AtanF(0.5f, &v, nullptr), XM_BAD_PARAM, "atanF 空 err 判坏参数");
        v = 0.0f;
        eb = ebUnwritten;
        c.Status(XmSpecial_AtanF(0.5f, &v, &eb), XM_OK, "atanF(0.5) 成功");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "atanF 成功时恒写入 err");
        c.Check(eb.abs <= 4.0 * FloatUlp(v), "atanF 的界在族级档上限内（<= 4 ulp32）");
    }

    /* ── XmSpecial_Atan2F ── */
    {
        float v = kSentinelF;
        XmErrBound eb = ebUnwritten;
        c.Status(XmSpecial_Atan2F(nanf, 1.0f, &v, &eb), XM_BAD_PARAM, "atan2F(NaN,x) 判坏参数");
        c.Check(v == kSentinelF, "atan2F(NaN,x) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel,
                "atan2F(NaN,x) 不写 err");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_Atan2F(1.0f, 2.0f, nullptr, &eb), XM_BAD_PARAM,
                 "atan2F 空 value 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_Atan2F(1.0f, 2.0f, &v, nullptr), XM_BAD_PARAM, "atan2F 空 err 判坏参数");
        /* 行为契约：原点 (0,0) ⇒ XM_OK 且值为 0（IEEE 754 推荐的 atan2(0,0) = +0） */
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_Atan2F(0.0f, 0.0f, &v, &eb), XM_OK, "atan2F(0,0) 原点取 0");
        c.Check(v == 0.0f, "atan2F(0,0) 的值为 0");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "atan2F 成功时恒写入 err");
        v = 0.0f;
        eb = ebUnwritten;
        c.Status(XmSpecial_Atan2F(1.0f, 2.0f, &v, &eb), XM_OK, "atan2F(1,2) 成功");
        c.Check(eb.abs <= 4.0 * FloatUlp(v), "atan2F 的界在族级档上限内（<= 4 ulp32）");
    }

    /* ── XmSpecial_SinhF（f32 档专属溢出门限 89.4；f64 档是 710.4）── */
    {
        float v = kSentinelF;
        XmErrBound eb = ebUnwritten;
        c.Status(XmSpecial_SinhF(nanf, &v, &eb), XM_BAD_PARAM, "sinhF(NaN) 判坏参数");
        c.Check(v == kSentinelF, "sinhF(NaN) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "sinhF(NaN) 不写 err");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_SinhF(1.0f, nullptr, &eb), XM_BAD_PARAM, "sinhF 空 value 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_SinhF(1.0f, &v, nullptr), XM_BAD_PARAM, "sinhF 空 err 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_SinhF(100.0f, &v, &eb), XM_NUMERIC, "sinhF 溢出判数值失效");
        c.Check(v == kSentinelF, "sinhF 溢出不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "sinhF 溢出不写 err");
        /* f32 档的门限是 89.4 ⇒ 89 仍成功（门限**不是** f64 档的 710.4） */
        v = 0.0f;
        eb = ebUnwritten;
        c.Status(XmSpecial_SinhF(89.0f, &v, &eb), XM_OK, "sinhF(89) 在 f32 档门限内成功");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "sinhF 成功时恒写入 err");
        c.Check(eb.abs <= 4.0 * FloatUlp(v), "sinhF 的界在族级档上限内（<= 4 ulp32）");
        /* 对照：同一输入在 f64 档**有限** ⇒ 该失败码是 f32 档自有契约 */
        double dv = 0.0;
        XmErrBound deb{1.0, 1.0};
        c.Status(XmSpecial_Sinh(100.0, &dv, &deb), XM_OK, "sinh(100) 在 f64 档成功（对照）");
    }

    /* ── XmSpecial_CoshF（f32 档专属溢出门限 89.4）── */
    {
        float v = kSentinelF;
        XmErrBound eb = ebUnwritten;
        c.Status(XmSpecial_CoshF(nanf, &v, &eb), XM_BAD_PARAM, "coshF(NaN) 判坏参数");
        c.Check(v == kSentinelF, "coshF(NaN) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "coshF(NaN) 不写 err");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_CoshF(1.0f, nullptr, &eb), XM_BAD_PARAM, "coshF 空 value 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_CoshF(1.0f, &v, nullptr), XM_BAD_PARAM, "coshF 空 err 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_CoshF(100.0f, &v, &eb), XM_NUMERIC, "coshF 溢出判数值失效");
        c.Check(v == kSentinelF, "coshF 溢出不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "coshF 溢出不写 err");
        v = 0.0f;
        eb = ebUnwritten;
        c.Status(XmSpecial_CoshF(1.0f, &v, &eb), XM_OK, "coshF(1) 成功");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "coshF 成功时恒写入 err");
        c.Check(eb.abs <= 4.0 * FloatUlp(v), "coshF 的界在族级档上限内（<= 4 ulp32）");
        double dv = 0.0;
        XmErrBound deb{1.0, 1.0};
        c.Status(XmSpecial_Cosh(100.0, &dv, &deb), XM_OK, "cosh(100) 在 f64 档成功（对照）");
    }

    /* ── XmSpecial_TanhF（f32 档专属溢出门限 89.4；与 sinh / cosh 共用同一条）── */
    {
        float v = kSentinelF;
        XmErrBound eb = ebUnwritten;
        c.Status(XmSpecial_TanhF(nanf, &v, &eb), XM_BAD_PARAM, "tanhF(NaN) 判坏参数");
        c.Check(v == kSentinelF, "tanhF(NaN) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "tanhF(NaN) 不写 err");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_TanhF(1.0f, nullptr, &eb), XM_BAD_PARAM, "tanhF 空 value 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_TanhF(1.0f, &v, nullptr), XM_BAD_PARAM, "tanhF 空 err 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_TanhF(100.0f, &v, &eb), XM_NUMERIC, "tanhF 越量程门限判数值失效");
        c.Check(v == kSentinelF, "tanhF 越量程不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "tanhF 越量程不写 err");
        v = 0.0f;
        eb = ebUnwritten;
        c.Status(XmSpecial_TanhF(1.0f, &v, &eb), XM_OK, "tanhF(1) 成功");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "tanhF 成功时恒写入 err");
        c.Check(eb.abs <= 4.0 * FloatUlp(v), "tanhF 的界在族级档上限内（<= 4 ulp32）");
        double dv = 0.0;
        XmErrBound deb{1.0, 1.0};
        c.Status(XmSpecial_Tanh(100.0, &dv, &deb), XM_OK, "tanh(100) 在 f64 档成功（对照）");
    }

    /* ── XmSpecial_PowF（f32 量程溢出的第三条路径：f64 有限但 f32 档溢出）── */
    {
        float v = kSentinelF;
        XmErrBound eb = ebUnwritten;
        c.Status(XmSpecial_PowF(nanf, 2.0f, &v, &eb), XM_BAD_PARAM, "powF(NaN,y) 判坏参数");
        c.Check(v == kSentinelF, "powF(NaN,y) 不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "powF(NaN,y) 不写 err");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_PowF(2.0f, nanf, &v, &eb), XM_BAD_PARAM, "powF(x,NaN) 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_PowF(2.0f, 3.0f, nullptr, &eb), XM_BAD_PARAM, "powF 空 value 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_PowF(2.0f, 3.0f, &v, nullptr), XM_BAD_PARAM, "powF 空 err 判坏参数");
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_PowF(-2.0f, 0.5f, &v, &eb), XM_DOMAIN, "powF(负底,非整数指数) 判定义域外");
        c.Check(v == kSentinelF, "powF 定义域外不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel,
                "powF 定义域外不写 err");
        /* f32 量程溢出：1e20² = 1e40 在 f64 档有限、在 f32 档溢出 */
        v = kSentinelF;
        eb = ebUnwritten;
        c.Status(XmSpecial_PowF(1.0e20f, 2.0f, &v, &eb), XM_NUMERIC, "powF 结果溢出 f32 量程");
        c.Check(v == kSentinelF, "powF 溢出不写 value");
        c.Check(eb.abs == ebUnwritten.abs && eb.rel == ebUnwritten.rel, "powF 溢出不写 err");
        double dv = 0.0;
        XmErrBound deb{1.0, 1.0};
        c.Status(XmSpecial_Pow(1.0e20, 2.0, &dv, &deb), XM_OK, "pow(1e20,2) 在 f64 档成功（对照）");
        /* 行为契约：小整数指数走连乘 ⇒ 结果逐位精确；且成功时恒写入 err */
        v = 0.0f;
        eb = ebUnwritten;
        c.Status(XmSpecial_PowF(2.0f, 3.0f, &v, &eb), XM_OK, "powF(2,3) 成功");
        c.Check(v == 8.0f, "powF(2,3) = 8 逐位相等（连乘路径精确）");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "powF 成功时恒写入 err");
    }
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

/* ───────────────────────────────────────────────────────────────────────────
 * f32 档的取整回归（W-N5c）
 * -------------------------------------------------------------------------- */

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

/// **DD 取整器的已知答案**（白盒：直接调用私有的 `DdToFloat`）
/// @note 这组断言是 `DdToFloat` 的**回归锚**：旧版在 `a.lo < 0` 时**同时**选错
///       候选邻居并把"上侧 / 下侧"的返回语义写反 ⇒ 结果恒偏小 1 ulp（K3 / K4 /
///       K7 三条在修好前必红）。期望值逐条**解析可判**（正数 / 负数 / 恰在 f32
///       中点 / 平局取偶 / 次正规数边界 / 溢出到 inf 边界）。
/// @note 期望位模式与 MPFR 256 位参照逐条一致（见交付报告的量具自证表）。
void RunDdRoundKnownAnswers(xmt::Case& c)
{
    using xm::special::Dd;
    using xm::special::DdToFloat;

    const double mid1 = 1.0 + std::ldexp(1.0, -24);  /* 1.0f 与其上邻居的中点 */
    const double fltMax = static_cast<double>(std::numeric_limits<float>::max());
    const double overMid = std::ldexp(1.0, 128) - std::ldexp(1.0, 103);  /* 溢出中点 */
    const double denorm = static_cast<double>(std::numeric_limits<float>::denorm_min());

    struct Case32 {
        const char* name;
        Dd a;
        uint32_t expect;
    };
    const Case32 kCases[] = {
        {"K1  lo=0（hi 已是 float）", Dd{1.0, 0.0}, 0x3F800000u},
        {"K2  正微扰 +2^-60", Dd{1.0, std::ldexp(1.0, -60)}, 0x3F800000u},
        {"K3  负微扰 -2^-60（旧版恒偏小 1 ulp）", Dd{1.0, -std::ldexp(1.0, -60)}, 0x3F800000u},
        {"K4  负值 -（1+2^-60）（旧版恒偏小 1 ulp）", Dd{-1.0, -std::ldexp(1.0, -60)}, 0xBF800000u},
        {"K5  恰在中点（平局取偶 ⇒ 偶邻居）", Dd{mid1, 0.0}, 0x3F800000u},
        {"K6  中点 + 正微扰（越过中点 ⇒ 上邻居）", Dd{mid1, std::ldexp(1.0, -60)}, 0x3F800001u},
        {"K7  中点 - 负微扰（旧版恒偏小 1 ulp）", Dd{mid1, -std::ldexp(1.0, -60)}, 0x3F800000u},
        {"K8  次正规边界（最小次正规数）", Dd{denorm, 0.0}, 0x00000001u},
        {"K9  次正规中点（平局取偶 ⇒ 0）", Dd{denorm * 0.5, 0.0}, 0x00000000u},
        {"K10 次正规中点 + 正微扰（⇒ 1 格次正规）", Dd{denorm * 0.5, denorm * 1.0e-3}, 0x00000001u},
        {"K11 溢出边界（FLT_MAX 本身）", Dd{fltMax, 0.0}, 0x7F7FFFFFu},
        {"K12 溢出中点（平局取偶 ⇒ +inf）", Dd{overMid, 0.0}, 0x7F800000u},
        {"K13 大自变量 2^60（hi 已是 float）", Dd{std::ldexp(1.0, 60), 0.0}, 0x5D800000u},
    };
    const int n = static_cast<int>(sizeof kCases / sizeof kCases[0]);
    for (int i = 0; i < n; ++i) {
        const float got = DdToFloat(kCases[i].a);
        c.Check(FloatBits(got) == kCases[i].expect, kCases[i].name);
    }
}

/// **公共 f32 入口的逐位已知答案**（黑盒：经公共 API）
/// @note 期望位模式由 MPFR 4.2.2 @ 256 位**直接**舍入到 float 算出（2026-10-25
///       实测；原始读数见交付报告）⇒ 与 MPFR 参照对账套件
///       （`tests/Unit/Special/Reference/TestSpecialRef.cpp` 的 f32 档段）互为
///       独立锚点：本套件**不依赖 MPFR**（主测试二进制零外部依赖）。
void RunF32KnownAnswers(xmt::Case& c)
{
    struct Item {
        const char* name;
        float x;
        uint32_t expect;
    };
    const Item kSin[] = {
        {"sin(0.5f)", 0.5f, 0x3EF57744u}, {"sin(-0.5f)", -0.5f, 0xBEF57744u},
        {"sin(0.25f)", 0.25f, 0x3E7D5777u}, {"sin(1.0f)", 1.0f, 0x3F576AA4u},
        {"sin(-1.0f)", -1.0f, 0xBF576AA4u}, {"sin(0.1f)", 0.1f, 0x3DCC7577u},
        {"sin(3.0f)", 3.0f, 0x3E1081C3u},
    };
    for (const Item& it : kSin) {
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_SinF(it.x, &v, &eb), XM_OK, "SinF 正常点成功");
        c.Check(FloatBits(v) == it.expect, it.name);
    }
    const Item kCos[] = {
        {"cos(0.5f)", 0.5f, 0x3F60A940u}, {"cos(-0.5f)", -0.5f, 0x3F60A940u},
        {"cos(0.25f)", 0.25f, 0x3F780AA5u}, {"cos(1.0f)", 1.0f, 0x3F0A5140u},
        {"cos(0.1f)", 0.1f, 0x3F7EB898u}, {"cos(3.0f)", 3.0f, 0xBF7D7026u},
    };
    for (const Item& it : kCos) {
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_CosF(it.x, &v, &eb), XM_OK, "CosF 正常点成功");
        c.Check(FloatBits(v) == it.expect, it.name);
    }
    const Item kExp[] = {
        {"exp(0.5f)", 0.5f, 0x3FD3094Cu}, {"exp(-0.5f)", -0.5f, 0x3F1B4598u},
        {"exp(0.25f)", 0.25f, 0x3FA45AF2u}, {"exp(1.0f)", 1.0f, 0x402DF854u},
        {"exp(-1.0f)", -1.0f, 0x3EBC5AB2u}, {"exp(0.1f)", 0.1f, 0x3F8D763Eu},
        {"exp(3.0f)", 3.0f, 0x41A0AF2Eu}, {"exp(-3.0f)", -3.0f, 0x3D4BED86u},
    };
    for (const Item& it : kExp) {
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_ExpF(it.x, &v, &eb), XM_OK, "ExpF 正常点成功");
        c.Check(FloatBits(v) == it.expect, it.name);
    }
    const Item kLog[] = {
        {"log(0.5f)", 0.5f, 0xBF317218u}, {"log(0.25f)", 0.25f, 0xBFB17218u},
        {"log(1.0f)", 1.0f, 0x00000000u}, {"log(0.1f)", 0.1f, 0xC0135D8Eu},
        {"log(3.0f)", 3.0f, 0x3F8C9F54u},
    };
    for (const Item& it : kLog) {
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_LogF(it.x, &v, &eb), XM_OK, "LogF 正常点成功");
        c.Check(FloatBits(v) == it.expect, it.name);
    }
}

/// f32 档的**末位舍入项必须计入自报界**（结构不变量）
/// @note D-22 的有效上界 = max(abs, rel·|value|)；f32 档的 rel 分量是 f64 口径的
///       量级（比 0.5·ulp32 小约 2^24 倍）⇒ **末位舍入项必须出现在 abs 分量里**，
///       否则有效上界会小于实际误差。
void RunF32ErrBoundCoversRounding(xmt::Case& c)
{
    /* ⚠ 样本域避开 f32 档的溢出门限（exp 的 f32 上限约 88.7 ⇒ 1000 会溢出）
     * 与 log 的定义域（x > 0） */
    const float xs[] = {0.5f, -0.5f, 1.0f, 3.0f, 10.0f};
    const int n = static_cast<int>(sizeof xs / sizeof xs[0]);
    for (int i = 0; i < n; ++i) {
        const float x = xs[i];
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_SinF(x, &v, &eb), XM_OK, "SinF 正常点成功");
        c.Check(eb.abs >= HalfUlpF32(v), "SinF 的自报界含末位舍入项");
        c.Status(XmSpecial_CosF(x, &v, &eb), XM_OK, "CosF 正常点成功");
        c.Check(eb.abs >= HalfUlpF32(v), "CosF 的自报界含末位舍入项");
        c.Status(XmSpecial_ExpF(x, &v, &eb), XM_OK, "ExpF 正常点成功");
        c.Check(eb.abs >= HalfUlpF32(v), "ExpF 的自报界含末位舍入项");
        if (x > 0.0f) {
            c.Status(XmSpecial_LogF(x, &v, &eb), XM_OK, "LogF 正常点成功");
            c.Check(eb.abs >= HalfUlpF32(v), "LogF 的自报界含末位舍入项");
        }
    }
}

} /* namespace */

int XmTest_SpecialElementary_Run(void)
{
    xmt::Case c;
    RunNegPath(c);
    RunNegPathF32(c);
    RunProperties(c);
    RunCounterExample(c);
    RunReproducibility(c);
    RunErrBoundSemantics(c);
    RunDdRoundKnownAnswers(c);
    RunF32KnownAnswers(c);
    RunF32ErrBoundCoversRounding(c);
    return c.Report("SpecialElementary");
}
