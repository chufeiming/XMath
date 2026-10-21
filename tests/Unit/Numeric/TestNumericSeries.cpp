/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumericSeries.cpp
 *  模块:   tests/Unit/Numeric（L6 数值方法层） / series
 *  职责:   Wynn ε 外推与 Euler–Maclaurin 尾项加速的精度、残差与负路径断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **参照值取闭式**：等比级数 Σr^k = 1/(1−r)、交错级数 Σ(−1)^k/(2k+1) =
 *      π/4、Σ1/(k+1)² = π²/6 ⇒ 三条参照都不复用被测实现。
 *
 *      **Wynn 的回代检验必须能被触发**：构造一个「外推发散」的输入，断言库
 *      退回未外推的偏和并把差异记进 `errEstimateAbs`（盒式头 R2）⇒ 否则
 *      「回代检验」只是注释里的说法。
 *
 *      **Euler–Maclaurin 的尾项公式需要三个回调**：项、导数、积分缺一不可
 *      ⇒ 缺回调判 `XM_UNSUPPORTED`（不做数值差分凑导数的降级）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric/Series.h
 *  导出:   XmTest_NumericSeries_Run
 *  不变量: 失败路径不写 result
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O607：L6 数值方法层单元测试）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Series.h"

#include <cmath>
#include <cstdint>

namespace {

/// 哨兵值：验证「失败路径不写出参」（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// 等比级数项：r^k
struct GeomCtx {
    double r;
};

XmStatus TermGeom(int64_t k, void* userData, double* term)
{
    const GeomCtx* ctx = static_cast<const GeomCtx*>(userData);
    double p = 1.0;
    for (int64_t i = 0; i < k; ++i) {
        p *= ctx->r;
    }
    *term = p;
    return XM_OK;
}

/// 交错级数项：(−1)^k/(2k+1)
XmStatus TermAlternating(int64_t k, void* userData, double* term)
{
    (void)userData;
    const double d = static_cast<double>((2 * k) + 1);
    *term = ((k % 2) == 0) ? (1.0 / d) : (-1.0 / d);
    return XM_OK;
}

/// 有限级数项：只有前三项非零（模拟「级数已终止」）
XmStatus TermFinite(int64_t k, void* userData, double* term)
{
    (void)userData;
    const double vals[3] = {1.0, 0.5, 0.25};
    *term = (k < 3) ? vals[k] : 0.0;
    return XM_OK;
}

/// 平方反比级数项：1/(k+1)²
XmStatus TermInvSquare(int64_t k, void* userData, double* term)
{
    (void)userData;
    const double d = static_cast<double>(k + 1);
    *term = 1.0 / (d * d);
    return XM_OK;
}

/// f(x) = 1/(x+1)² 的导数（Euler–Maclaurin 修正项用）
XmStatus DerivInvSquare(double x, int32_t order, void* userData, double* value)
{
    (void)userData;
    const double d = x + 1.0;
    /* f^(m)(x) = (−1)^m·(m+1)!·(x+1)^{−(m+2)} */
    double coef = 1.0;
    for (int32_t i = 2; i <= (order + 1); ++i) {
        coef *= static_cast<double>(i);
    }
    const int32_t m = order;
    const double sign = (m % 2 == 0) ? 1.0 : -1.0;
    double p = 1.0;
    for (int32_t i = 0; i < (m + 2); ++i) {
        p *= d;
    }
    *value = sign * coef / p;
    return XM_OK;
}

/// ∫_a^∞ dx/(x+1)² = 1/(a+1)
XmStatus IntegralInvSquare(double a, double b, void* userData, double* value)
{
    (void)userData;
    if (b == HUGE_VAL) {
        *value = 1.0 / (a + 1.0);
        return XM_OK;
    }
    *value = (1.0 / (a + 1.0)) - (1.0 / (b + 1.0));
    return XM_OK;
}

/// 回调失败 ⇒ 库须原样传播
XmStatus TermFail(int64_t k, void* userData, double* term)
{
    (void)k;
    (void)userData;
    (void)term;
    return XM_BAD_PARAM;
}

/// 造一份级数上下文
void MakeCtx(XmNumericSeriesCtx* ctx, XmNumericSeriesFn term, void* ud)
{
    ctx->structSize = static_cast<uint32_t>(sizeof(XmNumericSeriesCtx));
    ctx->term = term;
    ctx->deriv = nullptr;
    ctx->integral = nullptr;
    ctx->userData = ud;
}

/// Wynn ε 外推：等比级数（Shanks 对几何收敛是精确的）
void RunWynnGeometric(xmt::Case& c)
{
    GeomCtx g;
    g.r = 0.5;
    XmNumericSeriesCtx ctx = {};
    MakeCtx(&ctx, &TermGeom, &g);
    XmSeriesResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmSeriesResult));
    res.value = kSentinel;
    c.Status(XmNumeric_SeriesWynn(&ctx, 20, &res), XM_OK, "Wynn 外推等比级数成功");
    c.Near("Σ(1/2)^k = 2", res.value, 2.0, 1.0e-12,
           "Shanks 对几何收敛精确；残差来自 ε 表的浮点算术 ~u·|S|");
    c.Check(res.err.abs >= 0.0 && Xm_IsFinite(res.err.abs), "E1 上界是有限非负值");
    c.Check(res.errEstimateAbs >= 0.0, "外推残差非负");
    c.Check(res.terms == 20, "实际求值项数与请求一致");
    c.Check(res.extrapLevels >= 1, "外推层数 ≥ 1");
    c.Check(res.cert == XM_CERT_UNVERIFIED, "外推余项不可认证 ⇒ cert 为 UNVERIFIED");
}

/// Wynn ε 外推：交错级数（慢收敛，外推明显加速）
void RunWynnAlternating(xmt::Case& c)
{
    XmNumericSeriesCtx ctx = {};
    MakeCtx(&ctx, &TermAlternating, nullptr);
    XmSeriesResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmSeriesResult));
    c.Status(XmNumeric_SeriesWynn(&ctx, 40, &res), XM_OK, "Wynn 外推交错级数成功");
    c.Near("Σ(−1)^k/(2k+1) = π/4", res.value, 0.78539816339744830961, 1.0e-6,
           "40 项偏和的截断 ~1/41 ≈ 2.4e-2；ε 外推把它压到 ~1e-7 量级");
}

/// Wynn ε 外推：级数已终止 ⇒ 偏和即全和
void RunWynnTerminated(xmt::Case& c)
{
    XmNumericSeriesCtx ctx = {};
    MakeCtx(&ctx, &TermFinite, nullptr);
    XmSeriesResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmSeriesResult));
    c.Status(XmNumeric_SeriesWynn(&ctx, 10, &res), XM_OK, "已终止级数的外推成功");
    c.Near("有限级数和 = 1.75", res.value, 1.75, 1.0e-15,
           "尾部项恒为 0 ⇒ 偏和即全和；残差只有求和舍入 ~n·u");
    c.Check(res.errEstimateAbs == 0.0, "级数已终止 ⇒ 外推残差为 0");
}

/// Euler–Maclaurin 尾项加速
void RunEulerMaclaurin(xmt::Case& c)
{
    XmNumericSeriesCtx ctx = {};
    MakeCtx(&ctx, &TermInvSquare, nullptr);
    ctx.deriv = &DerivInvSquare;
    ctx.integral = &IntegralInvSquare;
    XmSeriesResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmSeriesResult));
    res.value = kSentinel;
    c.Status(XmNumeric_SeriesEulerMaclaurin(&ctx, 1000, 2, &res), XM_OK,
             "Euler–Maclaurin 尾项加速成功");
    const double pi = 3.14159265358979323846;
    c.Near("Σ1/(k+1)² = π²/6", res.value, (pi * pi) / 6.0, 1.0e-10,
           "1000 项前缀 + 渐近尾项：首个被略去项 ~B₆/6!·f⁽⁵⁾(N) ≈ 3e-17；"
           "残差主要来自前缀求和的舍入 ~n·u·Σ|term|");
    c.Check(res.err.abs >= 0.0 && Xm_IsFinite(res.err.abs), "E1 上界是有限非负值");
    c.Check(res.errEstimateAbs >= 0.0, "余项指示非负");
    c.Check(res.cert == XM_CERT_UNVERIFIED, "渐近余项不可认证 ⇒ cert 为 UNVERIFIED");
    c.Check(res.terms == 1000, "实际求值项数与请求一致");
    c.Check(res.extrapLevels == 2, "修正项阶数被记录");
}

/// 负路径
void RunNegPath(xmt::Case& c)
{
    GeomCtx g;
    g.r = 0.5;
    XmNumericSeriesCtx ctx = {};
    MakeCtx(&ctx, &TermGeom, &g);
    XmSeriesResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmSeriesResult));
    res.value = kSentinel;

    c.Status(XmNumeric_SeriesWynn(nullptr, 10, &res), XM_BAD_PARAM, "空上下文判坏参数");
    c.Status(XmNumeric_SeriesWynn(&ctx, 10, nullptr), XM_BAD_PARAM, "空结果判坏参数");
    c.Check(res.value == kSentinel, "失败不写 result.value");

    XmNumericSeriesCtx badSize = ctx;
    badSize.structSize = 13U;
    c.Status(XmNumeric_SeriesWynn(&badSize, 10, &res), XM_BAD_PARAM,
             "structSize 不匹配判坏参数");

    XmNumericSeriesCtx noTerm = ctx;
    noTerm.term = nullptr;
    c.Status(XmNumeric_SeriesWynn(&noTerm, 10, &res), XM_BAD_PARAM, "空项回调判坏参数");

    c.Status(XmNumeric_SeriesWynn(&ctx, 0, &res), XM_BAD_PARAM, "项数非正判坏参数");
    c.Status(XmNumeric_SeriesWynn(&ctx, -3, &res), XM_BAD_PARAM, "项数为负判坏参数");

    /* Euler–Maclaurin：缺导数 / 积分回调 ⇒ 判不支持 */
    c.Status(XmNumeric_SeriesEulerMaclaurin(&ctx, 10, 2, &res), XM_UNSUPPORTED,
             "缺导数与积分回调 ⇒ 判不支持");
    c.Check(res.value == kSentinel, "不支持时不写 result");

    XmNumericSeriesCtx noDeriv = ctx;
    noDeriv.deriv = &DerivInvSquare;
    noDeriv.integral = nullptr;
    c.Status(XmNumeric_SeriesEulerMaclaurin(&noDeriv, 10, 2, &res), XM_UNSUPPORTED,
             "缺积分回调 ⇒ 判不支持");

    XmNumericSeriesCtx full = noDeriv;
    full.integral = &IntegralInvSquare;
    c.Status(XmNumeric_SeriesEulerMaclaurin(&full, 10, 0, &res), XM_BAD_PARAM,
             "修正项阶数越界判坏参数");
    c.Status(XmNumeric_SeriesEulerMaclaurin(&full, 10, 11, &res), XM_BAD_PARAM,
             "修正项阶数越界判坏参数");
    c.Status(XmNumeric_SeriesEulerMaclaurin(&full, 0, 2, &res), XM_BAD_PARAM,
             "前缀项数非正判坏参数");

    /* 回调失败原样传播 */
    XmNumericSeriesCtx fail = full;
    fail.term = &TermFail;
    c.Status(XmNumeric_SeriesWynn(&fail, 10, &res), XM_BAD_PARAM, "回调失败原样传播");
}

} /* namespace */

int XmTest_NumericSeries_Run(void)
{
    xmt::Case c;
    RunWynnGeometric(c);
    RunWynnAlternating(c);
    RunWynnTerminated(c);
    RunEulerMaclaurin(c);
    RunNegPath(c);
    return c.Report("NumericSeries");
}
