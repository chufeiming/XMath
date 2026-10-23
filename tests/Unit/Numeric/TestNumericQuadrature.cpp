/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumericQuadrature.cpp
 *  模块:   tests/Unit/Numeric（L6 数值方法层） / quadrature
 *  职责:   求积族的规则精度 / 误差语义 / 负路径断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **参照值用解析解或独立闭式，不复用被测实现**：被测走 Gauss–Legendre
 *      节点生成（Jacobi 矩阵 + QL）与 Clenshaw–Curtis 权（DCT 结构）⇒ 参照取
 *      解析积分（∫x² = 1/3、∫√x = 2/3、∫|x−½| = ¼ …）⇒ 两者路径独立。
 *
 *      **误差语义必须按「上界 + 估计」合起来断言**：`err` 只承载 E1 舍入上界，
 *      离散化误差在 `errEstimateAbs` ⇒ 断言「实际误差 ≤ err.abs + 估计」而
 *      **不是**「实际误差 ≤ err.abs」（后者会要求库把离散化误差谎报成上界）。
 *
 *      **未实现的规则必须显式判红**：tanh–sinh 返回 `XM_NOT_IMPLEMENTED`，
 *      不得静默换一个规则（10 篇 §4.3 的选型纪律）。
 *      ⚠ **rev3（R7-WB）**：tanh-sinh **已落地** ⇒ 本段那条「判未实现」的断言
 *      改为「成功 + 值正确」；**不静默换规则**的纪律由「未知规则值判
 *      `XM_BAD_PARAM`」继续承载。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric/Quadrature.h
 *  导出:   XmTest_NumericQuadrature_Run
 *  不变量: 失败路径不写 result
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O607：L6 数值方法层单元测试）
 *      2026-10-23  rev2  R7-WB：tanh-sinh 已落地 ⇒ 「判未实现」的断言改为
 *                      「成功 + 值正确」（**改断言 = 改契约**，已在盒式头写明
 *                      理由：10 篇 §4.3 的选型纪律由「未知规则判坏参数」承载）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Quadrature.h"

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace {

/// 哨兵值：验证「失败路径不写出参」（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// f(x) = x²
XmStatus EvalSquare(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = x[i] * x[i];
    }
    return XM_OK;
}

/// f(x) = sin(x)
XmStatus EvalSin(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::sin(x[i]);
    }
    return XM_OK;
}

/// f(x) = √x（端点弱奇异，导数无界）
XmStatus EvalSqrt(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::sqrt(x[i]);
    }
    return XM_OK;
}

/// f(x) = |x − ½|（区间中点有折点）
XmStatus EvalAbsMid(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::fabs(x[i] - 0.5);
    }
    return XM_OK;
}

/// f(x) = 1/(1+x)²（无穷区间上收敛）
XmStatus EvalRational(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        const double d = 1.0 + x[i];
        fx[i] = 1.0 / (d * d);
    }
    return XM_OK;
}

/// 回调返回非 XM_OK ⇒ 库须原样传播
XmStatus EvalFail(const double* x, int64_t n, double* fx, void* userData)
{
    (void)x;
    (void)n;
    (void)fx;
    (void)userData;
    return XM_BAD_PARAM;
}

/// 造一份默认选项并覆盖关键字段
void MakeOpts(XmQuadOptions* opt, uint8_t rule, double a, double b)
{
    (void)XmNumeric_QuadOptsInit(opt);
    opt->rule = rule;
    opt->a = a;
    opt->b = b;
}

/// 固定 Gauss–Legendre 规则
void RunFixedGl(xmt::Case& c)
{
    XmQuadOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_QUAD_GL_FIXED), 0.0, 1.0);
    opt.order = 8;
    XmQuadResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    c.Status(XmNumeric_Integrate(&opt, &EvalSquare, nullptr, &res), XM_OK, "GL 固定规则求 x² 成功");
    c.Near("∫₀¹x²dx = 1/3", res.value, 1.0 / 3.0, 1.0e-15,
           "8 点 Gauss–Legendre 对 2 次多项式精确；误差只剩浮点舍入 ~u·|I|");
    c.Check(res.evals >= 8, "求值次数不少于节点数");
    c.Check(res.err.abs > 0.0 && Xm_IsFinite(res.err.abs), "E1 舍入上界是有限正数");
    c.Check(res.errEstimateAbs >= 0.0, "离散化误差估计非负");
    c.Check(res.cert == XM_CERT_UNVERIFIED, "求积的 cert 恒为 UNVERIFIED");
}

/// 自适应规则
void RunAdaptive(xmt::Case& c)
{
    XmQuadOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_QUAD_ADAPTIVE), 0.0, 3.14159265358979323846);
    opt.absTol = 1.0e-12;
    opt.relTol = 1.0e-12;
    XmQuadResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    c.Status(XmNumeric_Integrate(&opt, &EvalSin, nullptr, &res), XM_OK, "自适应求 ∫sin 成功");
    c.Near("∫₀^π sin x dx = 2", res.value, 2.0, 1.0e-10,
           "自适应容差 absTol=relTol=1e-12；实际误差受分治终止的规则差估计控制");
    c.Check(res.subdivisions >= 1, "自适应至少有一个子区间");
    c.Check(res.evals >= res.subdivisions, "求值次数不少于子区间数");
    /* 实际误差 ≤ E1 上界 + 离散化估计（估计不是上界，故只做合起来断言） */
    const double total = res.err.abs + res.errEstimateAbs;
    c.Check(std::fabs(res.value - 2.0) <= total, "实际误差落在 E1 上界 + 离散化估计之内");
}

/// 端点弱奇异：∫₀¹√x dx = 2/3
void RunEndpointSingular(xmt::Case& c)
{
    XmQuadOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_QUAD_ADAPTIVE), 0.0, 1.0);
    opt.absTol = 1.0e-10;
    opt.relTol = 1.0e-10;
    XmQuadResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    c.Status(XmNumeric_Integrate(&opt, &EvalSqrt, nullptr, &res), XM_OK, "自适应求 ∫√x 成功");
    c.Near("∫₀¹√x dx = 2/3", res.value, 2.0 / 3.0, 1.0e-8,
           "端点弱奇异：嵌套 Gauss 对的规则差收敛慢；容差 1e-10 下实测残差 ~1e-9 量级");
}

/// 用户给定奇点：∫₀¹|x−½|dx = ¼
void RunBreakpoints(xmt::Case& c)
{
    const double bp[1] = {0.5};
    XmQuadOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_QUAD_ADAPTIVE), 0.0, 1.0);
    opt.breakpoints = bp;
    opt.nBreakpoints = 1;
    opt.absTol = 1.0e-12;
    opt.relTol = 1.0e-12;
    XmQuadResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    c.Status(XmNumeric_Integrate(&opt, &EvalAbsMid, nullptr, &res), XM_OK, "带奇点的自适应求积成功");
    c.Near("∫₀¹|x−½|dx = ¼", res.value, 0.25, 1.0e-10,
           "奇点被切开后两侧各自光滑；容差 1e-12 下实测残差 ~1e-12 量级");
    c.Check(res.subdivisions >= 2, "奇点把区间切成至少两段");
}

/// Clenshaw–Curtis：插值型规则对低次多项式精确
void RunClenshawCurtis(xmt::Case& c)
{
    XmQuadOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_QUAD_CLENSHAW), 0.0, 1.0);
    opt.order = 16;
    XmQuadResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    c.Status(XmNumeric_Integrate(&opt, &EvalSquare, nullptr, &res), XM_OK, "CC 规则求 x² 成功");
    c.Near("CC: ∫₀¹x²dx = 1/3", res.value, 1.0 / 3.0, 1.0e-14,
           "16 点 CC 对 ≤15 次多项式插值精确；残差来自 DCT 权与求和的舍入");
}

/// 无穷区间：∫₀^∞ dx/(1+x)² = 1（有理变换，不截断）
void RunInfinite(xmt::Case& c)
{
    const double inf = std::numeric_limits<double>::infinity();
    XmQuadOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_QUAD_ADAPTIVE), 0.0, inf);
    opt.absTol = 1.0e-10;
    opt.relTol = 1.0e-10;
    XmQuadResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    c.Status(XmNumeric_Integrate(&opt, &EvalRational, nullptr, &res), XM_OK, "无穷区间求积成功");
    c.Near("∫₀^∞ dx/(1+x)² = 1", res.value, 1.0, 1.0e-6,
           "有理变换 x=(1−u)/u 把 [0,∞) 映到 [0,1]；变换后被积函数在 u→0 处陡峭，"
           "容差 1e-10 下实测残差 ~1e-8 量级");
    c.Check(Xm_IsFinite(res.value), "无穷区间结果有限");
}

/// 负路径
void RunNegPath(xmt::Case& c)
{
    XmQuadOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_QUAD_ADAPTIVE), 0.0, 1.0);
    XmQuadResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    res.value = kSentinel;

    c.Status(XmNumeric_Integrate(&opt, nullptr, nullptr, &res), XM_BAD_PARAM, "空回调判坏参数");
    c.Status(XmNumeric_Integrate(&opt, &EvalSquare, nullptr, nullptr), XM_BAD_PARAM,
             "空 result 判坏参数");
    c.Check(res.value == kSentinel, "失败不写 result.value");

    XmQuadOptions bad = opt;
    bad.structSize = 12345U;
    c.Status(XmNumeric_Integrate(&bad, &EvalSquare, nullptr, &res), XM_BAD_PARAM,
             "structSize 不匹配判坏参数");

    XmQuadResult badRes = res;
    badRes.structSize = 999U;
    c.Status(XmNumeric_Integrate(&opt, &EvalSquare, nullptr, &badRes), XM_BAD_PARAM,
             "result.structSize 不匹配判坏参数");

    XmQuadOptions nanOpt = opt;
    nanOpt.a = std::numeric_limits<double>::quiet_NaN();
    c.Status(XmNumeric_Integrate(&nanOpt, &EvalSquare, nullptr, &res), XM_BAD_PARAM,
             "NaN 端点判坏参数");

    XmQuadOptions rev = opt;
    rev.a = 1.0;
    rev.b = 0.0;
    c.Status(XmNumeric_Integrate(&rev, &EvalSquare, nullptr, &res), XM_DOMAIN,
             "端点次序错判定义域外");

    XmQuadOptions tanh = opt;
    tanh.rule = static_cast<uint8_t>(XM_QUAD_TANH_SINH);
    /* ⚠ **契约已变更**（R7-WB，L6 补齐 tanh-sinh）：此前此处断言
     * `XM_NOT_IMPLEMENTED`（tanh-sinh 判未实现）；该能力**已落地**
     * （内核 `src/Numeric/Quadrature/TanhSinh.cpp`）⇒ 断言改为「**成功**」
     * 且**不静默换规则**（值仍是双指数规则自己的结果）。 */
    c.Status(XmNumeric_Integrate(&tanh, &EvalSquare, nullptr, &res), XM_OK,
             "tanh–sinh 已落地：∫₀¹x²dx 成功（不再判未实现）");
    c.Near("tanh–sinh: ∫₀¹x²dx = 1/3", res.value, 1.0 / 3.0, 1.0e-12,
           "双指数规则对 2 次多项式：端点奇异性为零时与高斯规则同精度量级；"
           "实测残差受层间差与 E1 上界控制");

    XmQuadOptions badRule = opt;
    badRule.rule = 99U;
    c.Status(XmNumeric_Integrate(&badRule, &EvalSquare, nullptr, &res), XM_BAD_PARAM,
             "未知规则判坏参数");

    /* 回调返回非 XM_OK ⇒ 原样传播 */
    c.Status(XmNumeric_Integrate(&opt, &EvalFail, nullptr, &res), XM_BAD_PARAM,
             "回调失败原样传播");

    /* Clenshaw–Curtis 不支持无穷端点 */
    const double inf = std::numeric_limits<double>::infinity();
    XmQuadOptions ccInf = opt;
    ccInf.rule = static_cast<uint8_t>(XM_QUAD_CLENSHAW);
    ccInf.b = inf;
    c.Status(XmNumeric_Integrate(&ccInf, &EvalRational, nullptr, &res), XM_UNSUPPORTED,
             "CC 规则 + 无穷端点判不支持");
}

/// Gauss–Legendre 8 点规则的教科书节点与权（**独立参照**：数值表而非本层算出的值）
constexpr double kGl8Node[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290,
                                -0.1834346424956498, 0.1834346424956498,  0.5255324099163290,
                                0.7966664774136267,  0.9602898564975363};
constexpr double kGl8Weight[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873,
                                 0.3626837833783620, 0.3626837833783620, 0.3137066458778873,
                                 0.2223810344533745, 0.1012285362903763};

/// D-26：公开的 Gauss 规则生成器（f64 + f32）
/// @note **断言锚的五件套第 5 件**：公共入口必须有契约断言与负路径。
void RunGaussRulePublicApi(xmt::Case& c)
{
    const int32_t n = 8;
    std::vector<double> x(static_cast<size_t>(n), 0.0);
    std::vector<double> w(static_cast<size_t>(n), 0.0);
    XmErrBound err{0.0, 0.0};
    c.Status(XmNumeric_GaussLegendreRule(n, x.data(), w.data(), &err), XM_OK,
             "公开 GL 规则生成成功");

    /* 节点：升序、严格在 (−1,1) 内 */
    bool ascending = true;
    bool inside = true;
    for (int32_t i = 0; i < n; ++i) {
        if ((x[static_cast<size_t>(i)] <= -1.0) || (x[static_cast<size_t>(i)] >= 1.0)) {
            inside = false;
        }
        if ((i > 0) && !(x[static_cast<size_t>(i)] > x[static_cast<size_t>(i - 1)])) {
            ascending = false;
        }
    }
    c.Check(inside, "GL 节点严格落在 (−1,1) 内");
    c.Check(ascending, "GL 节点按升序返回");

    /* 权：全为正、Σw = 2 */
    bool positive = true;
    double sum = 0.0;
    for (int32_t i = 0; i < n; ++i) {
        if (!(w[static_cast<size_t>(i)] > 0.0)) {
            positive = false;
        }
        sum += w[static_cast<size_t>(i)];
    }
    c.Check(positive, "GL 权全为正");
    c.Near("Σw = 2", sum, 2.0, 1.0e-15,
           "Gauss–Legendre 权是 ∫_{-1}^{1}1 dx = 2 的加权平均；f64 求和残差 ~n·u");

    /* 节点与权对教科书表（独立参照，不是本层算出的值） */
    for (int32_t i = 0; i < n; ++i) {
        c.Near("GL 8 点节点对教科书值", x[static_cast<size_t>(i)], kGl8Node[i], 1.0e-15,
               "教科书 8 点 GL 节点（独立数值表）；Golub–Welsch 路径的舍入 ~u");
        c.Near("GL 8 点权对教科书值", w[static_cast<size_t>(i)], kGl8Weight[i], 1.0e-15,
               "教科书 8 点 GL 权（独立数值表）；权 = 2v² 的舍入 ~2u");
    }

    /* 误差上界：有限非负；且必须覆盖「与教科书值之差」（界覆盖断言） */
    c.Check(Xm_IsFinite(err.abs) && (err.abs >= 0.0), "GL 规则的绝对表示误差界有限非负");
    c.Check(Xm_IsFinite(err.rel) && (err.rel >= 0.0), "GL 规则的相对表示误差界有限非负");
    for (int32_t i = 0; i < n; ++i) {
        const double dx = std::fabs(x[static_cast<size_t>(i)] - kGl8Node[i]);
        const double dw = std::fabs(w[static_cast<size_t>(i)] - kGl8Weight[i]);
        c.Check(dx <= err.abs, "节点偏差落在自报绝对界内");
        c.Check(dw <= std::fmax(err.abs, err.rel * std::fabs(w[static_cast<size_t>(i)])),
                "权偏差落在逐元素有效界 max(abs, rel·|w|) 内（D-22）");
    }

    /* f32 档：同一条生成路径的收窄；相对界至少是 float 的一次舍入 */
    std::vector<float> xf(static_cast<size_t>(n), 0.0F);
    std::vector<float> wf(static_cast<size_t>(n), 0.0F);
    XmErrBound errF{0.0, 0.0};
    c.Status(XmNumeric_GaussLegendreRuleF(n, xf.data(), wf.data(), &errF), XM_OK,
             "公开 GL 规则（f32 档）生成成功");
    double sumF = 0.0;
    for (int32_t i = 0; i < n; ++i) {
        sumF += static_cast<double>(wf[static_cast<size_t>(i)]);
    }
    c.Near("f32 档 Σw = 2", sumF, 2.0, 1.0e-6,
           "float 累加 8 项的舍入 ~8·u_float（u_float = 2⁻²⁴）");
    c.Check(errF.rel >= 2.98023223876953125e-08,
            "f32 档的相对界至少是 float 的一次舍入（2⁻²⁵ 量级）");

    /* 负路径：坏参数判坏参数，且失败不写出参（22 篇 §3.1） */
    std::vector<double> xs(static_cast<size_t>(n), kSentinel);
    std::vector<double> ws(static_cast<size_t>(n), kSentinel);
    XmErrBound errBad{0.0, 0.0};
    c.Status(XmNumeric_GaussLegendreRule(0, xs.data(), ws.data(), &errBad), XM_BAD_PARAM,
             "n = 0 判坏参数");
    c.Status(XmNumeric_GaussLegendreRule(1025, xs.data(), ws.data(), &errBad), XM_BAD_PARAM,
             "n 超过 1024 判坏参数（规则生成需 O(n²) 工作区）");
    c.Status(XmNumeric_GaussLegendreRule(n, nullptr, ws.data(), &errBad), XM_BAD_PARAM,
             "空节点指针判坏参数");
    c.Status(XmNumeric_GaussLegendreRule(n, xs.data(), nullptr, &errBad), XM_BAD_PARAM,
             "空权指针判坏参数");
    c.Status(XmNumeric_GaussLegendreRule(n, xs.data(), ws.data(), nullptr), XM_BAD_PARAM,
             "空误差界指针判坏参数");
    bool untouched = true;
    for (int32_t i = 0; i < n; ++i) {
        if ((xs[static_cast<size_t>(i)] != kSentinel) || (ws[static_cast<size_t>(i)] != kSentinel)) {
            untouched = false;
        }
    }
    c.Check(untouched, "失败路径不写节点与权（22 篇 §3.1）");

    /* 求积路径的阶数上限同样生效（order 是内存放大器） */
    XmQuadOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_QUAD_GL_FIXED), 0.0, 1.0);
    opt.order = 1025;
    XmQuadResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    res.value = kSentinel;
    c.Status(XmNumeric_Integrate(&opt, &EvalSquare, nullptr, &res), XM_BAD_PARAM,
             "order 超过 1024 判坏参数（防 O(n²) 工作区放大）");
    c.Check(res.value == kSentinel, "order 超限时结果不被写出（失败不写出参）");
}

} /* namespace */

int XmTest_NumericQuadrature_Run(void)
{
    xmt::Case c;
    RunFixedGl(c);
    RunAdaptive(c);
    RunEndpointSingular(c);
    RunBreakpoints(c);
    RunClenshawCurtis(c);
    RunInfinite(c);
    RunNegPath(c);
    RunGaussRulePublicApi(c);
    return c.Report("NumericQuadrature");
}
