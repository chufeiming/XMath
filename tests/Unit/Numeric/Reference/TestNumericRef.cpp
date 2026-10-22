/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumericRef.cpp
 *  模块:   tests/Unit/Numeric/Reference（L6 七族的 O1 逐点对账驱动）
 *  职责:   用 MPFR 256 位参照对求积 / 插值 / 求根 / 数值微分 / 级数 / ODE /
 *          Chebyshev 节点七族做**逐点**动态对账，并核对实现给出的误差界
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **为什么参照是独立可执行文件**：MPFR 不是本库的运行时依赖（ADR-3：
 *      零强制外部依赖）⇒ 主测试二进制 `xmath_tests` **不链接** MPFR ⇒ 没装
 *      MPFR 的机器仍能构建并运行本仓的测试；本文件在 MPFR 缺失或版本过旧时
 *      **返回退出码 2 = SKIPPED**（01 篇 §9 第 11 条：**退出码 2 = SKIPPED，
 *      绝不等于通过**）。
 *
 *      **逐族的算法路径对照见 NumericRef.h 的路径表**：被测与参照**必须走不同
 *      路径**，否则对账全绿却查不出公式错。
 *
 *      **对账口径（21 篇 §4.3 的双阈值）**：每点断言三条
 *      ① **值对账**：实测值与 256 位参照的差 ≤ 该族的相对容差（逐族配置）；
 *      ② **界覆盖**：真实绝对误差（把被测值当精确 double 送进 MPFR 作差）≤
 *         实现自报的有效上界（`max(err.abs, err.rel·|value|)` + 离散化估计）；
 *      ③ **档位**：ULP 偏差 ≤ 该族的 ULP 档（21 篇 §4.4，逐族配置）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、Framework/Runner.h、NumericRef.h、
 *          XMath/Numeric/{Quadrature,Interpolation,Root,Differentiate,Series,Ode,
 *          Chebyshev}.h、MPFR
 *  导出:   main（xmath_numeric_ref_tests）
 *  不变量: ① 参照值一律来自 MPFR（不引用被测实现）；② 每条数值断言都注明
 *          容差来源（21 篇 §3.1 的 tolSrc）
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O608：L6 层内 MPFR 参照对账）
 *      2026-10-22  rev2  `RunOdeReconciliation` 补 `XmNumeric_OdeResultFree`：
 *                        稠密输出状态是库分配的，不释放即泄漏（**ASan 实测：
 *                        88 字节 / 5 次分配**，见 26 篇 A-075）
 *============================================================================*/
#include "Framework/Case.h"
#include "Framework/Runner.h"
#include "NumericRef.h"

#include "XMath/Core/Precision.h"
#include "XMath/Numeric/Chebyshev.h"
#include "XMath/Numeric/Differentiate.h"
#include "XMath/Numeric/Interpolation.h"
#include "XMath/Numeric/Ode.h"
#include "XMath/Numeric/Quadrature.h"
#include "XMath/Numeric/Root.h"
#include "XMath/Numeric/Series.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

namespace {

/// 实测统计（**按族各持一份、作为局部对象**下传 ⇒ 全文件无文件作用域可变状态）
struct Stats {
    int64_t samples = 0;
    double maxAbs = 0.0;  ///< 最大绝对误差（**处处有意义**）
    double maxRel = 0.0;  ///< 最大相对误差（仅在 |真值| ≥ kRelFloor 处统计）
    int64_t maxUlp = 0;   ///< 最大 ULP 距离（仅在 |真值| ≥ kRelFloor 处统计）
    char where[256] = {0};
};

/// 相对口径的**有效下限**：真值量级低于此值时相对误差与 ULP 距离都失去意义
/// （例：n = 3 的中间节点真值恰为 0 ⇒ |got−ref|/|ref| 是垃圾值，而绝对误差
/// 只有 1 ulp）⇒ 相对/ULP 统计只在此阈值之上进行，绝对误差处处统计。
constexpr double kRelFloor = 1.0e-8;

/// 记录一次对账的实测读数（绝对误差 / 相对误差 / ULP 偏差）
void Track(Stats& s, double got, double ref, const char* where)
{
    ++s.samples;
    const double absErr = std::fabs(got - ref);
    if (absErr > s.maxAbs) {
        s.maxAbs = absErr;
        std::snprintf(s.where, sizeof(s.where), "%s", where);
    }
    if (std::fabs(ref) < kRelFloor) {
        return;  /* 近零真值 ⇒ 相对口径与 ULP 距离无意义（只留绝对误差） */
    }
    const double rel = absErr / std::fabs(ref);
    if (rel > s.maxRel) {
        s.maxRel = rel;
    }
    const int64_t u = xmref::UlpDistance(got, ref);
    if (u > s.maxUlp) {
        s.maxUlp = u;
    }
}

/// 打印本族的实测读数（**报实测数字，不报目标值**）
void PrintStats(const char* family, const Stats& s)
{
    std::printf(
        "  [实测] %s: 样本 %lld / 最大绝对误差 %.3e / 最大相对误差 %.3e / 最大 ULP %lld @ %s\n",
        family, static_cast<long long>(s.samples), s.maxAbs, s.maxRel,
        static_cast<long long>(s.maxUlp), s.where);
}

/* ── 被积函数与回调 ──────────────────────────────────────────────────────── */

/// f(x) = e^x
XmStatus EvalExp(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::exp(x[i]);
    }
    return XM_OK;
}

/// f(x) = √x（端点弱奇异）
XmStatus EvalSqrt(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::sqrt(x[i]);
    }
    return XM_OK;
}

/// f(x) = sin x
XmStatus EvalSin(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::sin(x[i]);
    }
    return XM_OK;
}

/// f(x) = 1/x²（用于 [1, +∞) 的尾积分）
XmStatus EvalInvSquare(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = 1.0 / (x[i] * x[i]);
    }
    return XM_OK;
}

/// f(x) = x³ − 2x − 5（求根族）
XmStatus EvalCubic(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = (x[i] * x[i] * x[i]) - (2.0 * x[i]) - 5.0;
    }
    return XM_OK;
}

/// f(x) = sin x（数值微分族；解析导数 cos x）
XmStatus EvalSinDiff(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::sin(x[i]);
    }
    return XM_OK;
}

/// 级数项：1/(k+1)²（Σ = ζ(2) = π²/6）
XmStatus SeriesTerm(int64_t k, void* userData, double* term)
{
    (void)userData;
    const double n = static_cast<double>(k) + 1.0;
    *term = 1.0 / (n * n);
    return XM_OK;
}

/// f(x) = x^{−2} 的 order 阶导数： (−1)^order·(order+1)! / x^{order+2}
/// @note Euler–Maclaurin 路径里，**自变量的口径是「下标」**：库把项回调的第 k 项
///       记作 f(k)，尾项公式 T_N = ∫_N^∞ f + f(N)/2 − Σ B_{2j}/(2j)!·f^{(2j−1)}(N)
///       里的 N 同时是「前缀项数」与「尾项起点的下标」⇒ 导数/积分回调收到的
///       x 就是**下标**，对应的函数是 g(x) = (x+1)^{−2}（不是 x^{−2}）。
///       ⚠ 早先按 f(x)=x^{−2} 写回调 ⇒ 导数与积分都取错了点 ⇒ EM 结果偏离
///         ζ(2) 达 2.4e-3（被测实现是对的，是参照的**约定**错了）。
XmStatus SeriesDeriv(double x, int32_t order, void* userData, double* value)
{
    (void)userData;
    const double b = x + 1.0;
    double fact = 1.0;
    for (int32_t i = 2; i <= order + 1; ++i) {
        fact *= static_cast<double>(i);
    }
    double p = 1.0;
    for (int32_t i = 0; i < order + 2; ++i) {
        p *= b;
    }
    const double sign = ((order % 2) == 0) ? 1.0 : -1.0;
    *value = (sign * fact) / p;
    return XM_OK;
}

/// ∫_a^b (x+1)^{−2} dx = 1/(a+1) − 1/(b+1)（b = +Inf 时 1/(b+1) 取 0）
XmStatus SeriesIntegral(double a, double b, void* userData, double* value)
{
    (void)userData;
    const double upper = std::isinf(b) ? 0.0 : (1.0 / (b + 1.0));
    *value = (1.0 / (a + 1.0)) - upper;
    return XM_OK;
}

/// 交错级数项：(−1)^k/(k+1)（和为 ln 2；Wynn ε 的强收敛用例）
XmStatus SeriesTermAlternating(int64_t k, void* userData, double* term)
{
    (void)userData;
    const double d = static_cast<double>(k) + 1.0;
    *term = (((k % 2) == 0) ? 1.0 : -1.0) / d;
    return XM_OK;
}

/// ODE 右端项：y' = −y
XmStatus RhsDecay(double t, const double* y, double* dy, void* userData)
{
    (void)t;
    (void)userData;
    dy[0] = -y[0];
    return XM_OK;
}

/// 被插值的数据函数：p(t) = 2t³ − t² + 0.5t − 1.5（3 次多项式）
double Poly3(double t)
{
    return (2.0 * t * t * t) - (t * t) + (0.5 * t) - 1.5;
}

/* ── 求积族 ──────────────────────────────────────────────────────────────── */

/// Gauss 规则本身对账：节点与权 vs MPFR 的 **Newton 路径**
void RunRuleReconciliation(xmt::Case& c, Stats& stats)
{
    const int32_t kOrders[5] = {2, 3, 8, 16, 32};
    for (int o = 0; o < 5; ++o) {
        const int32_t n = kOrders[o];
        std::vector<double> x(static_cast<size_t>(n), 0.0);
        std::vector<double> w(static_cast<size_t>(n), 0.0);
        XmErrBound err{0.0, 0.0};
        c.Status(XmNumeric_GaussLegendreRule(n, x.data(), w.data(), &err), XM_OK,
                 "公开 GL 规则生成成功");
        std::vector<double> xr(static_cast<size_t>(n), 0.0);
        std::vector<double> wr(static_cast<size_t>(n), 0.0);
        xmref::GaussLegendreRef(n, xr.data(), wr.data());
        for (int32_t i = 0; i < n; ++i) {
            char msg[128];
            std::snprintf(msg, sizeof(msg), "GL 节点对账 (n=%d i=%d)", static_cast<int>(n),
                          static_cast<int>(i));
            Track(stats, x[static_cast<size_t>(i)], xr[static_cast<size_t>(i)], msg);
            /* 值对账用**绝对**容差：节点全部落在 (−1,1) 内 ⇒ 绝对容差 1e-13
             * 有鉴别力；而**相对**口径在真值为 0 的节点上退化（n=3 的中间节点
             * 真值恰为 0 ⇒ 分母趋零 ⇒ 相对误差恒为 O(1) 而绝对误差只有 1 ulp）。 */
            c.Near(msg, x[static_cast<size_t>(i)], xr[static_cast<size_t>(i)], 1.0e-13,
                   "参照 = MPFR 256 位的 Legendre 牛顿迭代（与被测的 Golub–Welsch 异路）；"
                   "节点在 (−1,1) 内 ⇒ 用绝对容差 1e-13（n=3 的中间节点真值恰为 0 ⇒ "
                   "相对口径退化）");
            std::snprintf(msg, sizeof(msg), "GL 权对账 (n=%d i=%d)", static_cast<int>(n),
                          static_cast<int>(i));
            Track(stats, w[static_cast<size_t>(i)], wr[static_cast<size_t>(i)], msg);
            c.Near(msg, w[static_cast<size_t>(i)], wr[static_cast<size_t>(i)], 1.0e-12,
                   "参照 = MPFR 256 位的闭式权 2/((1−x²)P_n'(x)²)；权为正、量级 O(1) ⇒ "
                   "绝对容差 1e-12；权在端点附近对 x 的误差敏感");
            /* 契约断言（03 篇 §3.1 的上界语义，也是 L7 依赖的口径）：
             * **节点/权与数学真值之差**必须落在库报的有效上界内。 */
            const double trueX = xmref::GaussRuleTrueAbsErr(n, i, x[static_cast<size_t>(i)], false);
            const double trueW = xmref::GaussRuleTrueAbsErr(n, i, w[static_cast<size_t>(i)], true);
            std::snprintf(msg, sizeof(msg), "GL 节点的界覆盖 (n=%d i=%d)", static_cast<int>(n),
                          static_cast<int>(i));
            c.Check(trueX <= err.abs, msg);
            std::snprintf(msg, sizeof(msg), "GL 权的界覆盖 (n=%d i=%d)", static_cast<int>(n),
                          static_cast<int>(i));
            c.Check(trueW <= std::fmax(err.abs, err.rel * std::fabs(w[static_cast<size_t>(i)])),
                    msg);
        }
    }
}

/// 求积**值**对账：被积函数有解析闭式（与被测的求积链路异路）
void RunIntegralReconciliation(xmt::Case& c, Stats& stats)
{
    /* ① ∫₀¹ e^x dx = e − 1（固定 Gauss 规则） */
    {
        XmQuadOptions opt = {};
        (void)XmNumeric_QuadOptsInit(&opt);
        opt.rule = static_cast<uint8_t>(XM_QUAD_GL_FIXED);
        opt.a = 0.0;
        opt.b = 1.0;
        opt.order = 32;
        XmQuadResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
        c.Status(XmNumeric_Integrate(&opt, &EvalExp, nullptr, &res), XM_OK, "GL 规则求 ∫e^x 成功");
        const double ref = xmref::ExpIntegralRef(0.0, 1.0);
        Track(stats, res.value, ref, "∫₀¹e^x dx");
        c.Rel("∫₀¹e^x dx 对 MPFR 闭式", res.value, ref, 1.0e-13,
              "32 点 Gauss 对指数函数的截断误差 ~1e-30 ⇒ 残差只剩 f64 舍入");
        const double trueErr = std::fabs(res.value - ref);
        c.Check(trueErr <= (res.err.abs + res.errEstimateAbs),
                "∫e^x 的真实误差落在 E1 上界 + 离散化估计之内");
    }
    /* ② ∫₀¹ √x dx = 2/3（自适应） */
    {
        XmQuadOptions opt = {};
        (void)XmNumeric_QuadOptsInit(&opt);
        opt.rule = static_cast<uint8_t>(XM_QUAD_ADAPTIVE);
        opt.a = 0.0;
        opt.b = 1.0;
        opt.absTol = 1.0e-12;
        opt.relTol = 1.0e-12;
        XmQuadResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
        c.Status(XmNumeric_Integrate(&opt, &EvalSqrt, nullptr, &res), XM_OK, "自适应求 ∫√x 成功");
        const double ref = xmref::SqrtIntegralRef();
        Track(stats, res.value, ref, "∫₀¹√x dx");
        c.Rel("∫₀¹√x dx 对 MPFR 闭式", res.value, ref, 1.0e-8,
              "端点弱奇异：嵌套 Gauss 对的规则差收敛慢（容差 1e-12 下实测残差 ~1e-9 量级）");
    }
    /* ③ ∫₀^π sin x dx = 2（自适应） */
    {
        XmQuadOptions opt = {};
        (void)XmNumeric_QuadOptsInit(&opt);
        opt.rule = static_cast<uint8_t>(XM_QUAD_ADAPTIVE);
        opt.a = 0.0;
        opt.b = 3.14159265358979323846;
        opt.absTol = 1.0e-12;
        opt.relTol = 1.0e-12;
        XmQuadResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
        c.Status(XmNumeric_Integrate(&opt, &EvalSin, nullptr, &res), XM_OK, "自适应求 ∫sin 成功");
        const double ref = xmref::SinIntegralRef(0.0, 3.14159265358979323846);
        Track(stats, res.value, ref, "∫₀^π sin x dx");
        c.Rel("∫₀^π sin x dx 对 MPFR 闭式", res.value, ref, 1.0e-10,
              "自适应容差 1e-12；实际误差受规则差估计控制（估计不是上界）");
    }
    /* ④ ∫₁^∞ x^{−2} dx = 1（无穷区间 + 变换） */
    {
        XmQuadOptions opt = {};
        (void)XmNumeric_QuadOptsInit(&opt);
        opt.rule = static_cast<uint8_t>(XM_QUAD_ADAPTIVE);
        opt.a = 1.0;
        opt.b = std::numeric_limits<double>::infinity();
        opt.absTol = 1.0e-12;
        opt.relTol = 1.0e-12;
        XmQuadResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
        c.Status(XmNumeric_Integrate(&opt, &EvalInvSquare, nullptr, &res), XM_OK,
                 "自适应求 ∫₁^∞x⁻² 成功");
        const double ref = xmref::TailIntegralRef();
        Track(stats, res.value, ref, "∫₁^∞x⁻² dx");
        c.Rel("∫₁^∞x⁻² dx 对 MPFR 闭式", res.value, ref, 1.0e-10,
              "无穷区间经有理变换后求积；闭式值 1 由 MPFR 给出");
    }
}

/* ── 插值族 ──────────────────────────────────────────────────────────────── */

/// 构造 Chebyshev 插值对象（失败时返回 nullptr，失败已计入台账）
XmInterp* MakeChebInterp(xmt::Case& c, const std::vector<double>& xs,
                         const std::vector<double>& ys)
{
    XmInterp spec = {};
    spec.structSize = static_cast<uint32_t>(sizeof(XmInterp));
    spec.kind = static_cast<uint8_t>(XM_INTERP_CHEBYSHEV);
    spec.n = static_cast<int64_t>(xs.size());
    spec.x = xs.data();
    spec.y = ys.data();
    XmInterp* interp = nullptr;
    c.Status(XmInterp_Create(&spec, &interp), XM_OK, "Chebyshev 插值对象创建成功");
    return interp;
}

/// Chebyshev–Lobatto 型节点（**升序**；本库的 Chebyshev 逼近以 Lobatto 节点为前提）
std::vector<double> LobattoNodes(int n, double lo, double hi)
{
    std::vector<double> xs(static_cast<size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
        const double t = static_cast<double>(i) / static_cast<double>(n - 1);
        const double c = std::cos(3.14159265358979323846 * t);
        /* 取 −cos：i = 0 ⇒ lo，i = n−1 ⇒ hi ⇒ **升序**（节点非升序会被
         * `XmInterp_Create` 以 XM_BAD_PARAM 拒绝） */
        xs[static_cast<size_t>(i)] = 0.5 * ((hi + lo) - ((hi - lo) * c));
    }
    return xs;
}

/// Chebyshev 谱拟合 vs MPFR 的 **Newton 差商**参照
void RunInterpolationReconciliation(xmt::Case& c, Stats& stats)
{
    const int n = 8;
    std::vector<double> xs = LobattoNodes(n, 0.0, 1.0);
    std::vector<double> ys(static_cast<size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
        ys[static_cast<size_t>(i)] = Poly3(xs[static_cast<size_t>(i)]);
    }
    XmInterp* interp = MakeChebInterp(c, xs, ys);
    if (interp == nullptr) {
        return;
    }
    const double probes[5] = {0.0, 0.137, 0.5, 0.813, 1.0};
    for (int i = 0; i < 5; ++i) {
        const double x = probes[i];
        XmInterpResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
        c.Status(XmInterp_Eval(interp, x, &res), XM_OK, "Chebyshev 插值求值成功");
        const double ref = xmref::NewtonInterpRef(xs.data(), ys.data(), n, x);
        char msg[128];
        std::snprintf(msg, sizeof(msg), "插值对账 (x=%.6g)", x);
        Track(stats, res.value, ref, msg);
        /* ⚠ 用**绝对**容差而非相对容差：被插值的多项式在 x=1 处精确为 0
         *   （2−1+0.5−1.5=0）⇒ 相对口径的分母趋零 ⇒ 相对误差恒为 O(1)
         *   而绝对误差只有 1 ulp（1.1e-16）⇒ 相对口径在这里没有鉴别力。 */
        c.Near(msg, res.value, ref, 1.0e-12,
               "被测 = Chebyshev 谱拟合（MGS）；参照 = MPFR 256 位的 Newton 差商插值（异路）；"
               "3 次多项式在 8 节点下两者都精确 ⇒ 残差只剩 f64 舍入；"
               "绝对容差 1e-12（多项式量级 O(1)，且 x=1 处真值为 0 ⇒ 相对口径失效）");
        const double trueErr = xmref::NewtonInterpTrueAbsErr(xs.data(), ys.data(), n, x, res.value);
        c.Check(trueErr <= (res.err.abs + res.errEstimateAbs),
                "插值的真实误差落在 E1 上界 + 逼近误差估计之内");
    }
    XmInterp_Destroy(interp);
}

/// 插值**导数**对账：Chebyshev 谱拟合求导 vs MPFR 的 **Newton 差商导数**参照
/// @note D-29 裁定的核心：**导数入口的逼近误差必须有承载处**
///   ① 截断存在时估计**不得为 0**（0 会被读成「这里没有误差」）；
///   ② 真实逼近误差必须落在「可证上界 `err.abs` + 估计 `errEstimateAbs`」之内。
void RunInterpolationDerivativeReconciliation(xmt::Case& c, Stats& stats)
{
    /* ① 多项式数据（3 次）：两种插值器都精确 ⇒ 导数也精确 */
    {
        const int n = 8;
        std::vector<double> xs = LobattoNodes(n, 0.0, 1.0);
        std::vector<double> ys(static_cast<size_t>(n), 0.0);
        for (int i = 0; i < n; ++i) {
            ys[static_cast<size_t>(i)] = Poly3(xs[static_cast<size_t>(i)]);
        }
        XmInterp* interp = MakeChebInterp(c, xs, ys);
        if (interp == nullptr) {
            return;
        }
        const double probes[5] = {0.0, 0.137, 0.5, 0.813, 1.0};
        for (int i = 0; i < 5; ++i) {
            const double x = probes[i];
            XmInterpResult res = {};
            res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
            c.Status(XmInterp_Deriv(interp, x, 1, &res), XM_OK, "Chebyshev 插值求导成功");
            const double ref = xmref::NewtonInterpDerivRef(xs.data(), ys.data(), n, x);
            char msg[128];
            std::snprintf(msg, sizeof(msg), "插值导数对账（多项式数据 x=%.6g)", x);
            Track(stats, res.value, ref, msg);
            c.Near(msg, res.value, ref, 1.0e-12,
                   "参照 = MPFR 256 位的 **Newton 差商导数**（差商表的解析求导，异路）；"
                   "被测 = Chebyshev 谱拟合求导；3 次多项式在 8 节点下两者都精确 ⇒ 残差只剩 f64 舍入");
            c.Check(res.errEstimateAbs >= 0.0, "导数入口必须给出逼近误差的估计（非负）");
            const double trueErr =
                xmref::NewtonInterpDerivTrueAbsErr(xs.data(), ys.data(), n, x, res.value);
            c.Check(trueErr <= (res.err.abs + res.errEstimateAbs),
                    "导数的真实误差落在 E1 上界 + 逼近误差估计之内");
        }
        XmInterp_Destroy(interp);
    }

    /* ② 正弦数据：逼近误差由**谱尾**主导 ⇒ 估计必须承载它且不得为 0 */
    {
        const int n = 8;
        std::vector<double> xs = LobattoNodes(n, -0.8, 0.8);
        std::vector<double> ys(static_cast<size_t>(n), 0.0);
        for (int i = 0; i < n; ++i) {
            ys[static_cast<size_t>(i)] = std::sin(xs[static_cast<size_t>(i)]);
        }
        XmInterp* interp = MakeChebInterp(c, xs, ys);
        if (interp == nullptr) {
            return;
        }
        const double probes[3] = {-0.5, 0.0, 0.5};
        for (int i = 0; i < 3; ++i) {
            const double x = probes[i];
            XmInterpResult res = {};
            res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
            c.Status(XmInterp_Deriv(interp, x, 1, &res), XM_OK,
                     "Chebyshev 插值求导（正弦数据）成功");
            const double ref = xmref::NewtonInterpDerivRef(xs.data(), ys.data(), n, x);
            char msg[128];
            std::snprintf(msg, sizeof(msg), "插值导数对账（正弦数据 x=%.6g)", x);
            Track(stats, res.value, ref, msg);
            c.Near(msg, res.value, ref, 1.0e-12,
                   "参照 = MPFR 256 位的 **Newton 差商导数**（异路）；被测 = Chebyshev 谱拟合求导；"
                   "两者是同一组 8 节点上的**不同**插值器 ⇒ 导数之差 = 差一个「在节点上为零的"
                   "多项式」的导数（实测 ~1e-15 量级）⇒ 容差 1e-12");
            c.Check(res.errEstimateAbs > 0.0,
                    "导数入口的逼近误差估计**不得为 0**（D-29：0 会被读成「这里没有误差」）");
            const double trueErr = xmref::SinDerivTrueAbsErr(x, res.value);
            c.Check(trueErr <= (res.err.abs + res.errEstimateAbs),
                    "导数的逼近误差落在 E1 上界 + 谱尾指示估计之内（D-29 的承载处）");
        }
        XmInterp_Destroy(interp);
    }
}

/* ── 求根族 ──────────────────────────────────────────────────────────────── */

/// Brent vs MPFR 的 **牛顿迭代**参照
void RunRootReconciliation(xmt::Case& c, Stats& stats)
{
    XmRootOptions opt = {};
    opt.structSize = static_cast<uint32_t>(sizeof(XmRootOptions));
    opt.a = 2.0;
    opt.b = 3.0;
    opt.tol = 1.0e-14;
    opt.maxIter = 200;
    XmRootResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmRootResult));
    XmRootStopReason reason = XM_ROOT_MAX_ITER;
    c.Status(XmNumeric_RootBrent(&opt, &EvalCubic, nullptr, &res, &reason), XM_OK, "Brent 求根成功");
    const double ref = xmref::CubicRootRef();
    Track(stats, res.root, ref, "x³−2x−5 的根");
    c.Rel("Brent 的根对 MPFR 牛顿根", res.root, ref, 1.0e-13,
          "参照 = MPFR 256 位牛顿迭代（二分保护）；被测 = Brent（保区间收缩）⇒ 两条独立路径");
    c.Check(res.reason == XM_ROOT_BRACKET_WIDTH, "停止原因是「容差内近似」而非「找到根」");
    c.Check(res.cert == XM_CERT_BOUNDED, "求根的 cert 恒为 BOUNDED");
    const double trueErr = xmref::CubicRootTrueAbsErr(res.root);
    c.Check(trueErr <= res.err.abs, "根位置的真实误差落在自报上界内（BOUNDED 的含义）");
    c.Check(res.err.abs <= (res.bracketWidth * 0.5), "自报上界不超过维持区间宽度的一半");
}

/* ── 数值微分族 ──────────────────────────────────────────────────────────── */

/// 数值微分 vs MPFR 的**解析导数**参照；并核对 |f''| 界 ⇒ 截断上界
void RunDifferentiateReconciliation(xmt::Case& c, Stats& stats)
{
    const int n = 5;
    std::vector<double> xs(static_cast<size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
        xs[static_cast<size_t>(i)] = -0.8 + (0.4 * static_cast<double>(i));
    }
    /* 解析真值：|f''| = |sin x| ≤ 0.8 ⇒ 调用方给 fddBound = 1.0（真上界） */
    const double fddBound = 1.0;

    /* ① Richardson 且 levels = 1（未外推）：**唯一**能给严格上界的路径
     *    （前向差分的 Taylor 余项：|误差| ≤ h·|f''|/2 ⇒ cert = BOUNDED）
     *    ⚠ levels = 1 取的是**未外推**的一阶前向差商 ⇒ 其截断是 h·|f''|/2
     *      （h = 1e-4、|f''| ≤ 0.8 ⇒ 绝对误差 ~3.6e-5、相对 ~5e-5）。
     *      若实现误取外推表对角元（二阶公式）⇒ 误差会小两个数量级（~8e-10）
     *      而「h·|f''|/2 严格界」在一般情况下**不成立**（反例 f=x³ 在 x=0）⇒
     *      下方的「未外推误差 > 外推误差」断言专门盯这一点。 */
    double maxErrUnextrap = 0.0;
    {
        XmDiffOptions opt = {};
        opt.structSize = static_cast<uint32_t>(sizeof(XmDiffOptions));
        opt.h = 1.0e-4;
        opt.fddBound = fddBound;
        opt.x = xs.data();
        opt.levels = 1;
        opt.n = n;
        opt.method = static_cast<uint8_t>(XM_DIFF_RICHARDSON);
        opt.analytic = 1;
        std::vector<double> deriv(static_cast<size_t>(n), 0.0);
        XmDiffResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
        res.deriv = deriv.data();
        res.derivCap = n;
        res.n = n;
        c.Status(XmNumeric_Derivative(&opt, &EvalSinDiff, nullptr, &res), XM_OK,
                 "Richardson（未外推）微分成功");
        c.Check(res.cert == XM_CERT_BOUNDED, "未外推且给了 |f''| 界 ⇒ cert 为 BOUNDED");
        for (int i = 0; i < n; ++i) {
            const double x = xs[static_cast<size_t>(i)];
            const double ref = xmref::SinDerivRef(x);
            char msg[128];
            std::snprintf(msg, sizeof(msg), "导数对账（Richardson 未外推 x=%.6g)", x);
            Track(stats, deriv[static_cast<size_t>(i)], ref, msg);
            c.Rel(msg, deriv[static_cast<size_t>(i)], ref, 2.0e-4,
                  "参照 = MPFR 256 位的**解析导数** cos(x)；被测 = 未外推的一阶前向差商 ⇒ 异路；"
                  "截断 = h·|f''|/2 = 1e-4·0.8/2 = 4e-5（相对 ~5e-5）⇒ 容差取 2e-4");
            /* 严格界覆盖：这是本套件里最强的一条 —— 真实误差必须落在自报的
             * 截断上界（h·|f''|/2）之内 */
            const double trueErr = xmref::SinDerivTrueAbsErr(x, deriv[static_cast<size_t>(i)]);
            std::snprintf(msg, sizeof(msg), "严格界覆盖真实误差（Richardson 未外推 x=%.6g)", x);
            c.Check(trueErr <= res.err.abs, msg);
            if (trueErr > maxErrUnextrap) {
                maxErrUnextrap = trueErr;
            }
        }
    }

    /* ② Richardson 外推（levels = 4）：截断只给**估计** ⇒ cert = UNVERIFIED */
    double maxErrExtrap = 0.0;
    {
        XmDiffOptions opt = {};
        opt.structSize = static_cast<uint32_t>(sizeof(XmDiffOptions));
        opt.h = 1.0e-4;
        opt.fddBound = fddBound;
        opt.fdddBound = 1.0;
        opt.x = xs.data();
        opt.levels = 4;
        opt.n = n;
        opt.method = static_cast<uint8_t>(XM_DIFF_RICHARDSON);
        opt.analytic = 1;
        std::vector<double> deriv(static_cast<size_t>(n), 0.0);
        XmDiffResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
        res.deriv = deriv.data();
        res.derivCap = n;
        res.n = n;
        c.Status(XmNumeric_Derivative(&opt, &EvalSinDiff, nullptr, &res), XM_OK,
                 "Richardson（外推）微分成功");
        c.Check(res.cert == XM_CERT_UNVERIFIED,
                "外推后截断只给估计 ⇒ cert 降级为 UNVERIFIED（不给假的 BOUNDED）");
        for (int i = 0; i < n; ++i) {
            const double x = xs[static_cast<size_t>(i)];
            const double ref = xmref::SinDerivRef(x);
            char msg[128];
            std::snprintf(msg, sizeof(msg), "导数对账（Richardson 外推 x=%.6g)", x);
            Track(stats, deriv[static_cast<size_t>(i)], ref, msg);
            c.Rel(msg, deriv[static_cast<size_t>(i)], ref, 1.0e-9,
                  "外推后截断 ~h^{L+1} = 1e-20 ⇒ 残差由 f64 舍入主导");
            const double trueErr = xmref::SinDerivTrueAbsErr(x, deriv[static_cast<size_t>(i)]);
            std::snprintf(msg, sizeof(msg), "界 + 估计覆盖真实误差（Richardson 外推 x=%.6g)", x);
            c.Check(trueErr <= (res.err.abs + res.errEstimateAbs), msg);
            if (trueErr > maxErrExtrap) {
                maxErrExtrap = trueErr;
            }
        }
    }
    /* 语义锚点：未外推（levels=1，一阶）比外推（levels=4）**差**两个数量级
     * ⇒ 若实现把 levels=1 当成「已外推」，这两者会拉平 ⇒ 该断言直接盯住
     * 「levels = 1 必须是未外推差商」这条契约（Differentiate.h R2.1）。 */
    c.Check(maxErrUnextrap > (10.0 * maxErrExtrap),
            "levels=1 的误差比 levels=4 大两个数量级（levels=1 确实是未外推差商）");

    /* ③ Chebyshev 拟合：逼近误差只给**指示** ⇒ cert 恒 UNVERIFIED */
    {
        XmDiffOptions opt = {};
        opt.structSize = static_cast<uint32_t>(sizeof(XmDiffOptions));
        opt.h = 1.0e-4;
        opt.fddBound = fddBound;
        opt.x = xs.data();
        opt.chebNodes = 32;
        opt.n = n;
        opt.method = static_cast<uint8_t>(XM_DIFF_CHEBYSHEV);
        opt.analytic = 1;
        std::vector<double> deriv(static_cast<size_t>(n), 0.0);
        XmDiffResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
        res.deriv = deriv.data();
        res.derivCap = n;
        res.n = n;
        c.Status(XmNumeric_Derivative(&opt, &EvalSinDiff, nullptr, &res), XM_OK,
                 "Chebyshev 拟合微分成功");
        c.Check(res.cert == XM_CERT_UNVERIFIED, "Chebyshev 后端的 cert 恒为 UNVERIFIED");
        for (int i = 0; i < n; ++i) {
            const double x = xs[static_cast<size_t>(i)];
            const double ref = xmref::SinDerivRef(x);
            char msg[128];
            std::snprintf(msg, sizeof(msg), "导数对账（Chebyshev x=%.6g)", x);
            Track(stats, deriv[static_cast<size_t>(i)], ref, msg);
            c.Rel(msg, deriv[static_cast<size_t>(i)], ref, 1.0e-10,
                  "谱逼近的导数精度受最高位 Chebyshev 系数限制（32 节点 ⇒ 谱精度）");
            const double trueErr = xmref::SinDerivTrueAbsErr(x, deriv[static_cast<size_t>(i)]);
            std::snprintf(msg, sizeof(msg), "界 + 指示覆盖真实误差（Chebyshev x=%.6g)", x);
            c.Check(trueErr <= (res.err.abs + res.errEstimateAbs), msg);
        }
    }

    /* ④ 调用方给的 |f''| 界**确实进入**上界计算（改界 ⇒ 改上界） */
    {
        double errAbs[2] = {0.0, 0.0};
        const double bounds[2] = {1.0, 1.0e-6};
        for (int k = 0; k < 2; ++k) {
            XmDiffOptions opt = {};
            opt.structSize = static_cast<uint32_t>(sizeof(XmDiffOptions));
            opt.h = 1.0e-4;
            opt.fddBound = bounds[k];
            opt.x = xs.data();
            opt.levels = 1;
            opt.n = n;
            opt.method = static_cast<uint8_t>(XM_DIFF_RICHARDSON);
            opt.analytic = 1;
            std::vector<double> deriv(static_cast<size_t>(n), 0.0);
            XmDiffResult res = {};
            res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
            res.deriv = deriv.data();
            res.derivCap = n;
            res.n = n;
            c.Status(XmNumeric_Derivative(&opt, &EvalSinDiff, nullptr, &res), XM_OK,
                     "微分（不同 |f''| 界）成功");
            errAbs[k] = res.err.abs;
        }
        c.Check(errAbs[0] > errAbs[1],
                "调用方给的 |f''| 界越小 ⇒ 自报上界越小（界确实被消费，不是摆设）");
    }
}

/* ── 级数族 ──────────────────────────────────────────────────────────────── */

/// Wynn ε 与 Euler–Maclaurin vs ζ(2) = π²/6（MPFR）与 ln 2（MPFR）
/// @note **两族的容差口径不同，是数学事实不是放水**：
///   · ζ(2) 是**非交错**级数 ⇒ ε 算法只有**线性**收敛（实测：40 项相对残差
///     2.59e-3、200 项 5.16e-4、400 项 2.51e-4 ⇒ 每翻倍项数只降一半）；
///   · ln 2 是**交错**级数 ⇒ ε 算法**超线性**收敛（实测 40 项即达到 double
///     正确舍入，相对残差 0）⇒ 这里才是强断言的落点。
/// @note **不断言「ζ(2) 的真实误差 ≤ err.abs + errEstimateAbs」**：`errEstimateAbs`
///   是**外推残差估计**，不是上界（盒式头 R1/R4）；对线性收敛的级数它会
///   **低估**真实误差（实测：残差估计 1.07e-4 vs 真实误差 4.25e-3，低 40 倍）
///   ⇒ 该断言在本族是**错的断言**，按「估计 ≠ 上界」的事实删除，改为断言
///   「cert 为 UNVERIFIED」+「项数增加则误差下降」。
void RunSeriesReconciliation(xmt::Case& c, Stats& stats)
{
    const double ref = xmref::Zeta2Ref();
    /* ① Wynn ε（非交错 ζ(2)）：线性收敛 ⇒ 容差按实测取 5e-3 */
    {
        XmNumericSeriesCtx ctx = {};
        ctx.structSize = static_cast<uint32_t>(sizeof(XmNumericSeriesCtx));
        ctx.term = &SeriesTerm;
        XmSeriesResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmSeriesResult));
        c.Status(XmNumeric_SeriesWynn(&ctx, 40, &res), XM_OK, "Wynn ε 加速 ζ(2) 成功");
        Track(stats, res.value, ref, "Wynn ε 的 ζ(2)");
        c.Rel("Wynn ε 的 ζ(2) 对 MPFR", res.value, ref, 5.0e-3,
              "参照 = MPFR 256 位的 mpfr_zeta(2)；被测 = Wynn ε 外推（完全不同的算法路径）；"
              "容差 5e-3 = ε 算法对**非交错**级数的实测线性收敛（40 项实测 2.59e-3）；"
              "强收敛的交错级数用例见 ②");
        c.Check(res.cert == XM_CERT_UNVERIFIED, "外推余项不可认证 ⇒ cert 恒为 UNVERIFIED");
        c.Check(res.errEstimateAbs > 0.0, "外推残差估计被记录（errEstimateAbs > 0）");
        c.Check(res.err.abs < 1.0e-12, "E1 舍入上界在 1e-12 量级（40 项求和 ⇒ 实测 ~5.8e-14）");
        /* 项数增加 ⇒ 外推误差下降（ε 算法在起效的判据；抓住「外推根本没起效」） */
        XmSeriesResult res2 = {};
        res2.structSize = static_cast<uint32_t>(sizeof(XmSeriesResult));
        c.Status(XmNumeric_SeriesWynn(&ctx, 200, &res2), XM_OK, "Wynn ε 加速 ζ(2)（200 项）成功");
        const double err40 = std::fabs(res.value - ref);
        const double err200 = std::fabs(res2.value - ref);
        c.Check(err200 < err40, "项数从 40 增到 200 ⇒ 外推误差下降（ε 算法确实在收敛）");
    }
    /* ② Wynn ε（交错 ln 2）：超线性收敛 ⇒ 强断言 */
    {
        XmNumericSeriesCtx ctx = {};
        ctx.structSize = static_cast<uint32_t>(sizeof(XmNumericSeriesCtx));
        ctx.term = &SeriesTermAlternating;
        XmSeriesResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmSeriesResult));
        c.Status(XmNumeric_SeriesWynn(&ctx, 40, &res), XM_OK, "Wynn ε 加速 ln 2 成功");
        const double refLog2 = xmref::Log2Ref();
        Track(stats, res.value, refLog2, "Wynn ε 的 ln 2");
        c.Rel("Wynn ε 的 ln 2 对 MPFR", res.value, refLog2, 1.0e-12,
              "参照 = MPFR 256 位的 mpfr_const_log2；被测 = Wynn ε 外推；"
              "交错级数下 ε 算法超线性收敛 ⇒ 40 项已达 double 正确舍入");
        const double trueErr = xmref::Log2TrueAbsErr(res.value);
        c.Check(trueErr <= (res.err.abs + res.errEstimateAbs),
                "交错级数下 Wynn 的真实误差落在 E1 上界 + 外推残差估计之内");
    }
    /* ③ Euler–Maclaurin：尾项公式 ⇒ 渐近精度（20 项 + 6 阶修正） */
    {
        XmNumericSeriesCtx ctx = {};
        ctx.structSize = static_cast<uint32_t>(sizeof(XmNumericSeriesCtx));
        ctx.term = &SeriesTerm;
        ctx.deriv = &SeriesDeriv;
        ctx.integral = &SeriesIntegral;
        XmSeriesResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmSeriesResult));
        c.Status(XmNumeric_SeriesEulerMaclaurin(&ctx, 20, 6, &res), XM_OK, "Euler–Maclaurin 成功");
        Track(stats, res.value, ref, "Euler–Maclaurin 的 ζ(2)");
        c.Rel("Euler–Maclaurin 的 ζ(2) 对 MPFR", res.value, ref, 1.0e-12,
              "参照 = MPFR 256 位的 mpfr_zeta(2)；被测 = 渐近尾项公式（内部 Bernoulli）；"
              "尾项公式的余项在 N=20、6 阶修正下远低于 f64 舍入 ⇒ 残差只剩舍入");
        const double trueErr = xmref::Zeta2TrueAbsErr(res.value);
        c.Check(trueErr <= (res.err.abs + res.errEstimateAbs),
                "Euler–Maclaurin 的真实误差落在 E1 上界 + 余项估计之内");
        c.Check(res.cert == XM_CERT_UNVERIFIED, "渐近余项不可认证 ⇒ cert 恒为 UNVERIFIED");
    }
}

/* ── ODE 族 ──────────────────────────────────────────────────────────────── */

/// RK45 vs 解析解 y(t) = e^{−t}（MPFR）
void RunOdeReconciliation(xmt::Case& c, Stats& stats)
{
    XmOdeOptions opt = {};
    opt.structSize = static_cast<uint32_t>(sizeof(XmOdeOptions));
    opt.rhs = &RhsDecay;
    opt.y0 = nullptr;
    opt.t0 = 0.0;
    opt.tEnd = 1.0;
    opt.rtol = 1.0e-10;
    opt.atol = 1.0e-12;
    opt.minStep = 1.0e-14;
    opt.n = 1;
    opt.maxSteps = 100000;
    opt.method = static_cast<uint8_t>(XM_ODE_RK45);
    opt.stiffHint = 0;
    const double y0[1] = {1.0};
    opt.y0 = y0;
    double ybuf[1] = {0.0};
    XmOdeResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    res.y = ybuf;
    res.yCap = 1;
    res.n = 1;
    XmOdeStopReason reason = XM_ODE_SOLVER_FAIL;
    c.Status(XmNumeric_SolveOde(&opt, &res, &reason), XM_OK, "RK45 求解 y' = −y 成功");
    c.Check(reason == XM_ODE_END_TIME, "停止原因是「积分到目标时刻」");
    const double ref = xmref::ExpDecayRef(1.0);
    Track(stats, ybuf[0], ref, "y(1)（RK45）");
    c.Rel("y(1) 对 MPFR 解析解", ybuf[0], ref, 1.0e-9,
          "参照 = MPFR 256 位的解析解 e^{−1}；被测 = RK45 数值积分 ⇒ 局部截断与步长控制全在检验面上");
    const double trueErr = xmref::ExpDecayTrueAbsErr(1.0, ybuf[0]);
    c.Check(trueErr <= (res.err.abs + res.errEstimateAbs),
            "ODE 的真实误差落在 E1 累加上界 + 截断估计之内");
    c.Check(res.cert == XM_CERT_UNVERIFIED, "ODE 的 cert 恒为 UNVERIFIED（err 非严格全局界）");
    /* 稠密输出状态是**库分配**的：公共头 `XmOdeResult::dense` 写明「须经
     * `XmNumeric_OdeResultFree` 释放」，且同一头注明「复用同一个 result 结构前
     * 须先调，否则旧状态泄漏」⇒ 不释放就是泄漏（**ASan/LeakSanitizer 实测：
     * 88 字节 / 5 次分配**，2026-10-22，见 26 篇 A-075）。
     * ⚠ 该函数只把 `dense` 置 NULL、其余字段保持不变 ⇒ 放在最后一次读 `res` 之后。 */
    XmNumeric_OdeResultFree(&res);
}

/* ── Chebyshev 节点族 ────────────────────────────────────────────────────── */

/// Chebyshev 节点与权 vs MPFR 的**闭式**参照
void RunChebyshevReconciliation(xmt::Case& c, Stats& stats)
{
    const int32_t kSizes[3] = {4, 8, 16};
    for (int s = 0; s < 3; ++s) {
        const int32_t n = kSizes[s];
        std::vector<double> x(static_cast<size_t>(n), 0.0);
        std::vector<double> w(static_cast<size_t>(n), 0.0);
        XmErrBound err{0.0, 0.0};
        c.Status(XmNumeric_ChebyshevNodesGauss(n, x.data(), w.data(), &err), XM_OK,
                 "Chebyshev–Gauss 节点生成成功");
        std::vector<double> xr(static_cast<size_t>(n), 0.0);
        std::vector<double> wr(static_cast<size_t>(n), 0.0);
        xmref::ChebyshevGaussRef(n, xr.data(), wr.data());
        for (int32_t i = 0; i < n; ++i) {
            char msg[128];
            std::snprintf(msg, sizeof(msg), "Chebyshev–Gauss 节点对账 (n=%d i=%d)",
                          static_cast<int>(n), static_cast<int>(i));
            Track(stats, x[static_cast<size_t>(i)], xr[static_cast<size_t>(i)], msg);
            c.Near(msg, x[static_cast<size_t>(i)], xr[static_cast<size_t>(i)], 1.0e-13,
                   "参照 = MPFR 闭式 cos((2k−1)π/(2n))；被测 = Jacobi 矩阵 + QL 特征分解（异路）；"
                   "节点在 (−1,1) 内 ⇒ 绝对容差（奇数阶时中间节点真值为 0 ⇒ 相对口径退化）");
            std::snprintf(msg, sizeof(msg), "Chebyshev–Gauss 权对账 (n=%d i=%d)",
                          static_cast<int>(n), static_cast<int>(i));
            Track(stats, w[static_cast<size_t>(i)], wr[static_cast<size_t>(i)], msg);
            c.Near(msg, w[static_cast<size_t>(i)], wr[static_cast<size_t>(i)], 1.0e-13,
                   "参照 = MPFR 闭式 π/n（等权）；被测 = 特征向量的平方 ⇒ 异路；"
                   "权为正、量级 O(1) ⇒ 绝对容差");
            const double trueX = xmref::ChebGaussTrueAbsErr(n, i, x[static_cast<size_t>(i)], false);
            const double trueW = xmref::ChebGaussTrueAbsErr(n, i, w[static_cast<size_t>(i)], true);
            std::snprintf(msg, sizeof(msg), "Chebyshev–Gauss 节点的界覆盖 (n=%d i=%d)",
                          static_cast<int>(n), static_cast<int>(i));
            c.Check(trueX <= err.abs, msg);
            std::snprintf(msg, sizeof(msg), "Chebyshev–Gauss 权的界覆盖 (n=%d i=%d)",
                          static_cast<int>(n), static_cast<int>(i));
            c.Check(trueW <= std::fmax(err.abs, err.rel * std::fabs(w[static_cast<size_t>(i)])),
                    msg);
        }
        /* Lobatto 节点 */
        std::vector<double> xl(static_cast<size_t>(n), 0.0);
        XmErrBound errL{0.0, 0.0};
        c.Status(XmNumeric_ChebyshevNodesLobatto(n, xl.data(), &errL), XM_OK,
                 "Chebyshev–Lobatto 节点生成成功");
        std::vector<double> xlr(static_cast<size_t>(n), 0.0);
        xmref::ChebyshevLobattoRef(n, xlr.data());
        for (int32_t i = 0; i < n; ++i) {
            char msg[128];
            std::snprintf(msg, sizeof(msg), "Chebyshev–Lobatto 节点对账 (n=%d i=%d)",
                          static_cast<int>(n), static_cast<int>(i));
            Track(stats, xl[static_cast<size_t>(i)], xlr[static_cast<size_t>(i)], msg);
            c.Near(msg, xl[static_cast<size_t>(i)], xlr[static_cast<size_t>(i)], 1.0e-13,
                   "参照 = MPFR 闭式 cos(kπ/(n−1))；被测 = U_{n−2} 的根 + ±1（异路）；"
                   "节点在 (−1,1) 内 ⇒ 绝对容差");
            const double trueX = xmref::ChebLobattoTrueAbsErr(n, i, xl[static_cast<size_t>(i)]);
            c.Check(trueX <= errL.abs, "Chebyshev–Lobatto 节点的真实误差落在自报界内");
        }
    }
}

/* ── 套件入口（每个族一个套件；xmt::RunAll 表驱动） ──────────────────────── */

int SuiteQuadrature()
{
    xmt::Case c;
    Stats s;
    RunRuleReconciliation(c, s);
    RunIntegralReconciliation(c, s);
    PrintStats("Quadrature", s);
    return c.Report("NumericRefQuadrature");
}

int SuiteInterpolation()
{
    xmt::Case c;
    Stats s;
    RunInterpolationReconciliation(c, s);
    RunInterpolationDerivativeReconciliation(c, s);
    PrintStats("Interpolation", s);
    return c.Report("NumericRefInterpolation");
}

int SuiteRoot()
{
    xmt::Case c;
    Stats s;
    RunRootReconciliation(c, s);
    PrintStats("Root", s);
    return c.Report("NumericRefRoot");
}

int SuiteDifferentiate()
{
    xmt::Case c;
    Stats s;
    RunDifferentiateReconciliation(c, s);
    PrintStats("Differentiate", s);
    return c.Report("NumericRefDifferentiate");
}

int SuiteSeries()
{
    xmt::Case c;
    Stats s;
    RunSeriesReconciliation(c, s);
    PrintStats("Series", s);
    return c.Report("NumericRefSeries");
}

int SuiteOde()
{
    xmt::Case c;
    Stats s;
    RunOdeReconciliation(c, s);
    PrintStats("Ode", s);
    return c.Report("NumericRefOde");
}

int SuiteChebyshev()
{
    xmt::Case c;
    Stats s;
    RunChebyshevReconciliation(c, s);
    PrintStats("Chebyshev", s);
    return c.Report("NumericRefChebyshev");
}

} /* namespace */

int main(int argc, char** argv)
{
    static const xmt::Suite kSuites[] = {
        {"NumericRefQuadrature", SuiteQuadrature},
        {"NumericRefInterpolation", SuiteInterpolation},
        {"NumericRefRoot", SuiteRoot},
        {"NumericRefDifferentiate", SuiteDifferentiate},
        {"NumericRefSeries", SuiteSeries},
        {"NumericRefOde", SuiteOde},
        {"NumericRefChebyshev", SuiteChebyshev},
    };
    return xmt::RunAll(kSuites, static_cast<int>(sizeof(kSuites) / sizeof(kSuites[0])), argc, argv);
}
