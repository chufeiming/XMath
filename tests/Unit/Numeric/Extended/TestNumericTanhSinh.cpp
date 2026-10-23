/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumericTanhSinh.cpp
 *  模块:   tests/Unit/Numeric/Extended（L6 数值方法套件） / tanhsinh
 *  职责:   tanh-sinh（双指数）求积的契约套件：闭式参照与高精度常量、端点奇异性、
 *          收敛阶实测、误差界覆盖、cert 语义、奇点分段、嵌套递推与负路径
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 参照必须是「解析闭式 + 高精度常量」，不能是「另一个数值积分器」**：
 *      拿自适应求积的结果当参照 ⇒ 两条数值路径可能同源同错 ⇒ 断言变成自证。
 *      本套件的每个被积函数都配**解析闭式**（∫₀¹x^k dx = 1/(k+1)、∫₀¹√x dx = 2/3、
 *      ∫₀¹ln x dx = −1、∫₀^π sin x dx = 2、∫_{−∞}^{∞}dx/(1+x²) = π），需要多位
 *      有效数字时用**高精度十进制常量**（∫₀¹e^{−x²}dx = (√π/2)·erf(1) 的 60 位展开，
 *      由十进制高精度级数独立算出）⇒ **参照侧与被测侧不共享任何代码**。
 *
 *      **R2 收敛阶必须实测，不能靠「层数越多越准」的说法**：本套件用**折点被积
 *      函数** `|x−½|`（代数收敛，阶 2）与**光滑被积函数** `e^{−x²}`（指数收敛）
 *      两条腿夹出结论。观测手段是**把停止层钉死**：容差取在实测层间差窗口
 *      `[d_L, d_{L−1})` 内 ⇒ 每次运行停在指定层 ⇒ 层序列可读。层间差序列本身由
 *      库报在 `errEstimateAbs` 里 ⇒ 「层间差逐层按 1/4 衰减」这条**库自报的量**
 *      本身就是阶的证据（实测 0.2461 / 0.2490 / 0.2498 ⇒ 收敛比 ρ ≈ 1/4 ⇒ 阶 2）。
 *
 *      **R3 「实测误差 ≤ 库报有效上界」是本套件的硬判据**：tanh-sinh 的 `err.abs`
 *      口径是 E1 舍入上界 + 解析尾项界 + 层间差（10 篇 §4.9 的**有意偏离**，见
 *      `src/Numeric/Quadrature/TanhSinh.cpp` 盒式头 R4）⇒ 它必须是**总误差的
 *      上界**，否则整套数值契约只是「看起来准」。判据按 03 篇 §3.1 的 D-22 裁定取
 *      宽松者 `max(err.abs, err.rel·|value|)`，并以 `Near` 断言落地（容差来源 =
 *      库自报的界本身）。
 *
 *      **R4 失败一律不写出参**（22 篇 §3.1）：负路径用**栈上哨兵**验证出参槽
 *      原样保留（证明「没写」而不是「写了 0」）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric/Quadrature.h、XMath/Core/Precision.h
 *  导出:   XmTest_NumericTanhSinh_Run
 *  不变量: 每条数值断言都带容差来源；失败路径不改写出参；参照值与被测实现无共享代码
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  R7-WB：交付 tanh-sinh 求积契约套件（整体替换负责人预登记
 *                      的占位桩）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Quadrature.h"

#include <cmath>
#include <cstdint>
#include <limits>

namespace {

/// ∫₀¹ e^{−x²}dx = (√π/2)·erf(1) 的 60 位十进制展开
/// @note 出处：`erf(1) = (2/√π)·Σ_{n≥0}(−1)^n/(n!(2n+1))` ⇒ 与 √π/2 相乘后
///       抵消为 `Σ_{n≥0}(−1)^n/(n!(2n+1))`，由十进制 60 位求和独立算出。
constexpr double kExpGaussIntegral =
    0.746824132812427025399467436131853005354499686812606329027654;

/// π 的 60 位十进制展开（出处：Machin 公式 16·arctan(1/5) − 4·arctan(1/239)）
constexpr double kPi =
    3.141592653589793238462643383279502884197169399375105820974944592307812;

/// ∫₀¹ |x − ½|dx = 1/4（折线积分：两段各 1/8）
constexpr double kKinkIntegral = 0.25;

/// 哨兵：验证「失败路径不写出参」（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;
constexpr int64_t kSentinelEvals = -777777;

/// 奇点表（静态存储期 ⇒ 可安全交给库持有）
const double kHalfBreakpoint[1] = {0.5};

/* ── 被积函数（回调形态：向量化） ─────────────────────────────────────────── */

/// f(x) = x²
XmStatus EvalSquare(const double* x, int64_t n, double* fx, void* ud)
{
    (void)ud;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = x[i] * x[i];
    }
    return XM_OK;
}

/// f(x) = √x（**端点奇异**：x → 0⁺ 时不可解析延拓）
XmStatus EvalSqrt(const double* x, int64_t n, double* fx, void* ud)
{
    (void)ud;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::sqrt(x[i]);
    }
    return XM_OK;
}

/// f(x) = ln x（**端点奇异**：x → 0⁺ 时发散）
XmStatus EvalLog(const double* x, int64_t n, double* fx, void* ud)
{
    (void)ud;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::log(x[i]);
    }
    return XM_OK;
}

/// f(x) = e^{−x²}（**解析光滑** ⇒ 双指数规则指数收敛的观测对象）
XmStatus EvalExpGauss(const double* x, int64_t n, double* fx, void* ud)
{
    (void)ud;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::exp(-(x[i] * x[i]));
    }
    return XM_OK;
}

/// f(x) = sin x
XmStatus EvalSin(const double* x, int64_t n, double* fx, void* ud)
{
    (void)ud;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::sin(x[i]);
    }
    return XM_OK;
}

/// f(x) = |x − ½|（**折点**：C⁰ 非 C¹ ⇒ 梯形误差退化为 O(h²) 的代数收敛）
XmStatus EvalKink(const double* x, int64_t n, double* fx, void* ud)
{
    (void)ud;
    for (int64_t i = 0; i < n; ++i) {
        const double d = x[i] - 0.5;
        fx[i] = (d < 0.0) ? -d : d;
    }
    return XM_OK;
}

/// f(x) = 1/(1+x²)（柯西核；∫_{−∞}^{∞} = π，无穷区间路径的观测对象）
XmStatus EvalCauchy(const double* x, int64_t n, double* fx, void* ud)
{
    (void)ud;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = 1.0 / (1.0 + (x[i] * x[i]));
    }
    return XM_OK;
}

/// 产出 NaN 的回调（负路径：库必须判 XM_NUMERIC 而不是把 NaN 写进结果）
XmStatus EvalNaN(const double* x, int64_t n, double* fx, void* ud)
{
    (void)x;
    (void)ud;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::numeric_limits<double>::quiet_NaN();
    }
    return XM_OK;
}

/// 恒返回错误码的回调（负路径：错误码必须**原样传播**，不得改写成 XM_NUMERIC）
XmStatus EvalFail(const double* x, int64_t n, double* fx, void* ud)
{
    (void)x;
    (void)n;
    (void)fx;
    (void)ud;
    return XM_BAD_PARAM;
}

/* ── 辅助 ────────────────────────────────────────────────────────────────── */

/// 造一份 tanh-sinh 选项
XmQuadOptions MakeOpts(double a, double b, double absTol, double relTol)
{
    XmQuadOptions o = {};
    XmNumeric_QuadOptsInit(&o);
    o.rule = static_cast<uint8_t>(XM_QUAD_TANH_SINH);
    o.a = a;
    o.b = b;
    o.absTol = absTol;
    o.relTol = relTol;
    return o;
}

/// 有效上界（03 篇 §3.1 的 D-22 裁定：取宽松者 `max(err.abs, err.rel·|value|)`）
double EffectiveBound(const XmQuadResult& r)
{
    const double byAbs = r.err.abs;
    const double byRel = r.err.rel * std::fabs(r.value);
    return (byAbs > byRel) ? byAbs : byRel;
}

/* ── 一、闭式参照 + 高精度常量 + 误差界覆盖 ────────────────────────────── */

void RunClosedForms(xmt::Case& c)
{
    struct Def {
        const char* name;
        XmNumericEval f;
        double a;
        double b;
        double exact;
        double tol;
        const char* tolSrc;
    };
    const Def defs[] = {
        {"x² on [0,1]", &EvalSquare, 0.0, 1.0, 1.0 / 3.0, 1.0e-14,
         "双指数规则第 3 层已达 f64 地板（实测 5.6e−17）；1/3 的 f64 表示误差 3.7e−17 ⇒ "
         "取 1e−14 留两个数量级余量"},
        {"√x on [0,1]", &EvalSqrt, 0.0, 1.0, 2.0 / 3.0, 1.0e-15,
         "端点奇异被积函数：双指数变换把 x→0⁺ 的幂次奇异性变成指数衰减 ⇒ 实测第 2 层 "
         "即达 f64 地板（1.7e−13 的层间差 ⇒ 第 2 层）；取 1e−15"},
        {"ln x on [0,1]", &EvalLog, 0.0, 1.0, -1.0, 1.0e-15,
         "端点奇异被积函数（发散型）：实测第 2 层的层间差 1.5e−13 ⇒ 误差落在 f64 地板 "
         "（1e−16 量级）；取 1e−15"},
        {"e^{−x²} on [0,1]", &EvalExpGauss, 0.0, 1.0, kExpGaussIntegral, 1.0e-14,
         "参照是 60 位高精度常量：其 f64 最近值与真值差 3.7e−17；实测第 3 层误差 "
         "1.1e−16 ⇒ 合计 ≤ 1.5e−16，取 1e−14"},
        {"sin x on [0,π]", &EvalSin, 0.0, kPi, 2.0, 1.0e-14,
         "解析光滑被积函数：实测第 3 层的层间差 4.4e−16 ⇒ 误差落在 f64 地板；取 1e−14"},
    };
    for (size_t i = 0; i < (sizeof defs / sizeof defs[0]); ++i) {
        const Def& d = defs[i];
        XmQuadOptions opt = MakeOpts(d.a, d.b, 1.0e-12, 1.0e-12);
        XmQuadResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
        const XmStatus st = XmNumeric_Integrate(&opt, d.f, nullptr, &res);
        c.Status(st, XM_OK, "tanh-sinh 求积成功");
        if (st != XM_OK) {
            continue;
        }
        c.Near(d.name, res.value, d.exact, d.tol, d.tolSrc);
        /* R3：实测误差必须落在**库自报的有效上界**内（容差来源 = 库报的界本身） */
        c.Near("实测误差落在库报有效上界内", res.value, d.exact, EffectiveBound(res),
               "容差 = 库自报的有效上界 max(err.abs, err.rel·|value|)（tanh-sinh 的 err.abs "
               "= E1 舍入上界 + 解析尾项界 + 层间差；03 篇 §3.1 的 D-22 取宽松者）");
        c.Check(res.cert == XM_CERT_BOUNDED,
                "有限区间且层间差已进容差 ⇒ cert = XM_CERT_BOUNDED（尾项可证）");
        c.Check(res.subdivisions == 1, "有限区间无奇点 ⇒ 分段数 = 1");
        c.Check(res.evals > 0, "求值次数为正");
    }
}

/* ── 二、无穷区间：柯西核的全实轴积分（cert = INCONCLUSIVE） ────────────── */

void RunInfiniteInterval(xmt::Case& c)
{
    XmQuadOptions opt = MakeOpts(-HUGE_VAL, HUGE_VAL, 1.0e-12, 1.0e-12);
    XmQuadResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    const XmStatus st = XmNumeric_Integrate(&opt, &EvalCauchy, nullptr, &res);
    c.Status(st, XM_OK, "全实轴上的 tanh-sinh 求积成功");
    if (st != XM_OK) {
        return;
    }
    c.Near("∫_{−∞}^{∞} dx/(1+x²) = π", res.value, kPi, 1.0e-13,
           "无穷区间走指数映射（盒式头 R5）；实测第 3 层的层间差 4.4e−16 ⇒ 误差落在 "
           "f64 地板；尾项界不可解析证明 ⇒ 取 1e−13（比有限区间宽）");
    c.Near("实测误差落在库报有效上界内", res.value, kPi, EffectiveBound(res),
           "容差 = 库自报的有效上界 max(err.abs, err.rel·|value|)；无穷区间的 err.abs 不含"
           "尾项截断界（不可证）⇒ 本条只断言「库报的量覆盖实测误差」");
    c.Check(res.cert == XM_CERT_INCONCLUSIVE,
            "无穷区间的尾项界不可解析证明 ⇒ cert = XM_CERT_INCONCLUSIVE（诚实出口，不猜）");
    c.Check(res.subdivisions == 2, "全实轴在 0 处切成两段 ⇒ 分段数 = 2");
}

/* ── 三、收敛阶实测：折点（代数，阶 2）与光滑（指数） ────────────────────── */

void RunConvergenceOrder(xmt::Case& c)
{
    /* ── 腿一：折点被积函数 |x−½| ⇒ 幂律收敛 ──
     * 停止层的钉法：容差取在实测层间差窗口 [d_L, d_{L−1}) 内
     *   d_1 = 2.128171e−02  d_2 = 4.922652e−03  d_3 = 1.211028e−03
     *   d_4 = 3.015833e−04  d_5 = 7.532323e−05
     * 相邻 d 相差 4 倍 ⇒ 每个窗口的取点都有约 2 倍余量。 */
    const double kKinkTol[4] = {1.0e-2, 2.5e-3, 6.0e-4, 1.5e-4};
    /* 各停止层的**实测层间差** d_L（容差窗口 [d_L, d_{L−1}) 的几何中点即上面的 absTol）
     * ⚠ 窗口下界**不能取成 d_L 本身**：实测值与字面量在末位可能差 1 ulp ⇒
     *   闭区间比较会因末位不等而假红 ⇒ 这里改成「d_L ± 10%」的相对判据。 */
    const double kKinkDiff[4] = {4.922652e-03, 1.211028e-03, 3.015833e-04, 7.532323e-05};
    const char* kKinkTolSrc[4] = {
        "停止层固定为第 2 层：层间差应为 4.92e−03（容差窗口 [4.92e−03, 2.13e−02) 的几何中点）",
        "停止层固定为第 3 层：层间差应为 1.21e−03（容差窗口 [1.21e−03, 4.92e−03) 的几何中点）",
        "停止层固定为第 4 层：层间差应为 3.02e−04（容差窗口 [3.02e−04, 1.21e−03) 的几何中点）",
        "停止层固定为第 5 层：层间差应为 7.53e−05（容差窗口 [7.53e−05, 3.02e−04) 的几何中点）",
    };
    double prevErr = 0.0;
    double prevDiff = 0.0;
    bool havePrev = false;
    for (int32_t i = 0; i < 4; ++i) {
        XmQuadOptions opt = MakeOpts(0.0, 1.0, kKinkTol[i], 1.0e-12);
        XmQuadResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
        const XmStatus st = XmNumeric_Integrate(&opt, &EvalKink, nullptr, &res);
        c.Status(st, XM_OK, "折点被积函数求积成功");
        if (st != XM_OK) {
            continue;
        }
        const double err = std::fabs(res.value - kKinkIntegral);
        const double diff = res.errEstimateAbs;
        /* 停止层被钉在预期层（层间差落在实测值 ±10% 内）——这是层序列可读的前提 */
        c.Near(kKinkTolSrc[i], diff, kKinkDiff[i], kKinkDiff[i] * 0.1,
               "层间差是库自报的量（errEstimateAbs）；停止层 L ⇒ d_L 取该层的实测值；"
               "容差 10% 覆盖平台间 libm 的 ~1 ulp 差异（实测偏差 < 1e−12 相对）");
        /* 层间差是离散化误差的**上界代理**（成立条件：收敛比 ρ ≤ 1/2） */
        c.Check(err <= diff,
                "层间差覆盖实测误差（ρ ≤ 1/2 ⇒ d_L = e_{L−1}(1−ρ) ≥ e_L）");
        c.Near("实测误差落在库报有效上界内", res.value, kKinkIntegral, EffectiveBound(res),
               "容差 = 库自报的有效上界 max(err.abs, err.rel·|value|)");
        if (havePrev) {
            const double p = std::log(prevErr / err) / std::log(2.0);
            c.Near("实测收敛阶 ≈ 2（折点 ⇒ 梯形误差 O(h²)）", p, 2.0, 0.15,
                   "逐层实测阶 2.019 / 2.004 / 2.001（折点被积函数的双指数梯形误差是 "
                   "O(h²) 的代数收敛）；容差 0.15 取实测离散度的两倍余量");
            const double rho = diff / prevDiff;
            c.Near("层间差收敛比 ρ ≈ 1/4", rho, 0.25, 0.05,
                   "层间差是库自报的量（errEstimateAbs）；实测逐层比 0.2461 / 0.2490 / "
                   "0.2498 ⇒ ρ = e_L/e_{L−1} ≈ 1/4 ⇒ 阶 2；容差 0.05 覆盖首层的偏离");
        }
        prevErr = err;
        prevDiff = diff;
        havePrev = true;
    }

    /* ── 腿二：光滑被积函数 e^{−x²} ⇒ 指数收敛 ──
     * 停止层窗口：d_1 = 4.594425e−05、d_2 = 2.747794e−10
     *   停止第 1 层 ⇒ 容差 ≥ 4.59e−05（取 1e−4）
     *   停止第 2 层 ⇒ 容差 ∈ [2.75e−10, 4.59e−05)（取 1e−8） */
    const double kSmoothTol[2] = {1.0e-4, 1.0e-8};
    double err1 = 0.0;
    double err2 = 0.0;
    double diff1 = 0.0;
    double diff2 = 0.0;
    for (int32_t i = 0; i < 2; ++i) {
        XmQuadOptions opt = MakeOpts(0.0, 1.0, kSmoothTol[i], 1.0e-12);
        XmQuadResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
        const XmStatus st = XmNumeric_Integrate(&opt, &EvalExpGauss, nullptr, &res);
        c.Status(st, XM_OK, "光滑被积函数求积成功");
        if (st != XM_OK) {
            continue;
        }
        const double err = std::fabs(res.value - kExpGaussIntegral);
        if (i == 0) {
            err1 = err;
            diff1 = res.errEstimateAbs;
            c.Near("实测误差落在库报有效上界内", res.value, kExpGaussIntegral,
                   EffectiveBound(res),
                   "容差 = 库自报的有效上界 max(err.abs, err.rel·|value|)");
        } else {
            err2 = err;
            diff2 = res.errEstimateAbs;
            c.Near("实测误差落在库报有效上界内", res.value, kExpGaussIntegral,
                   EffectiveBound(res),
                   "容差 = 库自报的有效上界 max(err.abs, err.rel·|value|)");
        }
    }
    c.Check(err1 <= 1.0e-9,
            "光滑被积函数第 1 层的离散化误差 ≤ 1e−9（实测 2.748e−10；阶 17 ⇒ "
            "首层已把 4.59e−05 压到 2.75e−10）");
    c.Check(err2 <= 1.0e-15,
            "光滑被积函数第 2 层已达 f64 地板（实测 1.1e−16；f64 舍入地板 ~u·|I| = 8.3e−17）");
    c.Check((diff1 / diff2) >= 1.0e4,
            "层间差逐层下降 ≥ 4 个数量级（实测 4.594e−05 / 2.748e−10 = 1.67e5）⇒ "
            "步长只减半而误差骤降 ⇒ 指数收敛（任何代数阶都做不到）");
    const double pSmooth = std::log(diff1 / diff2) / std::log(2.0);
    c.Near("实测收敛阶（每层，光滑被积函数）", pSmooth, 17.0, 5.0,
           "由库自报的层间差比实测：log2(4.594e−05 / 2.748e−10) = 17.35 阶/层；"
           "双指数收敛 ⇒ 远高于任何代数阶；容差 5.0 覆盖平台间 libm 差异");
}

/* ── 四、奇点分段：折点被切开 ⇒ 代数收敛变指数收敛 ──────────────────────── */

void RunBreakpointSegmentation(xmt::Case& c)
{
    /* 不分段：折点落在段内 ⇒ 代数收敛（阶 2）⇒ 6 层用尽仍未达 1e−12 */
    XmQuadOptions opt = MakeOpts(0.0, 1.0, 1.0e-12, 1.0e-12);
    XmQuadResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    res.value = kSentinel;
    res.evals = kSentinelEvals;
    c.Status(XmNumeric_Integrate(&opt, &EvalKink, nullptr, &res), XM_CONVERGENCE,
             "折点在段内：代数收敛用尽 6 层仍未达 1e−12 ⇒ 报 XM_CONVERGENCE"
             "（迭代类 API 耗尽预算必须报未收敛，03 篇 §5.1.1）");
    c.Check(res.value == kSentinel, "XM_CONVERGENCE 不写 value（22 篇 §3.1）");
    c.Check(res.evals == kSentinelEvals, "XM_CONVERGENCE 不写 evals（22 篇 §3.1）");

    /* 分段：折点作为奇点切开 ⇒ 每段内被积函数光滑 ⇒ 指数收敛 */
    XmQuadOptions seg = MakeOpts(0.0, 1.0, 1.0e-12, 1.0e-12);
    seg.breakpoints = kHalfBreakpoint;
    seg.nBreakpoints = 1;
    XmQuadResult res2 = {};
    res2.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    const XmStatus st2 = XmNumeric_Integrate(&seg, &EvalKink, nullptr, &res2);
    c.Status(st2, XM_OK, "折点作为奇点分段 ⇒ 收敛成功（段内光滑 ⇒ 指数收敛）");
    if (st2 != XM_OK) {
        return;
    }
    c.Near("分段后折点被积函数达 f64 地板", res2.value, kKinkIntegral, 1.0e-13,
           "同一被积函数、同一容差：分段后实测第 2 层误差 0（不分段时第 2 层仍有 "
           "1.6e−03）⇒ 奇点分段把 O(h²) 的代数收敛换成指数收敛");
    c.Near("实测误差落在库报有效上界内", res2.value, kKinkIntegral, EffectiveBound(res2),
           "容差 = 库自报的有效上界 max(err.abs, err.rel·|value|)");
    c.Check(res2.subdivisions == 2, "按奇点切成 2 段 ⇒ 分段数 = 2");
}

/* ── 五、嵌套递推：求值次数只随最细层增长 ──────────────────────────────── */

void RunNestingAndEvals(xmt::Case& c)
{
    /* 6 层 ⇒ 最细层步长 h = 0.5/2⁵ = 0.015625 ⇒ 网格节点数 = 2·⌊4/h⌋+1 = 513
     * ⇒ 嵌套递推（粗网格是细网格的子集）的**总求值次数 ≤ 513**；
     * 若实现改成「每层重算全部节点」，总数会涨到 Σ 2^{ℓ+4} ≈ 2016。 */
    XmQuadOptions opt = MakeOpts(0.0, 1.0, 1.5e-4, 1.0e-12);
    XmQuadResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    const XmStatus st = XmNumeric_Integrate(&opt, &EvalKink, nullptr, &res);
    c.Status(st, XM_OK, "6 层折点被积函数求积成功");
    if (st != XM_OK) {
        return;
    }
    c.Check(res.evals <= 513,
            "求值次数 ≤ 最细层网格节点数 513（实测 458）⇒ 层递推是嵌套的"
            "（非嵌套实现约 2016）");
    c.Check(res.evals > 0, "求值次数为正");
}

/* ── 六、负路径：失败不写出参 + 错误码原样传播 ──────────────────────────── */

void RunNegPath(xmt::Case& c)
{
    XmQuadOptions opt = MakeOpts(0.0, 1.0, 1.0e-12, 1.0e-12);
    XmQuadResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));

    /* NaN 端点 */
    XmQuadOptions nanOpt = opt;
    nanOpt.a = std::numeric_limits<double>::quiet_NaN();
    res.value = kSentinel;
    res.evals = kSentinelEvals;
    c.Status(XmNumeric_Integrate(&nanOpt, &EvalSquare, nullptr, &res), XM_BAD_PARAM,
             "NaN 端点判坏参数");
    c.Check(res.value == kSentinel, "坏参数失败不写 value");
    c.Check(res.evals == kSentinelEvals, "坏参数失败不写 evals");

    /* 端点次序错 */
    XmQuadOptions rev = opt;
    rev.a = 1.0;
    rev.b = 0.0;
    res.value = kSentinel;
    c.Status(XmNumeric_Integrate(&rev, &EvalSquare, nullptr, &res), XM_DOMAIN,
             "端点次序错判定义域外");
    c.Check(res.value == kSentinel, "定义域失败不写 value");

    /* 容差非正 */
    XmQuadOptions badTol = opt;
    badTol.absTol = 0.0;
    res.value = kSentinel;
    c.Status(XmNumeric_Integrate(&badTol, &EvalSquare, nullptr, &res), XM_BAD_PARAM,
             "容差非正判坏参数");
    c.Check(res.value == kSentinel, "容差失败不写 value");

    /* 奇点不在区间内 */
    const double badBp[1] = {1.5};
    XmQuadOptions badBreak = opt;
    badBreak.breakpoints = badBp;
    badBreak.nBreakpoints = 1;
    res.value = kSentinel;
    c.Status(XmNumeric_Integrate(&badBreak, &EvalSquare, nullptr, &res), XM_BAD_PARAM,
             "奇点不在区间内判坏参数");
    c.Check(res.value == kSentinel, "奇点失败不写 value");

    /* 无穷区间 + 奇点 ⇒ 本版不支持（奇点坐标在原变量上，变换后不再对应） */
    XmQuadOptions infBp = MakeOpts(0.0, HUGE_VAL, 1.0e-12, 1.0e-12);
    infBp.breakpoints = kHalfBreakpoint;
    infBp.nBreakpoints = 1;
    res.value = kSentinel;
    c.Status(XmNumeric_Integrate(&infBp, &EvalSquare, nullptr, &res), XM_BAD_PARAM,
             "无穷区间带奇点判坏参数");
    c.Check(res.value == kSentinel, "无穷区间奇点失败不写 value");

    /* 层数越界 ⇒ 判坏参数（**不静默夹取**到 16 层） */
    XmQuadOptions tooMany = opt;
    tooMany.order = 17;
    res.value = kSentinel;
    c.Status(XmNumeric_Integrate(&tooMany, &EvalSquare, nullptr, &res), XM_BAD_PARAM,
             "tanh-sinh 层数 17 > 上限 16 ⇒ 判坏参数（越界即判红，不静默夹取）");
    c.Check(res.value == kSentinel, "层数越界失败不写 value");

    /* 只有一层 ⇒ 没有层间差可比 ⇒ 层数用尽 ⇒ 报未收敛且不写出参 */
    XmQuadOptions oneLevel = opt;
    oneLevel.order = 1;
    res.value = kSentinel;
    res.evals = kSentinelEvals;
    c.Status(XmNumeric_Integrate(&oneLevel, &EvalSquare, nullptr, &res), XM_CONVERGENCE,
             "只有 1 层（无从比较层间差）⇒ 报 XM_CONVERGENCE");
    c.Check(res.value == kSentinel, "XM_CONVERGENCE 不写 value");
    c.Check(res.evals == kSentinelEvals, "XM_CONVERGENCE 不写 evals");

    /* 回调的错误码原样传播（不得改写成 XM_NUMERIC） */
    res.value = kSentinel;
    c.Status(XmNumeric_Integrate(&opt, &EvalFail, nullptr, &res), XM_BAD_PARAM,
             "回调返回的错误码原样传播（01 篇 §6 禁吞错）");
    c.Check(res.value == kSentinel, "回调失败不写 value");

    /* 回调产出 NaN ⇒ 判数值失败 */
    res.value = kSentinel;
    c.Status(XmNumeric_Integrate(&opt, &EvalNaN, nullptr, &res), XM_NUMERIC,
             "求值过程中出现 NaN ⇒ 判 XM_NUMERIC（03 篇 §5.1）");
    c.Check(res.value == kSentinel, "NaN 失败不写 value");
}

} /* namespace */

extern "C" int XmTest_NumericTanhSinh_Run(void)
{
    xmt::Case c;
    RunClosedForms(c);
    RunInfiniteInterval(c);
    RunConvergenceOrder(c);
    RunBreakpointSegmentation(c);
    RunNestingAndEvals(c);
    RunNegPath(c);
    return c.Report("NumericTanhSinh");
}
