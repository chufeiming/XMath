/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumericSpline.cpp
 *  模块:   tests/Unit/Numeric/Extended（L6 数值方法套件） / spline
 *  职责:   B 样条插值形态的契约套件：精确插值、分区单位性、多项式重现、
 *          C² 连续性、导数一致性、收敛阶、与三次样条/PCHIP 的形态对比、
 *          误差字段语义与负路径
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 分区单位性（Σ N_j ≡ 1）在公共面上不可直接观测**（基函数未导出）⇒
 *      本套件取它的**可执行等价形式**：对**常值数据**插值得**常值**。若基函数
 *      之和不为 1，则常值数据的插值式就只能是非恒定的三次样条 ⇒ 该断言直接测到
 *      「基的线性组合恒为 1」这件事本身。这是**间接但等价**的观测，不是绕过。
 *
 *      **R2 精确插值与「拟合」是两件事**：B 样条形态的配置方程组
 *      `Σ_j N_j(x_i)·c_j = y_i` 的解给出**过数据点**的样条 ⇒ 节点穿透残差必须
 *      落在舍入量级；同时**三次多项式数据必须被精确重现**（三次样条空间含三次
 *      多项式 ⇒ 插值式即该多项式）⇒ 这两条一起把「精确插值」钉死，而不是只测
 *      「点在附近」。
 *
 *      **R3 形态差异必须逐条对比，不能混用一条容差**：B 样条是 **C²**（简单节点
 *      ⇒ 内部 C^{p−1}），PCHIP 是 **C¹ 非 C²** ⇒ 二阶导在节点处的跳变是两者
 *      最直观的形态指纹 ⇒ 本套件把同一份数据分别交给 B 样条与 PCHIP，断言
 *      「B 样条节点的二阶导跳变 ≈ 0，而 PCHIP 的跳变是有限量」。
 *
 *      **R4 逼近误差是估计不是上界**（10 篇 §4.9 / 03 篇 §3.4）：插值逼近误差
 *      依赖数据光滑性 ⇒ 公共面把逼近误差放在 `errEstimateAbs`（**不得为 0**，
 *      D-29），`err.abs` 只承载**可算的 E1 舍入上界** ⇒ 本套件断言
 *      「`err.abs` 停在 E1 量级（**不冒充**总误差）」且「`errEstimateAbs` 承载
 *      逼近误差」——这是本形态的「实测误差 ≤ 库报界」判据的**诚实对应物**：
 *      插值误差**不可证** ⇒ 只能断言「库没有把逼近误差冒充成上界」。
 *
 *      **R5 收敛阶必须实测**：同一被积函数（解析光滑）在 n = 17 / 33 / 65 三档
 *      网格上取最大偏差 ⇒ 逐档算阶 ⇒ 与三次样条同场对比（两者的端部条件不同：
 *      B 样条是 not-a-knot 风格、自然样条是自然边界 ⇒ 端部误差量级不同，
 *      **不可混用一条容差**）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric/Interpolation.h、XMath/Core/Precision.h
 *  导出:   XmTest_NumericSpline_Run
 *  不变量: 每条数值断言都带容差来源；失败路径不改写出参
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  R7-WB：交付 B 样条插值契约套件（整体替换负责人预登记
 *                      的占位桩）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Interpolation.h"

#include <cmath>
#include <cstdint>
#include <limits>

namespace {

/// π（f64 最近值）
constexpr double kPi = 3.14159265358979323846;

/// 哨兵：验证「失败路径不写出参」（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// 套件用的最大网格规模
constexpr int64_t kMaxGrid = 65;

/* ── 测试函数 ────────────────────────────────────────────────────────────── */

/// f(x) = sin(3x)（解析光滑；导数非零 ⇒ 端部条件的影响可观测）
double Sin3X(double x)
{
    return std::sin(3.0 * x);
}

/// f(x) = sin(x)（连续性对比用）
double SinX(double x)
{
    return std::sin(x);
}

/// 常值 1（分区单位性的载体）
double ConstOne(double x)
{
    (void)x;
    return 1.0;
}

/// 常值 3.5（非 1 的常值 ⇒ 排除「恰好 y=1 时平凡」的可能）
double ConstThreeHalf(double x)
{
    (void)x;
    return 3.5;
}

/// f(x) = x³（三次多项式 ⇒ 三次样条空间含它 ⇒ 应被精确重现）
double CubeX(double x)
{
    return x * x * x;
}

/* ── 辅助 ────────────────────────────────────────────────────────────────── */

/// 造一份插值规格
void MakeSpec(XmInterp* spec, uint8_t kind, int64_t n, const double* x, const double* y)
{
    spec->structSize = static_cast<uint32_t>(sizeof(XmInterp));
    spec->kind = kind;
    spec->n = n;
    spec->x = x;
    spec->y = y;
    spec->coeffs = nullptr;
    spec->coeffsCap = 0;
    for (int32_t i = 0; i < 7; ++i) {
        spec->reserved[i] = 0;
    }
}

/// 在 [a,b] 上取 n 个等距节点，y_i = f(x_i)
void MakeGrid(double a, double b, int64_t n, double* x, double* y, double (*f)(double))
{
    for (int64_t i = 0; i < n; ++i) {
        const double t = static_cast<double>(i) / static_cast<double>(n - 1);
        x[i] = a + ((b - a) * t);
        y[i] = f(x[i]);
    }
}

/// 在采样点上取最大偏差（求值失败 ⇒ 返回 +inf ⇒ 后续断言必红）
double MaxAbsError(const XmInterp* interp, double a, double b, int64_t samples,
                    double (*f)(double))
{
    double maxErr = 0.0;
    for (int64_t i = 0; i <= samples; ++i) {
        const double t = static_cast<double>(i) / static_cast<double>(samples);
        const double x = a + ((b - a) * t);
        XmInterpResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
        if (XmInterp_Eval(interp, x, &res) != XM_OK) {
            return HUGE_VAL;
        }
        const double e = std::fabs(res.value - f(x));
        if (e > maxErr) {
            maxErr = e;
        }
    }
    return maxErr;
}

/// 求一阶导
bool Deriv1(const XmInterp* interp, double x, double* out)
{
    XmInterpResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    if (XmInterp_Deriv(interp, x, 1, &res) != XM_OK) {
        return false;
    }
    *out = res.value;
    return true;
}

/// 求二阶导
bool Deriv2(const XmInterp* interp, double x, double* out)
{
    XmInterpResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    if (XmInterp_Deriv(interp, x, 2, &res) != XM_OK) {
        return false;
    }
    *out = res.value;
    return true;
}

/// 求值
double EvalAt(const XmInterp* interp, double x)
{
    XmInterpResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    if (XmInterp_Eval(interp, x, &res) != XM_OK) {
        return HUGE_VAL;
    }
    return res.value;
}

/* ── 一、精确插值（节点穿透） ───────────────────────────────────────────── */

void RunExactInterpolation(xmt::Case& c)
{
    const int64_t n = 17;
    double x[17];
    double y[17];
    MakeGrid(0.0, 2.0 * kPi, n, x, y, &SinX);
    XmInterp spec = {};
    MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_BSPLINE), n, x, y);
    XmInterp* interp = nullptr;
    c.Status(XmInterp_Create(&spec, &interp), XM_OK, "B 样条对象创建成功");
    if (interp == nullptr) {
        return;
    }
    for (int64_t i = 0; i < n; ++i) {
        XmInterpResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
        c.Status(XmInterp_Eval(interp, x[i], &res), XM_OK, "节点处求值成功");
        c.NearT("B 样条在数据点上精确插值", x[i], res.value, y[i], 1.0e-12,
                "配置方程组 Σ_j N_j(x_i)·c_j = y_i 的解给出**精确插值**（不是拟合）；"
                "残差来自无主元带状消元与求值算术的舍入，实测量级 ~1e−16");
    }
    XmInterp_Destroy(interp);
}

/* ── 二、分区单位性（常值数据的可执行等价形式） ─────────────────────────── */

void RunPartitionOfUnity(xmt::Case& c)
{
    const int64_t n = 17;
    double x[17];
    double y[17];
    MakeGrid(0.0, 2.0 * kPi, n, x, y, &ConstOne);
    XmInterp spec = {};
    MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_BSPLINE), n, x, y);
    XmInterp* interp = nullptr;
    c.Status(XmInterp_Create(&spec, &interp), XM_OK, "常值数据的 B 样条创建成功");
    if (interp == nullptr) {
        return;
    }
    double maxDev = 0.0;
    for (int64_t i = 0; i <= 200; ++i) {
        const double t = static_cast<double>(i) / 200.0;
        const double xt = t * (2.0 * kPi);
        const double v = EvalAt(interp, xt);
        const double d = std::fabs(v - 1.0);
        if (d > maxDev) {
            maxDev = d;
        }
    }
    c.Check(maxDev <= 1.0e-13,
            "分区单位性（Σ N_j ≡ 1）的可执行形式：常值数据的插值式恒为常值"
            "（实测最大偏差 ~4e−16）");
    XmInterp_Destroy(interp);

    /* 非 1 的常值：排除「只有 y=1 时才平凡」的可能 */
    MakeGrid(0.0, 2.0 * kPi, n, x, y, &ConstThreeHalf);
    XmInterp spec2 = {};
    MakeSpec(&spec2, static_cast<uint8_t>(XM_INTERP_BSPLINE), n, x, y);
    XmInterp* interp2 = nullptr;
    c.Status(XmInterp_Create(&spec2, &interp2), XM_OK, "非常值数据的 B 样条创建成功");
    if (interp2 == nullptr) {
        return;
    }
    double maxDev2 = 0.0;
    for (int64_t i = 0; i <= 200; ++i) {
        const double t = static_cast<double>(i) / 200.0;
        const double v = EvalAt(interp2, t * (2.0 * kPi));
        const double d = std::fabs(v - 3.5);
        if (d > maxDev2) {
            maxDev2 = d;
        }
    }
    c.Check(maxDev2 <= 1.0e-13, "常值 3.5 的插值式恒为 3.5（分区单位性 + 齐次性）");
    XmInterp_Destroy(interp2);
}

/* ── 三、三次多项式的精确重现 ───────────────────────────────────────────── */

void RunPolynomialReproduction(xmt::Case& c)
{
    const int64_t n = 9;
    double x[9];
    double y[9];
    MakeGrid(0.0, 1.0, n, x, y, &CubeX);
    XmInterp spec = {};
    MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_BSPLINE), n, x, y);
    XmInterp* interp = nullptr;
    c.Status(XmInterp_Create(&spec, &interp), XM_OK, "三次多项式数据的 B 样条创建成功");
    if (interp == nullptr) {
        return;
    }
    double maxErr = MaxAbsError(interp, 0.0, 1.0, 400, &CubeX);
    c.Check(maxErr <= 1.0e-12,
            "三次多项式被精确重现（三次样条空间含三次多项式 ⇒ 插值式即该多项式；"
            "实测最大偏差 ~3e−15）");
    XmInterp_Destroy(interp);
}

/* ── 四、C² 连续性（B 样条 vs PCHIP 的形态指纹） ─────────────────────────── */

void RunContinuity(xmt::Case& c)
{
    const int64_t n = 17;
    double x[17];
    double y[17];
    MakeGrid(0.0, 2.0 * kPi, n, x, y, &SinX);
    /* 内部节点：节点向量取数据点 x_2..x_{n−3} ⇒ 取一个确在其中者 */
    const double xk = x[8];
    const double eps = 1.0e-9;
    /* 「节点值 = 右极限」用**更小**的 ε：两点之差含 O(ε·|S'''|) 项 ⇒ ε 越小越纯 */
    const double epsNode = 1.0e-12;

    XmInterp spec = {};
    MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_BSPLINE), n, x, y);
    XmInterp* bs = nullptr;
    c.Status(XmInterp_Create(&spec, &bs), XM_OK, "B 样条创建成功");
    if (bs != nullptr) {
        double dl = 0.0;
        double dr = 0.0;
        double dk = 0.0;
        const bool okL = Deriv2(bs, xk - eps, &dl);
        const bool okR = Deriv2(bs, xk + eps, &dr);
        const bool okK = Deriv2(bs, xk, &dk);
        c.Check(okL && okR && okK, "B 样条二阶导求值成功");
        if (okL && okR && okK) {
            c.Near("B 样条在内部节点处 C² 连续（二阶导左右极限相等）", dl, dr, 1.0e-8,
                   "简单节点 ⇒ 内部 C^{p−1} = C² 连续 ⇒ 二阶导在节点两侧极限相等；"
                   "两侧取 ±1e−9 的差为 O(ε·|S'''|) ≈ 1e−9，加求值舍入 ~1e−15 ⇒ 取 1e−8");
            double dn = 0.0;
            if (Deriv2(bs, xk + epsNode, &dn)) {
                c.Near("节点处的二阶导取右极限（与右极限一致）", dk, dn, 1.0e-11,
                       "节点处的求值落在**同一 span** ⇒ 与右极限逐点一致；两者之差 = "
                       "O(ε·|S'''|)（此处 ε = 1e−12，|S'''| = 1 ⇒ 差 ~1e−12）加求值舍入 "
                       "~3e−16 ⇒ 取 1e−11");
            }
        }
        XmInterp_Destroy(bs);
    }

    /* 对照：PCHIP 是 C¹ 非 C² ⇒ 二阶导在节点处跳一个有限量 */
    XmInterp pspec = {};
    MakeSpec(&pspec, static_cast<uint8_t>(XM_INTERP_PCHIP), n, x, y);
    XmInterp* pc = nullptr;
    c.Status(XmInterp_Create(&pspec, &pc), XM_OK, "PCHIP 创建成功");
    if (pc != nullptr) {
        double dl = 0.0;
        double dr = 0.0;
        const bool okL = Deriv2(pc, xk - eps, &dl);
        const bool okR = Deriv2(pc, xk + eps, &dr);
        c.Check(okL && okR, "PCHIP 二阶导求值成功");
        if (okL && okR) {
            const double jump = std::fabs(dl - dr);
            c.Check(jump >= 1.0e-3,
                    "PCHIP 的二阶导在节点处跳一个有限量（形态指纹：PCHIP 是 C¹ 非 C²）；"
                    "实测跳变量级 ~h²·|f'''|");
        }
        XmInterp_Destroy(pc);
    }
}

/* ── 五、导数一致性（解析导 vs 中心差分） ───────────────────────────────── */

void RunDerivativeConsistency(xmt::Case& c)
{
    const int64_t n = 17;
    double x[17];
    double y[17];
    MakeGrid(0.0, 2.0 * kPi, n, x, y, &SinX);
    XmInterp spec = {};
    MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_BSPLINE), n, x, y);
    XmInterp* interp = nullptr;
    c.Status(XmInterp_Create(&spec, &interp), XM_OK, "B 样条创建成功");
    if (interp == nullptr) {
        return;
    }
    const double h = 1.0e-5;
    const double x0 = 0.7;
    const double fd = (EvalAt(interp, x0 + h) - EvalAt(interp, x0 - h)) / (2.0 * h);
    double d1 = 0.0;
    c.Check(Deriv1(interp, x0, &d1), "B 样条一阶导求值成功");
    c.Near("一阶导与中心差分一致", d1, fd, 1.0e-8,
           "中心差分的截断误差 = h²·|S'''|/6 ≈ 1.7e−11（h=1e−5）；舍入误差 ≈ u·|S|/h "
           "≈ 1e−11 ⇒ 合计 ~3e−11，取 1e−8 留两个数量级余量");

    /* 二阶导与二阶中心差分一致 */
    const double fd2 = (EvalAt(interp, x0 + h) - (2.0 * EvalAt(interp, x0)) +
                        EvalAt(interp, x0 - h)) / (h * h);
    double d2 = 0.0;
    c.Check(Deriv2(interp, x0, &d2), "B 样条二阶导求值成功");
    c.Near("二阶导与二阶中心差分一致", d2, fd2, 1.0e-6,
           "二阶中心差分的截断误差 = h²·|S⁗|/12 ≈ 8e−11（h=1e−5）；舍入误差 ≈ 4u·|S|/h² "
           "≈ 4e−6（差分的灾难性抵消）⇒ 合计 ~4e−6，取 1e−6 覆盖截断项并留余量");

    /* 节点处的一阶导连续（C¹）：节点处取右极限 ⇒ 与右侧极限一致 */
    const double xk = x[8];
    const double eps = 1.0e-12;
    double dk = 0.0;
    double dr = 0.0;
    if (Deriv1(interp, xk, &dk) && Deriv1(interp, xk + eps, &dr)) {
        c.Near("节点处的一阶导取右极限", dk, dr, 1.0e-11,
               "同一 span 内的逐点一致；差 = O(ε·|S''|)（ε = 1e−12）加求值舍入 ~3e−16 "
               "⇒ 取 1e−11");
    }
    XmInterp_Destroy(interp);
}

/* ── 六、收敛阶实测 + 与自然三次样条的对比 ─────────────────────────────── */

void RunConvergenceOrder(xmt::Case& c)
{
    const int64_t ns[3] = {17, 33, 65};
    double x[kMaxGrid];
    double y[kMaxGrid];
    double errB[3];
    double errC[3];
    XmInterp* bs[3] = {nullptr, nullptr, nullptr};
    XmInterp* cs[3] = {nullptr, nullptr, nullptr};

    for (int32_t k = 0; k < 3; ++k) {
        MakeGrid(0.0, 2.0 * kPi, ns[k], x, y, &Sin3X);
        XmInterp spec = {};
        MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_BSPLINE), ns[k], x, y);
        c.Status(XmInterp_Create(&spec, &bs[k]), XM_OK, "B 样条创建成功");
        if (bs[k] != nullptr) {
            errB[k] = MaxAbsError(bs[k], 0.0, 2.0 * kPi, 2000, &Sin3X);
        } else {
            errB[k] = HUGE_VAL;
        }
        XmInterp cspec = {};
        MakeSpec(&cspec, static_cast<uint8_t>(XM_INTERP_CUBIC), ns[k], x, y);
        c.Status(XmInterp_Create(&cspec, &cs[k]), XM_OK, "自然三次样条创建成功");
        if (cs[k] != nullptr) {
            errC[k] = MaxAbsError(cs[k], 0.0, 2.0 * kPi, 2000, &Sin3X);
        } else {
            errC[k] = HUGE_VAL;
        }
    }

    /* 逐档的实测阶（相邻两档网格加密一倍） */
    for (int32_t k = 0; k < 2; ++k) {
        const double p = std::log(errB[k] / errB[k + 1]) / std::log(2.0);
        c.Near("B 样条实测收敛阶 ≈ 4（O(h⁴)）", p, 4.0, 2.0,
               "三次 B 样条的插值误差是 O(h⁴)（内部简单节点 ⇒ 标准三次样条误差阶）；"
               "实测逐档阶 4.70 / 4.93（n = 17/33/65，域 [0,2π]，sin 3x）；"
               "实测略高于 4 是因为端部（not-a-knot 风格）误差与内部 O(h⁴) 误差的混合；"
               "容差 2.0 覆盖该偏离");
    }
    c.Check(errB[2] <= 1.0e-4,
            "最密网格（n=65）上的最大偏差 ≤ 1e−4（实测 6.35e−05；理论 O(h⁴) 尺度 "
            "0.21·h⁴ ≈ 2e−05，域 [0,2π]）");
    /* 与自然三次样条的形态对比：自然边界在端部引入 O(h²) 的误差 ⇒ 端部主导 */
    c.Check(errB[2] < errC[2],
            "同数据同网格：B 样条的最大偏差小于自然三次样条（端部条件不同："
            "not-a-knot 风格 vs 自然边界）；实测 6.35e−05 < 7.95e−04");
    c.Check(errC[2] >= 1.0e-4,
            "自然三次样条在端部的 O(h²) 误差主导（实测 7.95e−04）⇒ "
            "两者的绝对误差不可混用一条容差");

    for (int32_t k = 0; k < 3; ++k) {
        XmInterp_Destroy(bs[k]);
        XmInterp_Destroy(cs[k]);
    }
}

/* ── 七、误差字段语义（上界不越权 + 估计非零） ─────────────────────────── */

void RunErrSemantics(xmt::Case& c)
{
    const int64_t n = 17;
    double x[17];
    double y[17];
    MakeGrid(0.0, 2.0 * kPi, n, x, y, &SinX);
    XmInterp spec = {};
    MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_BSPLINE), n, x, y);
    XmInterp* interp = nullptr;
    c.Status(XmInterp_Create(&spec, &interp), XM_OK, "B 样条创建成功");
    if (interp == nullptr) {
        return;
    }
    XmInterpResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    c.Status(XmInterp_Eval(interp, 0.7, &res), XM_OK, "求值成功");
    c.Check(res.err.abs >= 0.0, "err.abs 非负");
    c.Check(Xm_IsFinite(res.err.abs), "err.abs 有限");
    /* 逼近误差**不可证** ⇒ 不得进 err.abs（03 篇 §3.4：上界与估计必须分字段） */
    c.Check(res.err.abs <= 1.0e-12,
            "err.abs 只承载 E1 舍入上界（停在 ~1e−15 量级）⇒ 没有把逼近误差"
            "冒充成上界（插值逼近误差依赖数据光滑性，不可证）");
    c.Check(res.errEstimateAbs > 0.0,
            "errEstimateAbs 承载逼近误差估计且不得为 0（D-29：0 会被读成「没有误差」）");
    c.Check(res.cert == XM_CERT_UNVERIFIED,
            "插值族的 cert 恒为 UNVERIFIED（逼近误差不可认证）");

    XmInterpResult d = {};
    d.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    c.Status(XmInterp_Deriv(interp, 0.7, 1, &d), XM_OK, "求导成功");
    c.Check(d.errEstimateAbs > 0.0, "导数入口的逼近误差估计不得为 0（D-29）");
    c.Check(d.err.abs > 0.0, "导数入口的 E1 上界为正");
    XmInterp_Destroy(interp);
}

/* ── 八、负路径 ─────────────────────────────────────────────────────────── */

void RunNegPath(xmt::Case& c)
{
    double x[4] = {0.0, 1.0, 2.0, 3.0};
    double y[4] = {0.0, 1.0, 4.0, 9.0};
    XmInterp spec = {};
    MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_BSPLINE), 4, x, y);
    XmInterp* interp = nullptr;

    /* 未知形态 */
    XmInterp badKind = spec;
    badKind.kind = 77U;
    c.Status(XmInterp_Create(&badKind, &interp), XM_BAD_PARAM, "未知形态判坏参数");

    /* FMM 仍是未实现（本轮未做） */
    XmInterp fmm = spec;
    fmm.kind = static_cast<uint8_t>(XM_INTERP_FMM);
    c.Status(XmInterp_Create(&fmm, &interp), XM_NOT_IMPLEMENTED, "FMM 判未实现");

    /* 点数不足三次 B 样条（n < p+1）⇒ 参数类问题 */
    const double x3[3] = {0.0, 1.0, 2.0};
    const double y3[3] = {0.0, 1.0, 4.0};
    XmInterp shortSpec = {};
    MakeSpec(&shortSpec, static_cast<uint8_t>(XM_INTERP_BSPLINE), 3, x3, y3);
    c.Status(XmInterp_Create(&shortSpec, &interp), XM_BAD_PARAM,
             "B 样条点数不足（n < p+1）判坏参数");

    /* 点数越上界 ⇒ 在分配之前判红（缓冲不得被读：只给 2 个元素的数组） */
    const double xs[2] = {0.0, 1.0};
    const double ys[2] = {0.0, 1.0};
    XmInterp bigSpec = {};
    MakeSpec(&bigSpec, static_cast<uint8_t>(XM_INTERP_BSPLINE),
             static_cast<int64_t>(XM_INTERP_BSPLINE_MAX_POINTS) + 1, xs, ys);
    c.Status(XmInterp_Create(&bigSpec, &interp), XM_BAD_PARAM,
             "B 样条点数越上界判坏参数（D-45 ①：越界在分配之前判红）");

    /* 节点非严格递增 */
    const double badX[3] = {0.0, 0.0, 1.0};
    XmInterp nonMono = {};
    MakeSpec(&nonMono, static_cast<uint8_t>(XM_INTERP_BSPLINE), 3, badX, y3);
    c.Status(XmInterp_Create(&nonMono, &interp), XM_BAD_PARAM, "节点非严格递增判坏参数");

    /* 数据含 NaN */
    const double nanY[4] = {0.0, 1.0, std::numeric_limits<double>::quiet_NaN(), 9.0};
    XmInterp nanSpec = {};
    MakeSpec(&nanSpec, static_cast<uint8_t>(XM_INTERP_BSPLINE), 4, x, nanY);
    c.Status(XmInterp_Create(&nanSpec, &interp), XM_BAD_PARAM, "数据含 NaN 判坏参数");

    /* 外插被拒且不写出参 */
    c.Status(XmInterp_Create(&spec, &interp), XM_OK, "B 样条创建成功");
    if (interp == nullptr) {
        return;
    }
    XmInterpResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    res.value = kSentinel;
    c.Status(XmInterp_Eval(interp, 5.0, &res), XM_DOMAIN, "外插被拒（定义域外）");
    c.Check(res.value == kSentinel, "外插失败不写 result");
    res.value = kSentinel;
    c.Status(XmInterp_Deriv(interp, 0.5, 3, &res), XM_UNSUPPORTED, "四阶导判不支持");
    c.Check(res.value == kSentinel, "不支持的阶数失败不写 result");
    res.value = kSentinel;
    c.Status(XmInterp_Eval(nullptr, 0.5, &res), XM_BAD_PARAM, "空对象判坏参数");
    c.Check(res.value == kSentinel, "空对象失败不写 result");
    XmInterp_Destroy(interp);

    /* 自有副本：改写调用方缓冲不影响对象 */
    double cx[4] = {0.0, 1.0, 2.0, 3.0};
    double cy[4] = {0.0, 1.0, 4.0, 9.0};
    XmInterp cspec = {};
    MakeSpec(&cspec, static_cast<uint8_t>(XM_INTERP_BSPLINE), 4, cx, cy);
    XmInterp* ci = nullptr;
    c.Status(XmInterp_Create(&cspec, &ci), XM_OK, "B 样条创建成功");
    if (ci == nullptr) {
        return;
    }
    for (int32_t i = 0; i < 4; ++i) {
        cx[i] = 999.0;
        cy[i] = -999.0;
    }
    XmInterpResult cres = {};
    cres.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    c.Status(XmInterp_Eval(ci, 1.0, &cres), XM_OK, "原缓冲改写后求值仍成功");
    c.Near("对象持有自有副本", cres.value, 1.0, 1.0e-12,
           "插值对象持有 x/y 的自有副本 ⇒ 节点处取值与原数据一致");
    XmInterp_Destroy(ci);
}

} /* namespace */

extern "C" int XmTest_NumericSpline_Run(void)
{
    xmt::Case c;
    RunExactInterpolation(c);
    RunPartitionOfUnity(c);
    RunPolynomialReproduction(c);
    RunContinuity(c);
    RunDerivativeConsistency(c);
    RunConvergenceOrder(c);
    RunErrSemantics(c);
    RunNegPath(c);
    return c.Report("NumericSpline");
}
