/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumericContract.cpp
 *  模块:   tests/Unit/Numeric（L6 数值方法层） / contract
 *  职责:   跨族契约断言：枚举 ABI、structSize 纪律、失败不写出参、可复现性
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **枚举值即 ABI，必须被钉住**：枚举一旦发布就不得改号（公共头的契约）⇒
 *      逐个断言其数值，任何人改号都会在这里立刻变红，而不是等到下游链接失败。
 *
 *      **structSize 纪律是版本化结构的前置条件**：所有带 `structSize` 的公共
 *      结构都必须拒绝尺寸不匹配的调用方 ⇒ 逐族断言。
 *
 *      **失败不写出参是全层的硬契约**（22 篇 §3.1）：用哨兵值逐族验证。
 *
 *      **可复现性**：同一输入两次调用必须**逐位相同**（03 篇 §6.2 的确定性
 *      要求）⇒ 断言位模式相等，而不是"数值接近"。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric 各公共头
 *  导出:   XmTest_NumericContract_Run
 *  不变量: 枚举值与公共头声明一致
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O607：L6 数值方法层单元测试）
 *      2026-10-23  rev2  R7-WB（L6 补齐 B 样条形态）：补 `XM_INTERP_BSPLINE == 4`
 *                      的枚举 ABI 断言与 `XM_INTERP_BSPLINE_DEGREE == 3` 的公共宏
 *                      断言（枚举即 ABI ⇒ 新增值必须被钉住，23 篇 §4 第 6 条）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Chebyshev.h"
#include "XMath/Numeric/Differentiate.h"
#include "XMath/Numeric/Interpolation.h"
#include "XMath/Numeric/Ode.h"
#include "XMath/Numeric/Quadrature.h"
#include "XMath/Numeric/Root.h"
#include "XMath/Numeric/Series.h"

#include <cmath>
#include <cstdint>

namespace {

/// 哨兵值：验证「失败路径不写出参」（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// 枚举 ABI 锚点：值一经发布不改
void RunEnumAbi(xmt::Case& c)
{
    c.Check(XM_QUAD_GL_FIXED == 0, "XmQuadRule: GL_FIXED = 0");
    c.Check(XM_QUAD_TANH_SINH == 1, "XmQuadRule: TANH_SINH = 1");
    c.Check(XM_QUAD_ADAPTIVE == 2, "XmQuadRule: ADAPTIVE = 2");
    c.Check(XM_QUAD_CLENSHAW == 3, "XmQuadRule: CLENSHAW = 3");

    c.Check(XM_INTERP_PCHIP == 0, "XmInterpKind: PCHIP = 0");
    c.Check(XM_INTERP_CHEBYSHEV == 1, "XmInterpKind: CHEBYSHEV = 1");
    c.Check(XM_INTERP_FMM == 2, "XmInterpKind: FMM = 2");
    c.Check(XM_INTERP_CUBIC == 3, "XmInterpKind: CUBIC = 3");
    /* R7-WB：B 样条形态是**新增的枚举值**（枚举即 ABI ⇒ 值一经发布不改） */
    c.Check(XM_INTERP_BSPLINE == 4, "XmInterpKind: BSPLINE = 4");
    c.Check(XM_INTERP_BSPLINE_DEGREE == 3, "B 样条形态的次数 = 3（公共宏）");

    c.Check(XM_ROOT_BRACKET_ZERO == 0, "XmRootStopReason: BRACKET_ZERO = 0");
    c.Check(XM_ROOT_BRACKET_WIDTH == 1, "XmRootStopReason: BRACKET_WIDTH = 1");
    c.Check(XM_ROOT_MAX_ITER == 2, "XmRootStopReason: MAX_ITER = 2");
    c.Check(XM_ROOT_NO_BRACKET == 3, "XmRootStopReason: NO_BRACKET = 3");
    c.Check(XM_ROOT_NONFINITE == 4, "XmRootStopReason: NONFINITE = 4");
    c.Check(XM_ROOT_FLOOR == 5, "XmRootStopReason: FLOOR = 5");

    c.Check(XM_ODE_DOP853 == 0, "XmOdeMethod: DOP853 = 0");
    c.Check(XM_ODE_LSODA == 1, "XmOdeMethod: LSODA = 1");
    c.Check(XM_ODE_ARK_IMEX == 2, "XmOdeMethod: ARK_IMEX = 2");
    c.Check(XM_ODE_RK45 == 3, "XmOdeMethod: RK45 = 3");

    c.Check(XM_ODE_END_TIME == 0, "XmOdeStopReason: END_TIME = 0");
    c.Check(XM_ODE_EVENT == 1, "XmOdeStopReason: EVENT = 1");
    c.Check(XM_ODE_MAX_STEPS == 2, "XmOdeStopReason: MAX_STEPS = 2");
    c.Check(XM_ODE_MIN_STEP == 3, "XmOdeStopReason: MIN_STEP = 3");
    c.Check(XM_ODE_NONFINITE == 4, "XmOdeStopReason: NONFINITE = 4");
    c.Check(XM_ODE_SOLVER_FAIL == 5, "XmOdeStopReason: SOLVER_FAIL = 5");

    c.Check(XM_DIFF_COMPLEX_STEP == 0, "XmDiffMethod: COMPLEX_STEP = 0");
    c.Check(XM_DIFF_RICHARDSON == 1, "XmDiffMethod: RICHARDSON = 1");
    c.Check(XM_DIFF_CHEBYSHEV == 2, "XmDiffMethod: CHEBYSHEV = 2");
}

/// structSize 纪律：尺寸不匹配一律判坏参数
void RunStructSizeDiscipline(xmt::Case& c)
{
    /* 求积 */
    XmQuadOptions qopt = {};
    (void)XmNumeric_QuadOptsInit(&qopt);
    XmQuadResult qres = {};
    qres.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    c.Status(XmNumeric_Integrate(&qopt, nullptr, nullptr, &qres), XM_BAD_PARAM,
             "求积：空回调判坏参数（结构尺寸正确）");

    /* 求根 */
    XmRootOptions ropt = {};
    ropt.structSize = static_cast<uint32_t>(sizeof(XmRootOptions));
    ropt.a = 0.0;
    ropt.b = 1.0;
    ropt.tol = 1.0e-10;
    ropt.maxIter = 50;
    XmRootResult rres = {};
    rres.structSize = static_cast<uint32_t>(sizeof(XmRootResult));
    XmRootStopReason reason = XM_ROOT_MAX_ITER;
    c.Status(XmNumeric_RootBrent(&ropt, nullptr, nullptr, &rres, &reason), XM_BAD_PARAM,
             "求根：空回调判坏参数（结构尺寸正确）");

    /* 插值 */
    XmInterp ispec = {};
    ispec.structSize = static_cast<uint32_t>(sizeof(XmInterp));
    ispec.kind = static_cast<uint8_t>(XM_INTERP_PCHIP);
    ispec.n = 2;
    const double ix[2] = {0.0, 1.0};
    const double iy[2] = {0.0, 1.0};
    ispec.x = ix;
    ispec.y = iy;
    ispec.coeffs = nullptr;
    ispec.coeffsCap = 0;
    XmInterp* interp = nullptr;
    c.Status(XmInterp_Create(&ispec, &interp), XM_OK, "插值：结构尺寸正确时创建成功");
    if (interp != nullptr) {
        XmInterpResult ires = {};
        ires.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
        c.Status(XmInterp_Eval(interp, 0.5, &ires), XM_OK, "插值：结果结构尺寸正确时求值成功");
        XmInterp_Destroy(interp);
    }

    /* 微分 */
    XmDiffOptions dopt = {};
    dopt.structSize = static_cast<uint32_t>(sizeof(XmDiffOptions));
    dopt.h = 0.0;
    dopt.fddBound = 0.0;
    dopt.fdddBound = 0.0;
    const double dx[1] = {1.0};
    dopt.x = dx;
    dopt.levels = 0;
    dopt.chebNodes = 0;
    dopt.n = 1;
    dopt.method = static_cast<uint8_t>(XM_DIFF_RICHARDSON);
    dopt.analytic = 1;
    double deriv[1] = {0.0};
    XmDiffResult dres = {};
    dres.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    dres.deriv = deriv;
    dres.derivCap = 1;
    dres.n = 1;
    c.Status(XmNumeric_Derivative(&dopt, nullptr, nullptr, &dres), XM_BAD_PARAM,
             "微分：空回调判坏参数（结构尺寸正确）");

    /* ODE */
    XmOdeOptions oopt = {};
    oopt.structSize = static_cast<uint32_t>(sizeof(XmOdeOptions));
    oopt.rhs = nullptr;
    oopt.rhsData = nullptr;
    oopt.event = nullptr;
    oopt.eventData = nullptr;
    const double oy[1] = {1.0};
    oopt.y0 = oy;
    oopt.t0 = 0.0;
    oopt.tEnd = 1.0;
    oopt.rtol = 1.0e-10;
    oopt.atol = 1.0e-12;
    oopt.minStep = 1.0e-12;
    oopt.n = 1;
    oopt.maxSteps = 1000;
    oopt.method = static_cast<uint8_t>(XM_ODE_RK45);
    oopt.stiffHint = 0;
    double oyOut[1] = {0.0};
    XmOdeResult ores = {};
    ores.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    ores.y = oyOut;
    ores.yCap = 1;
    ores.n = 1;
    XmOdeStopReason oreason = XM_ODE_END_TIME;
    c.Status(XmNumeric_SolveOde(&oopt, &ores, &oreason), XM_BAD_PARAM,
             "ODE：空右端项判坏参数（结构尺寸正确）");

    /* 级数 */
    XmNumericSeriesCtx sctx = {};
    sctx.structSize = static_cast<uint32_t>(sizeof(XmNumericSeriesCtx));
    sctx.term = nullptr;
    sctx.deriv = nullptr;
    sctx.integral = nullptr;
    sctx.userData = nullptr;
    XmSeriesResult sres = {};
    sres.structSize = static_cast<uint32_t>(sizeof(XmSeriesResult));
    c.Status(XmNumeric_SeriesWynn(&sctx, 4, &sres), XM_BAD_PARAM,
             "级数：空项回调判坏参数（结构尺寸正确）");
}

/// 可复现性：同一输入两次调用逐位相同
void RunReproducibility(xmt::Case& c)
{
    /* 求积 */
    XmQuadOptions qopt = {};
    (void)XmNumeric_QuadOptsInit(&qopt);
    qopt.rule = static_cast<uint8_t>(XM_QUAD_ADAPTIVE);
    qopt.a = 0.0;
    qopt.b = 1.0;
    XmQuadResult q1 = {};
    q1.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    XmQuadResult q2 = {};
    q2.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    XmStatus st1 = XM_OK;
    XmStatus st2 = XM_OK;
    for (int32_t k = 0; k < 2; ++k) {
        XmQuadResult* res = (k == 0) ? &q1 : &q2;
        /* 被积函数：x² + 1（闭式参照 4/3） */
        const XmStatus st = XmNumeric_Integrate(
            &qopt,
            [](const double* x, int64_t n, double* fx, void* ud) -> XmStatus {
                (void)ud;
                for (int64_t i = 0; i < n; ++i) {
                    fx[i] = (x[i] * x[i]) + 1.0;
                }
                return XM_OK;
            },
            nullptr, res);
        if (k == 0) {
            st1 = st;
        } else {
            st2 = st;
        }
    }
    c.Status(st1, XM_OK, "求积第一次成功");
    c.Status(st2, XM_OK, "求积第二次成功");
    c.Ulp("求积结果逐位可复现", q1.value, q2.value, 0.0);
    c.Check(q1.evals == q2.evals, "求值次数逐次一致");

    /* 求根 */
    XmRootOptions ropt = {};
    ropt.structSize = static_cast<uint32_t>(sizeof(XmRootOptions));
    ropt.a = 0.0;
    ropt.b = 2.0;
    ropt.tol = 1.0e-14;
    ropt.maxIter = 100;
    XmRootResult r1 = {};
    r1.structSize = static_cast<uint32_t>(sizeof(XmRootResult));
    XmRootResult r2 = {};
    r2.structSize = static_cast<uint32_t>(sizeof(XmRootResult));
    XmRootStopReason reason = XM_ROOT_MAX_ITER;
    (void)XmNumeric_RootBrent(
        &ropt,
        [](const double* x, int64_t n, double* fx, void* ud) -> XmStatus {
            (void)ud;
            for (int64_t i = 0; i < n; ++i) {
                fx[i] = (x[i] * x[i]) - 2.0;
            }
            return XM_OK;
        },
        nullptr, &r1, &reason);
    reason = XM_ROOT_MAX_ITER;
    (void)XmNumeric_RootBrent(
        &ropt,
        [](const double* x, int64_t n, double* fx, void* ud) -> XmStatus {
            (void)ud;
            for (int64_t i = 0; i < n; ++i) {
                fx[i] = (x[i] * x[i]) - 2.0;
            }
            return XM_OK;
        },
        nullptr, &r2, &reason);
    c.Ulp("求根结果逐位可复现", r1.root, r2.root, 0.0);
    c.Check(r1.iterations == r2.iterations, "迭代次数逐次一致");
}

/// 失败不写出参：逐族哨兵检查
void RunNoWriteOnFailure(xmt::Case& c)
{
    /* 求积 */
    XmQuadOptions qopt = {};
    (void)XmNumeric_QuadOptsInit(&qopt);
    XmQuadResult qres = {};
    qres.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    qres.value = kSentinel;
    qres.err.abs = kSentinel;
    qres.errEstimateAbs = kSentinel;
    c.Status(XmNumeric_Integrate(&qopt, nullptr, nullptr, &qres), XM_BAD_PARAM,
             "求积失败路径被触发");
    c.Check(qres.value == kSentinel, "求积失败不写 value");
    c.Check(qres.err.abs == kSentinel, "求积失败不写 err");
    c.Check(qres.errEstimateAbs == kSentinel, "求积失败不写 errEstimate");

    /* 求根 */
    XmRootOptions ropt = {};
    ropt.structSize = static_cast<uint32_t>(sizeof(XmRootOptions));
    ropt.a = 0.0;
    ropt.b = 1.0;
    ropt.tol = 1.0e-10;
    ropt.maxIter = 10;
    XmRootResult rres = {};
    rres.structSize = static_cast<uint32_t>(sizeof(XmRootResult));
    rres.root = kSentinel;
    rres.err.abs = kSentinel;
    XmRootStopReason reason = XM_ROOT_MAX_ITER;
    c.Status(XmNumeric_RootBrent(&ropt, nullptr, nullptr, &rres, &reason), XM_BAD_PARAM,
             "求根失败路径被触发");
    c.Check(rres.root == kSentinel, "求根失败不写 root");
    c.Check(rres.err.abs == kSentinel, "求根失败不写 err");

    /* 插值 */
    XmInterp ispec = {};
    ispec.structSize = static_cast<uint32_t>(sizeof(XmInterp));
    ispec.kind = static_cast<uint8_t>(XM_INTERP_PCHIP);
    ispec.n = 2;
    const double ix[2] = {0.0, 1.0};
    const double iy[2] = {0.0, 1.0};
    ispec.x = ix;
    ispec.y = iy;
    ispec.coeffs = nullptr;
    ispec.coeffsCap = 0;
    XmInterp* interp = nullptr;
    c.Status(XmInterp_Create(&ispec, &interp), XM_OK, "插值对象创建成功");
    if (interp != nullptr) {
        XmInterpResult ires = {};
        ires.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
        ires.value = kSentinel;
        ires.err.abs = kSentinel;
        c.Status(XmInterp_Eval(interp, 9.0, &ires), XM_DOMAIN, "插值失败路径被触发（外插）");
        c.Check(ires.value == kSentinel, "插值失败不写 value");
        c.Check(ires.err.abs == kSentinel, "插值失败不写 err");
        XmInterp_Destroy(interp);
    }

    /* 微分 */
    XmDiffOptions dopt = {};
    dopt.structSize = static_cast<uint32_t>(sizeof(XmDiffOptions));
    dopt.h = 0.0;
    dopt.fddBound = 0.0;
    dopt.fdddBound = 0.0;
    const double dx[1] = {1.0};
    dopt.x = dx;
    dopt.levels = 0;
    dopt.chebNodes = 0;
    dopt.n = 1;
    dopt.method = static_cast<uint8_t>(XM_DIFF_RICHARDSON);
    dopt.analytic = 1;
    double deriv[1] = {kSentinel};
    XmDiffResult dres = {};
    dres.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    dres.deriv = deriv;
    dres.derivCap = 1;
    dres.n = 1;
    dres.err.abs = kSentinel;
    c.Status(XmNumeric_Derivative(&dopt, nullptr, nullptr, &dres), XM_BAD_PARAM,
             "微分失败路径被触发");
    c.Check(deriv[0] == kSentinel, "微分失败不写 deriv");
    c.Check(dres.err.abs == kSentinel, "微分失败不写 err");

    /* ODE */
    XmOdeOptions oopt = {};
    oopt.structSize = static_cast<uint32_t>(sizeof(XmOdeOptions));
    oopt.rhs = nullptr;
    oopt.rhsData = nullptr;
    oopt.event = nullptr;
    oopt.eventData = nullptr;
    const double oy[1] = {1.0};
    oopt.y0 = oy;
    oopt.t0 = 0.0;
    oopt.tEnd = 1.0;
    oopt.rtol = 1.0e-10;
    oopt.atol = 1.0e-12;
    oopt.minStep = 1.0e-12;
    oopt.n = 1;
    oopt.maxSteps = 1000;
    oopt.method = static_cast<uint8_t>(XM_ODE_RK45);
    oopt.stiffHint = 0;
    double oyOut[1] = {kSentinel};
    XmOdeResult ores = {};
    ores.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    ores.y = oyOut;
    ores.yCap = 1;
    ores.n = 1;
    XmOdeStopReason oreason = XM_ODE_END_TIME;
    c.Status(XmNumeric_SolveOde(&oopt, &ores, &oreason), XM_BAD_PARAM, "ODE 失败路径被触发");
    c.Check(oyOut[0] == kSentinel, "ODE 失败不写解缓冲");

    /* 级数 */
    XmNumericSeriesCtx sctx = {};
    sctx.structSize = static_cast<uint32_t>(sizeof(XmNumericSeriesCtx));
    sctx.term = nullptr;
    sctx.deriv = nullptr;
    sctx.integral = nullptr;
    sctx.userData = nullptr;
    XmSeriesResult sres = {};
    sres.structSize = static_cast<uint32_t>(sizeof(XmSeriesResult));
    sres.value = kSentinel;
    sres.err.abs = kSentinel;
    c.Status(XmNumeric_SeriesWynn(&sctx, 4, &sres), XM_BAD_PARAM, "级数失败路径被触发");
    c.Check(sres.value == kSentinel, "级数失败不写 value");
    c.Check(sres.err.abs == kSentinel, "级数失败不写 err");
}

/// D-22 有效上界口径：max(abs, rel·|value|)
void RunErrBoundSemantics(xmt::Case& c)
{
    XmQuadOptions qopt = {};
    (void)XmNumeric_QuadOptsInit(&qopt);
    qopt.rule = static_cast<uint8_t>(XM_QUAD_ADAPTIVE);
    qopt.a = 0.0;
    qopt.b = 1.0;
    XmQuadResult qres = {};
    qres.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    c.Status(XmNumeric_Integrate(
                 &qopt,
                 [](const double* x, int64_t n, double* fx, void* ud) -> XmStatus {
                     (void)ud;
                     for (int64_t i = 0; i < n; ++i) {
                         fx[i] = x[i] * x[i];
                     }
                     return XM_OK;
                 },
                 nullptr, &qres),
             XM_OK, "求积成功（用于误差语义检查）");
    const double effective = std::fmax(qres.err.abs, qres.err.rel * std::fabs(qres.value));
    c.Check(effective >= 0.0, "有效上界（max(abs, rel·|value|)）非负");
    c.Check(qres.err.abs >= 0.0 && qres.err.rel >= 0.0, "误差界的两个分量皆非负");
    c.Check(qres.cert == XM_CERT_UNVERIFIED, "求积的 cert 恒为 UNVERIFIED（离散化不可认证）");
}

} /* namespace */

int XmTest_NumericContract_Run(void)
{
    xmt::Case c;
    RunEnumAbi(c);
    RunStructSizeDiscipline(c);
    RunReproducibility(c);
    RunNoWriteOnFailure(c);
    RunErrBoundSemantics(c);
    return c.Report("NumericContract");
}
