/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestOptimSolver.cpp
 *  模块:   tests/Unit/Optim（L5 优化） / solver（求解器对接套件）
 *  职责:   收敛判据优先级、停滞检测、残差与 KKT 残差、求解器对接与结果独立校验的断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本文件原先是预留骨架**：文件名与入口符号由层负责人预先冻结并登记
 *      （接口先行，防止并行组员各自改中心登记表造成登记冲突与覆盖静默消失）。
 *      本轮填入本层真实断言，骨架占位提示行已删除。
 *
 *      **判据优先级必须被断言，而不是被"跑通"代替**：梯度为 0 但违反量超容差时
 *      判"不可行"、步长与目标变化同时过小但梯度仍大时判"停滞"、目标变化量单独
 *      达标时**不得**判收敛 —— 这三条一旦失效，调用方会拿到一个假的"已收敛"
 *      （09 篇 §4.3、§6 锚点 8–11），那是最贵的假收敛。
 *
 *      **后端声称收敛不被采信**：mock 后端会故意自报错误目标值、返回越界解、报
 *      不可行，断言本层一律独立重算并拒绝提交（09 篇 §4.6 锚点 12–14）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Core/Precision.h、XMath/Core/Status.h、
 *          XMath/Optim/Convergence.h、XMath/Optim/Constraint.h、
 *          XMath/Optim/Objective.h、XMath/Optim/Residual.h、XMath/Optim/Solver.h、
 *          XMath/Optim/Verify.h
 *  导出:   XmTest_OptimSolver_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev2  填入真实断言（判据优先级 / 停滞窗口 / 残差与 KKT /
 *                        mock 后端矩阵 / 结果独立校验），删除骨架占位
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *============================================================================*/
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include "XMath/Optim/Convergence.h"
#include "XMath/Optim/Constraint.h"
#include "XMath/Optim/Objective.h"
#include "XMath/Optim/Residual.h"
#include "XMath/Optim/Solver.h"
#include "XMath/Optim/Verify.h"

extern "C" int XmTest_OptimSolver_Run(void);

namespace {

/// 失败路径的"哨兵"值：用来断言"失败时出参不被写入"
constexpr double kSentinel = -12345.0;

/// 目标函数族
enum ObjKind {
    kQuad = 0, ///< f(x) = 0.5·q·Σxᵢ² + b·Σxᵢ（q、b 由上下文给出）
    kFlat = 1  ///< f(x) = 0.5·x₀²（x₁ 方向平坦 ⇒ 驻点集是一条直线）
};

/// 上下文：既是目标函数的参数载体，也是 mock 后端的可变状态
/// @note 后端的 vtable 回调没有上下文参数 ⇒ 上下文经 `problem->objective.userData`
///       传递（与真实调用方携带上下文的方式一致）。
struct Ctx {
    ObjKind kind = kQuad;
    double q = 2.0;
    double b = -3.0;
    int64_t evals = 0;

    /* mock 后端状态 */
    int64_t calls = 0;               ///< 后端被调用的次数
    XmStatus solveStatus = XM_OK;    ///< 后端返回的状态码
    double solution[2] = {0.0, 0.0}; ///< 后端写出的候选解
    bool writeSolution = true;       ///< 后端是否写出候选解
    double objectiveOffset = 0.0;    ///< 后端自报目标值的偏差
    XmOptimStopReason reason = XM_STOP_NONE;
    double stepNorm = 0.0;
    double fChange = 0.0;
    int64_t iterations = 3;
    int64_t evaluations = 7;
    XmOptimSolverOpts seenOpts = {}; ///< 后端实际收到的参数
    bool sawOpts = false;
    XmStatus evalStatus = XM_OK; ///< 目标回调要返回的状态码（回调错误传播用）
    bool breakGradient = false;  ///< 故意破坏解析梯度（梯度与函数不一致用）
};

XmStatus CtxEval(const double* x, int64_t n, double* f, void* userData)
{
    Ctx* c = static_cast<Ctx*>(userData);
    if (c->evalStatus != XM_OK) {
        return c->evalStatus;
    }
    double s = 0.0;
    if (c->kind == kFlat) {
        s = 0.5 * x[0] * x[0];
    } else {
        for (int64_t i = 0; i < n; ++i) {
            s += 0.5 * c->q * x[i] * x[i] + c->b * x[i];
        }
    }
    *f = s;
    ++c->evals;
    return XM_OK;
}

XmStatus CtxEvalC(const double* xr, const double* xi, int64_t n, double* fr, double* fi, void* userData)
{
    Ctx* c = static_cast<Ctx*>(userData);
    if (c->kind == kFlat) {
        *fr = 0.5 * (xr[0] * xr[0] - xi[0] * xi[0]);
        *fi = xr[0] * xi[0];
        ++c->evals;
        return XM_OK;
    }
    double re = 0.0;
    double im = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        re += 0.5 * c->q * (xr[i] * xr[i] - xi[i] * xi[i]) + c->b * xr[i];
        im += c->q * xr[i] * xi[i] + c->b * xi[i];
    }
    *fr = re;
    *fi = im;
    ++c->evals;
    return XM_OK;
}

XmStatus CtxGrad(const double* x, int64_t n, double* g, void* userData)
{
    Ctx* c = static_cast<Ctx*>(userData);
    if (c->kind == kFlat) {
        for (int64_t i = 0; i < n; ++i) {
            g[i] = 0.0;
        }
        g[0] = x[0];
    } else {
        for (int64_t i = 0; i < n; ++i) {
            g[i] = c->q * x[i] + c->b;
        }
    }
    if (c->breakGradient) {
        g[0] += 1.0; // 故意破坏一个分量 ⇒ 梯度与函数不一致
    }
    ++c->evals;
    return XM_OK;
}

/// 填一份合法的无约束问题
void FillUnconstrained(XmOptimProblem* p, Ctx* ctx, int64_t n)
{
    std::memset(p, 0, sizeof(*p));
    p->structSize = sizeof(XmOptimProblem);
    p->n = n;
    p->objective.structSize = sizeof(XmOptimObjective);
    p->objective.n = n;
    p->objective.evaluate = CtxEval;
    p->objective.evaluateC = CtxEvalC;
    p->objective.gradient = CtxGrad;
    p->objective.userData = ctx;
    p->objective.gradSource = XM_GRAD_ANALYTIC;
    p->constraintKind = XM_CONSTR_NONE;
    p->m = 0;
}

/// mock 后端的能力声明（全部支持）
XmStatus CapsFull(XmOptimSolverCaps* caps)
{
    caps->structSize = sizeof(XmOptimSolverCaps);
    caps->supportsBounds = 1u;
    caps->supportsNonlinear = 1u;
    caps->supportsLinearOnly = 0u;
    caps->suppliesJacobian = 1u;
    caps->reportsFill = 0u;
    caps->supportsWarmStart = 0u;
    return XM_OK;
}

/// mock 后端的能力声明（不支持变量边界 ⇒ 触发能力门控）
XmStatus CapsNoBounds(XmOptimSolverCaps* caps)
{
    const XmStatus st = CapsFull(caps);
    caps->supportsBounds = 0u;
    return st;
}

/// mock 后端的求解回调：写出候选解并自报目标值与迭代计数
XmStatus MockSolve(const XmOptimProblem* p, const XmOptimCriteria* c, const XmOptimSolverOpts* o,
                    double* x, XmOptimResult* r)
{
    (void)c;
    Ctx* ctx = static_cast<Ctx*>(p->objective.userData);
    ++ctx->calls;
    ctx->seenOpts = *o;
    ctx->sawOpts = true;
    if (ctx->writeSolution) {
        for (int64_t i = 0; i < p->n; ++i) {
            x[i] = ctx->solution[i];
        }
    }
    double f = 0.0;
    const XmStatus st = p->objective.evaluate(x, p->n, &f, p->objective.userData);
    if (st != XM_OK) {
        return st;
    }
    r->residual.objective = f + ctx->objectiveOffset;
    r->residual.reason = ctx->reason;
    r->residual.stepNorm = ctx->stepNorm;
    r->residual.fChange = ctx->fChange;
    r->residual.iterations = ctx->iterations;
    r->residual.evaluations = ctx->evaluations;
    r->fillNonzeros = -1;
    return ctx->solveStatus;
}

/// 填一份 mock 后端的 vtable
void FillVtable(XmOptimSolverVtable* vt, XmStatus (*cap)(XmOptimSolverCaps*))
{
    std::memset(vt, 0, sizeof(*vt));
    vt->structSize = sizeof(XmOptimSolverVtable);
    vt->capability = cap;
    vt->solve = MockSolve;
    vt->release = nullptr;
}

/// 填一份残差诊断量（供判据优先级用例直接构造）
XmOptimResidual MakeResidual(double grad, double step, double fChange, double kkt, double feas,
                              uint8_t constrained)
{
    XmOptimResidual r = {};
    r.structSize = sizeof(XmOptimResidual);
    r.gradInfNorm = grad;
    r.stepNorm = step;
    r.fChange = fChange;
    r.kktResidual = kkt;
    r.feasibility = feas;
    r.constrained = constrained;
    return r;
}

} /* namespace */

extern "C" int XmTest_OptimSolver_Run(void)
{
    xmt::Case c;

    // ── 收敛判据的优先级（四类判据的顺序是硬纪律）────────────────────────────
    XmOptimCriteria crit = {};
    XmOptim_CriteriaDefaults(&crit);
    XmOptimStopReason reason = XM_STOP_NONE;
    XmCert cert = XM_CERT_UNVERIFIED;

    // ① 可行性优先于最优性：梯度为 0 但违反量超容差 ⇒ 一律不判收敛
    XmOptimResidual res = MakeResidual(0.0, 0.0, 0.0, 0.0, 1.0, 1u);
    c.Status(XmOptim_CheckConvergence(&crit, &res, &reason, &cert), XM_CONVERGENCE,
             "判据：违反量超容差一律不判收敛（哪怕梯度为 0）");
    c.Check(reason == XM_STOP_INFEASIBLE, "判据：违反量超容差时停止原因为不可行");
    c.Check(cert != XM_CERT_BOUNDED, "判据：不可行时不得给出有界认证");

    // ② 停滞优先于"未收敛"的其它理由：步长小 + 目标变化小但梯度仍大
    res = MakeResidual(1.0, 1e-12, 1e-14, 1.0, 0.0, 0u);
    c.Status(XmOptim_CheckConvergence(&crit, &res, &reason, &cert), XM_CONVERGENCE,
             "判据：停滞判未收敛而不是收敛");
    c.Check(reason == XM_STOP_STALLED, "判据：步长与目标变化同时过小但梯度仍大时判停滞");
    c.Check(cert != XM_CERT_BOUNDED, "判据：停滞时不得给出有界认证（停滞不是收敛）");

    // ③ 目标变化量只作辅助：单独达标不得判收敛
    res = MakeResidual(1.0, 1.0, 1e-14, 1.0, 0.0, 0u);
    c.Status(XmOptim_CheckConvergence(&crit, &res, &reason, &cert), XM_CONVERGENCE,
             "判据：目标变化量单独达标不判收敛");
    c.Check(reason == XM_STOP_CRITERIA_NOT_MET, "判据：未达标时停止原因为判据未满足");

    // ④ 步长单独达标同样不得判收敛（梯度未达标）
    res = MakeResidual(1.0, 0.0, 1e-3, 1.0, 0.0, 0u);
    c.Status(XmOptim_CheckConvergence(&crit, &res, &reason, &cert), XM_CONVERGENCE,
             "判据：步长单独达标不判收敛");
    c.Check(reason == XM_STOP_CRITERIA_NOT_MET, "判据：梯度未达标时停止原因为判据未满足");

    // ⑤ 要求 KKT 时：仅梯度达标不足
    XmOptimCriteria critKkt = crit;
    critKkt.requireKkt = 1u;
    res = MakeResidual(0.0, 0.0, 1e-3, 1.0, 0.0, 0u);
    c.Status(XmOptim_CheckConvergence(&critKkt, &res, &reason, &cert), XM_CONVERGENCE,
             "判据：要求 KKT 时仅梯度达标不判收敛");
    c.Check(reason == XM_STOP_CRITERIA_NOT_MET, "判据：KKT 未达标时停止原因为判据未满足");

    // ⑥ 无约束收敛：梯度 + 步长双条件
    res = MakeResidual(0.0, 0.0, 1e-3, 0.0, 0.0, 0u);
    c.Status(XmOptim_CheckConvergence(&crit, &res, &reason, &cert), XM_OK,
             "判据：无约束下梯度与步长双达标判收敛");
    c.Check(reason == XM_STOP_GRAD_NORM, "判据：无约束收敛的停止原因为梯度范数");
    c.Check(cert == XM_CERT_BOUNDED, "判据：收敛时给出有界认证");
    c.Check(cert != XM_CERT_EXACT, "判据：优化结果不得给出精确认证");

    // ⑦ 有约束收敛：额外要求 KKT 残差达标
    res = MakeResidual(0.0, 0.0, 1e-3, 0.0, 0.0, 1u);
    c.Status(XmOptim_CheckConvergence(&crit, &res, &reason, &cert), XM_OK,
             "判据：有约束下 KKT 残差达标判收敛");
    c.Check(reason == XM_STOP_KKT_RESIDUAL, "判据：有约束收敛的停止原因为 KKT 残差");

    // ⑧ 有约束但 KKT 残差未达标 ⇒ 不判收敛
    res = MakeResidual(0.0, 0.0, 1e-3, 1.0, 0.0, 1u);
    c.Status(XmOptim_CheckConvergence(&crit, &res, &reason, &cert), XM_CONVERGENCE,
             "判据：有约束下 KKT 残差未达标不判收敛");
    c.Check(reason == XM_STOP_CRITERIA_NOT_MET, "判据：有约束且 KKT 未达标时停止原因为判据未满足");

    // ⑨ 非法判据 ⇒ 坏参数
    XmOptimCriteria badCrit = crit;
    badCrit.gradTol = 0.0;
    c.Status(XmOptim_CheckConvergence(&badCrit, &res, &reason, &cert), XM_BAD_PARAM,
             "判据：非法判据判坏参数");
    c.Status(XmOptim_CheckConvergence(nullptr, &res, &reason, &cert), XM_BAD_PARAM,
             "判据：空判据判坏参数");

    // ── 停滞检测：滑动窗口计数 ───────────────────────────────────────────────
    XmOptimCriteria critStall = crit;
    critStall.stallWindow = 3;
    XmOptimStallState stall = {};
    stall.structSize = sizeof(XmOptimStallState);
    XmOptimResidual stallRes = MakeResidual(1.0, 1e-12, 1e-14, 1.0, 0.0, 0u);
    uint8_t stalled = 1u;
    for (int64_t k = 0; k < 2; ++k) {
        c.Status(XmOptim_StallCheck(&stall, &critStall, &stallRes, &stalled), XM_OK,
                 "停滞：窗口未满时的检测完成");
        c.Check(stalled == 0u, "停滞：窗口未满不判停滞");
    }
    c.Status(XmOptim_StallCheck(&stall, &critStall, &stallRes, &stalled), XM_OK,
             "停滞：第三次检测完成");
    c.Check(stalled == 1u, "停滞：连续满足窗口后判停滞");
    c.Check(stall.count == 3, "停滞：计数达到窗口长度");

    // 任一迭代不满足 ⇒ 计数清零重来
    stallRes.stepNorm = 1.0;
    c.Status(XmOptim_StallCheck(&stall, &critStall, &stallRes, &stalled), XM_OK,
             "停滞：不满足条件的迭代检测完成");
    c.Check(stalled == 0u, "停滞：条件中断后不再判停滞");
    c.Check(stall.count == 0, "停滞：条件中断后计数清零");

    // 版本号不匹配 ⇒ 坏参数
    XmOptimStallState badStall = stall;
    badStall.structSize = 1u;
    c.Status(XmOptim_StallCheck(&badStall, &critStall, &stallRes, &stalled), XM_BAD_PARAM,
             "停滞：版本号不匹配判坏参数");

    // ── 残差型诊断量与 KKT 残差 ─────────────────────────────────────────────
    Ctx ctx;
    XmOptimProblem prob = {};
    FillUnconstrained(&prob, &ctx, 2);
    const double xs[2] = {0.7, -1.3};

    double kkt = 0.0;
    XmErrBound err = {};
    c.Status(XmOptim_KktResidual(&prob, xs, &kkt, &err), XM_OK, "残差：无约束下 KKT 残差计算成功");
    c.Near("残差：无约束时 KKT 残差恒等于梯度无穷范数", kkt, 5.6, 1e-12,
           "解析梯度 2x−3 在 x=(0.7,−1.3) 处为 (−1.6,−5.6) ⇒ 无穷范数 5.6（精确值）");
    c.Check(Xm_IsInf(err.abs) && Xm_IsInf(err.rel), "残差：KKT 残差的误差界恒为 +inf（双重未知）");

    XmOptimHistory hist = {};
    hist.structSize = sizeof(XmOptimHistory);
    hist.stepNorm = 0.25;
    hist.fChange = 0.5;
    hist.iterations = 4;
    hist.evaluations = 10;
    XmOptimResidual res2 = {};
    res2.structSize = sizeof(XmOptimResidual);
    XmErrBound resErr = {};
    c.Status(XmOptim_ComputeResidual(&prob, xs, &hist, &res2, &resErr), XM_OK,
             "残差：残差量计算成功");
    c.Near("残差：目标值与独立复算一致", res2.objective, 3.98, 1e-12,
           "f(0.7,−1.3) = 0.5·2·(0.49+1.69) + (−3)·(−0.6) = 3.98（精确值）");
    c.Near("残差：梯度无穷范数与独立复算一致", res2.gradInfNorm, 5.6, 1e-12, "同上");
    c.Near("残差：KKT 残差与独立复算一致", res2.kktResidual, 5.6, 1e-12, "同上");
    c.Check(res2.feasibility == 0.0, "残差：无约束时违反量恒为 0");
    c.Check(res2.constrained == 0u, "残差：无约束时残差结构标记为非约束问题");
    c.Check(res2.iterations == 4, "残差：迭代数由调用方的历史量给出");
    c.Near("残差：步长由调用方的历史量原样给出", res2.stepNorm, 0.25, 0.0, "历史量逐字复制 ⇒ 容差 0");
    c.Check(res2.evaluations == 12, "残差：求值次数 = 历史量 + 本次的 2 次（目标 1 + 梯度 1）");
    c.Check(Xm_IsInf(resErr.abs) && Xm_IsInf(resErr.rel), "残差：残差量的误差界恒为 +inf");

    // 失败路径不写出参
    XmOptimHistory badHist = hist;
    badHist.structSize = 1u;
    XmOptimResidual untouched = {};
    untouched.structSize = sizeof(XmOptimResidual);
    untouched.objective = kSentinel;
    XmErrBound untouchedErr = {};
    untouchedErr.abs = kSentinel;
    c.Status(XmOptim_ComputeResidual(&prob, xs, &badHist, &untouched, &untouchedErr), XM_BAD_PARAM,
             "残差：历史量版本号不匹配判坏参数");
    c.Check(untouched.objective == kSentinel, "残差：失败路径不写残差出参");
    c.Check(untouchedErr.abs == kSentinel, "残差：失败路径不写误差界出参");

    // ── 有约束的 KKT 残差：活跃集与近似乘子 ─────────────────────────────────
    Ctx bctx;
    bctx.q = 2.0;
    bctx.b = 1.0; // f(x) = x² + x，梯度 2x+1
    XmOptimProblem bprob = {};
    FillUnconstrained(&bprob, &bctx, 1);
    bprob.constraintKind = XM_CONSTR_BOUNDS;
    const double lb[1] = {0.0};
    const double ub[1] = {1.0};
    bprob.lb = lb;
    bprob.ub = ub;

    const double xbound[1] = {0.0}; // 落在下界上 ⇒ 活跃
    double kktB = 0.0;
    c.Status(XmOptim_KktResidual(&bprob, xbound, &kktB, &err), XM_OK, "残差：有约束时 KKT 残差计算成功");
    c.Near("残差：活跃边界由乘子补偿后 KKT 残差为 0", kktB, 0.0, 1e-12,
           "x=0 处下界活跃 ⇒ λ=−∇f=−1 ⇒ ‖∇f+Jᵀλ‖_inf=0（精确值）");

    const double xin[1] = {0.5}; // 内部点 ⇒ 无活跃约束
    double kktI = 0.0;
    c.Status(XmOptim_KktResidual(&bprob, xin, &kktI, &err), XM_OK, "残差：内部点的 KKT 残差计算成功");
    c.Near("残差：内部点无活跃约束时 KKT 残差等于梯度无穷范数", kktI, 2.0, 1e-12,
           "x=0.5 处 ∇f=2 ⇒ 无活跃乘子 ⇒ r_KKT=‖∇f‖_inf=2（精确值）");

    // ── 求解器对接：mock 后端矩阵 ───────────────────────────────────────────
    Ctx sctx; // q=2、b=−3 ⇒ 目标 x₀²+x₁²−3x₀−3x₁，最优点 (1.5,1.5)
    XmOptimProblem sprob = {};
    FillUnconstrained(&sprob, &sctx, 2);
    sctx.solution[0] = 1.5;
    sctx.solution[1] = 1.5;

    XmOptimSolverVtable vt = {};
    FillVtable(&vt, CapsFull);
    XmOptimSolverOpts sopts = {};
    sopts.structSize = sizeof(XmOptimSolverOpts);
    sopts.requireTripleStop = 1u;

    const double x0[2] = {0.0, 0.0};
    double xsol[2] = {kSentinel, kSentinel};
    XmOptimResult result = {};
    result.structSize = sizeof(XmOptimResult);
    result.err.abs = kSentinel;
    XmOptimStopReason outReason = XM_STOP_NONE;

    XmOptimSolveRequest req = {};
    req.structSize = sizeof(XmOptimSolveRequest);
    req.vtable = &vt;
    req.problem = &sprob;
    req.criteria = &crit;
    req.solverOpts = &sopts;
    req.x0 = x0;
    req.x = xsol;
    req.reasonOut = &outReason;

    // ① 好后端 ⇒ 通过独立校验并提交
    c.Status(XmOptim_Solve(&req, &result), XM_OK, "对接：声称收敛且校验通过的后端被采信");
    c.Check(Xm_IsInf(result.err.abs) && Xm_IsInf(result.err.rel),
            "对接：成功结果的误差界恒为 +inf（不冒充有界）");
    c.Check(result.cert == XM_CERT_BOUNDED, "对接：校验通过给出有界认证");
    c.Check(result.cert != XM_CERT_EXACT, "对接：优化结果不得给出精确认证");
    c.Near("对接：提交的解是后端给出的解（分量 0）", xsol[0], 1.5, 1e-12, "后端候选解逐字复制");
    c.Near("对接：提交的解是后端给出的解（分量 1）", xsol[1], 1.5, 1e-12, "后端候选解逐字复制");
    c.Check(result.residual.reason == XM_STOP_GRAD_NORM, "对接：结果的停止原因取自判据判定");
    c.Check(result.residual.iterations == 3, "对接：迭代数来自后端报告");
    c.Check(result.residual.evaluations == 9,
            "对接：求值次数 = 后端自报 7 + 本层独立重算的 2 次（目标 1 + 梯度 1）");
    c.Check(result.residual.evaluations > result.residual.iterations,
            "对接：求值次数含线搜索试探点（大于迭代数）");

    // 三重判停：三项必须齐备
    c.Check(sctx.sawOpts, "对接：后端收到了本层下发的参数");
    c.Check(sctx.seenOpts.epsAbs > 0.0, "三重判停：绝对容差必须下发");
    c.Check(sctx.seenOpts.epsRel > 0.0, "三重判停：相对容差必须下发");
    c.Check(sctx.seenOpts.timeoutSeconds > 0.0, "三重判停：超时必须下发");
    c.Near("三重判停：绝对容差由 fTol 派生", sctx.seenOpts.epsAbs, crit.fTol, 0.0, "派生口径 epsAbs ← fTol");
    c.Near("三重判停：相对容差由 kktTol 派生", sctx.seenOpts.epsRel, crit.kktTol, 0.0,
           "派生口径 epsRel ← kktTol");
    c.Near("三重判停：超时由判据派生", sctx.seenOpts.timeoutSeconds, crit.timeoutSeconds, 0.0,
           "派生口径 timeout ← criteria.timeoutSeconds");

    // ② 后端自报目标值与独立重算不一致 ⇒ 不予采信
    {
        Ctx bctx2;
        XmOptimProblem bprob2 = {};
        FillUnconstrained(&bprob2, &bctx2, 2);
        bctx2.solution[0] = 1.5;
        bctx2.solution[1] = 1.5;
        bctx2.objectiveOffset = 1.0; // 自报值偏离真值 1.0（≫ fTol）
        double xsol2[2] = {kSentinel, kSentinel};
        XmOptimResult result2 = {};
        result2.structSize = sizeof(XmOptimResult);
        result2.err.abs = kSentinel;
        XmOptimStopReason outReason2 = XM_STOP_NONE;
        XmOptimSolveRequest req2 = {};
        req2.structSize = sizeof(XmOptimSolveRequest);
        req2.vtable = &vt;
        req2.problem = &bprob2;
        req2.criteria = &crit;
        req2.solverOpts = &sopts;
        req2.x0 = x0;
        req2.x = xsol2;
        req2.reasonOut = &outReason2;
        c.Status(XmOptim_Solve(&req2, &result2), XM_CONVERGENCE,
                 "对接：后端自报目标值与独立重算不一致时不予采信");
        c.Check(outReason2 == XM_STOP_VERIFY_OBJECTIVE, "对接：目标值不一致的停止原因可区分");
        c.Check(xsol2[0] == kSentinel && xsol2[1] == kSentinel, "对接：校验失败时解不落盘");
        c.Check(result2.err.abs == kSentinel, "对接：校验失败时不写结果出参");
    }

    // ③ 解违反约束 ⇒ 不予采信
    {
        Ctx vctx;
        vctx.q = 2.0;
        vctx.b = 1.0;
        XmOptimProblem vprob = {};
        FillUnconstrained(&vprob, &vctx, 1);
        vprob.constraintKind = XM_CONSTR_BOUNDS;
        const double vlb[1] = {0.0};
        const double vub[1] = {1.0};
        vprob.lb = vlb;
        vprob.ub = vub;
        vctx.solution[0] = 2.0; // 越出上界 ⇒ 违反量 1
        const double vx0[1] = {0.0};
        double xsol3[1] = {kSentinel};
        XmOptimResult result3 = {};
        result3.structSize = sizeof(XmOptimResult);
        XmOptimStopReason outReason3 = XM_STOP_NONE;
        XmOptimSolveRequest req3 = {};
        req3.structSize = sizeof(XmOptimSolveRequest);
        req3.vtable = &vt;
        req3.problem = &vprob;
        req3.criteria = &crit;
        req3.solverOpts = &sopts;
        req3.x0 = vx0;
        req3.x = xsol3;
        req3.reasonOut = &outReason3;
        c.Status(XmOptim_Solve(&req3, &result3), XM_CONVERGENCE, "对接：解违反约束时不予采信");
        c.Check(outReason3 == XM_STOP_VERIFY_FEASIBILITY, "对接：违反量超容差的停止原因可区分");
        c.Check(xsol3[0] == kSentinel, "对接：违反约束时解不落盘");
    }

    // ④ 后端判定不可行 ⇒ 与未收敛可区分
    {
        Ctx dctx;
        XmOptimProblem dprob = {};
        FillUnconstrained(&dprob, &dctx, 2);
        dctx.solution[0] = 1.5;
        dctx.solution[1] = 1.5;
        dctx.solveStatus = XM_DOMAIN;
        double xsol4[2] = {kSentinel, kSentinel};
        XmOptimResult result4 = {};
        result4.structSize = sizeof(XmOptimResult);
        XmOptimStopReason outReason4 = XM_STOP_NONE;
        XmOptimSolveRequest req4 = {};
        req4.structSize = sizeof(XmOptimSolveRequest);
        req4.vtable = &vt;
        req4.problem = &dprob;
        req4.criteria = &crit;
        req4.solverOpts = &sopts;
        req4.x0 = x0;
        req4.x = xsol4;
        req4.reasonOut = &outReason4;
        c.Status(XmOptim_Solve(&req4, &result4), XM_DOMAIN, "对接：后端判定不可行时返回定义域外");
        c.Check(outReason4 == XM_STOP_INFEASIBLE, "对接：不可行与未收敛可区分");
        c.Check(xsol4[0] == kSentinel, "对接：不可行时解不落盘");
    }

    // ⑤ 后端返回其它状态码 ⇒ 原样传播
    {
        Ctx pctx;
        XmOptimProblem pprob = {};
        FillUnconstrained(&pprob, &pctx, 2);
        pctx.solution[0] = 1.5;
        pctx.solution[1] = 1.5;
        pctx.solveStatus = XM_BAD_PARAM;
        double xsol5[2] = {kSentinel, kSentinel};
        XmOptimResult result5 = {};
        result5.structSize = sizeof(XmOptimResult);
        XmOptimSolveRequest req5 = {};
        req5.structSize = sizeof(XmOptimSolveRequest);
        req5.vtable = &vt;
        req5.problem = &pprob;
        req5.criteria = &crit;
        req5.solverOpts = &sopts;
        req5.x0 = x0;
        req5.x = xsol5;
        c.Status(XmOptim_Solve(&req5, &result5), XM_BAD_PARAM, "对接：后端的其它状态码原样传播");
    }

    // ⑥ 目标回调报错 ⇒ 原样传播且后端未被调用
    {
        Ctx ectx;
        ectx.evalStatus = XM_NUMERIC;
        XmOptimProblem eprob = {};
        FillUnconstrained(&eprob, &ectx, 2);
        ectx.solution[0] = 1.5;
        ectx.solution[1] = 1.5;
        double xsol6[2] = {kSentinel, kSentinel};
        XmOptimResult result6 = {};
        result6.structSize = sizeof(XmOptimResult);
        XmOptimSolveRequest req6 = {};
        req6.structSize = sizeof(XmOptimSolveRequest);
        req6.vtable = &vt;
        req6.problem = &eprob;
        req6.criteria = &crit;
        req6.solverOpts = &sopts;
        req6.x0 = x0;
        req6.x = xsol6;
        c.Status(XmOptim_Solve(&req6, &result6), XM_NUMERIC, "对接：目标回调的错误原样传播");
        c.Check(ectx.calls == 0, "对接：回调报错时后端未被调用");
    }

    // ⑦ 梯度与函数不一致 ⇒ 坏参数且后端未被调用
    {
        Ctx gctx;
        gctx.breakGradient = true;
        XmOptimProblem gprob = {};
        FillUnconstrained(&gprob, &gctx, 2);
        gctx.solution[0] = 1.5;
        gctx.solution[1] = 1.5;
        double xsol7[2] = {kSentinel, kSentinel};
        XmOptimResult result7 = {};
        result7.structSize = sizeof(XmOptimResult);
        XmOptimSolveRequest req7 = {};
        req7.structSize = sizeof(XmOptimSolveRequest);
        req7.vtable = &vt;
        req7.problem = &gprob;
        req7.criteria = &crit;
        req7.solverOpts = &sopts;
        req7.x0 = x0;
        req7.x = xsol7;
        c.Status(XmOptim_Solve(&req7, &result7), XM_BAD_PARAM, "对接：梯度与函数不一致判坏参数");
        c.Check(gctx.calls == 0, "对接：梯度不一致时不进入迭代（后端未被调用）");
    }

    // ⑧ 自动微分梯度模式 ⇒ 恒不支持且后端未被调用
    {
        Ctx actx;
        XmOptimProblem aprob = {};
        FillUnconstrained(&aprob, &actx, 2);
        aprob.objective.gradSource = XM_GRAD_AUTO;
        actx.solution[0] = 1.5;
        actx.solution[1] = 1.5;
        double xsol8[2] = {kSentinel, kSentinel};
        XmOptimResult result8 = {};
        result8.structSize = sizeof(XmOptimResult);
        XmOptimSolveRequest req8 = {};
        req8.structSize = sizeof(XmOptimSolveRequest);
        req8.vtable = &vt;
        req8.problem = &aprob;
        req8.criteria = &crit;
        req8.solverOpts = &sopts;
        req8.x0 = x0;
        req8.x = xsol8;
        c.Status(XmOptim_Solve(&req8, &result8), XM_UNSUPPORTED, "对接：自动微分梯度模式恒不支持");
        c.Check(actx.calls == 0, "对接：自动微分被拒时后端未被调用");
    }

    // ⑨ 能力门控：后端不支持变量边界 ⇒ 不支持
    {
        XmOptimSolverVtable vtNoBounds = {};
        FillVtable(&vtNoBounds, CapsNoBounds);
        Ctx cctx;
        XmOptimProblem cprob = {};
        FillUnconstrained(&cprob, &cctx, 1);
        cprob.constraintKind = XM_CONSTR_BOUNDS;
        const double clb[1] = {0.0};
        const double cub[1] = {1.0};
        cprob.lb = clb;
        cprob.ub = cub;
        const double cx0[1] = {0.0};
        double xsol9[1] = {kSentinel};
        XmOptimResult result9 = {};
        result9.structSize = sizeof(XmOptimResult);
        XmOptimSolveRequest req9 = {};
        req9.structSize = sizeof(XmOptimSolveRequest);
        req9.vtable = &vtNoBounds;
        req9.problem = &cprob;
        req9.criteria = &crit;
        req9.solverOpts = &sopts;
        req9.x0 = cx0;
        req9.x = xsol9;
        c.Status(XmOptim_Solve(&req9, &result9), XM_UNSUPPORTED,
                 "对接：后端不支持边界约束时判不支持");
        c.Check(cctx.calls == 0, "对接：能力门控拒绝时不调用后端");
    }

    // ⑩ 负路径
    c.Status(XmOptim_Solve(nullptr, &result), XM_BAD_PARAM, "对接：空请求判坏参数");
    c.Status(XmOptim_Solve(&req, nullptr), XM_BAD_PARAM, "对接：空结果出参判坏参数");
    {
        XmOptimSolveRequest badReq = req;
        badReq.structSize = 1u;
        c.Status(XmOptim_Solve(&badReq, &result), XM_BAD_PARAM, "对接：版本号不匹配判坏参数");
        badReq = req;
        badReq.reserved[0] = 1u;
        c.Status(XmOptim_Solve(&badReq, &result), XM_BAD_PARAM, "对接：预留区非 0 判坏参数");
        badReq = req;
        badReq.vtable = nullptr;
        c.Status(XmOptim_Solve(&badReq, &result), XM_NOT_IMPLEMENTED, "对接：缺后端 vtable 判未实现");
        XmOptimSolverVtable vtBad = vt;
        vtBad.solve = nullptr;
        badReq.vtable = &vtBad;
        c.Status(XmOptim_Solve(&badReq, &result), XM_NOT_IMPLEMENTED, "对接：后端缺求解回调判未实现");
        vtBad = vt;
        vtBad.capability = nullptr;
        badReq.vtable = &vtBad;
        c.Status(XmOptim_Solve(&badReq, &result), XM_BAD_PARAM, "对接：后端缺能力回调判坏参数");
    }

    // ── 结果的独立校验 ───────────────────────────────────────────────────────
    {
        Ctx vctx2;
        XmOptimProblem vprob2 = {};
        FillUnconstrained(&vprob2, &vctx2, 2);
        const double xgood[2] = {1.5, 1.5};
        XmOptimVerifyRequest vreq = {};
        vreq.structSize = sizeof(XmOptimVerifyRequest);
        vreq.problem = &vprob2;
        vreq.criteria = &crit;
        vreq.x = xgood;
        vreq.reportedObjective = -4.5; // f(1.5,1.5) = −4.5
        XmOptimVerifyReport vrep = {};
        vrep.structSize = sizeof(XmOptimVerifyReport);
        c.Status(XmOptim_VerifyResult(&vreq, &vrep), XM_OK, "校验：驻点解的复核完成");
        c.Check(vrep.passed == 1u, "校验：驻点解通过复核");
        c.Check(vrep.reason == XM_STOP_NONE, "校验：通过时停止原因为未停止");
        c.Check(vrep.cert == XM_CERT_BOUNDED, "校验：通过时给出有界认证");
        c.Near("校验：独立重算的目标值正确", vrep.objective, -4.5, 1e-12, "f(1.5,1.5) = −4.5（精确值）");
        c.Near("校验：与后端自报值的差为零", vrep.objectiveDiff, 0.0, 1e-12, "自报值与独立重算相同");

        // 非驻点解 ⇒ KKT 残差超容差 ⇒ 不通过
        const double xbad[2] = {0.0, 0.0};
        XmOptimVerifyReport vrep2 = {};
        vrep2.structSize = sizeof(XmOptimVerifyReport);
        vreq.x = xbad;
        vreq.reportedObjective = 0.0; // f(0,0) = 0
        c.Status(XmOptim_VerifyResult(&vreq, &vrep2), XM_OK, "校验：非驻点解的复核完成");
        c.Check(vrep2.passed == 0u, "校验：非驻点解不通过复核");
        c.Check(vrep2.reason == XM_STOP_VERIFY_KKT, "校验：KKT 残差超容差的原因可区分");
        c.Check(vrep2.cert == XM_CERT_INCONCLUSIVE, "校验：不通过时结论为不可判定");

        // 自报目标值为 NaN ⇒ 跳过第 1 步（其余照做）
        XmOptimVerifyReport vrep3 = {};
        vrep3.structSize = sizeof(XmOptimVerifyReport);
        vreq.reportedObjective = std::numeric_limits<double>::quiet_NaN();
        c.Status(XmOptim_VerifyResult(&vreq, &vrep3), XM_OK, "校验：自报值为 NaN 时复核完成");
        c.Near("校验：自报值为 NaN 时不比对目标值", vrep3.objectiveDiff, -1.0, 0.0,
               "未比对时的约定值为 −1（精确值）");
        c.Check(vrep3.passed == 0u, "校验：跳过目标值比对后其余三项照做");
    }

    // 一阶抽查：KKT 残差达标但存在下降方向 ⇒ 不通过
    {
        Ctx pctx2;
        pctx2.q = 1.0;
        pctx2.b = -1.0; // f(x) = 0.5(x₀²+x₁²) − (x₀+x₁)，∇f(0,0) = (−1,−1)
        XmOptimProblem pprob2 = {};
        FillUnconstrained(&pprob2, &pctx2, 2);
        XmOptimCriteria pcrit = crit;
        pcrit.kktTol = 1.2; // ‖∇f‖_inf = 1 ≤ 1.2 ⇒ KKT 项通过
        const double xp[2] = {0.0, 0.0};
        XmOptimVerifyRequest preq = {};
        preq.structSize = sizeof(XmOptimVerifyRequest);
        preq.problem = &pprob2;
        preq.criteria = &pcrit;
        preq.x = xp;
        preq.reportedObjective = std::numeric_limits<double>::quiet_NaN();
        XmOptimVerifyReport prep = {};
        prep.structSize = sizeof(XmOptimVerifyReport);
        c.Status(XmOptim_VerifyResult(&preq, &prep), XM_OK, "校验：一阶抽查的复核完成");
        c.Check(prep.passed == 0u, "校验：存在下降方向时不通过复核");
        c.Check(prep.reason == XM_STOP_VERIFY_FIRSTORDER, "校验：一阶抽查不通过的原因可区分");
        c.Near("校验：一阶抽查的下降幅度", prep.firstOrderDeficit, std::sqrt(2.0), 1e-12,
               "方向 (1,1)/√2 的下降幅度 = √2（精确值）");
    }

    // 校验的负路径
    {
        XmOptimVerifyReport vrep4 = {};
        vrep4.structSize = sizeof(XmOptimVerifyReport);
        vrep4.passed = 1u;
        c.Status(XmOptim_VerifyResult(nullptr, &vrep4), XM_BAD_PARAM, "校验：空请求判坏参数");
        c.Check(vrep4.passed == 1u, "校验：失败路径不写报告出参");
    }

    // ── 跨后端比对：只比目标值与违反量，不比对解向量 ─────────────────────────
    {
        Ctx flatCtx;
        flatCtx.kind = kFlat; // f(x) = 0.5·x₀² ⇒ 驻点集是一条直线
        XmOptimProblem flatProb = {};
        FillUnconstrained(&flatProb, &flatCtx, 2);
        const double xflatA[2] = {0.0, 5.0};
        const double xflatB[2] = {0.0, -3.0};
        XmOptimVerifyRequest fa = {};
        fa.structSize = sizeof(XmOptimVerifyRequest);
        fa.problem = &flatProb;
        fa.criteria = &crit;
        fa.x = xflatA;
        fa.reportedObjective = 0.0;
        XmOptimVerifyReport ra = {};
        ra.structSize = sizeof(XmOptimVerifyReport);
        c.Status(XmOptim_VerifyResult(&fa, &ra), XM_OK, "跨后端：第一个解的复核完成");
        XmOptimVerifyRequest fb = fa;
        fb.x = xflatB;
        XmOptimVerifyReport rb = {};
        rb.structSize = sizeof(XmOptimVerifyReport);
        c.Status(XmOptim_VerifyResult(&fb, &rb), XM_OK, "跨后端：第二个解的复核完成");
        c.Check((ra.passed == 1u) && (rb.passed == 1u),
                "跨后端：不同解向量在同一目标值下都通过（不比对解向量）");
        c.Near("跨后端：两个解的目标值相同", ra.objective, rb.objective, 0.0, "同一目标函数的同一目标值");
        c.Check(ra.feasibility == 0.0 && rb.feasibility == 0.0, "跨后端：两个解的违反量都为零");
    }

    // ── 本构建的后端能力声明 ─────────────────────────────────────────────────
    {
        XmOptimSolverCaps caps = {};
        caps.structSize = sizeof(XmOptimSolverCaps);
        caps.supportsBounds = 1u;
        c.Status(XmOptim_SolverCapability(&caps), XM_UNSUPPORTED, "能力：本构建未编入任何优化后端");
        c.Check(caps.supportsBounds == 1u, "能力：查询失败时不写能力出参");
    }

    return c.Report("OptimSolver");
}
