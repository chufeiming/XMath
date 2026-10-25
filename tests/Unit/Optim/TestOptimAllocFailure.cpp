/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestOptimAllocFailure.cpp
 *  模块:   tests/Unit/Optim（L5 优化） / allocfailure（分配失败处置的套件）
 *  职责:   断言「层内临时缓冲分配失败 ⇒ 返回 XM_OOM 而非终止进程」，且失败路径
 *          不写任何出参（22 篇 §3.1）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 分配失败必须被处理成返回码，而不是进程终止**（25 篇 §3「分配失败必须
 *      被处理：`XM_OOM` 是正常返回码，不是异常（异常已禁）」；28 篇 D-50 ④）：本仓
 *      以 `-fno-exceptions` 构建 ⇒ 若层内用会抛异常的动态容器，分配失败会走
 *      `std::terminate` ⇒ **进程终止**，调用方拿不到任何状态码。本套件注入一个
 *      "任何分配都失败"的分配器，把这件事钉成**可判定断言**。
 *
 *      **R2 这条断言同时是"层内零会抛异常的容器"的回归防线**：注入点
 *      `XmMem_SetAllocator` 只影响 Core 的 `XmMem_*` / `XmArena_*`；若某处退回
 *      `std::vector`（走全局 `operator new`，不受注入影响），本套件的"应返回
 *      `XM_OOM`"会**失败** ⇒ 层内缓冲一旦退回容器，本套件当场红。
 *
 *      **R3 分配器是进程级写 ⇒ 本套件必须串行，且还原必须由 RAII 守卫完成**：
 *      `XmMem_SetAllocator` 改的是**进程级全局**（`XMath/Core/Mem.h` 的 @note）
 *      ⇒ ① 本套件**不得**与其它套件并行执行（当前 `xmath_tests` 单进程串行跑套件
 *      ⇒ 满足）；② 还原**不得**用裸 `if` 分支 —— 断言失败时会把失败分配器留在全局
 *      ⇒ 污染其后所有套件 ⇒ 还原放在守卫对象的**析构**里（无条件执行）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Core/Mem.h、XMath/Core/Precision.h、
 *          XMath/Core/Status.h、XMath/Optim/Constraint.h、XMath/Optim/Objective.h、
 *          XMath/Optim/Residual.h、XMath/Optim/Solver.h、XMath/Optim/Verify.h
 *  导出:   XmTest_OptimAllocFailure_Run
 *  不变量: ① 套件返回 0 ⇒ 全部断言通过；② 无论断言是否失败，退出本套件时
 *          分配器已还原为默认分配器
 *  线程:   单线程（单元层；且必须串行于其它套件，见说明段 R3）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev2  **补"解析梯度入口的 XM_OOM"断言**（22 篇 §3.1；26 篇
 *                        A-171 的 **P3** 整改给 `XmOptim_Gradient` 引入了层内工作区
 *                        ⇒ 解析来源**新增**一条可达失败码 `XM_OOM` ⇒ 公共头的
 *                        `@retval XM_OOM` 必须有在册断言支撑）⇒ 断言：失败分配器
 *                        下解析来源返回 `XM_OOM`、`g` / `err` 出参**逐字节**未被
 *                        改动、且**梯度回调根本没被调用**。
 *      2026-10-23  rev1  初版（分配失败 ⇒ XM_OOM 的在册回归断言）
 *============================================================================*/
#include <cstdint>
#include <cstring>

#include "Framework/Case.h"

#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include "XMath/Optim/Constraint.h"
#include "XMath/Optim/Objective.h"
#include "XMath/Optim/Residual.h"
#include "XMath/Optim/Solver.h"
#include "XMath/Optim/Verify.h"

extern "C" int XmTest_OptimAllocFailure_Run(void);

namespace {

/// 失败的分配器：任何非零大小的申请都返回 NULL
/// @note 释放路径（size == 0）同样返回 NULL：失败分配器下**没有任何块**需要释放
void* FailingAlloc(void* ptr, size_t size, void* user)
{
    (void)ptr;
    (void)user;
    if (size == 0u) {
        return nullptr; /* 释放路径：无块可放 */
    }
    return nullptr;     /* 分配路径：一律失败 */
}

/// 分配器守卫：构造时装上失败分配器，析构时**无条件**还原默认分配器
/// @note 还原放在析构里（而不是裸 `if` 分支）⇒ 断言失败时也会还原（说明段 R3）
class AllocGuard {
public:
    AllocGuard()
    {
        (void)XmMem_SetAllocator(&FailingAlloc, nullptr);
    }

    ~AllocGuard()
    {
        (void)XmMem_SetAllocator(nullptr, nullptr);
    }

    AllocGuard(const AllocGuard&) = delete;
    AllocGuard& operator=(const AllocGuard&) = delete;
};

/// 出参的哨兵字节模式：0x5A（非 0 ⇒ 与"被写成 0"可区分）
constexpr uint8_t kOutParamPattern = 0x5Au;

/// 把一段内存填成哨兵字节模式（含结构体的填充字节 ⇒ 逐字节可比）
void FillPattern(void* p, size_t n)
{
    std::memset(p, kOutParamPattern, n);
}

/// 两段内存是否**逐字节**相同（22 篇 §3.1「失败不写出参」的判定口径）
bool SameBytes(const void* a, const void* b, size_t n)
{
    return std::memcmp(a, b, n) == 0;
}

/// 上下文：目标 / 约束回调与 mock 后端的参数载体
struct Ctx {
    double q = 2.0;          ///< 二次项系数
    double b = -3.0;         ///< 一次项系数
    int64_t evals = 0;       ///< 目标求值次数
    int64_t backendCalls = 0;///< mock 后端被调用的次数
    double solution[2] = {1.5, 1.5}; ///< mock 后端写出的候选解（f 的驻点）
};

/// 目标求值：f(x) = Σ(0.5·q·xᵢ² + b·xᵢ)
XmStatus CtxEval(const double* x, int64_t n, double* f, void* userData)
{
    Ctx* c = static_cast<Ctx*>(userData);
    double s = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        s += 0.5 * c->q * x[i] * x[i] + c->b * x[i];
    }
    *f = s;
    ++c->evals;
    return XM_OK;
}

/// 复数目标求值：f 的解析延拓（复步长梯度用它）
XmStatus CtxEvalC(const double* xr, const double* xi, int64_t n, double* fr, double* fi, void* userData)
{
    Ctx* c = static_cast<Ctx*>(userData);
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

/// 解析梯度：∇f(x) = q·x + b（与目标求值严格一致 ⇒ 梯度一致性自检必过）
XmStatus CtxGrad(const double* x, int64_t n, double* g, void* userData)
{
    Ctx* c = static_cast<Ctx*>(userData);
    for (int64_t i = 0; i < n; ++i) {
        g[i] = c->q * x[i] + c->b;
    }
    ++c->evals;
    return XM_OK;
}

/// 约束求值：c₀(x) = 0（恒满足 ⇒ 违反量为 0）
XmStatus CtxConEval(const double* x, int64_t n, double* c, void* userData)
{
    (void)x;
    (void)n;
    (void)userData;
    c[0] = 0.0;
    return XM_OK;
}

/// 填一份合法的**一般非线性约束**问题（n = 2，m = 1）
/// @note `evaluateC` 留空 ⇒ `XmOptim_Solve` 的梯度一致性自检被跳过（先不引入
///       复数求值这条变量，保持每个断言只验一件事）
void FillGeneralProblem(XmOptimProblem* p, Ctx* ctx)
{
    std::memset(p, 0, sizeof(*p));
    p->structSize = sizeof(XmOptimProblem);
    p->n = 2;
    p->objective.structSize = sizeof(XmOptimObjective);
    p->objective.n = 2;
    p->objective.evaluate = &CtxEval;
    p->objective.evaluateC = &CtxEvalC;
    p->objective.gradient = &CtxGrad;
    p->objective.userData = ctx;
    p->objective.gradSource = static_cast<uint8_t>(XM_GRAD_ANALYTIC);
    p->constraintKind = XM_CONSTR_GENERAL;
    p->m = 1;
    p->constraint.structSize = sizeof(XmOptimConstraint);
    p->constraint.m = 1;
    p->constraint.evaluate = &CtxConEval;
    p->constraint.jacobian = nullptr;
    p->constraint.userData = ctx;
}

/// 填一份合法的**无约束**问题（n = 2；供求解器对接用例）
void FillUnconstrainedProblem(XmOptimProblem* p, Ctx* ctx)
{
    std::memset(p, 0, sizeof(*p));
    p->structSize = sizeof(XmOptimProblem);
    p->n = 2;
    p->objective.structSize = sizeof(XmOptimObjective);
    p->objective.n = 2;
    p->objective.evaluate = &CtxEval;
    p->objective.evaluateC = nullptr; /* 跳过梯度一致性自检 */
    p->objective.gradient = &CtxGrad;
    p->objective.userData = ctx;
    p->objective.gradSource = static_cast<uint8_t>(XM_GRAD_ANALYTIC);
    p->constraintKind = XM_CONSTR_NONE;
    p->m = 0;
}

/// 填一份合法的判据（阈值与默认值一致 ⇒ `XmOptim_CriteriaValidate` 必过）
void FillCriteria(XmOptimCriteria* c)
{
    std::memset(c, 0, sizeof(*c));
    c->structSize = sizeof(XmOptimCriteria);
    c->requireKkt = 0u;
    c->gradTol = 1e-8;
    c->stepTol = 1e-8;
    c->fTol = 1e-12;
    c->kktTol = 1e-8;
    c->feasibilityTol = 1e-10;
    c->maxIterations = 1000;
    c->maxEval = 100000;
    c->stallWindow = 5;
    c->timeoutSeconds = 3600.0;
}

/// mock 后端的能力声明（全部支持）
XmStatus MockCaps(XmOptimSolverCaps* caps)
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

/// mock 后端的求解回调：写出驻点解并自报目标值
XmStatus MockSolve(const XmOptimProblem* p, const XmOptimCriteria* c, const XmOptimSolverOpts* o,
                    double* x, XmOptimResult* r)
{
    (void)c;
    (void)o;
    Ctx* ctx = static_cast<Ctx*>(p->objective.userData);
    ++ctx->backendCalls;
    for (int64_t i = 0; i < p->n; ++i) {
        x[i] = ctx->solution[i];
    }
    double f = 0.0;
    const XmStatus st = p->objective.evaluate(x, p->n, &f, p->objective.userData);
    if (st != XM_OK) {
        return st;
    }
    r->residual.objective = f;
    r->residual.reason = XM_STOP_NONE;
    r->residual.stepNorm = 0.0;
    r->residual.fChange = 0.0;
    r->residual.iterations = 3;
    r->residual.evaluations = 7;
    r->fillNonzeros = -1;
    return XM_OK;
}

/// 填一份后端 vtable
void FillVtable(XmOptimSolverVtable* vt)
{
    std::memset(vt, 0, sizeof(*vt));
    vt->structSize = sizeof(XmOptimSolverVtable);
    vt->capability = &MockCaps;
    vt->solve = &MockSolve;
    vt->release = nullptr;
}

/// 把残差诊断量填成哨兵字节模式，并把其中的枚举字段回写成**合法**枚举值
/// @note 枚举字段若留着 0x5A5A5A5A 就是**越界枚举值**（UBSan 的 -fsanitize=enum
///       会报）⇒ 必须回写；回写之后才取快照，其余字节保持哨兵模式
void FillResidualPattern(XmOptimResidual* res)
{
    FillPattern(res, sizeof(*res));
    res->reason = XM_STOP_NONE;
}

/// 把校验报告填成哨兵字节模式，并把其中的枚举字段回写成合法枚举值
void FillReportPattern(XmOptimVerifyReport* rep)
{
    FillPattern(rep, sizeof(*rep));
    rep->reason = XM_STOP_NONE;
    rep->cert = XM_CERT_UNVERIFIED;
}

/// 把求解结果填成哨兵字节模式，并把其中的枚举字段回写成合法枚举值
void FillResultPattern(XmOptimResult* r)
{
    FillPattern(r, sizeof(*r));
    r->residual.reason = XM_STOP_NONE;
    r->cert = XM_CERT_UNVERIFIED;
}

} /* namespace */

extern "C" int XmTest_OptimAllocFailure_Run(void)
{
    xmt::Case c;

    Ctx ctx;
    XmOptimProblem prob = {};
    FillGeneralProblem(&prob, &ctx);
    XmOptimCriteria crit = {};
    FillCriteria(&crit);
    const double x[2] = {0.5, -0.5};

    // ── ① 三个必测入口：分配失败 ⇒ XM_OOM，且不写任何出参 ─────────────────────
    {
        AllocGuard guard; /* 失败分配器生效中；离开本块自动还原 */

        // ①-1 XmOptim_ConstraintViolation
        double violation = 0.0;
        XmErrBound err;
        FillPattern(&violation, sizeof violation);
        FillPattern(&err, sizeof err);
        const XmErrBound errSnap = err;
        const double violationSnap = violation;
        c.Status(XmOptim_ConstraintViolation(&prob, x, &violation, &err), XM_OOM,
                 "分配失败：约束违反量入口返回 XM_OOM（不终止进程）");
        c.Check(SameBytes(&violation, &violationSnap, sizeof violation),
                "分配失败：约束违反量入口不写 violation 出参");
        c.Check(SameBytes(&err, &errSnap, sizeof err),
                "分配失败：约束违反量入口不写 err 出参");

        // ①-2 XmOptim_KktResidual
        double kkt = 0.0;
        FillPattern(&kkt, sizeof kkt);
        FillPattern(&err, sizeof err);
        const XmErrBound errSnap2 = err;
        const double kktSnap = kkt;
        c.Status(XmOptim_KktResidual(&prob, x, &kkt, &err), XM_OOM,
                 "分配失败：KKT 残差入口返回 XM_OOM（不终止进程）");
        c.Check(SameBytes(&kkt, &kktSnap, sizeof kkt),
                "分配失败：KKT 残差入口不写 kkt 出参");
        c.Check(SameBytes(&err, &errSnap2, sizeof err),
                "分配失败：KKT 残差入口不写 err 出参");

        // ①-3 XmOptim_ComputeResidual
        XmOptimHistory hist;
        std::memset(&hist, 0, sizeof hist);
        hist.structSize = sizeof(XmOptimHistory);
        XmOptimResidual res = {};
        FillResidualPattern(&res);
        FillPattern(&err, sizeof err);
        const XmErrBound errSnap3 = err;
        const XmOptimResidual resSnap = res;
        c.Status(XmOptim_ComputeResidual(&prob, x, &hist, &res, &err), XM_OOM,
                 "分配失败：残差入口返回 XM_OOM（不终止进程）");
        c.Check(SameBytes(&res, &resSnap, sizeof res),
                "分配失败：残差入口不写 res 出参");
        c.Check(SameBytes(&err, &errSnap3, sizeof err),
                "分配失败：残差入口不写 err 出参");
    }
    /* ↑ 离开作用域 ⇒ 守卫析构 ⇒ 分配器已还原（说明段 R3） */

    // ── ② 追加覆盖的入口（每个都逐个实测） ─────────────────────────────────
    {
        AllocGuard guard;

        // ②-1 XmOptim_CheckGradient
        XmOptimGradientCheck chk = {};
        FillPattern(&chk, sizeof chk);
        const XmOptimGradientCheck chkSnap = chk;
        c.Status(XmOptim_CheckGradient(&prob.objective, x, prob.n, 1e-6, &chk), XM_OOM,
                 "分配失败：梯度一致性自检入口返回 XM_OOM（不终止进程）");
        c.Check(SameBytes(&chk, &chkSnap, sizeof chk),
                "分配失败：梯度一致性自检入口不写 check 出参");

        // ②-2 XmOptim_Gradient（数值微分来源 ⇒ 层内要取探测向量）
        XmOptimObjective numObj = prob.objective;
        numObj.gradSource = static_cast<uint8_t>(XM_GRAD_NUMERIC);
        numObj.gradient = nullptr;
        double g[2] = {0.0, 0.0};
        XmErrBound gErr;
        FillPattern(g, sizeof g);
        FillPattern(&gErr, sizeof gErr);
        const XmErrBound gErrSnap = gErr;
        const double gSnap[2] = {g[0], g[1]};
        c.Status(XmOptim_Gradient(&numObj, x, prob.n, g, &gErr), XM_OOM,
                 "分配失败：数值微分梯度入口返回 XM_OOM（不终止进程）");
        c.Check(SameBytes(g, gSnap, sizeof g),
                "分配失败：数值微分梯度入口不写 g 出参");
        c.Check(SameBytes(&gErr, &gErrSnap, sizeof gErr),
                "分配失败：数值微分梯度入口不写 err 出参");

        // ②-2b XmOptim_Gradient（**解析**来源 ⇒ 层内工作区也要取内存）
        //   ★ 解析来源此前**不分配**任何层内缓冲 ⇒ 不可能返回 XM_OOM；
        //     26 篇 A-171 的 P3 整改（"把调用方缓冲交给下层写" ⇒ 改走层内工作区）
        //     给它**新增**了一条可达失败码 ⇒ 公共头的 `@retval XM_OOM` 必须有
        //     在册断言支撑（否则那只是没有测试承诺的公共面扩大）。
        {
            const int64_t evalsBefore = ctx.evals;
            double gAna[2] = {0.0, 0.0};
            XmErrBound gAnaErr;
            FillPattern(gAna, sizeof gAna);
            FillPattern(&gAnaErr, sizeof gAnaErr);
            const XmErrBound gAnaErrSnap = gAnaErr;
            const double gAnaSnap[2] = {gAna[0], gAna[1]};
            c.Status(XmOptim_Gradient(&prob.objective, x, prob.n, gAna, &gAnaErr), XM_OOM,
                     "分配失败：解析梯度入口返回 XM_OOM（不终止进程）");
            c.Check(SameBytes(gAna, gAnaSnap, sizeof gAna),
                    "分配失败：解析梯度入口不写 g 出参");
            c.Check(SameBytes(&gAnaErr, &gAnaErrSnap, sizeof gAnaErr),
                    "分配失败：解析梯度入口不写 err 出参");
            c.Check(ctx.evals == evalsBefore,
                    "分配失败：解析梯度入口在工作区分配失败时不调用梯度回调");
        }

        // ②-3 XmOptim_VerifyResult
        XmOptimVerifyRequest vreq;
        std::memset(&vreq, 0, sizeof vreq);
        vreq.structSize = sizeof(XmOptimVerifyRequest);
        vreq.problem = &prob;
        vreq.criteria = &crit;
        vreq.x = x;
        vreq.reportedObjective = 0.0;
        XmOptimVerifyReport vrep = {};
        FillReportPattern(&vrep);
        const XmOptimVerifyReport vrepSnap = vrep;
        c.Status(XmOptim_VerifyResult(&vreq, &vrep), XM_OOM,
                 "分配失败：结果校验入口返回 XM_OOM（不终止进程）");
        c.Check(SameBytes(&vrep, &vrepSnap, sizeof vrep),
                "分配失败：结果校验入口不写 report 出参");

        // ②-4 XmOptim_Solve
        Ctx sctx;
        XmOptimProblem sprob = {};
        FillUnconstrainedProblem(&sprob, &sctx);
        XmOptimSolverVtable vt = {};
        FillVtable(&vt);
        XmOptimSolverOpts sopts;
        std::memset(&sopts, 0, sizeof sopts);
        sopts.structSize = sizeof(XmOptimSolverOpts);
        sopts.requireTripleStop = 1u;
        double xsol[2] = {0.0, 0.0};
        XmOptimResult sres = {};
        FillResultPattern(&sres);
        XmOptimStopReason sreason = XM_STOP_MAX_ITER;
        XmOptimSolveRequest sreq;
        std::memset(&sreq, 0, sizeof sreq);
        sreq.structSize = sizeof(XmOptimSolveRequest);
        sreq.vtable = &vt;
        sreq.problem = &sprob;
        sreq.criteria = &crit;
        sreq.solverOpts = &sopts;
        sreq.x = xsol;
        sreq.reasonOut = &sreason;
        FillPattern(xsol, sizeof xsol);
        const double xsolSnap[2] = {xsol[0], xsol[1]};
        const XmOptimResult sresSnap = sres;
        c.Status(XmOptim_Solve(&sreq, &sres), XM_OOM,
                 "分配失败：求解调度入口返回 XM_OOM（不终止进程）");
        c.Check(SameBytes(xsol, xsolSnap, sizeof xsol),
                "分配失败：求解调度入口不写 x 出参（解不落盘）");
        c.Check(SameBytes(&sres, &sresSnap, sizeof sres),
                "分配失败：求解调度入口不写 result 出参");
        c.Check(sreason == XM_STOP_NONE,
                "分配失败：求解调度入口在失败路径写停止原因（唯一诊断出口）");
        c.Check(sctx.backendCalls == 0,
                "分配失败：分配失败发生在调用后端之前（后端未被调用）");
    }

    // ── ③ 还原分配器后行为复原（证明失败确由"分配"造成） ─────────────────────
    {
        double violation = 0.0;
        XmErrBound err;
        std::memset(&err, 0, sizeof err);
        c.Status(XmOptim_ConstraintViolation(&prob, x, &violation, &err), XM_OK,
                 "复原：还原分配器后约束违反量入口重新返回 XM_OK");
        c.Near("复原：还原分配器后 violation 出参被正确写出", violation, 0.0, 1e-15,
               "约束值恒为 0 且无上下界 ⇒ 违反量恒为 0");

        double kkt = 0.0;
        c.Status(XmOptim_KktResidual(&prob, x, &kkt, &err), XM_OK,
                 "复原：还原分配器后 KKT 残差入口重新返回 XM_OK");
        c.Check(Xm_IsFinite(kkt), "复原：还原分配器后 kkt 出参被正确写出");

        XmOptimHistory hist;
        std::memset(&hist, 0, sizeof hist);
        hist.structSize = sizeof(XmOptimHistory);
        XmOptimResidual res = {};
        std::memset(&res, 0, sizeof res);
        c.Status(XmOptim_ComputeResidual(&prob, x, &hist, &res, &err), XM_OK,
                 "复原：还原分配器后残差入口重新返回 XM_OK");
        c.Check(res.structSize == sizeof(XmOptimResidual),
                "复原：还原分配器后 res 出参被正确写出");

        XmOptimGradientCheck chk = {};
        std::memset(&chk, 0, sizeof chk);
        c.Status(XmOptim_CheckGradient(&prob.objective, x, prob.n, 1e-6, &chk), XM_OK,
                 "复原：还原分配器后梯度一致性自检重新返回 XM_OK");
        c.Check(chk.evaluations > 0, "复原：还原分配器后 check 出参被正确写出");

        XmOptimObjective numObj = prob.objective;
        numObj.gradSource = static_cast<uint8_t>(XM_GRAD_NUMERIC);
        numObj.gradient = nullptr;
        double g[2] = {0.0, 0.0};
        XmErrBound gErr;
        std::memset(&gErr, 0, sizeof gErr);
        c.Status(XmOptim_Gradient(&numObj, x, prob.n, g, &gErr), XM_OK,
                 "复原：还原分配器后数值微分梯度入口重新返回 XM_OK");
        c.Near("复原：还原分配器后 g 出参被正确写出（分量 0）", g[0], -2.0, 1e-12,
               "复步长梯度：截断 O(h²) 且无相消 ⇒ 相对误差在 1e-12 内");
        c.Near("复原：还原分配器后 g 出参被正确写出（分量 1）", g[1], -4.0, 1e-12,
               "复步长梯度：截断 O(h²) 且无相消 ⇒ 相对误差在 1e-12 内");

        XmOptimVerifyRequest vreq;
        std::memset(&vreq, 0, sizeof vreq);
        vreq.structSize = sizeof(XmOptimVerifyRequest);
        vreq.problem = &prob;
        vreq.criteria = &crit;
        vreq.x = x;
        vreq.reportedObjective = 0.0;
        XmOptimVerifyReport vrep = {};
        std::memset(&vrep, 0, sizeof vrep);
        c.Status(XmOptim_VerifyResult(&vreq, &vrep), XM_OK,
                 "复原：还原分配器后结果校验入口重新返回 XM_OK");
        c.Check(vrep.structSize == sizeof(XmOptimVerifyReport),
                "复原：还原分配器后 report 出参被正确写出");

        Ctx sctx;
        XmOptimProblem sprob = {};
        FillUnconstrainedProblem(&sprob, &sctx);
        XmOptimSolverVtable vt = {};
        FillVtable(&vt);
        XmOptimSolverOpts sopts;
        std::memset(&sopts, 0, sizeof sopts);
        sopts.structSize = sizeof(XmOptimSolverOpts);
        sopts.requireTripleStop = 1u;
        double xsol[2] = {0.0, 0.0};
        XmOptimResult sres = {};
        std::memset(&sres, 0, sizeof sres);
        XmOptimStopReason sreason = XM_STOP_NONE;
        XmOptimSolveRequest sreq;
        std::memset(&sreq, 0, sizeof sreq);
        sreq.structSize = sizeof(XmOptimSolveRequest);
        sreq.vtable = &vt;
        sreq.problem = &sprob;
        sreq.criteria = &crit;
        sreq.solverOpts = &sopts;
        sreq.x = xsol;
        sreq.reasonOut = &sreason;
        c.Status(XmOptim_Solve(&sreq, &sres), XM_OK,
                 "复原：还原分配器后求解调度入口重新返回 XM_OK");
        c.Check(sctx.backendCalls == 1, "复原：还原分配器后后端被调用了一次");
        c.Near("复原：还原分配器后 x 出参被正确写出（分量 0）", xsol[0], 1.5, 1e-15,
               "后端候选解逐字复制到调用方缓冲");
        c.Near("复原：还原分配器后 x 出参被正确写出（分量 1）", xsol[1], 1.5, 1e-15,
               "后端候选解逐字复制到调用方缓冲");

        // 分配器确已还原：直接经 Core 申请一块内存应当成功
        void* raw = nullptr;
        c.Status(XmMem_Alloc(64u, &raw), XM_OK, "复原：默认分配器已还原（Core 申请成功）");
        c.Check(raw != nullptr, "复原：默认分配器已还原（申请得到非空指针）");
        XmMem_Free(raw);
    }

    // ── ④ 对照：不做库内分配的入口不受失败分配器影响 ─────────────────────────
    {
        AllocGuard guard;
        double cv[1] = {0.0};
        XmErrBound err;
        std::memset(&err, 0, sizeof err);
        c.Status(XmOptim_ConstraintValues(&prob, x, cv, &err), XM_OK,
                 "对照：约束值入口不做库内分配（出参由调用方提供）⇒ 注入失败分配器仍返回 XM_OK");
    }

    return c.Report("OptimAllocFailure");
}
