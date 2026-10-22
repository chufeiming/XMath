/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SolverAdapter.cpp
 *  模块:   optim（L5 优化） / solver（求解器对接与结果提交的实现）
 *  职责:   能力门控、状态码映射、三重判停下发、独立校验与事务提交
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 结果必须经独立校验才可提交**：后端声称收敛**不被采信**；本层用**自己的
 *      回调**重算目标值 / 违反量 / KKT 残差并做一阶抽查 ⇒ 校验不过 ⇒ 返回
 *      `XM_CONVERGENCE` 且 **`x` 不写出参**（09 篇 §4.6 的"校验失败不落盘"）。
 *
 *      **R2 解先落暂存缓冲**：后端写进的是本层的暂存缓冲，只有在校验通过后才复制
 *      到调用方的缓冲 ⇒ "校验失败"与"写了一半的解"在结构上不可能出现。
 *
 *      **R3 三重判停由本层强制**：一阶方法不做整数步判定 ⇒ 只设 eps_abs / eps_rel
 *      / 超时之一可能**静默返回非最优解** ⇒ `requireTripleStop` 打开时本层强制
 *      三项齐备（绝对 / 相对容差由 `fTol` / `kktTol` 派生，超时由判据派生）。
 *
 *      **R4 解的暂存缓冲取自 Arena**：长度等于问题维数 n（调用方给定，**无固定
 *      上界** ⇒ 不能靠"限死维度"让分配失败不可达）⇒ 走 28 篇 D-45 ③：经 Core 的
 *      分配原语取内存、显式判失败、返回 `XM_OOM` 且 `x` 与 `r` **均不写出参**。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/precision、core/status、optim/solver、optim/verify、optim/internal
 *  导出:   XmOptim_SolverCapability、XmOptim_Solve
 *  不变量: ① 失败时 `x` 与 `r` **不被本层写入**；② 成功时 `r->err` 恒为
 *          +inf / +inf、`r->cert != XM_CERT_EXACT`；③ 自动微分模式恒返回
 *          XM_UNSUPPORTED 且**不调用后端**
 *  线程:   immutable（纯调度；不持有全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev2  解的暂存缓冲改走 Core 的作用域 Arena（分配失败 ⇒ XM_OOM，
 *                        绝不终止进程；且 x 与 r 均不写出参）
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第二批 —— 求解器对接的实现）
 *============================================================================*/
#include "XMath/Optim/Solver.h"

#include "XMath/Optim/Verify.h"

#include "Optim/Internal/XmI_Optim.h"

#include <cmath>
#include <limits>

namespace {

/// 写停止原因（失败路径的唯一诊断出口）
void SetReason(XmOptimStopReason* reasonOut, XmOptimStopReason reason)
{
    if (reasonOut != nullptr) {
        *reasonOut = reason;
    }
}

/// 读取调用方下发的后端参数，并转成本层要下发给后端的参数
/// @param[in]  o   调用方填的参数；可为 NULL（⇒ 用本层默认下发值）
/// @param[out] out 本层下发给后端的参数
/// @return XmStatus 读取成功返回 XM_OK。
/// @note 形参是**直接绑定**（不是 `req->solverOpts` 这种嵌套成员指针）⇒ 每个字段的
///       消费点在本函数体内可见（"调用方填了 ⇒ 实现必须消费"，22 篇 §3.1）。
/// @note 默认下发值：`requireTripleStop = 1`（三重判停由本层强制派生，§4.6），
///       其余留空（<= 0 ⇒ 由判据派生或由后端自定）。
XmStatus ReadBackendOpts(const XmOptimSolverOpts* o, XmOptimSolverOpts* out)
{
    out->structSize = sizeof(XmOptimSolverOpts);
    out->requireTripleStop = 1u;
    out->reuseSetup = 0u;
    out->maxIterations = 0;
    out->epsAbs = 0.0;
    out->epsRel = 0.0;
    out->timeoutSeconds = 0.0;
    if (o == nullptr) {
        return XM_OK;
    }
    if (!xm::optim::StructSizeOk(o->structSize, sizeof(XmOptimSolverOpts))) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::ReservedZero(o->reserved, 7)) {
        return XM_BAD_PARAM;
    }
    out->requireTripleStop = o->requireTripleStop;
    out->reuseSetup = o->reuseSetup;
    out->maxIterations = o->maxIterations;
    out->epsAbs = o->epsAbs;
    out->epsRel = o->epsRel;
    out->timeoutSeconds = o->timeoutSeconds;
    return XM_OK;
}

} /* namespace */

extern "C" XmStatus XmOptim_SolverCapability(XmOptimSolverCaps* caps)
{
    if (caps == nullptr) {
        return XM_BAD_PARAM;
    }
    /* 本层**不实现任何求解器**（00 篇 §1.3）⇒ 本构建没有任何优化后端 ⇒ 恒返回
     * XM_UNSUPPORTED，且**不写** caps（失败不写出参，22 篇 §3.1）。 */
    return XM_UNSUPPORTED;
}

extern "C" XmStatus XmOptim_Solve(const XmOptimSolveRequest* req, XmOptimResult* r)
{
    if ((req == nullptr) || (r == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::StructSizeOk(req->structSize, sizeof(XmOptimSolveRequest))) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::ReservedZero(req->reserved, 7)) {
        return XM_BAD_PARAM;
    }
    if ((req->problem == nullptr) || (req->criteria == nullptr) || (req->x == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmOptimProblem* p = req->problem;
    const XmOptimCriteria* c = req->criteria;

    XmStatus st = XmOptim_ValidateProblem(p);
    if (st != XM_OK) {
        return st;
    }
    st = XmOptim_CriteriaValidate(c);
    if (st != XM_OK) {
        return st;
    }
    XmOptimSolverOpts outOpts = {};
    st = ReadBackendOpts(req->solverOpts, &outOpts);
    if (st != XM_OK) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return st;
    }

    /* ① 自动微分梯度模式恒不可用（28 篇 D-15）：**在调用后端之前**就拒绝，
     *    绝不静默回退到数值微分，也绝不进入迭代。 */
    if (p->objective.gradSource == XM_GRAD_AUTO) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return XM_UNSUPPORTED;
    }
    /* `gradSource` 是 uint8_t 字段：越界值在**整数域**先判掉（把越界整数转成
     * 枚举是未定义行为，UBSan 的 -fsanitize=enum 会当场报）⇒ 语义与"非法枚举值"
     * 分支一致（XM_BAD_PARAM）。 */
    if (p->objective.gradSource > static_cast<uint8_t>(XM_GRAD_AUTO)) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return XM_BAD_PARAM;
    }
    st = XmOptim_GradSourceSupported(static_cast<XmGradSource>(p->objective.gradSource),
                                      &p->objective);
    if (st != XM_OK) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return st;
    }

    /* ② 后端 vtable */
    if (req->vtable == nullptr) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return XM_NOT_IMPLEMENTED;
    }
    if (!xm::optim::StructSizeOk(req->vtable->structSize, sizeof(XmOptimSolverVtable))) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return XM_BAD_PARAM;
    }
    if (req->vtable->solve == nullptr) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return XM_NOT_IMPLEMENTED;
    }
    if (req->vtable->capability == nullptr) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return XM_BAD_PARAM;
    }

    /* ③ 能力门控：问题类型与后端能力不匹配 ⇒ XM_UNSUPPORTED */
    XmOptimSolverCaps caps = {};
    caps.structSize = sizeof(XmOptimSolverCaps);
    st = req->vtable->capability(&caps);
    if (st != XM_OK) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return st;
    }
    if (!xm::optim::StructSizeOk(caps.structSize, sizeof(XmOptimSolverCaps))) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return XM_BAD_PARAM;
    }
    if (!xm::optim::ReservedZero(caps.reserved, 9)) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return XM_BAD_PARAM;
    }
    if ((p->constraintKind == XM_CONSTR_BOUNDS) && (caps.supportsBounds == 0u)) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return XM_UNSUPPORTED;
    }
    if ((p->constraintKind == XM_CONSTR_GENERAL) &&
        ((caps.supportsNonlinear == 0u) || (caps.supportsLinearOnly != 0u))) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return XM_UNSUPPORTED;
    }
    if ((p->constraintKind == XM_CONSTR_GENERAL) && (caps.suppliesJacobian == 0u) &&
        (p->constraint.jacobian == nullptr)) {
        /* 后端不提供雅可比且调用方也没给 ⇒ 无法构造 KKT 系统 */
        SetReason(req->reasonOut, XM_STOP_NONE);
        return XM_UNSUPPORTED;
    }

    /* ④ 梯度一致性自检（求解前）：不一致是**调用方的 bug**，不是求解失败
     *    （09 篇 §4.2）⇒ 返回 XM_BAD_PARAM 且**不进入迭代**。 */
    if ((p->objective.gradSource == XM_GRAD_ANALYTIC) && (p->objective.evaluateC != nullptr) &&
        (p->objective.evaluate != nullptr)) {
        const double* x0 = (req->x0 != nullptr) ? req->x0 : req->x;
        XmOptimGradientCheck chk = {};
        chk.structSize = sizeof(XmOptimGradientCheck);
        st = XmOptim_CheckGradient(&p->objective, x0, p->n, c->gradTol, &chk);
        if (st != XM_OK) {
            SetReason(req->reasonOut, XM_STOP_NONE);
            return st;
        }
    }

    /* ⑤ 下发给后端的参数（三重判停由本层强制；读取见 ReadBackendOpts） */
    if (outOpts.requireTripleStop != 0u) {
        /* 三项**结构上不可能缺**：绝对 / 相对容差由 fTol / kktTol 派生，
         * 超时由判据派生 ⇒ 缺一即失败在结构上被消除（09 篇 §4.6）。 */
        if (!(outOpts.epsAbs > 0.0)) {
            outOpts.epsAbs = c->fTol;
        }
        if (!(outOpts.epsRel > 0.0)) {
            outOpts.epsRel = c->kktTol;
        }
        if (!(outOpts.timeoutSeconds > 0.0)) {
            outOpts.timeoutSeconds = c->timeoutSeconds;
        }
    }

    /* ⑥ 求解：解先落暂存缓冲（校验通过才提交）
     *    暂存缓冲取自 Arena：分配失败 ⇒ XM_OOM（**x 与 r 均不写出参**，22 篇 §3.1） */
    xm::optim::TempArena arena;
    double* scratch = nullptr;
    st = arena.AllocDoubles(p->n, &scratch);
    if (!XM_SUCCEEDED(st)) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return st;
    }
    if (req->x0 != nullptr) {
        for (int64_t i = 0; i < p->n; ++i) {
            scratch[static_cast<size_t>(i)] = req->x0[i];
        }
    } else if (caps.supportsWarmStart != 0u) {
        /* 后端支持热启动但调用方没给初值 ⇒ 用调用方缓冲的当前内容（可能是上次的解） */
        for (int64_t i = 0; i < p->n; ++i) {
            scratch[static_cast<size_t>(i)] = req->x[i];
        }
    }

    XmOptimResult backendRes = {};
    backendRes.structSize = sizeof(XmOptimResult);
    backendRes.x = scratch;
    backendRes.fillNonzeros = -1;

    st = req->vtable->solve(p, c, &outOpts, scratch, &backendRes);
    if (st == XM_CONVERGENCE) {
        /* 未收敛：x **不提交**；停止原因取后端自报（缺省按迭代上限处理） */
        const XmOptimStopReason why =
            (backendRes.residual.reason != XM_STOP_NONE) ? backendRes.residual.reason
                                                         : XM_STOP_MAX_ITER;
        SetReason(req->reasonOut, why);
        return XM_CONVERGENCE;
    }
    if (st == XM_DOMAIN) {
        /* 不可行与未收敛**必须可区分**（09 篇 §4.6） */
        SetReason(req->reasonOut, XM_STOP_INFEASIBLE);
        return XM_DOMAIN;
    }
    if (st != XM_OK) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return st;
    }

    /* ⑦ 独立校验（判据独立于后端自报值） */
    XmOptimVerifyRequest vreq = {};
    vreq.structSize = sizeof(XmOptimVerifyRequest);
    vreq.problem = p;
    vreq.criteria = c;
    vreq.x = scratch;
    vreq.reportedObjective = backendRes.residual.objective;

    XmOptimVerifyReport vrep = {};
    vrep.structSize = sizeof(XmOptimVerifyReport);
    st = XmOptim_VerifyResult(&vreq, &vrep);
    if (st != XM_OK) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return st;
    }
    if (vrep.passed == 0u) {
        /* 后端声称收敛但校验不过 ⇒ XM_CONVERGENCE（**不是** XM_OK），x 不写出参 */
        SetReason(req->reasonOut, vrep.reason);
        return XM_CONVERGENCE;
    }

    /* ⑧ 残差与收敛判据（本层实测） */
    XmOptimHistory hist = {};
    hist.structSize = sizeof(XmOptimHistory);
    hist.stepNorm = backendRes.residual.stepNorm;
    hist.fChange = backendRes.residual.fChange;
    hist.iterations = backendRes.residual.iterations;
    hist.evaluations = backendRes.residual.evaluations;

    XmOptimResidual res = {};
    res.structSize = sizeof(XmOptimResidual);
    XmErrBound resErr;
    st = XmOptim_ComputeResidual(p, scratch, &hist, &res, &resErr);
    if (st != XM_OK) {
        SetReason(req->reasonOut, XM_STOP_NONE);
        return st;
    }

    XmOptimStopReason reason = XM_STOP_NONE;
    XmCert cert = XM_CERT_UNVERIFIED;
    st = XmOptim_CheckConvergence(c, &res, &reason, &cert);
    if (st != XM_OK) {
        /* 校验过了但判据未达标 ⇒ 仍不提交（后端"声称收敛"不被采信） */
        SetReason(req->reasonOut, reason);
        return XM_CONVERGENCE;
    }
    res.reason = reason;

    /* ⑨ 事务提交：到此才写调用方的缓冲与结果 */
    for (int64_t i = 0; i < p->n; ++i) {
        req->x[i] = scratch[static_cast<size_t>(i)];
    }
    r->structSize = sizeof(XmOptimResult);
    r->x = req->x;
    r->residual = res;
    r->err.abs = std::numeric_limits<double>::infinity();
    r->err.rel = std::numeric_limits<double>::infinity();
    r->cert = cert;
    r->fillNonzeros = (caps.reportsFill != 0u) ? backendRes.fillNonzeros : -1;
    r->reusedSetup = backendRes.reusedSetup;
    for (int64_t i = 0; i < 4; ++i) {
        r->reserved[i] = 0u;
    }
    return XM_OK;
}
