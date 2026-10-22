/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Validate.cpp
 *  模块:   optim（L5 优化） / verify（结果独立校验的实现）
 *  职责:   独立重算目标值 / 违反量 / KKT 残差并做一阶条件抽查
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 判据必须独立于被测对象**：后端自报的目标值只作为**比对对象**，绝不
 *      作为判据；违反量与 KKT 残差一律由本层用自己的回调重算（09 篇 §4.6）。
 *
 *      **R2 探针方向必须确定性**：±e_i 与两条固定的对角方向 ⇒ 同一输入必得同一结论
 *      （03 篇 §6 的位级可复现承诺）；不引入任何随机源。
 *
 *      **R3 一阶抽查只在无约束时做**：有约束时沿某个方向下降是**正常**的 ⇒ 该项由
 *      KKT 残差承担，否则会把"合法的下降方向"误判成"不是驻点"。
 *
 *      **R4 独立重算用的梯度 / 约束值向量取自 Arena**：长度分别等于问题维数 n 与
 *      约束条数 m（调用方给定，**无固定上界** ⇒ 不能靠"限死维度"让分配失败不可达）
 *      ⇒ 走 28 篇 D-45 ③：经 Core 的分配原语取内存、显式判失败、返回 `XM_OOM`
 *      且**不写 report**。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/precision、core/status、optim/verify、optim/internal
 *  导出:   XmOptim_VerifyResult
 *  不变量: ① 后端自报值从不作为判据；② 报告里的量全部是残差型诊断量；
 *          ③ 失败路径不写 report（22 篇 §3.1）
 *  线程:   immutable（纯函数；回调自身的线程安全由调用方负责）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev2  独立重算的梯度 / 约束值向量改走 Core 的作用域 Arena
 *                        （分配失败 ⇒ XM_OOM，绝不终止进程）
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第二批 —— 结果校验的实现）
 *============================================================================*/
#include "XMath/Optim/Verify.h"

#include "Optim/Internal/XmI_Optim.h"

#include <cmath>
#include <limits>

extern "C" XmStatus XmOptim_VerifyResult(const XmOptimVerifyRequest* req, XmOptimVerifyReport* report)
{
    if ((req == nullptr) || (report == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::StructSizeOk(req->structSize, sizeof(XmOptimVerifyRequest))) {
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

    const XmStatus st = XmOptim_ValidateProblem(p);
    if (st != XM_OK) {
        return st;
    }
    const XmStatus cst = XmOptim_CriteriaValidate(c);
    if (cst != XM_OK) {
        return cst;
    }
    if (!xm::optim::AllFinite(req->x, p->n)) {
        return XM_NUMERIC;
    }

    /* ① 独立重算目标值 */
    double f = 0.0;
    XmStatus st2 = p->objective.evaluate(req->x, p->n, &f, p->objective.userData);
    if (st2 != XM_OK) {
        return st2;
    }
    if (!xm::optim::AllFinite(&f, 1)) {
        return XM_NUMERIC;
    }

    /* 独立重算用的梯度 / 约束值向量取自 Arena：分配失败 ⇒ XM_OOM
     *    （**不写 report**，22 篇 §3.1） */
    xm::optim::TempArena arena;
    double* g = nullptr;
    st2 = arena.AllocDoubles(p->n, &g);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    XmErrBound gErr;
    st2 = XmOptim_Gradient(&p->objective, req->x, p->n, g, &gErr);
    if (st2 != XM_OK) {
        return st2;
    }

    /* ② 独立重算约束违反量 */
    double* cv = nullptr;
    st2 = arena.AllocDoubles(p->m > 0 ? p->m : 1, &cv);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    int64_t evals = 0;
    st2 = xm::optim::ConstraintValuesOf(p, req->x, cv, &evals);
    if (st2 != XM_OK) {
        return st2;
    }
    const double feasibility = xm::optim::ViolationOf(p, req->x, cv);

    /* ③ 独立重算 KKT 残差 */
    double kkt = 0.0;
    st2 = XmOptim_KktResidual(p, req->x, &kkt, &gErr);
    if (st2 != XM_OK) {
        return st2;
    }

    /* ④ 一阶条件抽查（只在无约束时做；探针方向确定性） */
    double firstOrderDeficit = 0.0;
    if (p->constraintKind == XM_CONSTR_NONE) {
        for (int64_t i = 0; i < p->n; ++i) {
            const double gi = g[static_cast<size_t>(i)];
            if (-gi > firstOrderDeficit) {
                firstOrderDeficit = -gi;
            }
            if (gi > firstOrderDeficit) {
                firstOrderDeficit = gi;
            }
        }
        /* 两条固定的对角方向（单位长度）：全 1 与交错 ±1 */
        double sum = 0.0;
        double alt = 0.0;
        for (int64_t i = 0; i < p->n; ++i) {
            sum += g[static_cast<size_t>(i)];
            alt += ((i % 2) == 0) ? g[static_cast<size_t>(i)] : -g[static_cast<size_t>(i)];
        }
        const double invSqrtN = 1.0 / std::sqrt(static_cast<double>(p->n));
        const double d1 = sum * invSqrtN;
        const double d2 = alt * invSqrtN;
        if (-d1 > firstOrderDeficit) {
            firstOrderDeficit = -d1;
        }
        if (-d2 > firstOrderDeficit) {
            firstOrderDeficit = -d2;
        }
    }

    /* ⑤ 逐项判定（顺序即 09 篇 §4.6 的清单顺序） */
    XmOptimStopReason reason = XM_STOP_NONE;
    bool passed = true;
    double objectiveDiff = -1.0;
    if (!Xm_IsNaN(req->reportedObjective)) {
        objectiveDiff = std::fabs(req->reportedObjective - f);
        if (objectiveDiff > c->fTol) {
            reason = XM_STOP_VERIFY_OBJECTIVE;
            passed = false;
        }
    }
    if (passed && (feasibility > c->feasibilityTol)) {
        reason = XM_STOP_VERIFY_FEASIBILITY;
        passed = false;
    }
    if (passed && (kkt > c->kktTol)) {
        reason = XM_STOP_VERIFY_KKT;
        passed = false;
    }
    if (passed && (firstOrderDeficit > c->kktTol)) {
        reason = XM_STOP_VERIFY_FIRSTORDER;
        passed = false;
    }

    report->structSize = sizeof(XmOptimVerifyReport);
    report->reason = reason;
    report->cert = passed ? XM_CERT_BOUNDED : XM_CERT_INCONCLUSIVE;
    report->objective = f;
    report->objectiveDiff = objectiveDiff;
    report->feasibility = feasibility;
    report->kktResidual = kkt;
    report->firstOrderDeficit = firstOrderDeficit;
    report->passed = passed ? 1u : 0u;
    for (int64_t i = 0; i < 7; ++i) {
        report->reserved[i] = 0u;
    }
    return XM_OK;
}
