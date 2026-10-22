/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Criteria.cpp
 *  模块:   optim（L5 优化） / convergence（收敛判据与停滞检测的实现）
 *  职责:   判据默认值与合法性校验、四类判据的优先级判定、停滞窗口计数
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 判据的优先级是"有序的四步判定"，不是一堆独立条件的与**：可行性 → 停滞
 *      → 收敛 → 未收敛。顺序错一步就会出现"梯度为 0 但不可行却被判收敛"这类最贵的
 *      假收敛（09 篇 §4.3）。本文件的判定顺序**逐条对应**该清单。
 *
 *      **R2 步长与目标变化量都不可单独作为收敛结论**：迭代不再移动可能意味着"到了
 *      平坦区"（真实驻点附近），也可能意味着"卡住了"（机器精度地板）⇒ 二者单独
 *      达标时一律不判收敛；满足"步长小 + 目标变化小但梯度仍大"时判**停滞**。
 *
 *      **R3 停滞不是收敛**：`XM_STOP_STALLED` 的可判定性恒不是 `XM_CERT_BOUNDED`
 *      ⇒ 调用方拿到的是"没收敛"，而不是一个假的"已收敛"。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、optim/convergence、optim/internal
 *  导出:   XmOptim_CriteriaDefaults、XmOptim_CriteriaValidate、
 *          XmOptim_CheckConvergence、XmOptim_StallCheck
 *  不变量: ① 可行性判据优先于一切最优性判据；② 停滞时 cert != XM_CERT_BOUNDED；
 *          ③ 收敛时 cert 恒为 XM_CERT_BOUNDED 且绝不返回 XM_CERT_EXACT
 *  线程:   immutable（纯函数；停滞计数器由调用方持有，非线程安全）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第二批 —— 收敛判据与停滞检测的实现）
 *============================================================================*/
#include "XMath/Optim/Convergence.h"

#include "Optim/Internal/XmI_Optim.h"

extern "C" void XmOptim_CriteriaDefaults(XmOptimCriteria* c)
{
    if (c == nullptr) {
        return;
    }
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
    for (int64_t i = 0; i < 7; ++i) {
        c->reserved[i] = 0u;
    }
}

extern "C" XmStatus XmOptim_CriteriaValidate(const XmOptimCriteria* c)
{
    if (c == nullptr) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::StructSizeOk(c->structSize, sizeof(XmOptimCriteria))) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::ReservedZero(c->reserved, 7)) {
        return XM_BAD_PARAM;
    }
    if (!(c->gradTol > 0.0) || !(c->stepTol > 0.0) || !(c->fTol > 0.0) || !(c->kktTol > 0.0) ||
        !(c->feasibilityTol > 0.0) || !(c->timeoutSeconds > 0.0)) {
        return XM_BAD_PARAM;
    }
    if ((c->maxIterations <= 0) || (c->maxEval <= 0) || (c->stallWindow <= 0)) {
        return XM_BAD_PARAM;
    }
    return XM_OK;
}

extern "C" XmStatus XmOptim_CheckConvergence(const XmOptimCriteria* c, const XmOptimResidual* res,
                                              XmOptimStopReason* reason, XmCert* cert)
{
    if ((c == nullptr) || (res == nullptr) || (reason == nullptr) || (cert == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmOptim_CriteriaValidate(c);
    if (st != XM_OK) {
        return st;
    }
    if (!xm::optim::StructSizeOk(res->structSize, sizeof(XmOptimResidual))) {
        return XM_BAD_PARAM;
    }

    /* ① 可行性优先于最优性：违反量超容差 ⇒ 一律不判收敛（哪怕梯度范数为 0） */
    if (res->feasibility > c->feasibilityTol) {
        *reason = XM_STOP_INFEASIBLE;
        *cert = XM_CERT_INCONCLUSIVE;
        return XM_CONVERGENCE;
    }

    const bool gradOk = (res->gradInfNorm <= c->gradTol);
    const bool stepOk = (res->stepNorm <= c->stepTol);
    const bool kktOk = (res->kktResidual <= c->kktTol);

    /* ② 停滞优先于"未收敛"的其它理由：步长小 + 目标变化小但梯度仍大 */
    const bool stalledSingle = (res->stepNorm < c->stepTol) && (res->fChange < c->fTol) &&
                               (!gradOk || !kktOk);
    if (stalledSingle) {
        *reason = XM_STOP_STALLED;
        *cert = XM_CERT_UNVERIFIED;
        return XM_CONVERGENCE;
    }

    /* ③ 收敛判定：无约束 ⇒ 梯度 + 步长双条件；有约束 ⇒ 额外要求 KKT 残差达标；
     *    requireKkt 打开时无条件额外要求 KKT 残差达标。目标变化量只作辅助，
     *    单独达标永远不足以判收敛。 */
    bool converged = gradOk && stepOk;
    if (res->constrained != 0u) {
        converged = converged && kktOk;
    }
    if (c->requireKkt != 0u) {
        converged = converged && kktOk;
    }
    if (converged) {
        *reason = (res->constrained != 0u) ? XM_STOP_KKT_RESIDUAL : XM_STOP_GRAD_NORM;
        *cert = XM_CERT_BOUNDED;
        return XM_OK;
    }

    /* ④ 未收敛：没有哪条判据"达标"，也没有触发停滞 ⇒ 停止原因交由调用方决定 */
    *reason = XM_STOP_CRITERIA_NOT_MET;
    *cert = XM_CERT_UNVERIFIED;
    return XM_CONVERGENCE;
}

extern "C" XmStatus XmOptim_StallCheck(XmOptimStallState* state, const XmOptimCriteria* c,
                                        const XmOptimResidual* res, uint8_t* stalled)
{
    if ((state == nullptr) || (c == nullptr) || (res == nullptr) || (stalled == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmOptim_CriteriaValidate(c);
    if (st != XM_OK) {
        return st;
    }
    if (!xm::optim::StructSizeOk(state->structSize, sizeof(XmOptimStallState))) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::StructSizeOk(res->structSize, sizeof(XmOptimResidual))) {
        return XM_BAD_PARAM;
    }

    const bool gradOk = (res->gradInfNorm <= c->gradTol);
    const bool kktOk = (res->kktResidual <= c->kktTol);
    const bool stalledSingle = (res->stepNorm < c->stepTol) && (res->fChange < c->fTol) &&
                               (!gradOk || !kktOk);
    if (stalledSingle) {
        if (state->count < c->stallWindow) {
            ++state->count;
        }
    } else {
        state->count = 0;
    }
    *stalled = (state->count >= c->stallWindow) ? 1u : 0u;
    return XM_OK;
}
