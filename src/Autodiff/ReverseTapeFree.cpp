/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ReverseTapeFree.cpp
 *  模块:   autodiff（L9 自动微分） / tapefree（tape-free 反向形态）
 *  职责:   tape-free 反向 AD（表达式图 + 重算，无 tape 驻留）的梯度公共入口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 tape-free 形态的"无 tape"指的是"不驻留原值"，不是"不需要图"**：图本身
 *      必须驻留（它是表达式树），但**原值不驻留** ⇒ 反向扫描时按需**重算**每个
 *      节点的原值。这正是 13 篇 §4.1 选型表里"空间 O(1) ~ O(表达式深度)、无 tape
 *      驻留"的含义。
 *
 *      **R2 重算因子是这条路径的代价**：共享子图在纯重算下会被**重复求值** ⇒ 时间
 *      乘以重算因子。本实现**不做全局记忆化**（那等于偷偷变回 tape）⇒ 重算因子随
 *      共享程度增长。深图 / 强共享场景应选 tape 形态（13 篇 §4.1 的选型判据）。
 *
 *      **R3 结果必须与 tape 形态逐位相同**：二者共用同一张图、同一张规则表、同一
 *      个反向扫描次序，差别只在原值是"存"还是"重算"⇒ 重算必须给出**逐位相同**的
 *      原值 ⇒ 梯度逐位相同。本层以 memcmp 级断言钉住这一条。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、autodiff/graph、autodiff/tapefree、
 *           autodiff/internal/eval
 *  导出:   XmAdGraph_GradientRecompute
 *  不变量: ① 与 `XmAdGraph_Gradient` 的结果**逐位相同**（同输入同路径）；
 *          ② 失败时**不写** res / err / info
 *  线程:   confined（与被求值的图同约束）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（L9 落地：tape-free 形态入口）
 *      2026-10-24  rev2  **误差界出参必填**（26 篇 V1-001 契约订正）：`err` 为
 *                      NULL ⇒ `XM_BAD_PARAM`（03 篇 §3.3 / §8 范式 1 第 2 条）
 *                      ⇒ 公共 API 签名与 ABI 零漂移（只改失败语义）。
 *============================================================================*/
#include "Autodiff/Internal/Eval.h"
#include "XMath/Autodiff/TapeFree.h"

XmStatus XmAdGraph_GradientRecompute(const XmAdGraph* g, const XmAdEvalRequest* req,
                                      XmAdEvalResult* res, XmErrBound* err, XmAdResultInfo* info)
{
    /* 误差界出参**必填**（03 篇 §3.3 / §8 范式 1 第 2 条）⇒ 传 NULL ⇒ XM_BAD_PARAM。
     * **优先**于其它任何检查判定：缺失必填出参是调用方违约，与请求内容无关。 */
    if (err == nullptr) {
        return XM_BAD_PARAM;
    }
    XmStatus st = xm::ad::AdCheckEvalRequest(g, req);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if ((res == nullptr) || (res->structSize != static_cast<uint32_t>(sizeof(XmAdEvalResult)))) {
        return XM_BAD_PARAM;
    }
    if (res->outCap < 0) {
        return XM_BAD_PARAM;
    }
    const int32_t need = g->inputCount;
    st = xm::ad::AdCheckEvalResult(res, need);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t outNode = req->outputNode;
    if (outNode < 0) {
        if (g->outputCount == 0) {
            return XM_BAD_PARAM;
        }
        outNode = g->outputs[g->outputCount - 1];
    }
    if ((outNode < 0) || (outNode >= g->nodeCount)) {
        return XM_BAD_PARAM;
    }

    XmAdGraph* gc = const_cast<XmAdGraph*>(g);
    st = xm::ad::AdGraphEnterEval(gc);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    xm::ad::AdBuf<double> values;  /* tape-free：原值**不驻留**，按需重算 */
    xm::ad::AdBuf<double> adjoints;
    xm::ad::AdEvalStats stats{};
    st = xm::ad::AdEvalGradient(g, req->inputs, outNode, xm::ad::AdValueMode::Recompute, values,
                                adjoints, &stats);
    if (!XM_SUCCEEDED(st)) {
        xm::ad::AdGraphLeaveEval(gc);
        return st;
    }
    for (int32_t j = 0; j < g->inputCount; ++j) {
        res->out[j] = adjoints[g->inputs[j]];
    }
    res->nOut = need;

    xm::ad::AdWriteUnverified(err, info);
    if (info != nullptr) {
        info->flags = (stats.branchTaken > 0) ? XM_AD_FLAG_BRANCH_DEPENDENT : 0u;
        info->nodeCount = stats.nodeCount;
        info->branchTaken = stats.branchTaken;
        info->nOutputs = need;
    }
    xm::ad::AdGraphLeaveEval(gc);
    return XM_OK;
}
