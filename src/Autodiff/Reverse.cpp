/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Reverse.cpp
 *  模块:   autodiff（L9 自动微分） / reverse（反向形态·tape）
 *  职责:   反向 AD（tape 记录 + 伴随回传）的梯度公共入口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 tape 顺序是确定的，但是"数据相关"的**：tape 记录的是**实际执行过**的
 *      算子序列，记录顺序 = 程序控制流顺序 ⇒ 对固定输入与固定二进制，执行序列确定
 *      ⇒ 梯度**逐位可复现**。但换一个输入若导致走不同分支 ⇒ tape 形状不同 ⇒
 *      伴随累加顺序改变 ⇒ **不承诺跨输入逐位一致**（13 篇 §4.2 第 3 条，处置同
 *      D-06）。
 *
 *      **R2 伴随量按固定次序累加**：反向扫描顺序 = 节点编号的逆序 ⇒ 累加次序固定
 *      ⇒ 同输入下梯度逐位相同（可用 memcmp 级断言钉住，13 篇 §6 锚点 5）。
 *
 *      **R3 本形态与 tape-free 形态共用同一张图、同一张规则表**：二者只差"原值是
 *      存下来还是重算出来"，数学语义相同 ⇒ 两条路径的结果必须**逐位相同**（本层
 *      的核心一致性断言之一）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、autodiff/graph、autodiff/reverse、
 *           autodiff/internal/eval
 *  导出:   XmAdGraph_Gradient
 *  不变量: ① 梯度累加顺序 = 节点编号逆序（固定）；
 *          ② 失败时**不写** res / err / info
 *  线程:   confined（与被求值的图同约束）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（L9 落地：反向形态入口）
 *      2026-10-24  rev2  **误差界出参必填**（26 篇 V1-001 契约订正）：`err` 为
 *                      NULL ⇒ `XM_BAD_PARAM`（03 篇 §3.3 / §8 范式 1 第 2 条）
 *                      ⇒ 公共 API 签名与 ABI 零漂移（只改失败语义）。
 *============================================================================*/
#include "Autodiff/Internal/Eval.h"
#include "XMath/Autodiff/Reverse.h"

XmStatus XmAdGraph_Gradient(const XmAdGraph* g, const XmAdEvalRequest* req, XmAdEvalResult* res,
                             XmErrBound* err, XmAdResultInfo* info)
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
    /* 梯度分量数 = 输入节点数 */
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

    xm::ad::AdBuf<double> values;  /* tape：原值驻留 */
    xm::ad::AdBuf<double> adjoints;
    xm::ad::AdEvalStats stats{};
    st = xm::ad::AdEvalGradient(g, req->inputs, outNode, xm::ad::AdValueMode::Store, values, adjoints,
                                &stats);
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
