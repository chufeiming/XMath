/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Forward.cpp
 *  模块:   autodiff（L9 自动微分） / forward（前向形态）
 *  职责:   前向 AD 的方向导数（JVP）公共入口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 前向与反向是两条独立的代码路径，互为 oracle**：前向规则算
 *      「∂f/∂a · da」，反向规则算「∂f/∂a · adj」——二者的浮点运算次序不同 ⇒
 *      同一函数的两条路径结果一致，是**真实的交叉校验**（13 篇 §4.7 的双证要求），
 *      而不是同一段代码的两次调用。本层的落实：前向规则走**对偶数代数**、反向
 *      规则走**解析偏导**（见 Registry.cpp 盒式头 R2）。
 *
 *      **R2 前向不改原函数的求值顺序**：切向量是**旁路**信息，原值沿节点编号序
 *      照常计算 ⇒ 前向 AD 的原函数值与朴素求值**逐位相同**（13 篇 §4.2 第 5 条）。
 *
 *      **R3 方向导数是"一次扫描多方向"的最小单元**：方向向量长度 = 输入节点数时
 *      一次扫描即得该方向的全部偏导；逐方向重复扫描则得到完整雅可比（调用方自行
 *      决定取舍，本入口不做隐式的 n 次扫描）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、autodiff/graph、autodiff/forward、
 *           autodiff/internal/eval
 *  导出:   XmAdGraph_Directional
 *  不变量: ① 失败时**不写** res / err / info；
 *          ② 原值与同输入的非 AD 求值逐位相同
 *  线程:   confined（与被求值的图同约束）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（L9 落地：前向形态入口）
 *============================================================================*/
#include "Autodiff/Internal/Eval.h"
#include "XMath/Autodiff/Forward.h"

XmStatus XmAdGraph_Directional(const XmAdGraph* g, const XmAdEvalRequest* req, XmAdEvalResult* res,
                                XmErrBound* err, XmAdResultInfo* info)
{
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
    /* 输出恒为**一个标量**（沿 direction 的方向导数） */
    st = xm::ad::AdCheckEvalResult(res, 1);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (req->direction == nullptr) {
        return XM_BAD_PARAM;
    }
    if (req->nDirection != g->inputCount) {
        return XM_BAD_PARAM;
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

    std::vector<double> values;
    std::vector<double> tangents;
    xm::ad::AdEvalStats stats{};
    st = xm::ad::AdEvalDirectional(g, req->inputs, req->direction, values, tangents, &stats);
    if (!XM_SUCCEEDED(st)) {
        xm::ad::AdGraphLeaveEval(gc);
        return st;
    }
    res->out[0] = tangents[static_cast<size_t>(outNode)];
    res->nOut = 1;

    xm::ad::AdWriteUnverified(err, info);
    if (info != nullptr) {
        info->flags = (stats.branchTaken > 0) ? XM_AD_FLAG_BRANCH_DEPENDENT : 0u;
        info->nodeCount = stats.nodeCount;
        info->branchTaken = stats.branchTaken;
        info->nOutputs = 1;
    }
    xm::ad::AdGraphLeaveEval(gc);
    return XM_OK;
}
