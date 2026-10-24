/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   HighOrder.cpp
 *  模块:   autodiff（L9 自动微分） / highorder（高阶导数）
 *  职责:   高阶导数入口：Hessian、Hessian-向量积、方向二阶导数与各模式的分派
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 三种高阶模式的取舍已裁定（13 篇 §4.6），本文件是它的实现落点**：
 *      k = 2 的**完整 Hessian** 由 n 次 **Hessian-向量积**给出；**前向套前向**
 *      给出的是**方向二阶导数** `d²f/dv²`（标量），它与 Hessian 同源但只投影到
 *      一个方向。实现上，方向二阶导数走 `v^T·(H·v)`（同一个量的两种写法，数学
 *      上恒等 ⇒ 无需再实现第二套二阶传播）。
 *
 *      **R2 Hessian-向量积的机制是"反向套前向"**：前向阶段让每个节点带一阶切向量
 *      （对偶数），反向阶段让伴随量也带一阶切向量 ⇒ 伴随量的**切向量分量**就是
 *      `H·v`。关键在于：伴随量的累加用**对偶数的乘积法则**（`a.v·b.d + a.d·b.v`），
 *      它正好还原二阶乘积法则里的交叉项 ⇒ 次 HVP 给出**精确**的二阶导数，
 *      不是数值差分。
 *
 *      **R3 未实现的模式必须返回 XM_NOT_IMPLEMENTED，绝不返回 OK**：反向套反向的
 *      完整实现**文档不再承诺**（13 篇 §5.2），本入口保留接口与自检 ⇒ 返回
 *      `XM_NOT_IMPLEMENTED`；**泰勒模式已实现**（单次扫描携带截断泰勒级数，
 *      2 ≤ k ≤ `kTaylorMaxOrder`），但 k 超出该上限 ⇒ 返回 `XM_UNSUPPORTED`
 *      （"未编进来"与"算错"严格分开，03 篇 §5.1.1）。
 *
 *      **R4 高阶路径走内建算子实现，不经可扩展的注册表**：高阶需要对算子做**类型
 *      泛型**实例化（对偶数的对偶数 / 截断泰勒级数），而注册表里的规则是**已定型的
 *      双精度函数指针** ⇒ 注册表里的用户自定义算子**不参与**高阶。本层如实登记
 *      这一边界，不假装注册表与高阶等价。
 *
 *      **R5 高阶同样不给出可认证的误差界**：误差界恒为 `{+inf, +inf}`、cert 恒为
 *      `XM_CERT_UNVERIFIED`（未接入横切-V 的球 / 区间算术，03 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、autodiff/graph、autodiff/highorder、
 *           autodiff/internal/eval、autodiff/internal/taylor
 *  导出:   XmAdGraph_Hessian、XmAdGraph_HigherOrder
 *  不变量: ① 高阶失败时**不写** res / err / info；
 *          ② Hessian 对称（数值上以中心差分交叉校验）
 *  线程:   confined（与被求值的图同约束）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（L9 落地：高阶导数入口）
 *      2026-10-23  rev2  接入泰勒模式（k ≥ 2；上限 `kTaylorMaxOrder`），
 *                       实现落在 `Taylor.cpp`（单次扫描携带截断泰勒级数）
 *      2026-10-24  rev3  **误差界出参必填**（26 篇 V1-001 契约订正）：两条入口的
 *                       `err` 为 NULL ⇒ `XM_BAD_PARAM`（03 篇 §3.3 / §8 范式 1
 *                       第 2 条）⇒ 公共 API 签名与 ABI 零漂移（只改失败语义）。
 *============================================================================*/
#include "Autodiff/Internal/Eval.h"
#include "Autodiff/Internal/Taylor.h"
#include "XMath/Autodiff/HighOrder.h"

namespace {

/// 取被求导的输出节点（< 0 ⇒ 最后一个被标记的输出）
XmStatus ResolveOutputNode(const XmAdGraph* g, const XmAdEvalRequest* req, int32_t* outNode)
{
    int32_t node = req->outputNode;
    if (node < 0) {
        if (g->outputCount == 0) {
            return XM_BAD_PARAM;
        }
        node = g->outputs[g->outputCount - 1];
    }
    if ((node < 0) || (node >= g->nodeCount)) {
        return XM_BAD_PARAM;
    }
    *outNode = node;
    return XM_OK;
}

} /* namespace */

XmStatus XmAdGraph_Hessian(const XmAdGraph* g, const XmAdEvalRequest* req, XmAdEvalResult* res,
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
    const int32_t n = g->inputCount;
    /* Hessian 需要 n × n 个分量 ⇒ 尺寸乘积必须在 64 位下校验（22 篇 §4：禁 `int`
     * 参与尺寸计算、尺寸乘积溢出必须检测）。溢出 ⇒ 判坏参数，**不**去申请内存。 */
    if ((n > 0) && (n > (INT32_MAX / n))) {
        return XM_BAD_PARAM;
    }
    const int32_t need = n * n;
    st = xm::ad::AdCheckEvalResult(res, need);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t outNode = 0;
    st = ResolveOutputNode(g, req, &outNode);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    XmAdGraph* gc = const_cast<XmAdGraph*>(g);
    st = xm::ad::AdGraphEnterEval(gc);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    /* n 次 Hessian-向量积 ⇒ n × n 的行主序矩阵。
     * 长度 = 输入数 ⇒ 由调用方决定、无可证上界 ⇒ 经 Core 的分配原语申请并判
     * NULL；分配失败 ⇒ XM_OOM（25 篇 §3；28 篇 D-45 ③）。 */
    xm::ad::AdBuf<double> hvp;
    xm::ad::AdBuf<double> direction;
    st = direction.Assign(n);
    if (!XM_SUCCEEDED(st)) {
        xm::ad::AdGraphLeaveEval(gc);
        return st;
    }
    /* 结果先落本地缓冲 ⇒ 中途失败**不写** `res->out`（22 篇 §3.1：失败不写出参） */
    xm::ad::AdBuf<double> hess;
    st = hess.Assign(need);
    if (!XM_SUCCEEDED(st)) {
        xm::ad::AdGraphLeaveEval(gc);
        return st;
    }
    xm::ad::AdEvalStats stats{};
    for (int32_t j = 0; j < n; ++j) {
        for (int32_t k = 0; k < n; ++k) {
            direction[k] = 0.0;
        }
        direction[j] = 1.0;
        st = xm::ad::AdEvalHessianVector(g, req->inputs, outNode, direction.Data(), hvp, &stats);
        if (!XM_SUCCEEDED(st)) {
            xm::ad::AdGraphLeaveEval(gc);
            return st;
        }
        for (int32_t i = 0; i < n; ++i) {
            hess[i * n + j] = hvp[i];
        }
    }
    for (int32_t k = 0; k < need; ++k) {
        res->out[k] = hess[k];
    }
    res->nOut = need;

    xm::ad::AdWriteUnverified(err, info);
    if (info != nullptr) {
        info->flags = XM_AD_FLAG_HIGH_ORDER;
        if (stats.branchTaken > 0) {
            info->flags |= XM_AD_FLAG_BRANCH_DEPENDENT;
        }
        info->nodeCount = stats.nodeCount;
        info->branchTaken = stats.branchTaken;
        info->nOutputs = need;
    }
    xm::ad::AdGraphLeaveEval(gc);
    return XM_OK;
}

XmStatus XmAdGraph_HigherOrder(const XmAdGraph* g, const XmAdEvalRequest* req, XmAdEvalResult* res,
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
    if (req->order < 2) {
        return XM_BAD_PARAM;
    }
    if ((req->mode != XM_AD_HO_MODE_FORWARD_OVER_FORWARD) &&
        (req->mode != XM_AD_HO_MODE_REVERSE_OVER_REVERSE) &&
        (req->mode != XM_AD_HO_MODE_TAYLOR) && (req->mode != XM_AD_HO_MODE_HESSIAN_VECTOR)) {
        return XM_BAD_PARAM;
    }
    /* 未实现的模式必须显式失败（绝不返回 OK） */
    if (req->mode == XM_AD_HO_MODE_REVERSE_OVER_REVERSE) {
        return XM_NOT_IMPLEMENTED;
    }
    /* 泰勒模式的阶数上限：超出 ⇒ XM_UNSUPPORTED（"未编进来"与"算错"严格分开，
     * 03 篇 §5.1.1）。上限值 = `xm::ad::kTaylorMaxOrder`（公共头已写明）。 */
    if ((req->mode == XM_AD_HO_MODE_TAYLOR) && (req->order > xm::ad::kTaylorMaxOrder)) {
        return XM_UNSUPPORTED;
    }
    /* 非泰勒模式只实现 k = 2（方向二阶导数 / Hessian-向量积）。 */
    if ((req->mode != XM_AD_HO_MODE_TAYLOR) && (req->order > 2)) {
        return XM_UNSUPPORTED;
    }
    const int32_t n = g->inputCount;
    /* 输出分量数：方向二阶导数 = 1；泰勒模式 = 阶数（1..k 阶方向导数）；
     * Hessian-向量积 = 输入节点数。 */
    const int32_t need = (req->mode == XM_AD_HO_MODE_FORWARD_OVER_FORWARD)
                             ? 1
                             : ((req->mode == XM_AD_HO_MODE_TAYLOR) ? req->order : n);
    st = xm::ad::AdCheckEvalResult(res, need);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (req->direction == nullptr) {
        return XM_BAD_PARAM;
    }
    if (req->nDirection != n) {
        return XM_BAD_PARAM;
    }
    int32_t outNode = 0;
    st = ResolveOutputNode(g, req, &outNode);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    XmAdGraph* gc = const_cast<XmAdGraph*>(g);
    st = xm::ad::AdGraphEnterEval(gc);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    xm::ad::AdEvalStats stats{};
    if (req->mode == XM_AD_HO_MODE_TAYLOR) {
        /* 泰勒模式：单次扫描携带截断泰勒级数 ⇒ 给出 1..k 阶方向导数。
         * 结果先落本地缓冲 ⇒ 中途失败**不写** `res->out`（22 篇 §3.1）。 */
        xm::ad::AdBuf<double> derivs;
        st = xm::ad::AdEvalTaylorSeries(g, req->inputs, outNode, req->direction, req->order, derivs,
                                        &stats);
        if (!XM_SUCCEEDED(st)) {
            xm::ad::AdGraphLeaveEval(gc);
            return st;
        }
        for (int32_t i = 0; i < req->order; ++i) {
            res->out[i] = derivs[i];
        }
    } else {
        xm::ad::AdBuf<double> hvp;
        st = xm::ad::AdEvalHessianVector(g, req->inputs, outNode, req->direction, hvp, &stats);
        if (!XM_SUCCEEDED(st)) {
            xm::ad::AdGraphLeaveEval(gc);
            return st;
        }
        if (req->mode == XM_AD_HO_MODE_FORWARD_OVER_FORWARD) {
            /* d²f/dv² = v^T·(H·v) */
            double acc = 0.0;
            for (int32_t i = 0; i < n; ++i) {
                acc += req->direction[i] * hvp[i];
            }
            res->out[0] = acc;
        } else {
            for (int32_t i = 0; i < n; ++i) {
                res->out[i] = hvp[i];
            }
        }
    }
    res->nOut = need;

    xm::ad::AdWriteUnverified(err, info);
    if (info != nullptr) {
        info->flags = XM_AD_FLAG_HIGH_ORDER;
        if (stats.branchTaken > 0) {
            info->flags |= XM_AD_FLAG_BRANCH_DEPENDENT;
        }
        info->nodeCount = stats.nodeCount;
        info->branchTaken = stats.branchTaken;
        info->nOutputs = need;
    }
    xm::ad::AdGraphLeaveEval(gc);
    return XM_OK;
}
