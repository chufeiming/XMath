/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   GraphEval.cpp
 *  模块:   autodiff（L9 自动微分） / grapheval（求值内核）
 *  职责:   三种微分形态与高阶路径共用的求值内核：原值、切向量、伴随量
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 三种形态共用一个内核**：前向、反向（tape）、tape-free 反向共用同一
 *      张图、同一张规则表、同一套求值顺序 ⇒ 形态差异只落在"原值是存下来还是
 *      重算出来"（13 篇 §4.1）。若每种形态各写一份求值循环，"前向与反向必须逐点
 *      一致"这条断言就退化成"几份副本碰巧相等"。
 *
 *      **R2 求值顺序唯一**：按节点编号序求值（编号序即拓扑序）⇒ 原值与朴素求值
 *      **逐位相同**；反向扫描按编号逆序 ⇒ 伴随累加次序固定 ⇒ 同输入下梯度
 *      **逐位可复现**（13 篇 §4.2）。tape-free 路径重算出的原值与 tape 路径存下
 *      的原值**逐位相同**（同一表达式、同一运算次序）⇒ 两条路径的梯度逐位相同。
 *
 *      **R3 未注册算子显式失败**：求值路径遇到无规则的算子 ⇒ `XM_AD_UNREGISTERED`
 *      且不写任何出参。**禁止**改走数值差分或把导数当 0（13 篇 §4.4：那是 AD 最
 *      危险的缺陷——"梯度正确但全零"，用户往往在训练数千步后才发现）。
 *
 *      **R4 不可微点判 `XM_DOMAIN`**：求值路径经过 `abs(0)` / `max(a,a)` / `sqrt(0)`
 *      ⇒ 导数在该点不存在 ⇒ 返回 `XM_DOMAIN` 且不写出参；**不得**用子梯度、符号
 *      函数或"取一侧导数"顶替（13 篇 §4.5）。
 *
 *      **R5 高阶路径不经可扩展的注册表**：高阶需要对算子做**类型泛型**实例化
 *      （对偶数的对偶数语义），而注册表里的规则是已定型的双精度函数指针 ⇒
 *      注册表里的用户自定义算子**不参与**高阶（13 篇 / HighOrder.h 盒式头 R3）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、autodiff/graph、autodiff/internal/graphinternal、
 *           autodiff/internal/eval、autodiff/internal/ops
 *  导出:   xm::ad::AdEvalPrimal、xm::ad::AdEvalDirectional、xm::ad::AdEvalGradient、
 *           xm::ad::AdEvalHessianVector（内部 C++ 面；不承诺 ABI）
 *  不变量: ① 求值不改图、不改注册表 ⇒ 可重入；
 *          ② 失败时不写任何出参（22 篇 §3.1）
 *  线程:   confined（与被求值的图同约束）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（L9 落地：求值内核）
 *      2026-10-24  rev2  **误差界出参必填**（26 篇 V1-001 契约订正）：
 *                      `XmAdGraph_Evaluate` 的 `err` 为 NULL ⇒ `XM_BAD_PARAM`
 *                      （03 篇 §3.3 / §8 范式 1 第 2 条）；`AdWriteUnverified` 的
 *                      `err` **必写**（删除"为 NULL 则跳过"的容错分支）⇒ 公共 API
 *                      签名与 ABI 零漂移（只改失败语义）。
 *============================================================================*/
#include "Autodiff/Internal/Eval.h"
#include "Autodiff/Internal/Ops.h"

#include <limits>

namespace {

using xm::ad::AdOpIsFamily;
using xm::ad::AdRegistryFind;
using xm::ad::ScratchBuf;

/// 查规则；**未注册 ⇒ XM_AD_UNREGISTERED**（禁止改走数值差分或返回 0 导数）
XmStatus LookupRule(const XmAdGraph* g, XmAdOp op, const XmAdRuleEntry** out)
{
    const XmStatus st = AdRegistryFind(g->registry, op, XM_AD_TIER_F64, out);
    if (st == XM_INVALID_STATE) {
        return XM_AD_UNREGISTERED;
    }
    return st;
}

/// 节点的原值（tape-free 路径：**按需重算**，不驻留）
XmStatus RecomputeValue(const XmAdGraph* g, const double* inputs, int32_t nodeId, double* out)
{
    const XmAdGraphNode& node = g->nodes[nodeId];
    if (node.isConstant != 0u) {
        *out = node.constant;
        return XM_OK;
    }
    if (node.isInput != 0u) {
        *out = inputs[node.inputIndex];
        return XM_OK;
    }
    /* 先查规则、再开暂存：变元元数算子（`XM_AD_OP_SUM`）的元数无上界 ⇒ 未查表就
     * 申请内存 ⇒ 一个未注册的变元算子会把"本该立刻报未注册"变成"先申请几 GB"。
     * 规则查表失败仍是 XM_AD_UNREGISTERED（13 篇 §4.4：显式失败，禁止静默）。 */
    const XmAdRuleEntry* rule = nullptr;
    const XmStatus st = LookupRule(g, node.op, &rule);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (rule->hasValue == 0u) {
        return XM_UNSUPPORTED;
    }
    XmStatus stScratch = XM_OK;
    ScratchBuf<double> argBuf(node.argc, stScratch);
    if (!XM_SUCCEEDED(stScratch)) {
        return stScratch; /* XM_OOM：分配失败必须被处理（25 篇 §3） */
    }
    for (int32_t i = 0; i < node.argc; ++i) {
        const int32_t argId = g->argPool[node.argOffset + i];
        const XmStatus stArg = RecomputeValue(g, inputs, argId, &argBuf.data[i]);
        if (!XM_SUCCEEDED(stArg)) {
            return stArg;
        }
    }
    return rule->value(node.op, node.argc, argBuf.data, out, nullptr);
}

} /* namespace */

namespace xm {
namespace ad {

XmStatus AdEvalPrimal(const XmAdGraph* g, const double* inputs, AdBuf<double>& values,
                      AdEvalStats* stats)
{
    const int32_t n = g->nodeCount;
    /* 长度 = 节点数 ⇒ **由调用方决定**、无可证上界 ⇒ 只能经 Core 的分配原语
     * 申请并显式判 NULL（28 篇 D-45 ③）；分配失败 ⇒ XM_OOM（25 篇 §3）。 */
    const XmStatus stAlloc = values.Assign(n);
    if (!XM_SUCCEEDED(stAlloc)) {
        return stAlloc;
    }
    int64_t branchTaken = 0;
    for (int32_t i = 0; i < n; ++i) {
        const XmAdGraphNode& node = g->nodes[i];
        if (node.isConstant != 0u) {
            values[i] = node.constant;
            continue;
        }
        if (node.isInput != 0u) {
            values[i] = inputs[node.inputIndex];
            continue;
        }
        const XmAdRuleEntry* rule = nullptr;
        const XmStatus st = LookupRule(g, node.op, &rule);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        if (rule->branchSensitive != 0u) {
            ++branchTaken;
        }
        if (rule->hasValue == 0u) {
            return XM_UNSUPPORTED;
        }
        XmStatus stScratch = XM_OK;
        ScratchBuf<double> argBuf(node.argc, stScratch);
        if (!XM_SUCCEEDED(stScratch)) {
            return stScratch;
        }
        for (int32_t k = 0; k < node.argc; ++k) {
            argBuf.data[k] = values[g->argPool[node.argOffset + k]];
        }
        double v = 0.0;
        const XmStatus st2 = rule->value(node.op, node.argc, argBuf.data, &v, nullptr);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
        values[i] = v;
    }
    if (stats != nullptr) {
        stats->nodeCount = n;
        stats->branchTaken = branchTaken;
    }
    return XM_OK;
}

XmStatus AdEvalDirectional(const XmAdGraph* g, const double* inputs, const double* direction,
                           AdBuf<double>& values, AdBuf<double>& tangents,
                           AdEvalStats* stats)
{
    const int32_t n = g->nodeCount;
    /*
     * 阶段一：**原值**（值规则）。
     * ⚠ 这一步不可省：前向规则（C ABI）只回写**切向量**，不回写原值 ⇒ 若不先把
     *   原值算出来，切向量规则的输入里 primal 会是 0 ⇒ 对偶数乘积法则里的
     *   `a.v·b.d` 项全丢 ⇒ 切向量算错（2026-10-23 实测：ADD 的切向量只等于第二项）。
     *   原值与朴素求值**逐位相同**（同一份公式、同一运算次序）。
     */
    const XmStatus st0 = AdEvalPrimal(g, inputs, values, stats);
    if (!XM_SUCCEEDED(st0)) {
        return st0;
    }
    const XmStatus stAlloc = tangents.Assign(n);
    if (!XM_SUCCEEDED(stAlloc)) {
        return stAlloc;
    }
    for (int32_t i = 0; i < n; ++i) {
        const XmAdGraphNode& node = g->nodes[i];
        if (node.isConstant != 0u) {
            tangents[i] = 0.0;
            continue;
        }
        if (node.isInput != 0u) {
            tangents[i] = direction[node.inputIndex];
            continue;
        }
        const XmAdRuleEntry* rule = nullptr;
        const XmStatus st = LookupRule(g, node.op, &rule);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        if (rule->hasForward == 0u) {
            return XM_UNSUPPORTED;
        }
        XmStatus stScratch = XM_OK;
        ScratchBuf<double> argBuf(node.argc, stScratch);
        if (!XM_SUCCEEDED(stScratch)) {
            return stScratch;
        }
        ScratchBuf<double> tanBuf(node.argc, stScratch);
        if (!XM_SUCCEEDED(stScratch)) {
            return stScratch;
        }
        for (int32_t k = 0; k < node.argc; ++k) {
            const int32_t aidx = g->argPool[node.argOffset + k];
            argBuf.data[k] = values[aidx];
            tanBuf.data[k] = tangents[aidx];
        }
        double t = 0.0;
        const XmStatus st2 = rule->forward(node.op, node.argc, argBuf.data, tanBuf.data, &t, nullptr);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
        tangents[i] = t;
    }
    return XM_OK;
}

XmStatus AdEvalGradient(const XmAdGraph* g, const double* inputs, int32_t outputNode, AdValueMode mode,
                         AdBuf<double>& values, AdBuf<double>& adjoints, AdEvalStats* stats)
{
    const int32_t n = g->nodeCount;
    if (mode == AdValueMode::Store) {
        const XmStatus st = AdEvalPrimal(g, inputs, values, nullptr);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
    } else {
        const XmStatus st = values.Assign(n);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
    }
    const XmStatus stAdj = adjoints.Assign(n);
    if (!XM_SUCCEEDED(stAdj)) {
        return stAdj;
    }
    adjoints[outputNode] = 1.0;

    int64_t branchTaken = 0;
    for (int32_t i = n - 1; i >= 0; --i) {
        const XmAdGraphNode& node = g->nodes[i];
        if ((node.isConstant != 0u) || (node.isInput != 0u)) {
            continue;
        }
        const XmAdRuleEntry* rule = nullptr;
        const XmStatus st = LookupRule(g, node.op, &rule);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        if (rule->branchSensitive != 0u) {
            ++branchTaken;
        }
        if (rule->hasReverse == 0u) {
            return XM_UNSUPPORTED;
        }
        XmStatus stScratch = XM_OK;
        ScratchBuf<double> argBuf(node.argc, stScratch);
        if (!XM_SUCCEEDED(stScratch)) {
            return stScratch;
        }
        for (int32_t k = 0; k < node.argc; ++k) {
            const int32_t argId = g->argPool[node.argOffset + k];
            if (mode == AdValueMode::Store) {
                argBuf.data[k] = values[argId];
            } else {
                const XmStatus stArg = RecomputeValue(g, inputs, argId, &argBuf.data[k]);
                if (!XM_SUCCEEDED(stArg)) {
                    return stArg;
                }
            }
        }
        ScratchBuf<double> accum(node.argc, stScratch);
        if (!XM_SUCCEEDED(stScratch)) {
            return stScratch;
        }
        for (int32_t k = 0; k < node.argc; ++k) {
            accum.data[k] = 0.0;
        }
        const XmStatus st2 =
            rule->reverse(node.op, node.argc, argBuf.data, &adjoints[i], accum.data, nullptr);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
        /* 累加顺序固定（节点编号逆序 × 入边序）⇒ 同输入下梯度逐位可复现 */
        for (int32_t k = 0; k < node.argc; ++k) {
            const int32_t aidx = g->argPool[node.argOffset + k];
            adjoints[aidx] += accum.data[k];
        }
    }
    if (stats != nullptr) {
        stats->nodeCount = n;
        stats->branchTaken = branchTaken;
    }
    return XM_OK;
}

XmStatus AdEvalHessianVector(const XmAdGraph* g, const double* inputs, int32_t outputNode,
                             const double* direction, AdBuf<double>& hvp, AdEvalStats* stats)
{
    using JetT = Jet<double>;
    const int32_t n = g->nodeCount;

    /* ── 阶段一：对偶数前向（值 + 一阶切向量） ── */
    AdBuf<JetT> jets;
    XmStatus stAlloc = jets.Assign(n);
    if (!XM_SUCCEEDED(stAlloc)) {
        return stAlloc;
    }
    for (int32_t i = 0; i < n; ++i) {
        const XmAdGraphNode& node = g->nodes[i];
        if (node.isConstant != 0u) {
            jets[i] = JetT{node.constant, 0.0};
            continue;
        }
        if (node.isInput != 0u) {
            jets[i] = JetT{inputs[node.inputIndex], direction[node.inputIndex]};
            continue;
        }
        XmStatus stScratch = XM_OK;
        ScratchBuf<JetT> argBuf(node.argc, stScratch);
        if (!XM_SUCCEEDED(stScratch)) {
            return stScratch;
        }
        for (int32_t k = 0; k < node.argc; ++k) {
            argBuf.data[k] = jets[g->argPool[node.argOffset + k]];
        }
        JetT out{};
        const XmStatus st = OpValue<JetT>(node.op, node.argc, argBuf.data, &out);
        if (!XM_SUCCEEDED(st)) {
            /* 族级算子无对偶数实例化 ⇒ 高阶路径判不支持（不假装支持） */
            return st;
        }
        jets[i] = out;
    }

    /* ── 阶段二：对偶数伴随反向 ⇒ H·v ── */
    AdBuf<JetT> adj;
    stAlloc = adj.Assign(n);
    if (!XM_SUCCEEDED(stAlloc)) {
        return stAlloc;
    }
    adj[outputNode] = JetT{1.0, 0.0};
    int64_t branchTaken = 0;
    for (int32_t i = n - 1; i >= 0; --i) {
        const XmAdGraphNode& node = g->nodes[i];
        if ((node.isConstant != 0u) || (node.isInput != 0u)) {
            continue;
        }
        XmStatus stScratch = XM_OK;
        ScratchBuf<JetT> argBuf(node.argc, stScratch);
        if (!XM_SUCCEEDED(stScratch)) {
            return stScratch;
        }
        for (int32_t k = 0; k < node.argc; ++k) {
            argBuf.data[k] = jets[g->argPool[node.argOffset + k]];
        }
        ScratchBuf<JetT> partials(node.argc, stScratch);
        if (!XM_SUCCEEDED(stScratch)) {
            return stScratch;
        }
        const XmStatus st = OpPartials<JetT>(node.op, node.argc, argBuf.data, partials.data);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        const XmAdRuleEntry* rule = nullptr;
        const XmStatus st2 = AdRegistryFind(g->registry, node.op, XM_AD_TIER_F64, &rule);
        if (XM_SUCCEEDED(st2) && (rule->branchSensitive != 0u)) {
            ++branchTaken;
        }
        for (int32_t k = 0; k < node.argc; ++k) {
            const int32_t aidx = g->argPool[node.argOffset + k];
            adj[aidx] = adj[aidx] + partials.data[k] * adj[i];
        }
    }

    const XmStatus stHvp = hvp.Assign(g->inputCount);
    if (!XM_SUCCEEDED(stHvp)) {
        return stHvp;
    }
    for (int32_t j = 0; j < g->inputCount; ++j) {
        hvp[j] = adj[g->inputs[j]].d;
    }
    if (stats != nullptr) {
        stats->nodeCount = n;
        stats->branchTaken = branchTaken;
    }
    return XM_OK;
}

XmStatus AdCheckEvalRequest(const XmAdGraph* g, const XmAdEvalRequest* req)
{
    if ((g == nullptr) || (req == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 状态非法优先于参数非法：未终结化的图无论请求参数如何都**不能**求值 ⇒
     * 先报 `XM_INVALID_STATE`，避免把"图没终结"误报成"参数写错"（22 篇 §3.1）。 */
    if (g->finalized == 0u) {
        return XM_INVALID_STATE;
    }
    if (req->structSize != static_cast<uint32_t>(sizeof(XmAdEvalRequest))) {
        return XM_BAD_PARAM;
    }
    if (req->nInputs != g->inputCount) {
        return XM_BAD_PARAM;
    }
    if ((req->nInputs > 0) && (req->inputs == nullptr)) {
        return XM_BAD_PARAM;
    }
    return XM_OK;
}

XmStatus AdCheckEvalResult(XmAdEvalResult* res, int32_t need)
{
    if (res == nullptr) {
        return XM_BAD_PARAM;
    }
    if (res->structSize != static_cast<uint32_t>(sizeof(XmAdEvalResult))) {
        return XM_BAD_PARAM;
    }
    if (res->outCap < 0) {
        return XM_BAD_PARAM;
    }
    if (res->outCap < need) {
        res->nOut = need; /* 两段式：容量不足 ⇒ 只写需求数（22 篇 §3.1） */
        return XM_OVERFLOW;
    }
    if ((need > 0) && (res->out == nullptr)) {
        return XM_BAD_PARAM;
    }
    return XM_OK;
}

void AdWriteUnverified(XmErrBound* err, XmAdResultInfo* info)
{
    /* `err` **必写**（03 篇 §8 范式 1 第 2 条：误差界出参必填）⇒ 调用方已校验
     * 非 NULL ⇒ 此处**不再**做"若为 NULL 则跳过"的容错（否则会把"不可认证"这一
     * 事实静默吞掉）。`info` 仍可为 NULL（调用方未要结果信息）。 */
    err->abs = std::numeric_limits<double>::infinity();
    err->rel = std::numeric_limits<double>::infinity();
    if (info != nullptr) {
        info->cert = XM_CERT_UNVERIFIED;
    }
}

} /* namespace ad */
} /* namespace xm */

/* ═══════════════════════════════════════════════════════════════════════
 * 公共面：原值求值
 * ═══════════════════════════════════════════════════════════════════════ */

XmStatus XmAdGraph_Evaluate(const XmAdGraph* g, const XmAdEvalRequest* req, XmAdEvalResult* res,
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
    if (g->outputCount == 0) {
        return XM_BAD_PARAM; /* 未标记任何输出节点 */
    }
    st = xm::ad::AdCheckEvalResult(res, g->outputCount);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    /* confined 守卫：公共头把图声明为 const，但"正在求值"是对象的**内部状态**
     * （图不是真正 const 的对象：它由 XmMem_Alloc 分配）⇒ 这里去掉 const 只为写
     * 守卫位，不触碰结构本身。 */
    XmAdGraph* gc = const_cast<XmAdGraph*>(g);
    st = xm::ad::AdGraphEnterEval(gc);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    xm::ad::AdBuf<double> values;
    xm::ad::AdEvalStats stats{};
    st = xm::ad::AdEvalPrimal(g, req->inputs, values, &stats);
    if (!XM_SUCCEEDED(st)) {
        xm::ad::AdGraphLeaveEval(gc);
        return st;
    }
    for (int32_t i = 0; i < g->outputCount; ++i) {
        res->out[i] = values[g->outputs[i]];
    }
    res->nOut = g->outputCount;

    xm::ad::AdWriteUnverified(err, info);
    if (info != nullptr) {
        info->flags = (stats.branchTaken > 0) ? XM_AD_FLAG_BRANCH_DEPENDENT : 0u;
        info->nodeCount = stats.nodeCount;
        info->branchTaken = stats.branchTaken;
        info->nOutputs = g->outputCount;
    }
    xm::ad::AdGraphLeaveEval(gc);
    return XM_OK;
}
