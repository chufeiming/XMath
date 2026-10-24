/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Taylor.cpp
 *  模块:   autodiff（L9 自动微分） / taylor（泰勒模式求值）
 *  职责:   泰勒模式的单次扫描：沿一个方向携带截断泰勒级数 ⇒ 给出 1..k 阶方向导数
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 泰勒模式是"单次扫描携带截断泰勒级数"**：把 f(x + t·v) 关于标量
 *      参数 t 展开成 Σ c_m·t^m（截断到 k 阶），则 m 阶方向导数 = m!·c[m]。
 *      为什么 k ≥ 4 不用"前向套前向"：前向套前向的每多套一层就把导数的
 *      组合数翻一倍（k = 4 ⇒ 组合规模 O(2^k) 且每层都要写一遍算子的对偶
 *      实例化）⇒ 13 篇 §4.6 的裁定是"k ≥ 4 用泰勒模式"。本实现把阶数放在
 *      **系数数组**里而不是类型嵌套里 ⇒ 阶数是运行期量、代价是 O(nodes·k)
 *      而不是 O(nodes·2^k)。
 *
 *      **R2 为什么只沿一个方向**：高阶导数的**张量**规模是 n^k（k = 4、
 *      n = 10 ⇒ 每节点 10⁴ 个系数）；而**方向**导数只需 (k+1) 个系数 ⇒
 *      本实现给出的是"沿 v 的 1..k 阶方向导数"，不是全张量（13 篇 §1.5
 *      的"高阶稀疏导数不在本层承诺内"同源）。
 *
 *      **R3 不可微点必须显式失败**：扫描路径经过 `abs(0)` / `max(a,a)` /
 *      `sqrt(0)` ⇒ 导数在该点不存在 ⇒ 判 `XM_DOMAIN` 且不写出参；**不得**
 *      用子梯度、符号函数或一侧导数顶替（13 篇 §4.5）。判据走算子表里
 *      **唯一的那份**定义（`detail::CheckDiffDomain`），不在本文件另抄一份。
 *
 *      **R4 公式只有一份**：节点的级数由 `OpValue<XmITaylor<double>>` 给出 ⇒
 *      与注册表规则、反向路径、方向导数路径**共用同一份算子公式**
 *      （`Ops.h` 的唯一公式源）。本文件只负责"扫描顺序"与"方向导数的提取"。
 *
 *      **R5 累加次序固定 ⇒ 逐位可复现**：级数的每个系数都按固定次序求和
 *      （下标升序），扫描按节点编号序 ⇒ 同输入重复求值**逐位相同**
 *      （03 篇 §6；13 篇 §4.2）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、autodiff/internal/eval、autodiff/internal/ops
 *  导出:   xm::ad::AdEvalTaylorSeries（内部 C++ 面；不承诺 ABI）
 *  不变量: ① 失败时不写任何出参（22 篇 §3.1）；
 *          ② 输出节点级数的 c[m]·m! 即 m 阶方向导数；
 *          ③ 系数 c[m] 只依赖更低阶的系数 ⇒ 换阶数不改变前 k 阶系数
 *  线程:   confined（与被求值的图同约束）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（L9-T7：泰勒模式 k ≥ 4）
 *============================================================================*/
#include "Autodiff/Internal/Eval.h"
#include "Autodiff/Internal/Ops.h"

namespace xm {
namespace ad {

XmStatus AdEvalTaylorSeries(const XmAdGraph* g, const double* inputs, int32_t outputNode,
                            const double* direction, int32_t order, AdBuf<double>& derivs,
                            AdEvalStats* stats)
{
    using TaylorT = XmITaylor<double>;
    const int32_t n = g->nodeCount;

    /* 每个节点一份截断级数（长度 = 节点数 ⇒ 由调用方决定、无可证上界 ⇒
     * 经 Core 的分配原语申请并显式判 NULL；失败 ⇒ XM_OOM）。 */
    AdBuf<TaylorT> series;
    XmStatus st = series.Assign(n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    int64_t branchTaken = 0;
    for (int32_t i = 0; i < n; ++i) {
        const XmAdGraphNode& node = g->nodes[i];
        TaylorT out{};
        out.k = order;
        if (node.isConstant != 0u) {
            out.c[0] = node.constant;
            series[i] = out;
            continue;
        }
        if (node.isInput != 0u) {
            /* x_j(t) = x_j + t·v_j ⇒ c[0] = x_j、c[1] = v_j */
            out.c[0] = inputs[node.inputIndex];
            out.c[1] = direction[node.inputIndex];
            series[i] = out;
            continue;
        }

        XmStatus stScratch = XM_OK;
        ScratchBuf<double> valueBuf(node.argc, stScratch);
        if (!XM_SUCCEEDED(stScratch)) {
            return stScratch;
        }
        ScratchBuf<TaylorT> argBuf(node.argc, stScratch);
        if (!XM_SUCCEEDED(stScratch)) {
            return stScratch;
        }
        for (int32_t k = 0; k < node.argc; ++k) {
            const int32_t aidx = g->argPool[node.argOffset + k];
            argBuf.data[k] = series[aidx];
            valueBuf.data[k] = series[aidx].c[0];
        }

        /* 不可微点先拦（13 篇 §4.5）：判据走算子表里唯一的那份定义。 */
        const XmStatus stDiff = detail::CheckDiffDomain(node.op, node.argc, valueBuf.data);
        if (!XM_SUCCEEDED(stDiff)) {
            return stDiff;
        }

        const XmStatus stVal = OpValue<TaylorT>(node.op, node.argc, argBuf.data, &out);
        if (!XM_SUCCEEDED(stVal)) {
            /* 族级算子（Γ / 贝塞尔 / …）与矩阵型算子无高阶实例化 ⇒
             * XM_UNSUPPORTED（13 篇 §4.6 的失败语义；不假装支持）。 */
            return stVal;
        }
        series[i] = out;

        /* 分支敏感算子计数（与反向路径同一口径：只查元数据，不取规则函数） */
        const XmAdRuleEntry* rule = nullptr;
        if (XM_SUCCEEDED(AdRegistryFind(g->registry, node.op, XM_AD_TIER_F64, &rule)) &&
            (rule->branchSensitive != 0u)) {
            ++branchTaken;
        }
    }

    /* 输出：1..k 阶方向导数 = m!·c[m]（方向导数的阶数由调用方给出）。 */
    const XmStatus stDeriv = derivs.Assign(order);
    if (!XM_SUCCEEDED(stDeriv)) {
        return stDeriv;
    }
    const TaylorT& s = series[outputNode];
    for (int32_t m = 1; m <= order; ++m) {
        derivs[m - 1] = kTaylorFactorial[m] * s.c[m];
    }
    if (stats != nullptr) {
        stats->nodeCount = n;
        stats->branchTaken = branchTaken;
    }
    return XM_OK;
}

} /* namespace ad */
} /* namespace xm */
