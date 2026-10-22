/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Graph.cpp
 *  模块:   autodiff（L9 自动微分） / graph（算子图）
 *  职责:   算子图的构建（常量 / 输入 / 算子节点 / 输出标记 / 终结化）与节点查询
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 创建顺序即拓扑序**：入边只能指向**已存在**的节点 ⇒ 节点编号顺序本身
 *      就是一个合法拓扑序 ⇒ 求值顺序唯一且固定（13 篇 §2.3 的"拓扑序 + 节点编号
 *      共同确定"在此化为单一线性序）。这带来两条可测承诺：原函数值与朴素求值
 *      **逐位相同**；同输入 + 同分支路径下梯度**逐位可复现**（13 篇 §4.2）。
 *
 *      **R2 终结化不可逆**：`XmAdGraph_Finalize` 之后图结构冻结，再修改 ⇒
 *      `XM_INVALID_STATE`。理由：拓扑序一旦固化，改结构会让"已求值结果的顺序承诺"
 *      失效（13 篇 §5.1 的事务边界）。终结化**幂等**。
 *
 *      **R3 节点创建是原子的**：一次 `XmAdGraph_Apply` 要么完整追加一个节点并返回
 *      其编号，要么**图完全不变**（不留下半初始化节点）。⇒ 所有校验在动手之前
 *      完成，所有容量在动手之前预留好。
 *
 *      **R4 NaN 入参判坏参数**：03 篇 §5.1 —— NaN 不携带任何信息，把它当坏参数能
 *      让调用方立刻定位到"我的数据脏了"；判定走库内的**位型**实现（不用比较，
 *      `-ffast-math` 下仍正确）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/mem、core/precision、autodiff/graph、
 *           autodiff/internal/graphinternal、autodiff/internal/ops
 *  导出:   XmAdGraph_Create、XmAdGraph_Destroy、XmAdGraph_SetRegistry、XmAdGraph_Constant、
 *           XmAdGraph_Input、XmAdGraph_Apply、XmAdGraph_Output、XmAdGraph_Finalize、
 *           XmAdGraph_NodeInfo
 *  不变量: ① 入边只指向已存在节点 ⇒ 节点编号序即拓扑序；
 *          ② 终结化后再修改 ⇒ XM_INVALID_STATE；
 *          ③ 失败时图**完全不变**
 *  线程:   confined（一个图同一时刻只允许一个线程操作）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（L9 落地：算子图的构建与终结化）
 *============================================================================*/
#include "Autodiff/Internal/GraphInternal.h"
#include "Autodiff/Internal/Ops.h"
#include "XMath/Core/Precision.h"

#include <cstring>

namespace {

/// 图的创建失败 ⇒ 释放已分配的部分
void DestroyRaw(XmAdGraph* g)
{
    if (g == nullptr) {
        return;
    }
    XmMem_Free(g->nodes);
    XmMem_Free(g->argPool);
    XmMem_Free(g->inputs);
    XmMem_Free(g->outputs);
    XmMem_Free(g);
}

/// 追加一个节点（**事务**：失败时图完全不变）
XmStatus AppendNode(XmAdGraph* g, XmAdOp op, int32_t argc, const int32_t* args, bool isInput,
                     bool isConstant, double constant, int32_t* nodeId)
{
    /* ① 先把所有容量预留好（任一失败 ⇒ 图不变） */
    XmStatus st = xm::ad::AdNodeVecReserve(&g->nodes, &g->nodeCap, g->nodeCount + 1);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = xm::ad::I32VecReserve(&g->argPool, &g->argCap, g->argCount + argc);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (isInput) {
        st = xm::ad::I32VecReserve(&g->inputs, &g->inputCap, g->inputCount + 1);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
    }

    /* ② 落盘 */
    XmAdGraphNode* node = &g->nodes[g->nodeCount];
    node->op = op;
    node->argc = argc;
    node->argOffset = g->argCount;
    node->inputIndex = isInput ? g->inputCount : -1;
    node->constant = constant;
    node->isConstant = isConstant ? 1u : 0u;
    node->isInput = isInput ? 1u : 0u;
    for (int32_t i = 0; i < argc; ++i) {
        g->argPool[g->argCount + i] = args[i];
    }
    g->argCount += argc;
    if (isInput) {
        g->inputs[g->inputCount] = g->nodeCount;
        ++g->inputCount;
    }
    *nodeId = g->nodeCount;
    ++g->nodeCount;
    return XM_OK;
}

} /* namespace */

/* ═══════════════════════════════════════════════════════════════════════
 * 公共面
 * ═══════════════════════════════════════════════════════════════════════ */

XmStatus XmAdGraph_Create(XmAdGraph** out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(sizeof(XmAdGraph), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmAdGraph* g = static_cast<XmAdGraph*>(raw);
    g->nodes = nullptr;
    g->nodeCount = 0;
    g->nodeCap = 0;
    g->argPool = nullptr;
    g->argCount = 0;
    g->argCap = 0;
    g->inputs = nullptr;
    g->inputCount = 0;
    g->inputCap = 0;
    g->outputs = nullptr;
    g->outputCount = 0;
    g->outputCap = 0;
    g->finalized = 0u;
    g->evaluating = 0u;
    g->registry = nullptr;
    *out = g;
    return XM_OK;
}

XmStatus XmAdGraph_Destroy(XmAdGraph* g)
{
    if (g == nullptr) {
        return XM_BAD_PARAM;
    }
    DestroyRaw(g);
    return XM_OK;
}

XmStatus XmAdGraph_SetRegistry(XmAdGraph* g, const XmAdRegistry* reg)
{
    if (g == nullptr) {
        return XM_BAD_PARAM;
    }
    if (g->finalized != 0u) {
        return XM_INVALID_STATE;
    }
    g->registry = reg;
    return XM_OK;
}

XmStatus XmAdGraph_Constant(XmAdGraph* g, double value, int32_t* nodeId)
{
    if ((g == nullptr) || (nodeId == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (g->finalized != 0u) {
        return XM_INVALID_STATE;
    }
    if (Xm_IsNaN(value)) {
        return XM_BAD_PARAM;
    }
    return AppendNode(g, XM_AD_OP_UNKNOWN, 0, nullptr, false, true, value, nodeId);
}

XmStatus XmAdGraph_Input(XmAdGraph* g, int32_t* nodeId)
{
    if ((g == nullptr) || (nodeId == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (g->finalized != 0u) {
        return XM_INVALID_STATE;
    }
    return AppendNode(g, XM_AD_OP_UNKNOWN, 0, nullptr, true, false, 0.0, nodeId);
}

XmStatus XmAdGraph_Apply(XmAdGraph* g, XmAdOp op, const int32_t* args, int32_t argc, int32_t* nodeId)
{
    if ((g == nullptr) || (nodeId == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (g->finalized != 0u) {
        return XM_INVALID_STATE;
    }
    if (!xm::ad::AdOpValid(op)) {
        return XM_BAD_PARAM;
    }
    if (argc < 0) {
        return XM_BAD_PARAM;
    }
    if ((argc > 0) && (args == nullptr)) {
        return XM_BAD_PARAM;
    }
    int32_t argcMin = 0;
    int32_t argcMax = 0;
    const XmStatus stArity = xm::ad::AdOpArity(op, &argcMin, &argcMax);
    if (!XM_SUCCEEDED(stArity)) {
        return stArity;
    }
    if ((argc < argcMin) || ((argcMax >= 0) && (argc > argcMax))) {
        return XM_BAD_PARAM;
    }
    for (int32_t i = 0; i < argc; ++i) {
        if ((args[i] < 0) || (args[i] >= g->nodeCount)) {
            return XM_BAD_PARAM;
        }
    }
    return AppendNode(g, op, argc, args, false, false, 0.0, nodeId);
}

XmStatus XmAdGraph_Output(XmAdGraph* g, int32_t nodeId)
{
    if (g == nullptr) {
        return XM_BAD_PARAM;
    }
    if (g->finalized != 0u) {
        return XM_INVALID_STATE;
    }
    if ((nodeId < 0) || (nodeId >= g->nodeCount)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = xm::ad::I32VecReserve(&g->outputs, &g->outputCap, g->outputCount + 1);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    g->outputs[g->outputCount] = nodeId;
    ++g->outputCount;
    return XM_OK;
}

XmStatus XmAdGraph_Finalize(XmAdGraph* g)
{
    if (g == nullptr) {
        return XM_BAD_PARAM;
    }
    g->finalized = 1u; /* 幂等 */
    return XM_OK;
}

XmStatus XmAdGraph_NodeInfo(const XmAdGraph* g, int32_t nodeId, XmAdNodeInfo* out)
{
    if ((g == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmAdNodeInfo))) {
        return XM_BAD_PARAM;
    }
    if ((nodeId < 0) || (nodeId >= g->nodeCount)) {
        return XM_BAD_PARAM;
    }
    const XmAdGraphNode& node = g->nodes[nodeId];
    out->nodeId = nodeId;
    out->argc = node.argc;
    out->opcode = static_cast<int32_t>(node.op);
    out->isConstant = node.isConstant;
    out->isInput = node.isInput;
    out->reserved[0] = 0u;
    out->reserved[1] = 0u;
    out->reserved[2] = 0u;
    out->reserved[3] = 0u;
    out->reserved[4] = 0u;
    out->reserved[5] = 0u;
    return XM_OK;
}

/* ═══════════════════════════════════════════════════════════════════════
 * 内部工具（GraphInternal.h 声明）
 * ═══════════════════════════════════════════════════════════════════════ */

namespace xm {
namespace ad {

XmStatus I32VecReserve(int32_t** data, int32_t* cap, int32_t need)
{
    if (need <= *cap) {
        return XM_OK;
    }
    int32_t newCap = (*cap > 0) ? *cap : 16;
    while (newCap < need) {
        if (newCap > (INT32_MAX / 2)) {
            newCap = need;
            break;
        }
        newCap *= 2;
    }
    void* raw = nullptr;
    const XmStatus st = XmMem_Realloc(*data, static_cast<size_t>(newCap) * sizeof(int32_t), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st; /* 原数组保持有效 */
    }
    *data = static_cast<int32_t*>(raw);
    *cap = newCap;
    return XM_OK;
}

XmStatus AdNodeVecReserve(XmAdGraphNode** data, int32_t* cap, int32_t need)
{
    if (need <= *cap) {
        return XM_OK;
    }
    int32_t newCap = (*cap > 0) ? *cap : 16;
    while (newCap < need) {
        if (newCap > (INT32_MAX / 2)) {
            newCap = need;
            break;
        }
        newCap *= 2;
    }
    void* raw = nullptr;
    const XmStatus st =
        XmMem_Realloc(*data, static_cast<size_t>(newCap) * sizeof(XmAdGraphNode), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *data = static_cast<XmAdGraphNode*>(raw);
    *cap = newCap;
    return XM_OK;
}

int32_t AdDeclaredOpCount(void)
{
    /* 已声明的算子：XM_AD_OP_UNKNOWN（未标识哨兵）+ 38 个真实算子 */
    return static_cast<int32_t>(XM_AD_OP_ERF) + 1;
}

bool AdOpValid(XmAdOp op)
{
    /* **手法 ②（21 篇）**：按字节取原始整数值再判范围 —— 全程不做枚举类型化读取。
     * 为什么必须这样做：调用方可能拿着**另一个版本**的头编译（ABI 不匹配）⇒ 传进来的
     * 值可能超出本库的枚举取值域 ⇒ 此时按枚举类型读取本身就是 UB（UBSan 会判
     * "load of value 99, which is not a valid value for type 'XmAdOp'"）⇒ 必须走字节。
     * static_assert 把枚举宽度钉死：宽度一变，本函数的字节读取就会读错。 */
    static_assert(sizeof(XmAdOp) == sizeof(int32_t),
                  "XmAdOp 宽度变化时本函数的字节读取会读错（手法 ② 的前提）");
    int32_t raw = 0;
    std::memcpy(&raw, &op, sizeof raw);
    return (raw >= static_cast<int32_t>(XM_AD_OP_ADD)) &&
           (raw <= static_cast<int32_t>(XM_AD_OP_ERF));
}

XmStatus AdOpArity(XmAdOp op, int32_t* argcMin, int32_t* argcMax)
{
    if ((argcMin == nullptr) || (argcMax == nullptr)) {
        return XM_BAD_PARAM;
    }
    return OpArity<double>(op, argcMin, argcMax);
}

bool AdOpIsFamily(XmAdOp op)
{
    switch (op) {
    case XM_AD_OP_ERF:
    case XM_AD_OP_GAMMA:
    case XM_AD_OP_LGAMMA:
    case XM_AD_OP_ZETA:
    case XM_AD_OP_BESSEL:
    case XM_AD_OP_HYPER:
    case XM_AD_OP_ELLIP:
        return true;
    default:
        return false;
    }
}

} /* namespace ad */
} /* namespace xm */
