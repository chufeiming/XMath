/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Capability.cpp
 *  模块:   symbolic（L2 符号代数对接层） / query（能力归属路由表与后端探测）
 *  职责:   能力归属路由表（常量表）与外部后端的在场性探测
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 路由表是数据不是分支**：每项能力一行（标识 / 内置提供者 / 外部提供
 *      者 / 处置 / 后端依赖）⇒ 可被测试**逐条断言**（06 篇 §6 锚点 9、锚点 10），
 *      也避免了"同一张表散落在七八个 if 里"。
 *
 *      **R2 两个字段两件事**：`internalProvider` 是**静态属性**（本层声明有内置
 *      提供者，不随构型变化）；`action` 是**本构型下的实际处置**。把两者混成
 *      一个字段 ⇒ 调用方无法区分「本层将来会做」与「本层现在就能做」。
 *
 *      **R3 后端缺席 ⇒ 处置降为不支持**：可判定号通道的内置提供者依赖精确代数
 *      后端（FLINT `ca`）⇒ 后端未编入时该能力的处置是 `XM_SYM_ACTION_UNSUPPORTED`
 *      （**不**是"内部"）——这是本层唯一一处依赖构型的地方，规则写在**一处**
 *      （`ResolveAction`）而不是散在表外。
 *
 *      **R4 探测恒返回成功**：后端缺席时 `available == 0` 而**不是**错误码
 *      （"这个构型里有没有它"是可回答的问题）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、symbolic/bridge
 *  导出:   XmSym_Capability、XmSym_BridgeQuery
 *  不变量: ① 表项与公共枚举 `XmSymCapId` **逐条对应**（个数、顺序）；
 *          ② 失败路径不改写任何出参（22 篇 §3.1）
 *  线程:   immutable（只读常量表）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— 能力路由与后端探测）
 *============================================================================*/
#include "XMath/Symbolic/Bridge.h"

namespace xm::sym {

/// 外部符号后端在本构型中是否编入（定义在 Bridge/SymEngineBridge.cpp）
bool XmI_SymEngineBridgeAvailable();

} /* namespace xm::sym */

namespace {

/// 内置提供者依赖的后端
enum class XmI_BackendNeed : uint8_t {
    kNone  = 0,  ///< 不依赖外部后端
    kFlint = 1   ///< 依赖精确代数后端（FLINT `ca`）
};

/// 能力路由表的一行
struct XmI_CapabilityRow {
    XmSymCapId     capId;            ///< 能力标识
    int32_t        internalProvider; ///< 1 = 本层**声明**有内置提供者（静态属性）
    int32_t        externalProvider; ///< 1 = 外部后端负责
    XmSymCapAction action;           ///< 后端在场时的处置
    XmI_BackendNeed backend;         ///< 内置提供者的后端依赖
};

/// 能力路由表（只读常量表；与 `XmSymCapId` 逐条对应）
const XmI_CapabilityRow kCapabilityTable[] = {
    {XM_SYM_CAP_CONST_FOLD, 1, 0, XM_SYM_ACTION_INTERNAL, XmI_BackendNeed::kNone},
    {XM_SYM_CAP_EVAL_F64, 1, 0, XM_SYM_ACTION_INTERNAL, XmI_BackendNeed::kNone},
    {XM_SYM_CAP_EVAL_EXACT_RATIONAL, 1, 0, XM_SYM_ACTION_INTERNAL, XmI_BackendNeed::kNone},
    {XM_SYM_CAP_EXACT_EQUALITY, 1, 1, XM_SYM_ACTION_INTERNAL, XmI_BackendNeed::kFlint},
    {XM_SYM_CAP_SIMPLIFY, 0, 1, XM_SYM_ACTION_EXTERNAL, XmI_BackendNeed::kNone},
    {XM_SYM_CAP_DIFF, 0, 1, XM_SYM_ACTION_EXTERNAL, XmI_BackendNeed::kNone},
    {XM_SYM_CAP_INTEGRATE, 0, 1, XM_SYM_ACTION_EXTERNAL, XmI_BackendNeed::kNone},
    {XM_SYM_CAP_SERIES, 0, 1, XM_SYM_ACTION_EXTERNAL, XmI_BackendNeed::kNone},
    {XM_SYM_CAP_SOLVE, 0, 1, XM_SYM_ACTION_EXTERNAL, XmI_BackendNeed::kNone},
    {XM_SYM_CAP_PRINT_LATEX, 0, 1, XM_SYM_ACTION_EXTERNAL, XmI_BackendNeed::kNone},
    {XM_SYM_CAP_PRINT_MATHML, 0, 1, XM_SYM_ACTION_EXTERNAL, XmI_BackendNeed::kNone},
};

/// 路由表的长度
constexpr int32_t kCapabilityCount =
    static_cast<int32_t>(sizeof(kCapabilityTable) / sizeof(kCapabilityTable[0]));

/// 精确代数后端（FLINT）在本构型中是否编入
bool XmI_FlintPresent()
{
#if XM_HAVE_FLINT
    return true;
#else
    return false;
#endif
}

/// 本构型下的实际处置（**唯一**一处依赖构型的规则）
XmSymCapAction ResolveAction(const XmI_CapabilityRow& row)
{
    if ((row.backend == XmI_BackendNeed::kFlint) && !XmI_FlintPresent()) {
        return XM_SYM_ACTION_UNSUPPORTED;   /* 后端未编入 ⇒ 该能力当前不可用 */
    }
    return row.action;
}

/// 按标识查表（查不到返回空指针）
const XmI_CapabilityRow* FindRow(int32_t cap_id)
{
    for (int32_t i = 0; i < kCapabilityCount; ++i) {
        if (static_cast<int32_t>(kCapabilityTable[i].capId) == cap_id) {
            return &kCapabilityTable[i];
        }
    }
    return nullptr;
}

} /* namespace */

XmStatus XmSym_Capability(int32_t cap_id, XmSymCapability* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != sizeof(XmSymCapability)) {
        return XM_BAD_PARAM;
    }
    const XmI_CapabilityRow* row = FindRow(cap_id);
    if (row == nullptr) {
        return XM_BAD_PARAM;
    }
    XmSymCapability info{};
    info.structSize       = sizeof(XmSymCapability);
    info.capId            = static_cast<int32_t>(row->capId);
    info.internalProvider = row->internalProvider;
    info.externalProvider = row->externalProvider;
    info.action           = static_cast<int32_t>(ResolveAction(*row));
    info.reserved[0]      = 0u;
    info.reserved[1]      = 0u;
    info.reserved[2]      = 0u;
    info.reserved[3]      = 0u;
    *out = info;
    return XM_OK;
}

XmStatus XmSym_BridgeQuery(int32_t backend_id, XmSymBridgeInfo* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != sizeof(XmSymBridgeInfo)) {
        return XM_BAD_PARAM;
    }
    XmSymBridgeInfo info{};
    info.structSize = sizeof(XmSymBridgeInfo);
    info.backendId  = backend_id;
    info.available  = 0;
    info.reserved[0] = 0u;
    info.reserved[1] = 0u;
    info.reserved[2] = 0u;
    info.reserved[3] = 0u;
    switch (backend_id) {
        case XM_SYM_BACKEND_SYMENGINE:
            info.available = xm::sym::XmI_SymEngineBridgeAvailable() ? 1 : 0;
            break;
        case XM_SYM_BACKEND_FLINT:
            info.available = XmI_FlintPresent() ? 1 : 0;
            break;
        case XM_SYM_BACKEND_SYMPY:
            break;   /* 进程外后端：本仓不编入，也没有进程内桥 */
        default:
            return XM_BAD_PARAM;   /* 越界的后端号 */
    }
    *out = info;
    return XM_OK;
}
