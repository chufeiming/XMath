/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SymEngineBridge.cpp
 *  模块:   symbolic（L2 符号代数对接层） / bridge（IR ↔ 外部符号内核的双向桥）
 *  职责:   IR 与外部符号内核之间的双向转换（XM_HAVE_SYMENGINE 守卫）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 桥是双向的、两个方向语义地位不同**：外部内核 → IR 是**收窄**
 *      （外部的节点种类远多于本层 IR ⇒ 不可映射的节点一律 `XM_UNSUPPORTED`，
 *      **不做近似降级**）；IR → 外部内核是**扩展**（本层每个节点都有对应构造）。
 *
 *      **R2 后端缺席 ⇒ 桥不可用**：本机构型没有该后端的构建路径 ⇒ 桥的可用性
 *      入口恒为"不可用"，公共面的后端探测据此报告"缺席"。
 *
 *      **R3 本文件是唯一允许包含外部符号内核头的两处之一**（另一处是
 *      `SymEngineInit.cpp`）⇒ 外部后端的类型**永不**出现在公共 ABI 上
 *      （06 篇 §6 锚点 23、锚点 24）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、symbolic/bridge、symbolic/internal（Ir.hpp）
 *  导出:   xm::sym::XmI_SymEngineBridgeAvailable（层内共享助手）
 *  不变量: ① 后端缺席时桥的可用性入口恒为"不可用"；② 公共面不出现外部类型
 *  线程:   reentrant（无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— 外部后端双向桥）
 *============================================================================*/
#include "XMath/Symbolic/Bridge.h"

#include "Symbolic/Internal/Ir.hpp"

#if XM_HAVE_SYMENGINE
/* ⚠ 本仓**没有**该后端的构建路径（ADR-3 零强制外部依赖）⇒ 该分支不可达；
 *   它存在的意义是**固定唯一允许包含外部后端头的位置**（06 篇 §6 锚点 24）。 */
#include <symengine/basic.h>
#endif

namespace xm::sym {

/// 外部符号内核的运行期初始化（定义在 SymEngineInit.cpp）
XmStatus XmI_SymEngineInitOnce();

#if XM_HAVE_SYMENGINE

/// IR → 外部符号内核（**本版未落地**：白名单映射待实现）
XmStatus XmI_SymEngineToIr(const symengine::RCP<const symengine::Basic>& basic,
                            XmSymExprOpaque** out)
{
    (void)basic;
    (void)out;
    /* TODO(W-E): 按 06 篇 §2.3 的白名单实现双向转换（IR 的每个节点都有对应
     *             构造；外部节点种类不在白名单内 ⇒ 显式 XM_UNSUPPORTED）。 */
    return XM_UNSUPPORTED;
}

/// 外部符号内核 → IR（**本版未落地**：白名单外节点恒返回 XM_UNSUPPORTED）
XmStatus XmI_SymEngineFromIr(const XmSymExprOpaque* node,
                              symengine::RCP<const symengine::Basic>* out)
{
    (void)node;
    (void)out;
    return XM_UNSUPPORTED;
}

#endif /* XM_HAVE_SYMENGINE */

bool XmI_SymEngineBridgeAvailable()
{
    /* 桥可用 ⇔ 后端在场且运行期初始化成功（初始化幂等、只做一次）。 */
    return XM_SUCCEEDED(XmI_SymEngineInitOnce());
}

} /* namespace xm::sym */
