/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XMath.h
 *  模块:   xmath（伞头） / version
 *  职责:   版本标识与 L0 Core 契约的聚合声明
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **伞头只聚合，不引入实现**：包含本头即可拿到 L0 Core 契约；其余模块头由
 *      调用方按需包含（避免全量包含拖慢编译，也避免模块间隐式耦合）。
 *
 *      **伞头不被单独 include**：库内任何公共头都**不**包含本头——若某个头需要
 *      版本号，它应当包含 Core/Version.h 那一片，而不是绕道伞头。伞头只服务
 *      外部调用方"我要整套底座契约"的场景。
 *
 *      **版本三元组 + ABI 标签分开**：ABI 冻结粒度是 minor，故 ABI 版本单独
 *      常量化（XMATH_ABI_VERSION），便于门禁与 ABI 快照对账。
 *
 *      **骨架期约定**：尚未实现的 API 一律返回 XM_NOT_IMPLEMENTED（MILD 级），
 *      绝不返回伪成功——否则并行开发期会出现"编译过、行为错"的假绿灯。
 *------------------------------------------------------------------------------
 *  依赖:   core/class、core/diag、core/mem、core/precision、core/status、
 *          core/thread、core/version
 *  导出:   XM_VERSION_MAJOR、XM_VERSION_MINOR、XM_VERSION_PATCH、XMATH_ABI_VERSION、
 *          XmVersion_Ask、XmVersion_AskBuild（经 Core/Version.h 导出）
 *  不变量: ABI 版本随 minor 递增；骨架期所有未实现 API 返回 XM_NOT_IMPLEMENTED
 *  线程:   immutable
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/
#ifndef XMATH_XMATH_H
#define XMATH_XMATH_H

/* ── 基础契约聚合（伞头只聚合公共头，不含实现） ── */
#include "XMath/Core/Class.h"     ///< 库类型分类与能力查询
#include "XMath/Core/Diag.h"      ///< 断言与诊断（XM_CHECK / XM_PROPAGATE）
#include "XMath/Core/Mem.h"       ///< 分配器注入与作用域 Arena
#include "XMath/Core/Precision.h" ///< 精度策略与可验证契约
#include "XMath/Core/Status.h"    ///< 错误码与严重级
#include "XMath/Core/Thread.h"    ///< 并行策略与线程私有暂存
#include "XMath/Core/Version.h"   ///< 版本三元组、ABI 版本与构建信息

#endif /* XMATH_XMATH_H */
