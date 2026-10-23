/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Bridge.h
 *  模块:   symbolic（L2 符号代数对接层） / bridge（能力归属与后端探测）
 *  职责:   能力归属路由表与外部后端探测的公共面
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 两个字段，两件事**：`internalProvider` 是**静态属性**（本层**声明**
 *      有内置提供者，不随构型变化）；`action` 是**本构型下的实际处置**
 *      （内置 / 交给外部 / 不支持）。把两者混成一个字段 ⇒ 调用方无法区分
 *      「本层将来会做」与「本层现在就能做」（06 篇 §4.4 的路由表语义）。
 *
 *      **R2 公共面零外部后端命中**：本头全文不出现任何外部符号后端库名
 *      （06 篇 §6 锚点 23）⇒ 后端只以**枚举号**出现，公共 ABI 与后端解耦。
 *
 *      **R3 探测不是调用**：后端缺席时 `XmSym_BridgeQuery` 仍返回 XM_OK 且
 *      `available == 0`（"这个构型里有没有它"是一个**可回答**的问题）⇒ 不得
 *      返回 XM_UNSUPPORTED（那会把"缺席"说成"不支持"）。
 *
 *      **R4 版本化结构**：`structSize` 由调用方填写，实现据此校验布局版本；
 *      预留字节必须为 0（调用方填 0，实现写出时也置 0）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status
 *  导出:   XmSymCapId、XmSymCapAction、XmSymCapability、XmSymBackendId、
 *          XmSymBridgeInfo、XmSym_Capability、XmSym_BridgeQuery
 *  不变量: ① 能力表是**数据**（常量表），不是散落的分支；
 *          ② 失败路径不改写任何出参（22 篇 §3.1）
 *  线程:   immutable（只读常量表）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— 能力路由与后端探测）
 *============================================================================*/
#ifndef XMATH_SYMBOLIC_BRIDGE_H
#define XMATH_SYMBOLIC_BRIDGE_H

#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 能力标识（路由表的键）[EVOLVING]
/// @note 本枚举的每个成员都必须在能力表里**恰有一行**（06 篇 §6 锚点 9）。
typedef enum XmSymCapId {
    XM_SYM_CAP_CONST_FOLD         = 0,  ///< 常量折叠（纯精确有理算术）
    XM_SYM_CAP_EVAL_F64           = 1,  ///< f64 求值 + 误差界
    XM_SYM_CAP_EVAL_EXACT_RATIONAL = 2, ///< 常量子式的精确有理求值
    XM_SYM_CAP_EXACT_EQUALITY     = 3,  ///< 可判定号通道（精确相等判定）
    XM_SYM_CAP_SIMPLIFY           = 4,  ///< 符号化简
    XM_SYM_CAP_DIFF               = 5,  ///< 符号微分
    XM_SYM_CAP_INTEGRATE          = 6,  ///< 符号积分
    XM_SYM_CAP_SERIES             = 7,  ///< 级数展开
    XM_SYM_CAP_SOLVE              = 8,  ///< 方程组求解
    XM_SYM_CAP_PRINT_LATEX        = 9,  ///< LaTeX 排版输出
    XM_SYM_CAP_PRINT_MATHML       = 10  ///< MathML 排版输出
} XmSymCapId;

/// 能力在本构型下的**实际处置**[EVOLVING]
typedef enum XmSymCapAction {
    XM_SYM_ACTION_INTERNAL    = 0, ///< 本层内置提供者（本构型可用）
    XM_SYM_ACTION_EXTERNAL    = 1, ///< 交给外部后端（本层只提供桥）
    XM_SYM_ACTION_UNSUPPORTED = 2  ///< 本层与外部都不提供 / 后端未编入
} XmSymCapAction;

/// 能力归属的查询结果（版本化结构）[EVOLVING]
/// @note 调用方必须把 `structSize` 填成 `sizeof(XmSymCapability)`。
typedef struct XmSymCapability {
    uint32_t structSize;       ///< 结构尺寸（调用方必须填 sizeof(XmSymCapability)）
    int32_t  capId;            ///< 能力标识（XmSymCapId）
    int32_t  internalProvider; ///< 1 = 本层**声明**有内置提供者（静态属性）
    int32_t  externalProvider; ///< 1 = 外部后端负责
    int32_t  action;           ///< 实际处置（XmSymCapAction）
    uint8_t  reserved[4];      ///< 预留；必须置 0
} XmSymCapability;

/// 外部符号后端的标识[EVOLVING]
typedef enum XmSymBackendId {
    XM_SYM_BACKEND_SYMENGINE = 0, ///< 外部 C++ 符号内核
    XM_SYM_BACKEND_FLINT     = 1, ///< 外部精确代数 / 球算术库
    XM_SYM_BACKEND_SYMPY     = 2  ///< 外部 Python 符号生态
} XmSymBackendId;

/// 后端探测结果（版本化结构）[EVOLVING]
/// @note 调用方必须把 `structSize` 填成 `sizeof(XmSymBridgeInfo)`。
typedef struct XmSymBridgeInfo {
    uint32_t structSize;  ///< 结构尺寸（调用方必须填 sizeof(XmSymBridgeInfo)）
    int32_t  backendId;   ///< 后端标识（XmSymBackendId）
    int32_t  available;   ///< 1 = 本构型编入了该后端
    uint8_t  reserved[4]; ///< 预留；必须置 0
} XmSymBridgeInfo;

/**
 * @brief 查询一项能力的归属与本构型下的实际处置。[EVOLVING]
 * @param[in]  cap_id 能力标识（XmSymCapId 之一）。
 * @param[out] out    查询结果（调用方必须先填好 `out->structSize`）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM cap_id 不在枚举范围内；out 为空；out->structSize 与
 *                    sizeof(XmSymCapability) 不一致。
 * @note `internalProvider` 是**静态属性**（不随构型变化）；`action` 是**本构型
 *       下的实际处置**：本层内置且可用 ⇒ INTERNAL；由外部后端负责 ⇒ EXTERNAL；
 *       本层与外部都不提供（或后端未编入）⇒ UNSUPPORTED。
 * @note `XM_SYM_CAP_EVAL_F64` 的 `action` 为 INTERNAL（能力归属在本层），
 *       但**本版该入口是恒定拒绝**（依赖 L0-Arith 的「有理数 → double」入口，
 *       由该层并行补齐）⇒ 调用方**不得**据此假定 f64 求值当前可用。
 * @see XmSym_Evaluate()
 */
XmStatus XmSym_Capability(int32_t cap_id, XmSymCapability* out);

/**
 * @brief 探测某个外部后端在本构型中是否可用。[EVOLVING]
 * @param[in]  backend_id 后端标识（XmSymBackendId 之一）。
 * @param[out] out        探测结果（调用方必须先填好 `out->structSize`）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM backend_id 不在枚举范围内；out 为空；out->structSize 与
 *                    sizeof(XmSymBridgeInfo) 不一致。
 * @note **探测恒返回 XM_OK**（"这个构型里有没有它"是可回答的问题）；缺席时
 *       `out->available == 0`。本机构型三个后端**都未编入**。
 * @see XmSym_Capability()
 */
XmStatus XmSym_BridgeQuery(int32_t backend_id, XmSymBridgeInfo* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SYMBOLIC_BRIDGE_H */
