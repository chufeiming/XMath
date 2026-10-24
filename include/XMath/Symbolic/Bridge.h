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
 *      2026-10-25  rev2  **补登记取 `[EVOLVING]` 的理由与冻结条件**（W-N4f；
 *                       23 篇 §3 五件套第 2 件「稳定级」）：本头 7 条 `[EVOLVING]`
 *                       声明（5 个类型 + 2 个函数）的 `@note` 各写明
 *                       ① 当前为何不能冻结（能力集合 / 后端编号分配规则 / 结构字段
 *                       语义等**具体的不确定对象**，不写套话）② 冻结条件（可判定的
 *                       事件 + 一次 ABI 基线重生成后保持不变）⇒ **只改注释 ⇒
 *                       公共 API 签名与 ABI 零漂移**。另：5 处类型声明的相邻注释
 *                       块由**行注释**改为**块注释**（取级理由必须落在**可解析的
 *                       `@note` 段**里 —— 行注释形式切不出 Doxygen 标签段）。
 *      2026-10-25  rev3  **订正一处过时的能力说明**（W-N4f 报出，负责人核实）：
 *                       `XmSym_Capability` 的 `@note` 原写「`XM_SYM_CAP_EVAL_F64` …… 但
 *                       **本版该入口是恒定拒绝**（依赖 L0-Arith 的「有理数 → double」入口，
 *                       由该层并行补齐）⇒ 调用方**不得**据此假定 f64 求值当前可用」——
 *                       而 `Eval.h` rev2（2026-10-23）与 `src/Symbolic/Eval/Evaluate.cpp`
 *                       rev2 已写明「**f64 入口解除恒定拒绝**」（L0 的 `XmRational_ToDouble`
 *                       已交卷验收），实现亦确实调用该入口（`Evaluate.cpp` 内的
 *                       `XmRational_ToDouble` 调用），且有测试锚
 *                       （`tests/Unit/Symbolic/TestSymbolic.cpp`「f64 求值：常量子式 1/3
 *                       求值成功」等）⇒ ⇒ 原 `@note` 与实现**矛盾**（公共头承诺 ≠ 实现）
 *                       ⇒ 本次**只改注释**把它订正为「当前可用」⇒ **公共 API 签名与
 *                       ABI 零漂移**。
 *============================================================================*/
#ifndef XMATH_SYMBOLIC_BRIDGE_H
#define XMATH_SYMBOLIC_BRIDGE_H

#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 能力标识（路由表的键）。[EVOLVING]
 * @note 本枚举的每个成员都必须在能力表里**恰有一行**（06 篇 §6 锚点 9）。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本枚举是**能力路由表的键**，而能力边界本身仍在
 *       裁定中：19 篇 §4 与 20 篇 §2.4 的 L2 能力表**尚未收录**本层的可判定号
 *       通道（06 篇 §4.5 的待裁项）⇒「哪些能力归本层、哪些归外部后端」的成员
 *       集合还会增删 ⇒ 枚举的**成员集合与编号分配**都未定稿；
 *       ② **冻结条件**——19 篇 §4 与 20 篇 §2.4 的 L2 能力表**与** 06 篇 §4.5
 *       的待裁项一并裁定定稿 ⇒ 能力集合冻结 ⇒ 本枚举的成员集合在一次 ABI 基线
 *       重生成后保持不变 ⇒ 随**负责人统一重生成 ABI 基线**（06 篇 §2.2「冻结
 *       说明」第 2 条）再改标 `[STABLE]`。
 */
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

/**
 * @brief 能力在本构型下的**实际处置**。[EVOLVING]
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——三值的**语义分界**（`EXTERNAL` = 能力存在但不
 *       在本层；`UNSUPPORTED` = 本层与外部都不提供、或后端未编入）**已被订正过
 *       一次**（06 篇 §4.4：原表把后 7 项写成 `XM_UNSUPPORTED` 的写法作废）
 *       ⇒ 语义仍在演进；且每个取值的**判定依据**是能力 ID 集合（能力表未定稿）；
 *       ② **冻结条件**——能力 ID 集合定稿 **且** 06 篇 §4.4 的三值口径经一次
 *       复核确认不再被订正 ⇒ 本枚举的成员集合与语义在一次 ABI 基线重生成后
 *       保持不变 ⇒ 随**负责人统一重生成 ABI 基线**（06 篇 §2.2「冻结说明」第
 *       2 条）再改标 `[STABLE]`。
 */
typedef enum XmSymCapAction {
    XM_SYM_ACTION_INTERNAL    = 0, ///< 本层内置提供者（本构型可用）
    XM_SYM_ACTION_EXTERNAL    = 1, ///< 交给外部后端（本层只提供桥）
    XM_SYM_ACTION_UNSUPPORTED = 2  ///< 本层与外部都不提供 / 后端未编入
} XmSymCapAction;

/**
 * @brief 能力归属的查询结果（版本化结构）。[EVOLVING]
 * @note 调用方必须把 `structSize` 填成 `sizeof(XmSymCapability)`。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本结构的字段**逐个绑定**未定稿的上游语义：
 *       `capId` 绑定能力 ID 集合、`internalProvider` / `externalProvider` 是
 *       **静态属性**（能力边界一变即变）、`action` 绑定三值语义 ⇒ 字段集合与
 *       字段语义都可能随能力裁定而变；
 *       ② **冻结条件**——能力 ID 集合与三值语义定稿 **且** 本结构的字段集合在
 *       一次 ABI 基线重生成后保持不变 ⇒ 随**负责人统一重生成 ABI 基线**
 *       （06 篇 §2.2「冻结说明」第 2 条）再改标 `[STABLE]`。
 */
typedef struct XmSymCapability {
    uint32_t structSize;       ///< 结构尺寸（调用方必须填 sizeof(XmSymCapability)）
    int32_t  capId;            ///< 能力标识（XmSymCapId）
    int32_t  internalProvider; ///< 1 = 本层**声明**有内置提供者（静态属性）
    int32_t  externalProvider; ///< 1 = 外部后端负责
    int32_t  action;           ///< 实际处置（XmSymCapAction）
    uint8_t  reserved[4];      ///< 预留；必须置 0
} XmSymCapability;

/**
 * @brief 外部符号后端的标识。[EVOLVING]
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——**后端集合与其编号分配规则尚未定稿**：本枚举
 *       当前只登记三个外部后端，而 06 篇 §2.3 已登记「SymEngine 的可选整数后端
 *       列表未直接验证」，形态 (A) / (B) / (C) 的取舍也留有「(B) 是否补做」的
 *       待裁项 ⇒ 成员集合与编号都还会变 ⇒「编号一经发布不得重排」这条承诺现在
 *       还不能给出；
 *       ② **冻结条件**——后端集合与编号分配规则**定稿**（含形态 (B) 的去留裁定）
 *       **且** 本枚举的成员集合在一次 ABI 基线重生成后保持不变 ⇒ 随**负责人
 *       统一重生成 ABI 基线**（06 篇 §2.2「冻结说明」第 2 条）再改标 `[STABLE]`。
 */
typedef enum XmSymBackendId {
    XM_SYM_BACKEND_SYMENGINE = 0, ///< 外部 C++ 符号内核
    XM_SYM_BACKEND_FLINT     = 1, ///< 外部精确代数 / 球算术库
    XM_SYM_BACKEND_SYMPY     = 2  ///< 外部 Python 符号生态
} XmSymBackendId;

/**
 * @brief 后端探测结果（版本化结构）。[EVOLVING]
 * @note 调用方必须把 `structSize` 填成 `sizeof(XmSymBridgeInfo)`。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——`backendId` 绑定**未定稿**的后端编号集合，
 *       `available` 绑定「本构型是否编入该后端」的探测口径 ⇒ 字段语义随后端
 *       集合与构型矩阵（`XM_HAVE_SYMENGINE` / `XM_HAVE_FLINT` 的取值）而变；
 *       ② **冻结条件**——后端集合与编号分配规则定稿 **且** 本结构的字段集合在
 *       一次 ABI 基线重生成后保持不变 ⇒ 随**负责人统一重生成 ABI 基线**
 *       （06 篇 §2.2「冻结说明」第 2 条）再改标 `[STABLE]`。
 */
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
 *       且该入口**当前可用**：L0-Arith 的「有理数 → double」转换（`XmRational_ToDouble`）
 *       已交卷验收 ⇒ L2 的 f64 求值通道**已接通**（`Eval.h` rev2 / `Evaluate.cpp` rev2）
 *       ⇒ ⇒ 调用方**可以**据此假定 f64 求值当前可用（其误差界与可判定性语义见
 *       `XmSym_Evaluate` 的契约）。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本入口返回的是**能力路由表的结论**，而路由表是
 *       **纯静态数据**却尚未定稿（能力集合、三值语义、构型依赖的降级规则都还在
 *       裁定中，06 篇 §4.4）⇒ 返回值语义（哪些 `capId` 返回 `EXTERNAL`）随表
 *       而变；
 *       ② **冻结条件**——路由表的数据与语义定稿 **且** 本入口的成功/失败码清单
 *       在一次 ABI 基线重生成后保持不变 ⇒ 随**负责人统一重生成 ABI 基线**
 *       （06 篇 §2.2「冻结说明」第 2 条）再改标 `[STABLE]`。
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
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本入口的结论依赖**后端集合与编号规则**（未定稿）
 *       与**探测口径**（缺席 ⇒ `available == 0` 且恒返回 `XM_OK`）⇒ 结论语义会
 *       随后端集合与构型矩阵变化而变；
 *       ② **冻结条件**——后端集合与编号分配规则定稿 **且** 本入口的成功/失败码
 *       清单在一次 ABI 基线重生成后保持不变 ⇒ 随**负责人统一重生成 ABI 基线**
 *       （06 篇 §2.2「冻结说明」第 2 条）再改标 `[STABLE]`。
 * @see XmSym_Capability()
 */
XmStatus XmSym_BridgeQuery(int32_t backend_id, XmSymBridgeInfo* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SYMBOLIC_BRIDGE_H */
