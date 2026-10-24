/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Graph.h
 *  模块:   autodiff（L9 自动微分） / graph（算子图）
 *  职责:   算子图的构建（常量 / 输入 / 算子节点 / 输出标记 / 终结化）与原值求值
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 图是"形态无关"的中枢**：前向、反向、tape-free 三种形态**共用同一张图**
 *      与**同一张规则表** ⇒ 切换形态不换图、不改调用方代码，只换求值入口
 *      （13 篇 §4.1 的选型表）。若每种形态各建一套中间表示，"同一函数三种梯度"
 *      就变成三份代码、三份漂移。
 *
 *      **R2 图是纯数据，不含函数指针**：节点只记「算子 + 入边 + 常量值」⇒ 图可被
 *      序列化、可被缓存、可跨进程传递（15 篇 §2.5 的序列化原语复用本结构）。
 *      规则（函数指针）只存在于注册表里，由图**按算子与档**查表取得。
 *
 *      **R3 创建顺序即拓扑序**：入边只能指向**已存在**的节点 ⇒ 节点编号顺序本身
 *      就是一个合法拓扑序 ⇒ 求值顺序唯一且固定（13 篇 §2.3 的"拓扑序 + 节点编号
 *      共同确定"在此化为单一线性序）。这带来两条可测承诺：原函数值与朴素求值
 *      **逐位相同**；同输入 + 同分支路径下梯度**逐位可复现**（13 篇 §4.2）。
 *
 *      **R4 终结化不可逆**：`XmAdGraph_Finalize` 之后图结构冻结，再修改 ⇒
 *      `XM_INVALID_STATE`。理由：拓扑序一旦固化，改结构会让"已求值结果的顺序承诺"
 *      失效（13 篇 §5.1 的事务边界）。
 *
 *      **R5 图是 confined 对象**：同一图**不得**被多线程并发求值；跨线程使用返回
 *      `XM_INVALID_STATE`（13 篇 §4.2 的线程约束）。这不是性能取舍，是**求值顺序
 *      承诺**的前提——并发求值下伴随量的累加次序不可控，梯度就不再逐位可复现。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、autodiff/registry
 *  导出:   XmAdGraph、XmAdNodeInfo、XmAdResultInfo、XmAdEvalRequest、XmAdEvalResult、
 *          XM_AD_FLAG_*、XmAdGraph_Create、XmAdGraph_Destroy、XmAdGraph_SetRegistry、
 *          XmAdGraph_Constant、XmAdGraph_Input、XmAdGraph_Apply、XmAdGraph_Output、
 *          XmAdGraph_Finalize、XmAdGraph_NodeInfo、XmAdGraph_Evaluate
 *  不变量: ① 入边只指向已存在节点 ⇒ 节点编号序即拓扑序；
 *          ② 终结化后再修改 ⇒ XM_INVALID_STATE；
 *          ③ 求值失败时**不写** outputs / err / info（22 篇 §3.1）
 *  线程:   confined（一个图同一时刻只允许一个线程求值）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L9-T1：L9 自动微分层的算子图契约面）
 *      2026-10-24  rev2  **补登记 `XM_BAD_PARAM`**（26 篇 A-144 的反向判据
 *                      `--bidir` 命中本文件 1 条 ⇒ 逐条判读确认**真缺口 1 条**）：
 *                      `XmAdGraph_Create` 补 `@retval XM_BAD_PARAM`（out 为空指针
 *                      ⇒ 坏参数；实现见 `src/Autodiff/Graph.cpp`）⇒ **纯注释变更
 *                      ⇒ 公共 API 签名与 ABI 零漂移**。
 *      2026-10-24  rev3  **误差界出参由「可为 NULL」订正为「必填」**（26 篇 V1-001
 *                      契约订正）：`XmAdGraph_Evaluate` 的 `err` 传 NULL ⇒
 *                      `XM_BAD_PARAM`（03 篇 §3.3 / §8 范式 1 第 2 条）⇒ **公共 API
 *                      签名与 ABI 零漂移**（只改注释与失败语义）。
 *============================================================================*/
#ifndef XMATH_AUTODIFF_GRAPH_H
#define XMATH_AUTODIFF_GRAPH_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include "XMath/Autodiff/Registry.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 求值结果标志位（位掩码；见 XmAdResultInfo.flags）
#define XM_AD_FLAG_BRANCH_DEPENDENT  0x0001u ///< 导数只对"所走分支"有效
#define XM_AD_FLAG_NONDIFF_POINT     0x0002u ///< 求值路径经过不可微点
#define XM_AD_FLAG_EXACT_PRIMAL      0x0004u ///< 原函数值为精确值（如整数上求值）
#define XM_AD_FLAG_HIGH_ORDER        0x0008u ///< 本次结果为高阶导数
#define XM_AD_FLAG_REDUCED_PRECISION 0x0010u ///< 内部曾降精度（仅诊断用）

/// 算子图（不透明；布局私有，只经 XmAdGraph_* 接口访问）
typedef struct XmAdGraph XmAdGraph;

/**
 * @brief 节点元信息（版本化结构，调用方必须填 `structSize`）。[STABLE]
 */
typedef struct XmAdNodeInfo {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmAdNodeInfo)
    int32_t  nodeId;     ///< 节点编号；>= 0
    int32_t  argc;       ///< 输入节点数；0 = 常量节点
    int32_t  opcode;     ///< 节点算子（XmAdOp 取值）
    uint8_t  isConstant; ///< 1 = 常量节点（primal 为常量值）
    uint8_t  isInput;    ///< 1 = 输入节点（求值时从 inputs 数组取值）
    uint8_t  reserved[6];///< 尾部固定预留区；调用方必须置 0
} XmAdNodeInfo;

/**
 * @brief 求值结果信息（版本化结构，调用方必须填 `structSize`）。[STABLE]
 * @note `cert` 承载可判定性（03 篇 §4）：本层当前**恒为** `XM_CERT_UNVERIFIED`，
 *       理由见头文件的接缝说明（横切-V 的球 / 区间算术尚未落地）。
 */
typedef struct XmAdResultInfo {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmAdResultInfo)
    uint32_t flags;      ///< 标志位（XM_AD_FLAG_*）
    int64_t  nodeCount;  ///< 本次求值实际参与的节点数
    int64_t  branchTaken;///< 触发了分支判定的节点数
    XmCert   cert;       ///< 可判定性（03 篇 §4）
    int32_t  nOutputs;   ///< 本次写出的输出元素数
} XmAdResultInfo;

/**
 * @brief 求值请求（版本化结构，调用方必须填 `structSize`）。[STABLE]
 * @note 各求值入口共用本结构，但**使用的字段不同**：
 *       · `XmAdGraph_Evaluate` 用 inputs；
 *       · 方向导数与高阶入口另用 direction / outputNode；
 *       · 梯度入口用 outputNode（被求导的标量输出节点）。
 *       未被某入口使用的字段**不读**（不是死字段：它们被同结构的其它入口消费）。
 */
typedef struct XmAdEvalRequest {
    uint32_t      structSize; ///< 调用方必须填 sizeof(XmAdEvalRequest)
    const double* inputs;     ///< 输入节点的值（长度 nInputs）；可为 NULL（无输入时）
    int32_t       nInputs;    ///< 输入节点数；必须与图的输入节点数一致
    int32_t       outputNode; ///< 输出节点号（标量）；< 0 ⇒ 取最后一个被标记的输出
    const double* direction;  ///< 方向向量（长度 nDirection）；方向导数 / 高阶用
    int32_t       nDirection; ///< 方向向量长度
    int32_t       order;      ///< 高阶阶数 k（>= 1）；仅高阶入口使用
    int32_t       mode;       ///< 高阶模式（XmAdHighOrderMode）；仅高阶入口使用
} XmAdEvalRequest;

/**
 * @brief 求值输出（版本化结构，调用方必须填 `structSize`）。[STABLE]
 * @note 两段式契约（22 篇 §3.1）：调用方填 `out` 与 `outCap`；容量不足时返回
 *       `XM_OVERFLOW` 并在 `nOut` 写入**需求数**；其它失败码**一律不写**本结构。
 */
typedef struct XmAdEvalResult {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmAdEvalResult)
    double*  out;        ///< 输出缓冲（**调用方提供**）；可为 NULL（此时只查容量）
    int32_t  outCap;     ///< out 的容量（元素数）；< 0 ⇒ XM_BAD_PARAM
    int32_t  nOut;       ///< 实际写出的元素数；XM_OVERFLOW 时为需求数
} XmAdEvalResult;

/**
 * @brief 创建算子图。[STABLE]
 * @param[out] out 图指针；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空指针（失败时不写任何出参）。
 * @retval XM_OOM 分配失败（失败时不写任何出参）。
 * @note 新图默认使用**内建规则表**（全部内建算子）；可用
 *       `XmAdGraph_SetRegistry` 绑定自定义注册表实例。
 * @see XmAdGraph_Destroy, XmAdGraph_SetRegistry
 */
XmStatus XmAdGraph_Create(XmAdGraph** out);

/**
 * @brief 销毁算子图。[STABLE]
 * @param[in] g 图指针；不可为 NULL。
 * @return XmStatus 成功返回 XM_OK。
 * @note 销毁后不得再使用该指针（调用方负责生命周期管理）。
 * @see XmAdGraph_Create
 */
XmStatus XmAdGraph_Destroy(XmAdGraph* g);

/**
 * @brief 为图绑定一个注册表实例。[STABLE]
 * @param[in] g   图指针；不可为 NULL。
 * @param[in] reg 注册表实例；不可为 NULL（传 NULL 表示恢复内建规则表）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g 为空。
 * @retval XM_INVALID_STATE 图已终结（结构冻结 ⇒ 规则来源也随之冻结）。
 * @note 注册表实例的**生命周期必须覆盖图**（图不持有所有权）。
 * @see XmAutodiff_CreateRegistry
 */
XmStatus XmAdGraph_SetRegistry(XmAdGraph* g, const XmAdRegistry* reg);

/**
 * @brief 追加一个常量节点。[STABLE]
 * @param[in]  g      图指针；不可为 NULL。
 * @param[in]  value  常量值。
 * @param[out] nodeId 节点编号；不可为 NULL；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g / nodeId 为空；value 为 NaN（03 篇 §5.1：NaN 入参判坏参数）。
 * @retval XM_INVALID_STATE 图已终结。
 * @retval XM_OOM 节点数组扩容失败（失败时图完全不变）。
 * @note 节点创建是**原子**的：失败时图完全不变（13 篇 §5.1）。
 * @see XmAdGraph_Apply
 */
XmStatus XmAdGraph_Constant(XmAdGraph* g, double value, int32_t* nodeId);

/**
 * @brief 追加一个输入节点。[STABLE]
 * @param[in]  g      图指针；不可为 NULL。
 * @param[out] nodeId 节点编号；不可为 NULL；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g / nodeId 为空。
 * @retval XM_INVALID_STATE 图已终结。
 * @retval XM_OOM 节点数组扩容失败（失败时图完全不变）。
 * @note 输入节点的取值顺序 = **创建顺序**；求值时按该顺序从 `inputs` 数组取值。
 * @see XmAdGraph_Constant
 */
XmStatus XmAdGraph_Input(XmAdGraph* g, int32_t* nodeId);

/**
 * @brief 追加一个算子节点。[STABLE]
 * @param[in]  g     图指针；不可为 NULL。
 * @param[in]  op    算子标识（XmAdOp 取值）。
 * @param[in]  args  入边节点编号数组（长度 argc）；不可为 NULL（argc > 0 时）。
 * @param[in]  argc  入边元数；须落在算子的元数区间内。
 * @param[out] nodeId 节点编号；不可为 NULL；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g / nodeId / args 为空；op 非法；argc 越界；入边编号越界。
 * @retval XM_INVALID_STATE 图已终结。
 * @retval XM_OOM 节点数组或入边池扩容失败（失败时图完全不变）。
 * @note 入边**只能指向已存在节点** ⇒ 创建顺序即拓扑序（见盒式头 R3）。
 * @note 变元元数算子（`XM_AD_OP_SUM`）的 `argc` 由调用方给出，元数区间为 [1, -1]。
 * @see XmAdGraph_Finalize
 */
XmStatus XmAdGraph_Apply(XmAdGraph* g, XmAdOp op, const int32_t* args, int32_t argc, int32_t* nodeId);

/**
 * @brief 把一个节点标记为输出。[STABLE]
 * @param[in] g      图指针；不可为 NULL。
 * @param[in] nodeId 节点编号；须存在。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g 为空；nodeId 越界。
 * @retval XM_INVALID_STATE 图已终结。
 * @retval XM_OOM 输出数组扩容失败（失败时图完全不变）。
 * @note 同一节点可被标记多次（输出数组按标记顺序排列，重复项按重复次数写出）。
 * @see XmAdGraph_Evaluate
 */
XmStatus XmAdGraph_Output(XmAdGraph* g, int32_t nodeId);

/**
 * @brief 终结化图（冻结结构）。[STABLE]
 * @param[in] g 图指针；不可为 NULL。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g 为空。
 * @note 终结化**幂等**（重复调用成功）；终结化后不得再追加节点。
 * @see XmAdGraph_Apply
 */
XmStatus XmAdGraph_Finalize(XmAdGraph* g);

/**
 * @brief 查询节点元信息。[STABLE]
 * @param[in]  g      图指针；不可为 NULL。
 * @param[in]  nodeId 节点编号；须存在。
 * @param[out] out    元信息；不可为 NULL，且 `structSize` 必须等于 sizeof(XmAdNodeInfo)。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g / out 为空；`structSize` 不匹配；nodeId 越界。
 * @see XmAdGraph_Apply
 */
XmStatus XmAdGraph_NodeInfo(const XmAdGraph* g, int32_t nodeId, XmAdNodeInfo* out);

/**
 * @brief 对图做原值求值。[STABLE]
 * @param[in]  g    图指针；不可为 NULL。
 * @param[in]  req  求值请求；不可为 NULL，且 `structSize` 必须等于
 *                  sizeof(XmAdEvalRequest)。
 * @param[in,out] res 输出描述；不可为 NULL，且 `structSize` 必须等于
 *                  sizeof(XmAdEvalResult)。调用方填 `out` 与 `outCap`。
 * @param[out] err  误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1
 *                  第 2 条）；成功时恒被写入（不可认证 ⇒ `{+inf, +inf}`），失败时不写。
 * @param[out] info 结果信息；可为 NULL。失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g / req / res / **err** 为空；`structSize` 不匹配；inputs 与 nInputs
 *                不匹配；未标记任何输出节点；outCap < 0。
 * @retval XM_OVERFLOW res->outCap 不足（此时写入 res->nOut = 需求元素数，
 *                调用方扩容后重试）。
 * @retval XM_AD_UNREGISTERED 求值路径遇到无规则的算子（**不写任何出参**）。
 * @retval XM_DOMAIN 求值点落在算子的定义域之外（如 `log` 的非正参数）。
 * @retval XM_UNSUPPORTED 该算子在本构型不支持求导。
 * @retval XM_INVALID_STATE 图未终结；或图正被其它线程求值。
 * @retval XM_OOM 求值缓冲分配失败（失败时不写任何出参）。
 * @note **原值与朴素求值逐位相同**：求值严格按节点编号顺序执行原算子，AD 不改动
 *       原函数的运算次序（13 篇 §4.2 第 5 条）。
 * @note **`err` 的取值**：当前构型**未接入横切-V 的球 / 区间算术** ⇒ 导数与原值
 *       的误差界**不可认证** ⇒ `err` 恒为 `{+inf, +inf}`、`cert` 恒为
 *       `XM_CERT_UNVERIFIED`。**不得**用 0 冒充精确（03 篇 §3.1）。接缝：横切-V
 *       落地后，由球半径沿链式法则传播替换本处（13 篇 §4.9）。
 * @see XmAdGraph_Evaluate, XmAutodiff_OpInfo
 */
XmStatus XmAdGraph_Evaluate(const XmAdGraph* g, const XmAdEvalRequest* req, XmAdEvalResult* res,
                             XmErrBound* err, XmAdResultInfo* info);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_AUTODIFF_GRAPH_H */
