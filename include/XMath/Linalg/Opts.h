/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Opts.h
 *  模块:   linalg（L3 稠密线性代数） / opts（版本化选项与容量查询）
 *  职责:   XmLinalgOpts 选项结构（版本化头字段）与 XmLinalgQuery 容量查询结构
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 `precisionTier` 是入参校验镜像，不是精度选择器**：精度由 ABI 入口名决定
 *      （f32 = `F` 后缀 / f64 = 无后缀 / f80 = `L` 后缀，03 篇 §6.2）。把精度做成
 *      运行期选项会直接违反该纪律，也会让"同一份代码三档"的 ABI 形同虚设。故该字段
 *      只用于**校验调用方是否知道自己调的是哪一档**（07 篇 §2.2 的明文裁定）。
 *
 *      **R2 `structSize` 是版本化契约的门闩**：调用方必须填 `sizeof(XmLinalgOpts)`。
 *      实现接受**大于等于**当前结构尺寸的 `structSize`（按已知字段读取、忽略尾部未知
 *      字段，这是版本化结构的标准做法）；**小于**当前结构尺寸 ⇒ `XM_BAD_PARAM`
 *      （否则实现会读到调用方未提供的字段）。这一条同时满足 07 篇 §6 验收锚点 20 的
 *      两句要求（"不匹配时判坏参数"与"更大的 structSize 按已知字段读取"）。
 *
 *      **R3 查询结构承载"两段式"的容量答案**：`XmLinalgQuery` 回答"要多少工作区、
 *      多大的结果矩阵、多长的置换数组"，调用方据此分配缓冲后再调用填充入口
 *      （07 篇 §2.3 的调用范式）。本结构比 07 篇 §2.3 的五字段版本多出三个字段
 *      （次结果矩阵与标量出参），因为 SVD / QR / Cholesky 都有**两个矩阵型结果**，
 *      五字段版本无法表达——偏差已登记。
 *
 *      **R4 选项字段必须真的被消费，否则就是"调用方填了却被丢弃"**：本结构的每个
 *      字段要么有实现里的**读点**（真开关），要么在 doc 里自称"预留"并登记进
 *      `tools/gates/deadopts-reserved.txt`（双登记，门禁 fail-closed）。**不允许**
 *      出现"调用方填了、实现从不读"的字段——那是数学库的高发缺陷（用户设了
 *      `maxIter` 却被硬编码覆盖，编译通过、测试全绿、结果照出）。本轮的落点：
 *      `oversample` 与 `rankDecision` 接线为真开关（见字段注释），`pivotMode`
 *      改为预留（接线会改变分解路径 ⇒ 改变数值结果 ⇒ 数值行为不变优先）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、linalg/status
 *  导出:   XM_LINALG_OPTS_VERSION、XM_LINALG_TIER_F32、XM_LINALG_TIER_F64、
 *          XM_LINALG_TIER_F80、XmLinalgOpts、XmLinalgQuery、XmLinalg_OptsInit、
 *          XmLinalg_OptsValidate、XmLinalg_QueryInit
 *  不变量: XmLinalgOpts 的 reserved 恒为 0（由 XmLinalg_OptsInit 填）；
 *          XmLinalg_OptsInit 之后 structSize 恒等于 sizeof(XmLinalgOpts)
 *  线程:   immutable（纯值类型）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev2  死选项修复（G9 门禁）：`oversample` / `rankDecision` 接线为
 *                      真开关；`pivotMode` 改为预留（数值行为不变优先）
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_OPTS_H
#define XMATH_LINALG_OPTS_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Linalg/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 选项结构的语义版本（属 ABI；只增不改）[STABLE]
#define XM_LINALG_OPTS_VERSION 1u

/// 精度档镜像值：f32（24 位有效）[STABLE]
#define XM_LINALG_TIER_F32 0u
/// 精度档镜像值：f64（53 位有效，默认档）[STABLE]
#define XM_LINALG_TIER_F64 1u
/// 精度档镜像值：f80/f128（**精度随平台变化**）[STABLE]
#define XM_LINALG_TIER_F80 2u

/**
 * @brief 稠密分解的版本化选项结构。[STABLE]
 * @note **调用方必须先填 `structSize = sizeof(XmLinalgOpts)`**（或用
 *       `XmLinalg_OptsInit`），否则本层的入口返回 `XM_BAD_PARAM`。
 * @note **`oversample` 的单一来源规则**：本字段与 `XmLinalg_RandSvdQuery` /
 *       `XmLinalg_RandSvdFactor` 的同名显式形参**互斥或一致**——本字段 >= 0 时
 *       以本字段为准；本字段 < 0（未指定）时用显式形参；两者都未指定时取实现默认
 *       ℓ = 10。**两者都指定且不相等 ⇒ `XM_BAD_PARAM`**（不静默取其一：两个入口
 *       两套语义会把调用方的误用藏起来）。
 * @note **`rankDecision` 的落点**：置 1 时由**随机化 SVD 路径**执行 07 篇 §4.6 的
 *       秩判定（阈值 τ、不可判带 δ、两个候选秩），判定结果写入
 *       `XmLinalgRandSvdResult::rankResult`；置 0（默认）⇒ 不判定。
 * @note **`pivotMode` 是预留（当前不生效）**：本版分解路径只实现部分主元
 *       （07 篇 §4.1）；接线完全 / 无主元会**改变分解路径 ⇒ 改变数值结果**，
 *       与"数值行为不变优先"冲突 ⇒ 该字段留作预留（登记进
 *       `tools/gates/deadopts-reserved.txt`），调用方填了不生效。
 */
typedef struct XmLinalgOpts {
    uint32_t structSize;    ///< 调用方必须填 sizeof(XmLinalgOpts)；小于当前尺寸 ⇒ XM_BAD_PARAM
    uint32_t version;       ///< 选项语义版本；当前为 XM_LINALG_OPTS_VERSION
    int64_t  blockSize;     ///< 分块大小；<= 0 ⇒ 由实现按缓存启发式选取
    int64_t  maxIterations; ///< 迭代类算法上限；<= 0 ⇒ 实现默认
    int64_t  oversample;    ///< 随机化 SVD 的过采样数 ℓ；< 0 ⇒ 未指定；>= 0 ⇒ **本字段优先**
    uint8_t  rankDecision;  ///< 1 = 执行秩判定并给出秩与阈值（07 篇 §4.6）；0 = 不判定
    uint8_t  precisionTier; ///< 精度档镜像：0=f32 1=f64 2=f80；**仅用于入参校验**
    uint8_t  pivotMode;     ///< **预留（当前不生效）**：本版只实现部分主元
    uint8_t  reserved[5];   ///< 保留；必须置 0
} XmLinalgOpts;

/**
 * @brief 两段式容量查询结果。[STABLE]
 * @note 调用方先调用各 `*Query` 入口填本结构，再按其内容分配工作区与结果缓冲，
 *       最后调用对应的 `*Factor` / `*Solve` 入口产出数据（07 篇 §2.3）。
 */
typedef struct XmLinalgQuery {
    uint32_t structSize;     ///< 调用方必须填 sizeof(XmLinalgQuery)
    int64_t  workspaceWords; ///< 所需临时工作区元素数（**double 个数**）
    int64_t  factorRows;     ///< 主结果矩阵的行数
    int64_t  factorCols;     ///< 主结果矩阵的列数
    int64_t  permLength;     ///< 主元 / 置换索引数组长度
    int64_t  secondRows;     ///< 次结果矩阵的行数（0 = 无次结果矩阵）
    int64_t  secondCols;     ///< 次结果矩阵的列数（0 = 无次结果矩阵）
    int64_t  scalarCount;    ///< 标量出参个数（奇异值等）
} XmLinalgQuery;

/**
 * @brief 填入选项结构的默认值。[STABLE]
 * @param[out] opts 待初始化选项（可为 NULL ⇒ 无操作）
 * @note 默认值：`structSize = sizeof(XmLinalgOpts)`、`version = XM_LINALG_OPTS_VERSION`、
 *       `blockSize = 0`（按缓存启发式选取）、`maxIterations = 0`（实现默认）、
 *       `oversample = -1`（未指定）、`rankDecision = 0`（不判定）、`precisionTier = f64`、
 *       `pivotMode = 0`（预留，当前不生效）、`reserved` 全 0。
 * @see XmLinalg_OptsValidate
 */
void XmLinalg_OptsInit(XmLinalgOpts* opts);

/**
 * @brief 校验选项结构。[STABLE]
 * @param[in] opts  选项；**可为 NULL**（等价"全默认"）
 * @param[in] rows  矩阵行数（用于校验分块大小）
 * @param[in] cols  矩阵列数（用于校验分块大小）
 * @return XmStatus 合法返回 XM_OK。
 * @retval XM_BAD_PARAM structSize 过小、version 不认识、precisionTier 与入口档不符、
 *                     或 blockSize 超出 `[1, min(rows,cols)]`。
 * @note `blockSize` 越界**不静默钳位**（07 篇 §4.1 的明文纪律）。
 * @see XmLinalg_OptsInit
 */
XmStatus XmLinalg_OptsValidate(const XmLinalgOpts* opts, int64_t rows, int64_t cols);

/**
 * @brief 填入查询结构的默认骨架。[STABLE]
 * @param[out] q 待初始化查询（可为 NULL ⇒ 无操作）
 * @note 只填 `structSize` 并把其余字段清零；具体容量由各 `*Query` 入口填写。
 * @see XmLinalgQuery
 */
void XmLinalg_QueryInit(XmLinalgQuery* q);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_OPTS_H */
