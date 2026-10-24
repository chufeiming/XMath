/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TapeFree.h
 *  模块:   autodiff（L9 自动微分） / tapefree（tape-free 反向形态）
 *  职责:   tape-free 反向 AD（表达式图 + 重算，无 tape 驻留）的梯度入口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 tape-free 形态的"无 tape"指的是"不驻留原值"，不是"不需要图"**：图本身
 *      必须驻留（它是表达式树），但**原值不驻留** ⇒ 反向扫描时按需**重算**每个
 *      节点的原值。这正是 13 篇 §4.1 选型表里"空间 O(1) ~ O(表达式深度)、无 tape
 *      驻留"的含义。
 *
 *      **R2 重算因子是这条路径的代价**：共享子图在纯重算下会被**重复求值** ⇒ 时间
 *      乘以重算因子。本实现**不做全局记忆化**（那等于偷偷变回 tape）⇒ 重算因子随
 *      共享程度增长。深图 / 强共享场景应选 tape 形态（13 篇 §4.1 的选型判据）。
 *
 *      **R3 结果必须与 tape 形态逐位相同**：二者共用同一张图、同一张规则表、同一
 *      个反向扫描次序，差别只在原值是"存"还是"重算"⇒ 重算必须给出**逐位相同**的
 *      原值 ⇒ 梯度逐位相同。本层以 memcmp 级断言钉住这一条。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、autodiff/graph、autodiff/registry
 *  导出:   XmAdGraph_GradientRecompute
 *  不变量: ① 与 `XmAdGraph_Gradient` 的结果**逐位相同**（同输入同路径）；
 *          ② 失败时**不写** res / err / info
 *  线程:   confined（与被求值的图同约束）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L9-T1：L9 自动微分层的 tape-free 形态入口）
 *      2026-10-24  rev2  **误差界出参由「可为 NULL」订正为「必填」**（26 篇 V1-001
 *                      契约订正）：`err` 传 NULL ⇒ `XM_BAD_PARAM`（03 篇 §3.3 /
 *                      §8 范式 1 第 2 条「误差界出参必填，不允许『可空即表示不要』」）
 *                      ⇒ **公共 API 签名与 ABI 零漂移**（只改注释与失败语义）。
 *============================================================================*/
#ifndef XMATH_AUTODIFF_TAPEFREE_H
#define XMATH_AUTODIFF_TAPEFREE_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include "XMath/Autodiff/Graph.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief tape-free 反向模式的梯度（重算路径）。[STABLE]
 * @param[in]     g    图指针；不可为 NULL。
 * @param[in]     req  求值请求；不可为 NULL，且 `structSize` 必须等于
 *                     sizeof(XmAdEvalRequest)。使用 fields：inputs / nInputs /
 *                     outputNode。
 * @param[in,out] res  输出描述；不可为 NULL，且 `structSize` 必须等于
 *                     sizeof(XmAdEvalResult)。调用方填 `out` 与 `outCap`；
 *                     输出为**梯度分量**（长度 = 输入节点数）。
 * @param[out]    err  误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1
 *                 第 2 条）；成功时恒被写入（不可认证 ⇒ `{+inf, +inf}`），失败时不写。
 * @param[out]    info 结果信息；可为 NULL。失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g / req / res / **err** 为空；`structSize` 不匹配；inputs 与 nInputs
 *                不匹配；outputNode 越界。
 * @retval XM_OVERFLOW res->outCap 不足（写入 res->nOut = 需求元素数）。
 * @retval XM_AD_UNREGISTERED 求值路径遇到无规则的算子（**不写任何出参**）。
 * @retval XM_DOMAIN 求值路径经过**不可微点**（13 篇 §4.5）。
 * @retval XM_UNSUPPORTED 该算子在本构型不支持求导。
 * @retval XM_INVALID_STATE 图未终结；或图正被其它线程求值。
 * @retval XM_OOM 求值缓冲分配失败（失败时不写任何出参）。
 * @note 与 `XmAdGraph_Gradient` 的返回值**逐位相同**（同输入 + 同分支路径 +
 *       同构建）；差别在**驻留**（原值不驻留 ⇒ 重算）与**耗时**（重算因子）。
 * @note **`err` 恒为 `{+inf, +inf}`、`cert` 恒为 `XM_CERT_UNVERIFIED`**：当前构型
 *       未接入横切-V 的球 / 区间算术 ⇒ 误差界不可认证（03 篇 §3.1）。
 * @see XmAdGraph_Gradient
 */
XmStatus XmAdGraph_GradientRecompute(const XmAdGraph* g, const XmAdEvalRequest* req,
                                      XmAdEvalResult* res, XmErrBound* err, XmAdResultInfo* info);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_AUTODIFF_TAPEFREE_H */
