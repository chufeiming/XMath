/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Reverse.h
 *  模块:   autodiff（L9 自动微分） / reverse（反向形态·tape）
 *  职责:   反向 AD（tape 记录 + 伴随回传）的梯度入口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 tape 顺序是确定的，但是"数据相关"的**：tape 记录的是**实际执行过**的
 *      算子序列，记录顺序 = 程序控制流顺序 ⇒ 对固定输入与固定二进制，执行序列确定
 *      ⇒ 梯度**逐位可复现**。但换一个输入若导致走不同分支 ⇒ tape 形状不同 ⇒
 *      伴随累加顺序改变 ⇒ **不承诺跨输入逐位一致**（13 篇 §4.2 第 3 条，处置同 D-06）。
 *
 *      **R2 伴随量按固定次序累加**：反向扫描顺序 = 节点编号的逆序 ⇒ 累加次序固定
 *      ⇒ 同输入下梯度逐位相同（可用 memcmp 级断言钉住，13 篇 §6 锚点 5）。
 *
 *      **R3 本形态与 tape-free 形态共用同一张图、同一张规则表**：二者只差"原值是
 *      存下来还是重算出来"，数学语义相同 ⇒ 两条路径的结果必须**逐位相同**（本层
 *      的核心一致性断言之一）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、autodiff/graph、autodiff/registry
 *  导出:   XmAdGraph_Gradient
 *  不变量: ① 梯度累加顺序 = 节点编号逆序（固定）；
 *          ② 失败时**不写** res / err / info
 *  线程:   confined（与被求值的图同约束）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L9-T1：L9 自动微分层的反向形态入口）
 *      2026-10-24  rev2  **误差界出参由「可为 NULL」订正为「必填」**（26 篇 V1-001
 *                      契约订正）：`err` 传 NULL ⇒ `XM_BAD_PARAM`（03 篇 §3.3 /
 *                      §8 范式 1 第 2 条「误差界出参必填，不允许『可空即表示不要』」）
 *                      ⇒ **公共 API 签名与 ABI 零漂移**（只改注释与失败语义）。
 *============================================================================*/
#ifndef XMATH_AUTODIFF_REVERSE_H
#define XMATH_AUTODIFF_REVERSE_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include "XMath/Autodiff/Graph.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 反向模式（tape）的梯度。[STABLE]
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
 *                不匹配；outputNode 越界；outputNode 不是标量节点。
 * @retval XM_OVERFLOW res->outCap 不足（写入 res->nOut = 需求元素数）。
 * @retval XM_AD_UNREGISTERED 求值路径遇到无规则的算子（**不写任何出参**）。
 * @retval XM_DOMAIN 求值路径经过**不可微点**（如 `abs(0)` / `max(0,0)` /
 *                `sqrt(0)`）⇒ 导数在该点不存在，**不得**用子梯度顶替
 *                （13 篇 §4.5）。
 * @retval XM_UNSUPPORTED 该算子在本构型不支持求导。
 * @retval XM_INVALID_STATE 图未终结；或图正被其它线程求值。
 * @retval XM_OOM 求值缓冲分配失败（失败时不写任何出参）。
 * @note **梯度逐位一致性以「同输入 + 同分支路径 + 同构建」为条件**（13 篇 §4.2）。
 * @note **`err` 恒为 `{+inf, +inf}`、`cert` 恒为 `XM_CERT_UNVERIFIED`**：当前构型
 *       未接入横切-V 的球 / 区间算术 ⇒ 误差界不可认证（03 篇 §3.1 禁止用 0 冒充
 *       精确）。接缝见 `XmAdGraph_Evaluate` 的说明。
 * @see XmAdGraph_GradientRecompute, XmAdGraph_Directional
 */
XmStatus XmAdGraph_Gradient(const XmAdGraph* g, const XmAdEvalRequest* req, XmAdEvalResult* res,
                             XmErrBound* err, XmAdResultInfo* info);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_AUTODIFF_REVERSE_H */
