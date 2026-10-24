/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Forward.h
 *  模块:   autodiff（L9 自动微分） / forward（前向形态）
 *  职责:   前向 AD（切向量 / 对偶数传播）的方向导数入口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 前向与反向是两条独立的代码路径，互为 oracle**：前向规则算「∂f/∂a · da」，
 *      反向规则算「∂f/∂a · adj」——二者的浮点运算次序不同 ⇒ 同一函数的两条路径
 *      结果一致，是**真实的交叉校验**（13 篇 §4.7 的双证要求），而不是同一段代码
 *      的两次调用。
 *
 *      **R2 前向不改原函数的求值顺序**：切向量是**旁路**信息，原值沿节点编号序
 *      照常计算 ⇒ 前向 AD 的原函数值与朴素求值**逐位相同**（13 篇 §4.2 第 5 条）。
 *
 *      **R3 方向导数是"一次扫描多方向"的最小单元**：方向向量长度 = 输入节点数时
 *      一次扫描即得该方向的全部偏导；逐方向重复扫描则得到完整雅可比（调用方自行
 *      决定取舍，本入口不做隐式的 n 次扫描）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、autodiff/graph、autodiff/registry
 *  导出:   XmAdGraph_Directional
 *  不变量: ① 前向求值**不写**失败的出参；
 *          ② 原值与同输入的非 AD 求值逐位相同
 *  线程:   confined（与被求值的图同约束）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L9-T1：L9 自动微分层的前向形态入口）
 *      2026-10-24  rev2  **误差界出参由「可为 NULL」订正为「必填」**（26 篇 V1-001
 *                      契约订正）：`err` 传 NULL ⇒ `XM_BAD_PARAM`（03 篇 §3.3 /
 *                      §8 范式 1 第 2 条「误差界出参必填，不允许『可空即表示不要』」）
 *                      ⇒ **公共 API 签名与 ABI 零漂移**（只改注释与失败语义）。
 *============================================================================*/
#ifndef XMATH_AUTODIFF_FORWARD_H
#define XMATH_AUTODIFF_FORWARD_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include "XMath/Autodiff/Graph.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 前向模式的方向导数（JVP）。[STABLE]
 * @param[in]     g    图指针；不可为 NULL。
 * @param[in]     req  求值请求；不可为 NULL，且 `structSize` 必须等于
 *                     sizeof(XmAdEvalRequest)。使用 fields：inputs / nInputs /
 *                     outputNode / direction / nDirection。
 * @param[in,out] res  输出描述；不可为 NULL，且 `structSize` 必须等于
 *                     sizeof(XmAdEvalResult)。调用方填 `out` 与 `outCap`。
 * @param[out]    err  误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1
 *                 第 2 条）；成功时恒被写入（不可认证 ⇒ `{+inf, +inf}`），失败时不写。
 * @param[out]    info 结果信息；可为 NULL。失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g / req / res / **err** 为空；`structSize` 不匹配；direction 为空；
 *                nDirection 与输入节点数不符；outputNode 越界。
 * @retval XM_OVERFLOW res->outCap 不足（写入 res->nOut = 需求元素数）。
 * @retval XM_AD_UNREGISTERED 求值路径遇到无规则的算子（**不写任何出参**）。
 * @retval XM_DOMAIN 求值点落在算子的定义域之外。
 * @retval XM_UNSUPPORTED 该算子在本构型不支持求导。
 * @retval XM_INVALID_STATE 图未终结；或图正被其它线程求值。
 * @retval XM_OOM 求值缓冲分配失败（失败时不写任何出参）。
 * @note 输出为**一个标量**：`d/dv f(x)`（沿 direction 的方向导数）；`direction`
 *       的长度须等于输入节点数。
 * @note **`err` 恒为 `{+inf, +inf}`、`cert` 恒为 `XM_CERT_UNVERIFIED`**：当前构型
 *       未接入横切-V 的球 / 区间算术 ⇒ 误差界不可认证（03 篇 §3.1 禁止用 0 冒充
 *       精确）。接缝见 `XmAdGraph_Evaluate` 的说明。
 * @see XmAdGraph_Gradient, XmAdGraph_Evaluate
 */
XmStatus XmAdGraph_Directional(const XmAdGraph* g, const XmAdEvalRequest* req, XmAdEvalResult* res,
                                XmErrBound* err, XmAdResultInfo* info);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_AUTODIFF_FORWARD_H */
