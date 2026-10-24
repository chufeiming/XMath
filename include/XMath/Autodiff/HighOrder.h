/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   HighOrder.h
 *  模块:   autodiff（L9 自动微分） / highorder（高阶导数）
 *  职责:   高阶导数入口：Hessian、Hessian-向量积、方向二阶导数与各模式的分派
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 三种高阶模式的取舍已裁定（13 篇 §4.6），本头是它的实现落点**：k = 2 的
 *      **完整 Hessian** 由 n 次 **Hessian-向量积**给出（反向套前向：把伴随量换成
 *      对偶数，一次反向扫描即得 H·v）；**前向套前向**给出的是**方向二阶导数**
 *      `d²f/dv²`（标量），它与 Hessian 同源但只投影到一个方向。
 *
 *      **R2 未实现的模式必须返回 XM_NOT_IMPLEMENTED，绝不返回 OK**：反向套反向的
 *      完整实现**文档不再承诺**（13 篇 §5.2），本入口保留接口与自检 ⇒ 返回
 *      `XM_NOT_IMPLEMENTED`；**泰勒模式已实现**（单次扫描携带截断泰勒级数），
 *      支持 2 ≤ k ≤ 8，k 超出上限 ⇒ 返回 `XM_UNSUPPORTED`（"未编进来"与"算错"
 *      严格分开，03 篇 §5.1.1）。
 *
 *      **R3 高阶路径走内建算子实现，不经可扩展的注册表**：高阶需要对算子做**类型
 *      泛型**实例化（对偶数的对偶数 / 截断泰勒级数），而注册表里的规则是**已定型的
 *      双精度函数指针**⇒ 注册表里的用户自定义算子**不参与**高阶。本层如实登记
 *      这一边界，不假装注册表与高阶等价。
 *
 *      **R4 高阶同样不给出可认证的误差界**：误差界恒为 `{+inf, +inf}`、cert 恒为
 *      `XM_CERT_UNVERIFIED`（未接入横切-V 的球 / 区间算术，03 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、autodiff/graph、autodiff/registry
 *  导出:   XmAdHighOrderMode、XM_AD_HO_MODE_*、XmAdGraph_Hessian、
 *          XmAdGraph_HigherOrder
 *  不变量: ① 高阶失败时**不写** res / err / info；
 *          ② Hessian 对称（数值上以中心差分交叉校验）
 *  线程:   confined（与被求值的图同约束）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L9-T1：L9 自动微分层的高阶导数入口）
 *      2026-10-23  rev2  补登泰勒模式的语义（**只改注释**：签名 / 枚举值 / 结构体
 *                       字段一字未动 ⇒ ABI 零漂移）：泰勒模式支持 2 ≤ k ≤ 8，
 *                       输出 order 个分量（1..order 阶方向导数）
 *      2026-10-24  rev3  补登两条入口的 `XM_DOMAIN` 契约（**只改注释**：签名 / 枚举值 /
 *                       结构体字段一字未动 ⇒ ABI 零漂移）：图中存在**不可微点**时
 *                       整次求值失败，**不返回 0 导数、不以子梯度顶替**（13 篇 §4.5）
 *      2026-10-24  rev4  **误差界出参由「可为 NULL」订正为「必填」**（26 篇 V1-001
 *                       契约订正）：两条入口的 `err` 传 NULL ⇒ `XM_BAD_PARAM`
 *                       （03 篇 §3.3 / §8 范式 1 第 2 条）⇒ **公共 API 签名与 ABI
 *                       零漂移**（只改注释与失败语义）。
 *============================================================================*/
#ifndef XMATH_AUTODIFF_HIGHORDER_H
#define XMATH_AUTODIFF_HIGHORDER_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include "XMath/Autodiff/Graph.h"

#ifdef __cplusplus
extern "C" {
#endif

/// 高阶导数模式（枚举即 ABI；见 13 篇 §4.6 的模式取舍表）
typedef enum XmAdHighOrderMode {
    XM_AD_HO_MODE_FORWARD_OVER_FORWARD = 0, ///< 前向套前向：方向二阶导数 d²f/dv²（标量）
    XM_AD_HO_MODE_REVERSE_OVER_REVERSE = 1, ///< 反向套反向：**本构型未实现**（返回 XM_NOT_IMPLEMENTED）
    XM_AD_HO_MODE_TAYLOR                = 2, ///< 泰勒模式：单次扫描携带截断泰勒级数（2 <= k <= 8）
    XM_AD_HO_MODE_HESSIAN_VECTOR        = 3  ///< Hessian-向量积 H·v（反向套前向）
} XmAdHighOrderMode;

/**
 * @brief 完整 Hessian（二阶偏导矩阵）。[STABLE]
 * @param[in]     g    图指针；不可为 NULL。
 * @param[in]     req  求值请求；不可为 NULL，且 `structSize` 必须等于
 *                     sizeof(XmAdEvalRequest)。使用 fields：inputs / nInputs /
 *                     outputNode。
 * @param[in,out] res  输出描述；不可为 NULL，且 `structSize` 必须等于
 *                     sizeof(XmAdEvalResult)。调用方填 `out` 与 `outCap`；
 *                     输出为 **n × n 的行主序矩阵**（n = 输入节点数）。
 * @param[out]    err  误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1
 *                 第 2 条）；成功时恒被写入（不可认证 ⇒ `{+inf, +inf}`），失败时不写。
 * @param[out]    info 结果信息；可为 NULL。失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g / req / res / **err** 为空；`structSize` 不匹配；inputs 与 nInputs
 *                不匹配；outputNode 越界。
 * @retval XM_OVERFLOW res->outCap 不足（写入 res->nOut = 需求元素数 = n*n）。
 * @retval XM_DOMAIN 图中**任意**节点（含不在输出路径上的节点）存在**不可微点**
 *                （如 `abs(0)` / `sqrt(0)` / `max(a,a)`）⇒ 导数在该点不存在，
 *                **不返回 0 导数、不以子梯度顶替**（13 篇 §4.5）；**值域外**同码
 *                （如 `log` 的非正参数）。
 * @retval XM_UNSUPPORTED 图中含**无高阶实现**的算子（L7 的族级算子只提供双精度
 *                入口，无法做对偶数的对偶数实例化）。
 * @retval XM_INVALID_STATE 图未终结；或图正被其它线程求值。
 * @retval XM_OOM 求值缓冲分配失败（失败时不写任何出参）。
 * @note 实现路线：n 次 **Hessian-向量积**（每次一次反向扫描）⇒ 时间 O(n·cost)，
 *       空间 O(n)（13 篇 §4.6 的"前向套前向"在完整 Hessian 场景下的等价实现）。
 * @note **`err` 恒为 `{+inf, +inf}`、`cert` 恒为 `XM_CERT_UNVERIFIED`**。
 * @see XmAdGraph_HigherOrder
 */
XmStatus XmAdGraph_Hessian(const XmAdGraph* g, const XmAdEvalRequest* req, XmAdEvalResult* res,
                            XmErrBound* err, XmAdResultInfo* info);

/**
 * @brief 按模式求高阶导数。[STABLE]
 * @param[in]     g    图指针；不可为 NULL。
 * @param[in]     req  求值请求；不可为 NULL，且 `structSize` 必须等于
 *                     sizeof(XmAdEvalRequest)。使用 fields：inputs / nInputs /
 *                     outputNode / direction / nDirection / order / mode。
 * @param[in,out] res  输出描述；不可为 NULL，且 `structSize` 必须等于
 *                     sizeof(XmAdEvalResult)。调用方填 `out` 与 `outCap`。
 * @param[out]    err  误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；03 篇 §8 范式 1
 *                 第 2 条）；成功时恒被写入（不可认证 ⇒ `{+inf, +inf}`），失败时不写。
 * @param[out]    info 结果信息；可为 NULL。失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g / req / res / **err** 为空；`structSize` 不匹配；order < 2；mode 非法；
 *                direction 为空；nDirection 与输入节点数不符。
 * @retval XM_OVERFLOW res->outCap 不足（写入 res->nOut = 需求元素数）。
 * @retval XM_NOT_IMPLEMENTED mode = `XM_AD_HO_MODE_REVERSE_OVER_REVERSE`
 *                （反向套反向的完整实现**文档不再承诺**，13 篇 §5.2）。
 * @retval XM_DOMAIN 图中**任意**节点（含不在输出路径上的节点）存在**不可微点**
 *                （如 `abs(0)` / `sqrt(0)` / `max(a,a)`）⇒ 导数在该点不存在，
 *                **不返回 0 导数、不以子梯度顶替**（13 篇 §4.5）；**值域外**同码
 *                （如 `log` 的非正参数）。
 * @retval XM_UNSUPPORTED mode = `XM_AD_HO_MODE_TAYLOR` 且 order > 8（超出泰勒模式的
 *                **实现上限**：本构型的截断级数最多 8 阶）；或 mode ≠
 *                `XM_AD_HO_MODE_TAYLOR` 且 order > 2（该两种模式只实现 k = 2）。
 * @retval XM_INVALID_STATE 图未终结；或图正被其它线程求值。
 * @retval XM_OOM 求值缓冲分配失败（失败时不写任何出参）。
 * @note `XM_AD_HO_MODE_FORWARD_OVER_FORWARD` 输出**一个标量**：`d²f/dv²`（沿
 *       direction 的方向二阶导数）；`XM_AD_HO_MODE_HESSIAN_VECTOR` 输出 n 个分量
 *       （H·v）。
 * @note `XM_AD_HO_MODE_TAYLOR` 输出 **order 个分量**：第 m 个分量（m = 1..order）
 *       是沿 `direction` 的 **m 阶方向导数**。泰勒模式把 f(x + t·v) 关于标量
 *       参数 t 展开成截断级数 ⇒ **单次扫描**即得 1..order 阶方向导数。
 * @note 泰勒模式的每个系数只依赖更低阶的系数 ⇒ **同一函数在 order = 2 与
 *       order = 4 两次求值下，前两个分量逐位相同**（13 篇 §7 验收锚点第 8 条：
 *       "k ≥ 4 走泰勒模式且与 k = 2 泰勒模式在数值上一致"）。
 * @note **`err` 恒为 `{+inf, +inf}`、`cert` 恒为 `XM_CERT_UNVERIFIED`**。
 * @see XmAdGraph_Hessian, XmAdHighOrderMode
 */
XmStatus XmAdGraph_HigherOrder(const XmAdGraph* g, const XmAdEvalRequest* req, XmAdEvalResult* res,
                                XmErrBound* err, XmAdResultInfo* info);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_AUTODIFF_HIGHORDER_H */
