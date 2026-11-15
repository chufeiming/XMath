/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Condition.h
 *  模块:   linalg（L3 稠密线性代数） / cond（条件数估计）
 *  职责:   1-范数条件数估计（rcond）与 2-范数真值请求的显式不支持
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 条件数只给估计、不给上界**：本层**不提供**条件数的上界（只提供估计）
 *      ⇒ 任何依赖 cond 的前向误差界都只能是估计 ⇒ 头注释与 `cert` 必须写明
 *      （07 篇 §4.8 的硬纪律）。故本入口的 `err` 恒为 `abs = +inf`。
 *
 *      **R2 2-范数条件数不可直接计算**：只能用 1-范数代理估计；调用方若要 2-范数
 *      **真值**，本层返回 `XM_UNSUPPORTED`（07 篇 §5 的失败语义表），**不**用代理
 *      冒充真值。
 *
 *      **R3 口径副作用必须登记**：平衡 / 缩放前置后得到的条件数估计是**对平衡后
 *      矩阵**的估计（07 篇 §4.9），本头注释如实标明。
 *
 *      **R4 ±Inf 入参口径（族级 `@note`；D-124 裁定）**：本族**不因入参含 ±Inf
 *      单独失败**（03 篇 §5.1：多数函数对 ±Inf 入参有定义，直接判 `XM_BAD_PARAM`
 *      会误杀合法的极限用法）——入参校验**只把 NaN 当坏参数**（⇒ `XM_BAD_PARAM`），
 *      **±Inf 一律放行**；**运算结果非有限** ⇒ `XM_NUMERIC`（数值失效，**不是**
 *      参数错）；结果有限 ⇒ 照常返回 `XM_OK`。⇒ 本条是**族级**约定（各入口的
 *      `@retval` 已逐条登记 `XM_NUMERIC`），**不逐入口重复刷屏**。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、linalg/matrix、linalg/opts、linalg/status
 *  导出:   XmLinalgCondResult、XmLinalg_ConditionQuery、XmLinalg_ConditionEstimate、
 *          XmLinalg_Condition2Norm
 *  不变量: 成功时 result->rcond > 0 且 result->rcond <= 1；
 *          result->err.abs 恒为 +inf（条件数无误差上界）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev2  **族级 `@note`：±Inf 入参口径**（D-124 裁定，**只改注释**）：
 *                      本族不因入参含 ±Inf 单独失败（03 篇 §5.1）；运算结果非有限 ⇒
 *                      `XM_NUMERIC`；结果有限 ⇒ 照常返回 `XM_OK`。结构体布局与全部
 *                      入口签名**一字未动**（ABI 零漂移）。
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_CONDITION_H
#define XMATH_LINALG_CONDITION_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 条件数估计结果。[STABLE]
 * @note `normA1` / `normInvA1` 是计算所用的范数口径（1-范数，对平衡后矩阵）。
 */
typedef struct XmLinalgCondResult {
    double rcond;        ///< 1/cond₁ 的**估计**（> 0 表示未判定为奇异）
    double condEstimate; ///< cond₁ 的**估计**
    double normA1;       ///< ‖A‖₁（平衡后口径）
    double normInvA1;    ///< ‖A⁻¹‖₁ 的估计（平衡后口径）
    XmErrBound err;      ///< **恒为 abs = +inf**（条件数只给估计，不给上界）
    XmCert cert;         ///< 恒为 XM_CERT_UNVERIFIED（无可认证依据）
} XmLinalgCondResult;

/**
 * @brief 查询条件数估计所需的工作区（两段式第一步）。[STABLE]
 * @param[in]  a    输入矩阵视图（只读）；要求方阵
 * @param[in]  opts 选项；可为 NULL（等价全默认）
 * @param[out] q    容量查询结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 或 q 为空，视图非法，非方阵，或 opts 不合规。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @see XmLinalg_ConditionEstimate
 */
XmStatus XmLinalg_ConditionQuery(const XmMatrixView* a, const XmLinalgOpts* opts,
                                  XmLinalgQuery* q);

/**
 * @brief 1-范数条件数估计（两段式第二步）。[STABLE]
 * @param[in]  a      输入矩阵视图（只读）；要求方阵
 * @param[in]  opts   选项；可为 NULL（等价全默认）
 * @param[in]  work   工作区缓冲；可为 NULL（实现内部分配并在返回前释放）
 * @param[out] result 估计结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / result 为空，视图非法，非方阵，或工作区容量不足。
 * @retval XM_SINGULAR  矩阵被判为奇异（rcond 估计为 0）。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @retval XM_NUMERIC    运算中产生 NaN / ±Inf。
 * @retval XM_OOM       工作区分配失败。
 * @note **口径**：对**平衡后**矩阵的 1-范数条件数估计；**不是** 2-范数真值。
 * @note 由本结果导出的任何前向误差界都只能是估计，不得当作上界使用。
 * @see XmLinalg_Condition2Norm
 */
XmStatus XmLinalg_ConditionEstimate(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                                     XmLinalgCondResult* result);

/**
 * @brief 请求 2-范数条件数真值（本层不支持，显式拒绝）。[STABLE]
 * @param[in]  a     输入矩阵视图（只读）
 * @param[in]  work  工作区缓冲；可为 NULL
 * @param[out] value 2-范数条件数（**恒不写**：本入口恒失败）
 * @param[out] err   误差界（**恒不写**）
 * @return XmStatus 必填出参为空时返回 XM_BAD_PARAM；否则**恒返回 `XM_UNSUPPORTED`**。
 * @note 2-范数条件数不可直接计算；本层只提供 1-范数代理估计
 *       （`XmLinalg_ConditionEstimate`），**不冒充**真值（07 篇 §4.8、§5）。
 * @note **本入口不接收选项**：它恒失败、不做任何计算 ⇒ 传进来的选项永远不会被
 *       消费（死配置指针形参）⇒ 公共面上把它去掉（骨架期，公共面越小越好）。
 * @see XmLinalg_ConditionEstimate
 */
XmStatus XmLinalg_Condition2Norm(const XmMatrixView* a, void* work,
                                  double* value, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_CONDITION_H */
