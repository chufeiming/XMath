/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Root.h
 *  模块:   numeric（L6 数值方法） / root（求根）
 *  职责:   Brent 区间求根：维持区间不变量、可认证的根位置上界与停止原因
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 求根是本层唯一能给出「认证上界」的族**：Brent 维持的区间不变量
 *      （端点异号 ⇒ 区间内必有根）使「根落在维持区间内」成为**可证事实** ⇒
 *      位置误差界 `|root − x*| ≤ bracketWidth/2` 是**真上界**（10 篇 §4.5），
 *      `cert = XM_CERT_BOUNDED`。其余各族只能给 E1 部分 ⇒ `UNVERIFIED`。
 *
 *      **R2 残差小 ≠ 位置准**：禁止用 `|f(root)| < tol` 代替位置界（10 篇 §4.5
 *      的明确要求）⇒ 头注释写明二者区别：`residual` 是**诊断量**，
 *      `err` 才是位置误差界；残差小但函数极平坦时位置误差仍可能很大。
 *
 *      **R3 停止原因走独立出参**：失败路径不写出参（03 篇 §3.3）⇒ 失败时的
 *      停止原因（未收敛 / 无变号）由**错误码**承载，不塞进结果结构；成功时
 *      的 `reason` 才写。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、numeric/quadrature（被积函数回调类型）
 *  导出:   XmRootStopReason、XmRootOptions、XmRootResult、XmNumeric_RootBrent
 *  不变量: 成功时 result->err.abs <= result->bracketWidth/2（真上界）；
 *          result->cert == XM_CERT_BOUNDED；失败时 result 不被改写
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O603：L6 数值方法层首批落地）
 *============================================================================*/
#ifndef XMATH_NUMERIC_ROOT_H
#define XMATH_NUMERIC_ROOT_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Quadrature.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 求根停止原因（枚举即 ABI；值一经发布不改）
typedef enum XmRootStopReason {
    XM_ROOT_BRACKET_ZERO  = 0, ///< 区间端点上 f 的浮点求值恰为 0（"找到根"）
    XM_ROOT_BRACKET_WIDTH = 1, ///< 维持区间宽度 ≤ tol（"容差内近似"）
    XM_ROOT_MAX_ITER      = 2, ///< 迭代上限耗尽（XM_CONVERGENCE）
    XM_ROOT_NO_BRACKET    = 3, ///< 区间内无符号变化（XM_DOMAIN）
    XM_ROOT_NONFINITE     = 4, ///< f 求值出现非有限值（XM_NUMERIC）
    XM_ROOT_FLOOR         = 5  ///< 触及浮点表示下限，区间无法再收缩（XM_CONVERGENCE）
} XmRootStopReason;

/**
 * @brief 求根选项（版本化结构；调用方必须填 `structSize`）。[STABLE]
 */
typedef struct XmRootOptions {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmRootOptions)
    double   a;          ///< 区间下端点（NaN ⇒ XM_BAD_PARAM）
    double   b;          ///< 区间上端点（NaN ⇒ XM_BAD_PARAM）
    double   tol;        ///< 维持区间宽度的目标容差；> 0（<= 0 ⇒ XM_BAD_PARAM）
    int64_t  maxIter;    ///< 迭代上限；> 0（耗尽 ⇒ XM_CONVERGENCE）
    uint8_t  reserved[7];///< 保留；调用方必须置 0
} XmRootOptions;

/**
 * @brief 求根结果（版本化结构；调用方必须填 `structSize`）。[STABLE]
 */
typedef struct XmRootResult {
    uint32_t         structSize;   ///< 调用方必须填 sizeof(XmRootResult)
    double           root;         ///< 估计根；失败时不写
    XmErrBound       err;          ///< 根位置误差**上界**（真上界）；失败时不写
    XmCert           cert;         ///< 成功时恒为 XM_CERT_BOUNDED
    double           residual;     ///< |f(root)|（**诊断量**，不是位置误差）；失败时不写
    double           bracketWidth; ///< 终止时的维持区间宽度；失败时不写
    int64_t          iterations;   ///< 迭代次数；失败时不写
    XmRootStopReason reason;       ///< 停止原因（成功路径）；失败时不写
    uint8_t          reserved[4];  ///< 保留；调用方必须置 0
} XmRootResult;

/**
 * @brief Brent 区间求根。[STABLE]
 * @param[in]  opt    选项（含区间与容差）；不可为 NULL。
 * @param[in]  f      函数回调；不可为 NULL。
 * @param[in]  userData 回调上下文（原样回传）。
 * @param[out] result 结果；失败时**不写任何字段**。
 * @param[out] reason 停止原因（**诊断出参**：成功与失败**都**写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM opt / f / result 为空；structSize 不匹配；端点为 NaN；
 *                tol <= 0；maxIter <= 0。
 * @retval XM_DOMAIN 区间内 f 端点同号（无变号 ⇒ 无符号变化保证）。
 * @retval XM_CONVERGENCE 迭代上限耗尽，或触及浮点表示下限。
 * @retval XM_NUMERIC 函数求值出现非有限值。
 * @note **成功时 `err.abs` 是真上界**：`err.abs ≤ bracketWidth/2`（维持区间
 *       不变量的直接后果，前提是 f 连续且区间内确有符号变化）。
 * @note **`residual` 不是位置误差**：`residual` 小只说明函数值接近 0，函数
 *       极平坦时根的位置仍可能差很多（10 篇 §4.5：禁止用残差代替位置界）。
 * @note 停止原因的区分：`XM_ROOT_BRACKET_ZERO` = "找到根"（浮点求值恰为 0）；
 *       `XM_ROOT_BRACKET_WIDTH` = "容差内近似"。二者**结论强度不同**，调用方
 *       可据此区分。
 * @note **失败路径也写 `reason`**：失败时 `result` 一个字段都不写（22 篇
 *       §3.1），但失败类别（无变号 / 未收敛 / 非有限）需要可观测 ⇒ 停止原因
 *       走**独立诊断出参**，成功与失败都写（10 篇 §5「失败时停止原因可见」）。
 * @note 回调返回非 `XM_OK` ⇒ **原样传播**该状态码。
 * @see XmRootResult, XmRootStopReason
 */
XmStatus XmNumeric_RootBrent(const XmRootOptions* opt, XmNumericEval f, void* userData,
                              XmRootResult* result, XmRootStopReason* reason);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_NUMERIC_ROOT_H */
