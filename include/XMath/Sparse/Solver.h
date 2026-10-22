/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Solver.h
 *  模块:   sparse（L4 稀疏与图） / solver（稀疏求解器接口）
 *  职责:   求解器 vtable、两段式契约、四类失败语义与统一诊断的接口面
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本层只定义接口，不实现求解器**（08 篇 §4.7 / 00 篇 §1.3）：XMath
 *      **不把任何求解器编进默认目标**。本头冻结的是"调用方与后端之间的契约"：
 *      vtable 形状、两段式（先 `query` 后 `solve`）、四类失败语义与统一诊断口径。
 *      调用方自行链接第三方稀疏后端并提供 vtable；后端候选与许可差异见 08 篇
 *      §4.8 的能力归属表（**公共头不写具体后端名**：08 篇 §6 锚点 24 要求公共头
 *      对后端名的全文命中数为 0）。
 *
 *      **R2 残差由 XMath 独立计算**（08 篇 §4.7）：后端自报的残差**不被采信** ——
 *      后端自报"残差 0"是最常见的自欺（它算的是自己的残差，量纲/范数都可能不同）。
 *      ⇒ `XmSparse_Solve` 在成功后**重算**无穷范数残差并写入报告。
 *
 *      **R3 填充上限是接口的一等参数**：超限必须以**独立失败码**表达
 *      （`XM_SPARSE_FILL_LIMIT`），**不得**降级为普通失败（08 篇 §4.7）—— 否则
 *      调用方无法区分"矩阵难解"与"你给的预算不够"。
 *
 *      **R4 本层当前不含任何后端**：`XmSparse_SolverCapability` 返回
 *      `XM_UNSUPPORTED`（后端缺失），`XmSparse_Solve` 在没有 vtable 时返回
 *      `XM_NOT_IMPLEMENTED` —— **绝不返回伪成功**（23 篇 §4 第 3 条）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、sparse/formats、sparse/status
 *  导出:   XmSparseSolveStatus、XmSparseProblem、XmSparseSolveReport、
 *          XmSparseSolverQuery、XmSparseSolverOpts、XmSparseSolverVtable、
 *          XmSparse_SolverCapability、XmSparse_Solve
 *  不变量: ① 失败时 `x` 与 `report` **不被本层写入**（22 篇 §3.1）；② 成功时
 *          `report->residualNorm` 恒等于 XMath 实测的残差（不信后端自报值）；
 *          ③ `query` 判不支持 ⇒ `solve` 必返回 `XM_UNSUPPORTED`（两段式一致）
 *  线程:   immutable（纯调度；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 求解器接口）
 *      2026-10-21  rev2  公共头去掉具体后端名（08 篇 §6 锚点 24：公共头全文
 *                        grep 后端名命中数须为 0）—— **接口形状一字未改**
 *============================================================================*/
#ifndef XMATH_SPARSE_SOLVER_H
#define XMATH_SPARSE_SOLVER_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Sparse/Formats.h"
#include "XMath/Sparse/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 求解结果的细粒度语义（属 ABI；枚举值只增不改）
/// @note 这四类语义由后端经 `XmSparseSolveReport::status` 表达，由本层映射为
///       `XmStatus`（08 篇 §5）。
typedef enum XmSparseSolveStatus {
    XM_SOLVE_OK            = 0, ///< 求解成功，且残差在容差内
    XM_SOLVE_NOT_CONVERGED = 1, ///< 迭代未达容差（迭代型后端）
    XM_SOLVE_SINGULAR      = 2, ///< 矩阵奇异 / rcond 判为 0
    XM_SOLVE_FILL_LIMIT    = 3  ///< 填充量超过调用方给定的上限
} XmSparseSolveStatus;

/// 待求解问题（只读引用）
typedef struct XmSparseProblem {
    uint32_t              structSize; ///< 调用方必须填 sizeof(XmSparseProblem)
    const XmSparseMatrix* matrix;     ///< 系数矩阵（常量引用）
    const double*         rhs;        ///< 右端项；长度 = matrix->rows
    uint8_t               factored;   ///< 1 = 已是因子（后端缓存）；0 = 需分解
    uint8_t               reserved[7];///< 保留；必须置 0
} XmSparseProblem;

/// 求解报告（**统一诊断口径**）
typedef struct XmSparseSolveReport {
    uint32_t            structSize;   ///< 调用方必须填 sizeof(XmSparseSolveReport)
    XmSparseSolveStatus status;       ///< 四类语义之一（**仅在 XM_OK 时有效**）
    int64_t             iterations;    ///< 迭代次数；直接法恒为 1
    double              residualNorm; ///< ‖A x − b‖ 的无穷范数（**由 XMath 独立计算**）
    double              rcond;        ///< 1/cond₁ 的估计；> 0 表示未判定为奇异
    double              tolerance;    ///< 生效的收敛容差（取自 XmSparseSolverOpts）
    int64_t             fillActual;   ///< 实际填充量（非零元个数）
    int64_t             fillLimit;    ///< 调用方给定的填充上限
    XmErrBound*         err;          ///< 误差界出参（**调用方提供**）；为 NULL ⇒ XM_BAD_PARAM
    XmCert              cert;         ///< 可判定性
    uint8_t             reserved[4];   ///< 保留；必须置 0
} XmSparseSolveReport;

/// 能力查询结果（两段式第一段的产物）
typedef struct XmSparseSolverQuery {
    uint32_t structSize;     ///< 调用方必须填 sizeof(XmSparseSolverQuery)
    int64_t  estimatedNnz;   ///< 预估的非零元个数
    int64_t  estimatedBytes; ///< 预估的字节需求
    uint8_t  supported;      ///< 1 = 后端支持该问题结构；0 = 不支持
    uint8_t  reserved[3];    ///< 保留；必须置 0
} XmSparseSolverQuery;

/// 求解选项（版本化；调用方必须填 `structSize`）
typedef struct XmSparseSolverOpts {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmSparseSolverOpts)
    int64_t  fillLimit;  ///< 填充上限（非零元个数）；<= 0 ⇒ 不限
    double   tolerance;  ///< 收敛容差（迭代型后端）；<= 0 ⇒ 后端自定
    uint8_t  reserved[8];///< 保留；必须置 0
} XmSparseSolverOpts;

/// 求解器 vtable（**后端提供**；本层只调度与统一诊断）
typedef struct XmSparseSolverVtable {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmSparseSolverVtable)
    XmStatus (*query)(const XmSparseProblem* p, XmSparseSolverQuery* q); ///< 两段式第一段
    XmStatus (*solve)(const XmSparseProblem* p, const XmSparseSolverOpts* o, double* x,
                      XmSparseSolveReport* r); ///< 两段式第二段
    void     (*release)(void* handle); ///< 释放后端句柄（可为 NULL）
} XmSparseSolverVtable;

/**
 * @brief 稀疏求解后端的**能力探测**。[STABLE]
 * @param[out] q 能力查询结果（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM q 为空。
 * @retval XM_UNSUPPORTED 本构型**未编入任何稀疏求解后端**（当前恒为此结果）。
 * @note **本层不把任何求解器编进默认目标**（00 篇 §1.3）⇒ 当前恒返回
 *       `XM_UNSUPPORTED`，且**不写** `q`（失败不写出参，22 篇 §3.1）。
 * @note 调用方据此自行链接第三方稀疏后端并提供 vtable（候选与许可差异见 08 篇
 *       §4.8）；后端的许可差异由调用方自行审计（08 篇 §4.8）。
 * @see XmSparse_Solve()
 */
XmStatus XmSparse_SolverCapability(XmSparseSolverQuery* q);

/**
 * @brief 求解调度（两段式 + 四类失败语义映射 + 统一诊断）。[STABLE]
 * @param[in]  vt 后端 vtable（**必填**；`query` / `solve` 不得为空）。
 * @param[in]  p  待求解问题（**必填**）。
 * @param[in]  o  求解选项（**必填**）。
 * @param[out] x  解向量（调用方提供，长度 = p->matrix->rows）。
 * @param[out] r  求解报告（调用方提供；`r->err` **不得为空**）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM 参数为空、`structSize` 不匹配、`r->err` 为空，或问题非法。
 * @retval XM_NOT_IMPLEMENTED 未提供后端 vtable（`vt->solve` 为空）—— 本层不含求解器。
 * @retval XM_UNSUPPORTED 后端 `query` 判不支持该矩阵结构（两段式一致）。
 * @retval XM_SPARSE_SINGULAR    后端判奇异（`status == XM_SOLVE_SINGULAR`）。
 * @retval XM_SPARSE_FILL_LIMIT  后端判填充超限（`status == XM_SOLVE_FILL_LIMIT`）。
 * @retval XM_SPARSE_NOT_CONVERGED 后端未收敛（`status == XM_SOLVE_NOT_CONVERGED`）。
 * @retval XM_NUMERIC  残差计算溢出 / NaN（03 篇 §5）。
 * @note **失败时 `x` 与 `r` 不被本层写入**（22 篇 §3.1）：后端若在失败前写入了
 *       诊断量，本层**不擦除**也不保证其内容（调用方**不得依赖**）。
 * @note **成功时 `r->residualNorm` 由 XMath 独立重算**（不信后端自报值，
 *       08 篇 §4.7 / §6 锚点 23）。
 * @note `r->err` 的口径：**稀疏直接法给不出可计算的上界**（条件数只有估计）
 *       ⇒ 误差界按"**未知**"（+Inf）登记（03 篇 §3.3）；该口径的最终裁定见
 *       08 篇 §6.1 第 3 条（待澄清项）。
 * @see XmSparse_SolverCapability()
 */
XmStatus XmSparse_Solve(const XmSparseSolverVtable* vt, const XmSparseProblem* p,
                         const XmSparseSolverOpts* o, double* x, XmSparseSolveReport* r);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPARSE_SOLVER_H */
