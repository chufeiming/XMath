/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Constraint.h
 *  模块:   optim（L5 优化） / constraint（约束的统一表达）
 *  职责:   四类约束的归一表达、问题合法性校验与约束违反量 v(x) 的唯一实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 四类约束归一为"某个量落在 [下界, 上界] 内"**：无约束 / 边界 / 线性 /
 *      一般非线性四类最终都表达成同一个区间形式 ⇒ **判据、违反量、KKT 残差只有
 *      一套实现**（09 篇 §2.2），换约束类型不改判据代码。这是本层"表达"职责的
 *      全部价值所在。
 *
 *      **R2 线性约束矩阵直接复用 L4 的稀疏矩阵**：不新增结构（09 篇 §2.2）⇒ L5
 *      向下依赖 L4（层号 4 < 5，方向合法，24 篇 §2 的 `Optim/` 行已登记 `Sparse/`）。
 *      复用稀疏结构 ⇒ 大规模 QP 的线性约束不丢稀疏性。
 *
 *      **R3 违反量由本层唯一计算，任何后端自报的违反量都不被采信**：违反量是
 *      "结果校验"（09 篇 §4.6 第 2 步）的独立依据 ⇒ 若允许后端自报，校验就退化成
 *      "自己验自己"，那正是本层要消灭的失败模式。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、sparse/formats、optim/objective
 *  导出:   XmConstraintKind、XmOptimConstraint、XmOptimProblem、XmOptim_ValidateProblem、
 *          XmOptim_ConstraintValues、XmOptim_ConstraintViolation
 *  不变量: ① 同一物理约束用不同 kind 表达时算出的 v(x) 相同（归一的直接后果）；
 *          ② 失败路径不写 c / violation / err（22 篇 §3.1）；③ v(x) 恒 >= 0，
 *          无约束时恒为 0
 *  线程:   immutable（纯函数；约束回调自身的线程安全由调用方负责）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第一批 —— 约束表达）
 *============================================================================*/
#ifndef XMATH_OPTIM_CONSTRAINT_H
#define XMATH_OPTIM_CONSTRAINT_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Sparse/Formats.h"

#include "XMath/Optim/Objective.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 约束类别（枚举即 ABI；值一经发布不改）。[STABLE]
 * @note 四类归一为**同一个区间形式**（盒式头 R1）：无约束无区间，边界 / 线性 /
 *       一般非线性都表达成"某个量落在 [下界, 上界] 内"。
 */
typedef enum XmConstraintKind {
    XM_CONSTR_NONE    = 0, ///< 无约束（`m` 恒为 0）
    XM_CONSTR_BOUNDS  = 1, ///< 边界约束：`lb <= x <= ub`（下/上界数组长度 n）
    XM_CONSTR_LINEAR  = 2, ///< 线性约束：`cl <= A x <= cu`（`A` 必填）
    XM_CONSTR_GENERAL = 3  ///< 一般非线性约束：`cl <= c(x) <= cu`（`constraint` 必填）
} XmConstraintKind;

/**
 * @brief 一般非线性约束的描述（只读引用；调用方持有其生命周期）。[STABLE]
 * @note **调用方必须填 `structSize = sizeof(XmOptimConstraint)`**；小于当前尺寸 ⇒
 *       `XM_BAD_PARAM`。
 * @note `reserved` **必须置 0**（非 0 属调用方违约，本层判 `XM_BAD_PARAM`）。
 */
typedef struct XmOptimConstraint {
    uint32_t    structSize; ///< 调用方必须填 sizeof(XmOptimConstraint)
    int64_t     m;          ///< 约束条数；> 0
    XmOptimEval evaluate;   ///< 约束函数求值回调；输出长度 m；**必填**
    XmOptimJac  jacobian;   ///< 约束雅可比回调；可为 NULL（此时 KKT 残差退化为 λ = 0）
    void*       userData;   ///< 调用方上下文；原样回传给两个回调；可为 NULL
    uint8_t     reserved[7];///< 保留；必须置 0
} XmOptimConstraint;

/**
 * @brief 优化问题的统一表达（只读引用；调用方持有其生命周期）。[STABLE]
 * @note **调用方必须填 `structSize = sizeof(XmOptimProblem)`**；小于当前尺寸 ⇒
 *       `XM_BAD_PARAM`（更大的 `structSize` 按已知字段读取、忽略尾部未知字段）。
 * @note `reserved` **必须置 0**（非 0 属调用方违约，本层判 `XM_BAD_PARAM`）。
 */
typedef struct XmOptimProblem {
    uint32_t            structSize;     ///< 调用方必须填 sizeof(XmOptimProblem)
    int64_t             n;              ///< 决策变量维数；> 0
    XmOptimObjective    objective;      ///< 目标
    XmConstraintKind    constraintKind; ///< 约束类别
    int64_t             m;              ///< 约束条数；NONE / BOUNDS 恒为 0
    const double*       lb;             ///< 变量下界；长度 n；可为 NULL（视作 -inf）
    const double*       ub;             ///< 变量上界；长度 n；可为 NULL（视作 +inf）
    const double*       cl;             ///< 约束下界；长度 m；可为 NULL（视作 -inf）
    const double*       cu;             ///< 约束上界；长度 m；可为 NULL（视作 +inf）
    const XmSparseMatrix* A;            ///< 线性约束矩阵；kind == LINEAR 时**必填**
    XmOptimConstraint   constraint;     ///< 一般非线性约束；kind == GENERAL 时**必填**
    uint8_t             reserved[7];    ///< 保留；必须置 0
} XmOptimProblem;

/**
 * @brief 校验问题表达的合法性与归一一致性。[STABLE]
 * @param[in] p 问题描述；**必填**。
 * @return XmStatus 合法返回 XM_OK。
 * @retval XM_BAD_PARAM   参数为空；`structSize` 不匹配；`reserved` 非 0；`n <= 0`；
 *                        维度与回调不自洽（如 `m` 与 `objective.n` 不一致、
 *                        LINEAR 但 `A` 为空、GENERAL 但 `constraint.evaluate` 为空、
 *                        `m` 与 `constraint.m` 不一致）。
 * @retval XM_UNSUPPORTED 约束类别不是 `XmConstraintKind` 的合法值。
 * @note 本函数**只校验、不求解**，故无 `XmErrBound` 出参。
 * @note `XM_CONSTR_LINEAR` 且 `A == NULL` ⇒ `XM_BAD_PARAM`（09 篇 §6 锚点 2）。
 * @see XmOptimProblem
 */
XmStatus XmOptim_ValidateProblem(const XmOptimProblem* p);

/**
 * @brief 计算约束值向量 c(x)（长度 `p->m`）。[STABLE]
 * @param[in]  p   问题描述；**必填**；须先通过 `XmOptim_ValidateProblem`。
 * @param[in]  x   决策变量点；长度 n；**必填**。
 * @param[out] c   约束值；长度 `p->m`；**必填**（`p->m == 0` 时可为 NULL）。
 * @param[out] err 误差界出参；**必填**；成功时恒填 `+inf / +inf`。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM   参数为空、`c` 为空而 `p->m > 0`、问题非法。
 * @retval XM_DOMAIN      约束回调报告定义域外（状态码**原样传播**）。
 * @retval XM_NUMERIC     求值过程中产生 NaN / Inf（03 篇 §5）。
 * @retval XM_UNSUPPORTED 线性约束的 `A` 用了本层未支持的稀疏格式。
 * @note **归一口径**：`NONE` / `BOUNDS` 的 `m` 恒为 0（边界约束的上下界作用在变量
 *       本身，不构成约束向量）⇒ `c` 无内容；`LINEAR` 时 `c = A x`；`GENERAL` 时
 *       `c = constraint.evaluate(x)`。
 * @note **`err` 恒为 `+inf / +inf`**（03 篇 §3.3 的"双重未知"出口）：约束值的误差
 *       上界依赖调用方函数的性质，本层无从给出 ⇒ 不得用残差冒充。
 * @see XmOptim_ConstraintViolation
 */
XmStatus XmOptim_ConstraintValues(const XmOptimProblem* p, const double* x, double* c, XmErrBound* err);

/**
 * @brief 计算**最大约束违反量** v(x)（本层唯一的违反量实现）。[STABLE]
 * @param[in]  p         问题描述；**必填**；须先通过 `XmOptim_ValidateProblem`。
 * @param[in]  x         决策变量点；长度 n；**必填**。
 * @param[out] violation 最大违反量；**必填**；成功时恒 `>= 0`。
 * @param[out] err       误差界出参；**必填**；成功时恒填 `+inf / +inf`。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM   参数为空 / 问题非法。
 * @retval XM_DOMAIN      约束回调报告定义域外（状态码**原样传播**）。
 * @retval XM_NUMERIC     求值过程中产生 NaN / Inf（03 篇 §5）。
 * @retval XM_UNSUPPORTED 线性约束的 `A` 用了本层未支持的稀疏格式。
 * @note **归一口径**（盒式头 R1）：`v(x) = max(0, max_k(c_k(x) − cu_k, cl_k − c_k(x)))`，
 *       其中边界约束取 `c = x`、线性约束取 `c = A x`、一般非线性取 `c = c(x)`；
 *       无约束时恒为 0。
 * @note **后端自报的违反量不被采信**（盒式头 R3）：本函数是结果校验（09 篇 §4.6
 *       第 2 步）的独立依据。
 * @note **`err` 恒为 `+inf / +inf`**（03 篇 §3.3 的"双重未知"出口）。
 * @see XmOptim_ConstraintValues
 */
XmStatus XmOptim_ConstraintViolation(const XmOptimProblem* p, const double* x, double* violation,
                                      XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_OPTIM_CONSTRAINT_H */
