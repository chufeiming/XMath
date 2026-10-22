/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Residual.h
 *  模块:   optim（L5 优化） / residual（残差型诊断量与 KKT 残差）
 *  职责:   停止原因枚举、残差型诊断量结构、KKT 残差与残差量计算
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 残差型诊断量与误差型界是**两个类型**，绝不合并**（03 篇 §3.4、09 篇 §4.5）：
 *      `XmErrBound` 的语义是"‖真值 − 值‖ ≤ 界"（**误差型**，需要真值）；本层的
 *      `XmOptimResidual` 的语义是"在 x 处**直接算得**的一阶 / 可行性残差"
 *      （**残差型**，不需要真值）。二者混用会让调用方把"残差小"误读成"误差小" ——
 *      那正是优化里最常见的误判（研究陷阱）。
 *
 *      **R2 本层给不出解的误差上界，`err` 恒为 `+inf / +inf`**：优化问题的"真解"
 *      不可得，从 KKT 残差到 ‖x − x*‖ 的转换需要条件数与问题几何，而优化问题
 *      **没有**像矩阵那样的条件数可直接算出（09 篇 §4.5）⇒ 依 03 篇 §3.3 的
 *      "误差界未知"诚实出口填 `+inf`，**不得**把残差值、目标变化量或任何"看起来
 *      像界"的量塞进 `XmErrBound`。
 *
 *      **R3 KKT 残差里的乘子是**近似乘子**，不是精确乘子**：活跃集用"互补松弛"
 *      的廉价近似确定（未激活的约束取 λ = 0），激活集上的 λ 由**最小范数最小二乘**
 *      给出 ⇒ `r_KKT` 的含义是"**接近驻点的程度**"，**不是**"到最优解的距离"。
 *      本层只给**驻点级**结论（09 篇 §1.4）。
 *
 *      **R4 结论强度不得越级**：残差判据全满足时给 `XM_CERT_BOUNDED`（含义：存在
 *      满足给定容差的**残差型证据**，**不是**"解已被认证"）；仅梯度范数小、残差证据
 *      不足时给 `XM_CERT_UNVERIFIED`；违反量仍超容差或乘子近似失效时给
 *      `XM_CERT_INCONCLUSIVE`。**禁止** `XM_CERT_EXACT`（优化结果没有精确性证据）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、optim/constraint
 *  导出:   XM_OPTIM_ACTIVE_TOL、XmOptimStopReason、XmOptimResidual、XmOptimHistory、
 *          XmOptim_ComputeResidual、XmOptim_KktResidual
 *  不变量: ① `XmOptimResidual` 与 `XmErrBound` 是**两个不同类型**；② 成功路径上
 *          `err` 恒为 `+inf / +inf`；③ `XmOptim_KktResidual` 的返回值恒 >= 0，
 *          无约束时等于 ‖∇f(x)‖_inf；④ 失败路径不写 kkt / res / err（22 篇 §3.1）
 *  线程:   immutable（纯函数；回调自身的线程安全由调用方负责）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第一批 —— 残差型诊断量与 KKT 残差）
 *============================================================================*/
#ifndef XMATH_OPTIM_RESIDUAL_H
#define XMATH_OPTIM_RESIDUAL_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include "XMath/Optim/Constraint.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 活跃集判定容差（相对）：约束值与界之差 ≤ 该容差 × 界量级即视为活跃。[STABLE]
 * @note 口径：`|c_k − cl_k| <= XM_OPTIM_ACTIVE_TOL * max(1, |cl_k|)`（上界同理）。
 * @note **来源**：活跃集只用于**近似乘子**的确定（盒式头 R3），乘子本身只影响
 *       KKT 残差的**估计精度**，不参与"解的误差界"；取 1e-8（相对）足以把"落在界上"
 *       的约束纳入活跃集，又不至于把明显远离界的约束误纳。
 */
#define XM_OPTIM_ACTIVE_TOL 1e-8

/**
 * @brief 停止原因（枚举即 ABI；值一经发布不改）。[STABLE]
 * @note 收敛类（1–4）与未收敛类（5–10）**必须可区分**：调用方据此决定"重试 /
 *       放宽容差"还是"改问题"。判定优先级见 `XmOptim_CheckConvergence`。
 */
typedef enum XmOptimStopReason {
    XM_STOP_NONE             = 0,  ///< 未停止（不应出现在成功结果中）
    XM_STOP_GRAD_NORM        = 1,  ///< 梯度范数达标（**须同时**满足步长判据）
    XM_STOP_STEP_SIZE        = 2,  ///< 步长达标（**不可单独使用**作为收敛结论）
    XM_STOP_F_OBJ_CHANGE     = 3,  ///< 目标函数变化量达标（**只作辅助**，不可单独使用）
    XM_STOP_KKT_RESIDUAL     = 4,  ///< KKT 残差达标（驻点级结论）
    XM_STOP_MAX_ITER         = 5,  ///< 迭代上限
    XM_STOP_MAX_EVAL         = 6,  ///< 函数求值次数上限
    XM_STOP_STALLED          = 7,  ///< 停滞：步长与目标变化同时过小但梯度未达标
    XM_STOP_LINE_SEARCH_FAIL = 8,  ///< 线搜索失败
    XM_STOP_INFEASIBLE       = 9,  ///< 判定为不可行
    XM_STOP_USER             = 10, ///< 调用方中止
    XM_STOP_VERIFY_OBJECTIVE = 11, ///< 结果校验：独立重算的目标值与后端自报值不一致
    XM_STOP_VERIFY_FEASIBILITY = 12, ///< 结果校验：独立重算的违反量超容差
    XM_STOP_VERIFY_KKT       = 13, ///< 结果校验：独立重算的 KKT 残差超容差
    XM_STOP_VERIFY_FIRSTORDER = 14, ///< 结果校验：一阶条件抽查不通过（x 不是驻点）
    XM_STOP_CRITERIA_NOT_MET = 15  ///< 收敛判据未达标（梯度 / 步长 / KKT 残差至少一项不满足）
} XmOptimStopReason;

/**
 * @brief 残差型诊断量（**不是**误差上界；见盒式头 R1）。[STABLE]
 * @note **不得**把本结构的字段当作 `XmErrBound` 使用：残差小 **≠** 误差小
 *       （03 篇 §3.4）。
 * @note `objective` / `gradInfNorm` / `kktResidual` / `feasibility` 由本层实测写入；
 *       `stepNorm` / `fChange` / `iterations` / `evaluations` 是**调用方的历史量**
 *       （本层无从知道上一步走了多远），由调用方经 `XmOptimHistory` 传入。
 */
typedef struct XmOptimResidual {
    uint32_t          structSize;  ///< 调用方必须填 sizeof(XmOptimResidual)
    XmOptimStopReason reason;      ///< 停止原因
    double            objective;   ///< 目标值 f(x)
    double            gradInfNorm; ///< ‖∇f(x)‖_inf
    double            stepNorm;    ///< 上一步的 ‖Δx‖₂
    double            fChange;     ///< 上一步的 |f(x_k) − f(x_{k−1})|
    double            kktResidual; ///< KKT 残差（见 XmOptim_KktResidual）
    double            feasibility; ///< 最大约束违反量 v(x)
    int64_t           iterations;  ///< 迭代次数
    int64_t           evaluations; ///< 函数求值次数（累计）
    uint8_t           constrained; ///< 1 = 问题带约束（KKT 判据适用）
    uint8_t           reserved[7]; ///< 保留；必须置 0
} XmOptimResidual;

/**
 * @brief 残差计算所需的**历史量**（调用方持有）。[STABLE]
 * @note 这四项本层**无从知道**（它们依赖上一迭代的轨迹）⇒ 由调用方填写并传入。
 * @note `evaluations` 必须计入**所有**目标与约束求值（**含线搜索中的试探点**），
 *       否则 `maxEval` 形同虚设（09 篇 §4.1）。
 */
typedef struct XmOptimHistory {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmOptimHistory)
    double   stepNorm;   ///< 上一步的 ‖Δx‖₂；首次迭代给 0
    double   fChange;    ///< 上一步的 |f(x_k) − f(x_{k−1})|；首次迭代给 0
    int64_t  iterations; ///< 已完成的迭代次数；>= 0
    int64_t  evaluations;///< 已消耗的求值次数（累计）；>= 0
    uint8_t  reserved[4];///< 保留；必须置 0
} XmOptimHistory;

/**
 * @brief 在给定点计算残差型诊断量。[STABLE]
 * @param[in]  p   问题描述；**必填**；须先通过 `XmOptim_ValidateProblem`。
 * @param[in]  x   决策变量点；长度 n；**必填**。
 * @param[in]  h   历史量；**必填**（步长 / 目标变化 / 迭代数 / 已用求值次数）。
 * @param[out] res 残差诊断量；**必填**；失败时不写。
 * @param[out] err 误差界出参；**必填**；成功时恒填 `+inf / +inf`。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM   参数为空 / `h->structSize` 不匹配 / 问题非法。
 * @retval XM_DOMAIN      目标或约束回调报告定义域外（状态码**原样传播**）。
 * @retval XM_NUMERIC     求值过程中产生 NaN / Inf（03 篇 §5）。
 * @retval XM_UNSUPPORTED `gradSource == XM_GRAD_AUTO`；或线性约束用了未支持的稀疏格式。
 * @note **写入范围**：本函数**只写** `objective` / `gradInfNorm` / `kktResidual` /
 *       `feasibility` / `constrained` / `evaluations` / `reason`；`stepNorm` /
 *       `fChange` / `iterations` 由 `h` 复制而来。
 * @note `evaluations` = `h->evaluations` + **本次调用实际发生的**目标 / 约束求值
 *       次数（含梯度求值与 KKT 残差所需的雅可比求值）。
 * @note **`err` 恒为 `+inf / +inf`**（盒式头 R2）：本层给不出解的误差上界。
 * @see XmOptim_KktResidual
 */
XmStatus XmOptim_ComputeResidual(const XmOptimProblem* p, const double* x, const XmOptimHistory* h,
                                   XmOptimResidual* res, XmErrBound* err);

/**
 * @brief 计算 **KKT 残差**（残差型诊断量；**不是**误差上界）。[STABLE]
 * @param[in]  p   问题描述；**必填**；须先通过 `XmOptim_ValidateProblem`。
 * @param[in]  x   决策变量点；长度 n；**必填**。
 * @param[out] kkt KKT 残差；**必填**；成功时恒 >= 0；失败时不写。
 * @param[out] err 误差界出参；**必填**；成功时恒填 `+inf / +inf`。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM   参数为空 / 问题非法。
 * @retval XM_DOMAIN      目标或约束回调报告定义域外（状态码**原样传播**）。
 * @retval XM_NUMERIC     求值过程中产生 NaN / Inf（03 篇 §5）。
 * @retval XM_UNSUPPORTED `gradSource == XM_GRAD_AUTO`；或线性约束用了未支持的稀疏格式。
 * @note **定义**（09 篇 §4.3）：
 *       `r_KKT = ‖∇f(x) + J(x)ᵀλ‖_inf + ‖λ‖_inf · v(x) + v(x)`，
 *       其中 `v(x)` 是最大约束违反量，`λ` 是**近似乘子**（盒式头 R3）。
 * @note **乘子的取法**：活跃集按 `XM_OPTIM_ACTIVE_TOL` 判定（等式约束恒活跃）；
 *       激活集上的 λ 取**最小范数最小二乘**解（改写 Gram-Schmidt + 截断秩），
 *       未激活的约束取 λ = 0。
 * @note **无约束时** `r_KKT = ‖∇f(x)‖_inf`（λ 为空、v = 0）。
 * @note **一般非线性约束且未提供雅可比回调**时无法构造 J ⇒ λ 取 0，
 *       `r_KKT = ‖∇f(x)‖_inf + v(x)`（**偏保守**，因最小范数乘子只会让
 *       `‖∇f + Jᵀλ‖` 更小）。
 * @note **`err` 恒为 `+inf / +inf`**（盒式头 R2）。
 * @warning `r_KKT` 小 **不蕴含**解的误差小（03 篇 §3.4）⇒ 本函数**不提供**任何
 *          误差型界。
 * @see XmOptim_ComputeResidual
 */
XmStatus XmOptim_KktResidual(const XmOptimProblem* p, const double* x, double* kkt, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_OPTIM_RESIDUAL_H */
