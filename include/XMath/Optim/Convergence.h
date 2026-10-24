/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Convergence.h
 *  模块:   optim（L5 优化） / convergence（收敛判据与停滞检测）
 *  职责:   四类收敛判据的阈值结构、判据优先级判定与停滞检测
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 四类判据的优先级是硬纪律，不是实现细节**（09 篇 §4.3）：可行性优先于
 *      最优性；有约束时以 KKT 残差为准；无约束时梯度范数与步长**双条件**；目标
 *      变化量**只作辅助**。四条顺序若被打乱，"梯度为 0 但不可行"会被误判成收敛
 *      —— 那是最贵的假收敛。
 *
 *      **R2 步长与目标变化量都不可单独作为收敛结论**：迭代不再移动可能意味着
 *      "到了平坦区"（真实驻点附近），也可能意味着"卡住了"（机器精度地板）⇒ 二者
 *      单独达标时一律**不得**判收敛。
 *
 *      **R3 停滞与收敛必须可区分**：连续 `stallWindow` 次迭代"步长过小 + 目标变化
 *      过小但梯度仍大" ⇒ 判**停滞**（`XM_STOP_STALLED`）+ `XM_CONVERGENCE`，
 *      **不判收敛**；停滞时全部诊断量（梯度 / 步长 / 目标变化 / 违反量）保留在残差
 *      结构里，供调用方判断是"平坦区"还是"卡住"（09 篇 §4.3）。
 *
 *      **R4 阈值必须由调用方按问题缩放给定**：本层提供的默认值只是**占位**
 *      （09 篇 §5 已登记"收敛判据的默认阈值对所有问题都合适"**不再承诺**）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、optim/residual
 *  导出:   XmOptimCriteria、XmOptimStallState、XmOptim_CriteriaDefaults、
 *          XmOptim_CriteriaValidate、XmOptim_CheckConvergence、XmOptim_StallCheck
 *  不变量: ① 可行性判据的优先级高于一切最优性判据；② 步长判据与目标变化量判据
 *          单独达标时恒不判收敛；③ `XM_CERT_EXACT` 恒不出现（优化结果没有精确性
 *          证据）；④ 失败路径不写 res（22 篇 §3.1）
 *  线程:   immutable（纯函数；停滞计数器由调用方持有，非线程安全）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第二批 —— 收敛判据与停滞检测）
 *============================================================================*/
#ifndef XMATH_OPTIM_CONVERGENCE_H
#define XMATH_OPTIM_CONVERGENCE_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include "XMath/Optim/Residual.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 收敛判据阈值结构（版本化；调用方必须填 `structSize`）。[STABLE]
 * @note **调用方必须填 `structSize = sizeof(XmOptimCriteria)`**；小于当前尺寸 ⇒
 *       `XM_BAD_PARAM`（更大的按已知字段读取、忽略尾部未知字段）。
 * @note `reserved` **必须置 0**（非 0 属调用方违约，本层判 `XM_BAD_PARAM`）。
 * @note **所有阈值都必须由调用方按问题缩放给定**（盒式头 R4）。
 */
typedef struct XmOptimCriteria {
    uint32_t structSize;    ///< 调用方必须填 sizeof(XmOptimCriteria)
    uint8_t  requireKkt;    ///< 1 = 收敛必须同时满足 KKT 残差判据
    double   gradTol;       ///< 梯度无穷范数阈值；> 0
    double   stepTol;       ///< 步长阈值；> 0
    double   fTol;          ///< 目标函数变化量阈值；> 0
    double   kktTol;        ///< KKT 残差阈值；> 0
    double   feasibilityTol; ///< 最大约束违反量阈值；> 0
    int64_t  maxIterations; ///< 迭代上限；> 0
    int64_t  maxEval;       ///< 函数求值次数上限；> 0
    int64_t  stallWindow;   ///< 停滞检测窗口（连续多少次迭代）；> 0
    double   timeoutSeconds;///< 求解预算（秒）；> 0；三重判停时下发给后端
    uint8_t  reserved[7];   ///< 保留；必须置 0
} XmOptimCriteria;

/**
 * @brief 停滞检测的计数器（调用方持有；**非线程安全**）。[STABLE]
 * @note 本结构只承载"连续多少次迭代满足停滞单步条件"这一个计数；判据阈值全部在
 *       `XmOptimCriteria` 里。
 */
typedef struct XmOptimStallState {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmOptimStallState)
    int64_t  count;      ///< 当前连续满足停滞单步条件的迭代次数
    uint8_t  reserved[7];///< 保留；必须置 0
} XmOptimStallState;

/**
 * @brief 填入判据结构的默认占位值。[STABLE]
 * @param[out] c 待初始化的判据结构；可为 NULL ⇒ 无操作。
 * @note 默认值：`gradTol = 1e-8`、`stepTol = 1e-8`、`fTol = 1e-12`、
 *       `kktTol = 1e-8`、`feasibilityTol = 1e-10`、`maxIterations = 1000`、
 *       `maxEval = 100000`、`stallWindow = 5`、`timeoutSeconds = 3600`、
 *       `requireKkt = 0`、`reserved` 全 0。
 * @warning **默认值只是占位**：09 篇 §5 已登记"收敛判据的默认阈值对所有问题都合适"
 *          **不再承诺**⇒ 调用方必须按问题缩放给定。
 * @see XmOptim_CriteriaValidate
 */
void XmOptim_CriteriaDefaults(XmOptimCriteria* c);

/**
 * @brief 校验判据结构的合法性。[STABLE]
 * @param[in] c 判据结构；**必填**。
 * @return XmStatus 合法返回 XM_OK。
 * @retval XM_BAD_PARAM 参数为空；`structSize` 不匹配；`reserved` 非 0；
 *                       任一阈值非正；`maxIterations` / `maxEval` / `stallWindow` 非正。
 * @note 本函数**只校验、不判定**，故无 `XmErrBound` 出参。
 * @see XmOptim_CriteriaDefaults
 */
XmStatus XmOptim_CriteriaValidate(const XmOptimCriteria* c);

/**
 * @brief 按**四类判据的优先级**判定是否收敛。[STABLE]
 * @param[in]  c      判据结构；**必填**；须先通过 `XmOptim_CriteriaValidate`。
 * @param[in]  res    残差诊断量；**必填**；由 `XmOptim_ComputeResidual` 产出。
 * @param[out] reason 停止原因；**必填**；**本函数在两条路径上都写**（见下）。
 * @param[out] cert   可判定性；**必填**；**本函数在两条路径上都写**（见下）。
 * @return XmStatus 收敛返回 XM_OK；未收敛返回 XM_CONVERGENCE。
 * @retval XM_BAD_PARAM 参数为空 / `c` 非法 / `res->structSize` 不匹配。
 * @retval XM_CONVERGENCE 判据未达标（未收敛）。★ 本码是本函数的**主用返回码**：违反量超容差 / 单步停滞 / 判据未满足 三条路径都返回它。
 * @note **判定优先级（硬纪律，盒式头 R1）**：
 *       ① **可行性优先**：`res->feasibility > c->feasibilityTol` ⇒ **一律不判收敛**，
 *          `reason = XM_STOP_INFEASIBLE`（哪怕梯度范数为 0）；
 *       ② **有约束 ⇒ KKT 残差为准**：`res->constrained != 0` 时，收敛**必须**同时
 *          满足 `gradInfNorm <= gradTol` **且** `stepNorm <= stepTol` **且**
 *          `kktResidual <= kktTol`（仅梯度达标**不足以**判收敛）；
 *       ③ **无约束 ⇒ 梯度 + 步长双条件**：`gradInfNorm <= gradTol` **且**
 *          `stepNorm <= stepTol`；
 *       ④ **目标变化量只作辅助**：`fChange <= fTol` 而其它判据不达标 ⇒ **不判收敛**；
 *       ⑤ `requireKkt != 0` 时，在上述 ①–④ 之外**额外**要求
 *          `kktResidual <= kktTol`。
 * @note **停滞优先于"未收敛"的其它理由**：当 `stepNorm < stepTol` **且**
 *       `fChange < fTol` **且** `gradInfNorm > gradTol`（或 KKT 残差超阈）时，
 *       `reason = XM_STOP_STALLED`（盒式头 R3）。
 * @note **未收敛且未触发停滞时** `reason = XM_STOP_CRITERIA_NOT_MET`（哪一条判据
 *       不达标由残差结构里的诊断量给出：梯度范数 / 步长 / KKT 残差）。
 * @note **`reason` 与 `cert` 在两条路径上都写**：这是 09 篇 §5 登记的"停止原因另设
 *       出参"例外（否则调用方无法区分"没收敛"与"为什么没收敛"）；`res` 等结果出参
 *       在失败路径一律不写。
 * @note **`cert` 的取值**：残差判据全满足 ⇒ `XM_CERT_BOUNDED`（含义：**存在满足
 *       给定容差的残差型证据**，**不是**"解已被认证"）；仅梯度范数小 ⇒
 *       `XM_CERT_UNVERIFIED`；违反量超容差或乘子近似失效 ⇒ `XM_CERT_INCONCLUSIVE`。
 *       **绝不返回 `XM_CERT_EXACT`**（优化结果没有精确性证据）。
 * @see XmOptim_StallCheck
 */
XmStatus XmOptim_CheckConvergence(const XmOptimCriteria* c, const XmOptimResidual* res,
                                   XmOptimStopReason* reason, XmCert* cert);

/**
 * @brief 停滞检测（滑动窗口计数）。[STABLE]
 * @param[in,out] state 停滞计数器；**必填**；首次使用前必须由调用方把 `count` 置 0。
 * @param[in]     c     判据结构；**必填**。
 * @param[in]     res   残差诊断量；**必填**。
 * @param[out]    stalled 是否已判定为停滞（1 = 是）；**必填**。
 * @return XmStatus 判定完成返回 XM_OK。
 * @retval XM_BAD_PARAM 参数为空 / `state->structSize` 不匹配 / `c` 非法。
 * @note **停滞单步条件**：`stepNorm < c->stepTol` **且** `fChange < c->fTol` **且**
 *       （`gradInfNorm > c->gradTol` **或** `kktResidual > c->kktTol`）。
 * @note 连续满足该条件的迭代数达到 `c->stallWindow` ⇒ `stalled = 1`；任一迭代不满足
 *       ⇒ 计数**清零**重来。
 * @note 本函数**不写** `state` 以外的任何出参；`stalled` 是**判定输出**（两条路径
 *       都写）。
 * @see XmOptim_CheckConvergence
 */
XmStatus XmOptim_StallCheck(XmOptimStallState* state, const XmOptimCriteria* c,
                             const XmOptimResidual* res, uint8_t* stalled);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_OPTIM_CONVERGENCE_H */
