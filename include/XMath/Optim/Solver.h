/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Solver.h
 *  模块:   optim（L5 优化） / solver（求解器对接与结果提交）
 *  职责:   外部求解器的 vtable 对接、能力声明、状态码映射与结果提交事务
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本层不实现任何求解器，只定义对接接口与能力声明**（00 篇 §1.3、09 篇
 *      §1.3）：IPOPT / OSQP / SCS / COIN-OR 一律**不编进**本仓目标；调用方自行链接
 *      第三方后端并提供 vtable，本层只做**调度 + 能力门控 + 状态码映射 + 独立
 *      校验**。
 *
 *      **R2 本层不新造错误码**：本层的失败语义全部落在 Core 的**通用码**上
 *      （`XM_BAD_PARAM` / `XM_DOMAIN` / `XM_CONVERGENCE` / `XM_UNSUPPORTED` /
 *      `XM_INVALID_STATE` / `XM_NUMERIC` / `XM_NOT_IMPLEMENTED`，09 篇 §5）⇒
 *      **不占用** `XM_SEG_OPTIM` 段、不新增状态码枚举 ⇒ 与 L4 的 `Sparse/Status.h`
 *      **不存在重复造轮子**（台账 A-011 的同类缺陷教训）。本层也不定义"求解器状态
 *      枚举"：后端的能力由**特性位**（`XmOptimSolverCaps`）表达，与"后端报告的
 *      停止原因"（复用本层的 `XmOptimStopReason`）**不是同一类东西**。
 *
 *      **R3 结果必须经独立校验才可提交**（09 篇 §4.6）：后端声称收敛**不被采信**；
 *      本层独立重算目标值 / 违反量 / KKT 残差并做一阶抽查 ⇒ 校验不过 ⇒ 返回
 *      `XM_CONVERGENCE` 且 **`x` 不写出参**（防止调用方误用未经校验的解）。
 *
 *      **R4 一阶方法的判停必须三重齐备**：一阶方法（如 ADMM 类）不做整数步判定 ⇒
 *      只设其一可能**静默返回非最优解** ⇒ 适配器在 `requireTripleStop` 打开时
 *      **强制**把绝对容差、相对容差与超时三项一起下发（绝对 / 相对容差由
 *      `fTol` / `kktTol` 派生）⇒ **结构上不可能缺项**。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、optim/convergence、optim/constraint、
 *          optim/objective、optim/residual
 *  导出:   XmOptimSolverCaps、XmOptimSolverOpts、XmOptimSolverVtable、XmOptimResult、
 *          XmOptimSolveRequest、XmOptim_SolverCapability、XmOptim_Solve
 *  不变量: ① 失败时 `x` 与 `r` **不被本层写入**（22 篇 §3.1）；② 成功时 `r->err`
 *          恒为 `+inf / +inf`、`r->cert != XM_CERT_EXACT`；③ 不可行（后端报
 *          `XM_DOMAIN`）与未收敛（后端报 `XM_CONVERGENCE`）**必须可区分**；
 *          ④ `XM_GRAD_AUTO` 的问题恒返回 `XM_UNSUPPORTED`
 *  线程:   immutable（纯调度；不持有全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第二批 —— 求解器对接）
 *============================================================================*/
#ifndef XMATH_OPTIM_SOLVER_H
#define XMATH_OPTIM_SOLVER_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include "XMath/Optim/Convergence.h"
#include "XMath/Optim/Constraint.h"
#include "XMath/Optim/Objective.h"
#include "XMath/Optim/Residual.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 后端**能力声明**（特性位；不是状态枚举）。[STABLE]
 * @note **与 `Sparse/Status.h` 的错误码无任何重叠**：本结构表达"后端支持什么"，
 *       不是"后端报了什么"（后者复用本层的 `XmOptimStopReason`）。
 * @note 调用方**必须填 `structSize = sizeof(XmOptimSolverCaps)`**；小于当前尺寸 ⇒
 *       `XM_BAD_PARAM`。
 * @note `reserved` **必须置 0**（非 0 属调用方违约，本层判 `XM_BAD_PARAM`）。
 */
typedef struct XmOptimSolverCaps {
    uint32_t structSize;         ///< 调用方必须填 sizeof(XmOptimSolverCaps)
    uint8_t  supportsBounds;     ///< 1 = 支持变量边界
    uint8_t  supportsNonlinear;  ///< 1 = 支持非线性约束
    uint8_t  supportsLinearOnly; ///< 1 = 仅支持线性约束
    uint8_t  suppliesJacobian;   ///< 1 = 求解器自行计算雅可比（否则由本层提供）
    uint8_t  reportsFill;        ///< 1 = 报告分解 / 填充规模
    uint8_t  supportsWarmStart;  ///< 1 = 支持热启动
    uint8_t  reserved[9];        ///< 保留；必须置 0
} XmOptimSolverCaps;

/**
 * @brief 下发给后端的参数（版本化；调用方必须填 `structSize`）。[STABLE]
 * @note **调用方必须填 `structSize = sizeof(XmOptimSolverOpts)`**；小于当前尺寸 ⇒
 *       `XM_BAD_PARAM`。
 * @note `reserved` **必须置 0**（非 0 属调用方违约，本层判 `XM_BAD_PARAM`）。
 */
typedef struct XmOptimSolverOpts {
    uint32_t structSize;      ///< 调用方必须填 sizeof(XmOptimSolverOpts)
    uint8_t  requireTripleStop;///< 1 = 强制同时下发绝对容差 / 相对容差 / 超时（三重判停）
    uint8_t  reuseSetup;       ///< 1 = 请求后端复用已有的分解 / setup
    int64_t  maxIterations;    ///< 下发给后端的迭代上限；<= 0 ⇒ 由后端自定
    double   epsAbs;           ///< 一阶方法的绝对判停容差；<= 0 ⇒ 由 fTol 派生
    double   epsRel;           ///< 一阶方法的相对判停容差；<= 0 ⇒ 由 kktTol 派生
    double   timeoutSeconds;   ///< 后端超时（秒）；<= 0 ⇒ 由判据的 timeoutSeconds 派生
    uint8_t  reserved[7];      ///< 保留；必须置 0
} XmOptimSolverOpts;

/**
 * @brief 求解结果（版本化；调用方必须填 `structSize`）。[STABLE]
 * @note **`err` 恒为 `+inf / +inf`**（09 篇 §4.5）：优化层给不出解的**误差上界**；
 *       残差型诊断量在 `residual` 里，**两者不是同一个东西**，不得互相冒充。
 * @note `cert` **绝不**是 `XM_CERT_EXACT`（优化结果没有精确性证据）。
 */
typedef struct XmOptimResult {
    uint32_t        structSize; ///< 调用方必须填 sizeof(XmOptimResult)
    const double*   x;          ///< 解向量；长度 n；指向调用方缓冲（本层不拥有）
    XmOptimResidual residual;   ///< 残差型诊断量（**不是**误差上界）
    XmErrBound      err;        ///< 误差界出参（**必填**）；本层恒为 +inf / +inf
    XmCert          cert;       ///< 可判定性
    int64_t         fillNonzeros;///< 后端报告的分解 / 填充规模；未报告时为 -1
    uint8_t         reusedSetup;///< 1 = 后端复用了已有的分解 / setup
    uint8_t         reserved[4];///< 保留；必须置 0
} XmOptimResult;

/**
 * @brief 后端 vtable（**后端提供**；本层只调度与统一诊断）。[STABLE]
 * @note `solve` 的契约：
 *       ① 返回 `XM_OK` ⇒ 已在 `x` 写入候选解并在 `r` 填写结果；
 *       ② 返回 `XM_CONVERGENCE` ⇒ 未收敛，**不得**写 `x`（本层亦不提交）；停止
 *          原因**应当**填在 `r->residual.reason`（本层据此转写，缺省时按
 *          `XM_STOP_MAX_ITER` 处理）；
 *       ③ 返回 `XM_DOMAIN` ⇒ 问题**不可行**（本层映射为 `XM_DOMAIN`，与未收敛
 *          **必须可区分**，09 篇 §4.6）；
 *       ④ 其它状态码**原样**传播。
 * @note `capability` **必填**：本层用它做**能力门控**（问题类型与后端能力不匹配 ⇒
 *       `XM_UNSUPPORTED`）。
 * @note `release` 可为 NULL（无句柄需要释放时）。
 */
typedef struct XmOptimSolverVtable {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmOptimSolverVtable)
    XmStatus (*capability)(XmOptimSolverCaps* caps); ///< 能力探测；**必填**
    XmStatus (*solve)(const XmOptimProblem* p, const XmOptimCriteria* c,
                      const XmOptimSolverOpts* o, double* x, XmOptimResult* r); ///< 求解；**必填**
    void     (*release)(void* handle); ///< 释放后端句柄（可为 NULL）
} XmOptimSolverVtable;

/**
 * @brief 求解请求（版本化；调用方必须填 `structSize`）。[STABLE]
 * @note **`x` 由调用方提供**：本层在**校验通过**后才把解写进去；校验不通过时
 *       `x` **保持调用方原值**（09 篇 §4.6 的"校验失败不落盘"）。
 * @note `reasonOut` 在**失败路径**被写入停止原因（09 篇 §5 登记的"停止原因另设
 *       出参"例外）；成功路径不写它（成功时的停止原因在 `r->residual.reason`）。
 * @note `reserved` **必须置 0**（非 0 属调用方违约，本层判 `XM_BAD_PARAM`）。
 */
typedef struct XmOptimSolveRequest {
    uint32_t                   structSize; ///< 调用方必须填 sizeof(XmOptimSolveRequest)
    const XmOptimSolverVtable* vtable;     ///< 后端 vtable；**必填**
    const XmOptimProblem*      problem;    ///< 问题；**必填**
    const XmOptimCriteria*      criteria;   ///< 判据；**必填**
    const XmOptimSolverOpts*    solverOpts; ///< 下发给后端的参数；可为 NULL（用默认值）
    const double*               x0;         ///< 初值；长度 n；可为 NULL
    double*                     x;          ///< 解缓冲（调用方提供）；长度 n；**必填**
    XmOptimStopReason*          reasonOut;  ///< 失败时写入停止原因；可为 NULL
    uint8_t                     reserved[7];///< 保留；必须置 0
} XmOptimSolveRequest;

/**
 * @brief 查询**本构建**自带的优化后端能力。[STABLE]
 * @param[out] caps 能力声明；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM caps 为空。
 * @retval XM_UNSUPPORTED 本构型**未编入任何优化求解后端**（**当前恒为此结果**）。
 * @note 本层**不实现任何求解器**（00 篇 §1.3、盒式头 R1）⇒ 恒返回
 *       `XM_UNSUPPORTED`，且**不写** `caps`（失败不写出参，22 篇 §3.1）。
 * @note 某个具体后端的能力由它的 vtable 的 `capability` 回调给出。
 * @see XmOptim_Solve
 */
XmStatus XmOptim_SolverCapability(XmOptimSolverCaps* caps);

/**
 * @brief 求解调度（能力门控 + 状态码映射 + **独立结果校验** + 事务提交）。[STABLE]
 * @param[in]  req 求解请求；**必填**；`req->structSize` 必须匹配。
 * @param[out] r   求解结果；**必填**；失败时不写。
 * @return XmStatus 求解并通过独立校验返回 XM_OK。
 * @retval XM_BAD_PARAM    参数为空 / `structSize` 不匹配 / `reserved` 非 0 /
 *                         问题非法 / 判据非法。
 * @retval XM_NOT_IMPLEMENTED `vtable->solve` 为空（本层不含求解器）。
 * @retval XM_UNSUPPORTED  `gradSource == XM_GRAD_AUTO`（**恒如此**）；或后端能力与
 *                         问题类型不匹配；或后端不支持所请求的问题类别。
 * @retval XM_DOMAIN       后端判定问题**不可行**（与未收敛**可区分**）。
 * @retval XM_CONVERGENCE  后端未收敛；或后端声称收敛但**独立校验不通过**。
 * @retval XM_NUMERIC      校验过程中产生 NaN / Inf（03 篇 §5）。
 * @note **独立校验**（09 篇 §4.6）：目标值、约束违反量、KKT 残差由本层**独立重算**
 *       （**不采信**后端自报值），并做一阶条件抽查；任一项不过 ⇒ 返回
 *       `XM_CONVERGENCE` 且 **`x` 不写出参**。
 * @note **失败时 `r` 与 `x` 都不被本层写入**（22 篇 §3.1）；失败原因写在
 *       `req->reasonOut`（若非 NULL）。
 * @note **三重判停**：`req->solverOpts->requireTripleStop != 0` ⇒ 本层**强制**把
 *       `epsAbs`（由 `fTol` 派生）、`epsRel`（由 `kktTol` 派生）与 `timeoutSeconds`
 *       三项一起下发给后端 ⇒ 结构上不可能缺项。
 * @warning 后端 vtable 是**调用方提供的外部代码**：本层**不校验**它的正确性，
 *          只校验它的**输出**。
 * @see XmOptim_VerifyResult, XmOptim_SolverCapability
 */
XmStatus XmOptim_Solve(const XmOptimSolveRequest* req, XmOptimResult* r);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_OPTIM_SOLVER_H */
