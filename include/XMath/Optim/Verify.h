/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Verify.h
 *  模块:   optim（L5 优化） / verify（外部求解器结果的独立校验）
 *  职责:   对后端给出的解做独立复核（目标值 / 违反量 / KKT 残差 / 一阶抽查）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 校验的判据必须独立于被测对象**：后端自报的残差**不被采信** —— 后端自报
 *      "残差 0"是最常见的自欺（它算的是自己的残差，量纲 / 范数都可能不同）⇒ 本层
 *      用**自己的回调**重算目标值、约束违反量与 KKT 残差（09 篇 §4.6 第 1–3 步）。
 *      跨后端比对也只能比"目标值 + 约束违反量"，**不能**比解向量（研究陷阱⑤）。
 *
 *      **R2 校验的结论必须逐项可区分**："求解器声称收敛但校验不过"时，调用方必须
 *      知道**是哪一项**不达标 ⇒ 停止原因用 `XM_STOP_VERIFY_*` 四值分别表达（目标值
 *      不一致 / 违反量超容差 / KKT 残差超容差 / 一阶抽查不通过），**不得**笼统地
 *      报"未收敛"。
 *
 *      **R3 校验不产生误差型界**：本层给不出解的误差上界（09 篇 §4.5）⇒ 校验报告
 *      里的量**全部是残差型诊断量**，与 `XmErrBound` **不是同一个东西**。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、optim/convergence、optim/constraint、
 *          optim/residual
 *  导出:   XmOptimVerifyRequest、XmOptimVerifyReport、XmOptim_VerifyResult
 *  不变量: ① 后端自报的目标值 / 残差**从不**被采信；② 校验报告里的量**全部**是
 *          残差型诊断量（不含误差上界）；③ 失败路径不写 report（22 篇 §3.1）
 *  线程:   immutable（纯函数；回调自身的线程安全由调用方负责）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第二批 —— 结果校验）
 *============================================================================*/
#ifndef XMATH_OPTIM_VERIFY_H
#define XMATH_OPTIM_VERIFY_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include "XMath/Optim/Convergence.h"
#include "XMath/Optim/Constraint.h"
#include "XMath/Optim/Residual.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 校验请求（版本化；调用方必须填 `structSize`）。[STABLE]
 * @note `reportedObjective` 是**后端自报**的目标值：它只用于第 1 步比对，**绝不被
 *       采信**为结果。若为 NaN ⇒ 跳过第 1 步（其余三步照做）。
 * @note `reserved` **必须置 0**（非 0 属调用方违约，本层判 `XM_BAD_PARAM`）。
 */
typedef struct XmOptimVerifyRequest {
    uint32_t              structSize;     ///< 调用方必须填 sizeof(XmOptimVerifyRequest)
    const XmOptimProblem* problem;        ///< 问题；**必填**
    const XmOptimCriteria* criteria;       ///< 判据；**必填**
    const double*         x;              ///< 后端给出的解；长度 n；**必填**
    double                reportedObjective;///< 后端自报的目标值；NaN ⇒ 跳过第 1 步
    uint8_t               reserved[7];    ///< 保留；必须置 0
} XmOptimVerifyRequest;

/**
 * @brief 校验报告（**残差型诊断量**；不是误差上界）。[STABLE]
 * @note `reason` 指出**是哪一项**不达标（`XM_STOP_VERIFY_*` 四值之一）；校验通过
 *       时恒为 `XM_STOP_NONE`。
 * @note `cert` 的含义同 `XmOptim_CheckConvergence`：通过 ⇒ `XM_CERT_BOUNDED`
 *       （**存在满足给定容差的残差型证据**，不是"解已被认证"）；不通过 ⇒
 *       `XM_CERT_INCONCLUSIVE` / `XM_CERT_UNVERIFIED`。
 */
typedef struct XmOptimVerifyReport {
    uint32_t           structSize;       ///< 调用方必须填 sizeof(XmOptimVerifyReport)
    XmOptimStopReason reason;           ///< 校验结论（通过 ⇒ XM_STOP_NONE）
    XmCert             cert;             ///< 可判定性
    double             objective;        ///< 独立重算的 f(x)
    double             objectiveDiff;    ///< |后端自报 − 独立重算|；未比对时为 -1
    double             feasibility;      ///< 独立重算的最大违反量 v(x)
    double             kktResidual;      ///< 独立重算的 KKT 残差
    double             firstOrderDeficit;///< 一阶抽查的最大下降幅度（> 0 ⇒ x 不是驻点）
    uint8_t            passed;           ///< 1 = 校验通过
    uint8_t            reserved[7];      ///< 保留；必须置 0
} XmOptimVerifyReport;

/**
 * @brief 对后端给出的解做**独立复核**。[STABLE]
 * @param[in]  req    校验请求；**必填**；`req->structSize` 必须匹配。
 * @param[out] report 校验报告；**必填**；失败时不写。
 * @return XmStatus 校验**完成**返回 XM_OK（**是否通过看 `report->passed`**）。
 * @retval XM_BAD_PARAM   参数为空 / `structSize` 不匹配 / `reserved` 非 0 /
 *                         问题非法 / 判据非法。
 * @retval XM_DOMAIN      目标或约束回调报告定义域外（状态码**原样传播**）。
 * @retval XM_NUMERIC     求值过程中产生 NaN / Inf（03 篇 §5）。
 * @retval XM_UNSUPPORTED `gradSource == XM_GRAD_AUTO`；或线性约束用了未支持的稀疏格式。
 * @note **四步校验**（09 篇 §4.6）：
 *       ① 独立重算 `f(x)`，与后端自报值比对，差 > `fTol` ⇒ 不通过
 *          （`XM_STOP_VERIFY_OBJECTIVE`）；
 *       ② 独立重算违反量 `v(x)`，超 `feasibilityTol` ⇒ 不通过
 *          （`XM_STOP_VERIFY_FEASIBILITY`）；
 *       ③ 独立重算 KKT 残差，超 `kktTol` ⇒ 不通过（`XM_STOP_VERIFY_KKT`）；
 *       ④ **无约束**时做一阶条件抽查（单位坐标方向 ± 加上若干确定性方向），
 *          若存在方向使 `∇fᵀd < −kktTol` ⇒ 不通过（`XM_STOP_VERIFY_FIRSTORDER`）。
 * @note **一阶抽查只在无约束时做**：有约束时沿某个方向下降是**正常**的（要沿可行
 *      锥的方向下降才谈得上驻点）⇒ 该项由 KKT 残差承担。
 * @note 探针方向是**确定性**的（±e_i 与两条固定的对角方向）⇒ 同一输入必得同一结论
 *      （03 篇 §6 的位级可复现承诺）。
 * @note **返回 XM_OK 不等于"通过"**：通过与否由 `report->passed` 表达。
 * @see XmOptim_Solve
 */
XmStatus XmOptim_VerifyResult(const XmOptimVerifyRequest* req, XmOptimVerifyReport* report);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_OPTIM_VERIFY_H */
