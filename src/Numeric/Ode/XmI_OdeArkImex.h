/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_OdeArkImex.h
 *  模块:   numeric（L6 数值方法） / ode（ARK/IMEX 路径的层内私有头）
 *  职责:   ARK/IMEX（线性隐式型基对）路径的层内私有声明：工作区、单步推进、
 *          求解循环
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 单开私有头的理由（与 `XmI_OdeDop853.h` 同构）**：本路径新增的原语只
 *      服务 `src/Numeric/Ode/` 与本层测试 ⇒ 改动面收敛在本路径内（并行期冲突面
 *      最小）⇒ **公共面（`include/XMath/Numeric/Ode.h`）只改注释** ⇒ 零 ABI 漂移。
 *
 *      **R2 格式（系数唯一真值源 = `ArkImexCoeffs.inc`）**：
 *          (I − h·γ·J)·k_i = f(t_n + α_i·h, y_n + h·Σ_j a_ij·k_j)
 *          y_{n+1}        = y_n + h·Σ_i b_i·k_i
 *      J = ∂f/∂y 在**步首** (t_n, y_n) 的值（层内中心差分）⇒ A 严格下三角 ⇒ 逐级
 *      顺序推进 ⇒ **无 Newton 迭代**（⇒ 失败语义里没有「迭代不收敛」这一类）。
 *
 *      **R3 工作区是 O(n²)**：矩阵 (I − hγJ) 就地 LU 分解 ⇒ 分配量 n² 个 double
 *      ⇒ 上界取公共宏 `XM_NUMERIC_MAX_NODES`（O(n²) 工作区的全族封顶，
 *      28 篇 D-45 ①「有界分配」）⇒ 超限在**分配之前**判红。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、numeric/ode（公共面）
 *  导出:   xm::numeric::ArkImexWorkspace、ArkImexWorkspaceCreate、
 *          ArkImexWorkspaceDestroy、ArkImexStep、SolveOdeArkImex
 *  不变量: ArkImexStep 成功后 yOut 逐分量有限；工作区只被调用方独占（无共享状态）
 *  线程:   confined（求解循环的状态在本次求解的局部缓冲里）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev1  初版（W-R12-ARK：ARK/IMEX 基对路径落地）
 *============================================================================*/
#ifndef XMATH_NUMERIC_ODE_XMI_ODEARKIMEX_H
#define XMATH_NUMERIC_ODE_XMI_ODEARKIMEX_H

#include "XMath/Core/Status.h"
#include "XMath/Numeric/Ode.h"

#include <cstdint>

namespace xm {
namespace numeric {

/// ARK/IMEX（线性隐式型基对）路径的层内工作区
/// @note **矩阵就地复用**：`mat` 先装 (I − h·γ·J)，随后**就地** LU 分解 ⇒
///       不另存 J ⇒ 工作区是 n² + 10n 个 double + n 个 int32（10n = 六个 n 元
///       缓冲 + 2n 的阶段解 + 1n 的暂存 + 1n 的误差估计）。
/// @note 该结构是**层内私有** ⇒ 不进入公共 ABI（公共面零漂移）。
struct ArkImexWorkspace {
    double* mat;    ///< n×n 矩阵：先装 (I − h·γ·J)，就地 LU 分解
    double* yPlus;  ///< n：中心差分的正扰动点
    double* yMinus; ///< n：中心差分的负扰动点
    double* fPlus;  ///< n：正扰动点的右端项
    double* fMinus; ///< n：负扰动点的右端项
    double* stage;  ///< n：级点状态
    double* rhsVec; ///< n：右端项输出（线性求解的右端 b）
    double* kStage; ///< n×s：各级的阶段解
    double* yTmp;   ///< n：暂存（线性求解的解 x）
    double* yErr;   ///< n：嵌入对误差估计（工作区）
    int32_t* piv;   ///< n：LU 部分主元的置换记录
    int64_t n;      ///< 分量数
};

/// 分配 ARK/IMEX 路径的工作区
/// @param[in]  n  分量数（1 ≤ n ≤ XM_NUMERIC_MAX_NODES）
/// @param[out] ws 工作区；**失败时不写**
/// @return XM_OK 成功；XM_BAD_PARAM n 越界或 ws 为空；XM_OOM 分配失败
/// @note **上界先判红**（28 篇 D-45 ①）：n ≤ `XM_NUMERIC_MAX_NODES` ⇒ 分配量
///       n² + 10n 个 double 有**可证上界**（n = 1024 时约 8 MiB）⇒ 分配失败被
///       限制在**有界的小额申请**上。
XmStatus ArkImexWorkspaceCreate(int64_t n, ArkImexWorkspace* ws);

/// 释放 ARK/IMEX 路径的工作区（NULL 安全）
void ArkImexWorkspaceDestroy(ArkImexWorkspace* ws);

/// ARK/IMEX（线性隐式型基对）的单步推进
/// @param[in]  t   步起点时刻
/// @param[in]  y   步起点状态（长度 n）
/// @param[in]  h   步长（可有符号）
/// @param[in]  rhs 右端项回调
/// @param[in]  ud  回调上下文（原样回传）
/// @param[in]  n   分量数（> 0）
/// @param[in,out] ws 工作区（**可写**：矩阵与各级解都在里面）
/// @param[out] yOut 步末解（长度 n）；**失败时不写**
/// @param[out] errOut **嵌入对误差估计** Δ = 2 阶解 − 一阶嵌入解（长度 n；
///                   **失败时不写**）⇒ O(h²)；是**估计**、**非上界**
/// @return XM_OK 成功；回调的非 XM_OK 原样传播；矩阵奇异或出现非有限值 ⇒ XM_NUMERIC
/// @note **每次调用消耗 2n + 2 次右端项求值**：Jacobian 的中心差分 2n 次（逐列）
///       + 两级的级点求值 2 次（10 篇 §4.6.2 (2) 的设计口径）。
/// @note **A 严格下三角 ⇒ 逐级顺序推进**（无需 Newton）：第 i 级只依赖 k_1..k_{i−1}。
/// @note 步内的 (I − hγJ) 对**两级相同**（J 冻结在步首）⇒ 只做一次 LU 分解。
XmStatus ArkImexStep(double t, const double* y, double h, XmOdeRhs rhs, void* ud, int64_t n,
                     ArkImexWorkspace* ws, double* yOut, double* errOut);

/// ARK/IMEX 路径的求解循环（写出 `result`；失败时不写 `result` 的任何字段）
/// @param[in]  opt    选项与问题描述（已通过公共入口的入参校验）
/// @param[out] result 结果
/// @param[out] reason 停止原因（成功与求解阶段失败都写）
/// @return XM_OK 成功；XM_CONVERGENCE 步数上限 / 步长下限；XM_NUMERIC 非有限值
/// @note 失败路径**不写 `result`**（22 篇 §3.1），停止原因走独立诊断出参。
XmStatus SolveOdeArkImex(const XmOdeOptions* opt, XmOdeResult* result, XmOdeStopReason* reason);

} /* namespace numeric */
} /* namespace xm */

#endif /* XMATH_NUMERIC_ODE_XMI_ODEARKIMEX_H */
