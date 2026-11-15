/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_OdeDop853.h
 *  模块:   numeric（L6 数值方法） / ode（DOP853 路径的层内私有头）
 *  职责:   DOP853 路径的层内私有声明：单步推进、7 阶稠密输出构造、求解循环，
 *          以及步长控制器「指数档」的参数化入口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 为什么单开这个私有头**：本层的层内私有头 `src/Numeric/Internal/
 *      XmI_Numeric.h` 是**层内共享面**，并行开发时多人可能同时改它 ⇒ 冲突面
 *      大；DOP853 路径新增的原语只服务于 `src/Numeric/Ode/` 与本层测试 ⇒
 *      单开一个 `Ode/` 下的私有头，把改动面收敛在本路径内（并行期冲突面
 *      最小化）。**公共面（`include/XMath/Numeric/Ode.h`）一字未动** ⇒ 零 ABI
 *      漂移。
 *
 *      **R2 步长控制器的指数档是「参数化」而不是「第二套控制器」**：本头只把
 *      既有 PI 控制器（`StepControl.cpp`）的**阶标度**从常量变成入参 ⇒ DOP853
 *      与 RK45 共用**同一套**控制器实现、同一套安全因子（S1）、同一条拒步满阶
 *      路径（S2）、同一个负指数历史项（S3）⇒ 杜绝"两套控制器各自漂移"。
 *      指数档的取值由**实测**的误差估计阶标定（见 `Dop853.cpp` 盒式头 R2）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、numeric/ode（公共面）
 *  导出:   xm::numeric::Dop853Step、Dop853DenseBuild、SolveOdeDop853、
 *          StepExponents、StepControlFactorEx、StepControlRejectFactorEx
 *  不变量: Dop853Step 成功后 yOut 与 errOut 逐分量有限；Dop853DenseBuild 成功后
 *          cOut 的 8 个块逐分量有限；两个控制器因子恒 ∈ [0.2, 5.0] 且为正
 *  线程:   confined（求解循环的状态在本次求解的局部缓冲里；控制器无共享状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（W-K1：L6 DOP853 路径落地）
 *============================================================================*/
#ifndef XMATH_NUMERIC_ODE_XMI_ODEDOP853_H
#define XMATH_NUMERIC_ODE_XMI_ODEDOP853_H

#include "XMath/Core/Status.h"
#include "XMath/Numeric/Ode.h"

#include <cstdint>

namespace xm {
namespace numeric {

/// DOP853（显式 RK 8(5,3)）的单步推进
/// @param[in]  t      步起点时刻
/// @param[in]  y      步起点状态（长度 n）
/// @param[in]  k1     f(t, y)（长度 n；**FSAL 复用** = 上一步的步末导数；
///                    首步由调用方求值并传入）
/// @param[in]  h      步长（可有符号）
/// @param[in]  rhs    右端项回调
/// @param[in]  ud     回调上下文（原样回传）
/// @param[in]  n      分量数（> 0）
/// @param[out] yOut   8 阶解（长度 n）
/// @param[out] kOut   12 个阶段的导数（长度 12n；段 s = 阶段 s+1，s ∈ [0,12)）
/// @param[out] errOut 误差**估计** = y₈ − y₅（长度 n；**非上界**）
/// @return XM_OK 成功；回调的非 XM_OK 原样传播；出现非有限值 ⇒ XM_NUMERIC
/// @note **每步消耗 11 次右端项求值**（阶段 2..12）；FSAL 的步末求值
///       f(t+h, y₈) 由调用方在**误差检验通过之后**单独发起 ⇒ 接受步 12 次、
///       拒步 11 次（18 篇 B-11 的「每步 12 次」口径）。
/// @note 误差估计的口径：`|y₈ − y₅|`（5 阶嵌入对）⇒ **局部阶 6 / 全局阶 5**
///       （实测，y' = −y 定步长）；步长控制的阶标度取 1/(p+1) = 1/6。
XmStatus Dop853Step(double t, const double* y, const double* k1, double h, XmOdeRhs rhs,
                    void* ud, int64_t n, double* yOut, double* kOut, double* errOut);

/// DOP853 的 7 阶稠密输出构造（连续延拓 CONTD8）
/// @param[in]  t      步起点时刻
/// @param[in]  h      步长（可有符号）
/// @param[in]  y0     步起点状态（长度 n）
/// @param[in]  y8     步末的 8 阶解（长度 n）
/// @param[in]  kStage 12 个阶段的导数（长度 12n；取自 Dop853Step 的 kOut）
/// @param[in]  kFsal  步末导数 f(t+h, y₈)（长度 n）
/// @param[in]  rhs    右端项回调
/// @param[in]  ud     回调上下文（原样回传）
/// @param[in]  n      分量数（> 0）
/// @param[out] cOut   8 个系数块（长度 8n，连续存放：C₁…C₈）
/// @return XM_OK 成功；回调的非 XM_OK 原样传播；出现非有限值 ⇒ XM_NUMERIC
/// @note **本函数消耗 3 次额外的右端项求值**（附加级 14/15/16）⇒ 稠密输出
///       **不作每步默认成本**（10 篇 §4.6）：只在事件定位需要与求解收尾时构造。
XmStatus Dop853DenseBuild(double t, double h, const double* y0, const double* y8,
                           const double* kStage, const double* kFsal, XmOdeRhs rhs, void* ud,
                           int64_t n, double* cOut);

/// DOP853 的求解循环（写出 `result`；失败时不写 `result` 的任何字段）
/// @param[in]  opt    选项与问题描述（已通过公共入口的入参校验）
/// @param[out] result 结果
/// @param[out] reason 停止原因（成功与失败都写）
/// @return XM_OK 成功；XM_CONVERGENCE 步数上限 / 步长下限；XM_NUMERIC 非有限值
/// @note 失败路径**不写 `result`**（22 篇 §3.1），但停止原因走独立诊断出参。
XmStatus SolveOdeDop853(const XmOdeOptions* opt, XmOdeResult* result, XmOdeStopReason* reason);

/// 步长控制器的**指数档**（阶标度的参数化；不是第二套控制器）
/// @note 因子 = safety · err^(−currentPow/rootDegree) · errPrev^(−historyPow/rootDegree)
///       ⇒ 两指数之和 = (currentPow + historyPow)/rootDegree = 1/(p+1)（10 篇 §4.6
///       的结构约束；p = 嵌入解的阶）。
/// @note **拒步路径的满阶指数分子随档走**（`fullOrderPow`）：拒步因子用
///       err^(−fullOrderPow/rootDegree) ⇒ 该分子必须**随档**给出（否则 ARK/IMEX
///       的 1/3 档会被套成 5/9）⇒ 它由**调用方**给出 ⇒ 控制器实现**逐位不变**。
struct StepExponents {
    int32_t rootDegree;   ///< 分数次幂的根次数 d（指数以 d 次根的整数幂表达）
    int32_t currentPow;   ///< 当前误差指数 k1 = currentPow / rootDegree
    int32_t historyPow;   ///< 历史误差指数 k2 = historyPow / rootDegree
    int32_t fullOrderPow; ///< 拒步路径的满阶指数分子：指数 = fullOrderPow / rootDegree
};

/// PI 步长控制因子（**接受步**路径；指数档由调用方给出）
/// @param[in]  err     当前步的**归一化**误差范数（> 0）
/// @param[in]  errPrev 上一步的归一化误差范数（<= 0 表示无历史 ⇒ 退化为比例控制）
/// @param[in]  ex      指数档
/// @param[out] factor  步长因子（> 0；恒 ∈ [0.2, 5.0]）
void StepControlFactorEx(double err, double errPrev, const StepExponents& ex, double* factor);

/// 拒步路径的步长缩放因子（**满阶**指数 1/(p+1)）
/// @param[in]  err    被拒步的归一化误差范数（> 1）
/// @param[in]  ex     指数档
/// @param[out] factor 步长因子（> 0；恒 ∈ [0.2, 5.0]）
void StepControlRejectFactorEx(double err, const StepExponents& ex, double* factor);

} /* namespace numeric */
} /* namespace xm */

#endif /* XMATH_NUMERIC_ODE_XMI_ODEDOP853_H */
