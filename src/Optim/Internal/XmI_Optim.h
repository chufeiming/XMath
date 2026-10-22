/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Optim.h
 *  模块:   optim（L5 优化） / internal（层内共享基元）
 *  职责:   版本化结构校验、预留区校验、稀疏矩阵行取值、复步长与中心差分梯度
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 共享助手上提为层内私有头**：版本化结构校验、稀疏矩阵行取值、复步长与
 *      中心差分梯度都被 ≥2 个实现文件使用 ⇒ 按 01 篇 §7.2 提升到本目录并加 `XmI`
 *      前缀，**禁止各文件私持重复实现**（两处实现必然漂移）。
 *
 *      **R2 复步长在本层自实现**：L6 在 L5 之后，复用 L6 的微分后端就是**向上依赖**
 *      ⇒ 复步长与中心差分都在这里实现（09 篇 §3 的依赖纪律）。
 *
 *      **R3 稀疏矩阵只按 CSR / CSC 读取**：本层**不实现**新的稀疏格式，只消费 L4
 *      已有的存储；不支持的格式一律返回 false ⇒ 调用方映射为 `XM_UNSUPPORTED`。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、sparse/formats
 *  导出:   xm::optim 命名空间下的层内共享助手（非公共面）
 *  不变量: ① 复步长的虚部步长恒为 kComplexStepH；② 稀疏矩阵行取值只写 out 的前 n 个
 *          元素，其余元素由调用方预先清零
 *  线程:   immutable（纯函数；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第一批 —— 层内共享基元）
 *============================================================================*/
#ifndef XMATH_OPTIM_INTERNAL_XMI_OPTIM_H
#define XMATH_OPTIM_INTERNAL_XMI_OPTIM_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Sparse/Formats.h"

#include "XMath/Optim/Constraint.h"
#include "XMath/Optim/Objective.h"

#include <cstdint>
#include <vector>

namespace xm {
namespace optim {

/// 复步长的虚部步长：截断 O(h²) ≈ 1e-60（远低于 eps ≈ 2.2e-16），且 h² 不下溢
/// @note 命名空间作用域的 `constexpr` 变量**自带内部链接**（C++17 起 constexpr 蕴含
///       const ⇒ 内部链接）⇒ **不需要** `inline`；写了 `inline` 反而会让只读常量表
///       失去门禁 L012 的豁免（该豁免按"声明以 const/constexpr 开头"识别）。
constexpr double kComplexStepH = 1e-30;

/// 中心差分的步长：截断 O(h²) ≈ 1e-10 相对、舍入 O(eps/h) ≈ 1e-11 相对
constexpr double kCentralDiffH = 1e-5;

/// "复步长与实步长不一致 ⇒ 目标函数不可解析"的相对阈值
constexpr double kNonAnalyticTol = 1e-5;

/// 中心差分自身舍入噪声的安全系数：噪声上界 ≈ eps·|f|/h，取 8 倍留足余量
constexpr double kFdNoiseFactor = 8.0;

/// 版本化结构的尺寸校验（22 篇 §2.1：接受 **大于等于** 当前尺寸的 structSize）
inline bool StructSizeOk(uint32_t given, uint32_t expected)
{
    return given >= expected;
}

/// 尾部预留区必须全为 0（22 篇 §2.1）；非 0 属调用方违约
inline bool ReservedZero(const uint8_t* reserved, int64_t count)
{
    for (int64_t i = 0; i < count; ++i) {
        if (reserved[i] != 0u) {
            return false;
        }
    }
    return true;
}

/// 向量是否全为有限值（NaN / Inf ⇒ 数值失效，03 篇 §5）
bool AllFinite(const double* v, int64_t n);

/// 无穷范数
double InfNorm(const double* v, int64_t n);

/// 稀疏矩阵的行取值（CSR / CSC）；不支持的格式或缺值 ⇒ 返回 false
/// @note out 的前 n 个元素由调用方预先清零；本函数只做累加
bool SparseRow(const XmSparseMatrix* a, int64_t row, double* out, int64_t n);

/// 稀疏矩阵与向量相乘（c = A x）；不支持的格式或缺值 ⇒ 返回 false
bool SparseMatVec(const XmSparseMatrix* a, const double* x, double* c, int64_t m, int64_t n);

/// 复步长梯度（层内自实现；虚部步长 kComplexStepH）
/// @param[out] evals 本次消耗的目标求值次数（成功时为 n）
XmStatus ComplexStepGradient(const XmOptimObjective* obj, const double* x, int64_t n, double* g,
                              int64_t* evals);

/// 中心差分梯度（仅用于"复步长与实步长是否一致"的非解析性探测）
/// @param[out] evals 本次消耗的目标求值次数
/// @param[out] valueScale 探测点上 |f| 的最大值（中心差分自身舍入噪声的尺度；可为 NULL）
XmStatus CentralDiffGradient(const XmOptimObjective* obj, const double* x, int64_t n, double* g,
                              int64_t* evals, double* valueScale);

/// 计算约束值向量（归一后的 c）；BOUNDS / NONE 形态下 c 无内容
/// @param[out] evals 本次消耗的约束求值次数（可为 NULL）
XmStatus ConstraintValuesOf(const XmOptimProblem* p, const double* x, double* c, int64_t* evals);

/// 由约束值与变量值计算最大约束违反量（c 在 BOUNDS / NONE 形态下可为 NULL）
double ViolationOf(const XmOptimProblem* p, const double* x, const double* c);

} /* namespace optim */
} /* namespace xm */

#endif /* XMATH_OPTIM_INTERNAL_XMI_OPTIM_H */
