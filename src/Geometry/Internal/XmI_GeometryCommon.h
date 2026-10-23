/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_GeometryCommon.h
 *  模块:   geometry（L10 计算几何） / internal（层内共用基元）
 *  职责:   谓词三段结构的共用骨架：指数守卫、误差传播、入参校验、结论写出
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **四个谓词共享同一套三段结构与同一套内部展开运算**（`txt/XMath/
 *      14_L10计算几何设计.md §2.3`）⇒ 骨架只写一份（01 篇 §7.2：共用助手必须
 *      提升到 Internal/ 私有头，不得各文件私持重复实现）。
 *
 *      **指数守卫是第一道门，不是最后一道**（14 篇 §4.3）：Shewchuk 原文自陈
 *      "does not address issues of overflow and underflow" ⇒ 输入指数越界时，
 *      展开算术的"不溢出/不下溢"前提被破坏 ⇒ 此时**先**查指数、越界即**诚实
 *      不判定**，绝不在前提被破坏的算术上取符号。
 *
 *      **误差传播用显式前向分析，不靠经验常数**：每个中间量同时携带"计算值"
 *      与"绝对误差上界"，加减乘各自按 IEEE-754 的舍入模型传播 ⇒ 快速路径的
 *      误差界是**可证明的上界**（而不是"大概够小"的经验值）。判据：|近似值|
 *      严格大于误差界 ⇒ 近似值的符号即真值的符号（03 篇 §3.1：上界是上界，
 *      不是估计值）。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/predicate（XmPredicateResult、XmPoint2）、core/precision、
 *          core/status、geometry/internal/expansion
 *  导出:   kExpoMin、kExpoMax、Approx、ApproxAdd、ApproxSub、ApproxMul、
 *          DiffApprox、BinaryExponent、ExponentInRange、ExponentsInRange、
 *          CheckPredicateArgs、ReportExpoOutOfRange、ExactPredicateFn、
 *          RunPredicateStages、MakeDiff、SetSingleExpansion、ExactCrossSign、
 *          ExactCompare
 *  不变量: ① Approx.e 恒为 |真值 - v| 的上界且非负；
 *          ② RunPredicateStages 返回时 cert == XM_CERT_INCONCLUSIVE ⇒ sign 恒为
 *          XM_GEOM_SIGN_UNKNOWN；③ 失败路径不写 out
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 层内共用基元）
 *============================================================================*/
#ifndef XMATH_GEOMETRY_INTERNAL_XMI_GEOMETRYCOMMON_H
#define XMATH_GEOMETRY_INTERNAL_XMI_GEOMETRYCOMMON_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Geometry/Predicate.h"

#include "Geometry/Internal/XmI_Expansion.h"

#include <cmath>
#include <cstdint>

namespace xm::geom {

/// 输入指数安全范围下界（14 篇 §4.3；出处：「`01_研究/02 篇 §L10`」误差保证行）
constexpr int kExpoMin = -142;

/// 输入指数安全范围上界（同上）
constexpr int kExpoMax = 201;

/**
 * @brief 带绝对误差界的中间量（快速路径的误差传播载体）。[INTERNAL]
 * @note `e` 是 |真值 - v| 的**上界**（03 篇 §3.1：上界不是估计值）。
 */
struct Approx {
    double v;  ///< 计算值
    double e;  ///< |真值 - v| 的绝对误差上界（>= 0）
};

/// 加法的误差传播：fl(a+b) 的舍入误差 <= u·|a+b|，再加两项各自的误差上界
inline Approx ApproxAdd(Approx a, Approx b)
{
    Approx r;
    r.v = a.v + b.v;
    /* |a+b| <= |a.v| + a.e + |b.v| + b.e（真值与计算值的差异计入） */
    r.e = a.e + b.e + kUnitRoundoff * (std::fabs(a.v) + a.e + std::fabs(b.v) + b.e);
    return r;
}

/// 减法的误差传播
inline Approx ApproxSub(Approx a, Approx b)
{
    Approx nb;
    nb.v = -b.v;
    nb.e = b.e;
    return ApproxAdd(a, nb);
}

/// 乘法的误差传播：E1（舍入）+ E2（相消放大，按各因子的误差线性传播）
inline Approx ApproxMul(Approx a, Approx b)
{
    Approx r;
    r.v = a.v * b.v;
    r.e = (a.e * std::fabs(b.v)) + (b.e * std::fabs(a.v)) + (a.e * b.e) +
          (kUnitRoundoff * std::fabs(a.v) * std::fabs(b.v));
    return r;
}

/// 差的误差传播（输入是**精确**的 double：一次舍入）
inline Approx DiffApprox(double a, double b)
{
    Approx r;
    r.v = a - b;
    r.e = kUnitRoundoff * (std::fabs(a) + std::fabs(b));
    return r;
}

/// 取 double 的二进制指数（无偏）；零返回 kExpoMin（零不参与乘积，无害）
/// @note 走**位型**而非 log2：位型判定在 GCC/Clang/MSVC 下逐位一致，且不受
///       优化选项影响（03 篇 §5.2 的同源纪律）。
int BinaryExponent(double x);

/// 全部坐标的指数是否落在安全范围 [kExpoMin, kExpoMax] 内
bool ExponentsInRange(const double* values, int count);

/**
 * @brief 单个坐标的指数是否落在安全范围 [kExpoMin, kExpoMax] 内。[INTERNAL]
 * @note **与 `ExponentsInRange` 是同一判据**（唯一实现点在这里）⇒ 逐坐标检查与
 *       批量检查的结论**恒一致**。
 * @note **为什么要单坐标版**：批量版要求"先把坐标收集成一个数组"⇒ 需要一块
 *       **与点数成正比**的堆缓冲 ⇒ 指数守卫本身就会因分配失败而失败（14 篇 §4.3
 *       的守卫是**精度**闸门，不该再叠一个**内存**闸门）。单坐标版让凸包 /
 *       Delaunay 的指数守卫**零堆分配**。
 */
inline bool ExponentInRange(double v)
{
    const int e = BinaryExponent(v);
    return ((e >= kExpoMin) && (e <= kExpoMax));
}

/// 谓词入参校验：指针、structSize、坐标有限性
/// @note NaN 与 ±Inf 一律判 XM_BAD_PARAM（14 篇 §5：NaN 是"调用方的数据坏了"；
///       Inf 无有限几何含义）。
inline XmStatus CheckPredicateArgs(const XmPredicateResult* out, const double* coords, int count)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmPredicateResult))) {
        return XM_BAD_PARAM;
    }
    for (int i = 0; i < count; ++i) {
        if (!Xm_IsFinite(coords[i])) {
            return XM_BAD_PARAM;
        }
    }
    return XM_OK;
}

/// 指数越界的统一处置：XM_OK + INCONCLUSIVE + EXPO_OUT_OF_RANGE
/// @note **这不是失败**（03 篇 §4.1）：调用成功，结果有效，只是判定不充分。
///       语义不随后端变化（横切-V 的球/区间后端不可用时同样如此）。
inline XmStatus ReportExpoOutOfRange(XmPredicateResult* out)
{
    out->sign = XM_GEOM_SIGN_UNKNOWN;
    out->cert = XM_CERT_INCONCLUSIVE;
    out->err.abs = 0.0;
    out->err.rel = 0.0;
    out->flags = XM_GEOM_FLAG_EXPO_OUT_OF_RANGE;
    out->exactOps = 0;
    return XM_OK;
}

/// 精确回退的上下文：谓词的输入坐标 + 精确回退的统计量
struct ExactCtx {
    const double* coords;  ///< 全部输入坐标（连续存放，按谓词的固定顺序）
    int coordCount;        ///< 坐标个数
    int64_t exactOps;      ///< 出参：精确回退所用的展开分量数
};

/// 精确回退的回调：返回精确符号（-1 / 0 / +1）；**不可判定**时返回 2
/// @note 返回 0 表示"判据精确为零"（退化），是**结论**而非失败。
using ExactPredicateFn = int (*)(void* ctx);

/// 谓词三段结构的统一骨架：① 快速路径 → ②③ 精确回退
/// @param[in]  approxVal 快速路径算出的判据近似值
/// @param[in]  approxErr 快速路径的**严格**绝对误差上界
/// @param[in]  exact     精确回退回调
/// @param[in]  ctx       精确回退的上下文
/// @param[out] out       结论（成功路径恒被写满）
/// @return 恒为 XM_OK：不可判定**不是**失败（03 篇 §4.1）。
/// @note 三段共用同一份展开算术：②（退化检测）与 ③（精确符号）在实现上同源，
///       区别只在结论的解释（精确零 ⇒ 退化；非零 ⇒ 精确符号）。
XmStatus RunPredicateStages(XmPredicateResult* out, double approxVal, double approxErr,
                             ExactPredicateFn exact, void* ctx);

/// 构造"精确的差"展开：out = a - b（精确）
inline void MakeDiff(double a, double b, Expansion* out)
{
    out->Clear();
    out->AddTwoSum(a, -b);
}

/// 把一个 double 置为**单分量**展开（用于向量的精确分量）
inline void SetSingleExpansion(double v, Expansion* out)
{
    out->Clear();
    out->SetSingle(v);
}

/// 精确的 2D 叉积**值**（展开）：out = ax·by − ay·bx（各分量为**精确展开**）
void ExactCross(const Expansion& ax, const Expansion& ay, const Expansion& bx, const Expansion& by,
                Expansion* out);

/// 精确的 2D 叉积符号：sign(ax·by − ay·bx)（各分量为**精确展开**）
/// @return -1 / 0 / +1；**不可判定**时返回 2（容量溢出 / 自洽自检不过）
/// @note 构造类入口（求交 / 包含）的**判定**必须精确 ⇒ 判据用展开算术求，
///       而不是用浮点叉积（后者在近平行时会错判）。
int ExactCrossSign(const Expansion& ax, const Expansion& ay, const Expansion& bx, const Expansion& by);

/// 精确比较：sign(a − b)（-1 / 0 / +1；不可判定时返回 2）
int ExactCompare(const Expansion& a, const Expansion& b);

}  // namespace xm::geom

#endif /* XMATH_GEOMETRY_INTERNAL_XMI_GEOMETRYCOMMON_H */
