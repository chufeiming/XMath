/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Rk45.cpp
 *  模块:   numeric（L6 数值方法） / ode（显式 Runge–Kutta 内核）
 *  职责:   Dormand–Prince 5(4) 单步推进：7 级 tableau、5 阶解与嵌入 4 阶解
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 用「嵌入对」而不是「步长差」估误差**：本步同时给出 5 阶解与 4 阶
 *      解，两者之差是误差的**估计**（O(h⁵)），比「一步 vs 两步」的差更省算力
 *      且更平滑。⚠ 估计的常数与真误差可差一个不可忽略的因子 ⇒ 它是**估计**
 *      不是上界（10 篇 §4.6）⇒ 走独立字段，`cert` 恒为 UNVERIFIED。
 *
 *      **R2 5 阶解的权就是 tableau 的最后一行**：Dormand–Prince 5(4) 的 b 系数
 *      与第 7 阶段的 a 系数重合 ⇒ 少一次级数累加，也少一处抄写错误的可能。
 *
 *      **R3 固定求和顺序**：每个分量的 7 项累加按阶段次序固定 ⇒ 同一输入逐位
 *      可复现（03 篇 §6.2）。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/ode、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::Rk45Step
 *  不变量: 每步消耗 7 次右端项求值；5 阶解与 4 阶解之差逐分量有限
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O604：L6 数值方法层首批落地）
 *============================================================================*/

#include "XMath/Numeric/Ode.h"


#include <cmath>
#include <cstdint>
#include "../Internal/XmI_Numeric.h"

namespace xm {
namespace numeric {

namespace {

/// Dormand–Prince 5(4) 的级节点（7 级）
constexpr double kC[7] = {0.0, 1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0, 1.0};

/// tableau 的 a 系数（行 = 阶段，列 = 先行级）
constexpr double kA[7][7] = {
    {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
    {1.0 / 5.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
    {3.0 / 40.0, 9.0 / 40.0, 0.0, 0.0, 0.0, 0.0, 0.0},
    {44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0, 0.0, 0.0, 0.0, 0.0},
    {19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0, 0.0, 0.0, 0.0},
    {9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0, 0.0,
     0.0},
    {35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0, 0.0},
};

/// 4 阶解的权（嵌入低阶解）
constexpr double kBStar[7] = {5179.0 / 57600.0, 0.0, 7571.0 / 16695.0, 393.0 / 640.0,
                              -92097.0 / 339200.0, 187.0 / 2100.0, 1.0 / 40.0};

} /* namespace */

XmStatus Rk45Step(double t, const double* y, double h, XmOdeRhs rhs, void* ud, int64_t n,
                  double* yOut, double* kOut, double* errOut)
{
    if ((y == nullptr) || (yOut == nullptr) || (kOut == nullptr) || (errOut == nullptr) ||
        (rhs == nullptr) || (n < 1)) {
        return XM_BAD_PARAM;
    }
    double* k = kOut;      /* 7×n 的阶段导数 */
    double* yStage = errOut; /* 暂借：第 i 阶段的中间状态（长度 n） */
    XmStatus st = rhs(t, y, k, ud);
    if (st != XM_OK) {
        return st;
    }
    for (int64_t i = 1; i < 7; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (int64_t s = 0; s < i; ++s) {
                sum += kA[i][s] * k[(s * n) + j];
            }
            yStage[j] = y[j] + (h * sum);
        }
        st = rhs(t + (kC[i] * h), yStage, k + (i * n), ud);
        if (st != XM_OK) {
            return st;
        }
    }
    for (int64_t j = 0; j < n; ++j) {
        double sum5 = 0.0;
        double sum4 = 0.0;
        for (int64_t s = 0; s < 7; ++s) {
            sum5 += kA[6][s] * k[(s * n) + j];
            sum4 += kBStar[s] * k[(s * n) + j];
        }
        const double y5 = y[j] + (h * sum5);
        const double y4 = y[j] + (h * sum4);
        yOut[j] = y5;
        errOut[j] = y5 - y4;  /* 误差**估计**（非上界） */
        if (!Xm_IsFinite(y5) || !Xm_IsFinite(errOut[j])) {
            return XM_NUMERIC;
        }
    }
    return XM_OK;
}

} /* namespace numeric */
} /* namespace xm */
