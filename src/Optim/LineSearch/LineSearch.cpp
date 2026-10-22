/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   LineSearch.cpp
 *  模块:   optim（L5 优化） / linesearch（线搜索三形态的实现）
 *  职责:   Armijo 单调 / 强 Wolfe / 非单调 Armijo 的实现与抛物线插值
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 抛物线插值层内自实现**：二次模型的极小点求解在这里，不复用 L6 的插值
 *      设施（L6 在 L5 之后 ⇒ 复用即**向上依赖**，09 篇 §3 的依赖纪律）。
 *
 *      **R2 区间必须单调收缩**：抛物线候选若越界或不再收缩区间 ⇒ **退回二分** ⇒
 *      区间长度每轮至少减半 ⇒ 搜索必然终止（不会"无限细分"）。
 *
 *      **R3 非单调的参考水平由调用方给**：历史 φ 值存在 `opts->phiHistory` 里（本层
 *      不持有跨调用的可变状态 ⇒ 无静态全局可变状态）；历史为空 ⇒ 参考水平取 φ(0)
 *      ⇒ 退化为单调 Armijo。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、optim/linesearch、optim/internal
 *  导出:   XmOptim_LineSearch
 *  不变量: ① 成功返回的 α 满足对应形态的接受条件；② 触步长下界 ⇒ 返回
 *          XM_CONVERGENCE 且不写 result；③ 失败路径不写 result / err（22 篇 §3.1）
 *  线程:   immutable（纯函数；回调自身的线程安全由调用方负责）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev2  删除未使用的 <vector> 包含（本层零 std::vector：线搜索
 *                        全程只用标量与调用方缓冲，无需任何堆分配）
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第二批 —— 线搜索三形态的实现）
 *============================================================================*/
#include "XMath/Optim/LineSearch.h"

#include "Optim/Internal/XmI_Optim.h"

#include <cmath>
#include <limits>

namespace {

/// 二次模型的极小点：由 φ(0)、φ'(0)、φ(α) 拟合 q(α) = φ(0) + φ'(0)·α + c·α²
/// @return 候选步长；模型不是凸二次（c <= 0）时返回 0（调用方退回二分）
double ParabolicNext(double alpha, double phi0, double dphi0, double phi)
{
    const double a2 = alpha * alpha;
    if (!(a2 > 0.0)) {
        return 0.0;
    }
    const double c = (phi - phi0 - dphi0 * alpha) / a2;
    if (!(c > 0.0)) {
        return 0.0;
    }
    return -dphi0 / (2.0 * c);
}

} /* namespace */

extern "C" XmStatus XmOptim_LineSearch(const XmOptimLineSearchOpts* opts, XmOptimLineEval eval,
                                        void* userData, XmOptimLineSearchResult* result, XmErrBound* err)
{
    if ((opts == nullptr) || (eval == nullptr) || (result == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::StructSizeOk(opts->structSize, sizeof(XmOptimLineSearchOpts))) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::ReservedZero(opts->reserved, 7)) {
        return XM_BAD_PARAM;
    }
    if (opts->kind != XM_LS_ARMIJO && opts->kind != XM_LS_STRONG_WOLFE &&
        opts->kind != XM_LS_NONMONOTONE) {
        return XM_BAD_PARAM;
    }
    if (!(opts->c1 > 0.0) || !(opts->c1 < 1.0)) {
        return XM_BAD_PARAM;
    }
    /* c1、c2 的取值约束对三种形态**统一**（0 < c1 < c2 < 1）：c2 只在强 Wolfe 形态下
     * 参与接受条件，但**取值本身**在所有形态下受同一约束 ⇒ 调用方不必按形态切换
     * 参数口径（否则"同一组参数在一种形态下报错、另一种形态下不报错"）。 */
    if (!(opts->c2 > opts->c1) || !(opts->c2 < 1.0)) {
        return XM_BAD_PARAM;
    }
    if (!(opts->alphaMin > 0.0) || !(opts->alphaMax >= opts->alphaMin) || !(opts->alphaInit > 0.0)) {
        return XM_BAD_PARAM;
    }
    if (opts->maxIterations <= 0) {
        return XM_BAD_PARAM;
    }
    if ((opts->historyWindow < 0) || (opts->phiHistoryCount < 0)) {
        return XM_BAD_PARAM;
    }
    if ((opts->phiHistoryCount > 0) && (opts->phiHistory == nullptr)) {
        return XM_BAD_PARAM;
    }

    /* 探测 φ(0) 与 φ'(0)：三种形态的接受条件都要它们 */
    double phi0 = 0.0;
    double dphi0 = 0.0;
    XmStatus st = eval(0.0, &phi0, &dphi0, userData);
    if (st != XM_OK) {
        return st;
    }
    int64_t evals = 1;
    if (!xm::optim::AllFinite(&phi0, 1) || !xm::optim::AllFinite(&dphi0, 1)) {
        return XM_NUMERIC;
    }
    if (!(dphi0 < 0.0)) {
        /* 方向不是下降方向 ⇒ 接受条件没有意义（09 篇 §4.4 的 Armijo 条件含 φ'(0)） */
        return XM_BAD_PARAM;
    }

    /* 参考水平：单调 ⇒ φ(0)；非单调 ⇒ 最近 m 个历史 φ 值的最大值 */
    double refLevel = phi0;
    if ((opts->kind == XM_LS_NONMONOTONE) && (opts->phiHistory != nullptr) &&
        (opts->phiHistoryCount > 0)) {
        int64_t cnt = opts->phiHistoryCount;
        if ((opts->historyWindow > 0) && (cnt > opts->historyWindow)) {
            cnt = opts->historyWindow;
        }
        for (int64_t i = opts->phiHistoryCount - cnt; i < opts->phiHistoryCount; ++i) {
            const double h = opts->phiHistory[i];
            if (h > refLevel) {
                refLevel = h;
            }
        }
    }

    double alpha = opts->alphaInit;
    if (alpha > opts->alphaMax) {
        alpha = opts->alphaMax;
    }
    if (alpha < opts->alphaMin) {
        alpha = opts->alphaMin;
    }

    if (opts->kind == XM_LS_STRONG_WOLFE) {
        /* 强 Wolfe：区间收缩 + 抛物线候选（09 篇 §4.4） */
        double lo = 0.0;
        double hi = opts->alphaMax;
        bool hasHi = false;
        for (int64_t it = 0; it < opts->maxIterations; ++it) {
            double phi = 0.0;
            double dphi = 0.0;
            st = eval(alpha, &phi, &dphi, userData);
            if (st != XM_OK) {
                return st;
            }
            ++evals;
            if (!xm::optim::AllFinite(&phi, 1) || !xm::optim::AllFinite(&dphi, 1)) {
                return XM_NUMERIC;
            }
            const bool armijo = (phi <= phi0 + opts->c1 * alpha * dphi0);
            const bool curvature = (std::fabs(dphi) <= opts->c2 * std::fabs(dphi0));
            if (armijo && curvature) {
                result->structSize = sizeof(XmOptimLineSearchResult);
                result->converged = 1u;
                result->alpha = alpha;
                result->phi = phi;
                result->dphi = dphi;
                result->evaluations = evals;
                for (int64_t i = 0; i < 7; ++i) {
                    result->reserved[i] = 0u;
                }
                err->abs = std::numeric_limits<double>::infinity();
                err->rel = std::numeric_limits<double>::infinity();
                return XM_OK;
            }
            if (!armijo || (dphi >= 0.0)) {
                hi = alpha;
                hasHi = true;
            } else {
                lo = alpha;
            }
            double next = ParabolicNext(alpha, phi0, dphi0, phi);
            const double hiB = hasHi ? hi : opts->alphaMax;
            if (!(next > lo) || !(next < hiB)) {
                next = 0.5 * (lo + hiB);
            }
            if (!(next >= opts->alphaMin)) {
                return XM_CONVERGENCE;
            }
            alpha = next;
        }
        return XM_CONVERGENCE;
    }

    /* Armijo 单调 / 非单调 Armijo：回溯 + 抛物线候选 */
    for (int64_t it = 0; it < opts->maxIterations; ++it) {
        double phi = 0.0;
        double dphi = 0.0;
        st = eval(alpha, &phi, &dphi, userData);
        if (st != XM_OK) {
            return st;
        }
        ++evals;
        if (!xm::optim::AllFinite(&phi, 1) || !xm::optim::AllFinite(&dphi, 1)) {
            return XM_NUMERIC;
        }
        if (phi <= refLevel + opts->c1 * alpha * dphi0) {
            result->structSize = sizeof(XmOptimLineSearchResult);
            result->converged = 1u;
            result->alpha = alpha;
            result->phi = phi;
            result->dphi = dphi;
            result->evaluations = evals;
            for (int64_t i = 0; i < 7; ++i) {
                result->reserved[i] = 0u;
            }
            err->abs = std::numeric_limits<double>::infinity();
            err->rel = std::numeric_limits<double>::infinity();
            return XM_OK;
        }
        double next = ParabolicNext(alpha, phi0, dphi0, phi);
        if (!(next > opts->alphaMin) || !(next < alpha)) {
            next = 0.5 * alpha;
        }
        if (!(next >= opts->alphaMin)) {
            return XM_CONVERGENCE;
        }
        alpha = next;
    }
    return XM_CONVERGENCE;
}
