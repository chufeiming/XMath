/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Residual.cpp
 *  模块:   optim（L5 优化） / residual（残差型诊断量与 KKT 残差的实现）
 *  职责:   残差量计算与 KKT 残差（活跃集 + 最小范数近似乘子）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 乘子是"近似乘子"，不是精确乘子**：活跃集按互补松弛的廉价近似确定
 *      （等式约束恒活跃；区间约束落在界上即活跃），激活集上的 λ 取**最小范数最小
 *      二乘**解（改写 Gram-Schmidt + 截断秩）⇒ `r_KKT` 的含义是"**接近驻点的
 *      程度**"，**不是**"到最优解的距离"（09 篇 §4.3）。
 *
 *      **R2 用 QR 而不是正规方程解最小二乘**：正规方程把条件数**平方**，在本库的
 *      "数值正确性优先于吞吐"原则（00 篇 §2 P2）下不可接受 ⇒ 改写 Gram-Schmidt
 *      正交化 + 回代；秩亏列按截断丢弃（对应"最小范数"的近似）。
 *
 *      **R3 残差量与误差型界是两个类型**：本文件产出的每一个量都是**残差型诊断
 *      量**，`err` 恒填 `+inf / +inf`（09 篇 §4.5）⇒ 调用方不会把"残差小"误读
 *      成"误差小"。
 *
 *      **R4 活跃集矩阵 B 改为"先数后配"的定长 Arena 缓冲**：原实现用
 *      `std::vector::push_back` **增长**（`-fno-exceptions` 下增长失败 ⇒ 进程终止，
 *      与 25 篇 §3 冲突）⇒ 改为先统计活跃约束个数 mA，再一次性取 `mA × n` 的
 *      缓冲 ⇒ ① 分配量有可证上界（mA ≤ max(n, m)），② 失败返回 `XM_OOM`，
 *      ③ 全程零 `std::vector`（28 篇 D-45 ③）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/precision、core/status、sparse/formats、optim/residual、
 *          optim/internal
 *  导出:   XmOptim_ComputeResidual、XmOptim_KktResidual
 *  不变量: ① 成功时 err 恒为 +inf / +inf；② 无约束时 kktResidual 恒等于
 *          ‖∇f(x)‖_inf；③ 失败路径不写 res / kkt / err（22 篇 §3.1）；
 *          ④ 分配失败恒返回 XM_OOM（绝不终止进程）
 *  线程:   immutable（纯函数；回调自身的线程安全由调用方负责）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev2  活跃集矩阵改为"先数后配"的定长 Arena 缓冲；梯度 / 约束值
 *                        向量改走 Core 的作用域 Arena（分配失败 ⇒ XM_OOM，绝不终止进程）
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第一批 —— 残差型诊断量与 KKT 残差）
 *============================================================================*/
#include "XMath/Optim/Residual.h"

#include "Optim/Internal/XmI_Optim.h"

#include <cmath>
#include <limits>

namespace {

/// QR 的秩截断阈值（相对）：对角元小于该倍数 × 原列范数 ⇒ 该列线性相关
constexpr double kRankTol = 1e-12;

/// 最小范数最小二乘的结果
struct MinNormSolution {
    double* lambda = nullptr;  ///< 乘子（长度 = 活跃项个数；内存归 Arena 所有）
    double residual = 0.0;      ///< ‖g + Bλ‖_inf
    double lambdaInf = 0.0;     ///< ‖λ‖_inf
};

/// 解 min ‖g + Bλ‖₂（B 为 n × mA，**列主序**存放）；返回最小范数近似解
/// @param[in]  arena 层内临时缓冲的持有者（分配失败 ⇒ XM_OOM）
/// @param[in]  b     活跃集矩阵（长度 = n × mA）
/// @param[in]  n     变量维数
/// @param[in]  mA    活跃约束条数
/// @param[in]  g     梯度（长度 = n）
/// @param[out] out   解（lambda 指向 arena 内的缓冲）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_OOM 分配失败（绝不终止进程）。
XmStatus SolveMinNorm(xm::optim::TempArena& arena, const double* b, int64_t n, int64_t mA,
                       const double* g, MinNormSolution* out)
{
    *out = MinNormSolution();
    double* lambda = nullptr;
    XmStatus st = arena.AllocDoubles(mA, &lambda);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    out->lambda = lambda;
    if (mA <= 0) {
        out->residual = xm::optim::InfNorm(g, n);
        out->lambdaInf = 0.0;
        return XM_OK;
    }

    /* 工作缓冲的规模：Q 为 n × mA，R 为 mA × mA（均为定长，无增长） */
    int64_t qCount = 0;
    st = xm::optim::CheckedCount(n, mA, &qCount);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int64_t rCount = 0;
    st = xm::optim::CheckedCount(mA, mA, &rCount);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    /* 改写 Gram-Schmidt：Q 列正交，R 上三角（R[row][col]，row <= col） */
    double* q = nullptr;
    st = arena.AllocDoubles(qCount, &q);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    double* r = nullptr;
    st = arena.AllocDoubles(rCount, &r);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    char* keep = nullptr;
    void* keepRaw = nullptr;
    st = arena.AllocRaw(mA, 1, &keepRaw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    keep = static_cast<char*>(keepRaw);
    double* v = nullptr;
    st = arena.AllocDoubles(n, &v);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    for (int64_t j = 0; j < mA; ++j) {
        double norm0 = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            const double bji = b[static_cast<size_t>(j) * static_cast<size_t>(n) + static_cast<size_t>(i)];
            norm0 += bji * bji;
            v[static_cast<size_t>(i)] = bji;
        }
        norm0 = std::sqrt(norm0);
        for (int64_t i = 0; i < j; ++i) {
            if (keep[static_cast<size_t>(i)] == 0) {
                continue;
            }
            double rij = 0.0;
            for (int64_t t = 0; t < n; ++t) {
                rij += q[static_cast<size_t>(i) * static_cast<size_t>(n) + static_cast<size_t>(t)] *
                       v[static_cast<size_t>(t)];
            }
            r[static_cast<size_t>(i) * static_cast<size_t>(mA) + static_cast<size_t>(j)] = rij;
            for (int64_t t = 0; t < n; ++t) {
                v[static_cast<size_t>(t)] -=
                    rij * q[static_cast<size_t>(i) * static_cast<size_t>(n) + static_cast<size_t>(t)];
            }
        }
        double rjj = 0.0;
        for (int64_t t = 0; t < n; ++t) {
            rjj += v[static_cast<size_t>(t)] * v[static_cast<size_t>(t)];
        }
        rjj = std::sqrt(rjj);
        r[static_cast<size_t>(j) * static_cast<size_t>(mA) + static_cast<size_t>(j)] = rjj;
        if ((norm0 <= 0.0) || (rjj <= kRankTol * norm0)) {
            /* 线性相关 ⇒ 该列丢弃（乘子取 0），对应"最小范数"的近似 */
            keep[static_cast<size_t>(j)] = 0;
            continue;
        }
        keep[static_cast<size_t>(j)] = 1;
        for (int64_t t = 0; t < n; ++t) {
            q[static_cast<size_t>(j) * static_cast<size_t>(n) + static_cast<size_t>(t)] =
                v[static_cast<size_t>(t)] / rjj;
        }
    }

    /* 右端项 b = −Qᵀg */
    double* rhs = nullptr;
    st = arena.AllocDoubles(mA, &rhs);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t j = 0; j < mA; ++j) {
        if (keep[static_cast<size_t>(j)] == 0) {
            continue;
        }
        double s = 0.0;
        for (int64_t t = 0; t < n; ++t) {
            s += q[static_cast<size_t>(j) * static_cast<size_t>(n) + static_cast<size_t>(t)] * g[t];
        }
        rhs[static_cast<size_t>(j)] = -s;
    }

    /* 回代 */
    for (int64_t j = mA - 1; j >= 0; --j) {
        if (keep[static_cast<size_t>(j)] == 0) {
            continue;
        }
        double s = rhs[static_cast<size_t>(j)];
        for (int64_t i = j + 1; i < mA; ++i) {
            if (keep[static_cast<size_t>(i)] == 0) {
                continue;
            }
            s -= r[static_cast<size_t>(j) * static_cast<size_t>(mA) + static_cast<size_t>(i)] *
                 out->lambda[static_cast<size_t>(i)];
        }
        out->lambda[static_cast<size_t>(j)] =
            s / r[static_cast<size_t>(j) * static_cast<size_t>(mA) + static_cast<size_t>(j)];
    }

    /* 残差直接由原矩阵累加（不经 QR 还原 ⇒ 不放大正交化误差） */
    double* acc = nullptr;
    st = arena.AllocDoubles(n, &acc);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t i = 0; i < n; ++i) {
        acc[static_cast<size_t>(i)] = g[i];
    }
    for (int64_t j = 0; j < mA; ++j) {
        if (keep[static_cast<size_t>(j)] == 0) {
            continue;
        }
        const double lj = out->lambda[static_cast<size_t>(j)];
        for (int64_t i = 0; i < n; ++i) {
            acc[static_cast<size_t>(i)] +=
                lj * b[static_cast<size_t>(j) * static_cast<size_t>(n) + static_cast<size_t>(i)];
        }
    }
    out->residual = xm::optim::InfNorm(acc, n);
    out->lambdaInf = xm::optim::InfNorm(out->lambda, mA);
    return XM_OK;
}

/// 判定变量 i 的边界约束是否活跃
bool IsActiveBound(const XmOptimProblem* p, const double* x, int64_t i)
{
    bool active = false;
    if (p->lb != nullptr) {
        const double scale = std::fmax(1.0, std::fabs(p->lb[i]));
        active = std::fabs(p->lb[i] - x[i]) <= XM_OPTIM_ACTIVE_TOL * scale;
    }
    if (!active && (p->ub != nullptr)) {
        const double scale = std::fmax(1.0, std::fabs(p->ub[i]));
        active = std::fabs(p->ub[i] - x[i]) <= XM_OPTIM_ACTIVE_TOL * scale;
    }
    return active;
}

/// 判定某条约束是否活跃
bool IsActiveConstraint(const XmOptimProblem* p, int64_t k, double ck)
{
    const bool hasLo = (p->cl != nullptr);
    const bool hasHi = (p->cu != nullptr);
    if (!hasLo && !hasHi) {
        return false;
    }
    if (hasLo && hasHi && (p->cl[k] == p->cu[k])) {
        /* 等式约束：满足（在容差内）即恒活跃 */
        const double scale = std::fmax(1.0, std::fabs(p->cl[k]));
        return std::fabs(ck - p->cl[k]) <= XM_OPTIM_ACTIVE_TOL * scale;
    }
    if (hasLo) {
        const double scale = std::fmax(1.0, std::fabs(p->cl[k]));
        if (std::fabs(ck - p->cl[k]) <= XM_OPTIM_ACTIVE_TOL * scale) {
            return true;
        }
    }
    if (hasHi) {
        const double scale = std::fmax(1.0, std::fabs(p->cu[k]));
        if (std::fabs(ck - p->cu[k]) <= XM_OPTIM_ACTIVE_TOL * scale) {
            return true;
        }
    }
    return false;
}

/// 构造活跃集矩阵 B（n × mA，列主序）；返回活跃项个数
/// @note **先数后配**：先统计活跃约束个数 mA，再一次性取 `mA × n` 的定长缓冲
///       ⇒ 分配量有可证上界（mA ≤ max(n, m)）且缓冲**不增长**（28 篇 D-45 ③）。
/// @param[in]  arena       层内临时缓冲的持有者
/// @param[in]  p           问题描述
/// @param[in]  x           当前点
/// @param[in]  c           归一后的约束值（长度 = m）
/// @param[out] bOut        B 的首地址（长度 = mA × n；归 arena 所有）
/// @param[out] mA          活跃项个数
/// @param[out] hasJacobian 0 = 一般非线性约束未提供雅可比（λ 只能取 0）
/// @param[out] evals       本次消耗的求值次数（可为 NULL）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_OOM 分配失败（绝不终止进程）。
XmStatus BuildActiveMatrix(xm::optim::TempArena& arena, const XmOptimProblem* p, const double* x,
                           const double* c, double** bOut, int64_t* mA, int64_t* hasJacobian,
                           int64_t* evals)
{
    *bOut = nullptr;
    *mA = 0;
    *hasJacobian = 1;
    const int64_t n = p->n;

    if (p->constraintKind == XM_CONSTR_NONE) {
        return XM_OK;
    }

    if (p->constraintKind == XM_CONSTR_BOUNDS) {
        /* 边界约束作用在变量本身 ⇒ 活跃项个数 ≤ n */
        int64_t count = 0;
        for (int64_t i = 0; i < n; ++i) {
            if (IsActiveBound(p, x, i)) {
                ++count;
            }
        }
        *mA = count;
        if (count == 0) {
            return XM_OK;
        }
        int64_t cells = 0;
        XmStatus st = xm::optim::CheckedCount(count, n, &cells);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        double* b = nullptr;
        st = arena.AllocDoubles(cells, &b);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        int64_t col = 0;
        for (int64_t i = 0; i < n; ++i) {
            if (!IsActiveBound(p, x, i)) {
                continue;
            }
            for (int64_t t = 0; t < n; ++t) {
                b[static_cast<size_t>(col) * static_cast<size_t>(n) + static_cast<size_t>(t)] =
                    (t == i) ? 1.0 : 0.0;
            }
            ++col;
        }
        *bOut = b;
        return XM_OK;
    }

    /* LINEAR / GENERAL：需要活跃约束的雅可比行 */
    double* jac = nullptr;
    if (p->constraintKind == XM_CONSTR_GENERAL) {
        if (p->constraint.jacobian == nullptr) {
            /* 无雅可比 ⇒ 无法构造 J ⇒ λ 只能取 0（残差偏保守，如实登记） */
            *hasJacobian = 0;
            return XM_OK;
        }
        int64_t jacCells = 0;
        XmStatus st = xm::optim::CheckedCount(p->m, n, &jacCells);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        st = arena.AllocDoubles(jacCells, &jac);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        const XmStatus js =
            p->constraint.jacobian(x, n, p->m, jac, p->constraint.userData);
        if (js != XM_OK) {
            return js;
        }
        if (evals != nullptr) {
            ++(*evals);
        }
    }

    /* 统计活跃约束个数（先数后配 ⇒ 分配量有可证上界 mA × n，mA ≤ m） */
    int64_t count = 0;
    for (int64_t k = 0; k < p->m; ++k) {
        if (IsActiveConstraint(p, k, c[k])) {
            ++count;
        }
    }
    *mA = count;
    if (count == 0) {
        return XM_OK;
    }

    int64_t cells = 0;
    XmStatus st = xm::optim::CheckedCount(count, n, &cells);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    double* b = nullptr;
    st = arena.AllocDoubles(cells, &b);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    double* row = nullptr;
    st = arena.AllocDoubles(n, &row);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    int64_t col = 0;
    for (int64_t k = 0; k < p->m; ++k) {
        if (!IsActiveConstraint(p, k, c[k])) {
            continue;
        }
        if (p->constraintKind == XM_CONSTR_LINEAR) {
            for (int64_t t = 0; t < n; ++t) {
                row[static_cast<size_t>(t)] = 0.0;
            }
            if (!xm::optim::SparseRow(p->A, k, row, n)) {
                return XM_UNSUPPORTED;
            }
        } else {
            for (int64_t t = 0; t < n; ++t) {
                row[static_cast<size_t>(t)] =
                    jac[static_cast<size_t>(k) * static_cast<size_t>(n) + static_cast<size_t>(t)];
            }
        }
        for (int64_t t = 0; t < n; ++t) {
            b[static_cast<size_t>(col) * static_cast<size_t>(n) + static_cast<size_t>(t)] =
                row[static_cast<size_t>(t)];
        }
        ++col;
    }
    *bOut = b;
    return XM_OK;
}

/// 由梯度、约束值与违反量算 KKT 残差
XmStatus ComputeKkt(xm::optim::TempArena& arena, const XmOptimProblem* p, const double* x,
                     const double* g, const double* c, double violation, double* kkt, int64_t* evals)
{
    const int64_t n = p->n;
    if (p->constraintKind == XM_CONSTR_NONE) {
        /* 无约束：λ 为空、v = 0 ⇒ r_KKT = ‖∇f‖_inf */
        *kkt = xm::optim::InfNorm(g, n);
        return XM_OK;
    }

    double* b = nullptr;
    int64_t mA = 0;
    int64_t hasJacobian = 1;
    const XmStatus st = BuildActiveMatrix(arena, p, x, c, &b, &mA, &hasJacobian, evals);
    if (st != XM_OK) {
        return st;
    }
    if ((mA <= 0) || (hasJacobian == 0)) {
        /* 无活跃约束或无法构造 J ⇒ λ = 0 ⇒ r_KKT = ‖∇f‖_inf + v */
        *kkt = xm::optim::InfNorm(g, n) + violation;
        return XM_OK;
    }
    MinNormSolution sol;
    const XmStatus ss = SolveMinNorm(arena, b, n, mA, g, &sol);
    if (!XM_SUCCEEDED(ss)) {
        return ss;
    }
    *kkt = sol.residual + sol.lambdaInf * violation + violation;
    return XM_OK;
}

} /* namespace */

extern "C" XmStatus XmOptim_KktResidual(const XmOptimProblem* p, const double* x, double* kkt,
                                        XmErrBound* err)
{
    if ((p == nullptr) || (x == nullptr) || (kkt == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmOptim_ValidateProblem(p);
    if (st != XM_OK) {
        return st;
    }
    if (!xm::optim::AllFinite(x, p->n)) {
        return XM_NUMERIC;
    }

    /* 梯度与约束值向量取自 Arena：分配失败 ⇒ XM_OOM（**不写 kkt**，22 篇 §3.1） */
    xm::optim::TempArena arena;
    double* g = nullptr;
    XmStatus gs = arena.AllocDoubles(p->n, &g);
    if (!XM_SUCCEEDED(gs)) {
        return gs;
    }
    XmErrBound gErr;
    gs = XmOptim_Gradient(&p->objective, x, p->n, g, &gErr);
    if (gs != XM_OK) {
        return gs;
    }

    double* c = nullptr;
    gs = arena.AllocDoubles(p->m > 0 ? p->m : 1, &c);
    if (!XM_SUCCEEDED(gs)) {
        return gs;
    }
    int64_t evals = 0;
    const XmStatus cs = xm::optim::ConstraintValuesOf(p, x, c, &evals);
    if (cs != XM_OK) {
        return cs;
    }
    const double violation = xm::optim::ViolationOf(p, x, c);

    double k = 0.0;
    const XmStatus ks = ComputeKkt(arena, p, x, g, c, violation, &k, &evals);
    if (ks != XM_OK) {
        return ks;
    }
    if (!xm::optim::AllFinite(&k, 1)) {
        return XM_NUMERIC;
    }

    *kkt = k;
    err->abs = std::numeric_limits<double>::infinity();
    err->rel = std::numeric_limits<double>::infinity();
    return XM_OK;
}

extern "C" XmStatus XmOptim_ComputeResidual(const XmOptimProblem* p, const double* x,
                                            const XmOptimHistory* h, XmOptimResidual* res,
                                            XmErrBound* err)
{
    if ((p == nullptr) || (x == nullptr) || (h == nullptr) || (res == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmOptim_ValidateProblem(p);
    if (st != XM_OK) {
        return st;
    }
    if (!xm::optim::StructSizeOk(h->structSize, sizeof(XmOptimHistory))) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::ReservedZero(h->reserved, 4)) {
        return XM_BAD_PARAM;
    }
    if ((h->iterations < 0) || (h->evaluations < 0)) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::AllFinite(x, p->n)) {
        return XM_NUMERIC;
    }

    int64_t evals = 0;

    /* ① 目标值 */
    double f = 0.0;
    XmStatus cs = p->objective.evaluate(x, p->n, &f, p->objective.userData);
    if (cs != XM_OK) {
        return cs;
    }
    ++evals;

    /* ② 梯度 */
    xm::optim::TempArena arena;
    double* g = nullptr;
    cs = arena.AllocDoubles(p->n, &g);
    if (!XM_SUCCEEDED(cs)) {
        return cs;
    }
    XmErrBound gErr;
    cs = XmOptim_Gradient(&p->objective, x, p->n, g, &gErr);
    if (cs != XM_OK) {
        return cs;
    }
    evals += (p->objective.gradSource == XM_GRAD_NUMERIC) ? p->n : 1;

    /* ③ 约束值与违反量 */
    double* c = nullptr;
    cs = arena.AllocDoubles(p->m > 0 ? p->m : 1, &c);
    if (!XM_SUCCEEDED(cs)) {
        return cs;
    }
    cs = xm::optim::ConstraintValuesOf(p, x, c, &evals);
    if (cs != XM_OK) {
        return cs;
    }
    const double violation = xm::optim::ViolationOf(p, x, c);

    /* ④ KKT 残差 */
    double kkt = 0.0;
    cs = ComputeKkt(arena, p, x, g, c, violation, &kkt, &evals);
    if (cs != XM_OK) {
        return cs;
    }
    if (!xm::optim::AllFinite(&f, 1) || !xm::optim::AllFinite(&kkt, 1)) {
        return XM_NUMERIC;
    }

    res->structSize = sizeof(XmOptimResidual);
    res->reason = XM_STOP_NONE;
    res->objective = f;
    res->gradInfNorm = xm::optim::InfNorm(g, p->n);
    res->stepNorm = h->stepNorm;
    res->fChange = h->fChange;
    res->kktResidual = kkt;
    res->feasibility = violation;
    res->iterations = h->iterations;
    res->evaluations = h->evaluations + evals;
    res->constrained = (p->constraintKind == XM_CONSTR_NONE) ? 0u : 1u;
    for (int64_t i = 0; i < 7; ++i) {
        res->reserved[i] = 0u;
    }

    err->abs = std::numeric_limits<double>::infinity();
    err->rel = std::numeric_limits<double>::infinity();
    return XM_OK;
}
