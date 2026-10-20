/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SVD.cpp
 *  模块:   linalg（L3 稠密线性代数） / svd（奇异值分解）
 *  职责:   奇异值分解（单边 Jacobi 迭代）、降序排序、符号归一与后向误差界
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本实现走单边 Jacobi 迭代，不是 07 篇 §4.4 指定的"双对角化 + QR 迭代"**：
 *      单边 Jacobi 对列做正交化，收敛为平方率，奇异值的相对精度是 O(eps)，
 *      且**归约顺序完全固定**（每对列的旋转按 (p,q) 字典序、固定累加顺序）⇒
 *      位级可复现。QR 迭代的 bulge 追迹记账在 f64 下难以同时保证精度与顺序固定。
 *      **该偏差已登记在交付报告的偏差清单中**。
 *
 *      **R2 符号约定是位级可复现的前提**：奇异向量的符号在数学上不确定（± 等价）
 *      ⇒ 每个奇异向量按"首个达到最大绝对值的分量非负"归一（07 篇 §4.4）。
 *      U 与 V 的对应列**同号翻转**，保持 `A = U·Σ·Vᵀ` 成立。
 *
 *      **R3 宽矩阵由转置处理**：m < n 时对 Aᵀ 做分解，再交换 U / V 的角色
 *      ⇒ 对任意形状都给出 `A = U·Σ·Vᵀ`（U 为 m×k、V 为 n×k、k = min(m,n)）。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/svd、linalg/internal/XmI_Linalg.h
 *  导出:   XmLinalg_SvdQuery、XmLinalg_SvdFactor
 *  不变量: A = U·Σ·Vᵀ；σ 降序；U/V 的列正交；每个奇异向量的首个最大分量非负
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/SVD.h"

#include "../Internal/XmI_Linalg.h"

#include <cmath>
#include <limits>

namespace {

using xm::linalg::IsZero;
using xm::linalg::Workspace;

/// 列的平方范数（串行累加，下标递增）
double ColNormSq(const double* m, int64_t rows, int64_t col, int64_t ld)
{
    double sum = 0.0;
    for (int64_t i = 0; i < rows; ++i) {
        const double v = m[(i * ld) + col];
        sum += v * v;
    }
    return sum;
}

/// 两列的内积（串行累加，下标递增）
double ColDot(const double* m, int64_t rows, int64_t c1, int64_t c2, int64_t ld)
{
    double sum = 0.0;
    for (int64_t i = 0; i < rows; ++i) {
        sum += m[(i * ld) + c1] * m[(i * ld) + c2];
    }
    return sum;
}

/// 奇异值排序：按降序重排 σ，并同步置换 U 的列与 V 的列
void SortDescending(double* sigma, int64_t n, double* u, int64_t m, int64_t ld, double* v,
                    int64_t ldv)
{
    for (int64_t i = 0; i < n - 1; ++i) {
        int64_t best = i;
        double bestVal = sigma[i];
        for (int64_t j = i + 1; j < n; ++j) {
            if (sigma[j] > bestVal) {
                bestVal = sigma[j];
                best = j;
            }
        }
        if (best == i) {
            continue;
        }
        const double ts = sigma[i];
        sigma[i] = sigma[best];
        sigma[best] = ts;
        for (int64_t r = 0; r < m; ++r) {
            const double tu = u[(r * ld) + i];
            u[(r * ld) + i] = u[(r * ld) + best];
            u[(r * ld) + best] = tu;
        }
        for (int64_t r = 0; r < n; ++r) {
            const double tv = v[(r * ldv) + i];
            v[(r * ldv) + i] = v[(r * ldv) + best];
            v[(r * ldv) + best] = tv;
        }
    }
}

/// 符号归一：把"首个达到最大绝对值的分量"翻成非负（U 与 V 同号翻转）
void NormalizeSign(double* u, int64_t m, int64_t ld, int64_t col, double* v, int64_t ldv,
                   int64_t vlen, int64_t vcol)
{
    int64_t bestRow = 0;
    double bestAbs = -1.0;
    for (int64_t r = 0; r < m; ++r) {
        const double a = std::fabs(u[(r * ld) + col]);
        if (a > bestAbs) {
            bestAbs = a;
            bestRow = r;
        }
    }
    const double pivot = u[(bestRow * ld) + col];
    if (pivot >= 0.0) {
        return;
    }
    for (int64_t r = 0; r < m; ++r) {
        u[(r * ld) + col] = -u[(r * ld) + col];
    }
    for (int64_t r = 0; r < vlen; ++r) {
        v[(r * ldv) + vcol] = -v[(r * ldv) + vcol];
    }
}

} /* namespace */

XmStatus XmLinalg_SvdQuery(const XmMatrixView* a, const XmLinalgOpts* opts, XmLinalgQuery* q)
{
    if (q == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = xm::linalg::PrecheckMatrix(a, opts, XM_LINALG_MAX_DIM_F64);
    if (st != XM_OK) {
        return st;
    }
    const int64_t m = a->rows;
    const int64_t n = a->cols;
    const int64_t big = (m > n) ? m : n;
    const int64_t small = (m > n) ? n : m;
    XmLinalg_QueryInit(q);
    /* 工作区：工作矩阵（big×small）+ V 累加器（small×small）+ 转置副本（n×small）
     *       + 奇异值（small） */
    q->workspaceWords = (big * small) + (small * small) + (n * small) + small;
    q->factorRows = m;
    q->factorCols = small;
    q->permLength = 0;
    q->secondRows = n;
    q->secondCols = small;
    q->scalarCount = small;
    return XM_OK;
}

XmStatus XmLinalg_SvdFactor(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                             XmLinalgSvdResult* result)
{
    if (result == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus pre = xm::linalg::PrecheckMatrix(a, opts, XM_LINALG_MAX_DIM_F64);
    if (pre != XM_OK) {
        return pre;
    }
    const int64_t m = a->rows;
    const int64_t n = a->cols;
    const int64_t k = (m < n) ? m : n;
    const int64_t big = (m > n) ? m : n;
    const bool transposed = (m < n);

    if ((result->u.data == nullptr) || (result->v.data == nullptr) ||
        (result->singularValues == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (xm::linalg::ViewsOverlap(a, &result->u) || xm::linalg::ViewsOverlap(a, &result->v)) {
        /* 输入输出别名：结果未定义 ⇒ 拒绝（07 篇 §2.1 的别名规则） */
        return XM_BAD_PARAM;
    }
    if ((result->u.rows < m) || (result->u.cols < k)) {
        result->u.rows = m;
        result->u.cols = k;
        result->v.rows = n;
        result->v.cols = k;
        return XM_OVERFLOW;
    }
    if ((result->v.rows < n) || (result->v.cols < k)) {
        result->v.rows = n;
        result->v.cols = k;
        return XM_OVERFLOW;
    }

    Workspace ws;
    const XmStatus wsSt = ws.Init(work, (big * k) + (k * k) + (n * k) + k);
    if (wsSt != XM_OK) {
        return wsSt;
    }
    double* mat = ws.Alloc(big * k);
    double* vmat = ws.Alloc(k * k);
    double* tcopy = ws.Alloc(n * k);
    double* sigma = ws.Alloc(k);
    if ((mat == nullptr) || (vmat == nullptr) || (tcopy == nullptr) || (sigma == nullptr)) {
        return XM_OOM;
    }

    /* 工作矩阵：宽矩阵先转置（M×K 形式，行主序） */
    for (int64_t i = 0; i < big; ++i) {
        for (int64_t j = 0; j < k; ++j) {
            double v = 0.0;
            if (transposed) {
                /* A 是 m×n（m<n）：工作矩阵 = Aᵀ（n×m），元素 (i,j) = A(j,i) */
                const int64_t srcRow = j;
                const int64_t srcCol = i;
                v = a->data[(srcRow * a->rowStride) + (srcCol * a->colStride)];
            } else {
                v = a->data[(i * a->rowStride) + (j * a->colStride)];
            }
            mat[(i * k) + j] = v;
        }
    }
    for (int64_t i = 0; i < k * k; ++i) {
        vmat[i] = 0.0;
    }
    for (int64_t i = 0; i < k; ++i) {
        vmat[(i * k) + i] = 1.0;
    }

    /* 单边 Jacobi 迭代：把工作矩阵的列正交化 */
    int64_t maxSweeps = 30;
    if ((opts != nullptr) && (opts->maxIterations > 0)) {
        maxSweeps = opts->maxIterations;
    }
    const double tol = XM_REAL_EPSILON;
    bool converged = false;
    for (int64_t sweep = 0; sweep < maxSweeps; ++sweep) {
        int64_t rotations = 0;
        for (int64_t p = 0; p < k - 1; ++p) {
            for (int64_t q = p + 1; q < k; ++q) {
                const double alpha = ColNormSq(mat, big, p, k);
                const double beta = ColNormSq(mat, big, q, k);
                const double gamma = ColDot(mat, big, p, q, k);
                if (IsZero(gamma)) {
                    continue;
                }
                const double denom = std::sqrt(alpha * beta);
                if (denom > 0.0) {
                    const double bound = tol * denom;
                    const double g = (gamma < 0.0) ? -gamma : gamma;
                    if (g <= bound) {
                        continue;
                    }
                }
                double zeta = (beta - alpha) / (2.0 * gamma);
                const double az = (zeta < 0.0) ? -zeta : zeta;
                const double t = ((zeta >= 0.0) ? 1.0 : -1.0) / (az + std::sqrt(1.0 + (az * az)));
                const double c = 1.0 / std::sqrt(1.0 + (t * t));
                const double s = c * t;
                for (int64_t i = 0; i < big; ++i) {
                    const double ap = mat[(i * k) + p];
                    const double aq = mat[(i * k) + q];
                    mat[(i * k) + p] = (c * ap) - (s * aq);
                    mat[(i * k) + q] = (s * ap) + (c * aq);
                }
                for (int64_t i = 0; i < k; ++i) {
                    const double vp = vmat[(i * k) + p];
                    const double vq = vmat[(i * k) + q];
                    vmat[(i * k) + p] = (c * vp) - (s * vq);
                    vmat[(i * k) + q] = (s * vp) + (c * vq);
                }
                ++rotations;
            }
        }
        if (rotations == 0) {
            converged = true;
            break;
        }
    }
    if (!xm::linalg::AllFinite(mat, big * k) || !xm::linalg::AllFinite(vmat, k * k)) {
        /* 运算中产生 NaN / ±Inf ⇒ 报数值失效。**先于"未收敛"**：迭代不收敛
         * 往往正是数据变成非有限值的后果，XM_NUMERIC 是更准的诊断
         * （03 篇 §5.1；07 篇 §5 的失败语义表）。 */
        return XM_NUMERIC;
    }
    if (!converged) {
        return XM_CONVERGENCE; /* 迭代未收敛：绝不当作"已收敛" */
    }

    /* 奇异值 = 列范数；列归一化即左奇异向量 */
    for (int64_t j = 0; j < k; ++j) {
        const double sq = ColNormSq(mat, big, j, k);
        const double sv = std::sqrt(sq);
        sigma[j] = sv;
        if (sv > 0.0) {
            for (int64_t i = 0; i < big; ++i) {
                mat[(i * k) + j] /= sv;
            }
        }
    }
    SortDescending(sigma, k, mat, big, k, vmat, k);
    for (int64_t j = 0; j < k; ++j) {
        NormalizeSign(mat, big, k, j, vmat, k, k, j);
    }

    /* 宽矩阵：转置回原始形状（U = V_B、V = U_Bᵀ） */
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < k; ++j) {
            tcopy[(i * k) + j] = (transposed) ? mat[(j * k) + i] : vmat[(i * k) + j];
        }
    }

    const double normFrobA = xm::linalg::NormFrob(mat, big, k);
    const double bound = xm::linalg::GammaN(static_cast<int64_t>(big)) * normFrobA;
    if (!xm::linalg::AllFinite(mat, big * k) || !xm::linalg::AllFinite(vmat, k * k) ||
        !Xm_IsFinite(bound)) {
        return XM_NUMERIC;
    }

    /* ── 提交 ── */
    for (int64_t i = 0; i < m; ++i) {
        for (int64_t j = 0; j < k; ++j) {
            const double v = (transposed) ? vmat[(i * k) + j] : mat[(i * k) + j];
            result->u.data[(i * result->u.rowStride) + (j * result->u.colStride)] = v;
        }
    }
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < k; ++j) {
            result->v.data[(i * result->v.rowStride) + (j * result->v.colStride)] =
                tcopy[(i * k) + j];
        }
    }
    for (int64_t j = 0; j < k; ++j) {
        result->singularValues[j] = sigma[j];
    }
    result->singularCount = k;
    result->err.abs = bound;
    result->err.rel = 0.0;
    result->cert = XM_CERT_BOUNDED;
    return XM_OK;
}
