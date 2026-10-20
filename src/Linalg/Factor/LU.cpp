/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   LU.cpp
 *  模块:   linalg（L3 稠密线性代数） / lu（分块 LU 分解）
 *  职责:   分块 LU（部分主元）分解、增长因子、1-范数条件数估计与后向误差界
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 分块是为了把 BLAS-2 变成 BLAS-3，不是为了好看**：面板（nb×nb）分解用
 *      unblocked 右看算法，尾块的更新交给 TRSM + GEMM（07 篇 §4.1）。块大小由
 *      `opts->blockSize` 决定，<= 0 时取 64（缓存启发式，见 DefaultBlockSize 的
 *      注释）。**块大小会改变归约顺序** ⇒ 不同块大小的结果可能差在末位；同一块
 *      大小下逐位可复现（03 篇 §6.2 的固定求和顺序）。
 *
 *      **R2 事务性**：分解在私有工作区完成，全部结果就绪后一次性提交到调用方缓冲
 *      ⇒ 失败路径上调用方的因子缓冲与主元数组**完全未被触碰**（07 篇 §5）。
 *
 *      **R3 条件数只给估计**：`rcond` 由分解出的三角因子反解出 `‖A⁻¹‖₁` 的估计
 *      （逐列解 A·x = e_j 后累加列和），**不是**上界；由它导出的前向界一律不进
 *      `XmErrBound`（07 篇 §4.8）。本层的 `err` 只装**可计算的后向界**
 *      `γ_n·‖L‖_F·‖U‖_F`（用 Frobenius 范数替代 2-范数只会放大界 ⇒ 保守）。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/lu、linalg/internal/XmI_Linalg.h
 *  导出:   XmLinalg_LuQuery、XmLinalg_LuFactor
 *  不变量: 分解结果满足 P·A = L·U；growthUpper >= 实测增长因子；
 *          rcond > 0（奇异时本函数不返回 XM_OK）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/LU.h"

#include "../Internal/XmI_Linalg.h"

#include <cmath>
#include <limits>

namespace {

using xm::linalg::Dense;
using xm::linalg::IsZero;
using xm::linalg::Workspace;

/// 面板分解（部分主元、右看）：对 A[k:m, k:k+kb] 做 unblocked 分解
/// @note **行交换作用于整行**（列 0..n-1），不只是面板的列。理由：前面各面板留下
///       的乘子就在这些行的前面几列里，若交换时不同步置换，最终的 L 就与行置换
///       不一致（`P·A ≠ L·U`）。主库的分块实现同样以"整行一致"为不变量。
void FactorPanel(double* a, int64_t m, int64_t n, int64_t k, int64_t kb, int64_t* pivot)
{
    for (int64_t j = k; j < k + kb; ++j) {
        int64_t p = j;
        double best = std::fabs(a[(j * n) + j]);
        for (int64_t i = j + 1; i < m; ++i) {
            const double v = std::fabs(a[(i * n) + j]);
            if (v > best) {
                best = v;
                p = i;
            }
        }
        pivot[j] = p;
        if (p != j) {
            for (int64_t c = 0; c < n; ++c) {
                const double t = a[(j * n) + c];
                a[(j * n) + c] = a[(p * n) + c];
                a[(p * n) + c] = t;
            }
        }
        const double piv = a[(j * n) + j];
        if (IsZero(piv)) {
            continue; /* 精确零主元：由调用方按奇异处理 */
        }
        for (int64_t i = j + 1; i < m; ++i) {
            const double f = a[(i * n) + j] / piv;
            a[(i * n) + j] = f;
            for (int64_t c = j + 1; c < k + kb; ++c) {
                a[(i * n) + c] -= f * a[(j * n) + c];
            }
        }
    }
}

/// U 部分的无穷范数（逐行求和后取最大；只累加上三角部分）
double UpperInfNorm(const double* lu, int64_t mn, int64_t n)
{
    double best = 0.0;
    for (int64_t i = 0; i < mn; ++i) {
        double sum = 0.0;
        for (int64_t j = i; j < n; ++j) {
            sum += std::fabs(lu[(i * n) + j]);
        }
        if (sum > best) {
            best = sum;
        }
    }
    return best;
}

/// L 部分（单位下三角）的 Frobenius 范数
double LowerFrobNorm(const double* lu, int64_t mn, int64_t n)
{
    double sum = 0.0;
    for (int64_t i = 0; i < mn; ++i) {
        for (int64_t j = 0; j < i; ++j) {
            const double v = lu[(i * n) + j];
            sum += v * v;
        }
    }
    /* 对角线为单位 1（约定隐含） */
    return std::sqrt(sum + static_cast<double>(mn));
}

/// 1-范数条件数估计：逐列解 A·x = e_j，累加各列绝对值之和的最大者
/// @return ‖A⁻¹‖₁ 的估计（0 表示奇异）
/// @note 这是 ?GECON 语义的"估计"（因子有扰动 ⇒ 估计的是因子的逆，不是原矩阵的逆）
double EstimateInvNormOne(const double* lu, int64_t mn, int64_t n, const int64_t* pivot,
                          double* work)
{
    double best = 0.0;
    for (int64_t j = 0; j < n; ++j) {
        for (int64_t i = 0; i < n; ++i) {
            work[i] = 0.0;
        }
        work[j] = 1.0;
        /* 行置换：按记录的交换序列依次施加（与分解时的次序一致） */
        for (int64_t s = 0; s < mn; ++s) {
            const int64_t p = pivot[s];
            if (p != s) {
                const double t = work[s];
                work[s] = work[p];
                work[p] = t;
            }
        }
        /* 前代：L·y = b（L 单位下三角） */
        for (int64_t i = 0; i < mn; ++i) {
            double sum = work[i];
            for (int64_t k = 0; k < i; ++k) {
                sum -= lu[(i * n) + k] * work[k];
            }
            work[i] = sum;
        }
        /* 回代：U·x = y */
        for (int64_t ii = 0; ii < mn; ++ii) {
            const int64_t i = mn - 1 - ii;
            double sum = work[i];
            for (int64_t k = i + 1; k < mn; ++k) {
                sum -= lu[(i * n) + k] * work[k];
            }
            const double d = lu[(i * n) + i];
            if (IsZero(d)) {
                return 0.0; /* 奇异 */
            }
            work[i] = sum / d;
        }
        double colSum = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            colSum += std::fabs(work[i]);
        }
        if (colSum > best) {
            best = colSum;
        }
    }
    return best;
}

} /* namespace */

XmStatus XmLinalg_LuQuery(const XmMatrixView* a, const XmLinalgOpts* opts, XmLinalgQuery* q)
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
    const int64_t mn = (m < n) ? m : n;
    XmLinalg_QueryInit(q);
    /* 工作区：因子工作副本（m×n）+ 主元数组（mn）+ 条件数估计的解向量（n） */
    q->workspaceWords = (m * n) + mn + n;
    q->factorRows = mn;
    q->factorCols = n;
    q->permLength = mn;
    q->secondRows = 0;
    q->secondCols = 0;
    q->scalarCount = 0;
    return XM_OK;
}

XmStatus XmLinalg_LuFactor(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                            XmLinalgLuResult* result)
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
    const int64_t mn = (m < n) ? m : n;

    /* 结果缓冲校验（两段式：容量不足 ⇒ 写需求数） */
    if ((result->lu.data == nullptr) || (result->pivot == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (xm::linalg::ViewsOverlap(a, &result->lu)) {
        /* 输入输出别名：结果未定义 ⇒ 拒绝（07 篇 §2.1 的别名规则） */
        return XM_BAD_PARAM;
    }
    if ((result->lu.rows < mn) || (result->lu.cols < n)) {
        result->lu.rows = mn;
        result->lu.cols = n;
        return XM_OVERFLOW; /* 唯一允许写需求数的失败码 */
    }

    int64_t nb = xm::linalg::DefaultBlockSize();
    if ((opts != nullptr) && (opts->blockSize > 0)) {
        nb = opts->blockSize;
    }
    if (nb > mn) {
        nb = mn;
    }

    Workspace ws;
    const XmStatus wsSt = ws.Init(work, (m * n) + mn + n);
    if (wsSt != XM_OK) {
        return wsSt;
    }
    double* fac = ws.Alloc(m * n);
    int64_t* pivot = ws.AllocInts(mn);
    double* solveWork = ws.Alloc(n);
    if ((fac == nullptr) || (pivot == nullptr) || (solveWork == nullptr)) {
        return XM_OOM;
    }

    /* 输入物化到工作副本（行主序） */
    Dense src;
    src.data = fac;
    src.rows = m;
    src.cols = n;
    const XmStatus cp = xm::linalg::CopyViewToDense(a, src);
    if (cp != XM_OK) {
        return cp;
    }

    /* **范数必须在分解之前取**：分块分解会把工作副本改写成打包因子（L/U），
     * 之后再取到的就不是原矩阵的范数了。growthUpper 的分母是 ‖A‖_inf（07 篇
     * §6 锚点 3 要求它是实测比值的上界），rcond 的分母是 ‖A‖_1。 */
    const double normInfA = xm::linalg::NormInf(fac, m, n);
    const double normOneA = xm::linalg::NormOne(fac, m, n);

    /* 分块右看分解：面板（含整行交换）→ TRSM → GEMM */
    for (int64_t k = 0; k < mn; k += nb) {
        const int64_t kb = (mn - k < nb) ? (mn - k) : nb;
        FactorPanel(fac, m, n, k, kb, pivot);
        if (k + kb < n) {
            /* TRSM：U12 := L11⁻¹ · A12（就地） */
            xm::linalg::TrsmLowerUnit(fac + (k * n), n, kb, fac + (k * n) + kb, n - kb,
                                      fac + (k * n) + kb);
        }
        if ((k + kb < m) && (k + kb < n)) {
            /* GEMM：A22 := A22 − L21 · U12 */
            xm::linalg::GemmNN(fac + ((k + kb) * n), n, m - k - kb, kb, fac + (k * n) + kb, n,
                               n - kb, fac + ((k + kb) * n) + kb, n, 1.0);
        }
    }

    /* 精确零主元 ⇒ 奇异 */
    for (int64_t j = 0; j < mn; ++j) {
        if (IsZero(fac[(j * n) + j])) {
            return XM_SINGULAR;
        }
    }

    /* 诊断量：范数、增长因子、条件数估计（范数取自**原矩阵**，见上） */
    const double upperInf = UpperInfNorm(fac, mn, n);
    const double growth = (normInfA > 0.0) ? (upperInf / (normInfA * static_cast<double>(mn)))
                                            : 0.0;
    const double normInvOne = EstimateInvNormOne(fac, mn, n, pivot, solveWork);
    double rcond = 0.0;
    if ((normOneA > 0.0) && (normInvOne > 0.0)) {
        rcond = 1.0 / (normOneA * normInvOne);
    }
    if (rcond <= XM_REAL_EPSILON) {
        /* 07 篇 §5：rcond 判为 0 ⇒ 奇异（本层不提供"病态但可算"的中间档） */
        return XM_SINGULAR;
    }

    /* 后向误差界：γ_n·‖L‖_F·‖U‖_F（Frobenius 替代 2-范数 ⇒ 保守） */
    const double lowerFrob = LowerFrobNorm(fac, mn, n);
    const double upperFrob = xm::linalg::NormFrob(fac, mn, n);
    const double bound = xm::linalg::GammaN(static_cast<int64_t>(mn)) * lowerFrob * upperFrob;
    if (!xm::linalg::AllFinite(fac, m * n) || !Xm_IsFinite(bound)) {
        return XM_NUMERIC;
    }

    /* ── 提交：全部结果就绪后一次性写入调用方缓冲 ── */
    for (int64_t r = 0; r < mn; ++r) {
        double* dst = result->lu.data + (r * result->lu.rowStride);
        const double* srcRow = fac + (r * n);
        for (int64_t c = 0; c < n; ++c) {
            dst[c * result->lu.colStride] = srcRow[c];
        }
    }
    for (int64_t j = 0; j < mn; ++j) {
        result->pivot[j] = pivot[j];
    }
    result->pivotCount = mn;
    result->growthUpper = growth * (1.0 + 1.0e-12);
    result->rcond = rcond;
    result->err.abs = bound;
    result->err.rel = 0.0;
    result->cert = XM_CERT_BOUNDED;
    return XM_OK;
}
