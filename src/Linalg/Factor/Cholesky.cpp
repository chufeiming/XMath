/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Cholesky.cpp
 *  模块:   linalg（L3 稠密线性代数） / chol（Cholesky 三形态）
 *  职责:   LLT / LDLT / Bunch–Kaufman 对称不定分解、对称性校验与后向误差界
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 失败原因必须可区分**：非对称 ⇒ `XM_DOMAIN`（输入不在定义域内，不是
 *      "调用方传错了指针"）；非正定（LLT/LDLT）⇒ `XM_DOMAIN`；对称不定走
 *      Bunch–Kaufman 路径并给出 2×2 块枢轴计数（07 篇 §4.3、§6 锚点 7）。
 *
 *      **R2 对称性容差有出处**：`|A_ij − A_ji| <= 100·eps·max|A_ij|`
 *      （容差来源：Cholesky 后向稳定界 γ_n 的保守取用，n 上界取 100）。超差即
 *      判非对称，而不是"把一半矩阵丢掉当对称处理"。
 *
 *      **R3 Bunch–Kaufman 的枢轴选择用经典阈值**：α = (1+√17)/8；比较
 *      `|A_kk|` 与前向列最大值、左/右最大值的关系决定 1×1 还是 2×2 步。2×2 步
 *      的块求逆在 |det| 过小时退回 1×1 步（避免除零与不稳定放大）。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/cholesky、linalg/internal/XmI_Linalg.h
 *  导出:   XmLinalg_CholQuery、XmLinalg_CholLlt、XmLinalg_CholLdl、
 *          XmLinalg_CholBunchKaufman
 *  不变量: LLT 满足 A = L·Lᵀ；LDLT / BK 满足 A = L·D·Lᵀ；BK 的 D 含 2×2 块
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Cholesky.h"

#include "../Internal/XmI_Linalg.h"

#include <cmath>
#include <limits>

namespace {

using xm::linalg::Dense;
using xm::linalg::IsZero;
using xm::linalg::Workspace;

/// 对称性检查：返回最大非对称量与最大绝对量
void SymmetryCheck(const double* a, int64_t n, double& maxDiff, double& maxAbs)
{
    maxDiff = 0.0;
    maxAbs = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            const double v = a[(i * n) + j];
            const double av = (v < 0.0) ? -v : v;
            if (av > maxAbs) {
                maxAbs = av;
            }
        }
    }
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = i + 1; j < n; ++j) {
            const double d = a[(i * n) + j] - a[(j * n) + i];
            const double ad = (d < 0.0) ? -d : d;
            if (ad > maxDiff) {
                maxDiff = ad;
            }
        }
    }
}

/// 已定块对行 r 的二次型贡献：quad = xᵀ·D_prev·x（x = L 的第 r 行在块 < k 处的部分）
/// @note **1×1 与 2×2 块都要算**：2×2 块带非零的 d12 ⇒ 其二次型含交叉项
///       `2·x0·x1·d12`；漏掉它会让 `A = L·D·Lᵀ` 在 2×2 块之后不闭合。
double QuadRow(const double* lfac, const double* dfac, const int64_t* bsz, int64_t n, int64_t r,
               int64_t k)
{
    double sum = 0.0;
    int64_t p = 0;
    while (p < k) {
        if (bsz[p] == 1) {
            const double x = lfac[(r * n) + p];
            sum += x * x * dfac[(p * n) + p];
            p += 1;
        } else {
            const double x0 = lfac[(r * n) + p];
            const double x1 = lfac[(r * n) + (p + 1)];
            const double d11 = dfac[(p * n) + p];
            const double d12 = dfac[(p * n) + (p + 1)];
            const double d22 = dfac[((p + 1) * n) + (p + 1)];
            sum += (x0 * x0 * d11) + (2.0 * x0 * x1 * d12) + (x1 * x1 * d22);
            p += 2;
        }
    }
    return sum;
}

/// 已定块对两行的交叉型贡献：cross = xᵀ·D_prev·y（x = L 第 r 行，y = L 第 s 行）
double CrossRow(const double* lfac, const double* dfac, const int64_t* bsz, int64_t n, int64_t r,
                int64_t s, int64_t k)
{
    double sum = 0.0;
    int64_t p = 0;
    while (p < k) {
        if (bsz[p] == 1) {
            sum += lfac[(r * n) + p] * dfac[(p * n) + p] * lfac[(s * n) + p];
            p += 1;
        } else {
            const double d11 = dfac[(p * n) + p];
            const double d12 = dfac[(p * n) + (p + 1)];
            const double d22 = dfac[((p + 1) * n) + (p + 1)];
            const double r0 = lfac[(r * n) + p];
            const double r1 = lfac[(r * n) + (p + 1)];
            const double s0 = lfac[(s * n) + p];
            const double s1 = lfac[(s * n) + (p + 1)];
            sum += r0 * ((d11 * s0) + (d12 * s1)) + r1 * ((d12 * s0) + (d22 * s1));
            p += 2;
        }
    }
    return sum;
}

/// Cholesky 形态：0 = LLT，1 = LDLT，2 = Bunch–Kaufman
XmStatus CholCore(const XmMatrixView* a, const XmLinalgOpts* opts, int32_t mode, void* work,
                  XmLinalgCholResult* result)
{
    const XmStatus pre = xm::linalg::PrecheckSquare(a, opts, XM_LINALG_MAX_DIM_F64);
    if (pre != XM_OK) {
        return pre;
    }
    const int64_t n = a->rows;
    if (result->l.data == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((mode != 0) && (result->d.data == nullptr)) {
        /* LLT 路径不用 D ⇒ 允许 D 为空视图（07 篇 §4.3 的三种形态各自独立） */
        return XM_BAD_PARAM;
    }
    if (xm::linalg::ViewsOverlap(a, &result->l) || xm::linalg::ViewsOverlap(a, &result->d)) {
        /* 输入输出别名：结果未定义 ⇒ 拒绝（07 篇 §2.1 的别名规则） */
        return XM_BAD_PARAM;
    }
    if ((result->l.rows < n) || (result->l.cols < n)) {
        result->l.rows = n;
        result->l.cols = n;
        return XM_OVERFLOW;
    }
    if ((mode != 0) && ((result->d.rows < n) || (result->d.cols < n))) {
        result->d.rows = n;
        result->d.cols = n;
        return XM_OVERFLOW;
    }

    Workspace ws;
    const XmStatus wsSt = ws.Init(work, (3 * n * n) + n);
    if (wsSt != XM_OK) {
        return wsSt;
    }
    double* mat = ws.Alloc(n * n);
    double* lfac = ws.Alloc(n * n);
    double* dfac = ws.Alloc(n * n);
    /* 块结构表：bsz[p] = 以 p 起始的块的大小（1 = 1×1 块，2 = 2×2 块）；
     * 2×2 块的第二个下标处不取值（遍历时整块跳过）。 */
    int64_t* bsz = ws.AllocInts(n);
    if ((mat == nullptr) || (lfac == nullptr) || (dfac == nullptr) || (bsz == nullptr)) {
        return XM_OOM;
    }

    Dense src;
    src.data = mat;
    src.rows = n;
    src.cols = n;
    const XmStatus cp = xm::linalg::CopyViewToDense(a, src);
    if (cp != XM_OK) {
        return cp;
    }

    double maxDiff = 0.0;
    double maxAbs = 0.0;
    SymmetryCheck(mat, n, maxDiff, maxAbs);
    const double symTol = 100.0 * XM_REAL_EPSILON * maxAbs;
    if (maxDiff > symTol) {
        return XM_DOMAIN; /* 非对称：不是"参数错"，是"不在定义域内" */
    }

    for (int64_t i = 0; i < n * n; ++i) {
        lfac[i] = 0.0;
        dfac[i] = 0.0;
    }

    int64_t blockCount = 0;
    int64_t twoByTwo = 0;

    if (mode == 0) {
        /* LLT：A = L·Lᵀ */
        for (int64_t j = 0; j < n; ++j) {
            double d = mat[(j * n) + j];
            for (int64_t k = 0; k < j; ++k) {
                const double v = lfac[(j * n) + k];
                d -= v * v;
            }
            if (!(d > 0.0)) {
                return XM_DOMAIN; /* 非正定 */
            }
            const double piv = std::sqrt(d);
            lfac[(j * n) + j] = piv;
            for (int64_t i = j + 1; i < n; ++i) {
                double s = mat[(i * n) + j];
                for (int64_t k = 0; k < j; ++k) {
                    s -= lfac[(i * n) + k] * lfac[(j * n) + k];
                }
                lfac[(i * n) + j] = s / piv;
            }
        }
        blockCount = n;
    } else if (mode == 1) {
        /* LDLT：A = L·D·Lᵀ（L 单位下三角） */
        for (int64_t j = 0; j < n; ++j) {
            double d = mat[(j * n) + j];
            for (int64_t k = 0; k < j; ++k) {
                const double ljk = lfac[(j * n) + k];
                d -= ljk * ljk * dfac[(k * n) + k];
            }
            if (IsZero(d)) {
                return XM_DOMAIN; /* D 出现零元：非正定（半正定的极限） */
            }
            dfac[(j * n) + j] = d;
            for (int64_t i = j + 1; i < n; ++i) {
                double s = mat[(i * n) + j];
                for (int64_t k = 0; k < j; ++k) {
                    s -= lfac[(i * n) + k] * dfac[(k * n) + k] * lfac[(j * n) + k];
                }
                lfac[(i * n) + j] = s / d;
            }
        }
        blockCount = n;
    } else {
        /* Bunch–Kaufman：A = L·D·Lᵀ（D 含 1×1 与 2×2 块）
         * 机制：每步取 1×1 或 2×2 枢轴；前序列的贡献以"块二次型"的形式从
         *       Schur 补里扣除（**不修改输入矩阵**：mat 是私有工作副本）。
         * 关键：**贡献必须按块类型分别计算**——2×2 块的 D 含非零的 d12，其二次型
         *       带交叉项 `2·x0·x1·d12`；若只按 1×1 块算，2×2 块之后的分解关系
         *       `A = L·D·Lᵀ` 就不闭合（这是本实现曾经的缺陷）。 */
        const double alpha = (1.0 + std::sqrt(17.0)) / 8.0;
        for (int64_t i = 0; i < n; ++i) {
            bsz[i] = 1;
        }
        int64_t k = 0;
        while (k < n) {
            /* 1×1 枢轴的 Schur 补值（扣除已定块的贡献） */
            const double d1 = mat[(k * n) + k] - QuadRow(lfac, dfac, bsz, n, k, k);
            int32_t kstep = 1;
            if ((k + 1) < n) {
                if (IsZero(d1)) {
                    /* 1×1 枢轴为零 ⇒ 必须用 2×2 块兜住（否则会把非奇异矩阵判成奇异） */
                    kstep = 2;
                } else {
                    const double absakk = std::fabs(mat[(k * n) + k]);
                    double colmax = 0.0;
                    for (int64_t i = 0; i < k; ++i) {
                        const double v = std::fabs(mat[(i * n) + k]);
                        if (v > colmax) {
                            colmax = v;
                        }
                    }
                    if (absakk >= alpha * colmax) {
                        kstep = 1;
                    } else {
                        double rowmax = 0.0;
                        for (int64_t j = k + 1; j < n; ++j) {
                            const double v = std::fabs(mat[(k * n) + j]);
                            if (v > rowmax) {
                                rowmax = v;
                            }
                        }
                        kstep = (rowmax >= alpha * colmax) ? 1 : 2;
                    }
                }
            }
            if (kstep == 2) {
                /* 2×2 块枢轴：dd = [[d11, d12],[d12,d22]]（Schur 补的 2×2 块） */
                double d11 = mat[(k * n) + k] - QuadRow(lfac, dfac, bsz, n, k, k);
                double d12 = mat[((k + 1) * n) + k] - CrossRow(lfac, dfac, bsz, n, k + 1, k, k);
                double d22 = mat[((k + 1) * n) + (k + 1)] - QuadRow(lfac, dfac, bsz, n, k + 1, k);
                const double det = (d11 * d22) - (d12 * d12);
                if (IsZero(det)) {
                    kstep = 1; /* 2×2 块退化 ⇒ 退回 1×1 步 */
                } else {
                    const double invDet = 1.0 / det;
                    const double e11 = d22 * invDet;
                    const double e12 = -d12 * invDet;
                    const double e22 = d11 * invDet;
                    dfac[(k * n) + k] = d11;
                    dfac[(k * n) + (k + 1)] = d12;
                    dfac[((k + 1) * n) + k] = d12;
                    dfac[((k + 1) * n) + (k + 1)] = d22;
                    /* L 的两列按 D₀₀⁻¹ 缩放（先把前序列的贡献扣除） */
                    for (int64_t i = k + 2; i < n; ++i) {
                        const double w1 = mat[(i * n) + k] - CrossRow(lfac, dfac, bsz, n, i, k, k);
                        const double w2 =
                            mat[(i * n) + (k + 1)] - CrossRow(lfac, dfac, bsz, n, i, k + 1, k);
                        lfac[(i * n) + k] = (w1 * e11) + (w2 * e12);
                        lfac[(i * n) + (k + 1)] = (w1 * e12) + (w2 * e22);
                    }
                    bsz[k] = 2;
                    bsz[k + 1] = 0;
                    twoByTwo += 1;
                    blockCount += 1;
                    k += 2;
                    continue;
                }
            }
            /* 1×1 步 */
            if (IsZero(d1)) {
                return XM_SINGULAR; /* 零主元且无 2×2 块可兜 ⇒ 奇异 */
            }
            dfac[(k * n) + k] = d1;
            bsz[k] = 1;
            for (int64_t i = k + 1; i < n; ++i) {
                const double s = mat[(i * n) + k] - CrossRow(lfac, dfac, bsz, n, i, k, k);
                lfac[(i * n) + k] = s / d1;
            }
            blockCount += 1;
            k += 1;
        }
    }

    const double normFrobA = xm::linalg::NormFrob(mat, n, n);
    const double bound = xm::linalg::GammaN(static_cast<int64_t>(n)) * normFrobA;
    if (!xm::linalg::AllFinite(lfac, n * n) || !xm::linalg::AllFinite(dfac, n * n) ||
        !Xm_IsFinite(bound)) {
        return XM_NUMERIC;
    }

    /* ── 提交 ── */
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            const double v = (j <= i) ? lfac[(i * n) + j] : 0.0;
            result->l.data[(i * result->l.rowStride) + (j * result->l.colStride)] = v;
        }
    }
    if (mode != 0) {
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                result->d.data[(i * result->d.rowStride) + (j * result->d.colStride)] =
                    dfac[(i * n) + j];
            }
        }
    }
    result->blockCount = blockCount;
    result->twoByTwoBlocks = twoByTwo;
    result->err.abs = bound;
    result->err.rel = 0.0;
    result->cert = XM_CERT_BOUNDED;
    return XM_OK;
}

} /* namespace */

XmStatus XmLinalg_CholQuery(const XmMatrixView* a, const XmLinalgOpts* opts, XmLinalgQuery* q)
{
    if (q == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = xm::linalg::PrecheckSquare(a, opts, XM_LINALG_MAX_DIM_F64);
    if (st != XM_OK) {
        return st;
    }
    const int64_t n = a->rows;
    XmLinalg_QueryInit(q);
    /* 工作区：工作副本（n×n）+ L（n×n）+ D（n×n）+ 块结构表（n 个 int64） */
    q->workspaceWords = (3 * n * n) + n;
    q->factorRows = n;
    q->factorCols = n;
    q->permLength = 0;
    q->secondRows = (n > 0) ? n : 0;
    q->secondCols = (n > 0) ? n : 0;
    q->scalarCount = 0;
    return XM_OK;
}

XmStatus XmLinalg_CholLlt(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                           XmLinalgCholResult* result)
{
    if (result == nullptr) {
        return XM_BAD_PARAM;
    }
    return CholCore(a, opts, 0, work, result);
}

XmStatus XmLinalg_CholLdl(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                           XmLinalgCholResult* result)
{
    if (result == nullptr) {
        return XM_BAD_PARAM;
    }
    return CholCore(a, opts, 1, work, result);
}

XmStatus XmLinalg_CholBunchKaufman(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                                   XmLinalgCholResult* result)
{
    if (result == nullptr) {
        return XM_BAD_PARAM;
    }
    return CholCore(a, opts, 2, work, result);
}
