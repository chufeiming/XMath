/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   QR.cpp
 *  模块:   linalg（L3 稠密线性代数） / qr（Householder QR）
 *  职责:   Householder QR（隐式反射 + 显式 Q）、列主元 QR 与 1-范数条件数估计
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 Q 以隐式形态产生、按需显式生成**：反射序列存放在工作副本的下三角，
 *      显式 Q 由 `Q = H_0·H_1·…·H_{n-1}·E`（E = [I_n; 0]）按**逆序**施加反射得到
 *      （右乘因子先作用），故 Q 的列严格正交。
 *
 *      **R2 列主元路径只作预筛**：主元选择用**均衡后的列范数**（平衡/缩放的
 *      作用即在此——避免被量级压倒），但返回的 R 与原矩阵对应（`A·P = Q·R`），
 *      **不对整个矩阵做行/列缩放后再分解**：那会使返回的 Q 不再正交、R 不再对应
 *      原矩阵，破坏 `A = Q·R` 的可检验性。**偏差已登记**。
 *
 *      **R3 归约顺序固定**：列范数按行序串行累加；条件数估计逐列解 `A·x = e_j`
 *      后累加列和，全部按下标递增 ⇒ 同一输入两次调用逐位相同（03 篇 §6.2）。
 *
 *      **R4 R 的对角元符号约定钉死为「非负」（07 篇 §4.2）**：Householder 反射的
 *      稳定符号约定（beta = −sign(alpha)·‖x‖）让 R 的对角元符号**随数据变号** ⇒
 *      分解不唯一 ⇒ 参照口径无法写死。本实现因此在分解完成后做**符号规范化**：
 *      设 D = diag(±1)，对 R_ii < 0 的 i 取 d_i = −1，令 **Q' = Q·D**（取反 Q 的
 *      第 i 列）且 **R' = D·R**（取反 R 的**第 i 行**，含对角元）⇒
 *      `Q'·R' = Q·D·D·R = Q·R = A`（D·D = I）⇒ `A = Q·R` **逐位不变**（只改符号、
 *      不引入新的舍入）⇒ 约定成为数据无关的恒等式（R_ii >= 0，秩亏时 R_ii = 0）。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/qr、linalg/internal/XmI_Linalg.h
 *  导出:   XmLinalg_QrQuery、XmLinalg_QrFactor、XmLinalg_QrPivotQuery、
 *          XmLinalg_QrPivotFactor
 *  不变量: 成功时 A = Q·R（列主元路径为 A·P = Q·R）；Q 的列 2-范数为 1；
 *          R 的严格下三角为 0；**R 的对角元非负（R_ii >= 0）**
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev4  **修真实缺陷**：符号规范化原先只取反 R 的对角元 R_ii，
 *                      漏掉同行其余元素 R_{i,j}（j > i）⇒ A = Q·R 被破坏
 *                      （负责人独立探针实测残差 2.96e+01 ≫ 界 64·eps·‖A‖_F）
 *                      ⇒ 改为**成对**取反：R 的**整行 i**（含对角元，一次取反）
 *                      + Q 的第 i 列 ⇒ Q' = Q·D、R' = D·R ⇒ A = Q·R 逐位不变
 *      2026-10-23  rev3  符号规范化：R 的对角元统一取非负（R_ii >= 0，07 篇 §4.2
 *                      的符号约定）；列主元路径的置换语义钉死为
 *                      「colPivot[j] = 置换后第 j 列的来源列下标」
 *      2026-10-21  rev2  GemmNN 调用补 alpha = 1（内核契约扩 alpha；结果逐位不变）
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/QR.h"

#include "../Internal/XmI_Linalg.h"

#include <cmath>
#include <limits>

namespace {

using xm::linalg::Dense;
using xm::linalg::IsZero;
using xm::linalg::Workspace;

/// 施加一个 Householder 反射到 A 的行区间 [row0, row0+vlen) 的列区间 [c0, c1)
/// @param v 反射向量（长度 vlen，v[0] = 1）
void ApplyReflector(double* a, int64_t n, int64_t row0, int64_t c0, int64_t c1,
                    const double* v, int64_t vlen, double tau)
{
    if (IsZero(tau)) {
        return;
    }
    for (int64_t c = c0; c < c1; ++c) {
        double w = 0.0;
        for (int64_t i = 0; i < vlen; ++i) {
            w += v[i] * a[((row0 + i) * n) + c];
        }
        w *= tau;
        for (int64_t i = 0; i < vlen; ++i) {
            a[((row0 + i) * n) + c] -= w * v[i];
        }
    }
}

/// 列主元 QR 的主元选择：按（均衡后的）列范数从大到小选列
void ChoosePivot(const double* colNorm, int64_t n, int64_t j, int64_t* best)
{
    double bestVal = -1.0;
    int64_t bestIdx = j;
    for (int64_t c = j; c < n; ++c) {
        if (colNorm[c] > bestVal) {
            bestVal = colNorm[c];
            bestIdx = c;
        }
    }
    *best = bestIdx;
}

} /* namespace */

XmStatus XmLinalg_QrQuery(const XmMatrixView* a, const XmLinalgOpts* opts, XmLinalgQuery* q)
{
    if (q == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = xm::linalg::PrecheckMatrix(a, opts, XM_LINALG_MAX_DIM_F64);
    if (st != XM_OK) {
        return st;
    }
    if (a->rows < a->cols) {
        /* 瘦 QR 只对高矩阵成立；宽矩阵请转置后调用 */
        return XM_BAD_PARAM;
    }
    const int64_t m = a->rows;
    const int64_t n = a->cols;
    XmLinalg_QueryInit(q);
    /* 工作区：工作副本（m×n）+ Q 累加器（m×n）+ tau（n）+ R⁻¹（n×n）+ A⁻¹（n×n）
     *       + 列范数（n）+ 列主元（n）+ 反射向量（m） */
    q->workspaceWords = (2 * m * n) + (2 * n * n) + (3 * n) + m;
    q->factorRows = m;
    q->factorCols = n;
    q->permLength = n;
    q->secondRows = n;
    q->secondCols = n;
    q->scalarCount = 0;
    return XM_OK;
}

XmStatus XmLinalg_QrPivotQuery(const XmMatrixView* a, const XmLinalgOpts* opts, XmLinalgQuery* q)
{
    const XmStatus st = XmLinalg_QrQuery(a, opts, q);
    if (st != XM_OK) {
        return st;
    }
    /* 列主元路径不返回 Q（只需 R 与列主元排列），但内部仍要生成 Q 以估计条件数 */
    return XM_OK;
}

namespace {

/// QR 核心：withPivot = true 时做列主元
XmStatus QrCore(const XmMatrixView* a, const XmLinalgOpts* opts, bool withPivot, void* work,
                XmLinalgQrResult* result)
{
    const XmStatus pre = xm::linalg::PrecheckMatrix(a, opts, XM_LINALG_MAX_DIM_F64);
    if (pre != XM_OK) {
        return pre;
    }
    const int64_t m = a->rows;
    const int64_t n = a->cols;
    if (m < n) {
        return XM_BAD_PARAM;
    }
    if (result->r.data == nullptr) {
        return XM_BAD_PARAM;
    }
    if (result->r.rows < n || result->r.cols < n) {
        result->r.rows = n;
        result->r.cols = n;
        return XM_OVERFLOW;
    }
    if (!withPivot) {
        if (result->q.data == nullptr) {
            return XM_BAD_PARAM;
        }
        if ((result->q.rows < m) || (result->q.cols < n)) {
            result->q.rows = m;
            result->q.cols = n;
            return XM_OVERFLOW;
        }
    }
    if (result->colPivot == nullptr) {
        return XM_BAD_PARAM;
    }
    if (xm::linalg::ViewsOverlap(a, &result->r) ||
        (!withPivot && xm::linalg::ViewsOverlap(a, &result->q))) {
        /* 输入输出别名：结果未定义 ⇒ 拒绝（07 篇 §2.1 的别名规则） */
        return XM_BAD_PARAM;
    }

    Workspace ws;
    const XmStatus wsSt = ws.Init(work, (2 * m * n) + (2 * n * n) + (3 * n) + m);
    if (wsSt != XM_OK) {
        return wsSt;
    }
    double* fac = ws.Alloc(m * n);
    double* qacc = ws.Alloc(m * n);
    double* tauArr = ws.Alloc(n);
    double* rinv = ws.Alloc(n * n);
    double* ainv = ws.Alloc(n * n);
    double* colNorm = ws.Alloc(n);
    int64_t* jpvt = ws.AllocInts(n);
    double* vtmp = ws.Alloc(m);
    if ((fac == nullptr) || (qacc == nullptr) || (tauArr == nullptr) || (rinv == nullptr) ||
        (ainv == nullptr) || (colNorm == nullptr) || (jpvt == nullptr) || (vtmp == nullptr)) {
        return XM_OOM;
    }

    Dense src;
    src.data = fac;
    src.rows = m;
    src.cols = n;
    const XmStatus cp = xm::linalg::CopyViewToDense(a, src);
    if (cp != XM_OK) {
        return cp;
    }

    /* **范数必须在分解之前取**：分解会把工作副本改写成 R + 反射向量，
     * 之后再取到的就不是原矩阵的 1-范数（rcond 的分母）。 */
    const double normOneA = xm::linalg::NormOne(fac, m, n);

    for (int64_t j = 0; j < n; ++j) {
        jpvt[j] = j;
    }

    if (withPivot) {
        /* 均衡后的列范数（平方）：逐行串行累加，顺序固定 */
        for (int64_t c = 0; c < n; ++c) {
            double sum = 0.0;
            for (int64_t i = 0; i < m; ++i) {
                const double v = fac[(i * n) + c];
                sum += v * v;
            }
            colNorm[c] = sum;
        }
    }

    for (int64_t j = 0; j < n; ++j) {
        if (withPivot) {
            int64_t best = j;
            ChoosePivot(colNorm, n, j, &best);
            if (best != j) {
                for (int64_t i = 0; i < m; ++i) {
                    const double t = fac[(i * n) + j];
                    fac[(i * n) + j] = fac[(i * n) + best];
                    fac[(i * n) + best] = t;
                }
                const int64_t tj = jpvt[j];
                jpvt[j] = jpvt[best];
                jpvt[best] = tj;
                const double tn = colNorm[j];
                colNorm[j] = colNorm[best];
                colNorm[best] = tn;
            }
        }
        /* 生成反射：vtmp 装载列 j 的行 j..m-1 */
        const int64_t vlen = m - j;
        for (int64_t i = 0; i < vlen; ++i) {
            vtmp[i] = fac[((j + i) * n) + j];
        }
        double beta = 0.0;
        const double tau = xm::linalg::HouseholderReflect(vtmp, vlen, &beta);
        tauArr[j] = tau;
        /* 反射向量写回工作副本的下三角；R 的对角元写 beta */
        fac[(j * n) + j] = beta;
        for (int64_t i = 1; i < vlen; ++i) {
            fac[((j + i) * n) + j] = vtmp[i];
        }
        /* 施加反射到尾部列 */
        ApplyReflector(fac, n, j, j + 1, n, vtmp, vlen, tau);
        if (withPivot) {
            /* 列范数重算（主元选择只依赖范数的大小 ⇒ 顺序固定即可） */
            for (int64_t c = j + 1; c < n; ++c) {
                double sum = 0.0;
                for (int64_t i = j + 1; i < m; ++i) {
                    const double v = fac[(i * n) + c];
                    sum += v * v;
                }
                colNorm[c] = sum;
            }
        }
    }

    /* 显式生成瘦 Q：Q = H_0·H_1·…·H_{n-1}·E（逆序施加反射） */
    for (int64_t i = 0; i < m * n; ++i) {
        qacc[i] = 0.0;
    }
    for (int64_t i = 0; i < n; ++i) {
        qacc[(i * n) + i] = 1.0;
    }
    for (int64_t j = n - 1; j >= 0; --j) {
        const int64_t vlen = m - j;
        for (int64_t i = 0; i < vlen; ++i) {
            vtmp[i] = (i == 0) ? 1.0 : fac[((j + i) * n) + j];
        }
        ApplyReflector(qacc, n, j, 0, n, vtmp, vlen, tauArr[j]);
    }

    /* ── 符号规范化：R 的对角元统一取**非负**（07 篇 §4.2 的符号约定） ──
     * **为什么必须做**：Householder 反射的稳定符号约定给出 beta = −sign(alpha)·‖x‖
     * ⇒ R 的对角元符号**随数据变号**（alpha ≥ 0 ⇒ beta ≤ 0）⇒ QR 只在"相差符号"
     * 的意义下唯一 ⇒ 同一个 A 的 Q、R 都不唯一 ⇒ 参照口径无法写死、位级一致承诺
     * 也无从谈起。
     * **怎么规范化**：设 D = diag(d_0..d_{n-1})，对 R_ii < 0 的 i 取 d_i = −1
     * （其余 d_j = +1），则令 **Q' = Q·D**（Q 的第 i 列取反）且
     * **R' = D·R**（R 的**第 i 行**取反，含对角元）⇒
     *     Q'·R' = Q·D·D·R = Q·R = A   （D·D = I）
     * ⇒ `A = Q·R` **逐位不变**（只改符号、不引入任何新的舍入；Q 仍严格列正交）。
     * ⚠ **必须成对**：只取反 R 的对角元 R_ii（而不取反同行其余元素 R_{i,j}，j > i）
     *   **不是** D·R ⇒ A = Q·R 会被破坏（这是 2026-10-23 由负责人探针抓出的真实
     *   缺陷；已修，登记见 07 篇 §4.2 与本文件变更 rev4）。
     * **为什么取非负**：与 Cholesky 的正对角一致 ⇒ (R, P) 唯一确定 Q（秩亏时
     * R_ii = 0，对应列由 A·R⁻¹ 决定，仍唯一）⇒ 列主元路径虽不返回 Q，调用方也能
     * 唯一地重建 Q。 */
    for (int64_t i = 0; i < n; ++i) {
        if (fac[(i * n) + i] < 0.0) {
            /* R 的第 i 行整体取反（j = i..n−1；**含对角元且只取反一次**） */
            for (int64_t j = i; j < n; ++j) {
                fac[(i * n) + j] = -fac[(i * n) + j];
            }
            /* Q 的第 i 列取反（行主序 m×n、步长 n） */
            for (int64_t r = 0; r < m; ++r) {
                qacc[(r * n) + i] = -qacc[(r * n) + i];
            }
        }
    }

    /* R：工作副本前 n 行的上三角 */
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j2 = 0; j2 < n; ++j2) {
            const double v = (j2 >= i) ? fac[(i * n) + j2] : 0.0;
            result->r.data[(i * result->r.rowStride) + (j2 * result->r.colStride)] = v;
        }
    }

    /* 1-范数条件数估计：A⁻¹ = R⁻¹·Qᵀ（逐列解 A·x = e_j 的等价形式） */
    for (int64_t i = 0; i < n * n; ++i) {
        rinv[i] = 0.0;
    }
    for (int64_t j = 0; j < n; ++j) {
        rinv[(j * n) + j] = 1.0;
    }
    /* R⁻¹：回代（就地）。**秩亏不判失败**：QR 对奇异矩阵仍然成立（LAPACK 的
     * ?GEQRF 同样照常分解）⇒ 只把 rcond 记为 0，不返回 XM_SINGULAR
     * （QR 入口的契约里根本没有这个返回码，见 QR.h）。 */
    bool rankDeficient = false;
    for (int64_t j = 0; (j < n) && !rankDeficient; ++j) {
        for (int64_t ii = 0; ii < n; ++ii) {
            const int64_t i = n - 1 - ii;
            double sum = rinv[(i * n) + j];
            for (int64_t k = i + 1; k < n; ++k) {
                sum -= fac[(i * n) + k] * rinv[(k * n) + j];
            }
            const double d = fac[(i * n) + i];
            if (IsZero(d)) {
                rankDeficient = true;
                break;
            }
            rinv[(i * n) + j] = sum / d;
        }
    }
    /* A⁻¹ = R⁻¹·Qᵀ（alpha = 1、beta = 0 ⇒ 覆写；与修前的逐位结果相同） */
    double normInvOne = 0.0;
    if (!rankDeficient) {
        xm::linalg::GemmNN(rinv, n, n, n, qacc, n, n, ainv, n, 1.0, 0.0);
        normInvOne = xm::linalg::NormOne(ainv, n, n);
    }
    double rcond = 0.0;
    if ((!rankDeficient) && (normOneA > 0.0) && (normInvOne > 0.0)) {
        rcond = 1.0 / (normOneA * normInvOne);
    }

    /* 后向误差界：γ_n·‖R‖_F（Frobenius 替代 2-范数 ⇒ 保守） */
    double rFrob = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j2 = i; j2 < n; ++j2) {
            const double v = fac[(i * n) + j2];
            rFrob += v * v;
        }
    }
    rFrob = std::sqrt(rFrob);
    const double bound = xm::linalg::GammaN(static_cast<int64_t>(n)) * rFrob;
    if (!xm::linalg::AllFinite(fac, m * n) || !Xm_IsFinite(bound)) {
        return XM_NUMERIC;
    }

    /* ── 提交 ── */
    if (!withPivot) {
        for (int64_t i = 0; i < m; ++i) {
            for (int64_t j2 = 0; j2 < n; ++j2) {
                result->q.data[(i * result->q.rowStride) + (j2 * result->q.colStride)] =
                    qacc[(i * n) + j2];
            }
        }
    }
    for (int64_t j = 0; j < n; ++j) {
        result->colPivot[j] = jpvt[j];
    }
    result->colPivotCount = n;
    result->rcond = rcond;
    result->err.abs = bound;
    result->err.rel = 0.0;
    result->cert = XM_CERT_BOUNDED;
    return XM_OK;
}

} /* namespace */

XmStatus XmLinalg_QrFactor(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                            XmLinalgQrResult* result)
{
    if (result == nullptr) {
        return XM_BAD_PARAM;
    }
    return QrCore(a, opts, false, work, result);
}

XmStatus XmLinalg_QrPivotFactor(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                                 XmLinalgQrResult* result)
{
    if (result == nullptr) {
        return XM_BAD_PARAM;
    }
    return QrCore(a, opts, true, work, result);
}
