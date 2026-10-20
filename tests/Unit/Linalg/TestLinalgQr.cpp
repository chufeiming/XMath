/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestLinalgQr.cpp
 *  模块:   tests/Unit/Linalg（分解正确性）
 *  职责:   Householder QR 的验收锚点 5，以及列主元路径的置换语义与秩亏语义
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **锚点 5 的判据形式**：QR 路径下 `‖AᵀA − RᵀR‖_F <= c·eps·‖A‖_F²`。等价
 *      地说 `A = Q·R` 成立时 `AᵀA = RᵀR`（`Q` 列正交）⇒ 该残差度量的是正交性
 *      损失，而不是分解本身的误差。
 *
 *      **列主元的语义用"决定性样本"验证**：只断言"colPivot 是合法排列"太弱
 *      （恒等排列也合法）⇒ 另取一列范数悬殊的样本，断言主元把大列放到首位。
 *
 *      **秩亏不判失败**：秩亏矩阵的 QR 仍然成立，只是 `rcond = 0`（见 QR.h）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Unit/Linalg/LinalgTestUtil.h、
 *          Linalg 公共头
 *  导出:   XmTest_LinalgQr_Run
 *  不变量: 本套件全绿 ⇒ A = Q·R 成立、Q 列正交、R 为上三角、列主元选列正确
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"
#include "XMath/Linalg/QR.h"

#include <cmath>
#include <cstdint>

#include "Framework/Assert.h"
#include "Framework/Case.h"
#include "Unit/Linalg/LinalgTestUtil.h"

namespace {

/// 单位阵（行主序）
void FillIdentity(double* a, int64_t n)
{
    for (int64_t i = 0; i < n * n; ++i) {
        a[i] = 0.0;
    }
    for (int64_t i = 0; i < n; ++i) {
        a[(i * n) + i] = 1.0;
    }
}

} /* namespace */

int XmTest_LinalgQr_Run(void)
{
    xmt::Case c;
    c.Reset();

    const int64_t n = 6;
    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);

    uint64_t state = 0xC0FFEE123456ULL;
    double a[36];
    double qBuf[36];
    double rBuf[36];
    int64_t colPivot[6];
    lt::FillRandom(a, n * n, state, -1.0, 1.0);

    XmMatrixView av;
    c.Status(XmLinalg_MakeRowMajorView(a, n, n, &av), XM_OK, "输入视图构造");
    XmMatrixView qView;
    c.Status(XmLinalg_MakeRowMajorView(qBuf, n, n, &qView), XM_OK, "Q 视图构造");
    XmMatrixView rView;
    c.Status(XmLinalg_MakeRowMajorView(rBuf, n, n, &rView), XM_OK, "R 视图构造");

    XmLinalgQuery q = {};
    c.Status(XmLinalg_QrQuery(&av, &opts, &q), XM_OK, "QR 容量查询");
    c.Check(q.factorRows == n && q.factorCols == n, "QR 容量查询：Q 的尺寸 = m×n");
    c.Check(q.secondRows == n && q.secondCols == n, "QR 容量查询：R 的尺寸 = n×n");

    XmLinalgQrResult res = {};
    res.q = qView;
    res.r = rView;
    res.colPivot = colPivot;
    double work[4096];
    const XmStatus st = XmLinalg_QrFactor(&av, &opts, work, &res);
    c.Status(st, XM_OK, "QR 分解");

    /* ── 锚点 5：‖AᵀA − RᵀR‖_F <= c·eps·‖A‖_F² ── */
    {
        double ata[36];
        double rtr[36];
        /* AᵀA */
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                double sum = 0.0;
                for (int64_t t = 0; t < n; ++t) {
                    sum += a[(t * n) + i] * a[(t * n) + j];
                }
                ata[(i * n) + j] = sum;
            }
        }
        /* RᵀR[RᵀR]_{ij} = Σ_t R[t][i]·R[t][j]（R 取自结果缓冲的上三角） */
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                const int64_t tmax = (i < j) ? i : j;
                double sum = 0.0;
                for (int64_t t = 0; t <= tmax; ++t) {
                    sum += rBuf[(t * n) + i] * rBuf[(t * n) + j];
                }
                rtr[(i * n) + j] = sum;
            }
        }
        double diff = 0.0;
        for (int64_t i = 0; i < n * n; ++i) {
            const double d = ata[i] - rtr[i];
            diff += d * d;
        }
        diff = std::sqrt(diff);
        const double normFrobA = lt::NormFrob(a, n, n);
        const double tol = 64.0 * XM_REAL_EPSILON * normFrobA * normFrobA;
        c.Near("锚点 5：‖AᵀA − RᵀR‖_F <= 64·eps·‖A‖_F²", diff, 0.0, tol,
               "正交性损失的标准界（07 篇 §6 锚点 5，常数取 64）");
    }

    /* ── 分解关系 A = Q·R 与 Q 的列正交性 ── */
    {
        double qr[36];
        lt::Mul(qBuf, n, n, rBuf, n, qr);
        double diff = 0.0;
        for (int64_t i = 0; i < n * n; ++i) {
            const double d = a[i] - qr[i];
            diff += d * d;
        }
        diff = std::sqrt(diff);
        const double tol = 64.0 * XM_REAL_EPSILON * lt::NormFrob(a, n, n);
        c.Near("A = Q·R 的 Frobenius 残差在界内", diff, 0.0, tol,
               "Householder 反射的正交性损失界（常数取 64）");

        double qtq[36];
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                double sum = 0.0;
                for (int64_t t = 0; t < n; ++t) {
                    sum += qBuf[(t * n) + i] * qBuf[(t * n) + j];
                }
                qtq[(i * n) + j] = sum;
            }
        }
        double ident[36];
        FillIdentity(ident, n);
        double orth = 0.0;
        for (int64_t i = 0; i < n * n; ++i) {
            const double d = qtq[i] - ident[i];
            orth += d * d;
        }
        orth = std::sqrt(orth);
        c.Near("Q 的列正交性：‖QᵀQ − I‖_F 在界内", orth, 0.0, 64.0 * XM_REAL_EPSILON * n,
               "正交性损失的标准界（常数取 64）");
    }

    /* ── R 的严格下三角必须为 0（上三角结构断言） ── */
    {
        bool lowerZero = true;
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < i; ++j) {
                if (rBuf[(i * n) + j] != 0.0) {
                    lowerZero = false;
                }
            }
        }
        c.Check(lowerZero, "R 的严格下三角全为 0（上三角结构）");
    }

    /* ── 列主元路径：大列被换到首位 ── */
    {
        const int64_t m = 4;
        double sp[16];
        for (int64_t i = 0; i < m * m; ++i) {
            sp[i] = 0.0;
        }
        /* 第 0 列很小，第 1 列很大 */
        for (int64_t i = 0; i < m; ++i) {
            sp[(i * m) + 0] = 0.01;
            sp[(i * m) + 1] = 10.0;
            sp[(i * m) + 2] = ((i % 2) == 0) ? 1.0 : -1.0;
            sp[(i * m) + 3] = ((i % 3) == 0) ? 0.5 : -0.25;
        }
        XmMatrixView spv;
        XmLinalg_MakeRowMajorView(sp, m, m, &spv);
        XmMatrixView rp;
        double rBufP[16];
        XmLinalg_MakeRowMajorView(rBufP, m, m, &rp);
        int64_t pivP[4];
        XmLinalgQrResult resP = {};
        resP.q = qView; /* 列主元路径不生成 Q，但缓冲区仍须合法 */
        resP.r = rp;
        resP.colPivot = pivP;
        double workP[4096];
        const XmStatus stP = XmLinalg_QrFactor(&spv, &opts, workP, &resP);
        c.Status(stP, XM_OK, "列主元 QR 分解");

        int64_t pivP2[4];        XmLinalgQrResult resP2 = {};
        resP2.q = qView;
        resP2.r = rp;
        resP2.colPivot = pivP2;
        const XmStatus stP2 = XmLinalg_QrPivotFactor(&spv, &opts, workP, &resP2);
        c.Status(stP2, XM_OK, "列主元 QR 分解（专用入口）");
        c.Check(pivP2[0] == 1, "列主元：大列被换到首位（colPivot[0] = 1）");

        /* 列主元必须是合法排列 */
        bool seen[4] = {false, false, false, false};
        bool valid = true;
        for (int64_t i = 0; i < m; ++i) {
            if ((pivP2[i] < 0) || (pivP2[i] >= m) || seen[pivP2[i]]) {
                valid = false;
            } else {
                seen[pivP2[i]] = true;
            }
        }
        c.Check(valid, "列主元：colPivot 是 0..n-1 的合法排列");
    }

    /* ── 秩亏输入：分解仍成立，rcond 记 0 ── */
    {
        const int64_t m = 3;
        double rankDef[9] = {1.0, 2.0, 3.0, 2.0, 4.0, 6.0, 3.0, 6.0, 9.0};
        XmMatrixView rdv;
        XmLinalg_MakeRowMajorView(rankDef, m, m, &rdv);
        double rBufR[9];
        XmMatrixView rv;
        XmLinalg_MakeRowMajorView(rBufR, m, m, &rv);
        int64_t pivR[3];
        XmLinalgQrResult resR = {};
        resR.q = qView;
        resR.r = rv;
        resR.colPivot = pivR;
        double workR[4096];
        const XmStatus stR = XmLinalg_QrFactor(&rdv, &opts, workR, &resR);
        c.Status(stR, XM_OK, "秩亏矩阵的 QR 分解不判失败");
        c.Check(resR.rcond <= 1.0e-12, "秩亏矩阵：rcond 记为 0（或数量级上为零）");
    }

    return c.Report("LinalgQr");
}
