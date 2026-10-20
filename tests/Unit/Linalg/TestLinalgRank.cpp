/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestLinalgRank.cpp
 *  模块:   tests/Unit/Linalg（谱分解正确性）
 *  职责:   秩判定的验收锚点 14–15：阈值口径、不可判带与两个候选秩
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **秩判定必须以奇异值为准**（07 篇 §4.6）：列主元 QR 的 jpvt 是列排列，
 *      不是奇异值排名 ⇒ 本套件只走 SVD 路径。
 *
 *      **阈值与不可判带的口径写进断言**：τ = max(m,n)·eps·σ₁、δ = 10·eps·σ₁。
 *      判"不可判"的判据是 |σᵢ − τ| < δ ⇒ 同一份数据既可能判成秩 i 也可能判成
 *      秩 i+1 ⇒ cert = INCONCLUSIVE 且给出两个候选秩。
 *
 *      **cert 不得为 EXACT**：τ 的常数是经验值（07 篇 §4.6）⇒ 秩不是可证明
 *      精确的量。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Unit/Linalg/LinalgTestUtil.h、
 *          Linalg 公共头
 *  导出:   XmTest_LinalgRank_Run
 *  不变量: 本套件全绿 ⇒ 秩与阈值口径一致、不可判样本给出 INCONCLUSIVE 与两个
 *          候选秩、cert 从不为 EXACT
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"
#include "XMath/Linalg/Rank.h"

#include <cmath>
#include <cstdint>

#include "Framework/Assert.h"
#include "Framework/Case.h"
#include "Unit/Linalg/LinalgTestUtil.h"

namespace {

/// 对角矩阵（n×n 行主序）
void FillDiagonal(double* a, int64_t n, const double* diag)
{
    for (int64_t i = 0; i < n * n; ++i) {
        a[i] = 0.0;
    }
    for (int64_t i = 0; i < n; ++i) {
        a[(i * n) + i] = diag[i];
    }
}

} /* namespace */

int XmTest_LinalgRank_Run(void)
{
    xmt::Case c;
    c.Reset();

    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);

    /* ── 锚点 14：diag(1, 1, 1e-18) 的秩为 2，cert 不是 EXACT ── */
    {
        const int64_t n = 3;
        double diag[3] = {1.0, 1.0, 1.0e-18};
        double a[9];
        FillDiagonal(a, n, diag);
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);

        XmLinalgQuery q = {};
        c.Status(XmLinalg_RankQuery(&av, &opts, &q), XM_OK, "秩判定容量查询");

        XmLinalgRankResult res = {};
        double work[1024];
        const XmStatus st = XmLinalg_RankFactor(&av, &opts, work, &res);
        c.Status(st, XM_OK, "秩判定");
        c.Check(res.rank == 2, "锚点 14：diag(1,1,1e-18) 的秩为 2");
        c.Check((res.cert == XM_CERT_BOUNDED) || (res.cert == XM_CERT_INCONCLUSIVE),
                "锚点 14：cert ∈ {BOUNDED, INCONCLUSIVE}");
        c.Check(res.cert != XM_CERT_EXACT, "锚点 14：cert 不得为 EXACT（阈值是经验值）");
        c.Check(res.rankLow <= res.rank && res.rank <= res.rankHigh,
                "锚点 14：主判定夹在两个候选秩之间");
        /* 秩不是误差量 ⇒ 误差界恒为"未知" */
        c.Check(!Xm_IsFinite(res.err.abs), "秩判定：误差界恒为 +inf（秩不是误差量）");
        /* 阈值口径：τ = max(m,n)·eps·σ₁ */
        const double eps = XM_REAL_EPSILON;
        c.Near("秩判定：阈值 τ = max(m,n)·eps·σ₁", res.threshold, 3.0 * eps * 1.0,
               1.0e-15 * 3.0 * eps, "07 篇 §4.6 的阈值定义");
        c.Near("秩判定：不可判带 δ = 10·eps·σ₁", res.bandWidth, 10.0 * eps * 1.0,
               1.0e-15 * 10.0 * eps, "07 篇 §4.6 的不可判带定义");
    }

    /* ── 锚点 15：σᵢ 与 τ 的相对距离落在不可判带内 ⇒ INCONCLUSIVE + 两个候选秩 ── */
    {
        const int64_t n = 2;
        double diag[2] = {1.0, 1.0e-15}; /* σ₁ 与 τ 的差 < δ = 10·eps·σ₁ */
        double a[4];
        FillDiagonal(a, n, diag);
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);
        XmLinalgRankResult res = {};
        double work[1024];
        const XmStatus st = XmLinalg_RankFactor(&av, &opts, work, &res);
        c.Status(st, XM_OK, "不可判样本的秩判定");
        c.Check(res.cert == XM_CERT_INCONCLUSIVE, "锚点 15：不可判样本返回 INCONCLUSIVE");
        c.Check(res.rankHigh > res.rankLow, "锚点 15：给出两个候选秩");
        c.Check(res.rankLow <= res.rank && res.rank <= res.rankHigh,
                "锚点 15：主判定落在两个候选秩之间");
        c.Check(res.cert != XM_CERT_EXACT, "锚点 15：cert 不得为 EXACT");
    }

    /* ── 补充：满秩良态矩阵的秩 = min(m,n) ── */
    {
        const int64_t m = 5;
        const int64_t n = 3;
        uint64_t state = 0x0F0F0F0F0F0FULL;
        double a[15];
        lt::FillRandom(a, m * n, state, -1.0, 1.0);
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, m, n, &av);
        XmLinalgRankResult res = {};
        double work[1024];
        const XmStatus st = XmLinalg_RankFactor(&av, &opts, work, &res);
        c.Status(st, XM_OK, "高矩阵的秩判定");
        c.Check(res.rank == n, "满列秩矩阵的秩 = min(m,n)");
    }

    return c.Report("LinalgRank");
}
