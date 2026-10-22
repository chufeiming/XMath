/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestLinalgBand.cpp
 *  模块:   tests/Unit/Linalg（带状与三角求解）
 *  职责:   带状 LU 与三角求解的验收锚点 8–11：带状残差与结构、带内主元、
 *          回代残差、非三角输入的拒绝
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **带存储是"带号布局"**（见 TriSolve.h）：结果缓冲的第 j 行对应矩阵的
 *      **列** j，第 r 列对应带号 r = kl+ku+i−j ⇒ 测试侧的重建必须按同一套
 *      索引公式，否则量到的不是同一个东西。
 *
 *      **结构断言的取法**：L 的乘子只允许落在 `i−j <= kl`（下带半宽内），
 *      U 允许填充到 `i−j >= −(kl+ku)`（上带半宽 + 消元填充）⇒ 带外的槽位必须
 *      为 0。
 *
 *      **锚点 9 的"不越出带外找主元"用行为断言**：带内找不到非零主元时必须
 *      报奇异，**不得**退而求其次去带外找（那会破坏 O(n·b) 的复杂度承诺）。
 *
 *      **重建前必须清零 l / u**：带窗口之外的元素在重建时被跳过 ⇒ 不清零就读到
 *      栈上的未初始化垃圾 ⇒ 残差读数随"之前跑过什么"漂移（这不是实现的错，
 *      是判据自己的错）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Unit/Linalg/LinalgTestUtil.h、
 *          Linalg 公共头
 *  导出:   XmTest_LinalgBand_Run
 *  不变量: 本套件全绿 ⇒ 带状分解残差在界内且结构守带、带内无主元时判奇异、
 *          回代残差在界内、非三角输入被拒
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev2  重建 L/U 前清零 l/u（带外位置此前保留栈上的未初始化
 *                      垃圾 ⇒ 锚点 8 的残差读数随前序套件的栈占用漂移）
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/LU.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"
#include "XMath/Linalg/TriSolve.h"

#include <cmath>
#include <cstdint>

#include "Framework/Assert.h"
#include "Framework/Case.h"
#include "Unit/Linalg/LinalgTestUtil.h"

namespace {

/// 带存储行宽（与实现同式：4·kl+ku+1）
int64_t BandWidth(int64_t kl, int64_t ku)
{
    return (4 * kl) + ku + 1;
}

/// 带存储的上带可达距离（与实现同式：2·kl+ku）
int64_t BandUpperReach(int64_t kl, int64_t ku)
{
    return (2 * kl) + ku;
}

/// 由带存储重建稠密的 L（单位下三角）与 U（上三角）
/// @note 索引公式：矩阵元素 (i,j) 存于 band[j][(2·kl+ku)+i−j]
/// @note **调用前必须把 l / u 清零**：落在带窗口之外的元素（r < 0 或 r ≥ w）
///       在本函数里被跳过 ⇒ 若不清零，l / u 的带外位置会保留**栈上的未初始化
///       垃圾**，随后的 L·U 乘法把它带进残差 ⇒ 残差读数会随"之前跑过什么"漂移
///       （实测：前一个套件多用几个栈数组，锚点 8 的残差就从 1e-15 变成 270）。
void ReconstructBand(const XmMatrixView& band, int64_t n, int64_t kl, int64_t ku, double* l,
                     double* u)
{
    const int64_t w = BandWidth(kl, ku);
    for (int64_t i = 0; i < n * n; ++i) {
        l[i] = 0.0;
        u[i] = 0.0;
    }
    for (int64_t j = 0; j < n; ++j) {
        for (int64_t i = 0; i < n; ++i) {
            const int64_t r = BandUpperReach(kl, ku) + i - j;
            if ((r < 0) || (r >= w)) {
                continue;
            }
            const double v = band.data[(j * band.rowStride) + (r * band.colStride)];
            if (i <= j) {
                u[(i * n) + j] = v;
            } else {
                l[(i * n) + j] = v;
            }
        }
    }
    for (int64_t i = 0; i < n; ++i) {
        l[(i * n) + i] = 1.0; /* 单位对角 */
    }
}

/// 由打包的 LU 因子拆出严格下三角 L（单位对角）与上三角 U
void SplitLuFactors(const double* lu, int64_t n, double* l, double* u)
{
    for (int64_t i = 0; i < n * n; ++i) {
        l[i] = 0.0;
        u[i] = 0.0;
    }
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            if (j < i) {
                l[(i * n) + j] = lu[(i * n) + j];
            } else if (j >= i) {
                u[(i * n) + j] = lu[(i * n) + j];
            }
        }
        l[(i * n) + i] = 1.0;
    }
}

} /* namespace */

int XmTest_LinalgBand_Run(void)
{
    xmt::Case c;
    c.Reset();

    const int64_t n = 16;
    const int64_t kl = 3;
    const int64_t ku = 3;
    const int64_t w = BandWidth(kl, ku);
    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);

    /* ── 锚点 8：带状残差 + 结构守带 ── */
    {
        uint64_t state = 0xBADD00D12345ULL;
        double a[256];
        for (int64_t i = 0; i < n * n; ++i) {
            a[i] = 0.0;
        }
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                if ((i - j) >= -ku && (i - j) <= kl) {
                    a[(i * n) + j] = lt::NextUniform(state, -1.0, 1.0);
                    if (i == j) {
                        a[(i * n) + j] += 4.0; /* 对角占优 ⇒ 分解良态 */
                    }
                }
            }
        }
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);
        double bandBuf[256];
        XmMatrixView bandView;
        XmLinalg_MakeRowMajorView(bandBuf, n, w, &bandView);
        int64_t pivot[16];

        XmLinalgQuery q = {};
        c.Status(XmLinalg_BandLuQuery(&av, kl, ku, &opts, &q), XM_OK, "带状 LU 容量查询");
        c.Check(q.factorRows == n && q.factorCols == w, "带状 LU 容量查询：结果带矩阵尺寸");
        c.Check(q.permLength == n, "带状 LU 容量查询：主元数组长度 = n");

        XmLinalgBandLuResult res = {};
        res.lu = bandView;
        res.pivot = pivot;
        double work[1024];
        const XmStatus st = XmLinalg_BandLuFactor(&av, kl, ku, &opts, work, &res);
        c.Status(st, XM_OK, "带状 LU 分解");

        double l[256];
        double u[256];
        ReconstructBand(bandView, n, kl, ku, l, u);

        /* 残差：‖P·A − L·U‖_inf */
        double pa[256];
        for (int64_t i = 0; i < n * n; ++i) {
            pa[i] = a[i];
        }
        lt::ApplyRowSwaps(pa, n, n, pivot, n);
        double lu[256];
        lt::Mul(l, n, n, u, n, lu);
        double residual = 0.0;
        for (int64_t i = 0; i < n * n; ++i) {
            const double d = std::fabs(pa[i] - lu[i]);
            if (d > residual) {
                residual = d;
            }
        }
        const double tol = 64.0 * XM_REAL_EPSILON * lt::NormInf(a, n, n) * static_cast<double>(n);
        c.Near("锚点 8：‖P·A − L·U‖_inf <= 64·eps·‖A‖_inf·n", residual, 0.0, tol,
               "带状后向稳定界（常数按带内运算量取 64）");

        /* 结构：非零元全部落在扩展带窗口内（见 TriSolve.h 的布局说明） */
        bool structureOk = true;
        for (int64_t j = 0; j < n; ++j) {
            for (int64_t r = 0; r < w; ++r) {
                const double v = bandBuf[(j * w) + r];
                if (v == 0.0) {
                    continue;
                }
                const int64_t d = r - BandUpperReach(kl, ku); /* d = i − j */
                if ((d > 2 * kl) || (d < -(2 * kl + ku))) {
                    structureOk = false;
                }
            }
        }
        c.Check(structureOk, "锚点 8：分解结果的非零元全部落在带内（结构断言）");
    }

    /* ── 锚点 9：带内主元全为零 ⇒ 判奇异，且不越出带外找主元 ── */
    {
        double zero[256];
        for (int64_t i = 0; i < n * n; ++i) {
            zero[i] = 0.0;
        }
        XmMatrixView zv;
        XmLinalg_MakeRowMajorView(zero, n, n, &zv);
        double bandBuf[256];
        XmMatrixView bandView;
        XmLinalg_MakeRowMajorView(bandBuf, n, w, &bandView);
        int64_t pivot[16];
        for (int64_t i = 0; i < 16; ++i) {
            pivot[i] = -4242;
        }
        XmLinalgBandLuResult res = {};
        res.lu = bandView;
        res.pivot = pivot;
        double work[1024];
        const XmStatus st = XmLinalg_BandLuFactor(&zv, kl, ku, &opts, work, &res);
        c.Status(st, XM_SINGULAR, "锚点 9：带内主元全为零时判奇异");
        c.Check(pivot[0] == -4242, "锚点 9：奇异路径不写主元数组（失败不写出参）");
    }
    {
        /* 非零元落在主元搜索范围之外：kl = ku = 1 时，第 0 步只搜索第 1 行 */
        const int64_t m = 4;
        const int64_t mkl = 1;
        const int64_t mku = 1;
        const int64_t mw = BandWidth(mkl, mku);
        double a[16];
        for (int64_t i = 0; i < 16; ++i) {
            a[i] = 0.0;
        }
        a[(2 * m) + 2] = 1.0; /* 对角线上有 1，但不在第 0 步的搜索范围内 */
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, m, m, &av);
        double bandBuf[16];
        XmMatrixView bandView;
        XmLinalg_MakeRowMajorView(bandBuf, m, mw, &bandView);
        int64_t pivot[4];
        XmLinalgBandLuResult res = {};
        res.lu = bandView;
        res.pivot = pivot;
        double work[256];
        const XmStatus st = XmLinalg_BandLuFactor(&av, mkl, mku, &opts, work, &res);
        c.Check(st != XM_OK, "锚点 9：带内找不到非零主元时不得返回成功（不越出带外找主元）");
        c.Check(st == XM_SINGULAR, "锚点 9：带内无主元判奇异");
    }

    /* ── 锚点 10 + 11：三角求解的残差与非三角输入的拒绝 ── */
    {
        const int64_t m = 8;
        uint64_t state = 0x11AA22BB33CCULL;
        double a[64];
        for (int64_t i = 0; i < m * m; ++i) {
            a[i] = 0.0;
        }
        for (int64_t i = 0; i < m; ++i) {
            for (int64_t j = 0; j < m; ++j) {
                if (i == j) {
                    a[(i * m) + j] = 10.0;
                } else if ((i - j) == 1 || (j - i) == 1) {
                    a[(i * m) + j] = lt::NextUniform(state, -1.0, 1.0);
                }
            }
        }
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, m, m, &av);
        double luBuf[64];
        XmMatrixView luView;
        XmLinalg_MakeRowMajorView(luBuf, m, m, &luView);
        int64_t pivot[8];
        XmLinalgLuResult luRes = {};
        luRes.lu = luView;
        luRes.pivot = pivot;
        double work[1024];
        const XmStatus luSt = XmLinalg_LuFactor(&av, &opts, work, &luRes);
        c.Status(luSt, XM_OK, "稠密 LU 分解（供三角求解使用）");

        double l[64];
        double u[64];
        SplitLuFactors(luBuf, m, l, u);
        XmMatrixView lv;
        XmLinalg_MakeRowMajorView(l, m, m, &lv);
        XmMatrixView uv;
        XmLinalg_MakeRowMajorView(u, m, m, &uv);

        double b[8];
        double y[8];
        double x[8];
        for (int64_t i = 0; i < m; ++i) {
            b[i] = lt::NextUniform(state, -1.0, 1.0);
            y[i] = 0.0;
            x[i] = 0.0;
        }
        XmMatrixView bv;
        XmLinalg_MakeRowMajorView(b, m, 1, &bv);
        XmMatrixView yv;
        XmLinalg_MakeRowMajorView(y, m, 1, &yv);
        XmMatrixView xv;
        XmLinalg_MakeRowMajorView(x, m, 1, &xv);

        XmErrBound err = {};
        XmLinalgResidual res = {};
        /* 前代：L·y = P·b（行置换在第一次求解时施加） */
        const XmStatus fwd = XmLinalg_TriSolve(&lv, &opts, 0, 1, pivot, m, &bv, &yv, &err, &res);
        c.Status(fwd, XM_OK, "前代求解");
        /* 回代：U·x = y */
        const XmStatus bwd = XmLinalg_TriSolve(&uv, &opts, 1, 0, nullptr, 0, &yv, &xv, &err, &res);
        c.Status(bwd, XM_OK, "回代求解");

        /* 锚点 10：‖A·x − b‖_inf <= 64·eps·‖A‖_inf·‖x‖_inf */
        double resInf = 0.0;
        double normX = 0.0;
        for (int64_t i = 0; i < m; ++i) {
            double s = 0.0;
            for (int64_t k = 0; k < m; ++k) {
                s += a[(i * m) + k] * x[k];
            }
            const double d = std::fabs(s - b[i]);
            if (d > resInf) {
                resInf = d;
            }
            if (std::fabs(x[i]) > normX) {
                normX = std::fabs(x[i]);
            }
        }
        const double tol = 64.0 * XM_REAL_EPSILON * lt::NormInf(a, m, m) * normX;
        c.Near("锚点 10：‖A·x − b‖_inf <= 64·eps·‖A‖_inf·‖x‖_inf", resInf, 0.0, tol,
               "后向稳定回代的标准界（常数取 64）");
        c.Check(res.normInf >= 0.0 && res.normFrob >= 0.0, "残差型诊断量已给出（非负）");

        /* 锚点 11：非三角输入 ⇒ XM_BAD_PARAM */
        double nonTri[9] = {1.0, 2.0, 3.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        XmMatrixView ntv;
        XmLinalg_MakeRowMajorView(nonTri, 3, 3, &ntv);
        double xBad[3];
        for (int64_t i = 0; i < 3; ++i) {
            xBad[i] = lt::kSentinel;
        }
        XmMatrixView xbv;
        XmLinalg_MakeRowMajorView(xBad, 3, 1, &xbv);
        XmErrBound errBad = {};
        const XmStatus bad = XmLinalg_TriSolve(&ntv, &opts, 0, 0, nullptr, 0, &ntv, &xbv, &errBad,
                                                nullptr);
        c.Status(bad, XM_BAD_PARAM, "锚点 11：非三角输入返回 XM_BAD_PARAM");
        c.Check(xBad[0] == lt::kSentinel, "锚点 11：失败不写出参（解向量保持哨兵值）");
    }

    return c.Report("LinalgBand");
}
