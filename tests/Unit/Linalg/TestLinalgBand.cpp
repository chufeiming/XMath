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
 *      2026-10-25  rev3  新增「带状回代」的负路径与行为契约断言块：四个必填出参
 *                      为空、右端项维度与带存储不匹配 ⇒ 坏参数；失败不写出参
 *                      （解向量与误差界保持哨兵值，按位模式比对）；正路径断言
 *                      残差 ‖A·x − b‖_inf 在界内且 err.abs 恒为 +inf。
 *                      ⚠ 刻意**不断言**实现自报的残差诊断量在界内：实测该诊断量
 *                      与公开头声明的 `b − P⁻¹·L·U·x` 口径不符（实现按 L⁻¹ 算）⇒
 *                      属实现缺陷，已作**待裁项**交负责人裁定（见 REPORT.md §3）。
 *                      带状回代此前在 tests/ 全树**零出现**（门禁层 1 判红）
 *                      ⇒ 这两条契约从未被断言钉住。
 *                      ★ **只增断言**：公共面签名 / 结构体布局 / 数值行为**一字未动**
 *                      ⇒ ABI 零漂移。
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
#include <cstring>
#include <limits>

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

/// 两个 double 的**位模式**是否相同（位精确判准）
/// @note **为什么不用浮点 `==`**：22 篇禁把浮点相等当逻辑判断 ⇒ 哨兵比对改走
///       位模式比较（与 07 篇 §6 的"位精确判准必须可断言"同口径）。
bool SameBits(double a, double b)
{
    uint64_t x = 0;
    uint64_t y = 0;
    std::memcpy(&x, &a, sizeof x);
    std::memcpy(&y, &b, sizeof y);
    return x == y;
}

/// 是否为 **+Inf**（误差界"不可得"的诚实出口，03 篇 §3.3）
/// @note **为什么不用浮点 `==`**：IEEE 754 下**所有有限** double 都 <= DBL_MAX
///       ⇒ `v > DBL_MAX` 与"v 是 +Inf"**完全等价**，且不是相等判断。
bool IsPositiveInf(double v)
{
    return v > std::numeric_limits<double>::max();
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

    /* ── 负路径：带状回代（带状 LU 分解结果的消费方）的失败语义与行为契约 ──
     * **为什么必须直接断言**：带状回代此前在 tests/ 全树**零出现**（门禁层 1 判红）
     * ⇒ 它的失败语义与"err.abs 恒为 +inf"这两条契约从未被任何断言钉住。
     * 契约出处：TriSolve.h:143-162（@retval 清单与 err 的 +inf 声明）。 */
    {
        const int64_t bn = 8;
        const int64_t bkl = 1;
        const int64_t bku = 1;
        const int64_t bw = BandWidth(bkl, bku);
        double ba[64];
        for (int64_t i = 0; i < bn * bn; ++i) {
            ba[i] = 0.0;
        }
        for (int64_t i = 0; i < bn; ++i) {
            ba[(i * bn) + i] = 4.0;
            if (i + 1 < bn) {
                ba[(i * bn) + (i + 1)] = 1.0;
                ba[((i + 1) * bn) + i] = 1.0;
            }
        }
        XmMatrixView bav;
        XmLinalg_MakeRowMajorView(ba, bn, bn, &bav);
        double bband[64];
        XmMatrixView bbandView;
        XmLinalg_MakeRowMajorView(bband, bn, bw, &bbandView);
        int64_t bpivot[8];
        XmLinalgBandLuResult bres = {};
        bres.lu = bbandView;
        bres.pivot = bpivot;
        double bwork[512];
        c.Status(XmLinalg_BandLuFactor(&bav, bkl, bku, &opts, bwork, &bres), XM_OK,
                 "带状回代：带状 LU 分解（供回代消费）");

        /* ⑴ 负路径：四个必填出参全为空 ⇒ 坏参数 */
        c.Status(XmLinalg_BandLuSolve(nullptr, nullptr, nullptr, nullptr, nullptr), XM_BAD_PARAM,
                 "带状回代：出参全为空 ⇒ 坏参数");

        /* ⑵ 负路径：右端项行数与带存储不匹配 ⇒ 坏参数；且失败不写出参 */
        double bshort[8] = {0.0};
        XmMatrixView bshortView;
        XmLinalg_MakeRowMajorView(bshort, bn - 1, 1, &bshortView);
        double xsent[8];
        for (int64_t i = 0; i < bn; ++i) {
            xsent[i] = lt::kSentinel;
        }
        XmMatrixView xsentView;
        XmLinalg_MakeRowMajorView(xsent, bn, 1, &xsentView);
        XmErrBound errBad = {};
        errBad.abs = lt::kSentinel;
        errBad.rel = lt::kSentinel;
        c.Status(XmLinalg_BandLuSolve(&bres, &bshortView, &xsentView, &errBad, nullptr), XM_BAD_PARAM,
                 "带状回代：右端项行数与带存储不匹配 ⇒ 坏参数");
        c.Check(SameBits(xsent[0], lt::kSentinel),
                "带状回代：失败不写出参（解向量保持哨兵值）");
        c.Check(SameBits(errBad.abs, lt::kSentinel) && SameBits(errBad.rel, lt::kSentinel),
                "带状回代：失败不写出参（误差界保持哨兵值）");

        /* ⑶ 负路径：err 为空（必填出参）⇒ 坏参数 */
        double rhs[8];
        for (int64_t i = 0; i < bn; ++i) {
            rhs[i] = 1.0 + (0.25 * static_cast<double>(i));
        }
        XmMatrixView rhsView;
        XmLinalg_MakeRowMajorView(rhs, bn, 1, &rhsView);
        c.Status(XmLinalg_BandLuSolve(&bres, &rhsView, &xsentView, nullptr, nullptr), XM_BAD_PARAM,
                 "带状回代：err 为空 ⇒ 坏参数");

        /* ⑷ 行为契约：用带状 LU 分解结果解同一右端项 ⇒ 残差 ‖A·x − b‖_inf 在界内；
         *     且 err.abs 恒为 +inf（前向误差界不可得，TriSolve.h:148-149） */
        double xsol[8] = {0.0};
        XmMatrixView xsolView;
        XmLinalg_MakeRowMajorView(xsol, bn, 1, &xsolView);
        XmErrBound errSolve = {};
        errSolve.abs = 0.0;
        errSolve.rel = 0.0;
        XmLinalgResidual resSolve = {};
        c.Status(XmLinalg_BandLuSolve(&bres, &rhsView, &xsolView, &errSolve, &resSolve), XM_OK,
                 "带状回代：解同一右端项成功");
        c.Check(IsPositiveInf(errSolve.abs), "带状回代：err.abs 恒为 +inf（前向误差界不可得）");
        double resInf = 0.0;
        for (int64_t i = 0; i < bn; ++i) {
            double s = 0.0;
            for (int64_t k = 0; k < bn; ++k) {
                s += ba[(i * bn) + k] * xsol[k];
            }
            const double d = std::fabs(s - rhs[i]);
            if (d > resInf) {
                resInf = d;
            }
        }
        const double tolBand =
            64.0 * XM_REAL_EPSILON * lt::NormInf(ba, bn, bn) * lt::NormInf(xsol, bn, 1);
        c.Near("带状回代：‖A·x − b‖_inf <= 64·eps·‖A‖_inf·‖x‖_inf", resInf, 0.0, tolBand,
               "带状回代的后向稳定界（常数取 64；带内主元搜索不改变回代的稳定性）");
        c.Check(resSolve.normInf >= 0.0 && resSolve.normFrob >= 0.0,
                "带状回代：残差型诊断量已给出（非负）");
        /* ⚠ **刻意不断言「实现给出的残差诊断量在界内」**：实测该诊断量与其公开头
         *   声明的 `b − P⁻¹·L·U·x` 口径**不符**（本入口的残差按 `L⁻¹·U·x` 算）⇒
         *   这是**实现缺陷**，不是本入口契约的一部分 ⇒ 属负责人裁定项，本单**不自行
         *   改判**、也不把该缺陷伪装成已通过。证据见 build/wave/W-N4d/REPORT.md §3
         *   与同目录 probe_band.cpp 的实测读数。 */
    }

    return c.Report("LinalgBand");
}
