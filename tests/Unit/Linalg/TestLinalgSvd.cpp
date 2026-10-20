/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestLinalgSvd.cpp
 *  模块:   tests/Unit/Linalg（谱分解正确性）
 *  职责:   SVD 的验收锚点 12–13：奇异值精度、分解关系、奇异向量符号约定
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **锚点 12 的参考实现用"已知谱"构造**：本环境没有 MPFR / Arb 的高精度
 *      oracle（外部后端缺失），故改用**构造出精确已知谱**的矩阵
 *      `A = Σ d_i·q_i·q_iᵀ`（q_i 是固定正交阵 Q 的列）⇒ 其奇异值精确等于 d_i。
 *      这比"与另一个浮点实现对拍"更强：参考值不依赖任何被测代码。
 *      构造本身的舍入误差为 O(eps·‖A‖)，与 100·eps 的容差同量级且更小。
 *
 *      **锚点 13 只在左奇异向量上断言**：符号约定定义在 `u` 的列上（见
 *      SVD.h）；右奇异向量的符号由 `A = U·Σ·Vᵀ` 的耦合关系决定，两侧各自
 *      独立归一会破坏分解关系。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Unit/Linalg/LinalgTestUtil.h、
 *          Linalg 公共头
 *  导出:   XmTest_LinalgSvd_Run
 *  不变量: 本套件全绿 ⇒ 奇异值相对误差在界内、分解关系残差在界内、
 *          左奇异向量的符号约定恒成立
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"
#include "XMath/Linalg/SVD.h"

#include <cmath>
#include <cstdint>

#include "Framework/Assert.h"
#include "Framework/Case.h"
#include "Unit/Linalg/LinalgTestUtil.h"

namespace {

/// 构造正交阵 Q（固定 Givens 旋转的乘积；cos/sin 取 3-4-5 比例的近似）
void BuildOrthogonal(double* q, int64_t n)
{
    for (int64_t i = 0; i < n * n; ++i) {
        q[i] = 0.0;
    }
    for (int64_t i = 0; i < n; ++i) {
        q[(i * n) + i] = 1.0;
    }
    for (int64_t k = 0; k + 1 < n; ++k) {
        const double c = ((k % 2) == 0) ? 0.6 : 0.8;
        const double s = ((k % 2) == 0) ? 0.8 : 0.6;
        for (int64_t col = 0; col < n; ++col) {
            const double qkc = q[(k * n) + col];
            const double qjc = q[((k + 1) * n) + col];
            q[(k * n) + col] = (c * qkc) - (s * qjc);
            q[((k + 1) * n) + col] = (s * qkc) + (c * qjc);
        }
    }
}

/// A = Σ d_i·q_i·q_iᵀ（q_i 为 Q 的第 i 列）
void BuildSymmetricFromSpectrum(const double* q, const double* d, int64_t n, double* a)
{
    for (int64_t i = 0; i < n * n; ++i) {
        a[i] = 0.0;
    }
    for (int64_t t = 0; t < n; ++t) {
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                a[(i * n) + j] += d[t] * q[(i * n) + t] * q[(j * n) + t];
            }
        }
    }
}

} /* namespace */

int XmTest_LinalgSvd_Run(void)
{
    xmt::Case c;
    c.Reset();

    const int64_t n = 6;
    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);

    /* ── 锚点 12：奇异值与已知谱的相对误差 <= 100·eps ── */
    {
        double q[36];
        double d[6] = {4.0, 3.0, 2.0, 1.5, 1.0, 0.75};
        double a[36];
        BuildOrthogonal(q, n);
        BuildSymmetricFromSpectrum(q, d, n, a);

        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);
        double uBuf[36];
        double vBuf[36];
        double sigma[6];
        XmMatrixView uv;
        XmLinalg_MakeRowMajorView(uBuf, n, n, &uv);
        XmMatrixView vv;
        XmLinalg_MakeRowMajorView(vBuf, n, n, &vv);

        XmLinalgQuery qy = {};
        c.Status(XmLinalg_SvdQuery(&av, &opts, &qy), XM_OK, "SVD 容量查询");
        c.Check(qy.factorRows == n && qy.factorCols == n, "SVD 容量查询：U 的尺寸 = m×k");
        c.Check(qy.secondRows == n && qy.secondCols == n, "SVD 容量查询：V 的尺寸 = n×k");
        c.Check(qy.scalarCount == n, "SVD 容量查询：奇异值个数 = min(m,n)");

        XmLinalgSvdResult res = {};
        res.u = uv;
        res.v = vv;
        res.singularValues = sigma;
        double work[4096];
        const XmStatus st = XmLinalg_SvdFactor(&av, &opts, work, &res);
        c.Status(st, XM_OK, "SVD 分解");
        c.Check(res.singularCount == n, "SVD：奇异值个数 = min(m,n)");

        for (int64_t i = 0; i < n; ++i) {
            const double rel = std::fabs(sigma[i] - d[i]) / d[i];
            c.Check(rel <= 100.0 * XM_REAL_EPSILON,
                    "锚点 12：奇异值相对误差 <= 100·eps（与已知谱对拍）");
        }
        /* 降序 */
        bool descending = true;
        for (int64_t i = 0; i + 1 < n; ++i) {
            if (sigma[i] < sigma[i + 1]) {
                descending = false;
            }
        }
        c.Check(descending, "SVD：奇异值按降序排列");

        /* 分解关系：A = U·diag(σ)·Vᵀ */
        double rec[36];
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                double sum = 0.0;
                for (int64_t t = 0; t < n; ++t) {
                    sum += uBuf[(i * n) + t] * sigma[t] * vBuf[(j * n) + t];
                }
                rec[(i * n) + j] = sum;
            }
        }
        double diff = 0.0;
        for (int64_t i = 0; i < n * n; ++i) {
            const double dd = a[i] - rec[i];
            diff += dd * dd;
        }
        diff = std::sqrt(diff);
        c.Near("SVD：‖A − U·Σ·Vᵀ‖_F <= 64·eps·‖A‖_F", diff, 0.0,
               64.0 * XM_REAL_EPSILON * lt::NormFrob(a, n, n),
               "SVD 后向稳定界（常数取 64）");
    }

    /* ── 锚点 13：奇异向量符号约定（1000 组随机矩阵） ── */
    {
        uint64_t state = 0xABCDEF012345ULL;
        int64_t checked = 0;
        int64_t signViolations = 0;
        int64_t nonConverged = 0;
        for (int64_t trial = 0; trial < 1000; ++trial) {
            const int64_t m = 4 + (trial % 3); /* 4..6 */
            double a[36];
            double uBuf[36];
            double vBuf[36];
            double sigma[6];
            lt::FillRandom(a, m * m, state, -1.0, 1.0);
            XmMatrixView av;
            XmLinalg_MakeRowMajorView(a, m, m, &av);
            XmMatrixView uv;
            XmLinalg_MakeRowMajorView(uBuf, m, m, &uv);
            XmMatrixView vv;
            XmLinalg_MakeRowMajorView(vBuf, m, m, &vv);
            XmLinalgSvdResult res = {};
            res.u = uv;
            res.v = vv;
            res.singularValues = sigma;
            double work[4096];
            const XmStatus st = XmLinalg_SvdFactor(&av, &opts, work, &res);
            if (st != XM_OK) {
                ++nonConverged;
                continue;
            }
            ++checked;
            for (int64_t j = 0; j < m; ++j) {
                /* 首个达到最大绝对值的分量必须非负 */
                int64_t bestRow = 0;
                double bestAbs = -1.0;
                for (int64_t r = 0; r < m; ++r) {
                    const double v = std::fabs(uBuf[(r * m) + j]);
                    if (v > bestAbs) {
                        bestAbs = v;
                        bestRow = r;
                    }
                }
                if (uBuf[(bestRow * m) + j] < 0.0) {
                    ++signViolations;
                }
            }
        }
        c.Check(nonConverged == 0, "锚点 13：1000 组随机矩阵全部收敛");
        c.Check(checked == 1000, "锚点 13：随机矩阵样本数为 1000");
        c.Check(signViolations == 0, "锚点 13：左奇异向量的符号约定恒成立（首个最大绝对值分量非负）");
    }

    return c.Report("LinalgSvd");
}
