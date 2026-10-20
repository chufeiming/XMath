/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestLinalgRandomized.cpp
 *  模块:   tests/Unit/Linalg（随机化路径）
 *  职责:   随机化 SVD 的验收锚点 16–18：误差界不冒充、概率界成对给出、位级可复现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **锚点 16 是"诚实性断言"**：随机化路径给出的是**概率界**（"以概率 1−δ
 *      成立"），不是最坏情形上界 ⇒ 把它塞进 `XmErrBound` 就是冒充。故断言
 *      `err.abs == +inf`（误差界未知）且 `cert == XM_CERT_UNVERIFIED`。
 *
 *      **锚点 17 要求界与成功率不可分离**：概率界与失败概率必须同时返回，
 *      缺一即违约（07 篇 §4.7）。
 *
 *      **锚点 18 的可复现性来自种子**：同一 (A, k, ℓ, seed) 必得逐位相同的
 *      奇异值与界（层内私有 counter-based 生成器，03 篇 §6）。
 *
 *      **质量对照用低秩构造矩阵**：A 的秩为 3 ⇒ range finder 抽到的子空间就是
 *      range(A) ⇒ 捕获的奇异值应精确等于构造时的谱（这验证了算法本身，而
 *      不是只验证"返回了数字"）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Unit/Linalg/LinalgTestUtil.h、
 *          Linalg 公共头
 *  导出:   XmTest_LinalgRandomized_Run
 *  不变量: 本套件全绿 ⇒ 误差界恒为未知、概率界与 δ 成对给出、同种子两次调用
 *          逐位相同
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"
#include "XMath/Linalg/Randomized.h"

#include <cmath>
#include <cstdint>

#include "Framework/Assert.h"
#include "Framework/Case.h"
#include "Unit/Linalg/LinalgTestUtil.h"

namespace {

/// 构造低秩矩阵 A = U₁·diag(d)·V₁ᵀ（秩 = 3）
void BuildLowRank(int64_t m, int64_t n, const double* d, uint64_t& state, double* a)
{
    double u[512];
    double v[512];
    for (int64_t i = 0; i < m * m; ++i) {
        u[i] = 0.0;
    }
    for (int64_t i = 0; i < n * n; ++i) {
        v[i] = 0.0;
    }
    for (int64_t i = 0; i < m; ++i) {
        for (int64_t j = 0; j < 3; ++j) {
            u[(i * m) + j] = lt::NextUniform(state, -1.0, 1.0);
        }
    }
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < 3; ++j) {
            v[(i * n) + j] = lt::NextUniform(state, -1.0, 1.0);
        }
    }
    /* 正交化（Gram–Schmidt；测试侧的构造，与被测实现无关） */
    for (int64_t j = 0; j < 3; ++j) {
        for (int64_t p = 0; p < j; ++p) {
            double dot = 0.0;
            for (int64_t i = 0; i < m; ++i) {
                dot += u[(i * m) + j] * u[(i * m) + p];
            }
            for (int64_t i = 0; i < m; ++i) {
                u[(i * m) + j] -= dot * u[(i * m) + p];
            }
        }
        double nrm = 0.0;
        for (int64_t i = 0; i < m; ++i) {
            nrm += u[(i * m) + j] * u[(i * m) + j];
        }
        nrm = std::sqrt(nrm);
        for (int64_t i = 0; i < m; ++i) {
            u[(i * m) + j] /= nrm;
        }
    }
    for (int64_t j = 0; j < 3; ++j) {
        for (int64_t p = 0; p < j; ++p) {
            double dot = 0.0;
            for (int64_t i = 0; i < n; ++i) {
                dot += v[(i * n) + j] * v[(i * n) + p];
            }
            for (int64_t i = 0; i < n; ++i) {
                v[(i * n) + j] -= dot * v[(i * n) + p];
            }
        }
        double nrm = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            nrm += v[(i * n) + j] * v[(i * n) + j];
        }
        nrm = std::sqrt(nrm);
        for (int64_t i = 0; i < n; ++i) {
            v[(i * n) + j] /= nrm;
        }
    }
    for (int64_t i = 0; i < m * n; ++i) {
        a[i] = 0.0;
    }
    for (int64_t t = 0; t < 3; ++t) {
        for (int64_t i = 0; i < m; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                a[(i * n) + j] += d[t] * u[(i * m) + t] * v[(j * n) + t];
            }
        }
    }
}

} /* namespace */

int XmTest_LinalgRandomized_Run(void)
{
    xmt::Case c;
    c.Reset();

    const int64_t m = 10;
    const int64_t n = 6;
    const int64_t k = 3;
    const int64_t oversample = 2;
    const uint64_t seed = 0x0123456789ABCDEFULL;
    const double delta = 0.1;

    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);

    uint64_t state = 0x77777777ULL;
    double trueD[3] = {3.0, 2.0, 1.0};
    double a[60];
    BuildLowRank(m, n, trueD, state, a);

    XmMatrixView av;
    c.Status(XmLinalg_MakeRowMajorView(a, m, n, &av), XM_OK, "输入视图构造");

    XmLinalgQuery q = {};
    c.Status(XmLinalg_RandSvdQuery(&av, k, oversample, &opts, &q), XM_OK, "随机化 SVD 容量查询");
    c.Check(q.scalarCount == k, "随机化 SVD 容量查询：奇异值个数 = 目标秩");

    double uBuf[60];
    double vBuf[60];
    double sigma[3];
    XmMatrixView uv;
    XmLinalg_MakeRowMajorView(uBuf, m, k, &uv);
    XmMatrixView vv;
    XmLinalg_MakeRowMajorView(vBuf, n, k, &vv);

    XmLinalgRandSvdResult res = {};
    res.u = uv;
    res.v = vv;
    res.singularValues = sigma;
    double work[16384];
    const XmStatus st =
        XmLinalg_RandSvdFactor(&av, k, oversample, seed, delta, &opts, work, &res);
    c.Status(st, XM_OK, "随机化 SVD");

    /* ── 锚点 16：误差界不得冒充（概率界不进 XmErrBound） ── */
    c.Check(!Xm_IsFinite(res.err.abs), "锚点 16：随机化路径的 err.abs 恒为 +inf（误差界未知）");
    c.Check(res.cert == XM_CERT_UNVERIFIED, "锚点 16：随机化路径的 cert 恒为 UNVERIFIED");

    /* ── 锚点 17：概率界与失败概率成对给出 ── */
    c.Check(Xm_IsFinite(res.prob.bound), "锚点 17：概率界 bound 已给出且有限");
    c.Check(res.prob.bound >= 0.0, "锚点 17：概率界非负");
    c.Check((res.prob.delta >= 0.0) && (res.prob.delta < 1.0), "锚点 17：δ ∈ [0,1)");
    c.Check(res.prob.delta == delta, "锚点 17：δ 与请求一致");
    c.Check(res.prob.seed == seed, "锚点 17：种子随结果返回（可复现）");

    /* ── 质量对照：低秩矩阵的谱应被精确捕获 ── */
    for (int64_t i = 0; i < k; ++i) {
        const double rel = std::fabs(sigma[i] - trueD[i]) / trueD[i];
        c.Check(rel <= 1.0e-8, "随机化 SVD：低秩样本捕获的奇异值与构造谱一致");
    }
    c.Check(res.singularCount == k, "随机化 SVD：奇异值个数 = 目标秩");
    c.Check(res.rankGuess == k, "随机化 SVD：结果记录了本次请求的秩");

    /* ── 锚点 18：同种子两次调用逐位相同 ── */
    {
        double uBuf2[60];
        double vBuf2[60];
        double sigma2[3];
        XmMatrixView uv2;
        XmLinalg_MakeRowMajorView(uBuf2, m, k, &uv2);
        XmMatrixView vv2;
        XmLinalg_MakeRowMajorView(vBuf2, n, k, &vv2);
        XmLinalgRandSvdResult res2 = {};
        res2.u = uv2;
        res2.v = vv2;
        res2.singularValues = sigma2;
        double work2[16384];
        const XmStatus st2 =
            XmLinalg_RandSvdFactor(&av, k, oversample, seed, delta, &opts, work2, &res2);
        c.Status(st2, XM_OK, "随机化 SVD（第二次调用）");
        for (int64_t i = 0; i < k; ++i) {
            c.Ulp("锚点 18：同种子的奇异值逐位相同", sigma[i], sigma2[i], 0.0);
        }
        c.Ulp("锚点 18：同种子的概率界逐位相同", res.prob.bound, res2.prob.bound, 0.0);
        c.Check(res2.prob.seed == res.prob.seed, "锚点 18：种子随结果返回（两次一致）");
    }

    return c.Report("LinalgRandomized");
}
