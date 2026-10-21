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
 *
 *      **选项字段必须真被消费**：本套件额外断言两件事——① 过采样数 ℓ 的**单一
 *      来源**规则（结构体字段优先、与显式形参互斥或一致 ⇒ 冲突即坏参数）落地；
 *      ② 秩判定开关 `opts->rankDecision` 真的触发判定，且判定结果与专门的秩判定
 *      入口**逐位一致**（同一份判定规则），同时**不改变分解结果**（零数值变化）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Unit/Linalg/LinalgTestUtil.h、
 *          Linalg 公共头
 *  导出:   XmTest_LinalgRandomized_Run
 *  不变量: 本套件全绿 ⇒ 误差界恒为未知、概率界与 δ 成对给出、同种子两次调用
 *          逐位相同
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev2  补选项字段接线的断言（过采样数单一来源、秩判定开关）
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"
#include "XMath/Linalg/Randomized.h"
#include "XMath/Linalg/Rank.h"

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

    /* ── 选项字段接线：过采样数 ℓ 的单一来源（结构体字段 vs 显式形参） ── */
    {
        /* ① 结构体字段单独指定（显式形参未指定）⇒ 与显式形参同值时口径完全一致 */
        XmLinalgOpts optsField = {};
        XmLinalg_OptsInit(&optsField);
        optsField.oversample = oversample;
        XmLinalgQuery qf = {};
        c.Status(XmLinalg_RandSvdQuery(&av, k, -1, &optsField, &qf), XM_OK,
                 "过采样数：结构体字段单独指定 ⇒ 容量查询成功");
        c.Check(qf.workspaceWords == q.workspaceWords,
                "过采样数：结构体字段与显式形参同值 ⇒ 工作区口径一致");
        c.Check(qf.scalarCount == q.scalarCount,
                "过采样数：结构体字段与显式形参同值 ⇒ 标量出参个数一致");

        double uBuf3[60];
        double vBuf3[60];
        double sigma3[3];
        XmMatrixView uv3;
        XmLinalg_MakeRowMajorView(uBuf3, m, k, &uv3);
        XmMatrixView vv3;
        XmLinalg_MakeRowMajorView(vBuf3, n, k, &vv3);
        XmLinalgRandSvdResult res3 = {};
        res3.u = uv3;
        res3.v = vv3;
        res3.singularValues = sigma3;
        double work3[16384];
        const XmStatus st3 =
            XmLinalg_RandSvdFactor(&av, k, -1, seed, delta, &optsField, work3, &res3);
        c.Status(st3, XM_OK, "过采样数：结构体字段单独指定 ⇒ 随机化 SVD 成功");
        for (int64_t i = 0; i < k; ++i) {
            c.Ulp("过采样数：结构体字段指定的 ℓ 与显式形参同值 ⇒ 奇异值逐位相同",
                  sigma[i], sigma3[i], 0.0);
        }
        c.Ulp("过采样数：结构体字段指定的 ℓ 与显式形参同值 ⇒ 概率界逐位相同",
              res.prob.bound, res3.prob.bound, 0.0);

        /* ② 两个入口都指定且不相等 ⇒ 坏参数（互斥或一致，不静默取舍） */
        XmLinalgOpts optsConflict = {};
        XmLinalg_OptsInit(&optsConflict);
        optsConflict.oversample = oversample + 1;
        XmLinalgQuery qc = {};
        c.Status(XmLinalg_RandSvdQuery(&av, k, oversample, &optsConflict, &qc), XM_BAD_PARAM,
                 "过采样数：结构体字段与显式形参冲突 ⇒ 坏参数");
        c.Status(XmLinalg_RandSvdFactor(&av, k, oversample, seed, delta, &optsConflict,
                                         work3, &res3),
                 XM_BAD_PARAM, "过采样数：结构体字段与显式形参冲突 ⇒ 分解入口同样坏参数");

        /* ③ 结构体字段真的被消费：ℓ 变大 ⇒ 工作区变大（不是"填了没人读"） */
        XmLinalgOpts optsBig = {};
        XmLinalg_OptsInit(&optsBig);
        optsBig.oversample = oversample + 3;
        XmLinalgQuery qb = {};
        c.Status(XmLinalg_RandSvdQuery(&av, k, -1, &optsBig, &qb), XM_OK,
                 "过采样数：结构体字段单独指定（更大）⇒ 容量查询成功");
        c.Check(qb.workspaceWords > q.workspaceWords,
                "过采样数：结构体字段被消费（ℓ 变大 ⇒ 工作区变大）");
    }

    /* ── 选项字段接线：秩判定开关 `opts->rankDecision` ── */
    {
        /* ① 默认（rankDecision = 0）⇒ 不判定（"未判定"状态） */
        c.Check(res.rankResult.cert == XM_CERT_UNVERIFIED,
                "秩判定开关：未要求判定 ⇒ cert 为 UNVERIFIED（未判定态）");
        c.Check(res.rankResult.rank == 0, "秩判定开关：未要求判定 ⇒ 判定秩为 0");
        c.Check(res.rankResult.threshold == 0.0, "秩判定开关：未要求判定 ⇒ 阈值 τ 为 0");

        /* ② 要求判定 ⇒ 给出秩与阈值；与专门的秩判定入口对账（同一份判定规则） */
        XmLinalgOpts optsRank = {};
        XmLinalg_OptsInit(&optsRank);
        optsRank.rankDecision = 1;
        double uBuf4[60];
        double vBuf4[60];
        double sigma4[3];
        XmMatrixView uv4;
        XmLinalg_MakeRowMajorView(uBuf4, m, k, &uv4);
        XmMatrixView vv4;
        XmLinalg_MakeRowMajorView(vBuf4, n, k, &vv4);
        XmLinalgRandSvdResult res4 = {};
        res4.u = uv4;
        res4.v = vv4;
        res4.singularValues = sigma4;
        double work4[16384];
        const XmStatus st4 =
            XmLinalg_RandSvdFactor(&av, k, oversample, seed, delta, &optsRank, work4, &res4);
        c.Status(st4, XM_OK, "秩判定开关：要求判定 ⇒ 随机化 SVD 成功");
        c.Check(res4.rankResult.rank == 3, "秩判定开关：低秩样本的判定秩 = 3");
        c.Check(res4.rankResult.threshold > 0.0, "秩判定开关：判定阈值 τ 已给出");
        c.Check(res4.rankResult.bandWidth > 0.0, "秩判定开关：不可判带半宽 δ 已给出");

        XmLinalgQuery rq = {};
        c.Status(XmLinalg_RankQuery(&av, &optsRank, &rq), XM_OK, "秩判定容量查询");
        double rankWork[1024];
        XmLinalgRankResult rr = {};
        c.Status(XmLinalg_RankFactor(&av, &optsRank, rankWork, &rr), XM_OK, "秩判定");
        c.Check(res4.rankResult.rank == rr.rank, "秩判定开关：判定秩与秩判定入口一致");
        c.Check(res4.rankResult.rankLow == rr.rankLow, "秩判定开关：下界候选秩与秩判定入口一致");
        c.Check(res4.rankResult.rankHigh == rr.rankHigh, "秩判定开关：上界候选秩与秩判定入口一致");
        c.Ulp("秩判定开关：阈值 τ 与秩判定入口逐位相同", res4.rankResult.threshold, rr.threshold, 0.0);
        c.Ulp("秩判定开关：不可判带 δ 与秩判定入口逐位相同", res4.rankResult.bandWidth,
              rr.bandWidth, 0.0);
        c.Check(res4.rankResult.cert == rr.cert, "秩判定开关：判定 cert 与秩判定入口一致");

        /* ③ 开关不改变分解结果本身（零数值变化） */
        for (int64_t i = 0; i < k; ++i) {
            c.Ulp("秩判定开关：开关不改变奇异值（逐位相同）", sigma[i], sigma4[i], 0.0);
        }
        c.Ulp("秩判定开关：开关不改变概率界（逐位相同）", res.prob.bound, res4.prob.bound, 0.0);
    }

    return c.Report("LinalgRandomized");
}
