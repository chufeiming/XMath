/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Rank.cpp
 *  模块:   linalg（L3 稠密线性代数） / rank（秩判定）
 *  职责:   以奇异值为准的秩判定：阈值 τ、不可判带 δ 与两个候选秩
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 秩判定走 SVD 路径**：列主元 QR 的 `jpvt` 是**列主元排列，不等于**奇异值
 *      排名（07 篇 §4.6 的陷阱②）⇒ 本实现内部调用奇异值分解，阈值
 *      `τ = max(m,n)·eps·σ₁`，秩 = #{σᵢ > τ}。
 *
 *      **R2 阈值是启发式 ⇒ 不是 EXACT**：τ 的常数是经验值 ⇒ 判定结果最多是
 *      `XM_CERT_BOUNDED`；若某个 σᵢ 落在不可判带 `δ = 10·eps·σ₁` 内 ⇒
 *      `XM_CERT_INCONCLUSIVE` 并给出两个候选秩（03 篇 §4.1 的标准用法）。
 *
 *      **R3 秩不是误差量**：`err` 恒为 `abs = +inf`（"误差界未知"的诚实出口），
 *      残差型量另立类型（28 篇 D-14）。
 *
 *      **R4 判定规则只有一份实现**：`xm::linalg::DecideRank` 是层内**唯一**的秩判定
 *      实现（随机化 SVD 路径的 `rankDecision` 开关复用它）⇒ 同一矩阵在两个入口上
 *      的判定结果必然一致，不会因两处各写一遍规则而漂移。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/rank、linalg/svd、linalg/internal/XmI_Linalg.h
 *  导出:   XmLinalg_RankQuery、XmLinalg_RankFactor；
 *          xm::linalg::DecideRank（层内私有，声明见 linalg/internal/XmI_Linalg.h）
 *  不变量: rankLow <= rank <= rankHigh；rankHigh - rankLow <= 1；cert != XM_CERT_EXACT
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev2  判定规则抽成层内唯一的 DecideRank（供 rankDecision 开关复用）
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Rank.h"

#include "XMath/Linalg/SVD.h"
#include "Internal/XmI_Linalg.h"

#include <cmath>
#include <limits>

namespace {

using xm::linalg::Workspace;

} /* namespace */

namespace xm {
namespace linalg {

void DecideRank(const double* sigma, int64_t count, int64_t maxDim, XmLinalgRankResult* out)
{
    if ((out == nullptr) || (sigma == nullptr) || (count <= 0)) {
        return;
    }
    /* 阈值 τ = max(m,n)·eps·σ₁（07 篇 §4.6）：常数是经验值 ⇒ 结果最多 BOUNDED */
    const double sigma1 = sigma[0];
    const double eps = XM_REAL_EPSILON;
    const double tau = static_cast<double>(maxDim) * eps * sigma1;
    const double band = 10.0 * eps * sigma1;

    int64_t rank = 0;
    for (int64_t i = 0; i < count; ++i) {
        if (sigma[i] > tau) {
            ++rank;
        }
    }
    int64_t rankLow = rank;
    int64_t rankHigh = rank;
    bool inconclusive = false;
    for (int64_t i = 0; i < count; ++i) {
        const double diff = sigma[i] - tau;
        const double adiff = (diff < 0.0) ? -diff : diff;
        if (adiff < band) {
            inconclusive = true;
            const int64_t lo = (sigma[i] > tau) ? (rank - 1) : rank;
            const int64_t hi = (sigma[i] > tau) ? rank : (rank + 1);
            if (lo < rankLow) {
                rankLow = lo;
            }
            if (hi > rankHigh) {
                rankHigh = hi;
            }
        }
    }
    if (rankLow < 0) {
        rankLow = 0;
    }
    if (rankHigh > count) {
        rankHigh = count;
    }

    out->rank = rank;
    out->rankLow = rankLow;
    out->rankHigh = rankHigh;
    out->threshold = tau;
    out->bandWidth = band;
    /* 秩是判定量不是误差量（03 篇 §3.4）⇒ 误差界恒为"未知" */
    FillUnknownBound(&out->err);
    out->cert = inconclusive ? XM_CERT_INCONCLUSIVE : XM_CERT_BOUNDED;
}

} /* namespace linalg */
} /* namespace xm */

XmStatus XmLinalg_RankQuery(const XmMatrixView* a, const XmLinalgOpts* opts, XmLinalgQuery* q)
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
    const int64_t k = (m < n) ? m : n;
    const int64_t big = (m > n) ? m : n;
    XmLinalg_QueryInit(q);
    /* 工作区 = SVD 的工作区 + SVD 的结果缓冲（U / V / 奇异值） */
    q->workspaceWords = (big * k) + (k * k) + (n * k) + k + (m * k) + (n * k) + k;
    q->factorRows = 0;
    q->factorCols = 0;
    q->permLength = 0;
    q->secondRows = 0;
    q->secondCols = 0;
    q->scalarCount = k;
    return XM_OK;
}

XmStatus XmLinalg_RankFactor(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                              XmLinalgRankResult* result)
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
    const int64_t k = (m < n) ? m : n;
    const int64_t big = (m > n) ? m : n;

    Workspace ws;
    const XmStatus wsSt = ws.Init(work, (big * k) + (k * k) + (n * k) + k + (m * k) + (n * k) + k);
    if (wsSt != XM_OK) {
        return wsSt;
    }
    /* 奇异值分解的内部工作区（与 SVD 的 Query 同式） */
    double* svdWork = ws.Alloc((big * k) + (k * k) + (n * k) + k);
    double* uBuf = ws.Alloc(m * k);
    double* vBuf = ws.Alloc(n * k);
    double* sigBuf = ws.Alloc(k);
    if ((svdWork == nullptr) || (uBuf == nullptr) || (vBuf == nullptr) || (sigBuf == nullptr)) {
        return XM_OOM;
    }

    XmMatrixView uView;
    XmMatrixView vView;
    const XmStatus mkU = XmLinalg_MakeRowMajorView(uBuf, m, k, &uView);
    const XmStatus mkV = XmLinalg_MakeRowMajorView(vBuf, n, k, &vView);
    if ((mkU != XM_OK) || (mkV != XM_OK)) {
        return XM_BAD_PARAM;
    }
    XmLinalgSvdResult svd;
    svd.u = uView;
    svd.v = vView;
    svd.singularValues = sigBuf;
    svd.singularCount = 0;
    svd.err.abs = 0.0;
    svd.err.rel = 0.0;
    svd.cert = XM_CERT_UNVERIFIED;

    const XmStatus svdSt = XmLinalg_SvdFactor(a, opts, svdWork, &svd);
    if (svdSt != XM_OK) {
        return svdSt;
    }

    xm::linalg::DecideRank(sigBuf, k, big, result);
    return XM_OK;
}
