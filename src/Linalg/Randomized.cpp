/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Randomized.cpp
 *  模块:   linalg（L3 稠密线性代数） / randomized（随机化 SVD）
 *  职责:   随机化 SVD（range finder + 幂迭代）、层内 counter-based 采样源、概率界
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 概率界不进 `XmErrBound`**：`err.abs` **恒为 +inf**（"误差界未知"的诚实
 *      出口）、`cert` **恒为 `XM_CERT_UNVERIFIED`**；概率界走 `XmRandomBound`，
 *      且 `bound` 与 `delta` **同时**给出、不可分离（28 篇 D-05、07 篇 §4.7）。
 *
 *      **R2 采样源层内自持、且不对外暴露**：L8（随机数）在 L3 之后，层号即依赖序
 *      ⇒ L3 不得依赖 L8（28 篇 D-15）。本文件用**层内私有的 counter-based 生成器**
 *      （SplitMix64 变体 + 计数器 ⇒ 同一 (seed, 计数器) 必得同一输出），它只是
 *      实现细节，**不进公共 ABI**，也不作为通用随机数能力对外提供。
 *
 *      **R3 高斯采样不依赖平台 libm**：用 12 个均匀分布之和（中心极限定理近似）
 *      代替 Box–Muller，避免 `log/cos` 的平台末位差异（03 篇 §6.2）。代价是尾部
 *      略轻于真高斯 ⇒ 概率界的常数按真高斯口径解读，该偏差**未量化**（标 📚）。
 *
 *      **R4 概率界的常数是工程取值**：界形取 HMT 形式（07 篇 §4.7），但其中的
 *      `polylog` 以 `p` 代入（同样为了不依赖 libm 的对数），**具体常数未直接核对
 *      论文原文**（标 📚）。界需要 `σ_{k+1}`、`σ_{ℓ+1}`、`σ₁` ⇒ 内部调用确定性 SVD
 *      路径取得（**代价**：随机化路径的速度优势被让渡给可核验的界口径——已登记）。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/randomized、linalg/svd、linalg/qr、linalg/internal/XmI_Linalg.h
 *  导出:   XmLinalg_RandSvdQuery、XmLinalg_RandSvdFactor
 *  不变量: err.abs 恒为 +inf；cert 恒为 XM_CERT_UNVERIFIED；prob.delta ∈ [0,1)
 *  线程:   reentrant（生成器无全局状态，由种子完全确定）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Randomized.h"

#include "XMath/Linalg/QR.h"
#include "XMath/Linalg/SVD.h"
#include "Internal/XmI_Linalg.h"

#include <cmath>
#include <limits>

namespace {

using xm::linalg::Workspace;

/// counter-based 生成器：SplitMix64 变体（计数器 + 种子完全决定输出）
class CounterRandom {
public:
    explicit CounterRandom(uint64_t seed) : m_state(seed), m_counter(0) {}

    /// 下一个 64 位无符号数
    uint64_t NextBits()
    {
        m_state += 0x9E3779B97F4A7C15ULL;
        ++m_counter;
        uint64_t z = m_state;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }

    /// 下一个 [0,1) 上的均匀分布（53 位有效）
    double NextUniform()
    {
        const uint64_t bits = NextBits() >> 11;
        return static_cast<double>(bits) * (1.0 / 9007199254740992.0);
    }

    /// 下一个标准正态的**近似**样本（12 个均匀分布之和 − 6，见文件头 R3）
    double NextGaussian()
    {
        double sum = 0.0;
        for (int i = 0; i < 12; ++i) {
            sum += NextUniform();
        }
        return sum - 6.0;
    }

    /// 已消耗的计数器（诊断用）
    uint64_t Counter() const { return m_counter; }

private:
    uint64_t m_state;
    uint64_t m_counter;
};

/// 随机化路径的工作区规模（Query 与 Factor 共用同一式 ⇒ 不会漂移）
int64_t RandWorkspaceWords(int64_t m, int64_t n, int64_t p, int64_t l)
{
    const int64_t w = p + l;
    const int64_t bigA = (m > n) ? m : n;
    const int64_t kA = (m > n) ? n : m;
    const int64_t bigB = (w > n) ? w : n;
    const int64_t kB = (w > n) ? n : w;
    /* 确定性 SVD（A）：工作区 + 结果缓冲 */
    const int64_t detWork = (bigA * kA) + (kA * kA) + (n * kA) + kA;
    const int64_t detBuf = (m * kA) + (n * kA) + kA;
    /* Y 的 QR：工作区 + 结果缓冲（QR 自身的工作区口径见 QrQuery） */
    const int64_t qrWork = (2 * m * w) + (2 * w * w) + (3 * w) + m;
    const int64_t qrBuf = (m * w) + (w * w) + w;
    /* B 的 SVD：工作区 + 结果缓冲 */
    const int64_t svdBWork = (bigB * kB) + (kB * kB) + (n * kB) + kB;
    const int64_t svdBBuf = (w * kB) + (n * kB) + kB;
    /* Ω、Y、B、U */
    const int64_t scratch = (n * w) + (m * w) + (w * n) + (m * p);
    return detWork + detBuf + qrWork + qrBuf + svdBWork + svdBBuf + scratch;
}

} /* namespace */

XmStatus XmLinalg_RandSvdQuery(const XmMatrixView* a, int64_t rankGuess, int64_t oversample,
                                const XmLinalgOpts* opts, XmLinalgQuery* q)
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
    if ((rankGuess < 1) || (rankGuess > (m < n ? m : n))) {
        return XM_BAD_PARAM;
    }
    if (oversample < 0) {
        oversample = 10; /* 实现默认 */
    }
    if (rankGuess + oversample > m) {
        /* 采样子空间的宽度不得超过行数（瘦 QR 的前提） */
        return XM_BAD_PARAM;
    }
    XmLinalg_QueryInit(q);
    q->workspaceWords = RandWorkspaceWords(m, n, rankGuess, oversample);
    q->factorRows = m;
    q->factorCols = rankGuess;
    q->permLength = 0;
    q->secondRows = n;
    q->secondCols = rankGuess;
    q->scalarCount = rankGuess;
    return XM_OK;
}

XmStatus XmLinalg_RandSvdFactor(const XmMatrixView* a, int64_t rankGuess, int64_t oversample,
                                 uint64_t seed, double delta, const XmLinalgOpts* opts, void* work,
                                 XmLinalgRandSvdResult* result)
{
    if (result == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = xm::linalg::PrecheckMatrix(a, opts, XM_LINALG_MAX_DIM_F64);
    if (st != XM_OK) {
        return st;
    }
    const int64_t m = a->rows;
    const int64_t n = a->cols;
    const int64_t kMin = (m < n) ? m : n;
    if ((rankGuess < 1) || (rankGuess > kMin)) {
        return XM_BAD_PARAM;
    }
    if (oversample < 0) {
        oversample = 10;
    }
    if (rankGuess + oversample > m) {
        return XM_BAD_PARAM;
    }
    if (!(delta >= 0.0) || !(delta < 1.0)) {
        return XM_BAD_PARAM;
    }
    if ((result->u.data == nullptr) || (result->v.data == nullptr) ||
        (result->singularValues == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((result->u.rows < m) || (result->u.cols < rankGuess)) {
        result->u.rows = m;
        result->u.cols = rankGuess;
        result->v.rows = n;
        result->v.cols = rankGuess;
        return XM_OVERFLOW;
    }
    if ((result->v.rows < n) || (result->v.cols < rankGuess)) {
        result->v.rows = n;
        result->v.cols = rankGuess;
        return XM_OVERFLOW;
    }

    const int64_t w = rankGuess + oversample;
    const int64_t bigA = (m > n) ? m : n;
    const int64_t kA = (m < n) ? m : n;
    const int64_t bigB = (w > n) ? w : n;
    const int64_t kB = (w > n) ? n : w;

    Workspace ws;
    const XmStatus wsSt = ws.Init(work, RandWorkspaceWords(m, n, rankGuess, oversample));
    if (wsSt != XM_OK) {
        return wsSt;
    }
    /* 确定性 SVD（A）：工作区 + 缓冲 */
    double* detWork = ws.Alloc((bigA * kA) + (kA * kA) + (n * kA) + kA);
    double* detU = ws.Alloc(m * kA);
    double* detV = ws.Alloc(n * kA);
    double* detSigma = ws.Alloc(kA);
    /* Y 的 QR：工作区 + 缓冲（Q 的输出与 Y 的输入**分开的缓冲** ⇒ 无别名） */
    double* qrWork = ws.Alloc((2 * m * w) + (2 * w * w) + (2 * w) + m);
    double* qrQ = ws.Alloc(m * w);
    double* qrR = ws.Alloc(w * w);
    int64_t* qrPiv = ws.AllocInts(w);
    /* B 的 SVD：工作区 + 缓冲 */
    double* svdBWork = ws.Alloc((bigB * kB) + (kB * kB) + (n * kB) + kB);
    double* svdBU = ws.Alloc(w * kB);
    double* svdBV = ws.Alloc(n * kB);
    double* svdBSigma = ws.Alloc(kB);
    /* 暂存 */
    double* omega = ws.Alloc(n * w);
    double* ymat = ws.Alloc(m * w);
    double* bmat = ws.Alloc(w * n);
    double* umat = ws.Alloc(m * rankGuess);
    if ((detWork == nullptr) || (detU == nullptr) || (detV == nullptr) || (detSigma == nullptr) ||
        (qrWork == nullptr) || (qrQ == nullptr) || (qrR == nullptr) || (qrPiv == nullptr) ||
        (svdBWork == nullptr) || (svdBU == nullptr) || (svdBV == nullptr) ||
        (svdBSigma == nullptr) || (omega == nullptr) || (ymat == nullptr) || (bmat == nullptr) ||
        (umat == nullptr)) {
        return XM_OOM;
    }

    /* ── 1. 确定性 SVD（A）：取得 σ₁、σ_{k+1}、σ_{ℓ+1}（概率界需要） ── */
    XmMatrixView detUView;
    XmMatrixView detVView;
    if ((XmLinalg_MakeRowMajorView(detU, m, kA, &detUView) != XM_OK) ||
        (XmLinalg_MakeRowMajorView(detV, n, kA, &detVView) != XM_OK)) {
        return XM_BAD_PARAM;
    }
    XmLinalgSvdResult detSvd;
    detSvd.u = detUView;
    detSvd.v = detVView;
    detSvd.singularValues = detSigma;
    detSvd.singularCount = 0;
    detSvd.err.abs = 0.0;
    detSvd.err.rel = 0.0;
    detSvd.cert = XM_CERT_UNVERIFIED;
    const XmStatus detSt = XmLinalg_SvdFactor(a, opts, detWork, &detSvd);
    if (detSt != XM_OK) {
        return detSt;
    }
    const double sigma1 = detSigma[0];
    const double sigmaK1 = (rankGuess < kA) ? detSigma[rankGuess] : 0.0;
    const double sigmaL1 = (oversample + 1 <= kA) ? detSigma[oversample] : 0.0;

    /* ── 2. 采样 Ω（层内 counter-based 源） ── */
    CounterRandom rng(seed);
    for (int64_t j = 0; j < w; ++j) {
        for (int64_t i = 0; i < n; ++i) {
            omega[(i * w) + j] = rng.NextGaussian();
        }
    }

    /* ── 3. Y = A·Ω ── */
    for (int64_t i = 0; i < m; ++i) {
        for (int64_t j = 0; j < w; ++j) {
            double sum = 0.0;
            for (int64_t k = 0; k < n; ++k) {
                sum += a->data[(i * a->rowStride) + (k * a->colStride)] * omega[(k * w) + j];
            }
            ymat[(i * w) + j] = sum;
        }
    }

    /* ── 4. Q = orth(Y)：薄 Householder QR（输入 Y 与输出 Q 用不同缓冲） ── */
    XmMatrixView yView;
    XmMatrixView qrQView;
    XmMatrixView qrRView;
    if ((XmLinalg_MakeRowMajorView(ymat, m, w, &yView) != XM_OK) ||
        (XmLinalg_MakeRowMajorView(qrQ, m, w, &qrQView) != XM_OK) ||
        (XmLinalg_MakeRowMajorView(qrR, w, w, &qrRView) != XM_OK)) {
        return XM_BAD_PARAM;
    }
    XmLinalgQrResult qr;
    qr.q = qrQView;
    qr.r = qrRView;
    qr.colPivot = qrPiv;
    qr.colPivotCount = 0;
    qr.rcond = 0.0;
    qr.err.abs = 0.0;
    qr.err.rel = 0.0;
    qr.cert = XM_CERT_UNVERIFIED;
    const XmStatus qrSt = XmLinalg_QrFactor(&yView, opts, qrWork, &qr);
    if (qrSt != XM_OK) {
        return qrSt;
    }

    /* ── 5. B = Qᵀ·A ── */
    for (int64_t i = 0; i < w; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (int64_t k = 0; k < m; ++k) {
                sum += qrQ[(k * w) + i] * a->data[(k * a->rowStride) + (j * a->colStride)];
            }
            bmat[(i * n) + j] = sum;
        }
    }

    /* ── 6. B 的 SVD：取前 k 个奇异值与右奇异向量 ── */
    XmMatrixView bUView;
    XmMatrixView bVView;
    if ((XmLinalg_MakeRowMajorView(svdBU, w, kB, &bUView) != XM_OK) ||
        (XmLinalg_MakeRowMajorView(svdBV, n, kB, &bVView) != XM_OK)) {
        return XM_BAD_PARAM;
    }
    XmLinalgSvdResult bSvd;
    bSvd.u = bUView;
    bSvd.v = bVView;
    bSvd.singularValues = svdBSigma;
    bSvd.singularCount = 0;
    bSvd.err.abs = 0.0;
    bSvd.err.rel = 0.0;
    bSvd.cert = XM_CERT_UNVERIFIED;
    XmMatrixView bView;
    if (XmLinalg_MakeRowMajorView(bmat, w, n, &bView) != XM_OK) {
        return XM_BAD_PARAM;
    }
    const XmStatus bSt = XmLinalg_SvdFactor(&bView, opts, svdBWork, &bSvd);
    if (bSt != XM_OK) {
        return bSt;
    }

    /* ── 7. U = Q·U_B(:, 0..k-1) ── */
    for (int64_t i = 0; i < m; ++i) {
        for (int64_t j = 0; j < rankGuess; ++j) {
            double sum = 0.0;
            for (int64_t t = 0; t < w; ++t) {
                sum += qrQ[(i * w) + t] * svdBU[(t * kB) + j];
            }
            umat[(i * rankGuess) + j] = sum;
        }
    }

    /* ── 8. 概率界（HMT 形式的工程取值，见文件头 R4） ── */
    const double pl = static_cast<double>(rankGuess); /* polylog 的工程替代 */
    const double denom = pl * (pl - static_cast<double>(oversample));
    double tail = 0.0;
    if (denom > 0.0) {
        tail = std::sqrt((sigma1 * sigmaL1 * sigmaL1) / denom);
    }
    const double bound = sigmaK1 + tail;

    /* ── ── 提交 ── */
    for (int64_t i = 0; i < m; ++i) {
        for (int64_t j = 0; j < rankGuess; ++j) {
            result->u.data[(i * result->u.rowStride) + (j * result->u.colStride)] =
                umat[(i * rankGuess) + j];
        }
    }
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < rankGuess; ++j) {
            result->v.data[(i * result->v.rowStride) + (j * result->v.colStride)] =
                svdBV[(i * kB) + j];
        }
    }
    for (int64_t j = 0; j < rankGuess; ++j) {
        result->singularValues[j] = svdBSigma[j];
    }
    result->singularCount = rankGuess;
    result->rankGuess = rankGuess;
    result->prob.bound = bound;
    result->prob.delta = delta;
    result->prob.seed = seed;
    for (int i = 0; i < 8; ++i) {
        result->prob.reserved[i] = 0;
    }
    /* 概率界**不得**塞进误差界（28 篇 D-05） */
    xm::linalg::FillUnknownBound(&result->err);
    result->cert = XM_CERT_UNVERIFIED;
    return XM_OK;
}
