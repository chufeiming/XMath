/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Oracle.cpp
 *  模块:   gpu（横切-G GPU 加速） / oracle（CPU oracle 反查）
 *  职责:   用独立 CPU 参考实现反查归约结果，给出偏差统计与分档门禁判定
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 参考实现必须与被测核「结构上分离」**（17 篇 §1.4）：GPU 路径的正确性
 *      不能自证 ⇒ 本文件的参考累加器**不复用**被测核（`src/Gpu/Reduce.cpp`）的代码
 *      路径，而是**独立重写**一遍同一结合序 ⇒ 参考与被测**同源但不同实现**。
 *
 *      **R2 同源 ⇒ 判别力有限，必须如实标注**：本机构型**没有 GPU** ⇒ 被测侧与
 *      oracle 侧跑在**同一后端**（CPU 参考后端）⇒ 这不是跨后端验证 ⇒ 报告里
 *      `sameSource` **必为 1**、`XM_GPU_FLAG_ORACLE_SAME_SOURCE` **必置位**。
 *
 *      **R3 分档阈值按规模取**（17 篇 §4.3）：`n <= 1e3` ⇒ `8·ULP`；
 *      `n > 1e3` ⇒ `4·log2(n)·u`（`u = 2⁻⁵³`）⇒ 实现按**绝对**阈值判定。
 *------------------------------------------------------------------------------
 *  依赖:   gpu/verify（公共契约面）、gpu/internal/gpucommon（层内私有工具）
 *  导出:   XmGpu_OracleCheck
 *  不变量: ① 成功路径上 `out` **全写**；失败路径上**不写**（22 篇 §3.1）；
 *          ② 本机构型（无 GPU）下 `out->sameSource == 1`
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev1  初版（W-GPU：横切-G CPU oracle 反查首批）
 *============================================================================*/
#include "XMath/Gpu/Verify.h"

#include "Gpu/Internal/XmI_GpuCommon.hpp"

#include <cmath>
#include <cstring>

namespace {

/// **独立**的顺序累加（与被测核不同代码路径；同结合序）
double RefSumSequential(const double* v, int64_t n)
{
    double acc = 0.0;
    int64_t i = 0;
    while (i < n) {
        acc = acc + v[i];
        ++i;
    }
    return acc;
}

/// **独立**的树形累加（同一二分规则 `mid = lo + (hi−lo)/2`；不同代码路径）
double RefSumTree(const double* v, int64_t lo, int64_t hi)
{
    if (hi - lo <= 1) {
        return v[lo];
    }
    const int64_t mid = lo + (hi - lo) / 2;
    const double left = RefSumTree(v, lo, mid);
    const double right = RefSumTree(v, mid, hi);
    return left + right;
}

/// **独立**的补偿累加（Kahan-Babuška；与被测核的 Neumaier **算法不同** ⇒ 末位可差）
double RefSumKahan(const double* v, int64_t n)
{
    double sum = 0.0;
    double comp = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        const double y = v[i] - comp;
        const double t = sum + y;
        comp = (t - sum) - y;
        sum = t;
    }
    return sum;
}

/// 独立参考的求和（按结合序选择算法）
double RefSum(XmGpuReduceOrder order, const double* v, int64_t n)
{
    if (order == XM_GPU_REDUCE_SEQUENTIAL) {
        return RefSumSequential(v, n);
    }
    if (order == XM_GPU_REDUCE_COMPENSATED) {
        return RefSumKahan(v, n);
    }
    return RefSumTree(v, 0, n);
}

/// 独立参考的**高精度**求和（Neumaier；用于误差界自洽性检查）
double AccurateSum(const double* v, int64_t n)
{
    xm::gpu::NeumaierSum acc;
    for (int64_t i = 0; i < n; ++i) {
        acc.Add(v[i]);
    }
    return acc.Total();
}

/// 独立参考的最小值 / 最大值（不做算术）
double RefMin(const double* v, int64_t n)
{
    double best = v[0];
    for (int64_t i = 1; i < n; ++i) {
        if (v[i] < best) {
            best = v[i];
        }
    }
    return best;
}

double RefMax(const double* v, int64_t n)
{
    double best = v[0];
    for (int64_t i = 1; i < n; ++i) {
        if (v[i] > best) {
            best = v[i];
        }
    }
    return best;
}

/// 独立参考的平方和（补偿累加）
double AccurateSqSum(const double* v, int64_t n)
{
    xm::gpu::NeumaierSum acc;
    for (int64_t i = 0; i < n; ++i) {
        acc.Add(v[i] * v[i]);
    }
    return acc.Total();
}

/// 分档阈值（17 篇 §4.3）
/// @param[in] count     元素个数
/// @param[in] reference 参考值（相对偏差的量纲基准）
/// @return 绝对阈值
double ThresholdAbs(int64_t count, double reference)
{
    if (count <= 1000) {
        // 小规模：`8·ULP`（ULP 取参考值所在量级）
        return 8.0 * Xm_UlpSize(reference);
    }
    // 中大规模：`C·log2(n)·u`，C = 4（工程估算，17 篇 §4.3 登记为可推翻项）
    const double log2n = std::log2(static_cast<double>(count));
    return (4.0 * log2n * xm::gpu::UnitRoundoff) * std::fabs(reference);
}

/// 相对偏差（参考值为 0 时取「无穷」，不假装是 0）
double RelDeviation(double observed, double reference)
{
    const double absDev = std::fabs(observed - reference);
    if (xm::gpu::IsZeroBit(reference)) {
        if (xm::gpu::IsZeroBit(absDev)) {
            return 0.0;
        }
        return HUGE_VAL;
    }
    return absDev / std::fabs(reference);
}

}  // namespace

extern "C" {

XmStatus XmGpu_OracleCheck(const XmGpuPolicy* policy, const XmGpuOracleInput* in,
                            XmGpuOracleReport* out)
{
    if ((in == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (in->structSize != static_cast<uint32_t>(sizeof(XmGpuOracleInput))) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmGpuOracleReport))) {
        return XM_BAD_PARAM;
    }
    if ((in->kind != XM_GPU_REDUCE_KIND_SUM) && (in->kind != XM_GPU_REDUCE_KIND_MIN) &&
        (in->kind != XM_GPU_REDUCE_KIND_MAX) && (in->kind != XM_GPU_REDUCE_KIND_NORM2) &&
        (in->kind != XM_GPU_REDUCE_KIND_MEAN)) {
        return XM_BAD_PARAM;
    }
    if (in->count < 0) {
        return XM_BAD_PARAM;
    }
    if ((in->count > 0) && (in->values == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((in->biasSampleCount > 1) && (in->biasSampleLength < 1)) {
        return XM_BAD_PARAM;
    }

    XmGpuPolicy pol;
    std::memset(&pol, 0, sizeof pol);
    if (xm::gpu::ResolvePolicy(policy, &pol) != XM_OK) {
        return XM_BAD_PARAM;
    }
    if (pol.requireDevice != 0u) {
        const xm::gpu::BackendCaps caps = xm::gpu::ProbeBackend();
        if ((!caps.hasGpuBackend) || (caps.deviceCount <= 0)) {
            return XM_UNSUPPORTED;
        }
    }

    const int64_t count = in->count;
    if (count == 0) {
        // 空归约：mean 未定义 ⇒ 定义域外；其余族写单位元（17 篇 §5）。
        if (in->kind == XM_GPU_REDUCE_KIND_MEAN) {
            return XM_DOMAIN;
        }
    }

    // ── 被测侧：走**公共归约入口**（拿实测值 + 它**自报**的误差界）────────────
    double observed = 0.0;
    XmErrBound observedBound;
    observedBound.abs = 0.0;
    observedBound.rel = 0.0;
    XmGpuResultInfo observedInfo;
    std::memset(&observedInfo, 0, sizeof observedInfo);
    observedInfo.structSize = static_cast<uint32_t>(sizeof(XmGpuResultInfo));
    XmStatus st = XM_OK;
    if (in->kind == XM_GPU_REDUCE_KIND_MIN) {
        st = XmGpu_ReduceMin(&pol, in->values, count, &observed, &observedBound, &observedInfo);
    } else if (in->kind == XM_GPU_REDUCE_KIND_MAX) {
        st = XmGpu_ReduceMax(&pol, in->values, count, &observed, &observedBound, &observedInfo);
    } else if (in->kind == XM_GPU_REDUCE_KIND_NORM2) {
        st = XmGpu_ReduceNorm2(&pol, in->values, count, &observed, &observedBound,
                               &observedInfo);
    } else if (in->kind == XM_GPU_REDUCE_KIND_MEAN) {
        st = XmGpu_ReduceMean(&pol, in->values, count, &observed, &observedBound, &observedInfo);
    } else {
        st = XmGpu_ReduceSum(&pol, in->values, count, &observed, &observedBound, &observedInfo);
    }
    if (st != XM_OK) {
        return st;
    }

    // ── 参考侧：**独立**实现，同结合序 ──────────────────────────────────────
    double reference = 0.0;
    if (count == 0) {
        if (in->kind == XM_GPU_REDUCE_KIND_MIN) {
            reference = HUGE_VAL;
        } else if (in->kind == XM_GPU_REDUCE_KIND_MAX) {
            reference = -HUGE_VAL;
        } else {
            reference = 0.0;
        }
    } else if (in->kind == XM_GPU_REDUCE_KIND_MIN) {
        reference = RefMin(in->values, count);
    } else if (in->kind == XM_GPU_REDUCE_KIND_MAX) {
        reference = RefMax(in->values, count);
    } else if (in->kind == XM_GPU_REDUCE_KIND_NORM2) {
        reference = std::sqrt(AccurateSqSum(in->values, count));
    } else if (in->kind == XM_GPU_REDUCE_KIND_MEAN) {
        reference = AccurateSum(in->values, count) / static_cast<double>(count);
    } else {
        reference = RefSum(pol.reduceOrder, in->values, count);
    }

    const double absDev = std::fabs(observed - reference);
    const double relDev = RelDeviation(observed, reference);
    const double threshold = ThresholdAbs(count, reference);
    const bool within = (absDev <= threshold);

    // ── 误差界自洽性：自报的界是否**真的**包住了高精度参考值 ────────────────
    double accurate = reference;
    double accurateBound = 0.0;
    if (count > 0) {
        if (in->kind == XM_GPU_REDUCE_KIND_NORM2) {
            accurate = std::sqrt(AccurateSqSum(in->values, count));
            const double gamma = xm::gpu::GammaComp(static_cast<double>(count));
            accurateBound = (gamma + (2.0 * xm::gpu::UnitRoundoff)) *
                            std::sqrt(xm::gpu::SqSumBound(in->values, count));
        } else if (in->kind == XM_GPU_REDUCE_KIND_MEAN) {
            accurate = AccurateSum(in->values, count) / static_cast<double>(count);
            const double gamma = xm::gpu::GammaComp(static_cast<double>(count));
            accurateBound =
                ((gamma + xm::gpu::UnitRoundoff) * xm::gpu::AbsSumBound(in->values, count)) /
                static_cast<double>(count);
        } else if ((in->kind != XM_GPU_REDUCE_KIND_MIN) &&
                   (in->kind != XM_GPU_REDUCE_KIND_MAX)) {
            accurate = AccurateSum(in->values, count);
            const double gamma = xm::gpu::GammaComp(static_cast<double>(count));
            accurateBound = gamma * xm::gpu::AbsSumBound(in->values, count);
        }
    }
    const bool boundConsistent =
        (std::fabs(observed - accurate) <= (observedBound.abs + accurateBound));

    // ── 调用方给的实测值与本层复算值是否一致 ────────────────────────────────
    uint8_t observedMismatch = 0u;
    if (in->observed != nullptr) {
        if (std::bit_cast<uint64_t>(*in->observed) != std::bit_cast<uint64_t>(observed)) {
            observedMismatch = 1u;
        }
    }

    // ── 系统性偏差子检查：在**互不重叠的等长块**上统计相对偏差 ───────────────
    int64_t sampleCount = 0;
    double meanRel = 0.0;
    double stdRel = 0.0;
    bool biasOk = true;
    if ((in->biasSampleCount > 1) && (in->biasSampleLength > 0)) {
        const int64_t n = static_cast<int64_t>(in->biasSampleCount);
        const int64_t len = static_cast<int64_t>(in->biasSampleLength);
        if ((n * len) <= count) {
            sampleCount = n;
            double sum = 0.0;
            for (int64_t b = 0; b < n; ++b) {
                const int64_t offset = b * len;
                double obs = 0.0;
                XmErrBound bb;
                bb.abs = 0.0;
                bb.rel = 0.0;
                XmGpuResultInfo tmp;
                std::memset(&tmp, 0, sizeof tmp);
                tmp.structSize = static_cast<uint32_t>(sizeof(XmGpuResultInfo));
                const XmStatus bst =
                    XmGpu_ReduceSum(&pol, in->values + offset, len, &obs, &bb, &tmp);
                if (bst != XM_OK) {
                    return bst;
                }
                const double ref = RefSum(pol.reduceOrder, in->values + offset, len);
                sum += RelDeviation(obs, ref);
            }
            meanRel = sum / static_cast<double>(n);
            double var = 0.0;
            for (int64_t b = 0; b < n; ++b) {
                const int64_t offset = b * len;
                double obs = 0.0;
                XmErrBound bb;
                bb.abs = 0.0;
                bb.rel = 0.0;
                XmGpuResultInfo tmp;
                std::memset(&tmp, 0, sizeof tmp);
                tmp.structSize = static_cast<uint32_t>(sizeof(XmGpuResultInfo));
                const XmStatus bst =
                    XmGpu_ReduceSum(&pol, in->values + offset, len, &obs, &bb, &tmp);
                if (bst != XM_OK) {
                    return bst;
                }
                const double ref = RefSum(pol.reduceOrder, in->values + offset, len);
                const double d = RelDeviation(obs, ref) - meanRel;
                var += d * d;
            }
            stdRel = (n > 1) ? std::sqrt(var / static_cast<double>(n - 1)) : 0.0;
            // |mean(rel)| ≤ 4·std/sqrt(N)（17 篇 §4.3 的系统性偏差判据）
            const double limit = (4.0 * stdRel) / std::sqrt(static_cast<double>(n));
            if (std::fabs(meanRel) > limit) {
                biasOk = false;
            }
        }
    }

    // ── 同源判定（**本波诚实性的核心**：无 GPU ⇒ 同源 ⇒ 判别力有限）──────────
    const xm::gpu::BackendCaps caps = xm::gpu::ProbeBackend();
    const uint8_t sameSource = caps.hasGpuBackend ? 0u : 1u;

    XmGpuOracleReport report;
    std::memset(&report, 0, sizeof report);
    report.structSize = static_cast<uint32_t>(sizeof(XmGpuOracleReport));
    report.flags = XM_GPU_FLAG_CPU_ORACLE_CHECKED;
    if (within) {
        report.flags |= XM_GPU_FLAG_ORACLE_THRESHOLD_OK;
    }
    if (biasOk) {
        report.flags |= XM_GPU_FLAG_ORACLE_BIAS_OK;
    }
    if (sameSource != 0u) {
        report.flags |= XM_GPU_FLAG_ORACLE_SAME_SOURCE;
    }
    if (observedMismatch != 0u) {
        report.flags |= XM_GPU_FLAG_ORACLE_OBSERVED_MISMATCH;
    }
    if (boundConsistent) {
        report.flags |= XM_GPU_FLAG_ORACLE_BOUND_CONSISTENT;
    }
    report.sampleCount = sampleCount;
    report.maxAbsDeviation = absDev;
    report.maxRelDeviation = relDev;
    report.meanRelDeviation = meanRel;
    report.relStdDeviation = stdRel;
    report.thresholdAbs = threshold;
    report.withinThreshold = within ? 1u : 0u;
    report.biasWithinThreshold = biasOk ? 1u : 0u;
    report.sameSource = sameSource;
    report.observedMismatch = observedMismatch;
    report.boundConsistent = boundConsistent ? 1u : 0u;
    *out = report;
    return XM_OK;
}

}  // extern "C"
