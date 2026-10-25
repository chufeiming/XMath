/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Reduce.cpp
 *  模块:   gpu（横切-G GPU 加速） / reduce（归约核与归约顺序实现）
 *  职责:   sum / min / max / norm2 / mean 的归约核 + 三种结合序 + 误差界
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 误差界口径 = 「固定结合序 ⇒ 位级可复现」**（本波二选一里的**前者**）：
 *      三种结合序都**完全确定**（树形的二分点只由 `count` 决定；顺序与补偿都是从左
 *      到右）⇒ 与线程调度、设备、批大小**都无关**⇒ 同输入同构建**逐位可复现**。
 *      ⇒ 因此本层**敢给**一个**可证**的前向误差界，而不是 `XM_CERT_UNVERIFIED`
 *      一笔带过（03 篇 §3.1：误差界是**上界**，不是估计值）。
 *
 *      **R2 界的量纲来源只有一个**：`Σ|x_i|` 的**上界**由**补偿求和**给出并按
 *      `/(1−γ_c)` 取上界（浮点累加可能**低于**真值 ⇒ 直接拿累加结果当上界会得到
 *      一个**偏小**的界 ⇒ 那就不是上界）⇒ `err.abs = γ_k·Σ|x_i|`（E1 舍入）；
 *      `err.rel = err.abs / |result|` ⇒ 按 D-22，有效上界 = `max(abs, rel·|value|)`。
 *      相消（E2）由**绝对**界覆盖 ⇒ 不因 `|result|` 趋零而失去保证。
 *
 *      **R3 `min` / `max` 不做任何算术**（只是挑一个已有的输入值）⇒ 误差**恒为 0**、
 *      可判定性 `XM_CERT_EXACT`（03 篇 §3.1：两者皆 0 **只**表示精确）。
 *
 *      **R4 失败不写出参（22 篇 §3.1）**：全部计算落在**工作区**里，**最后一次**
 *      才把 `result` / `err` / `info` 一起提交 ⇒ 失败路径上三者**逐字节保持调用方
 *      的原值** ⇒ 「写一半」与「读到自己没写过的旧值」不可区分这条隐患被消除。
 *------------------------------------------------------------------------------
 *  依赖:   gpu/reduce（公共契约面）、gpu/internal/gpucommon（层内私有工具）
 *  导出:   XmGpu_ReduceSum、XmGpu_ReduceMin、XmGpu_ReduceMax、XmGpu_ReduceNorm2、
 *          XmGpu_ReduceMean
 *  不变量: ① 成功路径上 `result` / `err` / `info` **全写**；失败路径上**全不写**；
 *          ② 同一输入 + 同一策略 ⇒ 逐位相同（固定结合序）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev1  初版（W-GPU：横切-G 归约核首批）
 *============================================================================*/
#include "XMath/Gpu/Reduce.h"

#include "Gpu/Internal/XmI_GpuCommon.hpp"

#include <cmath>
#include <cstring>

namespace {

/// 按结合序求和（**结合序只由 `reduceOrder` 决定**）
double SumByOrder(XmGpuReduceOrder order, const double* values, int64_t count)
{
    if (order == XM_GPU_REDUCE_SEQUENTIAL) {
        return xm::gpu::SumSequential(values, count);
    }
    if (order == XM_GPU_REDUCE_COMPENSATED) {
        return xm::gpu::SumCompensated(values, count);
    }
    return xm::gpu::SumTree(values, count);
}

/// 按结合序求平方和（2-范数用；叶子处做平方 ⇒ 平方与求和的舍入**都在同一棵
/// 树 / 同一条链**里，与标量归约的结合序**一致**）
double SqSumByOrder(XmGpuReduceOrder order, const double* values, int64_t count)
{
    if (order == XM_GPU_REDUCE_SEQUENTIAL) {
        return xm::gpu::SqSumSequential(values, count);
    }
    if (order == XM_GPU_REDUCE_COMPENSATED) {
        return xm::gpu::SqSumCompensated(values, count);
    }
    return xm::gpu::SqSumTree(values, count);
}

/// 由**绝对界**与**结果值**导出**相对界**（D-22 口径：二者各自独立成立）
/// @param[in]  value 归约结果
/// @param[out] bound 误差界（`abs` 已填；本函数填 `rel`）
void MakeRelBound(double value, XmErrBound* bound)
{
    if (xm::gpu::IsZeroBit(bound->abs)) {
        // 界为 0 ⇒ 结果精确 ⇒ 相对界也是 0（03 篇 §3.1：两者皆 0 表示精确）。
        bound->rel = 0.0;
        return;
    }
    if (xm::gpu::IsZeroBit(value)) {
        // 结果为 0 而界非 0 ⇒ 相对界无意义 ⇒ 诚实取「未知」（03 篇 §3.3）。
        bound->rel = HUGE_VAL;
        return;
    }
    bound->rel = bound->abs / std::fabs(value);
}

/// 构造结果信息（**后端 / 确定性 / 标志位**：非确定性标注的载体，17 篇 §2.3）
/// @param[out] info        结果信息
/// @param[in]  batchCount  批次数
/// @param[in]  elementCount 元素总数
/// @param[in]  cert        可判定性
void WriteResultInfo(XmGpuResultInfo* info, int64_t batchCount, int64_t elementCount,
                     XmCert cert)
{
    const xm::gpu::BackendCaps caps = xm::gpu::ProbeBackend();

    std::memset(info, 0, sizeof(*info));
    info->structSize = static_cast<uint32_t>(sizeof(XmGpuResultInfo));
    // 本版只有 CPU 参考后端（`ProbeBackend()` 恒报「无 GPU 后端」）⇒
    // 结果**恒**来自 CPU 参考后端，且**恒**是透明回退（17 篇 §4.4）。
    info->flags = XM_GPU_FLAG_FULL_PRECISION_VERIFIED | XM_GPU_FLAG_REPRODUCIBLE;
    if (!caps.hasGpuBackend) {
        info->flags |= XM_GPU_FLAG_FALLBACK_CPU;
    }
    info->backend = XM_GPU_BACKEND_CPU_REF;
    // ★ 回报的是**实际达到**的档位，不是请求档：固定结合序 ⇒ 逐位可复现。
    info->determinism = XM_GPU_DET_REPRODUCIBLE;
    info->deviceIndex = -1;  // 回退 ⇒ 无设备（17 篇 §4.7）
    info->batchCount = batchCount;
    info->elementCount = elementCount;
    info->cert = cert;
}

/// 归约前的**共同准备**（参数校验 / 策略解析 / 设备要求 / 异常值分类）
/// @param[in]  kind   归约族
/// @param[in]  policy 执行策略（可能为 NULL ⇒ 默认策略）
/// @param[in]  values 输入缓冲
/// @param[in]  count  元素个数
/// @param[out] pol    已解析的策略（调用方须先零初始化）
/// @return XmStatus 成功返回 XM_OK；参数非法返回 XM_BAD_PARAM；本构型无设备且调用方
///         要求设备返回 XM_UNSUPPORTED；输入含 ±Inf 返回 XM_DOMAIN。
/// @note ★ **本函数不做任何算术** ⇒ 它**不可能**返回 `XM_NUMERIC`（上溢）。
///       「只挑一个已有输入值」的 min/max 路径因此可以复用它，而**不必**在公共头里
///       登记一个它永远到不了的 `XM_NUMERIC`（retvallist 反向判据：登记的码集必须
///       与实现可达集一致，多登记即谎报可达性）。
XmStatus PrepareReduce(XmGpuReduceKind kind, const XmGpuPolicy* policy, const double* values,
                       int64_t count, XmGpuPolicy* pol)
{
    if ((kind != XM_GPU_REDUCE_KIND_SUM) && (kind != XM_GPU_REDUCE_KIND_MIN) &&
        (kind != XM_GPU_REDUCE_KIND_MAX) && (kind != XM_GPU_REDUCE_KIND_NORM2) &&
        (kind != XM_GPU_REDUCE_KIND_MEAN)) {
        return XM_BAD_PARAM;
    }
    if (xm::gpu::ResolvePolicy(policy, pol) != XM_OK) {
        return XM_BAD_PARAM;
    }
    if (count < 0) {
        return XM_BAD_PARAM;
    }
    if ((count > 0) && (values == nullptr)) {
        return XM_BAD_PARAM;
    }
    // 「必须在 GPU 上」⇒ 本构型无设备 ⇒ **不回退**（17 篇 §4.4）。
    if (pol->requireDevice != 0u) {
        const xm::gpu::BackendCaps caps = xm::gpu::ProbeBackend();
        if ((!caps.hasGpuBackend) || (caps.deviceCount <= 0)) {
            return XM_UNSUPPORTED;
        }
    }
    // 异常值分类（NaN ⇒ 坏参数；±Inf ⇒ 定义域外；03 篇 §5.1）。
    const xm::gpu::InputClass cls = xm::gpu::ClassifyInput(values, count);
    if (cls == xm::gpu::InputClass::HasNaN) {
        return XM_BAD_PARAM;
    }
    if (cls == xm::gpu::InputClass::HasInf) {
        return XM_DOMAIN;
    }
    return XM_OK;
}

/// 归约的计算（**工作区**；不提交任何出参）
/// @param[in]  kind   归约族
/// @param[in]  pol    已解析的策略
/// @param[in]  values 输入缓冲（`count > 0`）
/// @param[in]  count  元素个数（> 0）
/// @param[out] value  归约结果
/// @param[out] bound  误差界
/// @param[out] cert   可判定性
/// @return XmStatus 成功返回 XM_OK；运算中产生 ±Inf 返回 XM_NUMERIC。
XmStatus ComputeValue(XmGpuReduceKind kind, const XmGpuPolicy& pol, const double* values,
                       int64_t count, double* value, XmErrBound* bound, XmCert* cert)
{
    // 快速构型（XM_FP_FAST=1）下「每次运算只舍入一次」的前提失效 ⇒
    // 解析误差界的推导前提不成立 ⇒ 界只能给「未知」（03 篇 §3.3）+ 不可宣称 BOUNDED。
    const bool allowBounded = (XM_CERT_ALLOW_BOUNDED != 0);

    // NOTE: **min / max 不在本函数里**——它们不做任何算术，由独立的极值核
    //   `XmGpu_ReduceExtremumCore` 处理（见该函数说明：分开是为了让「算术溢出」
    //   这个码**只**出现在真正会算术的路径上）。

    if (kind == XM_GPU_REDUCE_KIND_NORM2) {
        const double sq = SqSumByOrder(pol.reduceOrder, values, count);
        if (!Xm_IsFinite(sq)) {
            return XM_NUMERIC;
        }
        const double norm = std::sqrt(sq);
        if (!Xm_IsFinite(norm)) {
            return XM_NUMERIC;
        }
        *value = norm;
        if (!allowBounded) {
            bound->abs = HUGE_VAL;
            bound->rel = HUGE_VAL;
            *cert = XM_CERT_UNVERIFIED;
            return XM_OK;
        }
        // |fl(√(fl(Σ fl(x_i²)))) − ‖x‖₂| ≤ (γ_k + 2u)·√(Σ x_i²)
        //   γ_k：结合序的累积因子；2u：平方一次 + 开方一次的舍入余量。
        const double gamma = xm::gpu::OrderGamma(pol.reduceOrder, count);
        const double tBound = xm::gpu::SqSumBound(values, count);
        if (Xm_IsInf(gamma) || Xm_IsInf(tBound)) {
            bound->abs = HUGE_VAL;
            bound->rel = HUGE_VAL;
            *cert = XM_CERT_UNVERIFIED;
            return XM_OK;
        }
        bound->abs = (gamma + (2.0 * xm::gpu::UnitRoundoff)) * std::sqrt(tBound);
        MakeRelBound(*value, bound);
        *cert = XM_CERT_BOUNDED;
        return XM_OK;
    }

    // SUM / MEAN：两者共用同一条求和路径（结合序一致 ⇒ 误差口径一致）。
    const double sum = SumByOrder(pol.reduceOrder, values, count);
    if (!Xm_IsFinite(sum)) {
        return XM_NUMERIC;
    }
    if (kind == XM_GPU_REDUCE_KIND_MEAN) {
        const double mean = sum / static_cast<double>(count);
        if (!Xm_IsFinite(mean)) {
            return XM_NUMERIC;
        }
        *value = mean;
        if (!allowBounded) {
            bound->abs = HUGE_VAL;
            bound->rel = HUGE_VAL;
            *cert = XM_CERT_UNVERIFIED;
            return XM_OK;
        }
        // |fl(Σ/n) − (Σ/n)| ≤ (γ_k + u)·Σ|x_i| / n（求和的界 + 一次除法舍入）。
        const double gamma = xm::gpu::OrderGamma(pol.reduceOrder, count);
        const double absBound = xm::gpu::AbsSumBound(values, count);
        if (Xm_IsInf(gamma) || Xm_IsInf(absBound)) {
            bound->abs = HUGE_VAL;
            bound->rel = HUGE_VAL;
            *cert = XM_CERT_UNVERIFIED;
            return XM_OK;
        }
        bound->abs = ((gamma + xm::gpu::UnitRoundoff) * absBound) / static_cast<double>(count);
        MakeRelBound(*value, bound);
        *cert = XM_CERT_BOUNDED;
        return XM_OK;
    }

    *value = sum;
    if (!allowBounded) {
        bound->abs = HUGE_VAL;
        bound->rel = HUGE_VAL;
        *cert = XM_CERT_UNVERIFIED;
        return XM_OK;
    }
    const double gamma = xm::gpu::OrderGamma(pol.reduceOrder, count);
    const double absBound = xm::gpu::AbsSumBound(values, count);
    if (Xm_IsInf(gamma) || Xm_IsInf(absBound)) {
        bound->abs = HUGE_VAL;
        bound->rel = HUGE_VAL;
        *cert = XM_CERT_UNVERIFIED;
        return XM_OK;
    }
    bound->abs = gamma * absBound;
    MakeRelBound(*value, bound);
    *cert = XM_CERT_BOUNDED;
    return XM_OK;
}

}  // namespace

namespace xm {
namespace gpu {

XmStatus XmGpu_ReduceCore(XmGpuReduceKind kind, const XmGpuPolicy* policy,
                           const double* values, int64_t count, double* result,
                           XmErrBound* err, XmGpuResultInfo* info)
{
    if ((result == nullptr) || (err == nullptr) || (info == nullptr)) {
        return XM_BAD_PARAM;
    }
    // 本核只管**算术族**（sum / norm2 / mean）；min / max 走极值核（见下）。
    if ((kind != XM_GPU_REDUCE_KIND_SUM) && (kind != XM_GPU_REDUCE_KIND_NORM2) &&
        (kind != XM_GPU_REDUCE_KIND_MEAN)) {
        return XM_BAD_PARAM;
    }
    XmGpuPolicy pol;
    std::memset(&pol, 0, sizeof pol);
    const XmStatus prep = PrepareReduce(kind, policy, values, count, &pol);
    if (prep != XM_OK) {
        return prep;
    }

    // ── 工作区：算完再一次性提交（22 篇 §3.1）───────────────────────────────
    double value = 0.0;
    XmErrBound bound;
    bound.abs = 0.0;
    bound.rel = 0.0;
    XmCert cert = XM_CERT_UNVERIFIED;

    if (count == 0) {
        // 空归约：写**单位元**（17 篇 §5）；mean 的空集**未定义** ⇒ 定义域外。
        if (kind == XM_GPU_REDUCE_KIND_MEAN) {
            return XM_DOMAIN;
        }
        value = 0.0;  // sum / norm2
        cert = XM_CERT_EXACT;
    } else {
        const XmStatus cst =
            ComputeValue(kind, pol, values, count, &value, &bound, &cert);
        if (cst != XM_OK) {
            return cst;
        }
    }

    // ── 提交：三者一起写（要么全写、要么全不写，17 篇 §5.1 第 2 条）──────────
    *result = value;
    *err = bound;
    WriteResultInfo(info, 1, count, cert);
    return XM_OK;
}

XmStatus XmGpu_ReduceExtremumCore(XmGpuReduceKind kind, const XmGpuPolicy* policy,
                                   const double* values, int64_t count, double* result,
                                   XmErrBound* err, XmGpuResultInfo* info)
{
    if ((result == nullptr) || (err == nullptr) || (info == nullptr)) {
        return XM_BAD_PARAM;
    }
    // 本核只管**极值族**（min / max）。
    if ((kind != XM_GPU_REDUCE_KIND_MIN) && (kind != XM_GPU_REDUCE_KIND_MAX)) {
        return XM_BAD_PARAM;
    }
    XmGpuPolicy pol;
    std::memset(&pol, 0, sizeof pol);
    const XmStatus prep = PrepareReduce(kind, policy, values, count, &pol);
    if (prep != XM_OK) {
        return prep;
    }

    // ── 工作区：算完再一次性提交（22 篇 §3.1）───────────────────────────────
    double value = 0.0;
    XmErrBound bound;
    bound.abs = 0.0;
    bound.rel = 0.0;
    const XmCert cert = XM_CERT_EXACT;  // 只挑一个已有输入值 ⇒ 精确

    if (count == 0) {
        // 空归约：写**单位元**（17 篇 §5）：min = +inf、max = −inf。
        value = (kind == XM_GPU_REDUCE_KIND_MIN) ? HUGE_VAL : -HUGE_VAL;
    } else if (kind == XM_GPU_REDUCE_KIND_MIN) {
        value = xm::gpu::MinOf(values, count);
    } else {
        value = xm::gpu::MaxOf(values, count);
    }

    // ── 提交：三者一起写（要么全写、要么全不写，17 篇 §5.1 第 2 条）──────────
    *result = value;
    *err = bound;
    WriteResultInfo(info, 1, count, cert);
    return XM_OK;
}

} /* namespace gpu */
} /* namespace xm */

extern "C" {

XmStatus XmGpu_ReduceSum(const XmGpuPolicy* policy, const double* values, int64_t count,
                          double* result, XmErrBound* err, XmGpuResultInfo* info)
{
    if ((result == nullptr) || (err == nullptr) || (info == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (count < 0) {
        return XM_BAD_PARAM;
    }
    if ((count > 0) && (values == nullptr)) {
        return XM_BAD_PARAM;
    }
    return xm::gpu::XmGpu_ReduceCore(XM_GPU_REDUCE_KIND_SUM, policy, values, count, result,
                                      err, info);
}

XmStatus XmGpu_ReduceMin(const XmGpuPolicy* policy, const double* values, int64_t count,
                          double* result, XmErrBound* err, XmGpuResultInfo* info)
{
    if ((result == nullptr) || (err == nullptr) || (info == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (count < 0) {
        return XM_BAD_PARAM;
    }
    if ((count > 0) && (values == nullptr)) {
        return XM_BAD_PARAM;
    }
    return xm::gpu::XmGpu_ReduceExtremumCore(XM_GPU_REDUCE_KIND_MIN, policy, values, count,
                                              result, err, info);
}

XmStatus XmGpu_ReduceMax(const XmGpuPolicy* policy, const double* values, int64_t count,
                          double* result, XmErrBound* err, XmGpuResultInfo* info)
{
    if ((result == nullptr) || (err == nullptr) || (info == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (count < 0) {
        return XM_BAD_PARAM;
    }
    if ((count > 0) && (values == nullptr)) {
        return XM_BAD_PARAM;
    }
    return xm::gpu::XmGpu_ReduceExtremumCore(XM_GPU_REDUCE_KIND_MAX, policy, values, count,
                                              result, err, info);
}

XmStatus XmGpu_ReduceNorm2(const XmGpuPolicy* policy, const double* values, int64_t count,
                            double* result, XmErrBound* err, XmGpuResultInfo* info)
{
    if ((result == nullptr) || (err == nullptr) || (info == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (count < 0) {
        return XM_BAD_PARAM;
    }
    if ((count > 0) && (values == nullptr)) {
        return XM_BAD_PARAM;
    }
    return xm::gpu::XmGpu_ReduceCore(XM_GPU_REDUCE_KIND_NORM2, policy, values, count, result,
                                      err, info);
}

XmStatus XmGpu_ReduceMean(const XmGpuPolicy* policy, const double* values, int64_t count,
                           double* result, XmErrBound* err, XmGpuResultInfo* info)
{
    if ((result == nullptr) || (err == nullptr) || (info == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (count < 0) {
        return XM_BAD_PARAM;
    }
    if ((count > 0) && (values == nullptr)) {
        return XM_BAD_PARAM;
    }
    return xm::gpu::XmGpu_ReduceCore(XM_GPU_REDUCE_KIND_MEAN, policy, values, count, result,
                                      err, info);
}

}  // extern "C"
