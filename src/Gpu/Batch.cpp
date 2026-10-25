/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Batch.cpp
 *  模块:   gpu（横切-G GPU 加速） / batch（批处理核）
 *  职责:   把一批独立的小问题按批大小分批执行（每批一个独立求和）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 两段式容量契约（01 篇 §5）**：输出长度是**批次数**，而批次数取决于
 *      **实现选取的批大小**（`policy->batchSize == 0` 时）⇒ 调用方**必须**先调
 *      `XmGpu_BatchAskCapacity` 再分配缓冲 ⇒ `XmGpu_BatchApply` 再带一个 `capacity`
 *      进来，容量不足时按 **E1**（22 篇 §3.1）写出**需求数**。
 *
 *      **R2 批内元素互不依赖、批与批之间也互不依赖**（17 篇 §4.6）⇒ 批次划分
 *      **不引入**额外不确定性（不确定性只来自核内归约）⇒ 但**批大小会改变归约分块**
 *      ⇒ 批大小属于「可复现条件」的一部分（17 篇 §4.5）。
 *
 *      **R3 内部工作区算完 → 最后一次性提交**（22 篇 §3.1）：批结果先落在**工作区**
 *      里，全部成功后才写 `out` ⇒ 失败路径上 `out` / `err` / `info` **逐字节保持
 *      调用方的原值**（绝不留下"半成品"）。
 *------------------------------------------------------------------------------
 *  依赖:   gpu/reduce（公共契约面）、core/mem（分配器出口）、gpu/internal/gpucommon
 *  导出:   XmGpu_BatchAskCapacity、XmGpu_BatchApply
 *  不变量: ① 成功路径上 `out` 的前 `written` 个元素、`err` 与 `info` **全写**；
 *             失败路径上**全不写**（`XM_OVERFLOW` 除外：只写 `written` = 需求数）
 *          ② `*written == 批次数`（成功路径）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev1  初版（W-GPU：横切-G 批处理核首批）
 *============================================================================*/
#include "XMath/Gpu/Reduce.h"

#include "XMath/Core/Mem.h"

#include "Gpu/Internal/XmI_GpuCommon.hpp"

#include <cmath>
#include <cstring>

namespace {

/// 批次数（`ceil(count / batchSize)`；**不溢出**的写法）
int64_t BatchCountOf(int64_t count, int64_t batchSize)
{
    return (count / batchSize) + (((count % batchSize) != 0) ? 1 : 0);
}

/// 取两个非负值中的较大者（**不用浮点比较**，22 篇 §4）
double MaxNonNeg(double a, double b)
{
    if (a > b) {
        return a;
    }
    return b;
}

}  // namespace

extern "C" {

XmStatus XmGpu_BatchAskCapacity(const XmGpuPolicy* policy, int64_t count, int64_t* capacity,
                                 int64_t* batchSize)
{
    if (capacity == nullptr) {
        return XM_BAD_PARAM;
    }
    if (count < 0) {
        return XM_BAD_PARAM;
    }
    XmGpuPolicy pol;
    std::memset(&pol, 0, sizeof pol);
    if (xm::gpu::ResolvePolicy(policy, &pol) != XM_OK) {
        return XM_BAD_PARAM;
    }
    const int64_t size = xm::gpu::EffectiveBatchSize(&pol, count);
    *capacity = BatchCountOf(count, size);
    if (batchSize != nullptr) {
        *batchSize = size;
    }
    return XM_OK;
}

XmStatus XmGpu_BatchApply(const XmGpuPolicy* policy, const double* in, int64_t count,
                          double* out, int64_t capacity, int64_t* written, XmErrBound* err,
                          XmGpuResultInfo* info)
{
    if ((out == nullptr) || (written == nullptr) || (err == nullptr) || (info == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (count < 0) {
        return XM_BAD_PARAM;
    }
    if ((count > 0) && (in == nullptr)) {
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
    const int64_t size = xm::gpu::EffectiveBatchSize(&pol, count);
    const int64_t batches = BatchCountOf(count, size);
    if (capacity < batches) {
        // ★ E1（22 篇 §3.1）：`XM_OVERFLOW` **必须**写出需求数（扩容是调用方唯一的
        //   下一步）；`out` 的内容调用方**不得依赖** ⇒ 本路径**不写** `out`。
        *written = batches;
        return XM_OVERFLOW;
    }
    // 异常值分类（NaN ⇒ 坏参数；±Inf ⇒ 定义域外；03 篇 §5.1）。
    const xm::gpu::InputClass cls = xm::gpu::ClassifyInput(in, count);
    if (cls == xm::gpu::InputClass::HasNaN) {
        return XM_BAD_PARAM;
    }
    if (cls == xm::gpu::InputClass::HasInf) {
        return XM_DOMAIN;
    }

    // ── 工作区：批结果先落在这里，全部成功后才提交（22 篇 §3.1）────────────
    void* raw = nullptr;
    if (batches > 0) {
        const XmStatus a = XmMem_Alloc(static_cast<size_t>(batches) * sizeof(double), &raw);
        if (a != XM_OK) {
            return XM_OOM;
        }
    }
    double* ws = static_cast<double*>(raw);

    double maxAbs = 0.0;
    double maxRel = 0.0;
    XmCert cert = XM_CERT_BOUNDED;
    for (int64_t b = 0; b < batches; ++b) {
        const int64_t offset = b * size;
        const int64_t rest = count - offset;
        const int64_t len = (rest < size) ? rest : size;
        double value = 0.0;
        XmErrBound bound;
        bound.abs = 0.0;
        bound.rel = 0.0;
        XmGpuResultInfo tmp;
        std::memset(&tmp, 0, sizeof tmp);
        tmp.structSize = static_cast<uint32_t>(sizeof(XmGpuResultInfo));
        const XmStatus st = xm::gpu::XmGpu_ReduceCore(XM_GPU_REDUCE_KIND_SUM, &pol, in + offset,
                                                      len, &value, &bound, &tmp);
        if (st != XM_OK) {
            XmMem_Free(raw);
            return st;
        }
        ws[b] = value;
        maxAbs = MaxNonNeg(maxAbs, bound.abs);
        maxRel = MaxNonNeg(maxRel, bound.rel);
        if (tmp.cert != XM_CERT_BOUNDED) {
            cert = XM_CERT_UNVERIFIED;
        }
    }

    // ── 提交：一次写完（要么全写、要么全不写）───────────────────────────────
    for (int64_t b = 0; b < batches; ++b) {
        out[b] = ws[b];
    }
    XmMem_Free(raw);
    *written = batches;
    err->abs = maxAbs;
    err->rel = maxRel;
    const xm::gpu::BackendCaps caps = xm::gpu::ProbeBackend();
    std::memset(info, 0, sizeof(*info));
    info->structSize = static_cast<uint32_t>(sizeof(XmGpuResultInfo));
    info->flags = XM_GPU_FLAG_FULL_PRECISION_VERIFIED | XM_GPU_FLAG_REPRODUCIBLE;
    if (!caps.hasGpuBackend) {
        info->flags |= XM_GPU_FLAG_FALLBACK_CPU;
    }
    info->backend = XM_GPU_BACKEND_CPU_REF;
    info->determinism = XM_GPU_DET_REPRODUCIBLE;
    info->deviceIndex = -1;
    info->batchCount = batches;
    info->elementCount = count;
    info->cert = cert;
    return XM_OK;
}

}  // extern "C"
