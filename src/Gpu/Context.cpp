/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Context.cpp
 *  模块:   gpu（横切-G GPU 加速） / context（上下文生命周期）
 *  职责:   GPU 上下文的显式创建与销毁（**无全局隐式上下文**）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 上下文必须显式创建 / 销毁**（17 篇 §4.7 + 24 篇 §4 禁全局可变状态）：
 *      本文件**不持有任何文件作用域可变状态** ⇒ 不存在「隐式全局上下文」这条
 *      隐患；句柄的分配走 `XmMem`（注入点唯一，01 篇 §5）⇒ 宿主内存池可接管。
 *
 *      **R2 「指定了设备但设备不存在」不许悄悄改成 CPU**（17 篇 §4.4 的透明回退
 *      只覆盖**未指定设备**的情形）：调用方点名了某块卡 ⇒ 回退到别的后端会让
 *      「用了哪块卡」这件事**不可查** ⇒ 报 `XM_UNSUPPORTED`（不写 `out`）。
 *
 *      **R3 分配失败走 `XM_OOM` 且不写 `out`**（03 篇 §5.1.1：内存不足是 FATAL 级，
 *      与「算不动了」严格分开；22 篇 §3.1：失败不写出参）⇒ 分配**发生在写 `out`
 *      之前** ⇒ 失败时句柄保持调用方的原值。
 *------------------------------------------------------------------------------
 *  依赖:   gpu/device（公共契约面）、core/mem（分配器出口）、gpu/internal/gpucommon
 *  导出:   XmGpu_ContextCreate、XmGpu_ContextDestroy
 *  不变量: ① 成功创建的上下文的 `backend == XM_GPU_BACKEND_CPU_REF`
 *             （本版无 GPU 后端）；② 销毁后句柄**不得**再使用（使用后释放 = UB）
 *  线程:   confined（同一上下文不得并发提交；多线程场景各自建上下文）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev1  初版（W-GPU：横切-G 上下文首批）
 *============================================================================*/
#include "XMath/Gpu/Device.h"

#include "XMath/Core/Mem.h"

#include "Gpu/Internal/XmI_GpuCommon.hpp"

extern "C" {

XmStatus XmGpu_ContextCreate(int32_t deviceIndex, XmGpuContext** out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (deviceIndex < -1) {
        return XM_BAD_PARAM;
    }
    if (deviceIndex >= 0) {
        // ★ 调用方**点名**了某块设备，而本构型无设备 ⇒ **不回退**（17 篇 §4.4：
        //   「不许回退」用 requireDevice 表达；这里等价于「显式点名」）。
        const xm::gpu::BackendCaps caps = xm::gpu::ProbeBackend();
        if ((!caps.hasGpuBackend) || (deviceIndex >= caps.deviceCount)) {
            return XM_UNSUPPORTED;
        }
    }

    // 分配在写 `out` **之前** ⇒ 失败时 `out` 保持调用方的原值（22 篇 §3.1）。
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(sizeof(XmGpuContext), &raw);
    if (st != XM_OK) {
        return XM_OOM;
    }
    XmGpuContext* ctx = static_cast<XmGpuContext*>(raw);
    ctx->deviceIndex = -1;
    ctx->backend = XM_GPU_BACKEND_CPU_REF;
    *out = ctx;
    return XM_OK;
}

XmStatus XmGpu_ContextDestroy(XmGpuContext* ctx)
{
    if (ctx == nullptr) {
        return XM_OK;  // 空操作（幂等）
    }
    XmMem_Free(ctx);
    return XM_OK;
}

}  // extern "C"
