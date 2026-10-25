/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Device.cpp
 *  模块:   gpu（横切-G GPU 加速） / device（设备枚举与能力查询）
 *  职责:   能力探测、设备计数、设备信息查询
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 「本构建有没有 GPU 后端」必须能被机器查、且不许假阳性**
 *      （本波诚实性底座）：`XmGpu_Capabilities()` 是这条问题的**唯一权威入口**
 *      ⇒ 它的读数被单元断言钉死（无 GPU 构型下 `hasGpuBackend == 0`、
 *      `deviceCount == 0`、`backendMask` 只含 CPU 参考后端位）。
 *
 *      **R2 设备数与设备信息必须自洽**（17 篇 §4.7）：`DeviceCount()` 报 0 ⇒
 *      `DeviceInfo(任意下标)` 必报 `XM_UNSUPPORTED`（**不是** `XM_BAD_PARAM`：
 *      下标合法但**设备不存在**属于能力 / 资源类，03 篇 §5.1.1）。
 *
 *      **R3 「设备存在」分支不预填假数据**：GPU 后端落地后该分支由**驱动**填表；
 *      本版**不**编造设备名 / 显存 / 带宽 / 计算能力 ⇒ 一切未知的字段一律 0
 *      （结构注释里写明「0 = 未知」）⇒ **宁可少报，不可假报**。
 *------------------------------------------------------------------------------
 *  依赖:   gpu/device（公共契约面）、gpu/internal/gpucommon（层内私有工具）
 *  导出:   XmGpu_Capabilities、XmGpu_DeviceCount、XmGpu_DeviceInfo
 *  不变量: ① `XmGpu_Capabilities().hasGpuBackend == 0`（本版无 GPU 后端）；
 *          ② `XmGpu_Capabilities().deviceCount == XmGpu_DeviceCount()` 的返回值；
 *          ③ 成功路径上 `out` 的**全部**字段被写入（含 `reserved` 置 0）
 *  线程:   immutable（纯查询，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev1  初版（W-GPU：横切-G 设备抽象首批）
 *============================================================================*/
#include "XMath/Gpu/Device.h"

#include "Gpu/Internal/XmI_GpuCommon.hpp"

#include <cstring>

namespace {

/// 设备数（层内取数；**唯一真值源**在 `xm::gpu::ProbeBackend`）
int32_t DeviceCountOrZero()
{
    const xm::gpu::BackendCaps caps = xm::gpu::ProbeBackend();
    return caps.deviceCount;
}

}  // namespace

extern "C" {

XmStatus XmGpu_Capabilities(XmGpuCapabilities* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmGpuCapabilities))) {
        return XM_BAD_PARAM;
    }
    const xm::gpu::BackendCaps caps = xm::gpu::ProbeBackend();

    XmGpuCapabilities info;
    std::memset(&info, 0, sizeof info);
    info.structSize = static_cast<uint32_t>(sizeof(XmGpuCapabilities));
    // 后端能力位：只置**确实存在**的后端位（CPU 参考后端恒在位；GPU 后端位恒不在位）。
    uint32_t mask = XM_GPU_BACKEND_MASK_CPU_REF;
    if (caps.hasGpuBackend) {
        mask |= XM_GPU_BACKEND_MASK_CUDA;
    }
    info.backendMask = mask;
    info.deviceCount = caps.deviceCount;
    info.hasGpuBackend = caps.hasGpuBackend ? 1u : 0u;
    info.cpuFallback = 1u;  // CPU 参考后端是**内置**路径 ⇒ 恒可用
    *out = info;
    return XM_OK;
}

XmStatus XmGpu_DeviceCount(int32_t* count)
{
    if (count == nullptr) {
        return XM_BAD_PARAM;
    }
    *count = DeviceCountOrZero();
    return XM_OK;
}

XmStatus XmGpu_DeviceInfo(int32_t deviceIndex, XmGpuDeviceInfo* out)
{
    if ((out == nullptr) || (deviceIndex < 0)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmGpuDeviceInfo))) {
        return XM_BAD_PARAM;
    }
    const int32_t count = DeviceCountOrZero();
    if (deviceIndex >= count) {
        // 本构型无设备 ⇒ **恒走此路**：下标合法，但设备不存在（能力 / 资源类）。
        return XM_UNSUPPORTED;
    }

    // ★ **设备存在**的分支：本版**不可达**（无 GPU 后端 ⇒ 设备数恒为 0）。
    //   GPU 后端落地后，这里由**驱动**填表；本版**不预填任何假数据** ⇒
    //   未知的字段一律 0（= 未知），设备名留空（NUL 结尾的空串）。
    XmGpuDeviceInfo info;
    std::memset(&info, 0, sizeof info);
    info.structSize = static_cast<uint32_t>(sizeof(XmGpuDeviceInfo));
    info.deviceIndex = deviceIndex;
    *out = info;
    return XM_OK;
}

}  // extern "C"
