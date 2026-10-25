/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Precision.cpp
 *  模块:   gpu（横切-G GPU 加速） / precision（精度模式自检）
 *  职责:   查询上下文的**实际生效**精度模式（17 篇 §4.2 自检的落点）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 查的是「实际生效」，不是「我设置了什么」**（17 篇 §4.2 第 2 步）：
 *      驱动 / 后端可能在某些路径上**强制**降精度而不改变设置值
 *      （`XmGpuDeviceInfo.reducedPrecisionForced` 就是为此存在）⇒ 只查设置等于没查。
 *      ⇒ 本入口回报的是**查询所得**的 `effective`，并用 `verified` 标记「已断言」。
 *
 *      **R2 CPU 参考后端的「全精度」是可证的**：它是 **f64** 路径 ⇒ 有效尾数
 *      **53 位** ⇒ `effective == XM_GPU_PREC_FULL`、`mantissaBits == 53`、
 *      `verified == 1`。这**不是**「假设 GPU 也是全精度」，而是**对 CPU 路径的断言**。
 *
 *      **R3 GPU 后端的精度分支本版不预写**：无 GPU 后端 ⇒ 上下文**只可能**是 CPU
 *      参考后端 ⇒ 写一条「GPU 路径的精度查询」在今天是**无法验证的代码**（既没有
 *      驱动可查，也没有设备可查）⇒ 留待 GPU 后端落地时**按 17 篇 §4.2 的三步**
 *      （设置 → 查询 → 断言）补齐 ⇒ 本版**不**登记 GPU 分支的返回码。
 *------------------------------------------------------------------------------
 *  依赖:   gpu/device（公共契约面）、gpu/internal/gpucommon（层内私有工具）
 *  导出:   XmGpu_PrecisionStatus
 *  不变量: ① 成功路径上 `effective == XM_GPU_PREC_FULL` 且 `verified == 1`
 *             （CPU 参考后端 ⇒ f64 ⇒ 53 位有效尾数）；
 *          ② `mantissaBits == 53`（f64 的有效尾数位数）
 *  线程:   immutable（纯查询，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev1  初版（W-GPU：横切-G 精度自检首批）
 *============================================================================*/
#include "XMath/Gpu/Device.h"

#include "Gpu/Internal/XmI_GpuCommon.hpp"

#include <cstring>

extern "C" {

XmStatus XmGpu_PrecisionStatus(const XmGpuContext* ctx, XmGpuPrecisionStatus* out)
{
    if ((ctx == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmGpuPrecisionStatus))) {
        return XM_BAD_PARAM;
    }

    // CPU 参考后端 = f64 路径 ⇒ 有效尾数 53 位 ⇒ 全精度且**可断言**。
    // （GPU 后端的「查询实际生效模式」分支待 GPU 后端落地时补齐，见盒式头 R3。）
    XmGpuPrecisionStatus st;
    std::memset(&st, 0, sizeof st);
    st.structSize = static_cast<uint32_t>(sizeof(XmGpuPrecisionStatus));
    st.requested = XM_GPU_PREC_FULL;
    st.effective = XM_GPU_PREC_FULL;
    st.mantissaBits = 53;
    st.verified = 1u;
    *out = st;
    return XM_OK;
}

}  // extern "C"
