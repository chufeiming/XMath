/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Policy.cpp
 *  模块:   gpu（横切-G GPU 加速） / policy（策略校验与默认值）
 *  职责:   把调用方策略解析成「可执行的核参数」（校验 + 默认值 + 模式映射）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 策略是显式的**（17 篇 §2.2）：确定性模式与归约顺序**由调用方选**，
 *      而不是「库给一个默认值并悄悄承诺」⇒ 承诺与实现一一对应。
 *      ⇒ 本文件只做**解析**（校验 + 填默认值 + 模式合法性），**不**改写调用方的
 *      选择（不偷偷把 `DET_NONE` 变成 `DET_REPRODUCIBLE`）。
 *
 *      **R2 `policy == NULL` 意味着「用默认策略」，不是「参数非法」**：默认策略在
 *      头注释里逐字段写明（树形归约、允许回退、确定性 `DET_NONE`）⇒ 调用方可以
 *      显式写出来，也可以省略 ⇒ 两种写法**语义相同**，不存在"隐式承诺"。
 *------------------------------------------------------------------------------
 *  依赖:   gpu/device（公共契约面）、gpu/internal/gpucommon（层内私有工具）
 *  导出:   无公共导出（层内 `xm::gpu::ResolvePolicy`；由 Reduce / Batch / Oracle 共用）
 *  不变量: ① 解析后的策略**字段全部合法**（枚举在登记集合内、`batchSize >= 0`、
 *             `deviceIndex >= -1`）；② 解析**不修改**调用方的策略内容
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev1  初版（W-GPU：横切-G 策略解析首批）
 *============================================================================*/
#include "XMath/Gpu/Device.h"

#include "Gpu/Internal/XmI_GpuCommon.hpp"

namespace xm {
namespace gpu {

XmStatus ResolvePolicy(const XmGpuPolicy* policy, XmGpuPolicy* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    XmGpuPolicy resolved = DefaultPolicy();
    if (policy != nullptr) {
        // 版本化结构：调用方必须填 `sizeof(XmGpuPolicy)`（22 篇 §2.1）。
        if (policy->structSize != static_cast<uint32_t>(sizeof(XmGpuPolicy))) {
            return XM_BAD_PARAM;
        }
        if (!PolicyFieldsOk(policy)) {
            return XM_BAD_PARAM;
        }
        resolved = *policy;
    }
    *out = resolved;
    return XM_OK;
}

} /* namespace gpu */
} /* namespace xm */
