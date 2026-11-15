/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BackendCpu.cpp
 *  模块:   gpu（横切-G GPU 加速） / backendcpu（CPU 参考后端）
 *  职责:   后端能力探测的唯一真值源（**本版恒报「无 GPU 后端」**）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 能力探测是本层的诚实性底座，**不得**假阳性**（17 篇 §4.4 第 3 条
 *      「回退判定必须发生在加载 / 初始化任何 GPU 运行时之前」+ ADR-3 零强制外部依赖）：
 *      编译期能力宏 `XM_HAVE_CUDA` 只是**构建开关**，它回答的是「构建时要不要编 CUDA 相关代码」；
 *      而 `ProbeBackend()` 回答的是「**此刻**有没有可用的 GPU 后端」
 *      （03 篇 §3.5：编译期宏与运行期查询**不可混用**）。
 *      ⇒ 本版的 CUDA / cuBLAS / Kokkos 后端**均未实现** ⇒ 即便
 *      `XM_HAVE_CUDA == 1`，本函数**仍报「无 GPU 后端」**。
 *
 *      **R2 「未实现」与「缺后端」是两件事**（03 篇 §5.1.1）：`XM_UNSUPPORTED` 的
 *      语义是「该能力未编译进来 / 明确不做」。本版既没有编入 GPU 后端，也**明确不做**
 *      ⇒ 用 `XM_UNSUPPORTED` 表达「本机构型无 GPU 设备」是**准确**的，不是搪塞。
 *      ⇒ 而**归约**入口在无设备时**照常返回正确结果**（透明回退，17 篇 §4.4）——
 *      「设备不存在」在**查询面**是事实、在**计算面**是回退路径，二者不矛盾。
 *------------------------------------------------------------------------------
 *  依赖:   gpu/internal/gpucommon（层内私有工具）
 *  导出:   无公共导出（层内 `xm::gpu::ProbeBackend`；由 Device / Reduce / Oracle 共用）
 *  不变量: ① `ProbeBackend()` 返回的 `hasGpuBackend` **恒为 false**（本版无 GPU 后端）；
 *          ② `deviceCount` **恒为 0**（本版无 GPU 设备）⇒ 与 `XmGpu_DeviceCount()`
 *             回报的数字**逐条一致**
 *  线程:   immutable（纯函数，无状态；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev2  给 `XM_HAVE_CUDA` 补 `#ifndef` 兜底（= 0）：该宏**只**由
 *                      `cmake/XMathOptions.cmake` 的 `add_compile_definitions` 下发 ⇒
 *                      **任何不经 CMake 直接编译库源者**（位级探针、外部使用者、自研
 *                      工具链）都会在本 TU **硬编译失败** ⇒ 源码树不能脱离 CMake 独立
 *                      编译。兜底值 0 与 `#if XM_HAVE_CUDA` 对未定义标识符求值为 0
 *                      **完全一致** ⇒ **零行为变更**；CMake 构建下该宏恒定义 ⇒ 兜底
 *                      **不生效** ⇒ 下面的 0/1 断言仍然有效（台账 A-233）。
 *      2026-10-25  rev1  初版（W-GPU：横切-G 后端抽象首批）
 *============================================================================*/
#include "XMath/Gpu/Device.h"

#include "Gpu/Internal/XmI_GpuCommon.hpp"

namespace xm {
namespace gpu {

// 编译期能力宏 `XM_HAVE_CUDA` 只说明「构建开关打开过」，**不**说明「有 GPU 后端」：
// 本版未实现 CUDA 后端 ⇒ 恒走 CPU 参考后端（假阳性禁令见 17 篇 §4.4 + 03 篇 §3.5）。
// NOTE: 按 03 篇 §3.5，该宏必须下发 0/1 ⇒ 这里断言它**不是** CMake 的 ON/OFF 字符串
//   （否则 `#if XM_HAVE_CUDA` 会把 "ON" 求值为 0 ⇒ 开了也判成「没有」）。
// ★ 兜底（rev2，台账 A-233）：`XM_HAVE_CUDA` 只由 `cmake/XMathOptions.cmake` 下发 ⇒
//   不经 CMake 直接编译库源者（位级探针、外部使用者）会在**下一行**硬编译失败
//   （`static_assert` 要求该宏**存在**，而 `#if` 遇未定义标识符只求值为 0、不报错）。
//   兜底值 0 与 `#if XM_HAVE_CUDA` 的求值**完全一致** ⇒ 零行为变更；CMake 构建下
//   该宏恒定义 ⇒ 兜底不生效 ⇒ 断言照常生效。措辞照抄 `include/XMath/Core/Precision.h`
//   对 `XM_FP_FAST` 的同式兜底（house style：宁可宣称更严，也不虚报能力）。
#ifndef XM_HAVE_CUDA
#define XM_HAVE_CUDA 0
#endif
static_assert(XM_HAVE_CUDA == 0 || XM_HAVE_CUDA == 1,
              "XM_HAVE_CUDA 必须是 0/1（03 篇 §3.5）");

BackendCaps ProbeBackend()
{
    // ★ **诚实出口**：本版**没有实现**任何 GPU 后端 ⇒ 恒报「无」。
    //   这里**不**看 `XM_HAVE_CUDA`：那个宏只说明「构建开关打开过」，
    //   拿它当「有 GPU 后端」就是**假阳性**（17 篇 §4.4 + 03 篇 §3.5）。
    BackendCaps caps;
    caps.hasGpuBackend = false;
    caps.deviceCount = 0;
    return caps;
}

} /* namespace gpu */
} /* namespace xm */
