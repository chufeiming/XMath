/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Capability.h
 *  模块:   platform（L11 数值平台） / capability（运行时能力探测）
 *  职责:   后端可用性、精度档与特性位的运行时查询（口径与 Core/Class.h 同源）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 能力探测与 `Core/Class.h` 同一口径，不另立能力表**：全库只有一份
 *      能力分类（`XmClass_Capabilities` / `XmClass_HasCapability`，
 *      Core/Class.h 盒式头 R24："能力查询必须是**构建事实**而非文档承诺"）。
 *      若本层自建一张"后端可用性"表，就会出现**两套能力口径**：Core 说 LAPACK
 *      可用、平台层说不可用（或反之）⇒ 调用方无法判断该信谁。本层的
 *      `XM_PLATFORM_BACKEND_*` 位是从 Core 的能力位**映射**出来的，不是独立判定的。
 *
 *      **R2 运行时查询是权威的**：编译期宏只说明"本 TU 编译时具备什么"
 *      （15 篇 §4.4）。后端编译进来了但运行时初始化失败（驱动缺失、许可证
 *      未接受）⇒ 编译期宏为真而运行时为假 ⇒ 运行时查询才是判据。
 *
 *      **R3 `tierLongDouble` 表达的是"内部存在该实例化"，不是"公开可用"**：
 *      Q-04 裁定 `long double` 档**暂不公开**为独立 ABI 入口（AArch64 上它
 *      等于 f64，跨平台语义不一致）⇒ 本字段只作内部存在性的自述，调用方
 *      **不得**据此认为存在公开的 L 档入口。
 *
 *      **R4 缺后端只允许改变性能与误差界，不改变语义**（03 篇 §7 硬纪律）：
 *      因此能力位的变化**不得**改变任何数值结果；能力位只用于"要不要走更快
 *      的路 / 要不要给更宽的误差界"的决策。
 *
 *      **R5 后端位的前缀是 `XM_PLATFORM_BACKEND_*`，不是 `XM_BACKEND_*`**：
 *      构建系统已把 `XM_BACKEND_GMP` 等名字用作 **0/1 编译期旗**（L0-Core 层册
 *      下发，Core/Class.h 的能力查询按它作答）⇒ 同名宏若被本头重定义为位掩码，
 *      同一个符号在两个 TU 里含义不同（"是 0/1 旗" vs "是位掩码"）⇒ 编译期
 *      重定义报错，且语义分叉。本层改用独立前缀，避免与构建期旗同名。
 *------------------------------------------------------------------------------
 *  依赖:   core/status（XmStatus 与错误码）、core/class（能力分类的唯一真值源）
 *  导出:   XmPlatformCaps、XM_FEATURE_*、XM_PLATFORM_BACKEND_*、XmPlatform_Capabilities、
 *          XmPlatform_BackendCapability
 *  不变量: `XM_PLATFORM_BACKEND_*` 位恒等于 Core 同名能力位的映射结果（不另立口径）；
 *          `XM_FEATURE_SERIALIZE` 与 `XM_FEATURE_BINDING_SEMANTICS` 恒为 1
 *          （本层已实现该接口）；能力集无副作用，可并发调用
 *  线程:   immutable（纯查询，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——运行时能力探测）
 *============================================================================*/
#ifndef XMATH_PLATFORM_CAPABILITY_H
#define XMATH_PLATFORM_CAPABILITY_H

#include "XMath/Core/Class.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 任意精度后端可用 [STABLE]
#define XM_FEATURE_ARBITRARY_PRECISION 0x0001u
/// 可验证计算后端可用（横切-V） [STABLE]
#define XM_FEATURE_VERIFIED_COMPUTE    0x0002u
/// GPU 后端可用（横切-G） [STABLE]
#define XM_FEATURE_GPU                  0x0004u
/// 序列化接口可用（本层已实现） [STABLE]
#define XM_FEATURE_SERIALIZE            0x0008u
/// 绑定语义接缝可用（接口存在；**绑定实现未做**，Q-01 未裁） [STABLE]
#define XM_FEATURE_BINDING_SEMANTICS    0x0010u

/// GMP 可用 [STABLE]
#define XM_PLATFORM_BACKEND_GMP    0x0001u
/// MPFR 可用 [STABLE]
#define XM_PLATFORM_BACKEND_MPFR   0x0002u
/// FLINT / Arb 可用 [STABLE]
#define XM_PLATFORM_BACKEND_FLINT  0x0004u
/// LAPACK 可用 [STABLE]
#define XM_PLATFORM_BACKEND_LAPACK 0x0008u
/// BLAS 可用 [STABLE]
#define XM_PLATFORM_BACKEND_BLAS   0x0010u
/// CUDA 可用 [STABLE]
#define XM_PLATFORM_BACKEND_CUDA   0x0020u

/**
 * 平台能力集快照。[STABLE]
 * @note 调用方必须填 `structSize`；尾部 `reserved` 保证 `sizeof` 固定
 *       （22 篇 §2.1 布局稳定）。
 * @note `version` 是**能力集自身的版本号**（字段增加时递增），与库版本三元组
 *       是两件事：调用方按 `version` 读取它认识的字段，未知字段读零。
 */
typedef struct XmPlatformCaps {
    uint32_t structSize;    ///< 调用方必须填 sizeof(XmPlatformCaps)
    uint32_t version;       ///< 能力集版本号；字段增加时递增
    uint32_t features;      ///< 特性位；见 XM_FEATURE_*
    uint32_t backends;      ///< 后端位；见 XM_PLATFORM_BACKEND_*（口径同 Core/Class.h）
    uint8_t  tierF32;       ///< 1 = 平台层支持 f32 档（dtype 层）
    uint8_t  tierF64;       ///< 1 = 平台层支持 f64 档（dtype 层）
    uint8_t  tierLongDouble;///< 1 = **仅内部**实例化存在（Q-04：不作为公开 ABI 档）
    uint8_t  reserved[5];   ///< 保留；必须置 0
} XmPlatformCaps;

/**
 * @brief 查询当前进程的运行时能力集。[STABLE]
 * @param[out] out 能力集快照（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空；out->structSize 不匹配。
 * @note **运行时查询是权威的**（15 篇 §4.4）：编译期宏只说明"本 TU 编译时
 *       具备什么"；两者不一致时以本函数的返回为准。
 * @note `backends` 各位由 Core 的能力分类（`XmClass_Capabilities`）映射而来
 *       ⇒ **与 Core/Class.h 同一口径**，不存在第二套能力表。
 * @note 无副作用，可并发调用。
 * @see XmPlatform_BackendCapability()
 */
XmStatus XmPlatform_Capabilities(XmPlatformCaps* out);

/**
 * @brief 查询某个平台后端位对应的 Core 能力位（映射表的机器可读形式）。[STABLE]
 * @param[in]  backendBit 平台后端位（XM_PLATFORM_BACKEND_* 之一）。
 * @param[out] out       对应的 Core 能力位（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空；backendBit 不是已登记的平台后端位。
 * @note 该映射是"平台后端位 ⇄ Core 能力位"的**唯一**对照表；能力探测的判定
 *       一律经 Core 的能力查询得出，本函数只暴露对照关系本身。
 * @see XmPlatform_Capabilities()
 */
XmStatus XmPlatform_BackendCapability(uint32_t backendBit, XmCapability* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_PLATFORM_CAPABILITY_H */
