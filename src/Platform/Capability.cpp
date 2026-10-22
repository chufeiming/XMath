/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Capability.cpp
 *  模块:   platform（L11 数值平台） / capability（运行时能力探测）
 *  职责:   后端可用性、精度档与特性位的运行时查询（口径与 Core/Class.h 同源）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 后端位从 Core 的能力分类派生，不另立判定**：本文件里**没有任何**
 *      "本层自己判断后端在不在"的逻辑 ⇒ 不可能出现"Core 说有、平台层说无"
 *      的两套口径。`XM_PLATFORM_BACKEND_*` 与 `XM_CAP_*` 的对照关系集中在
 *      `XmPlatform_BackendCapability()` 一处，是全层唯一的一张对照表。
 *
 *      **R2 运行时查询是权威的**（15 篇 §4.4）：编译期宏只说明"本 TU 编译时
 *      具备什么"；两者不一致时以运行时查询为准，且**语义不变**（缺后端只允许
 *      改变性能与误差界，03 篇 §7）。
 *
 *      **R3 `tierLongDouble` 表达"库内部存在该实例化"，不是"公开可用"**：
 *      Q-04 裁定 `long double` 档暂不公开为独立 ABI 入口 ⇒ 本层**不提供**
 *      long double dtype，也**没有**公开的 L 档入口；该字段只作存在性自述。
 *------------------------------------------------------------------------------
 *  依赖:   platform/capability（公共面）、core/class（能力分类的唯一真值源）
 *  导出:   XmPlatform_Capabilities、XmPlatform_BackendCapability
 *  不变量: 后端位与 Core 能力分类逐条一致；特性位中的 SERIALIZE 与
 *          BINDING_SEMANTICS 恒为 1；无副作用，可并发调用
 *  线程:   immutable（纯查询，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——运行时能力探测）
 *============================================================================*/
#include "XMath/Platform/Capability.h"

namespace {

/// 平台后端位 → Core 能力位（**全层唯一的一张对照表**）
XmCapability BackendToCapability(uint32_t backendBit)
{
    switch (backendBit) {
    case XM_PLATFORM_BACKEND_GMP:
        return XM_CAP_EXACT_ARITH;
    case XM_PLATFORM_BACKEND_MPFR:
        return XM_CAP_MULTIPRECISION;
    case XM_PLATFORM_BACKEND_FLINT:
        return XM_CAP_CERTIFIED;
    case XM_PLATFORM_BACKEND_LAPACK:
    case XM_PLATFORM_BACKEND_BLAS:
        return XM_CAP_BLAS;
    case XM_PLATFORM_BACKEND_CUDA:
        return XM_CAP_GPU;
    default:
        return XM_CAP_NONE;
    }
}

} /* namespace */

extern "C" XmStatus XmPlatform_Capabilities(XmPlatformCaps* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmPlatformCaps))) {
        return XM_BAD_PARAM;
    }

    XmPlatformCaps caps{};
    caps.structSize = static_cast<uint32_t>(sizeof(XmPlatformCaps));
    caps.version    = 1U;

    // ── 后端位：口径来自 Core 的能力分类（本层不另立判定）─────────────────
    if (XmClass_HasCapability(XM_CLASS_ARITH, XM_CAP_EXACT_ARITH)) {
        caps.backends |= XM_PLATFORM_BACKEND_GMP;
    }
    if (XmClass_HasCapability(XM_CLASS_ARITH, XM_CAP_MULTIPRECISION)) {
        caps.backends |= XM_PLATFORM_BACKEND_MPFR;
    }
    if (XmClass_HasCapability(XM_CLASS_VERIFY, XM_CAP_CERTIFIED)) {
        caps.backends |= XM_PLATFORM_BACKEND_FLINT;
    }
    if (XmClass_HasCapability(XM_CLASS_LINALG, XM_CAP_BLAS)) {
        caps.backends |= XM_PLATFORM_BACKEND_LAPACK;
        caps.backends |= XM_PLATFORM_BACKEND_BLAS;
    }
    if (XmClass_HasCapability(XM_CLASS_GPU, XM_CAP_GPU)) {
        caps.backends |= XM_PLATFORM_BACKEND_CUDA;
    }

    // ── 特性位：跨库能力取自 Core 的全库并集 ──────────────────────────────
    const XmCapability library = Xm_Library_Capabilities();
    if ((library & XM_CAP_MULTIPRECISION) != 0U) {
        caps.features |= XM_FEATURE_ARBITRARY_PRECISION;
    }
    if ((library & XM_CAP_CERTIFIED) != 0U) {
        caps.features |= XM_FEATURE_VERIFIED_COMPUTE;
    }
    if ((library & XM_CAP_GPU) != 0U) {
        caps.features |= XM_FEATURE_GPU;
    }
    // 本层自身的两个接口已实现 ⇒ 恒为可用（不依赖任何后端）。
    caps.features |= XM_FEATURE_SERIALIZE;
    caps.features |= XM_FEATURE_BINDING_SEMANTICS;

    // ── 精度档（dtype 层）─────────────────────────────────────────────────
    caps.tierF32 = 1U;
    caps.tierF64 = 1U;
    // NOTE: tierLongDouble 只表示"库内部存在 long double 实例化"（Core 的
    // XmRealL），**不是**"平台层提供公开 L 档入口"（Q-04：本层没有 L 档入口）。
    caps.tierLongDouble = 1U;

    *out = caps;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_BackendCapability(uint32_t backendBit, XmCapability* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmCapability mapped = BackendToCapability(backendBit);
    if (mapped == XM_CAP_NONE) {
        return XM_BAD_PARAM;                       // 未登记的平台后端位
    }
    *out = mapped;
    return XM_OK;
}
