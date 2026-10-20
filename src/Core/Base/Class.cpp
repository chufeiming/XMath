/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Class.cpp
 *  模块:   core（L0 底座） / class（库类型分类与能力查询）
 *  职责:   库类型文本、层/横切层判定、按构型计算的能力位掩码与两段式列举
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **能力掩码按构型计算，不是写死的清单**：可选后端（GMP/MPFR/FLINT/LAPACK/
 *      MKL/CUDA）默认全部关闭，"某能力是否存在"随构型变化，故掩码由编译期布尔
 *      宏算出（见 cmake/layers/L0_Core.cmake 下发的 XM_BACKEND_*）。
 *
 *      **位级可复现能力受浮点策略约束**：XM_FP_FAST=1 时 FMA 收缩被打开，结果
 *      不再跨构建/跨机器可复现 ⇒ 此时**不得**宣称 XM_CAP_BIT_REPRODUCIBLE。
 *      宣称一个本构型不具备的能力，比不宣称更糟：调用方会据此放弃更严的校验。
 *
 *      **类型表是单一事实源**：文本与两段式列举共用同一张表，避免"枚举加了但
 *      文本表没加"这类半更新（半更新的后果是诊断输出出现哨兵文本，调用方却
 *      以为自己拿到了有效类型）。
 *------------------------------------------------------------------------------
 *  依赖:   core/class、core/precision（仅取 XM_FP_FAST）
 *  导出:   XmClass_Text、XmClass_IsLayer、XmClass_IsCrossCutting、
 *          XmClass_Capabilities、XmClass_HasCapability、Xm_Library_Capabilities、
 *          XmClass_List
 *  不变量: XM_CLASS_INVALID 的能力恒为 XM_CAP_NONE；
 *          未登记类别的文本恒为 "XM_CLASS_UNKNOWN"；
 *          XmClass_List 的需求数恒为 XM_CLASS_COUNT
 *  线程:   immutable
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/

#include "XMath/Core/Class.h"

#include "XMath/Core/Precision.h"

namespace {

/// 全部库类型（顺序即枚举值顺序；下标即枚举值）
constexpr XmClass kAllClasses[XM_CLASS_COUNT] = {
    XM_CLASS_INVALID, XM_CLASS_CORE,     XM_CLASS_ARITH,    XM_CLASS_SYMBOLIC, XM_CLASS_LINALG,
    XM_CLASS_SPARSE,   XM_CLASS_OPTIM,    XM_CLASS_NUMERIC,  XM_CLASS_SPECIAL,  XM_CLASS_STATS,
    XM_CLASS_AUTODIFF, XM_CLASS_GEOMETRY, XM_CLASS_PLATFORM, XM_CLASS_VERIFY,   XM_CLASS_GPU,
};

/// 与 kAllClasses 同序的稳定文本
const char* const kAllClassText[XM_CLASS_COUNT] = {
    "XM_CLASS_INVALID", "XM_CLASS_CORE",     "XM_CLASS_ARITH",    "XM_CLASS_SYMBOLIC",
    "XM_CLASS_LINALG",  "XM_CLASS_SPARSE",   "XM_CLASS_OPTIM",    "XM_CLASS_NUMERIC",
    "XM_CLASS_SPECIAL", "XM_CLASS_STATS",    "XM_CLASS_AUTODIFF", "XM_CLASS_GEOMETRY",
    "XM_CLASS_PLATFORM", "XM_CLASS_VERIFY",  "XM_CLASS_GPU",
};

/* 枚举值必须与表下标连续对应——否则两段式列举会给出与文本表错位的类型 */
static_assert(static_cast<int32_t>(XM_CLASS_GPU) + 1 == XM_CLASS_COUNT,
              "库类型枚举必须从 0 连续编号到 XM_CLASS_COUNT-1");

/// Core 底座恒有的能力（精确整型算术 + 可验证契约 + 严格模式下的位级可复现）
XmCapability CoreCaps()
{
    XmCapability caps = XM_CAP_EXACT_ARITH | XM_CAP_CERTIFIED;
#if XM_FP_FAST == 0
    /* 严格 FP 模式（-ffp-contract=off 生效）才敢宣称位级可复现 */
    caps = caps | XM_CAP_BIT_REPRODUCIBLE;
#endif
    return caps;
}

/// 精确算术层能力（任意精度后端在位时才追加）
XmCapability ArithCaps()
{
    XmCapability caps = XM_CAP_EXACT_ARITH;
#if XM_BACKEND_GMP
    caps = caps | XM_CAP_MULTIPRECISION;
#endif
#if XM_BACKEND_MPFR
    caps = caps | XM_CAP_MULTIPRECISION;
#endif
    return caps;
}

/// 稠密线代能力（BLAS/LAPACK 在位时才追加）
XmCapability LinalgCaps()
{
    XmCapability caps = XM_CAP_NONE;
#if XM_BACKEND_LAPACK
    caps = caps | XM_CAP_BLAS;
#endif
#if XM_BACKEND_MKL
    caps = caps | XM_CAP_BLAS;
#endif
    return caps;
}

/// GPU 层能力（CUDA 在位时才追加）
XmCapability GpuCaps()
{
    XmCapability caps = XM_CAP_NONE;
#if XM_BACKEND_CUDA
    caps = caps | XM_CAP_GPU;
#endif
    return caps;
}

} /* namespace */

const char* XmClass_Text(XmClass cls)
{
    const int32_t idx = static_cast<int32_t>(cls);
    if ((idx < 0) || (idx >= XM_CLASS_COUNT)) {
        return "XM_CLASS_UNKNOWN";
    }
    return kAllClassText[idx];
}

bool XmClass_IsLayer(XmClass cls)
{
    switch (cls) {
    case XM_CLASS_CORE:
    case XM_CLASS_ARITH:
    case XM_CLASS_SYMBOLIC:
    case XM_CLASS_LINALG:
    case XM_CLASS_SPARSE:
    case XM_CLASS_OPTIM:
    case XM_CLASS_NUMERIC:
    case XM_CLASS_SPECIAL:
    case XM_CLASS_STATS:
    case XM_CLASS_AUTODIFF:
    case XM_CLASS_GEOMETRY:
    case XM_CLASS_PLATFORM:
        return true;
    default:
        return false;
    }
}

bool XmClass_IsCrossCutting(XmClass cls)
{
    return (cls == XM_CLASS_VERIFY) || (cls == XM_CLASS_GPU);
}

XmCapability XmClass_Capabilities(XmClass cls)
{
    switch (cls) {
    case XM_CLASS_CORE:     return CoreCaps();
    case XM_CLASS_ARITH:    return ArithCaps();
    case XM_CLASS_SYMBOLIC: return XM_CAP_EXACT_ARITH;
    case XM_CLASS_LINALG:   return LinalgCaps();
    case XM_CLASS_SPARSE:   return XM_CAP_SPARSE;
    case XM_CLASS_OPTIM:    return XM_CAP_NONE;
    case XM_CLASS_NUMERIC:  return XM_CAP_CERTIFIED;
    case XM_CLASS_SPECIAL:  return XM_CAP_EXACT_ARITH | XM_CAP_CERTIFIED;
    case XM_CLASS_STATS:    return XM_CAP_NONE;
    case XM_CLASS_AUTODIFF: return XM_CAP_AUTODIFF;
    case XM_CLASS_GEOMETRY: return XM_CAP_NONE;
    case XM_CLASS_PLATFORM: return XM_CAP_NONE;
    case XM_CLASS_VERIFY:   return XM_CAP_INTERVAL | XM_CAP_CERTIFIED;
    case XM_CLASS_GPU:      return GpuCaps();
    case XM_CLASS_INVALID:
    default:                return XM_CAP_NONE;
    }
}

bool XmClass_HasCapability(XmClass cls, XmCapability cap)
{
    if (cap == XM_CAP_NONE) {
        return false;
    }
    return (XmClass_Capabilities(cls) & cap) != XM_CAP_NONE;
}

XmCapability Xm_Library_Capabilities(void)
{
    XmCapability all = XM_CAP_NONE;
    for (int32_t i = 0; i < XM_CLASS_COUNT; ++i) {
        all = all | XmClass_Capabilities(kAllClasses[i]);
    }
    return all;
}

XmStatus XmClass_List(XmClass* buffer, int32_t cap, int32_t* n)
{
    /* n 为空 ⇒ 无处可写需求数 ⇒ 坏参数；此时**不写** buffer（两段式失败契约） */
    if (n == nullptr) {
        return XM_BAD_PARAM;
    }
    const int32_t need = XM_CLASS_COUNT;
    if (buffer == nullptr) {
        /* 第一趟：只查需求数 */
        *n = need;
        return XM_OK;
    }
    if (cap < need) {
        /* 溢出：**必须**写需求数；已写的前缀调用方不得依赖 */
        int32_t writable = cap;
        if (writable < 0) {
            writable = 0;
        }
        for (int32_t i = 0; i < writable; ++i) {
            buffer[i] = kAllClasses[i];
        }
        *n = need;
        return XM_OVERFLOW;
    }
    for (int32_t i = 0; i < need; ++i) {
        buffer[i] = kAllClasses[i];
    }
    *n = need;
    return XM_OK;
}
