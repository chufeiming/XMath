/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ArrayCopy.cpp
 *  模块:   platform（L11 数值平台） / array（多维数组与 stride 视图）
 *  职责:   必然拷贝类操作：行主序物化与 dtype 转换（含误差界）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 必然拷贝的操作必须"可辨识"**：API 名带 `_Copy` 后缀（15 篇 §4.2），
 *      调用方从名字就能看出这里有拷贝，不必读文档，也不必在基准名里另外标注。
 *
 *      **R2 dtype 转换是**数值操作**，故必须给误差界**（03 篇 §8 范式 1）：
 *      f64→f32 有舍入、浮点→整数有截断、任意→bool 的误差无界 ⇒ 三类转换
 *      的误差界各不相同。位精确的搬运（物化）则恒为精确（abs = rel = 0）。
 *
 *      **R3 转换分两趟**：先全量校验（NaN / 值域），再写缓冲 ⇒ 失败时目标
 *      缓冲**一个字节都不被改写**（22 篇 §3.1：失败不写出参）。一趟写法会
 *      留下"写了一半"的缓冲，调用方无法判断该重试还是该丢弃。
 *
 *      **R4 同类型转换走原始字节搬运**：保持 NaN 载荷与 −0.0 的符号位逐位
 *      不变（经由 `double` 中转则不保证）。
 *------------------------------------------------------------------------------
 *  依赖:   platform/array（公共面）、platform/internal（层内基元）
 *  导出:   XmPlatform_ArrayAsContiguousCopy、XmPlatform_ArrayCastBytes、
 *          XmPlatform_ArrayCastCopy
 *  不变量: 物化结果按行主序排列；转换失败时目标缓冲不被改写；成功时 err 恒被写入
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——必然拷贝类操作）
 *============================================================================*/
#include "XMath/Platform/Array.h"

#include "Internal/PlatformInternal.h"

#include <cmath>
#include <cstring>
#include <limits>

namespace {

/// 元素值的中间表示（按源 dtype 解释其中相应字段）
struct Elem {
    double  d; ///< 源为浮点时的值
    int64_t i; ///< 源为整数时的值
    uint8_t b; ///< 源为布尔时的值（0 / 1）
};

/// 读一个元素（按源 dtype 解释）
Elem ReadElem(const uint8_t* base, XmDType dtype, int64_t byteOffset)
{
    Elem e{};
    switch (dtype) {
    case XM_DTYPE_F32: {
        float v = 0.0f;
        std::memcpy(&v, base + byteOffset, sizeof v);
        e.d = static_cast<double>(v);
        break;
    }
    case XM_DTYPE_F64: {
        double v = 0.0;
        std::memcpy(&v, base + byteOffset, sizeof v);
        e.d = v;
        break;
    }
    case XM_DTYPE_I32: {
        int32_t v = 0;
        std::memcpy(&v, base + byteOffset, sizeof v);
        e.i = static_cast<int64_t>(v);
        break;
    }
    case XM_DTYPE_I64: {
        int64_t v = 0;
        std::memcpy(&v, base + byteOffset, sizeof v);
        e.i = v;
        break;
    }
    case XM_DTYPE_BOOL: {
        const uint8_t v = base[byteOffset];
        e.b = (v != 0U) ? 1U : 0U;
        break;
    }
    default:
        break;
    }
    return e;
}

/// 写一个元素（按目标 dtype 解释）
void WriteElem(uint8_t* base, XmDType dtype, int64_t byteOffset, const Elem& value)
{
    switch (dtype) {
    case XM_DTYPE_F32: {
        const float v = static_cast<float>(value.d);
        std::memcpy(base + byteOffset, &v, sizeof v);
        break;
    }
    case XM_DTYPE_F64: {
        const double v = value.d;
        std::memcpy(base + byteOffset, &v, sizeof v);
        break;
    }
    case XM_DTYPE_I32: {
        const int32_t v = static_cast<int32_t>(value.i);
        std::memcpy(base + byteOffset, &v, sizeof v);
        break;
    }
    case XM_DTYPE_I64: {
        const int64_t v = value.i;
        std::memcpy(base + byteOffset, &v, sizeof v);
        break;
    }
    case XM_DTYPE_BOOL: {
        base[byteOffset] = value.b;
        break;
    }
    default:
        break;
    }
}

/// 元素值转换（NaN / 值域不合时返回失败码）
XmStatus ConvertElem(XmDType srcType, XmDType dstType, const Elem& src, Elem* dst)
{
    Elem out{};

    // ── 目标为布尔：非零 → 1（误差无界，误差界另行登记为"未知"）──────────
    if (dstType == XM_DTYPE_BOOL) {
        switch (srcType) {
        case XM_DTYPE_F32:
        case XM_DTYPE_F64:
            out.b = (src.d != 0.0) ? 1U : 0U;
            break;
        case XM_DTYPE_I32:
        case XM_DTYPE_I64:
            out.b = (src.i != 0) ? 1U : 0U;
            break;
        case XM_DTYPE_BOOL:
            out.b = (src.b != 0U) ? 1U : 0U;
            break;
        default:
            return XM_BAD_PARAM;
        }
        *dst = out;
        return XM_OK;
    }

    // ── 源为布尔：0 / 1 在各目标类型里都精确 ───────────────────────────────
    if (srcType == XM_DTYPE_BOOL) {
        const double dv = (src.b != 0U) ? 1.0 : 0.0;
        const int64_t iv = (src.b != 0U) ? 1 : 0;
        switch (dstType) {
        case XM_DTYPE_F32:
        case XM_DTYPE_F64:
            out.d = dv;
            break;
        case XM_DTYPE_I32:
        case XM_DTYPE_I64:
            out.i = iv;
            break;
        default:
            return XM_BAD_PARAM;
        }
        *dst = out;
        return XM_OK;
    }

    // ── 源为浮点 ──────────────────────────────────────────────────────────
    if ((srcType == XM_DTYPE_F32) || (srcType == XM_DTYPE_F64)) {
        const double dv = src.d;
        if (dstType == XM_DTYPE_F32) {
            // NOTE: f32 值在 f64 里可精确表示 ⇒ 经 double 中转不会引入二次舍入。
            out.d = static_cast<double>(static_cast<float>(dv));
        } else if (dstType == XM_DTYPE_F64) {
            out.d = dv;
        } else {
            if (Xm_IsNaN(dv)) {
                return XM_BAD_PARAM;               // NaN 不可转为整型（03 篇 §5.1）
            }
            const double t = std::trunc(dv);       // 截断向零
            if (dstType == XM_DTYPE_I32) {
                if ((t < -2147483648.0) || (t > 2147483647.0)) {
                    return XM_DOMAIN;              // 值域外（03 篇 §5.1）
                }
                out.i = static_cast<int64_t>(t);
            } else {
                if ((t < -9223372036854775808.0) || (t >= 9223372036854775808.0)) {
                    return XM_DOMAIN;
                }
                out.i = static_cast<int64_t>(t);
            }
        }
        *dst = out;
        return XM_OK;
    }

    // ── 源为整数 ──────────────────────────────────────────────────────────
    {
        const int64_t iv = src.i;
        if (dstType == XM_DTYPE_I32) {
            if ((iv < -2147483648LL) || (iv > 2147483647LL)) {
                return XM_DOMAIN;
            }
            out.i = iv;
        } else if (dstType == XM_DTYPE_I64) {
            out.i = iv;
        } else if (dstType == XM_DTYPE_F32) {
            // NOTE: int64 → float 直转（不经 double）⇒ 无二次舍入。
            out.d = static_cast<double>(static_cast<float>(iv));
        } else {
            out.d = static_cast<double>(iv);
        }
        *dst = out;
        return XM_OK;
    }
}

/// 转换的误差界（全数组最坏情形的上界；03 篇 §3.1）
XmErrBound CastErrBound(XmDType srcType, XmDType dstType)
{
    XmErrBound bound = XmErrBound_Abs(0.0);
    if (srcType == dstType) {
        return bound;                              // 位精确搬运
    }
    if (dstType == XM_DTYPE_BOOL) {
        bound.abs = std::numeric_limits<double>::infinity();   // 误差界未知（03 篇 §3.3）
        return bound;
    }
    if (dstType == XM_DTYPE_F64) {
        if (srcType == XM_DTYPE_I64) {
            bound.rel = 0x1p-53;                   // |i| > 2^53 时才有舍入
        }
        return bound;                              // f32→f64 / i32→f64 精确
    }
    if (dstType == XM_DTYPE_F32) {
        bound.abs = 0x1p-126;                      // 覆盖下溢区（最小正规 float）
        bound.rel = 0x1p-24;                       // 0.5 * FLT_EPSILON
        return bound;
    }
    bound.abs = 1.0;                               // 截断向零 ⇒ |err| < 1
    return bound;
}

} /* namespace */

extern "C" XmStatus XmPlatform_ArrayAsContiguousCopy(const XmArrayView* src, void* dst,
                                                       int64_t dstBytes, XmErrBound* err)
{
    if ((src == nullptr) || (dst == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmPlatform_ValidateArrayView(src);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int64_t bytes = 0;
    const XmStatus bs = XmPlatform_ArrayBytes(src, &bytes);
    if (!XM_SUCCEEDED(bs)) {
        return bs;
    }
    if (dstBytes < bytes) {
        return XM_BAD_PARAM;
    }

    const uint8_t* base = static_cast<const uint8_t*>(src->data);
    uint8_t* out        = static_cast<uint8_t*>(dst);
    const int32_t width = xm::platform::DTypeWidth(src->dtype);
    int64_t dstOffset   = 0;
    xm::platform::ForEachElementOffset(src, [&](int64_t off) {
        std::memcpy(out + dstOffset, base + off, static_cast<size_t>(width));
        dstOffset += static_cast<int64_t>(width);
    });
    *err = XmErrBound_Abs(0.0);                    // 位精确搬运 ⇒ 精确
    return XM_OK;
}

extern "C" XmStatus XmPlatform_ArrayCastBytes(const XmArrayView* src, XmDType dstType, int64_t* out)
{
    if ((src == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmPlatform_ValidateArrayView(src);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int32_t width = xm::platform::DTypeWidth(dstType);
    if (width == 0) {
        return XM_BAD_PARAM;
    }
    int64_t count = 0;
    if (!xm::platform::ComputeElementCount(src->dims, src->ndim, &count)) {
        return XM_BAD_PARAM;
    }
    const int64_t w = static_cast<int64_t>(width);
    if ((count > 0) && (count > (INT64_MAX / w))) {
        return XM_BAD_PARAM;
    }
    *out = count * w;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_ArrayCastCopy(const XmArrayView* src, XmDType dstType, void* dst,
                                               int64_t dstBytes, XmErrBound* err)
{
    if ((src == nullptr) || (dst == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmPlatform_ValidateArrayView(src);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int64_t need = 0;
    const XmStatus bs = XmPlatform_ArrayCastBytes(src, dstType, &need);
    if (!XM_SUCCEEDED(bs)) {
        return bs;
    }
    if (dstBytes < need) {
        return XM_BAD_PARAM;
    }

    const uint8_t* base = static_cast<const uint8_t*>(src->data);
    uint8_t* out        = static_cast<uint8_t*>(dst);
    const int32_t srcWidth = xm::platform::DTypeWidth(src->dtype);
    const int32_t dstWidth = xm::platform::DTypeWidth(dstType);
    const bool rawSame      = (src->dtype == dstType) && (dstType != XM_DTYPE_BOOL);

    if (!rawSame) {
        // ── 第一趟：全量校验（失败 ⇒ 目标缓冲一个字节都不写）──────────────
        XmStatus probe = XM_OK;
        xm::platform::ForEachElementOffset(src, [&](int64_t off) {
            if (!XM_SUCCEEDED(probe)) {
                return;
            }
            const Elem value = ReadElem(base, src->dtype, off);
            Elem converted{};
            const XmStatus cst = ConvertElem(src->dtype, dstType, value, &converted);
            if (!XM_SUCCEEDED(cst)) {
                probe = cst;
            }
        });
        if (!XM_SUCCEEDED(probe)) {
            return probe;
        }
    }

    // ── 第二趟：写出 ──────────────────────────────────────────────────────
    int64_t dstOffset = 0;
    xm::platform::ForEachElementOffset(src, [&](int64_t off) {
        if (rawSame) {
            std::memcpy(out + dstOffset, base + off, static_cast<size_t>(srcWidth));
        } else {
            const Elem value = ReadElem(base, src->dtype, off);
            Elem converted{};
            (void)ConvertElem(src->dtype, dstType, value, &converted);
            WriteElem(out + dstOffset, dstType, 0, converted);
        }
        dstOffset += static_cast<int64_t>(dstWidth);
    });
    *err = CastErrBound(src->dtype, dstType);
    return XM_OK;
}
