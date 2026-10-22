/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ArrayOps.cpp
 *  模块:   platform（L11 数值平台） / array（多维数组与 stride 视图）
 *  职责:   视图类（零拷贝）操作：切片 / 重排 / 变形 / 扩维 / 去维 / 广播
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本文件里的每一个操作都零拷贝**：只改**元数据**（dims / strides /
 *      data 偏移 / flags），一个字节都不复制。零拷贝的代价是**别名**——调用方
 *      改了一处数据，别处看到的值也变了 ⇒ 别名必须**可查询**（owner/retain/
 *      release 三元组 + OWNED 标志）而不是隐式共享（15 篇 §4.2 末条）。
 *
 *      **R2 派生视图持有缓冲的"又一份"引用**：切片 / 重排出来的视图与父视图
 *      共享同一缓冲，但它是**独立**的视图 ⇒ 它自己 retain 一次 ⇒ 父视图先死
 *      也不影响它。若不 retain，派生视图的寿命就会隐式绑死在父视图上。
 *
 *      **R3 不可静默拷贝**：reshape 只在源视图 C 连续时提供；非连续时返回
 *      XM_BAD_PARAM（15 篇 §5：不可静默拷贝，那会违背"必须拷贝要标名"）。
 *      需要物化请显式调用 `XmPlatform_ArrayAsContiguousCopy()`。
 *
 *      **R4 广播用 0 步长表达**：广播是**结构信息**而不是类型信息 ⇒ 不新增
 *      dtype，只加标志位（15 篇 §2.1 末条）。
 *------------------------------------------------------------------------------
 *  依赖:   platform/array（公共面）、platform/internal（层内基元）
 *  导出:   XmPlatform_ArraySlice、XmPlatform_ArrayPermute、XmPlatform_ArrayReshape、
 *          XmPlatform_ArrayExpandDims、XmPlatform_ArraySqueeze、
 *          XmPlatform_ArrayBroadcastTo、XmPlatform_ArrayViewRelease
 *  不变量: 产出视图的 data 恒落在源缓冲区内（零拷贝的直接证据）；派生视图
 *          持有缓冲的一份引用；失败路径一律不写出参
 *  线程:   immutable（纯函数；引用计数的增减非原子 ⇒ 同一缓冲不得并发 retain）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——视图类零拷贝操作）
 *============================================================================*/
#include "XMath/Platform/Array.h"

#include "Internal/PlatformInternal.h"

namespace {

/// 产出视图的公共骨架：拷贝身份字段，按 contiguity 重算标志位
void FillDerivedFlags(XmArrayView* view)
{
    view->flags &= ~(XM_ARRAY_FLAG_CONTIGUOUS | XM_ARRAY_FLAG_TRANSPOSED);
    if (xm::platform::IsContiguous(view)) {
        view->flags |= XM_ARRAY_FLAG_CONTIGUOUS;
    }
}

/// 把源视图的缓冲引用接到派生视图上（派生视图自己持有一份）
void AdoptOwner(XmArrayView* dst, const XmArrayView* src)
{
    dst->owner   = src->owner;
    dst->retain  = src->retain;
    dst->release = src->release;
    if ((dst->owner != nullptr) && (dst->retain != nullptr)) {
        (void)dst->retain(dst->owner);
        dst->flags |= XM_ARRAY_FLAG_OWNED;
    }
}

/// 源视图 data 的字节基址（data 为空时返回 NULL）
const uint8_t* DataBytes(const XmArrayView* view)
{
    return static_cast<const uint8_t*>(view->data);
}

} /* namespace */

extern "C" XmStatus XmPlatform_ArraySlice(const XmArrayView* src, const int64_t* starts,
                                            const int64_t* counts, XmArrayView* out)
{
    if ((src == nullptr) || (starts == nullptr) || (counts == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmPlatform_ValidateArrayView(src);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int64_t offset = 0;
    for (int32_t i = 0; i < src->ndim; ++i) {
        const int64_t cnt = counts[i];
        if (cnt < 0) {
            return XM_BAD_PARAM;
        }
        if (src->dims[i] == 0) {
            if (cnt != 0) {
                return XM_BAD_PARAM;               // 空维的子块只能为空
            }
            continue;
        }
        if ((starts[i] < 0) || (starts[i] > src->dims[i])) {
            return XM_BAD_PARAM;
        }
        if (cnt > (src->dims[i] - starts[i])) {
            return XM_BAD_PARAM;
        }
        offset += starts[i] * src->strides[i];
    }

    XmArrayView view{};
    view.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
    view.dtype      = src->dtype;
    view.ndim       = src->ndim;
    for (int32_t i = 0; i < src->ndim; ++i) {
        view.dims[i]    = counts[i];
        view.strides[i] = src->strides[i];
    }
    const uint8_t* base = DataBytes(src);
    if (base != nullptr) {
        const int64_t width = static_cast<int64_t>(xm::platform::DTypeWidth(src->dtype));
        view.data = base + (offset * width);
    } else {
        view.data = nullptr;
    }
    AdoptOwner(&view, src);
    FillDerivedFlags(&view);
    *out = view;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_ArrayPermute(const XmArrayView* src, const int32_t* order,
                                             XmArrayView* out)
{
    if ((src == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((src->ndim > 0) && (order == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmPlatform_ValidateArrayView(src);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    bool seen[XM_MAX_DIMS] = {false};
    for (int32_t i = 0; i < src->ndim; ++i) {
        const int32_t axis = order[i];
        if ((axis < 0) || (axis >= src->ndim)) {
            return XM_BAD_PARAM;
        }
        if (seen[axis]) {
            return XM_BAD_PARAM;                   // 不是排列
        }
        seen[axis] = true;
    }

    XmArrayView view{};
    view.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
    view.dtype      = src->dtype;
    view.ndim       = src->ndim;
    for (int32_t i = 0; i < src->ndim; ++i) {
        view.dims[i]    = src->dims[order[i]];
        view.strides[i] = src->strides[order[i]];
    }
    view.data = src->data;
    AdoptOwner(&view, src);
    FillDerivedFlags(&view);
    view.flags |= XM_ARRAY_FLAG_TRANSPOSED;
    *out = view;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_ArrayReshape(const XmArrayView* src, const int64_t* dims,
                                              int32_t ndim, XmArrayView* out)
{
    if ((src == nullptr) || (dims == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((ndim < 0) || (ndim > XM_MAX_DIMS)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmPlatform_ValidateArrayView(src);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int64_t srcCount = 0;
    int64_t dstCount = 0;
    if (!xm::platform::ComputeElementCount(src->dims, src->ndim, &srcCount)) {
        return XM_BAD_PARAM;
    }
    if (!xm::platform::ComputeElementCount(dims, ndim, &dstCount)) {
        return XM_BAD_PARAM;
    }
    if (srcCount != dstCount) {
        return XM_BAD_PARAM;
    }
    if (!xm::platform::IsContiguous(src)) {
        return XM_BAD_PARAM;                       // 非连续 ⇒ 变形必然拷贝（不静默）
    }

    XmArrayView view{};
    view.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
    view.dtype      = src->dtype;
    view.ndim       = ndim;
    for (int32_t i = 0; i < ndim; ++i) {
        view.dims[i] = dims[i];
    }
    xm::platform::FillRowMajorStrides(&view);
    view.data = src->data;
    AdoptOwner(&view, src);
    FillDerivedFlags(&view);
    *out = view;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_ArrayExpandDims(const XmArrayView* src, int32_t axis, XmArrayView* out)
{
    if ((src == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmPlatform_ValidateArrayView(src);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if ((axis < 0) || (axis > src->ndim)) {
        return XM_BAD_PARAM;
    }
    if (src->ndim >= XM_MAX_DIMS) {
        return XM_BAD_PARAM;
    }

    XmArrayView view{};
    view.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
    view.dtype      = src->dtype;
    view.ndim       = src->ndim + 1;
    for (int32_t i = 0; i < axis; ++i) {
        view.dims[i]    = src->dims[i];
        view.strides[i] = src->strides[i];
    }
    view.dims[axis] = 1;
    for (int32_t i = axis; i < src->ndim; ++i) {
        view.dims[i + 1]    = src->dims[i];
        view.strides[i + 1] = src->strides[i];
    }
    view.data = src->data;
    AdoptOwner(&view, src);
    FillDerivedFlags(&view);
    *out = view;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_ArraySqueeze(const XmArrayView* src, XmArrayView* out)
{
    if ((src == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmPlatform_ValidateArrayView(src);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    XmArrayView view{};
    view.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
    view.dtype      = src->dtype;
    for (int32_t i = 0; i < src->ndim; ++i) {
        if (src->dims[i] == 1) {
            continue;                              // 去掉长度为 1 的维
        }
        view.dims[view.ndim]    = src->dims[i];
        view.strides[view.ndim] = src->strides[i];
        view.ndim += 1;
    }
    view.data = src->data;
    AdoptOwner(&view, src);
    FillDerivedFlags(&view);
    *out = view;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_ArrayBroadcastTo(const XmArrayView* src, const int64_t* dims,
                                                  int32_t ndim, XmArrayView* out)
{
    if ((src == nullptr) || (dims == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((ndim < 0) || (ndim > XM_MAX_DIMS)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmPlatform_ValidateArrayView(src);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (ndim < src->ndim) {
        return XM_BAD_PARAM;
    }
    int64_t count = 0;
    if (!xm::platform::ComputeElementCount(dims, ndim, &count)) {
        return XM_BAD_PARAM;
    }

    XmArrayView view{};
    view.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
    view.dtype      = src->dtype;
    view.ndim       = ndim;
    int32_t srcAxis = src->ndim - 1;
    for (int32_t dstAxis = ndim - 1; dstAxis >= 0; --dstAxis) {
        const int64_t dstDim = dims[dstAxis];
        if (dstDim < 0) {
            return XM_BAD_PARAM;
        }
        if (srcAxis < 0) {
            view.dims[dstAxis]    = dstDim;
            view.strides[dstAxis] = 0;            // 源缺该维 ⇒ 广播（0 步长）
            continue;
        }
        const int64_t srcDim = src->dims[srcAxis];
        if (srcDim == dstDim) {
            view.dims[dstAxis]    = dstDim;
            view.strides[dstAxis] = src->strides[srcAxis];
        } else if (srcDim == 1) {
            view.dims[dstAxis]    = dstDim;
            view.strides[dstAxis] = 0;            // 源维为 1 ⇒ 广播
        } else {
            return XM_BAD_PARAM;                   // 形状不可广播
        }
        srcAxis -= 1;
    }
    view.data = src->data;
    AdoptOwner(&view, src);
    FillDerivedFlags(&view);
    for (int32_t i = 0; i < ndim; ++i) {
        if (view.strides[i] == 0) {
            view.flags |= XM_ARRAY_FLAG_BROADCAST;
            break;
        }
    }
    *out = view;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_ArrayViewRelease(XmArrayView* view)
{
    if (view == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((view->owner != nullptr) && (view->release != nullptr)) {
        view->release(view->owner);
    }
    view->owner   = nullptr;
    view->retain  = nullptr;
    view->release = nullptr;
    view->flags &= ~XM_ARRAY_FLAG_OWNED;
    return XM_OK;
}
