/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ArrayView.cpp
 *  模块:   platform（L11 数值平台） / array（多维数组与 stride 视图）
 *  职责:   视图描述符的构造、校验与维度 / 步长算术
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 视图构造是纯函数**：不分配、不修改输入 ⇒ 可重入、无副作用
 *      （15 篇 §5.1 第 1 条）。所有尺寸算术都在这里收口，避免"每个操作各算
 *      一遍尺寸"导致同一形状在不同入口下解释不同。
 *
 *      **R2 尺寸乘积一律用 64 位中间量并显式检测溢出**：公共 ABI 的维长是
 *      int64，但乘积仍可能溢出 ⇒ 用"除法判界"而不是"乘完再判"（乘完再判已经
 *      溢出了，判的是错的值）。
 *
 *      **R3 标量视图（ndim == 0）的元素总数为 1**：与 NumPy 的 0 维数组同形，
 *      避免"标量到底是空还是 1 个元素"这种每处都要重想的歧义。
 *------------------------------------------------------------------------------
 *  依赖:   platform/array（公共面）、platform/internal（层内基元）
 *  导出:   XmPlatform_MakeArrayView、XmPlatform_ValidateArrayView、
 *          XmPlatform_ArrayElementCount、XmPlatform_ArrayBytes
 *  不变量: 产出的视图步长恒以元素计；维长恒 >= 0；失败路径一律不写出参
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——容器与 stride 视图）
 *============================================================================*/
#include "XMath/Platform/Array.h"

#include "Internal/PlatformInternal.h"

extern "C" XmStatus XmPlatform_MakeArrayView(XmDType dtype, const int64_t* dims, int32_t ndim,
                                               void* data, XmArrayView* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((ndim < 0) || (ndim > XM_MAX_DIMS)) {
        return XM_BAD_PARAM;
    }
    if (xm::platform::DTypeWidth(dtype) == 0) {
        return XM_BAD_PARAM;
    }
    if ((ndim > 0) && (dims == nullptr)) {
        return XM_BAD_PARAM;
    }
    int64_t count = 0;
    if (!xm::platform::ComputeElementCount(dims, ndim, &count)) {
        return XM_BAD_PARAM;
    }
    if ((count > 0) && (data == nullptr)) {
        return XM_BAD_PARAM;
    }

    XmArrayView view{};
    view.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
    view.dtype      = dtype;
    view.ndim       = ndim;
    for (int32_t i = 0; i < ndim; ++i) {
        view.dims[i] = dims[i];
    }
    xm::platform::FillRowMajorStrides(&view);
    view.data   = data;
    view.owner  = nullptr;
    view.retain = nullptr;
    view.release = nullptr;
    if (xm::platform::IsContiguous(&view)) {
        view.flags |= XM_ARRAY_FLAG_CONTIGUOUS;
    }
    *out = view;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_ValidateArrayView(const XmArrayView* view)
{
    if (view == nullptr) {
        return XM_BAD_PARAM;
    }
    if (view->structSize != static_cast<uint32_t>(sizeof(XmArrayView))) {
        return XM_BAD_PARAM;
    }
    if (xm::platform::DTypeWidth(view->dtype) == 0) {
        return XM_BAD_PARAM;
    }
    if ((view->ndim < 0) || (view->ndim > XM_MAX_DIMS)) {
        return XM_BAD_PARAM;
    }
    int64_t count = 0;
    if (!xm::platform::ComputeElementCount(view->dims, view->ndim, &count)) {
        return XM_BAD_PARAM;
    }
    for (int32_t i = 0; i < view->ndim; ++i) {
        if (view->strides[i] < 0) {
            return XM_BAD_PARAM;
        }
    }
    if ((count > 0) && (view->data == nullptr)) {
        return XM_BAD_PARAM;
    }
    return XM_OK;
}

extern "C" XmStatus XmPlatform_ArrayElementCount(const XmArrayView* view, int64_t* out)
{
    if ((view == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmPlatform_ValidateArrayView(view);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int64_t count = 0;
    if (!xm::platform::ComputeElementCount(view->dims, view->ndim, &count)) {
        return XM_BAD_PARAM;
    }
    *out = count;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_ArrayBytes(const XmArrayView* view, int64_t* out)
{
    if ((view == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmPlatform_ValidateArrayView(view);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int64_t count = 0;
    if (!xm::platform::ComputeElementCount(view->dims, view->ndim, &count)) {
        return XM_BAD_PARAM;
    }
    const int64_t width = static_cast<int64_t>(xm::platform::DTypeWidth(view->dtype));
    if ((count > 0) && (width > 0) && (count > (INT64_MAX / width))) {
        return XM_BAD_PARAM;
    }
    *out = count * width;
    return XM_OK;
}
