/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Buffer.cpp
 *  模块:   platform（L11 数值平台） / buffer（拥有型缓冲与引用计数）
 *  职责:   XmBuffer 的创建 / 引用计数 / 释放，以及缓冲到视图的接线
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 分配与释放都走 `XmMem_Alloc` / `XmMem_Free`**：本库承诺"全部分配
 *      / 释放都经过注入分配器（宿主池无旁路）"（Mem.h 盒式头 R4）⇒ 本层若
 *      自建 malloc/free 通路，宿主的内存池就出现旁路（配额与统计的漏洞）。
 *
 *      **R2 引用计数归零时才释放**：`XmBuffer` 自己持有一份（创建时计数为 1），
 *      每个由它派生的视图再持有一份 ⇒ 视图全部归还后缓冲仍在，调用方显式
 *      release 才真正释放。这让"视图存活期间缓冲不死"成为**结构保证**而不是
 *      调用方的口头纪律。
 *
 *      **R3 引用计数非原子**：本层的并发纪律是 ctx-confined（一个缓冲同一时刻
 *      只被一个线程操作）⇒ 增减不做原子操作（省掉每视图一次的原子开销）。
 *      需要并发共享同一缓冲时，调用方自行加锁——本层**不假装**提供线程安全。
 *------------------------------------------------------------------------------
 *  依赖:   platform/buffer（公共面）、platform/internal（层内基元）
 *  导出:   XmPlatform_BufferCreate、XmPlatform_BufferRetain、
 *          XmPlatform_BufferRelease、XmPlatform_BufferQuery、
 *          XmPlatform_BufferData、XmPlatform_BufferView
 *  不变量: 新建缓冲的引用计数恒为 1；归零时数据与句柄一并释放；
 *          BufferView 产出的视图 owner 非空且带 XM_ARRAY_FLAG_OWNED
 *  线程:   ctx-confined（引用计数非原子，同一缓冲不得并发 retain/release）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——拥有型缓冲）
 *============================================================================*/
#include "XMath/Platform/Buffer.h"

#include "Internal/PlatformInternal.h"

extern "C" XmStatus XmPlatform_BufferCreate(int64_t bytes, XmBuffer** out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (bytes < 0) {
        return XM_BAD_PARAM;
    }
    void* data = nullptr;
    if (bytes > 0) {
        const XmStatus st = XmMem_Alloc(static_cast<size_t>(bytes), &data);
        if (!XM_SUCCEEDED(st)) {
            return st;                             // XM_OOM：内存不足（不写出参）
        }
    }
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(sizeof(XmBuffer), &raw);
    if (!XM_SUCCEEDED(st)) {
        XmMem_Free(data);                          // 半途失败 ⇒ 不留泄漏
        return st;
    }
    XmBuffer* buffer = static_cast<XmBuffer*>(raw);
    buffer->data     = data;
    buffer->bytes    = bytes;
    buffer->refCount = 1;
    *out = buffer;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_BufferRetain(XmBuffer* buffer)
{
    if (buffer == nullptr) {
        return XM_BAD_PARAM;
    }
    buffer->refCount += 1;
    return XM_OK;
}

extern "C" void XmPlatform_BufferRelease(XmBuffer* buffer)
{
    if (buffer == nullptr) {
        return;
    }
    buffer->refCount -= 1;
    if (buffer->refCount <= 0) {
        XmMem_Free(buffer->data);
        XmMem_Free(buffer);
    }
}

extern "C" XmStatus XmPlatform_BufferQuery(const XmBuffer* buffer, XmBufferInfo* out)
{
    if ((buffer == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmBufferInfo))) {
        return XM_BAD_PARAM;
    }
    XmBufferInfo info{};
    info.structSize = static_cast<uint32_t>(sizeof(XmBufferInfo));
    info.bytes      = buffer->bytes;
    info.refCount   = buffer->refCount;
    info.owned      = 1U;
    *out = info;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_BufferData(const XmBuffer* buffer, void** out)
{
    if ((buffer == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    *out = buffer->data;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_BufferView(XmBuffer* buffer, XmDType dtype, const int64_t* dims,
                                            int32_t ndim, XmArrayView* out)
{
    if ((buffer == nullptr) || (out == nullptr)) {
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
    const int64_t width = static_cast<int64_t>(xm::platform::DTypeWidth(dtype));
    if ((count > 0) && (count > (buffer->bytes / width))) {
        return XM_BAD_PARAM;                       // 元素总字节数超过缓冲字节数
    }

    XmArrayView view{};
    view.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
    view.dtype      = dtype;
    view.ndim       = ndim;
    for (int32_t i = 0; i < ndim; ++i) {
        view.dims[i] = dims[i];
    }
    xm::platform::FillRowMajorStrides(&view);
    view.data    = buffer->data;
    view.owner   = buffer;
    view.retain  = &xm::platform::BufferRetainTrampoline;
    view.release = &xm::platform::BufferReleaseTrampoline;
    view.flags   = XM_ARRAY_FLAG_OWNED;
    if (xm::platform::IsContiguous(&view)) {
        view.flags |= XM_ARRAY_FLAG_CONTIGUOUS;
    }
    (void)view.retain(view.owner);                // 视图持有缓冲的一份引用
    *out = view;
    return XM_OK;
}
