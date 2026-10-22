/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Interop.cpp
 *  模块:   platform（L11 数值平台） / interop（外部缓冲区交入）
 *  职责:   外部（BLAS / LAPACK / 调用方自有）行主序与列主序缓冲区的交入
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 两条路径分成两个 API**：行主序 ⇒ 零拷贝视图；列主序 ⇒ 必然拷贝。
 *      合成一个"自动判断"的接口，调用方从名字上看不出有没有拷贝 ⇒ 基准名与
 *      性能报告会失真（15 篇 §4.2 的纪律：必然拷贝的操作必须可辨识）。
 *
 *      **R2 外部缓冲区的寿命归调用方**：交入的视图 `owner` / `retain` /
 *      `release` 三元组**皆空** ⇒ 本层既不代管，也不假装能检测它是否已失效
 *      （15 篇 §4.3）。视图存活期间调用方不得释放或重分配那块内存。
 *
 *      **R3 `lda` 必须校验**：`lda < cols` ⇒ 越界读 ⇒ 一律 `XM_BAD_PARAM`。
 *
 *      **R4 重排原语的归属（诚实登记）**：按 15 篇 §1.3 的裁定，行 ↔ 列主序
 *      的**转换原语**应归 `Core/Layout.h`（L0-Core），以免 L3 的 LAPACK 后端
 *      反向依赖 L11（24 篇 §4 禁向上依赖）。实测（2026-10-22）：
 *      `include/XMath/Core/Layout.h` **尚不存在** ⇒ 本层先在层内实现平台侧的
 *      这**一处**重排，供调用方 / 绑定路径使用。L0 落地 `Core/Layout.h` 后，
 *          **只需把 `CopyColumnMajorToRowMajor()` 的函数体改为向下调用 Core 的
 *      原语**（单点替换）⇒ 不会留下第二份实现。
 *------------------------------------------------------------------------------
 *  依赖:   platform/interop（公共面）、platform/internal（层内基元）
 *  导出:   XmPlatform_ViewFromRowMajor、XmPlatform_ViewFromColumnMajor
 *  不变量: 交入的视图 owner / retain / release 恒为 NULL；lda < cols 一律判
 *          XM_BAD_PARAM；失败路径一律不写出参
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——外部缓冲区交入）
 *============================================================================*/
#include "XMath/Platform/Interop.h"

#include "Internal/PlatformInternal.h"

#include <cstring>

namespace {

/// 校验外部缓冲区描述的公共部分（行数 / 列数 / lda / 元素宽度）
XmStatus CheckForeign(const XmForeignView* foreign, int64_t* count)
{
    if (foreign == nullptr) {
        return XM_BAD_PARAM;
    }
    if (foreign->structSize != static_cast<uint32_t>(sizeof(XmForeignView))) {
        return XM_BAD_PARAM;
    }
    if (xm::platform::DTypeWidth(foreign->dtype) == 0) {
        return XM_BAD_PARAM;
    }
    if ((foreign->rows < 0) || (foreign->cols < 0)) {
        return XM_BAD_PARAM;
    }
    if (foreign->lda < foreign->cols) {
        return XM_BAD_PARAM;                       // 行跨度不足 ⇒ 越界读
    }
    if ((foreign->rows != 0) && (foreign->cols != 0) && (foreign->data == nullptr)) {
        return XM_BAD_PARAM;
    }
    int64_t n = foreign->rows;
    if ((foreign->cols != 0) && (n > (INT64_MAX / foreign->cols))) {
        return XM_BAD_PARAM;                       // 尺寸乘积溢出
    }
    n *= foreign->cols;
    if (count != nullptr) {
        *count = n;
    }
    return XM_OK;
}

/// 列主序 → 行主序的**唯一**重排实现点（见文件头 R4）
/// @note 外部缓冲区是**宿主序**（调用方自己的内存）⇒ 这里只做字节搬运，
///       不做任何字节序转换（字节序归一只属于序列化格式）。
void CopyColumnMajorToRowMajor(const uint8_t* src, int64_t rows, int64_t cols, int64_t lda,
                                int32_t width, uint8_t* dst)
{
    for (int64_t r = 0; r < rows; ++r) {
        for (int64_t c = 0; c < cols; ++c) {
            const int64_t srcOff = (c * lda + r) * static_cast<int64_t>(width);
            const int64_t dstOff = (r * cols + c) * static_cast<int64_t>(width);
            std::memcpy(dst + dstOff, src + srcOff, static_cast<size_t>(width));
        }
    }
}

} /* namespace */

extern "C" XmStatus XmPlatform_ViewFromRowMajor(const XmForeignView* foreign, XmArrayView* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = CheckForeign(foreign, nullptr);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (foreign->columnMajor != 0U) {
        return XM_BAD_PARAM;                       // 本接口只接受行主序
    }
    XmArrayView view{};
    view.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
    view.dtype      = foreign->dtype;
    view.ndim       = 2;
    view.dims[0]    = foreign->rows;
    view.dims[1]    = foreign->cols;
    xm::platform::FillRowMajorStrides(&view);
    view.data    = foreign->data;
    view.owner   = nullptr;                        // 外部内存：寿命归调用方
    view.retain  = nullptr;
    view.release = nullptr;
    if (xm::platform::IsContiguous(&view)) {
        view.flags |= XM_ARRAY_FLAG_CONTIGUOUS;
    }
    *out = view;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_ViewFromColumnMajor(const XmForeignView* foreign, void* dst,
                                                     int64_t dstBytes, XmArrayView* out,
                                                     int64_t* needed)
{
    if ((out == nullptr) || (needed == nullptr)) {
        return XM_BAD_PARAM;
    }
    int64_t count = 0;
    const XmStatus st = CheckForeign(foreign, &count);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (foreign->columnMajor == 0U) {
        return XM_BAD_PARAM;                       // 本接口只接受列主序
    }
    const int64_t width = static_cast<int64_t>(xm::platform::DTypeWidth(foreign->dtype));
    if ((count > 0) && (count > (INT64_MAX / width))) {
        return XM_BAD_PARAM;
    }
    const int64_t need = count * width;
    if (dstBytes < need) {
        *needed = need;                            // 两段式：写需求数（22 篇 §3.1）
        return XM_OVERFLOW;
    }
    if ((need > 0) && (dst == nullptr)) {
        return XM_BAD_PARAM;
    }

    if (need > 0) {
        CopyColumnMajorToRowMajor(static_cast<const uint8_t*>(foreign->data), foreign->rows,
                                   foreign->cols, foreign->lda,
                                   xm::platform::DTypeWidth(foreign->dtype),
                                   static_cast<uint8_t*>(dst));
    }

    XmArrayView view{};
    view.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
    view.dtype      = foreign->dtype;
    view.ndim       = 2;
    view.dims[0]    = foreign->rows;
    view.dims[1]    = foreign->cols;
    xm::platform::FillRowMajorStrides(&view);
    view.data    = dst;                           // 目标缓冲归调用方所有
    view.owner   = nullptr;
    view.retain  = nullptr;
    view.release = nullptr;
    if (xm::platform::IsContiguous(&view)) {
        view.flags |= XM_ARRAY_FLAG_CONTIGUOUS;
    }
    *needed = need;                               // 成功时也写需求字节数（两段式口径）
    *out   = view;
    return XM_OK;
}
