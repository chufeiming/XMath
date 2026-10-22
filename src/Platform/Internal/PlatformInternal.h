/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   PlatformInternal.h
 *  模块:   platform（L11 数值平台） / internal（层内私有基元）
 *  职责:   拥有型缓冲的私有布局、dtype 宽度、尺寸算术与小端字节序基元
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 私有头只放"层内多文件共用"的基元**：视图遍历、尺寸算术、字节序
 *      归一、CRC-32 这几样被本层多个 .cpp 共用，若各写一份就会漂移（同一件事
 *      两套口径 ⇒ 门禁看着绿、实际行为分叉）。
 *
 *      **R2 不透明类型的定义在这里**：`XmBuffer` 的布局不进 ABI（23 篇 §4 的
 *      冻结范围）⇒ 定义放在私有头，公共头只暴露不透明句柄。
 *
 *      **R3 字节序归一只有一个入口**：写盘 / 读盘、元素搬运都走 `Store*Le` /
 *      `Load*Le` 与 `StoreElemLe` / `LoadElemHost` ⇒ "小端归一"这件事只有一处
 *      实现，不会出现"某条路径忘了换字节序"的分叉。
 *
 *      **R4 本头不含任何数学**：只有类型宽度、尺寸算术与字节搬运。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem（分配器出口）、core/precision（XmErrBound）、platform/array、
 *          platform/buffer
 *  导出:   XmBuffer（私有布局）、xm::platform::*（层内基元）
 *  不变量: DTypeWidth 对未登记 dtype 恒返回 0；ComputeElementCount 在负维长或
 *          乘积溢出时恒返回 false；HostIsLittleEndian 的结果与实际字节序一致
 *  线程:   immutable（全部为纯函数或只读基元）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——层内私有基元）
 *============================================================================*/
#ifndef XMATH_PLATFORM_INTERNAL_PLATFORMINTERNAL_H
#define XMATH_PLATFORM_INTERNAL_PLATFORMINTERNAL_H

#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"
#include "XMath/Platform/Array.h"
#include "XMath/Platform/Buffer.h"

#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>

/// 拥有型缓冲的**私有布局**（不透明类型；布局不进 ABI）
struct XmBuffer {
    void*   data;     ///< 数据基址（由 XmMem_Alloc 分配；bytes==0 时为 NULL）
    int64_t bytes;    ///< 字节数
    int64_t refCount; ///< 引用计数（新建时为 1）
};

namespace xm {
namespace platform {

/// 元素存储宽度（字节）；**不可用的 dtype 返回 0**
/// @note 本函数**就是** dtype 的可用性判据（公共入口一律以
///       `DTypeWidth(dtype) == 0` 判 `XM_BAD_PARAM`）⇒ `default:` 分支正是
///       校验路径本身，**不是**"走不到的兜底"（`XM_DTYPE_INVALID` 走这里）。
inline int32_t DTypeWidth(XmDType dtype)
{
    switch (dtype) {
    case XM_DTYPE_F32:
        return 4;
    case XM_DTYPE_F64:
        return 8;
    case XM_DTYPE_I32:
        return 4;
    case XM_DTYPE_I64:
        return 8;
    case XM_DTYPE_BOOL:
        return 1;
    default:
        // 不可用的 dtype（含 `XM_DTYPE_INVALID`）⇒ 宽度未知 ⇒ 入口判坏参数。
        return 0;
    }
}

/// 元素总数（带负值与溢出检测）
/// @note ndim == 0 表示标量 ⇒ 元素总数为 1（与 NumPy 的 0 维数组同形）。
inline bool ComputeElementCount(const int64_t* dims, int32_t ndim, int64_t* out)
{
    int64_t n = 1;
    for (int32_t i = 0; i < ndim; ++i) {
        const int64_t d = dims[i];
        if (d < 0) {
            return false;
        }
        if ((d != 0) && (n > (INT64_MAX / d))) {
            return false;                       // 尺寸乘积溢出（21 篇 §8.1）
        }
        n *= d;
    }
    *out = n;
    return true;
}

/// 填出行主序的步长（以元素计）
/// @note 行主序约定：`strides[ndim-1] = 1`，`strides[k] = dims[k+1] * strides[k+1]`。
inline void FillRowMajorStrides(XmArrayView* view)
{
    int64_t stride = 1;
    for (int32_t i = view->ndim - 1; i >= 0; --i) {
        view->strides[i] = stride;
        stride *= view->dims[i];
    }
}

/// 是否 C 连续（行主序且无空隙）
/// @note 长度为 1 的维**不约束**步长（它在任何地址计算里都不产生位移）。
inline bool IsContiguous(const XmArrayView* view)
{    int64_t expected = 1;
    for (int32_t d = view->ndim - 1; d >= 0; --d) {
        if (view->dims[d] <= 1) {
            continue;
        }
        if (view->strides[d] != expected) {
            return false;
        }
        expected *= view->dims[d];
    }
    return true;
}

/// 宿主是否小端
inline bool HostIsLittleEndian()
{
    return (std::endian::native == std::endian::little);
}

/// 小端写入 u16
inline void StoreU16Le(uint8_t* p, uint16_t v)
{
    p[0] = static_cast<uint8_t>(v & 0xFFu);
    p[1] = static_cast<uint8_t>((v >> 8) & 0xFFu);
}

/// 小端读出 u16
inline uint16_t LoadU16Le(const uint8_t* p)
{
    const uint16_t b0 = static_cast<uint16_t>(p[0]);
    const uint16_t b1 = static_cast<uint16_t>(p[1]);
    return static_cast<uint16_t>(b0 | static_cast<uint16_t>(b1 << 8));
}

/// 小端写入 u32
inline void StoreU32Le(uint8_t* p, uint32_t v)
{
    p[0] = static_cast<uint8_t>(v & 0xFFu);
    p[1] = static_cast<uint8_t>((v >> 8) & 0xFFu);
    p[2] = static_cast<uint8_t>((v >> 16) & 0xFFu);
    p[3] = static_cast<uint8_t>((v >> 24) & 0xFFu);
}

/// 小端读出 u32
inline uint32_t LoadU32Le(const uint8_t* p)
{
    const uint32_t b0 = static_cast<uint32_t>(p[0]);
    const uint32_t b1 = static_cast<uint32_t>(p[1]);
    const uint32_t b2 = static_cast<uint32_t>(p[2]);
    const uint32_t b3 = static_cast<uint32_t>(p[3]);
    return b0 | (b1 << 8) | (b2 << 16) | (b3 << 24);
}

/// 小端写入 u64
inline void StoreU64Le(uint8_t* p, uint64_t v)
{
    for (int32_t i = 0; i < 8; ++i) {
        p[i] = static_cast<uint8_t>((v >> (8 * i)) & 0xFFu);
    }
}

/// 小端读出 u64
inline uint64_t LoadU64Le(const uint8_t* p)
{
    uint64_t v = 0U;
    for (int32_t i = 0; i < 8; ++i) {
        v |= (static_cast<uint64_t>(p[i]) << (8 * i));
    }
    return v;
}

/// 小端写入 i64
inline void StoreI64Le(uint8_t* p, int64_t v)
{
    StoreU64Le(p, static_cast<uint64_t>(v));
}

/// 小端读出 i64
inline int64_t LoadI64Le(const uint8_t* p)
{
    return static_cast<int64_t>(LoadU64Le(p));
}

/// 把一个元素的原始字节按**小端**写出（源为宿主序）
inline void StoreElemLe(uint8_t* dst, const uint8_t* src, int32_t width)
{
    if (HostIsLittleEndian()) {
        std::memcpy(dst, src, static_cast<size_t>(width));
        return;
    }
    for (int32_t i = 0; i < width; ++i) {
        dst[i] = src[width - 1 - i];
    }
}

/// 从**小端**字节读回一个元素的原始字节（转成宿主序）
inline void LoadElemHost(uint8_t* dst, const uint8_t* src, int32_t width)
{
    if (HostIsLittleEndian()) {
        std::memcpy(dst, src, static_cast<size_t>(width));
        return;
    }
    for (int32_t i = 0; i < width; ++i) {
        dst[i] = src[width - 1 - i];
    }
}

/// CRC-32（IEEE 802.3 多项式 0xEDB88320，反射式）
inline uint32_t Crc32(const uint8_t* data, size_t len)
{
    uint32_t crc = 0xFFFFFFFFu;
    for (size_t i = 0; i < len; ++i) {
        crc ^= static_cast<uint32_t>(data[i]);
        for (int32_t bit = 0; bit < 8; ++bit) {
            const uint32_t mask = static_cast<uint32_t>(0U - (crc & 1U));
            crc = (crc >> 1) ^ (0xEDB88320u & mask);
        }
    }
    return ~crc;
}

/// 缓冲引用计数 +1（供视图的 retain 回调接线）
inline void* BufferRetainTrampoline(void* owner)
{
    XmBuffer* buf = static_cast<XmBuffer*>(owner);
    if (buf == nullptr) {
        return nullptr;
    }
    buf->refCount += 1;
    return owner;
}

/// 缓冲引用计数 -1（供视图的 release 回调接线）
inline void BufferReleaseTrampoline(void* owner)
{
    XmBuffer* buf = static_cast<XmBuffer*>(owner);
    if (buf == nullptr) {
        return;
    }
    buf->refCount -= 1;
    if (buf->refCount <= 0) {
        XmMem_Free(buf->data);
        XmMem_Free(buf);
    }
}

/// 按行主序遍历视图的元素；回调收到元素的**字节偏移**
/// @note 遍历顺序固定为行优先、列序递增 ⇒ 归约顺序固定（03 篇 §6.2）。
template <typename Fn>
inline void ForEachElementOffset(const XmArrayView* view, Fn&& fn)
{
    int64_t count = 0;
    if (!ComputeElementCount(view->dims, view->ndim, &count)) {
        return;
    }
    const int32_t width = DTypeWidth(view->dtype);
    int32_t idx[XM_MAX_DIMS] = {0};
    int64_t off = 0;
    for (int64_t k = 0; k < count; ++k) {
        fn(off * static_cast<int64_t>(width));
        for (int32_t d = view->ndim - 1; d >= 0; --d) {
            ++idx[d];
            off += view->strides[d];
            if (idx[d] < view->dims[d]) {
                break;
            }
            off -= view->strides[d] * view->dims[d];
            idx[d] = 0;
        }
    }
}

} /* namespace platform */
} /* namespace xm */

#endif /* XMATH_PLATFORM_INTERNAL_PLATFORMINTERNAL_H */
