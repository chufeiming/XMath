/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Serialize.cpp
 *  模块:   platform（L11 数值平台） / serialize（分块序列化格式）
 *  职责:   数值数组的版本化分块序列化：写出、读入与内容描述
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 字节流布局是**冻结的契约**，写与读共用同一组偏移常量**：
 *      `magic(4) | major(2) | minor(2) | endianMark(4) | chunkCount(4)` 之后是
 *      若干 `tag(4) | byteLen(8) | payload | crc32(4)` 的区块。写读两侧各写
 *      一份偏移量，就会出现"写的是 A、读的是 B"这类静默错位 ⇒ 偏移只在这里
 *      出现一次。
 *
 *      **R2 读方按 tag 扫描区块，而不是按位置假定块序**：未知区块被跳过
 *      （向前兼容，15 篇 §4.5 承诺 2）⇒ 新版本只追加区块时不破坏旧读取方。
 *
 *      **R3 损坏必须被检出**：每块带 CRC-32；不符即 `XM_BAD_PARAM`（文件损坏
 *      ≠ 版本不认识，后者是 `XM_UNSUPPORTED`）。
 *
 *      **R4 元素按原始位模式搬运**：f32 / f64 的 NaN 载荷、−0.0 的符号位、
 *      次正规数都逐位保持 ⇒ 往返可断言"逐位相同"（15 篇 §4.5 承诺 4）。
 *
 *      **R5 不承诺跨版本字节稳定**（C-08 未裁定）：主 / 次版本的取舍与块的
 *      切分方式都可能在不通知调用方的情况下调整 ⇒ 本格式**不是**长期归档格式。
 *------------------------------------------------------------------------------
 *  依赖:   platform/serialize（公共面）、platform/internal（层内基元）
 *  导出:   XmPlatform_SerializeDescribe、XmPlatform_SerializeWrite、
 *          XmPlatform_SerializeRead
 *  不变量: 写出的字节流以 "XMSR" 开头、端序标记为 0x01020304；往返后元素位
 *          模式逐位相同；损坏判 XM_BAD_PARAM；未知主版本判 XM_UNSUPPORTED
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——分块序列化）
 *============================================================================*/
#include "XMath/Platform/Serialize.h"

#include "Internal/PlatformInternal.h"

namespace {

/// 文件头字节数（magic + major + minor + endianMark + chunkCount）
constexpr int64_t kHeaderBytes = 16;
/// 区块头字节数（tag + byteLen）
constexpr int64_t kChunkHeadBytes = 12;
/// 区块尾字节数（crc32）
constexpr int64_t kChunkCrcBytes = 4;
/// 元数据块载荷字节数（flags + elementCount）
constexpr int64_t kMetaPayloadBytes = 12;

/// 一个区块的定位信息
struct ChunkSpan {
    uint32_t    tag;     ///< 区块标签
    const uint8_t* payload; ///< 区块载荷首地址
    int64_t     len;     ///< 区块载荷字节数
};

/// 遍历回调：返回 true 表示提前结束遍历
using ChunkVisitor = bool (*)(const ChunkSpan& span, void* ctx);

/// 从字节流里定位到的数组块信息
struct ArrayChunkInfo {
    bool        found       = false;   ///< 是否找到数组块
    bool        corrupt     = false;   ///< 数组块结构是否损坏
    XmDType     dtype       = XM_DTYPE_F64;
    int32_t     ndim        = 0;
    int64_t     dims[XM_MAX_DIMS] = {0};
    int64_t     payloadBytes = 0;      ///< 元素字节数
    const uint8_t* data     = nullptr; ///< 元素字节首地址（小端）
};

/// 遍历区块（校验边界与 CRC；未知标签由调用方决定是否跳过）
XmStatus WalkChunks(const uint8_t* src, int64_t srcBytes, uint32_t chunkCount, ChunkVisitor visitor,
                    void* ctx)
{
    int64_t off = kHeaderBytes;
    for (uint32_t i = 0; i < chunkCount; ++i) {
        if ((srcBytes - off) < (kChunkHeadBytes + kChunkCrcBytes)) {
            return XM_BAD_PARAM;                    // 区块头不完整
        }
        const uint32_t tag = xm::platform::LoadU32Le(src + off);
        const uint64_t len = xm::platform::LoadU64Le(src + off + 4);
        const int64_t payloadOff = off + kChunkHeadBytes;
        const int64_t remaining  = srcBytes - payloadOff;
        if (remaining < kChunkCrcBytes) {
            return XM_BAD_PARAM;                    // 缺 CRC
        }
        if (len > static_cast<uint64_t>(remaining - kChunkCrcBytes)) {
            return XM_BAD_PARAM;                    // 载荷越界
        }
        const uint8_t* payload = src + payloadOff;
        const int64_t   payLen  = static_cast<int64_t>(len);
        const uint32_t  crc     = xm::platform::LoadU32Le(src + payloadOff + payLen);
        if (xm::platform::Crc32(payload, static_cast<size_t>(payLen)) != crc) {
            return XM_BAD_PARAM;                    // CRC 不符 ⇒ 字节流损坏
        }
        const ChunkSpan span{tag, payload, payLen};
        if (visitor(span, ctx)) {
            return XM_OK;
        }
        off = payloadOff + payLen + kChunkCrcBytes;
    }
    return XM_OK;
}

/// 数组块的解析回调（只认数组块；其它标签跳过）
bool VisitArrayChunk(const ChunkSpan& span, void* ctx)
{
    ArrayChunkInfo* info = static_cast<ArrayChunkInfo*>(ctx);
    if (span.tag != XM_SERIALIZE_TAG_ARRAY) {
        return false;                               // 未知 / 非数组块：跳过（向前兼容）
    }
    if (span.len < 8) {
        info->corrupt = true;
        return true;
    }
    const uint8_t* p    = span.payload;
    const uint32_t dtypeRaw = xm::platform::LoadU32Le(p);
    const uint32_t ndimRaw  = xm::platform::LoadU32Le(p + 4);
    if (dtypeRaw > static_cast<uint32_t>(XM_DTYPE_BOOL)) {
        info->corrupt = true;
        return true;
    }
    if (ndimRaw > static_cast<uint32_t>(XM_MAX_DIMS)) {
        info->corrupt = true;
        return true;
    }
    const int64_t dimBytes = static_cast<int64_t>(ndimRaw) * 8;
    if (span.len < (8 + dimBytes)) {
        info->corrupt = true;
        return true;
    }
    int64_t count = 1;                              // ndim == 0 时为标量（1 个元素）
    info->dtype = static_cast<XmDType>(dtypeRaw);
    info->ndim  = static_cast<int32_t>(ndimRaw);
    for (uint32_t i = 0; i < ndimRaw; ++i) {
        const int64_t d = xm::platform::LoadI64Le(p + 8 + static_cast<int64_t>(i) * 8);
        if (d < 0) {
            info->corrupt = true;
            return true;
        }
        info->dims[i] = d;
        if ((d != 0) && (count > (INT64_MAX / d))) {
            info->corrupt = true;
            return true;
        }
        count *= d;
    }
    const int64_t width = static_cast<int64_t>(xm::platform::DTypeWidth(info->dtype));
    const int64_t dataBytes = span.len - 8 - dimBytes;
    if ((count > 0) && (count > (INT64_MAX / width))) {
        info->corrupt = true;
        return true;
    }
    if ((count * width) != dataBytes) {
        info->corrupt = true;                       // 维数与元素字节数不自洽 ⇒ 损坏
        return true;
    }
    info->payloadBytes = dataBytes;
    info->data         = p + 8 + dimBytes;
    info->found        = true;
    return true;
}

/// 解析字节流的文件头（魔数、版本、块数）
XmStatus ParseHeader(const void* src, int64_t srcBytes, uint32_t* chunkCount)
{
    if (src == nullptr) {
        return XM_BAD_PARAM;
    }
    if (srcBytes < kHeaderBytes) {
        return XM_BAD_PARAM;
    }
    const uint8_t* p = static_cast<const uint8_t*>(src);
    if ((p[0] != 0x58U) || (p[1] != 0x4DU) || (p[2] != 0x53U) || (p[3] != 0x52U)) {
        return XM_BAD_PARAM;                        // 魔数不匹配
    }
    const uint16_t major = xm::platform::LoadU16Le(p + 4);
    if (major > static_cast<uint16_t>(XM_SERIALIZE_FORMAT_MAJOR)) {
        return XM_UNSUPPORTED;                     // 未知主版本（能力类，不是坏参数）
    }
    *chunkCount = xm::platform::LoadU32Le(p + 12);
    return XM_OK;
}

/// 解析字节流并定位数组块
XmStatus ParseStream(const void* src, int64_t srcBytes, ArrayChunkInfo* info)
{
    uint32_t chunkCount = 0;
    const XmStatus st = ParseHeader(src, srcBytes, &chunkCount);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const XmStatus walk = WalkChunks(static_cast<const uint8_t*>(src), srcBytes, chunkCount,
                                     &VisitArrayChunk, info);
    if (!XM_SUCCEEDED(walk)) {
        return walk;
    }
    if (info->corrupt) {
        return XM_BAD_PARAM;
    }
    return XM_OK;
}

} /* namespace */

extern "C" XmStatus XmPlatform_SerializeDescribe(const void* src, int64_t srcBytes,
                                                   XmSerializeDesc* desc)
{
    if (desc == nullptr) {
        return XM_BAD_PARAM;
    }
    ArrayChunkInfo info{};
    const XmStatus st = ParseStream(src, srcBytes, &info);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (!info.found) {
        return XM_BAD_PARAM;                        // 未找到数组块
    }
    XmSerializeDesc out{};
    out.structSize  = static_cast<uint32_t>(sizeof(XmSerializeDesc));
    out.dtype       = info.dtype;
    out.ndim        = info.ndim;
    for (int32_t i = 0; i < info.ndim; ++i) {
        out.dims[i] = info.dims[i];
    }
    out.payloadBytes = info.payloadBytes;
    *desc = out;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_SerializeWrite(const XmArrayView* view, void* dst, int64_t dstBytes,
                                                int64_t* needed)
{
    if ((view == nullptr) || (needed == nullptr)) {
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
    if ((count > 0) && (count > (INT64_MAX / width))) {
        return XM_BAD_PARAM;
    }
    const int64_t payloadBytes = count * width;
    const int64_t dimBytes     = static_cast<int64_t>(view->ndim) * 8;
    const int64_t arrayPayload = 8 + dimBytes + payloadBytes;
    const int64_t total = kHeaderBytes + (kChunkHeadBytes + kMetaPayloadBytes + kChunkCrcBytes) +
                          (kChunkHeadBytes + arrayPayload + kChunkCrcBytes);
    if (dstBytes < total) {
        *needed = total;                            // 两段式：写需求数（22 篇 §3.1）
        return XM_OVERFLOW;
    }
    if (dst == nullptr) {
        return XM_BAD_PARAM;
    }

    uint8_t* out = static_cast<uint8_t*>(dst);
    out[0] = 0x58U;                                 // "XMSR"
    out[1] = 0x4DU;
    out[2] = 0x53U;
    out[3] = 0x52U;
    xm::platform::StoreU16Le(out + 4, static_cast<uint16_t>(XM_SERIALIZE_FORMAT_MAJOR));
    xm::platform::StoreU16Le(out + 6, static_cast<uint16_t>(XM_SERIALIZE_FORMAT_MINOR));
    xm::platform::StoreU32Le(out + 8, XM_SERIALIZE_ENDIAN_MARK);
    xm::platform::StoreU32Le(out + 12, 2U);         // 区块数（元数据 + 数组）

    int64_t off = kHeaderBytes;
    // ── 元数据块：flags + elementCount ──────────────────────────────────
    xm::platform::StoreU32Le(out + off, XM_SERIALIZE_TAG_META);
    xm::platform::StoreU64Le(out + off + 4, static_cast<uint64_t>(kMetaPayloadBytes));
    uint8_t* meta = out + off + kChunkHeadBytes;
    xm::platform::StoreU32Le(meta, 0U);
    xm::platform::StoreU64Le(meta + 4, static_cast<uint64_t>(count));
    xm::platform::StoreU32Le(meta + kMetaPayloadBytes,
                              xm::platform::Crc32(meta, static_cast<size_t>(kMetaPayloadBytes)));
    off += kChunkHeadBytes + kMetaPayloadBytes + kChunkCrcBytes;

    // ── 数组块：dtype + ndim + dims + 元素字节（行主序逻辑顺序）──────────
    xm::platform::StoreU32Le(out + off, XM_SERIALIZE_TAG_ARRAY);
    xm::platform::StoreU64Le(out + off + 4, static_cast<uint64_t>(arrayPayload));
    uint8_t* arr = out + off + kChunkHeadBytes;
    xm::platform::StoreU32Le(arr, static_cast<uint32_t>(view->dtype));
    xm::platform::StoreU32Le(arr + 4, static_cast<uint32_t>(view->ndim));
    int64_t payloadOff = 8;
    for (int32_t i = 0; i < view->ndim; ++i) {
        xm::platform::StoreI64Le(arr + payloadOff, view->dims[i]);
        payloadOff += 8;
    }
    const uint8_t* base = static_cast<const uint8_t*>(view->data);
    const int32_t elemWidth = xm::platform::DTypeWidth(view->dtype);
    int64_t dstOffset = 0;
    xm::platform::ForEachElementOffset(view, [&](int64_t srcOff) {
        xm::platform::StoreElemLe(arr + payloadOff + dstOffset, base + srcOff, elemWidth);
        dstOffset += static_cast<int64_t>(elemWidth);
    });
    xm::platform::StoreU32Le(arr + arrayPayload, xm::platform::Crc32(arr, static_cast<size_t>(arrayPayload)));
    off += kChunkHeadBytes + arrayPayload + kChunkCrcBytes;

    *needed = off;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_SerializeRead(const void* src, int64_t srcBytes, void* dst,
                                               int64_t dstBytes, XmSerializeDesc* desc)
{
    if (desc == nullptr) {
        return XM_BAD_PARAM;
    }
    ArrayChunkInfo info{};
    const XmStatus st = ParseStream(src, srcBytes, &info);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (!info.found) {
        return XM_BAD_PARAM;                        // 未找到数组块
    }
    if (dstBytes < info.payloadBytes) {
        return XM_BAD_PARAM;
    }
    if ((info.payloadBytes > 0) && (dst == nullptr)) {
        return XM_BAD_PARAM;
    }

    const int32_t width = xm::platform::DTypeWidth(info.dtype);
    uint8_t*       out  = static_cast<uint8_t*>(dst);
    int64_t        off  = 0;
    while (off < info.payloadBytes) {
        xm::platform::LoadElemHost(out + off, info.data + off, width);
        off += static_cast<int64_t>(width);
    }

    XmSerializeDesc out_desc{};
    out_desc.structSize   = static_cast<uint32_t>(sizeof(XmSerializeDesc));
    out_desc.dtype        = info.dtype;
    out_desc.ndim         = info.ndim;
    for (int32_t i = 0; i < info.ndim; ++i) {
        out_desc.dims[i] = info.dims[i];
    }
    out_desc.payloadBytes = info.payloadBytes;
    *desc = out_desc;
    return XM_OK;
}
