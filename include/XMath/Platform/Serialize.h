/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Serialize.h
 *  模块:   platform（L11 数值平台） / serialize（分块序列化格式）
 *  职责:   数值数组的版本化分块序列化：写出、读入与内容描述
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 位模式无损可承诺，数学量一致不可承诺**：浮点序列化"必然有损"只对
 *      "转成文本 / 低精度"成立；**原始位模式的无损往返是可以承诺的**（前提是
 *      dtype 显式、端序归一）⇒ 本层承诺"往返逐位保持"（含 NaN 载荷、−0.0 的
 *      符号位、次正规数），而**不承诺**"读回值等于用新库重算的值"（15 篇 §4.5）。
 *
 *      **R2 当前不承诺跨版本字节稳定（C-08 未裁定）**：格式有主 / 次版本号，
 *      未知区块按长度跳过，未知主版本被拒绝（`XM_UNSUPPORTED`）——但"同一份
 *      数据在两个库版本之间读出**逐字节相同**的文件"**不在承诺范围**：
 *      主 / 次版本的取舍、块的切分方式都可能在不通知调用方的情况下调整。
 *      **调用方不得把本格式当作长期归档格式**，也不得据此做跨版本的
 *      字节级 diff 断言。
 *
 *      **R3 端序归一为小端并带标记**：写入时所有整数与浮点位模式一律按小端
 *      落盘 ⇒ 跨端序可读；`endianMark` 恒为 0x01020304，读方据此确认自己
 *      读到的字节序符合预期。
 *
 *      **R4 每块带 CRC-32**：损坏的字节流必须被**检出**（返回 `XM_BAD_PARAM`）
 *      而不是"读出垃圾数据"——文件损坏 ≠ 版本不认识，两者的错误码不同
 *      （`XM_BAD_PARAM` vs `XM_UNSUPPORTED`，15 篇 §5）。
 *
 *      **R5 向前兼容靠"跳过未知区块"实现**：新版本只追加区块时不破坏旧读取方
 *      ⇒ 读取方必须**按 tag 扫描**已知区块，而不是按位置假定块序。
 *
 *      **字节流布局（冻结契约，全部小端）**：
 *          [0..3]   magic = "XMSR"
 *          [4..5]   formatMajor (u16)
 *          [6..7]   formatMinor (u16)
 *          [8..11]  endianMark (u32) = 0x01020304
 *          [12..15] chunkCount (u32)
 *          [16..]   chunk[0 .. chunkCount-1]
 *      每个区块：`tag (u32) | byteLen (u64) | payload (byteLen 字节) | crc32 (u32)`，
 *      其中 crc32 是对 **payload** 的 CRC-32（IEEE 多项式 0xEDB88320）。
 *      数组块的 payload 为 `dtype (u32) | ndim (u32) | dims[ndim] (i64) | 元素字节`。
 *------------------------------------------------------------------------------
 *  依赖:   core/status（XmStatus 与错误码）、platform/array（XmDType 与视图）
 *  导出:   XmSerializeHeader、XmSerializeDesc、XM_SERIALIZE_FORMAT_MAJOR、
 *          XM_SERIALIZE_FORMAT_MINOR、XM_SERIALIZE_ENDIAN_MARK、
 *          XM_SERIALIZE_TAG_META、XM_SERIALIZE_TAG_ARRAY、
 *          XmPlatform_SerializeDescribe、XmPlatform_SerializeWrite、
 *          XmPlatform_SerializeRead
 *  不变量: 写出的字节流以魔数 "XMSR" 开头且端序标记为 0x01020304；
 *          往返后 f32 / f64 的**位模式逐位相同**；损坏的字节流被判为
 *          XM_BAD_PARAM 而非读出垃圾；未知主版本判 XM_UNSUPPORTED
 *  线程:   immutable（全部为纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——分块序列化）
 *      2026-10-23  rev2  撤回 `XM_OOM` 承诺（公共头与实现不一致 ⇒ 公共面在说谎）：
 *                      `XmPlatform_SerializeWrite` 直接写调用方缓冲、整函数无任何
 *                      分配 ⇒ 可返回码集 = {XM_BAD_PARAM, XM_OK, XM_OVERFLOW}；
 *                      失败码集为 {XM_BAD_PARAM, XM_OVERFLOW} ⇒ 删掉该 `@retval`
 *                      行并订正 `@note`
 *============================================================================*/
#ifndef XMATH_PLATFORM_SERIALIZE_H
#define XMATH_PLATFORM_SERIALIZE_H

#include "XMath/Core/Status.h"
#include "XMath/Platform/Array.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 本格式的主版本（不兼容变更时递增） [STABLE]
#define XM_SERIALIZE_FORMAT_MAJOR 1
/// 本格式的次版本（兼容性新增时递增） [STABLE]
#define XM_SERIALIZE_FORMAT_MINOR 0
/// 端序标记（恒为 0x01020304） [STABLE]
#define XM_SERIALIZE_ENDIAN_MARK 0x01020304u
/// 元数据块（元素计数与标志位；可选，缺失不影响解码） [STABLE]
#define XM_SERIALIZE_TAG_META  0x4D455441u
/// 数组块（dtype / 维数 / 各维长度 / 原始元素字节） [STABLE]
#define XM_SERIALIZE_TAG_ARRAY 0x41525241u

/**
 * 序列化字节流的文件头（内存中的镜像）。[STABLE]
 * @note 调用方必须填 `structSize`；尾部 `reserved` 保证 `sizeof` 固定
 *       （22 篇 §2.1 布局稳定）。
 * @note **本结构体不是磁盘布局**：磁盘上的头是 16 字节
 *       `magic(4) | major(2) | minor(2) | endianMark(4) | chunkCount(4)`，
 *       `structSize` 只存在于内存镜像里。
 */
typedef struct XmSerializeHeader {
    uint32_t structSize;  ///< 调用方必须填 sizeof(XmSerializeHeader)
    uint16_t formatMajor; ///< 格式主版本；不兼容变更时递增
    uint16_t formatMinor; ///< 格式次版本；兼容性新增时递增
    uint32_t endianMark;  ///< 端序标记；恒为 0x01020304（写入时统一小端）
    uint32_t chunkCount;  ///< 区块数
    uint8_t  reserved[8]; ///< 保留；必须置 0
} XmSerializeHeader;

/**
 * 序列化内容描述（读入侧）。[STABLE]
 * @note 调用方必须填 `structSize`；尾部 `reserved` 保证 `sizeof` 固定
 *       （22 篇 §2.1 布局稳定）。
 */
typedef struct XmSerializeDesc {
    uint32_t structSize;          ///< 调用方必须填 sizeof(XmSerializeDesc)
    XmDType  dtype;               ///< 元素类型
    int32_t  ndim;                ///< 维数；0..XM_MAX_DIMS
    int64_t  dims[8];             ///< 各维长度（维度 = XM_MAX_DIMS；字面量见 Array.h 的 ABI 冻结说明）
    int64_t  payloadBytes;        ///< 解码后数组的字节数（元素数 × 元素宽度）
    uint8_t  reserved[16];        ///< 保留；必须置 0
} XmSerializeDesc;

/**
 * @brief 描述一段序列化字节流的内容（不拷贝数据）。[STABLE]
 * @param[in]  src      字节流首地址。
 * @param[in]  srcBytes 字节流长度。
 * @param[out] desc     内容描述（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src 为空；srcBytes 不足；魔数不匹配；块结构损坏；
 *         CRC 不符；未找到数组块。
 * @retval XM_UNSUPPORTED 主版本大于本库支持的版本（**不是** XM_BAD_PARAM：
 *         "版本不认识"与"文件损坏"是两件事，15 篇 §5）。
 * @note 未知区块被**跳过**（向前兼容）⇒ 只有数组块是必需的。
 * @note 本函数**不承诺**跨库版本的字节稳定性（C-08 未裁定）。
 * @see XmPlatform_SerializeRead()
 */
XmStatus XmPlatform_SerializeDescribe(const void* src, int64_t srcBytes, XmSerializeDesc* desc);

/**
 * @brief 把视图序列化成一段自描述字节流（**必然拷贝**）。[STABLE]
 * @param[in]  view     源视图（元素按行主序写出）。
 * @param[out] dst      目标缓冲（调用方所有）。
 * @param[in]  dstBytes 目标缓冲字节数；不足 ⇒ XM_OVERFLOW。
 * @param[out] needed  需求字节数（XM_OVERFLOW 时**必须**写；其余失败不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM view / needed 为空；视图非法。
 * @retval XM_OVERFLOW dstBytes 不足：*needed 写入需求字节数。
 * @note 写出的元素是**原始位模式**（小端归一）⇒ 往返逐位相同，含 NaN 载荷
 *       与 −0.0 的符号位。
 * @note 本函数**直接写调用方缓冲**、**不分配中间缓冲** ⇒ **失败码集只有
 *       `XM_BAD_PARAM` 与 `XM_OVERFLOW`**（**没有** `XM_OOM`：整条路径不经
 *       任何分配器）。
 * @note API 名含 `SerializeWrite` ⇒ 序列化是**必然拷贝**（15 篇 §4.2）。
 * @warning **当前不承诺跨版本字节稳定**（C-08 未裁定）：不得把本格式当作
 *          长期归档格式，也不得据此做跨版本的字节级 diff 断言。
 * @see XmPlatform_SerializeRead()
 */
XmStatus XmPlatform_SerializeWrite(const XmArrayView* view, void* dst, int64_t dstBytes,
                                    int64_t* needed);

/**
 * @brief 从一段序列化字节流读回数组（**必然拷贝**）。[STABLE]
 * @param[in]  src      字节流首地址。
 * @param[in]  srcBytes 字节流长度。
 * @param[out] dst      目标缓冲（调用方所有）；至少容纳 `desc->payloadBytes`。
 * @param[in]  dstBytes 目标缓冲字节数；不足 ⇒ XM_BAD_PARAM。
 * @param[out] desc     内容描述（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src / desc 为空；字节流损坏（魔数 / 结构 / CRC 不符）；
 *         dstBytes 不足；未找到数组块。
 * @retval XM_UNSUPPORTED 主版本大于本库支持的版本。
 * @note 建议先用 `XmPlatform_SerializeDescribe()` 取 `payloadBytes` 再分配缓冲。
 * @note 未知区块被跳过（向前兼容）；读出的是**位模式**，不是"重算的值"。
 * @see XmPlatform_SerializeDescribe()
 */
XmStatus XmPlatform_SerializeRead(const void* src, int64_t srcBytes, void* dst, int64_t dstBytes,
                                   XmSerializeDesc* desc);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_PLATFORM_SERIALIZE_H */
