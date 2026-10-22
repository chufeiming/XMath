/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestPlatformSerialize.cpp
 *  模块:   tests/Unit/Platform（L11 数值平台） / 序列化套件
 *  职责:   分块序列化的往返一致、版本判定、损坏检出与向前兼容断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **往返一致性按**位**断言，不是按数值**：序列化保存的是"这次算出来的
 *      这个值"的**位模式**（15 篇 §4.5 承诺 4）⇒ 断言必须覆盖 −0.0 的符号位、
 *      NaN 的载荷、次正规数这些"数值相等但位不同"的形态 ⇒ 用 `memcmp` 级断言。
 *
 *      **损坏与"版本不认识"必须可分**：CRC 不符 ⇒ `XM_BAD_PARAM`（文件损坏）；
 *      主版本更大 ⇒ `XM_UNSUPPORTED`（能力类）。把两者混成一个码，调用方就
 *      无法决定"重试"还是"换库版本"（15 篇 §5）。
 *
 *      **向前兼容用"改标签"验证**：把元数据块的 tag 改成未登记值 ⇒ 读取方必须
 *      **跳过**它并仍能读出数组块（承诺 2：未知区块跳过）。
 *
 *      ⚠ **本套件不断言跨库版本的字节稳定性**（C-08 未裁定）：那不是一个
 *      可以写成数值断言的承诺。本套件断言的是**机制**：版本号被写入并被读取方
 *      检查、未知主版本被拒绝、未知区块被跳过。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Platform/Serialize.h、XMath/Platform/Array.h
 *  导出:   XmTest_PlatformSerialize_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-22  rev2  填充真实断言（L11-T1：序列化往返 / 版本 / 损坏 / 兼容）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Platform/Array.h"
#include "XMath/Platform/Serialize.h"

#include <bit>
#include <cstdint>
#include <cstring>
#include <limits>

namespace {

/// 字节流布局的冻结偏移（见 Serialize.h 的盒式头）
constexpr int64_t kMagicOffset    = 0;
constexpr int64_t kMajorOffset    = 4;
constexpr int64_t kChunkCountOff  = 12;
constexpr int64_t kFirstChunkOff  = 16;
constexpr int64_t kChunkTagBytes  = 4;

/// 样本：含 −0.0、NaN 载荷、次正规数与 ±Inf 的 f64 数组
void FillSpecials(double* p)
{
    p[0] = 1.5;
    p[1] = -0.0;                                            // 符号位必须保留
    p[2] = std::bit_cast<double>(UINT64_C(0x7FF8000000000123));  // 带载荷的 NaN
    p[3] = std::bit_cast<double>(UINT64_C(1));             // 最小次正规数
    p[4] = std::numeric_limits<double>::infinity();
    p[5] = -std::numeric_limits<double>::infinity();
}

/// 描述结构体是否保持哨兵（验证"失败不写出参"）
bool DescUntouched(const XmSerializeDesc* desc)
{
    const uint8_t* raw = reinterpret_cast<const uint8_t*>(desc);
    for (size_t i = 0; i < sizeof(XmSerializeDesc); ++i) {
        if (raw[i] != 0x5AU) {
            return false;
        }
    }
    return true;
}

/// 置哨兵
void FillDescSentinel(XmSerializeDesc* desc)
{
    std::memset(desc, 0x5A, sizeof(XmSerializeDesc));
}

} /* namespace */

extern "C" int XmTest_PlatformSerialize_Run(void)
{
    xmt::Case c;

    /* ── f64 往返（逐位一致）────────────────────────────────────────────── */
    double source[6];
    FillSpecials(source);
    const int64_t dims[1] = {6};
    XmArrayView view{};
    c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F64, dims, 1, source, &view), XM_OK,
             "序列化：构造样本视图");

    uint8_t stream[512];
    int64_t needed = 0;
    c.Status(XmPlatform_SerializeWrite(&view, stream, static_cast<int64_t>(sizeof stream), &needed),
             XM_OK, "序列化：写出成功");
    c.Check(needed > 16, "序列化：写出的字节数大于文件头");
    c.Check(std::memcmp(stream, "XMSR", 4) == 0, "序列化：字节流以魔数 XMSR 开头");

    XmSerializeDesc desc{};
    c.Status(XmPlatform_SerializeDescribe(stream, needed, &desc), XM_OK, "序列化：内容描述成功");
    c.Check(desc.dtype == XM_DTYPE_F64, "序列化：描述的元素类型正确");
    c.Check(desc.ndim == 1 && desc.dims[0] == 6, "序列化：描述的形状正确");
    c.Check(desc.payloadBytes == 6 * 8, "序列化：描述的载荷字节数正确");

    uint8_t back[64];
    std::memset(back, 0x5A, sizeof back);
    XmSerializeDesc readDesc{};
    c.Status(XmPlatform_SerializeRead(stream, needed, back, static_cast<int64_t>(sizeof back),
                                       &readDesc),
             XM_OK, "序列化：读入成功");
    c.Check(std::memcmp(back, source, sizeof source) == 0,
            "序列化：f64 位模式逐位保持（含 −0.0 符号位 / NaN 载荷 / 次正规数）");
    c.Check(readDesc.dtype == XM_DTYPE_F64 && readDesc.ndim == 1 && readDesc.dims[0] == 6,
            "序列化：读入的描述与写出时一致");

    /* ── 两段式：容量不足 ⇒ XM_OVERFLOW 且写需求数 ─────────────────────── */
    {
        int64_t need2 = 0;
        const XmStatus st = XmPlatform_SerializeWrite(&view, stream, 8, &need2);
        c.Status(st, XM_OVERFLOW, "序列化：容量不足判溢出");
        c.Check(need2 == needed, "序列化：溢出时写入的需求字节数正确");
    }

    /* ── 读入侧负路径 ────────────────────────────────────────────────────── */
    {
        XmSerializeDesc bad{};
        FillDescSentinel(&bad);
        c.Status(XmPlatform_SerializeRead(stream, needed, back, 4, &bad), XM_BAD_PARAM,
                 "序列化：目标缓冲不足判坏参数");
        c.Check(DescUntouched(&bad), "序列化：读入失败时描述未被改写（失败不写出参）");

        FillDescSentinel(&bad);
        c.Status(XmPlatform_SerializeDescribe(nullptr, needed, &bad), XM_BAD_PARAM,
                 "序列化：空字节流判坏参数");
        c.Check(DescUntouched(&bad), "序列化：描述失败时结构体未被改写（失败不写出参）");

        uint8_t garbage[64];
        std::memset(garbage, 0x77, sizeof garbage);
        FillDescSentinel(&bad);
        c.Status(XmPlatform_SerializeDescribe(garbage, static_cast<int64_t>(sizeof garbage), &bad),
                 XM_BAD_PARAM, "序列化：魔数不匹配判坏参数");
        c.Check(DescUntouched(&bad), "序列化：魔数错误时描述未被改写");

        FillDescSentinel(&bad);
        c.Status(XmPlatform_SerializeDescribe(stream, 8, &bad), XM_BAD_PARAM,
                 "序列化：长度不足判坏参数");
        c.Check(DescUntouched(&bad), "序列化：长度不足时描述未被改写");
    }

    /* ── 损坏检出（CRC）──────────────────────────────────────────────────── */
    {
        uint8_t broken[512];
        std::memcpy(broken, stream, static_cast<size_t>(needed));
        broken[needed - 1] = static_cast<uint8_t>(broken[needed - 1] ^ 0xFFU);
        XmSerializeDesc bad{};
        FillDescSentinel(&bad);
        c.Status(XmPlatform_SerializeDescribe(broken, needed, &bad), XM_BAD_PARAM,
                 "序列化：被篡改的字节流判坏参数（CRC 检出）");
        c.Check(DescUntouched(&bad), "序列化：损坏时描述未被改写");
    }

    /* ── 未知主版本 ⇒ XM_UNSUPPORTED（不是坏参数）────────────────────────── */
    {
        uint8_t future[512];
        std::memcpy(future, stream, static_cast<size_t>(needed));
        future[kMajorOffset]     = 0xFFU;                  // 主版本 = 255
        future[kMajorOffset + 1] = 0xFFU;
        XmSerializeDesc bad{};
        FillDescSentinel(&bad);
        c.Status(XmPlatform_SerializeDescribe(future, needed, &bad), XM_UNSUPPORTED,
                 "序列化：未知主版本判不支持（与文件损坏可分）");
        c.Check(DescUntouched(&bad), "序列化：未知主版本时描述未被改写");
    }

    /* ── 向前兼容：未知区块被跳过 ───────────────────────────────────────── */
    {
        uint8_t future[512];
        std::memcpy(future, stream, static_cast<size_t>(needed));
        /* 把第一个区块（元数据块）的 tag 改成未登记值 ⇒ 读取方必须跳过它。 */
        future[kFirstChunkOff]     = 0xEFU;
        future[kFirstChunkOff + 1] = 0xBEU;
        future[kFirstChunkOff + 2] = 0xADU;
        future[kFirstChunkOff + 3] = 0xDEU;
        XmSerializeDesc bad{};
        c.Status(XmPlatform_SerializeDescribe(future, needed, &bad), XM_OK,
                 "序列化：含未知区块的字节流仍可读（向前兼容）");
        c.Check(bad.dtype == XM_DTYPE_F64 && bad.dims[0] == 6,
                "序列化：跳过未知区块后已知内容仍然正确");
        uint8_t back2[64];
        std::memset(back2, 0x5A, sizeof back2);
        c.Status(XmPlatform_SerializeRead(future, needed, back2, static_cast<int64_t>(sizeof back2),
                                           &bad),
                 XM_OK, "序列化：含未知区块的字节流仍可读出数组");
        c.Check(std::memcmp(back2, source, sizeof source) == 0,
                "序列化：跳过未知区块后数据逐位一致");
    }

    /* ── 区块数与标签的冻结契约 ─────────────────────────────────────────── */
    {
        const uint32_t chunkCount = static_cast<uint32_t>(stream[kChunkCountOff]) |
                                    (static_cast<uint32_t>(stream[kChunkCountOff + 1]) << 8) |
                                    (static_cast<uint32_t>(stream[kChunkCountOff + 2]) << 16) |
                                    (static_cast<uint32_t>(stream[kChunkCountOff + 3]) << 24);
        c.Check(chunkCount == 2U, "序列化：写出的区块数为 2（元数据 + 数组）");
        const uint32_t tag = static_cast<uint32_t>(stream[kFirstChunkOff]) |
                             (static_cast<uint32_t>(stream[kFirstChunkOff + 1]) << 8) |
                             (static_cast<uint32_t>(stream[kFirstChunkOff + 2]) << 16) |
                             (static_cast<uint32_t>(stream[kFirstChunkOff + 3]) << 24);
        c.Check(tag == XM_SERIALIZE_TAG_META, "序列化：首个区块是元数据块");
        c.Check(kChunkTagBytes == 4, "序列化：区块标签宽度固定为 4 字节（布局契约）");
    }

    /* ── f32 与二维数组的往返 ───────────────────────────────────────────── */
    {
        float f32[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
        const int64_t dims32[1] = {6};
        XmArrayView view32{};
        c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F32, dims32, 1, f32, &view32), XM_OK,
                 "序列化：构造 f32 样本视图");
        uint8_t stream32[256];
        int64_t need32 = 0;
        c.Status(XmPlatform_SerializeWrite(&view32, stream32, static_cast<int64_t>(sizeof stream32),
                                            &need32),
                 XM_OK, "序列化：f32 写出成功");
        uint8_t back32[32];
        std::memset(back32, 0x5A, sizeof back32);
        XmSerializeDesc desc32{};
        c.Status(XmPlatform_SerializeRead(stream32, need32, back32,
                                           static_cast<int64_t>(sizeof back32), &desc32),
                 XM_OK, "序列化：f32 读入成功");
        c.Check(std::memcmp(back32, f32, sizeof f32) == 0, "序列化：f32 位模式逐位保持");
        c.Check(desc32.dtype == XM_DTYPE_F32, "序列化：f32 描述的类型正确");

        double grid[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        const int64_t gridDims[2] = {2, 3};
        XmArrayView gridView{};
        c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F64, gridDims, 2, grid, &gridView), XM_OK,
                 "序列化：构造二维样本视图");
        uint8_t gridStream[256];
        int64_t gridNeed = 0;
        c.Status(XmPlatform_SerializeWrite(&gridView, gridStream,
                                            static_cast<int64_t>(sizeof gridStream), &gridNeed),
                 XM_OK, "序列化：二维数组写出成功");
        uint8_t gridBack[48];
        std::memset(gridBack, 0x5A, sizeof gridBack);
        XmSerializeDesc gridDesc{};
        c.Status(XmPlatform_SerializeRead(gridStream, gridNeed, gridBack,
                                           static_cast<int64_t>(sizeof gridBack), &gridDesc),
                 XM_OK, "序列化：二维数组读入成功");
        c.Check(std::memcmp(gridBack, grid, sizeof grid) == 0,
                "序列化：二维数组按行主序逐位保持");
        c.Check(gridDesc.ndim == 2 && gridDesc.dims[0] == 2 && gridDesc.dims[1] == 3,
                "序列化：二维数组的形状正确");
    }

    /* ── 空视图（元素数为 0）────────────────────────────────────────────── */
    {
        const int64_t emptyDims[1] = {0};
        XmArrayView emptyView{};
        c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F64, emptyDims, 1, nullptr, &emptyView), XM_OK,
                 "序列化：构造空视图");
        uint8_t emptyStream[128];
        int64_t emptyNeed = 0;
        c.Status(XmPlatform_SerializeWrite(&emptyView, emptyStream,
                                            static_cast<int64_t>(sizeof emptyStream), &emptyNeed),
                 XM_OK, "序列化：空视图写出成功");
        XmSerializeDesc emptyDesc{};
        c.Status(XmPlatform_SerializeDescribe(emptyStream, emptyNeed, &emptyDesc), XM_OK,
                 "序列化：空视图读入成功");
        c.Check(emptyDesc.payloadBytes == 0, "序列化：空视图的载荷字节数为 0");
    }

    return c.Report("PlatformSerialize");
}
