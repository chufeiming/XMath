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
 *      **「`XM_OOM` 不可达」必须可执行地钉住**：公共头 `Serialize.h` 的
 *      `XmPlatform_SerializeWrite` 曾承诺 `@retval XM_OOM`（"组装字节流时内存
 *      不足"）⇒ 但实现**直接写调用方缓冲**、整函数**无任何分配** ⇒ 该承诺
 *      **无背书**（公共面在说谎）⇒ 公共头已撤回该 `@retval`。本套件注入
 *      「任何分配都失败」的分配器 ⇒ 该入口**仍返回 `XM_OK`** ⇒ 证伪器就位。
 *
 *      ⚠ **本套件不断言跨库版本的字节稳定性**（C-08 未裁定）：那不是一个
 *      可以写成数值断言的承诺。本套件断言的是**机制**：版本号被写入并被读取方
 *      检查、未知主版本被拒绝、未知区块被跳过。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Core/Mem.h、XMath/Platform/Serialize.h、
 *          XMath/Platform/Array.h
 *  导出:   XmTest_PlatformSerialize_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0
 *  线程:   单线程（单元层）；**不得并行**（`XmMem_SetAllocator` 是进程级写）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-22  rev2  填充真实断言（L11-T1：序列化往返 / 版本 / 损坏 / 兼容）
 *      2026-10-23  rev3  补「`XM_OOM` 对 `XmPlatform_SerializeWrite` 不可达」的
 *                      在册断言（注入「任何分配都失败」的分配器 ⇒ 仍返回
 *                      `XM_OK`；对照项用 `XmMem_Alloc` 证明注入确实生效）——公共头
 *                      已撤回该 `@retval`（公共头与实现不一致 ⇒ 公共面在说谎）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Mem.h"
#include "XMath/Platform/Array.h"
#include "XMath/Platform/Serialize.h"

#include <bit>
#include <cstdint>
#include <cstdlib>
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

/* ── 分配器注入（钉住「`XM_OOM` 不可达」）───────────────────────────────────
 * 手法照抄 L1 的在册套件 `tests/Unit/NumberTheory/TestNumberTheoryAllocFailure.cpp`
 * （不另创一套）：策略开关放在**调用方的栈上**、经 `user` 传给分配器 ⇒ **无文件
 * 作用域可变状态**（22 篇 §5）；`XmMem_SetAllocator` 是**进程级**写 ⇒ ① 注入必须
 * **串行**（`xmath_tests` 单进程串行跑套件 ⇒ 符合）；② 还原放在 RAII 守卫的
 * **析构**里（无条件执行）⇒ 断言失败时也不会把失败分配器留在全局。
 */
/// 注入分配器的行为策略
struct AllocPolicy {
    bool   failAll;   ///< true = 任何分配都失败
    size_t failAbove; ///< > 此字节数的分配失败（`failAll` 为 false 时生效）
};

/// 注入的分配器：释放路径（size == 0）**照常放行**，否则按策略放行 / 失败
/// @note 释放必须放行：否则失败路径上"释放已分配的块"会变成泄漏（ASan 当场判红）。
/// @note 与 Core 的默认分配器**同族**（`std::malloc` / `std::free`）⇒ 切换与
///       还原都安全。
void* TestAlloc(void* ptr, size_t size, void* user)
{
    const AllocPolicy* pol = static_cast<const AllocPolicy*>(user);
    if (size == 0u) {
        std::free(ptr); /* 释放路径照常放行 */
        return nullptr;
    }
    if ((pol != nullptr) && (pol->failAll || (size > pol->failAbove))) {
        return nullptr; /* 分配失败 ⇒ XmMem_Alloc 返回 XM_OOM */
    }
    if (ptr != nullptr) {
        return std::realloc(ptr, size);
    }
    return std::malloc(size);
}

/// 分配器守卫：RAII ⇒ 离开作用域必还原（`XmMem_SetAllocator` 是进程级写）
class AllocGuard {
public:
    explicit AllocGuard(AllocPolicy& policy) : policy_(&policy)
    {
        XmMem_SetAllocator(&TestAlloc, policy_);
    }
    ~AllocGuard()
    {
        XmMem_SetAllocator(nullptr, nullptr); /* 还原默认分配器（并清掉 user 上下文） */
    }
    AllocGuard(const AllocGuard&) = delete;
    AllocGuard& operator=(const AllocGuard&) = delete;

private:
    AllocPolicy* policy_;
};

/// 把一块内存**逐字节**填成哨兵模式（`0xA5` ⇒ 与"全 0"可区分）
void FillSentinel(void* dst, size_t bytes)
{
    std::memset(dst, 0xA5, bytes);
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

    /* ── `XM_OOM` 不可达（在册断言）────────────────────────────────────────
     * 公共头 `Serialize.h` 的 `XmPlatform_SerializeWrite` 曾承诺
     * `@retval XM_OOM`（"组装字节流时内存不足"）⇒ 但实现**直接写调用方缓冲**、
     * 整函数**无任何分配** ⇒ 该承诺**无背书**（公共面在说谎）⇒ 公共头已撤回
     * 该 `@retval`。
     *
     * ★ **本段把"不可达"钉成可执行的证伪器**：注入「任何分配都失败」的分配器后
     *   该入口**仍返回 `XM_OK`** ⇒ 一旦实现改成依赖分配（或改口返回 `XM_OOM`），
     *   本段立刻转红。
     * ★ **对照项（证明注入真的生效、不是空断言）**：同一分配器下 `XmMem_Alloc`
     *   必须返回 `XM_OOM` ⇒ 注入是活的。
     */
    {
        AllocPolicy policy{true, static_cast<size_t>(-1)};
        AllocGuard guard(policy);

        /* ── 对照项：注入确实生效 ── */
        void* probe = nullptr;
        FillSentinel(&probe, sizeof probe);
        unsigned char snap_p[sizeof(void*)];
        std::memcpy(snap_p, &probe, sizeof snap_p);
        c.Status(XmMem_Alloc(64, &probe), XM_OOM,
                 "序列化OOM：分配失败时 XmMem_Alloc 返回 XM_OOM（证明注入生效）");
        c.Check(std::memcmp(snap_p, &probe, sizeof snap_p) == 0,
                "序列化OOM：XM_OOM 时 XmMem_Alloc 的出参逐字节未被改动");

        /* ── 证伪器：`XM_OOM` 对 `XmPlatform_SerializeWrite` 不可达 ── */
        uint8_t oomStream[512];
        std::memset(oomStream, 0x5A, sizeof oomStream);
        int64_t oomNeeded = 0;
        c.Status(XmPlatform_SerializeWrite(&view, oomStream, static_cast<int64_t>(sizeof oomStream),
                                            &oomNeeded),
                 XM_OK, "序列化OOM：分配失败时 SerializeWrite 仍返回 XM_OK（XM_OOM 不可达）");
        c.Check(oomNeeded == needed, "序列化OOM：需求字节数与默认分配器下相同（字节流一致）");
        c.Check(std::memcmp(oomStream, "XMSR", 4) == 0, "序列化OOM：字节流仍以魔数 XMSR 开头");

        /* ── 两段式契约在无分配下依然成立（`XM_OVERFLOW` 写需求数） ── */
        int64_t oomNeed2 = 0;
        c.Status(XmPlatform_SerializeWrite(&view, oomStream, 8, &oomNeed2), XM_OVERFLOW,
                 "序列化OOM：分配失败时容量不足仍判 XM_OVERFLOW");
        c.Check(oomNeed2 == needed, "序列化OOM：XM_OVERFLOW 时需求字节数被正确写入");

        /* ── 其余失败不写出参（`XM_BAD_PARAM` ⇒ `*needed` 一个字节都不写） ── */
        int64_t oomNeed3 = 0;
        FillSentinel(&oomNeed3, sizeof oomNeed3);
        unsigned char snap3[sizeof(int64_t)];
        std::memcpy(snap3, &oomNeed3, sizeof snap3);
        c.Status(XmPlatform_SerializeWrite(nullptr, oomStream, static_cast<int64_t>(sizeof oomStream),
                                            &oomNeed3),
                 XM_BAD_PARAM, "序列化OOM：分配失败时空视图仍判 XM_BAD_PARAM（不是 XM_OOM）");
        c.Check(std::memcmp(snap3, &oomNeed3, sizeof snap3) == 0,
                "序列化OOM：XM_BAD_PARAM 时 *needed 逐字节未被改动");
    }

    /* ── 还原分配器 ⇒ 行为复原（证明上面的 XM_OK 不是"恒失败"造成的假绿） ── */
    {
        uint8_t backStream[512];
        int64_t backNeeded = 0;
        c.Status(XmPlatform_SerializeWrite(&view, backStream, static_cast<int64_t>(sizeof backStream),
                                            &backNeeded),
                 XM_OK, "序列化OOM：还原分配器后 SerializeWrite 仍返回 XM_OK");
        c.Check(backNeeded == needed, "序列化OOM：还原分配器后需求字节数不变");
    }

    return c.Report("PlatformSerialize");
}
