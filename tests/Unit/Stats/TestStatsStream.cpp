/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestStatsStream.cpp
 *  模块:   tests/Unit/Stats（L8 流分离套件）
 *  职责:   advance / jump / long_jump 的等价性、步长常数与可复现性
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本套件验的是"契约"而不是"行为"**（12 篇 §6 锚点 5、6）：每条 kind 的
 *      `jump(n)` 必须与 `advance(n·步长)` **逐位等价**；`long_jump` 必须与
 *      `jump` 同源。步长是**实现常量**，断言的是"实现常量与公开说明一致"。
 *
 *      **xoshiro 的跳跃步长用两条独立路径对账**：`jump` 走**官方发布的跳多项式**
 *      （上游常量），`advance(2^k)` 走**由状态更新本身导出的 256 位 GF(2) 转移
 *      矩阵**（本层自算、无魔数）⇒ 两条路径给出同一状态 ⇒ 官方常量与本层实现
 *      互相验证（这是本套件最强的一条断言）。
 *
 *      **Philox 的直取性质**（锚点 6）：`advance(δ)` 后取到的字与"顺序推进 δ 步"
 *      后取到的字**逐位相同** ⇒ 计数器型生成器的核心性质。
 *
 *      **本轮补的三条（判据侧空洞）**：`XmStats_SeedSequenceGenerate` 与
 *      `XmStats_BitGenSeed` 此前**在测试里 0 次出现** ⇒ 12 篇 §6 锚点 7
 *      （"播种子流"）与 §2.2 的"spawnKey 是并行子流的唯一入口"**没有任何断言
 *      锚**（23 篇 §3 的五件套第 5 件）。本轮补：
 *      ① **同一子流种子 ⇒ 同一序列**（§4.9 的确定性承诺在"派生种子"这一层的
 *         落点）：同一个派生种子喂给 `XmStats_BitGenSeed` 两次 ⇒ 后续序列
 *         逐位相同；
 *      ② **不同 spawnKey / 不同子流序号 ⇒ 首 64 位不同**（1000 组，锚点 7
 *         前半段）：且与主流的首字**也不同**（"与主流统计独立"）；
 *      ③ **spawnKey 派生 ≠ `root_seed + worker_id`**（锚点 7 后半段）：把
 *         "根种子 + 工号"直接当熵播种得到的流，必须与 spawnKey 派生的子流
 *         **不同** ⇒ 证明"禁止 root+worker_id"这条纪律在本层**真的成立**。
 *
 *      **默认档是 PCG64DXSM**（12 篇 §4.1 硬纪律 2）：本套件断言枚举的**零值**
 *      就是 DXSM（⇒ 零初始化的发生器即默认档），且 `XmStats_GeneratorCreate`
 *      与 `XmStats_BitGenCreate` 在同一 kind 下给出**同一条序列**（两个入口
 *      不会各走各的播种口径）。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、stats/generator、stats/internal/xmi_bitgen（白盒）
 *  导出:   XmTest_StatsStream_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 流分离套件）
 *      2026-10-22  rev2  补 `XmStats_SeedSequenceGenerate` / `XmStats_BitGenSeed`
 *                        的断言锚（此前两者 0 次出现 ⇒ 12 篇 §6 锚点 7 无断言
 *                        落点）+ 默认档 = PCG64DXSM 的断言
 *      2026-10-22  rev3  修「派生子流数 < 比特发生器种类数 ⇒ `&child[k]` 越界」
 *                        （**ASan 实测：越界读 8 字节**）：数组长度 / 派生态数 /
 *                        循环上界三处共用 `kKindCount` + `static_assert` 编译期
 *                        兜底（见 26 篇 A-075）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Stats/Generator.h"

#include "Stats/Internal/XmI_BitGen.hpp"

#include <algorithm>
#include <cstdint>
#include <vector>

namespace {

/// 熵（固定 ⇒ 测试可复现）
const uint64_t kEntropy[2] = {UINT64_C(0xA5A5A5A5A5A5A5A5), UINT64_C(0x5A5A5A5A5A5A5A5A)};

/// 建一个已播种的比特发生器
bool MakeGen(XmStatsBitGenerator* bg, XmStatsBitGenKind kind)
{
    bg->structSize = static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
    bg->kind = 0U;
    for (int i = 0; i < 7; ++i) {
        bg->reserved[i] = 0U;
    }
    for (int i = 0; i < 8; ++i) {
        bg->state[i] = 0ULL;
    }
    for (int i = 0; i < 4; ++i) {
        bg->aux[i] = 0ULL;
    }
    return XmStats_BitGenCreate(bg, kind, kEntropy, 2U) == XM_OK;
}

/// 建一个**给定熵**的比特发生器（熵可与 kEntropy 不同 ⇒ 用于"两条流必须不同"的对照）
bool MakeGen2(XmStatsBitGenerator* bg, XmStatsBitGenKind kind, const uint64_t* entropy,
               uint32_t entropyLen)
{
    bg->structSize = static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
    bg->kind = 0U;
    for (int i = 0; i < 7; ++i) {
        bg->reserved[i] = 0U;
    }
    for (int i = 0; i < 8; ++i) {
        bg->state[i] = 0ULL;
    }
    for (int i = 0; i < 4; ++i) {
        bg->aux[i] = 0ULL;
    }
    return XmStats_BitGenCreate(bg, kind, entropy, entropyLen) == XM_OK;
}

/// 取 n 个 64 位字（失败即返回 false）
bool TakeWords(XmStatsBitGenerator* bg, std::vector<uint64_t>* out, int n)
{
    for (int i = 0; i < n; ++i) {
        uint64_t w = 0ULL;
        if (XmStats_BitGenNext64(bg, &w) != XM_OK) {
            return false;
        }
        out->push_back(w);
    }
    return true;
}

/// 两段序列是否逐位相同
bool SameWords(const std::vector<uint64_t>& a, const std::vector<uint64_t>& b)
{
    if (a.size() != b.size()) {
        return false;
    }
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i] != b[i]) {
            return false;
        }
    }
    return true;
}

/// 播种序列描述（结构体必须由调用方填 `structSize`）
XmStatsSeedSequence MakeSeq(const uint64_t* entropy, uint32_t entropyLen, const uint64_t* spawnKey,
                            uint32_t spawnKeyLen, uint32_t nChildren)
{
    XmStatsSeedSequence seq = {};
    seq.structSize  = static_cast<uint32_t>(sizeof(XmStatsSeedSequence));
    seq.nChildren   = nChildren;
    seq.entropy     = entropy;
    seq.entropyLen  = entropyLen;
    seq.spawnKey    = spawnKey;
    seq.spawnKeyLen = spawnKeyLen;
    for (int i = 0; i < 16; ++i) {
        seq.reserved[i] = 0U;
    }
    return seq;
}

/// 用一个派生种子建发生器（走 `XmStats_BitGenSeed` ⇒ 覆盖"重新播种"这条入口）
bool MakeSeeded(XmStatsBitGenerator* bg, XmStatsBitGenKind kind, const uint64_t* seed, uint32_t seedLen)
{
    bg->structSize = static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
    bg->kind = 0U;
    for (int i = 0; i < 7; ++i) {
        bg->reserved[i] = 0U;
    }
    for (int i = 0; i < 8; ++i) {
        bg->state[i] = 0ULL;
    }
    for (int i = 0; i < 4; ++i) {
        bg->aux[i] = 0ULL;
    }
    if (XmStats_BitGenCreate(bg, kind, nullptr, 0U) != XM_OK) {
        return false;
    }
    return XmStats_BitGenSeed(bg, seed, seedLen) == XM_OK;
}

} /* namespace */

namespace {

/* ── 播种序列与流分离（12 篇 §2.2 / §4.3 / §6 锚点 7）───────────────────── */
void RunSeedSequence(xmt::Case& c)
{
    const uint64_t kRoot[1] = {UINT64_C(0x0F1E2D3C4B5A6978)};
    const uint64_t kKey[1]  = {UINT64_C(0x0000000000000007)};

    /* ① 同一 (熵, spawnKey) 两次派生 ⇒ 同一批种子（逐位相同） */
    {
        const XmStatsSeedSequence seq = MakeSeq(kRoot, 1U, kKey, 1U, 4U);
        uint64_t a[4] = {0ULL, 0ULL, 0ULL, 0ULL};
        uint64_t b[4] = {0ULL, 0ULL, 0ULL, 0ULL};
        c.Status(XmStats_SeedSequenceGenerate(&seq, a, 4U), XM_OK, "播种：派生子流种子");
        c.Status(XmStats_SeedSequenceGenerate(&seq, b, 4U), XM_OK, "播种：再派生子流种子");
        bool same = true;
        for (int i = 0; i < 4; ++i) {
            if (a[i] != b[i]) {
                same = false;
            }
        }
        c.Check(same, "播种：同一 (熵, spawnKey) 两次派生 ⇒ 子流种子逐位相同");
    }

    /* ② 同一子流种子 ⇒ 同一序列（§4.9 的确定性承诺在"派生种子"层的落点） */
    {
        /* ⚠ 派生子流数**必须**等于比特发生器种类数：循环按 kind 逐个取 `&child[k]`，
         *   少一个就取到数组尾后 ⇒ **ASan 实测：越界读 8 字节**（2026-10-22，
         *   见 26 篇 A-075）⇒ 数组长度 / 派生态数 / 循环上界**三处共用同一常量**
         *   ⇒ 结构上不可能再漂移；`static_assert` 兜住"枚举将来加了新种类"这一种
         *   漂移（**编译期失败**，而不是运行期越界）。 */
        constexpr uint32_t kKindCount = 5U;
        static_assert(static_cast<uint32_t>(XM_BITGEN_SPLITMIX64) + 1U == kKindCount,
                      "比特发生器种类数变了 ⇒ 必须同步 kKindCount（否则 &child[k] 会越界）");
        const XmStatsSeedSequence seq = MakeSeq(kRoot, 1U, kKey, 1U, kKindCount);
        uint64_t child[kKindCount] = {};
        c.Status(XmStats_SeedSequenceGenerate(&seq, child, kKindCount), XM_OK, "播种：派生子流种子");
        for (uint32_t k = 0U; k < kKindCount; ++k) {
            const XmStatsBitGenKind kind = static_cast<XmStatsBitGenKind>(k);
            XmStatsBitGenerator a{};
            XmStatsBitGenerator b{};
            c.Check(MakeSeeded(&a, kind, &child[k], 1U), "播种：用子流种子建发生器 A");
            c.Check(MakeSeeded(&b, kind, &child[k], 1U), "播种：用子流种子建发生器 B");
            std::vector<uint64_t> wa;
            std::vector<uint64_t> wb;
            c.Check(TakeWords(&a, &wa, 32), "播种：子流 A 取字");
            c.Check(TakeWords(&b, &wb, 32), "播种：子流 B 取字");
            c.Check(SameWords(wa, wb), "播种：同一子流种子 ⇒ 同一序列（逐位相同）");
        }
    }

    /* ③ 不同 spawnKey / 不同子流序号 ⇒ 首 64 位互不相同（锚点 7 前半段，1000 组） */
    {
        std::vector<uint64_t> firsts;
        firsts.reserve(1000U);
        for (uint64_t w = 0ULL; w < 1000ULL; ++w) {
            const uint64_t key[1] = {w};
            const XmStatsSeedSequence seq = MakeSeq(kRoot, 1U, key, 1U, 1U);
            uint64_t child[1] = {0ULL};
            if (XmStats_SeedSequenceGenerate(&seq, child, 1U) != XM_OK) {
                continue;
            }
            XmStatsBitGenerator g{};
            if (!MakeSeeded(&g, XM_BITGEN_PCG64DXSM, child, 1U)) {
                continue;
            }
            uint64_t w0 = 0ULL;
            if (XmStats_BitGenNext64(&g, &w0) != XM_OK) {
                continue;
            }
            firsts.push_back(w0);
        }
        std::vector<uint64_t> sorted = firsts;
        std::sort(sorted.begin(), sorted.end());
        bool distinct = (sorted.size() == 1000U);
        for (size_t i = 1; (i < sorted.size()) && distinct; ++i) {
            if (sorted[i] == sorted[i - 1U]) {
                distinct = false;
            }
        }
        c.Check(distinct, "播种：1000 组不同 spawnKey 派生的子流首 64 位互不相同（锚点 7）");
    }

    /* ④ 不同子流序号（同一条 spawnKey 下）⇒ 首 64 位互不相同 */
    {
        const XmStatsSeedSequence seq = MakeSeq(kRoot, 1U, kKey, 1U, 16U);
        uint64_t child[16] = {0ULL};
        c.Status(XmStats_SeedSequenceGenerate(&seq, child, 16U), XM_OK, "播种：派生 16 条子流");
        std::vector<uint64_t> firsts;
        for (int i = 0; i < 16; ++i) {
            XmStatsBitGenerator g{};
            if (!MakeSeeded(&g, XM_BITGEN_PCG64DXSM, &child[i], 1U)) {
                continue;
            }
            uint64_t w0 = 0ULL;
            if (XmStats_BitGenNext64(&g, &w0) != XM_OK) {
                continue;
            }
            firsts.push_back(w0);
        }
        std::vector<uint64_t> sorted = firsts;
        std::sort(sorted.begin(), sorted.end());
        bool distinct = (sorted.size() == 16U);
        for (size_t i = 1; (i < sorted.size()) && distinct; ++i) {
            if (sorted[i] == sorted[i - 1U]) {
                distinct = false;
            }
        }
        c.Check(distinct, "播种：同一 spawnKey 下 16 条子流的首 64 位互不相同");
    }

    /* ⑤ 子流与主流**统计独立**：主流首字 ≠ 任何一条子流的首字 */
    {
        const XmStatsSeedSequence seq = MakeSeq(kRoot, 1U, kKey, 1U, 16U);
        uint64_t child[16] = {0ULL};
        c.Status(XmStats_SeedSequenceGenerate(&seq, child, 16U), XM_OK, "播种：派生 16 条子流");
        XmStatsBitGenerator main{};
        c.Check(MakeGen(&main, XM_BITGEN_PCG64DXSM), "播种：建立主流发生器");
        uint64_t mainFirst = 0ULL;
        c.Check(XmStats_BitGenNext64(&main, &mainFirst) == XM_OK, "播种：主流取首字");
        bool independent = true;
        for (int i = 0; i < 16; ++i) {
            XmStatsBitGenerator g{};
            if (!MakeSeeded(&g, XM_BITGEN_PCG64DXSM, &child[i], 1U)) {
                independent = false;
                break;
            }
            uint64_t w0 = 0ULL;
            if (XmStats_BitGenNext64(&g, &w0) != XM_OK) {
                independent = false;
                break;
            }
            if (w0 == mainFirst) {
                independent = false;
            }
        }
        c.Check(independent, "播种：子流首字与主流首字互不相同（子流与主流统计独立）");
    }

    /* ⑥ spawnKey 派生 ≠ "根种子 + 工号"（锚点 7 后半段：禁止项被绕开的反面） */
    {
        const uint64_t worker = UINT64_C(3);
        const uint64_t key[1] = {worker};
        const XmStatsSeedSequence seq = MakeSeq(kRoot, 1U, key, 1U, 1U);
        uint64_t child[1] = {0ULL};
        c.Status(XmStats_SeedSequenceGenerate(&seq, child, 1U), XM_OK, "播种：派生 worker 子流");
        XmStatsBitGenerator spawned{};
        c.Check(MakeSeeded(&spawned, XM_BITGEN_PCG64DXSM, child, 1U), "播种：建 spawnKey 子流");
        uint64_t wSpawned = 0ULL;
        c.Check(XmStats_BitGenNext64(&spawned, &wSpawned) == XM_OK, "播种：spawnKey 子流取首字");
        const uint64_t naive[1] = {kRoot[0] + worker};   ///< 被禁止的 "root + worker_id"
        XmStatsBitGenerator plain{};
        c.Check(MakeGen2(&plain, XM_BITGEN_PCG64DXSM, naive, 1U), "播种：建 root+worker 流");
        uint64_t wNaive = 0ULL;
        c.Check(XmStats_BitGenNext64(&plain, &wNaive) == XM_OK, "播种：root+worker 流取首字");
        c.Check(wSpawned != wNaive, "播种：spawnKey 派生的流 ≠ root_seed+worker_id 的流（锚点 7）");
    }

    /* ⑦ 重新播种（`XmStats_BitGenSeed`）⇒ 回到同一条序列，且 kind 不变 */
    {
        XmStatsBitGenerator g{};
        c.Check(MakeGen(&g, XM_BITGEN_XOSHIRO256PP), "播种：建立 xoshiro 发生器");
        const uint8_t kindBefore = g.kind;
        std::vector<uint64_t> first;
        c.Check(TakeWords(&g, &first, 16), "播种：取一段序列");
        c.Status(XmStats_BitGenSeed(&g, kEntropy, 2U), XM_OK, "播种：重新播种");
        c.Check(g.kind == kindBefore, "播种：重新播种保持 kind 不变");
        std::vector<uint64_t> again;
        c.Check(TakeWords(&g, &again, 16), "播种：重新播种后再取一段");
        c.Check(SameWords(first, again), "播种：同一熵重新播种 ⇒ 回到同一条序列");
    }

    /* ⑧ 负路径 */
    {
        const XmStatsSeedSequence seq = MakeSeq(kRoot, 1U, kKey, 1U, 2U);
        uint64_t out[2] = {0ULL, 0ULL};
        c.Status(XmStats_SeedSequenceGenerate(nullptr, out, 2U), XM_BAD_PARAM, "播种：空描述判坏参数");
        c.Status(XmStats_SeedSequenceGenerate(&seq, nullptr, 2U), XM_BAD_PARAM, "播种：空出参判坏参数");
        XmStatsSeedSequence bad = seq;
        bad.structSize = 11U;
        c.Status(XmStats_SeedSequenceGenerate(&bad, out, 2U), XM_BAD_PARAM, "播种：版本号不匹配判坏参数");
        XmStatsSeedSequence noChild = seq;
        noChild.nChildren = 0U;
        c.Status(XmStats_SeedSequenceGenerate(&noChild, out, 2U), XM_BAD_PARAM, "播种：nChildren<1 判坏参数");
        c.Status(XmStats_SeedSequenceGenerate(&seq, out, 1U), XM_BAD_PARAM, "播种：count 不足判坏参数");
        XmStatsSeedSequence noEnt = seq;
        noEnt.entropy = nullptr;
        noEnt.entropyLen = 1U;
        c.Status(XmStats_SeedSequenceGenerate(&noEnt, out, 2U), XM_BAD_PARAM, "播种：熵为空但长度非 0 判坏参数");
        XmStatsSeedSequence noKey = seq;
        noKey.spawnKey = nullptr;
        noKey.spawnKeyLen = 1U;
        c.Status(XmStats_SeedSequenceGenerate(&noKey, out, 2U), XM_BAD_PARAM, "播种：派生键为空但长度非 0 判坏参数");
        c.Status(XmStats_BitGenSeed(nullptr, kEntropy, 2U), XM_BAD_PARAM, "播种：空发生器判坏参数");
    }
}

/* ── 默认档 = PCG64DXSM（12 篇 §4.1 硬纪律 2）────────────────────────────── */
void RunDefaultKind(xmt::Case& c)
{
    c.Check(XM_BITGEN_PCG64DXSM == 0, "默认档：PCG64DXSM 是枚举的零值（零初始化即默认档）");
    XmStatsBitGenerator zeroed{};
    zeroed.structSize = static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
    c.Check(zeroed.kind == static_cast<uint8_t>(XM_BITGEN_PCG64DXSM),
            "默认档：零初始化的比特发生器落在 PCG64DXSM");
    XmStatsGenerator gz{};
    gz.structSize = static_cast<uint32_t>(sizeof(XmStatsGenerator));
    c.Check(gz.bitgen.kind == static_cast<uint8_t>(XM_BITGEN_PCG64DXSM),
            "默认档：零初始化的分布层发生器落在 PCG64DXSM");
    /* 两个入口（比特层 / 分布层）在同一 kind 下必须给出同一条序列 */
    XmStatsBitGenerator bg{};
    c.Check(MakeGen(&bg, XM_BITGEN_PCG64DXSM), "默认档：建立比特层发生器");
    XmStatsBitGenerator bg2{};
    c.Check(MakeGen2(&bg2, XM_BITGEN_PCG64DXSM, kEntropy, 2U), "默认档：建立比特层发生器（同熵）");
    XmStatsGenerator g{};
    g.structSize = static_cast<uint32_t>(sizeof(XmStatsGenerator));
    c.Status(XmStats_GeneratorCreate(&g, XM_BITGEN_PCG64DXSM, kEntropy, 2U), XM_OK,
             "默认档：建立分布层发生器");
    bool same = true;
    for (int i = 0; i < 64; ++i) {
        uint64_t w1 = 0ULL;
        uint64_t w2 = 0ULL;
        if ((XmStats_BitGenNext64(&bg2, &w1) != XM_OK) || (XmStats_BitGenNext64(&g.bitgen, &w2) != XM_OK)) {
            same = false;
            break;
        }
        if (w1 != w2) {
            same = false;
            break;
        }
    }
    c.Check(same, "默认档：比特层与分布层入口给出同一条序列（播种口径一致）");
}

} /* namespace */

extern "C" int XmTest_StatsStream_Run(void)
{
    xmt::Case c;

    /* ── PCG64DXSM：jump(n) ≡ advance(n·2³²) ─────────────────────────────── */
    {
        const uint64_t strides[4] = {0ULL, 1ULL, 3ULL, 7ULL};
        for (int s = 0; s < 4; ++s) {
            XmStatsBitGenerator a{};
            XmStatsBitGenerator b{};
            c.Check(MakeGen(&a, XM_BITGEN_PCG64DXSM), "流：建立 PCG 发生器 A");
            c.Check(MakeGen(&b, XM_BITGEN_PCG64DXSM), "流：建立 PCG 发生器 B");
            c.Check(XmStats_BitGenJump(&a, strides[s]) == XM_OK, "流：PCG jump 成功");
            const uint64_t delta = strides[s] * XM_STATS_JUMP_STRIDE_PCG64;
            c.Check(XmStats_BitGenAdvance(&b, delta) == XM_OK, "流：PCG advance 成功");
            std::vector<uint64_t> wa;
            std::vector<uint64_t> wb;
            c.Check(TakeWords(&a, &wa, 64), "流：PCG 跳后取字");
            c.Check(TakeWords(&b, &wb, 64), "流：PCG 推后取字");
            c.Check(SameWords(wa, wb), "流：PCG jump(n) 与 advance(n·2³²) 逐位等价");
        }
    }

    /* ── PCG64DXSM：long_jump(n) ≡ jump(n·2³²)（同源、长步长 2⁶⁴）───────── */
    {
        XmStatsBitGenerator a{};
        XmStatsBitGenerator b{};
        c.Check(MakeGen(&a, XM_BITGEN_PCG64DXSM), "流：建立 PCG 发生器 A");
        c.Check(MakeGen(&b, XM_BITGEN_PCG64DXSM), "流：建立 PCG 发生器 B");
        c.Check(XmStats_BitGenLongJump(&a, 5ULL) == XM_OK, "流：PCG long_jump 成功");
        /* long_jump 步长 2⁶⁴ 步 ⇒ 等于 jump 的 n·2³² 条子流（n·2³²·2³² = n·2⁶⁴） */
        c.Check(XmStats_BitGenJump(&b, 5ULL * XM_STATS_JUMP_STRIDE_PCG64) == XM_OK,
                "流：PCG jump 成功");
        std::vector<uint64_t> wa;
        std::vector<uint64_t> wb;
        c.Check(TakeWords(&a, &wa, 32), "流：PCG 长跳后取字");
        c.Check(TakeWords(&b, &wb, 32), "流：PCG 跳后取字");
        c.Check(SameWords(wa, wb), "流：PCG long_jump(n) 与 jump(n·2³²) 逐位等价");
    }

    /* ── xoshiro256++：jump(1) ≡ advance(2¹²⁸)（官方多项式 vs 转移矩阵）───── */
    {
        XmStatsBitGenerator a{};
        XmStatsBitGenerator b{};
        c.Check(MakeGen(&a, XM_BITGEN_XOSHIRO256PP), "流：建立 xoshiro 发生器 A");
        c.Check(MakeGen(&b, XM_BITGEN_XOSHIRO256PP), "流：建立 xoshiro 发生器 B");
        c.Check(XmStats_BitGenJump(&a, 1ULL) == XM_OK, "流：xoshiro jump 成功");
        xm::stats::Xoshiro256ppAdvancePow2(&b, 128U);
        std::vector<uint64_t> wa;
        std::vector<uint64_t> wb;
        c.Check(TakeWords(&a, &wa, 32), "流：xoshiro 跳后取字");
        c.Check(TakeWords(&b, &wb, 32), "流：xoshiro 推后取字");
        c.Check(SameWords(wa, wb), "流：xoshiro jump(1) 与 advance(2¹²⁸) 逐位等价");
    }

    /* ── xoshiro256++：long_jump(1) ≡ advance(2¹⁹²) ──────────────────────── */
    {
        XmStatsBitGenerator a{};
        XmStatsBitGenerator b{};
        c.Check(MakeGen(&a, XM_BITGEN_XOSHIRO256PP), "流：建立 xoshiro 发生器 A");
        c.Check(MakeGen(&b, XM_BITGEN_XOSHIRO256PP), "流：建立 xoshiro 发生器 B");
        c.Check(XmStats_BitGenLongJump(&a, 1ULL) == XM_OK, "流：xoshiro long_jump 成功");
        xm::stats::Xoshiro256ppAdvancePow2(&b, 192U);
        std::vector<uint64_t> wa;
        std::vector<uint64_t> wb;
        c.Check(TakeWords(&a, &wa, 32), "流：xoshiro 长跳后取字");
        c.Check(TakeWords(&b, &wb, 32), "流：xoshiro 推后取字");
        c.Check(SameWords(wa, wb), "流：xoshiro long_jump(1) 与 advance(2¹⁹²) 逐位等价");
    }

    /* ── xoshiro256++：advance(δ) + next ≡ 顺序推进 δ 步（转移矩阵自洽）───── */
    {
        const uint64_t deltas[3] = {1ULL, 17ULL, 1000ULL};
        for (int d = 0; d < 3; ++d) {
            XmStatsBitGenerator a{};
            XmStatsBitGenerator b{};
            c.Check(MakeGen(&a, XM_BITGEN_XOSHIRO256PP), "流：建立 xoshiro 发生器 A");
            c.Check(MakeGen(&b, XM_BITGEN_XOSHIRO256PP), "流：建立 xoshiro 发生器 B");
            c.Check(XmStats_BitGenAdvance(&a, deltas[d]) == XM_OK, "流：xoshiro advance 成功");
            uint64_t wa = 0ULL;
            uint64_t wb = 0ULL;
            c.Check(XmStats_BitGenNext64(&a, &wa) == XM_OK, "流：xoshiro 推后取字");
            for (uint64_t i = 0ULL; i < deltas[d]; ++i) {
                (void)XmStats_BitGenNext64(&b, &wb);
            }
            c.Check(XmStats_BitGenNext64(&b, &wb) == XM_OK, "流：xoshiro 顺序取字");
            c.Check(wa == wb, "流：xoshiro advance(δ) 与顺序推进 δ 步逐位相同");
        }
    }

    /* ── Philox-4x64：jump(n) ≡ advance(4n)（步长 = 1 块）─────────────────── */
    {
        const uint64_t ns[3] = {0ULL, 1ULL, 9ULL};
        for (int k = 0; k < 3; ++k) {
            XmStatsBitGenerator a{};
            XmStatsBitGenerator b{};
            c.Check(MakeGen(&a, XM_BITGEN_PHILOX4X64), "流：建立 Philox 发生器 A");
            c.Check(MakeGen(&b, XM_BITGEN_PHILOX4X64), "流：建立 Philox 发生器 B");
            c.Check(XmStats_BitGenJump(&a, ns[k]) == XM_OK, "流：Philox jump 成功");
            c.Check(XmStats_BitGenAdvance(&b, ns[k] * 4ULL) == XM_OK, "流：Philox advance 成功");
            std::vector<uint64_t> wa;
            std::vector<uint64_t> wb;
            c.Check(TakeWords(&a, &wa, 32), "流：Philox 跳后取字");
            c.Check(TakeWords(&b, &wb, 32), "流：Philox 推后取字");
            c.Check(SameWords(wa, wb), "流：Philox jump(n) 与 advance(4n) 逐位等价");
        }
    }

    /* ── Philox-4x64：直取任意 offset（锚点 6）───────────────────────────── */
    {
        const uint64_t deltas[3] = {1ULL, 5ULL, 37ULL};
        for (int d = 0; d < 3; ++d) {
            XmStatsBitGenerator a{};
            XmStatsBitGenerator b{};
            c.Check(MakeGen(&a, XM_BITGEN_PHILOX4X64), "流：建立 Philox 发生器 A");
            c.Check(MakeGen(&b, XM_BITGEN_PHILOX4X64), "流：建立 Philox 发生器 B");
            c.Check(XmStats_BitGenAdvance(&a, deltas[d]) == XM_OK, "流：Philox advance 成功");
            uint64_t wa = 0ULL;
            uint64_t wb = 0ULL;
            c.Check(XmStats_BitGenNext64(&a, &wa) == XM_OK, "流：Philox 直取");
            for (uint64_t i = 0ULL; i < deltas[d]; ++i) {
                (void)XmStats_BitGenNext64(&b, &wb);
            }
            c.Check(XmStats_BitGenNext64(&b, &wb) == XM_OK, "流：Philox 顺序取");
            c.Check(wa == wb, "流：Philox 直取 offset 与顺序推进逐位相同");
        }
    }

    /* ── SplitMix64：advance(δ) + next ≡ 顺序推进 δ 步；jump 不支持 ────────── */
    {
        XmStatsBitGenerator a{};
        XmStatsBitGenerator b{};
        c.Check(MakeGen(&a, XM_BITGEN_SPLITMIX64), "流：建立 SplitMix 发生器 A");
        c.Check(MakeGen(&b, XM_BITGEN_SPLITMIX64), "流：建立 SplitMix 发生器 B");
        c.Check(XmStats_BitGenAdvance(&a, 12345ULL) == XM_OK, "流：SplitMix advance 成功");
        uint64_t wa = 0ULL;
        uint64_t wb = 0ULL;
        c.Check(XmStats_BitGenNext64(&a, &wa) == XM_OK, "流：SplitMix 推后取字");
        for (uint64_t i = 0ULL; i < 12345ULL; ++i) {
            (void)XmStats_BitGenNext64(&b, &wb);
        }
        c.Check(XmStats_BitGenNext64(&b, &wb) == XM_OK, "流：SplitMix 顺序取字");
        c.Check(wa == wb, "流：SplitMix advance(δ) 与顺序推进 δ 步逐位相同");
        c.Status(XmStats_BitGenJump(&a, 1ULL), XM_UNSUPPORTED, "流：SplitMix jump ⇒ UNSUPPORTED");
        c.Status(XmStats_BitGenLongJump(&a, 1ULL), XM_UNSUPPORTED,
                 "流：SplitMix long_jump ⇒ UNSUPPORTED");
    }

    /* ── ★ 公共承诺 vs 实现：advance 的 `XM_UNSUPPORTED` **不可达** ─────────────
     * 公共头原先承诺「`XM_UNSUPPORTED` 该 kind 不支持按步推进（当前所有 kind 均支持）」
     * ⇒ 那是**预留码被写成了承诺**（该措辞自己就承认「当前所有 kind 均支持」）
     * ⇒ ⇒ 实现对非法 kind 的 `default:` 分支返回 `XM_BAD_PARAM`（与公共头的
     * `@retval XM_BAD_PARAM`「kind 非法」一致）⇒ ⇒ 公共头已撤回 `XM_UNSUPPORTED`
     * 承诺（见 include/XMath/Stats/Generator.h 的 @retval 段）。
     * 本断言把「XM_UNSUPPORTED 不可达」钉成可执行的证伪器：若将来有人把实现改成
     * 对非法 kind 返回 XM_UNSUPPORTED（或把公共头写回 XM_UNSUPPORTED），本断言即转红。 */
    {
        XmStatsBitGenerator bad{};
        c.Check(MakeGen(&bad, XM_BITGEN_PCG64DXSM), "流：建立发生器（用于非法 kind 探测）");
        /* 取一个**枚举范围外**的取值（枚举值域为 0..4）⇒ 必须用算式表达，
         * 直接写整数常量会被 -Wconversion 判红（枚举范围外的转换是未指定的）。 */
        bad.kind = static_cast<XmStatsBitGenKind>(
            static_cast<int32_t>(XM_BITGEN_SPLITMIX64) + 1);
        c.Status(XmStats_BitGenAdvance(&bad, 1ULL), XM_BAD_PARAM,
                 "流：非法 kind 的 advance ⇒ BAD_PARAM（不是 XM_UNSUPPORTED）");
    }

    /* ── 可复现性：同种子 + 同跳跃距离 ⇒ 同序列 ──────────────────────────── */
    {
        for (int k = 0; k < 5; ++k) {
            XmStatsBitGenerator a{};
            XmStatsBitGenerator b{};
            const XmStatsBitGenKind kind = static_cast<XmStatsBitGenKind>(k);
            c.Check(MakeGen(&a, kind), "流：建立发生器 A");
            c.Check(MakeGen(&b, kind), "流：建立发生器 B");
            c.Check(XmStats_BitGenAdvance(&a, 1000ULL) == XM_OK, "流：advance 成功");
            c.Check(XmStats_BitGenAdvance(&b, 1000ULL) == XM_OK, "流：advance 成功");
            std::vector<uint64_t> wa;
            std::vector<uint64_t> wb;
            c.Check(TakeWords(&a, &wa, 16), "流：取字 A");
            c.Check(TakeWords(&b, &wb, 16), "流：取字 B");
            c.Check(SameWords(wa, wb), "流：同种子 + 同推进 ⇒ 输出唯一确定、逐位相同");
        }
    }

    /* ── 负路径 ─────────────────────────────────────────────────────────── */
    {
        c.Status(XmStats_BitGenAdvance(nullptr, 1ULL), XM_BAD_PARAM, "流：空发生器 ⇒ BAD_PARAM");
        c.Status(XmStats_BitGenJump(nullptr, 1ULL), XM_BAD_PARAM, "流：空发生器 ⇒ BAD_PARAM");
        c.Status(XmStats_BitGenLongJump(nullptr, 1ULL), XM_BAD_PARAM,
                 "流：空发生器 ⇒ BAD_PARAM");
        XmStatsBitGenerator g{};
        c.Check(MakeGen(&g, XM_BITGEN_PCG64DXSM), "流：建立发生器（负路径）");
        g.structSize = 4242U;
        c.Status(XmStats_BitGenAdvance(&g, 1ULL), XM_BAD_PARAM, "流：版本号不匹配 ⇒ BAD_PARAM");
        c.Status(XmStats_BitGenJump(&g, 1ULL), XM_BAD_PARAM, "流：版本号不匹配 ⇒ BAD_PARAM");
        c.Status(XmStats_BitGenLongJump(&g, 1ULL), XM_BAD_PARAM, "流：版本号不匹配 ⇒ BAD_PARAM");
    }

    /* ── 播种序列 / 重新播种 / 默认档 ───────────────────────────────────── */
    RunSeedSequence(c);
    RunDefaultKind(c);

    return c.Report("StatsStream");
}