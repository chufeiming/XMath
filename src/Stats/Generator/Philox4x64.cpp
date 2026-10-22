/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Philox4x64.cpp
 *  模块:   stats（L8 随机数与统计） / generator（Philox 族）
 *  职责:   Philox-4x64-10 计数器型生成器的播种、块产出与任意 offset 直取
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **计数器型 ⇒ 可直取任意 offset**（12 篇 §4.3 的 Philox 优势）：本实现
 *      记的是**字计数**（word index，128 位）而不是块号 ⇒ 块号 = 字计数 >> 2、
 *      块内位置 = 字计数 & 3 ⇒ 推进 δ 个字后取到的字与顺序推进 δ 步后取到的
 *      字**逐位相同**（12 篇 §6 锚点 6 的可判定依据）。
 *
 *      **轮函数与 Random123 / NumPy 同源**：`philox.h` 的轮函数是"两个 64×64
 *      乘法 + 异或"，10 轮制下第 0 轮用原密钥、其后每轮先把键加上 64 位
 *      Weyl 常数（0x9E3779B97F4A7C15 / 0xBB67AE8584CAA73B）。
 *
 *      **字计数取 128 位**：公共结构体的 `state[8]` 只有 64 字节，而 256 位
 *      计数器 + 256 位密钥 + 4 字缓冲需 80 字节 ⇒ 字计数取 128 位（块号因此
 *      最多 2¹²⁶）、密钥取 128 位、缓冲 4 字（8 + 4 + 32 = 44 ≤ 64 字节）
 *      ⇒ 直取任意 offset 的能力不受影响。块号被拆进 Philox 计数器的两个字：
 *      `ctr[0]` = 块号低 64 位、`ctr[1]` = 块号高 64 位、`ctr[2] = ctr[3] = 0`。
 *
 *      **缓冲与位置的一致性**：缓冲过期（位置 = 4）时按当前字计数所在块重算，
 *      并把块内位置对齐到 `字计数 & 3` ⇒ 任意时刻"缓冲里的第 pos 个字"就是
 *      "字计数所指的字"⇒ 直取与顺序推进必然逐位相同。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、stats/generator、stats/internal/xmi_bitgen
 *  导出:   SeedPhilox4x64、Philox4x64Next、Philox4x64Advance
 *  不变量: ① 块内位置恒在 [0, 4]；② 缓冲与字计数始终同步（越界即重算）
 *  线程:   confined（状态由调用方持有）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W8-L8a：L8 PRNG 族 —— Philox-4x64）
 *      2026-10-22  rev2  块号由"字计数低 64 位 >> 2"改为"128 位字计数 >> 2"
 *                        （原先高 64 位进位会丢块号）；计数器摆法写进说明段
 *============================================================================*/
#include "XMath/Stats/Generator.h"

#include "Stats/Internal/XmI_BitGen.hpp"
#include "Stats/Internal/XmI_Layout.hpp"
#include "Stats/Internal/XmI_Prng.hpp"

namespace xm {
namespace stats {
namespace {

/// 由块号与密钥重算整块（4 个 64 位字）
/// @param[in] blockLo 块号的低 64 位（= 字计数 >> 2 的低 64 位）
/// @param[in] blockHi 块号的高 64 位
void ComputeBlock(const XmStatsBitGenerator* bg, uint64_t blockLo, uint64_t blockHi,
                  uint64_t* out)
{
    uint64_t ctr[4] = {blockLo, blockHi, 0ULL, 0ULL};
    uint64_t key[2] = {bg->state[layout::kPhiloxKeyLo], bg->state[layout::kPhiloxKeyHi]};
    Philox4x64Rounds(ctr, key, out);
}

/// 128 位字计数加 delta（带进位）
void AddWordIndex(XmStatsBitGenerator* bg, uint64_t delta)
{
    const uint64_t lo = bg->state[layout::kPhiloxWordLo] + delta;
    const uint64_t carry = (lo < bg->state[layout::kPhiloxWordLo]) ? 1ULL : 0ULL;
    bg->state[layout::kPhiloxWordLo] = lo;
    bg->state[layout::kPhiloxWordHi] += carry;
}

/// 由 128 位字计数取块号（字计数 >> 2）
void BlockOf(const XmStatsBitGenerator* bg, uint64_t* blockLo, uint64_t* blockHi)
{
    const uint64_t wordLo = bg->state[layout::kPhiloxWordLo];
    const uint64_t wordHi = bg->state[layout::kPhiloxWordHi];
    *blockLo = (wordLo >> 2) | (wordHi << 62);
    *blockHi = wordHi >> 2;
}

} /* namespace */

XmStatus SeedPhilox4x64(XmStatsBitGenerator* bg, const uint64_t* entropy, uint32_t entropyLen)
{
    uint64_t words[4] = {0ULL, 0ULL, 0ULL, 0ULL};
    ExpandEntropy(entropy, entropyLen, nullptr, 0U, words, 4U);
    bg->state[layout::kPhiloxWordLo] = words[0];
    bg->state[layout::kPhiloxWordHi] = words[1];
    bg->state[layout::kPhiloxKeyLo] = words[2];
    bg->state[layout::kPhiloxKeyHi] = words[3];
    bg->aux[layout::kPhiloxPos] = 4ULL;  ///< 缓冲待重算
    return XM_OK;
}

uint64_t Philox4x64Next(XmStatsBitGenerator* bg)
{
    uint64_t pos = bg->aux[layout::kPhiloxPos];
    if (pos >= 4ULL) {
        /* 缓冲过期：按当前字计数所在块重算，并把块内位置对齐到字计数 */
        uint64_t blockLo = 0ULL;
        uint64_t blockHi = 0ULL;
        BlockOf(bg, &blockLo, &blockHi);
        uint64_t buf[4];
        ComputeBlock(bg, blockLo, blockHi, buf);
        bg->state[layout::kPhiloxBuf0] = buf[0];
        bg->state[layout::kPhiloxBuf1] = buf[1];
        bg->state[layout::kPhiloxBuf2] = buf[2];
        bg->state[layout::kPhiloxBuf3] = buf[3];
        pos = bg->state[layout::kPhiloxWordLo] & 3ULL;
    }
    uint64_t out = 0ULL;
    switch (pos) {
    case 0ULL:
        out = bg->state[layout::kPhiloxBuf0];
        break;
    case 1ULL:
        out = bg->state[layout::kPhiloxBuf1];
        break;
    case 2ULL:
        out = bg->state[layout::kPhiloxBuf2];
        break;
    default:
        out = bg->state[layout::kPhiloxBuf3];
        break;
    }
    bg->aux[layout::kPhiloxPos] = pos + 1ULL;
    AddWordIndex(bg, 1ULL);
    return out;
}

void Philox4x64Advance(XmStatsBitGenerator* bg, uint64_t delta)
{
    if (delta == 0ULL) {
        return;
    }
    AddWordIndex(bg, delta);
    bg->aux[layout::kPhiloxPos] = 4ULL;  ///< 缓冲过期 ⇒ 下次取用时按新字计数重算
}

} /* namespace stats */
} /* namespace xm */
