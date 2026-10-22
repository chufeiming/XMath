/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SplitMix64.cpp
 *  模块:   stats（L8 随机数与统计） / generator（SplitMix64）
 *  职责:   SplitMix64 播种器的状态推进与按步推进
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **SplitMix64 只作播种器**（12 篇 §4.1）：它的状态只有一个 64 位字、
 *      周期 2⁶⁴ ⇒ 适合把"一个整数种子"扩散成"差异极大的流"，不适合直接当
 *      生产采样源（周期太短、状态太小）。本层把它列为 `XM_BITGEN_SPLITMIX64`
 *      枚举值，但头注释已写明"仅作播种器"。
 *
 *      **推进是精确的加法**：SplitMix64 的状态按 `state += gamma` 递增，输出
 *      是状态的混合 ⇒ "跳过 δ 个输出"等价于 `state += δ·gamma`（模 2⁶⁴），
 *      这与"跑 δ 次 next()"**逐位相同**（12 篇 §6 锚点 5 的可判定依据）。
 *
 *      **播种用熵扩散后的字**：与其它引擎一致，种子先经 `ExpandEntropy`
 *      扩散 ⇒ 相邻种子产生的流差异极大。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、stats/generator、stats/internal/xmi_bitgen
 *  导出:   SeedSplitMix64、SplitMix64Next、SplitMix64Advance
 *  不变量: ① 状态恒为 64 位（模 2⁶⁴ 环绕）；
 *          ② 推进 δ 步后取到的字与顺序取 δ 个字后取到的字逐位相同
 *  线程:   confined（状态由调用方持有）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 PRNG 族 —— SplitMix64 播种器）
 *============================================================================*/
#include "XMath/Stats/Generator.h"

#include "Stats/Internal/XmI_BitGen.hpp"
#include "Stats/Internal/XmI_Layout.hpp"
#include "Stats/Internal/XmI_Prng.hpp"

namespace xm {
namespace stats {

XmStatus SeedSplitMix64(XmStatsBitGenerator* bg, const uint64_t* entropy, uint32_t entropyLen)
{
    uint64_t words[1] = {0ULL};
    ExpandEntropy(entropy, entropyLen, nullptr, 0U, words, 1U);
    bg->state[layout::kSplitMixState] = words[0];
    return XM_OK;
}

uint64_t SplitMix64Next(XmStatsBitGenerator* bg)
{
    return SplitMix64Step(&bg->state[layout::kSplitMixState]);
}

void SplitMix64Advance(XmStatsBitGenerator* bg, uint64_t delta)
{
    if (delta == 0ULL) {
        return;
    }
    /* 状态按 gamma 递增 ⇒ 跳过 δ 个输出 = 状态加 δ·gamma（模 2⁶⁴） */
    bg->state[layout::kSplitMixState] += delta * kSplitMixGamma;
}

} /* namespace stats */
} /* namespace xm */
