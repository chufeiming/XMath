/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SeedSequence.cpp
 *  模块:   stats（L8 随机数与统计） / generator（播种序列）
 *  职责:   `XmStats_SeedSequenceGenerate`：由熵与派生键派生一批子流种子
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **spawnKey 是"相邻种子产生差异极大的流"的关键**（12 篇 §2.2）：并行
 *      子流**必须**经 spawnKey 派生，**禁止** `root_seed + worker_id`
 *      （研究陷阱⑤：可枚举 / 流相关）⇒ 本入口把 spawnKey 混进序列基址，
 *      再把子流序号混进每个种子的扩散 ⇒ 同一 spawnKey 下的相邻子流也彼此
 *      远离。
 *
 *      **两级混合**：① 序列基址 = 熵与 spawnKey 的 64 位累积哈希经 SplitMix64
 *      最终混合器扩散；② 子流种子 = 基址与子流序号的组合再经一次扩散 ⇒
 *      "不同 spawnKey" 与 "不同子流序号" 两条路径都把流彻底分开。
 *
 *      **失败不写出参**（22 篇 §3.1）：参数非法时**不写** `out` 的任何元素。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、stats/generator、stats/internal/xmi_bitgen
 *  导出:   XmStats_SeedSequenceGenerate
 *  不变量: ① 同一 (熵, spawnKey, 序号) ⇒ 同一子流种子（可复现）；
 *          ② 不同 spawnKey 派生的子流首字几乎必然不同（12 篇 §6 锚点 7）
 *  线程:   confined（纯函数，无共享状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 播种序列）
 *============================================================================*/
#include "XMath/Stats/Generator.h"

#include "Stats/Internal/XmI_BitGen.hpp"
#include "Stats/Internal/XmI_Prng.hpp"

extern "C" {

XmStatus XmStats_SeedSequenceGenerate(const XmStatsSeedSequence* seq, uint64_t* out,
                                      uint32_t count)
{
    if ((seq == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (seq->structSize != static_cast<uint32_t>(sizeof(XmStatsSeedSequence))) {
        return XM_BAD_PARAM;
    }
    if (seq->nChildren < 1U) {
        return XM_BAD_PARAM;
    }
    if (count < seq->nChildren) {
        return XM_BAD_PARAM;
    }
    if ((seq->entropy == nullptr) && (seq->entropyLen > 0U)) {
        return XM_BAD_PARAM;
    }
    if ((seq->spawnKey == nullptr) && (seq->spawnKeyLen > 0U)) {
        return XM_BAD_PARAM;
    }

    /* ① 序列基址：熵 + 派生键的混合 */
    uint64_t base[1] = {0ULL};
    xm::stats::ExpandEntropy(seq->entropy, seq->entropyLen, seq->spawnKey, seq->spawnKeyLen,
                             base, 1U);

    /* ② 子流种子：基址与子流序号再混合一次 */
    for (uint32_t i = 0U; i < count; ++i) {
        const uint64_t mixed =
            base[0] + (static_cast<uint64_t>(i) + 1ULL) * xm::stats::kSplitMixGamma;
        uint64_t s = xm::stats::Mix64(mixed);
        out[i] = xm::stats::SplitMix64Step(&s);
    }
    return XM_OK;
}

} /* extern "C" */
