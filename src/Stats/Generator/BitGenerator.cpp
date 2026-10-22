/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BitGenerator.cpp
 *  模块:   stats（L8 随机数与统计） / generator（比特发生器的公共分发）
 *  职责:   `XmStats_BitGen*` 公共入口的实现：创建 / 播种 / 取 64 位 / 取 32 位，
 *          以及熵扩散原语 `ExpandEntropy`
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **分发集中在一处**：按 `kind` 把公共入口路由到各引擎 ⇒ 状态布局与
 *      输出函数的差异全部收在引擎文件里，公共面只剩"取字"这一件事。
 *
 *      **熵扩散是"相邻种子产生差异极大的流"的关键**（12 篇 §2.2）：调用方给的
 *      熵先经 FNV-1a 式的 64 位累积哈希，再经 SplitMix64 的最终混合器扩散，
 *      最后由 SplitMix64 的流产出各个引擎的播种字 ⇒ 相邻种子（差 1）产出的
 *      状态在统计上毫无关联。**禁止** `root_seed + worker_id`（可枚举）。
 *
 *      **失败不写出参**（22 篇 §3.1）：创建 / 播种失败时**不动**目标结构体的
 *      任何字段（连 `kind` 也不写）⇒ 调用方的旧状态保持原样，不会出现
 *      "半个新状态 + 半个旧状态"的混合体。
 *
 *      **32 位字取法固定为"高 32 位先出"**：64 位字的低 32 位先被丢掉会与
 *      "取 32 位 = 取 64 位的前半"的直觉相反 ⇒ 缓存高 32 位、下一次取低 32 位。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、stats/generator、stats/internal/xmi_bitgen
 *  导出:   XmStats_BitGenCreate、XmStats_BitGenSeed、XmStats_BitGenNext64、
 *          XmStats_BitGenNext32、XmStats_GeneratorCreate、ExpandEntropy
 *  不变量: ① 失败路径不写任何出参；
 *          ② 同一 kind + 同一熵 ⇒ 同一后续序列；
 *          ③ 取 32 位与取 64 位取的是同一条流（不额外消耗熵）
 *  线程:   confined（状态由调用方持有；同一实例不可并发写，副本可并发）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 比特层公共分发）
 *============================================================================*/
#include "XMath/Stats/Generator.h"

#include "Stats/Internal/XmI_BitGen.hpp"
#include "Stats/Internal/XmI_Layout.hpp"
#include "Stats/Internal/XmI_Prng.hpp"

namespace xm {
namespace stats {
namespace {

/// FNV-1a 的 64 位偏移基（熵累积哈希的起点）
constexpr uint64_t kFnvOffset = UINT64_C(1469598103934665603);
/// FNV-1a 的 64 位素数
constexpr uint64_t kFnvPrime = UINT64_C(1099511628211);

/// kind 是否合法（枚举的上界即 SPLITMIX64）
bool IsValidKind(uint8_t kind)
{
    return kind <= static_cast<uint8_t>(XM_BITGEN_SPLITMIX64);
}

/// 结构体的版本号是否匹配（版本化结构的契约；不匹配即大声拒绝）
bool StructSizeOk(const XmStatsBitGenerator* bg)
{
    return bg->structSize == static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
}

/// 按 kind 播种（各引擎的播种规则不同：PCG 需 inc、xoshiro 需非零状态……）
XmStatus SeedByKind(XmStatsBitGenerator* bg, XmStatsBitGenKind kind, const uint64_t* entropy,
                     uint32_t entropyLen)
{
    switch (kind) {
    case XM_BITGEN_PCG64DXSM:
    case XM_BITGEN_PCG64:
        return SeedPcg64(bg, entropy, entropyLen);
    case XM_BITGEN_XOSHIRO256PP:
        return SeedXoshiro256pp(bg, entropy, entropyLen);
    case XM_BITGEN_PHILOX4X64:
        return SeedPhilox4x64(bg, entropy, entropyLen);
    default:
        return SeedSplitMix64(bg, entropy, entropyLen);
    }
}

} /* namespace */

void ExpandEntropy(const uint64_t* entropy, uint32_t len, const uint64_t* spawnKey,
                   uint32_t spawnKeyLen, uint64_t* out, uint32_t count)
{
    uint64_t h = kFnvOffset;
    if (entropy != nullptr) {
        for (uint32_t i = 0U; i < len; ++i) {
            h = (h ^ entropy[i]) * kFnvPrime;
        }
    }
    h = (h ^ static_cast<uint64_t>(len)) * kFnvPrime;
    if (spawnKey != nullptr) {
        for (uint32_t i = 0U; i < spawnKeyLen; ++i) {
            h = (h ^ spawnKey[i]) * kFnvPrime;
        }
    }
    h = (h ^ static_cast<uint64_t>(spawnKeyLen)) * kFnvPrime;

    /* 最终混合器把"相邻输入"彻底分开 ⇒ 播种字之间无可辨识的关系 */
    uint64_t s = Mix64(h);
    for (uint32_t i = 0U; i < count; ++i) {
        out[i] = SplitMix64Step(&s);
    }
}

} /* namespace stats */
} /* namespace xm */

extern "C" {

/* 公共入口在**全局作用域**定义（与其它层一致）；层内实现通过 using 声明引入 */
using xm::stats::IsValidKind;
using xm::stats::Pcg64Next;
using xm::stats::Philox4x64Next;
using xm::stats::SeedByKind;
using xm::stats::SplitMix64Next;
using xm::stats::StructSizeOk;
using xm::stats::Xoshiro256ppNext;

XmStatus XmStats_BitGenCreate(XmStatsBitGenerator* bg, XmStatsBitGenKind kind,
                               const uint64_t* entropy, uint32_t entropyLen)
{
    if (bg == nullptr) {
        return XM_BAD_PARAM;
    }
    if (!StructSizeOk(bg)) {
        return XM_BAD_PARAM;
    }
    if (!IsValidKind(static_cast<uint8_t>(kind))) {
        return XM_BAD_PARAM;
    }
    if ((entropy == nullptr) && (entropyLen > 0U)) {
        return XM_BAD_PARAM;
    }

    /* 先在临时体上播种 ⇒ 失败时目标结构体一个字节都不动 */
    XmStatsBitGenerator tmp{};
    tmp.structSize = static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
    tmp.kind = static_cast<uint8_t>(kind);
    for (int i = 0; i < 7; ++i) {
        tmp.reserved[i] = 0U;
    }
    for (int i = 0; i < 8; ++i) {
        tmp.state[i] = 0ULL;
    }
    for (int i = 0; i < 4; ++i) {
        tmp.aux[i] = 0ULL;
    }

    const XmStatus st = SeedByKind(&tmp, kind, entropy, entropyLen);
    if (st != XM_OK) {
        return st;
    }
    *bg = tmp;
    return XM_OK;
}

XmStatus XmStats_BitGenSeed(XmStatsBitGenerator* bg, const uint64_t* entropy,
                             uint32_t entropyLen)
{
    if (bg == nullptr) {
        return XM_BAD_PARAM;
    }
    if (!StructSizeOk(bg)) {
        return XM_BAD_PARAM;
    }
    if (!IsValidKind(bg->kind)) {
        return XM_BAD_PARAM;
    }
    if ((entropy == nullptr) && (entropyLen > 0U)) {
        return XM_BAD_PARAM;
    }

    const XmStatsBitGenKind kind = static_cast<XmStatsBitGenKind>(bg->kind);
    XmStatsBitGenerator tmp{};
    tmp.structSize = static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
    tmp.kind = bg->kind;
    for (int i = 0; i < 7; ++i) {
        tmp.reserved[i] = 0U;
    }
    for (int i = 0; i < 8; ++i) {
        tmp.state[i] = 0ULL;
    }
    for (int i = 0; i < 4; ++i) {
        tmp.aux[i] = 0ULL;
    }

    const XmStatus st = SeedByKind(&tmp, kind, entropy, entropyLen);
    if (st != XM_OK) {
        return st;
    }
    *bg = tmp;
    return XM_OK;
}

XmStatus XmStats_BitGenNext64(XmStatsBitGenerator* bg, uint64_t* out)
{
    if ((bg == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!StructSizeOk(bg)) {
        return XM_BAD_PARAM;
    }
    switch (bg->kind) {
    case XM_BITGEN_PCG64DXSM:
    case XM_BITGEN_PCG64:
        *out = Pcg64Next(bg);
        return XM_OK;
    case XM_BITGEN_XOSHIRO256PP:
        *out = Xoshiro256ppNext(bg);
        return XM_OK;
    case XM_BITGEN_PHILOX4X64:
        *out = Philox4x64Next(bg);
        return XM_OK;
    case XM_BITGEN_SPLITMIX64:
        *out = SplitMix64Next(bg);
        return XM_OK;
    default:
        return XM_BAD_PARAM;
    }
}

XmStatus XmStats_BitGenNext32(XmStatsBitGenerator* bg, uint32_t* out)
{
    if ((bg == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!StructSizeOk(bg)) {
        return XM_BAD_PARAM;
    }
    /* 缓存的 32 位字：先出高 32 位，再出低 32 位（不额外消耗熵） */
    if (bg->aux[xm::stats::layout::kHas32Flag] != 0ULL) {
        bg->aux[xm::stats::layout::kHas32Flag] = 0ULL;
        *out = static_cast<uint32_t>(bg->aux[xm::stats::layout::kHas32Slot] & 0xFFFFFFFFULL);
        return XM_OK;
    }
    uint64_t word = 0ULL;
    const XmStatus st = XmStats_BitGenNext64(bg, &word);
    if (st != XM_OK) {
        return st;
    }
    bg->aux[xm::stats::layout::kHas32Slot] = word;
    bg->aux[xm::stats::layout::kHas32Flag] = 1ULL;
    *out = static_cast<uint32_t>(word >> 32);
    return XM_OK;
}

XmStatus XmStats_GeneratorCreate(XmStatsGenerator* g, XmStatsBitGenKind kind,
                                  const uint64_t* entropy, uint32_t entropyLen)
{
    if (g == nullptr) {
        return XM_BAD_PARAM;
    }
    if (g->structSize != static_cast<uint32_t>(sizeof(XmStatsGenerator))) {
        return XM_BAD_PARAM;
    }
    XmStatsBitGenerator bg{};
    bg.structSize = static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
    bg.kind = 0U;
    for (int i = 0; i < 7; ++i) {
        bg.reserved[i] = 0U;
    }
    for (int i = 0; i < 8; ++i) {
        bg.state[i] = 0ULL;
    }
    for (int i = 0; i < 4; ++i) {
        bg.aux[i] = 0ULL;
    }

    const XmStatus st = XmStats_BitGenCreate(&bg, kind, entropy, entropyLen);
    if (st != XM_OK) {
        return st;
    }
    g->bitgen = bg;
    for (int i = 0; i < 3; ++i) {
        g->reserved[i] = 0U;
    }
    return XM_OK;
}

} /* extern "C" */
