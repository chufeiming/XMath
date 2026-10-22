/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_BitGen.hpp
 *  模块:   stats（L8 随机数与统计） / internal（比特层引擎接口）
 *  职责:   五个 PRNG 引擎的层内接口声明（播种 / 推进 / 流分离）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **引擎接口与公共分发的分工**：公共面只有 `XmStats_BitGen*` 六个入口
 *      （按 kind 分发），各引擎的细节（状态布局、输出函数、流分离步长）全部
 *      收在层内 ⇒ 公共 ABI 面稳定、引擎可独立演进。
 *
 *      **每个引擎的"下一字"都只做整数运算** ⇒ 跨平台位级一致（03 篇 §6.2）。
 *
 *      **推进量分两档**：公共 `XmStats_BitGenAdvance` 收 64 位步数；层内另有
 *      128 位步数的推进（PCG 的 2³²/2⁶⁴ 步跳跃、xoshiro 的 2¹²⁸ 步跳跃都要用到）
 *      ⇒ 公共面不暴露 128 位推进，但**层内测试**（白盒）可用它把
 *      "jump(n) ≡ advance(n·步长)" 这条契约逐位验掉。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、stats/generator、stats/internal/xmi_prng
 *  导出:   xm::stats::*（层内引擎接口）
 *  不变量: ① 各引擎的 next 函数不写失败路径（永远成功）；
 *          ② 播种后的状态非全零（避免退化的零状态）
 *  线程:   confined（状态由调用方持有）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W8-L8a：L8 比特层引擎内部接口）
 *      2026-10-22  rev2  补 128 位推进原语（`Pcg64Advance128` /
 *                        `Xoshiro256ppAdvance128`）与 SplitMix64 的推进；
 *                        登记各 kind 的流分离步长常量
 *============================================================================*/
#ifndef XMATH_STATS_INTERNAL_XMI_BITGEN_H
#define XMATH_STATS_INTERNAL_XMI_BITGEN_H

#include "XMath/Core/Status.h"
#include "XMath/Stats/Generator.h"

#include "Stats/Internal/XmI_Layout.hpp"
#include "Stats/Internal/XmI_Prng.hpp"

namespace xm {
namespace stats {

/* ── 流分离步长（各 kind 不同；见 12 篇 §4.3 与本文件 rev2 的说明）───────── */

/// PCG64 / PCG64DXSM 的 `jump` 步长（2³² 步）
/// @note 2¹²⁷ 步（原 PCG 的 jumped 步长）在 2¹²⁸ 周期下只有 **2** 条互不重叠
///       的子流（轨道长度 = 2¹²⁸ / gcd(2¹²⁷, 2¹²⁸) = 2）⇒ 子流 n ≥ 2 必然
///       与子流 n−2 重合 ⇒ 改用 2³² 步（轨道长度 2⁹⁶，n < 2³² 时互不重叠）。
constexpr uint64_t kPcgJumpStride = UINT64_C(1) << 32;

/// PCG64 / PCG64DXSM 的 `long_jump` 步长（2⁶⁴ 步；128 位量）
constexpr uint64_t kPcgLongJumpStrideHi = UINT64_C(1);
/// PCG64 / PCG64DXSM 的 `long_jump` 步长（2⁶⁴ 步；低 64 位恒 0）
constexpr uint64_t kPcgLongJumpStrideLo = UINT64_C(0);

/// xoshiro256++ 的 `jump` 步长（2¹²⁸ 步；128 位量）
constexpr uint64_t kXoshiroJumpStrideHi = UINT64_C(1);
/// xoshiro256++ 的 `jump` 步长（低 64 位恒 0）
constexpr uint64_t kXoshiroJumpStrideLo = UINT64_C(0);

/// Philox-4x64 的 `jump` 步长（4 个 64 位字 = 1 个块）
constexpr uint64_t kPhiloxJumpStride = UINT64_C(4);

/// 熵扩展：把熵（可为空）与派生键混合成 count 个 64 位种子
/// @param[in]  entropy 初始熵（可为空指针）
/// @param[in]  len     entropy 的元素个数
/// @param[in]  spawnKey 派生键（可为空指针）
/// @param[in]  spawnKeyLen spawnKey 的元素个数
/// @param[out] out     输出种子（count 个）
/// @note 相邻种子经 SplitMix64 的最终混合器扩散 ⇒ 差异极大（12 篇 §2.2）
void ExpandEntropy(const uint64_t* entropy, uint32_t len, const uint64_t* spawnKey,
                   uint32_t spawnKeyLen, uint64_t* out, uint32_t count);

/// PCG64 / PCG64DXSM：播种
XmStatus SeedPcg64(XmStatsBitGenerator* bg, const uint64_t* entropy, uint32_t entropyLen);
/// PCG64 / PCG64DXSM：取下一个 64 位字
uint64_t Pcg64Next(XmStatsBitGenerator* bg);
/// PCG64 / PCG64DXSM：按 128 位步数推进（Brown 任意步长法）
void Pcg64Advance128(XmStatsBitGenerator* bg, U128 delta);
/// PCG64 / PCG64DXSM：跳到第 n 条子流（步长 2³²）
void Pcg64Jump(XmStatsBitGenerator* bg, uint64_t n);
/// PCG64 / PCG64DXSM：跳到第 n 条长流（步长 2⁶⁴）
void Pcg64LongJump(XmStatsBitGenerator* bg, uint64_t n);

/// xoshiro256++：播种
XmStatus SeedXoshiro256pp(XmStatsBitGenerator* bg, const uint64_t* entropy,
                           uint32_t entropyLen);
/// xoshiro256++：取下一个 64 位字
uint64_t Xoshiro256ppNext(XmStatsBitGenerator* bg);
/// xoshiro256++：按 64 位步数推进（状态转移矩阵的 GF(2) 幂）
void Xoshiro256ppAdvance(XmStatsBitGenerator* bg, uint64_t delta);
/// xoshiro256++：按 128 位步数推进（状态转移矩阵的 GF(2) 幂）
void Xoshiro256ppAdvance128(XmStatsBitGenerator* bg, U128 delta);
/// xoshiro256++：按 2^log2Steps 步推进（层内对账用）
/// @note 把"官方跳多项式"与"由状态更新导出的转移矩阵"这两条**独立路径**对上：
///       跳跃步长 2¹²⁸ / 2¹⁹² 无法用 64/128 位步数表达 ⇒ 另开一个"按 2 的幂
///       推进"的入口专供对账（不在公共面）。
void Xoshiro256ppAdvancePow2(XmStatsBitGenerator* bg, unsigned int log2Steps);
/// xoshiro256++：跳到第 n 条子流（步长 2¹²⁸）
void Xoshiro256ppJump(XmStatsBitGenerator* bg, uint64_t n);
/// xoshiro256++：跳到第 n 条长流（步长 2¹⁹²）
void Xoshiro256ppLongJump(XmStatsBitGenerator* bg, uint64_t n);

/// Philox-4x64：播种
XmStatus SeedPhilox4x64(XmStatsBitGenerator* bg, const uint64_t* entropy,
                         uint32_t entropyLen);
/// Philox-4x64：取下一个 64 位字
uint64_t Philox4x64Next(XmStatsBitGenerator* bg);
/// Philox-4x64：按字数推进（计数器型 ⇒ 直接改计数器）
void Philox4x64Advance(XmStatsBitGenerator* bg, uint64_t delta);

/// SplitMix64：播种
XmStatus SeedSplitMix64(XmStatsBitGenerator* bg, const uint64_t* entropy,
                         uint32_t entropyLen);
/// SplitMix64：取下一个 64 位字
uint64_t SplitMix64Next(XmStatsBitGenerator* bg);
/// SplitMix64：按步数推进（状态 += delta × gamma）
void SplitMix64Advance(XmStatsBitGenerator* bg, uint64_t delta);

} /* namespace stats */
} /* namespace xm */

#endif /* XMATH_STATS_INTERNAL_XMI_BITGEN_H */
