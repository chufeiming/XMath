/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Pcg64.cpp
 *  模块:   stats（L8 随机数与统计） / generator（PCG 族）
 *  职责:   PCG64（XSL-RR 128/64，兼容档）与 PCG64DXSM（默认档）的状态推进、
 *          输出函数、任意步长推进与子流跳跃
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **两个档位都按上游口径实现（与 NumPy 的 `pcg64.h` 逐位一致）**：
 *      上游 `https://github.com/numpy/numpy/blob/main/numpy/random/src/pcg64/pcg64.h`
 *      里有两个族：
 *        · **PCG64（XSL-RR 128/64）**：状态递推 `state ← state·M128 + inc`
 *          （M128 = 0x2360ED051FC65DA44385DF649FCCF645），**先步进后输出**，
 *          输出 = `rotr64(hi^lo, hi>>58)`（**输出函数里没有乘法**；带乘法的是
 *          64→32 那个变体）。
 *        · **PCG64DXSM（CM 变体）**：状态递推 `state ← state·CM + inc`
 *          （CM = 0xda942042e4dd58b5，高 64 位为 0），**先输出后步进**，
 *          输出 = "双重 xorshift + 乘法"（`lo |= 1; hi ^= hi>>32; hi *= CM;
 *          hi ^= hi>>48; hi *= lo`），取的是**步进前**的状态。
 *      ⚠ **本层 rev3 之前把 DXSM 档错写成"默认 128 位乘子步进 + 步进后输出"**，
 *      且 XSL-RR 的输出多乘了一次 M64 ⇒ 序列合法但**与上游不逐位一致** ⇒
 *      rev3 按上游口径改正（见下"变更"）。
 *      DXSM 的作用是消除 XSL-RR 在超大规模下的低比特碰撞（12 篇 §4.1 纪律 2）。
 *
 *      **播种沿用 pcg-c 的标准序列**：`inc = (initseq << 1) | 1`（恒为奇数 ⇒
 *      流良定义）⇒ 状态 = 0；步进；加 initstate；再步进。本层的 initstate 与
 *      initseq 都由**熵经 SplitMix64 扩散**得到 ⇒ 相邻种子产生差异极大的流。
 *
 *      **任意步长推进用 Brown 的幂算法**（pcg-c `pcg_advance_lcg_128` 同款）：
 *      递推式 `state ← state·M + inc` 的 k 步结果可写成仿射映射
 *      `state_k = A·state_0 + B`，(A, B) 由 delta 的二进制幂累计 ⇒ O(log k)。
 *
 *      **子流跳跃 = 等步长跳跃**：`jump(n)` 等价于"推进 n × 2³² 步" ⇒ 与
 *      公共 `XmStats_BitGenAdvance(n·2³²)` **逐位等价**（12 篇 §6 锚点 5）。
 *      `long_jump(n)` 的步长是 2⁶⁴ 步 ⇒ 与 `jump(n·2³²)` 同义（同一状态）。
 *      ⚠ **步长取 2³² 而不是原 PCG 的 2¹²⁷**：本 LCG 的周期是 2¹²⁸，而"推进
 *      S 步"这个映射的轨道长度 = 2¹²⁸ / gcd(S, 2¹²⁸)；取 S = 2¹²⁷ 时轨道长度
 *      只有 **2** ⇒ 子流 n 与子流 n−2 **必然重合**（确定性碰撞，不是概率性
 *      碰撞）⇒ 与 12 篇 §4.3 的"碰撞概率约 n²·2⁻¹²⁸"直接矛盾。取 S = 2³² 时
 *      轨道长度 = 2⁹⁶ ⇒ n < 2³² 的子流两两不重合，且 n·2³² 仍可用 uint64
 *      表达 ⇒ 公共面可逐位对账。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、stats/generator、stats/internal/xmi_bitgen
 *  导出:   SeedPcg64、Pcg64Next、Pcg64Advance128、Pcg64Jump、Pcg64LongJump
 *  不变量: ① 状态与增量恒为 128 位（模 2¹²⁸ 环绕）；
 *          ② inc 恒为奇数（PCG 的流良定义条件）
 *  线程:   confined（状态由调用方持有）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W8-L8a：L8 PRNG 族 —— PCG64 / PCG64DXSM）
 *      2026-10-22  rev2  增量 `inc` 由 `aux[0..1]` 移入 `state[2..3]`（与 32 位
 *                        字缓存的槽位冲突，见 XmI_Layout.hpp rev2）；推进改为
 *                        128 位原语；跳跃步长由 2¹²⁷ 改为 2³²（理由见说明段）
 *      2026-10-22  rev3  按上游口径改正两个档位：DXSM 档改用廉价乘子 CM 步进
 *                        且"先输出后步进"；XSL-RR 档的输出函数去掉多余的 M64
 *                        乘法 ⇒ 两档与 NumPy `pcg64.h` 逐位一致（理由见说明段）
 *============================================================================*/
#include "XMath/Stats/Generator.h"

#include "Stats/Internal/XmI_BitGen.hpp"
#include "Stats/Internal/XmI_Layout.hpp"
#include "Stats/Internal/XmI_Prng.hpp"

namespace xm {
namespace stats {
namespace {

/// 仿射推进的累乘器与累加项（Brown 任意步长法的中间量）
struct Affine {
    U128 mult;  ///< 乘子项
    U128 plus;  ///< 加法项
};

/// 计算 delta 步的仿射系数 (A, B)：state_k = A·state_0 + B
/// @note 递推 `state ← state·M + inc` 的 k 步闭式；Brown 幂算法（O(log k)）
Affine AffineAdvance(U128 delta, U128 cur_mult, U128 cur_plus)
{
    Affine acc;
    acc.mult = Make128(0ULL, 1ULL);
    acc.plus = Make128(0ULL, 0ULL);
    while ((delta.hi != 0ULL) || (delta.lo != 0ULL)) {
        if ((delta.lo & 1ULL) != 0ULL) {
            acc.mult = Mul128(acc.mult, cur_mult);
            acc.plus = Add128(Mul128(acc.plus, cur_mult), cur_plus);
        }
        cur_plus = Mul128(Add128(cur_mult, Make128(0ULL, 1ULL)), cur_plus);
        cur_mult = Mul128(cur_mult, cur_mult);
        /* 128 位右移一位（低位补零） */
        delta.lo = (delta.lo >> 1) | (delta.hi << 63);
        delta.hi >>= 1;
    }
    return acc;
}

/// 仿射映射作用到状态
U128 ApplyAffine(const Affine& f, U128 state)
{
    return Add128(Mul128(f.mult, state), f.plus);
}

/// 读取当前状态与增量
void PcgLoad(const XmStatsBitGenerator* bg, U128* state, U128* inc)
{
    *state = Make128(bg->state[layout::kPcgStateHi], bg->state[layout::kPcgStateLo]);
    *inc = Make128(bg->state[layout::kPcgIncHi], bg->state[layout::kPcgIncLo]);
}

/// 写回状态
void PcgStore(XmStatsBitGenerator* bg, U128 state)
{
    bg->state[layout::kPcgStateLo] = state.lo;
    bg->state[layout::kPcgStateHi] = state.hi;
}

/// 该 kind 的 LCG 步进乘子（上游口径：DXSM 档用廉价乘子 CM，XSL-RR 档用默认乘子）
/// @param[in] bg 比特发生器（kind 已由公共层校验）
/// @return 128 位乘子
/// @note **DXSM 档必须用廉价乘子**：上游 PCG-DXSM（NumPy 的 `pcg_cm_*`）的状态
///       递推是 `state ← state·CM + inc`（CM = 0xda942042e4dd58b5，高 64 位为 0）
///       ⇒ 若错用默认 128 位乘子，序列虽仍然合法，但**与上游不逐位一致**。
U128 LcgMultiplier(const XmStatsBitGenerator* bg)
{
    if (bg->kind == static_cast<uint8_t>(XM_BITGEN_PCG64DXSM)) {
        return kPcgCheapMultiplier128;
    }
    return kPcgMultiplier;
}

/// DXSM 输出函数（上游 `pcg_output_cm_128_64` / `pcg_cm_random_r` 口径）
/// @param[in] state 状态（**步进前**的状态）
/// @return 64 位输出
/// @note 上游的 DXSM 是"先输出、后步进"（输出取的是**旧**状态）⇒ 本函数只做
///       输出变换，步进由调用方在取到输出之后执行。
uint64_t DxsmOutput(U128 state)
{
    uint64_t hi = state.hi;
    uint64_t lo = state.lo;
    lo |= 1ULL;
    hi ^= hi >> 32;
    hi *= kPcgCheapMultiplier;
    hi ^= hi >> 48;
    hi *= lo;
    return hi;
}

/// XSL-RR 128→64 输出函数（上游 `pcg_output_xsl_rr_128_64` 口径）
/// @param[in] state 状态（**步进后**的状态）
/// @return 64 位输出
/// @note **输出函数里没有乘法**：128→64 的 XSL-RR 是 `rotr64(hi^lo, hi>>58)`；
///       带乘法的是 64→32 的那个变体（`pcg_output_xsl_rr_64_32`）。
uint64_t XslRrOutput(U128 state)
{
    const uint64_t xorshifted = state.hi ^ state.lo;
    const unsigned int rot = static_cast<unsigned int>(state.hi >> 58);
    return Rotr64(xorshifted, rot);
}

/// 按 delta 步推进一次（把 delta 步的仿射映射作用到当前状态）
void PcgApplyDelta(XmStatsBitGenerator* bg, U128 delta)
{
    if ((delta.hi == 0ULL) && (delta.lo == 0ULL)) {
        return;
    }
    U128 state = Make128(0ULL, 0ULL);
    U128 inc = Make128(0ULL, 0ULL);
    PcgLoad(bg, &state, &inc);
    PcgStore(bg, ApplyAffine(AffineAdvance(delta, LcgMultiplier(bg), inc), state));
}

} /* namespace */

XmStatus SeedPcg64(XmStatsBitGenerator* bg, const uint64_t* entropy, uint32_t entropyLen)
{
    uint64_t words[4] = {0ULL, 0ULL, 0ULL, 0ULL};
    ExpandEntropy(entropy, entropyLen, nullptr, 0U, words, 4U);

    const U128 initstate = Make128(words[0], words[1]);
    const U128 initseq = Make128(words[2], words[3]);

    /* inc = (initseq << 1) | 1（恒奇 ⇒ 流良定义） */
    U128 inc;
    inc.hi = (initseq.hi << 1) | (initseq.lo >> 63);
    inc.lo = (initseq.lo << 1) | 1ULL;

    const U128 mult = LcgMultiplier(bg);

    U128 state = Make128(0ULL, 0ULL);
    state = Add128(Mul128(state, mult), inc);
    state = Add128(state, initstate);
    state = Add128(Mul128(state, mult), inc);

    bg->state[layout::kPcgStateLo] = state.lo;
    bg->state[layout::kPcgStateHi] = state.hi;
    bg->state[layout::kPcgIncLo] = inc.lo;
    bg->state[layout::kPcgIncHi] = inc.hi;
    return XM_OK;
}

uint64_t Pcg64Next(XmStatsBitGenerator* bg)
{
    U128 state = Make128(0ULL, 0ULL);
    U128 inc = Make128(0ULL, 0ULL);
    PcgLoad(bg, &state, &inc);

    uint64_t out = 0ULL;
    if (bg->kind == static_cast<uint8_t>(XM_BITGEN_PCG64DXSM)) {
        /* DXSM：上游是"先输出（旧状态）、后步进"，且步进用廉价乘子 CM */
        out = DxsmOutput(state);
        state = Add128(Mul128(state, kPcgCheapMultiplier128), inc);
    } else {
        /* XSL-RR：上游是"先步进（默认乘子）、后输出" */
        state = Add128(Mul128(state, kPcgMultiplier), inc);
        out = XslRrOutput(state);
    }

    PcgStore(bg, state);
    return out;
}

void Pcg64Advance128(XmStatsBitGenerator* bg, U128 delta)
{
    if ((delta.hi == 0ULL) && (delta.lo == 0ULL)) {
        return;
    }
    U128 state = Make128(0ULL, 0ULL);
    U128 inc = Make128(0ULL, 0ULL);
    PcgLoad(bg, &state, &inc);
    PcgStore(bg, ApplyAffine(AffineAdvance(delta, LcgMultiplier(bg), inc), state));
}

void Pcg64Jump(XmStatsBitGenerator* bg, uint64_t n)
{
    if (n == 0ULL) {
        return;
    }
    /* 步长 2³² 步：jump(n) ≡ advance(n·2³² 步)（128 位乘积） */
    U128 delta;
    delta.hi = n >> 32;
    delta.lo = n << 32;
    PcgApplyDelta(bg, delta);
}

void Pcg64LongJump(XmStatsBitGenerator* bg, uint64_t n)
{
    if (n == 0ULL) {
        return;
    }
    /* 步长 2⁶⁴ 步：long_jump(n) ≡ advance(n·2⁶⁴ 步) ≡ jump(n·2³²) */
    U128 delta;
    delta.hi = n;
    delta.lo = 0ULL;
    PcgApplyDelta(bg, delta);
}

} /* namespace stats */
} /* namespace xm */
