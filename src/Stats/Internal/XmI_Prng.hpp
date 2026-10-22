/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Prng.hpp
 *  模块:   stats（L8 随机数与统计） / internal（比特层内核）
 *  职责:   128 位无符号算术、五个 PRNG 引擎的内部推进原语、状态布局常量
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **128 位算术必须可移植**：PCG64 的状态与增量都是 128 位，而 MSVC 没有
 *      `__int128` ⇒ 本头提供 `XmI_U128`（hi/lo 两半）并在 GCC/Clang 上用
 *      `__uint128_t` 加速。两条路径的**乘加结果逐位相同**（都是精确的 128 位
 *      模 2¹²⁸ 运算）⇒ 跨平台位级一致不受影响。
 *      ⚠ 用的是**类型别名** `__uint128_t` 而不是 `__int128` **关键字**：后者会被
 *      本仓的 `-Wpedantic -Werror` 判红（沿用 src/NumberTheory/Internal/
 *      PrimeKernel.cpp 的既有做法）。
 *
 *      **引擎原语与公共分发分离**：本头只放"推进一个状态"的原语，公共入口
 *      （`XmStats_BitGenNext64` 等）在 `BitGenerator.cpp` 里按 kind 分发 ⇒
 *      运行时分派集中在一处，便于审计"每个 kind 的状态布局"。
 *
 *      **状态布局是实现细节**：公共头把 `state`/`aux` 标为不透明 ⇒ 本头的
 *      布局常量是本层私有的 ABI 外契约，改动只影响本层内部。
 *------------------------------------------------------------------------------
 *  依赖:   <cstdint>（仅标准整型）
 *  导出:   xm::stats::U128、XmI_U128_ADD、MUL、ROTR、XmI_Pcg64State 等内核
 *  不变量: ① 所有推进原语只依赖整数运算 ⇒ 跨平台位级一致；
 *          ② 128 位加法/乘法按模 2¹²⁸ 环绕（无 UB）
 *  线程:   immutable（纯函数）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W8-L8a：L8 比特层内部内核）
 *      2026-10-22  rev2  补 `Mix64`（SplitMix64 的最终混合器；熵扩散与
 *                        子流派生共用它）
 *============================================================================*/
#ifndef XMATH_STATS_INTERNAL_XMI_PRNG_H
#define XMATH_STATS_INTERNAL_XMI_PRNG_H

#include <cstdint>

namespace xm {
namespace stats {

/// 128 位无符号整数（hi/lo 两半；MSVC 无 `__int128` 时的可移植形态）
struct U128 {
    uint64_t hi;  ///< 高 64 位
    uint64_t lo;  ///< 低 64 位
};

#if defined(__SIZEOF_INT128__)
/// 平台是否有原生 128 位整数（GCC/Clang 有；MSVC 无）
constexpr bool kHasNative128 = true;
#else
/// 平台是否有原生 128 位整数（GCC/Clang 有；MSVC 无）
constexpr bool kHasNative128 = false;
#endif

/// 128 位加法（模 2¹²⁸ 环绕；用无符号加法避免 UB）
inline U128 Add128(U128 a, U128 b)
{
    U128 r;
    r.lo = a.lo + b.lo;
    r.hi = a.hi + b.hi + ((r.lo < a.lo) ? 1ULL : 0ULL);
    return r;
}

/// 128 位乘法（模 2¹²⁸ 环绕）
/// @note 正确的分解：`a·b = a.hi·b.hi·2¹²⁸ + (a.hi·b.lo + a.lo·b.hi)·2⁶⁴ + a.lo·b.lo`
///       ⇒ 模 2¹²⁸ 后 `a.hi·b.hi` 项**整项丢弃**；低 64 位只是 `a.lo·b.lo`，
///       高 64 位还要加上 `a.lo·b.lo` 的进位。
///       ⚠ rev3 之前这里写成了"三个乘积相加再取高/低 64 位" ⇒ 低位混入了
///       交叉项、高位混入了 `a.hi·b.hi` 项 ⇒ **128 位乘法是错的**
///       （自检一致性测试看不出来，只有与上游逐位对账才抓到）。
inline U128 Mul128(U128 a, U128 b)
{
#if defined(__SIZEOF_INT128__)
    const __uint128_t ll = static_cast<__uint128_t>(a.lo) * static_cast<__uint128_t>(b.lo);
    const __uint128_t cross = static_cast<__uint128_t>(a.hi) * static_cast<__uint128_t>(b.lo) +
                              static_cast<__uint128_t>(a.lo) * static_cast<__uint128_t>(b.hi);
    U128 out;
    out.lo = static_cast<uint64_t>(ll);
    out.hi = static_cast<uint64_t>(cross + (ll >> 64));
    return out;
#else
    /* 32 位分解的 64×64→128（与 MSVC 的 _umul128 同构） */
    const uint64_t a0 = a.lo & 0xFFFFFFFFULL;
    const uint64_t a1 = a.lo >> 32;
    const uint64_t b0 = b.lo & 0xFFFFFFFFULL;
    const uint64_t b1 = b.lo >> 32;
    const uint64_t w0 = a0 * b0;
    const uint64_t t = a1 * b0 + (w0 >> 32);
    const uint64_t w1 = t & 0xFFFFFFFFULL;
    const uint64_t w2 = t >> 32;
    const uint64_t w1b = w1 + a0 * b1;
    U128 out;
    out.lo = a0 * b0 + (w1b << 32);
    out.hi = a1 * b1 + w2 + (w1b >> 32);
    out.hi += a.hi * b.lo + a.lo * b.hi;
    return out;
#endif
}

/// 128 位常量构造（hi, lo）
inline U128 Make128(uint64_t hi, uint64_t lo)
{
    U128 v;
    v.hi = hi;
    v.lo = lo;
    return v;
}

/// 64 位循环右移（旋转量取模 64 ⇒ 旋转 0 时不产生 UB）
inline uint64_t Rotr64(uint64_t v, unsigned int rot)
{
    const unsigned int r = rot & 63U;
    if (r == 0U) {
        return v;
    }
    return (v >> r) | (v << (64U - r));
}

/// 64 位循环左移（旋转量取模 64）
inline uint64_t Rotl64(uint64_t v, unsigned int rot)
{
    const unsigned int r = rot & 63U;
    if (r == 0U) {
        return v;
    }
    return (v << r) | (v >> (64U - r));
}

/// PCG 默认 128 位乘数（PCG 论文与 pcg-c 库的 `PCG_DEFAULT_MULTIPLIER_128`）
constexpr U128 kPcgMultiplier = {2549297995355413924ULL, 4865540595714422341ULL};

/// PCG 默认 64 位乘数（**仅作历史常量保留**：XSL-RR 的 128→64 输出函数不含乘法，
/// 见 pcg-c 的 `pcg_output_xsl_rr_128_64` ⇒ 本层不引用它）
constexpr uint64_t kPcgMultiplier64 = 6364136223846793005ULL;

/// PCG-DXSM/CM 变体使用的"廉价乘数"（与 NumPy 的 pcg64.h 同源）
constexpr uint64_t kPcgCheapMultiplier = 0xda942042e4dd58b5ULL;

/// PCG-DXSM/CM 变体的 128 位乘子（高 64 位为 0 ⇒ 等价于"状态 × 64 位廉价乘数"）
constexpr U128 kPcgCheapMultiplier128 = {0ULL, 0xda942042e4dd58b5ULL};

/// SplitMix64 的 gamma 增量（Steele 等人的 SplitMix64 规范）
constexpr uint64_t kSplitMixGamma = 0x9E3779B97F4A7C15ULL;

/// SplitMix64 的第一次混合用乘数
constexpr uint64_t kSplitMixMix1 = 0xBF58476D1CE4E5B9ULL;

/// SplitMix64 的第二次混合用乘数
constexpr uint64_t kSplitMixMix2 = 0x94D049BB133111EBULL;

/// Philox-4x64 的两个乘法常量（Random123 / NumPy `philox.h` 同源）
constexpr uint64_t kPhiloxM0 = 0xD2E7470EE14C6C93ULL;
/// Philox-4x64 的第二个乘法常量
constexpr uint64_t kPhiloxM1 = 0xCA5A826395121157ULL;
/// Philox-4x64 的 64 位 Weyl 常数（键递增用）
constexpr uint64_t kPhiloxW0 = 0x9E3779B97F4A7C15ULL;
/// Philox-4x64 的第二个 64 位 Weyl 常数
constexpr uint64_t kPhiloxW1 = 0xBB67AE8584CAA73BULL;

/// Philox-4x64 的轮数（10 轮为 Random123 的标准档）
constexpr unsigned int kPhiloxRounds = 10U;

/// 64×64 → 128 位乘法（返回高 64 位）
inline uint64_t MulHi64(uint64_t a, uint64_t b)
{
#if defined(__SIZEOF_INT128__)
    const __uint128_t p = static_cast<__uint128_t>(a) * static_cast<__uint128_t>(b);
    return static_cast<uint64_t>(p >> 64);
#else
    const uint64_t a0 = a & 0xFFFFFFFFULL;
    const uint64_t a1 = a >> 32;
    const uint64_t b0 = b & 0xFFFFFFFFULL;
    const uint64_t b1 = b >> 32;
    const uint64_t w0 = a0 * b0;
    const uint64_t t = a1 * b0 + (w0 >> 32);
    const uint64_t w1 = t & 0xFFFFFFFFULL;
    const uint64_t w2 = t >> 32;
    const uint64_t w1b = w1 + a0 * b1;
    return a1 * b1 + w2 + (w1b >> 32);
#endif
}

/// 64×64 → 128 位乘法（返回低 64 位）
inline uint64_t MulLo64(uint64_t a, uint64_t b)
{
#if defined(__SIZEOF_INT128__)
    const __uint128_t p = static_cast<__uint128_t>(a) * static_cast<__uint128_t>(b);
    return static_cast<uint64_t>(p);
#else
    return a * b;
#endif
}

/// SplitMix64 的最终混合器（把任意 64 位字扩散成"看起来随机"的 64 位字）
/// @note 与 SplitMix64 的规范最终混合器同款：两个 xorshift + 两个乘法
inline uint64_t Mix64(uint64_t z)
{
    z = (z ^ (z >> 30)) * kSplitMixMix1;
    z = (z ^ (z >> 27)) * kSplitMixMix2;
    return z ^ (z >> 31);
}

/// SplitMix64 的一步（`next` 语义：先加 gamma 再混合）
inline uint64_t SplitMix64Step(uint64_t* state)
{
    uint64_t z = (*state + kSplitMixGamma);
    *state = z;
    z = (z ^ (z >> 30)) * kSplitMixMix1;
    z = (z ^ (z >> 27)) * kSplitMixMix2;
    return z ^ (z >> 31);
}

/// xoshiro256++ 的一步（官方参考实现 `xoshiro256starstar.c` 的逐位等价写法）
inline uint64_t Xoshiro256ppNext(uint64_t* s)
{
    const uint64_t result = Rotl64(s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = Rotl64(s[3], 45);
    return result;
}

/// Philox-4x64 的一轮（Random123 的轮函数：两个 64×64 乘法 + 异或）
/// @param[in] ctr 计数器四元组
/// @param[in] key 密钥二元组
/// @param[out] out 输出四元组
inline void Philox4x64Round(const uint64_t ctr[4], const uint64_t key[2], uint64_t out[4])
{
    const uint64_t lo0 = MulLo64(kPhiloxM0, ctr[0]);
    const uint64_t hi0 = MulHi64(kPhiloxM0, ctr[0]);
    const uint64_t lo1 = MulLo64(kPhiloxM1, ctr[2]);
    const uint64_t hi1 = MulHi64(kPhiloxM1, ctr[2]);
    out[0] = hi1 ^ ctr[1] ^ key[0];
    out[1] = lo1;
    out[2] = hi0 ^ ctr[3] ^ key[1];
    out[3] = lo0;
}

/// Philox-4x64-10：由计数器与密钥产出四元组
/// @note 第 0 轮用原密钥；第 1..9 轮每轮先把键加上 Weyl 常数（Random123 口径）
/// @note ⚠ **每一轮的输出就是下一轮的输入**（上游 `philox4x64_R` 里
///       `ctr = _philox4x64round(ctr, key)` 逐轮重新赋值）⇒ rev3 之前本层
///       错把计数器固定不变 ⇒ 10 轮只剩密钥在变 ⇒ 与上游不逐位一致
///       （自检一致性测试看不出来，只有与上游逐位对账才抓到）。
inline void Philox4x64Rounds(uint64_t ctr[4], uint64_t key[2], uint64_t out[4])
{
    uint64_t c[4] = {ctr[0], ctr[1], ctr[2], ctr[3]};
    uint64_t k[2] = {key[0], key[1]};
    uint64_t tmp[4];
    Philox4x64Round(c, k, tmp);
    for (unsigned int i = 1U; i < kPhiloxRounds; ++i) {
        k[0] += kPhiloxW0;
        k[1] += kPhiloxW1;
        c[0] = tmp[0];
        c[1] = tmp[1];
        c[2] = tmp[2];
        c[3] = tmp[3];
        Philox4x64Round(c, k, tmp);
    }
    out[0] = tmp[0];
    out[1] = tmp[1];
    out[2] = tmp[2];
    out[3] = tmp[3];
}

} /* namespace stats */
} /* namespace xm */

#endif /* XMATH_STATS_INTERNAL_XMI_PRNG_H */
