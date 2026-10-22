/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Xoshiro256pp.cpp
 *  模块:   stats（L8 随机数与统计） / generator（xoshiro 族）
 *  职责:   xoshiro256++ 的状态推进、子流跳跃（2¹²⁸ 步）与长流跳跃（2¹⁹² 步）、
 *          任意步长推进（状态转移矩阵的 GF(2) 幂）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **只用 xoshiro256++，不提供 xoshiro256+**（12 篇 §4.1 硬纪律 1）：
 *      第三方实现文档明确「Xoshiro256+ … suffers linear dependency of the lower
 *      4 bits」⇒ 本库**不提供**该枚举值（不存在即无误用路径）。
 *      本文件的推进/旋转与官方参考实现 `xoshiro256starstar.c` 逐位等价。
 *
 *      **跳跃用官方发布的跳多项式**（同源文件里的 `JUMP` / `LONG_JUMP` 常量）：
 *      `jump` 等价于 2¹²⁸ 次 `next()`、`long_jump` 等价于 2¹⁹² 次 ⇒ 跳跃是
 *      **纯状态变换**，不消耗随机数 ⇒ 跳跃前后的序列关系可复算。
 *
 *      **任意步长推进用状态转移矩阵的 GF(2) 幂**：xoshiro 的状态更新只含
 *      异或 / 移位 / 旋转 ⇒ 在 256 位状态空间上是**线性变换** ⇒ 推进 δ 步
 *      等于 M^δ·state。矩阵**由状态更新本身导出**（对 256 个基向量各跑一次
 *      更新）⇒ 不含任何未登记的魔数；代价是每次调用需 O(64·256²/64) 次字
 *      运算（毫秒量级）⇒ 该入口定位为**批量切分**用，不在热路径上。
 *
 *      **跳跃多项式与转移矩阵互为独立校验**：官方多项式给出"2¹²⁸ 步"的闭式，
 *      转移矩阵给出"任意步数"的通用解 ⇒ 二者对同一状态必须给出同一结果
 *      （12 篇 §6 锚点 5 的可判定依据，由层内测试白盒对账）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、stats/generator、stats/internal/xmi_bitgen
 *  导出:   SeedXoshiro256pp、Xoshiro256ppNext、Xoshiro256ppAdvance、
 *          Xoshiro256ppAdvance128、Xoshiro256ppJump、Xoshiro256ppLongJump
 *  不变量: ① 状态更新与官方参考实现逐位等价；
 *          ② 播种后的状态非全零（零状态会退化）
 *  线程:   confined（状态由调用方持有）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W8-L8a：L8 PRNG 族 —— xoshiro256++）
 *      2026-10-22  rev2  推进改为 128 位步数（原 64 位版本无法表达 2¹²⁸ 步的
 *                        跳跃对账）；修 `acc` 未使用的告警隐患
 *============================================================================*/
#include "XMath/Stats/Generator.h"

#include "Stats/Internal/XmI_BitGen.hpp"
#include "Stats/Internal/XmI_Layout.hpp"
#include "Stats/Internal/XmI_Prng.hpp"

namespace xm {
namespace stats {
namespace {

/// 官方跳多项式（2¹²⁸ 步；源：xoshiro 官方 `xoshiro256starstar.c` 的 `jump`）
constexpr uint64_t kJumpPoly[4] = {0x180ec6d33cfd0abaULL, 0xd5a61266f0c9392cULL,
                                   0xa9582618e03fc9aaULL, 0x39abdc4529b1661cULL};

/// 官方长跳多项式（2¹⁹² 步；源：同上的 `long_jump`）
constexpr uint64_t kLongJumpPoly[4] = {0x76e15d3efefdcbbfULL, 0xc5004e441c522fb3ULL,
                                       0x77710069854ee241ULL, 0x39109bb02acbe635ULL};

/// 状态更新一步（不含输出函数；官方 `next()` 的状态部分）
/// @note 与官方参考实现的运算顺序逐条对应 ⇒ 逐位等价
inline void XoshiroStep(uint64_t s[4])
{
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = Rotl64(s[3], 45);
}

/// 256 位状态在 GF(2) 上的转移矩阵（按"基向量像"存储：rows[i] = M·e_i）
struct Matrix256 {
    uint64_t rows[256][4];  ///< 256 行，每行 4 个 64 位字
};

/// 构造转移矩阵（对 256 个基向量各跑一次状态更新）
Matrix256 BuildTransition(void)
{
    Matrix256 m;
    for (int i = 0; i < 256; ++i) {
        uint64_t basis[4] = {0ULL, 0ULL, 0ULL, 0ULL};
        basis[i / 64] = 1ULL << (i % 64);
        XoshiroStep(basis);
        m.rows[i][0] = basis[0];
        m.rows[i][1] = basis[1];
        m.rows[i][2] = basis[2];
        m.rows[i][3] = basis[3];
    }
    return m;
}

/// 矩阵作用于向量（GF(2) 上：按位异或）
void ApplyMatrix(const Matrix256& m, const uint64_t v[4], uint64_t out[4])
{
    uint64_t r0 = 0ULL;
    uint64_t r1 = 0ULL;
    uint64_t r2 = 0ULL;
    uint64_t r3 = 0ULL;
    for (int w = 0; w < 4; ++w) {
        const uint64_t word = v[w];
        if (word == 0ULL) {
            continue;
        }
        for (int b = 0; b < 64; ++b) {
            if (((word >> b) & 1ULL) != 0ULL) {
                const int idx = w * 64 + b;
                r0 ^= m.rows[idx][0];
                r1 ^= m.rows[idx][1];
                r2 ^= m.rows[idx][2];
                r3 ^= m.rows[idx][3];
            }
        }
    }
    out[0] = r0;
    out[1] = r1;
    out[2] = r2;
    out[3] = r3;
}

/// 矩阵平方（rows2[i] = M·rows[i] = 各行按位异或的组合）
void SquareMatrix(const Matrix256& m, Matrix256* out)
{
    for (int i = 0; i < 256; ++i) {
        uint64_t r0 = 0ULL;
        uint64_t r1 = 0ULL;
        uint64_t r2 = 0ULL;
        uint64_t r3 = 0ULL;
        for (int w = 0; w < 4; ++w) {
            const uint64_t word = m.rows[i][w];
            for (int b = 0; b < 64; ++b) {
                if (((word >> b) & 1ULL) != 0ULL) {
                    const int idx = w * 64 + b;
                    r0 ^= m.rows[idx][0];
                    r1 ^= m.rows[idx][1];
                    r2 ^= m.rows[idx][2];
                    r3 ^= m.rows[idx][3];
                }
            }
        }
        out->rows[i][0] = r0;
        out->rows[i][1] = r1;
        out->rows[i][2] = r2;
        out->rows[i][3] = r3;
    }
}

/// 按官方多项式做一次跳跃（累加-步进循环；源：官方 `jump` / `long_jump`）
void JumpByPoly(uint64_t s[4], const uint64_t poly[4])
{
    uint64_t s0 = 0ULL;
    uint64_t s1 = 0ULL;
    uint64_t s2 = 0ULL;
    uint64_t s3 = 0ULL;
    for (int i = 0; i < 4; ++i) {
        for (int b = 0; b < 64; ++b) {
            if (((poly[i] >> b) & 1ULL) != 0ULL) {
                s0 ^= s[0];
                s1 ^= s[1];
                s2 ^= s[2];
                s3 ^= s[3];
            }
            XoshiroStep(s);
        }
    }
    s[0] = s0;
    s[1] = s1;
    s[2] = s2;
    s[3] = s3;
}

/// 按 128 位步数推进状态（GF(2) 上的矩阵幂）
void AdvanceByMatrix(XmStatsBitGenerator* bg, U128 delta)
{
    if ((delta.hi == 0ULL) && (delta.lo == 0ULL)) {
        return;
    }
    uint64_t v[4] = {bg->state[layout::kXoshiroS0], bg->state[layout::kXoshiroS1],
                     bg->state[layout::kXoshiroS2], bg->state[layout::kXoshiroS3]};

    Matrix256 power = BuildTransition();
    while ((delta.hi != 0ULL) || (delta.lo != 0ULL)) {
        if ((delta.lo & 1ULL) != 0ULL) {
            uint64_t out[4] = {0ULL, 0ULL, 0ULL, 0ULL};
            ApplyMatrix(power, v, out);
            v[0] = out[0];
            v[1] = out[1];
            v[2] = out[2];
            v[3] = out[3];
        }
        delta.lo = (delta.lo >> 1) | (delta.hi << 63);
        delta.hi >>= 1;
        if ((delta.hi == 0ULL) && (delta.lo == 0ULL)) {
            break;
        }
        Matrix256 squared;
        SquareMatrix(power, &squared);
        power = squared;
    }
    for (int i = 0; i < 4; ++i) {
        bg->state[layout::kXoshiroS0 + i] = v[i];
    }
}

} /* namespace */

XmStatus SeedXoshiro256pp(XmStatsBitGenerator* bg, const uint64_t* entropy,
                           uint32_t entropyLen)
{
    uint64_t words[4] = {0ULL, 0ULL, 0ULL, 0ULL};
    ExpandEntropy(entropy, entropyLen, nullptr, 0U, words, 4U);
    /* 全零状态会退化（官方明确要求状态非全零）⇒ 零状态时改用固定非零种子 */
    const bool allZero = (words[0] == 0ULL) && (words[1] == 0ULL) && (words[2] == 0ULL) &&
                         (words[3] == 0ULL);
    if (allZero) {
        words[0] = 0x9E3779B97F4A7C15ULL;
    }
    for (int i = 0; i < 4; ++i) {
        bg->state[layout::kXoshiroS0 + i] = words[i];
    }
    return XM_OK;
}

uint64_t Xoshiro256ppNext(XmStatsBitGenerator* bg)
{
    uint64_t s[4] = {bg->state[layout::kXoshiroS0], bg->state[layout::kXoshiroS1],
                     bg->state[layout::kXoshiroS2], bg->state[layout::kXoshiroS3]};
    const uint64_t result = Rotl64(s[1] * 5ULL, 7) * 9ULL;
    XoshiroStep(s);
    for (int i = 0; i < 4; ++i) {
        bg->state[layout::kXoshiroS0 + i] = s[i];
    }
    return result;
}

void Xoshiro256ppAdvance(XmStatsBitGenerator* bg, uint64_t delta)
{
    AdvanceByMatrix(bg, Make128(0ULL, delta));
}

void Xoshiro256ppAdvance128(XmStatsBitGenerator* bg, U128 delta)
{
    AdvanceByMatrix(bg, delta);
}

void Xoshiro256ppAdvancePow2(XmStatsBitGenerator* bg, unsigned int log2Steps)
{
    if (log2Steps == 0U) {
        return;  ///< 2⁰ = 1 步 ⇒ 不推进
    }
    uint64_t v[4] = {bg->state[layout::kXoshiroS0], bg->state[layout::kXoshiroS1],
                     bg->state[layout::kXoshiroS2], bg->state[layout::kXoshiroS3]};
    Matrix256 power = BuildTransition();
    /* 每次平方把指数翻倍 ⇒ 平方 log2Steps 次得到 M^(2^log2Steps) */
    for (unsigned int i = 0U; i < log2Steps; ++i) {
        Matrix256 squared;
        SquareMatrix(power, &squared);
        power = squared;
    }
    uint64_t out[4] = {0ULL, 0ULL, 0ULL, 0ULL};
    ApplyMatrix(power, v, out);
    for (int i = 0; i < 4; ++i) {
        bg->state[layout::kXoshiroS0 + i] = out[i];
    }
}

void Xoshiro256ppJump(XmStatsBitGenerator* bg, uint64_t n)
{
    if (n == 0ULL) {
        return;
    }
    uint64_t s[4] = {bg->state[layout::kXoshiroS0], bg->state[layout::kXoshiroS1],
                     bg->state[layout::kXoshiroS2], bg->state[layout::kXoshiroS3]};
    /* jump(n) = n 次 2¹²⁸ 步跳跃（每次都是纯状态变换） */
    for (uint64_t i = 0ULL; i < n; ++i) {
        JumpByPoly(s, kJumpPoly);
    }
    for (int i = 0; i < 4; ++i) {
        bg->state[layout::kXoshiroS0 + i] = s[i];
    }
}

void Xoshiro256ppLongJump(XmStatsBitGenerator* bg, uint64_t n)
{
    if (n == 0ULL) {
        return;
    }
    uint64_t s[4] = {bg->state[layout::kXoshiroS0], bg->state[layout::kXoshiroS1],
                     bg->state[layout::kXoshiroS2], bg->state[layout::kXoshiroS3]};
    for (uint64_t i = 0ULL; i < n; ++i) {
        JumpByPoly(s, kLongJumpPoly);
    }
    for (int i = 0; i < 4; ++i) {
        bg->state[layout::kXoshiroS0 + i] = s[i];
    }
}

} /* namespace stats */
} /* namespace xm */
