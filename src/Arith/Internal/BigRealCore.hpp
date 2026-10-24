/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BigRealCore.hpp
 *  模块:   arith（L0 精确与任意精度算术） / internal（多精度实数的共享数值内核）
 *  职责:   XmBigReal 的帧模型、位操作原语（移位 / 位提取 / 舍入落位）与算术帧构造
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 不重写 limb 算术**：加减乘除一律经既有的 `XmI_BigInt*Mag` 内核
 *      （声明在 `src/Arith/Internal/Types.hpp`，实现在
 *      `src/Arith/Backend/BigIntBuiltin.cpp`）⇒ 本头**只补位操作**（移位、位
 *      提取、舍入落位）。理由：既有内核未暴露移位原语，而实数的「对齐」与「舍入」
 *      离不开移位；04 篇 §6 锚点 24 的「共享助手只许一份」针对的是**算术内核**，
 *      位操作不构成第二份 limb 算术。
 *
 *      **R2 帧模型把「对齐」与「舍入」分开**：工作帧 =（整数尾数 + 帧 LSB 指数 +
 *      残差符号）。尾数是**精确**的（对齐时被截掉的部分只记在残差里），残差只记
 *      符号与「幅度 < 2^lsbExp」这一界 ⇒ 舍入决策（就近取偶 / 向零 / 定向）只需
 *      「保护位 + 粘滞位 + 残差符号」三者，与 MPFR 的判定口径一致。
 *
 *      **R3 保护位把残差钉在半个 ulp 之下**：对齐时把幅值较大的操作数**左移 G 位**
 *      再进帧 ⇒ 帧的 LSB 落在结果网格之下 G 位 ⇒ 截断残差 < 2^lsbExp ≤ 半 ulp
 *      ⇒ 「恰在中点」的判定不会被残差破坏（否则中点会被误判成「略大于中点」）。
 *
 *      **R4 帧的尾数是幅值**：符号由调用方另行承担 ⇒ 帧内不出现负数 ⇒ 加减只
 *      需要「同号相加」与「大减小」两条路径。
 *
 *      **R5 误差界的两项来自两个不同的地方**（2026-10-24 rev2，M2 整改）：①
 *      **对齐残差** = `2^frame.lsbExp`（把两个操作数对齐到同一 LSB 时，被截断的
 *      那一侧丢掉的量；它**真实存在**，不可省略）；② **末步舍入** = `k·ulp_p(结果)`
 *      （`k` = ½ 或 1，见 `XmI_RoundFactor`）。两项**相加**才是总上界 ⇒ 只给
 *      「0.5·ulp」会**漏掉**第 ① 项（那是假陈述）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、arith/bigreal（类型别名与枚举）、arith/internal/types
 *  导出:   xm::arith 命名空间内的帧模型、位操作原语与算术帧构造助手
 *  不变量: 帧的尾数恒为非负幅值；残差幅度恒 < 2^lsbExp；帧的尾数缓冲由持有者独占
 *  线程:   confined（函数本身无状态；写入的帧由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（W-L1：L0-Arith 多精度实数的共享数值内核）
 *      2026-10-24  rev2  M2 整改：补 `XmI_RoundFactor`（末步舍入的 ulp 因子）
 *                    与 R5（误差界的两项口径）；`XmI_BigRealMakeRep` 显式置
 *                    `degraded = 0`（降级留痕是值的历史，构造点不继承）
 *============================================================================*/
#ifndef XMATH_ARITH_INTERNAL_BIGREALCORE_H
#define XMATH_ARITH_INTERNAL_BIGREALCORE_H

#include <stdint.h>

#include "XMath/Arith/BigReal.h"
#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"

#include "Arith/Internal/Types.hpp"

namespace xm {
namespace arith {

/// 保护位数（帧内低位保留的额外位数）：3
/// @note 取 3 的理由：截断残差 < 2^lsbExp，而 ulp = 2^(lsbExp+G) ⇒ 残差 < ulp/8
///       ⇒ 残差**永远**不足以把「恰在中点」推成「略大于中点」（R3）。
constexpr int32_t kXmIBigRealGuardBits = 3;

/// 帧内工作缓冲的字数上限（64 位字）：4
/// @note 上界 = 2 × 53 位 + 余量（乘积与除法分子各需 ≤ 107 位 ⇒ 2 字）⇒ 4 字留足。
constexpr int32_t kXmIBigRealFrameWords = 4;

/// 舍入方向（**幅值**意义下；符号由调用方另行处理）
enum XmI_BigRealDir {
    XM_I_BIGREAL_DIR_NEAREST = 0, ///< 就近（恰在中点时取偶）
    XM_I_BIGREAL_DIR_DOWN    = 1, ///< 幅值向下（等价于「向零」）
    XM_I_BIGREAL_DIR_UP      = 2  ///< 幅值向上（等价于「远离零」）
};

/// 舍入模式 ⇒ **末步舍入**的误差上界因子（以结果网格的 ulp 为单位）
/// @param[in] rnd 舍入模式（XM_RND_* 之一）
/// @return 就近取整给 0.5（实际界是 ½·ulp）；定向模式给 1.0（实际界是 1·ulp）
/// @note 「就近」在**恰在半 ulp** 上取偶 ⇒ 误差**恰为** ½·ulp ⇒ 0.5 既是上界又
///       是最紧的常数；定向模式恒可差一个整 ulp ⇒ 给 1.0。
/// @note 这只是**末步**舍入的因子：**对齐时的截断残差**是**另一项**（两项相加
///       才是总上界，见 `BigReal.h` 的误差界口径）。
inline double XmI_RoundFactor(XmRnd rnd)
{
    return (rnd == XM_RND_NEAREST_EVEN) ? 0.5 : 1.0;
}

/// 工作帧：整数尾数 + 帧 LSB 指数 + 残差符号
struct XmI_BigRealFrame {
    XmBigIntRep mag;    ///< 帧内整数尾数（**幅值**；所有权归持有者）
    int64_t lsbExp;     ///< 帧内 LSB 的二进制指数：值 ≈ mag × 2^lsbExp
    int8_t resSign;     ///< 残差符号（-1 / 0 / +1）；残差幅度 < 2^lsbExp
};

/// 舍入产出：p 位尾数 + 二进制指数 + 是否未发生舍入
struct XmI_BigRealRounded {
    XmBigIntRep mag; ///< p 位尾数（规范化：最高位为 1；零时为空尾数）
    int64_t exp2;    ///< 二进制指数：值 = mag × 2^(exp2 - prec)
    bool exact;      ///< 是否**未发生任何舍入**（⇒ 结果可判定为精确）
};

/* ── 帧与尾数的基础操作 ──────────────────────────────────────────────────── */

/// 帧初始化（空尾数；不分配）
inline void XmI_BigRealFrameInit(XmI_BigRealFrame* f)
{
    f->mag = XmI_BigIntEmptyRep();
    f->lsbExp = 0;
    f->resSign = 0;
}

/// 帧释放（归还尾数缓冲）
inline void XmI_BigRealFrameReset(XmI_BigRealFrame* f)
{
    if (f == nullptr) {
        return;
    }
    XmI_BigIntReset(&f->mag);
    f->lsbExp = 0;
    f->resSign = 0;
}

/// 帧接管一个尾数（所有权转移）
inline void XmI_BigRealFrameAdopt(XmI_BigRealFrame* f, XmBigIntRep* mag, int64_t lsbExp,
                                  int8_t resSign)
{
    XmI_BigIntMove(&f->mag, mag);
    f->lsbExp = lsbExp;
    f->resSign = resSign;
}

/// 舍入产出初始化（**不释放**任何缓冲：仅置空）
/// @note 与 `XmI_BigRealRoundedReset` 的区别：Reset 会 `free` 尾数缓冲，
///       **只能**用于已持有缓冲的对象；对未初始化的对象调用会释放野指针。
inline void XmI_BigRealRoundedInit(XmI_BigRealRounded* r)
{
    if (r == nullptr) {
        return;
    }
    r->mag = XmI_BigIntEmptyRep();
    r->exp2 = 0;
    r->exact = false;
}

/// 舍入产出释放
inline void XmI_BigRealRoundedReset(XmI_BigRealRounded* r)
{
    if (r == nullptr) {
        return;
    }
    XmI_BigIntReset(&r->mag);
    r->exp2 = 0;
    r->exact = false;
}

/// 分配 nwords 个字的尾数并置为给定幅值（单字值）
inline XmStatus XmI_BigRealMakeMagU64(uint64_t value, int32_t nwords, XmBigIntRep* rep)
{
    const XmStatus st = XmI_BigIntAlloc(nwords, rep);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    rep->limbs[0] = value;
    rep->sign = 1;
    return XM_OK;
}

/// 复制尾数到 nwords 个字的新缓冲（高位补零；sign 置 1）
inline XmStatus XmI_BigRealCopyMag(const XmBigIntRep* src, int32_t nwords, XmBigIntRep* dst)
{
    const XmStatus st = XmI_BigIntAlloc(nwords, dst);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int32_t n = (src->nlimbs < nwords) ? src->nlimbs : nwords;
    for (int32_t i = 0; i < n; ++i) {
        dst->limbs[i] = src->limbs[i];
    }
    dst->sign = 1;
    return XM_OK;
}

/* ── 位操作原语（既有内核未暴露移位，故在此补齐；R1）────────────────────── */

/// 取尾数的第 bit 位（0 = 最低位；越界返回 false）
inline bool XmI_BigRealBitAt(const XmBigIntRep* rep, int32_t bit)
{
    if ((rep == nullptr) || (bit < 0) || (bit >= rep->nlimbs * 64)) {
        return false;
    }
    return ((rep->limbs[bit / 64] >> (bit % 64)) & 1ULL) != 0ULL;
}

/// 尾数的低位区间 [0, count-1] 内是否有任一位非零（count ≤ 0 ⇒ false）
inline bool XmI_BigRealAnyLowBits(const XmBigIntRep* rep, int32_t count)
{
    if ((rep == nullptr) || (count <= 0)) {
        return false;
    }
    const int32_t words = (count + 63) / 64;
    for (int32_t i = 0; i < words; ++i) {
        uint64_t word = rep->limbs[i];
        if (i == (words - 1)) {
            const int32_t rest = count % 64;
            if (rest != 0) {
                word &= (1ULL << rest) - 1ULL; /* 只看区间内的位 */
            }
        }
        if (word != 0ULL) {
            return true;
        }
    }
    return false;
}

/// 取大尾数的**最高 prec+1 位**（右对齐到低位；用于 BigInt → 实数的转换）
/// @param[in]  src    大尾数（幅值；LSB 在字 0）
/// @param[in]  nbits  src 的有效位数（须 > prec）
/// @param[in]  prec   目标精度（位，≥ 2）
/// @param[out] dst    取出的高位（prec+1 位；**新分配**，调用方负责释放）
/// @param[out] sticky 被丢弃部分（保护位以下）是否非零
/// @return XM_OK 成功；XM_OOM 分配失败。
/// @note **为什么要单独抽这一段**：帧缓冲只有 4 个字（256 位）⇒ 大尾数
///       （最多 65536 位）无法整体进帧 ⇒ 只能取高位 + 粘滞位，
///       由 `XmI_BigRealRoundFrame` 按同一套舍入口径判（不重复实现舍入）：
///       取出的高位是 **prec+1 位** ⇒ 内核的「保护位」恰是它的最低位。
inline XmStatus XmI_BigRealTopBits(const XmBigIntRep* src, int32_t nbits, int32_t prec,
                                   XmBigIntRep* dst, bool* sticky)
{
    if ((src == nullptr) || (dst == nullptr) || (sticky == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (nbits <= prec) {
        return XM_BAD_PARAM;
    }
    const int32_t dropped = nbits - prec - 1; /* 丢弃的位数（≥ 0） */
    const int32_t wordIdx = dropped / 64;
    const int32_t bitOff = dropped % 64;
    const int32_t words = (prec + 1 + 63) / 64;

    /* ① 粘滞位（被丢弃部分里、保护位以下是否非零；在被移走之前判定） */
    bool anyLow = false;
    for (int32_t i = 0; i < wordIdx; ++i) {
        if (src->limbs[i] != 0ULL) {
            anyLow = true;
            break;
        }
    }
    if (!anyLow && (bitOff > 1)) {
        const uint64_t mask = (1ULL << (bitOff - 1)) - 1ULL;
        if ((src->limbs[wordIdx] & mask) != 0ULL) {
            anyLow = true;
        }
    }
    *sticky = anyLow;

    /* ② 取高位（dst 的字 0 是最低位 ⇒ 与 src 的字序一致） */
    const XmStatus st = XmI_BigIntAlloc(words, dst);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t j = 0; j < words; ++j) {
        const int32_t lo = wordIdx + j;
        const int32_t hi = lo + 1;
        const uint64_t lowWord = (lo < src->nlimbs) ? src->limbs[lo] : 0ULL;
        const uint64_t highWord = (hi < src->nlimbs) ? src->limbs[hi] : 0ULL;
        if (bitOff == 0) {
            dst->limbs[j] = lowWord;
        } else {
            dst->limbs[j] = (lowWord >> bitOff) | (highWord << (64 - bitOff));
        }
    }
    dst->sign = 1;
    return XM_OK;
}

/// 尾数左移 bits 位（就地）
/// @note **调用方保证高位不丢失**（移出的位必须为零）；否则结果是错的。
inline void XmI_BigRealShiftLeft(XmBigIntRep* rep, int32_t bits)
{
    if ((rep == nullptr) || (bits <= 0)) {
        return;
    }
    const int32_t wordShift = bits / 64;
    const int32_t bitShift = bits % 64;
    if (wordShift >= rep->nlimbs) {
        /* 整体移空：结果为零（高位丢失由调用方负责排除） */
        for (int32_t i = 0; i < rep->nlimbs; ++i) {
            rep->limbs[i] = 0ULL;
        }
        return;
    }
    for (int32_t i = rep->nlimbs - 1; i >= wordShift; --i) {
        uint64_t w = rep->limbs[i - wordShift] << bitShift;
        if ((bitShift != 0) && ((i - wordShift - 1) >= 0)) {
            w |= rep->limbs[i - wordShift - 1] >> (64 - bitShift);
        }
        rep->limbs[i] = w;
    }
    for (int32_t i = 0; i < wordShift; ++i) {
        rep->limbs[i] = 0ULL;
    }
}

/// 尾数右移 bits 位（就地）；sticky 输出被移出的位是否非零
inline void XmI_BigRealShiftRightSticky(XmBigIntRep* rep, int32_t bits, bool* sticky)
{
    if ((rep == nullptr) || (bits <= 0)) {
        return;
    }
    const int32_t n = rep->nlimbs;
    const int32_t wordShift = bits / 64;
    const int32_t bitShift = bits % 64;

    /* ① 粘滞位：被移出的位里只要有一位是 1，就把残差记成「非零」
     *   ⚠ **移出的是「低位」**：右移丢的是尾数的**低位** ⇒ 粘滞位必须查**低位**。
     *   （2026-10-24 rev3 修：原实现在「部分移出」分支查的是**高位**
     *   （`& ~mask`）⇒ 粘滞位实际判的是「被保留部分非零」⇒ 取整的「有无小数」
     *   判定与加法的残差符号都会取错 ⇒ `ToBigInt(6.0, AWAY_FROM_ZERO)` 给 7。） */
    for (int32_t i = 0; i < n; ++i) {
        const int32_t lo = i * 64;
        const int32_t hi = lo + 63;
        if (hi < bits) {
            /* 整字被移出 ⇒ 该字非零即有残差 */
            if (rep->limbs[i] != 0ULL) {
                *sticky = true;
            }
        } else if (lo < bits) {
            /* 部分移出：移出的是本字的**低 `keep` 位**（1..63 位） */
            const int32_t keep = bits - lo;
            const uint64_t mask = (1ULL << keep) - 1ULL;
            if ((rep->limbs[i] & mask) != 0ULL) {
                *sticky = true;
            }
        }
    }

    /* ② 字搬移（右移 ⇒ **源下标更大**；从低往高搬，避免覆盖源） */
    if (wordShift > 0) {
        const int32_t keep = (n > wordShift) ? (n - wordShift) : 0;
        for (int32_t i = 0; i < keep; ++i) {
            rep->limbs[i] = rep->limbs[i + wordShift];
        }
        for (int32_t i = keep; i < n; ++i) {
            rep->limbs[i] = 0ULL;
        }
    }

    /* ③ 位搬移（源字 i+1 尚未被改写 ⇒ 从低往高搬） */
    if (bitShift != 0) {
        for (int32_t i = 0; i + 1 < n; ++i) {
            rep->limbs[i] = (rep->limbs[i] >> bitShift) | (rep->limbs[i + 1] << (64 - bitShift));
        }
        rep->limbs[n - 1] = rep->limbs[n - 1] >> bitShift;
    }
}

/// 复制尾数并右移 bits 位到新缓冲（dst 取 nwords 个字）；sticky 输出被移出的位
inline XmStatus XmI_BigRealCopyShiftRight(const XmBigIntRep* src, int32_t bits, int32_t nwords,
                                           XmBigIntRep* dst, bool* sticky)
{
    XmBigIntRep tmp = XmI_BigIntEmptyRep();
    const XmStatus st = XmI_BigRealCopyMag(src, nwords, &tmp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigRealShiftRightSticky(&tmp, bits, sticky);
    XmI_BigIntMove(dst, &tmp);
    return XM_OK;
}

/* ── 算术帧构造（加减乘除；算术内核一律复用既有实现，R1）───────────────── */

/// 幅值加帧：|a| + |b|（两个操作数**已对齐到同一精度 p**：尾数都是 p 位）
/// @param[in]  aLsb  a 的帧内 LSB 指数
/// @param[in]  bLsb  b 的帧内 LSB 指数
/// @param[out] out   输出帧（尾数 = 精确的和；残差 = 0）
inline XmStatus XmI_BigRealAddFrame(const XmBigIntRep* a, int64_t aLsb, const XmBigIntRep* b,
                                     int64_t bLsb, XmI_BigRealFrame* out)
{
    const int64_t ls = (aLsb >= bLsb) ? aLsb : bLsb;
    const int64_t frameLsb = ls - kXmIBigRealGuardBits;

    XmBigIntRep big = XmI_BigIntEmptyRep();
    XmBigIntRep small = XmI_BigIntEmptyRep();
    XmBigIntRep sum = XmI_BigIntEmptyRep();
    XmStatus st = XmI_BigRealCopyMag(a, kXmIBigRealFrameWords, &big);
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigRealCopyMag(b, kXmIBigRealFrameWords, &small);
    }
    if (!XM_SUCCEEDED(st)) {
        XmI_BigIntReset(&big);
        XmI_BigIntReset(&small);
        return st;
    }

    /* 幅值较大的那个进帧时左移 G 位（保护位，R3） */
    const bool aIsBig = (aLsb >= bLsb);
    XmBigIntRep* bigRep = aIsBig ? &big : &small;
    XmBigIntRep* smallRep = aIsBig ? &small : &big;
    const int64_t bigLsb = aIsBig ? aLsb : bLsb;
    const int64_t smallLsb = aIsBig ? bLsb : aLsb;
    XmI_BigRealShiftLeft(bigRep, kXmIBigRealGuardBits);

    /* 小的那个右移 d 位（d = 大 LSB − 小 LSB）；d ≤ G 时**不截断** */
    const int64_t d = bigLsb - smallLsb;
    bool sticky = false;
    if (d > kXmIBigRealGuardBits) {
        XmI_BigRealShiftRightSticky(smallRep, static_cast<int32_t>(d - kXmIBigRealGuardBits),
                                     &sticky);
    } else if (d < kXmIBigRealGuardBits) {
        XmI_BigRealShiftLeft(smallRep, static_cast<int32_t>(kXmIBigRealGuardBits - d));
    }

    st = XmI_BigIntAddMag(bigRep, smallRep, &sum);
    XmI_BigIntReset(&big);
    XmI_BigIntReset(&small);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigRealFrameAdopt(out, &sum, frameLsb, sticky ? 1 : 0);
    return XM_OK;
}

/// 幅值减帧：|a| − |b|（**要求 |a| ≥ |b|**；两个操作数已对齐到同一精度 p）
/// @note 残差的符号是 **−**：被减数不变、减数被截断 ⇒ 真值比帧值**小**。
inline XmStatus XmI_BigRealSubFrame(const XmBigIntRep* a, int64_t aLsb, const XmBigIntRep* b,
                                     int64_t bLsb, XmI_BigRealFrame* out)
{
    const int64_t ls = (aLsb >= bLsb) ? aLsb : bLsb;
    const int64_t frameLsb = ls - kXmIBigRealGuardBits;

    XmBigIntRep big = XmI_BigIntEmptyRep();
    XmBigIntRep small = XmI_BigIntEmptyRep();
    XmBigIntRep diff = XmI_BigIntEmptyRep();
    XmStatus st = XmI_BigRealCopyMag(a, kXmIBigRealFrameWords, &big);
    if (XM_SUCCEEDED(st)) {
        st = XmI_BigRealCopyMag(b, kXmIBigRealFrameWords, &small);
    }
    if (!XM_SUCCEEDED(st)) {
        XmI_BigIntReset(&big);
        XmI_BigIntReset(&small);
        return st;
    }

    const bool aIsBig = (aLsb >= bLsb);
    XmBigIntRep* bigRep = aIsBig ? &big : &small;
    XmBigIntRep* smallRep = aIsBig ? &small : &big;
    const int64_t bigLsb = aIsBig ? aLsb : bLsb;
    const int64_t smallLsb = aIsBig ? bLsb : aLsb;
    XmI_BigRealShiftLeft(bigRep, kXmIBigRealGuardBits);

    const int64_t d = bigLsb - smallLsb;
    bool sticky = false;
    if (d > kXmIBigRealGuardBits) {
        XmI_BigRealShiftRightSticky(smallRep, static_cast<int32_t>(d - kXmIBigRealGuardBits),
                                     &sticky);
    } else if (d < kXmIBigRealGuardBits) {
        XmI_BigRealShiftLeft(smallRep, static_cast<int32_t>(kXmIBigRealGuardBits - d));
    }

    st = XmI_BigIntSubMag(bigRep, smallRep, &diff);
    XmI_BigIntReset(&big);
    XmI_BigIntReset(&small);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigRealFrameAdopt(out, &diff, frameLsb, sticky ? -1 : 0);
    return XM_OK;
}

/// 乘帧：|a| × |b|（精确；残差恒 0）
inline XmStatus XmI_BigRealMulFrame(const XmBigIntRep* a, int64_t aLsb, const XmBigIntRep* b,
                                     int64_t bLsb, XmI_BigRealFrame* out)
{
    XmBigIntRep prod = XmI_BigIntEmptyRep();
    const XmStatus st = XmI_BigIntMulMag(a, b, &prod);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigRealFrameAdopt(out, &prod, aLsb + bLsb, 0);
    return XM_OK;
}

/// 除帧：|a| / |b| 的精确长除法（商的帧内整数部分至少 prec+2 位；残差 ≥ 0）
/// @param[in]  prec 目标精度（位）；用于决定被除数的左移量
/// @note 商的帧内 LSB = aLsb − bLsb − s（s = 左移量）；余数非零 ⇒ 残差为 **+**。
inline XmStatus XmI_BigRealDivFrame(const XmBigIntRep* a, int64_t aLsb, const XmBigIntRep* b,
                                     int64_t bLsb, int32_t prec, XmI_BigRealFrame* out)
{
    const int32_t la = XmI_BigIntBitLength(a);
    const int32_t lb = XmI_BigIntBitLength(b);
    if ((la == 0) || (lb == 0)) {
        return XM_DOMAIN; /* 除数为零：值域外（调用方须先判） */
    }
    /* 左移量：使商的整数部分至少 prec+2 位（且不为负） */
    int32_t shift = prec + 1 + lb - la;
    if (shift < 0) {
        shift = 0;
    }

    XmBigIntRep num = XmI_BigIntEmptyRep();
    XmBigIntRep quot = XmI_BigIntEmptyRep();
    XmBigIntRep rem = XmI_BigIntEmptyRep();
    XmStatus st = XmI_BigRealCopyMag(a, kXmIBigRealFrameWords, &num);
    if (XM_SUCCEEDED(st)) {
        XmI_BigRealShiftLeft(&num, shift);
        st = XmI_BigIntDivModMag(&num, b, &quot, &rem);
    }
    XmI_BigIntReset(&num);
    if (!XM_SUCCEEDED(st)) {
        XmI_BigIntReset(&quot);
        XmI_BigIntReset(&rem);
        return st;
    }
    const bool sticky = (XmI_BigIntBitLength(&rem) != 0);
    XmI_BigIntReset(&rem);
    XmI_BigRealFrameAdopt(out, &quot, aLsb - bLsb - shift, sticky ? 1 : 0);
    return XM_OK;
}

/// 幅值比较：-1 / 0 / +1（按数学值；两个操作数可以精度不同）
inline int32_t XmI_BigRealCmpMag(const XmBigIntRep* a, int64_t aLsb, int32_t aPrec,
                                 const XmBigIntRep* b, int64_t bLsb, int32_t bPrec)
{
    const int64_t ta = aLsb + aPrec; /* 幅值的「最高位指数 + 1」 */
    const int64_t tb = bLsb + bPrec;
    if (ta != tb) {
        return (ta > tb) ? 1 : -1;
    }
    /* 同一数量级 ⇒ 对齐到公共 LSB 后逐字比较 */
    const int64_t common = (aLsb < bLsb) ? aLsb : bLsb;
    const int32_t shiftA = static_cast<int32_t>(aLsb - common);
    const int32_t shiftB = static_cast<int32_t>(bLsb - common);
    const int32_t words = kXmIBigRealFrameWords;
    XmBigIntRep ma = XmI_BigIntEmptyRep();
    XmBigIntRep mb = XmI_BigIntEmptyRep();
    if (!XM_SUCCEEDED(XmI_BigRealCopyMag(a, words, &ma))) {
        XmI_BigIntReset(&mb);
        return 0;
    }
    if (!XM_SUCCEEDED(XmI_BigRealCopyMag(b, words, &mb))) {
        XmI_BigIntReset(&ma);
        return 0;
    }
    XmI_BigRealShiftLeft(&ma, shiftA);
    XmI_BigRealShiftLeft(&mb, shiftB);
    const int32_t cmp = XmI_BigIntCmpMag(&ma, &mb);
    XmI_BigIntReset(&ma);
    XmI_BigIntReset(&mb);
    return cmp;
}

/* ── 舍入（本层的核心判定；口径与 MPFR 一致）─────────────────────────────── */
/// 把帧舍入到 prec 位（按方向 dir；幅值意义下）
/// @param[in]  frame 工作帧（尾数 + 残差）
/// @param[in]  prec  目标精度（位，≥ 2）
/// @param[in]  dir   舍入方向（幅值意义）
/// @param[out] out   舍入产出（尾数已按 prec 规范化；零时尾数为空）
inline XmStatus XmI_BigRealRoundFrame(const XmI_BigRealFrame* frame, int32_t prec,
                                       XmI_BigRealDir dir, XmI_BigRealRounded* out)
{
    XmI_BigRealRoundedReset(out);

    const int32_t nbits = XmI_BigIntBitLength(&frame->mag);
    if (nbits == 0) {
        /* 零值（或下溢成零）：没有尾数，也没有舍入发生（除非残差非零） */
        out->exact = (frame->resSign == 0);
        return XM_OK;
    }

    int32_t k = nbits - prec; /* 要丢弃的位数 */
    bool guard = false;
    bool restNonZero = false;
    if (k > 0) {
        guard = XmI_BigRealBitAt(&frame->mag, k - 1);
        restNonZero = XmI_BigRealAnyLowBits(&frame->mag, k - 1);
    } else {
        k = 0;
    }
    const bool droppedNonZero = guard || restNonZero || (frame->resSign != 0);

    bool inc = false;
    if (dir == XM_I_BIGREAL_DIR_DOWN) {
        inc = false;
    } else if (dir == XM_I_BIGREAL_DIR_UP) {
        inc = droppedNonZero;
    } else {
        /* 就近：保护位为 0 ⇒ 截断；为 1 ⇒ 看「余下部分」与残差 */
        if (!guard) {
            inc = false;
        } else if (restNonZero) {
            inc = true;
        } else if (frame->resSign != 0) {
            inc = (frame->resSign > 0);
        } else {
            /* 恰在中点 ⇒ 取偶（保留部分的最低位为 1 ⇒ 需进位） */
            inc = XmI_BigRealBitAt(&frame->mag, k);
        }
    }

    /* 保留部分 = 尾数右移 k 位 */
    XmBigIntRep kept = XmI_BigIntEmptyRep();
    bool stickyDrop = false;
    XmStatus st = XmI_BigRealCopyShiftRight(&frame->mag, k, kXmIBigRealFrameWords, &kept,
                                             &stickyDrop);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    (void)stickyDrop;

    /* 保留部分的 LSB 指数 = 帧 LSB + 丢弃位数 */
    int64_t lsbFinal = frame->lsbExp + k;

    /* ① 补齐到 prec 位（**左移是精确的**，不丢信息；此时 k == 0，
     *    帧值低于网格 ⇒ 进位必须在**格点**上做，故先补齐再进位） */
    int32_t keptBits = XmI_BigIntBitLength(&kept);
    if (keptBits < prec) {
        const int32_t fill = prec - keptBits;
        XmI_BigRealShiftLeft(&kept, fill);
        lsbFinal -= fill;
        keptBits = prec;
    }

    /* ② 进位判定（就近的「中点取偶」看的是**保留部分**的最低位） */
    if (inc) {
        /* 加一：经既有内核完成（不重写 limb 加法，R1） */
        XmBigIntRep one = XmI_BigIntEmptyRep();
        XmBigIntRep sum = XmI_BigIntEmptyRep();
        st = XmI_BigRealMakeMagU64(1ULL, 1, &one);
        if (XM_SUCCEEDED(st)) {
            st = XmI_BigIntAddMag(&kept, &one, &sum);
        }
        XmI_BigIntReset(&one);
        if (!XM_SUCCEEDED(st)) {
            XmI_BigIntReset(&kept);
            return st;
        }
        XmI_BigIntMove(&kept, &sum);
    }

    /* ③ 进位越界（2^prec）⇒ 归一化：尾数右移一位、指数加一 */
    if (XmI_BigIntBitLength(&kept) > prec) {
        XmI_BigRealShiftRightSticky(&kept, 1, &stickyDrop);
        lsbFinal += 1;
    }

    out->exp2 = lsbFinal + prec;
    out->exact = !droppedNonZero;
    XmI_BigIntMove(&out->mag, &kept);
    return XM_OK;
}

/* ── Rep 与句柄的构造（BigReal.cpp 与 Convert.cpp 共用；唯一一份实现）────── */

/// 构造实数 Rep（按精度分配尾数缓冲；尾数高位按精度截断）
/// @param[in]  sign  符号（-1 / 0 / +1）
/// @param[in]  prec  精度（位，≥ 2）
/// @param[in]  exp2  二进制指数
/// @param[in]  rnd   该值携带的舍入模式
/// @param[in]  limbs 尾数字（可为 NULL ⇒ 全零）
/// @param[in]  nlimbs 尾数字个数
/// @param[out] rep   产出的 Rep（尾数缓冲由 Rep 持有，调用方负责释放）
/// @return XM_OK 成功；XM_OOM 分配失败。
inline XmStatus XmI_BigRealMakeRep(int8_t sign, int32_t prec, int64_t exp2, int8_t rnd,
                                   const uint64_t* limbs, int32_t nlimbs, XmBigRealRep* rep)
{
    const int32_t words = XmI_BigRealWords(prec);
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(static_cast<size_t>(words) * sizeof(uint64_t), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    uint64_t* dst = static_cast<uint64_t*>(raw);
    for (int32_t i = 0; i < words; ++i) {
        dst[i] = ((limbs != nullptr) && (i < nlimbs)) ? limbs[i] : 0ULL;
    }
    /* 精度之上的位必须为零（尾数不变量：恰 p 位有效位） */
    const int32_t excess = (words * 64) - prec;
    if (excess > 0) {
        dst[words - 1] &= (~0ULL >> excess);
    }
    rep->sign = sign;
    rep->prec = prec;
    rep->exp2 = exp2;
    rep->limbs = dst;
    rep->rnd = rnd;
    rep->degraded = 0; /* 降级留痕是**值的历史**，构造点一律先置「未降级」 */
    return XM_OK;
}

/// 由 Rep 构造实数句柄（**所有权转移**：句柄接管尾数缓冲）
/// @note 失败时不写出参，且**不**接管尾数（尾数仍归调用方）。
XmStatus XmI_BigRealMakeHandle(XmBigRealRep* rep, XmBigReal* out);

/// 由 Rep 产出句柄（所有权转移；失败不写出参，且释放尾数缓冲）
inline XmStatus XmI_BigRealPublish(XmBigRealRep* rep, XmBigReal* out)
{
    const XmStatus st = XmI_BigRealMakeHandle(rep, out);
    if (!XM_SUCCEEDED(st)) {
        /* 失败不写：Rep 仍归本函数所有 ⇒ 释放尾数缓冲 */
        if (rep->limbs != nullptr) {
            XmMem_Free(rep->limbs);
            rep->limbs = nullptr;
        }
    }
    return st;
}

} /* namespace arith */
} /* namespace xm */

/// 实数句柄的内部布局（公共头里是不透明声明；**布局只此一处定义**）
struct XmBigRealOpaque {
    xm::arith::XmBigRealRep rep; ///< 唯一的状态：符号 + 精度 + 指数 + 尾数 + 模式
};

#endif /* XMATH_ARITH_INTERNAL_BIGREALCORE_H */
