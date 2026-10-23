/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   NumberTheoryTestUtil.hpp
 *  模块:   tests/Unit/NumberTheory（L1 数论套件） / helper
 *  职责:   L1 套件共用的**独立参照**：Bernoulli 金标准表、纯整数长除法的正确舍入
 *          除法、完全试除的素性 oracle、十进制句柄助手
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 参照必须与被测「不同算法」，否则互校是自欺**：本层的被测实现用的是
 *      Miller–Rabin / Lucas 判据与 Pollard rho，而本助手提供的是**完全试除**
 *      （`TrialDivideIsPrime`，O(√n) 次取模，与被测无任何共用代码）与**纯整数
 *      二进制长除法**（`ExactRatioToDouble`，不经过浮点除法）⇒ 参照侧的失效模式
 *      与被测侧不同源，交叉校验才有效（A-043 的教训）。
 *
 *      **R2 金标准表来自「公开文献值 + 外部精确有理复算」双源**：表中 B_0..B_30
 *      是 DLMF 24.2 的公开值；生成脚本另用 Python `fractions` 的**形式幂级数
 *      求逆**（与本库的两条 C++ 路径都不同的第三个算法）复算一遍并逐项比对，
 *      两者一致才落表 ⇒ 表本身不是"被测实现的输出"。
 *
 *      **R3 正确舍入除法只走整数路径**：浮点除法硬件本身就是被测实现用的那条路
 *      （`(double)num / (double)den`），若参照也用它 ⇒ 参照与被测同源。
 *      故本助手用「整数部分 + 小数部分的二进制长除法」**逐位构造** 53 位有效
 *      数字，再按「就近舍入到偶数」收尾 ⇒ 参照与被测在算法层面完全独立。
 *
 *      **R4 参照侧不依赖任何第三方库**：只用标准整型与 <cmath> 的 ldexp（精确
 *      的二进制缩放，非超越函数）⇒ 本仓「零第三方依赖」与「禁 std:: 超越函数」
 *      的纪律在测试侧同样成立。
 *
 *      **R5 基底也要有「不同实现」的参照**：L1 的两条 Bernoulli 路径**共用同一份**
 *      内部大整数基底 ⇒ 基底出错会让两条路径**同时**错 ⇒ 路径互校失去意义
 *      （A-043 的教训）。故本助手再提供第三类参照 `RefBigCompute`：它走 **L0-Arith
 *      的公共 `XmBigInt`**（**另一份独立实现**：64 位字），gcd 走
 *      **Euclid 口径**（与被测的 Stein 二进制 gcd 不同族）⇒ 与被测失效模式不同源。
 *      代价：本参照自身的算术**只用 64 位整型**（⚠ 这**不是** L0 的幅值上限——
 *      后者由 `XmBigInt_MaxBits` 报告，**远大于** 64 位）⇒ 参照只能覆盖
 *      `|a|, |b| ≤ 2^30` 的输入。
 *------------------------------------------------------------------------------
 *  依赖:   <cmath>/<cstdint>/<cstddef>、XMath/Arith/BigInt.h
 *  导出:   kBernoulliGolden、ExactRatioToDouble、TrialDivideIsPrime、
 *          RefBigCompute、RefIsCarmichael、XmTestNum_BitLen、XmTestNum_MakeBig、
 *          XmTestNum_BigToI64
 *  不变量: ExactRatioToDouble 对 |num| ≤ 2^53 且 1 ≤ den ≤ 2^53 的输入给出
 *          **正确舍入**的 binary64；TrialDivideIsPrime 对 n < 2^32 给出真值；
 *          RefBigCompute 在 |a|, |b| ≤ 2^30 且 b ≠ 0 时恒给出真值（否则 ok=false）；
 *          RefIsCarmichael 按 Korselt 判据给出 n < 2^32 的真值
 *  线程:   immutable（全部为纯函数与常量表，无可变全局）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L1 数论第一批切片的套件参照助手）
 *      2026-10-22  rev2  增补第三类参照 RefBigCompute（L0-Arith 公共 XmBigInt
 *                       作独立大整数 oracle），并补独立 SplitMix64 发生器
 *      2026-10-22  rev3  增补第五类参照 RefIsCarmichael（Korselt 判据）⇒ 把
 *                       「已知反例同时也是 Carmichael 数」从记忆变成机检事实
 *============================================================================*/
#ifndef XMATH_TESTS_UNIT_NUMBERTHEORY_NUMBERTHEORYTESTUTIL_H
#define XMATH_TESTS_UNIT_NUMBERTHEORY_NUMBERTHEORYTESTUTIL_H

#include "XMath/Arith/BigInt.h"

#include <cmath>
#include <cstddef>
#include <cstdint>

namespace xmnumtest {

/* ── Bernoulli 金标准表（第一约定：B_1 = -1/2）───────────────────────────────
 * 值域：n = 0..35 的**约分后**分子与分母，二者皆装得进 int64。
 * 口径：连续前缀（B_36 的分子 26315271553053477373 超出 int64 ⇒ 不在本表内）。
 * 出处：DLMF 24.2 公开值，另经外部精确有理复算逐项核对。
 */
struct BernoulliGolden {
    int32_t n;    ///< 下标
    int64_t num;  ///< 约分后的分子（分母恒正 ⇒ 负号只出现在分子上）
    int64_t den;  ///< 约分后的分母（恒 > 0）
};

constexpr BernoulliGolden kBernoulliGolden[] = {
    {0, 1, 1},          {1, -1, 2},           {2, 1, 6},           {3, 0, 1},
    {4, -1, 30},        {5, 0, 1},            {6, 1, 42},          {7, 0, 1},
    {8, -1, 30},        {9, 0, 1},            {10, 5, 66},         {11, 0, 1},
    {12, -691, 2730},   {13, 0, 1},           {14, 7, 6},          {15, 0, 1},
    {16, -3617, 510},   {17, 0, 1},           {18, 43867, 798},    {19, 0, 1},
    {20, -174611, 330}, {21, 0, 1},           {22, 854513, 138},   {23, 0, 1},
    {24, -236364091, 2730}, {25, 0, 1},       {26, 8553103, 6},    {27, 0, 1},
    {28, -23749461029, 870}, {29, 0, 1},       {30, 8615841276005, 14322},
    {31, 0, 1},         {32, -7709321041217, 510}, {33, 0, 1},        {34, 2577687858367, 6},
    {35, 0, 1},
};

constexpr int32_t kBernoulliGoldenCount =
    static_cast<int32_t>(sizeof(kBernoulliGolden) / sizeof(kBernoulliGolden[0]));

/* ── 纯整数工具 ─────────────────────────────────────────────────────────────── */

/// 无符号整数的二进制位长（0 ⇒ 0）
inline int32_t XmTestNum_BitLen(uint64_t v)
{
    int32_t n = 0;
    while (v != 0u) {
        ++n;
        v >>= 1;
    }
    return n;
}

/* ── 独立参照一：纯整数长除法的正确舍入除法 ──────────────────────────────────
 * 算法（全程 64 位整型，**不经过任何浮点除法**）：
 *   ① 整数部分 q = n / d、余数 r = n % d；
 *   ② 有效数字 = 最高位的 1 + 其后 52 位（整数部分不足则从小数部分补）；
 *   ③ 小数部分用「余数倍增取位」的二进制长除法逐位产出（r < d ≤ 2^53 ⇒ 倍增
 *      不溢出 64 位）；
 *   ④ 再取一位作舍入位，按「就近舍入到偶数」收尾（sticky 位记录低位非零）。
 * 与被测实现的 `(double)num / (double)den`（硬件浮点除法）在算法层面独立。
 */
inline bool ExactRatioToDouble(int64_t num, int64_t den, double* out)
{
    if ((den <= 0) || (out == nullptr)) {
        return false;
    }
    const bool neg = (num < 0);
    /* 取幅值：-(INT64_MIN) 用无符号运算，避免取负溢出 */
    const uint64_t n = (num < 0) ? (static_cast<uint64_t>(-(num + 1)) + 1u) : static_cast<uint64_t>(num);
    const uint64_t d = static_cast<uint64_t>(den);
    if (n == 0u) {
        *out = 0.0;
        return true;
    }

    const uint64_t q0 = n / d;
    uint64_t r = n % d;

    uint64_t acc = 0u;  ///< 尾数位累加器（b1 在最高位；52 位）
    int32_t exp2 = 0;   ///< 结果 = mant · 2^(exp2-52)
    bool sticky = false;

    if (q0 != 0u) {
        const int32_t bl = XmTestNum_BitLen(q0);
        exp2 = bl - 1;
        const int32_t avail = bl - 1;          /* 最高位之后的整数位数 */
        const int32_t take = (avail < 52) ? avail : 52;
        for (int32_t i = 0; i < take; ++i) {
            const uint64_t bit = (q0 >> (avail - 1 - i)) & 1u;
            acc = (acc << 1) | bit;
        }
        for (int32_t i = take; i < 52; ++i) {
            r <<= 1;                            /* r < d ≤ 2^53 ⇒ 不溢出 */
            uint64_t bit = 0u;
            if (r >= d) {
                r -= d;
                bit = 1u;
            }
            acc = (acc << 1) | bit;
        }
    } else {
        /* v < 1：小数展开的第一个 1 即前导位，其位置决定指数 */
        int32_t pos = 0;
        uint64_t lead = 0u;
        do {
            r <<= 1;
            ++pos;
            if (r >= d) {
                r -= d;
                lead = 1u;
            }
        } while (lead == 0u);
        exp2 = -pos;
        for (int32_t i = 0; i < 52; ++i) {
            r <<= 1;
            uint64_t bit = 0u;
            if (r >= d) {
                r -= d;
                bit = 1u;
            }
            acc = (acc << 1) | bit;
        }
    }

    /* 舍入位 + sticky（低位非零） */
    r <<= 1;
    uint64_t rbit = 0u;
    if (r >= d) {
        r -= d;
        rbit = 1u;
    }
    if (r != 0u) {
        sticky = true;
    }
    /* 53 位有效数字 = 前导 1（隐含在第 52 位）+ 52 位尾数 */
    uint64_t mant = (1ULL << 52) | acc;
    if ((rbit != 0u) && (sticky || ((mant & 1u) != 0u))) {
        ++mant;
        if (mant == (1ULL << 53)) {
            mant >>= 1;
            ++exp2;
        }
    }

    const double v = std::ldexp(static_cast<double>(mant), exp2 - 52);
    *out = neg ? -v : v;
    return true;
}

/* ── 独立参照二：完全试除的素性 oracle ──────────────────────────────────────
 * 与被测的 Miller–Rabin / Lucas 判据**无任何共用代码**：只有取模与比较。
 * 代价 O(√n) ⇒ 对 n < 2^32 可用（√(2^32) = 65536，最多约 3.3 万次奇数取模）。
 */
inline bool TrialDivideIsPrime(uint64_t n)
{
    if (n < 2u) {
        return false;
    }
    if ((n % 2u) == 0u) {
        return (n == 2u);
    }
    for (uint64_t d = 3u; d <= (n / d); d += 2u) {
        if ((n % d) == 0u) {
            return false;
        }
    }
    return true;
}

/* ── 独立参照三：L0-Arith 公共 `XmBigInt` 作大整数 oracle ───────────────────
 * 存在的唯一目的：给 L1 **内部**的 `XmIBigInt` 提供一份**不同实现**的参照。
 * L1 的两条 Bernoulli 路径共用同一份内部基底 ⇒ 基底出错会让两条路径**同时**错
 * ⇒ 路径互校失去意义（A-043 的教训）⇒ 基底必须有**独立实现**兜底。
 * 本参照走 L0-Arith 的公共 `XmBigInt`（**另一份独立实现**：64 位字），gcd 走
 * **Euclid 口径**（与被测的 Stein 二进制 gcd 不同族）⇒ 与被测
 * 的失效模式不同源，交叉校验才有效。
 * 代价：本参照自身的算术**只用 64 位整型**（⚠ L0 的幅值上限由 `XmBigInt_MaxBits`
 * 报告，**远大于** 64 位 ⇒ 限制来自本参照而非 L0）⇒ 参照只能覆盖 |a|, |b| ≤ 2^30 的输入
 * （乘积 ≤ 2^60，L0 的 Mul 不会溢出）。
 */
struct RefBigOps {
    bool ok;       ///< 参照本身是否算得出（false ⇒ 该点不可比对）
    int64_t add;   ///< a + b
    int64_t sub;   ///< a - b
    int64_t mul;   ///< a · b
    int64_t quot;  ///< a / b（向零截断）
    int64_t rem;   ///< a % b（余数随被除数）
    int64_t gcd;   ///< gcd(|a|, |b|)（Euclid 口径）
};

inline RefBigOps RefBigCompute(int64_t a, int64_t b)
{
    RefBigOps r{false, 0, 0, 0, 0, 0, 0};
    if ((b == 0) || (a > 1073741824LL) || (a < -1073741824LL) || (b > 1073741824LL) ||
        (b < -1073741824LL)) {
        return r; /* 超出参照的可覆盖范围（|a|,|b| ≤ 2^30）*/
    }
    XmBigInt ha = nullptr;
    XmBigInt hb = nullptr;
    XmBigInt t = nullptr;
    if ((XmBigInt_FromI64(a, &ha) != XM_OK) || (XmBigInt_FromI64(b, &hb) != XM_OK)) {
        (void)XmBigInt_Release(ha);
        (void)XmBigInt_Release(hb);
        return r;
    }
    bool ok = true;
    int64_t v = 0;
    if ((XmBigInt_Add(ha, hb, &t) != XM_OK) || (XmBigInt_ToI64(t, &v) != XM_OK)) {
        ok = false;
    } else {
        r.add = v;
    }
    (void)XmBigInt_Release(t);
    t = nullptr;
    if (ok && ((XmBigInt_Sub(ha, hb, &t) != XM_OK) || (XmBigInt_ToI64(t, &v) != XM_OK))) {
        ok = false;
    } else if (ok) {
        r.sub = v;
    }
    (void)XmBigInt_Release(t);
    t = nullptr;
    if (ok && ((XmBigInt_Mul(ha, hb, &t) != XM_OK) || (XmBigInt_ToI64(t, &v) != XM_OK))) {
        ok = false;
    } else if (ok) {
        r.mul = v;
    }
    (void)XmBigInt_Release(t);
    t = nullptr;
    if (ok && ((XmBigInt_Div(ha, hb, &t) != XM_OK) || (XmBigInt_ToI64(t, &v) != XM_OK))) {
        ok = false;
    } else if (ok) {
        r.quot = v;
    }
    (void)XmBigInt_Release(t);
    t = nullptr;
    if (ok && ((XmBigInt_Mod(ha, hb, &t) != XM_OK) || (XmBigInt_ToI64(t, &v) != XM_OK))) {
        ok = false;
    } else if (ok) {
        r.rem = v;
    }
    (void)XmBigInt_Release(t);

    /* gcd：Euclid 口径（与被测的 Stein 二进制 gcd 不同族）*/
    if (ok) {
        int64_t x = (a < 0) ? -a : a;
        int64_t y = (b < 0) ? -b : b;
        while (y != 0) {
            const int64_t tmp = x % y;
            x = y;
            y = tmp;
        }
        r.gcd = x;
    }
    (void)XmBigInt_Release(ha);
    (void)XmBigInt_Release(hb);
    r.ok = ok;
    return r;
}

/* ── 独立参照四：测试自用的 SplitMix64 发生器 ─────────────────────────────────
 * 刻意**不复用**层内的 `XmI_SplitMix64`（那是**被测实现**的一部分）⇒ 用例的
 * 取样序列与被测代码无共用实现。
 */
inline uint64_t RefNextU64(uint64_t* state)
{
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

/// 取一个落在 [lo, hi] 的伪随机整数（闭区间；lo ≤ hi）
inline int64_t RefNextRange(uint64_t* state, int64_t lo, int64_t hi)
{
    const uint64_t span = static_cast<uint64_t>(hi - lo) + 1u;
    return lo + static_cast<int64_t>(RefNextU64(state) % span);
}

/* ── 独立参照五：Carmichael 数的判定（Korselt 判据）──────────────────────────
 * 用途：把「反例集是什么」从**记忆**变成**机检事实**。已知反例 15841 与 29341
 * 同时也是 **Carmichael 数**（Carmichael 数必过费马检验 ⇒ 必过对底数 2 的强
 * Miller–Rabin ⇒ BPSW 的 MR 那一半放行它们 ⇒ 放行与否取决于 Lucas 那一半）。
 * 判据用 **Korselt 判据**（充要条件，不是必要条件）：
 *   n 是合数 ∧ n 无平方因子 ∧ 对每个素因子 p 有 (p−1) | (n−1)。
 * 参照侧只用试除与整除 ⇒ 与被测的 Miller–Rabin / Lucas 判据**无共用代码**。
 */
inline bool RefIsCarmichael(uint64_t n)
{
    if (n < 561u) {                     /* 最小的 Carmichael 数是 561 */
        return false;
    }
    uint64_t rest = n;
    uint64_t distinct = 0u;
    for (uint64_t p = 2u; p <= (rest / p); ++p) {
        if ((rest % p) != 0u) {
            continue;
        }
        rest /= p;
        if ((rest % p) == 0u) {         /* p² | n ⇒ 有平方因子 ⇒ 不是 Carmichael 数 */
            return false;
        }
        ++distinct;
        if (((n - 1u) % (p - 1u)) != 0u) {
            return false;               /* Korselt：(p−1) ∤ (n−1) */
        }
    }
    if (rest > 1u) {                    /* 剩下的最后一个素因子 */
        ++distinct;
        if (((n - 1u) % (rest - 1u)) != 0u) {
            return false;
        }
    }
    return distinct >= 3u;              /* Carmichael 数至少有三个素因子 */
}

/* ── 句柄助手 ──────────────────────────────────────────────────────────────── */
/// 由十进制串造一个整数句柄（失败返回 nullptr；调用方按"是否非空"判定）
inline XmBigInt XmTestNum_MakeBig(const char* dec)
{
    XmBigInt v = nullptr;
    if (XmBigInt_FromStr(dec, 10, &v) != XM_OK) {
        return nullptr;
    }
    return v;
}

/// 取整数句柄的 int64 值（失败返回 false）
inline bool XmTestNum_BigToI64(XmBigInt v, int64_t* out)
{
    return XmBigInt_ToI64(v, out) == XM_OK;
}

} /* namespace xmnumtest */

#endif /* XMATH_TESTS_UNIT_NUMBERTHEORY_NUMBERTHEORYTESTUTIL_H */
