/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BigIntDecimal.cpp
 *  模块:   arith（L0 精确与任意精度算术） / backend（内置回退整数后端 · 文本化）
 *  职责:   多字大整数的任意进制解析与十进制格式化（公共 API 的文本化底座）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 文本化的代价必须与幅值规模无关**：逐位除以 10 的做法在 64 位上是
 *      常数，在 65536 位上是「十进制位数 × 二进制位数 × 字数」的三次量 ⇒
 *      幅值上限一旦从 64 位放宽（台账 A-049），文本化就是**第一个撑不住**的环节。
 *      故本文件按「块」推进：解析每次吃下 base^k 位、格式化每次取出 9 位十进制，
 *      两者都只与「块数 × 字数」成正比。
 *
 *      **R2 分块运算只用 64 位算术，不依赖 128 位类型**：除数取 10^9 < 2^32，
 *      则「余数 × 2^32 + 当前字」恒 < 2^64、单字商也恒 < 2^32（与
 *      `src/Arith/Backend/BigIntBuiltin.cpp` 盒式头 R2 的同款约束：全程无未定义
 *      行为、无平台专属 intrinsics、跨 MSVC / GCC / Clang 同解）。
 *
 *      **R3 解析按「块」而非按「位」推进**：块长 k 取使 base^k ≤ 2^32−1 的最大
 *      k（十进制 9、十六进制 7、二进制 31、三十六进制 6）⇒ 块内值与块乘数都装得进
 *      32 位 ⇒ 累加器用 32 位字承载，每块一次线性扫描。
 *
 *      **R4 字长切换只在边界处发生**：Rep 的尾数是 64 位字（布局冻结，23 篇的
 *      ABI 快照不收布局但测试断言了它），而分块运算需要 32 位字 ⇒ 转换只做一次
 *      （Rep ↔ 32 位字视图），不在热路径里反复切换。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、arith/internal/types
 *  导出:   xm::arith 命名空间内的 XmI_BigIntParseMagnitude、XmI_BigIntToDecimal
 *  不变量: 产出的 Rep 恒满足 sign==0 ⇒ nlimbs==0、nlimbs>0 ⇒ 最高字非零；
 *          失败路径不写 out
 *  线程:   confined（无全局可变状态；产出的 Rep 由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（台账 A-049：内置后端的多字文本化底座）
 *============================================================================*/

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"

#include "Arith/Internal/Types.hpp"

namespace xm {
namespace arith {
namespace {

/// 十进制分块基数 10^9（< 2^32 ⇒ 单字除法可用 64 位算术完成，见盒式头 R2）
constexpr uint64_t kDecChunk = 1000000000ULL;

/// 十进制分块的位数（与 kDecChunk 同步）
constexpr int32_t kDecChunkDigits = 9;

/// 32 位字视图的容量上界：公共上限 1024 个 64 位字 ⇒ 2048 个 32 位字（+2 余量）
/// @note 余量 2 个字用于「乘完块之后才发现越界」的判定（越界时不得写越界）。
constexpr int32_t kMaxWords = (kXmIBigIntPublicMaxLimbs * 2) + 2;

/// 字符 → 该进制下的数字值（返回 -1 表示非法）
int32_t DigitValue(char c, int32_t base)
{
    int32_t v = -1;
    if ((c >= '0') && (c <= '9')) {
        v = static_cast<int32_t>(c) - static_cast<int32_t>('0');
    } else if ((c >= 'a') && (c <= 'z')) {
        v = static_cast<int32_t>(c) - static_cast<int32_t>('a') + 10;
    } else if ((c >= 'A') && (c <= 'Z')) {
        v = static_cast<int32_t>(c) - static_cast<int32_t>('A') + 10;
    }
    if ((v < 0) || (v >= base)) {
        return -1;
    }
    return v;
}

/// 32 位字数组中最高非零字的下标 + 1（数组全零 ⇒ 0）
int32_t WordsUsed(const uint32_t* w, int32_t n)
{
    int32_t i = n;
    while ((i > 0) && (w[i - 1] == 0U)) {
        --i;
    }
    return i;
}

/// 十进制位数的上界估计（供分组数组定容用；偏大无害）
int32_t MaxGroups(int32_t nwords)
{
    /* 每个 32 位字最多 10 位十进制（2^32 < 10^10）⇒ nwords × 10 位，取 9 位一组
       ⇒ 组数 ≤ nwords × 10 / 9 + 1；此处给 2 倍余量。 */
    return (nwords * 20) / kDecChunkDigits + 2;
}

} /* namespace */

XmStatus XmI_BigIntParseMagnitude(const char* digits, int32_t ndigits, int32_t base, XmBigIntRep* out)
{
    if ((digits == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((base < 2) || (base > 36)) {
        return XM_BAD_PARAM;
    }
    if (ndigits <= 0) {
        return XM_DOMAIN; /* 空串：没有可解析的数字 */
    }
    for (int32_t i = 0; i < ndigits; ++i) {
        if (DigitValue(digits[i], base) < 0) {
            return XM_DOMAIN; /* 非法数字字符 */
        }
    }

    /* 块长 k：base^k ≤ 2^32−1 的最大 k（块内值与块乘数都装得进 32 位） */
    int32_t k = 0;
    uint64_t blockMax = 1ULL;
    while ((k < 32) && ((blockMax * static_cast<uint64_t>(base)) <= 0xFFFFFFFFULL)) {
        blockMax *= static_cast<uint64_t>(base);
        ++k;
    }
    if (k <= 0) {
        return XM_BAD_PARAM; /* base < 2 已被上面挡住；此处仅为防御 */
    }

    void* raw = nullptr;
    XmStatus st = XmMem_Alloc(static_cast<size_t>(kMaxWords) * sizeof(uint32_t), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    uint32_t* w = static_cast<uint32_t*>(raw);
    for (int32_t i = 0; i < kMaxWords; ++i) {
        w[i] = 0U;
    }
    int32_t used = 0;
    int32_t pos = 0; /* 从**最高位块**开始（分块 Horner：acc = acc×B^len + value） */
    while (pos < ndigits) {
        const int32_t len = ((ndigits - pos) < k) ? (ndigits - pos) : k;
        /* 块值：len 位的 base 进制数（< base^len ≤ 2^32−1） */
        uint64_t value = 0ULL;
        for (int32_t i = 0; i < len; ++i) {
            value = (value * static_cast<uint64_t>(base)) +
                    static_cast<uint64_t>(DigitValue(digits[pos + i], base));
        }
        /* 本块的位权 = base^len（**本块自己的**位数）：
           ⚠ 分块 Horner 必须**从最高位块往低位块**推进：acc = acc×B^len + value。
           若从低位块往高位块推进，每块的位权得取「低位侧累计位数」，极易错一位
           （本实现第一版正是这样错的 ⇒ 数值整体偏小，由套件的判据自检抓出）。 */
        uint64_t mult = 1ULL;
        for (int32_t i = 0; i < len; ++i) {
            mult *= static_cast<uint64_t>(base);
        }
        /* acc = acc × mult + value（32 位字上的乘加）
           不变量：carry ≤ mult−1 ⇒ t = w[i]×mult + carry ≤ 2^32×mult − 1 < 2^64
           ⇒ 全程无溢出、无未定义行为（盒式头 R2 / R3）。 */
        uint64_t carry = value;
        for (int32_t i = 0; i < used; ++i) {
            const uint64_t t = (static_cast<uint64_t>(w[i]) * mult) + carry;
            w[i] = static_cast<uint32_t>(t & 0xFFFFFFFFULL);
            carry = t >> 32;
        }
        while ((carry != 0ULL) && (used < kMaxWords)) {
            w[used] = static_cast<uint32_t>(carry & 0xFFFFFFFFULL);
            ++used;
            carry >>= 32;
        }
        if (carry != 0ULL) {
            XmMem_Free(raw);
            return XM_UNSUPPORTED; /* 超出 32 位字视图的容量 ⇒ 能力边界 */
        }
        if (used > (kXmIBigIntPublicMaxLimbs * 2)) {
            XmMem_Free(raw);
            return XM_UNSUPPORTED; /* 超出公共能力边界（输入侧：表示能力边界） */
        }
        pos += len;
    }

    if (used == 0) {
        /* 值为零：零的唯一表示是 sign=0 且无尾数字（04 篇 §2.1） */
        XmI_BigIntReset(out);
        XmMem_Free(raw);
        return XM_OK;
    }
    const int32_t nlimbs = (used + 1) / 2;
    st = XmI_BigIntAlloc(nlimbs, out);
    if (!XM_SUCCEEDED(st)) {
        XmMem_Free(raw);
        return st;
    }
    for (int32_t i = 0; i < nlimbs; ++i) {
        const uint32_t lo = ((2 * i) < used) ? w[2 * i] : 0U;
        const uint32_t hi = ((2 * i + 1) < used) ? w[(2 * i) + 1] : 0U;
        out->limbs[i] = static_cast<uint64_t>(lo) | (static_cast<uint64_t>(hi) << 32);
    }
    out->sign = 1;
    XmI_BigIntNormalize(out);
    XmMem_Free(raw);
    return XM_OK;
}

XmStatus XmI_BigIntToDecimal(const XmBigIntRep* rep, char* digits, int32_t cap, int32_t* ndigits)
{
    if ((rep == nullptr) || (ndigits == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (rep->nlimbs == 0) {
        /* 零的十进制表示是 "0"，不是空串 */
        *ndigits = 1;
        if (digits != nullptr) {
            if (cap < 1) {
                return XM_OVERFLOW;
            }
            digits[0] = '0';
        }
        return XM_OK;
    }

    const int32_t nwords = rep->nlimbs * 2;
    void* rawWords = nullptr;
    XmStatus st = XmMem_Alloc(static_cast<size_t>(nwords) * sizeof(uint32_t), &rawWords);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    uint32_t* w = static_cast<uint32_t*>(rawWords);
    for (int32_t i = 0; i < rep->nlimbs; ++i) {
        w[2 * i] = static_cast<uint32_t>(rep->limbs[i]);
        w[(2 * i) + 1] = static_cast<uint32_t>(rep->limbs[i] >> 32);
    }

    const int32_t maxGroups = MaxGroups(nwords);
    void* rawGroups = nullptr;
    st = XmMem_Alloc(static_cast<size_t>(maxGroups) * sizeof(uint32_t), &rawGroups);
    if (!XM_SUCCEEDED(st)) {
        XmMem_Free(rawWords);
        return st;
    }
    uint32_t* groups = static_cast<uint32_t*>(rawGroups);

    /* 反复除以 10^9：每轮取出一组 9 位十进制（**低位组先出**） */
    int32_t ng = 0;
    int32_t used = nwords;
    while (used > 0) {
        uint64_t r = 0ULL;
        for (int32_t i = used - 1; i >= 0; --i) {
            /* r < 10^9 < 2^30 ⇒ r<<32 < 2^62；商恒 < 2^32（盒式头 R2） */
            const uint64_t cur = (r << 32) | static_cast<uint64_t>(w[i]);
            w[i] = static_cast<uint32_t>(cur / kDecChunk);
            r = cur % kDecChunk;
        }
        if (ng >= maxGroups) {
            XmMem_Free(rawGroups);
            XmMem_Free(rawWords);
            return XM_UNSUPPORTED; /* 组数超上界：防御性分支（口径上不可达） */
        }
        groups[ng] = static_cast<uint32_t>(r);
        ++ng;
        used = WordsUsed(w, used);
    }

    /* 位数：最高组不补零，其余组补足 9 位 */
    int32_t topDigits = 0;
    {
        uint32_t top = groups[ng - 1];
        while (top > 0U) {
            ++topDigits;
            top /= 10U;
        }
        if (topDigits == 0) {
            topDigits = 1;
        }
    }
    const int32_t total = ((ng - 1) * kDecChunkDigits) + topDigits;
    *ndigits = total;

    if (digits != nullptr) {
        int32_t pos = 0;
        uint32_t top = groups[ng - 1];
        char head[kDecChunkDigits];
        int32_t d = 0;
        while (top > 0U) {
            head[d] = static_cast<char>('0' + static_cast<int32_t>(top % 10U));
            top /= 10U;
            ++d;
        }
        if (d == 0) {
            head[d] = '0';
            ++d;
        }
        for (int32_t i = d - 1; i >= 0; --i) {
            digits[pos] = head[i];
            ++pos;
        }
        for (int32_t g = ng - 2; g >= 0; --g) {
            uint32_t v = groups[g];
            for (int32_t i = kDecChunkDigits - 1; i >= 0; --i) {
                digits[pos + i] = static_cast<char>('0' + static_cast<int32_t>(v % 10U));
                v /= 10U;
            }
            pos += kDecChunkDigits;
        }
    }

    XmMem_Free(rawGroups);
    XmMem_Free(rawWords);
    return XM_OK;
}

} /* namespace arith */
} /* namespace xm */
