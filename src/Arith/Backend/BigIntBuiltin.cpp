/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BigIntBuiltin.cpp
 *  模块:   arith（L0 精确与任意精度算术） / backend（内置回退整数后端）
 *  职责:   任意精度整数尾数的规范化、进位/借位、加减乘、比较、长除法与最大公约数
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 尾数按「字」规范化，零有唯一表示**：最高字非零 ⇒ 零恒为
 *      `sign = 0` 且无尾数字（`txt/XMath/04_L0精确与任意精度算术设计.md §2`）。
 *      相等判定因此无需特例分支——零与零的比较走的是"长度相同 + 逐字相同"的
 *      通用路径。
 *
 *      **R2 乘法用 32 位半字分解，不依赖 128 位类型**：朴素 O(n²) 乘法需要
 *      "64×64 → 128 位"的中间积。直接用 `unsigned __int128` 会让 MSVC 构建失败，
 *      用 `<intrin.h>` 的 `_umul128` 又把平台专属 intrinsics 引进跨平台核心
 *      （04 篇 §4.2 的诚实登记）。故把每个字拆成两个 32 位半字做分解：四个
 *      32×32 乘积各自都装得下 64 位 ⇒ 全程无 128 位类型、无未定义行为。
 *
 *      **R3 长除法用二进制逐位法**：Knuth 算法 D 的归一化与试商在跨平台复现上
 *      容易出偏差，而本层的长除法只服务于**精确**语义，不需要商位估计的常数
 *      优化。逐位法（余数左移一位、够大就减）实现直白、正确性可逐位核对，
 *      代价是 O(位数 × 字数)。
 *      ⚠ **rev2（台账 A-049 的连带修复）**：逐位法的正确性依赖「余数左移一位」
 *      在**多字**缓冲上不丢高位——而原实现的进位方向与右移相同（从高位字往低位
 *      字推进）⇒ 字 i 的最高位在字 i+1 被改写之后才产生、被丢弃 ⇒ 多字余数
 *      退化成单字 ⇒ 多字长除法的**商恒为 0、余数退化为「被除数 mod 2^64」**。
 *      该缺陷此前**不可见**（公共面把幅值钳在 64 位 ⇒ 余数永远是单字 ⇒ 两种进位
 *      方向在单字下等价）。幅值上移后必须修正，且**单字路径的行为逐位不变**
 *      （64 位下的既有断言全部保持绿）。
 *
 *      **R4 内存只走 Core 分配器**：尾数缓冲经 `XmMem_Alloc` 申请、`XmMem_Free`
 *      归还（01 篇 §5：禁裸内存分配与裸释放）。本文件**不**含异常、
 *      不含 RTTI、不含静态可变状态。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、arith/internal/types
 *  导出:   xm::arith 命名空间内的尾数原语（声明见 Internal/Types.hpp）
 *  不变量: 本文件产出的 Rep 恒满足 sign==0 ⇒ nlimbs==0、
 *          nlimbs>0 ⇒ 最高字非零、limbs 为小端序
 *  线程:   confined（函数本身无状态；写入的 Rep 由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O201：L0-Arith 内置回退整数后端）
 *      2026-10-22  rev2  多字内核启用后的连带修复：左移的进位方向修正（原先
 *                    多字长除法的商恒为 0、余数退化为 mod 2^64——此前因
 *                    64 位钳制而不可见）
 *============================================================================*/

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"

#include "Arith/Internal/Types.hpp"

namespace xm {
namespace arith {
namespace {

/// 尾数缓冲的**所有权转移**已在 Internal/Types.hpp 声明（XmI_BigIntMove），
/// 本文件不再持有一份重复实现（04 篇 §6 锚点 24：共享助手只许一份）。

/// 取第 bit 位（bit < 0 视为 0）
bool BitGet(const XmBigIntRep* rep, int32_t bit)
{
    if ((rep == nullptr) || (bit < 0) || (bit >= rep->nlimbs * 64)) {
        return false;
    }
    const int32_t word = bit / 64;
    const int32_t shift = bit % 64;
    return ((rep->limbs[word] >> shift) & 1ULL) != 0ULL;
}

/// 置第 bit 位（调用方保证 word < nlimbs）
void BitSet(XmBigIntRep* rep, int32_t bit)
{
    const int32_t word = bit / 64;
    const int32_t shift = bit % 64;
    rep->limbs[word] |= (1ULL << shift);
}

/// 整个缓冲（nwords 个字）左移一位；返回被挤出的最高位
/// @note **进位方向**：左移时，字 i 的最高位要移到字 i+1 ⇒ 进位必须**从低位字
///       流向高位字** ⇒ 循环必须**从低位到高位**推进。
///       ⚠ rev2（台账 A-049 的连带修复）：原实现从高位字向低位字推进（进位方向
///       与右移相同）⇒ 字 i 的最高位在字 i+1 被改写**之后**才产生，被丢弃 ⇒
///       多字缓冲左移时**高位数据逐位丢失**（余数退化成单字 ⇒ 多字长除法的商恒为
///       0、余数退化为「被除数 mod 2^64」）。
///       该缺陷此前**不可见**：公共面把幅值钳在 64 位 ⇒ 余数永远是单字 ⇒ 单字路径
///       下两种进位方向等价。幅值上移后必须修正。
uint64_t ShiftLeft1(XmBigIntRep* rep, int32_t nwords)
{
    uint64_t carry = 0ULL;
    for (int32_t i = 0; i < nwords; ++i) {
        const uint64_t next = rep->limbs[i] >> 63;    /* 本字的最高位要移上去 */
        rep->limbs[i] = (rep->limbs[i] << 1) | carry;  /* carry 来自低位字 */
        carry = next;
    }
    return carry;
}

/// 两个同长尾数相减（a >= b），结果写入 out（out 需 nwords 个字）
void SubWords(const uint64_t* a, const uint64_t* b, uint64_t* out, int32_t nwords)
{
    uint64_t borrow = 0ULL;
    for (int32_t i = 0; i < nwords; ++i) {
        const uint64_t x = a[i];
        const uint64_t y = b[i];
        const uint64_t t = x - y;
        const uint64_t b1 = (x < y) ? 1ULL : 0ULL;
        const uint64_t t2 = t - borrow;
        const uint64_t b2 = (t < borrow) ? 1ULL : 0ULL;
        out[i] = t2;
        borrow = b1 + b2;
    }
}

/// 比较两段尾数（长度相同）；返回 -1 / 0 / +1
int32_t CmpWords(const uint64_t* a, const uint64_t* b, int32_t nwords)
{
    for (int32_t i = nwords - 1; i >= 0; --i) {
        if (a[i] != b[i]) {
            return (a[i] < b[i]) ? -1 : 1;
        }
    }
    return 0;
}

} /* namespace */

void XmI_BigIntReset(XmBigIntRep* rep)
{
    if (rep == nullptr) {
        return;
    }
    if (rep->limbs != nullptr) {
        XmMem_Free(rep->limbs);
    }
    rep->sign = 0;
    rep->nlimbs = 0;
    rep->limbs = nullptr;
}

void XmI_BigIntMove(XmBigIntRep* dst, XmBigIntRep* src)
{
    if ((dst == nullptr) || (src == nullptr) || (dst == src)) {
        return;
    }
    XmI_BigIntReset(dst);
    dst->sign = src->sign;
    dst->nlimbs = src->nlimbs;
    dst->limbs = src->limbs;
    src->sign = 0;
    src->nlimbs = 0;
    src->limbs = nullptr;
}

XmStatus XmI_BigIntAlloc(int32_t nlimbs, XmBigIntRep* rep)
{
    if (rep == nullptr) {
        return XM_BAD_PARAM;
    }
    if (nlimbs < 0) {
        return XM_BAD_PARAM;
    }
    if (nlimbs > kXmIBigIntMaxLimbs) {
        return XM_UNSUPPORTED; /* 长度上限（04 篇 §4.3）：超出即能力边界 */
    }
    if (nlimbs == 0) {
        XmI_BigIntReset(rep);
        return XM_OK;
    }
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(static_cast<size_t>(nlimbs) * sizeof(uint64_t), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st; /* XM_OOM：out 保持原样（失败不写） */
    }
    uint64_t* limbs = static_cast<uint64_t*>(raw);
    for (int32_t i = 0; i < nlimbs; ++i) {
        limbs[i] = 0ULL;
    }
    if (rep->limbs != nullptr) {
        XmMem_Free(rep->limbs);
    }
    rep->limbs = limbs;
    rep->nlimbs = nlimbs;
    rep->sign = 0;
    return XM_OK;
}

XmStatus XmI_BigIntCopyRep(const XmBigIntRep* src, XmBigIntRep* dst)
{
    if ((src == nullptr) || (dst == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (src->nlimbs == 0) {
        XmI_BigIntReset(dst);
        return XM_OK;
    }
    const XmStatus st = XmI_BigIntAlloc(src->nlimbs, dst);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < src->nlimbs; ++i) {
        dst->limbs[i] = src->limbs[i];
    }
    dst->sign = src->sign;
    return XM_OK;
}

void XmI_BigIntNormalize(XmBigIntRep* rep)
{
    if (rep == nullptr) {
        return;
    }
    while ((rep->nlimbs > 0) && (rep->limbs[rep->nlimbs - 1] == 0ULL)) {
        --rep->nlimbs;
    }
    if (rep->nlimbs == 0) {
        rep->sign = 0; /* 零的唯一表示：sign = 0 且无尾数字 */
    }
}

XmStatus XmI_BigIntSetU64(uint64_t magnitude, int32_t sign, XmBigIntRep* rep)
{
    if (rep == nullptr) {
        return XM_BAD_PARAM;
    }
    if (magnitude == 0ULL) {
        XmI_BigIntReset(rep);
        return XM_OK;
    }
    const XmStatus st = XmI_BigIntAlloc(1, rep);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    rep->limbs[0] = magnitude;
    rep->nlimbs = 1;
    rep->sign = (sign < 0) ? -1 : 1;
    return XM_OK;
}

int32_t XmI_BigIntCmpMag(const XmBigIntRep* a, const XmBigIntRep* b)
{
    if ((a == nullptr) || (b == nullptr)) {
        return 0;
    }
    if (a->nlimbs != b->nlimbs) {
        return (a->nlimbs < b->nlimbs) ? -1 : 1;
    }
    for (int32_t i = a->nlimbs - 1; i >= 0; --i) {
        if (a->limbs[i] != b->limbs[i]) {
            return (a->limbs[i] < b->limbs[i]) ? -1 : 1;
        }
    }
    return 0;
}

XmStatus XmI_BigIntAddMag(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const int32_t n = (a->nlimbs > b->nlimbs) ? a->nlimbs : b->nlimbs;
    if (n + 1 > kXmIBigIntMaxLimbs) {
        return XM_UNSUPPORTED;
    }
    const XmStatus st = XmI_BigIntAlloc(n + 1, out);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    uint64_t carry = 0ULL;
    for (int32_t i = 0; i < n; ++i) {
        const uint64_t x = (i < a->nlimbs) ? a->limbs[i] : 0ULL;
        const uint64_t y = (i < b->nlimbs) ? b->limbs[i] : 0ULL;
        const uint64_t s = x + y;
        const uint64_t c1 = (s < x) ? 1ULL : 0ULL;
        const uint64_t s2 = s + carry;
        const uint64_t c2 = (s2 < s) ? 1ULL : 0ULL;
        out->limbs[i] = s2;
        carry = c1 + c2;
    }
    out->limbs[n] = carry;
    out->nlimbs = n + 1;
    out->sign = 1;
    XmI_BigIntNormalize(out);
    return XM_OK;
}

XmStatus XmI_BigIntSubMag(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (XmI_BigIntCmpMag(a, b) < 0) {
        return XM_DOMAIN; /* 幅值不足：调用方须先比较 */
    }
    const int32_t n = a->nlimbs;
    const XmStatus st = XmI_BigIntAlloc(n, out);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    uint64_t borrow = 0ULL;
    for (int32_t i = 0; i < n; ++i) {
        const uint64_t x = a->limbs[i];
        const uint64_t y = (i < b->nlimbs) ? b->limbs[i] : 0ULL;
        const uint64_t t = x - y;
        const uint64_t b1 = (x < y) ? 1ULL : 0ULL;
        const uint64_t t2 = t - borrow;
        const uint64_t b2 = (t < borrow) ? 1ULL : 0ULL;
        out->limbs[i] = t2;
        borrow = b1 + b2;
    }
    out->nlimbs = n;
    out->sign = 1;
    XmI_BigIntNormalize(out);
    return XM_OK;
}

XmStatus XmI_BigIntMulMag(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((a->nlimbs == 0) || (b->nlimbs == 0)) {
        XmI_BigIntReset(out);
        return XM_OK;
    }
    const int32_t n = a->nlimbs + b->nlimbs;
    if (n > kXmIBigIntMaxLimbs) {
        return XM_UNSUPPORTED;
    }
    /* 32 位半字视图：每个 64 位字拆成两个 32 位半字（低半字在前）。
       为什么不直接用 64×64→128 的中间积：那条路要么依赖 128 位类型（MSVC 没有），
       要么把平台专属 intrinsics 引进跨平台核心（盒式头 R2）。32 位半字的
       学校簿乘法全程只用 64 位算术，且每个中间量都装得下：
       t = o32 + a32*b32 + carry <= (2^32-1) + (2^32-1)^2 + (2^32-1) = 2^64-1。 */
    const int32_t na = a->nlimbs * 2;
    const int32_t nb = b->nlimbs * 2;
    const int32_t n32 = na + nb + 1; /* +1 个半字作进位安全余量 */
    void* rawA = nullptr;
    void* rawB = nullptr;
    void* rawO = nullptr;
    XmStatus st = XmMem_Alloc(static_cast<size_t>(na) * sizeof(uint32_t), &rawA);
    if (XM_SUCCEEDED(st)) {
        st = XmMem_Alloc(static_cast<size_t>(nb) * sizeof(uint32_t), &rawB);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmMem_Alloc(static_cast<size_t>(n32) * sizeof(uint32_t), &rawO);
    }
    if (!XM_SUCCEEDED(st)) {
        XmMem_Free(rawA);
        XmMem_Free(rawB);
        XmMem_Free(rawO);
        return st;
    }
    uint32_t* a32 = static_cast<uint32_t*>(rawA);
    uint32_t* b32 = static_cast<uint32_t*>(rawB);
    uint32_t* o32 = static_cast<uint32_t*>(rawO);
    for (int32_t i = 0; i < a->nlimbs; ++i) {
        a32[2 * i] = static_cast<uint32_t>(a->limbs[i]);
        a32[(2 * i) + 1] = static_cast<uint32_t>(a->limbs[i] >> 32);
    }
    for (int32_t i = 0; i < b->nlimbs; ++i) {
        b32[2 * i] = static_cast<uint32_t>(b->limbs[i]);
        b32[(2 * i) + 1] = static_cast<uint32_t>(b->limbs[i] >> 32);
    }
    for (int32_t i = 0; i < n32; ++i) {
        o32[i] = 0U;
    }
    for (int32_t i = 0; i < na; ++i) {
        uint64_t carry = 0ULL;
        for (int32_t j = 0; j < nb; ++j) {
            const uint64_t t = static_cast<uint64_t>(o32[i + j]) +
                               (static_cast<uint64_t>(a32[i]) * static_cast<uint64_t>(b32[j])) + carry;
            o32[i + j] = static_cast<uint32_t>(t & 0xFFFFFFFFULL);
            carry = t >> 32;
        }
        int32_t k = i + nb;
        uint64_t s = static_cast<uint64_t>(o32[k]) + carry;
        o32[k] = static_cast<uint32_t>(s & 0xFFFFFFFFULL);
        uint64_t c = s >> 32;
        ++k;
        while ((c != 0ULL) && (k < n32)) {
            s = static_cast<uint64_t>(o32[k]) + c;
            o32[k] = static_cast<uint32_t>(s & 0xFFFFFFFFULL);
            c = s >> 32;
            ++k;
        }
    }
    st = XmI_BigIntAlloc(n, out);
    if (XM_SUCCEEDED(st)) {
        for (int32_t i = 0; i < n; ++i) {
            out->limbs[i] = static_cast<uint64_t>(o32[2 * i]) |
                            (static_cast<uint64_t>(o32[(2 * i) + 1]) << 32);
        }
        out->nlimbs = n;
        out->sign = 1;
        XmI_BigIntNormalize(out);
    }
    XmMem_Free(rawA);
    XmMem_Free(rawB);
    XmMem_Free(rawO);
    return st;
}

XmStatus XmI_BigIntDivModMag(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* out_q,
                              XmBigIntRep* out_r)
{
    if ((a == nullptr) || (b == nullptr) || (out_q == nullptr) || (out_r == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (b->nlimbs == 0) {
        return XM_DOMAIN; /* 除零：值域外 */
    }
    if (a->nlimbs == 0) {
        XmI_BigIntReset(out_q);
        XmI_BigIntReset(out_r);
        return XM_OK;
    }
    if (XmI_BigIntCmpMag(a, b) < 0) {
        XmI_BigIntReset(out_q);
        const XmStatus st = XmI_BigIntCopyRep(a, out_r);
        return st;
    }
    const int32_t nq = a->nlimbs;
    const int32_t nr = b->nlimbs + 1;
    const XmStatus stQ = XmI_BigIntAlloc(nq, out_q);
    if (!XM_SUCCEEDED(stQ)) {
        return stQ;
    }
    const XmStatus stR = XmI_BigIntAlloc(nr, out_r);
    if (!XM_SUCCEEDED(stR)) {
        return stR;
    }
    const int32_t bits = XmI_BigIntBitLength(a);
    for (int32_t i = bits - 1; i >= 0; --i) {
        ShiftLeft1(out_r, nr);                    /* 余数左移一位 */
        if (BitGet(a, i)) {
            out_r->limbs[0] |= 1ULL;               /* 移入被除数的当前位 */
        }
        bool ge = (out_r->limbs[nr - 1] != 0ULL);  /* 余数最高字非零 ⇒ 必大于除数 */
        if (!ge) {
            ge = (CmpWords(out_r->limbs, b->limbs, b->nlimbs) >= 0);
        }
        if (ge) {
            uint64_t* tmp = out_r->limbs;          /* 就地减去除数（余数 < 2×除数 ⇒ 装得下） */
            SubWords(tmp, b->limbs, tmp, b->nlimbs);
            out_r->limbs[b->nlimbs] = 0ULL;
            BitSet(out_q, i);
        }
    }
    out_q->sign = 1;
    out_r->sign = 1;
    XmI_BigIntNormalize(out_q);
    XmI_BigIntNormalize(out_r);
    return XM_OK;
}

XmStatus XmI_BigIntGcdMag(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (a->nlimbs == 0) {
        return XmI_BigIntCopyRep(b, out);
    }
    if (b->nlimbs == 0) {
        return XmI_BigIntCopyRep(a, out);
    }
    XmBigIntRep x;
    XmBigIntRep y;
    x.sign = 0;
    x.nlimbs = 0;
    x.limbs = nullptr;
    y.sign = 0;
    y.nlimbs = 0;
    y.limbs = nullptr;
    XmStatus st = XmI_BigIntCopyRep(a, &x);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_BigIntCopyRep(b, &y);
    if (!XM_SUCCEEDED(st)) {
        XmI_BigIntReset(&x);
        return st;
    }
    /* 欧几里得辗转相除：每轮用一次长除法取余 */
    while (y.nlimbs != 0) {
        XmBigIntRep q;
        XmBigIntRep r;
        q.sign = 0;
        q.nlimbs = 0;
        q.limbs = nullptr;
        r.sign = 0;
        r.nlimbs = 0;
        r.limbs = nullptr;
        st = XmI_BigIntDivModMag(&x, &y, &q, &r);
        XmI_BigIntReset(&q);
        if (!XM_SUCCEEDED(st)) {
            XmI_BigIntReset(&x);
            XmI_BigIntReset(&y);
            return st;
        }
        XmI_BigIntMove(&x, &y); /* x 接管 y 的尾数（所有权转移，不复制指针） */
        XmI_BigIntMove(&y, &r); /* y 接管余数 */    }
    XmI_BigIntReset(&y);
    x.sign = 1;
    st = XmI_BigIntCopyRep(&x, out);
    XmI_BigIntReset(&x);
    return st;
}

int32_t XmI_BigIntBitLength(const XmBigIntRep* rep)
{
    if ((rep == nullptr) || (rep->nlimbs == 0)) {
        return 0;
    }
    int32_t i = rep->nlimbs - 1;
    while ((i >= 0) && (rep->limbs[i] == 0ULL)) {
        --i;
    }
    if (i < 0) {
        return 0;
    }
    uint64_t w = rep->limbs[i];
    int32_t top = 0;
    while (w > 1ULL) {
        w >>= 1;
        ++top;
    }
    return (i * 64) + top + 1;
}

/* 幅值边界判定（`XmI_BigIntFitsSingleLimb` / `XmI_BigIntFitsPublic`）已随
   盒式头 R2 的「共享助手只有一份」提到 Internal/Types.hpp 并内联 ⇒ 本文件
   不再持有第二份实现（两份实现迟早漂移，见 Internal/Types.hpp 盒式头 R2）。 */

} /* namespace arith */
} /* namespace xm */
