/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BigInt.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / internal（任意精度整数实现）
 *  职责:   `XmIBigInt` 的全部算术原语（加/减/乘/除模/gcd/幂/移位/位长/转换）
 *          与模运算核（模乘/模幂/Jacobi 符号）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 幅值用 32 位字 ⇒ 乘法的中间量恒在 uint64 内**：字长取 32 是为了让
 *      `a[i]·b[j] + carry` 的上界落在 `2^64 - 2^33 + 1 + 2^32 < 2^64` 之内
 *      （64 位字会让这个上界溢出）。**这不是性能选择，是正确性约束**。
 *
 *      **R2 整除用二进制长除法（移位—减法）**：Knuth D 的实现复杂且易错，而本层
 *      的除法只出现在两处——模乘里的一次取余与 gcd 的预处理——量级都是 O(位数)，
 *      二进制长除法 O(位数 × 字数) 完全够用（64 位模数下约 200 次字操作）。
 *      **除法结果的两个不变量由构造保证**：`q·b + r == a` 且 `|r| < |b|` ⇒
 *      自检里逐条复算（见 R4）。
 *
 *      **R3 gcd 用二进制 gcd（Stein）**：只用移位与减法，**完全不需要除法**
 *      ⇒ 不会与 R2 的长除法互相放大误差面；结果恒非负。
 *      ⚠ Stein 的每一步 `b = (b-a) >> ctz(b-a)` 要求**当时的 a 为奇数**
 *      ⇒ 两个操作数必须**各自**去掉全部 2 因子（不能都只减去公共的
 *      `min(ctz)`）⇒ 这是本轮实测抓到的**真缺陷**（曾表现为假性挂死）。
 *
 *      **R4 自检覆盖的是「共享基底」而不是「某一族算法」**：两条 Bernoulli 路径
 *      （生成函数递推 / Entringer 切线数）**共用**这份基底 ⇒ 基底一旦有错，两条
 *      路径会**同时**错 ⇒ 互校将完全失去意义（A-043 的教训）。故原语必须有一组
 *      **独立于被测族**的恒等式自检（加减乘除模的往返律、分配律、gcd 的整除性、
 *      位长一致性、int64 往返），且**失败即计数**、由测试断言其计数为 0。
 *
 *      **R5 失败不写出参**：所有算术原语在失败（超上限、除零）时**不写** out。
 *
 *      **R6 本文件是「受登记的过渡态」的实现点（D-32）**：它是仓库里**第二份**
 *      任意精度整数实现（第一份是 L0-Arith 的公共 `XmBigInt`，本构型承载
 *      65536 位幅值）。过渡期允许双实现，但**收敛方向已定**：多字能力下沉到
 *      L0-Arith 的公共 `XmBigInt`，L1 随后改调 L0 并删除本文件。
 *      ⇒ **不得**把本实现的类型上提到公共面（`include/XMath/NumberTheory/` 下的
 *      全部头都不允许出现 `XmIBigInt`），**不得**在本层再引入第三份实现。
 *      详见 `src/NumberTheory/Internal/Types.hpp` 的 R6。
 *
 *      **R7 幅值内联 ⇒ 本文件零动态分配**：幅值是 `XmIBigInt` 的**内联定长**数组
 *      （`Types.hpp` 的 R8）⇒ 本文件的算术原语**不申请任何内存** ⇒ 既不会
 *      `std::bad_alloc` 终止进程，也不需要把"分配失败"掺进算术的错误路径
 *      （本文件唯一的失败语义是**容量超限 ⇒ `XM_UNSUPPORTED`**）。
 *      ⇒ 层内的**动态**数据（Bernoulli 的分子序列、分解的因子表、十进制串）
 *      全部在 `Internal/Alloc.hpp` 的 `XmI_Buffer` 里，走 Core 分配原语。
 *
 *      **R8 值传递用「按有效字数的拷贝」而不是隐式整体拷贝**：`XmIBigInt` 是
 *      POD ⇒ 隐式拷贝会搬**整个定长数组**（代价与**容量**成比例）⇒ 层内
 *      统一走 `XmI_BigCopyMag` / `XmI_BigCopyValue`（只搬**有效字数** ⇒ 代价与
 *      **幅值**成比例）。二者皆**永不失败**（纯内存搬运，无申请）。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/types、core/status
 *  导出:   xm::numtheory 命名空间内的 XmI_Big* 与 XmI_BigMod* 实现
 *  不变量: 输出恒满足 sign==0 ⇒ 幅值为空、幅值非空 ⇒ 最高字非零；
 *          失败路径不改写出参；幅值长度恒不超过 kXmIBigIntMaxLimbs
 *  线程:   confined（无全局可变状态；值由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev2  动态内存归口（28 篇 D-45）：幅值改内联定长 ⇒ 本文件
 *                        零动态分配；算术原语的失败语义收敛为「容量超限」
 *      2026-10-21  rev1  初版（L1 数论第一批切片：内部精确算术与数论核）
 *============================================================================*/
#include "NumberTheory/Internal/Types.hpp"

#include <cstddef>

namespace xm {
namespace numtheory {
namespace {

/* ── 幅值层原语（全部作用在非负幅值上）─────────────────────────────────── */

/// 幅值比较：-1 / 0 / +1
/// @note 两个幅值均须**已规范化**（最高字非零）⇒ "先比长度"才等价于数值比较。
int32_t MagCmp(const uint32_t* a, uint32_t alen, const uint32_t* b, uint32_t blen)
{
    if (alen != blen) {
        return (alen < blen) ? -1 : 1;
    }
    for (uint32_t i = alen; i > 0u; --i) {
        const uint32_t av = a[i - 1u];
        const uint32_t bv = b[i - 1u];
        if (av != bv) {
            return (av < bv) ? -1 : 1;
        }
    }
    return 0;
}

/// 幅值加：out = |a| + |b|
/// @note `out` **不得**与 `a` / `b` 别名（调用方一律先算进局部再拷出）。
XmStatus MagAdd(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* out)
{
    const uint32_t n = (a.len > b.len) ? a.len : b.len;
    if (static_cast<int64_t>(n) + 1 > static_cast<int64_t>(kXmIBigIntMaxLimbs)) {
        return XM_UNSUPPORTED;
    }
    out->len = n;
    uint64_t carry = 0u;
    for (uint32_t i = 0u; i < n; ++i) {
        const uint64_t av = (i < a.len) ? a.mag[i] : 0u;
        const uint64_t bv = (i < b.len) ? b.mag[i] : 0u;
        const uint64_t s = av + bv + carry; /* < 2^33，不溢出 */
        out->mag[i] = static_cast<uint32_t>(s & 0xFFFFFFFFu);
        carry = s >> 32;
    }
    if (carry != 0u) {
        out->mag[n] = static_cast<uint32_t>(carry);
        out->len = n + 1u;
    }
    return XM_OK;
}

/// 幅值减：out = |a| - |b|（要求 |a| >= |b|）
/// @note `out` **不得**与 `a` / `b` 别名。
XmStatus MagSub(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* out)
{
    out->len = a.len;
    int64_t borrow = 0;
    for (uint32_t i = 0u; i < a.len; ++i) {
        const uint64_t bv = (i < b.len) ? b.mag[i] : 0u;
        int64_t s = static_cast<int64_t>(a.mag[i]) - static_cast<int64_t>(bv) - borrow;
        if (s < 0) {
            s += 0x100000000LL;
            borrow = 1;
        } else {
            borrow = 0;
        }
        out->mag[i] = static_cast<uint32_t>(s);
    }
    return XM_OK;
}

/// 幅值乘：out = |a| · |b|（朴素 O(n·m)）
/// @note `out` **不得**与 `a` / `b` 别名。
/// @note 乘积最多占 `alen + blen` 字（`|a| < 2^(32·alen)` 且 `|b| < 2^(32·blen)`）
///       ⇒ 容量恰为 `alen + blen` 足够；进位若越界（理论上不可达）⇒ 报
///       `XM_UNSUPPORTED` 而**不**静默截断。
XmStatus MagMul(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* out)
{
    if ((a.len == 0u) || (b.len == 0u)) {
        out->len = 0u;
        return XM_OK;
    }
    const int64_t need = static_cast<int64_t>(a.len) + static_cast<int64_t>(b.len);
    if (need > static_cast<int64_t>(kXmIBigIntMaxLimbs)) {
        return XM_UNSUPPORTED;
    }
    const uint32_t n = static_cast<uint32_t>(need);
    out->len = n;
    for (uint32_t i = 0u; i < n; ++i) {
        out->mag[i] = 0u;
    }
    for (uint32_t i = 0u; i < a.len; ++i) {
        const uint64_t ai = a.mag[i];
        if (ai == 0u) {
            continue;
        }
        uint64_t carry = 0u;
        for (uint32_t j = 0u; j < b.len; ++j) {
            /* ai·b[j] + carry 的上界 < 2^64（见盒式头 R1） */
            const uint64_t t = ai * static_cast<uint64_t>(b.mag[j]) + carry;
            const uint64_t s =
                static_cast<uint64_t>(out->mag[i + j]) + static_cast<uint64_t>(t & 0xFFFFFFFFu);
            out->mag[i + j] = static_cast<uint32_t>(s & 0xFFFFFFFFu);
            carry = (t >> 32) + (s >> 32);
        }
        uint32_t k = i + b.len;
        while (carry != 0u) {
            if (k >= n) {
                return XM_UNSUPPORTED; /* 理论上不可达（乘积 ≤ 2^(32·(alen+blen))） */
            }
            const uint64_t s = static_cast<uint64_t>(out->mag[k]) + carry;
            out->mag[k] = static_cast<uint32_t>(s & 0xFFFFFFFFu);
            carry = s >> 32;
            ++k;
        }
    }
    return XM_OK;
}

/// 幅值左移 k 位（乘 2^k）
/// @note `out` **不得**与 `a` 别名（左移的写位置会追上读位置）。
XmStatus MagShl(const XmIBigInt& a, uint32_t bits, XmIBigInt* out)
{
    if (a.len == 0u) {
        out->len = 0u;
        return XM_OK;
    }
    const uint32_t word = bits / 32u;
    const uint32_t rem = bits % 32u;
    const int64_t need = static_cast<int64_t>(a.len) + static_cast<int64_t>(word) + 1;
    if (need > static_cast<int64_t>(kXmIBigIntMaxLimbs)) {
        return XM_UNSUPPORTED;
    }
    const uint32_t n = static_cast<uint32_t>(need);
    for (uint32_t i = 0u; i < n; ++i) {
        out->mag[i] = 0u;
    }
    for (uint32_t i = 0u; i < a.len; ++i) {
        const uint64_t v = static_cast<uint64_t>(a.mag[i]) << rem;
        out->mag[i + word] |= static_cast<uint32_t>(v & 0xFFFFFFFFu);
        out->mag[i + word + 1u] |= static_cast<uint32_t>(v >> 32);
    }
    out->len = n;
    return XM_OK;
}

/// 幅值右移 k 位（除 2^k，向下取整）
/// @note 与左移不同，本原语的写位置**永远落后于**读位置 ⇒ 允许 `out` 与 `a` 别名。
XmStatus MagShr(const XmIBigInt& a, uint32_t bits, XmIBigInt* out)
{
    if (a.len == 0u) {
        out->len = 0u;
        return XM_OK;
    }
    const uint32_t word = bits / 32u;
    const uint32_t rem = bits % 32u;
    if (word >= a.len) {
        out->len = 0u;
        return XM_OK;
    }
    const uint32_t n = a.len - word;
    for (uint32_t i = 0u; i < n; ++i) {
        uint64_t v = a.mag[i + word] >> rem;
        if ((rem != 0u) && ((i + word + 1u) < a.len)) {
            v |= static_cast<uint64_t>(a.mag[i + word + 1u]) << (32u - rem);
        }
        out->mag[i] = static_cast<uint32_t>(v & 0xFFFFFFFFu);
    }
    out->len = n;
    return XM_OK;
}

/// 尾部零位数（幅值；空 ⇒ 返回 32，表示"没有可数的零位"）
uint32_t MagCtz(const uint32_t* a, uint32_t len)
{
    for (uint32_t i = 0u; i < len; ++i) {
        if (a[i] != 0u) {
            uint32_t z = 0u;
            uint32_t w = a[i];
            while ((w & 1u) == 0u) {
                w >>= 1;
                ++z;
            }
            return i * 32u + z;
        }
    }
    return 32u;
}

/// 幅值的位长（最高非零位下标 + 1）；空 ⇒ 0
int32_t MagBitLength(const uint32_t* a, uint32_t len)
{
    for (uint32_t i = len; i > 0u; --i) {
        if (a[i - 1u] != 0u) {
            uint32_t w = a[i - 1u];
            uint32_t bits = 0u;
            while (w != 0u) {
                w >>= 1;
                ++bits;
            }
            return static_cast<int32_t>(i - 1u) * 32 + static_cast<int32_t>(bits);
        }
    }
    return 0;
}

/// 幅值的低位（取低 bits 位，bits ≤ 32）
uint32_t MagLowBits(const uint32_t* a, uint32_t len, uint32_t bits)
{
    if ((len == 0u) || (bits == 0u)) {
        return 0u;
    }
    const uint32_t word = bits / 32u;
    if (word >= len) {
        return 0u;
    }
    const uint32_t rem = bits % 32u;
    const uint64_t v = static_cast<uint64_t>(a[word]) & ((1ULL << rem) - 1ULL);
    return static_cast<uint32_t>(v);
}

/// 幅值整除取余（二进制长除法）：q = |a| / |b|、r = |a| % |b|
/// @note `q` / `r` **不得**与 `a` / `b` 别名。
XmStatus MagDivMod(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* q, XmIBigInt* r)
{
    q->len = 0u;
    r->len = 0u;
    if (b.len == 0u) {
        return XM_DOMAIN;
    }
    if (MagCmp(a.mag, a.len, b.mag, b.len) < 0) {
        XmI_BigCopyMag(a, r);
        return XM_OK;
    }
    q->len = a.len;
    for (uint32_t i = 0u; i < a.len; ++i) {
        q->mag[i] = 0u;
    }
    XmIBigInt rem;
    rem.len = 1u;
    rem.mag[0] = 0u;
    const int32_t bits = MagBitLength(a.mag, a.len);
    for (int32_t i = bits - 1; i >= 0; --i) {
        /* rem = rem · 2 */
        uint64_t carry = 0u;
        for (uint32_t k = 0u; k < rem.len; ++k) {
            const uint64_t v = (static_cast<uint64_t>(rem.mag[k]) << 1) | carry;
            rem.mag[k] = static_cast<uint32_t>(v & 0xFFFFFFFFu);
            carry = v >> 32;
        }
        if (carry != 0u) {
            if (rem.len >= static_cast<uint32_t>(kXmIBigIntMaxLimbs)) {
                return XM_UNSUPPORTED; /* 余数上界为 |b| ⇒ 理论上不可达 */
            }
            rem.mag[rem.len] = static_cast<uint32_t>(carry);
            rem.len += 1u;
        }
        /* rem += 第 i 位 */
        const uint32_t idx = static_cast<uint32_t>(i);
        const uint32_t word = idx / 32u;
        const uint32_t off = idx % 32u;
        if (((a.mag[word] >> off) & 1u) != 0u) {
            uint64_t c = 1u;
            for (uint32_t k = 0u; k < rem.len && c != 0u; ++k) {
                const uint64_t v = static_cast<uint64_t>(rem.mag[k]) + c;
                rem.mag[k] = static_cast<uint32_t>(v & 0xFFFFFFFFu);
                c = v >> 32;
            }
            if (c != 0u) {
                if (rem.len >= static_cast<uint32_t>(kXmIBigIntMaxLimbs)) {
                    return XM_UNSUPPORTED; /* 理论上不可达 */
                }
                rem.mag[rem.len] = static_cast<uint32_t>(c);
                rem.len += 1u;
            }
        }
        /* 若 rem >= |b| 则减一次并置位 */
        if (MagCmp(rem.mag, rem.len, b.mag, b.len) >= 0) {
            XmIBigInt t;
            const XmStatus st = MagSub(rem, b, &t);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            /* ⚠ **必须裁剪高位零字**：减法后的结果可能带高位零字（例如 {0, 5}），
             * 而 `MagCmp` 的"先比长度"只在**规范化**幅值上等价于数值比较 ⇒ 不裁剪
             * 就把「值 5、长度 2」判成大于「值 8、长度 1」⇒ 减法前提被破坏 ⇒
             * 商与余数全错（这是本轮实测抓到的真缺陷）。 */
            while ((t.len > 0u) && (t.mag[t.len - 1u] == 0u)) {
                --t.len;
            }
            if (t.len == 0u) {
                t.mag[0] = 0u; /* 零的统一表示：{0}（非空 ⇒ 后续按下标访问安全） */
                t.len = 1u;
            }
            XmI_BigCopyMag(t, &rem);
            q->mag[word] |= (1u << off);
        }
    }
    XmI_BigCopyMag(rem, r);
    return XM_OK;
}

/// 幅值 gcd（二进制 gcd / Stein）：只用移位与减法
/// @note **每一步都必须去掉高位零字**：`MagCmp` 的"先比长度再比字"只有在
///       **规范化**的幅值上才等价于数值比较 ⇒ 减法之后若不裁剪，`MagCmp` 会把
///       「值 0、长度 2」的尾数判成"大于"「值 5、长度 1」的尾数 ⇒ 减法的前提
///       被破坏 ⇒ 结果错乱甚至不终止。
/// @warning ⚠ **两个操作数必须各自按自己的 ctz 归一**（不能都只减去
///          `min(ctz(a), ctz(b))`）：Stein 的每一步是
///          `b = (b - a) >> ctz(b - a)`，而该右移的**合法性前提是「a 为奇数」**
///          （否则 `gcd(a, 2^k·b') ≠ gcd(a, b')`）。若只减去公共的 min，
///          则 ctz 较大的一方仍是偶数；而循环里的 `a.swap(b)` 又会把偶数
///          换到 `a` 上 ⇒ `b - a` 恒为奇数 ⇒ `ctz` 恒为 0 ⇒ **不再右移**
///          ⇒ 循环退化成 O(b/a) 次减法（本轮实测在 192 位与 159 位的操作数上
///          表现为**假性挂死**：结果看似在算，实则永不收敛）。
XmStatus MagGcd(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* out)
{
    XmIBigInt x;
    XmIBigInt y;
    XmI_BigCopyMag(a, &x);
    XmI_BigCopyMag(b, &y);
    /* 裁剪高位零字（规范化）：MagCmp 的长度比较只对规范化幅值成立 */
    while ((x.len > 0u) && (x.mag[x.len - 1u] == 0u)) {
        --x.len;
    }
    while ((y.len > 0u) && (y.mag[y.len - 1u] == 0u)) {
        --y.len;
    }
    if (x.len == 0u) {
        XmI_BigCopyMag(y, out);
        return XM_OK;
    }
    if (y.len == 0u) {
        XmI_BigCopyMag(x, out);
        return XM_OK;
    }
    /* 公共的 2 因子：gcd(a, b) = 2^shift · gcd(a_odd, b_odd)，
     * 其中 a_odd、b_odd 分别是 a、b **各自**去掉全部 2 因子后的奇数 */
    const uint32_t cta = MagCtz(x.mag, x.len);
    const uint32_t ctb = MagCtz(y.mag, y.len);
    uint32_t shift = cta;
    if (ctb < shift) {
        shift = ctb;
    }
    /* **各自**归一 ⇒ x、y 都成为奇数 ⇒ 循环内 `y - x` 恒为偶数 ⇒ ctz ≥ 1
     * ⇒ 每轮至少把 y 砍掉一半 ⇒ 迭代次数 O(位数) ⇒ 必然收敛 */
    XmStatus st = MagShr(x, cta, &x);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    while ((x.len > 0u) && (x.mag[x.len - 1u] == 0u)) {
        --x.len;
    }
    st = MagShr(y, ctb, &y);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    while ((y.len > 0u) && (y.mag[y.len - 1u] == 0u)) {
        --y.len;
    }
    while (y.len > 0u) {
        if (MagCmp(x.mag, x.len, y.mag, y.len) > 0) {
            XmIBigInt tmp;
            XmI_BigCopyMag(x, &tmp);
            XmI_BigCopyMag(y, &x);
            XmI_BigCopyMag(tmp, &y);
        }
        XmIBigInt t;
        st = MagSub(y, x, &t);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        while ((t.len > 0u) && (t.mag[t.len - 1u] == 0u)) {
            --t.len;
        }
        XmI_BigCopyMag(t, &y);
        if (y.len == 0u) {
            break;
        }
        st = MagShr(y, MagCtz(y.mag, y.len), &y);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        while ((y.len > 0u) && (y.mag[y.len - 1u] == 0u)) {
            --y.len;
        }
    }
    st = MagShl(x, shift, out);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    while ((out->len > 0u) && (out->mag[out->len - 1u] == 0u)) {
        --out->len;
    }
    return XM_OK;
}

} /* namespace */

/* ── 公开给本层的原语 ─────────────────────────────────────────────────────── */

void XmI_BigNormalize(XmIBigInt* v)
{
    uint32_t n = v->len;
    while ((n > 0u) && (v->mag[n - 1u] == 0u)) {
        --n;
    }
    v->len = n;
    if (v->len == 0u) {
        v->sign = 0;
    } else if (v->sign == 0) {
        v->sign = 1;
    }
}

XmStatus XmI_BigFromU64(uint64_t v, XmIBigInt* out)
{
    out->sign = 0;
    out->len = 0u;
    if (v == 0u) {
        return XM_OK;
    }
    out->mag[0] = static_cast<uint32_t>(v & 0xFFFFFFFFu);
    out->len = 1u;
    const uint32_t hi = static_cast<uint32_t>(v >> 32);
    if (hi != 0u) {
        out->mag[1] = hi;
        out->len = 2u;
    }
    out->sign = 1;
    return XM_OK;
}

XmStatus XmI_BigFromI64(int64_t v, XmIBigInt* out)
{
    if (v < 0) {
        /* 取幅值：-(v) 用无符号运算，避免 INT64_MIN 取负溢出 */
        const uint64_t mag = static_cast<uint64_t>(-(v + 1)) + 1u;
        const XmStatus st = XmI_BigFromU64(mag, out);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        out->sign = -1;
        return XM_OK;
    }
    return XmI_BigFromU64(static_cast<uint64_t>(v), out);
}

XmStatus XmI_BigFromDecimal(const char* s, XmIBigInt* out)
{
    if ((s == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (s[0] == '\0') {
        return XM_BAD_PARAM;
    }
    XmIBigInt acc;
    acc.sign = 0;
    acc.len = 0u;
    XmIBigInt ten;
    XmStatus st = XmI_BigFromU64(10u, &ten);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (const char* p = s; *p != '\0'; ++p) {
        if ((*p < '0') || (*p > '9')) {
            return XM_BAD_PARAM;
        }
        const uint32_t digit = static_cast<uint32_t>(*p - '0');
        XmIBigInt scaled;
        st = XmI_BigMul(acc, ten, &scaled);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt addend;
        st = XmI_BigFromU64(digit, &addend);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt sum;
        st = XmI_BigAdd(scaled, addend, &sum);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmI_BigCopyValue(sum, &acc);
    }
    XmI_BigCopyValue(acc, out);
    return XM_OK;
}

int32_t XmI_BigCmp(const XmIBigInt& a, const XmIBigInt& b)
{
    if (a.sign != b.sign) {
        return (a.sign < b.sign) ? -1 : 1;
    }
    if (a.sign == 0) {
        return 0;
    }
    const int32_t m = MagCmp(a.mag, a.len, b.mag, b.len);
    return (a.sign < 0) ? -m : m;
}

XmStatus XmI_BigAdd(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* out)
{
    if (a.sign == 0) {
        XmI_BigCopyValue(b, out);
        return XM_OK;
    }
    if (b.sign == 0) {
        XmI_BigCopyValue(a, out);
        return XM_OK;
    }
    XmIBigInt res;
    res.sign = 0;
    res.len = 0u;
    if (a.sign == b.sign) {
        const XmStatus st = MagAdd(a, b, &res);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        res.sign = a.sign;
    } else {
        const int32_t cmp = MagCmp(a.mag, a.len, b.mag, b.len);
        if (cmp == 0) {
            res.sign = 0;
            res.len = 0u;
        } else if (cmp > 0) {
            const XmStatus st = MagSub(a, b, &res);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            res.sign = a.sign;
        } else {
            const XmStatus st = MagSub(b, a, &res);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            res.sign = b.sign;
        }
    }
    XmI_BigNormalize(&res);
    XmI_BigCopyValue(res, out);
    return XM_OK;
}

XmStatus XmI_BigSub(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* out)
{
    XmIBigInt neg;
    XmI_BigCopyMag(b, &neg);
    neg.sign = -b.sign;
    return XmI_BigAdd(a, neg, out);
}

XmStatus XmI_BigMul(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* out)
{
    if ((a.sign == 0) || (b.sign == 0)) {
        out->sign = 0;
        out->len = 0u;
        return XM_OK;
    }
    XmIBigInt res;
    res.sign = 0;
    res.len = 0u;
    const XmStatus st = MagMul(a, b, &res);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    res.sign = (a.sign == b.sign) ? 1 : -1;
    XmI_BigNormalize(&res);
    XmI_BigCopyValue(res, out);
    return XM_OK;
}

XmStatus XmI_BigDivMod(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* q, XmIBigInt* r)
{
    if (b.sign == 0) {
        return XM_DOMAIN;
    }
    if (a.sign == 0) {
        q->sign = 0;
        q->len = 0u;
        r->sign = 0;
        r->len = 0u;
        return XM_OK;
    }
    XmIBigInt qq;
    XmIBigInt rr;
    qq.sign = 0;
    qq.len = 0u;
    rr.sign = 0;
    rr.len = 0u;
    const XmStatus st = MagDivMod(a, b, &qq, &rr);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    /* 除数为正 ⇒ 商的符号随被除数；除数为负 ⇒ 商的符号翻转，余数随被除数 */
    qq.sign = (b.sign > 0) ? a.sign : -a.sign;
    rr.sign = a.sign;
    XmI_BigNormalize(&qq);
    XmI_BigNormalize(&rr);
    XmI_BigCopyValue(qq, q);
    XmI_BigCopyValue(rr, r);
    return XM_OK;
}

XmStatus XmI_BigGcd(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* out)
{
    XmIBigInt res;
    res.sign = 0;
    res.len = 0u;
    const XmStatus st = MagGcd(a, b, &res);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigNormalize(&res);
    res.sign = (res.len == 0u) ? 0 : 1;
    XmI_BigCopyValue(res, out);
    return XM_OK;
}

XmStatus XmI_BigPow(const XmIBigInt& base, uint32_t exp, XmIBigInt* out)
{
    XmIBigInt acc;
    XmStatus st0 = XmI_BigFromU64(1u, &acc);
    if (!XM_SUCCEEDED(st0)) {
        return st0;
    }
    XmIBigInt b;
    XmI_BigCopyValue(base, &b);
    uint32_t e = exp;
    while (e != 0u) {
        if ((e & 1u) != 0u) {
            XmIBigInt t;
            const XmStatus st = XmI_BigMul(acc, b, &t);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            XmI_BigCopyValue(t, &acc);
        }
        e >>= 1;
        if (e != 0u) {
            XmIBigInt sq;
            const XmStatus st = XmI_BigMul(b, b, &sq);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            XmI_BigCopyValue(sq, &b);
        }
    }
    XmI_BigCopyValue(acc, out);
    return XM_OK;
}

int32_t XmI_BigBitLength(const XmIBigInt& v)
{
    return MagBitLength(v.mag, v.len);
}

XmStatus XmI_BigToI64(const XmIBigInt& v, int64_t* out)
{
    const int32_t bits = MagBitLength(v.mag, v.len);
    if (bits < 64) {
        uint64_t mag = 0u;
        for (uint32_t i = 0u; i < v.len; ++i) {
            mag |= static_cast<uint64_t>(v.mag[i]) << (32u * i);
        }
        *out = (v.sign < 0) ? -static_cast<int64_t>(mag) : static_cast<int64_t>(mag);
        return XM_OK;
    }
    if ((bits == 64) && (v.sign < 0)) {
        /* 唯一可表示的越界情形：-2^63 */
        uint64_t mag = 0u;
        for (uint32_t i = 0u; i < v.len; ++i) {
            mag |= static_cast<uint64_t>(v.mag[i]) << (32u * i);
        }
        if (mag == (1ULL << 63)) {
            *out = INT64_MIN;
            return XM_OK;
        }
    }
    return XM_NUMERIC;
}

XmStatus XmI_BigShl(const XmIBigInt& v, uint32_t bits, XmIBigInt* out)
{
    if (v.sign < 0) {
        return XM_DOMAIN; /* 移位原语只对非负幅值定义（避免"负数的算术右移"歧义） */
    }
    XmIBigInt res;
    res.sign = v.sign;
    res.len = 0u;
    const XmStatus st = MagShl(v, bits, &res);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigNormalize(&res);
    XmI_BigCopyValue(res, out);
    return XM_OK;
}

XmStatus XmI_BigShr(const XmIBigInt& v, uint32_t bits, XmIBigInt* out)
{
    if (v.sign < 0) {
        return XM_DOMAIN; /* 同上：非负幅值语义 */
    }
    XmIBigInt res;
    res.sign = v.sign;
    res.len = 0u;
    const XmStatus st = MagShr(v, bits, &res);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigNormalize(&res);
    XmI_BigCopyValue(res, out);
    return XM_OK;
}

bool XmI_BigIsEven(const XmIBigInt& v)
{
    if (v.len == 0u) {
        return true;
    }
    return (v.mag[0] & 1u) == 0u;
}

bool XmI_BigIsZero(const XmIBigInt& v)
{
    return v.sign == 0;
}

/* ── 模运算核 ─────────────────────────────────────────────────────────────── */

XmStatus XmI_BigModMul(const XmIBigInt& a, const XmIBigInt& b, const XmIBigInt& m, XmIBigInt* out)
{
    if (m.sign <= 0) {
        return XM_DOMAIN;
    }
    XmIBigInt t;
    XmStatus st = XmI_BigMul(a, b, &t);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt q;
    XmIBigInt r;
    st = XmI_BigDivMod(t, m, &q, &r);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_BigCopyValue(r, out);
    return XM_OK;
}

XmStatus XmI_BigModPow(const XmIBigInt& base, const XmIBigInt& exp, const XmIBigInt& m,
                        XmIBigInt* out)
{
    if (m.sign <= 0) {
        return XM_DOMAIN;
    }
    XmIBigInt acc;
    XmStatus st = XmI_BigFromU64(1u, &acc);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmIBigInt b;
    XmIBigInt q0;
    st = XmI_BigDivMod(base, m, &q0, &b); /* b = base mod m */
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int32_t bits = XmI_BigBitLength(exp);
    for (int32_t i = bits - 1; i >= 0; --i) {
        XmIBigInt sq;
        st = XmI_BigModMul(acc, acc, m, &sq);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmI_BigCopyValue(sq, &acc);
        const uint32_t idx = static_cast<uint32_t>(i);
        const uint32_t word = idx / 32u;
        const uint32_t off = idx % 32u;
        if (((exp.mag[word] >> off) & 1u) != 0u) {
            XmIBigInt t;
            st = XmI_BigModMul(acc, b, m, &t);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            XmI_BigCopyValue(t, &acc);
        }
    }
    XmI_BigCopyValue(acc, out);
    return XM_OK;
}

int32_t XmI_BigJacobi(const XmIBigInt& a, const XmIBigInt& n)
{
    if ((n.sign <= 0) || XmI_BigIsEven(n)) {
        return 0;
    }
    XmIBigInt aa;
    XmI_BigCopyValue(a, &aa);
    int32_t j = 1;
    if (aa.sign < 0) {
        /* (a/n) = (−1/n)·(|a|/n)，而 (−1/n) = +1 当 n ≡ 1 (mod 4)、−1 当 n ≡ 3 (mod 4) */
        if (MagLowBits(n.mag, n.len, 2u) == 3u) {
            j = -j;
        }
        XmIBigInt neg;
        XmI_BigCopyMag(aa, &neg);
        neg.sign = 1;
        XmI_BigCopyValue(neg, &aa);
    }
    XmIBigInt nn;
    XmI_BigCopyValue(n, &nn);
    XmIBigInt q;
    XmIBigInt r;
    if (XmI_BigDivMod(aa, nn, &q, &r) != XM_OK) {
        return 0;
    }
    XmI_BigCopyValue(r, &aa);
    while (!XmI_BigIsZero(aa)) {
        while (XmI_BigIsEven(aa)) {
            XmIBigInt half;
            const XmStatus st = XmI_BigShr(aa, 1u, &half);
            if (!XM_SUCCEEDED(st)) {
                return 0;
            }
            XmI_BigCopyValue(half, &aa);
            const uint32_t nm = MagLowBits(nn.mag, nn.len, 3u);
            if ((nm == 3u) || (nm == 5u)) {
                j = -j;
            }
        }
        XmIBigInt tmp;
        XmI_BigCopyValue(aa, &tmp);
        XmI_BigCopyValue(nn, &aa);
        XmI_BigCopyValue(tmp, &nn);
        if ((MagLowBits(aa.mag, aa.len, 2u) == 3u) && (MagLowBits(nn.mag, nn.len, 2u) == 3u)) {
            j = -j;
        }
        if (XmI_BigDivMod(aa, nn, &q, &r) != XM_OK) {
            return 0;
        }
        XmI_BigCopyValue(r, &aa);
    }
    if ((nn.sign == 1) && (nn.len == 1u) && (nn.mag[0] == 1u)) {
        return j;
    }
    return 0;
}

/* ── 自检 ─────────────────────────────────────────────────────────────────── */

namespace {

/// 自检用的确定性伪随机数（SplitMix64）；种子固定 ⇒ 自检**逐次可复现**
uint64_t SelfCheckNext(uint64_t* state)
{
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

/// 自检用的小规模随机整数（幅值 ≤ 2^96，避免自检本身跑成性能测试）
/// @param[in,out] state 伪随机状态
/// @param[in]     limbs 尾数字数（**调用方必须变化** ⇒ 参与运算的两个操作数
///                      **字数不同** ⇒ `MagCmp` 的「先比长度」分支被真正走到；
///                      否则同字数的操作数会让长度比较恰好正确 ⇒ 漏检）
XmIBigInt SelfCheckRand(uint64_t* state, int32_t limbs)
{
    XmIBigInt v;
    v.sign = 1;
    v.len = static_cast<uint32_t>(limbs);
    for (int32_t i = 0; i < limbs; ++i) {
        v.mag[static_cast<uint32_t>(i)] = static_cast<uint32_t>(SelfCheckNext(state) & 0xFFFFFFFFu);
    }
    XmI_BigNormalize(&v);
    return v;
}

/// **Euclid 口径的 gcd**（**与 Stein 二进制 gcd 算法族不同**）
/// @note 存在的唯一目的：充当 `MagGcd`（只用移位与减法）的**独立 oracle**。
///       两条路径的失效模式不同源（一个靠减法与移位，一个靠除法）⇒ 互校有效。
XmStatus SelfCheckEuclidGcd(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* out)
{
    XmIBigInt x;
    XmIBigInt y;
    XmI_BigCopyValue(a, &x);
    XmI_BigCopyValue(b, &y);
    if (x.sign < 0) {
        x.sign = 1;
    }
    if (y.sign < 0) {
        y.sign = 1;
    }
    while (!XmI_BigIsZero(y)) {
        XmIBigInt q;
        XmIBigInt r;
        const XmStatus st = XmI_BigDivMod(x, y, &q, &r);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmI_BigCopyValue(y, &x);
        XmI_BigCopyValue(r, &y);
    }
    XmI_BigCopyValue(x, out);
    return XM_OK;
}

/// 自检用的**手算金标准表**（小规模，gcd 与除法各一组）
/// @note 这些值是**人工/外部算术**核出来的常量，与被测实现**没有任何代码共用**
///       ⇒ 构成与算法无关的第三类 oracle（表格 vs Stein vs Euclid）。
struct SelfCheckGolden {
    int64_t a;
    int64_t b;
    int64_t gcd;
    int64_t quot;
    int64_t rem;
};

constexpr SelfCheckGolden kSelfCheckGolden[] = {
    {12, 18, 6, 0, 12},
    {1071, 462, 21, 2, 147},
    {1000, 7, 1, 142, 6},
    {1024, 4096, 1024, 0, 1024},
    {99991, 99989, 1, 1, 2},
    {123456789, 987654321, 9, 0, 123456789},
    {581777702256640LL, 1099510579200LL, 3331850240LL, 529, 136605859840LL},
    {2, 2, 2, 1, 0},
    {17, 5, 1, 3, 2},
};

} /* namespace */

int32_t XmI_BigSelfCheck(void)
{
    int32_t failures = 0;
    uint64_t state = 0x5EED1234ABCD0001ULL;

    /* ── 金标准表：gcd 与除法（跨字长）───────────────────────────────────── */
    for (const SelfCheckGolden& k : kSelfCheckGolden) {
        XmIBigInt a;
        XmIBigInt b;
        XmIBigInt g;
        XmIBigInt q;
        XmIBigInt r;
        int64_t gv = 0;
        int64_t qv = 0;
        int64_t rv = 0;
        if ((XmI_BigFromI64(k.a, &a) != XM_OK) || (XmI_BigFromI64(k.b, &b) != XM_OK)) {
            ++failures;
            continue;
        }
        if (XmI_BigGcd(a, b, &g) != XM_OK) {
            ++failures;
            continue;
        }
        if ((XmI_BigToI64(g, &gv) != XM_OK) || (gv != k.gcd)) {
            ++failures;
        }
        if (XmI_BigDivMod(a, b, &q, &r) != XM_OK) {
            ++failures;
            continue;
        }
        if ((XmI_BigToI64(q, &qv) != XM_OK) || (qv != k.quot)) {
            ++failures;
        }
        if ((XmI_BigToI64(r, &rv) != XM_OK) || (rv != k.rem)) {
            ++failures;
        }
        /* Euclid 口径也必须与金标准一致（两条独立算法 + 一张外部表） */
        XmIBigInt ge;
        if (SelfCheckEuclidGcd(a, b, &ge) != XM_OK) {
            ++failures;
            continue;
        }
        int64_t gev = 0;
        if ((XmI_BigToI64(ge, &gev) != XM_OK) || (gev != k.gcd)) {
            ++failures;
        }
    }

    for (int32_t iter = 0; iter < 64; ++iter) {
        /* **两个操作数的字数刻意不同**（1..8 与 1..8 的任意组合）：这正是
         * 「先比长度」的比较分支被走到的前提；同字数操作数会让长度比较
         * 恰好等价于数值比较 ⇒ 真实缺陷被掩盖（这是上一轮假绿的根因）。 */
        const int32_t la = 1 + static_cast<int32_t>(SelfCheckNext(&state) % 8u);
        const int32_t lb = 1 + static_cast<int32_t>(SelfCheckNext(&state) % 8u);
        const XmIBigInt a = SelfCheckRand(&state, la);
        const XmIBigInt b = SelfCheckRand(&state, lb);
        const XmIBigInt c = SelfCheckRand(&state, 1 + static_cast<int32_t>(SelfCheckNext(&state) % 8u));

        XmIBigInt t1;
        XmIBigInt t2;
        XmIBigInt t3;

        /* 往返律：(a + b) - b == a */
        if (XmI_BigAdd(a, b, &t1) != XM_OK) {
            ++failures;
            continue;
        }
        if (XmI_BigSub(t1, b, &t2) != XM_OK) {
            ++failures;
            continue;
        }
        if (XmI_BigCmp(t2, a) != 0) {
            ++failures;
        }

        /* 交换律：a + b == b + a */
        if (XmI_BigAdd(a, b, &t1) != XM_OK) {
            ++failures;
            continue;
        }
        if (XmI_BigAdd(b, a, &t2) != XM_OK) {
            ++failures;
            continue;
        }
        if (XmI_BigCmp(t1, t2) != 0) {
            ++failures;
        }

        /* 分配律：a · (b + c) == a·b + a·c */
        if (XmI_BigAdd(b, c, &t1) != XM_OK) {
            ++failures;
            continue;
        }
        if (XmI_BigMul(a, t1, &t2) != XM_OK) {
            ++failures;
            continue;
        }
        if (XmI_BigMul(a, b, &t1) != XM_OK) {
            ++failures;
            continue;
        }
        if (XmI_BigMul(a, c, &t3) != XM_OK) {
            ++failures;
            continue;
        }
        if (XmI_BigAdd(t1, t3, &t1) != XM_OK) {
            ++failures;
            continue;
        }
        if (XmI_BigCmp(t1, t2) != 0) {
            ++failures;
        }

        /* 除法不变量：q·b + r == a 且 |r| < |b| */
        if (XmI_BigDivMod(a, b, &t1, &t2) != XM_OK) {
            ++failures;
            continue;
        }
        if (XmI_BigMul(t1, b, &t3) != XM_OK) {
            ++failures;
            continue;
        }
        if (XmI_BigAdd(t3, t2, &t3) != XM_OK) {
            ++failures;
            continue;
        }
        if (XmI_BigCmp(t3, a) != 0) {
            ++failures;
        }
        {
            XmIBigInt absr;
            XmIBigInt absb;
            XmI_BigCopyMag(t2, &absr);
            absr.sign = (absr.len == 0u) ? 0 : 1;
            XmI_BigCopyMag(b, &absb);
            absb.sign = 1;
            if (XmI_BigCmp(absr, absb) >= 0) {
                ++failures;
            }
        }

        /* gcd 的整除性：g | a 且 g | b，且 g == gcd(b, a mod b) */
        {
            XmIBigInt g;
            XmIBigInt g2;
            XmIBigInt q2;
            XmIBigInt r2;
            if (XmI_BigGcd(a, b, &g) != XM_OK) {
                ++failures;
                continue;
            }
            if (XmI_BigDivMod(a, g, &q2, &r2) != XM_OK) {
                ++failures;
                continue;
            }
            if (!XmI_BigIsZero(r2)) {
                ++failures;
            }
            if (XmI_BigDivMod(b, g, &q2, &r2) != XM_OK) {
                ++failures;
                continue;
            }
            if (!XmI_BigIsZero(r2)) {
                ++failures;
            }
            if (XmI_BigDivMod(a, b, &q2, &r2) != XM_OK) {
                ++failures;
                continue;
            }
            if (XmI_BigGcd(b, r2, &g2) != XM_OK) {
                ++failures;
                continue;
            }
            if (XmI_BigCmp(g, g2) != 0) {
                ++failures;
            }
            /* ⚠ `g == gcd(b, a mod b)` 与被测**同源**（同一族 Stein/递推关系）
             * ⇒ 不是独立 oracle。真正的独立 oracle 是 **Euclid 口径**的 gcd
             * （用除法迭代，失效模式与 Stein 不同源）。 */
            XmIBigInt ge;
            if (SelfCheckEuclidGcd(a, b, &ge) != XM_OK) {
                ++failures;
                continue;
            }
            if (XmI_BigCmp(g, ge) != 0) {
                ++failures;
            }
        }

        /* 幂：a^0 == 1、a^1 == a、a^2 == a·a */
        {
            XmIBigInt p0;
            XmIBigInt p1;
            XmIBigInt p2;
            XmIBigInt sq;
            XmIBigInt one;
            if ((XmI_BigPow(a, 0u, &p0) != XM_OK) || (XmI_BigPow(a, 1u, &p1) != XM_OK) ||
                (XmI_BigPow(a, 2u, &p2) != XM_OK) || (XmI_BigMul(a, a, &sq) != XM_OK) ||
                (XmI_BigFromU64(1u, &one) != XM_OK)) {
                ++failures;
                continue;
            }
            if ((XmI_BigCmp(p0, one) != 0) || (XmI_BigCmp(p1, a) != 0) ||
                (XmI_BigCmp(p2, sq) != 0)) {
                ++failures;
            }
        }

        /* 位长一致性：2^k 的位长恰为 k+1 */
        {
            XmIBigInt two;
            XmIBigInt p;
            if ((XmI_BigFromU64(2u, &two) != XM_OK) || (XmI_BigPow(two, 40u, &p) != XM_OK)) {
                ++failures;
                continue;
            }
            if (XmI_BigBitLength(p) != 41) {
                ++failures;
            }
        }

        /* int64 往返 */
        {
            XmIBigInt small;
            int64_t back = 0;
            if ((XmI_BigFromI64(-1234567890123LL, &small) != XM_OK) ||
                (XmI_BigToI64(small, &back) != XM_OK) || (back != -1234567890123LL)) {
                ++failures;
            }
        }
    }
    return failures;
}

} /* namespace numtheory */
} /* namespace xm */
