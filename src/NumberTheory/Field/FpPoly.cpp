/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   FpPoly.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / field（有限域上的多项式算术）
 *  职责:   `F_p[x]` 的加减乘、带余除法、GCD、求值与不可约性判定
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 `F_p[x]` 用「调用方视图 + 两段式缓冲」，不引入不透明句柄**：域上多
 *      项式的系数是 `uint32` 残类，数组长度 = 次数 + 1 ⇒ 让调用方提供数组（视图）
 *      与输出缓冲（本层只写不持有）既**零分配**、又不产生所有权歧义，也与 L0 的
 *      `XmBigInt_ToStr` 房规一致（`cap == 0` 是**查询**而不是失败）。
 *
 *      **R2 不可约性判定用 Rabin 判据**：次数 `d` 的 `f` 在 `F_p` 上不可约 ⟺
 *      `x^(p^d) ≡ x (mod f)` 且对 `d` 的每个素因子 `ℓ` 有
 *      `gcd(x^(p^(d/ℓ)) - x, f) = 1`。判据与「试除找因子」属**不同算法族**
 *      ⇒ 可与因式分解路径互校。
 *
 *      **R3 模乘在任何输入下不得溢出**：系数恒落在 `[0, p)` ⇒ 两个系数之积
 *      `< p² < 2^64` ⇒ 用 64 位中间量即可（05 篇 §4.3 纪律 12 的硬要求）。
 *      卷积的累加**逐项取模**（不是先累加再取模）⇒ 中间量恒 < 2^64。
 *
 *      **R4 内部临时量走层内缓冲（`XmI_Buffer`）**：本仓以 `-fno-exceptions`
 *      构建 ⇒ 标准库容器分配失败会终止进程 ⇒ 临时量走 Core 分配原语并显式判
 *      NULL（28 篇 D-45 ③）。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/alloc、numtheory/internal/field、numtheory/field（公共头）、
 *          core/status
 *  导出:   XmNumberTheory_FieldPolyAdd、XmNumberTheory_FieldPolySub、
 *          XmNumberTheory_FieldPolyMul、XmNumberTheory_FieldPolyDivMod、
 *          XmNumberTheory_FieldPolyGcd、XmNumberTheory_FieldPolyEval、
 *          XmNumberTheory_FieldPolyIsIrreducible
 *  不变量: 输出系数恒落在 `[0, p)`；末项系数非零（零系数被裁掉）；GCD 首一；
 *          失败路径不改写数据（`XM_OVERFLOW` 只写需求数）
 *  线程:   confined（缓冲由调用方独占；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式与有限域）
 *============================================================================*/
#include "NumberTheory/Internal/Alloc.hpp"
#include "NumberTheory/Internal/Field.hpp"

#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Field.h"

#include <cstdint>
#include <utility>

namespace {

using xm::numtheory::XmI_Buffer;

/// 域上多项式的内部缓冲（系数低次在前；末项非零 ⇒ 次数 = count - 1）
///
/// **为什么显式声明移动语义**：`XmI_Buffer` 禁拷贝（只可移动）⇒ 本结构的**隐式
/// 拷贝赋值被删除** ⇒ `a = b`（b 是左值）只能选到已删除的拷贝赋值而编译失败。
/// Euclid 循环里的 `A = B; B = r;` 必须显式走移动。
struct PolyBuf {
    XmI_Buffer<uint32_t> data; ///< 系数数组
    int32_t count = 0;         ///< 有效系数个数（0 ⇒ 零多项式）

    PolyBuf() = default;
    PolyBuf(const PolyBuf&) = delete;
    PolyBuf& operator=(const PolyBuf&) = delete;
    PolyBuf(PolyBuf&&) = default;
    PolyBuf& operator=(PolyBuf&&) = default;
};

/// 写入缓冲（拷贝 + 裁掉末尾零系数）
XmStatus SetPoly(PolyBuf* buf, const uint32_t* src, int32_t count)
{
    buf->count = 0;
    if (count <= 0) {
        return XM_OK;
    }
    int32_t n = count;
    while ((n > 0) && (src[n - 1] == 0u)) {
        --n;
    }
    if (n == 0) {
        return XM_OK;
    }
    const XmStatus st = buf->data.Resize(static_cast<size_t>(n));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < n; ++i) {
        buf->data[static_cast<size_t>(i)] = src[i];
    }
    buf->count = n;
    return XM_OK;
}

/// 两段式输出：查询 / 溢出 / 填充
XmStatus PublishBuf(XmFPolyBuf* out, const uint32_t* coeffs, int32_t count)
{
    int32_t n = count;
    while ((n > 0) && (coeffs[n - 1] == 0u)) {
        --n;
    }
    if (out->cap == 0) {
        out->count = n; /* 查询模式：写需求数，不是失败 */
        return XM_OK;
    }
    if (out->cap < n) {
        out->count = n; /* 溢出：写需求数，**不写**数据 */
        return XM_OVERFLOW;
    }
    for (int32_t i = 0; i < n; ++i) {
        out->data[i] = coeffs[i];
    }
    out->count = n;
    return XM_OK;
}

/// 校验视图（structSize / 系数范围）
XmStatus CheckView(const XmFPolyView* v)
{
    if (v == nullptr) {
        return XM_BAD_PARAM;
    }
    if (v->structSize != static_cast<int32_t>(sizeof(XmFPolyView))) {
        return XM_INVALID_STATE;
    }
    if ((v->count < 0) || ((v->count > 0) && (v->coeffs == nullptr))) {
        return XM_BAD_PARAM;
    }
    if (v->p < 2u) {
        return XM_DOMAIN;
    }
    for (int32_t i = 0; i < v->count; ++i) {
        if (v->coeffs[i] >= v->p) {
            return XM_DOMAIN;
        }
    }
    return XM_OK;
}

/// 校验输出缓冲
XmStatus CheckBuf(const XmFPolyBuf* b)
{
    if (b == nullptr) {
        return XM_BAD_PARAM;
    }
    if (b->structSize != static_cast<int32_t>(sizeof(XmFPolyBuf))) {
        return XM_INVALID_STATE;
    }
    if ((b->cap < 0) || ((b->cap > 0) && (b->data == nullptr))) {
        return XM_BAD_PARAM;
    }
    return XM_OK;
}

/// 模 p 加法（a, b < p ⇒ a + b < 2p，一次减法即可）
/// @note 实现走层内共享原语（`Internal/Field.hpp`）⇒ 全层**只有一份**模算术。
using xm::numtheory::XmI_AddMod;
using xm::numtheory::XmI_InvMod;
using xm::numtheory::XmI_MulMod;
using xm::numtheory::XmI_SubMod;

/// 多项式加法（内部）
XmStatus AddPoly(uint32_t p, const uint32_t* a, int32_t na, const uint32_t* b, int32_t nb, PolyBuf* out)
{
    const int32_t n = (na > nb) ? na : nb;
    XmI_Buffer<uint32_t> tmp;
    XmStatus st = tmp.Resize(static_cast<size_t>(n));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < n; ++i) {
        const uint32_t x = (i < na) ? a[i] : 0u;
        const uint32_t y = (i < nb) ? b[i] : 0u;
        tmp[static_cast<size_t>(i)] = XmI_AddMod(x, y, p);
    }
    st = SetPoly(out, tmp.Data(), n);
    return st;
}

/// 多项式减法（内部）
XmStatus SubPoly(uint32_t p, const uint32_t* a, int32_t na, const uint32_t* b, int32_t nb, PolyBuf* out)
{
    const int32_t n = (na > nb) ? na : nb;
    XmI_Buffer<uint32_t> tmp;
    XmStatus st = tmp.Resize(static_cast<size_t>(n));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < n; ++i) {
        const uint32_t x = (i < na) ? a[i] : 0u;
        const uint32_t y = (i < nb) ? b[i] : 0u;
        tmp[static_cast<size_t>(i)] = XmI_SubMod(x, y, p);
    }
    st = SetPoly(out, tmp.Data(), n);
    return st;
}

/// 多项式乘法（内部；逐项取模 ⇒ 中间量恒 < 2^64）
XmStatus MulPoly(uint32_t p, const uint32_t* a, int32_t na, const uint32_t* b, int32_t nb, PolyBuf* out)
{
    if ((na <= 0) || (nb <= 0)) {
        return XM_OK;
    }
    const int32_t n = na + nb - 1;
    XmI_Buffer<uint32_t> tmp;
    XmStatus st = tmp.Resize(static_cast<size_t>(n));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < n; ++i) {
        tmp[static_cast<size_t>(i)] = 0u;
    }
    for (int32_t i = 0; i < na; ++i) {
        if (a[i] == 0u) {
            continue;
        }
        for (int32_t j = 0; j < nb; ++j) {
            if (b[j] == 0u) {
                continue;
            }
            const size_t idx = static_cast<size_t>(i + j);
            tmp[idx] = XmI_AddMod(tmp[idx], XmI_MulMod(a[i], b[j], p), p);
        }
    }
    st = SetPoly(out, tmp.Data(), n);
    return st;
}

/// 多项式带余除法（内部）
XmStatus DivModPoly(uint32_t p, const uint32_t* a, int32_t na, const uint32_t* b, int32_t nb,
                     PolyBuf* quotient, PolyBuf* remainder)
{
    if (nb <= 0) {
        return XM_DOMAIN; /* 除以零多项式 */
    }
    if (na < nb) {
        XmStatus st = SetPoly(remainder, a, na);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        return SetPoly(quotient, nullptr, 0);
    }
    XmI_Buffer<uint32_t> r;
    XmStatus st = r.Resize(static_cast<size_t>(na));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < na; ++i) {
        r[static_cast<size_t>(i)] = a[i];
    }
    XmI_Buffer<uint32_t> q;
    st = q.Resize(static_cast<size_t>(na - nb + 1));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < (na - nb + 1); ++i) {
        q[static_cast<size_t>(i)] = 0u;
    }
    uint32_t inv = 0u;
    if (!XmI_InvMod(b[nb - 1], p, &inv)) {
        return XM_NUMERIC; /* 域上非零首项必可逆 */
    }
    int32_t degR = na - 1;
    while (degR >= nb - 1) {
        const uint32_t lead = r[static_cast<size_t>(degR)];
        if (lead != 0u) {
            const uint32_t c = XmI_MulMod(lead, inv, p);
            q[static_cast<size_t>(degR - (nb - 1))] = c;
            for (int32_t i = 0; i < nb; ++i) {
                const size_t idx = static_cast<size_t>(i + (degR - (nb - 1)));
                r[idx] = XmI_SubMod(r[idx], XmI_MulMod(c, b[i], p), p);
            }
        }
        --degR;
        while ((degR >= 0) && (r[static_cast<size_t>(degR)] == 0u)) {
            --degR;
        }
    }
    st = SetPoly(quotient, q.Data(), na - nb + 1);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return SetPoly(remainder, r.Data(), degR + 1);
}

/// 多项式 GCD（内部；首一归一）
XmStatus GcdPoly(uint32_t p, const uint32_t* a, int32_t na, const uint32_t* b, int32_t nb, PolyBuf* out)
{
    PolyBuf cur;
    PolyBuf nxt;
    XmStatus st = SetPoly(&cur, a, na);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = SetPoly(&nxt, b, nb);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    while (nxt.count > 0) {
        PolyBuf quot;
        PolyBuf rem;
        st = DivModPoly(p, cur.data.Data(), cur.count, nxt.data.Data(), nxt.count, &quot, &rem);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        cur = std::move(nxt);
        nxt = std::move(rem);
    }
    if (cur.count <= 0) {
        return SetPoly(out, nullptr, 0);
    }
    /* 首一化：除以首项系数 */
    uint32_t inv = 0u;
    if (!XmI_InvMod(cur.data[static_cast<size_t>(cur.count - 1)], p, &inv)) {
        return XM_NUMERIC;
    }
    XmI_Buffer<uint32_t> scaled;
    st = scaled.Resize(static_cast<size_t>(cur.count));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < cur.count; ++i) {
        scaled[static_cast<size_t>(i)] = XmI_MulMod(cur.data[static_cast<size_t>(i)], inv, p);
    }
    return SetPoly(out, scaled.Data(), cur.count);
}

/// 多项式求值（Horner）
uint32_t EvalPoly(uint32_t p, const uint32_t* a, int32_t na, uint32_t x)
{
    uint32_t acc = 0u;
    for (int32_t i = na - 1; i >= 0; --i) {
        acc = XmI_AddMod(XmI_MulMod(acc, x, p), a[i], p);
    }
    return acc;
}

/// 模 f 的多项式幂（内部；平方-乘法）
XmStatus PowModPoly(uint32_t p, const uint32_t* a, int32_t na, uint32_t e, const uint32_t* f, int32_t nf,
                    PolyBuf* out)
{
    PolyBuf base;
    XmStatus st = SetPoly(&base, a, na);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    PolyBuf acc;
    st = SetPoly(&acc, nullptr, 0);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_Buffer<uint32_t> one;
    st = one.Resize(1u);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    one[0] = 1u % p;
    st = SetPoly(&acc, one.Data(), 1);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    uint32_t exp = e;
    while (exp > 0u) {
        if ((exp & 1u) != 0u) {
            PolyBuf prod;
            st = MulPoly(p, acc.data.Data(), acc.count, base.data.Data(), base.count, &prod);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            PolyBuf quot;
            PolyBuf rem;
            st = DivModPoly(p, prod.data.Data(), prod.count, f, nf, &quot, &rem);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            acc = std::move(rem);
        }
        exp >>= 1u;
        if (exp == 0u) {
            break;
        }
        PolyBuf sq;
        st = MulPoly(p, base.data.Data(), base.count, base.data.Data(), base.count, &sq);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        PolyBuf quot;
        PolyBuf rem;
        st = DivModPoly(p, sq.data.Data(), sq.count, f, nf, &quot, &rem);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        base = std::move(rem);
    }
    return SetPoly(out, acc.data.Data(), acc.count);
}

/// 求 `x^(p^e) mod f`（内部；Frobenius 迭代）
XmStatus FrobeniusPow(uint32_t p, uint32_t e, const uint32_t* f, int32_t nf, PolyBuf* out)
{
    XmI_Buffer<uint32_t> x;
    XmStatus st = x.Resize(2u);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    x[0] = 0u;
    x[1] = 1u % p;
    PolyBuf cur;
    st = SetPoly(&cur, x.Data(), 2);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (uint32_t i = 0; i < e; ++i) {
        PolyBuf nxt;
        st = PowModPoly(p, cur.data.Data(), cur.count, p, f, nf, &nxt);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        cur = std::move(nxt);
    }
    return SetPoly(out, cur.data.Data(), cur.count);
}

/// 整数 d 的素因子（内部；d 很小 ⇒ 试除即可）
void PrimeDivisors(uint32_t d, uint32_t* out, int32_t* count)
{
    int32_t n = 0;
    uint32_t v = d;
    for (uint32_t q = 2u; (q * q) <= v; ++q) {
        if ((v % q) == 0u) {
            if (n < 16) {
                out[n] = q;
            }
            ++n;
            while ((v % q) == 0u) {
                v /= q;
            }
        }
    }
    if ((v > 1u) && (n < 16)) {
        out[n] = v;
        ++n;
    }
    *count = (n < 16) ? n : 16;
}

} /* namespace */

XmStatus XmNumberTheory_FieldPolyAdd(const XmFPolyView* a, const XmFPolyView* b, XmFPolyBuf* out)
{
    XmStatus st = CheckView(a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckView(b);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckBuf(out);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (a->p != b->p) {
        return XM_DOMAIN;
    }
    PolyBuf res;
    st = AddPoly(a->p, a->coeffs, a->count, b->coeffs, b->count, &res);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return PublishBuf(out, res.data.Data(), res.count);
}

XmStatus XmNumberTheory_FieldPolySub(const XmFPolyView* a, const XmFPolyView* b, XmFPolyBuf* out)
{
    XmStatus st = CheckView(a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckView(b);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckBuf(out);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (a->p != b->p) {
        return XM_DOMAIN;
    }
    PolyBuf res;
    st = SubPoly(a->p, a->coeffs, a->count, b->coeffs, b->count, &res);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return PublishBuf(out, res.data.Data(), res.count);
}

XmStatus XmNumberTheory_FieldPolyMul(const XmFPolyView* a, const XmFPolyView* b, XmFPolyBuf* out)
{
    XmStatus st = CheckView(a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckView(b);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckBuf(out);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (a->p != b->p) {
        return XM_DOMAIN;
    }
    PolyBuf res;
    st = MulPoly(a->p, a->coeffs, a->count, b->coeffs, b->count, &res);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return PublishBuf(out, res.data.Data(), res.count);
}

XmStatus XmNumberTheory_FieldPolyDivMod(const XmFPolyView* a, const XmFPolyView* b, XmFPolyBuf* q,
                                         XmFPolyBuf* r)
{
    XmStatus st = CheckView(a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckView(b);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckBuf(q);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckBuf(r);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (a->p != b->p) {
        return XM_DOMAIN;
    }
    if (b->count == 0) {
        return XM_DOMAIN; /* 除以零多项式 */
    }
    PolyBuf qb;
    PolyBuf rb;
    st = DivModPoly(a->p, a->coeffs, a->count, b->coeffs, b->count, &qb, &rb);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    /* 先查容量再写数据：任一不足 ⇒ XM_OVERFLOW 且**不写**任何数据 */
    const int32_t qn = qb.count;
    const int32_t rn = rb.count;
    q->count = qn;
    r->count = rn;
    const bool qOverflow = (q->cap > 0) && (q->cap < qn);
    const bool rOverflow = (r->cap > 0) && (r->cap < rn);
    if (qOverflow || rOverflow) {
        return XM_OVERFLOW;
    }
    if (q->cap > 0) {
        for (int32_t i = 0; i < qn; ++i) {
            q->data[i] = qb.data[static_cast<size_t>(i)];
        }
    }
    if (r->cap > 0) {
        for (int32_t i = 0; i < rn; ++i) {
            r->data[i] = rb.data[static_cast<size_t>(i)];
        }
    }
    return XM_OK;
}

XmStatus XmNumberTheory_FieldPolyGcd(const XmFPolyView* a, const XmFPolyView* b, XmFPolyBuf* out)
{
    XmStatus st = CheckView(a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckView(b);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckBuf(out);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (a->p != b->p) {
        return XM_DOMAIN;
    }
    PolyBuf res;
    st = GcdPoly(a->p, a->coeffs, a->count, b->coeffs, b->count, &res);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return PublishBuf(out, res.data.Data(), res.count);
}

XmStatus XmNumberTheory_FieldPolyEval(const XmFPolyView* a, uint32_t x, uint32_t* out)
{
    XmStatus st = CheckView(a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (x >= a->p) {
        return XM_DOMAIN;
    }
    *out = EvalPoly(a->p, a->coeffs, a->count, x);
    return XM_OK;
}

XmStatus XmNumberTheory_FieldPolyIsIrreducible(const XmFPolyView* a, int32_t* is_irreducible)
{
    XmStatus st = CheckView(a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (is_irreducible == nullptr) {
        return XM_BAD_PARAM;
    }
    const int32_t d = a->count - 1;
    if (d <= 0) {
        /* 常数（含 0）：不是不可约元；零多项式更不是 */
        *is_irreducible = 0;
        return XM_OK;
    }
    if (d == 1) {
        /* 一次多项式（非零首项）不可约 */
        *is_irreducible = 1;
        return XM_OK;
    }
    /* Rabin 判据：x^(p^d) ≡ x (mod f) 且对 d 的每个素因子 ℓ 有
       gcd(x^(p^(d/ℓ)) - x, f) = 1 */
    PolyBuf h;
    st = FrobeniusPow(a->p, static_cast<uint32_t>(d), a->coeffs, a->count, &h);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    /* h 应等于 x：Rabin 判据的第一半（x^(p^d) ≡ x (mod f)）*/
    const bool isX = (h.count == 2) && (h.data[0] == 0u) && (h.data[1] == 1u);
    if (!isX) {
        *is_irreducible = 0;
        return XM_OK;
    }
    uint32_t divisors[16];
    int32_t divisorCount = 0;
    PrimeDivisors(static_cast<uint32_t>(d), divisors, &divisorCount);
    for (int32_t i = 0; i < divisorCount; ++i) {
        const uint32_t l = divisors[i];
        PolyBuf e;
        /* d / l 走无符号口径（d 已是正数）⇒ 避免 int → unsigned 的隐式转换告警 */
        const uint32_t du = static_cast<uint32_t>(d);
        st = FrobeniusPow(a->p, du / l, a->coeffs, a->count, &e);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        /* e - x */
        XmI_Buffer<uint32_t> diff;
        st = diff.Resize(static_cast<size_t>(e.count > 1 ? e.count : 2));
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        for (int32_t k = 0; k < e.count; ++k) {
            diff[static_cast<size_t>(k)] = e.data[static_cast<size_t>(k)];
        }
        diff[1] = XmI_SubMod(diff[1], 1u, a->p);
        PolyBuf g;
        st = GcdPoly(a->p, a->coeffs, a->count, diff.Data(), static_cast<int32_t>(diff.Size()), &g);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        /* g 必须是单位元 1（首一常数）*/
        const bool isUnit = (g.count == 1) && (g.data[0] == 1u);
        if (!isUnit) {
            *is_irreducible = 0;
            return XM_OK;
        }
    }
    *is_irreducible = 1;
    return XM_OK;
}
