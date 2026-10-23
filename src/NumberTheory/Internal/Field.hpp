/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Field.hpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / internal（有限域共享助手）
 *  职责:   素域 `F_p` 上的模加减乘、模幂与模逆（层内**唯一**一份实现）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 共享助手只有一份实现**：`Fp.cpp`（域元素算术）、`FpPoly.cpp`（域上多
 *      项式算术）与 `Dlog.cpp`（离散对数）三处都要做模加减乘与模逆 ⇒ 若各文件私持
 *      一份 `static` 实现，三份实现迟早漂移（01 篇 §7 第 2 条、05 篇盒式头 R5）。
 *      故本头承载**层内唯一**的模算术原语。
 *
 *      **R2 模乘在任何输入下不得溢出**：系数恒落在 `[0, p)` 且 `p < 2^32` ⇒
 *      `a·b < 2^64` ⇒ 用 64 位中间量即可（05 篇 §4.3 纪律 12）。模加用
 *      `a + b < 2p` ⇒ 一次减法即可归约。
 *
 *      **R3 模逆用扩展欧几里得而不是费马小定理**：费马要 `p-2` 次模幂，比
 *      `O(log p)` 的 egcd 慢得多，且只对素域成立（05 篇 §4.3 纪律 13）。egcd 的
 *      系数按**模 p 归约**⇒ 乘积 `q·t1 < 2^64` 可用无符号中间量承载 ⇒ 不需要
 *      128 位整型（MSVC 侧无 `__int128`）。
 *------------------------------------------------------------------------------
 *  依赖:   无（仅标准整型）
 *  导出:   xm::numtheory 命名空间内的 XmI_AddMod / XmI_SubMod / XmI_MulMod /
 *          XmI_PowMod / XmI_InvMod
 *  不变量: 所有原语的输入输出恒落在 `[0, p)`；`XmI_InvMod` 在元素不可逆时返回
 *          false 且不写 `out`
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式与有限域）
 *============================================================================*/
#ifndef XMATH_NUMBERTHEORY_INTERNAL_FIELD_H
#define XMATH_NUMBERTHEORY_INTERNAL_FIELD_H

#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Field.h"

#include <cstdint>

namespace xm {
namespace numtheory {

/// 模 p 加法（要求 a, b < p ⇒ a + b < 2p，一次减法即可归约）
inline uint32_t XmI_AddMod(uint32_t a, uint32_t b, uint32_t p)
{
    const uint64_t s = static_cast<uint64_t>(a) + static_cast<uint64_t>(b);
    if (s >= static_cast<uint64_t>(p)) {
        return static_cast<uint32_t>(s - static_cast<uint64_t>(p));
    }
    return static_cast<uint32_t>(s);
}

/// 模 p 减法（要求 a, b < p）
inline uint32_t XmI_SubMod(uint32_t a, uint32_t b, uint32_t p)
{
    if (a >= b) {
        return a - b;
    }
    return static_cast<uint32_t>(static_cast<uint64_t>(a) + static_cast<uint64_t>(p) -
                                 static_cast<uint64_t>(b));
}

/// 模 p 乘法（要求 a, b < p ⇒ a·b < 2^64，**不溢出**）
inline uint32_t XmI_MulMod(uint32_t a, uint32_t b, uint32_t p)
{
    return static_cast<uint32_t>((static_cast<uint64_t>(a) * static_cast<uint64_t>(b)) %
                                 static_cast<uint64_t>(p));
}

/// 模 p 幂（平方-乘法；指数 0 ⇒ 1）
inline uint32_t XmI_PowMod(uint32_t a, uint32_t e, uint32_t p)
{
    uint32_t acc = 1u % p;
    uint32_t base = a % p;
    while (e > 0u) {
        if ((e & 1u) != 0u) {
            acc = XmI_MulMod(acc, base, p);
        }
        e >>= 1u;
        if (e == 0u) {
            break;
        }
        base = XmI_MulMod(base, base, p);
    }
    return acc;
}

/// 模 p 逆元（**扩展欧几里得**；系数按模 p 归约 ⇒ 乘积用 64 位中间量）
/// @param[in]  a   待求逆的元素（< p）
/// @param[in]  p   模数（素数）
/// @param[out] out 逆元（< p）；**失败时不写**
/// @return true 表示可逆（`out` 已写）；false 表示不可逆（`a == 0`）
inline bool XmI_InvMod(uint32_t a, uint32_t p, uint32_t* out)
{
    if (a == 0u) {
        return false;
    }
    uint64_t r0 = static_cast<uint64_t>(p);
    uint64_t r1 = static_cast<uint64_t>(a);
    uint64_t t0 = 0u;
    uint64_t t1 = 1u;
    while (r1 != 0u) {
        const uint64_t q = r0 / r1;
        const uint64_t r2 = r0 - q * r1;
        r0 = r1;
        r1 = r2;
        /* t2 = t0 - q·t1（mod p）：q·t1 < 2^64 ⇒ 用无符号中间量 */
        const uint64_t prod = q * t1;
        const uint64_t red = prod % static_cast<uint64_t>(p);
        const uint64_t t2 = (t0 + static_cast<uint64_t>(p) - red) % static_cast<uint64_t>(p);
        t0 = t1;
        t1 = t2;
    }
    if (r0 != 1u) {
        return false; /* 不可逆（p 为素数时只可能是 a == 0） */
    }
    *out = static_cast<uint32_t>(t0);
    return true;
}

/* ── 扩域（`F_{p^k}`）的元素算术 ──────────────────────────────────────────── */

/// 扩次数上界（定长中间缓冲的容量边界；05 篇 §5 的能力边界登记）
constexpr uint32_t kXmFieldMaxDegree = 64u;

/// 中间缓冲长度（2k+2 ⇒ 卷积与归约都在一处完成）
constexpr int32_t kXmFieldBufSize = 2 * 64 + 2;

/// 校验域上下文（structSize / p / k / 不可约多项式的自洽性）
/// @retval XM_BAD_PARAM      ctx 为空
/// @retval XM_INVALID_STATE  structSize 不匹配或上下文字段不自洽
/// @retval XM_UNSUPPORTED    扩次数超出定长缓冲的容量边界
inline XmStatus XmI_FieldCheckCtx(const XmFieldCtx* ctx)
{
    if (ctx == nullptr) {
        return XM_BAD_PARAM;
    }
    if (ctx->structSize != static_cast<int32_t>(sizeof(XmFieldCtx))) {
        return XM_INVALID_STATE;
    }
    if ((ctx->p < 2u) || (ctx->k == 0u)) {
        return XM_INVALID_STATE;
    }
    if (ctx->k > kXmFieldMaxDegree) {
        return XM_UNSUPPORTED;
    }
    if (ctx->k == 1u) {
        if ((ctx->modPoly != nullptr) || (ctx->modPolyLen != 0u)) {
            return XM_INVALID_STATE;
        }
    } else if ((ctx->modPoly == nullptr) || (ctx->modPolyLen != (ctx->k + 1u))) {
        return XM_INVALID_STATE;
    }
    return XM_OK;
}

/// 校验域元素（k 个系数皆落在 `[0, p)`）
inline XmStatus XmI_FieldCheckElem(const XmFieldCtx* ctx, const uint32_t* e)
{
    if (e == nullptr) {
        return XM_BAD_PARAM;
    }
    for (uint32_t i = 0; i < ctx->k; ++i) {
        if (e[i] >= ctx->p) {
            return XM_DOMAIN;
        }
    }
    return XM_OK;
}

/// 扩域乘法：卷积 + 模不可约多项式归约（首一 ⇒ 归约无需除法）
/// @param[in]  ctx 域上下文（k > 1；不可约多项式首一）
/// @param[in]  a,b 元素（k 个系数，皆 ∈ `[0, p)`）
/// @param[out] out 结果（k 个系数，皆 ∈ `[0, p)`）
/// @note `k == 1` 时**不要**调用本函数（用 `XmI_MulMod` 即可）。
inline void XmI_FieldMulExt(const XmFieldCtx* ctx, const uint32_t* a, const uint32_t* b,
                            uint32_t* out)
{
    const uint32_t p = ctx->p;
    const uint32_t k = ctx->k;
    uint32_t buf[kXmFieldBufSize];
    for (int32_t i = 0; i < kXmFieldBufSize; ++i) {
        buf[i] = 0u;
    }
    for (uint32_t i = 0; i < k; ++i) {
        if (a[i] == 0u) {
            continue;
        }
        for (uint32_t j = 0; j < k; ++j) {
            if (b[j] == 0u) {
                continue;
            }
            buf[i + j] = XmI_AddMod(buf[i + j], XmI_MulMod(a[i], b[j], p), p);
        }
    }
    /* 归约：x^k ≡ -Σ_{j<k} modPoly[j]·x^j（首一 ⇒ 无需除法）*/
    for (int32_t i = static_cast<int32_t>(2u * k) - 2; i >= static_cast<int32_t>(k); --i) {
        const uint32_t c = buf[i];
        if (c == 0u) {
            continue;
        }
        for (uint32_t j = 0; j < k; ++j) {
            const size_t idx = static_cast<size_t>(i - static_cast<int32_t>(k) + static_cast<int32_t>(j));
            buf[idx] = XmI_SubMod(buf[idx], XmI_MulMod(c, ctx->modPoly[j], p), p);
        }
        buf[i] = 0u;
    }
    for (uint32_t i = 0; i < k; ++i) {
        out[i] = buf[i];
    }
}

/// 扩域求逆：`F_p[x]` 上的扩展欧几里得（系数是模 p 的标量）
/// @param[in]  ctx 域上下文（k > 1）
/// @param[in]  a   待求逆的元素（k 个系数）
/// @param[out] out 逆元（k 个系数）；**失败时不写**
/// @return true 表示可逆（`out` 已写）；false 表示不可逆
/// @note 不变式：`u ≡ g1·a (mod f)`、`v ≡ g2·a (mod f)` ⇒ 循环结束时 `u` 为常数，
///       此时 `a⁻¹ = g1 / u[0]`。
inline bool XmI_FieldInvExt(const XmFieldCtx* ctx, const uint32_t* a, uint32_t* out)
{
    const uint32_t p = ctx->p;
    const uint32_t k = ctx->k;
    uint32_t u[kXmFieldBufSize];
    uint32_t v[kXmFieldBufSize];
    uint32_t g1[kXmFieldBufSize];
    uint32_t g2[kXmFieldBufSize];
    for (int32_t i = 0; i < kXmFieldBufSize; ++i) {
        u[i] = 0u;
        v[i] = 0u;
        g1[i] = 0u;
        g2[i] = 0u;
    }
    for (uint32_t i = 0; i < k; ++i) {
        u[i] = a[i];
        v[i] = ctx->modPoly[i];
    }
    v[k] = ctx->modPoly[k];
    g1[0] = 1u;
    auto deg = [](const uint32_t* poly, uint32_t len) -> int32_t {
        int32_t d = static_cast<int32_t>(len) - 1;
        while ((d >= 0) && (poly[d] == 0u)) {
            --d;
        }
        return d;
    };
    int32_t du = deg(u, static_cast<uint32_t>(kXmFieldBufSize));
    int32_t dv = deg(v, static_cast<uint32_t>(kXmFieldBufSize));
    while (du > 0) {
        if (du < dv) {
            for (int32_t i = 0; i < kXmFieldBufSize; ++i) {
                const uint32_t t = u[i];
                u[i] = v[i];
                v[i] = t;
            }
            for (int32_t i = 0; i < kXmFieldBufSize; ++i) {
                const uint32_t t = g1[i];
                g1[i] = g2[i];
                g2[i] = t;
            }
            const int32_t td = du;
            du = dv;
            dv = td;
        }
        const int32_t j = du - dv;
        uint32_t invLead = 0u;
        if (!XmI_InvMod(v[dv], p, &invLead)) {
            return false;
        }
        const uint32_t c = XmI_MulMod(u[du], invLead, p);
        for (int32_t i = 0; i <= dv; ++i) {
            const size_t idx = static_cast<size_t>(i + j);
            if (idx >= static_cast<size_t>(kXmFieldBufSize)) {
                return false;
            }
            u[idx] = XmI_SubMod(u[idx], XmI_MulMod(c, v[i], p), p);
        }
        for (int32_t i = 0; i < kXmFieldBufSize; ++i) {
            if (g2[i] == 0u) {
                continue;
            }
            const size_t idx = static_cast<size_t>(i + j);
            if (idx >= static_cast<size_t>(kXmFieldBufSize)) {
                return false;
            }
            g1[idx] = XmI_SubMod(g1[idx], XmI_MulMod(c, g2[i], p), p);
        }
        du = deg(u, static_cast<uint32_t>(kXmFieldBufSize));
        dv = deg(v, static_cast<uint32_t>(kXmFieldBufSize));
    }
    if (u[0] == 0u) {
        return false;
    }
    uint32_t invU = 0u;
    if (!XmI_InvMod(u[0], p, &invU)) {
        return false;
    }
    uint32_t res[kXmFieldBufSize];
    for (int32_t i = 0; i < kXmFieldBufSize; ++i) {
        res[i] = XmI_MulMod(g1[i], invU, p);
    }
    for (int32_t i = static_cast<int32_t>(2u * k) - 2; i >= static_cast<int32_t>(k); --i) {
        const uint32_t c = res[i];
        if (c == 0u) {
            continue;
        }
        for (uint32_t j = 0; j < k; ++j) {
            const size_t idx =
                static_cast<size_t>(i - static_cast<int32_t>(k) + static_cast<int32_t>(j));
            res[idx] = XmI_SubMod(res[idx], XmI_MulMod(c, ctx->modPoly[j], p), p);
        }
        res[i] = 0u;
    }
    for (uint32_t i = 0; i < k; ++i) {
        out[i] = res[i];
    }
    return true;
}

/// 扩域幂（平方-乘法；指数 0 ⇒ 单位元）
/// @param[in]  ctx 域上下文（k > 1）
/// @param[in]  base 底数（k 个系数）
/// @param[in]  exp  指数（非负）
/// @param[out] out  结果（k 个系数）
inline void XmI_FieldPowExt(const XmFieldCtx* ctx, const uint32_t* base, uint32_t exp, uint32_t* out)
{
    const uint32_t k = ctx->k;
    uint32_t acc[kXmFieldMaxDegree];
    uint32_t cur[kXmFieldMaxDegree];
    uint32_t prod[kXmFieldMaxDegree];
    for (uint32_t i = 0; i < k; ++i) {
        acc[i] = 0u;
        cur[i] = base[i];
    }
    acc[0] = 1u % ctx->p;
    uint32_t e = exp;
    while (e > 0u) {
        if ((e & 1u) != 0u) {
            XmI_FieldMulExt(ctx, acc, cur, prod);
            for (uint32_t i = 0; i < k; ++i) {
                acc[i] = prod[i];
            }
        }
        e >>= 1u;
        if (e == 0u) {
            break;
        }
        XmI_FieldMulExt(ctx, cur, cur, prod);
        for (uint32_t i = 0; i < k; ++i) {
            cur[i] = prod[i];
        }
    }
    for (uint32_t i = 0; i < k; ++i) {
        out[i] = acc[i];
    }
}

} /* namespace numtheory */
} /* namespace xm */

#endif /* XMATH_NUMBERTHEORY_INTERNAL_FIELD_H */
