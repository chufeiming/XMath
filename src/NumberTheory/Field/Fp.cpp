/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Fp.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / field（有限域算术与模逆）
 *  职责:   域上下文（`F_p` / `F_{p^k}`）的建立、加减乘、模逆、幂与费马幂
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 `k == 1` 与 `k > 1` 走**同一份**实现，不写两份**：扩域元素就是
 *      `F_p` 上的 k 维系数向量，`k == 1` 是它的退化情形 ⇒ 加法是逐系数模 p、
 *      乘法是「卷积 + 模不可约多项式归约」。若为素域与扩域各写一份，两份实现
 *      必然漂移（05 篇 §4.3 纪律 11 的「域算术只有**一份**实现」）。
 *
 *      **R2 模逆统一用扩展欧几里得**：05 篇 §4.3 纪律 13 明确「不用费马小定理
 *      （那需要 `p-2` 次模幂，比 `O(log p)` 的 egcd 慢得多；且 Fermat 只在素域
 *      成立，对 `F_{p^k}` 不适用）⇒ 统一用 egcd 一条路」。素域走整数 egcd，
 *      扩域走 `F_p[x]` 上的多项式 egcd（系数仍是模 p 的标量 egcd）⇒ 一条路。
 *
 *      **R3 扩次数有显式上界**：扩域运算需要**定长**的中间缓冲（本仓禁 placement
 *      new ⇒ 裸块里不能放非平凡类型 ⇒ 只能用定长 POD 数组）⇒ 扩次数上界取 64，
 *      超出返回 `XM_UNSUPPORTED`（**能力边界**，不是"算错了"）。素域（k == 1）
 *      **不受**该上界约束。
 *
 *      **R4 不可约性由本层验证**：`F_{p^k}` 的定义要求一个**首一不可约**多项式；
 *      本层**验证**它（用 `F_p[x]` 的 Rabin 判据）⇒ 失败返回 `XM_DOMAIN`
 *      （05 篇 §5 的登记义务：不可约性由调用方保证，本层只做验证）。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/field、numtheory/internal/types、numtheory/field
 *          （公共头）、arith/bigint、core/status
 *  导出:   XmNumberTheory_FieldNewFpk、XmNumberTheory_FieldAdd、
 *          XmNumberTheory_FieldSub、XmNumberTheory_FieldMul、
 *          XmNumberTheory_FieldInv、XmNumberTheory_FieldPow、
 *          XmNumberTheory_FieldFermatPow
 *  不变量: 域元素恒落在 `[0, p)`；逆元满足 `a · a⁻¹ = 1`；失败路径不改写出参
 *  线程:   immutable（无全局可变状态；上下文与元素由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式与有限域）
 *============================================================================*/
#include "NumberTheory/Internal/Field.hpp"
#include "NumberTheory/Internal/Types.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Field.h"

#include <cstdint>

namespace {

using xm::numtheory::kXmFieldMaxDegree;
using xm::numtheory::XmI_AddMod;
using xm::numtheory::XmI_FieldCheckCtx;
using xm::numtheory::XmI_FieldCheckElem;
using xm::numtheory::XmI_FieldInvExt;
using xm::numtheory::XmI_FieldMulExt;
using xm::numtheory::XmI_FieldPowExt;
using xm::numtheory::XmI_InvMod;
using xm::numtheory::XmI_MulMod;
using xm::numtheory::XmI_PowMod;
using xm::numtheory::XmI_SubMod;

} /* namespace */

XmStatus XmNumberTheory_FieldNewFpk(uint32_t p, uint32_t k, const uint32_t* modpoly, XmFieldCtx* ctx)
{
    if (ctx == nullptr) {
        return XM_BAD_PARAM;
    }
    if (k == 0u) {
        return XM_DOMAIN;
    }
    if (p < 2u) {
        return XM_DOMAIN;
    }
    if ((k == 1u) && (modpoly != nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((k > 1u) && (modpoly == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (k > kXmFieldMaxDegree) {
        return XM_UNSUPPORTED; /* 扩次数超出定长缓冲的容量边界 */
    }
    /* p 必须是素数：复用层内**唯一**的素性核（不另写一份判据）*/
    xm::numtheory::XmIBigInt bigP;
    XmStatus st = xm::numtheory::XmI_BigFromU64(static_cast<uint64_t>(p), &bigP);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t isPrime = 0;
    st = xm::numtheory::XmI_IsPrimeDeterministic(bigP, &isPrime);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (isPrime == 0) {
        return XM_DOMAIN; /* p 不是素数 */
    }
    if (k > 1u) {
        /* 不可约多项式必须首一（首项系数为 1）*/
        if (modpoly[k] != 1u) {
            return XM_DOMAIN;
        }
        for (uint32_t i = 0; i <= k; ++i) {
            if (modpoly[i] >= p) {
                return XM_DOMAIN;
            }
        }
        /* 不可约性验证（Rabin 判据；失败 ⇒ XM_DOMAIN）*/
        XmFPolyView view{};
        view.structSize = static_cast<int32_t>(sizeof(XmFPolyView));
        view.p = p;
        view.count = static_cast<int32_t>(k + 1u);
        view.coeffs = modpoly;
        view.reserved[0] = 0;
        view.reserved[1] = 0;
        int32_t irreducible = 0;
        st = XmNumberTheory_FieldPolyIsIrreducible(&view, &irreducible);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        if (irreducible == 0) {
            return XM_DOMAIN;
        }
    }
    ctx->structSize = static_cast<int32_t>(sizeof(XmFieldCtx));
    ctx->p = p;
    ctx->k = k;
    ctx->modPolyLen = (k == 1u) ? 0u : (k + 1u);
    ctx->modPoly = (k == 1u) ? nullptr : modpoly;
    ctx->reserved[0] = 0;
    ctx->reserved[1] = 0;
    ctx->reserved[2] = 0;
    return XM_OK;
}

XmStatus XmNumberTheory_FieldAdd(const XmFieldCtx* ctx, const uint32_t* a, const uint32_t* b,
                                  uint32_t* out)
{
    XmStatus st = XmI_FieldCheckCtx(ctx);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_FieldCheckElem(ctx, a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_FieldCheckElem(ctx, b);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    for (uint32_t i = 0; i < ctx->k; ++i) {
        out[i] = XmI_AddMod(a[i], b[i], ctx->p);
    }
    return XM_OK;
}

XmStatus XmNumberTheory_FieldSub(const XmFieldCtx* ctx, const uint32_t* a, const uint32_t* b,
                                  uint32_t* out)
{
    XmStatus st = XmI_FieldCheckCtx(ctx);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_FieldCheckElem(ctx, a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_FieldCheckElem(ctx, b);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    for (uint32_t i = 0; i < ctx->k; ++i) {
        out[i] = XmI_SubMod(a[i], b[i], ctx->p);
    }
    return XM_OK;
}

XmStatus XmNumberTheory_FieldMul(const XmFieldCtx* ctx, const uint32_t* a, const uint32_t* b,
                                  uint32_t* out)
{
    XmStatus st = XmI_FieldCheckCtx(ctx);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_FieldCheckElem(ctx, a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_FieldCheckElem(ctx, b);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (ctx->k == 1u) {
        out[0] = XmI_MulMod(a[0], b[0], ctx->p);
        return XM_OK;
    }
    XmI_FieldMulExt(ctx, a, b, out);
    return XM_OK;
}

XmStatus XmNumberTheory_FieldInv(const XmFieldCtx* ctx, const uint32_t* a, uint32_t* out)
{
    XmStatus st = XmI_FieldCheckCtx(ctx);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_FieldCheckElem(ctx, a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (ctx->k == 1u) {
        uint32_t inv = 0u;
        if (!XmI_InvMod(a[0], ctx->p, &inv)) {
            return XM_DOMAIN; /* 零无逆 */
        }
        out[0] = inv;
        return XM_OK;
    }
    bool isZero = true;
    for (uint32_t i = 0; i < ctx->k; ++i) {
        if (a[i] != 0u) {
            isZero = false;
            break;
        }
    }
    if (isZero) {
        return XM_DOMAIN; /* 零无逆 */
    }
    if (!XmI_FieldInvExt(ctx, a, out)) {
        return XM_DOMAIN;
    }
    return XM_OK;
}

XmStatus XmNumberTheory_FieldPow(const XmFieldCtx* ctx, const uint32_t* a, uint32_t exp, uint32_t* out)
{
    XmStatus st = XmI_FieldCheckCtx(ctx);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_FieldCheckElem(ctx, a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (ctx->k == 1u) {
        out[0] = XmI_PowMod(a[0], exp, ctx->p);
        return XM_OK;
    }
    /* 平方-乘法（扩域乘法 = 卷积 + 归约；实现走层内共享原语）*/
    XmI_FieldPowExt(ctx, a, exp, out);
    return XM_OK;
}

XmStatus XmNumberTheory_FieldFermatPow(const XmFieldCtx* ctx, const uint32_t* a, uint32_t* out)
{
    XmStatus st = XmI_FieldCheckCtx(ctx);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (ctx->k != 1u) {
        return XM_INVALID_STATE; /* 费马小定理只在素域成立 */
    }
    st = XmI_FieldCheckElem(ctx, a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (ctx->p <= 2u) {
        out[0] = 1u % ctx->p; /* p = 2 ⇒ a^(p-2) = a^0 = 1 */
        return XM_OK;
    }
    out[0] = XmI_PowMod(a[0], ctx->p - 2u, ctx->p);
    return XM_OK;
}
