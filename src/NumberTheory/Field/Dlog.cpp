/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Dlog.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / field（受限离散对数）
 *  职责:   BSGS（Baby-Step Giant-Step）受限离散对数：阶上界 2²⁰ 的硬界与解的验证
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 算法选 BSGS 而不是 Pollard rho**：28 篇 Q-06 裁定「只提供 `F_p` 上的
 *      **受限**实现：**BSGS + 阶上界 2²⁰ 的硬界**（预算可预估，超界返回
 *      `XM_CONVERGENCE`），并在头注释写明**不适用于大域**」，并把原表述
 *      「Pollard rho 级别」细化掉——理由是「Pollard rho 的**耗时不可预估**，而
 *      BSGS 的**预算可预估**（`O(√p)`），更适合作为受限实现」。⇒ 本实现的工作量
 *      由 `O(√N)` 硬界定 ⇒ 内存与时间都有**上界**（`N ≤ 2²⁰` ⇒ 预计算表 ≤ 2¹⁰
 *      项），不构成资源耗尽面。
 *
 *      **R2 阶上界是「预算耗尽」，不是「能力缺失」**：超界返回 `XM_CONVERGENCE`
 *      （05 篇 §5 的三分法：能力缺失 ⇒ `XM_UNSUPPORTED`、预算耗尽 ⇒
 *      `XM_CONVERGENCE`、输入非法 ⇒ `XM_BAD_PARAM`/`XM_DOMAIN`）⇒ 三者在诊断上
 *      可区分。⚠ 05 篇 §4.3 纪律 14 与 §6 锚点 23 原文写的是 `XM_UNSUPPORTED`，
 *      与 Q-06 的字面裁定不同 ⇒ 本实现按 **Q-06** 执行，并在 05 篇登记该偏离。
 *
 *      **R3 返回的解恒经独立验证**：BSGS 的命中只给出「候选」⇒ 返回前用
 *      **平方-乘法**重算 `g^x` 并与 `a` 逐位比对（与 BSGS 的关系式是**两条不同
 *      的路径**）⇒ 不会出现未经验证的解（05 篇 §6 锚点 24）。
 *
 *      **R4 多解语义**：返回 `0 ≤ x < order` 中的**最小非负解**。baby-step 表对
 *      同一个元素只保留**最小**的 `j`（`j` 递增插入 ⇒ 先到者最小），giant-step
 *      从 `i = 0` 起递增 ⇒ 首个命中的 `x = i·m + j` 即最小解（后继 `i'` 的
 *      `x' = i'·m + j' ≥ (i+1)·m > i·m + j`）。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/alloc、numtheory/internal/field、numtheory/field
 *          （公共头）、core/precision、core/status
 *  导出:   XmNumberTheory_FieldDiscreteLog
 *  不变量: 返回的解满足 `g^x = a`（逐位验证）；`0 ≤ x < order`；失败路径不写
 *          `x` 与 `cert`
 *  线程:   confined（输出由调用方独占；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式与有限域）
 *============================================================================*/
#include "NumberTheory/Internal/Alloc.hpp"
#include "NumberTheory/Internal/Field.hpp"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Field.h"

#include <cstdint>

namespace {

using xm::numtheory::XmI_Buffer;
using xm::numtheory::XmI_FieldCheckCtx;
using xm::numtheory::XmI_FieldCheckElem;
using xm::numtheory::XmI_FieldInvExt;
using xm::numtheory::XmI_FieldMulExt;
using xm::numtheory::XmI_FieldPowExt;
using xm::numtheory::XmI_InvMod;
using xm::numtheory::XmI_MulMod;
using xm::numtheory::XmI_PowMod;

/// baby-step 表：开放寻址 + 线性探测（键 = 域元素的 k 个系数）
struct BabyTable {
    XmI_Buffer<uint32_t> keys;   ///< 键数组（容量 × k）
    XmI_Buffer<int32_t> values;  ///< 值数组（容量；-1 ⇒ 空槽）
    uint32_t capacity = 0u;      ///< 槽数（2 的幂）
    uint32_t k = 0u;             ///< 元素的系数个数
};

/// 元素哈希（FNV-1a；仅用于散列 ⇒ 不承担正确性职责）
uint64_t HashElem(const uint32_t* e, uint32_t k)
{
    uint64_t h = 1469598103934665603ULL;
    for (uint32_t i = 0; i < k; ++i) {
        h ^= static_cast<uint64_t>(e[i]);
        h *= 1099511628211ULL;
    }
    return h;
}

/// 建表（容量取 2 的幂 ⇒ 用位与取模）
XmStatus TableInit(BabyTable* t, uint32_t k, uint32_t capacity)
{
    t->capacity = capacity;
    t->k = k;
    const XmStatus st = t->keys.Resize(static_cast<size_t>(capacity) * static_cast<size_t>(k));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const XmStatus st2 = t->values.Resize(static_cast<size_t>(capacity));
    if (!XM_SUCCEEDED(st2)) {
        return st;
    }
    for (uint32_t i = 0; i < capacity; ++i) {
        t->values[static_cast<size_t>(i)] = -1;
    }
    return XM_OK;
}

/// 键是否相等
bool KeyEq(const BabyTable* t, const uint32_t* slot, const uint32_t* e)
{
    for (uint32_t i = 0; i < t->k; ++i) {
        if (slot[i] != e[i]) {
            return false;
        }
    }
    return true;
}

/// 插入（同一个键只保留**最小**的 j：`j` 递增插入 ⇒ 已存在者更小 ⇒ 不覆盖）
XmStatus TableInsert(BabyTable* t, const uint32_t* e, int32_t j)
{
    uint64_t slot = HashElem(e, t->k) & static_cast<uint64_t>(t->capacity - 1u);
    for (uint32_t probe = 0; probe < t->capacity; ++probe) {
        const size_t idx = static_cast<size_t>((slot + probe) & static_cast<uint64_t>(t->capacity - 1u));
        if (t->values[idx] < 0) {
            for (uint32_t i = 0; i < t->k; ++i) {
                t->keys[idx * static_cast<size_t>(t->k) + static_cast<size_t>(i)] = e[i];
            }
            t->values[idx] = j;
            return XM_OK;
        }
        if (KeyEq(t, &t->keys[idx * static_cast<size_t>(t->k)], e)) {
            return XM_OK; /* 已存在且 j 更小 ⇒ 保留 */
        }
    }
    return XM_OOM; /* 表满（容量 ≥ 2m ⇒ 不会发生） */
}

/// 查找（命中则写 j；未命中返回 false）
bool TableFind(const BabyTable* t, const uint32_t* e, int32_t* j)
{
    uint64_t slot = HashElem(e, t->k) & static_cast<uint64_t>(t->capacity - 1u);
    for (uint32_t probe = 0; probe < t->capacity; ++probe) {
        const size_t idx = static_cast<size_t>((slot + probe) & static_cast<uint64_t>(t->capacity - 1u));
        if (t->values[idx] < 0) {
            return false;
        }
        if (KeyEq(t, &t->keys[idx * static_cast<size_t>(t->k)], e)) {
            *j = t->values[idx];
            return true;
        }
    }
    return false;
}

/// 域元素乘法（按 k 分派：素域走标量、扩域走卷积 + 归约）
void ElemMul(const XmFieldCtx* ctx, const uint32_t* a, const uint32_t* b, uint32_t* out)
{
    if (ctx->k == 1u) {
        out[0] = XmI_MulMod(a[0], b[0], ctx->p);
        return;
    }
    XmI_FieldMulExt(ctx, a, b, out);
}

/// 域元素求逆（按 k 分派）
bool ElemInv(const XmFieldCtx* ctx, const uint32_t* a, uint32_t* out)
{
    if (ctx->k == 1u) {
        return XmI_InvMod(a[0], ctx->p, &out[0]);
    }
    return XmI_FieldInvExt(ctx, a, out);
}

/// 域元素幂（按 k 分派；平方-乘法）
void ElemPow(const XmFieldCtx* ctx, const uint32_t* a, uint32_t e, uint32_t* out)
{
    if (ctx->k == 1u) {
        out[0] = XmI_PowMod(a[0], e, ctx->p);
        return;
    }
    XmI_FieldPowExt(ctx, a, e, out);
}

/// 元素是否相等（逐系数）
bool ElemEq(const uint32_t* a, const uint32_t* b, uint32_t k)
{
    for (uint32_t i = 0; i < k; ++i) {
        if (a[i] != b[i]) {
            return false;
        }
    }
    return true;
}

} /* namespace */

XmStatus XmNumberTheory_FieldDiscreteLog(const XmFieldCtx* ctx, const XmDlogArgs* args, uint32_t* x,
                                          XmCert* cert)
{
    XmStatus st = XmI_FieldCheckCtx(ctx);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if ((args == nullptr) || (x == nullptr) || (cert == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (args->structSize != static_cast<int32_t>(sizeof(XmDlogArgs))) {
        return XM_INVALID_STATE;
    }
    if ((args->g == nullptr) || (args->a == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (args->order == 0u) {
        return XM_DOMAIN; /* 阶未知 ⇒ 预算无法界定 */
    }
    if (args->order > XM_FIELD_DLOG_MAX_ORDER) {
        return XM_CONVERGENCE; /* **预算耗尽**：超出 2²⁰ 的硬界 */
    }
    st = XmI_FieldCheckElem(ctx, args->g);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_FieldCheckElem(ctx, args->a);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const uint32_t p = ctx->p;
    const uint32_t k = ctx->k;
    const uint32_t order = args->order;
    /* m = ceil(sqrt(order))（整数运算 ⇒ 不经浮点）*/
    uint32_t m = 1u;
    while (static_cast<uint64_t>(m) * static_cast<uint64_t>(m) < static_cast<uint64_t>(order)) {
        ++m;
    }
    /* 表容量取 ≥ 2m 的最小 2 的幂 */
    uint32_t capacity = 2u;
    while (capacity < (2u * m)) {
        capacity <<= 1u;
    }
    BabyTable table;
    st = TableInit(&table, k, capacity);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    uint32_t cur[64];
    uint32_t next[64];
    uint32_t prod[64];
    for (uint32_t i = 0; i < k; ++i) {
        cur[i] = 0u;
    }
    cur[0] = 1u % p; /* 单位元 */
    /* baby steps：g^0 … g^(m-1) */
    for (uint32_t j = 0; j < m; ++j) {
        st = TableInsert(&table, cur, static_cast<int32_t>(j));
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        ElemMul(ctx, cur, args->g, next);
        for (uint32_t i = 0; i < k; ++i) {
            cur[i] = next[i];
        }
    }
    /* cur = g^m ⇒ 求其逆元作为 giant-step 因子 */
    uint32_t giant[64];
    if (!ElemInv(ctx, cur, giant)) {
        return XM_CONVERGENCE; /* g 不可逆 ⇒ 子群不存在 */
    }
    /* giant steps：gamma = a·(g^-m)^i */
    for (uint32_t i = 0; i < k; ++i) {
        cur[i] = args->a[i];
    }
    for (uint32_t i = 0; i <= m; ++i) {
        int32_t j = 0;
        if (TableFind(&table, cur, &j)) {
            const uint64_t candidate =
                static_cast<uint64_t>(i) * static_cast<uint64_t>(m) + static_cast<uint64_t>(j);
            if (candidate < static_cast<uint64_t>(order)) {
                /* **独立验证**：用平方-乘法重算 g^candidate 并与 a 比对 */
                uint32_t check[64];
                ElemPow(ctx, args->g, static_cast<uint32_t>(candidate), check);
                if (ElemEq(check, args->a, k)) {
                    *x = static_cast<uint32_t>(candidate); /* 解是**标量指数** */
                    *cert = XM_CERT_EXACT;
                    return XM_OK;
                }
            }
        }
        ElemMul(ctx, cur, giant, prod);
        for (uint32_t t = 0; t < k; ++t) {
            cur[t] = prod[t];
        }
    }
    /* 界内无解（a 不在 <g> 中）⇒ 预算耗尽 ⇒ XM_CONVERGENCE */
    return XM_CONVERGENCE;
}
