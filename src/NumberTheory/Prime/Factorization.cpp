/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Factorization.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / prime（整数分解）
 *  职责:   整数完备分解公共入口 `XmNumberTheory_Factor`（两段式 + 自证契约）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 分解路径 = 小素数试除 + Miller–Rabin 预筛 + Pollard rho**：
 *      ① 先把 ≤ 1000 的小素因子全部除掉（把"平凡因子"这一步变成 O(1) 成本）；
 *      ② 对剩余部分做**素性预筛**——是素数就直接收工（**这一步同时给出
 *      "剩余部分是素数"的确定性结论**，不需要 rho 去"试"）；
 *      ③ 仍非素 ⇒ Pollard rho（Brent 变体 + 批量 gcd）找一个**非平凡**因子，
 *      递归分解两侧。rho 的随机性被**种子化**（种子由 n 派生）⇒ 同一输入的
 *      轨迹、耗时与结果**逐次可复现**（03 篇 §6）。
 *
 *      **R2 结果可自证，且证书恒为 EXACT**：输出的每个因子 `d` 都满足
 *      `1 < d < n` 且 `n mod d == 0`，且全部因子的**乘积恒等于 n** ⇒ 调用方
 *      可独立复算（05 篇 §4.1 纪律 5）。概率性只影响**耗时**，不影响正确性
 *      ⇒ **不**使用 `XM_CERT_UNVERIFIED`。
 *
 *      **R3 两段式按「本仓房规」实现**：`cap == 0` 是**显式查询模式** ⇒ 返回
 *      `XM_OK` 并写需求数（与 `XmBigInt_ToStr` 的房规一致：查询不是失败）；
 *      `cap > 0` 而不足 ⇒ `XM_OVERFLOW` 并写需求数、**不写任何因子**
 *      （22 篇 §3.1：溢出时允许写前缀，但"谁负责释放半成品"会变成歧义 ⇒
 *      本层选择不写）。
 *
 *      **R4 失败路径不写出参、也不留半成品**：所有因子句柄先在**局部**建好，
 *      全部成功后才拷进调用方数组；中途失败 ⇒ 释放局部句柄、**不碰**调用方的
 *      数组 ⇒ 调用方"把数组预置为 NULL 后逐个释放"永远安全。
 *
 *      **R5 能力边界**：分解核走 64 位定点路径（05 篇 §4.5 的能力边界表：
 *      「整数分解（>64 位）不支持 ⇒ XM_UNSUPPORTED」）⇒ 输入幅值超出 64 位时
 *      返回 `XM_UNSUPPORTED`（**能力缺失**，与"分解不出来"的 `XM_CONVERGENCE`
 *      必须可区分）。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/types、numtheory/factor（公共头）、arith/bigint、
 *          core/status、core/precision
 *  导出:   XmNumberTheory_Factor
 *  不变量: 成功路径下每个因子满足 1 < d < n 且 n mod d == 0；因子按数值升序；
 *          全部因子的乘积恒等于 n；count 等于因子个数（含重数）
 *  线程:   confined（无全局可变状态；输出句柄由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L1 数论第一批切片：整数分解）
 *============================================================================*/
#include "NumberTheory/Internal/Types.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Factor.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace {

/// 小素数试除的规模上限（越大越快，但试除本身是 O(limit) 次取模）
constexpr uint32_t kXmTrialLimit = 1000u;

/// Pollard rho 的迭代预算（超限 ⇒ XM_CONVERGENCE，**绝不**当成"是素数"）
constexpr uint64_t kXmRhoMaxIter = 1ULL << 20;

/// 64 位整数的素性判定（复用层内**唯一**一份 Miller–Rabin 实现）
bool IsPrimeU64(uint64_t n)
{
    xm::numtheory::XmIBigInt v;
    if (xm::numtheory::XmI_BigFromU64(n, &v) != XM_OK) {
        return false;
    }
    int32_t verdict = 0;
    if (xm::numtheory::XmI_IsPrimeDeterministic(v, &verdict) != XM_OK) {
        return false;
    }
    return verdict != 0;
}

/// 完备分解（uint64）：返回**带重数**的因子列表（未排序）
XmStatus DecomposeU64(uint64_t n, xm::numtheory::XmI_Buffer<uint64_t>* out)
{
    if (n < 2u) {
        return XM_OK; /* 1 的分解是空集 */
    }
    uint32_t found = 0u;
    XmStatus st = xm::numtheory::XmI_TrialDivideSmallU64(&n, kXmTrialLimit, out, &found);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    xm::numtheory::XmI_Buffer<uint64_t> work;
    st = work.PushBack(n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    while (work.Size() > 0u) {
        const uint64_t m = work.Data()[work.Size() - 1u];
        work.Truncate(work.Size() - 1u);
        if (m < 2u) {
            continue;
        }
        if (IsPrimeU64(m)) {
            st = out->PushBack(m);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            continue;
        }
        uint64_t d = 0u;
        const uint64_t seed = m * 0x9E3779B97F4A7C15ULL + 0x0123456789ABCDEFULL;
        if (!xm::numtheory::XmI_PollardRhoU64(m, seed, kXmRhoMaxIter, &d)) {
            return XM_CONVERGENCE; /* 预算耗尽：**不**表示"是素数" */
        }
        if ((d <= 1u) || (d >= m)) {
            return XM_CONVERGENCE;
        }
        st = work.PushBack(d);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        st = work.PushBack(m / d);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
    }
    return XM_OK;
}

} /* namespace */

XmStatus XmNumberTheory_Factor(const XmBigInt n, XmBigInt* factors, int32_t cap, int32_t* count,
                                XmCert* cert)
{
    if ((n == nullptr) || (count == nullptr) || (cert == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((cap > 0) && (factors == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (cap < 0) {
        return XM_BAD_PARAM;
    }
    int32_t sign = 0;
    XmStatus st = XmBigInt_Sign(n, &sign);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (sign <= 0) {
        return XM_BAD_PARAM; /* 负数与 0 都没有分解（0 不是"空分解"） */
    }
    uint64_t value = 0u;
    st = XmBigInt_ToU64(n, &value);
    if (!XM_SUCCEEDED(st)) {
        /* 幅值超出 64 位 ⇒ 能力边界（05 篇 §4.5），与"分解不出来"可区分 */
        return XM_UNSUPPORTED;
    }

    xm::numtheory::XmI_Buffer<uint64_t> raw;
    st = DecomposeU64(value, &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    std::sort(raw.Data(), raw.Data() + raw.Size());

    const int32_t need = static_cast<int32_t>(raw.Size());
    if (cap == 0) {
        /* 查询模式：只给需求数（与 XmBigInt_ToStr 的房规一致） */
        *count = need;
        *cert = XM_CERT_EXACT;
        return XM_OK;
    }
    if (cap < need) {
        /* 溢出：写需求数、**不写**任何因子（避免半成品的所有权歧义） */
        *count = need;
        return XM_OVERFLOW;
    }

    /* 先在局部建好全部句柄，全部成功后才拷进调用方数组（失败不留半成品） */
    xm::numtheory::XmI_Buffer<XmBigInt> handles;
    st = handles.Resize(static_cast<size_t>(need));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < need; ++i) {
        const XmStatus st2 = XmBigInt_FromU64(raw[static_cast<size_t>(i)], &handles[static_cast<size_t>(i)]);
        if (!XM_SUCCEEDED(st2)) {
            for (int32_t k = 0; k < i; ++k) {
                (void)XmBigInt_Release(handles[static_cast<size_t>(k)]);
            }
            return st2;
        }
    }
    for (int32_t i = 0; i < need; ++i) {
        factors[i] = handles[static_cast<size_t>(i)];
    }
    *count = need;
    *cert = XM_CERT_EXACT;
    return XM_OK;
}
