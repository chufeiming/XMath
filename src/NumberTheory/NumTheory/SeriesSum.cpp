/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SeriesSum.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / numtheory（整数级数与部分和）
 *  职责:   精确幂级数部分和 Σ n^{-s}、分块边界（索引型）与 Euler–Maclaurin
 *          修正项 B_2, B_4, …, B_{2k}（数论侧原语，供 L7 调用）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 精确求和的瓶颈是「分母」，不是「项数」**：Σ n^{-s} 的精确有理分母是各
 *      n^s 的**最小公倍数** ⇒ 其位数随区间长度**线性**增长 ⇒ 区间一大就装不进
 *      `XmRational`（64 位分子/分母）⇒ 这是**能力边界**（`XM_UNSUPPORTED`），
 *      不是缺陷。⇒ 故本入口把「项数上限」写成**公开常量**，让调用方**先查后用**。
 *
 *      **R2 求和顺序固定 ⇒ 逐字节可复现**：累加按 n 从小到大、每步**通分后立刻
 *      约分**（分子分母互素、分母恒正）⇒ 同一输入必得同一结果（03 篇 §6 的
 *      可复现承诺）；本入口**无随机源、无时钟依赖**。
 *
 *      **R3 分块边界用「右端点（不含）」口径**：第 i 块的右端点是
 *      `min((i+1)·block, terms)` ⇒ 块覆盖 [0, out[0])、[out[0], out[1])、… ⇒
 *      **无缝、无重叠、末块可短**；输出按**下标升序**⇒ 序列可复现。
 *
 *      **R4 Euler–Maclaurin 修正项与公共 Bernoulli 入口**共用**同一条实现**
 *      （`XmNumberTheory_BernoulliNum`）⇒ 不存在「两处各抄一份 B_n」的漂移面；
 *      且「先算齐、再一次性写进调用方数组」⇒ 任何一项失败都**一个都不写**
 *      （22 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/types（层内大整数）、numtheory/numtheory（公共头）、
 *          numtheory/bernoulli（公共 Bernoulli 入口）、arith/rational、core/status
 *  导出:   XmNumberTheory_SumInversePower、XmNumberTheory_SumBlockBoundaries、
 *          XmNumberTheory_EulerMaclaurinTerms
 *  不变量: 输出恒为**精确有理数**（分子分母互素、分母为正）或**整数下标序列**；
 *          失败路径不改写任何出参（`XM_OVERFLOW` 只写需求数）
 *  线程:   confined（输出句柄由调用方独占；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（L1 数论第三批切片：整数级数展开与部分和工具）
 *============================================================================*/
#include "NumberTheory/Internal/Types.hpp"

#include "XMath/Arith/Rational.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Bernoulli.h"
#include "XMath/NumberTheory/NumTheory.h"

#include <cstdint>

namespace {

using xm::numtheory::XmI_BigAdd;
using xm::numtheory::XmI_BigCopyValue;
using xm::numtheory::XmI_BigDivMod;
using xm::numtheory::XmI_BigFromI64;
using xm::numtheory::XmI_BigFromU64;
using xm::numtheory::XmI_BigGcd;
using xm::numtheory::XmI_BigMul;
using xm::numtheory::XmI_BigPow;
using xm::numtheory::XmI_BigToI64;
using xm::numtheory::XmIBigInt;

/// Euler–Maclaurin 修正项的**本地暂存**上限（能力边界 ⇒ order ≤ 17 ⇒ 远小于它）
constexpr int32_t kEmTermCap = 32;

/// 约分并发布：num / den ⇒ 公共有理数句柄
/// @param[in]  num 分子（可正可负）
/// @param[in]  den 分母（> 0）
/// @param[out] out 新建句柄（失败时不写）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_UNSUPPORTED 分子或分母装不进 64 位（`XmRational` 的幅值上限）。
/// @retval XM_OOM       内存分配失败。
XmStatus PublishFraction(const XmIBigInt& num, const XmIBigInt& den, XmRational* out)
{
    int64_t num64 = 0;
    int64_t den64 = 0;
    if (!XM_SUCCEEDED(XmI_BigToI64(num, &num64))) {
        return XM_UNSUPPORTED;
    }
    if (!XM_SUCCEEDED(XmI_BigToI64(den, &den64))) {
        return XM_UNSUPPORTED;
    }
    return XmRational_FromInts(num64, den64, out);
}

} /* namespace */

XmStatus XmNumberTheory_SumInversePower(int32_t s, int64_t n0, int64_t n1, XmRational* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (s < 0) {
        return XM_BAD_PARAM;
    }
    if (n0 > n1) {
        return XmRational_FromInts(0LL, 1LL, out); /* 空和 */
    }
    if (n0 <= 0) {
        return XM_DOMAIN; /* 区间含 n ≤ 0 ⇒ 0 的负次幂无定义 */
    }
    /* n0 ≥ 1 ⇒ n1 - n0 + 1 不溢出 */
    const uint64_t count = static_cast<uint64_t>(n1 - n0) + 1u;
    if (count > static_cast<uint64_t>(XM_NUMBERTHEORY_SUM_MAX_TERMS)) {
        return XM_UNSUPPORTED;
    }
    if (s == 0) {
        return XmRational_FromInts(static_cast<int64_t>(count), 1LL, out);
    }

    /* 精确累加：acc = acc + 1/n^s（通分后立刻约分 ⇒ 分母恒为各 n^s 的最小公倍数）*/
    XmIBigInt num;
    XmIBigInt den;
    XmStatus st = XmI_BigFromU64(0u, &num);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_BigFromU64(1u, &den);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t n = n0; n <= n1; ++n) {
        XmIBigInt nbig;
        st = XmI_BigFromI64(n, &nbig);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt t;
        st = XmI_BigPow(nbig, static_cast<uint32_t>(s), &t);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt n1v;
        st = XmI_BigMul(num, t, &n1v);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt n2v;
        st = XmI_BigAdd(n1v, den, &n2v);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt d2v;
        st = XmI_BigMul(den, t, &d2v);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt g;
        st = XmI_BigGcd(n2v, d2v, &g);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmIBigInt qn;
        XmIBigInt qd;
        XmIBigInt r;
        st = XmI_BigDivMod(n2v, g, &qn, &r);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        st = XmI_BigDivMod(d2v, g, &qd, &r);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmI_BigCopyValue(qn, &num);
        XmI_BigCopyValue(qd, &den);
    }
    return PublishFraction(num, den, out);
}

XmStatus XmNumberTheory_SumBlockBoundaries(int64_t terms, int64_t block, int64_t* out, int32_t cap,
                                            int32_t* count)
{
    if (count == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((terms < 0) || (block <= 0) || (cap < 0)) {
        return XM_BAD_PARAM;
    }
    if ((cap > 0) && (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 需求数 = ceil(terms / block)（写成除 + 余 ⇒ 不做 terms + block - 1 的溢出）*/
    const int64_t nblocks = (terms / block) + (((terms % block) != 0) ? 1 : 0);
    if (nblocks > static_cast<int64_t>(INT32_MAX)) {
        return XM_UNSUPPORTED; /* 边界个数装不进 int32 计数 ⇒ 能力边界 */
    }
    if (cap == 0) {
        *count = static_cast<int32_t>(nblocks); /* 查询模式：只回需求数 */
        return XM_OK;
    }
    if (static_cast<int64_t>(cap) < nblocks) {
        *count = static_cast<int32_t>(nblocks); /* 容量不足：只写需求数，一个边界都不写 */
        return XM_OVERFLOW;
    }
    for (int64_t i = 0; i < nblocks; ++i) {
        const int64_t step = i + 1;
        /* step·block 溢出保护：step > terms/block ⇒ 取 terms */
        const int64_t edge = (step > (terms / block)) ? terms : (step * block);
        out[i] = edge;
    }
    *count = static_cast<int32_t>(nblocks);
    return XM_OK;
}

XmStatus XmNumberTheory_EulerMaclaurinTerms(int32_t order, XmRational* out)
{
    if (order < 0) {
        return XM_BAD_PARAM;
    }
    if (order == 0) {
        return XM_OK; /* 无项：不写任何出参 */
    }
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (order > kEmTermCap) {
        return XM_UNSUPPORTED; /* 能力边界（防御性；下界检查已先拦下） */
    }
    int32_t max_index = 0;
    XmStatus st = XmNumberTheory_BernoulliMaxIndex(&max_index);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    /* 下标上界取「连续前缀」口径；写成 order > max_index/2 ⇒ 2·order 不溢出 */
    if (order > (max_index / 2)) {
        return XM_UNSUPPORTED;
    }

    /* 先算齐，再一次性写进调用方数组 ⇒ 任何一项失败都一个都不写 */
    XmRational tmp[kEmTermCap];
    int32_t made = 0;
    for (int32_t j = 1; j <= order; ++j) {
        st = XmNumberTheory_BernoulliNum(2 * j, &tmp[j - 1]);
        if (!XM_SUCCEEDED(st)) {
            for (int32_t i = 0; i < made; ++i) {
                XmRational_Release(tmp[i]);
            }
            return st;
        }
        made = j;
    }
    for (int32_t j = 0; j < order; ++j) {
        out[j] = tmp[j];
    }
    return XM_OK;
}
