/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   DirichletChar.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / numtheory（Dirichlet 特征）
 *  职责:   实 Dirichlet 特征的构造、取值与 Dirichlet 卷积（数论侧原语，供 L7 调用）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 取值表是「模 f 的一个采样」，不是「任意函数的表」**：χ(n) 的取值由
 *      「表长 ≤ 模数」+「周期延拓」两条**唯一**决定（公共头写明了机读规则）⇒
 *      构造入口只需校验取值 ∈ {0,+1,-1} 与表长 ≤ 模数；**完全积性不在校验范围**
 *      （有限表上不可完备判定 ⇒ 调用方的语义责任）。
 *
 *      **R2 句柄与表同块分配 ⇒ 释放只有一条路径**：句柄（含 4 个标量）与取值表
 *      **一次**申请（表紧跟句柄）⇒ 释放只需一次 `XmMem_Free` ⇒ 不存在「句柄已
 *      释放、表还活着」的中间态；元素是 `int32_t`（POD ⇒ 禁 placement new 的
 *      22 篇 §4 的 L004 不被触碰）。
 *
 *      **R3 卷积走「除数和筛」而不是「逐点枚举因子」**：`(χ₁*χ₂)(n) = Σ_{d|n}
 *      χ₁(d)χ₂(n/d)` 在 n ∈ [1, L] 上一次性算出 ⇒ 代价 O(L·log L) 而非 O(L·√L)
 *      ⇒ L 的一档上界（65536）可在毫秒级完成 ⇒ 能力边界（模数上界）是**算力**
 *      边界而不是"慢到挂死"。
 *
 *      **R4 卷积结果如实是「除数和」，不钳位**：两个真字符的除和不必然落在
 *      {0,+1,-1}（反例：模 3 的非主字符自卷积在 n = 2 处为 -2）⇒ 钳位就是说谎 ⇒
 *      输出表**如实**承载除数和，并在公共头写明「它不必然是字符」。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/char、numtheory/internal/types（uint64 gcd 复用）、
 *          numtheory/numtheory（公共头）、core/mem、core/status
 *  导出:   XmNumberTheory_CharNew、XmNumberTheory_CharRelease、
 *          XmNumberTheory_CharValue、XmNumberTheory_CharConvolve、
 *          xm::numtheory::XmI_CharNewRaw（内部构造入口，白盒用）
 *  不变量: 句柄的 count ≤ conductor 且 conductor ≥ 1；失败路径不改写任何出参；
 *          成功路径上句柄是**新建**的（调用方负责释放）
 *  线程:   confined（输出句柄由调用方独占；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev2  **卷积表的 `real` 标记订正**：除数和表**不是字符** ⇒ 输出句柄
 *                       改为标记为**非实字符**（`real = 0`）⇒ `GeneralizedBernoulli` /
 *                       `DirichletLClosedForm` 的「非实字符 ⇒ `XM_UNSUPPORTED`」守卫
 *                       **变为可达**（此前硬编码 `real = 1` ⇒ 该守卫**结构性不可达**
 *                       ⇒ 会拿除数和表当字符算出**貌似合理的错值**）。
 *                       **公共 API 签名不变 ⇒ ABI 零漂移**；取值表内容**不变**
 *                       （仍如实承载除数和，不钳位）。
 *      2026-10-24  rev1  初版（L1 数论第三批切片：Dirichlet 特征的构造 / 取值 /
 *                       Dirichlet 卷积）
 *============================================================================*/
#include "NumberTheory/Internal/Char.hpp"

#include "NumberTheory/Internal/Types.hpp"

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/NumTheory.h"

#include <cstdint>

namespace {

using xm::numtheory::XmI_Buffer;
using xm::numtheory::XmI_CharValueAt;
using xm::numtheory::XmI_GcdU64;

/// 校验取值表（**只**校验机械可判的两件事；完全积性不在范围内）
/// @param[in] conductor 模数 f
/// @param[in] values    取值表
/// @param[in] count     表长
/// @param[in] real      1 = 实字符（取值必须 ∈ {0,+1,-1}）；0 = 复字符（取值是整数）
/// @return XmStatus 成功返回 XM_OK；参数非法返回 XM_BAD_PARAM。
XmStatus ValidateTable(uint32_t conductor, const int32_t* values, int32_t count, int32_t real)
{
    if (conductor == 0u) {
        return XM_BAD_PARAM;
    }
    if (count < 0) {
        return XM_BAD_PARAM;
    }
    if (static_cast<uint32_t>(count) > conductor) {
        return XM_BAD_PARAM;
    }
    if ((count > 0) && (values == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (real != 0) {
        for (int32_t i = 0; i < count; ++i) {
            const int32_t v = values[i];
            if ((v != 0) && (v != 1) && (v != -1)) {
                return XM_BAD_PARAM;
            }
        }
    }
    return XM_OK;
}

/// 申请句柄 + 取值表（**同块**，一次分配）
/// @param[in]  conductor 模数 f
/// @param[in]  count     表长
/// @param[in]  real      1 = 实字符；0 = 复字符
/// @param[in]  values    取值表（长度 = count；可为 NULL 当 count == 0）
/// @param[out] out       新建句柄（失败时不写）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_OOM 内存分配失败。
XmStatus AllocChar(uint32_t conductor, uint32_t count, int32_t real, const int32_t* values,
                   XmDirichletChar* out)
{
    const uint64_t bytes = static_cast<uint64_t>(sizeof(XmDirichletCharOpaque)) +
                           (static_cast<uint64_t>(count) * static_cast<uint64_t>(sizeof(int32_t)));
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmDirichletCharOpaque* rep = static_cast<XmDirichletCharOpaque*>(raw);
    rep->conductor = conductor;
    rep->count = count;
    rep->real = real;
    rep->values = (count > 0u) ? static_cast<int32_t*>(static_cast<void*>(rep + 1)) : nullptr;
    for (uint32_t i = 0u; i < count; ++i) {
        rep->values[i] = values[i];
    }
    *out = reinterpret_cast<XmDirichletChar>(rep);
    return XM_OK;
}

} /* namespace */

namespace xm {
namespace numtheory {

XmStatus XmI_CharNewRaw(uint32_t conductor, const int32_t* values, int32_t count, int32_t real,
                        XmDirichletChar* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = ValidateTable(conductor, values, count, real);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return AllocChar(conductor, static_cast<uint32_t>(count), real, values, out);
}

} /* namespace numtheory */
} /* namespace xm */

XmStatus XmNumberTheory_CharNew(uint32_t conductor, const int32_t* values, int32_t count,
                                 XmDirichletChar* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = ValidateTable(conductor, values, count, 1);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return AllocChar(conductor, static_cast<uint32_t>(count), 1, values, out);
}

XmStatus XmNumberTheory_CharRelease(const XmDirichletChar chi)
{
    if (chi == nullptr) {
        return XM_OK;
    }
    XmMem_Free(static_cast<void*>(chi));
    return XM_OK;
}

XmStatus XmNumberTheory_CharValue(const XmDirichletChar chi, int64_t n, int32_t* value)
{
    if ((chi == nullptr) || (value == nullptr)) {
        return XM_BAD_PARAM;
    }
    *value = XmI_CharValueAt(chi, n);
    return XM_OK;
}

XmStatus XmNumberTheory_CharConvolve(const XmDirichletChar a, const XmDirichletChar b,
                                      XmDirichletChar* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 模数 = lcm(f_a, f_b)：f ≤ 2^32-1 ⇒ 乘积 < 2^64 ⇒ uint64 内不溢出 */
    const uint64_t fa = static_cast<uint64_t>(a->conductor);
    const uint64_t fb = static_cast<uint64_t>(b->conductor);
    const uint64_t g = XmI_GcdU64(fa, fb);
    const uint64_t lcm = (fa / g) * fb;
    if (lcm > static_cast<uint64_t>(XM_NUMBERTHEORY_CHAR_MAX_CONVOLUTION_MODULUS)) {
        return XM_UNSUPPORTED;
    }
    const uint32_t L = static_cast<uint32_t>(lcm);

    /* 除数和筛：acc[d*m] += χ₁(d)·χ₂(m)（d·m ≤ L）⇒ 覆盖全部 (d|n) 的配对
     * NOTE: 累加器**按 0 基存**（values[i] ≡ f(i+1)）⇒ 写入下标是 d*m-1；
     *       若把占位槽留在下标 0（acc[n] 语义），则拷进句柄时整表**错位一格**
     *       （实测踩过，见 05 篇 §7.13 缺陷 D20）。 */
    XmI_Buffer<int32_t> acc;
    XmStatus st = acc.Resize(static_cast<size_t>(L));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (uint32_t d = 1u; d <= L; ++d) {
        const int32_t c1 = XmI_CharValueAt(a, static_cast<int64_t>(d));
        if (c1 == 0) {
            continue;
        }
        const uint32_t mmax = L / d;
        for (uint32_t m = 1u; m <= mmax; ++m) {
            const int32_t c2 = XmI_CharValueAt(b, static_cast<int64_t>(m));
            if (c2 == 0) {
                continue;
            }
            acc[static_cast<size_t>(d * m - 1u)] += c1 * c2;
        }
    }

    XmDirichletChar res = nullptr;
    /* ★ **2026-10-24 负责人复核订正（本波）**：除数和表**不是字符** ⇒ 句柄必须标记为
     *   **非实字符**（real = 0），否则：
     *   ① `XmNumberTheory_GeneralizedBernoulli` / `_DirichletLClosedForm` 的
     *      「real == 0 ⇒ XM_UNSUPPORTED」守卫**不可达** ⇒ 会拿除数和表**当字符**算出
     *      **貌似合理的错值**（例：模 5 的非主字符自卷积在 n=2 处为 −2，超出 {0,±1}）；
     *   ② L7 的 `XmSpecial_DirichletL` / `_DirichletLClosedForm` 会**沿用**这个错标记，
     *      把同一张除数和表当作实字符消费。
     *   ⇒ 这里改为 real = 0：除数和表在语义上**永远不是实字符**（即便某次取值恰好
     *   落在 {0,±1}，它也**不保证**是模 L 的周期函数 / 完全积性 ⇒ 不能当字符用）。
     *   ⇒ 公共 API **签名不变** ⇒ **ABI 零漂移**。 */
    st = AllocChar(L, L, 0, acc.Data(), &res);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *out = res;
    return XM_OK;
}
