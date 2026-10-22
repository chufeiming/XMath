/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   EulerMaclaurin.cpp
 *  模块:   numeric（L6 数值方法） / series（Euler–Maclaurin 尾项加速）
 *  职责:   Euler–Maclaurin 尾项公式：Bernoulli 数生成、修正项与余项指示
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 尾项公式在数学上需要「尾积分」与「端点导数」**：只有级数项回调
 *      是不够的（`T_N = ∫_N^∞ f + f(N)/2 − Σ_j B_{2j}/(2j)!·f^{(2j−1)}(N)`
 *      需要被积函数的积分与奇阶导数）⇒ 上下文结构另给 `deriv` 与 `integral`
 *      两个回调；缺任一者 ⇒ `XM_UNSUPPORTED`，**不做**「用数值差分凑导数」的
 *      降级（那会把 1e-12 的目标变成 1e-8，且没人会发现）。
 *
 *      **R2 Bernoulli 数在本层内部生成**：10 篇 §4.8 期望的「调用 L1 的数论
 *      原语」因 **L1 尚未落地**而未接线 ⇒ 本文件用递推式
 *      `Σ_{k=0}^{m} C(m+1,k)·B_k = 0` 自算 B_0…B_{2p+2}（p ≤ 10 ⇒ B_22），
 *      递推的相消损失约 3 位有效数字 ⇒ B_20 的相对精度仍在 1e-13 量级。
 *
 *      **R3 该公式是渐近的**：修正项阶数越高，余项越小，但阶数过高时级数发散
 *      ⇒ 余项**只能给估计**（第一个被略去的项的量级），`cert` 恒为 UNVERIFIED。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/series、numeric/internal/XmI_Numeric.h
 *  导出:   XmNumeric_SeriesEulerMaclaurin
 *  不变量: 成功时 result->err.abs 恒为有限非负值；result->cert 恒为
 *          XM_CERT_UNVERIFIED；失败时 result 不被改写
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O606：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：标注两块 Bernoulli 缓冲的
 *                      尺寸是**编译期常量** ⇒ 分配量天然有可证上界（不改行为）
 *      2026-10-23  rev3  W18（裁定二 / 三）：**修掉 `GammaK(2 * maxTerms)` 的有符号
 *                      溢出 UB**（本入口的 maxTerms **无上限** ⇒ 溢出的可达性是真实的）
 *                      ——倍数改在**实数**上算；并按裁定二订正「分配失败不可达」措辞
 *                      （① **不承诺**字面返回 XM_OOM）
 *============================================================================*/

#include "XMath/Numeric/Series.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"


namespace {

using xm::numeric::GammaK;

/// Bernoulli 数的最高阶（p = 10 ⇒ 余项指示要用到 B_22）
constexpr int64_t kMaxBernoulli = 22;

/// 修正项阶数的上限（公共头承诺 1 ≤ p ≤ 10）
constexpr int64_t kMaxOrder = 10;

/// 生成 Bernoulli 数 B_0…B_m
/// @param[in]  m 最高阶（≥ 0）
/// @param[out] b 输出（长度 m+1）
/// @note 递推式 `Σ_{k=0}^{m} C(m+1,k)·B_k = 0`（m ≥ 1）⇒
///       `B_m = −(1/(m+1))·Σ_{k=0}^{m−1} C(m+1,k)·B_k`。
void BernoulliNumbers(int64_t m, double* b)
{
    b[0] = 1.0;
    for (int64_t j = 1; j <= m; ++j) {
        double sum = 0.0;
        double comb = 1.0;  /* C(j+1, 0) */
        for (int64_t k = 0; k < j; ++k) {
            sum += comb * b[k];
            comb = (comb * static_cast<double>(j + 1 - k)) / static_cast<double>(k + 1);
        }
        b[j] = -sum / static_cast<double>(j + 1);
    }
}

} /* namespace */

XmStatus XmNumeric_SeriesEulerMaclaurin(const XmNumericSeriesCtx* ctx, int64_t maxTerms,
                                         int64_t bernoulliOrder, XmSeriesResult* result)
{
    if ((ctx == nullptr) || (result == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (ctx->structSize != static_cast<uint32_t>(sizeof(XmNumericSeriesCtx))) {
        return XM_BAD_PARAM;
    }
    if (result->structSize != static_cast<uint32_t>(sizeof(XmSeriesResult))) {
        return XM_BAD_PARAM;
    }
    if (ctx->term == nullptr) {
        return XM_BAD_PARAM;
    }
    if (maxTerms < 1) {
        return XM_BAD_PARAM;
    }
    if ((bernoulliOrder < 1) || (bernoulliOrder > kMaxOrder)) {
        return XM_BAD_PARAM;
    }
    /* 尾项在数学上需要导数与积分（盒式头 R1） */
    if ((ctx->deriv == nullptr) || (ctx->integral == nullptr)) {
        return XM_UNSUPPORTED;
    }

    /* ── 前缀和（求和项 k = 0…N−1） ── */
    double prefix = 0.0;
    double absSum = 0.0;
    for (int64_t k = 0; k < maxTerms; ++k) {
        double t = 0.0;
        const XmStatus st = ctx->term(k, ctx->userData, &t);
        if (st != XM_OK) {
            return st;
        }
        if (!Xm_IsFinite(t)) {
            return XM_NUMERIC;
        }
        prefix += t;
        absSum += std::fabs(t);
    }

    const double xN = static_cast<double>(maxTerms);

    /* f(N)：尾项公式里的端点值 */
    double fN = 0.0;
    XmStatus st = ctx->term(maxTerms, ctx->userData, &fN);
    if (st != XM_OK) {
        return st;
    }
    if (!Xm_IsFinite(fN)) {
        return XM_NUMERIC;
    }

    /* 尾积分 ∫_N^∞ f：约定 b = +Inf 表示无穷上限 */
    double tailIntegral = 0.0;
    st = ctx->integral(xN, HUGE_VAL, ctx->userData, &tailIntegral);
    if (st != XM_OK) {
        return st;
    }
    if (!Xm_IsFinite(tailIntegral)) {
        return XM_NUMERIC;
    }

    /* Bernoulli 数与阶乘（盒式头 R2）
     * ⚠ **这两块缓冲的尺寸是编译期常量**（`kMaxBernoulli + 1` = 23 个元素）⇒
     *   分配量**天然有可证上界** ⇒ 分配失败被限制在**有界的小额申请**上（28 篇 D-45 ①「有界分配」）。
     *   「有界」在此不是一句承诺，而是**结构事实**：把 `kMaxBernoulli` 改成运行期
     *   值就会让它退化成一个由调用方参数决定的内存放大器 ⇒ 改动前须重新走一遍
     *   D-45 归类。 */
    std::vector<double> bern(static_cast<size_t>(kMaxBernoulli + 1), 0.0);
    BernoulliNumbers(kMaxBernoulli, bern.data());
    std::vector<double> fact(static_cast<size_t>(kMaxBernoulli + 1), 1.0);
    for (int64_t i = 1; i <= kMaxBernoulli; ++i) {
        fact[static_cast<size_t>(i)] = fact[static_cast<size_t>(i - 1)] * static_cast<double>(i);
    }

    /* 修正项：Σ_j B_{2j}/(2j)!·f^{(2j−1)}(N) */
    double correction = 0.0;
    double correctionAbs = 0.0;
    for (int64_t j = 1; j <= bernoulliOrder; ++j) {
        const int32_t order = static_cast<int32_t>((2 * j) - 1);
        double d = 0.0;
        st = ctx->deriv(xN, order, ctx->userData, &d);
        if (st != XM_OK) {
            return st;
        }
        if (!Xm_IsFinite(d)) {
            return XM_NUMERIC;
        }
        const double c = (bern[static_cast<size_t>(2 * j)] / fact[static_cast<size_t>(2 * j)]) * d;
        correction += c;
        correctionAbs += std::fabs(c);
    }

    /* 余项指示：第一个被略去的项（盒式头 R3） */
    double dNext = 0.0;
    st = ctx->deriv(xN, static_cast<int32_t>((2 * bernoulliOrder) + 1), ctx->userData, &dNext);
    if (st != XM_OK) {
        return st;
    }
    if (!Xm_IsFinite(dNext)) {
        return XM_NUMERIC;
    }
    const int64_t nextOrder = (2 * bernoulliOrder) + 2;
    const double remainder =
        std::fabs((bern[static_cast<size_t>(nextOrder)] / fact[static_cast<size_t>(nextOrder)]) * dNext);

    const double tail = tailIntegral + (0.5 * fN) - correction;
    const double value = prefix + tail;

    XmSeriesResult out = {};
    out.structSize = static_cast<uint32_t>(sizeof(XmSeriesResult));
    out.value = value;
    /* E1：前缀求和 + 尾项算术
     * ⚠ 倍数在**实数**上算：`2 * maxTerms` 若在整型上算，maxTerms 极大时是
     *   **有符号溢出**（UB；22 篇 §4）。本入口的 maxTerms **不设上限**（它不驱动
     *   任何分配 ⇒ 不是 D-45 ① 的落点）⇒ 溢出的可达性是**真实**的。 */
    out.err.abs = (GammaK(2.0 * static_cast<double>(maxTerms)) * absSum) +
                  (GammaK(8) * (std::fabs(tailIntegral) + std::fabs(fN) + correctionAbs));
    out.err.rel = 0.0;
    out.errEstimateAbs = remainder;
    out.terms = maxTerms;
    out.extrapLevels = bernoulliOrder;
    out.cert = XM_CERT_UNVERIFIED;
    for (int32_t i = 0; i < 4; ++i) {
        out.reserved[i] = 0;
    }
    *result = out;
    return XM_OK;
}
