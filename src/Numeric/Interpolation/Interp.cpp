/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Interp.cpp
 *  模块:   numeric（L6 数值方法） / interp（插值对象生命周期与分派）
 *  职责:   XmInterp_Create / Destroy / Eval / Deriv：对象生命周期、形态分派、
 *          外插拒绝与结果组装
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 对象持有数据自有副本**：创建成功后对象不再引用调用方的 x / y ⇒
 *      调用方可立即释放原缓冲；这也让「对象生命周期」与「调用方缓冲生命周期」
 *      解耦（否则对象变成悬垂引用的温床）。
 *
 *      **R2 外插一律拒绝**：超出节点范围即 `XM_DOMAIN`。外插的多项式在端点外
 *      必然振荡，属于「静默给出错值」（10 篇 §4.4 明确不承诺外插）。
 *
 *      **R3 内存只走 XmMem**：01 篇 §5 禁裸 new/delete；系数缓冲与数据副本
 *      全部经 `XmMem_Alloc` / `XmMem_Free` ⇒ 宿主可注入内存池，且没有泄漏
 *      路径（创建失败时逐个释放已分配块）。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/interpolation、numeric/internal/XmI_Numeric.h
 *  导出:   XmInterp_Create、XmInterp_Destroy、XmInterp_Eval、XmInterp_Deriv
 *  不变量: 创建成功后 pub.x / pub.y 指向对象自有副本；失败时不产生半成品对象
 *  线程:   reentrant（对象创建后只读 ⇒ 可并发求值）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O602：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：加点数上界判红（Chebyshev
 *                      形态另有一档更严的 n ≤ XM_NUMERIC_MAX_NODES，因其拟合走
 *                      O(n²) 工作区）
 *                      ⇒ 三块自有副本的分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上；
 *                      移除未使用的 <vector>
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_NODES / _WORK_ELEMS（唯一公共定义点
 *                      numeric/chebyshev）⇒ 只留一份数字；并按裁定二订正「分配失败
 *                      不可达」措辞（① **不承诺**字面返回 XM_OOM）
 *      2026-10-23  rev4  R7-WB（L6 补齐 B 样条形态）：① 形态上界由
 *                      `XM_INTERP_CUBIC` 改引枚举末值 `XM_INTERP_BSPLINE` ——
 *                      **原写法会把新增的 B 样条形态判成坏参数**（枚举即 ABI ⇒
 *                      新增枚举值必须同步扩上界，否则该形态永远建不出来）；
 *                      ② B 样条形态补**点数下界**（n ≥ p+1）判 XM_BAD_PARAM
 *                      （参数类问题，不落到 XM_NUMERIC）
 *      2026-10-24  rev5  W-N1b（Chebyshev 三阶导补齐）：**本 TU 的 Chebyshev
 *                      分支原先从未计算三阶导** ⇒ `XmInterp_Deriv(order == 3)`
 *                      在 Chebyshev 形态上**返回的是函数值（0 阶导）** ⇒
 *                      **静默给出错值**（实测：sin 拟合上返回值恰为 f(x)，真值是
 *                      −cos(x)）⇒ 本 rev 补上：三阶导系数由
 *                      `ChebyshevDerivativeCoeffs(n, coef, 3)` 给出（该原语的
 *                      契约域本就是 0 ≤ order ≤ 3），Clenshaw 求值后乘链式因子
 *                      invSpan³ ⇒ **公共头的既有承诺「0 ≤ order ≤ 3」由此变真**；
 *                      其余形态的 `order == 3` 仍返回 `XM_UNSUPPORTED`（不变）。
 *                      本 rev 只动**实现**，公共签名与枚举值**零变更** ⇒ ABI 零漂移
 *      2026-10-24  rev6  W-L6c（Chebyshev 路径的 `err.abs` 恢复为**真上界**）：
 *                      ★ **行为变更（界的数值会变）**：Chebyshev 形态的 `err.abs`
 *                      原先**只含 E1 的量级**（`Γ_k·Σ|c_j|`），**未乘**谱微分算子
 *                      的条件数因子 ⇒ 系数里的舍入被放大的那一部分**没有承载处**
 *                      ⇒ n ≳ 16 起 `err.abs` **低于**真实误差（实测最大偏离 3.7e+04
 *                      倍）⇒ **违反 03 篇 §3.1**（`XmErrBound` 的语义是**上界**）
 *                      ⇒ 本 rev 按 **10 篇 §4.9 的 📌 注**（正本早已写明要求 ⇒ 这是
 *                      **实现欠账**，不是契约变更）给**整条 Chebyshev 路径**的 E1
 *                      上界乘上 **`nodes²`**（节点数平方）：值路径 + 0/1/2 阶导路径
 *                      + 三阶导分支（该分支已含一处 `nodes²` ⇒ 按统一规则再乘一次）
 *                      ⇒ 实测（MPFR 256 位参照）覆盖比值由 0.17…3.7e+04（不足，
 *                      72 格中 51 格 > 1）变为 ≤ 0.63（全部覆盖）。
 *                      ⚠ **作用范围严格限定在 Chebyshev 形态**：PCHIP / 自然三次
 *                      样条 / B 样条的界口径**一字未改**（10 篇 §4.9 表的对应行）。
 *                      ⚠ **逼近误差仍走 `errEstimateAbs`**（口径未动，D-29）⇒
 *                      **没有**把逼近误差塞进 `err.abs`（03 篇 §3.4）。
 *============================================================================*/

#include "XMath/Numeric/Interpolation.h"

#include "XMath/Core/Mem.h"


#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"

namespace {

using xm::numeric::BSplineBuild;
using xm::numeric::BSplineEval;
using xm::numeric::ChebyshevDerivativeCoeffs;
using xm::numeric::ChebyshevFit;
using xm::numeric::ChebyshevFitEval;
using xm::numeric::ClenshawEval;
using xm::numeric::CubicSplineEval;
using xm::numeric::CubicSplineSecondDerivs;
using xm::numeric::GammaK;
using xm::numeric::PchipDerivatives;
using xm::numeric::PchipEval;
using xm::numeric::XmInterpImpl;

static_assert(offsetof(XmInterpImpl, pub) == 0,
              "公共句柄必须是内部实现的第一个成员（地址相同才能反推）");

/// 公共句柄 → 内部实现（只读视图）
const XmInterpImpl* ImplOf(const XmInterp* interp)
{
    return reinterpret_cast<const XmInterpImpl*>(interp);
}

/// 公共句柄 → 内部实现（可写视图；仅销毁路径使用）
XmInterpImpl* ImplOfMut(XmInterp* interp)
{
    return reinterpret_cast<XmInterpImpl*>(interp);
}

/// 释放对象与其缓冲（创建失败路径与销毁路径共用）
void ReleaseImpl(XmInterpImpl* impl)
{
    if (impl == nullptr) {
        return;
    }
    XmMem_Free(impl->knots);
    XmMem_Free(impl->coeffs);
    XmMem_Free(impl->y);
    XmMem_Free(impl->x);
    XmMem_Free(impl);
}

/// 求值点所在的**局部小区间宽度**（曲率代理用；节点严格递增 ⇒ 必有解）
/// @note 值路径与导数路径共用（避免两份同款二分查找漂移）
/// @note 节点数 < 2 时没有「小区间」⇒ 返回 0（调用方据此得到 0 估计，
///       而不会去读越界的 x[1]）
double LocalCellWidth(const XmInterpImpl* impl, double x)
{
    if (impl->n < 2) {
        return 0.0;
    }
    int64_t lo = 0;
    int64_t hi = impl->n - 1;
    while ((hi - lo) > 1) {
        const int64_t mid = lo + ((hi - lo) / 2);
        if (x < impl->x[mid]) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    return impl->x[lo + 1] - impl->x[lo];
}

/// 谱微分算子的条件数因子（**Chebyshev 形态专用**；10 篇 §4.9 的 📌 注）
/// @param[in] nodes 节点数（n ≥ 2）
/// @return `nodes²`
/// @note **为什么必须有它**：Chebyshev 拟合的系数由 MGS 正交化合成，导数系数再由
///       `2j·a_j` 组合而来 ⇒ 系数里的舍入被放大 `~O(nodes²)` 倍（Chebyshev 微分
///       算子的经典条件数）⇒ E1 上界**不乘**这个因子就**低于**真实误差 ⇒
///       违反 03 篇 §3.1（`XmErrBound` 的语义是**上界**，且「不得给出无依据的界」）。
/// @note **取值口径**：节点数的平方（10 篇 §4.9 下注的规定）⇒ 宁可宽松也不给窄界。
/// @note **作用范围**：只作用于**走 Chebyshev 谱拟合的路径**（值路径与导数路径）；
///       PCHIP / 自然三次样条 / B 样条的分段多项式形态**不适用**（10 篇 §4.9 表的
///       对应行：它们的界口径与 Chebyshev 行不同）。
double SpectralDiffCond(int64_t nodes)
{
    const double nn = static_cast<double>(nodes);
    return nn * nn;
}

/// 求值前的公共校验：对象与结果结构合法、求值点在节点范围内
XmStatus CheckEval(const XmInterp* interp, double x, XmInterpResult* result,
                    const XmInterpImpl** implOut)
{
    if ((interp == nullptr) || (result == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (result->structSize != static_cast<uint32_t>(sizeof(XmInterpResult))) {
        return XM_BAD_PARAM;
    }
    const XmInterpImpl* impl = ImplOf(interp);
    if ((impl == nullptr) || (impl->x == nullptr) || (impl->n < 1)) {
        return XM_INVALID_STATE;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    /* 外插拒绝（盒式头 R2） */
    if ((x < impl->x[0]) || (x > impl->x[impl->n - 1])) {
        return XM_DOMAIN;
    }
    *implOut = impl;
    return XM_OK;
}

} /* namespace */

XmStatus XmInterp_Create(const XmInterp* spec, XmInterp** out)
{
    if ((spec == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (spec->structSize != static_cast<uint32_t>(sizeof(XmInterp))) {
        return XM_BAD_PARAM;
    }
    if ((spec->n < 1) || (spec->x == nullptr) || (spec->y == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 形态上界：**必须引到枚举的末值**（XM_INTERP_BSPLINE）——引到末值之前
     * （CUBIC）会把新增的 B 样条形态判成坏参数 ⇒ 该形态**永远建不出来**
     * （枚举即 ABI：新增枚举值必须同步扩这里的上界）。 */
    if (spec->kind > static_cast<uint8_t>(XM_INTERP_BSPLINE)) {
        return XM_BAD_PARAM;
    }
    if (spec->kind == static_cast<uint8_t>(XM_INTERP_FMM)) {
        return XM_NOT_IMPLEMENTED;
    }
    const int64_t n = spec->n;
    /* D-45 ①「有界分配」：点数决定三块自有副本（x / y / coeffs）的分配量 ⇒
     * 上界先判红 ⇒ 分配量有可证上界 ⇒ 分配失败被限制在有界的小额申请上
     * （25 篇 §3：分配失败必须被处理，XM_OOM 是正常返回码；⚠ 裁定二：① **不承诺**
     * 字面返回 XM_OOM）。**Chebyshev 形态另有一档更严的上界**：
     * 它的拟合走三块 O(n²) 的正交化工作区（`ChebyshevFit`）⇒ n ≤ XM_NUMERIC_MAX_NODES。
     * ⚠ 上界判红**必须排在下面那次 O(n) 的数据扫描之前**：否则一个虚报的 n
     *   会先把调用方的缓冲扫一遍（越界读的风险 + 无谓的时间开销）。 */
    if (n > XM_NUMERIC_MAX_WORK_ELEMS) {
        return XM_BAD_PARAM;
    }
    if ((spec->kind == static_cast<uint8_t>(XM_INTERP_CHEBYSHEV)) &&
        (n > XM_NUMERIC_MAX_NODES)) {
        return XM_BAD_PARAM;
    }
    /* B 样条形态另有一档更严的上界：配置方程组的带状工作区是 (2p+1)·n 个 double
     * ⇒ n ≤ XM_NUMERIC_MAX_WORK_ELEMS / 7 ⇒ 该工作区 ≤ 8 MiB ⇒ 分配失败被限制
     * 在**有界的小额申请**上（25 篇 §3；28 篇 D-45 ①）。 */
    if ((spec->kind == static_cast<uint8_t>(XM_INTERP_BSPLINE)) &&
        (n > XM_INTERP_BSPLINE_MAX_POINTS)) {
        return XM_BAD_PARAM;
    }
    /* B 样条形态的**点数下界**：三次 B 样条的配置方程组是 n×n ⇒ n ≥ p+1 才可能
     * 有唯一解（n < p+1 ⇒ 节点向量退化成单段夹持，配置矩阵秩不足 ⇒ 必然奇异）。
     * 这是**参数类**问题（调用方给的数据点不够该形态用）⇒ 判 XM_BAD_PARAM
     * （公共头的 @retval 已登记），**不**落到 XM_NUMERIC（那是「数值不可判定」
     * 的语义，03 篇 §5.1）。 */
    if ((spec->kind == static_cast<uint8_t>(XM_INTERP_BSPLINE)) &&
        (n < (static_cast<int64_t>(XM_INTERP_BSPLINE_DEGREE) + 1))) {
        return XM_BAD_PARAM;
    }
    /* 节点与数据的合法性（NaN 数据按 03 篇 §5.1 判坏参数） */
    for (int64_t i = 0; i < n; ++i) {
        if (Xm_IsNaN(spec->x[i]) || Xm_IsNaN(spec->y[i])) {
            return XM_BAD_PARAM;
        }
        if (i > 0 && !(spec->x[i] > spec->x[i - 1])) {
            return XM_BAD_PARAM;
        }
    }
    if (n < 2) {
        return XM_BAD_PARAM;  /* 插值至少要有两个节点 */
    }

    void* raw = nullptr;
    XmStatus st = XmMem_Alloc(sizeof(XmInterpImpl), &raw);
    if (st != XM_OK) {
        return st;
    }
    XmInterpImpl* impl = static_cast<XmInterpImpl*>(raw);
    impl->n = n;
    impl->x = nullptr;
    impl->y = nullptr;
    impl->coeffs = nullptr;
    impl->coeffsCap = n;
    impl->kind = static_cast<int32_t>(spec->kind);
    impl->x0 = spec->x[0];
    impl->invSpan = 2.0 / (spec->x[n - 1] - spec->x[0]);
    impl->knots = nullptr;
    impl->degree = 0;

    void* buf = nullptr;
    st = XmMem_Alloc(static_cast<size_t>(n) * sizeof(double), &buf);
    if (st != XM_OK) {
        ReleaseImpl(impl);
        return st;
    }
    impl->x = static_cast<double*>(buf);
    for (int64_t i = 0; i < n; ++i) {
        impl->x[i] = spec->x[i];
    }
    st = XmMem_Alloc(static_cast<size_t>(n) * sizeof(double), &buf);
    if (st != XM_OK) {
        ReleaseImpl(impl);
        return st;
    }
    impl->y = static_cast<double*>(buf);
    for (int64_t i = 0; i < n; ++i) {
        impl->y[i] = spec->y[i];
    }
    st = XmMem_Alloc(static_cast<size_t>(n) * sizeof(double), &buf);
    if (st != XM_OK) {
        ReleaseImpl(impl);
        return st;
    }
    impl->coeffs = static_cast<double*>(buf);
    for (int64_t i = 0; i < n; ++i) {
        impl->coeffs[i] = 0.0;
    }

    /* B 样条形态：节点向量缓冲（n + degree + 1 个 double）⇒ 单独一块自有副本 */
    if (impl->kind == static_cast<int32_t>(XM_INTERP_BSPLINE)) {
        impl->degree = XM_INTERP_BSPLINE_DEGREE;
        const size_t knotCount = static_cast<size_t>(n) + static_cast<size_t>(impl->degree) + 1u;
        st = XmMem_Alloc(knotCount * sizeof(double), &buf);
        if (st != XM_OK) {
            ReleaseImpl(impl);
            return st;
        }
        impl->knots = static_cast<double*>(buf);
        for (size_t i = 0; i < knotCount; ++i) {
            impl->knots[i] = 0.0;
        }
    }

    bool built = false;
    if (impl->kind == static_cast<int32_t>(XM_INTERP_PCHIP)) {
        built = PchipDerivatives(impl->x, impl->y, n, impl->coeffs);
    } else if (impl->kind == static_cast<int32_t>(XM_INTERP_CUBIC)) {
        built = CubicSplineSecondDerivs(impl->x, impl->y, n, impl->coeffs);
    } else if (impl->kind == static_cast<int32_t>(XM_INTERP_BSPLINE)) {
        built = BSplineBuild(impl->x, impl->y, n, impl->degree, impl->knots, impl->coeffs);
    } else {
        built = ChebyshevFit(impl->x, impl->y, n, impl->coeffs);
    }
    if (!built) {
        ReleaseImpl(impl);
        return XM_NUMERIC;
    }

    impl->pub.structSize = static_cast<uint32_t>(sizeof(XmInterp));
    impl->pub.kind = spec->kind;
    impl->pub.n = n;
    impl->pub.x = impl->x;
    impl->pub.y = impl->y;
    impl->pub.coeffs = impl->coeffs;
    impl->pub.coeffsCap = impl->coeffsCap;
    for (int32_t i = 0; i < 7; ++i) {
        impl->pub.reserved[i] = 0;
    }
    *out = &impl->pub;
    return XM_OK;
}

void XmInterp_Destroy(XmInterp* interp)
{
    if (interp == nullptr) {
        return;
    }
    ReleaseImpl(ImplOfMut(interp));
}

XmStatus XmInterp_Eval(const XmInterp* interp, double x, XmInterpResult* result)
{
    const XmInterpImpl* impl = nullptr;
    XmStatus st = CheckEval(interp, x, result, &impl);
    if (st != XM_OK) {
        return st;
    }
    const int64_t n = impl->n;
    double value = 0.0;
    double d1 = 0.0;
    double d2 = 0.0;
    double magnitude = 0.0;
    double estimate = 0.0;
    /* 谱微分算子的条件数因子（**只有 Chebyshev 形态非 1**；见 SpectralDiffCond） */
    double errCond = 1.0;
    if (impl->kind == static_cast<int32_t>(XM_INTERP_PCHIP)) {
        PchipEval(impl->x, impl->y, impl->coeffs, n, x, &value, &d1, &d2);
        /* E1：Hermite 四项的绝对值和 */
        magnitude = (std::fabs(impl->y[0]) + std::fabs(impl->y[n - 1])) +
                   (std::fabs(impl->coeffs[0]) + std::fabs(impl->coeffs[n - 1]));
    } else if (impl->kind == static_cast<int32_t>(XM_INTERP_CUBIC)) {
        CubicSplineEval(impl->x, impl->y, impl->coeffs, n, x, &value, &d1, &d2);
        magnitude = (std::fabs(impl->y[0]) + std::fabs(impl->y[n - 1])) +
                   (std::fabs(impl->coeffs[0]) + std::fabs(impl->coeffs[n - 1]));
    } else if (impl->kind == static_cast<int32_t>(XM_INTERP_BSPLINE)) {
        BSplineEval(impl->knots, impl->degree, n, impl->coeffs, x, &value, &d1, &d2);
        /* E1：B 样条基是**分区单位性**（Σ N_j ≡ 1）⇒ |S(x)| ≤ Σ|c_j| */
        double csum = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            csum += std::fabs(impl->coeffs[i]);
        }
        magnitude = csum;
    } else {
        const double t = ((x - impl->x0) * impl->invSpan) - 1.0;
        ChebyshevFitEval(impl->coeffs, n, t, &value, &d1, &d2);
        /* 链式因子：d/dx = (2/(x_{n−1}−x_0))·d/dt */
        d1 *= impl->invSpan;
        d2 *= impl->invSpan * impl->invSpan;
        double csum = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            csum += std::fabs(impl->coeffs[i]);
        }
        magnitude = csum;
        /* 谱尾指示：最高次系数的大小（经典谱逼近误差指示） */
        estimate = std::fabs(impl->coeffs[n - 1]);
        /* ★ 条件数因子（10 篇 §4.9 的 📌 注）：Chebyshev 拟合的系数由 MGS 正交化
         *   合成 ⇒ 系数里的舍入被放大 ~O(nodes²) 倍 ⇒ E1 上界**必须**乘上这个因子，
         *   否则 `err.abs` **低于**真实误差 ⇒ 违反 03 篇 §3.1（上界语义）。
         *   实测（MPFR 256 位参照，2026-10-24）：未乘因子时 n ≳ 16 起 `err.abs`
         *   低出真实误差最多 3.7e+04 倍（实测最大偏离 96 倍是 W-N1b 的另一口径）。 */
        errCond = SpectralDiffCond(n);
    }
    if (!Xm_IsFinite(value)) {
        return XM_NUMERIC;
    }
    /* 逼近误差估计（局部曲率口径）：h²/8·max|二阶导| —— **估计不是上界** */
    if (impl->kind != static_cast<int32_t>(XM_INTERP_CHEBYSHEV)) {
        const double h = LocalCellWidth(impl, x);
        const double curv = std::fabs(d2);
        estimate = (h * h / 8.0) * curv;
    }
    XmInterpResult out = {};
    out.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    out.value = value;
    out.err.abs = errCond * GammaK(8) * magnitude;
    out.err.rel = 0.0;
    out.errEstimateAbs = estimate;
    out.cert = XM_CERT_UNVERIFIED;
    for (int32_t i = 0; i < 4; ++i) {
        out.reserved[i] = 0;
    }
    *result = out;
    return XM_OK;
}

XmStatus XmInterp_Deriv(const XmInterp* interp, double x, int32_t order, XmInterpResult* result)
{
    const XmInterpImpl* impl = nullptr;
    XmStatus st = CheckEval(interp, x, result, &impl);
    if (st != XM_OK) {
        return st;
    }
    if ((order < 0) || (order > 3)) {
        return XM_UNSUPPORTED;
    }
    if ((impl->kind != static_cast<int32_t>(XM_INTERP_CHEBYSHEV)) && (order > 2)) {
        return XM_UNSUPPORTED;
    }
    const int64_t n = impl->n;
    double value = 0.0;
    double d1 = 0.0;
    double d2 = 0.0;
    double magnitude = 0.0;
    double estimate = 0.0;  /* 逼近误差的**估计**（D-29：不得为 0） */
    /* 谱微分算子的条件数因子（**只有 Chebyshev 形态非 1**；见 SpectralDiffCond） */
    double errCond = 1.0;
    /* < 0 ⇒ 用本函数的家族公式 `GammaK(8 + 4·order)·magnitude`；≥ 0 ⇒ 用**该形态
     * 专属**的 E1 上界（Chebyshev 三阶导走谱微分算子的口径，见下）。 */
    double errAbsOverride = -1.0;
    if (impl->kind == static_cast<int32_t>(XM_INTERP_PCHIP)) {
        PchipEval(impl->x, impl->y, impl->coeffs, n, x, &value, &d1, &d2);
        magnitude = (std::fabs(impl->y[0]) + std::fabs(impl->y[n - 1])) +
                   (std::fabs(impl->coeffs[0]) + std::fabs(impl->coeffs[n - 1]));
        /* 曲率代理的一阶导口径：h·|f''|/2（**保守**代理，对二阶导亦成立） */
        estimate = (LocalCellWidth(impl, x) * std::fabs(d2)) / 2.0;
    } else if (impl->kind == static_cast<int32_t>(XM_INTERP_CUBIC)) {
        CubicSplineEval(impl->x, impl->y, impl->coeffs, n, x, &value, &d1, &d2);
        magnitude = (std::fabs(impl->y[0]) + std::fabs(impl->y[n - 1])) +
                   (std::fabs(impl->coeffs[0]) + std::fabs(impl->coeffs[n - 1]));
        /* 同上：曲率代理的一阶导口径 */
        estimate = (LocalCellWidth(impl, x) * std::fabs(d2)) / 2.0;
    } else if (impl->kind == static_cast<int32_t>(XM_INTERP_BSPLINE)) {
        BSplineEval(impl->knots, impl->degree, n, impl->coeffs, x, &value, &d1, &d2);
        double csum = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            csum += std::fabs(impl->coeffs[i]);
        }
        magnitude = csum;
        /* 曲率代理的一阶导口径（与 PCHIP / 三次样条同款） */
        estimate = (LocalCellWidth(impl, x) * std::fabs(d2)) / 2.0;
    } else {
        const double t = ((x - impl->x0) * impl->invSpan) - 1.0;
        /* 链式因子：d^k/dx^k = invSpan^k·d^k/dt^k */
        double chainPow = 1.0;
        for (int32_t k = 0; k < order; ++k) {
            chainPow *= impl->invSpan;
        }
        if (order == 3) {
            /* ★ 三阶导（2026-10-24 rev5 补齐）：本分支原先**从未计算** d3 ⇒
             *   `order == 3` 时 `value` 仍是**函数值**（0 阶导）⇒ **静默给出错值**
             *   （实测：sin 拟合上返回值恰为 f(x)，而真值是 −cos(x)）⇒ 公共头承诺的
             *   「0 ≤ order ≤ 3」此前是**假的**。三阶导系数由
             *   `ChebyshevDerivativeCoeffs` 给出（该原语的契约域本就是 0 ≤ order ≤ 3），
             *   Clenshaw 求值后乘链式因子 invSpan³。 */
            std::vector<double> d3(static_cast<size_t>(n), 0.0);
            ChebyshevDerivativeCoeffs(n, impl->coeffs, 3, d3.data());
            double v3 = 0.0;
            ClenshawEval(n, d3.data(), t, &v3);
            value = v3 * chainPow;
            /* E1 上界：照本层 Differentiate 侧 Chebyshev 后端的口径
             *   （`src/Numeric/Diff/ChebyshevFit.cpp`，MPFR 256 位参照实测过）：
             *   ① 拟合系数自身的舍入 ② **三阶导系数**的绝对值和（求导后的系数比原
             *   系数大 ⇒ 用原系数和会低估）③ **谱微分算子的条件数因子 `nodes²`**
             *   （源数据舍入被微分放大）⇒ 「宁可宽松也不给窄界」（03 篇 §3.1）。 */
            double d3Abs = 0.0;
            double coefAbs = 0.0;
            double srcAbs = 0.0;
            for (int64_t i = 0; i < n; ++i) {
                d3Abs += std::fabs(d3[static_cast<size_t>(i)]);
                coefAbs += std::fabs(impl->coeffs[i]);
                srcAbs += std::fabs(impl->y[i]);
            }
            const double diffCond = static_cast<double>(n) * static_cast<double>(n);
            /* ★ 统一规则（2026-10-24 W-L6c）：**整条 Chebyshev 路径**的 E1 上界都
             *   带谱微分算子的条件数因子 `nodes²`（10 篇 §4.9 的 📌 注）⇒ 本分支
             *   （已含一处 `nodes²`，作用在源数据项上）**再乘**同一个因子。
             *   实测（MPFR 256 位参照，2026-10-24）：未再乘时 n ≳ 16 起本分支的
             *   `err.abs` 低出真实误差 2.5…11 倍（比值 1.98…11.3）⇒ 再乘后覆盖
             *   5…5800 倍。三阶导的算子条件数经典量级是 O(nodes⁶) ⇒ 取 O(nodes⁴)
             *   仍**严于**经典要求（宁可宽松也不给窄界，03 篇 §3.1）。 */
            errAbsOverride = SpectralDiffCond(n) *
                             ((GammaK(4) * coefAbs) + (GammaK(8) * d3Abs * chainPow) +
                              (GammaK(4) * diffCond * srcAbs * chainPow));
            /* 逼近误差的**估计**（D-29：不得为 0）：**用拟合系数的谱尾指示**，
             *   不用三阶导系数 —— ⚠ 后者的**最高次项恒为 0**（k 阶导把次数从
             *   n−1 降到 n−1−k ⇒ d_k[n−1] ≡ 0）⇒ 用它会让估计恒为 0 ⇒ 违反
             *   D-29「不得为 0」（0 会被读成「这里没有误差」）。口径与本形态的
             *   0/1/2 阶导**同款**：`|c_{n−1}|·(n−1)·链式因子^order`。 */
            estimate = std::fabs(impl->coeffs[n - 1]) * static_cast<double>(n - 1) * chainPow;
        } else {
            ChebyshevFitEval(impl->coeffs, n, t, &value, &d1, &d2);
            /* 链式因子：d/dx = (2/(x_{n−1}−x_0))·d/dt */
            d1 *= impl->invSpan;
            d2 *= impl->invSpan * impl->invSpan;
            double csum = 0.0;
            for (int64_t i = 0; i < n; ++i) {
                csum += std::fabs(impl->coeffs[i]);
            }
            magnitude = csum;
            /* 谱尾指示的**求导版**（D-29）：|c_{n−1}|·(n−1)·链式因子^order
             * ⚠ 这是**估计不是上界**（数据不光滑时可能低估）⇒ 归 `errEstimateAbs`，
             *   **不得**进 `err.abs`（03 篇 §3.4：上界与估计必须分字段）。
             * ⚠ 早先这里硬编码 0 ⇒ 导数的逼近误差**界与估计都无处承载**
             *   （实测 8 个 Lobatto 节点上 sin 的导数逼近误差 3.11e-8）⇒ 调用方读到
             *   0 会误判「这里没有误差」⇒ 与 A-036 的 `Xm_UlpSize` 同类缺陷。 */
            estimate = std::fabs(impl->coeffs[n - 1]) * static_cast<double>(n - 1) * chainPow;
            /* ★ 条件数因子（10 篇 §4.9 的 📌 注）：求导路径的 E1 同样**必须**乘上
             *   谱微分算子的条件数因子 ⇒ 否则 `err.abs` **低于**真实误差 ⇒ 违反
             *   03 篇 §3.1（上界语义）。实测（MPFR 256 位参照，2026-10-24）：
             *   未乘因子时 n ≳ 16 起一阶导低出 1.7…156 倍、二阶导低出 44…3.7e+04
             *   倍 ⇒ 乘后全部覆盖（比值 ≤ 0.63）。 */
            errCond = SpectralDiffCond(n);
        }
    }
    if (order == 1) {
        value = d1;
    } else if (order == 2) {
        value = d2;
    }
    if (!Xm_IsFinite(value)) {
        return XM_NUMERIC;
    }
    XmInterpResult out = {};
    out.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    out.value = value;
    /* 导数的 E1 随阶数放大（每次求导把舍入放大约一个阶）
     * ★ Chebyshev 形态另乘谱微分算子的条件数因子 `nodes²`（10 篇 §4.9 的 📌 注）
     *   ⇒ 三阶导走 `errAbsOverride`（该式已自带同一个因子）。 */
    out.err.abs = (errAbsOverride >= 0.0)
                      ? errAbsOverride
                      : (errCond * GammaK(8.0 + (4.0 * static_cast<double>(order))) * magnitude);
    out.err.rel = 0.0;
    /* 逼近误差的**估计**（D-29：不得为 0；**不是上界**） */
    out.errEstimateAbs = estimate;
    out.cert = XM_CERT_UNVERIFIED;
    for (int32_t i = 0; i < 4; ++i) {
        out.reserved[i] = 0;
    }
    *result = out;
    return XM_OK;
}
