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
 *============================================================================*/

#include "XMath/Numeric/Interpolation.h"

#include "XMath/Core/Mem.h"


#include <cmath>
#include <cstddef>
#include <cstdint>
#include "../Internal/XmI_Numeric.h"

namespace {

using xm::numeric::BSplineBuild;
using xm::numeric::BSplineEval;
using xm::numeric::ChebyshevFit;
using xm::numeric::ChebyshevFitEval;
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
    out.err.abs = GammaK(8) * magnitude;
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
        double chainPow = 1.0;
        for (int32_t k = 0; k < order; ++k) {
            chainPow *= impl->invSpan;
        }
        estimate = std::fabs(impl->coeffs[n - 1]) * static_cast<double>(n - 1) * chainPow;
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
    /* 导数的 E1 随阶数放大（每次求导把舍入放大约一个阶） */
    out.err.abs = GammaK(8.0 + (4.0 * static_cast<double>(order))) * magnitude;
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
