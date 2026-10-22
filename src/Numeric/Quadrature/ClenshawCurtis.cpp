/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ClenshawCurtis.cpp
 *  模块:   numeric（L6 数值方法） / quad（插值型求积）
 *  职责:   Clenshaw–Curtis 求积：Chebyshev–Lobatto 节点 + 矩条件权，及其
 *          规则差误差估计
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 节点与权必须与 Chebyshev 生成器同源**：Clenshaw–Curtis 求积是
 *      **插值型**求积——先在 Chebyshev–Lobatto 节点上插值，再对插值多项式
 *      精确积分 ⇒ 节点与权全部来自 `XmNumeric_ChebyshevNodesLobatto` 与其
 *      配套的矩条件权（10 篇 §2.6：与 Chebyshev 逼近共用同一套节点/权）。
 *
 *      **R2 权由矩条件闭式给出，不做稠密求逆**：权满足 `V·w = μ`（V 为
 *      Chebyshev 基下的 Vandermonde，μ_j = ∫T_j dx），而 V 是离散余弦变换
 *      结构 ⇒ 其逆为 `(2/N)·M·V·M`（M 为首末折半）⇒ O(N²) 直接算出。
 *      若改用 O(N³) 的稠密求逆，N=32 时权的条件数已把精度压到 1e-14，
 *      **谱精度插值会被它吃掉**。
 *
 *      **R3 端点被采到 ⇒ 端点奇异被积函数在此规则下会失效**：CC 规则把
 *      f(a)、f(b) 直接取进插值 ⇒ 端点奇异时结果无意义（这是 tanh-sinh 腿存在
 *      的理由）；本规则只适用于光滑被积函数，头注释已声明。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/quadrature、numeric/chebyshev、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::ClenshawCurtisRule
 *  不变量: 求值成功时 out->absSum >= |out->value|；权全为正且 Σw = 区间长
 *  线程:   reentrant（局部缓冲，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O601：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：规则求值入口加节点数上界
 *                      判红（四块 O(n) 工作区 + O(n²) 节点生成 ⇒ 分配量可证有界）
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_NODES（唯一公共定义点 numeric/chebyshev）⇒ 只留
 *                      一份数字；并按裁定二订正「分配失败不可达」措辞（① **不承诺**
 *                      字面返回 XM_OOM）
 *============================================================================*/

#include "XMath/Numeric/Chebyshev.h"
#include "XMath/Numeric/Quadrature.h"


#include <cmath>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"

namespace xm {
namespace numeric {

namespace {

/// Clenshaw–Curtis 规则在 [-1,1] 上的节点（降序，x_0 = 1）与权
/// @note 节点取 Chebyshev–Lobatto；权由矩条件 `Σ w_k T_j(x_k) = μ_j` 给出，
///       μ_j = ∫_{-1}^{1} T_j(x)dx（j 偶时 2/(1−j²)、j=0 时 2、j 奇时 0）。
bool ClenshawCurtisWeights(int64_t n, std::vector<double>& nodes, std::vector<double>& w)
{
    nodes.assign(static_cast<size_t>(n), 0.0);
    w.assign(static_cast<size_t>(n), 0.0);
    if (!ChebyshevNodesLobatto(n, nodes.data())) {
        return false;
    }
    /* 逆序成降序（DCT 约定：x_0 = 1、x_{n−1} = −1） */
    for (int64_t i = 0; i < n / 2; ++i) {
        const double t = nodes[static_cast<size_t>(i)];
        nodes[static_cast<size_t>(i)] = nodes[static_cast<size_t>(n - 1 - i)];
        nodes[static_cast<size_t>(n - 1 - i)] = t;
    }
    /* 矩 μ_j = ∫_{-1}^{1} T_j dx */
    std::vector<double> mu(static_cast<size_t>(n), 0.0);
    mu[0] = 2.0;
    for (int64_t j = 2; j < n; j += 2) {
        const double jj = static_cast<double>(j);
        mu[static_cast<size_t>(j)] = 2.0 / (1.0 - (jj * jj));
    }
    /* w = (2/N)·M·V·M·μ（M：首末折半） */
    std::vector<double> halfMu(static_cast<size_t>(n), 0.0);
    for (int64_t k = 0; k < n; ++k) {
        const bool edge = (k == 0) || (k == n - 1);
        halfMu[static_cast<size_t>(k)] = edge ? (0.5 * mu[static_cast<size_t>(k)]) : mu[static_cast<size_t>(k)];
    }
    std::vector<double> v(static_cast<size_t>(n), 0.0);
    ChebyshevDctTransform(n, nodes.data(), halfMu.data(), v.data());
    const double scale = 2.0 / static_cast<double>(n - 1);
    for (int64_t j = 0; j < n; ++j) {
        const bool edge = (j == 0) || (j == n - 1);
        const double vj = v[static_cast<size_t>(j)];
        w[static_cast<size_t>(j)] = edge ? (scale * 0.5 * vj) : (scale * vj);
    }
    return true;
}

} /* namespace */

XmStatus ClenshawCurtisRule(int64_t n, double a, double b, XmNumericEval f, void* ud,
                             RuleEval* out)
{
    if ((f == nullptr) || (out == nullptr) || (n < 2)) {
        return XM_BAD_PARAM;
    }
    /* D-45 ①：节点数决定四块 O(n) 工作区与一次 O(n²) 的节点生成 ⇒ 上界先判红 */
    if (n > XM_NUMERIC_MAX_NODES) {
        return XM_BAD_PARAM;
    }
    std::vector<double> nodes;
    std::vector<double> w;
    if (!ClenshawCurtisWeights(n, nodes, w)) {
        return XM_NUMERIC;
    }
    const double half = 0.5 * (b - a);
    const double mid = 0.5 * (a + b);
    std::vector<double> xs(static_cast<size_t>(n));
    std::vector<double> ws(static_cast<size_t>(n));
    for (int64_t i = 0; i < n; ++i) {
        xs[static_cast<size_t>(i)] = mid + (half * nodes[static_cast<size_t>(i)]);
        ws[static_cast<size_t>(i)] = half * w[static_cast<size_t>(i)];
    }
    std::vector<double> fx(static_cast<size_t>(n));
    const XmStatus st = f(xs.data(), n, fx.data(), ud);
    if (st != XM_OK) {
        return st;
    }
    double value = 0.0;
    double absSum = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        const double fv = fx[static_cast<size_t>(i)];
        if (!Xm_IsFinite(fv)) {
            return XM_NUMERIC;
        }
        value += fv * ws[static_cast<size_t>(i)];
        absSum += std::fabs(fv) * ws[static_cast<size_t>(i)];
    }
    if (!Xm_IsFinite(value) || !Xm_IsFinite(absSum)) {
        return XM_NUMERIC;
    }
    out->value = value;
    out->absSum = absSum;
    out->evals = n;
    return XM_OK;
}

} /* namespace numeric */
} /* namespace xm */
