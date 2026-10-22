/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   GLRule.cpp
 *  模块:   numeric（L6 数值方法） / quad（求积规则内核）
 *  职责:   Gauss–Legendre 规则在区间上的求值，以及 QUADPACK 口径的升腾度
 *          （ascariance）估计
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 节点权由确定性算法现场生成，不设全局缓存**：10 篇 §5 要求「缓存对象
 *      由库显式持有（非静态全局）」，而本层公共面尚未提供缓存对象 ⇒ 本版选择
 *      **不缓存**：每次调用现场生成节点权（代价 O(n²) 的 QL），换来「零共享可变
 *      状态」与「缓存不得改变结果」这条契约的自动成立。代价已如实登记。
 *
 *      **R2 求和顺序固定**：节点按升序逐个累加（不做并行归约、不做重排）⇒
 *      同一输入必得同一结果（03 篇 §6.2「固定求和顺序」）。E1 上界用的
 *      `Σ|f_i|·w_i` 同样按同一顺序累加。
 *
 *      **R3 升腾度是「误差估计要反映非光滑性」的实现**：规则差 |I_hi − I_lo|
 *      在函数有折点时会**偏小**（两阶规则都漏掉折点附近的值）⇒ 乘上一个由
 *      升腾度决定的放大因子，让细分在该发生的地方发生（QUADPACK 的 resasc
 *      修正思想的等价实现）。
 *
 *      **R4 规则生成本文件是 L6 的唯一实现点，且向上公开（D-26）**：原先节点权
 *      只在层内私有头上生成 ⇒ L7 另写了一份（Newton 路径）⇒ 同一件事两份实现、
 *      两份可能漂移的数值口径（00 篇 §3.2）。现在节点权由**公共入口**
 *      `XmNumeric_GaussLegendreRule`（f64）与 `XmNumeric_GaussLegendreRuleF`
 *      （f32）暴露，层内求值与自适应细分**也改走公共入口** ⇒ 全仓只有这一条
 *      生成路径。f32 档不是第二份实现，而是同一条 f64 路径的收窄。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/quadrature、numeric/internal/XmI_Numeric.h
 *  导出:   XmNumeric_GaussLegendreRule、XmNumeric_GaussLegendreRuleF、
 *          xm::numeric::GaussLegendreOnInterval、xm::numeric::Ascrance
 *  不变量: 求值成功时 out->absSum >= |out->value|；求值次数恒等于规则点数；
 *          公共入口成功时节点严格在 (−1,1) 内、权全为正、Σw = 2
 *  线程:   reentrant（局部缓冲，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O601：L6 数值方法层首批落地）
 *      2026-10-21  rev2  W6-O606（D-26）：公开 Gauss 规则生成器（f64 + f32），
 *                             层内求值与自适应细分改走公共入口（单一实现点）
 *      2026-10-23  rev3  W18（D-45 ①「有界分配」）：区间求值入口加规则点数
 *                      上界判红（节点权工作区的分配量有可证上界）
 *      2026-10-23  rev4  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_NODES（唯一公共定义点 numeric/chebyshev）⇒ 只留
 *                      一份数字；并按裁定二订正「分配失败不可达」措辞（① **不承诺**
 *                      字面返回 XM_OOM）
 *============================================================================*/

#include "XMath/Numeric/Quadrature.h"


#include <cmath>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"

namespace xm {
namespace numeric {
namespace {

/// Gauss 规则生成的共用内核（f64 档；f32 档由它收窄而来 ⇒ 单一实现点）
/// @param[in]  n   节点数（≥ 1）
/// @param[out] x   节点（升序）
/// @param[out] w   权
/// @param[out] err E1 表示误差上界（节点绝对 / 权相对）
/// @return true 成功
bool GaussRuleCore(int64_t n, double* x, double* w, XmErrBound* err)
{
    if (!GaussLegendreRule(n, x, w)) {
        return false;
    }
    double wMax = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        if (w[i] > wMax) {
            wMax = w[i];
        }
    }
    double absBound = 0.0;
    double relBound = 0.0;
    GaussRuleErrBound(n, wMax, &absBound, &relBound);
    err->abs = absBound;
    err->rel = relBound;
    return true;
}

} /* namespace */
} /* namespace numeric */
} /* namespace xm */

XmStatus XmNumeric_GaussLegendreRule(int32_t n, double* x, double* w, XmErrBound* err)
{
    if ((x == nullptr) || (w == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((n < 1) || (static_cast<int64_t>(n) > XM_NUMERIC_MAX_NODES)) {
        return XM_BAD_PARAM;
    }
    if (!xm::numeric::GaussRuleCore(static_cast<int64_t>(n), x, w, err)) {
        return XM_NUMERIC;  /* 特征分解未收敛：失败不写出参（22 篇 §3.1） */
    }
    return XM_OK;
}

XmStatus XmNumeric_GaussLegendreRuleF(int32_t n, float* x, float* w, XmErrBound* err)
{
    if ((x == nullptr) || (w == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((n < 1) || (static_cast<int64_t>(n) > XM_NUMERIC_MAX_NODES)) {
        return XM_BAD_PARAM;
    }
    /* f32 档：同一条生成路径（f64 生成后收窄），**不是**第二份实现 */
    std::vector<double> xd(static_cast<size_t>(n), 0.0);
    std::vector<double> wd(static_cast<size_t>(n), 0.0);
    XmErrBound coreErr{0.0, 0.0};
    if (!xm::numeric::GaussRuleCore(static_cast<int64_t>(n), xd.data(), wd.data(), &coreErr)) {
        return XM_NUMERIC;
    }
    double wMax = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        x[i] = static_cast<float>(xd[static_cast<size_t>(i)]);
        w[i] = static_cast<float>(wd[static_cast<size_t>(i)]);
        if (wd[static_cast<size_t>(i)] > wMax) {
            wMax = wd[static_cast<size_t>(i)];
        }
    }
    /* 收窄到 float 的一次舍入（≤ 0.5 ulp ⇒ 相对 2⁻²⁵）主导 f32 档的误差 */
    const double kFloatRel = 2.98023223876953125e-08;  /* 2⁻²⁵ */
    err->abs = coreErr.abs;
    err->rel = (coreErr.rel > kFloatRel) ? coreErr.rel : kFloatRel;
    return XM_OK;
}

namespace xm {
namespace numeric {

XmStatus GaussLegendreOnInterval(int64_t n, double a, double b, XmNumericEval f, void* ud,
                                 RuleEval* out)
{
    if ((n < 1) || (f == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* D-45 ①：规则点数决定节点权工作区的大小 ⇒ 上界先判红（公共入口
     * `XmNumeric_GaussLegendreRule` 已判过一次，这里是纵深防御）。 */
    if (n > XM_NUMERIC_MAX_NODES) {
        return XM_BAD_PARAM;
    }
    std::vector<double> node(static_cast<size_t>(n));
    std::vector<double> wgt(static_cast<size_t>(n));
    /* 单一实现点：本层内部也走**公共入口**（D-26：层内不得另有一份） */
    XmErrBound ruleErr{0.0, 0.0};
    if (XmNumeric_GaussLegendreRule(static_cast<int32_t>(n), node.data(), wgt.data(), &ruleErr) !=
        XM_OK) {
        return XM_NUMERIC;
    }
    const double half = 0.5 * (b - a);
    const double mid = 0.5 * (a + b);
    std::vector<double> xs(static_cast<size_t>(n));
    for (int64_t i = 0; i < n; ++i) {
        xs[static_cast<size_t>(i)] = mid + (half * node[static_cast<size_t>(i)]);
    }
    std::vector<double> fx(static_cast<size_t>(n));
    const XmStatus st = f(xs.data(), n, fx.data(), ud);
    if (st != XM_OK) {
        return st;  /* 回调的失败码原样传播（01 篇 §6 禁吞错） */
    }
    double value = 0.0;
    double absSum = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        const double fv = fx[static_cast<size_t>(i)];
        if (!Xm_IsFinite(fv)) {
            return XM_NUMERIC;
        }
        const double wi = half * wgt[static_cast<size_t>(i)];
        value += fv * wi;
        absSum += std::fabs(fv) * wi;
    }
    if (!Xm_IsFinite(value) || !Xm_IsFinite(absSum)) {
        return XM_NUMERIC;
    }
    out->value = value;
    out->absSum = absSum;
    out->evals = n;
    return XM_OK;
}

XmStatus Ascrance(const double* xs, const double* ws, int64_t n, const double* fx, XmNumericEval f,
                   void* ud, double* out)
{
    if ((xs == nullptr) || (ws == nullptr) || (fx == nullptr) || (f == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    *out = 0.0;
    if (n < 4) {
        return XM_OK;  /* 规则太短时升腾度无意义（3 点核会与规则节点重合） */
    }
    /* 3 点 Gauss 核（二次插值的三个基点）；节点与权由 [-1,1] 映射到首末节点 */
    std::vector<double> coreNode(3);
    std::vector<double> coreW(3);
    XmErrBound coreErr{0.0, 0.0};
    if (XmNumeric_GaussLegendreRule(3, coreNode.data(), coreW.data(), &coreErr) != XM_OK) {
        return XM_NUMERIC;
    }
    const double lo = xs[0];
    const double hi = xs[n - 1];
    const double half = 0.5 * (hi - lo);
    const double mid = 0.5 * (hi + lo);
    double cx[3];
    double cf[3];
    for (int64_t i = 0; i < 3; ++i) {
        cx[i] = mid + (half * coreNode[static_cast<size_t>(i)]);
    }
    const XmStatus st = f(cx, 3, cf, ud);
    if (st != XM_OK) {
        return st;
    }
    double resasc = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        const double xi = xs[i];
        /* 过三个核点的二次插值（Lagrange 形） */
        double p2 = 0.0;
        for (int64_t k = 0; k < 3; ++k) {
            double basis = 1.0;
            for (int64_t m = 0; m < 3; ++m) {
                if (m == k) {
                    continue;
                }
                basis *= (xi - cx[m]) / (cx[k] - cx[m]);
            }
            p2 += cf[k] * basis;
        }
        resasc += ws[i] * std::fabs(fx[i] - p2);
    }
    if (!Xm_IsFinite(resasc)) {
        return XM_NUMERIC;
    }
    *out = resasc;
    return XM_OK;
}

} /* namespace numeric */
} /* namespace xm */
