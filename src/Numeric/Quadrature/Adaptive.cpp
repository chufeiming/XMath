/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Adaptive.cpp
 *  模块:   numeric（L6 数值方法） / quad（自适应分治内核）
 *  职责:   全局自适应求积：嵌套 Gauss 对的规则差估计、升腾度放大、最大误差
 *          优先分治与双闸（子区间数 / 求值次数）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 驱动量是「误差估计 + 区间长度」双量，不是步长差**：本实现按**误差
 *      估计最大**优先细分（10 篇 §4.1 的分治准则第 2 条）——误差大的子区间先
 *      被细分，这与 QUADPACK 的「全局最大误差优先」一致。
 *
 *      **R2 双闸触顶 ⇒ XM_CONVERGENCE 且不写结果**：子区间数上限与求值次数
 *      上限任一触顶即中止（03 篇 §5.1.1：迭代类 API 耗尽预算时必须返回
 *      XM_CONVERGENCE 且不写出参）——**不得**返回当前近似值冒充结果。
 *
 *      **R3 舍入地板必须显式判**：若 E1 舍入下界已超过请求容差，则再细分也
 *      达不到精度 ⇒ 直接判 `XM_CONVERGENCE`（并由调用方看到「精度不可达」），
 *      而不是无限细分烧预算。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/quadrature、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::AdaptiveIntegrate
 *  不变量: 成功时 out->absSum >= |out->value|；out->subdivisions >= 1；
 *          out->errEst >= 0
 *  线程:   reentrant（局部缓冲，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O601：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：分治子区间数与规则阶数加
 *                      上界判红（`reserve(maxSubdiv)` 的预留量不再由调用方任意
 *                      决定 ⇒ 分配失败被限制在**有界的小额申请**上，25 篇 §3）
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_NODES / _SEGMENTS（唯一公共定义点
 *                      numeric/chebyshev）⇒ 只留一份数字；并按裁定二订正「分配失败
 *                      不可达」措辞（① **不承诺**字面返回 XM_OOM）
 *============================================================================*/

#include "XMath/Numeric/Quadrature.h"


#include <cmath>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"

namespace xm {
namespace numeric {

namespace {

/// 一个分治子区间的状态
struct Segment {
    double a;      ///< 区间下端点
    double b;      ///< 区间上端点
    double value;  ///< 该子区间的积分估计
    double err;    ///< 该子区间的离散化误差估计
    double absSum; ///< 该子区间的 Σ|f_i|·w_i
};

/// 单个区间的规则差估计（高阶 − 低阶）经升腾度放大
XmStatus SegmentError(int64_t order, double a, double b, XmNumericEval f, void* ud,
                       double* value, double* err, double* absSum, int64_t* evals)
{
    const int64_t nHigh = order;
    const int64_t nLow = order / 2;
    /* D-45 ①：规则阶数决定 O(n) 的节点权工作区 ⇒ 越界在分配之前判红 */
    if ((order < 1) || (order > XM_NUMERIC_MAX_NODES)) {
        return XM_BAD_PARAM;
    }
    /* 高阶规则：节点权生成一次、求值一次（节点映射到 [a,b]） */
    std::vector<double> node(static_cast<size_t>(nHigh));
    std::vector<double> wgt(static_cast<size_t>(nHigh));
    /* 单一实现点：走**公共入口**（D-26：层内不得另有一份生成器） */
    XmErrBound ruleErr{0.0, 0.0};
    if (XmNumeric_GaussLegendreRule(static_cast<int32_t>(nHigh), node.data(), wgt.data(),
                                     &ruleErr) != XM_OK) {
        return XM_NUMERIC;
    }
    const double half = 0.5 * (b - a);
    const double mid = 0.5 * (a + b);
    std::vector<double> xs(static_cast<size_t>(nHigh));
    std::vector<double> ws(static_cast<size_t>(nHigh));
    for (int64_t i = 0; i < nHigh; ++i) {
        xs[static_cast<size_t>(i)] = mid + (half * node[static_cast<size_t>(i)]);
        ws[static_cast<size_t>(i)] = half * wgt[static_cast<size_t>(i)];
    }
    std::vector<double> fx(static_cast<size_t>(nHigh));
    XmStatus st = f(xs.data(), nHigh, fx.data(), ud);
    if (st != XM_OK) {
        return st;
    }
    double hiValue = 0.0;
    double hiAbs = 0.0;
    for (int64_t i = 0; i < nHigh; ++i) {
        const double fv = fx[static_cast<size_t>(i)];
        if (!Xm_IsFinite(fv)) {
            return XM_NUMERIC;
        }
        hiValue += fv * ws[static_cast<size_t>(i)];
        hiAbs += std::fabs(fv) * ws[static_cast<size_t>(i)];
    }
    /* 低阶规则（嵌套对的下位） */
    RuleEval lo;
    st = GaussLegendreOnInterval(nLow, a, b, f, ud, &lo);
    if (st != XM_OK) {
        return st;
    }
    /* 升腾度：反映函数在子区间内的非光滑性（QUADPACK 的 resasc 修正思想） */
    double resasc = 0.0;
    st = Ascrance(xs.data(), ws.data(), nHigh, fx.data(), f, ud, &resasc);
    if (st != XM_OK) {
        return st;
    }
    const double diff = std::fabs(hiValue - lo.value);
    /* 放大因子：光滑时 ≈ 1，折点处显著放大（10 篇 §4.2 的 resasc 修正） */
    const double scale = (hiAbs > 0.0) ? hiAbs : 1.0;
    const double amp = 1.0 + (50.0 * (resasc / scale));
    *value = hiValue;
    *err = diff * amp;
    *absSum = hiAbs;
    *evals = nHigh + nLow + 3;
    return XM_OK;
}

} /* namespace */

XmStatus AdaptiveIntegrate(const AdaptiveOptions& opt, XmNumericEval f, void* ud, double a,
                            double b, AdaptiveResult* out)
{
    if ((f == nullptr) || (out == nullptr) || (opt.order < 4) || (opt.maxSubdiv < 1) ||
        (opt.maxEvals < 1)) {
        return XM_BAD_PARAM;
    }
    /* D-45 ①「有界分配」：分治子区间缓冲按 `maxSubdiv` 预留 ⇒ 上界必须先判红，
     * 否则 `maxSubdiv` 就是一个**内存放大器**（调用方给 10⁹ ⇒ 40 GB 预留 ⇒
     * 未捕获 bad_alloc ⇒ 进程终止而不是 XM_OOM，25 篇 §3）。规则阶数同理：
     * 它决定 O(n²) 的节点权工作区。 */
    if (opt.maxSubdiv > XM_NUMERIC_MAX_SEGMENTS) {
        return XM_BAD_PARAM;
    }
    if (opt.order > XM_NUMERIC_MAX_NODES) {
        return XM_BAD_PARAM;
    }
    std::vector<Segment> segs;
    segs.reserve(static_cast<size_t>(opt.maxSubdiv));

    double value = 0.0;
    double err = 0.0;
    double absSum = 0.0;
    int64_t evals = 0;
    XmStatus st = SegmentError(opt.order, a, b, f, ud, &value, &err, &absSum, &evals);
    if (st != XM_OK) {
        return st;
    }
    Segment s0;
    s0.a = a;
    s0.b = b;
    s0.value = value;
    s0.err = err;
    s0.absSum = absSum;
    segs.push_back(s0);

    for (;;) {
        /* 总量按固定顺序重算（不增量累加 ⇒ 无漂移、逐位可复现） */
        double totalValue = 0.0;
        double totalErr = 0.0;
        double totalAbs = 0.0;
        for (size_t i = 0; i < segs.size(); ++i) {
            totalValue += segs[i].value;
            totalErr += segs[i].err;
            totalAbs += segs[i].absSum;
        }
        const double tol = (opt.absTol > (opt.relTol * std::fabs(totalValue)))
                               ? opt.absTol
                               : (opt.relTol * std::fabs(totalValue));
        if (totalErr <= tol) {
            out->value = totalValue;
            out->absSum = totalAbs;
            out->errEst = totalErr;
            out->evals = evals;
            out->subdivisions = static_cast<int64_t>(segs.size());
            return XM_OK;
        }
        /* 舍入地板：E1 下界已超过容差 ⇒ 再细分也达不到（10 篇 §5 的失败语义） */
        const double e1Floor = E1Bound(opt.order, totalAbs);
        if (e1Floor > tol) {
            return XM_CONVERGENCE;
        }
        if (static_cast<int64_t>(segs.size()) >= opt.maxSubdiv) {
            return XM_CONVERGENCE;
        }
        const int64_t need = (3 * opt.order) + 6;
        if ((evals + need) > opt.maxEvals) {
            return XM_CONVERGENCE;
        }
        /* 选误差估计最大的子区间（最大误差优先） */
        size_t best = 0;
        for (size_t i = 1; i < segs.size(); ++i) {
            if (segs[i].err > segs[best].err) {
                best = i;
            }
        }
        const double sa = segs[best].a;
        const double sb = segs[best].b;
        const double sm = 0.5 * (sa + sb);
        if (!((sm > sa) && (sm < sb))) {
            /* 区间已缩到浮点分辨率极限 ⇒ 无法再细分 */
            return XM_CONVERGENCE;
        }
        double va = 0.0;
        double ea = 0.0;
        double aa = 0.0;
        double vb = 0.0;
        double eb = 0.0;
        double ab = 0.0;
        int64_t n1 = 0;
        int64_t n2 = 0;
        st = SegmentError(opt.order, sa, sm, f, ud, &va, &ea, &aa, &n1);
        if (st != XM_OK) {
            return st;
        }
        st = SegmentError(opt.order, sm, sb, f, ud, &vb, &eb, &ab, &n2);
        if (st != XM_OK) {
            return st;
        }
        evals += n1 + n2;
        Segment left;
        left.a = sa;
        left.b = sm;
        left.value = va;
        left.err = ea;
        left.absSum = aa;
        Segment right;
        right.a = sm;
        right.b = sb;
        right.value = vb;
        right.err = eb;
        right.absSum = ab;
        segs[best] = left;
        segs.push_back(right);
    }
}

} /* namespace numeric */
} /* namespace xm */
