/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Integrate.cpp
 *  模块:   numeric（L6 数值方法） / quad（求积对外入口）
 *  职责:   XmNumeric_Integrate 的选项校验、规则分派、无穷区间变换、奇点分段
 *          与结果组装
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 结果原子提交**：所有中间量都算在局部变量里，**完全结束后一次写入**
 *      `result`；中途任何失败都**不写** `result` 的任何字段 ⇒ 调用方可安全复用
 *      上一次的缓冲（10 篇 §5「事务性」、22 篇 §3.1）。
 *
 *      **R2 无穷区间走有理变换，不靠截断**：∫_a^∞ 用 `x = a + (1−u)/u`（u ∈
 *      [0,1]）把无穷远端映射到有限端点，变换因子 `1/u²` 显式乘入 ⇒ **不**做
 *      「截断到某个大有限值再积」那种静默改题的做法。全实轴拆成左右两段分别
 *      变换（在 0 处切开，避免单段变换的两端都奇异）。
 *
 *      **R3 规则由调用方选，库不猜**：未实现的规则返回
 *      `XM_NOT_IMPLEMENTED`，**不**静默换一个规则（10 篇 §4.3 的选型纪律）。
 *      ⚠ rev4：**tanh-sinh 已落地**（`TanhSinh.cpp`）⇒ 该分支不再是「未实现」，
 *      而是**在共享的阶数归一化之前分派**（它的 `order` 是**层数**不是节点数，
 *      且它自带无穷区间处理，**不走**本文件的有理变换）。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/quadrature、numeric/internal/XmI_Numeric.h
 *  导出:   XmNumeric_QuadOptsInit、XmNumeric_Integrate
 *  不变量: 成功时 result->err.abs 为有限非负值；result->errEstimateAbs >= 0；
 *          result->cert == XM_CERT_UNVERIFIED（**tanh-sinh 路径除外**：它给
 *          XM_CERT_BOUNDED / XM_CERT_INCONCLUSIVE）；失败时 result 不被改写
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O601：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：分治子区间数与奇点个数加
 *                      上界判红；分段缓冲按已知上界预留（分配量有可证上界 ⇒
 *                      分配失败被限制在**有界的小额申请**上，25 篇 §3）
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_NODES / _SEGMENTS（唯一公共定义点
 *                      numeric/chebyshev）⇒ 只留一份数字；并按裁定二订正「分配失败
 *                      不可达」措辞（① **不承诺**字面返回 XM_OOM）
 *      2026-10-23  rev4  R7-WB（L6 补齐 tanh-sinh 求积）：`XM_QUAD_TANH_SINH`
 *                      从「未实现」改为**真实分派**（内核在 `TanhSinh.cpp`）；
 *                      该规则在共享的阶数归一化**之前**分派（`order` = 层数），
 *                      且自带无穷区间与奇点分段（本文件的有理变换只服务其它规则）
 *============================================================================*/

#include "XMath/Numeric/Quadrature.h"


#include <cmath>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"

namespace {

using xm::numeric::AdaptiveIntegrate;
using xm::numeric::AdaptiveOptions;
using xm::numeric::AdaptiveResult;
using xm::numeric::ClenshawCurtisRule;
using xm::numeric::E1Bound;
using xm::numeric::GaussLegendreOnInterval;
using xm::numeric::RuleEval;
using xm::numeric::TanhSinhIntegrate;

/// 无穷区间变换的种类
enum TransformKind {
    kTransformNone = 0,  ///< 恒等（有限区间）
    kTransformRight = 1, ///< 右端无穷：x = anchor + (1−u)/u
    kTransformLeft = 2   ///< 左端无穷：x = anchor − (1−u)/u
};

/// 无穷区间变换的上下文
struct TransformCtx {
    XmNumericEval f;   ///< 原始被积函数
    void* ud;          ///< 原始上下文
    int kind;          ///< TransformKind
    double anchor;     ///< 有限端锚点（右端无穷时为 a，左端无穷时为 b）
};

/// 变换后的被积函数：g(u) = f(x(u))·|dx/du|
XmStatus TransformedEval(const double* u, int64_t n, double* g, void* ud)
{
    const TransformCtx* ctx = static_cast<const TransformCtx*>(ud);
    std::vector<double> x(static_cast<size_t>(n));
    std::vector<double> fx(static_cast<size_t>(n));
    for (int64_t i = 0; i < n; ++i) {
        const double ui = u[i];
        if (!(ui > 0.0)) {
            /* u = 0 ⇒ x = ±∞：变换在此处奇异（有限端点规则不会取到该点） */
            return XM_NUMERIC;
        }
        const double t = (1.0 - ui) / ui;
        x[static_cast<size_t>(i)] =
            (ctx->kind == kTransformRight) ? (ctx->anchor + t) : (ctx->anchor - t);
    }
    const XmStatus st = ctx->f(x.data(), n, fx.data(), ctx->ud);
    if (st != XM_OK) {
        return st;
    }
    for (int64_t i = 0; i < n; ++i) {
        const double ui = u[i];
        const double jac = 1.0 / (ui * ui);
        const double gv = fx[static_cast<size_t>(i)] * jac;
        if (!Xm_IsFinite(gv)) {
            return XM_NUMERIC;
        }
        g[i] = gv;
    }
    return XM_OK;
}

/// 一个待积区间
struct Segment {
    double a;
    double b;
};

/// 在单个区间上按规则求积，产出值 / 绝对值和 / 离散化估计 / 求值次数
XmStatus IntegrateSegment(const XmQuadOptions& o, int64_t order, XmNumericEval f, void* ud,
                           double a, double b, int64_t maxEvalsLeft, double* value,
                           double* absSum, double* errEst, int64_t* evals, int64_t* subdivs)
{
    if (o.rule == XM_QUAD_ADAPTIVE) {
        AdaptiveOptions ao;
        ao.order = order;
        ao.maxSubdiv = o.maxSubdiv;
        ao.maxEvals = (maxEvalsLeft > 0) ? maxEvalsLeft : 1;
        ao.absTol = o.absTol;
        ao.relTol = o.relTol;
        AdaptiveResult ar;
        const XmStatus st = AdaptiveIntegrate(ao, f, ud, a, b, &ar);
        if (st != XM_OK) {
            return st;
        }
        *value = ar.value;
        *absSum = ar.absSum;
        *errEst = ar.errEst;
        *evals = ar.evals;
        *subdivs = ar.subdivisions;
        return XM_OK;
    }
    /* 固定规则：与低阶规则配对，给出规则差估计（离散化误差的估计口径） */
    RuleEval hi;
    RuleEval lo;
    XmStatus st;
    if (o.rule == XM_QUAD_CLENSHAW) {
        st = ClenshawCurtisRule(order, a, b, f, ud, &hi);
        if (st != XM_OK) {
            return st;
        }
        st = ClenshawCurtisRule(order / 2, a, b, f, ud, &lo);
    } else {
        st = GaussLegendreOnInterval(order, a, b, f, ud, &hi);
        if (st != XM_OK) {
            return st;
        }
        st = GaussLegendreOnInterval(order / 2, a, b, f, ud, &lo);
    }
    if (st != XM_OK) {
        return st;
    }
    *value = hi.value;
    *absSum = hi.absSum;
    *errEst = std::fabs(hi.value - lo.value);
    *evals = hi.evals + lo.evals;
    *subdivs = 1;
    return XM_OK;
}

} /* namespace */

XmStatus XmNumeric_QuadOptsInit(XmQuadOptions* opt)
{
    if (opt == nullptr) {
        return XM_BAD_PARAM;
    }
    opt->structSize = static_cast<uint32_t>(sizeof(XmQuadOptions));
    opt->absTol = 1.0e-12;
    opt->relTol = 1.0e-12;
    opt->a = 0.0;
    opt->b = 1.0;
    opt->maxSubdiv = 20;
    opt->maxEvals = 100000;
    opt->order = 0;
    opt->breakpoints = nullptr;
    opt->nBreakpoints = 0;
    opt->rule = static_cast<uint8_t>(XM_QUAD_ADAPTIVE);
    for (int32_t i = 0; i < 7; ++i) {
        opt->reserved[i] = 0;
    }
    return XM_OK;
}

XmStatus XmNumeric_Integrate(const XmQuadOptions* opt, XmNumericEval f, void* userData,
                              XmQuadResult* result)
{
    if ((f == nullptr) || (result == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (result->structSize != static_cast<uint32_t>(sizeof(XmQuadResult))) {
        return XM_BAD_PARAM;
    }
    if ((opt != nullptr) &&
        (opt->structSize != static_cast<uint32_t>(sizeof(XmQuadOptions)))) {
        return XM_BAD_PARAM;
    }
    /* 选项的本地副本用**声明式拷贝**取得（而不是先建空壳再赋值）：这样"每个
       选项字段确实被读过"在静态判据（门禁 deadopts 的按类型定向绑定）里可见，
       不会出现"实现读了但判据看不见 ⇒ 误报死选项"。 */
    XmQuadOptions o = (opt != nullptr) ? *opt : XmQuadOptions{};
    if (opt == nullptr) {
        (void)XmNumeric_QuadOptsInit(&o);
    }
    /* ── 入参校验（03 篇 §5.1：NaN 入参判坏参数） ── */
    if (!(o.absTol > 0.0) || !(o.relTol > 0.0)) {
        return XM_BAD_PARAM;
    }
    if ((o.maxSubdiv < 1) || (o.maxEvals < 1)) {
        return XM_BAD_PARAM;
    }
    /* D-45 ①「有界分配」：分治子区间数与奇点个数都必须先判红 —— 前者决定
     * Adaptive 的区间缓冲预留量，后者决定本文件的分段缓冲大小 ⇒ 越界在
     * **分配之前**就被拒 ⇒ 分配失败被限制在**有界的小额申请**上（25 篇 §3）。 */
    if (o.maxSubdiv > XM_NUMERIC_MAX_SEGMENTS) {
        return XM_BAD_PARAM;
    }
    if (o.nBreakpoints > XM_NUMERIC_MAX_SEGMENTS) {
        return XM_BAD_PARAM;
    }
    /* 规则阶数上限：节点权生成需 O(n²) 工作区（f64 档 n = XM_NUMERIC_MAX_NODES 时约
     * 8 MiB）⇒
     * 无上限时 order 成了内存放大器（n = 10⁵ ⇒ 80 GiB 申请 ⇒ 未捕获 bad_alloc
     * ⇒ 进程 abort）。f64 下规则的权精度在 n ≳ 10³ 亦已触底 ⇒ 双重理由封顶。 */
    if (o.order > XM_NUMERIC_MAX_NODES) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(o.a) || Xm_IsNaN(o.b)) {
        return XM_BAD_PARAM;
    }
    if (o.rule > static_cast<uint8_t>(XM_QUAD_CLENSHAW)) {
        return XM_BAD_PARAM;
    }
    if (!(o.a < o.b)) {
        return XM_DOMAIN;
    }
    if ((o.nBreakpoints < 0) || ((o.nBreakpoints > 0) && (o.breakpoints == nullptr))) {
        return XM_BAD_PARAM;
    }
    const bool infinite = Xm_IsInf(o.a) || Xm_IsInf(o.b);
    if (infinite && (o.nBreakpoints > 0)) {
        /* 奇点坐标在原变量上，变换后不再对应 ⇒ 本版不支持 */
        return XM_BAD_PARAM;
    }
    /* tanh-sinh：**自带无穷区间处理与层数语义** ⇒ 在共享的「规则阶数」归一化
     * 之前分派（该规则的 `order` 是**层数**，不是节点数；且它不走有理变换 ——
     * 见 TanhSinh.cpp 盒式头 R5）。 */
    if (o.rule == static_cast<uint8_t>(XM_QUAD_TANH_SINH)) {
        return TanhSinhIntegrate(o, f, userData, result);
    }
    /* 规则阶数：默认 32；取偶数且 ≥ 4（嵌套对的下位至少 2 点） */
    int64_t order = (o.order > 0) ? o.order : 32;
    if (order < 4) {
        order = 4;
    }
    if ((order % 2) != 0) {
        order += 1;
    }
    if (infinite) {
        if (o.rule == static_cast<uint8_t>(XM_QUAD_CLENSHAW)) {
            /* CC 规则会采到端点，而变换后的端点是奇异的 ⇒ 不支持 */
            return XM_UNSUPPORTED;
        }
    }

    /* ── 分段：用户给定奇点把区间切开（QAGP 语义） ── */
    std::vector<Segment> segs;
    /* D-45 ①：分段缓冲的大小由 `nBreakpoints` 决定 ⇒ 先按已知上界预留
     * （nBreakpoints ≤ XM_NUMERIC_MAX_SEGMENTS ⇒ ≤ 1 MiB），避免 push_back 的增长路径
     * 把「分配量」变成实现细节。 */
    segs.reserve(static_cast<size_t>(o.nBreakpoints) + 1u);
    if (o.nBreakpoints > 0) {
        double prev = o.a;
        for (int64_t i = 0; i < o.nBreakpoints; ++i) {
            const double bp = o.breakpoints[i];
            if (Xm_IsNaN(bp) || !(bp > prev) || !(bp < o.b)) {
                return XM_BAD_PARAM;
            }
            Segment s;
            s.a = prev;
            s.b = bp;
            segs.push_back(s);
            prev = bp;
        }
        Segment s;
        s.a = prev;
        s.b = o.b;
        segs.push_back(s);
    } else {
        Segment s;
        s.a = o.a;
        s.b = o.b;
        segs.push_back(s);
    }

    /* ── 无穷区间：切成变换后的有限段 ── */
    TransformCtx tctx;
    tctx.f = f;
    tctx.ud = userData;
    tctx.kind = kTransformNone;
    tctx.anchor = 0.0;
    std::vector<Segment> work;
    if (infinite) {
        if (Xm_IsInf(o.a) && Xm_IsInf(o.b)) {
            /* 全实轴：在 0 处切开，两侧各做一次变换 */
            tctx.kind = kTransformLeft;
            tctx.anchor = 0.0;
            Segment l;
            l.a = 0.0;
            l.b = 1.0;
            work.push_back(l);
            tctx.kind = kTransformRight;
            tctx.anchor = 0.0;
            Segment r;
            r.a = 0.0;
            r.b = 1.0;
            work.push_back(r);
        } else if (Xm_IsInf(o.a)) {
            tctx.kind = kTransformLeft;
            tctx.anchor = o.b;
            Segment l;
            l.a = 0.0;
            l.b = 1.0;
            work.push_back(l);
        } else {
            tctx.kind = kTransformRight;
            tctx.anchor = o.a;
            Segment r;
            r.a = 0.0;
            r.b = 1.0;
            work.push_back(r);
        }
    } else {
        work = segs;
    }

    /* ── 逐段求积 ── */
    double totalValue = 0.0;
    double totalAbs = 0.0;
    double totalErr = 0.0;
    int64_t totalEvals = 0;
    int64_t totalSubdivs = 0;
    const XmNumericEval evalFn = infinite ? TransformedEval : f;
    void* evalUd = infinite ? static_cast<void*>(&tctx) : userData;
    for (size_t i = 0; i < work.size(); ++i) {
        double value = 0.0;
        double absSum = 0.0;
        double errEst = 0.0;
        int64_t evals = 0;
        int64_t subdivs = 0;
        const XmStatus st =
            IntegrateSegment(o, order, evalFn, evalUd, work[i].a, work[i].b,
                             o.maxEvals - totalEvals, &value, &absSum, &errEst, &evals, &subdivs);
        if (st != XM_OK) {
            return st;
        }
        totalValue += value;
        totalAbs += absSum;
        totalErr += errEst;
        totalEvals += evals;
        totalSubdivs += subdivs;
    }

    /* ── 结果组装（原子提交：全部算完才写） ── */
    XmQuadResult out = {};
    out.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    out.value = totalValue;
    out.err.abs = E1Bound(order, totalAbs);
    out.err.rel = 0.0;
    out.errEstimateAbs = totalErr;
    out.errEstimateRel = (std::fabs(totalValue) > 0.0)
                             ? (totalErr / std::fabs(totalValue))
                             : ((totalErr > 0.0) ? HUGE_VAL : 0.0);
    out.evals = totalEvals;
    out.subdivisions = totalSubdivs;
    out.cert = XM_CERT_UNVERIFIED;
    for (int32_t i = 0; i < 4; ++i) {
        out.reserved[i] = 0;
    }
    *result = out;
    return XM_OK;
}
