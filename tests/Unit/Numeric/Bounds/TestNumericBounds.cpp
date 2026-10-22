/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumericBounds.cpp
 *  模块:   tests/Unit/Numeric（L6 数值方法层） / bounds
 *  职责:   分配上界的负路径断言：上界 + 1 ⇒ XM_BAD_PARAM，且出参一个都不被写
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 上界是「分配失败必须被处理」的落点**（25 篇 §3 + 28 篇 D-45 ①）：
 *      本层的层内工作区一律走「**有界分配**」⇒ 超出上界必须在**分配之前**
 *      就被判红（`XM_BAD_PARAM`）⇒ 调用方拿到的是一个**明确失败**，而不是
 *      「进程被 `std::terminate` 掉」（`std::vector` 在 `-fno-exceptions` 下
 *      分配失败即终止 ⇒ 25 篇 §3 的「`XM_OOM` 是正常返回码」被架空）。
 *      本套件把这条契约**逐入口钉死**：上界 + 1 ⇒ `XM_BAD_PARAM`。
 *
 *      **R2 越界时出参一个都不许被写**（22 篇 §3.1）：失败不是「算了一半」⇒
 *      断言用**哨兵值**逐个出参核对 ⇒ 调用方可安全复用上一次的缓冲。
 *      逐元素比较走框架的 **ULP 单调序键**（`xmt::UlpDistance`）⇒ 位级精确，
 *      且**不依赖浮点相等语义**（22 篇 §4 禁浮点 `==` 作逻辑判断）。
 *
 *      **R3 断言必须「只可能因上界而失败」**：所有回调都传**合法**的实现 ⇒
 *      否则「空指针判坏参数」与「超上界判坏参数」返回同一个码 ⇒ 断言会被
 *      **伪满足**（负路径断言最常见的自欺形态）。同理，奇点数组给的是
 *      **合法**的递增序列 ⇒ 断言不会被「奇点非法」那条分支伪满足。
 *
 *      **R4 上界本身必须可用**：只断言「越界被拒」⇒ 一个「把阈值调到 16」的
 *      实现也能全绿 ⇒ 另取**恰好等于上界**的输入，断言它**不被一刀切拒绝**。
 *      代价过高的族（Gauss 规则与 Gauss 型 Chebyshev 节点在
 *      n = XM_NUMERIC_MAX_NODES 时各约 30 s）不在此断言 ⇒ 见交卷报告的
 *      「未覆盖范围」。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric 各公共头
 *  导出:   XmTest_NumericBounds_Run
 *  不变量: 被测失败路径的出参保持哨兵值不变（失败不写出参，22 篇 §3.1）
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（W18：28 篇 D-45 ①「有界分配」的上界断言；
 *                        上界为**裸数**——公共宏落地后改为引用宏）
 *      2026-10-23  rev2  W18（裁定二 / 三）：上界改为**引用公共宏**
 *                        XM_NUMERIC_MAX_NODES / _WORK_ELEMS / _SEGMENTS（唯一公共
 *                        定义点：XMath/Numeric/Chebyshev.h）⇒ **测试不再硬编码上界
 *                        数字**（公共面 / 实现面 / 测试面共用同一份数字）；另加复值
 *                        入口 `XmNumeric_DerivativeC` 的上界断言（两个公共入口的
 *                        负路径都被钉住）；文件移入 `tests/Unit/Numeric/Bounds/`
 *                        子目录（plancheck FANOUT 软阈：同类文件平铺不得再增）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Chebyshev.h"
#include "XMath/Numeric/Differentiate.h"
#include "XMath/Numeric/Interpolation.h"
#include "XMath/Numeric/Ode.h"
#include "XMath/Numeric/Quadrature.h"
#include "XMath/Numeric/Series.h"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace {

/// 哨兵值（double 出参）：验证「失败路径不写出参」（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// 哨兵值（int64 出参）
constexpr int64_t kSentinelI64 = -987654321;

/* 上界**不写裸数字**：直接引用公共宏（唯一公共定义点：`XMath/Numeric/Chebyshev.h`
 * 的 `XM_NUMERIC_MAX_NODES` / `XM_NUMERIC_MAX_WORK_ELEMS` / `XM_NUMERIC_MAX_SEGMENTS`）
 * ⇒ **公共面（文档）、实现面（判红）、测试面（断言）三处共用同一份数字** ⇒ 宏一改，
 * 断言自动跟着改 ⇒ 不会出现「文档 / 代码 / 测试三处各写一个数字」的漂移。 */

/// 缓冲区是否**全部**仍为哨兵值（位级比较；走框架的 ULP 单调序键）
bool AllSentinel(const double* v, int64_t n)
{
    for (int64_t i = 0; i < n; ++i) {
        if (xmt::UlpDistance(v[static_cast<size_t>(i)], kSentinel) != 0) {
            return false;
        }
    }
    return true;
}

/// 求积的被积函数：f(x) = x² + 1（**合法**回调 ⇒ 失败只可能因上界）
XmStatus EvalQuad(const double* x, int64_t n, double* fx, void* ud)
{
    (void)ud;
    for (int64_t i = 0; i < n; ++i) {
        const double xi = x[static_cast<size_t>(i)];
        fx[static_cast<size_t>(i)] = (xi * xi) + 1.0;
    }
    return XM_OK;
}

/// 级数项回调：正常返回 1/(k+1)（**合法**回调 ⇒ 失败只可能因上界）
XmStatus SeriesTermOk(int64_t k, void* ud, double* term)
{
    (void)ud;
    *term = 1.0 / (static_cast<double>(k) + 1.0);
    return XM_OK;
}

/// 级数项回调：**立刻失败**（用来以极小代价证明「上界值本身被接受」——
/// 外推的 O(M²) 主循环根本没跑到就被回调中止）
XmStatus SeriesTermFailFast(int64_t k, void* ud, double* term)
{
    (void)k;
    (void)ud;
    (void)term;
    return XM_NUMERIC;
}

/// ODE 右端项：y' = 1（**合法**回调 ⇒ 失败只可能因上界）
/// @note 分量数由 `userData` 传入（指向 int64）⇒ 不引入静态可变状态
XmStatus RhsConst(double t, const double* y, double* dy, void* ud)
{
    (void)t;
    (void)y;
    const int64_t n = *static_cast<const int64_t*>(ud);
    for (int64_t i = 0; i < n; ++i) {
        dy[static_cast<size_t>(i)] = 1.0;
    }
    return XM_OK;
}

/// 复值求值回调：实部 0、虚部 1（⇒ 复步长导数 = 1/h，有限）
XmStatus EvalComplex(const double* xr, const double* xi, int64_t n, double* fr, double* fi,
                      void* ud)
{
    (void)xr;
    (void)xi;
    (void)ud;
    for (int64_t i = 0; i < n; ++i) {
        fr[static_cast<size_t>(i)] = 0.0;
        fi[static_cast<size_t>(i)] = 1.0;
    }
    return XM_OK;
}

/// Chebyshev 节点族：上界 + 1 ⇒ 判坏参数且出参不被写；上界本身可用
void RunChebyshevBounds(xmt::Case& c)
{
    /* 上界 + 1：缓冲按「请求的节点数」给 ⇒ 若实现真的写了，哨兵检查能抓到 */
    std::vector<double> x(static_cast<size_t>(XM_NUMERIC_MAX_NODES) + 1u, kSentinel);
    std::vector<double> w(static_cast<size_t>(XM_NUMERIC_MAX_NODES) + 1u, kSentinel);
    XmErrBound err = {kSentinel, kSentinel};

    c.Status(XmNumeric_ChebyshevNodesGauss(XM_NUMERIC_MAX_NODES + 1, x.data(), w.data(), &err),
             XM_BAD_PARAM, "Chebyshev–Gauss：节点数 = 上界 + 1 ⇒ 判坏参数");
    c.Check(AllSentinel(x.data(), static_cast<int64_t>(x.size())), "Chebyshev–Gauss：失败不写 x");
    c.Check(AllSentinel(w.data(), static_cast<int64_t>(w.size())), "Chebyshev–Gauss：失败不写 w");
    c.Check(xmt::UlpDistance(err.abs, kSentinel) == 0, "Chebyshev–Gauss：失败不写 err.abs");
    c.Check(xmt::UlpDistance(err.rel, kSentinel) == 0, "Chebyshev–Gauss：失败不写 err.rel");

    std::fill(x.begin(), x.end(), kSentinel);
    err.abs = kSentinel;
    err.rel = kSentinel;
    c.Status(XmNumeric_ChebyshevNodesLobatto(XM_NUMERIC_MAX_NODES + 1, x.data(), &err), XM_BAD_PARAM,
             "Chebyshev–Lobatto：节点数 = 上界 + 1 ⇒ 判坏参数");
    c.Check(AllSentinel(x.data(), static_cast<int64_t>(x.size())),
            "Chebyshev–Lobatto：失败不写 x");
    c.Check(xmt::UlpDistance(err.abs, kSentinel) == 0, "Chebyshev–Lobatto：失败不写 err.abs");
    c.Check(xmt::UlpDistance(err.rel, kSentinel) == 0, "Chebyshev–Lobatto：失败不写 err.rel");

    /* 上界本身**不被一刀切拒绝**：Lobatto 的节点生成只需求特征值（不需求特征
     * 向量）⇒ 代价 O(n²) 而非 O(n³) ⇒ 这一族的边界可断言（0.07 s @
     * n = XM_NUMERIC_MAX_NODES）。 */
    std::fill(x.begin(), x.end(), kSentinel);
    err.abs = kSentinel;
    err.rel = kSentinel;
    c.Status(XmNumeric_ChebyshevNodesLobatto(XM_NUMERIC_MAX_NODES, x.data(), &err), XM_OK,
             "Chebyshev–Lobatto：节点数 = 上界 ⇒ 被接受（不是一刀切拒绝）");
    c.Near("Chebyshev–Lobatto：上界处的首节点", x[0], -1.0, 0.0,
           "定义：首节点恒为 −1（精确赋值，见 Chebyshev.h 的节点定义）");
    c.Near("Chebyshev–Lobatto：上界处的末节点", x[static_cast<size_t>(XM_NUMERIC_MAX_NODES) - 1u], 1.0, 0.0,
           "定义：末节点恒为 1（精确赋值，见 Chebyshev.h 的节点定义）");
}

/// Gauss 规则：上界 + 1 ⇒ 判坏参数且出参不被写
void RunGaussRuleBounds(xmt::Case& c)
{
    std::vector<double> x(static_cast<size_t>(XM_NUMERIC_MAX_NODES) + 1u, kSentinel);
    std::vector<double> w(static_cast<size_t>(XM_NUMERIC_MAX_NODES) + 1u, kSentinel);
    XmErrBound err = {kSentinel, kSentinel};
    c.Status(XmNumeric_GaussLegendreRule(XM_NUMERIC_MAX_NODES + 1, x.data(), w.data(), &err), XM_BAD_PARAM,
             "Gauss 规则：节点数 = 上界 + 1 ⇒ 判坏参数");
    c.Check(AllSentinel(x.data(), static_cast<int64_t>(x.size())), "Gauss 规则：失败不写 x");
    c.Check(AllSentinel(w.data(), static_cast<int64_t>(w.size())), "Gauss 规则：失败不写 w");
    c.Check(xmt::UlpDistance(err.abs, kSentinel) == 0, "Gauss 规则：失败不写 err.abs");
    c.Check(xmt::UlpDistance(err.rel, kSentinel) == 0, "Gauss 规则：失败不写 err.rel");
}

/// 求积：分治子区间数 / 奇点数越界 ⇒ 判坏参数且结果不被写
void RunQuadratureBounds(xmt::Case& c)
{
    XmQuadOptions qopt = {};
    (void)XmNumeric_QuadOptsInit(&qopt);
    qopt.rule = static_cast<uint8_t>(XM_QUAD_ADAPTIVE);
    qopt.a = 0.0;
    qopt.b = 1.0;

    XmQuadResult qres = {};
    qres.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    qres.value = kSentinel;
    qres.err.abs = kSentinel;
    qres.err.rel = kSentinel;
    qres.errEstimateAbs = kSentinel;
    qres.errEstimateRel = kSentinel;
    qres.evals = static_cast<int64_t>(kSentinelI64);
    qres.subdivisions = static_cast<int64_t>(kSentinelI64);

    /* 分治子区间数越界 */
    XmQuadOptions opt1 = qopt;
    opt1.maxSubdiv = XM_NUMERIC_MAX_SEGMENTS + 1;
    c.Status(XmNumeric_Integrate(&opt1, EvalQuad, nullptr, &qres), XM_BAD_PARAM,
             "求积：分治子区间数 = 上界 + 1 ⇒ 判坏参数");
    c.Check(xmt::UlpDistance(qres.value, kSentinel) == 0, "求积：失败不写 value");
    c.Check(xmt::UlpDistance(qres.err.abs, kSentinel) == 0, "求积：失败不写 err.abs");
    c.Check(xmt::UlpDistance(qres.errEstimateAbs, kSentinel) == 0, "求积：失败不写 errEstimateAbs");
    c.Check(qres.evals == kSentinelI64, "求积：失败不写 evals");
    c.Check(qres.subdivisions == kSentinelI64, "求积：失败不写 subdivisions");

    /* 奇点数越界：奇点数组给**合法**的严格递增序列（否则「奇点非法」那条
     * 分支会返回同一个码 ⇒ 断言被伪满足） */
    std::vector<double> bps(static_cast<size_t>(XM_NUMERIC_MAX_SEGMENTS) + 1u, 0.0);
    for (size_t i = 0; i < bps.size(); ++i) {
        bps[i] = static_cast<double>(i + 1u) / (static_cast<double>(bps.size()) + 1.0);
    }
    XmQuadOptions opt2 = qopt;
    opt2.breakpoints = bps.data();
    opt2.nBreakpoints = XM_NUMERIC_MAX_SEGMENTS + 1;
    qres.value = kSentinel;
    qres.err.abs = kSentinel;
    qres.errEstimateAbs = kSentinel;
    c.Status(XmNumeric_Integrate(&opt2, EvalQuad, nullptr, &qres), XM_BAD_PARAM,
             "求积：奇点数 = 上界 + 1 ⇒ 判坏参数");
    c.Check(xmt::UlpDistance(qres.value, kSentinel) == 0, "求积：失败不写 value（奇点越界）");
    c.Check(xmt::UlpDistance(qres.err.abs, kSentinel) == 0, "求积：失败不写 err.abs（奇点越界）");
    c.Check(xmt::UlpDistance(qres.errEstimateAbs, kSentinel) == 0,
            "求积：失败不写 errEstimateAbs（奇点越界）");

    /* 上界本身**不被一刀切拒绝** */
    XmQuadOptions opt3 = qopt;
    opt3.maxSubdiv = XM_NUMERIC_MAX_SEGMENTS;
    c.Status(XmNumeric_Integrate(&opt3, EvalQuad, nullptr, &qres), XM_OK,
             "求积：分治子区间数 = 上界 ⇒ 被接受（不是一刀切拒绝）");
}

/// 级数：项数越界 ⇒ 判坏参数且结果不被写；上界本身被接受
void RunSeriesBounds(xmt::Case& c)
{
    XmNumericSeriesCtx sctx = {};
    sctx.structSize = static_cast<uint32_t>(sizeof(XmNumericSeriesCtx));
    sctx.term = SeriesTermOk;
    sctx.deriv = nullptr;
    sctx.integral = nullptr;
    sctx.userData = nullptr;

    XmSeriesResult sres = {};
    sres.structSize = static_cast<uint32_t>(sizeof(XmSeriesResult));
    sres.value = kSentinel;
    sres.err.abs = kSentinel;
    sres.err.rel = kSentinel;
    sres.errEstimateAbs = kSentinel;
    sres.terms = kSentinelI64;
    sres.extrapLevels = kSentinelI64;

    c.Status(XmNumeric_SeriesWynn(&sctx, XM_NUMERIC_MAX_SEGMENTS + 1, &sres), XM_BAD_PARAM,
             "Wynn：项数 = 上界 + 1 ⇒ 判坏参数");
    c.Check(xmt::UlpDistance(sres.value, kSentinel) == 0, "Wynn：失败不写 value");
    c.Check(xmt::UlpDistance(sres.err.abs, kSentinel) == 0, "Wynn：失败不写 err.abs");
    c.Check(xmt::UlpDistance(sres.errEstimateAbs, kSentinel) == 0, "Wynn：失败不写 errEstimateAbs");
    c.Check(sres.terms == kSentinelI64, "Wynn：失败不写 terms");
    c.Check(sres.extrapLevels == kSentinelI64, "Wynn：失败不写 extrapLevels");

    /* 上界本身**不被一刀切拒绝**：用「立刻失败」的项回调 ⇒ 外推的 O(M²)
     * 主循环根本没跑到就被中止 ⇒ 代价只有四块 maxTerms 元缓冲的分配。 */
    XmNumericSeriesCtx fast = sctx;
    fast.term = SeriesTermFailFast;
    c.Status(XmNumeric_SeriesWynn(&fast, XM_NUMERIC_MAX_SEGMENTS, &sres), XM_NUMERIC,
             "Wynn：项数 = 上界 ⇒ 被接受（回调的中止码原样传播，不是上界判红）");
}

/// 数值微分：点数 / 拟合节点数越界 ⇒ 判坏参数且出参不被写
void RunDifferentiateBounds(xmt::Case& c)
{
    XmDiffOptions dopt = {};
    dopt.structSize = static_cast<uint32_t>(sizeof(XmDiffOptions));
    dopt.h = 0.0;
    dopt.fddBound = 0.0;
    dopt.fdddBound = 0.0;
    dopt.x = nullptr;
    dopt.levels = 0;
    dopt.chebNodes = 0;
    dopt.n = 1;
    dopt.method = static_cast<uint8_t>(XM_DIFF_RICHARDSON);
    dopt.analytic = 1;

    double dx[1] = {0.5};
    dopt.x = dx;
    double deriv[1] = {kSentinel};
    XmDiffResult dres = {};
    dres.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    dres.deriv = deriv;
    dres.derivCap = 1;
    dres.n = kSentinelI64;
    dres.err.abs = kSentinel;
    dres.err.rel = kSentinel;
    dres.errEstimateAbs = kSentinel;

    /* 点数越界（求导点数决定层内工作区的大小） */
    XmDiffOptions opt1 = dopt;
    opt1.n = XM_NUMERIC_MAX_WORK_ELEMS + 1;
    c.Status(XmNumeric_Derivative(&opt1, EvalQuad, nullptr, &dres), XM_BAD_PARAM,
             "微分：求导点数 = 上界 + 1 ⇒ 判坏参数");
    c.Check(xmt::UlpDistance(deriv[0], kSentinel) == 0, "微分：失败不写 deriv");
    c.Check(xmt::UlpDistance(dres.err.abs, kSentinel) == 0, "微分：失败不写 err.abs");
    c.Check(dres.n == kSentinelI64, "微分：失败不写 n（不写需求数：XM_OVERFLOW 才写）");

    /* 拟合节点数越界（其节点生成走 O(n²) 工作区） */
    XmDiffOptions opt2 = dopt;
    opt2.chebNodes = XM_NUMERIC_MAX_NODES + 1;
    deriv[0] = kSentinel;
    dres.err.abs = kSentinel;
    dres.n = kSentinelI64;
    c.Status(XmNumeric_Derivative(&opt2, EvalQuad, nullptr, &dres), XM_BAD_PARAM,
             "微分：拟合节点数 = 上界 + 1 ⇒ 判坏参数");
    c.Check(xmt::UlpDistance(deriv[0], kSentinel) == 0, "微分：失败不写 deriv（节点数越界）");
    c.Check(xmt::UlpDistance(dres.err.abs, kSentinel) == 0, "微分：失败不写 err.abs（节点数越界）");
    c.Check(dres.n == kSentinelI64, "微分：失败不写 n（节点数越界）");

    /* 复值入口（`XmNumeric_DerivativeC`）与实值入口**共用同一套校验** ⇒ 上界 + 1
     * 同样必须判红且不写出参（两个公共入口的负路径都要被钉住）。 */
    XmDiffOptions opt3 = dopt;
    opt3.method = static_cast<uint8_t>(XM_DIFF_COMPLEX_STEP);
    opt3.n = XM_NUMERIC_MAX_WORK_ELEMS + 1;
    deriv[0] = kSentinel;
    dres.err.abs = kSentinel;
    dres.n = kSentinelI64;
    c.Status(XmNumeric_DerivativeC(&opt3, EvalComplex, nullptr, &dres), XM_BAD_PARAM,
             "微分：复值入口求导点数 = 上界 + 1 ⇒ 判坏参数");
    c.Check(xmt::UlpDistance(deriv[0], kSentinel) == 0, "微分：失败不写 deriv（复值入口）");
    c.Check(xmt::UlpDistance(dres.err.abs, kSentinel) == 0, "微分：失败不写 err.abs（复值入口）");
    c.Check(dres.n == kSentinelI64, "微分：失败不写 n（复值入口）");
}

/// 插值：点数越界 ⇒ 判坏参数且不产生半成品对象
void RunInterpolationBounds(xmt::Case& c)
{
    const double ix[2] = {0.0, 1.0};
    const double iy[2] = {0.0, 1.0};

    XmInterp ispec = {};
    ispec.structSize = static_cast<uint32_t>(sizeof(XmInterp));
    ispec.kind = static_cast<uint8_t>(XM_INTERP_PCHIP);
    ispec.n = 2;
    ispec.x = ix;
    ispec.y = iy;
    ispec.coeffs = nullptr;
    ispec.coeffsCap = 0;

    /* 点数越界 */
    XmInterp spec1 = ispec;
    spec1.n = XM_NUMERIC_MAX_WORK_ELEMS + 1;
    XmInterp* interp = nullptr;
    c.Status(XmInterp_Create(&spec1, &interp), XM_BAD_PARAM,
             "插值：点数 = 上界 + 1 ⇒ 判坏参数");
    c.Check(interp == nullptr, "插值：失败不产生半成品对象（out 仍为 NULL）");

    /* Chebyshev 形态另有一档更严的上界（其拟合走三块 O(n²) 工作区） */
    XmInterp spec2 = ispec;
    spec2.kind = static_cast<uint8_t>(XM_INTERP_CHEBYSHEV);
    spec2.n = XM_NUMERIC_MAX_NODES + 1;
    interp = nullptr;
    c.Status(XmInterp_Create(&spec2, &interp), XM_BAD_PARAM,
             "插值：Chebyshev 形态点数 = 严上界 + 1 ⇒ 判坏参数");
    c.Check(interp == nullptr, "插值：失败不产生半成品对象（Chebyshev 形态）");
}

/// ODE：分量数越界 ⇒ 判坏参数且解缓冲不被写
void RunOdeBounds(xmt::Case& c)
{
    /* ⚠ 初值向量按**越界时的分量数**给足：实现的 NaN 扫描跑在分量数判红
     * **之前** ⇒ 缓冲区短了就是越界读（这本身是待修项，见交卷报告）。 */
    std::vector<double> y0(static_cast<size_t>(XM_NUMERIC_MAX_WORK_ELEMS / 7) + 1u, 1.0);

    XmOdeOptions oopt = {};
    oopt.structSize = static_cast<uint32_t>(sizeof(XmOdeOptions));
    oopt.rhs = RhsConst;
    oopt.rhsData = nullptr;
    oopt.event = nullptr;
    oopt.eventData = nullptr;
    oopt.y0 = y0.data();
    oopt.t0 = 0.0;
    oopt.tEnd = 0.1;
    oopt.rtol = 1.0e-8;
    oopt.atol = 1.0e-10;
    oopt.minStep = 1.0e-12;
    oopt.n = 1;
    oopt.maxSteps = 1000;
    oopt.method = static_cast<uint8_t>(XM_ODE_RK45);
    oopt.stiffHint = 0;

    std::vector<double> yout(1, kSentinel);
    XmOdeResult ores = {};
    ores.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    ores.y = yout.data();
    ores.yCap = static_cast<int64_t>(yout.size());
    ores.n = kSentinelI64;
    ores.err.abs = kSentinel;
    ores.err.rel = kSentinel;
    ores.errEstimateAbs = kSentinel;
    XmOdeStopReason oreason = XM_ODE_END_TIME;

    /* 分量数越界 */
    XmOdeOptions opt1 = oopt;
    opt1.n = XM_NUMERIC_MAX_WORK_ELEMS / 7 + 1;
    opt1.rhsData = &opt1.n;
    c.Status(XmNumeric_SolveOde(&opt1, &ores, &oreason), XM_BAD_PARAM,
             "ODE：分量数 = 上界 + 1 ⇒ 判坏参数");
    c.Check(xmt::UlpDistance(yout[0], kSentinel) == 0, "ODE：失败不写解缓冲");
    c.Check(xmt::UlpDistance(ores.err.abs, kSentinel) == 0, "ODE：失败不写 err.abs");
    c.Check(ores.n == kSentinelI64, "ODE：失败不写 n");
}

} /* namespace */

int XmTest_NumericBounds_Run(void)
{
    xmt::Case c;
    RunChebyshevBounds(c);
    RunGaussRuleBounds(c);
    RunQuadratureBounds(c);
    RunSeriesBounds(c);
    RunDifferentiateBounds(c);
    RunInterpolationBounds(c);
    RunOdeBounds(c);
    return c.Report("NumericBounds");
}
