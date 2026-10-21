/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   NumericBench.cpp
 *  模块:   bench（基准 harness） / numeric（L6 数值方法基准）
 *  职责:   B-08…B-12 的黄金基准：求积 / 插值 / 求根 / ODE / 数值微分
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **只测已实现的腿**：18 篇 §2 的 B-08 写"求积三腿（GL / tanh-sinh /
 *      自适应）"，但 tanh-sinh 在本版**未实现**（`XM_QUAD_TANH_SINH` 返回
 *      `XM_UNSUPPORTED`）⇒ 该腿**不出读数**，只登记说明行。**不伪造**。
 *      同理，B-09 的 FMM 形态（`XM_INTERP_FMM`）返回 `XM_NOT_IMPLEMENTED` ⇒ 不测。
 *
 *      **ODE 必须按实际实现命名**：本层唯一实现的是 **RK45（显式 RK 5(4)，
 *      Dormand–Prince）**，18 篇 §2 的 B-11 写的是"DOP853 / LSODA / ARK"三格式
 *      ⇒ 本基准的套件名与说明行一律写 **rk45**，**不得**冒称 DOP853。
 *
 *      **被积函数用纯代数有理函数**（`1/(1+25x²)`）：① 不用 libm ⇒ 被测的
 *      是求积器本身而不是被积函数的三角函数开销；② 非多项式 ⇒ 自适应腿真的会
 *      分治（有工作量），多项式会让它一步收敛（测不到分治路径）。
 *
 *      **构造时间与求值时间分开测**：B-09 的判据含"构造时间"⇒ 构造
 *      （`XmInterp_Create`）单独成行；求值（`XmInterp_Eval`）单独成行。
 *
 *      **每次迭代的入参逐次微变**（区间端点 / 容差 / 时刻）：被测调用若入参
 *      完全固定，优化器可能把整次调用外提 ⇒ 读数失真。
 *------------------------------------------------------------------------------
 *  依赖:   bench/BenchHarness.h、bench/BenchSuites.h、XMath/Numeric 下的公共头（L6）
 *  导出:   xmbench::runNumericBench
 *  不变量: ① stdout 无输出；② 无文件作用域可变状态；③ 未实现的腿不出读数
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（B-08…B-12 黄金基准）
 *============================================================================*/

#include "XMath/Numeric/Differentiate.h"
#include "XMath/Numeric/Interpolation.h"
#include "XMath/Numeric/Ode.h"
#include "XMath/Numeric/Quadrature.h"
#include "XMath/Numeric/Root.h"

#include "BenchHarness.h"
#include "BenchSuites.h"

#include <cmath>
#include <cstdint>
#include <vector>

namespace xmbench {
namespace {

/// 被积函数：Runge 有理函数（纯代数、无 libm；非多项式 ⇒ 自适应腿有工作量）
XmStatus rungeIntegrand(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        const double t = x[i];
        fx[i] = 1.0 / (1.0 + (25.0 * t * t));
    }
    return XM_OK;
}

/// 求根的被调函数：x³ − 2x − 5（经典不可约例子，区间 [2,3] 内有唯一根）
XmStatus cubicRoot(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        const double t = x[i];
        fx[i] = (t * t * t) - (2.0 * t) - 5.0;
    }
    return XM_OK;
}

/// ODE 的右端项：二阶线性振子 y'' = −y（状态 [y, y']）
XmStatus oscillatorRhs(double t, const double* y, double* dy, void* userData)
{
    (void)t;
    (void)userData;
    dy[0] = y[1];
    dy[1] = -y[0];
    return XM_OK;
}

/// 复值求值回调：f(x) = x³ 的 f(x + i·h)（用复数乘法传播虚部，不做相减）
XmStatus cubicComplex(const double* xr, const double* xi, int64_t n, double* fr, double* fi,
                      void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        const double x = xr[i];
        const double h = xi[i];
        fr[i] = (x * x * x) - (3.0 * x * h * h);
        fi[i] = (3.0 * x * x * h) - (h * h * h);
    }
    return XM_OK;
}

/// 实值求值回调：f(x) = x³
XmStatus cubicReal(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        const double t = x[i];
        fx[i] = t * t * t;
    }
    return XM_OK;
}

// ── B-08 求积三腿 ───────────────────────────────────────────────────────────

/// 一条求积腿的测量：返回 (耗时 ns, 求值点数)
struct QuadReading {
    double ns;
    int64_t evals;
};

QuadReading measureQuad(uint8_t rule, int64_t order, double* bShift)
{
    XmQuadOptions opt = {};
    XmNumeric_QuadOptsInit(&opt);
    opt.a = 0.0;
    opt.b = 1.0;
    opt.absTol = 1.0e-12;
    opt.relTol = 1.0e-12;
    opt.rule = rule;
    opt.order = order;
    opt.maxSubdiv = 20;
    opt.maxEvals = 100000;

    XmQuadResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));

    Sink sink;
    int64_t bad = 0;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            opt.b = 1.0 + (*bShift * static_cast<double>(i));
            const XmStatus st = XmNumeric_Integrate(&opt, rungeIntegrand, nullptr, &res);
            if (st != XM_OK) {
                ++bad;
            }
            sink.add(res.value);
        }
    };
    const double ns = bestPerOpNs(fn);
    QuadReading out;
    out.ns = ns;
    out.evals = res.evals;
    if (bad != 0) {
        out.ns = 0.0;
        out.evals = -1;
    }
    return out;
}

void benchB08(Report& rep)
{
    /* ① 固定高阶 Gauss–Legendre */
    {
        double shift = 1.0e-9;
        const QuadReading r = measureQuad(static_cast<uint8_t>(XM_QUAD_GL_FIXED), 32, &shift);
        if (r.evals >= 0) {
            rep.addTime("B-08", "gl_fixed32", r.ns);
            rep.addMetric("B-08", "gl_fixed32_evals", static_cast<double>(r.evals), "count");
        } else {
            rep.addNote("B-08 gl_fixed32：调用失败 ⇒ 未出读数");
        }
    }

    /* ② 全局自适应（嵌套 Gauss 对 + 最大误差优先分治） */
    {
        double shift = 1.0e-9;
        const QuadReading r = measureQuad(static_cast<uint8_t>(XM_QUAD_ADAPTIVE), 0, &shift);
        if (r.evals >= 0) {
            rep.addTime("B-08", "adaptive", r.ns);
            rep.addMetric("B-08", "adaptive_evals", static_cast<double>(r.evals), "count");
        } else {
            rep.addNote("B-08 adaptive：调用失败 ⇒ 未出读数");
        }
    }

    /* ③ Clenshaw–Curtis（插值型求积） */
    {
        double shift = 1.0e-9;
        const QuadReading r = measureQuad(static_cast<uint8_t>(XM_QUAD_CLENSHAW), 0, &shift);
        if (r.evals >= 0) {
            rep.addTime("B-08", "clenshaw_curtis", r.ns);
            rep.addMetric("B-08", "clenshaw_curtis_evals", static_cast<double>(r.evals), "count");
        } else {
            rep.addNote("B-08 clenshaw_curtis：调用失败 ⇒ 未出读数");
        }
    }

    /* ④ tanh-sinh：本版未实现 ⇒ 只登记，不出读数（不伪造） */
    {
        XmQuadOptions opt = {};
        XmNumeric_QuadOptsInit(&opt);
        opt.a = 0.0;
        opt.b = 1.0;
        opt.rule = static_cast<uint8_t>(XM_QUAD_TANH_SINH);
        XmQuadResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
        const XmStatus st = XmNumeric_Integrate(&opt, rungeIntegrand, nullptr, &res);
        if ((st == XM_UNSUPPORTED) || (st == XM_NOT_IMPLEMENTED)) {
            rep.addNote("B-08 tanh_sinh：**本版未实现**（XM_QUAD_TANH_SINH 返回 " +
                        std::string(XmStatus_Text(st)) +
                        "）⇒ 未出读数（18 篇 §2 的第三腿待补）");
        } else {
            rep.addNote(failNote("B-08", "tanh_sinh", "调用未按契约返回未实现码", st));
        }
    }
}

// ── B-09 插值三形态 ─────────────────────────────────────────────────────────

/// 插值用的节点与数据（n 个节点，f(x) = 1/(1+25x²)）
void buildInterpData(int64_t n, std::vector<double>& xs, std::vector<double>& ys)
{
    xs.resize(static_cast<size_t>(n));
    ys.resize(static_cast<size_t>(n));
    for (int64_t i = 0; i < n; ++i) {
        const double t = static_cast<double>(i) / static_cast<double>(n - 1);
        xs[static_cast<size_t>(i)] = t;
        ys[static_cast<size_t>(i)] = 1.0 / (1.0 + (25.0 * t * t));
    }
}

/// 一个形态的构造 + 求值测量
struct InterpReading {
    double constructNs;
    double evalNs;
    bool ok;
};

InterpReading measureInterp(uint8_t kind, const std::vector<double>& xs, const std::vector<double>& ys)
{
    InterpReading out;
    out.constructNs = 0.0;
    out.evalNs = 0.0;
    out.ok = false;

    /* ① 构造（含释放）：调用方的完整生命周期成本 */
    Sink sink;
    int64_t bad = 0;
    auto ctor = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            XmInterp spec = {};
            spec.structSize = static_cast<uint32_t>(sizeof(XmInterp));
            spec.kind = kind;
            spec.n = static_cast<int64_t>(xs.size());
            spec.x = xs.data();
            spec.y = ys.data();
            spec.coeffs = nullptr;
            spec.coeffsCap = 0;
            XmInterp* obj = nullptr;
            const XmStatus st = XmInterp_Create(&spec, &obj);
            if (st != XM_OK) {
                ++bad;
                continue;
            }
            XmInterp_Destroy(obj);
            sink.add(1.0);
        }
    };
    const double ctorNs = bestPerOpNs(ctor);
    if (bad != 0) {
        return out;
    }

    /* ② 求值：对象常驻，只测求值路径 */
    XmInterp spec = {};
    spec.structSize = static_cast<uint32_t>(sizeof(XmInterp));
    spec.kind = kind;
    spec.n = static_cast<int64_t>(xs.size());
    spec.x = xs.data();
    spec.y = ys.data();
    spec.coeffs = nullptr;
    spec.coeffsCap = 0;
    XmInterp* obj = nullptr;
    if (XmInterp_Create(&spec, &obj) != XM_OK) {
        return out;
    }
    int64_t evalBad = 0;
    auto eval = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            const double q = 0.05 + (0.9 * (static_cast<double>(i % 997) / 997.0));
            XmInterpResult r = {};
            r.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
            const XmStatus st = XmInterp_Eval(obj, q, &r);
            if (st != XM_OK) {
                ++evalBad;
            }
            sink.add(r.value);
        }
    };
    const double evalNs = bestPerOpNs(eval);
    XmInterp_Destroy(obj);
    if (evalBad != 0) {
        return out;
    }

    out.constructNs = ctorNs;
    out.evalNs = evalNs;
    out.ok = true;
    return out;
}

void benchB09(Report& rep)
{
    std::vector<double> xs;
    std::vector<double> ys;
    buildInterpData(64, xs, ys);

    struct Kind {
        uint8_t id;
        const char* name;
    };
    const Kind kinds[] = {
        {static_cast<uint8_t>(XM_INTERP_PCHIP), "pchip"},
        {static_cast<uint8_t>(XM_INTERP_CHEBYSHEV), "chebyshev"},
        {static_cast<uint8_t>(XM_INTERP_CUBIC), "cubic_spline"},
    };

    for (const Kind& k : kinds) {
        const InterpReading r = measureInterp(k.id, xs, ys);
        if (!r.ok) {
            rep.addNote(std::string("B-09 ") + k.name + "：构造或求值失败 ⇒ 未出读数");
            continue;
        }
        rep.addTime("B-09", (std::string(k.name) + "_construct").c_str(), r.constructNs);
        rep.addTime("B-09", (std::string(k.name) + "_eval").c_str(), r.evalNs);
    }

    /* FMM（de Boor）：本版未实现 ⇒ 只登记，不出读数 */
    {
        XmInterp spec = {};
        spec.structSize = static_cast<uint32_t>(sizeof(XmInterp));
        spec.kind = static_cast<uint8_t>(XM_INTERP_FMM);
        spec.n = static_cast<int64_t>(xs.size());
        spec.x = xs.data();
        spec.y = ys.data();
        spec.coeffs = nullptr;
        spec.coeffsCap = 0;
        XmInterp* obj = nullptr;
        const XmStatus st = XmInterp_Create(&spec, &obj);
        if (st == XM_NOT_IMPLEMENTED) {
            rep.addNote("B-09 fmm：**本版未实现**（XM_INTERP_FMM 返回 XM_NOT_IMPLEMENTED）"
                        "⇒ 未出读数（18 篇 §2 的第三形态待补）");
        } else {
            rep.addNote("B-09 fmm：返回非 XM_NOT_IMPLEMENTED（口径待统一）");
            XmInterp_Destroy(obj);
        }
    }
}

// ── B-10 求根（Brent） ──────────────────────────────────────────────────────

void benchB10(Report& rep)
{
    XmRootOptions opt = {};
    opt.structSize = static_cast<uint32_t>(sizeof(XmRootOptions));
    opt.a = 2.0;
    opt.b = 3.0;
    opt.tol = 1.0e-12;
    opt.maxIter = 100;

    XmRootResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmRootResult));
    XmRootStopReason reason = XM_ROOT_BRACKET_ZERO;

    Sink sink;
    int64_t bad = 0;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            opt.tol = 1.0e-12 * (1.0 + (1.0e-9 * static_cast<double>(i)));
            const XmStatus st = XmNumeric_RootBrent(&opt, cubicRoot, nullptr, &res, &reason);
            if (st != XM_OK) {
                ++bad;
            }
            sink.add(res.root);
        }
    };
    const double ns = bestPerOpNs(fn);
    if (bad == 0) {
        rep.addTime("B-10", "brent_root", ns);
        rep.addMetric("B-10", "brent_iterations", static_cast<double>(res.iterations), "count");
        rep.addMetric("B-10", "brent_bracket_width", res.bracketWidth, "count");
    } else {
        rep.addNote("B-10 brent_root：调用失败 ⇒ 未出读数");
    }
}

// ── B-11 ODE（RK45） ────────────────────────────────────────────────────────

void benchB11(Report& rep)
{
    const int64_t n = 2;
    double y0[2] = {1.0, 0.0};
    double ybuf[2] = {0.0, 0.0};

    XmOdeOptions opt = {};
    opt.structSize = static_cast<uint32_t>(sizeof(XmOdeOptions));
    opt.rhs = oscillatorRhs;
    opt.rhsData = nullptr;
    opt.event = nullptr;
    opt.eventData = nullptr;
    opt.y0 = y0;
    opt.t0 = 0.0;
    opt.tEnd = 10.0;
    opt.rtol = 1.0e-8;
    opt.atol = 1.0e-8;
    opt.minStep = 1.0e-10;
    opt.n = n;
    opt.maxSteps = 100000;
    opt.method = static_cast<uint8_t>(XM_ODE_RK45);

    XmOdeResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    res.y = ybuf;
    res.yCap = n;
    res.n = n;

    Sink sink;
    int64_t bad = 0;
    double totalNs = 0.0;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            /* 初值微变（步数不变 ⇒ 工作量不变）：既防优化器外提整次求解，
             * 又不改变步数（否则 ns/step 的分母会漂）。 */
            y0[0] = 1.0 + (1.0e-9 * static_cast<double>(i));
            const XmStatus st = XmNumeric_SolveOde(&opt, &res, nullptr);
            if (st != XM_OK) {
                ++bad;
            }
            sink.add(res.y[0]);
            XmNumeric_OdeResultFree(&res);
        }
    };
    totalNs = bestPerOpNs(fn);
    if ((bad == 0) && (res.steps > 0)) {
        const double perStep = totalNs / static_cast<double>(res.steps);
        rep.addTime("B-11", "rk45_per_step", perStep);
        rep.addMetric("B-11", "rk45_total_ns", totalNs, "ns");
        rep.addMetric("B-11", "rk45_steps", static_cast<double>(res.steps), "count");
        rep.addMetric("B-11", "rk45_rhs_per_step",
                      static_cast<double>(res.rhsEvals) / static_cast<double>(res.steps), "count");
    } else {
        rep.addNote("B-11 rk45：调用失败或步数为 0 ⇒ 未出读数");
    }
}

// ── B-12 数值微分三后端 ─────────────────────────────────────────────────────

void benchB12(Report& rep)
{
    const double xpoint[1] = {1.3};

    /* ① 复步长（必须走 XmNumeric_DerivativeC：实值入口对复步长返回 XM_UNSUPPORTED） */
    {
        XmDiffOptions opt = {};
        opt.structSize = static_cast<uint32_t>(sizeof(XmDiffOptions));
        opt.h = 1.0e-20;
        opt.fddBound = 0.0;
        opt.fdddBound = 0.0;
        opt.x = xpoint;
        opt.levels = 0;
        opt.chebNodes = 0;
        opt.n = 1;
        opt.method = static_cast<uint8_t>(XM_DIFF_COMPLEX_STEP);
        opt.analytic = 1;

        double deriv[1] = {0.0};
        XmDiffResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
        res.deriv = deriv;
        res.derivCap = 1;
        res.n = 1;

        Sink sink;
        int64_t bad = 0;
        auto fn = [&](int64_t iters) {
            for (int64_t i = 0; i < iters; ++i) {
                opt.h = 1.0e-20 * (1.0 + (1.0e-6 * static_cast<double>(i % 1000)));
                const XmStatus st = XmNumeric_DerivativeC(&opt, cubicComplex, nullptr, &res);
                if (st != XM_OK) {
                    ++bad;
                }
                sink.add(deriv[0]);
            }
        };
        const double ns = bestPerOpNs(fn);
        if (bad == 0) {
            rep.addTime("B-12", "complex_step", ns);
        } else {
            rep.addNote("B-12 complex_step：调用失败 ⇒ 未出读数");
        }
    }

    /* ② Richardson 外推 */
    {
        XmDiffOptions opt = {};
        opt.structSize = static_cast<uint32_t>(sizeof(XmDiffOptions));
        opt.h = 0.0;
        opt.fddBound = 0.0;
        opt.fdddBound = 0.0;
        opt.x = xpoint;
        opt.levels = 4;
        opt.chebNodes = 0;
        opt.n = 1;
        opt.method = static_cast<uint8_t>(XM_DIFF_RICHARDSON);
        opt.analytic = 1;

        double deriv[1] = {0.0};
        XmDiffResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
        res.deriv = deriv;
        res.derivCap = 1;
        res.n = 1;

        Sink sink;
        int64_t bad = 0;
        auto fn = [&](int64_t iters) {
            for (int64_t i = 0; i < iters; ++i) {
                opt.levels = 4 + static_cast<int32_t>(i % 3);
                const XmStatus st = XmNumeric_Derivative(&opt, cubicReal, nullptr, &res);
                if (st != XM_OK) {
                    ++bad;
                }
                sink.add(deriv[0]);
            }
        };
        const double ns = bestPerOpNs(fn);
        if (bad == 0) {
            rep.addTime("B-12", "richardson", ns);
        } else {
            rep.addNote("B-12 richardson：调用失败 ⇒ 未出读数");
        }
    }

    /* ③ Chebyshev 拟合求导 */
    {
        XmDiffOptions opt = {};
        opt.structSize = static_cast<uint32_t>(sizeof(XmDiffOptions));
        opt.h = 0.0;
        opt.fddBound = 0.0;
        opt.fdddBound = 0.0;
        opt.x = xpoint;
        opt.levels = 0;
        opt.chebNodes = 32;
        opt.n = 1;
        opt.method = static_cast<uint8_t>(XM_DIFF_CHEBYSHEV);
        opt.analytic = 1;

        double deriv[1] = {0.0};
        XmDiffResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
        res.deriv = deriv;
        res.derivCap = 1;
        res.n = 1;

        Sink sink;
        int64_t bad = 0;
        auto fn = [&](int64_t iters) {
            for (int64_t i = 0; i < iters; ++i) {
                opt.chebNodes = 32 + static_cast<int32_t>(i % 3);
                const XmStatus st = XmNumeric_Derivative(&opt, cubicReal, nullptr, &res);
                if (st != XM_OK) {
                    ++bad;
                }
                sink.add(deriv[0]);
            }
        };
        const double ns = bestPerOpNs(fn);
        if (bad == 0) {
            rep.addTime("B-12", "chebyshev_fit", ns);
        } else {
            rep.addNote("B-12 chebyshev_fit：调用失败 ⇒ 未出读数");
        }
    }
}

}  // namespace

void runNumericBench(Report& rep)
{
    benchB08(rep);
    benchB09(rep);
    benchB10(rep);
    benchB11(rep);
    benchB12(rep);
}

}  // namespace xmbench
