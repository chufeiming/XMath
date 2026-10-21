/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumericDifferentiate.cpp
 *  模块:   tests/Unit/Numeric（L6 数值方法层） / differentiate
 *  职责:   数值微分三后端的精度、可判定性升级与负路径断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **复步长的参照路径必须传播虚部**：被测回调拿到的是复数入参，测试侧
 *      用「实部传播」算出虚部（对 f(x)=x²：Im = 2·xr·xi）⇒ 若测试侧用
 *      `Im = f(x+h)−f(x)` 的相消方式，复步长「无相消」的优势就被测试本身
 *      抹掉了 ⇒ 断言会失去意义。
 *
 *      **三后端的精度量级不同，容差必须分别给**：复步长 ~u、Richardson ~1e-10、
 *      Chebyshev 拟合 ~1e-10 ⇒ 拿同一个容差套三者会让断言名不副实。
 *
 *      **可判定性的升级必须被断言**：给了 |f''| 界 ⇒ `cert = XM_CERT_BOUNDED`
 *      （真上界）；没给 ⇒ `XM_CERT_UNVERIFIED`（只有估计）⇒ 二者不可混同。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric/Differentiate.h
 *  导出:   XmTest_NumericDifferentiate_Run
 *  不变量: 失败路径不写 result
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O607：L6 数值方法层单元测试）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Differentiate.h"

#include <cmath>
#include <cstdint>
#include <limits>

namespace {

/// 哨兵值：验证「失败路径不写出参」（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// 复值求值：f(z) = z²（虚部按复数乘法传播，不做实部相减）
XmStatus EvalComplexSquare(const double* xr, const double* xi, int64_t n, double* fr, double* fi,
                            void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fr[i] = (xr[i] * xr[i]) - (xi[i] * xi[i]);
        fi[i] = 2.0 * xr[i] * xi[i];
    }
    return XM_OK;
}

/// 实值求值：f(x) = x²
XmStatus EvalSquare(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = x[i] * x[i];
    }
    return XM_OK;
}

/// 实值求值：f(x) = sin(x)
XmStatus EvalSin(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::sin(x[i]);
    }
    return XM_OK;
}

/// 实值求值：f(x) = exp(x)
XmStatus EvalExp(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::exp(x[i]);
    }
    return XM_OK;
}

/// 回调失败 ⇒ 库须原样传播
XmStatus EvalFail(const double* x, int64_t n, double* fx, void* userData)
{
    (void)x;
    (void)n;
    (void)fx;
    (void)userData;
    return XM_BAD_PARAM;
}

/// 造一份微分选项
void MakeOpts(XmDiffOptions* opt, uint8_t method, const double* x, int64_t n)
{
    opt->structSize = static_cast<uint32_t>(sizeof(XmDiffOptions));
    opt->h = 0.0;
    opt->fddBound = 0.0;
    opt->fdddBound = 0.0;
    opt->x = x;
    opt->levels = 0;
    opt->chebNodes = 0;
    opt->n = n;
    opt->method = method;
    opt->analytic = 1;
    for (int32_t i = 0; i < 6; ++i) {
        opt->reserved[i] = 0;
    }
}

/// 复步长：单次求值取虚部
void RunComplexStep(xmt::Case& c)
{
    const double xs[3] = {3.0, -2.0, 0.5};
    XmDiffOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_DIFF_COMPLEX_STEP), xs, 3);
    double deriv[3] = {kSentinel, kSentinel, kSentinel};
    XmDiffResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    res.deriv = deriv;
    res.derivCap = 3;
    res.n = 3;
    c.Status(XmNumeric_DerivativeC(&opt, &EvalComplexSquare, nullptr, &res), XM_OK,
             "复步长求导成功");
    c.Near("d(x²)/dx at 3", deriv[0], 6.0, 1.0e-14,
           "复步长无相消：导数的相对误差 ~u（虚部直接含一阶导）");
    c.Near("d(x²)/dx at −2", deriv[1], -4.0, 1.0e-14, "同上");
    c.Near("d(x²)/dx at 0.5", deriv[2], 1.0, 1.0e-14, "同上");
    c.Check(res.err.abs >= 0.0 && Xm_IsFinite(res.err.abs), "误差上界是有限非负值");
    c.Check(res.errEstimateAbs >= 0.0, "截断估计非负");

    /* 给了 |f''| 界 ⇒ 真上界 ⇒ cert 升级为 BOUNDED */
    XmDiffOptions bounded = opt;
    bounded.fddBound = 2.0;  /* |f''| = 2 */
    c.Status(XmNumeric_DerivativeC(&bounded, &EvalComplexSquare, nullptr, &res), XM_OK,
             "给了 |f''| 界的复步长成功");
    c.Check(res.cert == XM_CERT_BOUNDED, "给了对应导数界 ⇒ cert 升级为 BOUNDED");
    c.Check(res.err.abs > 0.0, "BOUNDED 时误差上界为正（真上界）");

    /* 未声明解析性 ⇒ 拒绝（不静默换后端） */
    XmDiffOptions nonAnalytic = opt;
    nonAnalytic.analytic = 0;
    c.Status(XmNumeric_DerivativeC(&nonAnalytic, &EvalComplexSquare, nullptr, &res),
             XM_UNSUPPORTED, "未声明解析性 ⇒ 复步长判不支持");
}

/// Richardson 外推
void RunRichardson(xmt::Case& c)
{
    const double xs[2] = {0.5, 1.0};
    XmDiffOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_DIFF_RICHARDSON), xs, 2);
    opt.levels = 4;
    double deriv[2] = {kSentinel, kSentinel};
    XmDiffResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    res.deriv = deriv;
    res.derivCap = 2;
    res.n = 2;
    c.Status(XmNumeric_Derivative(&opt, &EvalSin, nullptr, &res), XM_OK, "Richardson 求导成功");
    c.Near("d(sin)/dx at 0.5", deriv[0], std::cos(0.5), 1.0e-10,
           "4 级 Richardson 的前向差商截断 ~h^5；默认步长 ~6.06e-6·|x| ⇒ 实测残差 ~1e-11");
    c.Near("d(sin)/dx at 1.0", deriv[1], std::cos(1.0), 1.0e-10, "同上");
    c.Check(res.cert == XM_CERT_UNVERIFIED, "外推后无更高阶导数界 ⇒ cert 为 UNVERIFIED");

    /* 多项式的差商：Richardson 收敛到机器精度（截断是 h 的幂次 ⇒ 外推消掉） */
    const double qx[2] = {1.0, 2.0};
    XmDiffOptions poly = {};
    MakeOpts(&poly, static_cast<uint8_t>(XM_DIFF_RICHARDSON), qx, 2);
    poly.levels = 4;
    double pderiv[2] = {kSentinel, kSentinel};
    XmDiffResult pres = {};
    pres.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    pres.deriv = pderiv;
    pres.derivCap = 2;
    pres.n = 2;
    c.Status(XmNumeric_Derivative(&poly, &EvalSquare, nullptr, &pres), XM_OK,
             "Richardson 求多项式导数成功");
    c.Near("d(x²)/dx at 1", pderiv[0], 2.0, 1.0e-9,
           "多项式的差商截断是 h 的多项式 ⇒ Richardson 可消到高阶；残差受舍入支配");
    c.Near("d(x²)/dx at 2", pderiv[1], 4.0, 1.0e-9, "同上");

    /* 未外推（levels = 1）+ 给了 |f''| 界 ⇒ 真上界 */
    XmDiffOptions single = opt;
    single.levels = 1;
    single.fddBound = 1.0;
    c.Status(XmNumeric_Derivative(&single, &EvalSin, nullptr, &res), XM_OK,
             "未外推的差商 + |f''| 界成功");
    c.Check(res.cert == XM_CERT_BOUNDED, "未外推差商 + |f''| 界 ⇒ cert 为 BOUNDED");
    c.Check(res.err.abs > 0.0, "BOUNDED 时误差上界为正");
}

/// Chebyshev 拟合求导
void RunChebyshevFit(xmt::Case& c)
{
    const double xs[3] = {0.25, 0.5, 0.75};
    XmDiffOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_DIFF_CHEBYSHEV), xs, 3);
    opt.chebNodes = 32;
    double deriv[3] = {kSentinel, kSentinel, kSentinel};
    XmDiffResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    res.deriv = deriv;
    res.derivCap = 3;
    res.n = 3;
    c.Status(XmNumeric_Derivative(&opt, &EvalExp, nullptr, &res), XM_OK, "Chebyshev 拟合求导成功");
    c.Near("d(exp)/dx at 0.25", deriv[0], std::exp(0.25), 1.0e-9,
           "32 点谱逼近 exp：截断 ~ (e/2)^{32}/32! ≈ 1e-25；残差来自 MGS 与求和的舍入");
    c.Near("d(exp)/dx at 0.5", deriv[1], std::exp(0.5), 1.0e-9, "同上");
    c.Near("d(exp)/dx at 0.75", deriv[2], std::exp(0.75), 1.0e-9, "同上");
    c.Check(res.cert == XM_CERT_UNVERIFIED, "谱逼近误差不可认证 ⇒ cert 为 UNVERIFIED");
    c.Check(res.errEstimateAbs > 0.0, "谱尾指示为正（估计非上界）");
}

/// 负路径与后端不匹配
void RunNegPath(xmt::Case& c)
{
    const double xs[2] = {0.5, 1.0};
    XmDiffOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_DIFF_RICHARDSON), xs, 2);
    double deriv[2] = {kSentinel, kSentinel};
    XmDiffResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    res.deriv = deriv;
    res.derivCap = 2;
    res.n = 2;

    c.Status(XmNumeric_Derivative(nullptr, &EvalSin, nullptr, &res), XM_BAD_PARAM,
             "空选项判坏参数");
    c.Status(XmNumeric_Derivative(&opt, nullptr, nullptr, &res), XM_BAD_PARAM, "空回调判坏参数");
    c.Status(XmNumeric_Derivative(&opt, &EvalSin, nullptr, nullptr), XM_BAD_PARAM,
             "空 result 判坏参数");
    c.Check(deriv[0] == kSentinel, "失败不写 deriv");

    XmDiffOptions badSize = opt;
    badSize.structSize = 11U;
    c.Status(XmNumeric_Derivative(&badSize, &EvalSin, nullptr, &res), XM_BAD_PARAM,
             "structSize 不匹配判坏参数");

    XmDiffOptions badMethod = opt;
    badMethod.method = 55U;
    c.Status(XmNumeric_Derivative(&badMethod, &EvalSin, nullptr, &res), XM_BAD_PARAM,
             "未知后端判坏参数");

    XmDiffOptions badN = opt;
    badN.n = 0;
    c.Status(XmNumeric_Derivative(&badN, &EvalSin, nullptr, &res), XM_BAD_PARAM, "点数非正判坏参数");

    XmDiffOptions noX = opt;
    noX.x = nullptr;
    c.Status(XmNumeric_Derivative(&noX, &EvalSin, nullptr, &res), XM_BAD_PARAM, "空求导点判坏参数");

    /* 容量不足 ⇒ XM_OVERFLOW 并写需求数 */
    XmDiffResult small = res;
    small.derivCap = 1;
    small.n = 0;
    c.Status(XmNumeric_Derivative(&opt, &EvalSin, nullptr, &small), XM_OVERFLOW, "容量不足判溢出");
    c.Check(small.n == 2, "溢出时写入所需元素数");

    /* 后端与入口不匹配：明确拒绝，不静默换后端 */
    XmDiffOptions cs = opt;
    cs.method = static_cast<uint8_t>(XM_DIFF_COMPLEX_STEP);
    c.Status(XmNumeric_Derivative(&cs, &EvalSin, nullptr, &res), XM_UNSUPPORTED,
             "实值入口请求复步长 ⇒ 判不支持");
    c.Status(XmNumeric_DerivativeC(&opt, &EvalComplexSquare, nullptr, &res), XM_UNSUPPORTED,
             "复值入口请求非复步长后端 ⇒ 判不支持");

    /* 回调失败原样传播 */
    c.Status(XmNumeric_Derivative(&opt, &EvalFail, nullptr, &res), XM_BAD_PARAM,
             "回调失败原样传播");
}

} /* namespace */

int XmTest_NumericDifferentiate_Run(void)
{
    xmt::Case c;
    RunComplexStep(c);
    RunRichardson(c);
    RunChebyshevFit(c);
    RunNegPath(c);
    return c.Report("NumericDifferentiate");
}
