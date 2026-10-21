/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumericRoot.cpp
 *  模块:   tests/Unit/Numeric（L6 数值方法层） / root
 *  职责:   Brent 求根的维持区间不变量、真上界、停止原因与负路径断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本族是全层唯一能给出「真上界」的路径**：维持区间不变量 ⇒ 根必在
 *      [b,c] 内 ⇒ `err.abs = bracketWidth/2` 是**可证**的上界 ⇒ 断言直接用
 *      「实际根误差 ≤ err.abs」这一最强形式（而不是"误差大概很小"）。
 *
 *      **停止原因的结论强度不同，必须区分断言**：端点求值恰为 0（找到根）与
 *      维持区间收敛（容差内近似）是两回事；无变号（XM_DOMAIN）、迭代耗尽、
 *      浮点下限各有各的诊断出参。
 *
 *      **残差不是位置误差**：断言里不用 `residual` 代替位置界（10 篇 §4.5）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric/Root.h
 *  导出:   XmTest_NumericRoot_Run
 *  不变量: 失败路径不写 result（但写停止原因）
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O607：L6 数值方法层单元测试）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Root.h"

#include <cmath>
#include <cstdint>
#include <limits>

namespace {

/// 哨兵值：验证「失败路径不写出参」（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// f(x) = x² − 2
XmStatus EvalQuadratic(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = (x[i] * x[i]) - 2.0;
    }
    return XM_OK;
}

/// f(x) = x − 1（端点恰为根）
XmStatus EvalLinear(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = x[i] - 1.0;
    }
    return XM_OK;
}

/// f(x) = x² + 1（区间内无变号）
XmStatus EvalNoSignChange(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = (x[i] * x[i]) + 1.0;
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

/// 造一份求根选项
void MakeOpts(XmRootOptions* opt, double a, double b, double tol, int64_t maxIter)
{
    opt->structSize = static_cast<uint32_t>(sizeof(XmRootOptions));
    opt->a = a;
    opt->b = b;
    opt->tol = tol;
    opt->maxIter = maxIter;
    for (int32_t i = 0; i < 7; ++i) {
        opt->reserved[i] = 0;
    }
}

/// 正常路径：维持区间不变量 ⇒ 真上界
void RunBracketInvariant(xmt::Case& c)
{
    XmRootOptions opt = {};
    MakeOpts(&opt, 0.0, 2.0, 1.0e-14, 100);
    XmRootResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmRootResult));
    res.root = kSentinel;
    XmRootStopReason reason = XM_ROOT_MAX_ITER;
    c.Status(XmNumeric_RootBrent(&opt, &EvalQuadratic, nullptr, &res, &reason), XM_OK,
             "Brent 求根成功");
    const double exact = 1.41421356237309504880;
    c.Near("根 = √2", res.root, exact, 1.0e-13,
           "Brent 反插值 + 二分的混合；终止条件是维持区间宽度 ≤ tol = 1e-14");
    /* 真上界：根必在维持区间内 ⇒ 位置误差 ≤ bracketWidth/2 = err.abs */
    c.Check(res.cert == XM_CERT_BOUNDED, "求根成功时 cert 为 BOUNDED");
    c.Check(res.err.abs >= 0.0, "err.abs 非负");
    c.Check(std::fabs(res.root - exact) <= res.err.abs,
            "实际根误差落在真上界 err.abs 之内（维持区间不变量的直接后果）");
    c.Check(res.err.abs <= (res.bracketWidth / 2.0) + 1.0e-300, "err.abs ≤ 维持区间宽的一半");
    c.Check(reason == XM_ROOT_BRACKET_WIDTH, "停止原因为维持区间收敛");
    c.Check(res.reason == reason, "结果里的停止原因与诊断出参一致");
    c.Check(res.iterations >= 1 && res.iterations <= 100, "迭代次数在上限之内");
    c.Check(res.residual >= 0.0, "残差是非负诊断量");
}

/// 端点恰为根
void RunExactRoot(xmt::Case& c)
{
    XmRootOptions opt = {};
    MakeOpts(&opt, 1.0, 2.0, 1.0e-12, 100);
    XmRootResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmRootResult));
    XmRootStopReason reason = XM_ROOT_MAX_ITER;
    c.Status(XmNumeric_RootBrent(&opt, &EvalLinear, nullptr, &res, &reason), XM_OK,
             "端点为根时求根成功");
    c.Near("根 = 1", res.root, 1.0, 0.0, "端点求值恰为 0 ⇒ 直接返回该端点（精确）");
    c.Check(reason == XM_ROOT_BRACKET_ZERO, "停止原因为端点恰为根（与容差内近似区分）");
    c.Check(res.bracketWidth == 0.0, "端点为根时维持区间宽为 0");
}

/// 负路径
void RunNegPath(xmt::Case& c)
{
    XmRootOptions opt = {};
    MakeOpts(&opt, 0.0, 2.0, 1.0e-12, 100);
    XmRootResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmRootResult));
    res.root = kSentinel;
    XmRootStopReason reason = XM_ROOT_MAX_ITER;

    c.Status(XmNumeric_RootBrent(nullptr, &EvalQuadratic, nullptr, &res, &reason), XM_BAD_PARAM,
             "空选项判坏参数");
    c.Status(XmNumeric_RootBrent(&opt, nullptr, nullptr, &res, &reason), XM_BAD_PARAM,
             "空回调判坏参数");
    c.Status(XmNumeric_RootBrent(&opt, &EvalQuadratic, nullptr, nullptr, &reason), XM_BAD_PARAM,
             "空 result 判坏参数");
    c.Check(res.root == kSentinel, "失败不写 result.root");

    XmRootOptions badSize = opt;
    badSize.structSize = 7U;
    c.Status(XmNumeric_RootBrent(&badSize, &EvalQuadratic, nullptr, &res, &reason), XM_BAD_PARAM,
             "structSize 不匹配判坏参数");

    XmRootOptions nanOpt = opt;
    nanOpt.a = std::numeric_limits<double>::quiet_NaN();
    c.Status(XmNumeric_RootBrent(&nanOpt, &EvalQuadratic, nullptr, &res, &reason), XM_BAD_PARAM,
             "NaN 端点判坏参数");

    XmRootOptions badTol = opt;
    badTol.tol = 0.0;
    c.Status(XmNumeric_RootBrent(&badTol, &EvalQuadratic, nullptr, &res, &reason), XM_BAD_PARAM,
             "容差非正判坏参数");

    XmRootOptions badIter = opt;
    badIter.maxIter = 0;
    c.Status(XmNumeric_RootBrent(&badIter, &EvalQuadratic, nullptr, &res, &reason), XM_BAD_PARAM,
             "迭代上限非正判坏参数");

    /* 无变号 ⇒ XM_DOMAIN，且停止原因可观测 */
    reason = XM_ROOT_MAX_ITER;
    c.Status(XmNumeric_RootBrent(&opt, &EvalNoSignChange, nullptr, &res, &reason), XM_DOMAIN,
             "区间内无变号判定义域外");
    c.Check(reason == XM_ROOT_NO_BRACKET, "失败时停止原因仍可观测（无变号）");
    c.Check(res.root == kSentinel, "无变号失败不写 result");

    /* 端点次序错 ⇒ 判定义域外 */
    XmRootOptions rev = opt;
    rev.a = 2.0;
    rev.b = 0.0;
    c.Status(XmNumeric_RootBrent(&rev, &EvalQuadratic, nullptr, &res, &reason), XM_DOMAIN,
             "端点次序错判定义域外");

    /* 回调失败原样传播 */
    c.Status(XmNumeric_RootBrent(&opt, &EvalFail, nullptr, &res, &reason), XM_BAD_PARAM,
             "回调失败原样传播");

    /* 迭代耗尽 ⇒ XM_CONVERGENCE（停止原因在 MAX_ITER 与 FLOOR 之间） */
    XmRootOptions tight = opt;
    tight.tol = 1.0e-300;
    tight.maxIter = 2;
    reason = XM_ROOT_MAX_ITER;
    c.Status(XmNumeric_RootBrent(&tight, &EvalQuadratic, nullptr, &res, &reason), XM_CONVERGENCE,
             "迭代耗尽判未收敛");
    c.Check((reason == XM_ROOT_MAX_ITER) || (reason == XM_ROOT_FLOOR),
            "未收敛时停止原因可观测（迭代上限或浮点下限）");
}

} /* namespace */

int XmTest_NumericRoot_Run(void)
{
    xmt::Case c;
    RunBracketInvariant(c);
    RunExactRoot(c);
    RunNegPath(c);
    return c.Report("NumericRoot");
}
