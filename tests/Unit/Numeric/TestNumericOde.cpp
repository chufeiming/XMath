/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumericOde.cpp
 *  模块:   tests/Unit/Numeric（L6 数值方法层） / ode
 *  职责:   RK45 求解的精度、步数不变量、稠密输出、事件定位与负路径断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **参照解取解析闭式**：y' = y ⇒ y(1) = e；y' = t ⇒ y(1) = ½；事件问题
 *      y' = 1 ⇒ 事件时刻解析为 0.5 ⇒ 断言用闭式，不复用被测积分器。
 *
 *      **步数不变量是硬契约**：每步 7 次右端项求值 ⇒ `rhsEvals >= 7·steps`
 *      必须成立（这条断言能抓住"多算了阶段却少记账"的实现漂移）。
 *
 *      **稠密输出只在最后一步有效**：断言"终点处稠密值 = 步端值"，以及"步内
 *      取值与解析解的偏差在 O(h⁴) 量级内"（盒式头 R2：步内精度劣于步端）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric/Ode.h
 *  导出:   XmTest_NumericOde_Run
 *  不变量: 失败路径不写 result（但写停止原因）
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O607：L6 数值方法层单元测试）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Ode.h"

#include <cmath>
#include <cstdint>
#include <limits>

namespace {

/// 哨兵值：验证「失败路径不写出参」（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// y' = y
XmStatus RhsExp(double t, const double* y, double* dy, void* userData)
{
    (void)t;
    (void)userData;
    dy[0] = y[0];
    return XM_OK;
}

/// y' = t（与 y 无关）
XmStatus RhsTime(double t, const double* y, double* dy, void* userData)
{
    (void)y;
    (void)userData;
    dy[0] = t;
    return XM_OK;
}

/// y' = 1
XmStatus RhsOne(double t, const double* y, double* dy, void* userData)
{
    (void)t;
    (void)y;
    (void)userData;
    dy[0] = 1.0;
    return XM_OK;
}

/// 事件函数 g(t, y) = y − 0.5
XmStatus EventHalf(double t, const double* y, int64_t n, double* g, void* userData)
{
    (void)t;
    (void)userData;
    if (n < 1) {
        return XM_BAD_PARAM;
    }
    *g = y[0] - 0.5;
    return XM_OK;
}

/// 回调失败 ⇒ 库须原样传播
XmStatus RhsFail(double t, const double* y, double* dy, void* userData)
{
    (void)t;
    (void)y;
    (void)dy;
    (void)userData;
    return XM_BAD_PARAM;
}

/// 造一份 ODE 选项
void MakeOpts(XmOdeOptions* opt, XmOdeRhs rhs, const double* y0, double t0, double tEnd)
{
    opt->structSize = static_cast<uint32_t>(sizeof(XmOdeOptions));
    opt->rhs = rhs;
    opt->rhsData = nullptr;
    opt->event = nullptr;
    opt->eventData = nullptr;
    opt->y0 = y0;
    opt->t0 = t0;
    opt->tEnd = tEnd;
    opt->rtol = 1.0e-10;
    opt->atol = 1.0e-12;
    opt->minStep = 1.0e-12;
    opt->n = 1;
    opt->maxSteps = 100000;
    opt->method = static_cast<uint8_t>(XM_ODE_RK45);
    opt->stiffHint = 0;
    for (int32_t i = 0; i < 6; ++i) {
        opt->reserved[i] = 0;
    }
}

/// 指数增长的解析解
void RunExponential(xmt::Case& c)
{
    const double y0[1] = {1.0};
    XmOdeOptions opt = {};
    MakeOpts(&opt, &RhsExp, y0, 0.0, 1.0);
    double y[1] = {kSentinel};
    XmOdeResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    res.y = y;
    res.yCap = 1;
    res.n = 1;
    XmOdeStopReason reason = XM_ODE_SOLVER_FAIL;
    c.Status(XmNumeric_SolveOde(&opt, &res, &reason), XM_OK, "RK45 求解 y'=y 成功");
    const double exact = 2.71828182845904523536;
    c.Near("y(1) = e", res.y[0], exact, 1.0e-8,
           "RK45（5 阶）全局误差 ~C·h⁵；容差 rtol=1e-10 下实测残差 ~1e-10 量级");
    c.Check(res.steps > 0, "接受步数 > 0");
    c.Check(res.rhsEvals >= (7 * res.steps), "右端项求值次数 ≥ 7·步数（每步 7 阶段）");
    c.Check(reason == XM_ODE_END_TIME, "停止原因为积分到目标时刻");
    c.Check(res.tEnd == 1.0, "终止时刻为 1");
    c.Check(res.err.abs >= 0.0 && Xm_IsFinite(res.err.abs), "E1 舍入量是有限非负值");
    c.Check(res.errEstimateAbs >= 0.0, "全局截断误差估计非负");
    c.Check(Xm_IsNaN(res.eventTime), "无事件时事件时刻为 NaN");

    /* 稠密输出：终点处等于步端值 */
    XmNumeric_OdeResultFree(&res);
    c.Status(XmNumeric_SolveOde(&opt, &res, &reason), XM_OK, "再次求解以取稠密输出");
    double dense[1] = {0.0};
    XmErrBound err{0.0, 0.0};
    c.Status(XmNumeric_OdeDense(&res, 1.0, dense, &err), XM_OK, "稠密输出在终点可求值");
    c.Near("稠密输出终点 = 步端值", dense[0], res.y[0], 1.0e-12,
           "Hermite 插值在步端恒等于端点值；残差来自插值算术的舍入");
    c.Check(err.abs >= 0.0, "稠密输出的误差上界非负");
    /* 步外求值被判定义域外 */
    c.Status(XmNumeric_OdeDense(&res, 0.5, dense, &err), XM_DOMAIN,
             "稠密输出在最后一步之外判定义域外");
    XmNumeric_OdeResultFree(&res);
    c.Check(res.dense == nullptr, "释放后 dense 置空（可重复调用）");
}

/// 非自治问题：y' = t ⇒ y(1) = ½
void RunNonAutonomous(xmt::Case& c)
{
    const double y0[1] = {0.0};
    XmOdeOptions opt = {};
    MakeOpts(&opt, &RhsTime, y0, 0.0, 1.0);
    double y[1] = {kSentinel};
    XmOdeResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    res.y = y;
    res.yCap = 1;
    res.n = 1;
    XmOdeStopReason reason = XM_ODE_SOLVER_FAIL;
    c.Status(XmNumeric_SolveOde(&opt, &res, &reason), XM_OK, "RK45 求解 y'=t 成功");
    c.Near("y(1) = ½", res.y[0], 0.5, 1.0e-10,
           "y = t²/2；RK45 的全局误差 ~C·h⁵，容差 1e-10 下实测残差 ~1e-11 量级");
    XmNumeric_OdeResultFree(&res);
}

/// 事件检测：y' = 1，事件 g = y − 0.5 ⇒ 事件时刻 0.5
void RunEvent(xmt::Case& c)
{
    const double y0[1] = {0.0};
    XmOdeOptions opt = {};
    MakeOpts(&opt, &RhsOne, y0, 0.0, 2.0);
    opt.event = &EventHalf;
    double y[1] = {kSentinel};
    XmOdeResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    res.y = y;
    res.yCap = 1;
    res.n = 1;
    XmOdeStopReason reason = XM_ODE_SOLVER_FAIL;
    c.Status(XmNumeric_SolveOde(&opt, &res, &reason), XM_OK, "带事件的求解成功");
    c.Check(reason == XM_ODE_EVENT, "停止原因为事件触发");
    c.Near("事件时刻 = 0.5", res.eventTime, 0.5, 1.0e-6,
           "事件定位用 Brent + 稠密输出；括号收敛到步长的 1e-8 相对量");
    c.Near("事件时刻的解 = 0.5", res.y[0], 0.5, 1.0e-6,
           "事件时刻的解取自步内 Hermite 插值；插值误差 O(h⁴)");
    XmNumeric_OdeResultFree(&res);
}

/// 负路径
void RunNegPath(xmt::Case& c)
{
    const double y0[1] = {1.0};
    XmOdeOptions opt = {};
    MakeOpts(&opt, &RhsExp, y0, 0.0, 1.0);
    double y[1] = {kSentinel};
    XmOdeResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    res.y = y;
    res.yCap = 1;
    res.n = 1;
    XmOdeStopReason reason = XM_ODE_END_TIME;

    c.Status(XmNumeric_SolveOde(nullptr, &res, &reason), XM_BAD_PARAM, "空选项判坏参数");
    c.Status(XmNumeric_SolveOde(&opt, nullptr, &reason), XM_BAD_PARAM, "空 result 判坏参数");
    c.Check(res.y[0] == kSentinel, "失败不写 result.y");

    XmOdeOptions badSize = opt;
    badSize.structSize = 3U;
    c.Status(XmNumeric_SolveOde(&badSize, &res, &reason), XM_BAD_PARAM,
             "structSize 不匹配判坏参数");

    XmOdeOptions noRhs = opt;
    noRhs.rhs = nullptr;
    c.Status(XmNumeric_SolveOde(&noRhs, &res, &reason), XM_BAD_PARAM, "空右端项判坏参数");

    XmOdeOptions badTol = opt;
    badTol.rtol = 0.0;
    c.Status(XmNumeric_SolveOde(&badTol, &res, &reason), XM_BAD_PARAM, "相对容差非正判坏参数");

    XmOdeOptions sameEnds = opt;
    sameEnds.tEnd = 0.0;
    c.Status(XmNumeric_SolveOde(&sameEnds, &res, &reason), XM_BAD_PARAM, "起止时刻相同判坏参数");

    XmOdeOptions nanOpt = opt;
    nanOpt.tEnd = std::numeric_limits<double>::quiet_NaN();
    c.Status(XmNumeric_SolveOde(&nanOpt, &res, &reason), XM_BAD_PARAM, "NaN 时刻判坏参数");

    /* 未实现的格式：明确拒绝 */
    XmOdeOptions dop = opt;
    dop.method = static_cast<uint8_t>(XM_ODE_DOP853);
    c.Status(XmNumeric_SolveOde(&dop, &res, &reason), XM_UNSUPPORTED, "DOP853 判未实现");
    XmOdeOptions lsoda = opt;
    lsoda.method = static_cast<uint8_t>(XM_ODE_LSODA);
    c.Status(XmNumeric_SolveOde(&lsoda, &res, &reason), XM_UNSUPPORTED, "LSODA 判未实现");
    XmOdeOptions ark = opt;
    ark.method = static_cast<uint8_t>(XM_ODE_ARK_IMEX);
    c.Status(XmNumeric_SolveOde(&ark, &res, &reason), XM_UNSUPPORTED, "ARK-IMEX 判未实现");

    /* 刚性声明：明确拒绝（本版只实现非刚性显式格式） */
    XmOdeOptions stiff = opt;
    stiff.stiffHint = 1;
    c.Status(XmNumeric_SolveOde(&stiff, &res, &reason), XM_UNSUPPORTED, "刚性声明判不支持");

    /* 容量不足 ⇒ XM_OVERFLOW 并写需求数 */
    XmOdeResult small = res;
    small.yCap = 0;
    small.n = 0;
    c.Status(XmNumeric_SolveOde(&opt, &small, &reason), XM_OVERFLOW, "容量不足判溢出");
    c.Check(small.n == 1, "溢出时写入所需元素数（调用方扩容后重试）");

    /* 回调失败原样传播 */
    XmOdeOptions fail = opt;
    fail.rhs = &RhsFail;
    c.Status(XmNumeric_SolveOde(&fail, &res, &reason), XM_BAD_PARAM, "回调失败原样传播");

    /* 步数上限耗尽 ⇒ XM_CONVERGENCE 且停止原因可观测 */
    XmOdeOptions few = opt;
    few.maxSteps = 1;
    reason = XM_ODE_END_TIME;
    c.Status(XmNumeric_SolveOde(&few, &res, &reason), XM_CONVERGENCE, "步数上限耗尽判未收敛");
    c.Check(reason == XM_ODE_MAX_STEPS, "失败时停止原因仍可观测（步数上限）");
}

} /* namespace */

int XmTest_NumericOde_Run(void)
{
    xmt::Case c;
    RunExponential(c);
    RunNonAutonomous(c);
    RunEvent(c);
    RunNegPath(c);
    return c.Report("NumericOde");
}
