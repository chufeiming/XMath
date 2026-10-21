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
 *
 *      **步长控制的工作量判据是硬契约**：步长控制器是层内私有原语 ⇒ 断言分
 *      两层：**白盒**量控制器本身的结构约束（安全裕度存在、历史项取负指数、
 *      拒步的满阶指数把误差估计一次拉回 1 以下），**黑盒**量整条链路的
 *      工作量（`rhsEvals ≤ 1 + 14·steps`、拒步率 ≤ 25%）。这两组判据是从
 *      **实现形态**推导的（不是拍脑袋的阈值），且对"步长控制过保守 ⇒ 拒步
 *      率畸高"这个缺陷**咬得住**（修前实测 20.71 次/步 vs 判据 14）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric/Ode.h、Numeric/Internal/XmI_Numeric.h
 *  导出:   XmTest_NumericOde_Run
 *  不变量: 失败路径不写 result（但写停止原因）
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O607：L6 数值方法层单元测试）
 *      2026-10-21  rev2  步长控制器的工作量判据（白盒结构约束 + 黑盒 RHS 上界
 *                      与拒步率阈值）与精度不退化的反向断言
 *============================================================================*/
#include "Framework/Case.h"

#include "Numeric/Internal/XmI_Numeric.h"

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

/// 振子右端项（y'' = −y，状态 [y, y']）：步长控制的工作量判据用例
/// @note 解的解析形式是 (cos t, −sin t) ⇒ **本用例只工作量口径**（不需要
///       解析解做精度判据）⇒ 不引入超越函数。
XmStatus RhsOsc(double t, const double* y, double* dy, void* userData)
{
    (void)t;
    (void)userData;
    dy[0] = y[1];
    dy[1] = -y[0];
    return XM_OK;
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

/// 步长控制器的**白盒结构断言**（控制器是层内私有原语 ⇒ 直接量它）
/// @note 判据取「结构约束」而非标定常数 ⇒ 标定常数改了不必改断言。
void RunStepControlContract(xmt::Case& c)
{
    /* ① PI 的不动点必须落在容差线**内侧**：err = errPrev = 1 时因子 < 1。
     *    没有安全裕度时控制器永远骑在容差线上 ⇒ 误差估计的相位调制会把几乎
     *    每一步推到线外 ⇒ 拒步率畸高（修前实测 20.71 次 RHS/步）。 */
    double f = 0.0;
    xm::numeric::StepControlFactor(1.0, 1.0, &f);
    c.Check((f > 0.0) && (f < 1.0), "PI 因子在 err = errPrev = 1 处小于 1（安全裕度存在）");

    /* ② 历史项必须是**负指数**（10 篇 §4.6 的 PI 标准形 e_{n−1}^{−k2}）：
     *    上一步越准（errPrev 越小）⇒ 允许的下一步越大。 */
    double fSmall = 0.0;
    double fLarge = 0.0;
    xm::numeric::StepControlFactor(1.0, 0.25, &fSmall);
    xm::numeric::StepControlFactor(1.0, 4.0, &fLarge);
    c.Check(fSmall > fLarge, "历史误差项取负指数（上一步越准 ⇒ 下一步越大）");

    /* ③ 拒步路径必须用**满阶**指数 1/5：误差估计 O(h⁵) ⇒ 缩放后 err·f⁵ 必须
     *    落回 1 以下，否则一次拒步不够 ⇒ 连续拒步。
     *    ⚠ 限幅使该保证只在 err ≤ 0.2^(−5) = 3125 内成立（更小的缩放被限幅
     *    截断 ⇒ 可能需要多次拒步；仍受 maxSteps 保护）。 */
    const double kRejectErrs[5] = {1.0001, 1.1, 1.5, 2.0, 1000.0};
    for (int32_t i = 0; i < 5; ++i) {
        const double e = kRejectErrs[i];
        double fr = 0.0;
        xm::numeric::StepControlRejectFactor(e, &fr);
        const double after = e * fr * fr * fr * fr * fr;
        c.Check(after < 1.0, "拒步缩放后误差估计落回 1 以下（满阶指数 1/5）");
    }

    /* ④ 因子限幅（StepControl.cpp 头注释的不变量）：输出恒 ∈ [0.2, 5.0] */
    double fLo = 0.0;
    double fHi = 0.0;
    xm::numeric::StepControlFactor(1.0e12, 1.0, &fLo);
    xm::numeric::StepControlFactor(1.0e-12, 1.0, &fHi);
    c.Check((fLo >= 0.2) && (fLo <= 5.0), "PI 因子落在限幅区间 [0.2, 5.0]");
    c.Check((fHi >= 0.2) && (fHi <= 5.0), "PI 因子落在限幅区间 [0.2, 5.0]");
    double fr = 0.0;
    xm::numeric::StepControlRejectFactor(1.0e12, &fr);
    c.Check((fr >= 0.2) && (fr <= 5.0), "拒步因子落在限幅区间 [0.2, 5.0]");
}

/// 步长控制器的**黑盒工作量判据**（振子：B-11 的同一问题）
void RunStepControlWorkload(xmt::Case& c)
{
    const double y0[2] = {1.0, 0.0};
    double y[2] = {0.0, 0.0};
    XmOdeOptions opt = {};
    MakeOpts(&opt, &RhsOsc, y0, 0.0, 10.0);
    opt.rtol = 1.0e-8;
    opt.atol = 1.0e-8;
    opt.minStep = 1.0e-10;
    opt.n = 2;
    opt.maxSteps = 100000;
    XmOdeResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    res.y = y;
    res.yCap = 2;
    res.n = 2;
    XmOdeStopReason reason = XM_ODE_SOLVER_FAIL;
    c.Status(XmNumeric_SolveOde(&opt, &res, &reason), XM_OK, "振子问题求解成功");

    /* ① 工作量口径：初始 1 次求值 + 每步尝试 7 次（7 级 tableau）⇒
     *    rhsEvals = 1 + 7·(接受步 + 拒步)。 */
    c.Check(res.rhsEvals == (1 + (7 * (res.steps + res.rejected))),
            "RHS 计数口径恒为 1 + 7·(接受步 + 拒步)");

    /* ② 工作量上界（**由实现形态推导**，非拍脑袋阈值）：拒步的满阶因子把
     *    归一化误差一次落到 safety⁵ = 0.59 ⇒ 下一次尝试必被接受 ⇒
     *    拒步数 ≤ 接受步数 ⇒ rhsEvals ≤ 1 + 14·steps。 */
    c.Check(res.rhsEvals <= (1 + (14 * res.steps)),
            "RHS 次数 ≤ 1 + 14·接受步数（每次拒步后必有一步被接受）");

    /* ③ 拒步率阈值：结构上界是 100%（拒步数 ≤ 接受步数），实测 2% ⇒
     *    阈值取 25%（4× 余量）；修前实测 196% ⇒ 仍敏感 8 倍。 */
    c.Check((4 * res.rejected) <= res.steps, "拒步率 ≤ 25%（结构上界 100%，实测 2%）");

    XmNumeric_OdeResultFree(&res);
}

/// 精度不得退化（**反向断言**）：容差被兑现 + 收紧容差 ⇒ 误差按比例下降
void RunToleranceContract(xmt::Case& c)
{
    /* y' = y ⇒ y(1) = e（解析闭式；不调用超越函数） */
    const double kE = 2.71828182845904523536;
    const double y0[1] = {1.0};
    double y[1] = {0.0};
    double yTight[1] = {0.0};
    double yRepeat[1] = {0.0};
    XmOdeOptions opt = {};
    MakeOpts(&opt, &RhsExp, y0, 0.0, 1.0);
    opt.rtol = 1.0e-8;
    opt.atol = 1.0e-8;
    opt.minStep = 1.0e-12;
    XmOdeResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    res.y = y;
    res.yCap = 1;
    res.n = 1;
    XmOdeStopReason reason = XM_ODE_SOLVER_FAIL;
    c.Status(XmNumeric_SolveOde(&opt, &res, &reason), XM_OK, "y'=y 在 rtol=1e-8 下求解成功");
    const double errLoose = std::fabs(y[0] - kE);
    XmNumeric_OdeResultFree(&res);

    XmOdeOptions tight = opt;
    tight.rtol = 1.0e-10;
    tight.atol = 1.0e-10;
    XmOdeResult resTight = {};
    resTight.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    resTight.y = yTight;
    resTight.yCap = 1;
    resTight.n = 1;
    c.Status(XmNumeric_SolveOde(&tight, &resTight, &reason), XM_OK,
             "y'=y 在 rtol=1e-10 下求解成功");
    const double errTight = std::fabs(yTight[0] - kE);
    XmNumeric_OdeResultFree(&resTight);

    /* ① 容差被兑现：全局误差 ≤ 10·rtol（实测 ≈ 0.8·rtol） */
    c.Check(errLoose <= (10.0 * opt.rtol), "全局误差 ≤ 10·rtol（容差被兑现）");
    c.Check(errTight <= (10.0 * tight.rtol), "全局误差 ≤ 10·rtol（容差被兑现）");
    /* ② 收紧两个数量级 ⇒ 误差至少降一个数量级（实测降 89 倍） */
    c.Check(errTight <= (errLoose / 10.0), "收紧容差 100 倍 ⇒ 误差至少降 10 倍");
    /* ③ 确定性：同输入两次调用逐位相同（03 篇 §6.2） */
    XmOdeResult resRepeat = {};
    resRepeat.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    resRepeat.y = yRepeat;
    resRepeat.yCap = 1;
    resRepeat.n = 1;
    c.Status(XmNumeric_SolveOde(&opt, &resRepeat, &reason), XM_OK, "重复求解成功");
    c.Check((y[0] == yRepeat[0]), "同一输入两次求解逐位相同（确定性）");
    XmNumeric_OdeResultFree(&resRepeat);
}

} /* namespace */

int XmTest_NumericOde_Run(void)
{
    xmt::Case c;
    RunExponential(c);
    RunNonAutonomous(c);
    RunEvent(c);
    RunNegPath(c);
    RunStepControlContract(c);
    RunStepControlWorkload(c);
    RunToleranceContract(c);
    return c.Report("NumericOde");
}
