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
 *
 *      **DOP853 的四条断言（10 篇 §6 锚点 13–16）**：① `y' = −y` 到 t = 1 ⇒
 *      相对差 ≤ rtol 且**每接受步 12 次 RHS**（18 篇 B-11）；② 步长减半检验 +
 *      **白盒定步长**的收敛阶实测 + **误差估计（嵌入对）的阶实测**；③ 稠密输出
 *      的步内 / 步端误差；④ 事件定位（符号变化可检出、切向零点不可检出、步数
 *      上限触顶不写出参）。
 *
 *      **★ 判据侧的纪律（21 篇 §4.1）**：收敛阶与误差估计阶的参照**不是**另一个
 *      double 实现，而是① 解析闭式（e^{−t}、1/(1−t)、ln 1、ln 2）与② **实测
 *      收敛比**（定步长下相邻误差之比）；且**误差估计的阶判据是「嵌入对阶数写
 *      错 ⇒ 必须红」的锚点**（把实现的误差估计换成 3 阶辅助支 ⇒ 实测局部阶掉到
 *      ≈ 4 ⇒ 该判据转红）⇒ 量具与被测物**咬得住**。
 *
 *      **稠密输出的出参失败契约必须被断言（22 篇 §3.1）**：稠密求值是**逐分量
 *      推进**的 ⇒ 一旦某个分量的插值值非有限就失败 ⇒ 失败时调用方的 `y` 必须
 *      **一个字节都不写**（修前留**半成品**：前若干分量是新值、其余是旧值）。
 *      触发方式：把求解得到的**稠密输出状态**里某个分量的插值数据置成非有限
 *      ⇒ 插值值真的非有限 ⇒ 库真的返回 `XM_NUMERIC` ⇒ **不是**注入返回码。
 *      比较走 `xmt::UlpDistance(...) == 0`（逐位相同）⇒ **无容差**；来源：
 *      22 篇 §3.1 的判据是**字节级等同**（不是数值近似）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric/Ode.h、Numeric/Internal/XmI_Numeric.h
 *  导出:   XmTest_NumericOde_Run
 *  不变量: 失败路径不写 result；诊断出参 reason **只在「求解阶段失败」时写**
 *          （校验阶段失败 ⇒ ODE 从未开跑 ⇒ 无停止原因 ⇒ 保持调用方原值）
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O607：L6 数值方法层单元测试）
 *      2026-10-21  rev2  步长控制器的工作量判据（白盒结构约束 + 黑盒 RHS 上界
 *                      与拒步率阈值）与精度不退化的反向断言
 *      2026-10-24  rev3  W-K1（DOP853）：新增四条 DOP853 断言（10 篇 §6 锚点
 *                      13–16：精度与 RHS 计数口径 / 步长减半 + 收敛阶实测 +
 *                      嵌入对阶数实测 / 稠密输出 / 事件定位）；「DOP853 判未实现」
 *                      的负例改为「枚举外的格式判未实现」（LSODA / ARK-IMEX 不变）
 *      2026-10-25  rev4  W-N6a（22 篇 §3.1 出参失败契约）：补稠密输出的负路径
 *                      断言 —— 插值值非有限 ⇒ 判 `XM_NUMERIC` 且调用方的 `y` 与
 *                      `err` **逐位**保持调用方原值（修前留半成品）
 *      2026-10-25  rev5  W-N6e（负责人裁定「`reason` 的失败路径口径」）：补**诊断
 *                      出参 `reason` 的阶段口径**断言 —— 校验阶段失败
 *                      （`XM_BAD_PARAM` / `XM_UNSUPPORTED` / `XM_OVERFLOW`）⇒
 *                      **不写** `reason`（哨兵法：逐字节未变）；正例对照：求解阶段
 *                      失败（回调码原样传播）⇒ **必写** `reason`。★ **纯注释改动
 *                      ⇒ 数值行为零变化** ⇒ 本组断言是**钉住行为**，不是「修前红」
 *                      的证据。另：盒式头「不变量」里「失败路径……但写停止原因」
 *                      的**过宽措辞**一并订正为阶段口径。
 *============================================================================*/
#include "Framework/Case.h"

#include "Numeric/Internal/XmI_Numeric.h"
#include "Numeric/Ode/XmI_OdeDop853.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Ode.h"

#include <cmath>
#include <cstdint>
#include <limits>

namespace {

/// 哨兵值：验证「失败路径不写出参」（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// 逐元素哨兵：每个元素一个**不同**的值 ⇒ 能分辨「被覆盖」与「保持原值」
double SentinelAt(int64_t i)
{
    return kSentinel + (static_cast<double>(i) * 1.0e-3);
}

/// 两个双精度是否**逐位**相同（走 ULP 距离，不做浮点 `==` 比较）
/// @note 容差：**无**（ULP 距离必须恰为 0 ⇒ 逐位相同）；来源：22 篇 §3.1 的
///       判据是「出参保持调用方原值」⇒ 字节级等同，不是数值近似。
bool Exact(double a, double b)
{
    return (xmt::UlpDistance(a, b) == 0);
}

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

/// y' = −y（解析解 e^{−t}；判据用闭式常量，不调用超越函数）
XmStatus RhsNegExp(double t, const double* y, double* dy, void* userData)
{
    (void)t;
    (void)userData;
    dy[0] = -y[0];
    return XM_OK;
}

/// y' = y（事件定位用例；解析解 e^t）
XmStatus RhsExp2(double t, const double* y, double* dy, void* userData)
{
    (void)t;
    (void)userData;
    dy[0] = y[0];
    return XM_OK;
}

/// y' = y²（稠密输出用例；解析解 1/(1−t) ⇒ **有理闭式**，不引入超越函数）
/// @note 用 y² 而不是 y' = −y 的原因：稠密输出的**插值误差**只有对**非多项式**
///       的解才非零 ⇒ 若用多项式解，7 阶连续延拓会精确复现它 ⇒ 判据变空转。
XmStatus RhsSquare(double t, const double* y, double* dy, void* userData)
{
    (void)t;
    (void)userData;
    dy[0] = y[0] * y[0];
    return XM_OK;
}

/// 事件函数 g(t, y) = y − 2（y' = y ⇒ 事件时刻 ln 2）
XmStatus EventTwo(double t, const double* y, int64_t n, double* g, void* userData)
{
    (void)t;
    (void)userData;
    if (n < 1) {
        return XM_BAD_PARAM;
    }
    *g = y[0] - 2.0;
    return XM_OK;
}

/// 事件函数 g(t, y) = y − 1（y' = y 且 y(0) = 1 ⇒ 事件时刻 ln 1 = 0）
XmStatus EventOne(double t, const double* y, int64_t n, double* g, void* userData)
{
    (void)t;
    (void)userData;
    if (n < 1) {
        return XM_BAD_PARAM;
    }
    *g = y[0] - 1.0;
    return XM_OK;
}

/// 事件函数 g(t) = (t − 0.5)²（**切向零点**：相切、不变号 ⇒ 不应被检出）
XmStatus EventTangent(double t, const double* y, int64_t n, double* g, void* userData)
{
    (void)y;
    (void)userData;
    if (n < 1) {
        return XM_BAD_PARAM;
    }
    const double d = t - 0.5;
    *g = d * d;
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

    /* 仍未实现的格式：明确拒绝（DOP853 已于 W-K1 落地 ⇒ 不再判未实现） */
    XmOdeOptions lsoda = opt;
    lsoda.method = static_cast<uint8_t>(XM_ODE_LSODA);
    c.Status(XmNumeric_SolveOde(&lsoda, &res, &reason), XM_UNSUPPORTED, "LSODA 判未实现");
    XmOdeOptions ark = opt;
    ark.method = static_cast<uint8_t>(XM_ODE_ARK_IMEX);
    c.Status(XmNumeric_SolveOde(&ark, &res, &reason), XM_UNSUPPORTED, "ARK-IMEX 判未实现");
    XmOdeOptions bogus = opt;
    bogus.method = static_cast<uint8_t>(9);
    c.Status(XmNumeric_SolveOde(&bogus, &res, &reason), XM_UNSUPPORTED, "枚举外的格式判未实现");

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

    /* ★ 诊断出参 `reason` 的**阶段口径**（22 篇 §3.1 的 E2 具名例外；10 篇 §2.4 的
     *   负责人裁定）：**求解尚未开始**的校验阶段失败 ⇒ ODE 从未开跑 ⇒ 没有「停止
     *   原因」⇒ **不写** `reason`（保持调用方原值）。
     *   哨兵取 `XM_ODE_MIN_STEP`：它**不是**任何一条失败路径会写入的值 ⇒
     *   「被写」与「保持原值」可分辨。 */
    const XmOdeStopReason kReasonSentinel = XM_ODE_MIN_STEP;
    reason = kReasonSentinel;
    XmOdeOptions badN = opt;
    badN.n = 0;
    c.Status(XmNumeric_SolveOde(&badN, &res, &reason), XM_BAD_PARAM,
             "分量数为 0 判坏参数（校验阶段不写 reason 的哨兵用例）");
    c.Check(static_cast<int>(reason) == static_cast<int>(kReasonSentinel),
            "校验阶段失败（XM_BAD_PARAM）不写诊断出参 reason（求解未开始 ⇒ 无停止原因）"
            "（tolSrc：枚举精确相等——整数判据、容差为 0；来源：22 篇 §3.1 的 E2 + 10 篇 §2.4）");

    reason = kReasonSentinel;
    XmOdeOptions stiffProbe = opt;
    stiffProbe.stiffHint = 1;
    c.Status(XmNumeric_SolveOde(&stiffProbe, &res, &reason), XM_UNSUPPORTED,
             "刚性声明判不支持（校验阶段不写 reason 的哨兵用例）");
    c.Check(static_cast<int>(reason) == static_cast<int>(kReasonSentinel),
            "校验阶段失败（XM_UNSUPPORTED）不写诊断出参 reason（求解未开始 ⇒ 无停止原因）"
            "（tolSrc：枚举精确相等——整数判据、容差为 0；来源：22 篇 §3.1 的 E2 + 10 篇 §2.4）");

    reason = kReasonSentinel;
    XmOdeResult tiny = res;
    tiny.yCap = 0;
    tiny.n = 0;
    c.Status(XmNumeric_SolveOde(&opt, &tiny, &reason), XM_OVERFLOW,
             "容量不足判溢出（校验阶段不写 reason 的哨兵用例）");
    c.Check(static_cast<int>(reason) == static_cast<int>(kReasonSentinel),
            "校验阶段失败（XM_OVERFLOW：E1 只写需求数）不写诊断出参 reason"
            "（tolSrc：枚举精确相等——整数判据、容差为 0；来源：22 篇 §3.1 的 E1/E2 + 10 篇 §2.4）");

    /* ★ 正例对照（**同一个状态码、不同阶段**）：`XM_BAD_PARAM` 出现在**求解阶段**
     *   （右端项回调返回的失败码，原样传播）⇒ **必写** `reason`（记
     *   `XM_ODE_SOLVER_FAIL`）⇒ ⇒ 上面三条「不写」不是恒真摆设。 */
    reason = kReasonSentinel;
    XmOdeOptions failRhs = opt;
    failRhs.rhs = &RhsFail;
    c.Status(XmNumeric_SolveOde(&failRhs, &res, &reason), XM_BAD_PARAM,
             "回调失败原样传播（求解阶段必写 reason 的正例对照）");
    c.Check(reason == XM_ODE_SOLVER_FAIL,
            "求解阶段失败必写诊断出参 reason（回调码原样传播 ⇒ 停止原因记 SOLVER_FAIL）"
            "（tolSrc：枚举精确相等——整数判据、容差为 0；来源：22 篇 §3.1 的 E2 + 10 篇 §2.4）");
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

/// 造一份 DOP853 选项
void MakeOptsDop853(XmOdeOptions* opt, XmOdeRhs rhs, const double* y0, double t0, double tEnd)
{
    MakeOpts(opt, rhs, y0, t0, tEnd);
    opt->method = static_cast<uint8_t>(XM_ODE_DOP853);
}

/// 定步长推进（DOP853 **白盒**：实测收敛阶用）
/// @param[in]  h       步长（定步长 ⇒ 误差由截断误差支配，不受步长控制干扰）
/// @param[in]  nSteps  步数
/// @param[out] yEnd    末步的解（长度 1）
/// @param[out] errLast 末步的误差估计的绝对值（标量）
/// @return XM_OK 成功
/// @note 直接调用层内原语 `Dop853Step` ⇒ 量的是**方法本身**的阶，而不是控制器
///       自适应过程的残留（自适应过程里误差被控制器钉在容差线上 ⇒ 量不出阶）。
XmStatus Dop853FixedRun(double h, int64_t nSteps, double* yEnd, double* errLast)
{
    double y[1] = {1.0};
    double k1[1] = {0.0};
    double y8[1] = {0.0};
    double err[1] = {0.0};
    double k[12] = {0.0};
    XmStatus st = RhsNegExp(0.0, y, k1, nullptr);
    if (st != XM_OK) {
        return st;
    }
    double t = 0.0;
    double last = 0.0;
    for (int64_t s = 0; s < nSteps; ++s) {
        st = xm::numeric::Dop853Step(t, y, k1, h, &RhsNegExp, nullptr, 1, y8, k, err);
        if (st != XM_OK) {
            return st;
        }
        /* FSAL：步末导数（下一步的阶段 1） */
        st = RhsNegExp(t + h, y8, k1, nullptr);
        if (st != XM_OK) {
            return st;
        }
        y[0] = y8[0];
        t += h;
        last = std::fabs(err[0]);
    }
    *yEnd = y[0];
    *errLast = last;
    return XM_OK;
}

/// 在**最后一步**内取一个内部时刻（用**域判定**二分出该步的起点）
/// @param[in]  r    求解结果（含稠密输出状态）
/// @param[in]  tEnd 终止时刻
/// @param[out] tMid 步内中点
/// @return XM_OK 成功；XM_DOMAIN 找不到域外的点
XmStatus FindStepInterior(const XmOdeResult* r, double tEnd, double* tMid)
{
    double y[1] = {0.0};
    XmErrBound err = {0.0, 0.0};
    double out = tEnd;
    double span = 1.0;
    bool found = false;
    for (int32_t i = 0; i < 200; ++i) {
        const double cand = tEnd - span;
        if (XmNumeric_OdeDense(r, cand, y, &err) == XM_DOMAIN) {
            out = cand;
            found = true;
            break;
        }
        span *= 2.0;
    }
    if (!found) {
        return XM_DOMAIN;
    }
    double lo = tEnd;  /* 域内 */
    for (int32_t i = 0; i < 80; ++i) {
        const double mid = 0.5 * (lo + out);
        if (XmNumeric_OdeDense(r, mid, y, &err) == XM_DOMAIN) {
            out = mid;
        } else {
            lo = mid;
        }
    }
    *tMid = 0.5 * (lo + tEnd);
    return XM_OK;
}

/// DOP853 断言 13：`y' = −y` 积到 t = 1 ⇒ 与解析解 e^{−1} 的相对差 ≤ rtol；
/// 每步 RHS 求值次数 = 12（18 篇 B-11）
void RunDop853Accuracy(xmt::Case& c)
{
    const double kExpMinus1 = 0.36787944117144232159552377016146086744581113103177; /* e^{−1} */
    const double y0[1] = {1.0};
    double y[1] = {kSentinel};
    XmOdeOptions opt = {};
    MakeOptsDop853(&opt, &RhsNegExp, y0, 0.0, 1.0);
    XmOdeResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    res.y = y;
    res.yCap = 1;
    res.n = 1;
    XmOdeStopReason reason = XM_ODE_SOLVER_FAIL;
    c.Status(XmNumeric_SolveOde(&opt, &res, &reason), XM_OK, "DOP853 求解 y'=−y 成功");
    c.Rel("y(1) = e^{−1}：相对差 ≤ rtol", y[0], kExpMinus1, opt.rtol,
          "来源：10 篇 §6 锚点 13（相对差 ≤ rtol，默认 rtol = 1e-10）+ 解析闭式 e^{−1}");
    c.Check(res.steps > 0, "接受步数 > 0");
    /* RHS 计数口径：阶段 2..12 共 11 次 + FSAL 的步末 1 次 = **每接受步 12 次**；
     * 拒步没有 FSAL（FSAL 只在接受之后发生）⇒ 11 次；初始另有 1 次；
     * 稠密输出（7 阶连续延拓的 3 个附加级）**恰好构造一次** ⇒ 3 次。 */
    c.Check(res.rhsEvals == (1 + (12 * res.steps) + (11 * res.rejected) + 3),
            "RHS 计数口径恒为 1 + 12·接受步 + 11·拒步 + 3（每接受步 12 次；稠密输出 3 次）");
    c.Check(res.rhsEvals >= (12 * res.steps), "RHS 次数 ≥ 12·接受步数");
    c.Check(reason == XM_ODE_END_TIME, "停止原因为积分到目标时刻");
    c.Check(std::fabs(res.tEnd - 1.0) <= 1.0e-15, "终止时刻为 1（与目标时刻的差 ≤ 1e-15）");
    c.Check(res.cert == XM_CERT_UNVERIFIED, "cert 恒为 UNVERIFIED（全局误差不可认证）");
    c.Check(res.err.abs >= 0.0 && Xm_IsFinite(res.err.abs), "E1 舍入量是有限非负值");
    c.Check(res.errEstimateAbs > 0.0, "全局截断误差估计为正（不得为 0）");
    c.Check(res.eventTime != res.eventTime, "无事件时事件时刻为 NaN");
    XmNumeric_OdeResultFree(&res);
}

/// DOP853 断言 14：① 步长减半检验 ② 收敛阶实测（**白盒定步长**）
/// ③ 误差估计（嵌入对）的阶实测 —— ③ 是「嵌入对阶数写错 ⇒ 判据必须红」的锚点
void RunDop853OrderContract(xmt::Case& c)
{
    const double kExpMinus1 = 0.36787944117144232159552377016146086744581113103177; /* e^{−1} */
    const double kExpMinus2 = 0.13533528323661269189399949497248440340763154590958; /* e^{−2} */

    /* ① 步长减半检验：同一问题以 rtol/4 重跑，两次解的差 ≤ 阶数 × 容差 */
    const double y0[1] = {1.0};
    double yA[1] = {0.0};
    double yB[1] = {0.0};
    XmOdeOptions optA = {};
    MakeOptsDop853(&optA, &RhsNegExp, y0, 0.0, 1.0);
    optA.rtol = 1.0e-8;
    optA.atol = 1.0e-10;
    XmOdeResult resA = {};
    resA.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    resA.y = yA;
    resA.yCap = 1;
    resA.n = 1;
    XmOdeStopReason reason = XM_ODE_SOLVER_FAIL;
    c.Status(XmNumeric_SolveOde(&optA, &resA, &reason), XM_OK, "DOP853 在 rtol=1e-8 下求解成功");
    XmOdeOptions optB = optA;
    optB.rtol = optA.rtol / 4.0;
    optB.atol = optA.atol / 4.0;
    XmOdeResult resB = {};
    resB.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    resB.y = yB;
    resB.yCap = 1;
    resB.n = 1;
    c.Status(XmNumeric_SolveOde(&optB, &resB, &reason), XM_OK, "DOP853 在 rtol=rtol/4 下求解成功");
    const double diff = std::fabs(yB[0] - yA[0]);
    c.Check(diff <= (8.0 * optB.rtol * kExpMinus1),
            "步长减半检验：两次解的差 ≤ 阶数(8) × 容差（10 篇 §6 锚点 14①）");
    /* 收紧容差必须让解更准（否则「减半检验」只是一句空话） */
    const double errA = std::fabs(yA[0] - kExpMinus1);
    const double errB = std::fabs(yB[0] - kExpMinus1);
    c.Check(errB <= errA, "收紧容差 4 倍 ⇒ 误差不劣化（rtol/4 的解不比 rtol 的差）");
    XmNumeric_OdeResultFree(&resA);
    XmNumeric_OdeResultFree(&resB);

    /* ② 收敛阶实测（白盒定步长；声明阶 8，判据 p ≥ 8 − 0.5） */
    double yEnd = 0.0;
    double errLast = 0.0;
    c.Status(Dop853FixedRun(0.5, 4, &yEnd, &errLast), XM_OK, "定步长 h=0.5 推进成功");
    const double e1 = std::fabs(yEnd - kExpMinus2);
    c.Status(Dop853FixedRun(0.25, 8, &yEnd, &errLast), XM_OK, "定步长 h=0.25 推进成功");
    const double e2 = std::fabs(yEnd - kExpMinus2);
    const double pSol = std::log(e1 / e2) / std::log(2.0);
    c.Check(pSol >= 7.5,
            "实测收敛阶 ≥ 7.5（声明阶 8，ε = 0.5）：8 阶解的全局误差 ∝ h^8");
    c.Check(e2 > 0.0, "定步长误差非零（否则阶数判据空转）");

    /* ③ 误差估计（嵌入对）的阶：局部阶实测 p_est ⇒ 嵌入解的阶 = p_est − 1；
     *    声明的嵌入阶是 5 ⇒ 判据 p_est ≥ 5.5。
     *    ★ 这条是「**故意写错嵌入对阶数 ⇒ 判据必须红**」的锚点：
     *    把实现的误差估计换成 3 阶辅助支后，本条的实测 p_est 掉到 ≈ 4 ⇒ 红。 */
    c.Status(Dop853FixedRun(0.2, 5, &yEnd, &errLast), XM_OK, "定步长 h=0.2 推进成功");
    const double d1 = errLast;
    c.Status(Dop853FixedRun(0.1, 10, &yEnd, &errLast), XM_OK, "定步长 h=0.1 推进成功");
    const double d2 = errLast;
    const double pEst = std::log(d1 / d2) / std::log(2.0);
    c.Check(pEst >= 5.5,
            "误差估计的局部阶 ≥ 5.5 ⇒ 嵌入解的阶 ≥ 4.5（声明嵌入阶 5 ⇒ 局部阶 6）");
    c.Check(d2 > 0.0, "误差估计非零（否则阶数判据空转）");
}

/// DOP853 断言 15：稠密输出在步内的取值误差 ≤ 10×rtol；步端取值误差 ≤ rtol
void RunDop853DenseOutput(xmt::Case& c)
{
    /* y' = y² ⇒ 解析解 1/(1−t)（**有理闭式**；不用超越函数）
     * ⇒ 7 阶连续延拓**不精确复现**它 ⇒ 插值误差可见 ⇒ 判据不空转 */
    const double y0[1] = {1.0};
    double y[1] = {0.0};
    XmOdeOptions opt = {};
    MakeOptsDop853(&opt, &RhsSquare, y0, 0.0, 0.5);
    opt.rtol = 1.0e-10;
    opt.atol = 1.0e-12;
    XmOdeResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    res.y = y;
    res.yCap = 1;
    res.n = 1;
    XmOdeStopReason reason = XM_ODE_SOLVER_FAIL;
    c.Status(XmNumeric_SolveOde(&opt, &res, &reason), XM_OK, "DOP853 求解 y'=y² 成功（取稠密输出）");

    /* 步端：稠密输出恒等于步端值（插值式在端点取端点值） */
    double dense[1] = {0.0};
    XmErrBound err = {0.0, 0.0};
    c.Status(XmNumeric_OdeDense(&res, 0.5, dense, &err), XM_OK, "稠密输出在步端可求值");
    c.Rel("步端取值误差 ≤ rtol", dense[0], res.y[0], opt.rtol,
          "来源：10 篇 §6 锚点 15（步端 ≤ rtol）；端点处插值恒等于端点值");
    c.Check(err.abs >= 0.0, "稠密输出的 E1 误差上界非负");

    /* 步内：二分出最后一步的起点，取其中点，与解析闭式 1/(1−t) 对账 */
    double tMid = 0.0;
    c.Status(FindStepInterior(&res, 0.5, &tMid), XM_OK, "二分出最后一步的内部时刻");
    c.Status(XmNumeric_OdeDense(&res, tMid, dense, &err), XM_OK, "稠密输出在步内可求值");
    const double exactMid = 1.0 / (1.0 - tMid);  /* 解析闭式 1/(1−t) */
    c.Rel("步内取值误差 ≤ 10×rtol", dense[0], exactMid, 10.0 * opt.rtol,
          "来源：10 篇 §6 锚点 15（步内 ≤ 10×rtol）+ 解析闭式 1/(1−t)");
    /* 步外求值被判定义域外 */
    c.Status(XmNumeric_OdeDense(&res, 0.1, dense, &err), XM_DOMAIN,
             "稠密输出在最后一步之外判定义域外");
    XmNumeric_OdeResultFree(&res);
}

/// DOP853 断言 16：事件定位（符号变化可检出 / 切向零点不可检出 / 步数上限触顶）
void RunDop853Event(xmt::Case& c)
{
    /* ① y' = y、y(0) = 1、事件 g = y − 1 ⇒ 事件时刻 ln(1) = 0 */
    const double y0[1] = {1.0};
    double y[1] = {kSentinel};
    XmOdeOptions opt = {};
    MakeOptsDop853(&opt, &RhsExp2, y0, 0.0, 1.0);
    opt.event = &EventOne;
    XmOdeResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    res.y = y;
    res.yCap = 1;
    res.n = 1;
    XmOdeStopReason reason = XM_ODE_SOLVER_FAIL;
    c.Status(XmNumeric_SolveOde(&opt, &res, &reason), XM_OK, "带事件的 DOP853 求解成功");
    c.Check(reason == XM_ODE_EVENT, "停止原因为事件触发");
    c.Near("事件时刻 = ln(1) = 0（差 ≤ 10×rtol）", res.eventTime, 0.0, 10.0 * opt.rtol,
           "来源：10 篇 §6 锚点 16（定位时刻与 ln(1) 的差 ≤ 10×rtol）+ 解析闭式 ln 1 = 0");
    XmNumeric_OdeResultFree(&res);

    /* ② y' = y、事件 g = y − 2 ⇒ 事件时刻 ln 2（符号变化 ⇒ Brent 定位） */
    XmOdeOptions opt2 = {};
    MakeOptsDop853(&opt2, &RhsExp2, y0, 0.0, 2.0);
    opt2.event = &EventTwo;
    XmOdeResult res2 = {};
    res2.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    res2.y = y;
    res2.yCap = 1;
    res2.n = 1;
    c.Status(XmNumeric_SolveOde(&opt2, &res2, &reason), XM_OK, "带事件的 DOP853 求解成功（y = 2）");
    c.Check(reason == XM_ODE_EVENT, "停止原因为事件触发（y = 2）");
    c.Near("事件时刻 = ln 2（差 ≤ 10×rtol）", res2.eventTime,
           0.69314718055994530941723212145817656807550013436026, 10.0 * opt2.rtol,
           "来源：10 篇 §6 锚点 16（定位时刻与解析值的差 ≤ 10×rtol）+ 解析闭式 ln 2");
    XmNumeric_OdeResultFree(&res2);

    /* ③ 切向零点 g(t) = (t − 0.5)² ⇒ **不被检出**（不变号；10 篇 §4.6 的限制） */
    XmOdeOptions opt3 = {};
    MakeOptsDop853(&opt3, &RhsNegExp, y0, 0.0, 1.0);
    opt3.event = &EventTangent;
    XmOdeResult res3 = {};
    res3.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    res3.y = y;
    res3.yCap = 1;
    res3.n = 1;
    c.Status(XmNumeric_SolveOde(&opt3, &res3, &reason), XM_OK, "带切向零点事件的求解成功");
    c.Check(reason == XM_ODE_END_TIME, "切向零点不被检出 ⇒ 积分到目标时刻而非事件");
    c.Check(res3.eventTime != res3.eventTime, "切向零点不被检出 ⇒ 事件时刻仍为 NaN");
    XmNumeric_OdeResultFree(&res3);

    /* ④ 步数上限触顶 ⇒ XM_CONVERGENCE 且**不写出参**（22 篇 §3.1） */
    XmOdeOptions opt4 = {};
    MakeOptsDop853(&opt4, &RhsNegExp, y0, 0.0, 1.0);
    opt4.maxSteps = 1;
    /* ⚠ 用**独立**的哨兵缓冲：前面的用例已把 y[0] 写成事件时刻的解，
     *   复用同一数组会让「哨兵不变」这条断言空转/假红。 */
    double yFail[1] = {kSentinel};
    XmOdeResult res4 = {};
    res4.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    res4.y = yFail;
    res4.yCap = 1;
    res4.n = 1;
    reason = XM_ODE_END_TIME;
    c.Status(XmNumeric_SolveOde(&opt4, &res4, &reason), XM_CONVERGENCE, "步数上限耗尽判未收敛");
    c.Check(reason == XM_ODE_MAX_STEPS, "失败时停止原因仍可观测（步数上限）");
    c.Check(res4.y[0] == kSentinel, "失败不写 result.y（哨兵值不变）");
}

/// 稠密输出的**出参失败契约**（22 篇 §3.1）
/// @note 稠密求值逐分量推进 ⇒ 某个分量的插值值非有限就失败 ⇒ 失败时调用方的
///       `y` 必须**一个字节都不写**（修前是**半成品**：前若干分量是新值）。
/// @note 触发方式：把求解得到的**稠密输出状态**（库自己的对象）里**第 1 个分量**
///       的插值数据置成非有限 ⇒ 该分量的插值值真的非有限 ⇒ 库真的返回
///       `XM_NUMERIC` ⇒ **不是**注入返回码（不伪造失败、不塞假返回码）。
/// @note 第 1 个分量（而非第 0 个）被置坏 ⇒ 失败落在**第 1 个分量**上 ⇒
///       修前会留下「第 0 个分量是新值、第 1 个分量仍是哨兵」的半成品 ⇒
///       本组断言是这条缺陷的**回归锚**。
/// @note 纯公共面的可达失败只有 `XM_BAD_PARAM` / `XM_INVALID_STATE` /
///       `XM_DOMAIN`，它们都在**任何写出参之前**发生 ⇒ 从来不暴露该缺陷
///       （已在交卷报告里登记：纯公共面无该缺陷的运行时锚）。
void RunDenseOutParamContract(xmt::Case& c)
{
    /* n = 2 的振子（y'' = −y）：两个分量都有非平凡轨迹 ⇒ 稠密状态的分量数据互不相关 */
    const double y0[2] = {1.0, 0.0};
    double ybuf[2] = {0.0, 0.0};

    /* ── ① RK45 路径（三次 Hermite 形态）：把第 1 个分量的**步末导数**置非有限 ── */
    {
        XmOdeOptions opt = {};
        MakeOpts(&opt, &RhsOsc, y0, 0.0, 1.0);
        opt.n = 2;
        XmOdeResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
        res.y = ybuf;
        res.yCap = 2;
        res.n = 2;
        XmOdeStopReason reason = XM_ODE_SOLVER_FAIL;
        c.Status(XmNumeric_SolveOde(&opt, &res, &reason), XM_OK, "稠密契约：RK45 求解成功");
        c.Check(res.dense != nullptr, "稠密契约：求解结果带稠密输出状态");

        auto* state = static_cast<xm::numeric::OdeDenseState*>(res.dense);
        c.Check(state != nullptr, "稠密契约：稠密状态可解释（层内结构）");
        if (state != nullptr) {
            /* 步中点求值 ⇒ s01 = 0.5 ⇒ Hermite 的 b11 = −0.125 ≠ 0 ⇒ 插值值
             * 必为非有限（不是 0×Inf 的 NaN 巧合） */
            state->f1[1] = std::numeric_limits<double>::infinity();
            double y[2] = {SentinelAt(0), SentinelAt(1)};
            XmErrBound err{7.5, 8.5};
            const double t = state->t0 + (0.5 * state->h);
            c.Status(XmNumeric_OdeDense(&res, t, y, &err), XM_NUMERIC,
                     "稠密契约：插值值非有限 ⇒ 判数值失效");
            c.Check(Exact(y[0], SentinelAt(0)) && Exact(y[1], SentinelAt(1)),
                    "稠密契约：失败后 y 逐位等于调用方原值（22 篇 §3.1；无容差：ULP 距离 = 0）");
            c.Check(Exact(err.abs, 7.5) && Exact(err.rel, 8.5),
                    "稠密契约：失败后 err 逐位不变（22 篇 §3.1；无容差：ULP 距离 = 0）");
        }
        XmNumeric_OdeResultFree(&res);
    }

    /* ── ② DOP853 路径（7 阶连续延拓形态）：把第 1 个分量的**末位系数块**置非有限 ── */
    {
        XmOdeOptions opt = {};
        MakeOptsDop853(&opt, &RhsOsc, y0, 0.0, 1.0);
        opt.n = 2;
        XmOdeResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
        res.y = ybuf;
        res.yCap = 2;
        res.n = 2;
        XmOdeStopReason reason = XM_ODE_SOLVER_FAIL;
        c.Status(XmNumeric_SolveOde(&opt, &res, &reason), XM_OK, "稠密契约：DOP853 求解成功");
        auto* state = static_cast<xm::numeric::OdeDenseState*>(res.dense);
        c.Check(state != nullptr, "稠密契约：DOP853 稠密状态可解释（层内结构）");
        if (state != nullptr) {
            state->c8[1] = std::numeric_limits<double>::infinity();
            double y[2] = {SentinelAt(0), SentinelAt(1)};
            XmErrBound err{9.5, 10.5};
            const double t = state->t0 + (0.5 * state->h);
            c.Status(XmNumeric_OdeDense(&res, t, y, &err), XM_NUMERIC,
                     "稠密契约：DOP853 插值值非有限 ⇒ 判数值失效");
            c.Check(Exact(y[0], SentinelAt(0)) && Exact(y[1], SentinelAt(1)),
                    "稠密契约（DOP853）：失败后 y 逐位等于调用方原值（22 篇 §3.1；无容差：ULP 距离 = 0）");
            c.Check(Exact(err.abs, 9.5) && Exact(err.rel, 10.5),
                    "稠密契约（DOP853）：失败后 err 逐位不变（22 篇 §3.1；无容差：ULP 距离 = 0）");
        }
        XmNumeric_OdeResultFree(&res);
    }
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
    RunDop853Accuracy(c);
    RunDop853OrderContract(c);
    RunDop853DenseOutput(c);
    RunDop853Event(c);
    RunDenseOutParamContract(c);
    return c.Report("NumericOde");
}
