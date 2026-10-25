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
 *
 *      **诊断出参 `reason` 的「写 / 不写」按阶段区分**（22 篇 §3.1 的 E2③；
 *      负责人裁定 2026-10-25）：**求解阶段**失败 ⇒ 写；**入参校验失败**与
 *      **用户回调返回非 `XM_OK`** ⇒ **不写**（保持调用方原值）⇒ 断言一律用
 *      **非 0 哨兵**预置 `reason`，使「被写」与「保持原值」可分辨。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric/Root.h
 *  导出:   XmTest_NumericRoot_Run
 *  不变量: 失败路径不写 result；`reason` 只在**求解阶段**失败时被写
 *          （回调失败与入参校验失败 ⇒ 保持调用方原值）
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O607：L6 数值方法层单元测试）
 *      2026-10-25  rev2  W-N6g（求根诊断出参的阶段口径断言）：补「回调失败（a 处 /
 *                      b 处 / 迭代途中）⇒ 状态码原样传播且 `reason` **不被写**」
 *                      「入参校验失败（XM_BAD_PARAM）⇒ `reason` 不被写」「求解阶段
 *                      失败 ⇒ `reason` 被写（无变号 ⇒ `XM_ROOT_NO_BRACKET`；非有限值
 *                      ⇒ `XM_ROOT_NONFINITE`）」「成功路径 ⇒ `reason` 被写且取值
 *                      合理」的**哨兵**断言（哨兵取 `XM_ROOT_MAX_ITER`，**非 0** ⇒
 *                      与「被写成 0 = 找到根」可分辨）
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

/// 「第 k 次求值触发异常」的求值计划
/// @note Brent 核心的求值顺序是**确定**的：① `f(a)`（下端点）② `f(b)`（上端点）
///       ③ 迭代途中每次更新后的 `f(b)` ⇒ ⇒ 用「第几次求值」定位失败位置，
///       **不必**用浮点 `==` 比较坐标（22 篇：禁浮点 `==` 作逻辑判断）。
struct CallPlan {
    int64_t kAt;   ///< 第几次求值触发（从 1 起）
    int64_t calls; ///< 已完成的求值次数
    bool nan;      ///< true ⇒ 该次写 NaN 并返回 XM_OK；false ⇒ 该次返回失败码
};

/// 按计划在第 k 次求值**触发异常**的回调（其余次正常求值 f(x) = x² − 2）
/// @note 失败码取 `XM_PRECISION`：**求根入口自身永远不会返回它**（本入口只产出
///       XM_OK / XM_BAD_PARAM / XM_DOMAIN / XM_CONVERGENCE / XM_NUMERIC）⇒
///       断言「返回码 == XM_PRECISION」即可证明是**原样传播**而非改写。
XmStatus EvalAtPlan(const double* x, int64_t n, double* fx, void* userData)
{
    CallPlan* p = static_cast<CallPlan*>(userData);
    ++p->calls;
    if (p->calls == p->kAt) {
        if (!p->nan) {
            return XM_PRECISION;
        }
        for (int64_t i = 0; i < n; ++i) {
            fx[i] = std::numeric_limits<double>::quiet_NaN();
        }
        return XM_OK;
    }
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = (x[i] * x[i]) - 2.0;
    }
    return XM_OK;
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

/// ★ 诊断出参 `reason` 的**阶段口径**（22 篇 §3.1 的 E2③；负责人裁定 2026-10-25）
/// @note **哨兵取 `XM_ROOT_MAX_ITER`**（**非 0**）：① 与「被写成 0 =
///       `XM_ROOT_BRACKET_ZERO`（语义是『找到根』）」可分辨；② 它**不是**本函数
///       测到的三条失败路径（回调失败 / 入参校验失败）会写入的值 ⇒ 「被写」与
///       「保持调用方原值」可分辨。
void RunReasonContract(xmt::Case& c)
{
    XmRootOptions opt = {};
    MakeOpts(&opt, 0.0, 2.0, 1.0e-14, 100);
    XmRootResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmRootResult));
    res.root = kSentinel;
    const XmRootStopReason kReasonSentinel = XM_ROOT_MAX_ITER;

    /* ① 回调在**第 1 次求值**（下端点 a 处）失败 ⇒ 状态码原样传播、`reason` 不写 */
    CallPlan atA = {1, 0, false};
    XmRootStopReason reason = kReasonSentinel;
    c.Status(XmNumeric_RootBrent(&opt, &EvalAtPlan, &atA, &res, &reason), XM_PRECISION,
             "回调在 a 处失败：状态码原样传播");
    c.Check(static_cast<int>(reason) == static_cast<int>(kReasonSentinel),
            "回调在 a 处失败：不写诊断出参 reason（回调码已精确承载失败原因 ⇒ 无信息增量）"
            "（tolSrc：枚举精确相等——整数判据、容差为 0；来源：22 篇 §3.1 的 E2③ + 10 篇 §5）");
    c.Check(res.root == kSentinel, "回调在 a 处失败：不写 result（保持调用方原值）");

    /* ② 回调在**第 2 次求值**（上端点 b 处）失败 ⇒ 同上 */
    CallPlan atB = {2, 0, false};
    reason = kReasonSentinel;
    c.Status(XmNumeric_RootBrent(&opt, &EvalAtPlan, &atB, &res, &reason), XM_PRECISION,
             "回调在 b 处失败：状态码原样传播");
    c.Check(static_cast<int>(reason) == static_cast<int>(kReasonSentinel),
            "回调在 b 处失败：不写诊断出参 reason（回调码已精确承载失败原因 ⇒ 无信息增量）"
            "（tolSrc：枚举精确相等——整数判据、容差为 0；来源：22 篇 §3.1 的 E2③ + 10 篇 §5）");

    /* ③ 回调在**迭代途中**（第 3 次及以后的求值）失败 ⇒ 同上 */
    CallPlan inLoop = {3, 0, false};
    reason = kReasonSentinel;
    c.Status(XmNumeric_RootBrent(&opt, &EvalAtPlan, &inLoop, &res, &reason), XM_PRECISION,
             "回调在迭代途中失败：状态码原样传播");
    c.Check(inLoop.calls == 3,
            "回调在迭代途中失败：失败发生在第 3 次求值（求值顺序 a → b → 迭代途中；"
            "整数判据、容差为 0；来源：Brent 核心的求值顺序（src/Numeric/Root/Brent.cpp））");
    c.Check(static_cast<int>(reason) == static_cast<int>(kReasonSentinel),
            "回调在迭代途中失败：不写诊断出参 reason（回调码已精确承载失败原因 ⇒ 无信息增量）"
            "（tolSrc：枚举精确相等——整数判据、容差为 0；来源：22 篇 §3.1 的 E2③ + 10 篇 §5）");

    /* ④ 入参校验失败（求解**尚未开始**）⇒ 无停止原因 ⇒ `reason` 不写 */
    XmRootOptions badTol = opt;
    badTol.tol = 0.0;
    reason = kReasonSentinel;
    c.Status(XmNumeric_RootBrent(&badTol, &EvalQuadratic, nullptr, &res, &reason), XM_BAD_PARAM,
             "容差非正：判坏参数（校验阶段不写 reason 的哨兵用例）");
    c.Check(static_cast<int>(reason) == static_cast<int>(kReasonSentinel),
            "入参校验失败（XM_BAD_PARAM）：不写诊断出参 reason（求解未开始 ⇒ 无停止原因）"
            "（tolSrc：枚举精确相等——整数判据、容差为 0；来源：22 篇 §3.1 的 E2③ + 10 篇 §5）");

    /* ⑤ 成功路径 ⇒ `reason` 被写，且取值落在「找到根 / 容差内近似」两类里 */
    reason = kReasonSentinel;
    c.Status(XmNumeric_RootBrent(&opt, &EvalQuadratic, nullptr, &res, &reason), XM_OK,
             "成功路径：停止原因被写");
    c.Check((reason == XM_ROOT_BRACKET_ZERO) || (reason == XM_ROOT_BRACKET_WIDTH),
            "成功路径：停止原因被写且取值合理（找到根 / 容差内近似）"
            "（tolSrc：枚举精确相等——整数判据、容差为 0；来源：include/XMath/Numeric/Root.h 的枚举定义）");

    /* ⑥ 求解阶段失败（端点同号 ⇒ 无变号）⇒ `reason` 被写为 XM_ROOT_NO_BRACKET */
    reason = kReasonSentinel;
    c.Status(XmNumeric_RootBrent(&opt, &EvalNoSignChange, nullptr, &res, &reason), XM_DOMAIN,
             "端点同号：判定义域外（求解阶段写 reason 的正例对照）");
    c.Check(reason == XM_ROOT_NO_BRACKET,
            "求解阶段失败（无变号）：停止原因被写为 XM_ROOT_NO_BRACKET"
            "（tolSrc：枚举精确相等——整数判据、容差为 0；来源：include/XMath/Numeric/Root.h 的枚举定义）");

    /* ⑦ 求解阶段失败（求值出现非有限值）⇒ `reason` 被写为 XM_ROOT_NONFINITE */
    CallPlan nanAtA = {1, 0, true};
    reason = kReasonSentinel;
    c.Status(XmNumeric_RootBrent(&opt, &EvalAtPlan, &nanAtA, &res, &reason), XM_NUMERIC,
             "端点求值出现非有限值：判数值失效（求解阶段写 reason 的正例对照）");
    c.Check(reason == XM_ROOT_NONFINITE,
            "求解阶段失败（非有限值）：停止原因被写为 XM_ROOT_NONFINITE"
            "（tolSrc：枚举精确相等——整数判据、容差为 0；来源：include/XMath/Numeric/Root.h 的枚举定义）");
}

} /* namespace */

int XmTest_NumericRoot_Run(void)
{
    xmt::Case c;
    RunBracketInvariant(c);
    RunExactRoot(c);
    RunNegPath(c);
    RunReasonContract(c);
    return c.Report("NumericRoot");
}
