/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   VerifyBench.cpp
 *  模块:   bench（基准 harness） / verify（横切-V 可验证计算层基准）
 *  职责:   B-21 的球算术 / 区间算术基准
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **B-21 的第二个量「包围盒收缩率」是可算的**：18 篇 §2 写「ns/op + **包围盒
 *      收缩率**」⇒ 收缩率定义为 **1 − 结果宽度 / 朴素宽度**，其中
 *      球算术取「直径 = 2 × 半径」、区间算术取「宽度 = hi − lo」，朴素宽度 = 两个操作数
 *      宽度之和 ⇒ **0 = 与朴素包围盒等宽（没有收缩）**、**正 = 收缩**。
 *      ★ **收缩率可以为负（= 膨胀），这是如实读数**：区间乘法的结果宽度是**四个端点
 *      乘积的跨度**，它与「两个宽度之和」的关系**不是恒等** —— 两个区间**都远离零**时
 *      跨度可以**远大于**宽度之和（例：`[0,10] × [0,10]` ⇒ 结果宽度 **100**、朴素宽度
 *      **20** ⇒ 收缩率 **−4**）⇒ ⇒ **负值不是缺陷，是这类运算的真实代价** ⇒ 读数原样
 *      给出并在说明行里写明口径，**不粉饰、不裁剪**。
 *
 *      **每个入口都带 `XmCertResult` 出参**：球/区间算术是**判定类**入口（16 篇 §4.4
 *      的复合出参）⇒ 基准必须**真的传**这个出参，否则测的是"少传一个出参"的另一条
 *      路径 ⇒ 可判定性的开销（写 `cert` / `err`）**计入**测量（不藏起来）。
 *
 *      **失败即不出读数**：任一次调用返回非 `XM_OK` ⇒ 该族**不进报告表**，只登记
 *      说明行（`BenchHarness.h` 的「失败即不出读数」纪律）⇒ 宁可少一行，不要假一行。
 *
 *      **每个入口都带 `XmCertResult` 出参**：球/区间算术是**判定类**入口（16 篇 §4.4
 *      的复合出参）⇒ 基准必须**真的传**这个出参，否则测的是"少传一个出参"的另一条
 *      路径 ⇒ 可判定性的开销（写 `cert` / `err`）**计入**测量（不藏起来）。
 *------------------------------------------------------------------------------
 *  依赖:   bench/BenchHarness.h、bench/BenchSuites.h、XMath/Verify/{Ball,Interval}.h（横切-V）
 *  导出:   xmbench::runVerifyBench
 *  不变量: ① stdout 无输出；② 无文件作用域可变状态；③ 失败只登记说明行、不产出读数
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（B-21 球算术 / 区间算术）
 *============================================================================*/

#include "XMath/Verify/Ball.h"
#include "XMath/Verify/Interval.h"

#include "BenchHarness.h"
#include "BenchSuites.h"

#include <cstdint>

namespace xmbench {
namespace {

/// 球加法：返回 ns/op（失败返回 -1）；收缩率写入 shrinkOut
double measureBallAdd(const XmBall& a, const XmBall& b, double* shrinkOut)
{
    XmCertResult res{};
    res.structSize = static_cast<uint32_t>(sizeof(XmCertResult));
    XmBall out{};
    Sink sink;
    int64_t bad = 0;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            if (XmVerify_BallAdd(&a, &b, &out, &res) != XM_OK) {
                ++bad;
                continue;
            }
            sink.add(out.center);
        }
    };
    const double ns = bestPerOpNs(fn);
    if (bad != 0) {
        return -1.0;
    }
    const double naive = a.radius + b.radius;
    *shrinkOut = (naive > 0.0) ? (1.0 - (out.radius / naive)) : 0.0;
    return ns;
}

/// 球乘法：返回 ns/op（失败返回 -1）；收缩率写入 shrinkOut
double measureBallMul(const XmBall& a, const XmBall& b, double* shrinkOut)
{
    XmCertResult res{};
    res.structSize = static_cast<uint32_t>(sizeof(XmCertResult));
    XmBall out{};
    Sink sink;
    int64_t bad = 0;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            if (XmVerify_BallMul(&a, &b, &out, &res) != XM_OK) {
                ++bad;
                continue;
            }
            sink.add(out.center);
        }
    };
    const double ns = bestPerOpNs(fn);
    if (bad != 0) {
        return -1.0;
    }
    const double naive = a.radius + b.radius;
    *shrinkOut = (naive > 0.0) ? (1.0 - (out.radius / naive)) : 0.0;
    return ns;
}

/// 区间加法：返回 ns/op（失败返回 -1）；收缩率写入 shrinkOut
double measureIntervalAdd(const XmInterval& a, const XmInterval& b, double* shrinkOut)
{
    XmCertResult res{};
    res.structSize = static_cast<uint32_t>(sizeof(XmCertResult));
    XmInterval out{};
    Sink sink;
    int64_t bad = 0;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            if (XmVerify_IntervalAdd(&a, &b, &out, &res) != XM_OK) {
                ++bad;
                continue;
            }
            sink.add(out.lo);
        }
    };
    const double ns = bestPerOpNs(fn);
    if (bad != 0) {
        return -1.0;
    }
    const double naive = (a.hi - a.lo) + (b.hi - b.lo);
    *shrinkOut = (naive > 0.0) ? (1.0 - ((out.hi - out.lo) / naive)) : 0.0;
    return ns;
}

/// 区间乘法：返回 ns/op（失败返回 -1）；收缩率写入 shrinkOut
double measureIntervalMul(const XmInterval& a, const XmInterval& b, double* shrinkOut)
{
    XmCertResult res{};
    res.structSize = static_cast<uint32_t>(sizeof(XmCertResult));
    XmInterval out{};
    Sink sink;
    int64_t bad = 0;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            if (XmVerify_IntervalMul(&a, &b, &out, &res) != XM_OK) {
                ++bad;
                continue;
            }
            sink.add(out.lo);
        }
    };
    const double ns = bestPerOpNs(fn);
    if (bad != 0) {
        return -1.0;
    }
    const double naive = (a.hi - a.lo) + (b.hi - b.lo);
    *shrinkOut = (naive > 0.0) ? (1.0 - ((out.hi - out.lo) / naive)) : 0.0;
    return ns;
}

}  // namespace

void runVerifyBench(Report& rep)
{
    /* 操作数固定（跨机器可复现）：球心与半径取二进制友好值 */
    const XmBall ba{1.0, 0.125};
    const XmBall bb{-0.5, 0.0625};
    const XmInterval ia{0.5, 1.5};
    const XmInterval ib{-1.0, -0.25};

    double shrink = 0.0;

    double ns = measureBallAdd(ba, bb, &shrink);
    if (ns > 0.0) {
        rep.addTime("B-21", "ball_add", ns);
        rep.addMetric("B-21", "ball_add_shrink", shrink, "ratio");
    } else {
        rep.addNote("B-21 ball_add：调用失败 ⇒ 未出读数");
    }

    ns = measureBallMul(ba, bb, &shrink);
    if (ns > 0.0) {
        rep.addTime("B-21", "ball_mul", ns);
        rep.addMetric("B-21", "ball_mul_shrink", shrink, "ratio");
    } else {
        rep.addNote("B-21 ball_mul：调用失败 ⇒ 未出读数");
    }

    ns = measureIntervalAdd(ia, ib, &shrink);
    if (ns > 0.0) {
        rep.addTime("B-21", "interval_add", ns);
        rep.addMetric("B-21", "interval_add_shrink", shrink, "ratio");
    } else {
        rep.addNote("B-21 interval_add：调用失败 ⇒ 未出读数");
    }

    ns = measureIntervalMul(ia, ib, &shrink);
    if (ns > 0.0) {
        rep.addTime("B-21", "interval_mul", ns);
        rep.addMetric("B-21", "interval_mul_shrink", shrink, "ratio");
        rep.addNote("B-21 interval_mul_shrink：**可能为负（= 膨胀），这是如实读数** —— "
                    "区间乘法的结果宽度是**四个端点乘积的跨度**，与「两个宽度之和」没有恒等"
                    "关系：两个区间都远离零时跨度可**远大于**宽度之和（例：`[0,10] × [0,10]` ⇒ "
                    "结果宽度 100、朴素宽度 20 ⇒ 收缩率 −4）");
    } else {
        rep.addNote("B-21 interval_mul：调用失败 ⇒ 未出读数");
    }

    rep.addNote("B-21：收缩率口径 = **1 − 结果宽度 / 朴素宽度**（0 = 与朴素包围盒等宽、"
                "正 = 收缩、负 = 膨胀）；球算术取直径 2×半径，区间算术取宽度 hi−lo");
}

}  // namespace xmbench
