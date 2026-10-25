/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Events.cpp
 *  模块:   numeric（L6 数值方法） / ode（事件定位）
 *  职责:   事件函数零点的步内定位（Brent 求根 + 稠密输出）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 事件定位复用求根内核，不另写一套迭代**：事件时刻就是 g(t) = 0 的
 *      根，且 g 在步内的取值来自稠密输出 ⇒ 直接用层内的 Brent 核心（维持区间
 *      不变量 ⇒ 根必在括号内）⇒ 事件时刻的**位置误差有真上界**（括号宽的一半），
 *      与 10 篇 §4.5 的求根族同一条纪律。
 *
 *      **R2 定位精度按步长的相对量给**：事件时刻的实际精度同时受「括号收敛」
 *      与「稠密输出本身的插值误差」限制，后者是 O(h⁴) 的离散化误差、不可认证
 *      ⇒ 本实现只把括号收敛到步长的 1e-8 相对量，**不**宣称事件时刻的绝对精度。
 *
 *      **R3 只认符号变化**：切向零点（不变号）不会被检出，这是 10 篇 §4.6 的
 *      明确限制，头注释已声明 ⇒ 库内不再做额外的切向零点搜索。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/ode、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::LocateEvent
 *  不变量: 输出时刻落在稠密输出所覆盖的步内
 *  线程:   reentrant（上下文由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O604：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：加分量数上界判红（步内状态
 *                      缓冲 `y(n)` ⇒ 分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上，25 篇 §3）
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_WORK_ELEMS（唯一公共定义点 numeric/chebyshev）
 *                      ⇒ 只留一份数字；并按裁定二订正「分配失败不可达」措辞
 *                      （① **不承诺**字面返回 XM_OOM）
 *      2026-10-25  rev4  W-N6a（22 篇 §3.1 P2 型整改）：稠密输出状态新增求值工作区
 *                      ⇒ `OdeDenseEval` 的状态入参由 `const void*` 改为 `void*`，
 *                      本文件的 `EventCtx::dense` / `LocateEvent` 同步改为 `void*`
 *                      （**只放宽 const，未改签名形态**；22 篇 §3.1 要求「写调用方
 *                      出参」排在最后一个可能失败点之后 ⇒ 工作区必须可写）
 *============================================================================*/

#include "XMath/Numeric/Ode.h"

#include <cmath>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"


namespace xm {
namespace numeric {

namespace {

/// 事件定位的上下文
struct EventCtx {
    void* dense;        ///< 稠密输出状态（**可写**：求值会用到状态自带的工作区）
    XmOdeEventFn event;  ///< 事件函数
    void* ud;            ///< 事件函数上下文
    int64_t n;           ///< 分量数
    std::vector<double> y; ///< 步内插值出的状态（长度 n）
};

/// 一元事件函数：g(t) = event(t, y_dense(t))
XmStatus EventScalar(double t, void* ud, double* g)
{
    EventCtx* ctx = static_cast<EventCtx*>(ud);
    const XmStatus st = OdeDenseEval(ctx->dense, t, ctx->y.data());
    if (st != XM_OK) {
        return st;
    }
    return ctx->event(t, ctx->y.data(), ctx->n, g, ctx->ud);
}

} /* namespace */

XmStatus LocateEvent(void* dense, XmOdeEventFn event, void* ud, int64_t n, double* time)
{
    if ((dense == nullptr) || (event == nullptr) || (time == nullptr) || (n < 1)) {
        return XM_BAD_PARAM;
    }
    /* D-45 ①「有界分配」：步内插值出的状态缓冲 `y(n)` 是 O(n) ⇒ 上界先判红
     * ⇒ 分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上（25 篇 §3）。本入口的唯一调用方是
     * `XmNumeric_SolveOde`（那里已按 7n 判过一次），此处是纵深防御。 */
    if (n > XM_NUMERIC_MAX_WORK_ELEMS) {
        return XM_BAD_PARAM;
    }
    const OdeDenseState* s = static_cast<const OdeDenseState*>(dense);
    if ((s->y0 == nullptr) || (s->h == 0.0)) {
        return XM_BAD_PARAM;
    }
    double ta = s->t0;
    double tb = s->t0 + s->h;
    if (tb < ta) {
        const double tmp = ta;
        ta = tb;
        tb = tmp;
    }
    EventCtx ctx;
    ctx.dense = dense;
    ctx.event = event;
    ctx.ud = ud;
    ctx.n = n;
    ctx.y.assign(static_cast<size_t>(n), 0.0);

    /* 括号收敛到步长的 1e-8 相对量（见盒式头 R2：插值本身的误差不可认证） */
    const double span = tb - ta;
    const double tol = 1.0e-8 * ((span > 0.0) ? span : 1.0);
    BrentOutcome outcome = {};
    const XmStatus st = BrentSolve(&EventScalar, &ctx, ta, tb, tol, 100, &outcome);
    if (st != XM_OK) {
        return st;
    }
    *time = outcome.root;
    return XM_OK;
}

} /* namespace numeric */
} /* namespace xm */
