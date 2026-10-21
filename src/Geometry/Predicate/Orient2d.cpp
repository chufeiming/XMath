/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Orient2d.cpp
 *  模块:   geometry（L10 计算几何） / predicate（鲁棒谓词）
 *  职责:   平面定向谓词 orient2d 的三段实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **判据式与符号约定必须写死**（`txt/XMath/14_L10计算几何设计.md §2.3`）：
 *      判据取 `det = (a.x−c.x)·(b.y−c.y) − (a.y−c.y)·(b.x−c.x)`，`det > 0` ⟺ **c
 *      在 a→b 的左侧**（a→b→c 逆时针）。符号约定的反向是几何库最常见的互操作
 *      bug ⇒ 头注释与本文件同写一份，避免两处漂移。
 *
 *      **快速路径的误差界是"可证明的上界"而非经验常数**（03 篇 §3.1）：每个中间
 *      量携带绝对误差上界，按 IEEE-754 舍入模型逐级传播 ⇒ |近似值| 严格大于误差
 *      界时，近似值的符号**必**是真值的符号。
 *
 *      **精确回退与退化检测同源**：展开算术给出的精确值若恰为 0 ⇒ 三点**精确
 *      共线**（退化，是结论不是错误）；非 0 ⇒ 精确符号。两者共用同一份展开，
 *      区别只在结论的解释。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/predicate（公共契约面）、geometry/internal/geometrycommon、
 *          geometry/internal/expansion
 *  导出:   XmGeometry_Orient2d
 *  不变量: ① 成功路径 sign 与 cert 一致（INCONCLUSIVE ⇒ UNKNOWN）；
 *          ② 失败路径不写 out；③ 同输入两次调用结果逐位相同
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— orient2d）
 *============================================================================*/
#include "XMath/Geometry/Predicate.h"

#include "Geometry/Internal/XmI_GeometryCommon.h"

#include <cmath>

namespace {

using xm::geom::Approx;
using xm::geom::ApproxMul;
using xm::geom::ApproxSub;
using xm::geom::DiffApprox;
using xm::geom::ExactCtx;
using xm::geom::Expansion;
using xm::geom::ExpansionProduct;
using xm::geom::MakeDiff;

/// 坐标布局：a.x, a.y, b.x, b.y, c.x, c.y
constexpr int kCoordCount = 6;

/// orient2d 的精确回退：展开算术求精确行列式的符号
/// @return -1 / 0 / +1 = 精确符号；2 = 不可判定（容量溢出 / 自洽自检不过）
int ExactOrient2d(void* ctx)
{
    ExactCtx* e = static_cast<ExactCtx*>(ctx);
    const double* c = e->coords;

    Expansion tax;
    Expansion tby;
    Expansion tay;
    Expansion tbx;
    MakeDiff(c[0], c[4], &tax);   // a.x - c.x
    MakeDiff(c[3], c[5], &tby);   // b.y - c.y
    MakeDiff(c[1], c[5], &tay);   // a.y - c.y
    MakeDiff(c[2], c[4], &tbx);   // b.x - c.x

    Expansion p1;
    Expansion p2;
    ExpansionProduct(tax, tby, &p1);
    ExpansionProduct(tay, tbx, &p2);
    p2.Negate();

    Expansion det;
    det.Clear();
    det.AddExpansion(p1);
    det.AddExpansion(p2);
    det.Normalize();

    e->exactOps = det.Size();
    if (det.Overflowed() || !det.AllFinite() || !det.IsConsistent()) {
        return 2;
    }
    return det.Sign();
}

}  // namespace

extern "C" {

XmStatus XmGeometry_Orient2d(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c,
                              XmPredicateResult* out)
{
    if ((a == nullptr) || (b == nullptr) || (c == nullptr)) {
        return XM_BAD_PARAM;
    }
    const double coords[kCoordCount] = {a->x, a->y, b->x, b->y, c->x, c->y};
    const XmStatus st = xm::geom::CheckPredicateArgs(out, coords, kCoordCount);
    if (st != XM_OK) {
        return st;
    }
    if (!xm::geom::ExponentsInRange(coords, kCoordCount)) {
        return xm::geom::ReportExpoOutOfRange(out);
    }

    /* ① 快速路径：近似行列式 + 严格误差界 */
    const Approx tax = DiffApprox(a->x, c->x);
    const Approx tby = DiffApprox(b->y, c->y);
    const Approx tay = DiffApprox(a->y, c->y);
    const Approx tbx = DiffApprox(b->x, c->x);
    const Approx det = ApproxSub(ApproxMul(tax, tby), ApproxMul(tay, tbx));

    ExactCtx ctx;
    ctx.coords = coords;
    ctx.coordCount = kCoordCount;
    ctx.exactOps = 0;
    return xm::geom::RunPredicateStages(out, det.v, det.e, ExactOrient2d, &ctx);
}

}  // extern "C"
