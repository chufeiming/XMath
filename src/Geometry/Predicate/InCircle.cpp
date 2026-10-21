/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   InCircle.cpp
 *  模块:   geometry（L10 计算几何） / predicate（鲁棒谓词）
 *  职责:   共圆谓词 incircle 的三段实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **判据式与符号约定必须写死**（`txt/XMath/14_L10计算几何设计.md §2.3`）：
 *      判据取 Shewchuk 的 4×4 行列式；**a、b、c 逆时针时** `det > 0` ⟺ **d 严格
 *      在 abc 的外接圆内**，`det == 0` ⟺ **四点精确共圆**（退化）。
 *
 *      **共圆退化是 Delaunay 的分水岭**（14 篇 §4.7）：此时剖分不唯一 ⇒ 本层
 *      的职责是给出**精确的"共圆"结论**（而不是一个近似符号），把 tie-break
 *      交给上层按索引字典序处理。
 *
 *      **误差来源分类**（03 篇 §3.2）：d 越靠近外接圆，相消（E2）越剧烈 ⇒ 误差
 *      界随量级放大；本层如实回报，不粉饰。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/predicate（公共契约面）、geometry/internal/geometrycommon、
 *          geometry/internal/expansion
 *  导出:   XmGeometry_InCircle
 *  不变量: ① 成功路径 sign 与 cert 一致（INCONCLUSIVE ⇒ UNKNOWN）；
 *          ② 失败路径不写 out；③ 同输入两次调用结果逐位相同
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— incircle）
 *============================================================================*/
#include "XMath/Geometry/Predicate.h"

#include "Geometry/Internal/XmI_GeometryCommon.h"

#include <cmath>

namespace {

using xm::geom::Approx;
using xm::geom::ApproxAdd;
using xm::geom::ApproxMul;
using xm::geom::ApproxSub;
using xm::geom::DiffApprox;
using xm::geom::ExactCtx;
using xm::geom::Expansion;
using xm::geom::ExpansionProduct;
using xm::geom::MakeDiff;

/// 坐标布局：a(2), b(2), c(2), d(2)
constexpr int kCoordCount = 8;

/// incircle 的精确回退：展开算术求精确行列式的符号
/// @return -1 / 0 / +1 = 精确符号；2 = 不可判定
int ExactInCircle(void* ctx)
{
    ExactCtx* e = static_cast<ExactCtx*>(ctx);
    const double* c = e->coords;

    Expansion adx;
    Expansion ady;
    Expansion bdx;
    Expansion bdy;
    Expansion cdx;
    Expansion cdy;
    MakeDiff(c[0], c[6], &adx);   // a.x - d.x
    MakeDiff(c[1], c[7], &ady);   // a.y - d.y
    MakeDiff(c[2], c[6], &bdx);   // b.x - d.x
    MakeDiff(c[3], c[7], &bdy);   // b.y - d.y
    MakeDiff(c[4], c[6], &cdx);   // c.x - d.x
    MakeDiff(c[5], c[7], &cdy);   // c.y - d.y

    Expansion t;
    Expansion u;

    /* alift = adx² + ady² */
    Expansion adx2;
    Expansion ady2;
    ExpansionProduct(adx, adx, &adx2);
    ExpansionProduct(ady, ady, &ady2);
    Expansion alift;
    alift.Clear();
    alift.AddExpansion(adx2);
    alift.AddExpansion(ady2);

    /* blift = bdx² + bdy² */
    Expansion bdx2;
    Expansion bdy2;
    ExpansionProduct(bdx, bdx, &bdx2);
    ExpansionProduct(bdy, bdy, &bdy2);
    Expansion blift;
    blift.Clear();
    blift.AddExpansion(bdx2);
    blift.AddExpansion(bdy2);

    /* clift = cdx² + cdy² */
    Expansion cdx2;
    Expansion cdy2;
    ExpansionProduct(cdx, cdx, &cdx2);
    ExpansionProduct(cdy, cdy, &cdy2);
    Expansion clift;
    clift.Clear();
    clift.AddExpansion(cdx2);
    clift.AddExpansion(cdy2);

    /* m1 = bdx·cdy − cdx·bdy */
    Expansion m1;
    ExpansionProduct(bdx, cdy, &t);
    ExpansionProduct(cdx, bdy, &u);
    u.Negate();
    m1.Clear();
    m1.AddExpansion(t);
    m1.AddExpansion(u);

    /* m2 = cdx·ady − adx·cdy */
    Expansion m2;
    ExpansionProduct(cdx, ady, &t);
    ExpansionProduct(adx, cdy, &u);
    u.Negate();
    m2.Clear();
    m2.AddExpansion(t);
    m2.AddExpansion(u);

    /* m3 = adx·bdy − bdx·ady */
    Expansion m3;
    ExpansionProduct(adx, bdy, &t);
    ExpansionProduct(bdx, ady, &u);
    u.Negate();
    m3.Clear();
    m3.AddExpansion(t);
    m3.AddExpansion(u);

    /* det = alift·m1 + blift·m2 + clift·m3 */
    Expansion w1;
    Expansion w2;
    Expansion w3;
    ExpansionProduct(alift, m1, &w1);
    ExpansionProduct(blift, m2, &w2);
    ExpansionProduct(clift, m3, &w3);

    Expansion det;
    det.Clear();
    det.AddExpansion(w1);
    det.AddExpansion(w2);
    det.AddExpansion(w3);
    det.Normalize();

    e->exactOps = det.Size();
    if (det.Overflowed() || !det.AllFinite() || !det.IsConsistent()) {
        return 2;
    }
    return det.Sign();
}

}  // namespace

extern "C" {

XmStatus XmGeometry_InCircle(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c,
                              const XmPoint2* d, XmPredicateResult* out)
{
    if ((a == nullptr) || (b == nullptr) || (c == nullptr) || (d == nullptr)) {
        return XM_BAD_PARAM;
    }
    const double coords[kCoordCount] = {a->x, a->y, b->x, b->y, c->x, c->y, d->x, d->y};
    const XmStatus st = xm::geom::CheckPredicateArgs(out, coords, kCoordCount);
    if (st != XM_OK) {
        return st;
    }
    if (!xm::geom::ExponentsInRange(coords, kCoordCount)) {
        return xm::geom::ReportExpoOutOfRange(out);
    }

    /* ① 快速路径 */
    const Approx adx = DiffApprox(a->x, d->x);
    const Approx ady = DiffApprox(a->y, d->y);
    const Approx bdx = DiffApprox(b->x, d->x);
    const Approx bdy = DiffApprox(b->y, d->y);
    const Approx cdx = DiffApprox(c->x, d->x);
    const Approx cdy = DiffApprox(c->y, d->y);

    const Approx alift = ApproxAdd(ApproxMul(adx, adx), ApproxMul(ady, ady));
    const Approx blift = ApproxAdd(ApproxMul(bdx, bdx), ApproxMul(bdy, bdy));
    const Approx clift = ApproxAdd(ApproxMul(cdx, cdx), ApproxMul(cdy, cdy));

    const Approx m1 = ApproxSub(ApproxMul(bdx, cdy), ApproxMul(cdx, bdy));
    const Approx m2 = ApproxSub(ApproxMul(cdx, ady), ApproxMul(adx, cdy));
    const Approx m3 = ApproxSub(ApproxMul(adx, bdy), ApproxMul(bdx, ady));

    const Approx det = ApproxAdd(ApproxAdd(ApproxMul(alift, m1), ApproxMul(blift, m2)),
                                 ApproxMul(clift, m3));

    ExactCtx ctx;
    ctx.coords = coords;
    ctx.coordCount = kCoordCount;
    ctx.exactOps = 0;
    return xm::geom::RunPredicateStages(out, det.v, det.e, ExactInCircle, &ctx);
}

}  // extern "C"
