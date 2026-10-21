/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Orient3d.cpp
 *  模块:   geometry（L10 计算几何） / predicate（鲁棒谓词）
 *  职责:   三维定向谓词 orient3d 的三段实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **判据式与符号约定必须写死**（`txt/XMath/14_L10计算几何设计.md §2.3`）：
 *      判据取 `det[a−d; b−d; c−d]`，`det > 0` ⟺ **d 位于平面 abc 的下方**
 *      （按 (b−a)×(c−a) 定向的法向负侧）；`det == 0` ⟺ 四点**精确共面**。
 *
 *      **误差来源必须分类回报**（03 篇 §3.2）：近共面时相消（E2）被放大 ⇒
 *      快速路径的误差界随 |adx|+|bdx|+|cdx| 等量级线性放大 ⇒ 误差界如实变大，
 *      不做"看起来很小"的粉饰。
 *
 *      **指数安全范围 [-142, 201] 统一适用**：该范围由 insphere 决定（出处：
 *      「`01_研究/02 篇 §L10`」误差保证行），本层对四个谓词统一取用（保守但
 *      一致），不按谓词分别放宽。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/predicate（公共契约面）、geometry/internal/geometrycommon、
 *          geometry/internal/expansion
 *  导出:   XmGeometry_Orient3d
 *  不变量: ① 成功路径 sign 与 cert 一致（INCONCLUSIVE ⇒ UNKNOWN）；
 *          ② 失败路径不写 out；③ 同输入两次调用结果逐位相同
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— orient3d）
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

/// 坐标布局：a(3), b(3), c(3), d(3)
constexpr int kCoordCount = 12;

/// orient3d 的精确回退：展开算术求精确行列式的符号
/// @return -1 / 0 / +1 = 精确符号；2 = 不可判定
int ExactOrient3d(void* ctx)
{
    ExactCtx* e = static_cast<ExactCtx*>(ctx);
    const double* c = e->coords;

    Expansion adx;
    Expansion ady;
    Expansion adz;
    Expansion bdx;
    Expansion bdy;
    Expansion bdz;
    Expansion cdx;
    Expansion cdy;
    Expansion cdz;
    MakeDiff(c[0], c[6], &adx);   // a.x - d.x
    MakeDiff(c[1], c[7], &ady);   // a.y - d.y
    MakeDiff(c[2], c[8], &adz);   // a.z - d.z
    MakeDiff(c[3], c[6], &bdx);   // b.x - d.x
    MakeDiff(c[4], c[7], &bdy);   // b.y - d.y
    MakeDiff(c[5], c[8], &bdz);   // b.z - d.z
    MakeDiff(c[6], c[9], &cdx);   // c.x - d.x
    MakeDiff(c[7], c[10], &cdy);  // c.y - d.y
    MakeDiff(c[8], c[11], &cdz);  // c.z - d.z

    /* m1 = bdx·cdy − cdx·bdy；m2 = cdx·ady − adx·cdy；m3 = adx·bdy − bdx·ady */
    Expansion t;
    Expansion u;
    Expansion m1;
    Expansion m2;
    Expansion m3;

    ExpansionProduct(bdx, cdy, &t);
    ExpansionProduct(cdx, bdy, &u);
    u.Negate();
    m1.Clear();
    m1.AddExpansion(t);
    m1.AddExpansion(u);

    ExpansionProduct(cdx, ady, &t);
    ExpansionProduct(adx, cdy, &u);
    u.Negate();
    m2.Clear();
    m2.AddExpansion(t);
    m2.AddExpansion(u);

    ExpansionProduct(adx, bdy, &t);
    ExpansionProduct(bdx, ady, &u);
    u.Negate();
    m3.Clear();
    m3.AddExpansion(t);
    m3.AddExpansion(u);

    /* det = adz·m1 + bdz·m2 + cdz·m3 */
    Expansion w1;
    Expansion w2;
    Expansion w3;
    ExpansionProduct(adz, m1, &w1);
    ExpansionProduct(bdz, m2, &w2);
    ExpansionProduct(cdz, m3, &w3);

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

XmStatus XmGeometry_Orient3d(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c,
                              const XmPoint3* d, XmPredicateResult* out)
{
    if ((a == nullptr) || (b == nullptr) || (c == nullptr) || (d == nullptr)) {
        return XM_BAD_PARAM;
    }
    const double coords[kCoordCount] = {a->x, a->y, a->z, b->x, b->y, b->z,
                                        c->x, c->y, c->z, d->x, d->y, d->z};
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
    const Approx adz = DiffApprox(a->z, d->z);
    const Approx bdx = DiffApprox(b->x, d->x);
    const Approx bdy = DiffApprox(b->y, d->y);
    const Approx bdz = DiffApprox(b->z, d->z);
    const Approx cdx = DiffApprox(c->x, d->x);
    const Approx cdy = DiffApprox(c->y, d->y);
    const Approx cdz = DiffApprox(c->z, d->z);

    const Approx m1 = ApproxSub(ApproxMul(bdx, cdy), ApproxMul(cdx, bdy));
    const Approx m2 = ApproxSub(ApproxMul(cdx, ady), ApproxMul(adx, cdy));
    const Approx m3 = ApproxSub(ApproxMul(adx, bdy), ApproxMul(bdx, ady));
    const Approx det = ApproxAdd(ApproxAdd(ApproxMul(adz, m1), ApproxMul(bdz, m2)),
                                 ApproxMul(cdz, m3));

    ExactCtx ctx;
    ctx.coords = coords;
    ctx.coordCount = kCoordCount;
    ctx.exactOps = 0;
    return xm::geom::RunPredicateStages(out, det.v, det.e, ExactOrient3d, &ctx);
}

}  // extern "C"
