/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   InSphere.cpp
 *  模块:   geometry（L10 计算几何） / predicate（鲁棒谓词）
 *  职责:   共球谓词 insphere 的三段实现（5×5 外接球行列式）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **判据式与符号约定必须写死**（`txt/XMath/14_L10计算几何设计.md §2.3`）：
 *      判据取 5×5 行列式 `det[x y z (x²+y²+z²) 1]`（行序 a、b、c、d、e）；
 *      **当 det[a−d; b−d; c−d] > 0（a、b、c、d 正定向）时**，`sign > 0` ⟺ **e
 *      严格在 abcd 的外接球内**，`sign < 0` ⟺ 在球外，`sign == 0` ⟺ **五点精确
 *      共球**（退化）。符号约定的反向是几何库最常见的互操作 bug ⇒ 头注释与本
 *      文件同写一份，避免两处漂移。
 *
 *      **判据的代数式必须是"平移 + 4×4 提升"的那一个**（本实现用
 *      `D = |A|²·det3(B,C,E) − |B|²·det3(A,C,E) + |C|²·det3(A,B,E) −
 *      |E|²·det3(A,B,C)`，其中 A = a−d、B = b−d、C = c−d、E = e−d）：该式由
 *      5×5 行列式**按最后一列（全 1）拉普拉斯展开**后平移到 d 得到，**与 5×5
 *      的定义严格相等**（已用 MPFR 的"字面 5×5 行列式"参照逐例对账，见
 *      `tests/Unit/Geometry/Reference/`）。此前实现曾误用"点积 × 叉积分量"的
 *      混合式，该式**不是** 5×5 行列式（五点共球时它取不到零）⇒ 已改正。
 *
 *      **指数安全范围 [-142, 201] 由本谓词决定**（出处：「`01_研究/02 篇 §L10`」
 *      误差保证行，明确注明"该范围由 insphere 决定"）⇒ 本层四个谓词统一取用该
 *      范围（保守但一致），并在头注释写明来源。
 *
 *      **本谓词是本层算术压力的上限**：5×5 行列式的项是**五次齐次** ⇒ 精确回退
 *      的展开规模显著大于其余三谓词（|A|² 是三个平方之和、det3 是六个三因子积
 *      之和，两者再相乘）⇒ 展开容量取 1024（见 `Internal/XmI_Expansion.h`）。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/predicate（公共契约面）、geometry/internal/geometrycommon、
 *          geometry/internal/expansion
 *  导出:   XmGeometry_InSphere
 *  不变量: ① 成功路径 sign 与 cert 一致（INCONCLUSIVE ⇒ UNKNOWN）；
 *          ② 失败路径不写 out；③ 同输入两次调用结果逐位相同
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— insphere）
 *      2026-10-21  rev2  改正判据式：改用与 5×5 定义严格相等的"平移 + 提升"式
 *                      （原混合式在五点共球时不取零，与文档的判据定义不符）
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

/// 坐标布局：a(3), b(3), c(3), d(3), e(3)
constexpr int kCoordCount = 15;

/// 三维向量的**近似**表示（各分量自带绝对误差上界）
struct A3 {
    Approx x;  ///< 第一分量
    Approx y;  ///< 第二分量
    Approx z;  ///< 第三分量
};

/// 三维向量的**精确**表示（各分量是展开）
struct E3 {
    Expansion x;  ///< 第一分量
    Expansion y;  ///< 第二分量
    Expansion z;  ///< 第三分量
};

/// 3×3 行列式（近似）：det[u; v; w] = u·(v×w)
/// @note 展开式与 3×3 的代数定义一致：u_x(v_y w_z − v_z w_y) − u_y(v_x w_z − v_z w_x)
///       + u_z(v_x w_y − v_y w_x) ⇒ 误差按 Approx 的规则逐级传播。
Approx Det3(const A3& u, const A3& v, const A3& w)
{
    const Approx t1 = ApproxSub(ApproxMul(v.y, w.z), ApproxMul(v.z, w.y));
    const Approx t2 = ApproxSub(ApproxMul(v.x, w.z), ApproxMul(v.z, w.x));
    const Approx t3 = ApproxSub(ApproxMul(v.x, w.y), ApproxMul(v.y, w.x));
    return ApproxAdd(ApproxSub(ApproxMul(u.x, t1), ApproxMul(u.y, t2)), ApproxMul(u.z, t3));
}

/// 向量的平方长度（近似）：|u|² = u_x² + u_y² + u_z²
Approx Norm2(const A3& u)
{
    return ApproxAdd(ApproxAdd(ApproxMul(u.x, u.x), ApproxMul(u.y, u.y)), ApproxMul(u.z, u.z));
}

/// 精确地把 a·b 并入 acc（可选取负）；每次并入后立即归一 ⇒ 规模受控
void AddProduct(Expansion* acc, const Expansion& a, const Expansion& b, bool negate)
{
    Expansion p;
    ExpansionProduct(a, b, &p);
    if (negate) {
        p.Negate();
    }
    acc->AddExpansion(p);
}

/// 3×3 行列式（精确）：det[u; v; w] = u·(v×w)
/// @note 每一项都是**精确**的乘积（展开 × 展开）⇒ 结果是 5×5 行列式的一个精确
///       组成部分，不含任何近似。
void Det3(const E3& u, const E3& v, const E3& w, Expansion* out)
{
    Expansion t1;  ///< v_y·w_z − v_z·w_y
    Expansion t2;  ///< v_x·w_z − v_z·w_x
    Expansion t3;  ///< v_x·w_y − v_y·w_x
    t1.Clear();
    t2.Clear();
    t3.Clear();
    AddProduct(&t1, v.y, w.z, false);
    AddProduct(&t1, v.z, w.y, true);
    AddProduct(&t2, v.x, w.z, false);
    AddProduct(&t2, v.z, w.x, true);
    AddProduct(&t3, v.x, w.y, false);
    AddProduct(&t3, v.y, w.x, true);

    out->Clear();
    AddProduct(out, u.x, t1, false);
    AddProduct(out, u.y, t2, true);
    AddProduct(out, u.z, t3, false);
}

/// 精确的平方长度：|u|² = u_x² + u_y² + u_z²
void Norm2(const E3& u, Expansion* out)
{
    out->Clear();
    AddProduct(out, u.x, u.x, false);
    AddProduct(out, u.y, u.y, false);
    AddProduct(out, u.z, u.z, false);
}

/// insphere 的精确回退：展开算术求 5×5 行列式的精确符号
/// @return -1 / 0 / +1 = 精确符号；2 = 不可判定（容量溢出 / 自洽自检不过）
int ExactInSphere(void* ctx)
{
    ExactCtx* e = static_cast<ExactCtx*>(ctx);
    const double* c = e->coords;

    E3 a;  ///< A = a − d
    E3 b;  ///< B = b − d
    E3 cc;  ///< C = c − d
    E3 ee;  ///< E = e − d
    MakeDiff(c[0], c[9], &a.x);
    MakeDiff(c[1], c[10], &a.y);
    MakeDiff(c[2], c[11], &a.z);
    MakeDiff(c[3], c[9], &b.x);
    MakeDiff(c[4], c[10], &b.y);
    MakeDiff(c[5], c[11], &b.z);
    MakeDiff(c[6], c[9], &cc.x);
    MakeDiff(c[7], c[10], &cc.y);
    MakeDiff(c[8], c[11], &cc.z);
    MakeDiff(c[12], c[9], &ee.x);
    MakeDiff(c[13], c[10], &ee.y);
    MakeDiff(c[14], c[11], &ee.z);

    /* D = |A|²·det3(B,C,E) − |B|²·det3(A,C,E) + |C|²·det3(A,B,E) − |E|²·det3(A,B,C) */
    Expansion na;
    Expansion nb;
    Expansion nc;
    Expansion ne;
    Expansion d1;
    Expansion d2;
    Expansion d3;
    Expansion d4;
    Norm2(a, &na);
    Norm2(b, &nb);
    Norm2(cc, &nc);
    Norm2(ee, &ne);
    Det3(b, cc, ee, &d1);
    Det3(a, cc, ee, &d2);
    Det3(a, b, ee, &d3);
    Det3(a, b, cc, &d4);

    Expansion det;
    det.Clear();
    AddProduct(&det, na, d1, false);
    AddProduct(&det, nb, d2, true);
    AddProduct(&det, nc, d3, false);
    AddProduct(&det, ne, d4, true);
    det.Normalize();

    e->exactOps = det.Size();
    if (det.Overflowed() || !det.AllFinite() || !det.IsConsistent()) {
        return 2;
    }
    return det.Sign();
}

}  // namespace

extern "C" {

XmStatus XmGeometry_InSphere(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c,
                              const XmPoint3* d, const XmPoint3* e, XmPredicateResult* out)
{
    if ((a == nullptr) || (b == nullptr) || (c == nullptr) || (d == nullptr) ||
        (e == nullptr)) {
        return XM_BAD_PARAM;
    }
    const double coords[kCoordCount] = {a->x, a->y, a->z, b->x, b->y, b->z, c->x,
                                        c->y, c->z, d->x, d->y, d->z, e->x, e->y, e->z};
    const XmStatus st = xm::geom::CheckPredicateArgs(out, coords, kCoordCount);
    if (st != XM_OK) {
        return st;
    }
    if (!xm::geom::ExponentsInRange(coords, kCoordCount)) {
        return xm::geom::ReportExpoOutOfRange(out);
    }

    /* ① 快速路径：平移到 d 后的 5×5 行列式（与精确路径同构） */
    const A3 av{DiffApprox(a->x, d->x), DiffApprox(a->y, d->y), DiffApprox(a->z, d->z)};
    const A3 bv{DiffApprox(b->x, d->x), DiffApprox(b->y, d->y), DiffApprox(b->z, d->z)};
    const A3 cv{DiffApprox(c->x, d->x), DiffApprox(c->y, d->y), DiffApprox(c->z, d->z)};
    const A3 ev{DiffApprox(e->x, d->x), DiffApprox(e->y, d->y), DiffApprox(e->z, d->z)};

    const Approx det = ApproxAdd(
        ApproxSub(ApproxMul(Norm2(av), Det3(bv, cv, ev)),
                  ApproxMul(Norm2(bv), Det3(av, cv, ev))),
        ApproxSub(ApproxMul(Norm2(cv), Det3(av, bv, ev)),
                  ApproxMul(Norm2(ev), Det3(av, bv, cv))));

    ExactCtx ctx;
    ctx.coords = coords;
    ctx.coordCount = kCoordCount;
    ctx.exactOps = 0;
    return xm::geom::RunPredicateStages(out, det.v, det.e, ExactInSphere, &ctx);
}

}  // extern "C"
