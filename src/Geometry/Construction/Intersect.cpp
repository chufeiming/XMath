/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Intersect.cpp
 *  模块:   geometry（L10 计算几何） / construction（鲁棒构造）
 *  职责:   线段 / 射线求交（判定精确、坐标近似）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **判据精度与构造精度分开承诺**（`txt/XMath/14_L10计算几何设计.md §4.9`）：
 *      "两条线段是否相交"这个**判定**由本层的展开算术给出（精确）；交点**坐标**
 *      由普通浮点公式给出（近似），其误差由 `XmErrBound` 如实回报。
 *
 *      **为什么不用浮点叉积做判定**：叉积 `d1×d2` 在近平行时会发生**强烈消去** ⇒
 *      浮点值可能正也可能负，符号会错 ⇒ "不相交"被判成"相交"（或反之）⇒ 本层
 *      用展开算术求叉积的**精确符号**（与谓词内核同源），判据因此是精确的。
 *
 *      **退化形态必须显式区分**：两线段共线且重叠 ⇒ 交点不唯一，返回
 *      `XM_INTERSECT_COLLINEAR` 而**不**给一个任意的点（给一个点就是在编造）；
 *      共线但**只碰一个点** ⇒ 交点唯一且就是某个输入端点（坐标精确）⇒ 返回
 *      `XM_INTERSECT_POINT`。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/intersect（公共契约面）、geometry/internal/geometrycommon
 *          （展开算术基元与精确叉积）
 *  导出:   XmGeometry_SegmentIntersect、XmGeometry_RayIntersect
 *  不变量: ① kind == XM_INTERSECT_POINT 时 t / u / point 有效；② 失败路径不写
 *          out（22 篇 §3.1）；③ 交点坐标恒为**近似值**（误差见 out->err）
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 求交）
 *============================================================================*/
#include "XMath/Geometry/Intersect.h"

#include "Geometry/Internal/XmI_GeometryCommon.h"

#include <cmath>
#include <cstdint>
#include <limits>

namespace {

using xm::geom::Expansion;

/// 单位舍入（E1 舍入因子）
constexpr double kUnit = xm::geom::kUnitRoundoff;

/// 精确差（两个 double 的差）
void DiffExp(double a, double b, Expansion* out)
{
    xm::geom::MakeDiff(a, b, out);
}

/// 单分量展开
void SingleExp(double v, Expansion* out)
{
    xm::geom::SetSingleExpansion(v, out);
}

/// 点是否**位型相同**
bool SamePoint(const XmPoint2& a, const XmPoint2& b)
{
    return (xm::geom::TotalOrderKey(a.x) == xm::geom::TotalOrderKey(b.x)) &&
           (xm::geom::TotalOrderKey(a.y) == xm::geom::TotalOrderKey(b.y));
}

/// 点是否落在轴对齐包围盒内（只比较输入坐标 ⇒ 精确）
bool InBox(const XmPoint2& p, const XmPoint2& a, const XmPoint2& b)
{
    const double lox = (a.x < b.x) ? a.x : b.x;
    const double hix = (a.x < b.x) ? b.x : a.x;
    const double loy = (a.y < b.y) ? a.y : b.y;
    const double hiy = (a.y < b.y) ? b.y : a.y;
    return (p.x >= lox) && (p.x <= hix) && (p.y >= loy) && (p.y <= hiy);
}

/// 装填求交结果
void Fill(XmIntersectResult* out, XmIntersectKind kind, double t, double u, const XmPoint2& point,
          double errAbs, XmCert cert)
{
    out->kind = kind;
    out->t = t;
    out->u = u;
    out->point = point;
    out->err.abs = errAbs;
    out->err.rel = 0.0;
    out->cert = cert;
}

/// 参数 t 的绝对误差上界（一次项传播：分子的舍入 + 分母的舍入 + 除法）
double ErrOfT(double t, double numScale, double denAbs, double errNum, double errDen)
{
    if (!(denAbs > 0.0)) {
        return numScale;
    }
    return ((errNum + (std::fabs(t) * errDen)) / denAbs) + (kUnit * std::fabs(t));
}

/// 交点坐标的绝对误差上界（t 的误差沿方向向量放大 + 一次加法的舍入）
double ErrOfPoint(double errT, double t, double dirLen, double coordScale)
{
    return (errT * dirLen) + (kUnit * (coordScale + (std::fabs(t) * dirLen)));
}

}  // namespace

extern "C" {

XmStatus XmGeometry_SegmentIntersect(const XmPoint2* p0, const XmPoint2* p1, const XmPoint2* q0,
                                      const XmPoint2* q1, XmIntersectResult* out)
{
    if ((p0 == nullptr) || (p1 == nullptr) || (q0 == nullptr) || (q1 == nullptr) ||
        (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmIntersectResult))) {
        return XM_BAD_PARAM;
    }
    const double coords[8] = {p0->x, p0->y, p1->x, p1->y, q0->x, q0->y, q1->x, q1->y};
    for (int i = 0; i < 8; ++i) {
        if (!Xm_IsFinite(coords[i])) {
            return XM_BAD_PARAM;
        }
    }

    /* ① 精确差向量（差值本身在双精度下不总是可表示 ⇒ 用展开算术保精确） */
    Expansion d1x;
    Expansion d1y;
    Expansion d2x;
    Expansion d2y;
    Expansion rx;
    Expansion ry;
    DiffExp(p1->x, p0->x, &d1x);
    DiffExp(p1->y, p0->y, &d1y);
    DiffExp(q1->x, q0->x, &d2x);
    DiffExp(q1->y, q0->y, &d2y);
    DiffExp(q0->x, p0->x, &rx);
    DiffExp(q0->y, p0->y, &ry);

    const bool pIsPoint = SamePoint(*p0, *p1);
    const bool qIsPoint = SamePoint(*q0, *q1);

    /* ② 退化：两条线段都退化为点 */
    if (pIsPoint && qIsPoint) {
        if (SamePoint(*p0, *q0)) {
            Fill(out, XM_INTERSECT_POINT, 0.0, 0.0, *p0, 0.0, XM_CERT_EXACT);
        } else {
            Fill(out, XM_INTERSECT_NONE, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
        }
        return XM_OK;
    }

    /* ③ 退化：第一条退化为点（按点处理：与另一线段相交当且仅当该点在其上） */
    if (pIsPoint || qIsPoint) {
        const XmPoint2& pt = pIsPoint ? *p0 : *q0;
        const XmPoint2& a = pIsPoint ? *q0 : *p0;
        const XmPoint2& b = pIsPoint ? *q1 : *p1;
        Expansion ex;
        Expansion ey;
        Expansion sx;
        Expansion sy;
        DiffExp(pt.x, a.x, &ex);
        DiffExp(pt.y, a.y, &ey);
        DiffExp(b.x, a.x, &sx);
        DiffExp(b.y, a.y, &sy);
        Expansion cr;
        xm::geom::ExactCross(ex, ey, sx, sy, &cr);
        if (cr.Overflowed() || !cr.IsConsistent()) {
            return XM_PRECISION;
        }
        if (cr.Sign() != 0) {
            Fill(out, XM_INTERSECT_NONE, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
            return XM_OK;
        }
        if (!InBox(pt, a, b)) {
            Fill(out, XM_INTERSECT_NONE, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
            return XM_OK;
        }
        const double dx = b.x - a.x;
        const double dy = b.y - a.y;
        const double den = (dx * dx) + (dy * dy);
        double u = 0.0;
        if (den > 0.0) {
            u = (((pt.x - a.x) * dx) + ((pt.y - a.y) * dy)) / den;
        }
        const double t = pIsPoint ? 0.0 : u;
        const double uu = pIsPoint ? u : 0.0;
        Fill(out, XM_INTERSECT_POINT, t, uu, pt, 0.0, XM_CERT_EXACT);
        return XM_OK;
    }

    /* ④ 一般情形：den = d1 × d2（精确符号） */
    Expansion den;
    xm::geom::ExactCross(d1x, d1y, d2x, d2y, &den);
    if (den.Overflowed() || !den.IsConsistent()) {
        return XM_PRECISION;
    }
    if (den.Sign() == 0) {
        /* ⑤ 平行：判是否共线（r × d1 的精确符号） */
        Expansion cr;
        xm::geom::ExactCross(rx, ry, d1x, d1y, &cr);
        if (cr.Overflowed() || !cr.IsConsistent()) {
            return XM_PRECISION;
        }
        if (cr.Sign() != 0) {
            Fill(out, XM_INTERSECT_NONE, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
            return XM_OK;
        }
        /* 共线：投影到主轴上比较区间（只比较输入坐标 ⇒ 精确） */
        const bool useX = (std::fabs(d1x.ToDouble()) >= std::fabs(d1y.ToDouble()));
        const double a0 = useX ? p0->x : p0->y;
        const double a1 = useX ? p1->x : p1->y;
        const double b0 = useX ? q0->x : q0->y;
        const double b1 = useX ? q1->x : q1->y;
        const double lo1 = (a0 < a1) ? a0 : a1;
        const double hi1 = (a0 < a1) ? a1 : a0;
        const double lo2 = (b0 < b1) ? b0 : b1;
        const double hi2 = (b0 < b1) ? b1 : b0;
        const double lo = (lo1 > lo2) ? lo1 : lo2;
        const double hi = (hi1 < hi2) ? hi1 : hi2;
        if (lo > hi) {
            Fill(out, XM_INTERSECT_NONE, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
            return XM_OK;
        }
        if (lo < hi) {
            /* 交是一段 ⇒ 交点不唯一 */
            Fill(out, XM_INTERSECT_COLLINEAR, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
            return XM_OK;
        }
        /* 只碰一个点 ⇒ 交点唯一且是某个输入端点（坐标精确） */
        const XmPoint2* shared = nullptr;
        if (a0 == lo) {
            shared = p0;
        } else if (a1 == lo) {
            shared = p1;
        } else if (b0 == lo) {
            shared = q0;
        } else {
            shared = q1;
        }
        Fill(out, XM_INTERSECT_POINT, 0.0, 0.0, *shared, 0.0, XM_CERT_EXACT);
        return XM_OK;
    }

    /* ⑥ 非平行：numT = r × d2（t 的分子）、numU = r × d1（u 的分子） */
    Expansion numT;
    Expansion numU;
    xm::geom::ExactCross(rx, ry, d2x, d2y, &numT);
    xm::geom::ExactCross(rx, ry, d1x, d1y, &numU);
    if (numT.Overflowed() || numU.Overflowed() || !numT.IsConsistent() || !numU.IsConsistent()) {
        return XM_PRECISION;
    }
    const int sDen = den.Sign();
    const int sNumT = numT.Sign();
    const int sNumU = numU.Sign();
    const int sNumTMinusDen = xm::geom::ExactCompare(numT, den);
    const int sNumUMinusDen = xm::geom::ExactCompare(numU, den);
    if ((sNumTMinusDen == 2) || (sNumUMinusDen == 2)) {
        return XM_PRECISION;
    }
    const bool tIn = (sNumT == 0) || (sNumT == sDen);
    const bool tLe = (sNumTMinusDen == 0) || (sNumTMinusDen == -sDen);
    const bool uIn = (sNumU == 0) || (sNumU == sDen);
    const bool uLe = (sNumUMinusDen == 0) || (sNumUMinusDen == -sDen);
    if (!(tIn && tLe && uIn && uLe)) {
        Fill(out, XM_INTERSECT_NONE, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
        return XM_OK;
    }

    /* ⑦ 坐标（**近似值**）：普通浮点公式 + 误差界 */
    const double d1xd = p1->x - p0->x;
    const double d1yd = p1->y - p0->y;
    const double d2xd = q1->x - q0->x;
    const double d2yd = q1->y - q0->y;
    const double rxd = q0->x - p0->x;
    const double ryd = q0->y - p0->y;
    const double denD = (d1xd * d2yd) - (d1yd * d2xd);
    const double numTd = (rxd * d2yd) - (ryd * d2xd);
    const double numUd = (rxd * d1yd) - (ryd * d1xd);
    const double t = numTd / denD;
    const double u = numUd / denD;
    const XmPoint2 point{p0->x + (t * d1xd), p0->y + (t * d1yd)};
    const double errNum = 3.0 * kUnit * ((std::fabs(rxd) * std::fabs(d2yd)) +
                                        (std::fabs(ryd) * std::fabs(d2xd)));
    const double errDen = 3.0 * kUnit * ((std::fabs(d1xd) * std::fabs(d2yd)) +
                                         (std::fabs(d1yd) * std::fabs(d2xd)));
    const double errT = ErrOfT(t, std::fabs(numTd), std::fabs(denD), errNum, errDen);
    const double dirLen = std::sqrt((d1xd * d1xd) + (d1yd * d1yd));
    const double scale = std::fmax(std::fabs(p0->x), std::fabs(p0->y));
    const double errPoint = ErrOfPoint(errT, t, dirLen, scale);
    Fill(out, XM_INTERSECT_POINT, t, u, point, errPoint, XM_CERT_EXACT);
    return XM_OK;
}

XmStatus XmGeometry_RayIntersect(const XmPoint2* origin, const XmPoint2* direction,
                                 const XmPoint2* q0, const XmPoint2* q1, XmIntersectResult* out)
{
    if ((origin == nullptr) || (direction == nullptr) || (q0 == nullptr) || (q1 == nullptr) ||
        (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmIntersectResult))) {
        return XM_BAD_PARAM;
    }
    const double coords[6] = {origin->x, origin->y, direction->x, direction->y, q0->x, q0->y};
    for (int i = 0; i < 6; ++i) {
        if (!Xm_IsFinite(coords[i])) {
            return XM_BAD_PARAM;
        }
    }
    if (!Xm_IsFinite(q1->x) || !Xm_IsFinite(q1->y)) {
        return XM_BAD_PARAM;
    }

    const bool dirIsPoint = SamePoint(*origin, *direction);
    const bool segIsPoint = SamePoint(*q0, *q1);

    /* ① 射线退化为点（origin 与 origin + direction 重合）⇒ 按点处理 */
    if (dirIsPoint) {
        if (segIsPoint) {
            if (SamePoint(*origin, *q0)) {
                Fill(out, XM_INTERSECT_POINT, 0.0, 0.0, *origin, 0.0, XM_CERT_EXACT);
            } else {
                Fill(out, XM_INTERSECT_NONE, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
            }
            return XM_OK;
        }
        Expansion ex;
        Expansion ey;
        Expansion sx;
        Expansion sy;
        DiffExp(origin->x, q0->x, &ex);
        DiffExp(origin->y, q0->y, &ey);
        DiffExp(q1->x, q0->x, &sx);
        DiffExp(q1->y, q0->y, &sy);
        Expansion cr;
        xm::geom::ExactCross(ex, ey, sx, sy, &cr);
        if (cr.Overflowed() || !cr.IsConsistent()) {
            return XM_PRECISION;
        }
        if ((cr.Sign() != 0) || !InBox(*origin, *q0, *q1)) {
            Fill(out, XM_INTERSECT_NONE, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
            return XM_OK;
        }
        const double dx = q1->x - q0->x;
        const double dy = q1->y - q0->y;
        const double den = (dx * dx) + (dy * dy);
        double u = 0.0;
        if (den > 0.0) {
            u = (((origin->x - q0->x) * dx) + ((origin->y - q0->y) * dy)) / den;
        }
        Fill(out, XM_INTERSECT_POINT, 0.0, u, *origin, 0.0, XM_CERT_EXACT);
        return XM_OK;
    }

    /* ② 线段退化为点 */
    if (segIsPoint) {
        Expansion ex;
        Expansion ey;
        Expansion dx;
        Expansion dy;
        DiffExp(q0->x, origin->x, &ex);
        DiffExp(q0->y, origin->y, &ey);
        SingleExp(direction->x, &dx);
        SingleExp(direction->y, &dy);
        Expansion cr;
        xm::geom::ExactCross(ex, ey, dx, dy, &cr);
        if (cr.Overflowed() || !cr.IsConsistent()) {
            return XM_PRECISION;
        }
        if (cr.Sign() != 0) {
            Fill(out, XM_INTERSECT_NONE, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
            return XM_OK;
        }
        /* 共线：点必须落在射线的**正向**半轴上 */
        const double tproj = ((q0->x - origin->x) * direction->x) +
                             ((q0->y - origin->y) * direction->y);
        if (tproj < 0.0) {
            Fill(out, XM_INTERSECT_NONE, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
            return XM_OK;
        }
        const double dlen2 = (direction->x * direction->x) + (direction->y * direction->y);
        const double t = (dlen2 > 0.0) ? (tproj / dlen2) : 0.0;
        Fill(out, XM_INTERSECT_POINT, t, 0.0, *q0, 0.0, XM_CERT_EXACT);
        return XM_OK;
    }

    /* ③ 一般情形：den = dir × d2、numT = r × d2、numU = r × dir */
    Expansion dirx;
    Expansion diry;
    Expansion d2x;
    Expansion d2y;
    Expansion rx;
    Expansion ry;
    SingleExp(direction->x, &dirx);
    SingleExp(direction->y, &diry);
    DiffExp(q1->x, q0->x, &d2x);
    DiffExp(q1->y, q0->y, &d2y);
    DiffExp(q0->x, origin->x, &rx);
    DiffExp(q0->y, origin->y, &ry);

    Expansion den;
    xm::geom::ExactCross(dirx, diry, d2x, d2y, &den);
    if (den.Overflowed() || !den.IsConsistent()) {
        return XM_PRECISION;
    }
    if (den.Sign() == 0) {
        /* 平行：共线则按区间重叠处理 */
        Expansion cr;
        xm::geom::ExactCross(rx, ry, dirx, diry, &cr);
        if (cr.Overflowed() || !cr.IsConsistent()) {
            return XM_PRECISION;
        }
        if (cr.Sign() != 0) {
            Fill(out, XM_INTERSECT_NONE, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
            return XM_OK;
        }
        const bool useX = (std::fabs(direction->x) >= std::fabs(direction->y));
        const double o = useX ? origin->x : origin->y;
        const double dd = useX ? direction->x : direction->y;
        const double s0 = useX ? q0->x : q0->y;
        const double s1 = useX ? q1->x : q1->y;
        const double lo = (s0 < s1) ? s0 : s1;
        const double hi = (s0 < s1) ? s1 : s0;
        double rlo = 0.0;
        double rhi = 0.0;
        if (dd > 0.0) {
            rlo = o;
            rhi = std::numeric_limits<double>::infinity();
        } else {
            rlo = -std::numeric_limits<double>::infinity();
            rhi = o;
        }
        const double ilo = (lo > rlo) ? lo : rlo;
        const double ihi = (hi < rhi) ? hi : rhi;
        if (ilo > ihi) {
            Fill(out, XM_INTERSECT_NONE, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
            return XM_OK;
        }
        if (ilo < ihi) {
            Fill(out, XM_INTERSECT_COLLINEAR, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
            return XM_OK;
        }
        const XmPoint2* shared = nullptr;
        if (s0 == ilo) {
            shared = q0;
        } else if (s1 == ilo) {
            shared = q1;
        } else {
            shared = origin;
        }
        Fill(out, XM_INTERSECT_POINT, 0.0, 0.0, *shared, 0.0, XM_CERT_EXACT);
        return XM_OK;
    }

    Expansion numT;
    Expansion numU;
    xm::geom::ExactCross(rx, ry, d2x, d2y, &numT);
    xm::geom::ExactCross(rx, ry, dirx, diry, &numU);
    if (numT.Overflowed() || numU.Overflowed() || !numT.IsConsistent() || !numU.IsConsistent()) {
        return XM_PRECISION;
    }
    const int sDen = den.Sign();
    const int sNumT = numT.Sign();
    const int sNumU = numU.Sign();
    const int sNumUMinusDen = xm::geom::ExactCompare(numU, den);
    if (sNumUMinusDen == 2) {
        return XM_PRECISION;
    }
    /* 射线是**单向**的 ⇒ t >= 0；线段 ⇒ u ∈ [0,1] */
    const bool tGe0 = (sNumT == 0) || (sNumT == sDen);
    const bool uIn = (sNumU == 0) || (sNumU == sDen);
    const bool uLe = (sNumUMinusDen == 0) || (sNumUMinusDen == -sDen);
    if (!(tGe0 && uIn && uLe)) {
        Fill(out, XM_INTERSECT_NONE, 0.0, 0.0, XmPoint2{0.0, 0.0}, 0.0, XM_CERT_EXACT);
        return XM_OK;
    }

    const double dirxd = direction->x;
    const double diryd = direction->y;
    const double d2xd = q1->x - q0->x;
    const double d2yd = q1->y - q0->y;
    const double rxd = q0->x - origin->x;
    const double ryd = q0->y - origin->y;
    const double denD = (dirxd * d2yd) - (diryd * d2xd);
    const double numTd = (rxd * d2yd) - (ryd * d2xd);
    const double numUd = (rxd * diryd) - (ryd * dirxd);
    const double t = numTd / denD;
    const double u = numUd / denD;
    const XmPoint2 point{origin->x + (t * dirxd), origin->y + (t * diryd)};
    const double errNum = 3.0 * kUnit * ((std::fabs(rxd) * std::fabs(d2yd)) +
                                        (std::fabs(ryd) * std::fabs(d2xd)));
    const double errDen = 3.0 * kUnit * ((std::fabs(dirxd) * std::fabs(d2yd)) +
                                         (std::fabs(diryd) * std::fabs(d2xd)));
    const double errT = ErrOfT(t, std::fabs(numTd), std::fabs(denD), errNum, errDen);
    const double dirLen = std::sqrt((dirxd * dirxd) + (diryd * diryd));
    const double scale = std::fmax(std::fabs(origin->x), std::fabs(origin->y));
    const double errPoint = ErrOfPoint(errT, t, dirLen, scale);
    Fill(out, XM_INTERSECT_POINT, t, u, point, errPoint, XM_CERT_EXACT);
    return XM_OK;
}

}  // extern "C"
