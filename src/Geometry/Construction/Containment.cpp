/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Containment.cpp
 *  模块:   geometry（L10 计算几何） / construction（鲁棒构造）
 *  职责:   点在多边形内（含边界判定）的实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **"在边界上"必须能与"在内部 / 在外部"区分开**（`txt/XMath/
 *      14_L10计算几何设计.md §4.5`）：普通浮点的射线法在这三者之间无法分辨 ⇒
 *      本层的判定由**鲁棒谓词**完成，"恰好落在边上"是**精确结论**（不是"接近
 *      0"），三态分别给出。
 *
 *      **判据路径上没有容差**（14 篇 §4.5）：本入口**不接受**容差参数——要么
 *      精确判定在内部 / 外部 / 边界，要么诚实报告不可判定；用容差把"不知道"
 *      糊过去正是本层要根除的做法。
 *
 *      **穿越判定的方向必须钉死**：边 a→b 与"过待判点的水平射线"相交且交点在
 *      射线**右侧**（即 x 交点 > x 待判点）时计数翻转。恒等式
 *      `sign(x交 − x待) = sign((a−待)×(b−待)) · sign(b.y − a.y)` ⇒ 方向完全
 *      由**精确**的定向谓词给出 ⇒ 计数不含任何浮点近似。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/containment（公共契约面）、geometry/polygon（XmPolygonView）、
 *          geometry/predicate（XmPoint2、XmGeometry_Orient2d）
 *  导出:   XmGeometry_PointInPolygon
 *  不变量: ① 判定为精确结论（cert == XM_CERT_EXACT）；② 失败路径不写出参
 *          （22 篇 §3.1）；③ 顶点数 < 3 ⇒ 结果恒为 XM_CONTAIN_OUTSIDE
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 点在多边形内）
 *============================================================================*/
#include "XMath/Geometry/Containment.h"

#include <cstdint>

namespace {

/// 定向谓词的结论（+1 左 / -1 右 / 0 共线 / 2 不可判定）
constexpr int kLeft = 1;
constexpr int kRight = -1;
constexpr int kCollinear = 0;
constexpr int kUnknown = 2;

/// 待判点相对有向边 a→b 的位置（**精确**：走本层鲁棒谓词）
int SideOf(const XmPoint2& a, const XmPoint2& b, const XmPoint2& p)
{
    XmPredicateResult r = {};
    r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
    if (XmGeometry_Orient2d(&a, &b, &p, &r) != XM_OK) {
        return kUnknown;
    }
    if (r.cert == XM_CERT_INCONCLUSIVE) {
        return kUnknown;
    }
    if (r.sign == XM_GEOM_SIGN_POS) {
        return kLeft;
    }
    if (r.sign == XM_GEOM_SIGN_NEG) {
        return kRight;
    }
    return kCollinear;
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

}  // namespace

extern "C" {

XmStatus XmGeometry_PointInPolygon(const XmPoint2* point, const XmPolygonView* polygon,
                                    XmContainment* result, XmCert* cert)
{
    if ((point == nullptr) || (polygon == nullptr) || (result == nullptr) || (cert == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (polygon->structSize != static_cast<uint32_t>(sizeof(XmPolygonView))) {
        return XM_BAD_PARAM;
    }
    if (polygon->vertexCount < 0) {
        return XM_BAD_PARAM;
    }
    if (polygon->vertexCount > 0) {
        if (polygon->vertices == nullptr) {
            return XM_BAD_PARAM;
        }
        for (int64_t i = 0; i < polygon->vertexCount; ++i) {
            if (!Xm_IsFinite(polygon->vertices[i].x) || !Xm_IsFinite(polygon->vertices[i].y)) {
                return XM_BAD_PARAM;
            }
        }
    }
    if (!Xm_IsFinite(point->x) || !Xm_IsFinite(point->y)) {
        return XM_BAD_PARAM;
    }

    /* 顶点数 < 3 ⇒ 没有多边形可言 ⇒ 退化（外部），不崩溃 */
    if (polygon->vertexCount < 3) {
        *result = XM_CONTAIN_OUTSIDE;
        *cert = XM_CERT_EXACT;
        return XM_OK;
    }

    /* 射线穿越计数：每次"穿越"判定都由鲁棒谓词给出 ⇒ 判定精确 */
    bool inside = false;
    const int64_t n = polygon->vertexCount;
    for (int64_t i = 0; i < n; ++i) {
        const XmPoint2& a = polygon->vertices[i];
        const XmPoint2& b = polygon->vertices[(i + 1) % n];
        const int side = SideOf(a, b, *point);
        if (side == kUnknown) {
            /* 不可判定 ⇒ 诚实报告"精度不足"，而不是猜一个结论 */
            return XM_PRECISION;
        }
        if (side == kCollinear) {
            /* 共线：若点落在该边的包围盒内 ⇒ 恰在**边界**上（精确结论） */
            if (InBox(*point, a, b)) {
                *result = XM_CONTAIN_ON_BOUNDARY;
                *cert = XM_CERT_EXACT;
                return XM_OK;
            }
        }
        /* 边是否跨过待判点的水平线（只比较 y ⇒ 精确） */
        const bool aAbove = (a.y > point->y);
        const bool bAbove = (b.y > point->y);
        if (aAbove == bAbove) {
            continue;
        }
        /* 交点是否在待判点**右侧**：sign(x交 − x待) = sign((a−待)×(b−待))·sign(b.y−a.y)
         * ⇒ 方向完全由精确谓词给出 */
        const int rel = SideOf(*point, a, b);
        if (rel == kUnknown) {
            return XM_PRECISION;
        }
        const double dy = b.y - a.y;
        const int dySign = (dy > 0.0) ? 1 : ((dy < 0.0) ? -1 : 0);
        if ((rel != 0) && (dySign != 0) && (rel == dySign)) {
            inside = !inside;
        }
    }

    *result = inside ? XM_CONTAIN_INSIDE : XM_CONTAIN_OUTSIDE;
    *cert = XM_CERT_EXACT;
    return XM_OK;
}

}  // extern "C"
