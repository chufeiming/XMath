/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Polygon.cpp
 *  模块:   geometry（L10 计算几何） / construction（鲁棒构造）
 *  职责:   多边形面积 / 朝向 / 凸窗裁剪（Sutherland–Hodgman）的实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **面积必须用精确算术算**（`txt/XMath/14_L10计算几何设计.md §4.5`）：鞋带
 *      公式的每一项都是两个乘积之差 ⇒ 近退化多边形（顶点几乎共线）的普通浮点
 *      面积会**强烈消去** ⇒ 符号可能错 ⇒ "这个多边形是顺时针还是逆时针"会判反。
 *      故本层用展开算术把面积**精确**求出来，再折叠为 double ⇒ 误差只剩折叠的
 *      舍入（E1），且朝向由精确符号给出（XM_CERT_EXACT）。
 *
 *      **容差只用于顶点合并，不参与"是否在窗内"的判定**（14 篇 §4.5）：后者是
 *      谓词路径（精确）；容差只用来把落在窗口角点附近的裁剪点并入角点，避免生
 *      成重复顶点。**容差必须有出处**（`XmTolerance.source` 非空且非空串）。
 *
 *      **层内临时缓冲走 Core 的分配原语**（28 篇 D-45 ③；25 篇 §3）：Sutherland–
 *      Hodgman 裁剪需要两块与**顶点数成正比**的顶点缓冲 ⇒ 分配量由**调用方**
 *      决定 ⇒ 无可证上界 ⇒ 不能走"有界分配"路线。本仓以 `-fno-exceptions` 构建
 *      ⇒ `std::vector` 分配失败会 `std::terminate`（**进程终止**）而不是返回
 *      `XM_OOM` ⇒ 故改走 `XmMem_Alloc` 并**显式判 NULL** ⇒ 失败返回 `XM_OOM`
 *      且**不写任何出参**（22 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/polygon（公共契约面）、geometry/predicate（XmPoint2、
 *          XmGeometry_Orient2d）、geometry/internal/geometrycommon（展开算术）、
 *          geometry/internal/alloc（层内临时缓冲：经 Core 分配原语申请，
 *          分配失败 ⇒ XM_OOM）
 *  导出:   XmGeometry_PolygonArea、XmGeometry_PolygonOrientation、
 *          XmGeometry_PolygonClip
 *  不变量: ① 失败路径不写出参（22 篇 §3.1）；② XmTolerance.source 非空 ⇒ 才允许
 *          构造类调用；③ XmPolygonView.vertices 指向**调用方**数据（零拷贝）
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev2  动态内存归口：裁剪的两块顶点缓冲改走 Core 的分配原语
 *                       （`XmMem_Alloc` + 判 NULL）⇒ 分配失败返回 XM_OOM，**不**
 *                       进程终止（28 篇 D-45 ③；25 篇 §3）
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 多边形）
 *============================================================================*/
#include "XMath/Geometry/Polygon.h"

#include "Geometry/Internal/XmI_Alloc.h"
#include "Geometry/Internal/XmI_GeometryCommon.h"

#include <cmath>
#include <cstdint>

namespace {

using xm::geom::Expansion;

/// 单位舍入（E1 舍入因子）
constexpr double kUnit = xm::geom::kUnitRoundoff;

/// 定向谓词的结论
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

/// 多边形的**精确**二倍有向面积（展开算术）
/// @param[in]  polygon 多边形视图
/// @param[out] out     二倍有向面积的精确展开
/// @return false ⇒ 算术前提被破坏（容量溢出 / 自洽自检不过）⇒ 诚实不判定
bool ExactDoubleArea(const XmPolygonView* polygon, Expansion* out)
{
    const int64_t n = polygon->vertexCount;
    out->Clear();
    if (n < 3) {
        return true;
    }
    for (int64_t i = 0; i < n; ++i) {
        const XmPoint2& a = polygon->vertices[i];
        const XmPoint2& b = polygon->vertices[(i + 1) % n];
        out->AddTwoProduct(a.x, b.y);
        out->AddTwoProduct(-b.x, a.y);
    }
    out->Normalize();
    return (!out->Overflowed()) && out->AllFinite() && out->IsConsistent();
}

/// 展开折叠为 double 时的**绝对误差上界**（逐项累加的舍入）
double FoldingErrorBound(const Expansion& e)
{
    double sum = 0.0;
    for (int i = 0; i < e.Size(); ++i) {
        sum += std::fabs(e.Data()[i]);
    }
    return kUnit * sum;
}

/// 多边形的坐标尺度（用于容差的相对部分）
double CoordScale(const XmPolygonView* polygon)
{
    double scale = 0.0;
    for (int64_t i = 0; i < polygon->vertexCount; ++i) {
        scale = std::fmax(scale, std::fabs(polygon->vertices[i].x));
        scale = std::fmax(scale, std::fabs(polygon->vertices[i].y));
    }
    return scale;
}

}  // namespace

extern "C" {

XmStatus XmGeometry_PolygonArea(const XmPolygonView* polygon, double* area, XmErrBound* err)
{
    if ((polygon == nullptr) || (area == nullptr) || (err == nullptr)) {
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
    Expansion twice = {};
    if (!ExactDoubleArea(polygon, &twice)) {
        return XM_PRECISION;
    }
    /* 精确值折半（2 的幂 ⇒ 精确）⇒ 误差只剩折叠的舍入 */
    *area = 0.5 * twice.ToDouble();
    err->abs = 0.5 * FoldingErrorBound(twice);
    err->rel = 0.0;
    return XM_OK;
}

XmStatus XmGeometry_PolygonOrientation(const XmPolygonView* polygon, XmGeomSign* sign, XmCert* cert)
{
    if ((polygon == nullptr) || (sign == nullptr) || (cert == nullptr)) {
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
        for (int64_t j = 0; j < polygon->vertexCount; ++j) {
            if (!Xm_IsFinite(polygon->vertices[j].x) || !Xm_IsFinite(polygon->vertices[j].y)) {
                return XM_BAD_PARAM;
            }
        }
    }
    Expansion twice = {};
    if (!ExactDoubleArea(polygon, &twice)) {
        return XM_PRECISION;
    }
    const int s = twice.Sign();
    if (s > 0) {
        *sign = XM_GEOM_SIGN_POS;
    } else if (s < 0) {
        *sign = XM_GEOM_SIGN_NEG;
    } else {
        /* **精确**面积为零（退化多边形）⇒ 与"不可判定"无关 */
        *sign = XM_GEOM_SIGN_ZERO;
    }
    *cert = XM_CERT_EXACT;
    return XM_OK;
}

XmStatus XmGeometry_PolygonClip(const XmPolygonView* subject, const XmPolygonView* window,
                                 const XmTolerance* tol, XmPolygonClipResult* out)
{
    if ((subject == nullptr) || (window == nullptr) || (tol == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((subject->structSize != static_cast<uint32_t>(sizeof(XmPolygonView))) ||
        (window->structSize != static_cast<uint32_t>(sizeof(XmPolygonView))) ||
        (out->structSize != static_cast<uint32_t>(sizeof(XmPolygonClipResult)))) {
        return XM_BAD_PARAM;
    }
    if ((subject->vertexCount < 0) || (window->vertexCount < 0) || (out->capacity < 0)) {
        return XM_BAD_PARAM;
    }
    if (out->vertices == nullptr) {
        return XM_BAD_PARAM;
    }
    /* **容差必须有出处**（21 篇 §3.1）：没有出处的容差不得引入 */
    if ((tol->source == nullptr) || (tol->source[0] == '\0')) {
        return XM_BAD_PARAM;
    }
    if ((tol->absTol < 0.0) || (tol->relTol < 0.0)) {
        return XM_BAD_PARAM;
    }
    if ((subject->vertexCount > 0) && (subject->vertices == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((window->vertexCount > 0) && (window->vertices == nullptr)) {
        return XM_BAD_PARAM;
    }
    for (int64_t i = 0; i < subject->vertexCount; ++i) {
        if (!Xm_IsFinite(subject->vertices[i].x) || !Xm_IsFinite(subject->vertices[i].y)) {
            return XM_BAD_PARAM;
        }
    }
    for (int64_t j = 0; j < window->vertexCount; ++j) {
        if (!Xm_IsFinite(window->vertices[j].x) || !Xm_IsFinite(window->vertices[j].y)) {
            return XM_BAD_PARAM;
        }
    }

    /* ① 初始列表 = 被裁多边形的顶点（层内临时缓冲走 Core 分配原语 ⇒ 分配失败
     *    返回 XM_OOM，**不**进程终止；失败路径**不写任何出参**，22 篇 §3.1） */
    xm::geom::GeomBuf<XmPoint2> poly;
    xm::geom::GeomBuf<XmPoint2> next;
    XmStatus st = poly.ResizeNoInit(subject->vertexCount);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    /* 追加一个裁剪结果点：层内缓冲扩容失败 ⇒ XM_OOM（25 篇 §3）；失败路径
     * **不写任何出参**（22 篇 §3.1）⇒ 调用方读到的仍是上一次的缓冲。 */
    const auto appendPoint = [&next](const XmPoint2& p) -> XmStatus { return next.PushBack(p); };
    for (int64_t k = 0; k < subject->vertexCount; ++k) {
        poly[k] = subject->vertices[k];
    }

    /* ② 逐条窗口边做 Sutherland–Hodgman 裁剪（窗口逆时针 ⇒ 内部在边左侧） */
    const double scale = std::fmax(CoordScale(window), CoordScale(subject));
    const double mergeTol = tol->absTol + (tol->relTol * scale);
    const int64_t wn = window->vertexCount;
    for (int64_t e = 0; (e < wn) && (poly.Size() > 0); ++e) {
        const XmPoint2& a = window->vertices[e];
        const XmPoint2& b = window->vertices[(e + 1) % wn];
        next.Clear();
        st = next.Reserve(poly.Size() + 1);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        const int64_t n = poly.Size();
        for (int64_t m = 0; m < n; ++m) {
            const XmPoint2& cur = poly[m];
            const XmPoint2& prev = poly[(m + n - 1) % n];
            const int sc = SideOf(a, b, cur);
            const int sp = SideOf(a, b, prev);
            if ((sc == kUnknown) || (sp == kUnknown)) {
                return XM_PRECISION;
            }
            const bool curIn = (sc != kRight);
            const bool prevIn = (sp != kRight);
            if (curIn) {
                if (!prevIn) {
                    /* 进入窗口 ⇒ 与窗口边求交（**近似坐标**） */
                    const double ex = cur.x - prev.x;
                    const double ey = cur.y - prev.y;
                    const double fx = b.x - a.x;
                    const double fy = b.y - a.y;
                    const double den = (ex * fy) - (ey * fx);
                    if (den != 0.0) {
                        const double s = (((a.x - prev.x) * fy) - ((a.y - prev.y) * fx)) / den;
                        XmPoint2 ip{prev.x + (s * ex), prev.y + (s * ey)};
                        /* 顶点合并：落在窗口角点附近 ⇒ 并入角点（避免重复顶点） */
                        const double da = std::sqrt(((ip.x - a.x) * (ip.x - a.x)) +
                                                   ((ip.y - a.y) * (ip.y - a.y)));
                        const double db = std::sqrt(((ip.x - b.x) * (ip.x - b.x)) +
                                                   ((ip.y - b.y) * (ip.y - b.y)));
                        if (da <= mergeTol) {
                            ip = a;
                        } else if (db <= mergeTol) {
                            ip = b;
                        }
                        st = appendPoint(ip);
                        if (!XM_SUCCEEDED(st)) {
                            return st;
                        }
                    }
                }
                st = appendPoint(cur);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
            } else if (prevIn) {
                /* 离开窗口 ⇒ 与窗口边求交 */
                const double ex = cur.x - prev.x;
                const double ey = cur.y - prev.y;
                const double fx = b.x - a.x;
                const double fy = b.y - a.y;
                const double den = (ex * fy) - (ey * fx);
                if (den != 0.0) {
                    const double s = (((a.x - prev.x) * fy) - ((a.y - prev.y) * fx)) / den;
                    XmPoint2 ip{prev.x + (s * ex), prev.y + (s * ey)};
                    const double da = std::sqrt(((ip.x - a.x) * (ip.x - a.x)) +
                                               ((ip.y - a.y) * (ip.y - a.y)));
                    const double db = std::sqrt(((ip.x - b.x) * (ip.x - b.x)) +
                                               ((ip.y - b.y) * (ip.y - b.y)));
                    if (da <= mergeTol) {
                        ip = a;
                    } else if (db <= mergeTol) {
                        ip = b;
                    }
                    st = appendPoint(ip);
                    if (!XM_SUCCEEDED(st)) {
                        return st;
                    }
                }
            }
        }
        poly.Swap(next);
    }

    /* ③ 容量检查（失败不写出参；仅 XM_OVERFLOW 写需求数） */
    const int64_t need = poly.Size();
    if (out->capacity < need) {
        out->vertexCount = need;
        return XM_OVERFLOW;
    }

    /* ④ 写出结果（坐标为**近似值**；判定已在谓词路径完成 ⇒ 构造无认证） */
    for (int64_t p = 0; p < need; ++p) {
        out->vertices[p] = poly[p];
    }
    out->vertexCount = need;
    out->err.abs = 16.0 * kUnit * (scale + 1.0);
    out->err.rel = 0.0;
    out->cert = XM_CERT_UNVERIFIED;
    return XM_OK;
}

}  // extern "C"
