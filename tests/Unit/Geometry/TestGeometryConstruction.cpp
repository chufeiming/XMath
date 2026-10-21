/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestGeometryConstruction.cpp
 *  模块:   tests/Unit/Geometry（L10 计算几何）
 *  职责:   求交 / 包含 / 多边形的契约面测试（判定精确、坐标近似）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **判定与坐标必须分开断言**（14 篇 §4.9）：求交的**判定**（是否相交、
 *      相交形态）是精确结论（cert == XM_CERT_EXACT）；交点**坐标**是近似值 ⇒
 *      坐标断言用容差（并注明出处），判定断言用精确比较。
 *
 *      **容差必须有出处**（21 篇 §3.1）：本套件对构造类入口一律验证"没有出处的
 *      容差不得引入"（`XmTolerance.source` 为空 ⇒ XM_BAD_PARAM）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Geometry/{Intersect,Containment,Polygon}.h
 *  导出:   XmTest_GeometryConstruction_Run
 *  不变量: ① 失败不写出参；② 判定类结论恒为精确（cert == XM_CERT_EXACT）
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 构造类测试）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Geometry/Containment.h"
#include "XMath/Geometry/Intersect.h"
#include "XMath/Geometry/Polygon.h"

#include <cmath>
#include <cstdint>
#include <vector>

namespace {

/// 容差来源说明（框架强制）
constexpr const char* kTolSrc = "求交与裁剪的坐标按输入尺度取绝对容差 1e-12";

/// 求交结果填充
XmIntersectResult MakeIntersect()
{
    XmIntersectResult r = {};
    r.structSize = static_cast<uint32_t>(sizeof(XmIntersectResult));
    return r;
}

/// 多边形视图填充
XmPolygonView MakeView(const XmPoint2* verts, int64_t count)
{
    XmPolygonView v = {};
    v.structSize = static_cast<uint32_t>(sizeof(XmPolygonView));
    v.vertexCount = count;
    v.vertices = verts;
    return v;
}

/// 裁剪结果填充
XmPolygonClipResult MakeClip()
{
    XmPolygonClipResult r = {};
    r.structSize = static_cast<uint32_t>(sizeof(XmPolygonClipResult));
    return r;
}

/// 线段求交：交叉 / 不相交 / 共线重叠 / 端点相接 / 退化线段
void TestSegmentIntersect(xmt::Case& c)
{
    const XmPoint2 p0{0.0, 0.0};
    const XmPoint2 p1{2.0, 0.0};

    /* 交叉：t = u = 0.5，交点 (1, 0) */
    const XmPoint2 q0{1.0, -1.0};
    const XmPoint2 q1{1.0, 1.0};
    XmIntersectResult r = MakeIntersect();
    c.Status(XmGeometry_SegmentIntersect(&p0, &p1, &q0, &q1, &r), XM_OK, "求交 交叉");
    c.Check(r.kind == XM_INTERSECT_POINT, "求交：交叉 ⇒ 唯一交点");
    c.Check(r.cert == XM_CERT_EXACT, "求交：判定为精确结论");
    c.Near("求交：参数 t", r.t, 0.5, 1.0e-12, kTolSrc);
    c.Near("求交：参数 u", r.u, 0.5, 1.0e-12, kTolSrc);
    c.Near("求交：交点 x", r.point.x, 1.0, 1.0e-12, kTolSrc);
    c.Near("求交：交点 y", r.point.y, 0.0, 1.0e-12, kTolSrc);
    c.Check(r.err.abs >= 0.0, "求交：误差界非负");

    /* 不相交（平行分离） */
    const XmPoint2 r0{0.0, 1.0};
    const XmPoint2 r1{2.0, 1.0};
    XmIntersectResult r2 = MakeIntersect();
    c.Status(XmGeometry_SegmentIntersect(&p0, &p1, &r0, &r1, &r2), XM_OK, "求交 平行分离");
    c.Check(r2.kind == XM_INTERSECT_NONE, "求交：平行分离 ⇒ 无交点");

    /* 共线重叠 ⇒ 交点不唯一 */
    const XmPoint2 s0{1.0, 0.0};
    const XmPoint2 s1{3.0, 0.0};
    XmIntersectResult r3 = MakeIntersect();
    c.Status(XmGeometry_SegmentIntersect(&p0, &p1, &s0, &s1, &r3), XM_OK, "求交 共线重叠");
    c.Check(r3.kind == XM_INTERSECT_COLLINEAR, "求交：共线重叠 ⇒ 交点不唯一");

    /* 共线但只碰一个点 ⇒ 交点唯一（是输入端点） */
    const XmPoint2 t0{2.0, 0.0};
    const XmPoint2 t1{2.0, 2.0};
    XmIntersectResult r4 = MakeIntersect();
    c.Status(XmGeometry_SegmentIntersect(&p0, &p1, &t0, &t1, &r4), XM_OK, "求交 端点相接");
    c.Check(r4.kind == XM_INTERSECT_POINT, "求交：端点相接 ⇒ 唯一交点");
    c.Near("求交：端点相接的 x", r4.point.x, 2.0, 0.0, kTolSrc);
    c.Near("求交：端点相接的 y", r4.point.y, 0.0, 0.0, kTolSrc);

    /* 退化线段（退化为点）⇒ 与包含该点的线段相交 */
    const XmPoint2 d0{1.0, 0.0};
    const XmPoint2 d1{1.0, 0.0};
    XmIntersectResult r5 = MakeIntersect();
    c.Status(XmGeometry_SegmentIntersect(&d0, &d1, &p0, &p1, &r5), XM_OK, "求交 退化线段");
    c.Check(r5.kind == XM_INTERSECT_POINT, "求交：退化线段按点处理");
    c.Near("求交：退化线段的交点 x", r5.point.x, 1.0, 0.0, kTolSrc);
}

/// 射线求交：正向命中 / 反向不命中 / 平行
void TestRayIntersect(xmt::Case& c)
{
    const XmPoint2 origin{0.0, 0.0};
    const XmPoint2 fwd{1.0, 0.0};
    const XmPoint2 back{-1.0, 0.0};
    const XmPoint2 q0{1.0, -1.0};
    const XmPoint2 q1{1.0, 1.0};

    XmIntersectResult r = MakeIntersect();
    c.Status(XmGeometry_RayIntersect(&origin, &fwd, &q0, &q1, &r), XM_OK, "射线 正向命中");
    c.Check(r.kind == XM_INTERSECT_POINT, "射线：正向命中 ⇒ 唯一交点");
    c.Near("射线：参数 t", r.t, 1.0, 1.0e-12, kTolSrc);
    c.Near("射线：参数 u", r.u, 0.5, 1.0e-12, kTolSrc);
    c.Near("射线：交点 x", r.point.x, 1.0, 1.0e-12, kTolSrc);

    XmIntersectResult r2 = MakeIntersect();
    c.Status(XmGeometry_RayIntersect(&origin, &back, &q0, &q1, &r2), XM_OK, "射线 反向");
    c.Check(r2.kind == XM_INTERSECT_NONE, "射线：单向 ⇒ 反向命中不算相交");

    /* 射线与线段平行且不共线 */
    const XmPoint2 par{0.0, 1.0};
    XmIntersectResult r3 = MakeIntersect();
    c.Status(XmGeometry_RayIntersect(&origin, &par, &q0, &q1, &r3), XM_OK, "射线 平行");
    c.Check(r3.kind == XM_INTERSECT_NONE, "射线：平行不共线 ⇒ 无交点");
}

/// 点在多边形内：内部 / 外部 / 边界（边上与顶点）
void TestPointInPolygon(xmt::Case& c)
{
    const XmPoint2 square[4] = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}};
    const XmPolygonView view = MakeView(square, 4);

    const XmPoint2 inside{0.5, 0.5};
    XmContainment res = XM_CONTAIN_OUTSIDE;
    XmCert cert = XM_CERT_UNVERIFIED;
    c.Status(XmGeometry_PointInPolygon(&inside, &view, &res, &cert), XM_OK, "点在多边形内 内部");
    c.Check(res == XM_CONTAIN_INSIDE, "包含：内部点 ⇒ INSIDE");
    c.Check(cert == XM_CERT_EXACT, "包含：判定为精确结论");

    const XmPoint2 outside{2.0, 0.5};
    c.Status(XmGeometry_PointInPolygon(&outside, &view, &res, &cert), XM_OK, "点在多边形内 外部");
    c.Check(res == XM_CONTAIN_OUTSIDE, "包含：外部点 ⇒ OUTSIDE");

    const XmPoint2 onEdge{0.5, 0.0};
    c.Status(XmGeometry_PointInPolygon(&onEdge, &view, &res, &cert), XM_OK, "点在多边形内 边上");
    c.Check(res == XM_CONTAIN_ON_BOUNDARY, "包含：边上点 ⇒ ON_BOUNDARY（精确结论）");

    const XmPoint2 onVertex{0.0, 0.0};
    c.Status(XmGeometry_PointInPolygon(&onVertex, &view, &res, &cert), XM_OK, "点在多边形内 顶点");
    c.Check(res == XM_CONTAIN_ON_BOUNDARY, "包含：顶点 ⇒ ON_BOUNDARY");

    /* 顶点数 < 3 ⇒ 退化（外部），不崩溃 */
    const XmPolygonView tiny = MakeView(square, 2);
    c.Status(XmGeometry_PointInPolygon(&inside, &tiny, &res, &cert), XM_OK, "点在多边形内 退化");
    c.Check(res == XM_CONTAIN_OUTSIDE, "包含：顶点数 < 3 ⇒ OUTSIDE");
}

/// 多边形面积与朝向：逆时针为正、顺时针为负、退化为零
void TestPolygonAreaAndOrientation(xmt::Case& c)
{
    const XmPoint2 ccw[4] = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}};
    const XmPolygonView view = MakeView(ccw, 4);

    double area = 0.0;
    XmErrBound err = {};
    c.Status(XmGeometry_PolygonArea(&view, &area, &err), XM_OK, "多边形 面积");
    c.Near("多边形：单位正方形面积", area, 1.0, 1.0e-15, kTolSrc);
    c.Check(err.abs >= 0.0, "多边形：误差界非负");

    XmGeomSign sign = XM_GEOM_SIGN_UNKNOWN;
    XmCert cert = XM_CERT_UNVERIFIED;
    c.Status(XmGeometry_PolygonOrientation(&view, &sign, &cert), XM_OK, "多边形 朝向");
    c.Check(sign == XM_GEOM_SIGN_POS, "多边形：逆时针 ⇒ 符号为正");
    c.Check(cert == XM_CERT_EXACT, "多边形：朝向为精确结论");

    const XmPoint2 cw[4] = {{0.0, 0.0}, {0.0, 1.0}, {1.0, 1.0}, {1.0, 0.0}};
    const XmPolygonView cview = MakeView(cw, 4);
    c.Status(XmGeometry_PolygonArea(&cview, &area, &err), XM_OK, "多边形 面积（顺时针）");
    c.Near("多边形：顺时针面积为负", area, -1.0, 1.0e-15, kTolSrc);
    c.Status(XmGeometry_PolygonOrientation(&cview, &sign, &cert), XM_OK, "多边形 朝向（顺时针）");
    c.Check(sign == XM_GEOM_SIGN_NEG, "多边形：顺时针 ⇒ 符号为负");

    /* 退化多边形（全部共线）⇒ 面积**精确**为零（不是"接近零"） */
    const XmPoint2 flat[3] = {{0.0, 0.0}, {1.0, 1.0}, {2.0, 2.0}};
    const XmPolygonView fview = MakeView(flat, 3);
    c.Status(XmGeometry_PolygonArea(&fview, &area, &err), XM_OK, "多边形 面积（退化）");
    c.Check(area == 0.0, "多边形：退化多边形 ⇒ 面积精确为零");
    c.Status(XmGeometry_PolygonOrientation(&fview, &sign, &cert), XM_OK, "多边形 朝向（退化）");
    c.Check(sign == XM_GEOM_SIGN_ZERO, "多边形：退化多边形 ⇒ 符号为零（不是不可判定）");
    c.Check(cert == XM_CERT_EXACT, "多边形：退化多边形的朝向仍是精确结论");
}

/// 凸窗裁剪：包含关系、容差出处纪律、容量不足
void TestPolygonClip(xmt::Case& c)
{
    const XmPoint2 subject[4] = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}};
    const XmPoint2 window[4] = {{-1.0, -1.0}, {2.0, -1.0}, {2.0, 2.0}, {-1.0, 2.0}};
    const XmPolygonView sview = MakeView(subject, 4);
    const XmPolygonView wview = MakeView(window, 4);

    XmTolerance tol = {};
    tol.absTol = 1.0e-12;
    tol.relTol = 1.0e-12;
    tol.source = "Sutherland–Hodgman 顶点合并：相对输入尺度 1e-12";

    std::vector<XmPoint2> out(16, XmPoint2{0.0, 0.0});
    XmPolygonClipResult res = MakeClip();
    res.capacity = static_cast<int64_t>(out.size());
    res.vertices = out.data();
    c.Status(XmGeometry_PolygonClip(&sview, &wview, &tol, &res), XM_OK, "裁剪 大窗包含");
    c.Check(res.vertexCount == 4, "裁剪：大窗包含 ⇒ 4 个顶点");
    c.Check(res.cert == XM_CERT_UNVERIFIED, "裁剪：构造路径无认证");

    /* 小窗 ⇒ 裁剪结果是窗口的四角 */
    const XmPoint2 small[4] = {{0.25, 0.25}, {0.75, 0.25}, {0.75, 0.75}, {0.25, 0.75}};
    const XmPolygonView smview = MakeView(small, 4);
    std::vector<XmPoint2> out2(16, XmPoint2{0.0, 0.0});
    XmPolygonClipResult res2 = MakeClip();
    res2.capacity = static_cast<int64_t>(out2.size());
    res2.vertices = out2.data();
    c.Status(XmGeometry_PolygonClip(&sview, &smview, &tol, &res2), XM_OK, "裁剪 小窗");
    c.Check(res2.vertexCount == 4, "裁剪：小窗 ⇒ 4 个顶点");
    double area = 0.0;
    XmErrBound err = {};
    const XmPolygonView rview = MakeView(out2.data(), res2.vertexCount);
    c.Status(XmGeometry_PolygonArea(&rview, &area, &err), XM_OK, "裁剪 结果面积");
    c.Near("裁剪：小窗裁剪结果的面积", area, 0.25, 1.0e-9, kTolSrc);

    /* **没有出处的容差不得引入**（21 篇 §3.1） */
    XmTolerance bad = tol;
    bad.source = nullptr;
    XmPolygonClipResult res3 = MakeClip();
    res3.capacity = static_cast<int64_t>(out.size());
    res3.vertices = out.data();
    c.Status(XmGeometry_PolygonClip(&sview, &wview, &bad, &res3), XM_BAD_PARAM, "裁剪 容差无出处");

    XmTolerance empty = tol;
    empty.source = "";
    XmPolygonClipResult res4 = MakeClip();
    res4.capacity = static_cast<int64_t>(out.size());
    res4.vertices = out.data();
    c.Status(XmGeometry_PolygonClip(&sview, &wview, &empty, &res4), XM_BAD_PARAM, "裁剪 容差出处为空串");

    XmTolerance neg = tol;
    neg.absTol = -1.0;
    XmPolygonClipResult res5 = MakeClip();
    res5.capacity = static_cast<int64_t>(out.size());
    res5.vertices = out.data();
    c.Status(XmGeometry_PolygonClip(&sview, &wview, &neg, &res5), XM_BAD_PARAM, "裁剪 容差为负");

    /* 容量不足 ⇒ XM_OVERFLOW 且写需求数 */
    XmPolygonClipResult res6 = MakeClip();
    res6.capacity = 1;
    res6.vertices = out.data();
    c.Status(XmGeometry_PolygonClip(&sview, &wview, &tol, &res6), XM_OVERFLOW, "裁剪 容量不足");
    c.Check(res6.vertexCount == 4, "裁剪：XM_OVERFLOW 写需求数");
}

/// 负路径：空指针 / structSize 不匹配 / NaN
void TestConstructionNegativePaths(xmt::Case& c)
{
    const XmPoint2 a{0.0, 0.0};
    const XmPoint2 b{1.0, 0.0};
    const XmPoint2 cc{0.0, 1.0};
    XmIntersectResult r = MakeIntersect();
    c.Status(XmGeometry_SegmentIntersect(nullptr, &b, &cc, &a, &r), XM_BAD_PARAM, "求交 空指针");

    XmIntersectResult r2 = MakeIntersect();
    r2.structSize = 1u;
    c.Status(XmGeometry_SegmentIntersect(&a, &b, &cc, &a, &r2), XM_BAD_PARAM,
             "求交 structSize 不匹配");

    const XmPoint2 nan1{std::nan(""), 0.0};
    XmIntersectResult r3 = MakeIntersect();
    c.Status(XmGeometry_SegmentIntersect(&a, &nan1, &cc, &a, &r3), XM_BAD_PARAM, "求交 NaN 坐标");

    XmContainment res = XM_CONTAIN_INSIDE;
    XmCert cert = XM_CERT_UNVERIFIED;
    c.Status(XmGeometry_PointInPolygon(nullptr, nullptr, &res, &cert), XM_BAD_PARAM, "包含 空指针");

    double area = 0.0;
    XmErrBound err = {};
    c.Status(XmGeometry_PolygonArea(nullptr, &area, &err), XM_BAD_PARAM, "多边形 空指针");
}

}  // namespace

int XmTest_GeometryConstruction_Run(void)
{
    xmt::Case c;
    c.Reset();
    TestSegmentIntersect(c);
    TestRayIntersect(c);
    TestPointInPolygon(c);
    TestPolygonAreaAndOrientation(c);
    TestPolygonClip(c);
    TestConstructionNegativePaths(c);
    return c.Report("GeometryConstruction");
}
