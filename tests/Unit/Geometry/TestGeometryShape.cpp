/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestGeometryShape.cpp
 *  模块:   tests/Unit/Geometry（L10 计算几何）
 *  职责:   凸包 / Delaunay / 包围体的契约面测试
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **退化形态是结论不是错误**（14 篇 §4.6 / §4.8）：点 / 线段 / 多边形三种
 *      维度都必须被测到，且**不得崩溃**（空点集 ⇒ dimension = −1）。
 *
 *      **确定性是契约不是性能**（03 篇 §6.1）：同一输入两次构造的结果必须**逐位**
 *      相同（凸包顶点序列、Delaunay 三角形序列、包围体坐标）⇒ 并行期最容易被
 *      哈希序/指针序破坏 ⇒ 本套件逐个比对。
 *
 *      **溢出路径必须被测**：容量不足时返回 XM_OVERFLOW 并**写需求数**（其余字段
 *      不写）⇒ 调用方按需求数扩容重试。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Geometry/{ConvexHull,Delaunay,Bounding}.h
 *  导出:   XmTest_GeometryShape_Run
 *  不变量: ① 失败不写出参；② 同一输入两次构造结果逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 组合结构测试）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Geometry/Bounding.h"
#include "XMath/Geometry/ConvexHull.h"
#include "XMath/Geometry/Delaunay.h"

#include <cmath>
#include <cstdint>
#include <vector>

namespace {

/// 容差来源说明（框架强制：数值断言必须注明容差出处）
constexpr const char* kTolSrc = "几何量按输入尺度的相对余量取 1e-12";

/// 凸包结果填充
XmConvexHull MakeHull()
{
    XmConvexHull h = {};
    h.structSize = static_cast<uint32_t>(sizeof(XmConvexHull));
    h.includeCollinear = 0;
    return h;
}

/// 网格结果填充
XmTriMesh MakeMesh()
{
    XmTriMesh m = {};
    m.structSize = static_cast<uint32_t>(sizeof(XmTriMesh));
    return m;
}

/// 包围盒结果填充
XmAabb MakeAabb()
{
    XmAabb a = {};
    a.structSize = static_cast<uint32_t>(sizeof(XmAabb));
    return a;
}

/// 球结果填充
XmSphere MakeSphere()
{
    XmSphere s = {};
    s.structSize = static_cast<uint32_t>(sizeof(XmSphere));
    return s;
}

/// OBB 结果填充
XmObb MakeObb()
{
    XmObb o = {};
    o.structSize = static_cast<uint32_t>(sizeof(XmObb));
    return o;
}

/// 凸包：一般位置 ⇒ 逆时针、顶点数正确、结果确定
void TestConvexHullGeneral(xmt::Case& c)
{
    const XmPoint2 pts[5] = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}, {0.5, 0.5}};
    std::vector<int64_t> idx(5, 0);
    XmConvexHull h = MakeHull();
    c.Status(XmGeometry_ConvexHull(pts, 5, idx.data(), 5, &h), XM_OK, "凸包 构造");
    c.Check(h.dimension == 2, "凸包：一般位置 ⇒ dimension = 2");
    c.Check(h.vertexCount == 4, "凸包：单位方形的凸包有 4 个顶点");
    c.Check(h.pointCount == 5, "凸包：pointCount 回报输入点数");

    /* 逆时针：相邻边的 orient2d 必须为正 */
    bool ccw = true;
    for (int64_t i = 0; i < h.vertexCount; ++i) {
        const XmPoint2& p = pts[idx[static_cast<size_t>(i)]];
        const XmPoint2& q = pts[idx[static_cast<size_t>((i + 1) % h.vertexCount)]];
        const XmPoint2& s = pts[idx[static_cast<size_t>((i + 2) % h.vertexCount)]];
        XmPredicateResult r = {};
        r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
        c.Status(XmGeometry_Orient2d(&p, &q, &s, &r), XM_OK, "凸包 朝向判定");
        if (r.sign != XM_GEOM_SIGN_POS) {
            ccw = false;
        }
    }
    c.Check(ccw, "凸包：顶点序列恒为逆时针");

    /* 确定性：两次构造逐位相同 */
    std::vector<int64_t> idx2(5, 0);
    XmConvexHull h2 = MakeHull();
    c.Status(XmGeometry_ConvexHull(pts, 5, idx2.data(), 5, &h2), XM_OK, "凸包 第二次构造");
    bool same = (h.vertexCount == h2.vertexCount);
    for (int64_t i = 0; (same) && (i < h.vertexCount); ++i) {
        if (idx[static_cast<size_t>(i)] != idx2[static_cast<size_t>(i)]) {
            same = false;
        }
    }
    c.Check(same, "凸包：同一输入两次构造逐位相同");
}

/// 凸包：全部退化形态（点 / 线段 / 空集）
void TestConvexHullDegenerate(xmt::Case& c)
{
    /* 全部重合 ⇒ dimension = 0 */
    const XmPoint2 same[3] = {{1.0, 1.0}, {1.0, 1.0}, {1.0, 1.0}};
    std::vector<int64_t> idx(3, 0);
    XmConvexHull h = MakeHull();
    c.Status(XmGeometry_ConvexHull(same, 3, idx.data(), 3, &h), XM_OK, "凸包 全重合");
    c.Check(h.dimension == 0, "凸包：全部重合 ⇒ dimension = 0");
    c.Check(h.vertexCount == 1, "凸包：全部重合 ⇒ 1 个顶点");

    /* 全部共线 ⇒ dimension = 1 */
    const XmPoint2 line[4] = {{0.0, 0.0}, {1.0, 1.0}, {2.0, 2.0}, {3.0, 3.0}};
    std::vector<int64_t> idx2(4, 0);
    XmConvexHull h2 = MakeHull();
    c.Status(XmGeometry_ConvexHull(line, 4, idx2.data(), 4, &h2), XM_OK, "凸包 全共线");
    c.Check(h2.dimension == 1, "凸包：全部共线 ⇒ dimension = 1");
    c.Check(h2.vertexCount == 2, "凸包：全部共线 ⇒ 2 个端点");

    /* 共线点全收（includeCollinear = 1） */
    std::vector<int64_t> idx3(4, 0);
    XmConvexHull h3 = MakeHull();
    h3.includeCollinear = 1;
    c.Status(XmGeometry_ConvexHull(line, 4, idx3.data(), 4, &h3), XM_OK, "凸包 全共线（含共线点）");
    c.Check(h3.dimension == 1, "凸包：含共线点时 dimension 仍为 1");
    c.Check(h3.vertexCount == 4, "凸包：includeCollinear = 1 ⇒ 全部共线点计入顶点");
    c.Check(h3.includeCollinear == 1, "凸包：includeCollinear 原样回填");

    /* 空点集 ⇒ dimension = −1（不得崩溃） */
    const XmPoint2 dummy{0.0, 0.0};
    std::vector<int64_t> idx4(1, 0);
    XmConvexHull h4 = MakeHull();
    c.Status(XmGeometry_ConvexHull(&dummy, 0, idx4.data(), 1, &h4), XM_OK, "凸包 空点集");
    c.Check(h4.dimension == -1, "凸包：空点集 ⇒ dimension = −1");
    c.Check(h4.vertexCount == 0, "凸包：空点集 ⇒ 0 个顶点");
}

/// 凸包：容量不足 ⇒ XM_OVERFLOW 且写需求数；查询接口给出上界
void TestConvexHullCapacity(xmt::Case& c)
{
    const XmPoint2 pts[4] = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}};
    int64_t cap = 0;
    c.Status(XmGeometry_ConvexHullQuery(pts, 4, &cap), XM_OK, "凸包 容量查询");
    c.Check(cap == 4, "凸包：容量上界 = 点数");

    std::vector<int64_t> idx(1, 0);
    XmConvexHull h = MakeHull();
    h.vertexCount = -1;
    c.Status(XmGeometry_ConvexHull(pts, 4, idx.data(), 1, &h), XM_OVERFLOW, "凸包 容量不足");
    c.Check(h.vertexCount == 4, "凸包：XM_OVERFLOW 写需求数");
    c.Check(h.dimension == 0, "凸包：XM_OVERFLOW 时其余字段不写");
}

/// Delaunay：正方形的四个顶点 ⇒ 2 个三角形（对角线固定 ⇒ 确定性 tie-break）
void TestDelaunayBasic(xmt::Case& c)
{
    const XmPoint2 pts[4] = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}};
    int64_t cap = 0;
    c.Status(XmGeometry_DelaunayQuery(pts, 4, &cap), XM_OK, "Delaunay 容量查询");
    c.Check(cap == 3, "Delaunay：容量上界 = 2n − 5");

    std::vector<int64_t> tris(3 * 4, 0);
    XmTriMesh m = MakeMesh();
    c.Status(XmGeometry_Delaunay(pts, 4, tris.data(), 4, &m), XM_OK, "Delaunay 构造");
    c.Check(m.triangleCount == 2, "Delaunay：正方形 ⇒ 2 个三角形");
    c.Check(m.vertexCount == 4, "Delaunay：vertexCount 回报输入点数");
    c.Check(m.exact == 1, "Delaunay：无退化时 exact = 1");
    c.Check(m.cocircularCount == 0, "Delaunay：无共圆时 cocircularCount = 0");
    c.Check(m.minAngleRad > 0.0, "Delaunay：最小内角为正");
    c.Check(m.maxRadiusRatio > 0.0, "Delaunay：最大半径比为正");

    /* 确定性：两次构造逐位相同 */
    std::vector<int64_t> tris2(3 * 4, 0);
    XmTriMesh m2 = MakeMesh();
    c.Status(XmGeometry_Delaunay(pts, 4, tris2.data(), 4, &m2), XM_OK, "Delaunay 第二次构造");
    bool same = (m.triangleCount == m2.triangleCount);
    for (int64_t i = 0; (same) && (i < (3 * m.triangleCount)); ++i) {
        if (tris[static_cast<size_t>(i)] != tris2[static_cast<size_t>(i)]) {
            same = false;
        }
    }
    c.Check(same, "Delaunay：同一输入两次构造逐位相同");
}

/// Delaunay：内部点 ⇒ 三角形数增加；退化输入 ⇒ 空剖分
void TestDelaunayDegenerate(xmt::Case& c)
{
    const XmPoint2 withCenter[5] = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}, {0.5, 0.5}};
    std::vector<int64_t> tris(3 * 8, 0);
    XmTriMesh m = MakeMesh();
    c.Status(XmGeometry_Delaunay(withCenter, 5, tris.data(), 8, &m), XM_OK, "Delaunay 含内点");
    c.Check(m.triangleCount == 4, "Delaunay：正方形 + 中心点 ⇒ 4 个三角形");

    /* 全部共线 ⇒ 空剖分（不得崩溃） */
    const XmPoint2 line[4] = {{0.0, 0.0}, {1.0, 1.0}, {2.0, 2.0}, {3.0, 3.0}};
    std::vector<int64_t> tris2(3 * 4, 0);
    XmTriMesh m2 = MakeMesh();
    c.Status(XmGeometry_Delaunay(line, 4, tris2.data(), 4, &m2), XM_OK, "Delaunay 全共线");
    c.Check(m2.triangleCount == 0, "Delaunay：全部共线 ⇒ 0 个三角形");

    /* 点数 < 3 ⇒ 空剖分 */
    const XmPoint2 two[2] = {{0.0, 0.0}, {1.0, 0.0}};
    std::vector<int64_t> tris3(3 * 2, 0);
    XmTriMesh m3 = MakeMesh();
    c.Status(XmGeometry_Delaunay(two, 2, tris3.data(), 2, &m3), XM_OK, "Delaunay 点数不足");
    c.Check(m3.triangleCount == 0, "Delaunay：点数 < 3 ⇒ 0 个三角形");
}

/// 包围体：AABB 精确；空点集给空盒；最小包围球与 OBB 的几何性质
void TestBounding(xmt::Case& c)
{
    const XmPoint3 pts[4] = {{-1.0, -1.0, -1.0}, {1.0, -1.0, -1.0}, {1.0, 1.0, -1.0}, {-1.0, 1.0, 1.0}};
    XmAabb box = MakeAabb();
    XmErrBound err = {};
    c.Status(XmGeometry_Aabb(pts, 4, &box, &err), XM_OK, "AABB 构造");
    c.Check(box.empty == 0, "AABB：非空点集 ⇒ empty = 0");
    c.Near("AABB：x 下界", box.lo[0], -1.0, 0.0, kTolSrc);
    c.Near("AABB：x 上界", box.hi[0], 1.0, 0.0, kTolSrc);
    c.Near("AABB：z 下界", box.lo[2], -1.0, 0.0, kTolSrc);
    c.Near("AABB：z 上界", box.hi[2], 1.0, 0.0, kTolSrc);
    c.Check(err.abs == 0.0, "AABB：精确 ⇒ err.abs = 0");
    c.Check(err.rel == 0.0, "AABB：精确 ⇒ err.rel = 0");

    /* 空点集 ⇒ 空盒（lo > hi + empty 标志） */
    const XmPoint3 dummy{0.0, 0.0, 0.0};
    XmAabb empty = MakeAabb();
    c.Status(XmGeometry_Aabb(&dummy, 0, &empty, &err), XM_OK, "AABB 空点集");
    c.Check(empty.empty == 1, "AABB：空点集 ⇒ empty = 1");
    c.Check(empty.lo[0] > empty.hi[0], "AABB：空点集 ⇒ lo > hi");

    /* 最小包围球：单位立方体顶点 ⇒ 球心在原点、半径 = √3/2 */
    const XmPoint3 cube[8] = {{-1.0, -1.0, -1.0}, {1.0, -1.0, -1.0}, {1.0, 1.0, -1.0},
                              {-1.0, 1.0, -1.0}, {-1.0, -1.0, 1.0}, {1.0, -1.0, 1.0},
                              {1.0, 1.0, 1.0},  {-1.0, 1.0, 1.0}};
    XmSphere sphere = MakeSphere();
    c.Status(XmGeometry_MinEnclosingSphere(cube, 8, &sphere, &err), XM_OK, "最小包围球 构造");
    c.Near("最小包围球：球心 x", sphere.center[0], 0.0, 1.0e-12, kTolSrc);
    c.Near("最小包围球：球心 y", sphere.center[1], 0.0, 1.0e-12, kTolSrc);
    c.Near("最小包围球：球心 z", sphere.center[2], 0.0, 1.0e-12, kTolSrc);
    c.Near("最小包围球：半径", sphere.radius, std::sqrt(3.0), 1.0e-12, kTolSrc);
    c.Check(sphere.radius >= 0.0, "最小包围球：半径 >= 0");

    /* 直径支撑：两点 ⇒ 球心为中点、半径为半长 */
    const XmPoint3 two[2] = {{0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}};
    XmSphere s2 = MakeSphere();
    c.Status(XmGeometry_MinEnclosingSphere(two, 2, &s2, &err), XM_OK, "最小包围球 两点");
    c.Near("最小包围球（两点）：球心", s2.center[0], 1.0, 1.0e-12, kTolSrc);
    c.Near("最小包围球（两点）：半径", s2.radius, 1.0, 1.0e-12, kTolSrc);

    /* OBB：轴对齐盒 ⇒ 正交单位轴 + 右手系 + 半长正确 */
    XmObb obb = MakeObb();
    c.Status(XmGeometry_Obb(cube, 8, &obb, &err), XM_OK, "OBB 构造");
    double norm[3] = {0.0, 0.0, 0.0};
    for (int r = 0; r < 3; ++r) {
        const double n = std::sqrt((obb.axes[(r * 3) + 0] * obb.axes[(r * 3) + 0]) +
                                   (obb.axes[(r * 3) + 1] * obb.axes[(r * 3) + 1]) +
                                   (obb.axes[(r * 3) + 2] * obb.axes[(r * 3) + 2]));
        norm[r] = n;
    }
    c.Near("OBB：第 0 轴为单位向量", norm[0], 1.0, 1.0e-12, kTolSrc);
    c.Near("OBB：第 1 轴为单位向量", norm[1], 1.0, 1.0e-12, kTolSrc);
    c.Near("OBB：第 2 轴为单位向量", norm[2], 1.0, 1.0e-12, kTolSrc);
    const double dot = (obb.axes[0] * obb.axes[3]) + (obb.axes[1] * obb.axes[4]) +
                       (obb.axes[2] * obb.axes[5]);
    c.Near("OBB：两轴正交", dot, 0.0, 1.0e-12, kTolSrc);
    const double det = (obb.axes[0] * ((obb.axes[4] * obb.axes[8]) - (obb.axes[5] * obb.axes[7]))) -
                       (obb.axes[1] * ((obb.axes[3] * obb.axes[8]) - (obb.axes[5] * obb.axes[6]))) +
                       (obb.axes[2] * ((obb.axes[3] * obb.axes[7]) - (obb.axes[4] * obb.axes[6])));
    c.Near("OBB：右手系（det = +1）", det, 1.0, 1.0e-12, kTolSrc);
    c.Near("OBB：第 0 半长", obb.halfExtents[0], 1.0, 1.0e-9, kTolSrc);
}

/// 负路径：空指针 / structSize 不匹配 / NaN ⇒ BAD_PARAM
void TestShapeNegativePaths(xmt::Case& c)
{
    const XmPoint2 pts[3] = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};
    int64_t idx[3] = {0, 0, 0};
    XmConvexHull h = MakeHull();
    c.Status(XmGeometry_ConvexHull(nullptr, 3, idx, 3, &h), XM_BAD_PARAM, "凸包 空指针");

    XmConvexHull h2 = MakeHull();
    h2.structSize = 1u;
    c.Status(XmGeometry_ConvexHull(pts, 3, idx, 3, &h2), XM_BAD_PARAM, "凸包 structSize 不匹配");

    const XmPoint3 bad[2] = {{std::nan(""), 0.0, 0.0}, {1.0, 0.0, 0.0}};
    XmAabb box2 = MakeAabb();
    XmErrBound err = {};
    c.Status(XmGeometry_Aabb(nullptr, 2, &box2, &err), XM_BAD_PARAM, "AABB 空指针");
    c.Status(XmGeometry_Aabb(bad, 2, &box2, &err), XM_BAD_PARAM, "AABB NaN 坐标");
}

}  // namespace

int XmTest_GeometryShape_Run(void)
{
    xmt::Case c;
    c.Reset();
    TestConvexHullGeneral(c);
    TestConvexHullDegenerate(c);
    TestConvexHullCapacity(c);
    TestDelaunayBasic(c);
    TestDelaunayDegenerate(c);
    TestBounding(c);
    TestShapeNegativePaths(c);
    return c.Report("GeometryShape");
}
