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
 *
 *      **剖分的"合法性"必须由几何量独立核对**（14 篇 §6 第 9 条）：Delaunay 剖分
 *      的三角形数有**严格的几何计数**（`2n − 2 − h`，h = 凸包顶点数）⇒ 一旦
 *      剖分本身非法（空腔断成多块 ⇒ 边界拼出假环 ⇒ 反向 / 重叠三角形），三角形数
 *      就会暴增到 ~49n ⇒ **光看"调用成功"抓不住**。故本套件用三条**独立于库内
 *      实现**的判据交叉核对：① 三角形数 = `2n − 2 − h`；② Σ 三角形面积 = 凸包
 *      面积（鞋带公式在测试侧重算）；③ 欧拉示性数 `V − E + F = 1` 且每条边至多
 *      被 2 个三角形共用。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Geometry/{ConvexHull,Delaunay,Bounding}.h
 *  导出:   XmTest_GeometryShape_Run
 *  不变量: ① 失败不写出参；② 同一输入两次构造结果逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 组合结构测试）
 *      2026-10-21  rev2  补 Delaunay 剖分**合法性**的反例锚（多档 n：三角形数
 *                     = 2n−2−h / 面积独立核对 / 欧拉示性数 / 边流形）；该组断言
 *                     在"Delaunay rev3 的扇形翻转修复"被去掉时全红
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Geometry/Bounding.h"
#include "XMath/Geometry/ConvexHull.h"
#include "XMath/Geometry/Delaunay.h"

#include <cmath>
#include <cstdint>
#include <map>
#include <set>
#include <utility>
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

/// 确定性点集生成器（LCG；与 bench 的输入源同构 ⇒ 跨平台逐位可复现，03 篇 §6.1）
struct Lcg {
    uint64_t state;  ///< LCG 状态
    explicit Lcg(uint64_t seed) : state(seed) {}
    uint64_t next()
    {
        state = (state * 6364136223846793005ULL) + 1442695040888963407ULL;
        return state >> 11;
    }
    /// [0, 1) 均匀分布
    double unit() { return static_cast<double>(next()) * (1.0 / 9007199254740992.0); }
};

/// 均匀随机点集（[0,1]² 内；一般位置 ⇒ 不含共线 / 共圆退化）
std::vector<XmPoint2> MakeRandomPoints(int64_t n, uint64_t seed)
{
    Lcg rng(seed);
    std::vector<XmPoint2> pts(static_cast<size_t>(n));
    for (int64_t i = 0; i < n; ++i) {
        pts[static_cast<size_t>(i)].x = rng.unit();
        pts[static_cast<size_t>(i)].y = rng.unit();
    }
    return pts;
}

/// 多边形面积（鞋带公式；**测试侧独立实现**，不复用库内代码 ⇒ 构成外部对照）
double PolygonArea(const std::vector<XmPoint2>& poly)
{
    double s = 0.0;
    for (size_t i = 0; i < poly.size(); ++i) {
        const XmPoint2& p = poly[i];
        const XmPoint2& q = poly[(i + 1) % poly.size()];
        s += (p.x * q.y) - (q.x * p.y);
    }
    return s / 2.0;
}

/// Delaunay 剖分的**合法性**（多档 n 的反例锚）
///
/// @note 这组断言是 Delaunay rev3 的**反例锚**：去掉"插入前把初始凸包扇形翻成
///       Delaunay 剖分"这一步后，增量空腔法的空腔会断成多块 ⇒ 边界贪心串接拼出
///       **假环** ⇒ 产出反向 / 重叠三角形 ⇒ 三角形数暴增到 ~49n（几何上界是
///       `2n − 2 − h`）、面积和远超凸包面积、欧拉示性数 ≠ 1 ⇒ **本组断言全红**。
/// @note 判据全部**独立于库内实现**：h 与凸包面积由 `XmGeometry_ConvexHull` 取得，
///       面积由测试侧的鞋带公式重算，欧拉示性数由测试侧自行数边。
void TestDelaunayPlanarity(xmt::Case& c)
{
    const int64_t sizes[4] = {24, 64, 150, 400};
    for (int64_t si = 0; si < 4; ++si) {
        const int64_t n = sizes[si];
        const std::vector<XmPoint2> pts =
            MakeRandomPoints(n, 0x2b18c002ULL + static_cast<uint64_t>(n));

        /* ① 凸包：独立取得 h 与凸包面积（外部对照） */
        int64_t hcap = 0;
        c.Status(XmGeometry_ConvexHullQuery(pts.data(), n, &hcap), XM_OK, "Delaunay 凸包容量查询");
        std::vector<int64_t> hidx(static_cast<size_t>(hcap > 0 ? hcap : 1), 0);
        XmConvexHull hull = MakeHull();
        c.Status(XmGeometry_ConvexHull(pts.data(), n, hidx.data(), hcap, &hull), XM_OK,
                 "Delaunay 凸包构造");
        const int64_t h = hull.vertexCount;
        std::vector<XmPoint2> hpoly;
        hpoly.reserve(static_cast<size_t>(h > 0 ? h : 1));
        for (int64_t i = 0; i < h; ++i) {
            hpoly.push_back(pts[static_cast<size_t>(hidx[static_cast<size_t>(i)])]);
        }
        const double hullArea = std::fabs(PolygonArea(hpoly));

        /* ② 两段式第一步给出的容量必须**一次到位**（不得被迫 XM_OVERFLOW） */
        int64_t cap = 0;
        c.Status(XmGeometry_DelaunayQuery(pts.data(), n, &cap), XM_OK, "Delaunay 容量查询");
        std::vector<int64_t> tris(static_cast<size_t>((cap > 0 ? cap : 1) * 3), 0);
        XmTriMesh m = MakeMesh();
        XmStatus st = XmGeometry_Delaunay(pts.data(), n, tris.data(), cap, &m);
        c.Status(st, XM_OK, "Delaunay 构造：按容量查询的容量一次到位");
        if (st == XM_OVERFLOW) {
            /* 容量不足 ⇒ 按需求数扩容后重试（22 篇 §3.1 的两段式），
             * **并继续核对几何量** ⇒ 剖分本身非法时，下面的判据必须变红
             * （只靠"构造成功"抓不住剖分非法 —— 这是本组断言存在的理由）。 */
            const int64_t need = m.triangleCount;
            tris.assign(static_cast<size_t>((need > 0 ? need : 1) * 3), 0);
            st = XmGeometry_Delaunay(pts.data(), n, tris.data(), need, &m);
            c.Status(st, XM_OK, "Delaunay 构造：按需求数扩容后重试");
        }
        if (st != XM_OK) {
            continue;
        }

        /* ③ 三角形数 = 2n − 2 − h（平面三角剖分的几何计数；h = 凸包顶点数） */
        const int64_t expectF = (2 * n) - 2 - h;
        c.Check(m.triangleCount == expectF, "Delaunay：三角形数 = 2n − 2 − h");

        /* ④ 逐三角形核对：朝向 / 退化 / 面积累加 / 边流形 / 顶点覆盖 */
        double sumArea = 0.0;
        bool allCcw = true;
        bool anyDegenerate = false;
        bool anyOob = false;
        int64_t nonManifold = 0;
        std::map<std::pair<int64_t, int64_t>, int> edgeUse;
        std::set<int64_t> usedVerts;
        for (int64_t t = 0; t < m.triangleCount; ++t) {
            const int64_t a = tris[static_cast<size_t>((3 * t) + 0)];
            const int64_t b = tris[static_cast<size_t>((3 * t) + 1)];
            const int64_t cc = tris[static_cast<size_t>((3 * t) + 2)];
            if ((a < 0) || (a >= n) || (b < 0) || (b >= n) || (cc < 0) || (cc >= n)) {
                anyOob = true;
                continue;
            }
            usedVerts.insert(a);
            usedVerts.insert(b);
            usedVerts.insert(cc);
            const XmPoint2& pa = pts[static_cast<size_t>(a)];
            const XmPoint2& pb = pts[static_cast<size_t>(b)];
            const XmPoint2& pc = pts[static_cast<size_t>(cc)];
            const double cr = ((pb.x - pa.x) * (pc.y - pa.y)) - ((pb.y - pa.y) * (pc.x - pa.x));
            sumArea += std::fabs(cr) * 0.5;
            if (cr < 0.0) {
                allCcw = false;
            }
            if (cr == 0.0) {
                anyDegenerate = true;
            }
            const int64_t vs[3] = {a, b, cc};
            for (int e = 0; e < 3; ++e) {
                const int64_t u = vs[e];
                const int64_t v = vs[(e + 1) % 3];
                edgeUse[(u < v) ? std::make_pair(u, v) : std::make_pair(v, u)] += 1;
            }
        }
        c.Check(!anyOob, "Delaunay：三角形索引不越界");
        c.Check(allCcw, "Delaunay：三角形顶点序恒为逆时针");
        c.Check(!anyDegenerate, "Delaunay：无零面积（退化）三角形");
        c.Check(static_cast<int64_t>(usedVerts.size()) == n, "Delaunay：全部输入点都在剖分里");
        for (const auto& kv : edgeUse) {
            if (kv.second > 2) {
                ++nonManifold;
            }
        }
        c.Check(nonManifold == 0, "Delaunay：每条边至多被 2 个三角形共用（流形）");

        /* ⑤ 面积独立核对：Σ|三角形面积| = 凸包面积（剖分覆盖凸包且互不重叠） */
        c.Rel("Delaunay：Σ 三角形面积 = 凸包面积", sumArea, hullArea, 1.0e-12, kTolSrc);

        /* ⑥ 欧拉示性数 V − E + F = 1（剖分是一个圆盘，不是带洞 / 自交的多面体） */
        const int64_t euler =
            static_cast<int64_t>(usedVerts.size()) - static_cast<int64_t>(edgeUse.size()) +
            m.triangleCount;
        c.Check(euler == 1, "Delaunay：欧拉示性数 V − E + F = 1");
    }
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
    TestDelaunayPlanarity(c);
    TestBounding(c);
    TestShapeNegativePaths(c);
    return c.Report("GeometryShape");
}
