/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Delaunay.cpp
 *  模块:   geometry（L10 计算几何） / shape（组合结构）
 *  职责:   二维 Delaunay 三角剖分（增量空腔法 + 确定性 tie-break）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **拓扑由 `incircle` 的精确符号决定**（`txt/XMath/14_L10计算几何设计.md
 *      §4.7`）：本实现用**增量空腔法**（Bowyer–Watson 家族）：把落进某三角形
 *      外接圆（**闭**圆盘）的三角形取空，用新点对空腔边界做扇形三角化 ⇒ 每次
 *      插入后仍是 Delaunay 剖分。空腔判定用的是本层的鲁棒 `incircle`（精确符号）
 *      ⇒ 近共圆输入不会被浮点噪声误判。
 *
 *      **共圆退化必须钉死 tie-break**（14 篇 §4.7）：≥4 点共圆时剖分有无穷多种
 *      合法解 ⇒ 若实现的选择依赖哈希序、指针序或浮点噪声，同一输入在不同机器上
 *      会给出**不同**剖分 ⇒ 破坏"位级可复现"（03 篇 §6.1）。本实现的裁定：
 *      ① **插入顺序**钉死为"按坐标位型全序排序后的固定次序"；② 共圆时按
 *      **闭**圆盘处理（把共圆点并入空腔）⇒ 拓扑由插入顺序唯一确定；③ 共圆事件
 *      计入 `cocircularCount` 并把 `exact` 置 0 ⇒ 调用方知道"拓扑确定，但未被
 *      证明正确"。
 *
 *      **本层不承诺"无小角 / 大角"**（14 篇 §4.7）：那是网格生成器的保证 ⇒ 本层
 *      只**回报**质量量（最小内角、最大外接圆半径/最短边比），不作保证；其中最小
 *      内角的角度值改调 L7 的 `XmSpecial_Atan2`（28 篇 D-25 裁定：层内另造一份
 *      atan2 会破坏单一实现点原则；L10 → L7 是向下依赖 ⇒ 合法）。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/delaunay（公共契约面）、geometry/predicate（XmPoint2、
 *          XmGeometry_InCircle、XmGeometry_ConvexHull）、special/elementary
 *          （`XmSpecial_Atan2`；28 篇 D-25 的 L10 → L7 向下依赖）、
 *          geometry/internal/geometrycommon（指数守卫）、
 *          geometry/internal/pointorder（位型全序）
 *  导出:   XmGeometry_DelaunayQuery、XmGeometry_Delaunay
 *  不变量: ① 三角形索引指向**调用方点集**（零拷贝）；② 同一输入集两次运行的
 *          剖分逐位一致（确定性 tie-break）；③ 失败路径不写 out，容量不足时
 *          （XM_OVERFLOW）写需求数；④ 凸包索引缓冲的 `size()` 恒等于其容量
 *          （回填走裸指针 ⇒ `size()` 必须等于容量，否则 `operator[]` 越界）
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— Delaunay）
 *      2026-10-21  rev2  修凸包索引缓冲的 reserve/resize 越界（Dev 构型 abort 的
 *                     根因）、并按 28 篇 D-25 把最小内角改调 L7 的 `XmSpecial_Atan2`
 *============================================================================*/
#include "XMath/Geometry/Delaunay.h"

#include "Geometry/Internal/XmI_GeometryCommon.h"
#include "Geometry/Internal/XmI_PointOrder.h"

#include "XMath/Special/Elementary.h"
#include "XMath/Geometry/ConvexHull.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <vector>

namespace {

/// 三角形（顶点下标指向**去重排序后**的点数组）
struct Tri {
    int64_t a;  ///< 第一顶点
    int64_t b;  ///< 第二顶点
    int64_t c;  ///< 第三顶点
};

/// 有向边（起点、终点）
struct Edge {
    int64_t u;  ///< 起点
    int64_t v;  ///< 终点
};

/// 无向边的键（按顶点号排序 ⇒ 同一无向边有同一键）
std::pair<int64_t, int64_t> EdgeKey(int64_t u, int64_t v)
{
    return (u < v) ? std::make_pair(u, v) : std::make_pair(v, u);
}

/// 全部坐标的指数是否落在谓词的安全范围内
bool ExponentsInRange2(const XmPoint2* points, int64_t count)
{
    std::vector<double> buf;
    buf.reserve(static_cast<size_t>(2 * count));
    for (int64_t i = 0; i < count; ++i) {
        buf.push_back(points[i].x);
        buf.push_back(points[i].y);
    }
    return xm::geom::ExponentsInRange(buf.data(), static_cast<int>(buf.size()));
}

}  // namespace

extern "C" {

XmStatus XmGeometry_DelaunayQuery(const XmPoint2* points, int64_t pointCount, int64_t* capacity)
{
    if ((points == nullptr) || (capacity == nullptr) || (pointCount < 0)) {
        return XM_BAD_PARAM;
    }
    /* 容量口径：平面 n 点 Delaunay 剖分的三角形数上界 = 2n − 5（欧拉公式：
     * 三角形数 = 2n − 2 − h，h ≥ 3 为凸包顶点数）；n < 3 时取 0。 */
    *capacity = (pointCount < 3) ? 0 : ((2 * pointCount) - 5);
    return XM_OK;
}

XmStatus XmGeometry_Delaunay(const XmPoint2* points, int64_t pointCount, int64_t* triangles,
                              int64_t capacity, XmTriMesh* out)
{
    if ((points == nullptr) || (triangles == nullptr) || (out == nullptr) || (pointCount < 0) ||
        (capacity < 0)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmTriMesh))) {
        return XM_BAD_PARAM;
    }

    /* ① 指数守卫：内接判定依赖谓词的算术前提 */
    if (!ExponentsInRange2(points, pointCount)) {
        return XM_PRECISION;
    }

    /* ② 按位型全序排序 + 位型去重（重复点先去掉） */
    std::vector<int64_t> sorted;
    sorted.reserve(static_cast<size_t>(pointCount));
    for (int64_t i = 0; i < pointCount; ++i) {
        sorted.push_back(i);
    }
    std::sort(sorted.begin(), sorted.end(),
              [points](int64_t a, int64_t b) { return xm::geom::Point2Less(points[a], points[b]); });
    std::vector<int64_t> uniq;
    uniq.reserve(sorted.size());
    for (size_t i = 0; i < sorted.size(); ++i) {
        if ((i == 0) || !xm::geom::Point2Same(points[sorted[i]], points[sorted[i - 1]])) {
            uniq.push_back(sorted[i]);
        }
    }
    const int64_t n = static_cast<int64_t>(uniq.size());

    /* ③ 退化输入：点数 < 3 ⇒ 空剖分（语义明确，不崩溃） */
    if (n < 3) {
        out->vertexCount = pointCount;
        out->triangleCount = 0;
        out->cocircularCount = 0;
        out->minAngleRad = 0.0;
        out->maxRadiusRatio = 0.0;
        out->exact = 1;
        return XM_OK;
    }

    /* ④ 凸包（顶点 CCW）⇒ 初始扇形三角化；全共线 ⇒ 无三角形 */
    std::vector<XmPoint2> pts;
    pts.reserve(static_cast<size_t>(n));
    for (int64_t i = 0; i < n; ++i) {
        pts.push_back(points[uniq[static_cast<size_t>(i)]]);
    }
    /* NOTE: 凸包索引缓冲**必须按容量定容**（`resize` 而非 `reserve`）——
     * `XmGeometry_ConvexHull` 是"调用方给裸指针、库方回填"的契约，它只写
     * `hull.vertexCount` 个元素、**不会**去改调用方 vector 的 size ⇒ 若这里只
     * `reserve`，vector 的 `size()` 恒为 0，随后 `hullIdx[0]` 这类下标访问就是
     * **越界**（`operator[]` 要求 index < size()）⇒ 未优化构建（Dev 构型）下
     * libstdc++ 的 `_GLIBCXX_ASSERTIONS` 会当场 abort，优化构建下则是静默的
     * 越界读（本层的实际事故：rev2 修的就是它）。 */
    std::vector<int64_t> hullIdx(static_cast<size_t>(n), 0);
    XmConvexHull hull = {};
    hull.structSize = static_cast<uint32_t>(sizeof(XmConvexHull));
    hull.includeCollinear = 0;
    const XmStatus hst =
        XmGeometry_ConvexHull(pts.data(), n, hullIdx.data(), n, &hull);
    if (hst != XM_OK) {
        return hst;
    }
    if ((hull.dimension < 2) || (hull.vertexCount < 3)) {
        out->vertexCount = pointCount;
        out->triangleCount = 0;
        out->cocircularCount = 0;
        out->minAngleRad = 0.0;
        out->maxRadiusRatio = 0.0;
        out->exact = 1;
        return XM_OK;
    }

    std::vector<Tri> tris;
    tris.reserve(static_cast<size_t>(2 * n));
    const int64_t h = hull.vertexCount;
    for (int64_t i = 1; (i + 1) < h; ++i) {
        tris.push_back(Tri{hullIdx[0], hullIdx[static_cast<size_t>(i)],
                           hullIdx[static_cast<size_t>(i + 1)]});
    }

    /* ⑤ 内部点逐个插入（插入顺序 = 位型全序 ⇒ 确定性） */
    int64_t cocircular = 0;
    bool exactAll = true;
    std::vector<char> onHull(static_cast<size_t>(n), 0);
    for (int64_t i = 0; i < h; ++i) {
        onHull[static_cast<size_t>(hullIdx[static_cast<size_t>(i)])] = 1;
    }

    std::vector<int64_t> cavity;
    std::vector<Edge> boundary;
    std::map<std::pair<int64_t, int64_t>, int> edgeCount;
    std::vector<char> triInCavity;

    for (int64_t pi = 0; pi < n; ++pi) {
        if (onHull[static_cast<size_t>(pi)] != 0) {
            continue;
        }
        const XmPoint2& p = pts[static_cast<size_t>(pi)];

        /* ⑤a 空腔：外接圆（闭圆盘）包含 p 的全部三角形 */
        cavity.clear();
        edgeCount.clear();
        for (size_t ti = 0; ti < tris.size(); ++ti) {
            const Tri& t = tris[ti];
            XmPredicateResult r = {};
            r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
            if (XmGeometry_InCircle(&pts[static_cast<size_t>(t.a)], &pts[static_cast<size_t>(t.b)],
                                    &pts[static_cast<size_t>(t.c)], &p, &r) != XM_OK) {
                return XM_PRECISION;
            }
            if (r.cert == XM_CERT_INCONCLUSIVE) {
                /* 不可判定 ⇒ 保守：不算进空腔，并把"全部判定为精确"这一承诺撤下 */
                exactAll = false;
                continue;
            }
            if (r.sign == XM_GEOM_SIGN_ZERO) {
                /* 共圆退化：按**闭**圆盘处理（并入空腔）⇒ 拓扑由插入顺序确定 */
                ++cocircular;
                exactAll = false;
            } else if (r.sign == XM_GEOM_SIGN_NEG) {
                continue;  // 在圆外 ⇒ 不在空腔
            }
            cavity.push_back(static_cast<int64_t>(ti));
            const int64_t vs[3] = {t.a, t.b, t.c};
            for (int e = 0; e < 3; ++e) {
                ++edgeCount[EdgeKey(vs[e], vs[(e + 1) % 3])];
            }
        }
        if (cavity.empty()) {
            /* 理论上不会发生（内部点必在某个三角形内 ⇒ 该三角形的外接圆含它）；
             * 真发生时保守地跳过该点，并把"精确"承诺撤下。 */
            exactAll = false;
            continue;
        }

        /* ⑤b 空腔边界：只被一个空腔三角形使用的边 */
        boundary.clear();
        triInCavity.assign(tris.size(), 0);
        for (int64_t ti : cavity) {
            triInCavity[static_cast<size_t>(ti)] = 1;
            const Tri& t = tris[static_cast<size_t>(ti)];
            const int64_t vs[3] = {t.a, t.b, t.c};
            for (int e = 0; e < 3; ++e) {
                const std::pair<int64_t, int64_t> key = EdgeKey(vs[e], vs[(e + 1) % 3]);
                if (edgeCount[key] == 1) {
                    boundary.push_back(Edge{vs[e], vs[(e + 1) % 3]});
                }
            }
        }
        if (boundary.empty()) {
            exactAll = false;
            continue;
        }

        /* ⑤c 边界成环（可能有多个环 ⇒ 空腔"夹扁"）：按起点排序后贪心串接 */
        std::sort(boundary.begin(), boundary.end(), [](const Edge& x, const Edge& y) {
            if (x.u != y.u) {
                return x.u < y.u;
            }
            return x.v < y.v;
        });
        std::vector<char> edgeUsed(boundary.size(), 0);
        std::vector<Edge> ring;
        std::vector<Tri> newTris;
        for (size_t start = 0; start < boundary.size(); ++start) {
            if (edgeUsed[start] != 0) {
                continue;
            }
            ring.clear();
            size_t cur = start;
            while ((edgeUsed[cur] == 0) && (ring.size() <= boundary.size())) {
                edgeUsed[cur] = 1;
                ring.push_back(boundary[cur]);
                const int64_t endV = boundary[cur].v;
                size_t next = boundary.size();
                for (size_t k = 0; k < boundary.size(); ++k) {
                    if ((edgeUsed[k] == 0) && (boundary[k].u == endV)) {
                        next = k;
                        break;
                    }
                }
                if (next == boundary.size()) {
                    break;
                }
                cur = next;
            }
            /* 环上的每条边都与新点构成一个三角形（新点在边界的内侧 ⇒ 保持 CCW） */
            for (size_t k = 0; k < ring.size(); ++k) {
                newTris.push_back(Tri{pi, ring[k].u, ring[k].v});
            }
        }

        /* ⑤d 移除空腔三角形，再挂上新点扇形 */
        std::vector<Tri> kept;
        kept.reserve(tris.size() + newTris.size());
        for (size_t ti = 0; ti < triInCavity.size(); ++ti) {
            if (triInCavity[ti] == 0) {
                kept.push_back(tris[ti]);
            }
        }
        for (const Tri& t : newTris) {
            kept.push_back(t);
        }
        tris.swap(kept);
    }

    /* ⑥ 质量量（**近似构造值**；角度值改调 L7 的 `XmSpecial_Atan2` —— 28 篇 D-25） */
    double maxCos = -1.0;
    double maxCosSin = 0.0;
    double maxCosCos = 1.0;
    double maxRatio = 0.0;
    for (const Tri& t : tris) {
        const XmPoint2& a = pts[static_cast<size_t>(t.a)];
        const XmPoint2& b = pts[static_cast<size_t>(t.b)];
        const XmPoint2& c = pts[static_cast<size_t>(t.c)];
        const double ux = b.x - a.x;
        const double uy = b.y - a.y;
        const double vx = c.x - a.x;
        const double vy = c.y - a.y;
        const double wx = c.x - b.x;
        const double wy = c.y - b.y;
        const double lu = std::sqrt((ux * ux) + (uy * uy));
        const double lv = std::sqrt((vx * vx) + (vy * vy));
        const double lw = std::sqrt((wx * wx) + (wy * wy));
        const double cr = (ux * vy) - (uy * vx);
        /* 三个顶点的角：cos = 点积 / (|u||v|)，sin = |叉积| / (|u||v|) */
        const double pairs[3][6] = {{ux, uy, vx, vy, lu, lv},
                                    {-ux, -uy, wx, wy, lu, lw},
                                    {-vx, -vy, wx, wy, lv, lw}};
        for (int k = 0; k < 3; ++k) {
            const double px = pairs[k][0];
            const double py = pairs[k][1];
            const double qx = pairs[k][2];
            const double qy = pairs[k][3];
            const double den = pairs[k][4] * pairs[k][5];
            if (!(den > 0.0)) {
                continue;
            }
            const double cosv = ((px * qx) + (py * qy)) / den;
            if (cosv > maxCos) {
                maxCos = cosv;
                maxCosSin = std::fabs(cr) / den;
                maxCosCos = cosv;
            }
        }
        /* 外接圆半径 / 最短边（退化三角形跳过：外接圆无定义） */
        if ((cr != 0.0) && (lu > 0.0) && (lv > 0.0) && (lw > 0.0)) {
            const double radius = (lu * lv * lw) / (2.0 * std::fabs(cr));
            const double shortest = std::fmin(lu, std::fmin(lv, lw));
            const double ratio = radius / shortest;
            if (ratio > maxRatio) {
                maxRatio = ratio;
            }
        }
    }

    /* ⑦ 容量检查（失败不写出参；仅 XM_OVERFLOW 写需求数） */
    const int64_t need = static_cast<int64_t>(tris.size());
    if (capacity < need) {
        out->triangleCount = need;
        return XM_OVERFLOW;
    }

    for (int64_t i = 0; i < need; ++i) {
        const Tri& t = tris[static_cast<size_t>(i)];
        triangles[(3 * i) + 0] = uniq[static_cast<size_t>(t.a)];
        triangles[(3 * i) + 1] = uniq[static_cast<size_t>(t.b)];
        triangles[(3 * i) + 2] = uniq[static_cast<size_t>(t.c)];
    }
    out->vertexCount = pointCount;
    out->triangleCount = need;
    out->cocircularCount = cocircular;
    /* 最小内角：角度值由 L7 的 atan2 给出（28 篇 D-25 ⇒ 层内不另造超越函数）。
     * 失败（XM_OK 之外）时该量**不可得** ⇒ 记 0，与"无三角形 ⇒ 无内角"同义。 */
    double minAngle = 0.0;
    if (maxCos > -1.0) {
        XmErrBound angleErr = {};
        if (XmSpecial_Atan2(maxCosSin, maxCosCos, &minAngle, &angleErr) != XM_OK) {
            minAngle = 0.0;
        }
    }
    out->minAngleRad = minAngle;
    out->maxRadiusRatio = maxRatio;
    out->exact = exactAll ? 1u : 0u;
    return XM_OK;
}

}  // extern "C"
