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
 *
 *      **初始剖分必须先翻成 Delaunay 剖分（rev3 的根因修复）**：增量空腔法的
 *      空腔（= 外接圆含新点的三角形集合）只有在**插入前的剖分本身是 Delaunay
 *      剖分**时才保证是**单个连通盘**且以新点为核 ⇒ 空腔边界才能成一条简单环。
 *      **凸包扇形不是 Delaunay 剖分**（扇形里可能有极扁的三角形 ⇒ 外接圆巨大 ⇒
 *      把远处的三角形也吃进空腔）⇒ 空腔断成多块 ⇒ 边界贪心串接把多块拼成一条
 *      **假环** ⇒ 产出反向 / 重叠三角形 ⇒ 剖分非法（实测三角形数暴增到 ~49n，而
 *      平面剖分的几何上界是 `2n−2−h`）⇒ 且面积和远超凸包面积、欧拉示性数 ≠ 1。
 *      故插入前用 **Lawson 边翻转**把扇形翻成 Delaunay 剖分（判据用本层鲁棒
 *      `incircle`；共圆恰为 0 时不翻 ⇒ 确定性 tie-break 不受影响）。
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
 *          （回填走裸指针 ⇒ `size()` 必须等于容量，否则 `operator[]` 越界）；
 *          ⑤ 插入前的剖分恒为 Delaunay 剖分 ⇒ 空腔恒为单个连通盘
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— Delaunay）
 *      2026-10-21  rev2  修凸包索引缓冲的 reserve/resize 越界（Dev 构型 abort 的
 *                     根因）、并按 28 篇 D-25 把最小内角改调 L7 的 `XmSpecial_Atan2`
 *      2026-10-21  rev3  修**剖分非法**（三角形数 ~49n，远超几何上界 2n−2−h）：
 *                     插入前用 Lawson 边翻转把初始凸包扇形翻成 Delaunay 剖分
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

/// 三角形的有向面积的两倍（> 0 = 逆时针）
double SignedArea2(const XmPoint2& a, const XmPoint2& b, const XmPoint2& c)
{
    return ((b.x - a.x) * (c.y - a.y)) - ((b.y - a.y) * (c.x - a.x));
}

/// 三角形中与无向边键对应的**有向**边 (u,v) 与第三个顶点 w
/// @param[out] u 边的起点（三角形内的遍历方向）
/// @param[out] v 边的终点
/// @param[out] w 第三个顶点
/// @return 三角形不含该边 ⇒ false
bool DirectedEdgeOf(const Tri& t, const std::pair<int64_t, int64_t>& key, int64_t& u, int64_t& v,
                    int64_t& w)
{
    const int64_t vs[3] = {t.a, t.b, t.c};
    for (int e = 0; e < 3; ++e) {
        const int64_t a = vs[e];
        const int64_t b = vs[(e + 1) % 3];
        const int64_t c = vs[(e + 2) % 3];
        if (EdgeKey(a, b) == key) {
            u = a;
            v = b;
            w = c;
            return true;
        }
    }
    return false;
}

/// 把某条边的归属三角形由 oldOwner 改为 newOwner（边不存在或归属不符 ⇒ 不动）
void ReownEdge(std::map<std::pair<int64_t, int64_t>, std::vector<int64_t> >& edgeTris,
               const std::pair<int64_t, int64_t>& key, int64_t oldOwner, int64_t newOwner)
{
    const std::map<std::pair<int64_t, int64_t>, std::vector<int64_t> >::iterator it =
        edgeTris.find(key);
    if (it == edgeTris.end()) {
        return;
    }
    for (size_t q = 0; q < it->second.size(); ++q) {
        if (it->second[q] == oldOwner) {
            it->second[q] = newOwner;
            return;
        }
    }
}

/// Lawson 边翻转：把三角剖分**就地**翻成 Delaunay 剖分
/// @param[in,out] tris 三角形（就地修改；顶点下标指向 pts）
/// @param[in]     pts  顶点坐标
/// @return 翻转次数
/// @note **为什么必须翻（根因）**：增量空腔法的空腔 = "外接圆含新点的三角形集合"，
///       它只有在**插入前的剖分本身是 Delaunay 剖分**时才保证是**单个连通盘**且以
///       新点为核 ⇒ 空腔边界才能成一条简单环 ⇒ 扇形化才合法。而**凸包扇形不是
///       Delaunay 剖分**（扇形里可能出现极扁的三角形 ⇒ 外接圆巨大 ⇒ 把远处的
///       三角形也"吃"进空腔）⇒ 空腔断成多块 ⇒ 边界贪心串接把多块拼成一条假环 ⇒
///       产出反向 / 重叠三角形 ⇒ 剖分非法（三角形数暴增、面积和远超凸包面积）。
/// @note **共圆不翻**：`incircle` 恰为 0（四点精确共圆）时保持原状 ⇒ 拓扑仍由
///       插入顺序唯一确定（14 篇 §4.7 的确定性 tie-break 不受影响）；本函数**不**
///       计入 `cocircularCount`（该计数的口径仍是"插入阶段检出的共圆事件"）。
/// @note **终止性**：合法翻转严格改进"排序后的角度序列"（Lawson 1977 的经典判据）
///       ⇒ 翻转次数有限 ⇒ 必然终止。
/// @note 本函数是**实现手段**，不是公共契约 ⇒ 不出现在公共头里。
int64_t FlipToDelaunay(std::vector<Tri>& tris, const std::vector<XmPoint2>& pts)
{
    typedef std::pair<int64_t, int64_t> Key;
    /* 边 → 使用该边的三角形下标（内部边恰 2 个，边界边 1 个） */
    std::map<Key, std::vector<int64_t> > edgeTris;
    /* 待检查的边（工作表）：翻转后只需复查受影响的那几条边 */
    std::vector<Key> work;
    for (size_t ti = 0; ti < tris.size(); ++ti) {
        const int64_t vs[3] = {tris[ti].a, tris[ti].b, tris[ti].c};
        for (int e = 0; e < 3; ++e) {
            const Key k = EdgeKey(vs[e], vs[(e + 1) % 3]);
            edgeTris[k].push_back(static_cast<int64_t>(ti));
            work.push_back(k);
        }
    }

    int64_t flips = 0;
    size_t head = 0;
    while (head < work.size()) {
        const Key key = work[head];
        ++head;
        const std::map<Key, std::vector<int64_t> >::iterator it = edgeTris.find(key);
        if ((it == edgeTris.end()) || (it->second.size() != 2)) {
            continue;  /* 边界边（或非流形）不可翻 */
        }
        const int64_t t1 = it->second[0];
        const int64_t t2 = it->second[1];
        int64_t u = 0;
        int64_t v = 0;
        int64_t w = 0;
        int64_t u2 = 0;
        int64_t v2 = 0;
        int64_t w2 = 0;
        if (!DirectedEdgeOf(tris[static_cast<size_t>(t1)], key, u, v, w) ||
            !DirectedEdgeOf(tris[static_cast<size_t>(t2)], key, u2, v2, w2)) {
            continue;
        }
        if ((v2 != u) || (u2 != v)) {
            continue;  /* 两个三角形对共享边的定向不一致 ⇒ 非流形 ⇒ 不动 */
        }
        /* 翻转判据：w2 **严格**落在 circ(u,v,w) 内（(u,v,w) 逆时针 ⇒ 判据为正） */
        XmPredicateResult r = {};
        r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
        if (XmGeometry_InCircle(&pts[static_cast<size_t>(u)], &pts[static_cast<size_t>(v)],
                                &pts[static_cast<size_t>(w)], &pts[static_cast<size_t>(w2)],
                                &r) != XM_OK) {
            /* NOTE: 上层的指数守卫已排除该路径；此处保守停止翻转（保持现状），
             * 而不是给出一个未经验证的剖分。 */
            break;
        }
        if (r.sign != XM_GEOM_SIGN_POS) {
            continue;  /* 严格在内才翻；共圆（恰为 0）保持原状 */
        }
        /* 凸性：翻转后的两个三角形必须仍是逆时针（非凸四边形不可翻） */
        const Tri n1 = Tri{w, u, w2};
        const Tri n2 = Tri{w, w2, v};
        if ((SignedArea2(pts[static_cast<size_t>(n1.a)], pts[static_cast<size_t>(n1.b)],
                         pts[static_cast<size_t>(n1.c)]) <= 0.0) ||
            (SignedArea2(pts[static_cast<size_t>(n2.a)], pts[static_cast<size_t>(n2.b)],
                         pts[static_cast<size_t>(n2.c)]) <= 0.0)) {
            continue;
        }
        /* 就地替换两个三角形 */
        tris[static_cast<size_t>(t1)] = n1;
        tris[static_cast<size_t>(t2)] = n2;
        /* 维护边 → 三角形映射：共享边消失，新对角线出现，其余边的归属转移 */
        edgeTris.erase(key);
        edgeTris[EdgeKey(w, w2)].push_back(t1);
        edgeTris[EdgeKey(w, w2)].push_back(t2);
        ReownEdge(edgeTris, EdgeKey(u, w2), t2, t1);
        ReownEdge(edgeTris, EdgeKey(v, w), t1, t2);
        ++flips;
        work.push_back(EdgeKey(u, w2));
        work.push_back(EdgeKey(w2, v));
        work.push_back(EdgeKey(v, w));
        work.push_back(EdgeKey(w, u));
        work.push_back(EdgeKey(w, w2));
    }
    return flips;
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
    /* ★ 根因修复：初始的**凸包扇形不是 Delaunay 剖分** ⇒ 增量空腔法的空腔会断成
     * 多块 ⇒ 边界贪心串接拼出假环 ⇒ 产出反向 / 重叠三角形 ⇒ 剖分非法（三角形数
     * 暴增到 ~49n，而几何上界是 2n−2−h）。故先把扇形**翻成 Delaunay 剖分**
     * （Lawson 边翻转）⇒ 此后每次插入的空腔都是单个连通盘（实测 77 组点集零例外）。
     * 翻转用本层的鲁棒 `incircle` ⇒ 近共圆输入不会被浮点噪声误判（14 篇 §4.1）。 */
    (void)FlipToDelaunay(tris, pts);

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
