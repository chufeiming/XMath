/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ConvexHull.cpp
 *  模块:   geometry（L10 计算几何） / shape（组合结构）
 *  职责:   Andrew monotone chain 凸包（2D，含全部退化形态）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **转角判定必须走本层的鲁棒谓词**（`txt/XMath/14_L10计算几何设计.md §4.6`）：
 *      凸包的正确性完全压在"这三个点是左转还是右转"上 ⇒ 若用普通浮点叉积，近共线
 *      的输入会被浮点噪声误判为凸/凹 ⇒ 凸包**错了却看不出来**。故本实现每次转角
 *      判定都调用 `XmGeometry_Orient2d`（精确符号）。
 *
 *      **顶点一律逆时针输出**（14 篇 §4.6）：与 `XmGeometry_Orient2d` 的"左侧为
 *      正"配套 ⇒ 调用方拿到顶点序列后可直接用本层的谓词判内点。
 *
 *      **排序键必须是全序，不能是浮点比较**（14 篇 §4.6）：IEEE 比较认为
 *      `-0.0 == +0.0`，但二者位型不同 ⇒ 若排序用数值相等，相等元素之间的相对
 *      次序就依赖排序实现 ⇒ **破坏位级可复现**（03 篇 §6）。故本实现按位型建立
 *      全序（先符号位、再幅值），去重亦按**位型相等**。
 *
 *      **退化是结论，不是错误**（14 篇 §4.6 / §5）：全重合 ⇒ `dimension = 0`；
 *      全共线 ⇒ `dimension = 1`；一般位置 ⇒ `dimension = 2`。空点集返回
 *      `dimension = -1` 与零顶点，**不得崩溃**。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/convexhull（公共契约面）、geometry/predicate（XmPoint2、
 *          XmGeometry_Orient2d）、geometry/internal/geometrycommon（指数守卫）、
 *          geometry/internal/pointorder（位型全序）
 *  导出:   XmGeometry_ConvexHullQuery、XmGeometry_ConvexHull
 *  不变量: ① 顶点索引指向**调用方点集**（零拷贝），调用方须保证点集寿命覆盖
 *          结果寿命；② 顶点顺序恒为逆时针（dimension == 2 时）；③ 失败路径不写
 *          out（22 篇 §3.1），容量不足时（XM_OVERFLOW）写需求数
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 凸包）
 *============================================================================*/
#include "XMath/Geometry/ConvexHull.h"

#include "Geometry/Internal/XmI_GeometryCommon.h"
#include "Geometry/Internal/XmI_PointOrder.h"

#include <algorithm>
#include <cstdint>
#include <vector>

namespace {

/// 转角判定的结果：+1 = 左转（凸）、-1 = 右转（凹）、0 = 共线、2 = 不可判定
constexpr int kTurnLeft = 1;
constexpr int kTurnRight = -1;
constexpr int kTurnCollinear = 0;
constexpr int kTurnUnknown = 2;

/// 三个点的转角（走本层鲁棒谓词 ⇒ 符号精确）
/// @return kTurnLeft / kTurnRight / kTurnCollinear；不可判定时返回 kTurnUnknown
int Turn(const XmPoint2& a, const XmPoint2& b, const XmPoint2& c)
{
    XmPredicateResult r = {};
    r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
    if (XmGeometry_Orient2d(&a, &b, &c, &r) != XM_OK) {
        return kTurnUnknown;
    }
    if (r.cert == XM_CERT_INCONCLUSIVE) {
        return kTurnUnknown;
    }
    if (r.sign == XM_GEOM_SIGN_POS) {
        return kTurnLeft;
    }
    if (r.sign == XM_GEOM_SIGN_NEG) {
        return kTurnRight;
    }
    return kTurnCollinear;
}

/// 全部坐标的指数是否落在谓词的安全范围内（越界 ⇒ 转角判定不可靠）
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

/// 是否全部共线（以首两个不同点为基准）
/// @return 0 = 共线；1 = 不共线；2 = 不可判定
int AllCollinear(const XmPoint2* points, const std::vector<int64_t>& uniq)
{
    if (uniq.size() < 3) {
        return 0;
    }
    const XmPoint2& p0 = points[uniq[0]];
    const XmPoint2& p1 = points[uniq[1]];
    for (size_t i = 2; i < uniq.size(); ++i) {
        const int t = Turn(p0, p1, points[uniq[i]]);
        if (t == kTurnUnknown) {
            return 2;
        }
        if (t != kTurnCollinear) {
            return 1;
        }
    }
    return 0;
}

}  // namespace

extern "C" {

XmStatus XmGeometry_ConvexHullQuery(const XmPoint2* points, int64_t pointCount, int64_t* capacity)
{
    if ((points == nullptr) || (capacity == nullptr) || (pointCount < 0)) {
        return XM_BAD_PARAM;
    }
    /* 容量口径：**上界 = pointCount**（凸包顶点必为输入点的子集，去重后更少）
     * ⇒ 调用方按 pointCount 分配缓冲即**永不**触发 XM_OVERFLOW。 */
    *capacity = pointCount;
    return XM_OK;
}

XmStatus XmGeometry_ConvexHull(const XmPoint2* points, int64_t pointCount, int64_t* indices,
                                int64_t capacity, XmConvexHull* out)
{
    if ((points == nullptr) || (indices == nullptr) || (out == nullptr) || (pointCount < 0) ||
        (capacity < 0)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmConvexHull))) {
        return XM_BAD_PARAM;
    }
    /* includeCollinear 是**入参兼回填**：调用方在调用前填好，本层按它执行 */
    const uint8_t includeCollinear = out->includeCollinear;

    /* ① 指数守卫：转角判定依赖谓词的算术前提 ⇒ 越界时**诚实报告精度不足**，
     *    而不是给出一个可能错的凸包。 */
    if (!ExponentsInRange2(points, pointCount)) {
        return XM_PRECISION;
    }

    /* ② 按位型全序排序 + 位型去重 */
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

    /* ③ 退化形态判定 */
    int32_t dimension = -1;
    std::vector<int64_t> hull;
    if (uniq.empty()) {
        dimension = -1;
    } else if (uniq.size() == 1) {
        dimension = 0;
        hull.push_back(uniq[0]);
    } else {
        const int coll = AllCollinear(points, uniq);
        if (coll == 2) {
            return XM_PRECISION;
        }
        if (coll == 0) {
            /* 全部共线 ⇒ 退化**线段**（不是多边形） */
            dimension = 1;
            if (includeCollinear != 0u) {
                /* 共线点全收：排序后的次序即**线上的次序**（纵向线段按 y 排） */
                hull = uniq;
            } else {
                hull.push_back(uniq.front());
                hull.push_back(uniq.back());
            }
        } else {
            dimension = 2;
            /* ④ Andrew monotone chain：下凸壳 + 上凸壳 */
            std::vector<int64_t> lower;
            lower.reserve(uniq.size());
            for (size_t i = 0; i < uniq.size(); ++i) {
                while (lower.size() >= 2) {
                    const int t = Turn(points[lower[lower.size() - 2]],
                                       points[lower[lower.size() - 1]], points[uniq[i]]);
                    if (t == kTurnUnknown) {
                        return XM_PRECISION;
                    }
                    const bool keep = (t == kTurnLeft) ||
                                      ((t == kTurnCollinear) && (includeCollinear != 0u));
                    if (keep) {
                        break;
                    }
                    lower.pop_back();
                }
                lower.push_back(uniq[i]);
            }
            std::vector<int64_t> upper;
            upper.reserve(uniq.size());
            for (size_t i = uniq.size(); i-- > 0;) {
                while (upper.size() >= 2) {
                    const int t = Turn(points[upper[upper.size() - 2]],
                                       points[upper[upper.size() - 1]], points[uniq[i]]);
                    if (t == kTurnUnknown) {
                        return XM_PRECISION;
                    }
                    const bool keep = (t == kTurnLeft) ||
                                      ((t == kTurnCollinear) && (includeCollinear != 0u));
                    if (keep) {
                        break;
                    }
                    upper.pop_back();
                }
                upper.push_back(uniq[i]);
            }
            /* 两壳的首尾是同一个点 ⇒ 各去掉一个，避免重复 */
            hull.reserve(lower.size() + upper.size());
            for (size_t i = 0; (i + 1) < lower.size(); ++i) {
                hull.push_back(lower[i]);
            }
            for (size_t i = 0; (i + 1) < upper.size(); ++i) {
                hull.push_back(upper[i]);
            }
        }
    }

    /* ⑤ 容量检查（失败不写出参；仅 XM_OVERFLOW 写需求数） */
    const int64_t need = static_cast<int64_t>(hull.size());
    if (capacity < need) {
        out->vertexCount = need;
        return XM_OVERFLOW;
    }

    for (size_t i = 0; i < hull.size(); ++i) {
        indices[i] = hull[i];
    }
    out->vertexCount = need;
    out->pointCount = pointCount;
    out->dimension = dimension;
    out->includeCollinear = includeCollinear;
    return XM_OK;
}

}  // extern "C"
