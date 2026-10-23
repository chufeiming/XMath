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
 *
 *      **层内临时缓冲走 Core 的分配原语**（28 篇 D-45 ③；25 篇 §3）：Andrew 单调链
 *      需要五块与**点数成正比**的索引缓冲（排序 / 去重 / 下凸壳 / 上凸壳 / 凸包）
 *      ⇒ 分配量由**调用方**决定 ⇒ 无可证上界 ⇒ 不能走"有界分配"路线。本仓以
 *      `-fno-exceptions` 构建 ⇒ `std::vector` 分配失败会 `std::terminate`
 *      （**进程终止**）而不是返回 `XM_OOM` ⇒ 故改走 `XmMem_Alloc` 并**显式判
 *      NULL** ⇒ 失败返回 `XM_OOM` 且**不写任何出参**（22 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/convexhull（公共契约面）、geometry/predicate（XmPoint2、
 *          XmGeometry_Orient2d）、geometry/internal/geometrycommon（指数守卫）、
 *          geometry/internal/pointorder（位型全序）、
 *          geometry/internal/alloc（层内临时缓冲：经 Core 分配原语申请，
 *          分配失败 ⇒ XM_OOM）
 *  导出:   XmGeometry_ConvexHullQuery、XmGeometry_ConvexHull
 *  不变量: ① 顶点索引指向**调用方点集**（零拷贝），调用方须保证点集寿命覆盖
 *          结果寿命；② 顶点顺序恒为逆时针（dimension == 2 时）；③ 失败路径不写
 *          out（22 篇 §3.1），容量不足时（XM_OVERFLOW）写需求数
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev2  动态内存归口：五块索引缓冲改走 Core 的分配原语
 *                       （`XmMem_Alloc` + 判 NULL）⇒ 分配失败返回 XM_OOM，**不**
 *                       进程终止（28 篇 D-45 ③；25 篇 §3）；指数守卫改走单坐标
 *                       判定 ⇒ 守卫本身**零堆分配**
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 凸包）
 *============================================================================*/
#include "XMath/Geometry/ConvexHull.h"

#include "Geometry/Internal/XmI_Alloc.h"
#include "Geometry/Internal/XmI_GeometryCommon.h"
#include "Geometry/Internal/XmI_PointOrder.h"

#include <algorithm>
#include <cstdint>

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
/// @note **零堆分配**：逐坐标判定（`ExponentInRange`）⇒ 不需要"先收集再批量检查"
///       的中间缓冲 ⇒ 指数守卫（**精度**闸门）不会叠上**内存**闸门。
bool ExponentsInRange2(const XmPoint2* points, int64_t count)
{
    for (int64_t i = 0; i < count; ++i) {
        if (!xm::geom::ExponentInRange(points[i].x) || !xm::geom::ExponentInRange(points[i].y)) {
            return false;
        }
    }
    return true;
}

/// 是否全部共线（以首两个不同点为基准）
/// @return 0 = 共线；1 = 不共线；2 = 不可判定
int AllCollinear(const XmPoint2* points, const xm::geom::GeomBuf<int64_t>& uniq)
{
    if (uniq.Size() < 3) {
        return 0;
    }
    const XmPoint2& p0 = points[uniq[0]];
    const XmPoint2& p1 = points[uniq[1]];
    for (int64_t i = 2; i < uniq.Size(); ++i) {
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

    /* ② 按位型全序排序 + 位型去重（层内缓冲走 Core 分配原语 ⇒ 分配失败 ⇒ XM_OOM，
     *    且**不写任何出参**，22 篇 §3.1） */
    xm::geom::GeomBuf<int64_t> sorted;
    xm::geom::GeomBuf<int64_t> uniq;
    XmStatus st = sorted.Reserve(pointCount);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t i = 0; i < pointCount; ++i) {
        st = sorted.PushBack(i);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
    }
    xm::geom::SortBuf(sorted, [points](int64_t a, int64_t b) {
        return xm::geom::Point2Less(points[a], points[b]);
    });

    st = uniq.Reserve(sorted.Size());
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t i = 0; i < sorted.Size(); ++i) {
        if ((i == 0) || !xm::geom::Point2Same(points[sorted[i]], points[sorted[i - 1]])) {
            st = uniq.PushBack(sorted[i]);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
        }
    }

    /* ③ 退化形态判定 */
    int32_t dimension = -1;
    xm::geom::GeomBuf<int64_t> hull;
    if (uniq.Size() == 0) {
        dimension = -1;
    } else if (uniq.Size() == 1) {
        dimension = 0;
        st = hull.PushBack(uniq[0]);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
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
                st = hull.AssignFrom(uniq);
            } else {
                st = hull.PushBack(uniq[0]);
                if (XM_SUCCEEDED(st)) {
                    st = hull.PushBack(uniq[uniq.Size() - 1]);
                }
            }
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
        } else {
            dimension = 2;
            /* ④ Andrew monotone chain：下凸壳 + 上凸壳 */
            xm::geom::GeomBuf<int64_t> lower;
            xm::geom::GeomBuf<int64_t> upper;
            st = lower.Reserve(uniq.Size());
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            for (int64_t i = 0; i < uniq.Size(); ++i) {
                while (lower.Size() >= 2) {
                    const int t = Turn(points[lower[lower.Size() - 2]],
                                       points[lower[lower.Size() - 1]], points[uniq[i]]);
                    if (t == kTurnUnknown) {
                        return XM_PRECISION;
                    }
                    const bool keep = (t == kTurnLeft) ||
                                      ((t == kTurnCollinear) && (includeCollinear != 0u));
                    if (keep) {
                        break;
                    }
                    lower.PopBack();
                }
                st = lower.PushBack(uniq[i]);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
            }
            st = upper.Reserve(uniq.Size());
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            for (int64_t i = uniq.Size(); i-- > 0;) {
                while (upper.Size() >= 2) {
                    const int t = Turn(points[upper[upper.Size() - 2]],
                                       points[upper[upper.Size() - 1]], points[uniq[i]]);
                    if (t == kTurnUnknown) {
                        return XM_PRECISION;
                    }
                    const bool keep = (t == kTurnLeft) ||
                                      ((t == kTurnCollinear) && (includeCollinear != 0u));
                    if (keep) {
                        break;
                    }
                    upper.PopBack();
                }
                st = upper.PushBack(uniq[i]);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
            }
            /* 两壳的首尾是同一个点 ⇒ 各去掉一个，避免重复 */
            st = hull.Reserve(lower.Size() + upper.Size());
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            for (int64_t i = 0; (i + 1) < lower.Size(); ++i) {
                st = hull.PushBack(lower[i]);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
            }
            for (int64_t i = 0; (i + 1) < upper.Size(); ++i) {
                st = hull.PushBack(upper[i]);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
            }
        }
    }

    /* ⑤ 容量检查（失败不写出参；仅 XM_OVERFLOW 写需求数） */
    const int64_t need = hull.Size();
    if (capacity < need) {
        out->vertexCount = need;
        return XM_OVERFLOW;
    }

    for (int64_t i = 0; i < need; ++i) {
        indices[i] = hull[i];
    }
    out->vertexCount = need;
    out->pointCount = pointCount;
    out->dimension = dimension;
    out->includeCollinear = includeCollinear;
    return XM_OK;
}

}  // extern "C"
