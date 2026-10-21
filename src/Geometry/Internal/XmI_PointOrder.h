/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_PointOrder.h
 *  模块:   geometry（L10 计算几何） / internal（层内私有点序助手）
 *  职责:   点的**位型全序**比较与去重判定（凸包 / Delaunay 共用）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **排序与去重必须按位型建立全序，不能用浮点比较**（`txt/XMath/
 *      14_L10计算几何设计.md §4.6`）：IEEE 比较认为 `-0.0 == +0.0`，但二者位型
 *      不同 ⇒ 若排序用数值相等，相等元素之间的相对次序就依赖排序实现 ⇒ **破坏
 *      位级可复现**（03 篇 §6.1）。故本层按位型建立全序（先符号位、再幅值），
 *      去重亦按**位型相等**（`-0.0` 与 `+0.0` 视为**两个不同的点**）。
 *
 *      **这套助手必须提升到 Internal/ 私有头**：凸包与 Delaunay 都要用它排序
 *      点集，两处各写一份必然漂移（01 篇 §7.2：共用助手不得各文件私持）。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/predicate（XmPoint2、XmPoint3）、geometry/internal/expansion
 *  导出:   Point2Less、Point2Same、Point3Less、Point3Same
 *  不变量: ① 四个函数给出的都是**全序**（任意两点可比、无并列）；
 *          ② "相同"恒等价于"位型相同"（含 ±0.0 的区分）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 层内点序助手）
 *============================================================================*/
#ifndef XMATH_GEOMETRY_INTERNAL_XMI_POINTORDER_H
#define XMATH_GEOMETRY_INTERNAL_XMI_POINTORDER_H

#include "XMath/Geometry/Predicate.h"

#include "Geometry/Internal/XmI_Expansion.h"

#include <cstdint>

namespace xm::geom {

/// 二维点的**位型全序**比较（先 x 后 y）
/// @note 全序 ⇒ 排序结果与输入顺序无关 ⇒ 同一输入点集两次构造结果逐位相同。
inline bool Point2Less(const XmPoint2& a, const XmPoint2& b)
{
    const uint64_t kax = TotalOrderKey(a.x);
    const uint64_t kbx = TotalOrderKey(b.x);
    if (kax != kbx) {
        return kax < kbx;
    }
    return TotalOrderKey(a.y) < TotalOrderKey(b.y);
}

/// 二维点是否**位型相同**（`-0.0` 与 `+0.0` 判为不同）
inline bool Point2Same(const XmPoint2& a, const XmPoint2& b)
{
    return (TotalOrderKey(a.x) == TotalOrderKey(b.x)) &&
           (TotalOrderKey(a.y) == TotalOrderKey(b.y));
}

/// 三维点的**位型全序**比较（先 x 再 y 最后 z）
inline bool Point3Less(const XmPoint3& a, const XmPoint3& b)
{
    const uint64_t kax = TotalOrderKey(a.x);
    const uint64_t kbx = TotalOrderKey(b.x);
    if (kax != kbx) {
        return kax < kbx;
    }
    const uint64_t kay = TotalOrderKey(a.y);
    const uint64_t kby = TotalOrderKey(b.y);
    if (kay != kby) {
        return kay < kby;
    }
    return TotalOrderKey(a.z) < TotalOrderKey(b.z);
}

/// 三维点是否**位型相同**
inline bool Point3Same(const XmPoint3& a, const XmPoint3& b)
{
    return (TotalOrderKey(a.x) == TotalOrderKey(b.x)) &&
           (TotalOrderKey(a.y) == TotalOrderKey(b.y)) &&
           (TotalOrderKey(a.z) == TotalOrderKey(b.z));
}

}  // namespace xm::geom

#endif /* XMATH_GEOMETRY_INTERNAL_XMI_POINTORDER_H */
