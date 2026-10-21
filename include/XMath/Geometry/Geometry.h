/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Geometry.h
 *  模块:   geometry（L10 计算几何） / geometry（伞头）
 *  职责:   汇总 L10 计算几何的全部公共头（单一 include 入口）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **伞头只做汇总、不含声明**：把各公共头的内容原样纳入，避免出现第二处
 *      声明源（两处声明源迟早会漂移，而漂移在 ABI 面上表现为"某个下游编译不过"）。
 *
 *      **本层公共面零后端命中**：伞头同样不出现任何后端库名（14 篇 §6 验收
 *      锚点：公共头全文 grep 后端库名命中数 = 0）。
 *
 *      **本头不新增任何符号** ⇒ 不进 ABI 快照的符号表（但**进**头文件清单，
 *      ABI 快照按头逐个取布局）。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/predicate、geometry/convexhull、geometry/delaunay、
 *          geometry/bounding、geometry/intersect、geometry/containment、
 *          geometry/polygon
 *  导出:   本层全部公共类型与入口（见各子头的"导出"字段）
 *  不变量: 本头不新增任何符号
 *  线程:   immutable
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T：计算几何层公共面汇总）
 *============================================================================*/
#ifndef XMATH_GEOMETRY_GEOMETRY_H
#define XMATH_GEOMETRY_GEOMETRY_H

#include "XMath/Geometry/Bounding.h"
#include "XMath/Geometry/ConvexHull.h"
#include "XMath/Geometry/Containment.h"
#include "XMath/Geometry/Delaunay.h"
#include "XMath/Geometry/Intersect.h"
#include "XMath/Geometry/Polygon.h"
#include "XMath/Geometry/Predicate.h"

#endif /* XMATH_GEOMETRY_GEOMETRY_H */
