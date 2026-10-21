/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Containment.h
 *  模块:   geometry（L10 计算几何） / containment（点在多边形内）
 *  职责:   点在多边形内（含边界判定）的契约面
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **"在边界上"必须能与"在内部 / 在外部"区分开**（`txt/XMath/
 *      14_L10计算几何设计.md §4.5`）：普通浮点的射线法在这三者之间无法分辨 ⇒
 *      本层的判定由**鲁棒谓词**完成，"恰好落在边上"是**精确结论**（不是"接近
 *      0"），三态分别给出。
 *
 *      **判据路径上没有容差**（14 篇 §4.5）：本入口**不接受**容差参数——要么
 *      精确判定在内部 / 外部 / 边界，要么（理论上）诚实报告不可判定；用容差把
 *      "不知道"糊过去正是本层要根除的做法。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/polygon（XmPolygonView）、geometry/predicate（XmPoint2）、
 *          core/status、core/precision
 *  导出:   XmContainment、XmGeometry_PointInPolygon
 *  不变量: ① 判定为精确结论（cert == XM_CERT_EXACT）；② 失败路径不写出参
 *          （22 篇 §3.1）；③ 顶点数 < 3 ⇒ 结果恒为 XM_CONTAIN_OUTSIDE
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 点在多边形内契约面）
 *============================================================================*/
#ifndef XMATH_GEOMETRY_CONTAINMENT_H
#define XMATH_GEOMETRY_CONTAINMENT_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Geometry/Polygon.h"
#include "XMath/Geometry/Predicate.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 点相对多边形的包含关系（三态）。[STABLE]
 * @note `XM_CONTAIN_ON_BOUNDARY` 是**精确结论**（点恰在多边形的某条边或某个
 *       顶点上），**不是**"接近边界"的容差判定。
 */
typedef enum XmContainment {
    XM_CONTAIN_OUTSIDE     = 0,  ///< 在多边形外部
    XM_CONTAIN_INSIDE      = 1,  ///< 在多边形内部（严格）
    XM_CONTAIN_ON_BOUNDARY = 2   ///< 恰在边界上（边上或顶点上）
} XmContainment;

/**
 * @brief 判定点是否在多边形内（含边界判定）。[STABLE]
 * @param[in]  point   待判点（只读）
 * @param[in]  polygon 多边形视图（只读）
 * @param[out] result  包含关系（出参；失败时不写）
 * @param[out] cert    可判定性（出参；成功时恒被写入，失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         判定完成。
 * @retval XM_BAD_PARAM 指针为空、polygon->structSize 不匹配、顶点数为负、
 *                        或坐标含 NaN / ±Inf。
 * @retval XM_PRECISION 判据的精确算术前提被破坏（指数越界 / 展开自检不过）
 *                        ⇒ **诚实报告精度不足，而不是猜一个包含关系**。
 * @note **判定精确**：射线穿越计数法，但每次"穿越"判定都由本层的鲁棒谓词给出
 *       ⇒ `cert` 为 XM_CERT_EXACT；落在边上时返回 XM_CONTAIN_ON_BOUNDARY。
 * @note **顶点数 < 3** ⇒ 没有多边形可言 ⇒ 返回 XM_CONTAIN_OUTSIDE（退化，不崩溃）。
 * @note **本入口不接受容差**（14 篇 §4.5）：判定靠可判定性，不靠容差。
 * @see XmGeometry_PolygonClip
 */
XmStatus XmGeometry_PointInPolygon(const XmPoint2* point, const XmPolygonView* polygon,
                                    XmContainment* result, XmCert* cert);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_GEOMETRY_CONTAINMENT_H */
