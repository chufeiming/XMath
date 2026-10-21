/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Intersect.h
 *  模块:   geometry（L10 计算几何） / intersect（求交）
 *  职责:   线段 / 射线求交的契约面（判定精确、坐标近似）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **判据精度与构造精度分开承诺**（`txt/XMath/14_L10计算几何设计.md §4.9`）：
 *      "两条线段是否相交"这个**判定**由本层的鲁棒谓词给出（精确）；交点**坐标**
 *      由普通浮点公式给出（近似），其误差由 `XmErrBound` 如实回报 ⇒ 头注释写死
 *      "坐标为近似值"。
 *
 *      **为什么交点坐标不可能精确**（14 篇 §1.5）：Shewchuk 的谓词库只给符号，
 *      不给精确交点 ⇒ 本层不承诺精确交点坐标（**文档不再承诺**）。
 *
 *      **退化形态必须显式区分**：两线段共线且重叠 ⇒ 交点不唯一，返回
 *      `XM_INTERSECT_COLLINEAR` 而**不**给一个任意的点（给一个点就是在编造）。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/predicate（XmPoint2）、core/status、core/precision
 *  导出:   XmIntersectKind、XmIntersectResult、XmGeometry_SegmentIntersect、
 *          XmGeometry_RayIntersect
 *  不变量: ① kind == XM_INTERSECT_POINT 时 t / u / point 有效；② 失败路径不写
 *          out（22 篇 §3.1）；③ 交点坐标恒为**近似值**（误差见 out->err）
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 求交契约面）
 *============================================================================*/
#ifndef XMATH_GEOMETRY_INTERSECT_H
#define XMATH_GEOMETRY_INTERSECT_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Geometry/Predicate.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 求交结果的形态。[STABLE]
 * @note `XM_INTERSECT_COLLINEAR` 表示**交不唯一**（共线重叠）⇒ 调用方必须
 *       自行处理区间交集，本层**不**给任意的交点（给一个点就是在编造）。
 */
typedef enum XmIntersectKind {
    XM_INTERSECT_NONE      = 0,  ///< 不相交（空集）
    XM_INTERSECT_POINT     = 1,  ///< 唯一交点（t / u / point 有效）
    XM_INTERSECT_COLLINEAR = 2   ///< 共线重叠（交点不唯一；t / u / point 无意义）
} XmIntersectKind;

/**
 * @brief 求交结果。[STABLE]
 * @note **调用方必须填 `structSize = sizeof(XmIntersectResult)`**（版本化机制）。
 * @note `t` 是第一条线上的参数（交点 = p0 + t·(p1 − p0)）；`u` 是第二条线上的参数。
 * @note `point` 是交点**坐标（近似值）**——误差见 `err`；`cert` 描述的是
 *       "**是否相交**"这个**判定**的可判定性（判定是精确的）。
 * @note `reserved0` / `reserved` 是**布局稳定**手段（固定 `sizeof`），必须置 0。
 */
typedef struct XmIntersectResult {
    uint32_t        structSize;    ///< 调用方必须填 sizeof(XmIntersectResult)
    XmIntersectKind kind;          ///< 相交形态
    uint8_t         reserved0[3];  ///< 保留；必须置 0
    double          t;             ///< 第一条线上的参数（kind == POINT 时有效）
    double          u;             ///< 第二条线上的参数（kind == POINT 时有效）
    XmPoint2        point;         ///< 交点坐标（**近似值**）
    XmErrBound      err;           ///< 交点坐标的误差界（构造近似）
    XmCert          cert;          ///< "是否相交"这一判定的可判定性
    uint8_t         reserved[8];   ///< 保留；必须置 0
} XmIntersectResult;

/**
 * @brief 两条闭线段的求交。[STABLE]
 * @param[in]  p0  第一条线段起点（只读）
 * @param[in]  p1  第一条线段终点（只读）
 * @param[in]  q0  第二条线段起点（只读）
 * @param[in]  q1  第二条线段终点（只读）
 * @param[out] out 求交结果（失败时不写；调用方须先填 out->structSize）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求交完成（结果见 out->kind）。
 * @retval XM_BAD_PARAM 指针为空、out->structSize 不匹配，或坐标含 NaN / ±Inf。
 * @retval XM_PRECISION 判据的精确算术前提被破坏（展开容量溢出 / 自洽自检不过）
 *                        ⇒ **诚实报告精度不足，而不是猜一个相交形态**。
 * @note **判定精确**：是否相交、相交于哪一段参数区间，由本层的鲁棒谓词给出
 *       ⇒ `cert` 为 XM_CERT_EXACT；**坐标近似**：`point` / `t` / `u` 由普通浮点
 *       公式给出，误差见 `out->err`（E1 舍入 + E2 消去）。
 * @note **退化形态**：共线但不重叠 ⇒ XM_INTERSECT_NONE；共线且重叠 ⇒
 *       XM_INTERSECT_COLLINEAR（交点不唯一，不给坐标）；共线但**只碰一个点** ⇒
 *       交点唯一且就是某个输入端点（坐标精确）⇒ XM_INTERSECT_POINT。
 * @note 退化线段（p0 与 p1 重合）按点处理：与另一线段相交当且仅当该点在其上。
 * @warning 交点坐标**不是精确值**（14 篇 §1.5：**文档不再承诺**"交点坐标是
 *          精确值"）——需要精确交点的调用方请自行升级精度。
 * @see XmGeometry_RayIntersect, XmGeometry_Orient2d
 */
XmStatus XmGeometry_SegmentIntersect(const XmPoint2* p0, const XmPoint2* p1, const XmPoint2* q0,
                                      const XmPoint2* q1, XmIntersectResult* out);

/**
 * @brief 射线与闭线段的求交。[STABLE]
 * @param[in]  origin    射线起点（只读）
 * @param[in]  direction 射线方向（只读；**不必**是单位向量，t 按该向量计）
 * @param[in]  q0        线段起点（只读）
 * @param[in]  q1        线段终点（只读）
 * @param[out] out       求交结果（失败时不写；调用方须先填 out->structSize）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求交完成（结果见 out->kind）。
 * @retval XM_BAD_PARAM 指针为空、out->structSize 不匹配，或坐标含 NaN / ±Inf。
 * @retval XM_PRECISION 判据的精确算术前提被破坏（展开容量溢出 / 自洽自检不过）
 *                        ⇒ **诚实报告精度不足，而不是猜一个相交形态**。
 * @note **参数口径**：`t` 是射线参数（交点 = origin + t·direction），`u` 是线段参数
 *       （交点 = q0 + u·(q1 − q0)）。射线是**单向**的 ⇒ t < 0 的交点不算相交。
 * @note **判定精确、坐标近似**：同 XmGeometry_SegmentIntersect。
 * @note 方向向量为零（origin 与 origin + direction 重合）⇒ 射线退化为点，按点处理。
 * @see XmGeometry_SegmentIntersect
 */
XmStatus XmGeometry_RayIntersect(const XmPoint2* origin, const XmPoint2* direction,
                                 const XmPoint2* q0, const XmPoint2* q1, XmIntersectResult* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_GEOMETRY_INTERSECT_H */
