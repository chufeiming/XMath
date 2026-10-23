/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Polygon.h
 *  模块:   geometry（L10 计算几何） / polygon（多边形）
 *  职责:   多边形视图、构造用容差、多边形面积 / 朝向 / 凸窗裁剪的契约面
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **XMath 不做容差实体**（`txt/XMath/14_L10计算几何设计.md §4.5`）：容差实体
 *      把点膨胀成球、把线加粗 ⇒ **改变了数学对象**，判据的正确性无法被验证。本
 *      库的立场是"**判定靠可判定性，构造靠带出处的容差**"：判据路径上**不存在**
 *      任何容差参数；只有构造路径用容差，且**必须**带出处（`source` 字段）。
 *
 *      **容差必须有出处，是纪律不是风格**（21 篇 §3.1）：`source` 指向该容差的
 *      语义依据（如 "Sutherland–Hodgman 顶点合并：相对输入尺度 1e-12"）。调用方
 *      填 NULL 或空串 ⇒ **XM_BAD_PARAM**（锚点 13）——"没有出处的容差"在本库
 *      里**不得引入**。
 *
 *      **本头不做通用多边形布尔运算**（14 篇 §1.2）：布尔运算成熟且是许可雷区
 *      ⇒ 本层只提供**凸窗裁剪**（Sutherland–Hodgman），并在其头注释写死这一
 *      边界。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/predicate（XmPoint2、XmGeomSign）、core/status、core/precision
 *  导出:   XmPolygonView、XmTolerance、XmPolygonClipResult、XmGeometry_PolygonArea、
 *          XmGeometry_PolygonOrientation、XmGeometry_PolygonClip
 *  不变量: ① 失败路径不写出参（22 篇 §3.1）；② XmTolerance.source 非空 ⇒ 才允许
 *          构造类调用；③ XmPolygonView.vertices 指向**调用方**数据（零拷贝）
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev2  补登 `@retval XM_OOM`（裁剪的层内顶点缓冲分配失败 ⇒ 可报告
 *                       为 XM_OOM，**不**进程终止；28 篇 D-45 ③ / 25 篇 §3）
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 多边形契约面）
 *============================================================================*/
#ifndef XMATH_GEOMETRY_POLYGON_H
#define XMATH_GEOMETRY_POLYGON_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Geometry/Predicate.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 多边形的只读视图（顶点指向调用方数据，零拷贝）。[STABLE]
 * @note **调用方必须填 `structSize = sizeof(XmPolygonView)`**（版本化机制）。
 * @note 顶点按**逆时针**给出时面积为正、按顺时针给出时面积为负 ⇒ 面积自带朝向
 *       信息（无须另设朝向字段）。
 * @note 顶点数组的寿命由**调用方**保证，必须覆盖本层结果的寿命。
 */
typedef struct XmPolygonView {
    uint32_t        structSize;  ///< 调用方必须填 sizeof(XmPolygonView)
    int64_t         vertexCount; ///< 顶点数
    const XmPoint2* vertices;    ///< 顶点数组（**调用方拥有**，零拷贝）
} XmPolygonView;

/**
 * @brief 构造用容差（**不是容差实体**）。[STABLE]
 * @note **只在构造路径使用**：判据（谓词）路径上**没有**容差参数（14 篇 §4.5）。
 * @note `source` 是**容差的出处说明**（ASCII 静态串）：必填、非空 ⇒ 调用方须
 *       说清"这个容差凭什么这么取"（21 篇 §3.1 的 `tolSrc` 纪律）。
 * @note 构造类入口对 `source == NULL` 或 `source` 为空串一律返回 XM_BAD_PARAM。
 */
typedef struct XmTolerance {
    double      absTol;  ///< 绝对容差；>= 0
    double      relTol;  ///< 相对容差；>= 0
    const char* source;  ///< 容差**来源**说明（ASCII 静态串）；不得为 NULL 且不得为空
} XmTolerance;

/**
 * @brief 凸窗裁剪的结果。[STABLE]
 * @note **调用方必须填 `structSize`、`capacity`、`vertices`**：`capacity` 与
 *       `vertices` 是**入参**（调用方缓冲），`vertexCount` / `err` / `cert` 是
 *       **出参**。
 * @note 顶点数组的寿命由**调用方**保证，必须覆盖结果的寿命。
 */
typedef struct XmPolygonClipResult {
    uint32_t   structSize;  ///< 调用方必须填 sizeof(XmPolygonClipResult)
    int64_t    vertexCount; ///< 输出顶点数（出参）
    int64_t    capacity;    ///< vertices 缓冲容量（入参：调用方填）
    XmPoint2*  vertices;    ///< 顶点输出缓冲（入参：调用方拥有）
    XmErrBound err;         ///< 输出坐标的误差界（构造近似）
    XmCert     cert;        ///< 可判定性
    uint8_t    reserved[8]; ///< 保留；必须置 0
} XmPolygonClipResult;

/**
 * @brief 多边形的**有向面积**（鞋带公式）。[STABLE]
 * @param[in]  polygon 多边形视图（只读）
 * @param[out] area    有向面积（出参；失败时不写）
 * @param[out] err     误差界（出参；成功时恒被写入，失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         计算成功。
 * @retval XM_BAD_PARAM 指针为空、polygon->structSize 不匹配、顶点数为负、
 *                        或坐标含 NaN / ±Inf。
 * @retval XM_PRECISION 精确展开的算术前提被破坏（容量溢出 / 自洽自检不过）
 *                        ⇒ **诚实报告精度不足，而不是给一个可能错的面积**。
 * @note **符号即朝向**：逆时针顶点序 ⇒ area > 0；顺时针 ⇒ area < 0；退化多边形
 *       （全部点共线）⇒ area 精确为 0。
 * @note **误差界**：面积由**精确展开算术**求出后折叠为 double ⇒ 误差仅为折叠的
 *       舍入（E1），`err.abs` 如实回报；`cert` 为 XM_CERT_BOUNDED（快速浮点构型下
 *       降为 XM_CERT_UNVERIFIED，见 03 篇 §4 的编译期封顶）。
 * @see XmGeometry_PolygonOrientation
 */
XmStatus XmGeometry_PolygonArea(const XmPolygonView* polygon, double* area, XmErrBound* err);

/**
 * @brief 多边形的朝向（按面积符号）。[STABLE]
 * @param[in]  polygon 多边形视图（只读）
 * @param[out] sign    朝向符号（出参；失败时不写）
 * @param[out] cert    可判定性（出参；成功时恒被写入，失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         判定完成。
 * @retval XM_BAD_PARAM 指针为空、polygon->structSize 不匹配、顶点数为负、
 *                        或坐标含 NaN / ±Inf。
 * @retval XM_PRECISION 精确展开的算术前提被破坏（容量溢出 / 自洽自检不过）
 *                        ⇒ **诚实报告精度不足，而不是猜一个朝向**。
 * @note **判定精确**：朝向由精确面积（展开算术）的符号给出 ⇒ 恒为
 *       XM_CERT_EXACT；`XM_GEOM_SIGN_ZERO` 表示**精确**面积为零（退化多边形），
 *       与"不可判定"无关。
 * @note 顶点数 < 3 ⇒ 面积为零 ⇒ sign = XM_GEOM_SIGN_ZERO（退化，不崩溃）。
 * @see XmGeometry_PolygonArea
 */
XmStatus XmGeometry_PolygonOrientation(const XmPolygonView* polygon, XmGeomSign* sign,
                                        XmCert* cert);

/**
 * @brief 用**凸**窗口裁剪多边形（Sutherland–Hodgman）。[STABLE]
 * @param[in]  subject 被裁多边形视图（只读）
 * @param[in]  window  凸裁剪窗口视图（只读；**必须**是凸的且逆时针）
 * @param[in]  tol     构造用容差（**必填**：source 不得为 NULL 且不得为空）
 * @param[out] out     裁剪结果（失败时不写；调用方须先填 out->structSize、
 *                     out->capacity 与 out->vertices）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         裁剪完成；out->vertexCount 为输出顶点数。
 * @retval XM_OVERFLOW   capacity 不足；**写** out->vertexCount = 需求数（其余字段
 *                        不写）。
 * @retval XM_BAD_PARAM 指针为空、structSize 不匹配、顶点数为负、坐标含 NaN / ±Inf，
 *                        或 tol 无效（tol 为 NULL / source 为 NULL / source 为空串 /
 *                        absTol 或 relTol 为负）。
 * @retval XM_PRECISION 判据的精确算术前提被破坏 ⇒ **诚实报告精度不足**。
 * @retval XM_OOM       层内裁剪缓冲（与顶点数成正比）分配失败；**不写任何出参**
 *                        （22 篇 §3.1）。
 * @note **不是通用多边形布尔运算**（14 篇 §1.2）：本入口只做"**凸窗**裁剪"，
 *       窗口必须是**逆时针凸多边形**；窗口非凸时结果无几何意义（本层**不**校验
 *       凸性，属**调用方责任**，已在头注释写死）。
 * @note **容差只用于顶点合并**：落在窗口角点附近（距离 < absTol + relTol·尺度）的
 *       裁剪点被并入角点，避免生成重复顶点；容差**不参与**"是否在窗内"的判定
 *       （那是谓词路径，精确）。
 * @note **坐标为近似值**：输出顶点由普通浮点插值给出 ⇒ 误差见 out->err；
 *       `cert` 为 XM_CERT_UNVERIFIED（构造路径无认证）。
 * @see XmGeometry_PointInPolygon
 */
XmStatus XmGeometry_PolygonClip(const XmPolygonView* subject, const XmPolygonView* window,
                                 const XmTolerance* tol, XmPolygonClipResult* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_GEOMETRY_POLYGON_H */
