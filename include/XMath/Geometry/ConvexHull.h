/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ConvexHull.h
 *  模块:   geometry（L10 计算几何） / hull（凸包）
 *  职责:   Andrew monotone chain 凸包的契约面（2D，含全部退化形态）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **凸包顶点一律逆时针输出**（`txt/XMath/14_L10计算几何设计.md §4.6`）：与
 *      `XmGeometry_Orient2d` 的"左侧为正"约定配套 ⇒ 调用方拿到顶点序列后可直接
 *      用本层的谓词判内点，不必自己做朝向归一。
 *
 *      **排序键必须是全序，不能是浮点比较**（14 篇 §4.6）：IEEE 比较认为
 *      `-0.0 == +0.0`，但二者位型不同 ⇒ 若排序用数值相等，相等元素之间的相对
 *      次序就依赖排序实现 ⇒ **破坏位级可复现**（03 篇 §6）。故本层按位型建立
 *      全序（先符号位、再幅值），去重亦按**位型相等**。
 *
 *      **退化是结论，不是错误**（14 篇 §4.6 / §5）：全重合 ⇒ `dimension = 0`；
 *      全共线 ⇒ `dimension = 1`；一般位置 ⇒ `dimension = 2`。空点集返回
 *      `dimension = -1` 与零顶点，**不得崩溃**。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/predicate（XmPoint2）、core/status、core/precision
 *  导出:   XmConvexHull、XmGeometry_ConvexHullQuery、XmGeometry_ConvexHull
 *  不变量: ① 顶点索引指向**调用方点集**（零拷贝），调用方须保证点集寿命覆盖
 *          结果寿命；② 顶点顺序恒为逆时针（dimension == 2 时）；③ 失败路径不写
 *          out（22 篇 §3.1），容量不足时（XM_OVERFLOW）写需求数
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev2  补登 `@retval XM_OOM`（凸包的层内索引缓冲分配失败 ⇒ 可报告
 *                       为 XM_OOM，**不**进程终止；28 篇 D-45 ③ / 25 篇 §3）
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 凸包契约面）
 *============================================================================*/
#ifndef XMATH_GEOMETRY_CONVEXHULL_H
#define XMATH_GEOMETRY_CONVEXHULL_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Geometry/Predicate.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 二维凸包结果。[STABLE]
 * @note **调用方必须填 `structSize = sizeof(XmConvexHull)`**（版本化机制）。
 * @note **调用方必须在调用前填 `includeCollinear`**：置 1 表示请求把边界上的
 *       共线点也计入顶点（此时 `vertexCount` 可能大于极点数）；置 0 表示只保留
 *       极值顶点。库按此执行并把该字段原样回填。
 * @note `indices` 指向**调用方提供的缓冲**（本层不复制点集）：调用方须保证点集
 *       与缓冲的寿命覆盖结果寿命（零拷贝契约，14 篇 §2.4）。
 * @note `reserved` 是**布局稳定**手段（固定 `sizeof`），调用方必须置 0。
 */
typedef struct XmConvexHull {
    uint32_t       structSize;      ///< 调用方必须填 sizeof(XmConvexHull)
    int64_t        vertexCount;     ///< 顶点数；dimension == 2 时为多边形边数
    int64_t        pointCount;      ///< 输入点数（去重前）
    int32_t        dimension;       ///< 0 = 退化为点；1 = 退化为线段；2 = 多边形；-1 = 空
    uint8_t        includeCollinear; ///< 1 = 共线边界点计入顶点（入参兼回填）
    uint8_t        reserved[7];     ///< 保留；必须置 0
    const int64_t* indices;         ///< 顶点索引（指向调用方点集）；长度 = vertexCount
} XmConvexHull;

/**
 * @brief 查询凸包构造所需的顶点缓冲容量（两段式第一步）。[STABLE]
 * @param[in]  points     输入点集（只读）
 * @param[in]  pointCount 输入点数
 * @param[out] capacity   建议容量（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         查询成功，capacity 给出可直接使用的缓冲长度。
 * @retval XM_BAD_PARAM 指针为空或 pointCount 为负。
 * @note 容量口径：**上界 = pointCount**（凸包顶点必为输入点的子集，去重后更少）。
 *       故调用方按 pointCount 分配缓冲即**永不**触发 XM_OVERFLOW。
 * @see XmGeometry_ConvexHull
 */
XmStatus XmGeometry_ConvexHullQuery(const XmPoint2* points, int64_t pointCount,
                                     int64_t* capacity);

/**
 * @brief 构造二维凸包（Andrew monotone chain）。[STABLE]
 * @param[in]  points     输入点集（只读；不得与 out->indices 重叠）
 * @param[in]  pointCount 输入点数
 * @param[out] indices    顶点索引缓冲（调用方拥有）；长度 = capacity
 * @param[in]  capacity   indices 缓冲的容量（元素个数）
 * @param[out] out        凸包结果（失败时不写；调用方须先填 out->structSize 与
 *                        out->includeCollinear）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         构造成功；out 写满结果。
 * @retval XM_OVERFLOW   capacity 不足；**写** out->vertexCount = 需求数（其余字段
 *                        不写）。调用方按需求数扩容后重试。
 * @retval XM_BAD_PARAM 指针为空、pointCount 为负、capacity 为负，或
 *                        out->structSize 不匹配。
 * @retval XM_PRECISION 输入坐标的二进制指数超出谓词的安全范围 [-142, 201]
 *                        （⇒ 转角判定不可靠）⇒ **诚实报告精度不足，而不是给出
 *                        一个可能错的凸包**；调用方可先自行缩放坐标再试。
 * @retval XM_OOM       层内索引缓冲（与点数成正比）分配失败；**不写任何出参**
 *                        （22 篇 §3.1）。
 * @note **退化形态**（14 篇 §4.6）：全部点重合 ⇒ `dimension = 0`、`vertexCount = 1`；
 *       全部点共线 ⇒ `dimension = 1`、`vertexCount = 2`（`includeCollinear = 1` 时
 *       可含全部共线点）；一般位置 ⇒ `dimension = 2`、顶点**逆时针**。
 * @note 空点集（pointCount == 0）⇒ `dimension = -1`、`vertexCount = 0`（空结果
 *       语义明确，不得崩溃）。
 * @note **转角判定用本层的鲁棒谓词**（`XmGeometry_Orient2d`）⇒ 近共线的输入
 *       不会被浮点噪声误判为凸/凹。
 * @warning 凸包顶点索引**无重复**（输入含重复点时先去重）；但**索引值**与输入
 *          数组下标一一对应（保留原始下标，不做重编号）。
 * @see XmGeometry_ConvexHullQuery, XmGeometry_Delaunay
 */
XmStatus XmGeometry_ConvexHull(const XmPoint2* points, int64_t pointCount, int64_t* indices,
                                int64_t capacity, XmConvexHull* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_GEOMETRY_CONVEXHULL_H */
