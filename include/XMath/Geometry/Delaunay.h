/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Delaunay.h
 *  模块:   geometry（L10 计算几何） / delaunay（二维三角剖分）
 *  职责:   Delaunay 三角剖分的契约面（2D，含共圆退化的确定性 tie-break）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **Delaunay 剖分在共圆退化下不唯一，必须钉死 tie-break**（`txt/XMath/
 *      14_L10计算几何设计.md §4.7`）：≥4 点共圆时剖分有无穷多种合法解 ⇒ 若实现
 *      的选择依赖哈希序、指针序或浮点噪声，同一输入在不同机器上会给出**不同**
 *      剖分 ⇒ 直接破坏"位级可复现"承诺（03 篇 §6.1）。本层的裁定：**按输入点
 *      索引的字典序做确定性 tie-break**（保留索引小者），并把处理顺序也钉死为
 *      按坐标全序排序后的固定次序 ⇒ 同一输入集 ⇒ 同一剖分，逐位可复现。
 *
 *      **本层不承诺"无小角 / 大角"**（14 篇 §4.7）：那是 Shewchuk 的 Triangle
 *      作为**质量网格生成器**才有的保证（自带点分布与细分策略）；单纯的 Delaunay
 *      剖分没有这个保证 ⇒ **照搬那条保证就是编造**。本层只**回报**三个质量量
 *      （最小内角、最大外接圆半径 / 最短边比），供调用方自行判断。
 *
 *      **判据精度与构造精度分开承诺**（14 篇 §4.9）：拓扑由 `incircle` 的精确
 *      符号决定；`minAngleRad` / `maxRadiusRatio` 是**近似构造值**，误差由
 *      `XmErrBound` 承担。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/predicate（XmPoint2）、core/status、core/precision
 *  导出:   XmTriMesh、XmGeometry_DelaunayQuery、XmGeometry_Delaunay
 *  不变量: ① 三角形索引指向**调用方点集**（零拷贝）；② 同一输入集两次运行的
 *          剖分逐位一致（确定性 tie-break）；③ 失败路径不写 out，容量不足时
 *          （XM_OVERFLOW）写需求数
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev3  补登 `@retval XM_OOM`（剖分的层内工作区分配失败 ⇒ 可报告为
 *                       XM_OOM，**不**进程终止；28 篇 D-45 ③ / 25 篇 §3）
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— Delaunay 契约面）
 *      2026-10-21  rev2  记最小内角的角度值来源（L7 的 XmSpecial_Atan2，28 篇 D-25）
 *============================================================================*/
#ifndef XMATH_GEOMETRY_DELAUNAY_H
#define XMATH_GEOMETRY_DELAUNAY_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Geometry/Predicate.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 二维 Delaunay 三角剖分结果。[STABLE]
 * @note **调用方必须填 `structSize = sizeof(XmTriMesh)`**（版本化机制）。
 * @note `triangles` 指向**调用方提供的缓冲**（本层不复制点集）：调用方须保证
 *       点集与缓冲的寿命覆盖结果寿命。
 * @note `exact = 1` 表示**全部内接判定都拿到了精确符号**；若剖分过程中出现过
 *       `XM_CERT_INCONCLUSIVE`（或共圆退化被按"共圆"处理），则 `exact = 0`
 *       ⇒ 调用方据此知道"拓扑是确定的，但未被证明正确"（14 篇 §4.7）。
 * @note `reserved` 是**布局稳定**手段（固定 `sizeof`），调用方必须置 0。
 */
typedef struct XmTriMesh {
    uint32_t       structSize;       ///< 调用方必须填 sizeof(XmTriMesh)
    int64_t        vertexCount;      ///< 顶点（输入点）数
    int64_t        triangleCount;    ///< 三角形数
    int64_t        cocircularCount;  ///< 检出的共圆退化点数
    double         minAngleRad;      ///< 三角形最小内角（弧度）；质量判据（近似值）
    double         maxRadiusRatio;   ///< max(外接圆半径 / 最短边)；质量判据（近似值）
    uint8_t        exact;            ///< 1 = 全部内接判定为精确结论
    uint8_t        reserved[7];      ///< 保留；必须置 0
    const int64_t* triangles;        ///< 三角形顶点索引；长度 = 3 * triangleCount
} XmTriMesh;

/**
 * @brief 查询 Delaunay 剖分所需的三角形缓冲容量（两段式第一步）。[STABLE]
 * @param[in]  points     输入点集（只读）
 * @param[in]  pointCount 输入点数
 * @param[out] capacity   建议容量（三角形个数；失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         查询成功，capacity 给出可直接使用的三角形个数。
 * @retval XM_BAD_PARAM 指针为空或 pointCount 为负。
 * @note 容量口径：**上界 = 2 * pointCount - 5**（平面 n 点 Delaunay 剖分的三角形
 *       数上界；n < 3 时取 0）。实际三角形数通常远小于该上界。
 * @see XmGeometry_Delaunay
 */
XmStatus XmGeometry_DelaunayQuery(const XmPoint2* points, int64_t pointCount, int64_t* capacity);

/**
 * @brief 构造二维 Delaunay 三角剖分。[STABLE]
 * @param[in]  points     输入点集（只读；不得与 out->triangles 重叠）
 * @param[in]  pointCount 输入点数
 * @param[out] triangles  三角形索引缓冲（调用方拥有）；每 3 个元素一个三角形
 * @param[in]  capacity   triangles 缓冲的容量（**三角形个数**，不是元素个数）
 * @param[out] out        剖分结果（失败时不写；调用方须先填 out->structSize）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         构造成功；out 写满结果。
 * @retval XM_OVERFLOW   capacity 不足；**写** out->triangleCount = 需求数（其余字段
 *                        不写）。调用方按需求数扩容后重试。
 * @retval XM_BAD_PARAM 指针为空、pointCount 为负、capacity 为负，或
 *                        out->structSize 不匹配。
 * @retval XM_PRECISION 输入坐标的二进制指数超出谓词的安全范围 [-142, 201]
 *                        （⇒ 内接判定不可靠）⇒ **诚实报告精度不足，而不是给出
 *                        一个可能错的剖分**；调用方可先自行缩放坐标再试。
 * @retval XM_OOM       层内工作区（与点数成正比）分配失败；**不写任何出参**
 *                        （22 篇 §3.1）。
 * @note **退化输入**：点数 < 3 ⇒ `triangleCount = 0`（空结果语义明确，不崩溃）；
 *       全部点共线 ⇒ `triangleCount = 0`；重复点先按**位型相等**去重。
 * @note **共圆退化**：≥4 点共圆时按"共圆"处理（保守保留、不翻转），`cocircularCount`
 *       计数并置 `exact = 0`；拓扑由文档化的 tie-break 唯一确定。
 * @note **质量量是近似值**：`minAngleRad` / `maxRadiusRatio` 由构造坐标算出，
 *       误差见 out 的误差语义（本入口不返回坐标，故误差体现在这两个量上）。
 * @note `minAngleRad` 的角度值由 **L7 的 `XmSpecial_Atan2`** 给出（族级 ULP 档：
 *       误差界 <= 4·ulp(值)；28 篇 D-25 ⇒ 本层不另造超越函数）；求值失败时该量
 *       记 0（= 质量量不可得，与"无三角形 ⇒ 无内角"同义）。
 * @warning 本层**不承诺**"无小角 / 大角"（14 篇 §4.7）：只回报质量量，不作保证。
 * @see XmGeometry_DelaunayQuery, XmGeometry_ConvexHull, XmGeometry_InCircle
 */
XmStatus XmGeometry_Delaunay(const XmPoint2* points, int64_t pointCount, int64_t* triangles,
                              int64_t capacity, XmTriMesh* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_GEOMETRY_DELAUNAY_H */
