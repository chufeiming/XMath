/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Path.h
 *  模块:   sparse（L4 稀疏与图） / path（最短路径）
 *  职责:   Dijkstra 与 Bellman–Ford 的契约、确定性纪律与失败语义
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本层唯一的浮点复现风险点在 Dijkstra 的出队顺序**：优先队列若按
 *      "插入序"或"堆的内部布局"出队，同距离顶点的弹出顺序会变 ⇒ 后续松弛的
 *      先后随之改变 ⇒ 距离末位（ULP 级）可能不同。故本实现强制按
 *      **`(dist, nodeId)` 字典序**出队（08 篇 §4.5）：距离相等时**编号小者先出**。
 *      这是"结果与堆实现无关"的做法，也是本层浮点路径唯一的复现风险点。
 *
 *      **R2 距离相等用位型比较而不是 `==`**：22 篇 §4 禁浮点 `==` 作逻辑判断；
 *      而 Dijkstra 的边权必须 >= 0 ⇒ 距离恒非负 ⇒ **非负 double 的 IEEE-754
 *      位型序与数值序一致** ⇒ 用位型比较即可得到严格全序（NaN 不可能出现：
 *      边权已由入参守卫排除 NaN / ±Inf）。这条等价性是本实现敢用位型的前提。
 *
 *      **R3 负权与负环必须可区分**：Dijkstra 遇负权 ⇒ `XM_DOMAIN`（**不是**
 *      "算出负距离"，08 篇 §4.5）；Bellman–Ford 检出负环 ⇒ **本层专有码**
 *      `XM_SPARSE_NEGATIVE_CYCLE`（与 `XM_DOMAIN` 可区分，08 篇 §6 锚点 16）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、sparse/graph
 *  导出:   XmSparse_ShortestPathDijkstra、XmSparse_ShortestPathBellmanFord
 *  不变量: ① 不可达顶点的距离为 +Inf（调用方据此判不可达）；② 前驱为 -1 表示
 *          "无前驱"（源点或不可达）；③ 同输入两次调用结果**逐位相同**
 *  线程:   immutable（纯函数；结果缓冲由调用方提供）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 最短路径）
 *============================================================================*/
#ifndef XMATH_SPARSE_PATH_H
#define XMATH_SPARSE_PATH_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Sparse/Graph.h"
#include "XMath/Sparse/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 单源最短路（Dijkstra，边权非负）。[STABLE]
 * @param[in]  g           图（只读）。
 * @param[in]  source      源顶点编号；须在 [0, nodeCount) 内。
 * @param[out] distance    距离数组（调用方提供，长度 >= nodeCount）。
 * @param[out] predecessor 前驱数组（调用方提供，长度 >= nodeCount）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g/distance/predecessor 为空、source 越界，或边权含 NaN。
 * @retval XM_DOMAIN     存在**负权边** ⇒ Dijkstra 不适用（**不是**"算出负距离"）；
 *                       此时不写任何出参。
 * @note **确定性纪律**：优先队列按 **`(dist, nodeId)` 字典序**出队 ⇒ 距离相等
 *       时编号小者先出 ⇒ 结果与堆实现无关、逐位可复现（08 篇 §4.5）。
 * @note 不可达顶点的 `distance` 为 **+Inf**（用 `Xm_IsInf` 判定）；其
 *       `predecessor` 为 -1。源点的 `distance` 为 0.0、`predecessor` 为 -1。
 * @note 松弛判定用 `<`（严格小于）⇒ 同距离时**保留先到的前驱** ⇒ 前驱链无环。
 * @note 边权含 **±Inf** 判 `XM_DOMAIN`（超出本算法的定义域）；含 **NaN** 判
 *       `XM_BAD_PARAM`（03 篇 §5.1）。
 * @see XmSparse_ShortestPathBellmanFord()
 */
XmStatus XmSparse_ShortestPathDijkstra(const XmGraph* g, int64_t source, double* distance,
                                        int64_t* predecessor);

/**
 * @brief 单源最短路（Bellman–Ford，允许负权）。[STABLE]
 * @param[in]  g           图（只读）。
 * @param[in]  source      源顶点编号；须在 [0, nodeCount) 内。
 * @param[out] distance    距离数组（调用方提供，长度 >= nodeCount）。
 * @param[out] predecessor 前驱数组（调用方提供，长度 >= nodeCount）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g/distance/predecessor 为空、source 越界，或边权含 NaN。
 * @retval XM_SPARSE_NEGATIVE_CYCLE 图中存在**从源点可达的负环** ⇒ 最短路不存在；
 *                       该码与 `XM_DOMAIN` **可区分**（08 篇 §6 锚点 16）；
 *                       此时不写任何出参。
 * @note **松弛顺序固定**为"按起点编号升序遍历"（08 篇 §4.5）⇒ 结果可复现。
 * @note 复杂度 O(V·E)；负权稀疏图用它，Dijkstra 不适用。
 * @note 不可达顶点的 `distance` 为 +Inf（用 `Xm_IsInf` 判定）。
 * @see XmSparse_ShortestPathDijkstra()
 */
XmStatus XmSparse_ShortestPathBellmanFord(const XmGraph* g, int64_t source, double* distance,
                                           int64_t* predecessor);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPARSE_PATH_H */
