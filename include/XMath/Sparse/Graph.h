/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Graph.h
 *  模块:   sparse（L4 稀疏与图） / graph（图结构与图算法）
 *  职责:   图的构造、度数统计、连通分量与拓扑排序的契约
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 图的邻接用 CSR 承载**：08 篇 §2.4 规定 `XmGraph::adjacency` 是 CSR
 *      邻接矩阵。理由是图算法要的正是"按行取邻居"（BFS / DFS / 松弛）⇒ CSR
 *      一次定位到一整行，而 CSC 要沿列跳。**无向图每条边存两次**（两个方向各一次）
 *      ⇒ 度数统计与遍历不必再做对称性判断。
 *
 *      **R2 本层的图算法是精确整数算法**：连通分量、拓扑序、度数统计的结果与
 *      浮点无关 ⇒ **可逐位复现**（08 篇 §1.4）。实现全部**迭代式**（显式栈 /
 *      显式队列），**禁深递归**（08 篇 §4.5）—— 深递归在百万级顶点上会爆栈，
 *      而爆栈是"看起来像数值错误"的故障。
 *
 *      **R3 编号即契约**：图算法的输出与**顶点 / 边编号顺序强相关**（08 篇
 *      §4.4 末段）⇒ 跨库比对必须显式规范化编号；本层的所有遍历顺序都固定
 *      （最小编号优先），使同一输入的结果唯一。
 *
 *      **R4 邻接用指针承载而不是按值内嵌**：08 篇 §2.4 的草案是
 *      `XmSparseMatrix adjacency;`（按值）。改为指针有**三条真实理由**：
 *      ① **版本化结构的「调用方填 `structSize`」契约不可内嵌存活** ——
 *      `XmSparseMatrix` 是公共的、**调用方构造**的类型（其 `structSize` 的语义
 *      是「调用方必须填 sizeof(XmSparseMatrix)」）；把它按值内嵌进另一个版本化
 *      结构（`XmGraph`）后，嵌套实例的 `structSize` 只能由库内部填写 ⇒ 该字段
 *      对调用方不再有「必须填」的语义 ⇒ 与公共头文档冲突。
 *      ② **ABI 解耦** —— `sizeof(XmGraph)` 不依赖 `sizeof(XmSparseMatrix)`
 *      ⇒ `XmSparseMatrix` 的布局演进**不破坏** `XmGraph` 的 ABI。
 *      ③ **所有权不变** —— 邻接由本图拥有，`XmSparse_GraphFree` 释放它
 *      （与按值内嵌的释放语义完全一致）。
 *      ⇒ `XmSparseMatrix* adjacency;`
 *      ⚠ **本段曾写过一个错误理由，已更正**（28 篇 D-35，2026-10-22）：原文写
 *      「改为指针的**唯一理由是工具可判定性**」—— 那是门禁 G3 的 L013 判据
 *      **自身的缺陷**（它用花括号深度区分「局部声明」与「结构成员」，而二者
 *      都处在深度 ≥ 1 ⇒ 成员声明被误判）⇒ **工具缺陷不构成设计约束**，该理由
 *      随工具修复而失效。**错误的理由比错误的代码更坏**：它会把一次临时绕过
 *      固化成「设计」。⇒ 保留指针形态的理由**只认**上面三条。
 *
 *      **R5 最大匹配：范围外，但留一个恒定拒绝的入口**：08 篇 §4.6 裁定一般图
 *      （blossom）与二分图（Hopcroft–Karp）最大匹配**都不在本版范围**。但"不提供
 *      入口"只让请求在**链接期**失败（调用方拿到的是链接错误，而不是库给的语义化
 *      拒绝）；而 AGENTS.md §2 的硬纪律是"骨架期未实现返回 `XM_NOT_IMPLEMENTED`，
 *      **绝不返回 OK**" ⇒ 本层留一个**恒定失败**的 `XmSparse_MaximumMatching`：
 *      它**恒**返回 `XM_NOT_IMPLEMENTED`、**恒不写**任何出参、**绝不**返回近似匹配
 *      或贪心匹配冒充最大匹配（那才是"静默出错结果"）。
 *      选用 `XM_NOT_IMPLEMENTED` 而非 `XM_UNSUPPORTED`：前者语义是"未实现"
 *      （AGENTS.md §2 的骨架期口径），后者语义是"该能力未编进本构型（后端缺失）"
 *      —— 本层**没有任何**最大匹配后端，属"未实现"而非"后端缺失"。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、sparse/formats
 *  导出:   XmGraph、XmGraphBuildOpts、XmSparse_GraphBuild、XmSparse_GraphFree、
 *          XmSparse_GraphDegrees、XmSparse_GraphComponents、
 *          XmSparse_GraphTopologicalOrder、XmSparse_MaximumMatching
 *  不变量: ① 图的邻接行内邻居**按编号升序**（`sorted == 1`）；② 无向图的邻接
 *          是对称的（每条边两个方向各存一次）；③ 连通分量编号从 0 起、按分量内
 *          最小顶点编号升序；④ 拓扑序在有环图上**不写任何出参**；
 *          ⑤ `XmSparse_MaximumMatching` **恒**返回 `XM_NOT_IMPLEMENTED` 且**恒不写**
 *          任何出参（含 `g` 为 NULL 时）
 *  线程:   immutable（纯函数；结果缓冲由调用方提供）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 图结构与图算法）
 *      2026-10-21  rev2  度数语义写清：总度 ≡ 出度 + 入度（无向图 = 2 × 邻居数）
 *      2026-10-22  rev3  新增 `XmSparse_MaximumMatching`（**恒定拒绝的骨架入口**）：
 *                      最大匹配不在本版范围（08 篇 §4.6），但按 AGENTS.md §2
 *                      「骨架期未实现返回 `XM_NOT_IMPLEMENTED`，绝不返回 OK」留一个
 *                      可调用的入口 ⇒ 调用方拿到**语义化的拒绝**而不是链接期错误。
 *                      **恒**返回 `XM_NOT_IMPLEMENTED`、**恒不写**出参、**绝不**返回
 *                      近似 / 贪心匹配冒充最大匹配。**这是公共面新增 1 个函数**
 *                      （既有函数的签名、稳定级、失败语义均未变）。
 *      2026-10-22  rev4  **订正 R4 段的错误理由**（28 篇 D-35）：原文写「改为指针的
 *                      **唯一理由是工具可判定性**」—— 那是门禁 G3 的 L013 判据**自身
 *                      的缺陷**（它按花括号深度区分「局部声明」与「结构成员」，二者都
 *                      处在深度 ≥ 1 ⇒ 成员声明被误判）⇒ **工具缺陷不构成设计约束**。
 *                      该工具缺陷已于 2026-10-22 修复（`tools/lint.py` rev4 改按**块
 *                      种类**判定）。现把 R4 的理由改为三条真实理由（嵌套版本化结构
 *                      的「调用方填 structSize」契约不可内嵌存活 / ABI 解耦 / 所有权
 *                      不变）。**公共面零变更**：签名、稳定级、失败语义、所有权全部
 *                      未动 ⇒ 无 ABI 影响。
 *============================================================================*/
#ifndef XMATH_SPARSE_GRAPH_H
#define XMATH_SPARSE_GRAPH_H

#include "XMath/Core/Status.h"
#include "XMath/Sparse/Formats.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 图（邻接用 CSR 承载）
typedef struct XmGraph {
    uint32_t        structSize; ///< 调用方必须填 sizeof(XmGraph)
    int64_t         nodeCount;  ///< 顶点数；>= 0
    int64_t         edgeCount;  ///< 边数（**输入边条数**；无向图的存储条数是它的两倍）
    XmSparseMatrix* adjacency;  ///< 出边邻接（CSR）；**本图拥有并释放**（见 XmSparse_GraphFree）
    uint8_t         directed;   ///< 1 = 有向图；0 = 无向图
    uint8_t         reserved[7];///< 保留；必须置 0
} XmGraph;

/// 构图选项（版本化；调用方必须填 `structSize`）
typedef struct XmGraphBuildOpts {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmGraphBuildOpts)
    int64_t  nodeCount;  ///< 顶点数；>= 0
    int64_t  edgeCount;  ///< 边数；>= 0
    uint8_t  directed;   ///< 1 = 有向图；0 = 无向图
    uint8_t  weighted;   ///< 1 = 边带权（edgeWeight 有效）；0 = 全部边权取 1.0
    uint8_t  reserved[6];///< 保留；必须置 0
} XmGraphBuildOpts;

/**
 * @brief 由边表构图（邻接按 CSR 存储）。[STABLE]
 * @param[in]  opts       构图选项（**必填**）。
 * @param[in]  edgeFrom   边的起点数组（长度 >= opts->edgeCount）。
 * @param[in]  edgeTo     边的终点数组（长度 >= opts->edgeCount）。
 * @param[in]  edgeWeight 边权数组（长度 >= opts->edgeCount；`weighted == 0` 时可为 NULL）。
 * @param[out] graph      新建的图（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM opts/graph 为空、`opts->structSize` 不匹配、维度为负、
 *                    边的端点越界，或边权含 NaN。
 * @retval XM_OOM       分配失败。
 * @note **无向图每条边存两次**（u→v 与 v→u 各一条）⇒ 邻接对称，度数统计与
 *       遍历不必再做对称性判断。
 * @note 邻接行内的邻居**按编号升序**排列 ⇒ 结构唯一、遍历顺序确定。
 * @note 允许**重边**（同一对端点多次出现）—— 邻接是多重图语义。
 * @note 边权含 **±Inf** 不判错；含 **NaN** 判坏参数（03 篇 §5.1）。
 * @see XmSparse_GraphFree()
 */
XmStatus XmSparse_GraphBuild(const XmGraphBuildOpts* opts, const int64_t* edgeFrom,
                              const int64_t* edgeTo, const double* edgeWeight, XmGraph* graph);

/**
 * @brief 释放图持有的邻接缓冲并清零结构。[STABLE]
 * @param[in,out] graph 目标图；可为 NULL（无操作）。
 * @see XmSparse_GraphBuild()
 */
void XmSparse_GraphFree(XmGraph* graph);

/**
 * @brief 度数统计（出度 / 入度 / 总度）。[STABLE]
 * @param[in]  g           图（只读）。
 * @param[out] outDegree   出度数组（可为 NULL；长度 >= nodeCount）。
 * @param[out] inDegree    入度数组（可为 NULL；长度 >= nodeCount）。
 * @param[out] totalDegree 总度数组（可为 NULL；长度 >= nodeCount）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g 为空或图非法。
 * @note **无向图**：出度 = 入度 = 该顶点的邻居数（每条边存两次）；总度 = 出度 +
 *       入度（= 邻居数的两倍，因为邻接里每条边存了两份）。
 * @note **有向图**：出度 = 出边条数，入度 = 入边条数，总度 = 两者之和。
 * @note **总度恒等于「出度 + 入度」，与调用方给出哪些缓冲无关**：只索取总度而
 *       不给出度缓冲时，入度由本层另算（不得把"没给缓冲"当成"该侧为 0"）。
 * @note 出度 / 入度只统计**边条数**（重边按条计），与权值无关。
 * @see XmSparse_GraphBuild()
 */
XmStatus XmSparse_GraphDegrees(const XmGraph* g, int64_t* outDegree, int64_t* inDegree,
                                int64_t* totalDegree);

/**
 * @brief 连通分量（**本批实现弱连通分量**）。[STABLE]
 * @param[in]  g              图（只读）。
 * @param[out] component      分量编号数组（调用方提供，长度 >= nodeCount）。
 * @param[out] componentCount 分量个数（可为 NULL）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g 或 component 为空，或图非法。
 * @note **无向图** ⇒ 本函数给出通常意义的连通分量；**有向图** ⇒ 给出**弱**
 *       连通分量（忽略方向）。**强连通分量（Tarjan）本批未实现**。
 * @note 分量编号从 0 起，并按"分量内最小顶点编号"升序 ⇒ 结果唯一可复现。
 * @note 顶点 v 与 w 同分量 ⇔ `component[v] == component[w]`。
 * @see XmSparse_GraphDegrees()
 */
XmStatus XmSparse_GraphComponents(const XmGraph* g, int64_t* component, int64_t* componentCount);

/**
 * @brief 拓扑排序（有向无环图）。[STABLE]
 * @param[in]  g          图（只读；须为有向图）。
 * @param[out] order      拓扑序缓冲（调用方提供，长度 >= nodeCount）。
 * @param[out] orderCount 输出的顶点数（可为 NULL）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM g/order 为空，或图非法。
 * @retval XM_DOMAIN     图**含环** ⇒ 拓扑序不存在（**可区分于"排序失败"**，
 *                       08 篇 §4.5）；此时不写任何出参。
 * @note 拓扑序**不唯一**：本实现固定为"每次取编号最小的零入度顶点"
 *       （Kahn 算法 + 最小堆）⇒ 同一输入的结果唯一、可复现。
 * @note 判定依据：输出的每条边 u→v 满足 u 在 v 之前。
 * @see XmSparse_GraphComponents()
 */
XmStatus XmSparse_GraphTopologicalOrder(const XmGraph* g, int64_t* order, int64_t* orderCount);

/**
 * @brief 最大匹配（**本版范围外** ⇒ 恒返回 `XM_NOT_IMPLEMENTED`）。[STABLE]
 * @param[in]  g            图（只读；**可为 NULL**——本入口恒失败，不解引用）。
 * @param[out] matchingSize 匹配边数；**恒不写**（失败不写出参，22 篇 §3.1）。
 * @return XmStatus **恒**为 `XM_NOT_IMPLEMENTED`。
 * @retval XM_NOT_IMPLEMENTED 恒定：一般图（blossom）与二分图（Hopcroft–Karp）最大
 *                       匹配**均不在本版范围**（08 篇 §4.6）。
 * @note **本入口恒失败，且恒以同一码失败**：它存在的唯一目的，是让"要最大匹配"的
 *       调用方拿到一个**语义化的拒绝**，而不是在链接期才发现缺符号。
 * @note **绝不返回近似匹配或贪心匹配冒充最大匹配**（那才是"静默出错结果"）；也
 *       **绝不返回 `XM_OK`**（AGENTS.md §2）。
 * @note 失败时 `matchingSize` **保持调用方原值**（不写 0——"写 0"与"合法的空匹配"
 *       不可区分）。
 * @see XmSparse_GraphComponents()
 */
XmStatus XmSparse_MaximumMatching(const XmGraph* g, int64_t* matchingSize);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPARSE_GRAPH_H */
