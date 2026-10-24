/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Chebyshev.h
 *  模块:   numeric（L6 数值方法） / cheb（Chebyshev 节点与求值器）
 *  职责:   Chebyshev 节点/权生成与 Clenshaw 求值器（全库唯一一份，L7 向下调用）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 生成器落在 L6、L7 向下调用**：Clenshaw–Curtis 求积与 Chebyshev 逼近
 *      共用同一套节点/权/求值器（10 篇 §2.6 的归属裁定）。L6 在 L7 之下
 *      （00 篇 §3.2「L6 在 L7 之前」）⇒ 由 L6 提供**全库唯一一份**实现，
 *      L7 不得重复实现（否则两处各写一遍正是 00 篇要避免的反面）。
 *      代价是它进入 ABI 快照（+1 族）⇒ 已登记在案。
 *
 *      **R2 节点生成不用三角函数**：Chebyshev 节点在数学上是对应 Jacobi 矩阵的
 *      特征值（Golub–Welsch）⇒ 走「Jacobi 矩阵 + QL 隐式移位」路线时，节点
 *      生成**只用四则运算与开方**。这样既避开 03 篇 §6.2 的「超越函数自研」
 *      负担（自研 cos 的末位误差会二次污染节点），也让本层与 L7 的超越函数
 *      实现**零耦合**。
 *
 *      **R3 权重的口径必须写死，否则调用方无从解读**：Gauss 型节点的权是
 *      **Gauss–Chebyshev 权重**（对应权函数 1/√(1−x²)）⇒ **Σw = π**，
 *      不是 2。10 篇 §6 锚点 20 写的「Σw = 2」与该定义**不相容**（Σw = 2 是
 *      均匀权下的 Clenshaw–Curtis 权口径）⇒ 本头按**数学定义**实现并在此
 *      显式声明，差异已登记为待裁项交负责人裁定。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status
 *  导出:   XM_NUMERIC_MAX_NODES、XM_NUMERIC_MAX_WORK_ELEMS、XM_NUMERIC_MAX_SEGMENTS、
 *          XmNumeric_ChebyshevNodesLobatto、XmNumeric_ChebyshevNodesGauss、
 *          XmNumeric_ChebyshevClenshaw
 *  不变量: 节点生成成功时 x 严格升序且落在 [−1, 1] 内；Gauss 型的权全为正且
 *          Σw = π（误差 ≤ 1e-15）；Clenshaw 求值对给定系数与点返回确定值；
 *          XM_NUMERIC_MAX_NODES 恒为 1024；XM_NUMERIC_MAX_WORK_ELEMS 恒为 1 048 576；
 *          XM_NUMERIC_MAX_SEGMENTS 恒为 65 536
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O601：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：文档化两个节点生成入口的
 *                             **节点数上限 1024**（越界在分配之前判红 ⇒ 分配
 *                             失败被限制在有界的小额申请上，25 篇 §3）
 *      2026-10-23  rev3  W18（负责人裁定二 / 三）：三个上界由层内私有常量升格为
 *                             **公共宏**（本头是它们的**唯一公共定义点**：本头是
 *                             本层最原始的公共头 ⇒ 其它公共头 include 本头即可
 *                             拿到宏，**不重复定义**、也不倒置模块依赖方向）；
 *                             规范性说明中的裸数字改写为宏名；并按裁定二订正
 *                             rev2 条目「分配失败不可达」的措辞（① 只保证分配量
 *                             有可证上界 ⇒ 失败被限制在有界的小额申请上，
 *                             **逻辑上仍可能失败** ⇒ 本层不承诺字面返回 XM_OOM）
 *============================================================================*/
#ifndef XMATH_NUMERIC_CHEBYSHEV_H
#define XMATH_NUMERIC_CHEBYSHEV_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 本层的**节点数 / 规则阶数**上限（进入 **O(n²) 工作区**的那族量）。[STABLE]
 * @note 值 = **1024**。Gauss 规则生成、Chebyshev 两型节点生成、Chebyshev 拟合与
 *       Chebyshev 插值共用同一族 O(n²) 工作区 ⇒ **一个数封顶全族**，避免出现
 *       「一处封顶、另一处没封」的漂移（各族的**具体落点**见各自的入口）。
 * @note **这是 28 篇 D-45 ①「有界分配」的公共落点**：n ≤ 该上限 ⇒ 分配量有
 *       **可证上界** ⇒ 超出上界在**分配之前**就被判红（`XM_BAD_PARAM`）。
 *       ⚠ 按负责人裁定二：① 只保证「分配失败被限制在**有界的小额申请**上」
 *       （本族 ≤ 8 MiB），**逻辑上仍可能失败** ⇒ 本层**不承诺**「分配失败 ⇒
 *       字面返回 `XM_OOM`」（那需要 D-45 ③「经 Core 的分配原语分配」）。
 * @see XM_NUMERIC_MAX_WORK_ELEMS, XM_NUMERIC_MAX_SEGMENTS
 */
#define XM_NUMERIC_MAX_NODES 1024

/**
 * @brief 本层的**线性工作区元素数**上限（层内 O(n) 缓冲的元素总数）。[STABLE]
 * @note 值 = **1 048 576**（8 MiB / 缓冲）。元素数 = 元素个数 × 每元素的「槽数」
 *       （例：ODE 的阶段导数槽是 7n ⇒ 受约束的是 **7n** 而不是 n）。
 * @note 同属 D-45 ①：工作区大小不再由调用方的参数直接决定 ⇒ 「一个精心构造的
 *       输入」无法把库变成内存放大器（25 篇 §5 资源耗尽）；失败仍被限制在
 *       **有界的小额申请**上（裁定二）。
 * @see XM_NUMERIC_MAX_NODES, XM_NUMERIC_MAX_SEGMENTS
 */
#define XM_NUMERIC_MAX_WORK_ELEMS 1048576

/**
 * @brief 本层的**计数**上限（分治子区间数 / 奇点个数 / 级数项数）。[STABLE]
 * @note 值 = **65 536**。这三者是「**计数**」而非「元素数」：Adaptive 的区间缓冲
 *       每段 5 个 double（40 字节）⇒ 65 536 段约 2.5 MiB；Wynn 的 ε 表是 4 块
 *       maxTerms 元缓冲 ⇒ 65 536 项约 2 MiB。
 * @note 同属 D-45 ①：计数上界 ⇒ 缓冲大小有可证上界 ⇒ 失败被限制在有界的小额
 *       申请上（裁定二）。
 * @see XM_NUMERIC_MAX_NODES, XM_NUMERIC_MAX_WORK_ELEMS
 */
#define XM_NUMERIC_MAX_SEGMENTS 65536

/**
 * @brief 生成 Chebyshev–Gauss–Lobatto 节点（第一类 Chebyshev 多项式的极值点）。[INTERNAL]
 * @param[in]  n   节点数（**2 ≤ n ≤ XM_NUMERIC_MAX_NODES**；n = 2 时返回 {−1, 1}）。
 * @param[out] x   节点输出（升序；长度 n；x[0] = −1、x[n−1] = 1）。
 * @param[out] err 误差上界；成功时恒被写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM n < 2 或 **n > XM_NUMERIC_MAX_NODES**，或 x / err 为空指针。
 * @retval XM_NUMERIC    特征分解未收敛（节点无法生成）。
 * @note 节点定义：x_k = cos(kπ/(n−1))，k = 0…n−1；本实现经 Golub–Welsch
 *       等价路径生成，**不调用三角函数**（盒式头 R2）。
 * @note `err` 只含**节点表示误差**（E1 舍入，量级 ~1e-16）；它**不是**
 *       「用这些节点做求积的误差界」——后者见 XmQuadResult.err。
 * @note **上限 XM_NUMERIC_MAX_NODES 是「分配失败必须被处理」的落点**：节点生成走
 *       Jacobi 矩阵的 QL 特征分解，工作区随节点数增长 ⇒ 上界让分配量有**可证
 *       上界** ⇒ 超出上界在**分配之前**就被判红（`XM_BAD_PARAM`）⇒ 分配失败被
 *       限制在**有界的小额申请**上（25 篇 §3；28 篇 D-45 ①「有界分配」；
 *       ⚠ 裁定二：① **不承诺**字面返回 `XM_OOM`）。
 * @see XmNumeric_ChebyshevNodesGauss(), XmNumeric_ChebyshevClenshaw()
 */
XmStatus XmNumeric_ChebyshevNodesLobatto(int32_t n, double* x, XmErrBound* err);

/**
 * @brief 生成 Gauss 型 Chebyshev 节点与权（第一类 Chebyshev 多项式的零点）。[INTERNAL]
 * @param[in]  n   节点数（**1 ≤ n ≤ XM_NUMERIC_MAX_NODES**）。
 * @param[out] x   节点输出（升序；长度 n；全部严格落在 (−1, 1) 内）。
 * @param[out] w   权输出（长度 n；全为正；Σw = π）。
 * @param[out] err 误差上界；成功时恒被写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM n < 1 或 **n > XM_NUMERIC_MAX_NODES**，或 x / w / err 为空指针。
 * @retval XM_NUMERIC    特征分解未收敛（节点无法生成）。
 * @note 节点定义：x_k 为 T_n 的零点（cos((2k−1)π/(2n))）；**权是
 *       Gauss–Chebyshev 权重**（对应权函数 1/√(1−x²)）⇒ **Σw = π**。
 *       若调用方需要「均匀权下的求积权」，请用 Clenshaw–Curtis 口径
 *       （Σw = 2），两者不可混用（盒式头 R3）。
 * @note `err` 只含节点与权的**表示误差**（E1 舍入）；不是求积误差界。
 * @note **上限 XM_NUMERIC_MAX_NODES 是「分配失败必须被处理」的落点**：特征向量
 *       工作区是 **O(n²)**（n = XM_NUMERIC_MAX_NODES 时约 8 MiB）⇒ 上界让分配量
 *       有**可证上界** ⇒ 超出上界在**分配之前**就被判红（`XM_BAD_PARAM`）⇒ 分配
 *       失败被限制在**有界的小额申请**上（25 篇 §3；28 篇 D-45 ①「有界分配」；
 *       ⚠ 裁定二：① **不承诺**字面返回 `XM_OOM`）。无上限时 `n` 就是内存放大器
 *       （n = 10⁵ ⇒ 80 GiB 申请 ⇒ 进程终止而不是 `XM_OOM`）。
 * @see XmNumeric_ChebyshevNodesLobatto(), XmNumeric_ChebyshevClenshaw()
 */
XmStatus XmNumeric_ChebyshevNodesGauss(int32_t n, double* x, double* w, XmErrBound* err);

/**
 * @brief Chebyshev 级数的 Clenshaw 求值：Σ_{j=0}^{n-1} c_j·T_j(x)。[INTERNAL]
 * @param[in]  n     项数（≥ 1）。
 * @param[in]  c     Chebyshev 系数（长度 n；c[0] 对应 T_0 = 1）。
 * @param[in]  x     求值点（须满足 |x| ≤ 1；超出时结果无意义）。
 * @param[out] value 求值结果；失败时不写。
 * @param[out] err   误差上界；成功时恒被写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM n < 1，或 c / value / err 为空指针。
 * @retval XM_NUMERIC    Clenshaw 递推产生非有限中间量（数值不可判定）。
 * @note `err` 只含**递推求值本身的舍入**（E1，量级 ~n·u·Σ|c_j|）；
 *       **不含**系数的逼近误差（那属调用方的数据/建模问题，03 篇 §3.2 的 E6）。
 * @see XmNumeric_ChebyshevNodesGauss()
 */
XmStatus XmNumeric_ChebyshevClenshaw(int32_t n, const double* c, double x, double* value,
                                      XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_NUMERIC_CHEBYSHEV_H */
