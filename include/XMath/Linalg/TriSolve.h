/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TriSolve.h
 *  模块:   linalg（L3 稠密线性代数） / trisolve（三角求解与带状 LU）
 *  职责:   三角求解（前代/回代、置换）、带状 LU 分解与带状回代
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 带状结构是本层要补的空白**：带状（FDM / Laplace / Toeplitz）稠密化的
 *      代价是 O(n²)，而带状 LU 是 O(n·b)。主流线性代数库**不提供带状 LU**（只覆盖
 *      带状 Cholesky）⇒ 本条是自研补位，不属"重写成熟库内核"（07 篇 §4.11）。
 *
 *      **R2 主元只在带内搜索**：带内无非零主元 ⇒ 判奇异并返回 `XM_SINGULAR`，
 *      **不可**越出带外找主元——越带即破坏 O(n·b) 的复杂度承诺（07 篇 §4.11）。
 *
 *      **R3 三角求解必须校验输入确实是三角阵**：输入不是三角阵时返回
 *      `XM_BAD_PARAM`，**不**静默按三角处理（07 篇 §4.11、§6 验收锚点 11）。
 *      对称/三角结构的判定用有界容差（`|x| <= eps·max|A|`），不用浮点 `==`
 *      （22 篇 §4）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、linalg/matrix、linalg/opts、linalg/status
 *  导出:   XmLinalgBandLuResult、XmLinalg_TriSolve、XmLinalg_BandLuQuery、
 *          XmLinalg_BandLuFactor、XmLinalg_BandLuSolve
 *  不变量: 带状存储的行宽恒为 4*kl+ku+1；A(i,j) 存于 band[j][(2*kl+ku)+i-j]
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev3  `XmLinalg_BandLuFactor` 的 `@retval XM_UNSUPPORTED` 扩写：
 *                      新增「带内换行会使非零元素越过扩展带窗口 ⇒ 分解失真」这一触发
 *                      条件（28 篇 D-103：显式失败，不产出错的分解）⇒ 补一条 @note
 *                      说明失败路径不写出参；`XmLinalg_BandLuSolve` 补一条 @note（本
 *                      入口只消费成功的分解结果）。★ **签名与结构体布局一字未改**
 *                      ⇒ ABI 零漂移（23 篇 §3 五件套第 3 件：承诺面与实现同批落地）。
 *      2026-10-21  rev2  XmLinalg_BandLuSolve 去掉未被消费的配置指针形参
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_TRISOLVE_H
#define XMATH_LINALG_TRISOLVE_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 带状 LU 分解结果。[STABLE]
 * @note **带存储布局（带号布局 + 扩展带窗口）**：n 行（索引 = 矩阵的**列** j）
 *       × (4·kl+ku+1) 列（索引 = 带号 r = (2·kl+ku)+i−j）。矩阵元素 `A(i,j)` 存于
 *       `band[j][(2·kl+ku)+i−j]`，有效下标差范围
 *       `-(2·kl+ku) <= i-j <= 2·kl`。
 * @note **为什么窗口比"原始带"宽**：带内换行（主元在带内搜索）会把 L 的乘子往下
 *       搬、把 U 的填充元素往上搬 ⇒ 它们的带号会越出原始带。窗口按最坏搬移距离
 *       扩展（下带 2·kl、上带 2·kl+ku）⇒ 换行不丢元素，分解关系保持成立。
 * @note 下三角存放乘子（单位对角隐含），上三角（含 kl+ku 条超对角线的填充）存放 U。
 */
typedef struct XmLinalgBandLuResult {
    XmMatrixView lu;        ///< 带存储的分解结果（n × (2·kl+ku+2)）
    int64_t kl;             ///< 下带半宽
    int64_t ku;             ///< 上带半宽
    int64_t* pivot;         ///< 带内主元序列；长度 = n；**调用方拥有**
    int64_t pivotCount;     ///< 实际主元交换次数
    XmErrBound err;         ///< 分解结果的**相对 2-范数**后向误差界（E1 舍入）
    XmCert cert;            ///< 可判定性：成功路径为 XM_CERT_BOUNDED
} XmLinalgBandLuResult;

/**
 * @brief 残差型诊断量（**不是**误差上界）。[STABLE]
 * @note 语义：某个**可验证的残差**的大小；**不蕴含**答案的误差（残差小 ≠ 误差小）
 *       （03 篇 §3.4、28 篇 D-14）。本层用它承载"解代回原方程"的残差，与
 *       `XmErrBound` 分开。
 */
typedef struct XmLinalgResidual {
    double normInf;  ///< 残差的无穷范数
    double normFrob; ///< 残差的 Frobenius 范数
} XmLinalgResidual;

/// 三角求解所需的工作区（double 个数）：n·nr + n（解向量 + 乘积向量）[STABLE]
#define XM_LINALG_TRISOLVE_WORKSPACE(n, nr) ((n) * (nr) + (n))

/**
 * @brief 三角求解（前代 / 回代，可带行置换）。[STABLE]
 * @param[in]  a            三角矩阵视图（只读）；要求方阵
 * @param[in]  opts         选项；可为 NULL（等价全默认）
 * @param[in]  upper        非 0 = 上三角；0 = 下三角
 * @param[in]  unitDiagonal 非 0 = 对角线为 1（不读 a 的对角元）
 * @param[in]  ipiv         行置换序列（可为 NULL）；语义与 LU 结果的 `pivot` 一致
 * @param[in]  ipivCount    ipiv 的长度
 * @param[in]  b            右端项视图（只读）
 * @param[out] x            解向量视图（写入）
 * @param[out] err          解的误差界（必填出参）：**前向误差界不可得 ⇒ 恒为
 *                          `abs = +inf`**（需要 cond 的上界，本层不提供）
 * @param[out] residual     残差型诊断量（可为 NULL ⇒ 不计算）：`b − A·x` 的范数
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / x / err 为空，视图非法，维度不匹配，或 **a 不是三角阵**。
 * @retval XM_NUMERIC    运算中产生 NaN / ±Inf。
 * @note **a 不是三角阵 ⇒ `XM_BAD_PARAM`**：不静默按三角处理（07 篇 §6 锚点 11）。
 * @note 三角性判定容差：`|a_ij| <= 100·eps·max_ij|a_ij|`（容差来源：后向稳定界
 *       γ_n 的保守取用）。
 * @see XmLinalg_BandLuSolve
 */
XmStatus XmLinalg_TriSolve(const XmMatrixView* a, const XmLinalgOpts* opts, int32_t upper,
                            int32_t unitDiagonal, const int64_t* ipiv, int64_t ipivCount,
                            const XmMatrixView* b, XmMatrixView* x, XmErrBound* err,
                            XmLinalgResidual* residual);

/**
 * @brief 查询带状 LU 所需的工作区与结果尺寸（两段式第一步）。[STABLE]
 * @param[in]  a    输入矩阵视图（只读）；要求方阵
 * @param[in]  kl   下带半宽；>= 0
 * @param[in]  ku   上带半宽；>= 0
 * @param[in]  opts 选项；可为 NULL（等价全默认）
 * @param[out] q    容量查询结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 或 q 为空，视图非法，非方阵，kl/ku 为负，或 opts 不合规。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @note 容量口径：`factorRows/factorCols` = 结果带矩阵尺寸（n × (4·kl+ku+1)）；
 *       `permLength` = 主元数组长度（n）。
 * @see XmLinalg_BandLuFactor
 */
XmStatus XmLinalg_BandLuQuery(const XmMatrixView* a, int64_t kl, int64_t ku,
                              const XmLinalgOpts* opts, XmLinalgQuery* q);

/**
 * @brief 执行带状 LU 分解（主元只在带内搜索；两段式第二步）。[STABLE]
 * @param[in]  a      输入矩阵视图（只读）；要求方阵
 * @param[in]  kl     下带半宽；>= 0
 * @param[in]  ku     上带半宽；>= 0
 * @param[in]  opts   选项；可为 NULL（等价全默认）
 * @param[in]  work   工作区缓冲；可为 NULL（实现内部分配并在返回前释放）
 * @param[out] result 分解结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / result 为空，视图非法，非方阵，kl/ku 为负，或工作区容量不足。
 * @retval XM_SINGULAR  带内没有非零主元（**不越出带外寻找主元**）。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512），或**带内换行会让
 *                  非零元素越过扩展带窗口**（下带 `2·kl` / 上带 `2·kl+ku`）⇒ 分解会
 *                  失真（`P·A ≠ L·U`）⇒ **不产出分解**（宁可失败不可给错值，28 篇 D-103）。
 * @retval XM_NUMERIC    运算中产生 NaN / ±Inf。
 * @note 复杂度 O(n·(kl+ku)²)：主元搜索与消元都限制在带内。
 * @note **换行导致越窗 ⇒ 显式失败**：`XM_UNSUPPORTED` 路径上分解结果与主元数组**全部
 *       保持调用方的原值**（失败不写出参，core/status 盒式头 R2）⇒ 调用方拿到的
 *       **永远不是**一个失真的分解。
 * @see XmLinalg_BandLuQuery
 */
XmStatus XmLinalg_BandLuFactor(const XmMatrixView* a, int64_t kl, int64_t ku,
                                const XmLinalgOpts* opts, void* work, XmLinalgBandLuResult* result);

/**
 * @brief 带状回代（用带状 LU 分解结果求解）。[STABLE]
 * @param[in]  lu       带状 LU 分解结果（只读）
 * @param[in]  b        右端项视图（只读）
 * @param[out] x        解向量视图（写入）
 * @param[out] err      解的误差界（必填出参）：**前向误差界不可得 ⇒ 恒为
 *                      `abs = +inf`**
 * @param[out] residual 残差型诊断量（可为 NULL ⇒ 不计算）：`b − P⁻¹LUx` 的范数
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM lu / b / x / err 为空，或维度与带存储不匹配。
 * @retval XM_NUMERIC    运算中产生 NaN / ±Inf。
 * @note 残差按 `b − P⁻¹LUx` 计算：带状分解已覆盖原矩阵 ⇒ 无法再取原 A。
 * @note **本入口只消费成功的分解结果**：`XmLinalg_BandLuFactor` 因「带内换行会使
 *       非零元素越过扩展带窗口」而以 `XM_UNSUPPORTED` 拒绝的输入**不得**送入本入口。
 * @note **本入口不接收选项**：带状回代的代价由**带宽**决定（O(n·(kl+ku)²)），
 *       与分块大小无关 ⇒ 选项形参永远不会被消费（死配置指针形参）⇒ 公共面上
 *       把它去掉；分块参数留给真正分块的稠密路径。
 * @see XmLinalg_BandLuFactor
 */
XmStatus XmLinalg_BandLuSolve(const XmLinalgBandLuResult* lu,
                               const XmMatrixView* b, XmMatrixView* x, XmErrBound* err,
                               XmLinalgResidual* residual);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_TRISOLVE_H */
