/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SVD.h
 *  模块:   linalg（L3 稠密线性代数） / svd（奇异值分解）
 *  职责:   奇异值分解的两段式入口、奇异值/向量结果与符号约定
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 符号约定是位级可复现的前提**：奇异向量的**符号在数学上是不确定的**
 *      （± 等价）⇒ 若不固定约定，同一输入在不同实现上会给出符号相反的向量，
 *      03 篇 §6 的位级一致承诺就落空。故本层规定：**每个奇异向量按"首个达到最大
 *      绝对值的分量非负"归一**（07 篇 §4.4）。该规则由门禁与单元用例双重校验。
 *
 *      **R2 奇异值排序固定为降序**：σ₁ >= σ₂ >= ... >= σ_min；秩判定与阈值 τ 的
 *      语义都依赖这个次序（07 篇 §4.6）。
 *
 *      **R3 误差界口径**：奇异值分解的**奇异值**是后向稳定计算的产物，其绝对误差
 *      界可由 `γ_n‖A‖₂` 给出（可计算上界）；但**奇异向量**的误差界依赖条件数
 *      （估计型）⇒ 本层只对奇异值给出界，向量部分以 `XM_CERT_UNVERIFIED` 标注。
 *
 *      **R4 ±Inf 入参口径（族级 `@note`；D-124 裁定）**：本族**不因入参含 ±Inf
 *      单独失败**（03 篇 §5.1：多数函数对 ±Inf 入参有定义，直接判 `XM_BAD_PARAM`
 *      会误杀合法的极限用法）——入参校验**只把 NaN 当坏参数**（⇒ `XM_BAD_PARAM`），
 *      **±Inf 一律放行**；**运算结果非有限** ⇒ `XM_NUMERIC`（数值失效，**不是**
 *      参数错）；结果有限 ⇒ 照常返回 `XM_OK`。⇒ 本条是**族级**约定（各入口的
 *      `@retval` 已逐条登记 `XM_NUMERIC`），**不逐入口重复刷屏**。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、linalg/matrix、linalg/opts、linalg/status
 *  导出:   XmLinalgSvdResult、XmLinalg_SvdQuery、XmLinalg_SvdFactor
 *  不变量: 成功时 result->u 为 m×n、result->v 为 n×n；
 *          result->singularValues 长度 = min(m,n) 且按降序排列；
 *          每个奇异向量的"首个最大绝对值分量"为正
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev  **族级 `@note`：±Inf 入参口径**（D-124 裁定，**只改注释**）：
 *                      本族不因入参含 ±Inf 单独失败（03 篇 §5.1）；运算结果非有限 ⇒
 *                      `XM_NUMERIC`；结果有限 ⇒ 照常返回 `XM_OK`。结构体布局与全部
 *                      入口签名**一字未动**（ABI 零漂移）。
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_SVD_H
#define XMATH_LINALG_SVD_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 奇异值分解结果。[STABLE]
 * @note 分解关系：`A = U · diag(σ) · Vᵀ`（A 为 m×n，k = min(m,n)，σ 长度 = k）。
 * @note 尺寸：`u` 为 **m×k**（左奇异向量，列正交），`v` 为 **n×k**（右奇异向量，
 *       列正交）——不是 m×n / n×n。
 */
typedef struct XmLinalgSvdResult {
    XmMatrixView u;            ///< 左奇异向量（m×n），列正交
    XmMatrixView v;            ///< 右奇异向量（n×n），列正交
    double* singularValues;    ///< 奇异值（降序）；**调用方拥有**，长度 = min(m,n)
    int64_t singularCount;     ///< 奇异值个数（= min(m,n)）
    XmErrBound err;            ///< 奇异值的**相对 2-范数**后向误差界（E1 舍入）
    XmCert cert;               ///< 可判定性：奇异值 BOUNDED；奇异向量 UNVERIFIED
} XmLinalgSvdResult;

/**
 * @brief 查询 SVD 所需的工作区与结果尺寸（两段式第一步）。[STABLE]
 * @param[in]  a    输入矩阵视图（只读）
 * @param[in]  opts 选项；可为 NULL（等价全默认）
 * @param[out] q    容量查询结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 或 q 为空，视图非法，或 opts 不合规。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @note 容量口径：`factorRows/factorCols` = U 的尺寸（m×n）；`secondRows/secondCols`
 *       = V 的尺寸（n×n）；`scalarCount` = 奇异值个数 = min(m,n)。
 * @see XmLinalg_SvdFactor
 */
XmStatus XmLinalg_SvdQuery(const XmMatrixView* a, const XmLinalgOpts* opts, XmLinalgQuery* q);

/**
 * @brief 执行奇异值分解（两段式第二步）。[STABLE]
 * @param[in]  a      输入矩阵视图（只读）
 * @param[in]  opts   选项；可为 NULL（等价全默认）
 * @param[in]  work   工作区缓冲；可为 NULL（实现内部分配并在返回前释放）
 * @param[out] result 分解结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / result 为空，视图非法，奇异值缓冲为空，或工作区容量不足。
 * @retval XM_CONVERGENCE 迭代类算法在 `opts->maxIterations` 内未收敛。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @retval XM_NUMERIC    运算中产生 NaN / ±Inf。
 * @retval XM_OOM       工作区分配失败。
 * @retval XM_OVERFLOW  结果缓冲尺寸不足（按 22 篇 §3.1 例外 E1：写入所需行数与列数）。
 * @note **符号约定**：每个**左**奇异向量（`u` 的列）按"首个达到最大绝对值的分量
 *       非负"归一（07 篇 §4.4；位级可复现的前提）。右奇异向量（`v` 的列）的符号
 *       由 `A = U·diag(σ)·Vᵀ` 的耦合关系随之确定（同一列的 `u` 与 `v` **同号翻转**）
 *       ——两侧各自独立归一会破坏这个分解关系，故约定只定义在左侧。
 * @note **奇异值降序**排列。
 * @see XmLinalg_SvdQuery
 */
XmStatus XmLinalg_SvdFactor(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                             XmLinalgSvdResult* result);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_SVD_H */
