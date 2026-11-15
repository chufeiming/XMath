/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   QR.h
 *  模块:   linalg（L3 稠密线性代数） / qr（Householder QR）
 *  职责:   Householder QR 与列主元 QR 的两段式入口、Q 的显式生成与预筛诊断
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 列主元 QR 只作秩判定的预筛**：研究资料已指出 rank-revealing QR 的诊断
 *      **不可靠**——列主元排列 `jpvt` 是**列主元排列，不等于**严格的奇异值排名
 *      （07 篇 §4.2、§4.6 的陷阱②）。故本层把列主元 QR 的定位写死在头注释里：
 *      它用于"快速排除明显满秩的良态矩阵"，**秩的最终判定必须回到 SVD**。
 *
 *      **R2 Householder 而非 classical Gram–Schmidt**：后者在正交化上损失 O(ε·κ)，
 *      Householder 反射的正交性损失可控（07 篇 §4.2）。Q 以隐式形态（反射序列）产生，
 *      需要时显式生成为 m×n 的瘦 Q。
 *
 *      **R3 先平衡后分解**：07 篇 §4.9 要求 QR 路径必须先做平衡 / 缩放，否则主元
 *      增长因子与正交性损失会放大 E2。本层对 rcond 等诊断量的口径按"**对平衡后
 *      矩阵**的估计"登记（副作用必须登记）。
 *------------------------------------------------------------------------------
 *      **R4 符号约定与置换语义钉死**（07 篇 §4.2）：`R` 的对角元**恒非负**
 *      （`R_ii >= 0`）⇒ 分解唯一、可逐元素断言；列主元路径的 `colPivot[j]` =
 *      **原矩阵中成为置换后第 j 列的来源列下标** ⇒ `(A·P)[:, j] = A[:, colPivot[j]]`。
 *      两条都只改注释即写进公共面（本文件 rev2 未动任何签名与结构体布局）。
 *
 *      **R5 ±Inf 入参口径（族级 `@note`；D-124 裁定）**：本族**不因入参含 ±Inf
 *      单独失败**（03 篇 §5.1：多数函数对 ±Inf 入参有定义，直接判 `XM_BAD_PARAM`
 *      会误杀合法的极限用法）——入参校验**只把 NaN 当坏参数**（⇒ `XM_BAD_PARAM`），
 *      **±Inf 一律放行**；**运算结果非有限** ⇒ `XM_NUMERIC`（数值失效，**不是**
 *      参数错）；结果有限 ⇒ 照常返回 `XM_OK`。⇒ 本条是**族级**约定（各入口的
 *      `@retval` 已逐条登记 `XM_NUMERIC`），**不逐入口重复刷屏**。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、linalg/matrix、linalg/opts、linalg/status
 *  导出:   XmLinalgQrResult、XmLinalg_QrQuery、XmLinalg_QrFactor、
 *          XmLinalg_QrPivotQuery、XmLinalg_QrPivotFactor
 *  不变量: 成功时 result->q 为 m×n、result->r 为 n×n（m >= n）；
 *          列主元路径 result->colPivot 长度 = n 且为列的一个排列；
 *          **R 的对角元非负（R_ii >= 0）**
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev  **族级 `@note`：±Inf 入参口径**（D-124 裁定，**只改注释**）：
 *                      本族不因入参含 ±Inf 单独失败（03 篇 §5.1）；运算结果非有限 ⇒
 *                      `XM_NUMERIC`；结果有限 ⇒ 照常返回 `XM_OK`。结构体布局与全部
 *                      入口签名**一字未动**（ABI 零漂移）。
 *      2026-10-23  rev2  写死符号约定（R_ii >= 0）与列主元的置换语义
 *                      （colPivot[j] = 置换后第 j 列的来源列下标）；**只改注释**，
 *                      结构体布局与三条入口签名一字未动（ABI 零漂移）
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_QR_H
#define XMATH_LINALG_QR_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief QR 分解结果（Q / R / 列主元 / 诊断量）。[STABLE]
 * @note 因子布局：`Q` 为 m×n 瘦正交阵（列正交），`R` 为 n×n 上三角阵，满足
 *       `A = Q·R`（列主元路径为 `A·P = Q·R`，`P` 由 `colPivot` 给出）。
 * @note **R 的对角元符号约定**：**`R_ii >= 0`**（秩亏时 `R_ii = 0`）——数据无关的
 *       恒等式 ⇒ (R, P) 唯一确定 Q（07 篇 §4.2）。
 * @note **列主元的置换语义**：`colPivot[j]` = **原矩阵中成为置换后第 j 列的来源列
 *       下标** ⇒ `(A·P)[:, j] = A[:, colPivot[j]]`，且 `colPivot` 恒为 0..n−1 的排列
 *       （07 篇 §4.2）。
 */
typedef struct XmLinalgQrResult {
    XmMatrixView q;        ///< 瘦 Q（m×n）；列主元路径下为空视图（不生成 Q）
    XmMatrixView r;        ///< 上三角 R（n×n）
    int64_t* colPivot;     ///< 列主元排列；长度 = n；**调用方拥有**
    int64_t colPivotCount; ///< 列主元个数（恒 = n）
    double rcond;          ///< 1/cond₁(A) 的**估计**（对平衡后矩阵）；> 0 表示未判奇异
    XmErrBound err;        ///< 分解结果的**相对 2-范数**后向误差界（E1 舍入）
    XmCert cert;           ///< 可判定性：成功路径为 XM_CERT_BOUNDED
} XmLinalgQrResult;

/**
 * @brief 查询 Householder QR 所需的工作区与结果尺寸（两段式第一步）。[STABLE]
 * @param[in]  a    输入矩阵视图（只读）；要求 rows >= cols
 * @param[in]  opts 选项；可为 NULL（等价全默认）
 * @param[out] q    容量查询结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 或 q 为空，视图非法，rows < cols，或 opts 不合规。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @see XmLinalg_QrFactor
 */
XmStatus XmLinalg_QrQuery(const XmMatrixView* a, const XmLinalgOpts* opts, XmLinalgQuery* q);

/**
 * @brief 执行 Householder QR 并显式生成 Q（两段式第二步）。[STABLE]
 * @param[in]  a      输入矩阵视图（只读）
 * @param[in]  opts   选项；可为 NULL（等价全默认）
 * @param[in]  work   工作区缓冲；可为 NULL（实现内部分配并在返回前释放）
 * @param[out] result 分解结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / result 为空，视图非法，rows < cols，或工作区容量不足。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @retval XM_NUMERIC 运算中产生 NaN / ±Inf。
 * @retval XM_OOM       工作区分配失败。
 * @retval XM_OVERFLOW  结果缓冲尺寸不足（按 22 篇 §3.1 例外 E1：写入所需行数与列数）。
 * @note **误差界口径**：`err.abs` 是 `‖computed − exact‖₂` 的上界；`err.rel` 是相对上界。
 * @note **符号约定**：`R` 的对角元**恒非负**（`R_ii >= 0`；秩亏时 `R_ii = 0`）——
 *       Householder 反射的稳定符号约定会让对角元符号随数据变号 ⇒ 实现因此在分解
 *       完成后做符号规范化：设 `D = diag(±1)`，对 `R_ii < 0` 的 i 取 `d_i = -1`，
 *       令 `Q' = Q·D`（取反 `Q` 的第 i 列）且 `R' = D·R`（取反 `R` 的**第 i 行**，
 *       含对角元）⇒ `Q'·R' = Q·D·D·R = Q·R = A` ⇒ `A = Q·R` 逐位不变（只改符号、
 *       不引入新的舍入）⇒ 该约定数据无关、可逐元素断言（07 篇 §4.2）。
 * @note **秩亏不判失败**：输入秩亏（`R` 的对角元出现 0 或数量级上为零）时分解
 *       **依然成立**，只是 `rcond` 记为 0（判为奇异）；本入口不返回奇异类的失败码。
 * @see XmLinalg_QrQuery
 */
XmStatus XmLinalg_QrFactor(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                            XmLinalgQrResult* result);

/**
 * @brief 查询列主元 QR 所需的工作区与结果尺寸（两段式第一步）。[STABLE]
 * @param[in]  a    输入矩阵视图（只读）；要求 rows >= cols
 * @param[in]  opts 选项；可为 NULL（等价全默认）
 * @param[out] q    容量查询结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 或 q 为空，视图非法，rows < cols，或 opts 不合规。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @note 本入口**不生成 Q**（预筛用途只需要 R 与列主元排列）。
 * @note **置换语义**：`colPivot[j]` = **原矩阵中成为置换后第 j 列的来源列下标**
 *       ⇒ `(A·P)[:, j] = A[:, colPivot[j]]`，`A·P = Q·R`；`colPivot` 恒为 0..n−1 的
 *       排列（07 篇 §4.2）。
 * @see XmLinalg_QrPivotFactor
 */
XmStatus XmLinalg_QrPivotQuery(const XmMatrixView* a, const XmLinalgOpts* opts, XmLinalgQuery* q);

/**
 * @brief 执行列主元 Householder QR（两段式第二步；秩判定预筛用）。[STABLE]
 * @param[in]  a      输入矩阵视图（只读）
 * @param[in]  opts   选项；可为 NULL（等价全默认）
 * @param[in]  work   工作区缓冲；可为 NULL（实现内部分配并在返回前释放）
 * @param[out] result 分解结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / result 为空，视图非法，rows < cols，或工作区容量不足。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @retval XM_NUMERIC 运算中产生 NaN / ±Inf。
 * @retval XM_OOM       工作区分配失败。
 * @retval XM_OVERFLOW  结果缓冲尺寸不足（按 22 篇 §3.1 例外 E1：写入所需行数与列数）。
 * @note **符号约定**：与 `XmLinalg_QrFactor` 同 —— `R` 的对角元**恒非负**
 *       （`R_ii >= 0`）⇒ (R, P) 唯一确定 Q（07 篇 §4.2）。
 * @note **置换语义**：`colPivot[j]` = **原矩阵中成为置换后第 j 列的来源列下标**
 *       ⇒ `(A·P)[:, j] = A[:, colPivot[j]]`，`A·P = Q·R`；`colPivot` 恒为 0..n−1 的
 *       排列（07 篇 §4.2）。本入口**不生成 Q** ⇒ `result->q` 保持调用方的原值。
 * @warning **列主元排列不是奇异值排名**：本结果**不得**用作秩判定依据；
 *          秩判定必须走奇异值（见 `XmLinalg_RankFactor`）。
 * @see XmLinalg_RankFactor
 */
XmStatus XmLinalg_QrPivotFactor(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                                 XmLinalgQrResult* result);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_QR_H */
