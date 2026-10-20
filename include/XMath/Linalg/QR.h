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
 *  依赖:   core/status、core/precision、linalg/matrix、linalg/opts、linalg/status
 *  导出:   XmLinalgQrResult、XmLinalg_QrQuery、XmLinalg_QrFactor、
 *          XmLinalg_QrPivotQuery、XmLinalg_QrPivotFactor
 *  不变量: 成功时 result->q 为 m×n、result->r 为 n×n（m >= n）；
 *          列主元路径 result->colPivot 长度 = n 且为列的一个排列
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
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
 * @note **误差界口径**：`err.abs` 是 `‖computed − exact‖₂` 的上界；`err.rel` 是相对上界。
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
