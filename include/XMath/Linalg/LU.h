/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   LU.h
 *  模块:   linalg（L3 稠密线性代数） / lu（分块 LU 分解）
 *  职责:   分块 LU（部分主元）分解入口与结果结构：打包因子、主元、增长因子、rcond
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 误差界只填"可计算上界"**：分解后向误差 `‖ΔA‖ <= γ_n‖L‖‖U‖` 的两个因子
 *      由分解结果直接算出、γ_n 由 n 与 eps 给出 ⇒ 它是**上界**而非估计，可入
 *      `XmErrBound`（07 篇 §4.8 的分类表）。而 1-范数条件数只是**估计**（`?GECON`
 *      语义的 RCOND）⇒ 由它导出的任何前向界**一律不进** `XmErrBound`，本层的
 *      `cert` 在该情形下标 `XM_CERT_UNVERIFIED`。
 *
 *      **R2 范数口径必须写在头注释里**：`XmErrBound` 是标量结构而本层出参是矩阵，
 *      03 篇 §3.4 第 3 条要求"API 只返回一个范数时必须在头注释写明该范数的定义"。
 *      本层的矩阵型误差界口径为**相对 2-范数误差**：`abs` 是 `‖computed − exact‖₂`
 *      的上界，`rel` 是相对上界（分母用 `‖computed‖₂` 保守代入）。
 *
 *      **R3 事务性提交**：分解先在私有工作区算完，全部结果就绪后**一次性**写入调用方
 *      缓冲 ⇒ 不存在"LU 写了但 err 没写"的半成品状态；失败路径上 `lu` / `pivot` /
 *      `err` / `cert` 全部保持调用方原值（07 篇 §5）。
 *
 *      **R4 ±Inf 入参口径（族级 `@note`；D-124 裁定）**：本族**不因入参含 ±Inf
 *      单独失败**（03 篇 §5.1：多数函数对 ±Inf 入参有定义，直接判 `XM_BAD_PARAM`
 *      会误杀合法的极限用法）——入参校验**只把 NaN 当坏参数**（⇒ `XM_BAD_PARAM`），
 *      **±Inf 一律放行**；**运算结果非有限** ⇒ `XM_NUMERIC`（数值失效，**不是**
 *      参数错）；结果有限 ⇒ 照常返回 `XM_OK`。⇒ 本条是**族级**约定（各入口的
 *      `@retval` 已逐条登记 `XM_NUMERIC`），**不逐入口重复刷屏**。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、linalg/matrix、linalg/opts、linalg/status
 *  导出:   XmLinalgLuResult、XmLinalg_LuQuery、XmLinalg_LuFactor
 *  不变量: 成功时 result->lu 为 min(rows,cols) × cols 的打包分解（L 单位下三角隐含）；
 *          result->pivot 长度 = min(rows,cols)；result->growthUpper >= 实测增长因子；
 *          result->rcond > 0（奇异时本函数不返回 XM_OK）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev  **族级 `@note`：±Inf 入参口径**（D-124 裁定，**只改注释**）：
 *                      本族不因入参含 ±Inf 单独失败（03 篇 §5.1）；运算结果非有限 ⇒
 *                      `XM_NUMERIC`；结果有限 ⇒ 照常返回 `XM_OK`。结构体布局与全部
 *                      入口签名**一字未动**（ABI 零漂移）。
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_LU_H
#define XMATH_LINALG_LU_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief LU 分解结果（打包因子 + 主元 + 诊断量）。[STABLE]
 * @note 因子布局：下三角为 L（**单位对角由约定隐含**，存储中不写 1）、上三角为 U。
 */
typedef struct XmLinalgLuResult {
    XmMatrixView lu;      ///< 打包分解：行主序 min(rows,cols) × cols
    int64_t* pivot;       ///< 主元索引；长度 = min(rows, cols)；**调用方拥有**
    int64_t pivotCount;   ///< 实际主元交换次数
    double growthUpper;   ///< ‖U‖_inf /(‖A‖_inf · min(m,n)) 的上界估计（E2 暴露量）
    double rcond;         ///< 1/cond₁(A) 的**估计**；> 0 表示未判定为奇异
    XmErrBound err;       ///< 分解结果的**相对 2-范数**后向误差界（E1 舍入）
    XmCert cert;          ///< 可判定性：成功路径为 XM_CERT_BOUNDED
} XmLinalgLuResult;

/**
 * @brief 查询 LU 分解所需的工作区与结果尺寸（两段式第一步）。[STABLE]
 * @param[in]  a    输入矩阵视图（只读）
 * @param[in]  opts 选项；可为 NULL（等价全默认）
 * @param[out] q    容量查询结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 或 q 为空，或视图非法，或 opts 的 structSize/version/精度档不符。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @note 容量口径：`workspaceWords` 是**工作区 double 个数**；`factorRows/factorCols`
 *       是结果矩阵尺寸；`permLength` 是主元数组长度。
 * @see XmLinalg_LuFactor
 */
XmStatus XmLinalg_LuQuery(const XmMatrixView* a, const XmLinalgOpts* opts, XmLinalgQuery* q);

/**
 * @brief 执行分块 LU 分解（部分主元；两段式第二步）。[STABLE]
 * @param[in]  a      输入矩阵视图（只读）
 * @param[in]  opts   选项；可为 NULL（等价全默认）
 * @param[in]  work   工作区缓冲；**可为 NULL**（此时由实现内部分配并在返回前释放），
 *                    否则其容量必须 >= `XmLinalg_LuQuery` 报告的 `workspaceWords` 个 double
 * @param[out] result 分解结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / result 为空，视图非法，opts 不合规，或工作区容量不足。
 * @retval XM_SINGULAR 检出精确零主元，或 1-范数条件数估计给出 rcond = 0。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @retval XM_NUMERIC 运算中产生 NaN / ±Inf（03 篇 §5.1）。
 * @retval XM_OOM       工作区分配失败。
 * @retval XM_OVERFLOW  结果缓冲尺寸不足（按 22 篇 §3.1 例外 E1：写入所需行数与列数）。
 * @note **主元语义**：`pivot[j] = k` 表示第 j 步选用第 k 行作主元（与"行交换序列"
 *       语义一致）⇒ 依次对 A 施加行交换 `(j ↔ pivot[j])`（j 从 0 到 k-1）后得到
 *       `P·A = L·U`。
 * @note **误差界口径**：`err.abs` 是 `‖computed − exact‖₂` 的上界（后向误差
 *       `γ_n‖L‖‖U‖` 的 2-范数形式）；`err.rel` 是相对上界。
 * @note **rcond 是估计**：由它导出的前向误差界**不得**当作上界使用；本层不提供
 *       条件数的上界（07 篇 §4.8 的硬纪律）。
 * @see XmLinalg_LuQuery
 */
XmStatus XmLinalg_LuFactor(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                            XmLinalgLuResult* result);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_LU_H */
