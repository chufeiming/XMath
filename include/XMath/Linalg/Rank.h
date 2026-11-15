/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Rank.h
 *  模块:   linalg（L3 稠密线性代数） / rank（秩判定）
 *  职责:   以奇异值为准的秩判定：阈值 τ、不可判带与两个候选秩
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 秩判定必须以奇异值为准**：rank-revealing QR 的诊断**不可靠**——列主元
 *      排列是列主元排列，不等于严格的奇异值排名（07 篇 §4.6 的陷阱②）。列主元 QR
 *      只作**预筛**。故本层内部走 SVD 路径取奇异值。
 *
 *      **R2 阈值是启发式，不是可判定证明**：τ = max(m,n)·eps·σ₁ 的常数是经验值
 *      ⇒ 判定结果标 `XM_CERT_BOUNDED`（有依据的界），**不是** `XM_CERT_EXACT`。
 *
 *      **R3 不可判带必须给两个候选秩**：若某个 σᵢ 与 τ 的相对距离小于带宽
 *      δ（默认 δ = 10·eps·σ₁），则"秩 = i"与"秩 = i+1"在数值上不可区分 ⇒ 返回
 *      `XM_CERT_INCONCLUSIVE` 并同时给出 `rankLow` / `rankHigh` 两个候选
 *      （07 篇 §4.6；03 篇 §4.1 的标准用法）。
 *
 *      **R4 ±Inf 入参口径（族级 `@note`；D-124 裁定）**：本族**不因入参含 ±Inf
 *      单独失败**（03 篇 §5.1：多数函数对 ±Inf 入参有定义，直接判 `XM_BAD_PARAM`
 *      会误杀合法的极限用法）——入参校验**只把 NaN 当坏参数**（⇒ `XM_BAD_PARAM`），
 *      **±Inf 一律放行**；**运算结果非有限** ⇒ `XM_NUMERIC`（数值失效，**不是**
 *      参数错）；结果有限 ⇒ 照常返回 `XM_OK`。⇒ 本条是**族级**约定（各入口的
 *      `@retval` 已逐条登记 `XM_NUMERIC`），**不逐入口重复刷屏**。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、linalg/matrix、linalg/opts、linalg/status
 *  导出:   XmLinalgRankResult、XmLinalg_RankQuery、XmLinalg_RankFactor
 *  不变量: 成功时 result->rankLow <= result->rank <= result->rankHigh；
 *          result->threshold > 0（除非矩阵全零）；rankHigh - rankLow <= 1
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev  **族级 `@note`：±Inf 入参口径**（D-124 裁定，**只改注释**）：
 *                      本族不因入参含 ±Inf 单独失败（03 篇 §5.1）；运算结果非有限 ⇒
 *                      `XM_NUMERIC`；结果有限 ⇒ 照常返回 `XM_OK`。结构体布局与全部
 *                      入口签名**一字未动**（ABI 零漂移）。
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_RANK_H
#define XMATH_LINALG_RANK_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 秩判定结果。[STABLE]
 * @note `rank` 是本层给出的**主判定**；当 `cert == XM_CERT_INCONCLUSIVE` 时
 *       `rankLow` / `rankHigh` 是两个数值上不可区分的候选秩。
 */
typedef struct XmLinalgRankResult {
    int64_t rank;       ///< 判定出的秩（启发式阈值口径）
    int64_t rankLow;    ///< 不可判时的下界候选秩
    int64_t rankHigh;   ///< 不可判时的上界候选秩
    double threshold;   ///< 奇异值阈值 τ = max(m,n)·eps·σ₁
    double bandWidth;   ///< 不可判带半宽 δ = 10·eps·σ₁
    XmErrBound err;     ///< 秩判定**不产出误差界**（秩不是误差量）⇒ 恒 +inf
    XmCert cert;        ///< XM_CERT_BOUNDED / XM_CERT_INCONCLUSIVE；**不得**为 EXACT
} XmLinalgRankResult;

/**
 * @brief 查询秩判定所需的工作区与结果尺寸（两段式第一步）。[STABLE]
 * @param[in]  a    输入矩阵视图（只读）
 * @param[in]  opts 选项；可为 NULL（等价全默认）
 * @param[out] q    容量查询结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 或 q 为空，视图非法，或 opts 不合规。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @see XmLinalg_RankFactor
 */
XmStatus XmLinalg_RankQuery(const XmMatrixView* a, const XmLinalgOpts* opts, XmLinalgQuery* q);

/**
 * @brief 执行秩判定（两段式第二步）。[STABLE]
 * @param[in]  a      输入矩阵视图（只读）
 * @param[in]  opts   选项；可为 NULL（等价全默认）
 * @param[in]  work   工作区缓冲；可为 NULL（实现内部分配并在返回前释放）
 * @param[out] result 判定结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / result 为空，视图非法，或工作区容量不足。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @retval XM_NUMERIC    运算中产生 NaN / ±Inf。
 * @retval XM_CONVERGENCE 内部的奇异值迭代在 `opts->maxIterations` 内未收敛。
 * @retval XM_OOM       工作区分配失败。
 * @note `err` 恒为 `abs = +inf`（"误差界未知"的诚实出口）：秩是**判定量**不是误差量
 *       （03 篇 §3.4 的硬纪律）。
 * @note `cert` **不会**是 `XM_CERT_EXACT`：阈值 τ 的常数是经验值。
 * @see XmLinalg_RankQuery
 */
XmStatus XmLinalg_RankFactor(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                              XmLinalgRankResult* result);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_RANK_H */
