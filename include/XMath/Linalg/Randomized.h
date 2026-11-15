/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Randomized.h
 *  模块:   linalg（L3 稠密线性代数） / randomized（随机化 SVD）
 *  职责:   随机化 SVD（range finder + 幂迭代）、概率界专有出参与种子复现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 概率界**不**进 `XmErrBound`**：03 篇 §3.1 规定 `XmErrBound` 是
 *      worst-case 上界，而随机化算法给出的是"以概率 1−δ 成立"的界——把概率性
 *      说成上界是撒谎（28 篇 D-05）。故本路径 `err.abs` **恒为 +inf**（"误差界
 *      未知"的诚实出口），`cert` **恒为 `XM_CERT_UNVERIFIED`**，概率界另设
 *      `XmRandomBound`（07 篇 §4.7 的三分路径裁定）。
 *
 *      **R2 bound 与 delta 不可分离**：研究取舍明确"随机化算法必须把误差界与成功率
 *      一起返回，不能只返回值"⇒ `XmRandomBound` 的 `bound` 与 `delta` 必须同时给出，
 *      缺一即违约。
 *
 *      **R3 随机源层内自持、且不对外暴露**：L8（随机数）在 L3 之后，层号即依赖序
 *      ⇒ L3 不得依赖 L8（28 篇 D-15）。本层使用**层内私有的 counter-based 生成器**
 *      （实现细节，不进公共 ABI），仅供可复现抽样；**不得**把它当作通用随机数能力
 *      对外提供。
 *
 *      **R4 ±Inf 入参口径（族级 `@note`；D-124 裁定）**：本族**不因入参含 ±Inf
 *      单独失败**（03 篇 §5.1：多数函数对 ±Inf 入参有定义，直接判 `XM_BAD_PARAM`
 *      会误杀合法的极限用法）——入参校验**只把 NaN 当坏参数**（⇒ `XM_BAD_PARAM`），
 *      **±Inf 一律放行**；**运算结果非有限** ⇒ `XM_NUMERIC`（数值失效，**不是**
 *      参数错）；结果有限 ⇒ 照常返回 `XM_OK`。⇒ 本条是**族级**约定（各入口的
 *      `@retval` 已逐条登记 `XM_NUMERIC`），**不逐入口重复刷屏**。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、linalg/matrix、linalg/opts、linalg/rank、
 *          linalg/status
 *  导出:   XmRandomBound、XmLinalgRandSvdResult、XmLinalg_RandSvdQuery、
 *          XmLinalg_RandSvdFactor
 *  不变量: 成功时 result->prob.delta 落在 [0,1)；result->err.abs 恒为 +inf；
 *          result->cert 恒为 XM_CERT_UNVERIFIED
 *  线程:   reentrant（生成器无全局状态，由种子完全确定）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev  **族级 `@note`：±Inf 入参口径**（D-124 裁定，**只改注释**）：
 *                      本族不因入参含 ±Inf 单独失败（03 篇 §5.1）；运算结果非有限 ⇒
 *                      `XM_NUMERIC`；结果有限 ⇒ 照常返回 `XM_OK`。结构体布局与全部
 *                      入口签名**一字未动**（ABI 零漂移）。
 *      2026-10-21  rev2  过采样数改为单一来源（结构体字段优先）+ 新增秩判定结果字段
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_RANDOMIZED_H
#define XMATH_LINALG_RANDOMIZED_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"
#include "XMath/Linalg/Rank.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 随机化路径的**概率界**专有出参（不与 `XmErrBound` 混用）。[STABLE]
 * @note 语义：概率界数值，含义为"以概率 `1 - delta` 成立"——**不是**上界。
 */
typedef struct XmRandomBound {
    double   bound;       ///< 概率界数值；含义：以概率 1 - delta 成立
    double   delta;       ///< 失败概率上界 δ；>= 0 且 < 1
    uint64_t seed;        ///< 生成 Ω 所用的种子（用于复现）
    uint8_t  reserved[8]; ///< 保留；必须置 0
} XmRandomBound;

/**
 * @brief 随机化 SVD 的结果。[STABLE]
 * @note 分解关系：`A ≈ U · diag(σ) · Vᵀ`，其中 U 为 m×k、V 为 k×n、k = rankGuess。
 * @note `rankResult` 承载**秩判定**结果（07 篇 §4.6）：只有调用方要求判定时才有
 *       意义（未要求时为"未判定"状态：秩 0、阈值 0、`cert = XM_CERT_UNVERIFIED`）。
 *       它的 `err` / `cert` **只针对秩判定**（`cert` ∈ {BOUNDED, INCONCLUSIVE}），
 *       与外层的概率性误差界无关。
 */
typedef struct XmLinalgRandSvdResult {
    XmMatrixView u;          ///< 左奇异向量估计（m×k）
    XmMatrixView v;          ///< 右奇异向量估计（k×n）
    double* singularValues;  ///< 奇异值估计（k 个，降序）；**调用方拥有**
    int64_t singularCount;   ///< 奇异值个数（= k）
    int64_t rankGuess;       ///< 本次请求的秩
    XmRandomBound prob;      ///< **概率界**（与误差界分离）
    XmErrBound err;          ///< **恒为 abs = +inf**（概率界不得塞进误差界）
    XmCert cert;             ///< **恒为 XM_CERT_UNVERIFIED**
    XmLinalgRankResult rankResult; ///< **秩判定**结果（07 篇 §4.6；未要求判定 ⇒ 未判定态）
} XmLinalgRandSvdResult;

/**
 * @brief 查询随机化 SVD 所需的工作区与结果尺寸（两段式第一步）。[STABLE]
 * @param[in]  a          输入矩阵视图（只读）
 * @param[in]  rankGuess  目标秩 k；必须 >= 1 且 <= min(rows, cols)
 * @param[in]  oversample 过采样数 ℓ；< 0 ⇒ 未指定（交由 `opts->oversample`）
 * @param[in]  opts       选项；可为 NULL（等价全默认）
 * @param[out] q          容量查询结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 或 q 为空，视图非法，rankGuess 越界，或 opts 不合规。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @note **过采样数的单一来源**：`opts->oversample`（>= 0）优先，其次本形参
 *       （>= 0），都没指定才取实现默认 ℓ = 10；**两者都指定且不相等 ⇒
 *       `XM_BAD_PARAM`**（互斥或一致，不静默取舍）。
 * @see XmLinalg_RandSvdFactor
 */
XmStatus XmLinalg_RandSvdQuery(const XmMatrixView* a, int64_t rankGuess, int64_t oversample,
                                const XmLinalgOpts* opts, XmLinalgQuery* q);

/**
 * @brief 执行随机化 SVD（range finder + 幂迭代；两段式第二步）。[STABLE]
 * @param[in]  a          输入矩阵视图（只读）
 * @param[in]  rankGuess  目标秩 k；必须 >= 1 且 <= min(rows, cols)
 * @param[in]  oversample 过采样数 ℓ；< 0 ⇒ 未指定（交由 `opts->oversample`）
 * @param[in]  seed       抽样种子；同一 (A, k, ℓ, seed) ⇒ **逐位相同**的结果
 * @param[in]  delta      失败概率上界 δ；落在 [0, 1)
 * @param[in]  opts       选项；可为 NULL（等价全默认）
 * @param[in]  work       工作区缓冲；可为 NULL（实现内部分配并在返回前释放）
 * @param[out] result     结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / result 为空，视图非法，rankGuess 越界，delta 越界，
 *                     过采样数两个入口冲突，或工作区容量不足。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @retval XM_NUMERIC    运算中产生 NaN / ±Inf。
 * @retval XM_CONVERGENCE 内部的奇异值迭代在 `opts->maxIterations` 内未收敛。
 * @retval XM_OOM       工作区分配失败。
 * @retval XM_OVERFLOW  结果缓冲尺寸不足（按 22 篇 §3.1 例外 E1：写入所需行数与列数）。
 * @note **过采样数的单一来源**：`opts->oversample`（>= 0）优先，其次本形参
 *       （>= 0），都没指定才取实现默认 ℓ = 10；**两者都指定且不相等 ⇒
 *       `XM_BAD_PARAM`**（互斥或一致，不静默取舍）。
 * @note **秩判定开关**：`opts->rankDecision != 0` 时，本入口额外按 07 篇 §4.6
 *       给出 A 的秩判定结果（阈值 τ、不可判带 δ、两个候选秩），写入
 *       `result->rankResult`；判定对象是 A 的精确奇异值 ⇒ **零额外代价**。
 * @note **概率界与误差界分离**：`err.abs` 恒为 +inf、`cert` 恒为 `XM_CERT_UNVERIFIED`；
 *       概率界走 `result->prob`（`bound` 与 `delta` 同时给出）。
 * @note 概率界中的常数取自 HMT 形式的**工程选择**，未直接核对论文原文（标 📚）；
 *       其口径是"以概率 >= 1-delta 成立的界"，**不是**最坏情形上界。
 * @see XmLinalg_RandSvdQuery
 */
XmStatus XmLinalg_RandSvdFactor(const XmMatrixView* a, int64_t rankGuess, int64_t oversample,
                                 uint64_t seed, double delta, const XmLinalgOpts* opts, void* work,
                                 XmLinalgRandSvdResult* result);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_RANDOMIZED_H */
