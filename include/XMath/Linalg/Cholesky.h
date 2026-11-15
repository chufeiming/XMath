/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Cholesky.h
 *  模块:   linalg（L3 稠密线性代数） / chol（Cholesky 三形态）
 *  职责:   LLT / LDLT / Bunch–Kaufman 对称不定分解的入口、结果与失败语义
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 三形态的适用边界必须可区分**：LLT 适用于对称正定（正定性检验失败 ⇒
 *      `XM_DOMAIN`）；LDLT 适用于半正定或需避免开方（D 出现非正 ⇒ 同 `XM_DOMAIN`）；
 *      Bunch–Kaufman 适用于**对称不定**（1×1 与 2×2 块枢轴）。**对称不定矩阵不能走
 *      LLT 路径并把失败伪装成"矩阵奇异"**——失败原因必须可区分（07 篇 §4.3）。
 *      ⇒ **失败码分工钉死（D-125 裁定）**：`XM_DOMAIN` 判「**输入不在本形态的
 *      定义域内**」——LLT / LDLT 路径的**非正定**（含 LDLT 的 D 出现非正）与
 *      **对称性校验超差**；`XM_SINGULAR` 判「**矩阵精确奇异（det = 0）**」——
 *      **只** Bunch–Kaufman 路径可能如此（1×1 枢轴恰为 0 且无 2×2 块枢轴可兜）
 *      ⇒ ⇒ 同一奇异矩阵走 `CholLlt` 得 `XM_DOMAIN`、走 `CholBunchKaufman` 得
 *      `XM_SINGULAR`，**两个码可区分**（07 篇 §5、§6 锚点 54）。
 *
 *      **R2 对称性校验的容差有出处**：本层用
 *      `|A_ij − A_ji| <= 100·eps·max_ij|A_ij|` 判对称性（容差来源：Cholesky 后向
 *      稳定界 γ_n 的保守取用，n 上界取 100）。超差 ⇒ `XM_DOMAIN`（**不是**
 *      `XM_BAD_PARAM`：输入是合法数值，但不是本层可处理的输入域）。
 *
 *      **R3 2×2 块枢轴的可见性**：结果结构给出 `twoByTwoBlocks` 计数，调用方据此
 *      判定"本分解确实走了块枢轴路径"（07 篇 §6 验收锚点 7 的断言对象）。
 *
 *      **R4 ±Inf 入参口径（族级 `@note`；D-124 裁定）**：本族**不因入参含 ±Inf
 *      单独失败**（03 篇 §5.1：多数函数对 ±Inf 入参有定义，直接判 `XM_BAD_PARAM`
 *      会误杀合法的极限用法）——入参校验**只把 NaN 当坏参数**（⇒ `XM_BAD_PARAM`），
 *      **±Inf 一律放行**；**运算结果非有限** ⇒ `XM_NUMERIC`（数值失效，**不是**
 *      参数错）；结果有限 ⇒ 照常返回 `XM_OK`。⇒ 本条是**族级**约定（各入口的
 *      `@retval` 已逐条登记 `XM_NUMERIC`），**不逐入口重复刷屏**。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、linalg/matrix、linalg/opts、linalg/status
 *  导出:   XmLinalgCholResult、XmLinalg_CholQuery、XmLinalg_CholLlt、
 *          XmLinalg_CholLdl、XmLinalg_CholBunchKaufman
 *  不变量: 成功时 result->l 为 n×n 单位下三角（L 的对角线为 1，本层**不写** 1）；
 *          LDLT/BK 路径 result->d 为 n×n（D 为对角 / 块对角）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev2  ★ **D-125 裁定落地（只改注释，ABI 零漂移）**：①
 *                      `XmLinalg_CholBunchKaufman` 的 `@retval XM_SINGULAR` 措辞
 *                      对齐为「1×1 枢轴恰为 0 且无 2×2 块枢轴可兜 ⇒ 该矩阵精确奇异
 *                      （det = 0）」；② 文件头 R1 段补**三形态的失败码分工**
 *                      （`XM_DOMAIN` = 不在定义域内；`XM_SINGULAR` = 精确奇异）；
 *                      ③ 族级 `@note` 补 ±Inf 入参口径（D-124 裁定）。
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_CHOLESKY_H
#define XMATH_LINALG_CHOLESKY_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Cholesky 分解结果（L / D 与块枢轴统计）。[STABLE]
 * @note 因子布局**按形态而异**（调用方必须按所用形态解读）：
 *       - **LLT**：`A = L·Lᵀ`，`l` 为 n×n 下三角，**对角线存实际的 `sqrt(枢轴)`**
 *         （不是 1）；`d` 为空视图（可不提供缓冲）。
 *       - **LDLT / Bunch–Kaufman**：`A = L·D·Lᵀ`，`l` 为 n×n **单位**下三角
 *         （对角线约定为 1，存储中不写），`d` 为 n×n 的 D 因子。
 * @note Bunch–Kaufman 的 D 含 2×2 块时，第 k 个 2×2 块占 `d[k][k]`、`d[k][k+1]`、
 *       `d[k+1][k]`、`d[k+1][k+1]`（其余位置为 0）。
 */
typedef struct XmLinalgCholResult {
    XmMatrixView l;            ///< 单位下三角因子（n×n）
    XmMatrixView d;            ///< D 因子（n×n）；LLT 路径为空视图
    int64_t blockCount;        ///< 枢轴块总数（1×1 与 2×2 合计）
    int64_t twoByTwoBlocks;    ///< 2×2 块枢轴的个数（> 0 ⇒ 确实走了块枢轴路径）
    XmErrBound err;            ///< 分解结果的**相对 2-范数**后向误差界（E1 舍入）
    XmCert cert;               ///< 可判定性：成功路径为 XM_CERT_BOUNDED
} XmLinalgCholResult;

/**
 * @brief 查询 Cholesky 分解所需的工作区与结果尺寸（两段式第一步）。[STABLE]
 * @param[in]  a    输入矩阵视图（只读）；要求方阵
 * @param[in]  opts 选项；可为 NULL（等价全默认）
 * @param[out] q    容量查询结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 或 q 为空，视图非法，非方阵，或 opts 不合规。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @see XmLinalg_CholLlt
 */
XmStatus XmLinalg_CholQuery(const XmMatrixView* a, const XmLinalgOpts* opts, XmLinalgQuery* q);

/**
 * @brief 对称正定矩阵的 LLT 分解（A = L·Lᵀ）。[STABLE]
 * @param[in]  a      输入矩阵视图（只读）；要求方阵
 * @param[in]  opts   选项；可为 NULL（等价全默认）
 * @param[in]  work   工作区缓冲；可为 NULL（实现内部分配并在返回前释放）
 * @param[out] result 分解结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / result 为空，视图非法，非方阵，或工作区容量不足。
 * @retval XM_DOMAIN     矩阵非对称（超出对称性容差），或非正定。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @retval XM_NUMERIC    运算中产生 NaN / ±Inf。
 * @retval XM_OOM       工作区分配失败。
 * @retval XM_OVERFLOW  结果缓冲尺寸不足（按 22 篇 §3.1 例外 E1：写入所需行数与列数）。
 * @note **正定性检验失败判 `XM_DOMAIN` 而非 `XM_BAD_PARAM`**：前者是"输入不在本
 *       函数的定义域内"，后者是"调用方传错了参数"（07 篇 §4.3、§5）。
 * @see XmLinalg_CholBunchKaufman
 */
XmStatus XmLinalg_CholLlt(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                           XmLinalgCholResult* result);

/**
 * @brief 对称矩阵的 LDLT 分解（A = L·D·Lᵀ）。[STABLE]
 * @param[in]  a      输入矩阵视图（只读）；要求方阵
 * @param[in]  opts   选项；可为 NULL（等价全默认）
 * @param[in]  work   工作区缓冲；可为 NULL（实现内部分配并在返回前释放）
 * @param[out] result 分解结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / result 为空，视图非法，非方阵，或工作区容量不足。
 * @retval XM_DOMAIN     矩阵非对称，或 D 出现非正元素。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @retval XM_NUMERIC    运算中产生 NaN / ±Inf。
 * @retval XM_OOM       工作区分配失败。
 * @retval XM_OVERFLOW  结果缓冲尺寸不足（按 22 篇 §3.1 例外 E1：写入所需行数与列数）。
 * @see XmLinalg_CholLlt
 */
XmStatus XmLinalg_CholLdl(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                           XmLinalgCholResult* result);

/**
 * @brief 对称不定矩阵的 Bunch–Kaufman 分解（A = L·D·Lᵀ，D 含 1×1 与 2×2 块）。[STABLE]
 * @param[in]  a      输入矩阵视图（只读）；要求方阵
 * @param[in]  opts   选项；可为 NULL（等价全默认）
 * @param[in]  work   工作区缓冲；可为 NULL（实现内部分配并在返回前释放）
 * @param[out] result 分解结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / result 为空，视图非法，非方阵，或工作区容量不足。
 * @retval XM_DOMAIN     矩阵非对称（超出对称性容差）。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @retval XM_NUMERIC    运算中产生 NaN / ±Inf。
 * @retval XM_SINGULAR  1×1 枢轴恰为 0 且无 2×2 块枢轴可兜 ⇒ 该矩阵精确奇异（det = 0）。
 * @retval XM_OOM       工作区分配失败。
 * @retval XM_OVERFLOW  结果缓冲尺寸不足（按 22 篇 §3.1 例外 E1：写入所需行数与列数）。
 * @note 结果的 `twoByTwoBlocks` 给出 2×2 块枢轴的个数（块枢轴路径的可见标志）。
 * @note **D 的 2×2 块存放在对角线上**：第 k 个 2×2 块占 `d[k][k]`、`d[k][k+1]`、
 *       `d[k+1][k]`、`d[k+1][k+1]`。
 * @see XmLinalg_CholLlt
 */
XmStatus XmLinalg_CholBunchKaufman(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                                   XmLinalgCholResult* result);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_CHOLESKY_H */
