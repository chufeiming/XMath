/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Ordering.h
 *  模块:   sparse（L4 稀疏与图） / ordering（填充重排）
 *  职责:   RCM 带宽最小化重排的契约、显式请求纪律与可诊断量
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 重排必须由调用方显式请求**：opts 为 NULL ⇒ XM_BAD_PARAM（**不是**
 *      "不重排"）；`XM_ORDER_NONE` 才是显式的"不重排"，给出恒等置换。理由是
 *      08 篇 §4.4 前提 2：库里若默认重排，调用方就无法固定输入 ⇒ 位级可复现
 *      承诺（03 篇 §6）失效。**默认不重排**这条纪律由"未显式请求 ⇒ 恒等"
 *      落实，而不是靠"没传就当不重排"的隐式约定。
 *
 *      **R2 置换数组是唯一的整数数组 ⇒ 可承诺逐位可复现**：给定 `(A, ordering)`，
 *      RCM 的层内遍历、起点候选选择与并列打破规则全部固定 ⇒ 同输入两次重排
 *      返回的 `perm` **逐项相等**（08 篇 §6 锚点 11）。重排**不改变任何元素值**
 *      （锚点 10），只改变后续运算的顺序（D-06）。
 *
 *      **R3 两种目的必须分清**：RCM 的目标是**最小化带宽**（不是减少填充），
 *      AMD 的目标是**最小化填充**（不是最小化带宽），ND 的目标是**最小化树深 /
 *      树宽**。本批只实现 RCM；`fillEstimate` 对 RCM **恒为 0**——这不是"忘了填"，
 *      而是"RCM 不估计填充"（08 篇 §4.2 的明文要求）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、sparse/formats
 *  导出:   XmOrdering、XmOrderingOpts、XmOrderingResult、XmSparse_Order、
 *          XmSparse_Bandwidth
 *  不变量: ① `perm` 与 `iperm` 互为逆置换（`iperm[perm[k]] == k`）；②
 *          `XM_ORDER_NONE` ⇒ 恒等置换且 `bandwidth` 等于原编号下的带宽；
 *          ③ RCM 的 `fillEstimate` 恒为 0；④ 同输入两次调用结果逐项相同
 *  线程:   immutable（纯函数；置换缓冲由调用方提供）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 填充重排）
 *      2026-10-22  rev2  头注释补"**只接受方阵**"（RCM 作用于对称结构
 *                        A + Aᵀ ⇒ 行数 = 列数；非方阵判 XM_BAD_PARAM，落在
 *                        本入口已有的"a 非法"档 ⇒ **不新增错误码**）
 *============================================================================*/
#ifndef XMATH_SPARSE_ORDERING_H
#define XMATH_SPARSE_ORDERING_H

#include "XMath/Core/Status.h"
#include "XMath/Sparse/Formats.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 重排方法（属 ABI；枚举值只增不改）
typedef enum XmOrdering {
    XM_ORDER_NONE = 0, ///< 不重排（显式的"保持原编号"）
    XM_ORDER_RCM  = 1, ///< Reverse Cuthill–McKee：目标 = 最小化**带宽**
    XM_ORDER_AMD  = 2, ///< 近似最小度：目标 = 最小化**填充**（**本批未实现**）
    XM_ORDER_ND   = 3  ///< 嵌套剖分：目标 = 最小化**树深 / 树宽**（**本批未实现**）
} XmOrdering;

/// 重排选项（版本化；调用方必须填 `structSize`）
typedef struct XmOrderingOpts {
    uint32_t   structSize; ///< 调用方必须填 sizeof(XmOrderingOpts)
    XmOrdering ordering;   ///< **必须显式给出**（含 XM_ORDER_NONE）；缺省即非法
    uint8_t    reserved[8];///< 保留；必须置 0
} XmOrderingOpts;

/// 重排结果（**可诊断量**：带宽与填充估计让调用方判断"这次重排值不值"）
typedef struct XmOrderingResult {
    uint32_t       structSize;   ///< 调用方必须填 sizeof(XmOrderingResult)
    XmOrdering     ordering;     ///< 实际使用的排序法
    const int64_t* perm;         ///< 新序 → 原序 的置换；长度 n；**调用方拥有**
    const int64_t* iperm;        ///< 原序 → 新序 的逆置换；长度 n；**调用方拥有**
    int64_t        bandwidth;     ///< 重排后的半带宽上界（max |新行号 − 新列号|）
    int64_t        fillEstimate; ///< 估计的 L 因子非零元个数；**RCM 恒为 0**
    uint8_t        reserved[8];   ///< 保留；必须置 0
} XmOrderingResult;

/**
 * @brief 按显式请求重排稀疏矩阵（不改变任何元素值）。[STABLE]
 * @param[in]  a      待重排矩阵（只读；须通过 `XmSparse_ValidateMatrix`）。
 * @param[in]  opts   重排选项（**必填**；`ordering` 必须显式给出）。
 * @param[out] perm   新序 → 原序 的置换缓冲（调用方提供，长度 >= a->rows）。
 * @param[out] iperm  原序 → 新序 的逆置换缓冲（调用方提供，长度 >= a->rows）。
 * @param[out] result 重排结果（可诊断量与置换指针）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a/opts/perm/iperm/result 为空、`opts->structSize` 不匹配、
 *                    置换缓冲长度不足，或 a 非法。
 * @retval XM_UNSUPPORTED 请求了本批未实现的重排法（AMD / ND）。
 * @retval XM_OOM       内部临时分配失败。
 * @note **只接受方阵**（`rows == cols`）：RCM 作用于矩阵的**对称结构**
 *       （A + Aᵀ 的模式 ⇒ 要求行数 = 列数），且带宽按 |新行号 − 新列号| 计算
 *       ⇒ 行号与列号必须落在**同一个顶点集**上 ⇒ 非方阵判 `XM_BAD_PARAM`
 *       （归入本入口已有的"a 非法"档，**不新增错误码**）。
 * @note **重排必须显式请求**（08 篇 §4.4 前提 2）：opts 为 NULL 一律判坏参数；
 *       `XM_ORDER_NONE` 是显式的"不重排"，给出**恒等置换**。
 * @note **重排不改变元素值**（08 篇 §6 锚点 10）：非零元多重集完全相同；
 *       改变的只是**后续运算的顺序** ⇒ 求解结果的末位可能不同（D-06）。
 * @note **同输入两次调用返回的 `perm` 逐项相等**（08 篇 §6 锚点 11）：RCM 的
 *       起点候选、层内排序与并列打破规则全部固定。
 * @note RCM 作用于矩阵的**对称结构**（A + Aᵀ 的模式），与数值无关 ⇒ 结果
 *       只依赖结构。
 * @see XmSparse_Bandwidth()
 */
XmStatus XmSparse_Order(const XmSparseMatrix* a, const XmOrderingOpts* opts, int64_t* perm,
                         int64_t* iperm, XmOrderingResult* result);

/**
 * @brief 计算矩阵在给定置换下的半带宽。[STABLE]
 * @param[in]  a         矩阵（只读；须通过 `XmSparse_ValidateMatrix`）。
 * @param[in]  perm      新序 → 原序 的置换；**可为 NULL**（表示原编号）。
 * @param[out] bandwidth 半带宽上界（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 或 bandwidth 为空，或 a 非法。
 * @retval XM_UNSUPPORTED 矩阵存储格式非 CSR / CSC（本版不支持该格式）。
 * @retval XM_OOM       内存不足：竞技场（arena）分配失败。
 * @note 半带宽 = max over 非零元 (i, j) of |新行号(i) − 新列号(j)|；
 *       空矩阵（nnz == 0）的带宽为 0。
 * @note **只接受方阵**（`rows == cols`）：行号与列号必须落在同一个顶点集上
 *       ⇒ 非方阵判 `XM_BAD_PARAM`（归入本入口已有的"a 非法"档，**不新增错误码**）。
 * @note 这是**独立于重排算法**的度量：调用方可用它核对任何置换给出的带宽。
 * @see XmSparse_Order()
 */
XmStatus XmSparse_Bandwidth(const XmSparseMatrix* a, const int64_t* perm, int64_t* bandwidth);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPARSE_ORDERING_H */
