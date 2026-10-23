/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Eigen.h
 *  模块:   linalg（L3 稠密线性代数） / eigen（特征值）
 *  职责:   特征值入口的契约面（实对称路径已实现；非对称路径诚实地留桩）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 实对称路径已落地，非对称路径仍留桩**：07 篇 §4.5 规定第一版只实现
 *      实对称路径 ⇒ `XmLinalg_SymEigen` 走 Householder 三对角化 + 隐式移位 QL
 *      迭代；而非对称 / 复特征值路径**在范围内**（20 篇 §2.5）但本版不实现 ⇒
 *      `XmLinalg_NonsymEigen` 恒返回 `XM_NOT_IMPLEMENTED`、**不写出参**，
 *      **不得**用实对称路径冒充，也**不得**返回假结果（07 篇 §6 验收锚点 23）。
 *
 *      **R2 结果布局与符号约定写死在头注释里**：特征值**升序**；特征向量矩阵的
 *      **第 j 列 = 第 j 个特征向量**，每列 2-范数归一，且按「首个达到最大绝对值的
 *      分量非负」定符号（07 篇 §4.4）⇒ 同一输入两次调用**逐位相同**（03 篇 §6）。
 *
 *      **R3 误差界的口径与常数来源**：实对称谱问题的经典路径（Householder 三对角化
 *      + 隐式移位 QL 迭代）是**后向稳定**的 ⇒ 特征值扰动 ≤ ‖E‖₂；又实对称矩阵是
 *      正规矩阵 ⇒ Weyl 不等式给出「前向误差 = 后向误差」（**不引入条件数因子**）；
 *      又 ‖E‖₂ ≲ c·n·eps·‖A‖₂ ⇒ 本层取
 *      **err.abs = c·n·eps·‖A‖₂，c = 32、eps = XM_REAL_EPSILON（DBL_EPSILON）**。
 *      `‖A‖₂` 取**计算所得谱半径 max|λ|**（实对称矩阵的谱半径恰为 2-范数）。
 *      ⚠ **口径**：`err.abs` 是**逐特征值**的绝对误差上界（max_i|λ̂ᵢ − λᵢ| ≤ err.abs），
 *      **不是**误差向量的 2-范数上界（后者还要再乘 √n）—— 03 篇 §3.4 要求范数口径
 *      在头注释写明，否则同一个数会被不同调用方按不同范数解读。
 *      `err.rel = 0`：相对界需按 |λ| 逐点给出，单一标量承载不了 ⇒ **不作承诺**。
 *      ⇒ 调用方按 03 篇 §3.1 的组合语义取**有效上界 = max(abs, rel×|value|)**。
 *
 *      **R4 未收敛 ⇒ XM_CONVERGENCE 且不写出参**（D-71 裁定，订正 D-66 第 ⑤ 条）：
 *      QL 迭代预算耗尽时块尚未分开 ⇒ `e[i] ≠ 0` ⇒ 三对角阵的对角元 `d[i]` **不是**
 *      特征值（只有 `e` 全为 0 时 `d` 才是谱）⇒ 那组 `d` 是**未完成的中间量**，
 *      不是"近似特征值" ⇒ 按 03 篇 §5.1.1 必须返回 `XM_CONVERGENCE`（迭代未收敛 /
 *      超限中止）且**一个字段都不写**；**不可**写成 `XM_OK` + `XM_CERT_INCONCLUSIVE`
 *      （后者语义是"调用成功、结果有效、只是判定不充分"，03 篇 §4.2）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、linalg/matrix、linalg/opts
 *  导出:   XmLinalgEigenResult、XmLinalg_EigenQuery、XmLinalg_SymEigen、
 *          XmLinalg_NonsymEigen
 *  不变量: XmLinalg_SymEigen 成功时 values 升序、vectors 第 j 列是第 j 个特征向量
 *          且 2-范数为 1；失败路径不写出参；QL 未完全收敛 ⇒ XM_CONVERGENCE 且不写
 *          出参
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev4  D-71 裁定落地（订正 D-66 第 ⑤ 条）：未完全收敛 ⇒ 入口返回
 *                      XM_CONVERGENCE 且不写出参；本入口不再出现 XM_CERT_INCONCLUSIVE
 *                      （**只改注释**：字段名 / 类型 / 顺序 / 三条签名一律未动 ⇒
 *                      ABI 零漂移）
 *      2026-10-23  rev3  实对称路径的契约面落地（结果布局、符号约定、误差界口径
 *                      与常数来源写死）；非对称路径仍诚实地留桩
 *      2026-10-21  rev2  三条特征值入口去掉未被消费的配置指针形参（公共面变小）
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_EIGEN_H
#define XMATH_LINALG_EIGEN_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 特征值分解结果。[EVOLVING]
 * @note 结构与字段布局**已冻结**（公共 ABI）：本轮只补注释，字段一字未动。
 * @note 成功路径下：`values` 的前 `valueCount` 个元素**升序**排列；`vectors` 的
 *       **第 j 列 = 第 j 个特征向量**（与 `values[j]` 对应），每列 2-范数为 1。
 * @note 失败路径上本结构的全部字段**保持调用方的原值**（22 篇 §3.1）。
 */
typedef struct XmLinalgEigenResult {
    XmMatrixView vectors;   ///< 特征向量矩阵（n×n）；**第 j 列 = 第 j 个特征向量**
    double* values;         ///< 特征值（**升序**）；**调用方拥有**，长度至少 n
    int64_t valueCount;     ///< 特征值个数（= n）
    XmErrBound err;         ///< 特征值的误差上界（口径见文件头 R3）
    XmCert cert;            ///< 可判定性：全收敛 ⇒ BOUNDED；未完全收敛 ⇒ 入口返回
                            ///< XM_CONVERGENCE 且**不写本结构**（本字段保持原值）
} XmLinalgEigenResult;

/**
 * @brief 查询特征值分解所需的工作区与结果尺寸。[EVOLVING]
 * @param[in]  a    输入矩阵视图（只读）；要求方阵
 * @param[out] q    容量查询结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM   q 为空，或 a 不是合法视图，或 a 非方阵。
 * @retval XM_UNSUPPORTED n 超出内置覆盖范围（f64 档 n <= 512，07 篇 §4.9）。
 * @note `q->workspaceWords` = 2·n² + 4·n（double 个数）：工作副本 + 正交阵 +
 *       三对角数组 + Householder 工作区。
 * @note `q->factorRows` = `q->factorCols` = n（特征向量矩阵是 n×n）；
 *       `q->scalarCount` = n（特征值个数）；`q->permLength` = 0（无置换数组）。
 * @note **本入口不接收选项**：本入口只回答容量、不做任何数值计算 ⇒ 选项形参永远
 *       不会被消费（死配置指针形参）⇒ 公共面上把它去掉（骨架期，公共面越小越好）。
 * @see XmLinalg_SymEigen
 */
XmStatus XmLinalg_EigenQuery(const XmMatrixView* a, XmLinalgQuery* q);

/**
 * @brief 实对称矩阵特征值分解（Householder 三对角化 + 隐式移位 QL 迭代）。[EVOLVING]
 * @param[in]  a      输入矩阵视图（只读）；要求方阵且**实对称**
 * @param[in]  work   工作区缓冲；至少容纳 `XmLinalg_EigenQuery` 报告的
 *                    `workspaceWords` 个 double；可为 NULL（此时由实现内部分配）
 * @param[out] result 结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          分解成功；`result` 的全部字段已写。
 * @retval XM_BAD_PARAM   result / `vectors.data` / `values` 为空，或 a 不是合法
 *                         视图，或 a 非方阵，或输入与输出视图别名。
 * @retval XM_DOMAIN      a 不是实对称（对称性容差见下）。
 * @retval XM_OVERFLOW    `result->vectors` 的尺寸不足 n×n；已写出所需行列数。
 * @retval XM_UNSUPPORTED n 超出内置覆盖范围（f64 档 n <= 512）。
 * @retval XM_OOM         工作区分配失败。
 * @retval XM_NUMERIC     运算中产生 NaN / ±Inf（03 篇 §5.1）。
 * @retval XM_CONVERGENCE QL 迭代在步数预算内**未完全收敛**（03 篇 §5.1.1：
 *                        迭代未收敛 / 超限中止）；**不写出参**。
 * @note **结果布局**：`values` **升序**；`vectors` 的**第 j 列 = 第 j 个特征向量**
 *       （与 `values[j]` 对应），每列 2-范数为 1。
 * @note **符号约定**：每个特征向量按「首个达到最大绝对值的分量非负」定符号
 *       （07 篇 §4.4）⇒ 同一输入两次调用**逐位相同**（03 篇 §6）。
 * @note **误差界**：`err.abs = c·n·eps·‖A‖₂`（c = 32、eps = XM_REAL_EPSILON、
 *       ‖A‖₂ = 计算所得谱半径 max|λ|）；`err.rel = 0`（不承诺相对界）。
 *       调用方按 03 篇 §3.1 取**有效上界 = max(abs, rel×|value|)**。
 * @note **可判定性**：全部特征值收敛 ⇒ `cert = XM_CERT_BOUNDED`；QL 迭代**未完全
 *       收敛** ⇒ 入口返回 `XM_CONVERGENCE` 且**不交出任何结果**（03 篇 §5.1.1：
 *       迭代类 API 在预算耗尽时必须返回 `XM_CONVERGENCE`，否则调用方无从察觉它其实
 *       没收敛）—— 块未分开时 `e[i] ≠ 0`，三对角阵的对角元尚**不是**特征值 ⇒ 那组
 *       中间量不是"近似特征值"，因此本入口**不出现** `XM_CERT_INCONCLUSIVE`
 *       （后者语义是"调用成功、结果有效、只是判定不充分"，03 篇 §4.2）。
 * @note **对称性容差**：|A_ij − A_ji| <= 100·eps·max|A_ij|（容差来源：Cholesky
 *       后向稳定界 γ_n 的保守取用，n 的上界取 100）⇒ 超差判 `XM_DOMAIN`。
 * @see XmLinalg_EigenQuery
 * @see XmLinalg_NonsymEigen
 */
XmStatus XmLinalg_SymEigen(const XmMatrixView* a, void* work,
                            XmLinalgEigenResult* result);

/**
 * @brief 非对称 / 复特征值分解（在范围内但本版不实现）。[EVOLVING]
 * @param[in]  a      输入矩阵视图（只读）
 * @param[in]  work   工作区缓冲；可为 NULL
 * @param[out] result 结果（失败时不写）
 * @return XmStatus **恒返回 `XM_NOT_IMPLEMENTED`**。
 * @note **不得**用实对称路径冒充本入口（07 篇 §4.5、§6 验收锚点 23）：复特征值
 *       需要复数值的布局变更，属下一波裁决 ⇒ 本版诚实地留桩。
 * @note 本入口**不接收选项**：恒失败、不做任何计算 ⇒ 选项形参永远不会被消费
 *       （死配置指针形参）⇒ 公共面上把它去掉（骨架期，公共面越小越好）。
 * @see XmLinalg_SymEigen
 */
XmStatus XmLinalg_NonsymEigen(const XmMatrixView* a, void* work,
                               XmLinalgEigenResult* result);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_EIGEN_H */
