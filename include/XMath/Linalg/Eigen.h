/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Eigen.h
 *  模块:   linalg（L3 稠密线性代数） / eigen（特征值）
 *  职责:   特征值入口的契约面（本轮全部为未实现桩，绝不冒充实现）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 骨架期不伪成功**：07 篇 §4.5 规定非对称 / 复特征值路径**在范围内**（20 篇
 *      §2.5）但本版不实现 ⇒ 按 00 篇 §2 P1 返回 `XM_NOT_IMPLEMENTED`，**不得**用实
 *      对称路径冒充，也**不得**返回假结果。
 *
 *      **R2 本轮连实对称路径也未实现**：07 篇 §4.5 的"第一版只实现实对称路径"是
 *      07 篇自身的规划，而本轮任务书的范围清单未列入特征值 ⇒ 两条路径**都**留桩。
 *      留桩优于"实现一半"：半成品的对称特征值会把未验证的数值结论交给调用方。
 *      **偏差已登记**（见交付报告的偏差清单）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、linalg/matrix、linalg/opts
 *  导出:   XmLinalgEigenResult、XmLinalg_EigenQuery、XmLinalg_SymEigen、
 *          XmLinalg_NonsymEigen
 *  不变量: 两条特征值入口在实现落地前恒返回 XM_NOT_IMPLEMENTED 且不写出参
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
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
 * @brief 特征值分解结果（契约占位）。[EVOLVING]
 * @note 结构已冻结但**本轮无实现**：入口恒返回 `XM_NOT_IMPLEMENTED`。
 */
typedef struct XmLinalgEigenResult {
    XmMatrixView vectors;   ///< 特征向量矩阵（本轮未实现）
    double* values;         ///< 特征值（本轮未实现）；**调用方拥有**
    int64_t valueCount;     ///< 特征值个数（本轮未实现）
    XmErrBound err;         ///< 特征值的误差界（本轮未实现）
    XmCert cert;            ///< 可判定性（本轮未实现）
} XmLinalgEigenResult;

/**
 * @brief 查询特征值分解所需的工作区与结果尺寸（本轮恒失败）。[EVOLVING]
 * @param[in]  a    输入矩阵视图（只读）
 * @param[out] q    容量查询结果（失败时不写）
 * @return XmStatus **恒返回 `XM_NOT_IMPLEMENTED`**。
 * @note **本入口不接收选项**：本轮恒失败、不做任何计算 ⇒ 选项形参永远不会被消费
 *       （死配置指针形参）⇒ 公共面上把它去掉（骨架期，公共面越小越好）。
 * @see XmLinalg_SymEigen
 */
XmStatus XmLinalg_EigenQuery(const XmMatrixView* a, XmLinalgQuery* q);

/**
 * @brief 实对称矩阵特征值分解（本轮**未实现**）。[EVOLVING]
 * @param[in]  a      输入矩阵视图（只读）；要求方阵
 * @param[in]  work   工作区缓冲；可为 NULL
 * @param[out] result 结果（失败时不写）
 * @return XmStatus **恒返回 `XM_NOT_IMPLEMENTED`**。
 * @note 规划路径：Householder 三对角化 + 隐式移位 QL 迭代（07 篇 §4.5）。
 * @note **本入口不接收选项**：本轮恒失败、不做任何计算 ⇒ 选项形参永远不会被消费
 *       （死配置指针形参）⇒ 公共面上把它去掉（骨架期，公共面越小越好）。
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
 * @note **不得**用实对称路径冒充本入口（07 篇 §4.5、§6 验收锚点 23）。
 * @note **本入口不接收选项**：本轮恒失败、不做任何计算 ⇒ 选项形参永远不会被消费
 *       （死配置指针形参）⇒ 公共面上把它去掉（骨架期，公共面越小越好）。
 * @see XmLinalg_SymEigen
 */
XmStatus XmLinalg_NonsymEigen(const XmMatrixView* a, void* work,
                               XmLinalgEigenResult* result);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_EIGEN_H */
