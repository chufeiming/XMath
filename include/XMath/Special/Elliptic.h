/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Elliptic.h
 *  模块:   special（L7 特殊函数） / elliptic（椭圆积分与 Carlson 对称形式）
 *  职责:   K / E / Π 与 Carlson RF / RD / RJ 的公共契约面
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 参数制 m，不是模数 k**：K/E/Π 用参数制 m（m = k²），与 Carlson 对称
 *      形式同制 ⇒ 转换无歧义、少一个易错点（11 篇 §2.4）。
 *
 *      **R2 三者共享同一个"降维 + 抽取平方根"迭代内核**（11 篇 §4.8）：K/E 走
 *      AGM（算术-几何平均），Π 与 Carlson 走对称形式的迭代 ⇒ 同一件事只写一遍。
 *
 *      **R3 m = 1 是发散点**：K(1) = +∞ ⇒ `XM_DOMAIN`（值不存在，不返回 +inf
 *      冒充结果，03 篇 §5.1）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、core/status（XmStatus）
 *  导出:   XmSpecial_EllipticK、XmSpecial_EllipticE、XmSpecial_EllipticPi、
 *          XmSpecial_CarlsonRF、XmSpecial_CarlsonRD、XmSpecial_CarlsonRJ
 *  不变量: 同一输入两次调用给出逐位相同的结果与误差界
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：椭圆积分族公共契约）
 *      2026-10-21  rev2  **Carlson 三入口的定义域放宽**：x、y、z 由"严格为正"改为
 *                      "**非负，且至多一个为 0**"（定义式 RF = (1/2)∫_0^∞
 *                      dt/√((t+x)(t+y)(t+z)) 在一个参数为 0 时**收敛**，被积函数
 *                      ~t^{−3/2}）⇒ "K(m) = RF(0, 1−m, 1)"这条 AGM↔Carlson 互校
 *                      （11 篇 §6 锚点 11）才能成立；两个及以上为 0 时 θ 形被积函数
 *                      在 π/2 处有 1/cos² 奇性 ⇒ 仍判 XM_DOMAIN。**RJ 的 p 仍要求
 *                      > 0**（本轮未放宽）。
 *============================================================================*/
#ifndef XMATH_SPECIAL_ELLIPTIC_H
#define XMATH_SPECIAL_ELLIPTIC_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 完全椭圆积分第一类 K(m)（**参数制** m = k²）。[STABLE]
 * @param[in]  m     参数（0 ≤ m < 1）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_DOMAIN     m ≥ 1（m = 1 时 K 发散）
 * @retval XM_NUMERIC    结果非有限
 * @note 算法：AGM 迭代（算术-几何平均），与 Carlson RF 路径在 m ∈ (0,1) 上相对
 *       差 ≤ 1e-13（11 篇 §6 锚点 11 的两路径一致性断言）。
 * @note 精度档：良态区 ≤ 8 ulp。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_EllipticE, XmSpecial_CarlsonRF
 */
XmStatus XmSpecial_EllipticK(double m, double* value, XmErrBound* err);

/**
 * @brief 完全椭圆积分第二类 E(m)（**参数制** m = k²）。[STABLE]
 * @param[in]  m     参数（0 ≤ m ≤ 1）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_DOMAIN     m > 1
 * @retval XM_NUMERIC    结果非有限
 * @note 精度档：良态区 ≤ 8 ulp。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_EllipticK
 */
XmStatus XmSpecial_EllipticE(double m, double* value, XmErrBound* err);

/**
 * @brief 完全椭圆积分第三类 Π(n, m)（**参数制** m = k²）。[STABLE]
 * @param[in]  n     特征参数（n = 0 时退化为 K(m)；n ≥ 1 时发散）
 * @param[in]  m     参数（0 ≤ m < 1）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_DOMAIN     m ≥ 1，或 n ≥ 1
 * @retval XM_NUMERIC    结果非有限
 * @note 精度档：良态区 ≤ 8 ulp。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_EllipticK, XmSpecial_CarlsonRJ
 */
XmStatus XmSpecial_EllipticPi(double n, double m, double* value, XmErrBound* err);

/**
 * @brief Carlson 对称形式 RF(x, y, z)。[STABLE]
 * @param[in]  x     第一个参数（**≥ 0**；至多一个参数可为 0）
 * @param[in]  y     第二个参数（**≥ 0**；至多一个参数可为 0）
 * @param[in]  z     第三个参数（**≥ 0**；至多一个参数可为 0）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_DOMAIN     x、y、z 任一 < 0，或其中**两个及以上**为 0
 * @retval XM_NUMERIC    结果非有限
 * @note 定义：RF = (1/2)∫_0^∞ dt / √((t+x)(t+y)(t+z))。
 * @note 精度档：良态区 ≤ 8 ulp。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_CarlsonRD, XmSpecial_CarlsonRJ, XmSpecial_EllipticK
 */
XmStatus XmSpecial_CarlsonRF(double x, double y, double z, double* value, XmErrBound* err);

/**
 * @brief Carlson 对称形式 RD(x, y, z)。[STABLE]
 * @param[in]  x     第一个参数（**≥ 0**；至多一个参数可为 0）
 * @param[in]  y     第二个参数（**≥ 0**；至多一个参数可为 0）
 * @param[in]  z     第三个参数（**≥ 0**；至多一个参数可为 0）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_DOMAIN     x、y、z 任一 < 0，或其中**两个及以上**为 0
 * @retval XM_NUMERIC    结果非有限
 * @note 定义：RD = (3/2)∫_0^∞ dt / ((t+z)^{3/2}·√((t+x)(t+y)))。
 * @note 精度档：良态区 ≤ 8 ulp。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_CarlsonRF, XmSpecial_CarlsonRJ
 */
XmStatus XmSpecial_CarlsonRD(double x, double y, double z, double* value, XmErrBound* err);

/**
 * @brief Carlson 对称形式 RJ(x, y, z, p)。[STABLE]
 * @param[in]  x     第一个参数（**≥ 0**；至多一个参数可为 0）
 * @param[in]  y     第二个参数（**≥ 0**；至多一个参数可为 0）
 * @param[in]  z     第三个参数（**≥ 0**；至多一个参数可为 0）
 * @param[in]  p     第四个参数（> 0）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_DOMAIN     x、y、z 任一 < 0、其中两个及以上为 0，或 p ≤ 0
 * @retval XM_NUMERIC    结果非有限
 * @note 定义：RJ = (3/2)∫_0^∞ dt / ((t+p)·√((t+x)(t+y)(t+z)))。
 * @note 精度档：良态区 ≤ 8 ulp（病态区按条件数放大）。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_CarlsonRF, XmSpecial_CarlsonRD
 */
XmStatus XmSpecial_CarlsonRJ(double x, double y, double z, double p, double* value, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPECIAL_ELLIPTIC_H */
