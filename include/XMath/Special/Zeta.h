/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Zeta.h
 *  模块:   special（L7 特殊函数） / zeta（Riemann ζ / Dirichlet η / Riemann–Siegel Z）
 *  职责:   ζ / η / Riemann–Siegel Z 的公共契约面（**定义域边界写进 API**）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 定义域边界逐条写进契约**（11 篇 §4.11.5）：`ζ(1)` 是**极点**（值不存
 *      在 ⇒ `XM_DOMAIN`，不返回 ±inf）；`η` 的**级数表示只在 s > 0 有效**，s ≤ 0
 *      走解析延拓（两条路径的误差来源不同，头注释分别写明）；Riemann–Siegel Z
 *      **只在 t > 0 有定义**（t = 0 是极点）。
 *
 *      **R2 全部数值实现归 L7**（D-13）：L1 只提供数论原语（Bernoulli 模算法 /
 *      Dirichlet 字符算术）⇒ 依赖 L1 的入口（Dirichlet L、ζ 的精确闭式值）在 L1
 *      落地前**不提供**（本头不声明它们 ⇒ 调用方编译期即知不可用，而不是运行期
 *      拿到一个"看起来能用"的错值）。
 *
 *      **R3 加速路径的截断不可证**：ζ/η 的 f64 档走 eta 变换 + 加速求和，其截断
 *      余项**不可证** ⇒ 认证级别只能是 XM_CERT_UNVERIFIED（11 篇 §4.17）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、core/status（XmStatus）
 *  导出:   XmSpecial_Zeta、XmSpecial_Eta、XmSpecial_RiemannSiegelZ
 *  不变量: 同一输入两次调用给出逐位相同的结果与误差界
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：ζ 族公共契约）
 *      2026-10-21  rev2  **Riemann–Siegel Z 的精度档撤除"≤ 8 ulp"**：实测
 *                      （MPFR 2048 位参照逐点对账）绝对误差 ≤ 1.1e−14
 *                      （t ∈ [4.5, 42]），误差随 t 增长 ⇒ 本族改为**按 t 分段
 *                      的绝对误差档**，并写明自报界是**最坏情形**上界。
 *============================================================================*/
#ifndef XMATH_SPECIAL_ZETA_H
#define XMATH_SPECIAL_ZETA_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Riemann ζ 函数 ζ(s)。[STABLE]
 * @param[in]  s     自变量（s ≠ 1）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_DOMAIN     s = 1（**极点**，值不存在）
 * @retval XM_NUMERIC    结果非有限
 * @note 路径：s > 0 走 eta 变换 `ζ(s) = η(s)/(1 − 2^{1−s})`；s ≤ 0 走**解析延拓**
 *       （经函数方程 `ζ(s) = 2^s π^{s−1} sin(πs/2) Γ(1−s) ζ(1−s)`）⇒ 两条路径
 *       的误差来源不同：s > 0 路径的截断不可证，s ≤ 0 路径额外含 Γ 的误差。
 * @note 精度档：良态区 ≤ 8 ulp；靠近 s = 1 时按条件数放大。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_Eta
 */
XmStatus XmSpecial_Zeta(double s, double* value, XmErrBound* err);

/**
 * @brief Dirichlet η 函数 η(s) = Σ (−1)^{n−1} n^{−s}。[STABLE]
 * @param[in]  s     自变量
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_NUMERIC    结果非有限
 * @note **路径可区分**：s > 0 返回**级数意义上的 η**；s ≤ 0 返回**解析延拓值**
 *       （η(s) = (1 − 2^{1−s})·ζ(s)，两条路径的误差来源不同）。
 * @note 精度档：良态区 ≤ 8 ulp。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_Zeta
 */
XmStatus XmSpecial_Eta(double s, double* value, XmErrBound* err);

/**
 * @brief Riemann–Siegel Z 函数 Z(t)（**只在 t > 0 有定义**）。[STABLE]
 * @param[in]  t     自变量（**t > 0**；t = 0 是极点）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或入参含 NaN
 * @retval XM_DOMAIN     t ≤ 0
 * @retval XM_NUMERIC    结果非有限
 * @note 路径：函数方程 + Euler–Maclaurin（`Z(t) = Re(e^{iθ(t)}·ζ(1/2+it))`，
 *       `θ(t) = arg Γ(1/4+it/2) − (t/2)·ln π`）；EM 修正项的截断余项**不可证**
 *       ⇒ 认证级别为 XM_CERT_UNVERIFIED；t 靠近零点时按条件数放大。
 * @note 精度档（**按 t 分段；本族不承诺 ULP 档**）：**绝对误差 ≤ 1.1e−14**
 *       （t ∈ [4.5, 42]，与 MPFR 2048 位参照逐点对账的实测值）；误差随 t 增长
 *       （主和相位误差 ~ u·t·Σ n^{−1/2}ln n，t = 40 时最坏情形上界 ~5e−13）
 *       ⇒ **旧文档的"良态区 ≤ 8 ulp"已撤除**（文档承诺不得高于实现）。
 * @note 自报界的口径：`abs` 是**最坏情形**的绝对上界（相位误差按"各项不抵消"
 *       求和 ⇒ 比实测大约 2 个数量级）；`rel` 的条件数**含相位敏感度**
 *       （t·Σ n^{−1/2}ln n / |ζ|）⇒ 两者按 D-22 取 `max(abs, rel·|value|)` 判定。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmSpecial_Zeta
 */
XmStatus XmSpecial_RiemannSiegelZ(double t, double* value, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPECIAL_ZETA_H */
