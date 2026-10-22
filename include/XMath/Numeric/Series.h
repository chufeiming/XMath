/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Series.h
 *  模块:   numeric（L6 数值方法） / series（级数加速）
 *  职责:   Wynn ε（Shanks）外推与 Euler–Maclaurin 尾项加速；外推残差与误差界
 *          的分离
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 外推的结果不是上界**：Shanks / Euler–Maclaurin 的余项都依赖解析性
 *      假设，**不可认证** ⇒ `err` 只含 E1 舍入部分，外推残差（Shanks）或余项
 *      量级（Euler–Maclaurin）走 `errEstimateAbs`，`cert` 恒为
 *      `XM_CERT_UNVERIFIED`（10 篇 §4.8 / §4.9）。
 *
 *      **R2 外推必须回代检验**：病态输入上 ε 算法可能不稳定 ⇒ 外推值必须与
 *      未外推的子区间和比对，不通过则退回未外推值并放大 `errEstimateAbs`
 *      （10 篇 §4.1 第 4 条、§4.8 的风险列）。
 *
 *      **R3 Euler–Maclaurin 在数学上需要「尾积分」与「端点导数」，只有级数项
 *      回调是不够的**：尾项公式
 *      `T_N = ∫_N^∞ f + f(N)/2 − Σ_j B_{2j}/(2j)!·f^{(2j−1)}(N)`
 *      需要被积函数的积分与奇阶导数。故上下文结构除项回调外，另给**导数**与
 *      **积分**两个可选回调；缺任一者 ⇒ `XM_UNSUPPORTED`（不做「用数值差分
 *      凑导数」的降级——那会把 1e-12 的目标变成 1e-8，且没人会发现）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、numeric/chebyshev（取三个上界宏）
 *  导出:   XmNumericSeriesFn、XmNumericSeriesDerivFn、XmNumericSeriesIntFn、
 *          XmNumericSeriesCtx、XmSeriesResult、XmNumeric_SeriesWynn、
 *          XmNumeric_SeriesEulerMaclaurin
 *  不变量: 成功时 result->err.abs 恒为有限非负值；result->cert 恒为
 *          XM_CERT_UNVERIFIED；失败时 result 不被改写
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O606：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：文档化 Wynn 的项数上限
 *                             65 536（越界在分配之前判红 ⇒ 分配失败被限制在
 *                             有界的小额申请上，25 篇 §3）
 *      2026-10-23  rev3  W18（负责人裁定二 / 三）：规范性说明中的裸数字改写为
 *                             公共宏名（XM_NUMERIC_MAX_SEGMENTS，定义在
 *                             numeric/chebyshev）；并按裁定二订正 rev2 条目「分配失败
 *                             不可达」的措辞（① **不承诺**字面返回 `XM_OOM`）
 *============================================================================*/
#ifndef XMATH_NUMERIC_SERIES_H
#define XMATH_NUMERIC_SERIES_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Chebyshev.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 级数项回调。[STABLE]
 * @param[in]  k        项序号（从 0 起）。
 * @param[out] term     该项的值；失败时不写。
 * @param[in]  userData 调用方上下文（原样回传）。
 * @return XmStatus 成功返回 XM_OK。
 */
typedef XmStatus (*XmNumericSeriesFn)(int64_t k, void* userData, double* term);

/**
 * @brief 被积/被级数的导数回调（Euler–Maclaurin 修正项用）。[STABLE]
 * @param[in]  x        求导点。
 * @param[in]  order    导数阶数（≥ 0）。
 * @param[out] value    导数值；失败时不写。
 * @param[in]  userData 调用方上下文（原样回传）。
 * @return XmStatus 成功返回 XM_OK。
 * @note Euler–Maclaurin 路径会请求到 **2p+1 阶**（余项指示需要）⇒ 回调须
 *       支持该阶；返回非 `XM_OK` 时库**原样传播**该状态码。
 */
typedef XmStatus (*XmNumericSeriesDerivFn)(double x, int32_t order, void* userData, double* value);

/**
 * @brief 被积函数的定积分回调（Euler–Maclaurin 尾项用）。[STABLE]
 * @param[in]  a        积分下限。
 * @param[in]  b        积分上限（约定 b > a）。
 * @param[out] value    积分值；失败时不写。
 * @param[in]  userData 调用方上下文（原样回传）。
 * @return XmStatus 成功返回 XM_OK。
 * @note 尾项路径传入 **b = +Inf**，语义是 `∫_a^∞ f`（尾积分）⇒ 回调须支持
 *       无穷上限（或自行按调用方约定折算成有限上限）。
 */
typedef XmStatus (*XmNumericSeriesIntFn)(double a, double b, void* userData, double* value);

/**
 * @brief 级数求值上下文（版本化结构；调用方必须填 `structSize`）。[STABLE]
 * @note `deriv` 与 `integral` 只被 Euler–Maclaurin 路径需要；Wynn 路径不需要。
 */
typedef struct XmNumericSeriesCtx {
    uint32_t               structSize; ///< 调用方必须填 sizeof(XmNumericSeriesCtx)
    XmNumericSeriesFn      term;       ///< 级数项回调；不可为 NULL
    XmNumericSeriesDerivFn deriv;      ///< 导数回调；可为 NULL（⇒ EM 不可用）
    XmNumericSeriesIntFn   integral;   ///< 积分回调；可为 NULL（⇒ EM 不可用）
    void*                  userData;   ///< 回调上下文（原样回传）
} XmNumericSeriesCtx;

/**
 * @brief 级数加速结果（版本化结构；调用方必须填 `structSize`）。[STABLE]
 */
typedef struct XmSeriesResult {
    uint32_t   structSize;    ///< 调用方必须填 sizeof(XmSeriesResult)
    double     value;         ///< 加速后的和；失败时不写
    XmErrBound err;           ///< 误差**上界**：只含 E1 舍入部分；失败时不写
    double     errEstimateAbs;///< 外推残差 / 余项量级**估计**（**非上界**）；失败时不写
    int64_t    terms;         ///< 实际求值项数；失败时不写
    int64_t    extrapLevels;  ///< 外推层数；失败时不写
    XmCert     cert;          ///< 恒为 XM_CERT_UNVERIFIED（外推余项不可认证）
    uint8_t    reserved[4];   ///< 保留；调用方必须置 0
} XmSeriesResult;

/**
 * @brief Wynn ε（Shanks）外推加速级数求和。[STABLE]
 * @param[in]  ctx      级数上下文；不可为 NULL。
 * @param[in]  maxTerms 最大求值项数；> 0（超限不收敛 ⇒ XM_CONVERGENCE）；
 *                      **上限 XM_NUMERIC_MAX_SEGMENTS**（超出 ⇒ XM_BAD_PARAM，见下 @note）。
 * @param[out] result   结果；失败时**不写任何字段**。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM ctx / result 为空；structSize 不匹配；term 为空；
 *                maxTerms <= 0；**maxTerms > XM_NUMERIC_MAX_SEGMENTS**。
 * @retval XM_CONVERGENCE 外推在 maxTerms 项内未稳定（ε 表在第 1 层就出现退化
 *                分母 ⇒ 连一个外推值都没产生）。
 * @retval XM_NUMERIC 求值过程中出现 NaN / ±Inf。
 * @note **项数上限是「分配失败必须被处理」的落点**：ε 表是 4 块 maxTerms 元
 *       的工作区（项表 + ε 表三列）⇒ 上界让分配量有**可证上界**⇒ 超出上界在
 *       **分配之前**就被判红（`XM_BAD_PARAM`）⇒ 分配失败被限制在**有界的小额
 *       申请**上（25 篇 §3；28 篇 D-45 ①「有界分配」；⚠ 裁定二：① **不承诺**
 *       字面返回 `XM_OOM`）。无上限时 `maxTerms` 就是内存放大器。
 * @note 外推结果**必须回代检验**：若最后一列的外推值与未外推的偏和差异过大
 *       （病态输入），本实现退回未外推的偏和，并把差异计入
 *       `errEstimateAbs`（盒式头 R2）。
 * @note `err` 只含 E1 舍入上界；外推残差在 `errEstimateAbs`（**估计**）。
 * @see XmNumeric_SeriesEulerMaclaurin
 */
XmStatus XmNumeric_SeriesWynn(const XmNumericSeriesCtx* ctx, int64_t maxTerms,
                               XmSeriesResult* result);

/**
 * @brief Euler–Maclaurin 尾项加速级数求和。[STABLE]
 * @param[in]  ctx            级数上下文；不可为 NULL（term / deriv / integral
 *                            三者都必须给）。
 * @param[in]  maxTerms       前缀项数 N（求和项数）；> 0。
 * @param[in]  bernoulliOrder Euler–Maclaurin 修正项阶数 p（1 ≤ p ≤ 10）。
 * @param[out] result         结果；失败时**不写任何字段**。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM ctx / result 为空；structSize 不匹配；回调缺失；
 *                maxTerms <= 0；bernoulliOrder 越界。
 * @retval XM_UNSUPPORTED 缺 deriv 或 integral 回调（数学上无法给出尾项）。
 * @retval XM_NUMERIC 求值过程中出现 NaN / ±Inf。
 * @note 尾项公式（盒式头 R3）：
 *       `T_N = ∫_N^∞ f + f(N)/2 − Σ_{j=1}^{p} B_{2j}/(2j)!·f^{(2j−1)}(N)`。
 *       该式是**渐近**的 ⇒ 余项是**估计**不是上界（`errEstimateAbs`）。
 * @note `err` 只含 E1 舍入上界（求和累加的舍入），`cert` 恒为 UNVERIFIED。
 * @note Bernoulli 数在本层内部生成（B_1…B_{2p}，p ≤ 10 ⇒ B_20）；10 篇 §4.8
 *       期望的「调用 L1 的数论原语」因 **L1 尚未落地**而未接线（已登记为
 *       待裁项）。
 * @see XmNumeric_SeriesWynn
 */
XmStatus XmNumeric_SeriesEulerMaclaurin(const XmNumericSeriesCtx* ctx, int64_t maxTerms,
                                         int64_t bernoulliOrder, XmSeriesResult* result);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_NUMERIC_SERIES_H */
