/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Test.h
 *  模块:   stats（L8 随机数与统计） / test（统计检验）
 *  职责:   卡方拟合优度与单样本 Kolmogorov–Smirnov 检验的公共契约面
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **p 值不是误差界**（12 篇 §1.3 / §4.8）：p 值是**检验统计量的函数**，不是
 *      某个固定真值的近似精度陈述 ⇒ **不得**塞进 `XmErrBound` ⇒
 *      `XmStatsTestResult` 内**没有** `XmErrBound` 字段（类型层面防误用）。
 *      本文件里的 `XmErrBound* err` 出参**只界"检验统计量"的数值误差**（E1
 *      舍入），**不界 p 值**：p 值的近似误差是**统计的**（渐近近似），不是数值的。
 *
 *      **自由度必须正确扣除拟合参数**（12 篇 §4.8）：卡方的自由度 = 参与检验的
 *      箱数 − 1 − 拟合参数个数。扣错 ⇒ p 值偏大 ⇒ 检验**变得不敏感**（假阴性）
 *      ⇒ 这是统计检验里最常见、也最难被发现的缺陷 ⇒ 本入口把"拟合参数个数"
 *      做成**显式入参**（而不是让调用方自己算好自由度）⇒ 扣减规则落在库内。
 *
 *      **检验的前提不满足时给 `XM_DOMAIN`，不给一个不可信的 p 值**（12 篇 §4.8
 *      的可判定性纪律，03 篇 §4.1）：样本量太小、有效箱数太少、自由度 <= 0 ⇒
 *      拒绝执行，而不是"猜一个 p 值"。
 *
 *      **判定（拒绝 / 不拒绝）是渐近近似下的结论，不是可认证结论** ⇒ 用
 *      `XmCert` 表达：常态 `XM_CERT_UNVERIFIED`（p 值是渐近近似，**未经认证**）；
 *      前提勉强（样本量 / 有效箱数偏少）时 `XM_CERT_INCONCLUSIVE`（**判定不
 *      充分** ⇒ 不给决策）。⇒ "不知道"与"恰好在边界上"必须能区分（03 篇 §4.1）。
 *
 *      **零外部依赖**：卡方尾概率走 **L7 的正则化不完全 Γ**（`XmSpecial_GammaInc`）、
 *      正态 CDF 走 **L7 的误差函数族**（`XmSpecial_Erfc`）⇒ L8 → L7 是**向下**
 *      的跨层例外（24 篇 §3 已登记）⇒ **本层不自研第二份 Γ / erf**
 *      （00 篇 §3.2 的单一实现点原则）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision
 *  导出:   XmStatsRefDist、XmStatsTestResult、XmStatsChiSquareSpec、
 *          XmStatsKsSpec、XmStats_ChiSquareGof、XmStats_KsOneSample
 *  不变量: ① 失败路径不写任何出参（22 篇 §3.1）；
 *          ② 同一输入两次调用逐位相同（本层的检验**不含随机成分**）；
 *          ③ `pValue ∈ [0,1]`；`dof >= 1`；`rejected ∈ {0,1}`
 *  线程:   immutable（纯函数，无状态；不触碰调用方的数组）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（W13-L8c：L8 统计检验公共头冻结）
 *      2026-10-23  rev2  枚举与三个结构体的文档改为**块注释**（01 篇 §3.2.1：
 *                      公共头每个结构体/枚举必须用块注释，"无例外"）⇒ 顺带让
 *                      deadopts 门禁按**整块**文本判读结构体说明（原先的行注释
 *                      只有最后一行可见 ⇒ 分类依据不完整：`XmStatsChiSquareSpec`
 *                      曾被误判成"输出型"⇒ 其字段的死选项判据不生效）。
 *============================================================================*/
#ifndef XMATH_STATS_TEST_H
#define XMATH_STATS_TEST_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief KS 检验的**内置参考分布**（枚举即 ABI；本层**只支持**这三种）。 [STABLE]
 * @note 12 篇 §4.8 / §6：其他参考分布**不支持** ⇒ 调用方传其它取值时本层
 *       返回 `XM_DOMAIN`（**不是**静默替换成某个默认分布——静默替换会让调用方
 *       以为自己检验的是自己指定的分布）。
 */
typedef enum XmStatsRefDist {
    XM_REFDIST_NORMAL      = 0,  ///< 标准正态 N(0,1)（CDF 用 L7 的 erfc）
    XM_REFDIST_UNIFORM     = 1,  ///< 均匀 U(0,1)（闭区间）
    XM_REFDIST_EXPONENTIAL = 2   ///< 指数 Exp(1)（率 = 1，尺度 = 1）
} XmStatsRefDist;

/**
 * @brief 统计检验的结果（值语义；由检验入口**一次写满**）。 [STABLE]
 * @note 字段顺序与偏移是 ABI：新增字段必须**加在 `reserved` 之前**并同步改小
 *       `reserved` 的 N（22 篇 §2.1 的 `reserved[]` 统一规格）。
 */
typedef struct XmStatsTestResult {
    uint32_t structSize;  ///< 调用方必须填 `sizeof(XmStatsTestResult)`
    double   statistic;   ///< 检验统计量（χ² 或 KS 的 D）
    double   pValue;      ///< p 值（**不是**误差界；**渐近近似**，见 @note）
    int64_t  dof;         ///< 自由度（>= 1）
    uint8_t  rejected;    ///< 1 = 在 alpha 下拒绝原假设；0 = 不拒绝
    uint8_t  reserved[7]; ///< 保留；必须置 0（22 篇 §2.1）
} XmStatsTestResult;

/**
 * @brief 卡方**拟合优度**检验的输入（**选项型**结构体；调用方必须填 `structSize`）。
 *        [STABLE]
 * @note 入参打包成结构体（22 篇 §3：参数不超过 5 个）。
 */
typedef struct XmStatsChiSquareSpec {
    uint32_t       structSize;   ///< 调用方必须填 `sizeof(XmStatsChiSquareSpec)`
    int64_t        binCount;     ///< 箱数（须 >= 2）
    const int64_t* observed;     ///< 各箱观测频数（长度 = binCount；须 >= 0）
    const double*  expected;     ///< 各箱期望频数（长度 = binCount；须 >= 0）
    int64_t        fittedParams; ///< 拟合参数个数（自由度要扣除它；须 >= 0）
    double         alpha;        ///< 显著性水平（须在 (0,1) 内）
    uint8_t        reserved[8];  ///< 保留；必须置 0（22 篇 §2.1）
} XmStatsChiSquareSpec;

/**
 * @brief 单样本 **Kolmogorov–Smirnov** 检验的输入（**选项型**结构体；调用方必须填
 *        `structSize`）。 [STABLE]
 */
typedef struct XmStatsKsSpec {
    uint32_t       structSize; ///< 调用方必须填 `sizeof(XmStatsKsSpec)`
    int64_t        count;      ///< 样本数（须 >= 5；见 @note）
    const double*  values;     ///< 样本值（长度 = count；**只读**）
    XmStatsRefDist refDist;    ///< 内置参考分布（三选一；其它取值 ⇒ XM_DOMAIN）
    double         alpha;      ///< 显著性水平（须在 (0,1) 内）
    uint8_t        reserved[8];///< 保留；必须置 0（22 篇 §2.1）
} XmStatsKsSpec;

/**
 * @brief 卡方**拟合优度**检验（给定各箱观测频数与期望频数）。 [STABLE]
 * @param[in]  spec 检验输入（`structSize` 须为 `sizeof(XmStatsChiSquareSpec)`）。
 * @param[out] out  检验结果；失败时不写。
 * @param[out] err  **检验统计量的数值误差上界**（只含 E1 舍入；**不界 p 值**）；
 *                  失败时不写。
 * @param[out] cert 本次**决策**（`out->rejected`）的可判定性；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          检验完成。
 * @retval XM_BAD_PARAM   spec / out / err / cert 为空指针、structSize 不匹配、
 *                         binCount < 2、observed / expected 为空指针、
 *                         fittedParams < 0、alpha 不在 (0,1) 内、任一频数为负
 *                         或为 NaN。
 * @retval XM_DOMAIN      **检验前提不满足**：有效箱数（期望频数 >= 5 的箱）< 2、
 *                         或自由度（有效箱数 − 1 − fittedParams）<= 0。
 * @retval XM_NUMERIC     内部出现非有限值（统计量或 p 值溢出）。
 * @note **自由度**：`dof = 有效箱数 − 1 − fittedParams`。有效箱数 = **期望频数
 *       >= 5** 的箱数（期望频数太小的箱不参与统计量，也不计入自由度）⇒
 *       `fittedParams` 是**拟合参数的个数**（如"用样本均值拟合了正态的 2 个
 *       参数"⇒ 填 2）⇒ **扣错会让 p 值偏大、检验变钝**（12 篇 §4.8）。
 * @note **统计量**：`χ² = Σ (O_i − E_i)²/E_i`（只对参与检验的箱求和）；求和用
 *       **补偿求和**（顺序 = 箱序）⇒ 同一输入逐位可复现。
 * @note **p 值是渐近近似**：`p = P(χ²_dof >= χ²)`，走 **L7 的正则化不完全 Γ**
 *       （`XmSpecial_GammaInc`）⇒ 上尾由 `1 − P(dof/2, χ²/2)` 给出。
 *       ⚠ **远尾的精度下限是"绝对"的、不是"相对"的**：`1 − P` 在 `P → 1` 时发生
 *       **灾难性相消** ⇒ p 值的**绝对**误差下限 ≈ u（1.1e-16）⇒ **相对**精度按
 *       `u/p` 退化（例如 p ≈ 1.15e-13 时相对误差约 3e-4；p ≲ 1e-16 时报 0）。
 *       ⇒ **决策**（`p < alpha`）不受影响（alpha ≥ 1e-13 时恒判拒绝），但
 *       **不可**把报出的 p 值当作高精度相对量来解读。
 * @note **抽样误差不在界内**：`err` 只界统计量的舍入误差；期望频数本身的不确定
 *       性（由数据估计得来）是**抽样误差**，本入口不报告。
 * @note **`cert` 的三种取值**：常态 `XM_CERT_UNVERIFIED`（p 值是渐近近似 ⇒
 *       **未经认证**）；有效箱数 < 5 或总样本量 < 30 时 `XM_CERT_INCONCLUSIVE`
 *       （**判定不充分** ⇒ `rejected` 恒为 0，调用方须自行决定是否采信）。
 * @warning **期望频数之和应等于观测频数之和**：本入口**不校验**该一致性（不
 *          一致时 χ² 统计量仍有定义，但结论没有统计意义）⇒ 由调用方保证。
 * @see XmStats_KsOneSample()
 */
XmStatus XmStats_ChiSquareGof(const XmStatsChiSquareSpec* spec, XmStatsTestResult* out,
                               XmErrBound* err, XmCert* cert);

/**
 * @brief 单样本 **Kolmogorov–Smirnov** 检验（样本 vs 内置参考分布）。 [STABLE]
 * @param[in]  spec 检验输入（`structSize` 须为 `sizeof(XmStatsKsSpec)`）。
 * @param[out] out  检验结果；失败时不写。
 * @param[out] err  **检验统计量的数值误差上界**（只含 E1 舍入；**不界 p 值**）；
 *                  失败时不写。
 * @param[out] cert 本次**决策**（`out->rejected`）的可判定性；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          检验完成。
 * @retval XM_BAD_PARAM   spec / out / err / cert 为空指针、structSize 不匹配、
 *                         count <= 0、values 为空指针、alpha 不在 (0,1) 内、
 *                         或样本含 NaN。
 * @retval XM_DOMAIN      **检验前提不满足**：样本数 < 5；或 refDist 不是内置的
 *                         三种之一；或样本含 ±Inf。
 * @retval XM_NUMERIC     内部出现非有限值（统计量或 p 值溢出）。
 * @retval XM_OOM         **排序副本**（样本长度的 double 缓冲）分配失败。
 * @note **统计量**：`D = max(D⁺, D⁻)`，其中 `D⁺ = max_i (i/n − F(x_(i)))`、
 *       `D⁻ = max_i (F(x_(i)) − (i−1)/n)`，`x_(i)` 是**升序**样本，`F` 是参考
 *       分布的 CDF ⇒ 这是**双侧** KS 统计量的标准形式。
 * @note **参考分布只支持内置三种**（标准正态 / 均匀 / 指数）：正态的 CDF 走
 *       **L7 的 erfc**（`Φ(x) = 0.5·erfc(−x/√2)`；用 erfc 而不是
 *       `0.5·(1+erf(x/√2))` 是为了**避免右尾的相消**——后者在 x ≫ 0 时把
 *       `1 − 1` 算成 0）⇒ **本层不自研第二份 erf**（00 篇 §3.2）。
 * @note **p 值是渐近近似**：用 Kolmogorov 分布的级数
 *       `p = 2·Σ_{k≥1} (−1)^{k−1}·exp(−2k²λ²)`，`λ = (√n + 0.12 + 0.11/√n)·D`
 *       （Stephens 小样本修正）⇒ **小样本下不可靠**（12 篇 §4.8）⇒ 本入口在
 *       `count < 20` 时给 `XM_CERT_INCONCLUSIVE`（**判定不充分**）。
 * @note **排序在内部副本上做**：调用方的数组是**只读**的，本入口不修改它。
 * @note **`err` 只界统计量的舍入误差**：KS 统计量的数值误差来自经验 CDF 的
 *       `i/n` 与参考 CDF 的求值误差（两者都极小）⇒ 界随 CDF 的自报界走。
 * @see XmStats_ChiSquareGof()
 */
XmStatus XmStats_KsOneSample(const XmStatsKsSpec* spec, XmStatsTestResult* out, XmErrBound* err,
                             XmCert* cert);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_STATS_TEST_H */
