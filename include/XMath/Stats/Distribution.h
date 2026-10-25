/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Distribution.h
 *  模块:   stats（L8 随机数与统计） / distribution（分布采样族）
 *  职责:   连续分布（均匀 / 对数均匀 / 三角 / 正态 / 指数 / 伽马）与
 *          离散分布（伯努利 / 二项 / 泊松 / 多项）的采样入口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **采样入口不带"数值误差界"**（03 篇 §8 范式 1 的显式例外）：一次采样
 *      **不是**某个固定真值的近似（真值不存在）⇒ 数值误差界无语义 ⇒ 本文件的
 *      采样入口一律不带 `XmErrBound`；其可验证性体现在**分布正确性**
 *      （统计检验）而非逐点误差。唯一的例外是 `XmStats_Multinomial`：它输出
 *      **归一化频率向量**（"固定量 p 的近似"）⇒ 带 `XmErrBound`，且该界
 *      **只含数值误差**（归一化的舍入上界），**不含抽样误差**。
 *
 *      **分布层不换比特流**（12 篇 §4.2）：同一种子下换分布类型不换底层比特
 *      序列 ⇒ 可做"只重跑分布层"的对照实验。
 *
 *      **Ziggurat 表由算法自身确定性生成**（12 篇 §4.4）：正态 / 指数的
 *      256 步表由本层按标准构造（尾部起点由"尾部占 1/256 概率质量"解出，
 *      层界由等矩形面积递推生成）**编译期 `constexpr` 求值**（零运行期初始化、
 *      零静态可变状态），不依赖外部文件，也不依赖任何未登记的魔数；表是
 *      **只读常量**（与种子无关）⇒ 不影响可复现性。
 *
 *      **参数域校验一律 XM_BAD_PARAM**（03 篇 §5.1）：`sigma <= 0`、
 *      `scale <= 0`、`shape <= 0`、`p ∉ [0,1]`、`lambda < 0`、`n < 0`、
 *      `low > high`、`mode ∉ [low, high]` ⇒ 坏参数**不得**下钻。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、stats/generator
 *  导出:   XmStats_Uniform、XmStats_LogUniform、XmStats_Triangular、
 *          XmStats_Normal、XmStats_StandardNormal、XmStats_Exponential、
 *          XmStats_Gamma、XmStats_Bernoulli、XmStats_Binomial、XmStats_Poisson、
 *          XmStats_Multinomial
 *  不变量: ① 失败路径不写任何出参（22 篇 §3.1）；
 *          ② 同一发生器状态 + 同一参数 ⇒ 同一样本（逐位可复现）；
 *          ③ 采样结果恒为有限值（分布支撑内）
 *  线程:   confined（状态由调用方持有；同一实例不可并发写，副本可并发）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev4  **补登记 `XmStats_Multinomial` 的漏列触发条件**（22 篇
 *                        §3.1 扩写后的诚实登记；26 篇 A-171 的 **P2** 整改的配套
 *                        公共面动作）：① `@retval XM_BAD_PARAM` 补上 **`err` 为空
 *                        指针**、**任一 pvals 为 NaN 或 ±Inf**、**pvals 之和与 1 的
 *                        偏差超过 1e-8**、以及**某一类的条件概率 `p_i / 剩余概率
 *                        质量` 落在 [0,1] 之外**（**含 `p_i > 1`** 的情形 —— 原
 *                        `@retval` 只列了"任一 pvals < 0"，漏掉了这一**可达**触发
 *                        条件）；② 补 `@retval XM_OOM`（内部工作区申请失败）。
 *                        另补 `@note` 说明：失败路径**不写** `counts` / `err`
 *                        （计数在层内工作区算完才一次性提交）。
 *                        ★ **纯注释变更 ⇒ 公共 API 签名与 ABI 零漂移**。
 *      2026-10-21  rev1  初版（W8-L8a：L8 分布层公共头冻结）
 *      2026-10-22  rev2  **订正两处与实现不符的 @note**（诚实登记，签名 / 稳定级 /
 *                        失败语义均未改动）：① Ziggurat 表是**编译期 `constexpr`
 *                        生成**（原文写"运行时构建"）；② 二项的大参数档是
 *                        "**正态近似 + 连续性校正 + 一阶 Cornish–Fisher**"、
 *                        切换判据是 `n·min(p,1−p) > 500`（原文写"BTPE"与
 *                        `n·p <= 30`）—— BTPE **本层未实现**（12 篇 §7.5 偏离
 *                        登记第 3 条已写明），原文属**未落地的承诺**，按 01 篇
 *                        §9 第 1 条订正。
 *      2026-10-24  rev3  **补登记 `XM_DOMAIN` / `XM_NUMERIC`**（26 篇 A-144 的
 *                        反向判据 `--bidir` 命中本文件 15 条 ⇒ 逐条判读后确认
 *                        **真缺口 12 条**）：`Uniform` / `LogUniform` / `Triangular` /
 *                        `Normal` / `Exponential` / `Gamma` 各补 `XM_DOMAIN`
 *                        （参数为 ±Inf ⇒ 值域外）；`Normal` / `Exponential` /
 *                        `Gamma` 另补 `XM_NUMERIC`（`mean + sigma·样本` /
 *                        `scale·样本` 溢出）；`Bernoulli` / `Binomial` / `Poisson`
 *                        各补 `XM_DOMAIN`（概率 / 均值为 ±Inf）⇒ **写清触发条件**。
 *                        ⚠ 另**订正** `Uniform` 的一处 `@warning`：原文写「`high`
 *                        为 +Inf 时结果必为 +Inf」，实现实为 `XM_DOMAIN`（±Inf 不
 *                        在定义域内）⇒ 按 01 篇 §9 第 1 条订正（诚实登记）。
 *                        ★ 另有 **3 条判为静态可达性过近似 ⇒ 不补**：`StandardNormal`
 *                        的 `XM_DOMAIN` / `XM_NUMERIC`（本入口固定 mean=0、sigma=1
 *                        ⇒ 两个分支均不可达）、`Multinomial` 的 `XM_DOMAIN`（逐类
 *                        条件概率恒有限 ⇒ 被调二项入口的 ±Inf 分支不可达）⇒
 *                        **公共面不承诺**这三个码（补登记就是扩大承诺面 —— 26 篇
 *                        A-144 / 28 篇 D-81 反向风险 ①）⇒ ⇒ **纯注释变更 ⇒ 公共
 *                        API 签名与 ABI 零漂移**。
 *============================================================================*/
#ifndef XMATH_STATS_DISTRIBUTION_H
#define XMATH_STATS_DISTRIBUTION_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Stats/Generator.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 连续均匀分布采样（闭区间 [low, high]）。 [STABLE]
 * @param[in,out] g    发生器（比特流被推进）。
 * @param[in]     low  下界。
 * @param[in]     high 上界；须 >= low。
 * @param[out]    out  样本；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          采样成功。
 * @retval XM_BAD_PARAM   g/out 为空指针、high < low、或参数为 NaN。
 * @retval XM_DOMAIN      low 或 high 为 ±Inf（±Inf 不在闭区间均匀分布的定义域内）。
 * @note `low == high` 返回该常量（**不得**除零）。
 * @note 均匀数的生成公式为 `u = (bits >> 11) × 2⁻⁵³`（精确、无舍入），
 *       再按 `low + (high − low)·u` 线性映射。
 * @warning `low` 或 `high` 为 ±Inf 时返回 `XM_DOMAIN`（不在本入口的定义域内）
 *          ⇒ 调用方应先做域检查。
 * @see XmStats_LogUniform(), XmStats_Triangular()
 */
XmStatus XmStats_Uniform(XmStatsGenerator* g, double low, double high, double* out);

/**
 * @brief 对数均匀分布采样（`log X` 在 [log low, log high] 上均匀）。 [STABLE]
 * @param[in,out] g    发生器（比特流被推进）。
 * @param[in]     low  下界（须 > 0）。
 * @param[in]     high 上界（须 >= low）。
 * @param[out]    out  样本；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          采样成功。
 * @retval XM_BAD_PARAM   g/out 为空指针、low <= 0、high < low、或参数为 NaN。
 * @retval XM_DOMAIN      low 或 high 为 ±Inf（±Inf 不在对数均匀分布的定义域内）。
 * @note 采样在**对数域**做线性插值 ⇒ 覆盖多个十进制量级时仍保持均匀密度。
 * @see XmStats_Uniform()
 */
XmStatus XmStats_LogUniform(XmStatsGenerator* g, double low, double high, double* out);

/**
 * @brief 三角分布采样（逆 CDF 法）。 [STABLE]
 * @param[in,out] g    发生器（比特流被推进）。
 * @param[in]     low  下界。
 * @param[in]     mode 众数（须在 [low, high] 内）。
 * @param[in]     high 上界。
 * @param[out]    out  样本；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          采样成功。
 * @retval XM_BAD_PARAM   g/out 为空指针、high < low、mode ∉ [low, high]、
 *                        或参数为 NaN。
 * @retval XM_DOMAIN      low / mode / high 任一为 ±Inf（±Inf 不在三角分布的定义域内）。
 * @note `low == high` 返回该常量。
 * @see XmStats_Uniform()
 */
XmStatus XmStats_Triangular(XmStatsGenerator* g, double low, double mode, double high,
                             double* out);

/**
 * @brief 正态分布采样（Ziggurat 256 步）。 [STABLE]
 * @param[in,out] g    发生器（比特流被推进）。
 * @param[in]     mean 均值。
 * @param[in]     sigma 标准差（须 > 0）。
 * @param[out]    out  样本；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          采样成功。
 * @retval XM_BAD_PARAM   g/out 为空指针、sigma <= 0、或参数为 NaN。
 * @retval XM_DOMAIN      mean 或 sigma 为 ±Inf（±Inf 不在正态分布的定义域内）。
 * @retval XM_NUMERIC    `mean + sigma·样本` 溢出（如 mean 与 sigma 同为 1e308
 *                        量级 ⇒ 结果超出 f64 量程；失败时不写出参）。
 * @note 尾部（|x| > 约 2.9σ）由**精确的尾部采样器**处理（指数提议 + 拒绝），
 *       不用 Box–Muller 的三角函数 ⇒ 尾部不损失精度、也不引入拒绝循环失控。
 * @note 正态样本的**分位数**与矩由本层自研检验核对（测试套件自带卡方对账）。
 * @see XmStats_StandardNormal(), XmStats_Exponential()
 */
XmStatus XmStats_Normal(XmStatsGenerator* g, double mean, double sigma, double* out);

/**
 * @brief 标准正态分布采样（Ziggurat 256 步，mean=0、sigma=1）。 [STABLE]
 * @param[in,out] g   发生器（比特流被推进）。
 * @param[out]    out 样本；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          采样成功。
 * @retval XM_BAD_PARAM   g/out 为空指针。
 * @note 与 `XmStats_Normal(g, 0, 1, out)` 逐位相同（同一条采样路径）。
 * @note 本入口固定 mean = 0、sigma = 1 ⇒ **不返回** `XM_DOMAIN`（±Inf 参数分支
 *       不可达）与 `XM_NUMERIC`（结果恒为标准正态样本，恒有限）⇒ 公共面**不承诺**
 *       这两个码（26 篇 A-144 逐条判读结论，见本波交付报告）。
 * @see XmStats_Normal()
 */
XmStatus XmStats_StandardNormal(XmStatsGenerator* g, double* out);

/**
 * @brief 指数分布采样（Ziggurat 256 步，尺度参数 scale）。 [STABLE]
 * @param[in,out] g    发生器（比特流被推进）。
 * @param[in]     scale 尺度（须 > 0；`E[X] = scale`、`Var = scale²`）。
 * @param[out]    out  样本；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          采样成功。
 * @retval XM_BAD_PARAM   g/out 为空指针、scale <= 0、或参数为 NaN。
 * @retval XM_DOMAIN      scale 为 ±Inf（±Inf 不在指数分布的定义域内）。
 * @retval XM_NUMERIC    `scale·样本` 溢出（如 scale = DBL_MAX 且样本 > 1 ⇒ 结果
 *                        超出 f64 量程；失败时不写出参）。
 * @note 尾部由**精确的逆 CDF**（`x = r − ln(1−u)`）处理 ⇒ 尾部无偏。
 * @see XmStats_Gamma()
 */
XmStatus XmStats_Exponential(XmStatsGenerator* g, double scale, double* out);

/**
 * @brief 伽马分布采样（形状 shape、尺度 scale；`E[X] = shape·scale`）。 [STABLE]
 * @param[in,out] g     发生器（比特流被推进）。
 * @param[in]     shape 形状（须 > 0）。
 * @param[in]     scale 尺度（须 > 0）。
 * @param[out]    out   样本；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          采样成功。
 * @retval XM_BAD_PARAM   g/out 为空指针、shape <= 0、scale <= 0、或参数为 NaN。
 * @retval XM_DOMAIN      shape 或 scale 为 ±Inf（±Inf 不在伽马分布的定义域内）。
 * @retval XM_NUMERIC    `scale·样本` 溢出（如 scale = DBL_MAX 且样本 > 1 ⇒ 结果
 *                        超出 f64 量程；失败时不写出参）。
 * @note `shape < 1` 走"提升形状 + 幂变换"路径（Boost 法）；`shape >= 1` 走
 *       Marsaglia–Tsang 接受–拒绝法（内部复用标准正态）⇒ 覆盖 `shape < 1` 的
 *       小形状路径。
 * @note 伽马**不使用 Ziggurat 表**：Ziggurat 的表随形状变化，每次采样重建
 *       256 步表的代价远高于采样本身（见 12 篇 §4.4 的取舍登记）。
 * @see XmStats_Exponential()
 */
XmStatus XmStats_Gamma(XmStatsGenerator* g, double shape, double scale, double* out);

/**
 * @brief 伯努利分布采样（取值 0 或 1）。 [STABLE]
 * @param[in,out] g   发生器（比特流被推进）。
 * @param[in]     p   成功概率（须在 [0,1] 内）。
 * @param[out]    out 样本（0 或 1）；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          采样成功。
 * @retval XM_BAD_PARAM   g/out 为空指针、p ∉ [0,1]、或 p 为 NaN。
 * @retval XM_DOMAIN      p 为 ±Inf（±Inf 不在伯努利分布的定义域内）。
 * @note `p == 0` 恒返回 0、`p == 1` 恒返回 1（不消耗随机数之外的状态）。
 * @see XmStats_Binomial()
 */
XmStatus XmStats_Bernoulli(XmStatsGenerator* g, double p, int32_t* out);

/**
 * @brief 二项分布采样（n 次试验、每次成功概率 p）。 [STABLE]
 * @param[in,out] g   发生器（比特流被推进）。
 * @param[in]     n   试验次数（须 >= 0）。
 * @param[in]     p   成功概率（须在 [0,1] 内）。
 * @param[out]    out 样本（成功次数，0 <= out <= n）；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          采样成功。
 * @retval XM_BAD_PARAM   g/out 为空指针、n < 0、p ∉ [0,1]、或 p 为 NaN。
 * @retval XM_DOMAIN      p 为 ±Inf（±Inf 不在二项分布的定义域内）。
 * @note 先对称化取 `q = min(p, 1−p)`（则 `q <= 0.5`）：`n·q <= 500` 走**精确
 *       反演**（递推比值，不连乘、不下溢）；`n·q > 500` 走**正态近似 + 连续性
 *       校正 + 一阶 Cornish–Fisher 偏度修正** ⇒ 大 n 下不连乘。
 * @warning `n·q > 500` 那一档是**近似分布**：偏度只到一阶修正、**尾部质量被
 *          抹平** ⇒ **不保证尾部行为**（12 篇 §4.5 登记的能力边界）。
 * @note 期望 `E[X] = n·p`、方差 `Var = n·p·(1−p)`（测试套件按此对账）。
 * @see XmStats_Bernoulli(), XmStats_Poisson()
 */
XmStatus XmStats_Binomial(XmStatsGenerator* g, int64_t n, double p, int64_t* out);

/**
 * @brief 泊松分布采样（均值 lambda）。 [STABLE]
 * @param[in,out] g     发生器（比特流被推进）。
 * @param[in]     lambda 均值（须 >= 0）。
 * @param[out]    out   样本（非负整数）；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          采样成功。
 * @retval XM_BAD_PARAM   g/out 为空指针、lambda < 0、或 lambda 为 NaN。
 * @retval XM_DOMAIN      lambda 为 ±Inf（±Inf 不是有限的泊松参数）。
 * @note 小 lambda（< 10）用**递推连乘**（乘积在 1 附近，不下溢）；大 lambda
 *       用 **PTRS**（Hörmann 变换拒绝法）⇒ 大 lambda 下不连乘、不溢出。
 * @note 期望 `E[X] = lambda`、方差 `Var = lambda`（测试套件按此对账）。
 * @see XmStats_Binomial()
 */
XmStatus XmStats_Poisson(XmStatsGenerator* g, double lambda, int64_t* out);

/**
 * @brief 多项分布采样（n 次试验、逐类概率 pvals）。 [STABLE]
 * @param[in,out] g     发生器（比特流被推进）。
 * @param[in]     n     试验次数（须 >= 0）。
 * @param[in]     pvals 各类概率（长度 nvals；和应为 1）。
 * @param[in]     nvals 类别个数（须 >= 1）。
 * @param[out]    counts 各类计数（长度 nvals；和为 n）；失败时不写。
 * @param[out]    err   归一化频率向量（counts/n）的**数值**误差上界；
 *                      失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          采样成功。
 * @retval XM_BAD_PARAM   g/counts/err 为空指针、n < 0、nvals < 1、pvals 为空指针、
 *                        任一 pvals < 0、任一 pvals 为 NaN 或 ±Inf、pvals 之和与 1
 *                        的偏差超过 1e-8，或**某一类的条件概率 `p_i / 剩余概率质量`
 *                        落在 [0,1] 之外**（含 `p_i > 1` 的情形：概率向量之和允许
 *                        1e-8 的偏差 ⇒ 该类条件概率可略大于 1 ⇒ 被调二项入口按
 *                        `p ∉ [0,1]` 判坏参数）。
 * @retval XM_OOM         内部工作区（`nvals` 个计数的层内临时缓冲）申请失败，
 *                        或该申请量在 `size_t` 上不可表示（`nvals > 2^61`）。
 * @note 实现为**逐类二项**（条件二项）⇒ 与二项族共用同一条已验证路径。
 * @note 逐类条件二项的概率 `p_i / 剩余概率质量` **恒有限**（概率向量之和须为 1
 *       且 `|Σp − 1| ≤ 1e-8` ⇒ 每类 `p_i ≤ 1 + 1e-8`、剩余概率质量为正 ⇒ 二者
 *       之商不溢出）⇒ 被调二项入口的 ±Inf 分支不可达 ⇒ **不返回** `XM_DOMAIN`。
 * @note ⚠ 条件概率**可能落在 [0,1] 之外**（`p_i` 略大于 1 时）⇒ 该情形由被调
 *       二项入口按 `p ∉ [0,1]` 判 `XM_BAD_PARAM` ⇒ **可达**（不是死分支）。
 * @note ⚠ `err` **只含数值误差**（归一化的舍入上界），**不含抽样误差**
 *       （12 篇 §4.7 的区分：抽样误差不是"界"，不得塞进 `XmErrBound`）。
 * @note **失败路径不写 `counts` / `err`**（22 篇 §3.1）：各类计数先算进层内
 *       工作区，全部成功后**一次性**提交 ⇒ 失败时调用方的缓冲**逐字节**保持原值
 *       （否则会留下"前几类是新值、后几类是旧值"的半成品）。
 * @see XmStats_Binomial()
 */
XmStatus XmStats_Multinomial(XmStatsGenerator* g, int64_t n, const double* pvals,
                              int64_t nvals, int64_t* counts, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_STATS_DISTRIBUTION_H */
