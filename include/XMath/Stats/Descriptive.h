/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Descriptive.h
 *  模块:   stats（L8 随机数与统计） / descriptive（描述统计）
 *  职责:   样本视图与描述统计的公共契约面：汇总（均值 / 无偏方差 / 标准差 /
 *          样本偏度 / 超额峰度 / 极值）、分位数、协方差
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **描述统计是"固定量的近似"，故必须带 `XmErrBound`**（03 篇 §8 范式 1）：
 *      样本均值是总体均值的近似、样本方差是总体方差的近似 ⇒ 误差界有语义。
 *      与之相对，**统计检验的 p 值不是误差界**（见 `Stats/Test.h`）：p 值是检验
 *      统计量的函数，不是结果的精度陈述 ⇒ **不得**塞进 `XmErrBound`。
 *
 *      **求和顺序写死为"串行补偿求和（Neumaier）、顺序 = 输入顺序"**（12 篇 §4.7）：
 *      补偿求和把求和误差从 O(n·u) 压到 O(u²)；固定顺序 ⇒ 同一输入逐位可复现。
 *      ⚠ **禁止并行归约**（03 篇 §6.2）：并行归约的结果依赖线程调度 ⇒ 破坏位级
 *      可复现承诺 ⇒ 本层的统计量一律单线程串行计算。
 *
 *      **误差界只含数值误差（E1 舍入），不含抽样误差**（12 篇 §4.7）：样本方差
 *      与总体方差之差是**抽样误差**，它不是上界、不得写进 `XmErrBound` ⇒ 这是
 *      本层最容易误导调用方的地方，头注释逐条区分。
 *
 *      **分位数不修改调用方的数组**（12 篇 §4.7）：排序在内部副本上做，用
 *      **IEEE-754 位型全序**作比较器（`-0.0 < +0.0` 定死）⇒ 排序结果只依赖
 *      数据的**集合**、与输入顺序无关 ⇒ 同一组数据给出逐位相同的分位数；插值
 *      方式固定为 **类型 7（线性插值）** ⇒ 换实现可能差一个尾数，故写进头注释。
 *
 *      **统计量里没有随机性**（03 篇 §6 的确定性承诺）：本文件的三个入口只做
 *      "给定样本 ⇒ 给定统计量"的纯计算，不抽样、不含随机成分 ⇒ 同一输入两次
 *      调用**逐位相同**。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision（XmStatus / XmErrBound）
 *  导出:   XmStatsSampleView、XmStatsSummary、XmStats_Describe、XmStats_Quantile、
 *          XmStats_Covariance
 *  不变量: ① 失败路径不写任何出参（22 篇 §3.1）；
 *          ② 同一输入两次调用逐位相同（03 篇 §6；本层不含随机成分）；
 *          ③ `err` 的两个分量恒非负，且至少一个有限（03 篇 §3.1）
 *  线程:   immutable（纯函数，无状态；不触碰调用方的数组）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8b：L8 描述统计公共头冻结）
 *      2026-10-23  rev2  **三处订正**（W13-L8c：公共头复核）：
 *                        ① 两个公共 POD 补上尾部 `reserved[]`（22 篇 §2.1 的
 *                           统一规格；rev1 的字段说明引用了 `reserved` 却**没有**
 *                           该字段 ⇒ 内部不一致）⇒ `sizeof` 固定，将来加字段
 *                           不破坏按值传结构体的已编译调用方；
 *                        ② `XmStats_Describe` 的误差界公式**重写**：rev1 的
 *                           公式以"总体均值 μ / 总体方差 v"为对照量，而总体量
 *                           **不可知**且"与总体量之差"是**抽样误差**⇒ 与本头
 *                           说明段"误差界只含数值误差"的纪律**直接冲突**⇒ 改
 *                           为"同一批输入上、本实现与精确算术的差"，并给出可
 *                           计算的显式公式（对称化后一阶交叉项精确抵消 ⇒ 比
 *                           逐项传播更紧）；
 *                        ③ 分位数的比较器口径从"稳定排序 + 固定比较器"改为
 *                           "**位型全序**"：浮点 `<` 把 `-0.0` 与 `+0.0` 视作
 *                           等价 ⇒ 排序结果依赖输入顺序 ⇒ 同一组数据的不同
 *                           排列会给出逐位不同的分位数。
 *      2026-10-23  rev3  两个结构体的文档改为**块注释**（01 篇 §3.2.1：公共头每个
 *                        结构体必须用块注释，"无例外"）⇒ 顺带让 deadopts 门禁按
 *                        **整块**文本判读结构体说明（原先的行注释只有最后一行可见
 *                        ⇒ 分类依据不完整）。
 *============================================================================*/
#ifndef XMATH_STATS_DESCRIPTIVE_H
#define XMATH_STATS_DESCRIPTIVE_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 样本视图（**只读**；不拥有数据 ⇒ 调用方数组的生命周期由调用方负责）。
 *        [STABLE]
 * @note 与 `XmStatsSummary` 同为版本化结构：首字段 `structSize` 供库判别
 *       调用方看到的字段可见性（23 篇 §4 第 4 条）。
 * @note 尾部 `reserved[]` 固定 `sizeof`（22 篇 §2.1 的统一规格）：将来加字段
 *       **直接加在 `reserved` 之前**并同步改小 `reserved` 的 N ⇒ 按值传结构体
 *       的已编译调用方不被破坏；`reserved` **必须由调用方置 0**。
 */
typedef struct XmStatsSampleView {
    uint32_t      structSize;  ///< 调用方必须填 `sizeof(XmStatsSampleView)`
    int64_t       count;       ///< 样本数 n（须 >= 1）
    const double* values;      ///< 样本值（长度 = count；**只读**，本层不修改它）
    uint8_t       reserved[8]; ///< 保留；必须置 0（22 篇 §2.1）
} XmStatsSampleView;

/**
 * @brief 描述统计汇总（值语义；由 `XmStats_Describe` 一次写满）。 [STABLE]
 * @note 字段顺序与偏移是 ABI：新增字段必须**加在 `reserved` 之前**并同步改小
 *       `reserved` 的 N（22 篇 §2.1 的 `reserved[]` 统一规格）。
 */
typedef struct XmStatsSummary {
    uint32_t structSize;  ///< 调用方必须填 `sizeof(XmStatsSummary)`
    int64_t  count;       ///< 样本数 n
    double   mean;        ///< 算术平均
    double   variance;    ///< 无偏方差（分母 n−1）
    double   stddev;      ///< 标准差 = sqrt(variance)
    double   skewness;    ///< 样本偏度 G1（**样本校正**：`√(n(n−1))/(n−2)` 因子）
    double   kurtosis;    ///< 超额峰度 G2（**样本校正**；正态分布为 0）
    double   min;         ///< 最小值
    double   max;         ///< 最大值
    uint8_t  reserved[8]; ///< 保留；必须置 0（22 篇 §2.1）
} XmStatsSummary;

/**
 * @brief 一次算出样本的描述统计汇总（均值 / 无偏方差 / 标准差 / 偏度 / 峰度 / 极值）。
 *        [STABLE]
 * @param[in]  sample 样本视图（只读；`structSize` 须为 `sizeof(XmStatsSampleView)`）。
 * @param[out] out    汇总；失败时不写。
 * @param[out] err    **汇总的舍入误差上界**（保守：取各统计量分量的最大值）；
 *                     失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          计算成功。
 * @retval XM_BAD_PARAM   sample / out / err 为空指针、structSize 不匹配、
 *                         count <= 0、或样本含 NaN。
 * @retval XM_DOMAIN      count < 4（样本偏度需 n >= 3、超额峰度需 n >= 4 ⇒ 取
 *                         两者最大值）、样本含 ±Inf、或样本**零方差**（全部取值
 *                         相同 ⇒ 偏度与超额峰度在该样本上无定义）。
 * @retval XM_NUMERIC     离差平方下溢 ⇒ 中心矩在 f64 下退化（数值不可判定）。
 *                         ★ 全相同样本**不会**走到这里：`Describe.cpp:127` 的
 *                         `allEqual` 守卫更早返回 `XM_DOMAIN` ⇒ 本码只可能来自**下溢**。
 * @note **求和顺序**：均值 / 中心矩一律用**串行补偿求和（Neumaier）**，顺序 =
 *       **输入顺序**（12 篇 §4.7）⇒ 同一输入逐位可复现；**禁并行归约**。
 * @note **方差用两遍法**（先求均值再求离差平方和）：数值更稳，且便于给出界。
 * @note **误差界只含数值误差（E1），不含抽样误差**：界刻画的是"**同一批输入
 *       数据**上，本实现的结果与**精确算术**下同一公式的结果之差"⇒ 对照量是
 *       **同一样本**的精确值，**不是总体均值/总体方差**（总体量不可知；且总体
 *       量之差是**抽样误差**、不是上界，塞进界里就是把统计精度伪装成数值精度）。
 *       记 `u = 2⁻⁵³`、`γ_n = n·u/(1−n·u)`、`γ_c = 2u + 2γ_n·u`（**补偿求和**
 *       的累积因子）、`ε_m` 为均值的绝对误差界、`m_k` 为第 k 阶中心矩（除以 n）、
 *       `Δm_k` 为其绝对误差界：
 *       · 均值：`ε_m = (γ_c + u)·(Σ|x_i|)/n`；
 *       · 无偏方差：`|v̂ − v| <= (γ_c + 6u)·v̂ + n·ε_m²/(n−1)`；
 *       · 标准差：`|ŝ − s| <= |v̂ − v|/(2s) + u·s`；
 *       · 中心矩：`Δm_2 <= (γ_c + 2u)·m_2 + ε_m²`、
 *         `Δm_3 <= (γ_c + 3u)·|m_3| + 3ε_m·m_2 + ε_m³`、
 *         `Δm_4 <= (γ_c + 4u)·|m_4| + 4ε_m·|m_3| + 6ε_m²·m_2 + ε_m⁴`
 *         （离差 `d_i = e_i − δ` 且 `Σe_i = 0` ⇒ 一阶交叉项**精确抵消**，只剩
 *         二次项 ⇒ 这比"逐项传播"更紧）；
 *       · 偏度 / 超额峰度：按 `G1 = m_3/m_2^{3/2}` 与
 *         `G2 = (n−1)/((n−2)(n−3))·[(n+1)·m_4/m_2² − 3(n−1)]` 的**一阶传播**
 *         给出（`|ΔG1| <= Δm_3/m_2^{3/2} + 1.5|G1|·Δm_2/m_2`，
 *         `|ΔG2| <= (n−1)(n+1)/((n−2)(n−3))·(Δm_4/m_2² + 2m_4·Δm_2/m_2³)`）。
 *       ⇒ 对汇总里的任一统计量 `v`：`|真值 − v| <= max(err.abs, err.rel·|v|)`
 *         （D-22 的组合口径：取宽松者，任一满足即可）；本入口的 `err.rel = 0`
 *         ——`err.abs` 已取各分量绝对上界的**最大值**⇒ 对每个分量都成立。
 * @note **抽样误差不在界内**：样本方差与总体方差之差是抽样误差（**不是上界**），
 *       本入口不报告它；调用方若要"总体方差的置信区间"，须自行构造。
 * @warning **零方差样本被拒绝**（XM_DOMAIN）：偏度与超额峰度在此时是 0/0，无定义；
 *          本库**不用 0 冒充**（03 篇 §3.1）。
 * @see XmStats_Quantile(), XmStats_Covariance()
 */
XmStatus XmStats_Describe(const XmStatsSampleView* sample, XmStatsSummary* out, XmErrBound* err);

/**
 * @brief 样本分位数（**类型 7：线性插值**；不修改调用方的数组）。 [STABLE]
 * @param[in]  sample 样本视图（只读；`structSize` 须为 `sizeof(XmStatsSampleView)`）。
 * @param[in]  q      分位（0 <= q <= 1；超出定义域 ⇒ XM_DOMAIN）。
 * @param[out] out    分位数；失败时不写。
 * @param[out] err    **插值与求值的舍入误差上界**（相对分量为主；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          计算成功。
 * @retval XM_BAD_PARAM   sample / out / err 为空指针、structSize 不匹配、
 *                         count <= 0、q 为 NaN、或样本含 NaN。
 * @retval XM_DOMAIN      q < 0 或 q > 1、样本含 ±Inf。
 * @retval XM_OOM         **排序副本**（样本长度的 double 缓冲）分配失败。
 * @note **插值方式 = 类型 7**：`h = (n−1)·q`，取 `lo = floor(h)`、
 *       `frac = h − lo`，结果 `= x[lo] + frac·(x[lo+1] − x[lo])`（`lo+1 >= n`
 *       时取 `x[n−1]`）⇒ 换实现可能差一个尾数，调用方不得假设别的插值约定。
 * @note **不修改调用方的数组**（12 篇 §4.7）：排序在**内部副本**上做 ⇒ 调用方
 *       的数据顺序是它自己的语义。
 * @note **比较器用 IEEE-754 位型的全序**（`-0.0 < +0.0` 定死）：浮点 `<` 把
 *       `-0.0` 与 `+0.0` 视作等价 ⇒ 排序结果会**依赖输入顺序** ⇒ 同一组数据的
 *       不同排列会给出**逐位不同**的分位数。位型全序下排序结果只依赖数据的
 *       **集合**⇒ 与输入顺序无关（⇒ 非稳定排序也可用：全序下无等价元素）。
 * @note **误差界只含数值误差**：分位数的"插值约定"是**定义**（不是误差）；
 *       排序本身**精确**（无舍入）；`h` 的舍入最多让**下标**差一格，而类型 7
 *       在结点处连续（`frac → 1` 时结果趋于 `x[lo+1]`）⇒ 值不跳变。界为
 *       `err.abs = 3u·max(|x[lo]|,|x[lo+1]|) + u·|结果|`、`err.rel = 3u`
 *       （`u = 2⁻⁵³`）。
 * @see XmStats_Describe()
 */
XmStatus XmStats_Quantile(const XmStatsSampleView* sample, double q, double* out, XmErrBound* err);

/**
 * @brief 两个等长样本的**无偏协方差**（分母 n−1）。 [STABLE]
 * @param[in]  x    第一个样本的视图（只读）。
 * @param[in]  y    第二个样本的视图（只读；**长度须与 x 相同**）。
 * @param[out] out  协方差；失败时不写。
 * @param[out] err  **舍入误差上界**（保守汇总界；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          计算成功。
 * @retval XM_BAD_PARAM   x / y / out / err 为空指针、structSize 不匹配、
 *                         count <= 0、两个样本长度不同、或样本含 NaN。
 * @retval XM_DOMAIN      count < 2（无偏协方差需 n >= 2）、样本含 ±Inf。
 * @note **求和顺序**：两个均值一次遍历同时求出；乘积项用补偿求和（顺序 = 输入
 *       顺序）⇒ 逐位可复现。
 * @note **中心化让均值误差的一阶项精确抵消**：记 `e_i = x_i − x̄`、
 *       `f_i = y_i − ȳ`（精确算术下 `Σe_i = Σf_i = 0`），离差 `d_i = e_i − δ_x`、
 *       `g_i = f_i − δ_y` ⇒ `Σ d_i·g_i = Σ e_i·f_i + n·δ_x·δ_y` ⇒ 一阶交叉项
 *       消失 ⇒ 误差界比"逐项传播"紧一个量级。
 * @note **误差界按"绝对值的和"给，不按 |协方差| 给**：强反相关时 `Σ|d_i·g_i|`
 *       ≫ |协方差|（灾难性相消）⇒ 用 |协方差| 作代理会**低估**误差 ⇒ 界为
 *       `err.abs = (γ_c + 4u)·(Σ|d_i·g_i|/(n−1)) + n·ε_mx·ε_my/(n−1)`
 *       （`γ_c` = 补偿求和的累积因子、`ε_m*` = 各自均值的绝对误差界）。
 * @note **误差界只含数值误差（E1）**，不含抽样误差（与 `XmStats_Describe` 同款
 *       区分，见该入口的 @note）。
 * @see XmStats_Describe()
 */
XmStatus XmStats_Covariance(const XmStatsSampleView* x, const XmStatsSampleView* y, double* out,
                             XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_STATS_DESCRIPTIVE_H */
