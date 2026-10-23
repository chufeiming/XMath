/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Bernoulli.h
 *  模块:   numtheory（L1 数论·多项式·有限域） / bernoulli（Bernoulli 数原语）
 *  职责:   Bernoulli 数 B_n 的公共 ABI：精确有理形态、f64 视图、B_1 约定常量
 *          与能力边界查询
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 B_1 采用「第一约定」（B_1 = -1/2），且常量化到头文件里**：Bernoulli 数
 *      在文献里有两套约定——由生成函数 `x/(e^x-1) = Σ B_n x^n/n!` 导出的第一约定
 *      给出 `B_1 = -1/2`，而由 `x/(1-e^x) = Σ B_n x^n/n!`（等价于 `x·(-1)/(e^x-1)`）
 *      导出的第二约定给出 `B_1 = +1/2`。**两者只差 B_1 的一个符号**，其余 B_n
 *      完全相同 ⇒ 任何跨库传递 B_1 的地方若不写明约定，等于在传一个二值歧义。
 *      故本头把 B_1 的分子/分母写成**编译期常量**（`XM_BERNOULLI_B1_NUM` /
 *      `XM_BERNOULLI_B1_DEN`），调用方与测试可以**机读**地核对约定，而不是靠
 *      注释约定（注释约定必然漂移——这正是全仓 Bernoulli 三处副本口径不同的根因，
 *      26 篇 A-045）。
 *
 *      **R2 精确形态与 f64 视图是同一个数学量的两种载体，不是两份实现**：精确
 *      入口产出 `XmRational`（分子分母互素、分母恒正），f64 入口产出**同一次**
 *      精确计算结果的一次正确舍入除法。两者共享**同一条递推**与**同一个能力
 *      边界** ⇒ 不可能出现「精确值对、f64 值错」的半漂移状态。
 *
 *      **R3 能力边界可预知（先查后用）**：本层的**公共**精确值必须装进 L0-Arith 的
 *      `XmRational`（其分子/分母上限**恒为 64 位**——与 `XmBigInt` 的幅值上限
 *      （由 `XmBigInt_MaxBits` 报告）是**两个不同的上限**，不可混写）⇒ 存在一个
 *      **最大的可表示下标** `n_max`，超过它的 B_n 的分子装不进 `XmRational`。
 *      该下标由 `XmNumberTheory_BernoulliMaxIndex`
 *      **显式查询**给出（04 篇 §4.3 纪律 5 第 3 条的同一手法：把降级变成可预知
 *      的，而不是运行期意外），超界时两个入口返回 `XM_UNSUPPORTED`（表示能力
 *      边界，**不是**"算坏了"）。
 *
 *      **R4 f64 视图带误差界，且界的口径是「与数学真值之差」**：`XmErrBound` 按
 *      03 篇 §3.1 的语义给出**上界**；D-22 裁定的**有效上界 = max(abs, rel×|value|)**
 *      由调用方按该式取宽松者。界非零 ⇒ 本入口**不宣称**结果精确（03 篇 §3.1：
 *      上界为 0 的充要条件是"可判定为精确"）。唯独 B_n 恰为可精确表示的整数时
 *      （B_0 = 1、B_3 = B_5 = ... = 0）界为 0，此时结果**确实**精确。
 *
 *      **R5 本头不含任何 ζ / η / L 的求值入口**：05 篇 §4.4 纪律 15 与 §6 锚点 37
 *      规定 ζ/η/L 的**全部**数值档归 L7；本层只提供 Bernoulli 数这一**数论侧
 *      原语**（精确闭式 `ζ(1-n) = -B_n/n` 由调用方自行组合，不在本头）。
 *
 *      **R6 公共常量（B_2…B_16 的 f64 视图）是 D-30 rev2 ① 的替调形态**：
 *      Bernoulli 数的**唯一实现点归 L1**（28 篇 D-30），而消费方（L7 的
 *      `kBernoulli2[9]`、L6 的 Euler–Maclaurin 递推）历史上各抄了一份 ⇒ 漂移已经
 *      实际发生。实测（28 篇 D-30 rev2 记录）：L7 的 `kBernoulli2[9]` 前 8 项与本层
 *      f64 视图**逐位相同 8/8** ⇒ 替调形态取「**本层出公共编译期常量**、
 *      消费方引用」⇒ **零运行期开销、位级不变**；若改成运行期逐点调用，实测慢
 *      **971×**（热路径不可接受）⇒ **不采用运行时调用**。
 *      ⚠ 另两类副本**不替调**（它们**不是** Bernoulli 数本身）：`kBernoulliFact[21]`
 *      与两处 `kStirlingCoef` 是**派生系数**（B_{2k}/(2k)! 一类），`EulerMaclaurin.cpp`
 *      的 `BernoulliNumbers()` 是**算法内部量** ⇒ 详见 28 篇 D-30 rev2。
 *      **⚠ 2026-10-22 更新（28 篇 D-30 rev3 / 26 篇 A-068）**：L7 的 `kBernoulli2[9]`
 *      随其唯一消费者（L7 的 double Γ 阶梯，实测**零调用点**）**一并被删除**
 *      ⇒ ① 记为「**已消亡（比替调更彻底）**」⇒ **L7 内不再存在 Bernoulli 数的副本**
 *      ⇒ 本组常量**暂无仓内消费方**（它是**面向仓外调用方的公共 API**，本节全部内容
 *      依然有效）。**若将来 L7 出现需要 `B_{2k}` 本体（非派生系数）的消费点**
 *      ⇒ 该消费方**直接引用**本组常量（`XM_BERNOULLI_EVEN_F64_TABLE`）⇒
 *      **不得**再在 L7 建本地副本（D-13 单一实现点）。
 *
 *      **R7 公共常量里的数**不是**精确值**，也不自带误差界**：每一项都是**一次正确
 *      舍入除法**的结果（分子分母均可精确表示为 double ⇒ 只有那一次除法的舍入，误差
 *      来源仅 **E1**，03 篇 §3.2），因此它与 `XmNumberTheory_BernoulliF64` 的
 *      返回值**逐位相同**，但**误差上界非 0**（03 篇 §3.1：上界为 0 的充要条件是
 *      「可判定为精确」）⇒ 消费方若要上界，按 `XmNumberTheory_BernoulliF64` 的同
 *      口径取值（D-22 有效上界 = max(err.abs, err.rel × |value|)）⇒ **不得**把本
 *      组常量当精确值使用，也**不得**用它替代带 `XmErrBound` 的入口。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、arith/rational
 *  导出:   XM_BERNOULLI_B1_NUM、XM_BERNOULLI_B1_DEN、XmNumberTheory_BernoulliNum、
 *          XmNumberTheory_BernoulliF64、XmNumberTheory_BernoulliMaxIndex、
 *          XmNumberTheory_BernoulliB2/B4/B6/B8/B10/B12/B14/B16 与
 *          XM_BERNOULLI_EVEN_F64_TABLE（公共编译期常量，C++ 侧）
 *  不变量: 成功路径下 B_n 的分子分母互素且分母为正；B_{2k+1} = 0（k >= 1）；
 *          B_1 = -1/2（第一约定）；失败路径不改写任何出参；
 *          XmNumberTheory_BernoulliB{2,4,…,16} 恒等于同下标 B_n 的 f64 视图，
 *          且与 XmNumberTheory_BernoulliF64 的返回值**逐位相同**；
 *          XM_BERNOULLI_EVEN_F64_TABLE 的 8 项恰为上述 8 个常量（唯一真值源）
 *  线程:   immutable（无全局可变状态；输出句柄由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L1 数论第一批切片：Bernoulli 数原语，D-30 归位点）
 *      2026-10-22  rev2  新增**公共编译期常量**（B_2…B_16 的 f64 视图 + 表初值宏
 *                       XM_BERNOULLI_EVEN_F64_TABLE；D-30 rev2 ① 的替调形态）；
 *                       签名 / 稳定级 / 失败语义 / 数值语义 / 断言锚 五件套见该节
 *============================================================================*/
#ifndef XMATH_NUMBERTHEORY_BERNOULLI_H
#define XMATH_NUMBERTHEORY_BERNOULLI_H

#include "XMath/Core/Status.h"
#include "XMath/Core/Precision.h"
#include "XMath/Arith/Rational.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// B_1 的分子（**第一约定**：由 `x/(e^x-1)` 生成 ⇒ B_1 = -1/2）[STABLE]
/// @note 该常量是**机读**的约定载体：调用方与测试可直接核对，无需依赖注释。
#define XM_BERNOULLI_B1_NUM (-1)

/// B_1 的分母（**第一约定**：恒为 2）[STABLE]
#define XM_BERNOULLI_B1_DEN (2)

/**
 * @brief 取 Bernoulli 数 B_n 的**精确有理**形态。[STABLE]
 * @param[in]  n  下标（必须为非负整数；负数 ⇒ XM_BAD_PARAM）。
 * @param[out] out 新建的有理数句柄（调用方负责 `XmRational_Release`；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM n 为负或 out 为空。
 * @retval XM_UNSUPPORTED n 超出本构型的表示能力边界（见
 *         `XmNumberTheory_BernoulliMaxIndex`）：B_n 的分子装不进 `XmRational`。
 * @retval XM_OOM       内存分配失败（层内动态缓冲的申请失败）。
 * @note **约定**：B_1 = -1/2（第一约定，见 `XM_BERNOULLI_B1_NUM`）；B_0 = 1；
 *       B_{2k+1} = 0（k >= 1）。
 * @note **精确性**：结果恒为精确有理数（分子分母互素、分母为正），误差恒为 0 ⇒
 *       **不带** `XmErrBound` 出参（03 篇 §8 范式 1 对精确算术入口的例外）。
 * @note **可判定性**：结果恒**可判定为精确**（`XM_CERT_EXACT` 的语义）⇒ 精确
 *       类型入口**不引入** `XmCert` 出参（带上界/带证书在此都是伪信息；与
 *       `XmBigInt.h` 的 R2 同一手法）。
 * @note **算法**：由生成函数恒等式 `Σ_{k=0}^{n} C(n+1,k) B_k = 0`（n >= 1）导出的
 *       递推 `B_n = -(1/(n+1)) Σ_{k=0}^{n-1} C(n+1,k) B_k`；全程精确整数/有理
 *       运算，无任何舍入。
 * @see XmNumberTheory_BernoulliF64(), XmNumberTheory_BernoulliMaxIndex()
 */
XmStatus XmNumberTheory_BernoulliNum(int32_t n, XmRational* out);

/**
 * @brief 取 Bernoulli 数 B_n 的 **f64 视图**（一次正确舍入的除法 + 误差界）。[STABLE]
 * @param[in]  n     下标（必须为非负整数；负数 ⇒ XM_BAD_PARAM）。
 * @param[out] value 近似值（失败时不写）。
 * @param[out] err   误差界（**必填**出参；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM n 为负、value 为空或 err 为空。
 * @retval XM_UNSUPPORTED n 超出本构型的表示能力边界（与
 *         `XmNumberTheory_BernoulliNum` **逐点同一边界**：同一个 n 在两个入口上
 *         要么都成功、要么都 `XM_UNSUPPORTED`）。
 * @retval XM_OOM       内存分配失败（层内动态缓冲的申请失败）。
 * @note **误差语义**：`err` 是**上界**，语义为「与数学真值之差 ≤ 界」；调用方按
 *       D-22 的**有效上界 = max(err.abs, err.rel × |value|)** 取宽松者判定
 *       （**不得**只读 `err.abs` 当作总上界）。
 * @note **界的来源**：分子分母均可精确表示为 double 时，界取**一次正确舍入除法**
 *       的舍入上界（相对 2^-53）；否则取含两次整数→double 舍入的保守相对界
 *       4×2^-53。两者皆为**可复算**的常数，不含经验修正。
 * @note **误差来源分类**（03 篇 §3.2 的 E1–E6）：本入口只引入 **E1（舍入）**——
 *       分子/分母各自「整数→double」的舍入（仅在二者超出 2^53 时出现）与那一次
 *       除法的舍入；**无 E2（消去）**项（分子分母是精确整数，相减/相除不放大
 *       相对误差），**无 E3（迭代）**项（无迭代收敛判据），**无 E4（离散）**项
 *       （无离散化），**无 E5（舍入策略）**项（不依赖平台 libm），**无 E6（表示）**
 *       项（输入下标 `n` 是精确整数）。
 * @note **精确特例**：B_n 恰为可精确表示的整数时（含 B_0 = 1 与所有
 *       B_{2k+1} = 0），`err` 为 {0, 0}，此时结果**确实精确**（03 篇 §3.1）。
 * @note **边界口径的坑（逐点 ≠ 连续前缀）**：`XmNumberTheory_BernoulliMaxIndex`
 *       给的是**连续前缀**上界（本构型为 35），而两个入口的**逐点**可达集**不
 *       连续**——例如 `B_36` 装不下（分子超 int64）但 `B_38` 装得下 ⇒
 *       **`n > max_index` 不蕴含"必然失败"**，只有 `n ≤ max_index` 才保证成功。
 *       调用方若要"先查后用"，请用 `n ≤ max_index` 这一侧。
 * @note **不是** ζ/η/L 的求值入口（05 篇 §4.4 纪律 15）：本函数只给 B_n 本身。
 * @see XmNumberTheory_BernoulliNum()
 */
XmStatus XmNumberTheory_BernoulliF64(int32_t n, double* value, XmErrBound* err);

/**
 * @brief 查询本构型下**可精确表示**的最大 Bernoulli 下标。[STABLE]
 * @param[out] max_index 可精确表示的最大下标 n（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM max_index 为空。
 * @retval XM_OOM       内存分配失败（层内动态缓冲的申请失败）。
 * @note 该查询把「B_n 装不进 `XmRational`」这件事变成**调用前即可知**的常量
 *       （04 篇 §4.3 纪律 5 第 3 条的同一手法）⇒ 调用方可以在请求前判断会不会
 *       拿到 `XM_UNSUPPORTED`，而不必靠试错。
 * @note **口径是「连续前缀」**：返回值 `m` 的含义是「`B_0 … B_m` **全部**可精确
 *       表示」，**不是**「`B_m` 恰好可表示」——若某个下标先装不下，扫描即在此
 *       停止，其后即使能装下也不计入承诺（连续前缀比"逐点可表示"更强 ⇒ 调用方
 *       拿 `n ≤ m` 即可保证成功）。
 * @note 上界取决于 L0-Arith 的 `XmRational` 分子/分母上限（**恒为 64 位**），
 *       **不**取决于 `XmBigInt` 的幅值上限（由 `XmBigInt_MaxBits` 报告）；
 *       本函数
 *       **每次调用实测**而非查表 ⇒ 与 `XmNumberTheory_BernoulliNum` 的实际
 *       行为严格一致（不会出现"查表说行、实调用失败"的错位）。
 * @see XmNumberTheory_BernoulliNum()
 */
XmStatus XmNumberTheory_BernoulliMaxIndex(int32_t* max_index);

#ifdef __cplusplus
} /* extern "C" */
#endif

/* ───────────────────────────────────────────────────────────────────────────
 *  公共常量：B_2…B_16 的 f64 视图（D-30 rev2 ①）
 *
 *  **形态说明（为什么是「8 个标量 constexpr + 1 个表初值宏」，而不是一个
 *  `inline constexpr double T[8] = {…}`）**：
 *    ABI 快照工具（`tools/gates/abi.py`；23 篇 §5）能折叠**标量** constexpr 常量
 *    并给出十六进制位模式，但**不能折叠花括号列表** ⇒ 一个数组形式的表会被它
 *    记成一条「**解析缺口**」，而该工具**拒绝在存在缺口时写基线**（会把缺口
 *    固化成"已冻结"）⇒ 那会让这批**值**既进不了 G5 的位模式段、又挡住基线重
 *    生成。⇒ 故本表拆成：**8 个标量 constexpr 常量**（逐个可被折叠 ⇒ **逐值
 *    位模式进快照**）+ **1 个表初值宏**（消费方一行 materialize 出 `constexpr`
 *    数组：见 `XM_BERNOULLI_EVEN_F64_TABLE`）。
 *    **唯一真值源 = 那 8 个标量**（宏由它们拼成 ⇒ 不存在第二份值 ⇒ 不会漂移）。
 *    工具扩展（`fold_constant` 支持花括号列表）后，可**一行**换回
 *    `inline constexpr` 数组（形态与理由见 05 篇 §7.9.2）。
 *
 *  为什么用 `#ifdef __cplusplus` 包起来：公共头保留 C 兼容性是既有约定（每个头
 *  都用 `#ifdef __cplusplus` 包 `extern "C"`）⇒ 本节**不得**把 `Bernoulli.h`
 *  从"C 可包含"降级 ⇒ **C 消费方仍可包含本头并调用三个入口**；只是本节对它
 *  **不可见** ⇒ C 消费方需要 B_2…B_16 时请调 `XmNumberTheory_BernoulliF64`。
 * ──────────────────────────────────────────────────────────────────────── */

#ifdef __cplusplus

/**
 * @brief Bernoulli 数 **B_2, B_4, …, B_16** 的 **f64 视图**（8 个公共标量常量）。[STABLE]
 * @note **索引约定（机读）**：第 j 个常量（j = 0…7）依次是 **B_2, B_4, B_6, B_8,
 *       B_10, B_12, B_14, B_16** 的 f64 视图 ⇒ 想要**整表**的调用方用宏
 *       `XM_BERNOULLI_EVEN_F64_TABLE` 一行 materialize 出 `constexpr` 数组。
 * @note **数值语义**：每一项都是**一次正确舍入除法**的结果（分子分母均可精确
 *       表示为 double ⇒ 只发生那一次除法的舍入）⇒ 与 `XmNumberTheory_BernoulliF64`
 *       对同一下标的返回值**逐位相同**（断言锚见下）。
 * @note **误差来源分类**（03 篇 §3.2）：仅 **E1（舍入）**——分子/分母的
 *       「整数→double」在本节内**不发生**（分子分母均 ≤ 2^53，可精确表示）
 *       ⇒ 只有那一次除法的舍入；**无 E2（消去）/ E3（迭代）/ E4（离散）/
 *       E5（舍入策略）/ E6（表示）**。
 * @note ⚠ **这些数不是"精确值"**：本节**不携带** `XmErrBound` ⇒ 误差上界**非 0**
 *       （03 篇 §3.1：上界为 0 的充要条件是"可判定为精确"）⇒ 需要上界的调用方
 *       请用 `XmNumberTheory_BernoulliF64`（同口径：相对 ≤ 2^-53；D-22 有效上界
 *       = max(err.abs, err.rel × |value|)）⇒ **本节不得替代带误差界的入口**。
 * @note **失败语义**：**无** —— 编译期常量，**没有运行期调用、没有状态码、没有
 *       出参** ⇒ 22 篇 §3.1 的"失败不写出参"对本节**不适用**（无失败路径）。
 * @note **可复现性**（03 篇 §6）：常量 ⇒ 同一编译产物内**逐位相同**；数值由
 *       有理数的一次正确舍入除法唯一确定，不依赖平台 libm。
 * @note **断言锚**：`tests/Unit/NumberTheory/TestNumberTheoryBernoulli.cpp`
 *       （逐位相等断言：`std::bit_cast` 比对表项与 `XmNumberTheory_BernoulliF64`
 *       的返回值，8 项逐项相等）+ `tests/Unit/NumberTheory/TestNumberTheoryContract.cpp`
 *       （头面契约：本节在公共头里声明、逐个标了 `[STABLE]`、索引约定/失败语义/
 *       数值语义齐备）。
 * @see XmNumberTheory_BernoulliF64(), XmNumberTheory_BernoulliNum()
 */

/// B_2 的 f64 视图（1/6 的一次正确舍入）。[STABLE]
constexpr double XmNumberTheory_BernoulliB2 = 1.0 / 6.0;

/// B_4 的 f64 视图（-1/30 的一次正确舍入）。[STABLE]
constexpr double XmNumberTheory_BernoulliB4 = -1.0 / 30.0;

/// B_6 的 f64 视图（1/42 的一次正确舍入）。[STABLE]
constexpr double XmNumberTheory_BernoulliB6 = 1.0 / 42.0;

/// B_8 的 f64 视图（-1/30 的一次正确舍入）。[STABLE]
constexpr double XmNumberTheory_BernoulliB8 = -1.0 / 30.0;

/// B_10 的 f64 视图（5/66 的一次正确舍入）。[STABLE]
constexpr double XmNumberTheory_BernoulliB10 = 5.0 / 66.0;

/// B_12 的 f64 视图（-691/2730 的一次正确舍入）。[STABLE]
constexpr double XmNumberTheory_BernoulliB12 = -691.0 / 2730.0;

/// B_14 的 f64 视图（7/6 的一次正确舍入）。[STABLE]
constexpr double XmNumberTheory_BernoulliB14 = 7.0 / 6.0;

/// B_16 的 f64 视图（-3617/510 的一次正确舍入）。[STABLE]
constexpr double XmNumberTheory_BernoulliB16 = -3617.0 / 510.0;

/// B_2…B_16 的 f64 视图表初值（8 项；消费方一行 materialize：`constexpr double t[8] = XM_BERNOULLI_EVEN_F64_TABLE;`）。[STABLE]
#define XM_BERNOULLI_EVEN_F64_TABLE                          \
    {                                                         \
        XmNumberTheory_BernoulliB2, XmNumberTheory_BernoulliB4, \
        XmNumberTheory_BernoulliB6, XmNumberTheory_BernoulliB8, \
        XmNumberTheory_BernoulliB10, XmNumberTheory_BernoulliB12, \
        XmNumberTheory_BernoulliB14, XmNumberTheory_BernoulliB16   \
    }

#endif /* __cplusplus */

#endif /* XMATH_NUMBERTHEORY_BERNOULLI_H */
