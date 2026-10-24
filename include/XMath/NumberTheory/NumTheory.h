/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   NumTheory.h
 *  模块:   numtheory（L1 数论·多项式·有限域） / numtheory（数论原语）
 *  职责:   Dirichlet 特征（实字符）、精确闭式值 ζ(1-n) 与 L(1-n,χ)、整数级数
 *          展开与部分和工具的公共 ABI
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本头只出「数论侧原语」，不出 ζ/η/L 的数值求值**：05 篇 §4.4 纪律 15
 *      把 ζ / η / L 的**全部**数值档（f64 与任意精度）划归 L7 ⇒ 本层的不可替代性
 *      在于**非正整数处的精确闭式值**（ζ(0) = -1/2、ζ(-2) = 0 这类**可判定为精确**
 *      的有理数），而不是一个会慢慢逼近的浮点数 ⇒ 本头**零浮点出参**。
 *
 *      **R2 字符的语义边界划在「取值表」上，不划在「完全积性」上**：构造入口只校验
 *      「取值 ∈ {0,+1,-1}」与「表长 ≤ 模数」两件**机械可判**的事；在有限表上
 *      **完备判定**「该表是否来自一个完全积性的实 Dirichlet 字符」需要验证
 *      χ(mn) = χ(m)χ(n)、χ(-1)² = 1 等**无穷多**条件（有限表上不可完备判定）
 *      ⇒ 这条**语义责任在调用方** ⇒ 本头**如实写明**，不假装校验过。
 *
 *      **R3 精确型入口不带误差界、不带证书**：本头全部入口的输出恒为**精确有理数**
 *      或**整数下标**（误差恒为 0、可判定性恒为精确）⇒ 按 03 篇 §8 范式 1 的例外，
 *      带 `XmErrBound*` 是伪信息；带 `XmCert*` 同理（精确值没有可信度不确定性）。
 *
 *      **R4 失败不写出参，且不留半成品**：除 `XM_OVERFLOW`（两段式，只写需求数）
 *      之外的一切失败路径**不写**任何出参（22 篇 §3.1）⇒ 调用方可用哨兵值逐字节
 *      断言「出参未被碰过」；`XmDirichletChar` 句柄由本层分配、由调用方经
 *      `XmNumberTheory_CharRelease` 释放（本层**不**释放调用方原有的句柄）。
 *
 *      **R5 ζ(1-n) 的 n = 1 是唯一例外，且必须写明**：本层的 Bernoulli 数采用
 *      **第一约定**（B_1 = -1/2，见 `XM_BERNOULLI_B1_NUM`）⇒ 公式 ζ(1-n) = -B_n/n
 *      对 **n ≥ 2** 成立；对 n = 1 它给出 +1/2，而真值是 ζ(0) = **-1/2** ⇒ 本入口
 *      对 n = 1 **单独取 -1/2**（这正是「第二约定」下的 B_1）⇒ 调用方不必自己记
 *      这条例外，也不必自己去调和两套 B_1 约定。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、arith/rational
 *  导出:   XmDirichletChar、XmNumberTheory_CharNew、XmNumberTheory_CharRelease、
 *          XmNumberTheory_CharValue、XmNumberTheory_CharConvolve、
 *          XmNumberTheory_GeneralizedBernoulli、XmNumberTheory_ZetaClosedForm、
 *          XmNumberTheory_DirichletLClosedForm、XmNumberTheory_SumInversePower、
 *          XmNumberTheory_SumBlockBoundaries、XmNumberTheory_EulerMaclaurinTerms、
 *          XM_NUMBERTHEORY_CHAR_MAX_BERNULLI_INDEX、
 *          XM_NUMBERTHEORY_CHAR_MAX_CONDUCTOR、
 *          XM_NUMBERTHEORY_CHAR_MAX_CONVOLUTION_MODULUS、
 *          XM_NUMBERTHEORY_SUM_MAX_TERMS
 *  不变量: 成功路径下 `XmDirichletChar` 的取值表长度 ≤ 其模数；由
 *          `XmNumberTheory_CharNew` 构造的表取值恒 ∈ {0,+1,-1}；失败路径不改写
 *          任何出参（`XM_OVERFLOW` 除外，它只写需求数）；成功路径上
 *          `XmRational` 出参是**新建**句柄（调用方负责释放）
 *  线程:   immutable（无全局可变状态；句柄本身不作线程共享）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（L1 数论第三批切片：Dirichlet 特征 + 精确闭式值 +
 *                       整数级数工具；05 篇 §2.4 ② ③ 的公共面落地）
 *      2026-10-24  rev2  **include 守卫订正**：`XMATH_NUMBERTHEORY_NUMBERTHEORY_H`
 *                       → `XMATH_NUMBERTHEORY_NUMTHEORY_H`。首版误用了**伞头**
 *                       `NumberTheory.h` 的守卫名 ⇒ 两者**同名** ⇒ 伞头先
 *                       `#define`、后 `#include` 本头 ⇒ 本头的 `#ifndef` 恒假 ⇒
 *                       **本头的全部声明被静默吞掉**（下游只 include 伞头时拿不到
 *                       `XmDirichletChar` 与 10 个入口的声明）。被 plancheck 的
 *                       L014 抓出（05 篇 §7.13 缺陷 D23）。
 *                       本次**只改守卫名**，**不新增/不删除任何声明** ⇒ 公共 ABI 零漂移。
 *============================================================================*/
#ifndef XMATH_NUMBERTHEORY_NUMTHEORY_H
#define XMATH_NUMBERTHEORY_NUMTHEORY_H

#include "XMath/Core/Status.h"
#include "XMath/Arith/Rational.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 广义 Bernoulli 数 / 特征闭式值可用的**下标上界**（超出 ⇒ `XM_UNSUPPORTED`）[STABLE]
/// @note 这是**能力边界**（可预知，非缺陷）：B_{n,χ} 的分子/分母随 n 迅速增长，
///       超出 `XmRational` 的 64 位表示能力 ⇒ 返回 `XM_UNSUPPORTED` 而不是给出
///       一个错值。
#define XM_NUMBERTHEORY_CHAR_MAX_BERNULLI_INDEX (64)

/// 广义 Bernoulli 数 / 特征闭式值可用的**模数上界**（超出 ⇒ `XM_UNSUPPORTED`）[STABLE]
/// @note 计算代价随模数 f 与下标 n 增长（幂和 S_k 的规模是 f^(n+1)）⇒ 设硬界，
///       避免"悄悄变慢"（05 篇 §5 的能力边界纪律）。
#define XM_NUMBERTHEORY_CHAR_MAX_CONDUCTOR (4096)

/// Dirichlet 卷积可用的**模数（lcm）上界**（超出 ⇒ `XM_UNSUPPORTED`）[STABLE]
/// @note 卷积表的长度 = lcm(f₁, f₂) ⇒ 表规模与卷积代价都随它线性增长。
#define XM_NUMBERTHEORY_CHAR_MAX_CONVOLUTION_MODULUS (65536)

/// 精确幂级数求和可用的**项数上界**（超出 ⇒ `XM_UNSUPPORTED`）[STABLE]
/// @note Σ n^{-s} 的精确有理分母是各 n^s 的最小公倍数 ⇒ 其位数随区间长度增长
///       ⇒ 设硬界；超出时结果本就装不进 `XmRational`（64 位分子/分母）。
#define XM_NUMBERTHEORY_SUM_MAX_TERMS (1024)

/// 实 Dirichlet 特征句柄（**布局私有**，只经 `XmNumberTheory_Char*` 接口访问）[STABLE]
/// @note 语义：模 `f` 的**取值表**；`values[i]` 是 χ(i+1)，取值 ∈ {0,+1,-1}。
/// @note 句柄由 `XmNumberTheory_CharNew` / `XmNumberTheory_CharConvolve` 创建，
///       由 `XmNumberTheory_CharRelease` 释放（**调用方拥有**）。
typedef struct XmDirichletCharOpaque* XmDirichletChar;

/**
 * @brief 构造实 Dirichlet 特征的取值表句柄。[STABLE]
 * @param[in] conductor 模数 f（**必须 ≥ 1**；f = 1 表示平凡字符的模）。
 * @param[in] values    取值表（长度 = count；`values[i]` = χ(i+1)；count > 0 时
 *                      不得为空）。
 * @param[in] count     表长（**必须 ≥ 0 且 ≤ conductor**）。
 * @param[out] out      新建的句柄（调用方负责 `XmNumberTheory_CharRelease`；
 *                      失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空、conductor 为 0、count < 0、count > conductor，
 *                       或（count > 0 时）values 为空。
 * @retval XM_OOM       内存分配失败（句柄与取值表的申请失败）。
 * @note **取值规则（机读）**：设模数 f = conductor、表长 count，则对任意整数 n 令
 *       `idx = ((n - 1) mod f)`（取 [0, f) 内的非负余数）⇒ `χ(n) = values[idx]`
 *       （当 idx < count），否则 `χ(n) = 0`。
 * @note **周期性与平凡字符**：由上一条规则，χ(n + f) = χ(n) **自动**成立；f = 1 且
 *       count = 1、values[0] = 1 时即**平凡字符**（χ(n) = 1 对一切 n）。
 * @note **校验口径（只校验机械可判的两件事）**：本入口校验「取值 ∈ {0,+1,-1}」与
 *       「表长 ≤ 模数」；**不**校验**完全积性**（χ(mn) = χ(m)χ(n)）与 χ(-1) ∈ {±1}
 *       —— 在有限表上**完备判定**这两条需要验证无穷多条件，**不可判定**
 *       ⇒ 「这张表确实来自一个实 Dirichlet 字符」是**调用方的语义责任**。
 * @note **所有权**：成功时 `*out` 是**新建**句柄；本层**不**释放 `*out` 原先持有的
 *       句柄 ⇒ 复用同一变量前请先 `XmNumberTheory_CharRelease`（否则泄漏）。
 * @see XmNumberTheory_CharRelease(), XmNumberTheory_CharValue()
 */
XmStatus XmNumberTheory_CharNew(uint32_t conductor, const int32_t* values, int32_t count,
                                 XmDirichletChar* out);

/**
 * @brief 释放实 Dirichlet 特征句柄。[STABLE]
 * @param[in] chi 待释放句柄；传 NULL 时无操作（空指针安全）。
 * @return XmStatus 恒返回 XM_OK（释放失败无从表达，且不得吞错）。
 * @retval XM_OK 恒定成功 —— 本入口**无失败码**（空指针安全：传 NULL 即无操作）。
 * @note 句柄由本层分配与回收，调用方**不得**自行释放其内部资源。
 * @warning 释放后的句柄不得再被使用（悬垂句柄的使用是未定义行为）。
 * @see XmNumberTheory_CharNew()
 */
XmStatus XmNumberTheory_CharRelease(const XmDirichletChar chi);

/**
 * @brief 取字符在整数 n 处的值 χ(n)。[STABLE]
 * @param[in]  chi   字符句柄。
 * @param[in]  n     自变量（**任意整数**，含 0 与负数）。
 * @param[out] value χ(n)（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM chi 为空或 value 为空。
 * @note **取值规则**：见 `XmNumberTheory_CharNew` 的取值规则 ⇒ 结果只依赖 n mod f。
 * @note **取值范围**：由 `XmNumberTheory_CharNew` 构造的表，取值恒 ∈ {0,+1,-1}；
 *       由 `XmNumberTheory_CharConvolve` 构造的表取值是**除数和**（见该入口的说明）
 *       ⇒ 可能是绝对值大于 1 的整数。
 * @see XmNumberTheory_CharNew()
 */
XmStatus XmNumberTheory_CharValue(const XmDirichletChar chi, int64_t n, int32_t* value);

/**
 * @brief Dirichlet 卷积（**除数和**口径）。[STABLE]
 * @param[in]  a   左字符句柄。
 * @param[in]  b   右字符句柄。
 * @param[out] out **新建**的卷积表句柄（调用方负责 `XmNumberTheory_CharRelease`；
 *                  失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_UNSUPPORTED lcm(f_a, f_b) 超出
 *                  `XM_NUMBERTHEORY_CHAR_MAX_CONVOLUTION_MODULUS`（能力边界）。
 * @retval XM_OOM       内存分配失败（卷积表与句柄的申请失败）。
 * @note **定义**：`(χ₁ * χ₂)(n) = Σ_{d|n} χ₁(d)·χ₂(n/d)`（n ≥ 1，除数取**正**因子）。
 * @note **落表口径**：结果表的长度取 **L = lcm(f_a, f_b)**，第 i 项是
 *       `(χ₁ * χ₂)(i+1)` 的**逐点求值** ⇒ 交付的是「卷积函数在 [1, L] 上的采样表」。
 * @note ⚠ **卷积一般不是字符**：两个真字符的除数和**不必然**落在 {0,+1,-1}
 *       （反例：模 3 的两个非主字符自卷积在 n = 2 处为 -2）⇒ 输出表的取值**如实**
 *       是除数和（**不**钳位到 {0,+1,-1}——钳位就是说谎）；且该采样表**不保证**是
 *       模 L 的周期函数 ⇒ 调用方若需要一个**真字符**，须自行验证周期性/完全积性。
 * @note ★ **输出句柄被标记为「非实字符」**（2026-10-24 负责人复核订正）：除数和表
 *       **永远不是**实字符 ⇒ 输出句柄的内部 `real` 标记为 **0** ⇒ **只支持实字符**
 *       的入口（`XmNumberTheory_GeneralizedBernoulli` /
 *       `XmNumberTheory_DirichletLClosedForm`，以及 L7 的 `XmSpecial_DirichletL` /
 *       `XmSpecial_DirichletLClosedForm`）会把它**按非实字符拒绝**
 *       （`XM_UNSUPPORTED`）⇒ ⇒ **「拿除数和表当字符用」这条路被结构性地堵住了**
 *       （此前 `real` 被硬写成 1 ⇒ 那些守卫**不可达** ⇒ 会算出貌似合理的错值）。
 *       ★ **公共 API 签名不变 ⇒ ABI 零漂移**；输出表的**取值内容不变**。
 * @see XmNumberTheory_CharNew()
 */
XmStatus XmNumberTheory_CharConvolve(const XmDirichletChar a, const XmDirichletChar b,
                                      XmDirichletChar* out);

/**
 * @brief 取广义 Bernoulli 数 B_{n,χ}（精确有理）。[STABLE]
 * @param[in]  n    下标（**必须 ≥ 1**；n = 0 ⇒ XM_DOMAIN；n < 0 ⇒ XM_BAD_PARAM）。
 * @param[in]  chi  字符句柄（**必须是实字符**）。
 * @param[out] out  新建的有理数句柄（调用方负责 `XmRational_Release`；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空、chi 为空，或 n < 0。
 * @retval XM_DOMAIN    n = 0（闭式适用范围之外：公式含 1/n）。
 * @retval XM_UNSUPPORTED 字符**不是实字符**（本层只支持实字符）——★ **该分支可达**：
 *                  公共构造入口 `XmNumberTheory_CharNew` 只造实字符 ⇒ 唯一的可达路径是
 *                  **卷积句柄**（`XmNumberTheory_CharConvolve` 的输出被标记为非实字符）；
 *                  或下标超出
 *                  `XM_NUMBERTHEORY_CHAR_MAX_BERNULLI_INDEX`；或模数超出
 *                  `XM_NUMBERTHEORY_CHAR_MAX_CONDUCTOR`；或结果装不进 `XmRational`。
 * @retval XM_OOM       内存分配失败。
 * @note **公式（本实现所用的那一条）**：对**实**字符 χ（模 f）与 **n ≥ 1**，
 *       `B_{n,χ} = f^(n-1) · Σ_{a=1}^{f} χ(a) · B_n(a/f)`（B_n(x) 是 **Bernoulli
 *       多项式**，B_1(x) = x - 1/2）⇒ 展开为
 *       `B_{n,χ} = Σ_{j=0}^{n} C(n,j)·B_j·f^(j-1)·S_{n-j}`，其中
 *       `S_k = Σ_{a=1}^{f} χ(a)·a^k`（**幂和**，整数）⇒ 实现走**整数幂和 + 精确
 *       有理累加**，全程零浮点。
 * @note **适用前提（三条，缺一即公式不成立）**：① χ 是**实**字符（取值 ∈ {0,±1}）；
 *       ② n ≥ 1；③ f 是该字符的模数（取值表覆盖 1..f；未覆盖的项按 0 处理）。
 * @note **B_1 约定**：上式中的 B_j 取**第一约定**（B_1 = -1/2，与
 *       `XM_BERNOULLI_B1_NUM` 一致）⇒ 平凡字符（f = 1）下 B_{1,χ} = **+1/2**
 *       （= B_1(1)，即 Bernoulli **多项式**在 1 处的值）⇒ 它与普通 Bernoulli 数
 *       B_1 = -1/2 **差一个符号** ⇒ 这正是 L(0, χ₀) = -1/2 = ζ(0) 的来源。
 * @see XmNumberTheory_DirichletLClosedForm()
 */
XmStatus XmNumberTheory_GeneralizedBernoulli(int32_t n, const XmDirichletChar chi,
                                              XmRational* out);

/**
 * @brief 取 ζ 的**精确闭式值** ζ(1-n)（不是 ζ 的数值求值）。[STABLE]
 * @param[in]  n   下标（**必须 ≥ 1**；n = 0 ⇒ XM_DOMAIN；n < 0 ⇒ XM_BAD_PARAM）。
 * @param[out] out 新建的有理数句柄（调用方负责 `XmRational_Release`；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空，或 n < 0。
 * @retval XM_DOMAIN    n = 0（ζ(1) 是**极点**，不在闭式适用范围）。
 * @retval XM_UNSUPPORTED n 超出 `XmNumberTheory_BernoulliMaxIndex` 报告的能力边界。
 * @retval XM_OOM       内存分配失败。
 * @note **公式**：ζ(1-n) = **-B_n / n**（B_n 为本层的 Bernoulli 数，第一约定）。
 * @note ⚠ **n = 1 是唯一例外**：第一约定下 B_1 = -1/2 ⇒ 公式给出 +1/2，而真值是
 *       ζ(0) = **-1/2** ⇒ 本入口对 n = 1 **单独取 -1/2**（等价于在第二约定下用
 *       同一公式）⇒ 调用方不必自己调和两套 B_1 约定。
 * @note **下标上界取「连续前缀」口径**：上界由 `XmNumberTheory_BernoulliMaxIndex`
 *       报告（连续前缀）⇒ n 超出该上界一律 `XM_UNSUPPORTED`（**即便**个别更大的
 *       B_n 恰好装得下 ⇒ 本入口**不承诺**逐点可达 ⇒ 口径是「可预知优先」）。
 * @note **不是数值求值**：本入口给出的是**精确有理数**（误差恒为 0）⇒ 不带
 *       `XmErrBound`（03 篇 §8 范式 1 的例外）；ζ 的**数值档**全部归 L7（05 篇
 *       §4.4 纪律 15）。
 * @see XmNumberTheory_DirichletLClosedForm(), XmNumberTheory_BernoulliNum()
 */
XmStatus XmNumberTheory_ZetaClosedForm(int32_t n, XmRational* out);

/**
 * @brief 取实 Dirichlet L 函数的**精确闭式值** L(1-n, χ)（不是 L 的数值求值）。[STABLE]
 * @param[in]  chi  字符句柄（**必须是实字符**）。
 * @param[in]  n    下标（**必须 ≥ 1**；n = 0 ⇒ XM_DOMAIN；n < 0 ⇒ XM_BAD_PARAM）。
 * @param[out] out  新建的有理数句柄（调用方负责 `XmRational_Release`；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空、chi 为空，或 n < 0。
 * @retval XM_DOMAIN    n = 0（闭式适用范围之外：公式含 1/n）。
 * @retval XM_UNSUPPORTED 字符**不是实字符**（本层只支持实字符）——★ **该分支可达**
 *                  （路径同上：卷积句柄）；或下标/模数超出
 *                  能力边界；或结果装不进 `XmRational`。
 * @retval XM_OOM       内存分配失败。
 * @note **公式**：L(1-n, χ) = **-B_{n,χ} / n**（B_{n,χ} 见
 *       `XmNumberTheory_GeneralizedBernoulli`）⇒ 本入口与该入口**恒**满足
 *       `l = -b / n`（精确有理，分子分母逐位相等）。
 * @note **与 ζ 的关系**：对**平凡字符**（f = 1，χ(n) = 1），L(s, χ) = ζ(s) ⇒
 *       本入口与 `XmNumberTheory_ZetaClosedForm` **逐位相等**（含 n = 1 那一例：
 *       两者都给 -1/2）。
 * @note **不是数值求值**：输出恒为**精确有理数**（误差恒为 0）⇒ 不带
 *       `XmErrBound`；L 的**数值档**（任意精度与 f64）全部归 L7（05 篇 §4.4 纪律 15）。
 * @see XmNumberTheory_GeneralizedBernoulli(), XmNumberTheory_ZetaClosedForm()
 */
XmStatus XmNumberTheory_DirichletLClosedForm(const XmDirichletChar chi, int32_t n,
                                               XmRational* out);

/**
 * @brief 精确求整数幂级数的部分和 Σ_{n=n0}^{n1} n^{-s}。[STABLE]
 * @param[in]  s   指数（**必须 ≥ 0** 的整数；s < 0 ⇒ XM_BAD_PARAM）。
 * @param[in]  n0  区间左端（闭）。
 * @param[in]  n1  区间右端（闭）。
 * @param[out] out 新建的有理数句柄（调用方负责 `XmRational_Release`；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空，或 s < 0。
 * @retval XM_DOMAIN    求和区间含 n ≤ 0（0 的负次幂无定义）。
 * @retval XM_UNSUPPORTED 项数超出 `XM_NUMBERTHEORY_SUM_MAX_TERMS`；或结果装不进
 *                  `XmRational`（精确有理数的分母是各 n^s 的最小公倍数 ⇒ 区间一大
 *                  就装不下 ⇒ 这是**能力边界**，不是缺陷）。
 * @retval XM_OOM       内存分配失败。
 * @note **s = 0 的特例**：每项都是 1 ⇒ 结果恒为**项数**（精确整数）。
 * @note **空区间**：n0 > n1 ⇒ 结果恒为 **0**（精确整数 0/1）。
 * @note **全程零浮点**：s ≥ 0 整数 ⇒ 每项都是精确有理数 ⇒ 累加走整数幂与精确
 *       有理加法（先通分、末尾一次约分）⇒ 无任何舍入。
 * @see XmNumberTheory_SumBlockBoundaries(), XmNumberTheory_EulerMaclaurinTerms()
 */
XmStatus XmNumberTheory_SumInversePower(int32_t s, int64_t n0, int64_t n1, XmRational* out);

/**
 * @brief 给整数级数的分块边界（索引型，两段式）。[STABLE]
 * @param[in]  terms 求和项数 N（**必须 ≥ 0**）。
 * @param[in]  block 每块长度（**必须 ≥ 1**）。
 * @param[out] out   边界数组（长度 = 需求数；查询模式下**可为 NULL**）。
 * @param[in]  cap   缓冲容量（元素个数）；**0 = 查询模式**（只回需求数）。
 * @param[out] count 实际/所需元素个数（查询模式写需求数；`XM_OVERFLOW` 时写需求数；
 *                    其余失败路径不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM count 为空、terms < 0、block ≤ 0，或（cap > 0 时）out 为空。
 * @retval XM_OVERFLOW  容量不足（此时**只写** `*count` = 需求数，out 一个都不写）。
 * @retval XM_UNSUPPORTED 分块数超出可表示上限（能力边界，非值域外）。
 * @note **边界口径（机读）**：第 i 个边界是第 i 块的**右端点（不含）** ⇒
 *       `out[i] = min((i+1)·block, terms)`；块的左端点是 0（i = 0）或 `out[i-1]`；
 *       需求数 = `ceil(terms / block)`；`out[count-1] == terms` ⇒ **无缝、无重叠，
 *       末块可短**（terms 不是 block 的倍数时）。
 * @note **两段式用法**：先以 `cap = 0` 查询需求数，再以足够容量填充；`out` 的
 *       元素按**下标升序**排列 ⇒ 输出序列可复现（03 篇 §6）。
 * @see XmNumberTheory_SumInversePower()
 */
XmStatus XmNumberTheory_SumBlockBoundaries(int64_t terms, int64_t block, int64_t* out,
                                            int32_t cap, int32_t* count);

/**
 * @brief 取 Euler–Maclaurin 修正项 B_2, B_4, …, B_{2k}（精确有理）。[STABLE]
 * @param[in]  order 阶数 k（**必须 ≥ 0**；k = 0 ⇒ 无项，返回 XM_OK 且不写）。
 * @param[out] out   **新建**的 k 个有理数句柄数组（out[0] = B_2, out[1] = B_4, …,
 *                    out[k-1] = B_{2k}；每个都要由调用方 `XmRational_Release`）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM order < 0，或（order ≥ 1 时）out 为空。
 * @retval XM_UNSUPPORTED 2·order 超出 `XmNumberTheory_BernoulliMaxIndex` 报告的
 *                  能力边界（B_{2k} 装不进 `XmRational`）。
 * @retval XM_OOM       内存分配失败。
 * @note **与公共 Bernoulli 入口逐位相同**：out[j-1] 与
 *       `XmNumberTheory_BernoulliNum(2j)` 的返回值**逐位相等**（同一份实现点 ⇒
 *       不存在「两处各抄一份」的漂移面）。
 * @note **失败不写半成品**：任何一项失败 ⇒ **一个都不写**（out 保持调用前的值）
 *       ⇒ 调用方可用哨兵值逐字节断言。
 * @note **下标上界取「连续前缀」口径**：与 `XmNumberTheory_ZetaClosedForm` 同款
 *       （可预知优先 ⇒ 不承诺逐点可达）。
 * @see XmNumberTheory_BernoulliNum(), XmNumberTheory_SumInversePower()
 */
XmStatus XmNumberTheory_EulerMaclaurinTerms(int32_t order, XmRational* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_NUMBERTHEORY_NUMTHEORY_H */
