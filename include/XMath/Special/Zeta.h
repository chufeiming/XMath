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
 *      ★ **2026-10-24 订正（R2 的前提已部分兑现）**：L1 的 Dirichlet 字符算术
 *      （`XmNumberTheory_CharNew / _CharValue`）与精确闭式值入口已落地 ⇒
 *      **Dirichlet L 的 f64 数值入口**（`XmSpecial_DirichletL`）本批落地（见 R4）。
 *      ★ **2026-10-24 rev4 再订正（R2 的前提已全部兑现 ⇒ "不提供"承诺终止）**：
 *      L1 的**精确闭式值原语**（`XmNumberTheory_ZetaClosedForm` /
 *      `XmNumberTheory_DirichletLClosedForm`）已落地并通过独立复验 ⇒ ⇒
 *      **ζ / L 的精确闭式数值入口**（`XmSpecial_ZetaClosedForm` /
 *      `XmSpecial_DirichletLClosedForm`）**本批提供**（见 R5）⇒ ⇒ **R2 对它们的
 *      "不提供"承诺自本版起终止**。
 *      ⇛ **原句保留在案（不删除）**：「但 **ζ / L 的精确闭式数值入口**
 *      （`XmSpecial_ZetaClosedForm` / `XmSpecial_DirichletLClosedForm`）**仍未提供**
 *      ⇒ R2 对它们的"不提供"承诺**依然有效**」—— 该句描述的是 **rev3 当时的状态**，
 *      已由上面的 rev4 再订正**终止**（01 篇 §9 第 5 条：阴性结论也要占位 +
 *      诚实登记；历史不删，只标注终止）。
 *
 *      **R3 加速路径的截断不可证**：ζ/η 的 f64 档走 eta 变换 + 加速求和，其截断
 *      余项**不可证** ⇒ 认证级别只能是 XM_CERT_UNVERIFIED（11 篇 §4.17）。
 *
 *      **R4 Dirichlet L 的 f64 数值入口（R2 的前提兑现后的第一个 L7→L1 消费点）**：
 *      `L(s, χ) = Σ_{n≥1} χ(n)·n^{−s}`（**实**字符）。**数值实现归 L7**（D-13），
 *      **字符取值归 L1**（`XmNumberTheory_CharValue`）⇒ L7 **不重复实现** L1 的字符
 *      算术（单一实现点原则，05 篇 §4.4）。路径 = **按字符周期分组的 Euler–Maclaurin**
 *      （每组 = 一个 Hurwitz 型 ζ 的尾和），全程 **DD**（与 ζ 族同款内核）。
 *      **定义域取 `s > 0 且 s ≠ 1`**：`s ≤ 0` 的**解析延拓**（函数方程 + 根号）
 *      与 `s = 1` 的**可去奇点极限**（非主字符处 L(1,χ) 有限）**本版未实现** ⇒
 *      返回 `XM_UNSUPPORTED` / `XM_DOMAIN`，**不返回 OK**（22 篇 §3.1）。
 *
 *      **R5 精确型入口（ζ(1−n) 与 L(1−n,χ) 的**精确闭式值**）—— L7 → L1 的第二个
 *      消费点**：输出恒为**精确有理数**（`XmRational`）⇒ **误差恒为 0** ⇒ 按 03 篇
 *      §8 范式 1 的例外**不带** `XmErrBound` 出参；精确值没有可信度不确定性 ⇒
 *      同样**不带** `XmCert`（**这是契约的有意取舍**：精确性由"输出为精确有理数"
 *      承载，见 11 篇 §4.17 的「精确型入口」行）。
 *      **单一实现点**：两个入口**只做委托转发**给 L1 的
 *      `XmNumberTheory_ZetaClosedForm` / `XmNumberTheory_DirichletLClosedForm`
 *      ⇒ L7 **不重复实现** Bernoulli 数 / 广义 Bernoulli 数 / 字符算术
 *      （05 篇 §4.4 纪律 15 / D-13）⇒ 失败码亦**原样透传** L1（不新造、不改写）。
 *      ★ **2026-10-24 rev5 订正（跨层联动，负责人复核时定位）**：L1 的
 *      `XmNumberTheory_CharConvolve` 原先把**除数和表**标成**实字符**（`real = 1`）
 *      ⇒ L1 与 L7 的「不是实字符 ⇒ XM_UNSUPPORTED」守卫**当时结构性不可达** ⇒ 会拿
 *      除数和表**当字符**算出**貌似合理的错值**；**2026-10-24 负责人复核时在 L1
 *      路权内修复**（`real` 改为 0；**公共 API 签名不变 ⇒ ABI 零漂移**；取值表内容
 *      **不变**，仍如实承载除数和、不钳位）⇒ ⇒ 该守卫**现在可达** ⇒ ⇒ **本层不需要、
 *      也不得**自行加值域扫描（单一实现点原则）⇒ ⇒ **L7 闭式入口的"失败码原样透传"
 *      因此同时意味着"卷积句柄 ⇒ XM_UNSUPPORTED"**。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、core/status（XmStatus）、
 *          numbertheory/numtheory（XmDirichletChar —— L1 的字符句柄与取值原语）
 *          arith/rational（XmRational —— 精确有理数句柄；rev4 的精确型入口新增，
 *          经 numbertheory/numtheory 的公共面带入）
 *  导出:   XmSpecial_Zeta、XmSpecial_Eta、XmSpecial_RiemannSiegelZ、
 *          XmSpecial_DirichletL
 *          （rev4 新增）XmSpecial_ZetaClosedForm、XmSpecial_DirichletLClosedForm
 *  不变量: 同一输入两次调用给出逐位相同的结果与误差界
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：ζ 族公共契约）
 *      2026-10-21  rev2  **Riemann–Siegel Z 的精度档撤除"≤ 8 ulp"**：实测
 *                      （MPFR 2048 位参照逐点对账）绝对误差 ≤ 1.1e−14
 *                      （t ∈ [4.5, 42]），误差随 t 增长 ⇒ 本族改为**按 t 分段
 *                      的绝对误差档**，并写明自报界是**最坏情形**上界。
 *      2026-10-24  rev3  **新增 `XmSpecial_DirichletL`**（实字符 Dirichlet L 的
 *                      f64 数值入口，R4）：公共面**纯新增**（既有声明一字未动）⇒
 *                      新增对 L1 公共头的依赖（`XmDirichletChar`）。
 *      2026-10-24  rev4  **新增 `XmSpecial_ZetaClosedForm` /
 *                      `XmSpecial_DirichletLClosedForm`**（R5：ζ(1−n) 与
 *                      L(1−n,χ) 的**精确闭式值**入口）：公共面**纯新增**
 *                      （既有声明一字未动）⇒ R2 的"不提供"承诺**就此终止**
 *                      （R2 段原句保留在案并标注终止，01 篇 §9 第 5 条）⇒
 *                      精确型入口**不带** `XmErrBound`、**不带** `XmCert`
 *                      （03 篇 §8 范式 1 的例外；11 篇 §4.17）。
 *      2026-10-24  rev5  **订正 `XmSpecial_DirichletLClosedForm` 的「不是实字符」段**
 *                      （跨层联动）：L1 的 `XmNumberTheory_CharConvolve` 已把**除数和表**
 *                      标记为**非实字符**（`real = 0`；**公共 API 不变 ⇒ ABI 零漂移**）
 *                      ⇒ L1 与 L7 的「不是实字符 ⇒ XM_UNSUPPORTED」守卫**现在可达**
 *                      ⇒ 本入口**照 L1 原样透传** ⇒ **卷积句柄 ⇒ XM_UNSUPPORTED**
 *                      （**不**再"按除数和表算出貌似合理的错值"）⇒ ⇒ 旧段落**原句
 *                      保留在案并标注终止**（01 篇 §9 第 5 条）⇒ 另**如实登记** f64
 *                      入口的**已知局限**：公共面**无法**查询句柄的 `real` 标记 ⇒ f64
 *                      入口的守卫是**取值域**判定 ⇒ 取值恰好都在 {0,±1} 的除数和表
 *                      仍可能被它接受 ⇒ **闭式入口更严格**。
 *      2026-10-25  rev6  **补登记 3 条 `[EVOLVING]` 的取级理由与冻结条件**
 *                      （26 篇 V1-008 契约订正；23 篇 §3 五件套第 2 件「稳定级」）：
 *                      `XmSpecial_DirichletL` / `XmSpecial_ZetaClosedForm` /
 *                      `XmSpecial_DirichletLClosedForm` 三条入口的 `@note` 各写明
 *                      ① 当前为何不能冻结（新入口 + 定义域刻意受限 + 截断项不可证 /
 *                      上界由 L1 能力边界决定 / 「实字符」判定与 f64 入口的不对称尚未
 *                      裁定）、② 冻结条件（可判定的事件：L1 的能力边界与表示上界
 *                      定稿、截断余项给出可证上界、不对称被裁定 ⇒ 随**负责人统一
 *                      重生成 ABI 基线**改标 `[STABLE]`）⇒ **只改注释 ⇒ 公共 API
 *                      签名与 ABI 零漂移**。
 *============================================================================*/
#ifndef XMATH_SPECIAL_ZETA_H
#define XMATH_SPECIAL_ZETA_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/NumTheory.h"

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
 * @retval XM_DOMAIN     s = 1（**极点**，值不存在），或 s = ±Inf（**值域外**）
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
 * @retval XM_DOMAIN     s = ±Inf（**值域外**：η 在实轴上对 ±Inf 无定义）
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
 * @retval XM_DOMAIN     t ≤ 0（**含 t = 0 的极点**），或 t = ±Inf（**值域外**）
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

/**
 * @brief 实 Dirichlet L 函数 `L(s, χ) = Σ_{n≥1} χ(n)·n^{−s}` 的 f64 数值求值。[EVOLVING]
 * @param[in]  chi   实 Dirichlet 字符句柄（**取值必须 ∈ {0,+1,−1}**；公共构造入口
 *                   `XmNumberTheory_CharNew` 只接受 {0,+1,−1}；而
 *                   `XmNumberTheory_CharConvolve` 的输出是**除数和表** ⇒ **不是字符**
 *                   ⇒ 本入口的守卫是**取值域**判定 ⇒ 只拦**取值越界**的那种，
 *                   见下方「已知局限」）
 * @param[in]  s     自变量（**s > 0 且 s ≠ 1**）
 * @param[out] value 函数值（成功时写入；失败时不写）
 * @param[out] err   误差界（成功时写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  出参为空指针，或 chi 为空，或入参含 NaN
 * @retval XM_DOMAIN     s = ±Inf；s = 1（**主字符在此有极点**，值不存在）
 * @retval XM_UNSUPPORTED s ≤ 0（**解析延拓未实现**）；或 s > 50（**超自研 exp 核的
 *                       适用区间**，该核保证 abs(x) ≤ 700）；或字符**不是实字符**
 *                       （**取值域**判定：取值越出 {0,+1,−1}，如卷积句柄）；或字符的
 *                       **周期超出能力边界**（> 4096）
 * @retval XM_NUMERIC    中间量或结果**非有限**（数值路径的最终守卫）
 * @note **路径**：按**字符周期**分组（`L(s,χ) = p^{−s}·Σ_{r=1}^{p} χ(r)·ζ(s, r/p)`）
 *       后对每组做 **Euler–Maclaurin**（主和 + 修正项），全程 **DD** ⇒ 与 ζ 族同款
 *       内核；**字符取值走 L1 的 `XmNumberTheory_CharValue`** ⇒ L7 **不重复实现**
 *       L1 的字符算术（单一实现点原则，05 篇 §4.4 / D-13）。
 * @note **定义域边界（写进契约）**：本入口**只覆盖 `s > 0 且 s ≠ 1`**。
 *       ① `s ≤ 0` 需要**解析延拓**（函数方程 + Gauss 根号），**本版未实现** ⇒
 *          `XM_UNSUPPORTED`（**不返回 OK**、不返回 ±inf）；
 *       ② `s = 1` 对**主字符**是**极点** ⇒ `XM_DOMAIN`；对**非主字符** L(1,χ)
 *          有限，但那是**可去奇点的极限值**，本版未实现 ⇒ 一律 `XM_DOMAIN`
 *          （**保守**：不承诺做不到的）。
 * @note **不是实字符的守卫（本入口守「取值域」）**：公共构造入口
 *       `XmNumberTheory_CharNew` 只接受 {0,+1,−1} ⇒ 它造出的句柄**都是实字符**；
 *       但公共面另有**卷积入口** `XmNumberTheory_CharConvolve`，其输出是**除数和表**
 *       ⇒ **从来不是**字符 ⇒ 本入口以「**取值越出 {0,+1,−1} ⇒ 不是实字符 ⇒
 *       `XM_UNSUPPORTED`**」作为**可达**的等价守卫（可拦住**取值越界**的除数和表）。
 * @note ⚠ **作废的旧结论（照录在案，01 篇 §9 第 5 条：历史不删、只标注终止）**：
 *       ~~**复字符在公共面上不可构造**（结构性不可达）~~ —— 该句**只对公共构造入口
 *       `XmNumberTheory_CharNew` 成立** ⇒ 但公共面还有**卷积入口** ⇒ ⇒ **「不是实字符
 *       ⇒ `XM_UNSUPPORTED`」在公共面上是可达的**（**可达路径 = 卷积句柄**）⇒ ★ 该旧句
 *       **自 2026-10-24 复核起作废**，**不再以有效结论的身份存在**。
 * @note ⚠ **已知局限（如实登记，01 篇 §9 第 8 条）**：公共面**没有**查询句柄「是否
 *       实字符」的接口（`XmNumberTheory_CharValue` 只给取值）⇒ 本入口的守卫是
 *       **取值域**判定、**不是**来源标记判定 ⇒ 一张**取值恰好都落在 {0,+1,−1}** 的
 *       **除数和表**（卷积句柄）仍可能被本入口**接受** ⇒ ★ 与闭式入口
 *       （`XmSpecial_DirichletLClosedForm`）**不对称**：后者走 L1 的**来源标记**
 *       （句柄的内部 `real` 标记）⇒ **一律拒绝**卷积句柄 ⇒ ⇒ **闭式入口更严格**。
 * @note **误差界口径**：`abs` 与 `rel` **各自独立**是上界（03 篇 §3.1）——
 *       `|真值 − 值| ≤ abs` **或** `|真值 − 值| ≤ rel·|值|` ⇒ 调用方按 **D-22**
 *       **取宽松者**：**有效上界 = max(abs, rel·|值|)**。
 * @note **精度档（按 s 分段；本族不承诺 ULP 档）**：良态区（`s ≥ 2` 且远离
 *       `s = 1`）实测相对误差 **≤ 4e−16**（≤ 2 ULP）；靠近 `s = 1` 时按**条件数**
 *       放大（`|s−1|` 越小 ⇒ 极点项与主和相消越甚 ⇒ 相对误差按 `1/|s−1|` 放大）。
 *       **自报界是上界**（含条件数放大项），实测误差恒落在界内。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本入口是**新入口**，且**定义域是刻意受限**的
 *       （只覆盖 `s > 0` 且 `s ≠ 1`：`s ≤ 0` 的**解析延拓**与 `s = 1` 的**可去奇点
 *       极限**都尚未实现）；更关键的是**截断项不可证** —— 自报界里的截断余项按
 *       **经验因子**放大、**未给出可证上界** ⇒ 界覆盖只是**实测**结论（96 点比值
 *       ≤ 0.200）、**不是**证明（11 篇 §4.11.7「未覆盖」第 5 条）⇒ ⇒ 本入口的
 *       **定义域边界**与**误差界的可证性**都还会变 ⇒ 冻结即冻结住一个还会变的契约；
 *       ② **冻结条件**——`s ≤ 0` 的解析延拓与 `s = 1` 的可去奇点极限**落地**（或
 *       由负责人明确裁定**永不**支持并把该边界写死）**且** 截断余项给出**可证上界**
 *       （不再依赖经验因子 ⇒ 界覆盖由实测升级为证明）**且** 满足以上两条后公共面
 *       在一次 ABI 基线重生成中保持不变 ⇒ 随**负责人统一重生成 ABI 基线**（06 篇
 *       §2.1 的「首版统一标 `[EVOLVING]`」先例）再改标 `[STABLE]`。
 * @warning 失败路径**不写** `value` 与 `err`（22 篇 §3.1）。
 * @see XmNumberTheory_CharNew(), XmSpecial_Zeta()
 */
XmStatus XmSpecial_DirichletL(const XmDirichletChar chi, double s, double* value, XmErrBound* err);

/**
 * @brief 取 ζ 的**精确闭式值** ζ(1−n)（**不是** ζ 的数值求值）。[EVOLVING]
 * @param[in]  n   下标（**必须 ≥ 1**；n = 0 ⇒ XM_DOMAIN；n < 0 ⇒ XM_BAD_PARAM）。
 * @param[out] out 新建的有理数句柄（调用方负责 `XmRational_Release`；失败时不写）。
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  out 为空，或 n < 0。
 * @retval XM_DOMAIN     n = 0（ζ(1) 是**极点**，值不存在）。
 * @retval XM_UNSUPPORTED n 超出 `XmNumberTheory_BernoulliMaxIndex` 报告的能力边界
 *                       （**连续前缀**口径）；或结果装不进 `XmRational`（分子/分母
 *                       各超 64 位）。
 * @retval XM_OOM        内存分配失败。
 * @note **公式**：ζ(1−n) = **−B_n / n**（B_n 取 **L1 的 Bernoulli 数**，第一约定）。
 * @note ⚠ **n = 1 是唯一例外**：第一约定下 B_1 = −1/2 ⇒ 公式给出 +1/2，而真值是
 *       ζ(0) = **−1/2** ⇒ 本入口对 n = 1 **单独取 −1/2** ⇒ 调用方不必自己调和
 *       两套 B_1 约定。
 * @note **单一实现点（05 篇 §4.4 纪律 15 / D-13）**：本入口**只做委托转发**给 L1 的
 *       `XmNumberTheory_ZetaClosedForm` ⇒ L7 **不重复实现** Bernoulli 数
 *       （B_n 的**数值档**归 L7，而**精确闭式**那一半在 L1）；失败码亦**原样透传**
 *       L1（不新造、不改写、不吞掉）。
 * @note **数值语义**：输出恒为**精确有理数**（分子分母互素、分母为正）⇒ **误差恒为
 *       0** ⇒ 按 03 篇 §8 范式 1 的例外**不带** `XmErrBound` 出参；精确值没有可信度
 *       不确定性 ⇒ 本入口**不返回** `XmCert`（**契约的有意取舍**：精确性由"输出为
 *       精确有理数"承载，见 11 篇 §4.17 的「精确型入口」行）。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本入口是**新入口**，且**定义域是刻意受限**的
 *       （`n ≥ 1`；上界**由 L1 的能力边界决定**，即 `XmNumberTheory_BernoulliMaxIndex`
 *       报告的**连续前缀**口径）；而"精确"这一语义的**承载物**是 `XmRational` 的
 *       **64 位分子 / 分母**表示（`XmRational_MaxBits` 报告）⇒ ⇒ **L1 的 Bernoulli
 *       数能力边界**与**精确表示的上界**一旦调整，本入口的定义域与可表达范围就跟着
 *       变 ⇒ 冻结即冻结住一个还会变的契约（11 篇 §4.11.8「未覆盖」第 4 条）；
 *       ② **冻结条件**——L1 的 Bernoulli 数能力边界（`XmNumberTheory_BernoulliMaxIndex`
 *       的下标上界与**连续前缀**口径）**定稿**（不再随 Bernoulli 数表的扩展而变）
 *       **且** `XmRational` 的精确表示上界（`XmRational_MaxBits`）**定稿**
 *       ⇒ 随**负责人统一重生成 ABI 基线**（06 篇 §2.1 的「首版统一标 `[EVOLVING]`」
 *       先例）再改标 `[STABLE]`。
 * @warning 失败路径**不写** `out`（22 篇 §3.1 / 03 篇 §3.3）⇒ `*out` 保持调用方
 *          传入的原值。
 * @see XmNumberTheory_ZetaClosedForm(), XmRational_Release(),
 *      XmSpecial_DirichletLClosedForm()
 */
XmStatus XmSpecial_ZetaClosedForm(int32_t n, XmRational* out);

/**
 * @brief 取实 Dirichlet L 函数的**精确闭式值** L(1−n, χ)（**不是** L 的数值
 *        求值）。[EVOLVING]
 * @param[in]  chi  字符句柄（**必须是实字符**：取值 ∈ {0,+1,−1}）。
 * @param[in]  n    下标（**必须 ≥ 1**；n = 0 ⇒ XM_DOMAIN；n < 0 ⇒ XM_BAD_PARAM）。
 * @param[out] out  新建的有理数句柄（调用方负责 `XmRational_Release`；失败时不写）。
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  out 为空、chi 为空，或 n < 0。
 * @retval XM_DOMAIN     n = 0（闭式适用范围之外：公式含 1/n）。
 * @retval XM_UNSUPPORTED 字符句柄**不是实字符**（L1 只支持实字符；**含**
 *                       `XmNumberTheory_CharConvolve` 造的**除数和表**句柄 ⇒
 *                       L1 判其来源标记 `real = 0`）；或 n 超出
 *                       `XM_NUMBERTHEORY_CHAR_MAX_BERNULLI_INDEX`、模数超出
 *                       `XM_NUMBERTHEORY_CHAR_MAX_CONDUCTOR`；或结果装不进
 *                       `XmRational`。
 * @retval XM_OOM        内存分配失败。
 * @note **公式**：L(1−n, χ) = **−B_{n,χ} / n**（B_{n,χ} 为**广义 Bernoulli 数**）。
 * @note **与 ζ 的关系**：对**平凡字符**（f = 1，χ(n) = 1）L(s, χ) = ζ(s) ⇒ 本入口
 *       与 `XmSpecial_ZetaClosedForm` **逐位相等**（含 n = 1 那一例：两者都给
 *       −1/2）。
 * @note **单一实现点（05 篇 §4.4 纪律 15 / D-13）**：本入口**只做委托转发**给 L1 的
 *       `XmNumberTheory_DirichletLClosedForm` ⇒ L7 **不重复实现**字符算术与广义
 *       Bernoulli 数；失败码亦**原样透传** L1（不新造、不改写、不吞掉）。
 * @note **数值语义**：输出恒为**精确有理数** ⇒ **误差恒为 0** ⇒ 不带
 *       `XmErrBound` 出参（03 篇 §8 范式 1 的例外）；精确值没有可信度不确定性 ⇒
 *       本入口**不返回** `XmCert`（**契约的有意取舍**：精确性由"输出为精确有理数"
 *       承载，见 11 篇 §4.17 的「精确型入口」行）。
 * @note **字符句柄的所有权**：L7 **只读消费**调用方传入的句柄，**不释放、不缓存**
 *       ⇒ 生命周期由调用方负责（11 篇 §5）。
 * @note ★ **"不是实字符 ⇒ XM_UNSUPPORTED"守卫现在可达**（2026-10-24 rev5 订正）：L1 的
 *       字符构造入口有两个、**语义不同**：① `XmNumberTheory_CharNew` 造的是**实字符**
 *       （`real = 1`，取值必须 ∈ {0,+1,−1}）；② `XmNumberTheory_CharConvolve` 造的是
 *       **除数和表**（取值是 `Σ_{d|n} χ₁(d)·χ₂(n/d)`，**可越出** {0,+1,−1}）⇒ 它
 *       **从来不是**字符 ⇒ L1 已把该输出句柄标记为**非实字符**（`real = 0`）⇒
 *       ⇒ **L1 的「不是实字符 ⇒ XM_UNSUPPORTED」守卫因此可达** ⇒ 本入口**照 L1 的
 *       语义原样透传**（单一实现点原则，**不**自行加值域扫描）⇒ ★ **传入卷积句柄
 *       ⇒ XM_UNSUPPORTED，且失败路径不写 `*out`**。
 * @note ⚠ **历史事实保留在案**（01 篇 §9 第 5 条：阴性结论也要占位、历史不删只标注）：
 *       **2026-10-24 之前**，L1 的 `XmNumberTheory_CharConvolve` 把**除数和表**错标成
 *       **实字符**（`real = 1`）⇒ 上述守卫**当时结构性不可达** ⇒ 会拿除数和表**当字符**
 *       算出**貌似合理的错值**（例：模 5 的非主字符自卷积在 n = 2 处取值 −2，已超出
 *       {0,+1,−1}）⇒ ★ **该缺口已在 L1 路权内修复**（`real` 改为 0；**公共 API 签名
 *       不变 ⇒ ABI 零漂移**；取值表内容**不变**，仍如实承载除数和、不钳位）⇒ ⇒
 *       **本入口的"原样透传"语义自该修复起即等价于"拒绝不是实字符的句柄"**。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本入口是**新入口**，且**定义域是刻意受限**的
 *       （`n ≥ 1`；上界**由 L1 的能力边界决定**，即
 *       `XM_NUMBERTHEORY_CHAR_MAX_BERNULLI_INDEX` 与
 *       `XM_NUMBERTHEORY_CHAR_MAX_CONDUCTOR`）；而"字符必须是**实字符**"这一守卫
 *       **走 L1 的来源标记**（句柄的 `real` 位）⇒ ⇒ **L1 的字符构造入口语义**
 *       （`XmNumberTheory_CharNew` 造实字符 vs `XmNumberTheory_CharConvolve` 造除数
 *       和表）一旦调整，本入口的**可接受输入集合**就跟着变；且本入口与 §4.11.7 的
 *       f64 入口在"不是实字符"的判定上**已知不对称**（f64 入口守**取值域**、本入口
 *       守**来源标记** ⇒ 闭式入口更严格，11 篇 §4.11.8「未覆盖」第 2 条）⇒ ⇒ 该
 *       不对称的**最终口径**尚未裁定 ⇒ 冻结即冻结住一个还会变的契约；
 *       ② **冻结条件**——L1 的**字符构造入口语义**与**能力边界**
 *       （`XM_NUMBERTHEORY_CHAR_MAX_BERNULLI_INDEX` /
 *       `XM_NUMBERTHEORY_CHAR_MAX_CONDUCTOR`）**定稿** **且** 「实字符」判定与
 *       §4.11.7 的 f64 入口之间的**不对称**被负责人裁定（收敛成同一口径、或明确
 *       保留为两层**不同**的契约并写死）⇒ 随**负责人统一重生成 ABI 基线**（06 篇
 *       §2.1 的「首版统一标 `[EVOLVING]`」先例）再改标 `[STABLE]`。
 * @warning 失败路径**不写** `out`（22 篇 §3.1 / 03 篇 §3.3）⇒ `*out` 保持调用方
 *          传入的原值。
 * @see XmNumberTheory_DirichletLClosedForm(), XmRational_Release(),
 *      XmSpecial_ZetaClosedForm()
 */
XmStatus XmSpecial_DirichletLClosedForm(const XmDirichletChar chi, int32_t n, XmRational* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPECIAL_ZETA_H */
