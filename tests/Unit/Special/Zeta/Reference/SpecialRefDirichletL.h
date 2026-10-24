/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SpecialRefDirichletL.h
 *  模块:   tests/Unit/Special/Reference（O1 强 oracle：MPFR 参照实现）
 *  职责:   实 Dirichlet L 函数的**独立高精度参照**（256 位）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 为什么参照侧要自己写**：MPFR 4.x **没有** Dirichlet L 的内建函数
 *      （实测 `mpfr.h` 内无 `mpfr_dirichlet_l` 一类符号；可用的只有 `mpfr_zeta`）
 *      ⇒ 本文件用 MPFR 的**算术基元**（+−×÷、pow、zeta、binomial）现场算出
 *      参照值。
 *
 *      **R2 参照路径必须与被测路径不同源**（21 篇 §4.1 的 O1 口径）：被测侧
 *      （`src/Special/Zeta/DirichletL.cpp`）走的是**步长 p 的 Hurwitz 口径**
 *      （主和覆盖 `k = 0..N−1`、尾和参数 `Y = r + p·N`、修正项带 `p^{2k−1}`）；
 *      本参照走的是**标准 Hurwitz 口径**（`ζ(s, a)` 的偏移量 `a = r/p`，尾和
 *      参数 `N + a`，修正项**不带** p 的幂）⇒ **两条路径的索引约定不同**
 *      ⇒ 被测侧若把"尾和参数"错位一项（实测这是本族最容易错的地方），
 *      参照会立刻暴露。
 *
 *      **R3 主字符另有一条完全不同的算法（`mpfr_zeta`）**：对主字符
 *      `χ₀^{(f)}`（`χ(n) = 1` 当 `gcd(n,f)=1`）有闭式
 *      `L(s, χ₀^{(f)}) = ζ(s)·Π_{p|f} (1 − p^{−s})` ⇒ 用 MPFR 的 `mpfr_zeta`
 *      （Borwein 型算法，**与 Euler–Maclaurin 完全不同族**）算出 ⇒ 与本文件
 *      的 EM 路径互校 ⇒ **EM 链的公式级错误会被这条闭式抓住**。
 *
 *      **R4 零循环依赖**：参照侧**不引用** XMath 的任何实现（只引用公共头的
 *      枚举/类型）⇒ 参照不会与被测共享实现缺陷。
 *------------------------------------------------------------------------------
 *  依赖:   <mpfr.h>、<stdint.h>
 *  导出:   xmrefdl::CharTable、xmrefdl::DirichletLRef、
 *          xmrefdl::PrincipalLRef、xmrefdl::SelfCheckMaxRelDiff
 *  不变量: ① 全部参照值都是"正确舍入到 double"的值（MPFR_RNDN）；
 *          ② 参照侧零 XMath 实现依赖；
 *          ③ `SelfCheckMaxRelDiff()` 的两条路径若都对 ⇒ 差值恒 < 1e−70
 *  线程:   每次调用独立取用的 MPFR 变量（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（L7：Dirichlet L 的 f64 数值入口的 O1 参照）
 *      2026-10-24  rev2  增 `XmRefDirichletLDecimal`（256 位 → 十进制展开）：
 *                        黄金字面量必须**逐位**来自参照，不得"双精度 + 补零"
 *============================================================================*/
#ifndef XMATH_TESTS_UNIT_SPECIAL_ZETA_REFERENCE_SPECIALREFDIRICHLETL_H
#define XMATH_TESTS_UNIT_SPECIAL_ZETA_REFERENCE_SPECIALREFDIRICHLETL_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 实 Dirichlet 字符的取值表（描述）
/// @note 语义与 `XmNumberTheory_CharNew` 一致：`values[i] = χ(i+1)`，
///       `idx = ((n−1) mod conductor)`；`idx ≥ count` 时 `χ(n) = 0`。
typedef struct XmRefDirichletCharTable {
    uint32_t conductor;  ///< 模数 f（≥ 1）
    int32_t count;       ///< 取值表长度（≤ conductor）
    const int32_t* values; ///< 取值表（长度 = count）
} XmRefDirichletCharTable;

/**
 * @brief 取实 Dirichlet L 函数的 MPFR 256 位参照值 L(s, χ)。[INTERNAL]
 * @param[in]  table 字符取值表
 * @param[in]  s     自变量（s > 0 且 s ≠ 1）
 * @param[out] out   参照值（正确舍入到 double；失败时不写）
 * @return 成功返回 1，失败返回 0。
 * @note 路径见盒式头 R2（标准 Hurwitz 口径的 Euler–Maclaurin，256 位）。
 */
int XmRefDirichletL(const XmRefDirichletCharTable* table, double s, double* out);

/**
 * @brief 取**主字符**的闭式参照值 L(s, χ₀^{(f)}) = ζ(s)·Π_{p|f}(1 − p^{−s})。[INTERNAL]
 * @param[in]  f     模数（f ≥ 1）
 * @param[in]  s     自变量（s > 0 且 s ≠ 1）
 * @param[out] out   参照值（正确舍入到 double；失败时不写）
 * @return 成功返回 1，失败返回 0。
 * @note **路径与 EM 完全不同族**：用的是 MPFR 的 `mpfr_zeta`（Borwein 型算法）。
 */
int XmRefDirichletLPrincipal(uint32_t f, double s, double* out);

/**
 * @brief 取实 Dirichlet L 函数的 MPFR 256 位参照值的**十进制展开**。[INTERNAL]
 * @param[in]  table  字符取值表
 * @param[in]  s      自变量（s > 0 且 s ≠ 1）
 * @param[out] buf    输出缓冲（写入 `digits` 位有效十进制，不含结尾 '\0' 之外的填充）
 * @param[in]  bufLen 缓冲区长度（字节；须容纳展开 + '\0'）
 * @param[in]  digits 有效十进制位数（≥ 1；推荐 37，与测试里的黄金字面量同款）
 * @return 成功返回 1，失败返回 0（失败时不写 `buf`）。
 * @note **用途**：黄金字面量必须**逐位**来自 256 位参照值，而不是"双精度 + 补零"。
 *       本函数让字面量可从仓内参照**逐位复现**，杜绝伪造多余位。
 */
int XmRefDirichletLDecimal(const XmRefDirichletCharTable* table, double s, char* buf, size_t bufLen,
                           int digits);

/**
 * @brief 参照侧自检：EM 路径与 `mpfr_zeta` 闭式路径的最大相对差。[INTERNAL]
 * @return 最大相对差（无可比点时返回 0.0）。
 * @note 两条路径若都对 ⇒ 该值应 < 1e−70（256 位下应恒为 0 量级）。
 */
double XmRefDirichletLSelfCheckMaxRelDiff(void);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_TESTS_UNIT_SPECIAL_ZETA_REFERENCE_SPECIALREFDIRICHLETL_H */
