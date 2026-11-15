/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SpecialRef.h
 *  模块:   tests/Unit/Special/Reference（O1 强 oracle：MPFR 参照实现）
 *  职责:   L7 四族（Elementary / Gamma / Orthogonal / ErrorFunction）的
 *          **独立**高精度参照值接口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **参照实现不是"期望值表"**（11 篇 §4.16）：它是被**调用**的 oracle
 *      （21 篇 §4.2 的动态对账流程）⇒ 避免"把 oracle 的输出抄成常量"（那会让
 *      oracle 退化成快照）。本文件给出的是**函数**，每次调用现场算。
 *
 *      **参照精度**：全部在 **MPFR 256 位**（≥200 位，21 篇 §4.1 的 O1 强
 *      oracle 口径）下计算，再**正确舍入**到 double 作为对照值 ⇒ oracle 自身
 *      的噪声在 1e-77 量级，远低于任何被测误差 ⇒ 对账不被"参照噪声"淹没。
 *
 *      **正交多项式的参照为什么自己写递推**：MPFR 4.2.2 **不提供** Jacobi /
 *      Hermite / Laguerre / Chebyshev / Legendre / Gegenbauer（实测 `/usr/include/
 *      mpfr.h` 内无这些符号）⇒ 参照侧用 **MPFR 里的前向三项递推**（256 位）。
 *      这与被测实现的 **Clenshaw 后向递推**是**两条不同的算法路径**（前向 vs
 *      后向），且 256 位下前向递推的误差为 O(n²·2^-256) ⇒ 可忽略 ⇒ 构成独立
 *      参照。⚠ FLINT/Arb 不可用（28 篇 D-20）⇒ 不依赖 Arb API。
 *
 *      **MPFR API 以实际头文件为准**（本文件编写时已用小程序核对）：
 *      · `mpfr_lngamma` 在 x < 0 时返回 **NaN** ⇒ log|Γ| 必须用 `mpfr_lgamma`
 *        （它给出 log|Γ| 与符号）；
 *      · `mpfr_gamma_inc(a, x, 0)` 给的是**未正则化**的上不完全 gamma Γ(a,x)
 *        ⇒ 正则化 P(a,x) = 1 − Γ(a,x)/Γ(a)（在 256 位里做，避免二次舍入）。
 *------------------------------------------------------------------------------
 *  依赖:   XMath/Special/Orthogonal.h（族枚举）
 *  导出:   xmref::ExpRef / LogRef / SinRef / CosRef / TanRef / AsinRef / AcosRef /
 *          AtanRef / Atan2Ref / SinhRef / CoshRef / TanhRef / PowRef / GammaRef /
 *          LGammaRef / GammaIncRef / ErfRef / ErfcRef / OrthoRef / UlpDistance /
 *          UlpDistanceF32（f32 档的 ULP 距离）
 *          与 f32 档参照：ExpRefF / LogRefF / SinRefF / CosRefF / GammaRefF /
 *          LGammaRefF / GammaIncRefF / ErfRefF / ErfcRefF
 *          ★ R12 波（W-L7F32）新增 f32 档参照：TanRefF / AsinRefF / AcosRefF /
 *          AtanRefF / Atan2RefF / SinhRefF / CoshRefF / TanhRefF / PowRefF
 *          （九个初等入口）+ OrthoRefF / OrthoTrueAbsErrF（正交，**显式求和**
 *          oracle）
 *  不变量: ① 全部参照值都是"正确舍入到 double"的值；② 参照侧不引用 XMath 的
 *          任何实现（零循环依赖）
 *  线程:   immutable（每次调用独立取用的 MPFR 变量）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第二批 —— MPFR 参照）
 *      2026-10-26  rev2  **f32 档的二次舍入档参照**（W-L7MP）：① 新增
 *                         `ErfRefF` / `ErfcRefF`（MPFR 256 位**直接**舍入到
 *                         float）⇒ erf / erfc 的 f32 档第一次有**不同源**的逐点
 *                         参照（此前 f32 档只有 7 个入口有参照）；② 新增
 *                         `UlpDistanceF32`（**f32 的 ULP 距离**）⇒ 「≤ 1 ulp32」
 *                         这一档才能被**机械判定**（double 的 ULP 口径会把
 *                         「差 1 个 f32 ulp」放大成约 2^29）。
 *      2026-11-15  rev3  **L7 剩余 10 个 f32 入口的参照**（R12 波 W-L7F32）：
 *                         ① 新增九个初等入口的 f32 档参照（`TanRefF` /
 *                         `AsinRefF` / `AcosRefF` / `AtanRefF` /
 *                         `Atan2RefF` / `SinhRefF` / `CoshRefF` /
 *                         `TanhRefF` / `PowRefF`）⇒ 走 MPFR 的**同名超越函数**
 *                         （与被测的 DD / 半角归约 / 级数内核**不同路径**）；
 *                         ② 新增 `OrthoRefF` / `OrthoTrueAbsErrF`：**显式有限和**
 *                         oracle（六族闭式）⇒ 与被测的 Clenshaw / 三项递推
 *                         **无共用公式**（递推型参照查不出系数公式本身的错）。
 *============================================================================*/
#ifndef XMATH_TESTS_UNIT_SPECIAL_REFERENCE_SPECIALREF_H
#define XMATH_TESTS_UNIT_SPECIAL_REFERENCE_SPECIALREF_H

#include <stdint.h>

#include "XMath/Special/Orthogonal.h"

namespace xmref {

/// exp(x) 的 MPFR 参照（正确舍入到 double）
double ExpRef(double x);

/// log(x) 的 MPFR 参照（x > 0）
double LogRef(double x);

/// sin(x) 的 MPFR 参照
double SinRef(double x);

/// cos(x) 的 MPFR 参照
double CosRef(double x);

/// tan(x) 的 MPFR 参照
double TanRef(double x);

/// asin(x) 的 MPFR 参照（|x| <= 1）
double AsinRef(double x);

/// acos(x) 的 MPFR 参照（|x| <= 1）
double AcosRef(double x);

/// atan(x) 的 MPFR 参照
double AtanRef(double x);

/// atan2(y, x) 的 MPFR 参照
double Atan2Ref(double y, double x);

/// sinh(x) 的 MPFR 参照
double SinhRef(double x);

/// cosh(x) 的 MPFR 参照
double CoshRef(double x);

/// tanh(x) 的 MPFR 参照
double TanhRef(double x);

/// pow(x, y) 的 MPFR 参照
double PowRef(double x, double y);

/// Γ(x) 的 MPFR 参照（含符号；负半轴为负）
double GammaRef(double x);

/// log|Γ(x)| 的 MPFR 参照（用 mpfr_lgamma，负半轴取绝对值的对数）
double LGammaRef(double x);

/// 正则化下不完全 Γ P(a,x) 的 MPFR 参照
double GammaIncRef(double a, double x);

/// erf(x) 的 MPFR 参照
double ErfRef(double x);

/// erfc(x) 的 MPFR 参照
double ErfcRef(double x);

/* ── f32 档的参照（**直接**正确舍入到 float，MPFR 256 位）─────────────────
 * @note **为什么不能由 double 参照再转 float**：那是**双重舍入**（先舍到 53 位
 *       再舍到 24 位）⇒ 真值恰落在 f32 中点邻域时可能与"直接舍入到 f32"不同
 *       ⇒ 逐位断言会**偶发假红**。本组接口在 MPFR 里**一次**舍入到 float
 *       （`mpfr_get_flt(RNDN)`）⇒ 判据无歧义。 */

//// exp(x) 的 MPFR 参照（f32 档：正确舍入到 float）
float ExpRefF(float x);

/// log(x) 的 MPFR 参照（f32 档：x > 0）
float LogRefF(float x);

/// sin(x) 的 MPFR 参照（f32 档）
float SinRefF(float x);

/// cos(x) 的 MPFR 参照（f32 档）
float CosRefF(float x);

/// Γ(x) 的 MPFR 参照（f32 档）
float GammaRefF(float x);

/// log|Γ(x)| 的 MPFR 参照（f32 档）
float LGammaRefF(float x);

/// 正则化下不完全 Γ P(a,x) 的 MPFR 参照（f32 档）
float GammaIncRefF(float a, float x);

/// erf(x) 的 MPFR 参照（f32 档）
/// @note **二次舍入档**：被测的 f32 档走「f64 → f32」二次舍入 ⇒ 与本参照
///       （直接舍入到 float）**可以差 1 ulp32** ⇒ 判据是「ULP32 ≤ 1」而非逐位相等。
float ErfRefF(float x);

/// erfc(x) 的 MPFR 参照（f32 档）
/// @note 同 `ErfRefF`：二次舍入档 ⇒ 判据是「ULP32 ≤ 1」。
float ErfcRefF(float x);

/* ── f32 档的参照（R12 波 W-L7F32：L7 剩余 10 个 f32 入口）────────────────
 * @note **这 9 个初等入口的被测实现一律走「f64 内核 → f32 一次舍入」**
 *       （`static_cast<float>(double)`，见 11 篇 §4.15.1 的 X 类残留扫描：
 *       `SinCos.cpp` / `Hyperbolic.cpp` / `Pow.cpp` 共 5 处）⇒ 属**二次舍入档**
 *       ⇒ 判据是 **「ULP32 ≤ 1」**，**不是**逐位相等。
 * @note **参照与被测不同算法路径**：被测走本层自研的 DD / 半角归约 / 级数内核；
 *       参照走 MPFR 4.2.2 的**同名超越函数**（mpfr_tan / mpfr_asin / …）⇒
 *       两条独立路径 ⇒ 查得出"实现与自己一致"的假绿。 */

/// tan(x) 的 MPFR 参照（f32 档：正确舍入到 float）
float TanRefF(float x);

/// asin(x) 的 MPFR 参照（f32 档；|x| <= 1）
float AsinRefF(float x);

/// acos(x) 的 MPFR 参照（f32 档；|x| <= 1）
float AcosRefF(float x);

/// atan(x) 的 MPFR 参照（f32 档）
float AtanRefF(float x);

/// atan2(y, x) 的 MPFR 参照（f32 档）
float Atan2RefF(float y, float x);

/// sinh(x) 的 MPFR 参照（f32 档）
float SinhRefF(float x);

/// cosh(x) 的 MPFR 参照（f32 档）
float CoshRefF(float x);

/// tanh(x) 的 MPFR 参照（f32 档）
float TanhRefF(float x);

/// pow(x, y) 的 MPFR 参照（f32 档；负底数须为整数指数，否则 MPFR 返回 NaN）
float PowRefF(float x, float y);

/// 正交多项式的 f32 档 MPFR 参照（**显式有限和** oracle，见实现文件头说明）
/// @param[in] family 族（XmOrthoFamily）
/// @param[in] n      阶数（n >= 0）
/// @param[in] params 族参数（Jacobi 2 个 / Gegenbauer 1 个 / 其余传 NULL）
/// @param[in] x      求值点（f32 口径）
/// @return 正确舍入到 float 的值
/// @note **为什么必须是「显式求和」而不是三项递推**：被测的 Clenshaw **后向**
///       递推与前向三项递推**共用同一组三项递推系数公式**（`A_k`/`B_k`/`C_k`）
///       ⇒ 递推型参照只能查出常数与舍入错，**查不出系数公式本身的错** ⇒
///       本参照改用六族的**闭式有限和**（Legendre 的二项式和、Jacobi 的
///       广义二项式和、Hermite / Gegenbauer 的上升阶乘和、Laguerre 的
///       二项式和、Chebyshev 的 `cos(n·arccos x)`）⇒ 与被测**无共用公式**。
float OrthoRefF(uint8_t family, int32_t n, const float* params, float x);

/// 正交多项式（f32 档）的 |真值 − 被测值| 的真实绝对误差
/// @note 口径同 `OrthoTrueAbsErr`，但真值取自**显式求和** oracle（1024 位）。
double OrthoTrueAbsErrF(uint8_t family, int32_t n, const float* params, float x, double got);

/// 正交多项式的 MPFR 参照（256 位前向三项递推，独立于被测的 Clenshaw 后向递推）
/// @param[in] family 族（XmOrthoFamily）
/// @param[in] n      阶数（n >= 0）
/// @param[in] params 族参数（Jacobi 2 个 / Gegenbauer 1 个 / 其余传 NULL）
/// @param[in] x      求值点
/// @return 正确舍入到 double 的值
double OrthoRef(uint8_t family, int32_t n, const double* params, double x);

/// 参照族（"真实绝对误差"取值的分派键）
typedef enum XmRefFamily {
    XM_REF_EXP = 0,   ///< exp(x)
    XM_REF_LOG,       ///< log(x)
    XM_REF_SIN,       ///< sin(x)
    XM_REF_COS,       ///< cos(x)
    XM_REF_TAN,       ///< tan(x)
    XM_REF_ASIN,      ///< asin(x)
    XM_REF_ACOS,      ///< acos(x)
    XM_REF_ATAN,      ///< atan(x)
    XM_REF_ATAN2,     ///< atan2(a, b)
    XM_REF_SINH,      ///< sinh(x)
    XM_REF_COSH,      ///< cosh(x)
    XM_REF_TANH,      ///< tanh(x)
    XM_REF_POW,       ///< pow(a, b)
    XM_REF_GAMMA,     ///< Γ(a)
    XM_REF_LGAMMA,    ///< log|Γ(a)|
    XM_REF_GAMMAINC,  ///< P(a, b) = 正则化下不完全 Γ
    XM_REF_ERF,       ///< erf(a)
    XM_REF_ERFC       ///< erfc(a)
} XmRefFamily;

/// |真值 − 被测值| 的**真实绝对误差**（MPFR 256 位算，**向上取整**）
/// @param[in] fam  参照族
/// @param[in] a    第一入参（atan2 用 y、pow 用 x、GammaInc 用 α）
/// @param[in] b    第二入参（atan2 用 x、pow 用 y、GammaInc 用 x；其余族忽略）
/// @param[in] got  被测值（当作**精确的 double** 参与运算）
/// @return ≥ 真实误差的 double（向上取整 ⇒ 不低估）
/// @note **为什么必须另设这个口径**：本参照的取值是"正确舍入到 double"⇒ 当被测
///       值也正确舍入时，两者之差**恒为 0** ⇒ 用它做"自报界是否覆盖误差"的判据
///       是**空的**（测不出"界给得太紧"）。本函数把被测值当**精确的 double** 送进
///       MPFR 里作差，才得到真实的误差量级。
/// @note MPFR 的 256 位真值自带 ~2^-256·|真值| 的误差（≈1e-77）⇒ 向上取整后的
///       结果是真误差的上界减 ~1e-77 ⇒ 实务上即为真误差的上界。
double TrueAbsErr(XmRefFamily fam, double a, double b, double got);

/// 正交多项式的 |真值 − 被测值| 的真实绝对误差（口径同 TrueAbsErr）
double OrthoTrueAbsErr(uint8_t family, int32_t n, const double* params, double x, double got);

/// 两个 double 之间的 ULP 距离（IEEE-754 单调序键之差）
int64_t UlpDistance(double a, double b);

/// 两个 float 之间的 ULP 距离（**f32 档的 ULP**，IEEE-754 单调序键之差）
/// @note **为什么必须另立一个 f32 版**：`UlpDistance` 是 **double** 的 ULP 距离 ⇒
///       两个只差 1 个 f32 ulp 的 float，在 double 的 ULP 口径下相距约 2^29 ⇒
///       拿它当 f32 的档位判据会把「差 1 个 f32 ulp」判成「差 5 亿个 ulp」。
/// @note **口径**：单调序键（负数取反、按 IEEE-754 的「负零排在负有限之下」排序）
///       ⇒ 跨零的相邻值（−0 与 +0）距离为 0。
int64_t UlpDistanceF32(float a, float b);

} /* namespace xmref */

#endif /* XMATH_TESTS_UNIT_SPECIAL_REFERENCE_SPECIALREF_H */
