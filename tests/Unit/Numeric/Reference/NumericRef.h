/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   NumericRef.h
 *  模块:   tests/Unit/Numeric/Reference（L6 七族的 O1 逐点对账：MPFR 参照）
 *  职责:   L6 各族的**独立**高精度参照值接口（求积 / 插值 / 求根 / 微分 /
 *          级数 / ODE / Chebyshev 节点）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **为什么参照是独立可执行文件**：MPFR 不是本库的运行时依赖（ADR-3：
 *      零强制外部依赖）⇒ 主测试二进制 `xmath_tests` **不链接** MPFR ⇒ 没装
 *      MPFR 的机器仍能构建并运行本仓的测试。
 *
 *      **参照不是"期望值表"**：本文件给出的是**函数**，每次调用现场算（避免把
 *      oracle 的输出抄成常量——那会让 oracle 退化成快照）。
 *
 *      **参照精度**：全部在 **MPFR 256 位**（≥200 位，21 篇 §4.1 的 O1 强 oracle
 *      口径）下计算，再**正确舍入**到 double 作为对照值 ⇒ oracle 自身的噪声在
 *      1e-77 量级，远低于任何被测误差 ⇒ 对账不被"参照噪声"淹没。
 *
 *      **本机 MPFR 4.2.2 没有求积 / 插值 / 求根 / ODE / 微分 / 级数的同名入口**
 *      （实测 libmpfr 导出符号：只有 exp/log/sin/cos/tan/pow/atan2/asin/acos/
 *      atan/sinh/cosh/tanh/gamma/lngamma/gamma_inc/erf/erfc/zeta 等初等与
 *      特殊函数；`mpfr_bessel_*` / `mpfr_ellint_*` / `mpfr_hyp*` /
 *      `mpfr_lambert_w` / `mpfr_ei` / `mpfr_si` 命中 0）⇒ L6 的参照**全部自写**，
 *      且必须与被测走**不同算法路径**。
 *
 *      **逐族的「参照路径 vs 被测路径」（为什么两者不同 ⇒ 才有鉴别力）**：
 *
 *      · **求积（规则本身）**：参照 = **Newton 迭代求 Legendre 多项式的根** +
 *        闭式权 `w = 2/((1−x²)·P_n'(x)²)`；被测 = **Golub–Welsch**（Legendre 的
 *        Jacobi 矩阵 → 三对角 QL 特征分解，特征向量给权）。
 *        为何不同：被测解「对称三对角矩阵的特征值问题」，参照解「多项式的根 +
 *        导数」⇒ 代数恒等式与舍入累积完全不同。
 *      · **求积（值）**：参照 = **闭式解析积分**（e^x、√x、sin、x⁻² 的原函数）；
 *        被测 = 嵌套 Gauss 对 + 分治 + 规则差估计。
 *        为何不同：参照是「精确值」，被测是「数值逼近」⇒ 整条求积链路的误差
 *        都在检验面上。
 *      · **插值**：参照 = **Newton 差商插值**（差商表 + 连乘）；被测 =
 *        **Chebyshev 谱拟合**（MGS 正交化求系数）。
 *        为何不同：参照是「插值问题的经典解」，被测是「最小二乘谱逼近」——
 *        两条独立的基与算法。
 *      · **求根**：参照 = **MPFR 牛顿迭代**（256 位，带二分保护）；被测 =
 *        **Brent**（二分 + 逆二次插值 + 割线）。
 *        为何不同：牛顿是「导数驱动的局部迭代」，Brent 是「区间驱动的保区间
 *        收缩」⇒ 收敛判据与失败模式都不同。
 *      · **微分**：参照 = **解析导数**（f' = cos x、f'' = −sin x）；被测 =
 *        复步长 / Richardson / Chebyshev 拟合。
 *        为何不同：参照是「符号微分」，被测是「数值微分」⇒ 截断与相消行为完全
 *        不同；且 `|f''|` 的真值只由解析式给出。
 *      · **级数**：参照 = **ζ(2) = π²/6**（MPFR `mpfr_zeta`）与 **ln 2**
 *        （MPFR `mpfr_const_log2`）；被测 = Wynn ε 外推 / Euler–Maclaurin 尾项。
 *        为何不同：参照是「闭合形式的已知和」，被测是「外推与渐近尾项」。
 *      · **ODE**：参照 = **解析解** y(t) = e^{−t}（MPFR `mpfr_exp`）；被测 =
 *        RK45（Dormand–Prince）+ 步长控制 + 稠密输出。
 *        为何不同：参照是「精确轨道」，被测是「数值积分」⇒ 局部截断与步长
 *        控制的误差全在检验面上。
 *      · **Chebyshev 节点**：参照 = **闭式节点** x_k = cos((2k−1)π/(2n))、
 *        w_k = π/n；被测 = **Jacobi 矩阵 + QL 特征分解**。
 *        为何不同：参照是「三角函数的闭式」，被测是「特征值问题」⇒ 与求积族
 *        的 GL 参照同源但与被测异源。
 *
 *      **"真实绝对误差"为什么另设一个口径**：本参照的取值是"正确舍入到 double"
 *      ⇒ 当被测值也正确舍入时两者之差**恒为 0** ⇒ 用它做"自报界是否覆盖误差"
 *      的判据是**空的**（测不出"界给得太紧"）。`TrueAbsErr*` 系列把被测值当
 *      **精确的 double** 送进 MPFR 里作差，才得到真实的误差量级。
 *------------------------------------------------------------------------------
 *  依赖:   MPFR（算术基元 + exp/sin/cos/zeta）；**零 XMath 依赖**（不引用本库
 *          的任何实现 ⇒ 参照与被测不可能互相污染）
 *  导出:   xmref::GaussLegendreRef / ExpIntegralRef / SqrtIntegralRef /
 *          SinIntegralRef / TailIntegralRef / NewtonInterpRef /
 *          NewtonInterpDerivRef / CubicRootRef /
 *          SinDerivRef / SinSecondDerivRef / Zeta2Ref / Log2Ref / ExpDecayRef /
 *          ChebyshevGaussRef / ChebyshevLobattoRef / UlpDistance /
 *          GaussRuleTrueAbsErr / ChebGaussTrueAbsErr / ChebLobattoTrueAbsErr /
 *          NewtonInterpTrueAbsErr / NewtonInterpDerivTrueAbsErr /
 *          CubicRootTrueAbsErr / SinDerivTrueAbsErr /
 *          Zeta2TrueAbsErr / Log2TrueAbsErr / ExpDecayTrueAbsErr
 *  不变量: ① 全部参照值都来自 MPFR 的 256 位计算（不引用被测实现）；
 *          ② 全部 TrueAbsErr* 的返回值是真实绝对误差的**上界**（向上舍入，不低估）
 *  线程:   immutable（每次调用独立取用的 MPFR 变量；无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev3  加**插值导数**的 MPFR 参照（差商表的解析求导）：D-29 裁定
 *                   要求导数入口的逼近误差**有承载处**⇒ 先补异路参照，才能对账
 *                   「导数逼近误差是否落在『界 + 估计』之内」。
 *      2026-10-21  rev2  修四处参照侧实现错误：① GL 牛顿的初值公式（(j+3)/4 ⇒
 *                   j+0.75、(n+1)/2 ⇒ n+0.5，早先写法让牛顿发散到 1e+69 且节点
 *                   上下颠倒）；② Chebyshev–Gauss 的权 π/(2n) ⇒ π/n；③ 三次方程
 *                   的 f 误算成 2x³−x−5（真式 x³−2x−5）⇒ 参考根 2.5 ⇒ 2.09455…；
 *                   ④ 差商分母改在 MPFR 里作差（消除 1 ulp 噪声）。另增 ln 2
 *                   参照（Wynn ε 的强收敛用例）。
 *      2026-10-21  rev1  初版（W6-O608：L6 层内 MPFR 参照对账）
 *============================================================================*/
#ifndef XMATH_TESTS_UNIT_NUMERIC_REFERENCE_NUMERICREF_H
#define XMATH_TESTS_UNIT_NUMERIC_REFERENCE_NUMERICREF_H

#include <stdint.h>

namespace xmref {

/// 参照精度（位）：≥200（21 篇 §4.1 的 O1 强 oracle 口径）
constexpr int kRefPrec = 256;

/* ── 求积族 ──────────────────────────────────────────────────────────────── */

/// Gauss–Legendre 规则的参照节点与权（**Newton 路径**，见文件头的路径表）
/// @param[in]  n 节点数（≥ 1）
/// @param[out] x 节点（升序；长度 n）
/// @param[out] w 权（长度 n；Σw = 2）
void GaussLegendreRef(int n, double* x, double* w);

/// ∫_a^b e^x dx = e^b − e^a 的 MPFR 闭式
double ExpIntegralRef(double a, double b);

/// ∫_0^1 √x dx = 2/3 的 MPFR 闭式
double SqrtIntegralRef();

/// ∫_a^b sin x dx = cos a − cos b 的 MPFR 闭式
double SinIntegralRef(double a, double b);

/// ∫_1^∞ x^{−2} dx = 1 的 MPFR 闭式
double TailIntegralRef();

/* ── 插值族 ──────────────────────────────────────────────────────────────── */

/// Newton 差商插值的 MPFR 参照（**差商路径**）
/// @param[in]  xs 节点（升序；长度 n）
/// @param[in]  ys 数据（长度 n）
/// @param[in]  n  数据点数（≥ 1）
/// @param[in]  x  求值点
/// @return 插值多项式在 x 处的值（正确舍入到 double）
double NewtonInterpRef(const double* xs, const double* ys, int n, double x);

/// Newton 差商插值多项式在 x 处的**导数**（MPFR 参照；差商表的解析求导）
/// @note 与 `NewtonInterpRef` 同一条差商路径，但走的是「系数递推求导」而非
///       「Clenshaw 求值」⇒ 与被测的 Chebyshev 谱拟合求导**异路**。
/// @param[in]  xs 节点（升序；长度 n）
/// @param[in]  ys 数据（长度 n）
/// @param[in]  n  数据点数（≥ 1）
/// @param[in]  x  求值点
/// @return 插值多项式在 x 处的导数（正确舍入到 double）
double NewtonInterpDerivRef(const double* xs, const double* ys, int n, double x);

/* ── 求根族 ──────────────────────────────────────────────────────────────── */

/// x³ − 2x − 5 = 0 的根（**MPFR 牛顿迭代**，256 位，带二分保护）
double CubicRootRef();

/* ── 数值微分族 ──────────────────────────────────────────────────────────── */

/// sin 的一阶解析导数 cos(x)（MPFR）
double SinDerivRef(double x);

/// sin 的二阶解析导数 −sin(x)（MPFR；用于校核调用方给的 |f''| 界）
double SinSecondDerivRef(double x);

/* ── 级数族 ──────────────────────────────────────────────────────────────── */

/// ζ(2) = π²/6（MPFR `mpfr_zeta`）
double Zeta2Ref();

/// ln 2 = Σ_{k=0}^∞ (−1)^k/(k+1)（MPFR `mpfr_const_log2`）
/// @note 交错级数是 **Wynn ε 的强收敛用例**：ε 算法对交错级数的收敛阶是
///       超线性（实测 40 项即达到 double 正确舍入），而对 ζ(2) 这类**非交错**
///       级数只有线性收敛（实测 40 项相对残差 2.59e-3）⇒ 两者必须分别设口径。
double Log2Ref();

/* ── ODE 族 ──────────────────────────────────────────────────────────────── */

/// y' = −y、y(0) = 1 的解析解 y(t) = e^{−t}（MPFR）
double ExpDecayRef(double t);

/* ── Chebyshev 节点族 ────────────────────────────────────────────────────── */

/// Gauss 型 Chebyshev 节点的参照：x_k = cos((2k−1)π/(2n))、w_k = π/n（MPFR 闭式）
/// @param[in]  n 节点数（≥ 1）
/// @param[out] x 节点（升序；长度 n）
/// @param[out] w 权（长度 n；Σw = π）
void ChebyshevGaussRef(int n, double* x, double* w);

/// Lobatto 型 Chebyshev 节点的参照：x_k = cos(kπ/(n−1))（MPFR 闭式，升序）
/// @param[in]  n 节点数（≥ 2）
/// @param[out] x 节点（升序；长度 n）
void ChebyshevLobattoRef(int n, double* x);

/* ── 工具 ────────────────────────────────────────────────────────────────── */

/// 两个 double 之间的 ULP 距离（IEEE-754 单调序键之差）
int64_t UlpDistance(double a, double b);

/// Gauss 规则节点/权对 256 位真值的**真实绝对误差**（被测值当精确 double 参与运算）
/// @param[in] n       节点数
/// @param[in] index   元素下标
/// @param[in] got     被测值（节点或权）
/// @param[in] isWeight true = 取权，false = 取节点
/// @return ≥ 真实绝对误差的 double（向上取整 ⇒ 不低估）
double GaussRuleTrueAbsErr(int n, int index, double got, bool isWeight);

/// Chebyshev–Gauss 节点/权对真值的真实绝对误差（口径同 GaussRuleTrueAbsErr）
double ChebGaussTrueAbsErr(int n, int index, double got, bool isWeight);

/// Chebyshev–Lobatto 节点对真值的真实绝对误差（口径同 GaussRuleTrueAbsErr）
double ChebLobattoTrueAbsErr(int n, int index, double got);

/// Newton 插值对真值的真实绝对误差（口径同 GaussRuleTrueAbsErr）
double NewtonInterpTrueAbsErr(const double* xs, const double* ys, int n, double x, double got);

/// Newton 插值**导数**对真值的真实绝对误差（口径同 GaussRuleTrueAbsErr）
double NewtonInterpDerivTrueAbsErr(const double* xs, const double* ys, int n, double x, double got);

/// 三次方程根对真值的真实绝对误差（口径同 GaussRuleTrueAbsErr）
double CubicRootTrueAbsErr(double got);

/// sin 的一阶导对真值的真实绝对误差（口径同 GaussRuleTrueAbsErr）
double SinDerivTrueAbsErr(double x, double got);

/// ζ(2) 对真值的真实绝对误差（口径同 GaussRuleTrueAbsErr）
double Zeta2TrueAbsErr(double got);

/// ln 2 对真值的真实绝对误差（口径同 GaussRuleTrueAbsErr）
double Log2TrueAbsErr(double got);

/// e^{−t} 对真值的真实绝对误差（口径同 GaussRuleTrueAbsErr）
double ExpDecayTrueAbsErr(double t, double got);

} /* namespace xmref */

#endif /* XMATH_TESTS_UNIT_NUMERIC_REFERENCE_NUMERICREF_H */
