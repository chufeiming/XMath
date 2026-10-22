/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Hypergeometric.cpp
 *  模块:   special（L7 特殊函数） / hypergeometric（超几何函数族）
 *  职责:   1F1 / 2F1 / 2F2 的路径选择、变换与失败语义
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 三条级数共用一个"项递推 + DD 累加"核**：超几何级数的共同骨架是
 *      Σ (a)_k/(b)_k · x^k/k! ⇒ 用**一个**通用级数核 + 三条递推实现一次，
 *      三族复用（01 篇 §7.1：同一公式只写一遍）。
 *
 *      **R2 rev2 修根因：旧的项递推把 (a)_k/(b)_k 整体乘进每一项**（即
 *      `next = (term/fk)·((pa/pb)·x)`）⇒ 实际累乘的是升阶乘的**平方**量级
 *      ⇒ 整条级数错。实测 `1F1(1;2;10)` 旧路径给 18.098934158866591，
 *      真值 (e^10−1)/10 = 2202.5465794806719 ⇒ **被测侧公式级错误**（不是容差
 *      问题）。新递推逐项只乘**一个** (a+k)/(b+k) 因子 ⇒ 与定义式逐项一致。
 *
 *      **R3 rev2：级数在 DD 里累加**：超几何级数在大 |x| 时**项的峰值**远高于
 *      和（1F1(2;3;100) 的 cond ≈ 1.3e2）⇒ double 的朴素累加把相对误差推到
 *      n·u（实测同款现象：BesselI 在 x=17 处 60 ulp）⇒ 走 DD 累加后
 *      **级数自身的舍入不再是误差源**（DD 舍入 ~1e−30）。
 *
 *      **R4 rev2：终止型是多项式，不是错误**：a（或 2F1/2F2 的 b）为非正整数时
 *      级数在有限项后终止 ⇒ 返回**精确的部分和**（11 篇 §4.6：与 "c 为非正整数"
 *      的 XM_DOMAIN **可区分**）。
 *
 *      **R5 rev2：收敛域外的变换是恒等式、不是语义变更**：
 *      ① 1F1 用 Kummer 变换 1F1(a;b;x) = e^x·1F1(b−a;b;−x)（x < 0 时把级数
 *         变成全正项 ⇒ **消除相消**）；
 *      ② 2F1 用 Pfaff 变换 2F1(a,b;c;x) = (1−x)^{−a}·2F1(a,c−b;c;x/(x−1))
 *         （x < −1 时把自变量映回 (0,1)）；x = 1 时用 Gauss 求和公式。
 *
 *      **R6 rev2：误差界的构成是可复算的**（03 篇 §3.1 的"上界"语义）：
 *      ① **截断**：末项幅值 ÷ (1 − 末两项之比)——级数的尾巴是几何级数，
 *         该式是尾巴的**真上界**（交错级数时它是 Leibniz 界的放松版）；
 *      ② **变换前因子**：Kummer 的 e^x 走公共入口 `XmSpecial_Exp`（正确舍入，
 *         界 0.5 ulp）；Pfaff 的 (1−x)^{−a} 走 **DD 对数 + DD 指数**（拆 hi/lo）
 *         ⇒ **log 域的指数放大被消除**；
 *      ③ **末位舍入**：最终 DD → double 的一次舍入（0.5 ulp）。
 *      **条件数不再乘进界**：DD 累加把 E2 的舍入放大消除了 ⇒ 条件数仍如实登记
 *      在本文件的头注释里（它是"输入扰动的放大因子"），但它不再放大**本实现**
 *      的误差。
 *
 *      **R7 rev2：尾巴的"比"取末两项之比，不取全程最大值**：超几何级数的
 *      项可以**先增后减**（1F1(1;2;2) 的首项之比是 1.0）⇒ 若把"全程最大比"
 *      当尾巴的比，则 r >= 1 ⇒ 永远判不出收敛（rev2 的实测：137 个点直接
 *      返回 XM_NUMERIC）。尾巴只由**后面的**项决定 ⇒ 用末两项之比；为防比值
 *      非单调，另取"倒数第二组之比"作保险（取二者较大者）。
 *------------------------------------------------------------------------------
 *  依赖:   special/hypergeometric（公共头）、special/common（层内私有内核）、
 *          **special/elementary（DD 算术 + 正确舍入 exp 公共入口）**
 *  导出:   XmSpecial_Hyp1F1、XmSpecial_Hyp2F1、XmSpecial_Hyp2F2
 *  不变量: 级数路径的截断余项 <= 末项幅值/(1−末比)；失败路径不写出参
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：1F1 / 2F1 / 2F2）
 *      2026-10-22  rev2  **修项递推的公式级错误**（R2）+ **DD 累加**（R3）+
 *                      **终止型**（R4）+ **可复算的误差界**（R6）+ **修尾巴比的
 *                      取法**（R7）
 *============================================================================*/

#include "XMath/Special/Hypergeometric.h"

#include "Special/Elementary/Internal/XmI_Elementary.hpp"
#include "../Constants/XmI_SpecialCommon.h"

#include "XMath/Special/Elementary.h"

#include <cmath>

namespace {

using xm::sp::ExpFromDd;
using xm::sp::kLogDdAbsError;
using xm::sp::Log;
using xm::sp::RoundNearest;
using xm::special::Dd;
using xm::special::DdToDouble;
using xm::special::ddAdd;
using xm::special::ddDiv;
using xm::special::ddDivDouble;
using xm::special::ddMul;
using xm::special::ddMulDouble;
using xm::special::LogKernel;

/// 级数项数上限
constexpr int kMaxTerms = 600;

/// 级数收敛判据（末项相对末次部分和）
constexpr double kSeriesEps = 1.0e-18;

/// 末位舍入的相对上界（DD → double 的一次舍入 = 0.5 ulp ⇒ 相对 <= 2^-53；
/// 取 2^-52 覆盖"一次舍入 + 乘法的一次舍入"两次）
constexpr double kFinalRoundRel = 2.0 * XM_REAL_EPSILON;

/// 通用超几何级数的计算结果
struct SeriesOut {
    Dd sum;       ///< 级数和（DD 累加）
    double cond;  ///< 条件数 Σ|项|/|和|（E2：输入扰动的放大因子）
    double trunc; ///< 截断余项的**绝对**上界（相对级数和）
    int terms;    ///< 实际累加项数
    bool ok;      ///< 是否收敛
    bool exact;   ///< 终止型（多项式 ⇒ trunc = 0）
};

/// 级数递推一步的结果
enum class StepResult {
    Continue,  ///< 继续递推
    Terminate, ///< 级数到此终止（终止型 ⇒ 精确多项式）
    Failed     ///< 分母出现零 / 项发散
};

/// 把 DD 的绝对值取到 double
double DdAbs(double v)
{
    return (v < 0.0) ? -v : v;
}

/// 通用超几何级数求值（**DD 累加**；三条级数共用）
/// @tparam NextFn 由 t_k 求 t_{k+1} 的可调用对象
/// @param[in]  nextFn 递推函数
/// @param[out] out    结果
/// @return 是否收敛
/// @note 递推函数必须给出**正确的 t_{k+1}**：t_{k+1} = t_k·(新增因子)。
///       1F1：·(a+k)/(b+k)·x/(k+1)；2F1：·(a+k)(b+k)/((c+k)(k+1))·x；
///       2F2：·(a+k)(b+k)/((c+k)(d+k)(k+1))·x。
template <class NextFn>
bool HyperSeries(NextFn nextFn, SeriesOut* out)
{
    out->sum = Dd{0.0, 0.0};
    out->cond = 1.0;
    out->trunc = 0.0;
    out->terms = 0;
    out->ok = false;
    out->exact = false;

    Dd term{1.0, 0.0};
    Dd absSum{0.0, 0.0};
    double prevAbs = 0.0;
    double ratio1 = 0.0; /* 末两项之比 */
    double ratio2 = 0.0; /* 倒数第二组之比（比值非单调时的保险） */

    for (int k = 0; k < kMaxTerms; ++k) {
        const double termAbs = DdAbs(DdToDouble(term));
        out->sum = ddAdd(out->sum, term);
        absSum = ddAdd(absSum, Dd{termAbs, 0.0});
        ++out->terms;

        Dd next{0.0, 0.0};
        const StepResult step = nextFn(term, k, &next);
        if (step == StepResult::Terminate) {
            /* 终止型：级数到此为止 ⇒ 精确多项式 ⇒ 截断余项 = 0 */
            out->exact = true;
            out->ok = true;
            const double s = DdAbs(DdToDouble(out->sum));
            out->cond = (s > 0.0) ? (DdAbs(DdToDouble(absSum)) / s) : 1.0;
            return true;
        }
        if (step == StepResult::Failed) {
            return false;
        }

        if (k >= 1) {
            const double ratio = (prevAbs > 0.0) ? (termAbs / prevAbs) : 0.0;
            const double r = (ratio > ratio2) ? ratio : ratio2;
            if ((termAbs <= (kSeriesEps * DdAbs(DdToDouble(out->sum)))) && (r < 1.0)) {
                /* 尾巴是几何级数：|tail| <= 末项/(1−比) */
                out->trunc = termAbs / (1.0 - r);
                const double s = DdAbs(DdToDouble(out->sum));
                out->cond = (s > 0.0) ? (DdAbs(DdToDouble(absSum)) / s) : 1.0;
                out->ok = true;
                return true;
            }
            ratio2 = ratio1;
            ratio1 = ratio;
        }
        prevAbs = termAbs;
        term = next;
    }
    return false;
}

/// 1F1 型级数：Σ (a)_k/(b)_k · x^k/k!
SeriesOut Hyp1F1Series(double a, double b, double x)
{
    SeriesOut out;
    const auto next = [a, b, x](const Dd& t, int k, Dd* outNext) -> StepResult {
        const double kk = static_cast<double>(k);
        /* **递推因子必须走 DD（rev3 的根因修复）**：`a + k` / `b + k` 在 double 里
           是**舍入值**（相对误差 ~ε）⇒ 每一项的相对误差累积 ~k·ε（k 可达数百）
           ⇒ 项本身就带 1e−14 的相对误差 ⇒ 相消区（2F1 的 x→1 / x<0）里直接放大
           成上万 ULP（实测 2F1(a=3.65,b=4.31,c=1.84,x=−0.805) 偏 25756 ULP）。
           ⇒ `a + k`、`b + k` 在 DD 里是**精确**的（double + ≤600 的整数只需 63 bit）
           ⇒ 项的相对误差降到 DD 舍入量级（~1e−31）。 */
        const Dd na = ddAdd(Dd{a, 0.0}, Dd{kk, 0.0});
        const Dd nb = ddAdd(Dd{b, 0.0}, Dd{kk, 0.0});
        if (nb.hi == 0.0) {
            return StepResult::Failed;
        }
        if (na.hi == 0.0) {
            return StepResult::Terminate;
        }
        Dd v = ddMul(t, na);
        v = ddDiv(v, nb);
        v = ddMulDouble(v, x);
        v = ddDivDouble(v, kk + 1.0);
        *outNext = v;
        return StepResult::Continue;
    };
    (void)HyperSeries(next, &out);
    return out;
}

/// 2F1 型级数：Σ (a)_k(b)_k/(c)_k · x^k/k!
SeriesOut Hyp2F1Series(double a, double b, double c, double x)
{
    SeriesOut out;
    const auto next = [a, b, c, x](const Dd& t, int k, Dd* outNext) -> StepResult {
        const double kk = static_cast<double>(k);
        const Dd na = ddAdd(Dd{a, 0.0}, Dd{kk, 0.0});
        const Dd nb = ddAdd(Dd{b, 0.0}, Dd{kk, 0.0});
        const Dd nc = ddAdd(Dd{c, 0.0}, Dd{kk, 0.0});
        if (nc.hi == 0.0) {
            return StepResult::Failed;
        }
        if ((na.hi == 0.0) || (nb.hi == 0.0)) {
            return StepResult::Terminate;
        }
        Dd v = ddMul(t, na);
        v = ddMul(v, nb);
        v = ddDiv(v, nc);
        v = ddDivDouble(v, kk + 1.0);
        v = ddMulDouble(v, x);
        *outNext = v;
        return StepResult::Continue;
    };
    (void)HyperSeries(next, &out);
    return out;
}

/// 2F2 型级数：Σ (a)_k(b)_k/((c)_k(d)_k) · x^k/k!
SeriesOut Hyp2F2Series(double a, double b, double c, double d, double x)
{
    SeriesOut out;
    const auto next = [a, b, c, d, x](const Dd& t, int k, Dd* outNext) -> StepResult {
        const double kk = static_cast<double>(k);
        const Dd na = ddAdd(Dd{a, 0.0}, Dd{kk, 0.0});
        const Dd nb = ddAdd(Dd{b, 0.0}, Dd{kk, 0.0});
        const Dd nc = ddAdd(Dd{c, 0.0}, Dd{kk, 0.0});
        const Dd nd = ddAdd(Dd{d, 0.0}, Dd{kk, 0.0});
        if ((nc.hi == 0.0) || (nd.hi == 0.0)) {
            return StepResult::Failed;
        }
        if ((na.hi == 0.0) || (nb.hi == 0.0)) {
            return StepResult::Terminate;
        }
        Dd v = ddMul(t, na);
        v = ddMul(v, nb);
        v = ddDiv(v, nc);
        v = ddDiv(v, nd);
        v = ddDivDouble(v, kk + 1.0);
        v = ddMulDouble(v, x);
        *outNext = v;
        return StepResult::Continue;
    };
    (void)HyperSeries(next, &out);
    return out;
}

/// 组装"截断 + 舍入"的误差界
/// @param[in] truncAbs 截断余项的绝对上界（已乘上变换前因子）
/// @param[in] rel      相对误差界（变换前因子 + 末位舍入）
/// @param[in] value    结果值
/// @return 误差界
XmErrBound MakeBound(double truncAbs, double rel, double value)
{
    XmErrBound b;
    b.abs = truncAbs + (rel * std::fabs(value));
    b.rel = rel;
    return b;
}

/// (1−x)^{−a}：**DD 对数 + DD 指数**（⇒ 无 log 域的指数放大）
/// @param[in]  a    指数（乘以 −1）
/// @param[in]  base 底（1−x）
/// @param[out] value 结果
/// @param[out] rel   相对误差上界
/// @return 状态码
XmStatus PowNegDd(double a, double base, double* value, double* rel)
{
    const Dd lg = LogKernel(base);
    if (!Xm_IsFinite(lg.hi)) {
        return XM_NUMERIC;
    }
    const Dd expo = ddMulDouble(lg, -a);
    double v = 0.0;
    double r = 0.0;
    const XmStatus st = ExpFromDd(expo, &v, &r);
    if (st != XM_OK) {
        return st;
    }
    *value = v;
    /* DD 对数的绝对误差经指数放大后是 |指数|·kLogDdAbsError */
    *rel = r + (std::fabs(expo.hi + expo.lo) * kLogDdAbsError);
    return XM_OK;
}

/// 判"是否非正整数"（c 为 0 或负整数时超几何无定义）
/// @param[in] v 待判参数
/// @return 是否为 0 或负整数
bool IsNonPosInt(double v)
{
    if (v > 0.0) {
        return false;
    }
    return (RoundNearest(v) == v);
}

/// ψ(x)（**digamma**，x > 0）
/// @param[in]  x   自变量（x > 0）
/// @param[out] psi  ψ(x)
/// @param[out] err  绝对误差上界
/// @return 是否成功
/// @note **算法**：① 用递推 `ψ(x) = ψ(x+m) − Σ_{k<m} 1/(x+k)` 把自变量升到
///       `x+m ≥ 20`（求和用**补偿求和**⇒ 误差 ~ε·|Σ| 而非 m·ε）；
///       ② 在 y = x+m 处用**渐近展开**
///       `ψ(y) = ln y − 1/(2y) − 1/(12y²) + 1/(120y⁴) − 1/(252y⁶) + 1/(240y⁸) − 1/(132y¹⁰)`
///       （Bernoulli 数 B_2=1/6、B_4=−1/30、B_6=1/42、B_8=−1/30、B_10=5/66；
///       下一项 = 691/(32760·y¹²) ⇒ y = 20 时 ~5.1e−18）。
/// @note **误差**：渐近截断 ~5e−18 + 补偿求和 ~ε·|Σ| + 末次减法 ~ε·|ψ| ⇒ 取 1e−15。
bool DigammaPositive(double x, double* psi, double* err)
{
    if (!(x > 0.0)) {
        return false;
    }
    constexpr double kAsymStart = 20.0;
    double s = 0.0;
    double comp = 0.0;
    double y = x;
    while (y < kAsymStart) {
        const double term = 1.0 / y;
        const double t = s + term;
        if (std::fabs(s) >= std::fabs(term)) {
            comp += (s - t) + term;
        } else {
            comp += (term - t) + s;
        }
        s = t;
        y += 1.0;
    }
    const double inv = 1.0 / y;
    const double inv2 = inv * inv;
    double poly = -1.0 / 12.0;
    poly += (1.0 / 120.0) * inv2;
    poly += (-1.0 / 252.0) * inv2 * inv2;
    poly += (1.0 / 240.0) * inv2 * inv2 * inv2;
    poly += (-1.0 / 132.0) * inv2 * inv2 * inv2 * inv2;
    const double asym = Log(y) - (0.5 * inv) + (poly * inv2);
    *psi = asym - (s + comp);
    *err = 1.0e-15;
    return true;
}

/// 2F1(a, b; a+b; x)（**零平衡型**：x → 1 时对数发散）
/// @param[in]  a     上参数
/// @param[in]  b     上参数
/// @param[in]  x     自变量（0 < x < 1）
/// @param[out] value 2F1 的值
/// @param[out] err   误差界
/// @return 是否成功
/// @note **为什么需要这条路径（rev3）**：零平衡型（c = a+b）在 x → 1 时
///       `2F1(a,b;a+b;x) ~ (1/B(a,b))·[−ln(1−x) + 2ψ(1) − ψ(a) − ψ(b)]`
///       ⇒ **对数发散**；而它的**直接级数**在 x = 1 处**代数收敛**（项 ~ 1/k）
///       ⇒ 要 1e−16 的相对精度需要 ~1e16 项 ⇒ 直接级数路径必然返回
///       XM_CONVERGENCE/XM_NUMERIC（层内用例实测：x = 1−1e−12 处状态 8）。
/// @note **公式（DLMF 15.8.10 的零平衡型）**：
///       `2F1(a,b;a+b;x) = (1/B(a,b))·Σ_{n≥0} (a)_n(b)_n/(n!)² · [k_n − ln(1−x)]·(1−x)^n`，
///       其中 `k_n = 2ψ(n+1) − ψ(a+n) − ψ(b+n)`。**k_n 用递推算**：
///       `k_0 = −2γ − ψ(a) − ψ(b)`、`k_{n+1} = k_n + 2/(n+1) − 1/(a+n) − 1/(b+n)`。
/// @note **收敛性**：项带因子 `(1−x)^n` ⇒ x → 1 时**几何收敛**（x = 1−1e−12
///       时 2~3 项就够）⇒ 这正是直接级数缺的能力。
/// @note **自检（与 K 的渐近对账）**：a = b = 1/2 时 `2F1 = (2/π)·K(x)`，
///       `K(1−ε) = ln(4/√ε) + O(ε·ln ε)` ⇒ 本路径给出
///       `(1/π)·[4ln2 − ln(1−x)] = (2/π)·ln(4/√(1−x))` ✓（层内用例的判据带）。
bool Hyp2F1ZeroBalanced(double a, double b, double x, double* value, XmErrBound* err)
{
    /* 1/B(a,b) = Γ(a+b)/(Γ(a)·Γ(b))（三个 Γ 走层内 DD 路径） */
    double gam = 0.0;
    double ga = 0.0;
    double gb = 0.0;
    double rg = 0.0;
    double ra = 0.0;
    double rb = 0.0;
    if ((xm::sp::GammaPrecise(a + b, &gam, &rg) != XM_OK) ||
        (xm::sp::GammaPrecise(a, &ga, &ra) != XM_OK) ||
        (xm::sp::GammaPrecise(b, &gb, &rb) != XM_OK)) {
        return false;
    }
    if ((ga == 0.0) || (gb == 0.0) || (gam == 0.0)) {
        return false;
    }
    const double prefactor = gam / (ga * gb);
    if (!Xm_IsFinite(prefactor)) {
        return false;
    }
    /* ψ(a)、ψ(b) */
    double psiA = 0.0;
    double psiB = 0.0;
    double psiErr = 0.0;
    if (!DigammaPositive(a, &psiA, &psiErr)) {
        return false;
    }
    if (!DigammaPositive(b, &psiB, &psiErr)) {
        return false;
    }
    /* ε = 1 − x（x ∈ (1/2, 1) ⇒ 由 Sterbenz 定理**精确**） */
    const double eps = 1.0 - x;
    if (!(eps > 0.0)) {
        return false;
    }
    const Dd lgEps = LogKernel(eps);
    const Dd ad{Dd{a, 0.0}};
    const Dd bd{Dd{b, 0.0}};
    /* k_0 = −2γ − ψ(a) − ψ(b)（γ 的双精度误差 4.9e−18 并入 psiErr） */
    Dd k = ddSub(ddSub(Dd{-2.0 * xm::sp::kEulerGamma, 0.0}, Dd{psiA, 0.0}), Dd{psiB, 0.0});
    /* 系数 coef_n = (a)_n(b)_n/(n!)² */
    Dd coef{1.0, 0.0};
    Dd epsPow{1.0, 0.0};
    Dd sum{0.0, 0.0};
    double trunc = 0.0;
    bool ok = false;
    for (int n = 0; n < kMaxTerms; ++n) {
        const Dd knMinusLg = ddSub(k, lgEps);
        const Dd term = ddMul(ddMul(coef, knMinusLg), epsPow);
        if (n == 0) {
            sum = term;
        } else {
            sum = ddAdd(sum, term);
        }
        const double mag = std::fabs(DdToDouble(term));
        if ((n >= 1) && (mag <= (kSeriesEps * std::fabs(DdToDouble(sum))))) {
            trunc = mag;
            ok = true;
            break;
        }
        /* k_{n+1} = k_n + 2/(n+1) − 1/(a+n) − 1/(b+n) */
        const double n1 = static_cast<double>(n + 1);
        Dd kNext = ddAdd(k, ddDivDouble(Dd{2.0, 0.0}, n1));
        kNext = ddSub(kNext, ddDivDouble(Dd{1.0, 0.0}, DdToDouble(ddAdd(ad, Dd{n1 - 1.0, 0.0}))));
        kNext = ddSub(kNext, ddDivDouble(Dd{1.0, 0.0}, DdToDouble(ddAdd(bd, Dd{n1 - 1.0, 0.0}))));
        k = kNext;
        /* coef_{n+1} = coef_n·(a+n)(b+n)/(n+1)² */
        Dd cNext = ddMul(coef, ddAdd(ad, Dd{n1 - 1.0, 0.0}));
        cNext = ddMul(cNext, ddAdd(bd, Dd{n1 - 1.0, 0.0}));
        cNext = ddDivDouble(cNext, n1);
        cNext = ddDivDouble(cNext, n1);
        coef = cNext;
        epsPow = ddMulDouble(epsPow, eps);
    }
    if (!ok) {
        return false;
    }
    const Dd vdd = ddMul(Dd{prefactor, 0.0}, sum);
    const double val = DdToDouble(vdd);
    if (!Xm_IsFinite(val)) {
        return false;
    }
    /* 误差界：① 截断（末项幅值）；② ψ 的误差经 k_n 传到第 0 项
     *   （|Δk_0| <= 2e−15 + 2·|Δγ| ⇒ 值的绝对误差 ~ prefactor·2e−15）；
     *   ③ Γ 比的相对误差；④ DD 的舍入；⑤ 末位舍入。 */
    const double relGamma = rg + ra + rb;
    const double absPsi = (2.0 * psiErr) + (2.0 * 4.943e-18);
    const double rel = relGamma + kFinalRoundRel + (2.0 * XM_REAL_EPSILON);
    XmErrBound bb;
    bb.abs = trunc + (std::fabs(prefactor) * absPsi) + (rel * std::fabs(val));
    bb.rel = rel;
    *value = val;
    *err = bb;
    return true;
}

} /* namespace */

XmStatus XmSpecial_Hyp1F1(double a, double b, double x, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(a) || Xm_IsNaN(b) || Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(a) || !Xm_IsFinite(b) || !Xm_IsFinite(x)) {
        return XM_DOMAIN;
    }
    if (IsNonPosInt(b)) {
        return XM_DOMAIN; /* 分母出现零 */
    }

    /* x < 0 用 Kummer 变换：级数变成全正项 ⇒ 无相消 */
    double aa = a;
    double xx = x;
    double prefactor = 1.0;
    double prefRel = 0.0;
    if (x < 0.0) {
        aa = b - a;
        xx = -x;
        /* e^x 走公共入口（正确舍入 ⇒ 界 0.5 ulp；此处是"直接取指数"，
           不是 log-then-exp ⇒ **无指数放大**） */
        XmErrBound pe{0.0, 0.0};
        const XmStatus st = XmSpecial_Exp(x, &prefactor, &pe);
        if (st != XM_OK) {
            return st;
        }
        prefRel = kFinalRoundRel;
    }

    const SeriesOut s = Hyp1F1Series(aa, b, xx);
    if (!s.ok) {
        return XM_NUMERIC;
    }
    const double sv = DdToDouble(s.sum);
    const double res = prefactor * sv;
    if (!Xm_IsFinite(res)) {
        return XM_NUMERIC;
    }
    const double rel = prefRel + kFinalRoundRel;
    *value = res;
    *err = MakeBound(s.trunc * std::fabs(prefactor), rel, res);
    return XM_OK;
}

XmStatus XmSpecial_Hyp2F1(double a, double b, double c, double x, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(a) || Xm_IsNaN(b) || Xm_IsNaN(c) || Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(a) || !Xm_IsFinite(b) || !Xm_IsFinite(c) || !Xm_IsFinite(x)) {
        return XM_DOMAIN;
    }
    if (IsNonPosInt(c)) {
        return XM_DOMAIN; /* 分母出现零 */
    }

    /* x = 1：Gauss 求和公式（收敛条件 c−a−b > 0） */
    if (x == 1.0) {
        const double s = c - a - b;
        if (!(s > 0.0)) {
            return XM_DOMAIN;
        }
        /* 四个 Γ 全部走 DD 路径（层内 `GammaPrecise`）⇒ 相对误差 ~1e−16 */
        double gc = 0.0;
        double gs = 0.0;
        double gca = 0.0;
        double gcb = 0.0;
        double r1 = 0.0;
        double r2 = 0.0;
        double r3 = 0.0;
        double r4 = 0.0;
        if ((xm::sp::GammaPrecise(c, &gc, &r1) != XM_OK) ||
            (xm::sp::GammaPrecise(s, &gs, &r2) != XM_OK) ||
            (xm::sp::GammaPrecise(c - a, &gca, &r3) != XM_OK) ||
            (xm::sp::GammaPrecise(c - b, &gcb, &r4) != XM_OK)) {
            return XM_NUMERIC;
        }
        if ((gc == 0.0) || (gs == 0.0) || (gca == 0.0) || (gcb == 0.0)) {
            return XM_NUMERIC;
        }
        const double res = (gc * gs) / (gca * gcb);
        if (!Xm_IsFinite(res)) {
            return XM_NUMERIC;
        }
        const double rel = r1 + r2 + r3 + r4 + kFinalRoundRel;
        *value = res;
        *err = MakeBound(0.0, rel, res);
        return XM_OK;
    }

    double aa = a;
    double bb = b;
    double xx = x;
    double prefactor = 1.0;
    double prefRel = 0.0;
    /* **零平衡型（c = a+b）且 x 靠近 1**：直接级数在 x = 1 处**代数收敛**
       （项 ~ 1/k）⇒ 要 1e−16 的相对精度需要 ~1e16 项 ⇒ 必然不收敛
       （层内用例实测：x = 1−1e−12 处直接级数路径返回状态 8）⇒ 改走
       **对数级数**路径（DLMF 15.8.10，项带 (1−x)^n ⇒ 几何收敛）。
       @note 触发条件取 **c 与 a+b 逐位相等**（零平衡型的定义）；c − a+b ≠ 0
             但 x → 1 的情形仍走直接级数（x 稍离 1 时它几何收敛；x 极近 1 时
             该形态需要连接公式，属**已知能力缺口**，见交付报告）。 */
    if ((c == (a + b)) && (x > 0.5)) {
        double v = 0.0;
        XmErrBound zb{0.0, 0.0};
        if (!Hyp2F1ZeroBalanced(a, b, x, &v, &zb)) {
            return XM_NUMERIC;
        }
        *value = v;
        *err = zb;
        return XM_OK;
    }
    if (x > 1.0) {
        /* 主支在 x > 1 一般取**复值**（分支切割 [1,∞)）⇒ 实值接口不提供 ⇒
           XM_DOMAIN。c−a−b 为整数的特例虽使主支为实，但其级数在 |x| > 1
           不收敛、需要额外的解析延拓算法 ⇒ 本批次不实现（见偏差清单）。 */
        return XM_DOMAIN;
    }
    if (x < -1.0) {
        /* Pfaff：x/(x−1) ∈ (0,1)，(1−x)^{−a} 为实 */
        xx = x / (x - 1.0);
        bb = c - b;
        const XmStatus st = PowNegDd(a, 1.0 - x, &prefactor, &prefRel);
        if (st != XM_OK) {
            return st;
        }
    }

    const SeriesOut s = Hyp2F1Series(aa, bb, c, xx);
    if (!s.ok) {
        return XM_NUMERIC;
    }
    const double sv = DdToDouble(s.sum);
    const double res = prefactor * sv;
    if (!Xm_IsFinite(res)) {
        return XM_NUMERIC;
    }
    const double rel = prefRel + kFinalRoundRel;
    *value = res;
    *err = MakeBound(s.trunc * std::fabs(prefactor), rel, res);
    return XM_OK;
}

XmStatus XmSpecial_Hyp2F2(double a, double b, double c, double d, double x, double* value,
                           XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(a) || Xm_IsNaN(b) || Xm_IsNaN(c) || Xm_IsNaN(d) || Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(a) || !Xm_IsFinite(b) || !Xm_IsFinite(c) || !Xm_IsFinite(d) ||
        !Xm_IsFinite(x)) {
        return XM_DOMAIN;
    }
    if (IsNonPosInt(c) || IsNonPosInt(d)) {
        return XM_DOMAIN;
    }

    const SeriesOut s = Hyp2F2Series(a, b, c, d, x);
    if (!s.ok) {
        return XM_NUMERIC;
    }
    const double sv = DdToDouble(s.sum);
    if (!Xm_IsFinite(sv)) {
        return XM_NUMERIC;
    }
    *value = sv;
    *err = MakeBound(s.trunc, kFinalRoundRel, sv);
    return XM_OK;
}
