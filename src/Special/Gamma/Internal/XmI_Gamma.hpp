/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Gamma.hpp
 *  模块:   special（L7 特殊函数） / gamma（Γ 族内部核）
 *  职责:   Γ 族的共享内核：log|Γ| 的级数 / Stirling / 反射路径、精确阶乘、
 *          不完全 Γ 的级数与连分数两条路径
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **为什么 Γ 族要自建内核而不是查表**：11 篇 §4.3 要求 Γ 族走"反射 + 下降
 *      + Stirling"，而 Lanczos 逼近的系数表一旦抄错就是"静默错"（不崩溃、只差
 *      末几位）⇒ 本层改用**可由 MPFR 独立复核的解析路径**：小参数走
 *      log Γ(1+w) = −γw + Σ (−1)^k ζ(k) w^k/k 的收敛级数，大参数走 Stirling 展开，
 *      负半轴走反射公式。全部系数（γ、ζ(2..65)）由 MPFR 4.2.2 @ 256 位离线生成，
 *      测试用 MPFR 参照逐点复核 ⇒ 系数错不了。
 *
 *      **中间量一律在 DD（双双精度）里算**：正确舍入档要求最终舍入前的精度远高于
 *      53 位；DD 的 hi+lo 合成约 106 位，使"级数截断"成为唯一的误差来源。若在
 *      double 里做递推，Γ 的相消区（x→负整数）会丢掉全部有效数字。
 *
 *      **共享边界**：误差函数族（erf/erfc）与 Γ 族共用**不完全 Γ 的连分数内核**
 *      （erfc(x) = Q(1/2, x²)）⇒ 按 01 篇 §7.2 提升到本层 Internal 私有头，
 *      只写一遍（00 篇 §3.2），不复制第二份。
 *
 *      **Stirling 截断的可证余项**：c_15 = B_30/(30·29) ≈ 7.0e5，取 x >= 8 时首个
 *      省略项 <= 7.0e5 · 8^(−29) ≈ 2.9e-21（相对量级）⇒ 这是本族唯一的不可忽略
 *      截断来源，已计入误差界。
 *------------------------------------------------------------------------------
 *  依赖:   special/elementary/internal（DD 算术与 exp/log/sin 核）、core/precision
 *  导出:   xm::special::ddGammaLogSeries、ddStirlingLGamma、ddSinPi、ddLogOfDd、
 *          ddLGammaPositive、ddLGammaAny、ddFactorial、ddGammaIncSeries、
 *          ddGammaIncCf、kEulerGamma、kZetaHi、kZetaLo
 *  不变量: ① ddLGammaPositive 对 x > 0 返回 log Γ(x)（> 0 时 Γ(x) > 0）；
 *          ② ddLGammaAny 返回 log|Γ(x)|，并给出 Γ 的符号与条件数放大因子；
 *          ③ ddGammaLogSeries 的截断余项 <= 2^-72（|w| <= 0.5，64 项）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O701：L7 特殊函数第一批 —— Γ 族内部核）
 *      2026-10-21  rev2  **修 bug**：反射路径曾把 **π** 当 **log π** 用 ⇒ 负半轴的
 *                  log|Γ| 恒偏 π − log π（Γ(−0.5) 得 −26.1115，真值 −3.5449）且误差界
 *                  仍报得很紧（不诚实）。改为 `kLnPiHi/kLnPiLo`（MPFR 300 位离线
 *                  生成的双段 log π）。详见常量处的"历史 bug 登记"。
 *============================================================================*/
#ifndef XMATH_SPECIAL_GAMMA_INTERNAL_XMI_GAMMA_H
#define XMATH_SPECIAL_GAMMA_INTERNAL_XMI_GAMMA_H

#include <cmath>

#include "Special/Elementary/Internal/XmI_Elementary.hpp"
#include "XMath/Core/Precision.h"

namespace xm::special {

/* ───────────────────────────────────────────────────────────────────────────
 * 高精度常量（MPFR 4.2.2 @ 256 位离线生成，测试用 MPFR 参照复核）
 *
 * **为什么常量要拆成 hi/lo 两段**：ζ(k) 在 k >= 53 时与 1 的差已落到 2^-53 以下，
 * 单个 double 装不下 ⇒ 拆成 hi（最近 double）+ lo（残差的最近 double），
 * 合成约 106 位。
 * ─────────────────────────────────────────────────────────────────────────── */

/// 欧拉–马歇罗尼常数 γ（Euler–Mascheroni）
constexpr double kEulerGamma = 5.77215664901532866e-01;
constexpr double kEulerGammaLo = -4.94291515243064487e-18;

/// log π 的分段拆分（**Γ 族的反射路径要用 log π，不是 π**）
/// @note 由 MPFR 4.2.2 @ 300 位离线生成：log π = 1.14472988584940017414342735135...
///       hi = 1.14472988584940016e+00、lo = 1.02659511627078264e-17，
///       hi+lo 与真值的残差为 1.37e-34（约 113 位）。
/// @note ⚠ **历史 bug 登记（2026-10-21，W7-O702 的 O1 逐点对账发现）**：反射
///       路径曾把 **π** 当成 **log π** 用（`l = π − log|sin(πx)| − log Γ(1−x)`）
///       ⇒ 负半轴上的 log|Γ| 恒偏大 π − log π = 1.9968627678797938 ⇒ Γ(−0.5)
///       得 −26.1115（真值 −3.5449），且**误差界仍报得很紧**（不诚实）。
///       本常量即该 bug 的修复。
constexpr double kLnPiHi = 1.14472988584940016e+00;
constexpr double kLnPiLo = 1.02659511627078264e-17;

/// ζ(k) 的 hi 段（k = 2..65，索引 k − 2）
constexpr double kZetaHi[64] = {
    1.64493406684822641e+00, 1.20205690315959424e+00, 1.08232323371113814e+00,
    1.03692775514336999e+00, 1.01734306198444924e+00, 1.00834927738192293e+00,
    1.00407735619794436e+00, 1.00200839282608212e+00, 1.00099457512781798e+00,
    1.00049418860411943e+00, 1.00024608655330804e+00, 1.00012271334757852e+00,
    1.00006124813505881e+00, 1.00003058823630697e+00, 1.00001528225940861e+00,
    1.00000763719763786e+00, 1.00000381729326504e+00, 1.00000190821271651e+00,
    1.00000095396203381e+00, 1.00000047693298688e+00, 1.00000023845050268e+00,
    1.00000011921992593e+00, 1.00000005960818905e+00, 1.00000002980350344e+00,
    1.00000001490155488e+00, 1.00000000745071183e+00, 1.00000000372533404e+00,
    1.00000000186265980e+00, 1.00000000093132746e+00, 1.00000000046566284e+00,
    1.00000000023283109e+00, 1.00000000011641554e+00, 1.00000000005820766e+00,
    1.00000000002910383e+00, 1.00000000001455192e+00, 1.00000000000727596e+00,
    1.00000000000363798e+00, 1.00000000000181899e+00, 1.00000000000090949e+00,
    1.00000000000045475e+00, 1.00000000000022737e+00, 1.00000000000011369e+00,
    1.00000000000005684e+00, 1.00000000000002842e+00, 1.00000000000001421e+00,
    1.00000000000000711e+00, 1.00000000000000355e+00, 1.00000000000000178e+00,
    1.00000000000000089e+00, 1.00000000000000044e+00, 1.00000000000000022e+00,
    1.00000000000000022e+00, 1.00000000000000000e+00, 1.00000000000000000e+00,
    1.00000000000000000e+00, 1.00000000000000000e+00, 1.00000000000000000e+00,
    1.00000000000000000e+00, 1.00000000000000000e+00, 1.00000000000000000e+00,
    1.00000000000000000e+00, 1.00000000000000000e+00};

/// ζ(k) 的 lo 段（k = 2..65，索引 k − 2）
constexpr double kZetaLo[64] = {
    3.04067235039847616e-17, 4.87589101037953180e-17, 4.74851204285536475e-17,
    -6.27678902037776789e-17, -9.75859916644153129e-17, -9.91714730971456032e-17,
    -2.01717483077378438e-17, 9.73070663845041451e-17, 1.09369131706470023e-16,
    3.68929516190899835e-17, 3.55659912438317072e-18, -2.88926750171210968e-17,
    -1.06385744970721406e-16, 4.84437911399494597e-17, 4.08175914243090406e-17,
    4.44536884694511608e-17, -4.05935689218812808e-17, 4.79530303469530853e-17,
    6.10900348841495922e-17, -9.36444523450357483e-17, 5.12758133274535403e-17,
    3.38647042180688438e-17, -1.14958737299440467e-19, 7.17033714445360042e-17,
    -5.05671470958507289e-17, -3.54499093265220748e-17, -1.64606272388484892e-17,
    -8.06618330769124232e-17, -2.71771186834420117e-17, 6.48834046742672621e-17,
    9.56245710702312748e-17, -4.21445345417251385e-17, 5.99655596016658711e-17,
    1.99882372932560141e-17, 6.66267513242928863e-18, 2.22087405511120050e-18,
    7.40286938238577035e-19, 2.46761209471754752e-19, 8.22534606903382780e-20,
    2.74177512837223894e-20, 9.13923319204392231e-21, 3.04640675519553061e-21,
    1.01546784122308184e-21, 3.38489011119705786e-22, 1.12829603052411828e-22,
    3.76098508541661126e-23, 1.25366127439428484e-23, 4.17886986279553863e-24,
    1.39295635797070377e-24, 4.64318720250324403e-25, 1.54772890315205686e-25,
    -1.11022302410924693e-16, 5.55111512484548099e-17, 2.77555756213612391e-17,
    1.38777878097252319e-17, 6.93889390454415344e-18, 3.46944695216592254e-18,
    1.73472347604757655e-18, 8.67361738011993300e-19, 4.33680869002065057e-19,
    2.16840434499721981e-19, 1.08420217249424142e-19, 5.42101086245664584e-20,
    2.71050543122346898e-20};

/* ───────────────────────────────────────────────────────────────────────────
 * log Γ 的三条路径
 * ─────────────────────────────────────────────────────────────────────────── */

/// log Γ(1+w) 的收敛级数（|w| <= 0.5，k = 2..65 共 64 项）
/// @note 公式：log Γ(1+w) = −γw + Σ_{k>=2} (−1)^k ζ(k) w^k / k。
/// @note 截断余项（交错级数，Leibniz）：<= |w|^66/66 <= 0.5^66/66 ≈ 2.0e-22。
/// @note 系数 ζ(k) 必须以 hi+lo 两段参与运算：ζ(k) 与 1 的差在 k >= 53 时
///       已小于 2^-53，单段会丢位。
inline Dd ddGammaLogSeries(Dd w)
{
    const Dd w2 = ddMul(w, w);
    Dd wpow = w2;  // w^k（从 k = 2 起；**每步乘 w 而不是 w²** ⇒ 幂次才是一步一增）
    Dd sum{0.0, 0.0};
    for (int k = 2; k <= 65; ++k) {
        const Dd zeta{kZetaHi[k - 2], kZetaLo[k - 2]};
        Dd term = ddMul(wpow, zeta);
        term = ddDivDouble(term, static_cast<double>(k));
        if ((k % 2) == 0) {
            sum = ddAdd(sum, term);
        } else {
            sum = ddSub(sum, term);
        }
        wpow = ddMul(wpow, w);
    }
    const Dd euler{kEulerGamma, kEulerGammaLo};
    return ddSub(sum, ddMul(euler, w));
}

/// Stirling 展开：log Γ(x) = (x−1/2)ln x − x + ½ln(2π) + Σ c_k x^(−(2k−1))
/// @note 适用域 x >= 8：首个省略项 c_15 · x^(−29) <= 7.0e5 · 8^(−29) ≈ 2.9e-21。
/// @note c_k = B_2k/(2k(2k−1))，由 MPFR 的 ζ(2k) 推出（见 Elementary 内核）。
inline Dd ddStirlingLGamma(double x)
{
    const Dd lnx = LogKernel(x);
    Dd t = ddMulDouble(lnx, x - 0.5);
    t = ddSub(t, Dd{x, 0.0});
    t = ddAdd(t, Dd{kHalfLn2PiHi, kHalfLn2PiLo});
    const Dd inv = ddDivDouble(Dd{1.0, 0.0}, x);
    const Dd inv2 = ddMul(inv, inv);
    Dd p = inv;  // x^(−(2k−1))
    for (int k = 1; k <= 14; ++k) {
        t = ddAdd(t, ddMulDouble(p, kStirlingCoef[k - 1]));
        p = ddMul(p, inv2);
    }
    return t;
}

/// sin(πx)：先做**精确**的模 2 归约，再在 DD 里算 π·g 并用 Taylor 求值
/// @note 归约 f = x − 2·round(x/2) ∈ [−1, 1] 是精确的（x 与 2·round(x/2) 同阶，
///       差可精确表示）⇒ 不引入任何误差；|x| > 2^52 时 x 是偶整数 ⇒ f = 0。
/// @note 再把 f 折到 g = f − round(f) ∈ [−0.5, 0.5]，符号由 (−1)^round(f) 补回
///       ⇒ Taylor 的自变量落在 |r| <= π/2，14 项的截断 <= 5.6e-26。
inline Dd ddSinPi(double x)
{
    const double f = x - 2.0 * std::nearbyint(x * 0.5);
    const double m = std::nearbyint(f);
    const double g = f - m;
    Dd r = ddMulDouble(Dd{kPiHi, kPiLo}, g);
    r = ddAdd(r, Dd{g * kPiTail, 0.0});
    Dd s = ddSinTaylor(r);
    if (m != 0.0) {
        s = ddSub(Dd{0.0, 0.0}, s);
    }
    return s;
}

/// log(v)（v 为正的 DD 值）：log(v.hi) + v.lo/v.hi
/// @note 一阶修正的截断项为 −(v.lo/v.hi)²/2 <= 2^-212 ⇒ 可忽略。
inline Dd ddLogOfDd(Dd v)
{
    Dd l = LogKernel(v.hi);
    if (v.lo != 0.0) {
        l = ddAdd(l, ddDivDouble(Dd{v.lo, 0.0}, v.hi));
    }
    return l;
}

/// log Γ(x)（x > 0，DD 结果）
/// @note 分段：x < 0.5 用 Γ(x) = Γ(x+1)/x；x <= 1.5 用级数；x < 8 用
///       Γ(x) = (x−1)Γ(x−1) 递推下降；x >= 8 用 Stirling。
/// @note 递推深度 <= 8 层，每层只加一个 log ⇒ 误差按层累加（每层 <= |log|·2^-98）。
inline Dd ddLGammaPositive(double x)
{
    if (x < 0.5) {
        return ddSub(ddLGammaPositive(x + 1.0), LogKernel(x));
    }
    if (x <= 1.5) {
        return ddGammaLogSeries(Dd{x - 1.0, 0.0});
    }
    if (x < 8.0) {
        return ddAdd(ddLGammaPositive(x - 1.0), LogKernel(x - 1.0));
    }
    return ddStirlingLGamma(x);
}

/// log|Γ(x)|（任意非极点实数 x，DD 结果）
/// @param[out] gammaSign  Γ(x) 的符号（x > 0 时恒为 +1；x < 0 时取 sign sin(πx)）
/// @param[out] ampFactor  条件数放大因子 |ψ(x)| 的上界代理（1/|sin(πx)|，x > 0 时为 1）
/// @note 负半轴走反射：Γ(x)·Γ(1−x) = π/sin(πx) ⇒ log|Γ(x)| = log π − log|sin(πx)|
///       − log|Γ(1−x)|。**误差界必须按 ampFactor 如实放大**（11 篇 §4.3 的 E2）。
inline Dd ddLGammaAny(double x, int* gammaSign, double* ampFactor)
{
    if (x > 0.0) {
        *gammaSign = 1;
        *ampFactor = 1.0;
        return ddLGammaPositive(x);
    }
    const Dd s = ddSinPi(x);
    *gammaSign = (s.hi < 0.0) ? -1 : 1;
    const Dd absS = (s.hi < 0.0) ? ddSub(Dd{0.0, 0.0}, s) : s;
    *ampFactor = 1.0 / std::fabs(absS.hi);
    /* ⚠ 这里必须用 **log π**（kLnPiHi/Lo），不是 π：反射公式是
     *   log|Γ(x)| = log π − log|sin(πx)| − log Γ(1−x)。
     *   历史上误写成 π ⇒ 负半轴恒偏 π − log π（见 kLnPiHi 的历史 bug 登记）。 */
    Dd l = ddAdd(Dd{kLnPiHi, kLnPiLo}, Dd{0.0, 0.0});
    l = ddSub(l, ddLogOfDd(absS));
    l = ddSub(l, ddLGammaPositive(1.0 - x));
    return l;
}

/// 精确阶乘 n!（n <= 22 ⇒ 71 位以内 ⇒ DD 精确表示）
/// @note 用于 Γ(n) 的**精确路径**：22! = 1.124e21 在 double 里不可精确表示，
///       但 18! = 6.402e15 < 2^53 可精确表示 ⇒ n <= 18 时结果逐位精确，
///       19 <= n <= 22 时是**正确舍入**值（误差 <= 0.5 ulp）。
inline Dd ddFactorial(int n)
{
    Dd f{1.0, 0.0};
    for (int i = 2; i <= n; ++i) {
        f = ddMulDouble(f, static_cast<double>(i));
    }
    return f;
}

/* ───────────────────────────────────────────────────────────────────────────
 * 不完全 Γ 的两条路径（级数 / 连分数）
 * ─────────────────────────────────────────────────────────────────────────── */

/// 不完全 Γ 的级数路径：P(a,x) = exp(−x + a·ln x − lgamma(a+1)) · Σ_{n>=0} x^n/((a+1)…(a+n))
/// @param[in]  a          形状参数（a > 0）
/// @param[in]  x          自变量（x > 0；x = 0 由调用方特判）
/// @param[out] truncBound 截断余项的**相对**上界
/// @return P(a,x) 的 DD 近似（0 <= P <= 1）
/// @note 适用域 x < a + 1：此时比值 x/(a+n+1) < 1 ⇒ 级数几何收敛。
inline Dd ddGammaIncSeries(double a, double x, double* truncBound)
{
    const Dd lnx = LogKernel(x);
    Dd e = ddSub(ddMulDouble(lnx, a), Dd{x, 0.0});
    e = ddSub(e, ddLGammaPositive(a + 1.0));
    Dd sum{1.0, 0.0};
    Dd term{1.0, 0.0};
    double ratio = 0.0;
    for (int n = 1; n <= 2000; ++n) {
        const double rn = x / (a + static_cast<double>(n));
        term = ddMulDouble(term, rn);
        sum = ddAdd(sum, term);
        ratio = rn;
        if (std::fabs(term.hi) <= 1e-22 * std::fabs(sum.hi)) {
            break;
        }
    }
    const double tail = (ratio < 1.0) ? (std::fabs(term.hi) * ratio / (1.0 - ratio)) : 1.0;
    *truncBound = tail;
    return ddMul(ExpKernelDd(e), sum);
}

/// 不完全 Γ 的连分数路径（modified Lentz 算法）：Q(a,x) = exp(−x + a·ln x − lgamma(a)) · h
/// @param[in]  a          形状参数（a > 0）
/// @param[in]  x          自变量（x >= a + 1）
/// @param[out] iterations 实际迭代次数（用于诊断与误差界）
/// @param[out] residual   收敛残差 |Δh/h|（最后一次迭代的 |del − 1|）
/// @return 连分数因子 h（DD）
/// @note 适用域 x >= a + 1：这是 NR `gcf` 的结构，但全部算术放在 DD 里 ⇒
///       迭代累积误差 <= 迭代次数 · 2^-105。
inline Dd ddGammaIncCf(double a, double x, int* iterations, double* residual)
{
    const Dd one{1.0, 0.0};
    Dd b = ddAdd(Dd{x, 0.0}, Dd{1.0 - a, 0.0});
    Dd c{1e300, 0.0};
    Dd d = ddDiv(one, b);
    Dd h = d;
    int iter = 0;
    double res = 1.0;
    for (int i = 1; i <= 10000; ++i) {
        const Dd an = ddMul(Dd{static_cast<double>(-i), 0.0}, Dd{static_cast<double>(i) - a, 0.0});
        b = ddAdd(b, Dd{2.0, 0.0});
        d = ddAdd(ddMul(an, d), b);
        if (std::fabs(d.hi) < 1e-300) {
            d = Dd{1e-300, 0.0};
        }
        c = ddAdd(b, ddDiv(an, c));
        if (std::fabs(c.hi) < 1e-300) {
            c = Dd{1e-300, 0.0};
        }
        d = ddDiv(one, d);
        const Dd del = ddMul(d, c);
        h = ddMul(h, del);
        iter = i;
        res = std::fabs(del.hi - 1.0);
        if (res < 1e-17) {
            break;
        }
    }
    *iterations = iter;
    *residual = res;
    return h;
}

} /* namespace xm::special */

#endif /* XMATH_SPECIAL_GAMMA_INTERNAL_XMI_GAMMA_H */
