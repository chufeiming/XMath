/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_BesselCommon.h
 *  模块:   special（L7 特殊函数） / bessel（族内私有内核）
 *  职责:   J/I/Y 的 0F1 级数与 Hankel 渐近核——贝塞尔四族共用的计算核
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 为什么单独成头**：J / I / Y 三族共用同一条 0F1 级数与同一组渐近
 *      系数；写进公共头会污染 ABI 面，留在某个 .cpp 又会让另外两族复制一份
 *      （**同一公式两份实现 = 迟早分叉**）。层内私有头是本仓对"族内共享但不
 *      入 ABI"的既有位置（对照 src/Special/Elliptic/XmI_Quadrature.h）。
 *
 *      **R2 级数条件数是返回值的一部分**：级数类算法的 E2 放大因子
 *      Σ|项|/|和| 是数学事实而非实现瑕疵 ⇒ 由调用方显式取走并计入误差界
 *      （03 篇 §3.2）。
 *
 *      **R3 渐近系数用递推而非闭式**：a_{k+1} = a_k(4ν²−(2k+1)²)/((k+1)·8)
 *      只做乘除，**不调用 pow**（22 篇 §4 的"禁 pow(x, 整数)"）。
 *
 *      **R4 Y 的整数阶走 ν-正则路径**：Y_n 用
 *      Y_n = [J'_n + (−1)^n J'_{−n}]/π（由 J_{−ν} = cos(πν)J_ν − sin(πν)Y_ν
 *      对 ν 求导得到），其中 J'_{±n} 的级数只需调和数（ψ(k+1) = H_k − γ）⇒
 *      **不依赖 polygamma**；J'_{−n} 的前 n 项（Γ 在那里有极点）按 1/Γ(z) ≈ z
 *      的极限逐项给出，结果是无极点的有限和。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、special/common（层内私有超越内核）
 *  导出:   xm::sp::BesselOut、BesselAsymCoeff、BesselIAsym、BesselSeriesDd、
 *          BesselPrefactorDd、BesselJSeriesDd、BesselISeriesDd、kBesselSeriesLimit、
 *          kBesselISeriesLimit、kBesselQuadNodes、kBesselQuadSeg2、kBesselTailExp、
 *          kBesselTailTarget、kBesselMaxSeriesTerms、kBesselMaxAsymTerms、
 *          kBesselSeriesEps
 *  不变量: BesselSeriesDd 的 cond = Σ|项|/|和| ≥ 1；截断余项 ≤ 末项幅值
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：贝塞尔族内私有计算核）
 *      2026-10-22  rev2  级数核与前因子改走 **DD**（消除 crude double Γ 的 12 ulp
 *                      系统偏差 ⇒ J/I/Y/K 四族同时受益）
 *      2026-10-22  rev3  **修 rev2 引入的回归**：收敛判据里的"项比"曾被记成
 *                      **全程最大值**（J 级数首两项比 = 1 ⇒ 永远判不出收敛
 *                      ⇒ 134 个对账点状态码不符）⇒ 改为**局部比**
 *      2026-10-22  rev4  **I 族渐近的装配改走 DD**：旧路径 `logNorm = x −
 *                      ½·Log(2πx)` 在 double 里 ⇒ logNorm 的**表示误差**
 *                      u·|logNorm|（x = 60 时 ≈ 6.3e−15）⇒ 指数化后相对误差
 *                      ≈ 28 ulp（实测 BesselI(0,60) 偏 26 ulp）⇒ 改在 DD 里
 *                      组装（绝对误差 ~1e−30 ⇒ 只剩末位一次舍入）
 *      2026-10-22  rev5  **删死代码**：double 版的 BesselIntegralPair / BesselSeries /
 *                      BesselJSeries / BesselISeries / BesselAsym / harmonic / SinhH
 *                      在 DD 版接管后**全仓无引用**（grep 确认）⇒ 属"同一公式两份
 *                      实现"的陷阱（其中 double 版 BesselIntegralPair 的 Y 条件仍写
 *                      x > 2|ν|（真条件是 x > |ν|），double 版 BesselSeries 的递推仍用
 *                      double 的 q 与分母（⇒ ⟨k⟩·u 的累积误差））⇒ 两者都带着
 *                      **已被 DD 版取代的已知缺陷** ⇒ 整块删除。活的实现（DD 级数 /
 *                      DD 求积 / BesselIAsym / BesselAsymCoeff）一律未动。
 *============================================================================*/
#ifndef XMATH_SPECIAL_BESSEL_XMI_BESSELCOMMON_H
#define XMATH_SPECIAL_BESSEL_XMI_BESSELCOMMON_H

#include "XMath/Core/Precision.h"

#include "../Constants/XmI_SpecialCommon.h"

#include <cmath>

namespace xm {
namespace sp {

/* DD 算术与 DD 内核（来自本层的 Elementary / Γ 私有头；**单一实现点**） */
using xm::special::Dd;
using xm::special::DdToDouble;
using xm::special::ddAdd;
using xm::special::ddDiv;
using xm::special::ddDivDouble;
using xm::special::ddLGammaAny;
using xm::special::ddMul;
using xm::special::ddMulDouble;
using xm::special::ddSub;
using xm::special::ExpKernelDd;
using xm::special::LogKernel;

/// 级数路径与积分路径的切换点（x）
/// @note **为什么是 3 而不是 4**：0F1 级数的条件数 ~ e^{x²/4} ⇒ x = 3 时 cond ≈ 9.5
///       （相对舍入 ~10 ulp），x = 4 时 cond ≈ 55（~55 ulp），x = 10 时 cond ≈ e²⁵
///       （**完全不可用**）⇒ 切换点必须落在 cond 仍可接受的位置。
constexpr double kBesselSeriesLimit = 3.0;

/// I 族的级数 / 渐近切换点（x）
/// @note I_ν 的 0F1 级数**各项同号 ⇒ 无相消**（条件数 ~1）⇒ 可以一直用到
///       x = 30（此时项的峰值 ~e^{x²/4} ≈ 1e97，仍在双精度范围内）；
///       x > 30 走渐近（最优截断误差 ~e^{−2x}√(4πx) ≤ 1e−25）。
constexpr double kBesselISeriesLimit = 30.0;

/// 积分路径每段的 Gauss–Legendre 节点数（粗档；细档用 2 倍）
constexpr int kBesselQuadNodes = 8;

/// 积分路径第二部分（∫_0^∞ e^{−νt−x·sinh t}dt）的分段数
constexpr int kBesselQuadSeg2 = 32;

/// 积分路径的尾部截断指数（e^{−x·sinh(t)} 的尾部 ≤ e^{−kBesselTailExp}）
constexpr double kBesselTailExp = 40.0;

/// Y 的 Schläfli 第二积分（e^{+νt} 支）的**尾部目标指数**
/// @note 该支的被积函数是 e^{νt − x·sinh t}：在 x > |ν| 时它在 t = 0 处导数
///       ν − x < 0 且此后更负 ⇒ **单调下降** ⇒ 尾部可按
///       e^{f(t_max)}/|f'(t_max)| 估计。目标指数取 80 ⇒ 尾 ≤ e^{−80} ≈ 1.8e−35。
constexpr double kBesselTailTarget = 80.0;

/// 幂级数的项数上限
constexpr int kBesselMaxSeriesTerms = 400;

/// Hankel 渐近展开的项数上限
constexpr int kBesselMaxAsymTerms = 120;

/// 级数收敛判据：末项相对末次部分和的量级
constexpr double kBesselSeriesEps = 1.0e-18;

/// 0F1 型级数（**DD 累加 + DD 递推**）：S = Σ_{k≥0} (−1)^k·q^k/(k!·(b)_k)
/// @param[in]  b  下参数（b + k 不得为 0，否则分母出现零）
/// @param[in]  q  自变量的平方（q = (x/2)²；**J 传 +q、I 传 −q** ⇒ 符号约定
///               与旧的 double 版完全一致）。**必须是 DD**：q 的 double 舍入
///               （相对 u/2）会经项号 k 放大成 ⟨k⟩·u 的**级数和**相对误差。
/// @param[out] sum  级数和（DD）
/// @param[out] cond 条件数 Σ|项|/|和|
/// @param[out] trunc 截断余项上界（**绝对**，相对级数和）
/// @return 是否收敛
/// @note **rev6 为什么把递推也搬进 DD**：旧路径（rec2）的项号递推用
///       **double** 的 q 与分母 (k+1)(b+k)：
///       ① q = fl((x/2)²) 的相对误差 u/2 ⇒ 第 k 项带 k·u/2 的相对误差；
///       ② 分母 fl((k+1)(b+k)) 同样带 ~u/2 的相对误差（b+k 需 53+log2(k) 位）。
///       两者都随项号**累积** ⇒ 级数和的相对误差 ≈ ⟨k⟩·u（x = 28 时
///       ⟨k⟩ ≈ 15…20 ⇒ 实测 **6.9e−16**，即 I 族整族偏 3 ulp；x = 7 时
///       ⟨k⟩ ≈ 5 ⇒ 5.4e−15，Y 族一般阶反射路径整族偏 6.1e−16）。
///       ⇒ 逐项改走 DD 后该项误差降到 ~1e−30（探针实测）。
/// @note 递推 term_{k+1} = −term_k·q/((k+1)(b+k))；**禁 pow**（22 篇 §4）。
inline bool BesselSeriesDd(double b, Dd q, Dd& sum, double& cond, double& trunc)
{
    sum = Dd{0.0, 0.0};
    cond = 1.0;
    trunc = 0.0;

    Dd term{1.0, 0.0};
    Dd absSum{0.0, 0.0};
    double prevAbs = 0.0;
    double lastRatio = 0.0;

    for (int k = 0; k < kBesselMaxSeriesTerms; ++k) {
        const double kk = static_cast<double>(k);
        /* 分母 (k+1)(b+k)：**DD**（b+k 需 53+log2(k) 位 ⇒ double 装不下） */
        const Dd den = ddMulDouble(ddAdd(Dd{b, 0.0}, Dd{kk, 0.0}), kk + 1.0);
        if (den.hi == 0.0) {
            return false; /* (b)_k 出现零 ⇒ 该点级数无定义 */
        }
        const double termAbs = std::fabs(DdToDouble(term));
        sum = ddAdd(sum, term);
        absSum = ddAdd(absSum, Dd{termAbs, 0.0});
        if ((k >= 1) && (termAbs <= (kBesselSeriesEps * std::fabs(DdToDouble(sum))))) {
            const double ratio = (prevAbs > 0.0) ? (termAbs / prevAbs) : 0.0;
            const double r = (ratio > lastRatio) ? ratio : lastRatio;
            if (r < 1.0) {
                /* 尾巴是几何级数：|tail| <= 末项/(1−比) */
                trunc = termAbs / (1.0 - r);
                const double s = std::fabs(DdToDouble(sum));
                cond = (s > 0.0) ? (std::fabs(DdToDouble(absSum)) / s) : 1.0;
                return true;
            }
        }
        prevAbs = termAbs;
        Dd next = ddDiv(ddMul(term, q), den);
        next = ddSub(Dd{0.0, 0.0}, next);
        if (!Xm_IsFinite(next.hi)) {
            return false; /* 项发散 ⇒ 该点级数不可用 */
        }
        if (prevAbs > 0.0) {
            const double r = std::fabs(DdToDouble(next)) / prevAbs;
            /* **rev3 修回归**：原写法 `lastRatio = (r > lastRatio) ? r : lastRatio`
             * 把"项比"记成了**全程最大值** ⇒ J 级数的**首两项比就是 1**
             * （t_0 = 1，t_1 = −x²/4 ⇒ |t_1|/|t_0| = x²/4；x = 2 时 = 1）
             * ⇒ `r < 1` 的收敛判据**永远不成立** ⇒ 级数跑到上限 ⇒ 返回 false
             * ⇒ **被测侧直接返回 XM_NUMERIC**（实测 BesselJ(0,2)、BesselI(0,2)
             * 等 134 个对账点状态码不符）。现只保留**上一个局部比**
             * （收敛判据处再取"最近两个局部比"的较大者作保险）。
             * **教训**：几何尾巴的界要用**局部**比，不能用全程最大比（级数项可以
             * 先增后减）。 */
            lastRatio = r;
        }
        term = next;
    }
    return false;
}

/// 贝塞尔级数的**前因子** (x/2)^ν / Γ(ν+1)（**DD**）
/// @param[in]  nu   阶（ν > −1 ⇒ Γ(ν+1) > 0；ν ≤ −1 时 Γ 的符号由 `sign` 给出）
/// @param[in]  x    自变量（x > 0）
/// @param[out] pref 前因子（DD，含 Γ 的符号）
/// @param[out] rel  前因子的相对误差上界
/// @return 是否可用
/// @note **rev2 为什么必须走 DD**：旧路径是 `Exp(ν·Log(t)) / GammaSigned(ν+1)`，
///       其中 `GammaSigned` 是 double 的 Stirling 乘积形式（**已删除**，见
///       `XmI_SpecialCommon.h` rev4）⇒ **实测 Γ(1.0) 给的是
///       0.99999999999999734（偏 12 ulp）** ⇒ 贝塞尔四族的每一个值都继承了那
///       12 ulp（实测 BesselJ(0,0.125) 偏 24 ulp、BesselY(0,0.5) 偏 57 ulp）。
///       DD 路径下 log|Γ| 的绝对误差 ~1e−30 ⇒ **log 域的指数放大被消除**。
inline bool BesselPrefactorDd(double nu, double x, Dd& pref, double& rel)
{
    const double t = 0.5 * x;
    if (!(t > 0.0)) {
        return false;
    }
    const Dd logT = LogKernel(t);
    if (!Xm_IsFinite(logT.hi)) {
        return false;
    }
    const Dd expo = ddMulDouble(logT, nu);
    const Dd powT = ExpKernelDd(expo);
    if (!Xm_IsFinite(powT.hi)) {
        return false;
    }
    int gsign = 1;
    double gamp = 1.0;
    const Dd lgam = ddLGammaAny(nu + 1.0, &gsign, &gamp);
    if (!Xm_IsFinite(lgam.hi)) {
        return false;
    }
    Dd gam = ExpKernelDd(lgam);
    if (gam.hi == 0.0) {
        return false; /* Γ 的极点（ν + 1 是非正整数） */
    }
    if (gsign < 0) {
        gam = ddSub(Dd{0.0, 0.0}, gam);
    }
    pref = ddDiv(powT, gam);
    rel = kExpDdRelTight + kGammaDdRelError;
    return Xm_IsFinite(pref.hi);
}

/// 一次贝塞尔计算的结果
struct BesselOut {
    double value;  ///< 函数值
    double trunc;  ///< 截断误差上界（级数）/ 估计（渐近）
    double cond;   ///< 级数条件数（渐近路径为 1）
};

/// J_ν(x) 的幂级数路径（**DD**）
/// @param[in]  nu  阶（ν > −1）
/// @param[in]  x   自变量（x > 0）
/// @param[out] value 结果（DD）
/// @param[out] trunc 截断余项的**绝对**上界（已乘前因子）
/// @param[out] rel   前因子的相对误差上界
/// @return 是否可用
/// @note J_ν(x) = (x/2)^ν/Γ(ν+1)·0F1(ν+1; −(x/2)²)。
inline bool BesselJSeriesDd(double nu, double x, Dd& value, double& trunc, double& rel)
{
    const double t = 0.5 * x;
    Dd sum{0.0, 0.0};
    double cond = 1.0;
    double strunc = 0.0;
    /* q = (x/2)² 在 **DD** 里算（0.5·x 精确 ⇒ t 精确 ⇒ t² 的误差 ~1e−32） */
    const Dd tDd{t, 0.0};
    if (!BesselSeriesDd(nu + 1.0, ddMul(tDd, tDd), sum, cond, strunc)) {
        return false;
    }
    Dd pref{0.0, 0.0};
    double prel = 0.0;
    if (!BesselPrefactorDd(nu, x, pref, prel)) {
        return false;
    }
    value = ddMul(pref, sum);
    trunc = strunc * std::fabs(DdToDouble(pref));
    rel = prel;
    return Xm_IsFinite(value.hi);
}

/// I_ν(x) 的幂级数路径（**DD**；各项同号 ⇒ 无相消）
/// @param[in]  nu  阶（ν > −1）
/// @param[in]  x   自变量（x > 0）
/// @param[out] value 结果（DD）
/// @param[out] trunc 截断余项的**绝对**上界（已乘前因子）
/// @param[out] rel   前因子的相对误差上界
/// @return 是否可用
/// @note I_ν(x) = (x/2)^ν/Γ(ν+1)·0F1(ν+1; +(x/2)²)。
inline bool BesselISeriesDd(double nu, double x, Dd& value, double& trunc, double& rel)
{
    const double t = 0.5 * x;
    Dd sum{0.0, 0.0};
    double cond = 1.0;
    double strunc = 0.0;
    /* q = −(x/2)² 在 **DD** 里算（rev6：见 BesselSeriesDd 的说明） */
    const Dd tDd{t, 0.0};
    const Dd qDd = ddSub(Dd{0.0, 0.0}, ddMul(tDd, tDd));
    if (!BesselSeriesDd(nu + 1.0, qDd, sum, cond, strunc)) {
        return false;
    }
    Dd pref{0.0, 0.0};
    double prel = 0.0;
    if (!BesselPrefactorDd(nu, x, pref, prel)) {
        return false;
    }
    value = ddMul(pref, sum);
    trunc = strunc * std::fabs(DdToDouble(pref));
    rel = prel;
    return Xm_IsFinite(value.hi);
}

/// Hankel 渐近系数 a_k(ν)（递推）
/// @param[in] ak  前一个系数 a_k（k = 0 时传 1.0）
/// @param[in] nu  阶
/// @param[in] k   当前下标（求 a_{k+1} 时传 k）
/// @return a_{k+1}
inline double BesselAsymCoeff(double ak, double nu, int k)
{
    const double kk = static_cast<double>(k);
    const double odd = (2.0 * kk) + 1.0;
    return (ak * ((4.0 * nu * nu) - (odd * odd))) / ((kk + 1.0) * 8.0);
}

/// I_ν(x) 的渐近展开核（DLMF 10.40.1；**DD 装配**）
/// @param[in]  nu  阶
/// @param[in]  x   自变量（x > 0）
/// @param[out] out 结果
/// @param[out] rel 相对误差上界（成功时写入）
/// @note I_ν(x) ~ e^x/√(2πx)·Σ (−1)^k a_k(ν)/x^k（各项按最优截断停止）。
/// @note **rev4 为什么把装配搬进 DD**：归一因子必须走 log 形式（e^x 先行上溢），
///       而 `logNorm = x − ½·log(2πx)` 在 **double** 里的**表示误差**是 u·|logNorm|
///       （x = 60 时 |logNorm| ≈ 57 ⇒ 绝对误差 6.3e−15 ⇒ 指数化后相对误差 6.3e−15
///       ≈ **28 ulp** ⇒ 实测 BesselI(0, 60) 偏 26 ulp）。logNorm 在 DD 里组装后
///       绝对误差 ~1e−30 ⇒ 指数化后相对误差 ~1e−30（只剩末位一次舍入）。
///       残余项：log 的自变量 2πx 的相对误差 u ⇒ log 的绝对误差 u ⇒ 最终相对误差
///       ½u ≈ 0.25 ulp（**可接受**，如实计入 rel）。
inline void BesselIAsym(double nu, double x, BesselOut& out, double& rel)
{
    double ak = 1.0;
    double xk = 1.0;
    double sum = 0.0;
    double lastMag = 0.0;

    for (int k = 0; k < kBesselMaxAsymTerms; ++k) {
        const double term = ak * xk;
        sum += (((k % 2) == 0) ? term : -term);
        const double mag = std::fabs(term);
        ak = BesselAsymCoeff(ak, nu, k);
        xk /= x;
        lastMag = mag;
        if ((k > 1) && (std::fabs(ak * xk) > mag)) {
            break;
        }
    }

    /* 归一因子 e^x/√(2πx)：用 log 形式组装，避免 e^x 先行上溢 */
    const double absSum = std::fabs(sum);
    if (!(absSum > 0.0)) {
        out.value = 0.0;
        out.trunc = 0.0;
        out.cond = 1.0;
        rel = 0.0;
        return;
    }
    const double sign = (sum < 0.0) ? -1.0 : 1.0;
    const Dd logNorm = ddSub(Dd{x, 0.0}, ddMulDouble(LogKernel(2.0 * kPi * x), 0.5));
    const Dd vdd = ExpKernelDd(ddAdd(logNorm, LogKernel(absSum)));
    out.value = sign * DdToDouble(vdd);
    /* 截断估计：末项与级数之比（相对量）乘回值的绝对量级 */
    out.trunc = std::fabs(out.value) * (lastMag / absSum);
    out.cond = 1.0;
    /* 相对界：DD 装配的残余（自变量 2πx 的 u ⇒ log 绝对误差 u ⇒ ½u）
       + 级数求和的舍入（u·Σ|项|/|和| ≤ 1.5u）+ 末位一次舍入（u） */
    rel = (3.0 * XM_REAL_EPSILON);
}

} /* namespace sp */
} /* namespace xm */

#endif /* XMATH_SPECIAL_BESSEL_XMI_BESSELCOMMON_H */
