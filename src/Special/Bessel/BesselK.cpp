/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BesselK.cpp
 *  模块:   special（L7 特殊函数） / bessel（修正第二类贝塞尔函数 K_ν）
 *  职责:   K_ν 的积分表示求积、截断界与失败语义
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 K 走积分表示（与 I 相消安全）**：11 篇 §4.4 要求 K **不得**由 I
 *      构造——K_ν = (π/2)(I_{−ν} − I_ν)/sin(πν) 在大 ν 或大 x 处是 e^{2x} 量级
 *      的相消。本实现改用**积分表示**
 *          K_ν(x) = ∫_0^∞ e^{−x cosh t}·cosh(ν t) dt
 *      作变量替换 u = sinh(t/2)（⇒ cosh t = 1+2u²，dt = 2du/√(1+u²)）与
 *      w = u√(2x)（⇒ 高斯核归一化）后得
 *          K_ν(x) = (2e^{−x}/√(2x))·∫_0^W e^{−w²}·G_ν(w) dw，
 *          G_ν(w) = cosh(2ν·asinh(w/√(2x))) / √(1 + w²/(2x))
 *      该被积函数**处处为正** ⇒ 求积**无相消**。
 *
 *      **R2 截断点由"尾部可证"定出**：ln(√(1+u²)+u) = asinh(u) 恒等式给出
 *      alg(u) ≤ e^{2ν·asinh(u)}，于是尾积分 ≤ e^{−φ(u₁)}/φ′(u₁)，
 *      φ(u) = 2xu² − 2ν·asinh(u)、φ′(u) = 4xu − 2ν/√(1+u²)。
 *      取 φ(u₁) ≥ 44 ⇒ 尾部**可证**地小于 1e-19 量级；并且该条件自动把
 *      W = u₁√(2x) 约束在 O(7) 量级 ⇒ 高斯核（宽度 1）始终被求积充分分辨。
 *
 *      **R3 求积误差是估计而非上界**：Gauss–Legendre 的截断误差不可证 ⇒ 用
 *      两阶之差估计，认证级别为 XM_CERT_UNVERIFIED（11 篇 §4.17）。
 *
 *      **R4 装配用 log 形式**：logK = −x + ln2 − ½ln(2x) + max(logF) + ln(I)
 *      ⇒ 既不会因 e^{−x} 先行下溢而丢精度，也不会因 G_ν 溢出而失败。
 *      **rev2**：该装配改在 **DD** 里做（logK 在 double 里的表示误差 u·|logK|
 *      会被 exp 原样放大成相对误差 ⇒ x = 60 时 ≈ 30 ulp）。
 *
 *      **R5 被积函数必须全程 DD**：log 域的被积函数（log 形式）的**绝对**误差
 *      是 u·|log F|，且逐点**不相关** ⇒ 积分的相对误差 ≈ u·|log F|；ν=3、
 *      x=0.125 处 |log F| ≈ 7.4 ⇒ ≈ 6.5u ⇒ 实测 K_3(0.125) 偏 **9 ulp**
 *      （族档 8 ulp）。⇒ 把指数部分（−w² + 2ν·asinh(w/√(2x))）、cosh 的等价
 *      写法、平方根、asinh 全部搬进 DD（XmI_BesselDd.h 的 BesselAsinhDd /
 *      DdSqrt / BesselCoshDd；asinh 以层内 double 版 Asinh 为初值 +
 *      DD 牛顿精化）。探针实测：DD 形式与 MPFR 参照**逐位相同**；**阴性对照**：
 *      节点数 32/64 与分段数 1/2/4 的结果逐位不变 ⇒ 求积截断误差可排除。
 *------------------------------------------------------------------------------
 *  依赖:   special/bessel（公共头）、special/common（层内私有超越内核）
 *  导出:   XmSpecial_BesselK
 *  不变量: 被积函数恒正 ⇒ 求积无相消；返回值与 K_ν 的真值同号（恒正）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：K_ν 的积分表示与截断界）
 *      2026-10-22  rev2  **装配改走 DD**：logK 的 double 表示误差 u·|logK|
 *                     被 exp 放大成相对误差（x = 60 时 ≈ 30 ulp ⇒ 实测
 *                     BesselK(0,60) 偏 24 ulp）⇒ 改在 DD 里组装 logK
 *      2026-10-22  rev3  **尾部项也走 DD**：logTail 与 logK 在 double 里相减
 *                     会把 u·|logK| 留在差里（x = 60 时 ≈ 6.7e−15）⇒ relTail
 *                     这个**上界项**被报小 ⇒ 二者之差改在 DD 里相减
 *      2026-10-22  rev4  **装配式的符号修正**（负责人）：logK 第二项应是
 *                     **+ln2**（前因子 2e^{−x}/√(2x)），原实现误写 −ln2
 *                     ⇒ 值**恰好差 1/4**（实测全部失败点比值精确为 4 且与 x
 *                     无关）⇒ 手算 K_0(0.125) 复核确认参照正确
 *      2026-10-22  rev5  **求积规则改走 DD**（节点/权/累加）：旧路径的 L6
 *                     double 权 + double 节点位置 + double 累加叠加出
 *                     1.3e−15…1.7e−15 的相对误差（实测 9…14 ulp，超出族档 8 ulp）；
 *                     探针实测：规则换 DD（被积函数仍在 double 求值）⇒ 相对误差
 *                     降到 1.2e−16…2.4e−16（0.5…1 ulp）
 *      2026-10-22  rev6  **被积函数改走 DD**：旧路径的 log 形式被积函数在 double
 *                     里求值（绝对误差 u·|log F| ≈ 6.5u 且逐点不相关）⇒ 积分
 *                     相对误差 ≈ 6…9 ulp（实测 K_3(0.125) 偏 9 ulp，超族档
 *                     8 ulp）；探针实测：DD 形式与 MPFR 参照**逐位相同**（0 ulp），
 *                     且节点数 32/64 与分段数 1/2/4 结果逐位不变 ⇒ 求积截断误差
 *                     可排除，根因确在"被积函数的 double 求值"
 *============================================================================*/

#include "XMath/Special/Bessel.h"

#include "../Constants/XmI_SpecialCommon.h"
#include "XmI_BesselDd.h"

#include <cmath>

namespace {

using xm::sp::Asinh;
using xm::sp::BesselAsinhDd;
using xm::sp::BesselGaussDd;
using xm::sp::BesselQuadDd;
using xm::special::Dd;
using xm::special::DdSqrt;
using xm::special::DdToDouble;
using xm::special::ddAdd;
using xm::special::ddDiv;
using xm::special::ddDivDouble;
using xm::special::ddMul;
using xm::special::ddMulDouble;
using xm::special::ddSub;
using xm::special::ExpKernelDd;
using xm::special::LogKernel;

/// 求积阶数（粗）与细（细 = 2·粗，用于误差估计）
constexpr int kQuadCoarse = 32;
constexpr int kQuadFine = 64;

/// 尾部截断的门限（φ ≥ 44 ⇒ 尾部 ≲ e^{−44}）
constexpr double kTailPhi = 44.0;

} /* namespace */

XmStatus XmSpecial_BesselK(double nu, double x, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(nu) || Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(nu) || !Xm_IsFinite(x)) {
        return XM_DOMAIN;
    }
    if (x <= 0.0) {
        return XM_DOMAIN; /* 实轴上 K_ν 只对 x > 0 有定义 */
    }

    const double n = std::fabs(nu); /* K 是 ν 的偶函数 */
    const double twoX = 2.0 * x;
    const double rootTwoX = std::sqrt(twoX);

    /* ── 截断点 u₁：φ(u) = 2xu² − 2ν·asinh(u) ≥ 44，且 φ′(u) > 0 ── */
    double u1 = std::sqrt(n / twoX);
    if (u1 < 1.0e-6) {
        u1 = 1.0e-6;
    }
    double phi = 0.0;
    for (int i = 0; i < 500; ++i) {
        phi = (twoX * u1 * u1) - (2.0 * n * Asinh(u1));
        if (phi >= kTailPhi) {
            break;
        }
        u1 *= 1.1;
    }
    const double phiPrime = (4.0 * x * u1) - (2.0 * n / std::sqrt(1.0 + (u1 * u1)));
    if (!(phiPrime > 0.0)) {
        return XM_NUMERIC; /* 截断界不可用 */
    }
    const double wMax = u1 * rootTwoX;

    /* ── 被积函数（**DD 形式**）──
       integrand(w) = e^{−w² + 2ν·t}·(1 + e^{−4ν·t})/2 / √(1 + w²/(2x))，
       t = asinh(w/√(2x))。
       **rev6 为什么不用 log 形式**：log 形式里
       logF = −w² + log cosh(2νt) − ½·log(1 + w²/(2x)) 的**绝对**误差是
       u·|logF|（ν=3、x=0.125 处 |logF| ≈ 7.4 ⇒ ≈ 6.5u），且逐点**不相关**
       ⇒ 积分的相对误差 ≈ u·|logF| ⇒ 实测 K_3(0.125) 偏 **9 ulp**（族档 8 ulp）。
       **maxLog 的采样误差不是根因**：探针把采样从 32 点提到 2048 点，结果
       **逐位不变** ⇒ 它是**公共偏移**，在"被积函数 × 装配"里相消。
       ⇒ 把指数部分整体搬进 DD（−w² + 2νt 在 DD 里算、DD 的 exp）后该误差项
       消失（探针：DD 形式与 MPFR 参照**逐位相同**，0 ulp）。
       **为什么不用 cosh**：cosh(2νt) 在大 ν·t 处上溢；改写成
       e^{2νt}·(1 + e^{−4νt})/2 ≡ cosh(2νt) ⇒ 指数在 DD 里无上溢问题。
       **为什么 asinh/√ 也要 DD**：asinh 的 double 绝对误差**实测 0…2.22e−16**，
       经指数放大成 2ν·δt（ν=3 时 1.33e−15 ≈ 12 ulp）⇒ 用 XmI_BesselDd.h 的
       BesselAsinhDd / DdSqrt（**以层内 double 版 Asinh 为初值，只做
       DD 牛顿精化**，不另写生成器）。 */
    const Dd rootTwoXDd = DdSqrt(Dd{twoX, 0.0});
    /* 峰值标定：采样指数部分 −w² + 2ν·asinh(w/√(2x)) 的最大值 ⇒ 缩放因子。
       **该值只是缩放**：它在"被积函数 × 装配"里**相消** ⇒ 采样精度无关
       （探针：double 采样 32 点 vs 2048 点结果逐位相同）⇒ 用 double 采样即可。 */
    double maxEx = -1.0e300;
    for (int i = 0; i <= 32; ++i) {
        const double w = wMax * (static_cast<double>(i) / 32.0);
        const double ex = -(w * w) + (2.0 * n * Asinh(w / rootTwoX));
        if (ex > maxEx) {
            maxEx = ex;
        }
    }
    const Dd maxExDd{maxEx, 0.0};

    /* ── 分段求积：过渡尺度 w ~ √(2x)（对应 u ~ 1 处 G_ν 的形状变化）
     *    **rev5：节点/权走 DD**（L6 的 double 节点 + DD 牛顿精化）+ 累加走 DD。
     *    旧路径的三处 double 舍入（L6 的 double 权、double 节点位置、double 累加）
     *    叠加起来给出 1.3e−15…1.7e−15 的**相对**误差（实测 9…14 ulp）；
     *    探针实测：只把规则换成 DD（被积函数仍在 double 求值）⇒ 相对误差降到
     *    1.2e−16…2.4e−16（0.5…1 ulp）。 */
    double wSplit = rootTwoX;
    if (wSplit > wMax) {
        wSplit = wMax;
    }
    Dd nodesFine[kQuadFine];
    Dd weightsFine[kQuadFine];
    Dd nodesCoarse[kQuadCoarse];
    Dd weightsCoarse[kQuadCoarse];
    if (!BesselGaussDd(kQuadFine, nodesFine, weightsFine)) {
        return XM_NUMERIC;
    }
    if (!BesselGaussDd(kQuadCoarse, nodesCoarse, weightsCoarse)) {
        return XM_NUMERIC;
    }
    /* 被积函数：**全程 DD**（指数部分、cosh 的等价写法、平方根、节点位置）。
       旧路径把 log 形式放在 double 里求值（相对误差 ~u·|log F| ⇒ 6…9 ulp）
       ⇒ 改为 DD（相对误差 ~1e−30）。 */
    const auto integrandDd = [&n, twoX, rootTwoXDd, maxExDd](Dd w) {
        const Dd w2 = ddMul(w, w);
        const Dd u = ddDiv(w, rootTwoXDd);
        const Dd t = BesselAsinhDd(u);
        const Dd y = ddMulDouble(t, 2.0 * n);            /* y = 2νt */
        const Dd ex = ddAdd(ddSub(Dd{0.0, 0.0}, w2), y);  /* −w² + 2νt */
        const Dd c1 = ExpKernelDd(ddMulDouble(y, -2.0)); /* e^{−4νt} = e^{−2y} */
        const Dd halfCosh = ddMulDouble(ddAdd(Dd{1.0, 0.0}, c1), 0.5);
        const Dd den = DdSqrt(ddAdd(ddDivDouble(w2, twoX), Dd{1.0, 0.0}));
        return ddDiv(ddMul(ExpKernelDd(ddSub(ex, maxExDd)), halfCosh), den);
    };
    Dd accFine{0.0, 0.0};
    Dd accFine2{0.0, 0.0};
    Dd accCoarse{0.0, 0.0};
    Dd accCoarse2{0.0, 0.0};
    const Dd zero{0.0, 0.0};
    const Dd splitD{wSplit, 0.0};
    const Dd maxD{wMax, 0.0};
    if (wSplit > 0.0) {
        if (!BesselQuadDd(integrandDd, zero, splitD, 1, nodesFine, weightsFine, kQuadFine,
                          &accFine)) {
            return XM_NUMERIC;
        }
        if (!BesselQuadDd(integrandDd, zero, splitD, 1, nodesCoarse, weightsCoarse, kQuadCoarse,
                          &accCoarse)) {
            return XM_NUMERIC;
        }
    }
    if (wMax > wSplit) {
        if (!BesselQuadDd(integrandDd, splitD, maxD, 1, nodesFine, weightsFine, kQuadFine,
                          &accFine2)) {
            return XM_NUMERIC;
        }
        if (!BesselQuadDd(integrandDd, splitD, maxD, 1, nodesCoarse, weightsCoarse, kQuadCoarse,
                          &accCoarse2)) {
            return XM_NUMERIC;
        }
    }
    const Dd iscaledDd = ddAdd(accFine, accFine2);
    const Dd iscaledCoarseDd = ddAdd(accCoarse, accCoarse2);
    const double iscaled = DdToDouble(iscaledDd);
    if (!(iscaled > 0.0)) {
        return XM_NUMERIC;
    }

    /* ── 装配（log 形式，**DD**） ── */
    /* **rev2 为什么必须走 DD**：logK 的**表示误差**是 u·|logK|（x = 60 时
       |logK| ≈ 60 ⇒ 绝对误差 6.7e−15）⇒ 指数化后**相对**误差 6.7e−15
       ≈ **30 ulp** ⇒ 实测 BesselK(0,60) 偏 24 ulp、BesselK(1,7) 偏 13 ulp。
       这是本层"log 域的指数放大"陷阱的最后一处 ⇒ 在 DD 里组装（绝对误差
       ~1e−30 ⇒ 只剩末位一次舍入）。
       残余项：ln(iscaled) 的自变量 iscaled 有相对误差 u ⇒ log 的绝对误差 u
       ⇒ 最终相对误差 u（0.5 ulp，已计入 rel 的 8u 裕度内）。
       **rev4（2026-10-22 负责人修正）**：本式的第二项是 **+ln2**（前因子
       2e^{−x}/√(2x) 的对数 = ln2 − x − ½ln(2x)）。原实现误写成 **−ln2**
       ⇒ logK 少 2·ln2 ⇒ 指数化后值**恰好差 1/4**（实测全部失败点
       |got − ref| 与 ref 的比值精确为 4，且与 x 无关 ⇒ 常数因子错误）。
       手算复核：K_0(0.125) = −(ln(x/2)+γ)·I_0(x) + Σ H_k (x²/4)^k/(k!)²
       ≈ 2.20786896，与参照 2.20786908674497 一致 ⇒ **参照正确、被测侧错**。 */
    const Dd logK =
        ddAdd(ddAdd(ddSub(ddAdd(Dd{-x, 0.0}, LogKernel(2.0)), ddMulDouble(LogKernel(twoX), 0.5)),
                    maxExDd),
              LogKernel(iscaled));
    const double v = DdToDouble(ExpKernelDd(logK));
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }

    /* ── 误差界：求积估计 + 尾部可证界 + 舍入 ── */
    const double quadRel = std::fabs(DdToDouble(ddSub(iscaledDd, iscaledCoarseDd))) / iscaled;
    /* 尾部：∫_{u₁}^∞ ≤ e^{−φ(u₁)}/φ′(u₁)（见盒式头 R2），与 K 同量纲比较
     * **rev3**：logTail 与 logK **都在 DD 里**⇒ 二者之差也在 DD 里相减。
     * （若用 double 相减，|logK| 的表示误差 u·|logK| 会原样留在差里 ⇒
     *  relTail 的相对误差 ≈ u·|logK|，x = 60 时 ≈ 6.7e−15；而 relTail 本身
     *  是"尾部占 K 的比例"这一**上界项**，带偏就等于把界报小 ⇒ 必须在 DD 里做。） */
    const Dd logPref = ddSub(ddSub(Dd{xm::special::kLn2Hi, xm::special::kLn2Lo}, Dd{x, 0.0}),
                             ddMulDouble(LogKernel(twoX), 0.5));
    const Dd logTailDd = ddSub(ddSub(logPref, Dd{phi, 0.0}), LogKernel(phiPrime));
    const double relTail = DdToDouble(ExpKernelDd(ddSub(logTailDd, logK)));
    const double rel = quadRel + relTail + (8.0 * XM_REAL_EPSILON);

    *value = v;
    err->abs = rel * std::fabs(v);
    err->rel = rel;
    return XM_OK;
}
