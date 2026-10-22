/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_BesselDd.h
 *  模块:   special（L7 特殊函数） / bessel（族内私有 DD 核）
 *  职责:   贝塞尔四族的 DD 计算核（相位 / 求积节点 / 分段求积 / ν-正则级数）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 相位必须走 DD**：Schläfli 积分的被积函数 cos(ντ − x·sinτ) 的相位
 *      量级 ~x ⇒ 相位在 double 里的**表示误差** u·x（x = 25 时 2.8e−15）会被
 *      三角函数原样放大 ⇒ 积分的**绝对**误差 ~3e−16（实测，见交付报告）。J 的
 *      零点附近 |J| 远小于"自然尺度"（J_2.5(25) = 2.0e−3，尺度 0.16 ⇒ 小 78 倍）
 *      ⇒ 绝对误差 3e−16 变成相对误差 1.7e−13（实测 1502 ulp）。⇒ 相位、节点、
 *      段端点、累加**全部**在 DD 里做（实测：精化后 J_1(7) 与 MPFR 参照**逐位
 *      相同**）。
 *
 *      **R2 节点必须 DD 精化**：L6 的 Gauss–Legendre 节点是 double 档（实测节点
 *      误差 ~1e−16），它对积分的**绝对**误差贡献 ~1.5e−16 ⇒ 与相位误差同量级
 *      ⇒ 只修相位不够。**L6 仍是节点生成的唯一实现点**（D-26）：本层取 L6 的
 *      节点做**初值**，在 DD 里对 Legendre 多项式做牛顿迭代精化到**数学根**
 *      （~1e−32），权按 w = 2/((1−x²)·P′(x)²) 在 DD 里重算（Σw = 2 ± 1 ulp）。
 *
 *      **R3 段端点必须走 DD**：分段端点 a_i = i·π/N 在 double 里的误差 u·π
 *      （3.5e−16）经 x·sinτ 放大 ⇒ 与相位误差同量级 ⇒ 端点也在 DD 里算
 *      （π 取 kPiHi + kPiLo，和的误差 ~1e−32）。
 *
 *      **R4 整数阶 Y 的 ν-正则级数走 DD**：原 double 路径有两个系统性误差源：
 *      ① 层内共享头的 double 版 `LogGamma`（**已删除**，见
 *      `XmI_SpecialCommon.h` rev4）给的是 **7.105e−15** 而不是 0
 *      （log 域的大数相消：累加 −Σln k 与 Stirling 项各自带 ~u·|ln Γ| 的误差）
 *      ⇒ 前因子 t^n/n! 整体偏 7.1e−15 ⇒ **Y_0(0.125) 偏 43 ulp、Y_1(2) 偏
 *      270 ulp**（实测）；② 调和数 H_k 的 double 累加误差。⇒ 改用 DD 的
 *      log|Γ|（ddLGammaAny）+ DD 调和数 ⇒ 该族误差降到 ~1 ulp。
 *
 *      **R5 为什么 Y 的 ν-正则公式要重排**：原始公式
 *      Y_n = [∂J_ν/∂ν|_{ν=n} + (−1)^n·∂J_ν/∂ν|_{ν=−n}]/π 里，前两项各自带
 *      一个**不同的**前因子（t^n/n! 与 t^{−n}/(n−1)!），在 DD 里直接相加会
 *      出现 10^30 量级的相消。重排成
 *          Y_n = [ P_n + R_n − Q_n ] / π，
 *      其中 P_n = Σ (−1)^k t^{2k+n}/(k!(k+n)!)·(ln t − H_{k+n} + γ)、
 *      R_n = Σ (−1)^k t^{2k+n}/(k!(k+n)!)·(ln t − H_k + γ)、
 *      Q_n = Σ_{k=0}^{n−1} t^{2k−n}(n−k−1)!/k!，
 *      三项**同量纲**（Q_n 是主项、P_n+R_n 是修正）⇒ DD 里无相消损失。
 *
 *      **R6 K 族的被积函数必须全程 DD**：K 的积分表示若在 log 域求值，被积函数
 *      的**绝对**误差是 u·|log F|（ν=3、x=0.125 处 |log F| ≈ 7.4 ⇒ ≈ 6.5u），
 *      且逐点**不相关** ⇒ 积分的相对误差 ≈ u·|log F| ⇒ 实测 K_3(0.125) 偏
 *      **9 ulp**（族档 8 ulp）。探针实测：把指数部分、cosh 的等价写法、平方根、
 *      asinh 全部搬进 DD 后 ⇒ K_3(0.125) 与 MPFR 参照**逐位相同**（0 ulp）；
 *      同一探针的**阴性对照**：节点数 32/64 与分段数 1/2/4 的结果**逐位不变**
 *      ⇒ 求积截断误差可排除，根因确在"被积函数的 double 求值"。
 *      asinh 用**层内 double 版 Asinh 作初值 + DD 牛顿精化**（不另写生成器）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、special/common（层内私有内核）、
 *          special/elementary（DD 算术）、numeric/quadrature（L6 规则生成）
 *  导出:   SinCosDd、LegendreDd、BesselGaussDd、BesselQuadDd、
 *          BesselIntegralPairDd、BesselYRegularDd
 *  不变量: ① BesselGaussDd 的节点满足 |P_n(x)| ≤ 1e−30 且 Σw = 2（±1 ulp）；
 *          ② BesselQuadDd 的段端点与 π 的偏差 ≤ 1e−32；
 *          ③ BesselYRegularDd 的输出与 double 版**逐位相同**或更好
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（贝塞尔四族的 DD 计算核：相位 / 节点 / 求积 / 级数）
 *      2026-10-22  rev2  补 K 族需要的 DD 平方根 / cosh / asinh（Newton 精化）
 *============================================================================*/
#ifndef XMATH_SPECIAL_BESSEL_XMI_BESSELDD_H
#define XMATH_SPECIAL_BESSEL_XMI_BESSELDD_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include "XmI_BesselCommon.h"

#include <cmath>
#include <cstdint>
#include <vector>

namespace xm {
namespace sp {

/* DD 算术与内核（来自层内 Elementary / Γ 私有头；**单一实现点**） */
using xm::special::Dd;
using xm::special::DdToDouble;
using xm::special::ddAdd;
using xm::special::ddDiv;
using xm::special::ddDivDouble;
using xm::special::ddLGammaAny;
using xm::special::ddMul;
using xm::special::ddMulDouble;
using xm::special::ddSub;
using xm::special::ddTwoProd;
using xm::special::DdSqrt;
using xm::special::ExpKernelDd;
using xm::special::LogKernel;

/// π 的 DD 表示（头段 + 尾段；和的误差 ~1e−32）
inline Dd BesselPiDd()
{
    return Dd{xm::special::kPiHi, xm::special::kPiLo};
}

/// Euler–Mascheroni 常数的 DD 表示（头段 + 尾段）
inline Dd BesselEulerDd()
{
    return Dd{xm::special::kEulerGamma, xm::special::kEulerGammaLo};
}

/// sin / cos 的 **DD 参数**求值（DD 结果）
/// @param[in]  w 自变量（DD）
/// @param[out] s sin(w) 的 DD 近似
/// @param[out] c cos(w) 的 DD 近似
/// @note 归约：q = round(w·2/π)（DD 商 ⇒ 商的绝对误差 ≤ |w|·2^−106），
///       r = w − q·(π/2)（π/2 取 kPi2Hi/kPi2Lo/kPi2Tail 三段 ⇒ 误差 ~1e−32），
///       再用 14/16 项 Taylor 求 sin/cos（截断 ≤ 5.6e−26）。
/// @note **与层内 double 版 SinCosKernel 的差别**：后者只接受 double 自变量，
///       而本族的相位（ντ − x·sinτ）**必须在 DD 里算** ⇒ 归约也必须吃 DD 自变量。
inline void SinCosDd(Dd w, Dd* s, Dd* c)
{
    const Dd prod = ddAdd(ddTwoProd(w.hi, xm::special::kTwoOverPiHi),
                          ddMulDouble(w, xm::special::kTwoOverPiLo));
    const double q = std::nearbyint(prod.hi);
    const Dd t1 = ddTwoProd(q, xm::special::kPi2Hi);
    const Dd t2 = ddTwoProd(q, xm::special::kPi2Lo);
    const Dd t3 = ddTwoProd(q, xm::special::kPi2Tail);
    const Dd r = ddSub(w, ddAdd(ddAdd(t1, t2), t3));
    const Dd sr = xm::special::ddSinTaylor(r);
    const Dd cr = xm::special::ddCosTaylor(r);
    int64_t qm = static_cast<int64_t>(q) % 4;
    if (qm < 0) {
        qm += 4;
    }
    switch (qm) {
        case 0:
            *s = sr;
            *c = cr;
            break;
        case 1:
            *s = cr;
            *c = ddSub(Dd{0.0, 0.0}, sr);
            break;
        case 2:
            *s = ddSub(Dd{0.0, 0.0}, sr);
            *c = ddSub(Dd{0.0, 0.0}, cr);
            break;
        default:
            *s = ddSub(Dd{0.0, 0.0}, cr);
            *c = sr;
            break;
    }
}

/// Legendre 多项式与其导数（DD）
/// @param[in]  n  次数（n ≥ 0）
/// @param[in]  x  自变量（DD）
/// @param[out] p  P_n(x)（DD）
/// @param[out] dp P'_n(x)（DD）
/// @note 递推：P_k = ((2k−1)·x·P_{k−1} − (k−1)·P_{k−2})/k；
///       P'_k = ((2k−1)·(P_{k−1} + x·P'_{k−1}) − (k−1)·P'_{k−2})/k。
///       **不变式**：进入第 k 轮时 pk = P_{k−1}、pm2 = P_{k−2}、
///       dk = P'_{k−1}、dm2 = P'_{k−2}。
/// @note |x| ≤ 1 时 |P_k| ≤ 1 ⇒ 递推**无增长** ⇒ DD 的舍入不被放大。
inline void LegendreDd(int n, Dd x, Dd* p, Dd* dp)
{
    if (n == 0) {
        *p = Dd{1.0, 0.0};
        *dp = Dd{0.0, 0.0};
        return;
    }
    Dd pk{x.hi, x.lo};  /* P_1 */
    Dd dk{1.0, 0.0};   /* P'_1 */
    Dd pm2{1.0, 0.0};  /* P_0 */
    Dd dm2{0.0, 0.0};  /* P'_0 */
    for (int k = 2; k <= n; ++k) {
        const double kk = static_cast<double>(k);
        const Dd t1 = ddMul(ddMulDouble(pk, (2.0 * kk) - 1.0), x);
        const Dd t2 = ddMulDouble(pm2, kk - 1.0);
        const Dd pkNew = ddDivDouble(ddSub(t1, t2), kk);
        Dd u1 = ddAdd(pk, ddMul(x, dk));
        u1 = ddMulDouble(u1, (2.0 * kk) - 1.0);
        const Dd u2 = ddMulDouble(dm2, kk - 1.0);
        const Dd dkNew = ddDivDouble(ddSub(u1, u2), kk);
        pm2 = pk;
        pk = pkNew;
        dm2 = dk;
        dk = dkNew;
    }
    *p = pk;
    *dp = dk;
}

/// Gauss–Legendre 规则（**L6 的 double 节点 + DD 精化** + DD 权）
/// @param[in]  n  节点数（1 ≤ n ≤ 64）
/// @param[out] nodes  节点（DD，升序）
/// @param[out] weights 权（DD，Σw = 2）
/// @return 是否成功
/// @note **不另写节点生成器**（L6 的 D-26 纪律）：节点**初值**来自
///       `XmNumeric_GaussLegendreRule`（L6 的唯一实现点），本函数只把它
///       **精化到 DD 精度**（牛顿迭代求 Legendre 方程的数学根）⇒ 节点误差
///       ~1e−32（double 档实测 ~1e−16）。
/// @note 权按闭式 w = 2/((1−x²)·P′(x)²) 在 DD 里重算（数学根处的精确权）。
inline bool BesselGaussDd(int n, Dd* nodes, Dd* weights)
{
    if ((n < 1) || (n > 64)) {
        return false;
    }
    std::vector<double> nx(static_cast<size_t>(n));
    std::vector<double> nw(static_cast<size_t>(n));
    XmErrBound err{0.0, 0.0};
    if (XmNumeric_GaussLegendreRule(static_cast<int32_t>(n), nx.data(), nw.data(), &err) != XM_OK) {
        return false;
    }
    for (int i = 0; i < n; ++i) {
        Dd x{nx[static_cast<size_t>(i)], 0.0};
        bool ok = true;
        for (int it = 0; it < 4; ++it) {
            Dd p{0.0, 0.0};
            Dd dp{0.0, 0.0};
            LegendreDd(n, x, &p, &dp);
            if (dp.hi == 0.0) {
                ok = false;
                break;
            }
            const Dd dx = ddDiv(p, dp);
            x = ddSub(x, dx);
            if (dx.hi == 0.0) {
                break;
            }
        }
        if (!ok) {
            return false;
        }
        Dd p{0.0, 0.0};
        Dd dp{0.0, 0.0};
        LegendreDd(n, x, &p, &dp);
        const Dd x2 = ddMul(x, x);
        const Dd den = ddMul(ddSub(Dd{1.0, 0.0}, x2), ddMul(dp, dp));
        nodes[i] = x;
        weights[i] = ddDiv(Dd{2.0, 0.0}, den);
    }
    return true;
}

/// 分段 Gauss–Legendre 求积（**全程 DD**：段端点 / 节点位置 / 权 / 累加）
/// @param[in]  f       被积函数（DD 自变量 → DD 值）
/// @param[in]  aBegin  区间起点（DD）
/// @param[in]  aEnd    区间终点（DD）
/// @param[in]  nSeg    分段数（≥ 1）
/// @param[in]  nodes   节点（DD）
/// @param[in]  weights 权（DD）
/// @param[in]  nNodes  节点数
/// @param[out] out     积分（DD）
/// @return 是否成功
/// @note 段端点 a_i = aBegin + (aEnd − aBegin)·i/nSeg 在 **DD** 里算 ⇒ 端点
///       误差 ~1e−32（R3：端点在 double 里会引入 u·π ⇒ 与相位误差同量级）。
template <typename F>
inline bool BesselQuadDd(F f, Dd aBegin, Dd aEnd, int nSeg, const Dd* nodes, const Dd* weights,
                          int nNodes, Dd* out)
{
    if ((nSeg < 1) || (nNodes < 1)) {
        return false;
    }
    const Dd span = ddSub(aEnd, aBegin);
    const Dd step = ddDivDouble(span, static_cast<double>(nSeg));
    Dd acc{0.0, 0.0};
    for (int i = 0; i < nSeg; ++i) {
        const Dd a = ddAdd(aBegin, ddMulDouble(step, static_cast<double>(i)));
        const Dd b = ((i == (nSeg - 1)) ? aEnd : ddAdd(a, step));
        const Dd half = ddMulDouble(ddSub(b, a), 0.5);
        const Dd mid = ddMulDouble(ddAdd(a, b), 0.5);
        Dd seg{0.0, 0.0};
        for (int q = 0; q < nNodes; ++q) {
            const Dd tau = ddAdd(mid, ddMul(nodes[q], half));
            seg = ddAdd(seg, ddMul(weights[q], f(tau)));
        }
        acc = ddAdd(acc, ddMul(half, seg));
    }
    *out = acc;
    return true;
}

/// sinh(t)（DD）
/// @param[in] t 自变量（DD）
/// @return sinh(t)（DD）
inline Dd BesselSinhDd(Dd t)
{
    const Dd e = ExpKernelDd(t);
    const Dd em = ExpKernelDd(ddSub(Dd{0.0, 0.0}, t));
    return ddMulDouble(ddSub(e, em), 0.5);
}

/// cosh(t)（DD）
/// @param[in] t 自变量（DD）
/// @return cosh(t)（DD）
/// @note 溢出安全的唯一用法是"与 e^{−t} 的等价写法"（见 BesselK.cpp 的半余弦因子）。
inline Dd BesselCoshDd(Dd t)
{
    const Dd e = ExpKernelDd(t);
    const Dd em = ExpKernelDd(ddSub(Dd{0.0, 0.0}, t));
    return ddMulDouble(ddAdd(e, em), 0.5);
}

/// asinh(u)（**DD 牛顿精化**：层内 double 版 Asinh 只作初值）
/// @param[in] u 自变量（DD）
/// @return asinh(u)（DD）
/// @note **不另写生成器**：初值取层内唯一的 double 版 `Asinh`（**实测绝对误差
///       0…2.22e−16**，探针 build/wave/probe_shared.cpp），再用 DD 的 sinh/cosh
///       做一次牛顿迭代（sinh t = u ⇒ t ← t + (u − sinh t)/cosh t）⇒ 结果的
///       绝对误差 ~1e−30。
/// @note **K 族为什么必须这样**：asinh 的 double 绝对误差 δt 经指数 2νt 放大成
///       **2ν·δt**（ν=3、δt = 2.22e−16 ⇒ 1.33e−15 ≈ **12 ulp**）⇒ 单这一项就
///       超出 8 ulp 的族档 ⇒ 直接进 double 的被积函数不可能达标。
inline Dd BesselAsinhDd(Dd u)
{
    const double t0 = Asinh(DdToDouble(u));
    if (!Xm_IsFinite(t0)) {
        return Dd{0.0, 0.0};
    }
    Dd t{t0, 0.0};
    const Dd sh = BesselSinhDd(t);
    const Dd ch = BesselCoshDd(t);
    if (ch.hi == 0.0) {
        return t;
    }
    return ddAdd(t, ddDiv(ddSub(u, sh), ch));
}

/// Y 的 Schläfli 第二积分（**e^{+νt} 支**）的截断计划
/// @param[in]  nu   阶（要求 x > |ν|）
/// @param[in]  x    自变量（x > |ν|）
/// @param[out] tMax 截断点（t_max = asinh(K/x)）
/// @param[out] nSeg 分段数
/// @param[out] tail 尾部上界（**绝对**，被积函数的值单位）
/// @return 是否可用
/// @note **rev6 为什么必须延长 t_max**：旧路径对 Y 的第二个积分用
///       t_max = asinh(40/x) ⇒ e^{+νt} 支的**尾部残留**
///       ≈ e^{ν·t_max − x·sinh t_max}/(x·cosh t_max − ν)
///       在 ν = 10.25、x = 25 处达 **1.3e−14**（探针实测：与 Y 的实测误差
///       1.29e−14 吻合到 10% ⇒ 尾就是根因）；ν = 10.25、x = 60 处 1.3e−17；
///       ν = 3.7、x = 12 处 4.1e−17。⇒ Y 一般阶的"界覆盖"判据全红。
///       本计划把尾压到 ≤ e^{−kBesselTailTarget}。
/// @note **段数按局部衰减率定**：被积函数在段内的 2n 阶导数 ≈ |f|·rate^{2n}
///       ⇒ GL 的段内相对误差 ≈ (h·rate/2)^{2n}/(2n)! ⇒ 取 h·rate ≤ 6。
inline bool BesselYTailPlan(double nu, double x, double* tMax, int* nSeg, double* tail)
{
    const double an = std::fabs(nu);
    if (!(x > an)) {
        return false;   /* 指数在 t=0 处不再下降 ⇒ 尾不可按单调下降估计 */
    }
    double k = kBesselTailExp;
    for (int i = 0; i < 80; ++i) {
        const double tm = Asinh(k / x);
        const double f = (an * tm) - k;   /* = ν·t_max − x·sinh(t_max) */
        if (f <= (-kBesselTailTarget)) {
            const double rate = (x * std::cosh(tm)) - an;   /* = |f'(t_max)| */
            if (!(rate > 0.0)) {
                return false;
            }
            *tMax = tm;
            const double need = (tm * rate) / 6.0;
            int ns = kBesselQuadSeg2;
            if (need > static_cast<double>(ns)) {
                ns = static_cast<int>(need) + 1;
            }
            *nSeg = ns;
            *tail = std::exp(f) / rate;
            return true;
        }
        k *= 1.25;
    }
    return false;
}

/// Schläfli 积分表示（**全程 DD**）：同时给出 J_ν 与 Y_ν（ν ≥ 0）
/// @param[in]  nu      阶（**ν ≥ 0**）
/// @param[in]  x       自变量（x > 0）
/// @param[in]  nodes   Gauss–Legendre 节点（DD，细档）
/// @param[in]  weights 权（DD，细档）
/// @param[in]  nNodes  节点数（细档）
/// @param[in]  needY   是否需要 Y（**J 单独用时传 false** ⇒ 省掉 f3 的求积）
/// @param[in]  yMinRatio Y 表示的适用条件 x > yMinRatio·|ν|（J 传 2、Y 传 1）
/// @param[out] jout    J_ν(x)（DD）
/// @param[out] yout    Y_ν(x)（DD；**仅当 yValid**）
/// @param[out] trunc   求积截断估计（**绝对**，double）
/// @param[out] yValid  Y 是否**有效**
/// @return 是否成功
/// @note 公式（与层内既有 double 版一致）：
///       J_ν = (1/π)∫_0^π cos(ντ − x·sinτ)dτ − (sin(πν)/π)∫_0^∞ e^{−νt − x·sinh t}dt
///       Y_ν = (1/π)∫_0^π sin(x·sinτ − ντ)dτ
///             − (1/π)∫_0^∞ [e^{νt} + cos(πν)·e^{−νt}]·e^{−x·sinh t}dt
/// @note **第一积分的相位在 DD 里算**（R1）：被积函数 cos(ντ − x·sinτ) 的相位
///       量级 ~x，double 的相位表示误差 u·x 会变成积分的绝对误差 ~3e−16。
/// @note **rev6：第二积分的截断点按"尾部可证"定**（BesselYTailPlan）——
///       e^{+νt} 支的尾巴必须压到 e^{−80}，否则 Y 整族偏 1e−13 相对。
inline bool BesselIntegralPairDd(double nu, double x, const Dd* nodes, const Dd* weights, int nNodes,
                                  bool needY, double yMinRatio, Dd* jout, Dd* yout, double* trunc,
                                  bool* yValid)
{
    const Dd pi = BesselPiDd();
    /* 第一积分：∫_0^π {cos, sin}(ντ − x·sinτ)dτ（分段数按"每段相位前进 ≲ 1 弧度"取） */
    int nSeg = static_cast<int>(x + nu) + 4;
    if (nSeg < 4) {
        nSeg = 4;
    }
    const Dd nuDd{nu, 0.0};
    const Dd xDd{x, 0.0};
    Dd jc{0.0, 0.0};
    Dd yc{0.0, 0.0};
    bool ok = BesselQuadDd(
        [nuDd, xDd](Dd tau) {
            Dd s{0.0, 0.0};
            Dd c{0.0, 0.0};
            SinCosDd(tau, &s, &c);
            const Dd ph = ddSub(ddMul(nuDd, tau), ddMul(xDd, s));
            Dd sv{0.0, 0.0};
            Dd cv{0.0, 0.0};
            SinCosDd(ph, &sv, &cv);
            return cv;
        },
        Dd{0.0, 0.0}, pi, nSeg, nodes, weights, nNodes, &jc);
    if (!ok) {
        return false;
    }
    ok = BesselQuadDd(
        [nuDd, xDd](Dd tau) {
            Dd s{0.0, 0.0};
            Dd c{0.0, 0.0};
            SinCosDd(tau, &s, &c);
            const Dd ph = ddSub(ddMul(xDd, s), ddMul(nuDd, tau));
            Dd sv{0.0, 0.0};
            Dd cv{0.0, 0.0};
            SinCosDd(ph, &sv, &cv);
            return sv;
        },
        Dd{0.0, 0.0}, pi, nSeg, nodes, weights, nNodes, &yc);
    if (!ok) {
        return false;
    }

    /* 第二积分：∫_0^{t_max} e^{∓νt − x·sinh t}dt（被积函数恒正 ⇒ 无相消） */
    const double tMax = Asinh(kBesselTailExp / x);
    const int nSeg2 = kBesselQuadSeg2;
    Dd f2{0.0, 0.0};
    ok = BesselQuadDd(
        [nuDd, xDd](Dd t) {
            const Dd sh = BesselSinhDd(t);
            return ExpKernelDd(ddSub(ddSub(Dd{0.0, 0.0}, ddMul(nuDd, t)), ddMul(xDd, sh)));
        },
        Dd{0.0, 0.0}, Dd{tMax, 0.0}, nSeg2, nodes, weights, nNodes, &f2);
    if (!ok) {
        return false;
    }
    /* e^{−νt} 支的尾部：e^{−ν·t_max − x·sinh t_max}/(x·cosh t_max + ν) */
    const double tailF2 = std::exp(((-nu) * tMax) - (x * std::sinh(tMax))) /
                          ((x * std::cosh(tMax)) + nu);

    const Dd sinPiNu = xm::special::ddSinPi(nu);
    const Dd cosPiNu = xm::special::ddSinPi(nu + 0.5);

    const Dd jv = ddSub(ddDiv(jc, pi), ddDiv(ddMul(sinPiNu, f2), pi));

    /* **rev6：Y 的第二个积分（e^{+νt} 支）用"尾部可证"的截断计划** */
    bool yOk = false;
    Dd f3{0.0, 0.0};
    double tailF3 = 0.0;
    double tMax3 = 0.0;
    int nSeg3 = 0;
    if (needY && (x > (yMinRatio * std::fabs(nu)))) {
        double planTail = 0.0;
        if (BesselYTailPlan(nu, x, &tMax3, &nSeg3, &planTail)) {
            ok = BesselQuadDd(
                [nuDd, xDd](Dd t) {
                    const Dd sh = BesselSinhDd(t);
                    return ExpKernelDd(ddSub(ddSub(ddMul(nuDd, t), Dd{0.0, 0.0}), ddMul(xDd, sh)));
                },
                Dd{0.0, 0.0}, Dd{tMax3, 0.0}, nSeg3, nodes, weights, nNodes, &f3);
            if (!ok) {
                return false;
            }
            tailF3 = planTail;
            yOk = true;
        }
    }
    Dd yv{0.0, 0.0};
    if (yOk) {
        yv = ddSub(ddDiv(yc, pi), ddDiv(ddAdd(f3, ddMul(cosPiNu, f2)), pi));
    }

    if (!Xm_IsFinite(DdToDouble(jv)) || (yOk && !Xm_IsFinite(DdToDouble(yv)))) {
        return false;
    }
    *jout = jv;
    *yout = yv;
    /* 截断估计：两个第二积分的**尾部**（可证）+ 求积的量级代理。
     * **rev6：尾部必须如实计入**——旧路径只报了 |f2|·1e−16 的代理，
     * 完全漏掉了 e^{+νt} 支的 1e−14 级尾巴 ⇒ 判据的"界覆盖"红。 */
    double cut = (std::fabs(DdToDouble(f2)) + std::fabs(DdToDouble(f3))) * 1.0e-16;
    cut += tailF2 + tailF3;
    *trunc = cut;
    *yValid = yOk;
    return true;
}

/// 整数阶 Y_n 的 ν-正则级数（**全程 DD**）
/// @param[in]  n     阶（非负整数）
/// @param[in]  x     自变量（x > 0）
/// @param[out] out   Y_n(x)（DD）
/// @param[out] trunc 截断余项上界（**绝对**，double）
/// @param[out] amp   计算条件数（|P|+|R|+|Q| 与 |Y| 之比；如实暴露相消）
/// @return 是否可用
/// @note 公式（R5 的重排形式）：
///       Y_n = [ P_n + R_n − Q_n ] / π
///       P_n = Σ_{k≥0} (−1)^k t^{2k+n}/(k!(k+n)!)·(ln t − H_{k+n} + γ)
///       R_n = Σ_{k≥0} (−1)^k t^{2k+n}/(k!(k+n)!)·(ln t − H_k + γ)
///       Q_n = Σ_{k=0}^{n−1} t^{2k−n}(n−k−1)!/k!，t = x/2。
/// @note **log|Γ| 走 DD**（R4）：层内共享头的 double 版 `LogGamma`（**已删除**，
///       见 `XmI_SpecialCommon.h` rev4）给的是 7.105e−15（log 域大数相消）
///       ⇒ 前因子整体偏 7.1e−15 ⇒ 整族偏 32…270 ulp。
inline bool BesselYRegularDd(int n, double x, Dd* out, double* trunc, double* amp)
{
    if ((n < 0) || !(x > 0.0)) {
        return false;
    }
    const double t = 0.5 * x;
    const Dd lx = LogKernel(t);
    if (!Xm_IsFinite(lx.hi)) {
        return false;
    }
    const Dd gam = BesselEulerDd();

    /* 前因子 c_0 = t^n/n!（DD 的 log|Γ|） */
    int gsign = 1;
    double gamp = 1.0;
    const Dd lgam = ddLGammaAny(static_cast<double>(n) + 1.0, &gsign, &gamp);
    if (!Xm_IsFinite(lgam.hi)) {
        return false;
    }
    Dd c = ExpKernelDd(ddSub(ddMulDouble(lx, static_cast<double>(n)), lgam));
    if (!Xm_IsFinite(c.hi)) {
        return false;
    }

    /* P_n 与 R_n：同一条 c_k 递推，两个括号 */
    Dd sumP{0.0, 0.0};
    Dd sumR{0.0, 0.0};
    Dd hk{0.0, 0.0};   /* H_k */
    Dd hnk{0.0, 0.0};  /* H_{n+k} */
    {
        Dd h{0.0, 0.0};
        for (int j = 1; j <= n; ++j) {
            h = ddAdd(h, ddDivDouble(Dd{1.0, 0.0}, static_cast<double>(j)));
        }
        hnk = h;
    }
    const Dd t2 = ddMul(Dd{t, 0.0}, Dd{t, 0.0});
    double truncAbs = 0.0;
    for (int k = 0; k < kBesselMaxSeriesTerms; ++k) {
        const double kk = static_cast<double>(k);
        const Dd brk = ddAdd(ddSub(lx, hnk), gam);
        const Dd brk2 = ddAdd(ddSub(lx, hk), gam);
        Dd termP = ddMul(c, brk);
        Dd termR = ddMul(c, brk2);
        if ((k % 2) != 0) {
            termP = ddSub(Dd{0.0, 0.0}, termP);
            termR = ddSub(Dd{0.0, 0.0}, termR);
        }
        sumP = ddAdd(sumP, termP);
        sumR = ddAdd(sumR, termR);
        /* c_{k+1} = c_k·t²/((k+1)(n+k+1)) */
        const Dd cn = ddDivDouble(ddMul(c, t2), (kk + 1.0) * (static_cast<double>(n) + kk + 1.0));
        /* H_{k+1} = H_k + 1/(k+1)；H_{n+k+1} = H_{n+k} + 1/(n+k+1)
           ⚠ **两者的增量不同**（H_{n+k} 的步长是 1/(n+k+1)，不是 1/(k+1)）——
           写成同一个增量会让括号 (ln t − H_{n+k} + γ) 系统性偏 ⇒ Y_n 整族偏
           （实测 Y_1(2) 偏 59%）。 */
        hk = ddAdd(hk, ddDivDouble(Dd{1.0, 0.0}, kk + 1.0));
        hnk = ddAdd(hnk, ddDivDouble(Dd{1.0, 0.0}, static_cast<double>(n) + kk + 1.0));
        const double nextTerm = std::fabs(DdToDouble(ddMul(cn, brk)));
        if ((k >= 1) && (nextTerm <= (kBesselSeriesEps * std::fabs(DdToDouble(sumP))))) {
            truncAbs = nextTerm;
            c = cn;
            break;
        }
        c = cn;
    }

    /* Q_n = Σ_{k=0}^{n−1} t^{2k−n}(n−k−1)!/k!（DD） */
    Dd sumQ{0.0, 0.0};
    if (n >= 1) {
        const Dd lgamN = ddLGammaAny(static_cast<double>(n), &gsign, &gamp);
        if (!Xm_IsFinite(lgamN.hi)) {
            return false;
        }
        Dd q = ExpKernelDd(ddSub(lgamN, ddMulDouble(lx, static_cast<double>(n))));
        if (!Xm_IsFinite(q.hi)) {
            return false;
        }
        Dd acc = q;
        for (int k = 0; k + 1 < n; ++k) {
            const double kk = static_cast<double>(k);
            q = ddDivDouble(ddMul(q, t2), (kk + 1.0) * (static_cast<double>(n) - kk - 1.0));
            acc = ddAdd(acc, q);
        }
        sumQ = acc;
    }

    const Dd v = ddDiv(ddSub(ddAdd(sumP, sumR), sumQ), BesselPiDd());
    if (!Xm_IsFinite(DdToDouble(v))) {
        return false;
    }
    *out = v;
    *trunc = truncAbs;
    const double num = std::fabs(DdToDouble(sumP)) + std::fabs(DdToDouble(sumR)) +
                       std::fabs(DdToDouble(sumQ));
    const double den = std::fabs(DdToDouble(v));
    *amp = (den > 0.0) ? (num / den) : 1.0;
    return true;
}

} /* namespace sp */
} /* namespace xm */

#endif /* XMATH_SPECIAL_BESSEL_XMI_BESSELDD_H */
