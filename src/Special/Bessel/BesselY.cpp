/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BesselY.cpp
 *  模块:   special（L7 特殊函数） / bessel（第二类贝塞尔函数 Y_ν —— 红线项）
 *  职责:   Y_ν 的相消安全实现（整数阶 ν-正则级数 / 一般阶反射 / 大 x 积分）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 整数阶走 ν-正则级数（无 1/sin(νπ) 极点）**：由
 *      J_{−ν} = cos(πν)J_ν − sin(πν)Y_ν 对 ν 求导并在 ν = n（整数）处取值得
 *          Y_n(x) = [ J'_n(x) + (−1)^n·J'_{−n}(x) ] / π
 *      其中 J'_{±n} 的级数只用调和数（ψ(k+1) = H_k − γ）⇒ **不依赖 polygamma**；
 *      J'_{−n} 的前 n 项（Γ 在那里有极点）按 1/Γ(z) 的零点展开逐项给出，结果是
 *      无极点的有限和。**该路径没有 1/sin(πν) 的放大因子** ⇒ ν = 0 邻域没有
 *      相消损失。
 *
 *      **R2 一般 ν 走反射路径，放大因子如实计入误差界**：ν → 0 时
 *      Y_ν = [cos(πν)J_ν − J_{−ν}]/sin(πν) 的分子是两个相近量之差 ⇒ **固有**
 *      损失约 log2(1/|ν|) 位有效数字。该放大是数学事实而非实现瑕疵 ⇒ 误差界
 *      的相对分量按实际条件数给出（03 篇 §3.2）。**⚠ rev9 修正了本段的公式**：
 *      放大因子必须是 **|cos·J_ν| + |J_{−ν}| 除以 |分子|**（分子 = |Y_ν|·|sin πν|），
 *      **不是**除以 |Y_ν| ⇒ 旧口径恰好多乘 |sin(πν)|（ν = 1e−3 处少 318 倍）⇒
 *      界不覆盖实际误差（见 R7）。
 *
 *      **R3 大 x 走 Schläfli 积分（与 J 同核，全程 DD）**：此时 Y_ν 与 J_ν 的
 *      被积函数**同源同相**（只差 cos↔sin）⇒ 一次求积同时给出两者 ⇒ 大 x
 *      区间没有条件数放大。**该表示要求 x > 2|ν|**（否则不适用）。
 *
 *      **R4 整数阶的 ν-正则级数走 DD**：旧路径全 double ⇒ 两个系统性误差源：
 *      ① 层内共享头的 double 版 `LogGamma`（**已删除**，见
 *      `XmI_SpecialCommon.h` rev4）给的是 **7.105e−15** 而不是 0
 *      （log 域的大数相消）⇒ 前因子 t^n/n! 整体偏 7.1e−15 ⇒ 实测 Y_0(0.125)
 *      偏 43 ulp、Y_1(2) 偏 270 ulp；② 调和数 H_k 的 double 累加误差。
 *      ⇒ 改走 DD（ddLGammaAny + DD 调和数 + 重排后的同量纲公式，
 *      见 XmI_BesselDd.h 的 R4/R5）。
 *
 *      **R5 一般阶的 sin(πν)/cos(πν) 走 DD**：旧路径用 double 的
 *      `Sin(kPi*nu)` ⇒ 相位 π·ν 的**乘积舍入** u·|πν| 直接进 sin ⇒ ν = 10.25
 *      处相对误差 5e−15（实测 Y 偏 1792，判据的界覆盖不住）⇒ 改用 DD 的
 *      ddSinPi（精确的 mod-2 归约 + DD Taylor）。
 *
 *      **R6 失败不写出参**：x ≤ 0 是定义域外（Y_0(0) = −∞ 是**极限**而非函
 *      数值）⇒ XM_DOMAIN；运算产生 NaN/Inf ⇒ XM_NUMERIC。
 *
 *      **R7 rev9：反射路径的误差界按「分子」算相消放大（实测驱动的修正）**：
 *      红线对账（11 篇 §4.5 第 8 条）实测出**误差界在 ν → 0 的相消区不覆盖
 *      实际误差**（46/161 点红）⇒ 根因有两处，**均在实现侧**（不改判据）：
 *      ① **放大因子的分母错了**：分子 num = cos(πν)J_ν − J_{−ν} 满足
 *      |num| = |Y_ν|·|sin(πν)| ⇒ 其**相对**误差被 numAbs/|num| 放大；旧代码
 *      用 numAbs/|Y_ν| ⇒ **恰好多乘 |sin(πν)|**（ν = 1e−3 处 318 倍）。
 *      ② **两个 J 输入的相对误差被低估**：前因子自报 1e−17（= kExpDdRelTight
 *      + kGammaDdRelError），但 Γ(ν+1) 在 ν → 0 处**对数域相消**
 *      （log|Γ(ν+1)| ≈ γ|ν| → 0）⇒ Γ 的相对误差发散（E2）⇒ 实测 J 的相对
 *      误差达 **9.61e−17**（ν = 1e−3、x = 1）⇒ 本层取实测下界 1e−16
 *      （`kBesselJRelBound`）。
 *      **修后**：界 = (J 的相对误差 × κ) + 1 ulp，截断余项按 |sin(πν)| 折算。
 *      ⇒ 相消区的界**如实放大**（ν = 1e−3、x = 1 处由 26 ulp 放大到 3510 ulp，
 *      与参照侧独立算的 κ = 5596 同量级），且**不虚松**（≤ κ + 2×族档）。
 *------------------------------------------------------------------------------
 *  依赖:   special/bessel（公共头）、special/bessel/XmI_BesselCommon.h、
 *          special/bessel/XmI_BesselDd.h、special/common（层内私有内核）
 *  导出:   XmSpecial_BesselY
 *  不变量: 整数阶路径的计算条件数 = (|P_n| + |R_n| + |Q_n|)/|Y|（如实写入误差界）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：Y_ν 的 ν-正则 / 反射 / 渐近三路径）
 *      2026-10-22  rev5  **整数阶 ν-正则级数改走 DD**（R4：修 logΓ 的 double
 *                     相消 ⇒ Y_0(0.125) 由 43 ulp 降到 ~1 ulp）；
 *                     **一般阶的 sin(πν)/cos(πν) 改走 DD**（R5）；
 *                     **大 x 路径改走 DD 积分**（R3：相位/节点/累加全程 DD）
 *                     并**去掉渐近兜底**（旧兜底在 x ≤ 2|ν| 处相对误差 1e−1 ⇒
 *                     实测 Y_2(3.5) 偏 8.5e11 ulp）
 *      2026-10-22  rev6  **Schläfli 第二积分的截断尾**：e^{+νt} 支的尾（t_max =
 *                     asinh(40/x) ⇒ ν=10.25、x=25 处达 1.3e−14）此前**既没算进去
 *                     也没计入界** ⇒ 一般阶整族偏 1e−13 相对 ⇒ 改用
 *                     `BesselYTailPlan`（尾压到 e^{−80}，段数按局部衰减率定）并把尾
 *                     **如实计入**截断估计；**适用条件由 x > 2|ν| 放宽到 x > |ν|**
 *                     （e^{+νt} 支的真实收敛条件是 x > |ν|；x > 2|ν| 过严）
 *      2026-10-22  rev8  **修「Schläfli 路径未还原负阶」的缺陷**（负责人实测发现）：
 *                     积分的核参数是 |ν| ⇒ 它给出的是 **Y_{|ν|}**，旧代码把它
 *                     **直接当作 Y_ν 返回** ⇒ 负阶整族返回错值：
 *                     ① 负**奇**整阶（ν = −1、−3）符号错（实测 x ≥ 3.5 处差
 *                     0.18…0.82）；② 一般负阶（ν = −0.5 / −1.5 / −2.5 / −3.25 /
 *                     −3.7）相对误差最大 **187%**（实测 ν = −0.5、x = 7：被测
 *                     −0.22736 = Y_{1/2}(7)，真值 Y_{−1/2}(7) = +0.19813）。
 *                     **修法**：按无奇点恒等式 `Y_ν = sin(π|ν|)·J_{|ν|} +
 *                     cos(π|ν|)·Y_{|ν|}`（ν < 0）**在 DD 里装配**；整数阶
 *                     （Y_{−n} = (−1)^n·Y_n）**单独精确翻号**（不经 sin/cos，
 *                     免得 sin(πn) 的 ~1e−16 残差污染）；误差界同步计入
 *                     装配的截断放大（×(|sin|+|cos|)）与条件数放大。
 *                     ⚠ **该缺陷此前不可见**：进阶参照的 Bessel 点集只有非负阶，
 *                     随机点只喂 J 与 I ⇒ **Y 的负阶从未被对账过**（覆盖面缺口）。
 *      2026-10-23  rev9  **修「反射路径的误差界在 ν → 0 的相消区不覆盖实际
 *                     误差」的缺陷**（红线对账实测：46/161 点红；根因在实现侧，
 *                     **不改判据**）：① 相消放大因子由 numAbs/|Y_ν| 改为
 *                     **numAbs/|分子|**（分子 = |Y_ν|·|sin πν| ⇒ 旧口径恰好多
 *                     乘 |sin(πν)|，ν = 1e−3 处少 318 倍）；② 两个 J 输入的相
 *                     对误差取实测下界 1e−16（Γ 的对数域相消使其真实值达
 *                     9.61e−17，而前因子自报 1e−17 不覆盖）；③ J 级数的截断
 *                     余项按 1/|sin(πν)| 折算到 Y 上。详见 R7。
 *      2026-10-23  rev10 **NaN 显式处理（负责人第二轮：全仓 `fmax` 聚合扫描）**：
 *                     反射路径取 J 输入相对误差的**取大者**时用 `std::fmax` ⇒
 *                     `fmax(x, NaN) == x` ⇒ 若某个界分量是 NaN，它会被**静默吞掉**
 *                     并取另一侧 ⇒ 界被**悄悄收紧** ⇒ **假绿方向**。⇒ 把"界分量
 *                     必须有限"提为**显式前置条件**：不满足即报 XM_NUMERIC 且
 *                     **不写出参**（22 篇 §3.1）。
 *============================================================================*/

#include "XMath/Special/Bessel.h"

#include "XmI_BesselCommon.h"
#include "XmI_BesselDd.h"

#include <cmath>

namespace {

using xm::sp::BesselGaussDd;
using xm::sp::BesselIntegralPairDd;
using xm::sp::BesselJSeriesDd;
using xm::sp::BesselYRegularDd;
using xm::sp::kPi;
using xm::sp::kBesselQuadNodes;
using xm::sp::kBesselSeriesLimit;
using xm::sp::RoundNearest;
using xm::special::Dd;
using xm::special::DdToDouble;

/// 整数阶 ν-正则路径允许的最大阶（更大的阶在 x ≤ 4 上的 Y_n 必然溢出）
constexpr int kMaxRegularOrder = 200;

/// **反射路径两个 J 输入的相对误差下界**（03 篇 §3.2 的 E1 + E2）
/// @note **为什么需要它（rev9 的根因之一）**：`BesselJSeriesDd` 自报的 `rel`
///       是**前因子**的相对误差上界（`kExpDdRelTight + kGammaDdRelError`
///       ≈ 1e−17）。但那个上界**不覆盖** Γ(ν+1) 在 ν → 0 处的**对数域相消**：
///       log|Γ(ν+1)| ≈ γ·|ν| → 0 ⇒ Γ 的**相对**误差 = |δ log|Γ|| / |log|Γ(ν+1)|，
///       随 ν → 0 **发散**（E2）⇒ 常数上界在 ν → 0 处不成立。
/// @note **实测**（MPFR 2048 位逐点；J 的 DD 值 vs MPFR 的 0F1 表示）：
///       ν = 1e−3、x = 1 处 J 的相对误差 **9.61e−17**（前因子 6.34e−17 +
///       级数 3.27e−17）；ν = ±0.1 处 ≤ 5.53e−17；ν = −1e−3 处 7.60e−19。
///       ⇒ 取 **1e−16** 覆盖（比实测最大值宽 4%）。
/// @note **⚠ 本下界只校准到 |ν| ≥ 1e−3**（11 篇 §4.5 红线网格的最小非整数阶）。
///       |ν| < 1e−3 时 Γ 的对数域放大更强 ⇒ 真实的 J 相对误差可能超过本下界
///       ⇒ **该缺口已登记为上报项**（根因在 Γ 层的 `ddGammaLogSeries`，
///       不在本层路权内 ⇒ 本层用实测下界兜底，待 Γ 层暴露 log|Γ| 的**绝对**
///       误差界后改为 ν-依赖的下界）。
constexpr double kBesselJRelBound = 1.0e-16;

/// 组装"截断 + 舍入"的误差界
XmErrBound MakeBound(double absExtra, double rel, double value)
{
    XmErrBound b;
    b.abs = absExtra + (rel * std::fabs(value));
    b.rel = rel;
    return b;
}

} /* namespace */

XmStatus XmSpecial_BesselY(double nu, double x, double* value, XmErrBound* err)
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
        return XM_DOMAIN; /* Y_ν 只在 x > 0 上有定义（Y_0(0) = −∞ 是极限） */
    }

    const double rn = RoundNearest(nu);

    /* x > 3 且 x > 2|ν|：**DD 版** Schläfli 积分（一次求积给出 J 与 Y） */
    if (x > kBesselSeriesLimit) {
        /* rev6：适用条件由 x > 2|nu| 放宽到 x > |nu|（Schlaefli 的 Y 表示的
           第二个积分 e^{+nu t} 支的收敛条件是 x > |nu|；x > 2|nu| 是过严的
           充分条件）。探针实测 nu=3.7、x=7 放宽后与 MPFR 参照逐位相同。 */
        const bool yApplies = (x > std::fabs(nu));
        if (yApplies) {
            Dd nodes[2 * xm::sp::kBesselQuadNodes];
            Dd weights[2 * xm::sp::kBesselQuadNodes];
            if (!BesselGaussDd(2 * kBesselQuadNodes, nodes, weights)) {
                return XM_NUMERIC;
            }
            Dd jv{0.0, 0.0};
            Dd yv{0.0, 0.0};
            double trunc = 0.0;
            bool yValid = false;
            if (!BesselIntegralPairDd(std::fabs(nu), x, nodes, weights, 2 * kBesselQuadNodes, true,
                                      1.0, &jv, &yv, &trunc, &yValid)) {
                return XM_NUMERIC;
            }
            if (!yValid || !Xm_IsFinite(DdToDouble(yv))) {
                return XM_NUMERIC;
            }
            /* **rev8（负责人实测发现的缺陷）：负阶还原**（2026-10-22）。
               Schläfli 积分的**核参数是 |ν|** ⇒ 它给出的是 **Y_{|ν|}**，**不是**
               Y_ν ⇒ 负阶必须还原，否则整族返回错值。
               **实测（独立探针 `build/wave/owner/bessely_probe.cpp`，三方对照
               被测 / 参照 / MPFR `mpfr_yn`）**：
                 ① ν = −1、−3（**奇**整阶）、x ≥ 3.5 ⇒ 差 0.18…0.82（**符号错**）；
                 ② ν = −2（偶整阶）⇒ 恰好无差异（(−1)^2 = +1 ⇒ 符号无须翻）；
                 ③ ν = −0.5 / −1.5 / −2.5 / −3.25 / −3.7（**一般负阶**）、x ≥ 3.5
                    ⇒ 相对误差最大 **187%**（实测 ν = −0.5、x = 7：被测
                    −0.22736 = Y_{1/2}(7)，真值 Y_{−1/2}(7) = +0.19813）。
               ⇒ **为什么此前没人看见**：进阶参照的 Bessel 点集**只有非负阶**
               （`TestSpecialRefAdv.cpp` 的 `kNu[]`），而随机点只喂 J 与 I
               ⇒ **Y 的负阶从未被对账过**（覆盖面缺口，不是判据缺口）。
               **还原恒等式（无奇点形态）**：
                   Y_ν = sin(π|ν|)·J_{|ν|} + cos(π|ν|)·Y_{|ν|}   （ν < 0）
               它由反射式 `Y_ν = (J_ν·cos πν − J_{−ν})/sin πν` 与
               `J_{−ν} = cos πν·J_ν − sin πν·Y_ν` 联立**消掉 1/sin πν** 得到
               ⇒ **整数阶处连续**（sin(πn) = 0、cos(πn) = (−1)^n ⇒
               Y_{−n} = (−1)^n·Y_n）且**不放大**。
               **整数阶仍单独精确处理**：sin(πn) 的 ~1e−16 残差不得污染 Y_n。 */
            Dd vdd = yv;
            double numAbs = 0.0;
            double truncAmp = 1.0;   /* 截断在装配里的放大系数（仅负阶装配 > 1） */
            if (nu < 0.0) {
                if (rn == nu) {
                    /* 整数阶：Y_{−n} = (−1)^n·Y_n（**精确**翻号，不经 sin/cos） */
                    const int nAbs = static_cast<int>(-nu);
                    if ((nAbs % 2) != 0) {
                        vdd = xm::special::ddSub(Dd{0.0, 0.0}, yv);
                    }
                } else {
                    /* 一般负阶：sin(π|ν|)·J_{|ν|} + cos(π|ν|)·Y_{|ν|}（DD 装配） */
                    const double nuEff = -nu;
                    const Dd sinPi = xm::special::ddSinPi(nuEff);
                    const Dd cosPi = xm::special::ddSinPi(nuEff + 0.5);
                    const Dd t1 = xm::special::ddMul(sinPi, jv);
                    const Dd t2 = xm::special::ddMul(cosPi, yv);
                    vdd = xm::special::ddAdd(t1, t2);
                    numAbs = std::fabs(DdToDouble(t1)) + std::fabs(DdToDouble(t2));
                    /* 截断按 |sin|+|cos| 放大（J 与 Y 的截断各按自己的系数进入） */
                    truncAmp = std::fabs(DdToDouble(sinPi)) + std::fabs(DdToDouble(cosPi));
                }
            }
            const double v = DdToDouble(vdd);
            if (!Xm_IsFinite(v)) {
                return XM_NUMERIC;
            }
            /* 误差界：积分截断（× 装配放大系数）+ 装配的末位舍入
               + 条件数放大（03 篇 §3.2 的 E2：|t1|+|t2| 与 |v| 的比值） */
            const double absNum = (numAbs > 0.0) ? numAbs : std::fabs(v);
            const double denAbs = std::fabs(v);
            const double amp = (denAbs > 0.0) ? (absNum / denAbs) : 1.0;
            *value = v;
            *err = MakeBound(trunc * truncAmp, XM_REAL_EPSILON * (amp + 1.0), v);
            return XM_OK;
        }
        /* x ≤ 2|ν|：Schläfli 的 Y 表示**不适用** ⇒ 走下面的级数 / 反射路径 */
    }

    if (rn == nu) {
        /* 整数阶：ν-正则级数（**DD**，无 1/sin(πν) 极点） */
        const int nSigned = static_cast<int>(rn);
        const int n = (nSigned < 0) ? -nSigned : nSigned;
        if (n > kMaxRegularOrder) {
            return XM_NUMERIC; /* 该阶在 x ≤ 4 上的 Y_n 必然溢出 */
        }
        Dd vd{0.0, 0.0};
        double trunc = 0.0;
        double amp = 1.0;
        if (!BesselYRegularDd(n, x, &vd, &trunc, &amp)) {
            return XM_NUMERIC;
        }
        double v = DdToDouble(vd);
        /* Y_{−n}(x) = (−1)^n·Y_n(x)（负阶只在此处翻号） */
        if (nSigned < 0) {
            v = ((n % 2) == 0) ? v : -v;
        }
        if (!Xm_IsFinite(v)) {
            return XM_NUMERIC;
        }
        /* 计算条件数如实进界（03 篇 §3.1 的 E2） */
        const double rel = XM_REAL_EPSILON * (amp + 1.0);
        *value = v;
        *err = MakeBound(trunc, rel, v);
        return XM_OK;
    }

    /* 一般 ν：反射路径（放大因子如实计入误差界，**DD 装配**）
       Y_ν(x) = [cos(πν)·J_ν(x) − J_{−ν}(x)] / sin(πν)
       **sin(πν)/cos(πν) 走 DD**（R5：double 的 Sin(kPi*nu) 会把 π·ν 的乘积
       舍入 u·|πν| 直接带进 sin ⇒ ν = 10.25 处相对误差 5e−15）。 */
    const Dd sinPiNu = xm::special::ddSinPi(nu);
    if (sinPiNu.hi == 0.0) {
        return XM_NUMERIC;
    }
    Dd j1d{0.0, 0.0};
    Dd j2d{0.0, 0.0};
    double t1 = 0.0;
    double t2 = 0.0;
    double r1 = 0.0;
    double r2 = 0.0;
    if (!BesselJSeriesDd(nu, x, j1d, t1, r1)) {
        return XM_NUMERIC;
    }
    if (!BesselJSeriesDd(-nu, x, j2d, t2, r2)) {
        return XM_NUMERIC;
    }
    const Dd cosPiNu = xm::special::ddSinPi(nu + 0.5);
    const Dd num = xm::special::ddSub(xm::special::ddMul(cosPiNu, j1d), j2d);
    const Dd vd = xm::special::ddDiv(num, sinPiNu);
    const double v = DdToDouble(vd);
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }
    const double numAbs = std::fabs(DdToDouble(xm::special::ddMul(cosPiNu, j1d))) +
                          std::fabs(DdToDouble(j2d));
    /* ── rev9（R7）：相消放大因子必须按**分子**算，不能按 |Y_ν| 算 ──────────
       分子 num = cos(πν)·J_ν − J_{−ν} 是两个大数之差 ⇒ 它的**相对**误差被
       κ = numAbs/|num| 放大；而 |num| = |Y_ν|·|sin(πν)| ⇒ **旧写法用
       numAbs/|Y_ν| 当放大因子 ⇒ 恰好多乘了一个 |sin(πν)|**
       （ν = 1e−3 处 |sin(πν)| = 3.1416e−3 ⇒ 界低估 318 倍 ⇒
       **界不覆盖实际误差**：实测 46/161 个对账点红（最大 ν = 1e−3、x = 1：
       界 3.61e−16 vs 真实误差 2.32e−14）⇒ 修实现而非修判据（03 篇 §3.2 的 E2：
       **条件数放大必须向外暴露**）。 */
    const double numVal = std::fabs(DdToDouble(num));
    const double kappa = (numVal > 0.0) ? (numAbs / numVal) : 1.0;
    /* 两个 J 输入的相对误差上界：级数自报 r1 / r2（前因子），但 Γ 的对数域
       相消使其真实相对误差可达 9.61e−17（见 kBesselJRelBound 的说明）⇒ 取下界。 */
    /* ★ **rev10：NaN 显式处理**。`std::fmax(x, NaN) == x` ⇒ 若 r1 / r2 里有 NaN，
       旧写法会**静默吞掉**它并取另一侧 ⇒ 界被**悄悄收紧** ⇒ 界不覆盖真实误差
       ⇒ **假绿方向**。⇒ 这里先把"界分量必须有限"变成**显式前置条件**（不满足就
       报 XM_NUMERIC，**不写出参**，22 篇 §3.1），后面的取大者才只在有限值上进行。 */
    if (!Xm_IsFinite(r1) || !Xm_IsFinite(r2)) {
        return XM_NUMERIC;
    }
    const double jRel = std::fmax(std::fmax(r1, r2), kBesselJRelBound);
    /* 相对误差 =（分子的相对误差 jRel）× κ（E2 放大）+ 最终 double 舍入（1 ulp） */
    const double rel = (jRel * kappa) + XM_REAL_EPSILON;
    /* 绝对误差：J 级数的截断余项（绝对量）在 Y 上要**除以 |sin(πν)|**
       （与上面的 κ 同源：漏掉它同样低估 1/|sin(πν)| 倍）。 */
    const double sinAbs = std::fabs(DdToDouble(sinPiNu));
    const double truncAbs = (sinAbs > 0.0) ? ((t1 + t2) / sinAbs) : (t1 + t2);
    *value = v;
    *err = MakeBound(truncAbs, rel, v);
    return XM_OK;
}
