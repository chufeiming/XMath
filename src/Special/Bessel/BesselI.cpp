/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BesselI.cpp
 *  模块:   special（L7 特殊函数） / bessel（改进第一类贝塞尔函数 I_ν）
 *  职责:   I_ν 的路径选择、溢出判定与失败语义
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 I 的幂级数各项同号 ⇒ 级数路径无相消**：与 J 不同，I_ν 的级数
 *      全部同号（+x²/4），条件数恒为 1 的量级 ⇒ 相对界只取 u（不放大）。
 *
 *      **R2 溢出在"装配"处判定，不在中间**：I_ν(x) 随 x 指数增长，x ≳ 710 时
 *      超出双精度范围 ⇒ XM_NUMERIC；用 log 形式组装归一因子，避免 e^x 先行
 *      上溢而把"可表示的 I_ν"误判成溢出。
 *
 *      **R3 负半轴只有整数阶有实值**：与 J 同，I_{−n}(x) = I_n(x)（偶函数），
 *      非整数阶在 x < 0 取复值 ⇒ XM_DOMAIN。
 *
 *      **R4 负阶的偶性只对整数阶成立**（rev3 修）：I_ν(x) = I_{−ν}(x) **只对整数
 *      阶 ν 成立**；对一般实阶的真关系是
 *          I_{−ν}(x) − I_ν(x) = (2/π)·sin(πν)·K_ν(x)
 *      ⇒ 负的非整数阶必须走"**反射 + K**"（用 K 的偶性 K_ν = K_{|ν|}）。
 *      **rev6 修符号**：旧实现把反射项**减**掉（写成 I_ν = I_{|ν|} − (2/π)sin(π|ν|)K），
 *      而真关系是**加**（I_{−ν} = I_ν + (2/π)·sin(πν)·K_ν）⇒ 全部负阶随机点
 *      系统性失败（实测 |got−ref| 与 |ref| 同量级且与 x 无关）。
 *      旧实现对**一切**负阶用 nuEff = −ν ⇒ 返回的是 I_{|ν|}（实测相对误差最大
 *      3.6e−7 @ ν = −0.714、x = 7.66 ⇒ 71 个对账点失败）。
 *      **为什么反射可以用 K**：11 篇 §4.4 禁的是"**由 I 构造 K**"（大 ν / 大 x
 *      处的 e^{2x} 量级相消）；此处用的是 **K 自己的积分表示**（src/Special/
 *      Bessel/BesselK.cpp）⇒ 不违反该纪律；而由 I 向上递推到 (−1,0) 会在小 x
 *      处放大 n·u。
 *------------------------------------------------------------------------------
 *  依赖:   special/bessel（公共头）、special/bessel/XmI_BesselCommon.h、
 *          special/common（层内私有内核）
 *  导出:   XmSpecial_BesselI
 *  不变量: 级数路径的截断余项 ≤ 末项幅值；I_ν(x) 的结果非负（x > 0）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：I_ν 的级数 / 渐近两条路径）
 *      2026-10-22  rev3  **修负阶偶性误用**：旧实现对一切负阶用 nuEff = −ν
 *                     （"偶函数"的结论只对**整数阶**成立）⇒ 负的非整数阶返回的
 *                     是 I_{|ν|} ⇒ 改走"反射 + K"（见盒式头 R4）；
 *                     渐近路径的装配改走 DD（见 XmI_BesselCommon.h rev4）
 *      2026-10-22  rev6  **反射项的符号修正**：I_ν(x) = I_{|ν|}(x) + (2/π)·sin(π|ν|)·K_{|ν|}(x)
 *                     ⇒ 反射项取**加号**（旧实现误取减号 ⇒ 负的非整数阶整族偏
 *                     ~3.6e−7 ⇒ 71 个对账点失败）
 *      2026-10-22  rev7  **反射系数走 DD + 误差界补项**：系数改用 `ddSinPi`（double 的
 *                     `Sin(kPi·nuEff)` 把 π·ν 的**乘积舍入** u·|πν| 直接带进 sin）；
 *                     误差界补回 `relPos·|vPos|`（旧界只含截断 + K 项 + 求和舍入 ⇒
 *                     比实测小 1.5…4 倍：实测 I_{−0.714}(7.658) 偏 8.5e−14 而界只有
 *                     6.7e−14），K 项界加 |term|·u
 *============================================================================*/

#include "XMath/Special/Bessel.h"

#include "XmI_BesselCommon.h"

#include <cmath>

namespace {

using xm::sp::BesselIAsym;
using xm::sp::BesselISeriesDd;
using xm::sp::BesselOut;
using xm::sp::kBesselISeriesLimit;
using xm::sp::kPi;
using xm::sp::RoundNearest;
using xm::sp::Sin;
using xm::special::Dd;
using xm::special::DdToDouble;

/// 组装"截断 + 舍入"的误差界
XmErrBound MakeBound(double absExtra, double rel, double value)
{
    XmErrBound b;
    b.abs = absExtra + (rel * std::fabs(value));
    b.rel = rel;
    return b;
}

} /* namespace */

XmStatus XmSpecial_BesselI(double nu, double x, double* value, XmErrBound* err)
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

    double xs = x;
    double sign = 1.0;
    if (x < 0.0) {
        const double rn = RoundNearest(nu);
        if (rn != nu) {
            return XM_DOMAIN; /* 非整数阶在负半轴取复值 */
        }
        /* I_n(−x) = (−1)^n·I_n(x)（整数阶的奇偶关系） */
        sign = (std::fmod(std::fabs(rn), 2.0) == 0.0) ? 1.0 : -1.0;
        xs = -x;
    }

    /* **rev3 修负阶偶性误用**：`I_ν = I_{−ν}` **只对整数阶**成立。
       非整数阶的真关系是 I_{−ν} − I_ν = (2/π)·sin(πν)·K_ν ⇒ 负的非整数阶
       必须在求完 I_{|ν|} 之后**加上** (2/π)·sin(π|ν|)·K_{|ν|}。
       **rev6 修符号**（负责人实测：全部随机负阶点的 |got−ref|/ref 精确等于
       1/2 量级且与 x 无关 ⇒ 常数项符号错）：由 I_{1/2} = √(2/πx)·sinh x、
       I_{−1/2} = √(2/πx)·cosh x、K_{1/2} = √(π/2x)·e^{−x} 手算复核：
       I_{−1/2} − I_{1/2} = √(2/πx)·e^{−x} = (2/π)·sin(π/2)·K_{1/2} ⇒ 关系是
       **I_{−ν} = I_ν + (2/π)·sin(πν)·K_ν**（旧实现写成减号 ⇒ 整族偏
       2·(2/π)·sin(π|ν|)·K_{|ν|}）。 */
    const bool reflect = (nu < 0.0) && (RoundNearest(nu) != nu);
    const double nuEff = (nu < 0.0) ? -nu : nu;

    if (xs == 0.0) {
        if (nu < 0.0) {
            return XM_DOMAIN;
        }
        *value = (nu == 0.0) ? 1.0 : 0.0;
        err->abs = 0.0;
        err->rel = 0.0;
        return XM_OK;
    }

    /* 求 I_{|ν|}（正阶）与其误差界 */
    double vPos = 0.0;
    double absPos = 0.0;
    double relPos = 0.0;
    BesselOut out;
    if ((xs <= kBesselISeriesLimit) || (std::fabs(nuEff) > xs)) {
        Dd val{0.0, 0.0};
        double trunc = 0.0;
        double rel = 0.0;
        if (!BesselISeriesDd(nuEff, xs, val, trunc, rel)) {
            return XM_NUMERIC;
        }
        vPos = DdToDouble(val);
        /* 误差界：截断（绝对）+ 前因子的 DD 误差 + 末位一次舍入（4u 裕度） */
        absPos = trunc;
        relPos = rel + (4.0 * XM_REAL_EPSILON);
    } else {
        double arel = 0.0;
        BesselIAsym(nuEff, xs, out, arel);
        if (!Xm_IsFinite(out.value)) {
            return XM_NUMERIC; /* I_ν 随 x 指数增长 ⇒ 溢出 */
        }
        vPos = out.value;
        absPos = out.trunc;
        relPos = arel;
    }
    if (!Xm_IsFinite(vPos)) {
        return XM_NUMERIC;
    }

    if (!reflect) {
        const double v = sign * vPos;
        *value = v;
        *err = MakeBound(absPos, relPos, v);
        return XM_OK;
    }

    /* **反射项**：I_ν(x) = I_{|ν|}(x) + (2/π)·sin(π|ν|)·K_{|ν|}(x)（rev6：加号）
       **rev7：系数走 DD**（`ddSinPi`）——double 的 `Sin(kPi·nuEff)` 把 π·ν 的
       **乘积舍入** u·|πν| 直接带进 sin ⇒ 系数带相对误差 u·|πν|/|sin(πν)|
       （Y 族曾因同一形态偏 1792 ulp，见 BesselY.cpp 的 R5）。 */
    double kVal = 0.0;
    XmErrBound kErr;
    const XmStatus kst = XmSpecial_BesselK(nuEff, xs, &kVal, &kErr);
    if (kst != XM_OK) {
        return kst;
    }
    const Dd coefDd =
        xm::special::ddMul(xm::special::ddSinPi(nuEff),
                            Dd{xm::special::kTwoOverPiHi, xm::special::kTwoOverPiLo});
    const double coef = DdToDouble(coefDd);
    const double term = coef * kVal;
    const double v = sign * (vPos + term);
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }
    /* 误差界：两项各自的截断 + 前因子的相对误差 + K 项的误差 + 两项相加的舍入。
       **相消必须如实计入**：反射项与 I_{|ν|} 同号相减时 |v| 可能远小于两项之和
       ⇒ 相对界按 (|vPos| + |term|)/|v| 放大（03 篇 §3.1 的 E2）。
       **rev7 修**：原先的界**只**含 `absPos`（截断）+ K 项 + 求和舍入，
       **丢掉了 I_{|ν|} 自身的相对误差界 `relPos·|vPos|`** ⇒ 界比实测误差小
       1.5…4 倍（实测 I_{−0.714}(7.658) 偏 8.5e−14 而界只有 6.7e−14）。 */
    const double roundSum = XM_REAL_EPSILON * (std::fabs(vPos) + std::fabs(term));
    /* K 项：|coef|·(K 的绝对界) + 系数自身 2/π 常数的 u */
    const double termBound =
        (std::fabs(coef) * kErr.abs) + (std::fabs(term) * XM_REAL_EPSILON);
    const double absTotal = absPos + (relPos * std::fabs(vPos)) + termBound + roundSum;
    const double relTotal =
        (std::fabs(v) > 0.0) ? (roundSum / std::fabs(v)) : (XM_REAL_EPSILON);
    *value = v;
    err->abs = absTotal;
    err->rel = relTotal;
    return XM_OK;
}
