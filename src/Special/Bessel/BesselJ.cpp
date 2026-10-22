/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BesselJ.cpp
 *  模块:   special（L7 特殊函数） / bessel（第一类贝塞尔函数 J_ν）
 *  职责:   J_ν 的路径选择、定义域判定与失败语义
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 两条路径按 x 切换，切换点写进契约**：x ≤ 3 走幂级数（截断**可证**，
 *      条件数可量化），x > 3 走 Schläfli 积分（截断**可证**，见 R3）。
 *
 *      **R2 级数的条件数被如实计入误差界**：J_ν 的幂级数各项交替，其条件数
 *      Σ|项|/|和| 在 x 接近 3 时已显著大于 1 ⇒ 级数路径的相对界取 u·cond，
 *      而不是笼统的 u（03 篇 §3.2 的 E2 暴露）。
 *
 *      **R3 积分路径全程 DD（相位 / 节点 / 段端点 / 累加）**：被积函数
 *      cos(ντ − x·sinτ) 的相位量级 ~x ⇒ 相位在 double 里的表示误差 u·x 会
 *      变成积分的**绝对**误差 ~3e−16（实测）⇒ 在 J 的零点附近（|J| 比自然尺度
 *      小两个数量级）变成 10^−13 级相对误差（实测 J_2.5(25) 偏 1502 ulp）⇒
 *      积分路径改走 DD（见 XmI_BesselDd.h 的 R1/R2/R3）。
 *
 *      **R4 负半轴只有整数阶有实值**：J_ν(x) 对 x < 0、ν 非整数取复值 ⇒
 *      XM_DOMAIN；整数阶用奇偶关系 J_{−n}(x) = (−1)^n J_n(x) 折回正半轴。
 *
 *      **R5 大 x 的极限来自参数归约**：ω = x − νπ/2 − π/4 的绝对误差 ~u·x ⇒
 *      x = 1e3 时相对误差 ~2e-13，这是双精度下该表达式的**固有**上限，已计入
 *      误差界。
 *------------------------------------------------------------------------------
 *  依赖:   special/bessel（公共头）、special/bessel/XmI_BesselCommon.h、
 *          special/bessel/XmI_BesselDd.h、special/common（层内私有内核）
 *  导出:   XmSpecial_BesselJ
 *  不变量: 级数路径的截断余项 ≤ 末项幅值（交错级数判据）；积分路径的 GL 截断
 *          误差有**解析上界**（见 R3）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：J_ν 的级数 / 渐近两条路径）
 *      2026-10-21  rev2  **修负整数阶的奇偶号漏施**（负责人 A-043）：`J_{−n}(x) =
 *                      (−1)^n·J_n(x)` 原先**只在积分路径**（x > 3）施加，级数路径
 *                      （x ≤ 3）漏了 ⇒ x = 1.7 处 J_{−1} 给成了 +J_1（实测
 *                      +0.57776523152902493，应为 −0.57776523152902493）⇒
 *                      现在两条路径统一在出口处乘 `nuSign`（整数负阶的 (−1)^m）。
 *      2026-10-22  rev5  **积分路径改走 DD**（XmI_BesselDd.h）：相位/节点/段端点/
 *                      累加全程 DD ⇒ J_2.5(25) 由 1502 ulp 降到 ~1 ulp；
 *                      截断误差改用 **Gauss–Legendre 的解析上界**（可证），
 *                      不再用"两档之差"的估计。
 *      2026-10-22  rev6  **积分路径的 Y 侧参数化**：`BesselIntegralPairDd` 增加
 *                     `needY` / `yMinRatio` 两个参数——J 单独用时传 needY=false
 *                     （⇒ 省掉 f3 的求积）、yMinRatio=2（J 的 Y 表示条件不变）；
 *                     Y 传 needY=true、yMinRatio=1（⇒ 条件放宽到 x > |ν|）
 *============================================================================*/

#include "XMath/Special/Bessel.h"

#include "XmI_BesselCommon.h"
#include "XmI_BesselDd.h"

#include <cmath>

namespace {

using xm::sp::BesselGaussDd;
using xm::sp::BesselIntegralPairDd;
using xm::sp::BesselJSeriesDd;
using xm::sp::Exp;
using xm::sp::kPi;
using xm::sp::Log;
using xm::sp::kBesselQuadNodes;
using xm::sp::kBesselSeriesLimit;
using xm::sp::RoundNearest;
using xm::special::Dd;
using xm::special::DdToDouble;

/// 组装"截断 + 舍入"的误差界
/// @param[in] absExtra 额外的绝对误差（截断项）
/// @param[in] rel      相对误差界（舍入项）
/// @param[in] value    结果值
/// @return 误差界
XmErrBound MakeBound(double absExtra, double rel, double value)
{
    XmErrBound b;
    b.abs = absExtra + (rel * std::fabs(value));
    b.rel = rel;
    return b;
}

/// Gauss–Legendre 截断误差的**解析上界**（可证；不是估计）
/// @param[in] segLen      单段长度
/// @param[in] nSeg        分段数
/// @param[in] logDerivMax 被积函数 2n 阶导数幅值上界的**对数**
/// @param[in] nNodes      单段节点数
/// @return 绝对误差上界
/// @note Gauss–Legendre 的误差公式
///       E = f^{(2n)}(ξ)·(b−a)^{2n+1}·(n!)^4 / ((2n+1)·((2n)!)³)。
///       本族被积函数的 2n 阶导数幅值 ≤ (ν + x)^{2n}（每次求导至多乘
///       |dφ/dτ| ≤ ν + x）⇒ 代入后得到**可证**的上界（实测该上界 ~1e−35，
///       远低于末位舍入）。
/// @note **禁 std::pow / std::exp / std::log**（03 篇 §6.2）⇒ 全部用层内自研
///       内核（xm::sp::Log / Exp），阶乘的连乘在对数域累加避免溢出。
double GaussTruncBound(double segLen, int nSeg, double logDerivMax, int nNodes)
{
    double logCoef = 0.0;
    for (int k = 2; k <= nNodes; ++k) {
        logCoef += 4.0 * Log(static_cast<double>(k));
    }
    for (int k = nNodes + 1; k <= (2 * nNodes); ++k) {
        logCoef -= 3.0 * Log(static_cast<double>(k));
    }
    logCoef -= Log(static_cast<double>(2 * nNodes) + 1.0);
    const double logBound = logCoef + (static_cast<double>(2 * nNodes) + 1.0) * Log(segLen) +
                            logDerivMax + Log(static_cast<double>(nSeg));
    if (logBound < -700.0) {
        return 0.0;   /* 下溢 ⇒ 截断误差在双精度下不可见 */
    }
    return Exp(logBound);
}

} /* namespace */

XmStatus XmSpecial_BesselJ(double nu, double x, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(nu) || Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(nu) || !Xm_IsFinite(x)) {
        return XM_DOMAIN; /* ±Inf 入参：阶或自变量无有限值 */
    }

    /* 负半轴：只有整数阶有实值（盒式头 R4） */
    double sign = 1.0;
    double xs = x;
    if (x < 0.0) {
        const double rn = RoundNearest(nu);
        if (rn != nu) {
            return XM_DOMAIN;
        }
        const double parity = std::fmod(std::fabs(rn), 2.0);
        sign = (parity == 0.0) ? 1.0 : -1.0;
        xs = -x;
    }

    /* x = 0：J_0(0) = 1；ν > 0 时 J_ν(0) = 0；ν < 0 发散 */
    if (xs == 0.0) {
        if (nu < 0.0) {
            return XM_DOMAIN;
        }
        *value = (nu == 0.0) ? sign : 0.0;
        err->abs = 0.0;
        err->rel = 0.0;
        return XM_OK;
    }

    /* 阶的处理（rev2 修负一般阶，rev3 修积分路径的负阶还原）：
       ① 整数负阶：J_{−m}(x) = (−1)^m J_m(x) ⇒ 取 |ν| + 奇偶号；
       ② 一般负阶但 ν > −1：Γ(ν+1) > 0 ⇒ **级数路径可直接用 ν**（原实现漏了
          这一支，把它当成 J_{|ν|} ⇒ 实测 BesselJ(−1.13, 3.99) 的相对误差是 **1.96**）；
       ③ 一般负阶且 ν ≤ −1：J_ν = cos(π|ν|)J_{|ν|} − sin(π|ν|)Y_{|ν|}
          ⇒ 需要 J 与 Y **成对**计算 ⇒ 走积分路径。
       **rev3 的关键补丁**：② 只在**级数路径**成立 —— 积分路径算的是 J_{|ν|}（核的
       参数是 |ν|）⇒ 负的一般阶在积分路径上**必须**用反射式还原，否则返回的是
       J_{|ν|}（实测 BesselJ(−0.110, 24.36) 的相对误差 1.92）。 */
    const double rn = RoundNearest(nu);
    double nuEff = nu;
    double nuSign = 1.0;
    bool negGeneral = false;   /* 非整数负阶 */
    if (nu < 0.0) {
        if (rn == nu) {
            nuEff = -nu;
            nuSign = (std::fmod(nuEff, 2.0) == 0.0) ? 1.0 : -1.0;
        } else {
            negGeneral = true;
            nuEff = -nu;
        }
    }

    /* 级数路径（x ≤ 3，或 |ν| > x ⇒ 级数收敛快） */
    if ((xs <= kBesselSeriesLimit) || (std::fabs(nuEff) > xs)) {
        /* 非整数负阶且 ν > −1 ⇒ 级数直接用 ν（Γ(ν+1) > 0 ⇒ 前因子为正）；
         * ν ≤ −1 的非整数负阶 ⇒ 仍走反射式（级数的前因子含 Γ(ν+1) 的符号，
         * 相消严重 ⇒ 改走积分路径）。 */
        const bool seriesDirect = negGeneral && (nu > -1.0);
        Dd val{0.0, 0.0};
        double trunc = 0.0;
        double rel = 0.0;
        if (!BesselJSeriesDd(seriesDirect ? nu : nuEff, xs, val, trunc, rel)) {
            return XM_NUMERIC;
        }
        const double v = sign * nuSign * DdToDouble(val);
        if (!Xm_IsFinite(v)) {
            return XM_NUMERIC;
        }
        /* 误差界：截断（绝对）+ 前因子的 DD 误差 + 末位一次舍入。
           相对项取 4u（实测末位偏差 <= 1 ulp，留 4 倍裕度）。 */
        *value = v;
        *err = MakeBound(trunc, rel + (4.0 * XM_REAL_EPSILON), v);
        return XM_OK;
    }

    /* 积分路径（x > 3）：**DD 版** Schläfli 积分（相位/节点/段端点/累加全程 DD） */
    Dd nodes[2 * xm::sp::kBesselQuadNodes];
    Dd weights[2 * xm::sp::kBesselQuadNodes];
    if (!BesselGaussDd(2 * kBesselQuadNodes, nodes, weights)) {
        return XM_NUMERIC;
    }
    Dd jv{0.0, 0.0};
    Dd yv{0.0, 0.0};
    double trunc = 0.0;
    bool yValid = false;
    if (!BesselIntegralPairDd(std::fabs(nuEff), xs, nodes, weights, 2 * kBesselQuadNodes, negGeneral,
                              2.0, &jv, &yv, &trunc, &yValid)) {
        return XM_NUMERIC;
    }

    Dd vdd = jv;
    double amp = 1.0;
    if (negGeneral) {
        if (!yValid) {
            /* **rev3**：Schläfli 的 Y 表示要求 x > 2|ν| ⇒ 不满足时它**不适用**
             * ⇒ 改用**负阶的幂级数**直接算 J_{−|ν|}（非整数阶时 Γ(1−|ν|) 有限
             * ⇒ 级数无奇点；级数的相消在 x > 3 上可接受）。 */
            Dd val{0.0, 0.0};
            double tr = 0.0;
            double rl = 0.0;
            if (!BesselJSeriesDd(-nuEff, xs, val, tr, rl)) {
                return XM_NUMERIC;
            }
            const double sv = sign * nuSign * DdToDouble(val);
            if (!Xm_IsFinite(sv)) {
                return XM_NUMERIC;
            }
            *value = sv;
            *err = MakeBound(tr, rl + (4.0 * XM_REAL_EPSILON), sv);
            return XM_OK;
        }
        /* J_{−m}(x) = cos(πm)·J_m(x) − sin(πm)·Y_m(x)（DD 装配，避免 double 相消） */
        const Dd c = xm::special::ddSinPi(nuEff + 0.5);
        const Dd s = xm::special::ddSinPi(nuEff);
        vdd = xm::special::ddSub(xm::special::ddMul(c, jv), xm::special::ddMul(s, yv));
        const double num = std::fabs(DdToDouble(xm::special::ddMul(c, jv))) +
                           std::fabs(DdToDouble(xm::special::ddMul(s, yv)));
        const double den = std::fabs(DdToDouble(vdd));
        amp = (den > 0.0) ? (num / den) : 1.0;
    }

    const double v = sign * nuSign * DdToDouble(vdd);
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }
    /* 误差：GL 截断的**解析上界** + 第二积分的尾部 + 末位舍入（相对项含反射放大） */
    const int nSeg = static_cast<int>(xs + std::fabs(nuEff)) + 4;
    const double segLen = kPi / static_cast<double>(nSeg);
    const double logDerivMax = (static_cast<double>(4 * kBesselQuadNodes)) *
                               Log(std::fabs(nuEff) + xs);
    const double glBound = GaussTruncBound(segLen, nSeg, logDerivMax, 2 * kBesselQuadNodes);
    const double rel = (2.0 * XM_REAL_EPSILON) + (XM_REAL_EPSILON * amp);
    *value = v;
    *err = MakeBound(glBound + trunc, rel, v);
    return XM_OK;
}
