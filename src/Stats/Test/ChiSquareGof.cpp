/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ChiSquareGof.cpp
 *  模块:   stats（L8 随机数与统计） / test（统计检验）
 *  职责:   `XmStats_ChiSquareGof`：卡方拟合优度检验（统计量 / 自由度 / p 值）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **自由度在库内扣减**（12 篇 §4.8）：`dof = 有效箱数 − 1 − 拟合参数个数`。
 *      扣错 ⇒ p 值偏大 ⇒ 检验变钝（假阴性）⇒ 这是统计检验里最难被发现的缺陷
 *      ⇒ 本入口把"拟合参数个数"做成显式入参，扣减规则落在**库内**而不是调用方
 *      手里。
 *
 *      **期望频数 < 5 的箱既不参与统计量、也不计入自由度**：这是卡方近似的
 *      **适用前提**（期望频数太小的箱，其贡献的 χ² 分布严重偏离）⇒ 把它们算进
 *      自由度会让 p 值偏大（检验变钝）⇒ 本层按"剔除"处理，并在头注释写明。
 *
 *      **p 值走 L7 的正则化不完全 Γ**（`XmSpecial_GammaInc`）⇒ **本层不实现
 *      第二份不完全 Γ**（00 篇 §3.2 的单一实现点原则；24 篇 §3 已登记
 *      `Stats/ → Special/` 的向下例外）。
 *
 *      **前提不满足 ⇒ XM_DOMAIN，不给不可信的 p 值**（12 篇 §4.8 的可判定性
 *      纪律）：有效箱数 < 2 或自由度 <= 0 ⇒ 拒绝执行，而不是"猜一个 p 值"。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、special/gamma、stats/test、
 *          stats/internal/xmi_sum
 *  导出:   XmStats_ChiSquareGof
 *  不变量: ① 失败路径不写任何出参（22 篇 §3.1）；
 *          ② 同一输入两次调用逐位相同；③ pValue ∈ [0,1]；dof >= 1
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（W13-L8c：L8 统计检验的卡方拟合优度）
 *============================================================================*/
#include "XMath/Stats/Test.h"

#include "XMath/Special/Gamma.h"

#include "Stats/Internal/XmI_Sum.hpp"

#include <cmath>
#include <cstdint>

extern "C" {

XmStatus XmStats_ChiSquareGof(const XmStatsChiSquareSpec* spec, XmStatsTestResult* out,
                               XmErrBound* err, XmCert* cert)
{
    if ((spec == nullptr) || (out == nullptr) || (err == nullptr) || (cert == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (spec->structSize != static_cast<uint32_t>(sizeof(XmStatsChiSquareSpec))) {
        return XM_BAD_PARAM;  ///< 23 篇 §4 第 4 条：版本不匹配
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmStatsTestResult))) {
        return XM_BAD_PARAM;  ///< 同上
    }
    const int64_t binCount = spec->binCount;
    if ((binCount < 2) || (spec->observed == nullptr) || (spec->expected == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (spec->fittedParams < 0) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(spec->alpha) || !(spec->alpha > 0.0) || !(spec->alpha < 1.0)) {
        return XM_BAD_PARAM;
    }

    /* ── 统计量：只累加期望频数 >= 5 的箱 ────────────────────────────────── */
    xm::stats::CompensatedSum statSum;
    int64_t usedBins = 0;
    int64_t totalObserved = 0;
    for (int64_t i = 0; i < binCount; ++i) {
        const double e = spec->expected[i];
        if (Xm_IsNaN(e) || Xm_IsInf(e) || !(e >= 0.0)) {
            return XM_BAD_PARAM;
        }
        const int64_t o = spec->observed[i];
        if (o < 0) {
            return XM_BAD_PARAM;
        }
        totalObserved += o;
        if (e >= 5.0) {
            const double d = static_cast<double>(o) - e;
            statSum.Add((d * d) / e);
            ++usedBins;
        }
    }
    if (usedBins < 2) {
        return XM_DOMAIN;  ///< 有效箱数不足 ⇒ 近似不适用（12 篇 §4.8）
    }
    const int64_t dof = usedBins - 1 - spec->fittedParams;
    if (dof < 1) {
        return XM_DOMAIN;  ///< 自由度不足 ⇒ p 值无定义
    }

    const double statistic = statSum.Total();
    if (!Xm_IsFinite(statistic)) {
        return XM_NUMERIC;
    }

    /* ── p 值：卡方上尾 = 1 − P(dof/2, χ²/2)，P 走 L7 的正则化不完全 Γ ───── */
    const double a = 0.5 * static_cast<double>(dof);
    const double xg = 0.5 * statistic;
    double pLower = 0.0;
    XmErrBound gErr = XmErrBound_Abs(0.0);
    if (XmSpecial_GammaInc(a, xg, &pLower, &gErr) != XM_OK) {
        return XM_NUMERIC;
    }
    double pValue = 1.0 - pLower;
    if (!(pValue >= 0.0)) {
        pValue = 0.0;
    }
    if (pValue > 1.0) {
        pValue = 1.0;
    }

    /* ── 误差界：只界统计量的 E1 舍入（每项 3 次舍入 + 求和的累积因子） ──── */
    const double u = xm::stats::UnitRoundoff;
    const double gc = xm::stats::GammaComp(static_cast<double>(binCount));
    XmErrBound bound;
    bound.abs = (gc + 4.0 * u) * statistic;
    bound.rel = 0.0;

    /* ── 可判定性：渐近近似的适用前提（有效箱数 / 样本量） ───────────────── */
    XmCert level = XM_CERT_UNVERIFIED;
    if ((usedBins < 5) || (totalObserved < 30)) {
        level = XM_CERT_INCONCLUSIVE;  ///< 判定不充分 ⇒ 不给决策
    }
    const bool reject = (level != XM_CERT_INCONCLUSIVE) && (pValue < spec->alpha);

    out->statistic = statistic;
    out->pValue = pValue;
    out->dof = dof;
    out->rejected = reject ? 1U : 0U;
    for (int i = 0; i < 7; ++i) {
        out->reserved[i] = 0U;
    }
    *err = bound;
    *cert = level;
    return XM_OK;
}

} /* extern "C" */
