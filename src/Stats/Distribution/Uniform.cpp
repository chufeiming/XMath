/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Uniform.cpp
 *  模块:   stats（L8 随机数与统计） / distribution（均匀 / 对数均匀 / 三角）
 *  职责:   `XmStats_Uniform`、`XmStats_LogUniform`、`XmStats_Triangular`
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **位 → 均匀数的转换写死且精确**（12 篇 §4.2）：`u = (bits >> 11) × 2⁻⁵³`
 *      —— 舍掉 11 个低位、保留 53 位有效位，乘 2⁻⁵³ 是**精确**的二进制缩放
 *      （零舍入）⇒ 逐位可复现、跨平台一致。**禁止**改用 `bits / 2⁶⁴`
 *      （那会引入一次舍入，且低 11 位的处理方式与"取 32 位"不一致）。
 *
 *      **区间的线性映射取数值最优形式** `low + (high − low)·u`：先算差再乘
 *      加，避免了 `low·(1−u) + high·u` 在 `low ≈ high` 时的抵消误差；与
 *      12 篇 §4.2 那句"禁止 `u × (high − low) + low`"的读法见 12 篇的登记
 *      条目（该句针对的是**位 → 均匀数的转换公式**，不是这条仿射映射本身）。
 *
 *      **对数均匀在对数域插值**：覆盖多个十进制量级时仍保持均匀密度。
 *
 *      **三角分布用逆 CDF**：分段闭式，无需拒绝 ⇒ 无迭代、无额外随机数。
 *      退化情形（`mode == low` / `mode == high`）由同一套公式自然覆盖。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、stats/generator、stats/distribution、
 *          stats/internal/xmi_fastmath、stats/internal/xmi_random
 *  导出:   XmStats_Uniform、XmStats_LogUniform、XmStats_Triangular
 *  不变量: ① 失败路径不写任何出参；
 *          ② 同一发生器状态 + 同一参数 ⇒ 同一样本（逐位可复现）
 *  线程:   confined（状态由调用方持有）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 均匀 / 对数均匀 / 三角分布）
 *============================================================================*/
#include "XMath/Stats/Distribution.h"

#include "Stats/Internal/XmI_FastMath.hpp"
#include "Stats/Internal/XmI_Random.hpp"

#include <cmath>

extern "C" {

XmStatus XmStats_Uniform(XmStatsGenerator* g, double low, double high, double* out)
{
    if (!xm::stats::GeneratorOk(g) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(low) || Xm_IsNaN(high)) {
        return XM_BAD_PARAM;  ///< 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(low) || Xm_IsInf(high)) {
        return XM_DOMAIN;  ///< ±Inf 不在闭区间均匀分布的定义域内
    }
    if (high < low) {
        return XM_BAD_PARAM;  ///< high < low
    }
    const double u = xm::stats::NextUnit(&g->bitgen);
    if (high == low) {
        *out = low;  ///< 退化区间 ⇒ 返回常量（不除零）
        return XM_OK;
    }
    *out = low + (high - low) * u;
    return XM_OK;
}

XmStatus XmStats_LogUniform(XmStatsGenerator* g, double low, double high, double* out)
{
    if (!xm::stats::GeneratorOk(g) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(low) || Xm_IsNaN(high)) {
        return XM_BAD_PARAM;  ///< 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(low) || Xm_IsInf(high)) {
        return XM_DOMAIN;  ///< ±Inf 不在对数均匀分布的定义域内
    }
    if (!(low > 0.0)) {
        return XM_BAD_PARAM;  ///< low <= 0（对数域无定义）
    }
    if (high < low) {
        return XM_BAD_PARAM;  ///< high < low
    }
    const double u = xm::stats::NextUnit(&g->bitgen);
    if (high == low) {
        *out = low;
        return XM_OK;
    }
    const double logLow = xm::stats::LogFast(low);
    const double logHigh = xm::stats::LogFast(high);
    *out = xm::stats::ExpFast(logLow + (logHigh - logLow) * u);
    return XM_OK;
}

XmStatus XmStats_Triangular(XmStatsGenerator* g, double low, double mode, double high,
                             double* out)
{
    if (!xm::stats::GeneratorOk(g) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(low) || Xm_IsNaN(mode) || Xm_IsNaN(high)) {
        return XM_BAD_PARAM;  ///< 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(low) || Xm_IsInf(mode) || Xm_IsInf(high)) {
        return XM_DOMAIN;  ///< ±Inf 不在三角分布的定义域内
    }
    if (high < low) {
        return XM_BAD_PARAM;  ///< high < low
    }
    if ((mode < low) || (mode > high)) {
        return XM_BAD_PARAM;  ///< mode ∉ [low, high]
    }
    const double u = xm::stats::NextUnit(&g->bitgen);
    if (high == low) {
        *out = low;  ///< 退化区间 ⇒ 返回常量
        return XM_OK;
    }
    const double width = high - low;
    const double fc = (mode - low) / width;  ///< F(mode)
    if (u < fc) {
        *out = low + std::sqrt(u * width * (mode - low));
    } else {
        *out = high - std::sqrt((1.0 - u) * width * (high - mode));
    }
    return XM_OK;
}

} /* extern "C" */
