/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Exponential.cpp
 *  模块:   stats（L8 随机数与统计） / distribution（指数分布）
 *  职责:   `XmStats_Exponential`：Ziggurat 采样与参数校验
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **尺度参数的约定**：`E[X] = scale`、`Var = scale²`（与 12 篇 §2.3 的
 *      头注释一致）⇒ 内部采的是**率 1** 的标准指数，再乘 scale。
 *
 *      **尾部用精确的逆 CDF**：`x = r − ln(1−u)`（率 1 的指数右移 r）⇒
 *      尾部的密度恰为 `e^{−x}`，**无偏、无拒绝**（Ziggurat 的指数尾部提议
 *      本身就是精确逆 CDF ⇒ 接受概率恒为 1）。
 *
 *      **参数域**：`scale <= 0` ⇒ 坏参数；NaN ⇒ 坏参数；±Inf ⇒ 值域外。
 *      失败路径**不写出参**（22 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、stats/generator、stats/distribution、
 *          stats/internal/xmi_random、stats/internal/xmi_ziggurat
 *  导出:   XmStats_Exponential
 *  不变量: ① 失败路径不写任何出参；
 *          ② 同一发生器状态 + 同一参数 ⇒ 同一样本（逐位可复现）
 *  线程:   confined（状态由调用方持有）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 指数分布）
 *============================================================================*/
#include "XMath/Stats/Distribution.h"

#include "Stats/Internal/XmI_Random.hpp"
#include "Stats/Internal/XmI_Ziggurat.hpp"

extern "C" {

XmStatus XmStats_Exponential(XmStatsGenerator* g, double scale, double* out)
{
    if (!xm::stats::GeneratorOk(g) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(scale)) {
        return XM_BAD_PARAM;  ///< 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(scale)) {
        return XM_DOMAIN;  ///< ±Inf 不在指数分布的定义域内
    }
    if (!(scale > 0.0)) {
        return XM_BAD_PARAM;  ///< scale <= 0
    }
    const double e = xm::stats::zig::SampleExp(&g->bitgen);
    const double v = scale * e;
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;  ///< 中间结果溢出（失败不写出参）
    }
    *out = v;
    return XM_OK;
}

} /* extern "C" */
