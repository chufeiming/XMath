/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Normal.cpp
 *  模块:   stats（L8 随机数与统计） / distribution（正态分布）
 *  职责:   `XmStats_Normal` / `XmStats_StandardNormal`：Ziggurat 采样与参数校验
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **尾部不用三角函数**：Box–Muller 的 `cos(2πu)` 在大 |z| 上丢精度
 *      （相位抵消），且每样本要一次超越函数 ⇒ 本层用 Ziggurat 的"指数提议 +
 *      精确拒绝"处理尾部（|x| > r ≈ 2.57σ）⇒ 尾部无偏、也不引入三角函数。
 *
 *      **Ziggurat 的表是编译期常量**（见 XmI_Ziggurat.hpp）⇒ 本文件只做
 *      "取标准正态样本 + 仿射变换"两件事。
 *
 *      **参数域**：`sigma <= 0` ⇒ 坏参数（03 篇 §5.1：入参坏 ≠ 算不出）；
 *      NaN ⇒ 坏参数；±Inf ⇒ 值域外（分布没有无穷大的标准差）⇒ XM_DOMAIN。
 *      失败路径**不写出参**（22 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、stats/generator、stats/distribution、
 *          stats/internal/xmi_random、stats/internal/xmi_ziggurat
 *  导出:   XmStats_Normal、XmStats_StandardNormal
 *  不变量: ① 失败路径不写任何出参；
 *          ② 同一发生器状态 + 同一参数 ⇒ 同一样本（逐位可复现）
 *  线程:   confined（状态由调用方持有）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 正态分布）
 *============================================================================*/
#include "XMath/Stats/Distribution.h"

#include "Stats/Internal/XmI_Random.hpp"
#include "Stats/Internal/XmI_Ziggurat.hpp"

namespace xm {
namespace stats {
namespace {

/// 正态采样的公共实现（mean/sigma 已过域校验）
double NormalImpl(XmStatsGenerator* g, double mean, double sigma)
{
    const double z = zig::SampleNormal(&g->bitgen);
    return mean + sigma * z;
}

} /* namespace */
} /* namespace stats */
} /* namespace xm */

extern "C" {

XmStatus XmStats_Normal(XmStatsGenerator* g, double mean, double sigma, double* out)
{
    if (!xm::stats::GeneratorOk(g) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(mean) || Xm_IsNaN(sigma)) {
        return XM_BAD_PARAM;  ///< 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(mean) || Xm_IsInf(sigma)) {
        return XM_DOMAIN;  ///< ±Inf 不在正态分布的定义域内
    }
    if (!(sigma > 0.0)) {
        return XM_BAD_PARAM;  ///< sigma <= 0
    }
    const double v = xm::stats::NormalImpl(g, mean, sigma);
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;  ///< 中间结果溢出（失败不写出参）
    }
    *out = v;
    return XM_OK;
}

XmStatus XmStats_StandardNormal(XmStatsGenerator* g, double* out)
{
    return XmStats_Normal(g, 0.0, 1.0, out);
}

} /* extern "C" */
