/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Gamma.cpp
 *  模块:   stats（L8 随机数与统计） / distribution（伽马分布）
 *  职责:   `XmStats_Gamma`：Marsaglia–Tsang 接受–拒绝法（含小形状提升路径）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **伽马不用 Ziggurat**（12 篇 §4.4 的取舍登记）：Ziggurat 的表随形状
 *      变化，每次采样重建 256 步表的代价（256 次超越函数）远高于采样本身
 *      ⇒ 伽马改用接受–拒绝法。
 *
 *      **shape >= 1：Marsaglia–Tsang**（`d = shape − 1/3`，
 *      `c = 1/√(9d)`，提议 `x ~ N(0,1)`、`v = 1 + c·x`，接受条件
 *      `log(u) < x²/2 + d(1 − v + log v)`）⇒ 接受率约 0.95。
 *      内部复用**同一层**的 Ziggurat 标准正态 ⇒ 不引入第二份正态实现。
 *
 *      **shape < 1：Boost 的"提升形状 + 幂变换"**——先采 `G ~ Gamma(shape+1)`
 *      （此时形状 >= 1，走上面那条路径），再取 `X = G·U^{1/shape}`（U ~ U(0,1)）
 *      ⇒ `X ~ Gamma(shape)`（形状参数与尺度的幂律关系）。
 *      ⚠ 这里**不能**写成 `G^{1/shape}`：那会得到 E[X] = (shape+1)·(shape+1)，
 *      对 shape = 0.5 是 3.75 而非 0.5（实测曾因此失败）。
 *
 *      **参数域**：`shape <= 0` 或 `scale <= 0` ⇒ 坏参数；NaN ⇒ 坏参数；
 *      ±Inf ⇒ 值域外。失败路径**不写出参**（22 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、stats/generator、stats/distribution、
 *          stats/internal/xmi_fastmath、stats/internal/xmi_random、
 *          stats/internal/xmi_ziggurat
 *  导出:   XmStats_Gamma
 *  不变量: ① 失败路径不写任何出参；
 *          ② 同一发生器状态 + 同一参数 ⇒ 同一样本（逐位可复现）
 *  线程:   confined（状态由调用方持有）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 伽马分布）
 *============================================================================*/
#include "XMath/Stats/Distribution.h"

#include "Stats/Internal/XmI_FastMath.hpp"
#include "Stats/Internal/XmI_Random.hpp"
#include "Stats/Internal/XmI_Ziggurat.hpp"

#include <cmath>

namespace xm {
namespace stats {
namespace {

/// 形状 >= 1 的伽马样本（Marsaglia–Tsang；`shape` 须 >= 1）
/// @param[in,out] bg    比特发生器
/// @param[in]     shape 形状（>= 1）
/// @return 率 1、尺度 1 的伽马样本
double GammaShapeGe1(XmStatsBitGenerator* bg, double shape)
{
    const double d = shape - (1.0 / 3.0);
    const double c = 1.0 / std::sqrt(9.0 * d);  ///< sqrt 是 IEEE 精确舍入 ⇒ 位级可复现
    for (;;) {
        const double x = zig::SampleNormal(bg);
        const double v = 1.0 + c * x;
        if (!(v > 0.0)) {
            continue;  ///< v <= 0 ⇒ 提议落在定义域外 ⇒ 重抽
        }
        const double v3 = v * v * v;
        const double u = NextUnitOpen(bg);
        const double lhs = LogFast(u);
        /* Marsaglia–Tsang 的接受条件（此处 v 已是 v³） */
        const double rhs = 0.5 * x * x + d * (1.0 - v3 + LogFast(v3));
        if (lhs < rhs) {
            return d * v3;
        }
    }
}

} /* namespace */
} /* namespace stats */
} /* namespace xm */

extern "C" {

XmStatus XmStats_Gamma(XmStatsGenerator* g, double shape, double scale, double* out)
{
    if (!xm::stats::GeneratorOk(g) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(shape) || Xm_IsNaN(scale)) {
        return XM_BAD_PARAM;  ///< 03 篇 §5.1：NaN 入参是坏参数
    }
    if (Xm_IsInf(shape) || Xm_IsInf(scale)) {
        return XM_DOMAIN;  ///< ±Inf 不在伽马分布的定义域内
    }
    if (!(shape > 0.0)) {
        return XM_BAD_PARAM;  ///< shape <= 0
    }
    if (!(scale > 0.0)) {
        return XM_BAD_PARAM;  ///< scale <= 0
    }

    double unit = 0.0;
    if (shape >= 1.0) {
        unit = xm::stats::GammaShapeGe1(&g->bitgen, shape);
    } else {
        /* Boost 法：先采 Gamma(shape+1)，再乘一个 U^(1/shape)（U ~ Uniform(0,1)） */
        const double boosted = xm::stats::GammaShapeGe1(&g->bitgen, shape + 1.0);
        const double u = xm::stats::NextUnitOpen(&g->bitgen);
        unit = boosted * xm::stats::ExpFast(xm::stats::LogFast(u) / shape);
    }
    const double v = scale * unit;
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;  ///< 中间结果溢出（失败不写出参）
    }
    *out = v;
    return XM_OK;
}

} /* extern "C" */
