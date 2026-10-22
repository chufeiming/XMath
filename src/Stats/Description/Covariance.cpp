/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Covariance.cpp
 *  模块:   stats（L8 随机数与统计） / description（描述统计）
 *  职责:   `XmStats_Covariance`：两个等长样本的无偏协方差（分母 n−1）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **两个均值一次遍历同时求出**（12 篇 §4.7）：两个样本的均值互不依赖 ⇒
 *      一遍扫描同时累加两个补偿和 ⇒ 求和顺序固定为**输入顺序**⇒ 逐位可复现。
 *
 *      **中心化让均值误差的一阶项精确抵消**：记 `e_x,i = x_i − x̄`、
 *      `e_y,i = y_i − ȳ`（精确算术下 `Σe_x,i = Σe_y,i = 0`），离差
 *      `d_x,i = e_x,i − δ_x`、`d_y,i = e_y,i − δ_y`（`δ` 是均值的计算误差）⇒
 *      `Σ d_x,i·d_y,i = Σ e_x,i·e_y,i + n·δ_x·δ_y` ⇒ **一阶交叉项消失**，只剩
 *      `n·δ_x·δ_y` 的二次项。⇒ 误差界因此比"逐项传播"紧一个量级。
 *
 *      **误差界按"绝对值的和"给，不按 |协方差| 给**：协方差在强反相关时会发生
 *      **灾难性相消**（`Σ d_x·d_y` 的绝对值之和 ≫ |协方差|）⇒ 用 |协方差| 作
 *      代理会**低估**误差 ⇒ 这里用补偿求和的 `Σ|d_x,i·d_y,i|` 作代理（诚实地
 *      变宽）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、stats/descriptive、stats/internal/xmi_sum
 *  导出:   XmStats_Covariance
 *  不变量: ① 失败路径不写任何出参（22 篇 §3.1）；
 *          ② 同一输入两次调用逐位相同；③ 调用方的两个数组都不被修改
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（W13-L8c：L8 描述统计的协方差入口）
 *============================================================================*/
#include "XMath/Stats/Descriptive.h"

#include "Stats/Internal/XmI_Sum.hpp"

#include <cmath>
#include <cstdint>

extern "C" {

XmStatus XmStats_Covariance(const XmStatsSampleView* x, const XmStatsSampleView* y, double* out,
                             XmErrBound* err)
{
    if ((x == nullptr) || (y == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((x->structSize != static_cast<uint32_t>(sizeof(XmStatsSampleView)))
        || (y->structSize != static_cast<uint32_t>(sizeof(XmStatsSampleView)))) {
        return XM_BAD_PARAM;  ///< 23 篇 §4 第 4 条：版本不匹配
    }
    if ((x->count <= 0) || (y->count <= 0) || (x->values == nullptr) || (y->values == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (x->count != y->count) {
        return XM_BAD_PARAM;  ///< 两个样本必须等长
    }
    const int64_t n = x->count;
    if (n < 2) {
        return XM_DOMAIN;  ///< 无偏协方差需 n >= 2
    }

    const double dn = static_cast<double>(n);
    const double dn1 = static_cast<double>(n - 1);
    const double u = xm::stats::UnitRoundoff;

    /* ── 第一遍：NaN / ±Inf 守卫 + 两个均值（一次遍历） ───────────────────── */
    xm::stats::CompensatedSum sx;
    xm::stats::CompensatedSum sy;
    xm::stats::CompensatedSum sax;
    xm::stats::CompensatedSum say;
    for (int64_t i = 0; i < n; ++i) {
        const double vx = x->values[i];
        const double vy = y->values[i];
        if (Xm_IsNaN(vx) || Xm_IsNaN(vy)) {
            return XM_BAD_PARAM;
        }
        if (Xm_IsInf(vx) || Xm_IsInf(vy)) {
            return XM_DOMAIN;
        }
        sx.Add(vx);
        sy.Add(vy);
        sax.Add(std::fabs(vx));
        say.Add(std::fabs(vy));
    }
    const double mx = sx.Total() / dn;
    const double my = sy.Total() / dn;

    /* ── 第二遍：离差乘积 ─────────────────────────────────────────────────── */
    xm::stats::CompensatedSum sprod;
    xm::stats::CompensatedSum sabsprod;
    for (int64_t i = 0; i < n; ++i) {
        const double dx = x->values[i] - mx;
        const double dy = y->values[i] - my;
        const double p = dx * dy;
        sprod.Add(p);
        sabsprod.Add(std::fabs(p));
    }
    const double covariance = sprod.Total() / dn1;

    /* ── 误差界（只含数值误差 E1） ────────────────────────────────────────── */
    const double gc = xm::stats::GammaComp(dn);
    const double epsMx = (gc + u) * sax.Total() / dn;
    const double epsMy = (gc + u) * say.Total() / dn;
    const double absProd = sabsprod.Total() / dn1;
    const double epsCov = ((gc + 4.0 * u) * absProd) + (dn * epsMx * epsMy / dn1);

    XmErrBound bound;
    bound.abs = epsCov;
    bound.rel = 0.0;

    *out = covariance;
    *err = bound;
    return XM_OK;
}

} /* extern "C" */
