/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Pchip.cpp
 *  模块:   numeric（L6 数值方法） / interp（保形三次 Hermite）
 *  职责:   Fritsch–Carlson 限幅的 PCHIP 节点导数与分段三次 Hermite 求值
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 PCHIP 是 C¹ 而非 C²**：节点导数由**限幅**规则构造（不是拟合）⇒
 *      插值函数处处连续且一阶导连续，但二阶导在节点处可能跳变。头注释已声明
 *      （研究陷阱⑥，10 篇 §1.3）⇒ 本实现**不**承诺二阶导连续。
 *
 *      **R2 限幅规则必须真正实现，否则「保形」是空话**：Fritsch–Carlson 的
 *      两步是「内部点取加权调和平均（异号则取 0）」+「把导数幅值限到 3 倍节点
 *      斜率」。缺任何一步，单调数据上就会出现过冲（插值跑到数据范围之外），
 *      而过冲正是 PCHIP 存在的理由。
 *
 *      **R3 端点导数用单侧三点公式**：端点不外插、不悬空 ⇒ 端点导数由相邻
 *      两段的信息构造，再按同一限幅规则处理（10 篇 §4.4 的端点条件）。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/interpolation、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::PchipDerivatives、xm::numeric::PchipEval
 *  不变量: 单调数据的节点导数满足 |d_k| ≤ 3|Δ_k| ⇒ 区间内无过冲
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O602：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：加点数上界判红（O(n) 工作区
 *                      ⇒ 分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上，25 篇 §3）
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_WORK_ELEMS（唯一公共定义点 numeric/chebyshev）
 *                      ⇒ 只留一份数字；并按裁定二订正「分配失败不可达」措辞
 *                      （① **不承诺**字面返回 XM_OOM）
 *============================================================================*/

#include "XMath/Numeric/Interpolation.h"


#include <cmath>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"

namespace xm {
namespace numeric {

bool PchipDerivatives(const double* x, const double* y, int64_t n, double* d)
{
    if ((x == nullptr) || (y == nullptr) || (d == nullptr) || (n < 2)) {
        return false;
    }
    /* D-45 ①「有界分配」：节点斜率缓冲 `sec(n−1)` 是 O(n) ⇒ 上界先判红 ⇒
     * 分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上（25 篇 §3）。 */
    if (n > XM_NUMERIC_MAX_WORK_ELEMS) {
        return false;
    }
    /* 节点斜率 Δ_k = (y_{k+1} − y_k)/h_k */
    std::vector<double> sec(static_cast<size_t>(n - 1), 0.0);
    for (int64_t k = 0; k < n - 1; ++k) {
        const double h = x[k + 1] - x[k];
        if (!(h > 0.0)) {
            return false;
        }
        const double v = y[k + 1] - y[k];
        if (!Xm_IsFinite(v)) {
            return false;
        }
        sec[static_cast<size_t>(k)] = v / h;
    }
    if (n == 2) {
        d[0] = sec[0];
        d[1] = sec[0];
        return true;
    }
    /* 内部点：同号 ⇒ 加权调和平均；异号（含零）⇒ 取 0（保形的关键） */
    for (int64_t k = 1; k < n - 1; ++k) {
        const double dkm = sec[static_cast<size_t>(k - 1)];
        const double dk = sec[static_cast<size_t>(k)];
        double m = 0.0;
        if ((dkm * dk) > 0.0) {
            const double h0 = x[k] - x[k - 1];
            const double h1 = x[k + 1] - x[k];
            const double w0 = (2.0 * h1) + h0;
            const double w1 = h1 + (2.0 * h0);
            m = (w0 + w1) / ((w0 / dkm) + (w1 / dk));
        }
        d[k] = m;
    }
    /* 端点：单侧三点公式 */
    {
        const double h0 = x[1] - x[0];
        const double h1 = x[2] - x[1];
        const double d0 = sec[0];
        const double d1 = sec[1];
        double m = (((2.0 * h0) + h1) * d0 - (h0 * d1)) / (h0 + h1);
        if (m * d0 <= 0.0) {
            m = 0.0;
        } else if (std::fabs(m) > (3.0 * std::fabs(d0))) {
            m = 3.0 * d0;
        }
        d[0] = m;
    }
    {
        const double h0 = x[n - 2] - x[n - 3];
        const double h1 = x[n - 1] - x[n - 2];
        const double dm1 = sec[static_cast<size_t>(n - 3)];
        const double dm = sec[static_cast<size_t>(n - 2)];
        double m = (((2.0 * h1) + h0) * dm - (h1 * dm1)) / (h1 + h0);
        if (m * dm <= 0.0) {
            m = 0.0;
        } else if (std::fabs(m) > (3.0 * std::fabs(dm))) {
            m = 3.0 * dm;
        }
        d[n - 1] = m;
    }
    /* 限幅（内部点） */
    for (int64_t k = 1; k < n - 1; ++k) {
        const double dk = sec[static_cast<size_t>(k)];
        if (dk == 0.0) {
            d[k] = 0.0;
        } else if (std::fabs(d[k]) > (3.0 * std::fabs(dk))) {
            d[k] = 3.0 * dk;
        }
    }
    return true;
}

void PchipEval(const double* x, const double* y, const double* d, int64_t n, double t, double* v,
               double* v1, double* v2)
{
    /* 定位区间（节点严格递增 ⇒ 二分） */
    int64_t lo = 0;
    int64_t hi = n - 1;
    while ((hi - lo) > 1) {
        const int64_t mid = lo + ((hi - lo) / 2);
        if (t < x[mid]) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    const double h = x[lo + 1] - x[lo];
    const double s = (t - x[lo]) / h;
    const double s2 = s * s;
    const double s3 = s2 * s;
    const double y0 = y[lo];
    const double y1 = y[lo + 1];
    const double d0 = d[lo];
    const double d1 = d[lo + 1];
    /* Hermite 基函数与其导数 */
    const double h00 = (2.0 * s3) - (3.0 * s2) + 1.0;
    const double h10 = s3 - (2.0 * s2) + s;
    const double h01 = (-2.0 * s3) + (3.0 * s2);
    const double h11 = s3 - s2;
    const double dh00 = (6.0 * s2) - (6.0 * s);
    const double dh10 = (3.0 * s2) - (4.0 * s) + 1.0;
    const double dh01 = (-6.0 * s2) + (6.0 * s);
    const double dh11 = (3.0 * s2) - (2.0 * s);
    const double ddh00 = (12.0 * s) - 6.0;
    const double ddh10 = (6.0 * s) - 4.0;
    const double ddh01 = (-12.0 * s) + 6.0;
    const double ddh11 = (6.0 * s) - 2.0;
    if (v != nullptr) {
        *v = (h00 * y0) + (h10 * h * d0) + (h01 * y1) + (h11 * h * d1);
    }
    if (v1 != nullptr) {
        *v1 = ((dh00 * y0) / h) + (dh10 * d0) + ((dh01 * y1) / h) + (dh11 * d1);
    }
    if (v2 != nullptr) {
        *v2 = (((ddh00 * y0) + (ddh10 * d0 * h)) / (h * h)) +
               (((ddh01 * y1) + (ddh11 * d1 * h)) / (h * h));
    }
}

} /* namespace numeric */
} /* namespace xm */
