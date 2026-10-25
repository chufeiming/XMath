/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Richardson.cpp
 *  模块:   numeric（L6 数值方法） / diff（Richardson 外推求导）
 *  职责:   前向差商 + 多级 Richardson 外推；外推权重的误差界传播
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 外推的正确性依赖「误差是 h 的幂次单项式」**：前向差商的截断误差是
 *      `h·f''/2 + h²·f'''/6 + …` ⇒ 只有在光滑函数上，外推才有意义。若 f 有
 *      折点（f'' 不连续），外推会把不连续放大 ⇒ 此时外推值不可信，只能靠
 *      经验残差判断（10 篇 §4.7 的风险列）。
 *
 *      **R2 外推权重必须显式传播到误差界**：外推值是若干个差商的线性组合
 *      `Σ V_m·D_m`，其舍入误差是 `Σ|V_m|·|δD_m|` ⇒ 只把**最后一个**差商的
 *      舍入当界会**低估**复合误差（本文件按权重绝对值求和，见盒式头 R2）。
 *
 *      **R3 什么情况下能给「真上界」**：只有**未外推**的差商（levels = 1）能用
 *      Taylor 余项定理给出严格界 `h·|f''|/2`；外推后领头项变成 `h^{L+1}·f^{(L+2)}`
 *      ⇒ 需要更高阶导数界，给不出 ⇒ `cert` 恒为 UNVERIFIED，截断只给**估计**
 *      （相邻两层外推值之差）。
 *
 *      **R4 levels = 1 必须真的「不外推」**：早先取的是外推表的对角元
 *      `table[1][1] = 2·D(h/2) − D(h)`（**二阶**公式）⇒ 它的截断领头项是
 *      `h²·f'''/12`，**不是** `h·f''/2` ⇒ 那个「严格界」与 `BOUNDED` 的断言
 *      在一般情况下**不成立**（反例：f(x) = x³ 在 x = 0 处 f'' = 0 ⇒ 界为 0，
 *      而真实误差 = h²/2 > 0）。故 levels = 1 时取**未外推**的差商
 *      `table[0][0] = (f(x+h) − f(x))/h` ⇒ Taylor 余项界 `h·|f''|/2` 严格成立。
 *      实测口径差：未外推差商在 h = 1e-4、sin 上的相对误差 ~5e-5（= h·|f''|/(2|f'|)），
 *      而二阶外推值是 ~8e-10（= h²·|f'''|/(12|f'|)）——**两者不可混同**。
 *
 *      **R5 失败路径不写调用方出参（22 篇 §3.1；P2 型整改）**：逐点外推在循环里
 *      推进，一旦某点的外推值非有限就返回 `XM_NUMERIC` ⇒ 若在循环里就写调用方的
 *      `deriv`，失败时调用方读到的是**半成品**（前若干点是新值、其余是旧值）⇒
 *      调用方分不清「读到半成品」与「读到旧值」⇒ 故循环里写**层内工作区**，
 *      **全部算完、确认不会再失败后一次性提交**到 `deriv`。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/differentiate、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::RichardsonDeriv
 *  不变量: 成功时 deriv 逐点有限；errAbs >= 0；errEst >= 0
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O605：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：加求导点数上界判红（受约束
 *                      的是 n·(levels+1) 个取样点 ⇒ 分配量有可证上界 ⇒ 分配失败
 *                      被限制在**有界的小额申请**上，25 篇 §3）
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_WORK_ELEMS（唯一公共定义点 numeric/chebyshev）
 *                      ⇒ 只留一份数字；并按裁定二订正「分配失败不可达」措辞
 *                      （① **不承诺**字面返回 XM_OOM）
 *      2026-10-25  rev4  W-N6a（22 篇 §3.1 P2 型整改）：求导值先写层内工作区、
 *                      全部算完才一次性提交到调用方的 `deriv` ⇒ 失败（XM_NUMERIC）
 *                      时 `deriv` 保持调用方原值（不再留半成品）
 *============================================================================*/

#include "XMath/Numeric/Differentiate.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"


namespace xm {
namespace numeric {

namespace {

/// 外推层数上限（层数越多，差商越小、相消越严重）
constexpr int64_t kMaxLevels = 12;

/// 默认层数
constexpr int64_t kDefaultLevels = 4;

/// ε^(1/m)：m ≥ 2 时的单位舍入的 1/m 次幂
/// @param[in] m 指数的分母（m ≥ 2）
/// @return kUnitRoundoff^(1/m)
/// @note **纯算术实现**：把 1/m 展开成二进制小数 `Σ b_k·2^{−k}`，逐位用
///       「重复开方」算 `ε^{2^{−k}}` 再相乘 ⇒ 不调用任何超越函数
///       （03 篇 §6.2）。40 位截断 ⇒ 指数的相对误差 ~1e-12。
double EpsRoot(int64_t m)
{
    if (m < 2) {
        return kUnitRoundoff;
    }
    double frac = 1.0 / static_cast<double>(m);
    double root = kUnitRoundoff;  /* ε^{2^0} */
    double value = 1.0;
    for (int64_t k = 1; k <= 40; ++k) {
        root = std::sqrt(root);  /* ε^{2^{−k}} */
        frac *= 2.0;
        if (frac >= 1.0) {
            value *= root;
            frac -= 1.0;
        }
    }
    return value;
}

/// 2 的幂表（外推系数 2^j，j ≤ 12）
constexpr double kPow2[kMaxLevels + 1] = {1.0,   2.0,   4.0,   8.0,   16.0,  32.0,
                                          64.0,  128.0, 256.0, 512.0, 1024.0, 2048.0, 4096.0};

} /* namespace */

XmStatus RichardsonDeriv(const XmDiffOptions* opt, XmNumericEval f, void* ud, const double* x,
                          int64_t n, double* deriv, double* errAbs, double* errEst, XmCert* cert)
{
    if ((opt == nullptr) || (f == nullptr) || (x == nullptr) || (deriv == nullptr) ||
        (errAbs == nullptr) || (errEst == nullptr) || (cert == nullptr) || (n < 1)) {
        return XM_BAD_PARAM;
    }
    int64_t levels = (opt->levels > 0) ? opt->levels : kDefaultLevels;
    if (levels > kMaxLevels) {
        levels = kMaxLevels;
    }
    const int64_t nk = levels + 1;
    /* D-45 ①「有界分配」：本后端有两块 **n·nk** 元的工作区（取样点与函数值）
     * ⇒ 上界先判红 ⇒ 分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上（25 篇 §3）。
     * 判据用除法形式（而不是 `n * nk`）以免整数溢出（22 篇 §4）。 */
    if (n > (XM_NUMERIC_MAX_WORK_ELEMS / nk)) {
        return XM_BAD_PARAM;
    }

    /* 每个求导点的步长：调用方给定则用绝对值，否则按 |x| 尺度自适应。
     * 默认步长取 ε^{1/(L+2)}：L 级外推的截断 ~ h^{L+1}、舍入 ~ ε/h ⇒
     * 平衡点 h^{L+2} = ε ⇒ 两者同阶（这是「默认步长」的唯一依据）。 */
    const double stepCoeff = EpsRoot(levels + 2);
    std::vector<double> h(static_cast<size_t>(n), 0.0);
    for (int64_t i = 0; i < n; ++i) {
        if (opt->h > 0.0) {
            h[static_cast<size_t>(i)] = opt->h;
        } else {
            const double scale = std::fmax(1.0, std::fabs(x[i]));
            h[static_cast<size_t>(i)] = stepCoeff * scale;
        }
    }

    /* 一次批量求值：所有点的所有层差商取样点 */
    std::vector<double> pts(static_cast<size_t>(n * nk), 0.0);
    for (int64_t k = 0; k < nk; ++k) {
        for (int64_t i = 0; i < n; ++i) {
            /* h_k = h / 2^k：用折半实现（2 的幂是精确的二进制缩放） */
            double hk = h[static_cast<size_t>(i)];
            for (int64_t j = 0; j < k; ++j) {
                hk *= 0.5;
            }
            pts[static_cast<size_t>((k * n) + i)] = x[i] + hk;
        }
    }
    std::vector<double> fvals(static_cast<size_t>(n * nk), 0.0);
    XmStatus st = f(pts.data(), n * nk, fvals.data(), ud);
    if (st != XM_OK) {
        return st;
    }
    std::vector<double> f0(static_cast<size_t>(n), 0.0);
    st = f(x, n, f0.data(), ud);
    if (st != XM_OK) {
        return st;
    }

    /* 外推权重 V_j[m]：第 j 层对角外推值对 D_0…D_j 的权重（与平移无关，
     * 故只需一份；推导：V_j[m] = (2^j·V_{j−1}[m−1] − V_{j−1}[m])/(2^j − 1)） */
    double vprev[kMaxLevels + 1] = {0.0};
    double vcur[kMaxLevels + 1] = {0.0};
    vprev[0] = 1.0;
    for (int64_t j = 1; j <= levels; ++j) {
        for (int64_t m = 0; m <= j; ++m) {
            const double a = (m >= 1) ? vprev[m - 1] : 0.0;
            const double b = (m <= (j - 1)) ? vprev[m] : 0.0;
            vcur[m] = ((kPow2[j] * a) - b) / (kPow2[j] - 1.0);
        }
        for (int64_t m = 0; m <= j; ++m) {
            vprev[m] = vcur[m];
        }
    }
    /* vprev 此刻持有 V_levels（外推权重的分子部分）
     * ⚠ levels = 1 时**不外推**（盒式头 R4）⇒ 权重只有 D_0 一项 */
    double wgt[kMaxLevels + 1] = {0.0};
    if (levels == 1) {
        wgt[0] = 1.0;
    } else {
        for (int64_t m = 0; m <= levels; ++m) {
            wgt[m] = vprev[m];
        }
    }

    double absSum = 0.0;
    double estSum = 0.0;
    double table[kMaxLevels + 1][kMaxLevels + 1];
    /* 22 篇 §3.1（盒式头 R5）：**循环内不写调用方缓冲** —— 先写层内工作区，
     * 全部算完、确认不会再失败后才一次性提交（P2 型：中途失败 ⇒ 半成品）。 */
    std::vector<double> derivOut(static_cast<size_t>(n), 0.0);
    for (int64_t i = 0; i < n; ++i) {
        const double hi = h[static_cast<size_t>(i)];
        const double fxi = f0[static_cast<size_t>(i)];
        /* 基差商 D_k = (f(x + h_k) − f(x)) / h_k */
        double hk = hi;
        for (int64_t k = 0; k < nk; ++k) {
            table[k][0] = (fvals[static_cast<size_t>((k * n) + i)] - fxi) / hk;
            hk *= 0.5;
        }
        /* 外推表：T[k][j] = (2^j·T[k][j−1] − T[k−1][j−1]) / (2^j − 1) */
        for (int64_t j = 1; j <= levels; ++j) {
            for (int64_t k = j; k <= levels; ++k) {
                table[k][j] = ((kPow2[j] * table[k][j - 1]) - table[k - 1][j - 1]) /
                              (kPow2[j] - 1.0);
            }
        }
        const double value = (levels == 1) ? table[0][0] : table[levels][levels];
        if (!Xm_IsFinite(value)) {
            /* 失败点：此时 `deriv` 一个元素都没写（工作区里有半成品，但工作区不是
             * 调用方的出参）⇒ 调用方的 `deriv` 保持调用方原值（22 篇 §3.1）。 */
            return XM_NUMERIC;
        }
        derivOut[static_cast<size_t>(i)] = value;
        /* 舍入界：外推权重的绝对值和 × 各差商的差分舍入界（盒式头 R2） */
        double round = 0.0;
        double hk2 = hi;
        for (int64_t m = 0; m <= levels; ++m) {
            const double fk = fvals[static_cast<size_t>((m * n) + i)];
            const double dBound = (std::fabs(fk) + std::fabs(fxi)) / hk2;
            round += std::fabs(wgt[m]) * dBound;
            hk2 *= 0.5;
        }
        absSum += GammaK(4) * round;
        /* 截断估计：未外推时用两个步长的一阶差商之差；外推时用相邻两层对角值之差 */
        if (levels == 1) {
            estSum += std::fabs(table[1][0] - table[0][0]);
        } else {
            estSum += std::fabs(table[levels][levels] - table[levels - 1][levels - 1]);
        }
    }

    /* 真上界：只有未外推的差商能用 Taylor 余项定理（盒式头 R3） */
    if ((levels == 1) && (opt->fddBound > 0.0)) {
        for (int64_t i = 0; i < n; ++i) {
            absSum += (h[static_cast<size_t>(i)] * opt->fddBound) / 2.0;
        }
        *cert = XM_CERT_BOUNDED;
    } else {
        *cert = XM_CERT_UNVERIFIED;
    }
    /* ── 提交点：此处之后没有任何可失败的调用 ⇒ 一次性写入调用方出参 ── */
    for (int64_t i = 0; i < n; ++i) {
        deriv[i] = derivOut[static_cast<size_t>(i)];
    }
    *errAbs = absSum;
    *errEst = estSum;
    return XM_OK;
}

} /* namespace numeric */
} /* namespace xm */
