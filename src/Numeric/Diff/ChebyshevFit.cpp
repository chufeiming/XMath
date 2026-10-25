/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ChebyshevFit.cpp
 *  模块:   numeric（L6 数值方法） / diff（Chebyshev 拟合求导）
 *  职责:   Chebyshev 谱逼近拟合求导：一次拟合、多点求导
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 一次拟合服务全部求导点**：Chebyshev 谱逼近的成本在拟合（O(N) 次
 *      求值）而不在求导（Clenshaw，O(N) 次乘加）⇒ 所有求导点共享一个拟合区间
 *      ⇒ 代价与点数无关。代价是**点跨度大时单点精度下降** ⇒ 头注释写明
 *      「跨度大时应分组调用」。
 *
 *      **R2 拟合区间必须把求导点包在内部**：谱逼近的导数由多项式解析给出，
 *      若求导点恰在拟合区间端点，导数是单边导数（精度掉一个量级）⇒ 区间
 *      两侧各留 10% 余量。
 *
 *      **R3 逼近误差只给估计**：Chebyshev 系数按幂次衰减，最高位系数的大小是
 *      经典的逼近误差**指示**（indicator），但不是上界 ⇒ `cert` 恒为
 *      UNVERIFIED，误差量级走 `errEstimateAbs`。
 *
 *      **R4 失败路径不写调用方出参（22 篇 §3.1；P2 型整改）**：谱求导在循环里
 *      逐点推进，一旦某点的导数非有限就返回 `XM_NUMERIC` ⇒ 若在循环里就写调用方
 *      的 `deriv`，失败时调用方读到的是**半成品**（前若干点是新值、其余是旧值）⇒
 *      调用方分不清「读到半成品」与「读到旧值」⇒ 故循环里写**层内工作区**，
 *      **全部算完、确认不会再失败后一次性提交**到 `deriv`。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/differentiate、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::ChebyshevFitDeriv
 *  不变量: 成功时 deriv 逐点有限；errAbs >= 0；errEst >= 0
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O605：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：加拟合节点数上界判红（分配量
 *                      有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上，25 篇 §3）
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_NODES（唯一公共定义点 numeric/chebyshev）⇒ 只留
 *                      一份数字；并按裁定二订正「分配失败不可达」措辞（① **不承诺**
 *                      字面返回 XM_OOM）
 *      2026-10-25  rev4  W-N6a（22 篇 §3.1 P2 型整改）：导数值先写层内工作区、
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

/// 默认拟合节点数
constexpr int64_t kDefaultNodes = 32;

/// 拟合区间的余量比例（两侧各留 10%，见盒式头 R2）
constexpr double kPadRatio = 0.1;

} /* namespace */

XmStatus ChebyshevFitDeriv(const XmDiffOptions* opt, XmNumericEval f, void* ud, const double* x,
                           int64_t n, double* deriv, double* errAbs, double* errEst, XmCert* cert)
{
    if ((opt == nullptr) || (f == nullptr) || (x == nullptr) || (deriv == nullptr) ||
        (errAbs == nullptr) || (errEst == nullptr) || (cert == nullptr) || (n < 1)) {
        return XM_BAD_PARAM;
    }
    int64_t nodes = (opt->chebNodes > 0) ? opt->chebNodes : kDefaultNodes;
    if (nodes < 4) {
        nodes = 4;
    }
    /* D-45 ①「有界分配」：拟合节点数决定五块 O(nodes) 工作区与一次 O(nodes²)
     * 的节点生成 ⇒ 上界先判红 ⇒ 分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上（25 篇 §3）。 */
    if (nodes > XM_NUMERIC_MAX_NODES) {
        return XM_BAD_PARAM;
    }

    /* 拟合区间：包住全部求导点并在两侧留余量 */
    double xmin = x[0];
    double xmax = x[0];
    for (int64_t i = 1; i < n; ++i) {
        if (x[i] < xmin) {
            xmin = x[i];
        }
        if (x[i] > xmax) {
            xmax = x[i];
        }
    }
    double span = xmax - xmin;
    double pad = kPadRatio * span;
    if (!(pad > 0.0)) {
        pad = std::fmax(1.0, std::fabs(xmin));
    }
    const double lo = xmin - pad;
    const double hi = xmax + pad;
    const double half = 0.5 * (hi - lo);
    const double chain = 1.0 / half;  /* dt/dx = 2/(hi−lo) */

    /* Chebyshev–Lobatto 节点（升序）⇒ 映射到拟合区间 ⇒ 反转为降序（DCT 需要） */
    std::vector<double> nodeAsc(static_cast<size_t>(nodes), 0.0);
    if (!ChebyshevNodesLobatto(nodes, nodeAsc.data())) {
        return XM_NUMERIC;
    }
    std::vector<double> nodeDesc(static_cast<size_t>(nodes), 0.0);
    std::vector<double> xpts(static_cast<size_t>(nodes), 0.0);
    for (int64_t k = 0; k < nodes; ++k) {
        const double t = nodeAsc[static_cast<size_t>(nodes - 1 - k)];
        nodeDesc[static_cast<size_t>(k)] = t;
        xpts[static_cast<size_t>(k)] = (half * t) + ((hi + lo) * 0.5);
    }
    std::vector<double> fvals(static_cast<size_t>(nodes), 0.0);
    XmStatus st = f(xpts.data(), nodes, fvals.data(), ud);
    if (st != XM_OK) {
        return st;
    }

    /* 谱系数（插值意义下的 DCT-I 变换）与其一阶导系数 */
    std::vector<double> coef(static_cast<size_t>(nodes), 0.0);
    ChebyshevTransform(nodes, nodeDesc.data(), fvals.data(), coef.data());
    std::vector<double> dcoef(static_cast<size_t>(nodes), 0.0);
    ChebyshevDerivativeCoeffs(nodes, coef.data(), 1, dcoef.data());

    double coefAbs = 0.0;
    double dcoefAbs = 0.0;
    for (int64_t j = 0; j < nodes; ++j) {
        coefAbs += std::fabs(coef[static_cast<size_t>(j)]);
        dcoefAbs += std::fabs(dcoef[static_cast<size_t>(j)]);
    }
    const double tailValue = std::fabs(coef[static_cast<size_t>(nodes - 1)]);
    const double tailDeriv = std::fabs(dcoef[static_cast<size_t>(nodes - 1)]);

    /* 源函数值的绝对值和：谱微分的舍入上界要用**它**（不是系数和）。
     * @note 变换把 nodes 个 O(‖f‖) 量级的项求和 ⇒ 每个输出系数的**绝对**
     *       误差地板是 O(nodes·u·Σ|f|)，与该系数自身的大小无关（对 sin 这类
     *       光滑函数，高阶系数本身已接近 0 ⇒ 其误差完全由地板决定）。 */
    double srcAbs = 0.0;
    for (int64_t k = 0; k < nodes; ++k) {
        srcAbs += std::fabs(fvals[static_cast<size_t>(k)]);
    }
    /* R4 谱微分算子的条件数：导数系数由 2j·a_j 组合而来 ⇒ 系数里的舍入被
     *   放大 ~O(nodes²) 倍（Chebyshev 微分算子的经典条件数）⇒ E1 上界必须
     *   乘上这个因子，否则自报上界**低于**真实误差。
     * @note 实测（MPFR 256 位参照，sin、拟合区间 [−0.96, 0.96]）：真实绝对误差
     *   随节点数 16→32→64→128→256 为 1.3e-14 / 2.0e-13 / 2.3e-13 / 1.9e-12 /
     *   2.5e-11，而未乘条件数因子的上界恒为 6.4e-15 ⇒ **低 30 倍以上** ⇒
     *   属契约违反（`err` 承诺是上界）。乘上 nodes² 后上界覆盖真实误差
     *   40–170 倍（保守但有效）。 */
    const double diffCond = static_cast<double>(nodes) * static_cast<double>(nodes);

    double absSum = 0.0;
    double estSum = 0.0;
    /* 22 篇 §3.1（盒式头 R4）：**循环内不写调用方缓冲** —— 先写层内工作区，
     * 全部算完、确认不会再失败后才一次性提交（P2 型：中途失败 ⇒ 半成品）。 */
    std::vector<double> derivOut(static_cast<size_t>(n), 0.0);
    for (int64_t i = 0; i < n; ++i) {
        const double t = ((x[i] - lo) / (hi - lo)) * 2.0 - 1.0;
        double d = 0.0;
        ClenshawEval(nodes, dcoef.data(), t, &d);
        d *= chain;  /* 链式因子：d/dx = (2/(hi−lo))·d/dt */
        if (!Xm_IsFinite(d)) {
            /* 失败点：此时 `deriv` 一个元素都没写 ⇒ 调用方的 `deriv` 保持调用方
             * 原值（22 篇 §3.1）。 */
            return XM_NUMERIC;
        }
        derivOut[static_cast<size_t>(i)] = d;
        absSum += (GammaK(4) * coefAbs) + (GammaK(8) * dcoefAbs * chain) +
                  (GammaK(4) * diffCond * srcAbs * chain);
        estSum += tailValue + (tailDeriv * chain);
    }
    /* ── 提交点：此处之后没有任何可失败的调用 ⇒ 一次性写入调用方出参 ── */
    for (int64_t i = 0; i < n; ++i) {
        deriv[i] = derivOut[static_cast<size_t>(i)];
    }
    *errAbs = absSum;
    *errEst = estSum;
    *cert = XM_CERT_UNVERIFIED;
    return XM_OK;
}

} /* namespace numeric */
} /* namespace xm */
