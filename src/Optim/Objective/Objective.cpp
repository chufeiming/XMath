/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Objective.cpp
 *  模块:   optim（L5 优化） / objective（目标与梯度契约实现）
 *  职责:   梯度来源分派、梯度求值与梯度一致性自检的公共入口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 梯度来源的分派只有三条路，缺一不可**：解析梯度走调用方回调；数值微分
 *      走**层内自实现**的复步长；自动微分**恒返回 `XM_UNSUPPORTED`**（28 篇 D-15：
 *      L9 在 L5 之后，L5 不得依赖 L9）⇒ **绝不静默回退**到数值微分。回退会把
 *      "本层没有这个能力"伪装成"算得慢一点"，调用方便永远不会知道该换后端。
 *
 *      **R2 失败不写出参**（22 篇 §3.1）：梯度与误差界在失败路径**一律不写**，
 *      调用方读到的是自己的原值 ⇒ "失败"与"结果是 0"不会撞车。
 *      **正解是"内部工作区算完 → 最后一次性提交"**（26 篇 A-171 的 P2 / P3）：
 *      梯度先算进层内 Arena 工作区，**所有**可能失败的判定都在工作区上做 ⇒
 *      失败时工作区整体作废，调用方的出参**逐字节**保持原值。⇒ 三条失败路径
 *      （解析回调返回错误码 / 复步长中途失败 / 梯度含 NaN 或 Inf）都不得碰 `g`。
 *
 *      **R3 误差界恒为双重未知**：本层给不出梯度的误差上界（解析梯度的正确性由
 *      调用方负责；复步长的截断项需要 ‖f'''‖ 的上界，本层无从获得）⇒ 依 03 篇
 *      §3.3 填 `+inf / +inf`，**不得**用残差或估计值冒充。
 *
 *      **R4 一致性自检的三条梯度向量取自 Arena**：长度都等于问题维数 n（调用方
 *      给定，**无固定上界** ⇒ 不能靠"限死维度"让分配失败不可达）⇒ 走 28 篇
 *      D-45 ③：经 Core 的分配原语取内存、显式判失败、返回 `XM_OOM` 且不写 check。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/precision、core/status、optim/internal（层内共享基元）
 *  导出:   XmOptim_GradSourceSupported、XmOptim_Gradient、XmOptim_CheckGradient
 *  不变量: ① XM_GRAD_AUTO 恒返回 XM_UNSUPPORTED；② 失败路径不写 g / err / check
 *          （22 篇 §3.1；梯度在层内工作区算完才一次性提交）；
 *          ③ 成功时 err 恒为 +inf / +inf
 *  线程:   immutable（纯函数；回调自身的线程安全由调用方负责）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev3  **XmOptim_Gradient 改走"内部工作区算完 → 最后一次性提交"**
 *                        （22 篇 §3.1 通则；26 篇 A-171 的 **P2** 循环内逐分量写 +
 *                        **P3** 把调用方缓冲交给下层写）：梯度先算进层内 Arena 工作区
 *                        `gWork`，NaN/Inf 判定也在工作区上做，最后才复制到调用方的
 *                        `g` ⇒ 三条失败路径（解析回调返回错误码 / 复步长中途失败 /
 *                        梯度含 NaN）**一律不写调用方的 `g`**（此前三者都会改写它 ⇒
 *                        调用方读到半成品，与"读到自己没写过的旧值"不可区分）。
 *                        公共面同步补 `@retval XM_OOM` 与工作区 `@note`
 *                        （**签名未变 ⇒ ABI 零漂移**）。
 *      2026-10-23  rev2  一致性自检的三条梯度向量改走 Core 的作用域 Arena
 *                        （分配失败 ⇒ XM_OOM，绝不终止进程）
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第一批 —— 目标与梯度契约实现）
 *============================================================================*/
#include "XMath/Optim/Objective.h"

#include "Optim/Internal/XmI_Optim.h"

#include <cmath>
#include <limits>

extern "C" XmStatus XmOptim_GradSourceSupported(XmGradSource src, const XmOptimObjective* obj)
{
    switch (src) {
    case XM_GRAD_ANALYTIC:
        if ((obj == nullptr) || (obj->gradient == nullptr)) {
            return XM_BAD_PARAM;
        }
        return XM_OK;
    case XM_GRAD_NUMERIC:
        if (obj == nullptr) {
            return XM_BAD_PARAM;
        }
        if (obj->evaluateC == nullptr) {
            /* 复数回调缺失 ⇒ 复步长微分无从下手（09 篇 §5：XM_UNSUPPORTED） */
            return XM_UNSUPPORTED;
        }
        return XM_OK;
    case XM_GRAD_AUTO:
        /* 恒不可用：L9 在 L5 之后（28 篇 D-15）⇒ 绝不静默回退到数值微分 */
        return XM_UNSUPPORTED;
    default:
        /* 非法的枚举值（调用方违约） */
        return XM_BAD_PARAM;
    }
}

extern "C" XmStatus XmOptim_Gradient(const XmOptimObjective* obj, const double* x, int64_t n, double* g,
                                     XmErrBound* err)
{
    if ((obj == nullptr) || (x == nullptr) || (g == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::StructSizeOk(obj->structSize, sizeof(XmOptimObjective))) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::ReservedZero(obj->reserved, 7)) {
        return XM_BAD_PARAM;
    }
    if ((n <= 0) || (n != obj->n)) {
        return XM_BAD_PARAM;
    }
    /* `gradSource` 是 **uint8_t 字段**（不是枚举类型）⇒ 读取本身安全；但把它转成
     * `XmGradSource` 枚举时，若值越界则该转换是**未定义行为**（UBSan 的
     * -fsanitize=enum 会报 "value 200 is not a valid value for type 'XmGradSource'"）
     * ⇒ 先在整数域判范围，再转换。 */
    if (obj->gradSource > static_cast<uint8_t>(XM_GRAD_AUTO)) {
        return XM_BAD_PARAM; // 越界取值：调用方违约（与"非法枚举值"分支同语义）
    }
    const XmStatus supported =
        XmOptim_GradSourceSupported(static_cast<XmGradSource>(obj->gradSource), obj);
    if (supported != XM_OK) {
        return supported;
    }

    /* ★ 内部工作区算完 → 最后一次性提交（22 篇 §3.1 通则；26 篇 A-171 的 P2 + P3）：
     *   梯度先算进层内 Arena 工作区 gWork；**所有**可能失败的判定（回调返回码、
     *   NaN/Inf 检查）都在工作区上完成 ⇒ 失败时工作区作废，调用方的 g 保持原值。 */
    xm::optim::TempArena arena;
    double* gWork = nullptr;
    XmStatus st = arena.AllocDoubles(n, &gWork);
    if (!XM_SUCCEEDED(st)) {
        return st;  ///< XM_OOM：工作区分配失败（**不写 g / err**）
    }

    if (obj->gradSource == XM_GRAD_ANALYTIC) {
        /* 回调写的是**工作区** gWork，不是调用方的 g（P3 的正解）：回调失败时它
         * 可能已经写了一半 ⇒ 若直接写调用方的 g，调用方读到的是半成品，与"读到
         * 自己没写过的旧值"不可区分（22 篇 §3.1）。 */
        st = obj->gradient(x, n, gWork, obj->userData);
        if (st != XM_OK) {
            /* 回调错误**原样传播**（01 篇 §6 禁吞错）；**不写 g / err** */
            return st;
        }
    } else {
        int64_t evals = 0;
        /* 复步长逐分量写 gWork（中途失败 ⇒ 工作区半成品 ⇒ 调用方不受影响，P2） */
        st = xm::optim::ComplexStepGradient(obj, x, n, gWork, &evals);
        if (st != XM_OK) {
            return st;
        }
    }

    if (!xm::optim::AllFinite(gWork, n)) {
        /* 运算中产生 NaN / Inf ⇒ 数值失效（03 篇 §5.1）；**不写 g / err** */
        return XM_NUMERIC;
    }

    /* ── 最后一次性提交：所有失败点都在上面 ⇒ 此后不会再失败 ─────────────── */
    for (int64_t i = 0; i < n; ++i) {
        g[i] = gWork[i];
    }

    /* 误差界：双重未知（03 篇 §3.3 的"误差界未知"出口） */
    err->abs = std::numeric_limits<double>::infinity();
    err->rel = std::numeric_limits<double>::infinity();
    return XM_OK;
}

extern "C" XmStatus XmOptim_CheckGradient(const XmOptimObjective* obj, const double* x, int64_t n,
                                           double tol, XmOptimGradientCheck* check)
{
    if ((obj == nullptr) || (x == nullptr) || (check == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::StructSizeOk(obj->structSize, sizeof(XmOptimObjective))) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::ReservedZero(obj->reserved, 7)) {
        return XM_BAD_PARAM;
    }
    if ((n <= 0) || (n != obj->n)) {
        return XM_BAD_PARAM;
    }
    if (!(tol > 0.0)) {
        return XM_BAD_PARAM;
    }
    if (obj->gradSource != XM_GRAD_ANALYTIC) {
        /* 含 XM_GRAD_AUTO（恒不可用）与 XM_GRAD_NUMERIC（无解析梯度可比） */
        return XM_UNSUPPORTED;
    }
    if ((obj->gradient == nullptr) || (obj->evaluateC == nullptr)) {
        return XM_BAD_PARAM;
    }

    /* 三条梯度向量取自 Arena：分配失败 ⇒ XM_OOM（**不写 check**，22 篇 §3.1） */
    xm::optim::TempArena arena;
    double* gRef = nullptr;
    double* gAna = nullptr;
    XmStatus st = arena.AllocDoubles(n, &gRef);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = arena.AllocDoubles(n, &gAna);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int64_t evals = 0;

    /* ① 参考梯度：复步长（截断 O(h²)，无相消） */
    st = xm::optim::ComplexStepGradient(obj, x, n, gRef, &evals);
    if (st != XM_OK) {
        return st;
    }

    /* ② 解析梯度（调用方提供） */
    st = obj->gradient(x, n, gAna, obj->userData);
    if (st != XM_OK) {
        return st;
    }
    ++evals;

    /* ③ 非解析性探测：复步长与中心差分不一致 ⇒ 目标函数在该点不可解析
     *    （abs / max / min / 比较 / 分支的典型症状）⇒ 显式拒绝，不给错误导数。 */
    if (obj->evaluate != nullptr) {
        double* gFd = nullptr;
        st = arena.AllocDoubles(n, &gFd);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        double valueScale = 0.0;
        st = xm::optim::CentralDiffGradient(obj, x, n, gFd, &evals, &valueScale);
        if (st != XM_OK) {
            return st;
        }
        /* 中心差分自身的舍入噪声 ≈ eps·|f|/h，**与梯度大小无关** ⇒ 判据必须带上
         * 这条噪声地板；否则在**驻点**（梯度 ≈ 0）处，纯噪声会被误判成"目标函数
         * 不可解析"（实测：f(x) = x² − 3x 在 x = 1.5 处被误拒为 XM_UNSUPPORTED）。 */
        const double noise = xm::optim::kFdNoiseFactor * std::numeric_limits<double>::epsilon() *
                             valueScale / xm::optim::kCentralDiffH;
        for (int64_t j = 0; j < n; ++j) {
            const double scale =
                std::fmax(std::fabs(gRef[static_cast<size_t>(j)]), std::fabs(gFd[static_cast<size_t>(j)]));
            const double diff = std::fabs(gRef[static_cast<size_t>(j)] - gFd[static_cast<size_t>(j)]);
            if (diff > (xm::optim::kNonAnalyticTol * scale + noise)) {
                return XM_UNSUPPORTED;
            }
        }
    }

    const double refNorm = xm::optim::InfNorm(gRef, n);
    const double anaNorm = xm::optim::InfNorm(gAna, n);
    double maxDiff = 0.0;
    for (int64_t j = 0; j < n; ++j) {
        const double d =
            std::fabs(gAna[static_cast<size_t>(j)] - gRef[static_cast<size_t>(j)]);
        if (d > maxDiff) {
            maxDiff = d;
        }
    }
    const double relDiff = maxDiff / std::fmax(1.0, refNorm);
    if (relDiff > tol) {
        /* 梯度与函数不一致是**调用方的 bug**，不是求解失败（09 篇 §4.2） */
        return XM_BAD_PARAM;
    }

    check->structSize = sizeof(XmOptimGradientCheck);
    check->relDiff = relDiff;
    check->gradInfNorm = anaNorm;
    check->refInfNorm = refNorm;
    check->evaluations = evals;
    for (int64_t i = 0; i < 7; ++i) {
        check->reserved[i] = 0u;
    }
    return XM_OK;
}
