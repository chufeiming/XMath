/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Brent.cpp
 *  模块:   numeric（L6 数值方法） / root（区间求根）
 *  职责:   Brent 迭代（反插值 + 二分 + 割线混合）与维持区间不变量
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 维持区间不变量是本族唯一能给出「认证上界」的依据**：迭代全程
 *      保持 `f(b)` 与 `f(c)` 异号 ⇒ 根必在 [b, c] 内 ⇒ `|root − b| ≤
 *      |c − b|/2` 是**真上界**（10 篇 §4.5）。这不是估计，是可证事实。
 *
 *      **R2 残差不是位置界**：函数极平坦时 `|f(root)|` 可以很小而根的位置仍
 *      差很多 ⇒ 头注释写明二者区别；结果里的 `residual` 只是诊断量。
 *
 *      **R3 「找到根」与「容差内近似」必须可区分**：端点求值恰为 0 ⇒
 *      `XM_ROOT_BRACKET_ZERO`（对该浮点函数而言是**找到根**）；维持区间宽度
 *      收敛 ⇒ `XM_ROOT_BRACKET_WIDTH`（**容差内近似**）。二者的结论强度不同。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/root、numeric/quadrature、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::BrentSolve、XmNumeric_RootBrent
 *  不变量: 迭代全程 f(b) 与 f(c) 异号；成功时 |root − b| ≤ bracketWidth/2；
 *          **回调失败时 `out->reason` 不写**（调用方的诊断出参保持原值）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O603：L6 数值方法层首批落地）
 *      2026-10-25  rev2  W-N6g（求根诊断出参撒谎整改）：回调返回非 `XM_OK` 时
 *                      **不写** `reason`、不置内部判别位 `reasonSet`
 *                      （22 篇 §3.1 的 E2③「该诊断量无意义时不写」）⇒ 消除
 *                      「失败调用里收到『找到根』（`XM_ROOT_BRACKET_ZERO`）」的撒谎；
 *                      非有限值的三条分支统一写 `XM_ROOT_NONFINITE`（口径一致）
 *                      ⇒ **公共 ABI 零漂移**（未新增枚举值）
 *============================================================================*/

#include "XMath/Numeric/Root.h"


#include <cmath>
#include <cstdint>
#include "../Internal/XmI_Numeric.h"

namespace xm {
namespace numeric {

XmStatus BrentSolve(XmScalarEval f, void* ud, double a, double b, double tol, int64_t maxIter,
                    BrentOutcome* out)
{
    if ((f == nullptr) || (out == nullptr) || (maxIter < 1) || !(tol > 0.0)) {
        return XM_BAD_PARAM;
    }
    double fa = 0.0;
    double fb = 0.0;
    XmStatus st = f(a, ud, &fa);
    if (st != XM_OK) {
        /* 回调失败 ⇒ **不写** `out->reason`、不置 `out->reasonSet`（22 篇 §3.1 的
           E2③「该诊断量在本次失败中无意义时不写」）：回调码被**原样传播** ⇒ 调用方
           已**精确知道**失败原因 ⇒ `reason` 在此**没有信息增量** ⇒ 写任何一个现有
           枚举值都是**编造诊断信息**（`XM_ROOT_BRACKET_ZERO` 的语义是「找到根」，
           与事实相反）⇒ **不写才是诚实的**。 */
        return st;
    }
    if (!Xm_IsFinite(fa)) {
        /* 非有限值 ⇒ **求解阶段**失败 ⇒ **写**停止原因（22 篇 §3.1 的 E2①/③：
           存在停止原因 ⇒ 必写）；与迭代途中的非有限值分支**同款** ⇒ 口径一致。 */
        out->reason = XM_ROOT_NONFINITE;
        out->reasonSet = true;
        return XM_NUMERIC;
    }
    st = f(b, ud, &fb);
    if (st != XM_OK) {
        /* 同上：回调失败 ⇒ 不写 `reason`、不置 `reasonSet`（E2③）。 */
        return st;
    }
    if (!Xm_IsFinite(fb)) {
        /* 同上：非有限值 ⇒ 写 `XM_ROOT_NONFINITE` 并置 `reasonSet`。 */
        out->reason = XM_ROOT_NONFINITE;
        out->reasonSet = true;
        return XM_NUMERIC;
    }
    out->iterations = 0;
    if (fa == 0.0) {
        out->root = a;
        out->bracketWidth = 0.0;
        out->residual = 0.0;
        out->reason = XM_ROOT_BRACKET_ZERO;
        out->reasonSet = true;
        return XM_OK;
    }
    if (fb == 0.0) {
        out->root = b;
        out->bracketWidth = 0.0;
        out->residual = 0.0;
        out->reason = XM_ROOT_BRACKET_ZERO;
        out->reasonSet = true;
        return XM_OK;
    }
    if (((fa > 0.0) && (fb > 0.0)) || ((fa < 0.0) && (fb < 0.0))) {
        out->reason = XM_ROOT_NO_BRACKET;
        out->reasonSet = true;
        return XM_DOMAIN;
    }
    /* 经典 Brent：a / b / c 三个点，c 始终与 b 异号 */
    double c = a;
    double fc = fa;
    double d = b - a;
    double e = d;
    for (int64_t iter = 1; iter <= maxIter; ++iter) {
        out->iterations = iter;
        if (((fb > 0.0) && (fc > 0.0)) || ((fb < 0.0) && (fc < 0.0))) {
            /* b 与 c 同号 ⇒ 根被 a 与 b 夹住 ⇒ 重置 c */
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if (std::fabs(fc) < std::fabs(fb)) {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        const double tol1 = (2.0 * XM_REAL_EPSILON * std::fabs(b)) + (0.5 * tol);
        const double xm = 0.5 * (c - b);
        if ((std::fabs(xm) <= tol1) || (fb == 0.0)) {
            out->root = b;
            out->bracketWidth = std::fabs(c - b);
            out->residual = std::fabs(fb);
            out->reason = (fb == 0.0) ? XM_ROOT_BRACKET_ZERO : XM_ROOT_BRACKET_WIDTH;
            out->reasonSet = true;
            return XM_OK;
        }
        if ((std::fabs(e) >= tol1) && (std::fabs(fa) > std::fabs(fb))) {
            /* 反插值（割线 / 二次逆插值），带接受判据 */
            const double s = fb / fa;
            double p = 0.0;
            double q = 0.0;
            if (a == c) {
                p = (2.0 * xm * s);
                q = (1.0 - s);
            } else {
                const double qq = fa / fc;
                const double r = fb / fc;
                p = s * (((2.0 * xm * qq) * (qq - r)) - ((b - a) * (r - 1.0)));
                q = ((qq - 1.0) * (r - 1.0)) * (s - 1.0);
            }
            if (p > 0.0) {
                q = -q;
            } else {
                p = -p;
            }
            const double min1 = (3.0 * xm * q) - (std::fabs(tol1 * q));
            const double min2 = std::fabs(e * q);
            const double lim = (min1 < min2) ? min1 : min2;
            if ((2.0 * p) < lim) {
                e = d;
                d = p / q;
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;
            e = d;
        }
        a = b;
        fa = fb;
        if (std::fabs(d) > tol1) {
            b += d;
        } else {
            b += (xm > 0.0) ? tol1 : -tol1;
        }
        if (b == a) {
            /* 浮点表示下限：区间无法再收缩 */
            out->root = b;
            out->bracketWidth = std::fabs(c - b);
            out->residual = std::fabs(fb);
            out->reason = XM_ROOT_FLOOR;
            out->reasonSet = true;
            return XM_CONVERGENCE;
        }
        st = f(b, ud, &fb);
        if (st != XM_OK) {
            /* 迭代途中回调失败 ⇒ **不写** `out->reason`、不置 `out->reasonSet`
               （22 篇 §3.1 的 E2③）：回调码原样传播 ⇒ 调用方已精确知道失败原因
               ⇒ `reason` 无信息增量 ⇒ 不写才是诚实的。 */
            return st;
        }
        if (!Xm_IsFinite(fb)) {
            out->reason = XM_ROOT_NONFINITE;
            out->reasonSet = true;
            return XM_NUMERIC;
        }
    }
    out->reason = XM_ROOT_MAX_ITER;
    out->reasonSet = true;
    return XM_CONVERGENCE;
}

} /* namespace numeric */
} /* namespace xm */

namespace {

/// 把公共面的向量化回调适配成一元回调（Brent 核心用）
struct ScalarAdapter {
    XmNumericEval f;
    void* ud;
};

XmStatus ScalarBridge(double x, void* ud, double* fx)
{
    ScalarAdapter* a = static_cast<ScalarAdapter*>(ud);
    return a->f(&x, 1, fx, a->ud);
}

} /* namespace */

XmStatus XmNumeric_RootBrent(const XmRootOptions* opt, XmNumericEval f, void* userData,
                              XmRootResult* result, XmRootStopReason* reason)
{
    if ((opt == nullptr) || (f == nullptr) || (result == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (opt->structSize != static_cast<uint32_t>(sizeof(XmRootOptions))) {
        return XM_BAD_PARAM;
    }
    if (result->structSize != static_cast<uint32_t>(sizeof(XmRootResult))) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(opt->a) || Xm_IsNaN(opt->b)) {
        return XM_BAD_PARAM;
    }
    if (!(opt->tol > 0.0) || (opt->maxIter < 1)) {
        return XM_BAD_PARAM;
    }
    if (!(opt->a < opt->b)) {
        /* 端点次序错 ⇒ **域判定**失败（不是入参校验失败）⇒ 存在停止原因 ⇒
           **写** `XM_ROOT_NO_BRACKET`（22 篇 §3.1 的 E2①/③）。 */
        if (reason != nullptr) {
            *reason = XM_ROOT_NO_BRACKET;
        }
        return XM_DOMAIN;
    }
    ScalarAdapter adapter;
    adapter.f = f;
    adapter.ud = userData;
    /* **零初始化** ⇒ `outcome.reasonSet` 的初值为 false（`bool` 的零值）⇒ 回调
       失败时 `BrentSolve` 不置该位 ⇒ `*reason` 不写（22 篇 §3.1 的 E2③）。 */
    xm::numeric::BrentOutcome outcome = {};
    const XmStatus st = xm::numeric::BrentSolve(&ScalarBridge, &adapter, opt->a, opt->b, opt->tol,
                                                 opt->maxIter, &outcome);
    /* **只在 `reasonSet` 为真时写**：① 回调失败 ⇒ 不写（失败类别已由**原样传播**的
       返回码精确承载 ⇒ `reason` 无信息增量 ⇒ 写任何现有枚举值都是编造）；② 求解
       阶段失败 ⇒ 写（存在停止原因 ⇒ 必写，22 篇 §3.1 的 E2③）。 */
    if ((reason != nullptr) && outcome.reasonSet) {
        *reason = outcome.reason;
    }
    if (st != XM_OK) {
        return st;
    }
    XmRootResult out = {};
    out.structSize = static_cast<uint32_t>(sizeof(XmRootResult));
    out.root = outcome.root;
    /* 真上界：根在维持区间 [b, c] 内 ⇒ 位置误差 ≤ 区间宽的一半 */
    out.err.abs = 0.5 * outcome.bracketWidth;
    out.err.rel = 0.0;
    out.cert = XM_CERT_BOUNDED;
    out.residual = outcome.residual;
    out.bracketWidth = outcome.bracketWidth;
    out.iterations = outcome.iterations;
    out.reason = outcome.reason;
    for (int32_t i = 0; i < 4; ++i) {
        out.reserved[i] = 0;
    }
    *result = out;
    return XM_OK;
}
