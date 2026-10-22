/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestOptimLineSearch.cpp
 *  模块:   tests/Unit/Optim（L5 优化） / linesearch（线搜索套件）
 *  职责:   线搜索三形态的接受条件、抛物线插值、步长下界与失败语义断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本文件原先是预留骨架**（文件名与入口符号由层负责人预先冻结并登记）。
 *      本轮填入本层真实断言，骨架占位提示行已删除。
 *
 *      **接受条件必须被断言，而不是被"跑通"代替**：线搜索返回"成功"只说明它自己
 *      认为自己找到了可接受步长 ⇒ 本套件**独立复算** Armijo 条件与强 Wolfe 的曲率
 *      条件（09 篇 §6 锚点 15–16）。
 *
 *      **三形态必须行为不同**：非单调线搜索存在的理由是"目标含平台 / 非光滑 /
 *        含噪声"时单调要求永远无法满足（09 篇 §4.4）⇒ 套件用一个"平台上梯度与平台
 *        不一致"的测试函数断言单调失败而非单调成功（锚点 17）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Core/Precision.h、XMath/Core/Status.h、
 *          XMath/Optim/LineSearch.h
 *  导出:   XmTest_OptimLineSearch_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev2  填入真实断言（三形态接受条件 / 抛物线插值 / 步长下界），
 *                        删除骨架占位
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *============================================================================*/
#include <cmath>
#include <cstdint>
#include <cstring>

#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include "XMath/Optim/LineSearch.h"

extern "C" int XmTest_OptimLineSearch_Run(void);

namespace {

/// 探测函数的形态
enum LineKind {
    kQuad = 0,    ///< φ(α) = (α−1)²
    kCubic = 1,   ///< φ(α) = α³ − 3α
    kPlateau = 2, ///< 平台上梯度与平台不一致（"目标含平台"的典型症状）
    kFlat = 3     ///< 恒定目标 + 声称下降的导数（Armijo 永不满足）
};

struct LineCtx {
    LineKind kind = kQuad;
    int64_t calls = 0;
    XmStatus failWith = XM_OK;
};

XmStatus LineEval(double alpha, double* phi, double* dphi, void* userData)
{
    LineCtx* c = static_cast<LineCtx*>(userData);
    ++c->calls;
    if (c->failWith != XM_OK) {
        return c->failWith;
    }
    switch (c->kind) {
    case kQuad:
        *phi = (alpha - 1.0) * (alpha - 1.0);
        *dphi = 2.0 * (alpha - 1.0);
        return XM_OK;
    case kCubic:
        *phi = alpha * alpha * alpha - 3.0 * alpha;
        *dphi = 3.0 * alpha * alpha - 3.0;
        return XM_OK;
    case kPlateau:
        if (alpha <= 0.5) {
            *phi = 1.0;
            *dphi = -1.0;
        } else {
            *phi = 1.0 + (alpha - 0.5) * (alpha - 0.5);
            *dphi = 2.0 * (alpha - 0.5);
        }
        return XM_OK;
    case kFlat:
    default:
        *phi = 1.0;
        *dphi = -1.0;
        return XM_OK;
    }
}

/// 填一份合法的线搜索参数
void FillOpts(XmOptimLineSearchOpts* o, XmLineSearchKind kind)
{
    std::memset(o, 0, sizeof(*o));
    o->structSize = sizeof(XmOptimLineSearchOpts);
    o->kind = static_cast<uint8_t>(kind);
    o->maxIterations = 100;
    o->c1 = 1e-1;
    o->c2 = 9e-1;
    o->alphaInit = 1.0;
    o->alphaMin = 1e-8;
    o->alphaMax = 10.0;
    o->historyWindow = 0;
    o->phiHistory = nullptr;
    o->phiHistoryCount = 0;
}

} /* namespace */

extern "C" int XmTest_OptimLineSearch_Run(void)
{
    xmt::Case c;

    // ── Armijo 单调：接受条件必须被独立复算 ────────────────────────────────
    {
        LineCtx ctx;
        ctx.kind = kQuad;
        XmOptimLineSearchOpts opts = {};
        FillOpts(&opts, XM_LS_ARMIJO);
        /* 初始步长取 3.0（**不是** 1.0）：Armijo 首次试探就满足时线搜索立即返回，
         * 抛物线插值根本不会被触发 ⇒ 用一个"必须回退"的初始步长，插值才是主路径。
         * 二次目标上抛物线候选 = 1.0，而二分兜底会给 1.5 ⇒ 二者可区分。 */
        opts.alphaInit = 3.0;
        XmOptimLineSearchResult res = {};
        res.structSize = sizeof(XmOptimLineSearchResult);
        XmErrBound err = {};
        c.Status(XmOptim_LineSearch(&opts, LineEval, &ctx, &res, &err), XM_OK,
                 "线搜索：二次目标上 Armijo 成功");
        const double phi0 = 1.0;
        const double dphi0 = -2.0;
        c.Check(res.converged == 1u, "线搜索：结果标记为已收敛");
        c.Check(res.alpha > 0.0, "线搜索：返回的步长为正");
        c.Check(res.phi <= phi0 + opts.c1 * res.alpha * dphi0 + 1e-15,
                "线搜索：返回步长满足 Armijo 条件 φ(α) ≤ φ(0) + c1·α·φ'(0)");
        c.Near("线搜索：抛物线插值把二次目标直接送到极小点", res.alpha, 1.0, 1e-12,
               "二次模型的极小点解析解为 α = 1；抛物线插值对二次函数是精确的（二分兜底会给 1.5）");
        c.Check(res.evaluations >= 1, "线搜索：求值次数被计数");
        c.Check(ctx.calls == static_cast<int64_t>(res.evaluations),
                "线搜索：求值次数与回调实际调用数一致");
        c.Check(Xm_IsInf(err.abs) && Xm_IsInf(err.rel), "线搜索：误差界恒为 +inf（双重未知）");
    }

    // ── 强 Wolfe：曲率条件必须被独立复算 ───────────────────────────────────
    {
        LineCtx ctx;
        ctx.kind = kCubic;
        XmOptimLineSearchOpts opts = {};
        FillOpts(&opts, XM_LS_STRONG_WOLFE);
        opts.alphaInit = 0.1;
        XmOptimLineSearchResult res = {};
        res.structSize = sizeof(XmOptimLineSearchResult);
        XmErrBound err = {};
        c.Status(XmOptim_LineSearch(&opts, LineEval, &ctx, &res, &err), XM_OK,
                 "线搜索：三次目标上强 Wolfe 成功");
        const double phi0 = 0.0;
        const double dphi0 = -3.0;
        c.Check(res.phi <= phi0 + opts.c1 * res.alpha * dphi0 + 1e-15,
                "线搜索：强 Wolfe 的步长同时满足 Armijo 条件");
        c.Check(std::fabs(res.dphi) <= opts.c2 * std::fabs(dphi0) + 1e-15,
                "线搜索：强 Wolfe 的步长满足曲率条件 |φ'(α)| ≤ c2·|φ'(0)|");
    }

    // ── 三形态行为不同：单调失败 ≠ 非单调成功 ──────────────────────────────
    {
        LineCtx ctxMono;
        ctxMono.kind = kPlateau;
        XmOptimLineSearchOpts optsMono = {};
        FillOpts(&optsMono, XM_LS_ARMIJO);
        optsMono.alphaInit = 0.4;
        XmOptimLineSearchResult resMono = {};
        resMono.structSize = sizeof(XmOptimLineSearchResult);
        XmErrBound err = {};
        const XmStatus stMono = XmOptim_LineSearch(&optsMono, LineEval, &ctxMono, &resMono, &err);
        c.Status(stMono, XM_CONVERGENCE, "线搜索：平台上单调 Armijo 失败");

        LineCtx ctxNon;
        ctxNon.kind = kPlateau;
        XmOptimLineSearchOpts optsNon = {};
        FillOpts(&optsNon, XM_LS_NONMONOTONE);
        optsNon.alphaInit = 0.4;
        optsNon.historyWindow = 2;
        const double history[1] = {2.0};
        optsNon.phiHistory = history;
        optsNon.phiHistoryCount = 1;
        XmOptimLineSearchResult resNon = {};
        resNon.structSize = sizeof(XmOptimLineSearchResult);
        const XmStatus stNon = XmOptim_LineSearch(&optsNon, LineEval, &ctxNon, &resNon, &err);
        c.Status(stNon, XM_OK, "线搜索：平台上非单调 Armijo 成功");
        c.Check(ctxMono.calls != ctxNon.calls, "线搜索：两种形态的探测次数不同（行为确实不同）");
        c.Check(resNon.alpha > 0.0, "线搜索：非单调形态返回正步长");
    }

    // ── 触步长下界 ⇒ 线搜索失败，且**不得**无限细分 ────────────────────────
    {
        LineCtx ctx;
        ctx.kind = kFlat;
        XmOptimLineSearchOpts opts = {};
        FillOpts(&opts, XM_LS_ARMIJO);
        opts.alphaInit = 1.0;
        opts.maxIterations = 200;
        XmOptimLineSearchResult res = {};
        res.structSize = sizeof(XmOptimLineSearchResult);
        XmErrBound err = {};
        c.Status(XmOptim_LineSearch(&opts, LineEval, &ctx, &res, &err), XM_CONVERGENCE,
                 "线搜索：Armijo 永不满足时判线搜索失败");
        c.Check(ctx.calls <= opts.maxIterations, "线搜索：探测次数有界（不无限细分）");
        c.Check(ctx.calls > 0, "线搜索：失败前确实做过探测");
        c.Check(res.converged == 0u, "线搜索：失败时结果未被写成成功");
    }

    // ── 参数校验 ───────────────────────────────────────────────────────────
    {
        LineCtx ctx;
        XmOptimLineSearchOpts opts = {};
        FillOpts(&opts, XM_LS_ARMIJO);
        XmOptimLineSearchResult res = {};
        res.structSize = sizeof(XmOptimLineSearchResult);
        XmErrBound err = {};

        opts.structSize = static_cast<uint32_t>(sizeof(XmOptimLineSearchOpts) - 1u);
        c.Status(XmOptim_LineSearch(&opts, LineEval, &ctx, &res, &err), XM_BAD_PARAM,
                 "线搜索：structSize 过小判坏参数");
        opts = {};
        FillOpts(&opts, XM_LS_ARMIJO);

        opts.reserved[0] = 1u;
        c.Status(XmOptim_LineSearch(&opts, LineEval, &ctx, &res, &err), XM_BAD_PARAM,
                 "线搜索：预留区非 0 判坏参数");
        opts = {};
        FillOpts(&opts, XM_LS_ARMIJO);

        opts.c1 = 0.0;
        c.Status(XmOptim_LineSearch(&opts, LineEval, &ctx, &res, &err), XM_BAD_PARAM,
                 "线搜索：非正的 Armijo 参数判坏参数");
        opts = {};
        FillOpts(&opts, XM_LS_ARMIJO);

        opts.c2 = 0.05;
        c.Status(XmOptim_LineSearch(&opts, LineEval, &ctx, &res, &err), XM_BAD_PARAM,
                 "线搜索：c2 不大于 c1 判坏参数（三形态统一约束）");
        opts = {};
        FillOpts(&opts, XM_LS_ARMIJO);

        opts.alphaMin = 0.0;
        c.Status(XmOptim_LineSearch(&opts, LineEval, &ctx, &res, &err), XM_BAD_PARAM,
                 "线搜索：非正的步长下界判坏参数");
        opts = {};
        FillOpts(&opts, XM_LS_ARMIJO);

        opts.maxIterations = 0;
        c.Status(XmOptim_LineSearch(&opts, LineEval, &ctx, &res, &err), XM_BAD_PARAM,
                 "线搜索：非正的试探上限判坏参数");
        opts = {};
        FillOpts(&opts, XM_LS_ARMIJO);

        c.Status(XmOptim_LineSearch(&opts, nullptr, &ctx, &res, &err), XM_BAD_PARAM,
                 "线搜索：空探测回调判坏参数");
        c.Status(XmOptim_LineSearch(nullptr, LineEval, &ctx, &res, &err), XM_BAD_PARAM,
                 "线搜索：空参数结构判坏参数");
        c.Status(XmOptim_LineSearch(&opts, LineEval, &ctx, nullptr, &err), XM_BAD_PARAM,
                 "线搜索：空结果出参判坏参数");
    }

    // ── 方向不是下降方向 ⇒ 接受条件无意义 ⇒ 判坏参数 ──────────────────────
    {
        LineCtx ctx;
        ctx.kind = kFlat;
        ctx.failWith = XM_OK;
        XmOptimLineSearchOpts opts = {};
        FillOpts(&opts, XM_LS_ARMIJO);
        XmOptimLineSearchResult res = {};
        res.structSize = sizeof(XmOptimLineSearchResult);
        XmErrBound err = {};
        /* kFlat 的 φ'(0) = −1 是下降方向；把 c1 设为非正已被上面覆盖，
         * 这里改用"探测回调报告 φ'(0) ≥ 0"的形态：kQuad 在 α=0 时 φ'(0) = −2，
         * 故直接构造一个上升方向的上下文。 */
        LineCtx up;
        up.kind = kFlat;
        struct UpCtx {
            static XmStatus Eval(double alpha, double* phi, double* dphi, void* userData)
            {
                LineCtx* c = static_cast<LineCtx*>(userData);
                ++c->calls;
                *phi = 1.0 + alpha;
                *dphi = 1.0;
                return XM_OK;
            }
        };
        c.Status(XmOptim_LineSearch(&opts, &UpCtx::Eval, &up, &res, &err), XM_BAD_PARAM,
                 "线搜索：非下降方向判坏参数");
    }

    // ── 探测回调的错误原样传播 ─────────────────────────────────────────────
    {
        LineCtx ctx;
        ctx.kind = kQuad;
        ctx.failWith = XM_DOMAIN;
        XmOptimLineSearchOpts opts = {};
        FillOpts(&opts, XM_LS_ARMIJO);
        XmOptimLineSearchResult res = {};
        res.structSize = sizeof(XmOptimLineSearchResult);
        XmErrBound err = {};
        c.Status(XmOptim_LineSearch(&opts, LineEval, &ctx, &res, &err), XM_DOMAIN,
                 "线搜索：探测回调的定义域错误原样传播");
    }

    // ── 强 Wolfe 在"无曲率信息可用"时不会伪造成功 ─────────────────────────
    {
        LineCtx ctx;
        ctx.kind = kQuad;
        XmOptimLineSearchOpts opts = {};
        FillOpts(&opts, XM_LS_STRONG_WOLFE);
        opts.alphaInit = 0.2;
        opts.c2 = 0.11;
        XmOptimLineSearchResult res = {};
        res.structSize = sizeof(XmOptimLineSearchResult);
        XmErrBound err = {};
        const XmStatus st = XmOptim_LineSearch(&opts, LineEval, &ctx, &res, &err);
        if (st == XM_OK) {
            c.Check(std::fabs(res.dphi) <= opts.c2 * std::fabs(-2.0) + 1e-15,
                    "线搜索：极严的曲率容差下仍满足 |φ'(α)| ≤ c2·|φ'(0)|");
        } else {
            c.Status(st, XM_CONVERGENCE, "线搜索：达不到曲率容差时判失败（不伪造成功）");
        }
        c.Check(ctx.calls <= opts.maxIterations, "线搜索：强 Wolfe 的探测次数有界");
    }

    return c.Report("OptimLineSearch");
}
