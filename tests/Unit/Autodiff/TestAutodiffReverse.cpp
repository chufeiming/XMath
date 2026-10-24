/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestAutodiffReverse.cpp
 *  模块:   tests/Unit/Autodiff（L9 自动微分） / 反向模式套件
 *  职责:   L9 反向模式（tape / tape-free）与高阶导数的梯度、Hessian 与失败语义断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本套件盯的是"反向形态与高阶"的五条可测承诺**：
 *        ① 梯度与**解析导数**一致（容差来源写明）；
 *        ② **tape 与 tape-free 逐位相同**（同一张图、同一张规则表、同一个反向扫描
 *           次序，差别只在原值是"存"还是"重算"⇒ 重算必须给出逐位相同的原值）；
 *        ③ 同输入重复 100 次 ⇒ 梯度**逐位相同**（累加次序固定）；
 *        ④ k = 2 的 Hessian 与**解析 Hessian**一致，且**对称**；
 *        ⑤ 未实现的高阶模式返回 `XM_NOT_IMPLEMENTED` / `XM_UNSUPPORTED`，**绝不
 *           返回 OK**（13 篇 §5.2 / §6 锚点 11）。
 *
 *      **共享子图是 tape-free 的关键用例**：强共享图上重算因子最大 ⇒ 梯度若与
 *      tape 形态逐位不同，说明重算的运算次序与驻留路径不一致（那是最隐蔽的一类
 *      不一致：数值对、位级不同）。
 *
 *      **误差界出参必填**（03 篇 §8 范式 1 第 2 条）——四条求值入口的 `err` 传
 *      NULL ⇒ `XM_BAD_PARAM`；「可空即表示不要」被消除 ⇒ 调用方要么拿到界，要么
 *      拿到明确的坏参数码（26 篇 V1-001 契约订正）。
 *
 *      **本轮（W-L）补的三组高阶断言**：① **泰勒模式**（k = 2 与 k = 4）：单次
 *      扫描携带截断泰勒级数 ⇒ 给出 1..k 阶方向导数；k = 2 与 k = 4 的**前两阶
 *      逐位相同**（13 篇 §7 锚点第 8 条的后半句）；② 泰勒模式的**失败语义**
 *      （阶数超上限 ⇒ XM_UNSUPPORTED；图中含无高阶实现的算子 ⇒ XM_UNSUPPORTED；
 *      不可微点 ⇒ XM_DOMAIN；失败时出参**逐字节**未被改动）；③ 与 **L6 数值微分**
 *      的**双证校验**：Hessian 的每个元素与「中心差分（L6 的数值微分入口）落在
 *      合并误差界 err_AD + err_NumDiff 内，且 err_NumDiff 含 E4 与 E2 两项」
 *      （13 篇 §4.7 / §7 锚点第 8 条的前半句）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Autodiff/Graph.h、XMath/Autodiff/HighOrder.h、
 *           XMath/Autodiff/Reverse.h、XMath/Autodiff/TapeFree.h、
 *           XMath/Core/Precision.h、XMath/Core/Status.h、
 *           XMath/Numeric/Differentiate.h（L6 数值微分：双证校验的第二条证据）
 *  导出:   XmTest_AutodiffReverse_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-23  rev2  填入真实断言（反向形态与高阶）
 *      2026-10-23  rev3  补泰勒模式（k = 2 / k = 4）、其失败语义，以及与 L6
 *                       数值微分的双证校验（合并误差界口径）
 *      2026-10-24  rev4  补「误差界出参**必填**」断言（26 篇 V1-001 契约订正）：
 *                       `XmAdGraph_Gradient` / `XmAdGraph_GradientRecompute` /
 *                       `XmAdGraph_Hessian` / `XmAdGraph_HigherOrder` 的 `err` 传
 *                       NULL ⇒ `XM_BAD_PARAM` 且失败不写出参；正常路径 `err` 必被
 *                       写入 {+inf,+inf}。
 *      2026-10-24  rev5  **套件返回值改为 `c.Report(...)`**（本文件盒式头"不变量"
 *                       自称的「套件返回 0 ⇒ 全部断言通过」此前**未被兑现**：原为
 *                       `c.Report(...); return 0;` ⇒ 断言失败时进程仍返回 0 ⇒
 *                       ctest 判绿 ⇒ 回归不可机读 ⇒ 改为仓内通用写法
 *                       `return c.Report(...)`（与 Verify / Stats / Symbolic 等
 *                       族同款）⇒ **只改套件收尾，不改任何断言**。
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Autodiff/Graph.h"
#include "XMath/Autodiff/HighOrder.h"
#include "XMath/Autodiff/Reverse.h"
#include "XMath/Autodiff/TapeFree.h"
#include "XMath/Core/Precision.h"
#include "XMath/Numeric/Differentiate.h"

#include <cmath>
#include <cstdio>
#include <cstring>

extern "C" int XmTest_AutodiffReverse_Run(void);

namespace {

/// 输出缓冲的哨兵值（失败路径上必须**原封不动**）
const double kSentinel = -1.2345678901234567e+100;

/// 容差来源：AD 路径与解析式的浮点运算次序不同 ⇒ 差异限于末位舍入。
const char kTolSrcTwoPaths[] = "AD 路径与解析式的浮点运算次序不同 => 差异限于末位舍入；"
                               "容差 = 64*eps = 64*2^-52 ~= 1.42e-14，向上取整到 1e-13";

/// 容差来源：泰勒模式的截断级数递推与解析式的运算次序不同 ⇒ 差异限于末位舍入。
const char kTolSrcTaylor[] = "泰勒模式的截断级数递推与解析式的运算次序不同 => 差异限于末位舍入；"
                              "容差 = 64*eps = 64*2^-52 ~= 1.42e-14，向上取整到 1e-13";

/// 容差来源：泰勒模式的每个系数只依赖更低阶的系数 ⇒ k = 2 与 k = 4 的前两阶系数
/// **构造性相同** ⇒ 期望差 = 0；此处仍给一个末位量级的浮点容差口径。
const char kTolSrcTaylorOrder[] = "泰勒模式的每个系数只依赖更低阶的系数 => k=2 与 k=4 的前两阶"
                                   "系数构造性相同（期望差 = 0）；容差取末位量级 1e-15 作为浮点"
                                   "容差口径（13 篇 §7 锚点第 8 条）";

/// 容差来源：两条**独立** AD 路径（反向套前向 / 泰勒模式）的浮点运算次序不同。
const char kTolSrcTwoAdPaths[] = "两条独立 AD 路径（反向套前向 / 泰勒模式）的浮点运算次序不同 => "
                                  "差异限于末位舍入；容差 = 64*eps 上取整到 1e-13";

/// 容差来源：合并误差界（13 篇 §4.7）。
const char kTolSrcCombined[] = "合并误差界 = err_AD + err_NumDiff：err_AD = AD 路径相对**解析**"
                                "二阶偏导的偏差 + 64*eps 的末位舍入下限（AD 路径无可认证误差界："
                                "err 恒为 +inf ⇒ 此处为**评估值**而非可证上界）；err_NumDiff = "
                                "E4（离散化：外层中心差分截断 h^2*|f'''|/6 + 内层 L6 截断估计经 "
                                "1/(2h) 放大）+ E2（相消放大：内层差商的舍入界经 1/(2h) 放大）";

/// 容差来源：E4 的外层离散项由步长导出（03 篇 §3.2 的 E4 行）。
const char kTolSrcE4Scaling[] = "E4 的外层离散项 = h^2*|f'''|/6 由步长导出（03 篇 §3.2：E4 的上界"
                                 "由步长/阶数导出）⇒ 步长折半后恰为 1/4；容差 1e-15 只覆盖浮点舍入";

/// 容差来源：一阶偏导的合并误差界（无外层差分 ⇒ 误差项只有内层）。
const char kTolSrcCombined1[] = "合并误差界 = err_AD + err_NumDiff：err_AD = AD 路径相对**解析**一阶"
                                 "偏导的偏差 + 64*eps 的末位舍入下限（AD 路径无可认证误差界：err 恒为"
                                 " +inf ⇒ 此处为**评估值**而非可证上界）；err_NumDiff = E4（离散化：L6 "
                                 "内层截断估计）+ E2（相消放大：L6 内层差商的舍入界）";

/// 填充一个求值请求
void FillRequest(XmAdEvalRequest* req, const double* inputs, int32_t nInputs, int32_t outNode)
{
    req->structSize = static_cast<uint32_t>(sizeof(XmAdEvalRequest));
    req->inputs = inputs;
    req->nInputs = nInputs;
    req->outputNode = outNode;
    req->direction = nullptr;
    req->nDirection = 0;
    req->order = 1;
    req->mode = XM_AD_HO_MODE_FORWARD_OVER_FORWARD;
}

/**
 * @brief 建 f(x, y) = sin(x)*exp(y) + x*y 的图（与前向套件同一函数）。
 */
XmStatus BuildGraph(XmAdGraph** out, int32_t* outId)
{
    XmStatus st = XmAdGraph_Create(out);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t x = 0;
    int32_t y = 0;
    st = XmAdGraph_Input(*out, &x);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmAdGraph_Input(*out, &y);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t s = 0;
    int32_t e = 0;
    const int32_t sa[1] = {x};
    st = XmAdGraph_Apply(*out, XM_AD_OP_SIN, sa, 1, &s);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int32_t ea[1] = {y};
    st = XmAdGraph_Apply(*out, XM_AD_OP_EXP, ea, 1, &e);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t p1 = 0;
    const int32_t p1a[2] = {s, e};
    st = XmAdGraph_Apply(*out, XM_AD_OP_MUL, p1a, 2, &p1);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t p2 = 0;
    const int32_t p2a[2] = {x, y};
    st = XmAdGraph_Apply(*out, XM_AD_OP_MUL, p2a, 2, &p2);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t sum = 0;
    const int32_t suma[2] = {p1, p2};
    st = XmAdGraph_Apply(*out, XM_AD_OP_ADD, suma, 2, &sum);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmAdGraph_Output(*out, sum);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *outId = sum;
    return XmAdGraph_Finalize(*out);
}

/**
 * @brief 建 g(x, y) = (x + y)^2 + x 的图（**共享子图**：x+y 被两个节点引用）。
 */
XmStatus BuildSharedGraph(XmAdGraph** out, int32_t* outId)
{
    XmStatus st = XmAdGraph_Create(out);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t x = 0;
    int32_t y = 0;
    st = XmAdGraph_Input(*out, &x);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmAdGraph_Input(*out, &y);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t sum = 0;
    const int32_t suma[2] = {x, y};
    st = XmAdGraph_Apply(*out, XM_AD_OP_ADD, suma, 2, &sum);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t sq = 0;
    const int32_t sqa[2] = {sum, sum};
    st = XmAdGraph_Apply(*out, XM_AD_OP_MUL, sqa, 2, &sq);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t total = 0;
    const int32_t ta[2] = {sq, x};
    st = XmAdGraph_Apply(*out, XM_AD_OP_ADD, ta, 2, &total);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmAdGraph_Output(*out, total);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *outId = total;
    return XmAdGraph_Finalize(*out);
}

/* ── 双证校验的第二条证据：L6 的数值微分（13 篇 §4.7） ───────────────────── */

/**
 * @brief f(x, y) = sin(x)*exp(y) + x*y 的**独立**实现（数值微分的被微函数）。
 * @note **不得**走 AD 路径 ⇒ 两条证据彼此独立（AD 导数 vs 数值微分，13 篇 §4.7）。
 */
double FDirect(double x, double y)
{
    return std::sin(x) * std::exp(y) + (x * y);
}

/// 数值微分的 1-D 被微函数上下文：s ↦ FDirect(base + s·e_j)
struct NumDiffCtx {
    double base[2]; ///< 基点
    int32_t j;      ///< 被微变量下标（0 = x，1 = y）
};

/// 数值微分的回调（批量求值）
XmStatus NumEval(const double* x, int64_t n, double* fx, void* userData)
{
    const NumDiffCtx* ctx = static_cast<const NumDiffCtx*>(userData);
    for (int64_t i = 0; i < n; ++i) {
        const double sx = (ctx->j == 0) ? x[i] : 0.0;
        const double sy = (ctx->j == 1) ? x[i] : 0.0;
        fx[i] = FDirect(ctx->base[0] + sx, ctx->base[1] + sy);
    }
    return XM_OK;
}

/// 数值微分的一阶偏导请求（版本化结构；调用方必须填 `structSize`）
struct NumPartialSpec {
    uint32_t structSize; ///< 调用方必须填 sizeof(NumPartialSpec)
    int32_t  j;          ///< 被微变量下标（0 = x，1 = y）
    int32_t  levels;     ///< Richardson 外推层数
    double   h;          ///< 步长
    double   base[2];    ///< 基点
};

/// 数值微分的一阶偏导结果与其误差分解
struct NumPartialOut {
    double deriv;  ///< 偏导值
    double errAbs; ///< 内层差商的舍入 / 相消**上界**（L6 的 `err.abs`）
    double errEst; ///< 内层的截断误差**估计**（L6 的 `errEstimateAbs`；估计非上界）
};

/// 用 L6 的数值微分求 ∂f/∂x_j（基点 `base`，步长 `h`，Richardson 层数 `levels`）
XmStatus NumPartial(const NumPartialSpec* spec, NumPartialOut* out)
{
    if ((spec == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (spec->structSize != static_cast<uint32_t>(sizeof(NumPartialSpec))) {
        return XM_BAD_PARAM;
    }
    NumDiffCtx ctx{};
    ctx.base[0] = spec->base[0];
    ctx.base[1] = spec->base[1];
    ctx.j = spec->j;
    XmDiffOptions opt{};
    opt.structSize = static_cast<uint32_t>(sizeof(XmDiffOptions));
    opt.h = spec->h;
    /* 不提供 |f''| 界 ⇒ L6 只给截断**估计**、cert = UNVERIFIED（不伪造 BOUNDED） */
    opt.fddBound = 0.0;
    opt.fdddBound = 0.0;
    const double pt[1] = {0.0};
    opt.x = pt;
    opt.levels = spec->levels;
    opt.chebNodes = 0;
    opt.n = 1;
    opt.method = static_cast<uint8_t>(XM_DIFF_RICHARDSON);
    opt.analytic = 0;
    XmDiffResult res{};
    res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    res.deriv = &out->deriv;
    res.derivCap = 1;
    const XmStatus st = XmNumeric_Derivative(&opt, NumEval, &ctx, &res);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    out->errAbs = res.err.abs;
    out->errEst = res.errEstimateAbs;
    return XM_OK;
}

/// 二阶偏导的中心差分请求（版本化结构；调用方必须填 `structSize`）
struct NumSecondSpec {
    uint32_t structSize; ///< 调用方必须填 sizeof(NumSecondSpec)
    int32_t  i;          ///< 外层差分的变量下标（0 = x，1 = y）
    int32_t  j;          ///< 内层偏导的变量下标（0 = x，1 = y）
    int32_t  levels;     ///< Richardson 外推层数
    double   h;          ///< 步长
    double   f3bound;    ///< |∂³f/∂x_i²∂x_j| 的上界
    double   base[2];    ///< 基点
};

/// 二阶偏导的中心差分估计与误差分解（E4 分内外两层，E2 单列）
struct NumSecondOut {
    double d2;      ///< 中心差分估计
    double e4outer; ///< E4 外层：中心差分自身的截断 h²·|f'''|/6
    double e4inner; ///< E4 内层：L6 的截断估计经 1/(2h) 放大
    double e2;      ///< E2：内层差商的舍入界经 1/(2h) 放大
};

/// 二阶偏导 ∂²f/∂x_i∂x_j 的中心差分估计（外层）对 L6 数值一阶偏导（内层）的复合
XmStatus NumSecondPartial(const NumSecondSpec* spec, NumSecondOut* out)
{
    if ((spec == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (spec->structSize != static_cast<uint32_t>(sizeof(NumSecondSpec))) {
        return XM_BAD_PARAM;
    }
    NumPartialSpec inner{};
    inner.structSize = static_cast<uint32_t>(sizeof(NumPartialSpec));
    inner.j = spec->j;
    inner.levels = spec->levels;
    inner.h = spec->h;
    NumPartialOut plus{};
    NumPartialOut minus{};
    inner.base[0] = spec->base[0] + ((spec->i == 0) ? spec->h : 0.0);
    inner.base[1] = spec->base[1] + ((spec->i == 1) ? spec->h : 0.0);
    XmStatus st = NumPartial(&inner, &plus);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    inner.base[0] = spec->base[0] - ((spec->i == 0) ? spec->h : 0.0);
    inner.base[1] = spec->base[1] - ((spec->i == 1) ? spec->h : 0.0);
    st = NumPartial(&inner, &minus);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    out->d2 = (plus.deriv - minus.deriv) / (2.0 * spec->h);
    out->e2 = (plus.errAbs + minus.errAbs) / (2.0 * spec->h);
    out->e4inner = (plus.errEst + minus.errEst) / (2.0 * spec->h);
    out->e4outer = (spec->h * spec->h * spec->f3bound) / 6.0;
    return XM_OK;
}

} /* namespace */

extern "C" int XmTest_AutodiffReverse_Run(void)
{
    xmt::Case c;

    XmAdGraph* g = nullptr;
    int32_t outId = 0;
    c.Status(BuildGraph(&g, &outId), XM_OK, "构建 f = sin(x)*exp(y) + x*y 的图");
    if (g == nullptr) {
        c.Report("AutodiffReverse");
        return 1;
    }

    const double x = 0.7;
    const double y = -0.3;
    const double inputs[2] = {x, y};
    /* 解析偏导 */
    const double wantDx = std::cos(x) * std::exp(y) + y;
    const double wantDy = std::sin(x) * std::exp(y) + x;

    /* ── 1. 梯度 vs 解析导数 ───────────────────────────────────────────── */
    {
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double grad[2] = {kSentinel, kSentinel};
        res.out = grad;
        res.outCap = 2;
        XmErrBound err{};
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        c.Status(XmAdGraph_Gradient(g, &req, &res, &err, &info), XM_OK, "Gradient 求梯度");
        c.Check(res.nOut == 2, "梯度分量数 = 输入节点数");
        c.Rel("∂f/∂x == 解析值", grad[0], wantDx, 1.0e-13, kTolSrcTwoPaths);
        c.Rel("∂f/∂y == 解析值", grad[1], wantDy, 1.0e-13, kTolSrcTwoPaths);
        c.Check(Xm_IsInf(err.abs) && Xm_IsInf(err.rel), "梯度误差界为 {+inf,+inf}（不可认证）");
        c.Check(info.cert == XM_CERT_UNVERIFIED, "梯度 cert == XM_CERT_UNVERIFIED");
    }

    /* ── 2. tape 与 tape-free **逐位相同** ─────────────────────────────── */
    {
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double tape[2] = {kSentinel, kSentinel};
        res.out = tape;
        res.outCap = 2;
        XmErrBound err{};
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        c.Status(XmAdGraph_Gradient(g, &req, &res, &err, &info), XM_OK, "tape 形态求梯度");

        XmAdEvalResult res2{};
        res2.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double free[2] = {kSentinel, kSentinel};
        res2.out = free;
        res2.outCap = 2;
        c.Status(XmAdGraph_GradientRecompute(g, &req, &res2, &err, &info), XM_OK,
                 "tape-free 形态求梯度");
        c.Check(std::memcmp(tape, free, sizeof(tape)) == 0,
                "tape 与 tape-free 的梯度**逐位相同**（memcmp 级）");
    }

    /* ── 3. 共享子图上 tape 与 tape-free 仍逐位相同 ────────────────────── */
    {
        XmAdGraph* gs = nullptr;
        int32_t soutId = 0;
        c.Status(BuildSharedGraph(&gs, &soutId), XM_OK, "构建共享子图 g = (x+y)^2 + x");
        const double sin2[2] = {0.4, 1.1};
        XmAdEvalRequest req{};
        FillRequest(&req, sin2, 2, soutId);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double tape[2] = {kSentinel, kSentinel};
        res.out = tape;
        res.outCap = 2;
        XmErrBound err{};
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        c.Status(XmAdGraph_Gradient(gs, &req, &res, &err, &info), XM_OK, "共享图：tape 梯度");
        XmAdEvalResult res2{};
        res2.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double free[2] = {kSentinel, kSentinel};
        res2.out = free;
        res2.outCap = 2;
        c.Status(XmAdGraph_GradientRecompute(gs, &req, &res2, &err, &info), XM_OK,
                 "共享图：tape-free 梯度");
        c.Check(std::memcmp(tape, free, sizeof(tape)) == 0,
                "共享子图上 tape 与 tape-free 仍**逐位相同**");
        const double sumxy = sin2[0] + sin2[1];
        c.Rel("共享图 ∂g/∂x == 2(x+y)+1", tape[0], 2.0 * sumxy + 1.0, 1.0e-13, kTolSrcTwoPaths);
        c.Rel("共享图 ∂g/∂y == 2(x+y)", tape[1], 2.0 * sumxy, 1.0e-13, kTolSrcTwoPaths);
        c.Status(XmAdGraph_Destroy(gs), XM_OK, "销毁共享图");
    }

    /* ── 4. 同输入重复 100 次 ⇒ 梯度逐位相同 ──────────────────────────── */
    {
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double first[2] = {0.0, 0.0};
        bool allSame = true;
        for (int i = 0; i < 100; ++i) {
            double grad[2] = {0.0, 0.0};
            res.out = grad;
            res.outCap = 2;
            res.nOut = 0;
            XmErrBound err{};
            XmAdResultInfo info{};
            info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
            if (!XM_SUCCEEDED(XmAdGraph_Gradient(g, &req, &res, &err, &info))) {
                allSame = false;
                break;
            }
            if (i == 0) {
                first[0] = grad[0];
                first[1] = grad[1];
            } else if (std::memcmp(grad, first, sizeof(first)) != 0) {
                allSame = false;
                break;
            }
        }
        c.Check(allSame, "同输入重复 100 次 ⇒ 梯度逐位相同（累加次序固定）");
    }

    /* ── 5. Hessian（k = 2）vs 解析 Hessian，且对称 ────────────────────── */
    {
        /* f = sin(x)exp(y) + xy ⇒ f_xx = -sin(x)exp(y)，f_yy = sin(x)exp(y)，
         * f_xy = cos(x)exp(y) + 1 */
        const double wantXx = -std::sin(x) * std::exp(y);
        const double wantXy = std::cos(x) * std::exp(y) + 1.0;
        const double wantYy = std::sin(x) * std::exp(y);

        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double hess[4] = {kSentinel, kSentinel, kSentinel, kSentinel};
        res.out = hess;
        res.outCap = 4;
        XmErrBound err{};
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        c.Status(XmAdGraph_Hessian(g, &req, &res, &err, &info), XM_OK, "Hessian");
        c.Check(res.nOut == 4, "Hessian 是 n x n 的行主序矩阵（n = 2）");
        c.Rel("∂²f/∂x² == 解析值", hess[0], wantXx, 1.0e-12, kTolSrcTwoPaths);
        c.Rel("∂²f/∂x∂y == 解析值", hess[1], wantXy, 1.0e-12, kTolSrcTwoPaths);
        c.Rel("∂²f/∂y∂x == 解析值", hess[2], wantXy, 1.0e-12, kTolSrcTwoPaths);
        c.Rel("∂²f/∂y² == 解析值", hess[3], wantYy, 1.0e-12, kTolSrcTwoPaths);
        c.Rel("Hessian 对称：H[0][1] == H[1][0]", hess[1], hess[2], 1.0e-14, kTolSrcTwoPaths);
        c.Check((info.flags & XM_AD_FLAG_HIGH_ORDER) != 0u, "高阶结果置位 XM_AD_FLAG_HIGH_ORDER");
        c.Check(Xm_IsInf(err.abs), "Hessian 的误差界不可认证（+inf）");
    }

    /* ── 6. 方向二阶导数与 Hessian-向量积 ─────────────────────────────── */
    {
        const double dir[2] = {1.0, 0.0};
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId);
        req.direction = dir;
        req.nDirection = 2;
        req.order = 2;
        req.mode = XM_AD_HO_MODE_FORWARD_OVER_FORWARD;
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double d2 = kSentinel;
        res.out = &d2;
        res.outCap = 1;
        XmErrBound err{};
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        c.Status(XmAdGraph_HigherOrder(g, &req, &res, &err, &info), XM_OK,
                 "HigherOrder：方向二阶导数");
        const double wantD2 = -std::sin(x) * std::exp(y); /* = v^T H v，v = (1,0) */
        c.Rel("d²f/dv² == 解析值", d2, wantD2, 1.0e-12, kTolSrcTwoPaths);

        req.mode = XM_AD_HO_MODE_HESSIAN_VECTOR;
        res.outCap = 1;
        res.nOut = 0;
        double hv[2] = {kSentinel, kSentinel};
        res.out = hv;
        res.outCap = 2;
        c.Status(XmAdGraph_HigherOrder(g, &req, &res, &err, &info), XM_OK,
                 "HigherOrder：Hessian-向量积");
        c.Check(res.nOut == 2, "H·v 的分量数 = 输入节点数");
        c.Rel("(H·v)[0] == ∂²f/∂x²", hv[0], -std::sin(x) * std::exp(y), 1.0e-12, kTolSrcTwoPaths);
    }

    /* ── 7. 未实现的高阶模式必须**显式失败**（绝不返回 OK） ─────────────── */
    {
        const double dir[2] = {1.0, 0.0};
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId);
        req.direction = dir;
        req.nDirection = 2;
        req.order = 2;
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double out = kSentinel;
        res.out = &out;
        res.outCap = 1;
        XmErrBound err{};
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));

        req.mode = XM_AD_HO_MODE_REVERSE_OVER_REVERSE;
        c.Status(XmAdGraph_HigherOrder(g, &req, &res, &err, &info), XM_NOT_IMPLEMENTED,
                 "反向套反向 ⇒ XM_NOT_IMPLEMENTED（文档不再承诺，**不是** XM_OK）");
        c.Check(out == kSentinel, "未实现模式失败时**不写**输出");

        req.mode = XM_AD_HO_MODE_TAYLOR;
        req.order = 9; /* 超出泰勒模式的实现上限（8 阶） */
        c.Status(XmAdGraph_HigherOrder(g, &req, &res, &err, &info), XM_UNSUPPORTED,
                 "泰勒模式 k > 8（超出实现上限）⇒ XM_UNSUPPORTED（绝不返回 OK）");
        c.Check(out == kSentinel, "泰勒模式超出上限时**不写**输出");
        req.order = 2;

        req.mode = XM_AD_HO_MODE_HESSIAN_VECTOR;
        req.order = 3;
        c.Status(XmAdGraph_HigherOrder(g, &req, &res, &err, &info), XM_UNSUPPORTED,
                 "非泰勒模式 order > 2 ⇒ XM_UNSUPPORTED（该两种模式只实现 k = 2）");

        req.order = 1;
        c.Status(XmAdGraph_HigherOrder(g, &req, &res, &err, &info), XM_BAD_PARAM,
                 "order < 2 ⇒ XM_BAD_PARAM");

        req.order = 2;
        req.mode = 99;
        c.Status(XmAdGraph_HigherOrder(g, &req, &res, &err, &info), XM_BAD_PARAM,
                 "非法 mode ⇒ XM_BAD_PARAM");
    }

    /* ── 8. 反向路径的不可微点与负路径 ─────────────────────────────────── */
    {
        /* max(a, a) ⇒ 不可微点 ⇒ XM_DOMAIN 且不写出参 */
        XmAdGraph* gm = nullptr;
        int32_t in = 0;
        int32_t mx = 0;
        c.Status(XmAdGraph_Create(&gm), XM_OK, "建图（max 不可微点）");
        c.Status(XmAdGraph_Input(gm, &in), XM_OK, "建输入节点");
        int32_t cst = 0;
        c.Status(XmAdGraph_Constant(gm, 1.0, &cst), XM_OK, "建常量节点");
        const int32_t mxArgs[2] = {in, cst};
        c.Status(XmAdGraph_Apply(gm, XM_AD_OP_MAX, mxArgs, 2, &mx), XM_OK, "建 MAX 节点");
        c.Status(XmAdGraph_Output(gm, mx), XM_OK, "标记输出");
        c.Status(XmAdGraph_Finalize(gm), XM_OK, "终结化");

        const double inVal[1] = {1.0};
        XmAdEvalRequest req{};
        FillRequest(&req, inVal, 1, mx);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double out = kSentinel;
        res.out = &out;
        res.outCap = 1;
        XmErrBound err{};
        err.abs = 0.0;
        err.rel = 0.0;
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        info.cert = XM_CERT_EXACT;
        c.Status(XmAdGraph_Gradient(gm, &req, &res, &err, &info), XM_DOMAIN,
                 "max(a,a) 的梯度 ⇒ XM_DOMAIN（不得用子梯度顶替）");
        c.Check(out == kSentinel, "max(a,a) 失败时**不写**输出");
        c.Check(err.abs == 0.0 && info.cert == XM_CERT_EXACT, "max(a,a) 失败时**不写**误差界 / 信息");
        c.Status(XmAdGraph_Destroy(gm), XM_OK, "销毁图");
    }
    {
        /* 输入元数与图不符 ⇒ BAD_PARAM */
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 1, outId);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double out = kSentinel;
        res.out = &out;
        res.outCap = 1;
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        XmErrBound err{};
        c.Status(XmAdGraph_Gradient(g, &req, &res, &err, &info), XM_BAD_PARAM,
                 "nInputs 与图的输入节点数不符 ⇒ BAD_PARAM");
        c.Check(out == kSentinel, "参数错误时**不写**输出");
        c.Check(err.abs == 0.0 && err.rel == 0.0, "参数错误时**不写**误差界（失败不写出参）");

        /* 结构大小不匹配 ⇒ BAD_PARAM */
        req = XmAdEvalRequest{};
        FillRequest(&req, inputs, 2, outId);
        req.structSize = 3u;
        c.Status(XmAdGraph_Gradient(g, &req, &res, &err, &info), XM_BAD_PARAM,
                 "structSize 不匹配 ⇒ BAD_PARAM");

        /* 输出缓冲容量不足 ⇒ XM_OVERFLOW 并写需求数 */
        req = XmAdEvalRequest{};
        FillRequest(&req, inputs, 2, outId);
        res.outCap = 1;
        res.nOut = 0;
        c.Status(XmAdGraph_Gradient(g, &req, &res, &err, &info), XM_OVERFLOW,
                 "梯度缓冲容量不足 ⇒ XM_OVERFLOW");
        c.Check(res.nOut == 2, "XM_OVERFLOW 写入需求数（梯度分量数）");
        c.Check(err.abs == 0.0 && err.rel == 0.0, "XM_OVERFLOW 不写误差界（只写需求数）");
    }

    /* ── 9. 泰勒模式（k ≥ 4）：单次扫描携带截断泰勒级数 ─────────────────── */
    {
        const double dir[2] = {1.0, 0.0};
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId);
        req.direction = dir;
        req.nDirection = 2;
        req.mode = XM_AD_HO_MODE_TAYLOR;

        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double taylor2[2] = {kSentinel, kSentinel};
        res.out = taylor2;
        res.outCap = 2;
        XmErrBound err{};
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));

        req.order = 2;
        c.Status(XmAdGraph_HigherOrder(g, &req, &res, &err, &info), XM_OK, "泰勒模式 k = 2 ⇒ XM_OK");
        c.Check(res.nOut == 2, "泰勒模式 k = 2 输出 2 个分量（1..2 阶方向导数）");
        /* f(x+t, y) = sin(x+t)·e^y + (x+t)·y ⇒ d1 = cos(x)e^y + y、d2 = −sin(x)e^y */
        const double wantD2 = -std::sin(x) * std::exp(y);
        c.Rel("泰勒 k=2 的 1 阶方向导数 == 解析值", taylor2[0], wantDx, 1.0e-13, kTolSrcTaylor);
        c.Rel("泰勒 k=2 的 2 阶方向导数 == 解析值", taylor2[1], wantD2, 1.0e-13, kTolSrcTaylor);
        c.Check(Xm_IsInf(err.abs) && Xm_IsInf(err.rel), "泰勒模式的误差界不可认证（+inf）");
        c.Check(info.cert == XM_CERT_UNVERIFIED, "泰勒模式的 cert == XM_CERT_UNVERIFIED");
        c.Check((info.flags & XM_AD_FLAG_HIGH_ORDER) != 0u, "泰勒模式置位 XM_AD_FLAG_HIGH_ORDER");

        double taylor4[4] = {kSentinel, kSentinel, kSentinel, kSentinel};
        res.out = taylor4;
        res.outCap = 4;
        req.order = 4;
        c.Status(XmAdGraph_HigherOrder(g, &req, &res, &err, &info), XM_OK, "泰勒模式 k = 4 ⇒ XM_OK");
        c.Check(res.nOut == 4, "泰勒模式 k = 4 输出 4 个分量（1..4 阶方向导数）");
        /* d3 = −cos(x)e^y、d4 = sin(x)e^y（沿 v = (1,0)） */
        c.Rel("泰勒 k=4 的 3 阶方向导数 == 解析值", taylor4[2], -std::cos(x) * std::exp(y), 1.0e-13,
              kTolSrcTaylor);
        c.Rel("泰勒 k=4 的 4 阶方向导数 == 解析值", taylor4[3], std::sin(x) * std::exp(y), 1.0e-13,
              kTolSrcTaylor);

        /* 13 篇 §7 锚点第 8 条：k ≥ 4 走泰勒模式且与 k = 2 泰勒模式在数值上一致 */
        c.Check(std::memcmp(taylor2, taylor4, sizeof(taylor2)) == 0,
                "泰勒 k=2 与 k=4 的前两阶方向导数**逐位相同**（构造性一致）");
        c.Rel("泰勒 k=4 的 1 阶方向导数 == 泰勒 k=2 的 1 阶方向导数", taylor4[0], taylor2[0], 1.0e-15,
              kTolSrcTaylorOrder);
        c.Rel("泰勒 k=4 的 2 阶方向导数 == 泰勒 k=2 的 2 阶方向导数", taylor4[1], taylor2[1], 1.0e-15,
              kTolSrcTaylorOrder);

        /* 实现上限 k = 8：可用，且前两阶仍与 k = 2 **逐位相同**（构造性一致非巧合） */
        double taylor8[8] = {kSentinel, kSentinel, kSentinel, kSentinel,
                             kSentinel, kSentinel, kSentinel, kSentinel};
        res.out = taylor8;
        res.outCap = 8;
        req.order = 8;
        c.Status(XmAdGraph_HigherOrder(g, &req, &res, &err, &info), XM_OK,
                 "泰勒模式 k = 8（实现上限）⇒ XM_OK");
        c.Check(res.nOut == 8, "泰勒模式 k = 8 输出 8 个分量（1..8 阶方向导数）");
        c.Check(std::memcmp(taylor8, taylor2, sizeof(taylor2)) == 0,
                "泰勒 k=8 与 k=2 的前两阶方向导数**逐位相同**（构造性一致）");
        req.order = 4;

        /* 两条**独立** AD 路径的交叉校验：泰勒模式 vs 反向套前向（d²f/dv²） */
        XmAdEvalRequest reqH{};
        FillRequest(&reqH, inputs, 2, outId);
        reqH.direction = dir;
        reqH.nDirection = 2;
        reqH.order = 2;
        reqH.mode = XM_AD_HO_MODE_FORWARD_OVER_FORWARD;
        XmAdEvalResult resH{};
        resH.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double d2fwd = kSentinel;
        resH.out = &d2fwd;
        resH.outCap = 1;
        c.Status(XmAdGraph_HigherOrder(g, &reqH, &resH, &err, &info), XM_OK,
                 "反向套前向：方向二阶导数");
        c.Rel("泰勒 k=2 的 2 阶方向导数 == 反向套前向的 d²f/dv²", taylor2[1], d2fwd, 1.0e-13,
              kTolSrcTwoAdPaths);

        /* 确定性：同输入重复 100 次 ⇒ 逐位相同（累加次序固定） */
        double first[4] = {0.0, 0.0, 0.0, 0.0};
        bool allSame = true;
        for (int i = 0; i < 100; ++i) {
            double cur[4] = {0.0, 0.0, 0.0, 0.0};
            res.out = cur;
            res.outCap = 4;
            res.nOut = 0;
            XmErrBound err2{};
            XmAdResultInfo info2{};
            info2.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
            if (!XM_SUCCEEDED(XmAdGraph_HigherOrder(g, &req, &res, &err2, &info2))) {
                allSame = false;
                break;
            }
            if (i == 0) {
                std::memcpy(first, cur, sizeof(first));
            } else if (std::memcmp(cur, first, sizeof(first)) != 0) {
                allSame = false;
                break;
            }
        }
        c.Check(allSame, "泰勒模式同输入重复 100 次 ⇒ 结果逐位相同（累加次序固定）");
    }

    /* ── 10. 泰勒模式的失败语义：上限 / 无高阶实现的算子 / 不可微点 ───────── */
    {
        const double dir[2] = {1.0, 0.0};
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId);
        req.direction = dir;
        req.nDirection = 2;
        req.mode = XM_AD_HO_MODE_TAYLOR;

        /* ① 阶数超上限 ⇒ XM_UNSUPPORTED，且出参**逐字节**未被改动 */
        {
            XmAdEvalResult resB{};
            std::memset(&resB, 0xA5, sizeof(resB));
            resB.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
            double outBuf[4] = {1.0, 2.0, 3.0, 4.0};
            const double outBefore[4] = {1.0, 2.0, 3.0, 4.0};
            resB.out = outBuf;
            resB.outCap = 4;
            XmErrBound errB{};
            std::memset(&errB, 0xA5, sizeof(errB));
            XmAdResultInfo infoB{};
            std::memset(&infoB, 0xA5, sizeof(infoB));
            infoB.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
            const XmAdEvalResult resBefore = resB;
            const XmErrBound errBefore = errB;
            const XmAdResultInfo infoBefore = infoB;
            req.order = 9;
            c.Status(XmAdGraph_HigherOrder(g, &req, &resB, &errB, &infoB), XM_UNSUPPORTED,
                     "泰勒模式 k > 8 ⇒ XM_UNSUPPORTED");
            c.Check(std::memcmp(&resB, &resBefore, sizeof(resB)) == 0,
                    "阶数超上限时 XmAdEvalResult **逐字节**未被改动");
            c.Check(std::memcmp(&errB, &errBefore, sizeof(errB)) == 0,
                    "阶数超上限时 XmErrBound **逐字节**未被改动");
            c.Check(std::memcmp(&infoB, &infoBefore, sizeof(infoB)) == 0,
                    "阶数超上限时 XmAdResultInfo **逐字节**未被改动");
            c.Check(std::memcmp(outBuf, outBefore, sizeof(outBuf)) == 0,
                    "阶数超上限时输出缓冲**逐字节**未被改动");
            req.order = 2;
        }

        /* ② 图中含**无高阶实现**的算子（族级算子 erf）⇒ XM_UNSUPPORTED */
        {
            XmAdGraph* ge = nullptr;
            int32_t ein = 0;
            int32_t eo = 0;
            c.Status(XmAdGraph_Create(&ge), XM_OK, "建图（族级算子 erf）");
            c.Status(XmAdGraph_Input(ge, &ein), XM_OK, "建输入节点");
            c.Status(XmAdGraph_Apply(ge, XM_AD_OP_ERF, &ein, 1, &eo), XM_OK, "建 ERF 节点");
            c.Status(XmAdGraph_Output(ge, eo), XM_OK, "标记输出");
            c.Status(XmAdGraph_Finalize(ge), XM_OK, "终结化");
            const double einVal[1] = {0.5};
            XmAdEvalRequest reqE{};
            FillRequest(&reqE, einVal, 1, eo);
            const double edir[1] = {1.0};
            reqE.direction = edir;
            reqE.nDirection = 1;
            reqE.mode = XM_AD_HO_MODE_TAYLOR;
            reqE.order = 4;
            XmAdEvalResult resE{};
            resE.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
            double eout[4] = {kSentinel, kSentinel, kSentinel, kSentinel};
            resE.out = eout;
            resE.outCap = 4;
            XmErrBound errE{};
            XmAdResultInfo infoE{};
            infoE.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
            c.Status(XmAdGraph_HigherOrder(ge, &reqE, &resE, &errE, &infoE), XM_UNSUPPORTED,
                     "图中含无高阶实现的算子（erf）⇒ XM_UNSUPPORTED");
            c.Check(eout[0] == kSentinel, "无高阶实现的算子 ⇒ **不写**输出");
            c.Status(XmAdGraph_Destroy(ge), XM_OK, "销毁 erf 图");
        }

        /* ③ 求值路径经过不可微点（abs(0)）⇒ XM_DOMAIN，且不写出参 */
        {
            XmAdGraph* ga = nullptr;
            int32_t ain = 0;
            int32_t ao = 0;
            c.Status(XmAdGraph_Create(&ga), XM_OK, "建图（abs 不可微点）");
            c.Status(XmAdGraph_Input(ga, &ain), XM_OK, "建输入节点");
            c.Status(XmAdGraph_Apply(ga, XM_AD_OP_ABS, &ain, 1, &ao), XM_OK, "建 ABS 节点");
            c.Status(XmAdGraph_Output(ga, ao), XM_OK, "标记输出");
            c.Status(XmAdGraph_Finalize(ga), XM_OK, "终结化");
            const double ainVal[1] = {0.0};
            XmAdEvalRequest reqA{};
            FillRequest(&reqA, ainVal, 1, ao);
            const double adir[1] = {1.0};
            reqA.direction = adir;
            reqA.nDirection = 1;
            reqA.mode = XM_AD_HO_MODE_TAYLOR;
            reqA.order = 4;
            XmAdEvalResult resA{};
            resA.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
            double aout[4] = {kSentinel, kSentinel, kSentinel, kSentinel};
            resA.out = aout;
            resA.outCap = 4;
            XmErrBound errA{};
            errA.abs = 0.0;
            errA.rel = 0.0;
            XmAdResultInfo infoA{};
            infoA.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
            infoA.cert = XM_CERT_EXACT;
            c.Status(XmAdGraph_HigherOrder(ga, &reqA, &resA, &errA, &infoA), XM_DOMAIN,
                     "abs(0) ⇒ XM_DOMAIN（不得用子梯度顶替）");
            c.Check(aout[0] == kSentinel, "不可微点 ⇒ **不写**输出");
            c.Check(errA.abs == 0.0 && infoA.cert == XM_CERT_EXACT,
                    "不可微点 ⇒ **不写**误差界 / 信息");
            c.Status(XmAdGraph_Destroy(ga), XM_OK, "销毁 abs 图");
        }
    }

    /* ── 11. 与 L6 数值微分的双证校验（合并误差界口径） ───────────────────── */
    {
        /* 一阶偏导的步长：令内层截断（∝ h^{levels+1}）与内层相消（∝ eps·|f|/h）同阶
         * ⇒ h = (eps·|f|)^{1/(levels+2)}；levels = 4 ⇒ h = (eps·|f|)^{1/6} */
        const double fscale1 = std::fabs(FDirect(x, y)) + 1.0;

        /* ① 一阶偏导的双证：AD 梯度 vs L6 数值微分（无外层差分 ⇒ 误差项只有内层） */
        {
            XmAdEvalRequest reqG{};
            FillRequest(&reqG, inputs, 2, outId);
            XmAdEvalResult resG{};
            resG.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
            double grad[2] = {kSentinel, kSentinel};
            resG.out = grad;
            resG.outCap = 2;
            XmErrBound errG{};
            XmAdResultInfo infoG{};
            infoG.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
            c.Status(XmAdGraph_Gradient(g, &reqG, &resG, &errG, &infoG), XM_OK,
                     "梯度（双证校验的 AD 证据）");
            const double exactGrad[2] = {wantDx, wantDy};
            const double h1 = std::sqrt(std::sqrt((6.0 * XM_REAL_EPSILON * fscale1) / 1.0));
            for (int32_t j = 0; j < 2; ++j) {
                NumPartialSpec spec{};
                spec.structSize = static_cast<uint32_t>(sizeof(NumPartialSpec));
                spec.j = j;
                spec.levels = 4;
                spec.h = h1;
                spec.base[0] = inputs[0];
                spec.base[1] = inputs[1];
                NumPartialOut num{};
                c.Status(NumPartial(&spec, &num), XM_OK, "L6 数值微分的一阶偏导");
                const double errAd = std::fabs(grad[j] - exactGrad[j]) +
                                     (64.0 * XM_REAL_EPSILON * std::fabs(exactGrad[j]));
                /* 一阶偏导没有外层差分 ⇒ err_NumDiff = E4（内层截断估计）+ E2（舍入界） */
                const double errNumDiff = num.errEst + num.errAbs;
                char what[96];
                std::snprintf(what, sizeof what, "梯度[%d] 与数值微分在合并误差界内一致", j);
                c.Near(what, grad[j], num.deriv, errAd + errNumDiff, kTolSrcCombined1);
            }
        }

        /* AD 证据：Hessian（反向套前向） */
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double hess[4] = {kSentinel, kSentinel, kSentinel, kSentinel};
        res.out = hess;
        res.outCap = 4;
        XmErrBound err{};
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        c.Status(XmAdGraph_Hessian(g, &req, &res, &err, &info), XM_OK, "Hessian（双证校验的 AD 证据）");

        /* 第三条独立证据：解析二阶偏导（⇒ 用来评估 err_AD） */
        const double exact[4] = {-std::sin(x) * std::exp(y),
                                 std::cos(x) * std::exp(y) + 1.0,
                                 std::cos(x) * std::exp(y) + 1.0,
                                 std::sin(x) * std::exp(y)};
        /* |∂³f/∂x_i²∂x_j| ≤ e^y = e^{−0.3} < 1 ⇒ 取 1 作外层截断的**上界** */
        const double f3bound = 1.0;
        /* 步长按收敛阶选取：令外层截断 h²·|f'''|/6 与被 1/(2h) 放大的内层相消误差
         * 同阶 ⇒ h⁴ = 6·eps·|f|/|f'''| ⇒ h = (6·eps·|f|)^{1/4} */
        const double fscale = std::fabs(FDirect(x, y)) + 1.0;
        const double h = std::sqrt(std::sqrt((6.0 * XM_REAL_EPSILON * fscale) / f3bound));
        const int32_t levels = 4; /* Richardson 外推层数（截断领头项 h^{levels+1}） */

        for (int32_t i = 0; i < 2; ++i) {
            for (int32_t j = 0; j < 2; ++j) {
                NumSecondSpec spec{};
                spec.structSize = static_cast<uint32_t>(sizeof(NumSecondSpec));
                spec.i = i;
                spec.j = j;
                spec.levels = levels;
                spec.h = h;
                spec.f3bound = f3bound;
                spec.base[0] = inputs[0];
                spec.base[1] = inputs[1];
                NumSecondOut num{};
                c.Status(NumSecondPartial(&spec, &num), XM_OK, "L6 数值微分的二阶偏导（中心差分）");
                /* err_AD：AD 路径相对解析值的偏差 + 末位舍入下限（AD 路径的 err 恒为
                 * +inf ⇒ 此处是**评估值**，不是可证上界） */
                const double errAd = std::fabs(hess[i * 2 + j] - exact[i * 2 + j]) +
                                     (64.0 * XM_REAL_EPSILON * std::fabs(exact[i * 2 + j]));
                const double errNumDiff = num.e4outer + num.e4inner + num.e2;
                const double tol = errAd + errNumDiff;
                char what[96];
                std::snprintf(what, sizeof what, "Hessian[%d][%d] 与中心差分在合并误差界内一致",
                              i, j);
                c.Near(what, hess[i * 2 + j], num.d2, tol, kTolSrcCombined);
            }
        }

        /* err_NumDiff 必须**含 E4 与 E2 两项**，且两项的行为符合各自的误差来源
         * （03 篇 §3.2：E4 的上界由步长 / 阶数导出；E2 是相消放大项，按步长 h 放大） */
        {
            NumSecondSpec spec{};
            spec.structSize = static_cast<uint32_t>(sizeof(NumSecondSpec));
            spec.i = 0;
            spec.j = 0;
            spec.levels = levels;
            spec.h = h;
            spec.f3bound = f3bound;
            spec.base[0] = inputs[0];
            spec.base[1] = inputs[1];
            NumSecondOut num{};
            c.Status(NumSecondPartial(&spec, &num), XM_OK, "数值微分的二阶偏导（步长 h）");
            spec.h = h * 0.5;
            NumSecondOut numHalf{};
            c.Status(NumSecondPartial(&spec, &numHalf), XM_OK, "数值微分的二阶偏导（步长 h/2）");
            c.Check(num.e4outer > 0.0, "err_NumDiff 含 E4 的外层离散项（h^2*|f'''|/6）且为正");
            c.Check(num.e4inner > 0.0,
                    "err_NumDiff 含 E4 的内层离散项（L6 截断估计经 1/(2h) 放大）且为正");
            c.Check(num.e2 > 0.0, "err_NumDiff 含 E2（相消放大）项且为正");
            c.Check(numHalf.e2 > num.e2, "E2 项随步长折半而放大（相消项按步长 h 的比例放大）");
            c.Rel("E4 的外层项由步长导出（∝ h^2）：步长折半后为 1/4", numHalf.e4outer * 4.0,
                  num.e4outer, 1.0e-15, kTolSrcE4Scaling);
        }
    }

    /* ── 12. 误差界出参**必填**（26 篇 V1-001 契约订正）─────────────────── */
    /* 03 篇 §8 范式 1 第 2 条：「误差界出参必填，不允许『可空即表示不要』」⇒
     * 传 NULL ⇒ `XM_BAD_PARAM`；失败路径**不写**任何出参（22 篇 §3.1）。
     * ⚠ 该判定**优先**于其它任何检查（含 `XM_OVERFLOW` 的两段式）：缺失必填出参
     * 是调用方违约，与请求内容无关。 */
    {
        const double dir12[2] = {1.0, 0.0};
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId);
        req.direction = dir12;
        req.nDirection = 2;
        req.order = 2;
        req.mode = XM_AD_HO_MODE_FORWARD_OVER_FORWARD;
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double out = kSentinel;
        res.out = &out;
        res.outCap = 1;
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));

        c.Status(XmAdGraph_Gradient(g, &req, &res, nullptr, &info), XM_BAD_PARAM,
                 "Gradient 的 err 传 NULL ⇒ XM_BAD_PARAM（误差界出参必填）");
        c.Check(out == kSentinel, "err 为 NULL 的失败路径**不写**输出（Gradient）");
        c.Check(res.nOut == 0, "err 为 NULL 的失败路径**不写**输出描述（Gradient）");

        c.Status(XmAdGraph_GradientRecompute(g, &req, &res, nullptr, &info), XM_BAD_PARAM,
                 "GradientRecompute 的 err 传 NULL ⇒ XM_BAD_PARAM（误差界出参必填）");
        c.Check(out == kSentinel, "err 为 NULL 的失败路径**不写**输出（GradientRecompute）");
        c.Check(res.nOut == 0, "err 为 NULL 的失败路径**不写**输出描述（GradientRecompute）");

        c.Status(XmAdGraph_Hessian(g, &req, &res, nullptr, &info), XM_BAD_PARAM,
                 "Hessian 的 err 传 NULL ⇒ XM_BAD_PARAM（误差界出参必填）");
        c.Check(out == kSentinel, "err 为 NULL 的失败路径**不写**输出（Hessian）");
        c.Check(res.nOut == 0, "err 为 NULL 的失败路径**不写**输出描述（Hessian）");

        c.Status(XmAdGraph_HigherOrder(g, &req, &res, nullptr, &info), XM_BAD_PARAM,
                 "HigherOrder 的 err 传 NULL ⇒ XM_BAD_PARAM（误差界出参必填）");
        c.Check(out == kSentinel, "err 为 NULL 的失败路径**不写**输出（HigherOrder）");
        c.Check(res.nOut == 0, "err 为 NULL 的失败路径**不写**输出描述（HigherOrder）");

        /* 正常路径：`err` **必被写入**（不可认证 ⇒ {+inf,+inf}）⇒ "可空即表示不要"
         * 的形态在契约上已消除：调用方要么拿到界，要么拿到明确的坏参数码。 */
        XmErrBound err{};
        XmAdEvalResult res2{};
        res2.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double grad[2] = {kSentinel, kSentinel};
        res2.out = grad;
        res2.outCap = 2;
        c.Status(XmAdGraph_Gradient(g, &req, &res2, &err, &info), XM_OK,
                 "Gradient 正常路径（err 非 NULL）");
        c.Check(Xm_IsInf(err.abs) && Xm_IsInf(err.rel),
                "Gradient 成功时**必写**误差界 {+inf,+inf}（不可认证，不伪造 0）");
    }

    c.Status(XmAdGraph_Destroy(g), XM_OK, "销毁图");
    return c.Report("AutodiffReverse");
}
