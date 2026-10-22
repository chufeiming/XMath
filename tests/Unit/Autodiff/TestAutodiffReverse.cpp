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
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Autodiff/Graph.h、XMath/Autodiff/HighOrder.h、
 *           XMath/Autodiff/Reverse.h、XMath/Autodiff/TapeFree.h、
 *           XMath/Core/Precision.h、XMath/Core/Status.h
 *  导出:   XmTest_AutodiffReverse_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-23  rev2  填入真实断言（反向形态与高阶）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Autodiff/Graph.h"
#include "XMath/Autodiff/HighOrder.h"
#include "XMath/Autodiff/Reverse.h"
#include "XMath/Autodiff/TapeFree.h"
#include "XMath/Core/Precision.h"

#include <cmath>
#include <cstring>

extern "C" int XmTest_AutodiffReverse_Run(void);

namespace {

/// 输出缓冲的哨兵值（失败路径上必须**原封不动**）
const double kSentinel = -1.2345678901234567e+100;

/// 容差来源：AD 路径与解析式的浮点运算次序不同 ⇒ 差异限于末位舍入。
const char kTolSrcTwoPaths[] = "AD 路径与解析式的浮点运算次序不同 => 差异限于末位舍入；"
                               "容差 = 64*eps = 64*2^-52 ~= 1.42e-14，向上取整到 1e-13";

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
        c.Status(XmAdGraph_HigherOrder(g, &req, &res, &err, &info), XM_UNSUPPORTED,
                 "泰勒模式（k>=4）⇒ XM_UNSUPPORTED（本构型未编进来）");

        req.mode = XM_AD_HO_MODE_HESSIAN_VECTOR;
        req.order = 3;
        c.Status(XmAdGraph_HigherOrder(g, &req, &res, &err, &info), XM_UNSUPPORTED,
                 "order >= 4 ⇒ XM_UNSUPPORTED（当前只实现 k = 2）");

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
        c.Status(XmAdGraph_Gradient(g, &req, &res, nullptr, &info), XM_BAD_PARAM,
                 "nInputs 与图的输入节点数不符 ⇒ BAD_PARAM");
        c.Check(out == kSentinel, "参数错误时**不写**输出");

        /* 结构大小不匹配 ⇒ BAD_PARAM */
        req = XmAdEvalRequest{};
        FillRequest(&req, inputs, 2, outId);
        req.structSize = 3u;
        c.Status(XmAdGraph_Gradient(g, &req, &res, nullptr, &info), XM_BAD_PARAM,
                 "structSize 不匹配 ⇒ BAD_PARAM");

        /* 输出缓冲容量不足 ⇒ XM_OVERFLOW 并写需求数 */
        req = XmAdEvalRequest{};
        FillRequest(&req, inputs, 2, outId);
        res.outCap = 1;
        res.nOut = 0;
        c.Status(XmAdGraph_Gradient(g, &req, &res, nullptr, &info), XM_OVERFLOW,
                 "梯度缓冲容量不足 ⇒ XM_OVERFLOW");
        c.Check(res.nOut == 2, "XM_OVERFLOW 写入需求数（梯度分量数）");
    }

    c.Status(XmAdGraph_Destroy(g), XM_OK, "销毁图");
    c.Report("AutodiffReverse");
    return 0;
}
