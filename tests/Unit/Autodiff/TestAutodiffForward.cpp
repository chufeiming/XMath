/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestAutodiffForward.cpp
 *  模块:   tests/Unit/Autodiff（L9 自动微分） / 前向模式套件
 *  职责:   L9 前向模式自动微分的导数值、误差界与失败语义断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本套件盯的是"前向形态"的四条可测承诺**：
 *        ① 原函数值与同输入的**非 AD** 求值**逐位相同**（13 篇 §6 锚点 7）；
 *        ② 方向导数与**解析导数**一致（容差来源写明：两条路径的浮点运算次序
 *           不同 ⇒ 差异限于末位舍入）；
 *        ③ **前向与反向逐点一致**（两条独立推导路径的交叉校验）；
 *        ④ 不可微点与未注册算子**显式失败**且**不写出参**。
 *
 *      **L9 的导数自带误差界**（28 篇 D-16）——前向模式的导数出参必须携带误差界，
 *      不得只给点值。当前构型未接入横切-V 的球 / 区间算术 ⇒ 误差界**不可认证**
 *      ⇒ `err` 恒为 `{+inf, +inf}`、`cert` 恒为 `XM_CERT_UNVERIFIED`（03 篇 §3.1
 *      禁止用 0 冒充精确）。
 *
 *      **误差界出参必填**（03 篇 §8 范式 1 第 2 条）——`err` 传 NULL ⇒
 *      `XM_BAD_PARAM`；「可空即表示不要」被消除 ⇒ 调用方要么拿到界，要么拿到
 *      明确的坏参数码（26 篇 V1-001 契约订正）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Autodiff/Forward.h、XMath/Autodiff/Graph.h、
 *           XMath/Autodiff/Reverse.h、XMath/Core/Precision.h、XMath/Core/Status.h
 *  导出:   XmTest_AutodiffForward_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-23  rev2  填入真实断言（前向形态）
 *      2026-10-24  rev3  补「误差界出参**必填**」断言（26 篇 V1-001 契约订正）：
 *                       `XmAdGraph_Evaluate` / `XmAdGraph_Directional` 的 `err` 传
 *                       NULL ⇒ `XM_BAD_PARAM` 且失败不写出参；正常路径 `err` 必被
 *                       写入 {+inf,+inf}。原 3 处"传 NULL"的旧调用点同步改为传
 *                       真实出参（契约收紧后的必然修改，非放宽判据）。
 *      2026-10-24  rev4  **套件返回值改为 `c.Report(...)`**（本文件盒式头"不变量"
 *                       自称的「套件返回 0 ⇒ 全部断言通过」此前**未被兑现**：原为
 *                       `c.Report(...); return 0;` ⇒ 断言失败时进程仍返回 0 ⇒
 *                       ctest 判绿 ⇒ 回归不可机读 ⇒ 改为仓内通用写法
 *                       `return c.Report(...)`（与 Verify / Stats / Symbolic 等
 *                       族同款）⇒ **只改套件收尾，不改任何断言**。
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Autodiff/Forward.h"
#include "XMath/Autodiff/Graph.h"
#include "XMath/Autodiff/HighOrder.h"
#include "XMath/Autodiff/Reverse.h"
#include "XMath/Core/Precision.h"

#include <cmath>
#include <cstring>

extern "C" int XmTest_AutodiffForward_Run(void);

namespace {

/// 输出缓冲的哨兵值（失败路径上必须**原封不动**）
const double kSentinel = -1.2345678901234567e+100;

/// 容差来源：两条路径的浮点运算次序不同（对偶数代数 vs 解析偏导）
/// ⇒ 差异限于末位舍入；64·eps = 64·2^-52 ≈ 1.42e-14，向上取整到 1e-13。
const char kTolSrcTwoPaths[] = "两条独立推导路径（对偶数代数 vs 解析偏导）的浮点运算次序不同 => 差异限于末位"
                               "舍入；容差 = 64*eps = 64*2^-52 ~= 1.42e-14，向上取整到 1e-13";

/**
 * @brief 建一个 f(x, y) = sin(x) * exp(y) + x * y 的图。
 */
XmStatus BuildGraph(XmAdGraph** out, int32_t* xId, int32_t* yId, int32_t* outId)
{
    XmStatus st = XmAdGraph_Create(out);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t n = 0;
    st = XmAdGraph_Input(*out, &n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *xId = n;
    st = XmAdGraph_Input(*out, &n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *yId = n;

    int32_t s = 0;
    int32_t e = 0;
    const int32_t sinArgs[1] = {*xId};
    st = XmAdGraph_Apply(*out, XM_AD_OP_SIN, sinArgs, 1, &s);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int32_t expArgs[1] = {*yId};
    st = XmAdGraph_Apply(*out, XM_AD_OP_EXP, expArgs, 1, &e);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t prod1 = 0;
    const int32_t p1Args[2] = {s, e};
    st = XmAdGraph_Apply(*out, XM_AD_OP_MUL, p1Args, 2, &prod1);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t prod2 = 0;
    const int32_t p2Args[2] = {*xId, *yId};
    st = XmAdGraph_Apply(*out, XM_AD_OP_MUL, p2Args, 2, &prod2);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t sum = 0;
    const int32_t sumArgs[2] = {prod1, prod2};
    st = XmAdGraph_Apply(*out, XM_AD_OP_ADD, sumArgs, 2, &sum);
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

/// 填充一个求值请求
void FillRequest(XmAdEvalRequest* req, const double* inputs, int32_t nInputs, int32_t outNode,
                 const double* dir, int32_t nDir)
{
    req->structSize = static_cast<uint32_t>(sizeof(XmAdEvalRequest));
    req->inputs = inputs;
    req->nInputs = nInputs;
    req->outputNode = outNode;
    req->direction = dir;
    req->nDirection = nDir;
    req->order = 1;
    req->mode = XM_AD_HO_MODE_FORWARD_OVER_FORWARD;
}

} /* namespace */

extern "C" int XmTest_AutodiffForward_Run(void)
{
    xmt::Case c;

    XmAdGraph* g = nullptr;
    int32_t xId = 0;
    int32_t yId = 0;
    int32_t outId = 0;
    c.Status(BuildGraph(&g, &xId, &yId, &outId), XM_OK, "构建 f = sin(x)*exp(y) + x*y 的图");
    if (g == nullptr) {
        c.Report("AutodiffForward");
        return 1;
    }

    const double x = 0.7;
    const double y = -0.3;
    const double inputs[2] = {x, y};

    /* ── 1. 原值：与同输入的非 AD 求值**逐位相同** ────────────────────── */
    {
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId, nullptr, 0);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double out = kSentinel;
        res.out = &out;
        res.outCap = 1;
        XmErrBound err{};
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        c.Status(XmAdGraph_Evaluate(g, &req, &res, &err, &info), XM_OK, "Evaluate 原值");
        c.Check(res.nOut == 1, "Evaluate 写出一个输出");
        const double want = std::sin(x) * std::exp(y) + x * y;
        c.Check(std::memcmp(&out, &want, sizeof(double)) == 0,
                "原值与朴素求值**逐位相同**（AD 不改原求值顺序）");
        /* 误差界：当前构型未接入球 / 区间算术 ⇒ 不可认证 ⇒ +inf / UNVERIFIED */
        c.Check(Xm_IsInf(err.abs) && Xm_IsInf(err.rel), "误差界为 {+inf,+inf}（不可认证，不伪造 0）");
        c.Check(info.cert == XM_CERT_UNVERIFIED, "cert == XM_CERT_UNVERIFIED（不伪造可判定性）");
        c.Check(info.nodeCount > 0, "结果信息带节点计数");
    }

    /* ── 2. 方向导数 vs 解析导数 ───────────────────────────────────────── */
    {
        /* ∂f/∂x = cos(x)*exp(y) + y ；∂f/∂y = sin(x)*exp(y) + x */
        const double wantDx = std::cos(x) * std::exp(y) + y;
        const double wantDy = std::sin(x) * std::exp(y) + x;

        const double dirX[2] = {1.0, 0.0};
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId, dirX, 2);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double jvp = kSentinel;
        res.out = &jvp;
        res.outCap = 1;
        XmErrBound err{};
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        c.Status(XmAdGraph_Directional(g, &req, &res, &err, &info), XM_OK, "Directional 沿 x 方向");
        c.Rel("方向导数 (1,0) == 解析 ∂f/∂x", jvp, wantDx, 1.0e-13, kTolSrcTwoPaths);

        /* 保留 x 方向的方向导数：与反向梯度做交叉校验时必须用 x 方向的那一个 */
        const double jvpX = jvp;

        const double dirY[2] = {0.0, 1.0};
        FillRequest(&req, inputs, 2, outId, dirY, 2);
        res.out = &jvp;
        res.nOut = 0;
        c.Status(XmAdGraph_Directional(g, &req, &res, &err, &info), XM_OK, "Directional 沿 y 方向");
        c.Rel("方向导数 (0,1) == 解析 ∂f/∂y", jvp, wantDy, 1.0e-13, kTolSrcTwoPaths);

        /* 前向与反向**逐点一致**（两条独立推导路径的交叉校验） */
        XmAdEvalRequest greq{};
        FillRequest(&greq, inputs, 2, outId, nullptr, 0);
        XmAdEvalResult gres{};
        gres.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double grad[2] = {kSentinel, kSentinel};
        gres.out = grad;
        gres.outCap = 2;
        XmAdResultInfo ginfo{};
        ginfo.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        c.Status(XmAdGraph_Gradient(g, &greq, &gres, &err, &ginfo), XM_OK, "Gradient 求梯度");
        c.Rel("前向 ∂f/∂x 与反向 ∂f/∂x 一致", jvpX, grad[0], 1.0e-13, kTolSrcTwoPaths);
        c.Rel("反向 ∂f/∂x == 解析值", grad[0], wantDx, 1.0e-13, kTolSrcTwoPaths);
        c.Rel("反向 ∂f/∂y == 解析值", grad[1], wantDy, 1.0e-13, kTolSrcTwoPaths);
    }

    /* ── 3. 逐位可复现：同一输入重复 100 次 ⇒ 逐位相同 ─────────────────── */
    {
        const double dir[2] = {1.0, 0.0};
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId, dir, 2);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double first = 0.0;
        bool allSame = true;
        for (int i = 0; i < 100; ++i) {
            double jvp = 0.0;
            res.out = &jvp;
            res.outCap = 1;
            res.nOut = 0;
            XmErrBound err{};
            XmAdResultInfo info{};
            info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
            if (!XM_SUCCEEDED(XmAdGraph_Directional(g, &req, &res, &err, &info))) {
                allSame = false;
                break;
            }
            if (i == 0) {
                first = jvp;
            } else if (std::memcmp(&jvp, &first, sizeof(double)) != 0) {
                allSame = false;
                break;
            }
        }
        c.Check(allSame, "同输入重复 100 次求值 ⇒ 结果逐位相同（memcmp 级）");
    }

    /* ── 4. 不可微点：显式失败且**不写出参** ───────────────────────────── */
    {
        /* g2 = |x|，在 x = 0 处导数不存在 */
        XmAdGraph* g2 = nullptr;
        int32_t x2 = 0;
        int32_t absId = 0;
        c.Status(XmAdGraph_Create(&g2), XM_OK, "建图（abs）");
        c.Status(XmAdGraph_Input(g2, &x2), XM_OK, "abs：建输入节点");
        const int32_t absArgs[1] = {x2};
        c.Status(XmAdGraph_Apply(g2, XM_AD_OP_ABS, absArgs, 1, &absId), XM_OK, "abs：建算子节点");
        c.Status(XmAdGraph_Output(g2, absId), XM_OK, "abs：标记输出");
        c.Status(XmAdGraph_Finalize(g2), XM_OK, "abs：终结化");

        const double zero[1] = {0.0};
        const double dir[1] = {1.0};
        XmAdEvalRequest req{};
        FillRequest(&req, zero, 1, absId, dir, 1);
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
        c.Status(XmAdGraph_Directional(g2, &req, &res, &err, &info), XM_DOMAIN,
                 "abs(0) 的方向导数 ⇒ XM_DOMAIN（导数不存在）");
        c.Check(out == kSentinel, "abs(0) 失败时**不写**输出（哨兵值保持）");
        c.Check(err.abs == 0.0 && err.rel == 0.0, "abs(0) 失败时**不写**误差界");
        c.Check(info.cert == XM_CERT_EXACT, "abs(0) 失败时**不写**结果信息");
        c.Status(XmAdGraph_Destroy(g2), XM_OK, "销毁 abs 图");
    }

    /* ── 5. 未注册算子：显式失败（禁止返回 0 导数） ─────────────────────── */
    {
        XmAdRegistry* reg = nullptr;
        c.Status(XmAutodiff_CreateRegistry(&reg), XM_OK, "建注册表");
        c.Status(XmAutodiff_UnregisterRule(reg, XM_AD_OP_SIN, XM_AD_TIER_F64), XM_OK,
                 "注销 SIN 的 f64 规则（制造未注册）");

        XmAdGraph* g3 = nullptr;
        int32_t in3 = 0;
        int32_t sinId = 0;
        c.Status(XmAdGraph_Create(&g3), XM_OK, "建图（未注册算子）");
        c.Status(XmAdGraph_SetRegistry(g3, reg), XM_OK, "图绑定自定义注册表");
        c.Status(XmAdGraph_Input(g3, &in3), XM_OK, "建输入节点");
        const int32_t sinArgs[1] = {in3};
        c.Status(XmAdGraph_Apply(g3, XM_AD_OP_SIN, sinArgs, 1, &sinId), XM_OK, "建 SIN 节点");
        c.Status(XmAdGraph_Output(g3, sinId), XM_OK, "标记输出");
        c.Status(XmAdGraph_Finalize(g3), XM_OK, "终结化");

        const double in[1] = {0.5};
        const double dir[1] = {1.0};
        XmAdEvalRequest req{};
        FillRequest(&req, in, 1, sinId, dir, 1);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double out = kSentinel;
        res.out = &out;
        res.outCap = 1;
        XmErrBound err{};
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        c.Status(XmAdGraph_Directional(g3, &req, &res, &err, &info), XM_AD_UNREGISTERED,
                 "未注册的 SIN ⇒ XM_AD_UNREGISTERED（显式失败，禁止 0 导数）");
        c.Check(out == kSentinel, "未注册算子失败时**不写**输出");
        c.Status(XmAdGraph_Destroy(g3), XM_OK, "销毁图");
        c.Status(XmAutodiff_DestroyRegistry(reg), XM_OK, "销毁注册表");
    }

    /* ── 6. 图的负路径 ─────────────────────────────────────────────────── */
    {
        XmAdGraph* g4 = nullptr;
        c.Status(XmAdGraph_Create(&g4), XM_OK, "建图（负路径）");
        int32_t nid = 0;
        c.Status(XmAdGraph_Input(g4, &nid), XM_OK, "建输入节点");
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, nid, nullptr, 0);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double out = kSentinel;
        res.out = &out;
        res.outCap = 1;
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        XmErrBound err{};
        c.Status(XmAdGraph_Evaluate(g4, &req, &res, &err, &info), XM_INVALID_STATE,
                 "未终结化的图求值 ⇒ XM_INVALID_STATE");

        /* 终结化后再改结构 ⇒ XM_INVALID_STATE */
        c.Status(XmAdGraph_Finalize(g4), XM_OK, "终结化");
        c.Status(XmAdGraph_Finalize(g4), XM_OK, "终结化是幂等的");
        c.Status(XmAdGraph_Input(g4, &nid), XM_INVALID_STATE, "终结化后再加节点 ⇒ XM_INVALID_STATE");
        c.Status(XmAdGraph_SetRegistry(g4, nullptr), XM_INVALID_STATE,
                 "终结化后再换注册表 ⇒ XM_INVALID_STATE");
        c.Status(XmAdGraph_Output(g4, nid), XM_INVALID_STATE, "终结化后再标记输出 ⇒ XM_INVALID_STATE");

        /* 元数越界 / 入边越界 ⇒ BAD_PARAM */
        XmAdGraph* g5 = nullptr;
        c.Status(XmAdGraph_Create(&g5), XM_OK, "建图（元数校验）");
        int32_t n5 = 0;
        c.Status(XmAdGraph_Input(g5, &n5), XM_OK, "建输入节点");
        const int32_t badArgs[2] = {n5, n5};
        c.Status(XmAdGraph_Apply(g5, XM_AD_OP_ADD, badArgs, 1, &n5), XM_BAD_PARAM,
                 "ADD 的元数给 1 ⇒ BAD_PARAM");
        const int32_t oobArgs[1] = {999};
        c.Status(XmAdGraph_Apply(g5, XM_AD_OP_SIN, oobArgs, 1, &n5), XM_BAD_PARAM,
                 "入边编号越界 ⇒ BAD_PARAM");
    const int32_t sentinelArgs[1] = {n5};
    c.Status(XmAdGraph_Apply(g5, XM_AD_OP_UNKNOWN, sentinelArgs, 1, &n5), XM_BAD_PARAM,
             "非法算子号（哨兵）⇒ BAD_PARAM（不是算子）");
        const double nanValue = std::nan("");
        c.Status(XmAdGraph_Constant(g5, nanValue, &n5), XM_BAD_PARAM,
                 "NaN 常量 ⇒ BAD_PARAM（03 篇 §5.1）");
        c.Status(XmAdGraph_Destroy(g5), XM_OK, "销毁图");
        c.Status(XmAdGraph_Destroy(g4), XM_OK, "销毁图");
    }

    /* ── 7. 两段式：容量不足 ⇒ XM_OVERFLOW 并写需求数 ──────────────────── */
    {
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId, nullptr, 0);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double out = kSentinel;
        res.out = &out;
        res.outCap = 0;
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        XmErrBound err{};
        c.Status(XmAdGraph_Evaluate(g, &req, &res, &err, &info), XM_OVERFLOW,
                 "输出缓冲容量不足 ⇒ XM_OVERFLOW");
        c.Check(res.nOut == 1, "XM_OVERFLOW 时写入需求数（调用方扩容是它唯一的下一步）");
        c.Check(out == kSentinel, "XM_OVERFLOW 不改写输出缓冲内容");
        c.Check(err.abs == 0.0 && err.rel == 0.0, "XM_OVERFLOW 不写误差界（失败不写出参）");
    }

    /* ── 8. 分支敏感算子：置位 BRANCH_DEPENDENT 并记分支次数 ───────────── */
    {
        XmAdGraph* g6 = nullptr;
        int32_t in6 = 0;
        int32_t mx = 0;
        c.Status(XmAdGraph_Create(&g6), XM_OK, "建图（max）");
        c.Status(XmAdGraph_Input(g6, &in6), XM_OK, "建输入节点");
        int32_t cstId = 0;
        c.Status(XmAdGraph_Constant(g6, 0.5, &cstId), XM_OK, "建常量节点");
        const int32_t mxArgs[2] = {in6, cstId};
        c.Status(XmAdGraph_Apply(g6, XM_AD_OP_MAX, mxArgs, 2, &mx), XM_OK, "建 MAX 节点");
        c.Status(XmAdGraph_Output(g6, mx), XM_OK, "标记输出");
        c.Status(XmAdGraph_Finalize(g6), XM_OK, "终结化");

        const double in6v[1] = {0.7};
        const double dir6[1] = {1.0};
        XmAdEvalRequest req{};
        FillRequest(&req, in6v, 1, mx, dir6, 1);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double out = kSentinel;
        res.out = &out;
        res.outCap = 1;
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        XmErrBound err{};
        c.Status(XmAdGraph_Directional(g6, &req, &res, &err, &info), XM_OK, "max 的方向导数");
        c.Check((info.flags & XM_AD_FLAG_BRANCH_DEPENDENT) != 0u,
                "分支敏感算子 ⇒ 置位 XM_AD_FLAG_BRANCH_DEPENDENT");
        c.Check(info.branchTaken > 0, "分支敏感算子 ⇒ branchTaken > 0");
        c.Check(out == 1.0, "max(0.7, 0.5) 的方向导数 = 1（取 a 分支）");
        c.Status(XmAdGraph_Destroy(g6), XM_OK, "销毁图");
    }

    /* ── 9. 误差界出参**必填**（26 篇 V1-001 契约订正）──────────────────── */
    /* 03 篇 §8 范式 1 第 2 条：「误差界出参必填，不允许『可空即表示不要』」⇒
     * 传 NULL ⇒ `XM_BAD_PARAM`；失败路径**不写**任何出参（22 篇 §3.1）。 */
    {
        const double dir9[2] = {1.0, 0.0};
        XmAdEvalRequest req{};
        FillRequest(&req, inputs, 2, outId, dir9, 2);
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        double out = kSentinel;
        res.out = &out;
        res.outCap = 1;
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));

        c.Status(XmAdGraph_Evaluate(g, &req, &res, nullptr, &info), XM_BAD_PARAM,
                 "Evaluate 的 err 传 NULL ⇒ XM_BAD_PARAM（误差界出参必填）");
        c.Check(out == kSentinel, "err 为 NULL 的失败路径**不写**输出（Evaluate）");
        c.Check(res.nOut == 0, "err 为 NULL 的失败路径**不写**输出描述（Evaluate）");

        c.Status(XmAdGraph_Directional(g, &req, &res, nullptr, &info), XM_BAD_PARAM,
                 "Directional 的 err 传 NULL ⇒ XM_BAD_PARAM（误差界出参必填）");
        c.Check(out == kSentinel, "err 为 NULL 的失败路径**不写**输出（Directional）");
        c.Check(res.nOut == 0, "err 为 NULL 的失败路径**不写**输出描述（Directional）");

        /* 正常路径：`err` **必被写入**（不可认证 ⇒ {+inf,+inf}）⇒ "可空即表示不要"
         * 的形态在契约上已消除：调用方要么拿到界，要么拿到明确的坏参数码。 */
        XmErrBound err{};
        c.Status(XmAdGraph_Evaluate(g, &req, &res, &err, &info), XM_OK,
                 "Evaluate 正常路径（err 非 NULL）");
        c.Check(Xm_IsInf(err.abs) && Xm_IsInf(err.rel),
                "Evaluate 成功时**必写**误差界 {+inf,+inf}（不可认证，不伪造 0）");
    }

    c.Status(XmAdGraph_Destroy(g), XM_OK, "销毁图");
    return c.Report("AutodiffForward");
}
