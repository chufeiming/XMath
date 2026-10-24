/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestAutodiffAllocFailure.cpp
 *  模块:   tests/Unit/Autodiff（L9 自动微分） / 分配失败套件
 *  职责:   L9 的「分配失败 ⇒ XM_OOM 且不写出参」与「有界元数 ⇒ 零堆分配」断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本套件盯的是 25 篇 §3 的那条契约**：「分配失败必须被处理：`XM_OOM` 是
 *      正常返回码，不是异常（异常已禁）」。rev2 之前 L9 用标准库动态容器 ⇒ 分配失败
 *      走 `std::terminate`（**进程终止**）⇒ 与契约直接冲突；rev3 起一律经 Core 的
 *      分配原语（`XmMem_Alloc`）申请并**显式判 NULL** ⇒ 失败返回 `XM_OOM`（13 篇 §4.11）。
 *
 *      **R2 怎么造出"分配失败"**：库内堆内存一律走 `XmMem_Alloc`（分配器**可注入**）
 *      ⇒ 本套件用 `XmMem_SetAllocator` 注入一个按策略失败的分配器。⚠ **分配器是进程级
 *      写** ⇒ 本套件**不得并行**执行（`xmath_tests` 单进程串行跑套件 ⇒ 符合），且
 *      **必须还原**（用 RAII 守卫，不用裸 `if`）。策略开关放在**调用方的栈上**、经
 *      `user` 传给分配器 ⇒ **无文件作用域可变状态**（22 篇 §5）。
 *
 *      **R3 失败不写出参怎么验**：调用前把出参**逐字节**填成哨兵模式（`0xA5` 交替
 *      ⇒ 与"全 0"可区分，能分辨"写了 0"与"根本没写"），调用后 `memcmp` 逐字节比对 ⇒
 *      出参**一个字节都没被改动**（22 篇 §3.1）。
 *
 *      **R4 路线 ① 的上界写成可执行断言**：`kStackArgc = 8`（栈上暂存缓冲的容量）
 *      必须 ≥ **全部有界元数算子**的最大元数 ⇒ 枚举全部算子的元数区间（唯一公式源
 *      `OpArity`），取**有界**者的最大值，断言 ≤ `kStackArgc` ⇒ 有界元数算子
 *      **零堆分配** ⇒ 分配失败**不可达**（13 篇 §4.11 的 ① 路线）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、Autodiff/Internal/GraphInternal.h、
 *           Autodiff/Internal/Ops.h、XMath/Autodiff/Forward.h、XMath/Autodiff/Graph.h、
 *           XMath/Autodiff/HighOrder.h、XMath/Autodiff/Registry.h、
 *           XMath/Autodiff/Reverse.h、XMath/Autodiff/TapeFree.h、XMath/Core/Mem.h、
 *           XMath/Core/Precision.h、XMath/Core/Status.h
 *  导出:   XmTest_AutodiffAllocFailure_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）；**不得并行**（`XmMem_SetAllocator` 是进程级写）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（分配失败路径 + 有界元数上界的在册断言）
 *      2026-10-24  rev2  **套件返回值改为 `c.Report(...)`**（本文件盒式头"不变量"
 *                       自称的「套件返回 0 ⇒ 全部断言通过」此前**未被兑现**：原为
 *                       `c.Report(...); return 0;` ⇒ 断言失败时进程仍返回 0 ⇒
 *                       ctest 判绿 ⇒ 回归不可机读 ⇒ 改为仓内通用写法
 *                       `return c.Report(...)`（与 Verify / Stats / Symbolic 等
 *                       族同款）⇒ **只改套件收尾，不改任何断言**。
 *============================================================================*/
#include "Framework/Case.h"

#include "Autodiff/Internal/GraphInternal.h"
#include "Autodiff/Internal/Ops.h"

#include "XMath/Autodiff/Forward.h"
#include "XMath/Autodiff/Graph.h"
#include "XMath/Autodiff/HighOrder.h"
#include "XMath/Autodiff/Registry.h"
#include "XMath/Autodiff/Reverse.h"
#include "XMath/Autodiff/TapeFree.h"
#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>

extern "C" int XmTest_AutodiffAllocFailure_Run(void);

namespace {

/* ── 分配器注入 ─────────────────────────────────────────────────────────────
 * 策略开关放在**调用方的栈上**、经 `user` 传给分配器 ⇒ 无文件作用域可变状态（22 篇 §5）。
 */

/// 注入分配器的行为策略
struct AllocPolicy {
    bool   failAll;   ///< true = 任何分配都失败
    size_t failAbove; ///< > 此字节数的分配失败（`failAll` 为 false 时生效）
};

/// 注入的分配器：释放路径（size == 0）**照常放行**，否则按策略放行 / 失败
/// @note 释放必须放行：否则失败路径上"释放已分配的块"会变成泄漏（ASan 当场判红）。
/// @note 重分配（ptr != NULL 且 size > 0）走 `std::realloc`：失败时**原块保持有效**
///       （这正是 `XmMem_Realloc` 的契约）。
void* TestAlloc(void* ptr, size_t size, void* user)
{
    const AllocPolicy* pol = static_cast<const AllocPolicy*>(user);
    if (size == 0u) {
        std::free(ptr); /* 释放路径照常放行（默认分配器也是 malloc 家族） */
        return nullptr;
    }
    if ((pol != nullptr) && (pol->failAll || (size > pol->failAbove))) {
        return nullptr; /* 分配失败 ⇒ XmMem_Alloc / XmMem_Realloc 返回 XM_OOM */
    }
    if (ptr != nullptr) {
        return std::realloc(ptr, size);
    }
    return std::malloc(size);
}

/// 分配器守卫：RAII ⇒ 离开作用域必还原（`XmMem_SetAllocator` 是进程级写）
class AllocGuard {
public:
    explicit AllocGuard(AllocPolicy& policy) : policy_(&policy)
    {
        XmMem_SetAllocator(&TestAlloc, policy_);
    }
    ~AllocGuard()
    {
        XmMem_SetAllocator(nullptr, nullptr); /* 还原默认分配器（并清掉 user 上下文） */
    }
    AllocGuard(const AllocGuard&) = delete;
    AllocGuard& operator=(const AllocGuard&) = delete;

private:
    AllocPolicy* policy_;
};

/* ── 哨兵与逐字节比对 ───────────────────────────────────────────────────── */

/// 出参的哨兵字节模式：`0xA5` 交替 ⇒ 与"全 0"可区分（能分辨"写了 0"与"根本没写"）
const unsigned char kSentinelByte = 0xA5u;

/// 把一块内存**逐字节**填成哨兵模式
void FillSentinel(void* dst, size_t bytes)
{
    std::memset(dst, static_cast<int>(kSentinelByte), bytes);
}

/// 两块内存是否逐字节相同
bool SameBytes(const void* a, const void* b, size_t bytes)
{
    return std::memcmp(a, b, bytes) == 0;
}

/// 准备 `XmAdEvalResult`：`structSize` / `out` / `outCap` 是**入参**（须合法），
/// `nOut` 是**输出字段** ⇒ 填成哨兵（非 0 ⇒ 可与"写了 0"区分）
void PrepareResult(XmAdEvalResult* res, double* out, int32_t cap)
{
    res->structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
    res->out = out;
    res->outCap = cap;
    res->nOut = static_cast<int32_t>(0x5A5A5A5A);
}

/// 准备 `XmErrBound`：两个分量都是**输出字段** ⇒ 整块填哨兵
void PrepareErrBound(XmErrBound* err)
{
    FillSentinel(err, sizeof(XmErrBound));
}

/// 准备 `XmAdResultInfo`：`structSize` 是**入参**（须合法），其余字段全是**输出**
/// ⇒ 整块填哨兵后再回填 `structSize`
void PrepareResultInfo(XmAdResultInfo* info)
{
    FillSentinel(info, sizeof(XmAdResultInfo));
    info->structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
}

/// 准备 `XmAdEvalRequest`：填 `structSize` 与本次用到的字段
void PrepareRequest(XmAdEvalRequest* req, const double* inputs, int32_t nInputs,
                    const double* direction, int32_t nDirection, int32_t outputNode, int32_t order,
                    int32_t mode)
{
    req->structSize = static_cast<uint32_t>(sizeof(XmAdEvalRequest));
    req->inputs = inputs;
    req->nInputs = nInputs;
    req->outputNode = outputNode;
    req->direction = direction;
    req->nDirection = nDirection;
    req->order = order;
    req->mode = mode;
}

/**
 * @brief 调一次求值入口 ⇒ 断言返回 `XM_OOM` ⇒ 断言出参**逐字节**未被改动。
 * @param[in,out] c         用例台账。
 * @param[in]     call       求值调用（无参可调用对象）。
 * @param[in]     res        求值输出描述（调用前已填好入参与哨兵）。
 * @param[in]     err        误差界（调用前已填哨兵）。
 * @param[in]     info       结果信息（调用前已填哨兵）。
 * @param[in]     outSnapshot 输出缓冲的调用前快照。
 * @param[in]     outBytes    输出缓冲的字节数。
 * @param[in]     what        失败文本（描述被测入口）。
 */
template <class Call>
void ExpectOomUntouched(xmt::Case& c, Call call, XmAdEvalResult* res, XmErrBound* err,
                        XmAdResultInfo* info, const void* outSnapshot, size_t outBytes,
                        const char* what)
{
    unsigned char resSnap[sizeof(XmAdEvalResult)];
    std::memcpy(resSnap, res, sizeof resSnap);
    unsigned char errSnap[sizeof(XmErrBound)];
    std::memcpy(errSnap, err, sizeof errSnap);
    unsigned char infoSnap[sizeof(XmAdResultInfo)];
    std::memcpy(infoSnap, info, sizeof infoSnap);

    const XmStatus st = call();

    c.Status(st, XM_OOM, what);
    c.Check(SameBytes(resSnap, res, sizeof resSnap), "XM_OOM 时 XmAdEvalResult 逐字节未被改动");
    c.Check(SameBytes(errSnap, err, sizeof errSnap), "XM_OOM 时 XmErrBound 逐字节未被改动");
    c.Check(SameBytes(infoSnap, info, sizeof infoSnap), "XM_OOM 时 XmAdResultInfo 逐字节未被改动");
    c.Check(SameBytes(outSnapshot, res->out, outBytes), "XM_OOM 时输出缓冲逐字节未被改动");
}

/* ── 图构造 ─────────────────────────────────────────────────────────────── */

/// 测试用的图：f(x, y) = x * y（两个输入节点 + 一个 MUL 节点）
struct MulGraph {
    XmAdGraph* g;   ///< 图实例
    int32_t xId;    ///< 输入节点 x
    int32_t yId;    ///< 输入节点 y
    int32_t prodId; ///< MUL 节点（被标记的输出）
};

/// 建 f(x, y) = x * y 的图（**默认分配器**下建 ⇒ 注入失败分配器时图仍可用）
XmStatus BuildMulGraph(MulGraph* out)
{
    out->g = nullptr;
    out->xId = 0;
    out->yId = 0;
    out->prodId = 0;
    XmStatus st = XmAdGraph_Create(&out->g);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmAdGraph_Input(out->g, &out->xId);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmAdGraph_Input(out->g, &out->yId);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int32_t args[2] = {out->xId, out->yId};
    st = XmAdGraph_Apply(out->g, XM_AD_OP_MUL, args, 2, &out->prodId);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmAdGraph_Output(out->g, out->prodId);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return XmAdGraph_Finalize(out->g);
}

/// SUM 节点的元数（**超出栈容量 `kStackArgc = 8`** ⇒ 规则侧暂存必须走堆分配）
constexpr int32_t kSumArity = 16;

/// 建一个"元数 16 的 SUM 节点"的图
/// @note 暂存缓冲 = 16 × 8 = **128 字节**；阈值分配器放行小块、拒绝大块 ⇒
///       可把"暂存分配失败"与"求值缓冲分配失败"分开。
/// @note **不**终结化 ⇒ 调用方可先 `XmAdGraph_SetRegistry` 绑定注册表再终结化
///       （注册表绑定是**终结化前**的操作，13 篇 §5.1 的事务边界）。
XmStatus BuildSumGraph(XmAdGraph** out, int32_t* sumId)
{
    XmStatus st = XmAdGraph_Create(out);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t inId = 0;
    st = XmAdGraph_Input(*out, &inId);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int32_t args[kSumArity];
    for (int32_t i = 0; i < kSumArity; ++i) {
        args[i] = inId;
    }
    st = XmAdGraph_Apply(*out, XM_AD_OP_SUM, args, kSumArity, sumId);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmAdGraph_Output(*out, *sumId);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return XM_OK;
}

} /* namespace */

extern "C" int XmTest_AutodiffAllocFailure_Run(void)
{
    xmt::Case c;

    const double inputs[2] = {2.0, 3.0};
    const double direction[2] = {1.0, 1.0};

    /* ── 1. 建图（**默认分配器**下建 ⇒ 注入失败分配器时图仍可用） ────────── */
    MulGraph mg{};
    c.Status(BuildMulGraph(&mg), XM_OK, "建图 f(x,y)=x*y（默认分配器）");

    /* ── 2. 注入"任何分配都失败"的分配器 ⇒ 六个求值入口 ⇒ XM_OOM ────────── */
    {
        AllocPolicy policy{true, static_cast<size_t>(-1)};
        AllocGuard guard(policy);

        /* 2.1 原值求值 */
        {
            double out[4];
            FillSentinel(out, sizeof out);
            unsigned char outSnap[sizeof out];
            std::memcpy(outSnap, out, sizeof outSnap);
            XmAdEvalResult res{};
            PrepareResult(&res, out, 4);
            XmErrBound err{};
            PrepareErrBound(&err);
            XmAdResultInfo info{};
            PrepareResultInfo(&info);
            XmAdEvalRequest req{};
            PrepareRequest(&req, inputs, 2, nullptr, 0, mg.prodId, 1, 0);
            ExpectOomUntouched(
                c, [&]() { return XmAdGraph_Evaluate(mg.g, &req, &res, &err, &info); }, &res, &err,
                &info, outSnap, sizeof outSnap, "分配失败 ⇒ XmAdGraph_Evaluate 返回 XM_OOM");
        }

        /* 2.2 前向形态（方向导数） */
        {
            double out[4];
            FillSentinel(out, sizeof out);
            unsigned char outSnap[sizeof out];
            std::memcpy(outSnap, out, sizeof outSnap);
            XmAdEvalResult res{};
            PrepareResult(&res, out, 4);
            XmErrBound err{};
            PrepareErrBound(&err);
            XmAdResultInfo info{};
            PrepareResultInfo(&info);
            XmAdEvalRequest req{};
            PrepareRequest(&req, inputs, 2, direction, 2, mg.prodId, 1, 0);
            ExpectOomUntouched(
                c, [&]() { return XmAdGraph_Directional(mg.g, &req, &res, &err, &info); }, &res, &err,
                &info, outSnap, sizeof outSnap, "分配失败 ⇒ XmAdGraph_Directional 返回 XM_OOM");
        }

        /* 2.3 反向形态（tape 驻留） */
        {
            double out[4];
            FillSentinel(out, sizeof out);
            unsigned char outSnap[sizeof out];
            std::memcpy(outSnap, out, sizeof outSnap);
            XmAdEvalResult res{};
            PrepareResult(&res, out, 4);
            XmErrBound err{};
            PrepareErrBound(&err);
            XmAdResultInfo info{};
            PrepareResultInfo(&info);
            XmAdEvalRequest req{};
            PrepareRequest(&req, inputs, 2, nullptr, 0, mg.prodId, 1, 0);
            ExpectOomUntouched(
                c, [&]() { return XmAdGraph_Gradient(mg.g, &req, &res, &err, &info); }, &res, &err,
                &info, outSnap, sizeof outSnap, "分配失败 ⇒ XmAdGraph_Gradient 返回 XM_OOM");
        }

        /* 2.4 tape-free 反向形态（原值不驻留） */
        {
            double out[4];
            FillSentinel(out, sizeof out);
            unsigned char outSnap[sizeof out];
            std::memcpy(outSnap, out, sizeof outSnap);
            XmAdEvalResult res{};
            PrepareResult(&res, out, 4);
            XmErrBound err{};
            PrepareErrBound(&err);
            XmAdResultInfo info{};
            PrepareResultInfo(&info);
            XmAdEvalRequest req{};
            PrepareRequest(&req, inputs, 2, nullptr, 0, mg.prodId, 1, 0);
            ExpectOomUntouched(
                c, [&]() { return XmAdGraph_GradientRecompute(mg.g, &req, &res, &err, &info); }, &res,
                &err, &info, outSnap, sizeof outSnap,
                "分配失败 ⇒ XmAdGraph_GradientRecompute 返回 XM_OOM");
        }

        /* 2.5 完整 Hessian（n × n） */
        {
            double out[4];
            FillSentinel(out, sizeof out);
            unsigned char outSnap[sizeof out];
            std::memcpy(outSnap, out, sizeof outSnap);
            XmAdEvalResult res{};
            PrepareResult(&res, out, 4);
            XmErrBound err{};
            PrepareErrBound(&err);
            XmAdResultInfo info{};
            PrepareResultInfo(&info);
            XmAdEvalRequest req{};
            PrepareRequest(&req, inputs, 2, nullptr, 0, mg.prodId, 2,
                           static_cast<int32_t>(XM_AD_HO_MODE_HESSIAN_VECTOR));
            ExpectOomUntouched(
                c, [&]() { return XmAdGraph_Hessian(mg.g, &req, &res, &err, &info); }, &res, &err,
                &info, outSnap, sizeof outSnap, "分配失败 ⇒ XmAdGraph_Hessian 返回 XM_OOM");
        }

        /* 2.6 按模式求高阶导数（Hessian-向量积） */
        {
            double out[4];
            FillSentinel(out, sizeof out);
            unsigned char outSnap[sizeof out];
            std::memcpy(outSnap, out, sizeof outSnap);
            XmAdEvalResult res{};
            PrepareResult(&res, out, 4);
            XmErrBound err{};
            PrepareErrBound(&err);
            XmAdResultInfo info{};
            PrepareResultInfo(&info);
            XmAdEvalRequest req{};
            PrepareRequest(&req, inputs, 2, direction, 2, mg.prodId, 2,
                           static_cast<int32_t>(XM_AD_HO_MODE_HESSIAN_VECTOR));
            ExpectOomUntouched(
                c, [&]() { return XmAdGraph_HigherOrder(mg.g, &req, &res, &err, &info); }, &res, &err,
                &info, outSnap, sizeof outSnap, "分配失败 ⇒ XmAdGraph_HigherOrder 返回 XM_OOM");
        }
    }

    /* ── 3. 还原分配器 ⇒ 同一调用重新成功 ⇒ 证明失败**确由分配造成** ──────── */
    {
        double out[4];
        XmAdEvalResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
        res.out = out;
        res.outCap = 4;
        XmErrBound err{};
        XmAdResultInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
        XmAdEvalRequest req{};
        PrepareRequest(&req, inputs, 2, nullptr, 0, mg.prodId, 1, 0);
        c.Status(XmAdGraph_Evaluate(mg.g, &req, &res, &err, &info), XM_OK,
                 "还原分配器后 XmAdGraph_Evaluate 重新返回 XM_OK");
        c.Check(res.nOut == 1, "求值写出 1 个输出（nOut）");
        c.Ulp("x*y = 2*3 = 6（逐位）", out[0], 6.0, 0.0);
    }

    /* ── 4. 图 / 注册表的**创建**路径的分配失败 ⇒ XM_OOM 且不写出参 ──────── */
    {
        AllocPolicy policy{true, static_cast<size_t>(-1)};
        AllocGuard guard(policy);
        XmAdGraph* g = nullptr;
        c.Status(XmAdGraph_Create(&g), XM_OOM, "分配失败 ⇒ XmAdGraph_Create 返回 XM_OOM");
        c.Check(g == nullptr, "XM_OOM 时 XmAdGraph_Create 不写出参");
        XmAdRegistry* reg = nullptr;
        c.Status(XmAutodiff_CreateRegistry(&reg), XM_OOM,
                 "分配失败 ⇒ XmAutodiff_CreateRegistry 返回 XM_OOM");
        c.Check(reg == nullptr, "XM_OOM 时 XmAutodiff_CreateRegistry 不写出参");
    }

    /* ── 5. 图**变更**入口的分配失败 ⇒ XM_OOM 且图完全不变 ──────────────── */
    {
        /* 5.1 空图：追加常量 / 输入节点 ⇒ 节点数组扩容失败 */
        XmAdGraph* g1 = nullptr;
        c.Status(XmAdGraph_Create(&g1), XM_OK, "建空图（默认分配器）");
        {
            AllocPolicy policy{true, static_cast<size_t>(-1)};
            AllocGuard guard(policy);
            int32_t id = 0;
            c.Status(XmAdGraph_Constant(g1, 1.0, &id), XM_OOM,
                     "分配失败 ⇒ XmAdGraph_Constant 返回 XM_OOM");
            c.Status(XmAdGraph_Input(g1, &id), XM_OOM,
                     "分配失败 ⇒ XmAdGraph_Input 返回 XM_OOM");
        }
        /* 图**完全不变**（节点创建是原子的，13 篇 §5.1）⇒ 节点 0 仍不存在 */
        XmAdNodeInfo ni{};
        ni.structSize = static_cast<uint32_t>(sizeof(XmAdNodeInfo));
        c.Status(XmAdGraph_NodeInfo(g1, 0, &ni), XM_BAD_PARAM,
                 "分配失败后图完全不变（节点 0 仍不存在）");
        c.Status(XmAdGraph_Destroy(g1), XM_OK, "销毁空图");

        /* 5.2 有一个节点的图：追加算子节点（入边池扩容）与标记输出（输出数组扩容） */
        XmAdGraph* g2 = nullptr;
        int32_t in2 = 0;
        c.Status(XmAdGraph_Create(&g2), XM_OK, "建图（默认分配器）");
        c.Status(XmAdGraph_Input(g2, &in2), XM_OK, "建输入节点（默认分配器）");
        {
            AllocPolicy policy{true, static_cast<size_t>(-1)};
            AllocGuard guard(policy);
            const int32_t args[2] = {in2, in2};
            int32_t id = 0;
            c.Status(XmAdGraph_Apply(g2, XM_AD_OP_MUL, args, 2, &id), XM_OOM,
                     "分配失败 ⇒ XmAdGraph_Apply 返回 XM_OOM");
            c.Status(XmAdGraph_Output(g2, in2), XM_OOM,
                     "分配失败 ⇒ XmAdGraph_Output 返回 XM_OOM");
        }
        c.Status(XmAdGraph_Destroy(g2), XM_OK, "销毁图");
    }

    /* ── 6. 路线 ① 的上界：**全部有界元数算子**的最大元数 ≤ kStackArgc ── */
    {
        int32_t maxBounded = 0;
        int32_t boundedCount = 0;
        int32_t variadicCount = 0;
        for (int32_t raw = static_cast<int32_t>(XM_AD_OP_ADD);
             raw <= static_cast<int32_t>(XM_AD_OP_ERF); ++raw) {
            const XmAdOp op = static_cast<XmAdOp>(raw);
            int32_t argcMin = 0;
            int32_t argcMax = 0;
            const XmStatus st = xm::ad::OpArity<double>(op, &argcMin, &argcMax);
            if (!XM_SUCCEEDED(st)) {
                continue;
            }
            if (argcMax < 0) {
                ++variadicCount; /* 变元元数算子 ⇒ 无上界 ⇒ 只能走 ③（分配失败可报告） */
                continue;
            }
            ++boundedCount;
            if (argcMax > maxBounded) {
                maxBounded = argcMax;
            }
        }
        c.Check(boundedCount > 0, "枚举到了有界元数的算子（枚举本身有效）");
        c.Check(maxBounded <= xm::ad::kStackArgc,
                "全部有界元数算子的最大元数 ≤ kStackArgc（⇒ 零堆分配 ⇒ 分配失败不可达）");
        c.Check(variadicCount > 0, "存在变元元数算子（⇒ 它们只能走 ③：分配失败可报告）");
    }

    /* ── 7. 规则查找**先于**暂存分配 ⇒ 未注册的可变元算子先报"未注册" ────── */
    {
        /* 6.1 注册表：注销 SUM 的 f64 档 ⇒ 该算子**无规则** */
        XmAdRegistry* reg = nullptr;
        c.Status(XmAutodiff_CreateRegistry(&reg), XM_OK, "建注册表（默认分配器）");
        c.Status(XmAutodiff_UnregisterRule(reg, XM_AD_OP_SUM, XM_AD_TIER_F64), XM_OK,
                 "注销 SUM 的 f64 档规则（⇒ 求值路径判未注册）");

        /* 6.2 两个图：图 A 用内建规则表（SUM 有规则）；图 B 绑定注销后的注册表 */
        XmAdGraph* gA = nullptr;
        int32_t sumA = 0;
        c.Status(BuildSumGraph(&gA, &sumA), XM_OK, "建图 A（元数 16 的 SUM 节点，内建规则表）");
        XmAdGraph* gB = nullptr;
        int32_t sumB = 0;
        c.Status(BuildSumGraph(&gB, &sumB), XM_OK, "建图 B（元数 16 的 SUM 节点，注销后的注册表）");
        c.Status(XmAdGraph_SetRegistry(gB, reg), XM_OK, "图 B 绑定注销了 SUM 的注册表");
        c.Status(XmAdGraph_Finalize(gA), XM_OK, "终结化图 A");
        c.Status(XmAdGraph_Finalize(gB), XM_OK, "终结化图 B");

        /* 6.3 阈值分配器：小块（求值缓冲 2×8 = 16 字节）放行、大块（SUM 暂存 128 字节）失败 */
        {
            AllocPolicy policy{false, 64u};
            AllocGuard guard(policy);

            const double in[1] = {1.5};
            XmAdEvalRequest req{};
            XmAdEvalResult res{};
            XmErrBound err{};
            XmAdResultInfo info{};

            /* 图 A：SUM **有规则** ⇒ 先查表通过 ⇒ 开暂存 ⇒ 暂存分配失败 ⇒ XM_OOM */
            PrepareRequest(&req, in, 1, nullptr, 0, sumA, 1, 0);
            double outA[1];
            PrepareResult(&res, outA, 1);
            PrepareErrBound(&err);
            PrepareResultInfo(&info);
            c.Status(XmAdGraph_Evaluate(gA, &req, &res, &err, &info), XM_OOM,
                     "规则存在但暂存分配失败 ⇒ XM_OOM（不是进程终止）");

            /* 图 B：SUM **无规则** ⇒ 查表即失败 ⇒ 先报未注册（**不**去申请暂存） */
            PrepareRequest(&req, in, 1, nullptr, 0, sumB, 1, 0);
            double outB[1];
            PrepareResult(&res, outB, 1);
            PrepareErrBound(&err);
            PrepareResultInfo(&info);
            c.Status(XmAdGraph_Evaluate(gB, &req, &res, &err, &info), XM_AD_UNREGISTERED,
                     "规则查找先于暂存分配 ⇒ 未注册的可变元算子先报 XM_AD_UNREGISTERED");
        }

        c.Status(XmAdGraph_Destroy(gB), XM_OK, "销毁图 B");
        c.Status(XmAdGraph_Destroy(gA), XM_OK, "销毁图 A");
        c.Status(XmAutodiff_DestroyRegistry(reg), XM_OK, "销毁注册表");
    }

    c.Status(XmAdGraph_Destroy(mg.g), XM_OK, "销毁图");
    return c.Report("AutodiffAllocFailure");
}
