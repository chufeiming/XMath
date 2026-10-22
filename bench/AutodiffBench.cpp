/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   AutodiffBench.cpp
 *  模块:   bench（基准 harness） / autodiff（L9 自动微分基准）
 *  职责:   B-19 的 AD 前向/反向基准（表达式规模 10/100/1000）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **B-19 测的是「一次求值」，不是「建图」**：18 篇 §2 写 B-19 是
 *      "AD 前向/反向（表达式规模 10/100/1000）"、单位是 **ns/call** ⇒ 被测对象
 *      必须是 `XmAdGraph_Evaluate`（前向）与 `XmAdGraph_Gradient`（反向）**本身**。
 *      ⇒ **建图只做一次**（建图是一次性开销，混进来会把「每次求值」的读数稀释），
 *        计时只覆盖**重复求值**。规模 n 指**算子图节点数**（链式表达式）。
 *
 *      **表达式选型说明（为什么是 MUL 链而不是 SIN 链）**：链上每个节点取
 *      `XM_AD_OP_MUL`、右操作数是一个**常量节点** 1.0000000001 ⇒ ① 节点数 = 规模，
 *      可精确控制；② 值恒在 1 附近（1.0000000001¹⁰⁰⁰ ≈ 1.0000001）⇒ **既不上溢也
 *      不下溢**；③ 导数逐层相乘仍是 ≈ 1.0000001 ⇒ **反向不出现梯度下溢**（若用
 *      SIN 链，1000 层的导数连乘会下溢到 0 ⇒ 读数虽仍可测，但那次求值的数值
 *      路径与真实用法差得远）。⇒ **常量取 1.0000000001 而不是 1.0**：避免"整条链
 *      恒等于 x"这种退化形态（虽不改变计时，但会让"表达式"名不副实）。
 *
 *      **「tape 长度」直接取公共面的 `XmAdResultInfo.nodeCount`** ⇒ 是**可观测的
 *      事实**（不是估算）。**「内存占用」用注入计数分配器实测**：L9 的层内缓冲走
 *      Core 的 `XmMem_Alloc`（堆分支）⇒ 换成一个**计数包装**的分配器即可数出
 *      **一次求值实际申请了多少字节** ⇒ ⇒ **不需要编造、也不需要公共面新增字段**。
 *      ★ **计数必须在独立的一轮里做**（不与计时同轮）⇒ 否则计数开销会污染 ns/call。
 *
 *      **注入分配器的安全性**：`XmMem_SetAllocator` 是**进程级**写（Core 盒式头
 *      声明「切换前须保证不存在由旧分配器分配且尚需释放的内存」）⇒ 本基准的计数
 *      分配器**直接委托给 `std::realloc` / `std::free`** ⇒ 与 Core 的默认分配器
 *      **同族** ⇒ 切换与恢复都安全；且**用 RAII 守卫无条件还原**（失败路径也不留
 *      脏状态）。⇒ 基准进程单线程（18 篇 §1.1）⇒ 不存在并发切换。
 *------------------------------------------------------------------------------
 *  依赖:   bench/BenchHarness.h、bench/BenchSuites.h、XMath/Autodiff/{Graph,Reverse}.h、
 *          XMath/Core/{Mem,Precision}.h（L9 / L0）
 *  导出:   xmbench::runAutodiffBench
 *  不变量: ① stdout 无输出（只经 Report）；② 无文件作用域可变状态；③ 注入的分配器
 *          必定被还原；④ 失败或不可观测的量只登记说明行、不产出读数
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（B-19 AD 前向/反向 + tape 长度 + 内存占用）
 *============================================================================*/

#include "XMath/Autodiff/Graph.h"
#include "XMath/Autodiff/Reverse.h"
#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"

#include "BenchHarness.h"
#include "BenchSuites.h"

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <string>

namespace xmbench {
namespace {

/// B-19 的三个表达式规模（18 篇 §2 点名的 10 / 100 / 1000）
constexpr int kScales[3] = {10, 100, 1000};

/// 链上右操作数的常量值（**刻意取 1.0000000001 而不是 1.0** ⇒ 避免整条链恒等于 x
/// 的退化形态；该值让 1000 层的值与导数都保持在 ≈ 1.0000001 ⇒ 不上溢也不下溢）
constexpr double kChainConst = 1.0000000001;

/// 输入值（常量 ⇒ 跨机器逐位可复现；03 篇 §6 的确定性要求）
constexpr double kInputValue = 0.5;

/// 求值入口的种类
enum class Mode {
    Forward, ///< XmAdGraph_Evaluate（前向）
    Reverse, ///< XmAdGraph_Gradient（反向）
};

// ── 计数分配器（只用于**独立的一轮**字节测量） ─────────────────────────────

/// 计数状态（**不是**文件作用域可变状态 ⇒ 走参数传入）
struct CountState {
    size_t bytes = 0;  ///< 累计申请字节数
    size_t calls = 0;  ///< 累计申请次数
    size_t frees = 0;  ///< 累计释放次数
};

/// 计数包装的分配器：**委托给 `std::realloc` / `std::free`** ⇒ 与 Core 默认分配器同族
/// @note 语义与 Core 的 `DefaultAlloc` 一致：size==0 ⇒ 释放；否则 realloc。
void* CountingAlloc(void* ptr, size_t size, void* user)
{
    CountState* st = static_cast<CountState*>(user);
    if (size == 0) {
        std::free(ptr);
        if (st != nullptr) {
            ++st->frees;
        }
        return nullptr;
    }
    void* p = std::realloc(ptr, size);
    if (p != nullptr && st != nullptr) {
        st->bytes += size;
        ++st->calls;
    }
    return p;
}

/// 分配器还原守卫（**析构里无条件还原** ⇒ 失败路径也不留脏状态）
class AllocGuard {
public:
    AllocGuard() = default;
    ~AllocGuard() { XmMem_SetAllocator(nullptr, nullptr); }
    AllocGuard(const AllocGuard&) = delete;
    AllocGuard& operator=(const AllocGuard&) = delete;
};

// ── 图的构建与求值 ────────────────────────────────────────────────────────

/// 一个已建好的算子图（**不透明类型**只能经公共面访问 ⇒ 这里只存指针与标量）
struct BuiltGraph {
    XmAdGraph* g = nullptr;
    int32_t outNode = -1;
    int32_t nNodes = 0;
};

/// 建一条长度为 n 节点的 MUL 链
/// @return true ⇒ 建成；失败时 `bg.g` 为 nullptr
bool BuildChain(int32_t n, BuiltGraph& bg)
{
    bg.g = nullptr;
    bg.outNode = -1;
    bg.nNodes = 0;
    if (XmAdGraph_Create(&bg.g) != XM_OK) {
        return false;
    }
    int32_t x = -1;
    if (XmAdGraph_Input(bg.g, &x) != XM_OK) {
        return false;
    }
    int32_t c = -1;
    if (XmAdGraph_Constant(bg.g, kChainConst, &c) != XM_OK) {
        return false;
    }
    int32_t cur = x;
    int32_t args[2] = {0, 0};
    for (int32_t i = 0; i < n; ++i) {
        args[0] = cur;
        args[1] = c;
        int32_t next = -1;
        if (XmAdGraph_Apply(bg.g, XM_AD_OP_MUL, args, 2, &next) != XM_OK) {
            return false;
        }
        cur = next;
    }
    if (XmAdGraph_Output(bg.g, cur) != XM_OK) {
        return false;
    }
    if (XmAdGraph_Finalize(bg.g) != XM_OK) {
        return false;
    }
    bg.outNode = cur;
    bg.nNodes = n;
    return true;
}

/// 填一次求值请求
void FillRequest(XmAdEvalRequest* req, const double* inputs, int32_t nInputs, int32_t outNode)
{
    req->structSize = static_cast<uint32_t>(sizeof(XmAdEvalRequest));
    req->inputs = inputs;
    req->nInputs = nInputs;
    req->outputNode = outNode;
    req->direction = nullptr;
    req->nDirection = 0;
    req->order = 1;
    req->mode = 0;
}

/// 调一次求值入口
/// @return XmStatus 入口返回的状态码
XmStatus CallOnce(Mode mode, const BuiltGraph& bg, const double* inputs, XmAdEvalResult* res,
                   XmErrBound* err, XmAdResultInfo* info)
{
    XmAdEvalRequest req{};
    FillRequest(&req, inputs, 1, bg.outNode);
    res->structSize = static_cast<uint32_t>(sizeof(XmAdEvalResult));
    err->abs = 0.0;
    err->rel = 0.0;
    info->structSize = static_cast<uint32_t>(sizeof(XmAdResultInfo));
    if (mode == Mode::Forward) {
        return XmAdGraph_Evaluate(bg.g, &req, res, err, info);
    }
    return XmAdGraph_Gradient(bg.g, &req, res, err, info);
}

/// 测一次求值入口的每次调用耗时
/// @param outNodeCount 出参：本次求值参与的节点数（**tape 长度**）
/// @return ns/call；调用失败返回 -1（⇒ 调用方不产出读数）
double MeasureMode(Mode mode, const BuiltGraph& bg, int64_t& outNodeCount)
{
    const double input = kInputValue;
    double out = 0.0;
    XmAdEvalResult res{};
    res.out = &out;
    res.outCap = 1;
    XmErrBound err{};
    XmAdResultInfo info{};

    Sink sink;
    int64_t bad = 0;
    XmStatus firstBad = XM_OK;
    int64_t nodeCount = 0;

    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            const XmStatus st = CallOnce(mode, bg, &input, &res, &err, &info);
            if (st != XM_OK) {
                if (bad == 0) {
                    firstBad = st;
                }
                ++bad;
                continue;
            }
            nodeCount = info.nodeCount;
            sink.add(out);
        }
    };
    const double ns = bestPerOpNs(fn);
    outNodeCount = nodeCount;
    return (bad == 0) ? ns : -1.0;
}

/// 测一次求值实际申请的字节数（**独立的一轮** ⇒ 不污染 ns/call）
/// @param outBytes 出参：本次求值累计申请字节数
/// @return true ⇒ 测到了；false ⇒ 入口失败
bool MeasureBytes(Mode mode, const BuiltGraph& bg, size_t& outBytes)
{
    const double input = kInputValue;
    double out = 0.0;
    XmAdEvalResult res{};
    res.out = &out;
    res.outCap = 1;
    XmErrBound err{};
    XmAdResultInfo info{};

    CountState st{};
    {
        AllocGuard guard;               // 析构里无条件还原
        XmMem_SetAllocator(&CountingAlloc, &st);
        const XmStatus rc = CallOnce(mode, bg, &input, &res, &err, &info);
        XmMem_SetAllocator(nullptr, nullptr);
        if (rc != XM_OK) {
            return false;
        }
    }
    outBytes = st.bytes;
    return true;
}

/// 规模 → 套件名后缀（`n10` / `n100` / `n1000`）
std::string ScaleSuffix(int32_t n)
{
    return "n" + std::to_string(n);
}

}  // namespace

void runAutodiffBench(Report& rep)
{
    for (int32_t n : kScales) {
        BuiltGraph bg;
        if (!BuildChain(n, bg)) {
            rep.addNote(std::string("B-19 ") + ScaleSuffix(n) +
                        "：建图失败 ⇒ 未出读数");
            if (bg.g != nullptr) {
                XmAdGraph_Destroy(bg.g);
            }
            continue;
        }

        // 前向
        {
            int64_t nodeCount = 0;
            const double ns = MeasureMode(Mode::Forward, bg, nodeCount);
            const std::string suffix = ScaleSuffix(n);
            if (ns < 0.0) {
                rep.addNote("B-19 forward_" + suffix + "：调用失败 ⇒ 未出读数");
            } else {
                rep.addTime("B-19", ("forward_" + suffix).c_str(), ns);
                rep.addMetric("B-19", ("tape_" + suffix).c_str(),
                              static_cast<double>(nodeCount), "nodes");
                size_t bytes = 0;
                if (MeasureBytes(Mode::Forward, bg, bytes)) {
                    rep.addMetric("B-19", ("bytes_" + suffix).c_str(),
                                  static_cast<double>(bytes), "bytes");
                } else {
                    rep.addNote("B-19 bytes_" + suffix + "：调用失败 ⇒ 未出读数");
                }
            }
        }

        // 反向
        {
            int64_t nodeCount = 0;
            const double ns = MeasureMode(Mode::Reverse, bg, nodeCount);
            const std::string suffix = ScaleSuffix(n);
            if (ns < 0.0) {
                rep.addNote("B-19 reverse_" + suffix + "：调用失败 ⇒ 未出读数");
            } else {
                rep.addTime("B-19", ("reverse_" + suffix).c_str(), ns);
                size_t bytes = 0;
                if (MeasureBytes(Mode::Reverse, bg, bytes)) {
                    rep.addMetric("B-19", ("rbytes_" + suffix).c_str(),
                                  static_cast<double>(bytes), "bytes");
                } else {
                    rep.addNote("B-19 rbytes_" + suffix + "：调用失败 ⇒ 未出读数");
                }
            }
        }

        XmAdGraph_Destroy(bg.g);
    }
}

}  // namespace xmbench
