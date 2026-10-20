/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Thread.cpp
 *  模块:   core（L0 底座） / thread
 *  职责:   并行策略、可用并发度、线程私有暂存与数据并行遍历的实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **当前为串行执行，且如实登记**：XmParallel_For 的区间语义（半开、不重不
 *      漏、遇错即停并保留首个错误码）与并行实现完全一致，只是逐项串行跑。之所以
 *      不返回 XM_NOT_IMPLEMENTED：串行执行本身就是完整且正确的语义，谎称"未
 *      实现"会让调用方跳过本可用的路径。未来并行调度器落地后外部语义不变。
 *
 *      **上下文内存走 XmMem 而非裸 new/delete**：内核只有一条内存出口，暂存
 *      也不例外——否则调用方注入内存池后，暂存仍走系统堆，池子形同虚设。
 *
 *      **状态用函数内 static / thread_local 承载**：并行模式是进程级策略，上下文
 *      是线程级；均不用文件作用域可变全局（XK lint L014 的判红口径）。
 *------------------------------------------------------------------------------
 *  依赖:   core/thread、core/mem
 *  导出:   XmParallel_SetMode、XmParallel_AskMode、XmParallel_AskThreads、
 *          XmThread_CreateCtx、XmThread_DestroyCtx、XmThread_AskCtx、XmParallel_For
 *  不变量: XmParallel_AskThreads() >= 1；
 *          XmParallel_For 的 [begin,end) 半开区间不重叠、不遗漏
 *  线程:   thread-safe（SetMode 为进程级写，须在无并发作业时调用）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/

#include "XMath/Core/Thread.h"

#include <cstddef>
#include <thread>

#include "XMath/Core/Mem.h"

namespace {

/// 进程级并行策略
XmParallelMode& ModeSlot()
{
    static XmParallelMode mode = XM_PARALLEL_OFF;
    return mode;
}

} /* namespace */

/// 线程私有暂存上下文的实际结构（布局私有）
struct XmThreadCtxS {
    int64_t magic;       ///< 句柄有效性标记
    size_t scratchBytes; ///< 暂存字节数（当前无算法占用，预留给后续层）
};

namespace {

/// 上下文有效性标记（避免把野指针当句柄使用）
constexpr int64_t kCtxMagic = 0x584D5448584D5443LL;

/// 本线程当前持有的上下文
XmThreadCtx& CtxSlot()
{
    static thread_local XmThreadCtx ctx = nullptr;
    return ctx;
}

} /* namespace */

XmStatus XmParallel_SetMode(XmParallelMode mode)
{
    if ((mode < XM_PARALLEL_OFF) || (mode > XM_PARALLEL_ALWAYS)) {
        return XM_BAD_PARAM;
    }
    ModeSlot() = mode;
    return XM_OK;
}

XmParallelMode XmParallel_AskMode(void)
{
    return ModeSlot();
}

int32_t XmParallel_AskThreads(void)
{
    const unsigned int hw = std::thread::hardware_concurrency();
    /* hardware_concurrency 在实现未知时返回 0；对外契约恒为 >= 1 */
    return (hw == 0u) ? 1 : static_cast<int32_t>(hw);
}

XmStatus XmThread_CreateCtx(XmThreadCtx* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    /* 同一线程重复创建是幂等的：返回同一上下文，不产生额外暂存也不泄漏 */
    if (CtxSlot() != nullptr) {
        *out = CtxSlot();
        return XM_OK;
    }
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(sizeof(XmThreadCtxS), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmThreadCtxS* ctx = static_cast<XmThreadCtxS*>(raw);
    ctx->magic = kCtxMagic;
    ctx->scratchBytes = 0u;
    CtxSlot() = ctx;
    *out = ctx;
    return XM_OK;
}

XmStatus XmThread_DestroyCtx(XmThreadCtx ctx)
{
    if (ctx == nullptr) {
        return XM_OK;
    }
    if ((ctx != CtxSlot()) || (ctx->magic != kCtxMagic)) {
        return XM_BAD_PARAM;
    }
    XmMem_Free(ctx);
    CtxSlot() = nullptr;
    return XM_OK;
}

XmThreadCtx XmThread_AskCtx(void)
{
    return CtxSlot();
}

XmStatus XmParallel_For(int64_t begin, int64_t end, XmParallelFn fn, void* user)
{
    if (fn == nullptr) {
        return XM_BAD_PARAM;
    }
    if (end < begin) {
        return XM_BAD_PARAM;
    }
    for (int64_t i = begin; i < end; ++i) {
        const XmStatus st = fn(i, user);
        if (!XM_SUCCEEDED(st)) {
            /* 遇错即停并保留首个错误码：后续项不执行，保证"不重复不遗漏"的前缀语义 */
            return st;
        }
    }
    return XM_OK;
}
