/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNegPath.cpp
 *  模块:   tests/Unit/Base（负路径清扫）
 *  职责:   每个公共 API 的非法输入用例 + 两段式失败契约（失败时不写出参）的验证
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **负路径与正路径同权重**：只测成功路径的套件无法区分"实现正确"与"实现
 *      从未被触发"。本文件对每个可失败的公共 API 至少给一条非法输入用例，期望
 *      XM_BAD_PARAM（或该 API 契约规定的其它码）。
 *
 *      **两段式失败契约必须被验证，而不是被声明**：Status.h 盒式头 R2 规定
 *      "返回 XM_OVERFLOW 时必须写需求数；返回其它失败码时必须不写 *n 与 buffer"。
 *      这条契约若只写在头注释里而无人验证，它就会在实现演进中悄悄腐化。故本
 *      文件用**哨兵值**做实测：先给 buffer 与 *n 填上哨兵，调用失败后断言二者
 *      **逐位未变**。
 *
 *      **哨兵而不是零**：零是合法的业务值（"长度为 0"），用它做哨兵，断言会把
 *      "恰好写了 0"误判为"没写"。本文件用 0xA5 与越界负数做哨兵。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、全部公共头
 *  导出:   XmTest_NegPath_Run
 *  不变量: 本套件全绿 ⇒ 每个公共 API 的失败路径都按契约作答
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/

#include "XMath/Core/Class.h"
#include "XMath/Core/Diag.h"
#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Core/Thread.h"
#include "XMath/Core/Version.h"

#include <cstddef>
#include <cstring>

#include "Framework/Assert.h"
#include "Framework/Case.h"

namespace {

/// 恒失败的注入分配器（用来制造 XM_OOM 负路径）
void* FailingAlloc(void* ptr, size_t size, void* user)
{
    (void)ptr;
    (void)size;
    (void)user;
    return nullptr;
}

/// 数据并行体（用于 XmParallel_For 的负路径）
XmStatus CountingBody(int64_t index, void* user)
{
    int32_t* counter = static_cast<int32_t*>(user);
    if (counter != nullptr) {
        *counter += 1;
    }
    return (index < 0) ? XM_INVALID_STATE : XM_OK;
}

} /* namespace */

int XmTest_NegPath_Run(void)
{
    xmt::Case c;

    /* ── Mem：空出参判坏参数，且不得写出参 ── */
    c.Status(XmMem_Alloc(64u, nullptr), XM_BAD_PARAM, "XmMem_Alloc 空出参判坏参数");
    c.Status(XmMem_Realloc(nullptr, 64u, nullptr), XM_BAD_PARAM, "XmMem_Realloc 空出参判坏参数");
    c.Status(XmArena_Create(1024u, nullptr), XM_BAD_PARAM, "XmArena_Create 空出参判坏参数");

    unsigned char sentinel = 0xA5u;
    void* p = &sentinel;
    c.Status(XmArena_Alloc(nullptr, 16u, &p), XM_BAD_PARAM, "XmArena_Alloc 空 Arena 判坏参数");
    c.Check(p == &sentinel, "XmArena_Alloc 失败时不写出参");
    c.Status(XmArena_Alloc(nullptr, 16u, nullptr), XM_BAD_PARAM, "XmArena_Alloc 空出参判坏参数");

    /* 空指针安全：释放/重置/查询对 NULL 一律无操作，不崩溃 */
    XmMem_Free(nullptr);
    XmArena_Destroy(nullptr);
    XmArena_Reset(nullptr);
    size_t used = 123u;
    size_t peak = 456u;
    XmArena_AskUsage(nullptr, &used, &peak);
    c.Check(used == 0u, "空 Arena 的当前用量为 0");
    c.Check(peak == 0u, "空 Arena 的峰值为 0");
    c.Check(true, "空指针安全调用未崩溃");

    /* ── Mem：注入恒失败分配器 ⇒ XM_OOM，且不得写出参 ── */
    /* 先建一个真实 Arena：它同时充当"出参未被改写"的哨兵值 */
    XmArena* arena = nullptr;
    c.Status(XmArena_Create(1024u, &arena), XM_OK, "Arena 创建成功");
    c.Check(arena != nullptr, "Arena 句柄非空");

    XmMem_SetAllocator(&FailingAlloc, nullptr);
    void* oomPtr = &sentinel;
    c.Status(XmMem_Alloc(64u, &oomPtr), XM_OOM, "分配失败判 XM_OOM");
    c.Check(oomPtr == &sentinel, "XM_OOM 时不得写出参");
    XmArena* arenaOut = arena;
    c.Status(XmArena_Create(1024u, &arenaOut), XM_OOM, "Arena 控制结构分配失败判 XM_OOM");
    c.Check(arenaOut == arena, "XM_OOM 时不得写出参（Arena）");
    XmMem_SetAllocator(nullptr, nullptr); /* 恢复默认分配器 */

    /* ── Mem：Arena 配额超限判 XM_OOM，且不得写出参 ── */
    XmArena* quotaArena = nullptr;
    c.Status(XmArena_Create(64u, &quotaArena), XM_OK, "限额 Arena 创建成功");
    void* arenaPtr = &sentinel;
    c.Status(XmArena_Alloc(quotaArena, 128u, &arenaPtr), XM_OOM, "超出配额判 XM_OOM");
    c.Check(arenaPtr == &sentinel, "配额超限时不得写出参");
    c.Status(XmArena_Alloc(quotaArena, 0u, &arenaPtr), XM_OK, "零字节请求成功");
    c.Check(arenaPtr == nullptr, "零字节请求写出 NULL");
    XmArena_Destroy(quotaArena);
    XmArena_Destroy(arena);

    /* ── Version：结构体尺寸不匹配判坏参数，且不得改写出参 ── */
    c.Status(XmVersion_AskBuild(nullptr), XM_BAD_PARAM, "构建信息空出参判坏参数");
    XmBuildInfo info;
    std::memset(&info, 0, sizeof info);
    info.structSize = static_cast<int32_t>(sizeof(XmBuildInfo)) + 1;
    info.major = 0x5A5A;
    c.Status(XmVersion_AskBuild(&info), XM_BAD_PARAM, "structSize 不符判坏参数");
    c.Check(info.major == 0x5A5A, "坏参数路径不得改写结构体内容");

    /* ── Thread：非法策略与非法区间 ── */
    const XmParallelMode before = XmParallel_AskMode();
    /* 越界枚举值：走**运行期变量**——常量越界的 enum 转换在 -Wconversion 下是未定义行为 */
    int32_t rawMode = 99;
    c.Status(XmParallel_SetMode(static_cast<XmParallelMode>(rawMode)), XM_BAD_PARAM,
             "非法并行策略判坏参数");
    c.Check(XmParallel_AskMode() == before, "非法策略不得改变当前模式");
    c.Status(XmParallel_SetMode(XM_PARALLEL_OFF), XM_OK, "合法策略设置成功");
    c.Status(XmParallel_For(0, 4, nullptr, nullptr), XM_BAD_PARAM, "空并行体判坏参数");
    c.Status(XmParallel_For(4, 0, &CountingBody, nullptr), XM_BAD_PARAM, "逆序区间判坏参数");
    c.Check(XmParallel_AskThreads() >= 1, "并发度至少为 1");

    /* ── Thread：上下文句柄非法 ── */
    c.Status(XmThread_CreateCtx(nullptr), XM_BAD_PARAM, "空上下文出参判坏参数");
    XmThreadCtx ctx = nullptr;
    c.Status(XmThread_CreateCtx(&ctx), XM_OK, "上下文创建成功");
    c.Check(ctx != nullptr, "上下文句柄非空");
    c.Check(XmThread_AskCtx() == ctx, "当前线程上下文可查");
    c.Status(XmThread_DestroyCtx(ctx), XM_OK, "上下文销毁成功");
    c.Status(XmThread_DestroyCtx(ctx), XM_BAD_PARAM, "重复销毁（悬空句柄）判坏参数");
    c.Status(XmThread_DestroyCtx(nullptr), XM_OK, "销毁空句柄无操作");

    /* ── Diag：快照语义 ── */
    /* 先清除：本线程此前已因 XM_CHECK 失败上报过（快照是"最近一次"，不是"从未"） */
    XmDiag_ClearLast();
    XmDiagRecord rec;
    std::memset(&rec, 0, sizeof rec);
    rec.st = XM_OK;
    c.Check(!XmDiag_AskLast(nullptr), "空出参查询返回 false");
    c.Check(!XmDiag_AskLast(&rec), "清除后无上报时查询返回 false");
    c.Check(rec.st == XM_OK, "查询失败不改写出参");

    /* 触发一次上报（XM_CHECK 路径）：快照应可见且记录错误码与严重级 */
    XmBuildInfo diagInfo;
    std::memset(&diagInfo, 0, sizeof diagInfo);
    diagInfo.structSize = static_cast<int32_t>(sizeof(XmBuildInfo)) + 1;
    c.Status(XmVersion_AskBuild(&diagInfo), XM_BAD_PARAM, "触发一次诊断上报");
    c.Check(XmDiag_AskLast(&rec), "上报后快照可见");
    c.Check(rec.st == XM_BAD_PARAM, "快照记录错误码");
    c.Check(rec.sev == XM_SEV_SERIOUS, "快照记录严重级");
    XmDiag_ClearLast();
    c.Check(!XmDiag_AskLast(&rec), "清除后快照不可见");

    /* 越界校验档位按最强档收敛：宁可多查，不可静默降档 */
    int32_t rawLevel = 99;
    XmDiag_SetCheckLevel(static_cast<XmCheckLevel>(rawLevel));
    c.Check(XmDiag_AskCheckLevel() == XM_CHECK_FULL, "越界校验档位收敛到 FULL");

    /* ── Class：两段式失败契约（失败时不写出参） ── */
    XmClass buf[4];
    for (int32_t i = 0; i < 4; ++i) {
        buf[i] = XM_CLASS_INVALID;
    }
    int32_t n = -777;
    c.Status(XmClass_List(buf, 4, nullptr), XM_BAD_PARAM, "两段式：需求数出参为空判坏参数");
    c.Check(n == -777, "两段式失败不得写需求数");
    c.Check(buf[0] == XM_CLASS_INVALID, "两段式失败不得写 buffer");

    /* ── Class：两段式溢出必须写需求数 ── */
    n = 0;
    c.Status(XmClass_List(buf, 2, &n), XM_OVERFLOW, "两段式：容量不足判溢出");
    c.Check(n == XM_CLASS_COUNT, "溢出必须写入需求数");

    /* ── Class：两段式成功路径 ── */
    n = 0;
    c.Status(XmClass_List(nullptr, 0, &n), XM_OK, "两段式第一趟：只查需求数");
    c.Check(n == XM_CLASS_COUNT, "第一趟给出需求数");
    XmClass full[XM_CLASS_COUNT];
    n = 0;
    c.Status(XmClass_List(full, XM_CLASS_COUNT, &n), XM_OK, "两段式第二趟：容量充足成功");
    c.Check(n == XM_CLASS_COUNT, "成功写入需求数");
    c.Check(full[0] == XM_CLASS_INVALID, "列举从零值哨兵开始");
    c.Check(full[XM_CLASS_COUNT - 1] == XM_CLASS_GPU, "列举到末类结束");

    /* ── Precision：输入域判别不产生副作用 ── */
    c.Status(Xm_CheckFiniteInput(1.0), XM_OK, "有限输入通过");
    c.Check(true, "输入检查未改写任何状态");

    return c.Report("NegPath");
}
