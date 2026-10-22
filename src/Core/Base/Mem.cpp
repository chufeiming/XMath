/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Mem.cpp
 *  模块:   core（L0 底座） / mem（内存与作用域分配器）
 *  职责:   分配器注入点、通用堆接口与作用域 Arena 的实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **系统分配器只在本文件出现一次**：默认分配器是"接管的最后一层"——若它也
 *      不碰系统分配器，宿主注入前便无处可分配。库内其余代码一律经 XmMem/XmArena
 *      取内存，不得直连 malloc/free（否则配额与统计出现旁路）。
 *
 *      **注入状态用函数内 static 承载而非文件作用域全局**：XK 的 lint L014 只
 *      判文件作用域静态可变状态，函数内 static 是该仓既有的豁免形态；本文件
 *      刻意不引入任何文件作用域可变全局。
 *
 *      **Arena 快照创建时的分配器**：若 Arena 跟随全局注入点切换，旧块会被新
 *      分配器释放 ⇒ 堆损坏。快照让"Arena 生命周期内分配与释放同源"成为结构
 *      事实，而不是调用方的纪律。
 *
 *      **块控制结构与数据区分两次分配**：这样数据区指针就是分配器直接给出的
 *      unsigned char*，全程无 reinterpret_cast（内核禁类型双关），对齐由分配器
 *      契约保证（注入的分配器须返回至少 8 字节对齐的指针）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem
 *  导出:   XmMem_SetAllocator、XmMem_Alloc、XmMem_Realloc、XmMem_Free、
 *          XmArena_Create、XmArena_Destroy、XmArena_Alloc、XmArena_Reset、
 *          XmArena_AskUsage
 *  不变量: Arena 分配 8 字节对齐；Reset 后已取指针全部失效；
 *          Arena 的块只用创建时快照的分配器释放
 *  线程:   ctx-confined（一个 Arena 同一时刻仅一个线程使用）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *      2026-10-22  rev2  删除死常量 `kMaxBlockBytes` 并订正块大小注释：Clang 下
 *                        `-Wunused-const-variable` + `-Werror` ⇒ **整个库在 Clang
 *                        下编译不过**（CI 的 gates job matrix 含 clang ⇒ 必红）；
 *                        该常量及其"单块上限"意图与公共契约"Arena 可分配任意
 *                        大小"**冲突** ⇒ 判定为**不实现**（防炸弹输入的闸门是
 *                        **配额**，已实现）—— 见 26 篇 A-077
 *============================================================================*/

#include "XMath/Core/Mem.h"

#include <cstddef>
#include <cstdlib>

extern "C" {
/// 默认分配器：全库唯一直接触碰系统分配器的地方（盒式头说明）
static void* DefaultAlloc(void* ptr, size_t size, void* user)
{
    (void)user;
    if (size == 0) {
        std::free(ptr);
        return nullptr;
    }
    return std::realloc(ptr, size);
}
} /* extern "C" */

namespace {

/// 注入的分配器（nullptr = 用默认分配器）
XmAllocFn& AllocSlot()
{
    static XmAllocFn fn = nullptr;
    return fn;
}

/// 注入分配器的用户上下文
void*& UserSlot()
{
    static void* user = nullptr;
    return user;
}

/// 当前生效的分配器
XmAllocFn CurrentAlloc()
{
    const XmAllocFn fn = AllocSlot();
    return (fn != nullptr) ? fn : &DefaultAlloc;
}

/// 当前生效的用户上下文
void* CurrentUser()
{
    return UserSlot();
}

/// 向上对齐到 8 字节（Arena 的对齐承诺）
size_t AlignUp(size_t n)
{
    return (n + 7u) & ~static_cast<size_t>(7u);
}

} /* namespace */

/// Arena 块（内部链表节点；数据区由分配器单独给出）
struct XmArenaBlock {
    XmArenaBlock* next;   ///< 下一块
    unsigned char* data;  ///< 数据区起点（8 字节对齐，由分配器契约保证）
    size_t capacity;      ///< 数据区字节数
    size_t used;          ///< 数据区已用字节数
};

/// Arena 控制结构（布局私有，调用方只经 XmArena_* 访问）
struct XmArena {
    XmAllocFn alloc;      ///< 创建时的分配器快照
    void* user;           ///< 创建时的用户上下文快照
    size_t quota;         ///< 配额上限；0 = 不限
    size_t used;          ///< 已交付给调用方的字节总数
    size_t peak;          ///< 历史峰值字节数
    size_t blockSize;     ///< 新块数据区默认大小
    XmArenaBlock* head;   ///< 块链表头
};

namespace {

/// 新块的默认数据区大小（**固定**，不随用量增长）
/// ⚠ **本实现没有"单块上限"**：块的数据区大小 = max(kMinBlockBytes, 本次请求
///   字节数) ⇒ 大请求自开大块；小块则塞进已有块的空位（首次适配查找）。
///   ⇒ **防"炸弹输入"的闸门是配额**（公共头 `XmArena_Create` 的 @note：
///   "配额是防炸弹输入的第一道闸门：超限返回 XM_OOM 而非无限增长"），
///   **不是**单块上限 —— 曾有的 `kMaxBlockBytes` 意图与"Arena 可分配任意大小"
///   的公共契约**冲突**（单块上限无法在不破坏 API 的前提下强制）⇒ 判定为
///   **不实现**（26 篇 A-077）。
constexpr size_t kMinBlockBytes = 4096u;

/// 释放整个块链表
void FreeBlocks(XmArena* arena)
{
    XmArenaBlock* b = arena->head;
    while (b != nullptr) {
        XmArenaBlock* next = b->next;
        arena->alloc(b->data, 0u, arena->user);
        arena->alloc(b, 0u, arena->user);
        b = next;
    }
    arena->head = nullptr;
}

/// 新建一块并挂到链表头；失败返回 nullptr
XmArenaBlock* NewBlock(XmArena* arena, size_t need)
{
    size_t cap = arena->blockSize;
    if (cap < need) {
        cap = need;
    }
    unsigned char* data =
        static_cast<unsigned char*>(arena->alloc(nullptr, cap, arena->user));
    if (data == nullptr) {
        return nullptr;
    }
    XmArenaBlock* block =
        static_cast<XmArenaBlock*>(arena->alloc(nullptr, sizeof(XmArenaBlock), arena->user));
    if (block == nullptr) {
        arena->alloc(data, 0u, arena->user);
        return nullptr;
    }
    block->next = arena->head;
    block->data = data;
    block->capacity = cap;
    block->used = 0u;
    arena->head = block;
    return block;
}

} /* namespace */

XmStatus XmMem_SetAllocator(XmAllocFn fn, void* user)
{
    AllocSlot() = fn;
    /* 恢复默认分配器时一并清掉上下文：残留的 user 会指向宿主已释放的对象 */
    UserSlot() = (fn != nullptr) ? user : nullptr;
    return XM_OK;
}

XmStatus XmMem_Alloc(size_t size, void** out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (size == 0u) {
        *out = nullptr;
        return XM_OK;
    }
    void* p = CurrentAlloc()(nullptr, size, CurrentUser());
    if (p == nullptr) {
        return XM_OOM;
    }
    *out = p;
    return XM_OK;
}

XmStatus XmMem_Realloc(void* ptr, size_t size, void** out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (size == 0u) {
        CurrentAlloc()(ptr, 0u, CurrentUser());
        *out = nullptr;
        return XM_OK;
    }
    void* p = CurrentAlloc()(ptr, size, CurrentUser());
    if (p == nullptr) {
        /* 失败时原块保持有效（不得写出参） */
        return XM_OOM;
    }
    *out = p;
    return XM_OK;
}

void XmMem_Free(void* ptr)
{
    if (ptr == nullptr) {
        return;
    }
    CurrentAlloc()(ptr, 0u, CurrentUser());
}

XmStatus XmArena_Create(size_t capacity, XmArena** out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    XmArena* arena =
        static_cast<XmArena*>(CurrentAlloc()(nullptr, sizeof(XmArena), CurrentUser()));
    if (arena == nullptr) {
        return XM_OOM;
    }
    arena->alloc = CurrentAlloc();
    arena->user = CurrentUser();
    arena->quota = capacity;
    arena->used = 0u;
    arena->peak = 0u;
    arena->blockSize = kMinBlockBytes;
    arena->head = nullptr;
    *out = arena;
    return XM_OK;
}

void XmArena_Destroy(XmArena* arena)
{
    if (arena == nullptr) {
        return;
    }
    FreeBlocks(arena);
    arena->alloc(arena, 0u, arena->user);
}

XmStatus XmArena_Alloc(XmArena* arena, size_t size, void** out)
{
    if ((arena == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (size == 0u) {
        *out = nullptr;
        return XM_OK;
    }
    const size_t need = AlignUp(size);
    if ((arena->quota != 0u) && ((arena->used + need) > arena->quota)) {
        return XM_OOM;
    }
    /* 先在既有块里找空位，避免为小块请求不断开新块（碎片） */
    for (XmArenaBlock* b = arena->head; b != nullptr; b = b->next) {
        if ((b->capacity - b->used) >= need) {
            unsigned char* p = b->data + b->used;
            b->used += need;
            arena->used += need;
            if (arena->used > arena->peak) {
                arena->peak = arena->used;
            }
            *out = p;
            return XM_OK;
        }
    }
    XmArenaBlock* block = NewBlock(arena, need);
    if (block == nullptr) {
        return XM_OOM;
    }
    unsigned char* p = block->data;
    block->used = need;
    arena->used += need;
    if (arena->used > arena->peak) {
        arena->peak = arena->used;
    }
    *out = p;
    return XM_OK;
}

void XmArena_Reset(XmArena* arena)
{
    if (arena == nullptr) {
        return;
    }
    for (XmArenaBlock* b = arena->head; b != nullptr; b = b->next) {
        b->used = 0u;
    }
    arena->used = 0u;
}

void XmArena_AskUsage(const XmArena* arena, size_t* used, size_t* peak)
{
    size_t u = 0u;
    size_t p = 0u;
    if (arena != nullptr) {
        u = arena->used;
        p = arena->peak;
    }
    if (used != nullptr) {
        *used = u;
    }
    if (peak != nullptr) {
        *peak = p;
    }
}
