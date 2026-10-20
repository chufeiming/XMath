/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Mem.h
 *  模块:   core（L0 底座） / mem（内存与作用域分配器）
 *  职责:   库内统一内存出口：可注入分配器、通用堆接口与作用域 Arena
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R4 禁裸 new/delete/malloc/free，内存只走 XmMem/XmArena**：本库同时提供
 *      数值内核与容器密集的算法层（稀疏矩阵、拟合、区间算术），临时数据量大且短命；
 *      逐个释放既慢又易漏（漏一次即内存泄漏，ASan 会把它变成 CI 红）。统一出口
 *      让"内存从哪来、到哪去"只有一个答案，也让宿主的内存池接入点唯一。
 *
 *      **R5 Arena 只支持整体释放，不支持单块回收**：单块释放需要空闲链与合并，
 *      引入碎片与复杂度；作用域级整体释放的语义清晰，且天然给出内存峰值上界
 *      （可配额 ⇒ 可防"炸弹输入"）。调用方若需要长期存活的对象，不应放进 Arena。
 *
 *      **R6 分配器可注入**：宿主把库接到自己的内存池是大装配场景的实需；注入后
 *      通用堆与 Arena 走**同一**注入点，不留旁路——旁路即配额与统计的漏洞。
 *      注入是**进程级**而非会话级：中途切换会让旧内存用新分配器释放，故接口约定
 *      "切换前须保证无存活内存"。
 *------------------------------------------------------------------------------
 *  依赖:   core/status
 *  导出:   XmAllocFn、XmMem_SetAllocator、XmMem_Alloc、XmMem_Realloc、XmMem_Free、
 *          XmArena、XmArena_Create、XmArena_Destroy、XmArena_Alloc、XmArena_Reset、
 *          XmArena_AskUsage
 *  不变量: Arena 的每次分配 8 字节对齐；Reset 后已取指针全部失效；
 *          全部分配/释放都经过注入分配器（宿主池无旁路）；
 *          XmMem_Alloc(size=0) 成功且 *out == NULL；
 *          Arena 在创建时快照分配器，其生命周期内不随全局切换而变
 *  线程:   ctx-confined（一个 Arena 同一时刻仅一个线程使用）；
 *          XmMem_SetAllocator 为进程级写，须由宿主保证串行
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/
#ifndef XMATH_CORE_MEM_H
#define XMATH_CORE_MEM_H

#include <stddef.h>

#include "XMath/Core/Status.h"

#ifdef __cplusplus
extern "C" {
#endif

/// 分配函数指针类型（宿主内存池对接点）
/// 语义：size>0 分配/重分配；ptr!=NULL 且 size==0 释放；失败返回 NULL
/// @note 返回的指针须至少 **8 字节对齐**（Arena 的对齐承诺依赖此契约）
typedef void* (*XmAllocFn)(void* ptr, size_t size, void* user);

/**
 * @brief 注入库分配器（对接宿主内存池）。[STABLE]
 * @param[in] fn   分配函数；传 NULL 恢复默认分配器。
 * @param[in] user 透传给 fn 的用户上下文。
 * @return XmStatus 成功返回 XM_OK。
 * @note 进程级全局（非会话级）：分配器必须在任何 Arena 创建前就位。
 * @warning 切换前宿主须保证不存在由旧分配器分配且尚需释放的内存
 *          （中途切换会让旧内存用新分配器释放）。
 * @see XmAllocFn
 */
XmStatus XmMem_SetAllocator(XmAllocFn fn, void* user);

/**
 * @brief 通用堆分配（走注入分配器）。[STABLE]
 * @param[in]  size 请求字节数；0 时返回成功且 *out == NULL。
 * @param[out] out  分配得到的指针（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @retval XM_OOM       分配失败。
 * @note 供上层小对象使用（IO 缓冲、回调返回数组）；库内临时数据一律走 Arena。
 * @see XmMem_Free()
 */
XmStatus XmMem_Alloc(size_t size, void** out);

/**
 * @brief 通用堆重分配（走注入分配器）。[STABLE]
 * @param[in]  ptr  原指针（NULL 等价 XmMem_Alloc）。
 * @param[in]  size 新字节数；0 等价 XmMem_Free 且 *out == NULL。
 * @param[out] out  新指针（失败时不写，原块保持有效）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @retval XM_OOM       分配失败。
 * @see XmMem_Alloc()
 */
XmStatus XmMem_Realloc(void* ptr, size_t size, void** out);

/**
 * @brief 通用堆释放（走注入分配器；NULL 安全）。[STABLE]
 * @param[in] ptr 待释放指针；NULL 时无操作。
 * @note 只可释放由 XmMem_Alloc/XmMem_Realloc 产生的指针；Arena 内块不支持单块释放
 *       （整体释放语义，见盒式头 R5）。
 * @see XmMem_Alloc()
 */
void XmMem_Free(void* ptr);

/// 作用域分配器（不透明类型）：整体释放，不支持单块回收
/// 布局与实现细节私有（src/Core/Base/Mem.cpp），调用方只经 XmArena_* 接口访问
typedef struct XmArena XmArena;

/**
 * @brief 创建作用域分配器。[STABLE]
 * @param[in]  capacity 字节配额上限；0 表示不限。
 * @param[out] out      新建的 Arena（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @retval XM_OOM      无法分配控制结构。
 * @note 配额是防"炸弹输入"的第一道闸门：超限返回 XM_OOM 而非无限增长。
 * @see XmArena_Destroy()
 */
XmStatus XmArena_Create(size_t capacity, XmArena** out);

/**
 * @brief 销毁 Arena，整体释放所有块。[STABLE]
 * @param[in] arena 目标 Arena；NULL 时无操作。
 * @note 不支持单块回收：整体释放把"泄漏"从一类 bug 变成不可能。
 * @see XmArena_Reset()
 */
void XmArena_Destroy(XmArena* arena);

/**
 * @brief 从 Arena 分配内存（8 字节对齐）。[STABLE]
 * @param[in]  arena 目标 Arena。
 * @param[in]  size  请求字节数；0 时返回成功且 *out == NULL。
 * @param[out] out   分配得到的指针。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM arena 或 out 为空。
 * @retval XM_OOM       超出配额或系统内存不足。
 * @warning Reset 后此前取出的指针全部失效（不可再访问）。
 * @see XmArena_Reset()
 */
XmStatus XmArena_Alloc(XmArena* arena, size_t size, void** out);

/**
 * @brief 重置 Arena（保留块，游标归零）。[STABLE]
 * @param[in] arena 目标 Arena；NULL 时无操作。
 * @note 峰值用量保持不变，便于配额审计。
 * @warning 已取出的指针全部失效。
 * @see XmArena_AskUsage()
 */
void XmArena_Reset(XmArena* arena);

/**
 * @brief 查询 Arena 当前用量与峰值。[STABLE]
 * @param[in]  arena 目标 Arena（NULL 时输出 0）。
 * @param[out] used  当前已用字节（可空）。
 * @param[out] peak  历史峰值字节（可空）。
 * @note 峰值是内存调优与配额设定的依据（PERF 标注点常用）。
 * @see XmArena_Reset()
 */
void XmArena_AskUsage(const XmArena* arena, size_t* used, size_t* peak);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_CORE_MEM_H */
