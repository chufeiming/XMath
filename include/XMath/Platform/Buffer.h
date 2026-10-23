/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Buffer.h
 *  模块:   platform（L11 数值平台） / buffer（拥有型缓冲与引用计数）
 *  职责:   XmBuffer 的创建 / 引用计数 / 释放，以及缓冲到视图的接线
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本层的拥有型对象只有 `XmBuffer` 一个**：视图是**非拥有型 POD**，
 *      数值对象应当是值语义（22 篇 §6），共享用 `shared_ptr` 表达会把"数值
 *      语义"与"资源语义"搅在一起 ⇒ 引用计数只用于**资源句柄**（15 篇 §2.3）。
 *
 *      **R2 内存只走 `Core/Mem.h` 的出口**：本库承诺"全部分配/释放都经过注入
 *      分配器（宿主池无旁路）"（Mem.h 盒式头 R4）⇒ 本层不自建 malloc/free
 *      通路，否则宿主的内存池会出现旁路（配额与统计的漏洞）。
 *
 *      **R3 布局私有**：不透明类型的布局不进 ABI（23 篇 §4 的冻结范围）⇒
 *      `XmBuffer` 只经 `XmPlatform_Buffer*` 接口访问。
 *
 *      **R4 引用计数的语义是"缓冲寿命"而不是"数值共享"**：视图派生自缓冲时
 *      持有一份引用，调用方释放视图即归还；数值本身仍是值语义（拷贝视图不会
 *      拷贝数据，但修改数据是调用方自己的事）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status（XmStatus 与错误码）、core/mem（分配器出口）、
 *          platform/array（XmDType 与 XmArrayView）
 *  导出:   XmBuffer、XmBufferInfo、XmPlatform_BufferCreate、
 *          XmPlatform_BufferRetain、XmPlatform_BufferRelease、
 *          XmPlatform_BufferQuery、XmPlatform_BufferData、XmPlatform_BufferView
 *  不变量: 新建缓冲的引用计数恒为 1；引用计数归零时缓冲被释放且 data 失效；
 *          `BufferView` 产出的视图带 `XM_ARRAY_FLAG_OWNED` 且 owner 非空；
 *          失败路径一律不写出参
 *  线程:   引用计数的增减**非原子**（ctx-confined）：同一缓冲不得被多线程并发
 *          retain/release；需要并发共享时由调用方自行加锁
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——拥有型缓冲）
 *      2026-10-23  rev2  撤回 `XM_OOM` 承诺（公共头与实现不一致 ⇒ 公共面在说谎）：
 *                      `XmPlatform_BufferView` 是零拷贝接线、整函数无任何分配
 *                      ⇒ 可返回码集 = {XM_BAD_PARAM, XM_OK}；失败码集为
 *                      {XM_BAD_PARAM} ⇒ 删掉该 `@retval` 行并订正 `@note`
 *============================================================================*/
#ifndef XMATH_PLATFORM_BUFFER_H
#define XMATH_PLATFORM_BUFFER_H

#include "XMath/Core/Status.h"
#include "XMath/Platform/Array.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 拥有型缓冲句柄（不透明类型：布局私有，只经 XmPlatform_Buffer* 接口访问） [STABLE]
typedef struct XmBuffer XmBuffer;

/**
 * 缓冲的只读状态快照。[STABLE]
 * @note 调用方必须填 `structSize`；本结构体尾部 `reserved` 保证 `sizeof` 固定
 *       （22 篇 §2.1 布局稳定）。
 */
typedef struct XmBufferInfo {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmBufferInfo)
    int64_t  bytes;      ///< 缓冲区字节数
    int64_t  refCount;   ///< 当前引用计数；新建缓冲为 1
    uint8_t  owned;      ///< 1 = 由本库分配；0 = 外部内存（owner==NULL 的视图）
    uint8_t  reserved[7];///< 保留；必须置 0
} XmBufferInfo;

/**
 * @brief 分配一块拥有型缓冲。[STABLE]
 * @param[in]  bytes 字节数；0 表示"分配 0 字节"（成功且 *out 为有效句柄）。
 * @param[out] out   新建的缓冲句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空；bytes 为负。
 * @retval XM_OOM       内存不足（宿主分配器返回 NULL）。
 * @note 新建缓冲的引用计数为 1；内容**未初始化**（调用方自行写入）。
 * @see XmPlatform_BufferRelease()
 */
XmStatus XmPlatform_BufferCreate(int64_t bytes, XmBuffer** out);

/**
 * @brief 增加缓冲的引用计数。[STABLE]
 * @param[in] buffer 目标缓冲。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM buffer 为空。
 * @note 引用计数非原子 ⇒ 同一缓冲不得被多线程并发 retain/release。
 * @see XmPlatform_BufferRelease()
 */
XmStatus XmPlatform_BufferRetain(XmBuffer* buffer);

/**
 * @brief 减少缓冲的引用计数；归零时释放缓冲。[STABLE]
 * @param[in] buffer 目标缓冲；NULL 时无操作。
 * @note 归零时缓冲的数据一并释放，此后任何指向该数据的指针失效。
 * @see XmPlatform_BufferRetain()
 */
void XmPlatform_BufferRelease(XmBuffer* buffer);

/**
 * @brief 查询缓冲的状态。[STABLE]
 * @param[in]  buffer 目标缓冲。
 * @param[out] out   状态快照（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM buffer 或 out 为空；out->structSize 不匹配。
 * @see XmPlatform_BufferCreate()
 */
XmStatus XmPlatform_BufferQuery(const XmBuffer* buffer, XmBufferInfo* out);

/**
 * @brief 取缓冲的数据基址（供调用方读写）。[STABLE]
 * @param[in]  buffer 目标缓冲。
 * @param[out] out   数据基址（失败时不写）；字节数为 0 时为 NULL。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM buffer 或 out 为空。
 * @note 返回的指针**归缓冲所有**：缓冲释放后失效；调用方不得 `free` 它。
 * @see XmPlatform_BufferView()
 */
XmStatus XmPlatform_BufferData(const XmBuffer* buffer, void** out);

/**
 * @brief 由缓冲构造行主序视图（**零拷贝**，视图持有缓冲的一份引用）。[STABLE]
 * @param[in]  buffer 目标缓冲（须已 retain 一份或由调用方保证存活）。
 * @param[in]  dtype  元素类型。
 * @param[in]  dims   各维长度（ndim > 0 时必须非空）；恒须 >= 0。
 * @param[in]  ndim   维数；0 = 标量（此时 dims 可为 NULL）；上限 XM_MAX_DIMS。
 * @param[out] out    产出的视图（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM buffer / dims / out 为空；dtype 不可用（仅接受 F32/F64/I32/I64/BOOL，`XM_DTYPE_INVALID` 亦不接受）；ndim 越界；
 *         维长为负；元素总字节数超过缓冲字节数。
 * @note 产出视图的 `owner` / `retain` / `release` 三元组已接线 ⇒ 视图持有
 *       缓冲的一份引用；**必须**由调用方调用 `XmPlatform_ArrayViewRelease()`
 *       归还（视图是 POD、无析构）。
 * @note 本函数是**零拷贝接线**、**不分配任何内存**（引用计数直接在调用方的
 *       缓冲上递增）⇒ **失败码集只有 `XM_BAD_PARAM`**（**没有** `XM_OOM`：
 *       整条路径不经任何分配器）。
 * @warning 视图存活期间缓冲不得被释放到引用计数归零；视图自身的那一份引用
 *          正是为此而存在。
 * @see XmPlatform_ArrayViewRelease()
 */
XmStatus XmPlatform_BufferView(XmBuffer* buffer, XmDType dtype, const int64_t* dims, int32_t ndim,
                                XmArrayView* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_PLATFORM_BUFFER_H */
