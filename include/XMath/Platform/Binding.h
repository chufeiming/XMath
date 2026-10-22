/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Binding.h
 *  模块:   platform（L11 数值平台） / binding（语言绑定的 C ABI 接缝与语义）
 *  职责:   值语义与只读借用两种取数模式的接缝、租约与写入拒绝
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本头只交付"可供绑定使用的 C ABI 接缝"，不交付任何绑定实现**：
 *      Q-01（是否提供 Python 绑定）**未裁定**，其默认行为是"M4 前不做绑定，
 *      先把 C ABI 与视图语义定死"（28 篇 §2）。本仓禁第三方依赖（AGENTS.md
 *      §8）⇒ 本层**不引入** pybind11 / nanobind，也**不承诺**任何绑定技术栈。
 *
 *      **R2 C-09（值语义 vs 引用语义）尚未裁定**：本头因此**同时**提供两种
 *      取数入口——`XmPlatform_BindingValueCopy()`（值语义：数据副本）与
 *      `XmPlatform_BindingLeaseView()`（只读借用：零拷贝）。**本头不承诺**
 *      任何一种为最终语义；它承诺的是"两种模式都可用、且可写引用**不**暴露"。
 *      裁定之后，绑定实现方按裁定选一种即可，**无需改动本头的 ABI**。
 *
 *      **R3 不暴露可写引用**：把可写别名交给绑定层，等于把别名分析与并发写
 *      的正确性（悬垂、竞态）交给无法做静态分析的动态语言 ⇒ 本层的边界上
 *      只有"值"与"只读借用"两种模式（15 篇 §4.6）。写入需求必须先
 *      `XmPlatform_BindingValueCopy()` 复制一份。
 *
 *      **R4 只读借用受租约约束**：租约（`XmBindingLease`）记录借用的缓冲句柄
 *      与到期计数 ⇒ 绑定层在租约有效期内持有视图，过期后必须重新取数。
 *      本层**不提供**"视图是否仍有效"的检查（那会引入竞态 ⇒ 检查本身无意义，
 *      15 篇 §4.3），只提供"租约本身是否合规"的静态校验。
 *
 *      **R5 租约不含可写能力**：租约只表达"借用 + 有效期"，不含任何写权限位
 *      ⇒ 绑定层无法从租约推出"可以写"。
 *------------------------------------------------------------------------------
 *  依赖:   core/status（XmStatus 与错误码）、core/precision（XmErrBound）、
 *          platform/array（XmArrayView）
 *  导出:   XmBindingMode、XmBindingLease、XmPlatform_BindingLeaseView、
 *          XmPlatform_BindingCheckLease、XmPlatform_BindingRequestWrite、
 *          XmPlatform_BindingValueCopy
 *  不变量: 只读借用产出的视图**不提供**任何可写能力（写入一律被拒）；
 *          值语义副本与源视图**互不影响**（改副本不回流）；
 *          失败路径一律不写出参
 *  线程:   immutable（全部为纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——绑定语义接缝）
 *============================================================================*/
#ifndef XMATH_PLATFORM_BINDING_H
#define XMATH_PLATFORM_BINDING_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Platform/Array.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 绑定取数模式（枚举即 ABI：值固定，只追加） [STABLE]
typedef enum XmBindingMode {
    XM_BINDING_VALUE   = 0, ///< 值语义：返回数据副本，修改不回流
    XM_BINDING_VIEW_RO = 1  ///< 只读借用视图：零拷贝，**只读**，受租约约束
} XmBindingMode;

/**
 * 只读借用的租约。[STABLE]
 * @note 调用方必须填 `structSize`；尾部 `reserved` 保证 `sizeof` 固定
 *       （22 篇 §2.1 布局稳定）。
 * @note 本结构体**不含任何写权限位** ⇒ 持有租约不等于持有写权限。
 */
typedef struct XmBindingLease {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmBindingLease)
    void*    owner;      ///< 缓冲句柄（借用期间有效）；外部内存时为 NULL
    uint64_t expireTick; ///< 租约到期计数；0 = 不限（须显式释放）
    uint8_t  reserved[8];///< 保留；必须置 0
} XmBindingLease;

/**
 * @brief 取一份**只读借用**视图（零拷贝）并给出租约。[STABLE]
 * @param[in]  view  源视图。
 * @param[out] lease 产出的租约（失败时不写）。
 * @param[out] out   产出的只读借用视图（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM view / lease / out 为空；视图非法。
 * @note 产出视图与源视图**共享同一缓冲**：借用法是零拷贝的代价（别名）。
 * @note 租约的 `owner` 取自源视图的 `owner`（外部内存时为 NULL ⇒ 寿命归调用方）。
 * @warning 本函数**不延长**外部缓冲区的寿命；借用视图在租约到期前必须失效。
 * @see XmPlatform_BindingRequestWrite()
 */
XmStatus XmPlatform_BindingLeaseView(const XmArrayView* view, XmBindingLease* lease,
                                      XmArrayView* out);

/**
 * @brief 校验租约本身是否合规（静态检查）。[STABLE]
 * @param[in] lease 待校验租约。
 * @return XmStatus 合规返回 XM_OK。
 * @retval XM_BAD_PARAM lease 为空；lease->structSize 不匹配。
 * @note 本函数**不**检查被借用的数据是否仍然有效（那需要竞态下的检查 ⇒
 *       检查本身无意义，15 篇 §4.3）。
 * @see XmPlatform_BindingLeaseView()
 */
XmStatus XmPlatform_BindingCheckLease(const XmBindingLease* lease);

/**
 * @brief 请求以**可写**方式借用视图——**一律被拒**。[STABLE]
 * @param[in] lease 租约（可空：空指针同样被拒）。
 * @return XmStatus 恒返回 XM_UNSUPPORTED。
 * @note 本层**不暴露可写引用语义**：可写别名会让绑定层无法保证别名分析与
 *       并发写的正确性（悬垂、竞态）（15 篇 §4.6）。需要写入时，调用方先用
 *       `XmPlatform_BindingValueCopy()` 取一份副本。
 * @see XmPlatform_BindingValueCopy()
 */
XmStatus XmPlatform_BindingRequestWrite(const XmBindingLease* lease);

/**
 * @brief 取一份**值语义**副本（必然拷贝，改动不回流）。[STABLE]
 * @param[in]  view     源视图。
 * @param[out] dst      目标缓冲（调用方所有）；至少容纳
 *                      `XmPlatform_ArrayBytes()` 报告的字节数。
 * @param[in]  dstBytes 目标缓冲字节数；不足 ⇒ XM_BAD_PARAM。
 * @param[out] err      误差界（成功时恒被写入；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM view / dst / err 为空；视图非法；dstBytes 不足。
 * @note 本操作**按位精确**（只搬运字节）⇒ `err` 恒为精确（abs = rel = 0）。
 * @note 副本与源视图**互不影响**：修改副本不会回流到源缓冲（值语义）。
 * @see XmPlatform_BindingLeaseView()
 */
XmStatus XmPlatform_BindingValueCopy(const XmArrayView* view, void* dst, int64_t dstBytes,
                                      XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_PLATFORM_BINDING_H */
