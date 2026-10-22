/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Binding.cpp
 *  模块:   platform（L11 数值平台） / binding（语言绑定的 C ABI 接缝与语义）
 *  职责:   值语义与只读借用两种取数模式的接缝、租约与写入拒绝
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 只读借用是**零拷贝**的，值语义是**必然拷贝**的**：两种模式的
 *      代价差异是绑定层的核心事实 ⇒ 模式由**不同的 API** 表达（不是同一个
 *      函数加一个标志位），调用方从入口就知道代价。
 *
 *      **R2 写入请求一律被拒**：本层**不暴露可写引用语义**（15 篇 §4.6 规则 3）。
 *      绑定层拿到的是 `const void*` 的元素基址，写入在类型层面即被挡住；
 *      本函数把这条规则变成**可断言的负路径**（恒返回 XM_UNSUPPORTED）。
 *
 *      **R3 租约持有缓冲的一份引用**：借用视图在租约有效期内必须保持数据
 *      有效 ⇒ 租约 retain 一次；租约失效时调用方归还（释放租约视图）。
 *
 *      **R4 本层不做绑定实现**：Q-01 未裁定（默认行为："M4 前不做绑定，先把
 *      C ABI 与视图语义定死"）⇒ 本文件只提供**接缝与语义**，不含任何语言
 *      绑定的技术栈（也**不引入**第三方依赖）。
 *------------------------------------------------------------------------------
 *  依赖:   platform/binding（公共面）、platform/array（公共面）
 *  导出:   XmPlatform_BindingLeaseView、XmPlatform_BindingCheckLease、
 *          XmPlatform_BindingRequestWrite、XmPlatform_BindingValueCopy
 *  不变量: 只读借用产出的视图与源视图共享同一缓冲且元素基址为 const；
 *          值语义副本与源视图互不影响；写入请求恒被拒
 *  线程:   immutable（纯函数；引用计数的增减非原子 ⇒ 同一缓冲不得并发 retain）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——绑定语义接缝）
 *============================================================================*/
#include "XMath/Platform/Binding.h"

#include "Internal/PlatformInternal.h"

extern "C" XmStatus XmPlatform_BindingLeaseView(const XmArrayView* view, XmBindingLease* lease,
                                                  XmArrayView* out)
{
    if ((view == nullptr) || (lease == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmPlatform_ValidateArrayView(view);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    XmArrayView leased = *view;                    // 描述符副本：零拷贝共享同一缓冲
    if ((leased.owner != nullptr) && (leased.retain != nullptr)) {
        (void)leased.retain(leased.owner);         // 租约持有缓冲的一份引用
        leased.flags |= XM_ARRAY_FLAG_OWNED;
    }

    XmBindingLease out_lease{};
    out_lease.structSize = static_cast<uint32_t>(sizeof(XmBindingLease));
    out_lease.owner      = leased.owner;
    out_lease.expireTick = 0U;                     // 0 = 不限（须显式释放）

    *lease = out_lease;
    *out   = leased;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_BindingCheckLease(const XmBindingLease* lease)
{
    if (lease == nullptr) {
        return XM_BAD_PARAM;
    }
    if (lease->structSize != static_cast<uint32_t>(sizeof(XmBindingLease))) {
        return XM_BAD_PARAM;
    }
    return XM_OK;
}

extern "C" XmStatus XmPlatform_BindingRequestWrite(const XmBindingLease* lease)
{
    (void)lease;
    // 恒拒绝：可写引用语义**不在**本层的边界面上（15 篇 §4.6 规则 3）。
    return XM_UNSUPPORTED;
}

extern "C" XmStatus XmPlatform_BindingValueCopy(const XmArrayView* view, void* dst, int64_t dstBytes,
                                                 XmErrBound* err)
{
    return XmPlatform_ArrayAsContiguousCopy(view, dst, dstBytes, err);
}
