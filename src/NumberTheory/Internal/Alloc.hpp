/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Alloc.hpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / internal（层内动态内存出口）
 *  职责:   层内**唯一**的动态内存取用途径：经 Core 分配原语申请的可增长缓冲
 *          （分配失败 ⇒ XM_OOM，绝不终止进程）与字节数溢出检测助手
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本层零标准库动态容器**：本仓以 `-fno-exceptions` 构建（根
 *      `CMakeLists.txt`）⇒ `std::vector` / `std::string` 分配失败会走
 *      `operator new` 的失败路径 ⇒ **进程直接终止**，**不是** `XM_OOM` ⇒ 与
 *      25 篇 §3「分配失败必须被处理」直接冲突。故本层的全部动态数据走本头的
 *      `XmI_Buffer`：内存经 `XmMem_Alloc` / `XmMem_Realloc` 申请（**分配器可
 *      注入** ⇒ 宿主内存池是唯一接入口），失败**显式判 NULL** 并返回
 *      `XM_OOM`（28 篇 D-45 ③）。
 *
 *      **R2 缓冲只承载 POD 元素**：本仓禁 placement new（22 篇 §4 的 L004
 *      门禁明文判红）⇒ 缓冲的内存是 `XmMem_Alloc` 给的**裸块** ⇒ 元素只能
 *      是**平凡可复制**的 POD（元素的对象期由缓冲自己管：增长时按位搬移、
 *      缩短时按位丢弃）。非 POD 的值类型（如本层的 `XmIBigInt` 家族）**不得**
 *      放进本缓冲 ⇒ 它们的存储必须是**内联定长**的（见 `Types.hpp` 的
 *      `XmIBigInt`）。
 *
 *      **R3 字节数先判溢出再申请**：元素个数 × 元素字节数在**申请之前**用
 *      64 位中间量检测（25 篇 §2「尺寸乘积溢出 ⇒ 用 64 位中间量检测」）⇒
 *      溢出时返回 `XM_OOM`（需求量超出可寻址范围 ⇒ 分配不可能成功）⇒ 绝不
 *      把一个已经回绕的尺寸递给分配器。
 *
 *      **R4 缓冲是移动语义、不可拷贝**：拷贝一份缓冲要么共享（别名陷阱），要么
 *      再申请一次内存（多一次分配失败点）⇒ 本层一律用**移动**或**就地改写**
 *      代替拷贝；确需"复制内容"的场合由调用方显式逐元素处理（层内的幅值拷贝
 *      是**定长内联**的 ⇒ 天然不可失败）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status
 *  导出:   xm::numtheory 命名空间内的 XmI_CheckedBytes 与 XmI_Buffer
 *  不变量: ① 缓冲的已用字节数恒 ≤ 容量字节数；
 *          ② 申请失败时缓冲**保持原状**（原块仍有效、元素不变）；
 *          ③ 元素恒为平凡可复制的 POD（静态断言保证）
 *  线程:   confined（缓冲由调用方独占；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（L1 动态内存归口：经 Core 分配原语的层内缓冲）
 *============================================================================*/
#ifndef XMATH_NUMBERTHEORY_INTERNAL_ALLOC_H
#define XMATH_NUMBERTHEORY_INTERNAL_ALLOC_H

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <type_traits>

namespace xm {
namespace numtheory {

/// 缓冲区字节数的溢出检测（25 篇 §2：尺寸乘积溢出 ⇒ 用 64 位中间量检测）
/// @param[in]  count    元素个数；必须 >= 0
/// @param[in]  elemSize 单元素字节数；必须 > 0
/// @param[out] bytes    字节数（成功时写入）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_BAD_PARAM 参数非法（count 为负 / elemSize 非正 / out 为空）。
/// @retval XM_OOM       需求量溢出（超出可寻址范围 ⇒ 分配不可能成功）。
inline XmStatus XmI_CheckedBytes(int64_t count, int64_t elemSize, int64_t* bytes)
{
    if ((count < 0) || (elemSize <= 0) || (bytes == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((count != 0) && (count > (INT64_MAX / elemSize))) {
        return XM_OOM;
    }
    *bytes = count * elemSize;
    return XM_OK;
}

/// 层内唯一的动态缓冲：内存经 Core 分配原语申请，分配失败 ⇒ `XM_OOM`
///
/// **为什么不用 `std::vector`**：本仓以 `-fno-exceptions` 构建 ⇒ 容器分配失败
/// 会抛 `std::bad_alloc` ⇒ **进程直接终止**，**不是** `XM_OOM` ⇒ 与 25 篇 §3
/// 「分配失败必须被处理」冲突（28 篇 D-45 ③：数学层禁用会抛异常的容器）。
///
/// **为什么只承载 POD**：本仓禁 placement new（22 篇 §4 的 L004 门禁）⇒ 缓冲
/// 持有的是 `XmMem_Alloc` 给的裸块 ⇒ 元素只能平凡可复制（静态断言保证）。
///
/// **失败语义**：申请失败时缓冲**保持原状**（原块仍有效、元素不变）⇒ 调用方
/// 只需把状态码往上抛，不必回滚。
template <class T>
class XmI_Buffer {
public:
    static_assert(std::is_trivially_copyable<T>::value,
                  "XmI_Buffer 只承载 POD（禁 placement new ⇒ 裸块里不能构造非平凡类型）");

    XmI_Buffer() = default;

    ~XmI_Buffer()
    {
        XmMem_Free(data_);
    }

    XmI_Buffer(const XmI_Buffer&) = delete;
    XmI_Buffer& operator=(const XmI_Buffer&) = delete;

    XmI_Buffer(XmI_Buffer&& other) noexcept
        : data_(other.data_), size_(other.size_), cap_(other.cap_)
    {
        other.data_ = nullptr;
        other.size_ = 0u;
        other.cap_ = 0u;
    }

    XmI_Buffer& operator=(XmI_Buffer&& other) noexcept
    {
        if (this != &other) {
            XmMem_Free(data_);
            data_ = other.data_;
            size_ = other.size_;
            cap_ = other.cap_;
            other.data_ = nullptr;
            other.size_ = 0u;
            other.cap_ = 0u;
        }
        return *this;
    }

    /// 预留容量（至少 n 个元素）；容量足够时**不重新申请**
    /// @param[in] n 目标容量（元素个数）
    /// @return XmStatus 成功返回 XM_OK。
    /// @retval XM_OOM 需求量溢出或分配失败（缓冲保持原状）。
    XmStatus Reserve(size_t n)
    {
        if (n <= cap_) {
            return XM_OK;
        }
        int64_t bytes = 0;
        const XmStatus st = XmI_CheckedBytes(static_cast<int64_t>(n), static_cast<int64_t>(sizeof(T)),
                                              &bytes);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        void* raw = nullptr;
        const XmStatus a = (data_ == nullptr)
                                ? XmMem_Alloc(static_cast<size_t>(bytes), &raw)
                                : XmMem_Realloc(data_, static_cast<size_t>(bytes), &raw);
        if (!XM_SUCCEEDED(a)) {
            /* XM_OOM：原块保持有效（Core 的契约）⇒ 缓冲不变 */
            return a;
        }
        data_ = static_cast<T*>(raw);
        cap_ = n;
        return XM_OK;
    }

    /// 调整长度（增长时新元素**按位清零**，缩短时尾部按位丢弃）
    /// @param[in] n 目标长度（元素个数）
    /// @return XmStatus 成功返回 XM_OK。
    /// @retval XM_OOM 需求量溢出或分配失败（缓冲保持原状）。
    XmStatus Resize(size_t n)
    {
        if (n > size_) {
            const XmStatus st = Reserve(n);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            std::memset(static_cast<void*>(data_ + size_), 0, (n - size_) * sizeof(T));
        }
        size_ = n;
        return XM_OK;
    }

    /// 追加一个元素
    /// @param[in] v 待追加元素（按位复制）
    /// @return XmStatus 成功返回 XM_OK。
    /// @retval XM_OOM 分配失败（缓冲保持原状）。
    XmStatus PushBack(T v)
    {
        const XmStatus st = Reserve(size_ + 1u);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        data_[size_] = v;
        size_ += 1u;
        return XM_OK;
    }

    /// 清空（长度归零；容量保留）
    void Clear()
    {
        size_ = 0u;
    }

    /// 截短（长度收敛到 n；不释放容量）
    void Truncate(size_t n)
    {
        if (n < size_) {
            size_ = n;
        }
    }

    /// 与另一个缓冲**交换内容**（不复制元素 ⇒ 零分配）
    void Swap(XmI_Buffer& other) noexcept
    {
        T* tmp_data = data_;
        const size_t tmp_size = size_;
        const size_t tmp_cap = cap_;
        data_ = other.data_;
        size_ = other.size_;
        cap_ = other.cap_;
        other.data_ = tmp_data;
        other.size_ = tmp_size;
        other.cap_ = tmp_cap;
    }

    size_t Size() const { return size_; }  ///< 元素个数
    bool Empty() const { return (size_ == 0u); } ///< 是否为空
    T* Data() { return data_; }             ///< 元素首地址（长度 = Size()）
    const T* Data() const { return data_; } ///< 元素首地址（同上）

    T& operator[](size_t i) { return data_[i]; }              ///< 第 i 个元素（调用方保证 i 合法）
    const T& operator[](size_t i) const { return data_[i]; }  ///< 第 i 个元素（同上）

private:
    T* data_ = nullptr; ///< 元素块（Core 分配器给的裸块）
    size_t size_ = 0u;  ///< 已用元素数
    size_t cap_ = 0u;   ///< 容量（元素数）
};

} /* namespace numtheory */
} /* namespace xm */

#endif /* XMATH_NUMBERTHEORY_INTERNAL_ALLOC_H */
