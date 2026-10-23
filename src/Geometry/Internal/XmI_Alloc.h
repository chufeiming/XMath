/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Alloc.h
 *  模块:   geometry（L10 计算几何） / internal（层内动态内存基元）
 *  职责:   层内临时缓冲的**唯一**取内存途径：经 Core 分配原语申请、显式判 NULL
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 为什么本层零 `std::vector`**：本仓以 `-fno-exceptions` 构建（根
 *      `CMakeLists.txt`）⇒ 容器一旦增长就向堆申请，分配失败抛 `std::bad_alloc`
 *      ⇒ `std::terminate` ⇒ **进程终止**，而不是返回 `XM_OOM` ⇒ 与 25 篇 §3
 *      「分配失败必须被处理：`XM_OOM` 是正常返回码，不是异常」直接冲突
 *      （28 篇 D-45 ③）。故层内的临时缓冲一律走 Core 的分配原语
 *      （`XmMem_Realloc` / `XmMem_Free`；Core 的契约里 `XmMem_Realloc` 的
 *      `ptr = NULL` 入参**等价 `XmMem_Alloc`** ⇒ 首分配与扩容走同一条路）并
 *      **显式判 NULL** ⇒ 失败返回
 *      `XM_OOM` 且**不写任何出参**（22 篇 §3.1）。
 *
 *      **R2 为什么不用 Arena**：Core 的 `XmMem_Alloc` @note 写「库内临时数据一律走
 *      Arena」，但 Arena **只支持整体释放**（不支持单块回收）⇒ 缓冲增长时旧块
 *      无法回收 ⇒ 峰值内存按「每次增长都留一份」累计。本层的缓冲是**变长**的
 *      （`push_back` 语义）⇒ 逐块释放更贴合 ⇒ 取 `XmMem_Realloc`（失败时原块
 *      **保持有效**，契约见 `XMath/Core/Mem.h`）⇒ 增长失败不丢已有数据。
 *
 *      **R3 为什么必须做溢出检测**：25 篇 §2 要求「尺寸乘积溢出 ⇒ 用 64 位中间量
 *      检测」⇒ `count * sizeof(T)` 必须在**乘法之前**判，否则回绕会得到一个
 *      「看起来很小」的申请量 ⇒ 越界写。`CheckedBufferBytes` 是这条判定的**唯一**
 *      实现点（层内不留第二份）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status
 *  导出:   xm::geom 命名空间下的 CheckedBufferBytes、GeomBuf
 *  不变量: ① GeomBuf 析构必释放自己那块（无泄漏、无早退漏释放）；
 *          ② 分配失败时缓冲保持**原状**（元素个数与内容不变）；
 *          ③ 元素类型恒为可平凡复制（层内临时缓冲的元素全是 POD）
 *  线程:   confined（一个缓冲同一时刻仅一个线程使用）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（L10-D45：动态内存归口 —— 层内缓冲改走 Core 分配
 *                       原语；分配失败可报告为 XM_OOM，25 篇 §3）
 *============================================================================*/
#ifndef XMATH_GEOMETRY_INTERNAL_XMI_ALLOC_H
#define XMATH_GEOMETRY_INTERNAL_XMI_ALLOC_H

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <type_traits>

namespace xm {
namespace geom {

/**
 * @brief 缓冲区字节数的溢出检测（25 篇 §2「尺寸乘积溢出 ⇒ 用 64 位中间量检测」）。[INTERNAL]
 * @param[in]  count    元素个数；必须 >= 0。
 * @param[in]  elemSize 单元素字节数；必须 > 0。
 * @param[out] bytes    字节数（成功时写入）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM 参数非法（count 为负 / elemSize 非正 / out 为空）。
 * @retval XM_OOM       需求量溢出（超出可寻址范围 ⇒ 分配不可能成功）。
 * @note 判定在**乘法之前**完成 ⇒ 中间量不回绕（回绕 ⇒ 申请量变小 ⇒ 越界写）。
 */
inline XmStatus CheckedBufferBytes(int64_t count, int64_t elemSize, int64_t* bytes)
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

/**
 * @brief 层内临时缓冲：经 Core 分配原语申请，变长时经 `XmMem_Realloc` 扩容。[INTERNAL]
 * @note **取代标准库动态容器**：容器增长即向堆申请，且本仓禁异常 ⇒ 分配失败会
 *       `std::terminate`（进程终止）而非 `XM_OOM`（盒式头 R1）。
 * @note **失败时缓冲保持原状**：`Reserve` / `Resize` / `PushBack` 在分配失败时
 *       返回 `XM_OOM`，元素个数与已有内容**一字未动** ⇒ 调用方可安全地
 *       「失败即整体放弃」，不会读到半成品。
 * @warning 构造后必须判返回码：`XM_OOM` 时缓冲为空（`Size() == 0`、`Data() == nullptr`），
 *          此时使用 `Data()` 即崩。
 */
template <class T>
class GeomBuf {
public:
    static_assert(std::is_trivially_copyable<T>::value,
                  "GeomBuf 只承载可平凡复制的元素（层内临时缓冲的元素全是 POD）");

    GeomBuf() = default;

    /// 释放自己那块（析构是**唯一**的释放路径 ⇒ 任何早退分支都不会漏释放）
    ~GeomBuf()
    {
        XmMem_Free(data_);
    }

    GeomBuf(const GeomBuf&) = delete;
    GeomBuf& operator=(const GeomBuf&) = delete;

    /**
     * @brief 保证容量至少为 need 个元素（**倍增**口径）。[INTERNAL]
     * @param[in] need 需要的元素个数；必须 >= 0。
     * @return XmStatus 成功返回 XM_OK。
     * @retval XM_BAD_PARAM need 为负。
     * @retval XM_OOM       分配失败或需求量溢出（缓冲保持原状）。
     * @note 与 `Reserve` 的差别：倍增 ⇒ **反复追加不会每次都重分配**（`Reserve`
     *       是"恰好够用"口径 ⇒ 每次追加都要重分配 + 拷贝 ⇒ O(n²)）。
     */
    XmStatus EnsureCapacity(int64_t need)
    {
        if (need < 0) {
            return XM_BAD_PARAM;
        }
        if (need <= cap_) {
            return XM_OK;
        }
        return GrowTo(need, 0);
    }

    /**
     * @brief 预留容量（至少 count 个元素）。[INTERNAL]
     * @param[in] count 期望的元素个数；必须 >= 0。
     * @return XmStatus 成功返回 XM_OK。
     * @retval XM_BAD_PARAM count 为负。
     * @retval XM_OOM       分配失败或需求量溢出（缓冲保持原状）。
     * @note count <= 当前容量时**不**重新分配（复用既有块 ⇒ 反复调用不抖动）。
     */
    XmStatus Reserve(int64_t count)
    {
        if (count < 0) {
            return XM_BAD_PARAM;
        }
        if (count <= cap_) {
            return XM_OK;
        }
        return GrowTo(count, count);
    }

    /**
     * @brief 置元素个数为 count 并**清零**（新增与已有元素都写 0）。[INTERNAL]
     * @param[in] count 目标元素个数；必须 >= 0。
     * @return XmStatus 成功返回 XM_OK。
     * @retval XM_BAD_PARAM count 为负。
     * @retval XM_OOM       分配失败或需求量溢出（缓冲保持原状）。
     * @note 语义与 `std::vector<T>(n, T{})` 一致（清零 ⇒ 调用方可直接按下标读）。
     */
    XmStatus Resize(int64_t count)
    {
        if (count < 0) {
            return XM_BAD_PARAM;
        }
        if (count > cap_) {
            const XmStatus st = GrowTo(count, count);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
        }
        for (int64_t i = 0; i < count; ++i) {
            data_[i] = T{};
        }
        size_ = count;
        return XM_OK;
    }

    /**
     * @brief 置元素个数为 count（**不清零**；调用方须自行写满每个元素）。[INTERNAL]
     * @param[in] count 目标元素个数；必须 >= 0。
     * @return XmStatus 成功返回 XM_OK。
     * @retval XM_BAD_PARAM count 为负。
     * @retval XM_OOM       分配失败或需求量溢出（缓冲保持原状）。
     */
    XmStatus ResizeNoInit(int64_t count)
    {
        if (count < 0) {
            return XM_BAD_PARAM;
        }
        if (count > cap_) {
            const XmStatus st = GrowTo(count, count);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
        }
        size_ = count;
        return XM_OK;
    }

    /**
     * @brief 追加一个元素（容量不足 ⇒ 扩容）。[INTERNAL]
     * @param[in] v 待追加的元素。
     * @return XmStatus 成功返回 XM_OK。
     * @retval XM_OOM 分配失败（缓冲保持原状：元素个数不变）。
     */
    XmStatus PushBack(const T& v)
    {
        if (size_ >= cap_) {
            const XmStatus st = GrowTo(size_ + 1, 0);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
        }
        data_[size_] = v;
        ++size_;
        return XM_OK;
    }

    /// 清空（元素个数归零；**不**释放已申请的块 ⇒ 复用容量）
    void Clear()
    {
        size_ = 0;
    }

    /**
     * @brief 弹出最后一个元素（元素个数减一；内容不变）。[INTERNAL]
     * @note 调用方保证缓冲**非空**（与 `std::vector::pop_back` 同口径）。
     */
    void PopBack()
    {
        --size_;
    }

    /**
     * @brief 用另一个缓冲的内容**覆盖**本缓冲（元素个数随源；容量尽量复用）。[INTERNAL]
     * @param[in] src 源缓冲（只读）。
     * @return XmStatus 成功返回 XM_OK。
     * @retval XM_OOM 分配失败（缓冲保持原状）。
     * @note 语义与 `std::vector::operator=` 一致（源为空 ⇒ 本缓冲也为空）。
     */
    XmStatus AssignFrom(const GeomBuf& src)
    {
        const XmStatus st = ResizeNoInit(src.Size());
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        for (int64_t i = 0; i < src.Size(); ++i) {
            data_[i] = src[i];
        }
        return XM_OK;
    }

    /// 元素个数
    int64_t Size() const
    {
        return size_;
    }

    /// 已申请的容量（元素个数）
    int64_t Capacity() const
    {
        return cap_;
    }

    /// 元素首地址（长度 = Size()）；空缓冲时为 nullptr
    T* Data()
    {
        return data_;
    }

    /// 元素首地址（只读）
    const T* Data() const
    {
        return data_;
    }

    /// 第 i 个元素（调用方保证 i 合法）
    T& operator[](int64_t i)
    {
        return data_[i];
    }

    /// 第 i 个元素（只读；调用方保证 i 合法）
    const T& operator[](int64_t i) const
    {
        return data_[i];
    }

    /// 与另一个缓冲交换内容（两者各自仍持有自己那块内存）
    void Swap(GeomBuf& other)
    {
        T* const d = data_;
        const int64_t s = size_;
        const int64_t c = cap_;
        data_ = other.data_;
        size_ = other.size_;
        cap_ = other.cap_;
        other.data_ = d;
        other.size_ = s;
        other.cap_ = c;
    }

private:
    /**
     * @brief 把容量扩到至少 need 个元素。[INTERNAL]
     * @param[in] need    至少需要的元素个数。
     * @param[in] exactHint > 0 时按该值定容（`Reserve` / `Resize` 的"恰好够用"口径）；
     *                   == 0 时按倍增口径（`PushBack` 的增长口径）。
     * @return XmStatus 成功返回 XM_OK。
     * @retval XM_OOM 分配失败或需求量溢出（缓冲保持原状）。
     */
    XmStatus GrowTo(int64_t need, int64_t exactHint)
    {
        int64_t newCap = cap_;
        if (exactHint > 0) {
            newCap = exactHint;
        } else {
            /* 倍增前先判溢出：`cap_ * 2` 在 `cap_ > INT64_MAX / 2` 时是**有符号溢出**
             * （UB）⇒ 先封顶 ⇒ 随后的 `CheckedBufferBytes` 把"封顶值"判成
             * "需求量溢出 ⇒ XM_OOM"（而不是 UB）。 */
            newCap = (cap_ > (INT64_MAX / 2)) ? INT64_MAX : ((cap_ > 0) ? (cap_ * 2) : 8);
            if (newCap < need) {
                newCap = need;
            }
        }
        if (newCap < need) {
            newCap = need;
        }
        if (newCap <= cap_) {
            return XM_OK;
        }
        int64_t bytes = 0;
        const XmStatus st = CheckedBufferBytes(newCap, static_cast<int64_t>(sizeof(T)), &bytes);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        void* raw = nullptr;
        const XmStatus rs = XmMem_Realloc(data_, static_cast<size_t>(bytes), &raw);
        if (!XM_SUCCEEDED(rs)) {
            /* 分配失败必须被处理（25 篇 §3）：报 XM_OOM，**不**让进程终止；
             * `XmMem_Realloc` 的契约保证失败时原块**保持有效** ⇒ 已有元素不丢。 */
            return rs;
        }
        data_ = static_cast<T*>(raw);
        cap_ = newCap;
        return XM_OK;
    }

    T* data_{nullptr}; ///< 元素块（经 Core 分配原语申请）
    int64_t size_{0};  ///< 元素个数
    int64_t cap_{0};   ///< 已申请容量（元素个数）
};

/**
 * @brief 排序一个层内缓冲的元素（**就地**排序）。[INTERNAL]
 * @param[in,out] buf  待排序的缓冲。
 * @param[in]     less 比较器（同 `std::sort`）。
 * @note **空缓冲不调 `std::sort`**：`std::sort(nullptr, nullptr)` 在形式上是空指针
 *       算术（UB）⇒ UBSan 会报 "applying zero offset to null pointer" ⇒ 显式跳过。
 * @note 本函数被 ≥2 个实现文件使用（凸包 / Delaunay）⇒ 按 01 篇 §7.2 提升到本
 *       私有头，**禁止各文件私持重复实现**（两处实现必然漂移）。
 */
template <class T, class Less>
void SortBuf(GeomBuf<T>& buf, Less less)
{
    if (buf.Size() > 1) {
        std::sort(buf.Data(), buf.Data() + buf.Size(), less);
    }
}

} /* namespace geom */
} /* namespace xm */

#endif /* XMATH_GEOMETRY_INTERNAL_XMI_ALLOC_H */
