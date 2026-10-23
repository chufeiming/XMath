/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_SampleBuf.hpp
 *  模块:   stats（L8 随机数与统计） / internal（层内私有工具）
 *  职责:   样本**排序副本**的堆缓冲（走 Core 的分配原语；分配失败可报告为 XM_OOM）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **长度由调用方给定 ⇒ 无可证上界 ⇒ 只能走 ③**：分位数与单样本 KS 都要在
 *      **调用方样本的排序副本**上排序（12 篇 §4.7：调用方的数组是只读的 ⇒ 就地
 *      排序是违约），副本长度 = 样本长度 = **调用方控制** ⇒ 路线 ①「有界分配」
 *      （收窄公共面上界）在**语义上不可能**：收窄样本长度上限就是收窄本层的功能面
 *      （28 篇 D-45 ②）⇒ 只能走 ③：经 Core 的 `XmMem_Alloc` 申请并**显式判
 *      NULL** ⇒ 分配失败返回 `XM_OOM` 而**不是**让进程终止（25 篇 §3）。
 *
 *      **不用标准库动态容器**：全仓编译带 `-fno-exceptions` ⇒ `std::vector` 的
 *      分配失败走 `std::terminate`（**进程终止**）⇒ 与「分配失败必须被处理：
 *      `XM_OOM` 是正常返回码」直接冲突（L9 的 `AdBuf` 同款理由，13 篇 §7.10）。
 *
 *      **字节数在相乘之前查溢出**：`count` 是 `int64_t`，`count × sizeof(double)`
 *      在 `count > SIZE_MAX/8` 时**回绕** ⇒ 得到一个**偏小**的字节数 ⇒ 申请成功
 *      却越界写 ⇒ 必须**在相乘之前**判；不可表示的申请与"分配失败"取**同一码**
 *      （`XM_OOM`）⇒ 二者的可观测后果相同（拿不到缓冲），且**不新增**公共码。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem（XmMem_Alloc / XmMem_Free）、core/status
 *  导出:   xm::stats::SampleBuf
 *  不变量: ① 析构必释放（无泄漏、无双重释放）；
 *          ② Alloc 失败 ⇒ 缓冲保持为空且返回 XM_OOM；
 *          ③ Alloc 成功 ⇒ Data() 指向 count 个 double 的连续块（8 字节对齐）
 *  线程:   confined（实例由调用方在栈上持有；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（W23-L8：L8 动态内存与分配失败的处置，28 篇 D-45 ③）
 *============================================================================*/
#ifndef XMATH_STATS_INTERNAL_XMI_SAMPLEBUF_H
#define XMATH_STATS_INTERNAL_XMI_SAMPLEBUF_H

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"

#include <cstddef>
#include <cstdint>

namespace xm {
namespace stats {

/// 样本的**排序副本**缓冲（走 Core 的分配原语；分配失败可报告为 `XM_OOM`）
/// @note 本类型取代标准库动态容器：容器增长即向堆申请，且本仓禁异常 ⇒ 分配失败
///       会 `std::terminate`（进程终止）而非 `XM_OOM`（盒式头 R2）。
/// @note 实例是**调用方在栈上持有的值对象** ⇒ 无全局可变状态（22 篇 §5）。
class SampleBuf {
public:
    SampleBuf() = default;
    ~SampleBuf();

    SampleBuf(const SampleBuf&) = delete;
    SampleBuf& operator=(const SampleBuf&) = delete;

    /// 申请 `count` 个 double 的缓冲（失败 ⇒ `XM_OOM`；缓冲保持为空）
    /// @param[in] count 元素个数（须 >= 1）
    /// @return XmStatus 成功返回 XM_OK。
    /// @retval XM_BAD_PARAM count <= 0。
    /// @retval XM_OOM       分配失败，或申请量在 `size_t` 上不可表示。
    XmStatus Alloc(int64_t count);

    /// 缓冲首地址（长度 = Size()；未成功申请时为 NULL）
    double* Data() const { return data_; }

    /// 元素个数（未成功申请时为 0）
    int64_t Size() const { return size_; }

private:
    double* data_{nullptr};  ///< 堆缓冲（经 `XmMem_Alloc`；非空时由本类释放）
    int64_t size_{0};         ///< 元素个数
};

inline SampleBuf::~SampleBuf()
{
    XmMem_Free(data_);
    data_ = nullptr;
    size_ = 0;
}

inline XmStatus SampleBuf::Alloc(int64_t count)
{
    if (count <= 0) {
        return XM_BAD_PARAM;
    }
    /* ★ 字节数在**相乘之前**查溢出：count × 8 回绕 ⇒ 申请到偏小的块 ⇒ 越界写 */
    const size_t maxCount = SIZE_MAX / sizeof(double);
    if (static_cast<uint64_t>(count) > static_cast<uint64_t>(maxCount)) {
        return XM_OOM;  ///< 申请量不可表示 ⇒ 与"分配失败"同码（拿不到缓冲）
    }
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(static_cast<size_t>(count) * sizeof(double), &raw);
    if (!XM_SUCCEEDED(st)) {
        /* 分配失败必须被处理（25 篇 §3）：报 XM_OOM，**不**让进程终止 */
        return st;
    }
    data_ = static_cast<double*>(raw);
    size_ = count;
    return XM_OK;
}

} /* namespace stats */
} /* namespace xm */

#endif /* XMATH_STATS_INTERNAL_XMI_SAMPLEBUF_H */
