/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Layout.cpp
 *  模块:   core（L0 底座） / layout（存储序重排原语）
 *  职责:   行主序 ↔ 列主序的位精确内存重排原语的实现（全仓唯一实现点）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **下标算术只有一份**：列主序元素 (r, c) 的源下标恒为 `c * lda + r`，行主序
 *      元素 (r, c) 的目标下标恒为 `r * cols + c`（15 篇 §4.1 的存储序裁定）。
 *      这两条式子写在**同一个模板**里，typed 档（f64）与字节档只提供各自的
 *      "元素复制"策略 ⇒ 两档的口径不可能分叉（单一实现点，00 篇 §3.2 / D-13）。
 *
 *      **溢出必须判坏参数，不得静默截断**：矩阵尺寸与跨度都来自调用方，
 *      `rows * cols`、字节规模与"跨度方向上的最大元素下标"都要在动手前算一遍
 *      ⇒ 越界与溢出都在搬运**之前**被拒绝（与 L11 的 `XmPlatform_ArrayView`
 *      同款要求）。下标算术若放任溢出，算出来的地址会指向缓冲之外 ⇒ 静默
 *      读错内存，而不是报一个错。
 *
 *      **跨度下界同理，且两侧对称**：列主序的 `lda` 是相邻两列首元素的元素间隔
 *      ⇒ `lda < rows` 时相邻列**重叠**（元素 (r,c) 与 (r,c+1) 指向同一处）⇒ 重排
 *      读到的是错位内存 ⇒ 静默算错；行主序侧的目标跨度 `ldc` 下界恒为 `rows`
 *      ⇒ ⇒ 两侧统一取「**跨度 ≥ 该跨度方向上块的自身长度**」（26 篇 A-199）⇒
 *      ⇒ 列主序侧的校验是 `lda < rows` ⇒ **可接受的输入集合收紧**（行为变更）。
 *
 *      **不做字节序转换**：外部缓冲区是**宿主序**（调用方自己的内存）⇒ 这里只
 *      做元素搬运；字节序归一只属于序列化格式的职责（15 篇 §4.7 的交接三要素
 *      只含布局 / 标量类型 / 所有权）。
 *------------------------------------------------------------------------------
 *  依赖:   core/layout（公共面）
 *  导出:   XmCore_CopyColumnMajorToRowMajor、XmCore_CopyRowMajorToColumnMajor、
 *          XmCore_CopyColumnMajorToRowMajorBytes
 *  不变量: 搬运后 dst[r*cols+c] 与源元素逐位相同；失败路径不写 dst / err；
 *          成功路径恒写 err 的 {0, 0}；列主序侧的跨度下界恒为 lda >= rows
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（W15：L0-Core 落地布局重排原语）
 *      2026-10-25  rev2  **列主序侧的跨度下界由 `lda < cols` 改为 `lda < rows`**
 *                      （26 篇 A-199 / A-198 的落地，W-N7i）：旧口径允许
 *                      「`cols` ≤ `lda` < `rows`」⇒ 相邻列重叠 ⇒ 静默算错 ⇒ 与行主序
 *                      侧 `ldc < rows` 不对称 ⇒ ⇒ 两处校验（typed 档 / 字节档）
 *                      同步收紧；**行为变更**（该区间现在判 XM_BAD_PARAM）⇒
 *                      公共 API 签名与 ABI 零漂移（只改校验与注释）
 *============================================================================*/

#include "XMath/Core/Layout.h"

#include <cstdint>
#include <cstring>

namespace xm {
namespace layout {

namespace {

/// int64 上界（尺寸与下标的硬上限）
constexpr int64_t kMaxI64 = INT64_MAX;

/// 列主序 → 行主序的**下标算术**（唯一实现点）
/// @param rows 行数；@param cols 列数；@param lda 列主序行跨度
/// @param copy 元素复制策略：copy(源元素下标, 目标元素下标)
template <class Copy>
void ReorderColumnMajorToRowMajor(int64_t rows, int64_t cols, int64_t lda, Copy copy)
{
    for (int64_t r = 0; r < rows; ++r) {
        for (int64_t c = 0; c < cols; ++c) {
            copy(c * lda + r, r * cols + c);
        }
    }
}

/// 行主序 → 列主序的**下标算术**（唯一实现点）
/// @param rows 行数；@param cols 列数；@param ldc 目标列主序的行跨度
/// @param copy 元素复制策略：copy(源元素下标, 目标元素下标)
template <class Copy>
void ReorderRowMajorToColumnMajor(int64_t rows, int64_t cols, int64_t ldc, Copy copy)
{
    for (int64_t r = 0; r < rows; ++r) {
        for (int64_t c = 0; c < cols; ++c) {
            copy(r * cols + c, c * ldc + r);
        }
    }
}

/// 形状校验：行数 / 列数须为正，元素总数不得溢出 int64
/// @note 失败一律判 XM_BAD_PARAM 且**不写出参**（22 篇 §3.1）
XmStatus CheckShape(int64_t rows, int64_t cols)
{
    if ((rows <= 0) || (cols <= 0)) {
        return XM_BAD_PARAM;
    }
    if (rows > (kMaxI64 / cols)) {
        return XM_BAD_PARAM;                        // 元素总数溢出 int64
    }
    return XM_OK;
}

/// 跨度校验：跨度方向上的最大元素下标不得溢出 int64
/// @param blocks 跨度方向的块数（列主序侧 = 列数）
/// @param stride 跨度方向的步长（列主序侧 = 行跨度）
/// @param inner  块内元素数（列主序侧 = 行数）
/// @note 判据：`maxIndex = (blocks - 1) * stride + (inner - 1)` 必须 <= INT64_MAX
XmStatus CheckStride(int64_t blocks, int64_t stride, int64_t inner)
{
    if (blocks <= 1) {
        return XM_OK;                               // 单块 ⇒ 无跨度乘法
    }
    if (stride > ((kMaxI64 - (inner - 1)) / (blocks - 1))) {
        return XM_BAD_PARAM;                        // 最大元素下标溢出
    }
    return XM_OK;
}

/// 跨度方向上的最大元素下标（调用前须已通过 CheckStride）
/// @param blocks 跨度方向的块数；@param stride 步长；@param inner 块内元素数
int64_t MaxIndex(int64_t blocks, int64_t stride, int64_t inner)
{
    if (blocks <= 1) {
        return inner - 1;
    }
    return ((blocks - 1) * stride) + (inner - 1);
}

/// 字节规模是否装得进 int64（防下标乘以元素宽度后溢出）
/// @param elemCount 元素个数；@param elemBytes 单元素字节宽度
bool FitsInt64(int64_t elemCount, int64_t elemBytes)
{
    return elemCount <= (kMaxI64 / elemBytes);
}

} /* namespace */

} /* namespace layout */
} /* namespace xm */

extern "C" XmStatus XmCore_CopyColumnMajorToRowMajor(const double* src, int64_t rows, int64_t cols,
                                                        int64_t lda, double* dst, XmErrBound* err)
{
    if ((src == nullptr) || (dst == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmStatus st = xm::layout::CheckShape(rows, cols);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (lda < rows) {
        return XM_BAD_PARAM;                        // 行跨度不足 ⇒ 相邻列重叠 ⇒ 越界读
    }
    st = xm::layout::CheckStride(cols, lda, rows);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int64_t maxSrc = xm::layout::MaxIndex(cols, lda, rows);
    if (!xm::layout::FitsInt64(maxSrc, static_cast<int64_t>(sizeof(double)))) {
        return XM_BAD_PARAM;                        // 源缓冲字节规模溢出 int64
    }
    if (!xm::layout::FitsInt64(rows * cols, static_cast<int64_t>(sizeof(double)))) {
        return XM_BAD_PARAM;                        // 目标缓冲字节规模溢出 int64
    }

    xm::layout::ReorderColumnMajorToRowMajor(rows, cols, lda,
                                              [src, dst](int64_t srcIdx, int64_t dstIdx) {
                                                  dst[dstIdx] = src[srcIdx];
                                              });
    err->abs = 0.0;                                 // 位精确搬运 ⇒ 误差恒为 0
    err->rel = 0.0;
    return XM_OK;
}

extern "C" XmStatus XmCore_CopyRowMajorToColumnMajor(const double* src, int64_t rows, int64_t cols,
                                                        int64_t ldc, double* dst, XmErrBound* err)
{
    if ((src == nullptr) || (dst == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmStatus st = xm::layout::CheckShape(rows, cols);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (ldc < rows) {
        return XM_BAD_PARAM;                        // 行跨度不足 ⇒ 越界写
    }
    st = xm::layout::CheckStride(cols, ldc, rows);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int64_t maxDst = xm::layout::MaxIndex(cols, ldc, rows);
    if (!xm::layout::FitsInt64(maxDst, static_cast<int64_t>(sizeof(double)))) {
        return XM_BAD_PARAM;                        // 目标缓冲字节规模溢出 int64
    }
    if (!xm::layout::FitsInt64(rows * cols, static_cast<int64_t>(sizeof(double)))) {
        return XM_BAD_PARAM;                        // 源缓冲字节规模溢出 int64
    }

    xm::layout::ReorderRowMajorToColumnMajor(rows, cols, ldc,
                                              [src, dst](int64_t srcIdx, int64_t dstIdx) {
                                                  dst[dstIdx] = src[srcIdx];
                                              });
    err->abs = 0.0;                                 // 位精确搬运 ⇒ 误差恒为 0
    err->rel = 0.0;
    return XM_OK;
}

extern "C" XmStatus XmCore_CopyColumnMajorToRowMajorBytes(const void* src, int64_t rows, int64_t cols,
                                                            int64_t lda, int64_t elemBytes, void* dst)
{
    if ((src == nullptr) || (dst == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (elemBytes <= 0) {
        return XM_BAD_PARAM;
    }
    XmStatus st = xm::layout::CheckShape(rows, cols);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (lda < rows) {
        return XM_BAD_PARAM;                        // 行跨度不足 ⇒ 相邻列重叠 ⇒ 越界读
    }
    st = xm::layout::CheckStride(cols, lda, rows);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int64_t maxSrc = xm::layout::MaxIndex(cols, lda, rows);
    if (!xm::layout::FitsInt64(maxSrc, elemBytes)) {
        return XM_BAD_PARAM;                        // 源缓冲字节规模溢出 int64
    }
    if (!xm::layout::FitsInt64(rows * cols, elemBytes)) {
        return XM_BAD_PARAM;                        // 目标缓冲字节规模溢出 int64
    }

    const auto* srcBytes = static_cast<const unsigned char*>(src);
    auto* dstBytes = static_cast<unsigned char*>(dst);
    xm::layout::ReorderColumnMajorToRowMajor(rows, cols, lda,
                                              [srcBytes, dstBytes, elemBytes](int64_t srcIdx,
                                                                               int64_t dstIdx) {
                                                  std::memcpy(dstBytes + (dstIdx * elemBytes),
                                                              srcBytes + (srcIdx * elemBytes),
                                                              static_cast<std::size_t>(elemBytes));
                                              });
    return XM_OK;
}
