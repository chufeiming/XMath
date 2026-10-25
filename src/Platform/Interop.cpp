/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Interop.cpp
 *  模块:   platform（L11 数值平台） / interop（外部缓冲区交入）
 *  职责:   外部（BLAS / LAPACK / 调用方自有）行主序与列主序缓冲区的交入
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 两条路径分成两个 API**：行主序 ⇒ 零拷贝视图；列主序 ⇒ 必然拷贝。
 *      合成一个"自动判断"的接口，调用方从名字上看不出有没有拷贝 ⇒ 基准名与
 *      性能报告会失真（15 篇 §4.2 的纪律：必然拷贝的操作必须可辨识）。
 *
 *      **R2 外部缓冲区的寿命归调用方**：交入的视图 `owner` / `retain` /
 *      `release` 三元组**皆空** ⇒ 本层既不代管，也不假装能检测它是否已失效
 *      （15 篇 §4.3）。视图存活期间调用方不得释放或重分配那块内存。
 *
 *      **R3 `lda` 必须校验，且下界随所声明的存储序而异**：列主序 ⇒ `lda` 是相邻
 *      两列首元素的元素间隔 ⇒ 不小于 `rows`（否则相邻列重叠 ⇒ 越界读 ⇒ 静默算错）；
 *      行主序 ⇒ `lda` 不小于 `cols`（行跨度须容纳一行）⇒ ⇒ 两侧的判据是同一条
 *      「**跨度 ≥ 该跨度方向上块的自身长度**」⇒ 一律 `XM_BAD_PARAM`（26 篇 A-199）。
 *
 *      **R4 重排原语的归属（诚实登记）**：按 15 篇 §1.3 的裁定，行 ↔ 列主序
 *      的**转换原语**应归 `Core/Layout.h`（L0-Core），以免 L3 的 LAPACK 后端
 *      反向依赖 L11（24 篇 §4 禁向上依赖）。实测（2026-10-23）：
 *      `include/XMath/Core/Layout.h` **已落地** ⇒ 本层的重排**改为向下调用**
 *      `XmCore_CopyColumnMajorToRowMajorBytes()`（L0-Core 的宽度泛型原语），
 *      **本文件不再持有第二份重排实现**（单一实现点：00 篇 §3.2 / D-13）。
 *      ⚠ 本层支持多种 dtype（F32 / F64 / I32 / I64 / BOOL）⇒ 调用**宽度泛型**
 *      的字节档而非 f64 档；f64 档是 Core 的**精度档**入口（见 Core/Layout.h）。
 *------------------------------------------------------------------------------
 *  依赖:   platform/interop（公共面）、platform/internal（层内基元）、
 *          core/layout（行 ↔ 列主序重排原语，唯一的重排实现点）
 *  导出:   XmPlatform_ViewFromRowMajor、XmPlatform_ViewFromColumnMajor
 *  不变量: 交入的视图 owner / retain / release 恒为 NULL；列主序语义下
 *          lda < rows、行主序语义下 lda < cols 一律判 XM_BAD_PARAM；
 *          失败路径一律不写出参
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——外部缓冲区交入）
 *      2026-10-23  rev2  重排原语改为**向下调用** `Core/Layout.h` 的宽度泛型
 *                        原语 ⇒ 删除本层内的那份重排实现（全仓只留一份）
 *      2026-10-25  rev3  **跨度下界按存储序分口径 + 容量口径对齐**
 *                        （26 篇 A-198 / A-199，W-N7i）：① 列主序路径的校验由
 *                        「`lda` 不小于 `cols`」改为「`lda` 不小于 `rows`」⇒ 与行主序
 *                        侧的 `ldc` 下界**对称**（统一为「跨度 ≥ 该跨度方向上块的
 *                        自身长度」）⇒ **可接受的输入集合收紧（行为变更）**：落在
 *                        「`cols` ≤ `lda` < `rows`」的调用方现在判 XM_BAD_PARAM；
 *                        ② 行主序路径的下界**保持**「`lda` 不小于 `cols`」不变
 *                        （该路径 `lda` 不参与地址计算，收紧它只会误拒合法的行主序
 *                        调用点 ⇒ 无收益）⇒ 公共 API 签名与 ABI 零漂移
 *============================================================================*/
#include "XMath/Platform/Interop.h"

#include "XMath/Core/Layout.h"

#include "Internal/PlatformInternal.h"

namespace {

/// 校验外部缓冲区描述的公共部分（行数 / 列数 / 元素宽度）
/// @note **跨度下界不在此校验**：下界依**所声明的存储序**而异（列主序 ⇒ `lda`
///       不小于 `rows`；行主序 ⇒ 不小于 `cols`）⇒ 由两条入口各自校验 ⇒
///       **一条判据一处实现**，不把两种语义揉进公共判据里（26 篇 A-199）。
XmStatus CheckForeign(const XmForeignView* foreign, int64_t* count)
{
    if (foreign == nullptr) {
        return XM_BAD_PARAM;
    }
    if (foreign->structSize != static_cast<uint32_t>(sizeof(XmForeignView))) {
        return XM_BAD_PARAM;
    }
    if (xm::platform::DTypeWidth(foreign->dtype) == 0) {
        return XM_BAD_PARAM;
    }
    if ((foreign->rows < 0) || (foreign->cols < 0)) {
        return XM_BAD_PARAM;
    }
    if ((foreign->rows != 0) && (foreign->cols != 0) && (foreign->data == nullptr)) {
        return XM_BAD_PARAM;
    }
    int64_t n = foreign->rows;
    if ((foreign->cols != 0) && (n > (INT64_MAX / foreign->cols))) {
        return XM_BAD_PARAM;                       // 尺寸乘积溢出
    }
    n *= foreign->cols;
    if (count != nullptr) {
        *count = n;
    }
    return XM_OK;
}

} /* namespace */

extern "C" XmStatus XmPlatform_ViewFromRowMajor(const XmForeignView* foreign, XmArrayView* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = CheckForeign(foreign, nullptr);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (foreign->columnMajor != 0U) {
        return XM_BAD_PARAM;                       // 本接口只接受行主序
    }
    if (foreign->lda < foreign->cols) {
        return XM_BAD_PARAM;                       // 行主序：行跨度须容纳一行
    }
    XmArrayView view{};
    view.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
    view.dtype      = foreign->dtype;
    view.ndim       = 2;
    view.dims[0]    = foreign->rows;
    view.dims[1]    = foreign->cols;
    xm::platform::FillRowMajorStrides(&view);
    view.data    = foreign->data;
    view.owner   = nullptr;                        // 外部内存：寿命归调用方
    view.retain  = nullptr;
    view.release = nullptr;
    if (xm::platform::IsContiguous(&view)) {
        view.flags |= XM_ARRAY_FLAG_CONTIGUOUS;
    }
    *out = view;
    return XM_OK;
}

extern "C" XmStatus XmPlatform_ViewFromColumnMajor(const XmForeignView* foreign, void* dst,
                                                     int64_t dstBytes, XmArrayView* out,
                                                     int64_t* needed)
{
    if ((out == nullptr) || (needed == nullptr)) {
        return XM_BAD_PARAM;
    }
    int64_t count = 0;
    const XmStatus st = CheckForeign(foreign, &count);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (foreign->columnMajor == 0U) {
        return XM_BAD_PARAM;                       // 本接口只接受列主序
    }
    if (foreign->lda < foreign->rows) {
        return XM_BAD_PARAM;                       // 列主序：行跨度须容纳一列
    }                                           //   （否则相邻列重叠 ⇒ 越界读）
    const int64_t width = static_cast<int64_t>(xm::platform::DTypeWidth(foreign->dtype));
    if ((count > 0) && (count > (INT64_MAX / width))) {
        return XM_BAD_PARAM;
    }
    const int64_t need = count * width;
    if (dstBytes < need) {
        *needed = need;                            // 两段式：写需求数（22 篇 §3.1）
        return XM_OVERFLOW;
    }
    if ((need > 0) && (dst == nullptr)) {
        return XM_BAD_PARAM;
    }

    if (need > 0) {
        /* 重排**向下委托**给 L0-Core 的布局原语（唯一实现点，见文件头 R4）。
           本层支持多种 dtype ⇒ 调用**宽度泛型**的字节档；f64 档是 Core 的
           精度档入口（Core/Layout.h），此处不需要它。 */
        const XmStatus copySt = XmCore_CopyColumnMajorToRowMajorBytes(foreign->data, foreign->rows,
                                                                      foreign->cols, foreign->lda,
                                                                      width, dst);
        if (!XM_SUCCEEDED(copySt)) {
            return copySt;                            // 失败不写出参（22 篇 §3.1）
        }
    }

    XmArrayView view{};
    view.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
    view.dtype      = foreign->dtype;
    view.ndim       = 2;
    view.dims[0]    = foreign->rows;
    view.dims[1]    = foreign->cols;
    xm::platform::FillRowMajorStrides(&view);
    view.data    = dst;                           // 目标缓冲归调用方所有
    view.owner   = nullptr;
    view.retain  = nullptr;
    view.release = nullptr;
    if (xm::platform::IsContiguous(&view)) {
        view.flags |= XM_ARRAY_FLAG_CONTIGUOUS;
    }
    *needed = need;                               // 成功时也写需求字节数（两段式口径）
    *out   = view;
    return XM_OK;
}
