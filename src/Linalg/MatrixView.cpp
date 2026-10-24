/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   MatrixView.cpp
 *  模块:   linalg（L3 稠密线性代数） / matrix（存储与视图）
 *  职责:   视图构造（行主序/列主序/转置/panel）、视图校验、元素读取与行主序物化
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 索引公式对所有视图统一**：`V(r, c) = data[r*rowStride + c*colStride]`。
 *      转置视图的步距已按 07 篇 §2.1 的"步距互换"规则把转置折算进去，故索引处
 *      **不带分支**（见 Matrix.h 文件头 R3）。
 *
 *      **R2 panel 视图沿用源步距**：分块算法内部的 A / U / B 面板由同一结构表达
 *      （窄 stride 即可），无需另立类型（07 篇 §2.1）。因此 panel 不复制数据，
 *      列主序源同样能得到 panel 视图。
 *
 *      **R3 两个搬运入口的误差界恒为 `{0,0}`**：读元素与物化都只复制、不做算术
 *      ⇒ 结果与源**逐位相同** ⇒ 误差恒为 0（03 篇 §3.1）⇒ 按 03 篇 §8 范式 1
 *      的例外形态①必须带 `XmErrBound` 出参并恒填 `{0,0}`（先例：
 *      `XMath/Core/Layout.h` 的 `XmCore_CopyColumnMajorToRowMajor`）。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/matrix
 *  导出:   XmLinalg_MakeRowMajorView、XmLinalg_MakeColMajorView、XmLinalg_TransposeView、
 *          XmLinalg_PanelView、XmLinalg_ValidateView、XmLinalg_ViewAt、
 *          XmLinalg_ViewToRowMajor
 *  不变量: 产出视图的 reserved 恒为 0；步距恒 > 0；元素偏移恒在调用方缓冲内；
 *          两个搬运入口成功时 `err` 恒为 {0,0}、失败时不写
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev2  ViewAt / ViewToRowMajor 加 `XmErrBound* err`（必填；
 *                      成功恒填 {0,0}，失败不写）
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Matrix.h"

namespace {

/// 视图的公共填充（统一清零保留字段，避免逐处遗漏）
void FillView(XmMatrixView* out, double* data, int64_t rows, int64_t cols, int64_t rowStride,
              int64_t colStride, uint8_t transposed)
{
    out->data = data;
    out->rows = rows;
    out->cols = cols;
    out->rowStride = rowStride;
    out->colStride = colStride;
    out->transposed = transposed;
    for (int i = 0; i < 7; ++i) {
        out->reserved[i] = 0;
    }
}

} /* namespace */

XmStatus XmLinalg_MakeRowMajorView(double* data, int64_t rows, int64_t cols, XmMatrixView* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((rows < 0) || (cols < 0)) {
        return XM_BAD_PARAM;
    }
    if ((data == nullptr) && ((rows > 0) && (cols > 0))) {
        return XM_BAD_PARAM;
    }
    FillView(out, data, rows, cols, cols, 1, 0);
    return XM_OK;
}

XmStatus XmLinalg_MakeColMajorView(double* data, int64_t rows, int64_t cols, XmMatrixView* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((rows < 0) || (cols < 0)) {
        return XM_BAD_PARAM;
    }
    if ((data == nullptr) && ((rows > 0) && (cols > 0))) {
        return XM_BAD_PARAM;
    }
    FillView(out, data, rows, cols, 1, rows, 0);
    return XM_OK;
}

XmStatus XmLinalg_TransposeView(const XmMatrixView* src, XmMatrixView* out)
{
    if ((src == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmLinalg_ValidateView(src);
    if (st != XM_OK) {
        return st;
    }
    /* 07 篇 §2.1：rows/cols 互换、rowStride/colStride 互换、transposed = 1 */
    FillView(out, src->data, src->cols, src->rows, src->colStride, src->rowStride, 1);
    return XM_OK;
}

XmStatus XmLinalg_PanelView(const XmMatrixView* src, int64_t row0, int64_t col0, int64_t rows,
                             int64_t cols, XmMatrixView* out)
{
    if ((src == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmLinalg_ValidateView(src);
    if (st != XM_OK) {
        return st;
    }
    if ((row0 < 0) || (col0 < 0) || (rows < 0) || (cols < 0)) {
        return XM_BAD_PARAM;
    }
    if ((row0 + rows > src->rows) || (col0 + cols > src->cols)) {
        return XM_BAD_PARAM;
    }
    double* base = src->data;
    if (base != nullptr) {
        base += (row0 * src->rowStride) + (col0 * src->colStride);
    }
    FillView(out, base, rows, cols, src->rowStride, src->colStride, src->transposed);
    return XM_OK;
}

XmStatus XmLinalg_ValidateView(const XmMatrixView* v)
{
    if (v == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((v->rows < 0) || (v->cols < 0)) {
        return XM_BAD_PARAM;
    }
    if ((v->rowStride <= 0) || (v->colStride <= 0)) {
        return XM_BAD_PARAM;
    }
    if ((v->data == nullptr) && ((v->rows > 0) && (v->cols > 0))) {
        return XM_BAD_PARAM;
    }
    return XM_OK;
}

XmStatus XmLinalg_ViewAt(const XmMatrixView* v, int64_t r, int64_t c, double* out,
                          XmErrBound* err)
{
    if ((v == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmLinalg_ValidateView(v);
    if (st != XM_OK) {
        return st;
    }
    if ((r < 0) || (r >= v->rows) || (c < 0) || (c >= v->cols)) {
        return XM_BAD_PARAM;
    }
    *out = v->data[(r * v->rowStride) + (c * v->colStride)];
    // 位精确搬运 ⇒ 误差恒为 0（03 篇 §3.1；03 篇 §8 范式 1 例外形态①）
    err->abs = 0.0;
    err->rel = 0.0;
    return XM_OK;
}

XmStatus XmLinalg_ViewToRowMajor(const XmMatrixView* v, double* dst, XmErrBound* err)
{
    if ((v == nullptr) || (dst == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = XmLinalg_ValidateView(v);
    if (st != XM_OK) {
        return st;
    }
    for (int64_t r = 0; r < v->rows; ++r) {
        const double* src = v->data + (r * v->rowStride);
        double* out = dst + (r * v->cols);
        for (int64_t c = 0; c < v->cols; ++c) {
            out[c] = src[c * v->colStride];
        }
    }
    // 位精确搬运 ⇒ 误差恒为 0（03 篇 §3.1；03 篇 §8 范式 1 例外形态①）
    err->abs = 0.0;
    err->rel = 0.0;
    return XM_OK;
}
