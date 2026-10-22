/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestPlatformArray.cpp
 *  模块:   tests/Unit/Platform（L11 数值平台） / 数组与视图套件
 *  职责:   L11 多维数组/张量的 stride、广播、切片与零拷贝视图断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **零拷贝必须有机械证据，不是靠注释声明**：本套件断言三件事——
 *      ① 派生视图的 `data` 仍落在**原缓冲区**的地址区间内（不是新分配）；
 *      ② 派生视图的步长按**元素**计（不是字节）；
 *      ③ 必然拷贝类操作（`*_Copy`）产出的数据与朴素实现的逐位结果一致。
 *
 *      **失败不写出参逐条验证**（22 篇 §3.1）：负路径用哨兵缓冲检查"目标一个
 *      字节都没被改写"——尤其是 dtype 转换（两趟实现：第一趟全量校验）。
 *
 *      **本套件不测任何数学**：断言的是视图语义（stride / 广播 / 切片）与
 *      布局算术，不是数值算法（L11 只依赖 Core，24 篇 §2）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Platform/Array.h、XMath/Platform/Buffer.h
 *  导出:   XmTest_PlatformArray_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0；
 *          ③ 套件结束时无未归还的缓冲引用（引用计数回到创建值）
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-22  rev2  填充真实断言（L11-T1：容器、stride 视图与缓冲生命周期）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Platform/Array.h"
#include "XMath/Platform/Buffer.h"

#include <cmath>
#include <cstring>

namespace {

/// 套件用的 3×4 行主序样本
const int64_t kRows = 3;
const int64_t kCols = 4;

/// 样本元素值（全部可被 f32 精确表示 ⇒ 转换类断言可用 0 ULP）
double Sample(int64_t r, int64_t c)
{
    return static_cast<double>(r * kCols + c) * 1.5;
}

/// 哨兵填充（用于验证"失败不写出参"）
void FillSentinel(uint8_t* p, size_t n)
{
    std::memset(p, 0xA5, n);
}

/// 缓冲是否全为哨兵
bool IsSentinel(const uint8_t* p, size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        if (p[i] != 0xA5U) {
            return false;
        }
    }
    return true;
}

/// 两个双精度是否**逐位**相等（走 ULP 距离，不做浮点 == 比较）
bool Exact(double a, double b)
{
    return (xmt::UlpDistance(a, b) == 0);
}

/// 视图的元素基址是否落在 [base, base+bytes) 内（零拷贝的直接证据）
bool DataInside(const XmArrayView* view, const void* base, int64_t bytes)
{
    if (view->data == nullptr) {
        return false;
    }
    const uint8_t* lo = static_cast<const uint8_t*>(base);
    const uint8_t* hi = lo + static_cast<size_t>(bytes);
    const uint8_t* p  = static_cast<const uint8_t*>(view->data);
    return (p >= lo) && (p < hi);
}

} /* namespace */

extern "C" int XmTest_PlatformArray_Run(void)
{
    xmt::Case c;

    double sample[kRows * kCols];
    for (int64_t r = 0; r < kRows; ++r) {
        for (int64_t cc = 0; cc < kCols; ++cc) {
            sample[r * kCols + cc] = Sample(r, cc);
        }
    }
    const int64_t dims2[2] = {kRows, kCols};

    /* ── 构造与校验 ──────────────────────────────────────────────────────── */
    XmArrayView view{};
    c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F64, dims2, 2, sample, &view), XM_OK,
             "数组：构造行主序视图");
    c.Check(view.ndim == 2, "数组：维数为 2");
    c.Check(view.dims[0] == kRows && view.dims[1] == kCols, "数组：各维长度正确");
    c.Check(view.strides[0] == kCols && view.strides[1] == 1, "数组：步长以元素计（行主序）");
    c.Check((view.flags & XM_ARRAY_FLAG_CONTIGUOUS) != 0U, "数组：带 C 连续标志");
    c.Check(view.owner == nullptr && view.retain == nullptr && view.release == nullptr,
            "数组：外部内存视图的 owner/retain/release 皆空");
    c.Status(XmPlatform_ValidateArrayView(&view), XM_OK, "数组：视图自洽");

    c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F64, dims2, 2, sample, nullptr), XM_BAD_PARAM,
             "数组：空出参判坏参数");
    {
        const int64_t tooMany[2] = {2, 2};
        c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F64, tooMany, XM_MAX_DIMS + 1, sample, &view),
                 XM_BAD_PARAM, "数组：维数超过 XM_MAX_DIMS 判坏参数");
        const int64_t negative[2] = {2, -1};
        c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F64, negative, 2, sample, &view), XM_BAD_PARAM,
                 "数组：负维长判坏参数");
        const int64_t overflow[2] = {4611686018427387904LL, 4};   // 2^62 × 4 ⇒ 溢出 int64
        c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F64, overflow, 2, sample, &view), XM_BAD_PARAM,
                 "数组：尺寸乘积溢出判坏参数（不崩溃、不截断）");
        c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F64, nullptr, 2, sample, &view), XM_BAD_PARAM,
                 "数组：空维长数组判坏参数");
        {
            /* NOTE: 越界 dtype 用**显式哨兵** `XM_DTYPE_INVALID` 表达。
             * 早前本用例用 `memcpy` 造一个取值域外的枚举值（99），那是 **未定义
             * 行为**——读取取值域之外的枚举值本身就 UB ⇒ UBSan 判红
             * （`load of value 99, which is not a valid value for type 'XmDType'`，
             *  2026-10-23 实测）。公共头已补 `XM_DTYPE_INVALID` 哨兵（Array.h），
             *  ⇒ 该负路径既良定义又可测。 */
            c.Status(XmPlatform_MakeArrayView(XM_DTYPE_INVALID, dims2, 2, sample, &view),
                     XM_BAD_PARAM, "数组：非法 dtype 哨兵判坏参数");
        }
    }
    {
        XmArrayView bad = view;
        bad.structSize = 777U;
        c.Status(XmPlatform_ValidateArrayView(&bad), XM_BAD_PARAM, "数组：structSize 不匹配判坏参数");
        bad = view;
        bad.strides[1] = -1;
        c.Status(XmPlatform_ValidateArrayView(&bad), XM_BAD_PARAM, "数组：负步长判坏参数");
        bad = view;
        bad.data = nullptr;
        c.Status(XmPlatform_ValidateArrayView(&bad), XM_BAD_PARAM, "数组：空基址的非空视图判坏参数");
    }

    /* ── 尺寸算术 ────────────────────────────────────────────────────────── */
    {
        int64_t count = 0;
        int64_t bytes = 0;
        c.Status(XmPlatform_ArrayElementCount(&view, &count), XM_OK, "数组：元素总数查询");
        c.Check(count == kRows * kCols, "数组：元素总数 = 3×4");
        c.Status(XmPlatform_ArrayBytes(&view, &bytes), XM_OK, "数组：字节数查询");
        c.Check(bytes == kRows * kCols * 8, "数组：字节数 = 元素数 × 8");
        c.Status(XmPlatform_ArrayElementCount(&view, nullptr), XM_BAD_PARAM, "数组：空出参判坏参数");
    }

    /* ── 切片（零拷贝）───────────────────────────────────────────────────── */
    {
        const int64_t starts[2] = {1, 1};
        const int64_t counts[2] = {2, 3};
        XmArrayView slice{};
        c.Status(XmPlatform_ArraySlice(&view, starts, counts, &slice), XM_OK, "数组：切片成功");
        c.Check(slice.dims[0] == 2 && slice.dims[1] == 3, "数组：切片维长正确");
        c.Check(slice.strides[0] == view.strides[0] && slice.strides[1] == view.strides[1],
                "数组：切片沿用源步长（元素计）");
        c.Check(DataInside(&slice, sample, kRows * kCols * 8),
                "数组：切片基址仍落在原缓冲区内（零拷贝的直接证据）");
        c.Check(slice.data != view.data, "数组：切片基址指向被切出的首元素");
        {
            double got[6];
            c.Status(XmPlatform_ArrayAsContiguousCopy(&slice, got, sizeof got, nullptr),
                     XM_BAD_PARAM, "数组：物化时空误差界出参判坏参数");
        }
        {
            XmErrBound err = XmErrBound_Abs(1.0);
            double got[6];
            c.Status(XmPlatform_ArrayAsContiguousCopy(&slice, got, sizeof got, &err), XM_OK,
                     "数组：切片的物化成功");
            c.Check(Exact(err.abs, 0.0) && Exact(err.rel, 0.0), "数组：位精确物化的误差界为精确");
            bool same = true;
            for (int64_t r = 0; r < 2; ++r) {
                for (int64_t cc = 0; cc < 3; ++cc) {
                    if (!Exact(got[r * 3 + cc], Sample(r + 1, cc + 1))) {
                        same = false;
                    }
                }
            }
            c.Check(same, "数组：切片物化的元素值与源一致");
        }
        const int64_t badStarts[2] = {0, 9};
        const int64_t okCounts[2] = {1, 1};
        c.Status(XmPlatform_ArraySlice(&view, badStarts, okCounts, &slice), XM_BAD_PARAM,
                 "数组：切片越界判坏参数");
        const int64_t badCounts[2] = {1, 9};
        c.Status(XmPlatform_ArraySlice(&view, okCounts, badCounts, &slice), XM_BAD_PARAM,
                 "数组：切片长度越界判坏参数");
    }

    /* ── 重排 / 变形 / 扩维 / 去维（全部零拷贝）──────────────────────────── */
    XmArrayView permuted{};
    {
        const int32_t order[2] = {1, 0};
        c.Status(XmPlatform_ArrayPermute(&view, order, &permuted), XM_OK, "数组：重排成功");
        c.Check(permuted.dims[0] == kCols && permuted.dims[1] == kRows, "数组：重排后维长互换");
        c.Check(permuted.strides[0] == 1 && permuted.strides[1] == kCols, "数组：重排后步长互换");
        c.Check((permuted.flags & XM_ARRAY_FLAG_TRANSPOSED) != 0U, "数组：重排视图带 TRANSPOSED 标志");
        c.Check(permuted.data == view.data, "数组：重排不移动基址（零拷贝）");
        const int32_t badOrder[2] = {0, 0};
        c.Status(XmPlatform_ArrayPermute(&view, badOrder, &permuted), XM_BAD_PARAM,
                 "数组：非排列的轴序判坏参数");
    }
    {
        XmArrayView reshaped{};
        const int64_t flat[1] = {kRows * kCols};
        c.Status(XmPlatform_ArrayReshape(&view, flat, 1, &reshaped), XM_OK, "数组：连续视图变形成功");
        c.Check(reshaped.ndim == 1 && reshaped.dims[0] == kRows * kCols, "数组：变形后形状正确");
        c.Check(reshaped.strides[0] == 1, "数组：变形后步长为 1");
        c.Check(reshaped.data == view.data, "数组：变形不移动基址（零拷贝）");
        const int64_t wrong[1] = {kRows * kCols + 1};
        c.Status(XmPlatform_ArrayReshape(&view, wrong, 1, &reshaped), XM_BAD_PARAM,
                 "数组：元素数不符的变形判坏参数");
        c.Status(XmPlatform_ArrayReshape(&permuted, flat, 1, &reshaped), XM_BAD_PARAM,
                 "数组：非连续视图的变形判坏参数（不静默拷贝）");
    }
    {
        XmArrayView expanded{};
        c.Status(XmPlatform_ArrayExpandDims(&view, 1, &expanded), XM_OK, "数组：扩维成功");
        c.Check(expanded.ndim == 3 && expanded.dims[0] == kRows && expanded.dims[1] == 1 &&
                    expanded.dims[2] == kCols,
                "数组：扩维后形状正确");
        c.Check(expanded.data == view.data, "数组：扩维不移动基址（零拷贝）");
        c.Status(XmPlatform_ArrayExpandDims(&view, 5, &expanded), XM_BAD_PARAM,
                 "数组：越界轴号判坏参数");
    }
    {
        XmArrayView expanded{};
        XmArrayView squeezed{};
        c.Status(XmPlatform_ArrayExpandDims(&view, 1, &expanded), XM_OK, "数组：扩维（去维前置）");
        c.Status(XmPlatform_ArraySqueeze(&expanded, &squeezed), XM_OK, "数组：去维成功");
        c.Check(squeezed.ndim == 2 && squeezed.dims[0] == kRows && squeezed.dims[1] == kCols,
                "数组：去维后形状复原");
        c.Check(squeezed.data == view.data, "数组：去维不移动基址（零拷贝）");
    }

    /* ── 广播（0 步长）───────────────────────────────────────────────────── */
    {
        double column[3] = {10.0, 20.0, 30.0};
        const int64_t colDims[2] = {3, 1};
        XmArrayView col{};
        c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F64, colDims, 2, column, &col), XM_OK,
                 "数组：构造列向量视图");
        const int64_t target[2] = {3, 4};
        XmArrayView broad{};
        c.Status(XmPlatform_ArrayBroadcastTo(&col, target, 2, &broad), XM_OK, "数组：广播成功");
        c.Check(broad.strides[1] == 0, "数组：广播维的步长为 0");
        c.Check((broad.flags & XM_ARRAY_FLAG_BROADCAST) != 0U, "数组：广播视图带 BROADCAST 标志");
        c.Check(broad.data == col.data, "数组：广播不移动基址（零拷贝）");
        const int64_t badTarget[2] = {2, 5};      // 首维 3 → 2 不可广播
        c.Status(XmPlatform_ArrayBroadcastTo(&col, badTarget, 2, &broad), XM_BAD_PARAM,
                 "数组：形状不可广播判坏参数");
    }

    /* ── 物化与 dtype 转换（必然拷贝 + 误差界）───────────────────────────── */
    {
        XmErrBound err = XmErrBound_Abs(0.0);
        double got[kRows * kCols];
        c.Status(XmPlatform_ArrayAsContiguousCopy(&permuted, got, sizeof got, &err), XM_OK,
                 "数组：重排视图的物化成功");
        c.Check(Exact(err.abs, 0.0) && Exact(err.rel, 0.0), "数组：位精确物化的误差界为精确");
        bool same = true;
        for (int64_t r = 0; r < kRows; ++r) {
            for (int64_t cc = 0; cc < kCols; ++cc) {
                if (!Exact(got[cc * kRows + r], Sample(r, cc))) {
                    same = false;
                }
            }
        }
        c.Check(same, "数组：重排视图物化后按行主序逻辑顺序排列");

        int64_t need = 0;
        c.Status(XmPlatform_ArrayCastBytes(&view, XM_DTYPE_F32, &need), XM_OK,
                 "数组：转换字节数查询");
        c.Check(need == kRows * kCols * 4, "数组：f32 目标字节数 = 元素数 × 4");
        float f32[kRows * kCols];
        err = XmErrBound_Abs(0.0);
        c.Status(XmPlatform_ArrayCastCopy(&view, XM_DTYPE_F32, f32, sizeof f32, &err), XM_OK,
                 "数组：f64→f32 转换成功");
        c.Rel("数组：f64→f32 的相对误差界 = 2^-24", err.rel, 0x1p-24, 1e-15,
              "0.5×FLT_EPSILON 的解析值");
        c.Rel("数组：f64→f32 的绝对误差界 = 2^-126", err.abs, 0x1p-126, 1e-15,
              "最小正规 float 的解析值");
        bool castSame = true;
        for (int64_t i = 0; i < kRows * kCols; ++i) {
            if (!Exact(static_cast<double>(f32[i]), sample[i])) {
                castSame = false;
            }
        }
        c.Check(castSame, "数组：f64→f32 的元素值逐位一致（样本可被 f32 精确表示）");
    }
    {
        /* 值域外 / NaN ⇒ 失败且**目标缓冲一个字节都不写**（两趟实现） */
        double bad[3] = {1.0, 1e300, 3.0};
        const int64_t badDims[1] = {3};
        XmArrayView badView{};
        c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F64, badDims, 1, bad, &badView), XM_OK,
                 "数组：构造越界样本视图");
        int32_t dst[3] = {0, 0, 0};
        FillSentinel(reinterpret_cast<uint8_t*>(dst), sizeof dst);
        XmErrBound err = XmErrBound_Abs(0.0);
        c.Status(XmPlatform_ArrayCastCopy(&badView, XM_DTYPE_I32, dst, sizeof dst, &err),
                 XM_DOMAIN, "数组：越界值转整型判值域外");
        c.Check(IsSentinel(reinterpret_cast<uint8_t*>(dst), sizeof dst),
                "数组：值域外时目标缓冲未被改写（失败不写出参）");

        double nanSample[2] = {1.0, std::nan("")};
        XmArrayView nanView{};
        c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F64, badDims, 1, nanSample, &nanView), XM_OK,
                 "数组：构造 NaN 样本视图");
        FillSentinel(reinterpret_cast<uint8_t*>(dst), sizeof dst);
        c.Status(XmPlatform_ArrayCastCopy(&nanView, XM_DTYPE_I32, dst, sizeof dst, &err),
                 XM_BAD_PARAM, "数组：NaN 转整型判坏参数");
        c.Check(IsSentinel(reinterpret_cast<uint8_t*>(dst), sizeof dst),
                "数组：NaN 时目标缓冲未被改写（失败不写出参）");
    }

    /* ── 缓冲生命周期与引用计数 ──────────────────────────────────────────── */
    {
        XmBuffer* buffer = nullptr;
        c.Status(XmPlatform_BufferCreate(64, &buffer), XM_OK, "缓冲：创建成功");
        XmBufferInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmBufferInfo));
        c.Status(XmPlatform_BufferQuery(buffer, &info), XM_OK, "缓冲：状态查询成功");
        c.Check(info.refCount == 1, "缓冲：新缓冲的引用计数为 1");
        c.Check(info.bytes == 64, "缓冲：字节数正确");
        c.Check(info.owned == 1U, "缓冲：本库分配的缓冲标记为 owned");

        const int64_t bufDims[2] = {2, 4};
        XmArrayView owned{};
        c.Status(XmPlatform_BufferView(buffer, XM_DTYPE_F64, bufDims, 2, &owned), XM_OK,
                 "缓冲：构造视图成功");
        c.Check(owned.owner == buffer, "缓冲：视图的 owner 指向缓冲句柄");
        c.Check(owned.retain != nullptr && owned.release != nullptr,
                "缓冲：视图的 retain/release 已接线");
        c.Check((owned.flags & XM_ARRAY_FLAG_OWNED) != 0U, "缓冲：视图带 OWNED 标志");
        c.Status(XmPlatform_BufferQuery(buffer, &info), XM_OK, "缓冲：视图派生后再查询");
        c.Check(info.refCount == 2, "缓冲：视图持有缓冲的一份引用（引用计数 = 2）");

        const int64_t tooBig[2] = {4, 4};
        XmArrayView over{};
        c.Status(XmPlatform_BufferView(buffer, XM_DTYPE_F64, tooBig, 2, &over), XM_BAD_PARAM,
                 "缓冲：元素数超过缓冲字节数判坏参数");

        XmArrayView sliceOfOwned{};
        const int64_t starts[2] = {0, 0};
        const int64_t counts[2] = {1, 4};
        c.Status(XmPlatform_ArraySlice(&owned, starts, counts, &sliceOfOwned), XM_OK,
                 "缓冲：派生视图切片成功");
        c.Status(XmPlatform_BufferQuery(buffer, &info), XM_OK, "缓冲：派生视图后再查询");
        c.Check(info.refCount == 3, "缓冲：派生视图持有缓冲的又一份引用（引用计数 = 3）");

        c.Status(XmPlatform_ArrayViewRelease(&sliceOfOwned), XM_OK, "缓冲：归还派生视图的引用");
        c.Status(XmPlatform_BufferQuery(buffer, &info), XM_OK, "缓冲：归还后再查询");
        c.Check(info.refCount == 2, "缓冲：归还派生视图后引用计数回到 2");
        c.Status(XmPlatform_ArrayViewRelease(&owned), XM_OK, "缓冲：归还视图的引用");
        c.Status(XmPlatform_BufferQuery(buffer, &info), XM_OK, "缓冲：全部归还后再查询");
        c.Check(info.refCount == 1, "缓冲：全部归还后引用计数回到创建值 1");
        XmPlatform_BufferRelease(buffer);
    }
    {
        /* 借用外部内存的视图：release 是空操作（本层不代管外部寿命） */
        XmArrayView borrowed{};
        c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F64, dims2, 2, sample, &borrowed), XM_OK,
                 "缓冲：构造借用视图");
        c.Status(XmPlatform_ArrayViewRelease(&borrowed), XM_OK, "缓冲：借用视图的释放是空操作");
        c.Check(borrowed.owner == nullptr, "缓冲：借用视图不接管外部内存");
        c.Status(XmPlatform_ArrayViewRelease(nullptr), XM_BAD_PARAM, "缓冲：空视图判坏参数");
    }

    return c.Report("PlatformArray");
}
