/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestPlatformArray.cpp
 *  模块:   tests/Unit/Platform（L11 数值平台） / 数组与视图套件
 *  职责:   L11 多维数组/张量的 stride、广播、切片与零拷贝视图断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **零拷贝必须有机械证据，不是靠注释声明**：本套件断言四件事——
 *      ① 派生视图的 `data` 仍落在**原缓冲区**的地址区间内（不是新分配）；
 *      ② 派生视图的步长按**元素**计（不是字节）；
 *      ③ 必然拷贝类操作（`*_Copy`）产出的数据与朴素实现的逐位结果一致；
 *      ④ **零拷贝入口对 `XM_OOM` 不可达**：注入「任何分配都失败」的分配器后
 *         `XmPlatform_BufferView` 仍返回 `XM_OK`（公共头曾承诺
 *         `@retval XM_OOM` ⇒ 与实现不符 ⇒ 已撤回；本段把"不可达"钉成可执行
 *         的证伪器）。
 *
 *      **失败不写出参逐条验证**（22 篇 §3.1）：负路径用哨兵缓冲检查"目标一个
 *      字节都没被改写"——尤其是 dtype 转换（两趟实现：第一趟全量校验）。
 *
 *      **本套件不测任何数学**：断言的是视图语义（stride / 广播 / 切片）与
 *      布局算术，不是数值算法（L11 只依赖 Core，24 篇 §2）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Core/Mem.h、XMath/Platform/Array.h、
 *          XMath/Platform/Buffer.h
 *  导出:   XmTest_PlatformArray_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0；
 *          ③ 套件结束时无未归还的缓冲引用（引用计数回到创建值）
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-22  rev2  填充真实断言（L11-T1：容器、stride 视图与缓冲生命周期）
 *      2026-10-23  rev3  补「`XM_OOM` 对 `XmPlatform_BufferView` 不可达」的在册
 *                      断言（注入「任何分配都失败」的分配器 ⇒ 仍返回 `XM_OK`；
 *                      对照项用 `XmPlatform_BufferCreate` 证明注入确实生效）
 *                      ——公共头已撤回该 `@retval`（公共头与实现不一致 ⇒ 公共面
 *                      在说谎）
 *      2026-10-25  rev4  补两条公共入口的**负路径断言与契约断言**（负路径补断言波次）：
 *                      ① `XmPlatform_BufferRetain`：空缓冲 ⇒ `XM_BAD_PARAM`；retain 后
 *                         引用计数加一（1 → 2）、视图派生再 +1、视图全部归还后回到 2、
 *                         释放创建者那一份后缓冲**仍存活**（引用计数语义被钉住）；
 *                      ② `XmPlatform_BufferData`：空缓冲 / 空出参 ⇒ `XM_BAD_PARAM`
 *                         （且失败不写出参）；返回的基址与 `BufferCreate` 的字节数一致
 *                         （写满 64 字节后经视图读回逐位一致 ⇒ 基址即缓冲内存、归缓冲
 *                         所有、调用方不得 `free`）；字节数为 0 时基址为 NULL
 *                      ⇒ **只改测试 ⇒ 公共 API 签名与 ABI 零漂移**。
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Mem.h"
#include "XMath/Platform/Array.h"
#include "XMath/Platform/Buffer.h"

#include <cmath>
#include <cstdlib>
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

/* ── 分配器注入（钉住「`XM_OOM` 不可达」）───────────────────────────────────
 * 手法照抄 L1 的在册套件 `tests/Unit/NumberTheory/TestNumberTheoryAllocFailure.cpp`
 * （不另创一套）：策略开关放在**调用方的栈上**、经 `user` 传给分配器 ⇒ **无文件
 * 作用域可变状态**（22 篇 §5）；`XmMem_SetAllocator` 是**进程级**写 ⇒ ① 注入必须
 * **串行**（`xmath_tests` 单进程串行跑套件 ⇒ 符合）；② 还原放在 RAII 守卫的
 * **析构**里（无条件执行）⇒ 断言失败时也不会把失败分配器留在全局。
 */
/// 注入分配器的行为策略
struct AllocPolicy {
    bool   failAll;   ///< true = 任何分配都失败
    size_t failAbove; ///< > 此字节数的分配失败（`failAll` 为 false 时生效）
};

/// 注入的分配器：释放路径（size == 0）**照常放行**，否则按策略放行 / 失败
/// @note 释放必须放行：否则失败路径上"释放已分配的块"会变成泄漏（ASan 当场判红）。
/// @note 与 Core 的默认分配器**同族**（`std::malloc` / `std::free`）⇒ 切换与
///       还原都安全。
void* TestAlloc(void* ptr, size_t size, void* user)
{
    const AllocPolicy* pol = static_cast<const AllocPolicy*>(user);
    if (size == 0u) {
        std::free(ptr); /* 释放路径照常放行 */
        return nullptr;
    }
    if ((pol != nullptr) && (pol->failAll || (size > pol->failAbove))) {
        return nullptr; /* 分配失败 ⇒ XmMem_Alloc 返回 XM_OOM */
    }
    if (ptr != nullptr) {
        return std::realloc(ptr, size);
    }
    return std::malloc(size);
}

/// 分配器守卫：RAII ⇒ 离开作用域必还原（`XmMem_SetAllocator` 是进程级写）
class AllocGuard {
public:
    explicit AllocGuard(AllocPolicy& policy) : policy_(&policy)
    {
        XmMem_SetAllocator(&TestAlloc, policy_);
    }
    ~AllocGuard()
    {
        XmMem_SetAllocator(nullptr, nullptr); /* 还原默认分配器（并清掉 user 上下文） */
    }
    AllocGuard(const AllocGuard&) = delete;
    AllocGuard& operator=(const AllocGuard&) = delete;

private:
    AllocPolicy* policy_;
};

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
    /* ── 缓冲 retain：引用计数语义（W-N4g 负路径补断言）────────────────────
     * 契约（`Buffer.h` 的 `XmPlatform_BufferRetain`）：缓冲为空 ⇒ `XM_BAD_PARAM`；
     * 成功时引用计数 +1。**引用计数语义必须被钉住**：retain 拿到的那份引用在调用方
     * 显式 release 之前**不让缓冲消失** ⇒ 视图全部归还后缓冲仍存活。
     */
    {
        c.Status(XmPlatform_BufferRetain(nullptr), XM_BAD_PARAM, "缓冲retain：空缓冲判坏参数");

        XmBuffer* buffer = nullptr;
        c.Status(XmPlatform_BufferCreate(64, &buffer), XM_OK, "缓冲retain：创建缓冲");
        XmBufferInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmBufferInfo));
        c.Status(XmPlatform_BufferQuery(buffer, &info), XM_OK, "缓冲retain：retain 前查询");
        c.Check(info.refCount == 1, "缓冲retain：retain 前引用计数为 1");

        c.Status(XmPlatform_BufferRetain(buffer), XM_OK, "缓冲retain：retain 成功");
        c.Status(XmPlatform_BufferQuery(buffer, &info), XM_OK, "缓冲retain：retain 后查询");
        c.Check(info.refCount == 2, "缓冲retain：retain 后引用计数加一（1 → 2）");

        /* 视图派生自缓冲 ⇒ 视图持有缓冲的一份引用（引用计数再 +1） */
        const int64_t bufDims[2] = {2, 4};
        XmArrayView owned{};
        c.Status(XmPlatform_BufferView(buffer, XM_DTYPE_F64, bufDims, 2, &owned), XM_OK,
                 "缓冲retain：构造视图");
        c.Status(XmPlatform_BufferQuery(buffer, &info), XM_OK, "缓冲retain：视图派生后查询");
        c.Check(info.refCount == 3, "缓冲retain：视图持有缓冲的一份引用（引用计数 = 3）");

        /* 视图全部归还 ⇒ 引用计数回到 2（创建者那份 + retain 那份） */
        c.Status(XmPlatform_ArrayViewRelease(&owned), XM_OK, "缓冲retain：归还视图的引用");
        c.Status(XmPlatform_BufferQuery(buffer, &info), XM_OK, "缓冲retain：视图归还后查询");
        c.Check(info.refCount == 2, "缓冲retain：视图归还后引用计数回到 2");

        /* 释放创建者那一份 ⇒ 引用计数 2 → 1；缓冲**仍存活**（retain 那份还在）——
         * 这正是"retain 的引用在显式 release 前不让缓冲消失"的机械证据。 */
        XmPlatform_BufferRelease(buffer);
        c.Status(XmPlatform_BufferQuery(buffer, &info), XM_OK,
                 "缓冲retain：释放创建者那一份后缓冲仍存活");
        c.Check(info.refCount == 1, "缓冲retain：释放创建者那一份后引用计数为 1（retain 那份仍在）");

        XmPlatform_BufferRelease(buffer);   /* 归零 ⇒ 缓冲被释放（此后不得再访问） */
    }
    /* ── 缓冲取基址：字节数一致 + 所有权（W-N4g 负路径补断言）────────────────
     * 契约（`Buffer.h` 的 `XmPlatform_BufferData`）：缓冲或出参为空 ⇒
     * `XM_BAD_PARAM`；成功时返回**缓冲自己的数据基址**，与 `BufferCreate` 的字节数
     * 一致；字节数为 0 时基址为 NULL；基址**归缓冲所有**（缓冲释放后失效、调用方
     * **不得** `free` 它）。
     */
    {
        XmBuffer* buffer = nullptr;
        c.Status(XmPlatform_BufferCreate(64, &buffer), XM_OK, "缓冲数据：创建 64 字节缓冲");
        XmBufferInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmBufferInfo));
        c.Status(XmPlatform_BufferQuery(buffer, &info), XM_OK, "缓冲数据：查询字节数");
        c.Check(info.bytes == 64, "缓冲数据：查询到的字节数与创建时一致");

        void* data = nullptr;
        c.Status(XmPlatform_BufferData(buffer, &data), XM_OK, "缓冲数据：取基址成功");
        c.Check(data != nullptr, "缓冲数据：非零字节数的缓冲基址不得为 NULL");

        /* 写满 64 字节（与 `BufferCreate` 的字节数一致）⇒ 基址确实是这块缓冲的内存 */
        double* cells = static_cast<double*>(data);
        for (int64_t i = 0; i < 8; ++i) {
            cells[i] = 1.5 + static_cast<double>(i);
        }
        /* 经**视图**读回 ⇒ 证明基址与视图数据**同一块内存**（基址归缓冲所有，
         * 不是副本 ⇒ 调用方不得 `free` 它，释放权在缓冲） */
        const int64_t bufDims[1] = {8};        /* 8 × 8 字节 = 64 字节 = 缓冲字节数 */
        XmArrayView asF64{};
        c.Status(XmPlatform_BufferView(buffer, XM_DTYPE_F64, bufDims, 1, &asF64), XM_OK,
                 "缓冲数据：构造覆盖全部字节的视图");
        const double* seen = static_cast<const double*>(asF64.data);
        bool aliased = (seen != nullptr);
        for (int64_t i = 0; aliased && (i < 8); ++i) {
            aliased = Exact(seen[i], 1.5 + static_cast<double>(i));
        }
        c.Check(aliased, "缓冲数据：基址与视图数据同址（基址归缓冲所有，调用方不得 free）");
        c.Status(XmPlatform_ArrayViewRelease(&asF64), XM_OK, "缓冲数据：归还视图的引用");

        /* 负路径：缓冲 / 出参为空 ⇒ 坏参数；失败路径**不写出参**（22 篇 §3.1） */
        void* before = data;
        c.Status(XmPlatform_BufferData(nullptr, &data), XM_BAD_PARAM, "缓冲数据：空缓冲判坏参数");
        c.Check(data == before, "缓冲数据：失败路径不得写出参（基址未被改写）");
        c.Status(XmPlatform_BufferData(buffer, nullptr), XM_BAD_PARAM, "缓冲数据：空出参判坏参数");

        /* 字节数为 0 ⇒ 基址为 NULL（不是野指针） */
        XmBuffer* empty = nullptr;
        c.Status(XmPlatform_BufferCreate(0, &empty), XM_OK, "缓冲数据：创建 0 字节缓冲");
        void* emptyData = &before;   /* 非 NULL 的初值 ⇒ 证明是被写入成 NULL */
        c.Status(XmPlatform_BufferData(empty, &emptyData), XM_OK, "缓冲数据：0 字节缓冲取基址成功");
        c.Check(emptyData == nullptr, "缓冲数据：字节数为 0 时基址必须为 NULL");
        XmPlatform_BufferRelease(empty);

        XmPlatform_BufferRelease(buffer);
    }
    /* ── 缓冲视图：`XM_OOM` 不可达（在册断言）──────────────────────────────
     * 公共头 `Buffer.h` 的 `XmPlatform_BufferView` 曾承诺 `@retval XM_OOM`
     * （"无法为视图的引用计数接线分配内存"）⇒ 但实现是**零拷贝接线**、整函数
     * **无任何分配**（只填栈上的 POD 视图 + 引用计数 +1）⇒ 该承诺**无背书**
     * （公共面在说谎）⇒ 公共头已撤回该 `@retval`。
     *
     * ★ **本段把"不可达"钉成可执行的证伪器**：注入「任何分配都失败」的分配器后
     *   该入口**仍返回 `XM_OK`** ⇒ 一旦实现改成依赖分配（或改口返回 `XM_OOM`），
     *   本段立刻转红。
     * ★ **对照项（证明注入真的生效、不是空断言）**：同一分配器下
     *   `XmPlatform_BufferCreate`（**确实**要分配）必须返回 `XM_OOM` ⇒ 注入是活的。
     */
    {
        /* 输入必须在**默认分配器**下建好（注入失败分配器后连创建缓冲都会失败） */
        XmBuffer* buffer = nullptr;
        c.Status(XmPlatform_BufferCreate(64, &buffer), XM_OK, "缓冲OOM：默认分配器下创建缓冲");

        const int64_t bufDims[2] = {2, 4};
        XmBufferInfo info{};
        info.structSize = static_cast<uint32_t>(sizeof(XmBufferInfo));

        {
            AllocPolicy policy{true, static_cast<size_t>(-1)};
            AllocGuard guard(policy);

            /* ── 对照项：注入确实生效（同一分配器下"要分配"的入口必须失败） ── */
            XmBuffer* probe = nullptr;
            FillSentinel(reinterpret_cast<uint8_t*>(&probe), sizeof probe);
            unsigned char snap[sizeof(XmBuffer*)];
            std::memcpy(snap, &probe, sizeof snap);
            c.Status(XmPlatform_BufferCreate(64, &probe), XM_OOM,
                     "缓冲OOM：分配失败时 BufferCreate 返回 XM_OOM（证明注入生效）");
            c.Check(std::memcmp(snap, &probe, sizeof snap) == 0,
                    "缓冲OOM：XM_OOM 时 BufferCreate 的出参逐字节未被改动");

            /* ── 证伪器：`XM_OOM` 对 `XmPlatform_BufferView` 不可达 ── */
            XmArrayView owned{};
            c.Status(XmPlatform_BufferView(buffer, XM_DTYPE_F64, bufDims, 2, &owned), XM_OK,
                     "缓冲OOM：分配失败时 BufferView 仍返回 XM_OK（XM_OOM 不可达）");
            c.Check(owned.owner == buffer, "缓冲OOM：视图的 owner 仍指向缓冲句柄");
            c.Check((owned.flags & XM_ARRAY_FLAG_OWNED) != 0U, "缓冲OOM：视图仍带 OWNED 标志");
            c.Status(XmPlatform_BufferQuery(buffer, &info), XM_OK,
                     "缓冲OOM：查询视图持有后的引用计数");
            c.Check(info.refCount == 2, "缓冲OOM：视图仍持有缓冲的一份引用（引用计数 = 2）");
            c.Status(XmPlatform_ArrayViewRelease(&owned), XM_OK, "缓冲OOM：归还视图的引用");
            c.Status(XmPlatform_BufferQuery(buffer, &info), XM_OK, "缓冲OOM：归还后再查询");
            c.Check(info.refCount == 1, "缓冲OOM：归还后引用计数回到 1");

            /* ── 负路径也不许把失败码改口成 `XM_OOM` ── */
            XmArrayView bad{};
            c.Status(XmPlatform_BufferView(buffer, XM_DTYPE_F64, nullptr, 2, &bad), XM_BAD_PARAM,
                     "缓冲OOM：分配失败时非法参数仍判 XM_BAD_PARAM（不是 XM_OOM）");
        }

        /* ── 还原分配器 ⇒ 行为复原（证明上面的 XM_OK 不是"恒失败"造成的假绿） ── */
        XmArrayView again{};
        c.Status(XmPlatform_BufferView(buffer, XM_DTYPE_F64, bufDims, 2, &again), XM_OK,
                 "缓冲OOM：还原分配器后 BufferView 仍返回 XM_OK");
        c.Status(XmPlatform_ArrayViewRelease(&again), XM_OK, "缓冲OOM：归还复原视图的引用");
        XmPlatform_BufferRelease(buffer);   /* 还原分配器后才释放 ⇒ 释放走默认分配器 */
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
