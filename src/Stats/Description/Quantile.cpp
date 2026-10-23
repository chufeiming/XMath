/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Quantile.cpp
 *  模块:   stats（L8 随机数与统计） / description（描述统计）
 *  职责:   `XmStats_Quantile`：类型 7（线性插值）分位数，且不修改调用方的数组
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **排序在内部副本上做，且不修改调用方的数组**（12 篇 §4.7）：调用方的数组
 *      是**只读**的（`XmStatsSampleView::values` 是 `const double*`）⇒ 任何就地
 *      排序都是违约（调用方的数据顺序是它自己的语义）。
 *
 *      **排序副本的长度由调用方给定 ⇒ 无可证上界 ⇒ 只能走 ③**（28 篇 D-45）：
 *      副本长度 = 样本长度 = **调用方控制** ⇒ 路线 ①「有界分配」（收窄公共面上界）
 *      在语义上不可能（收窄样本长度上限就是收窄本层的功能面）⇒ 改走 Core 的分配
 *      原语 `XmMem_Alloc` 并**显式判 NULL** ⇒ 分配失败返回 `XM_OOM` 且**不写任何
 *      出参**（22 篇 §3.1）⇒ 而不是让进程终止（`std::vector` + `-fno-exceptions`
 *      ⇒ `std::terminate`）。缓冲由 `Stats/Internal/XmI_SampleBuf.hpp` 持有。
 *      ⇒ 本层的逐处归类、实测读数与未覆盖范围见 12 篇 §7.11。
 *
 *      **比较器用 IEEE-754 位型的全序，不用浮点 `<`**：浮点 `<` 把 `-0.0` 与
 *      `+0.0` 视作等价 ⇒ 排序结果**依赖输入顺序** ⇒ 同一组数据的不同排列会给出
 *      不同的分位数（逐位不同）⇒ 破坏"同一组数据 ⇒ 同一结果"的契约。位型全序
 *      把 `-0.0 < +0.0` 定死 ⇒ 排序结果**只依赖数据的集合**⇒ 与输入顺序无关。
 *      ⇒ 这也让 `std::sort`（非稳定）可用：全序下不存在"等价元素"⇒ 稳定性无关。
 *
 *      **插值方式固定为类型 7**（线性插值，`h = (n−1)·q`）：换实现可能差一个
 *      尾数 ⇒ 头注释写死，调用方不得假设别的约定。
 *
 *      **误差界只覆盖插值与求值的舍入**：分位数的"插值约定"是**定义**（不是
 *      误差）；排序本身是**精确**的（无舍入）；`h` 的舍入最多让**下标**差一格，
 *      而类型 7 在结点处连续（`frac → 1` 时结果趋于 `x[lo+1]`）⇒ 值不跳变。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、core/mem、stats/descriptive、
 *          stats/internal/xmi_sum、stats/internal/xmi_samplebuf
 *  导出:   XmStats_Quantile
 *  不变量: ① 失败路径不写任何出参（22 篇 §3.1）；
 *          ② 同一输入两次调用逐位相同；③ 调用方的数组不被修改
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（W13-L8c：L8 描述统计的分位数入口）
 *      2026-10-23  rev2  **排序副本改走 Core 的分配原语**（28 篇 D-45 ③）：原实现用
 *                        `std::vector` ⇒ 分配失败走 `std::terminate`（进程终止）；
 *                        改用 `XmMem_Alloc` 并显式判 NULL ⇒ 分配失败返回 `XM_OOM`
 *                        且不写出参。**计算路径与读数不变**（同一排序、同一比较器、
 *                        同一插值）⇒ 逐位相同。
 *============================================================================*/
#include "XMath/Stats/Descriptive.h"

#include "Stats/Internal/XmI_SampleBuf.hpp"
#include "Stats/Internal/XmI_Sum.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>

namespace xm {
namespace stats {
namespace {

/// IEEE-754 位型的全序比较（`-0.0 < +0.0`；NaN 已被入口拦掉）
/// @param[in] a 左值（有限）
/// @param[in] b 右值（有限）
/// @return 真 iff a 在全序中严格小于 b
bool TotalLess(double a, double b)
{
    const uint64_t ua = std::bit_cast<uint64_t>(a);
    const uint64_t ub = std::bit_cast<uint64_t>(b);
    const uint64_t ka = ((ua & 0x8000000000000000ULL) != 0ULL) ? ~ua
                                                                 : (ua | 0x8000000000000000ULL);
    const uint64_t kb = ((ub & 0x8000000000000000ULL) != 0ULL) ? ~ub
                                                                 : (ub | 0x8000000000000000ULL);
    return ka < kb;
}

} /* namespace */
} /* namespace stats */
} /* namespace xm */

extern "C" {

XmStatus XmStats_Quantile(const XmStatsSampleView* sample, double q, double* out, XmErrBound* err)
{
    if ((sample == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (sample->structSize != static_cast<uint32_t>(sizeof(XmStatsSampleView))) {
        return XM_BAD_PARAM;  ///< 23 篇 §4 第 4 条：版本不匹配
    }
    const int64_t n = sample->count;
    if ((n <= 0) || (sample->values == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(q)) {
        return XM_BAD_PARAM;  ///< 03 篇 §5.1：NaN 入参是坏参数
    }
    if (!(q >= 0.0) || !(q <= 1.0)) {
        return XM_DOMAIN;  ///< q ∈ [0,1] 之外
    }

    /* ── 守卫 + 内部副本（调用方的数组只读） ─────────────────────────────── */
    /* 副本长度 = 样本长度 = 调用方控制 ⇒ 无可证上界 ⇒ 走 ③：经 Core 的分配原语
     * 申请并显式判 NULL ⇒ 分配失败返回 XM_OOM（失败不写任何出参，22 篇 §3.1）。 */
    xm::stats::SampleBuf buf;
    const XmStatus allocStatus = buf.Alloc(n);
    if (!XM_SUCCEEDED(allocStatus)) {
        return allocStatus;  ///< XM_OOM：分配失败（或申请量不可表示）
    }
    double* v = buf.Data();
    for (int64_t i = 0; i < n; ++i) {
        const double t = sample->values[i];
        if (Xm_IsNaN(t)) {
            return XM_BAD_PARAM;
        }
        if (Xm_IsInf(t)) {
            return XM_DOMAIN;
        }
        v[i] = t;
    }
    std::sort(v, v + static_cast<size_t>(n), xm::stats::TotalLess);

    /* ── 类型 7 插值：h = (n−1)·q，lo = floor(h)，frac = h − lo ─────────── */
    const double h = (static_cast<double>(n) - 1.0) * q;
    const double fl = std::floor(h);
    double frac = h - fl;
    size_t lo = static_cast<size_t>(fl);
    const size_t last = static_cast<size_t>(n - 1);
    if (lo >= last) {
        lo = last;
        frac = 0.0;
    }
    const double a = v[lo];
    const double b = (lo < last) ? v[lo + 1U] : a;
    const double value = a + (frac * (b - a));

    /* ── 误差界：只覆盖插值与求值的舍入（排序与下标选取不引入数值误差） ─── */
    const double u = xm::stats::UnitRoundoff;
    const double scale = std::fmax(std::fabs(a), std::fabs(b));
    XmErrBound bound;
    bound.abs = (3.0 * u * scale) + (u * std::fabs(value));
    bound.rel = 3.0 * u;

    *out = value;
    *err = bound;
    return XM_OK;
}

} /* extern "C" */
