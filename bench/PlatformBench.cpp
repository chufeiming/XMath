/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   PlatformBench.cpp
 *  模块:   bench（基准 harness） / platform（L11 数值平台与互操作层基准）
 *  职责:   B-22 的数组视图 stride / 广播 / 切片基准
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **B-22 的判据是「是否零拷贝」（18 篇 §2 的原文）** ⇒ 本基准对每个操作都给出一个
 *      **零拷贝证据**：产出视图的 `data` 指针**必须仍落在源缓冲的同一块内存里**
 *      （permute / 广播：与源**同一基址**；切片：落在源缓冲**内部的正确偏移**）。
 *      ⇒ 这不是"文档说它零拷贝"，而是**指针层面可观测的事实** ⇒ 若将来哪条路径偷偷
 *      拷贝了，`data` 就会指向别处 ⇒ 基准立刻读到 `zero_copy = 0`。
 *
 *      **三种访问模式各自单列**：① **stride** = 对转置视图逐元素访问（步长 64 个元素
 *      ⇒ 每次跳跃 512 字节 ⇒ 跨缓存行 ⇒ 测的是**非连续访问**代价）；② **广播** = 对
 *      0 步长维的视图访问（同一元素被反复读 ⇒ 测的是**广播视图**的访问代价）；
 *      ③ **切片** = 对子块视图访问（`data` 落在源缓冲内部 ⇒ 仍零拷贝）。
 *
 *      **单位是 ns/元素**：一次「操作」= 遍历整个视图的**一个元素**（而不是一次遍历）⇒
 *      读数直接就是 ns/元素，不做二次换算。★ 死代码消除挡板（`Sink::add`）的写入
 *      **计入**测量（不藏起来）—— 它是每次元素访问的固定开销 ⇒ 三种模式的读数**可比**
 *      （同一块挡板开销），但**绝对值含挡板成本** ⇒ 读数口径在套件说明里写明。
 *------------------------------------------------------------------------------
 *  依赖:   bench/BenchHarness.h、bench/BenchSuites.h、XMath/Platform/Array.h（L11）
 *  导出:   xmbench::runPlatformBench
 *  不变量: ① stdout 无输出；② 无文件作用域可变状态；③ 失败只登记说明行、不产出读数
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（B-22 数组视图 stride / 广播 / 切片）
 *============================================================================*/

#include "XMath/Platform/Array.h"

#include "BenchHarness.h"
#include "BenchSuites.h"

#include <cstdint>
#include <string>

namespace xmbench {
namespace {

/// 视图的行数与列数（2 维基准视图）
constexpr int64_t kRows = 64;
constexpr int64_t kCols = 64;

/// 切片的起点与长度
constexpr int64_t kSliceStart = 8;
constexpr int64_t kSliceCount = 32;

/// 遍历一个 2 维视图的全部元素：返回 ns/元素（失败返回 -1）
/// @param view 视图（dtype 必须是 F64）
/// @return false ⇒ 视图形状不可用（⇒ 调用方不产出读数）
bool measureTraversal(const XmArrayView& view, BenchReading& rd)
{
    if (view.ndim != 2) {
        return false;
    }
    const int64_t rows = view.dims[0];
    const int64_t cols = view.dims[1];
    if (rows <= 0 || cols <= 0) {
        return false;
    }
    const double* base = static_cast<const double*>(view.data);
    const int64_t s0 = view.strides[0];
    const int64_t s1 = view.strides[1];
    Sink sink;
    int64_t bad = 0;
    auto fn = [&](int64_t passes) {
        for (int64_t p = 0; p < passes; ++p) {
            for (int64_t r = 0; r < rows; ++r) {
                const double* row = base + (r * s0);
                for (int64_t c = 0; c < cols; ++c) {
                    sink.add(row[c * s1]);
                }
            }
        }
    };
    rd = bestPerOpNs(fn);
    return bad == 0;
}

}  // namespace

void runPlatformBench(Report& rep)
{
    /* 源缓冲（调用方所有；视图不拥有它）。
       ★ **不用 `std::vector`**：本仓以 `-fno-exceptions` 构建 ⇒ 容器的分配失败会走
       `std::terminate` ⇒ 与 25 篇 §3「分配失败必须被处理」冲突 ⇒ 这里用**定长栈缓冲**
       （大小固定 ⇒ 分配失败**不可达**）。 */
    double buf[kRows * kCols];
    for (int64_t i = 0; i < kRows * kCols; ++i) {
        buf[i] = static_cast<double>(i % 97);
    }

    const int64_t dims2[2] = {kRows, kCols};
    XmArrayView v2d{};
    v2d.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
    if (XmPlatform_MakeArrayView(XM_DTYPE_F64, dims2, 2, buf, &v2d) != XM_OK) {
        rep.addNote("B-22：**视图构造失败** ⇒ 三个族均未出读数");
        return;
    }

    /* ── ① stride：转置视图（步长 64 个元素 ⇒ 跨缓存行）───────────────── */
    {
        const int32_t order[2] = {1, 0};
        XmArrayView vT{};
        vT.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
        if (XmPlatform_ArrayPermute(&v2d, order, &vT) != XM_OK) {
            rep.addNote("B-22 stride：转置视图构造失败 ⇒ 未出读数");
        } else {
            BenchReading rd;
            if (measureTraversal(vT, rd)) {
                rep.addTimeScaled("B-22", "stride_traverse", rd,
                                  1.0 / static_cast<double>(vT.dims[0] * vT.dims[1]));
                const int same = (vT.data == v2d.data) ? 1 : 0;
                rep.addMetric("B-22", "stride_zero_copy", static_cast<double>(same), "bool");
                rep.addNote("B-22 stride：转置视图的 `data` 与源视图"
                            + std::string(same ? "**同址**" : "**不同址**")
                            + " ⇒ 零拷贝证据 = " + std::to_string(same));
            } else {
                rep.addNote("B-22 stride：遍历失败 ⇒ 未出读数");
            }
            XmPlatform_ArrayViewRelease(&vT);
        }
    }

    /* ── ② 广播：0 步长维 ──────────────────────────────────────────────── */
    {
        const int64_t dims1[1] = {kCols};
        XmArrayView v1d{};
        v1d.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
        if (XmPlatform_MakeArrayView(XM_DTYPE_F64, dims1, 1, buf, &v1d) != XM_OK) {
            rep.addNote("B-22 broadcast：一维源视图构造失败 ⇒ 未出读数");
        } else {
            XmArrayView vB{};
            vB.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
            if (XmPlatform_ArrayBroadcastTo(&v1d, dims2, 2, &vB) != XM_OK) {
                rep.addNote("B-22 broadcast：广播视图构造失败 ⇒ 未出读数");
            } else {
                BenchReading rd;
                if (measureTraversal(vB, rd)) {
                    rep.addTimeScaled("B-22", "broadcast_traverse", rd,
                                      1.0 / static_cast<double>(vB.dims[0] * vB.dims[1]));
                    const int same = (vB.data == v1d.data) ? 1 : 0;
                    rep.addMetric("B-22", "broadcast_zero_copy", static_cast<double>(same), "bool");
                    rep.addNote("B-22 broadcast：广播视图的 `data` 与源视图"
                                + std::string(same ? "**同址**" : "**不同址**")
                                + " ⇒ 零拷贝证据 = " + std::to_string(same));
                } else {
                    rep.addNote("B-22 broadcast：遍历失败 ⇒ 未出读数");
                }
                XmPlatform_ArrayViewRelease(&vB);
            }
            XmPlatform_ArrayViewRelease(&v1d);
        }
    }

    /* ── ③ 切片：子块视图（`data` 落在源缓冲内部）──────────────────────── */
    {
        const int64_t starts[2] = {kSliceStart, kSliceStart};
        const int64_t counts[2] = {kSliceCount, kSliceCount};
        XmArrayView vS{};
        vS.structSize = static_cast<uint32_t>(sizeof(XmArrayView));
        if (XmPlatform_ArraySlice(&v2d, starts, counts, &vS) != XM_OK) {
            rep.addNote("B-22 slice：切片视图构造失败 ⇒ 未出读数");
        } else {
            BenchReading rd;
            if (measureTraversal(vS, rd)) {
                rep.addTimeScaled("B-22", "slice_traverse", rd,
                                  1.0 / static_cast<double>(vS.dims[0] * vS.dims[1]));
                /* 切片的 `data` 应落在源缓冲内部（偏移 = 行起点 × 列数 + 列起点） */
                const void* expected =
                    static_cast<const void*>(&buf[kSliceStart * kCols + kSliceStart]);
                const int inside = (vS.data == expected) ? 1 : 0;
                rep.addMetric("B-22", "slice_zero_copy", static_cast<double>(inside), "bool");
                rep.addNote("B-22 slice：切片视图的 `data` "
                            + std::string(inside ? "**落在源缓冲内部的正确偏移**" : "**未落在源缓冲内**")
                            + " ⇒ 零拷贝证据 = " + std::to_string(inside));
            } else {
                rep.addNote("B-22 slice：遍历失败 ⇒ 未出读数");
            }
            XmPlatform_ArrayViewRelease(&vS);
        }
    }

    XmPlatform_ArrayViewRelease(&v2d);
}

}  // namespace xmbench
