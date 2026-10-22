/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   StreamSeparation.cpp
 *  模块:   stats（L8 随机数与统计） / generator（流分离）
 *  职责:   `advance` / `jump` / `long_jump` 三个公共入口的按 kind 分发
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **两个语义必须分开（12 篇 §4.3）**：`advance(δ)` 是"往前走 δ 步"
 *      （按**样本数**切分并行工作）；`jump(n)` 是"跳到第 n 条**互不重叠**的
 *      子流"（按**任务**切分）⇒ 二者不可混用，公共面用两个不同的名字。
 *
 *      **各 kind 的步长（本层裁定，见 12 篇 §4.3 的登记条目）**：
 *        · PCG64 / PCG64DXSM：`jump` 步长 2³² 步、`long_jump` 步长 2⁶⁴ 步；
 *          二者同源（同一套仿射幂机制）⇒ `long_jump(n) ≡ jump(n·2³²)`。
 *        · xoshiro256++：`jump` 步长 2¹²⁸ 步、`long_jump` 步长 2¹⁹² 步
 *          （官方发布的跳多项式）。
 *        · Philox-4x64：`jump` 步长 1 个块（4 个 64 位字）；计数器型 ⇒ 任意
 *          offset 可直取 ⇒ `long_jump` 与 `jump` **同义**（都落在块边界上），
 *          不引入无物理意义的步长常数。
 *        · SplitMix64：只支持 `advance`（状态加 δ·gamma）；`jump` / `long_jump`
 *          返回 `XM_UNSUPPORTED`（它是播种器，不是采样源）。
 *
 *      **跳跃是纯状态变换**：不消耗任何随机数 ⇒ 跳跃前后的序列关系可复算，
 *      且"给定种子 + jump 距离 ⇒ 输出唯一确定、可逐位复现"（12 篇 §4.9）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、stats/generator、stats/internal/xmi_bitgen
 *  导出:   XmStats_BitGenAdvance、XmStats_BitGenJump、XmStats_BitGenLongJump
 *  不变量: ① 失败路径不写任何出参；
 *          ② `jump(n)` 与 `advance(n·步长)` 逐位等价（各 kind 的步长见上）
 *  线程:   confined（状态由调用方持有）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 流分离的公共分发）
 *============================================================================*/
#include "XMath/Stats/Generator.h"

#include "Stats/Internal/XmI_BitGen.hpp"
#include "Stats/Internal/XmI_Layout.hpp"
#include "Stats/Internal/XmI_Prng.hpp"

namespace xm {
namespace stats {
namespace {

/// 结构体的版本号是否匹配（版本化结构的契约）
bool StructSizeOk(const XmStatsBitGenerator* bg)
{
    return bg->structSize == static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
}

} /* namespace */
} /* namespace stats */
} /* namespace xm */

extern "C" {

using xm::stats::Pcg64Advance128;
using xm::stats::Pcg64Jump;
using xm::stats::Pcg64LongJump;
using xm::stats::Philox4x64Advance;
using xm::stats::SplitMix64Advance;
using xm::stats::StructSizeOk;
using xm::stats::Xoshiro256ppAdvance;
using xm::stats::Xoshiro256ppJump;
using xm::stats::Xoshiro256ppLongJump;
using xm::stats::kPhiloxJumpStride;

XmStatus XmStats_BitGenAdvance(XmStatsBitGenerator* bg, uint64_t delta)
{
    if (bg == nullptr) {
        return XM_BAD_PARAM;
    }
    if (!StructSizeOk(bg)) {
        return XM_BAD_PARAM;
    }
    switch (bg->kind) {
    case XM_BITGEN_PCG64DXSM:
    case XM_BITGEN_PCG64:
        Pcg64Advance128(bg, xm::stats::Make128(0ULL, delta));
        return XM_OK;
    case XM_BITGEN_XOSHIRO256PP:
        Xoshiro256ppAdvance(bg, delta);
        return XM_OK;
    case XM_BITGEN_PHILOX4X64:
        Philox4x64Advance(bg, delta);
        return XM_OK;
    case XM_BITGEN_SPLITMIX64:
        SplitMix64Advance(bg, delta);
        return XM_OK;
    default:
        return XM_BAD_PARAM;
    }
}

XmStatus XmStats_BitGenJump(XmStatsBitGenerator* bg, uint64_t n)
{
    if (bg == nullptr) {
        return XM_BAD_PARAM;
    }
    if (!StructSizeOk(bg)) {
        return XM_BAD_PARAM;
    }
    switch (bg->kind) {
    case XM_BITGEN_PCG64DXSM:
    case XM_BITGEN_PCG64:
        Pcg64Jump(bg, n);
        return XM_OK;
    case XM_BITGEN_XOSHIRO256PP:
        Xoshiro256ppJump(bg, n);
        return XM_OK;
    case XM_BITGEN_PHILOX4X64:
        /* 步长 = 1 个块 = 4 个 64 位字（计数器型 ⇒ 直接改计数器） */
        if (n > (UINT64_MAX / kPhiloxJumpStride)) {
            return XM_BAD_PARAM;  ///< n·4 溢出 64 位字计数 ⇒ 拒绝
        }
        Philox4x64Advance(bg, n * kPhiloxJumpStride);
        return XM_OK;
    default:
        /* SplitMix64 是播种器，不提供子流跳跃 */
        return XM_UNSUPPORTED;
    }
}

XmStatus XmStats_BitGenLongJump(XmStatsBitGenerator* bg, uint64_t n)
{
    if (bg == nullptr) {
        return XM_BAD_PARAM;
    }
    if (!StructSizeOk(bg)) {
        return XM_BAD_PARAM;
    }
    switch (bg->kind) {
    case XM_BITGEN_PCG64DXSM:
    case XM_BITGEN_PCG64:
        Pcg64LongJump(bg, n);
        return XM_OK;
    case XM_BITGEN_XOSHIRO256PP:
        Xoshiro256ppLongJump(bg, n);
        return XM_OK;
    case XM_BITGEN_PHILOX4X64:
        /* 计数器型 ⇒ long_jump 与 jump 同义（都落在块边界上） */
        if (n > (UINT64_MAX / kPhiloxJumpStride)) {
            return XM_BAD_PARAM;  ///< n·4 溢出 64 位字计数 ⇒ 拒绝
        }
        Philox4x64Advance(bg, n * kPhiloxJumpStride);
        return XM_OK;
    default:
        return XM_UNSUPPORTED;
    }
}

} /* extern "C" */
