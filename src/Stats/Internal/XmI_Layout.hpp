/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Layout.hpp
 *  模块:   stats（L8 随机数与统计） / internal（比特层状态布局）
 *  职责:   公共结构体 `XmStatsBitGenerator` 的 `state[]` / `aux[]` 槽位约定
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **状态布局是"实现私有"的 ABI 外契约**：公共头把 `state` / `aux` 标为
 *      不透明（12 篇 §2.1：布局随 kind 而定，调用方不得直接读写）⇒ 本文件
 *      是本层内部唯一的布局真值源，改它只影响本层。
 *
 *      **槽位互斥是硬约束**：`state[8]` 与 `aux[4]` 是**共用**的 12 个 64 位
 *      槽，各引擎按 kind 取用自己那段 ⇒ 同一槽位**不得**被两个用途占用。
 *      本 rev1 之前 PCG 的增量 `inc` 放在 `aux[0..1]`，而"缓存的 32 位字 +
 *      有效标志"也放在 `aux[0..1]` ⇒ **两者冲突**（PCG 一旦取过 32 位字，
 *      `inc` 的高 64 位即被覆盖 ⇒ 状态递推彻底失真）。现把 `inc` 移入
 *      `state[2..3]`（PCG 只用 `state[0..1]` 作状态，128 位状态 + 128 位增量
 *      = 32 字节，`state[8]` 装得下），`aux[0..1]` 专供 32 位字缓存。
 *
 *      **Philox 的计数器取 128 位"字计数"**：公共结构体只有 64 字节状态，而
 *      256 位计数器 + 256 位密钥 + 4 字缓冲需 80 字节 ⇒ 字计数取 128 位
 *      （块号 = 字计数 >> 2，块号本身最多 126 位）、密钥取 128 位、缓冲 4 字
 *      （8 + 4 + 32 = 44 ≤ 64 字节）⇒ 直取任意 offset 的能力不受影响。
 *      块号被拆进 Philox 计数器的两个字：`ctr[0]` = 块号低 64 位、
 *      `ctr[1]` = 块号高 64 位、`ctr[2] = ctr[3] = 0`。
 *
 *      **缓存的 32 位字放在 `aux` 里**：多数引擎一次产出 64 位，`next32` 需要
 *      高 32 位 ⇒ 用"标志位 + 缓存值"两槽实现，且**标志位必须先置 0**。
 *------------------------------------------------------------------------------
 *  依赖:   <cstdint>
 *  导出:   xm::stats::layout::*（各引擎的槽位常量）
 *  不变量: 同一 kind 的槽位含义恒定（跨调用、跨文件一致）；
 *          **不同 kind 的槽位用法互不重叠**（PCG 不用 `aux[2]`、Philox 不用
 *          `aux[0..1]` 之外的 PCG 槽 ⇒ 任一 kind 下 `aux[0..1]` 的语义一致）
 *  线程:   immutable（纯常量）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W8-L8a：L8 比特层状态布局约定）
 *      2026-10-22  rev2  **修槽位冲突**：PCG 增量 `inc` 由 `aux[0..1]` 移入
 *                        `state[2..3]`（原布局与 32 位字缓存共用 `aux[0..1]`
 *                        ⇒ 取过一次 32 位字即破坏 PCG 状态递推）；Philox 的
 *                        "计数器"更名为"字计数"并明确块号在计数器中的摆法。
 *============================================================================*/
#ifndef XMATH_STATS_INTERNAL_XMI_LAYOUT_H
#define XMATH_STATS_INTERNAL_XMI_LAYOUT_H

#include <cstdint>

namespace xm {
namespace stats {
namespace layout {

/* ── 通用：缓存的 32 位字（所有 kind 共用同一摆法）───────────────────────── */

/// 缓存的 32 位字（aux[0]）
constexpr int kHas32Slot = 0;  ///< aux[0]：缓存的 32 位值
/// 缓存 32 位字的有效标志（aux[1]；0 = 无、1 = 有）
constexpr int kHas32Flag = 1;  ///< aux[1]：标志

/* ── PCG64 / PCG64DXSM：state[0..1] = 状态，state[2..3] = 增量 ────────────── */

/// PCG：状态低 64 位
constexpr int kPcgStateLo = 0;  ///< state[0]：状态低 64 位
/// PCG：状态高 64 位
constexpr int kPcgStateHi = 1;  ///< state[1]：状态高 64 位
/// PCG：增量 inc 的低 64 位
constexpr int kPcgIncLo = 2;  ///< state[2]：增量低 64 位
/// PCG：增量 inc 的高 64 位
constexpr int kPcgIncHi = 3;  ///< state[3]：增量高 64 位

/* ── xoshiro256++：state[0..3] = s[0..3] ─────────────────────────────────── */

/// xoshiro256++：s[0]
constexpr int kXoshiroS0 = 0;  ///< state[0] = s[0]
/// xoshiro256++：s[1]
constexpr int kXoshiroS1 = 1;  ///< state[1] = s[1]
/// xoshiro256++：s[2]
constexpr int kXoshiroS2 = 2;  ///< state[2] = s[2]
/// xoshiro256++：s[3]
constexpr int kXoshiroS3 = 3;  ///< state[3] = s[3]

/* ── Philox-4x64：state[0..1] = 字计数，state[2..3] = 密钥，state[4..7] = 缓冲 ─ */

/// Philox-4x64：字计数（128 位）的低 64 位
constexpr int kPhiloxWordLo = 0;  ///< state[0]：字计数低 64 位
/// Philox-4x64：字计数（128 位）的高 64 位
constexpr int kPhiloxWordHi = 1;  ///< state[1]：字计数高 64 位
/// Philox-4x64：密钥（128 位）的低 64 位
constexpr int kPhiloxKeyLo = 2;  ///< state[2]：密钥低 64 位
/// Philox-4x64：密钥（128 位）的高 64 位
constexpr int kPhiloxKeyHi = 3;  ///< state[3]：密钥高 64 位
/// Philox-4x64：块缓冲第 0 字
constexpr int kPhiloxBuf0 = 4;  ///< state[4]：缓冲第 0 字
/// Philox-4x64：块缓冲第 1 字
constexpr int kPhiloxBuf1 = 5;  ///< state[5]：缓冲第 1 字
/// Philox-4x64：块缓冲第 2 字
constexpr int kPhiloxBuf2 = 6;  ///< state[6]：缓冲第 2 字
/// Philox-4x64：块缓冲第 3 字
constexpr int kPhiloxBuf3 = 7;  ///< state[7]：缓冲第 3 字
/// Philox-4x64：缓冲内的读取位置（aux[2]；0..4，4 = 需重算块）
constexpr int kPhiloxPos = 2;  ///< aux[2]：缓冲位置

/* ── SplitMix64：state[0] = 64 位状态 ────────────────────────────────────── */

/// SplitMix64：状态
constexpr int kSplitMixState = 0;  ///< state[0]：SplitMix64 的 64 位状态

} /* namespace layout */
} /* namespace stats */
} /* namespace xm */

#endif /* XMATH_STATS_INTERNAL_XMI_LAYOUT_H */
