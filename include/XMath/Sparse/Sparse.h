/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Sparse.h
 *  模块:   sparse（L4 稀疏与图） / sparse（伞头）
 *  职责:   汇总 L4 稀疏与图的全部公共头（单一 include 入口）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 伞头只做汇总、不含声明**：把本层各公共头的内容原样纳入，避免出现
 *      第二处声明源（两处声明源迟早会漂移，而漂移在 ABI 面上表现为"某个下游
 *      编译不过"）。
 *
 *      **R2 只汇总同层公共头、不跨层**：L4 向下依赖 L0-Core（状态码 / 内存 / 精度档），
 *      但伞头**只列本层的头**（00 篇 §6.2 的 API 双层：跨层依赖由各子头自己的
 *      `依赖:` 字段承担）⇒ 读这个头的调用方看到的层依赖面仍然只有 L4 一个。
 *      这条口径与 L1 `NumberTheory.h` / L3 `Linalg.h` / L6 `Numeric.h` /
 *      L7 `Special.h` / L8 `Stats.h` / L10 `Geometry.h` 的伞头同款；跨层头由
 *      子头自己带上（`Formats.h` 带 Core 的内存与状态码、`Path.h` / `Solver.h`
 *      带 Core 的精度档、`Status.h` 带 Core 的状态码），伞头重复列出只会让
 *      "本层依赖面"读起来比实际更宽，且给"伞头列了哪个层"多一个可漂移的口径。
 *      ⇒ 层级倒置仍会被门禁 G4 的 HC006 判红（子头内部按层号升序列 include）。
 *
 *      **R3 本层公共面零后端命中**：伞头同样不出现任何外部后端库名（08 篇 §6
 *      验收锚点 24：公共头全文 grep 后端库名命中数 = 0）。
 *------------------------------------------------------------------------------
 *  依赖:   sparse/formats、sparse/graph、sparse/ordering、sparse/path、
 *          sparse/solver、sparse/status
 *  导出:   本层全部公共类型与入口（见各子头的"导出"字段）
 *  不变量: 本头不新增任何符号
 *  线程:   immutable
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 伞头）
 *      2026-10-22  rev2  删去 3 条**跨层** include（Core/Mem.h、Core/Precision.h、
 *                        Core/Status.h）⇒ 伞头只列同层公共头，与 L1 / L3 / L6 /
 *                        L7 / L8 / L10 的伞头口径统一（跨层头由子头自己带上）
 *============================================================================*/
#ifndef XMATH_SPARSE_SPARSE_H
#define XMATH_SPARSE_SPARSE_H

#include "XMath/Sparse/Formats.h"
#include "XMath/Sparse/Graph.h"
#include "XMath/Sparse/Ordering.h"
#include "XMath/Sparse/Path.h"
#include "XMath/Sparse/Solver.h"
#include "XMath/Sparse/Status.h"

#endif /* XMATH_SPARSE_SPARSE_H */
