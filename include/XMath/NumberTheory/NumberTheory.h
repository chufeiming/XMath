/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   NumberTheory.h
 *  模块:   numtheory（L1 数论·多项式·有限域） / numtheory（伞头）
 *  职责:   汇总 L1 数论层的全部公共头（单一 include 入口）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **伞头只做汇总、不含声明**：把各公共头的内容原样纳入，避免出现第二处
 *      声明源（两处声明源迟早会漂移，而漂移在 ABI 面上表现为"某个下游编译不过"）。
 *
 *      **只汇总同层公共头，不跨层**：L1 向下依赖 L0-Arith / L0-Core，但伞头
 *      **只列本层的头**（00 篇 §6.2 的 API 双层：跨层依赖由各子头自己的
 *      `依赖:` 字段承担）⇒ 伞头读到的层依赖面仍然只有 L1 一个。
 *
 *      **本层公共面零后端命中**：伞头同样不出现任何外部后端库名（05 篇 §6
 *      验收锚点 35：公共头全文 grep 后端库名命中数 = 0）。
 *
 *      **本头不新增任何符号** ⇒ 不进 ABI 快照的符号表（但**进**头文件清单，
 *      ABI 快照按头逐个取布局）。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/bernoulli、numtheory/factor、numtheory/field、numtheory/numtheory、
 *          numtheory/poly、numtheory/polyfactor、numtheory/prime
 *  导出:   本层全部公共类型与入口（见各子头的"导出"字段）
 *  不变量: 本头不新增任何符号
 *  线程:   immutable
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L1 数论层公共面汇总；与 L4 Sparse.h / L7 Special.h 同款）
 *      2026-10-24  rev2  纳入 numtheory/numtheory（数论原语第三批切片：Dirichlet
 *                       特征 / 精确闭式值 / 整数级数工具）；伞头**仍不新增任何符号**
 *============================================================================*/
#ifndef XMATH_NUMBERTHEORY_NUMBERTHEORY_H
#define XMATH_NUMBERTHEORY_NUMBERTHEORY_H

#include "XMath/NumberTheory/Bernoulli.h"
#include "XMath/NumberTheory/Factor.h"
#include "XMath/NumberTheory/Field.h"
#include "XMath/NumberTheory/NumTheory.h"
#include "XMath/NumberTheory/Poly.h"
#include "XMath/NumberTheory/PolyFactor.h"
#include "XMath/NumberTheory/Prime.h"

#endif /* XMATH_NUMBERTHEORY_NUMBERTHEORY_H */
