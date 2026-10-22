/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Optim.h
 *  模块:   optim（L5 优化） / optim（层伞头）
 *  职责:   汇总 L5 优化层的全部公共头（单一 include 入口）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 伞头只做汇总，不声明任何符号**：把各公共头的内容原样搬入，避免出现
 *      第二处声明源（两处声明漂移是 ABI 冻结最常见的破口）。
 *
 *      **R2 只汇总同层公共头，不跨层**：L5 向下依赖 L0-Core / L3-Linalg / L4-Sparse
 *      （24 篇 §2 的 `Optim/` 行）⇒ 伞头只列本层的七个头，跨层依赖由各子头自己
 *      携带（跨层伞头会把一整层拖进每个编译单元）。
 *------------------------------------------------------------------------------
 *  依赖:   optim/objective、optim/constraint、optim/residual、optim/convergence、
 *          optim/linesearch、optim/solver、optim/verify
 *  导出:   本层全部公共类型与入口（见各子头的"导出"字段）
 *  不变量: 伞头不新增任何符号（只 include）
 *  线程:   immutable
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第一批 —— 层伞头）
 *============================================================================*/
#ifndef XMATH_OPTIM_OPTIM_H
#define XMATH_OPTIM_OPTIM_H

#include "XMath/Optim/Objective.h"
#include "XMath/Optim/Constraint.h"
#include "XMath/Optim/Residual.h"
#include "XMath/Optim/Convergence.h"
#include "XMath/Optim/LineSearch.h"
#include "XMath/Optim/Solver.h"
#include "XMath/Optim/Verify.h"

#endif /* XMATH_OPTIM_OPTIM_H */
