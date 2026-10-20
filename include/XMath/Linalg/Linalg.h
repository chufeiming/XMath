/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Linalg.h
 *  模块:   linalg（L3 稠密线性代数） / linalg（伞头）
 *  职责:   汇总 L3 稠密线性代数的全部公共头（单一 include 入口）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 伞头只做汇总、不含声明**：把 13 个公共头的内容原样纳入，避免出现第二处
 *      声明源（两处声明源迟早会漂移，而漂移在 ABI 面上表现为"某个下游编译不过"）。
 *
 *      **R2 本层公共面零后端命中**：伞头同样不出现任何后端库名（07 篇 §6 验收
 *      锚点 27：公共头全文 grep 后端库名命中数 = 0）。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/status、linalg/matrix、linalg/opts、linalg/lu、linalg/qr、
 *          linalg/cholesky、linalg/svd、linalg/rank、linalg/trisolve、
 *          linalg/condition、linalg/randomized、linalg/eigen、linalg/backend
 *  导出:   本层全部公共类型与入口（见各子头的"导出"字段）
 *  不变量: 本头不新增任何符号
 *  线程:   immutable
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_LINALG_H
#define XMATH_LINALG_LINALG_H

#include "XMath/Linalg/Backend.h"
#include "XMath/Linalg/Cholesky.h"
#include "XMath/Linalg/Condition.h"
#include "XMath/Linalg/Eigen.h"
#include "XMath/Linalg/LU.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"
#include "XMath/Linalg/QR.h"
#include "XMath/Linalg/Randomized.h"
#include "XMath/Linalg/Rank.h"
#include "XMath/Linalg/SVD.h"
#include "XMath/Linalg/Status.h"
#include "XMath/Linalg/TriSolve.h"

#endif /* XMATH_LINALG_LINALG_H */
