/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Autodiff.h
 *  模块:   autodiff（L9 自动微分） / autodiff（伞头）
 *  职责:   汇总 L9 自动微分的全部公共头（单一 include 入口）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 伞头只做汇总、不含声明**：把本层 6 个公共头的内容原样纳入，避免出现
 *      第二处声明源（两处声明源迟早会漂移，而漂移在 ABI 面上表现为"某个下游编译
 *      不过"）。
 *
 *      **R2 伞头不含任何算法声明**：本层的算法全部在内建实现里；公共面只有契约
 *      （算子目录、规则表、图、求值入口）。
 *------------------------------------------------------------------------------
 *  依赖:   autodiff/graph、autodiff/registry、autodiff/forward、autodiff/reverse、
 *          autodiff/tapefree、autodiff/highorder
 *  导出:   本层全部公共类型与入口（见各子头的"导出"字段）
 *  不变量: 本头不新增任何符号
 *  线程:   immutable
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L9-T1：L9 自动微分层）
 *============================================================================*/
#ifndef XMATH_AUTODIFF_AUTODIFF_H
#define XMATH_AUTODIFF_AUTODIFF_H

#include "XMath/Autodiff/Forward.h"
#include "XMath/Autodiff/Graph.h"
#include "XMath/Autodiff/HighOrder.h"
#include "XMath/Autodiff/Registry.h"
#include "XMath/Autodiff/Reverse.h"
#include "XMath/Autodiff/TapeFree.h"

#endif /* XMATH_AUTODIFF_AUTODIFF_H */
