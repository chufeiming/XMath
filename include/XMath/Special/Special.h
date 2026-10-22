/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Special.h
 *  模块:   special（L7 特殊函数） / special（伞头）
 *  职责:   汇总 L7 特殊函数的全部公共头（单一 include 入口）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **伞头只做汇总、不含声明**：把各公共头的内容原样纳入，避免出现第二处
 *      声明源（两处声明源迟早会漂移，而漂移在 ABI 面上表现为"某个下游编译不过"）。
 *
 *      **本层公共面零后端命中**：伞头同样不出现任何后端库名（11 篇 §6 验收
 *      锚点：公共头全文 grep 后端库名命中数 = 0）。
 *
 *      **本头不新增任何符号** ⇒ 不进 ABI 快照的符号表（但**进**头文件清单，
 *      ABI 快照按头逐个取布局）。
 *------------------------------------------------------------------------------
 *  依赖:   special/bessel、special/constants、special/elementary、special/elliptic、
 *          special/errorfunction、special/exponentialintegral、special/gamma、
 *          special/hypergeometric、special/lambertw、special/orthogonal、special/zeta
 *  导出:   本层全部公共类型与入口（见各子头的"导出"字段）
 *  不变量: 本头不新增任何符号
 *  线程:   immutable
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7-T：特殊函数层公共面汇总）
 *============================================================================*/
#ifndef XMATH_SPECIAL_SPECIAL_H
#define XMATH_SPECIAL_SPECIAL_H

#include "XMath/Special/Bessel.h"
#include "XMath/Special/Constants.h"
#include "XMath/Special/Elementary.h"
#include "XMath/Special/Elliptic.h"
#include "XMath/Special/ErrorFunction.h"
#include "XMath/Special/ExponentialIntegral.h"
#include "XMath/Special/Gamma.h"
#include "XMath/Special/Hypergeometric.h"
#include "XMath/Special/LambertW.h"
#include "XMath/Special/Orthogonal.h"
#include "XMath/Special/Zeta.h"

#endif /* XMATH_SPECIAL_SPECIAL_H */
