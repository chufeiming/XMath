/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BenchSuites.h
 *  模块:   bench（基准 harness） / suites（各域基准的入口声明）
 *  职责:   声明各层基准套件的入口（由 Main.cpp 统一驱动）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **按层分文件登记**：18 篇 §2 的黄金基准集按层分组（B-01…B-07 属 L7、
 *      B-08…B-12 属 L6、B-13/B-14 属 L3、B-15/B-16 属 L8、B-17/B-18 属 L10、
 *      B-19 属 L9、B-20 属 L0-Arith、B-21 属横切-V、B-22 属 L11）
 *      ⇒ 每个域一个文件，源文件在 `bench/CMakeLists.txt` **逐个显式登记**
 *      （禁 glob：新基准不被察觉 ⇒ 该基准的回归永远不会被发现）。
 *
 *      **入口只做两件事**：产出读数进 `Report`、把"没测的"如实登记成说明行。
 *      入口内部**不得**向 stdout 打印任何东西（stdout 只有报告表）。
 *------------------------------------------------------------------------------
 *  依赖:   bench/BenchHarness.h（Report 类型）
 *  导出:   xmbench::runSpecialBench / runNumericBench / runLinalgBench /
 *          runGeometryBench / runArithBench / runStatsBench / runVerifyBench /
 *          runPlatformBench / runAutodiffBench
 *  不变量: ① 入口不写 stdout（只经 Report 输出）；② 入口不产生文件作用域可变状态；
 *          ③ 失败或未实现的族只登记说明行，不产出读数
 *  线程:   单线程（基准按 18 篇 §1.1 单线程测）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev3  补 B-19（L9 自动微分）的入口声明
 *      2026-10-23  rev2  补 B-15/B-16（L8）、B-21（横切-V）、B-22（L11）四个入口声明
 *      2026-10-21  rev1  初版（B-xx 黄金基准集的各域入口声明）
 *============================================================================*/
#ifndef XMATH_BENCH_SUITES_H
#define XMATH_BENCH_SUITES_H

#include "BenchHarness.h"

namespace xmbench {

/// L7 特殊函数：B-01…B-07
void runSpecialBench(Report& rep);

/// L6 数值方法：B-08…B-12
void runNumericBench(Report& rep);

/// L3 稠密线性代数：B-13、B-14
void runLinalgBench(Report& rep);

/// L10 计算几何：B-17、B-18
void runGeometryBench(Report& rep);

/// L0-Arith 任意精度：B-20
void runArithBench(Report& rep);

/// L8 随机数与统计：B-15、B-16
void runStatsBench(Report& rep);

/// 横切-V 可验证计算：B-21
void runVerifyBench(Report& rep);

/// L11 数值平台与互操作：B-22
void runPlatformBench(Report& rep);

/// L9 自动微分：B-19
void runAutodiffBench(Report& rep);

}  // namespace xmbench

#endif /* XMATH_BENCH_SUITES_H */
