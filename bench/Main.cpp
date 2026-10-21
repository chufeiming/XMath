/*==============================================================================
 *  XMath — 基准 harness 主程序
 *------------------------------------------------------------------------------
 *  文件:   Main.cpp
 *  模块:   bench（基准 harness） / main（驱动与报告）
 *  职责:   驱动各域基准、输出**可被 benchgate.py 解析的文本表**
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **报告头必须自报构型与硬件**（18 篇 §1.1）：没有硬件标识的基线无法跨机解释，
 *      而"换了机器读数变慢"会被误判成"代码变慢了"。故头行固定输出
 *      构型 / 编译器 / CPU 型号 / 核数 / 频率策略 / 内存带宽档。
 *      CPU 型号与核数由 **CMake 在配置期探测**（`cmake/XMathOptions.cmake`），
 *      频率策略与内存带宽档**不可自动探测** ⇒ 由使用者显式声明，未声明写 "undeclared"
 *      （**不猜、不留空** —— 空值会被读成"没这回事"）。
 *
 *      **只输出表，不输出日志**：benchgate.py 按 `B-xx | suite | value | unit` 解析；
 *      多余的行会被当作"解析不出来"⇒ 判红（18 篇 §1.4：解析为空必须判红）。
 *      ⇒ 诊断信息一律走 stderr。
 *
 *      **骨架期本文件不含任何基准**：各域按 18 篇 §2 的 B-xx 编号自行登记，
 *      增量登记时保持输出表格式不变。
 *------------------------------------------------------------------------------
 *  依赖:   无（仅标准库 + 构建标识宏）
 *  导出:   无（可执行程序）
 *  不变量: 报告表每一行形如 `B-xx | <suite> | <value> | <unit>`；
 *          报告头必须含构型与硬件标识；表格行的列数恒为 4
 *  线程:   immutable（纯输出，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev2  报告头补硬件标识（CPU 型号/核数/频率策略/内存带宽档）——
 *                        CMake 配置期探测 + 使用者声明，缺项写 undeclared
 *      2026-10-20  rev1  初版（M0 骨架期：空 harness）
 *============================================================================*/

#include <cstdio>

#ifndef XM_BENCH_BUILD_TAG
#define XM_BENCH_BUILD_TAG "unknown"
#endif
#ifndef XM_BENCH_CPU_MODEL
#define XM_BENCH_CPU_MODEL "unknown"
#endif
#ifndef XM_BENCH_CPU_CORES
#define XM_BENCH_CPU_CORES "unknown"
#endif
#ifndef XM_BENCH_FREQ_POLICY
#define XM_BENCH_FREQ_POLICY "undeclared"
#endif
#ifndef XM_BENCH_MEM_BW_TIER
#define XM_BENCH_MEM_BW_TIER "undeclared"
#endif

int main(void)
{
    /* 报告头：以 '#' 开头 ⇒ benchgate.py 忽略（它按数据行解析） */
    std::printf("# XMathBench build=%s cpu=%s cores=%s freq=%s membw=%s\n",
                XM_BENCH_BUILD_TAG,
                XM_BENCH_CPU_MODEL,
                XM_BENCH_CPU_CORES,
                XM_BENCH_FREQ_POLICY,
                XM_BENCH_MEM_BW_TIER);
    std::printf("# format: <id> | <suite> | <value> | <unit>\n");
    std::printf("# suites: 0（骨架期：各域按 18 篇 B-01…B-22 编号增量登记）\n");

    /* ⚠ 骨架期零套件：18 篇 §1.4 规定"当前集解析不出套件 ⇒ 判红"——
     *   这里的零套件会让 benchgate 判红，这是**正确行为**（尚无基准可比），
     *   而不是"性能门禁已通过"。 */
    return 0;
}
