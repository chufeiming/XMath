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
 *      **各域套件的落位**：按 18 篇 §2 的 B-xx 编号分文件登记（`SpecialBench.cpp` /
 *      `NumericBench.cpp` / `LinalgBench.cpp` / `GeometryBench.cpp` /
 *      `ArithBench.cpp` / `StatsBench.cpp` / `VerifyBench.cpp` / `PlatformBench.cpp` /
 *      `AutodiffBench.cpp`），源文件在 `bench/CMakeLists.txt` **逐个显式登记**。
 *      ★ **口径订正（2026-10-23，rev4）**：本段原写「**基准待补的 B-xx（B-19）**
 *      不产出读数，只在说明行里如实登记」⇒ **该条已失效** —— B-19 的基准实现
 *      **已补齐**（`AutodiffBench.cpp`）⇒ ⇒ **18 篇 §6 的验收锚点「B-01…B-22 每条
 *      在 `bench/` 下有对应的基准实现」现已全部满足（22/22）** ⇒ ⇒ 本文件**不再**
 *      登记 B-19 的「基准待补」说明行。
 *      ★ **口径订正（2026-10-23）**：本段原写「**层未落地**的 B-xx（B-15/B-16/B-19/
 *      B-21/B-22）不产出读数」—— 那四层（L8 / L9 / 横切-V / L11）**早已落地** ⇒
 *      「层未落地」与事实相反（登记表不得写与事实相反的话）⇒ 且「层未落地」与
 *      「层已落地但基准待补」是**两回事** ⇒ 现改为「基准待补」，并已**补齐**
 *      B-15 / B-16 / B-21 / B-22 四条的**基准实现**（18 篇 §6 的验收锚点）。
 *------------------------------------------------------------------------------
 *  依赖:   bench/BenchHarness.h、bench/BenchSuites.h
 *  导出:   无（可执行程序）
 *  不变量: 报告表每一行形如 `B-xx.<suite> | <suite> | <value> | <unit>`；
 *          报告头必须含构型与硬件标识；表格行的列数恒为 4；
 *          stdout 只有报告表（诊断走 stderr）
 *  线程:   immutable（纯输出，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev5 接入 B-19（L9 自动微分）的基准实现 ⇒ 该族**已出读数**
 *                        ⇒ 撤销「基准待补」的说明行 ⇒ 18 篇 §6 验收锚点 22/22
 *      2026-10-23  rev4 补齐 B-15/B-16（L8）、B-21（横切-V）、B-22（L11）的基准实现；
 *                        订正「层未落地」的错误措辞为「基准待补」
 *      2026-10-21  rev3 接入各域黄金基准（B-01…B-07 / B-08…B-12 / B-13…B-14 /
 *                        B-17…B-18 / B-20），未落地的层如实登记
 *      2026-10-21  rev2 报告头补硬件标识（CPU 型号/核数/频率策略/内存带宽档）——
 *                        CMake 配置期探测 + 使用者声明，缺项写 undeclared
 *      2026-10-20  rev1 初版（M0 骨架期：空 harness）
 *============================================================================*/

#include "BenchHarness.h"
#include "BenchSuites.h"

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
    std::printf("# format: <id>.<suite> | <suite> | <value> | <unit>\n");

    xmbench::Report rep;

    /* ── 各域黄金基准（按 18 篇 §2 的 B-xx 编号）────────────────────────── */
    xmbench::runSpecialBench(rep);    /* B-01…B-07（L7）*/
    xmbench::runNumericBench(rep);    /* B-08…B-12（L6）*/
    xmbench::runLinalgBench(rep);     /* B-13、B-14（L3）*/
    xmbench::runGeometryBench(rep);   /* B-17、B-18（L10）*/
    xmbench::runArithBench(rep);      /* B-20（L0-Arith）*/
    xmbench::runStatsBench(rep);      /* B-15、B-16（L8）*/
    xmbench::runVerifyBench(rep);     /* B-21（横切-V）*/
    xmbench::runPlatformBench(rep);   /* B-22（L11）*/
    xmbench::runAutodiffBench(rep);   /* B-19（L9）*/

    /* ── 基准待补的 B-xx：如实登记，不产出读数（18 篇 §6 的验收锚点）──────── */
    /* ★ 2026-10-23 rev4：B-19 的基准实现已补齐（`AutodiffBench.cpp`）⇒ 该族**已出读数**
     *   ⇒ 此处**不再**登记「基准待补」说明行 ⇒ 目前**没有**待补的 B-xx。 */

    rep.flush();
    return 0;
}
