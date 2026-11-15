/*==============================================================================
 *  XMath — 工业级数学库内核引擎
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
 *      **报告头必须自报测量口径**（18 篇 §6「每行含后端配置与硬件标识，否则基线
 *      不可解释」的同一要求，落到计时侧）：时钟源 / 聚合口径 / 重复轮数 / 计时
 *      窗口下限 / 工作量单位 / 绑核情况 / **采样瞬间的机器负载**全部写出 ⇒
 *      任何一条读数都能被追问"你是怎么量的"。★ 负载行尤其重要：共用机上
 *      "同一份代码两次读数差 40%"的第一嫌疑就是**外部负载**，把采样瞬间的
 *      loadavg 记在读数旁边，噪声归因才有第一手证据。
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
 *          报告头必须含构型、硬件标识与**测量口径**；表格行的列数恒为 4；
 *          stdout 只有报告表（诊断走 stderr）
 *  线程:   immutable（纯输出，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev7 报告头补**后端配置**（`# backends mpfr=… gmp=… lapack=…
 *                        mkl=… flint=…`）—— 18 篇 §1.1「基线文件必须记下后端配置」
 *                        的落地（此前报告头只有构型与硬件 ⇒ 后端不同的基线无法解释）
 *      2026-10-25  rev6 报告头补**测量口径**（时钟源/聚合/轮数/窗口/绑核/负载）+
 *                        新增 --pin=<N|auto> 绑核开关（降噪对照用）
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
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#if defined(__linux__)
#  include <unistd.h>
#endif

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
#ifndef XM_BENCH_BACKENDS
#define XM_BENCH_BACKENDS "undeclared"
#endif

namespace {

/// 读 /proc/loadavg（三个 1/5/15 分钟负载均值）
/// @note 读不出来就写 "unavailable" ⇒ **不猜、不留空**
std::string loadAvg()
{
#if defined(__linux__)
    std::FILE* f = std::fopen("/proc/loadavg", "r");
    if (f == nullptr) {
        return "unavailable";
    }
    char buf[128] = {0};
    const size_t n = std::fread(buf, 1, sizeof(buf) - 1, f);
    std::fclose(f);
    if (n == 0) {
        return "unavailable";
    }
    return std::string(buf);
#else
    return "unavailable";
#endif
}

/// 从 /proc/stat 选**最闲**的 CPU（两快照差分 ⇒ 忙闲比，不是瞬时值）
///
/// @param[out] busy  每个 CPU 的忙闲百分比（busy[i] 对应 CPU i）
/// @param[out] count CPU 个数
/// @note 绑核到最闲的那个核 ⇒ 在共用机上尽量少与别人的活撞在同一核上。
///       读不出来 ⇒ 返回 false（调用方降级为"不绑核"，不假装成功）。
bool readCpuBusy(std::vector<double>& busy, int& count)
{
#if defined(__linux__)
    std::FILE* f = std::fopen("/proc/stat", "r");
    if (f == nullptr) {
        return false;
    }
    char line[512];
    busy.clear();
    count = 0;
    while (std::fgets(line, static_cast<int>(sizeof(line)), f) != nullptr) {
        if (std::strncmp(line, "cpu", 3) != 0) {
            continue;
        }
        if (line[3] == ' ') {
            continue;                       /* 汇总行 cpu  不参与 */
        }
        long long user = 0;
        long long nice = 0;
        long long sys = 0;
        long long idle = 0;
        const int got = std::sscanf(line, "cpu%*d %lld %lld %lld %lld", &user, &nice, &sys, &idle);
        if (got < 4) {
            continue;
        }
        const double total = static_cast<double>(user + nice + sys + idle);
        const double idleF = static_cast<double>(idle);
        busy.push_back((total > 0.0) ? (100.0 * (total - idleF) / total) : 0.0);
        ++count;
    }
    std::fclose(f);
    return count > 0;
#else
    (void)busy;
    (void)count;
    return false;
#endif
}

/// 选出当前最闲的 CPU 号；失败返回 -1
int pickIdleCpu()
{
#if defined(__linux__)
    std::vector<double> a;
    std::vector<double> b;
    int ca = 0;
    int cb = 0;
    if (!readCpuBusy(a, ca)) {
        return -1;
    }
    /* 间隔 120 ms 再取一次 ⇒ 差分掉"取样瞬间恰好在忙"的偶然 */
    usleep(120 * 1000);
    if (!readCpuBusy(b, cb)) {
        return -1;
    }
    const size_t n = (static_cast<size_t>(ca) < static_cast<size_t>(cb))
                         ? static_cast<size_t>(ca)
                         : static_cast<size_t>(cb);
    int best = -1;
    double bestBusy = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double busy = (b[i] > a[i]) ? (b[i] - a[i]) : 0.0;
        if (best < 0 || busy < bestBusy) {
            best = static_cast<int>(i);
            bestBusy = busy;
        }
    }
    return best;
#else
    return -1;
#endif
}

/// 打印用法
void usage()
{
    std::printf("用法: xmath_bench [--pin=<N|auto>]\n"
                "  --pin=<N>     把测量绑到 CPU N（降噪对照用；读数会变慢但更稳）\n"
                "  --pin=auto    自动挑当前最闲的一个 CPU（读 /proc/stat 差分）\n"
                "  --help        本用法\n");
}

}  // namespace

int main(int argc, char** argv)
{
    /* ── 命令行：只有绑核一项可调（其余测量口径是编译期常量，见 BenchHarness.h） */
    int pin = -1;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--help" || arg == "-h") {
            usage();
            return 0;
        }
        if (arg.rfind("--pin=", 0) == 0) {
            const std::string value = arg.substr(6);
            if (value == "auto") {
                pin = pickIdleCpu();
                if (pin < 0) {
                    std::fprintf(stderr, "[bench] --pin=auto：读 /proc/stat 失败 ⇒ 不绑核\n");
                }
            } else {
                pin = std::atoi(value.c_str());
                if (pin < 0) {
                    std::fprintf(stderr, "[bench] --pin=<N>：N 非法 ⇒ 不绑核\n");
                }
            }
            continue;
        }
        std::fprintf(stderr, "[bench] 未知参数：%s\n", arg.c_str());
        usage();
        return 3;
    }

    /* ── 绑核（在任何测量之前做，且只做一次） */
    int pinned = -1;
    if (pin >= 0) {
        pinned = xmbench::pinToCpu(pin);
        if (pinned < 0) {
            std::fprintf(stderr, "[bench] sched_setaffinity(cpu=%d) 失败 ⇒ 不绑核\n", pin);
        }
    }

    /* 报告头：以 '#' 开头 ⇒ benchgate.py 忽略（它按数据行解析） */
    std::printf("# XMathBench build=%s cpu=%s cores=%s freq=%s membw=%s\n",
                XM_BENCH_BUILD_TAG,
                XM_BENCH_CPU_MODEL,
                XM_BENCH_CPU_CORES,
                XM_BENCH_FREQ_POLICY,
                XM_BENCH_MEM_BW_TIER);
    /* 后端配置（18 篇 §1.1：「可选后端 **固定并记录**；基线文件必须记下后端配置」）
       —— 此前报告头只有构型与硬件，没有后端 ⇒ 两台后端配置不同的机器产出的基线
       **无法解释**（性能不可比却看不出差异在哪）。故显式写出各后端的开关状态。 */
    std::printf("# backends %s\n", XM_BENCH_BACKENDS);
    /* 测量口径行（降噪改造后新增）：时钟源 / 聚合 / 轮数 / 窗口 / 工作量单位 */
    const std::string pinDesc = (pinned >= 0) ? std::to_string(pinned) : std::string("none");
    std::printf("# caliber clock=%s agg=%s reps=%d window_ns=%.0f workload=iters pin=%s\n",
                xmbench::clockName(),
                xmbench::aggName(),
                xmbench::kDefaultReps,
                xmbench::kMinWindowNs,
                pinDesc.c_str());
    /* 采样瞬间的机器负载（共用机 ⇒ 外部负载的第一手证据） */
    std::printf("# loadavg %s\n", loadAvg().c_str());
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

    rep.flush();
    return 0;
}
