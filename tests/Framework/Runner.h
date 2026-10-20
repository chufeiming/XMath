/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Runner.h
 *  模块:   tests/Framework（自研轻量测试框架，零第三方依赖）
 *  职责:   套件注册表执行——表驱动注册、--filter 过滤、--list、计时与汇总
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **过滤命中 0 个套件必须判红（本仓对 XK 既有教训的继承与加强）**：XK 的
 *      Runner 在过滤不匹配时只打印提示并**返回 0**——那意味着"过滤写错了一个
 *      字母"会得到一次"全绿"，CI 照样通过。空跑即假绿。故本框架在 ran==0 时
 *      返回独立退出码 2，与"有套件失败"的 1 区分开，让 CI 能一眼看出是**没有
 *      东西可跑**而不是**跑挂了**。
 *
 *      **单一 main + 中心登记表**：多 .cpp 各带 main 会在链接期冲突；表驱动
 *      注册让"新增套件"只改一处，且 --list 能列出全部套件名。
 *
 *      **逐套件计时**：数值库的回归往往体现在耗时漂移上，把耗时与结果打印在
 *      同一张表里，比事后翻日志便宜得多。
 *------------------------------------------------------------------------------
 *  依赖:   <chrono>/<cstdio>/<cstring>（仅标准库）
 *  导出:   xmt::Suite、xmt::RunAll
 *  不变量: 任一套件失败 ⇒ RunAll 返回 1；无套件被执行 ⇒ 返回 2
 *  线程:   单线程（套件间顺序执行）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/
#ifndef XMATH_TESTS_FRAMEWORK_RUNNER_H
#define XMATH_TESTS_FRAMEWORK_RUNNER_H

#include <chrono>
#include <cstdio>
#include <cstring>

namespace xmt {

/// 套件登记项：name 供 --filter/--list；fn 返回 0 = 通过
struct Suite {
    const char* name;
    int (*fn)();
};

/// 执行全部登记套件（表驱动）
/// @param suites 套件表（main 唯一持有）
/// @param n      表长
/// @param argc/argv 支持 --filter <子串>、--list
/// @return 0 = 全绿；1 = 有套件失败；2 = 没有任何套件被执行（空跑，必须判红）
inline int RunAll(const Suite* suites, int n, int argc, char** argv)
{
    const char* filter = nullptr;
    for (int i = 1; i < argc; ++i) {
        if ((std::strcmp(argv[i], "--filter") == 0) && (i + 1 < argc)) {
            filter = argv[++i];
        } else if (std::strcmp(argv[i], "--list") == 0) {
            for (int j = 0; j < n; ++j) {
                std::printf("%s\n", suites[j].name);
            }
            return 0;
        }
    }

    int failed = 0;
    int ran = 0;
    double totalMs = 0.0;
    std::printf("%-20s %-8s %10s\n", "suite", "result", "ms");
    for (int j = 0; j < n; ++j) {
        if ((filter != nullptr) && (std::strstr(suites[j].name, filter) == nullptr)) {
            continue;
        }
        ++ran;
        const auto t0 = std::chrono::steady_clock::now();
        const int rc = suites[j].fn();
        const auto t1 = std::chrono::steady_clock::now();
        const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        totalMs += ms;
        if (rc != 0) {
            ++failed;
        }
        std::printf("%-20s %-8s %10.1f\n", suites[j].name, (rc == 0) ? "PASS" : "FAIL", ms);
    }
    std::printf("suites ran=%d failed=%d total=%.1fms\n", ran, failed, totalMs);

    if (ran == 0) {
        /* 空跑即假绿：必须判红。退出码 2 与"套件失败"的 1 区分，便于 CI 定位 */
        std::printf("ERROR: 没有套件被执行（--filter 未命中任何套件？）：空跑不得判绿\n");
        return 2;
    }
    return (failed == 0) ? 0 : 1;
}

} /* namespace xmt */

#endif /* XMATH_TESTS_FRAMEWORK_RUNNER_H */
