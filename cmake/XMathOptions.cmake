# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  XMath — 编译选项、浮点策略与后端依赖                                          ║
# ║  文件:   cmake/XMathOptions.cmake                                          ║
# ║  职责:   集中定义全部编译选项、消毒器旗串、可选后端探测                  ║
# ║  说明:   所有 option() 的默认值即"零依赖、零外部工具链"基线；           ║
# ║          任何默认非 OFF 的选项都必须在 01 篇 §2 门禁表登记             ║
# ╚══════════════════════════════════════════════════════════════════════════╝

# ── 构建开关 ──────────────────────────────────────────────────────────────────
option(XM_BUILD_TESTS  "构建测试目标"                ON)
option(XM_BUILD_BENCH  "构建基准目标"                ON)
option(XM_WERROR       "把警告当错误"                ON)

# ── 浮点策略 ──────────────────────────────────────────────────────────────────
# XM_FP_FAST=ON 时：撤销 -ffp-contract=off（允许 FMA 收缩）+ 允许重排。
# 代价（必须写进 README 与 03 篇 §6）：**位级可复现性作废**，
# 同输入在不同编译选项/不同机器上可能给出不同的末位。默认 OFF。
option(XM_FP_FAST      "允许 FMA 收缩与快速数学（牺牲位级可复现）" OFF)

# ── 消毒器（旗串在 CMakeLists.txt 头部算出，此处只定义取值）─────────────────
set(XM_SANITIZE "" CACHE STRING "address|undefined|thread|fuzz")
set(XM_SAN_FLAGS "")
# ⚠ **编译旗与链接旗必须分开**（rev2，2026-10-22 负责人实测后新增）：
#   `fuzz` 的 libFuzzer 运行时**自带 main** ⇒ 若把它放进**全局链接旗**，
#   每一个可执行文件（库测试 / bench / 将来的 fuzz 目标）都会去链接 fuzzer 的
#   main ⇒ 与自有 main 冲突（实测 `multiple definition of 'main'`），或在没有
#   入口函数时 `undefined reference to 'LLVMFuzzerTestOneInput'`。
#   ⇒ 实测结论（按 CMake 的真实形态：**编译与链接是两条独立命令**）：
#     · 编译 `-fsanitize=fuzzer,address` + 只链 `-fsanitize=address` ⇒ **链接成功**
#       （ASan 运行时提供 fuzzer 插桩所需的 `__sanitizer_cov_*` 符号）
#       ⇒ 故**编译旗可以全局下发**（含 fuzzer 插桩）。
#     · fuzz 目标自己必须**链接** `-fsanitize=fuzzer`（它提供 main 与驱动循环）
#       且**不得定义 main** ⇒ 这条链接旗**只能下发给 fuzz 目标**。
#   ⇒ 故：`XM_SAN_FLAGS` = 编译旗（全局）；`XM_SAN_LINK_FLAGS` = 链接旗（全局，
#     **fuzz 时不含 fuzzer**）。
set(XM_SAN_LINK_FLAGS "")
# ⚠ 旗串必须用**分号**分隔，不能用空格：顶层按 `target_compile_options` 展开，
# 空格分隔会被当成**一个**参数传给编译器 ⇒ "unrecognized argument to '-fsanitize='"。
#   （R3 实测：四个消毒器预设此前全部静默废掉。）
if(XM_SANITIZE STREQUAL "address")
    set(XM_SAN_FLAGS "-fsanitize=address;-fno-omit-frame-pointer;-g")
    set(XM_SAN_LINK_FLAGS "${XM_SAN_FLAGS}")
elseif(XM_SANITIZE STREQUAL "undefined")
    set(XM_SAN_FLAGS "-fsanitize=undefined;-fno-sanitize-recover=all;-g")
    set(XM_SAN_LINK_FLAGS "${XM_SAN_FLAGS}")
elseif(XM_SANITIZE STREQUAL "thread")
    set(XM_SAN_FLAGS "-fsanitize=thread;-g")
    set(XM_SAN_LINK_FLAGS "${XM_SAN_FLAGS}")
elseif(XM_SANITIZE STREQUAL "fuzz")
    # libFuzzer 是 clang 内置，gcc/MSVC 无等价物 ⇒ 对非 clang 明确报错，
    # 而不是让它静默得到空旗串、表现为"构建成功但根本没消毒"。
    if(NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        message(FATAL_ERROR
            "XM_SANITIZE=fuzz 需要 Clang（libFuzzer 为 clang 内置）；"
            "当前编译器 ${CMAKE_CXX_COMPILER_ID} 无等价物。"
            "gcc/MSVC 下请改用 -DXM_SANITIZE=address 跑种子集。")
    endif()
    # 编译旗含 fuzzer（全局插桩）；链接旗**只含 address**（fuzzer 的链接旗归 fuzz 目标自己）。
    set(XM_SAN_FLAGS "-fsanitize=fuzzer,address;-fno-omit-frame-pointer;-g")
    set(XM_SAN_LINK_FLAGS "-fsanitize=address;-fno-omit-frame-pointer;-g")
endif()

# ── 可选后端（全部默认 OFF ⇒ 零强制外部依赖）────────────────────────────────
# 原则（00 篇 §4）：XMath 的**可选加速后端**不得成为**强制依赖**。
# 没有 GMP/FLINT/MPFR 时，L0 退化为内置软件实现（精度与功能不变，仅性能降级），
# 门禁 G3 在"无后端"构型下必须全绿。
option(XM_WITH_GMP     "链接 GMP（任意精度整数）"          OFF)
option(XM_WITH_MPFR    "链接 MPFR（任意精度浮点）"        OFF)
option(XM_WITH_FLINT   "链接 FLINT（精确代数/球算术）"    OFF)
option(XM_WITH_LAPACK  "链接 LAPACK/BLAS（稠密分解）"     OFF)
option(XM_WITH_CUDA    "构建 GPU 后端（CUDA）"            OFF)
option(XM_WITH_MKL     "链接 Intel MKL（稠密分解）"       OFF)

# ── LAPACK 探测：选项**不得撒谎** ──────────────────────────────────────────────
# ⚠ R2 修正：此前 `XM_WITH_LAPACK=ON` 直接把 `XM_HAVE_LAPACK` 置 1，而顶层
#   **没有** find_package(LAPACK) 探测 ⇒ "开了选项但库不存在"会变成**链接期硬错误**
#   （而不是降级）。这违反 03 篇 §7「后端缺失不得改变语义，只允许改变性能与误差界」
#   的前提：缺后端时应当**降级并说清楚**，而不是炸在链接期。
#   ⇒ 探测不到就**把选项降回 OFF**并明确告知，绝不谎报能力。
if(XM_WITH_LAPACK)
    find_package(LAPACK QUIET)
    if(LAPACK_FOUND)
        message(STATUS "XMath: 找到 LAPACK ${LAPACK_VERSION}（稠密分解走后端）")
    else()
        message(WARNING "XMath: 请求了 XM_WITH_LAPACK=ON，但未找到 LAPACK —— "
                        "**已降级为 OFF**（使用内置稠密实现）。这不是错误，"
                        "但意味着性能基线不来自 LAPACK。")
        set(XM_WITH_LAPACK OFF CACHE BOOL "链接 LAPACK/BLAS（稠密分解）" FORCE)
    endif()
endif()

set(XM_BACKEND_LIST "")
# ⚠ 每条 if 单独一行：CMake 的命令分隔符是换行或 `;`，
# 把 `if(...) list(...) endif()` 写在同一行是**解析错误**（R2 实测：
# "Parse error. Expected a newline, got identifier with text 'list'"）。
if(XM_WITH_GMP)
    list(APPEND XM_BACKEND_LIST GMP)
endif()
if(XM_WITH_MPFR)
    list(APPEND XM_BACKEND_LIST MPFR)
endif()
if(XM_WITH_FLINT)
    list(APPEND XM_BACKEND_LIST FLINT)
endif()
if(XM_WITH_LAPACK)
    list(APPEND XM_BACKEND_LIST LAPACK)
endif()
if(XM_WITH_MKL)
    list(APPEND XM_BACKEND_LIST MKL)
endif()
message(STATUS "XMath: 可选后端 = ${XM_BACKEND_LIST}")

# ── 基准 harness 的硬件标识（18 篇 §1.1：没有硬件标识的基线无法跨机解释）────────
# ⚠ **量具必须说清读的是哪个构建、哪台机器**（XK/XN 的血泪教训）：
#   基准基线会被原样搬运到别的机器上比对 ⇒ 报告头缺 CPU 型号/核数/频率策略时，
#   "换了机器读数变慢"会被误判成"代码变慢了"。
#   ⇒ CPU 型号与核数由 CMake 在**配置期**探测并固化；频率策略与内存带宽档
#     由使用者显式声明（无法自动探测，且不同机器不可比）。
find_package(Threads QUIET)
set(XM_BENCH_CPU_MODEL "unknown")
set(XM_BENCH_CPU_CORES "unknown")
if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND EXISTS "/proc/cpuinfo")
    file(READ "/proc/cpuinfo" _cpuinfo)
    string(REGEX MATCH "model name[ \t]*:[ \t]*([^\n]+)" _m "${_cpuinfo}")
    if(CMAKE_MATCH_1)
        set(XM_BENCH_CPU_MODEL "${CMAKE_MATCH_1}")
    endif()
    execute_process(COMMAND "nproc" OUTPUT_VARIABLE _nproc OUTPUT_STRIP_TRAILING_WHITESPACE
                    ERROR_QUIET RESULT_VARIABLE _rc)
    if(_rc EQUAL 0)
        set(XM_BENCH_CPU_CORES "${_nproc}")
    endif()
elseif(WIN32)
    set(XM_BENCH_CPU_MODEL "$ENV{PROCESSOR_IDENTIFIER}")
    execute_process(COMMAND "powershell" -NoProfile -Command
                    "(Get-CimInstance Win32_Processor).NumberOfLogicalProcessors"
                    OUTPUT_VARIABLE _cores OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(_cores)
        set(XM_BENCH_CPU_CORES "${_cores}")
    endif()
endif()
# 频率策略与内存带宽档：**不可自动探测**（随机器电源/温度策略变化），
# 由使用者显式声明；未声明时报告头写 "undeclared"（不猜、不留空）。
set(XM_BENCH_FREQ_POLICY "undeclared" CACHE STRING
    "基准测量时的 CPU 频率策略（如 performance/power-saver/固定频率），报告头会带上")
set(XM_BENCH_MEM_BW_TIER "undeclared" CACHE STRING
    "基准测量时的内存带宽档（如 DDR5-4800 双通道），报告头会带上")
message(STATUS "XMath: 基准硬件标识 = ${XM_BENCH_CPU_MODEL} / ${XM_BENCH_CPU_CORES} 核 / "
               "频率策略=${XM_BENCH_FREQ_POLICY} / 内存档=${XM_BENCH_MEM_BW_TIER}")

# ── 编译期能力宏（公共头据此切换实现分支）──────────────────────────────────
# 注意：这些宏**只表达"本 TU 具备何种能力"**，不表达"用户想要什么精度"；
# 后者由运行时/类型层表达（03 篇 §2 精度策略）。
# ⚠ 后端能力宏必须下发 **0/1**，不能把 CMake 的 `ON`/`OFF` 原样塞进去：
#   `#if XM_HAVE_GMP` 见到字符串 `ON` 时求值为 0 ⇒ **开了 GMP 也判成"没有"**。
#   用生成表达式 `$<BOOL:...>` 统一成 1/0（03 篇 §3.5：编译期能力宏）。
add_compile_definitions(
    XM_NO_EXCEPTIONS=1
    XM_NO_RTTI=1
    XM_HAVE_GMP=$<BOOL:${XM_WITH_GMP}>
    XM_HAVE_MPFR=$<BOOL:${XM_WITH_MPFR}>
    XM_HAVE_FLINT=$<BOOL:${XM_WITH_FLINT}>
    XM_HAVE_LAPACK=$<BOOL:${XM_WITH_LAPACK}>
    XM_HAVE_MKL=$<BOOL:${XM_WITH_MKL}>
    XM_HAVE_CUDA=$<BOOL:${XM_WITH_CUDA}>)
