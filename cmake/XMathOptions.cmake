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
# ⚠ 旗串必须用**分号**分隔，不能用空格：顶层按 `target_compile_options` 展开，
# 空格分隔会被当成**一个**参数传给编译器 ⇒ "unrecognized argument to '-fsanitize='"。
#   （R3 实测：四个消毒器预设此前全部静默废掉。）
if(XM_SANITIZE STREQUAL "address")
    set(XM_SAN_FLAGS "-fsanitize=address;-fno-omit-frame-pointer;-g")
elseif(XM_SANITIZE STREQUAL "undefined")
    set(XM_SAN_FLAGS "-fsanitize=undefined;-fno-sanitize-recover=all;-g")
elseif(XM_SANITIZE STREQUAL "thread")
    set(XM_SAN_FLAGS "-fsanitize=thread;-g")
elseif(XM_SANITIZE STREQUAL "fuzz")
    # libFuzzer 是 clang 内置，gcc/MSVC 无等价物 ⇒ 对非 clang 明确报错，
    # 而不是让它静默得到空旗串、表现为"构建成功但根本没消毒"。
    if(NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        message(FATAL_ERROR
            "XM_SANITIZE=fuzz 需要 Clang（libFuzzer 为 clang 内置）；"
            "当前编译器 ${CMAKE_CXX_COMPILER_ID} 无等价物。"
            "gcc/MSVC 下请改用 -DXM_SANITIZE=address 跑种子集。")
    endif()
    set(XM_SAN_FLAGS "-fsanitize=fuzzer,address;-fno-omit-frame-pointer;-g")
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
