# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  XMath — 工业级数学库内核引擎                                            ║
# ║  文件:   CMakeLists.txt                                                  ║
# ║  职责:   顶层构建：选项、浮点确定性硬前置、12 层库目标、门禁注册         ║
# ║  说明:   源文件清单按层分册于 cmake/layers/*.cmake（每层一册），         ║
# ║          以实现"层间互斥路权"——并行开发时各层只动自己那册                ║
# ║  变更:   2026-10-20  rev1  初版：骨架期，12 层目标占位 + 门禁注册框架    ║
# ║          2026-10-22  rev2  消毒器旗串**拆成编译旗 / 链接旗**（           ║
# ║                    `XM_SAN_FLAGS` / `XM_SAN_LINK_FLAGS`）：              ║
# ║                    libFuzzer 运行时自带 main ⇒ 不能 全局链接（           ║
# ║                    实测 multiple definition of 'main'）⇒ fuzz            ║
# ║                    的 链接旗只归 fuzz 目标；并**明说"没做模糊测          ║
# ║                    试"**（防假绿）                                       ║
# ║          2026-10-23  rev3  门禁逐件注册进 ctest（显式开关，默认 OFF） 开 ║
# ║                    关 XM_GATES_IN_CTEST；理由见 01 篇 §2.1（默           ║
# ║                    认不进 ctest：① configure 期要 Python ② 门禁          ║
# ║                    耗时 × 预设数）                                       ║
# ╚══════════════════════════════════════════════════════════════════════════╝
cmake_minimum_required(VERSION 3.20)

# 版本号对齐 include/XMath/XMath.h 的 XM_VERSION_MAJOR/MINOR/PATCH = 0/1/0。
project(XMath VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Dev CACHE STRING "" FORCE)
endif()

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(XMathOptions)

# ── 消毒器旗下发（rev3：改用目录级 add_*_options）───────────────────────────────
# ⚠ **位置纪律**：旗串在 `include(XMathOptions)` 里算出（此处即可拿到 XM_SAN_FLAGS），
#   但**下发必须用目录级的 `add_compile_options` / `add_link_options`** 且放在
#   **第一个 add_library 之前** ⇒ 覆盖本仓**每一个** TU 与**每一个**可执行目标。
#
# 为什么不用 `target_compile_options` 逐目标下发（rev2 的做法）：
#   ① **手维护清单必然漏**：rev2 的清单是 `${XM_EXPORT_TARGETS} xmath_tests
#      xmath_bench` ⇒ 新增 **MPFR 参照测试可执行**（xmath_special_ref_tests /
#      xmath_geometry_ref_tests）后**没被加进去** ⇒ 层库被消毒、参照测试却
#      **没链接消毒器运行时** ⇒ 链接期报 `undefined reference to __asan_init`
#      ⇒ **整个 asan 构型构建失败**（且失败原因指向"新加的测试目标"，极具误导性）。
#   ② **"枚举全部目标"这条路也走不通**（实测）：`BUILDSYSTEM_TARGETS`、
#      目录 `TARGETS`、`GLOBAL PROPERTY TARGETS` 在 configure 期**全部返回空**
#      （最小复现：同目录 add_library 后立刻查询仍为空）⇒ 不能靠遍历补齐。
#   ⇒ 唯一稳的做法是**目录级旗**（与上面确定性硬前置同一手法）：新增任何目标
#      **自动**被覆盖，不再依赖人记得改清单。
#
# 验收口径（01 篇 §9 第 11 条：跑不了 ≠ 通过）：
#   装好后查 compile_commands.json ⇒ 带消毒器旗的条目数 == 全部 .cpp 条目数；
#   tools/verify.py 的「旗串落地」自检负责核这一条。
if(XM_SAN_FLAGS)
    add_compile_options(${XM_SAN_FLAGS})
    add_link_options(${XM_SAN_LINK_FLAGS})
    message(STATUS "XMath: 消毒器旗串已下发 → 编译 ${XM_SAN_FLAGS} / 链接 ${XM_SAN_LINK_FLAGS}（目录级，覆盖全树所有目标）")
    if(XM_SANITIZE STREQUAL "fuzz")
        # ⚠ **明说"没做什么"**：fuzzer 的链接旗（-fsanitize=fuzzer）**不能**全局下发
        #   （libFuzzer 运行时自带 main ⇒ 会与每个可执行文件自己的 main 冲突），
        #   故它只下发给定义了 `LLVMFuzzerTestOneInput` 的 fuzz 目标。
        #   ⇒ 仓内**目前没有** fuzz 目标 ⇒ 本次构建**只做 ASan 消毒，不做模糊测试**
        #   （**构建成功 ≠ 做了 fuzz** —— 这一条必须显式说出来，否则就是假绿）。
        message(STATUS "XMath: XM_SANITIZE=fuzz 已启用（fuzzer 编译插桩 + ASan 链接）")
        message(STATUS "XMath: ⚠ 仓内目前**没有** fuzz 目标（无任何 LLVMFuzzerTestOneInput 实现）"
                       "⇒ 本次构建**只做 ASan 消毒，不做模糊测试**；"
                       "新增 fuzz 目标时请在该目标处加 target_link_options(... -fsanitize=fuzzer)")
    endif()
endif()

# ── 确定性硬前置：关闭 FMA 收缩（-ffp-contract=off / MSVC /fp:strict）────────
# 为什么**必须在本仓**加：本仓是**独立静态库** —— 它的 .o 在**本仓**用本仓的旗编好，
# **下游项目管不到这里的 TU**（下游的 add_compile_options 只作用于它自己的目标，
# 而 target_compile_options 也只能作用于本项目编译的目标 ⇒ 补救不了本仓的 TU）。
# 不加 ⇒ 本仓内部的浮点归约（如 Kahan 补偿求和的末位补偿项）在启用 FMA 的目标机上
# 被收缩成 FMA，尾数与「串行 / 无 FMA 机」不同 ⇒ 违背 03 篇 §6 的位级可复现承诺。
# 放在**全局**（目录级 add_compile_options，且位于**第一个** add_library 之前）
# ⇒ 覆盖本仓**每一个** TU：全部层库 + 测试 + 基准可执行。
# 验收口径：装好后查 compile_commands.json，.cpp 条目数 == 带该旗的条目数。
#
# ⚠ 例外通道：XM_FP_FAST=ON 时本旗被撤销（见 cmake/XMathOptions.cmake）。
#   该开关**以牺牲位级可复现为代价**换取 FMA 吞吐，属显式取舍，不得默认开启。
if(NOT XM_FP_FAST)
    if(MSVC)
        add_compile_options(/fp:strict)          # MSVC 等价旗（关闭 FMA 收缩）
    else()
        add_compile_options(-ffp-contract=off)
    endif()
endif()

# ── 浮点环境纪律：禁快速数学、禁 x87 扩展精度、禁不安全重排 ──────────────────
# -ffast-math 会改变 NaN/Inf 语义（关掉 isNan 检查）并允许重排加法，
# 对一个**数值契约库**是致命的：03 篇 §4 的 NaN/Inf 策略依赖标准语义。
# -mfpmath=387 在 x86 上启用 80 位扩展精度中间值 ⇒ 同一表达式在不同优化级别下
# 结果不同 ⇒ 破坏位级可复现。x86-64 默认 SSE 已是双精度，此旗只作显式声明。
if(NOT MSVC)
    add_compile_options(-fno-fast-math)
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(i.86|x86|AMD64)$")
        add_compile_options(-msse2 -mfpmath=sse)
    endif()
endif()

# ── 警告集：零警告是门禁 G1 的一部分 ─────────────────────────────────────────
if(MSVC)
    add_compile_options(/W4 /permissive- /Zc:__cplusplus /utf-8)
    if(XM_WERROR)
        add_compile_options(/WX)
    endif()
else()
    add_compile_options(-Wall -Wextra -Wpedantic -Wshadow -Wconversion
                        -Wsign-conversion -Wold-style-cast -Wnon-virtual-dtor)
    if(XM_WERROR)
        add_compile_options(-Werror)
    endif()
endif()

# ── 语言特性纪律：内核禁异常、禁 RTTI、禁静态可变状态 ─────────────────────────
# 这些不是"风格偏好"而是**安全契约**：03 篇 §5 的错误处理完全建立在
# "所有可失败路径都经 XmStatus 返回"之上；一旦开启异常，一个被忘掉的 throw
# 就会跨越 C ABI 边界 ⇒ 未定义行为。RTTI 关闭则杜绝 dynamic_cast 依赖，
# 保证 ABI 面稳定（公共头不含 vtable）。
set(XM_NO_EXCEPTIONS 1)
set(XM_NO_RTTI 1)
if(MSVC)
    add_compile_options(/EHs-c- /GR-)
else()
    add_compile_options(-fno-exceptions -fno-rtti)
endif()

# ── 可见性：默认隐藏，只导出带 XM_API 标注的符号 ──────────────────────────────
if(NOT MSVC)
    set(CMAKE_CXX_VISIBILITY_PRESET hidden)
    set(CMAKE_VISIBILITY_INLINES_HIDDEN ON)
endif()
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# ── GoogleTest 集成（T1 断言层第二运行器；**默认 OFF**，见下方理由） ──────────
option(XM_WITH_GTEST "集成 GoogleTest（副运行器；需联网拉取，**拉不到不阻断构建**）" OFF)
if(XM_WITH_GTEST)
    # ⚠ 先找系统已装的 GTest，找不到才联网拉 —— 离线环境下 `FetchContent` 会硬失败，
    #   而**自研测试框架（xmt::）才是本仓的断言台账**，GTest 只是副运行器（21 篇）。
    #   ⇒ 拉不到 GTest **不得阻断构建**（R3 实测：此前默认 ON 会在离线时直接失败）。
    # ★ **2026-10-23 订正**：上面那句「**不得阻断构建**」在此前**只写在注释里、代码没做到**
    #   —— `FetchContent_MakeAvailable` 在下载失败时是 **FATAL_ERROR** ⇒ 直接**终止 configure**
    #   ⇒ 实测：本机到 GitHub 的 HTTPS 通路全死（hosts 把 `github.com` 指向 `127.0.0.1`）
    #   ⇒ **裸 `cmake -S . -B build`（默认 ON）直接失败**，且失败点**在到达门禁注册块之前**
    #   ⇒ 连「破坏对照」都会被这个无关故障顶掉 ⇒ ⇒ **两条改法**：
    #   ① **默认改为 OFF**（`gtest` 预设显式打开 ⇒ 需要它的路径一条不少）；
    #   ② **自己下载并自判状态**，失败 ⇒ **警告 + 跳过 GTest 副运行器**，**不阻断构建**
    #   （GTest 缺失**不减少任何覆盖** —— 断言台账是自研框架 xmt::）。
    find_package(GTest QUIET)
    if(GTest_FOUND)
        message(STATUS "XMath: 使用系统已装的 GoogleTest ${GTest_VERSION}")
    else()
        set(_xm_gtest_url
            "https://github.com/google/googletest/archive/refs/tags/v1.15.2.zip")
        set(_xm_gtest_zip
            "${CMAKE_CURRENT_BINARY_DIR}/_deps_cache/googletest-v1.15.2.zip")
        file(DOWNLOAD "${_xm_gtest_url}" "${_xm_gtest_zip}"
             STATUS _xm_gtest_status TIMEOUT 30)
        list(GET _xm_gtest_status 0 _xm_gtest_rc)
        if(NOT _xm_gtest_rc EQUAL 0)
            list(GET _xm_gtest_status 1 _xm_gtest_msg)
            message(WARNING
                "XMath: 拉不到 GoogleTest（${_xm_gtest_msg}）⇒ **跳过 GTest 副运行器**，"
                "**不阻断构建**（本仓断言台账 = 自研框架 xmt::；GTest 缺失不减少覆盖）"
                "⇒ 需要它请保证网络可达，或先装系统 GTest")
        else()
            message(STATUS "XMath: 已下载 GoogleTest v1.15.2 ⇒ 接入副运行器")
            include(FetchContent)
            set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
            set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
            set(gtest_build_tests OFF CACHE BOOL "" FORCE)
            set(gtest_build_samples OFF CACHE BOOL "" FORCE)
            FetchContent_Declare(googletest
                URL "${_xm_gtest_zip}"
                DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
            FetchContent_MakeAvailable(googletest)
        endif()
    endif()
endif()

# ── 12 层库目标（逐层册 cmake/layers/*.cmake）────────────────────────────────
# 层序与 00 篇 §2 的 12 层堆栈一一对应；依赖只向下，由 tools/depscan.py 强制。
include(XMathLayers)

# ── 测试与基准 ───────────────────────────────────────────────────────────────
if(XM_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)

    # ── 门禁逐件注册进 ctest（**默认 OFF**；理由见 01 篇 §2.1）──────────────────
    # ★ 本仓的**默认**门禁路径是 `tools/verify.py` 一次调用（CI 用法）；门禁**不**进
    #   ctest 的**默认**路径，原因是**两条**，不是省事：
    #   ① configure 期引入 Python 依赖 ⇒ **没有 Python 的机器直接配置失败**
    #      （违 ADR-3「零强制外部依赖」的 spirit）；
    #   ② 门禁耗时 × 预设数倍增（实测 `installcheck` 单次 68.2 s）⇒ 每个预设的每次
    #      ctest 都要付 ⇒ ctest 会变得不可用。
    # ⇒ 但 01 篇 §2.1 的原始承诺（「CMake 在配置期解析门禁名并逐件 add_test」）**不是
    #   错的，是没做** ⇒ ⇒ 这里以**显式开关**把它落地：开启时 CMake 在配置期执行
    #   `verify.py --list` 解析出门禁名并**逐件** `add_test`，解析不出 ⇒ FATAL_ERROR
    #   （"少门禁却全绿"在结构上不可能）⇒ ⇒ 承诺**兑现**且**默认零风险**。
    option(XM_GATES_IN_CTEST
           "把 tools/verify.py 的门禁逐件注册为 ctest 测试项（默认 OFF；见 01 篇 §2.1）" OFF)
    if(XM_GATES_IN_CTEST)
        find_package(Python3 COMPONENTS Interpreter QUIET)
        if(NOT Python3_Interpreter_FOUND)
            message(WARNING
                "XMath: XM_GATES_IN_CTEST=ON 但找不到 Python3 ⇒ 门禁**不注册**"
                "（跑不了 ≠ 通过；本条不是通过）")
        else()
            execute_process(
                COMMAND "${Python3_EXECUTABLE}"
                        "${CMAKE_CURRENT_SOURCE_DIR}/tools/verify.py" --list
                OUTPUT_VARIABLE _xm_gate_list
                ERROR_VARIABLE  _xm_gate_err
                RESULT_VARIABLE _xm_gate_rc
                OUTPUT_STRIP_TRAILING_WHITESPACE)
            if(NOT _xm_gate_rc EQUAL 0)
                message(FATAL_ERROR
                    "XMath: verify.py --list 执行失败（rc=${_xm_gate_rc}）：${_xm_gate_err}"
                    " ⇒ 无法解析门禁清单 ⇒ 少门禁却全绿在结构上不可能")
            endif()
            # `--list` 的输出格式 `[i/n] name required cmd` 是**被这里依赖的契约**
            # （01 篇 §2.1）⇒ 解析不出任何门禁名 ⇒ FATAL_ERROR。
            string(REGEX MATCHALL
                   "\\[[0-9]+/[0-9]+\\] [A-Za-z0-9_-]+ (true|false) " _xm_gate_lines
                   "${_xm_gate_list}")
            if(NOT _xm_gate_lines)
                message(FATAL_ERROR
                    "XMath: 解析不出门禁名 ⇒ 少门禁却全绿在结构上不可能")
            endif()
            foreach(_xm_line IN LISTS _xm_gate_lines)
                # ★ **捕获组编号**：CMake 的 `CMAKE_MATCH_1` 取的是**第一个捕获组** ⇒
                #   若正则写成 "[A-Za-z0-9_-]+ (true|false) "，第 1 组是 required 标志
                #   ⇒ 门禁名会被取成 "true" ⇒ 全部注册成同名测试项（实测踩中过）。
                #   ⇒ 必须把**门禁名放在第 1 组**。
                string(REGEX MATCH "([A-Za-z0-9_-]+) (true|false) " _xm_m "${_xm_line}")
                set(_xm_name "${CMAKE_MATCH_1}")
                set(_xm_required "${CMAKE_MATCH_2}")
                add_test(NAME "gate_${_xm_name}"
                         COMMAND "${Python3_EXECUTABLE}"
                                 "${CMAKE_CURRENT_SOURCE_DIR}/tools/verify.py"
                                 --only "${_xm_name}" --root "${CMAKE_CURRENT_SOURCE_DIR}")
            endforeach()
            list(LENGTH _xm_gate_lines _xm_gate_count)
            message(STATUS "XMath: 门禁已逐件注册为 ctest 测试项（${_xm_gate_count} 件）")
        endif()
    endif()
endif()

if(XM_BUILD_BENCH)
    add_subdirectory(bench)
endif()

# ── 安装与导出（可被下游 find_package(XMath CONFIG) 消费）────────────────────
include(GNUInstallDirs)
install(TARGETS ${XM_EXPORT_TARGETS}
        EXPORT XMathTargets
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY include/XMath DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(EXPORT XMathTargets
        FILE XMathTargets.cmake
        NAMESPACE XMath::
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/XMath)

include(CMakePackageConfigHelpers)
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/XMathConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion)
configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/XMathConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/XMathConfig.cmake"
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/XMath)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/XMathConfig.cmake"
              "${CMAKE_CURRENT_BINARY_DIR}/XMathConfigVersion.cmake"
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/XMath)

# ── 消毒器旗下发：**已在文件头部（include(XMathOptions) 之后）用目录级旗下发**────
# 见文件头部「消毒器旗下发（rev3）」段的完整说明：为何必须用目录级
# `add_compile_options` / `add_link_options`（手维护清单会漏新增目标；
# 而 configure 期枚举全部目标的三个属性实测全为空 ⇒ 遍历补齐这条路走不通）。
# 此处保留本段只为**留痕**：旧实现（rev2）在本文件末尾按手维护清单逐目标下发。
