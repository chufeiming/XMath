#!/usr/bin/env bash
# ==============================================================================
#  XMath — WSL 构建与测试脚本
#  文件:   tools/build_wsl.sh
#  职责:   在 WSL 内完成 configure → build → ctest 三步，并如实汇报结果
#  说明:   PowerShell→WSL 传参有引号陷阱（`$?`、`(`、反引号会被吃掉），故把
#          逻辑写成本脚本，调用方只传纯参数，不在命令行里拼 shell 片段。
#
#  用法:   wsl -d <发行版> -- bash /mnt/e/MiniMax/XMath/tools/build_wsl.sh [all|configure|build|test]
#          环境变量:
#            REPO_DIR       仓库根（默认 /mnt/e/MiniMax/XMath）
#            PRESET         构型名（默认 dev；dev/asan/ubsan/tsan/debug/release/nobackend）
#            BUILD_DIR      构建目录（默认 dev→build/，其余→build/<preset>/）
#            XM_BUILD_BENCH 是否构建 bench（默认 OFF：上游 bench/ 尚未就位）
#            XM_WITH_GTEST  是否集成 GoogleTest（默认 OFF：FetchContent 需要网络）
#            XM_EXTRA_CXX_FLAGS / XM_EXTRA_LINK_FLAGS  额外编译/链接旗串（可空）
#
#  ⚠ 已知上游缺陷与本脚本的规避（**只报告、不改负责人文件**）：
#    ① cmake/XMathOptions.cmake 把消毒器旗串写成**空格分隔的单串**
#       （"-fsanitize=address -fno-omit-frame-pointer -g"），而顶层用
#       target_compile_options(... ${XM_SAN_FLAGS}) 展开——CMake 的列表分隔符是
#       **分号**不是空格 ⇒ 整串被当成**一个**旗传给编译器 ⇒
#       "unrecognized argument to '-fsanitize=' option"，四个消毒器预设全废。
#       规避：置 XM_SANITIZE 为空（不让坏旗串下发），改用 CMAKE_CXX_FLAGS /
#       CMAKE_EXE_LINKER_FLAGS 直接下发消毒器旗。
#    ② cmake/XMathPresets.json 的 schema v3 不认 binaryVariables 与
#       testPresets.outputOnFailure ⇒ `cmake --preset` 读不动；本脚本回退到
#       等价缓存变量的直接 configure。
#
#  诚实登记: configure 优先走 `cmake --preset`；若预设文件本身不可用（上游
#            CMakePresets.json 的 schema 缺陷），脚本**如实打印失败原因**并回退
#            到等价缓存变量的直接 configure，不隐藏、不假装成功。
# ==============================================================================
set -u
set -o pipefail

REPO_DIR="${REPO_DIR:-/mnt/e/MiniMax/XMath}"
PRESET="${PRESET:-dev}"
ACTION="${1:-all}"
XM_BUILD_BENCH="${XM_BUILD_BENCH:-OFF}"
XM_WITH_GTEST="${XM_WITH_GTEST:-OFF}"
XM_EXTRA_CXX_FLAGS="${XM_EXTRA_CXX_FLAGS:-}"
XM_EXTRA_LINK_FLAGS="${XM_EXTRA_LINK_FLAGS:-}"

# dev 构型的构建目录必须是仓库根的 build/（门禁口径：cmake --build build -j）
case "${PRESET}" in
    dev) DEFAULT_BUILD_DIR="${REPO_DIR}/build" ;;
    *)   DEFAULT_BUILD_DIR="${REPO_DIR}/build/${PRESET}" ;;
esac
BUILD_DIR="${BUILD_DIR:-${DEFAULT_BUILD_DIR}}"

# 预设的等价缓存变量（回退路径用）
preset_cache_args() {
    case "$1" in
        dev)       echo "-DCMAKE_BUILD_TYPE=Dev -DXM_SANITIZE= -DXM_WERROR=ON" ;;
        asan)      echo "-DCMAKE_BUILD_TYPE=Dev -DXM_SANITIZE=address -DXM_WERROR=ON" ;;
        ubsan)     echo "-DCMAKE_BUILD_TYPE=Dev -DXM_SANITIZE=undefined -DXM_WERROR=ON" ;;
        tsan)      echo "-DCMAKE_BUILD_TYPE=Dev -DXM_SANITIZE=thread -DXM_WERROR=ON" ;;
        debug)     echo "-DCMAKE_BUILD_TYPE=Debug -DXM_SANITIZE= -DXM_WERROR=ON" ;;
        release)   echo "-DCMAKE_BUILD_TYPE=Release -DXM_SANITIZE= -DXM_WERROR=ON" ;;
        nobackend) echo "-DCMAKE_BUILD_TYPE=Dev -DXM_SANITIZE= -DXM_WERROR=ON" ;;
        *)         echo "" ;;
    esac
}

step_configure() {
    echo "--- configure (preset=${PRESET}, build=${BUILD_DIR}) ---"
    mkdir -p "${BUILD_DIR}"
    local log="${BUILD_DIR}/configure.log"
    # 消毒器旗串走 XM_EXTRA_CXX_FLAGS（见文件头"已知上游缺陷"①）：
    # 上游 XM_SAN_FLAGS 是空格分隔的单串，展开后被当成一个旗 ⇒ 编译器报
    # "unrecognized argument to '-fsanitize=' option"。故此处置 XM_SANITIZE 为空
    # （不让坏旗串下发），改由 CMAKE_CXX_FLAGS / CMAKE_EXE_LINKER_FLAGS 直发。
    # 旗串含空格 ⇒ 必须作为**单个**参数传给 cmake，故用数组保引号。
    local extra_args=()
    if [ -n "${XM_EXTRA_CXX_FLAGS}" ]; then
        extra_args+=("-DXM_SANITIZE=")
        extra_args+=("-DCMAKE_CXX_FLAGS=${XM_EXTRA_CXX_FLAGS}")
    fi
    if [ -n "${XM_EXTRA_LINK_FLAGS}" ]; then
        extra_args+=("-DCMAKE_EXE_LINKER_FLAGS=${XM_EXTRA_LINK_FLAGS}")
    fi
    if (cd "${REPO_DIR}" && cmake --preset "${PRESET}" >"${log}" 2>&1); then
        echo "configure: OK（走 cmake --preset）"
        return 0
    fi
    echo "*** cmake --preset ${PRESET} 失败 —— 上游 CMakePresets.json 缺陷，日志前 12 行："
    sed -n '1,12p' "${log}"
    echo "--- 回退：等价缓存变量的直接 configure ---"
    local args
    args="$(preset_cache_args "${PRESET}")"
    # shellcheck disable=SC2086
    if (cd "${REPO_DIR}" && cmake -S "${REPO_DIR}" -B "${BUILD_DIR}" ${args} \
            "${extra_args[@]}" \
            "-DXM_BUILD_BENCH=${XM_BUILD_BENCH}" "-DXM_WITH_GTEST=${XM_WITH_GTEST}" \
            >"${log}.fallback" 2>&1); then
        echo "configure: OK（回退路径）"
        return 0
    fi
    echo "*** configure 失败 —— 日志前 40 行："
    sed -n '1,40p' "${log}.fallback"
    return 1
}

step_build() {
    echo "--- build ---"
    local log="${BUILD_DIR}/build.log"
    cmake --build "${BUILD_DIR}" -j "$(nproc)" 2>&1 | tee "${log}"
    local rc="${PIPESTATUS[0]}"
    local warns
    warns="$(grep -c -i 'warning:' "${log}" 2>/dev/null || true)"
    echo "build: rc=${rc} warning 数=${warns:-0}"
    return "${rc}"
}

step_test() {
    echo "--- ctest ---"
    ctest --test-dir "${BUILD_DIR}" --output-on-failure
    local rc=$?
    echo "--- 断言台账（直接运行可执行文件） ---"
    # 可执行文件落在 build/tests/（目标在 tests/CMakeLists.txt 中定义）
    local exe=""
    if [ -x "${BUILD_DIR}/xmath_tests" ]; then
        exe="${BUILD_DIR}/xmath_tests"
    elif [ -x "${BUILD_DIR}/tests/xmath_tests" ]; then
        exe="${BUILD_DIR}/tests/xmath_tests"
    fi
    if [ -z "${exe}" ]; then
        echo "ERROR: 找不到 xmath_tests 可执行文件"
        return 1
    fi
    "${exe}" || rc=$?
    return "${rc}"
}

case "${ACTION}" in
    configure) step_configure ;;
    build)     step_build ;;
    test)      step_test ;;
    all)
        step_configure || exit 1
        step_build || exit 1
        step_test || exit 1
        ;;
    *)
        echo "用法: $0 [all|configure|build|test]" >&2
        exit 64
        ;;
esac
