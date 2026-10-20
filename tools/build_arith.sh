#!/usr/bin/env bash
# ==============================================================================
#  XMath — L0-Arith 专属构建与验收脚本
#  文件:   tools/build_arith.sh
#  职责:   configure → build → ctest → 运行测试二进制，如实汇报每一步的读数
#  说明:   本脚本是 **L0-Arith 组员专属**的，不改动 tools/build_wsl.sh（那归
#          L0-Core 组员路权）。两者并存：本脚本用**隔离的构建目录**
#          build/w2a/，不碰他人的 build/、build/wt1/、build/lead-verify/。
#
#          为什么不直接用 build_wsl.sh：它把 PRESET 映射到固定的构建目录
#          （dev → build/），而并行开发要求构建目录互斥；build_wsl.sh 虽支持
#          BUILD_DIR 覆盖，但它同时接管 configure/build/test 三步，验收时我需要
#          **逐条命令的原始读数**（哪条失败、失败在哪一步），故自建一份。
#
#          用法: wsl -d Ubuntu-26.04 -- bash /mnt/e/MiniMax/XMath/tools/build_arith.sh [all|configure|build|test]
#          环境变量:
#            REPO_DIR   仓库根（默认 /mnt/e/MiniMax/XMath）
#            BUILD_DIR  构建目录（默认 ${REPO_DIR}/build/w2a —— 本组独占）
# ==============================================================================
set -u
set -o pipefail

REPO_DIR="${REPO_DIR:-/mnt/e/MiniMax/XMath}"
BUILD_DIR="${BUILD_DIR:-${REPO_DIR}/build/w2a}"
ACTION="${1:-all}"

step_configure() {
    echo "--- configure: ${BUILD_DIR} (Ninja / Dev / GTest=OFF) ---"
    mkdir -p "${BUILD_DIR}"
    (cd "${REPO_DIR}" && cmake -S "${REPO_DIR}" -B "${BUILD_DIR}" -G Ninja \
        -DCMAKE_BUILD_TYPE=Dev -DXM_WITH_GTEST=OFF) || return 1
    return 0
}

step_build() {
    echo "--- build ---"
    local log="${BUILD_DIR}/build_arith.log"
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
    echo "--- 测试二进制直跑（实测断言台账）---"
    local exe="${BUILD_DIR}/tests/xmath_tests"
    if [ ! -x "${exe}" ]; then
        echo "ERROR: 找不到测试二进制 ${exe}"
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
