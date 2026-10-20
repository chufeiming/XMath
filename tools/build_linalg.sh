#!/usr/bin/env bash
# ==============================================================================
#  XMath — L3 稠密线性代数层的 WSL 构建与测试脚本
#  文件:   tools/build_linalg.sh
#  职责:   在 WSL 内完成 configure → build → ctest 三步（隔离构建目录 build/w3a）
#  说明:   PowerShell→WSL 传参有引号陷阱（`$?`、`(`、反引号会被吃掉），故把
#          逻辑写成本脚本，调用方只传纯参数，不在命令行里拼 shell 片段。
#          本脚本**不修改** tools/build_wsl.sh（归 L0 组员），只做本层的隔离构建。
#
#  用法:   wsl -d Ubuntu-26.04 -- bash /mnt/e/MiniMax/XMath/tools/build_linalg.sh [all|configure|build|test|parity]
#          环境变量:
#            REPO_DIR   仓库根（默认 /mnt/e/MiniMax/XMath）
#            BUILD_DIR  构建目录（默认 ${REPO_DIR}/build/w3a —— **隔离目录**）
#            JOBS       并行度（默认 nproc）
#
#  动作说明:
#            all       configure → build → test（默认；不含 parity）
#            parity    锚点 24/25 的跨构型比对：额外构建**外部后端选项打开**的
#                      构型（隔离目录 ${BUILD_DIR}-lapack），两边各跑一遍测试，
#                      用位级摘要记录文件做逐字节比对
#                      （未真正执行的比对 ⇒ 退出码非 0，绝不冒充通过）
#
#  纪律:   ① 构建目录必须与其他工作流的目录隔离（build/、build/wt1/、
#             build/w2a/、build/lead-verify/ 等均属他人）；
#          ② 退出码 2 = SKIPPED，绝不等于通过（01 篇 §9 第 11 条）。
# ==============================================================================
set -u
set -o pipefail

REPO_DIR="${REPO_DIR:-/mnt/e/MiniMax/XMath}"
BUILD_DIR="${BUILD_DIR:-${REPO_DIR}/build/w3a}"
BUILD_DIR_LAPACK="${BUILD_DIR_LAPACK:-${BUILD_DIR}-lapack}"
ACTION="${1:-all}"
JOBS="${JOBS:-$(nproc)}"

step_configure() {
    echo "--- configure (build=${BUILD_DIR}) ---"
    mkdir -p "${BUILD_DIR}"
    local log="${BUILD_DIR}/configure.log"
    if (cd "${REPO_DIR}" && cmake -S "${REPO_DIR}" -B "${BUILD_DIR}" -G Ninja \
            -DCMAKE_BUILD_TYPE=Dev -DXM_SANITIZE= -DXM_WERROR=ON \
            -DXM_BUILD_BENCH=OFF -DXM_WITH_GTEST=OFF >"${log}" 2>&1); then
        echo "configure: OK"
        return 0
    fi
    echo "*** configure 失败 —— 日志前 40 行："
    sed -n '1,40p' "${log}"
    return 1
}

step_build() {
    echo "--- build ---"
    local log="${BUILD_DIR}/build.log"
    cmake --build "${BUILD_DIR}" -j "${JOBS}" 2>&1 | tee "${log}"
    local rc="${PIPESTATUS[0]}"
    local warns
    warns="$(grep -c -i 'warning:' "${log}" 2>/dev/null || true)"
    echo "build: rc=${rc} warning 数=${warns:-0}"
    return "${rc}"
}

step_test() {
    echo "--- ctest ---"
    local rc=0
    ctest --test-dir "${BUILD_DIR}" --output-on-failure || rc=$?
    echo "--- 断言台账（直接运行可执行文件） ---"
    local exe=""
    if [ -x "${BUILD_DIR}/tests/xmath_tests" ]; then
        exe="${BUILD_DIR}/tests/xmath_tests"
    elif [ -x "${BUILD_DIR}/xmath_tests" ]; then
        exe="${BUILD_DIR}/xmath_tests"
    fi
    if [ -z "${exe}" ]; then
        echo "ERROR: 找不到 xmath_tests 可执行文件"
        return 1
    fi
    "${exe}" || rc=$?
    return "${rc}"
}

step_parity() {
    echo "--- parity（锚点 24/25：外部后端选项 OFF 构型 vs ON 构型） ---"
    step_configure || return 1
    step_build || return 1

    local log_on="${BUILD_DIR_LAPACK}/configure.log"
    mkdir -p "${BUILD_DIR_LAPACK}"
    if (cd "${REPO_DIR}" && cmake -S "${REPO_DIR}" -B "${BUILD_DIR_LAPACK}" -G Ninja \
            -DCMAKE_BUILD_TYPE=Dev -DXM_SANITIZE= -DXM_WERROR=ON \
            -DXM_BUILD_BENCH=OFF -DXM_WITH_GTEST=OFF -DXM_WITH_LAPACK=ON >"${log_on}" 2>&1); then
        echo "configure(ON): OK"
    else
        echo "*** configure(ON) 失败 —— 日志前 40 行："
        sed -n '1,40p' "${log_on}"
        return 1
    fi
    local rc=0
    cmake --build "${BUILD_DIR_LAPACK}" -j "${JOBS}" >"${BUILD_DIR_LAPACK}/build.log" 2>&1 || rc=$?
    echo "build(ON): rc=${rc}"
    if [ "${rc}" -ne 0 ]; then
        sed -n '1,40p' "${BUILD_DIR_LAPACK}/build.log"
        return 1
    fi

    echo "--- ctest（两种构型都要全绿） ---"
    ctest --test-dir "${BUILD_DIR}" --output-on-failure || return 1
    ctest --test-dir "${BUILD_DIR_LAPACK}" --output-on-failure || return 1

    local off_exe="${BUILD_DIR}/tests/xmath_tests"
    local on_exe="${BUILD_DIR_LAPACK}/tests/xmath_tests"
    if [ ! -x "${off_exe}" ] || [ ! -x "${on_exe}" ]; then
        echo "*** parity: 找不到可执行文件"
        return 1
    fi

    # OFF 构型：写出位级摘要记录（角色 = off）
    XM_LINALG_PARITY_ROLE=off XM_LINALG_PARITY_OUT="${BUILD_DIR}/parity_off.txt" \
        "${off_exe}" >"${BUILD_DIR}/parity_off.log" 2>&1 || return 1
    # ON 构型：读入 OFF 的记录做跨构型比对（角色 = on）
    XM_LINALG_PARITY_ROLE=on XM_LINALG_PARITY_OUT="${BUILD_DIR_LAPACK}/parity_on.txt" \
        XM_LINALG_PARITY_REF="${BUILD_DIR}/parity_off.txt" \
        "${on_exe}" >"${BUILD_DIR_LAPACK}/parity_on.log" 2>&1 || return 1

    # 比对必须**真的执行了**：没执行 ⇒ 不是通过
    if ! grep -q 'PARITY-CROSS-CONFIG: PASS' "${BUILD_DIR_LAPACK}/parity_on.log"; then
        echo "*** 跨构型比对未执行（ON 构型日志里没有 PARITY-CROSS-CONFIG: PASS）"
        sed -n '1,40p' "${BUILD_DIR_LAPACK}/parity_on.log"
        return 1
    fi
    echo "--- 摘要记录（OFF 构型） ---"
    cat "${BUILD_DIR}/parity_off.txt"
    echo "--- 摘要记录（ON 构型） ---"
    cat "${BUILD_DIR_LAPACK}/parity_on.txt"
    echo "--- 逐字节比对（diff 应为空；role 行是构型身份，**不参与**比对） ---"
    if diff <(grep -v '^role ' "${BUILD_DIR}/parity_off.txt") \
            <(grep -v '^role ' "${BUILD_DIR_LAPACK}/parity_on.txt"); then
        echo "parity: OFF 与 ON 构型的摘要记录逐字节相同（摘要、误差界、后端标识全等）"
    else
        echo "*** parity: 两种构型的摘要记录不同"
        return 1
    fi
    return 0
}

case "${ACTION}" in
    configure) step_configure ;;
    build)     step_build ;;
    test)      step_test ;;
    parity)    step_parity ;;
    all)
        step_configure || exit 1
        step_build || exit 1
        step_test || exit 1
        ;;
    *)
        echo "用法: $0 [all|configure|build|test|parity]" >&2
        exit 64
        ;;
esac
