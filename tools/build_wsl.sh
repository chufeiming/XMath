#!/usr/bin/env bash
# ==============================================================================
#  XMath — 工业级数学库内核引擎
#  文件:   build_wsl.sh
#  职责:   在 WSL 内完成 configure → build → ctest 三步，并如实汇报结果
#  依赖:   cmake / g++ / python3（WSL 内）；CMakePresets.json（唯一真值源）
#  导出:   无（脚本）
#  不变量: ① configure 成功 ⇒ BUILD_DIR 内必有 CMakeCache.txt；
#          ② 构建目录口径由 CMakePresets.json 的 binaryDir 决定，脚本不得另立口径；
#          ③ 核心七预设全绿是基线重生成的闸门（28 篇 D-37）
#  线程:   单线程（构建脚本）
# ------------------------------------------------------------------------------
#  说明:
#      **本脚本的目录口径一律取自 CMakePresets.json**（唯一真值源），不再在脚本里
#      硬编码「dev ⇒ build/」。理由（2026-10-22 负责人实测）：预设的 binaryDir 实际
#      是 build/dev，而脚本与 AGENTS.md 都写着 build/ ⇒ 走预设时 configure 报「OK」
#      却把产物放在别处 ⇒ 随后的 build 步骤报 "not a CMake build directory" ⇒
#      **仓库里写的构建命令跑不通**，且失败点与原因相隔三行。
#
#      **configure 之后强制校验 CMakeCache.txt 是否落在 BUILD_DIR**：
#      「命令返回 0」不等于「产物在预期位置」——这条断言把上面那类静默失配从
#      「三行之后的诡异报错」变成「当场报红的口径不一致」。
#
#      **并行隔离**：BUILD_DIR 可由调用方显式覆盖（组员并行时必须隔离），此时
#      走「直接 configure 到指定目录」而非 cmake --preset（预设的 binaryDir 是固定的，
#      覆盖它就会让 configure 与 build 再次分家）。
#
#      **并发度由调用方决定**（2026-10-25 负责人实测新增）：构建并发**不再**硬取核数。
#      为什么：脚本原先写死 `-j $(nproc)`，而本机是**多项目共用机** ⇒ 多路并行工作流
#      各自再按核数拉满 ⇒ 实测 7 路 × 16 = **112 个编译进程**、load average 冲到
#      **71.65**（16 核超卖 4.5 倍）⇒ 后果是构建假超时、门禁假红，而**根因不在被测代码**
#      （同类事故已在 A-037 以「磁盘镜像填满 /tmp ⇒ 编译报 No space left」的形态出现过一次，
#      同一病根：**共享资源上的隐式并发度**）⇒ 并发度改为 `XM_BUILD_JOBS` 环境变量，
#      默认仍是核数（单机单任务的行为不变），但**多路并行时必须显式调小**。
# ==============================================================================
#  用法:   wsl -d <发行版> -- bash /mnt/e/MiniMax/XMath/tools/build_wsl.sh [all|configure|build|test]
#          环境变量:
#            REPO_DIR       仓库根（默认 = **脚本自身所在的仓库根**，由脚本位置推导；
#                           显式设置可覆盖，但**不要**再依赖硬编码的主树路径）
#            PRESET         构型名（默认 dev；dev/asan/ubsan/tsan/debug/release/nobackend/fuzz/gtest）
#            BUILD_DIR      构建目录（默认 = 预设的 binaryDir；并行时显式指定）
#            XM_BUILD_BENCH 是否构建 bench（默认 OFF）
#            XM_WITH_GTEST  是否集成 GoogleTest（默认 OFF：FetchContent 需要网络）
#            XM_BUILD_JOBS  构建并发度（默认 = nproc；**多路并行时必须显式调小**，
#                           否则每路都按核数拉满 ⇒ 多项目共用机严重超卖）
#            XM_EXTRA_CXX_FLAGS / XM_EXTRA_LINK_FLAGS  额外编译/链接旗串（可空）
# ==============================================================================
set -u
set -o pipefail

# ★ **树的口径 = 脚本自身所在的仓库根**（由脚本位置推导，2026-10-23 修）。
#   旧写法把默认值硬编码成主树路径 `/mnt/e/MiniMax/XMath` ⇒ **任何**调用本脚本的
#   脚本，只要忘了覆盖 REPO_DIR，就会在**主树**上构建 ⇒ 它以为自己在验干净树，
#   实际验的是主树（含并行组员的在途产物）⇒ 读数"看起来正常"但对象错了。
#   ⇒ 台账 A-089（verify_commit.sh 栽过这个坑）与 A-099（基线闸门脚本再栽一次）
#     **是同一个病根的两次发作**：根因不是"某一支脚本忘了 export"，
#     而是"默认值本身就是个硬编码的主树路径" ⇒ 治本办法是**让默认值不可能指错**。
#   ⇒ 从脚本位置推导：`$REPO/tools/build_wsl.sh` ⇒ REPO_DIR = `$REPO`。
#   ⇒ 显式设置 REPO_DIR 仍然优先（并行隔离与特殊场景需要）。
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" 2>/dev/null && pwd)"
if [ -z "${SCRIPT_DIR}" ]; then
    echo "*** 无法定位脚本自身目录（dirname '${BASH_SOURCE[0]}' 失败）" >&2
    echo "    请显式设置 REPO_DIR 后重试" >&2
    exit 3
fi
REPO_DIR="${REPO_DIR:-$(dirname "${SCRIPT_DIR}")}"
if [ ! -f "${REPO_DIR}/CMakePresets.json" ]; then
    echo "*** REPO_DIR=${REPO_DIR} 下没有 CMakePresets.json ⇒ 树的口径不对" >&2
    echo "    请显式设置 REPO_DIR" >&2
    exit 3
fi
# ★ **TMPDIR 落大盘**（A-037）：本机 /tmp 是被多个项目共用的 16G tmpfs ⇒ 一次实测被
#   另一项目的 14G 磁盘镜像填满 ⇒ 编译器报 "No space left on device" ⇒ 构建/门禁
#   **假红**（与被测代码无关）⇒ 本脚本一律把 TMPDIR 指向仓库内的大盘目录。
#   **不得**清理不属于本项目的 /tmp 目录 —— 那是别人的在途工作。
export TMPDIR="${REPO_DIR}/build/wave/tmp"
mkdir -p "${TMPDIR}"
PRESET="${PRESET:-dev}"
ACTION="${1:-all}"
XM_BUILD_BENCH="${XM_BUILD_BENCH:-OFF}"
XM_WITH_GTEST="${XM_WITH_GTEST:-OFF}"
XM_EXTRA_CXX_FLAGS="${XM_EXTRA_CXX_FLAGS:-}"
XM_EXTRA_LINK_FLAGS="${XM_EXTRA_LINK_FLAGS:-}"
# ★ 构建并发可配（2026-10-25 负责人实测新增）。
#   旧写法硬编码 `-j $(nproc)` ⇒ 在**多项目共用的机器**上，多路并行工作流会各自拉起
#   `nproc` 个编译进程（实测 7 路 × 16 = 112 个编译进程 ⇒ load average 冲到 71.65，
#   16 核严重超卖）⇒ 构建假超时、门禁假红，根因却不在被测代码。
#   ⇒ 并发度必须**由调用方按「本机实际可用资源」决定**，而不是脚本替所有人按核数拉满。
XM_BUILD_JOBS="${XM_BUILD_JOBS:-$(nproc)}"

# BUILD_DIR 是否由调用方显式指定（并行隔离用）
BUILD_DIR_EXPLICIT=0
if [ -n "${BUILD_DIR:-}" ]; then
    BUILD_DIR_EXPLICIT=1
fi

# ── 预设解析（唯一真值源 = CMakePresets.json）────────────────────────────────
# 输出格式：BINARY_DIR=<dir> 与若干 ARG=-D<k>=<v>
resolve_preset() {
    python3 - "${REPO_DIR}" "${PRESET}" <<'PY'
import json
import os
import sys

repo = sys.argv[1]
name = sys.argv[2]
path = os.path.join(repo, "CMakePresets.json")
with open(path, encoding="utf-8") as fh:
    doc = json.load(fh)

presets = {p["name"]: p for p in doc.get("configurePresets", [])}


def chain(n, seen=None):
    """沿 inherits 链展开（父在前、子在后）。"""
    seen = set() if seen is None else seen
    if not n or n in seen or n not in presets:
        return []
    seen.add(n)
    node = presets[n]
    out = chain(node.get("inherits"), seen)
    return out + [node]


if name not in presets:
    sys.stderr.write("未知预设: %s\n" % name)
    sys.exit(3)

merged = {}
binary = None
for node in chain(name):
    if "binaryDir" in node:
        binary = node["binaryDir"]
    merged.update(node.get("cacheVariables", {}))

if binary is None:
    binary = "${sourceDir}/build/" + name
binary = binary.replace("${sourceDir}", repo)


def as_text(v):
    if isinstance(v, bool):
        return "ON" if v else "OFF"
    return str(v)


print("BINARY_DIR=" + binary)
for key, val in merged.items():
    print("ARG=-D%s=%s" % (key, as_text(val)))
PY
}

PRESET_INFO="$(resolve_preset 2>/dev/null)" || {
    echo "*** 无法解析预设 ${PRESET}（CMakePresets.json 缺失或格式错）"
    exit 3
}
PRESET_BINARY_DIR="$(printf '%s\n' "${PRESET_INFO}" | sed -n 's/^BINARY_DIR=//p')"
PRESET_ARGS=()
while IFS= read -r _line; do
    [ -n "${_line}" ] && PRESET_ARGS+=("${_line#ARG=}")
done < <(printf '%s\n' "${PRESET_INFO}" | sed -n 's/^ARG=//p')

if [ "${BUILD_DIR_EXPLICIT}" -eq 1 ]; then
    : # 保持调用方给的目录
else
    BUILD_DIR="${PRESET_BINARY_DIR}"
fi

# ── 步骤 ─────────────────────────────────────────────────────────────────────
step_configure() {
    echo "--- configure (preset=${PRESET} build=${BUILD_DIR}) ---"
    mkdir -p "${BUILD_DIR}"
    local log="${BUILD_DIR}/configure.log"

    # 消毒器旗串走 XM_EXTRA_CXX_FLAGS（旗串含空格 ⇒ 必须作为单个参数传给 cmake）：
    # 上游 XM_SAN_FLAGS 是空格分隔的单串，展开后被当成一个旗 ⇒ 编译器报
    # "unrecognized argument to '-fsanitize=' option"。故此处置 XM_SANITIZE 为空
    # （不让坏旗串下发），改由 CMAKE_CXX_FLAGS / CMAKE_EXE_LINKER_FLAGS 直发。
    local extra_args=()
    if [ -n "${XM_EXTRA_CXX_FLAGS}" ]; then
        extra_args+=("-DXM_SANITIZE=")
        extra_args+=("-DCMAKE_CXX_FLAGS=${XM_EXTRA_CXX_FLAGS}")
    fi
    if [ -n "${XM_EXTRA_LINK_FLAGS}" ]; then
        extra_args+=("-DCMAKE_EXE_LINKER_FLAGS=${XM_EXTRA_LINK_FLAGS}")
    fi

    local rc=0
    if [ "${BUILD_DIR_EXPLICIT}" -eq 1 ]; then
        # 并行隔离：直接 configure 到指定目录（预设的 binaryDir 是固定的，
        # 走 --preset 会把产物放到别处 ⇒ configure 与 build 分家）
        (cd "${REPO_DIR}" && cmake -S "${REPO_DIR}" -B "${BUILD_DIR}" \
            "${PRESET_ARGS[@]}" "${extra_args[@]}" \
            "-DXM_BUILD_BENCH=${XM_BUILD_BENCH}" "-DXM_WITH_GTEST=${XM_WITH_GTEST}" \
            >"${log}" 2>&1) || rc=$?
        echo "configure: 直接 configure 到 ${BUILD_DIR}（rc=${rc}）"
    else
        (cd "${REPO_DIR}" && cmake --preset "${PRESET}" >"${log}" 2>&1) || rc=$?
        echo "configure: 走 cmake --preset ${PRESET}（rc=${rc}）"
        if [ "${rc}" -ne 0 ]; then
            echo "*** 预设 configure 失败 —— 回退：等价缓存变量的直接 configure ---"
            sed -n '1,12p' "${log}"
            rc=0
            (cd "${REPO_DIR}" && cmake -S "${REPO_DIR}" -B "${BUILD_DIR}" \
                "${PRESET_ARGS[@]}" "${extra_args[@]}" \
                "-DXM_BUILD_BENCH=${XM_BUILD_BENCH}" "-DXM_WITH_GTEST=${XM_WITH_GTEST}" \
                >"${log}.fallback" 2>&1) || rc=$?
            echo "configure: 回退路径 rc=${rc}"
        fi
    fi
    if [ "${rc}" -ne 0 ]; then
        echo "*** configure 失败 —— 日志前 40 行："
        sed -n '1,40p' "${log}"
        return 1
    fi

    # ★ 口径校验：configure 成功 ≠ 产物在预期位置。
    #   这一条断言直接对应 2026-10-22 实测到的失配（configure 报 OK、产物在
    #   build/dev、build 却指向 build/ ⇒ "not a CMake build directory"）。
    if [ ! -f "${BUILD_DIR}/CMakeCache.txt" ]; then
        echo "*** configure 报成功，但 ${BUILD_DIR}/CMakeCache.txt 不存在 ⇒ 目录口径不一致"
        echo "    预设声明的 binaryDir = ${PRESET_BINARY_DIR}"
        echo "    本次实际构建目录     = ${BUILD_DIR}"
        echo "    产物实际落在（若已存在）："
        find "${REPO_DIR}/build" -maxdepth 2 -name CMakeCache.txt -newer "${log}" 2>/dev/null | head -5
        return 1
    fi
    echo "configure: OK（CMakeCache.txt 已落在 ${BUILD_DIR}）"
    report_effective_config
    return 0
}

# 有效构型报告（28 篇 D-37 ③：不报构型就等于在报一个不知道构型的读数）
report_effective_config() {
    local cache="${BUILD_DIR}/CMakeCache.txt"
    [ -f "${cache}" ] || return 0
    echo "--- 有效构型 ---"
    for key in CMAKE_CXX_COMPILER CMAKE_BUILD_TYPE XM_SANITIZE XM_WERROR XM_WITH_GMP \
               XM_WITH_MPFR XM_WITH_FLINT XM_WITH_LAPACK XM_WITH_MKL XM_BUILD_BENCH XM_WITH_GTEST; do
        local val
        val="$(sed -n "s/^${key}:[A-Z]*=//p" "${cache}" | head -1)"
        [ -n "${val}" ] && echo "    ${key}=${val}"
    done
}

step_build() {
    echo "--- build (-j ${XM_BUILD_JOBS}) ---"
    local log="${BUILD_DIR}/build.log"
    cmake --build "${BUILD_DIR}" -j "${XM_BUILD_JOBS}" 2>&1 | tee "${log}"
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
    for cand in "${BUILD_DIR}/xmath_tests" "${BUILD_DIR}/tests/xmath_tests"; do
        if [ -x "${cand}" ]; then
            exe="${cand}"
            break
        fi
    done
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
