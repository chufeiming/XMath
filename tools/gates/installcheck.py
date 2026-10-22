#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/installcheck.py
模块:   门禁 G10（安装导出与下游可消费性）
职责:   把本仓装到临时前缀，再让一个独立下游工程 find_package 消费它，三步全过才算绿
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **这道门禁判的是"装出来的东西下游真的能用"，不是"安装规则写没写"**（02 篇 M4-④）。
   仓库根 CMakeLists.txt 的 install/export 段落从 2026-10-20 起就存在，但**从未被
   验证过**：没有人真装过，也没有任何下游工程真 find_package 过。这类"有实现 ≠ 有
   证据"的空洞在本仓已经吃过多次亏，故本门禁把它变成机器判据。

   **判据是一条完整的链路，五步缺一不可**：
     ① configure 本仓 → ② 构建本仓 → ③ 安装到临时前缀 →
     ④ 下游工程 configure（find_package(XMath CONFIG REQUIRED)）→
     ⑤ 下游工程 build → ⑥ 下游工程 run。
   只查"安装目录里有头文件、有 .a、有 XMathConfig.cmake"是**不够的**：头与库可能
   来自不同构建、导入目标名可能对不上、库可能压根没链接上（链接期 undefined
   reference）、包配置可能压根没被模板正确展开。故本门禁**真的装、真的让下游编、
   真的跑下游的可执行文件**。

   **静态复核 + 端到端实跑，两层都要**（01 篇 §9 第 5 条：阴性结论也要报出来）：
     · 静态层：安装清单的关键文件齐全性、**源树公共头集合 vs 安装树公共头集合
       逐个比对**（少装一个公共头即红）、包配置是否被模板重复展开、导出目标名
       是否存在、版本文件与包配置是否一致；
     · 动态层：下游三步的真实退出码与真实输出。

   **为什么不用"本仓 build/dev 目录"**：并行组员正在同一棵树上开发，re-configure
   别人的构建目录会打断他们的构建。故本门禁**独占** build/installcheck/ 作为构建
   目录（构建产物收敛在 build/ 下，符合 01 篇 §1.1）。

   **退出码沿用全仓统一语义**（tools/README.md §2）：0 通过 / 1 判红 /
   2 SKIPPED（跑不了，**绝不等于通过**）/ 3 参数或配置错。
依赖:   Python 3.8+（仅标准库 argparse/os/re/shutil/subprocess/sys/tempfile/typing）
        + 同仓 tools/xmfs.py（抗 TOCTOU 读点基元，只用标准库）
导出:   CLI：installcheck.py --root <目录> [--build-dir <目录>] [--prefix <目录>]
                     [--jobs N] [--keep] [--selftest]
不变量: 1) 退出码 0=通过 / 1=判红 / 2=未跑(SKIPPED) / 3=参数错；
        2) 判红时必须指出**缺什么**（缺哪个文件、缺哪个头、哪个目标名对不上）；
        3) 未装 cmake / 无编译器 ⇒ 退出码 2，不得伪装成通过；
        4) 源树公共头一个不少：少装一个即红（"装上了"不等于"装全了"）；
        5) 下游工程在**临时目录**里独立 configure，**不得**写进仓库；
        6) 判据自测跑的是**主流程用的同一批判定函数**，不复制第二份实现；
        7) 自测夹具现场生成于系统临时目录，跑完清理，仓库内零残留。
线程:   单线程（离线工具；内含 cmake 子进程）
变更:
   2026-10-23  rev1  初版（G10 落地）：装到临时前缀 -> 下游 find_package ->
                       configure/build/run 全链路；静态复核（关键文件 / 公共头集合 /
                       包配置展开 / 导出目标 / 版本一致）+ 正反例自测。
==============================================================================*/
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from typing import List, NamedTuple, Optional, Sequence, Tuple

# dont_write_bytecode：门禁跑完不该在仓里落下 __pycache__（构建产物不入源码树）。
sys.dont_write_bytecode = True

# 共享的文件访问基元（读点缓存 + 消失文件台账）：只用标准库，是依赖图的叶子。
_HERE = os.path.dirname(os.path.abspath(__file__))
_TOOLS = os.path.dirname(_HERE)
if _TOOLS not in sys.path:
    sys.path.insert(0, _TOOLS)
import xmfs  # noqa: E402  (路径已就位)

# ── 退出码（与 tools/README.md §2 的统一语义一致）────────────────────────────
EXIT_PASS = 0
EXIT_FAIL = 1
EXIT_SKIP = 2
EXIT_USAGE = 3

# ── 判据常量 ──────────────────────────────────────────────────────────────────
# 下游必须链接的导入目标名：install(EXPORT ... NAMESPACE XMath::) 的产物。
# 目标名是**对外契约**：名字对不上，下游 configure 期即 "Target not found"。
EXPECT_TARGET = "XMath::xmath_core"
# 下游样例工程用到的公共头（相对 include/）：它必须被安装，否则下游编不过。
EXPECT_HEADER = "XMath/Core/Version.h"
# 伞头：公共 API 的总入口，必须被安装。
EXPECT_UMBRELLA = "XMath/XMath.h"
# 包配置文件名（find_package(XMath CONFIG) 的查找对象）。
CONFIG_NAME = "XMathConfig.cmake"
CONFIG_VERSION_NAME = "XMathConfigVersion.cmake"
TARGETS_NAME = "XMathTargets.cmake"
# 包配置里必须**恰好**出现一次的模板展开标记。
# configure_package_config_file 会把模板里**每一处** @PACKAGE_INIT@ 展开成整块宏
# 定义；若占位符被误写进注释，装出来的包配置里就会出现两块 ⇒ 宏被重定义、
# 头注释被撑破。这条判据就是为了抓住它。
EXPAND_BANNER = "Expanded from @PACKAGE_INIT@"
# PACKAGE_INIT 定义的两个宏（CMake 文档化的公开接口）：各须恰好出现一次。
PACKAGE_INIT_MACROS = ("macro(set_and_check", "macro(check_required_components")

# 下游可执行文件的期望输出标记：run 步据此判定"跑出来的确实是本工程"。
RUN_MARKER = "XMathInstallConsumer: OK"

# 源树版本号的解析（顶层 CMakeLists.txt 的 project(XMath VERSION x.y.z)）。
RE_PROJECT_VERSION = re.compile(r"project\s*\(\s*XMath\s+VERSION\s+([0-9]+(?:\.[0-9]+)*)")
# 包配置 / 版本文件里的版本号。
RE_SET_VERSION = re.compile(r"set\s*\(\s*(?:XMath_VERSION|PACKAGE_VERSION)\s+\"([^\"]+)\"")


class Problem(NamedTuple):
    """一条判红（或告警）记录。"""

    rule: str       # 规则号
    detail: str     # 人可读的说明（必须指出缺什么）
    fatal: bool     # True = 判红；False = 仅报告


class StepResult(NamedTuple):
    """一步命令的结果。"""

    name: str
    argv: List[str]
    rc: int
    output: str


# ── 工具函数 ────────────────────────────────────────────────────────────────

def decode(raw: bytes) -> str:
    """子进程输出的解码：UTF-8 优先，失败按替换兜底（门禁不因编码崩掉）。"""
    for enc in ("utf-8", "gbk", "latin-1"):
        try:
            return raw.decode(enc)
        except UnicodeDecodeError:
            continue
    return raw.decode("utf-8", errors="replace")


def run_cmd(argv: Sequence[str], cwd: Optional[str] = None) -> StepResult:
    """跑一条命令，合并 stdout/stderr 收回来。

    返回的 rc 就是判定依据：**不做事后替换、不做 A||B 回退**（01 篇 §9）。
    """
    cmd = list(argv)
    try:
        proc = subprocess.Popen(cmd, cwd=cwd, stdin=subprocess.DEVNULL,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    except OSError as exc:
        return StepResult(cmd[0] if cmd else "?", cmd, 127, "无法启动进程: %s" % exc)
    chunks: List[bytes] = []
    while True:
        raw = proc.stdout.readline()
        if not raw:
            break
        chunks.append(raw)
    proc.stdout.close()
    rc = proc.wait()
    return StepResult(os.path.basename(cmd[0]) if cmd else "?", cmd, rc,
                      decode(b"".join(chunks)))


def tail(text: str, n: int = 12) -> List[str]:
    """取输出尾部 n 行（用于失败诊断）。"""
    lines = [l for l in text.split("\n")]
    while lines and not lines[-1].strip():
        lines.pop()
    return lines[-n:]


def rel_of(root: str, path: str) -> str:
    """相对仓库根的路径（正斜杠）。"""
    return os.path.relpath(path, root).replace("\\", "/")


def list_files(base: str) -> List[str]:
    """列出目录下的全部文件（相对 base，正斜杠，排序）。"""
    out: List[str] = []
    if not os.path.isdir(base):
        return out
    for dirpath, dirs, files in os.walk(base):
        dirs.sort()
        for name in sorted(files):
            full = os.path.join(dirpath, name)
            out.append(os.path.relpath(full, base).replace("\\", "/"))
    out.sort()
    return out


def read_text(path: str) -> str:
    """严格读（UTF-8，坏字节替换）。抗 TOCTOU 的读点走 tools/xmfs.py。"""
    return xmfs.read_text(path)


def new_cache() -> xmfs.XmSourceCache:
    """本门禁的读点缓存（读点经 tools/xmfs.py 的统一安全入口）。"""
    return xmfs.XmSourceCache(tool="installcheck", reader=lambda path: read_text(path))


# ── 静态判据（主流程与自测共用同一批实现）───────────────────────────────────

def source_headers(root: str) -> List[str]:
    """源树的公共头集合（相对 include/，正斜杠，排序）。

    这是"该装什么"的**分母**：安装树必须与它逐个对齐，少一个即红。
    """
    base = os.path.join(root, "include")
    out: List[str] = []
    for dirpath, dirs, files in os.walk(base):
        dirs.sort()
        for name in sorted(files):
            if not name.endswith((".h", ".hpp", ".hh")):
                continue
            full = os.path.join(dirpath, name)
            out.append(os.path.relpath(full, base).replace("\\", "/"))
    out.sort()
    return out


def find_package_dir(prefix: str) -> Optional[str]:
    """在安装前缀里定位包配置目录（含 XMathConfig.cmake 的那一层）。

    不写死 lib/cmake/XMath：GNUInstallDirs 在不同平台/工具链下可能给出 lib64、
    lib/x64 等，且目录布局是可以改的。**按内容找**才稳。
    """
    for dirpath, dirs, files in os.walk(prefix):
        dirs.sort()
        if CONFIG_NAME in files:
            return dirpath
    return None


def check_install_tree(prefix: str, expect_headers: Sequence[str],
                       repo_version: str) -> List[Problem]:
    """静态复核安装树：关键文件、公共头集合、包配置、导出目标、版本一致性。

    返回的问题清单里 fatal=True 的即判红项。
    """
    problems: List[Problem] = []

    # ── ① 前缀里到底装了什么 ────────────────────────────────────────────────
    installed = list_files(prefix)
    if not installed:
        problems.append(Problem("IC-FILES", "安装前缀为空：没有任何文件被安装", True))
        return problems

    pkg_dir = find_package_dir(prefix)
    if pkg_dir is None:
        problems.append(Problem(
            "IC-PKG", "安装前缀里找不到 %s（find_package(XMath CONFIG) 将失败）"
            % CONFIG_NAME, True))
        return problems

    inc_dir = os.path.join(prefix, "include")
    installed_headers = set(list_files(inc_dir))

    # ── ② 关键文件齐全性 ────────────────────────────────────────────────────
    for rel in (EXPECT_UMBRELLA, EXPECT_HEADER):
        if rel not in installed_headers:
            problems.append(Problem(
                "IC-HEADER", "公共头未安装: include/%s（下游编译它会报头文件缺失）"
                % rel, True))

    libs = [f for f in installed
            if "xmath_core" in os.path.basename(f).lower()
            and not f.endswith((".cmake", ".txt"))]
    if not libs:
        problems.append(Problem(
            "IC-LIB", "安装前缀里找不到 xmath_core 库文件（下游链接会失败）", True))

    for name in (CONFIG_VERSION_NAME, TARGETS_NAME):
        if not os.path.isfile(os.path.join(pkg_dir, name)):
            problems.append(Problem(
                "IC-PKG", "包目录里缺少 %s（find_package 的配置链不完整）" % name, True))

    # ── ③ 源树公共头 vs 安装树公共头：少装一个即红 ─────────────────────────
    missing = [h for h in expect_headers if h not in installed_headers]
    if missing:
        shown = "、".join(missing[:8])
        more = " 等 %d 个" % len(missing) if len(missing) > 8 else ""
        problems.append(Problem(
            "IC-HEADER", "源树有 %d 个公共头未安装: %s%s"
            % (len(missing), shown, more), True))
    extra = sorted(installed_headers - set(expect_headers))
    if extra:
        problems.append(Problem(
            "IC-HEADER", "安装树多出 %d 个源树没有的头（仅报告，不判红）: %s"
            % (len(extra), "、".join(extra[:8])), False))

    # ── ④ 包配置是否被模板正确展开 ─────────────────────────────────────────
    cfg_path = os.path.join(pkg_dir, CONFIG_NAME)
    cfg = ""
    try:
        cfg = read_text(cfg_path)
    except OSError as exc:
        problems.append(Problem("IC-PKG", "读不到 %s: %s" % (CONFIG_NAME, exc), True))

    if cfg:
        # 只在**重复展开**（>1 次）时判红：若某天 CMake 改了这段横幅的措辞，
        # 计数会变成 0 而不是 >1 ⇒ 不会假红；真缺占位符的情形由下面的宏计数兜住。
        n_expand = cfg.count(EXPAND_BANNER)
        if n_expand > 1:
            problems.append(Problem(
                "IC-PKG", "%s 里模板展开标记出现 %d 次（重复展开）——"
                "模板占位符被写进了注释，装出来的包配置里宏被重复定义"
                % (CONFIG_NAME, n_expand), True))
        for macro in PACKAGE_INIT_MACROS:
            n_macro = cfg.count(macro)
            if n_macro != 1:
                problems.append(Problem(
                    "IC-PKG", "%s 里 %s 定义 %d 次（应为 1 次）"
                    % (CONFIG_NAME, macro, n_macro), True))
        if "XMath_VERSION" not in cfg:
            problems.append(Problem(
                "IC-PKG", "%s 未设置 XMath_VERSION（下游无法做版本对账）"
                % CONFIG_NAME, True))

    # ── ⑤ 导出目标名 ────────────────────────────────────────────────────────
    targets_hit = False
    for name in sorted(os.listdir(pkg_dir)):
        if not name.endswith(".cmake"):
            continue
        try:
            text = read_text(os.path.join(pkg_dir, name))
        except OSError:
            continue
        if ("add_library(%s " % EXPECT_TARGET) in text:
            targets_hit = True
            break
    if not targets_hit:
        problems.append(Problem(
            "IC-TARGET", "导出的目标里找不到 %s（目标名对不上，下游链接不了）"
            % EXPECT_TARGET, True))

    # ── ⑥ 版本一致性：包配置 / 版本文件 / 本仓版本三者必须一致 ──────────────
    cfg_ver = ""
    m = RE_SET_VERSION.search(cfg)
    if m:
        cfg_ver = m.group(1)
    ver_ver = ""
    vpath = os.path.join(pkg_dir, CONFIG_VERSION_NAME)
    if os.path.isfile(vpath):
        try:
            vm = RE_SET_VERSION.search(read_text(vpath))
            if vm:
                ver_ver = vm.group(1)
        except OSError:
            pass
    if cfg_ver and ver_ver and cfg_ver != ver_ver:
        problems.append(Problem(
            "IC-VERSION", "版本不一致: %s 写 %s、%s 写 %s"
            % (CONFIG_NAME, cfg_ver, CONFIG_VERSION_NAME, ver_ver), True))
    if repo_version and cfg_ver and cfg_ver != repo_version:
        problems.append(Problem(
            "IC-VERSION", "安装出来的版本 %s 与本仓 project() 版本 %s 不一致"
            % (cfg_ver, repo_version), True))

    return problems


def check_consumer_stage(stage: str, rc: int, output: str) -> List[Problem]:
    """下游工程某一步的判定：退出码 + 输出特征。

    **退出码是第一判据**；输出特征是第二判据（用来在退出码为 0 时也能抓住
    "配好了但其实没真正找到包"这类软失效）。
    """
    problems: List[Problem] = []
    if rc != 0:
        problems.append(Problem(
            "IC-CONSUMER", "下游工程 %s 步失败（退出码 %d）" % (stage, rc), True))
        return problems

    if stage == "configure":
        for needle, why in (
                ("Could not find a package configuration file",
                 "找不到 XMath 包配置文件"),
                ("not found (missing XMath::", "导入目标名对不上"),
                ("No CMAKE_CXX_COMPILER", "没有 C++ 编译器")):
            if needle in output:
                problems.append(Problem("IC-CONSUMER",
                                        "下游 configure 输出含「%s」" % why, True))
    elif stage == "build":
        for needle, why in (
                ("undefined reference", "链接期有未定义符号（库没真正链上）"),
                ("No such file or directory", "缺文件（头或库没装全）")):
            if needle in output:
                problems.append(Problem("IC-CONSUMER",
                                        "下游 build 输出含「%s」" % why, True))
    elif stage == "run":
        if RUN_MARKER not in output:
            problems.append(Problem(
                "IC-CONSUMER", "下游可执行文件输出里没有期望标记「%s」（实际输出：%s）"
                % (RUN_MARKER, " / ".join(tail(output, 3)) or "(空)"), True))
    return problems


# ── 流程各步 ────────────────────────────────────────────────────────────────

def repo_project_version(root: str) -> str:
    """读顶层 CMakeLists.txt 的 project(XMath VERSION ...)（读不到就返回空串）。"""
    path = os.path.join(root, "CMakeLists.txt")
    try:
        m = RE_PROJECT_VERSION.search(read_text(path))
    except OSError:
        return ""
    return m.group(1) if m else ""


def cache_build_type(build_dir: str) -> str:
    """从 CMakeCache.txt 读 CMAKE_BUILD_TYPE（供 cmake --install --config 用）。"""
    path = os.path.join(build_dir, "CMakeCache.txt")
    try:
        for line in read_text(path).split("\n"):
            if line.startswith("CMAKE_BUILD_TYPE:"):
                return line.split("=", 1)[1].strip()
    except OSError:
        pass
    return ""


def copy_sample_project(src_dir: str, dst_dir: str) -> List[str]:
    """把下游消费样例工程复制到临时目录（副本即"生成的下游消费工程"）。

    **复制而不是就地 configure**：样例工程在仓库里是资产，在临时目录里才是
    "一个独立的下游工程"；就地 configure 会在仓库里留下构建产物。
    """
    os.makedirs(dst_dir, exist_ok=True)
    copied: List[str] = []
    for name in sorted(os.listdir(src_dir)):
        src = os.path.join(src_dir, name)
        if not os.path.isfile(src):
            continue
        shutil.copy2(src, os.path.join(dst_dir, name))
        copied.append(name)
    return copied


def find_consumer_exe(build_dir: str) -> Optional[str]:
    """在下游构建目录里找可执行文件（兼容 .exe 后缀）。"""
    for dirpath, dirs, files in os.walk(build_dir):
        dirs.sort()
        for name in sorted(files):
            stem = os.path.splitext(name)[0]
            if stem == "xmath_install_consumer" and os.path.isfile(
                    os.path.join(dirpath, name)):
                return os.path.join(dirpath, name)
    return None


def report_step(step: StepResult, index: int, total: int, label: str) -> None:
    """打印一步的结果（成功给摘要，失败给尾部输出）。

    标签是**这一步在做什么**（不是可执行文件名）：门禁的读数要能自证
    "跑的是哪一步"，只印 "cmake" 是不够的。
    """
    print("[%d/%d] %s  rc=%d" % (index, total, label, step.rc))
    print("  cmd: %s" % " ".join(step.argv))
    if step.rc != 0:
        for line in tail(step.output, 15):
            print("  | %s" % line)


# ── 主流程 ──────────────────────────────────────────────────────────────────

def run_gate(root: str, build_dir: str, prefix: str, jobs: int,
             keep: bool, tmp_root: str) -> int:
    """跑完整链路，返回退出码。"""
    cmake = shutil.which("cmake")
    if cmake is None:
        print("installcheck SKIPPED: 未找到 cmake 可执行文件")
        print("            未跑不等于通过：本门禁当前什么都没检查")
        return EXIT_SKIP

    total = 6
    print("installcheck: 仓库根 %s" % root)
    print("installcheck: 构建目录 %s" % build_dir)
    print("installcheck: 安装前缀 %s" % prefix)

    # ── ① configure 本仓 ────────────────────────────────────────────────────
    owned = not os.path.exists(os.path.join(build_dir, "CMakeCache.txt"))
    cfg_argv = [cmake, "-S", root, "-B", build_dir]
    if owned:
        # 自有构建目录：关掉测试与基准（门禁只关心库能不能被装出去），省时。
        cfg_argv += ["-DCMAKE_BUILD_TYPE=Dev",
                     "-DXM_BUILD_TESTS=OFF",
                     "-DXM_BUILD_BENCH=OFF",
                     "-DXM_WITH_GTEST=OFF"]
    step_cfg = run_cmd(cfg_argv)
    report_step(step_cfg, 1, total, "configure 本仓")
    if step_cfg.rc != 0:
        if "CMAKE_CXX_COMPILER" in step_cfg.output and "not found" in step_cfg.output:
            print("installcheck SKIPPED: 本机没有可用的 C++ 编译器")
            print("            未跑不等于通过：本门禁当前什么都没检查")
            return EXIT_SKIP
        print("installcheck FAILED: configure 本仓失败")
        return EXIT_FAIL
    if not os.path.isfile(os.path.join(build_dir, "CMakeCache.txt")):
        print("installcheck FAILED: configure 报成功但 %s 下没有 CMakeCache.txt"
              % build_dir)
        return EXIT_FAIL

    # ── ② 构建本仓 ─────────────────────────────────────────────────────────
    step_build = run_cmd([cmake, "--build", build_dir, "-j", str(jobs)])
    report_step(step_build, 2, total, "构建本仓")
    if step_build.rc != 0:
        print("installcheck FAILED: 构建本仓失败")
        return EXIT_FAIL

    # ── ③ 安装到临时前缀 ───────────────────────────────────────────────────
    os.makedirs(prefix, exist_ok=True)
    inst_argv = [cmake, "--install", build_dir, "--prefix", prefix]
    cfg_type = cache_build_type(build_dir)
    if cfg_type:
        inst_argv += ["--config", cfg_type]
    step_inst = run_cmd(inst_argv)
    report_step(step_inst, 3, total, "安装到临时前缀")
    if step_inst.rc != 0:
        print("installcheck FAILED: 安装失败")
        return EXIT_FAIL

    installed = list_files(prefix)
    print("  安装文件清单条数: %d" % len(installed))
    pkg_dir = find_package_dir(prefix)
    if pkg_dir is not None:
        rel_pkg = rel_of(prefix, pkg_dir)
        print("  包配置目录: %s" % rel_pkg)
        for name in sorted(os.listdir(pkg_dir)):
            print("    %s" % name)
    n_lib = len([f for f in installed
                 if "xmath_core" in os.path.basename(f).lower()
                 and not f.endswith((".cmake", ".txt"))])
    print("  xmath_core 库文件: %d 个" % n_lib)

    # ── ④ 静态复核 ─────────────────────────────────────────────────────────
    expect_headers = source_headers(root)
    repo_ver = repo_project_version(root)
    problems = check_install_tree(prefix, expect_headers, repo_ver)
    fatal = [p for p in problems if p.fatal]
    for p in problems:
        print("  %s %s: %s" % ("ERROR" if p.fatal else "INFO ", p.rule, p.detail))
    if fatal:
        print("installcheck FAILED: 安装树静态复核红 %d 项" % len(fatal))
        return EXIT_FAIL
    print("  静态复核: 公共头 %d 个全部安装，关键文件齐全" % len(expect_headers))

    # ── ⑤ 下游消费工程：configure / build / run ────────────────────────────
    sample_dir = os.path.join(root, "tests", "Install")
    if not os.path.isdir(sample_dir):
        print("installcheck FAILED: 找不到下游消费样例工程 %s" % sample_dir)
        return EXIT_FAIL
    consumer_src = os.path.join(tmp_root, "consumer")
    consumer_build = os.path.join(tmp_root, "consumer-build")
    copied = copy_sample_project(sample_dir, consumer_src)
    print("  下游消费工程: %s（复制了 %d 个文件: %s）"
          % (consumer_src, len(copied), "、".join(copied)))

    step_c_cfg = run_cmd([cmake, "-S", consumer_src, "-B", consumer_build,
                          "-DCMAKE_PREFIX_PATH=%s" % prefix])
    report_step(step_c_cfg, 4, total, "下游工程 configure")
    problems = check_consumer_stage("configure", step_c_cfg.rc, step_c_cfg.output)
    for p in problems:
        print("  ERROR %s: %s" % (p.rule, p.detail))
    if problems:
        print("installcheck FAILED: 下游工程 configure 失败")
        return EXIT_FAIL

    step_c_build = run_cmd([cmake, "--build", consumer_build, "-j", str(jobs)])
    report_step(step_c_build, 5, total, "下游工程 build")
    problems = check_consumer_stage("build", step_c_build.rc, step_c_build.output)
    for p in problems:
        print("  ERROR %s: %s" % (p.rule, p.detail))
    if problems:
        print("installcheck FAILED: 下游工程 build 失败")
        return EXIT_FAIL

    exe = find_consumer_exe(consumer_build)
    if exe is None:
        print("installcheck FAILED: 下游构建目录里找不到 xmath_install_consumer 可执行文件")
        return EXIT_FAIL
    step_run = run_cmd([exe])
    report_step(step_run, 6, total, "下游可执行文件 run")
    problems = check_consumer_stage("run", step_run.rc, step_run.output)
    for p in problems:
        print("  ERROR %s: %s" % (p.rule, p.detail))
    if problems:
        print("installcheck FAILED: 下游可执行文件未通过")
        return EXIT_FAIL
    for line in tail(step_run.output, 3):
        print("  | %s" % line)

    print("installcheck OK: 安装 %d 个文件；下游 find_package + build + run 三步全过"
          % len(installed))
    if keep:
        print("installcheck: --keep ⇒ 临时目录保留在 %s" % tmp_root)
    return EXIT_PASS


# ── 判据自测 ────────────────────────────────────────────────────────────────

FAKE_CONFIG_OK = """# 合成包配置（自测夹具）
####### Expanded from @PACKAGE_INIT@ by configure_package_config_file() #######
get_filename_component(PACKAGE_PREFIX_DIR "${CMAKE_CURRENT_LIST_DIR}/../../../" ABSOLUTE)
macro(set_and_check _var _file)
endmacro()
macro(check_required_components _NAME)
endmacro()
####################################################################################
set(XMath_VERSION "0.1.0")
set(PACKAGE_VERSION "0.1.0")
include("${CMAKE_CURRENT_LIST_DIR}/XMathTargets.cmake")
check_required_components(XMath)
"""

FAKE_VERSION_OK = 'set(PACKAGE_VERSION "0.1.0")\n'

FAKE_TARGETS_OK = """add_library(XMath::xmath_core STATIC IMPORTED)
set_target_properties(XMath::xmath_core PROPERTIES
  INTERFACE_INCLUDE_DIRECTORIES "${_IMPORT_PREFIX}/include"
  )
"""


def make_fake_prefix(tmp: str, headers: Sequence[str],
                     config: Optional[str] = None,
                     version: Optional[str] = None,
                     targets: Optional[str] = None,
                     with_config: bool = True) -> str:
    """造一个合成安装前缀（自测夹具）。

    **只造判据要看的那些事实**，不造真实构建产物：判据自测要证明的是
    "判定函数能不能抓住缺失/损坏"，不是"本仓能不能装出去"。
    """
    prefix = os.path.join(tmp, "prefix")
    inc = os.path.join(prefix, "include")
    pkg = os.path.join(prefix, "lib", "cmake", "XMath")
    os.makedirs(inc, exist_ok=True)
    os.makedirs(pkg, exist_ok=True)
    for rel in headers:
        path = os.path.join(inc, rel.replace("/", os.sep))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write("/* synthetic */\n")
    with open(os.path.join(prefix, "lib", "libxmath_core.a"), "w",
              encoding="utf-8", newline="\n") as f:
        f.write("synthetic\n")
    if with_config:
        with open(os.path.join(pkg, CONFIG_NAME), "w",
                  encoding="utf-8", newline="\n") as f:
            f.write(config if config is not None else FAKE_CONFIG_OK)
    with open(os.path.join(pkg, CONFIG_VERSION_NAME), "w",
              encoding="utf-8", newline="\n") as f:
        f.write(version if version is not None else FAKE_VERSION_OK)
    with open(os.path.join(pkg, TARGETS_NAME), "w",
              encoding="utf-8", newline="\n") as f:
        f.write(targets if targets is not None else FAKE_TARGETS_OK)
    return prefix


def selftest() -> int:
    """判据自测：正例必须不命中，反例必须命中。

    跑的是**主流程用的同一批判定函数**（check_install_tree /
    check_consumer_stage），不复制第二份实现——判据有两份实现时，
    改一份不改另一份就是恒绿断言的温床。
    """
    headers = [EXPECT_UMBRELLA, EXPECT_HEADER, "XMath/Core/Status.h"]
    failures = 0
    total = 0

    def expect(problems: Sequence[Problem], cond: bool, cid: str, desc: str) -> None:
        nonlocal failures, total
        total += 1
        if not cond:
            failures += 1
            print("selftest FAILED %s：%s（实得 %d 条问题）"
                  % (cid, desc, len(problems)))

    # ── 正例：齐全的安装树 ⇒ 零问题 ────────────────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_installcheck_st_ok_") as tmp:
        prefix = make_fake_prefix(tmp, headers)
        problems = check_install_tree(prefix, headers, "0.1.0")
        expect(problems, not [p for p in problems if p.fatal],
               "IC-P1", "齐全的安装树不得判红")

    # ── 反例①：公共头没装上 ⇒ 必须报出缺哪一个 ────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_installcheck_st_hdr_") as tmp:
        prefix = make_fake_prefix(tmp, [h for h in headers if h != EXPECT_HEADER])
        problems = check_install_tree(prefix, headers, "0.1.0")
        expect(problems,
               any(p.fatal and p.rule == "IC-HEADER" and EXPECT_HEADER in p.detail
                   for p in problems),
               "IC-P2", "公共头未安装必须判红并点名缺哪个头")

    # ── 反例②：包配置压根没装 ⇒ 必须报出 ──────────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_installcheck_st_cfg_") as tmp:
        prefix = make_fake_prefix(tmp, headers, with_config=False)
        problems = check_install_tree(prefix, headers, "0.1.0")
        expect(problems,
               any(p.fatal and p.rule == "IC-PKG" for p in problems),
               "IC-P3", "包配置缺失必须判红")

    # ── 反例③：导出目标名对不上 ⇒ 必须报出 ────────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_installcheck_st_tgt_") as tmp:
        prefix = make_fake_prefix(
            tmp, headers,
            targets="add_library(XMath::xmath STATIC IMPORTED)\n")
        problems = check_install_tree(prefix, headers, "0.1.0")
        expect(problems,
               any(p.fatal and p.rule == "IC-TARGET" for p in problems),
               "IC-P4", "导入目标名对不上必须判红")

    # ── 反例④：包配置被模板重复展开 ⇒ 必须报出 ────────────────────────────
    # 夹具：把整块包配置贴两遍 ⇒ 展开标记与 PACKAGE_INIT 宏各出现两次。
    dup = FAKE_CONFIG_OK + "\n" + FAKE_CONFIG_OK
    with tempfile.TemporaryDirectory(prefix="xmath_installcheck_st_dup_") as tmp:
        prefix = make_fake_prefix(tmp, headers, config=dup)
        problems = check_install_tree(prefix, headers, "0.1.0")
        expect(problems,
               any(p.fatal and p.rule == "IC-PKG" and "展开标记" in p.detail
                   for p in problems),
               "IC-P5", "包配置被重复展开必须判红")

    # ── 反例⑤：版本文件与包配置不一致 ⇒ 必须报出 ──────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_installcheck_st_ver_") as tmp:
        prefix = make_fake_prefix(tmp, headers,
                                  version='set(PACKAGE_VERSION "9.9.9")\n')
        problems = check_install_tree(prefix, headers, "0.1.0")
        expect(problems,
               any(p.fatal and p.rule == "IC-VERSION" for p in problems),
               "IC-P6", "版本文件与包配置不一致必须判红")

    # ── 反例⑥：下游 configure 找不到包（退出码 0 但输出报找不到）──────────
    problems = check_consumer_stage(
        "configure", 0,
        "Could not find a package configuration file provided by \"XMath\"")
    expect(problems, any(p.fatal for p in problems),
           "IC-P7", "下游找不到包配置必须判红（即使退出码为 0）")

    # ── 反例⑦：下游链接期未定义符号 ⇒ 必须判红 ────────────────────────────
    problems = check_consumer_stage("build", 0, "undefined reference to `XmVersion_Ask'")
    expect(problems, any(p.fatal for p in problems),
           "IC-P8", "下游链接失败必须判红（即使退出码为 0）")

    # ── 反例⑧：下游跑起来不是本工程 ⇒ 必须判红 ────────────────────────────
    problems = check_consumer_stage("run", 0, "some other program output")
    expect(problems, any(p.fatal for p in problems),
           "IC-P9", "下游输出缺期望标记必须判红")

    # ── 正例：下游三步全过 ⇒ 零问题 ────────────────────────────────────────
    problems = check_consumer_stage("configure", 0, "-- Found XMath 0.1.0")
    expect(problems, not problems, "IC-P10", "下游 configure 成功不得误报")
    problems = check_consumer_stage("build", 0, "[100%] Built target xmath_install_consumer")
    expect(problems, not problems, "IC-P11", "下游 build 成功不得误报")
    problems = check_consumer_stage("run", 0, "XMathInstallConsumer: OK version=0.1.0")
    expect(problems, not problems, "IC-P12", "下游 run 成功不得误报")

    if failures:
        print("selftest FAILED: %d/%d 例失败" % (failures, total))
        return 1
    print("selftest OK: %d 例全部符合预期（正例必须不命中 / 反例必须命中）" % total)
    return 0


# ── CLI ─────────────────────────────────────────────────────────────────────

def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="XMath 门禁 G10：安装导出与下游 find_package 可消费性")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--build-dir", default=None,
                    help="本仓构建目录（默认 <root>/build/installcheck；"
                         "并行期不得与他人共用）")
    ap.add_argument("--prefix", default=None,
                    help="安装前缀（默认临时目录，跑完清理）")
    ap.add_argument("--jobs", type=int, default=0,
                    help="构建并行度（默认取本机 CPU 数）")
    ap.add_argument("--keep", action="store_true",
                    help="保留临时目录（排查用）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（正反例），不装不编")
    args = ap.parse_args(list(argv) if argv is not None else None)

    if args.selftest:
        return selftest()

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        print("ERROR: 仓库根不存在: %s" % root)
        return EXIT_USAGE

    jobs = args.jobs if args.jobs > 0 else (os.cpu_count() or 4)
    build_dir = os.path.abspath(args.build_dir) if args.build_dir else \
        os.path.join(root, "build", "installcheck")

    tmp_root = tempfile.mkdtemp(prefix="xmath_installcheck_")
    prefix = os.path.abspath(args.prefix) if args.prefix else \
        os.path.join(tmp_root, "prefix")

    try:
        return run_gate(root, build_dir, prefix, jobs, args.keep, tmp_root)
    finally:
        # 临时目录清理：调用方指定了 --prefix 时，前缀可能落在临时目录里，
        # 那就不能连同前缀一起删（否则读数没了）。--keep 时一律保留。
        inside = os.path.abspath(prefix).startswith(os.path.abspath(tmp_root) + os.sep)
        if not args.keep and not inside:
            shutil.rmtree(tmp_root, ignore_errors=True)


def _fix_stdio() -> None:
    """把 stdout/stderr 钉成 UTF-8（管道场景），控制台保留本机编码。

    本门禁的 print 字面量只用 GBK 可编码字符（tools/gbkscan.py 的判据），
    但仍钉成 UTF-8：管道下 ctest 拿到的是 UTF-8，中文诊断不会乱码。
    """
    for stream in (sys.stdout, sys.stderr):
        try:
            if stream.isatty():
                stream.reconfigure(errors="replace")
            else:
                stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, ValueError, OSError):
            pass


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
