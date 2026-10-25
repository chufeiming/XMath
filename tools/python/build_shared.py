#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/python/build_shared.py
模块:   l11-platform（Python ctypes 绑定层） / build（共享库产物）
职责:   从本仓自身的构建产物产出 ctypes 可加载的共享库 libxmath.so
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **为什么需要这个脚本**：本仓的构建体系（cmake/XMathLayers.cmake）**每层一个
   STATIC 归档**（`libxmath_core.a` / `libxmath_special.a` …），**没有共享库目标**
   ⇒ 而 `ctypes` **只能加载动态库**（.so / .dylib / .dll）⇒ 绑定层没有可加载的
   对象。本脚本是**不改 `cmake/`（负责人路权）**前提下的一次性桥接。

   **为什么不能直接把静态归档链成 .so**：顶层 CMakeLists.txt 设了
   `CMAKE_CXX_VISIBILITY_PRESET hidden` ⇒ 公共头的 `Xm*` 符号在目标文件里是
   `STV_HIDDEN` ⇒ 链接进 .so 后**不会被导出**（实测：版本脚本与
   `objcopy --globalize-symbol` 均**无法**提升隐藏符号的可见性 ⇒ 必须**重新编译**）。
   ⇒ 本脚本用 `-include <强制包含头>` 把 `#pragma GCC visibility push(default)`
   注入每个 TU ⇒ 重新编译出的目标文件里 `Xm*` 是 `STV_DEFAULT` ⇒ 可导出。
   **该 pragma 只改符号可见性，不改任何数值语义**（浮点旗串由本仓 CMakeLists 决定，
   本脚本不新增、不覆盖、不改写任何浮点旗）。

   **为什么用版本脚本**：`push(default)` 会让**全部**声明变为默认可见 ⇒ 用
   `{ global: Xm*; local: *; }` 把导出面**收窄回冻结的 C ABI**（C++ 内部符号在
   `namespace xm` 里，mangled 名以 `_Z` 开头 ⇒ 天然落在 `local` 侧）。

   **旗串来源**：本脚本**不自己抄一份编译旗** —— 全部旗串由本仓 CMakeLists.txt 决定，
   本脚本只额外加 `-include`。⇒ 数值语义与本仓其它构建**同源**（03 篇 §6 位级可复现）。
依赖:   Python 3.8+（仅标准库 argparse/os/subprocess/sys/pathlib）
导出:   CLI：build_shared.py [--repo-root DIR] [--build-dir DIR] [--jobs N] [--force]
不变量: 1) 不修改仓库任何被跟踪文件（产物全部落在 build/ 下）；
        2) 不新增/不覆盖任何浮点旗串（`-include` 之外只加链接旗）；
        3) 链接后**自检**导出面含已知公共符号，缺一即判失败（非零退出码）。
线程:   单线程（离线工具；编译并发由 --jobs 控制）
变更:
   2026-10-25  rev1  初版（28 篇 Q-01 裁定：零依赖 ctypes 绑定层的前置产物）。
==============================================================================*/
"""

import argparse
import os
import subprocess
import sys

# ── 强制包含头：把 TU 内后续声明的默认可见性从 hidden 翻成 default ─────────────
# GCC 语义：`#pragma GCC visibility push(default)` 作用于**其后**的声明，且
# 优先级**高于**命令行 `-fvisibility=hidden`（后者只设"默认可见性"）。
# 实测（build/probe/pragma_vis.sh）：`-fvisibility=hidden -include vis.h` ⇒
# 目标文件里的符号为 `GLOBAL DEFAULT`。
VISIBILITY_HEADER = """/* 由 tools/python/build_shared.py 生成（勿入版本库）。
 * 作用：把本 TU 内后续声明的默认可见性由 hidden 翻成 default，
 *       使冻结的 C ABI 符号 `Xm*` 可从共享库导出（ctypes 只能加载动态库）。
 * 说明：只改符号可见性，**不触碰任何数值语义**。
 */
#pragma GCC visibility push(default)
"""

# ── 版本脚本：把导出面收窄回冻结的 C ABI ─────────────────────────────────────
# `global: Xm*` 匹配 extern "C" 的公共入口；C++ 内部符号（namespace xm）mangled
# 名以 `_Z` 开头 ⇒ 落在 `local` 侧 ⇒ 不外泄。
VERSION_SCRIPT = """/* 由 tools/python/build_shared.py 生成（勿入版本库）。 */
{
  global:
    Xm*;
  local:
    *;
};
"""

# 链接后自检用的公共符号（任一缺失 ⇒ 链接产物不可用 ⇒ 判失败）
PROBE_SYMBOLS = (
    "XmStatus_Text",
    "XmSpecial_Gamma",
    "XmSpecial_Erf",
    "XmSpecial_Zeta",
    "XmPlatform_BindingLeaseView",
    "XmPlatform_BindingValueCopy",
    "XmPlatform_BindingRequestWrite",
    "XmLinalg_MakeRowMajorView",
    "XmBigInt_ToStr",
)

LIB_NAME = "libxmath.so"


def _repo_root(explicit: str) -> str:
    """仓库根 = 本脚本所在位置的上上级（tools/python/build_shared.py → 仓库根）。"""
    if explicit:
        return os.path.abspath(explicit)
    here = os.path.dirname(os.path.abspath(__file__))
    return os.path.dirname(os.path.dirname(here))


def _run(cmd, cwd=None):
    """跑一条命令；失败即抛（调用方转成可读报错）。"""
    proc = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, encoding="utf-8", errors="replace")
    if proc.returncode != 0:
        raise RuntimeError("命令失败（rc=%d）：%s\n%s" % (proc.returncode, " ".join(cmd), proc.stdout))
    return proc.stdout


def _archives(build_dir: str):
    """列出构建目录下的层静态归档（按名字排序，保证链接顺序确定）。"""
    if not os.path.isdir(build_dir):
        return []
    names = sorted(n for n in os.listdir(build_dir)
                   if n.startswith("libxmath_") and n.endswith(".a"))
    return [os.path.join(build_dir, n) for n in names]


def _exports(lib_path: str):
    """读共享库的动态符号表（用 nm -D，跨平台退化为 readelf）。"""
    for tool in (["nm", "-D", "--defined-only", lib_path],
                 ["readelf", "-sW", "--dyn-syms", lib_path]):
        try:
            out = subprocess.run(tool, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                                 text=True, encoding="utf-8", errors="replace").stdout
        except OSError:
            continue
        syms = set()
        for line in out.splitlines():
            parts = line.split()
            if len(parts) >= 3 and parts[-2] in ("T", "W", "D", "B"):
                syms.add(parts[-1].split("@")[0])
        if syms:
            return syms
    return set()


def build(repo_root: str, build_dir: str, jobs: int, force: bool) -> str:
    """产出共享库并返回其绝对路径。"""
    os.makedirs(build_dir, exist_ok=True)
    vis_header = os.path.join(build_dir, "xmath_export_visibility.h")
    version_script = os.path.join(build_dir, "xmath_export.map")
    lib_path = os.path.join(build_dir, LIB_NAME)

    with open(vis_header, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(VISIBILITY_HEADER)
    with open(version_script, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(VERSION_SCRIPT)

    archives = _archives(build_dir)
    if archives and not force and os.path.exists(lib_path):
        newest = max(os.path.getmtime(a) for a in archives)
        if os.path.getmtime(lib_path) >= newest:
            print("[build_shared] 共享库已是最新：%s" % lib_path)
            return lib_path

    print("[build_shared] 配置 CMake（独立构建目录，不动仓库其它构建目录）…")
    # ⚠ CMAKE_CXX_FLAGS 是**空格分隔的旗串**（CMake 会按空白拆成独立参数）⇒ 路径里
    #   **不能带引号**（引号会变成参数的一部分 ⇒ 编译器找不到文件）⇒ 路径含空格时
    #   直接判失败并说明，而不是产出一个半坏的构建目录。
    if " " in vis_header:
        raise RuntimeError("构建目录路径含空格，无法安全地经 CMAKE_CXX_FLAGS 注入 -include：%s"
                           % build_dir)
    # 旗串口径对齐 CMakePresets.json 的 dev 预设（CMAKE_BUILD_TYPE=Dev / 无消毒器 /
    # 无 GoogleTest），另加：关测试与基准（只要层库）、强制包含可见性头。
    _run([
        "cmake", "-S", repo_root, "-B", build_dir,
        "-DCMAKE_BUILD_TYPE=Dev",
        "-DXM_SANITIZE=",
        "-DXM_WERROR=ON",
        "-DXM_WITH_GTEST=OFF",
        "-DXM_BUILD_TESTS=OFF",
        "-DXM_BUILD_BENCH=OFF",
        '-DCMAKE_CXX_FLAGS=-include %s' % vis_header,
    ])

    print("[build_shared] 编译层库（-j %d，请耐心；这是完整重编译）…" % jobs)
    _run(["cmake", "--build", build_dir, "-j", str(jobs)])

    archives = _archives(build_dir)
    if not archives:
        raise RuntimeError("构建目录内找不到层静态归档：%s" % build_dir)

    print("[build_shared] 链接共享库 %s …" % lib_path)
    link = ["g++", "-shared", "-o", lib_path,
            "-Wl,--whole-archive"] + archives + ["-Wl,--no-whole-archive",
            "-Wl,--version-script=%s" % version_script,
            "-lm", "-lpthread"]
    _run(link)

    syms = _exports(lib_path)
    missing = [s for s in PROBE_SYMBOLS if s not in syms]
    if missing:
        raise RuntimeError("共享库导出面缺失公共符号：%s\n⇒ 导出面不是冻结的 C ABI，"
                           "绑定层不可用" % ", ".join(missing))
    print("[build_shared] 导出面自检通过（探针符号 %d 件全在）" % len(PROBE_SYMBOLS))
    print("[build_shared] 产出：%s" % lib_path)
    return lib_path


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="从本仓自身的构建产物产出 ctypes 可加载的 libxmath.so")
    parser.add_argument("--repo-root", default=None, help="仓库根（默认按脚本位置推导）")
    parser.add_argument("--build-dir", default=None,
                        help="构建目录（默认 <仓库根>/build/shared）")
    parser.add_argument("--jobs", type=int, default=2,
                        help="编译并发（默认 2；本机为多项目共用机，不建议调高）")
    parser.add_argument("--force", action="store_true", help="忽略缓存，强制重建")
    args = parser.parse_args(argv)

    repo_root = _repo_root(args.repo_root)
    build_dir = args.build_dir or os.path.join(repo_root, "build", "shared")
    try:
        build(repo_root, build_dir, max(1, args.jobs), args.force)
    except RuntimeError as exc:
        sys.stderr.write("[build_shared] 失败：%s\n" % exc)
        return 1
    except OSError as exc:
        sys.stderr.write("[build_shared] 失败（工具缺失？需要 cmake / g++）：%s\n" % exc)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
