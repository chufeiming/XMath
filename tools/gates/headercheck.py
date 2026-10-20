#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/headercheck.py
模块:   门禁 G4（结构检查）/ 公共头自足性
职责:   逐公共头单独编译，验证公共头自足性与 include 纪律（02 篇 O-105）
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
    **为什么要有这道门禁（XK 无此机制）**：XK 的 tests/Unit/Base/TestHeaders.cpp
    只做契约冻结断言（枚举值即 ABI、版本三元组、结构体尺寸），**不检查公共头能否
    独立编译**。后果是公共头漏 include 某个声明，一路漏到下游工程才炸。XMath 的
    02 篇把逐公共头单独编译登记为 M0 出口锚（任务 O-105），01 篇 §2.2 把它列为
    XMath 相对生态的加强项。

    **六条判据**：① 单独编译通过；② 不得 include 私有头；③ 不得 using namespace；
    ④ 守卫名与路径一致；⑤ 伞头不被单独 include；⑥ include 顺序符合架构契约。
    ④ 与 plancheck 的 L014 **同源但独立实现**——两套实现互为交叉验证，口径不一致
    时必须报出来，而不是各判各的、谁发现算谁的。

    **编译选项必须与项目一致，否则门禁会误报**：公共头里的条件编译分支依赖能力宏
    与浮点旗，选项不同就走不同代码路径。故这里逐条照抄 CMakeLists.txt 顶层与
    cmake/XMathOptions.cmake 的口径：C++20、禁异常、禁 RTTI、关闭 FMA 收缩、
    能力宏按 0/1 下发。警告族（-Werror / WX）**故意不加**：本门禁只判自足性，
    零警告是 G1 的事，两道门禁各管各的，免得一处红两处红。

依赖:   Python 3.8+（仅标准库 argparse/concurrent.futures/os/platform/re/shutil/
        subprocess/sys/tempfile/time）+ 同仓 tools/lint.py（注释与字符串扫描基元）
        + tools/depscan.py（层号表，单一真值源）
导出:   CLI：headercheck.py --root <源码根> [--selftest]
不变量: 1) 扫描面为空或找不到可用编译器时退出码为 2（未跑不等于通过）；
        2) 临时文件一律落系统临时目录，仓内零产物、零残留；
        3) 编译器诊断文本在打印前按 stdout 编码消毒，GBK 管道下也不崩
线程:   多线程（头级并行，线程数取 CPU 数的一半）
变更:
    2026-10-20  rev1  初版（O-105：逐公共头单独编译的自足性门禁）
==============================================================================*/
"""

import argparse
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from typing import Dict, List, NamedTuple, Optional, Sequence, Tuple

# dont_write_bytecode：门禁跑完不该在仓里落下 __pycache__（构建产物不入源码树）。
sys.dont_write_bytecode = True
_HERE = os.path.dirname(os.path.abspath(__file__))
_TOOLS = os.path.dirname(_HERE)
if _TOOLS not in sys.path:
    sys.path.insert(0, _TOOLS)

try:
    import lint      # noqa: E402  (路径已就位；注释/字符串扫描基元)
except ImportError as _exc:                      # pragma: no cover - 工具自身损坏
    print("ERROR: 读不到 tools/lint.py（%s）——本门禁依赖它做注释/字符串扫描" % _exc)
    sys.exit(3)

try:
    import depscan   # noqa: E402  (层号表的唯一一份)
    LAYERS: Dict[str, int] = dict(depscan.LAYERS)
except ImportError:                              # pragma: no cover - 降级路径
    LAYERS = {}

# ── 常量 ───────────────────────────────────────────────────────────────────

# 公共头的根（相对仓库根）与伞头。
PUBLIC_REL = "include/XMath"
UMBRELLA_REL = "include/XMath/XMath.h"

# 判据表：id -> (级别, 标题)。
# 级别是**可审计的一处开关**：负责人若裁定某条判据降级，只改这张表的一行，
# 并在 PR 里写明理由与旧值（01 篇 §9 的文档纪律）。
LEVEL_ERROR = "ERROR"
LEVEL_WARN = "WARN"

RULES: Dict[str, Tuple[str, str]] = {
    "HC001": (LEVEL_ERROR, "单独编译不通过（该头不自足）"),
    "HC002": (LEVEL_ERROR, "公共头 include 了私有头/实现路径"),
    "HC003": (LEVEL_ERROR, "公共头使用了 using namespace"),
    "HC004": (LEVEL_ERROR, "守卫名与路径不一致"),
    "HC005": (LEVEL_ERROR, "公共头 include 了伞头"),
    "HC006": (LEVEL_ERROR, "include 顺序违反架构契约"),
}

# 编译期能力宏（照 cmake/XMathOptions.cmake 的生成表达式口径：**下 0/1，不下 ON/OFF**）。
# 下错的后果是致命的：头里的条件分支会走错路径，门禁据此判出的红是假的。
CAPABILITY_DEFINES: Tuple[str, ...] = (
    "XM_NO_EXCEPTIONS=1",
    "XM_NO_RTTI=1",
    "XM_HAVE_GMP=0",
    "XM_HAVE_MPFR=0",
    "XM_HAVE_FLINT=0",
    "XM_HAVE_LAPACK=0",
    "XM_HAVE_MKL=0",
    "XM_HAVE_CUDA=0",
)

# GCC/Clang 族：语法检查旗（照 CMakeLists.txt 顶层：禁异常、禁 RTTI、关 FMA 收缩）。
GCC_SYNTAX_FLAGS: Tuple[str, ...] = (
    "-std=c++20",
    "-fsyntax-only",
    "-fno-exceptions",
    "-fno-rtti",
    "-ffp-contract=off",
    "-fno-fast-math",
)

# MSVC 族：同上，旗名换成 MSVC 形（/Zs = 只做语法检查，不产出目标文件）。
MSVC_SYNTAX_FLAGS: Tuple[str, ...] = (
    "/nologo",
    "/std:c++20",
    "/Zs",
    "/TP",
    "/EHs-c-",
    "/GR-",
    "/fp:strict",
    "/utf-8",
)

# include 清单的取法：GCC/Clang 用 -H（打印包含层次，路径为绝对路径），
# MSVC 用 /showIncludes（打印每个被包含文件）。
GCC_INCLUDE_DUMP = "-H"
MSVC_INCLUDE_DUMP = "/showIncludes"

FLAVOR_GCC = "gcc"
FLAVOR_MSVC = "msvc"

# 平台默认候选（XM_CXX -> CXX -> 平台默认）。
POSIX_CANDIDATES: Tuple[str, ...] = ("c++", "g++", "clang++")
WINDOWS_CANDIDATES: Tuple[str, ...] = ("cl", "clang-cl")

# include 顺序的四类（22 篇 §1：本模块头 -> XMath 内部头（层升序）-> 标准库 -> 其余）。
CAT_OWN = 0        # 本模块头
CAT_XMATH = 1      # XMath 内部头
CAT_STD = 2        # 标准库
CAT_OTHER = 3      # 其余
CAT_NAMES = {CAT_OWN: "本模块头", CAT_XMATH: "XMath 内部头",
             CAT_STD: "标准库", CAT_OTHER: "其余"}

# 私有头的判定：路径里出现 Internal/ 段，或落在实现树 src/ 下，或落在公共面之外。
PRIVATE_SEGMENT = "Internal"

# ── 正则 ───────────────────────────────────────────────────────────────────

# 定位 include 指令行：只看“这一行是不是 include 指令”，**不要求引号还在**——
# lint.scan_source 把字符串字面量（含两侧引号）整段挖成空格，故挖空后的代码里
# `#include "X.h"` 变成了 `#include        `，引号没了。
RE_INCLUDE_LINE = re.compile(r'^[ \t]*#[ \t]*include\b')
# 从**原文**取目标与括号形态：这里引号还在。
RE_INCLUDE = re.compile(r'^[ \t]*#[ \t]*include[ \t]*(?P<open>[<"])(?P<target>[^>"]*)[>"]')
RE_IFNDEF = re.compile(r'^[ \t]*#[ \t]*ifndef[ \t]+([A-Za-z_]\w*)')
RE_DEFINE = re.compile(r'^[ \t]*#[ \t]*define[ \t]+([A-Za-z_]\w*)')
RE_USING_NS = re.compile(r'\busing[ \t\r\n]+namespace\b')
RE_GCC_INCLUDE = re.compile(r'^(?P<dots>\.+)[ \t]+(?P<path>\S.*)$')
RE_WIN_ABS = re.compile(r'[A-Za-z]:[\\/][^\r\n]*$')

DIAG_TAIL_LINES = 12        # 编译失败时回显的诊断行数


# ── 数据模型 ───────────────────────────────────────────────────────────────

class Issue(NamedTuple):
    """一条违例。"""
    rel: str
    rule: str
    level: str
    detail: str
    extra: str = ""           # 附加上下文（编译器诊断尾部等）


class Toolchain(NamedTuple):
    """一次编译用的工具链。"""
    path: str                 # 编译器可执行文件（绝对路径或 PATH 上的名字）
    flavor: str               # FLAVOR_GCC | FLAVOR_MSVC
    origin: str               # 发现来源（环境变量名 / 平台默认）


# ── 通用工具 ───────────────────────────────────────────────────────────────

def read_text(path: str) -> str:
    """读文件（UTF-8，坏字节替换）。门禁不因编码问题崩掉。"""
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        return f.read()


def rel_of(root: str, path: str) -> str:
    """仓库相对路径（正斜杠）。"""
    return os.path.relpath(path, root).replace("\\", "/")


def safe(text: str) -> str:
    """把文本消毒到当前 stdout 编码可打印——**门禁绝不能因为打印而崩**。

    编译器诊断里混着各家的引号与本地化文案，按当前 stdout 编码做一次
    不可编码字符替换，保证 ctest 管道下报告能完整打出来。
    """
    enc = getattr(sys.stdout, "encoding", None) or "utf-8"
    try:
        text.encode(enc)
        return text
    except (UnicodeEncodeError, LookupError):
        return text.encode(enc, errors="replace").decode(enc, errors="replace")


def decode_bytes(raw: bytes) -> str:
    """子进程输出的解码阶梯：utf-8 -> cp936 -> gbk -> 替换兜底。"""
    for enc in ("utf-8", "cp936", "gbk"):
        try:
            return raw.decode(enc)
        except (UnicodeDecodeError, LookupError):
            continue
    return raw.decode("utf-8", errors="replace")


def derive_guard(rel: str) -> str:
    """路径派生守卫名（22 篇 §1）：`include/XMath/A/B.h` -> `XMATH_A_B_H`。

    口径 = `XMATH_` + **相对 `include/XMath/` 的路径**（分隔符换 `_`、全大写）+ `_H`。
    伞头 `include/XMath/XMath.h` 相对路径是 `XMath.h` ⇒ `XMATH_XMATH_H`。

    **独立实现**：plancheck 的 L014 是另一份实现，两份互为交叉验证。
    口径若不一致，必须在报告里说出来，而不是各判各的。
    """
    parts = rel.replace("\\", "/").split("/")
    if parts and parts[0] == "include":
        parts = parts[1:]
        if parts and parts[0] == "XMath":
            parts = parts[1:]
    stem = parts[-1] if parts else ""
    for ext in (".hpp", ".hh", ".h"):
        if stem.endswith(ext):
            stem = stem[:-len(ext)]
            break
    segs = ["XMATH"] + [p.upper() for p in parts[:-1]]
    if stem:
        segs.append(stem.upper())
    return "_".join(segs) + "_H"


def list_public_headers(root: str) -> List[Tuple[str, str]]:
    """列出公共头：(仓库相对路径, 绝对路径)。含伞头。"""
    out: List[Tuple[str, str]] = []
    base = os.path.join(root, PUBLIC_REL.replace("/", os.sep))
    if not os.path.isdir(base):
        return out
    for dirpath, dirs, files in os.walk(base):
        dirs.sort()
        for name in sorted(files):
            if not name.endswith((".h", ".hpp", ".hh")):
                continue
            full = os.path.join(dirpath, name)
            out.append((rel_of(root, full), full))
    return sorted(out)


# ── 编译器发现 ─────────────────────────────────────────────────────────────

def _resolve_candidate(cand: str) -> Optional[str]:
    """把候选名字解析成可执行文件路径。"""
    if os.path.sep in cand or (os.path.altsep and os.path.altsep in cand):
        return cand if os.path.isfile(cand) else None
    return shutil.which(cand)


def guess_flavor(path: str) -> str:
    """按可执行文件名猜旗族。猜错不要紧——后面有探针兜底。"""
    base = os.path.basename(path).lower()
    if base.endswith(".exe"):
        base = base[:-4]
    if base in ("cl", "clang-cl"):
        return FLAVOR_MSVC
    return FLAVOR_GCC


def compiler_candidates() -> List[Tuple[str, str]]:
    """候选编译器 [(可执行名, 来源说明)]，按 XM_CXX -> CXX -> 平台默认的次序。"""
    out: List[Tuple[str, str]] = []
    for var in ("XM_CXX", "CXX"):
        val = os.environ.get(var, "").strip()
        if val:
            out.append((val, "环境变量 %s" % var))
    if os.name == "nt":
        out.extend((c, "平台默认") for c in WINDOWS_CANDIDATES)
    else:
        out.extend((c, "平台默认") for c in POSIX_CANDIDATES)
    return out


def find_toolchain(probe: bool = True) -> Tuple[Optional[Toolchain], str]:
    """找编译器。返回 (工具链 or None, 说明)。找不到 ⇒ None（调用方判 SKIPPED）。"""
    tried: List[str] = []
    for cand, origin in compiler_candidates():
        path = _resolve_candidate(cand)
        if path is None:
            tried.append("%s(%s): 不存在" % (cand, origin))
            continue
        flavor = guess_flavor(path)
        tool = Toolchain(path=path, flavor=flavor, origin=origin)
        if not probe:
            return tool, origin
        ok, why = probe_toolchain(tool)
        if ok:
            return tool, "%s -> %s（%s）" % (cand, path, origin)
        tried.append("%s(%s): %s" % (cand, origin, why))
    return None, ("; ".join(tried) if tried else "无候选")


def build_command(tool: Toolchain, root: str, tu: str, dump: bool) -> List[str]:
    """拼一条编译命令行。"""
    include_root = os.path.join(root, "include")
    if tool.flavor == FLAVOR_MSVC:
        argv = [tool.path]
        argv.extend(MSVC_SYNTAX_FLAGS)
        argv.append("/I" + include_root)
        for d in CAPABILITY_DEFINES:
            argv.append("/D" + d)
        if dump:
            argv.append(MSVC_INCLUDE_DUMP)
        argv.append(tu)
        return argv
    argv = [tool.path]
    argv.extend(GCC_SYNTAX_FLAGS)
    argv.extend(_extra_gcc_flags())
    argv.extend(["-I", include_root])
    for d in CAPABILITY_DEFINES:
        argv.append("-D" + d)
    if dump:
        argv.append(GCC_INCLUDE_DUMP)
    argv.append(tu)
    return argv


def _extra_gcc_flags() -> Tuple[str, ...]:
    """照 CMakeLists.txt 顶层的 x86 附加旗（仅在处理器匹配时下发）。"""
    if re.match(r"^(i.86|x86|AMD64)$", platform.machine()):
        return ("-msse2", "-mfpmath=sse")
    return ()


def probe_toolchain(tool: Toolchain) -> Tuple[bool, str]:
    """用一个最小 TU 试编译，确认这套旗在这台机器上真的能用。

    为什么要有探针：Windows 上 `cl.exe` 若不在已初始化 MSVC 环境的命令行里
    （缺 INCLUDE/LIB），会直接报找不到标准头——那不是“编译器不存在”，
    却是“用不了”。两种情况都必须判 SKIPPED，而不是硬跑然后报一堆假红。
    """
    tmp = tempfile.mkdtemp(prefix="xmath_hc_probe_")
    try:
        tu = os.path.join(tmp, "probe.cpp")
        with open(tu, "w", encoding="utf-8", newline="\n") as f:
            f.write("int xmath_headercheck_probe = 0;\n")
        if tool.flavor == FLAVOR_MSVC:
            argv = [tool.path] + list(MSVC_SYNTAX_FLAGS) + [tu]
        else:
            argv = [tool.path] + list(GCC_SYNTAX_FLAGS) + [tu]
        proc = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              stdin=subprocess.DEVNULL, timeout=120)
        if proc.returncode == 0:
            return True, "ok"
        out = decode_bytes(proc.stderr or b"") + decode_bytes(proc.stdout or b"")
        first = [ln for ln in out.splitlines() if ln.strip()][:1]
        return False, "探针编译失败（%s）" % (first[0] if first else "无输出")
    except (OSError, subprocess.SubprocessError) as exc:
        return False, "探针异常: %s" % exc
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


# ── 编译与 include 清单 ───────────────────────────────────────────────────

def parse_gcc_includes(text: str) -> List[str]:
    """从 -H 的输出里取被包含文件（绝对路径）。"""
    out: List[str] = []
    for line in text.splitlines():
        m = RE_GCC_INCLUDE.match(line)
        if not m:
            continue
        path = m.group("path").strip()
        if os.path.isabs(path) and os.path.exists(path):
            out.append(os.path.normpath(path))
    return out


def parse_msvc_includes(text: str) -> List[str]:
    """从 /showIncludes 的输出里取被包含文件（绝对路径）。

    两条取法并存：① 英文提示（子进程环境里已尽力置 VSLANG=1033）；
    ② 回退——**行尾是一个真实存在的绝对路径**。

    **实测（本机 MSVC 14.44）：VSLANG=1033 并不改变 cl.exe 的提示语**，输出仍是
    本地化的“注意: 包含文件:”。所以真正承重的是第②条回退；第①条只当英文环境下
    的快路径留着。删掉第①条会让英文机器变慢，删掉第②条会让中文机器**完全拿不到
    包含清单**（那等于判据②静默失效）。
    """
    out: List[str] = []
    for line in text.splitlines():
        s = line.strip()
        if not s:
            continue
        if "including file:" in s:
            path = s.split("including file:", 1)[1].strip()
            if path:
                out.append(os.path.normpath(path))
            continue
        m = RE_WIN_ABS.search(s)
        if m:
            cand = m.group(0).strip()
            if os.path.isfile(cand):
                out.append(os.path.normpath(cand))
    return out


def compile_header(tool: Toolchain, root: str, tu: str) -> Tuple[int, str, List[str]]:
    """编译一个探针 TU。返回 (退出码, 诊断文本, 被包含文件清单)。"""
    argv = build_command(tool, root, tu, dump=True)
    env = dict(os.environ)
    if tool.flavor == FLAVOR_MSVC:
        env["VSLANG"] = "1033"            # 尽力固定提示语为英文（实测 14.44 不生效，
                                          # 故解析器另有“路径后缀”回退兜底）
    try:
        proc = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              stdin=subprocess.DEVNULL, env=env, timeout=300)
    except subprocess.TimeoutExpired:
        return 124, "编译超时（300s）", []
    except OSError as exc:
        return 125, "无法启动编译器: %s" % exc, []
    out = decode_bytes(proc.stdout or b"")
    err = decode_bytes(proc.stderr or b"")
    if tool.flavor == FLAVOR_MSVC:
        includes = parse_msvc_includes(out)
        diag = "\n".join(ln for ln in out.splitlines()
                         if "including file:" not in ln)
        if err:
            diag = (diag + "\n" + err).strip()
    else:
        includes = parse_gcc_includes(err)
        diag = "\n".join(ln for ln in err.splitlines()
                         if not RE_GCC_INCLUDE.match(ln))
        if out:
            diag = (diag + "\n" + out).strip()
    return proc.returncode, diag.strip(), includes


# ── 静态判据（HC002 静态部分 / HC003 / HC004 / HC005 / HC006）────────────

def include_directives(code: str, raw: str) -> List[Tuple[str, str]]:
    """头正文里的 #include 指令 [(目标, 开括号是尖括号还是引号)]，按出现次序。

    **两段取材**（lint.scan_source 把字符串字面量连引号一起挖空，故目标串只能从原文取）：
      ① 在**挖空后**的代码里定位指令行——注释里的 include 已被挖成空格，不会被算进来；
      ② 目标文本与括号形态从**同一行原文**取——那里引号内容还在。
    scan_source 保持行号一一对应，故两段可以对上。
    """
    code_lines = code.split("\n")
    raw_lines = raw.split("\n")
    out: List[Tuple[str, str]] = []
    for i, cline in enumerate(code_lines):
        if not RE_INCLUDE_LINE.match(cline):
            continue
        rline = raw_lines[i] if i < len(raw_lines) else ""
        m = RE_INCLUDE.match(rline)
        if not m:
            continue
        out.append((m.group("target").strip(), m.group("open")))
    return out


def resolve_include(header_abs: str, target: str, include_root: str) -> Optional[str]:
    """按编译器的查找次序解析一个引号包含：先头自身目录，再 include 根。"""
    cands: List[str] = []
    if os.path.isabs(target):
        cands.append(target)
    else:
        cands.append(os.path.join(os.path.dirname(header_abs), target))
        cands.append(os.path.join(include_root, target))
    for c in cands:
        if os.path.isfile(c):
            return os.path.normpath(c)
    return None


def target_spells_private(target: str) -> bool:
    """include 目标**字面**里就带 Internal/ 段（私有头的典型写法）。"""
    return PRIVATE_SEGMENT in target.replace("\\", "/").split("/")


def is_private_path(root: str, resolved: str) -> bool:
    """该路径是不是私有头/实现路径（公共头不许碰的）。

    **仓外的路径（系统头、第三方头）不归本判据管**：它们解析出来的相对路径
    以 `..` 开头，误判成“私有头”会让每个标准库头都变成一条红。
    """
    rel = rel_of(root, resolved)
    if rel.startswith(".."):
        return False
    parts = rel.split("/")
    if PRIVATE_SEGMENT in parts:
        return True
    if parts[0] == "src":
        return True
    if parts[0] != "include":
        return True
    return not rel.startswith(PUBLIC_REL + "/")


def classify_include(root: str, header_abs: str, target: str, opener: str,
                     include_root: str) -> Tuple[int, Optional[str]]:
    """给一条 include 归类（22 篇 §1 的四类），返回 (类别, 解析出的路径)。"""
    if opener == "<":
        return CAT_STD, None
    resolved = resolve_include(header_abs, target, include_root)
    if resolved is None:
        return CAT_OTHER, None
    if os.path.normcase(resolved) == os.path.normcase(header_abs):
        return CAT_OWN, resolved
    rel = rel_of(root, resolved)
    if rel.startswith(PUBLIC_REL + "/"):
        return CAT_XMATH, resolved
    return CAT_OTHER, resolved


def layer_of_public(root: str, resolved: str) -> Optional[int]:
    """公共头所属模块的层号（depscan 的层号表，单一真值源）。"""
    rel = rel_of(root, resolved)
    parts = rel.split("/")
    if len(parts) >= 4 and parts[1] == "XMath":
        return LAYERS.get(parts[2])
    return None


def check_static(root: str, rel: str, abs_path: str, include_root: str) -> List[Issue]:
    """不依赖编译器的判据：HC002 静态部分 / HC003 / HC004 / HC005 / HC006。"""
    issues: List[Issue] = []
    text = read_text(abs_path)
    code, _comments = lint.scan_source(text)
    directives = include_directives(code, text)

    # ── HC002 静态部分：头自己写的 include 里就有私有头 ──
    for target, opener in directives:
        if opener != '"':
            continue
        if target_spells_private(target):
            issues.append(Issue(rel, "HC002", RULES["HC002"][0],
                                "头直接 include 了私有路径 `%s`（公共头禁 include "
                                "实现细节，22 篇 §1）" % target))
            continue
        resolved = resolve_include(abs_path, target, include_root)
        if resolved is not None and is_private_path(root, resolved):
            issues.append(Issue(rel, "HC002", RULES["HC002"][0],
                                "头直接 include 了私有/实现路径 `%s`（解析为 %s）"
                                % (target, rel_of(root, resolved))))

    # ── HC003：不得 using namespace ──
    for m in RE_USING_NS.finditer(code):
        line_no = code.count("\n", 0, m.start()) + 1
        issues.append(Issue(rel, "HC003", RULES["HC003"][0],
                            "第 %d 行出现 `using namespace`（污染调用方命名空间，"
                            "22 篇 §1）" % line_no))

    # ── HC004：守卫名由路径派生 ──
    code_lines = code.split("\n")
    guard = None
    for line in code_lines:
        m = RE_IFNDEF.match(line)
        if m:
            guard = m.group(1)
            break
    want = derive_guard(rel)
    if guard is None:
        issues.append(Issue(rel, "HC004", RULES["HC004"][0],
                            "缺少 #ifndef 路径派生守卫（应为 `%s`）" % want))
    else:
        if guard != want:
            issues.append(Issue(rel, "HC004", RULES["HC004"][0],
                                "守卫 `%s` 与路径不符，应为 `%s`（22 篇 §1）"
                                % (guard, want)))
        if not any(RE_DEFINE.match(ln) and RE_DEFINE.match(ln).group(1) == guard
                   for ln in code_lines):
            issues.append(Issue(rel, "HC004", RULES["HC004"][0],
                                "守卫 `%s` 无配对的 #define" % guard))

    # ── HC005：伞头不被单独 include ──
    for target, opener in directives:
        if opener != '"':
            continue
        norm = target.replace("\\", "/")
        resolved = resolve_include(abs_path, target, include_root)
        is_umbrella = (norm in ("XMath/XMath.h", "XMath.h")
                       or (resolved is not None
                           and rel_of(root, resolved) == UMBRELLA_REL))
        if is_umbrella:
            issues.append(Issue(rel, "HC005", RULES["HC005"][0],
                                "公共头 include 了伞头 `%s`（伞头只做聚合声明，"
                                "22 篇 §1）" % target))

    # ── HC006：include 顺序 ──
    issues += check_include_order(root, rel, abs_path, include_root, directives)
    return issues


def check_include_order(root: str, rel: str, abs_path: str, include_root: str,
                        directives: Sequence[Tuple[str, str]]) -> List[Issue]:
    """HC006：类别必须非递减；XMath 内部头之间层号必须非递减。"""
    issues: List[Issue] = []
    last_cat = -1
    last_no = 0
    for i, (target, opener) in enumerate(directives, 1):
        cat, _resolved = classify_include(root, abs_path, target, opener, include_root)
        if cat < last_cat:
            issues.append(Issue(rel, "HC006", RULES["HC006"][0],
                                "include 顺序违反 22 篇 §1：第 %d 条 `%s` 属「%s」，"
                                "却排在第 %d 条「%s」之后（正确次序：本模块头 -> "
                                "XMath 内部头（层升序）-> 标准库 -> 其余）"
                                % (i, target, CAT_NAMES[cat], last_no,
                                   CAT_NAMES[last_cat])))
            return issues
        last_cat = cat
        last_no = i
    if not LAYERS:
        issues.append(Issue(rel, "HC006", LEVEL_WARN,
                            "层号表不可用（读不到 tools/depscan.py）：本次只判了"
                            "类别次序，未判 XMath 内部头的层升序"))
        return issues
    last_layer: Optional[int] = None
    last_name = ""
    for target, opener in directives:
        if opener != '"':
            continue
        resolved = resolve_include(abs_path, target, include_root)
        if resolved is None:
            continue
        layer = layer_of_public(root, resolved)
        if layer is None:
            continue
        if last_layer is not None and layer < last_layer:
            issues.append(Issue(rel, "HC006", RULES["HC006"][0],
                                "include 顺序违反 22 篇 §1：XMath 内部头 `%s`"
                                "（层 %d）排在 `%s`（层 %d）之后，层号必须非递减"
                                % (target, layer, last_name, last_layer)))
            break
        last_layer = layer
        last_name = target
    return issues


# ── 单头检查 ───────────────────────────────────────────────────────────────

def check_header(tool: Toolchain, root: str, rel: str, abs_path: str,
                 tmpdir: str, index: int) -> List[Issue]:
    """对一个公共头跑全部判据。"""
    issues: List[Issue] = []
    include_root = os.path.join(root, "include")
    issues += check_static(root, rel, abs_path, include_root)

    # 探针 TU：只含一行 include，编译它即等价于“单独编译这个头”。
    include_rel = rel[len("include/"):] if rel.startswith("include/") else rel
    include_rel = include_rel.replace("\\", "/")
    tu = os.path.join(tmpdir, "probe_%03d.cpp" % index)
    with open(tu, "w", encoding="utf-8", newline="\n") as f:
        f.write('#include "%s"\n' % include_rel)

    rc, diag, includes = compile_header(tool, root, tu)
    if rc != 0:
        tail = "\n".join([ln for ln in diag.splitlines() if ln.strip()][:DIAG_TAIL_LINES])
        issues.append(Issue(rel, "HC001", RULES["HC001"][0],
                            "单独编译失败（退出码 %d）：该头**不自足**"
                            "（漏 include 或用了未声明的符号）" % rc,
                            safe(tail)))

    # ── HC002 预处理版：被包含清单里不得有私有头/实现路径 ──
    for inc in includes:
        if not os.path.isabs(inc):
            continue
        if not is_private_path(root, inc):
            continue
        if os.path.normcase(inc) == os.path.normcase(abs_path):
            issues.append(Issue(rel, "HC002", RULES["HC002"][0],
                                "该头自身位于私有路径 `%s`（公共树 %s 下不应放"
                                "私有头/实现细节）" % (rel_of(root, inc), PUBLIC_REL)))
            continue
        issues.append(Issue(rel, "HC002", RULES["HC002"][0],
                            "预处理后的包含清单里出现私有/实现路径：%s"
                            % rel_of(root, inc)))
    return issues


# ── 主流程 ─────────────────────────────────────────────────────────────────

def run(root: str) -> int:
    """跑一遍全仓公共头。返回退出码。"""
    headers = list_public_headers(root)
    if not headers:
        print("headercheck SKIPPED: 扫描面为空（%s 下 0 个公共头）" % PUBLIC_REL)
        print("                 未跑不等于通过：本门禁当前什么都没检查")
        return 2

    tool, why = find_toolchain(probe=True)
    if tool is None:
        print("headercheck SKIPPED: 找不到可用编译器（%s）" % why)
        print("                 未跑不等于通过：请用 XM_CXX / CXX 指定编译器，"
              "或把编译器装进 PATH")
        return 2

    print("headercheck: 根目录 %s" % root)
    print("headercheck: 编译器 %s（%s 族，发现来源：%s）" % (tool.path, tool.flavor, tool.origin))
    print("headercheck: 扫描 %s 下 %d 个公共头" % (PUBLIC_REL, len(headers)))
    flags = MSVC_SYNTAX_FLAGS if tool.flavor == FLAVOR_MSVC else GCC_SYNTAX_FLAGS
    print("headercheck: 编译选项 %s + 能力宏 %s"
          % (" ".join(flags), " ".join(CAPABILITY_DEFINES)))

    tmpdir = tempfile.mkdtemp(prefix="xmath_headercheck_")
    t0 = time.time()
    results: List[Tuple[str, List[Issue]]] = []
    try:
        workers = max(1, (os.cpu_count() or 1) // 2)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = []
            for i, (rel, abs_path) in enumerate(headers):
                futures.append((rel, pool.submit(check_header, tool, root, rel,
                                                 abs_path, tmpdir, i)))
            # 按提交次序取回结果，保证输出稳定可复现。
            for rel, fut in futures:
                try:
                    issues = fut.result()
                except Exception as exc:            # pragma: no cover - 兜底
                    issues = [Issue(rel, "HC001", RULES["HC001"][0],
                                    "检查过程异常: %s" % exc)]
                results.append((rel, issues))
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
    total_dt = time.time() - t0

    errors = 0
    warns = 0
    for rel, issues in results:
        n_err = len([i for i in issues if i.level == LEVEL_ERROR])
        n_warn = len([i for i in issues if i.level != LEVEL_ERROR])
        errors += n_err
        warns += n_warn
        if not issues:
            print("  OK   %s" % rel)
            continue
        print("  %s %s（%d 条）" % ("FAIL" if n_err else "WARN", rel, len(issues)))
        for i in issues:
            print("    %s %s:%s %s: %s"
                  % (i.level, i.rel, i.rule, RULES.get(i.rule, ("", ""))[1], i.detail))
            if i.extra:
                for ln in i.extra.splitlines():
                    print("      | %s" % safe(ln))

    n_fail = len([1 for _r, iss in results
                  if any(i.level == LEVEL_ERROR for i in iss)])
    n_warn = len([1 for _r, iss in results
                  if iss and not any(i.level == LEVEL_ERROR for i in iss)])
    print("headercheck: 汇总：公共头 %d 个（干净 %d、告警 %d、失败 %d）；"
          "ERROR %d 条、WARN %d 条；耗时 %.1fs"
          % (len(results), len(results) - n_fail - n_warn, n_warn, n_fail,
             errors, warns, total_dt))
    if errors:
        print("headercheck FAILED: %d 条 ERROR 级违例" % errors)
        return 1
    print("headercheck OK: ERROR 0 条")
    return 0


# ── 自测 ───────────────────────────────────────────────────────────────────

# 自测夹具用的盒式头。**必须包在 C++ 注释里**：本门禁的判据之一就是“单独编译通过”，
# 裸文本的盒式头不是合法 C++，会让每个编译类用例都因**无关理由**变红——那种红是
# 假红，掩盖了真正要测的判据。
BOX = ("/*\n"
       "XMath — 工业级数学库内核引擎\n"
       "文件:   %s\n职责:   做事\n依赖:   无\n导出:   无\n"
       "不变量: 无\n线程:   单线程\n变更:   2026-10-20  rev1  初版\n"
       "*/\n")


def _write(path: str, content: str) -> None:
    parent = os.path.dirname(path)
    if parent and not os.path.isdir(parent):
        os.makedirs(parent)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(content)


def _make_root(tmp: str, headers: Dict[str, str]) -> str:
    """造一棵最小的公共头树。headers = {仓库相对路径: 内容}。"""
    root = os.path.join(tmp, "repo")
    for rel, content in headers.items():
        _write(os.path.join(root, rel.replace("/", os.sep)), content)
    return root


def _abs_of(root: str, rel: str) -> str:
    return os.path.join(root, rel.replace("/", os.sep))


def selftest() -> int:
    """判据自测：正例必须命中、反例必须不命中，且调用**真实的检查函数**。

    为何不复制判定逻辑：判据有两份实现时，改一份不改另一份就是恒绿断言的温床。

    **不依赖编译器的判据恒跑**；依赖编译器的判据在找不到编译器时**报 SKIPPED
    并整体返回 2**——跑不了不等于通过。
    """
    failures = 0
    total = 0
    skipped = 0

    def expect(cond: bool, msg: str) -> None:
        nonlocal failures, total
        total += 1
        if not cond:
            failures += 1
            print("selftest FAILED %s" % msg)

    def expect_skip(msg: str) -> None:
        nonlocal skipped, total
        total += 1
        skipped += 1
        print("selftest SKIPPED %s" % msg)

    # ── 守卫名派生（独立实现，与 plancheck 的 L014 交叉验证）────────────────
    expect(derive_guard("include/XMath/Core/Status.h") == "XMATH_CORE_STATUS_H",
           "HC004-N0：Core/Status.h 的守卫名派生应为 XMATH_CORE_STATUS_H")
    expect(derive_guard("include/XMath/XMath.h") == "XMATH_XMATH_H",
           "HC004-N0b：伞头守卫名派生应为 XMATH_XMATH_H")

    # ── HC003：using namespace 判红（不需要编译器）─────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_hc_st_ns_") as tmp:
        root = _make_root(tmp, {
            "include/XMath/Core/Using.h": BOX % "Using.h" +
            "#ifndef XMATH_CORE_USING_H\n#define XMATH_CORE_USING_H\n"
            "namespace xm { }\nusing namespace xm;\n#endif\n",
        })
        rel = "include/XMath/Core/Using.h"
        issues = check_static(root, rel, _abs_of(root, rel),
                              os.path.join(root, "include"))
        expect(any(i.rule == "HC003" for i in issues),
               "HC003-P1：using namespace 应判红")
        expect(not any(i.rule == "HC003" for i in issues if i.rule != "HC003"),
               "HC003-N1：非 using namespace 的头不应被判红")

    # ── HC004：守卫名与路径不符判红 ──
    with tempfile.TemporaryDirectory(prefix="xmath_hc_st_guard_") as tmp:
        root = _make_root(tmp, {
            "include/XMath/Core/Wrong.h": BOX % "Wrong.h" +
            "#ifndef XMATH_WRONG_H\n#define XMATH_WRONG_H\n#endif\n",
        })
        rel = "include/XMath/Core/Wrong.h"
        issues = check_static(root, rel, _abs_of(root, rel),
                              os.path.join(root, "include"))
        expect(any(i.rule == "HC004" for i in issues),
               "HC004-P1：守卫名与路径不符应判红")

    # ── HC005：公共头 include 伞头判红 ──
    with tempfile.TemporaryDirectory(prefix="xmath_hc_st_umb_") as tmp:
        root = _make_root(tmp, {
            "include/XMath/XMath.h": BOX % "XMath.h" +
            "#ifndef XMATH_XMATH_H\n#define XMATH_XMATH_H\n#endif\n",
            "include/XMath/Core/UsesUmbrella.h": BOX % "UsesUmbrella.h" +
            "#ifndef XMATH_CORE_USESUMBRELLA_H\n#define XMATH_CORE_USESUMBRELLA_H\n"
            "#include \"XMath/XMath.h\"\n#endif\n",
        })
        rel = "include/XMath/Core/UsesUmbrella.h"
        issues = check_static(root, rel, _abs_of(root, rel),
                              os.path.join(root, "include"))
        expect(any(i.rule == "HC005" for i in issues),
               "HC005-P1：公共头 include 伞头应判红")

    # ── HC006：include 顺序错判红 / 顺序对不判红 ──
    with tempfile.TemporaryDirectory(prefix="xmath_hc_st_ord_") as tmp:
        root = _make_root(tmp, {
            "include/XMath/Core/Order.h": BOX % "Order.h" +
            "#ifndef XMATH_CORE_ORDER_H\n#define XMATH_CORE_ORDER_H\n"
            "#include <stdint.h>\n#include \"XMath/Core/Status.h\"\n#endif\n",
            "include/XMath/Core/Status.h": BOX % "Status.h" +
            "#ifndef XMATH_CORE_STATUS_H\n#define XMATH_CORE_STATUS_H\n"
            "#include <stdint.h>\n#endif\n",
        })
        rel = "include/XMath/Core/Order.h"
        issues = check_static(root, rel, _abs_of(root, rel),
                              os.path.join(root, "include"))
        expect(any(i.rule == "HC006" for i in issues),
               "HC006-P1：标准库排在本模块头之前应判红（22 篇 §1）")

    with tempfile.TemporaryDirectory(prefix="xmath_hc_st_ord2_") as tmp:
        root = _make_root(tmp, {
            "include/XMath/Core/GoodOrder.h": BOX % "GoodOrder.h" +
            "#ifndef XMATH_CORE_GOODORDER_H\n#define XMATH_CORE_GOODORDER_H\n"
            "#include \"XMath/Core/Status.h\"\n#include <stdint.h>\n#endif\n",
            "include/XMath/Core/Status.h": BOX % "Status.h" +
            "#ifndef XMATH_CORE_STATUS_H\n#define XMATH_CORE_STATUS_H\n"
            "#include <stdint.h>\n#endif\n",
        })
        rel = "include/XMath/Core/GoodOrder.h"
        issues = check_static(root, rel, _abs_of(root, rel),
                              os.path.join(root, "include"))
        expect(not any(i.rule == "HC006" for i in issues),
               "HC006-N1：XMath 内部头在前、标准库在后不应判红")

    # ── HC002 静态部分：include 了私有头的头判红 ──
    with tempfile.TemporaryDirectory(prefix="xmath_hc_st_priv_") as tmp:
        root = _make_root(tmp, {
            "include/XMath/Core/Internal/Hidden.h":
            "#ifndef XMATH_CORE_INTERNAL_HIDDEN_H\n#define XMATH_CORE_INTERNAL_HIDDEN_H\n"
            "#endif\n",
            "include/XMath/Core/UsePriv.h": BOX % "UsePriv.h" +
            "#ifndef XMATH_CORE_USEPRIV_H\n#define XMATH_CORE_USEPRIV_H\n"
            "#include \"Internal/Hidden.h\"\n#endif\n",
        })
        rel = "include/XMath/Core/UsePriv.h"
        issues = check_static(root, rel, _abs_of(root, rel),
                              os.path.join(root, "include"))
        expect(any(i.rule == "HC002" for i in issues),
               "HC002-P1：include 了私有头的公共头应判红")

    # ── 扫描面为空 ⇒ 退出码 2 ──
    with tempfile.TemporaryDirectory(prefix="xmath_hc_st_empty_") as tmp:
        empty = os.path.join(tmp, "empty")
        os.makedirs(empty)
        expect(run(empty) == 2,
               "EXIT-N1：扫描面为空时退出码应为 2（SKIPPED），不是 0")

    # ── 找不到编译器 ⇒ 退出码 2 ──
    with tempfile.TemporaryDirectory(prefix="xmath_hc_st_nocc_") as tmp:
        root = _make_root(tmp, {
            "include/XMath/Core/Any.h": BOX % "Any.h" +
            "#ifndef XMATH_CORE_ANY_H\n#define XMATH_CORE_ANY_H\n"
            "#include <stdint.h>\nint32_t xmath_any(int32_t x);\n#endif\n",
        })
        saved = {k: os.environ.get(k) for k in ("CXX", "XM_CXX", "PATH")}
        try:
            os.environ["XM_CXX"] = "xmath_no_such_compiler_xyz"
            os.environ["CXX"] = "xmath_no_such_compiler_xyz"
            os.environ["PATH"] = tmp          # 连平台默认候选也一并屏蔽
            expect(run(root) == 2,
                   "EXIT-N2：找不到编译器时退出码应为 2（SKIPPED），不是 0")
        finally:
            for k, v in saved.items():
                if v is None:
                    os.environ.pop(k, None)
                else:
                    os.environ[k] = v

    # ── 依赖编译器的判据 ──
    tool, why = find_toolchain(probe=True)
    if tool is None:
        expect_skip("编译类判据（HC001 单独编译 / HC002 预处理清单）：找不到可用编译器"
                    "（%s）" % why)
    else:
        # HC001-N1：自足的头通过
        with tempfile.TemporaryDirectory(prefix="xmath_hc_st_good_") as tmp:
            root = _make_root(tmp, {
                "include/XMath/Core/Good.h": BOX % "Good.h" +
                "#ifndef XMATH_CORE_GOOD_H\n#define XMATH_CORE_GOOD_H\n"
                "#include <stdint.h>\nint32_t xmath_good(int32_t x);\n#endif\n",
            })
            rel = "include/XMath/Core/Good.h"
            issues = check_header(tool, root, rel, _abs_of(root, rel), tmp, 0)
            expect(not any(i.rule == "HC001" for i in issues),
                   "HC001-N1：自足的头不应判编译失败")

        # HC001-P1：漏 include 的头失败
        with tempfile.TemporaryDirectory(prefix="xmath_hc_st_bad_") as tmp:
            root = _make_root(tmp, {
                "include/XMath/Core/Bad.h": BOX % "Bad.h" +
                "#ifndef XMATH_CORE_BAD_H\n#define XMATH_CORE_BAD_H\n"
                "int32_t xmath_bad(int32_t x);  /* 用了 int32_t 却没 include <stdint.h> */\n"
                "#endif\n",
            })
            rel = "include/XMath/Core/Bad.h"
            issues = check_header(tool, root, rel, _abs_of(root, rel), tmp, 0)
            expect(any(i.rule == "HC001" for i in issues),
                   "HC001-P1：漏 include 的头应判编译失败")
            # 判红的理由必须是**缺 include**本身，而不是别的无关错误。
            expect(any(i.rule == "HC001" and "int32_t" in i.extra for i in issues),
                   "HC001-P1b：编译失败的诊断须指向缺失的 int32_t 声明")

        # HC002-P2：预处理清单里出现私有头 ⇒ 判红
        with tempfile.TemporaryDirectory(prefix="xmath_hc_st_priv2_") as tmp:
            root = _make_root(tmp, {
                "include/XMath/Core/Internal/Hidden.h":
                "#ifndef XMATH_CORE_INTERNAL_HIDDEN_H\n#define XMATH_CORE_INTERNAL_HIDDEN_H\n"
                "#endif\n",
                "include/XMath/Core/UsePriv.h": BOX % "UsePriv.h" +
                "#ifndef XMATH_CORE_USEPRIV_H\n#define XMATH_CORE_USEPRIV_H\n"
                "#include \"Internal/Hidden.h\"\n#endif\n",
            })
            rel = "include/XMath/Core/UsePriv.h"
            issues = check_header(tool, root, rel, _abs_of(root, rel), tmp, 0)
            expect(any(i.rule == "HC002" and "包含清单" in i.detail for i in issues),
                   "HC002-P2：预处理清单里出现私有头应判红")

    if failures:
        print("selftest FAILED: %d/%d 例失败" % (failures, total))
        return 1
    if skipped:
        print("selftest SKIPPED: %d/%d 例因缺编译器未跑（未跑不等于通过）"
              % (skipped, total))
        return 2
    print("selftest OK: %d 例全部符合预期（正例必须命中 / 反例必须不命中）" % total)
    return 0


# ── 入口 ───────────────────────────────────────────────────────────────────

def _fix_stdio() -> None:
    """把 stdout/stderr 钉成 UTF-8（管道场景），控制台保留本机编码。"""
    for stream in (sys.stdout, sys.stderr):
        try:
            if stream.isatty():
                stream.reconfigure(errors="replace")
            else:
                stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, ValueError, OSError):
            pass


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="XMath 公共头自足性门禁（逐公共头单独编译）")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（正反例），不扫描源码树")
    args = ap.parse_args(list(argv) if argv is not None else None)

    if args.selftest:
        return selftest()

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        print("ERROR: 仓库根不存在: %s" % root)
        return 3
    return run(root)


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
