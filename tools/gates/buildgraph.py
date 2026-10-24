#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/buildgraph.py
模块:   门禁 G4（结构检查）/ 构建图（CMake 层图 + 源文件登记）
职责:   构建层的结构正确性：层序只向下、层图与 24 篇 §2 逐条一致、层目标齐备、
        层号一致、源文件逐个登记（禁 glob 的反面）、**编译期窄化防线旗串在位**
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
    **为什么要有这件门禁（2026-10-21 负责人审出的两个真缺陷，根因同一个：没有
    任何门禁覆盖「构建层（CMake）的结构」）**：其一，24 篇 §2 早已裁定 `Optim/`
    （L5）**不得**依赖 `Numeric/`（L6）——层号大 = 依赖小，L5 -> L6 是**向上
    依赖**，违反 00 篇 §3.1；那一行甚至写着「R2 修正：已删除」，但
    `cmake/XMathLayers.cmake` 里的 `target_link_libraries(xmath_optim ...)`
    一直没删 ⇒ **文档已修、实现没修**，而 `tools/depscan.py` 只看源码里的
    include 边、不看 CMake 的链接边 ⇒ 无人发现。其二，`cmake/layers/*.cmake`
    逐个登记源文件（禁 glob），但 `src/Special/**` 的实现从未登记进 L7 册 ⇒
    **实现永不编译**、功能静默缺失，直到链接期才炸（实测 undefined reference）。
    本门禁把这两类「结构正确性」变成可判红的判据。

    **层序只向下（00 篇 §3.1「层号即依赖序」）**：每条 CMake 依赖边必须满足
    层号(依赖) <= 层号(自身)，违反即判红。**横切层（Verify / Gpu）不参与本
    判定**：00 篇 §3.2 明写「横切不是底层层，层号不表达这个次序，靠链接依赖
    表达」，24 篇 §3 里 `Special/ -> Verify/` 等四条正是横切层被上层反向使用
    ⇒ 若按层号 0 把横切层拉进比较，正常边会被误判成向上依赖（假红），而假红
    会逼人放宽判据。

    **BG-FLAG：编译期「窄化防线」旗串必须在位**（2026-10-24 新增）：22 篇明文**禁
    隐式窄化**，而这条纪律**唯一的机器判据**是编译期旗串 —— 隐式 `double→int` 由
    `-Wconversion` 拦、显式 `(int)d` 由 `-Wold-style-cast` 拦（★ **两者不可互相
    替代**，实测：只挂 `-Wconversion` 时显式转换**不命中**）、符号扩展由
    `-Wsign-conversion` 拦、告警升级为错误由 `-Werror` / `/WX` 承担、MSVC 族由
    `/W4` 承担。**为什么不用消毒器兜**：实测 GCC 的 `-fsanitize=undefined` 对
    float→int 窄化插桩 **0** 个符号、且 GCC **没有** `-fsanitize=narrowing` 选项；
    Clang 的 `narrowing-conversion` / `narrowing` **均非合法拼写** ⇒ 「窄化转换臂」
    这个承诺**不可实现**（28 篇 D-74 ① ⇒ 该承诺已撤回）。
    ⇒ **没有这道判据的后果**：有人删掉某个旗串 ⇒ 本仓**静默失去**窄化防线 ⇒ 而
    **没有任何门禁会红** ⇒ 故单列一条判据。
    ★ **解析口径**：`add_compile_options(...)` 的参数**并集**（告警集被拆成
    `if(MSVC) / else()` 两块，且 GCC 那块**跨两行** ⇒ 逐行解析会漏一半）⇒
    注释**先挖空**（否则**被注释掉的**旗串会被当成在位 ⇒ 假绿）。

    **解析不出表格必须判红**：24 篇 §2 是模块依赖面的**范围唯一事实源**
    （09 篇 §3），本门禁拿它逐条核对 CMake 的边集。若解析不出行、列数不齐、
    出现无法归类的模块，就判红并说明「判据失效」，**绝不静默当作通过**——
    本仓纪律是「判据失效的默认方向是保守的一侧」（tools/plancheck.py 的镜像
    判据同款）。

    **退出码表**（与 tools/verify.py 的诊断映射三向一致）：
        0 = PASS     判据全绿
        1 = FAIL     判红（ERROR 级违例 >= 1，或判据失效）
        2 = SKIPPED  扫描面为空（未跑不等于通过，绝不等于通过）
        3 = USAGE    参数/环境错误（仓库根不存在）
依赖:   Python 3.8+（仅标准库 argparse/os/re/sys/tempfile）+ 同仓 tools/depscan.py
        （层号表，单一真值源；取不到时按最严一侧判红）
导出:   CLI：buildgraph.py --root <源码根> [--selftest]
不变量: 1) 扫描面为空时退出码为 2（未跑不等于通过）；
        2) 判据失效（取不到层号表 / 解析不出 24 篇 §2 表 / 行无法归类）一律判红；
        3) 注释掉的源文件登记**不算登记**（骨架期的 `# src/...` 行）；
        4) 横切层（Verify / Gpu）不参与层序判定；
        5) 只读：本门禁不写任何仓内文件；
        6) BG-FLAG：**顶层 CMakeLists.txt 不存在 ⇒ 判据无对象**（报「不适用」、
           **不判红**），但读数里必须写明「未跑不等于通过」；
        7) BG-FLAG：**被注释掉的** `add_compile_options` **不算在位**。
线程:   单线程（离线工具）
变更:
    2026-10-21  rev1  初版（BG-DEP-1 向上依赖 / BG-DEP-2 与 24 篇 §2 一致 /
                BG-DEP-3 层目标齐备 / BG-DEP-4 层号一致 / BG-REG 源文件登记）。
    2026-10-24  rev2  新增 **BG-FLAG**（编译期窄化防线旗串在位）—— 28 篇 D-74 ③
                的落地：22 篇「禁隐式窄化」的**唯一机器判据**是编译期旗串，
                而此前**没有任何门禁自证**它还在位 ⇒ 删掉旗串不会让任何门禁变红。
                自测用例 **+7**（25 → 32 例）：不适用 / 齐备不红 / 删
                `-Wconversion` 必红 / 删 `-Wold-style-cast` 必红 / 删 `/W4` 必红 /
                整块删 `add_compile_options` 必红 / 注释掉的旗串不算在位。
                ★ 真仓**变异证明**（隔离副本 = `git archive HEAD` + 主树 `tools/`）：
                基线绿 → 5 个变异**全部转红**且红项确实来自 BG-FLAG → 复原**回绿**
                ⇒ 判据**咬合**（12 PASS / 0 FAIL）。
==============================================================================*/
"""

import argparse
import os
import re
import sys
import tempfile
from typing import Dict, FrozenSet, Iterator, List, NamedTuple, Optional, Sequence, Set, Tuple

# dont_write_bytecode：门禁跑完不该在仓里落下 __pycache__（构建产物不入源码树）。
sys.dont_write_bytecode = True

_HERE = os.path.dirname(os.path.abspath(__file__))
_TOOLS = os.path.dirname(_HERE)
if _TOOLS not in sys.path:
    sys.path.insert(0, _TOOLS)

try:
    import depscan                                        # noqa: E402  (层号表唯一真值源)
except ImportError:                                       # pragma: no cover - 降级路径
    depscan = None                                        # type: ignore[assignment]

# 层号表：**同一个对象**，不是副本（层号只此一份，改一处即全仓生效）。
LAYERS: Dict[str, int] = depscan.LAYERS if depscan is not None else {}

# ── 退出码（与 tools/README.md §2 的统一语义一致）────────────────────────────
EXIT_PASS = 0
EXIT_FAIL = 1
EXIT_SKIP = 2
EXIT_USAGE = 3

# ── 扫描面（相对仓库根，正斜杠）────────────────────────────────────────────
LAYERS_CMAKE_REL = "cmake/XMathLayers.cmake"
LAYERS_DIR_REL = "cmake/layers"
SRC_REL = "src"
TOP_CMAKE_REL = "CMakeLists.txt"
# 24 篇是模块归属与依赖面的唯一事实源；路径与 tools/depscan.py 同（两处一致）。
DOC_REL = "txt/XMath/24_内核边界评审与模块归属.md"

CPP_EXT = ".cpp"

# ── 规则号与级别 ───────────────────────────────────────────────────────────
RULE_DEP1 = "BG-DEP-1"          # 向上依赖
RULE_DEP2 = "BG-DEP-2"          # 与 24 篇 §2 的依赖表逐条一致
RULE_DEP3 = "BG-DEP-3"          # 层目标齐备（有且仅有一个）
RULE_DEP4 = "BG-DEP-4"          # 层号一致
RULE_REG = "BG-REG"             # 源文件登记（未登记）
RULE_REG_STALE = "BG-REG-STALE"  # 源文件登记（陈旧登记：册里有、盘上无）
RULE_TOOL = "BG-TOOL"           # 工具级前置失效（取不到层号表）
RULE_FLAG = "BG-FLAG"           # 编译期窄化防线旗串（28 篇 D-74）

# ── 编译期「窄化防线」旗串（28 篇 D-74 的判据面）────────────────────────────
# 口径（负责人实测，2026-10-24，g++ 15.2.0 / clang++ 21.1.8）：
#   · **隐式** double→int  由 `-Wconversion` 拦（GCC 下即 `-Wfloat-conversion`），
#     实测报错 `-Werror=float-conversion`；
#   · **显式** `(int)d`     由 `-Wold-style-cast` 拦（实测报错 `-Werror=old-style-cast`），
#     ★ 只挂 `-Wconversion` 时**显式转换不命中** ⇒ **两个旗串不可互相替代**；
#   · 符号扩展               由 `-Wsign-conversion` 拦；
#   · 告警升级为错误         由 `-Werror`（GCC 族）/ `/WX`（MSVC 族）承担；
#   · MSVC 族               `/W4` 含转换类告警（C4244 / C4267）。
# ⇒ 22 篇「禁隐式窄化」这条纪律**唯一的机器判据**就在这六个旗串上 ⇒ 少了任一个，
#   本仓就**静默失去**该防线 ⇒ 故单列一条判据。
# ★ 为什么消毒器兜不住（实测，故本条**不是**消毒器臂）：GCC 的 `-fsanitize=undefined`
#   对 float→int 窄化插桩 0 个符号、且 GCC **没有** `-fsanitize=narrowing` 选项；
#   Clang 的 `narrowing-conversion` / `narrowing` 均非合法拼写。
REQUIRED_COMPILE_FLAGS: Tuple[str, ...] = (
    "-Wconversion",
    "-Wsign-conversion",
    "-Wold-style-cast",
    "-Werror",
    "/W4",
    "/WX",
)

LEVEL_ERROR = "ERROR"
LEVEL_WARN = "WARN"
LEVEL_INFO = "INFO"

# ── 横切层（00 篇 §3.2：横切不是底层层，层号不表达其依赖次序）────────────────
CROSS_CUTTING: FrozenSet[str] = frozenset({"Verify", "Gpu"})

# ── 数据模型 ───────────────────────────────────────────────────────────────

class Issue(NamedTuple):
    """一条判据发现。"""
    rule: str
    level: str
    rel: str
    line: int
    detail: str

    def text(self) -> str:
        return "%s:%d %s: %s" % (self.rel, self.line, self.rule, self.detail)


class LayerTarget(NamedTuple):
    """一个层目标（由 xmath_add_layer + 其册文件确定）。"""
    target: str          # 目标名（如 xmath_optim）
    layer: int           # xmath_add_layer 自称的层号
    cn: str              # 中文名
    module: str          # 模块目录名（由册文件名归一；"" = 无法归类）
    book: str            # 册文件名（如 L5_Optim.cmake）
    book_rel: str        # 册的仓内相对路径
    line: int            # xmath_add_layer 所在行


class Edge(NamedTuple):
    """一条 CMake 依赖边（target_link_libraries）。"""
    src: str             # 依赖方目标
    dst: str             # 被依赖目标
    scope: str           # PUBLIC / PRIVATE / INTERFACE
    line: int


class DocRow(NamedTuple):
    """24 篇 §2 的一行（模块的依赖面）。"""
    module: str
    deps: Tuple[str, ...]
    line: int


class ParsedCmake(NamedTuple):
    """cmake/XMathLayers.cmake 的解析结果。"""
    targets: List[LayerTarget]
    edges: List[Edge]
    problems: List[str]   # 结构层的问题（文案）


class Stats(NamedTuple):
    """报告用的读数。"""
    targets: int = 0
    edges: int = 0
    books: int = 0
    registered: int = 0
    on_disk: int = 0
    doc_modules: int = 0
    allow_rows: int = 0


# ── 通用工具 ───────────────────────────────────────────────────────────────

def read_text(path: str) -> str:
    """读文件（UTF-8，坏字节替换）。门禁不因编码问题崩掉。"""
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        return f.read()


def read_text_or_none(path: str) -> Optional[str]:
    """读文件；文件**已消失**（FileNotFoundError）时返回 None。

    为什么要有它：门禁与并行组员同时跑在同一棵树上，"列目录 -> 读文件"之间组员
    删了文件（合并、改名）⇒ 未捕获的 FileNotFoundError ⇒ **门禁崩掉**（退出码
    非 0、无任何报告）。**只吞 FileNotFoundError**：权限、编码等其它 IO 错误
    照旧抛出——吞掉它们等于把"读不到"伪装成"查过了"。
    """
    try:
        return read_text(path)
    except FileNotFoundError:
        return None


def rel_of(root: str, path: str) -> str:
    """仓库相对路径（正斜杠）。"""
    return os.path.relpath(path, root).replace("\\", "/")


def safe(text: str) -> str:
    """把文本消毒到当前 stdout 编码可打印——**门禁绝不能因为打印而崩**。"""
    enc = getattr(sys.stdout, "encoding", None) or "utf-8"
    try:
        text.encode(enc)
        return text
    except (UnicodeEncodeError, LookupError):
        return text.encode(enc, errors="replace").decode(enc, errors="replace")


def write_text(path: str, content: str) -> None:
    """写文件（UTF-8 / LF）。**只用于自测的临时树**，绝不写仓内文件。"""
    parent = os.path.dirname(path)
    if parent and not os.path.isdir(parent):
        os.makedirs(parent)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(content)


# ── CMake 文本解析（够用即可：命令 + 参数 + 注释剥离）────────────────────────

def strip_cmake_comments(text: str) -> str:
    """把 CMake 注释挖空（**保留换行与列位置**，行号不变）。

    为什么必须挖：骨架期的册文件里全是 `# src/Special/Gamma.cpp` 这种注释掉的
    登记行——它们是"还没实现"，不是"已登记"。不挖掉就等于把注释当登记。
    """
    out: List[str] = []
    i = 0
    n = len(text)
    in_str = False
    while i < n:
        ch = text[i]
        if in_str:
            if ch == "\\" and i + 1 < n:
                out.append(text[i:i + 2])
                i += 2
                continue
            if ch == '"':
                in_str = False
            out.append(ch)
            i += 1
            continue
        if ch == '"':
            in_str = True
            out.append(ch)
            i += 1
            continue
        if ch == "#":
            j = text.find("\n", i)
            if j < 0:
                j = n
            out.append(" " * (j - i))
            i = j
            continue
        out.append(ch)
        i += 1
    return "".join(out)


def match_paren(text: str, open_idx: int) -> Optional[int]:
    """返回与 text[open_idx] == '(' 配对的 ')' 下标；不成对返回 None。

    字符串里的括号不算（CMake 允许 `"a)b"`）。
    """
    depth = 0
    i = open_idx
    n = len(text)
    in_str = False
    while i < n:
        ch = text[i]
        if in_str:
            if ch == "\\":
                i += 2
                continue
            if ch == '"':
                in_str = False
            i += 1
            continue
        if ch == '"':
            in_str = True
            i += 1
            continue
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
            if depth == 0:
                return i
        i += 1
    return None


def iter_commands(text: str) -> Iterator[Tuple[str, str, int]]:
    """产出 (命令名, 参数原文, 行号)。

    只认 `名字(` 开头的调用；命令名取标识符。参数原文保留引号原样，由
    split_args 拆。
    """
    i = 0
    n = len(text)
    in_str = False
    while i < n:
        ch = text[i]
        if in_str:
            if ch == "\\":
                i += 2
                continue
            if ch == '"':
                in_str = False
            i += 1
            continue
        if ch == '"':
            in_str = True
            i += 1
            continue
        if ch.isalpha() or ch == "_":
            j = i
            while j < n and (text[j].isalnum() or text[j] == "_"):
                j += 1
            k = j
            while k < n and text[k] in " \t":
                k += 1
            if k < n and text[k] == "(":
                end = match_paren(text, k)
                if end is not None:
                    yield (text[i:j], text[k + 1:end], text.count("\n", 0, i) + 1)
                    i = end + 1
                    continue
            i = j
            continue
        i += 1


def split_args(args: str) -> List[str]:
    """按空白拆参数（双引号内的空白算一个参数的一部分）。"""
    out: List[str] = []
    cur: List[str] = []
    in_str = False
    i = 0
    n = len(args)
    while i < n:
        ch = args[i]
        if in_str:
            if ch == "\\" and i + 1 < n:
                cur.append(args[i + 1])
                i += 2
                continue
            if ch == '"':
                in_str = False
                i += 1
                continue
            cur.append(ch)
            i += 1
            continue
        if ch == '"':
            in_str = True
            i += 1
            continue
        if ch in " \t\r\n":
            if cur:
                out.append("".join(cur))
                cur = []
            i += 1
            continue
        cur.append(ch)
        i += 1
    if cur:
        out.append("".join(cur))
    return out


# ── 层图解析 ───────────────────────────────────────────────────────────────

def module_from_book(stem: str) -> Optional[str]:
    """册文件名（去扩展名）-> 模块目录名。

    口径（任务书）：`L0_Core` / `L1_NumberTheory` / `L7_Special` ⇒ 去掉 `L<数字>_`
    之后的部分；`LVerify` / `LGPU` ⇒ 去掉开头的 `L`。取**大小写不敏感**匹配
    层号表的模块名（`LGPU` -> `Gpu`），匹配不上返回 None（交由调用方判红）。
    """
    s = stem
    if s[:1] == "L":
        s = s[1:]
    m = re.match(r"^(\d+)[_]?(.*)$", s)
    cand = m.group(2) if (m is not None and m.group(2)) else s
    for key in LAYERS:
        if key.lower() == cand.lower():
            return key
    return None


def parse_layers_cmake(root: str) -> ParsedCmake:
    """解析 cmake/XMathLayers.cmake：层目标、册绑定、依赖边。

    配对口径：`xmath_add_layer(<目标> <层号> "<中文名>")` 之后的**下一个**层册
    `include(...)` 属于该目标（当前仓的写法是"建目标 -> 引入本层册"）。
    配不上就是结构缺陷 ⇒ 记进 problems（由 BG-DEP-3 判红）。
    """
    path = os.path.join(root, LAYERS_CMAKE_REL.replace("/", os.sep))
    text = read_text_or_none(path)
    if text is None:
        return ParsedCmake([], [], ["未找到 %s" % LAYERS_CMAKE_REL])
    code = strip_cmake_comments(text)
    targets: List[LayerTarget] = []
    edges: List[Edge] = []
    problems: List[str] = []
    pending: Optional[Tuple[str, int, str, int]] = None
    for (name, args, line) in iter_commands(code):
        if name == "xmath_add_layer":
            parts = split_args(args)
            if len(parts) < 2:
                problems.append("%s:%d `xmath_add_layer` 参数不足（无法解析目标与层号）"
                                % (LAYERS_CMAKE_REL, line))
                continue
            try:
                layer = int(parts[1])
            except ValueError:
                problems.append("%s:%d 目标 `%s` 的层号 `%s` 不是整数"
                                % (LAYERS_CMAKE_REL, line, parts[0], parts[1]))
                continue
            cn = parts[2] if len(parts) > 2 else ""
            if pending is not None:
                problems.append("%s:%d 目标 `%s` 之前的目标 `%s` 没有对应的层册文件"
                                % (LAYERS_CMAKE_REL, line, parts[0], pending[0]))
            pending = (parts[0], layer, cn, line)
        elif name == "include":
            parts = split_args(args)
            if not parts:
                continue
            m = re.search(r"/cmake/layers/([A-Za-z0-9_]+)\.cmake\s*$", parts[0])
            if m is None:
                continue                       # 不是层册的 include（如别处的头文件）
            book = m.group(1) + ".cmake"
            if pending is None:
                problems.append("%s:%d 层册 `%s` 没有对应的层目标"
                                "（xmath_add_layer 之后必须引入本层册）"
                                % (LAYERS_CMAKE_REL, line, book))
                continue
            tgt, layer, cn, tline = pending
            pending = None
            module = module_from_book(os.path.splitext(book)[0])
            targets.append(LayerTarget(tgt, layer, cn, module or "", book,
                                       "%s/%s" % (LAYERS_DIR_REL, book), tline))
        elif name == "target_link_libraries":
            parts = split_args(args)
            if not parts:
                continue
            scope = ""
            for p in parts[1:]:
                if p.upper() in ("PUBLIC", "PRIVATE", "INTERFACE"):
                    scope = p.upper()
                    continue
                edges.append(Edge(parts[0], p, scope, line))
    if pending is not None:
        problems.append("%s:%d 目标 `%s` 没有对应的层册文件（include）"
                        % (LAYERS_CMAKE_REL, pending[3], pending[0]))
    return ParsedCmake(targets, edges, problems)


def collect_src_cpp(root: str) -> Dict[str, List[str]]:
    """按模块分组的在盘 .cpp（模块名 = `src/` 下的第一段目录）。"""
    out: Dict[str, List[str]] = {}
    base = os.path.join(root, SRC_REL.replace("/", os.sep))
    if not os.path.isdir(base):
        return out
    for dirpath, dirs, files in os.walk(base):
        dirs.sort()
        for name in sorted(files):
            if not name.endswith(CPP_EXT):
                continue
            full = os.path.join(dirpath, name)
            rel = rel_of(root, full)
            parts = rel.split("/")
            if len(parts) < 3:
                continue                    # src/ 根下的散文件：无归属（depscan 管）
            out.setdefault(parts[1], []).append(rel)
    return out


def module_of_src_path(rel: str) -> Optional[str]:
    """`src/<Mod>/...` -> 模块名；无归属返回 None。"""
    parts = rel.replace("\\", "/").split("/")
    if len(parts) >= 3 and parts[0] == SRC_REL:
        return parts[1]
    return None


def parse_book_sources(text: str) -> Tuple[List[str], List[str]]:
    """解析层册里的源文件登记清单，返回 (登记路径, 问题清单)。

    只认**未注释**的 `set(XM_SRC_...)` 清单项；注释掉的行在
    strip_cmake_comments 阶段就被挖掉了（骨架期的 `# src/...` 不算登记）。
    清单项里出现变量引用（`${...}`）⇒ 无法静态解析 ⇒ 判据失效（保守一侧）。
    """
    code = strip_cmake_comments(text)
    out: List[str] = []
    problems: List[str] = []
    for (name, args, _line) in iter_commands(code):
        if name != "set":
            continue
        parts = split_args(args)
        if not parts:
            continue
        var = parts[0]
        if not var.upper().startswith("XM_SRC"):
            continue
        for tok in parts[1:]:
            if tok.startswith("${"):
                problems.append("登记清单 `%s` 引用了变量 `%s`，无法静态解析登记项"
                                % (var, tok))
                continue
            if "/" not in tok:
                continue                    # 不是路径
            out.append(tok.replace("\\", "/"))
    return out, problems


# ── 24 篇文档解析（§2 依赖表 / §3 例外表）──────────────────────────────────

RE_BACKTICK = re.compile(r"`([^`]+)`")
RE_HEADING = re.compile(r"^#{2,3}\s", re.M)


def backtick_tokens(cell: str) -> List[str]:
    """取单元格里的反引号内容（`**` 粗体标记在反引号外，天然被剥掉）。"""
    return [t.strip() for t in RE_BACKTICK.findall(cell)]


def is_separator(cells: Sequence[str]) -> bool:
    """是否为 markdown 表格的分隔行（`|---|---|`）。"""
    if not cells:
        return False
    return all(re.match(r"^:?-{2,}:?$", c.strip()) for c in cells)


def section_body(text: str, num: int) -> Optional[str]:
    """取 `## <num>.` 段的内容（到下一个 `##` 或 `###` 为止）。

    为什么到 `###` 为止：§2 下面挂着 `### 2.1 争议项的处置`，那张表是**三列**
    的，与 §2 的五列表结构不同 ⇒ 必须切掉，否则会被当成"列数不齐"而误判红。
    """
    m = re.search(r"^##\s*%d[.、]\s" % num, text, re.M)
    if m is None:
        return None
    rest = text[m.end():]
    nxt = RE_HEADING.search(rest)
    return rest[:nxt.start()] if nxt else rest


def table_rows(body: str) -> List[Tuple[int, List[str]]]:
    """取段落里的 markdown 表格行 [(行号, 单元格列表)]。"""
    out: List[Tuple[int, List[str]]] = []
    for i, line in enumerate(body.split("\n"), 1):
        s = line.strip()
        if not s.startswith("|"):
            continue
        cells = [c.strip() for c in s.strip("|").split("|")]
        out.append((i, cells))
    return out


def find_header(rows: Sequence[Tuple[int, List[str]]],
                keys: Sequence[str]) -> Optional[Tuple[int, List[str]]]:
    """找表头行（含全部关键字的那个行）。"""
    for row in rows:
        joined = "".join(row[1])
        if all(k in joined for k in keys):
            return row
    return None


def parse_doc_deps(root: str) -> Tuple[Optional[Dict[str, DocRow]], List[str]]:
    """解析 24 篇 §2 的依赖表，返回 (模块 -> 依赖行, 问题清单)。

    **问题清单非空 ⇒ 判据失效**（解析不出行 / 列数不齐 / 无法归类的模块）。
    """
    text = read_text_or_none(os.path.join(root, DOC_REL.replace("/", os.sep)))
    if text is None:
        return None, ["未找到 %s（§2 是模块依赖面的范围唯一事实源）" % DOC_REL]
    body = section_body(text, 2)
    if body is None:
        return None, ["%s 未找到 §2 模块归属裁定表" % DOC_REL]
    rows = table_rows(body)
    if not rows:
        return None, ["%s 的 §2 段里没有表格" % DOC_REL]
    header = find_header(rows, ("模块", "依赖面"))
    if header is None:
        return None, ["%s 的 §2 表头无法识别（须含「模块」与「依赖面」两列）" % DOC_REL]
    cells = header[1]
    col_mod = col_dep = -1
    for i, c in enumerate(cells):
        if col_mod < 0 and "模块" in c:
            col_mod = i
        if col_dep < 0 and "依赖面" in c:
            col_dep = i
    if col_mod < 0 or col_dep < 0:
        return None, ["%s 的 §2 表头缺「模块」或「依赖面」列" % DOC_REL]
    ncols = len(cells)
    out: Dict[str, DocRow] = {}
    problems: List[str] = []
    started = False
    for (lineno, row) in rows:
        if row is cells:
            started = True
            continue
        if not started:
            continue
        if is_separator(row):
            continue
        if len(row) != ncols:
            problems.append("§2 表格列数不齐（表头 %d 列，本行 %d 列）：%s"
                            % (ncols, len(row), " | ".join(row)[:80]))
            continue
        mods = backtick_tokens(row[col_mod])
        if not mods:
            problems.append("§2 行的模块列无法归类：%s" % row[col_mod][:60])
            continue
        mod = mods[0].strip("/")
        if mod not in LAYERS:
            problems.append("§2 行的模块 `%s` 未登记层号表（无法归类）" % mod)
            continue
        dep_cell = row[col_dep]
        toks = backtick_tokens(dep_cell)
        if not toks and not dep_cell.startswith("无"):
            problems.append("§2 行的依赖列既无反引号路径也不是「无」：%s" % dep_cell[:60])
            continue
        deps: List[str] = []
        for tok in toks:
            dm = tok.strip("/").split("/")[0]
            if dm not in LAYERS:
                problems.append("§2 行的依赖 `%s` 不是已登记模块（无法归类）" % tok)
                continue
            if dm not in deps:
                deps.append(dm)
        out[mod] = DocRow(mod, tuple(deps), lineno)
    if problems:
        return None, problems
    if not out:
        return None, ["%s 的 §2 表未解析出任何模块行" % DOC_REL]
    return out, []


def parse_doc_allow(root: str) -> Tuple[Optional[Dict[str, Set[str]]], List[str]]:
    """解析 24 篇 §3 的在册例外表，返回 (模块 -> 允许的额外依赖模块, 问题清单)。

    **allow 与 deny 的机械判据**（与 tools/plancheck.py 同口径）：「到」列**带
    反引号**者 = allow（允许的向下跨层依赖，"到"是模块或模块内路径）；**不带
    反引号**者 = deny（登记为"不依赖"的禁止对，"到"是括注说明）⇒ deny 不参与
    本门禁的"额外依赖"白名单（它禁的是依赖，不是允许）。
    """
    text = read_text_or_none(os.path.join(root, DOC_REL.replace("/", os.sep)))
    if text is None:
        return None, ["未找到 %s" % DOC_REL]
    body = section_body(text, 3)
    if body is None:
        return None, ["%s 未找到 §3 在册例外表" % DOC_REL]
    rows = table_rows(body)
    if not rows:
        return None, ["%s 的 §3 段里没有表格" % DOC_REL]
    header = find_header(rows, ("从", "到"))
    if header is None:
        return None, ["%s 的 §3 表头无法识别（须含「从」「到」两列）" % DOC_REL]
    cells = header[1]
    col_from = col_to = col_state = -1
    for i, c in enumerate(cells):
        if col_from < 0 and "从" in c:
            col_from = i
        if col_to < 0 and "到" in c:
            col_to = i
        if col_state < 0 and "状态" in c:
            col_state = i
    if col_from < 0 or col_to < 0:
        return None, ["%s 的 §3 表头缺「从」或「到」列" % DOC_REL]
    ncols = len(cells)
    out: Dict[str, Set[str]] = {}
    problems: List[str] = []
    started = False
    for (_lineno, row) in rows:
        if row is cells:
            started = True
            continue
        if not started:
            continue
        if is_separator(row):
            continue
        if len(row) != ncols:
            problems.append("§3 表格列数不齐（表头 %d 列，本行 %d 列）：%s"
                            % (ncols, len(row), " | ".join(row)[:80]))
            continue
        if col_state >= 0 and "已登记" not in row[col_state]:
            continue                        # 只认状态为"已登记"的行
        frms = backtick_tokens(row[col_from])
        if not frms:
            problems.append("§3 行的「从」列无法归类：%s" % row[col_from][:60])
            continue
        frm = frms[0].strip("/")
        if frm not in LAYERS:
            problems.append("§3 行的「从」列模块 `%s` 未登记层号表（无法归类）" % frm)
            continue
        tos = backtick_tokens(row[col_to])
        if not tos:
            continue                        # deny 条目（括注说明），不参与白名单
        to = tos[0].strip("/")
        dm = to.split("/")[0]
        if dm not in LAYERS:
            problems.append("§3 行的「到」列 `%s` 不是已登记模块（无法归类）" % to)
            continue
        if dm == frm:
            continue                        # 层内自由（§3 的同层条目）
        out.setdefault(frm, set()).add(dm)
    if problems:
        return None, problems
    return out, []


# ── 判据基元（变异测试的落点：每条判据一个单行函数）────────────────────────

def dep1_is_upward(src_layer: int, dst_layer: int) -> bool:
    """层序比较：依赖的层号大于自身的层号即为**向上依赖**（违反 00 篇 §3.1）。"""
    return dst_layer > src_layer


def dep2_missing_edge(doc_deps: Set[str], cmake_deps: Set[str]) -> Set[str]:
    """§2 规定有、CMake 里没有的依赖边（少一条）。"""
    return doc_deps - cmake_deps


def dep2_extra_edge(doc_deps: Set[str], cmake_deps: Set[str],
                    allowed: Set[str]) -> Set[str]:
    """CMake 里有、§2 没登记（且不在 §3 例外白名单里）的依赖边（多一条）。"""
    return cmake_deps - doc_deps - allowed


def dep2_allowed_extra(module: str, allow: Dict[str, Set[str]]) -> Set[str]:
    """§3 例外表给该模块额外允许的依赖模块集合。"""
    return set(allow.get(module, set()))


def dep3_target_ok(count: int) -> bool:
    """层目标齐备：有且仅有一个构建目标。"""
    return count == 1


def dep4_layer_ok(declared: int, truth: int) -> bool:
    """层号一致：构建自称的层号必须等于层号表里的层号。"""
    return declared == truth


def reg_unregistered(on_disk: Set[str], registered: Set[str]) -> Set[str]:
    """在盘但未登记的源文件（未登记 ⇒ 实现永不编译 ⇒ 功能静默缺失）。"""
    return on_disk - registered


def reg_stale(registered: Set[str], on_disk_all: Set[str]) -> Set[str]:
    """登记了但盘上不存在的源文件（陈旧登记）。"""
    return registered - on_disk_all


def cross_cutting_participates(module: str) -> bool:
    """该模块是否参与层序判定（横切层不参与：00 篇 §3.2）。"""
    return module not in CROSS_CUTTING


def deny_reason(frm: str, to: str) -> str:
    """24 篇 §3 / depscan 白名单里登记为「不依赖」的对，及其理由。"""
    if depscan is None:
        return ""
    for entry in depscan.CROSS_LAYER_REGISTER:
        if entry.kind == "deny" and entry.frm == frm and entry.to == to:
            return entry.reason
    return ""


# ── 主判据 ─────────────────────────────────────────────────────────────────

def parse_compile_options(cmake_text: str) -> Set[str]:
    """取 CMake 文本里全部 `add_compile_options(...)` 的参数**并集**。

    ★ 为什么要「并集」而不是「逐块」：顶层 CMakeLists.txt 的告警集被拆成
    `if(MSVC) ... else() ...` 两块，且 **GCC 那块的旗串跨两行**（第二行以
    `-Wsign-conversion` 起）⇒ 逐行解析会漏掉一半 ⇒ 必须按「命令的完整括号
    范围」取（`iter_commands` 用 `match_paren` 处理跨行调用）。

    ★ 注释必须先挖空：`strip_cmake_comments` 保留换行与列位置（行号不变），
    否则**被注释掉的** `add_compile_options` 会被当成生效旗串（假绿）。
    """
    opts: Set[str] = set()
    for cmd, args, _line in iter_commands(strip_cmake_comments(cmake_text)):
        if cmd != "add_compile_options":
            continue
        opts.update(split_args(args))
    return opts


def missing_compile_flags(cmake_text: str) -> List[str]:
    """返回 REQUIRED_COMPILE_FLAGS 里**不在**该 CMake 文本中的旗串（保持声明顺序）。"""
    present = parse_compile_options(cmake_text)
    return [f for f in REQUIRED_COMPILE_FLAGS if f not in present]


def adjudicate(root: str, cm: ParsedCmake) -> Tuple[List[Issue], List[str], Stats]:
    """跑全部判据，返回 (违例, 读数说明, 统计)。"""
    issues: List[Issue] = []
    notes: List[str] = []

    if not LAYERS:
        issues.append(Issue(RULE_TOOL, LEVEL_ERROR, "tools/depscan.py", 1,
                            "判据失效：取不到层号表（tools/depscan.py 的 LAYERS）"
                            "——BG-DEP-1/2/3/4 未运行，未跑不等于通过"))
        return issues, notes, Stats()

    targets = cm.targets
    edges = cm.edges
    for p in cm.problems:
        issues.append(Issue(RULE_DEP3, LEVEL_ERROR, LAYERS_CMAKE_REL, 1,
                            "构建层结构问题：%s" % p))

    # 目标 -> 模块
    target_module: Dict[str, str] = {}
    by_module: Dict[str, List[LayerTarget]] = {}
    for t in targets:
        if not t.module:
            issues.append(Issue(RULE_DEP3, LEVEL_ERROR, LAYERS_CMAKE_REL, t.line,
                                "目标 `%s` 的层册 `%s` 无法归类到已登记模块"
                                "（模块名 = 册名里 L<数字>_ 之后的部分）"
                                % (t.target, t.book)))
            continue
        target_module[t.target] = t.module
        by_module.setdefault(t.module, []).append(t)

    # ── BG-DEP-3：层目标齐备 ───────────────────────────────────────────────
    missing_targets = 0
    multi_targets = 0
    for mod in sorted(LAYERS):
        ts = by_module.get(mod, [])
        if dep3_target_ok(len(ts)):
            continue
        if not ts:
            missing_targets += 1
            issues.append(Issue(RULE_DEP3, LEVEL_ERROR, LAYERS_CMAKE_REL, 1,
                                "模块 `%s` 没有任何构建目标（文档说 12 层、构建少一层："
                                "它没出现在 %s 的层目标列表里）"
                                % (mod, LAYERS_CMAKE_REL)))
        else:
            multi_targets += 1
            issues.append(Issue(RULE_DEP3, LEVEL_ERROR, LAYERS_CMAKE_REL, ts[0].line,
                                "模块 `%s` 有多个构建目标（%s）：有且仅有一个"
                                % (mod, "、".join(t.target for t in ts))))

    # ── BG-DEP-4：层号一致 ─────────────────────────────────────────────────
    bad_layers = 0
    for mod in sorted(by_module):
        truth = LAYERS.get(mod)
        if truth is None:
            continue
        for t in by_module[mod]:
            if dep4_layer_ok(t.layer, truth):
                continue
            bad_layers += 1
            issues.append(Issue(RULE_DEP4, LEVEL_ERROR, LAYERS_CMAKE_REL, t.line,
                                "目标 `%s` 自称层号 %d，与层号表里 `%s` = %d 不一致"
                                "（构建与源码扫描两套判据会各说各话）"
                                % (t.target, t.layer, mod, truth)))

    # ── BG-DEP-1：向上依赖 ─────────────────────────────────────────────────
    upward = 0
    cross_skipped = 0
    for e in edges:
        if e.src not in target_module:
            issues.append(Issue(RULE_DEP1, LEVEL_ERROR, LAYERS_CMAKE_REL, e.line,
                                "依赖边来自未登记的层目标 `%s`" % e.src))
            continue
        if e.dst not in target_module:
            if e.dst.startswith("xmath_"):
                issues.append(Issue(RULE_DEP1, LEVEL_ERROR, LAYERS_CMAKE_REL, e.line,
                                    "依赖目标 `%s` 不是层目标（无法裁定层序）" % e.dst))
            continue
        smod = target_module[e.src]
        dmod = target_module[e.dst]
        if not cross_cutting_participates(smod) or not cross_cutting_participates(dmod):
            cross_skipped += 1
            continue
        if not dep1_is_upward(LAYERS[smod], LAYERS[dmod]):
            continue
        upward += 1
        detail = ("模块 `%s`（层 %d）依赖 `%s`（层 %d）：依赖只向下"
                  "（00 篇 §3.1：L(n) 可依赖 L(m)，m <= n）"
                  % (smod, LAYERS[smod], dmod, LAYERS[dmod]))
        reason = deny_reason(smod, dmod)
        if reason:
            detail += "；24 篇 §3 登记为「不依赖」：%s" % reason
        issues.append(Issue(RULE_DEP1, LEVEL_ERROR, LAYERS_CMAKE_REL, e.line, detail))

    # ── BG-DEP-2：与 24 篇 §2 的依赖表逐条一致 ─────────────────────────────
    rows2, problems2 = parse_doc_deps(root)
    rows3, problems3 = parse_doc_allow(root)
    doc_modules = 0
    allow_rows = 0
    missing_edges = 0
    extra_edges = 0
    if problems2 or problems3:
        for p in problems2:
            issues.append(Issue(RULE_DEP2, LEVEL_ERROR, DOC_REL, 1,
                                "判据失效：%s（本门禁逐条核对 §2 依赖表，"
                                "核对不了就不能算通过）" % p))
        for p in problems3:
            issues.append(Issue(RULE_DEP2, LEVEL_ERROR, DOC_REL, 1,
                                "判据失效：%s（§3 例外表是「多一条依赖」的豁免来源，"
                                "读不到就不能核对）" % p))
    else:
        doc_modules = len(rows2 or {})
        allow_rows = sum(len(v) for v in (rows3 or {}).values())
        for mod in sorted(LAYERS):
            if rows2 is not None and mod not in rows2:
                issues.append(Issue(RULE_DEP2, LEVEL_ERROR, DOC_REL, 1,
                                    "24 篇 §2 的依赖表没有模块 `%s` 的行"
                                    "（§2 是模块依赖面的范围唯一事实源，"
                                    "范围缺失就无法逐条核对）" % mod))
        for mod in sorted(rows2 or {}):
            ts = by_module.get(mod, [])
            if len(ts) != 1:
                continue                    # 目标不唯一 => BG-DEP-3 判红，此处跳过
            t = ts[0]
            cmake_deps: Set[str] = set()
            for e in edges:
                if e.src != t.target:
                    continue
                dmod = target_module.get(e.dst)
                if dmod is None:
                    continue                # 未知目标由 BG-DEP-1 报
                cmake_deps.add(dmod)
            doc_deps = set(rows2[mod].deps)
            allowed = dep2_allowed_extra(mod, rows3 or {})
            for d in sorted(dep2_missing_edge(doc_deps, cmake_deps)):
                missing_edges += 1
                issues.append(Issue(RULE_DEP2, LEVEL_ERROR, DOC_REL, rows2[mod].line,
                                    "24 篇 §2 规定 `%s/` 依赖 `%s/`，但 CMake 里没有这条边"
                                    "（构建层比设计稿少一条）" % (mod, d)))
            for d in sorted(dep2_extra_edge(doc_deps, cmake_deps, allowed)):
                extra_edges += 1
                issues.append(Issue(RULE_DEP2, LEVEL_ERROR, LAYERS_CMAKE_REL, 1,
                                    "CMake 里 `%s/` 依赖 `%s/`，24 篇 §2 的依赖表"
                                    "没有登记（构建层比设计稿多一条）" % (mod, d)))

    # ── BG-REG：源文件登记（禁 glob 的反面）────────────────────────────────
    cpp_by_module = collect_src_cpp(root)
    all_cpp: Set[str] = set()
    for files in cpp_by_module.values():
        all_cpp.update(files)
    unregistered_total = 0
    stale_total = 0
    registered_total = 0
    for mod in sorted(by_module):
        ts = by_module[mod]
        if len(ts) != 1:
            continue
        t = ts[0]
        book_path = os.path.join(root, t.book_rel.replace("/", os.sep))
        btext = read_text_or_none(book_path)
        if btext is None:
            issues.append(Issue(RULE_REG, LEVEL_ERROR, t.book_rel, 1,
                                "层册文件不存在（该层源文件无处登记 "
                                "=> 实现永不编译）"))
            continue
        registered_list, problems = parse_book_sources(btext)
        for p in problems:
            issues.append(Issue(RULE_REG, LEVEL_ERROR, t.book_rel, 1,
                                "判据失效：%s" % p))
        registered = set(registered_list)
        registered_total += len(registered)
        on_disk = set(cpp_by_module.get(mod, []))
        for src in sorted(reg_unregistered(on_disk, registered)):
            unregistered_total += 1
            issues.append(Issue(RULE_REG, LEVEL_ERROR, src, 1,
                                "`%s` 未登记进本层册 %s（禁 glob => 必须逐个登记；"
                                "未登记的实现永不编译 => 功能静默缺失）"
                                % (src, t.book)))
        for src in sorted(reg_stale(registered, all_cpp)):
            stale_total += 1
            issues.append(Issue(RULE_REG_STALE, LEVEL_ERROR, t.book_rel, 1,
                                "层册登记了 `%s`，但盘上不存在该文件（陈旧登记）" % src))
        for src in sorted(registered):
            owner = module_of_src_path(src)
            if owner is not None and owner != mod:
                issues.append(Issue(RULE_REG, LEVEL_ERROR, src, 1,
                                    "`%s` 登记在 %s（模块 `%s`）里，但它属于模块 `%s`"
                                    "（应登记进该模块自己的册，否则会被编译两次）"
                                    % (src, t.book, mod, owner)))

    notes.append("BG-DEP-1：检查 %d 条依赖边，向上 %d 条，横切层相关 %d 条不参与判定"
                 % (len(edges), upward, cross_skipped))
    notes.append("BG-DEP-2：§2 模块 %d 行 / §3 在册例外 %d 条（allow）；少 %d 条、多 %d 条"
                 % (doc_modules, allow_rows, missing_edges, extra_edges))
    notes.append("BG-DEP-3：层号表 %d 个模块；缺目标 %d 个、多目标 %d 个"
                 % (len(LAYERS), missing_targets, multi_targets))
    notes.append("BG-DEP-4：检查 %d 个层目标，层号不一致 %d 个"
                 % (len(targets), bad_layers))
    notes.append("BG-REG：在盘 .cpp %d 个 / 册内登记 %d 个；未登记 %d 个、陈旧 %d 个"
                 % (len(all_cpp), registered_total, unregistered_total, stale_total))

    # ── BG-FLAG：编译期窄化防线旗串（28 篇 D-74）────────────────────────────
    # 口径：**顶层 CMakeLists.txt 不存在 ⇒ 判据无对象**（自测夹具树就是这种形态）
    # ⇒ 报「不适用」而**不判红**；但**「未跑不等于通过」**要在读数里写明。
    top_cmake = os.path.join(root, TOP_CMAKE_REL)
    if os.path.isfile(top_cmake):
        missing = missing_compile_flags(read_text(top_cmake))
        for flag in missing:
            issues.append(Issue(
                RULE_FLAG, LEVEL_ERROR, TOP_CMAKE_REL, 1,
                "编译期窄化防线旗串 `%s` 不在顶层 %s 的 `add_compile_options` 里 "
                "⇒ 22 篇「禁隐式窄化」这条纪律**静默失去机器判据**"
                "（实测口径见 28 篇 D-74 ②：隐式窄化靠 `-Wconversion`、"
                "显式窄化靠 `-Wold-style-cast`，**两者不可互相替代**；"
                "消毒器兜不住：GCC/Clang 的 UBSan 对 float→int 窄化插桩 0 个符号）"
                % (flag, TOP_CMAKE_REL)))
        notes.append("BG-FLAG：编译期窄化防线旗串在位 %d/%d（缺 %d 个）"
                     % (len(REQUIRED_COMPILE_FLAGS) - len(missing),
                        len(REQUIRED_COMPILE_FLAGS), len(missing)))
    else:
        notes.append("BG-FLAG：**不适用**（本树没有顶层 %s ⇒ 判据无对象；"
                     "未跑不等于通过）" % TOP_CMAKE_REL)

    stats = Stats(targets=len(targets), edges=len(edges), books=len(by_module),
                  registered=registered_total,
                  on_disk=len(all_cpp), doc_modules=doc_modules,
                  allow_rows=allow_rows)
    return issues, notes, stats


# ── 报告 ───────────────────────────────────────────────────────────────────

def report(issues: Sequence[Issue], notes: Sequence[str], stats: Stats) -> None:
    """打印报告（读数 + 违例 + 结论）。"""
    print(safe("buildgraph: 扫描 %s（层目标 %d 个 / 依赖边 %d 条）"
               % (LAYERS_CMAKE_REL, stats.targets, stats.edges)))
    print(safe("              %s（册 %d 本 / 登记源文件 %d 个 / 在盘 .cpp %d 个）"
               % (LAYERS_DIR_REL, stats.books, stats.registered, stats.on_disk)))
    print(safe("              %s（§2 模块 %d 行 / §3 在册例外 %d 条）"
               % (DOC_REL, stats.doc_modules, stats.allow_rows)))
    for note in notes:
        print(safe("buildgraph: %s" % note))
    for iss in issues:
        print(safe("%s %s" % (iss.level, iss.text())))
    n_err = len([i for i in issues if i.level == LEVEL_ERROR])
    if n_err:
        print(safe("buildgraph FAILED: %d 条 ERROR 级违例" % n_err))
    else:
        print(safe("buildgraph OK: ERROR 0 条"))


def run(root: str, quiet: bool = False) -> int:
    """跑一遍全仓。返回退出码（0 通过 / 1 判红 / 2 跳过 / 3 参数错误）。"""
    cm_path = os.path.join(root, LAYERS_CMAKE_REL.replace("/", os.sep))
    if not os.path.isfile(cm_path):
        if not quiet:
            print(safe("buildgraph SKIPPED: 未找到 %s，无扫描面" % LAYERS_CMAKE_REL))
            print(safe("              未跑不等于通过：本门禁当前什么都没检查"))
        return EXIT_SKIP
    cm = parse_layers_cmake(root)
    if not cm.targets:
        if not quiet:
            print(safe("buildgraph SKIPPED: %s 里没有层目标（扫描面为空）"
                       % LAYERS_CMAKE_REL))
            print(safe("              未跑不等于通过：本门禁当前什么都没检查"))
        return EXIT_SKIP
    issues, notes, stats = adjudicate(root, cm)
    if not quiet:
        report(issues, notes, stats)
    n_err = len([i for i in issues if i.level == LEVEL_ERROR])
    if n_err:
        return EXIT_FAIL
    return EXIT_PASS


# ── 自测 ───────────────────────────────────────────────────────────────────

# 自测用的最小仓：模块依赖面（与 24 篇 §2 同形），供"canonical 树"生成。
SELFTEST_DEPS: Dict[str, Tuple[str, ...]] = {
    "Core": (),
    "Arith": ("Core",),
    "NumberTheory": ("Core", "Arith"),
    "Symbolic": ("Core", "Arith"),
    "Linalg": ("Core", "Arith"),
    "Sparse": ("Core", "Linalg"),
    "Optim": ("Core", "Linalg", "Sparse"),
    "Numeric": ("Core", "Arith", "Linalg"),
    "Special": ("Core", "Arith", "Numeric", "NumberTheory"),
    "Stats": ("Core", "Special"),
    "Autodiff": ("Core", "Linalg", "Numeric", "Special"),
    "Geometry": ("Core", "Linalg"),
    "Platform": ("Core",),
    "Verify": ("Core", "Arith"),
    "Gpu": ("Core",),
}

SELFTEST_ALLOW: Tuple[Tuple[str, str], ...] = (
    ("Stats", "Special/Gamma"),
    ("Special", "NumberTheory/NumTheory"),
)


def selftest_book(module: str) -> str:
    """自测用册文件名（形如 L0_Core.cmake / LVerify.cmake / LGPU.cmake）。"""
    if module == "Verify":
        return "LVerify.cmake"
    if module == "Gpu":
        return "LGPU.cmake"
    return "L%d_%s.cmake" % (LAYERS[module], module)


def selftest_target(module: str) -> str:
    """自测用目标名。"""
    return "xmath_" + module.lower()


def build_doc_text(rows: Dict[str, Tuple[str, ...]],
                   allow: Sequence[Tuple[str, str]]) -> str:
    """生成自测用的 24 篇（§2 五列表 + §2.1 三列表 + §3 五列表）。"""
    out: List[str] = []
    out.append("# 24 —— 内核边界评审与模块归属")
    out.append("")
    out.append("## 2. 模块归属裁定表")
    out.append("")
    out.append("| 模块（`include/XMath/<Mod>/`） | 层 | 依赖面（**只允许向下**） "
               "| 明确排除 | 裁定理由 |")
    out.append("|---|---|---|---|---|")
    for mod in sorted(rows):
        deps = rows[mod]
        cell = "、".join("`%s/`" % d for d in deps) if deps else "无（仅标准整型）"
        out.append("| `%s/` | L%d | %s | 无 | 自测 |" % (mod, LAYERS[mod], cell))
    out.append("")
    out.append("### 2.1 争议项的处置（**已裁**）")
    out.append("")
    out.append("| 争议项 | 裁定 | 理由 |")
    out.append("|---|---|---|")
    out.append("| 自测争议项 | 自测 | 自测 |")
    out.append("")
    out.append("## 3. 允许的“向下但跨层”例外（**登记在册**）")
    out.append("")
    out.append("| 例外 | 从 | 到 | 理由 | 状态 |")
    out.append("|---|---|---|---|---|")
    for (frm, to) in allow:
        out.append("| 自测例外 | `%s/` | `%s/` | 自测理由 | 已登记 |" % (frm, to))
    out.append("")
    out.append("## 4. 禁止的依赖（**越界清单**）")
    out.append("")
    return "\n".join(out) + "\n"


def build_tree(root: str,
               edges: Optional[Dict[str, Tuple[str, ...]]] = None,
               doc_rows: Optional[Dict[str, Tuple[str, ...]]] = None,
               allow: Optional[Sequence[Tuple[str, str]]] = None,
               layer_numbers: Optional[Dict[str, int]] = None,
               drop_modules: Sequence[str] = (),
               duplicate_modules: Sequence[str] = (),
               cpp_files: Optional[Dict[str, Sequence[str]]] = None,
               book_files: Optional[Dict[str, Sequence[str]]] = None,
               commented_files: Optional[Dict[str, Sequence[str]]] = None,
               doc_text: Optional[str] = None) -> None:
    """在 root 造一棵最小可判定的仓（自测用）。

    口径：模块 = 层号表里的模块名；目标 = `xmath_<模块小写>`；册 = `L<层号>_<模块>`
    （Verify / Gpu 例外）。每个参数都只改一处，便于**人为隔离**判据。
    """
    edges = edges or {m: SELFTEST_DEPS[m] for m in LAYERS}
    doc_rows = doc_rows if doc_rows is not None else {m: SELFTEST_DEPS[m] for m in LAYERS}
    allow = allow if allow is not None else SELFTEST_ALLOW
    layer_numbers = layer_numbers or {}
    if drop_modules:
        # 人为隔离态：被摘掉的模块必须同时从**别的**模块的边与文档行里消失，
        # 否则会连带触发 BG-DEP-1/2（那条边指向了不存在的目标）⇒ 用例就不再
        # 只测 BG-DEP-3 一条判据（非空证明失效）。
        dropped = set(drop_modules)
        edges = {m: tuple(d for d in v if d not in dropped)
                 for m, v in edges.items() if m not in dropped}
        doc_rows = {m: tuple(d for d in v if d not in dropped)
                    for m, v in doc_rows.items()}
    cpp_files = cpp_files or {}
    book_files = book_files or {}
    commented_files = commented_files or {}
    modules = [m for m in sorted(LAYERS, key=lambda x: (LAYERS[x], x))
               if m not in drop_modules]

    lines: List[str] = ["# 自测用最小层装配", ""]
    for mod in modules:
        tgt = selftest_target(mod)
        lay = layer_numbers.get(mod, LAYERS[mod])
        lines.append('xmath_add_layer(%s %d "%s")' % (tgt, lay, mod))
        lines.append("include(${CMAKE_SOURCE_DIR}/cmake/layers/%s)" % selftest_book(mod))
        if mod in duplicate_modules:
            lines.append('xmath_add_layer(%s_dup %d "%s 副本")' % (tgt, lay, mod))
            lines.append("include(${CMAKE_SOURCE_DIR}/cmake/layers/%s)" % selftest_book(mod))
    lines.append("")
    for mod in modules:
        deps = edges.get(mod, ())
        if not deps:
            continue
        lines.append("target_link_libraries(%s PUBLIC %s)"
                     % (selftest_target(mod),
                        " ".join(selftest_target(d) for d in deps)))
    write_text(os.path.join(root, LAYERS_CMAKE_REL.replace("/", os.sep)),
               "\n".join(lines) + "\n")

    for mod in modules:
        reg = list(book_files.get(mod, cpp_files.get(mod, ())))
        commented = list(commented_files.get(mod, ()))
        blines = ["# 自测用层册", "", "set(XM_SRC_%s" % mod.upper()]
        for c in commented:
            blines.append("    # %s" % c)
        for r in reg:
            blines.append("    %s" % r)
        blines.append("    )")
        blines.append("")
        blines.append("target_sources(%s PRIVATE ${XM_SRC_%s})"
                      % (selftest_target(mod), mod.upper()))
        write_text(os.path.join(root, LAYERS_DIR_REL.replace("/", os.sep),
                                selftest_book(mod)), "\n".join(blines) + "\n")

    for mod in modules:
        for src in cpp_files.get(mod, ()):
            write_text(os.path.join(root, src.replace("/", os.sep)),
                       "/* 自测用源文件 */\n")

    doc = doc_text if doc_text is not None else build_doc_text(doc_rows, allow)
    write_text(os.path.join(root, DOC_REL.replace("/", os.sep)), doc)


def count_rules(issues: Sequence[Issue], rule: str) -> int:
    """某条规则的 ERROR 条数。"""
    return len([i for i in issues if i.rule == rule and i.level == LEVEL_ERROR])


def selftest() -> int:
    """判据自测：正例必须命中、反例必须不命中，且调用**真实的判据**。

    关键纪律：**每条用例都必须是非空证明**——单独去掉某条判据，这条用例还会
    红吗？为避免多条判据塌成同一个可观测类，用例之间做了**人为隔离**：造出
    只可能被其中一条命中的状态（例如 BG-DEP-1 的正例把 §2 表也一并改成一致，
    于是只有层序判据会红；BG-DEP-2 的正例用**同层**的多余边，故 BG-DEP-1
    不会跟着响）。
    """
    failures = 0
    total = 0

    def expect(cond: bool, msg: str) -> None:
        nonlocal failures, total
        total += 1
        if not cond:
            failures += 1
            print(safe("selftest FAILED: %s" % msg))

    def scan(root: str) -> Tuple[List[Issue], List[str], Stats]:
        return adjudicate(root, parse_layers_cmake(root))

    # ── BASE：canonical 树必须零 ERROR ─────────────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_base_") as tmp:
        build_tree(tmp,
                   cpp_files={"Core": ("src/Core/Base/Status.cpp",)},
                   book_files={"Core": ("src/Core/Base/Status.cpp",)})
        issues, _notes, _stats = scan(tmp)
        expect(not [i for i in issues if i.level == LEVEL_ERROR],
               "BASE-N1：canonical 树必须零 ERROR（实际 %d 条）"
               % len([i for i in issues if i.level == LEVEL_ERROR]))
        expect(run(tmp, quiet=True) == EXIT_PASS,
               "BASE-N2：canonical 树的退出码必须是 0")

    # ── BG-DEP-1 正例：向上依赖（L5 -> L6）必须判红 ────────────────────────
    # 隔离：§2 表同步改成一致 ⇒ 只有层序判据会红（BG-DEP-2 不响）。
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_d1p_") as tmp:
        edges = {m: SELFTEST_DEPS[m] for m in LAYERS}
        edges["Optim"] = SELFTEST_DEPS["Optim"] + ("Numeric",)
        docs = {m: SELFTEST_DEPS[m] for m in LAYERS}
        docs["Optim"] = edges["Optim"]
        build_tree(tmp, edges=edges, doc_rows=docs)
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_DEP1) >= 1,
               "BG-DEP-1-P1：L5 依赖 L6（向上依赖）必须判红")
        expect(count_rules(issues, RULE_DEP2) == 0,
               "BG-DEP-1-P1 隔离：§2 一致时 BG-DEP-2 不得跟着红")

    # ── BG-DEP-1 反例：向下依赖不得判红 ───────────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_d1n_") as tmp:
        build_tree(tmp)
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_DEP1) == 0,
               "BG-DEP-1-N1：向下依赖不得判红")

    # ── BG-DEP-1 反例：横切层不参与层序判定（人为隔离态）──────────────────
    # Verify(0) -> Numeric(6) 按层号是"向上"，但 Verify 是横切层
    # （00 篇 §3.2）⇒ 不得判红。§2 表同步改 ⇒ 只测层序这一条。
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_d1c_") as tmp:
        edges = {m: SELFTEST_DEPS[m] for m in LAYERS}
        edges["Verify"] = SELFTEST_DEPS["Verify"] + ("Numeric",)
        docs = {m: SELFTEST_DEPS[m] for m in LAYERS}
        docs["Verify"] = edges["Verify"]
        build_tree(tmp, edges=edges, doc_rows=docs)
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_DEP1) == 0,
               "BG-DEP-1-N2：横切层（Verify）的边不参与层序判定，不得判红")

    # ── BG-DEP-2 正例：CMake 多一条依赖（人为隔离态：同层边，不触发层序）──
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_d2x_") as tmp:
        edges = {m: SELFTEST_DEPS[m] for m in LAYERS}
        edges["Core"] = ("Arith",)             # 同层（0 -> 0）⇒ 层序判据不响
        build_tree(tmp, edges=edges)
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_DEP2) >= 1,
               "BG-DEP-2-P1：CMake 比 §2 多一条依赖必须判红")
        expect(count_rules(issues, RULE_DEP1) == 0,
               "BG-DEP-2-P1 隔离：同层的多余边不得触发 BG-DEP-1")

    # ── BG-DEP-2 正例：CMake 少一条依赖 ───────────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_d2m_") as tmp:
        edges = {m: SELFTEST_DEPS[m] for m in LAYERS}
        edges["Arith"] = ()                   # §2 仍规定 Arith 依赖 Core
        build_tree(tmp, edges=edges)
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_DEP2) >= 1,
               "BG-DEP-2-P2：CMake 比 §2 少一条依赖必须判红")
        expect(count_rules(issues, RULE_DEP1) == 0,
               "BG-DEP-2-P2 隔离：缺边不触发 BG-DEP-1")

    # ── BG-DEP-2 正例：§2 表解析不出来 ⇒ 判红（判据失效）──────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_d2p_") as tmp:
        bad_doc = build_doc_text({m: SELFTEST_DEPS[m] for m in LAYERS}, SELFTEST_ALLOW)
        bad_doc = bad_doc.replace("| `Arith/` | L0 |", "| `Arith/` | L0")   # 拆掉一列
        build_tree(tmp, doc_text=bad_doc)
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_DEP2) >= 1,
               "BG-DEP-2-P3：§2 表列数不齐必须判红（判据失效）")
        expect(any("判据失效" in i.detail for i in issues if i.rule == RULE_DEP2),
               "BG-DEP-2-P3：解析失败必须说明是「判据失效」")

    # ── BG-DEP-2 反例：§3 在册例外允许的额外依赖不得判红 ───────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_d2a_") as tmp:
        edges = {m: SELFTEST_DEPS[m] for m in LAYERS}
        edges["Special"] = SELFTEST_DEPS["Special"] + ("Verify",)
        allow = list(SELFTEST_ALLOW) + [("Special", "Verify/")]
        build_tree(tmp, edges=edges, allow=allow)
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_DEP2) == 0,
               "BG-DEP-2-N2：§3 在册例外里的依赖边不得判红")

    # ── BG-DEP-3 正例：模块没有构建目标必须判红（人为隔离态）──────────────
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_d3_") as tmp:
        build_tree(tmp, drop_modules=("Linalg",))
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_DEP3) >= 1,
               "BG-DEP-3-P1：模块没有构建目标必须判红")
        expect(count_rules(issues, RULE_DEP2) == 0,
               "BG-DEP-3-P1 隔离：目标缺失时 BG-DEP-2 不得跟着红")

    # ── BG-DEP-3 正例：一个模块两个目标必须判红 ───────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_d3d_") as tmp:
        build_tree(tmp, duplicate_modules=("Linalg",))
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_DEP3) >= 1,
               "BG-DEP-3-P2：一个模块有两个构建目标必须判红")

    # ── BG-DEP-4 正例：构建自称的层号与层号表不一致必须判红（隔离态）──────
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_d4_") as tmp:
        build_tree(tmp, layer_numbers={"Optim": 4})
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_DEP4) >= 1,
               "BG-DEP-4-P1：层号不一致必须判红")
        expect(count_rules(issues, RULE_DEP1) == 0
               and count_rules(issues, RULE_DEP2) == 0
               and count_rules(issues, RULE_DEP3) == 0,
               "BG-DEP-4-P1 隔离：层号不一致不得牵连其它判据")

    # ── BG-REG 正例：在盘源文件未登记必须判红 ─────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_reg_") as tmp:
        build_tree(tmp,
                   cpp_files={"Special": ("src/Special/Gamma/Gamma.cpp",)},
                   book_files={"Special": ()})
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_REG) >= 1,
               "BG-REG-P1：未登记的源文件必须判红")

    # ── BG-REG 正例：注释掉的登记不算登记（人为隔离态）────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_regc_") as tmp:
        build_tree(tmp,
                   cpp_files={"Special": ("src/Special/Gamma/Gamma.cpp",)},
                   book_files={"Special": ()},
                   commented_files={"Special": ("src/Special/Gamma/Gamma.cpp",)})
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_REG) >= 1,
               "BG-REG-P2：注释掉的登记不算登记，仍须判红")

    # ── BG-REG 反例：登记齐备不得判红 ─────────────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_regn_") as tmp:
        build_tree(tmp,
                   cpp_files={"Special": ("src/Special/Gamma/Gamma.cpp",)},
                   book_files={"Special": ("src/Special/Gamma/Gamma.cpp",)})
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_REG) == 0
               and count_rules(issues, RULE_REG_STALE) == 0,
               "BG-REG-N1：登记齐备时不得判红")

    # ── BG-REG-STALE 正例：登记了盘上没有的文件必须判红 ───────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_stale_") as tmp:
        build_tree(tmp,
                   book_files={"Core": ("src/Core/Base/Ghost.cpp",)})
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_REG_STALE) >= 1,
               "BG-REG-STALE-P1：陈旧登记必须判红")

    # ── 退出码：扫描面为空 => 2（未跑不等于通过）─────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_exit_") as tmp:
        expect(run(tmp, quiet=True) == EXIT_SKIP,
               "EXIT-P1：没有 %s 时退出码必须是 2" % LAYERS_CMAKE_REL)
        write_text(os.path.join(tmp, LAYERS_CMAKE_REL.replace("/", os.sep)),
                   "# 没有层目标\n")
        expect(run(tmp, quiet=True) == EXIT_SKIP,
               "EXIT-P2：没有层目标时退出码必须是 2")

    # ── 判据失效：层号表取不到 => 判红（人工隔离态）──────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_tool_") as tmp:
        build_tree(tmp)
        saved = globals()["LAYERS"]
        globals()["LAYERS"] = {}
        try:
            issues, _notes, _stats = scan(tmp)
        finally:
            globals()["LAYERS"] = saved
        expect(count_rules(issues, RULE_TOOL) >= 1,
               "BG-TOOL-P1：取不到层号表必须判红（判据失效）")

    # ── BG-FLAG：编译期窄化防线旗串（28 篇 D-74）────────────────────────────
    # 口径：夹具树**没有**顶层 CMakeLists.txt ⇒ 判据「不适用」⇒ 不得判红；
    #       正例要**造**一份顶层 CMakeLists.txt（旗串齐 / 缺一个）。
    flag_cmake_ok = (
        "cmake_minimum_required(VERSION 3.20)\n"
        "project(XMath VERSION 0.1.0 LANGUAGES CXX)\n"
        "if(MSVC)\n"
        "    add_compile_options(/W4 /permissive- /Zc:__cplusplus /utf-8)\n"
        "    if(XM_WERROR)\n"
        "        add_compile_options(/WX)\n"
        "    endif()\n"
        "else()\n"
        "    add_compile_options(-Wall -Wextra -Wpedantic -Wshadow -Wconversion\n"
        "                        -Wsign-conversion -Wold-style-cast -Wnon-virtual-dtor)\n"
        "    if(XM_WERROR)\n"
        "        add_compile_options(-Werror)\n"
        "    endif()\n"
        "endif()\n"
    )

    def write_top_cmake(root: str, text: str) -> None:
        write_text(os.path.join(root, TOP_CMAKE_REL), text)

    # 不适用：没有顶层 CMakeLists.txt ⇒ 0 条 BG-FLAG（不是「判红」，是「无对象」）
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_flagn_") as tmp:
        build_tree(tmp)
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_FLAG) == 0,
               "BG-FLAG-N1：没有顶层 CMakeLists.txt 时不得判红（判据无对象）")

    # 反例：旗串齐 ⇒ 0 条 BG-FLAG（且**跨行**的那块必须能被解析到）
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_flagok_") as tmp:
        build_tree(tmp)
        write_top_cmake(tmp, flag_cmake_ok)
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_FLAG) == 0,
               "BG-FLAG-N2：六个窄化防线旗串齐备时不得判红")

    # 正例 1：删掉 `-Wconversion`（隐式窄化的唯一拦截者）⇒ 必须判红
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_flag1_") as tmp:
        build_tree(tmp)
        write_top_cmake(tmp, flag_cmake_ok.replace("-Wconversion\n", ""))
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_FLAG) >= 1,
               "BG-FLAG-P1：删掉 `-Wconversion` 必须判红")

    # 正例 2：删掉 `-Wold-style-cast`（显式窄化的唯一拦截者）⇒ 必须判红
    # ★ 这条与 P1 互不替代 ⇒ 证明「两个旗串缺一不可」不是靠单一旗串撑起来的
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_flag2_") as tmp:
        build_tree(tmp)
        write_top_cmake(tmp, flag_cmake_ok.replace("-Wold-style-cast ", ""))
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_FLAG) >= 1,
               "BG-FLAG-P2：删掉 `-Wold-style-cast` 必须判红")

    # 正例 3：删掉 MSVC 族的 `/W4` ⇒ 必须判红（两个方言各自守自己的防线）
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_flag3_") as tmp:
        build_tree(tmp)
        write_top_cmake(tmp, flag_cmake_ok.replace("/W4 ", ""))
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_FLAG) >= 1,
               "BG-FLAG-P3：删掉 `/W4` 必须判红")

    # 正例 4：整块删掉 `add_compile_options` ⇒ 必须判红（不是「没有就放过」）
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_flag4_") as tmp:
        build_tree(tmp)
        write_top_cmake(tmp, "cmake_minimum_required(VERSION 3.20)\n"
                             "project(XMath VERSION 0.1.0 LANGUAGES CXX)\n")
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_FLAG) >= 1,
               "BG-FLAG-P4：整块删掉 add_compile_options 必须判红")

    # 反例：注释掉的旗串**不算**在位（防止「注释掉就能骗过判据」）
    with tempfile.TemporaryDirectory(prefix="xmath_buildgraph_st_flag5_") as tmp:
        build_tree(tmp)
        write_top_cmake(tmp, flag_cmake_ok.replace(
            "    add_compile_options(-Wall", "    # add_compile_options(-Wall"))
        issues, _notes, _stats = scan(tmp)
        expect(count_rules(issues, RULE_FLAG) >= 1,
               "BG-FLAG-N3：被注释掉的旗串不得算在位")

    if failures:
        print(safe("selftest FAILED: %d/%d 例失败" % (failures, total)))
        return 1
    print(safe("selftest OK: %d 例全部符合预期（正例必须命中 / 反例必须不命中）" % total))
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
        description="XMath 构建图门禁（CMake 层序 + 层图与 24 篇 §2 一致 "
                    "+ 层目标齐备 + 层号一致 + 源文件登记）")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（正反例），不扫描仓库")
    args = ap.parse_args(list(argv) if argv is not None else None)

    if args.selftest:
        return selftest()

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        print(safe("ERROR: 仓库根不存在: %s" % root))
        return EXIT_USAGE
    return run(root)


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
