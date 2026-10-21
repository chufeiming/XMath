#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
*------------------------------------------------------------------------------
文件:   tools/gates/deadopts.py
模块:   门禁 G9（死选项：公共头选项结构体里"调用方填了却从未被消费"的字段）
职责:   判红公共头版本化选项结构体中"在真正消费该结构体的实现函数体内从未被读取"的
        字段；并对死配置指针形参、以及 MUTATOR/COND/ESCAPE/NESTED 四类不确定情形
        降级为告警（不静默、不判红）
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **这道门禁对数学库的价值比对一般工程更高**：数学库的"选项"高度集中在**求解器
   配置结构体**（最大迭代数、容差、线程数、回调），于是"用户设了 `maxIter` 却被硬编码
   覆盖"成了该类库的高发缺陷。这类缺陷的特征是**编译通过、测试全绿、结果照出**——
   调用方的设置被静默丢弃，只有把选项值与实际行为对账才看得见，故必须由门禁常驻看守。

   **反误报三原则**（照 XK 的既有教训）：① 字段访问必须绑定到"类型确实是该结构体"的
   变量（形参或由它派生的局部副本），不能因为同名变量就算；② 区分读与写——`o->x = v;`
   是写，不算消费；③ 显式丢弃 `(void)o;` 不算消费。

   **不确定即降级不判红**：MUTATOR（函数指针字段）/ COND（备用分支读点）/ ESCAPE（整体
   外传、读点不可见）/ NESTED（匿名 union、位域）四类一律进告警段。四张台账各司其职
   （键格式不依赖行号，抗漂移）：`deadopts-baseline.txt` 字段级存量、`deadopts-reserved.txt`
   预留字段（**双登记**豁免）、`deadopts-escape.txt` 待人工判读的外传项、
   `deadopts-param.txt` 死配置指针形参。

   **双登记豁免 = fail-closed**：`deadopts-reserved.txt` 的豁免必须**同时**① 台账登记
   ② 公共头该字段的 doc 注释自称"预留"；缺任一把即**照红**并单列 MISMATCH ⇒ 门禁绝不
   可能因为有人忘了登记而变绿，也不可能因为注释被撤而继续绿。

   **抗 TOCTOU（rev2）**：门禁与并行组员同时跑在同一棵树上，组员删文件会让
   "列目录 -> 读文件"之间的窗口里文件消失 ⇒ 未捕获的 FileNotFoundError ⇒
   **门禁崩掉**（退出码非 0、无任何报告）。故读点统一走 tools/xmfs.py 的缓存
   （**只吞 FileNotFoundError**，权限/编码错误照旧抛出），消失的文件被记进
   台账并在汇总里报出来。**公共头集合与实现集合都是集合类判据**（"某结构的
   字段有没有被消费"的判据以"实现集合"为分母），已消失的文件不进集合 ⇒ 按
   **新集合**重新判断。
*------------------------------------------------------------------------------
依赖:   Python 3.8+（仅标准库 argparse/os/re/sys/tempfile/unicodedata）
        + 同仓 tools/xmfs.py（抗 TOCTOU 读点基元，只用标准库）
导出:   CLI：deadopts.py --root <目录> [--write-baseline] [--selftest]
不变量: 1) 0 = 通过；1 = 有新增违规；2 = 参数或环境错误（**2 绝不等于通过**：扫描面为空时
           一律返回 2 并写明"未跑不等于通过"）；
       2) 四张台账**只写于显式 --write-baseline，且只写基线**，其余三张由人手改；
       3) 诊断输出**必可 UTF-8 编码**（管道下不崩），不可编码字符就地替换；
       4) 自测夹具落系统临时目录，跑完清理，**绝不碰仓库文件**；
       5) 退出码语义与本仓统一口径（tools/README.md §2）对齐：0/1/2 分别是通过/判红/
          跑不了（含参数与环境错误），**2 不是通过**；
       6) 列举后文件消失 => 跳过该文件并计数，**不得崩**（其它 IO 错误照旧抛出）。
线程:   单线程（离线工具）
变更:
   2026-10-21  rev1  初版（G9 落地）：四张台账 + 双登记 fail-closed + 判据自测。
   2026-10-21  rev2  读点统一走 tools/xmfs.py（抗 TOCTOU：文件消失即跳过并计数、
                不崩；头/实现集合按新集合判断）+ 端到端自测。
==============================================================================*/
"""

import argparse
import os
import re
import sys
import tempfile
import unicodedata
from typing import Dict, List, NamedTuple, Optional, Sequence, Set, Tuple

# dont_write_bytecode：门禁跑完不该在仓里落下 __pycache__（构建产物不入源码树）。
sys.dont_write_bytecode = True

# 共享的文件访问基元（读点缓存 + 消失文件台账）：只用标准库，是依赖图的叶子。
_HERE = os.path.dirname(os.path.abspath(__file__))
_TOOLS = os.path.dirname(_HERE)
if _TOOLS not in sys.path:
    sys.path.insert(0, _TOOLS)
import xmfs  # noqa: E402  (路径已就位)

# ── 退出码（0 通过 / 1 判红 / 2 参数或环境错误，2 绝不等于通过）────────────────
EXIT_PASS = 0
EXIT_FAIL = 1
EXIT_SKIP = 2

# ── 台账（相对仓库根，正斜杠）────────────────────────────────────────────────
LEDGER_BASELINE = "tools/gates/deadopts-baseline.txt"
LEDGER_RESERVED = "tools/gates/deadopts-reserved.txt"
LEDGER_ESCAPE = "tools/gates/deadopts-escape.txt"
LEDGER_PARAM = "tools/gates/deadopts-param.txt"

# ── 判据常量 ─────────────────────────────────────────────────────────────────

# 「预留」标记：公共头 doc 注释里出现任一即自称预留/保留。
# ⚠ 这是**双登记**的一半——另一半是台账登记；缺任一把 ⇒ 照红 + MISMATCH。
RESERVE_MARKS = ("预留", "保留", "reserved")

# 选项型结构体的识别（名称后缀 或 文档出现"选项"）。
# 为什么要分出"选项型"：版本化结构体里还有**输出型**（查询/结果/信息快照）——它们的字段
# 由库写、库外调用方读，若一并判红就是把"库内只写不读"误当成死选项。
OPTION_NAME_SUFFIX = ("Opts", "Options", "Opt", "Config", "Policy", "Settings", "Prefs")
OPTION_DOC_MARKS = ("选项",)

# 死配置指针形参的判定范围：形参类型是**配置型结构体**的指针。
CONFIG_NAME_SUFFIX = OPTION_NAME_SUFFIX + ("Tol", "Tolerance", "Param", "Prefs")
CONFIG_DOC_MARKS = ("选项", "配置", "容差", "策略")

CPP_EXTS = (".cpp", ".cc", ".cxx")
HDR_EXTS = (".h", ".hpp", ".hh")
SRC_EXTRA = (".hpp", ".hh", ".h")

# 关键词：出现在"名字("的位置时不是函数定义。
CPP_KEYWORDS = frozenset({
    "if", "for", "while", "switch", "return", "sizeof", "new", "delete", "throw",
    "try", "catch", "case", "do", "else", "break", "continue", "defined",
    "static_assert", "decltype", "noexcept", "alignof", "operator", "template",
    "typename", "requires", "co_await", "co_yield", "and", "or", "not",
    "public", "private", "protected", "friend", "using", "namespace",
    "typedef", "struct", "union", "enum", "class", "default", "goto",
})

RE_MACRO_NAME = re.compile(r"^[A-Z][A-Z0-9_]*$")
RE_IDENT_PAREN = re.compile(r"([A-Za-z_]\w*)\s*\(")
RE_STRUCT_DEF = re.compile(r"\b(?:typedef\s+)?struct\s+([A-Za-z_]\w*)\s*\{")
RE_TRAILING_IDENT = re.compile(r"([A-Za-z_]\w*)\s*$")

# 严重级
RED = "RED"
WARN = "WARN"

# 判据类别（报告里逐条可见）
CAT_CONSUMED = "CONSUMED"
CAT_DEAD = "DEAD"
CAT_COND = "COND"
CAT_ESCAPE = "ESCAPE"
CAT_MUTATOR = "MUTATOR"
CAT_NESTED = "NESTED"
CAT_PENDING = "PENDING_IMPL"

# 发现的代号
CODE_DEADOPT = "DEADOPT"
CODE_MISMATCH = "MISMATCH"
CODE_ESCAPE_UNLOGGED = "ESCAPE_UNLOGGED"
CODE_DEADPARAM = "DEADPARAM"
CODE_STALE = "STALE"
CODE_PENDING = "PENDING_IMPL"

# 转义后外传的追踪深度上限（防病态递归）
MAX_ESCAPE_DEPTH = 8


# ── 输出安全（管道下不崩）────────────────────────────────────────────────────

def _fix_stdio() -> None:
    """把 stdout/stderr 钉成 UTF-8（管道场景），控制台保留本机编码。

    与 tools/gbkscan.py 同源：ctest 以管道跑门禁，区域编码下 `⇒` / `⚠` 会抛
    UnicodeEncodeError，把整个门禁崩掉——崩在"有发现"的那一刻是最坏的一类失效。
    """
    for stream in (sys.stdout, sys.stderr):
        try:
            if stream.isatty():
                stream.reconfigure(errors="replace")
            else:
                stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, ValueError, OSError):
            pass


def safe_text(text: str) -> str:
    """把不可编码字符就地替换，保证任何编码下都能打印出去。

    源码里的 `⇒` / `⚠` 一律写成 `\\u` 转义（这样 tools/gbkscan.py 判 0 命中），
    但**运行期**读进来的文本（公共头 doc 原文）可能含任意字符 ⇒ 打印前统一过一遍。
    """
    enc = getattr(sys.stdout, "encoding", None) or "utf-8"
    try:
        text.encode(enc)
        return text
    except (UnicodeEncodeError, LookupError):
        pass
    out: List[str] = []
    for ch in text:
        try:
            ch.encode(enc)
            out.append(ch)
        except (UnicodeEncodeError, LookupError):
            try:
                nm = unicodedata.name(ch)
            except ValueError:
                nm = "?"
            out.append("<U+%04X %s>" % (ord(ch), nm))
    return "".join(out)


def emit(text: str = "") -> None:
    """唯一的打印出口：先过 safe_text，再写 stdout。"""
    sys.stdout.write(safe_text(text) + "\n")


# ── 源码扫描基元（注释与字符串挖空，行号一一对应）────────────────────────────

class CommentSpan(NamedTuple):
    """一处注释。line = 起始行号；start/end = 在原文中的字符区间。"""

    line: int
    start: int
    end: int
    text: str
    kind: str          # "line" | "block"


def scan_source(text: str) -> Tuple[str, List[CommentSpan]]:
    """把源码切成 (代码, 注释列表)。

    代码 = 注释与字符串字面量内容都挖空后的文本，**行号与原文一一对应**；
    注释列表保留原文与位置（判据要读公共头的 doc 注释，必须拿得到原文）。

    为什么把字符串内容也挖空：诊断文案里的 "XmFoo" 不是声明，字符串里的 "XmFoo" 也不是。
    """
    code: List[str] = []
    comments: List[CommentSpan] = []
    i = 0
    n = len(text)
    line = 1
    while i < n:
        ch = text[i]
        nxt = text[i + 1] if i + 1 < n else ""
        if ch == "/" and nxt == "*":
            j = text.find("*/", i + 2)
            if j < 0:
                body = text[i:]
                comments.append(CommentSpan(line, i, n, body, "block"))
                code.append("".join("\n" if c == "\n" else " " for c in body))
                line += body.count("\n")
                i = n
                continue
            body = text[i:j + 2]
            comments.append(CommentSpan(line, i, j + 2, body, "block"))
            code.append("".join("\n" if c == "\n" else " " for c in body))
            line += body.count("\n")
            i = j + 2
            continue
        if ch == "/" and nxt == "/":
            j = text.find("\n", i)
            j = n if j < 0 else j
            body = text[i:j]
            comments.append(CommentSpan(line, i, j, body, "line"))
            code.append(" " * len(body))
            i = j
            continue
        if ch == '"' or ch == "'":
            quote = ch
            j = i + 1
            while j < n:
                if text[j] == "\\":
                    j += 2
                    continue
                if text[j] == quote:
                    j += 1
                    break
                j += 1
            body = text[i:j]
            code.append("".join("\n" if c == "\n" else " " for c in body))
            line += body.count("\n")
            i = j
            continue
        code.append(ch)
        if ch == "\n":
            line += 1
        i += 1
    return "".join(code), comments


def find_matching(code: str, i: int, open_ch: str, close_ch: str) -> int:
    """从 i（开括号处）起找配对的闭括号下标；找不到返回 -1。"""
    depth = 0
    n = len(code)
    while i < n:
        ch = code[i]
        if ch == open_ch:
            depth += 1
        elif ch == close_ch:
            depth -= 1
            if depth == 0:
                return i
        i += 1
    return -1


def find_matching_open(code: str, i: int) -> int:
    """从闭括号下标 i 往回找配对的开括号下标；找不到返回 -1。"""
    depth = 0
    j = i
    while j >= 0:
        ch = code[j]
        if ch == ")":
            depth += 1
        elif ch == "(":
            depth -= 1
            if depth == 0:
                return j
        j -= 1
    return -1


def brace_pairs(code: str) -> List[Tuple[int, int]]:
    """全部花括号的配对区间（嵌套正确配对）。"""
    stack: List[int] = []
    out: List[Tuple[int, int]] = []
    for i, ch in enumerate(code):
        if ch == "{":
            stack.append(i)
        elif ch == "}" and stack:
            out.append((stack.pop(), i))
    out.sort()
    return out


def enclosing_brace(pairs: Sequence[Tuple[int, int]], pos: int) -> Optional[Tuple[int, int]]:
    """包含 pos 的最内层花括号区间。"""
    best: Optional[Tuple[int, int]] = None
    for o, c in pairs:
        if o < pos < c:
            if best is None or o > best[0]:
                best = (o, c)
    return best


def line_index(text: str) -> List[int]:
    """每行行首的字符下标（行号 -> 位置）。"""
    starts = [0]
    for i, ch in enumerate(text):
        if ch == "\n":
            starts.append(i + 1)
    return starts


def line_of(starts: Sequence[int], pos: int) -> int:
    """字符下标 -> 行号（1 基）。"""
    lo, hi = 0, len(starts) - 1
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if starts[mid] <= pos:
            lo = mid
        else:
            hi = mid - 1
    return lo + 1


def read_text(path: str) -> str:
    """读文件（UTF-8，坏字节替换）。门禁不因编码问题崩掉。

    抗 TOCTOU 的读点走 tools/xmfs.py 的 XmSourceCache.get（只吞
    FileNotFoundError）；本函数保留为**低层读**，自测靠替换它来模拟"列举后、
    读取前被并行删除"。
    """
    return xmfs.read_text(path)


def new_cache() -> xmfs.XmSourceCache:
    """本门禁的读点缓存（读点经 tools/xmfs.py 的统一安全入口）。"""
    return xmfs.XmSourceCache(tool="deadopts", reader=lambda path: read_text(path))


def iter_files(root: str, base: str, exts: Sequence[str]) -> List[str]:
    """列出某树下的文件（绝对路径，排序）。"""
    out: List[str] = []
    base_dir = os.path.join(root, base.replace("/", os.sep))
    if not os.path.isdir(base_dir):
        return out
    for dirpath, dirs, files in os.walk(base_dir):
        dirs.sort()
        for name in sorted(files):
            if name.endswith(tuple(exts)):
                out.append(os.path.join(dirpath, name))
    return out


# ── 语法模型 ─────────────────────────────────────────────────────────────────

class FieldInfo(NamedTuple):
    """选项结构体的一个字段。"""

    name: str
    type_text: str
    kind: str          # "scalar" | "array" | "funcptr" | "bitfield" | "anon"
    doc: str
    line: int


class StructInfo(NamedTuple):
    """公共头里的一个结构体定义。"""

    name: str
    rel: str
    line: int
    fields: Tuple[FieldInfo, ...]
    doc: str

    @property
    def versioned(self) -> bool:
        """是否带 structSize 版本化头。"""
        return any(f.name == "structSize" for f in self.fields)


class ParamInfo(NamedTuple):
    """一个形参。"""

    base: str           # 归一化后的基础类型名（去 const/指针/引用）
    name: str
    is_ptr: bool
    is_ref: bool
    text: str           # 原始文本


class FuncDef(NamedTuple):
    """src/ 里的一个函数定义。"""

    name: str
    rel: str
    line: int
    params: Tuple[ParamInfo, ...]
    body: str           # 函数体（含外层花括号）
    body_pos: int       # 函数体在 code 中的起始偏移
    code: str           # 所属文件的挖空代码（行号/括号上下文用）


class Access(NamedTuple):
    """一次字段访问。"""

    field: str
    is_write: bool
    line: int
    conditional: bool   # 是否位于条件分支体内
    guard: str          # 守卫文本（空 = 直线路径）


# ── 公共头解析 ───────────────────────────────────────────────────────────────

def split_top_level(text: str, sep: str = ",") -> List[str]:
    """按顶层分隔符切分（跳过括号/尖括号/方括号内）。"""
    out: List[str] = []
    depth = 0
    start = 0
    for i, ch in enumerate(text):
        if ch in "({[<":
            depth += 1
        elif ch in ")}>]":
            depth = max(0, depth - 1)
        elif ch == sep and depth == 0:
            out.append(text[start:i])
            start = i + 1
    out.append(text[start:])
    return out


def normalize_type(text: str) -> Tuple[str, bool, bool]:
    """把形参/字段的类型文本归一化成 (基础类型名, 是否指针, 是否引用)。"""
    t = re.sub(r"\b(?:const|volatile|struct|class|enum)\b", " ", text)
    is_ref = "&" in t
    t = t.replace("&", " ")
    is_ptr = "*" in t
    t = t.replace("*", " ")
    t = " ".join(t.split())
    m = RE_TRAILING_IDENT.search(t)
    base = m.group(1) if m else ""
    return base, is_ptr, is_ref


def parse_params(text: str) -> Tuple[ParamInfo, ...]:
    """解析形参列表。"""
    out: List[ParamInfo] = []
    for raw in split_top_level(text):
        piece = raw.strip()
        if not piece or piece == "void":
            continue
        piece = re.sub(r"=.*$", "", piece).strip()
        if not piece:
            continue
        fp = re.search(r"\(\s*\*\s*([A-Za-z_]\w*)\s*\)", piece)
        if fp:
            out.append(ParamInfo("__fnptr__", fp.group(1), True, False, piece))
            continue
        ids = re.findall(r"[A-Za-z_]\w*", piece)
        if not ids:
            continue
        name = ids[-1]
        base_txt = piece[:piece.rfind(name)] if name in piece else piece
        base, is_ptr, is_ref = normalize_type(base_txt)
        out.append(ParamInfo(base, name, is_ptr, is_ref, piece))
    return tuple(out)


def doc_above(comments: Sequence[CommentSpan], starts: Sequence[int],
              pos: int) -> str:
    """取紧邻 pos 上方的块注释（/** */ 或连续 ///）原文。"""
    line = line_of(starts, pos)
    best = ""
    for c in comments:
        if c.kind == "block":
            end_line = line_of(starts, max(c.start, c.end - 1))
            if end_line == line - 1:
                best = c.text
        elif c.kind == "line" and c.text.lstrip().startswith("///"):
            end_line = line_of(starts, max(c.start, c.end - 1))
            if end_line == line - 1:
                best = c.text
    return best


def doc_trailing(comments: Sequence[CommentSpan], starts: Sequence[int],
                 decl_end: int) -> str:
    """取与声明同一行的行尾注释（///< ...）原文。"""
    line = line_of(starts, decl_end)
    best = ""
    for c in comments:
        if c.kind != "line":
            continue
        if c.start > decl_end and line_of(starts, c.start) == line:
            best = c.text
    return best


def parse_fields(body: str, body_offset: int, comments: Sequence[CommentSpan],
                 starts: Sequence[int]) -> Tuple[FieldInfo, ...]:
    """解析结构体体部的字段声明。"""
    out: List[FieldInfo] = []
    depth = 0
    start = 0
    pieces: List[Tuple[str, int]] = []
    for i, ch in enumerate(body):
        if ch in "({[<":
            depth += 1
        elif ch in ")}>]":
            depth = max(0, depth - 1)
        elif ch == ";" and depth == 0:
            pieces.append((body[start:i], start))
            start = i + 1
    tail = body[start:]
    if tail.strip():
        pieces.append((tail, start))

    for text, off in pieces:
        stripped = " ".join(text.split())
        if not stripped:
            continue
        abs_off = body_offset + off
        line = line_of(starts, abs_off)
        doc = doc_trailing(comments, starts, abs_off + len(text))
        if not doc:
            doc = doc_above(comments, starts, abs_off)
        fp = re.search(r"\(\s*\*\s*([A-Za-z_]\w*)\s*\)", stripped)
        if fp:
            out.append(FieldInfo(fp.group(1), stripped, "funcptr", doc, line))
            continue
        if re.search(r"\b(?:union|struct|class)\b", stripped):
            # 具名嵌套类型可追到子字段；匿名聚合体不可追 ⇒ NESTED
            named = re.search(r"\b(?:union|struct|class)\s+([A-Za-z_]\w*)", stripped)
            if named is None:
                out.append(FieldInfo(stripped, stripped, "anon", doc, line))
                continue
        if ":" in stripped and re.search(r":\s*[^:]+$", stripped):
            out.append(FieldInfo(stripped, stripped, "bitfield", doc, line))
            continue
        m = re.search(r"([A-Za-z_]\w*)\s*(\[[^\]]*\])?\s*$", stripped)
        if not m:
            continue
        name = m.group(1)
        type_text = stripped[:m.start(1)].strip()
        kind = "array" if m.group(2) else "scalar"
        out.append(FieldInfo(name, type_text, kind, doc, line))
    return tuple(out)


def parse_structs(code: str, comments: Sequence[CommentSpan],
                  starts: Sequence[int], rel: str) -> List[StructInfo]:
    """解析公共头里的结构体定义。"""
    out: List[StructInfo] = []
    for m in RE_STRUCT_DEF.finditer(code):
        close = find_matching(code, m.end() - 1, "{", "}")
        if close < 0:
            continue
        body = code[m.end():close]
        fields = parse_fields(body, m.end(), comments, starts)
        doc = doc_above(comments, starts, m.start())
        out.append(StructInfo(m.group(1), rel, line_of(starts, m.start()),
                              fields, doc))
    return out


def find_decls(code: str) -> List[Tuple[str, str, int]]:
    """解析公共头里的函数**声明**（以 ';' 收尾，不在函数体内）。返回 (名字, 形参文本, 位置)。"""
    bodies: List[Tuple[int, int]] = []
    for m in RE_IDENT_PAREN.finditer(code):
        name = m.group(1)
        if name in CPP_KEYWORDS or RE_MACRO_NAME.match(name):
            continue
        pclose = find_matching(code, m.end() - 1, "(", ")")
        if pclose < 0:
            continue
        j = skip_qualifiers(code, pclose + 1)
        if j < len(code) and code[j] == "{":
            bclose = find_matching(code, j, "{", "}")
            if bclose > 0:
                bodies.append((j, bclose))
    out: List[Tuple[str, str, int]] = []
    for m in RE_IDENT_PAREN.finditer(code):
        name = m.group(1)
        if name in CPP_KEYWORDS or RE_MACRO_NAME.match(name):
            continue
        pclose = find_matching(code, m.end() - 1, "(", ")")
        if pclose < 0:
            continue
        j = skip_qualifiers(code, pclose + 1)
        if j >= len(code) or code[j] != ";":
            continue
        if any(lo <= m.start() <= hi for lo, hi in bodies):
            continue                       # 函数体内部的调用不是声明
        out.append((name, code[m.end():pclose], m.start()))
    return out


def skip_qualifiers(code: str, j: int) -> int:
    """跳过后置限定符（const/noexcept/override/final）与尾返回类型。"""
    n = len(code)
    while True:
        while j < n and code[j] in " \t\r\n":
            j += 1
        m = re.match(r"(?:const|noexcept|override|final|volatile)\b", code[j:j + 24])
        if not m:
            break
        j += m.end()
    m = re.match(r"->\s*[A-Za-z_][\w:<>\s\*&]*?(?=\s*\{)", code[j:j + 200])
    if m:
        j += m.end()
    return j


def find_functions(code: str, rel: str, starts: Sequence[int]) -> List[FuncDef]:
    """解析 src/ 里的函数定义。"""
    out: List[FuncDef] = []
    n = len(code)
    pos = 0
    while True:
        m = RE_IDENT_PAREN.search(code, pos)
        if not m:
            break
        pos = m.end()
        name = m.group(1)
        if name in CPP_KEYWORDS or RE_MACRO_NAME.match(name):
            continue
        pre = code[:m.start()]
        pm = RE_TRAILING_IDENT.search(pre)
        if pm is None or pm.group(1) in CPP_KEYWORDS:
            continue
        pclose = find_matching(code, m.end() - 1, "(", ")")
        if pclose < 0:
            continue
        j = skip_qualifiers(code, pclose + 1)
        if j >= n or code[j] != "{":
            continue
        bclose = find_matching(code, j, "{", "}")
        if bclose < 0:
            continue
        out.append(FuncDef(name, rel, line_of(starts, j),
                            parse_params(code[m.end():pclose]),
                            code[j:bclose + 1], j, code))
        pos = bclose
    return out


# ── 台账 ─────────────────────────────────────────────────────────────────────

def load_ledger(path: str, cache: Optional[xmfs.XmSourceCache] = None) -> Dict[str, str]:
    """读台账：键 = 第一个空白分隔的 token，值 = 其后的自由文本理由。

    **抗 TOCTOU**：台账在 isfile 检查之后被并行删掉时，与"文件不存在"同义 ⇒
    返回空台账（不崩）。
    """
    if cache is None:
        cache = new_cache()
    out: Dict[str, str] = {}
    if not os.path.isfile(path):
        return out
    raw = cache.get(os.path.basename(path), path)
    if raw is None:
        return out
    for line in raw.split("\n"):
        text = line.strip()
        if not text or text.startswith("#"):
            continue
        parts = text.split(None, 1)
        key = parts[0].strip()
        reason = parts[1].strip() if len(parts) > 1 else ""
        if key:
            out[key] = reason
    return out


# ── 判据：类型定向绑定 ───────────────────────────────────────────────────────

class Binding(NamedTuple):
    """一个"类型确实是该结构体"的变量。"""

    var: str
    kind: str          # "ptr" | "value"


def bindings_for(func: FuncDef, type_name: str) -> List[Binding]:
    """取该函数里所有绑定到 type_name 的变量。

    ① 形参：类型是该结构体（或其指针/引用）；
    ② 局部副本：**由已绑定变量派生**（`T local = *opts;` / `T* p = opts;`）。

    为什么必须按类型绑定：同名变量不等于同类型——`OtherOpts* other` 里的 `other->x`
    与 `XmLinalgOpts* opts` 里的 `opts->x` 毫无关系，按名字算就是假绿（XK 教训①）。
    """
    out: List[Binding] = []
    for p in func.params:
        if p.base == type_name:
            out.append(Binding(p.name, "ptr" if p.is_ptr else "value"))
    bound = {b.var: b.kind for b in out}
    if not bound:
        return out
    decl_re = re.compile(
        r"(?<![A-Za-z0-9_])" + re.escape(type_name) +
        r"\s*(\*\s*)?(?:const\s+)?([A-Za-z_]\w*)\s*(?:=\s*([^;]*))?;")
    for _ in range(4):
        changed = False
        for m in decl_re.finditer(func.body):
            name = m.group(2)
            if name in bound:
                continue
            init = (m.group(3) or "").strip()
            if not init:
                continue
            if not any(re.search(r"(?<![A-Za-z0-9_])" + re.escape(v) + r"(?![A-Za-z0-9_])",
                                 init) for v in bound):
                continue
            kind = "ptr" if m.group(1) else "value"
            bound[name] = kind
            out.append(Binding(name, kind))
            changed = True
        if not changed:
            break
    return out


# ── 判据：读/写与守卫上下文 ──────────────────────────────────────────────────

def is_write_access(body: str, end: int) -> bool:
    """该访问是不是**写**（`o->x = v;` 是写，不算消费）。"""
    n = len(body)
    j = end
    while True:
        k = j
        while k < n and body[k] in " \t\r\n":
            k += 1
        if k < n and body[k] == "[":
            close = find_matching(body, k, "[", "]")
            if close < 0:
                break
            j = close + 1
            continue
        break
    k = j
    while k < n and body[k] in " \t\r\n":
        k += 1
    if k >= n:
        return False
    two = body[k:k + 2]
    if two in ("+=", "-=", "*=", "/=", "%=", "&=", "|=", "^=", "<<=", ">>="):
        return False                   # 读-改-写：旧值被读了，算消费
    if two in ("++", "--"):
        return False
    if body[k] == "=" and body[k + 1:k + 2] != "=":
        return True
    return False


def guard_context(code: str, pairs: Sequence[Tuple[int, int]],
                  pos: int) -> Tuple[bool, str]:
    """该位置是否位于条件分支体内，并给出守卫文本。

    判据：取最内层花括号，回看它前面最近的 `)` 及其配对 `(`，看 `(` 之前的关键字
    是不是 if/while/for/switch ⇒ 是则该块是条件分支，守卫 = 条件文本。
    """
    br = enclosing_brace(pairs, pos)
    if br is None:
        return (False, "")
    pre = code[:br[0]]
    rp = pre.rfind(")")
    if rp >= 0:
        lp = find_matching_open(code, rp)
        if lp >= 0:
            kw = RE_TRAILING_IDENT.search(code[:lp])
            keyword = kw.group(1) if kw else ""
            if keyword in ("if", "while", "for", "switch"):
                return (True, code[lp + 1:rp])
    if re.search(r"\belse\s*$", pre) or re.search(r"\b(?:case\b[^\n:]*|default)\s*:?\s*$", pre):
        # else / case 分支：守卫取更早那个 if 的条件
        for m in reversed(list(RE_IDENT_PAREN.finditer(pre))):
            if m.group(1) != "if":
                continue
            pclose = find_matching(pre, m.end() - 1, "(", ")")
            if pclose > 0:
                return (True, pre[m.end():pclose])
    return (False, "")


def extract_accesses(func: FuncDef, bindings: Sequence[Binding]) -> List[Access]:
    """取该函数里对绑定变量的全部字段访问。"""
    out: List[Access] = []
    pairs = brace_pairs(func.code)
    starts = line_index(func.code)
    for b in bindings:
        if b.kind == "ptr":
            pats = [re.compile(r"(?<![A-Za-z0-9_])" + re.escape(b.var) +
                               r"\s*->\s*([A-Za-z_]\w*)"),
                    re.compile(r"\(\s*\*\s*" + re.escape(b.var) +
                               r"\s*\)\s*\.\s*([A-Za-z_]\w*)")]
        else:
            pats = [re.compile(r"(?<![A-Za-z0-9_])" + re.escape(b.var) +
                               r"\s*\.\s*([A-Za-z_]\w*)")]
        for pat in pats:
            for m in pat.finditer(func.body):
                fld = m.group(1)
                write = is_write_access(func.body, m.end())
                cond, guard = guard_context(func.code, pairs, func.body_pos + m.start())
                out.append(Access(fld, write, line_of(starts, func.body_pos + m.start()),
                                  cond, guard))
    return out


def guard_mentions(guard: str, field: str) -> bool:
    """守卫文本里是否提到了该字段（按标识符边界，避免 x 命中 xy）。"""
    if not guard:
        return False
    return bool(re.search(r"(?<![A-Za-z0-9_])" + re.escape(field) +
                          r"(?![A-Za-z0-9_])", guard))


# ── 判据：整体外传（ESCAPE）──────────────────────────────────────────────────

def find_escapes(func: FuncDef, bindings: Sequence[Binding]) -> List[Tuple[str, int]]:
    """找出"把整个结构体传给别的函数"的调用点。"""
    out: List[Tuple[str, int]] = []
    seen: Set[str] = set()
    for m in RE_IDENT_PAREN.finditer(func.body):
        name = m.group(1)
        if name in CPP_KEYWORDS or name in seen:
            continue
        pclose = find_matching(func.body, m.end() - 1, "(", ")")
        if pclose < 0:
            continue
        args = func.body[m.end():pclose]
        for b in bindings:
            if re.search(r"(?<![A-Za-z0-9_])" + re.escape(b.var) +
                         r"(?![A-Za-z0-9_])", args):
                seen.add(name)
                out.append((name, m.start()))
                break
    return out


def last_component(name: str) -> str:
    """取限定名的最后一段（xm::linalg::PrecheckMatrix -> PrecheckMatrix）。"""
    return name.split("::")[-1]


# ── 判据：死配置指针形参 ─────────────────────────────────────────────────────

def is_discarded(func: FuncDef, param: str) -> Tuple[bool, bool]:
    """该形参在实现里是否被**整条丢弃**。返回 (是否丢弃, 是否显式 (void) 丢弃)。"""
    body = func.body
    explicit = re.search(r"\(\s*void\s*\)\s*" + re.escape(param) + r"\s*;", body) is not None
    masked = re.sub(r"\(\s*void\s*\)\s*" + re.escape(param) + r"\s*;", " ", body)
    used = re.search(r"(?<![A-Za-z0-9_])" + re.escape(param) + r"(?![A-Za-z0-9_])",
                     masked) is not None
    return (not used, explicit)


# ── 扫描结果模型 ─────────────────────────────────────────────────────────────

class StructResult(NamedTuple):
    """一个版本化结构体的判定结果。"""

    struct: StructInfo
    is_option: bool
    option_reason: str
    consumer_count: int
    public_entries: int
    missing_entries: Tuple[str, ...]
    verdicts: Tuple[Tuple[str, str, int, str], ...]   # (字段, 类别, 读点数, 说明)


class Finding(NamedTuple):
    """一条发现。"""

    level: str          # RED | WARN
    code: str
    key: str
    rel: str
    line: int
    message: str


class ScanResult(NamedTuple):
    headers: int
    structs: Tuple[StructInfo, ...]
    results: Tuple[StructResult, ...]
    findings: Tuple[Finding, ...]
    stats: Dict[str, int]


# ── 主判据 ───────────────────────────────────────────────────────────────────

def is_option_struct(st: StructInfo) -> Tuple[bool, str]:
    """该版本化结构体是不是"选项型"（调用方填、库里消费）。"""
    if any(st.name.endswith(sfx) for sfx in OPTION_NAME_SUFFIX):
        return (True, "名称后缀符合选项型约定")
    if any(mark in st.doc for mark in OPTION_DOC_MARKS):
        return (True, "文档自称选项结构")
    return (False, "名称与文档均非选项型（按输出型处理：库写、库外读）")


def is_config_like(st: StructInfo) -> bool:
    """该结构体是不是"配置型"（死配置指针形参的判定范围）。"""
    if any(st.name.endswith(sfx) for sfx in CONFIG_NAME_SUFFIX):
        return True
    return any(mark in st.doc for mark in CONFIG_DOC_MARKS)


def analyze(root: str, ledgers: Dict[str, Dict[str, str]],
            cache: Optional[xmfs.XmSourceCache] = None) -> ScanResult:
    """跑整道门禁的判据。

    **集合类判据按新集合判断**：公共头集合与实现集合都是判据的输入（"某结构的
    字段有没有被消费"的分母是实现集合），已消失的文件不进集合 ⇒ 按**新集合**
    重新判断——既不当成"少一个文件所以更绿"，也不留在集合里造假红。
    """
    if cache is None:
        cache = new_cache()
    inc_dir = os.path.join(root, "include", "XMath")
    src_dir = os.path.join(root, "src")
    header_files = iter_files(root, "include/XMath", HDR_EXTS)
    src_files = iter_files(root, "src", CPP_EXTS + SRC_EXTRA)

    structs: List[StructInfo] = []
    n_headers_read = 0
    for full in header_files:
        rel = os.path.relpath(full, root).replace("\\", "/")
        text = cache.get(rel, full)
        if text is None:
            continue                        # 文件已消失：不进头集合
        n_headers_read += 1
        code, comments = scan_source(text)
        starts = line_index(text)
        structs += parse_structs(code, comments, starts, rel)

    funcs: List[FuncDef] = []
    n_src_read = 0
    for full in src_files:
        rel = os.path.relpath(full, root).replace("\\", "/")
        text = cache.get(rel, full)
        if text is None:
            continue                        # 文件已消失：不进实现集合
        n_src_read += 1
        code, _comments = scan_source(text)
        starts = line_index(text)
        funcs += find_functions(code, rel, starts)

    # 公共头的函数声明（用于"公共入口是否全部落地"与"死配置指针形参"）
    decls: List[Tuple[str, str, int, str, int]] = []
    for full in header_files:
        rel = os.path.relpath(full, root).replace("\\", "/")
        text = cache.get(rel, full)
        if text is None:
            continue                        # 文件已消失：不进头集合
        code, _comments = scan_source(text)
        starts = line_index(text)
        for name, params, pos in find_decls(code):
            decls.append((name, params, pos, rel, line_of(starts, pos)))

    func_index: Dict[str, List[FuncDef]] = {}
    for f in funcs:
        func_index.setdefault(f.name, []).append(f)

    findings: List[Finding] = []
    stats: Dict[str, int] = {
        # 读数按**实际读到的**文件计（集合类读数与集合一致：消失的文件不在其中）。
        "headers": n_headers_read,
        "src_files": n_src_read,
        "structs": len(structs),
        "versioned": 0,
        "option_structs": 0,
        "option_fields": 0,
        "consumers": 0,
        "public_entries": 0,
    }

    results: List[StructResult] = []
    for st in structs:
        if not st.versioned:
            continue
        stats["versioned"] += 1
        is_opt, reason = is_option_struct(st)
        consumers = [f for f in funcs if any(p.base == st.name for p in f.params)]
        entries = [(n, p) for (n, p, _pos, _r, _l) in decls
                   if any(pp.base == st.name for pp in parse_params(p))]
        missing: List[str] = []
        for name, _params in entries:
            if not any(f.name == name for f in funcs):
                missing.append(name)
        stats["consumers"] += len(consumers)
        stats["public_entries"] += len(entries)
        if is_opt:
            stats["option_structs"] += 1
            stats["option_fields"] += len(st.fields)
        verdicts: List[Tuple[str, str, int, str]] = []
        if is_opt:
            verdicts = judge_struct(st, consumers, entries, missing, func_index)
        results.append(StructResult(st, is_opt, reason, len(consumers),
                                    len(entries), tuple(missing), tuple(verdicts)))

    # 死配置指针形参
    findings += judge_params(decls, funcs, structs, ledgers[LEDGER_PARAM])

    # 字段级判定的台账套用
    for res in results:
        if not res.is_option:
            continue
        for field, cat, nreads, detail in res.verdicts:
            key = "%s.%s" % (res.struct.name, field)
            if cat == CAT_CONSUMED:
                continue
            if cat == CAT_DEAD:
                findings += judge_dead_field(res, field, key, ledgers)
            elif cat == CAT_ESCAPE:
                if key in ledgers[LEDGER_ESCAPE]:
                    findings.append(Finding(
                        WARN, CAT_ESCAPE, key, res.struct.rel, res.struct.line,
                        "外传待判读（已登记进 %s）：%s" % (
                            os.path.basename(LEDGER_ESCAPE), detail)))
                else:
                    findings.append(Finding(
                        WARN, CODE_ESCAPE_UNLOGGED, key, res.struct.rel,
                        res.struct.line,
                        "外传待判读但未登记进 %s：%s" % (
                            os.path.basename(LEDGER_ESCAPE), detail)))
            else:
                findings.append(Finding(
                    WARN, cat, key, res.struct.rel, res.struct.line,
                    "%s：%s" % (cat, detail)))

    # 悬空台账条目（字段已被消费 ⇒ 登记已失效）
    live = set()
    for res in results:
        for field, cat, _n, _d in res.verdicts:
            if cat in (CAT_DEAD, CAT_ESCAPE):
                live.add("%s.%s" % (res.struct.name, field))
    for key, reason in sorted(ledgers[LEDGER_BASELINE].items()):
        if key not in live:
            findings.append(Finding(
                WARN, CODE_STALE, key, "tools/gates/deadopts-baseline.txt", 0,
                "基线条目已失效（该字段已被消费或已不在扫描面）：请删除该行%s"
                % (("（理由：%s）" % reason) if reason else "")))

    return ScanResult(len(header_files), tuple(structs), tuple(results),
                      tuple(findings), stats)


def judge_struct(st: StructInfo, consumers: Sequence[FuncDef],
                 entries: Sequence[Tuple[str, str]], missing: Sequence[str],
                 func_index: Dict[str, List[FuncDef]]
                 ) -> List[Tuple[str, str, int, str]]:
    """判定一个选项结构体的每个字段。"""
    # 1) 沿"整体外传"追可达的实现函数（传递闭包）
    reachable: List[FuncDef] = []
    unknown_escape = ""
    visited: Set[str] = set()
    queue: List[Tuple[FuncDef, int]] = [(f, 0) for f in consumers]
    while queue:
        f, depth = queue.pop(0)
        if f.rel + "#" + f.name in visited:
            continue
        visited.add(f.rel + "#" + f.name)
        reachable.append(f)
        if depth >= MAX_ESCAPE_DEPTH:
            continue
        bindings = bindings_for(f, st.name)
        if not bindings:
            continue
        for callee, _pos in find_escapes(f, bindings):
            target = None
            for cand in func_index.get(last_component(callee), []):
                if any(p.base == st.name for p in cand.params):
                    target = cand
                    break
            if target is not None:
                queue.append((target, depth + 1))
            elif not unknown_escape:
                unknown_escape = callee

    # 2) 收集各字段的读点
    reads: Dict[str, List[Access]] = {}
    writes: Dict[str, int] = {}
    for f in reachable:
        bindings = bindings_for(f, st.name)
        for acc in extract_accesses(f, bindings):
            if acc.is_write:
                writes[acc.field] = writes.get(acc.field, 0) + 1
            else:
                reads.setdefault(acc.field, []).append(acc)

    # 3) 逐字段裁决
    out: List[Tuple[str, str, int, str]] = []
    for field in st.fields:
        if field.kind == "funcptr":
            out.append((field.name, CAT_MUTATOR, 0,
                        "函数指针字段（调用方式是间接的，静态判据看不到其被调用"))
            continue
        if field.kind in ("anon", "bitfield"):
            out.append((field.name, CAT_NESTED, 0,
                        "匿名聚合体/位域（子字段不可静态归因）"))
            continue
        accs = reads.get(field.name, [])
        if accs:
            if all(a.conditional and not guard_mentions(a.guard, field.name)
                   for a in accs):
                out.append((field.name, CAT_COND, len(accs),
                            "仅在备用分支读到（守卫未提及该字段）⇒ 读点不足以判定"))
            else:
                out.append((field.name, CAT_CONSUMED, len(accs),
                            "被消费（读点 %d 处）" % len(accs)))
            continue
        wcount = writes.get(field.name, 0)
        if unknown_escape:
            out.append((field.name, CAT_ESCAPE, 0,
                        "整体外传给 `%s`（读点不可见）" % unknown_escape))
            continue
        if missing:
            out.append((field.name, CAT_PENDING, 0,
                        "公共入口未落地（%s）⇒ 无法判定" % "、".join(missing)))
            continue
        out.append((field.name, CAT_DEAD, 0,
                    "在 %d 个消费函数体内从未被读取（仅有 %d 处写）"
                    % (len(reachable), wcount)))
    return out


def judge_dead_field(res: StructResult, field: str, key: str,
                     ledgers: Dict[str, Dict[str, str]]) -> List[Finding]:
    """对一个"判死"的字段套用台账（双登记 fail-closed）。"""
    st = res.struct
    fi = None
    for f in st.fields:
        if f.name == field:
            fi = f
            break
    doc = fi.doc if fi is not None else ""
    reserved_marked = any(mark in doc for mark in RESERVE_MARKS)
    in_reserved = key in ledgers[LEDGER_RESERVED]
    in_baseline = key in ledgers[LEDGER_BASELINE]
    detail = ""
    for f2, cat, _n, d in res.verdicts:
        if f2 == field:
            detail = d
            break
    if reserved_marked and in_reserved:
        return []
    if reserved_marked and not in_reserved:
        return [Finding(
            RED, CODE_MISMATCH, key, st.rel, fi.line if fi else st.line,
            "公共头该字段自称预留/保留，但未登记进 %s ⇒ 照红"
            "（双登记缺一不可：门禁不得因有人忘了登记而变绿）"
            % os.path.basename(LEDGER_RESERVED))]
    if in_reserved and not reserved_marked:
        return [Finding(
            RED, CODE_MISMATCH, key, st.rel, fi.line if fi else st.line,
            "已登记进 %s，但公共头该字段的 doc 未自称预留/保留 ⇒ 照红"
            "（双登记缺一不可：门禁不得因注释被撤而继续绿）"
            % os.path.basename(LEDGER_RESERVED))]
    if in_baseline:
        return []
    return [Finding(
        RED, CODE_DEADOPT, key, st.rel, fi.line if fi else st.line,
        "死选项：调用方填了却从未被消费（%s）" % detail)]


def judge_params(decls: Sequence[Tuple[str, str, int, str, int]],
                 funcs: Sequence[FuncDef], structs: Sequence[StructInfo],
                 param_ledger: Dict[str, str]) -> List[Finding]:
    """判定死配置指针形参（形参是配置型结构体的指针，实现里整条丢弃）。"""
    by_name = {s.name: s for s in structs}
    out: List[Finding] = []
    for name, params_text, _pos, rel, line in decls:
        impls = [f for f in funcs if f.name == name]
        if not impls:
            continue                       # 无实现：属"幽灵 API"，不是本门禁的判据
        for p in parse_params(params_text):
            if not p.is_ptr:
                continue
            st = by_name.get(p.base)
            if st is None or not is_config_like(st):
                continue
            key = "%s.%s" % (name, p.name)
            discarded = False
            explicit = False
            for impl in impls:
                d, e = is_discarded(impl, p.name)
                discarded = discarded or d
                explicit = explicit or e
            if not discarded:
                continue
            if key in param_ledger:
                continue
            reason = "实现里显式 `(void)%s;` 整条丢弃" % p.name if explicit \
                else "实现里从未解引用该指针"
            out.append(Finding(
                RED, CODE_DEADPARAM, key, rel, line,
                "死配置指针形参：%s（%s）" % (p.text, reason)))
    return out


# ── 报告 ─────────────────────────────────────────────────────────────────────

def report(scan: ScanResult, ledgers: Dict[str, Dict[str, str]]) -> None:
    """打印扫描面、逐结构体结果与发现。"""
    st = scan.stats
    emit("deadopts: 扫描面 公共头 %d 个 / 版本化结构体 %d 个 / 选项结构体 %d 个 / 选项字段 %d 个"
         % (st["headers"], st["versioned"], st["option_structs"], st["option_fields"]))
    emit("deadopts: 实现文件 %d 个 / 消费函数 %d 处 / 公共入口 %d 处"
         % (st["src_files"], st["consumers"], st["public_entries"]))
    for res in scan.results:
        tag = "选项结构体" if res.is_option else "非选项型（输出型，不在判红域）"
        emit("")
        emit("[%s] %s  %s:%d  字段 %d 个  消费函数 %d 个  公共入口 %d 个%s"
             % (tag, res.struct.name, res.struct.rel, res.struct.line,
                len(res.struct.fields), res.consumer_count, res.public_entries,
                ("  未落地入口：%s" % "、".join(res.missing_entries))
                if res.missing_entries else ""))
        if not res.is_option:
            emit("      判定依据：%s" % res.option_reason)
            continue
        for field, cat, nreads, detail in res.verdicts:
            mark = {"CONSUMED": "OK  ", "DEAD": "RED ", "COND": "WARN",
                    "ESCAPE": "WARN", "MUTATOR": "WARN", "NESTED": "WARN",
                    "PENDING_IMPL": "WARN"}.get(cat, "WARN")
            emit("      %s %-16s %s" % (mark, field, detail))
    emit("")
    reds = [f for f in scan.findings if f.level == RED]
    warns = [f for f in scan.findings if f.level == WARN]
    if reds:
        emit("判红 %d 条：" % len(reds))
        for f in reds:
            emit("  RED  %-16s %-28s %s:%d  %s"
                 % (f.code, f.key, f.rel, f.line, f.message))
    if warns:
        emit("告警 %d 条（不判红，但不许静默）：" % len(warns))
        for f in warns:
            emit("  WARN %-16s %-28s %s:%d  %s"
                 % (f.code, f.key, f.rel, f.line, f.message))
    if not reds and not warns:
        emit("未发现死选项。")
    emit("")
    emit("台账：基线 %d 条 / 预留 %d 条 / 外传 %d 条 / 死参数 %d 条"
         % (len(ledgers[LEDGER_BASELINE]), len(ledgers[LEDGER_RESERVED]),
            len(ledgers[LEDGER_ESCAPE]), len(ledgers[LEDGER_PARAM])))


# ── 基线写入（只写于显式 --write-baseline）──────────────────────────────────

BASELINE_HEADER = """# XMath 死选项基线（字段级存量）
#
# 语义：登记**当前确实是死选项**的字段（调用方填了却从未被消费）。
# 键格式：<结构体>.<字段>（**不依赖行号**，抗漂移）；首个空白后的文本是理由（可省）。
# 纪律：本文件**只写于显式 --write-baseline**（由负责人在集成点统一再生），
#       门禁平时只读。豁免只对"当前确实判死"的字段生效；
#       条目失效（字段已被消费）时门禁会报 STALE，请删掉该行。
# 取值：<结构体>.<字段> [理由]
"""


def write_baseline(root: str, scan: ScanResult) -> int:
    """把当前判死的字段写进基线（**只写基线**，其余三张台账由人手改）。"""
    keys: List[str] = []
    for res in scan.results:
        if not res.is_option:
            continue
        for field, cat, _n, _d in res.verdicts:
            if cat == CAT_DEAD:
                keys.append("%s.%s" % (res.struct.name, field))
    path = os.path.join(root, LEDGER_BASELINE.replace("/", os.sep))
    old = load_ledger(path)
    lines = [BASELINE_HEADER.rstrip("\n")]
    for key in sorted(keys):
        reason = old.get(key, "")
        lines.append("%s%s" % (key, ("  " + reason) if reason else ""))
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    added = [k for k in sorted(keys) if k not in old]
    removed = [k for k in sorted(old) if k not in keys]
    emit("deadopts: 已写基线 %s（%d 条）" % (LEDGER_BASELINE, len(keys)))
    if added:
        emit("  新增 %d 条：%s" % (len(added), "、".join(added)))
    if removed:
        emit("  移除 %d 条（债已还或已不在扫描面）：%s" % (len(removed), "、".join(removed)))
    return 0


# ── 自测 ─────────────────────────────────────────────────────────────────────

def _mk_tree(base: str, header: str, impl: str,
             ledgers: Optional[Dict[str, List[str]]] = None) -> str:
    """在临时目录里造一棵最小仓（include/XMath + src + tools/gates）。"""
    inc = os.path.join(base, "include", "XMath", "Test")
    src = os.path.join(base, "src", "Test")
    gates = os.path.join(base, "tools", "gates")
    for d in (inc, src, gates):
        os.makedirs(d, exist_ok=True)
    with open(os.path.join(inc, "Opts.h"), "w", encoding="utf-8", newline="\n") as f:
        f.write(header)
    with open(os.path.join(src, "Impl.cpp"), "w", encoding="utf-8", newline="\n") as f:
        f.write(impl)
    ledgers = ledgers or {}
    for rel in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM):
        path = os.path.join(base, rel.replace("/", os.sep))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        rows = ledgers.get(rel, [])
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(rows) + ("\n" if rows else ""))
    return base


def _hdr(struct_body: str, doc: str = "选项结构体") -> str:
    return ("#ifndef XMATH_TEST_OPTS_H\n#define XMATH_TEST_OPTS_H\n"
            "/**\n * @brief %s。\n */\ntypedef struct XmTestOpts {\n%s} XmTestOpts;\n"
            "XmStatus XmTest_Run(const XmTestOpts* opts);\n"
            "XmStatus XmTest_Other(const XmTestOpts* opts);\n"
            "#endif\n" % (doc, struct_body))


def _keys(findings: Sequence[Finding], code: str) -> List[str]:
    return sorted(f.key for f in findings if f.code == code)


def selftest() -> int:
    """判据自测：正例必须命中、反例必须不命中。跑的是**真实的判据**。

    为何内建：判据被改坏时门禁不会自己喊疼——收紧正则漏掉真违规与放宽正则引入假红，
    两种都表现为"门禁绿"。用例跑的是**真实的分析函数**，不是复制的判定逻辑。
    """
    failures = 0
    total = 0

    def check(cid: str, desc: str, cond: bool) -> None:
        nonlocal failures, total
        total += 1
        if not cond:
            failures += 1
            emit("selftest FAILED %s %s" % (cid, desc))

    with tempfile.TemporaryDirectory(prefix="xmath_deadopts_selftest_") as tmp:
        # ── 用例组 1：字段级判据 ──────────────────────────────────────────
        body = ("    uint32_t structSize;   ///< 结构尺寸\n"
                "    int64_t  maxIter;      ///< 最大迭代数\n"
                "    int64_t  deadField;    ///< 写了从不读\n"
                "    int64_t  writeOnly;    ///< 只写不读\n")
        impl = ("XmStatus XmTest_Run(const XmTestOpts* opts)\n"
                "{\n"
                "    if (opts == nullptr) { return XM_BAD_PARAM; }\n"
                "    if (opts->structSize == 0) { return XM_BAD_PARAM; }\n"
                "    const int64_t n = opts->maxIter;   /* 读 maxIter */\n"
                "    (void)n;\n"
                "    opts->writeOnly = 1;               /* 只写不读 */\n"
                "    opts->deadField = 2;               /* 写了从不读 */\n"
                "    return XM_OK;\n"
                "}\n"
                "XmStatus XmTest_Other(const XmTestOpts* opts)\n"
                "{\n"
                "    (void)opts;                        /* 整条丢弃 */\n"
                "    return XM_OK;\n"
                "}\n")
        root = _mk_tree(os.path.join(tmp, "g1"), _hdr(body), impl)
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        reds = _keys(scan.findings, CODE_DEADOPT)
        check("DO-P1", "写了从不读的字段必须判死", "XmTestOpts.deadField" in reds)
        check("DO-P2", "只写不读的字段必须判死", "XmTestOpts.writeOnly" in reds)
        check("DO-N1", "被读过的字段不得判死", "XmTestOpts.maxIter" not in reds)
        check("DO-N2", "structSize 被读，不得判死", "XmTestOpts.structSize" not in reds)
        check("DO-N3", "判死集合恰好两个", len(reds) == 2)

        # ── 用例组 2：只写不读不算消费（写点必须不计读点）─────────────────
        impl2 = ("XmStatus XmTest_Run(const XmTestOpts* opts)\n"
                 "{\n"
                 "    opts->maxIter = 5;                 /* 只写 */\n"
                 "    return XM_OK;\n"
                 "}\n"
                 "XmStatus XmTest_Other(const XmTestOpts* opts)\n"
                 "{\n"
                 "    (void)opts;\n"
                 "    return XM_OK;\n"
                 "}\n")
        root = _mk_tree(os.path.join(tmp, "g2"), _hdr(body), impl2)
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        reds = _keys(scan.findings, CODE_DEADOPT)
        check("DO-P3", "只写不读必须判死（写不算消费）", "XmTestOpts.maxIter" in reds)

        # ── 用例组 3：类型定向绑定（同名不同型不得算消费）──────────────────
        body3 = body.replace("int64_t  deadField;    ///< 写了从不读",
                             "int64_t  deadField;    ///< 写了从不读")
        impl3 = ("struct OtherOpts { int64_t deadField; };\n"
                 "static void helper(OtherOpts* other)\n"
                 "{\n"
                 "    other->deadField = 7;   /* 同名不同型：不算消费 */\n"
                 "}\n"
                 "XmStatus XmTest_Run(const XmTestOpts* opts)\n"
                 "{\n"
                 "    const int64_t n = opts->maxIter;\n"
                 "    (void)n;\n"
                 "    OtherOpts o;\n"
                 "    o.deadField = 0;\n"
                 "    helper(&o);\n"
                 "    return XM_OK;\n"
                 "}\n"
                 "XmStatus XmTest_Other(const XmTestOpts* opts)\n"
                 "{\n"
                 "    (void)opts;\n"
                 "    return XM_OK;\n"
                 "}\n")
        root = _mk_tree(os.path.join(tmp, "g3"), _hdr(body3), impl3)
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        reds = _keys(scan.findings, CODE_DEADOPT)
        check("DO-P4", "同名不同型的访问不得算消费",
              "XmTestOpts.deadField" in reds)

        # ── 用例组 4：COND（仅备用分支读到 ⇒ 告警不判红）──────────────────
        body4 = ("    uint32_t structSize;   ///< 结构尺寸\n"
                 "    int64_t  condField;    ///< 仅在备用分支读到\n")
        impl4 = ("XmStatus XmTest_Run(const XmTestOpts* opts)\n"
                 "{\n"
                 "    if (opts->structSize > 0) {\n"
                 "        const int64_t v = opts->condField;  /* 守卫未提及该字段 */\n"
                 "        (void)v;\n"
                 "    }\n"
                 "    return XM_OK;\n"
                 "}\n"
                 "XmStatus XmTest_Other(const XmTestOpts* opts)\n"
                 "{\n"
                 "    (void)opts;\n"
                 "    return XM_OK;\n"
                 "}\n")
        root = _mk_tree(os.path.join(tmp, "g4"), _hdr(body4), impl4)
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        reds = _keys(scan.findings, CODE_DEADOPT)
        warns = _keys(scan.findings, CAT_COND)
        check("DO-P5", "仅备用分支读到的字段不得判红",
              "XmTestOpts.condField" not in reds)
        check("DO-P6", "仅备用分支读到的字段必须进 COND 告警",
              "XmTestOpts.condField" in warns)

        # ── 用例组 5：MUTATOR（函数指针字段 ⇒ 告警不判红）──────────────────
        body5 = ("    uint32_t structSize;   ///< 结构尺寸\n"
                 "    void     (*onStep)(int64_t); ///< 回调\n")
        impl5 = ("XmStatus XmTest_Run(const XmTestOpts* opts)\n"
                 "{\n"
                 "    (void)opts;\n"
                 "    return XM_OK;\n"
                 "}\n")
        root = _mk_tree(os.path.join(tmp, "g5"), _hdr(body5), impl5)
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        reds = _keys(scan.findings, CODE_DEADOPT)
        warns = _keys(scan.findings, CAT_MUTATOR)
        check("DO-P7", "函数指针字段不得判红", "XmTestOpts.onStep" not in reds)
        check("DO-P8", "函数指针字段必须进 MUTATOR 告警",
              "XmTestOpts.onStep" in warns)

        # ── 用例组 6：ESCAPE（整体外传 ⇒ 告警不判红）──────────────────────
        body6 = ("    uint32_t structSize;   ///< 结构尺寸\n"
                 "    int64_t  escField;     ///< 外传后可能被读\n")
        impl6 = ("extern void unknownSink(const XmTestOpts* o);\n"
                 "XmStatus XmTest_Run(const XmTestOpts* opts)\n"
                 "{\n"
                 "    unknownSink(opts);      /* 整体外传 */\n"
                 "    return XM_OK;\n"
                 "}\n")
        root = _mk_tree(os.path.join(tmp, "g6"), _hdr(body6), impl6)
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        reds = _keys(scan.findings, CODE_DEADOPT)
        warns = _keys(scan.findings, CODE_ESCAPE_UNLOGGED)
        check("DO-P9", "整体外传的字段不得判红", "XmTestOpts.escField" not in reds)
        check("DO-P10", "未登记的外传必须报 ESCAPE_UNLOGGED",
              "XmTestOpts.escField" in warns)

        # ── 用例组 7：双登记（预留）────────────────────────────────────────
        body7 = ("    uint32_t structSize;   ///< 结构尺寸\n"
                 "    uint8_t  reserved;     ///< 预留；当前不生效\n"
                 "    int64_t  plainDead;    ///< 真的死选项\n")
        impl7 = ("XmStatus XmTest_Run(const XmTestOpts* opts)\n"
                 "{\n"
                 "    (void)opts;\n"
                 "    return XM_OK;\n"
                 "}\n"
                 "XmStatus XmTest_Other(const XmTestOpts* opts)\n"
                 "{\n"
                 "    (void)opts;\n"
                 "    return XM_OK;\n"
                 "}\n")
        # 7a：doc 自称预留但未登记 ⇒ 照红 + MISMATCH
        root = _mk_tree(os.path.join(tmp, "g7a"), _hdr(body7), impl7)
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        mism = _keys(scan.findings, CODE_MISMATCH)
        check("DO-P11", "doc 自称预留但未登记 ⇒ 照红（MISMATCH）",
              "XmTestOpts.reserved" in mism)
        # 7b：台账 + doc 双登记 ⇒ 豁免
        root = _mk_tree(os.path.join(tmp, "g7b"), _hdr(body7), impl7,
                        {LEDGER_RESERVED: ["XmTestOpts.reserved"]})
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        mism = _keys(scan.findings, CODE_MISMATCH)
        reds = _keys(scan.findings, CODE_DEADOPT)
        check("DO-N4", "双登记齐全 ⇒ 预留字段不判红",
              "XmTestOpts.reserved" not in mism and "XmTestOpts.reserved" not in reds)
        # 7c：台账有、doc 无 ⇒ 照红 + MISMATCH
        root = _mk_tree(os.path.join(tmp, "g7c"), _hdr(body7), impl7,
                        {LEDGER_RESERVED: ["XmTestOpts.plainDead"]})
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        mism = _keys(scan.findings, CODE_MISMATCH)
        check("DO-P12", "台账有而 doc 无 ⇒ 照红（MISMATCH）",
              "XmTestOpts.plainDead" in mism)
        # 7d：普通字段登记进预留台账 ⇒ 不得被它赦免
        check("DO-P13", "预留台账不得赦免非预留字段",
              "XmTestOpts.plainDead" in _keys(scan.findings, CODE_MISMATCH))

        # ── 用例组 8：基线豁免 ────────────────────────────────────────────
        root = _mk_tree(os.path.join(tmp, "g8"), _hdr(body), impl,
                        {LEDGER_BASELINE: ["XmTestOpts.deadField  存量债"]})
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        reds = _keys(scan.findings, CODE_DEADOPT)
        check("DO-N5", "已登记基线的死选项不判红",
              "XmTestOpts.deadField" not in reds)
        check("DO-N6", "未登记的同结构体死选项仍判红",
              "XmTestOpts.writeOnly" in reds)

        # ── 用例组 9：死配置指针形参 ──────────────────────────────────────
        body9 = ("    uint32_t structSize;   ///< 结构尺寸\n"
                 "    int64_t  maxIter;      ///< 最大迭代数\n")
        impl9 = ("XmStatus XmTest_Run(const XmTestOpts* opts)\n"
                 "{\n"
                 "    (void)opts;             /* 整条丢弃 */\n"
                 "    return XM_OK;\n"
                 "}\n"
                 "XmStatus XmTest_Other(const XmTestOpts* opts)\n"
                 "{\n"
                 "    (void)opts;\n"
                 "    return XM_OK;\n"
                 "}\n")
        root = _mk_tree(os.path.join(tmp, "g9"), _hdr(body9), impl9)
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        params = _keys(scan.findings, CODE_DEADPARAM)
        check("DO-P14", "被整条丢弃的配置指针形参必须判红",
              "XmTest_Run.opts" in params)
        check("DO-P15", "第二个被丢弃的形参也必须报出",
              "XmTest_Other.opts" in params)
        # 9b：登记进死参数台账 ⇒ 不判红
        root = _mk_tree(os.path.join(tmp, "g9b"), _hdr(body9), impl9,
                        {LEDGER_PARAM: ["XmTest_Run.opts", "XmTest_Other.opts"]})
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        check("DO-N7", "已登记的死配置指针形参不判红",
              not _keys(scan.findings, CODE_DEADPARAM))

        # ── 用例组 10：输出型结构体不得判红 ──────────────────────────────
        body10 = ("    uint32_t structSize;   ///< 结构尺寸\n"
                  "    int64_t  workspaceWords; ///< 工作区长度\n")
        hdr10 = ("#ifndef XMATH_TEST_OPTS_H\n#define XMATH_TEST_OPTS_H\n"
                 "/**\n * @brief 容量查询结果。\n */\ntypedef struct XmTestQuery {\n%s"
                 "} XmTestQuery;\n#endif\n" % body10)
        root = _mk_tree(os.path.join(tmp, "g10"), hdr10, impl9)
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        check("DO-N8", "输出型结构体不得判红",
              not _keys(scan.findings, CODE_DEADOPT))

        # ── 用例组 11：公共入口未落地 ⇒ 降级为待判读（不判红）─────────────
        impl11 = ("XmStatus XmTest_Run(const XmTestOpts* opts)\n"
                  "{\n"
                  "    (void)opts;\n"
                  "    return XM_OK;\n"
                  "}\n"
                  "/* XmTest_Other 已声明但未落地 ⇒ 该结构体的死选项不可判定 */\n")
        root = _mk_tree(os.path.join(tmp, "g11"), _hdr(body), impl11)
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        reds = _keys(scan.findings, CODE_DEADOPT)
        warns = _keys(scan.findings, CAT_PENDING)
        check("DO-N9", "公共入口未落地时不得判红（不可判定）",
              "XmTestOpts.deadField" not in reds)
        check("DO-P16", "公共入口未落地必须进 PENDING_IMPL 告警",
              "XmTestOpts.deadField" in warns)

        # ── 用例组 12：悬空基线条目必须报 STALE ───────────────────────────
        root = _mk_tree(os.path.join(tmp, "g12"), _hdr(body), impl,
                        {LEDGER_BASELINE: ["XmTestOpts.maxIter  早已被消费"]})
        led = {k: load_ledger(os.path.join(root, k.replace("/", os.sep)))
               for k in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE, LEDGER_PARAM)}
        scan = analyze(root, led)
        stales = _keys(scan.findings, CODE_STALE)
        check("DO-P17", "已失效的基线条目必须报 STALE",
              "XmTestOpts.maxIter" in stales)
        check("DO-N10", "仍成立的基线条目不得报 STALE",
              "XmTestOpts.deadField" not in stales)

    # ── TOCTOU 端到端：文件在"列举后、读取前"被并行删掉 => 不得崩溃 ──
    # 为什么要专门造这个场景：门禁与并行组员同时跑在同一棵树上，组员删文件会让
    # "列目录 -> 读文件"之间的窗口里文件消失 => 未捕获的 FileNotFoundError =>
    # **门禁崩掉**（退出码非 0、无任何报告）。上层看到的是"门禁红了"，却分不清
    # 是"判据失败"还是"工具崩了"——那是最坏的一类不可诊断失败。
    with tempfile.TemporaryDirectory(prefix="xmath_deadopts_vanish_") as vtmp:
        vroot = _mk_tree(vtmp, _hdr("    int64_t  maxIter;   ///< 读它\n"),
                         "XmStatus XmTest_Run(const XmTestOpts* opts)\n"
                         "{\n    const int64_t n = opts->maxIter; (void)n;\n"
                         "    return XM_OK;\n}\n")
        orig_read = read_text

        def vanishing_read(path: str) -> str:
            try:
                os.remove(path)      # 模拟并行组员在列举与读取之间删掉了文件
            except OSError:
                pass
            return orig_read(path)

        globals()["read_text"] = vanishing_read
        try:
            vcache = new_cache()
            vled = {rel: load_ledger(os.path.join(vroot, rel.replace("/", os.sep)), vcache)
                    for rel in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE,
                                LEDGER_PARAM)}
            crashed = False
            try:
                analyze(vroot, vled, vcache)
            except Exception:                 # 崩了就是失败（不是"没发现问题"）
                crashed = True
            check("DO-T1", "TOCTOU：文件在列举后消失时门禁不得崩溃", not crashed)
            check("DO-T2", "TOCTOU：消失的文件必须被跳过并记账",
                  vcache.vanished_count() >= 1)
            check("DO-T3", "TOCTOU：汇总提示必须说明跳过了几个文件",
                  "跳过" in vcache.hint())
        finally:
            globals()["read_text"] = orig_read

    if failures:
        emit("selftest FAILED: %d/%d 例失败" % (failures, total))
        return 1
    emit("selftest OK: %d 例全部符合预期（正例必须命中 / 反例必须不命中）" % total)
    return 0


# ── 入口 ─────────────────────────────────────────────────────────────────────

def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="XMath 死选项门禁（公共头选项结构体里调用方填了却从未被消费的字段）")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--write-baseline", action="store_true",
                    help="把当前判死的字段写进基线台账（只写基线；门禁平时只读）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（正反例），不扫描仓库")
    args = ap.parse_args(list(argv) if argv is not None else None)

    if args.selftest:
        return selftest()

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        emit("ERROR: 仓库根不存在: %s" % root)
        return EXIT_SKIP
    inc = os.path.join(root, "include", "XMath")
    if not os.path.isdir(inc):
        emit("deadopts SKIPPED: 未找到 %s，无扫描面" % inc)
        emit("            未跑不等于通过：本门禁当前什么都没检查")
        return EXIT_SKIP

    cache = new_cache()
    ledgers = {rel: load_ledger(os.path.join(root, rel.replace("/", os.sep)), cache)
               for rel in (LEDGER_BASELINE, LEDGER_RESERVED, LEDGER_ESCAPE,
                           LEDGER_PARAM)}
    scan = analyze(root, ledgers, cache)
    if scan.stats["headers"] == 0:
        emit("deadopts SKIPPED: 公共头扫描面为空")
        emit("            未跑不等于通过：本门禁当前什么都没检查")
        return EXIT_SKIP

    # 已消失文件的汇总提示（**在结论之前打**：读者先知道"哪些文件没查"，
    # 再看结论，才不会把"没查"误读成"通过"）。
    hint = cache.hint()
    if hint:
        emit(hint)

    report(scan, ledgers)

    if args.write_baseline:
        return write_baseline(root, scan)

    reds = [f for f in scan.findings if f.level == RED]
    warns = [f for f in scan.findings if f.level == WARN]
    emit("")
    emit("deadopts: 红 %d / 警 %d（红 = 有新增违规；警 = 不确定情形，降级不判红）"
         % (len(reds), len(warns)))
    if reds:
        emit("deadopts FAILED: %d 条新增违规" % len(reds))
        return EXIT_FAIL
    emit("deadopts OK: 无新增违规")
    return EXIT_PASS


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
