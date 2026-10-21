#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/ghostapi.py
模块:   门禁 G4（结构检查）/ 公共面幽灵 API
职责:   公共头声明了却无定义的公开自由函数（调用即链接失败）逐条判定 + 分层棘轮
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
    **为什么要这道门禁（XK 无此机制）**：XK 的公共头冻结只做到"枚举即 ABI"那一层。
    头里声明了函数却没人写实现，是**链接期**才炸的错误：仓内单元测试全绿、编译零
    警告，一路绿到下游工程链接时才崩，那时已经在错误的层次上浪费掉一轮返工。
    XMath 把"公共头声明的每个公开自由函数在 src/ 有定义"登记为 M0 出口锚
    （23 篇 §8 验收锚第 2 条），本门禁就是那条锚的机器实现。

    **判据只认定义，不认"出现过"**：调用点、字符串、注释、宏、tests/ 里的出现**一律
    不算有实现**。这是 XK 的同源教训——用裸正则 `name(` 找实现，注释掉实现就能消掉
    一条红，门禁于是变成"注释的守门人"而不是"契约的守门人"。本门禁因此按**函数名
    + 参数表**匹配定义：先把注释与字符串挖空，再要求参数表之后紧跟函数体、且返回
    类型成立；参数表按"去掉形参名后的类型序列"归一，头写无名形参、实现写有名形参
    仍算同一条。

    **分层与棘轮**：已冻结且已有实现的层（负债层）里出现幽灵 = 新增负债，直接判红；
    尚未实现的层（预留层）里出现幽灵 = 计划内，由基线棘轮钉住，只许减不许增（超
    基线即红并指名是哪个头新增的；低于基线不判红，那是清偿）。基线**只由人更新**
    （--emit-baseline 只打印候选行、不写文件）：基线自 rewrite 即假绿，XK 栽过
    "基线被工具自己重新生成，于是门禁转绿"。
依赖:   Python 3.8+（仅标准库 argparse/os/re/sys/tempfile）+ 同仓 tools/depscan.py
        （层号表，单一真值源；读不到时按最严一侧降级）
导出:   CLI：ghostapi.py --root <源码根> [--emit-baseline] [--selftest]
不变量: 1) 扫描面为空（0 个公共头或 0 个导出符号）时退出码为 2（未跑不等于通过）；
        2) 基线**只读**：--emit-baseline 只打印不写文件；
        3) 判定只认"函数名 + 参数表"的**定义**，调用/字符串/注释/宏/tests/ 出现不算；
        4) 打印字面量只含 GBK 可编码字符（管道下不崩）。
线程:   单线程（离线工具）
变更:
    2026-10-21  rev1  初版（G4 幽灵 API：声明-定义镜像 + 分层棘轮 + 未接线导出）。
==============================================================================*/
"""

import argparse
import os
import re
import sys
import tempfile
from typing import Dict, List, NamedTuple, Optional, Sequence, Set, Tuple

# dont_write_bytecode：门禁跑完不该在仓里落下 __pycache__（构建产物不入源码树）。
sys.dont_write_bytecode = True

_HERE = os.path.dirname(os.path.abspath(__file__))
_TOOLS = os.path.dirname(_HERE)
if _TOOLS not in sys.path:
    sys.path.insert(0, _TOOLS)

try:
    import depscan                                       # noqa: E402  (层号表唯一真值源)
    REGISTERED_MODULES: Set[str] = set(depscan.LAYERS.keys())
except ImportError:                                      # pragma: no cover - 降级路径
    REGISTERED_MODULES = set()

# ── 退出码（与 tools/README.md §2 的统一语义一致）────────────────────────────
EXIT_PASS = 0
EXIT_FAIL = 1
EXIT_SKIP = 2
EXIT_USAGE = 3

# ── 扫描面（相对仓库根，正斜杠）────────────────────────────────────────────
PUBLIC_REL = "include/XMath"
SRC_REL = "src"
BASELINE_REL = "tools/gates/ghostapi-baseline.txt"

HDR_EXTS = (".h", ".hpp", ".hh")
SRC_EXTS = (".cpp", ".cc", ".cxx", ".h", ".hpp", ".hh")

# ── 类别（基线数据行的第一段）──────────────────────────────────────────────
KIND_GHOST = "GHOST"        # 负债层的存量幽灵：头声明了、src/ 无定义
KIND_PLANNED = "PLANNED"    # 预留层的计划内未实现：按函数逐条棘轮
KIND_UNWIRED = "UNWIRED"    # 未接线导出：src/ 有定义但零调用点
KINDS = (KIND_GHOST, KIND_PLANNED, KIND_UNWIRED)

# ── 规则号与级别 ───────────────────────────────────────────────────────────
RULE_GHOST = "GHOST"
RULE_MISMATCH = "MISMATCH"
RULE_UNWIRED = "UNWIRED_NOREG"

LEVEL_ERROR = "ERROR"
LEVEL_WARN = "WARN"
LEVEL_INFO = "INFO"

# ── 出口面分类：模块 -> 类别 ───────────────────────────────────────────────
#
# 口径来源：23 篇 §2 的三阶段冻结计划（哪些层的公共面已冻结）**加** 19 篇各节的
# 状态（哪些层已有实现）。两者合起来才是"负债层"的完整定义：
#   ① 19 篇 §1（L0-Core）与 §2（L0-Arith）明写"实现已落地"，属负债层；
#   ② L3 的 LU/QR/Cholesky/SVD/稀疏求解等在 src/ 下有真实实现（19 篇 §5 的能力
#      项仍记为占位，但实现已在仓内），属负债层；
#   ③ 负债层里"头声明了却无定义"就是**真缺陷**：调用方一链接就炸 ⇒ 直接判红。
#   预留层（占位、尚未实现）里的未实现声明是**计划内**的，由基线棘轮钉住。
#
# ⚠ L7-Special 按任务书枚举列在负债层，但 19 篇 §9 记其状态为占位（今日尚无
#   Special 公共头，故该归类**当前零影响**）。日后 L7 头落地而实现未跟上时，
#   要么把 Special 改成预留层（转为按基线棘轮），要么由人把新出现的存量登记进
#   基线——两种做法都合法，但**只能由人决定**，工具不替人改口径。
CLASS_DEBT = "debt"
CLASS_PLANNED = "planned"

LAYER_CLASS: Dict[str, str] = {
    # 负债层：公共面已冻结且已有实现（19 篇 §1/§2 状态为"实现已落地"）
    "Core": CLASS_DEBT,
    "Arith": CLASS_DEBT,
    "Linalg": CLASS_DEBT,
    "Special": CLASS_DEBT,
    # 预留层：公共面尚未落地（19 篇各节状态为占位），未实现属计划内
    "NumberTheory": CLASS_PLANNED,
    "Symbolic": CLASS_PLANNED,
    "Sparse": CLASS_PLANNED,
    "Optim": CLASS_PLANNED,
    "Numeric": CLASS_PLANNED,
    "Stats": CLASS_PLANNED,
    "Autodiff": CLASS_PLANNED,
    "Geometry": CLASS_PLANNED,
    "Platform": CLASS_PLANNED,
    "Verify": CLASS_PLANNED,
    "Gpu": CLASS_PLANNED,
}

# 未登记模块的归类：**取最严的一侧**（判红）。depscan 已对未登记目录判红，
# 门禁之间取同一方向 ⇒ 不会出现"depscan 红了、ghostapi 放行"的空洞。
CLASS_UNKNOWN = CLASS_DEBT

# ── 正则 ───────────────────────────────────────────────────────────────────

# 候选标识符：Xm 前缀，后面紧跟（或隔空白后跟）左括号。
RE_XM_CALL = re.compile(r"(?<![\w])Xm[A-Za-z0-9_]*(?=\s*\()")
# 出现在返回类型位置上的**语句**关键字：它们不是类型，出现即说明这是表达式。
NOT_A_TYPE = frozenset({
    "if", "for", "while", "switch", "return", "sizeof", "new", "delete", "throw",
    "case", "do", "else", "goto", "break", "continue", "and", "or", "not",
    "defined", "static_assert", "decltype", "noexcept", "alignof", "operator",
    "template", "typename", "requires", "co_await", "co_yield", "default",
})
# 函数指针类型：`(*Name)` 形态的标识符不是函数名。
RE_FUNC_PTR_TAIL = re.compile(r"\(\s*\*\s*$")

# ── 数据模型 ───────────────────────────────────────────────────────────────

class Export(NamedTuple):
    """一个公开自由函数（公共头 extern "C" 块内的声明）。"""
    name: str
    sig: Tuple[str, ...]       # 归一后的参数类型序列
    header: str                # 主头（首次声明处，仓库相对路径）
    headers: Tuple[str, ...]   # 全部声明处（同一函数被多个头声明时）
    module: str                # 所属模块（目录名）
    cls: str                   # 类别：debt | planned
    line: int                  # 声明所在行号（1 基）


class Issue(NamedTuple):
    """一条判据发现。"""
    rule: str
    level: str
    header: str
    name: str
    detail: str


class BaselineEntry(NamedTuple):
    """基线里的一行。"""
    kind: str
    header: str
    name: str
    reason: str


class ScanResult(NamedTuple):
    """一次扫描的全部读数。"""
    exports: List[Export]
    ghosts: List[Issue]         # 声明了但无定义
    mismatches: List[Issue]     # 同名同元数但参数类型对不上
    unwired: List[Issue]        # 有定义但 src/ 零调用点
    header_count: int
    src_file_count: int
    def_total: int              # src/ 侧 Xm* 定义总数（含内部 XmI_* 辅助函数）
    def_internal: int           # 其中不是公共面导出的（内部辅助）数量
    decl_outside_extern_c: int  # extern "C" 之外的 Xm* 声明数（不计入导出面）
    inline_in_header: int       # 头内 inline 定义数（不计入导出面）


# ── 通用工具 ───────────────────────────────────────────────────────────────

def read_text(path: str) -> str:
    """读文件（UTF-8，坏字节替换）。门禁不因编码问题崩掉。"""
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        return f.read()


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


def module_of(rel: str) -> str:
    """公共头所属模块：`include/XMath/<Mod>/...` -> `<Mod>`；伞头 -> `XMath`。"""
    parts = rel.replace("\\", "/").split("/")
    if len(parts) >= 3 and parts[0] == "include" and parts[1] == "XMath":
        return parts[2]
    return "XMath"


def class_of_module(module: str) -> str:
    """模块的出口面类别。"""
    if module in LAYER_CLASS:
        return LAYER_CLASS[module]
    return CLASS_UNKNOWN


# ── 源码扫描基元 ───────────────────────────────────────────────────────────

def mask_comments(text: str) -> str:
    """把注释挖空（保留换行与列位置，**字符串原样保留**）。

    为什么字符串要留着：extern "C" 的那个 "C" 就是字符串字面量，先挖掉就找不到
    链接块了。挖字符串是下一步单独做的事。
    """
    out: List[str] = []
    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
        nxt = text[i + 1] if i + 1 < n else ""
        if ch == "/" and nxt == "*":
            j = text.find("*/", i + 2)
            j = n if j < 0 else j + 2
            out.append("".join("\n" if c == "\n" else " " for c in text[i:j]))
            i = j
            continue
        if ch == "/" and nxt == "/":
            j = text.find("\n", i)
            j = n if j < 0 else j
            out.append("".join("\n" if c == "\n" else " " for c in text[i:j]))
            i = j
            continue
        out.append(ch)
        i += 1
    return "".join(out)


def mask_strings(text: str) -> str:
    """把字符串与字符字面量挖空（保留换行与列位置）。

    为什么：诊断文案里的 "XmFoo" 不是声明，源码里写死的一串函数名也不是调用。
    挖空后判据只看得见真代码。
    """
    out: List[str] = []
    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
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
            out.append("".join("\n" if c == "\n" else " " for c in text[i:j]))
            i = j
            continue
        out.append(ch)
        i += 1
    return "".join(out)


def match_paren(code: str, open_idx: int) -> Optional[int]:
    """返回与 code[open_idx] == '(' 配对的 ')' 下标；不成对返回 None。"""
    depth = 0
    for i in range(open_idx, len(code)):
        c = code[i]
        if c == "(":
            depth += 1
        elif c == ")":
            depth -= 1
            if depth == 0:
                return i
    return None


def type_text_before(code: str, name_start: int) -> str:
    """取函数名之前的**返回类型文本**（从名字往回扫类型字符）。

    为什么不能用"上一个分号"当语句起点：预处理指令与文件开头都没有分号，往回
    找分号会一路跨过 #include 与盒式头，把返回类型算成一堆无关文本，于是文件
    作用域上的定义再也认不出来（实测：`void XmLinalg_OptsInit(...)` 被漏判成幽灵）。
    正确做法是**从名字往回扫类型能出现的字符**，遇到类型不可能出现的字符即停。
    """
    i = name_start - 1
    while i >= 0 and code[i] in " \t\r\n":
        i -= 1
    end = i + 1
    start = end
    while i >= 0:
        c = code[i]
        if c.isalnum() or c == "_":
            while i >= 0 and (code[i].isalnum() or code[i] == "_"):
                i -= 1
            start = i + 1
            continue
        if c in "*&:":
            i -= 1
            start = i + 1
            continue
        break
    return code[start:end]


def type_text_ok(text: str) -> bool:
    """这段文本是否成立为一个返回类型（而不是表达式或标签）。"""
    t = text.strip()
    if not t:
        return False
    if t.endswith(":"):
        return False                      # 标签（goto 标号）不是类型
    toks = re.findall(r"[A-Za-z_]\w*", t)
    if not toks:
        return False
    return toks[-1] not in NOT_A_TYPE


def in_typedef_context(code: str, name_start: int) -> bool:
    """名字之前是否处于 typedef 语境（`typedef ... (*Name)(...)`）。"""
    window = code[max(0, name_start - 400):name_start]
    idx = window.rfind("typedef")
    if idx < 0:
        return False
    return ";" not in window[idx + len("typedef"):]


def in_template_context(code: str, name_start: int) -> bool:
    """名字之前是否处于模板子句语境（模板声明不产生 C 链接符号）。"""
    window = code[max(0, name_start - 400):name_start]
    idx = window.rfind("template")
    if idx < 0:
        return False
    tail = window[idx + len("template"):]
    return "<" in tail and ";" not in tail


def split_top_level(text: str) -> List[str]:
    """按顶层逗号切参数表（函数指针参数里的逗号不切）。"""
    parts: List[str] = []
    depth = 0
    cur: List[str] = []
    for ch in text:
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        if ch == "," and depth == 0:
            parts.append("".join(cur))
            cur = []
            continue
        cur.append(ch)
    tail = "".join(cur).strip()
    if tail:
        parts.append(tail)
    return [p.strip() for p in parts]


def norm_param(param: str) -> str:
    """归一一个形参：去掉形参名，只留类型。

    头里常写无名形参（`int64_t rows` 少写名字），实现里必写名字
    （`int64_t rows`）。不归一就会把同一个函数判成"签名不符"。
    判定：结尾是标识符、且它前面还有类型字符时，末尾那个标识符是形参名。
    """
    p = " ".join(param.split())
    m = re.match(r"^(.*?[\s\*&])([A-Za-z_]\w*)$", p)
    if m and m.group(1).strip():
        return " ".join(m.group(1).split())
    return p


def norm_sig(args: str) -> Tuple[str, ...]:
    """归一后的参数类型序列（头与实现两侧用同一口径）。"""
    return tuple(norm_param(p) for p in split_top_level(args))


def return_type_ok(code: str, name_start: int) -> bool:
    """名字之前是否成立一个返回类型（而不是表达式、调用或标签）。"""
    return type_text_ok(type_text_before(code, name_start))


def extern_c_spans(text: str) -> List[Tuple[int, int]]:
    """extern "C" 块区间 [(起, 止)]（按花括号配对）。"""
    spans: List[Tuple[int, int]] = []
    for m in re.finditer(r'extern\s*"C"\s*\{', text):
        depth = 0
        i = m.end() - 1
        while i < len(text):
            if text[i] == "{":
                depth += 1
            elif text[i] == "}":
                depth -= 1
                if depth == 0:
                    break
            i += 1
        spans.append((m.start(), i))
    return spans


def body_follows(code: str, close_idx: int) -> bool:
    """参数表右括号之后是否紧跟函数体（允许 const / noexcept / -> 返回类型）。"""
    j = close_idx + 1
    n = len(code)
    while j < n:
        c = code[j]
        if c in " \t\r\n":
            j += 1
            continue
        if code.startswith("const", j) and not re.match(r"[A-Za-z0-9_]", code[j + 5:j + 6] or " "):
            j += 5
            continue
        if code.startswith("noexcept", j):
            j += 8
            if j < n and code[j] == "(":
                e = match_paren(code, j)
                if e is None:
                    return False
                j = e + 1
            continue
        if code.startswith("->", j):
            j += 2
            while j < n and code[j] != "{":
                j += 1
            continue
        break
    return j < n and code[j] == "{"


# ── 公共头扫描：导出面 ─────────────────────────────────────────────────────

def scan_header(code: str, raw_spans: Sequence[Tuple[int, int]]) -> Tuple[List[Tuple[str, str, int]],
                                                                       int, int]:
    """扫一个公共头的导出面。

    返回 (声明列表[(函数名, 参数表原文, 行号)], extern "C" 之外的声明数,
    头内 inline 定义数)。
    """
    decls: List[Tuple[str, str, int]] = []
    outside = 0
    inline_defs = 0
    spans = list(raw_spans)

    def in_span(pos: int) -> bool:
        return any(s <= pos < e for (s, e) in spans)

    for m in RE_XM_CALL.finditer(code):
        name = m.group(0)
        k = m.end()
        while k < len(code) and code[k] in " \t\r\n":
            k += 1
        if k >= len(code) or code[k] != "(":
            continue
        close = match_paren(code, k)
        if close is None:
            continue
        j = close + 1
        while j < len(code) and code[j] in " \t\r\n":
            j += 1
        if j >= len(code):
            continue
        is_decl = (code[j] == ";")
        is_def = body_follows(code, close)
        if is_def:
            inline_defs += 1
        if not is_decl:
            continue
        if in_typedef_context(code, m.start()):
            continue                                  # 函数指针 typedef 不是函数声明
        if RE_FUNC_PTR_TAIL.search(code[max(0, m.start() - 8):m.start()]):
            continue                                  # (*Name) 形态的函数指针类型
        if not return_type_ok(code, m.start()):
            continue                                  # 返回类型不成立：这是调用不是声明
        if in_template_context(code, m.start()):
            continue                                  # 模板声明不产生 C 链接符号
        if not in_span(m.start()):
            outside += 1
            continue
        line = code.count("\n", 0, m.start()) + 1
        decls.append((name, code[k + 1:close], line))
    return decls, outside, inline_defs


# ── src/ 扫描：定义与调用点 ────────────────────────────────────────────────

def scan_source_defs(code: str) -> Tuple[Dict[Tuple[str, Tuple[str, ...]], List[str]],
                                         Dict[str, int]]:
    """扫一个实现单元：返回 (定义表, 调用点计数表)。

    定义表键 = (函数名, 归一参数表)；调用点计数 = 每个函数名在**非定义、非声明**
    位置出现的次数。分类靠"参数表之后跟的是什么"加"返回类型是否成立"：
    跟 '{' 且返回类型成立 -> 定义；跟 ';' 且返回类型成立 -> 声明；其余 -> 调用。
    """
    defs: Dict[Tuple[str, Tuple[str, ...]], List[str]] = {}
    calls: Dict[str, int] = {}
    for m in RE_XM_CALL.finditer(code):
        name = m.group(0)
        k = m.end()
        while k < len(code) and code[k] in " \t\r\n":
            k += 1
        if k >= len(code) or code[k] != "(":
            continue
        close = match_paren(code, k)
        if close is None:
            continue
        ok_type = return_type_ok(code, m.start())
        j = close + 1
        while j < len(code) and code[j] in " \t\r\n":
            j += 1
        if ok_type and body_follows(code, close):
            key = (name, norm_sig(code[k + 1:close]))
            defs.setdefault(key, []).append(m.group(0))
        elif ok_type and j < len(code) and code[j] == ";":
            continue                                  # 声明（不是调用点）
        else:
            calls[name] = calls.get(name, 0) + 1
    return defs, calls


# ── 目录遍历 ───────────────────────────────────────────────────────────────

def list_public_headers(root: str) -> List[Tuple[str, str]]:
    """列出公共头 [(仓库相对路径, 绝对路径)]。"""
    out: List[Tuple[str, str]] = []
    base = os.path.join(root, PUBLIC_REL.replace("/", os.sep))
    if not os.path.isdir(base):
        return out
    for dirpath, dirs, files in os.walk(base):
        dirs.sort()
        for name in sorted(files):
            if not name.endswith(HDR_EXTS):
                continue
            full = os.path.join(dirpath, name)
            out.append((rel_of(root, full), full))
    return sorted(out)


def list_sources(root: str) -> List[Tuple[str, str]]:
    """列出实现单元 [(仓库相对路径, 绝对路径)]（src/ 下全部源码与私有头）。"""
    out: List[Tuple[str, str]] = []
    base = os.path.join(root, SRC_REL.replace("/", os.sep))
    if not os.path.isdir(base):
        return out
    for dirpath, dirs, files in os.walk(base):
        dirs.sort()
        for name in sorted(files):
            if not name.endswith(SRC_EXTS):
                continue
            full = os.path.join(dirpath, name)
            out.append((rel_of(root, full), full))
    return sorted(out)


# ── 主扫描 ─────────────────────────────────────────────────────────────────

def scan_repo(root: str) -> ScanResult:
    """扫全仓：公共头导出面 vs src/ 定义面。"""
    headers = list_public_headers(root)
    sources = list_sources(root)

    # ① 公共头：导出面
    raw: Dict[str, Tuple[str, str, int]] = {}       # (name, sig) -> (header, args, line)
    hdr_of: Dict[Tuple[str, Tuple[str, ...]], List[str]] = {}
    outside = 0
    inline_defs = 0
    for rel, full in headers:
        rawtext = read_text(full)
        cm = mask_comments(rawtext)
        code = mask_strings(cm)
        spans = extern_c_spans(cm)
        decls, out_cnt, inl = scan_header(code, spans)
        outside += out_cnt
        inline_defs += inl
        for (name, args, line) in decls:
            key = (name, norm_sig(args))
            if key not in raw:
                raw[key] = (rel, args, line)
            hdr_of.setdefault(key, []).append(rel)

    exports: List[Export] = []
    for key in sorted(raw.keys()):
        name, sig = key
        rel = raw[key][0]
        module = module_of(rel)
        exports.append(Export(name=name, sig=sig, header=rel,
                              headers=tuple(sorted(set(hdr_of[key]))),
                              module=module, cls=class_of_module(module),
                              line=raw[key][2]))

    # ② src/：定义面与调用点
    defs: Dict[Tuple[str, Tuple[str, ...]], List[str]] = {}
    calls: Dict[str, int] = {}
    for rel, full in sources:
        code = mask_strings(mask_comments(read_text(full)))
        f_defs, f_calls = scan_source_defs(code)
        for key, where in f_defs.items():
            defs.setdefault(key, []).append(rel)
        for name, cnt in f_calls.items():
            calls[name] = calls.get(name, 0) + cnt

    def_total = len(defs)
    exported_keys = set(raw.keys())
    def_internal = len([k for k in defs if k not in exported_keys])

    # ③ 判定
    ghosts: List[Issue] = []
    mismatches: List[Issue] = []
    unwired: List[Issue] = []
    by_name: Dict[str, List[Tuple[str, Tuple[str, ...]]]] = {}
    for key in defs:
        by_name.setdefault(key[0], []).append(key)

    for exp in exports:
        key = (exp.name, exp.sig)
        if key in defs:
            # 有定义：查调用点（定义本身不计入调用点）
            if calls.get(exp.name, 0) <= 0:
                unwired.append(Issue(
                    RULE_UNWIRED, LEVEL_INFO, exp.header, exp.name,
                    "src/ 有定义但零调用点（tests/ 的调用不算接线）"))
            continue
        # 无精确匹配：同名但参数表对不上 => 签名不符（C 链接下同名即同符号）
        alts = by_name.get(exp.name, [])
        same_arity = [a for a in alts if len(a[1]) == len(exp.sig)]
        if same_arity:
            got = same_arity[0]
            mismatches.append(Issue(
                RULE_MISMATCH, LEVEL_ERROR, exp.header, exp.name,
                "参数表与实现不一致：头 (%s) / 实现 (%s)——C 链接下同名即同符号，"
                "类型不符是未定义行为" % (", ".join(exp.sig) or "void",
                                          ", ".join(got[1]) or "void")))
            continue
        if alts:
            got = alts[0]
            mismatches.append(Issue(
                RULE_MISMATCH, LEVEL_ERROR, exp.header, exp.name,
                "同名函数的元数不一致：头 %d 个 / 实现 %d 个"
                % (len(exp.sig), len(got[1]))))
            continue
        ghosts.append(Issue(
            RULE_GHOST, LEVEL_ERROR, exp.header, exp.name,
            "公共头声明了但 src/ 无定义（调用即链接失败）"))

    return ScanResult(exports=exports, ghosts=ghosts, mismatches=mismatches,
                      unwired=unwired, header_count=len(headers),
                      src_file_count=len(sources), def_total=def_total,
                      def_internal=def_internal,
                      decl_outside_extern_c=outside, inline_in_header=inline_defs)


# ── 基线 ───────────────────────────────────────────────────────────────────

def load_baseline(path: str) -> Tuple[List[BaselineEntry], List[str]]:
    """读基线。返回 (条目列表, 格式错误行)。基线**只读**。"""
    entries: List[BaselineEntry] = []
    errors: List[str] = []
    if not os.path.isfile(path):
        return entries, ["基线文件不存在：%s" % path]
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for lineno, raw in enumerate(f, 1):
            text = raw.strip()
            if not text or text.startswith("#"):
                continue
            parts = [p.strip() for p in text.split("|")]
            if len(parts) != 4:
                errors.append("第 %d 行数据行格式错（应为 4 段，'|' 分隔）：%s"
                              % (lineno, text))
                continue
            kind, header, name, reason = parts
            if kind not in KINDS:
                errors.append("第 %d 行类别未知：%s（合法值 %s）"
                              % (lineno, kind, "/".join(KINDS)))
                continue
            if not header or not name:
                errors.append("第 %d 行缺公共头路径或函数名：%s" % (lineno, text))
                continue
            entries.append(BaselineEntry(kind, header, name, reason))
    return entries, errors


def baseline_key(kind: str, header: str, name: str) -> Tuple[str, str, str]:
    return (kind, header.replace("\\", "/"), name)


def adjudicate(scan: ScanResult, entries: Sequence[BaselineEntry]) -> List[Issue]:
    """按基线给发现定级。

    负债层的幽灵：基线里有 -> 已登记存量（不判红）；没有 -> **新增负债，判红**。
    预留层的幽灵：基线里有 -> 计划内（不判红）；没有 -> **超基线，判红**并指名头。
    未接线导出：基线里有 -> 已登记（只计数）；没有 -> 基线里**一条未接线登记都没有**
      时仅报告不判红（判据尚未被登记为棘轮），一旦基线开始登记未接线导出，新增
      即判红（逐公共头棘轮）。
    """
    known = set(baseline_key(e.kind, e.header, e.name) for e in entries)
    unwired_armed = any(e.kind == KIND_UNWIRED for e in entries)
    out: List[Issue] = []
    for iss in scan.ghosts:
        cls = class_of_module(module_of(iss.header))
        kind = KIND_GHOST if cls == CLASS_DEBT else KIND_PLANNED
        if baseline_key(kind, iss.header, iss.name) in known:
            out.append(iss._replace(level=LEVEL_INFO,
                                    detail="已登记存量（%s）：%s" % (kind, iss.detail)))
        else:
            if cls == CLASS_DEBT:
                out.append(iss._replace(level=LEVEL_ERROR,
                                        detail="新增负债（负债层未登记）：" + iss.detail))
            else:
                out.append(iss._replace(
                    level=LEVEL_ERROR,
                    detail="超基线（预留层棘轮，只许减不许增）：" + iss.detail))
    out.extend(scan.mismatches)
    for iss in scan.unwired:
        if baseline_key(KIND_UNWIRED, iss.header, iss.name) in known:
            out.append(iss._replace(level=LEVEL_INFO, detail="已登记未接线导出"))
        elif unwired_armed:
            out.append(iss._replace(level=LEVEL_ERROR,
                                    detail="棘轮超限（该公共头新增了未接线导出）："
                                           + iss.detail))
        else:
            out.append(iss._replace(level=LEVEL_WARN,
                                    detail="基线尚未登记未接线导出（仅报告不判红）："
                                           + iss.detail))
    return out


def emit_baseline_lines(scan: ScanResult) -> List[str]:
    """候选基线行（**只打印，不写文件**）。"""
    rows: List[str] = []
    for iss in scan.ghosts:
        cls = class_of_module(module_of(iss.header))
        kind = KIND_GHOST if cls == CLASS_DEBT else KIND_PLANNED
        rows.append("%s | %s | %s | 待人确认后登记" % (kind, iss.header, iss.name))
    for iss in scan.unwired:
        rows.append("%s | %s | %s | 待人确认后登记" % (KIND_UNWIRED, iss.header, iss.name))
    return rows


# ── 报告 ───────────────────────────────────────────────────────────────────

def report(scan: ScanResult, issues: Sequence[Issue], root: str) -> None:
    """打印全部读数。**打印字面量只用 GBK 可编码字符**（管道下不崩）。"""
    print("ghostapi: 根目录 %s" % safe(root))
    print("ghostapi: 扫描面：公共头 %d 个 / 导出符号 %d 个 / src/ 实现单元 %d 个"
          % (scan.header_count, len(scan.exports), scan.src_file_count))
    defined = len(scan.exports) - len(scan.ghosts) - len(scan.mismatches)
    print("ghostapi: 导出符号中有定义 %d 个，无定义 %d 个（另有签名不符 %d 个）"
          % (defined, len(scan.ghosts), len(scan.mismatches)))
    print("ghostapi: src/ 侧 Xm* 定义共 %d 个（其中 %d 个是内部辅助函数，不在公共面）"
          % (scan.def_total, scan.def_internal))
    if scan.decl_outside_extern_c:
        print("ghostapi: 注意：extern \"C\" 之外还有 %d 处 Xm* 声明，不计入导出面"
              % scan.decl_outside_extern_c)
    if scan.inline_in_header:
        print("ghostapi: 注意：头内 inline 定义 %d 个，不计入导出面"
              % scan.inline_in_header)

    # ── 分层分类结果 ──
    debt_mods = sorted(m for m, c in LAYER_CLASS.items() if c == CLASS_DEBT)
    plan_mods = sorted(m for m, c in LAYER_CLASS.items() if c == CLASS_PLANNED)
    print("ghostapi: 分层：负债层（判定=新增幽灵即红）模块 %s" % "、".join(debt_mods))
    print("ghostapi: 分层：预留层（判定=超基线即红，只许减不许增）模块 %s"
          % "、".join(plan_mods))
    for cls, label in ((CLASS_DEBT, "负债层"), (CLASS_PLANNED, "预留层")):
        heads = sorted(set(e.header for e in scan.exports if e.cls == cls))
        syms = [e for e in scan.exports if e.cls == cls]
        gh = len([g for g in scan.ghosts if class_of_module(module_of(g.header)) == cls])
        print("ghostapi: 分类结果 %s：公共头 %d 个 / 导出符号 %d 个 / 幽灵 %d 个"
              % (label, len(heads), len(syms), gh))
    unknown = sorted(set(e.module for e in scan.exports
                         if e.module not in LAYER_CLASS))
    if unknown:
        print("ghostapi: 分类结果 未登记模块（按最严一侧判为负债层）：%s"
              % "、".join(unknown))

    # ── 逐头明细 ──
    by_header: Dict[str, List[Issue]] = {}
    for iss in issues:
        by_header.setdefault(iss.header, []).append(iss)
    for exp_hdr in sorted(set(e.header for e in scan.exports)):
        rows = by_header.get(exp_hdr, [])
        errs = [r for r in rows if r.level == LEVEL_ERROR]
        warns = [r for r in rows if r.level == LEVEL_WARN]
        infos = [r for r in rows if r.level == LEVEL_INFO]
        n_sym = len([e for e in scan.exports if e.header == exp_hdr])
        if errs:
            print("  FAIL %s（导出 %d 个，ERROR %d 条）" % (exp_hdr, n_sym, len(errs)))
        elif warns:
            print("  WARN %s（导出 %d 个，WARN %d 条）" % (exp_hdr, n_sym, len(warns)))
        else:
            print("  OK   %s（导出 %d 个）" % (exp_hdr, n_sym))
        for r in rows:
            if r.level == LEVEL_INFO:
                continue
            print("    %s %s %s: %s" % (r.level, r.rule, r.name, safe(r.detail)))

    # ── 未接线导出：逐公共头汇总 ──
    unw = [i for i in issues if i.rule == RULE_UNWIRED]
    if unw:
        byh: Dict[str, List[str]] = {}
        for i in unw:
            byh.setdefault(i.header, []).append(i.name)
        print("ghostapi: 未接线导出 %d 条（逐公共头）：" % len(unw))
        for h in sorted(byh):
            names = sorted(set(byh[h]))
            print("    %s：%d 个（%s）" % (h, len(names), "、".join(names)))

    n_err = len([i for i in issues if i.level == LEVEL_ERROR])
    n_warn = len([i for i in issues if i.level == LEVEL_WARN])
    n_info = len([i for i in issues if i.level == LEVEL_INFO])
    print("ghostapi: 汇总：ERROR %d 条、WARN %d 条、已登记/信息 %d 条"
          % (n_err, n_warn, n_info))


# ── 自测 ───────────────────────────────────────────────────────────────────

# 夹具用的盒式头（**必须包在 C++ 注释里**：裸文本的盒式头不是合法 C++，
# 会让与本判据无关的用例因无关理由变红——那种红是假红）。
BOX = ("/*\n"
       "XMath — 工业级数学库内核引擎\n"
       "文件:   %s\n职责:   做事\n依赖:   无\n导出:   无\n"
       "不变量: 无\n线程:   单线程\n变更:   2026-10-21  rev1  初版\n"
       "*/\n")


def _write(path: str, content: str) -> None:
    parent = os.path.dirname(path)
    if parent and not os.path.isdir(parent):
        os.makedirs(parent)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(content)


def _hdr(name: str, body: str) -> str:
    """造一个只含一个 extern "C" 块的公共头。"""
    return (BOX % name +
            "#ifndef XMATH_CORE_%s_H\n#define XMATH_CORE_%s_H\n"
            "#ifdef __cplusplus\nextern \"C\" {\n#endif\n"
            "%s"
            "#ifdef __cplusplus\n} /* extern \"C\" */\n#endif\n"
            "#endif\n" % (name.upper(), name.upper(), body))


def _make_repo(tmp: str, headers: Dict[str, str], sources: Optional[Dict[str, str]] = None,
               baseline: Optional[str] = None) -> str:
    """造一棵最小仓库树。"""
    root = os.path.join(tmp, "repo")
    for rel, content in headers.items():
        _write(os.path.join(root, rel.replace("/", os.sep)), content)
    for rel, content in (sources or {}).items():
        _write(os.path.join(root, rel.replace("/", os.sep)), content)
    if baseline is not None:
        _write(os.path.join(root, BASELINE_REL.replace("/", os.sep)), baseline)
    return root


def _rules(issues: Sequence[Issue]) -> Set[str]:
    return set(i.rule for i in issues)


def selftest() -> int:
    """判据自测：正例必须命中、反例必须不命中，且调用**真实的扫描函数**。

    为何不复制判定逻辑：判据有两份实现时，改一份不改另一份就是恒绿断言的温床。
    全部夹具造在系统临时目录里，**绝不碰仓库文件**。
    """
    failures = 0
    total = 0

    def expect(cond: bool, msg: str) -> None:
        nonlocal failures, total
        total += 1
        if not cond:
            failures += 1
            print("selftest FAILED %s" % msg)

    decl_only = _hdr("Ghost", "int32_t XmCore_Ghost(int32_t x);\n")
    decl_with_def = _hdr("Wired", "int32_t XmCore_Wired(int32_t x);\n")

    # ── GA：只声明无定义 -> 必报幽灵 ──
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_ga_") as tmp:
        root = _make_repo(tmp, {"include/XMath/Core/Ghost.h": decl_only})
        res = scan_repo(root)
        expect(any(i.rule == RULE_GHOST and i.name == "XmCore_Ghost"
                   for i in res.ghosts),
               "GA-P1：只有声明没有定义，必须报幽灵")

    # ── GB：补上定义 -> 必不报幽灵 ──
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gb_") as tmp:
        root = _make_repo(tmp,
                          {"include/XMath/Core/Wired.h": decl_with_def},
                          {"src/Core/Wired.cpp":
                           BOX % "Wired.cpp" +
                           "int32_t XmCore_Wired(int32_t x)\n{\n    return x;\n}\n"})
        res = scan_repo(root)
        expect(not any(i.rule == RULE_GHOST for i in res.ghosts),
               "GB-N1：有定义时不得报幽灵")
        expect(len(res.exports) == 1, "GB-N2：导出面应恰好 1 个符号")

    # ── GC：只有调用点、没有定义 -> 仍报幽灵（XK 同源教训）────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gc_") as tmp:
        root = _make_repo(tmp,
                          {"include/XMath/Core/Ghost.h": decl_only},
                          {"src/Core/Caller.cpp":
                           BOX % "Caller.cpp" +
                           "int32_t XmCore_Caller(void)\n{\n"
                           "    return XmCore_Ghost(1);\n}\n"})
        res = scan_repo(root)
        expect(any(i.rule == RULE_GHOST and i.name == "XmCore_Ghost"
                   for i in res.ghosts),
               "GC-P1：只有调用点没有定义，必须仍报幽灵")

    # ── GD：实现被注释掉 -> 仍报幽灵（裸正则教训）────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gd_") as tmp:
        root = _make_repo(tmp,
                          {"include/XMath/Core/Ghost.h": decl_only},
                          {"src/Core/Commented.cpp":
                           BOX % "Commented.cpp" +
                           "/* int32_t XmCore_Ghost(int32_t x)\n{\n    return x;\n} */\n"
                           "// int32_t XmCore_Ghost(int32_t x) { return x; }\n"})
        res = scan_repo(root)
        expect(any(i.rule == RULE_GHOST and i.name == "XmCore_Ghost"
                   for i in res.ghosts),
               "GD-P1：实现被注释掉，必须仍报幽灵")

    # ── GE：字符串与宏里的出现不算实现 ──
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_ge_") as tmp:
        root = _make_repo(tmp,
                          {"include/XMath/Core/Ghost.h": decl_only},
                          {"src/Core/Str.cpp":
                           BOX % "Str.cpp" +
                           "const char* XmCore_Note(void)\n{\n"
                           "    return \"XmCore_Ghost(1)\";\n}\n"
                           "#define XM_NOTE XmCore_Ghost(2)\n"})
        res = scan_repo(root)
        expect(any(i.rule == RULE_GHOST and i.name == "XmCore_Ghost"
                   for i in res.ghosts),
               "GE-P1：字符串与宏里的出现不算实现")

    # ── GF：实现只落在 tests/ -> 仍报幽灵 ──
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gf_") as tmp:
        root = _make_repo(tmp,
                          {"include/XMath/Core/Ghost.h": decl_only},
                          {"tests/Unit/Core/TestX.cpp":
                           BOX % "TestX.cpp" +
                           "int32_t XmCore_Ghost(int32_t x)\n{\n    return x;\n}\n"})
        res = scan_repo(root)
        expect(any(i.rule == RULE_GHOST and i.name == "XmCore_Ghost"
                   for i in res.ghosts),
               "GF-P1：tests/ 里的实现不算实现")

    # ── GG：函数指针 typedef 不算导出 ──
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gg_") as tmp:
        root = _make_repo(tmp, {"include/XMath/Core/FnPtr.h": _hdr(
            "FnPtr", "typedef int32_t (*XmCore_Cb)(int32_t index, void* user);\n")})
        res = scan_repo(root)
        expect(len(res.exports) == 0,
               "GG-N1：函数指针 typedef 不得计入导出面")

    # ── GH：extern "C" 之外的声明不计入导出面 ──
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gh_") as tmp:
        content = (BOX % "Outside.h" +
                   "#ifndef XMATH_CORE_OUTSIDE_H\n#define XMATH_CORE_OUTSIDE_H\n"
                   "int32_t XmCore_Outside(int32_t x);\n#endif\n")
        root = _make_repo(tmp, {"include/XMath/Core/Outside.h": content})
        res = scan_repo(root)
        expect(len(res.exports) == 0,
               "GH-N1：extern \"C\" 之外的声明不计入导出面")
        expect(res.decl_outside_extern_c == 1,
               "GH-N2：extern \"C\" 之外的声明须被计数并报出来")

    # ── GI：参数表对不上 -> 报签名不符 ──
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gi_") as tmp:
        root = _make_repo(tmp,
                          {"include/XMath/Core/Mismatch.h": _hdr(
                              "Mismatch", "int32_t XmCore_Mismatch(double x);\n")},
                          {"src/Core/Mismatch.cpp":
                           BOX % "Mismatch.cpp" +
                           "int32_t XmCore_Mismatch(int32_t x)\n{\n    return x;\n}\n"})
        res = scan_repo(root)
        expect(any(i.rule == RULE_MISMATCH for i in res.mismatches),
               "GI-P1：参数类型不一致必须报签名不符")

    # ── GJ：无名形参的头与有名形参的实现算同一条 ──
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gj_") as tmp:
        root = _make_repo(tmp,
                          {"include/XMath/Core/Anon.h": _hdr(
                              "Anon", "int32_t XmCore_Anon(int32_t);\n")},
                          {"src/Core/Anon.cpp":
                           BOX % "Anon.cpp" +
                           "int32_t XmCore_Anon(int32_t value)\n{\n"
                           "    return value;\n}\n"})
        res = scan_repo(root)
        expect(not any(i.rule in (RULE_GHOST, RULE_MISMATCH) for i in res.ghosts
                       + res.mismatches),
               "GJ-N1：无名形参与有名形参必须算同一条，不得判红")

    # ── GK：负债层棘轮：未登记的幽灵判红，已登记的不判红 ──
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gk_") as tmp:
        root = _make_repo(tmp, {"include/XMath/Core/Ghost.h": decl_only})
        entries = [BaselineEntry(KIND_GHOST, "include/XMath/Core/Ghost.h",
                                 "XmCore_Ghost", "测试登记")]
        iss = adjudicate(scan_repo(root), entries)
        expect(all(i.level != LEVEL_ERROR for i in iss),
               "GK-N1：已登记的负债层存量不得判红")
        iss = adjudicate(scan_repo(root), [])
        expect(any(i.level == LEVEL_ERROR for i in iss),
               "GK-P1：未登记的新增幽灵必须判红")

    # ── GL：预留层棘轮：超基线判红，低于基线不判红 ──
    plan_hdr = "include/XMath/Sparse/Plan.h"
    plan_content = (BOX % "Plan.h" +
                    "#ifndef XMATH_SPARSE_PLAN_H\n#define XMATH_SPARSE_PLAN_H\n"
                    "#ifdef __cplusplus\nextern \"C\" {\n#endif\n"
                    "int32_t XmSparse_Plan(int32_t x);\n"
                    "#ifdef __cplusplus\n} /* extern \"C\" */\n#endif\n#endif\n")
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gl_") as tmp:
        root = _make_repo(tmp, {plan_hdr: plan_content})
        entries = [BaselineEntry(KIND_PLANNED, plan_hdr, "XmSparse_Plan", "计划内")]
        iss = adjudicate(scan_repo(root), entries)
        expect(all(i.level != LEVEL_ERROR for i in iss),
               "GL-N1：预留层基线内的计划内未实现不得判红")
        iss = adjudicate(scan_repo(root), [])
        expect(any(i.level == LEVEL_ERROR and "超基线" in i.detail for i in iss),
               "GL-P1：预留层超基线必须判红并指名")
        # 低于基线（清偿）不判红
        entries = [BaselineEntry(KIND_PLANNED, plan_hdr, "XmSparse_Gone", "已清偿")]
        iss = adjudicate(scan_repo(root), entries)
        expect(any(i.level == LEVEL_ERROR for i in iss),
               "GL-P2：清偿后新出现的同名计划外未实现仍须判红")

    # ── GM：未接线导出 ──
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gm_") as tmp:
        root = _make_repo(tmp,
                          {"include/XMath/Core/Wired.h": decl_with_def},
                          {"src/Core/Wired.cpp":
                           BOX % "Wired.cpp" +
                           "int32_t XmCore_Wired(int32_t x)\n{\n    return x;\n}\n"})
        res = scan_repo(root)
        expect(any(i.rule == RULE_UNWIRED and i.name == "XmCore_Wired"
                   for i in res.unwired),
               "GM-P1：src/ 零调用点的导出必须报未接线")
        iss = adjudicate(res, [])
        expect(all(i.level == LEVEL_WARN for i in iss
                   if i.rule == RULE_UNWIRED),
               "GM-N1：基线未登记未接线时只报告不判红")
        iss = adjudicate(res, [BaselineEntry(KIND_UNWIRED,
                                             "include/XMath/Core/Wired.h",
                                             "XmCore_Wired", "登记")])
        expect(any(i.level == LEVEL_INFO for i in iss if i.rule == RULE_UNWIRED),
               "GM-N2：已登记的未接线导出只作信息")

    # ── GN：扫描面为空 -> 退出码 2 ──
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gn_") as tmp:
        root = _make_repo(tmp, {})
        expect(run(root, [], quiet=True) == EXIT_SKIP,
               "GN-P1：无公共头（扫描面为空）必须返回退出码 2")
        root = _make_repo(tmp, {"include/XMath/Core/Empty.h": _hdr("Empty", "")})
        expect(run(root, [], quiet=True) == EXIT_SKIP,
               "GN-P2：公共头里没有导出符号时必须返回退出码 2")

    # ── GO：基线缺失 -> 退出码 3 ──
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_go_") as tmp:
        root = _make_repo(tmp, {"include/XMath/Core/Ghost.h": decl_only})
        expect(run(root, None, quiet=True) == EXIT_USAGE,
               "GO-P1：基线缺失必须返回退出码 3（不得静默通过）")

    # ── GP：--emit-baseline 只打印不写文件 ──
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gp_") as tmp:
        root = _make_repo(tmp, {"include/XMath/Core/Ghost.h": decl_only},
                          baseline="# 空基线\n")
        bpath = os.path.join(root, BASELINE_REL.replace("/", os.sep))
        before = read_text(bpath)
        expect(run(root, [], emit_baseline=True, quiet=True) == EXIT_FAIL,
               "GP-P1：未登记的幽灵仍须判红")
        expect(read_text(bpath) == before,
               "GP-N1：--emit-baseline 不得改写基线文件")

    # ── GQ：负债层的新增幽灵必须判红（退出码 1）──────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gq_") as tmp:
        root = _make_repo(tmp, {"include/XMath/Core/Ghost.h": decl_only})
        expect(run(root, [], quiet=True) == EXIT_FAIL,
               "GQ-P1：新增幽灵必须返回退出码 1")

    # ── GR：全部有定义 -> 退出码 0 ──
    with tempfile.TemporaryDirectory(prefix="xmath_ghostapi_st_gr_") as tmp:
        root = _make_repo(tmp,
                          {"include/XMath/Core/Wired.h": decl_with_def},
                          {"src/Core/Wired.cpp":
                           BOX % "Wired.cpp" +
                           "int32_t XmCore_Wired(int32_t x)\n{\n    return x;\n}\n"})
        expect(run(root, [], quiet=True) == EXIT_PASS,
               "GR-N1：声明与实现齐备时必须返回退出码 0")

    if failures:
        print("selftest FAILED: %d/%d 例失败" % (failures, total))
        return 1
    print("selftest OK: %d 例全部符合预期（正例必须命中 / 反例必须不命中）" % total)
    return 0


# ── 主流程 ─────────────────────────────────────────────────────────────────

def run(root: str, entries: Optional[Sequence[BaselineEntry]],
        emit_baseline: bool = False, quiet: bool = False) -> int:
    """跑一遍全仓。返回退出码。

    entries = None 表示"基线文件不存在"（环境错误，退出码 3）。
    """
    scan = scan_repo(root)
    if scan.header_count == 0 or not scan.exports:
        if not quiet:
            print("ghostapi SKIPPED: 扫描面为空（公共头 %d 个 / 导出符号 %d 个）"
                  % (scan.header_count, len(scan.exports)))
            print("              未跑不等于通过：本门禁当前什么都没检查")
        return EXIT_SKIP
    if entries is None:
        if not quiet:
            print("ERROR: 基线文件不存在：%s" % BASELINE_REL)
            print("       基线只能由人创建与更新；门禁**只读**，不静默创建空基线")
        return EXIT_USAGE

    issues = adjudicate(scan, entries)
    if emit_baseline:
        if not quiet:
            print("ghostapi: 候选基线行（**只打印，不写文件**；登记与否由人决定）：")
            for row in emit_baseline_lines(scan):
                print("  %s" % row)
            print("ghostapi: 提示：基线自 rewrite 即假绿（XK 教训），"
                  "请人工核对后手工编辑 %s" % BASELINE_REL)
    else:
        if not quiet:
            report(scan, issues, root)
    n_err = len([i for i in issues if i.level == LEVEL_ERROR])
    if n_err:
        if not quiet:
            print("ghostapi FAILED: %d 条 ERROR 级违例" % n_err)
        return EXIT_FAIL
    if not quiet:
        print("ghostapi OK: ERROR 0 条")
    return EXIT_PASS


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
        description="XMath 公共面幽灵 API 门禁"
                    "（公共头声明了却无定义的公开自由函数 + 分层棘轮）")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--emit-baseline", action="store_true",
                    help="只打印候选基线行，**不写文件**（基线只能由人更新）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（正反例），不扫描仓库")
    args = ap.parse_args(list(argv) if argv is not None else None)

    if args.selftest:
        return selftest()

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        print("ERROR: 仓库根不存在: %s" % root)
        return EXIT_USAGE

    bpath = os.path.join(root, BASELINE_REL.replace("/", os.sep))
    if os.path.isfile(bpath):
        entries, errors = load_baseline(bpath)
        if errors:
            for e in errors:
                print("ERROR: 基线 %s" % e)
            return EXIT_USAGE
    else:
        entries = None
    return run(root, entries, emit_baseline=args.emit_baseline)


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
