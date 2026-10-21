#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/lint.py
模块:   门禁 G3（静态检查）
职责:   源码静态规范门禁：L002/L003/L004/L005/L006/L007/L008/L010/L011/L012/L013
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **本门禁只判"能机械判的"那一半**：01 篇 §3.1 的盒式头、§3.2 的 Doxygen 覆盖、
   §4 的命名、§5 的内存纪律、§6 的禁异常禁 RTTI。其余靠人读。
   **规则分两级**：ERROR（必须级，违者退出码非 0）与 WARN（应当级，默认不判红，
   --strict 时判红）。分级是纪律的一部分：把"应当"也判红会让门禁变成噪声，
   而噪声的门禁会被整体绕过——那等于没有门禁。
   **豁免只许减不许增**：tools/lint-bless.txt 是登记不是额度，每条豁免都要过
   "悬空/哑豁免"自检（见 check_bless_table）。
   **公开声明抽取器是单一真值源**（rev2）：L002/L006 要看的"函数声明"由
   tools/gates/ghostapi.py 的抽取器给出——它按括号配对定位参数表，**参数表跨行
   也不漏**。本文件此前自带的抽取器要求分号与标识符同行，跨行声明整条漏掉
   （实测同仓 21 条），L002/L006 对其**静默放过**：将来有人写了跨行声明却漏写
   Doxygen，门禁不会喊疼——那是"没查"伪装成"通过"。plancheck 的镜像判据已于
   rev2 改用同一个抽取器；两件门禁各写一套解析器，必然出现"这个门禁说 184、
   那个门禁说 163"的静默分叉，而分叉的方向恰好是"少查的那件门禁全绿"。
依赖:   Python 3.8+（仅标准库 argparse/os/re/sys/tempfile）+ 同仓
        tools/gates/ghostapi.py（公开声明抽取器的**单一真值源**）
导出:   CLI：lint.py --root <源码根> [--strict] [--bless <台账>] [--selftest]
不变量: 1) ERROR 级违例使退出码为 1；2) 扫描面为空时退出码为 2（未跑不等于通过）；
        3) 豁免降级只把 ERROR 变 WARN，绝不删除违规；
        4) 公开声明抽取器取不到时**判红**（判据失效的默认方向是保守的一侧，
        不是"没查就是过"）。
线程:   单线程（离线工具）
变更:
   2026-10-20  rev1  初版（门禁体系第一批骨架）。
   2026-10-21  rev2  公开声明抽取器改用 tools/gates/ghostapi.py（修"参数表跨行"
                漏检：L002/L006 此前对跨行声明静默放过）。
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

# 公开声明的抽取器取自 tools/gates/ghostapi.py（**单一真值源**，见盒式头说明）。
# 为什么不自己再写一份：plancheck 的镜像判据（rev2 起）已改用同一个抽取器，
# 两件门禁各写一套解析器必然出现"这个门禁说 184、那个门禁说 163"的静默分叉。
# ghostapi **不 import lint** ⇒ 本文件 import 它**无循环依赖**。
# tools/ 需在 sys.path 上（`from gates import ghostapi`）——与 tools/plancheck.py、
# tools/gates/headercheck.py 同一手法。抽不到时**判红**，不静默放过。
_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

try:
    from gates import ghostapi  # noqa: E402  (tools/ 已在 sys.path 上)
except ImportError:  # pragma: no cover - 降级路径
    ghostapi = None  # type: ignore[assignment]

# ── 规则常量 ───────────────────────────────────────────────────────────────

# 盒式头识别串（01 篇 §3.1）。识别串与七字段是两件事：识别串判定"有没有盒式头"，
# 七字段判定"盒式头齐不齐"。两者都缺才是"没有规范的文件头"。
HEADER_MARK = "XMath — 工业级数学库内核引擎"

# 盒式头七字段（任务书指定集合，顺序不参与判定，只判齐全）。
BOX_FIELDS = ("文件:", "职责:", "依赖:", "导出:", "不变量:", "线程:", "变更:")

# 行宽硬限。.clang-format 的 ColumnLimit 是 100（排版由格式化器负责），
# 本门禁的 120 是**兜底**：格式化器管不到的（生成文件、手改的片段）由它拦。
WIDTH_HARD = 120

CPP_EXTS = (".h", ".hpp", ".hh", ".cpp", ".cc", ".cxx")
PY_EXTS = (".py",)

# 参与扫描的树。tools/ 只扫 .py（门禁脚本自身也是源）。
CPP_ROOTS = ("include", "src", "tests")
TOOL_ROOTS = ("tools",)

# 不适用盒式头检查的文件（包标记文件：无职责可陈述，且规范要求其为空）。
NO_BOX_HEADER = ("tools/gates/__init__.py",)


# ── 违规模型 ───────────────────────────────────────────────────────────────

class Violation(NamedTuple):
    """一条违例。text() 是豁免台账的唯一匹配串。"""

    rule: str
    level: str
    rel: str
    line: int
    detail: str

    def text(self) -> str:
        return "%s:%d %s %s" % (self.rel, self.line, self.rule, self.detail)


def _v(rule: str, level: str, rel: str, line: int, detail: str) -> Violation:
    return Violation(rule, level, rel, line, detail)


# ── 源码扫描基元 ───────────────────────────────────────────────────────────

def read_text(path: str) -> str:
    """读文件（UTF-8，坏字节替换）。门禁不因编码问题崩掉。"""
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        return f.read()


class Comment(NamedTuple):
    """一处注释。tail = 块注释闭合后同一行的尾随文本（行注释为空）。"""

    line: int          # 起始行号
    kind: str          # "line" | "block"
    body: str          # 注释原文
    tail: str          # 块注释闭合后同行余下的文本


def scan_source(text: str) -> Tuple[str, List[Comment]]:
    """把源码切成 (代码, 注释列表)。

    代码 = 注释与字符串字面量内容都挖空后的文本，**行号与原文一一对应**；
    注释列表 = Comment 列表。

    为什么把字符串内容也挖空：诊断文案里的 "new" 不是裸 new，格式串里的
    "XM_OK" 也不是定义。挖空后 L004/L005/L011 的判据只看得见真代码。
    字符串里的注释起始符同样不算注释——否则判据会扫到自己的实现。
    """
    code: List[str] = []
    comments: List[Comment] = []
    i = 0
    n = len(text)
    line = 1
    while i < n:
        ch = text[i]
        nxt = text[i + 1] if i + 1 < n else ""
        if ch == "/" and nxt == "/":
            j = text.find("\n", i)
            j = n if j < 0 else j
            body = text[i:j]
            comments.append(Comment(line, "line", body, ""))
            code.append(" " * len(body))
            line += body.count("\n")
            i = j
            continue
        if ch == "/" and nxt == "*":
            j = text.find("*" + "/", i + 2)
            if j < 0:
                body = text[i:]
                comments.append(Comment(line, "block", body, ""))
                code.append("".join("\n" if c == "\n" else " " for c in body))
                line += body.count("\n")
                i = i + len(body)
                continue
            eol = text.find("\n", j + 2)
            eol = n if eol < 0 else eol
            body = text[i:j + 2]
            comments.append(Comment(line, "block", body, text[j + 2:eol]))
            code.append("".join("\n" if c == "\n" else " " for c in body))
            line += body.count("\n")
            i = j + 2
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


def iter_files(root: str, bases: Sequence[str], exts: Sequence[str]) -> List[Tuple[str, str]]:
    """列出 (相对路径, 绝对路径)。相对路径一律用正斜杠。"""
    out: List[Tuple[str, str]] = []
    for base in bases:
        base_dir = os.path.join(root, base.replace("/", os.sep))
        if not os.path.isdir(base_dir):
            continue
        for dirpath, dirs, files in os.walk(base_dir):
            dirs.sort()
            for name in sorted(files):
                if not name.endswith(tuple(exts)):
                    continue
                full = os.path.join(dirpath, name)
                rel = os.path.relpath(full, root).replace("\\", "/")
                out.append((rel, full))
    return out


def collect_files(root: str) -> Tuple[List[Tuple[str, str]], List[Tuple[str, str]]]:
    """返回 (C/C++ 文件, Python 工具文件)。"""
    cpp = iter_files(root, CPP_ROOTS, CPP_EXTS)
    py = iter_files(root, TOOL_ROOTS, PY_EXTS)
    return cpp, py


def line_depths(code: str) -> List[int]:
    """每行**行首**的花括号深度（挖空字符串后计算）。"""
    depths: List[int] = []
    depth = 0
    for line in code.split("\n"):
        depths.append(depth)
        for ch in line:
            if ch == "{":
                depth += 1
            elif ch == "}":
                depth = depth - 1 if depth > 0 else 0
    return depths


# ── L002 公共头自由函数命名 ────────────────────────────────────────────────

# 公共头自由函数名必须带 Xm 前缀。01 篇 §4 给了两种合法形态：
#   类型式：XmStatus（大驼峰，无下划线）
#   C API 式：XmSpecial_Gamma / XmStatus_Text（Xm + 大驼峰段 + 下划线 + 大驼峰段）
# 两种都必须接受——只认其中一种会把另一半合法命名判成违规。
# 判据只管"**带不带 Xm 前缀 + 是不是大驼峰段**"；"模块段不得为空"这类细则
# 归 22 篇命名细则（后续批次），不塞进 L002（L002 是应当级，不该制造假红）。
def is_xm_name(name: str) -> bool:
    """是否 Xm 前缀 + 大驼峰段形态。"""
    if not name.startswith("Xm") or len(name) <= 2:
        return False
    rest = name[2:]
    if rest.startswith("_"):
        rest = rest[1:]
    if not rest:
        return False
    for seg in rest.split("_"):
        if not seg or not seg[0].isupper():
            return False
    return True

# 关键字：出现在"返回类型位置"时不是类型，不能当声明判据。
CPP_KEYWORDS = frozenset({
    "if", "for", "while", "switch", "return", "sizeof", "new", "delete", "throw",
    "try", "catch", "case", "do", "else", "break", "continue", "defined",
    "static_assert", "decltype", "noexcept", "alignof", "operator", "template",
    "typename", "requires", "co_await", "co_yield", "and", "or", "not",
    "public", "private", "protected", "friend", "using", "namespace",
    "typedef", "struct", "union", "enum", "class",
})

# 通用声明名模式：标识符后紧跟左括号。**排除** `::` / `.` / `->` / `~` 之前的
# 名字——限定名与成员访问不是自由函数声明（故用负向先行断言挡掉）。
RE_IDENT_CALL = re.compile(r"(?<![\w:.>~])([A-Za-z_]\w*)\s*\(")
# 全大写名是宏（XM_CHECK / XM_OK），不是函数声明。
RE_MACRO_NAME = re.compile(r"^[A-Z][A-Z0-9_]*$")


# ── 公开函数声明抽取器（单一真值源：tools/gates/ghostapi.py）──────────────
#
# **rev2 之前本文件自带一套抽取器**，它要求"分号与标识符同行"，于是**参数表跨行**
# 的声明整条漏掉（L002/L006 对其静默放过）。现在改用 ghostapi 的抽取器：它按
# `(` 与 `)` **配对**定位参数表，跨几行都不漏。
#
# **为什么不自己再写一份解析器**：plancheck 的镜像判据（rev2 起）已经改用
# ghostapi 的抽取器。两件门禁各写一套解析器，必然出现"这个门禁说 184、那个门禁
# 说 163"的静默分叉，而分叉的方向恰好是"少查的那件门禁全绿"。
#
# **本函数是两段并集**（缺一不可）：
#   ① Xm* 公开声明 —— 直接调 ghostapi.scan_header（**与 plancheck 同一个函数、
#      同一口径**：全文件跨度，不限 extern "C"），故 L002/L006 与镜像判据
#      天生一致，不会分叉；
#   ② 非 Xm* 声明 —— L002 的牙齿。命名规则要能管住"根本没有 Xm 前缀"的名字，
#      而 ghostapi 的抽取器是**导出面**抽取器（只认 Xm*），故这一段复用它的
#      **判据基元**（括号配对、返回类型成立、typedef/模板语境、函数指针形态），
#      只把"名字"这一步放宽到任意标识符。
#
# 两段按名字前缀天然不相交（Xm* 归①、其余归②），故并集无需去重。

def _decls_xm(code: str) -> List[Tuple[int, str]]:
    """Xm* 公开声明（走 ghostapi 的抽取器；全文件跨度，不限 extern "C"）。

    口径与 tools/plancheck.py 的 header_declarations 第①趟**逐字一致**：
    两件门禁因此不会各报各的声明数。
    """
    if ghostapi is None:
        return []
    decls, _outside, _inline = ghostapi.scan_header(code, [(0, len(code))])
    return [(line, name) for (name, _args, line) in decls]


def _directive_lines(code: str) -> Set[int]:
    """预处理指令所在的行号集合（含反斜杠续行）。

    为什么要单独标出来：`#define` 的宏体里出现的 `名字(...)` 不是函数声明。
    旧抽取器靠"跳过以 # 开头的行"避开它；这里要把**续行**一起算进去。
    """
    out: Set[int] = set()
    lines = code.split("\n")
    i = 0
    while i < len(lines):
        if not lines[i].lstrip().startswith("#"):
            i += 1
            continue
        out.add(i + 1)
        while i + 1 < len(lines) and lines[i].rstrip().endswith("\\"):
            i += 1
            out.add(i + 1)
        i += 1
    return out


def _decls_non_xm(code: str) -> List[Tuple[int, str]]:
    """非 Xm* 的自由函数声明（L002 的检查面）。"""
    if ghostapi is None:
        return []
    out: List[Tuple[int, str]] = []
    directives = _directive_lines(code)
    for m in RE_IDENT_CALL.finditer(code):
        name = m.group(1)
        if name.startswith("Xm"):
            continue                        # Xm* 归 _decls_xm，避免重复计
        if name in CPP_KEYWORDS or name in ghostapi.NOT_A_TYPE:
            continue                        # 关键字不是返回类型
        if RE_MACRO_NAME.match(name):
            continue                        # 宏调用不是函数声明
        line = code.count("\n", 0, m.start()) + 1
        if line in directives:
            continue                        # 宏体里的调用不是声明
        open_idx = m.end() - 1              # RE_IDENT_CALL 已吃掉左括号
        close = ghostapi.match_paren(code, open_idx)
        if close is None:
            continue
        j = close + 1
        while j < len(code) and code[j] in " \t\r\n":
            j += 1
        if j >= len(code) or code[j] != ";":
            continue                        # 不是原型（是定义或调用）
        if ghostapi.in_typedef_context(code, m.start()):
            continue                        # 函数指针 typedef 不是函数声明
        if ghostapi.RE_FUNC_PTR_TAIL.search(code[max(0, m.start() - 8):m.start()]):
            continue                        # (*Name) 形态的函数指针类型
        if not ghostapi.return_type_ok(code, m.start()):
            continue                        # 返回类型不成立：这是调用不是声明
        if ghostapi.in_template_context(code, m.start()):
            continue                        # 模板声明不产生 C 链接符号
        out.append((line, name))
    return out


def iter_fn_declarations(code: str) -> List[Tuple[int, str]]:
    """产出 (行号, 函数名)：**全部**函数原型声明，含**参数表跨行**的。

    code 入参是已挖空注释与字符串的代码文本（lint.scan_source 的产物）。
    判定细则（返回类型成立、不是宏/调用/函数指针/模板）全部取自
    tools/gates/ghostapi.py 的判据基元——见上文"两段并集"说明。
    """
    return sorted(_decls_xm(code) + _decls_non_xm(code))


def check_l002(rel: str, text: str) -> List[Violation]:
    """L002（应当级）：公共头自由函数声明须 Xm 前缀大驼峰。"""
    if ghostapi is None:
        return [_v("L002", "ERROR", rel, 1,
                   "判据失效：取不到公开声明抽取器 tools/gates/ghostapi.py"
                   "（声明集合的单一真值源）——本规则未运行，未跑不等于通过")]
    code, _ = scan_source(text)
    out: List[Violation] = []
    for lineno, name in iter_fn_declarations(code):
        if is_xm_name(name):
            continue
        out.append(_v("L002", "WARN", rel, lineno,
                      "自由函数 `%s` 非 Xm 前缀大驼峰（01 篇 §4）" % name))
    return out


# ── L003 行宽与 Tab ────────────────────────────────────────────────────────

def check_l003(rel: str, text: str) -> List[Violation]:
    """L003（必须级）：行宽 <= 120 且禁 Tab 缩进。"""
    out: List[Violation] = []
    for i, line in enumerate(text.split("\n"), 1):
        if len(line) > WIDTH_HARD:
            out.append(_v("L003", "ERROR", rel, i,
                          "行宽 %d > %d" % (len(line), WIDTH_HARD)))
        if line.startswith("\t"):
            out.append(_v("L003", "ERROR", rel, i, "Tab 缩进"))
    return out


# ── L004 裸 new / delete ───────────────────────────────────────────────────

RE_NEW_DELETE = re.compile(r"(?<![\w:])(new|delete)\b")
RE_DELETE_FN = re.compile(r"=\s*delete\b")


def check_l004(rel: str, text: str) -> List[Violation]:
    """L004（必须级）：禁裸 new/delete（含 []、placement、自定义 operator new）。

    放行一种形态：`= delete`（C++11 删除函数），它与内存释放无关。
    """
    code, _ = scan_source(text)
    out: List[Violation] = []
    for i, line in enumerate(code.split("\n"), 1):
        masked = RE_DELETE_FN.sub(" ", line)
        for m in RE_NEW_DELETE.finditer(masked):
            out.append(_v("L004", "ERROR", rel, i,
                          "裸 `%s`（01 篇 §5：内存一律走 XmMem）" % m.group(1)))
    return out


# ── L005 异常与 RTTI ───────────────────────────────────────────────────────

RE_EXCEPTION_RTTI = re.compile(r"\b(throw|try|catch|typeid|dynamic_cast)\b")


def check_l005(rel: str, text: str) -> List[Violation]:
    """L005（必须级）：禁异常与 RTTI（异常跨 C ABI 边界即 UB；RTTI 破坏 ABI 冻结）。"""
    code, _ = scan_source(text)
    out: List[Violation] = []
    for i, line in enumerate(code.split("\n"), 1):
        m = RE_EXCEPTION_RTTI.search(line)
        if m:
            out.append(_v("L005", "ERROR", rel, i,
                          "`%s`（01 篇 §6：禁异常禁 RTTI）" % m.group(1)))
    return out


# ── L006 Doxygen 覆盖 ──────────────────────────────────────────────────────

def find_doc_block_above(lines: Sequence[str], lineno: int) -> Optional[str]:
    """取声明行正上方紧邻的注释块（/** */ 或 /// 连续行）；没有则返回 None。"""
    i = lineno - 2                      # 0 基下标：声明行的上一行
    while i >= 0 and not lines[i].strip():
        i -= 1
    if i < 0:
        return None
    line = lines[i].rstrip()
    if line.endswith("*/"):
        j = i
        while j >= 0 and not lines[j].lstrip().startswith("/*"):
            j -= 1
        if j < 0:
            return None
        return "\n".join(lines[j:i + 1])
    if line.lstrip().startswith("///"):
        j = i
        while j >= 0 and lines[j].lstrip().startswith("///"):
            j -= 1
        return "\n".join(lines[j + 1:i + 1])
    return None


def check_l006(rel: str, text: str) -> List[Violation]:
    """L006（应当级）：公共头每个 Xm* 声明须紧邻 Doxygen 块且含 @brief。"""
    if ghostapi is None:
        return [_v("L006", "ERROR", rel, 1,
                   "判据失效：取不到公开声明抽取器 tools/gates/ghostapi.py"
                   "（声明集合的单一真值源）——本规则未运行，未跑不等于通过")]
    code, _ = scan_source(text)
    lines = text.split("\n")
    out: List[Violation] = []
    for lineno, name in iter_fn_declarations(code):
        if not name.startswith("Xm"):
            continue
        block = find_doc_block_above(lines, lineno)
        if block is None:
            out.append(_v("L006", "WARN", rel, lineno,
                          "`%s` 缺相邻 Doxygen 块（01 篇 §3.2.1）" % name))
        elif "@brief" not in block:
            out.append(_v("L006", "WARN", rel, lineno,
                          "`%s` 的相邻 Doxygen 块缺 @brief" % name))
    return out


# ── L007 盒式文件头 ────────────────────────────────────────────────────────

RE_HEAD_WINDOW = re.compile(r"/\*.*?\*/|^\s*(?:r)?\"\"\".*?\"\"\"", re.S | re.M)


def check_box_header(rel: str, text: str) -> List[Violation]:
    """L007（必须级）：盒式文件头齐全（识别串 + 七字段）。

    扫描窗口取**文件开头那个块注释/文档串的结尾**（语义边界），不是固定字节数：
    盒式头自带一条会不断变长的变更记录，按固定窗口会把"多写一条变更记录"
    变成一条新的违规——那是坏规则。
    """
    if rel.replace("\\", "/") in NO_BOX_HEADER:
        return []
    m = RE_HEAD_WINDOW.search(text)
    head = text[:m.end()] if m else text[:4096]
    if HEADER_MARK not in head:
        return [_v("L007", "ERROR", rel, 1,
                   "缺少盒式文件头识别串 `%s`（01 篇 §3.1）" % HEADER_MARK)]
    missing = [f for f in BOX_FIELDS if f not in head]
    if missing:
        return [_v("L007", "ERROR", rel, 1,
                   "盒式头缺字段 %s（01 篇 §3.1）" % "、".join(missing))]
    return []


# 规则号别名：plancheck.py 以规则号引用本判据，避免两处各写一份盒式头口径。
check_l007 = check_box_header


# ── L008 空断言 ────────────────────────────────────────────────────────────

RE_EMPTY_ASSERT = re.compile(r"\b(?:assert|XM_ASSERT|XM_CHECK|XM_REQUIRE)\s*\(\s*(?:true|1)\b")


def check_l008(rel: str, text: str) -> List[Violation]:
    """L008（必须级）：空断言（恒真断言等于没断言）。"""
    code, _ = scan_source(text)
    out: List[Violation] = []
    for i, line in enumerate(code.split("\n"), 1):
        if RE_EMPTY_ASSERT.search(line):
            out.append(_v("L008", "ERROR", rel, i, "空断言（恒真条件）"))
    return out


# ── L010 块注释中途闭合 ────────────────────────────────────────────────────

def check_l010(rel: str, text: str) -> List[Violation]:
    """L010（必须级）：多行块注释不得在中途闭合后同行仍有文本。

    典型病灶：在说明段里写 "XmAttr_ 族 + 星号 + 斜杠" 这类"类型族"写法，
    其中的注释终止符被词法器当成注释结束，把后续说明甩到文件作用域，
    编译报"扩展字符不能作标识符"。

    **只判多行块注释**：单行块注释后同行有代码（`/* 说明 */ int x = 1;`）
    是合法 C++，判它就是假红。判据取注释的语义边界（扫注释时一并记录
    闭合后的同行尾随文本），不是裸文本里找终止符——后者会扫到字符串。
    """
    _code, comments = scan_source(text)
    out: List[Violation] = []
    for c in comments:
        if c.kind != "block":
            continue
        if "\n" not in c.body:
            continue                       # 单行块注释：闭合后有代码是合法的
        if not re.search(r"[0-9A-Za-z一-鿿]", c.tail):
            continue
        out.append(_v("L010", "ERROR", rel,
                      c.line + c.body.count("\n"),
                      "块注释中途闭合且同行仍有文本（疑似注释内写了注释终止符）"))
    return out


# ── L011 注释里的 XM_* 标识符必须真实存在 ──────────────────────────────────

RE_XM_SYMBOL = re.compile(r"\bXM_[A-Z][A-Z0-9_]*\b")

# 注释里把某个 XM_* 标识符显式标为"字面量"的约定（公共头哨兵文本的写法，
# 如 "返回 `XM_UNKNOWN` 哨兵文本（该串是字面量、不是符号）"）。这类引用不是
# 符号引用，是**字符串内容**，拿它判红等于逼人删掉有用的契约说明。
LITERAL_MARK = "字面量"
LITERAL_WINDOW = 40


def is_prefix_family(sym: str, defined: Set[str]) -> bool:
    """前缀族记法（XM_CAP_ / XM_SEG_ 这类"族 + 通配"写法）不是具体符号。"""
    if sym.endswith("_"):
        return True
    for d in defined:
        if len(d) > len(sym) and d.startswith(sym):
            return True
    return False


def extract_string_contents(text: str) -> List[str]:
    """列出源码里的字符串/字符字面量原文（含引号）。

    用途：L011 的"符号是否真实存在"要认**字面量文本**——公共头注释里写的
    `XM_UNKNOWN` 哨兵文本，其本体就是代码里的一个字符串常量，不是符号。
    把它当未定义符号判红，等于逼人删掉有用的契约说明。
    """
    out: List[str] = []
    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
        if ch == "/" and text[i + 1:i + 2] == "/":
            j = text.find("\n", i)
            i = n if j < 0 else j
            continue
        if ch == "/" and text[i + 1:i + 2] == "*":
            j = text.find("*" + "/", i + 2)
            i = n if j < 0 else j + 2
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
            out.append(text[i:j])
            i = j
            continue
        i += 1
    return out


def collect_defined_symbols(root: str) -> Set[str]:
    """仓内**代码**里出现过的 XM_* 标识符集合（含字符串字面量里的文本）。"""
    defined: Set[str] = set()
    cpp, _ = collect_files(root)
    for _rel, full in cpp:
        raw = read_text(full)
        code, _c = scan_source(raw)
        defined |= set(RE_XM_SYMBOL.findall(code))
        for lit in extract_string_contents(raw):
            defined |= set(RE_XM_SYMBOL.findall(lit))
    return defined


def check_l011(rel: str, text: str, defined: Set[str]) -> List[Violation]:
    """L011（必须级）：注释/正文引用的 XM_* 标识符必须真实存在。

    头注释是契约：注释里引用一个不存在的枚举值/宏/类型，照它写码就会得到
    未定义行为，而编译通过、测试全绿——只有真照文档写码才踩。
    """
    _code, comments = scan_source(text)
    out: List[Violation] = []
    for c in comments:
        for sym in sorted(set(RE_XM_SYMBOL.findall(c.body))):
            if sym in defined:
                continue
            if is_prefix_family(sym, defined):
                continue
            marked_literal = False
            for m in RE_XM_SYMBOL.finditer(c.body):
                if m.group(0) != sym:
                    continue
                if LITERAL_MARK in c.body[m.end():m.end() + LITERAL_WINDOW]:
                    marked_literal = True
                    break
            if marked_literal:
                continue
            out.append(_v("L011", "ERROR", rel, c.line,
                          "注释引用未定义标识符 `%s`（头注释是契约）" % sym))
    return out


# ── L012 文件作用域可变变量 ────────────────────────────────────────────────

RE_FILE_VAR = re.compile(
    r"^(?!#)(?!\s)"
    r"(?!(?:static\s+)?(?:const|constexpr|consteval|constinit)\b)"
    r"(?!(?:class|struct|enum|union|namespace|template|typedef|using|extern|"
    r"friend|public|private|protected|return|static_assert)\b)"
    r"([A-Za-z_][A-Za-z0-9_:<>,\s\*&]*?)\s+([A-Za-z_]\w*)"
    r"(\s*\[[^\]]*\])?\s*(=[^;]*)?;\s*$"
)


def check_l012(rel: str, text: str) -> List[Violation]:
    """L012（必须级）：文件作用域可变变量（禁静态全局可变状态）。

    判据取**列 0 锚点**：本仓强制 4 空格缩进，函数体内的语句必带缩进，
    故列 0 声明即文件作用域；函数内的 static 天然落在缩进里，不误报。
    constexpr 表与 const 表放行（只读常量表是合法的全局状态）。
    """
    code, _ = scan_source(text)
    out: List[Violation] = []
    for i, line in enumerate(code.split("\n"), 1):
        m = RE_FILE_VAR.match(line)
        if not m:
            continue
        name = m.group(2)
        out.append(_v("L012", "ERROR", rel, i,
                      "文件作用域可变变量 `%s`（01 篇 §6：禁静态全局可变状态）" % name))
    return out


# ── L013 版本化结构的局部裸声明 ────────────────────────────────────────────

RE_STRUCT_DEF = re.compile(r"\b(?:struct|class)\s+([A-Za-z_]\w*)\s*(?::[^{;]*)?\{")


def collect_versioned_types(root: str) -> Set[str]:
    """带 structSize 字段的类型集合（版本化结构）。"""
    types: Set[str] = set()
    cpp, _ = collect_files(root)
    for _rel, full in cpp:
        code, _c = scan_source(read_text(full))
        for m in RE_STRUCT_DEF.finditer(code):
            name = m.group(1)
            depth = 0
            body = ""
            for j in range(m.end() - 1, len(code)):
                if code[j] == "{":
                    depth += 1
                elif code[j] == "}":
                    depth -= 1
                    if depth == 0:
                        body = code[m.end():j]
                        break
            else:
                body = code[m.end():]
            if "structSize" in body:
                types.add(name)
    return types


def check_l013(rel: str, text: str, types: Set[str]) -> List[Violation]:
    """L013（必须级）：版本化结构（带 structSize）的局部裸声明未完整初始化。

    版本化结构的 structSize 字段是契约的一部分：裸声明 `XmFoo f;` 留下未初始化的
    垃圾版本号，后续读到的结构体可能来自别的版本——这是最难查的一类缺陷。

    **放行一种规范写法**：声明后紧跟 `memset(&f, 0, sizeof f)` 再逐字段赋值，
    是版本化结构的**正确用法**（零初始化 + 显式填版本号），判它红是假红。
    故看声明后 4 行内有没有对该变量的 memset 归零。
    """
    code, _ = scan_source(text)
    depths = line_depths(code)
    lines = code.split("\n")
    out: List[Violation] = []
    for name in sorted(types):
        pat = re.compile(r"\b%s\s+([A-Za-z_]\w*)\s*(?:\[[^\]]*\])?\s*(=|\{|;)" % re.escape(name))
        for i, line in enumerate(lines, 1):
            if depths[i - 1] < 1:
                continue                       # 文件作用域/参数位置不算局部声明
            m = pat.search(line)
            if not m:
                continue
            if m.group(2) == ";":
                var = m.group(1)
                window = "\n".join(lines[i - 1:i + 3])
                if (re.search(r"\bmemset\s*\(\s*&\s*%s\b" % re.escape(var), window)
                        and re.search(r"\bmemset\s*\([^;]*,\s*0\b", window)):
                    continue                   # 零初始化 + 显式填版本号：规范写法
                out.append(_v("L013", "ERROR", rel, i,
                              "版本化结构 `%s` 局部裸声明未初始化" % name))
    return out


# ── 豁免台账 ───────────────────────────────────────────────────────────────

def load_bless(path: str) -> List[Tuple[int, str]]:
    """读台账：只取非空且不以 '#' 开头的行（注释与空行不参与匹配）。"""
    rows: List[Tuple[int, str]] = []
    if not os.path.isfile(path):
        return rows
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for lineno, raw in enumerate(f, 1):
            text = raw.strip()
            if not text or text.startswith("#"):
                continue
            rows.append((lineno, text))
    return rows


def bless_matches(viol_text: str, row_text: str) -> bool:
    """一条台账能否赦免某条违例——降级与自检共用的唯一判定实现。

    口径：按空白切 token，要求全部 token 出现在（归一化后的）违例串里，
    即**子串包含**语义。路径分隔符归一为正斜杠，否则 Windows 上豁免永不命中。
    """
    v = viol_text.replace("\\", "/")
    return all(tok in v for tok in row_text.replace("\\", "/").split())


def apply_bless(root: str, bless_path: str,
                violations: List[Violation]) -> Tuple[List[Violation], List[Violation]]:
    """应用豁免并做台账自检。返回 (降级后的违例, 台账自检错误)。

    顺序是纪律：**降级之后**才做自检。自检判红用的必须是**降级前**的真实违规集，
    否则被降级的违规会把台账自检自己也赦免掉（恒绿且看不出来）。
    """
    rows = load_bless(bless_path)
    downgraded: List[Violation] = []
    for v in violations:
        if any(bless_matches(v.text(), row) for _ln, row in rows):
            downgraded.append(v._replace(level="WARN"))
        else:
            downgraded.append(v)

    errors: List[Violation] = []
    for lineno, text in rows:
        toks = text.split()
        if len(toks) != 3:
            errors.append(_v("BLESS", "ERROR", "tools/lint-bless.txt", lineno,
                             "台账数据行必须恰为 <路径> <规则号> <符号名>，"
                             "禁止尾部注释（原行: %s）" % text))
            continue
        rel_file = toks[0].replace("/", os.sep)
        if not os.path.isfile(os.path.join(root, rel_file)):
            errors.append(_v("BLESS", "ERROR", "tools/lint-bless.txt", lineno,
                             "悬空豁免：指向不存在的文件 `%s`（豁免已失效，请删除该行）"
                             % toks[0]))
            continue
        if not any(bless_matches(v.text(), text) for v in violations):
            errors.append(_v("BLESS", "ERROR", "tools/lint-bless.txt", lineno,
                             "哑豁免：`%s` 存在但该行 token 在真实违规集里一条都匹配不上"
                             "（该行现在什么都不赦免，请改正 token 或删除该行）" % toks[0]))
    return downgraded, errors


# ── 规则调度 ───────────────────────────────────────────────────────────────

def collect_violations(root: str) -> Tuple[List[Violation], Dict[str, int]]:
    """跑全部规则，返回 (违例列表, 各规则扫描面统计)。"""
    cpp, py = collect_files(root)
    out: List[Violation] = []
    stats: Dict[str, int] = {}

    inc = [p for p in cpp if p[0].startswith("include/")]
    src = [p for p in cpp if p[0].startswith("src/")]
    all_src = cpp + py

    # 公开声明抽取数（**可观测的读数**）：与 plancheck 的镜像判据同源同口径，
    # 两个数天生一致。若哪天它们分叉，读者当场看得见——分叉的方向恰好是
    # "少查的那件门禁全绿"，那是最坏的一类失效。
    decl_xm = 0
    decl_total = 0
    for _rel, full in inc:
        code, _c = scan_source(read_text(full))
        decls = iter_fn_declarations(code)
        decl_total += len(decls)
        decl_xm += len([1 for (_ln, name) in decls if name.startswith("Xm")])
    stats["decl_xm"] = decl_xm
    stats["decl_total"] = decl_total

    if ghostapi is None:
        # 判据失效 ⇒ 判红：判据失效的默认方向是保守的一侧，不是"没查就是过"。
        # 只报一条（不按文件重复报），否则同一条告警会把门禁噪声淹掉。
        out.append(_v("L002", "ERROR", "tools/lint.py", 1,
                      "判据失效：取不到公开声明抽取器 tools/gates/ghostapi.py"
                      "（声明集合的单一真值源）——L002/L006 未运行，未跑不等于通过"))
        out.append(_v("L006", "ERROR", "tools/lint.py", 1,
                      "判据失效：取不到公开声明抽取器 tools/gates/ghostapi.py"
                      "（声明集合的单一真值源）——L002/L006 未运行，未跑不等于通过"))
    else:
        for rel, full in inc:
            out += check_l002(rel, read_text(full))
            out += check_l006(rel, read_text(full))
    for rel, full in src:
        out += check_l004(rel, read_text(full))
        out += check_l005(rel, read_text(full))
    for rel, full in all_src:
        out += check_l003(rel, read_text(full))
        out += check_box_header(rel, read_text(full))
        out += check_l008(rel, read_text(full))
        out += check_l010(rel, read_text(full))
        if rel.endswith(CPP_EXTS):
            out += check_l012(rel, read_text(full))

    defined = collect_defined_symbols(root)
    stats["L011_defined"] = len(defined)
    if defined:
        for rel, full in all_src:
            out += check_l011(rel, read_text(full), defined)
    else:
        stats["L011_skipped"] = 1

    versioned = collect_versioned_types(root)
    stats["L013_types"] = len(versioned)
    if versioned:
        for rel, full in cpp:
            out += check_l013(rel, read_text(full), versioned)
    else:
        stats["L013_skipped"] = 1

    stats["cpp_files"] = len(cpp)
    stats["py_files"] = len(py)
    return out, stats


# ── 自测 ───────────────────────────────────────────────────────────────────

def _cpp(text: str) -> str:
    """自测用 C++ 片段的公共外壳。"""
    return text


def selftest() -> int:
    """判据自测：每条规则正例必须命中、反例必须不命中。

    为何内建：判据被改坏时门禁不会自己喊疼——收紧正则漏掉真违规与放宽正则
    引入假红，两种都表现为"门禁绿"。用例跑的是**真实的规则函数**，不是复制的
    判定逻辑：判据有两份实现时，改一份不改另一份就是恒绿断言的温床。
    """
    cases: List[Tuple[str, str, str, bool, int]] = []
    # (用例号, 规则, 说明, 期望命中数, 命中条数下限)
    cases += [
        ("L002-P1", "L002", "小写自由函数无 Xm 前缀",
         "void fooBar(int x);\n", 1),
        ("L002-N1", "L002", "C API 形态 XmSpecial_Gamma 合法", "XmStatus XmSpecial_Gamma(double x);\n", 0),
        ("L002-N2", "L002", "类型式 XmStatus 合法", "XmStatus XmStatus(void);\n", 0),
        ("L002-N3", "L002", "宏调用不是函数声明", "XM_CHECK(n > 0, XM_BAD_PARAM);\n", 0),
        ("L002-P2", "L002", "参数表跨行的声明缺 Xm 前缀",
         "XmStatus helperCross(\n    double x,\n    int32_t n);\n", 1),
        ("L003-P1", "L003", "行宽超限", "x" * 121 + "\n", 1),
        ("L003-P2", "L003", "Tab 缩进", "\tx = 1;\n", 1),
        ("L003-N1", "L003", "行宽在限内", "x" * 120 + "\n", 0),
        ("L004-P1", "L004", "裸 new[]", "int* p = new int[10];\n", 1),
        ("L004-P2", "L004", "placement new", "void* q = new (buf) int;\n", 1),
        ("L004-P3", "L004", "自定义 operator new", "void* operator new(size_t n);\n", 1),
        ("L004-N1", "L004", "删除函数不是裸 delete", "XmFoo() = delete;\n", 0),
        ("L004-N2", "L004", "字符串里的 new 不算", 'const char* s = "new";\n', 0),
        ("L005-P1", "L005", "throw", "void f() { throw 1; }\n", 1),
        ("L005-P2", "L005", "catch", "void f() { try { } catch (...) { } }\n", 1),
        ("L005-P3", "L005", "dynamic_cast", "void f(B* p) { D* d = dynamic_cast<D*>(p); }\n", 1),
        ("L005-N1", "L005", "标识符含 try 非关键字", "int retryCount = 0;\n", 0),
        ("L006-P1", "L006", "声明缺相邻 Doxygen", "XmStatus XmA_Foo(double x);\n", 1),
        ("L006-P2", "L006", "Doxygen 块缺 @brief",
         "/**\n * @param x 输入。\n */\nXmStatus XmA_Foo(double x);\n", 1),
        ("L006-N1", "L006", "相邻 Doxygen 含 @brief",
         "/**\n * @brief 计算。\n */\nXmStatus XmA_Foo(double x);\n", 0),
        ("L006-P3", "L006", "参数表跨行的声明缺相邻 Doxygen",
         "XmStatus XmA_Cross(\n    double x,\n    int32_t n);\n", 1),
        ("L008-P1", "L008", "恒真断言", "XM_ASSERT(true);\n", 1),
        ("L008-N1", "L008", "真条件断言", "XM_ASSERT(n > 0);\n", 0),
        ("L010-P1", "L010", "多行块注释中途闭合后仍有文本",
         "/* 说明\n * 更多 " + "*" + "/ 这里还有文本\n", 1),
        ("L010-N1", "L010", "正常块注释闭合", "/* 说明 */\n", 0),
        ("L010-N2", "L010", "单行块注释后有代码是合法的", "/* 说明 */ int x = 1;\n", 0),
        ("L012-P1", "L012", "文件作用域可变变量", "int gCounter = 0;\n", 1),
        ("L012-P2", "L012", "static 可变全局", "static int gCounter = 0;\n", 1),
        ("L012-N1", "L012", "constexpr 表放行", "constexpr double kPi = 3.14;\n", 0),
        ("L012-N2", "L012", "const 表放行", "const int kMax = 10;\n", 0),
        ("L012-N3", "L012", "函数定义不是变量", "void f() {\n    int x = 0;\n}\n", 0),
    ]

    failures = 0
    total = 0
    by_rule = {
        "L002": check_l002, "L003": check_l003, "L004": check_l004,
        "L005": check_l005, "L006": check_l006, "L008": check_l008,
        "L010": check_l010, "L012": check_l012,
    }
    for cid, rule, desc, content, expect in cases:
        total += 1
        fn = by_rule[rule]
        got = len(fn("src/Case.cpp", content))
        if got != expect:
            failures += 1
            print("selftest FAILED %s %s：期望命中 %d 条，实得 %d 条"
                  % (cid, desc, expect, got))

    # ── 抽取器：参数表跨行的声明必须被抽到（rev2 的核心验收）──────────────
    # 旧抽取器要求"分号与标识符同行"，跨行声明整条漏掉 ⇒ L002/L006 对其静默
    # 放过。旧口径下本例是"抽不到"，而"抽不到"在门禁里表现为**假通过**。
    cross_xm = ("XmStatus XmA_Cross(\n"
                "    double x,\n"
                "    int32_t n);\n")
    total += 1
    got = iter_fn_declarations(scan_source(cross_xm)[0])
    if got != [(1, "XmA_Cross")]:
        failures += 1
        print("selftest FAILED DECL-P1：参数表跨行的声明必须被抽到，实得 %r"
              % (got,))

    # 端到端：真树（临时目录）里的跨行声明 ⇒ 走真实的 collect_violations 路径，
    # L002 与 L006 都必须判红。夹具在临时目录现场生成、用完即删，不碰仓库文件。
    with tempfile.TemporaryDirectory(prefix="xmath_lint_cross_") as tmp:
        inc_dir = os.path.join(tmp, "include", "XMath", "Core")
        os.makedirs(inc_dir)
        with open(os.path.join(inc_dir, "Cross.h"), "w",
                  encoding="utf-8", newline="\n") as f:
            f.write("XMath — 工业级数学库内核引擎\n"
                    "文件:   Cross.h\n职责:   跨行声明夹具\n依赖:   无\n"
                    "导出:   无\n不变量: 无\n线程:   单线程\n"
                    "变更:   2026-10-21  rev1  初版\n"
                    "XmStatus XmA_Cross(\n"
                    "    double x,\n"
                    "    int32_t n);\n"
                    "XmStatus helperCross(\n"
                    "    double x,\n"
                    "    int32_t n);\n")
        violations, _stats = collect_violations(tmp)
        got_l002 = [v for v in violations if v.rule == "L002"]
        got_l006 = [v for v in violations if v.rule == "L006"]
        total += 1
        if len(got_l002) != 1:
            failures += 1
            print("selftest FAILED CROSS-E2E-L002：跨行声明的名字无 Xm 前缀，"
                  "L002 应判红 1 条，实得 %d 条" % len(got_l002))
        total += 1
        if len(got_l006) != 1:
            failures += 1
            print("selftest FAILED CROSS-E2E-L006：跨行声明缺相邻 Doxygen，"
                  "L006 应判红 1 条，实得 %d 条" % len(got_l006))

    # L007 盒式头（需要完整头文本）
    total += 1
    good_box = ("XMath — 工业级数学库内核引擎\n"
                "文件:   a.cpp\n职责:   做事\n依赖:   无\n导出:   无\n"
                "不变量: 无\n线程:   单线程\n变更:   2026-10-20  rev1  初版\n")
    got = len(check_box_header("src/Case.cpp", good_box))
    if got != 0:
        failures += 1
        print("selftest FAILED L007-N1：完整盒式头不应命中，实得 %d 条" % got)
    total += 1
    got = len(check_box_header("src/Case.cpp", "XMath — 工业级数学库内核引擎\n文件: a.cpp\n"))
    if got != 1:
        failures += 1
        print("selftest FAILED L007-P1：缺字段的盒式头应命中，实得 %d 条" % got)

    # L011 / L013 需要一棵真树，走 collect_* + check_* 的真实路径
    with tempfile.TemporaryDirectory(prefix="xmath_lint_selftest_") as tmp:
        inc = os.path.join(tmp, "include", "XMath", "Core")
        os.makedirs(inc)
        with open(os.path.join(inc, "Foo.h"), "w", encoding="utf-8", newline="\n") as f:
            f.write("XMath — 工业级数学库内核引擎\n文件: Foo.h\n职责: 做事\n"
                    "依赖: 无\n导出: 无\n不变量: 无\n线程: 单线程\n变更: 2026-10-20  rev1  初版\n"
                    "#define XM_OK 0\n"
                    "/* 引用了 XM_MISSING 宏。 */\n"
                    "struct XmVer { int structSize; };\n")
        src = os.path.join(tmp, "src", "Core")
        os.makedirs(src)
        with open(os.path.join(src, "Foo.cpp"), "w", encoding="utf-8", newline="\n") as f:
            f.write("void f() {\n    XmVer v;\n    XmVer w = {};\n}\n")

        defined = collect_defined_symbols(tmp)
        total += 1
        got = len(check_l011("include/XMath/Core/Foo.h",
                             open(os.path.join(inc, "Foo.h"), encoding="utf-8").read(),
                             defined))
        if got != 1:
            failures += 1
            print("selftest FAILED L011-P1：引用未定义 XM_* 应命中 1 条，实得 %d 条" % got)
        total += 1
        got = len(check_l011("include/XMath/Core/Foo.h", "/* 只引用 XM_OK。 */\n", defined))
        if got != 0:
            failures += 1
            print("selftest FAILED L011-N1：引用已定义 XM_* 不应命中，实得 %d 条" % got)

        types = collect_versioned_types(tmp)
        total += 1
        got = len(check_l013("src/Core/Foo.cpp",
                             open(os.path.join(src, "Foo.cpp"), encoding="utf-8").read(),
                             types))
        if got != 1:
            failures += 1
            print("selftest FAILED L013-P1：版本化结构裸声明应命中 1 条，实得 %d 条" % got)

    # 豁免台账自检（用真实的 apply_bless）
    total += 1
    with tempfile.TemporaryDirectory(prefix="xmath_lint_bless_") as tmp:
        with open(os.path.join(tmp, "a.cpp"), "w", encoding="utf-8", newline="\n") as f:
            f.write("int gCounter = 0;\n")
        viol = [check_l012("a.cpp", read_text(os.path.join(tmp, "a.cpp")))[0]]
        good = os.path.join(tmp, "bless.txt")
        with open(good, "w", encoding="utf-8", newline="\n") as f:
            f.write("# 注释行不参与匹配\n\na.cpp L012 gCounter\n")
        down, errs = apply_bless(tmp, good, viol)
        if len(errs) != 0 or down[0].level != "WARN":
            failures += 1
            print("selftest FAILED BLESS-P1：合法豁免应降级为 WARN 且无自检错误，"
                  "实得 level=%s errs=%d" % (down[0].level, len(errs)))
    total += 1
    with tempfile.TemporaryDirectory(prefix="xmath_lint_bless2_") as tmp:
        bad = os.path.join(tmp, "bless.txt")
        with open(bad, "w", encoding="utf-8", newline="\n") as f:
            f.write("nope/missing.cpp L012 gCounter\n")
        down, errs = apply_bless(tmp, bad, [])
        if len(errs) != 1:
            failures += 1
            print("selftest FAILED BLESS-P2：悬空豁免应判红 1 条，实得 %d 条" % len(errs))
    total += 1
    with tempfile.TemporaryDirectory(prefix="xmath_lint_bless3_") as tmp:
        with open(os.path.join(tmp, "a.cpp"), "w", encoding="utf-8", newline="\n") as f:
            f.write("int gCounter = 0;\n")
        bad = os.path.join(tmp, "bless.txt")
        with open(bad, "w", encoding="utf-8", newline="\n") as f:
            f.write("a.cpp L012 gNotExist\n")
        viol = [check_l012("a.cpp", read_text(os.path.join(tmp, "a.cpp")))[0]]
        down, errs = apply_bless(tmp, bad, viol)
        if len(errs) != 1:
            failures += 1
            print("selftest FAILED BLESS-P3：哑豁免应判红 1 条，实得 %d 条" % len(errs))

    if failures:
        print("selftest FAILED: %d/%d 例失败" % (failures, total))
        return 1
    print("selftest OK: %d 例全部符合预期（正例必须命中 / 反例必须不命中）" % total)
    return 0


# ── 入口 ───────────────────────────────────────────────────────────────────

def _fix_stdio() -> None:
    """把 stdout/stderr 钉成 UTF-8（管道场景），控制台保留本机编码。

    为什么：ctest 以管道跑门禁 ⇒ stdout 不是控制台 ⇒ Python 用区域编码写
    （本机 Windows 为 gbk）⇒ 任何不可编码字符会抛 UnicodeEncodeError，
    **把整个门禁崩掉**（不是判红，是进程死、报告为空）。
    控制台保留本机编码是为了让中文按本机代码页正常显示。
    """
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
        description="XMath 静态规范门禁（G3）")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--bless", default=None,
                    help="豁免台账路径（默认 <root>/tools/lint-bless.txt）")
    ap.add_argument("--strict", action="store_true",
                    help="把 WARN 也当判红（默认只判 ERROR）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（正反例），不扫描源码树")
    args = ap.parse_args(list(argv) if argv is not None else None)

    if args.selftest:
        return selftest()

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        print("ERROR: 仓库根不存在: %s" % root)
        return 3
    bless = args.bless or os.path.join(root, "tools", "lint-bless.txt")
    if not os.path.isfile(bless):
        print("WARN: 豁免台账不存在（%s），本次不应用任何豁免" % bless)

    violations, stats = collect_violations(root)
    if stats.get("cpp_files", 0) == 0 and stats.get("py_files", 0) == 0:
        print("lint SKIPPED: 扫描面为空（include/src/tests 无源文件，tools 无 .py）")
        print("            未跑不等于通过：本门禁当前什么都没检查")
        return 2

    downgraded, bless_errors = apply_bless(root, bless, violations)
    final = downgraded + bless_errors

    errors = [v for v in final if v.level == "ERROR"]
    warns = [v for v in final if v.level == "WARN"]
    for v in errors:
        print("ERROR %s:%d %s: %s" % (v.rel, v.line, v.rule, v.detail))
    for v in warns:
        print("WARN  %s:%d %s: %s" % (v.rel, v.line, v.rule, v.detail))

    print("lint: 扫描 C/C++ %d 件、Python %d 件；ERROR %d 条、WARN %d 条"
          % (stats.get("cpp_files", 0), stats.get("py_files", 0),
             len(errors), len(warns)))
    print("lint: 公共头公开声明抽取 %d 个（Xm* %d 个；与 plancheck 镜像判据同源）"
          % (stats.get("decl_total", 0), stats.get("decl_xm", 0)))
    if stats.get("L011_skipped"):
        print("lint: L011 跳过——仓内暂无 XM_* 定义（无扫描面，不是通过）")
    if stats.get("L013_skipped"):
        print("lint: L013 跳过——仓内暂无版本化结构（无扫描面，不是通过）")

    if errors:
        print("lint FAILED: %d 条 ERROR 级违例" % len(errors))
        return 1
    if warns and args.strict:
        print("lint FAILED(--strict): %d 条 WARN 级违例" % len(warns))
        return 1
    print("lint OK: ERROR 0 条" + ("，WARN %d 条（应当级，默认不判红）" % len(warns)
                                   if warns else ""))
    return 0


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
