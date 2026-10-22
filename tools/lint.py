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

   **通用声明面已上提（rev3）**：非 Xm* 的自由函数声明扫描（rev2 起住在本文件里）
   等于给仓库埋下**第三套解析器**的种子——下一个消费者会再写一份，两份口径迟早
   分叉，而分叉的方向恰好是"少查的那件门禁全绿"。现改为调用 tools/gates/
   ghostapi.py 的公开函数 scan_declarations：它与导出面共用同一个 Xm* 候选扫描
   器和同一批判据基元（括号配对、返回类型成立、typedef/模板语境、函数指针形态）。

   **Doxygen 邻接锚到语句首行（rev3）**：返回类型单独占一行时

       /**
        * @brief ...
        */
       XmStatus
       XmA_Cross(int32_t x);

   Doxygen 块紧邻的是**语句**而不是函数名。锚在函数名所在行会判"缺 Doxygen"
   ——那是假红（当前仓内 36 个公共头 0 处此写法，故是**潜伏**假红点而非现红）。

   **抗 TOCTOU（rev3）**：门禁与并行组员同时跑在同一棵树上，组员删文件（合并、
   改名）会让"列目录 → 读文件"之间的窗口里文件消失 ⇒ 未捕获的 FileNotFoundError
   ⇒ **门禁崩掉**（退出码非 0、无任何报告）。上层看到的是"门禁红了"，却分不清
   是"判据失败"还是"工具崩了"——那是最坏的一类不可诊断失败。故读文件时**只吞
   FileNotFoundError**（跳过该文件并在报告里给一条汇总提示），权限/编码等其它
   IO 错误照旧抛出（吞掉它们等于把"读不到"伪装成"读过了"）。

   **L013 的"局部"判定改用块种类（rev4）**：版本化结构（带 structSize）的
   **局部裸声明**未初始化是 ERROR，但"局部"原先按**花括号深度 >= 1** 判定——
   而 struct/class 的**成员声明**同样落在花括号里 ⇒ 按值内嵌一个版本化结构
   必被误判（假阳性）。代价已经付过一次：08 篇 §L4 的 `XmGraph::adjacency`
   为此把按值内嵌改成指针——那是**为工具的假阳性扭曲库代码**，方向错了。
   rev4 起改按**块种类**判定：`file`（文件作用域）/ `ns`（namespace、
   extern "C"）/ `type`（struct/class/union/enum 的体）/ `block`（函数体、
   控制流块）；**最内层块是 `block` 才算局部声明**，最内层块是 `type` 是
   **成员声明**，不属于本规则。判据强度不降：函数体内的裸声明（函数体直声明、
   嵌套块、namespace 内函数、lambda、模板函数、类内成员函数）一律照旧判红，
   并为此扩充了自检正反例——负控在 rev3 口径下**必失败**（见 selftest 的
   L013-N*），故自检不是空的。
依赖:   Python 3.8+（仅标准库 argparse/os/re/sys/tempfile）+ 同仓
        tools/gates/ghostapi.py（公开声明抽取器的**单一真值源**）
导出:   CLI：lint.py --root <源码根> [--strict] [--bless <台账>] [--selftest]
不变量: 1) ERROR 级违例使退出码为 1；2) 扫描面为空时退出码为 2（未跑不等于通过）；
        3) 豁免降级只把 ERROR 变 WARN，绝不删除违规；
        4) 公开声明抽取器取不到时**判红**（判据失效的默认方向是保守的一侧，
        不是"没查就是过"）；
        5) 文件在列举后消失 ⇒ 跳过并计数，**不得崩**（其它 IO 错误照旧抛出）；
        6) L013 的"局部"只认**最内层块种类=block**：成员声明（type 块）不判红、
        函数体（block 块）照旧判红；块栈不配平时不崩也不放宽（按当时栈顶判定）。
线程:   单线程（离线工具）
变更:
   2026-10-20  rev1  初版（门禁体系第一批骨架）。
   2026-10-21  rev2  公开声明抽取器改用 tools/gates/ghostapi.py（修"参数表跨行"
                漏检：L002/L006 此前对跨行声明静默放过）。
   2026-10-21  rev3  通用声明面上提到 ghostapi.scan_declarations（消灭第三套解析
                器）+ Doxygen 邻接锚到语句首行（修跨行返回类型的假红）+ 抗 TOCTOU
                （文件在列举后消失 ⇒ 跳过并计数，不崩）。
   2026-10-22  rev4  L013 的"局部"判定从花括号深度改为**块种类**分类（成员声明
                不再被误判为局部裸声明；按值内嵌与指针两种成员写法都不判红）
                + 扩充 L013 自检（正控 8 形态 / 负控 9 形态 / 分类器单元用例
                11 例；负控在 rev3 口径下必失败 ⇒ 自检咬得住旧缺陷）。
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


class SourceCache:
    """源文本缓存；文件在"列举后、读取前"被删时**跳过并记账**，不得崩。

    为什么要有它：门禁与并行组员同时跑在同一棵树上，组员删文件（合并、改名）
    会让"列目录 → 读文件"之间的窗口里文件消失 ⇒ 未捕获的 FileNotFoundError ⇒
    **门禁崩掉**（退出码非 0、无任何报告）。上层看到的是"门禁红了"，却分不清是
    "判据失败"还是"工具崩了"——那是最坏的一类不可诊断失败。

    **只吞 FileNotFoundError**：权限、编码等其它 IO 错误照旧抛出——吞掉它们
    等于把"读不到"伪装成"读过了"，那比崩掉更坏（崩掉至少看得见）。

    顺带的好处：一个文件只读一次（此前每个文件被重复读 2~5 遍）。
    """

    def __init__(self) -> None:
        self._text: Dict[str, Optional[str]] = {}
        self.vanished: Set[str] = set()

    def get(self, rel: str, full: str) -> Optional[str]:
        """取源文本；文件已消失时返回 None（并记进 vanished）。"""
        if rel in self._text:
            return self._text[rel]
        try:
            text = read_text(full)
        except FileNotFoundError:
            self.vanished.add(rel)
            text = None
        self._text[rel] = text
        return text


def vanished_hint(files: Sequence[str]) -> str:
    """已消失文件的汇总提示（**不判红**：并行改动中的瞬时状态，不是代码缺陷）。

    为什么只提示不判红：文件被删是**别的组员**正在干活，不是本仓的代码缺陷；
    判红会让并行期噪声淹没真违规。但也**不能一声不响**——"没查"必须与"通过"
    区分得开。
    """
    n = len(files)
    if not n:
        return ""
    names = sorted(files)
    shown = names[:5]
    more = " 等" if n > len(shown) else ""
    return ("lint: 跳过 %d 个已消失的文件（列举与读取之间被并行删除；"
            "按未读处理，不判红）：%s%s"
            % (n, "、".join(shown), more))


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


# ── 块种类分类（L013 判定"是不是在函数体里"的唯一入口）─────────────────────
#
# **为什么不用花括号深度**：深度 >= 1 只说明"在某对花括号里"，而 struct/class
# 的**成员声明**同样落在花括号里 ⇒ 深度口径把成员声明当成"局部裸声明"，是假
# 阳性（真实代价见盒式头说明 rev4：08 篇 L4 的 `XmGraph::adjacency` 为此把按值
# 内嵌改成指针）。
#
# **口径**：维护一个**块种类栈**，四种块：
#   file  —— 文件作用域（栈底）
#   ns    —— namespace / extern "C" 的体
#   type  —— struct/class/union/enum 的体（**成员声明**在此）
#   block —— 函数体、控制流块（if/for/while/try/lambda/…）
# 一行是不是"局部声明"，看**该行行首处最内层块的种类**：只有 `block` 才是。
#
# **行首语义与 rev3 保持一致**（深度口径也是取行首深度）：同一行里"开括号"
# 与"声明"并存时，以行首状态为准。改这一条会把命中集从"成员"之外再扩一批，
# 属于另一次判据变更，不在本次修订范围内。
#
# **变异测试替换点**：classify_block_head + block_scopes 是 L013"局部"判定的
# **唯一入口**；把它换回 rev3 的花括号深度口径 ⇒ L013-N*（成员不判红）必须
# 失败。判据只有一个入口 ⇒ 变异点唯一 ⇒ 变异结果可复现。

BLOCK_FILE = "file"      # 文件作用域
BLOCK_NS = "ns"          # namespace / extern "C"
BLOCK_TYPE = "type"      # struct/class/union/enum 的体（成员声明）
BLOCK_BLOCK = "block"    # 函数体、控制流块

# 类型关键字（struct/class/union/enum）。取**最后一个**出现者之后的部分做判定：
# `template <class T> struct X` 的最后一个类型关键字是 struct（⇒ type），
# 而 `template <class T> void f()` 的最后一个是 class（其后是 " T> void f()"，
# 不成形 ⇒ 不是 type ⇒ block）。
RE_TYPE_KEYWORD = re.compile(r"\b(?:struct|class|union|enum)\b")

# 类型定义的"尾部"：可选名字 + 可选 final + 可选基类子句。
# 基类子句的 ":" 之后**不得**紧跟 ":"（`(?!:)`）——否则 "class X::method()"
# 这类**成员函数定义**的尾部长成 ": :method()"，会被误判成类型定义（而它的
# 体是函数体，必须是 block）。
RE_TYPE_TAIL = re.compile(
    r"^(?:\s+[A-Za-z_]\w*)?(?:\s+final)?(?:\s*:(?!:)\s*[^{;]*)?$")

# namespace 的头部（`namespace xm`、`namespace xm::detail`、`namespace {`）。
RE_NAMESPACE_HEAD = re.compile(r"^namespace\b")

# extern 链接块的头部：`extern "C" {`。**只认"extern 后面没有别的东西"**：
# `extern "C" void f() {` 是**带 C 链接的函数定义**，它的体是函数体（block），
# 不是链接块（ns）——两者只差"extern 后面还有没有声明"。
RE_EXTERN_BLOCK = re.compile(r'^extern\s*(?:"[^"]*")?\s*$')

# `return {` / `return XmFoo{` —— 花括号是初始化列表，不是块。
RE_RETURN_HEAD = re.compile(r"^(?:co_)?return(?:\s+[A-Za-z_]\w*)?$")

# lambda 引入器结尾的头部：`[](int x)`、`[&x, y]`、`[](int x) mutable -> T`。
# 头部以它结尾 ⇒ 这个 `{` 是 **lambda 体**（函数体）。
# `(?<![\w\]])`：前面的 `[` 不得紧跟在标识符/方括号后（那是数组下标，不是捕获
# 列表）。lambda 体可能在**括号内**（`std::sort(v, [](int a, int b) {…})`），
# 所以这条判定必须排在"括号内一律是列表初始化"之前。
RE_LAMBDA_TAIL = re.compile(
    r"(?<![\w\]])\[[^\[\]]*\]\s*(\([^()]*\))?\s*(mutable\b)?\s*(->[^;{]*)?$")

# 头部以标识符结尾（声明式列表初始化的候选：`XmFoo f{…}`、`std::vector<int> v{…}`）。
RE_IDENT_TAIL = re.compile(r"[A-Za-z_]\w*$")

# 独占头部的关键字：它们的 `{` 是**语句块**，不是列表初始化。
BLOCK_HEAD_KEYWORDS = frozenset(
    ("else", "do", "try", "catch", "requires", "noexcept"))


def blank_directives(code: str) -> str:
    """把预处理器指令整条挖空（`#` 开头的那条**逻辑行**，含 `\\` 续行）。

    为什么：① 指令不是语句，混进"语句头部"会让 `namespace xm {` 的头部变成
    "#include … namespace xm" ⇒ 以 `^` 为锚的头部判据失效；② 宏定义体里的
    花括号**不是作用域**（宏在预处理阶段展开），把它计入块栈会污染嵌套关系。

    行号必须与原文一一对应 ⇒ 只把非换行字符换成空格。
    """
    out = list(code)
    i = 0
    n = len(code)
    line_start = True
    while i < n:
        ch = code[i]
        if ch == "\n":
            line_start = True
            i += 1
            continue
        if line_start and ch == "#":
            j = i
            while j < n:
                if code[j] == "\n":
                    k = j - 1
                    while k >= i and code[k] in " \t\r":
                        k -= 1
                    if k >= i and code[k] == "\\":
                        j += 1                    # 反斜杠续行 ⇒ 指令未结束
                        continue
                    break
                j += 1
            for k in range(i, j):
                if code[k] != "\n":
                    out[k] = " "
            i = j
            continue
        if ch not in " \t\r":
            line_start = False
        i += 1
    return "".join(out)


def classify_block_head(head: str, paren_depth: int = 0) -> Optional[str]:
    """头部文本 ⇒ 块种类；返回 None 表示"初始化列表"（不成块、不入栈）。

    head = "从上一个语句边界（`;` `{` `}`）到本个 `{` 之间的文本"（**含括号**：
    括号是"这是函数不是列表初始化"的关键证据，去掉它会把函数定义误判成
    声明式列表初始化）。

    判定顺序（顺序本身是判据的一部分，改顺序要重跑全树差分）：
      ① lambda 体 ⇒ block（`[](int x) {`）
      ② 类型定义 ⇒ type（**成员声明**所在：`struct XmFoo {`）
      ③ 头部以 `=` 或 `,` 结尾 ⇒ 初始化列表（不入栈）
      ④ `return <标识符>` ⇒ 初始化列表（不入栈）
      ⑤ `namespace` / `extern "C"` 链接块 ⇒ ns
      ⑥ 括号内的 `{` ⇒ 初始化列表（C++ 里括号内只有列表初始化）
      ⑦ 关键字独占的头（else / do / try / catch）⇒ block
      ⑧ 头部以标识符结尾且全无括号 ⇒ 声明式列表初始化（`XmFoo f{…}`）
      ⑨ 其余 ⇒ block（函数体 / 控制流块）
    """
    h = head.strip()
    if not h:
        return BLOCK_BLOCK
    if RE_LAMBDA_TAIL.search(h):
        return BLOCK_BLOCK                           # ① lambda 体
    last_kw = None
    for m in RE_TYPE_KEYWORD.finditer(h):
        last_kw = m
    if last_kw is not None and RE_TYPE_TAIL.match(h[last_kw.end():]):
        return BLOCK_TYPE                           # ② 类型定义
    if h.endswith("=") or h.endswith(","):
        return None                                # ③ `= {` / `, {`
    if RE_RETURN_HEAD.match(h):
        return None                                # ④ `return {` / `return XmFoo{`
    if RE_NAMESPACE_HEAD.match(h) or RE_EXTERN_BLOCK.match(h):
        return BLOCK_NS                            # ⑤ namespace / extern "C"
    if paren_depth > 0:
        return None                                # ⑥ 括号内 ⇒ 列表初始化
    if h in BLOCK_HEAD_KEYWORDS:
        return BLOCK_BLOCK                          # ⑦ else / do / try / catch
    if "(" not in h and RE_IDENT_TAIL.search(h):
        return None                                # ⑧ `XmFoo f{…}`
    return BLOCK_BLOCK                             # ⑨ 函数体 / 控制流块


def block_scopes(code: str) -> List[Tuple[str, bool]]:
    """每行的 (行首处最内层块的种类, 行首处是否处在初始化列表内部)。

    行号对齐：第 i 项对应 `code.split("\\n")[i-1]` 的**行首**状态，条目数与
    代码行数相等。

    **初始化列表的 `{`/`}` 成对消化且不入栈**：否则列表内容会被当成"块内的
    声明"，且深度被污染（`XmFoo f = { ... }` 的 `}` 会把外层的块弹掉）。

    **入栈/出栈严格配对**：每个入栈的 `{` 必有一个出栈的 `}`；文件作用域多出
    的 `}`（如条件编译残留）不出栈（栈底是 file，弹不动 ⇒ 无害）。
    """
    src = blank_directives(code)
    scopes: List[Tuple[str, bool]] = [(BLOCK_FILE, False)]
    stack: List[str] = [BLOCK_FILE]
    head: List[str] = []
    paren = 0                                   # 括号深度：括号内的 `;` 不是语句边界
    skip = 0                                    # >0：正在吞掉一个初始化列表
    i = 0
    n = len(src)
    while i < n:
        ch = src[i]
        if ch == "\n":
            scopes.append((stack[-1], skip > 0))
            i += 1
            continue
        if skip > 0:
            if ch == "{":
                skip += 1
            elif ch == "}":
                skip -= 1
            i += 1
            continue
        head.append(ch)
        if ch == "{":
            kind = classify_block_head("".join(head[:-1]), paren)
            if kind is None:                     # 初始化列表：不成块、不入栈
                skip = 1
            else:
                stack.append(kind)
            head = []
        elif ch == "}":
            if len(stack) > 1:
                stack.pop()
            head = []
        elif ch == ";" and paren == 0:
            head = []                            # 语句边界
        elif ch == "(":
            paren += 1
        elif ch == ")":
            paren = paren - 1 if paren > 0 else 0
        i += 1
    return scopes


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

# 关键字黑名单、通用声明名模式、全大写宏名模式：**rev3 起已上提到
# tools/gates/ghostapi.py**（CPP_RESERVED_NAMES / RE_IDENT_CALL / RE_MACRO_NAME）。
# 为什么上提：它们是"通用声明面"扫描的一部分，留在本文件里就等于给仓库留一份
# 可以被第三个消费者复制的副本——副本一多，口径迟早分叉。


# ── 公开函数声明抽取器（单一真值源：tools/gates/ghostapi.py）──────────────
#
# **rev2 之前本文件自带一套抽取器**，它要求"分号与标识符同行"，于是**参数表跨行**
# 的声明整条漏掉（L002/L006 对其静默放过）。rev2 起改用 ghostapi 的抽取器：它按
# `(` 与 `)` **配对**定位参数表，跨几行都不漏。
#
# **为什么不自己再写一份解析器**：plancheck 的镜像判据（rev2 起）已经改用
# ghostapi 的抽取器。两件门禁各写一套解析器，必然出现"这个门禁说 184、那个门禁
# 说 163"的静默分叉，而分叉的方向恰好是"少查的那件门禁全绿"。
#
# **rev3：通用声明面也上提了**。非 Xm* 的自由函数声明扫描（rev2 起住在本文件
# 里）等于给仓库埋下**第三套解析器**的种子：下一个消费者会再写一份，两份口径迟早
# 分叉，而分叉的方向恰好是"少查的那件门禁全绿"。现在两段都在
# ghostapi.scan_declarations 里（Xm* 与非 Xm* 共用同一个候选扫描器、同一批判据
# 基元），本文件只做调用。随之移走的还有 RE_IDENT_CALL / RE_MACRO_NAME /
# CPP_KEYWORDS（关键字黑名单 = ghostapi.NOT_A_TYPE ∪ ghostapi.CPP_RESERVED_NAMES，
# **并集**是判据强度所在，少收一个关键字就可能造出假红）。
#
# **变异测试替换点**：iter_declarations 是"公开声明抽取器"的**唯一入口**；把它换回
# rev2 之前的旧实现（`git show HEAD~1:tools/lint.py`）⇒ 跨行声明漏检的 5 条用例
# （L002-P2 / L006-P3 / DECL-P1 / CROSS-E2E-L002 / CROSS-E2E-L006）必须失败。
# 判据只有一个入口 ⇒ 变异点唯一 ⇒ 变异结果可复现。

def iter_declarations(code: str) -> List["ghostapi.Declaration"]:
    """全部自由函数声明（含**参数表跨行**的），带"名字行"与"语句首行"锚点。

    code 入参是已挖空注释与字符串的代码文本（lint.scan_source 的产物）。
    判定细则（返回类型成立、不是宏/调用/函数指针/模板）全部取自
    tools/gates/ghostapi.py 的判据基元——见上文"单一真值源"说明。
    """
    if ghostapi is None:
        return []
    return ghostapi.scan_declarations(code)


def iter_fn_declarations(code: str) -> List[Tuple[int, str]]:
    """产出 (行号, 函数名)：**全部**函数原型声明，含**参数表跨行**的。

    行号 = **函数名所在行**（既有口径，L002 的报告行用它）。
    L006 的 Doxygen 邻接锚点用 iter_declarations 的 anchor（**语句首行**，
    即返回类型所在行）——见 check_l006。
    """
    return [(d.line, d.name) for d in iter_declarations(code)]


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
    """L006（应当级）：公共头每个 Xm* 声明须紧邻 Doxygen 块且含 @brief。

    **邻接锚点是语句首行**（返回类型所在行），不是函数名所在行：返回类型单独
    占一行时，Doxygen 块紧邻的是**语句**而不是函数名。锚在函数名上会判"缺
    Doxygen"——那是假红（当前仓内 36 个公共头 0 处此写法，故是潜伏假红点）。

    **空行是否算断开保持既有行为**：find_doc_block_above 向上找注释块时会跳过
    空行，故"Doxygen 块 + 空行 + 声明"仍算紧邻——本条不改动那个语义。
    """
    if ghostapi is None:
        return [_v("L006", "ERROR", rel, 1,
                   "判据失效：取不到公开声明抽取器 tools/gates/ghostapi.py"
                   "（声明集合的单一真值源）——本规则未运行，未跑不等于通过")]
    code, _ = scan_source(text)
    lines = text.split("\n")
    out: List[Violation] = []
    for decl in iter_declarations(code):
        if not decl.name.startswith("Xm"):
            continue
        block = find_doc_block_above(lines, decl.anchor)
        if block is None:
            out.append(_v("L006", "WARN", rel, decl.anchor,
                          "`%s` 缺相邻 Doxygen 块（01 篇 §3.2.1）" % decl.name))
        elif "@brief" not in block:
            out.append(_v("L006", "WARN", rel, decl.anchor,
                          "`%s` 的相邻 Doxygen 块缺 @brief" % decl.name))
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


def collect_defined_symbols(root: str,
                            cache: Optional[SourceCache] = None) -> Set[str]:
    """仓内**代码**里出现过的 XM_* 标识符集合（含字符串字面量里的文本）。"""
    if cache is None:
        cache = SourceCache()
    defined: Set[str] = set()
    cpp, _ = collect_files(root)
    for rel, full in cpp:
        raw = cache.get(rel, full)
        if raw is None:
            continue                            # 文件已消失：跳过，不崩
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


def collect_versioned_types(root: str,
                            cache: Optional[SourceCache] = None) -> Set[str]:
    """带 structSize 字段的类型集合（版本化结构）。"""
    if cache is None:
        cache = SourceCache()
    types: Set[str] = set()
    cpp, _ = collect_files(root)
    for rel, full in cpp:
        raw = cache.get(rel, full)
        if raw is None:
            continue                            # 文件已消失：跳过，不崩
        code, _c = scan_source(raw)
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

    **"局部"按块种类判定（rev4）**：不是"花括号深度 >= 1"，而是"该行行首处
    最内层块是 `block`"（函数体 / 控制流块）。struct/class/union/enum 的**成员
    声明**处在 `type` 块里，不是局部声明，不归本规则管（rev3 口径把它们判红，
    是假阳性，见盒式头说明）。namespace 作用域的声明同样不是局部声明。
    """
    code, _ = scan_source(text)
    scopes = block_scopes(code)
    lines = code.split("\n")
    out: List[Violation] = []
    for name in sorted(types):
        pat = re.compile(r"\b%s\s+([A-Za-z_]\w*)\s*(?:\[[^\]]*\])?\s*(=|\{|;)" % re.escape(name))
        for i, line in enumerate(lines, 1):
            if i - 1 >= len(scopes):
                break
            kind, in_init = scopes[i - 1]
            if kind != BLOCK_BLOCK:
                continue                       # 不是函数体/控制流块 ⇒ 不是局部声明
            if in_init:
                continue                       # 初始化列表内部不是声明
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

def load_bless(path: str) -> Tuple[List[Tuple[int, str]], bool]:
    """读台账：只取非空且不以 '#' 开头的行（注释与空行不参与匹配）。

    返回 (数据行, 文件是否缺失)。文件在检查期间被并行删掉 ⇒ 缺失=True 且**不
    崩**：台账读不到意味着豁免无法应用，必须**说出来**（不能静默按"无豁免"处
    理——那等于把"没查"伪装成"通过"）。
    """
    rows: List[Tuple[int, str]] = []
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            for lineno, raw in enumerate(f, 1):
                text = raw.strip()
                if not text or text.startswith("#"):
                    continue
                rows.append((lineno, text))
    except FileNotFoundError:
        return [], True
    return rows, False


def bless_matches(viol_text: str, row_text: str) -> bool:
    """一条台账能否赦免某条违例——降级与自检共用的唯一判定实现。

    口径：按空白切 token，要求全部 token 出现在（归一化后的）违例串里，
    即**子串包含**语义。路径分隔符归一为正斜杠，否则 Windows 上豁免永不命中。
    """
    v = viol_text.replace("\\", "/")
    return all(tok in v for tok in row_text.replace("\\", "/").split())


def apply_bless(root: str, bless_path: str, violations: List[Violation],
                missing_at_start: bool = False
                ) -> Tuple[List[Violation], List[Violation]]:
    """应用豁免并做台账自检。返回 (降级后的违例, 台账自检问题)。

    顺序是纪律：**降级之后**才做自检。自检判红用的必须是**降级前**的真实违规集，
    否则被降级的违规会把台账自检自己也赦免掉（恒绿且看不出来）。

    missing_at_start：调用方开跑前就知道台账不存在（那种情况由调用方自己提示，
    此处不重复报）。此处只报**检查期间消失**的竞态。
    """
    rows, missing = load_bless(bless_path)
    downgraded: List[Violation] = []
    for v in violations:
        if any(bless_matches(v.text(), row) for _ln, row in rows):
            downgraded.append(v._replace(level="WARN"))
        else:
            downgraded.append(v)

    errors: List[Violation] = []
    if missing and not missing_at_start:
        # 台账在检查期间消失：豁免一条也没应用。必须报出来（WARN 级：并行改动
        # 的瞬时状态，不是代码缺陷），否则"豁免没生效"会被静默吞掉。
        errors.append(_v("BLESS", "WARN", "tools/lint-bless.txt", 1,
                         "豁免台账在检查期间消失（并行改动），本次未应用任何豁免"
                         "——不是通过"))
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

def collect_violations(root: str,
                       cache: Optional[SourceCache] = None
                       ) -> Tuple[List[Violation], Dict[str, int]]:
    """跑全部规则，返回 (违例列表, 各规则扫描面统计)。

    cache 缺省时自建一个；调用方若要拿到"已消失文件"的清单，把自己的 cache 传
    进来即可（main 就是这么做的——它要在报告里给一条汇总提示）。
    """
    cpp, py = collect_files(root)
    if cache is None:
        cache = SourceCache()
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
        raw = cache.get(_rel, full)
        if raw is None:
            continue                            # 文件已消失：跳过，不崩
        code, _c = scan_source(raw)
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
            raw = cache.get(rel, full)
            if raw is None:
                continue                        # 文件已消失：跳过，不崩
            out += check_l002(rel, raw)
            out += check_l006(rel, raw)
    for rel, full in src:
        raw = cache.get(rel, full)
        if raw is None:
            continue                            # 文件已消失：跳过，不崩
        out += check_l004(rel, raw)
        out += check_l005(rel, raw)
    for rel, full in all_src:
        raw = cache.get(rel, full)
        if raw is None:
            continue                            # 文件已消失：跳过，不崩
        out += check_l003(rel, raw)
        out += check_box_header(rel, raw)
        out += check_l008(rel, raw)
        out += check_l010(rel, raw)
        if rel.endswith(CPP_EXTS):
            out += check_l012(rel, raw)

    defined = collect_defined_symbols(root, cache)
    stats["L011_defined"] = len(defined)
    if defined:
        for rel, full in all_src:
            raw = cache.get(rel, full)
            if raw is None:
                continue                        # 文件已消失：跳过，不崩
            out += check_l011(rel, raw, defined)
    else:
        stats["L011_skipped"] = 1

    versioned = collect_versioned_types(root, cache)
    stats["L013_types"] = len(versioned)
    if versioned:
        for rel, full in cpp:
            raw = cache.get(rel, full)
            if raw is None:
                continue                        # 文件已消失：跳过，不崩
            out += check_l013(rel, raw, versioned)
    else:
        stats["L013_skipped"] = 1

    stats["cpp_files"] = len(cpp)
    stats["py_files"] = len(py)
    stats["vanished"] = len(cache.vanished)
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
        ("L006-N2", "L006", "返回类型单独占一行时 Doxygen 仍算相邻（锚点=语句首行）",
         "/**\n * @brief 计算。\n */\nXmStatus\nXmA_Cross(int32_t x);\n", 0),
        ("L006-N3", "L006", "Doxygen 与声明之间的空行不算断开（既有语义不变）",
         "/**\n * @brief 计算。\n */\n\nXmStatus XmA_Foo(double x);\n", 0),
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

    # 端到端：返回类型单独占一行的公共头 ⇒ 走真实的 collect_violations 路径，
    # L006 **不得**判红（这是潜伏假红点：Doxygen 块紧邻的是语句，不是函数名）。
    with tempfile.TemporaryDirectory(prefix="xmath_lint_rettype_") as tmp:
        inc_dir = os.path.join(tmp, "include", "XMath", "Core")
        os.makedirs(inc_dir)
        with open(os.path.join(inc_dir, "RetType.h"), "w",
                  encoding="utf-8", newline="\n") as f:
            f.write("XMath — 工业级数学库内核引擎\n"
                    "文件:   RetType.h\n职责:   跨行返回类型夹具\n依赖:   无\n"
                    "导出:   无\n不变量: 无\n线程:   单线程\n"
                    "变更:   2026-10-21  rev1  初版\n"
                    "/**\n * @brief 跨行返回类型的声明。\n */\n"
                    "XmStatus\n"
                    "XmA_RetType(int32_t x);\n")
        violations, _stats = collect_violations(tmp)
        got_l006 = [v for v in violations if v.rule == "L006"]
        total += 1
        if len(got_l006) != 0:
            failures += 1
            print("selftest FAILED CROSS-E2E-L006-N2：返回类型单独占一行时，"
                  "Doxygen 块紧邻的是语句 ⇒ L006 不得判红，实得 %d 条" % len(got_l006))

    # ── TOCTOU：文件在"列举后、读取前"被删 ⇒ 不得崩溃 ──
    # 为什么要专门造这个场景：门禁与并行组员同时跑在同一棵树上，组员删文件会让
    # "列目录 → 读文件"之间的窗口里文件消失 ⇒ 未捕获的 FileNotFoundError ⇒
    # **门禁崩掉**（退出码非 0、无任何报告）。上层看到的是"门禁红了"，却分不清
    # 是"判据失败"还是"工具崩了"——那是最坏的一类不可诊断失败。
    with tempfile.TemporaryDirectory(prefix="xmath_lint_vanish_") as tmp:
        inc = os.path.join(tmp, "include", "XMath", "Core")
        os.makedirs(inc)
        with open(os.path.join(inc, "Vanish.h"), "w",
                  encoding="utf-8", newline="\n") as f:
            f.write("XMath — 工业级数学库内核引擎\n文件: Vanish.h\n职责: 做事\n"
                    "依赖: 无\n导出: 无\n不变量: 无\n线程: 单线程\n"
                    "变更: 2026-10-21 rev1 初版\n")
        src = os.path.join(tmp, "src", "Core")
        os.makedirs(src)
        with open(os.path.join(src, "Vanish.cpp"), "w",
                  encoding="utf-8", newline="\n") as f:
            f.write("void f() {}\n")

        orig_read = read_text

        def vanishing_read(path: str) -> str:
            try:
                os.remove(path)      # 模拟并行组员在列举与读取之间删掉了文件
            except OSError:
                pass
            return orig_read(path)

        globals()["read_text"] = vanishing_read
        try:
            cache = SourceCache()
            total += 1
            crashed = False
            try:
                _viol, _stats = collect_violations(tmp, cache)
            except Exception as exc:          # 崩了就是失败（不是"没发现问题"）
                crashed = True
                failures += 1
                print("selftest FAILED TOCTOU-P1：文件在列举后消失时门禁不得崩溃，"
                      "实得异常 %r" % (exc,))
            total += 1
            if not crashed and len(cache.vanished) < 1:
                failures += 1
                print("selftest FAILED TOCTOU-P2：消失的文件必须被跳过并记账，"
                      "实得 vanished=%d 条" % len(cache.vanished))
            total += 1
            hint = vanished_hint(sorted(cache.vanished))
            if "跳过" not in hint:
                failures += 1
                print("selftest FAILED TOCTOU-P3：汇总提示必须说明跳过了几个文件，"
                      "实得 %r" % hint)
        finally:
            globals()["read_text"] = orig_read

    # 其它 IO 错误（权限、编码）**不得**一并吞掉：吞掉它们等于把"读不到"伪装成
    # "读过了"，那比崩掉更坏（崩掉至少看得见）。
    total += 1
    with tempfile.TemporaryDirectory(prefix="xmath_lint_denied_") as tmp:
        inc = os.path.join(tmp, "include", "XMath", "Core")
        os.makedirs(inc)
        with open(os.path.join(inc, "Denied.h"), "w",
                  encoding="utf-8", newline="\n") as f:
            f.write("XmStatus XmA_Denied(int32_t x);\n")
        orig_read = read_text

        def denied_read(path: str) -> str:
            raise PermissionError(13, "Permission denied", path)

        globals()["read_text"] = denied_read
        try:
            collect_violations(tmp)
        except PermissionError:
            pass
        else:
            failures += 1
            print("selftest FAILED TOCTOU-P4：非 FileNotFoundError 的 IO 错误"
                  "必须照旧抛出（不得一并吞掉）")
        finally:
            globals()["read_text"] = orig_read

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

    # ── L013 rev4：块种类分类（"成员声明"不得被当成"局部裸声明"）────────────
    # 口径：L013 判"局部"不再用花括号深度（>= 1），改用**块种类**——行首处
    # 最内层块是 block（函数体 / 控制流块）才算局部声明；最内层块是 type
    # （struct/class/union/enum 的体）是**成员声明**，不属于本规则。
    #
    # **这些负控在 rev3 口径下必失败**（成员声明的深度 >= 1 ⇒ 被判红）⇒ 本组
    # 自检真的咬住了 rev4 修掉的那个缺陷，不是空跑；正控则保证"改判据"没有
    # 顺带放过真正的局部裸声明。
    l013_types = {"XmVer"}
    l013_cases: List[Tuple[str, str, str, int]] = [
        ("L013-P2", "函数体内的裸声明",
         "void f() {\n    XmVer v;\n}\n", 1),
        ("L013-P3", "嵌套控制流块内的裸声明",
         "void f(int x) {\n    if (x > 0) {\n        XmVer v;\n    }\n}\n", 1),
        ("L013-P4", "namespace 内函数体中的裸声明",
         "namespace xm {\nvoid f() {\n    XmVer v;\n}\n}\n", 1),
        ("L013-P5", "lambda 体内的裸声明",
         "void f() {\n    auto g = [](int x) {\n        XmVer v;\n    };\n}\n", 1),
        ("L013-P6", "模板函数体内的裸声明",
         "template <class T>\nvoid f(T x) {\n    XmVer v;\n}\n", 1),
        ("L013-P7", "类内成员函数体中的裸声明",
         "class XmFoo {\npublic:\n    void f() {\n        XmVer v;\n    }\n};\n", 1),
        ("L013-P8", "extern \"C\" 函数的函数体（链接块 ≠ 函数体）",
         "extern \"C\" void f() {\n    XmVer v;\n}\n", 1),
        ("L013-P9", "带成员初始化列表的构造函数体",
         "XmFoo::XmFoo() : a_(0) {\n    XmVer v;\n}\n", 1),
        ("L013-N1", "struct 成员按值内嵌：不是局部声明",
         "struct XmFoo {\n    uint32_t structSize;\n    XmVer v;\n};\n", 0),
        ("L013-N2", "class 成员按值内嵌：不是局部声明",
         "class XmFoo {\npublic:\n    XmVer v;\n};\n", 0),
        ("L013-N3", "union 成员按值内嵌：不是局部声明",
         "union XmFoo {\n    uint32_t structSize;\n    XmVer v;\n};\n", 0),
        ("L013-N4", "struct 成员是指针：不是局部声明",
         "struct XmFoo {\n    uint32_t structSize;\n    XmVer* v;\n};\n", 0),
        ("L013-N5", "嵌套 struct 内的成员：不是局部声明",
         "struct XmOuter {\n    struct XmInner {\n        XmVer v;\n    };\n};\n", 0),
        ("L013-N6", "函数体内 struct 的成员：不是局部声明",
         "void f() {\n    struct XmLocal {\n        XmVer v;\n    };\n}\n", 0),
        ("L013-N7", "enum 体不是局部声明",
         "enum XmKind {\n    XmKindA = 0,\n    XmKindB = 1\n};\n", 0),
        ("L013-N8", "memset 归零的规范写法不判红",
         "void f() {\n    XmVer v;\n    memset(&v, 0, sizeof v);\n}\n", 0),
        ("L013-N9", "带初始化器的声明不判红",
         "void f() {\n    XmVer v = {};\n    XmVer w{};\n}\n", 0),
    ]
    for cid, desc, content, expect in l013_cases:
        total += 1
        got = len(check_l013("src/Case.cpp", content, l013_types))
        if got != expect:
            failures += 1
            print("selftest FAILED %s %s：期望命中 %d 条，实得 %d 条"
                  % (cid, desc, expect, got))

    # 分类器单元用例：直接断言"行首处最内层块的种类"。
    # 为什么要有这一层：L013 的**误判/漏判**都发生在"这个 `{` 是什么块"上，
    # 判据层（命中条数）看不见块种类本身——例如 enum 体里放一个版本化类型名，
    # L013 的模式根本匹配不上（枚举项不是声明），模式层测不出块种类判错了。
    l013_scope_cases: List[Tuple[str, str, str, int, str, bool]] = [
        ("L013-S1", "struct 体 ⇒ type",
         "struct XmFoo {\n    XmVer v;\n};\n", 2, BLOCK_TYPE, False),
        ("L013-S2", "class 体 ⇒ type",
         "class XmFoo {\n    XmVer v;\n};\n", 2, BLOCK_TYPE, False),
        ("L013-S3", "union 体 ⇒ type",
         "union XmFoo {\n    XmVer v;\n};\n", 2, BLOCK_TYPE, False),
        ("L013-S4", "enum 体 ⇒ type",
         "enum XmKind {\n    XmKindA = 0\n};\n", 2, BLOCK_TYPE, False),
        ("L013-S5", "namespace 体 ⇒ ns",
         "namespace xm {\nXmVer v;\n}\n", 2, BLOCK_NS, False),
        ("L013-S6", "extern \"C\" 链接块 ⇒ ns",
         "extern \"C\" {\nXmVer v;\n}\n", 2, BLOCK_NS, False),
        ("L013-S7", "函数体 ⇒ block",
         "void f() {\n    XmVer v;\n}\n", 2, BLOCK_BLOCK, False),
        ("L013-S8", "lambda 体 ⇒ block",
         "void f() {\n    auto g = []() {\n        XmVer v;\n    };\n}\n", 3,
         BLOCK_BLOCK, False),
        ("L013-S9", "成员函数体 ⇒ block",
         "class XmFoo {\npublic:\n    void f() {\n        XmVer v;\n    }\n};\n", 4,
         BLOCK_BLOCK, False),
        ("L013-S10", "初始化列表内部 ⇒ 标记在初始化列表里",
         "void f() {\n    XmVer v = {\n        1\n    };\n}\n", 3, BLOCK_BLOCK, True),
        ("L013-S11", "文件作用域 ⇒ file",
         "XmVer v;\nvoid f() {\n    XmVer w;\n}\n", 1, BLOCK_FILE, False),
    ]
    for cid, desc, content, lineno, kind, in_init in l013_scope_cases:
        total += 1
        scopes = block_scopes(scan_source(content)[0])
        if lineno - 1 >= len(scopes):
            failures += 1
            print("selftest FAILED %s %s：行号越界（共 %d 行）"
                  % (cid, desc, len(scopes)))
            continue
        got_kind, got_init = scopes[lineno - 1]
        if got_kind != kind or got_init != in_init:
            failures += 1
            print("selftest FAILED %s %s：期望 (%s, %s)，实得 (%s, %s)"
                  % (cid, desc, kind, in_init, got_kind, got_init))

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
    bless_missing = not os.path.isfile(bless)
    if bless_missing:
        print("WARN: 豁免台账不存在（%s），本次不应用任何豁免" % bless)

    cache = SourceCache()
    violations, stats = collect_violations(root, cache)
    if stats.get("cpp_files", 0) == 0 and stats.get("py_files", 0) == 0:
        print("lint SKIPPED: 扫描面为空（include/src/tests 无源文件，tools 无 .py）")
        print("            未跑不等于通过：本门禁当前什么都没检查")
        return 2

    # 已消失文件的汇总提示（**在违例之前打**：读者先知道"哪些文件没查"，
    # 再看违例，才不会把"没查"误读成"通过"）。
    hint = vanished_hint(sorted(cache.vanished))
    if hint:
        print(hint)

    downgraded, bless_errors = apply_bless(root, bless, violations,
                                          missing_at_start=bless_missing)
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
