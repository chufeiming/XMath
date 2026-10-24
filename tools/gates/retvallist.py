#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/retvallist.py
模块:   门禁 G4（结构检查）/ 公共承诺 ↔ 实现可达性
职责:   公共头 @retval 声明的码集 vs 实现里实际可能返回的码集，缺口判红
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **为什么要有这道门禁（台账 A-003）**：公共头的 @retval 是**公共承诺**（23 篇 §5
   冻结纪律），但"承诺的码在实现里真有那条失败路径"这一半，此前**全是人工核对的**。
   W20（L9 Autodiff）/ W23（L8 Stats）/ W21（L10 Geometry）三批都补登过 @retval
   XM_OOM，核对依据是人的记忆 ⇒ 没有机器判据 ⇒ 下次再补登时又回到人工核对，
   而人工核对不会留下任何可复核的痕迹。

   **本门禁只判一个方向**：**公共头声明了某个码，但实现里找不到任何返回该码的
   路径** ⇒ 判红（承诺无背书 = 假承诺）。反方向（实现返回了但头没声明）**本轮
   不做**：那会大量假红（实现的失败路径常常多于文档承诺），需要另一套"承诺面
   覆盖率"口径，不在本门禁范围内。

   **三值判定，不许把"判不出来"当成缺陷**：实现的失败码可能经由局部变量、辅助
   函数、函数指针、查表间接产生。凡静态判不出来的，本门禁一律记成
   **不可判定**（独立计数 + 独立清单），绝不按"没找到 ⇒ 判红"处理——那是假红，
   而假红会让人把判据关掉。

   **返回集推导的方向性**：推导只做**上近似**（可能返回的码集 ⊇ 真实码集）。
   上近似只会**少报**（把真缺口吞掉），不会**多报**（把没缺的报成缺）⇒ 判红项
   一定是真缺陷；漏报由"不可判定"清单与报告的"未覆盖范围"如实交代。

   **码集不写死**：状态码集合从公共头里**自动导出**（凡是定义体含
   XM_MAKE_STATUS / XM_STATUS_CAST 的 XM_* 宏），故新增一个错误码不需要改本门禁。

依赖:   Python 3.8+（仅标准库 argparse/os/re/sys/tempfile）+ 同仓 tools/lint.py
        （注释/字符串扫描基元）+ tools/gates/ghostapi.py（公开声明抽取器的单一真值源）
导出:   CLI：retvallist.py --root <源码根> [--selftest] [--json <路径>] [--max-list N]
不变量: 1) 退出码 0=通过 / 1=判红 / 2=跳过（扫描面为空）/ 3=其它（判据失效）；
        2) **默认即双向对账**（2026-10-25 受审计变更，28 篇 D-98）：正向判红"声明了但
       实现无返回路径"；反向判红"实现可达但公共头未登记"—— 23 篇 §3 要求**双向**对账；
       ★ **弱化开关 = `--rev1`**（只跑正向判据）；`--bidir` 保留为**兼容别名**；
       ★ 豁免机制（rev3）在双向判据下**生效**（理由必填 ⇒ 缺理由判红）；
        3) 不可判定项独立计数并列出，**绝不当成缺陷**；
        4) 判据失效（读不到 lint.py / ghostapi.py）⇒ 退出码 3，不静默放过；
        5) rev3：豁免表**仅双向判据生效**；豁免**必须带理由**（缺理由 ⇒ 判红）；
           **失效豁免报告但不判红**（清单腐烂可见）
线程:   单线程（离线工具）
变更:
   2026-10-23  rev1  初版（台账 A-003：公共承诺 vs 实现可达码集的缺口检测）
   2026-10-24  rev3  增补**可审计的豁免清单**（28 篇 D-88 裁定 R1）：反向判据
                 的可达集是**过近似**（含经由被调函数的传递可达）⇒ 一部分命中是
                 「静态可达但实际不可达」⇒ 这类**不得**写进公共头（那是扩大承
                 诺面）⇒ 改为在**门禁侧**登记豁免：每条豁免**必须带理由**，缺理
                 由 ⇒ 门禁判红（量具坏了就不能判物）；**失效的豁免**（对应命中
                 已消失）**报告但不判红**（清单腐烂可见）。**仅 --bidir 生效**
                 ⇒ **默认读数与 rev1/rev2 逐字一致**。
   2026-10-24  rev2  增补**反向判据**（实现可达但公共头未登记 ⇒ 判红）：
                 23 篇 §3 要求双向对账，rev1 单向 ⇒ 盲区；反向判据默认**关闭**
                 （--bidir 开启），存量缺口清零后再翻默认（受审计变更）
   2026-10-25  rev4  **反向判据翻为默认**（28 篇 D-98 受审计变更）：存量**已清零**
                 （实测 --bidir 口径 rc=0、反向红项 0；豁免表 96 条 / 0 错误）⇒ ⇒
                 默认即双向对账；新增**弱化开关 `--rev1`**（只跑正向判据）；
                 `--bidir` 保留为**兼容别名**（旧脚本不破）
==============================================================================*/
"""

import argparse
import json
import os
import re
import sys
import tempfile
from typing import Dict, FrozenSet, List, NamedTuple, Optional, Sequence, Set, Tuple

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
    from gates import ghostapi   # noqa: E402  (公开声明抽取器的单一真值源)
except ImportError as _exc:                      # pragma: no cover - 降级路径
    print("ERROR: 读不到 tools/gates/ghostapi.py（%s）——本门禁依赖它抽公开声明"
          % _exc)
    sys.exit(3)


# ── 退出码（与 tools/README.md §2 的统一语义一致）────────────────────────────
EXIT_PASS = 0
EXIT_FAIL = 1
EXIT_SKIP = 2
EXIT_USAGE = 3

# ── 扫描面（相对仓库根，正斜杠）────────────────────────────────────────────
PUBLIC_REL = "include/XMath"
SRC_REL = "src"
HDR_EXTS = (".h", ".hpp", ".hh")
SRC_EXTS = (".cpp", ".cc", ".cxx", ".h", ".hpp", ".hh")

# 状态码的类型名（公共头里状态码一律是这个类型）。
STATUS_TYPENAME = "XmStatus"

# 返回集推导的递归深度上限（超过即判"不可判定"，不当缺陷）。
MAX_DEPTH = 40

# 报表里"不可判定"清单的打印条数上限（完整清单可用 --json 取）。
DEFAULT_MAX_LIST = 60


# ── 正则 ───────────────────────────────────────────────────────────────────

# 宏定义（支持反斜杠续行）：`#define NAME[(args)] BODY`
RE_DEFINE = re.compile(r"^[ \t]*#[ \t]*define[ \t]+(?P<name>[A-Za-z_]\w*)")
# 状态码宏的定义体里出现的构造子（**不含宏自己**，否则 XM_MAKE_STATUS 会自匹配）。
STATUS_BUILDERS = ("XM_MAKE_STATUS", "XM_STATUS_CAST")
# `@retval <token>`：token 是返回值的**第一个词**。
RE_RETVAL = re.compile(r"@retval[ \t]+(\S+)")
# `@return` 行里指名的**成功码**（如「@return XmStatus 成功返回 XM_OK。」）。
# ★ 反向判据的基准集靠它建立：若 `@return` 未指名成功码 ⇒ 基准集不完整 ⇒ 保守跳过。
RE_RETURN = re.compile(r"@return[ \t]+[^\n]*?\b(XM_[A-Z0-9_]+)\b")
# 限定名调用/定义：foo / ns::foo / ns::inner::foo。
RE_QUALIFIED_CALL = re.compile(r"(?<![\w])([A-Za-z_]\w*(?:::[A-Za-z_]\w*)*)[ \t]*\(")
# 带显式模板实参的调用：ExpImpl<double>(...)、ns::Impl<T>(...)。
# 不认这一形态 ⇒ 模板函数一律"不可判定"（本仓大量模板实现走这条路）。
RE_TEMPLATE_CALL = re.compile(r"(?<![\w])([A-Za-z_]\w*(?:::[A-Za-z_]\w*)*)[ \t]*<")
# 模板类成员的**类外定义**：XmStatus AdBuf<T>::Assign(int32_t count) { ... }
# 不认这一形态 ⇒ 这类成员的返回值一律不可判定。
# 模板实参里**不许再出现 '>'**（否则会从 `template <class T>` 那一段开始匹配，
# 把 group(1) 吃成 "template"）。
RE_OUTLINE_TMPL = re.compile(r"(?<![\w])([A-Za-z_]\w*)[ \t]*<[^;()<>]*>[ \t]*::[ \t]*"
                             r"([A-Za-z_]\w*)[ \t]*\(")
# 命名空间开块。
RE_NAMESPACE = re.compile(r"\bnamespace[ \t]+([A-Za-z_]\w*)[ \t]*\{")
# 局部赋值 / 初始化：LHS 必须是**纯标识符**（可带类型前缀）。
# 为什么不用一条正则直接匹配"名字 = 表达式"：类型前缀与变量名都是标识符时，
# 正则会回溯到**最短**的切分（`XmStatus st = ...` 会把变量名切成 "t"）——
# 那会让局部变量的取值跟踪整条失效（推导出的返回码集偏小 ⇒ 假红）。
# 故拆成两步：先定位顶层赋值号，再单独判定 LHS 是不是纯标识符。
RE_LHS_PLAIN = re.compile(r"^[A-Za-z_]\w*$")
RE_LHS_TYPED = re.compile(r"^(?:[A-Za-z_]\w*(?:::[A-Za-z_]\w*)*[\s\*&]+)*"
                           r"([A-Za-z_]\w*)\s*$")
# 复合赋值（值不可静态求值）。
RE_COMPOUND_ASSIGN = re.compile(r"^([A-Za-z_]\w*)[ \t]*[+\-*/^&|]=")
# C 风格 / 模板风格强制转换到状态类型。
RE_CAST_TEMPLATE = re.compile(r"^(?:static_cast|reinterpret_cast|const_cast)"
                               r"[ \t]*<[ \t]*XmStatus[ \t]*>[ \t]*\((.*)\)$", re.S)
RE_CAST_CSTYLE = re.compile(r"^\([ \t]*XmStatus[ \t]*\)[ \t]*(.+)$", re.S)
# lambda 捕获子句后的说明符。
RE_LAMBDA_SPEC = re.compile(r"(?:mutable|constexpr|noexcept)\b")
# 局部变量被取地址（可能被间接改写 ⇒ 该变量的取值不可静态求值）。
RE_ADDR_OF = r"&(?!&)[ \t]*%s\b"


# ── 数据模型 ───────────────────────────────────────────────────────────────

class Defn(NamedTuple):
    """一个"返回 XmStatus"的函数定义。"""

    name: str                   # 简单名（限定名的最后一段）
    qual: str                   # 限定名（不含命名空间前缀时的简单名）
    file: str                   # 仓库相对路径
    body: str                   # 函数体文本（不含最外层花括号，注释/字符串已挖空）
    body_line: int              # 函数体开括号所在行号（1 基）


class RetvalDecl(NamedTuple):
    """公共头里的一条 @retval 声明（码名 ∈ 状态码集）。"""

    header: str                 # 仓库相对路径
    line: int                   # @retval 所在行号（1 基）
    name: str                   # 函数名
    code: str                   # 声明的码名


class RedItem(NamedTuple):
    """一条判红：公共头声明了某码，但实现里找不到返回该码的路径。"""

    decl: RetvalDecl
    reason: str                 # 判定依据（人可复核）


class RedBidir(NamedTuple):
    """一条反向判红：**实现可达**某码，但公共头**未登记**它。"""

    header: str                 # 仓库相对路径
    line: int                   # 行号（1 基，锚点 = 该函数的首条 @retval）
    name: str                   # 函数名
    code: str                   # **未登记**的那个码
    reason: str                 # 判定依据（人可复核）


class Exemption(NamedTuple):
    """一条**豁免**：反向判据的（头, 函数, 码）三元组被判为「静态可达但实际不可达」。

    **必须带理由** —— 无理由的豁免就是「把判据关掉」，量具坏了就不能判物。
    """

    header: str                 # 仓库相对路径（公共头）
    name: str                   # 函数名
    code: str                   # 被豁免的那个码
    reason: str                 # **必填**：为什么它实际不可达（人可复核）


class ExemptedHit(NamedTuple):
    """一条**已豁免**的反向命中（豁免生效 ⇒ 不判红，但**必须可见**）。"""

    header: str
    line: int
    name: str
    code: str
    reason: str                 # 豁免理由（来自豁免表）


class Undecidable(NamedTuple):
    """一条"不可判定"：静态判不出该码是否可达。**不判红**。"""

    decl: RetvalDecl
    reason: str


class Report(NamedTuple):
    """一次判据运行的全部读数。"""

    headers_total: int
    headers_with_retval: int
    exports_total: int
    status_codes: Tuple[str, ...]
    checks_total: int
    decidable: int
    undecidable: int
    reds: List[RedItem]
    undecidables: List[Undecidable]
    src_files: int
    defs_total: int
    reds_bidir: Tuple["RedBidir", ...] = ()
    # ── rev3：豁免机制（**仅在 bidir=True 时有值**；默认读数逐字不变）──────
    bidir: bool = False
    exempted: Tuple["ExemptedHit", ...] = ()
    stale_exemptions: Tuple["Exemption", ...] = ()
    exemption_errors: Tuple[str, ...] = ()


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


def list_files(root: str, rel_base: str, exts: Sequence[str]) -> List[Tuple[str, str]]:
    """列出 [(仓库相对路径, 绝对路径)]，按相对路径排序。"""
    out: List[Tuple[str, str]] = []
    base = os.path.join(root, rel_base.replace("/", os.sep))
    if not os.path.isdir(base):
        return out
    for dirpath, dirs, files in os.walk(base):
        dirs.sort()
        for name in sorted(files):
            if not name.endswith(tuple(exts)):
                continue
            full = os.path.join(dirpath, name)
            out.append((rel_of(root, full), full))
    return sorted(out)


# ── ① 状态码集合（自动导出，不写死清单）────────────────────────────────────

def discover_status_codes(root: str) -> Tuple[FrozenSet[str], Dict[str, str]]:
    """从公共头里导出状态码集合。

    口径：**定义体里出现 XM_MAKE_STATUS( 或 XM_STATUS_CAST( 的 XM_* 宏**即为
    状态码（枚举成员、位掩码、能力标志都不满足这个判据）。两个构造子宏本身
    被排除（它们是造码的工具，不是码）。

    返回 (码集, 码 -> 定义所在位置)。
    """
    found: Dict[str, str] = {}
    for rel, full in list_files(root, PUBLIC_REL, HDR_EXTS):
        raw = read_text(full)
        code, _comments = lint.scan_source(raw)
        for lineno, line in enumerate(code.split("\n"), 1):
            m = RE_DEFINE.match(line)
            if not m:
                continue
            name = m.group("name")
            if name in STATUS_BUILDERS:
                continue
            # 定义体（含反斜杠续行）里必须出现码构造子。
            body_parts = [line]
            j = lineno
            while j - 1 < len(code.split("\n")) and code.split("\n")[j - 1].rstrip().endswith("\\"):
                j += 1
                if j - 1 < len(code.split("\n")):
                    body_parts.append(code.split("\n")[j - 1])
            body = "\n".join(body_parts)
            if any(("XM_MAKE_STATUS(" in body) or ("XM_STATUS_CAST(" in body)
                   for _ in [0]):
                found[name] = "%s:%d" % (rel, lineno)
    return frozenset(found.keys()), found


# ── ② 公共头的 @retval 抽取 ───────────────────────────────────────────────

def _block_start_line(raw_lines: Sequence[str], anchor: int,
                      block: str) -> Optional[int]:
    """找回 Doxygen 块的起始行号（1 基）；找不到返回 None。

    口径：lint.find_doc_block_above 决定"是哪一块"，本函数只补上"这块从第几行
    开始"——按块文本逐行精确比对，不靠猜测。
    """
    blines = block.split("\n")
    n = len(blines)
    if n == 0:
        return None
    limit = max(0, anchor - 1)          # 块必须整体在声明行之前
    for j in range(min(limit, len(raw_lines)) - n, -1, -1):
        if j < 0:
            break
        if "\n".join(raw_lines[j:j + n]) == block:
            return j + 1
    return None


def _return_type_of(code: str, name: str, decl_line: int) -> str:
    """取声明的返回类型**最后一个词**（如 XmStatus）；取不到返回空串。"""
    pattern = re.compile(r"(?<![\w:.>~])%s[ \t]*\(" % re.escape(name))
    for m in pattern.finditer(code):
        if code.count("\n", 0, m.start()) + 1 != decl_line:
            continue
        text = ghostapi.type_text_before(code, m.start())
        toks = re.findall(r"[A-Za-z_]\w*", text)
        return toks[-1] if toks else ""
    return ""


def extract_retval_decls(root: str, codes: FrozenSet[str]
                         ) -> Tuple[List[RetvalDecl], int, int, int, Dict[str, str]]:
    """扫公共头，抽出"导出面 + 返回状态码 + 声明了状态码 @retval"的三元组。

    返回 (声明清单, 公共头总数, 含 @retval 的公共头数, 导出函数总数, 成功码表)。
    **成功码表**：函数名 → 该函数 `@return` 行里指名的成功码（没指名则空串）。
    ⇒ 反向判据以它为基准：若 `@return` 没指名成功码，则「该函数承诺了哪些码」这个
      基准集**不完整** ⇒ **保守跳过**（不判红），避免假阳性。

    **导出面口径**：用 ghostapi 的抽取器（extern "C" 块内的公开自由函数），
    单一真值源，不另写一套声明识别。Doxygen 邻接用 lint.find_doc_block_above
    （锚点 = 语句首行 = 返回类型所在行）。
    """
    decls: List[RetvalDecl] = []
    success_codes: Dict[str, str] = {}
    n_headers = 0
    n_headers_retval = 0
    n_exports = 0
    for rel, full in list_files(root, PUBLIC_REL, HDR_EXTS):
        n_headers += 1
        raw = read_text(full)
        cm = ghostapi.mask_comments(raw)
        code = ghostapi.mask_strings(cm)
        spans = ghostapi.extern_c_spans(cm)
        exports, _outside, _inline = ghostapi.scan_header(code, spans)
        if not exports:
            continue
        n_exports += len(exports)
        anchors: Dict[str, int] = {}
        for d in ghostapi.scan_declarations(code):
            anchors.setdefault(d.name, d.anchor)
        raw_lines = raw.split("\n")
        hit_here = 0
        for (name, _args, decl_line) in exports:
            rtype = _return_type_of(code, name, decl_line)
            if rtype != STATUS_TYPENAME:
                continue                       # 只管返回状态码的导出函数
            anchor = anchors.get(name, decl_line)
            block = lint.find_doc_block_above(raw_lines, anchor)
            if not block:
                continue
            start = _block_start_line(raw_lines, anchor, block)
            if start is None:
                continue
            for m in RE_RETVAL.finditer(block):
                token = m.group(1)
                if token not in codes:
                    continue                   # 非状态码的 @retval（枚举成员/文字）不管
                lineno = start + block[:m.start()].count("\n")
                decls.append(RetvalDecl(rel, lineno, name, token))
                hit_here += 1
            m_ret = RE_RETURN.search(block)
            if m_ret is not None and m_ret.group(1) in codes:
                success_codes[name] = m_ret.group(1)
            else:
                success_codes[name] = ""       # 未指名成功码 ⇒ 基准集不完整
        if hit_here:
            n_headers_retval += 1
    return decls, n_headers, n_headers_retval, n_exports, success_codes


# ── ③ 实现侧定义索引 ──────────────────────────────────────────────────────

def _namespace_spans(code: str) -> List[Tuple[int, int, str]]:
    """命名空间块区间 [(起, 止, 名)]（按花括号配对）。"""
    spans: List[Tuple[int, int, str]] = []
    for m in RE_NAMESPACE.finditer(code):
        close = _match_brace(code, m.end() - 1)
        if close is None:
            continue
        spans.append((m.start(), close, m.group(1)))
    return spans


def _qual_of(spans: Sequence[Tuple[int, int, str]], pos: int) -> str:
    """给定位置处最内层命名空间的限定名（不含则空串）。

    **嵌套顺序**：命名空间是 `namespace xm { namespace ad { ... } }` ⇒ 限定名必须是
    `xm::ad`（外层在前）。故按跨度**从大到小**排序（外层跨度更大）。
    """
    hit = [s for s in spans if s[0] < pos < s[1]]
    if not hit:
        return ""
    hit.sort(key=lambda s: s[1] - s[0], reverse=True)
    return "::".join(s[2] for s in hit)


def index_definitions(root: str) -> Tuple[Dict[str, List[Defn]], int, int]:
    """索引实现侧"返回 XmStatus"的函数定义。

    返回 (简单名 -> 定义列表, 扫过的源文件数, 定义总数)。

    **口径**：返回类型文本的最后一个词 == XmStatus，且参数表之后紧跟函数体
    （ghostapi.body_follows 同一判据）。名字取简单名，调用侧按"同文件优先"
    消歧。
    """
    index: Dict[str, List[Defn]] = {}
    n_files = 0
    n_defs = 0
    for base, exts in ((SRC_REL, SRC_EXTS), (PUBLIC_REL, HDR_EXTS)):
        for rel, full in list_files(root, base, exts):
            n_files += 1
            raw = read_text(full)
            code = ghostapi.mask_strings(ghostapi.mask_comments(raw))
            spans = _namespace_spans(code)
            for m in RE_QUALIFIED_CALL.finditer(code):
                qual = m.group(1)
                name = qual.split("::")[-1]
                if name in ghostapi.CPP_RESERVED_NAMES:
                    continue
                open_idx = m.end() - 1
                close = ghostapi.match_paren(code, open_idx)
                if close is None:
                    continue
                rtype = ghostapi.type_text_before(code, m.start())
                toks = re.findall(r"[A-Za-z_]\w*", rtype)
                if not toks or toks[-1] != STATUS_TYPENAME:
                    continue
                if not ghostapi.body_follows(code, close):
                    continue                       # 不是定义（是调用）
                brace = code.find("{", close)
                if brace < 0:
                    continue
                body_end = _match_brace(code, brace)
                if body_end is None:
                    continue
                ns = _qual_of(spans, m.start())
                full_name = ("%s::%s" % (ns, name)) if ns else name
                body_line = code.count("\n", 0, brace) + 1
                d = Defn(name=name, qual=full_name, file=rel,
                         body=code[brace + 1:body_end], body_line=body_line)
                index.setdefault(name, []).append(d)
                n_defs += 1
            # 模板类成员的类外定义（XmStatus AdBuf<T>::Assign(...)）
            for m in RE_OUTLINE_TMPL.finditer(code):
                name = m.group(2)
                if name in ghostapi.CPP_RESERVED_NAMES:
                    continue
                open_idx = m.end() - 1
                close = ghostapi.match_paren(code, open_idx)
                if close is None:
                    continue
                rtype = ghostapi.type_text_before(code, m.start(1))
                toks = re.findall(r"[A-Za-z_]\w*", rtype)
                if not toks or toks[-1] != STATUS_TYPENAME:
                    continue
                if not ghostapi.body_follows(code, close):
                    continue
                brace = code.find("{", close)
                if brace < 0:
                    continue
                body_end = _match_brace(code, brace)
                if body_end is None:
                    continue
                ns = _qual_of(spans, m.start(1))
                full_name = ("%s::%s::%s" % (ns, m.group(1), name)) if ns else \
                            ("%s::%s" % (m.group(1), name))
                body_line = code.count("\n", 0, brace) + 1
                d = Defn(name=name, qual=full_name, file=rel,
                         body=code[brace + 1:body_end], body_line=body_line)
                index.setdefault(name, []).append(d)
                n_defs += 1
    return index, n_files, n_defs


# ── ④ 返回集推导（三值：确定集合 / 不可判定）───────────────────────────────

def _skip_ws(code: str, i: int, end: int) -> int:
    while i < end and code[i] in " \t\r\n":
        i += 1
    return i


def _word_at(code: str, i: int, end: int) -> str:
    m = re.match(r"[A-Za-z_]\w*", code[i:end])
    return m.group(0) if m else ""


def _match_paren(code: str, open_idx: int) -> Optional[int]:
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


def _match_brace(code: str, open_idx: int) -> Optional[int]:
    depth = 0
    for i in range(open_idx, len(code)):
        c = code[i]
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                return i
    return None


def _match_square(code: str, open_idx: int) -> Optional[int]:
    depth = 0
    for i in range(open_idx, len(code)):
        c = code[i]
        if c == "[":
            depth += 1
        elif c == "]":
            depth -= 1
            if depth == 0:
                return i
    return None


def _skip_lambda(code: str, i: int, end: int) -> Optional[int]:
    """跳过 lambda 表达式（含函数体），返回其后下标；不是 lambda 返回 None。

    判据形状：`[捕获](形参) [说明符] {体}`。缺 `{` 一律不判为 lambda——
    这样 `v[0](x)` 这类下标调用不会被误吞。
    """
    close_sq = _match_square(code, i)
    if close_sq is None or close_sq >= end:
        return None
    k = _skip_ws(code, close_sq + 1, end)
    if k >= end or code[k] != "(":
        return None
    p = _match_paren(code, k)
    if p is None:
        return None
    k = _skip_ws(code, p + 1, end)
    while True:
        m = RE_LAMBDA_SPEC.match(code, k)
        if not m:
            break
        k = _skip_ws(code, m.end(), end)
        if k < end and code[k] == "(":
            q = _match_paren(code, k)
            if q is None:
                return None
            k = _skip_ws(code, q + 1, end)
    if code.startswith("->", k):
        b = code.find("{", k, end)
        if b < 0:
            return None
        k = b
    if k >= end or code[k] != "{":
        return None
    body_end = _match_brace(code, k)
    if body_end is None:
        return None
    return body_end + 1


def _find_semi(code: str, i: int, end: int) -> int:
    """找语句终止分号（括号深度 0）；遇到落单的 `}` 也停（当作语句尾）。"""
    depth = 0
    while i < end:
        c = code[i]
        if c == "[":
            j = _skip_lambda(code, i, end)
            if j is not None:
                i = j
                continue
            i += 1
            continue
        if c == "(":
            depth += 1
        elif c == ")":
            depth -= 1
        elif c == ";" and depth == 0:
            return i
        elif c == "}" and depth == 0:
            return i
        i += 1
    return end


def _skip_directive(code: str, i: int, end: int) -> int:
    """跳过一条预处理指令（含反斜杠续行）。"""
    while True:
        nl = code.find("\n", i, end)
        if nl < 0:
            return end
        if code[i:nl].rstrip().endswith("\\"):
            i = nl + 1
            continue
        return nl + 1


def _split_ternary(expr: str) -> Optional[Tuple[str, str]]:
    """把 `cond ? a : b` 拆成 (a, b)；不是三元式返回 None。"""
    depth = 0
    q = -1
    for idx, c in enumerate(expr):
        if c in "([":
            depth += 1
        elif c in ")]":
            depth -= 1
        elif c == "?" and depth == 0:
            q = idx
            break
    if q < 0:
        return None
    depth = 0
    for idx in range(q + 1, len(expr)):
        c = expr[idx]
        if c in "([":
            depth += 1
        elif c in ")]":
            depth -= 1
        elif c == ":" and depth == 0:
            return expr[q + 1:idx], expr[idx + 1:]
    return None


class ReturnAnalyzer:
    """推导"某函数可能返回哪些状态码"。

    **三值语义**：返回 (frozenset, unknown_flag)。
      · unknown_flag 为假 ⇒ 该集合就是**完整**的返回码集（每个 return 都解出来了）；
      · unknown_flag 为真 ⇒ 集合只是**下界**（还有解不出来的 return），
        此时"声明的码不在集合里"只能记成**不可判定**，不得判红。

    **只做上近似**：局部变量的取值取所有赋值的并集 ⇒ 可能返回的码集 ⊇ 真实码集
    ⇒ 只会少报，不会多报。
    """

    def __init__(self, index: Dict[str, List[Defn]], codes: FrozenSet[str]) -> None:
        self.index = index
        self.codes = codes
        self.memo: Dict[Tuple[str, int], Optional[frozenset]] = {}
        self.busy: Set[Tuple[str, int]] = set()
        self.depth = 0
        # 每个定义"解不出来的返回表达式"（供不可判定清单给出可复核的原因）。
        self.unknown_exprs: Dict[Tuple[str, int], Set[str]] = {}
        # 局部变量取值为未知时的原因：(定义, 变量名) -> 原因集合。
        self.var_unknown: Dict[Tuple[str, int, str], Set[str]] = {}

    # ── 对外接口 ──────────────────────────────────────────────────────────

    def resolve_name(self, name: str, caller_file: str) -> Tuple[Optional[frozenset], str]:
        """求一个**导出函数名**的返回码集。返回 (码集 or None, 说明)。"""
        cands = self.index.get(name, [])
        if not cands:
            return None, "src/ 与 include/ 里都找不到返回 %s 的定义" % STATUS_TYPENAME
        same = [c for c in cands if c.file == caller_file]
        pool = same if same else cands
        sets: List[frozenset] = []
        for c in pool:
            s = self.resolve_defn(c)
            if s is None:
                exprs = sorted(self.unknown_exprs.get((c.file, id(c)), set()))
                detail = ""
                if exprs:
                    detail = "；解不出来的返回表达式：%s" % "、".join(
                        ("`%s`" % e) for e in exprs[:3])
                return None, ("定义 %s（%s:%d）的返回路径无法静态判定%s"
                              % (c.qual, c.file, c.body_line, detail))
            sets.append(s)
        if not sets:
            return None, "定义集合为空"
        return frozenset().union(*sets), "定义 %s" % "、".join(c.qual for c in pool)

    def resolve_defn(self, d: Defn) -> Optional[frozenset]:
        """求一个定义的可能返回码集；解不出来返回 None。"""
        key = (d.file, id(d))
        if key in self.memo:
            return self.memo[key]
        if key in self.busy or self.depth >= MAX_DEPTH:
            return None                        # 递归调用 / 深度超限 ⇒ 不可判定
        self.busy.add(key)
        self.depth += 1
        try:
            holder = {"codes": set(), "unknown": False, "unknown_exprs": set()}
            env: Dict[str, Optional[frozenset]] = {}
            self._walk(d.body, 0, len(d.body), env, d, holder)
            res = None if holder["unknown"] else frozenset(holder["codes"])
            self.unknown_exprs[key] = set(holder["unknown_exprs"])   # type: ignore[arg-type]
        finally:
            self.depth -= 1
            self.busy.discard(key)
        self.memo[key] = res
        return res

    # ── 表达式求值 ────────────────────────────────────────────────────────

    def _resolve_expr(self, expr: str, env: Dict[str, Optional[frozenset]],
                      caller: Defn, holder: Dict[str, object]) -> Optional[frozenset]:
        """把一个返回表达式解成码集；解不出来返回 None（不可判定）。"""
        e = expr.strip()
        while e.endswith(";"):
            e = e[:-1].strip()
        if not e:
            return None
        # 外层括号
        while len(e) >= 2 and e.startswith("(") and e.endswith(")"):
            inner = e[1:-1].strip()
            if _match_paren(e, 0) != len(e) - 1:
                break
            e = inner
        # 强制转换 / 码构造包装
        m = RE_CAST_TEMPLATE.match(e)
        if m:
            return self._resolve_expr(m.group(1), env, caller, holder)
        m = RE_CAST_CSTYLE.match(e)
        if m:
            return self._resolve_expr(m.group(1), env, caller, holder)
        if e.startswith("XM_STATUS_CAST(") and e.endswith(")"):
            return self._resolve_expr(e[len("XM_STATUS_CAST("):-1], env, caller, holder)
        # 三元式
        tri = _split_ternary(e)
        if tri is not None:
            s1 = self._resolve_expr(tri[0], env, caller, holder)
            s2 = self._resolve_expr(tri[1], env, caller, holder)
            if s1 is None or s2 is None:
                return None
            return frozenset(s1) | frozenset(s2)
        # 单标识符
        if re.fullmatch(r"[A-Za-z_]\w*", e):
            if e in self.codes:
                return frozenset((e,))
            if e in env:
                return env[e]
            return None
        # 字面量 0 = XM_OK（22 篇/Core/Status.h 不变量：0 == XM_OK）
        if e == "0":
            return frozenset(("XM_OK",))
        # 调用（带显式模板实参的也算：ExpImpl<double>(...)）
        m = RE_QUALIFIED_CALL.match(e)
        if m is None:
            m = RE_TEMPLATE_CALL.match(e)
        if m:
            qual = m.group(1)
            name = qual.split("::")[-1]
            if name in self.codes:
                holder["unknown_exprs"].add("造码宏调用 `%s`" % e[:80])  # type: ignore[union-attr]
                return None                # 造码宏（XM_MAKE_STATUS 等）不可静态求值
            return self._resolve_callee(name, caller, holder, e)
        holder["unknown_exprs"].add("`%s`" % e[:80])                # type: ignore[union-attr]
        return None

    def _resolve_callee(self, name: str, caller: Defn, holder: Dict[str, object],
                        calltext: str) -> Optional[frozenset]:
        cands = self.index.get(name, [])
        if not cands:
            holder["unknown_exprs"].add(                          # type: ignore[union-attr]
                "无定义的被调函数 `%s`" % calltext[:80])
            return None
        same = [c for c in cands if c.file == caller.file]
        pool = same if same else cands
        sets: List[frozenset] = []
        for c in pool:
            s = self.resolve_defn(c)
            if s is None:
                # 把**最深一层**解不出来的表达式带上来（根因，不是外层的 `return st;`）。
                deeper = self.unknown_exprs.get((c.file, id(c)), set())
                if deeper:
                    holder["unknown_exprs"].update(deeper)        # type: ignore[union-attr]
                else:
                    holder["unknown_exprs"].add(                  # type: ignore[union-attr]
                        "被调函数 `%s` 的返回路径不可静态判定" % calltext[:80])
                return None
            sets.append(s)
        if not sets:
            return None
        return frozenset().union(*sets)

    # ── 语句遍历 ──────────────────────────────────────────────────────────

    def _walk(self, code: str, i: int, end: int,
              env: Dict[str, Optional[frozenset]], caller: Defn,
              holder: Dict[str, object]) -> Dict[str, Optional[frozenset]]:
        while True:
            i = _skip_ws(code, i, end)
            if i >= end:
                return env
            env, i = self._parse_stmt(code, i, end, env, caller, holder)

    def _parse_stmt(self, code: str, i: int, end: int,
                    env: Dict[str, Optional[frozenset]], caller: Defn,
                    holder: Dict[str, object]) -> Tuple[Dict[str, Optional[frozenset]], int]:
        i = _skip_ws(code, i, end)
        if i >= end:
            return env, i
        c = code[i]
        if c == "#":
            return env, _skip_directive(code, i, end)
        if c == ";":
            return env, i + 1
        if c == "{":
            close = _match_brace(code, i)
            if close is None or close > end:
                return env, end
            env = self._walk(code, i + 1, close, env, caller, holder)
            return env, close + 1
        kw = _word_at(code, i, end)
        if kw == "return":
            j = _skip_ws(code, i + len(kw), end)
            semi = _find_semi(code, j, end)
            expr = code[j:semi]
            got = self._resolve_expr(expr, env, caller, holder)
            if got is None:
                holder["unknown"] = True          # type: ignore[index]
                var = expr.strip()
                stashed = self.var_unknown.get((caller.file, id(caller), var))
                if stashed:
                    # 报**根因**（变量取值为未知的真正来源），不是外层的 `return st;`
                    holder["unknown_exprs"].update(stashed)   # type: ignore[union-attr]
                else:
                    holder["unknown_exprs"].add(var[:120])   # type: ignore[union-attr]
            else:
                holder["codes"].update(got)      # type: ignore[union-attr]
            return env, semi + 1
        if kw in ("if", "for", "while", "switch"):
            p = code.find("(", i + len(kw))
            if p < 0 or p >= end:
                return env, end
            close = _match_paren(code, p)
            if close is None:
                return env, end
            env_a, i2 = self._parse_stmt(code, close + 1, end, dict(env),
                                         caller, holder)
            j = _skip_ws(code, i2, end)
            if kw == "if" and code.startswith("else", j):
                env_b, i3 = self._parse_stmt(code, j + 4, end, dict(env),
                                             caller, holder)
                return _merge_env(env_a, env_b), i3
            return _merge_env(env, env_a), i2
        if kw == "do":
            env_a, i2 = self._parse_stmt(code, i + 2, end, dict(env),
                                         caller, holder)
            return _merge_env(env, env_a), i2
        if kw in ("case", "default"):
            colon = _find_top_colon(code, i, end)
            if colon < 0:
                return env, end
            return env, colon + 1
        if kw in ("break", "continue", "goto"):
            semi = _find_semi(code, i, end)
            return env, semi + 1
        semi = _find_semi(code, i, end)
        self._apply_stmt(code[i:semi], env, caller, holder)
        return env, semi + 1

    @staticmethod
    def _lambdas_in(text: str) -> List[Tuple[str, str]]:
        """找出语句里的 lambda 表达式：[(捕获子句文本, 函数体文本)]。

        **为什么要单独找 lambda**：lambda 按**引用**捕获外层变量时，会在函数体里
        改写外层的局部变量（如 `probe = cst;`）。不跟随这一步，推导出的返回码集
        就会**偏小** ⇒ 把"实现里确有该失败路径"判成没有 ⇒ 假红。
        """
        out: List[Tuple[str, str]] = []
        i = 0
        n = len(text)
        while i < n:
            if text[i] != "[":
                i += 1
                continue
            cap_end = _match_square(text, i)
            if cap_end is None:
                i += 1
                continue
            cap = text[i + 1:cap_end]
            j = _skip_ws(text, cap_end + 1, n)
            if j >= n or text[j] != "(":
                i = cap_end + 1
                continue
            p = _match_paren(text, j)
            if p is None:
                i = cap_end + 1
                continue
            k = _skip_ws(text, p + 1, n)
            while True:
                m = RE_LAMBDA_SPEC.match(text, k)
                if not m:
                    break
                k = _skip_ws(text, m.end(), n)
                if k < n and text[k] == "(":
                    q = _match_paren(text, k)
                    if q is None:
                        break
                    k = _skip_ws(text, q + 1, n)
            if text.startswith("->", k):
                b = text.find("{", k, n)
                if b < 0:
                    i = cap_end + 1
                    continue
                k = b
            if k >= n or text[k] != "{":
                i = cap_end + 1
                continue
            body_end = _match_brace(text, k)
            if body_end is None:
                i = cap_end + 1
                continue
            out.append((cap, text[k + 1:body_end]))
            i = body_end + 1
        return out

    def _apply_stmt(self, stmt: str, env: Dict[str, Optional[frozenset]],
                    caller: Defn, holder: Dict[str, object]) -> None:
        """一条普通语句对局部变量取值环境与返回码集的影响。"""
        s = stmt.strip()
        if not s:
            return
        # ⓪ lambda 按引用捕获 ⇒ 被提到的外层局部变量取值不可静态求值。
        for cap, body in self._lambdas_in(s):
            if "&" not in cap:
                continue                     # 按值捕获 ⇒ 不改写外层变量
            for var in list(env):
                if re.search(r"\b%s\b" % re.escape(var), body):
                    env[var] = None
        # ① 返回路径宏（本仓自有的三个，见 Diag.h）：
        #    XM_CHECK(cond, code) / XM_CHECK_DBG(cond, code) ⇒ 可能 `return (code)`；
        #    XM_PROPAGATE(st) ⇒ 可能 `return st`（把内层表达式的码原样带出来）。
        #    **不跟随这三个宏就会把"实现里确有该失败路径"判成没有 ⇒ 假红。**
        mname = _macro_name(s)
        if mname in ("XM_CHECK", "XM_CHECK_DBG", "XM_PROPAGATE"):
            args = _macro_args(s)
            if args is not None:
                pick = args[1] if (mname != "XM_PROPAGATE" and len(args) >= 2) else (
                    args[0] if args else None)
                if pick is not None:
                    got = self._resolve_expr(pick, env, caller, holder)
                    if got is None:
                        holder["unknown"] = True          # type: ignore[index]
                    else:
                        holder["codes"].update(got)      # type: ignore[union-attr]
            return
        m = RE_COMPOUND_ASSIGN.match(s)
        if m:
            env[m.group(1)] = None             # 复合赋值 ⇒ 取值不可静态求值
            return
        eq = _find_assign_pos(s)
        if eq is not None:
            var = _lhs_var(s[:eq])
            if var is not None:
                rhs = s[eq + 1:].strip()
                if re.fullmatch(r"[A-Za-z_]\w*", rhs) and rhs in env:
                    env[var] = env[rhs]         # 别名拷贝
                else:
                    # 赋值右值解不出来**不等于**本函数不可判定（该变量可能根本不
                    # 被返回）⇒ 用一次性 holder 承接，不污染"不可判定原因"。
                    scratch: Dict[str, object] = {"codes": set(), "unknown": False,
                                                  "unknown_exprs": set()}
                    env[var] = self._resolve_expr(rhs, env, caller, scratch)
                    if env[var] is None and scratch["unknown_exprs"]:
                        self.var_unknown[(caller.file, id(caller), var)] = set(
                            scratch["unknown_exprs"])   # type: ignore[arg-type]
                return
        # 取地址 ⇒ 该变量可能被间接改写，取值不可静态求值。
        for var in list(env):
            if re.search(RE_ADDR_OF % re.escape(var), s):
                env[var] = None


def _find_top_colon(code: str, i: int, end: int) -> int:
    depth = 0
    while i < end:
        c = code[i]
        if c in "([":
            depth += 1
        elif c in ")]":
            depth -= 1
        elif c == ":" and depth == 0:
            return i
        i += 1
    return -1


def _split_top_commas(text: str) -> List[str]:
    """按顶层逗号切实参（括号/尖括号/花括号内的逗号不切）。"""
    out: List[str] = []
    depth = 0
    cur: List[str] = []
    for c in text:
        if c in "([{<":
            depth += 1
        elif c in ")]}>":
            depth -= 1
        elif c == "," and depth == 0:
            out.append("".join(cur).strip())
            cur = []
            continue
        cur.append(c)
    out.append("".join(cur).strip())
    return out


def _macro_name(s: str) -> str:
    """取语句开头的宏名（不是宏调用则空串）。"""
    m = re.match(r"^([A-Za-z_]\w*)[ \t]*\(", s)
    return m.group(1) if m else ""


def _macro_args(s: str) -> Optional[List[str]]:
    """取宏调用的实参列表；不是宏调用（或括号不成对）返回 None。"""
    m = re.match(r"^([A-Za-z_]\w*)[ \t]*\(", s)
    if not m:
        return None
    open_idx = m.end() - 1
    close = _match_paren(s, open_idx)
    if close is None:
        return None
    return _split_top_commas(s[open_idx + 1:close])


def _find_assign_pos(s: str) -> Optional[int]:
    """定位顶层赋值号 `=` 的下标；不是赋值（比较/复合赋值）返回 None。"""
    depth = 0
    for i, c in enumerate(s):
        if c in "([":
            depth += 1
        elif c in ")]":
            depth -= 1
        elif c == "=" and depth == 0:
            if i > 0 and s[i - 1] in "=!<>+-*/%&|^":
                continue                     # 比较运算或复合赋值的等号部分
            if i + 1 < len(s) and s[i + 1] == "=":
                continue                     # `==`
            return i
    return None


def _lhs_var(lhs: str) -> Optional[str]:
    """赋值左端是不是**纯局部变量**？是则返回变量名，否则 None。

    纯变量 = 标识符，或"类型前缀 + 标识符"（`XmStatus st`）。
    `res->out[0]`、`*p`、`a.b` 一律不算（那不是局部变量的取值）。
    """
    t = lhs.strip()
    if not t:
        return None
    if RE_LHS_PLAIN.match(t):
        return t
    m = RE_LHS_TYPED.match(t)
    return m.group(1) if m else None


def _merge_env(a: Dict[str, Optional[frozenset]],
               b: Dict[str, Optional[frozenset]]) -> Dict[str, Optional[frozenset]]:
    """合并两个分支的取值环境（并集 = 上近似）。"""
    out: Dict[str, Optional[frozenset]] = {}
    for key in set(a) | set(b):
        va = a.get(key)
        vb = b.get(key)
        if key not in a:
            out[key] = vb
        elif key not in b:
            out[key] = va
        elif va is None or vb is None:
            out[key] = None
        else:
            out[key] = frozenset(va) | frozenset(vb)
    return out


# ── ⑤ 判据主流程 ──────────────────────────────────────────────────────────

def run_criterion(root: str, bidir: bool = True,
                  exemptions: Optional[Sequence[Exemption]] = None) -> Report:
    """跑一遍判据，返回全部读数。

    **bidir=True**（**默认**）⇒ 追加**反向判据**（23 篇 §3 要求双向对账）：实现可达的码若
    **未被公共头登记** ⇒ 判红。★ **2026-10-25 受审计变更（28 篇 D-98）**：反向判据的
    存量**已清零**（实测 `--bidir` 口径 rc=0、反向红项 0）⇒ ⇒ **翻为默认**；
    弱化开关 = `--rev1`（只跑正向判据）。
    """
    codes, _where = discover_status_codes(root)
    decls, n_headers, n_headers_retval, n_exports, success_codes = \
        extract_retval_decls(root, codes)
    index, n_files, n_defs = index_definitions(root)
    analyzer = ReturnAnalyzer(index, codes)

    reds: List[RedItem] = []
    reds_bidir: List[RedBidir] = []
    exempted_hits: List[ExemptedHit] = []
    stale_ex: List[Exemption] = []
    undecidables: List[Undecidable] = []
    # 豁免索引：(头, 函数, 码) ⇒ 理由。**只在 bidir 下生效** ⇒ 默认读数不变。
    ex_index: Dict[Tuple[str, str, str], str] = {}
    if bidir:
        for e in (exemptions or ()):
            ex_index[(e.header, e.name, e.code)] = e.reason
    used_ex: set = set()
    decidable = 0
    cache: Dict[str, Tuple[Optional[frozenset], str]] = {}
    # 每个函数：公共头承诺的码集（@retval）＋ 首个 @retval 作行号锚点
    declared_by_func: Dict[str, set] = {}
    first_decl: Dict[str, RetvalDecl] = {}
    for d in decls:
        declared_by_func.setdefault(d.name, set()).add(d.code)
        first_decl.setdefault(d.name, d)
    for decl in decls:
        if decl.name not in cache:
            cache[decl.name] = analyzer.resolve_name(decl.name, "")
        got, why = cache[decl.name]
        if got is None:
            undecidables.append(Undecidable(decl, why))
            continue
        if decl.code in got:
            decidable += 1
        else:
            decidable += 1
            reds.append(RedItem(
                decl,
                "实现里找不到返回 %s 的路径（推导出的可能返回码集：%s；依据：%s）"
                % (decl.code,
                   "{" + "、".join(sorted(got)) + "}" if got else "{}（空集）",
                   why)))
        # ── 反向判据（23 篇 §3 双向对账）────────────────────────────────
        if bidir and first_decl.get(decl.name) is decl:
            succ = success_codes.get(decl.name, "")
            if succ:                         # 基准集不完整 ⇒ 保守跳过
                promised = set(declared_by_func.get(decl.name, set())) | {succ}
                for code in sorted(got - promised):
                    key = (decl.header, decl.name, code)
                    if key in ex_index:
                        # ★ 豁免生效 ⇒ 不判红，但**必须可见**（不可静默）
                        used_ex.add(key)
                        exempted_hits.append(ExemptedHit(
                            decl.header, decl.line, decl.name, code,
                            ex_index[key]))
                        continue
                    reds_bidir.append(RedBidir(
                        decl.header, decl.line, decl.name, code,
                        "实现可达 %s，但公共头未登记（@return 指名的成功码 %s；"
                        "@retval 已登记 %s）"
                        % (code, succ,
                           "、".join(sorted(declared_by_func.get(decl.name, set()))) or "无")))
    for e in (exemptions or ()):
        if (e.header, e.name, e.code) not in used_ex:
            stale_ex.append(e)
    return Report(headers_total=n_headers,
                  headers_with_retval=n_headers_retval,
                  exports_total=n_exports,
                  status_codes=tuple(sorted(codes)),
                  checks_total=len(decls),
                  decidable=decidable,
                  undecidable=len(undecidables),
                  reds=reds,
                  undecidables=undecidables,
                  reds_bidir=tuple(reds_bidir),
                  src_files=n_files,
                  defs_total=n_defs,
                  bidir=bidir,
                  exempted=tuple(exempted_hits),
                  stale_exemptions=tuple(stale_ex),
                  exemption_errors=())


# ── 报表 ───────────────────────────────────────────────────────────────────

def format_report(rep: Report, max_list: int) -> str:
    lines: List[str] = []
    lines.append("retvallist: 公共承诺 @retval vs 实现可达码集（台账 A-003）")
    lines.append("  扫描面：公共头 %d 个（其中含 @retval 的 %d 个）｜导出函数 %d 个"
                 "｜检查面（函数, 码）对 %d 个"
                 % (rep.headers_total, rep.headers_with_retval,
                    rep.exports_total, rep.checks_total))
    lines.append("  码集：%d 个（从公共头的 %s 定义自动导出，非写死清单）：%s"
                 % (len(rep.status_codes), " / ".join(STATUS_BUILDERS),
                    "、".join(rep.status_codes)))
    lines.append("  实现侧：扫过源文件 %d 个｜返回状态码的定义 %d 个"
                 % (rep.src_files, rep.defs_total))
    lines.append("  判定：可判定 %d 对｜不可判定 %d 对｜**红项 %d**"
                 % (rep.decidable, rep.undecidable, len(rep.reds)))
    if rep.reds:
        lines.append("  红项（公共头声明了某码，但实现里找不到返回该码的路径）：")
        for item in rep.reds[:max_list]:
            d = item.decl
            lines.append("    %s:%d  %s  声明 %s —— %s"
                         % (d.header, d.line, d.name, d.code, item.reason))
        if len(rep.reds) > max_list:
            lines.append("    …… 另有 %d 条（--max-list 调整打印条数）"
                         % (len(rep.reds) - max_list))
    else:
        lines.append("  红项：无")
    if rep.reds_bidir:
        lines.append("  反向红项（实现可达某码，但公共头**未登记**）：")
        for item in rep.reds_bidir[:max_list]:
            lines.append("    %s:%d  %s  未登记 %s —— %s"
                         % (item.header, item.line, item.name, item.code,
                            item.reason))
        if len(rep.reds_bidir) > max_list:
            lines.append("    …… 另有 %d 条（--max-list 调整打印条数）"
                         % (len(rep.reds_bidir) - max_list))
    else:
        lines.append("  反向红项：无")
    if rep.bidir:
        lines.append("  豁免（静态可达但实际不可达 ⇒ **不判红**，但逐条可见）：")
        if rep.exempted:
            for item in rep.exempted[:max_list]:
                lines.append("    %s:%d  %s  豁免 %s —— %s"
                             % (item.header, item.line, item.name, item.code,
                                item.reason))
            if len(rep.exempted) > max_list:
                lines.append("    …… 另有 %d 条（--max-list 调整打印条数）"
                             % (len(rep.exempted) - max_list))
        else:
            lines.append("    无")
        if rep.stale_exemptions:
            lines.append("  ★ **失效豁免**（对应命中已消失 ⇒ 清单已腐烂，**报告但不判红**）：")
            for item in rep.stale_exemptions[:max_list]:
                lines.append("    %s  %s  %s —— %s"
                             % (item.header, item.name, item.code, item.reason))
            if len(rep.stale_exemptions) > max_list:
                lines.append("    …… 另有 %d 条（--max-list 调整打印条数）"
                             % (len(rep.stale_exemptions) - max_list))
        if rep.exemption_errors:
            lines.append("  ★ **豁免表错误**（**必须判红**：量具坏了就不能判物）：")
            for msg in rep.exemption_errors[:max_list]:
                lines.append("    %s" % msg)
    lines.append("  不可判定（**不判红**，独立清单）：")
    if rep.undecidables:
        for item in rep.undecidables[:max_list]:
            d = item.decl
            lines.append("    %s:%d  %s  声明 %s —— %s"
                         % (d.header, d.line, d.name, d.code, item.reason))
        if len(rep.undecidables) > max_list:
            lines.append("    …… 另有 %d 条（--max-list 调整打印条数）"
                         % (len(rep.undecidables) - max_list))
    else:
        lines.append("    无")
    return "\n".join(lines)


def report_to_json(rep: Report) -> str:
    data = {
        "headers_total": rep.headers_total,
        "headers_with_retval": rep.headers_with_retval,
        "exports_total": rep.exports_total,
        "status_codes": list(rep.status_codes),
        "src_files": rep.src_files,
        "defs_total": rep.defs_total,
        "checks_total": rep.checks_total,
        "decidable": rep.decidable,
        "undecidable": rep.undecidable,
        "reds": [{"header": r.decl.header, "line": r.decl.line,
                  "name": r.decl.name, "code": r.decl.code,
                  "reason": r.reason} for r in rep.reds],
        "undecidables": [{"header": u.decl.header, "line": u.decl.line,
                          "name": u.decl.name, "code": u.decl.code,
                          "reason": u.reason} for u in rep.undecidables],
        "reds_bidir": [{"header": r.header, "line": r.line,
                        "name": r.name, "code": r.code,
                        "reason": r.reason} for r in rep.reds_bidir],
    }
    if rep.bidir:
        # ★ 仅 bidir 下增键 ⇒ **默认 JSON 读数逐字不变**
        data["bidir"] = True
        data["exempted"] = [{"header": e.header, "line": e.line, "name": e.name,
                             "code": e.code, "reason": e.reason} for e in rep.exempted]
        data["stale_exemptions"] = [{"header": e.header, "name": e.name,
                                     "code": e.code, "reason": e.reason}
                                    for e in rep.stale_exemptions]
        data["exemption_errors"] = list(rep.exemption_errors)
    return json.dumps(data, ensure_ascii=False, indent=2, sort_keys=True)


# ── 豁免清单（rev3）────────────────────────────────────────────────────────

EXEMPT_REL = "tools/gates/retvallist-exempt.txt"
"""豁免表路径（仓库相对）。格式：**制表符分隔**的 4 列：

    <公共头仓库相对路径>\t<函数名>\t<状态码>\t<理由>

- 理由**必填**：空理由 ⇒ 门禁判红（**量具坏了就不能判物**）。
- 以 `#` 开头的行与空行是注释。
- ★ 清单**只对 `--bidir` 生效** ⇒ **默认读数与 rev1/rev2 逐字一致**。
"""


def load_exemptions(path: str) -> Tuple[List[Exemption], List[str]]:
    """读豁免表 ⇒ (豁免条目, 错误清单)。

    **文件不存在** ⇒ (空, 无错)（不是错误：豁免表是可选的）。
    **行格式错 / 理由为空** ⇒ 进错误清单 ⇒ 调用方**必须判红**。
    """
    ex: List[Exemption] = []
    errs: List[str] = []
    if not os.path.isfile(path):
        return ex, errs
    try:
        with open(path, "r", encoding="utf-8", newline="") as fh:
            raw_lines = fh.read().split("\n")
    except OSError as exc:
        return ex, ["豁免表读取失败: %s" % exc]
    for lineno, line in enumerate(raw_lines, 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.rstrip("\r").split("\t")
        if len(parts) != 4:
            errs.append("豁免表第 %d 行：列数 = %d（应为 4，制表符分隔）"
                        % (lineno, len(parts)))
            continue
        header, name, code, reason = (p.strip() for p in parts)
        if not header or not name or not code:
            errs.append("豁免表第 %d 行：头/函数/码不得为空" % lineno)
            continue
        if not reason:
            errs.append("豁免表第 %d 行：**理由必填**（无理由的豁免 = 把判据关掉）"
                        % lineno)
            continue
        ex.append(Exemption(header, name, code, reason))
    return ex, errs


# ── 自测（带阳性对照）──────────────────────────────────────────────────────

_FIXTURE_STATUS = """\
#ifndef XMATH_CORE_STATUS_H
#define XMATH_CORE_STATUS_H
#define XM_STATUS_CAST(x) ((int32_t)(x))
#define XM_MAKE_STATUS(seg, no) \\
    (XM_STATUS_CAST(((XM_STATUS_CAST(seg)) << 16) | (XM_STATUS_CAST(no) & 0xFFFF)))
#define XM_OK                (XM_STATUS_CAST(0))
#define XM_BAD_PARAM         XM_MAKE_STATUS(0, 1)
#define XM_OOM               XM_MAKE_STATUS(0, 2)
#endif
"""

_FIXTURE_HDR = """\
#ifndef XMATH_CORE_PROBE_H
#define XMATH_CORE_PROBE_H
#include "XMath/Core/Status.h"
#ifdef __cplusplus
extern "C" {
#endif
/**
 * @brief 探针函数。[STABLE]
 * @param[in] x 输入。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM x 为负。
%s
 * @note 探针。
 */
XmStatus XmCore_Probe(int32_t x);
#ifdef __cplusplus
}
#endif
#endif
"""

_FIXTURE_SRC = """\
#include "XMath/Core/Probe.h"

XmStatus XmCore_Probe(int32_t x)
{
    if (x < 0) {
        return XM_BAD_PARAM;
    }
    return XM_OK;
}
"""


def _make_fixture(root: str, retval_line: str, src_body: str) -> None:
    inc = os.path.join(root, "include", "XMath", "Core")
    src = os.path.join(root, "src", "Core")
    os.makedirs(inc)
    os.makedirs(src)
    with open(os.path.join(inc, "Status.h"), "w", encoding="utf-8", newline="\n") as f:
        f.write(_FIXTURE_STATUS)
    with open(os.path.join(inc, "Probe.h"), "w", encoding="utf-8", newline="\n") as f:
        f.write(_FIXTURE_HDR % retval_line)
    with open(os.path.join(src, "Probe.cpp"), "w", encoding="utf-8", newline="\n") as f:
        f.write(src_body)


def selftest() -> int:
    """判据自测：**必须带阳性对照**（判红 ⇒ 报出文件:行 ⇒ 恢复 ⇒ 回绿）。"""
    failures = 0

    def expect(cond: bool, msg: str) -> None:
        nonlocal failures
        if not cond:
            failures += 1
            print("selftest FAILED：%s" % msg)

    # ── 阳性对照：声明了实现里不返回的码 ⇒ 必须判红并指出文件:行 ──────────
    with tempfile.TemporaryDirectory(prefix="xmath_retvallist_st_") as tmp:
        _make_fixture(tmp, " * @retval XM_OOM 分配失败。\n", _FIXTURE_SRC)
        rep = run_criterion(tmp)
        expect(rep.reds and len(rep.reds) == 1,
               "阳性对照：声明 XM_OOM 而实现不返回它，必须恰好判红 1 条（实得 %d）"
               % len(rep.reds))
        if rep.reds:
            d = rep.reds[0].decl
            expect(d.header.endswith("include/XMath/Core/Probe.h"),
                   "阳性对照：红项必须指向公共头（实得 %s）" % d.header)
            expect(d.code == "XM_OOM",
                   "阳性对照：红项的码必须是 XM_OOM（实得 %s）" % d.code)
            expect(d.line > 0, "阳性对照：红项必须带行号")

    # ── 恢复（把 @retval 去掉）⇒ 必须回绿 ────────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_retvallist_st_") as tmp:
        _make_fixture(tmp, "", _FIXTURE_SRC)
        rep = run_criterion(tmp)
        expect(not rep.reds,
               "阴性对照：删掉 @retval 行后必须回绿（实得 %d 条红）" % len(rep.reds))

    # ── 阴性对照：实现里确有该返回路径 ⇒ 必须回绿 ────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_retvallist_st_") as tmp:
        src_oom = _FIXTURE_SRC.replace(
            "    return XM_OK;\n",
            "    if (x == 12345) {\n        return XM_OOM;\n    }\n    return XM_OK;\n")
        _make_fixture(tmp, " * @retval XM_OOM 分配失败。\n", src_oom)
        rep = run_criterion(tmp)
        expect(not rep.reds,
               "阴性对照：实现里确有 XM_OOM 返回路径时必须回绿（实得 %d 条红）"
               % len(rep.reds))
        expect(rep.undecidable == 0,
               "阴性对照：夹具必须完全可判定（实得 %d 条不可判定）" % rep.undecidable)

    # ── 不可判定不算缺陷：实现的返回码经由函数指针间接产生 ⇒ 不可判定，不判红 ──
    with tempfile.TemporaryDirectory(prefix="xmath_retvallist_st_") as tmp:
        src_table = """\
#include "XMath/Core/Probe.h"

static XmStatus (*g_table)(int32_t) = 0;

XmStatus XmCore_Probe(int32_t x)
{
    return g_table(x);
}
"""
        _make_fixture(tmp, " * @retval XM_OOM 分配失败。\n", src_table)
        rep = run_criterion(tmp)
        expect(not rep.reds,
               "不可判定对照：经函数指针间接产生时不得判红（实得 %d 条红）"
               % len(rep.reds))
        expect(rep.undecidable >= 1,
               "不可判定对照：间接产生必须被记成不可判定（实得 %d 条）"
               % rep.undecidable)

    # ── 反向判据（rev2）：实现可达但公共头未登记 ⇒ 必须判红 ──────────────
    src_with_oom = _FIXTURE_SRC.replace(
        "    return XM_OK;\n",
        "    if (x == 12345) {\n        return XM_OOM;\n    }\n    return XM_OK;\n")
    with tempfile.TemporaryDirectory(prefix="xmath_retvallist_st_") as tmp:
        # 公共头只登记 XM_BAD_PARAM（+ @return 的 XM_OK），**不登记** XM_OOM
        _make_fixture(tmp, " * @retval XM_BAD_PARAM x 为负。\n", src_with_oom)
        rep = run_criterion(tmp, bidir=True)
        expect(len(rep.reds_bidir) == 1,
               "反向阳性对照：实现可达 XM_OOM 而公共头未登记，必须恰好判红 1 条"
               "（实得 %d）" % len(rep.reds_bidir))
        if rep.reds_bidir:
            b = rep.reds_bidir[0]
            expect(b.code == "XM_OOM",
                   "反向阳性对照：红项的码必须是 XM_OOM（实得 %s）" % b.code)
            expect(b.header.endswith("include/XMath/Core/Probe.h"),
                   "反向阳性对照：红项必须指向公共头（实得 %s）" % b.header)
            expect(b.line > 0, "反向阳性对照：红项必须带行号")
        expect(not rep.reds,
               "反向阳性对照：正向判据不应因此判红（实得 %d 条）" % len(rep.reds))

    # ── 反向阴性对照：公共头登记齐全 ⇒ 必须回绿 ──────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_retvallist_st_") as tmp:
        _make_fixture(tmp,
                      " * @retval XM_BAD_PARAM x 为负。\n"
                      " * @retval XM_OOM 分配失败。\n", src_with_oom)
        rep = run_criterion(tmp, bidir=True)
        expect(not rep.reds_bidir,
               "反向阴性对照：公共头登记齐全时必须回绿（实得 %d 条）"
               % len(rep.reds_bidir))
        expect(not rep.reds,
               "反向阴性对照：正向判据也应回绿（实得 %d 条）" % len(rep.reds))

    # ── 反向保守性对照：@return 未指名成功码 ⇒ 基准集不完整 ⇒ 保守跳过 ────
    with tempfile.TemporaryDirectory(prefix="xmath_retvallist_st_") as tmp:
        _make_fixture(tmp, " * @retval XM_BAD_PARAM x 为负。\n", src_with_oom)
        hdr = os.path.join(tmp, "include", "XMath", "Core", "Probe.h")
        with open(hdr, "r", encoding="utf-8", newline="") as fh:
            txt = fh.read()
        txt = txt.replace("@return XmStatus 成功返回 XM_OK。", "@return 状态码")
        with open(hdr, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(txt)
        rep = run_criterion(tmp, bidir=True)
        expect(not rep.reds_bidir,
               "反向保守性对照：@return 未指名成功码时必须跳过（实得 %d 条）"
               % len(rep.reds_bidir))

    # ── rev3 豁免对照 ①：豁免命中 ⇒ 不判红，但**必须可见** ─────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_retvallist_st_") as tmp:
        _make_fixture(tmp, " * @retval XM_BAD_PARAM x 为负。\n", src_with_oom)
        ex = [Exemption("include/XMath/Core/Probe.h", "XmCore_Probe", "XM_OOM",
                        "测试夹具：这条分支实际不可达")]
        rep = run_criterion(tmp, bidir=True, exemptions=ex)
        expect(not rep.reds_bidir,
               "豁免对照①：命中被豁免时不得判红（实得 %d 条）" % len(rep.reds_bidir))
        expect(len(rep.exempted) == 1,
               "豁免对照①：被豁免的命中**必须可见**（实得 %d 条）" % len(rep.exempted))
        expect(not rep.stale_exemptions,
               "豁免对照①：豁免确实生效时不得报失效（实得 %d 条）"
               % len(rep.stale_exemptions))

    # ── rev3 豁免对照 ②：豁免缺理由 ⇒ 解析错误 ⇒ **门禁必须判红** ──────────
    with tempfile.TemporaryDirectory(prefix="xmath_retvallist_st_") as tmp:
        exfile = os.path.join(tmp, "exempt.txt")
        with open(exfile, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("include/XMath/Core/Probe.h\tXmCore_Probe\tXM_OOM\t\n")
        _ex, errs = load_exemptions(exfile)
        expect(len(errs) == 1,
               "豁免对照②：缺理由的行必须被解析为错误（实得 %d 条错误）" % len(errs))

    # ── rev3 豁免对照 ③：豁免失效（对应命中已消失）⇒ 报告但**不判红** ───────
    with tempfile.TemporaryDirectory(prefix="xmath_retvallist_st_") as tmp:
        _make_fixture(tmp, " * @retval XM_BAD_PARAM x 为负。\n"
                           " * @retval XM_OOM 分配失败。\n", src_with_oom)
        ex = [Exemption("include/XMath/Core/Probe.h", "XmCore_Probe", "XM_OOM",
                        "测试夹具：这条分支实际不可达")]
        rep = run_criterion(tmp, bidir=True, exemptions=ex)
        expect(not rep.reds_bidir,
               "豁免对照③：登记齐全时不得判红（实得 %d 条）" % len(rep.reds_bidir))
        expect(len(rep.stale_exemptions) == 1,
               "豁免对照③：失效豁免**必须被报告**（实得 %d 条）"
               % len(rep.stale_exemptions))

    # ── rev4 豁免对照 ④：**弱化口径（`--rev1`）下豁免不改变任何读数；**
    #    **默认口径（双向）下豁免必须生效** —— D-98 翻转后的新语义 ──────────
    # （rev3 的旧形态是「默认不带 --bidir 时读数不受豁免影响」；D-98 把双向判据
    #   翻为默认后，该形态的前提已不成立 ⇒ 旧写法会在翻转后**必然判红** ⇒ 同步改写。）
    with tempfile.TemporaryDirectory(prefix="xmath_retvallist_st_") as tmp:
        _make_fixture(tmp, " * @retval XM_BAD_PARAM x 为负。\n", src_with_oom)
        ex = [Exemption("include/XMath/Core/Probe.h", "XmCore_Probe", "XM_OOM",
                        "测试夹具：这条分支实际不可达")]
        # ④a：弱化口径（只跑正向判据）⇒ 豁免**不得**改变任何读数
        rep_weak = run_criterion(tmp, bidir=False)
        rep_weak_ex = run_criterion(tmp, bidir=False, exemptions=ex)
        expect(rep_weak.reds == rep_weak_ex.reds
               and rep_weak.checks_total == rep_weak_ex.checks_total
               and rep_weak.decidable == rep_weak_ex.decidable
               and rep_weak.reds_bidir == rep_weak_ex.reds_bidir,
               "豁免对照④a：弱化口径（--rev1）下豁免**不得**改变任何读数")
        # ④b：默认口径（双向）⇒ 豁免**必须生效**（反向红项被豁免掉且豁免可见）
        rep_def = run_criterion(tmp)
        rep_def_ex = run_criterion(tmp, exemptions=ex)
        expect(len(rep_def.reds_bidir) == 1
               and len(rep_def_ex.reds_bidir) == 0
               and len(rep_def_ex.exempted) == 1,
               "豁免对照④b：默认口径（双向）下豁免**必须生效**（实得 %d → %d 条反向红、"
               "豁免可见 %d 条）"
               % (len(rep_def.reds_bidir), len(rep_def_ex.reds_bidir),
                  len(rep_def_ex.exempted)))

    print("retvallist selftest: %s（阳性对照命中 ⇒ 判红并指出文件:行；恢复 ⇒ 回绿；"
          "反向三组对照：阳性判红 / 阴性回绿 / 保守跳过；"
          "豁免四组对照：豁免可见 / 缺理由判红 / 失效可见 / 弱化口径读数不变 + 默认口径豁免生效）"
          % ("FAILED" if failures else "OK"))
    return 1 if failures else 0


# ── 入口 ───────────────────────────────────────────────────────────────────

def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="XMath 门禁：公共头 @retval 声明码集 vs 实现可达码集")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（带阳性对照），不跑全树扫描")
    ap.add_argument("--json", default="", metavar="PATH",
                    help="把完整读数（含红项与不可判定全清单）写成 JSON")
    ap.add_argument("--max-list", type=int, default=DEFAULT_MAX_LIST,
                    help="报表里逐条打印的条数上限（默认 %d）" % DEFAULT_MAX_LIST)
    ap.add_argument("--bidir", action="store_true",
                    help="启用**反向判据**（23 篇 §3 双向对账）—— **默认已启用**"
                         "（28 篇 D-98 受审计变更：存量已清零）⇒ 本参数仅作**兼容别名**保留。")
    ap.add_argument("--rev1", action="store_true",
                    help="**弱化开关**：只跑正向判据（rev1 单向：公共头声明了某码"
                         "但实现里没有返回该码的路径 ⇒ 判红）。默认**不**弱化。")
    ap.add_argument("--exempt-file", default="",
                    help="豁免表路径（默认 <root>/%s；**仅双向判据生效**）"
                         % EXEMPT_REL)
    ap.add_argument("--no-exempt", action="store_true",
                    help="**不使用**豁免表（反向判据的全量过近似都会判红）")
    args = ap.parse_args(list(argv) if argv is not None else None)

    if args.selftest:
        return selftest()

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        print("ERROR: 仓库根不存在: %s" % root)
        return EXIT_USAGE

    headers = list_files(root, PUBLIC_REL, HDR_EXTS)
    if not headers:
        print("retvallist SKIPPED: 找不到公共头（%s 下无 .h/.hpp）——"
              "未跑不等于通过" % PUBLIC_REL)
        return EXIT_SKIP

    # 双向判据**默认启用**（28 篇 D-98 受审计变更：存量已清零）；`--rev1` 弱化。
    bidir = not args.rev1
    # 豁免表（**仅双向判据下加载与生效**）
    exemptions: List[Exemption] = []
    ex_errors: List[str] = []
    if bidir and not args.no_exempt:
        exfile = args.exempt_file or os.path.join(root, EXEMPT_REL)
        exemptions, ex_errors = load_exemptions(exfile)

    try:
        rep = run_criterion(root, bidir=bidir, exemptions=exemptions)
    except OSError as exc:
        print("ERROR: 扫描失败: %s" % exc)
        return EXIT_USAGE
    if ex_errors:
        rep = rep._replace(exemption_errors=tuple(ex_errors))

    if not rep.status_codes:
        print("retvallist SKIPPED: 公共头里导不出状态码集合"
              "（没有任何 XM_* 宏由 XM_MAKE_STATUS / XM_STATUS_CAST 定义）")
        return EXIT_SKIP
    if rep.checks_total == 0:
        print("retvallist SKIPPED: 没有任何（导出函数, 状态码 @retval）对可检查"
              "——未跑不等于通过")
        return EXIT_SKIP

    print(safe(format_report(rep, args.max_list)))
    if args.json:
        try:
            with open(args.json, "w", encoding="utf-8", newline="\n") as f:
                f.write(report_to_json(rep))
                f.write("\n")
            print("retvallist: 完整读数已写入 %s" % args.json)
        except OSError as exc:
            print("ERROR: 写 JSON 失败: %s" % exc)
            return EXIT_USAGE

    if rep.reds:
        print("retvallist FAIL: %d 条公共承诺无实现背书" % len(rep.reds))
        return EXIT_FAIL
    if rep.exemption_errors:
        print("retvallist FAIL: 豁免表有 %d 处错误（量具坏了就不能判物）"
              % len(rep.exemption_errors))
        return EXIT_FAIL
    if rep.reds_bidir:
        print("retvallist FAIL: %d 条实现可达但公共头未登记（反向判据）"
              % len(rep.reds_bidir))
        return EXIT_FAIL
    if rep.bidir and rep.exempted:
        print("retvallist PASS: 反向判据 0 红（其中 %d 条按豁免表豁免，"
              "豁免理由逐条可见）" % len(rep.exempted))
        return EXIT_PASS
    print("retvallist PASS: %d 条公共承诺全部有实现背书（不可判定 %d 条不计红）"
          % (rep.checks_total, rep.undecidable))
    return EXIT_PASS


if __name__ == "__main__":
    sys.exit(main())
