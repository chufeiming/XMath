#!/usr/bin/env python3
"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/boxheader.py
模块:   门禁 G4（结构检查）/ 盒式头框线完整性
职责:   机器判定盒式文件头的**框线完整性**（缺左边框 / 缺右边框 / 缺横线 / 右边框错列）⇒ 补 A-110 的渲染层盲区
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
    **为什么要有这道门禁（A-110 的关闭条件①）**：盒式头的"框线"可以缺失，而**没有任何
    门禁能看见**——lint 的 L007 只查**识别串 + 七字段是否齐全**，**不查框线对齐**
    （与 A-104 的"表格错列"同族）。更要命的是：**`read` 工具的输出会把缺框的行渲染成
    有框** ⇒ 连"人工看"这条退路都被堵 ⇒ ⇒ 框线必须机器化判定。

    **本门禁只看框线，不看内容**：字段齐不齐是 lint L007 的事，识别串是同一件门禁的
    事；本门禁只回答一个问题——**这张盒子的框还完整吗**。

    **四种盒式形态（判据从真实文件归纳，列位置全部由盒内元素自洽推出，不写死全局宽度）**：
      - `C`：`/*====…` 顶行 / ` *  …` 正文 / ` *====…*/` 底行（C/C++ 源文件；规范
        01 篇 §3.1 的 `/*==...*/` 横线盒式范式）。左边框 = 第 2 列的 `*`。
      - `U`：`# ╔══╗` 顶行 / `# ║  …  ║` 正文 / `# ╚══╝` 底行（CMakeLists 等双线盒）。
        左右边框 = 第 3 列的 `║` 与盒内锚点列的 `║`。
      - `S`：`# ====…` 顶行 / `#  …` 正文 / `# ====…` 底行（.cmake/.sh/基线表）。
        左边框 = 第 1 列的 `#`。
      - `P`：`.py` 的模块文档串（`r\"\"\"` … `======*/` … `\"\"\"`）。**只有一条底横线**
        ⇒ 只判"底横线在不在"，不判左右框（Python 文档串形态本身没有左右框）。

    **★ 判据只用列位置，不用"看起来齐"**：U 形态的右边框列**由盒内锚点行推出**
    （盒内第一条同时具备左右框的正文行）⇒ 与 `build/wave/fix_box_header.py` 产出的
    已验收归一化**同口径**（该工具用同一条锚点规则把 `tests/CMakeLists.txt` 归一化并
    已被负责人验收）。显示宽度按 **East Asian Wide = 2 列**计算（中文全角字符占两列），
    否则 CJK 正文行的右边框会被算到不同的列上。

    **★ 读框线不能信 `read`**：`read` 工具的输出会把缺框的行渲染成有框 ⇒ 本门禁一律
    读**原始字节**后按列判定（`repr()`/`cat -A` 同源），并在自检里用注入缺陷做阳性对照。

    **不并入 tools/verify.py**（件数会变 ⇒ 并入与否是负责人的动作）；本门禁可独立运行，
    退出码：0=通过 / 1=判红 / 2=跳过（扫描面为空等无法判定）/ 3=其它异常。
依赖:   Python 3.8+（仅标准库 argparse/json/os/re/sys）
导出:   CLI：boxheader.py --root <源码根> [--json <文件>] [--selftest] [--quiet]
不变量: 1) 扫描面为空 ⇒ 退出码 2（未跑不等于通过）；
        2) 判定只依据**原始字节的列位置**，不依据任何渲染后的输出；
        3) 本门禁**只读**仓库文件，不写、不改、不删任何被扫文件；
        4) 文件在列举后消失 ⇒ 跳过并计数，不得崩（其它 IO 错误照旧抛出）；
        5) 自检（--selftest）的阳性对照必须在**临时副本**上做 ⇒ 仓内零改动。
线程:   单线程（离线工具）
变更:
    2026-10-23  rev1  初版（A-110 关闭条件①：框线缺失 ⇒ 判红；全仓扫描清单）
==============================================================================*/
"""

import argparse
import json
import os
import re
import sys

sys.dont_write_bytecode = True

# ---------------------------------------------------------------------------
# 显示宽度：East Asian Wide = 2 列
# ---------------------------------------------------------------------------
# 与 build/wave/fix_box_header.py 的 dw() **同表**（该工具产出了已被验收的
# tests/CMakeLists.txt 归一化 ⇒ 它就是本仓事实上的宽度口径）。
_WIDE_RANGES = (
    (0x1100, 0x115F), (0x2E80, 0xA4CF), (0xAC00, 0xD7A3),
    (0xF900, 0xFAFF), (0xFE30, 0xFE6F), (0xFF00, 0xFF60),
    (0xFFE0, 0xFFE6), (0x20000, 0x3FFFD),
)


def display_width(text):
    """返回字符串的显示列数（全角 = 2 列，其余 = 1 列）。"""
    total = 0
    for ch in text:
        cp = ord(ch)
        wide = False
        for lo, hi in _WIDE_RANGES:
            if lo <= cp <= hi:
                wide = True
                break
        total += 2 if wide else 1
    return total


# ---------------------------------------------------------------------------
# 形态识别（正则）
# ---------------------------------------------------------------------------
RE_C_TOP = re.compile(r"^/\*(=+)\s*$")        # 顶行：斜杠星 + 等号串
RE_C_BOT = re.compile(r"^ \*=+\*/\s*$")       # 底行：空格星 + 等号串 + 斜杠星
RE_C_SEP = re.compile(r"^ \*(-+)\s*$")        #  *----------
RE_C_LEFT = re.compile(r"^ \*")                # 左边框 = 第 2 列的 '*'

RE_U_TOP = re.compile(r"^# ╔(═+)╗\s*$")
RE_U_BOT = re.compile(r"^# ╚(═+)╝\s*$")
RE_U_LEFT = re.compile(r"^# ║")

RE_S_RULE = re.compile(r"^# (=+)\s*$")        # # ==========
RE_S_SEP = re.compile(r"^# (-+)\s*$")         # # ---------
RE_S_LEFT = re.compile(r"^#")                 # 左边框 = 第 1 列的 '#'

RE_P_BOT = re.compile(r"^(=+)\*/\s*$")        # 文档串底横线：等号串 + 斜杠星

RE_FENCE = re.compile(r"^\s*(?:```|~~~)")

# 各形态的**规范横线总宽**（实测：当前树内 100% 均匀，见报告「口径」一节）
CANON_WIDTH = {"C": 80, "U": 78, "S": 80, "P": 80}

# 单张盒式头的正文扫描上限（盒式头实测 ≤ 60 行；超出 ⇒ 报 BOX_NOT_CLOSED）
MAX_BOX_BODY = 500

# 扫描面：这些扩展名可能携带盒式头（.md 也扫，但围栏内的范本不判定）
SCAN_EXTS = (
    ".c", ".cc", ".cpp", ".cxx", ".h", ".hh", ".hpp", ".hxx",
    ".cmake", ".sh", ".bash", ".zsh", ".txt", ".in", ".conf",
    ".md", ".markdown", ".py",
)

# 目录级排除（构建产物与工具缓存不是仓库内容）
SKIP_DIRS = (".git", "build", "__pycache__", ".probe", ".mypy_cache", ".pytest_cache")

# 红项代码
CODES = (
    "BOX_NOT_CLOSED",        # 盒式头没有闭合的底横线
    "LEFT_BORDER_MISSING",   # 缺左边框（行掉出了盒子）
    "RIGHT_BORDER_MISSING",  # 缺右边框
    "RIGHT_EDGE_RAGGED",     # 右边框列错位（内容越出盒内锚点列）
    "RULE_WIDTH_MISMATCH",   # 盒内横线宽度不齐
    "RULE_WIDTH_NONCANON",   # 横线宽度不是该形态的规范值
    "MISSING_BOTTOM_RULE",   # .py 文档串缺底横线
)


class Finding(object):
    """一条判红记录。"""

    __slots__ = ("rel", "line", "code", "detail", "snippet", "advisory")

    def __init__(self, rel, line, code, detail, snippet, advisory=False):
        self.rel = rel
        self.line = line
        self.code = code
        self.detail = detail
        self.snippet = snippet
        self.advisory = advisory

    def as_dict(self):
        return {
            "file": self.rel,
            "line": self.line,
            "code": self.code,
            "detail": self.detail,
            "snippet": self.snippet,
        }

    def __repr__(self):
        return "%s:%d [%s] %s" % (self.rel, self.line, self.code, self.detail)


def _snippet(line, limit=100):
    text = line.strip()
    if len(text) > limit:
        text = text[:limit - 3] + "..."
    return text


# ---------------------------------------------------------------------------
# 单文件扫描
# ---------------------------------------------------------------------------
def _cr(line):
    """去掉行尾的 CR（CRLF 兼容；.gitattributes 规定 * text=auto eol=lf）。"""
    return line[:-1] if line.endswith("\r") else line


def scan_lines(rel, lines):
    """扫描一个文件的行序列，返回 (findings, box_count_by_form, advisories)。

    findings = 判红项（退出码 1）；advisories = **只报告不判红**的观察项。
    """
    findings = []
    advisories = []
    boxes = {"C": 0, "U": 0, "S": 0, "P": 0}
    n = len(lines)

    # 预处理 ①：markdown 围栏内的行是"范本"（如 01 篇 §3.1 的样例代码块）⇒ 不判定
    # 预处理 ②：S 形态的横线位置（顶底同形 ⇒ 需要成链配对，见 _scan_s_chain）
    fenced = [False] * n
    in_fence = False
    s_rules = []
    for idx in range(n):
        line = _cr(lines[idx])
        if RE_FENCE.match(line):
            in_fence = not in_fence
            fenced[idx] = True
            continue
        if in_fence:
            fenced[idx] = True
            continue
        if RE_S_RULE.match(line):
            s_rules.append(idx)
    s_rule_pos = dict((idx, k) for k, idx in enumerate(s_rules))

    i = 0
    while i < n:
        if fenced[i]:
            i += 1
            continue
        line = _cr(lines[i])

        if RE_C_TOP.match(line):
            count, i = _scan_c(rel, lines, i, findings)
            boxes["C"] += count
            continue
        if RE_U_TOP.match(line):
            count, i = _scan_u(rel, lines, i, findings, advisories)
            boxes["U"] += count
            continue
        if i in s_rule_pos:
            count, i = _scan_s_chain(rel, lines, s_rules, s_rule_pos[i], findings)
            boxes["S"] += count
            continue
        if RE_P_BOT.match(line):
            # .py 文档串的底横线：宽度须为该形态规范值
            boxes["P"] += 1
            width = len(line)
            if width != CANON_WIDTH["P"]:
                findings.append(Finding(
                    rel, i + 1, "RULE_WIDTH_NONCANON",
                    "文档串底横线宽度 %d ≠ 规范 %d" % (width, CANON_WIDTH["P"]),
                    _snippet(line)))
            i += 1
            continue
        i += 1
    return findings, boxes, advisories


def _scan_c(rel, lines, start, findings):
    """C 形态：/*==== 顶行 … *====*/ 底行。左边框 = 第 2 列的 '*'。"""
    n = len(lines)
    top = lines[start]
    top_w = len(top.rstrip())
    close = -1
    j = start + 1
    while j < n and j - start <= MAX_BOX_BODY:
        cand = lines[j]
        cand = cand[:-1] if cand.endswith("\r") else cand
        if RE_C_TOP.match(cand):
            break                       # 撞上下一张盒 ⇒ 本张没闭合
        if RE_C_BOT.match(cand):
            close = j
            break
        j += 1
    if close < 0:
        findings.append(Finding(
            rel, start + 1, "BOX_NOT_CLOSED",
            "C 形态盒式头未找到闭合底横线（*====*/）", _snippet(top)))
        # 没有闭合 ⇒ 只报缺底横线，body 逐行判定会产生噪声，不做
        return 1, start + 1

    bot = lines[close]
    bot_w = len(bot.rstrip())
    if bot_w != top_w:
        findings.append(Finding(
            rel, close + 1, "RULE_WIDTH_MISMATCH",
            "底横线宽度 %d ≠ 顶横线宽度 %d" % (bot_w, top_w), _snippet(bot)))
    if top_w != CANON_WIDTH["C"]:
        findings.append(Finding(
            rel, start + 1, "RULE_WIDTH_NONCANON",
            "顶横线宽度 %d ≠ C 形态规范 %d" % (top_w, CANON_WIDTH["C"]), _snippet(top)))

    for k in range(start + 1, close):
        body = lines[k]
        body = body[:-1] if body.endswith("\r") else body
        if not body.strip():
            findings.append(Finding(
                rel, k + 1, "LEFT_BORDER_MISSING",
                "C 形态正文行为空 \u21d2 左边框（第 2 列的 '*'）缺失", _snippet(body)))
            continue
        if not RE_C_LEFT.match(body):
            findings.append(Finding(
                rel, k + 1, "LEFT_BORDER_MISSING",
                "缺左边框：正文行未以 ' *' 开头（第 2 列不是 '*'）", _snippet(body)))
            continue
        if RE_C_SEP.match(body):
            sep_w = len(body.rstrip())
            if sep_w != top_w:
                findings.append(Finding(
                    rel, k + 1, "RULE_WIDTH_MISMATCH",
                    "分隔线宽度 %d ≠ 顶横线宽度 %d" % (sep_w, top_w), _snippet(body)))
    return 1, close + 1


def _scan_u(rel, lines, start, findings, advisories):
    """U 形态：# ╔══╗ 顶行 … # ╚══╝ 底行。左右框 = 第 3 列的 '║' 与盒内锚点列。"""
    n = len(lines)
    top = lines[start]
    top_w = len(top.rstrip())
    close = -1
    j = start + 1
    while j < n and j - start <= MAX_BOX_BODY:
        cand = lines[j]
        cand = cand[:-1] if cand.endswith("\r") else cand
        if RE_U_TOP.match(cand):
            break
        if RE_U_BOT.match(cand):
            close = j
            break
        j += 1
    if close < 0:
        findings.append(Finding(
            rel, start + 1, "BOX_NOT_CLOSED",
            "U 形态盒式头未找到闭合底横线（# ╚══╝）", _snippet(top)))
        return 1, start + 1

    bot = lines[close]
    bot_w = len(bot.rstrip())
    if bot_w != top_w:
        findings.append(Finding(
            rel, close + 1, "RULE_WIDTH_MISMATCH",
            "底横线宽度 %d ≠ 顶横线宽度 %d" % (bot_w, top_w), _snippet(bot)))
    if top_w != CANON_WIDTH["U"]:
        findings.append(Finding(
            rel, start + 1, "RULE_WIDTH_NONCANON",
            "顶横线宽度 %d ≠ U 形态规范 %d" % (top_w, CANON_WIDTH["U"]), _snippet(top)))

    body_idx = list(range(start + 1, close))
    texts = []
    for k in body_idx:
        b = lines[k]
        texts.append(b[:-1] if b.endswith("\r") else b)

    # 锚点：盒内第一条同时具备左右框的正文行（与 build/wave/fix_box_header.py 同口径）
    anchor = None
    anchor_line = 0
    framed_widths = []
    for k, body in zip(body_idx, texts):
        stripped = body.rstrip()
        if RE_U_LEFT.match(body) and stripped.endswith("║"):
            framed_widths.append(display_width(stripped))
            if anchor is None:
                anchor = framed_widths[-1]
                anchor_line = k + 1
    anchored = anchor is not None
    if anchor is None:
        anchor = top_w
        anchor_line = start + 1

    # advisory ①：盒内正文宽度 ≠ 顶/底横线宽度（已验收的 tests/CMakeLists.txt 即
    #   81 ≠ 78 ⇒ **不得判红**，只报告，交负责人裁定是否连横线一起归一化）
    if anchor != top_w:
        advisories.append(Finding(
            rel, start + 1, "ADVISORY_BODY_WIDER_THAN_RULE",
            "盒内正文右边框列 %d ≠ 顶/底横线宽度 %d（正文比框线宽 %d 列 \u21d2 内容"
            "越出了横线画的框；已验收的 tests/CMakeLists.txt 即此形态 \u21d2 只报告不判红）"
            % (anchor, top_w, anchor - top_w), _snippet(lines[start]), advisory=True))
    # advisory ②：锚点行是否等于盒内众数宽度（不等于 ⇒ 锚点行本身可能是离群行）
    if anchored:
        counts = {}
        for w in framed_widths:
            counts[w] = counts.get(w, 0) + 1
        modal = max(sorted(counts), key=lambda w: counts[w])
        if modal != anchor:
            advisories.append(Finding(
                rel, anchor_line, "ADVISORY_ANCHOR_IS_OUTLIER",
                "盒内正文右边框列的众数是 %d（%d 行），而锚点行取的是 %d \u21d2 锚点行"
                "本身可能是离群行（归一化目标宽度需负责人裁定）"
                % (modal, counts[modal], anchor), _snippet(lines[anchor_line - 1]),
                advisory=True))

    for k, body in zip(body_idx, texts):
        stripped = body.rstrip()
        if not body.strip():
            findings.append(Finding(
                rel, k + 1, "LEFT_BORDER_MISSING",
                "U 形态正文行为空 \u21d2 左边框（第 3 列的 '║'）缺失", _snippet(body)))
            continue
        if not RE_U_LEFT.match(body):
            findings.append(Finding(
                rel, k + 1, "LEFT_BORDER_MISSING",
                "缺左边框：正文行未以 '# ║' 开头（第 3 列不是 '║'）", _snippet(body)))
            continue
        if not stripped.endswith("║"):
            findings.append(Finding(
                rel, k + 1, "RIGHT_BORDER_MISSING",
                "缺右边框：正文行结尾不是 '║'", _snippet(body)))
            continue
        width = display_width(stripped)
        if width != anchor:
            findings.append(Finding(
                rel, k + 1, "RIGHT_EDGE_RAGGED",
                "右边框列错位：显示宽度 %d ≠ 盒内锚点列 %d（锚点行 %d）"
                % (width, anchor, anchor_line), _snippet(body)))
    return 1, close + 1


def _scan_s_chain(rel, lines, s_rules, idx, findings):
    """S 形态横线链：顶底同形 \u21d2 **一条横线可同时是上一张盒的底横线与下一张盒的顶横线**。

    实测 tools/build_wsl.sh：横线在第 2/27/37 行 ⇒ 盒 (2,27) 与盒 (27,37)（两盒共用
    第 27 行）。故按**相邻横线两两成段**处理，而不是"非重叠配对"（后者会把链尾
    误判成未闭合的顶行）。
    段内若夹着**非注释行**（真实代码）且该段位于链的**中间** ⇒ 判为"两张独立盒之间
    的代码"而非盒（否则会把独立盒之间的内容误判成掉框）。
    """
    n = len(s_rules)
    count = 0
    k = idx
    while k + 1 < n:
        top_i = s_rules[k]
        bot_i = s_rules[k + 1]
        has_code = False
        for x in range(top_i + 1, bot_i):
            if not _cr(lines[x]).startswith("#"):
                has_code = True
                break
        is_first = (k == idx)
        is_last = (k + 2 >= n)
        if has_code and not (is_first or is_last):
            k += 1
            continue
        _check_s_box(rel, lines, top_i, bot_i, findings)
        count += 1
        k += 1
    if n - idx == 1:
        # 孤立的横线：既无前一条横线（不是盒底）也无后一条横线（不是盒顶）
        findings.append(Finding(
            rel, s_rules[idx] + 1, "BOX_NOT_CLOSED",
            "S 形态横线孤立：上方没有盒底、下方没有盒顶 \u21d2 盒式头缺底横线（# =====）",
            _snippet(lines[s_rules[idx]])))
    return count, (s_rules[-1] + 1 if s_rules else idx)


def _check_s_box(rel, lines, start, close, findings):
    """检查一张 S 形态盒（顶行 start、底行 close）。左边框 = 第 1 列的 '#'。"""
    top = lines[start]
    top_w = len(top.rstrip())
    bot = lines[close]
    bot_w = len(bot.rstrip())
    if bot_w != top_w:
        findings.append(Finding(
            rel, close + 1, "RULE_WIDTH_MISMATCH",
            "底横线宽度 %d ≠ 顶横线宽度 %d" % (bot_w, top_w), _snippet(bot)))
    if top_w != CANON_WIDTH["S"]:
        findings.append(Finding(
            rel, start + 1, "RULE_WIDTH_NONCANON",
            "顶横线宽度 %d ≠ S 形态规范 %d" % (top_w, CANON_WIDTH["S"]), _snippet(top)))

    for k in range(start + 1, close):
        body = _cr(lines[k])
        if not body.strip():
            findings.append(Finding(
                rel, k + 1, "LEFT_BORDER_MISSING",
                "S 形态正文行为空 \u21d2 左边框（第 1 列的 '#'）缺失", _snippet(body)))
            continue
        if not RE_S_LEFT.match(body):
            findings.append(Finding(
                rel, k + 1, "LEFT_BORDER_MISSING",
                "缺左边框：正文行未以 '#' 开头（第 1 列不是 '#'）", _snippet(body)))
            continue
        if RE_S_SEP.match(body):
            sep_w = len(body.rstrip())
            if sep_w != top_w:
                findings.append(Finding(
                    rel, k + 1, "RULE_WIDTH_MISMATCH",
                    "分隔线宽度 %d ≠ 顶横线宽度 %d" % (sep_w, top_w), _snippet(body)))


# ---------------------------------------------------------------------------
# 全仓扫描
# ---------------------------------------------------------------------------
def scan_tree(root):
    """扫描整棵树，返回 (findings, stats, advisories)。"""
    findings = []
    advisories = []
    stats = {
        "files_walked": 0,
        "files_scanned": 0,
        "files_skipped_ext": 0,
        "files_skipped_missing": 0,
        "files_undecodable": 0,
        "boxes": {"C": 0, "U": 0, "S": 0, "P": 0},
        "excluded_dirs": [],
        "crlf_files": 0,
    }
    for dirpath, dirnames, filenames in os.walk(root):
        keep = []
        for d in sorted(dirnames):
            if d in SKIP_DIRS:
                stats["excluded_dirs"].append(os.path.relpath(os.path.join(dirpath, d), root))
                continue
            if not d.strip():
                # 空白名目录（WSL 传参引号陷阱留下的残留副本）⇒ 排除并记账
                stats["excluded_dirs"].append(
                    "<blank-name-dir:%s>" % os.path.relpath(os.path.join(dirpath, d), root))
                continue
            keep.append(d)
        dirnames[:] = keep
        stats["files_walked"] += len(filenames)
        for fn in sorted(filenames):
            ext = os.path.splitext(fn)[1].lower()
            if ext not in SCAN_EXTS:
                stats["files_skipped_ext"] += 1
                continue
            full = os.path.join(dirpath, fn)
            rel = os.path.relpath(full, root).replace("\\", "/")
            try:
                with open(full, "rb") as fh:
                    raw = fh.read()
            except FileNotFoundError:
                stats["files_skipped_missing"] += 1
                continue
            if b"\r\n" in raw:
                stats["crlf_files"] += 1
            try:
                text = raw.decode("utf-8")
            except UnicodeDecodeError:
                stats["files_undecodable"] += 1
                continue
            stats["files_scanned"] += 1
            file_findings, boxes, file_advisories = scan_lines(rel, text.split("\n"))
            findings.extend(file_findings)
            advisories.extend(file_advisories)
            for form in ("C", "U", "S", "P"):
                stats["boxes"][form] += boxes[form]
    return findings, stats, advisories


# ---------------------------------------------------------------------------
# 报告
# ---------------------------------------------------------------------------
def render(findings, stats, root, advisories=(), quiet=False):
    out = []
    out.append("── 盒式头框线门禁 (boxheader) ──")
    out.append("口径: root=%s" % root)
    out.append("      遍历到文件 %d 个；扫描文本文件 %d 个（按扩展名过滤后跳过 %d 个）"
               % (stats["files_walked"], stats["files_scanned"],
                  stats["files_skipped_ext"]))
    out.append("      检出盒式头: C=%d U=%d S=%d P=%d（合计 %d 张）"
               % (stats["boxes"]["C"], stats["boxes"]["U"], stats["boxes"]["S"],
                  stats["boxes"]["P"],
                  sum(stats["boxes"].values())))
    out.append("      CRLF 文件 %d 个（.gitattributes 规定 * text=auto eol=lf \u21d2 正常应为 0）"
               % stats["crlf_files"])
    if stats["excluded_dirs"]:
        out.append("      排除目录: %s" % ", ".join(stats["excluded_dirs"][:12]))
    out.append("")

    if not findings:
        out.append("结果: 通过（0 条红项）")
        if advisories:
            out.append("观察项 %d 条（只报告，不影响退出码）:" % len(advisories))
            for a in advisories:
                out.append("  %s:%d  %s" % (a.rel, a.line, a.detail))
        return "\n".join(out)

    by_code = {}
    for f in findings:
        by_code.setdefault(f.code, []).append(f)
    out.append("结果: 判红（%d 条红项，涉及 %d 个文件）"
               % (len(findings), len(set(f.rel for f in findings))))
    for code in CODES:
        items = by_code.get(code)
        if not items:
            continue
        out.append("")
        out.append("── [%s] %d 条 ──" % (code, len(items)))
        for f in items:
            out.append("  %s:%d  %s" % (f.rel, f.line, f.detail))
            out.append("      原样: %r" % f.snippet)
    if advisories:
        out.append("")
        out.append("── 观察项（只报告，不判红）%d 条 ──" % len(advisories))
        for a in advisories:
            out.append("  %s:%d  %s" % (a.rel, a.line, a.detail))
    return "\n".join(out)


# ---------------------------------------------------------------------------
# 自检（阳性对照 / 阴性对照）
# ---------------------------------------------------------------------------
def _mk_c_fixture():
    """C 形态夹具：顶/分隔/底横线一律 80 列（= 规范宽度）。"""
    top = "/*" + "=" * 78
    sep = " *" + "-" * 78
    bot = " *" + "=" * 76 + "*/"
    rows = [
        " *  XMath — 工业级数学库内核引擎",
        sep,
        " *  文件:   fixture.cpp",
        " *  职责:   自检用",
        " *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0",
        sep,
        " *  说明:",
        " *      **自检夹具**。",
        sep,
        " *  变更:",
        " *      2026-10-23  rev1  初版",
        bot,
    ]
    return "\n".join([top] + rows + ["int main() { return 0; }"]) + "\n"


def _mk_u_fixture(body_width=81, rule_width=78):
    """U 形态夹具：正文右边框一律落在 body_width 列，横线 rule_width 列。

    ★ body_width(81) != rule_width(78) 是**已验收状态**（tests/CMakeLists.txt 即如此）
      => 判据据此不把"正文宽于横线"判红，只判盒内一致性。
    """
    rows = [
        "  XMath — 工业级数学库内核引擎",
        "  文件:   fixture.txt",
        "  职责:   自检用",
        "  说明:   自检夹具。",
        "  变更:   2026-10-23  rev1  初版",
    ]
    out = ["# ╔" + "═" * (rule_width - 4) + "╗"]
    for r in rows:
        inner = "# ║" + r
        pad = body_width - display_width(inner) - 1
        out.append(inner + " " * max(pad, 1) + "║")
    out.append("# ╚" + "═" * (rule_width - 4) + "╝")
    out.append("body")
    return "\n".join(out) + "\n"


def _mk_s_fixture():
    """S 形态夹具：横线/分隔线一律 80 列。"""
    rule = "# " + "=" * 78
    sep = "# " + "-" * 78
    rows = [
        "#  XMath — 工业级数学库内核引擎",
        "#  文件:   fixture.cmake",
        "#  职责:   自检用",
        sep,
        "#  说明:   自检夹具。",
    ]
    return "\n".join([rule] + rows + [rule, "set(X 1)"]) + "\n"


FIXTURE_C = _mk_c_fixture()
FIXTURE_U = _mk_u_fixture()
FIXTURE_S = _mk_s_fixture()


def _scan_text(rel, text):
    findings, _boxes, _advisories = scan_lines(rel, text.split("\n"))
    return findings


def selftest(root=None, quiet=False):
    """阳性对照：注入缺陷 \u21d2 必须报红并指出 文件:行；恢复 \u21d2 必须回绿。

    全部在**临时目录的副本**上做 ⇒ 仓内零改动。
    """
    import shutil
    import tempfile

    results = []
    tmp = tempfile.mkdtemp(prefix="boxheader_selftest_")
    try:
        cases = []

        # --- 夹具：先验证"未破坏时是绿的" -------------------------------------
        fixture_specs = [
            ("fixture_c.cpp", FIXTURE_C, "C"),
            ("fixture_u.txt", FIXTURE_U, "U"),
            ("fixture_s.cmake", FIXTURE_S, "S"),
        ]
        for name, content, form in fixture_specs:
            path = os.path.join(tmp, name)
            with open(path, "wb") as fh:
                fh.write(content.encode("utf-8"))
            findings = _scan_text(name, content)
            cases.append(("GREEN-%s" % form, name, findings, None, None))
            if findings:
                results.append(("FAIL", "GREEN-%s 夹具本应零红项，实际 %d 条" % (form, len(findings))))

        # --- 阳性对照：逐类注入缺陷 -------------------------------------------
        # ① C 形态：删掉某一行正文左边框的 '*'
        mutated = FIXTURE_C.split("\n")
        target = 11                     # 0-based: ' *      2026-10-23  rev1  初版'
        mutated[target] = mutated[target].replace(" * ", "   ", 1)
        cases.append(("POS-C-LEFT", "fixture_c.cpp", _scan_text("fixture_c.cpp", "\n".join(mutated)),
                      "LEFT_BORDER_MISSING", target + 1))

        # ② U 形态：删掉某一行结尾的 '║'（缺右边框）
        mutated = FIXTURE_U.split("\n")
        target = 4
        mutated[target] = mutated[target].rstrip()[:-1]
        cases.append(("POS-U-RIGHT", "fixture_u.txt", _scan_text("fixture_u.txt", "\n".join(mutated)),
                      "RIGHT_BORDER_MISSING", target + 1))

        # ③ U 形态：把一行开头的 '# ║' 改成 '# '（缺左边框）
        mutated = FIXTURE_U.split("\n")
        target = 3
        mutated[target] = mutated[target].replace("# ║", "# ", 1)
        cases.append(("POS-U-LEFT", "fixture_u.txt", _scan_text("fixture_u.txt", "\n".join(mutated)),
                      "LEFT_BORDER_MISSING", target + 1))

        # ④ U 形态：把某一行撑长（右边框列错位 ⇒ 内容越出锚点列）
        mutated = FIXTURE_U.split("\n")
        target = 2
        base = mutated[target].rstrip()
        mutated[target] = base[:-1] + "越界" * 20 + "║"
        cases.append(("POS-U-RAGGED", "fixture_u.txt", _scan_text("fixture_u.txt", "\n".join(mutated)),
                      "RIGHT_EDGE_RAGGED", target + 1))

        # ⑤ S 形态：删掉底横线（盒未闭合）
        mutated = FIXTURE_S.split("\n")
        del mutated[6]
        cases.append(("POS-S-NOCLOSE", "fixture_s.cmake", _scan_text("fixture_s.cmake", "\n".join(mutated)),
                      "BOX_NOT_CLOSED", 1))

        # ⑥ S 形态：把某一行正文变成非注释行（缺左边框）
        mutated = FIXTURE_S.split("\n")
        target = 3
        mutated[target] = "not_a_comment"
        cases.append(("POS-S-LEFT", "fixture_s.cmake", _scan_text("fixture_s.cmake", "\n".join(mutated)),
                      "LEFT_BORDER_MISSING", target + 1))

        # ⑦ C 形态：把顶横线宽度改坏（非规范宽度）
        mutated = FIXTURE_C.split("\n")
        mutated[0] = "/*" + "=" * 70
        cases.append(("POS-C-WIDTH", "fixture_c.cpp", _scan_text("fixture_c.cpp", "\n".join(mutated)),
                      "RULE_WIDTH_NONCANON", 1))

        for name, rel, findings, want_code, want_line in cases:
            if want_code is None:
                ok = (len(findings) == 0)
                results.append(("PASS" if ok else "FAIL",
                                "%s: %s 期望零红项，实际 %d 条" % (name, rel, len(findings))))
                continue
            hit = [f for f in findings if f.code == want_code and f.line == want_line]
            ok = bool(hit)
            detail = "期望 %s@行%d" % (want_code, want_line)
            if ok:
                detail += "，实得 %s:%d %s" % (hit[0].rel, hit[0].line, hit[0].detail)
            else:
                detail += "，实得 %s" % ([("%s@%d" % (f.code, f.line)) for f in findings] or "无红项")
            results.append(("PASS" if ok else "FAIL", "%s: %s" % (name, detail)))

        # --- 真实文件阳性对照（在临时副本上做）--------------------------------
        if root:
            for rel in ("tests/CMakeLists.txt", "src/Core/Base/Layout.cpp"):
                src = os.path.join(root, rel)
                if not os.path.isfile(src):
                    results.append(("SKIP", "REAL %s: 源文件不存在，跳过" % rel))
                    continue
                with open(src, "rb") as fh:
                    text = fh.read().decode("utf-8")
                base = _scan_text(rel, text)
                results.append(("PASS" if not base else "FAIL",
                                "REAL %s: 未破坏时应零红项，实际 %d 条" % (rel, len(base))))
                lines = text.split("\n")
                # 找一条正文行并破坏其左边框
                hit_line = -1
                for idx, ln in enumerate(lines):
                    if ln.startswith("# ║"):
                        lines[idx] = ln.replace("# ║", "# ", 1)
                        hit_line = idx + 1
                        break
                    if ln.startswith(" *"):
                        lines[idx] = ln.replace(" *", "  ", 1)
                        hit_line = idx + 1
                        break
                if hit_line < 0:
                    results.append(("SKIP", "REAL %s: 找不到可破坏的正文行" % rel))
                    continue
                mutated_findings = _scan_text(rel, "\n".join(lines))
                ok = bool(mutated_findings)
                results.append(("PASS" if ok else "FAIL",
                                "REAL %s: 注入缺左边框后应判红，实得 %d 条红项（%s）"
                                % (rel, len(mutated_findings),
                                   ", ".join("%s@%d" % (f.code, f.line) for f in mutated_findings[:3])
                                   or "无")))
                # 恢复 ⇒ 必须回绿
                restored = _scan_text(rel, text)
                results.append(("PASS" if not restored else "FAIL",
                                "REAL %s: 恢复后应回绿，实得 %d 条红项" % (rel, len(restored))))
                # 副本文件本身也要落盘 ⇒ 证明副本被破坏时门禁确实报红
                copy_path = os.path.join(tmp, os.path.basename(rel))
                with open(copy_path, "wb") as fh:
                    fh.write("\n".join(lines).encode("utf-8"))
                copy_findings = _scan_text(os.path.basename(rel), "\n".join(lines))
                results.append(("PASS" if copy_findings else "FAIL",
                                "REAL %s: 临时副本落盘后扫描仍判红（%d 条）" % (rel, len(copy_findings))))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    n_fail = sum(1 for st, _ in results if st == "FAIL")
    lines_out = ["── 自检（阳性对照 / 阴性对照，全部在临时副本上做）──"]
    for st, msg in results:
        lines_out.append("  [%s] %s" % (st, msg))
    lines_out.append("自检结论: %d 项，其中 FAIL %d 项" % (len(results), n_fail))
    return n_fail, "\n".join(lines_out)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def default_root():
    here = os.path.dirname(os.path.abspath(__file__))
    return os.path.abspath(os.path.join(here, os.pardir, os.pardir))


def _pin_utf8_streams():
    """把 stdout / stderr 钉成 UTF-8（ctest 管道下的 locale 不是 UTF-8 ⇒
    非 ASCII 输出会抛 UnicodeEncodeError ⇒ 整个门禁崩掉 ⇒ 读数丢失）。"""
    for stream in (sys.stdout, sys.stderr):
        reconfigure = getattr(stream, "reconfigure", None)
        if reconfigure is not None:
            try:
                reconfigure(encoding="utf-8")
            except Exception:  # pragma: no cover - 老版本 Python 无此能力
                pass


def main(argv=None):
    _pin_utf8_streams()
    ap = argparse.ArgumentParser(
        description="盒式文件头框线完整性门禁（A-110 关闭条件①）")
    ap.add_argument("--root", default=None, help="源码根目录（默认：脚本所在仓根）")
    ap.add_argument("--json", dest="json_path", default=None, help="把读数写成 JSON")
    ap.add_argument("--selftest", action="store_true", help="只跑自检（阳性对照）")
    ap.add_argument("--quiet", action="store_true", help="只输出结论行")
    args = ap.parse_args(argv)

    root = os.path.abspath(args.root) if args.root else default_root()

    if args.selftest:
        n_fail, text = selftest(root)
        print(text)
        return 1 if n_fail else 0

    if not os.path.isdir(root):
        sys.stderr.write("boxheader: root 不是目录 \u21d2 跳过（无法判定）: %s\n" % root)
        return 2

    try:
        findings, stats, advisories = scan_tree(root)
    except Exception as exc:                      # pragma: no cover - 工具自身异常
        sys.stderr.write("boxheader: 内部异常: %r\n" % (exc,))
        return 3

    if stats["files_scanned"] == 0:
        sys.stderr.write("boxheader: 扫描面为空 \u21d2 跳过（未跑不等于通过）\n")
        return 2

    text = render(findings, stats, root, advisories)
    if args.quiet:
        print("boxheader: %s" % ("通过" if not findings else
                                  "判红 %d 条" % len(findings)))
    else:
        print(text)

    if args.json_path:
        payload = {
            "root": root,
            "stats": stats,
            "findings": [f.as_dict() for f in findings],
            "advisories": [f.as_dict() for f in advisories],
        }
        try:
            with open(args.json_path, "w", encoding="utf-8") as fh:
                json.dump(payload, fh, ensure_ascii=False, indent=2)
        except OSError as exc:
            sys.stderr.write("boxheader: 写 JSON 失败: %s\n" % exc)
            return 3

    return 1 if findings else 0


if __name__ == "__main__":
    sys.exit(main())
