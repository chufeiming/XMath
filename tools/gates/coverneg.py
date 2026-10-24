#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/coverneg.py
模块:   门禁 G8（覆盖）/ 公共入口负路径覆盖
职责:   公共 XmStatus 入口在 tests/ 语料里的**零覆盖**判红；"出现过但无期望失败码断言"列为灰项只报
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **为什么要有这道门禁（28 篇 D-85）**：W-V1 审计的 J9 用的是**代理指标**
   ——「公共入口名在测试语料里是否出现」。这个指标能**证成**「零出现 ⇒ 一定
   没有断言锚」，但**不能**证成「出现过 ⇒ 一定有负路径断言」。⇒ J9 的 29 条
   （零出现）是**确证的缺陷**，其余 425 条属**未穷尽核验**（该轮 S-05）。
   ⇒ 本门禁把这件事拆成**两层**判据，让机器能判的那一半判红、不能判的那一半
   只报灰项，**不把"判不出来"说成"没问题"，也不把"没查过"说成"查过了"**。

   **层 1（判红）**：公共入口在 tests/ 全树**零出现** ⇒ 确定零断言锚 ⇒ 判红。
   这是**单向可证**的结论：名字都没出现过 ⇒ 不可能有调用点 ⇒ 不可能有断言。

   **层 2（只报不红）**：入口**出现过** ⇒ 定位它的**调用点所在 TU** ⇒ 该 TU
   里有没有**期望失败码的断言** ⇒ 没有 ⇒ 列为**灰项**。灰项**必须逐条人工判读**
   才可定性（TU 里那条失败码断言可能针对的是**别的**入口）⇒ ⇒ **灰项不是缺陷
   数**，本门禁的报表与 JSON 里一律不把它表述成"缺陷"，也**不因它判红**。

   **默认只报不红的部分**：层 2 的灰项默认**不判红**（与 retvallist 的
   `--bidir` 同策略：反向判据默认关闭，存量缺口清零后再翻为默认，属受审计变更）。
   `--report-only` / `--no-red` 开关把**层 1 也降级为只报**（默认行为恒为
   「层 1 判红 + 层 2 只报」）。
   ★ **开关名必须与字面一致**（rev2 裁定）：原名 `--strict` 的行为是
   「只报不红」⇒ **字面（严格）与行为（宽松）相反** ⇒ 按字面直觉加它
   反而使门禁变松 ⇒ 已改名 `--report-only`（`--no-red` 保留为同义别名）。

   **口径单一真值源**：公共入口集合取自 tools/gates/ghostapi.py 的导出面抽取器
   （与 ghostapi / retvallist / plancheck 同一份解析器，不另写第三套）；状态码
   集合取自 tools/gates/retvallist.py 的自动导出（不写死清单）。⇒ 本门禁
   **不新增任何解析口径**，只新增一条**判据**。
依赖:   Python 3.8+（仅标准库 argparse/json/os/re/shutil/sys/tempfile）
        + 同仓 tools/gates/ghostapi.py（公共声明抽取器的单一真值源）
        + 同仓 tools/gates/retvallist.py（状态码集合的单一真值源）
导出:   CLI：coverneg.py --root <源码根> [--selftest] [--negative-proof]
        [--report-only|--no-red] [--json <路径>] [--max-list N]
不变量: 1) 退出码 0=通过 / 1=判红 / 2=跳过（**未跑不等于通过**）/ 3=判据失效；
        2) 层 1（零出现）判红，层 2（灰项）**只报不红**；
        3) 灰项**不是缺陷数**，报表与 JSON 都不得把它表述成缺陷；
        4) 本门禁**只读**仓库文件，不写、不改、不删任何被扫文件（沙箱副本只落
           临时目录，临时目录由 TMPDIR 决定）；
        5) `--selftest` 必须同时含**阳性 / 阴性 / 保守**三组对照，缺一即失败；
        6) 本门禁的存在**不得改变任何既有门禁的读数**（只读、不改共享文件）。
线程:   单线程（离线工具）
变更:
   2026-10-24  rev2  ★ **开关 `--strict` 改名 `--report-only`**（负责人裁定）：
                         原名的**字面（严格）与行为（只报不红）相反** ⇒ 未来
                         按字面直觉加 `--strict` 期望「更严」⇒ 实际门禁变松 ⇒
                         长期陷阱 ⇒ 改名。① 标识符 `strict` → `report_only`
                         （参数名 / 局部名 / **JSON 键 `strict` → `report_only`**）；
                         ② `--no-red` 保留为**同义别名**（语义一致 ⇒ 无歧义）；
                         ③ 判据语义、退出码、自证组**一字未改**。
   2026-10-24  rev1  初版（28 篇 D-85：层 1 零覆盖判红 + 层 2 灰项只报；
                         三组自证对照 + 副本沙箱负向自证）。
==============================================================================*/
"""

import argparse
import json
import os
import re
import shutil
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
    from gates import ghostapi   # noqa: E402  (公共声明抽取器的单一真值源)
except ImportError as _exc:      # pragma: no cover - 工具自身损坏
    print("ERROR: 读不到 tools/gates/ghostapi.py（%s）——本门禁依赖它抽公共声明"
          % _exc)
    sys.exit(3)

try:
    from gates import retvallist  # noqa: E402  (状态码集合的单一真值源)
except ImportError as _exc:       # pragma: no cover - 工具自身损坏
    print("ERROR: 读不到 tools/gates/retvallist.py（%s）——本门禁依赖它导出状态码集合"
          % _exc)
    sys.exit(3)


# ── 退出码（与 tools/README.md §2 的统一语义一致）────────────────────────────
EXIT_PASS = 0
EXIT_FAIL = 1
EXIT_SKIP = 2
EXIT_USAGE = 3

# ── 扫描面（相对仓库根，正斜杠）────────────────────────────────────────────
PUBLIC_REL = "include/XMath"
TEST_REL = "tests"
HDR_EXTS = (".h", ".hpp", ".hh")
TU_EXTS = (".cpp", ".cc", ".cxx")
TEST_EXTS = (".cpp", ".cc", ".cxx", ".h", ".hpp", ".hh")

# 公共面里"返回状态码"的类型名（状态码一律是这个类型）。
STATUS_TYPENAME = "XmStatus"
# 唯一功码（22 篇/Core/Status.h 不变量：0 == XM_OK）。
SUCCESS_CODE = "XM_OK"

# 报表里逐条打印的条数上限（完整清单用 --json 取）。
DEFAULT_MAX_LIST = 60


# ── 正则 ───────────────────────────────────────────────────────────────────

# 标识符词元（用于语料索引：一次扫描抽出全部标识符，再按名字反查文件集）。
RE_IDENT = re.compile(r"[A-Za-z_]\w*")
# 期望码实参所在位置（实参序号，从 0 起）：Status(got, expect, what) => 1；
# StatusT(tag, t, got, expect) => 3。**本门禁不依赖这个序号**（包装助手的
# 序号随助手而变）⇒ 仅作文档留存。
EXPECT_ARG_INDEX = {"Status": 1, "StatusT": 3}

# 断言型调用的被调名：含 Status / Check / Expect / Assert / Require /
# Near / Rel / Ulp / Cert 之一即可（**含**不是**等于** ⇒ 局部包装助手
# `CheckStatus` / `CheckExact` 同样被认作断言型调用）。
_ASSERT_NAME = (r"(?:[A-Za-z_]\w*)?"
                r"(?:Status|Check|Expect|Assert|Require|Near|Rel|Ulp|Cert)"
                r"[A-Za-z0-9_]*")
RE_ASSERT_CALL = re.compile(r"(?<![A-Za-z0-9_])(%s)\s*\(" % _ASSERT_NAME)
# 实参里的状态码字面量。
RE_XM_CODE = re.compile(r"(?<![A-Za-z0-9_])XM_[A-Z0-9_]+")


# ── 数据模型 ───────────────────────────────────────────────────────────────

class Entry(NamedTuple):
    """一个公共入口（公共头 extern "C" 块内声明、返回 XmStatus 的自由函数）。"""

    name: str                   # 入口名
    header: str                 # 仓库相对路径（主声明处）
    line: int                   # 声明行号（1 基）
    module: str                 # 所属模块（include/XMath/<Mod> 的 <Mod>）


class Layer1Red(NamedTuple):
    """一条层 1 判红：公共入口在 tests/ 全树零出现 ⇒ 确定零断言锚。"""

    entry: Entry
    reason: str


class GrayItem(NamedTuple):
    """一条层 2 灰项：出现过，但调用点所在 TU 里没有期望失败码的断言。"""

    entry: Entry
    tus: Tuple[str, ...]
    reason: str


class Skipped(NamedTuple):
    """一条跳过项：出现过，但定位不到调用点所在 TU（保守，不判红、不进灰项）。"""

    entry: Entry
    where: Tuple[str, ...]
    reason: str


class Report(NamedTuple):
    """一次判据运行的全部读数。"""

    entries_total: int
    headers_total: int
    modules_total: int
    tus_total: int
    test_files_total: int
    tus_with_failure_assert: int
    failure_asserts_total: int
    status_codes: Tuple[str, ...]
    failure_codes: Tuple[str, ...]
    zero: List[Layer1Red]
    gray: List[GrayItem]
    skipped: List[Skipped]
    covered: int


# ── 通用工具 ───────────────────────────────────────────────────────────────

def read_text(path: str) -> str:
    """读文件（UTF-8，坏字节替换）。门禁不因编码问题崩掉。"""
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            return f.read()
    except FileNotFoundError:
        return ""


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


def module_of(rel: str) -> str:
    """公共头所属模块：`include/XMath/<Mod>/...` -> `<Mod>`。"""
    parts = rel.replace("\\", "/").split("/")
    if len(parts) >= 3 and parts[0] == "include" and parts[1] == "XMath":
        return parts[2]
    return "XMath"



# ── ① 公共入口集合 ─────────────────────────────────────────────────────────

def _return_type_of(code: str, name: str, decl_line: int) -> str:
    """取声明的返回类型**最后一个词**（如 XmStatus）；取不到返回空串。

    口径与 retvallist 同源（同一个表达式），不另写一份。
    """
    pattern = re.compile(r"(?<![\w:.>~])%s[ \t]*\(" % re.escape(name))
    for m in pattern.finditer(code):
        if code.count("\n", 0, m.start()) + 1 != decl_line:
            continue
        text = ghostapi.type_text_before(code, m.start())
        toks = re.findall(r"[A-Za-z_]\w*", text)
        return toks[-1] if toks else ""
    return ""


def discover_entries(root: str) -> Tuple[Dict[str, Entry], int]:
    """抽公共头里"返回 XmStatus 的导出自由函数"。

    返回 (入口名 -> Entry, 公共头总数)。

    **口径**：用 ghostapi 的导出面抽取器（extern "C" 块内的公开自由函数原型），
    再按返回类型筛出 XmStatus。头内 inline 定义与函数指针形态由抽取器本身排除。
    同名入口只记**首次声明处**（多处声明算同一个入口）。
    """
    entries: Dict[str, Entry] = {}
    n_headers = 0
    for rel, full in list_files(root, PUBLIC_REL, HDR_EXTS):
        n_headers += 1
        raw = read_text(full)
        cm = ghostapi.mask_comments(raw)
        code = ghostapi.mask_strings(cm)
        spans = ghostapi.extern_c_spans(cm)
        exports, _outside, _inline = ghostapi.scan_header(code, spans)
        for (name, _args, decl_line) in exports:
            if name in entries:
                continue
            if _return_type_of(code, name, decl_line) != STATUS_TYPENAME:
                continue
            entries[name] = Entry(name, rel, decl_line, module_of(rel))
    return entries, n_headers


# ── ② 测试语料与"期望失败码的断言" ────────────────────────────────────────

def detect_failure_assertions(code: str,
                              failure_codes: FrozenSet[str]) -> List[Tuple[str, str, int]]:
    """找出该 TU 里的**期望失败码的断言**。

    返回 [(断言形态, 期望码, 行号)]。

    **口径（不限写法，只要"这次调用期望某个失败码"）**：
      一次**断言型调用**（被调名含 Status / Check / Expect / Assert / Require /
      Near / Rel / Ulp / Cert 之一）的**实参里出现且只出现一个不同的失败码**，
      即算一条「期望失败码的断言」。这一条判据同时覆盖仓内的全部写法：
        ① `Status(got, XM_BAD_PARAM, what)`（21 篇 §3.1 的规范写法）；
        ② `Check(st == XM_BAD_PARAM, what)`（比较式写法）；
        ③ `CheckStatus(c, XmFoo(...), XM_BAD_PARAM, what)`（**文件内的局部包装
           助手**——仓内实测存在，且它是"期望码写在第几个实参"随助手而变的那类；
           本口径不依赖实参序号 ⇒ 包装助手不会造成漏检）。
    失败码必须是**已知失败码**（状态码集合去掉 XM_OK）⇒ 「期望 XM_OK」的正路径
    断言**不算**失败码断言（它证明不了负路径被钉住）。

    **"只出现一个不同的失败码"这条限制的作用**：排除"码与码的区分性检查"
    （如 `XM_SPARSE_FILL_LIMIT != XM_BAD_PARAM` —— 它不期望任何调用返回失败码）
    ⇒ 这类实参里有两个失败码 ⇒ 不计。

    **为什么按 TU 判定而不是按入口判定**：一条失败码断言到底在钉哪个入口，
    静态不可判定（同一个 TU 里可能有几十条断言）⇒ ⇒ 这正是层 2 只能给**灰项**
    的根本原因（灰项必须逐条人工判读）。
    """
    hits: List[Tuple[str, str, int]] = []
    for m in RE_ASSERT_CALL.finditer(code):
        name = m.group(1)
        open_idx = m.end() - 1
        close = ghostapi.match_paren(code, open_idx)
        if close is None:
            continue
        args_text = code[open_idx + 1:close]
        found = set()
        for tok in RE_XM_CODE.findall(args_text):
            if tok in failure_codes:
                found.add(tok)
        if len(found) != 1:
            continue
        lineno = code.count("\n", 0, m.start()) + 1
        hits.append((name, sorted(found)[0], lineno))
    return hits


def collect_corpus(root: str) -> Tuple[Dict[str, str], List[str], List[str]]:
    """读测试语料。

    返回 (相对路径 -> 掩掉注释与字符串后的代码, TU 清单, 全部测试源文件清单)。

    **为什么掩掉注释与字符串**：注释里提到一个入口名**不是**断言锚；字符串里
    写出入口名也不是调用。掩掉之后「出现过」才等价于「代码里真的出现了这个
    标识符」。⇒ 层 1 的"零出现"是**单向可证**的结论。
    """
    masked: Dict[str, str] = {}
    tus: List[str] = []
    for rel, full in list_files(root, TEST_REL, TEST_EXTS):
        raw = read_text(full)
        masked[rel] = ghostapi.mask_strings(ghostapi.mask_comments(raw))
        if rel.endswith(TU_EXTS):
            tus.append(rel)
    return masked, tus, sorted(masked.keys())


def index_tokens(masked: Dict[str, str]) -> Dict[str, Set[str]]:
    """语料索引：标识符 -> 出现它的文件集合（一次扫描，供全部入口反查）。

    **整词口径**：token 是完整的标识符（`XmFoo_Bar` 与 `XmFoo_BarExtra` 是两个
    token）⇒ 不会出现"名字是另一个名字的前缀"造成的假出现。
    """
    index: Dict[str, Set[str]] = {}
    for rel, code in masked.items():
        for tok in set(RE_IDENT.findall(code)):
            index.setdefault(tok, set()).add(rel)
    return index


# ── ③ 判据主流程 ───────────────────────────────────────────────────────────

def run_criterion(root: str) -> Report:
    """跑一遍判据，返回全部读数（层 1 红项 / 层 2 灰项 / 跳过项）。"""
    codes, _where = retvallist.discover_status_codes(root)
    failure_codes = frozenset(codes) - {SUCCESS_CODE}
    entries, n_headers = discover_entries(root)
    masked, tus, all_files = collect_corpus(root)

    fail_hits: Dict[str, List[Tuple[str, str, int]]] = {}
    for rel in tus:
        fail_hits[rel] = detect_failure_assertions(masked[rel], failure_codes)

    index = index_tokens(masked)
    zero: List[Layer1Red] = []
    gray: List[GrayItem] = []
    skipped: List[Skipped] = []
    covered = 0
    for name in sorted(entries):
        entry = entries[name]
        hits = tuple(sorted(index.get(name, ())))
        if not hits:
            zero.append(Layer1Red(
                entry,
                "在 tests/ 全树的 %d 个源文件里**零出现**（整词标识符，注释与字符串已掩掉）"
                "⇒ 确定没有断言锚（单向可证）" % len(all_files)))
            continue
        call_tus = tuple(h for h in hits if h.endswith(TU_EXTS))
        if not call_tus:
            skipped.append(Skipped(
                entry,
                hits,
                "只在非 TU 文件里出现（%s），定位不到调用点所在 TU ⇒ 保守跳过，"
                "不判红也不进灰项" % "、".join(hits[:3])))
            continue
        if any(fail_hits.get(t) for t in call_tus):
            covered += 1
            continue
        gray.append(GrayItem(
            entry,
            call_tus,
            "调用点所在 TU（%s）里没有**期望失败码的断言**（该 TU 的失败码断言可能"
            "针对的是别的入口）⇒ 灰项，**待人工判读**，不是缺陷计数"
            % "、".join(call_tus[:3])))

    return Report(
        entries_total=len(entries),
        headers_total=n_headers,
        modules_total=len(set(e.module for e in entries.values())),
        tus_total=len(tus),
        test_files_total=len(all_files),
        tus_with_failure_assert=sum(1 for v in fail_hits.values() if v),
        failure_asserts_total=sum(len(v) for v in fail_hits.values()),
        status_codes=tuple(sorted(codes)),
        failure_codes=tuple(sorted(failure_codes)),
        zero=zero,
        gray=gray,
        skipped=skipped,
        covered=covered,
    )


def decide_exit(rep: Report, report_only: bool) -> int:
    """判据的退出码。

    **默认**（report_only=False）：层 1 有红项 ⇒ 判红；层 2 灰项**永不**判红。
    **report_only=True**：层 1 也降级为只报 ⇒ 只剩"扫描面为空"才给非 0。
    """
    if rep.entries_total == 0:
        return EXIT_SKIP
    if rep.tus_total == 0:
        return EXIT_SKIP
    if rep.zero and not report_only:
        return EXIT_FAIL
    return EXIT_PASS


# ── 报表 ───────────────────────────────────────────────────────────────────

def format_report(rep: Report, max_list: int, report_only: bool) -> str:
    lines: List[str] = []
    lines.append("coverneg: 公共入口负路径覆盖（层 1 零覆盖判红 + 层 2 灰项只报；28 篇 D-85）")
    lines.append("  扫描面：公共头 %d 个｜XmStatus 公共入口 %d 个（%d 个模块）"
                 % (rep.headers_total, rep.entries_total, rep.modules_total))
    lines.append("  测试语料：TU %d 个｜全部测试源文件 %d 个｜含期望失败码断言的 TU %d 个"
                 "｜期望失败码断言 %d 条"
                 % (rep.tus_total, rep.test_files_total, rep.tus_with_failure_assert,
                    rep.failure_asserts_total))
    lines.append("  状态码：%d 个（失败码 %d 个 = 全部状态码去掉 %s；非 %s 的成功路径断言"
                 "**不算**失败码断言）"
                 % (len(rep.status_codes), len(rep.failure_codes), SUCCESS_CODE, SUCCESS_CODE))
    lines.append("  判定：层 1 零覆盖 **%d 条**（判红）｜层 2 灰项 **%d 条**（**只报不红；"
                 "灰项不是缺陷数**）｜层 2 已覆盖 %d 条｜无法定位调用点而跳过 %d 条"
                 % (len(rep.zero), len(rep.gray), rep.covered, len(rep.skipped)))
    if report_only:
        lines.append("  ★ 开关：--report-only 生效 ⇒ **层 1 也只报不红**（默认行为是层 1 判红）")
    if rep.zero:
        lines.append("  层 1 红项（公共入口在 tests/ 全树零出现 ⇒ 确定零断言锚）：")
        for item in rep.zero[:max_list]:
            e = item.entry
            lines.append("    %s:%d  %s  —— %s" % (e.header, e.line, e.name, item.reason))
        if len(rep.zero) > max_list:
            lines.append("    …… 另有 %d 条（--max-list 调整打印条数）"
                         % (len(rep.zero) - max_list))
    else:
        lines.append("  层 1 红项：无")
    if rep.gray:
        lines.append("  层 2 灰项（**待人工判读，不是缺陷**）：")
        for item in rep.gray[:max_list]:
            e = item.entry
            lines.append("    %s:%d  %s  —— %s" % (e.header, e.line, e.name, item.reason))
        if len(rep.gray) > max_list:
            lines.append("    …… 另有 %d 条（--max-list 调整打印条数）"
                         % (len(rep.gray) - max_list))
    else:
        lines.append("  层 2 灰项：无")
    if rep.skipped:
        lines.append("  跳过项（**定位不到调用点，保守不判红**）：")
        for item in rep.skipped[:max_list]:
            e = item.entry
            lines.append("    %s:%d  %s  —— %s" % (e.header, e.line, e.name, item.reason))
        if len(rep.skipped) > max_list:
            lines.append("    …… 另有 %d 条（--max-list 调整打印条数）"
                         % (len(rep.skipped) - max_list))
    else:
        lines.append("  跳过项：无")
    return "\n".join(lines)


def report_to_json(rep: Report, report_only: bool) -> str:
    data = {
        "entries_total": rep.entries_total,
        "headers_total": rep.headers_total,
        "modules_total": rep.modules_total,
        "tus_total": rep.tus_total,
        "test_files_total": rep.test_files_total,
        "tus_with_failure_assert": rep.tus_with_failure_assert,
        "failure_asserts_total": rep.failure_asserts_total,
        "status_codes": list(rep.status_codes),
        "failure_codes": list(rep.failure_codes),
        "layer1_zero": [{"name": z.entry.name, "header": z.entry.header,
                         "line": z.entry.line, "module": z.entry.module,
                         "reason": z.reason} for z in rep.zero],
        "layer2_gray": [{"name": g.entry.name, "header": g.entry.header,
                         "line": g.entry.line, "module": g.entry.module,
                         "tus": list(g.tus), "reason": g.reason} for g in rep.gray],
        "layer2_skipped": [{"name": s.entry.name, "header": s.entry.header,
                            "line": s.entry.line, "module": s.entry.module,
                            "where": list(s.where), "reason": s.reason}
                           for s in rep.skipped],
        "layer2_covered": rep.covered,
        "report_only": report_only,
        "exit_code": decide_exit(rep, report_only),
        "note": "layer2_gray 是灰项，不是缺陷数；须逐条人工判读后才可定性。",
    }
    return json.dumps(data, ensure_ascii=False, indent=2, sort_keys=True)


# ── 自测（阳性 / 阴性 / 保守 三组对照）─────────────────────────────────────

_FIXTURE_STATUS = """\
#ifndef XMATH_CORE_STATUS_H
#define XMATH_CORE_STATUS_H
#define XM_STATUS_CAST(x) ((int32_t)(x))
#define XM_MAKE_STATUS(seg, no) \\
    (XM_STATUS_CAST(((XM_STATUS_CAST(seg)) << 16) | (XM_STATUS_CAST(no) & 0xFFFF)))
#define XM_OK                (XM_STATUS_CAST(0))
#define XM_BAD_PARAM         XM_MAKE_STATUS(0, 1)
#endif
"""

_FIXTURE_PROBE_HDR = """\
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
 */
XmStatus XmCore_Probe(int32_t x);
/**
 * @brief 零出现探针。[STABLE]
 * @param[in] x 输入。
 * @return XmStatus 成功返回 XM_OK。
 */
XmStatus XmCore_Unused(int32_t x);
#ifdef __cplusplus
}
#endif
#endif
"""

_FIXTURE_POSITIVE_HDR = """\
#ifndef XMATH_CORE_POSITIVE_H
#define XMATH_CORE_POSITIVE_H
#include "XMath/Core/Status.h"
#ifdef __cplusplus
extern "C" {
#endif
/**
 * @brief 只有正路径断言的探针。[STABLE]
 * @param[in] x 输入。
 * @return XmStatus 成功返回 XM_OK。
 */
XmStatus XmCore_PositiveOnly(int32_t x);
#ifdef __cplusplus
}
#endif
#endif
"""

_FIXTURE_HEADERONLY_HDR = """\
#ifndef XMATH_CORE_HEADERONLY_H
#define XMATH_CORE_HEADERONLY_H
#include "XMath/Core/Status.h"
#ifdef __cplusplus
extern "C" {
#endif
/**
 * @brief 只在测试头文件里出现的探针。[STABLE]
 * @param[in] x 输入。
 * @return XmStatus 成功返回 XM_OK。
 */
XmStatus XmCore_HeaderOnly(int32_t x);
#ifdef __cplusplus
}
#endif
#endif
"""

_FIXTURE_COMPARE_HDR = """\
#ifndef XMATH_CORE_COMPARE_H
#define XMATH_CORE_COMPARE_H
#include "XMath/Core/Status.h"
#ifdef __cplusplus
extern "C" {
#endif
/**
 * @brief 期望码写在比较式里的探针。[STABLE]
 * @param[in] x 输入。
 * @return XmStatus 成功返回 XM_OK。
 */
XmStatus XmCore_CompareForm(int32_t x);
#ifdef __cplusplus
}
#endif
#endif
"""

_FIXTURE_WRAPPED_HDR = """\
#ifndef XMATH_CORE_WRAPPED_H
#define XMATH_CORE_WRAPPED_H
#include "XMath/Core/Status.h"
#ifdef __cplusplus
extern "C" {
#endif
/**
 * @brief 期望码经局部包装助手表达的探针。[STABLE]
 * @param[in] x 输入。
 * @return XmStatus 成功返回 XM_OK。
 */
XmStatus XmCore_WrappedForm(int32_t x);
#ifdef __cplusplus
}
#endif
#endif
"""

# 有覆盖：调用点所在 TU 里有**期望失败码的断言** ⇒ 绿。
_FIXTURE_TU_COVERED = """\
#include "XMath/Core/Probe.h"

void CaseProbe(void)
{
    const XmStatus st = XmCore_Probe(-1);
    c.Status(st, XM_BAD_PARAM, "负路径：判坏参数");
}
"""

# 只有正路径断言（期望 XM_OK）⇒ 灰项（出现但无期望失败码断言）。
_FIXTURE_TU_POSITIVE = """\
#include "XMath/Core/Positive.h"

void CasePositive(void)
{
    const XmStatus st = XmCore_PositiveOnly(1);
    c.Status(st, XM_OK, "正路径：成功");
}
"""

# 期望码写在**比较式**里（`Check(st == XM_BAD_PARAM, ...)`）⇒ 也算有覆盖。
_FIXTURE_TU_COMPARE = """\
#include "XMath/Core/Compare.h"

void CaseCompare(void)
{
    const XmStatus st = XmCore_CompareForm(-1);
    c.Check(st == XM_BAD_PARAM, "负路径：比较式写法判坏参数");
}
"""

# 期望码通过**文件内局部包装助手**表达（`CheckStatus(c, X, XM_BAD_PARAM, ...)`）
# ⇒ 期望码所在的实参序号随助手而变 ⇒ 判据不得依赖序号。
_FIXTURE_TU_WRAPPED = """\
#include "XMath/Core/Wrapped.h"

void CheckStatus(xmt::Case& c, XmStatus got, XmStatus want, const char* what)
{
    c.Status(got, want, what);
}

void CaseWrapped(void)
{
    CheckStatus(c, XmCore_WrappedForm(-1), XM_BAD_PARAM, "负路径：包装助手判坏参数");
}
"""

# 只在**非 TU 文件**（测试辅助头）里出现 ⇒ 定位不到调用点 TU ⇒ 保守跳过。
_FIXTURE_TEST_HEADER = """\
#ifndef XMATH_TESTS_CORE_HELPER_H
#define XMATH_TESTS_CORE_HELPER_H
#include "XMath/Core/HeaderOnly.h"
inline XmStatus CallHeaderOnly(int32_t x)
{
    return XmCore_HeaderOnly(x);
}
#endif
"""


def _write(path: str, text: str) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)


def _make_fixture(root: str) -> None:
    inc = os.path.join(root, "include", "XMath", "Core")
    tst = os.path.join(root, "tests", "Unit", "Core")
    _write(os.path.join(inc, "Status.h"), _FIXTURE_STATUS)
    _write(os.path.join(inc, "Probe.h"), _FIXTURE_PROBE_HDR)
    _write(os.path.join(inc, "Positive.h"), _FIXTURE_POSITIVE_HDR)
    _write(os.path.join(inc, "Compare.h"), _FIXTURE_COMPARE_HDR)
    _write(os.path.join(inc, "Wrapped.h"), _FIXTURE_WRAPPED_HDR)
    _write(os.path.join(inc, "HeaderOnly.h"), _FIXTURE_HEADERONLY_HDR)
    _write(os.path.join(tst, "TestProbe.cpp"), _FIXTURE_TU_COVERED)
    _write(os.path.join(tst, "TestPositive.cpp"), _FIXTURE_TU_POSITIVE)
    _write(os.path.join(tst, "TestCompare.cpp"), _FIXTURE_TU_COMPARE)
    _write(os.path.join(tst, "TestWrapped.cpp"), _FIXTURE_TU_WRAPPED)
    _write(os.path.join(tst, "Helper.h"), _FIXTURE_TEST_HEADER)


def selftest() -> int:
    """判据自测：**阳性 / 阴性 / 保守** 三组对照，缺一不可（负责人裁定 D-85）。"""
    failures = 0
    total = 0

    def expect(cond: bool, msg: str) -> None:
        nonlocal failures, total
        total += 1
        if not cond:
            failures += 1
            print("selftest FAILED：%s" % msg)

    with tempfile.TemporaryDirectory(prefix="xmath_coverneg_st_") as tmp:
        _make_fixture(tmp)
        rep = run_criterion(tmp)
        zero = set(z.entry.name for z in rep.zero)
        gray = set(g.entry.name for g in rep.gray)
        skipped = set(s.entry.name for s in rep.skipped)

        # ── 阳性对照：有覆盖 ⇒ 绿（既不判红，也不进灰项）────────────────────
        expect("XmCore_Probe" not in zero,
               "阳性对照：XmCore_Probe 有覆盖（所在 TU 有期望失败码断言），不得判红")
        expect("XmCore_Probe" not in gray,
               "阳性对照：XmCore_Probe 有覆盖，不得进灰项")

        # ── 阳性对照（写法②）：期望码写在比较式里 ⇒ 同样算有覆盖 ──────────
        expect("XmCore_CompareForm" not in zero,
               "比较式对照：XmCore_CompareForm 有覆盖，不得判红")
        expect("XmCore_CompareForm" not in gray,
               "比较式对照：Check(st == XM_BAD_PARAM) 写法必须被认作期望失败码的断言"
               "（否则会造出假灰项）")

        # ── 阳性对照（写法③）：局部包装助手 ⇒ 期望码序号不定 ⇒ 同样算有覆盖 ──
        expect("XmCore_WrappedForm" not in zero,
               "包装助手对照：XmCore_WrappedForm 有覆盖，不得判红")
        expect("XmCore_WrappedForm" not in gray,
               "包装助手对照：CheckStatus(c, X, XM_BAD_PARAM, ...) 写法必须被认作"
               "期望失败码的断言（期望码实参序号随助手而变，判据不得依赖序号）")

        # ── 阴性对照：零出现 ⇒ 红 ────────────────────────────────────────────
        expect("XmCore_Unused" in zero,
               "阴性对照：XmCore_Unused 在测试语料零出现，必须判红（实得零出现集合 %s）"
               % (sorted(zero) or "空"))
        expect("XmCore_Unused" not in gray,
               "阴性对照：XmCore_Unused 是层 1 红项，不得同时进灰项")

        # ── 保守对照：定位不到调用点 ⇒ 跳过，**不判红** ───────────────────────
        expect("XmCore_HeaderOnly" in skipped,
               "保守对照：XmCore_HeaderOnly 只在非 TU 文件里出现，必须被跳过"
               "（实得跳过集合 %s）" % (sorted(skipped) or "空"))
        expect("XmCore_HeaderOnly" not in zero,
               "保守对照：XmCore_HeaderOnly 不得判红（保守的一侧）")
        expect("XmCore_HeaderOnly" not in gray,
               "保守对照：XmCore_HeaderOnly 不得进灰项（保守的一侧）")

        # ── 灰项：出现但所在 TU 无期望失败码断言 ⇒ 只报不红 ───────────────────
        expect("XmCore_PositiveOnly" in gray,
               "灰项对照：XmCore_PositiveOnly 所在 TU 只有 XM_OK 断言，必须进灰项"
               "（实得灰项集合 %s）" % (sorted(gray) or "空"))
        expect("XmCore_PositiveOnly" not in zero,
               "灰项对照：XmCore_PositiveOnly 不得判红（层 2 只报不红）")

        # ── 退出码语义：默认层 1 判红；--report-only 把层 1 降级为只报 ────────────
        expect(decide_exit(rep, report_only=False) == EXIT_FAIL,
               "退出码对照：默认行为下层 1 有红项必须判红（rc=1）")
        expect(decide_exit(rep, report_only=True) == EXIT_PASS,
               "退出码对照：--report-only 生效时层 1 也只报不红（rc=0）")

    # ── 扫描面为空 ⇒ SKIPPED（rc=2，**未跑不等于通过**）────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_coverneg_empty_") as tmp:
        rep_empty = run_criterion(tmp)
        expect(decide_exit(rep_empty, report_only=False) == EXIT_SKIP,
               "扫描面对照：没有公共头时必须给 SKIPPED（rc=2），不得给通过")
        expect(rep_empty.entries_total == 0,
               "扫描面对照：空树不得抽出任何公共入口")

    print("coverneg selftest: %s（阳性对照 %s / 阴性对照 %s / 保守对照 %s；"
          "共 %d 例）"
          % ("FAILED" if failures else "OK",
             "有覆盖则绿", "零出现则红", "定位不到则跳过", total))
    return 1 if failures else 0


# ── 负向自证（副本沙箱）────────────────────────────────────────────────────

def _copy_tree(src: str, dst: str) -> None:
    shutil.copytree(src, dst, dirs_exist_ok=True)


def negative_proof(root: str) -> int:
    """量具负向自证：在**副本沙箱**上破坏一处调用点 ⇒ 层 1 必须转红 ⇒ 复原 ⇒ 回绿。

    沙箱只落临时目录（`tempfile` 认 `TMPDIR`）⇒ 仓内零改动、真相源零污染。
    """
    if not os.path.isdir(os.path.join(root, PUBLIC_REL)):
        print("ERROR: 仓库根不存在或没有 %s：%s" % (PUBLIC_REL, root))
        return EXIT_USAGE
    tmp = tempfile.mkdtemp(prefix="xmath_coverneg_negproof_")
    failures = 0
    try:
        sandbox = os.path.join(tmp, "sandbox")
        os.makedirs(sandbox)
        _copy_tree(os.path.join(root, PUBLIC_REL), os.path.join(sandbox, PUBLIC_REL))
        if os.path.isdir(os.path.join(root, TEST_REL)):
            _copy_tree(os.path.join(root, TEST_REL), os.path.join(sandbox, TEST_REL))
        base = run_criterion(sandbox)
        if base.entries_total == 0:
            print("coverneg 负向自证 SKIPPED: 沙箱里没抽出公共入口（扫描面为空）")
            return EXIT_SKIP
        # 目标：任取一个"出现过、但不在层 1 红项里"的入口（灰项优先）。
        masked, _tus, _all = collect_corpus(sandbox)
        index = index_tokens(masked)
        zero_names = set(z.entry.name for z in base.zero)
        candidates = [g.entry.name for g in base.gray]
        if not candidates:
            entries, _h = discover_entries(sandbox)
            candidates = sorted(n for n in entries if n not in zero_names)
        if not candidates:
            print("coverneg 负向自证 SKIPPED: 沙箱里找不到可破坏的目标入口")
            return EXIT_SKIP
        target_name = candidates[0]
        hits = sorted(index.get(target_name, ()))
        if not hits:
            print("coverneg 负向自证 SKIPPED: 目标入口 %s 在语料里没有出现点" % target_name)
            return EXIT_SKIP
        broken = target_name + "XmathCovernegBroken"
        # 整词替换（不能裸 replace：`XmFoo` 是 `XmFooBar` 的前缀时会误伤别的入口）。
        # 模式必须是 **bytes**（沙箱里的文件按字节读写，保住原始行尾与编码）。
        broken_re = re.compile(
            (r"(?<![A-Za-z0-9_])%s(?![A-Za-z0-9_])" % re.escape(target_name))
            .encode("utf-8"))
        saved: Dict[str, bytes] = {}
        for rel in hits:
            full = os.path.join(sandbox, rel.replace("/", os.sep))
            with open(full, "rb") as f:
                saved[rel] = f.read()
            with open(full, "wb") as f:
                f.write(broken_re.sub(broken.encode("utf-8"), saved[rel]))
        broken_rep = run_criterion(sandbox)
        broken_zero = set(z.entry.name for z in broken_rep.zero)
        if target_name not in broken_zero:
            failures += 1
            print("selftest FAILED 负向自证：破坏 %s 的调用点后层 1 未转红"
                  % target_name)
        else:
            print("  负向自证：破坏 %s 的 %d 个出现点 ⇒ 层 1 转红（新增红项 %d 条）"
                  % (target_name, len(hits),
                     len(broken_zero) - len(set(z.entry.name for z in base.zero))))
        for rel, blob in saved.items():
            full = os.path.join(sandbox, rel.replace("/", os.sep))
            with open(full, "wb") as f:
                f.write(blob)
        restored_rep = run_criterion(sandbox)
        restored_zero = set(z.entry.name for z in restored_rep.zero)
        if target_name in restored_zero:
            failures += 1
            print("selftest FAILED 负向自证：复原 %s 后层 1 未回绿" % target_name)
        else:
            print("  负向自证：复原 %s ⇒ 层 1 回绿（沙箱零残留）" % target_name)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("coverneg 负向自证: %s（副本沙箱：破坏 ⇒ 转红 ⇒ 复原 ⇒ 回绿）"
          % ("FAILED" if failures else "OK"))
    return 1 if failures else 0


# ── 入口 ───────────────────────────────────────────────────────────────────

def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="XMath 门禁：公共入口负路径覆盖（层 1 零覆盖判红 + 层 2 灰项只报）")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（阳性 / 阴性 / 保守 三组对照）")
    ap.add_argument("--negative-proof", action="store_true",
                    help="量具负向自证：在副本沙箱上破坏一处调用点 => 转红 => 复原 => 回绿")
    ap.add_argument("--report-only", "--no-red", dest="report_only", action="store_true",
                    help="把**层 1 也降级为只报**（默认行为：层 1 判红 + 层 2 只报）")
    ap.add_argument("--json", default="", metavar="PATH",
                    help="把完整读数（含层 1 / 层 2 全清单）写成 JSON")
    ap.add_argument("--max-list", type=int, default=DEFAULT_MAX_LIST,
                    help="报表里逐条打印的条数上限（默认 %d）" % DEFAULT_MAX_LIST)
    args = ap.parse_args(list(argv) if argv is not None else None)

    if args.selftest:
        return selftest()

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        print("ERROR: 仓库根不存在: %s" % root)
        return EXIT_USAGE

    if args.negative_proof:
        return negative_proof(root)

    try:
        rep = run_criterion(root)
    except OSError as exc:
        print("ERROR: 扫描失败: %s" % exc)
        return EXIT_USAGE

    if rep.entries_total == 0:
        print("coverneg SKIPPED: %s 下没抽出任何返回 %s 的公共入口——"
              "未跑不等于通过" % (PUBLIC_REL, STATUS_TYPENAME))
        return EXIT_SKIP
    if rep.tus_total == 0:
        print("coverneg SKIPPED: %s 下没有测试 TU（.cpp）——未跑不等于通过" % TEST_REL)
        return EXIT_SKIP

    print(safe(format_report(rep, args.max_list, args.report_only)))
    if args.json:
        try:
            with open(args.json, "w", encoding="utf-8", newline="\n") as f:
                f.write(report_to_json(rep, args.report_only))
                f.write("\n")
            print("coverneg: 完整读数已写入 %s" % args.json)
        except OSError as exc:
            print("ERROR: 写 JSON 失败: %s" % exc)
            return EXIT_USAGE

    rc = decide_exit(rep, args.report_only)
    if rc == EXIT_FAIL:
        print("coverneg FAIL: %d 条公共入口在测试语料里零出现（确定零断言锚）"
              % len(rep.zero))
        return EXIT_FAIL
    if rep.zero and args.report_only:
        print("coverneg PASS（--report-only：层 1 只报不红）: %d 条零出现；层 2 灰项 %d 条"
              "（**只报不红；灰项不是缺陷数**）" % (len(rep.zero), len(rep.gray)))
        return EXIT_PASS
    print("coverneg PASS: 公共入口 %d 个全部在测试语料里出现过；层 2 灰项 %d 条"
          "（**只报不红；灰项不是缺陷数**，须逐条人工判读）"
          % (rep.entries_total, len(rep.gray)))
    return EXIT_PASS


if __name__ == "__main__":
    sys.exit(main())
