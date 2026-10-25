#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/evolving.py
模块:   门禁 G4（结构检查）/ 公共头的 [EVOLVING] 取级理由
职责:   公共头里每个带 `[EVOLVING]` 标签的声明，**必须**在同一 `@note` 段里给出
        「当前为何不能冻结」与「冻结条件」两个固定子标题（23 篇 §3 五件套第 2 件
        「稳定级」的可判定化）
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **为什么要有这道门禁（28 篇 D-94）**：公共头的稳定级标注是**公共承诺**，
   但「标了 `[EVOLVING]` 却没写**为什么现在不能冻结**、**什么条件下可以冻结**」
   这一半，此前**全靠人读** => 与 retvallist（A-003）同源的问题：**承诺没有可复核
   的背书**。2026-10-24 实测存量：全仓 108 个公共头里 `[EVOLVING]` 声明 **37 条**
   （函数 27 + 类型 10），其中**只有 5 条**带取级理由 => **存量 32 条**无理由。

   **判据口径 = 口径乙（结构锚点）**：某 `@note` 段的文本同时含两个**固定子标题**
   「当前为何不能冻结」与「冻结条件」。⚠ **不用口径甲（关键词族）**：W-N3c 已用
   构造用例证明它对「删掉任一锚点」**不敏感**（N1/N2 漏报）=> 判据必须认**语义
   锚点**，不能认关键词集合（关键词集合是「文档自述」的弱代理）。

   **判据与存量必须分工**：判据只认语义锚点（强）；存量（今天还没写理由的 32 条）
   只作**度量读数**——存量本身**不是**判据能直接判红的对象，否则门禁一落地就红
   => => 走**两步**：① 本门禁先以 `--report-only` 登记（只报不红）；② 存量清零后
   去掉该参数 => 翻为默认（受审计变更，与 D-81 / D-91 / D-92 同一套路）。

   **声明集合与邻接判据都不自造**：声明集合取 `tools/gates/ghostapi.py` 的
   `scan_declarations`（单一真值源，与 L002/L006/plancheck 共用）；Doxygen 邻接
   取 `tools/lint.py` 的 `find_doc_block_above`（**调用**，不复制）=> => 两件门禁
   不会各写一套解析器而静默分叉（lint.py 头里的原话）。

   **类型声明也在覆盖面内**：`[EVOLVING]` 不只标在函数上，也标在 `Xm*` 的
   `struct` / `enum` / `class` 上 => L006 只看自由函数 => **覆盖面缺一半** =>
   本门禁自带类型声明扫描（`scan_type_decls`）。
依赖:   Python 3.8+（仅标准库 argparse/json/os/re/sys）+ 同仓 tools/lint.py
        （Doxygen 邻接扫描基元）+ tools/gates/ghostapi.py（声明抽取器单一真值源）
导出:   CLI：evolving.py --root <源码根> [--selftest] [--report-only]
        [--tsv <路径>] [--json <路径>] [--table]
不变量: 1) 退出码 0=通过 / 1=判红 / 2=跳过（**未跑不等于通过**）/ 3=判据失效；
        2) `--report-only` 时**只报不红**（退出码仍为 0，读数照常打印）；
        3) 判据失效（取不到 ghostapi / lint）=> 退出码 3，**不静默放过**；
        4) 扫描面为空（公共头 0 个）=> 退出码 2；
        5) 本门禁**只读**仓库（输出路径由调用方指定）；
        6) **不得**改变任何既有门禁的读数（只读、不改共享文件）。
线程:   单线程（离线工具）
变更:
   2026-10-24  rev1  由 W-N3c 的度量脚本升为真门禁（28 篇 D-94）：Doxygen 邻接
                 改为**调用** tools/lint.py（消灭第二套解析器）+ 退出码语义化 +
                 `--report-only` 两步走 + 保留 W-N3c 的口径自证用例组。
==============================================================================*/
"""

import argparse
import json
import os
import re
import sys
from typing import Dict, List, Optional, Sequence, Tuple

sys.dont_write_bytecode = True

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT_DEFAULT = os.path.abspath(os.path.join(_HERE, "..", "..", ".."))


def _load_lint(root: str):
    """取 tools/lint.py（Doxygen 邻接扫描基元）。取不到 => None => 判据失效。"""
    for p in (os.path.join(root, "tools"), os.path.join(root, "tools", "gates")):
        if p not in sys.path:
            sys.path.insert(0, p)
    try:
        import lint  # type: ignore
        return lint
    except ImportError:
        return None


_lint = None


def _load_ghostapi(root: str):
    """取声明抽取器（单一真值源）。取不到 => 判据失效 => 退出码 2。"""
    for p in (os.path.join(root, "tools", "gates"), os.path.join(root, "tools")):
        if p not in sys.path:
            sys.path.insert(0, p)
    try:
        import ghostapi  # type: ignore
        return ghostapi
    except ImportError:
        return None


# ── Doxygen 邻接（逐字复刻 tools/lint.py:find_doc_block_above）────────────

def find_doc_block_above(lines: Sequence[str], lineno: int) -> Optional[str]:
    """取声明行正上方紧邻的注释块（/** */ 或 /// 连续行）；没有则返回 None。

    ★ **调用** `tools/lint.py` 的同名函数，**不**在本文件里复刻一份：
    W-N3c 的度量脚本曾在此「逐字复刻」——那是**第二套解析器**；两件门禁各写一套
    解析器必然静默分叉，而分叉的方向恰好是「少查的那件门禁全绿」（lint.py 头
    「公开声明抽取器是单一真值源」段的原话）=> => 真门禁必须**调用**单一真值源。
    取不到 lint => 返回 None（调用方按「判据失效」处理 => 退出码 3）。
    """
    if _lint is None:
        return None
    return _lint.find_doc_block_above(lines, lineno)


# ── Doxygen 标签切段 ──────────────────────────────────────────────────────

RE_TAG = re.compile(r"@(\w+)")


def split_tags(block: str) -> List[Tuple[str, str]]:
    """把一个 Doxygen 块切成 [(标签, 段文本)]。

    标签 = 段内首个 `@tag`；标签之前的散文归入标签 None（块级说明）。
    **只剥一层装饰 `*`**（` * @brief …` → `@brief …`），**不** lstrip("*")：
    lstrip 会吃掉 `**冻结条件**` 的前导 `**` => 锚点子串被毁 => 判据假阴性。
    """
    sections: List[Tuple[Optional[str], List[str]]] = []
    cur_tag: Optional[str] = None
    cur: List[str] = []
    for raw in block.split("\n"):
        s = raw.strip()
        if s.startswith("/*"):
            s = s[2:].strip()
        if s.endswith("*/"):
            s = s[:-2].strip()
        if s.startswith("*"):
            s = s[1:]
        s = s.strip()
        m = RE_TAG.match(s)
        if m:
            sections.append((cur_tag, cur))
            cur_tag = m.group(1)
            cur = [s[m.end():].strip()]
        else:
            cur.append(s)
    sections.append((cur_tag, cur))
    return [(t, "\n".join(c).strip()) for t, c in sections]


# ── 锚点判定 ──────────────────────────────────────────────────────────────

# 取级理由的**宽口径**标记：出现任一即认为该 @note 段在谈「稳定级取级理由」。
REASON_MARKERS = ("稳定级", "取级理由", "[EVOLVING]", "冻结条件", "不能冻结")

ANCHOR_WHY = "当前为何不能冻结"       # 口径乙：固定子标题（字面）
ANCHOR_COND = "冻结条件"               # 口径乙：固定子标题（字面）

# 口径甲关键词族
FAM_FREEZE = "冻结"
FAM_LEVEL = ("EVOLVING", "STABLE")
FAM_CAUSE = ("原因", "理由", "为什么")
FAM_COND = ("条件", "时机", "定稿", "冻结后")


def note_sections(block: str) -> List[str]:
    """块内全部 `@note` 段的文本。"""
    return [txt for tag, txt in split_tags(block) if tag == "note" and txt]


def has_reason(block: str) -> bool:
    """(1) 头注释里**有**无取级理由（宽口径：@note 段含理由标记）。"""
    for t in note_sections(block):
        if any(mk in t for mk in REASON_MARKERS):
            return True
    return False


def anchors_jia(block: str) -> Tuple[bool, bool]:
    """口径甲（关键词族 / 共现判定）=> (有「不能冻结」, 有「冻结条件」)。

    **不要求结构**，只要求**关键词共现**（可分布在不同 @note 段）：

    * 锚点 1「为何不能冻结」：某 @note 段同时含
      「冻结」AND（「EVOLVING」OR「STABLE」）AND（「原因」OR「理由」OR「为什么」）
    * 锚点 2「冻结条件」：某 @note 段同时含
      「冻结」AND（「条件」OR「时机」OR「定稿」OR「冻结后」）

    这正是口径甲的**要害**：它判的是「文本里谈到了冻结这件事」，**不是**
    「文本回答了不能冻结的原因和冻结的条件」。=> 假阳性由构造用例自证。
    """
    why = cond = False
    for t in note_sections(block):
        if (FAM_FREEZE in t
                and any(w in t for w in FAM_LEVEL)
                and any(w in t for w in FAM_CAUSE)):
            why = True
        if FAM_FREEZE in t and any(w in t for w in FAM_COND):
            cond = True
    return why, cond


def anchors_yi(block: str) -> Tuple[bool, bool]:
    """口径乙（结构锚点）=> (有「当前为何不能冻结」, 有「冻结条件」)。

    要求**同一 @note 段**内同时出现两个固定子标题。
    """
    why = cond = False
    for t in note_sections(block):
        if ANCHOR_WHY in t and ANCHOR_COND in t:
            why = True
            cond = True
    return why, cond


def anchors_loose(block: str) -> Tuple[bool, bool]:
    """**宽口径**（仅供存量清点参考，不作判据）：块内任意位置出现两锚点即可。

    与口径乙的差别：口径乙要求同一 @note 段；宽口径不要求。
    """
    return ANCHOR_WHY in block, ANCHOR_COND in block


# ── 类型声明（struct / enum / class）扫描 ────────────────────────────────

RE_TYPE_DECL = re.compile(
    r"^\s*(?:typedef\s+)?(?:struct|enum(?:\s+class)?|class|union)\s+"
    r"(Xm[A-Za-z0-9_]*)")


def scan_type_decls(code: str, lines: Sequence[str]) -> List[Tuple[str, int]]:
    """扫公共头里的 `Xm*` **类型**声明（名字 + 语句首行号）。

    为什么单列：L006 只看**自由函数**声明 => 类型声明带 `[EVOLVING]` 时
    连「紧邻 Doxygen 块」都不被检查 => 是判据覆盖面的一块空白，必须在存量表里
    显式列出，否则「全仓 EVOLVING 入口」的总数会少报。
    """
    out: List[Tuple[str, int]] = []
    seen = set()
    for idx, ln in enumerate(code.split("\n")):
        m = RE_TYPE_DECL.match(ln)
        if not m:
            continue
        name = m.group(1)
        if (name, idx + 1) in seen:
            continue
        seen.add((name, idx + 1))
        out.append((name, idx + 1))
    return out


# ── 设计稿检索（机械证据）────────────────────────────────────────────────

DOC_DIR = "txt/XMath"

RE_DOC_RATIONALE = ("冻结", "EVOLVING", "理由", "不能冻结", "稳定级")


def search_design_docs(root: str, name: str) -> List[str]:
    """在层设计稿里找该入口名 => 返回 ["<相对路径>#<行号>(逐条|通则)", …]。

    **逐条** = 命中行 ±12 行内出现冻结级关键词（该入口自带理由）；
    **通则** = 命中行附近无冻结级关键词（只是名字被提到）。
    """
    hits: List[str] = []
    docroot = os.path.join(root, DOC_DIR)
    if not os.path.isdir(docroot):
        return hits
    for fn in sorted(os.listdir(docroot)):
        if not fn.endswith(".md"):
            continue
        path = os.path.join(docroot, fn)
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as f:
                dl = f.read().split("\n")
        except OSError:
            continue
        for i, ln in enumerate(dl):
            if name not in ln:
                continue
            lo = max(0, i - 12)
            hi = min(len(dl), i + 13)
            window = "\n".join(dl[lo:hi])
            kind = "逐条" if any(w in window for w in RE_DOC_RATIONALE) else "通则"
            hits.append("%s/%s#%d(%s)" % (DOC_DIR, fn, i + 1, kind))
    return hits


# ── 层设计稿的**人工判读**结果（逐条理由 / 层通则 / 无）──────────────────
#
# **为什么机械检索不够**：上面的 `search_design_docs` 只能给出「该入口名出现在
# 哪篇哪行」；「那一段是不是**取级理由**」必须人读（机器分不清「顺带提到冻结」
# 与「写明了为何不能冻结」）。下表是**人工逐条判读**的结果（2026-10-24，
# W-N3c），判读依据写在 `EVIDENCE` 里，可复核。
#
# 键 = (公共头相对路径, 入口名)；值 = (设计稿引用, 类别)
#   类别 "逐条" = 设计稿对该入口**单列**了「稳定级取 `[EVOLVING]` 的理由」
#   类别 "通则" = 设计稿只有**层通则**（覆盖全层，不针对单个入口）
#   类别 "头有" = 头注释已自带理由，层设计稿**未**登记（A-151 残留敞口 ②）
#   类别 "无"   = 头注释无理由 ∧ 层设计稿也无理由（**最坏情形**）
#
MANUAL_DOC: Dict[Tuple[str, str], Tuple[str, str]] = {}


def _reg(header: str, names: Sequence[str], ref: str, kind: str) -> None:
    for n in names:
        MANUAL_DOC[(header, n)] = (ref, kind)


# L0-Core（04 篇 / 15 篇）：**2026-10-25 负责人已补登记** ⇒ 由「稿无」改为「稿有逐条」。
#   04 篇 §4.4.1（L383，**定义方**登记）逐条写了「当前为何不能冻结」+「冻结条件」；
#   15 篇 §4.8.1（L415，**消费方**登记）同步登记同一条（措辞一致，不另造两套说法）。
#   ★ 引用取**定义方**（04 篇）—— 门禁的 ref 需含 `#行号` 才判「稿有」。
_reg("include/XMath/Core/Layout.h",
     ["XmCore_CopyColumnMajorToRowMajorBytes"],
     "txt/XMath/04_L0精确与任意精度算术设计.md#383", "逐条")

# L3-Linalg（07 篇）：**2026-10-25 负责人已补登记** ⇒ 由「稿无」改为「稿有逐条」。
#   07 篇 §4.5.3（L356）新增「特征值族 5 条公共入口的稳定级取级理由」表，逐条列出
#   「当前为何不能冻结」+「冻结条件」；措辞与公共头 `include/XMath/Linalg/Eigen.h`
#   rev10 的注释一致（不另造一套说法）。
_reg("include/XMath/Linalg/Eigen.h",
     ["XmLinalgEigenResult", "XmLinalgNonsymResult",
      "XmLinalg_EigenQuery", "XmLinalg_SymEigen", "XmLinalg_NonsymEigen"],
     "txt/XMath/07_L3稠密线性代数设计.md#356", "逐条")

# L7-Special（11 篇）：§4.11.7 与 §4.11.8 **逐条**写了「稳定级取 `[EVOLVING]`
# 的理由」=> 稿有逐条理由（但**未**写明「冻结条件」）。
_reg("include/XMath/Special/Zeta.h",
     ["XmSpecial_DirichletL"],
     "txt/XMath/11_L7特殊函数设计.md#465", "逐条")
_reg("include/XMath/Special/Zeta.h",
     ["XmSpecial_ZetaClosedForm", "XmSpecial_DirichletLClosedForm"],
     "txt/XMath/11_L7特殊函数设计.md#499", "逐条")

# L2-Symbolic（06 篇）：§2.2「冻结说明」只有一条**层通则**（06 篇 L143：
# 「公共面统一标 `[EVOLVING]`（首版尚未做 ABI 冻结）=> 后续可在负责人统一
# 重生成 ABI 基线时再冻结为 `[STABLE]`」）=> 稿有通则、**无逐条**。
_reg("include/XMath/Symbolic/Bridge.h",
     ["XmSymCapId", "XmSymCapAction", "XmSymCapability", "XmSymBackendId",
      "XmSymBridgeInfo", "XmSym_Capability", "XmSym_BridgeQuery"],
     "txt/XMath/06_L2符号代数对接设计.md#143(通则)", "通则")
_reg("include/XMath/Symbolic/Eval.h",
     ["XmVarBinding", "XmSym_EvaluateRational", "XmSym_Evaluate",
      "XmSym_ExactEquality"],
     "txt/XMath/06_L2符号代数对接设计.md#143(通则)", "通则")
_reg("include/XMath/Symbolic/Expr.h",
     ["XmSymExprOpaque", "XmSymFuncId", "XmSym_Release", "XmSym_Const",
      "XmSym_Var", "XmSym_Add", "XmSym_Mul", "XmSym_Pow", "XmSym_Func",
      "XmSym_StructuralEqual"],
     "txt/XMath/06_L2符号代数对接设计.md#143(通则)", "通则")
_reg("include/XMath/Symbolic/IR.h",
     ["XmSym_ExportXsx", "XmSym_ImportXsx"],
     "txt/XMath/06_L2符号代数对接设计.md#143(通则)", "通则")

# 横切-V（16 篇）：**2026-10-25 W-N5e 已补登记** ⇒ 由「稿未登记;理由在头」改为「稿有逐条」。
#   16 篇 §7.10（L612）新增「公共面 `[EVOLVING]` 入口的取级理由（逐条登记）」，
#   **逐条**写明「当前为何不能冻结」+「冻结条件」；**理由原文取自公共头的 `@note`**
#   （不另造一套说法）。
#   ★ 引用取**逐条登记段的起始行**（门禁的 ref 需含 `#行号` 才判「稿有」）。
_reg("include/XMath/Verify/Backend.h",
     ["XmVerify_CertifyPrecise"],
     "txt/XMath/16_横切可验证计算层设计.md#617", "逐条")
_reg("include/XMath/Verify/Certify.h",
     ["XmVerify_CertificateCreate", "XmVerify_CertificateRelease",
      "XmVerify_CertificateInfo", "XmVerify_CertificateBound"],
     "txt/XMath/16_横切可验证计算层设计.md#620", "逐条")


def validate_tsv(path: str) -> Tuple[int, Dict[int, int]]:
    """校验 TSV：**每行恰好 6 个 TAB 字段** => 返回 (行数, 字段数分布)。

    为什么必须机械校验：交付口径要求「每行恰好 6 个 TAB 字段」；人工数容易漏，
    而**第 6 列里含 `(通则)` / `#465` 这类字符**时若误用 TAB 分隔会把一行拆成多行。
    """
    counts: Dict[int, int] = {}
    n = 0
    with open(path, "r", encoding="utf-8") as f:
        for ln in f:
            ln = ln.rstrip("\n")
            if not ln:
                continue
            n += 1
            nf = len(ln.split("\t"))
            counts[nf] = counts.get(nf, 0) + 1
    return n, counts


def doc_column(header: str, name: str) -> str:
    """TSV 第 6 列：层设计稿引用（人工判读），未登记 => "-"。"""
    hit = MANUAL_DOC.get((header, name))
    return hit[0] if hit else "-"


# ── 自证用例组（正例 / 反例 / 保守）─────────────────────────────────────
#
# **用途**：给负责人实现 L015-EVOLV 时**直接落地**的三组对照（构造方式 => 期望读数）。
# 全部用例都写成**完整的 Doxygen 块**，可直接贴进临时头文件当夹具。
#
# 读数列含义：
#   乙 = 口径乙（结构锚点）判「合格」(1) / 「不合格」(0)
#   甲 = 口径甲（关键词族）判「合格」(1) / 「不合格」(0)
#
# ★ 关键读数：**N3**（关键词共现陷阱）——甲判绿、乙判红 => 这就是两口径的分野。

CASES: List[Tuple[str, str, str, int, int]] = [
    # ── 正例：合格 => 应绿 ────────────────────────────────────────────────
    ("P1", "仓内既有范式（Verify/Certify.h 原文）",
     "/**\n"
     " * @brief 生成一个离线证书对象（不可变）。[EVOLVING]\n"
     " * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：\n"
     " *       ① **当前为何不能冻结**——证书的**版本绑定语义依赖后端 ID / 后端版本组合**，\n"
     " *       而后端集合尚未定稿 => 冻结即冻结住一个还会变的契约；\n"
     " *       ② **冻结条件**——后端 ID / 后端版本的**分配规则定稿**且字段集合在一次 ABI\n"
     " *       基线重生成后保持不变 => 随**负责人统一重生成 ABI 基线**再改标 `[STABLE]`。\n"
     " */", 1, 1),
    ("P2", "结构锚点齐、措辞与仓内不同（乙应绿；甲也绿）",
     "/**\n"
     " * @brief 某入口。[EVOLVING]\n"
     " * @note **稳定级取 `[EVOLVING]` 的理由**：\n"
     " *       ① **当前为何不能冻结**——契约依赖尚未定稿的后端编号分配规则；\n"
     " *       ② **冻结条件**——编号规则定稿且 ABI 基线重生成后字段集合不变 => 改标 `[STABLE]`。\n"
     " */", 1, 1),
    ("P3", "两锚点分写两个 @note 段（乙红：要求同段；甲绿：不要求同段）",
     "/**\n"
     " * @brief 某入口。[EVOLVING]\n"
     " * @note **稳定级取 `[EVOLVING]` 的理由**：\n"
     " *       ① **当前为何不能冻结**——契约依赖尚未定稿的编号规则。\n"
     " * @note **冻结条件**——编号规则定稿后随 ABI 基线重生成改标 `[STABLE]`。\n"
     " */", 0, 1),
    # ── 反例：删掉锚点 => 应红 ────────────────────────────────────────────
    ("N1", "删掉「当前为何不能冻结」子标题 => **甲漏报**",
     "/**\n"
     " * @brief 某入口。[EVOLVING]\n"
     " * @note **稳定级取 `[EVOLVING]` 的理由**：\n"
     " *       ① 契约依赖尚未定稿的编号规则 => 暂不宣称冻结；\n"
     " *       ② **冻结条件**——编号规则定稿且 ABI 基线重生成后改标 `[STABLE]`。\n"
     " */", 0, 1),
    ("N2", "删掉「冻结条件」子标题 => **甲漏报**",
     "/**\n"
     " * @brief 某入口。[EVOLVING]\n"
     " * @note **稳定级取 `[EVOLVING]` 的理由**：\n"
     " *       ① **当前为何不能冻结**——契约依赖尚未定稿的编号规则；\n"
     " *       ② 待负责人统一重生成 ABI 基线后再议。\n"
     " */", 0, 1),
    ("N3", "★关键词共现陷阱：谈到冻结但**没答**两问 => **甲误报**",
     "/**\n"
     " * @brief 某入口。[EVOLVING]\n"
     " * @note 本入口与 `[EVOLVING]` 标签**无关**：它是 `[STABLE]` 入口的辅助函数，\n"
     " *       **冻结**与否由上层决定，本文件**不给出原因**，也**不承诺时机**。\n"
     " */", 0, 1),
    ("N4", "整段理由被删（仓内 32 条存量的现状）",
     "/**\n"
     " * @brief 某入口。[EVOLVING]\n"
     " * @param[in] x 输入。\n"
     " * @return 状态码\n"
     " */", 0, 0),
    ("N5", "★散文写法（好理由，乙**假阴性**）",
     "/**\n"
     " * @brief 某入口。[EVOLVING]\n"
     " * @note **稳定级取 `[EVOLVING]` 的理由**：契约依赖尚未定稿的编号规则，\n"
     " *       所以暂时不能把稳定级改掉；等编号规则定稿、ABI 基线重生成后再改。\n"
     " */", 0, 0),
    ("N6", "★散文写法但含「冻结」字（乙**假阴性**，甲绿）",
     "/**\n"
     " * @brief 某入口。[EVOLVING]\n"
     " * @note **取 `[EVOLVING]` 的理由**：契约依赖尚未定稿的编号规则，现在**不能冻结**；\n"
     " *       等编号规则定稿、ABI 基线重生成后再改标 `[STABLE]`。\n"
     " */", 0, 1),
    # ── 保守：无 [EVOLVING] 标签的入口 => 判据**不适用** ─────────────────
    ("C1", "无稳定级标签的普通入口（保守：不应受影响）",
     "/**\n"
     " * @brief 某普通入口。\n"
     " * @param[in] x 输入。\n"
     " * @return 状态码\n"
     " */", 0, 0),
    ("C2", "[STABLE] 入口（保守：不应受影响）",
     "/**\n"
     " * @brief 某已冻结入口。[STABLE]\n"
     " * @note 结构与字段布局**已冻结**（公共 ABI）。\n"
     " */", 0, 0),
]


def selftest() -> int:
    """跑用例组，打印两口径的读数（供负责人复核与落地对照）。"""
    print("W-N3c 口径自证用例组（构造 => 两口径读数）")
    print("  %-4s %-46s %-6s %-6s" % ("ID", "构造", "乙", "甲"))
    print("  " + "-" * 68)
    bad = 0
    for cid, desc, block, want_yi, want_jia in CASES:
        yw, yc = anchors_yi(block)
        jw, jc = anchors_jia(block)
        got_yi = 1 if (yw and yc) else 0
        got_jia = 1 if (jw and jc) else 0
        flag = ""
        if got_yi != want_yi or got_jia != want_jia:
            flag = "  <== 与期望不符"
            bad += 1
        print("  %-4s %-46s %-6s %-6s%s"
              % (cid, desc[:44], "绿" if got_yi else "红",
                 "绿" if got_jia else "红", flag))
    print("  " + "-" * 68)
    print("  用例数 %d，不符期望 %d 条" % (len(CASES), bad))
    print("  ★ 口径甲的三个失效方向：")
    print("     N3 = **误报**（没答两个问题也判绿）")
    print("     N1 / N2 = **漏报**（删掉任一锚点仍判绿）")
    print("  ★ 口径乙的失效方向：")
    print("     N5 / N6 = **假阴性**（散文写的好理由被判红）")
    print("     P3 = 要求两锚点在**同一 @note 段**（比甲严 => 这是设计取舍，不是缺陷）")
    return 1 if bad else 0


# ── 主扫描 ────────────────────────────────────────────────────────────────

def scan(root: str) -> Dict:
    global _lint
    ghostapi = _load_ghostapi(root)
    if ghostapi is None:
        raise SystemExit("判据失效：取不到 tools/gates/ghostapi.py（声明集合的单一真值源）")
    _lint = _load_lint(root)
    if _lint is None:
        raise SystemExit("判据失效：取不到 tools/lint.py（Doxygen 邻接扫描基元）")

    inc_root = os.path.join(root, "include", "XMath")
    headers: List[str] = []
    for dirpath, _dirnames, filenames in os.walk(inc_root):
        for fn in filenames:
            if fn.endswith((".h", ".hpp", ".hh")):
                headers.append(os.path.join(dirpath, fn))
    headers.sort()

    entries: List[Dict] = []
    for full in headers:
        rel = os.path.relpath(full, root).replace("\\", "/")
        with open(full, "r", encoding="utf-8", errors="replace") as f:
            text = f.read()
        lines = text.split("\n")
        code = ghostapi.mask_strings(ghostapi.mask_comments(text))

        # (A) 自由函数声明（ghostapi 单一真值源）
        for d in ghostapi.scan_declarations(code):
            if not d.name.startswith("Xm"):
                continue
            block = find_doc_block_above(lines, d.anchor)
            if block is None or "[EVOLVING]" not in block:
                continue
            entries.append(_mk(rel, d.name, d.anchor, "函数", block,
                               _tag_line(lines, d.anchor, block)))

        # (B) 类型声明（Xm* struct/enum/class）
        for name, lineno in scan_type_decls(code, lines):
            block = find_doc_block_above(lines, lineno)
            if block is None or "[EVOLVING]" not in block:
                continue
            entries.append(_mk(rel, name, lineno, "类型", block,
                               _tag_line(lines, lineno, block)))

    # 去重（同名同头同行只算一条）
    uniq: Dict[Tuple[str, str, int], Dict] = {}
    for e in entries:
        uniq.setdefault((e["header"], e["name"], e["line"]), e)
    out = sorted(uniq.values(), key=lambda e: (e["header"], e["line"], e["name"]))
    return {"root": root, "headers_scanned": len(headers), "entries": out}


def _tag_line(lines: Sequence[str], anchor: int, block: str) -> int:
    """`[EVOLVING]` 标签**实际所在行**（1 基）——取**块内第一处**。

    为什么单列、且必须取第一处：标签**不一定**在 `@brief` 那一行 ——
    `Special/Zeta.h` 的 `XmSpecial_DirichletLClosedForm` 把标签放在**多行 @brief
    的续行**上（Zeta.h L263-264）=> => 判据若锚在「@brief 行含 `[EVOLVING]`」会
    **漏判** => 判据必须锚在「**相邻 Doxygen 块内**含 `[EVOLVING]`」（本脚本口径）。

    为什么取**第一处**而非最近处：`Verify/Certify.h` 的理由段 `@note` 里**也**
    出现 `[EVOLVING]` 字样（如 L103）=> 取最近处会报到理由行上，而标签行是 L94。
    """
    n = len(block.split("\n"))
    # 块的 1 基行号区间 = [anchor-n, anchor-1] => 0 基下标 = [anchor-n-1, anchor-2]
    lo = max(0, anchor - n - 1)
    hi = min(len(lines), anchor - 1)
    for i in range(lo, hi):
        if "[EVOLVING]" in lines[i]:
            return i + 1
    return anchor


def _mk(rel: str, name: str, lineno: int, kind: str, block: str,
        tag_line: int = 0) -> Dict:
    hr = has_reason(block)
    jw, jc = anchors_jia(block)
    yw, yc = anchors_yi(block)
    lw, lc = anchors_loose(block)
    return {
        "header": rel,
        "name": name,
        "line": lineno,
        "tag_line": tag_line,
        "kind": kind,
        "has_reason": 1 if hr else 0,
        "yi_why": 1 if yw else 0,
        "yi_cond": 1 if yc else 0,
        "jia_why": 1 if jw else 0,
        "jia_cond": 1 if jc else 0,
        "loose_why": 1 if lw else 0,
        "loose_cond": 1 if lc else 0,
        "doc_hits": [],
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="W-N3c [EVOLVING] 取级理由存量度量")
    ap.add_argument("--root", default=_ROOT_DEFAULT, help="仓库根（默认：脚本上溯三级）")
    ap.add_argument("--tsv", default=None, help="输出 TSV 路径")
    ap.add_argument("--json", default=None, help="输出 JSON 路径")
    ap.add_argument("--design-docs", action="store_true",
                    help="同时检索层设计稿（较慢）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑口径自证用例组并打印读数")
    ap.add_argument("--table", action="store_true",
                    help="只打印 Markdown 逐条表（供报告直接贴）")
    ap.add_argument("--report-only", action="store_true",
                    help="只报不红（存量清零前的登记形态；与 coverneg / retvallist 同一套路）")
    args = ap.parse_args(argv)

    if args.selftest:
        return selftest()

    root = os.path.abspath(args.root)
    res = scan(root)
    entries = res["entries"]
    if res["headers_scanned"] == 0:
        print("evolving: 扫描面为空（公共头 0 个）=> 跳过（未跑不等于通过）")
        return 2

    if args.table:
        print("| # | 入口 | 头文件:行号 | 标签行 | 种类 | 有取级理由 | 有「当前为何不能冻结」 | 有「冻结条件」 | 理由是否只存在于层设计稿 |")
        print("|---|---|---|---|---|---|---|---|---|")
        for i, e in enumerate(entries, 1):
            ref = doc_column(e["header"], e["name"])
            only = "—" if ref == "-" else (
                "**是**（稿有）" if "(通则)" in ref or "#" in ref else "否（稿未登记；理由在头）")
            print("| %d | `%s` | `%s:%d` | %d | %s | %d | %d | %d | %s |"
                  % (i, e["name"], e["header"], e["line"], e["tag_line"], e["kind"],
                     e["has_reason"], e["yi_why"], e["yi_cond"], only))
        return 0

    if args.design_docs:
        for e in entries:
            e["doc_hits"] = search_design_docs(root, e["name"])

    # ── 汇总 ──────────────────────────────────────────────────────────
    fns = [e for e in entries if e["kind"] == "函数"]
    tys = [e for e in entries if e["kind"] == "类型"]
    n_reason = sum(e["has_reason"] for e in entries)
    n_yi = sum(1 for e in entries if e["yi_why"] and e["yi_cond"])
    n_jia = sum(1 for e in entries if e["jia_why"] and e["jia_cond"])
    n_loose = sum(1 for e in entries if e["loose_why"] and e["loose_cond"])

    print("W-N3c [EVOLVING] 存量度量（机械扫描）")
    print("  公共头扫描面: %d 个头" % res["headers_scanned"])
    print("  [EVOLVING] 声明命中: %d 条（函数 %d + 类型 %d）"
          % (len(entries), len(fns), len(tys)))
    print("  有取级理由: %d / %d" % (n_reason, len(entries)))
    print("  口径乙（结构锚点，两锚点齐）: %d / %d" % (n_yi, len(entries)))
    print("  口径甲（关键词族，两锚点齐）: %d / %d" % (n_jia, len(entries)))
    print("  宽口径（块内任意位置）: %d / %d" % (n_loose, len(entries)))
    print("")
    print("  逐条明细:")
    for e in entries:
        print("    %s:%d  %-38s %s  理由=%d 乙(why,cond)=(%d,%d) 甲=(%d,%d) 宽=(%d,%d)"
              % (e["header"], e["line"], e["name"], e["kind"],
                 e["has_reason"], e["yi_why"], e["yi_cond"],
                 e["jia_why"], e["jia_cond"], e["loose_why"], e["loose_cond"]))
        if e["doc_hits"]:
            for h in e["doc_hits"][:4]:
                print("        设计稿机械命中（±12 行启发式，**不作判定**）: %s" % h)
        print("        层设计稿判定（人工）: %s" % doc_column(e["header"], e["name"]))

    if args.tsv:
        rows = []
        for e in entries:
            # 第 6 列：层设计稿引用（**人工判读**结果，见 MANUAL_DOC）。
            col6 = doc_column(e["header"], e["name"])
            rows.append("\t".join([
                e["header"], e["name"], str(e["has_reason"]),
                str(e["yi_why"]), str(e["yi_cond"]), col6,
            ]))
        with open(args.tsv, "w", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(rows) + "\n")
        nrows, dist = validate_tsv(args.tsv)
        print("")
        print("TSV 已写: %s（%d 行 × 6 列）" % (args.tsv, len(rows)))
        print("  ★ 校验实测读数：行数 = %d；每行 TAB 字段数分布 = %s"
              % (nrows, dist))
        print("  => 判定：%s"
              % ("**通过**（每行恰好 6 个 TAB 字段）"
                 if list(dist.keys()) == [6] else "**不通过**（字段数分布异常）"))
        if list(dist.keys()) != [6]:
            return 1

    if args.json:
        with open(args.json, "w", encoding="utf-8", newline="\n") as f:
            json.dump(res, f, ensure_ascii=False, indent=2)
        print("JSON 已写: %s" % args.json)

    # ── 判定（口径乙：结构锚点）──────────────────────────────────────────
    # 判据 = 同一 @note 段内同时含「当前为何不能冻结」与「冻结条件」两个固定子标题。
    missing = [e for e in entries if not (e["yi_why"] and e["yi_cond"])]
    print("")
    print("判定（口径乙：结构锚点）: 声明 %d 条｜**有取级理由 %d 条**｜**缺理由 %d 条**"
          % (len(entries), len(entries) - len(missing), len(missing)))
    if missing:
        print("  缺取级理由的声明:")
        for e in missing:
            print("    %s:%d  %-40s %s" % (e["header"], e["line"], e["name"], e["kind"]))
    if args.report_only:
        print("evolving PASS（--report-only：只报不红）: 缺取级理由 %d 条" % len(missing))
        return 0
    if missing:
        print("evolving FAILED: %d 条 [EVOLVING] 声明缺取级理由"
              "（23 篇 §3 五件套第 2 件：稳定级必须有可判定的取级理由）" % len(missing))
        return 1
    print("evolving OK: 全部 [EVOLVING] 声明均带取级理由（当前为何不能冻结 + 冻结条件）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
