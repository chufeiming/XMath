#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/covermatrix.py
模块:   门禁 G4（契约类）/ 19 篇 ↔ 20 篇 能力表一致性
职责:   比对 19 篇（功能覆盖矩阵，**进度**事实源）与 20 篇（全景总图，**范围**事实源）
        的层区段能力表：逐行配对 ⇒ 状态是否同步、是否双向缺行、是否歧义
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **本门禁兑现 19 篇第 19 行那句未落地的承诺**：「**匹配键**：`(层, 能力名)`。
   plancheck 逐行比对 20 篇 §2 与本篇，**多一行或少一行即红**」—— 实测
   `tools/plancheck.py` **全文零处涉及 19/20 篇比对**（它只做 00 篇 §7 索引一致性
   等四类结构检查）⇒ 那句承诺至今没有任何机器闸门兑现 ⇒ 本门禁就是它的兑现物。

   **为什么必须机器化**：19 篇记进度、20 篇记范围，**两篇的"状态"列必须逐项相等**
   （20 篇第 52 行：「每行的『状态』由 **19 篇维护**；本篇只声明**该项存在**及其落点」）
   ⇒ 任何一侧被单独改写（改了 19 篇忘改 20 篇，或反之）都会让两篇**静默失同步**
   ⇒ 人眼对账在 131 行规模上不可靠、也不可审计 ⇒ 必须有闸门。

   **配对口径（三段，顺序即优先级）**：
   ① **提示表**：人工配对，逐条列出（层 / 19 篇能力名 / 20 篇能力名 / 理由）。
      只收**任何名字规则都配不上**的对（两侧名称**无任何公共字符**）⇒ 这类对
      **必须显式登记**，不许藏在代码逻辑里（不可审计），也不许因此判成「缺行」
      （那会让门禁永久红）。命中时**必须打印理由**。
   ② **归一化同名**：剥 `**`、剥中英文括号内注释、压空白后**逐字相等** ⇒ 直接配对。
   ③ **层内最大权二分匹配**（剩余行）：相似度 = **max(四条规则)**，边权低于阈值的
      边**不存在**（⇒ 该行只能落进「缺行」）⇒ 这条规则让「短名 + 长名枚举」这种
      常见形态（19 篇「PRNG 族」↔ 20 篇「PRNG：PCG64DXSM / PCG64 / …」）配得上：
      **公共前缀占比** = len(最长公共前缀) / min(len(a), len(b))。

   **歧义判据 = 禁止该配对后重解**（全局最优口径，不是局部代理）：对每一对已配对项
   **临时禁止它再解一次**，若最优总权重**下降** ⇒ 该配对是唯一最优；若**不下降**
   ⇒ 存在等权次优解 ⇒ **判歧义，不猜**（报歧义 + 列出候选双方原文）。

   **为何不把「局部次佳拉开 ≥ 0.08」当绑定判据**：局部口径看不见**全局**最优解里
   那两个候选各自另有更合适的归属 ⇒ 会制造**假歧义**。实测（真实仓库 2026-10-24）：
   L8「PRNG 族」的局部次佳贴近度恰为 **0.000**（「PRNG：PCG64DXSM / …」与
   「PRNG 与 CSPRNG 在 API 层分离」都是 0.800）⇒ 局部口径判歧义 ⇒ **门禁永久红**；
   而全局口径判定总权重**下降** ⇒ 该配对唯一 ⇒ 真实仓库歧义数 **0**。
   ⇒ 绑定判据只取全局口径；局部贴近度**照算照打**（提示段）⇒ 差异可审计。

   **相似度阈值 0.50 的来历**：19 篇「特征值」↔ 20 篇「对称/非对称特征值」的最佳
   相似度 0.545、「数值微分三后端」↔「数值微分：复步长 / …」0.571 ⇒ 阈值取 0.50
   才配得上；再高 ⇒ 这两对落进「双向缺行」⇒ 门禁永久红。

   **非层区段不参与比对，但必须报出**：区段名与行数都打印 ⇒ 不静默忽略。
   非层区段 = 19 篇「门禁与工程资产」等、20 篇「缺口簇（C-01 …）」等 ⇒ 它们的
   "状态"不是能力状态（是工程资产状态 / 缺口簇状态），语义不同 ⇒ 混进比对会
   制造假红。

   **退出码沿用全仓统一语义**（tools/README.md §2）：0 通过 / 1 判红 /
   2 SKIPPED（**未跑**：文件缺失或扫描面为空 ⇒ **未跑不等于通过**）/ 3 用法错误。
   ★ **rev2 修正**：argparse 的用法错误自带 `SystemExit(2)` ⇒ **2 在本仓是
   SKIPPED（未跑）语义** ⇒ 直接透出会让 CI 把「用法错」读成「未跑」⇒ 现
   **在 `main()` 内部**捕获（★ 不能只靠 `__main__` 块的 `reconfigure`：那只在
   直接执行时生效，**import 路径仍有洞**）⇒ 其它用法错误归一到 **3**，
   `--help`（`SystemExit(0)`）⇒ **0**（帮助是正常用法，不该红）；argparse 自己
   打到 stdout/stderr 的诊断**保留**（不吞掉），只改退出码。

   **rev2 加严两类判红条件**（2026-10-24 独立复核方报出的 3 条待修之二、三）：
   ① **疑似非法状态符号** —— 数据行的判据是「该行至少有一个单元格等于五态符号
      之一」⇒ **某行的状态列被写成非法符号时，该行直接从扫描面消失**：单侧注入
      ⇒ 门禁报的是「20 篇有而 19 篇无」并指向**另一侧**的行号 ⇒ **被改坏的那一行
      本身从不出现在任何明细里**（归因误导）；双侧注入 ⇒ 两侧扫描面同时缩小 ⇒
      **门禁本体恒绿（假阴性）**。现补判据：区段内先定**状态列索引**（取该区段
      **已识别为数据行**的「首个五态符号所在列索引」；区段内无数据行 ⇒ 跳过该
      区段，不误报），再**只查状态列那一个单元格**（★ 不用「整行任一单元格非法」
      的宽判据：真实数据里 19 篇有 3 处、20 篇有 2 处「单字符非五态」单元格
      （表头首格「项 / 层 / 簇」、备注列的破折号 `—`）⇒ 宽判据会**误报 5 处**），
      排除**分隔行**、**表头行**（紧挨在分隔行**之前**的那一行）、已识别的数据行、
      以及**空单元格**（状态待填是合法形态）。
   ② **表块缺分隔行** —— 删掉某个表格的 `|---|---|` ⇒ GFM 里那块**塌成段落**
      （不再是表格）⇒ covermatrix 绿、plancheck 的「表格列数一致性」也看不见
      （删分隔行不改竖线数）⇒ **全仓没有任何门禁能看见这种腐烂**。现补判据：
      **连续以 `|` 开头的行**组成一个块（★ 代码块 ``` 内的竖线**不算**表格），
      块内无分隔行即判红；实测真实数据 19 篇 17 块 / 20 篇 20 块**全部有分隔行**
      ⇒ 该判据在真实数据上**零误报** ⇒ 不得放宽（不加「只查层区段」「只查有
      ≥N 行的块」这类豁免）。
   ⇒ 这两类是**加严**（新增判红条件）：**旧的判红条件只有三类**（状态未同步 /
     双向缺行 / 歧义配对）。

   **自测跑的是主流程用的同一批判定函数**（不复制第二份假实现）：合成夹具放在
   **TMPDIR**（缺省 `<root>/build/wave/tmp`，**不落共享 tmpfs**），跑完清理干净。
   自测含**变异有效性断言**（每个"把夹具改成坏的"的变异必须断言文本逐字不同 ⇒
   防"变异退化成恒等 ⇒ 反例其实还是正例 ⇒ 假绿"）与**阳性对照**（改状态后判定
   结果必须与改前不同 ⇒ 证明"状态"这一维度真的在起作用）。

   **只读**：本门禁**只读** 19/20 两篇，**不写、不改、不删**任何仓库文件。
依赖:   Python 3.8+（仅标准库 argparse/contextlib/difflib/io/os/re/shutil/
        sys/tempfile/typing）
导出:   CLI：covermatrix.py --root <目录> [--selftest]
不变量: 1) 0 = 两篇能力表逐项同步；1 = 有状态未同步 / 双向缺行 / 歧义；
        2) 2 = SKIPPED（文件缺失 / 扫描面为空 ⇒ **未跑不等于通过**）；3 = 用法错误；
        3) 非层区段**必须报出**（区段名 + 行数），不许静默忽略；
        4) 提示表命中必须打印理由；提示表配对**不算缺行**；
        5) 本门禁**只读**仓库文件；自测夹具只落 TMPDIR 且跑完清理；
        6) 配对结果**一对一**（每行至多配一次）；
        7) rev2 加严：疑似非法状态符号 / 表块缺分隔行**任一即红**（见说明）；
        8) argparse 用法错误 ⇒ **3**（不许透出 argparse 自带的 2 = SKIPPED 语义）；
           `--help` ⇒ **0**。
线程:   单线程（离线工具）
变更:
   2026-10-24  rev1  初版：19 篇 ↔ 20 篇 能力表一致性门禁（三段配对 + 四条
                  相似度规则 + 禁止重解判歧义 + 提示表 + 合成夹具自测）。
   2026-10-24  rev2  **加严**（受审计的判据变更，理由与旧值见说明）：新增两类
                  判红条件 —— ①「疑似非法状态符号」（单侧注入 ⇒ 归因误导；
                  **双侧注入 ⇒ 门禁恒绿的假阴性**，是本次修复的核心点）；
                  ②「表块缺分隔行」（删分隔行 ⇒ GFM 塌成段落 ⇒ 全仓无门禁可见）。
                  **旧值**：判红条件只有三类（状态未同步 / 双向缺行 / 歧义配对）；
                  **新判据在真实数据上零误报**（19 篇 17 块 / 20 篇 20 块全部有
                  分隔行；两篇零非法状态符号）。另修 argparse 用法错误的退出码
                  归一：**旧值** = argparse 自带 `SystemExit(2)`（⇒ 2 = SKIPPED
                  语义 ⇒ CI 把「用法错」读成「未跑」）；**新值** = 3 = EXIT_USAGE，
                  `--help` = 0。
==============================================================================*/
"""

import argparse
import contextlib
import difflib
import io
import os
import re
import shutil
import sys
import tempfile
from typing import Dict, List, NamedTuple, Optional, Sequence, Tuple

# dont_write_bytecode：门禁跑完不该在仓里落下 __pycache__（构建产物不入源码树）。
sys.dont_write_bytecode = True

# ── 退出码（与 tools/README.md §2 的统一语义一致）────────────────────────────
EXIT_PASS = 0
EXIT_FAIL = 1
EXIT_SKIP = 2
EXIT_USAGE = 3

# ── 被比对的两篇（相对仓库根，正斜杠）───────────────────────────────────────
DOC_19_REL = "txt/XMath/19_功能覆盖矩阵.md"
DOC_20_REL = "txt/XMath/20_全景架构与功能覆盖总图.md"

# 五态符号（19 篇 §0 图例）：未开始 / 骨架或部分实现 / 实现待加固 / 完成 / 移出。
STATE_SYMBOLS = ("●", "▲", "◐", "◯", "⊘")

# 五态符号的**码位串**（纯 ASCII）：诊断文案里要提到合法状态符号集合时用它，
# 不用原字符 —— 原字符里的 U+25D0 / U+25EF / U+2298 在 GBK 下不可编码，
# 打进管道输出会让门禁在 Windows 控制台上崩掉（同 tools/gbkscan.py 的口径）。
STATE_CODES = "U+25CF/U+25B2/U+25D0/U+25EF/U+2298"

# 诊断文案里的坏字符占位（与 tools/gbkscan.py 同口径：报码位，不打原字符）。
BAD_ENCODING = "gbk"

# 相似度阈值：边权低于此值 ⇒ 该边**不存在**（⇒ 该行落进「缺行」而不是硬配）。
# 0.50 的来历：19 篇「特征值」↔ 20 篇「对称/非对称特征值」的最佳相似度是 0.545、
# 「数值微分三后端」↔「数值微分：复步长 / …」是 0.571 ⇒ 阈值取 0.50 才配得上；
# 再高 ⇒ 这两对会变成「双向缺行」⇒ 门禁永久红。
MIN_WEIGHT = 0.50

# 配对提示表（人工配对，**逐条可审计**）：层 | 19 篇能力名 | 20 篇能力名 | 理由。
# 只收**任何名字规则都配不上**的对（两侧名称无任何公共字符 ⇒ 相似度恒为 0）。
# ★ 命中时必须在输出里打印「本对由提示表配对，理由：…」；★ 不得因此判成「缺行」。
PAIR_HINTS: Tuple[Tuple[str, str, str, str], ...] = (
    ("L8",
     "其它分布",
     "均匀 / 对数均匀 / 三角 / 伯努利 / 多项式",
     "19 篇该行备注列写明「五族齐备：`XmStats_Uniform` / `_LogUniform` / "
     "`_Triangular` / `_Bernoulli` / `_Multinomial`」⇒ 与 20 篇该行的五族"
     "**一一对应**；两侧名称**无任何公共字符**（相似度恒为 0）⇒ 任何名字规则都"
     "配不上 ⇒ 只能人工配对"),
)

# 自测临时目录基址（相对仓库根，正斜杠）；TMPDIR 环境变量优先。
TMP_SUBDIR = "build/wave/tmp"

# ── 区段标题与层键 ─────────────────────────────────────────────────────────
RE_H2 = re.compile(r"^##\s+(\d+)\.\s*(.+?)\s*$")
RE_H2_ANY = re.compile(r"^##\s+(.+?)\s*$")
RE_H3 = re.compile(r"^###\s+(\d+)\.(\d+)\s+(.+?)\s*$")
RE_H3_ANY = re.compile(r"^###\s+(.+?)\s*$")
RE_LAYER_NUM = re.compile(r"(?<![A-Za-z0-9])L(\d+)")
RE_LAYER_CROSS = re.compile(r"横切-([A-Za-z])")
RE_PAREN = re.compile(r"[（(][^）)]*[）)]")
RE_SEP = re.compile(r"[\s/、，,：:\-—–]+")
RE_CELL_SEP = re.compile(r":?-{2,}:?")

# ── 数据模型 ───────────────────────────────────────────────────────────────

class Row(NamedTuple):
    """能力表的一行（两篇同构）。"""
    layer: str        # 层键（L0..L11 / 横切-V / 横切-G）
    section: str      # 所属区段标题
    line: int         # 1-based 行号
    name: str         # 能力名原文（第 1 格）
    status: str       # 状态（行内第一个等于五态符号的单元格）


class Section(NamedTuple):
    """一个区段（层区段或非层区段）。"""
    title: str
    line: int
    layer: Optional[str]   # None = 非层区段
    n_rows: int             # 该区段里的**数据行**数
    tbl_rows: Tuple["TblRow", ...] = ()   # 该区段里的**表格行**（不含分隔行）


class TblRow(NamedTuple):
    """表格里的一行（非分隔行）。"""
    line: int
    text: str               # 原始行文本（诊断摘录用）
    cells: List[str]
    block: int              # 所属表块序号
    is_header: bool         # 表头行（紧挨在分隔行**之前**的那一行）
    is_data: bool           # 已识别的数据行（某格等于五态符号）
    sym_idx: Optional[int]  # 数据行：首个五态符号所在列索引


class TblBlock(NamedTuple):
    """一个**竖线块**（连续以 `|` 开头的行；代码块内的竖线不算表格）。"""
    index: int
    section: str
    first_line: int
    last_line: int
    n_sep: int              # 块内分隔行数（0 ⇒ 缺分隔行 ⇒ GFM 里塌成段落）
    n_data: int             # 块内数据行数
    data_idx: Optional[int] # 块内数据行的状态列索引（唯一时；None = 不唯一/无）


class BadState(NamedTuple):
    """疑似非法状态符号（状态列被写成非五态符号 ⇒ 该行从扫描面消失）。"""
    doc: str
    rel: str
    section: str
    line: int
    col: int                # 状态列索引
    cell: str               # 该单元格原文
    text: str               # 该行原文


class MissingSep(NamedTuple):
    """表块缺分隔行（GFM 里塌成段落 ⇒ 全仓无门禁能看见）。"""
    doc: str
    rel: str
    section: str
    first_line: int
    last_line: int


class Document(NamedTuple):
    """一篇文档的解析结果。"""
    label: str
    rel: str
    layer_rows: Tuple[Row, ...]
    sections: Tuple[Section, ...]
    blocks: Tuple[TblBlock, ...] = ()

    def nonlayer(self) -> Tuple[Section, ...]:
        return tuple(s for s in self.sections if s.layer is None)

    def n_nonlayer_rows(self) -> int:
        return sum(s.n_rows for s in self.sections if s.layer is None)


class Pair(NamedTuple):
    """一对配好的能力行。"""
    layer: str
    left: Row         # 19 篇
    right: Row        # 20 篇
    kind: str         # hint（提示表）/ exact（归一化同名）/ match（相似度匹配）
    weight: float
    reason: str       # 提示表理由（仅 kind == "hint"）


class Ambiguity(NamedTuple):
    """一个歧义配对（禁止该配对后重解 ⇒ 总权重不降 ⇒ 存在等权次优解）。"""
    layer: str
    left: Row
    right: Row
    best_total: float
    alt_total: float


class TightLocal(NamedTuple):
    """**局部**次佳贴近（提示，**不是判据**）：某行的最佳与次佳候选权重之差 < 0.08。

    为什么只作提示：局部口径把"这一行的两个候选很像"直接判歧义，但它看不见
    **全局**最优解里那两个候选各自另有更合适的归属 ⇒ 会制造**假歧义**。
    实测（真实仓库，2026-10-24）：L8「PRNG 族」的次佳贴近度恰为 0.000
    （「PRNG：PCG64DXSM / …」与「PRNG 与 CSPRNG 在 API 层分离」都是 0.800），
    局部口径会判歧义 ⇒ **门禁永久红**；而全局口径（禁止该配对后重解）判定
    总权重**下降** ⇒ 该配对唯一 ⇒ 不歧义 ⇒ 真实仓库歧义数 0。
    ⇒ 绑定判据只取**全局**口径；本项只作提示打印，使差异可审计。
    """
    layer: str
    row: Row
    best: float
    second: float


class Report(NamedTuple):
    """一次比对的完整结果。"""
    doc19: Document
    doc20: Document
    pairs: Tuple[Pair, ...]
    only19: Tuple[Row, ...]
    only20: Tuple[Row, ...]
    ambiguities: Tuple[Ambiguity, ...]
    hint_hits: Tuple[int, ...]     # 命中的提示表条目序号
    tight: Tuple[TightLocal, ...]  # 局部次佳贴近（提示，非判据）
    bad_states: Tuple[BadState, ...] = ()     # 疑似非法状态符号（rev2）
    missing_seps: Tuple[MissingSep, ...] = ()  # 表块缺分隔行（rev2）


# ── 解析 ───────────────────────────────────────────────────────────────────

def section_title(line: str) -> Optional[str]:
    """区段标题（`## N. 标题` / `### N.M 标题`）；不是区段则 None。

    `##` 与 `###` 都算区段边界：20 篇的「## 5. 缺口簇」与「### 4.1 四条超越点」
    都是**非层区段**，必须各自归属 ⇒ 否则 §5 的行会被挂到 §4.1 名下（归属错）。
    """
    for rex in (RE_H3, RE_H2, RE_H3_ANY, RE_H2_ANY):
        m = rex.match(line)
        if m:
            return m.group(len(m.groups()))
    return None


def layer_key(title: str) -> Optional[str]:
    """区段标题 → 层键；非层区段返回 None。

    层键口径：`L` + 数字（`L0`..`L11`）或 `横切-` + 字母（`横切-V` / `横切-G`）。
    ⚠ `L0-Core` 与 `L0-Arith` **同归 `L0`**（两篇口径相同 ⇒ 配对不受影响）。
    """
    m = RE_LAYER_CROSS.search(title)
    if m:
        return "横切-" + m.group(1).upper()
    m = RE_LAYER_NUM.search(title)
    if m:
        return "L" + m.group(1)
    return None


def is_separator(raw: str) -> bool:
    """该行是不是表格**分隔行**（所有单元格都匹配 `:?-{2,}:?`）。

    ⚠ `split_cells` 对分隔行返回 None —— 但「分隔行」与「非表格行」是**两件事**：
    分隔行是**表格结构的一部分**（缺了它，整块在 GFM 里塌成段落 ⇒ 全仓无门禁
    可见）⇒ 必须能单独识别，不能与「非表格行」混为一谈。
    """
    s = raw.strip()
    if not s.startswith("|"):
        return False
    cells = [c.strip() for c in s.strip("|").split("|")]
    return bool(cells) and all(RE_CELL_SEP.fullmatch(c) for c in cells if c)


def split_cells(raw: str) -> Optional[List[str]]:
    """markdown 表格行 → 单元格列表；分隔行（或空行）返回 None。"""
    s = raw.strip()
    if not s.startswith("|"):
        return None
    cells = [c.strip() for c in s.strip("|").split("|")]
    if all(RE_CELL_SEP.fullmatch(c) for c in cells if c):
        return None
    return cells


def symbol_index(cells: Sequence[str]) -> Optional[int]:
    """行内**第一个**等于五态符号的单元格下标（没有则该行不是数据行）。"""
    for i, c in enumerate(cells):
        if c in STATE_SYMBOLS:
            return i
    return None


def first_symbol(cells: Sequence[str]) -> Optional[str]:
    """行内**第一个**等于五态符号的单元格（没有则该行不是数据行）。"""
    idx = symbol_index(cells)
    if idx is None:
        return None
    return cells[idx]


def parse_document(text: str, label: str, rel: str) -> Document:
    """把一篇文档解析成区段 + 能力行 + 表格结构。

    数据行的判据：**该行至少有一个单元格等于五态符号之一** ⇒ 表头行、分隔行、
    普通说明行自动被排除（19 篇 §0 的图例表里单元格是 `` `◯` ``（带反引号），
    **不等于** `◯` ⇒ 自动不算数据行）。

    rev2 追加解析**表格结构**（两条新判据的输入面）：
      ① **竖线块**：连续以 `|` 开头的行组成一块（代码块 ``` 内的竖线不算表格）；
         块内无分隔行 ⇒ 「表块缺分隔行」。
      ② **表头行**：GFM 的表头在分隔行**之前** ⇒ 紧挨在分隔行**之前**的那一行
         是表头行（它的「状态」格是文字而非五态符号 ⇒ 必须排除，否则误报）。
         ⚠ 表头行**不是**分隔行之后的那一行 —— 分隔行之后紧跟的是**第一条数据
         行**（rev2 的判红目标恰恰可能是它 ⇒ 若按「分隔行之后」排除，会把要抓的
         那一行排除掉 ⇒ 判据自我失效）。
    """
    rows: List[Row] = []
    sections: List[Section] = []
    blocks: List[TblBlock] = []
    cur_title = ""
    cur_layer: Optional[str] = None
    cur_line = 0
    cur_rows = 0
    sec_tbl: List[TblRow] = []
    blk_rows: List[TblRow] = []
    blk_first = 0
    blk_last = 0
    blk_nsep = 0
    blk_section = ""
    in_code = False

    def close_block() -> None:
        """结束当前竖线块（行范围取块内首/末行，不靠上下文推断）。"""
        nonlocal blk_rows, blk_first, blk_last, blk_nsep
        if not blk_first:
            return
        data_idxs = set(r.sym_idx for r in blk_rows if r.is_data)
        blocks.append(TblBlock(len(blocks), blk_section, blk_first, blk_last,
                                blk_nsep,
                                len([r for r in blk_rows if r.is_data]),
                                data_idxs.pop() if len(data_idxs) == 1 else None))
        # 块的行**在收尾时**才并入区段（表头标记是在收尾前打的 ⇒ 必须用打过
        # 标记的那一份 ⇒ 提前并入会拿到未标记的旧副本 ⇒ 表头行会被误判成
        # 「非法状态符号」）。
        sec_tbl.extend(blk_rows)
        blk_rows = []
        blk_first = 0
        blk_last = 0
        blk_nsep = 0

    def close_section() -> None:
        """结束当前区段。"""
        nonlocal cur_rows, sec_tbl
        if cur_title:
            sections.append(Section(cur_title, cur_line, cur_layer, cur_rows,
                                    tuple(sec_tbl)))
        cur_rows = 0
        sec_tbl = []

    for lineno, raw in enumerate(text.split("\n"), 1):
        s = raw.strip()
        if s.startswith("```"):          # 代码块内的竖线不是表格
            in_code = not in_code
            close_block()
            continue
        if in_code:
            continue
        title = section_title(s)
        if title is not None:
            close_block()
            close_section()
            cur_title = title
            cur_layer = layer_key(title)
            cur_line = lineno
            continue
        if not s.startswith("|"):
            close_block()                # 非表格行 ⇒ 竖线块到此为止
            continue
        # ── 表格行 ────────────────────────────────────────────────────────
        if not blk_first:
            blk_first = lineno
            blk_section = cur_title
            blk_rows = []
        blk_last = lineno
        if is_separator(raw):
            blk_nsep += 1
            if blk_rows:
                # 紧挨在分隔行**之前**的那一行 = GFM 表头行 ⇒ 标记排除。
                blk_rows[-1] = blk_rows[-1]._replace(is_header=True)
            continue
        cells = split_cells(raw)
        if cells is None:                # 理论上不可达（分隔行已在上面对掉）
            continue
        sym_idx = symbol_index(cells)
        trow = TblRow(lineno, s, cells, len(blocks), False,
                      sym_idx is not None, sym_idx)
        blk_rows.append(trow)
        if sym_idx is None or not cur_title:
            continue
        cur_rows += 1
        if cur_layer is not None:
            rows.append(Row(cur_layer, cur_title, lineno, cells[0],
                             cells[sym_idx]))
    close_block()
    close_section()
    return Document(label, rel, tuple(rows), tuple(sections), tuple(blocks))


def read_text(path: str) -> Optional[str]:
    """读文件（UTF-8，坏字节替换）。文件不存在返回 None（⇒ SKIPPED，不崩）。"""
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            return f.read()
    except FileNotFoundError:
        return None
    except IsADirectoryError:
        return None


# ── 归一化与相似度 ─────────────────────────────────────────────────────────

def soft_name(name: str) -> str:
    """软归一化：剥 `**`、剥中英文括号内注释、压空白。"""
    s = name.replace("**", "")
    s = RE_PAREN.sub("", s)
    return re.sub(r"\s+", " ", s).strip()


def hard_name(name: str) -> str:
    """硬归一化：软归一化再去掉全部空白与分隔符（`/ 、 ， , ： : - — –`）。"""
    return RE_SEP.sub("", soft_name(name))


def common_prefix_len(a: str, b: str) -> int:
    """最长公共前缀长度。"""
    n = min(len(a), len(b))
    i = 0
    while i < n and a[i] == b[i]:
        i += 1
    return i


def similarity(a: str, b: str) -> float:
    """两条硬归一化串的相似度 = **max(四条规则)**。

    ① **前缀**：最长公共前缀 / max(len) —— 一串是另一串的前缀时为 1.0；
    ② **包含**：短串是长串的子串时取 len(短)/len(长)（**按长度比，不取 1.0**：
       取 1.0 会让「SVD」同时命中「秩判定SVD」「带误差界的随机化SVD」等一堆行 ⇒
       最大权匹配被等权边污染 ⇒ 歧义误报）；
    ③ **difflib ratio**；
    ④ **公共前缀占比**：最长公共前缀 / min(len) —— 「短名 + 长名枚举」形态
       （19 篇「PRNG 族」↔ 20 篇「PRNG：PCG64DXSM / PCG64 / …」）靠这条配得上。

    ⚠ ② 与 ④ 都是**通用规则**，不是为某几对特设的 hack：它们只吃"名字之间确有
    结构关系"这一事实 ⇒ 误配风险由**阈值**与**禁止重解判歧义**两道闸门兜住。
    """
    if not a or not b:
        return 0.0
    la, lb = len(a), len(b)
    p = common_prefix_len(a, b)
    s_prefix = p / float(max(la, lb))
    s_contain = 0.0
    if a in b or b in a:
        s_contain = min(la, lb) / float(max(la, lb))
    s_ratio = difflib.SequenceMatcher(None, a, b, autojunk=False).ratio()
    s_lcp_min = p / float(min(la, lb))
    return max(s_prefix, s_contain, s_ratio, s_lcp_min)


# ── 最大权二分匹配（匈牙利算法，O(n^3)；只用标准库）────────────────────────

def hungarian(cost: List[List[float]]) -> List[int]:
    """最小费用指派（行数 ≤ 列数）。返回 assign[row] = col。

    标准 O(n^3) 实现（Jarník / Kuhn-Munkres 的势函数写法）。
    """
    n = len(cost)
    m = len(cost[0])
    inf = float("inf")
    u = [0.0] * (n + 1)
    v = [0.0] * (m + 1)
    p = [0] * (m + 1)
    way = [0] * (m + 1)
    for i in range(1, n + 1):
        p[0] = i
        j0 = 0
        minv = [inf] * (m + 1)
        used = [False] * (m + 1)
        while True:
            used[j0] = True
            i0 = p[j0]
            delta = inf
            j1 = 0
            for j in range(1, m + 1):
                if used[j]:
                    continue
                cur = cost[i0 - 1][j - 1] - u[i0] - v[j]
                if cur < minv[j]:
                    minv[j] = cur
                    way[j] = j0
                if minv[j] < delta:
                    delta = minv[j]
                    j1 = j
            for j in range(0, m + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    minv[j] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while j0:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
    assign = [-1] * n
    for j in range(1, m + 1):
        if p[j] > 0:
            assign[p[j] - 1] = j - 1
    return assign


BIG_COST = 1.0e6


def weight_matrix(left: Sequence[Row], right: Sequence[Row],
                  forbid: Optional[Tuple[int, int]] = None) -> List[List[float]]:
    """相似度矩阵；低于阈值的边权为 0（= 该边不存在）。"""
    hl = [hard_name(r.name) for r in left]
    hr = [hard_name(r.name) for r in right]
    w: List[List[float]] = []
    for i in range(len(left)):
        row: List[float] = []
        for j in range(len(right)):
            if forbid is not None and forbid == (i, j):
                row.append(0.0)
                continue
            s = similarity(hl[i], hr[j])
            row.append(s if s >= MIN_WEIGHT else 0.0)
        w.append(row)
    return w


def solve_layer(left: Sequence[Row], right: Sequence[Row],
                forbid: Optional[Tuple[int, int]] = None
                ) -> Tuple[List[Tuple[int, int, float]], float]:
    """层内最大权匹配。返回 (选中边列表, 总权重)。

    权重低于阈值的边**不存在** ⇒ 对应行不参与配对（⇒ 落进「缺行」）。
    """
    n, m = len(left), len(right)
    if n == 0 or m == 0:
        return [], 0.0
    w = weight_matrix(left, right, forbid)
    if n <= m:
        cost = [[(-w[i][j]) if w[i][j] > 0 else BIG_COST for j in range(m)]
                for i in range(n)]
        assign = hungarian(cost)
        picked: Dict[int, int] = {}
        for i in range(n):
            j = assign[i]
            if j >= 0 and w[i][j] > 0:
                picked[i] = j
    else:
        cost = [[(-w[i][j]) if w[i][j] > 0 else BIG_COST for i in range(n)]
                for j in range(m)]
        tassign = hungarian(cost)
        picked = {}
        for j in range(m):
            i = tassign[j]
            if i >= 0 and w[i][j] > 0:
                picked[i] = j
    edges = [(i, picked[i], w[i][picked[i]]) for i in sorted(picked)]
    total = sum(e[2] for e in edges)
    return edges, total


# ── 配对（三段）────────────────────────────────────────────────────────────

def match_layer(left: Sequence[Row], right: Sequence[Row], layer: str
                ) -> Tuple[List[Pair], List[Row], List[Row], List[Ambiguity],
                           List[int], List[TightLocal]]:
    """层内配对。返回 (配对, 19 篇未配对行, 20 篇未配对行, 歧义列表,
    命中的提示表序号, 局部次佳贴近提示)。

    三段顺序即优先级：
    ① **提示表**（人工配对，豁免歧义判据 —— 它权重为 0 是**事实**不是"相似"）；
    ② **归一化同名**（直接配对，豁免歧义判据 —— 名字逐字相等谈不上歧义）；
    ③ **最大权匹配** + **禁止该配对后重解**判歧义（**全局**口径）。
    """
    pairs: List[Pair] = []
    used_l: set = set()
    used_r: set = set()
    hint_hits: List[int] = []
    tight: List[TightLocal] = []

    # ① 提示表
    for idx, (hl, hn19, hn20, reason) in enumerate(PAIR_HINTS):
        if hl != layer:
            continue
        li = None
        for i, r in enumerate(left):
            if i not in used_l and soft_name(r.name) == soft_name(hn19):
                li = i
                break
        ri = None
        for j, r in enumerate(right):
            if j not in used_r and soft_name(r.name) == soft_name(hn20):
                ri = j
                break
        if li is None or ri is None:
            continue
        pairs.append(Pair(layer, left[li], right[ri], "hint", 0.0, reason))
        used_l.add(li)
        used_r.add(ri)
        hint_hits.append(idx)

    # ② 归一化同名
    for i, a in enumerate(left):
        if i in used_l:
            continue
        for j, b in enumerate(right):
            if j in used_r:
                continue
            if soft_name(a.name) == soft_name(b.name):
                pairs.append(Pair(layer, a, b, "exact", 1.0, ""))
                used_l.add(i)
                used_r.add(j)
                break

    # ③ 最大权匹配 + 禁止重解判歧义
    rest_l = [i for i in range(len(left)) if i not in used_l]
    rest_r = [j for j in range(len(right)) if j not in used_r]
    ambiguities: List[Ambiguity] = []
    if rest_l and rest_r:
        sub_l = [left[i] for i in rest_l]
        sub_r = [right[j] for j in rest_r]
        edges, total = solve_layer(sub_l, sub_r)
        for (i, j, w) in edges:
            pairs.append(Pair(layer, sub_l[i], sub_r[j], "match", w, ""))
            used_l.add(rest_l[i])
            used_r.add(rest_r[j])
        # 局部次佳贴近（**提示，非判据**）：只看这一行的最佳与次佳候选。
        wmat = weight_matrix(sub_l, sub_r)
        for i in range(len(sub_l)):
            cands = sorted((wmat[i][j] for j in range(len(sub_r))), reverse=True)
            if len(cands) < 2:
                continue
            if cands[0] - cands[1] < 0.08:
                tight.append(TightLocal(layer, sub_l[i], cands[0], cands[1]))
        for (i, j, _w) in edges:
            alt_edges, alt_total = solve_layer(sub_l, sub_r, forbid=(i, j))
            if alt_total >= total - 1e-9:
                # 禁止这一对后总权重**不降** ⇒ 存在等权次优解 ⇒ 判歧义，不猜。
                ambiguities.append(Ambiguity(layer, sub_l[i], sub_r[j], total,
                                             alt_total))
    only_l = [left[i] for i in range(len(left)) if i not in used_l]
    only_r = [right[j] for j in range(len(right)) if j not in used_r]
    return pairs, only_l, only_r, ambiguities, hint_hits, tight


def detect_bad_states(doc: Document) -> List[BadState]:
    """疑似非法状态符号（rev2 判红条件之一）。

    **为什么必须有这条**：数据行的判据是「该行至少有一个单元格等于五态符号之一」
    ⇒ **状态列被写成非法符号时，整行从扫描面消失** ⇒ 单侧注入时报的是
    「20 篇有而 19 篇无」并指向**另一侧**的行号（**归因误导**：被改坏的那一行
    本身从不出现在任何明细里）；双侧注入 ⇒ 两侧扫描面同时缩小 ⇒ 门禁**恒绿**
    （假阴性）。

    **判据口径（只查状态列那一个单元格）**：
      ① **状态列索引** = 该区段**已识别为数据行**的「首个五态符号所在列索引」；
         区段内**没有数据行** ⇒ **跳过该区段**（不误报：19 篇 §0 图例表、
         20 篇 §3 / §4 / §4.1 / §6 都是这种形态）。
      ② **只查状态列那一个单元格** —— ★ 不用「整行任一单元格非法」的宽判据：
         真实数据里 19 篇有 3 处、20 篇有 2 处「单字符非五态」单元格（表头首格
         「项 / 层 / 簇」、备注列的破折号 `—`）⇒ 宽判据会**误报 5 处**。
      ③ 排除**分隔行**、**表头行**（紧挨在分隔行**之前**的那一行）、**已识别的
         数据行**、**空单元格**（状态待填是合法形态）。
      ④ **缺分隔行的块不重复报**：那块已由「表块缺分隔行」判红（它的「表头」行
         也不再是表头 ⇒ 报「状态」是**误导**）。
    """
    out: List[BadState] = []
    blk_by_idx = dict((b.index, b) for b in doc.blocks)
    for sec in doc.sections:
        data_rows = [r for r in sec.tbl_rows if r.is_data]
        if not data_rows:
            continue                     # 区段内无数据行 ⇒ 跳过（不误报）
        sec_idxs = set(r.sym_idx for r in data_rows)
        sec_idx = sec_idxs.pop() if len(sec_idxs) == 1 else None
        for r in sec.tbl_rows:
            if r.is_data or r.is_header:
                continue
            blk = blk_by_idx.get(r.block)
            if blk is not None and blk.n_sep == 0:
                continue                 # 缺分隔行的块另报，不重复
            idx = blk.data_idx if (blk is not None and blk.data_idx is not None) \
                else sec_idx
            if idx is None:
                continue                 # 状态列索引不唯一 ⇒ 不猜
            if len(r.cells) <= idx:
                continue
            cell = r.cells[idx]
            if cell == "" or cell in STATE_SYMBOLS:
                continue
            out.append(BadState(doc.label, doc.rel, sec.title, r.line, idx,
                                cell, r.text))
    return out


def detect_missing_seps(doc: Document) -> List[MissingSep]:
    """表块缺分隔行（rev2 判红条件之二）。

    **为什么必须有这条**：删掉某个表格的 `|---|---|` ⇒ GFM 里那块**塌成段落**
    （不再是表格）⇒ covermatrix 绿、plancheck 的「表格列数一致性」也看不见
    （删分隔行不改竖线数）⇒ **全仓没有任何门禁能看见这种腐烂**。

    **判据口径**：判定单位 = **连续以 `|` 开头的行**组成的块（代码块 ``` 内的竖线
    不算表格）；块内**没有分隔行** ⇒ 记一条，带**区段标题 + 行范围**。
    ⚠ 真实数据 19 篇 17 块 / 20 篇 20 块**全部有分隔行** ⇒ 零误报 ⇒ 该判据
    **不得放宽**（不加「只查层区段」「只查有 ≥N 行的块」这类豁免）。
    """
    return [MissingSep(doc.label, doc.rel, b.section, b.first_line, b.last_line)
            for b in doc.blocks if b.n_sep == 0]


def analyze(doc19: Document, doc20: Document) -> Report:
    """比对两篇的层区段能力表。"""
    left_by_layer: Dict[str, List[Row]] = {}
    right_by_layer: Dict[str, List[Row]] = {}
    for r in doc19.layer_rows:
        left_by_layer.setdefault(r.layer, []).append(r)
    for r in doc20.layer_rows:
        right_by_layer.setdefault(r.layer, []).append(r)
    layers = sorted(set(left_by_layer) | set(right_by_layer),
                    key=lambda k: (len(k), k))
    pairs: List[Pair] = []
    only19: List[Row] = []
    only20: List[Row] = []
    amb: List[Ambiguity] = []
    hits: List[int] = []
    tight: List[TightLocal] = []
    for layer in layers:
        p, ol, orr, a, h, t = match_layer(left_by_layer.get(layer, []),
                                         right_by_layer.get(layer, []), layer)
        pairs.extend(p)
        only19.extend(ol)
        only20.extend(orr)
        amb.extend(a)
        hits.extend(h)
        tight.extend(t)
    return Report(doc19, doc20, tuple(pairs), tuple(only19), tuple(only20),
                  tuple(amb), tuple(sorted(hits)), tuple(tight),
                  tuple(detect_bad_states(doc19) + detect_bad_states(doc20)),
                  tuple(detect_missing_seps(doc19) + detect_missing_seps(doc20)))


# ── 判定 ───────────────────────────────────────────────────────────────────

def mismatches(report: Report) -> List[Pair]:
    """配对成功但状态不相等的对。"""
    return [p for p in report.pairs if p.left.status != p.right.status]


def decide(report: Report) -> int:
    """判定退出码（0 通过 / 1 判红）。

    判红的五类（rev2 **加严**：旧的三类 = 状态未同步 / 双向缺行 / 歧义配对）：
    状态未同步、双向缺行、歧义配对、**疑似非法状态符号**、**表块缺分隔行**。
    """
    if (mismatches(report) or report.only19 or report.only20
            or report.ambiguities or report.bad_states or report.missing_seps):
        return EXIT_FAIL
    return EXIT_PASS


def collect(root: str) -> Tuple[Optional[Report], str]:
    """读两篇并比对。返回 (报告, 跳过原因)；扫描面缺失 ⇒ (None, 原因)。"""
    texts = {}
    for doc in (DOC_19_REL, DOC_20_REL):
        path = os.path.join(root, doc.replace("/", os.sep))
        body = read_text(path)
        if body is None:
            return None, "文件不存在或不可读: %s" % doc
        texts[doc] = body
    doc19 = parse_document(texts[DOC_19_REL], "19 篇", DOC_19_REL)
    doc20 = parse_document(texts[DOC_20_REL], "20 篇", DOC_20_REL)
    if not doc19.layer_rows:
        return None, "19 篇解析不出任何层区段数据行（层区段标题 = `## N. <标题>`）"
    if not doc20.layer_rows:
        return None, "20 篇解析不出任何层区段数据行（层区段标题 = `### N.M <标题>`）"
    return analyze(doc19, doc20), ""


# ── 输出 ───────────────────────────────────────────────────────────────────

def _fmt_sections(sections: Sequence[Section]) -> str:
    return "、".join("「%s」(%d 行)" % (s.title, s.n_rows) for s in sections)


def _side(doc_label: str) -> str:
    """文档标签 → 紧凑短名（"19 篇" -> "19篇"）：明细行与既有 "19篇第N行" 同口径。"""
    return doc_label.replace(" ", "")


def _safe_text(text: str) -> str:
    """把 GBK 不可编码的字符换成 `<U+XXXX>` 占位。

    **为什么**：诊断文案里要摘录**原文**（可能是被改坏的那一行）⇒ 原文里可能有
    U+25D0 / U+25EF / U+2298 之类 GBK 不可编码的字符 ⇒ 直接打进 stdout，在
    Windows 控制台（区域编码 gbk）下会抛 UnicodeEncodeError ⇒ **门禁崩掉**
    （崩在"有发现"的那一刻是最坏的一类失效）。口径与 tools/gbkscan.py 一致：
    报**码位**，不打原字符。
    """
    out: List[str] = []
    for ch in text:
        try:
            ch.encode(BAD_ENCODING)
        except UnicodeEncodeError:
            out.append("<U+%04X>" % ord(ch))
        else:
            out.append(ch)
    return "".join(out)


def render(report: Report) -> List[str]:
    """把报告渲染成人可读的行（也是 CI 的稳定输出面）。"""
    out: List[str] = []
    mis = mismatches(report)
    out.append("  扫描面:")
    for doc in (report.doc19, report.doc20):
        layer_secs = [s for s in doc.sections if s.layer is not None]
        keys: List[str] = []
        for s in layer_secs:
            if s.layer and s.layer not in keys:
                keys.append(s.layer)
        out.append("    %s %s" % (doc.label, doc.rel))
        out.append("      层区段 %d 个（层键 %d 个：%s），层区段数据行 %d"
                   % (len(layer_secs), len(keys), "、".join(keys),
                      len(doc.layer_rows)))
        out.append("      非层区段 %d 个：%s"
                   % (len(doc.nonlayer()), _fmt_sections(doc.nonlayer())))
        out.append("        ⇒ 非层区段数据行 %d（**不参与比对**，但已报出，不静默忽略）"
                   % doc.n_nonlayer_rows())
    kinds = {"hint": 0, "exact": 0, "match": 0}
    for p in report.pairs:
        kinds[p.kind] = kinds.get(p.kind, 0) + 1
    out.append("  配对: %d 对（提示表 %d / 归一化同名 %d / 相似度匹配 %d）"
               % (len(report.pairs), kinds["hint"], kinds["exact"], kinds["match"]))
    out.append("  配对提示表（人工配对，逐条可审计）:")
    if not PAIR_HINTS:
        out.append("    （空）")
    for idx, (hl, hn19, hn20, reason) in enumerate(PAIR_HINTS):
        hit = "命中" if idx in report.hint_hits else "未命中"
        out.append("    [%s] %s | %s | %s" % (hit, hl, hn19, hn20))
        out.append("           理由: %s" % reason)
    out.append("  判定:")
    out.append("    状态未同步 %d 条" % len(mis))
    out.append("    19 篇有而 20 篇无 %d 条" % len(report.only19))
    out.append("    20 篇有而 19 篇无 %d 条" % len(report.only20))
    out.append("    歧义配对 %d 条" % len(report.ambiguities))
    out.append("    疑似非法状态符号 %d 条" % len(report.bad_states))
    out.append("    表块缺分隔行 %d 条" % len(report.missing_seps))
    out.append("  明细（状态未同步）:")
    if not mis:
        out.append("    （无）")
    for p in mis:
        out.append("    %-8s | %-40s | 19=%s 20=%s | 19篇第%d行 / 20篇第%d行"
                   % (p.layer, p.left.name[:38], p.left.status, p.right.status,
                      p.left.line, p.right.line))
    out.append("  明细（19 篇有而 20 篇无）:")
    if not report.only19:
        out.append("    （无）")
    for r in report.only19:
        out.append("    %-8s | %-40s | 19=%s | 19篇第%d行" % (r.layer, r.name[:38],
                                                             r.status, r.line))
    out.append("  明细（20 篇有而 19 篇无）:")
    if not report.only20:
        out.append("    （无）")
    for r in report.only20:
        out.append("    %-8s | %-40s | 20=%s | 20篇第%d行" % (r.layer, r.name[:38],
                                                             r.status, r.line))
    out.append("  明细（歧义配对）:")
    if not report.ambiguities:
        out.append("    （无）")
    for a in report.ambiguities:
        out.append("    %-8s | %-40s <=> %-40s | 禁配后重解总权重 %.4f -> %.4f"
                   % (a.layer, a.left.name[:38], a.right.name[:38],
                      a.best_total, a.alt_total))
        out.append("           候选 19 篇: %s" % a.left.name)
        out.append("           候选 20 篇: %s" % a.right.name)
    out.append("  明细（疑似非法状态符号；合法集合 = %s）:" % STATE_CODES)
    if not report.bad_states:
        out.append("    （无）")
    for b in report.bad_states:
        out.append("    %s第%d行 | %-40s | 状态列（第%d列）= \"%s\""
                   % (_side(b.doc), b.line, b.section, b.col, _safe_text(b.cell)))
        out.append("      原文: %s" % _safe_text(b.text))
    out.append("  明细（表块缺分隔行；GFM 里该块塌成段落）:")
    if not report.missing_seps:
        out.append("    （无）")
    for m in report.missing_seps:
        out.append("    %s第%d-%d行 | %-40s | 无分隔行（%d 行）"
                   % (_side(m.doc), m.first_line, m.last_line, m.section,
                      m.last_line - m.first_line + 1))
    out.append("  提示（局部次佳贴近，**非判据**；歧义只由全局的"
               "「禁止该配对后重解」裁决）:")
    if not report.tight:
        out.append("    （无）")
    for t in report.tight:
        out.append("    %-8s | %-40s | 局部最佳 %.3f 次佳 %.3f（贴近度 %.3f）"
                   % (t.layer, t.row.name[:38], t.best, t.second, t.best - t.second))
    out.append("  明细（相似度匹配的配对，供审计）:")
    matched = [p for p in report.pairs if p.kind == "match"]
    if not matched:
        out.append("    （无）")
    for p in matched:
        out.append("    %-8s | %-32s <=> %-46s | 相似度 %.3f"
                   % (p.layer, p.left.name[:30], p.right.name[:44], p.weight))
    out.append("  明细（提示表配对）:")
    hinted = [p for p in report.pairs if p.kind == "hint"]
    if not hinted:
        out.append("    （无）")
    for p in hinted:
        out.append("    本对由提示表配对，理由：%s" % p.reason)
        out.append("      %s | %s <=> %s" % (p.layer, p.left.name, p.right.name))
    total = (len(mis) + len(report.only19) + len(report.only20)
             + len(report.ambiguities) + len(report.bad_states)
             + len(report.missing_seps))
    out.append("  covermatrix: %d 处不一致（状态未同步 %d + 双向缺行 %d + 歧义 %d"
               " + 非法状态符号 %d + 缺分隔行 %d）"
               % (total, len(mis), len(report.only19) + len(report.only20),
                  len(report.ambiguities), len(report.bad_states),
                  len(report.missing_seps)))
    return out


def run_gate(root: str) -> int:
    """跑一次门禁，返回退出码。"""
    print("covermatrix G4 19 篇 \u2194 20 篇 能力表一致性门禁")
    print("  根目录: %s" % root)
    report, why = collect(root)
    if report is None:
        print("  covermatrix SKIPPED: %s" % why)
        print("              未跑不等于通过：本门禁当前什么都没检查")
        return EXIT_SKIP
    for line in render(report):
        print(line)
    rc = decide(report)
    if rc == EXIT_PASS:
        print("  covermatrix OK: 两篇能力表逐项同步（%d 对）" % len(report.pairs))
    else:
        print("  covermatrix FAILED: 两篇能力表未同步 / 状态符号非法 / 表块缺分隔行"
              "（20 篇第 52 行：状态由 19 篇维护 \u21d2 两篇必须逐项相等）")
    return rc


# ── 自测 ───────────────────────────────────────────────────────────────────

FIXTURE_19 = """# 19 —— 合成夹具（covermatrix 自测用）

## 0. 图例与键

| 符号 | 含义 |
|---|---|
| `◯` | 未开始 |

## 1. L0-Core（契约底座）

| 能力 | 状态 | 断言锚 | 备注 |
|---|---|---|---|
| 错误码分段与严重级 | ▲ | `a.cpp` | 甲 |
| 两段式失败契约 | ◐ | `b.cpp` | 乙 |
| 作用域分配器 | ▲ | `c.cpp` | 丙 |

## 2. L8 随机数与统计

| 能力 | 状态 | 断言锚 | 备注 |
|---|---|---|---|
| PRNG 族 | ▲ | `d.cpp` | 丁 |
| **PRNG 与 CSPRNG 分离** | ▲ | `g.cpp` | 庚 |
| 其它分布 | ▲ | `e.cpp` | 戊 |

## 3. 门禁与工程资产（**非能力**）

| 项 | 状态 | 断言锚 | 备注 |
|---|---|---|---|
| 门禁清单 | ● | `f.cpp` | 己 |
"""

FIXTURE_20 = """# 20 —— 合成夹具（covermatrix 自测用）

## 2. 能力全集

### 2.1 L0-Core（契约底座）

| 能力 | 落点 | 状态 |
|---|---|---|
| 错误码分段与严重级 | `Core/Status.h` | ▲ |
| 两段式失败契约（容量查询 + 填充） | `Core/Status.h` | ◐ |
| 作用域分配器 | `Core/Mem.h` | ▲ |

### 2.2 L8 随机数与统计

| 能力 | 落点 | 状态 |
|---|---|---|
| PRNG：PCG64DXSM（默认）/ PCG64 / xoshiro256++ / Philox / SplitMix64（播种） | `Stats/Random.h` | ▲ |
| **PRNG 与 CSPRNG 在 API 层分离** | `Stats/Random.h` | ▲ |
| 均匀 / 对数均匀 / 三角 / 伯努利 / 多项式 | `Stats/Distribution.h` | ▲ |
"""

# 反例 B：删掉 19 篇的一行（⇒ 20 篇多一行 ⇒ 「20 篇有而 19 篇无」）。
MUT_DELETE_ROW_19 = ("| 作用域分配器 | ▲ | `c.cpp` | 丙 |\n", "")
# 反例 C：制造一对**等权候选** ⇒ 禁止重解后总权重不降 ⇒ 歧义。
MUT_AMBIGUOUS_19 = ("| 其它分布 | ▲ | `e.cpp` | 戊 |",
                    "| 判别能力 | ▲ | `e.cpp` | 戊 |")
MUT_AMBIGUOUS_20 = ("| 均匀 / 对数均匀 / 三角 / 伯努利 / 多项式 | `Stats/Distribution.h` | ▲ |",
                    "| 判别能力甲 | `Stats/Distribution.h` | ▲ |\n"
                    "| 判别能力乙 | `Stats/Distribution.h` | ▲ |")


def write_fixture(root: str, text19: str, text20: str) -> None:
    """把合成夹具写进临时根（**绝不写进仓库**）。"""
    for rel, body in ((DOC_19_REL, text19), (DOC_20_REL, text20)):
        path = os.path.join(root, rel.replace("/", os.sep))
        parent = os.path.dirname(path)
        if parent and not os.path.isdir(parent):
            os.makedirs(parent, exist_ok=True)
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write(body)


def run_fixture(root: str) -> Tuple[int, str]:
    """在夹具根上跑**主流程同一批函数**，返回 (退出码, 输出文本)。"""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = run_gate(root)
    return rc, buf.getvalue()


def selftest_tmp_base(root: str) -> Tuple[str, bool]:
    """自测临时目录基址：TMPDIR 优先，缺省落仓库内 build/wave/tmp。

    返回 (基址, 是否由本次自测新建)。
    ⚠ **不落 /tmp 共享 tmpfs**（多进程共享的 tmpfs 上残留半截文件会互相污染）。
    """
    env = os.environ.get("TMPDIR")
    if env:
        base = env
    else:
        base = os.path.join(root, TMP_SUBDIR.replace("/", os.sep))
    existed = os.path.isdir(base)
    if not existed:
        os.makedirs(base, exist_ok=True)
    return base, not existed


def selftest(root: str) -> int:
    """判据自测：正例必须符合预期、反例必须被抓住。

    跑的是**真实实现**（同一套解析 / 配对 / 判定函数），不是复制的假版本。
    """
    failures = 0
    total = 0

    def expect(cond: bool, desc: str) -> None:
        nonlocal failures, total
        total += 1
        if not cond:
            failures += 1
            print("selftest FAILED %s" % desc)

    base, base_created = selftest_tmp_base(root)
    fixture = tempfile.mkdtemp(prefix="xmath_covermatrix_", dir=base)
    try:
        # ── S1 正例：两篇完全一致 ⇒ rc = 0 ────────────────────────────────
        write_fixture(fixture, FIXTURE_19, FIXTURE_20)
        rc0, out0 = run_fixture(fixture)
        expect(rc0 == EXIT_PASS, "S1 正例：两篇一致必须 rc=0（实得 %d）" % rc0)
        expect("0 处不一致" in out0, "S1 正例：汇总行必须报 0 处不一致")
        expect("状态未同步 0 条" in out0, "S1 正例：状态未同步必须为 0 条")

        # ── S2 解析面自证（合成夹具）：行数 / 区段归属 ─────────────────────
        rep0, _ = collect(fixture)
        expect(rep0 is not None, "S2：合成夹具必须解析出报告")
        if rep0 is not None:
            expect(len(rep0.doc19.layer_rows) == 6,
                   "S2：19 篇夹具层区段 6 行（实得 %d）" % len(rep0.doc19.layer_rows))
            expect(len(rep0.doc20.layer_rows) == 6,
                   "S2：20 篇夹具层区段 6 行（实得 %d）" % len(rep0.doc20.layer_rows))
            expect(rep0.doc19.n_nonlayer_rows() == 1,
                   "S2：19 篇夹具非层区段 1 行（实得 %d）" % rep0.doc19.n_nonlayer_rows())
            expect(rep0.doc20.n_nonlayer_rows() == 0,
                   "S2：20 篇夹具非层区段 0 行（实得 %d）" % rep0.doc20.n_nonlayer_rows())
            expect("门禁与工程资产" in out0,
                   "S2：非层区段的区段名必须被报出（不许静默忽略）")

        # ── S3 ★「短名 + 长名枚举」形态必须配得上（防相似度规则被改坏）────
        if rep0 is not None:
            prng = [p for p in rep0.pairs
                    if p.left.name == "PRNG 族"
                    and "PCG64DXSM" in p.right.name]
            expect(len(prng) == 1,
                   "S3：「PRNG 族」↔「PRNG：PCG64DXSM / …」必须配得上（实得 %d 对）"
                   % len(prng))
            expect(not rep0.only19 and not rep0.only20,
                   "S3：短名+长名枚举形态不得落进缺行")
        sim_prng = similarity(hard_name("PRNG 族"),
                              hard_name("PRNG：PCG64DXSM（默认）/ PCG64 / "
                                        "xoshiro256++ / Philox / SplitMix64（播种）"))
        expect(sim_prng >= MIN_WEIGHT,
               "S3：公共前缀占比规则必须让「PRNG 族」过阈值（实得 %.3f）" % sim_prng)
        if rep0 is not None:
            # 「PRNG 族」在局部口径下次佳贴近度为 0（两个候选都是 0.800）⇒
            # **局部口径会误判歧义 ⇒ 门禁永久红** ⇒ 绑定判据只取全局口径。
            tight_names = [t.row.name for t in rep0.tight]
            expect("PRNG 族" in tight_names,
                   "S3：局部次佳贴近必须被**报出**（提示，非判据）")
            amb_names = [a.left.name for a in rep0.ambiguities]
            expect("PRNG 族" not in amb_names,
                   "S3：局部贴近**不得**判成歧义（歧义只由全局口径裁决）")
            expect(len(rep0.ambiguities) == 0,
                   "S3：全局口径下正例不得有歧义（实得 %d）" % len(rep0.ambiguities))

        # ── S4 ★ 提示表：命中、打印理由、且**不算缺行** ───────────────────
        if rep0 is not None:
            hinted = [p for p in rep0.pairs if p.kind == "hint"]
            expect(len(hinted) == 1,
                   "S4：提示表必须命中 1 对（实得 %d 对）" % len(hinted))
            if hinted:
                expect(hinted[0].left.name == "其它分布"
                       and "均匀" in hinted[0].right.name,
                       "S4：提示表配对必须是「其它分布」↔「均匀 / …」")
            expect("本对由提示表配对，理由：" in out0,
                   "S4：提示表配对必须打印理由")
            expect(len(rep0.only19) == 0 and len(rep0.only20) == 0,
                   "S4：提示表配对**不算缺行**")
            expect(rep0.hint_hits == (0,), "S4：命中条目序号必须被记账")

        # ── S5 反例 A：改一个状态 ⇒ rc = 1 且报「状态未同步」──────────────
        bad19 = FIXTURE_19.replace("| 错误码分段与严重级 | ▲ |",
                                    "| 错误码分段与严重级 | ● |")
        expect(bad19 != FIXTURE_19, "S5 变异有效性：状态变异必须逐字改变文本")
        write_fixture(fixture, bad19, FIXTURE_20)
        rc1, out1 = run_fixture(fixture)
        expect(rc1 == EXIT_FAIL, "S5 反例 A：状态不同步必须 rc=1（实得 %d）" % rc1)
        expect("状态未同步 1 条" in out1, "S5 反例 A：必须报「状态未同步 1 条」")
        expect(rc1 != rc0, "S5 阳性对照：改状态必须改变判定结果")

        # ── S6 反例 B：删掉 19 篇的一行 ⇒ rc = 1 且报「缺行」──────────────
        bad19b = FIXTURE_19.replace(MUT_DELETE_ROW_19[0], MUT_DELETE_ROW_19[1])
        expect(bad19b != FIXTURE_19, "S6 变异有效性：删行变异必须逐字改变文本")
        write_fixture(fixture, bad19b, FIXTURE_20)
        rc2, out2 = run_fixture(fixture)
        expect(rc2 == EXIT_FAIL, "S6 反例 B：缺行必须 rc=1（实得 %d）" % rc2)
        expect("20 篇有而 19 篇无 1 条" in out2, "S6 反例 B：必须报「缺行」")
        expect(rc2 != rc0, "S6 阳性对照：删行必须改变判定结果")

        # ── S7 反例 C：等权候选 ⇒ rc = 1 且报「歧义」──────────────────────
        amb19 = FIXTURE_19.replace(MUT_AMBIGUOUS_19[0], MUT_AMBIGUOUS_19[1])
        amb20 = FIXTURE_20.replace(MUT_AMBIGUOUS_20[0], MUT_AMBIGUOUS_20[1])
        expect(amb19 != FIXTURE_19, "S7 变异有效性：歧义变异（19 篇）必须逐字改变文本")
        expect(amb20 != FIXTURE_20, "S7 变异有效性：歧义变异（20 篇）必须逐字改变文本")
        write_fixture(fixture, amb19, amb20)
        rc3, out3 = run_fixture(fixture)
        expect(rc3 == EXIT_FAIL, "S7 反例 C：歧义必须 rc=1（实得 %d）" % rc3)
        expect("歧义配对 1 条" in out3, "S7 反例 C：必须报「歧义配对」")
        expect(rc3 != rc0, "S7 阳性对照：歧义必须改变判定结果")

        # ── S8 ★ 判定语义自证：故意改 N 处 ⇒ 不一致条数必须**恰好** N ─────
        semi19 = FIXTURE_19.replace("| 错误码分段与严重级 | ▲ |",
                                     "| 错误码分段与严重级 | ● |") \
                             .replace("| PRNG 族 | ▲ |", "| PRNG 族 | ◐ |")
        expect(semi19 != FIXTURE_19, "S8 变异有效性：语义自证的变异必须逐字改变文本")
        write_fixture(fixture, semi19, FIXTURE_20)
        rc4, out4 = run_fixture(fixture)
        expect(rc4 == EXIT_FAIL, "S8：故意改 2 处状态必须 rc=1（实得 %d）" % rc4)
        expect("状态未同步 2 条" in out4,
               "S8：状态不一致条数必须**恰好**等于故意改动的条数 2")

        # ── S9 退出码语义：文件缺失 ⇒ 2（未跑不等于通过）──────────────────
        empty = tempfile.mkdtemp(prefix="xmath_covermatrix_empty_", dir=base)
        try:
            rc5, out5 = run_fixture(empty)
            expect(rc5 == EXIT_SKIP, "S9：文件缺失必须 rc=2（实得 %d）" % rc5)
            expect("未跑不等于通过" in out5, "S9：SKIPPED 必须打「未跑不等于通过」")
        finally:
            shutil.rmtree(empty, ignore_errors=True)

        # ── S10 用法错误：根目录不存在 ⇒ 3 ────────────────────────────────
        rc6 = main(["--root", os.path.join(base, "不存在的目录")])
        expect(rc6 == EXIT_USAGE, "S10：根目录不存在必须 rc=3（实得 %d）" % rc6)

        # ── S11 解析面自证（真实仓库）：层区段行数 / 非层区段行数与区段名 ──
        real, why = collect(root)
        expect(real is not None, "S11：真实仓库必须解析出报告（%s）" % why)
        if real is not None:
            expect(len(real.doc19.layer_rows) == 131,
                   "S11：19 篇真实层区段 131 行（实得 %d；若为有意的结构变更，"
                   "请同步更新本基线）" % len(real.doc19.layer_rows))
            expect(len(real.doc20.layer_rows) == 131,
                   "S11：20 篇真实层区段 131 行（实得 %d；若为有意的结构变更，"
                   "请同步更新本基线）" % len(real.doc20.layer_rows))
            expect(real.doc19.n_nonlayer_rows() == 10,
                   "S11：19 篇真实非层区段 10 行（实得 %d）"
                   % real.doc19.n_nonlayer_rows())
            expect(real.doc20.n_nonlayer_rows() == 10,
                   "S11：20 篇真实非层区段 10 行（实得 %d）"
                   % real.doc20.n_nonlayer_rows())
            expect(len(real.doc19.nonlayer()) > 0 and len(real.doc20.nonlayer()) > 0,
                   "S11：两篇的非层区段都必须被识别并报出")
            rlines = "\n".join(render(real))
            for sec in real.doc20.nonlayer():
                if sec.n_rows > 0:
                    expect(sec.title in rlines,
                           "S11：非层区段名「%s」必须出现在输出里" % sec.title)

        # ── S12 ★ 真实仓库检出能力自证：改动副本里的一处状态 ⇒ 必须判红 ───
        # 目的：证明本门禁**真的读到了真实文档**且**真的能抓住腐烂**，而不是
        # 只在合成夹具上自说自话。
        try:
            src19 = read_text(os.path.join(root, DOC_19_REL.replace("/", os.sep)))
            src20 = read_text(os.path.join(root, DOC_20_REL.replace("/", os.sep)))
        except Exception:                                   # pragma: no cover
            src19 = src20 = None
        if src19 and src20:
            mutated = _mutate_first_status(src20)
            expect(mutated is not None and mutated != src20,
                   "S12 变异有效性：真实 20 篇的状态变异必须逐字改变文本")
            if mutated is not None:
                copy_root = tempfile.mkdtemp(prefix="xmath_covermatrix_real_",
                                             dir=base)
                try:
                    write_fixture(copy_root, src19, mutated)
                    rc7, out7 = run_fixture(copy_root)
                    expect(rc7 == EXIT_FAIL,
                           "S12：真实文档里改一处状态必须判红（实得 %d）" % rc7)
                    expect("状态未同步 1 条" in out7,
                           "S12：必须报「状态未同步 1 条」")
                finally:
                    shutil.rmtree(copy_root, ignore_errors=True)

        # ── S13 临时目录：落 TMPDIR / build/wave/tmp，且跑完清理干净 ─────
        expect(os.path.isdir(fixture), "S13：临时目录必须真实存在（自测期间）")
        expect(os.path.commonpath([os.path.abspath(base),
                                    os.path.abspath(fixture)]) ==
               os.path.abspath(base),
               "S13：临时目录必须落在 %s 之内" % base)

        # ── rev2 新增用例（覆盖三条待修）──────────────────────────────────
        def has_line(text: str, *needles: str) -> bool:
            """输出里是否存在**同时**含全部关键字的一行（行级断言，避免误命中）。"""
            for line in text.split("\n"):
                if all(n in line for n in needles):
                    return True
            return False

        # ── S14 ★ 用法错误 ⇒ 归一到 3（argparse 自带的是 2 = SKIPPED 语义）──
        # 2 在本仓是 **SKIPPED（未跑）** ⇒ 透出 argparse 的 SystemExit(2) 会让
        # CI 把「用法错」读成「未跑」⇒ 必须归一到 EXIT_USAGE。
        err_buf = io.StringIO()
        with contextlib.redirect_stderr(err_buf):
            rc_usage = main(["--bogus-flag"])
        expect(rc_usage == EXIT_USAGE,
               "S14：未知参数必须 rc=3（实得 %d）" % rc_usage)
        expect(rc_usage != EXIT_SKIP,
               "S14：用法错误不得返回 2（2 = SKIPPED「未跑」语义）")
        expect("usage" in err_buf.getvalue().lower(),
               "S14：argparse 的诊断输出必须保留（不许吞掉）")

        # ── S15 ★ --help ⇒ 0（帮助是正常用法，不该红）─────────────────────
        help_buf = io.StringIO()
        with contextlib.redirect_stdout(help_buf):
            rc_help = main(["--help"])
        expect(rc_help == EXIT_PASS,
               "S15：--help 必须 rc=0（实得 %d）" % rc_help)
        expect("usage" in help_buf.getvalue().lower(),
               "S15：--help 必须打印帮助（argparse 的输出不许吞掉）")

        # ── S16 ★ 单侧状态列写成非法符号 ⇒ 判红且**指到那一行** ─────────
        # 旧口径：被改坏的那行从扫描面消失 ⇒ 只报「20 篇有而 19 篇无」并指向
        # **另一侧**的行号 ⇒ 归因误导 ⇒ 新判据必须指到**原行**。
        bad19 = FIXTURE_19.replace("| 错误码分段与严重级 | ▲ |",
                                    "| 错误码分段与严重级 | X |")
        expect(bad19 != FIXTURE_19,
               "S16 变异有效性：非法状态符号变异必须逐字改变文本")
        bad_lines = [i + 1 for i, l in enumerate(bad19.split("\n"))
                     if "| 错误码分段与严重级 | X |" in l]
        expect(len(bad_lines) == 1,
               "S16：注入必须只改一处（实得 %d 处）" % len(bad_lines))
        bad_line = bad_lines[0] if bad_lines else -1
        write_fixture(fixture, bad19, FIXTURE_20)
        rc8, out8 = run_fixture(fixture)
        expect(rc8 == EXIT_FAIL,
               "S16：状态列非法符号必须 rc=1（实得 %d）" % rc8)
        expect("疑似非法状态符号 1 条" in out8,
               "S16：必须报「疑似非法状态符号 1 条」")
        expect(has_line(out8, "19篇", "第%d行" % bad_line),
               "S16：必须指到被改坏那一行的行号（19篇第%d行）" % bad_line)
        expect("19篇第%d行" % bad_line in out8,
               "S16：明细行必须含可 grep 的「19篇第%d行」" % bad_line)
        expect("| 错误码分段与严重级 | X |" in out8,
               "S16：必须给出那一行的原文摘录")

        # ── S17 ★ 双侧同时非法符号 ⇒ **也要判红**（旧口径恒绿 = 假阴性）───
        bad19d = FIXTURE_19.replace("| 错误码分段与严重级 | ▲ |",
                                    "| 错误码分段与严重级 | X |")
        bad20d = FIXTURE_20.replace(
            "| 错误码分段与严重级 | `Core/Status.h` | ▲ |",
            "| 错误码分段与严重级 | `Core/Status.h` | X |")
        expect(bad19d != FIXTURE_19,
               "S17 变异有效性：非法状态符号变异（19 篇）必须逐字改变文本")
        expect(bad20d != FIXTURE_20,
               "S17 变异有效性：非法状态符号变异（20 篇）必须逐字改变文本")
        write_fixture(fixture, bad19d, bad20d)
        rc9, out9 = run_fixture(fixture)
        expect(rc9 == EXIT_FAIL,
               "S17：两侧同时非法符号必须 rc=1（旧口径恒绿 ⇒ 这是修好的假阴性）")
        expect("疑似非法状态符号 2 条" in out9,
               "S17：必须报 2 条非法状态符号（两侧各一条）")
        # 旧的三类判据必须**仍为 0** ⇒ 证明「红」来自新判据而不是旧判据。
        expect("状态未同步 0 条" in out9,
               "S17：旧判据「状态未同步」必须仍为 0（红必须来自新判据）")
        expect("19 篇有而 20 篇无 0 条" in out9,
               "S17：旧判据「19 篇有而 20 篇无」必须仍为 0")
        expect("20 篇有而 19 篇无 0 条" in out9,
               "S17：旧判据「20 篇有而 19 篇无」必须仍为 0（两侧同时坏 ⇒ 不缺行）")
        expect("歧义配对 0 条" in out9,
               "S17：旧判据「歧义配对」必须仍为 0")

        # ── S18 ★ 删掉分隔行 ⇒ 判红且报出该块的行范围 ────────────────────
        # 旧口径：GFM 里那块塌成段落 ⇒ covermatrix 绿、plancheck 也看不见 ⇒
        # 全仓无门禁能看见这种腐烂。
        nosep = FIXTURE_19.replace("|---|---|---|---|\n", "", 1)
        expect(nosep != FIXTURE_19,
               "S18 变异有效性：删分隔行变异必须逐字改变文本")
        pipe_lines = [i + 1 for i, l in enumerate(nosep.split("\n"))
                      if l.strip().startswith("|")]
        expect(len(pipe_lines) == 15,
               "S18：夹具里应有 15 行竖线行（实得 %d）" % len(pipe_lines))
        # 竖线行分四块：图例 3 行（合法）/ L0 4 行（缺分隔行）/ L8 5 行 / §3 3 行。
        lo, hi = pipe_lines[3], pipe_lines[6]
        write_fixture(fixture, nosep, FIXTURE_20)
        rc10, out10 = run_fixture(fixture)
        expect(rc10 == EXIT_FAIL,
               "S18：表块缺分隔行必须 rc=1（实得 %d）" % rc10)
        expect("表块缺分隔行 1 条" in out10,
               "S18：必须报「表块缺分隔行 1 条」")
        expect(has_line(out10, "19篇", "第%d-%d行" % (lo, hi)),
               "S18：必须报出该块的行范围（第%d-%d行）" % (lo, hi))
        expect("19篇第%d-%d行" % (lo, hi) in out10,
               "S18：明细行必须含可 grep 的「19篇第%d-%d行」" % (lo, hi))

        # ── S19 ★ 阳性对照：原样不改 ⇒ 必须绿（证明「红」不是环境坏）──────
        write_fixture(fixture, FIXTURE_19, FIXTURE_20)
        rc11, out11 = run_fixture(fixture)
        expect(rc11 == EXIT_PASS,
               "S19：原样必须 rc=0（实得 %d）" % rc11)
        expect("疑似非法状态符号 0 条" in out11,
               "S19：原样不得有非法状态符号")
        expect("表块缺分隔行 0 条" in out11,
               "S19：原样不得有缺分隔行的表块")
        # 真实仓库上的零误报自证（覆盖面）：两篇当前**零**非法状态符号、
        # **零**缺分隔行的表块 ⇒ 新判据在真实数据上零误报。
        real2, why2 = collect(root)
        expect(real2 is not None, "S19：真实仓库必须解析出报告（%s）" % why2)
        if real2 is not None:
            expect(len(real2.bad_states) == 0,
                   "S19：真实仓库不得有非法状态符号（实得 %d 条）"
                   % len(real2.bad_states))
            expect(len(real2.missing_seps) == 0,
                   "S19：真实仓库不得有缺分隔行的表块（实得 %d 条）"
                   % len(real2.missing_seps))
            expect(len(real2.doc19.blocks) == 17 and len(real2.doc20.blocks) == 20,
                   "S19：真实仓库竖线块数 19篇17 / 20篇20（实得 %d / %d）"
                   % (len(real2.doc19.blocks), len(real2.doc20.blocks)))

        # ── S20 ★ 代码块内的竖线**不算**表格（修 3 的排除项必须被守住）────
        # 代码块 ``` 里出现竖线 ⇒ 既不是表块（不得报「缺分隔行」）、也不是
        # 表格行（不得报「非法状态符号」）。
        code19 = FIXTURE_19.replace(
            "## 3. 门禁与工程资产（**非能力**）",
            "```\n| 伪表格 | 无 | 无 |\n| 伪表格二 | 无 | 无 |\n```\n\n"
            "## 3. 门禁与工程资产（**非能力**）")
        expect(code19 != FIXTURE_19,
               "S20 变异有效性：注入代码块必须逐字改变文本")
        write_fixture(fixture, code19, FIXTURE_20)
        rc12, out12 = run_fixture(fixture)
        expect(rc12 == EXIT_PASS,
               "S20：代码块内的竖线不得被当成表块（实得 rc=%d）" % rc12)
        expect("表块缺分隔行 0 条" in out12,
               "S20：代码块内的竖线不得触发「表块缺分隔行」")
        expect("疑似非法状态符号 0 条" in out12,
               "S20：代码块内的竖线不得触发「疑似非法状态符号」")
    finally:
        shutil.rmtree(fixture, ignore_errors=True)
        if base_created:
            try:
                os.rmdir(base)
            except OSError:
                pass
    expect(not os.path.exists(fixture), "S13：临时目录跑完必须清理干净")

    if failures:
        print("selftest FAILED: %d/%d 例失败" % (failures, total))
        return EXIT_FAIL
    print("selftest OK: %d 例全部符合预期（正例必须符合 / 反例必须被抓住）" % total)
    return EXIT_PASS


def _mutate_first_status(text: str) -> Optional[str]:
    """把第一处数据行的状态改掉（用于真实仓库检出能力自证）。"""
    lines = text.split("\n")
    for i, line in enumerate(lines):
        cells = split_cells(line)
        if cells is None:
            continue
        sym = first_symbol(cells)
        if sym is None:
            continue
        idx = cells.index(sym)
        new = "●" if sym != "●" else "◯"
        cells[idx] = new
        lines[i] = "| " + " | ".join(cells) + " |"
        return "\n".join(lines)
    return None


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
    """门禁入口。**返回整数退出码**（不抛 SystemExit）。

    rev2：argparse 的用法错误自带 `SystemExit(2)` ⇒ **2 在本仓是 SKIPPED（未跑）
    语义**（「未跑 ≠ 通过」）⇒ 直接透出会让 CI 把「用法错」读成「未跑」⇒ 这里
    **在 main() 内部**捕获并归一：
      - `--help` ⇒ argparse `SystemExit(0)` ⇒ **0**（帮助是正常用法，不该红）；
      - 其它用法错误（未知参数、`--root` 缺值 …）⇒ **3**（EXIT_USAGE）。
    argparse 自己打到 stdout/stderr 的诊断**保留**（不吞掉），只改退出码。

    ⚠ 捕获点必须在 `main()` **内部**：只靠 `__main__` 块的 `_fix_stdio()` 只在
    直接执行时生效 ⇒ **import 路径仍有洞**（复核方已指出）。
    """
    ap = argparse.ArgumentParser(
        description="XMath 19 篇 ↔ 20 篇 能力表一致性门禁：逐行配对并校验状态是否同步")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（正反例 + 合成夹具），不比对真实文档")
    try:
        args = ap.parse_args(list(argv) if argv is not None else None)
    except SystemExit as exc:
        code = exc.code
        if code is None or code == 0:
            return EXIT_PASS          # --help 等正常用法
        return EXIT_USAGE             # 用法错误 ⇒ 3（不许透出 2 = SKIPPED）

    root = os.path.abspath(args.root)
    if args.selftest:
        if not os.path.isdir(root):
            print("ERROR: 仓库根不存在: %s" % root)
            return EXIT_USAGE
        return selftest(root)

    if not os.path.isdir(root):
        print("ERROR: 仓库根不存在: %s" % root)
        return EXIT_USAGE
    return run_gate(root)


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
