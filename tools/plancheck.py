#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/plancheck.py
模块:   门禁 G4（结构检查）
职责:   L007 盒式头 / L014 守卫名三轮 / 目录扇出 / 文档索引一致性 / 设计稿表格结构 / 公共头↔实现镜像
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   本门禁管**结构**，不管代码风格（那是 lint.py 的事）。
   六件判据：
     ① L007 盒式头七字段 + 识别串（与 lint.py 同一实现，不复制第二份）；
     ② L014 守卫名三轮判定（形态 → 唯一性 → 路径派生）；
     ③ 目录扇出阈值（src 软 8/硬 12、include 软 12/硬 20、tests+tools 软 8/硬 12、
        **tools/gates 软 16/硬 24**）；
     ④ **文档索引一致性**（XMath 专属，XK 没有）：txt/XMath/00 总纲 §7 的索引表
        与 txt/XMath/ 实际 .md 文件逐一对齐；
     ⑤ **设计稿表格结构一致性**（XMath 专属，2026-10-23 新增）：同一张表的每一行
        的**未转义竖线数**必须与表头一致（内容里的竖线须写成 `\|`）⇒ 否则该行会被
        markdown **撕裂成更多列**、渲染错列；
     ⑥ **公共头 ↔ 实现镜像（函数级）**（XMath 专属）：公共头的每个公开函数声明
        必须在 src/ 有定义，或在头里被显式标注"未实现"。
   ①②③ 是"结构债"的三种经典形态；④⑤⑥ 是**文档与代码互相钉死**的三道——
   XK 的 plancheck 只做结构检查，文档索引表与实际文件可以长期对不上而不被发现。
   **⑤ 的必要性**：markdown 表格用竖线分列 ⇒ 单元格里的绝对值记号 `|f'|`、C 的 `||`、
   位或 `flags |=` 会被当成列分隔符 ⇒ **行数不变、内容不少**，读者看到的却是列与列
   对不上 ⇒ 而**任何门禁都看不见它**（门禁不看 markdown 渲染）⇒ ⇒ 必须机器化。
   **⑥ 的声明抽取器不在本文件里**（rev2 起）：它取自 tools/gates/ghostapi.py，
   **单一真值源**——两件门禁各写一套解析器，必然出现"这个门禁说 110、那个门禁
   说 130"的静默分叉，而分叉的方向恰好是"少查的那件门禁全绿"。
   **抗 TOCTOU（rev3）**：门禁与并行组员同时跑在同一棵树上，组员删文件会让
   "列目录 -> 读文件"之间的窗口里文件消失 => 未捕获的 FileNotFoundError =>
   **门禁崩掉**（退出码非 0、无任何报告）。故读点统一走 tools/xmfs.py 的缓存
   （**只吞 FileNotFoundError**，权限/编码错误照旧抛出），消失的文件被记进
   台账并在汇总里报出来。本门禁的判据一半是**内容类**（盒式头、守卫名）、
   一半是**集合类**（扇出计数、文档索引、守卫名唯一性、公共头集合）——
   集合类判据按**新集合**重新判断：消失的文件从集合里剔除，既不当成"少一个
   文件所以更绿"（那是把判据放宽了），也不留在集合里造假红。
依赖:   Python 3.8+（仅标准库 argparse/os/re/sys/tempfile + 同目录 lint.py
        与 depscan.py + **tools/gates/ghostapi.py**（声明抽取器的单一真值源）
        + **tools/xmfs.py**（抗 TOCTOU 读点基元，只用标准库））
导出:   CLI：plancheck.py --root <源码根> [--selftest]
不变量: 1) 扫描面为空时退出码 2（未跑不等于通过）；2) 扇出豁免只做减法，
        资格由四条硬核对判定，核对不过照样计入；3) 镜像判据在公共头尚未落地
        时整体 SKIPPED，不得误判为红（并行期不许假红）；4) 镜像判据的抽取器
        取不到时**判红**（判据失效的默认方向是保守的一侧，不是"没查就是过"）；
        5) 列举后文件消失 => 跳过该文件并计数，**不得崩**（其它 IO 错误照旧抛出）。
线程:   单线程（离线工具）
变更:
   2026-10-20  rev1  初版（门禁体系第一批骨架）。
   2026-10-21  rev2  镜像判据改用 ghostapi 的抽取器（修"参数表跨行"漏检）；
                tools/gates/ 扇出独立阈值（软 16 / 硬 24，旧值 8/12）。
   2026-10-21  rev3  读点统一走 tools/xmfs.py（抗 TOCTOU：文件消失即跳过并
                计数、不崩；集合类判据按新集合判断）+ 端到端自测。
==============================================================================*/
"""

import argparse
import os
import re
import sys
import tempfile
from typing import Dict, List, NamedTuple, Optional, Sequence, Set, Tuple

# 同目录的 lint.py 是**唯一一份**盒式头/声明识别实现，import 复用而不是复制。
# dont_write_bytecode：门禁跑完不该在仓里落下 __pycache__（构建产物不入源码树）。
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lint  # noqa: E402  (路径已就位)
import depscan  # noqa: E402  (白名单是唯一一份，plancheck 只核对不复制)
import xmfs  # noqa: E402  (抗 TOCTOU 读点基元：只用标准库，是依赖图的叶子)

# 公开声明的抽取器取自 tools/gates/ghostapi.py（**单一真值源**，见盒式头说明）。
# 为什么不自己再写一份：镜像判据此前用 lint.iter_fn_declarations 抽取声明，
# 而那个抽取器要求分号与标识符同行 ⇒ **参数表跨行**的公开声明全部漏掉
# （Linalg 的 QR/SVD/TriSolve 等处实测 21 条）。漏掉的声明一旦变成幽灵
# （有声明无定义，调用即链接失败），plancheck 会静默放过。
# 抽不到时**判红**（判据失效的默认方向是保守的一侧），不是"没查就是过"。
try:
    from gates import ghostapi  # noqa: E402  (tools/ 已在 sys.path 上)
except ImportError:  # pragma: no cover - 降级路径
    ghostapi = None  # type: ignore[assignment]

# ── 常量 ───────────────────────────────────────────────────────────────────

# 扇出阈值（软阈 = 登记台账，硬阈 = 必须建聚合子目录）。
FANOUT_SRC_SOFT = 8
FANOUT_SRC_HARD = 12
FANOUT_INC_SOFT = 12
FANOUT_INC_HARD = 20
FANOUT_TOOL_SOFT = 8
FANOUT_TOOL_HARD = 12
# tools/gates/ 是**门禁的设计归属目录**（00 篇 §5 已登记，tools/README.md §1
# 已写明"门禁本体一律在 tools/gates/"），门禁数量增长是**预期内**的 ⇒ 它该有
# 自己的额度，而不是靠"登记豁免"顶（豁免是负债登记，不是额度；把门禁本体登记
# 成豁免还会被 FANOUT_EXEMPT 第③条硬核对直接判红）。
# **旧值：tools/ 根与 tools/gates/ 共用 8/12**（本次变更前）。阈值是受审计的变更，
# 理由与旧值都记在这里，README 的阈值表也印着同一组数。
FANOUT_GATES_SOFT = 16
FANOUT_GATES_HARD = 24
FANOUT_HEADROOM = 2        # 距硬阈不足这么多名额时额外告警（悬崖要提前出声）

CPP_EXTS = (".h", ".hpp", ".hh", ".cpp", ".cc", ".cxx")

# ── 目录扇出豁免台账 ───────────────────────────────────────────────────────
# 键 = 相对仓库根的路径，值 = **非空**的登记理由。
# 本表**不是额度**：每条都要过四条硬核对，且每次运行复现一行 WARN。
#
# **当前为空，且这是对的**：硬核对第④条要求"扣除豁免后仍超软阈"，否则条目判红。
# tools/ 根当前只有 5 个 .py（4 件门禁 + 1 个编排器），扣除豁免后 4 件，
# 远在软阈 8 以内 ⇒ 任何登记在此时都是**无必要的额度**。
# 什么时候该登记：tools/ 扇出真的逼近软阈时（例如批次 2 的门禁落进 tools/gates/
# 后 tools/ 根仍只有 5 件，但若再把门禁放回 tools/ 根），再按下面的口径登记：
#   "tools/verify.py": "门禁清单的唯一真值源（编排入口，不是门禁本体）"
# 登记前先确认①理由非空 ②文件存在 ③不是门禁本体 ④扣除后仍超软阈。
FANOUT_EXEMPT: Dict[str, str] = {}

RE_IFNDEF = re.compile(r"^\s*#\s*ifndef\s+([A-Za-z_]\w*)")
RE_DEFINE = re.compile(r"^\s*#\s*define\s+([A-Za-z_]\w*)")
RE_PRAGMA_ONCE = re.compile(r"^\s*#\s*pragma\s+once")

# verify.py 的 GATES 数据表里每件门禁的 `script="xxx.py"` 字段。
# 字符类含路径分隔符：门禁进子目录（tools/gates/）后原正则匹配不到它，
# 下方"豁免不得指向门禁本体"的反向判据会静默漏掉这一件。
RE_GATE_SCRIPT = re.compile(r'script\s*=\s*"([A-Za-z_][\w./\\]*\.py)"')

# 文档索引节标题（00 篇 §7）。标题可能带后缀（如「## 7. 文档索引（唯一）」），
# 故只匹配前缀，不锚定行尾。
RE_DOC_SECTION = re.compile(r"^##\s*7[.、]?\s*文档索引", re.M)
RE_NEXT_SECTION = re.compile(r"^##\s", re.M)


class Issue(NamedTuple):
    rel: str
    line: int
    rule: str
    level: str          # "ERROR" | "WARN"
    detail: str

    def text(self) -> str:
        return "%s:%d %s %s" % (self.rel, self.line, self.rule, self.detail)


def read_text(path: str) -> str:
    """严格读（UTF-8，坏字节替换）。门禁不因编码问题崩掉。

    抗 TOCTOU 的读点走 tools/xmfs.py 的 XmSourceCache.get（只吞
    FileNotFoundError）；本函数保留为**低层读**，自测靠替换它来模拟"列举后、
    读取前被并行删除"。
    """
    return xmfs.read_text(path)


def new_cache() -> xmfs.XmSourceCache:
    """本门禁的读点缓存（读点经 tools/xmfs.py 的统一安全入口）。"""
    return xmfs.XmSourceCache(tool="plancheck", reader=lambda path: read_text(path))


def rel_of(root: str, path: str) -> str:
    return os.path.relpath(path, root).replace("\\", "/")


def list_headers(root: str, cache: Optional[xmfs.XmSourceCache] = None
                 ) -> List[Tuple[str, str]]:
    """列出全部 .h/.hpp：(相对路径, 绝对路径)。

    **集合类判据按新集合判断**：已消失的文件不进集合——守卫名唯一性、镜像判据
    的公共头集合都是**以文件集合为分母**的判据，把消失的文件留在集合里会造出
    假红（"守卫名与另一个头重名"，可那个头已经不存在了）。
    """
    if cache is None:
        cache = new_cache()
    out: List[Tuple[str, str]] = []
    for base in ("include", "src", "tests", "tools"):
        base_dir = os.path.join(root, base)
        if not os.path.isdir(base_dir):
            continue
        for dirpath, dirs, files in os.walk(base_dir):
            dirs.sort()
            for name in sorted(files):
                if not name.endswith((".h", ".hpp")):
                    continue
                full = os.path.join(dirpath, name)
                out.append((rel_of(root, full), full))
    return cache.existing_set(out)


# ── ① L007 盒式头 ─────────────────────────────────────────────────────────

def check_box_headers(root: str, cache: Optional[xmfs.XmSourceCache] = None
                      ) -> Tuple[List[Issue], List[Issue]]:
    """盒式头七字段 + 识别串（复用 lint.py 的唯一实现）。

    **内容类判据**：文件在列举后消失 ⇒ 它已不存在 ⇒ 不再可能违反"自己缺哪个
    字段" ⇒ 跳过（但已被记进消失台账，汇总里会报出来）。
    """
    if cache is None:
        cache = new_cache()
    errors: List[Issue] = []
    warns: List[Issue] = []
    for rel, full in list_headers(root, cache):
        raw = cache.get(rel, full)
        if raw is None:
            continue                            # 文件已消失：跳过，不崩
        for v in lint.check_box_header(rel, raw):
            errors.append(Issue(v.rel, v.line, v.rule, "ERROR", v.detail))
    for base in ("src", "tests", "tools"):
        base_dir = os.path.join(root, base)
        if not os.path.isdir(base_dir):
            continue
        for dirpath, dirs, files in os.walk(base_dir):
            dirs.sort()
            for name in sorted(files):
                if not name.endswith((".cpp", ".cc", ".cxx", ".py")):
                    continue
                full = os.path.join(dirpath, name)
                rel = rel_of(root, full)
                raw = cache.get(rel, full)
                if raw is None:
                    continue                    # 文件已消失：跳过，不崩
                for v in lint.check_box_header(rel, raw):
                    errors.append(Issue(v.rel, v.line, v.rule, "ERROR", v.detail))
    return errors, warns


# ── ② L014 守卫名三轮判定 ─────────────────────────────────────────────────

def guard_for(rel: str) -> str:
    """L014：守卫名 = `XMATH_` + 头相对其**模块根**的路径（分隔符换 _、大写、缀 _H）。

    include/XMath/A/B.h → XMATH_A_B_H   （舍掉 include/XMath/ 前缀）
    src/A/B.h            → XMATH_A_B_H   （舍掉 src/ 前缀）
    tests/A/B.h          → XMATH_TESTS_A_B_H
    tools/A/B.h          → XMATH_TOOLS_A_B_H
    """
    parts = rel.replace("\\", "/").split("/")
    if parts[0] == "include":
        if len(parts) > 2 and parts[1] == "XMath":
            parts = ["XMATH"] + parts[2:]
        else:
            parts = ["XMATH"] + parts[1:]
    elif parts[0] in ("tests", "tools"):
        parts = ["XMATH", parts[0].upper()] + parts[1:]
    else:
        parts = ["XMATH"] + parts[1:]
    stem = parts[-1]
    for ext in (".hpp", ".hh", ".h"):
        if stem.endswith(ext):
            stem = stem[:-len(ext)]
            break
    segs = [p.upper() for p in parts[:-1]] + [stem.upper()]
    return "_".join(segs) + "_H"


def check_guards(root: str, cache: Optional[xmfs.XmSourceCache] = None
                ) -> Tuple[List[Issue], List[Issue]]:
    """L014：每个 .h 恰有一种守卫形态，且守卫名由路径派生、跨头唯一。

    **三轮的顺序是纪律**：
      第一轮 形态（并存 / 皆无 / #define 未配对 / 纯 #pragma once）；
      第二轮 唯一性（**必须独立于路径判定先做**——若在"与路径不符"处就
                continue，两个不合规但撞名的头只会各报一次路径问题，重名
                这一事实反被淹没，而重名才是真正会静默吞掉内容的那个后果）；
      第三轮 路径派生。
    本仓**禁纯 `#pragma once`**：守卫名要能当契约被静态校验，
    `#pragma once` 没有宏名，无从校验、无从比对唯一性。

    **集合类判据**：第二、三轮以"全部头"为集合；已消失的头不进集合（否则会
    造出"守卫名与一个已经不存在的头重名"的假红）。
    """
    if cache is None:
        cache = new_cache()
    errors: List[Issue] = []
    warns: List[Issue] = []
    found: List[Tuple[str, str]] = []          # (rel, 守卫名)

    # 第一轮：形态
    for rel, full in list_headers(root, cache):
        raw = cache.get(rel, full)
        if raw is None:
            continue                            # 文件已消失：跳过，不崩
        lines = raw.split("\n")
        guard = None
        paired = False
        for i, ln in enumerate(lines):
            m = RE_IFNDEF.match(ln)
            if not m:
                continue
            guard = m.group(1)
            paired = any(RE_DEFINE.match(x) and RE_DEFINE.match(x).group(1) == guard
                         for x in lines[i + 1:])
            break
        has_pragma = any(RE_PRAGMA_ONCE.match(ln) for ln in lines)
        if guard and has_pragma:
            errors.append(Issue(rel, 1, "L014", "ERROR",
                                "`#pragma once` 与 `#ifndef` 守卫并存（二者择一，"
                                "否则等于没有守卫）"))
            continue
        if has_pragma:
            errors.append(Issue(rel, 1, "L014", "ERROR",
                                "本仓禁用纯 `#pragma once`，须用 `#ifndef`/`#define` "
                                "路径派生守卫（00 篇 ADR-11：守卫名须可被工具静态推导）"))
            continue
        if not guard:
            errors.append(Issue(rel, 1, "L014", "ERROR",
                                "缺少 include guard（须 `#ifndef`/`#define` 路径派生守卫）"))
            continue
        if not paired:
            errors.append(Issue(rel, 1, "L014", "ERROR",
                                "`%s` 无配对的 `#define`" % guard))
            continue
        found.append((rel, guard))

    # 第二轮：唯一性（与路径判定相互独立）
    owners: Dict[str, str] = {}
    for rel, guard in found:
        if guard in owners:
            errors.append(Issue(rel, 1, "L014", "ERROR",
                                "守卫 `%s` 与 %s 重名（同名守卫会静默吞掉其一首："
                                "后者的 #ifndef 恒假）" % (guard, owners[guard])))
            continue
        owners[guard] = rel

    # 第三轮：路径派生
    for rel, guard in found:
        want = guard_for(rel)
        if guard != want:
            errors.append(Issue(rel, 1, "L014", "ERROR",
                                "守卫 `%s` 与路径不符，应为 `%s`（守卫名须由完整路径派生）"
                                % (guard, want)))
    return errors, warns


# ── ③ 目录扇出 ────────────────────────────────────────────────────────────

def fanout_thresholds(rel: str) -> Tuple[int, int]:
    """按**目录相对路径**选（软阈, 硬阈）。计数与豁免自检共用这一处口径。

    入参是目录的**相对路径**（"src"、"src/Core"、"tools"、"tools/gates"），
    不是树的首段：目录路径在顶层树下没有尾斜杠（"tools" 而非 "tools/"），
    按前缀匹配会全部落空——那正是"tools/ 扇出根本没被计数"这类静默失效的来源。

    **为什么改口径（rev2）**：阈值要能区分 `tools/` 根与 `tools/gates/`。
    旧口径只收"树的首段"，两者同为 "tools" ⇒ 只能共用一组阈值，而门禁的
    设计归属目录不该与编排器目录同额度（理由与旧值见 FANOUT_GATES_* 处的注释）。
    """
    parts = rel.replace("\\", "/").split("/")
    tree = parts[0]
    if tree == "include":
        return FANOUT_INC_SOFT, FANOUT_INC_HARD
    if tree == "src":
        return FANOUT_SRC_SOFT, FANOUT_SRC_HARD
    if tree == "tests":
        return FANOUT_TOOL_SOFT, FANOUT_TOOL_HARD
    if tree == "tools":
        if len(parts) >= 2 and parts[1] == "gates":
            return FANOUT_GATES_SOFT, FANOUT_GATES_HARD
        return FANOUT_TOOL_SOFT, FANOUT_TOOL_HARD
    return FANOUT_SRC_SOFT, FANOUT_SRC_HARD


def countable_exts(tree: str) -> Tuple[str, ...]:
    """该树里计入扇出的同类文件后缀。"""
    if tree == "include":
        return (".h", ".hpp")
    if tree == "tools":
        return (".py",)
    return CPP_EXTS


def tree_of(rel: str) -> str:
    """目录相对路径所属的树（首段）。"""
    return rel.replace("\\", "/").split("/")[0]


def check_fanout(root: str, exempt: Optional[Dict[str, str]] = None,
                 cache: Optional[xmfs.XmSourceCache] = None
                 ) -> Tuple[List[Issue], List[Issue]]:
    """目录扇出（软阈告警 / 硬阈判红 / 余量 <=2 悬崖告警）。

    豁免只在这里**做减法**，不做"谁有资格豁免"的判断：资格由
    check_fanout_exempt 逐条核对，核对不过的那条照样计入。
    减法与核对分开，是为了让"少算一个文件"必须先在台账里留下可核对的理由。

    **集合类判据按新集合判断**：扇出计数以"该目录下的同类文件集合"为判据，
    已消失的文件不进集合（它已经不在那个目录里了）——既不当成"少一个文件所以
    更绿"（那是把判据放宽了），也不留在集合里造出"其实没超阈"的假绿。
    """
    if cache is None:
        cache = new_cache()
    if exempt is None:
        exempt = FANOUT_EXEMPT
    errors: List[Issue] = []
    warns: List[Issue] = []
    for base in ("include", "src", "tests", "tools"):
        base_dir = os.path.join(root, base)
        if not os.path.isdir(base_dir):
            continue
        for dirpath, dirs, files in os.walk(base_dir):
            dirs.sort()
            rel = rel_of(root, dirpath)
            if rel == ".":
                continue
            tree = tree_of(rel)
            exts = countable_exts(tree)
            listed = [(rel_of(root, os.path.join(dirpath, f)), os.path.join(dirpath, f))
                      for f in sorted(files) if f.endswith(exts)]
            names = [os.path.basename(p[0]) for p in cache.existing_set(listed)]
            if not names:
                continue
            soft, hard = fanout_thresholds(rel)
            exempted = sorted(f for f in names if "%s/%s" % (rel, f) in exempt)
            count = len(names) - len(exempted)
            label = rel
            if exempted:
                label = "%s（已登记豁免 %d 件：%s）" % (rel, len(exempted), "、".join(exempted))
            if count > hard:
                errors.append(Issue(rel, 1, "FANOUT", "ERROR",
                                    "%s: 同类文件 %d > 硬阈 %d，必须建聚合子目录"
                                    % (label, count, hard)))
            elif count > soft:
                warns.append(Issue(rel, 1, "FANOUT", "WARN",
                                   "%s: 同类文件 %d > 软阈 %d（登记台账）" % (label, count, soft)))
            left = hard - count
            if left <= FANOUT_HEADROOM:
                if left <= 0:
                    warns.append(Issue(rel, 1, "FANOUT", "WARN",
                                       "%s: 已达硬阈 %d——再加 1 个同类文件即判红。"
                                       "请先建聚合子目录，别等它翻红" % (rel, hard)))
                else:
                    warns.append(Issue(rel, 1, "FANOUT", "WARN",
                                       "%s: 距硬阈 %d 仅剩 %d 个名额——再加 %d 个同类文件"
                                       "即判红。请先建聚合子目录，别等它翻红"
                                       % (rel, hard, left, left)))
    return errors, warns


def gate_scripts(root: str, cache: Optional[xmfs.XmSourceCache] = None
                ) -> Optional[Set[str]]:
    """从 tools/verify.py 的 GATES 数据表取全部门禁脚本的文件名。

    为什么读它：豁免的**反向**判据必须是机械的——"门禁本体不得被豁免"。
    若这条靠自觉，登记一行 tools/lint.py 就能把一道门禁从扇出里抹掉且不留痕迹。
    取不到（文件不在 / 读失败 / 表被改写）时返回 None，调用方**只告警、不豁免**：
    判据失效时的默认方向必须是保守的一侧，否则"解析失败"会退化成"全部豁免"。

    **抗 TOCTOU**：verify.py 在列举后被并行删掉时同样取不到 => 返回 None（不豁免），
    不得崩。
    """
    if cache is None:
        cache = new_cache()
    rel = "tools/verify.py"
    path = os.path.join(root, rel.replace("/", os.sep))
    text = cache.get(rel, path)
    if text is None:
        return None
    names = set(os.path.basename(p.replace("\\", "/")) for p in RE_GATE_SCRIPT.findall(text))
    return names or None


def check_fanout_exempt(root: str, exempt: Optional[Dict[str, str]] = None,
                        cache: Optional[xmfs.XmSourceCache] = None
                        ) -> Tuple[List[Issue], List[Issue]]:
    """扇出豁免台账的**四条硬核对**，外加每次运行复现一行登记。

    豁免最常见的死法不是"登记得不合理"，而是"当初有理由、后来理由没了、
    条目还留着"——那等于把硬阈悄悄挪成 13、14、15，而门禁看起来一直绿。故每条
    每次都核对，核对不过即判红：
      ① 理由非空     —— 空理由的豁免是额度，不是登记；
      ② 文件真实存在 —— 改名/删除后条目必须跟着删；
      ③ 不是门禁本体 —— 门禁必须计入扇出（机械取自 tools/verify.py 的 GATES 表）；
      ④ 仍然必要     —— 所在目录扣除豁免后若已回到软阈以内，条目判红要求删除。

    **集合类判据**：第④条以"所在目录的文件集合"为分母，已消失的文件不进集合。
    """
    if cache is None:
        cache = new_cache()
    if exempt is None:
        exempt = FANOUT_EXEMPT
    errors: List[Issue] = []
    warns: List[Issue] = []
    if not exempt:
        return errors, warns
    gates = gate_scripts(root, cache)
    if gates is None:
        warns.append(Issue("tools/verify.py", 1, "FANOUT_EXEMPT", "WARN",
                           "读不到 tools/verify.py 的 GATES 表：本次跳过"
                           "「豁免不得指向门禁本体」核对（判据失效一律按未豁免处理，"
                           "宁可误红不误赦）"))
    for rel_f in sorted(exempt):
        reason = exempt[rel_f]
        if not reason.strip():
            errors.append(Issue("tools/plancheck.py", 1, "FANOUT_EXEMPT", "ERROR",
                                "豁免 %s: 理由为空（豁免是登记，不是额度）" % rel_f))
        parent = os.path.dirname(rel_f)
        if not parent:
            errors.append(Issue("tools/plancheck.py", 1, "FANOUT_EXEMPT", "ERROR",
                                "豁免 %s: 键必须是目录相对路径（如 tools/verify.py）" % rel_f))
            continue
        full = os.path.join(root, rel_f.replace("/", os.sep))
        if not os.path.isfile(full):
            errors.append(Issue("tools/plancheck.py", 1, "FANOUT_EXEMPT", "ERROR",
                                "豁免 %s: 指向不存在的文件（豁免已失效，请删除该条）" % rel_f))
            continue
        if gates is not None and os.path.basename(rel_f) in gates:
            errors.append(Issue("tools/plancheck.py", 1, "FANOUT_EXEMPT", "ERROR",
                                "豁免 %s: 指向门禁本体（tools/verify.py 的 GATES 表里有它）"
                                "——门禁必须计入扇出" % rel_f))
        warns.append(Issue(rel_f, 1, "FANOUT_EXEMPT", "WARN",
                           "已登记豁免，不计入扇出 —— %s" % reason))
        soft, _hard = fanout_thresholds(parent)
        try:
            parent_dir = os.path.join(root, parent.replace("/", os.sep))
            listed = [("%s/%s" % (parent, f), os.path.join(parent_dir, f))
                      for f in sorted(os.listdir(parent_dir))
                      if f.endswith(countable_exts(tree_of(parent)))]
        except OSError:
            continue
        # 集合类判据按新集合判断：已消失的文件不进"该目录的文件集合"。
        names = [os.path.basename(p[0]) for p in cache.existing_set(listed)]
        left = len([f for f in names if "%s/%s" % (parent, f) in exempt])
        if len(names) - left <= soft:
            errors.append(Issue("tools/plancheck.py", 1, "FANOUT_EXEMPT", "ERROR",
                                "豁免 %s: 已无必要（%s 扣除豁免后 %d 件，已回到软阈 %d "
                                "以内）——请删除该条，否则它会变成永不回收的额度"
                                % (rel_f, parent, len(names) - left, soft)))
    return errors, warns


# ── ④ 文档索引一致性（XMath 专属） ────────────────────────────────────────

DOC_INDEX_REL = "txt/XMath/00_总纲与架构设计.md"


def norm_title(s: str) -> str:
    """归一文档标题：去强调标记、去括号内限定语、去一切非字母数字字符。"""
    s = s.replace("**", "").replace("`", "").replace("*", "")
    s = re.sub(r"[（(][^）)]*[）)]", "", s)
    return "".join(ch for ch in s if ch.isalnum())


def _is_subseq(short: str, long: str) -> bool:
    """short 是否是 long 的子序列。"""
    it = iter(long)
    return all(ch in it for ch in short)


def title_compatible(a: str, b: str) -> bool:
    """两个文档标题是否"相符"。

    归一后**互为子序列**即算相符：文件名与索引标题常差一个连接词
    （索引写「L1 数论·多项式·有限域设计」，文件名写「L1数论多项式与有限域设计」），
    要求逐字相等会把这类差异判成假红；而完全不同的标题互不为子序列，仍然判红。
    编号的严格相等由另一把尺子（编号集合相等）保证。
    """
    na, nb = norm_title(a), norm_title(b)
    if not na or not nb:
        return False
    return _is_subseq(na, nb) or _is_subseq(nb, na)


def parse_doc_index(root: str, cache: Optional[xmfs.XmSourceCache] = None
                    ) -> Tuple[Optional[List[Tuple[str, str]]], List[str]]:
    """解析 00 篇 §7 的索引表。返回 (条目列表, 说明)。条目 = (编号, 标题)。

    **抗 TOCTOU**：索引文件（判据的**输入**，不是被检查的对象）在列举后被并行
    删掉时，与"文件不在"同义 => 本判据**无扫描面**（返回 None + 说明），
    不得崩。
    """
    if cache is None:
        cache = new_cache()
    path = os.path.join(root, DOC_INDEX_REL.replace("/", os.sep))
    if not os.path.isfile(path):
        return None, ["未找到 %s，文档索引一致性判据无扫描面" % DOC_INDEX_REL]
    text = cache.get(DOC_INDEX_REL, path)
    if text is None:
        return None, ["%s 已消失，文档索引一致性判据无扫描面" % DOC_INDEX_REL]
    m = RE_DOC_SECTION.search(text)
    if not m:
        return None, ["%s 未找到 §7 文档索引节，文档索引一致性判据无扫描面" % DOC_INDEX_REL]
    rest = text[m.end():]
    nxt = RE_NEXT_SECTION.search(rest)
    section = rest[:nxt.start()] if nxt else rest
    entries: List[Tuple[str, str]] = []
    for line in section.split("\n"):
        s = line.strip()
        if not s.startswith("|"):
            continue
        cells = [c.strip() for c in s.strip("|").split("|")]
        if len(cells) < 2:
            continue
        num = cells[0].strip()
        title = cells[1].strip()
        if not re.match(r"^\d{2}$", num):
            continue                      # 表头行（| # | 文档 | ...）与分隔行
        entries.append((num, title))
    if not entries:
        return None, ["%s 的 §7 索引表未解析出任何条目" % DOC_INDEX_REL]
    return entries, []


def check_doc_index(root: str, cache: Optional[xmfs.XmSourceCache] = None
                   ) -> Tuple[List[Issue], List[Issue], List[str]]:
    """文档索引一致性：§7 索引表与 txt/XMath/ 实际 .md 文件逐一对齐。

    对齐口径（两把尺子，缺一不可）：
      ① **编号集合相等**：索引登记的每个编号都要有文件，实际每个文件都要在
         索引里登记。多一个/少一个/编号错位 ⇒ 判红。
      ② **标题相符**：文件的标题部分与索引标题归一后相等（去掉强调标记与
         括号内限定语——索引标题里带"（进度唯一事实源）"这类限定语，
         而文件名不带）。

    **集合类判据按新集合判断**："实际 .md 文件集合"本身就是判据的一半，已消失
    的 .md 文件不进集合（它已经不在那个目录里了）——既不当成"少一个文件所以
    更绿"，也不留在集合里造出"索引登记了但文件没了"的假红。
    """
    if cache is None:
        cache = new_cache()
    errors: List[Issue] = []
    warns: List[Issue] = []
    notes: List[str] = []
    entries, parse_notes = parse_doc_index(root, cache)
    notes += parse_notes
    if entries is None:
        return errors, warns, notes

    doc_dir = os.path.join(root, "txt", "XMath")
    actual: Dict[str, List[str]] = {}
    if os.path.isdir(doc_dir):
        listed = [("txt/XMath/%s" % name, os.path.join(doc_dir, name))
                  for name in sorted(os.listdir(doc_dir)) if name.endswith(".md")]
        for rel_doc, _full in cache.existing_set(listed):
            name = os.path.basename(rel_doc)
            num = name[:2]
            actual.setdefault(num, []).append(name)

    index_map = dict(entries)
    for num, title in entries:
        if num not in actual:
            errors.append(Issue(DOC_INDEX_REL, 1, "DOCIDX", "ERROR",
                                "索引登记了 %s《%s》但 txt/XMath/ 下无对应文件"
                                % (num, title)))
            continue
        want = norm_title(title)
        hit = [f for f in actual[num] if title_compatible(title, f[3:-3])]
        if not hit:
            errors.append(Issue(DOC_INDEX_REL, 1, "DOCIDX", "ERROR",
                                "索引 %s《%s》与实际文件名不符（实际：%s）"
                                % (num, title, "、".join(actual[num]))))
    for num in sorted(actual):
        if num not in index_map:
            errors.append(Issue(DOC_INDEX_REL, 1, "DOCIDX", "ERROR",
                                "txt/XMath/%s 未登记进 §7 索引表（多出来的文件）"
                                % actual[num][0]))
    missing = len([n for n in index_map if n not in actual])
    extra = len([n for n in actual if n not in index_map])
    notes.append("文档索引：登记 %d 篇、实际 %d 篇（缺 %d、多 %d）"
                 % (len(index_map), len(actual), missing, extra))
    return errors, warns, notes


# ── ⑥ 设计稿表格结构一致性（XMath 专属） ──────────────────────────────────
# 未转义竖线 = 不被反斜杠转义的 `|`（GFM 里 `\|` 渲染成字面竖线 ⇒ 不分列）。
RE_UNESCAPED_PIPE = re.compile(r"(?<!\\)\|")
# 表格行：整行以 `|` 开头、以 `|` 结尾（允许首尾空白）。
RE_TABLE_ROW = re.compile(r"^\s*\|.*\|\s*$")


def check_doc_tables(root: str, cache: Optional[xmfs.XmSourceCache] = None
                     ) -> Tuple[List[Issue], List[Issue], List[str]]:
    """设计稿**表格结构一致性**：同一张表的每一行的**未转义竖线数**必须相同。

    为什么要这条判据（2026-10-23 负责人实测，全仓 **15 行**命中）：markdown 表格
    用**竖线**分列 ⇒ 单元格内容里的**未转义竖线**（绝对值记号 `|f'|` / `|c_{n−1}|`、
    C 的 `||`、位或 `flags |=`）会被**当成列分隔符** ⇒ 该行被撕裂成更多列 ⇒
    **渲染错列**。⇒ 这类缺陷**行数不变、内容不少**（文件照样"有内容"），读者看到的
    却是**列与列对不上**的表；⇒ 而**任何门禁都看不见它**（门禁不看 markdown 渲染）
    ⇒ ⇒ 必须有机器判据，否则它会随每次改文档**复发**。

    口径：
      ① **未转义**竖线（`\\|` 不计）⇒ 与 GFM 的渲染规则一致；
      ② **表块** = **连续**的表格行（中间不隔空行）⇒ 两张相邻表不会被并成一张；
      ③ 表头的未转义竖线数即该表列数 ⇒ 每行必须与表头一致（多或少都判红）。
    """
    if cache is None:
        cache = new_cache()
    errors: List[Issue] = []
    warns: List[Issue] = []
    notes: List[str] = []
    doc_dir = os.path.join(root, "txt", "XMath")
    if not os.path.isdir(doc_dir):
        return errors, warns, notes

    listed = [("txt/XMath/%s" % name, os.path.join(doc_dir, name))
              for name in sorted(os.listdir(doc_dir)) if name.endswith(".md")]
    n_tables = 0
    for rel_doc, full in cache.existing_set(listed):
        raw = cache.get(rel_doc, full)
        if raw is None:
            continue
        lines = raw.split("\n")
        i = 0
        while i < len(lines):
            if not RE_TABLE_ROW.match(lines[i]):
                i += 1
                continue
            j = i
            block: List[Tuple[int, str]] = []
            while j < len(lines) and RE_TABLE_ROW.match(lines[j]):
                block.append((j + 1, lines[j]))
                j += 1
            if len(block) >= 2:
                n_tables += 1
                head_n = len(RE_UNESCAPED_PIPE.findall(block[0][1]))
                for (ln_no, ln) in block[1:]:
                    got = len(RE_UNESCAPED_PIPE.findall(ln))
                    if got != head_n:
                        errors.append(Issue(
                            rel_doc, ln_no, "DOCTBL", "ERROR",
                            "表格行的未转义竖线数 %d ≠ 表头 %d（单元格内容里的竖线"
                            "须转义为 `\\|`，否则该行会被 markdown 撕裂成更多列、"
                            "渲染错列）" % (got, head_n)))
            i = j
    notes.append("设计稿表格结构：扫描 %d 篇、%d 张表，逐表比对表头与各行的"
                 "未转义竖线数" % (len(listed), n_tables))
    return errors, warns, notes


# ── ⑤ 设计稿「悬挂续行」（条目被截断后半句错插到别处） ─────────────────────
#
# ★ 这条判据的由来（2026-10-23 负责人实测）：`ddf953f`（L9 自动微分批次）入库后，
# 28 篇的 **D-51 条目**的「来源」行被**截断**在「（2026-10-23；含一次」处，而它的**后半句**
# （「**量具口径订正**：组员自报「5 个 TU」⇒ 实测直接 **3** / 传递 **7**）。」）
# 被**错插到文末**、成了**孤立的续行残片** ⇒ 读者看到的是一个**半句**。
#   - **为什么它特别毒**：① 文件**行数不变、内容不少** ⇒ 任何「文件有内容」的检查都看不见；
#     ② **不报错、不崩** ⇒ 没有红信号；③ 它是**一次性补丁脚本**按计算锚点插入造成的
#     ⇒ **同一类操作会复发** ⇒ 必须有机器判据。
#   - ⇒ **推广**：凡用脚本改设计稿，插入点必须**机器校验**，不能只看脚本退出码。
#
# 口径：
#   ① **悬挂续行** = 一行以「≥2 个空白 + `**`」开头（**没有列表标记** `-` / `*` / `1.`），
#      且它**前面一行是空行**；
#   ② 再看**上一非空行**：若它是一个**已完结的条目**（以句号/右括号/右引号等**终止符**收尾）
#      ⇒ 「完整条目 + 空行 + 无列表标记的加粗行」⇒ 判 **ERROR**（条目被截断后半句错插的形态）；
#   ③ 若上一非空行是**仍在等待内容**的条目（以 `：` / `——` 等**引导符**收尾）
#      ⇒ 那可能是**合法的分隔续行** ⇒ 只记 **WARN**（提示可能误读为独立段），**不判红**；
#   ④ 本仓当前实测：**ERROR 0 条、WARN 0 条** ⇒ 判据零假红。

RE_DANGLING_BOLD = re.compile(r"^[ \t]{2,}\*\*")
# 条目**已完结**的终止符（行尾最后一个非空白字符）
RE_TERMINATOR = re.compile(r"[。．.！!？?）)」』】]$")
# 条目**仍在等待内容**的引导符
RE_LEADIN = re.compile(r"[：:，,、；;—－\-~～]$")


def check_doc_dangling(root: str, cache: Optional[xmfs.XmSourceCache] = None
                       ) -> Tuple[List[Issue], List[Issue], List[str]]:
    """设计稿**悬挂续行**：被截断的条目后半句被错插到别处 ⇒ 半句悬空。

    判据与口径见本函数上方的注释块。**只判「缺列表标记」的行** ⇒
    正常的有序/无序列表项（`- ` / `1. `）**不受影响**。
    """
    if cache is None:
        cache = new_cache()
    errors: List[Issue] = []
    warns: List[Issue] = []
    notes: List[str] = []
    doc_dir = os.path.join(root, "txt", "XMath")
    if not os.path.isdir(doc_dir):
        return errors, warns, notes

    listed = [("txt/XMath/%s" % name, os.path.join(doc_dir, name))
              for name in sorted(os.listdir(doc_dir)) if name.endswith(".md")]
    n_cand = 0
    for rel_doc, full in cache.existing_set(listed):
        raw = cache.get(rel_doc, full)
        if raw is None:
            continue
        lines = raw.split("\n")
        for i, ln in enumerate(lines):
            if not RE_DANGLING_BOLD.match(ln):
                continue
            if i == 0 or lines[i - 1].strip() != "":
                continue
            n_cand += 1
            k = i - 1
            while k >= 0 and lines[k].strip() == "":
                k -= 1
            prev_nb = lines[k].strip() if k >= 0 else ""
            where = "上一非空行 = %s" % (prev_nb[:60] if prev_nb else "（无）")
            if prev_nb and RE_TERMINATOR.search(prev_nb):
                errors.append(Issue(
                    rel_doc, i + 1, "DANGL", "ERROR",
                    "悬挂续行：上一非空行是**已完结**的条目（%s），而本行是"
                    "「≥2 空白 + `**`」开头、**无列表标记**、且与上一非空行之间隔了空行"
                    " ⇒ 形似某条目被**截断**后其后半句被错插到此处 ⇒ 读者看到的是半句"
                    % where))
            else:
                warns.append(Issue(
                    rel_doc, i + 1, "DANGL", "WARN",
                    "悬挂续行（可能合法）：本行是「≥2 空白 + `**`」开头、**无列表标记**，"
                    "且与上一非空行之间隔了空行（%s）⇒ 若是分隔续行请去掉中间空行，"
                    "否则易被误读为独立段" % where))
    notes.append("设计稿悬挂续行：扫描 %d 篇、%d 个候选（%d 条 ERROR / %d 条 WARN）"
                 % (len(listed), n_cand, len(errors), len(warns)))
    return errors, warns, notes


# ── ⑤ 公共头 ↔ 实现镜像（函数级，XMath 专属） ─────────────────────────────

RE_DEF = r"\b%s\s*\([^;{]*\)\s*(?:const\s*)?(?:noexcept\s*)?\{"


def check_build_dirs(root: str) -> Tuple[List[Issue], List[Issue]]:
    """L015：仓库根不得出现 `build-*` 目录；所有构建产物收敛到 `build/` 之下。

    **为什么需要这条**：构建目录散落在仓库根时，目录数会随"每换一个预设/
    每换一个组员隔离目录"无限增长，仓库根的不变式（只留规范文件）被破坏，
    且残留目录会被误当作源码资产。01 篇 §1.1 已把它定为必须级。

    **判据**：仓库根下一层目录名匹配 `build*`（大小写不敏感）⇒ 判红。
    `build` 本身**允许**（它是收敛点），只拦 `build-xxx` 这类散落形态。
    """
    errors: List[Issue] = []
    warns: List[Issue] = []
    try:
        entries = sorted(os.listdir(root))
    except OSError as exc:
        warns.append(Issue(root, 0, "L015", "WARN",
                            "读仓库根失败，跳过构建目录检查：%s" % exc))
        return errors, warns
    for name in entries:
        if not name.lower().startswith("build"):
            continue
        if name.lower() == "build":
            continue
        path = os.path.join(root, name)
        if not os.path.isdir(path):
            continue
        errors.append(Issue(name, 0, "L015", "ERROR",
                            "仓库根出现散落的构建目录 `%s/`：所有构建产物一律收敛到 "
                            "`build/` 之下（01 篇 §1.1），预设的 binaryDir 必须是 "
                            "`${sourceDir}/build/<预设名>`" % name))
    return errors, warns


def _public_headers(root: str, cache: Optional[xmfs.XmSourceCache] = None
                    ) -> List[Tuple[str, str]]:
    """列出公共头 [(仓库相对路径, 绝对路径)]。

    **集合类判据按新集合判断**：已消失的公共头不进集合。
    """
    if cache is None:
        cache = new_cache()
    out: List[Tuple[str, str]] = []
    inc_root = os.path.join(root, "include", "XMath")
    if not os.path.isdir(inc_root):
        return out
    for dirpath, dirs, files in os.walk(inc_root):
        dirs.sort()
        for name in sorted(files):
            if not name.endswith((".h", ".hpp")):
                continue
            full = os.path.join(dirpath, name)
            out.append((rel_of(root, full), full))
    return cache.existing_set(out)


def header_declarations(raw: str) -> Tuple[List[Tuple[str, int, int]], int]:
    """抽一个公共头的 Xm* 公开声明。

    返回 (声明列表[(函数名, 行号, 锚点行)], extern "C" 之外的声明数)。

    **抽取器是 tools/gates/ghostapi.py 的，本文件不写第二套解析器**：
    ghostapi 按**括号配对**定位参数表，参数表跨行也不漏；lint.iter_fn_declarations
    要求分号与标识符同行，跨行声明会被整条漏掉。单一真值源 ⇒ 两件门禁的
    声明数天生一致，不会出现"这个门禁说 110、那个门禁说 130"的静默分叉。

    **两趟扫描**（都走 ghostapi 的抽取器）：
      ① 全文件跨度 —— 头里**全部** Xm* 声明，这是镜像判据的检查面
        （判据的口径是"公共头的每个公开函数声明"，**不限于** extern "C"；
        把口径收窄成 C 链接块等于**少查**，那才是放宽判据）；
      ② extern "C" 跨度 —— ghostapi 自己的导出面口径，用来报出两者之差，
        让"两个门禁的计数可能不等"这件事**可见**而不是静默。

    **锚点口径必须与 lint 的 L006 一致**：邻接判定的锚点是**语句首行**
    （返回类型所在行），不是函数名所在行。返回类型单独占一行时，Doxygen 块
    紧邻的是**语句**；锚在函数名上会找不到注释块 ⇒ 头里显式标注的「未实现」
    被当成没标 ⇒ 镜像判据**假红**（rev3 修掉的正是这个分叉）。故本判据的
    注释邻接查找与 lint 一律用 ghostapi 给出的 anchor（= 语句首行）。
    """
    if ghostapi is None:
        return [], 0
    cm = ghostapi.mask_comments(raw)
    code = ghostapi.mask_strings(cm)
    c_spans = ghostapi.extern_c_spans(cm)
    # 声明集合与锚点**同源**：scan_declarations 与 scan_header 共用同一个 Xm*
    # 候选扫描器与同一批语境排除判据，只多给一个 anchor（语句首行）。
    all_decls = [d for d in ghostapi.scan_declarations(code) if d.name.startswith("Xm")]
    c_decls, _out_c, _inline2 = ghostapi.scan_header(code, c_spans)
    decls = [(d.name, d.line, d.anchor) for d in all_decls]
    return decls, len(all_decls) - len(c_decls)


def mirror_declarations(root: str, cache: Optional[xmfs.XmSourceCache] = None
                        ) -> Tuple[Dict[str, List[Tuple[str, int, int]]], int, int]:
    """公共头的公开声明清单。返回 (每头声明列表, 公共头数, extern "C" 之外的声明数)。"""
    if cache is None:
        cache = new_cache()
    out: Dict[str, List[Tuple[str, int]]] = {}
    outside = 0
    headers = _public_headers(root, cache)
    for rel, full in headers:
        raw = cache.get(rel, full)
        if raw is None:
            continue                            # 文件已消失：不进声明集合
        decls, out_cnt = header_declarations(raw)
        out[rel] = decls
        outside += out_cnt
    return out, len(out), outside


def check_mirror(root: str, cache: Optional[xmfs.XmSourceCache] = None
                 ) -> Tuple[List[Issue], List[Issue], List[str]]:
    """公共头的每个公开函数声明，必须在 src/<模块>/ 有定义（或头里标注"未实现"）。

    XK 的对应判据只到**目录级**且只**告警**（"src/<Mod> 尚无实现目录"），
    目录存在不等于函数有定义——骨架期目录建好、函数没写，照样全绿。
    XMath 升级为**函数级 + ERROR**。

    **并行期不许假红**：公共头尚未落地时（include/XMath/ 下无任何 .h），
    本判据整体返回 SKIPPED 语义（第三个返回值里有说明），不判红。
    **抽取器取不到时反过来判红**：判据失效的默认方向是保守的一侧。

    **集合类判据按新集合判断**：公共头集合与实现文件集合都是判据的输入；已消失
    的文件不进集合（它已经不在树里了）。注意这**不是**"少一个文件所以更绿"：
    头若消失，它的声明一并从集合里消失（该头已不存在，不再能违反"声明缺定义"）；
    实现若消失，它的定义也随之消失（在**新集合**上该声明确实没有定义 ⇒ 判红，
    这与"重新列举后按新集合判断"是同一结论，不是假红）。
    """
    if cache is None:
        cache = new_cache()
    errors: List[Issue] = []
    warns: List[Issue] = []
    notes: List[str] = []
    if ghostapi is None:
        errors.append(Issue("tools/plancheck.py", 1, "MIRROR", "ERROR",
                            "判据失效：取不到声明抽取器 tools/gates/ghostapi.py"
                            "（公开声明的单一真值源）——本判据未运行，"
                            "未跑不等于通过"))
        return errors, warns, notes

    decls_by_header, header_count, outside = mirror_declarations(root, cache)
    if header_count == 0:
        notes.append("公共头↔实现镜像：include/XMath/ 下暂无 .h，本判据跳过"
                     "（无扫描面，不是通过）")
        return errors, warns, notes

    # 头路径表：与 mirror_declarations 用**同一处**列举结果，保证缓存键一致
    # （同一个文件必须命中同一条缓存记录，否则会二次读盘、二次面对"已消失"）。
    header_paths = {rel: full for rel, full in _public_headers(root, cache)}

    # 模块目录 -> 该模块的实现源文件文本
    impl_text: Dict[str, List[str]] = {}
    src_root = os.path.join(root, "src")
    if os.path.isdir(src_root):
        for dirpath, dirs, files in os.walk(src_root):
            dirs.sort()
            mod = os.path.relpath(dirpath, src_root).replace("\\", "/").split("/")[0]
            for name in sorted(files):
                if not name.endswith((".cpp", ".cc", ".cxx")):
                    continue
                full = os.path.join(dirpath, name)
                rel = rel_of(root, full)
                raw = cache.get(rel, full)
                if raw is None:
                    continue                # 文件已消失：不进实现集合
                impl_text.setdefault(mod, []).append(raw)

    checked = 0
    missing = 0
    for rel in sorted(decls_by_header):
        parts = rel.split("/")
        mod = parts[2] if len(parts) > 3 else ""
        full = header_paths.get(rel)
        if full is None:
            continue                        # 文件已消失：不进声明集合
        raw = cache.get(rel, full)
        if raw is None:
            continue                        # 文件已消失：不进声明集合
        code, _comments = lint.scan_source(raw)
        lines = raw.split("\n")
        for name, lineno, anchor in decls_by_header[rel]:
            checked += 1
            pat = re.compile(RE_DEF % re.escape(name))
            if pat.search(code):
                continue                        # 头内 inline 定义
            # 注释邻接查找用**语句首行**（anchor），与 lint 的 L006 同一口径。
            block = lint.find_doc_block_above(lines, anchor) or ""
            if "未实现" in block or "NOT_IMPLEMENTED" in block:
                continue                        # 头里显式标注"未实现"
            found = False
            for text in impl_text.get(mod, []):
                icode, _c = lint.scan_source(text)
                if re.search(RE_DEF % re.escape(name), icode):
                    found = True
                    break
            if not found:
                missing += 1
                errors.append(Issue(rel, anchor, "MIRROR", "ERROR",
                                    "公开函数 `%s` 在 src/%s/ 下无定义"
                                    "（须有实现，或在头里显式标注「未实现」）"
                                    % (name, mod if mod else "?")))
    notes.append("公共头↔实现镜像：检查 %d 个公开声明，缺定义 %d 个" % (checked, missing))
    if outside:
        # 可见的差异：这两个数在有 extern "C" 之外的声明时**本来就不该相等**，
        # 但必须说出来，否则"两个门禁报数不同"又会变成静默分叉。
        warns.append(Issue("include/XMath", 1, "MIRROR", "WARN",
                           "公共头里有 %d 处 Xm* 声明在 extern \"C\" 之外，"
                           "它们计入本判据（检查 %d 个）但不计入 ghostapi 的 C 链接"
                           "导出面（两门禁报数因此相差 %d）"
                           % (outside, checked, outside)))
    return errors, warns, notes


# ── ⑥ 跨层例外两处一致（24 篇 §3 ↔ depscan 白名单） ──────────────────────

RE_BACKTICK = re.compile(r"`([^`]*)`")


def _norm_ref(s: str) -> str:
    """归一引用：`Stats/` → Stats；`Special/Gamma` → Special/Gamma。"""
    s = s.strip()
    m = RE_BACKTICK.search(s)
    if m:
        s = m.group(1).strip()
    return s.rstrip("/")


def parse_cross_layer_doc(root: str, cache: Optional[xmfs.XmSourceCache] = None
                          ) -> Tuple[Optional[List[Tuple[str, str, str]]], List[str]]:
    """解析 24 篇 §3 的在册例外表，返回 [(kind, 从, 到), ...]。

    **kind 的机械判据**：§3 表的「到」列**带反引号**者 = `allow`
    （允许的向下跨层依赖，"到"是模块或模块内路径）；**不带反引号**者 = `deny`
    （登记为"不依赖/不跨层"的禁止对，"到"是括注说明，目标模块只在代码侧登记）。

    **抗 TOCTOU**：24 篇（判据的**输入**）在列举后被并行删掉时，与"文件不在"
    同义 => 本判据**无扫描面**（返回 None + 说明），不得崩。
    """
    if cache is None:
        cache = new_cache()
    rel = depscan.CROSS_LAYER_DOC_REL
    path = os.path.join(root, rel.replace("/", os.sep))
    if not os.path.isfile(path):
        return None, ["未找到 %s，跨层例外两处一致性判据无扫描面" % rel]
    text = cache.get(rel, path)
    if text is None:
        return None, ["%s 已消失，跨层例外两处一致性判据无扫描面" % rel]
    m = re.search(r"^##\s*3[.、]\s", text, re.M)
    if not m:
        return None, ["%s 未找到 §3 例外表，跨层例外两处一致性判据无扫描面" % rel]
    rest = text[m.end():]
    nxt = RE_NEXT_SECTION.search(rest)
    section = rest[:nxt.start()] if nxt else rest
    rows: List[Tuple[str, str, str]] = []
    for line in section.split("\n"):
        s = line.strip()
        if not s.startswith("|"):
            continue
        cells = [c.strip() for c in s.strip("|").split("|")]
        if len(cells) < 5:
            continue
        if "已登记" not in cells[4]:
            continue                      # 只认状态为"已登记"的行
        frm = _norm_ref(cells[1])
        to_cell = cells[2]
        if not frm:
            continue
        if "`" in to_cell:
            kind = "allow"
            to = _norm_ref(to_cell)
            if not to:
                continue
        else:
            kind = "deny"
            to = ""
        rows.append((kind, frm, to))
    if not rows:
        return None, ["%s 的 §3 例外表未解析出任何在册行" % rel]
    return rows, []


def check_cross_layer_allow(root: str, cache: Optional[xmfs.XmSourceCache] = None
                            ) -> Tuple[List[Issue], List[Issue], List[str]]:
    """跨层例外**两处一致**（24 篇 §3 在册表 ↔ tools/depscan.py 白名单）。

    24 篇 §3 明文：例外必须**在 24 篇登记**与**在 depscan.py 白名单**两处一致，
    "两处不一致 ⇒ plancheck 判红"；§6 验收锚点："两处数量相等，plancheck 校验"。

    判据五条：
      ① 24 篇登记的每条 allow（向下跨层依赖），白名单里都要有对应条目；
      ② 白名单里的每条 allow，24 篇都要有登记（不许代码里单方面多一条）；
      ③ 24 篇登记的每条 deny（登记为"不依赖"的禁止对），白名单里都要有；
      ④ 白名单里的每条 deny，24 篇都要有登记；
      ⑤ 数量相等（重复登记也算不一致）。
    另：白名单条目的理由不得为空（例外是登记，不是额度）。

    **集合类判据**：两处例外表是**集合对集合**的比对；24 篇在扫描期间消失时
    本判据**无扫描面**（返回说明，不判红也不放过）。
    """
    if cache is None:
        cache = new_cache()
    errors: List[Issue] = []
    warns: List[Issue] = []
    notes: List[str] = []
    rel = depscan.CROSS_LAYER_DOC_REL
    doc_rows, parse_notes = parse_cross_layer_doc(root, cache)
    notes += parse_notes
    if doc_rows is None:
        return errors, warns, notes
    code_rows = [(e.kind, e.frm, e.to) for e in depscan.CROSS_LAYER_REGISTER]
    doc_allow = {(frm, to) for kind, frm, to in doc_rows if kind == "allow"}
    doc_deny = {frm for kind, frm, _to in doc_rows if kind == "deny"}
    code_allow = {(e.frm, e.to) for e in depscan.CROSS_LAYER_REGISTER if e.kind == "allow"}
    code_deny = {e.frm for e in depscan.CROSS_LAYER_REGISTER if e.kind == "deny"}
    for frm, to in sorted(doc_allow - code_allow):
        errors.append(Issue(rel, 1, "EXC", "ERROR",
                            "24 篇 §3 登记了例外 `%s` → `%s`，但 tools/depscan.py 的"
                            "白名单里没有对应条目（两处不一致 ⇒ 判红；请同步白名单）"
                            % (frm, to)))
    for frm, to in sorted(code_allow - doc_allow):
        errors.append(Issue(rel, 1, "EXC", "ERROR",
                            "tools/depscan.py 白名单里有 `%s` → `%s`，但 24 篇 §3 的"
                            "在册例外表里没有登记（两处不一致 ⇒ 判红；"
                            "请先在 24 篇 §3 登记理由）" % (frm, to)))
    for frm in sorted(doc_deny - code_deny):
        errors.append(Issue(rel, 1, "EXC", "ERROR",
                            "24 篇 §3 登记了「`%s` 不依赖某层」的禁止对，"
                            "但 tools/depscan.py 的白名单里没有对应条目"
                            "（两处不一致 ⇒ 判红；请同步白名单）" % frm))
    for frm in sorted(code_deny - doc_deny):
        errors.append(Issue(rel, 1, "EXC", "ERROR",
                            "tools/depscan.py 白名单里有「`%s` 不依赖某层」的禁止对，"
                            "但 24 篇 §3 的在册例外表里没有登记（两处不一致 ⇒ 判红）" % frm))
    if len(doc_rows) != len(code_rows):
        errors.append(Issue(rel, 1, "EXC", "ERROR",
                            "在册例外数量不一致：24 篇 §3 %d 条 vs depscan 白名单 %d 条"
                            % (len(doc_rows), len(code_rows))))
    for e in depscan.CROSS_LAYER_REGISTER:
        if not e.reason.strip():
            errors.append(Issue("tools/depscan.py", 1, "EXC", "ERROR",
                                "白名单条目 `%s` → `%s` 理由为空"
                                "（例外是登记，不是额度）" % (e.frm, e.to)))
    notes.append("跨层例外两处一致：24 篇 §3 在册 %d 条（allow %d / deny %d）"
                 " / depscan 白名单 %d 条"
                 % (len(doc_rows), len(doc_allow), len(doc_deny), len(code_rows)))
    return errors, warns, notes


# ── 自测 ───────────────────────────────────────────────────────────────────

BOX = ("XMath — 工业级数学库内核引擎\n"
       "文件:   %s\n职责:   做事\n依赖:   无\n导出:   无\n"
       "不变量: 无\n线程:   单线程\n变更:   2026-10-20  rev1  初版\n")


def _write(path: str, content: str) -> None:
    parent = os.path.dirname(path)
    if parent and not os.path.isdir(parent):
        os.makedirs(parent)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(content)


def selftest() -> int:
    """判据自测：正例必须命中、反例必须不命中，且调用**真实的检查函数**。

    为何不复制判定逻辑：判据有两份实现时，改一份不改另一份就是恒绿断言的温床。
    """
    failures = 0
    total = 0

    def expect(cond: bool, msg: str) -> None:
        nonlocal failures, total
        total += 1
        if not cond:
            failures += 1
            print("selftest FAILED %s" % msg)

    # ── L014 守卫 ─────────────────────────────────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_plan_guard_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "Core", "A.h"),
               BOX % "A.h" + "#ifndef XMATH_CORE_A_H\n#define XMATH_CORE_A_H\n#endif\n")
        errors, _w = check_guards(tmp)
        expect(not any(e.rule == "L014" for e in errors),
               "L014-N1：守卫名与路径一致时不应判红")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_guard2_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "Core", "A.h"),
               BOX % "A.h" + "#pragma once\n#ifndef XMATH_CORE_A_H\n"
                            "#define XMATH_CORE_A_H\n#endif\n")
        errors, _w = check_guards(tmp)
        expect(any("并存" in e.detail for e in errors),
               "L014-P1：#pragma once 与 #ifndef 并存应判红")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_guard3_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "Core", "A.h"),
               BOX % "A.h" + "#pragma once\n")
        errors, _w = check_guards(tmp)
        expect(any("禁用纯" in e.detail for e in errors),
               "L014-P2：纯 #pragma once 应判红")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_guard4_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "Core", "A.h"),
               BOX % "A.h" + "#ifndef XMATH_WRONG_H\n#define XMATH_WRONG_H\n#endif\n")
        errors, _w = check_guards(tmp)
        expect(any("与路径不符" in e.detail for e in errors),
               "L014-P3：守卫名与路径不符应判红")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_guard5_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "Core", "A.h"),
               BOX % "A.h" + "#ifndef XMATH_SAME_H\n#define XMATH_SAME_H\n#endif\n")
        _write(os.path.join(tmp, "include", "XMath", "Core", "B.h"),
               BOX % "B.h" + "#ifndef XMATH_SAME_H\n#define XMATH_SAME_H\n#endif\n")
        errors, _w = check_guards(tmp)
        expect(any("重名" in e.detail for e in errors),
               "L014-P4：跨头重名应判红（且须独立于路径判定）")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_guard6_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "Core", "A.h"),
               BOX % "A.h" + "#ifndef XMATH_CORE_A_H\n")
        errors, _w = check_guards(tmp)
        expect(any("无配对" in e.detail for e in errors),
               "L014-P5：#ifndef 无配对 #define 应判红")

    # ── 目录扇出 ──────────────────────────────────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_plan_fan_") as tmp:
        d = os.path.join(tmp, "src", "Core")
        os.makedirs(d)
        for i in range(13):
            _write(os.path.join(d, "F%02d.cpp" % i), "int a;\n")
        errors, warns = check_fanout(tmp)
        expect(any(e.rule == "FANOUT" and e.level == "ERROR" for e in errors),
               "FANOUT-P1：13 件超过硬阈 12 应判红")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_fan2_") as tmp:
        d = os.path.join(tmp, "src", "Core")
        os.makedirs(d)
        for i in range(9):
            _write(os.path.join(d, "F%02d.cpp" % i), "int a;\n")
        errors, warns = check_fanout(tmp)
        expect(not any(e.rule == "FANOUT" and e.level == "ERROR" for e in errors),
               "FANOUT-N1：9 件只超软阈不应判红")
        expect(any(e.rule == "FANOUT" and e.level == "WARN" for e in warns),
               "FANOUT-P2：9 件应产生软阈告警")

    # tools/gates/ 有**独立阈值**（软 16 / 硬 24）：它是门禁的设计归属目录，
    # 门禁数量增长是预期内的，不该与 tools/ 根共用 8/12（旧值）。
    with tempfile.TemporaryDirectory(prefix="xmath_plan_fan3_") as tmp:
        d = os.path.join(tmp, "tools", "gates")
        os.makedirs(d)
        for i in range(17):
            _write(os.path.join(d, "g%02d.py" % i), "x = 1\n")
        errors, warns = check_fanout(tmp)
        expect(not any(e.rule == "FANOUT" and e.level == "ERROR" for e in errors),
               "FANOUT-N3：tools/gates/ 17 件（软阈 16 / 硬阈 24）只告警不判红")
        expect(any(e.rule == "FANOUT" and e.level == "WARN"
                   and "tools/gates" in e.rel for e in warns),
               "FANOUT-P3：tools/gates/ 超软阈 16 应告警")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_fan4_") as tmp:
        d = os.path.join(tmp, "tools", "gates")
        os.makedirs(d)
        for i in range(25):
            _write(os.path.join(d, "g%02d.py" % i), "x = 1\n")
        errors, warns = check_fanout(tmp)
        expect(any(e.rule == "FANOUT" and e.level == "ERROR" for e in errors),
               "FANOUT-P4：tools/gates/ 25 件超硬阈 24 应判红")

    # tools/ 根仍是软 8 / 硬 12（独立阈值只给 tools/gates/，不是给整棵 tools 树）。
    with tempfile.TemporaryDirectory(prefix="xmath_plan_fan5_") as tmp:
        d = os.path.join(tmp, "tools")
        os.makedirs(d)
        for i in range(13):
            _write(os.path.join(d, "g%02d.py" % i), "x = 1\n")
        errors, warns = check_fanout(tmp)
        expect(any(e.rule == "FANOUT" and e.level == "ERROR" for e in errors),
               "FANOUT-P5：tools/ 根 13 件仍超硬阈 12 应判红（旧阈值未被放宽）")

    # ── 文档索引一致性 ────────────────────────────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_plan_doc_") as tmp:
        d = os.path.join(tmp, "txt", "XMath")
        os.makedirs(d)
        _write(os.path.join(d, "00_总纲与架构设计.md"),
               "# 00\n\n## 7. 文档索引\n\n"
               "| # | 文档 | 职责 | 类型 |\n|---|---|---|---|\n"
               "| 00 | 总纲与架构设计 | 全局 | 全局 |\n"
               "| 01 | 工程与代码规范 | 工程 | 工程 |\n\n## 8. 其他\n")
        _write(os.path.join(d, "00_总纲与架构设计.md"),
               "# 00\n\n## 7. 文档索引\n\n"
               "| # | 文档 | 职责 | 类型 |\n|---|---|---|---|\n"
               "| 00 | 总纲与架构设计 | 全局 | 全局 |\n"
               "| 01 | 工程与代码规范 | 工程 | 工程 |\n\n## 8. 其他\n")
        _write(os.path.join(d, "01_工程与代码规范.md"), "# 01\n")
        errors, _w, _n = check_doc_index(tmp)
        expect(not any(e.rule == "DOCIDX" for e in errors),
               "DOCIDX-N1：索引与实际文件一致时不应判红")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_doc2_") as tmp:
        d = os.path.join(tmp, "txt", "XMath")
        os.makedirs(d)
        _write(os.path.join(d, "00_总纲与架构设计.md"),
               "# 00\n\n## 7. 文档索引\n\n"
               "| # | 文档 | 职责 | 类型 |\n|---|---|---|---|\n"
               "| 00 | 总纲与架构设计 | 全局 | 全局 |\n"
               "| 01 | 工程与代码规范 | 工程 | 工程 |\n\n## 8. 其他\n")
        _write(os.path.join(d, "01_工程与代码规范.md"), "# 01\n")
        _write(os.path.join(d, "02_多出来的.md"), "# 02\n")
        errors, _w, _n = check_doc_index(tmp)
        expect(any(e.rule == "DOCIDX" for e in errors),
               "DOCIDX-P1：多出来的文件应判红")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_doc3_") as tmp:
        d = os.path.join(tmp, "txt", "XMath")
        os.makedirs(d)
        _write(os.path.join(d, "00_总纲与架构设计.md"),
               "# 00\n\n## 7. 文档索引\n\n"
               "| # | 文档 | 职责 | 类型 |\n|---|---|---|---|\n"
               "| 00 | 总纲与架构设计 | 全局 | 全局 |\n"
               "| 01 | 工程与代码规范 | 工程 | 工程 |\n"
               "| 02 | 全景交付规划 | 计划 | 计划 |\n\n## 8. 其他\n")
        _write(os.path.join(d, "01_工程与代码规范.md"), "# 01\n")
        errors, _w, _n = check_doc_index(tmp)
        expect(any("无对应文件" in e.detail for e in errors),
               "DOCIDX-P2：索引登记但文件缺失应判红")

    # ── 设计稿表格结构（未转义竖线 ⇒ 渲染错列） ──────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_plan_tbl_") as tmp:
        d = os.path.join(tmp, "txt", "XMath")
        os.makedirs(d)
        _write(os.path.join(d, "00_总纲与架构设计.md"),
               "# 00\n\n| 判据 | 值 |\n|---|---|\n"
               "| 残差 | `|f'|` |\n")
        errors, _w, _n = check_doc_tables(tmp)
        expect(any(e.rule == "DOCTBL" for e in errors),
               "DOCTBL-P1：单元格里未转义的竖线应判红（会撕裂成更多列）")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_tbl2_") as tmp:
        d = os.path.join(tmp, "txt", "XMath")
        os.makedirs(d)
        _write(os.path.join(d, "00_总纲与架构设计.md"),
               "# 00\n\n| 判据 | 值 |\n|---|---|\n"
               "| 残差 | `\\|f'\\|` |\n")
        errors, _w, _n = check_doc_tables(tmp)
        expect(not any(e.rule == "DOCTBL" for e in errors),
               "DOCTBL-N1：转义成 `\\|` 的竖线不应判红")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_tbl3_") as tmp:
        d = os.path.join(tmp, "txt", "XMath")
        os.makedirs(d)
        _write(os.path.join(d, "00_总纲与架构设计.md"),
               "# 00\n\n| 判据 | 值 |\n|---|---|\n"
               "| 残差 | 0 |\n\n"
               "| 另一张表 | 值 |\n|---|---|\n"
               "| 独立表 | 1 |\n")
        errors, _w, _n = check_doc_tables(tmp)
        expect(not any(e.rule == "DOCTBL" for e in errors),
               "DOCTBL-N2：两张被空行隔开的表不应被并成一张")

    # ── 设计稿悬挂续行（条目被截断后半句错插到别处） ─────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_plan_dang_") as tmp:
        d = os.path.join(tmp, "txt", "XMath")
        os.makedirs(d)
        _write(os.path.join(d, "00_总纲与架构设计.md"),
               "# 00\n\n- **来源**：某组员交付报告（2026-10-23）。\n\n\n"
               "  **量具口径订正**：组员自报「5 个 TU」⇒ 实测直接 **3**）。\n")
        errors, warns, _n = check_doc_dangling(tmp)
        expect(any(e.rule == "DANGL" and e.level == "ERROR" for e in errors),
               "DANGL-P1：完结条目之后的孤立加粗续行应判红（半句被错插的形态）")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_dang2_") as tmp:
        d = os.path.join(tmp, "txt", "XMath")
        os.makedirs(d)
        _write(os.path.join(d, "00_总纲与架构设计.md"),
               "# 00\n\n- **裁定**：\n\n  **采纳**某方案。\n")
        errors, warns, _n = check_doc_dangling(tmp)
        expect(not any(e.rule == "DANGL" and e.level == "ERROR" for e in errors),
               "DANGL-N1：仍在等待内容的条目（以 `：` 收尾）后的分隔续行不应判红")
        expect(any(e.rule == "DANGL" and e.level == "WARN" for e in warns),
               "DANGL-N2：上述形态应记 WARN（易被误读为独立段）")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_dang3_") as tmp:
        d = os.path.join(tmp, "txt", "XMath")
        os.makedirs(d)
        _write(os.path.join(d, "00_总纲与架构设计.md"),
               "# 00\n\n- **来源**：某组员交付报告。\n"
               "  **量具口径订正**：实测直接 **3**。\n"
               "- 下一条目：正文。\n")
        errors, _w, _n = check_doc_dangling(tmp)
        expect(not any(e.rule == "DANGL" for e in errors),
               "DANGL-N3：紧跟父行的正常续行不应判红")

    # ── 公共头 ↔ 实现镜像（函数级） ───────────────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_plan_mirror_") as tmp:
        inc = os.path.join(tmp, "include", "XMath", "Core")
        os.makedirs(inc)
        src = os.path.join(tmp, "src", "Core")
        os.makedirs(src)
        _write(os.path.join(inc, "A.h"), BOX % "A.h" +
               "int32_t XmCore_One(int32_t x);\nint32_t XmCore_Two(int32_t x);\n")
        _write(os.path.join(src, "A.cpp"),
               "int32_t XmCore_One(int32_t x) { return x; }\n")
        errors, _w, _n = check_mirror(tmp)
        expect(any(e.rule == "MIRROR" and "XmCore_Two" in e.detail for e in errors),
               "MIRROR-P1：公开声明无定义应判红（函数级）")
        expect(not any(e.rule == "MIRROR" and "XmCore_One" in e.detail for e in errors),
               "MIRROR-N1：有定义的公开声明不应判红")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_mirror2_") as tmp:
        inc = os.path.join(tmp, "include", "XMath", "Core")
        os.makedirs(inc)
        _write(os.path.join(inc, "A.h"), BOX % "A.h" +
               "/**\n * @brief 还没写。\n * @note 尚未实现。\n */\n"
               "int32_t XmCore_Three(int32_t x);\n")
        errors, _w, _n = check_mirror(tmp)
        expect(not any(e.rule == "MIRROR" for e in errors),
               "MIRROR-N2：头里标注「未实现」不应判红")

    # ── 锚点口径：返回类型单独占一行时，注释邻接的锚点是**语句首行** ──────────
    # 这是 rev3 修掉的分叉：lint 的 L006 已改用 anchor（语句首行），本判据若仍用
    # 函数名所在行，则「未实现」标注找不到 ⇒ **假红**。两门禁必须同一口径。
    with tempfile.TemporaryDirectory(prefix="xmath_plan_mirror_anchor_") as tmp:
        inc = os.path.join(tmp, "include", "XMath", "Core")
        os.makedirs(inc)
        _write(os.path.join(inc, "A.h"), BOX % "A.h" +
               "/**\n * @brief 还没写。\n * @note 尚未实现。\n */\n"
               "int32_t\n"
               "XmCore_Four(int32_t x);\n")
        errors, _w, _n = check_mirror(tmp)
        expect(not any(e.rule == "MIRROR" for e in errors),
               "MIRROR-N6：返回类型单独占一行时，「未实现」标注仍应被认出"
               "（锚点=语句首行，与 lint 的 L006 同一口径）")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_mirror_anchor2_") as tmp:
        inc = os.path.join(tmp, "include", "XMath", "Core")
        os.makedirs(inc)
        _write(os.path.join(inc, "A.h"), BOX % "A.h" +
               "/**\n * @brief 还没写。\n */\n"
               "int32_t\n"
               "XmCore_Five(int32_t x);\n")
        errors, _w, _n = check_mirror(tmp)
        expect(any(e.rule == "MIRROR" and "XmCore_Five" in e.detail for e in errors),
               "MIRROR-P6：返回类型单独占一行且无实现时**仍须判红**"
               "（锚点修正不得放宽判据）")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_mirror3_") as tmp:
        errors, _w, notes = check_mirror(tmp)
        expect(not any(e.rule == "MIRROR" for e in errors),
               "MIRROR-N3：公共头尚未落地时不应判红（并行期）")
        expect(any("跳过" in n for n in notes),
               "MIRROR-N3b：公共头尚未落地时应明确输出跳过说明")

    # ── 镜像判据的"参数表跨行"盲区（rev2 的修复点）────────────────────────
    # 旧实现用 lint.iter_fn_declarations 抽声明，它要求**分号与标识符同行**
    # ⇒ 参数表跨行的声明整条漏掉 ⇒ 这样的声明变成幽灵（无定义）时门禁静默放过。
    # 正例：有定义 ⇒ 不判红，且**必须被抽到**——"不判红"在旧实现下是假通过。
    with tempfile.TemporaryDirectory(prefix="xmath_plan_mirror4_") as tmp:
        inc = os.path.join(tmp, "include", "XMath", "Core")
        os.makedirs(inc)
        src = os.path.join(tmp, "src", "Core")
        os.makedirs(src)
        _write(os.path.join(inc, "A.h"), BOX % "A.h" +
               "int32_t XmCore_Multi(int32_t x,\n"
               "                  int32_t y);\n")
        _write(os.path.join(src, "A.cpp"),
               "int32_t XmCore_Multi(int32_t x,\n"
               "                    int32_t y) { return x + y; }\n")
        decls, _nheads, _outside = mirror_declarations(tmp)
        names = [n for lst in decls.values() for n, _ln, _anchor in lst]
        expect("XmCore_Multi" in names,
               "MIRROR-N4：参数表跨行的公开声明必须被抽到（抽不到就是假绿）")
        errors, _w, notes = check_mirror(tmp)
        expect(not any(e.rule == "MIRROR" and "XmCore_Multi" in e.detail
                       for e in errors),
               "MIRROR-N4b：跨行声明且 src/ 有定义不应判红")
        expect(any("检查 1 个公开声明" in n for n in notes),
               "MIRROR-N4c：镜像读数必须把跨行声明计进去（旧实现读数是 0）")

    # 反例：跨行声明且 src/ **无**定义 ⇒ 必须判红（旧实现完全漏掉这个场景）。
    with tempfile.TemporaryDirectory(prefix="xmath_plan_mirror5_") as tmp:
        inc = os.path.join(tmp, "include", "XMath", "Core")
        os.makedirs(inc)
        os.makedirs(os.path.join(tmp, "src", "Core"))   # 目录建好、函数没写
        _write(os.path.join(inc, "A.h"), BOX % "A.h" +
               "int32_t XmCore_Ghost(int32_t x,\n"
               "                  int32_t y);\n")
        errors, _w, _n = check_mirror(tmp)
        expect(any(e.rule == "MIRROR" and "XmCore_Ghost" in e.detail
                   for e in errors),
               "MIRROR-P5：跨行参数表的公开声明无定义必须判红（旧实现静默放过）")

    # ── 扇出豁免四条硬核对 ────────────────────────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_plan_exempt_") as tmp:
        d = os.path.join(tmp, "tools")
        os.makedirs(d)
        _write(os.path.join(d, "verify.py"), 'script="lint.py"\n')
        _write(os.path.join(d, "lint.py"), "x = 1\n")
        # ① 理由为空 ⇒ 红
        errors, warns = check_fanout_exempt(tmp, {"tools/lint.py": "   "})
        expect(any("理由为空" in e.detail for e in errors),
               "FANOUT_EXEMPT-P1：空理由应判红")
        # ③ 豁免指向门禁本体 ⇒ 红（GATES 表机械取自 verify.py）
        errors, warns = check_fanout_exempt(tmp, {"tools/lint.py": "随便一个理由"})
        expect(any("指向门禁本体" in e.detail for e in errors),
               "FANOUT_EXEMPT-P2：豁免指向门禁本体应判红")
        # ② 文件不存在 ⇒ 红
        errors, warns = check_fanout_exempt(tmp, {"tools/nope.py": "理由"})
        expect(any("指向不存在的文件" in e.detail for e in errors),
               "FANOUT_EXEMPT-P3：悬空豁免应判红")
        # ④ 扣除豁免后仍在软阈以内 ⇒ 红（豁免已无必要）
        errors, warns = check_fanout_exempt(tmp, {"tools/verify.py": "理由"})
        expect(any("已无必要" in e.detail for e in errors),
               "FANOUT_EXEMPT-P4：豁免已无必要应判红")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_exempt2_") as tmp:
        d = os.path.join(tmp, "tools")
        os.makedirs(d)
        _write(os.path.join(d, "verify.py"), 'script="other.py"\n')
        for i in range(10):
            _write(os.path.join(d, "g%02d.py" % i), "x = 1\n")
        # 合法豁免：扣除后仍超软阈 ⇒ 不判红，且每次运行以 WARN 复现
        errors, warns = check_fanout_exempt(tmp, {"tools/verify.py": "编排入口，不是门禁本体"})
        expect(not any(e.level == "ERROR" for e in errors),
               "FANOUT_EXEMPT-N1：合法豁免不应判红")
        expect(any(w.rule == "FANOUT_EXEMPT" for w in warns),
               "FANOUT_EXEMPT-N2：合法豁免每次运行仍应以 WARN 复现")

    # ── 跨层例外两处一致（24 篇 §3 ↔ depscan 白名单） ──────────────────────
    def _exc_doc(register) -> str:
        """按在册表生成一份"与代码一致"的 24 篇 §3 表（仅供自测用）。"""
        allow = [e for e in register if e.kind == "allow"]
        deny = [e for e in register if e.kind == "deny"]
        lines = ["| 例外%d | `%s/` | `%s` | 理由 | 已登记 |" % (i, e.frm, e.to)
                 for i, e in enumerate(allow, 1)]
        lines += ["| 例外D%d | `%s/` | （不依赖某层） | 理由 | 已登记 |" % (i, e.frm)
                  for i, e in enumerate(deny, 1)]
        return ("# 24\n\n## 3. 允许的\"向下但跨层\"例外\n\n"
                "| 例外 | 从 | 到 | 理由 | 状态 |\n|---|---|---|---|---|\n"
                + "\n".join(lines) + "\n\n## 4. 禁止的依赖\n")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_exc_") as tmp:
        d = os.path.join(tmp, "txt", "XMath")
        os.makedirs(d)
        _write(os.path.join(d, "24_内核边界评审与模块归属.md"),
               _exc_doc(depscan.CROSS_LAYER_REGISTER))
        errors, _w, _n = check_cross_layer_allow(tmp)
        expect(not any(e.rule == "EXC" for e in errors),
               "EXC-N1：两处一致时不应判红")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_exc2_") as tmp:
        d = os.path.join(tmp, "txt", "XMath")
        os.makedirs(d)
        doc = _exc_doc(depscan.CROSS_LAYER_REGISTER)
        doc = doc.replace("\n## 4. 禁止的依赖\n",
                          "\n| 例外X | `Fake/` | `Core` | 理由 | 已登记 |\n"
                          "\n## 4. 禁止的依赖\n")
        _write(os.path.join(d, "24_内核边界评审与模块归属.md"), doc)
        errors, _w, _n = check_cross_layer_allow(tmp)
        expect(any("白名单里没有对应条目" in e.detail for e in errors),
               "EXC-P1：24 篇多登记一条而白名单没有 ⇒ 判红")

    with tempfile.TemporaryDirectory(prefix="xmath_plan_exc3_") as tmp:
        d = os.path.join(tmp, "txt", "XMath")
        os.makedirs(d)
        _write(os.path.join(d, "24_内核边界评审与模块归属.md"),
               _exc_doc(depscan.CROSS_LAYER_REGISTER))
        saved = depscan.CROSS_LAYER_REGISTER
        try:
            depscan.CROSS_LAYER_REGISTER = saved + (
                depscan.CrossLayerEntry("allow", "Fake", "Core", "理由"),)
            errors, _w, _n = check_cross_layer_allow(tmp)
            expect(any("白名单里有" in e.detail for e in errors),
                   "EXC-P2：白名单多出一条未在 24 篇登记 ⇒ 判红")
        finally:
            depscan.CROSS_LAYER_REGISTER = saved

    with tempfile.TemporaryDirectory(prefix="xmath_plan_exc4_") as tmp:
        d = os.path.join(tmp, "txt", "XMath")
        os.makedirs(d)
        doc = _exc_doc(depscan.CROSS_LAYER_REGISTER)
        doc = doc.replace("| 例外D1 | `Linalg/` | （不依赖某层） | 理由 | 已登记 |", "")
        _write(os.path.join(d, "24_内核边界评审与模块归属.md"), doc)
        errors, _w, _n = check_cross_layer_allow(tmp)
        expect(any("不依赖某层" in e.detail for e in errors),
               "EXC-P3：24 篇少登记一条 deny ⇒ 判红")

    # ── TOCTOU 端到端：文件在"列举后、读取前"被并行删掉 => 不得崩溃 ──
    # 为什么要专门造这个场景：门禁与并行组员同时跑在同一棵树上，组员删文件会让
    # "列目录 -> 读文件"之间的窗口里文件消失 => 未捕获的 FileNotFoundError =>
    # **门禁崩掉**（退出码非 0、无任何报告）。上层看到的是"门禁红了"，却分不清
    # 是"判据失败"还是"工具崩了"——那是最坏的一类不可诊断失败。
    with tempfile.TemporaryDirectory(prefix="xmath_plan_vanish_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "Core", "A.h"),
               BOX % "A.h" + "#ifndef XMATH_CORE_A_H\n#define XMATH_CORE_A_H\n#endif\n")
        _write(os.path.join(tmp, "src", "Core", "A.cpp"), "void f() {}\n")
        orig_read = read_text

        def vanishing_read(path: str) -> str:
            try:
                os.remove(path)      # 模拟并行组员在列举与读取之间删掉了文件
            except OSError:
                pass
            return orig_read(path)

        globals()["read_text"] = vanishing_read
        try:
            cache = new_cache()
            total += 1
            crashed = False
            try:
                check_box_headers(tmp, cache)
                check_guards(tmp, cache)
                check_fanout(tmp, cache=cache)
            except Exception as exc:          # 崩了就是失败（不是"没发现问题"）
                crashed = True
                failures += 1
                print("selftest FAILED TOCTOU-P1：文件在列举后消失时门禁不得崩溃，"
                      "实得异常 %r" % (exc,))
            total += 1
            if not crashed and cache.vanished_count() < 1:
                failures += 1
                print("selftest FAILED TOCTOU-P2：消失的文件必须被跳过并记账，"
                      "实得 vanished=%d 条" % cache.vanished_count())
            total += 1
            if not crashed and "跳过" not in cache.hint():
                failures += 1
                print("selftest FAILED TOCTOU-P3：汇总提示必须说明跳过了几个文件，"
                      "实得 %r" % cache.hint())
        finally:
            globals()["read_text"] = orig_read

    if failures:
        print("selftest FAILED: %d/%d 例失败" % (failures, total))
        return 1
    print("selftest OK: %d 例全部符合预期（正例必须命中 / 反例必须不命中）" % total)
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
        description="XMath 结构门禁（盒式头 / 守卫名 / 扇出 / 文档索引 / 镜像）")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（正反例），不扫描源码树")
    args = ap.parse_args(list(argv) if argv is not None else None)

    if args.selftest:
        return selftest()

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        print("ERROR: 仓库根不存在: %s" % root)
        return 3

    has_surface = any(os.path.isdir(os.path.join(root, d))
                      for d in ("include", "src", "tests", "tools", "txt"))
    if not has_surface:
        print("plancheck SKIPPED: 扫描面为空（include/src/tests/tools/txt 均不存在）")
        print("              未跑不等于通过：本门禁当前什么都没检查")
        return 2

    errors: List[Issue] = []
    warns: List[Issue] = []
    notes: List[str] = []

    cache = new_cache()
    box_err, box_warn = check_box_headers(root, cache)
    errors += box_err
    warns += box_warn
    guard_err, guard_warn = check_guards(root, cache)
    errors += guard_err
    warns += guard_warn
    fan_err, fan_warn = check_fanout(root, cache=cache)
    errors += fan_err
    warns += fan_warn
    ex_err, ex_warn = check_fanout_exempt(root, cache=cache)
    errors += ex_err
    warns += ex_warn
    doc_err, doc_warn, doc_notes = check_doc_index(root, cache)
    errors += doc_err
    warns += doc_warn
    notes += doc_notes
    tbl_err, tbl_warn, tbl_notes = check_doc_tables(root, cache)
    errors += tbl_err
    warns += tbl_warn
    notes += tbl_notes
    dang_err, dang_warn, dang_notes = check_doc_dangling(root, cache)
    errors += dang_err
    warns += dang_warn
    notes += dang_notes
    mir_err, mir_warn, mir_notes = check_mirror(root, cache)
    errors += mir_err
    warns += mir_warn
    notes += mir_notes
    exc_err, exc_warn, exc_notes = check_cross_layer_allow(root, cache)
    errors += exc_err
    warns += exc_warn
    notes += exc_notes
    bld_err, bld_warn = check_build_dirs(root)
    errors += bld_err
    warns += bld_warn

    # 已消失文件的汇总提示（**在违例之前打**：读者先知道"哪些文件没查"，
    # 再看违例，才不会把"没查"误读成"通过"）。
    hint = cache.hint()
    if hint:
        print(hint)
    for e in errors:
        print("ERROR %s:%d %s: %s" % (e.rel, e.line, e.rule, e.detail))
    for w in warns:
        print("WARN  %s:%d %s: %s" % (w.rel, w.line, w.rule, w.detail))
    for n in notes:
        print("plancheck: %s" % n)
    print("plancheck: ERROR %d 条、WARN %d 条" % (len(errors), len(warns)))
    if errors:
        print("plancheck FAILED: %d 条 ERROR 级违例" % len(errors))
        return 1
    print("plancheck OK: ERROR 0 条")
    return 0


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
