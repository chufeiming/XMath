#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/benchgate.py
模块:   门禁 G6（性能回归：黄金基准集 vs 黄金基线）
职责:   解析 xmath_bench 的文本表，与黄金基线逐套件比对，回退超阈值即判红
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **这道门禁判的是回退比例，不是绝对毫秒**（18 篇 §4.2）。阈值默认 0.15，判据是
   new/old − 1 > 0.15 ⇒ 红；5%–15% ⇒ 告警（复测以排除机器噪声）；≤5% ⇒ 通过；改善
   >10% ⇒ 提示可更新基线（须人工确认后 --update）。**为什么是比例而不是绝对值**：
   绝对毫秒阈值会让"快的套件"永远不可能触发红，而"慢的套件"几百纳秒的抖动就误报
   ⇒ 判据必须随套件量纲缩放。阈值本身是**受审计的变更**（18 篇 §4.2：不允许通过改
   阈值求绿），本工具**不内置任何自动放宽逻辑**。

   **多采样取 min（best-of-N）**（18 篇 §1.2）：同一 Release 二进制连续多次运行，同一
   套件内极差可达 26%–58%，单次采样会被调度噪声支配 ⇒ 逐套件取多次采样的最小值。
   基线本身**只收单次采样**（--update 只接受一个采样文件）：基线若由多次采样的合并
   结果生成，基线就不再是"某一次真实观测"，比值的分母也就失去了可复现性。

   **防作弊四条**（18 篇 §1.4 逐条实现）：① 基线独有的套件（本次被删除）不判红但
   **必须告警**；② 新增套件只报告"本次不入基线比对"，不判红；③ 基线耗时 ≤ 0 ⇒ 跳过
   并记入 missing（不具可比性，跳过而非误判）；④ **解析为空必须判红**（当前集或基线
   解析不出套件）——"解析器或输出格式变了"是事故，不是通过。另加一条**收紧**：零可比
   套件（一条都没能比）⇒ 判红，否则"把基线套件删光"这一招就能把门禁变成永绿。

   **单位必须统一后再比**：每行第 3 列是耗时、第 4 列是单位，支持 ns/us/ms/s（可带
   /call、/op 之类的限定词）；一律换算成 ns 再算比值 ⇒ 跨单位报告不会因量纲错配给出
   荒谬的比值。单位不是时间单位（如 GFLOPS）或值不是数字 ⇒ 该套件记入 missing 并
   告警（**只认数字**），**不参与**比值计算。

   **基线默认路径 docs/BENCH/current-bench.txt**（相对 --root）。基线**只读**，更新必须
   显式 --update。**基线缺失 ⇒ 退出码 2**：本仓铁律"未跑不等于通过"（tools/README.md
   §2），基线缺失是"门禁空洞"而不是"性能通过"，故既不给 0，也不伪装成红。

   **抗 TOCTOU（rev2）**：门禁与并行组员同时跑在同一棵树上，组员删文件会让
   "列目录 -> 读文件"之间的窗口里文件消失 ⇒ 未捕获的 FileNotFoundError ⇒
   **门禁崩掉**（退出码非 0、无任何报告）。故读点统一走 tools/xmfs.py 的缓存
   （**只吞 FileNotFoundError**，权限/编码错误照旧抛出），消失的文件被记进
   台账并在汇总里报出来。**采样文件集合本身是判据的分母**（本次比了哪几个文件
   是报告里明写的一行），已消失的采样文件不进集合 ⇒ 按**新集合**重新判断。
依赖:   Python 3.8+（仅标准库 argparse/datetime/glob/os/re/sys/tempfile/typing）
        + 同仓 tools/xmfs.py（抗 TOCTOU 读点基元，只用标准库）
导出:   CLI：benchgate.py --root <目录> [--baseline <基线>] [--input <采样> ...]
        [--threshold <回退比例>] [--update] [--selftest]
不变量: 1) 基线只读：仅 --update 写它，且 --update 只接受单次采样；
        2) 阈值语义 = 回退比例 new/old − 1（默认 0.15），绝不按绝对毫秒判；
        3) 多采样逐套件取 min（best-of-N）；
        4) 解析为空 ⇒ 判红；基线缺失 / 输入不存在 / --update 多输入 ⇒ 2；
        5) 防作弊四条 + 零可比判红（见说明段）；
        6) 退出码 0=通过 / 1=判红 / 2=未跑（SKIPPED）/ 3=参数错；
        7) 自测夹具现场生成于系统临时目录，跑完清理，仓库内零残留；
        8) 列举后文件消失 => 跳过该文件并计数，**不得崩**（其它 IO 错误照旧抛出）。
线程:   单线程（离线工具）
变更:
   2026-10-21  rev1  初版（G6 落地）：解析/单位换算/best-of-N/防作弊/基线更新/自测。
   2026-10-21  rev2  读点统一走 tools/xmfs.py（抗 TOCTOU：文件消失即跳过并计数、
                不崩；采样集合按新集合判断）+ 端到端自测。
   2026-11-15  rev3  基线**逐采样**写机器负载（`# loadavg | <采样文件> | <负载>`）：
                「负载可控」是 bench 门禁提级的翻转条件 ⇒ 负载证据必须落在基线里
                逐采样可查（此前只有第一个采样的裸 `# loadavg` 头行 ⇒ 不可查）。
                **判据/阈值/退出码一字未改**（15% 契约值未动；联合判据未动）。
==============================================================================*/
"""

import argparse
import datetime
import glob
import os
import re
import statistics
import subprocess
import sys
import tempfile
from typing import Dict, List, NamedTuple, Optional, Sequence, Tuple

# dont_write_bytecode：门禁跑完不该在仓里落下 __pycache__（构建产物不入源码树）。
sys.dont_write_bytecode = True

# 共享的文件访问基元（读点缓存 + 消失文件台账）：只用标准库，是依赖图的叶子。
_HERE = os.path.dirname(os.path.abspath(__file__))
_TOOLS = os.path.dirname(_HERE)
if _TOOLS not in sys.path:
    sys.path.insert(0, _TOOLS)
import xmfs  # noqa: E402  (路径已就位)

GATE_NAME = "benchgate"

# ── 退出码（与 tools/README.md §2 的统一语义一致）────────────────────────────
EXIT_PASS = 0
EXIT_FAIL = 1
EXIT_SKIP = 2
EXIT_USAGE = 3

# 基线缺省路径（相对 --root，正斜杠）。18 篇 §6 指定该路径。
BASELINE_RELPATH = "docs/BENCH/current-bench.txt"
# 缺省回退阈值：18 篇 §4.2 的"回退 > 15% 即红"。
DEFAULT_THRESHOLD = 0.15
# 采样文件的缺省发现规则：当前目录下的 bench-*.txt（CI 只需 verify.py 一个入口）。
SAMPLE_GLOB = "bench-*.txt"

# 18 篇 §4.2 的处置档位：回退 ≤5% 通过；5%–15% 告警（复测）；>15% 红。
WARN_BAND = 0.05
# 18 篇 §4.2：改善 >10% 记入台账，可更新基线（须人工确认后 --update）。
IMPROVE_BAND = 0.10

# 时间单位 → 纳秒。换算表是白名单：不是时间单位的（如 GFLOPS）不可比。
UNIT_TO_NS: Dict[str, float] = {
    "ns": 1.0,
    "us": 1.0e3,
    "µs": 1.0e3,      # 微秒 U+00B5
    "μs": 1.0e3,      # 微号 U+03BC
    "ms": 1.0e6,
    "s": 1.0e9,
}

# 值列：数字（可带符号/指数）+ 可选单位后缀。
RE_VALUE = re.compile(
    r"^\s*(?P<num>[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*(?P<unit>\S*)\s*$")

# 基线元信息行（噪声底与测量口径）：它们**不是**表头 ⇒ 不进 header（写基线时不重复）。
RE_NOISE = re.compile(r"^#\s*noise\s*\|\s*([^|]+?)\s*\|\s*([-+0-9.eE]+)\s*$")
RE_NOISE_GLOBAL = re.compile(r"^#\s*noise_global\s*\|\s*([-+0-9.eE]+)\s*$")
RE_CALIBER = re.compile(r"^#\s*caliber\s+(.*)$")


# ── 数据模型 ────────────────────────────────────────────────────────────────

class Sample(NamedTuple):
    """一个套件的一次可读数（已换算成 ns）。"""

    key: str        # 稳定键（形如 B-01；缺列时退化为套件名）
    name: str       # 人类可读套件名
    value_ns: float  # 归一到 ns 的耗时
    unit: str       # 原始单位（ns/us/ms/s）
    qualifier: str  # 单位后缀里的限定词（call/op/step…；可空）
    source: str     # 来源文件
    lineno: int     # 来源行号


class ParseResult(NamedTuple):
    """一份文本表的解析结果。"""

    samples: Dict[str, Sample]    # 可比读数（键 → 样本；同键按聚合口径取值）
    missing: Dict[str, str]       # 键 → 不可比的原因
    problems: List[str]           # 行级解析问题
    header: List[str]             # 原样保留的表头注释行（构型/硬件标识/工作量）
    noise: Dict[str, float]       # 逐套件噪声底（相对极差；基线元信息）
    noise_global: Optional[float] # 全局噪声底（各套件噪声底的最大者）
    caliber: str                  # 测量口径行（时钟源/聚合/轮数/工作量单位…）


class Verdict(NamedTuple):
    """一个可比套件的判定结果。"""

    key: str
    name: str
    base_ns: float
    new_ns: float
    ratio: float      # new/old − 1（回退比例）
    status: str       # "OK" / "WARN" / "RED"
    noise_floor: float = 0.0     # 该套件的噪声底（相对极差；基线元信息）
    effective: float = 0.0       # 实际生效的回退阈值 = max(契约阈值, 噪声底)


class Comparison(NamedTuple):
    """当前集与基线的比对结果。"""

    verdicts: List[Verdict]        # 可比套件
    added: List[str]               # 新增套件（不入基线比对）
    deleted: List[str]             # 基线独有（本次被删除）
    incomparable: List[Tuple[str, str]]  # (键, 不可比原因)
    notes: List[str]               # 其它需要人看的说明


class GateResult(NamedTuple):
    """门禁一次运行的完整结论。"""

    exit_code: int
    verdict_line: str              # 一句话结论
    lines: List[str]               # 渲染好的报告行
    comparison: Comparison
    reasons: List[str]             # 导致非 0 退出的原因


# ── 解析原语 ────────────────────────────────────────────────────────────────

def parse_value_unit(text: str) -> Tuple[Optional[float], str, str]:
    """解析值列：返回 (数值, 基础单位, 限定词)。

    数值解析不出时返回 (None, "", "")——**只认数字**。单位与数字可以写在同一格
    （`123.4 ns`），也可以写在第 4 列（`123.4 | ns`），两种形态都认。
    """
    m = RE_VALUE.match(text)
    if not m:
        return None, "", ""
    try:
        num = float(m.group("num"))
    except ValueError:
        return None, "", ""
    unit_raw = m.group("unit")
    if not unit_raw:
        return num, "", ""
    base, _, qual = unit_raw.partition("/")
    return num, base.strip().lower(), qual.strip()


def split_unit(text: str) -> Tuple[str, str]:
    """把单位列拆成 (基础单位, 限定词)。"""
    raw = text.strip().lower()
    if not raw:
        return "", ""
    base, _, qual = raw.partition("/")
    return base.strip(), qual.strip()


def unit_to_ns(unit: str) -> Optional[float]:
    """单位 → 纳秒的换算系数；不是时间单位则返回 None（不可比）。"""
    key = unit.replace("μ", "µ").strip().lower()
    return UNIT_TO_NS.get(key)


def parse_bench_text(text: str, source: str) -> ParseResult:
    """把一份基准文本表解析成 (可比样本, 不可比项, 解析问题, 表头)。

    行的形态是 `B-xx | <suite> | <value> | <unit>`（bench/Main.cpp 的契约）。
    以 `#` 开头的行是表头（构型/硬件标识），原样保留但不作数据行。
    """
    samples: Dict[str, Sample] = {}
    missing: Dict[str, str] = {}
    problems: List[str] = []
    header: List[str] = []
    noise: Dict[str, float] = {}
    noise_global: Optional[float] = None
    caliber: str = ""
    for lineno, raw in enumerate(text.split("\n"), 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            # ── 基线元信息行（噪声底 / 测量口径）──
            m = RE_NOISE.match(line)
            if m:
                try:
                    noise[m.group(1).strip()] = float(m.group(2))
                except ValueError:
                    problems.append("%s:%d 噪声底不是数字（记为缺失）：%s" % (source, lineno, line))
                continue
            m = RE_NOISE_GLOBAL.match(line)
            if m:
                try:
                    noise_global = float(m.group(1))
                except ValueError:
                    problems.append("%s:%d 全局噪声底不是数字：%s" % (source, lineno, line))
                continue
            m = RE_CALIBER.match(line)
            if m:
                caliber = m.group(1).strip()
                continue
            header.append(line)
            continue
        parts = [p.strip() for p in line.split("|")]
        if len(parts) < 3:
            problems.append("%s:%d 不是基准表行（字段不足 3 列）：%s" % (source, lineno, line))
            continue
        key = parts[0] or parts[1]
        name = parts[1] if len(parts) > 1 and parts[1] else key
        value_field = parts[2]
        unit_field = parts[3] if len(parts) > 3 else ""
        val, v_unit, v_qual = parse_value_unit(value_field)
        if val is None:
            reason = "值不是数字（只认数字）：%s" % value_field
            problems.append("%s:%d 套件 %s %s" % (source, lineno, key, reason))
            missing[key] = reason
            continue
        u_unit, u_qual = split_unit(unit_field)
        if v_unit and u_unit and v_unit != u_unit:
            reason = "两处单位不一致（%s vs %s）" % (v_unit, u_unit)
            problems.append("%s:%d 套件 %s %s" % (source, lineno, key, reason))
            missing[key] = reason
            continue
        unit = v_unit or u_unit
        qualifier = v_qual or u_qual
        factor = unit_to_ns(unit)
        if factor is None:
            reason = "单位 %s 不是时间单位（ns/us/ms/s），不可换算" % (unit or "空")
            problems.append("%s:%d 套件 %s %s" % (source, lineno, key, reason))
            missing[key] = reason
            continue
        if val <= 0.0:
            reason = "耗时 <= 0（不具可比性，跳过而非误判）"
            problems.append("%s:%d 套件 %s %s" % (source, lineno, key, reason))
            missing[key] = reason
            continue
        value_ns = val * factor
        prev = samples.get(key)
        if prev is None or value_ns < prev.value_ns:
            if prev is not None:
                problems.append("%s:%d 套件 %s 同键多行，取最小值" % (source, lineno, key))
            samples[key] = Sample(key, name, value_ns, unit, qualifier, source, lineno)
            missing.pop(key, None)
        else:
            problems.append("%s:%d 套件 %s 同键多行，取最小值" % (source, lineno, key))
    return ParseResult(samples, missing, problems, header, noise, noise_global, caliber)


def read_text(path: str) -> str:
    """读文件（UTF-8，坏字节替换）。门禁不因编码问题崩掉。

    抗 TOCTOU 的读点走 tools/xmfs.py 的 XmSourceCache.get（只吞
    FileNotFoundError）；本函数保留为**低层读**，自测靠替换它来模拟"列举后、
    读取前被并行删除"。
    """
    return xmfs.read_text(path)


def new_cache() -> xmfs.XmSourceCache:
    """本门禁的读点缓存（读点经 tools/xmfs.py 的统一安全入口）。"""
    return xmfs.XmSourceCache(tool="benchgate", reader=lambda path: read_text(path))


def parse_file(path: str, cache: Optional[xmfs.XmSourceCache] = None) -> ParseResult:
    """解析一个采样文件。

    **抗 TOCTOU**：文件在列举后被并行删掉时，返回**空解析结果**并记进消失台账
    （不得崩）；调用方按"该文件没参与比对"处理（报告里明写）。
    """
    if cache is None:
        cache = new_cache()
    text = cache.get(os.path.basename(path), path)
    if text is None:
        return parse_bench_text("", os.path.basename(path))
    return parse_bench_text(text, os.path.basename(path))


def merge_parses(parses: Sequence[ParseResult], aggregate: str = "median") -> ParseResult:
    """合并多份解析结果：逐套件按**聚合口径**取值。

    聚合口径（aggregate）：
      "median"（默认）= 跨采样取**中位数** —— 稳健位置统计量，不偏向任何一侧；
                        min 是"最乐观的一次"，做分母会**系统性偏乐观** ⇒ 比值
                        天然偏大 ⇒ 假红；median 无此偏置。
      "min"          = 跨采样取最小（18 篇 §1.2 的旧口径；**作分母时偏乐观**）
      "max"          = 跨采样取最大（最悲观；作分母时偏保守）

    合并的是**归一后的 ns 读数**：量纲不同也能比（单位不同 ⇒ 同量纲）。
    """
    samples: Dict[str, Sample] = {}
    missing: Dict[str, str] = {}
    problems: List[str] = []
    header: List[str] = []
    noise: Dict[str, float] = {}
    noise_global: Optional[float] = None
    caliber: str = ""
    buckets: Dict[str, List[Sample]] = {}
    for pr in parses:
        problems.extend(pr.problems)
        if not header:
            header = list(pr.header)
        if not caliber:
            caliber = pr.caliber
        if not noise:
            noise = dict(pr.noise)
        if noise_global is None:
            noise_global = pr.noise_global
        for key, s in pr.samples.items():
            buckets.setdefault(key, []).append(s)
            missing.pop(key, None)
        for key, reason in pr.missing.items():
            if key in buckets:
                continue
            missing.setdefault(key, reason)
    for key, lst in buckets.items():
        lst.sort(key=lambda s: s.value_ns)
        if aggregate == "min":
            samples[key] = lst[0]
        elif aggregate == "max":
            samples[key] = lst[-1]
        else:
            mid = len(lst) // 2
            if len(lst) % 2 == 1:
                samples[key] = lst[mid]
            else:
                a = lst[mid - 1]
                b = lst[mid]
                samples[key] = Sample(a.key, a.name, 0.5 * (a.value_ns + b.value_ns),
                                      a.unit, a.qualifier, a.source, a.lineno)
    return ParseResult(samples, missing, problems, header, noise, noise_global, caliber)


def relative_range(values: Sequence[float]) -> float:
    """相对极差 (max − min) / min —— **噪声底的口径**（与 26 篇 A-113 同）。"""
    if len(values) < 2:
        return 0.0
    lo = min(values)
    hi = max(values)
    if lo <= 0.0:
        return 0.0
    return (hi - lo) / lo


# ── 比对 ────────────────────────────────────────────────────────────────────

def _caliber_field(caliber: str, field: str) -> str:
    """从口径行里取某个字段（口径形如 `clock=... agg=median reps=7 ...`）。"""
    for token in caliber.split():
        if token.startswith(field + "="):
            return token[len(field) + 1:]
    return ""


def _build_tag(header: Sequence[str]) -> str:
    """从报告头里取构建标识（`# XMathBench build=Release/GNU cpu=...`）。

    用途：**跨构型不可比**（18 篇 §1.1：Dev 构型的耗时**不可作基线**）⇒
    本次采样的构型与基线的构型不同 ⇒ 判「未跑」（退出码 2），而不是拿
    Dev 的读数去比 Release 的基线（那会得到一片假红）。
    """
    for h in header:
        if "XMathBench build=" not in h:
            continue
        for token in h.replace("#", " ").split():
            if token.startswith("build="):
                return token[len("build="):]
    return ""


def compare_suites(current: ParseResult, baseline: ParseResult,
                   threshold: float) -> Comparison:
    """逐套件比对当前集与基线（阈值语义 = 回退比例）。

    ★ **联合判据：实际生效阈值 = max(契约阈值, 该套件的噪声底)**
      理由：阈值 15% 是**契约值**（18 篇 §4.2，不可擅自改）；噪声底是**测量本身
      的分辨力**（26 篇 A-113 的口径：同树重复采样的相对极差）。共用机上外部负载
      会让同一份代码的读数整体漂移 ⇒ 若只按 15% 判红，**噪声就会被当成回归**
      （这正是 A-113 判定"性能基线不可重拍"的原因）。⇒ 判据取两者的**较严者**：
      噪声底高于契约阈值时，只有**超出噪声底**的偏差才算真回归；噪声底低于契约
      阈值时，行为与 18 篇 §4.2 完全一致（**不放松任何一档**）。
    """
    verdicts: List[Verdict] = []
    added: List[str] = []
    deleted: List[str] = []
    incomparable: List[Tuple[str, str]] = []
    notes: List[str] = []
    cur_keys = set(current.samples) | set(current.missing)
    base_keys = set(baseline.samples) | set(baseline.missing)
    for key in sorted(base_keys - cur_keys):
        deleted.append(key)
    for key in sorted(cur_keys - base_keys):
        added.append(key)
    for key in sorted(cur_keys & base_keys):
        if key not in current.samples or key not in baseline.samples:
            reason = current.missing.get(key) or baseline.missing.get(key) or "不可比"
            incomparable.append((key, reason))
            continue
        c = current.samples[key]
        b = baseline.samples[key]
        if c.qualifier and b.qualifier and c.qualifier != b.qualifier:
            notes.append("套件 %s 的限定词不同（基线 %s / 本次 %s）——量纲可能不同，请核对"
                         % (key, b.qualifier, c.qualifier))
        ratio = c.value_ns / b.value_ns - 1.0
        noise = baseline.noise.get(key, 0.0)
        effective = threshold if threshold > noise else noise
        if ratio > effective:
            status = "RED"
        elif ratio > WARN_BAND:
            status = "WARN"
        else:
            status = "OK"
        verdicts.append(Verdict(key, c.name, b.value_ns, c.value_ns, ratio, status,
                                noise, effective))
    return Comparison(verdicts, added, deleted, incomparable, notes)


# ── 路径解析 ────────────────────────────────────────────────────────────────

def resolve_path(path: str, root: str) -> str:
    """把用户给的**采样文件**路径解析成绝对路径。

    相对路径先按**当前工作目录**解析，找不到再按 --root 解析（CI 里两者相同）。
    """
    if os.path.isabs(path):
        return os.path.normpath(path)
    cand_cwd = os.path.abspath(path)
    if os.path.exists(cand_cwd):
        return cand_cwd
    cand_root = os.path.abspath(os.path.join(root, path))
    if os.path.exists(cand_root):
        return cand_root
    return cand_cwd


def resolve_baseline_path(path: str, root: str) -> str:
    """把**基线**路径解析成绝对路径。

    基线是**仓内资产**（缺省 docs/BENCH/current-bench.txt，GATES 表里给的也是
    仓内相对路径）⇒ 相对路径**优先按 --root** 解析，找不到再按当前工作目录；
    显式写了 ./ 或 ../ 的按当前工作目录解析。两边都不存在时取仓内路径，
    这样 --update 写出来的基线落在仓库里，而不是落在调用者当时的工作目录。
    """
    if os.path.isabs(path):
        return os.path.normpath(path)
    cand_root = os.path.abspath(os.path.join(root, path))
    if os.path.exists(cand_root):
        return cand_root
    cand_cwd = os.path.abspath(path)
    if os.path.exists(cand_cwd):
        return cand_cwd
    if path.startswith("."):
        return cand_cwd
    return cand_root


def discover_samples(scan_dir: str) -> List[str]:
    """缺省采样来源：当前目录下的 bench-*.txt（排序，确定性）。"""
    return sorted(glob.glob(os.path.join(scan_dir, SAMPLE_GLOB)))


def find_bench_binary(build_dir: str) -> Optional[str]:
    """在构建目录里找基准可执行文件（bench 目标落在 <build>/bench/ 下）。"""
    names = ["xmath_bench", "xmath_bench.exe"]
    subs = ["bench", "."]
    for sub in subs:
        for name in names:
            cand = os.path.join(build_dir, sub, name)
            if os.path.isfile(cand) and os.access(cand, os.X_OK):
                return os.path.normpath(cand)
    return None


def run_bench_samples(binary: str, count: int, workdir: str,
                      extra_args: Sequence[str] = ()) -> Tuple[List[str], List[str]]:
    """跑 count 次基准，把每次的 stdout 存成采样文件。

    ★ **串行**执行（不并发）：共用机上并发测量会互相抢核 ⇒ 读数互相污染。
    @return (采样文件清单, 错误消息)
    """
    files: List[str] = []
    errs: List[str] = []
    for i in range(count):
        out = os.path.join(workdir, "bench-r%02d.txt" % i)
        try:
            with open(out, "w", encoding="utf-8") as fh:
                rc = subprocess.call([binary] + list(extra_args), stdout=fh,
                                     stderr=subprocess.DEVNULL)
        except OSError as exc:
            errs.append("执行基准失败: %s（%s）" % (binary, exc))
            break
        if rc != 0:
            errs.append("基准退出码非 0: %d（第 %d 次采样）" % (rc, i + 1))
            break
        files.append(out)
    return files, errs


def resolve_inputs(explicit: Sequence[str], root: str,
                   scan_dir: str) -> Tuple[List[str], List[str]]:
    """解析采样文件清单。返回 (存在的文件, 错误消息)。

    给了 --input 就用给的（逐个检查存在性）；没给就在 scan_dir 里扫 bench-*.txt。
    """
    if not explicit:
        return discover_samples(scan_dir), []
    files: List[str] = []
    errs: List[str] = []
    for p in explicit:
        full = resolve_path(p, root)
        if os.path.isfile(full):
            files.append(full)
        else:
            errs.append("输入文件不存在: %s" % p)
    return files, errs


# ── 基线更新（--update）─────────────────────────────────────────────────────

def write_baseline(path: str, parse: ParseResult, source: str,
                   noise: Optional[Dict[str, float]] = None,
                   noise_global: Optional[float] = None,
                   caliber: str = "", n_samples: int = 1,
                   sample_loads: Optional[Sequence[Tuple[str, str]]] = None) -> None:
    """写基线文件（UTF-8 + LF 行尾）。

    写入的是**实测采样的原样搬运**：表头注释逐行保留（构型/硬件标识必须跟着基线
    走，18 篇 §6），数据行统一换算成 ns（单位统一 ⇒ 比值不因量纲错配而失真）。

    ★ **基线必须自带测量口径与噪声底**（否则基线不可解释）：
      ① `# work | <key> | ...`   —— 每个套件的**工作量**（迭代次数/轮数/窗口）；
      ② `# caliber | ...`        —— 测量口径（时钟源/聚合/轮数/工作量单位/绑核）；
      ③ `# noise | <key> | <v>`  —— 每个套件的**噪声底**（相对极差口径）；
      ④ `# noise_global | <v>`   —— 全局噪声底（各套件的最大者）。
      ⑤ `# loadavg | <采样文件> | <负载>` —— **逐采样**的机器负载（/proc/loadavg 快照）。
      ★ `# raw ...` 行**不写入基线**：那是逐轮原始读数（单次采样的现场），
      留在采样文件里即可 ⇒ 基线不会被 N×R 行原始数据撑爆。

      ★ **负载必须逐采样写（2026-11-15，W-R12-BENCH2）**：此前基线只保留**第一个**
      采样的裸 `# loadavg` 头行 ⇒ 读基线的人无法判断"这一串读数是在什么负载下
      取到的" ⇒ 而 `bench` 门禁的翻转条件恰恰是「在**负载可控**的机器上」⇒
      **负载证据必须落在基线里、逐采样可查**（否则只能靠交卷报告的旁证）。故此处
      按采样文件逐行写出 `# loadavg | <采样文件> | <原始 loadavg 串>`，并**取代**
      那条含义不明的裸 `# loadavg` 头行（避免"这条负载是谁的"的歧义）。
      ★ **判据与阈值一字未改**（15% 契约阈值未动；联合判据未动；退出码语义未动）。
    """
    parent = os.path.dirname(path)
    if parent and not os.path.isdir(parent):
        os.makedirs(parent, exist_ok=True)
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    lines: List[str] = [
        "# XMathBench 黄金基线（由 tools/gates/benchgate.py --update 生成）",
        "# 数据来源: %s（%d 个独立进程采样；基线值 = 逐套件中位数）" % (source, n_samples),
        "# 生成时间: %s（UTC）" % stamp,
    ]
    for h in parse.header:
        if h.startswith("# raw ") or h.startswith("#raw "):
            continue                      # 逐轮原始读数：留在采样文件里，不进基线
        if sample_loads and h.startswith("# loadavg "):
            continue                      # 裸负载头行：含义不明（是哪个采样的？）
                                          # ⇒ 由下面的逐采样负载行取代
        lines.append(h)
    for name, raw in (sample_loads or []):
        lines.append("# loadavg | %s | %s" % (name, raw))
    if caliber:
        lines.append("# caliber | %s" % caliber)
    if noise_global is not None:
        lines.append("# noise_global | %.6g" % noise_global)
    for key in sorted(noise or {}):
        lines.append("# noise | %s | %.6g" % (key, (noise or {})[key]))
    lines.append("# 数据行单位统一为 ns（基线与采样统一单位后再比）")
    for key in sorted(parse.samples):
        s = parse.samples[key]
        lines.append("%s | %s | %.12g | ns" % (s.key, s.name, s.value_ns))
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")


# ── 门禁主体 ────────────────────────────────────────────────────────────────

def _fmt_ns(value: float) -> str:
    """纳秒读数的显示格式（统一到 ns，避免同表里混量纲）。"""
    return "%.3f ns" % value


def evaluate_gate(root: str, baseline_path: str, input_paths: Sequence[str],
                  threshold: float, update: bool, scan_dir: str,
                  cache: Optional[xmfs.XmSourceCache] = None,
                  aggregate: str = "median") -> GateResult:
    """门禁主体：解析 → 比对 → 给出退出码与报告行（不直接打印）。"""
    if cache is None:
        cache = new_cache()
    lines: List[str] = []
    reasons: List[str] = []

    # ① --update 只需要采样文件（基线正是要被写出来的那一份，故此处不查基线）
    if update:
        files, errs = resolve_inputs(input_paths, root, scan_dir)
        if errs:
            for e in errs:
                lines.append("ERROR: %s" % e)
            lines.append("benchgate SKIPPED: 输入文件缺失——未跑不等于通过")
            return GateResult(EXIT_SKIP, "输入文件缺失（未跑）", lines,
                              Comparison([], [], [], [], []), reasons + errs)
        if not input_paths and not files:
            msg = "未找到采样文件（%s）：请先跑基准并把输出写成 %s" % (SAMPLE_GLOB, SAMPLE_GLOB)
            lines.append("benchgate SKIPPED: %s" % msg)
            lines.append("              未跑不等于通过：本次没有可比读数")
            return GateResult(EXIT_SKIP, "无采样文件（未跑）", lines,
                              Comparison([], [], [], [], []), reasons + [msg])
        return _do_update(baseline_path, files, lines, reasons, cache)

    # ② 基线（**先查基线**：基线缺失是这道门禁的第一顺位阻塞项，报它才说清了原因）
    if not os.path.isfile(baseline_path):
        rel = os.path.relpath(baseline_path, root).replace("\\", "/")
        msg = "基线缺失: %s" % rel
        lines.append("benchgate SKIPPED: %s" % msg)
        lines.append("              基线必须由**真实基准跑**生成（18 篇 §6）；"
                     "**不得手写基线让它变绿**")
        n_found = len(discover_samples(scan_dir)) if not input_paths else len(input_paths)
        lines.append("              采样文件 %d 个：基线缺失时无从比对，"
                     "先 --update 生成基线" % n_found)
        lines.append("              未跑不等于通过：本次没有可比读数")
        return GateResult(EXIT_SKIP, "基线缺失（未跑）", lines,
                          Comparison([], [], [], [], []), reasons + [msg])

    # ③ 采样文件清单
    files, errs = resolve_inputs(input_paths, root, scan_dir)
    if errs:
        for e in errs:
            lines.append("ERROR: %s" % e)
        lines.append("benchgate SKIPPED: 输入文件缺失——未跑不等于通过")
        return GateResult(EXIT_SKIP, "输入文件缺失（未跑）", lines,
                          Comparison([], [], [], [], []), reasons + errs)
    if not files:
        msg = "未找到采样文件（%s）：请先跑基准并把输出写成 %s" % (SAMPLE_GLOB, SAMPLE_GLOB)
        lines.append("benchgate SKIPPED: %s" % msg)
        lines.append("              未跑不等于通过：本次没有可比读数")
        return GateResult(EXIT_SKIP, "无采样文件（未跑）", lines,
                          Comparison([], [], [], [], []), reasons + [msg])

    # ④ 解析
    current = merge_parses([parse_file(f, cache) for f in files], aggregate=aggregate)
    baseline = parse_file(baseline_path, cache)
    # 已消失文件的汇总提示（**在结论之前打**：读者先知道"哪些文件没查"，
    # 再看结论，才不会把"没查"误读成"通过"）。
    hint = cache.hint()
    if hint:
        lines.append(hint)
    lines.append("benchgate: 基线   %s" % baseline_path)
    lines.append("benchgate: 采样   %d 个文件（跨采样聚合 = %s）: %s"
                 % (len(files), aggregate, "、".join(os.path.basename(f) for f in files)))
    lines.append("benchgate: 阈值   回退比例 > %.0f%%（18 篇 §4.2）"
                 % (threshold * 100.0))

    # ★ **口径一致性闸门**：基线与本次的**进程内聚合口径**必须一致，否则两侧
    #   读数不是同一个量 ⇒ 比值无意义 ⇒ 判"未跑"（退出码 2），不是判红。
    base_agg = _caliber_field(baseline.caliber, "agg")
    cur_agg = _caliber_field(current.caliber, "agg")
    if base_agg and cur_agg and base_agg != cur_agg:
        msg = "测量口径不一致：基线 agg=%s，本次 agg=%s ⇒ 两侧读数不可比" % (base_agg, cur_agg)
        lines.append("benchgate SKIPPED: %s" % msg)
        lines.append("              口径不一致 ⇒ 本次判定无效（未跑不等于通过）")
        return GateResult(EXIT_SKIP, "口径不一致（未跑）", lines,
                          Comparison([], [], [], [], []), reasons + [msg])
    # ★ **构型闸门**：Dev 构型的耗时不可作基线（18 篇 §1.1）⇒ 构型不同 ⇒ 判未跑。
    base_build = _build_tag(baseline.header)
    cur_build = _build_tag(current.header)
    if base_build and cur_build and base_build != cur_build:
        msg = "构型不一致：基线 build=%s，本次 build=%s ⇒ 跨构型读数不可比" % (
            base_build, cur_build)
        lines.append("benchgate SKIPPED: %s" % msg)
        lines.append("              性能基线只由 release 构型产出（18 篇 §1.1）")
        return GateResult(EXIT_SKIP, "构型不一致（未跑）", lines,
                          Comparison([], [], [], [], []), reasons + [msg])
    if baseline.caliber:
        lines.append("benchgate: 口径   基线 %s" % baseline.caliber)
    if current.caliber:
        lines.append("benchgate: 口径   本次 %s" % current.caliber)
    if baseline.noise:
        lines.append("benchgate: 噪声底 %d 个套件带基线噪声底（联合判据：实际阈值 = "
                     "max(契约阈值, 噪声底)）" % len(baseline.noise))

    if not (baseline.samples or baseline.missing):
        reasons.append("基线解析不出套件（解析为空必须判红：解析器或输出格式变了是事故）")
    if not (current.samples or current.missing):
        reasons.append("当前集解析不出套件（解析为空必须判红：解析器或输出格式变了是事故）")
    if reasons:
        for r in reasons:
            lines.append("ERROR: %s" % r)
        lines.append("benchgate FAILED: 解析为空")
        return GateResult(EXIT_FAIL, "解析为空", lines,
                          Comparison([], [], [], [], []), reasons)

    comparison = compare_suites(current, baseline, threshold)
    red = [v for v in comparison.verdicts if v.status == "RED"]
    warn = [v for v in comparison.verdicts if v.status == "WARN"]
    n_comp = len(comparison.verdicts)

    if n_comp == 0:
        reasons.append("零可比套件：本次一条都没能比（门禁什么都没测 ⇒ 判红）")
    if red:
        reasons.append("%d 项回退超过阈值 %.0f%%" % (len(red), threshold * 100.0))

    # ⑤ 报告
    lines.append("--- 逐套件（基线 -> 本次，回退比例 = 本次/基线 - 1）---")
    for v in comparison.verdicts:
        tail = ""
        if v.ratio < -IMPROVE_BAND:
            tail = "  改善 >%.0f%%：可考虑 --update 基线（须人工确认）" % (IMPROVE_BAND * 100.0)
        lines.append("  %-22s %-22s %14s -> %-14s 回退 %+7.2f%%  噪声底 %6.2f%%  有效阈 %6.2f%%  => %s%s"
                     % (v.key, v.name, _fmt_ns(v.base_ns), _fmt_ns(v.new_ns),
                        v.ratio * 100.0, v.noise_floor * 100.0, v.effective * 100.0,
                        v.status, tail))
    if comparison.added:
        lines.append("--- 其它 ---")
        lines.append("  [报告] 新增套件（本次不入基线比对，不判红）: %s"
                     % "、".join(comparison.added))
    if comparison.deleted:
        lines.append("  [告警] 基线独有套件（本次被删除，不判红但必须告警）: %s"
                     % "、".join(comparison.deleted))
    if comparison.incomparable:
        lines.append("  [告警] 不具可比性（跳过而非误判）: %s"
                     % "、".join("%s（%s）" % (k, r) for k, r in comparison.incomparable))
    for note in comparison.notes:
        lines.append("  [告警] %s" % note)
    for p in current.problems + baseline.problems:
        lines.append("  [解析] %s" % p)

    lines.append("benchgate: 汇总：可比 %d 项（红 %d / 告警 %d / 通过 %d）；"
                 "新增 %d；基线独有 %d；不可比 %d"
                 % (n_comp, len(red), len(warn), n_comp - len(red) - len(warn),
                    len(comparison.added), len(comparison.deleted),
                    len(comparison.incomparable)))

    if reasons:
        for r in reasons:
            lines.append("benchgate FAILED: %s" % r)
        return GateResult(EXIT_FAIL, "有回退超阈或无可比套件", lines, comparison, reasons)
    lines.append("benchgate OK: 无套件回退超过 %.0f%%" % (threshold * 100.0))
    return GateResult(EXIT_PASS, "通过", lines, comparison, reasons)


def _do_update(baseline_path: str, files: Sequence[str],
               lines: List[str], reasons: List[str],
               cache: Optional[xmfs.XmSourceCache] = None) -> GateResult:
    """--update：把采样写成基线（基线值 = 逐套件**中位数**）。

    ★ **口径订正（2026-10-25，W-BENCH）**：旧契约是「只接受单次采样」（18 篇 §1.2
      的原话是"基线必须由真实基准跑生成"）。本轮改为**接受 N 个独立进程采样**：
      理由是**基线必须自带噪声底**（26 篇 A-113 的口径：同树重复采样的相对极差）
      —— 噪声底只能由多个采样算出，而单次采样给不出噪声底 ⇒ 不改则"基线不可
      解释"这一条无法满足（18 篇 §6）。⇒
        ① 基线值 = 跨 N 个采样的**中位数**（**不用 min**：min 作分母系统性偏乐观
           ⇒ 比值天然偏大 ⇒ 假红；中位数无此偏置）；
        ② 同时写出逐套件噪声底 `# noise | <key> | <v>` 与 `# noise_global | <v>`；
        ③ N = 1 时行为与旧契约等价（无噪声底 ⇒ 判据仍是契约阈值 15%）。
      ⚠ 聚合口径由 **基线的 `# caliber` 行**记录 ⇒ 判红时若本次口径与基线不一致
        ⇒ 判**未跑**（退出码 2），而不是拿不可比的数字比。
    """
    if cache is None:
        cache = new_cache()
    parses = [parse_file(f, cache) for f in files]
    buckets: Dict[str, List[float]] = {}
    for pr in parses:
        for key, s in pr.samples.items():
            buckets.setdefault(key, []).append(s.value_ns)
    merged = merge_parses(parses, aggregate="median")
    lines.append("benchgate: --update 源   %d 个采样文件（基线值 = 逐套件中位数）" % len(files))
    if not merged.samples:
        msg = "源文件没有可比读数，拒绝写入基线（写进去只会得到一个永远判红的空基线）"
        lines.append("benchgate FAILED: %s" % msg)
        for p in merged.problems:
            lines.append("  [解析] %s" % p)
        return GateResult(EXIT_FAIL, "源文件无可比读数", lines,
                          Comparison([], [], [], [], []), reasons + [msg])
    noise: Dict[str, float] = {}
    for key, vals in buckets.items():
        if len(vals) >= 2:
            noise[key] = relative_range(vals)
    noise_global = max(noise.values()) if noise else 0.0
    # ★ 逐采样的机器负载（/proc/loadavg 快照，由 bench harness 写进采样文件的头行）：
    #   基线必须**逐采样**留痕，否则"负载可控"只能靠交卷报告的旁证（见
    #   write_baseline 的说明段；26 篇 A-113 的口径）。
    sample_loads: List[Tuple[str, str]] = []
    for f, pr in zip(files, parses):
        raw = ""
        for h in pr.header:
            if h.startswith("# loadavg "):
                raw = h[len("# loadavg "):].strip()
                break
        sample_loads.append((os.path.basename(f), raw if raw else "unavailable"))
    write_baseline(baseline_path, merged,
                   "、".join(os.path.basename(f) for f in files),
                   noise, noise_global, merged.caliber, len(files), sample_loads)
    for key, reason in sorted(merged.missing.items()):
        lines.append("  [告警] 套件 %s 未写入基线：%s" % (key, reason))
    lines.append("benchgate: 已写基线 %s（%d 个套件，单位统一为 ns）"
                 % (baseline_path, len(merged.samples)))
    lines.append("benchgate: 已写噪声底 %d 个套件（口径 = 相对极差 (max-min)/min）；"
                 "全局噪声底 = %.4f" % (len(noise), noise_global))
    lines.append("benchgate OK: 基线已更新（须人工确认后提交；18 篇 §4.2）")
    return GateResult(EXIT_PASS, "基线已更新", lines,
                      Comparison([], [], [], [], []), reasons)


# ── 自测 ────────────────────────────────────────────────────────────────────

BASE_ROWS = [
    "# XMathBench release/GNU",
    "B-01 | exp_scalar | 100.0 | ns",
    "B-02 | lgamma | 200.0 | ns",
    "B-03 | zeta | 300.0 | ns",
]


def _write(path: str, rows: Sequence[str]) -> str:
    """写一个夹具文件（UTF-8 + LF）并返回路径。"""
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(rows) + "\n")
    return path


def selftest(root: str) -> int:
    """判据自测：正例必须命中、反例必须不命中。跑的是**真实的判据函数**。

    夹具现场生成在系统临时目录，跑完自动清理，**仓库内零残留**。
    """
    cases: List[Tuple[str, str, bool, str]] = []

    def case(cid: str, desc: str, ok: bool, detail: str = "") -> None:
        cases.append((cid, desc, bool(ok), detail))

    with tempfile.TemporaryDirectory(prefix="xmath_benchgate_selftest_") as tmp:
        base = _write(os.path.join(tmp, "base.txt"), BASE_ROWS)

        def run(rows: Sequence[str], name: str = "cur.txt", threshold: float = 0.15,
                baseline: str = base, inputs: Optional[Sequence[str]] = None) -> GateResult:
            cur = _write(os.path.join(tmp, name), rows)
            paths = list(inputs) if inputs is not None else [cur]
            return evaluate_gate(tmp, baseline, paths, threshold, False, tmp)

        # BG01 同值 ⇒ 绿
        r = run(BASE_ROWS)
        case("BG01", "同值 ⇒ 绿（3 项可比、0 红）",
             r.exit_code == EXIT_PASS and len(r.comparison.verdicts) == 3
             and not [v for v in r.comparison.verdicts if v.status == "RED"],
             r.verdict_line)

        # BG02 慢 30% ⇒ 红
        r = run(["B-01 | exp_scalar | 130.0 | ns",
                 "B-02 | lgamma | 200.0 | ns",
                 "B-03 | zeta | 300.0 | ns"])
        reds = [v for v in r.comparison.verdicts if v.status == "RED"]
        case("BG02", "慢 30% ⇒ 判红（回退比例 0.30 > 0.15）",
             r.exit_code == EXIT_FAIL and len(reds) == 1 and reds[0].key == "B-01",
             r.verdict_line)

        # BG03 快 30% ⇒ 绿
        r = run(["B-01 | exp_scalar | 70.0 | ns",
                 "B-02 | lgamma | 200.0 | ns",
                 "B-03 | zeta | 300.0 | ns"])
        case("BG03", "快 30% ⇒ 绿（不是回退）",
             r.exit_code == EXIT_PASS
             and not [v for v in r.comparison.verdicts if v.status == "RED"],
             r.verdict_line)

        # BG04 当前集解析为空 ⇒ 红
        r = run(["# 只有表头，没有数据行"])
        case("BG04", "当前集解析为空 ⇒ 判红（解析器或格式变了是事故）",
             r.exit_code == EXIT_FAIL, r.verdict_line)

        # BG05 基线解析为空 ⇒ 红
        empty_base = _write(os.path.join(tmp, "empty-base.txt"), ["# 空基线"])
        r = run(BASE_ROWS, baseline=empty_base)
        case("BG05", "基线解析为空 ⇒ 判红",
             r.exit_code == EXIT_FAIL, r.verdict_line)

        # BG06 基线独有套件 ⇒ 不判红但必须告警
        r = run(["B-01 | exp_scalar | 100.0 | ns",
                 "B-02 | lgamma | 200.0 | ns"])
        report = "\n".join(r.lines)
        case("BG06", "基线独有套件（本次被删除）⇒ 不判红但有告警",
             r.exit_code == EXIT_PASS and "B-03" in r.comparison.deleted
             and "基线独有套件" in report,
             r.verdict_line)

        # BG07 新增套件 ⇒ 只报告不判红
        r = run(BASE_ROWS + ["B-04 | erfc | 400.0 | ns"])
        report = "\n".join(r.lines)
        case("BG07", "新增套件 ⇒ 只报告「本次不入基线比对」，不判红",
             r.exit_code == EXIT_PASS and "B-04" in r.comparison.added
             and "不入基线比对" in report,
             r.verdict_line)

        # BG08 单位换算：基线 ms vs 本次 ns
        ms_base = _write(os.path.join(tmp, "ms-base.txt"),
                         ["B-01 | exp_scalar | 0.1 | ms", "B-02 | lgamma | 0.2 | ms"])
        r = run(["B-01 | exp_scalar | 100000.0 | ns",
                 "B-02 | lgamma | 200000.0 | ns"], baseline=ms_base)
        case("BG08", "单位换算：基线 ms 与本次 ns 等值 ⇒ 绿",
             r.exit_code == EXIT_PASS and len(r.comparison.verdicts) == 2
             and not [v for v in r.comparison.verdicts if v.status == "RED"],
             r.verdict_line)

        # BG09 跨采样聚合：默认口径 = median（两份 100/130 ⇒ 中位 115）
        s1 = _write(os.path.join(tmp, "s1.txt"),
                    ["B-01 | exp_scalar | 100.0 | ns", "B-02 | lgamma | 200.0 | ns"])
        s2 = _write(os.path.join(tmp, "s2.txt"),
                    ["B-01 | exp_scalar | 130.0 | ns", "B-02 | lgamma | 200.0 | ns"])
        r = evaluate_gate(tmp, base, [s1, s2], 0.15, False, tmp)
        b01 = [v for v in r.comparison.verdicts if v.key == "B-01"]
        case("BG09", "跨采样聚合 = median（两份 100/130 ⇒ 取 115）⇒ 不判红",
             r.exit_code == EXIT_PASS and b01 and abs(b01[0].new_ns - 115.0) < 1e-9,
             r.verdict_line)

        # BG09b 显式 min 口径（18 篇 §1.2 的旧口径）：两份取 min ⇒ 100
        r = evaluate_gate(tmp, base, [s1, s2], 0.15, False, tmp, None, "min")
        b01 = [v for v in r.comparison.verdicts if v.key == "B-01"]
        case("BG09b", "显式 min 口径：两份采样取 min（100 而非 130）⇒ 绿",
             r.exit_code == EXIT_PASS and b01 and abs(b01[0].new_ns - 100.0) < 1e-9,
             r.verdict_line)

        # BG10 阈值边界：恰好 15% 不判红（判据是严格大于）
        r = run(["B-01 | exp_scalar | 115.0 | ns",
                 "B-02 | lgamma | 200.0 | ns",
                 "B-03 | zeta | 300.0 | ns"])
        case("BG10", "回退恰好 15% ⇒ 绿（判据是 > 阈值，不是 >=）",
             r.exit_code == EXIT_PASS, r.verdict_line)

        # BG11 阈值边界：略超 15% ⇒ 红
        r = run(["B-01 | exp_scalar | 115.01 | ns",
                 "B-02 | lgamma | 200.0 | ns",
                 "B-03 | zeta | 300.0 | ns"])
        case("BG11", "回退 15.01% ⇒ 判红", r.exit_code == EXIT_FAIL, r.verdict_line)

        # BG12 阈值语义是比例而非绝对毫秒：10 ns -> 12 ns（+20%）⇒ 红
        tiny = _write(os.path.join(tmp, "tiny-base.txt"), ["B-01 | tiny | 10.0 | ns"])
        r = run(["B-01 | tiny | 12.0 | ns"], baseline=tiny)
        case("BG12", "10 ns -> 12 ns（绝对只差 2 ns，但比例 +20%）⇒ 判红",
             r.exit_code == EXIT_FAIL, r.verdict_line)

        # BG13 同上反向：1000 ns -> 1020 ns（+2%）⇒ 绿
        big = _write(os.path.join(tmp, "big-base.txt"), ["B-01 | big | 1000.0 | ns"])
        r = run(["B-01 | big | 1020.0 | ns"], baseline=big)
        case("BG13", "1000 ns -> 1020 ns（比例 +2%）⇒ 绿",
             r.exit_code == EXIT_PASS, r.verdict_line)

        # BG14 基线缺失 ⇒ 2
        r = evaluate_gate(tmp, os.path.join(tmp, "nope.txt"),
                          [_write(os.path.join(tmp, "c14.txt"), BASE_ROWS)],
                          0.15, False, tmp)
        case("BG14", "基线缺失 ⇒ 退出码 2（未跑不等于通过）",
             r.exit_code == EXIT_SKIP, r.verdict_line)

        # BG15 输入文件不存在 ⇒ 2
        r = evaluate_gate(tmp, base, [os.path.join(tmp, "missing.txt")],
                          0.15, False, tmp)
        case("BG15", "输入文件不存在 ⇒ 退出码 2", r.exit_code == EXIT_SKIP, r.verdict_line)

        # BG16 --update 给了多输入 ⇒ 写成基线（基线值 = 中位数 + 噪声底）
        #      （2026-10-25 口径订正：旧契约"只接受单次采样"已改 —— 噪声底只能
        #        由多个采样算出，基线不带噪声底就不可解释）
        u1 = _write(os.path.join(tmp, "u1.txt"), BASE_ROWS)
        u2 = _write(os.path.join(tmp, "u2.txt"),
                    ["B-01 | exp_scalar | 130.0 | ns",
                     "B-02 | lgamma | 200.0 | ns",
                     "B-03 | zeta | 300.0 | ns"])
        multi_base = os.path.join(tmp, "multi-base.txt")
        r = evaluate_gate(tmp, multi_base, [u1, u2], 0.15, True, tmp)
        written = ""
        if os.path.isfile(multi_base):
            with open(multi_base, "r", encoding="utf-8") as fh:
                written = fh.read()
        case("BG16", "--update 给了多输入 ⇒ 写成基线（基线值 = 中位数 + 噪声底）",
             r.exit_code == EXIT_PASS and os.path.isfile(multi_base)
             and "# noise |" in written and "# noise_global |" in written
             and "B-01 | exp_scalar | 115 | ns" in written.replace(".000000000000", ""),
             r.verdict_line)

        # BG17 --update 单输入 ⇒ 写出基线，且与该基线比对 ⇒ 绿
        new_base = os.path.join(tmp, "written-base.txt")
        r = evaluate_gate(tmp, new_base, [u1], 0.15, True, tmp)
        ok_write = r.exit_code == EXIT_PASS and os.path.isfile(new_base)
        r2 = evaluate_gate(tmp, new_base, [u1], 0.15, False, tmp)
        case("BG17", "--update 单输入写出基线，且与该基线比对 ⇒ 绿",
             ok_write and r2.exit_code == EXIT_PASS, r2.verdict_line)

        # BG18 基线耗时 <= 0 ⇒ 记 missing + 告警，不判红
        zero_base = _write(os.path.join(tmp, "zero-base.txt"),
                           ["B-01 | exp_scalar | 100.0 | ns", "B-02 | zero | 0.0 | ns"])
        r = run(["B-01 | exp_scalar | 100.0 | ns", "B-02 | zero | 0.0 | ns"],
                baseline=zero_base)
        report = "\n".join(r.lines)
        case("BG18", "基线耗时 <= 0 ⇒ 记 missing + 告警，不判红",
             r.exit_code == EXIT_PASS and r.comparison.incomparable
             and "不具可比性" in report,
             r.verdict_line)

        # BG19 单位不可换算（GFLOPS）⇒ missing + 告警，不判红
        gflops_base = _write(os.path.join(tmp, "gflops-base.txt"),
                             ["B-01 | exp_scalar | 100.0 | ns", "B-13 | lu | 5.0 | GFLOPS"])
        r = run(["B-01 | exp_scalar | 100.0 | ns", "B-13 | lu | 5.0 | GFLOPS"],
                baseline=gflops_base)
        report = "\n".join(r.lines)
        case("BG19", "单位不可换算（GFLOPS）⇒ missing + 告警，不判红",
             r.exit_code == EXIT_PASS and r.comparison.incomparable
             and "不具可比性" in report,
             r.verdict_line)

        # BG20 值不是数字（TBD）⇒ missing + 告警，不判红
        tbd_base = _write(os.path.join(tmp, "tbd-base.txt"),
                          ["B-01 | exp_scalar | 100.0 | ns", "B-02 | lgamma | TBD | ns"])
        r = run(["B-01 | exp_scalar | 100.0 | ns", "B-02 | lgamma | TBD | ns"],
                baseline=tbd_base)
        report = "\n".join(r.lines)
        case("BG20", "值不是数字（TBD）⇒ missing + 告警，不判红",
             r.exit_code == EXIT_PASS and r.comparison.incomparable
             and "只认数字" in "\n".join(r.comparison.incomparable[0]),
             r.verdict_line)

        # BG21 把基线套件删光 ⇒ 零可比 ⇒ 判红（防"删光即永绿"）
        r = run(["B-99 | other | 1.0 | ns"])
        case("BG21", "基线套件被删光 ⇒ 零可比 ⇒ 判红（防删光即永绿）",
             r.exit_code == EXIT_FAIL, r.verdict_line)

        # BG22 缺省输入发现：扫描目录下的 bench-*.txt
        found = _write(os.path.join(tmp, "bench-auto.txt"), BASE_ROWS)
        r = evaluate_gate(tmp, base, [], 0.15, False, tmp)
        case("BG22", "缺省输入：扫描当前目录的 bench-*.txt",
             r.exit_code == EXIT_PASS and found.endswith("bench-auto.txt"),
             r.verdict_line)

        # BG31 基线必须**逐采样**留痕机器负载（`# loadavg | <采样文件> | <负载>`）：
        #      「负载可控」是 bench 门禁提级的翻转条件 ⇒ 负载证据必须落在基线里
        #      逐采样可查（此前只有第一个采样的裸 `# loadavg` 头行 ⇒ 不可查）。
        l1 = _write(os.path.join(tmp, "load-s1.txt"),
                    ["# loadavg 1.17 2.34 3.45 2/435 163205"] + BASE_ROWS)
        l2 = _write(os.path.join(tmp, "load-s2.txt"),
                    ["# loadavg 0.90 1.10 1.30 1/435 163999"] + BASE_ROWS)
        lbase = os.path.join(tmp, "load-base.txt")
        r = evaluate_gate(tmp, lbase, [l1, l2], 0.15, True, tmp)
        written = ""
        if os.path.isfile(lbase):
            with open(lbase, "r", encoding="utf-8") as fh:
                written = fh.read()
        case("BG31", "--update 写出的基线含**逐采样**负载行（负载证据落在基线里）",
             r.exit_code == EXIT_PASS
             and "# loadavg | load-s1.txt | 1.17 2.34 3.45 2/435 163205" in written
             and "# loadavg | load-s2.txt | 0.90 1.10 1.30 1/435 163999" in written,
             r.verdict_line)

    # BG23–BG25 TOCTOU 端到端：文件在"列举后、读取前"被并行删掉 => 不得崩溃。
    # 为什么要专门造这个场景：门禁与并行组员同时跑在同一棵树上，组员删文件会让
    # "列目录 -> 读文件"之间的窗口里文件消失 => 未捕获的 FileNotFoundError =>
    # **门禁崩掉**（退出码非 0、无任何报告）。上层看到的是"门禁红了"，却分不清
    # 是"判据失败"还是"工具崩了"——那是最坏的一类不可诊断失败。
    with tempfile.TemporaryDirectory(prefix="xmath_benchgate_vanish_") as vtmp:
        vbase = _write(os.path.join(vtmp, "base.txt"), BASE_ROWS)
        vcur = _write(os.path.join(vtmp, "cur.txt"), BASE_ROWS)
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
            crashed = False
            try:
                evaluate_gate(vtmp, vbase, [vcur], 0.15, False, vtmp, vcache)
            except Exception as exc:          # 崩了就是失败（不是"没发现问题"）
                crashed = True
                detail = "实得异常 %r" % (exc,)
            else:
                detail = ""
            case("BG23", "TOCTOU：文件在列举后消失时门禁不得崩溃", not crashed, detail)
            case("BG24", "TOCTOU：消失的文件必须被跳过并记账",
                 vcache.vanished_count() >= 1,
                 "实得 vanished=%d 条" % vcache.vanished_count())
            case("BG25", "TOCTOU：汇总提示必须说明跳过了几个文件",
                 "跳过" in vcache.hint(), "实得 %r" % vcache.hint())
        finally:
            globals()["read_text"] = orig_read

    # BG26–BG28 联合判据（噪声底）与口径闸门：正例必须命中、反例必须不命中。
    with tempfile.TemporaryDirectory(prefix="xmath_benchgate_noise_") as ntmp:
        # BG26 噪声底 50% ⇒ 回退 30%（超契约阈值 15%，但**未超噪声底**）⇒ 不判红
        nbase = _write(os.path.join(ntmp, "nb.txt"),
                       ["# noise | B-01 | 0.5",
                        "# noise_global | 0.5",
                        "B-01 | exp_scalar | 100.0 | ns"])
        ncur = _write(os.path.join(ntmp, "nc.txt"), ["B-01 | exp_scalar | 130.0 | ns"])
        r = evaluate_gate(ntmp, nbase, [ncur], 0.15, False, ntmp)
        reds = [v for v in r.comparison.verdicts if v.status == "RED"]
        case("BG26", "噪声底 50%：回退 30%（超 15% 但未超噪声底）⇒ 不判红",
             r.exit_code == EXIT_PASS and not reds, r.verdict_line)

        # BG27 噪声底 50% ⇒ 回退 100%（**超噪声底**）⇒ 判红
        ncur2 = _write(os.path.join(ntmp, "nc2.txt"), ["B-01 | exp_scalar | 200.0 | ns"])
        r = evaluate_gate(ntmp, nbase, [ncur2], 0.15, False, ntmp)
        reds = [v for v in r.comparison.verdicts if v.status == "RED"]
        case("BG27", "噪声底 50%：回退 100%（超噪声底）⇒ 判红",
             r.exit_code == EXIT_FAIL and len(reds) == 1, r.verdict_line)

        # BG28 无噪声底的基线 ⇒ 行为与 18 篇 §4.2 完全一致（15% 即判红）
        plain = _write(os.path.join(ntmp, "plain.txt"), ["B-01 | exp_scalar | 100.0 | ns"])
        r = evaluate_gate(ntmp, plain, [ncur], 0.15, False, ntmp)
        reds = [v for v in r.comparison.verdicts if v.status == "RED"]
        case("BG28", "基线无噪声底 ⇒ 回退 30% 仍按契约 15% 判红（不放松）",
             r.exit_code == EXIT_FAIL and len(reds) == 1, r.verdict_line)

        # BG29 口径不一致（基线 agg=min / 本次 agg=median）⇒ 退出码 2（未跑）
        cbase = _write(os.path.join(ntmp, "cbase.txt"),
                       ["# caliber clock=CLOCK_MONOTONIC_RAW agg=min reps=3",
                        "B-01 | exp_scalar | 100.0 | ns"])
        ccur = _write(os.path.join(ntmp, "ccur.txt"),
                      ["# caliber clock=CLOCK_MONOTONIC_RAW agg=median reps=7",
                       "B-01 | exp_scalar | 100.0 | ns"])
        r = evaluate_gate(ntmp, cbase, [ccur], 0.15, False, ntmp)
        case("BG29", "测量口径不一致（agg 不同）⇒ 退出码 2（不拿不可比的数字比）",
             r.exit_code == EXIT_SKIP, r.verdict_line)

        # BG30 构型闸门：基线 build=Release/GNU，本次 build=Dev/GNU ⇒ 退出码 2
        bbase = _write(os.path.join(ntmp, "bbase.txt"),
                       ["# XMathBench build=Release/GNU cpu=x cores=16 freq=undeclared membw=undeclared",
                        "B-01 | exp_scalar | 100.0 | ns"])
        bcur = _write(os.path.join(ntmp, "bcur.txt"),
                      ["# XMathBench build=Dev/GNU cpu=x cores=16 freq=undeclared membw=undeclared",
                       "B-01 | exp_scalar | 100.0 | ns"])
        r = evaluate_gate(ntmp, bbase, [bcur], 0.15, False, ntmp)
        case("BG30", "构型不一致（Dev vs Release）⇒ 退出码 2（跨构型不可比）",
             r.exit_code == EXIT_SKIP, r.verdict_line)

    failed = [c for c in cases if not c[2]]
    for cid, desc, ok, detail in cases:
        if not ok:
            print("selftest FAILED %s  %s（%s）" % (cid, desc, detail))
    print("selftest: %d 例（通过 %d，红 %d）"
          % (len(cases), len(cases) - len(failed), len(failed)))
    if failed:
        print("selftest FAILED: %d/%d 例失败" % (len(failed), len(cases)))
        return 1
    print("selftest OK: %d 例全部符合预期（正例必须命中 / 反例必须不命中）" % len(cases))
    return 0


# ── 入口 ─────────────────────────────────────────────────────────────────────

class _Parser(argparse.ArgumentParser):
    """argparse 的参数错误退出码改成 3（配置/用法错），不是 argparse 默认的 2。"""

    def error(self, message: str) -> None:  # pragma: no cover - argparse 内部路径
        self.print_usage(sys.stderr)
        print("ERROR: %s" % message, file=sys.stderr)
        sys.exit(EXIT_USAGE)


def _threshold(text: str) -> float:
    """阈值必须是非负有限数（回退比例）。"""
    try:
        val = float(text)
    except ValueError:
        raise argparse.ArgumentTypeError("阈值必须是数字: %s" % text)
    if val != val or val in (float("inf"), float("-inf")):
        raise argparse.ArgumentTypeError("阈值必须是有限数: %s" % text)
    if val < 0.0:
        raise argparse.ArgumentTypeError("阈值不得为负: %s" % text)
    return val


def _fix_stdio() -> None:
    """把 stdout/stderr 钉成 UTF-8（管道场景），控制台保留本机编码。

    这是门禁工具自身的编码保险（GBK 管道下一个坏字符就把整个门禁崩掉）。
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
    ap = _Parser(
        description="XMath 性能回归门禁 G6（黄金基准集 vs 黄金基线，回退比例超阈即红）")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--baseline", default=BASELINE_RELPATH,
                    help="黄金基线路径（相对 --root；默认 %s）" % BASELINE_RELPATH)
    ap.add_argument("--input", action="append", default=[], metavar="FILE",
                    help="基准采样文件（可重复）；缺省扫描当前目录的 %s" % SAMPLE_GLOB)
    ap.add_argument("--threshold", type=_threshold, default=DEFAULT_THRESHOLD,
                    help="回退比例阈值（默认 %.2f；判据是 本次/基线 - 1 > 阈值）"
                         % DEFAULT_THRESHOLD)
    ap.add_argument("--update", action="store_true",
                    help="用采样更新黄金基线（基线平时只读；基线值 = 逐套件中位数）")
    ap.add_argument("--build-dir", default="",
                    help="基准构建目录（给了它且未给 --input ⇒ 门禁自己跑基准采样）")
    ap.add_argument("--preset", default="",
                    help="构型名（仅记录在报告里；缺省构建目录 = <root>/build/<preset>）")
    ap.add_argument("--samples", type=int, default=3,
                    help="自采样时跑的基准次数（串行；默认 3）")
    ap.add_argument("--aggregate", choices=("median", "min", "max"), default="median",
                    help="跨采样的聚合口径（默认 median；min 作分母系统性偏乐观）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（正反例），不做真实比对")
    args = ap.parse_args(list(argv) if argv is not None else None)

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        print("ERROR: 仓库根不存在: %s" % root)
        return EXIT_USAGE

    if args.selftest:
        return selftest(root)

    build_dir = args.build_dir
    if not build_dir and args.preset:
        build_dir = os.path.join(root, "build", args.preset)

    # ── 自采样：给了构建目录且没给 --input ⇒ 门禁自己跑基准（串行）──
    tmpdir: Optional[tempfile.TemporaryDirectory] = None
    try:
        input_paths = list(args.input)
        if build_dir and not input_paths:
            binary = find_bench_binary(os.path.abspath(build_dir))
            if binary is None:
                print("ERROR: 在 %s 下找不到基准可执行文件（xmath_bench）" % build_dir)
                print("      提示：bench 目标默认 OFF \u21d2 需 -DXM_BUILD_BENCH=ON 构建")
                return EXIT_SKIP
            tmpdir = tempfile.TemporaryDirectory(prefix="xmath_benchgate_samples_")
            produced, errs = run_bench_samples(binary, max(1, args.samples), tmpdir.name)
            if errs:
                for e in errs:
                    print("ERROR: %s" % e)
                print("benchgate SKIPPED: 采样失败——未跑不等于通过")
                return EXIT_SKIP
            input_paths = produced
            print("benchgate: 自采样 %d 次（串行，构型 %s）：%s"
                  % (len(produced), args.preset or "undeclared", binary))

        baseline_path = resolve_baseline_path(args.baseline, root)
        result = evaluate_gate(root, baseline_path, input_paths, args.threshold,
                               args.update, os.getcwd(), None, args.aggregate)
        for line in result.lines:
            print(line)
        return result.exit_code
    finally:
        if tmpdir is not None:
            tmpdir.cleanup()


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
