#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/numcheck.py
模块:   门禁 G7（数值正确性：静态覆盖面 + oracle 交叉校验 + ULP + 收敛阶）
职责:   校验 XMath 的**数值结果**是否正确：段 1 静态覆盖面（公共头数值函数 vs
        族登记表）、段 2 动态对账（现场生成并编译 C++ 探针，跑固定输入与可复现
        随机输入，按双阈值判据 / ULP 判据 / 收敛阶判据裁决）、段 3 报告
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **这道门禁是 XMath 的立身之本**：生态里没有成熟的"数值正确性"门禁（GSL /
   Boost.Math / Cephes 的误差写在文档里，没有跨库交叉校验、没有 ULP 级断言、
   没有收敛阶检验）。03 篇承诺"精度是一等公民"，**没有门禁在测，这个承诺就是空话**。

   **段 1（静态覆盖面）防的是"新增一个族就悄悄逃过审计"**：扫描 include/XMath/
   下所有公共头，找出**带 XmErrBound 出参**的公共函数（这就是"数值函数"的判据
   形状，出处 03 篇 §3），与族登记表 tools/gates/numcheck-families.txt 比对：
   公共头声明了而登记表没有 => 判红；登记表有而公共头还没声明 => 状态 PLANNED，
   只报计数不判错。

   **族登记表只由人手改，本脚本永不重写它**：XK 教训是"基线被工具自己重写 =>
   门禁转绿 => 假绿"。阈值（tol_rel / kref / stab / ulp_n / 声明阶）**按族配置**
   （21 篇 §4.3 禁全局常量），每族的依据写在登记表的备注列（容差没有出处的断言
   等于没有断言，21 篇 §3.1）。

   **段 2（动态对账）的判据逐字实现 21 篇 §4.3 / §4.4 / §4.5**：双阈值判据用
   "参照噪声"这把尺子避免假红；ULP 用 nextafter 语义（不用 2^(e-52)，后者在
   次正规数与负数上都是错的）；收敛阶每族必须同时有正例与反例，否则这道判据
   极易恒绿（21 篇 §4.5 的原话）。

   **oracle 强度必须写在报告里**（21 篇 §4.1：量具必须说自己是什么）：O1 = MPFR
   正确舍入 / Arb 严格包围球；O2 = long double + 解析恒等式；O3 = 外部库（仅差分
   参考，**不得作为唯一判据**）；O4 = 库内恒等式（零依赖兜底）。O1 不可得时退到
   O2/O4，并在报告里明写"本次使用的是弱 oracle"。

   **退出码 2 = SKIPPED，绝不等于通过**：扫描面为空、找不到编译器、或当前没有
   已实现数值函数（只有 L0 契约底座）时，一律返回 2 并写明"未跑不等于通过"。
依赖:   Python 3.8+（仅标准库 argparse/math/os/re/struct/subprocess/sys/tempfile）
导出:   CLI：numcheck.py --root <目录> [--families <登记表>] [--selftest]
不变量: 1) 族登记表只由人手改，本脚本**永不写它**；
        2) 退出码 2 = SKIPPED（未跑不等于通过）；1 = 有判红；0 = 全绿；
        3) 报告必须写明本次使用的 oracle 强度级别；
        4) 阈值按族配置，无全局常量；
        5) 探针源码与产物全部落系统临时目录，跑完清理，**绝不写仓库内**。
线程:   单线程（离线工具）
变更:
   2026-10-20  rev1  初版（G7 落地）：覆盖面 + 双阈值 + ULP + 收敛阶 + 判据自测。
==============================================================================*/
"""

import argparse
import math
import os
import re
import struct
import subprocess
import sys
import tempfile
from typing import Dict, List, NamedTuple, Optional, Sequence, Tuple

GATE_NAME = "numcheck"
REGISTRY_RELPATH = "tools/gates/numcheck-families.txt"
REGISTRY_FORMAT_VERSION = 1
FAMILY_FIELDS = 13

STATUS_PLANNED = "PLANNED"
STATUS_IMPLEMENTED = "IMPLEMENTED"
STATUS_SKELETON = "SKELETON"
FAMILY_STATUS = (STATUS_PLANNED, STATUS_IMPLEMENTED, STATUS_SKELETON)

# 探针采样规模（固定输入 + 可复现随机输入）。固定输入保证每次跑的样本集完全一致。
PROBE_SAMPLES_FIXED = 12
PROBE_SAMPLES_RANDOM = 12
PROBE_SEED = 0x9E3779B97F4A7C15

LEVEL_O1 = "O1"
LEVEL_O2 = "O2"
LEVEL_O3 = "O3"
LEVEL_O4 = "O4"


# ── 浮点位级原语 ─────────────────────────────────────────────────────────────

_DBL_MAX = 1.7976931348623157e308
_DBL_MIN_SUB = 5e-324


def nextafter_up(x: float) -> float:
    """nextafter(x, +inf)：朝 +inf 方向的下一个可表示双精度数。

    21 篇 §4.4 要求 ULP 用 nextafter 语义而**不是** 2^(e-52)：后者在次正规数
    区间与负数上都是错的。本实现不依赖 math.nextafter（Python 3.8 没有它），
    直接走 IEEE-754 位型。
    """
    if math.isnan(x):
        return x
    if x == math.inf:
        return math.inf
    if x == -math.inf:
        return -_DBL_MAX
    if x == 0.0:
        # -0.0 朝 +inf 的下一个是 +0.0；+0.0 的下一个是最小次正规数。
        return 0.0 if math.copysign(1.0, x) < 0.0 else _DBL_MIN_SUB
    bits = struct.unpack("<Q", struct.pack("<d", x))[0]
    bits = bits + 1 if x > 0.0 else bits - 1
    return struct.unpack("<d", struct.pack("<Q", bits))[0]


def ulp_size(x: float) -> float:
    """ulp(x) = nextafter(x, +inf) - x（对有限 x）。"""
    if not math.isfinite(x):
        return math.inf
    return nextafter_up(x) - x


# ── 判据基元（21 篇 §4.3 / §4.4 / §4.5）─────────────────────────────────────

class Judgement(NamedTuple):
    """一次判定的结论。rel 复用为"残差量纲"（相对残差 / ULP 数 / 实测阶）。"""

    verdict: str      # "GREEN" / "RED"
    value: float      # 相对残差 / ULP 偏差 / 实测收敛阶
    reason: str       # 判据分支说明（报告里逐条可见）


def dual_threshold_verdict(computed: float, oracle: float,
                            tol_rel: float, kref: float, stab: float) -> Judgement:
    """21 篇 §4.3 的双阈值判据（逐字实现）。

        rel <= tol_rel      -> 绿
        rel >  kref * stab  -> 红（残差显著大于参照噪声 => 真缺陷）
        否则                 -> 绿（落在参照噪声量级内 => 不可区分）
        另有：computed 或 oracle 非有限 -> 红
    """
    if not math.isfinite(computed) or not math.isfinite(oracle):
        return Judgement("RED", math.inf, "computed 或 oracle 非有限：一律判红")
    if oracle == 0.0:
        # 相对误差在零附近失去意义（21 篇 §3.1）：改用绝对判据。
        if computed == 0.0:
            return Judgement("GREEN", 0.0, "oracle 与 computed 同为精确 0（绝对判据）")
        return Judgement("RED", math.inf,
                         "oracle 为精确 0 而 computed 非零（绝对判据：只有精确 0 才算通过）")
    rel = abs(computed - oracle) / abs(oracle)
    if rel <= tol_rel:
        return Judgement("GREEN", rel, "rel <= tol_rel（落在族容差内）")
    if rel > kref * stab:
        return Judgement("RED", rel,
                         "rel > kref*stab（残差显著大于参照噪声 => 真缺陷）")
    return Judgement("GREEN", rel,
                     "tol_rel < rel <= kref*stab（落在参照噪声量级内 => 不可区分）")


def ulp_verdict(computed: float, oracle: float, n_ulp: float) -> Judgement:
    """21 篇 §4.4 的 ULP 判据：|computed - oracle| <= N * ulp(oracle)。"""
    if not math.isfinite(computed) or not math.isfinite(oracle):
        return Judgement("RED", math.inf, "非有限值：ULP 判据不适用")
    if oracle == 0.0:
        if computed == 0.0:
            return Judgement("GREEN", 0.0, "精确 0（ULP 判据在 0 处退化为绝对判据）")
        return Judgement("RED", math.inf, "oracle 为精确 0 而 computed 非零")
    unit = ulp_size(oracle)
    dev = abs(computed - oracle)
    ulps = dev / unit if unit > 0.0 else math.inf
    if ulps <= n_ulp:
        return Judgement("GREEN", ulps, "%.3f ULP <= 档位 %.1f" % (ulps, n_ulp))
    return Judgement("RED", ulps, "%.3f ULP > 档位 %.1f" % (ulps, n_ulp))


def convergence_order(levels: Sequence[Tuple[float, float]]) -> Tuple[Optional[float], str]:
    """21 篇 §4.5 的实测收敛阶。

    levels = [(h_0, e_0), (h_1, e_1), ...]（h 递减、e 递减）。公式逐字实现：
        p ~= log(|e_{n+1}| / |e_n|) / log(h_{n+1} / h_n)
    各对算出的 p 取**最小值**（保守的一侧：宁可报低阶，不许把退化读成达标）。
    """
    ps: List[float] = []
    notes: List[str] = []
    for i in range(len(levels) - 1):
        h0, e0 = levels[i]
        h1, e1 = levels[i + 1]
        if h0 <= 0.0 or h1 <= 0.0:
            notes.append("步长非正，跳过一对")
            continue
        if h1 == h0:
            notes.append("步长未变，该对阶数不可判定")
            continue
        if e0 == 0.0 and e1 == 0.0:
            ps.append(math.inf)
            continue
        if e0 == 0.0 or e1 == 0.0:
            notes.append("误差触零（受机器精度限制），该对阶数不可判定")
            continue
        ps.append(math.log(abs(e1) / abs(e0)) / math.log(h1 / h0))
    if not ps:
        detail = "；".join(notes) if notes else "样本不足（至少需要 3 个加密层级）"
        return None, detail
    return min(ps), "由 %d 对层级估计，取最小值（保守一侧）" % len(ps)


def convergence_verdict(levels: Sequence[Tuple[float, float]],
                         declared_order: Optional[float],
                         order_eps: Optional[float]) -> Judgement:
    """收敛阶判据：p >= 声明阶 - eps。"""
    p, note = convergence_order(levels)
    if p is None:
        return Judgement("RED", math.inf, "收敛阶不可判定：%s" % note)
    if declared_order is None:
        return Judgement("GREEN", p, "本族未声明收敛阶（不判）")
    eps = order_eps if order_eps is not None else 0.0
    if p >= declared_order - eps:
        return Judgement("GREEN", p,
                         "实测阶 %.3f >= 声明阶 %.3f - eps %.3f（%s）"
                         % (p, declared_order, eps, note))
    return Judgement("RED", p,
                     "实测阶 %.3f < 声明阶 %.3f - eps %.3f：阶数退化（%s）"
                     % (p, declared_order, eps, note))


# ── 段 1：静态覆盖面 ─────────────────────────────────────────────────────────

class FuncDecl(NamedTuple):
    """公共头里一个公共函数声明。"""

    name: str
    header: str      # 仓内相对路径
    line: int
    args: str
    has_cert: bool
    has_errbound: bool    # 是否带 XmErrBound 出参（= "数值函数"的判据形状）


class Family(NamedTuple):
    """族登记表的一行。"""

    name: str
    status: str
    patterns: Tuple[str, ...]
    oracle: str
    calls: Tuple[str, ...]
    tol_rel: Optional[float]
    kref: Optional[float]
    stab: Optional[float]
    ulp_n: Optional[float]
    order: Optional[float]
    order_eps: Optional[float]
    levels: Tuple[float, ...]
    note: str
    lineno: int


def strip_comments(text: str) -> str:
    """把注释与字符串字面量挖空成等长空格（保留换行）。

    行号与原文一一对应，诊断能指到真实行；挖空后判据只看得见真代码
    （注释里的 "XmErrBound*" 不是参数）。
    """
    out: List[str] = []
    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
        nxt = text[i + 1] if i + 1 < n else ""
        if ch == "/" and nxt == "/":
            j = text.find("\n", i)
            j = n if j < 0 else j
            out.append(" " * (j - i))
            i = j
            continue
        if ch == "/" and nxt == "*":
            j = text.find("*/", i + 2)
            j = n if j < 0 else j + 2
            seg = text[i:j]
            out.append("".join("\n" if c == "\n" else " " for c in seg))
            i = j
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
            seg = text[i:j]
            out.append("".join("\n" if c == "\n" else " " for c in seg))
            i = j
            continue
        out.append(ch)
        i += 1
    return "".join(out)


RE_DECL = re.compile(r"\b(Xm[A-Za-z0-9_]*)\s*\(([^;{}]*?)\)\s*([;{])", re.S)
RE_ERRBOUND_PTR = re.compile(r"\bXmErrBound\s*\*")
RE_CERT_PTR = re.compile(r"\bXmCert\s*\*")
RE_CALL_HEAD = re.compile(r"^\s*([A-Za-z_]\w*)\s*\(")
RE_TYPE_BODY = re.compile(r"\b(?:struct|class|union)\b[^{;()]*\{")


def _type_body_ranges(code: str) -> List[Tuple[int, int]]:
    """标出 struct/class/union 的体范围。

    为什么不用"花括号深度"来判"是不是类内声明"：`extern "C" {` 也是一层花括号，
    按深度判会把**整个公共 ABI 面**当成类体跳过（头文件里的声明就一个都扫不到，
    而这种失效是静默的：扫出 0 个函数 = "没有数值函数" = 看起来很正常的跳过）。
    故只把真正的类型体标成"类内"。
    """
    ranges: List[Tuple[int, int]] = []
    n = len(code)
    for m in RE_TYPE_BODY.finditer(code):
        start = m.end() - 1              # '{' 的位置
        depth = 0
        i = start
        while i < n:
            if code[i] == "{":
                depth += 1
            elif code[i] == "}":
                depth -= 1
                if depth == 0:
                    break
            i += 1
        ranges.append((start, i))
    return ranges


def _decls_in(code: str, rel: str) -> List[FuncDecl]:
    """从已挖空注释的源码里取公共函数声明（排除类/结构体内的成员声明）。"""
    out: List[FuncDecl] = []
    bodies = _type_body_ranges(code)
    for m in RE_DECL.finditer(code):
        pos = m.start()
        if any(lo <= pos <= hi for lo, hi in bodies):
            continue                      # 类/结构体内的成员声明不是公共 ABI 面
        if m.group(3) == "{":
            continue                      # 定义，不是声明
        args = m.group(2)
        line = code.count("\n", 0, pos) + 1
        out.append(FuncDecl(m.group(1), rel, line, " ".join(args.split()),
                            bool(RE_CERT_PTR.search(args)),
                            bool(RE_ERRBOUND_PTR.search(args))))
    return out


def scan_public_functions(include_dir: str, root: str) -> List[FuncDecl]:
    """扫 include/XMath 下所有公共头，取全部公共函数声明。"""
    out: List[FuncDecl] = []
    if not os.path.isdir(include_dir):
        return out
    for dirpath, dirs, files in os.walk(include_dir):
        dirs.sort()
        for name in sorted(files):
            if not name.endswith((".h", ".hpp", ".hh")):
                continue
            full = os.path.join(dirpath, name)
            rel = os.path.relpath(full, root).replace("\\", "/")
            try:
                with open(full, "r", encoding="utf-8", errors="replace") as f:
                    text = f.read()
            except OSError:
                continue
            out += _decls_in(strip_comments(text), rel)
    return out


def scan_numeric_functions(include_dir: str, root: str) -> List[FuncDecl]:
    """扫 include/XMath 下所有公共头，取带 XmErrBound 出参的公共函数。

    "数值函数"的判据形状就是**带误差界出参**（出处 03 篇 §3 / §8 范式 1）：
    没有误差界出参的入口要么是精确算术（误差恒为 0，带界是伪信息），要么是
    资源/能力类接口，不进数值对账。
    """
    return [d for d in scan_public_functions(include_dir, root) if d.has_errbound]


def _to_float(text: str) -> Optional[float]:
    """把阈值字段解析成数值；TBD / 空 / 非法一律返回 None（= 未配置）。"""
    t = text.strip()
    if t in ("", "-", "TBD", "tbd", "none", "None"):
        return None
    try:
        return float(t)
    except ValueError:
        return None


def load_registry(path: str) -> Tuple[List[Family], List[str], Optional[int]]:
    """读族登记表。返回 (族列表, 格式错误, 版本号)。

    登记表**只读**：本函数不写回任何内容（族登记表由人手改，见盒式头不变量）。
    """
    families: List[Family] = []
    errors: List[str] = []
    version: Optional[int] = None
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            raw = f.read()
    except OSError as exc:
        return [], ["族登记表读不到：%s（%s）" % (path, exc)], None

    m = re.search(r"^\s*#\s*version\s*:\s*(\d+)", raw, re.M)
    if m:
        version = int(m.group(1))

    for lineno, raw_line in enumerate(raw.split("\n"), 1):
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = [p.strip() for p in line.split("|")]
        if len(parts) != FAMILY_FIELDS:
            errors.append("族登记表第 %d 行字段数 %d != %d（竖线分隔，顺序固定）"
                          % (lineno, len(parts), FAMILY_FIELDS))
            continue
        name, status, patterns, oracle, calls = parts[0], parts[1], parts[2], parts[3], parts[4]
        tol_rel = _to_float(parts[5])
        kref = _to_float(parts[6])
        stab = _to_float(parts[7])
        ulp_n = _to_float(parts[8])
        order = _to_float(parts[9])
        order_eps = _to_float(parts[10])
        levels: List[float] = []
        for item in parts[11].split(","):
            item = item.strip()
            if item in ("", "-", "TBD"):
                continue
            val = _to_float(item)
            if val is None:
                errors.append("族登记表第 %d 行的加密序列项 `%s` 不是数值" % (lineno, item))
            else:
                levels.append(val)
        note = parts[12]

        if not name:
            errors.append("族登记表第 %d 行族名为空" % lineno)
        if status not in FAMILY_STATUS:
            errors.append("族登记表第 %d 行族 `%s` 的状态 `%s` 非法（合法值 %s）"
                          % (lineno, name, status, "/".join(FAMILY_STATUS)))
        pats = tuple(p.strip() for p in patterns.split(",") if p.strip())
        if not pats:
            errors.append("族登记表第 %d 行族 `%s` 没有匹配模式" % (lineno, name))
        call_list = tuple(c.strip() for c in calls.split(";") if c.strip() and c.strip() != "-")
        if status == STATUS_IMPLEMENTED:
            for label, val in (("tol_rel", tol_rel), ("kref", kref),
                               ("stab", stab), ("ulp_n", ulp_n)):
                if val is None:
                    errors.append("族 `%s` 状态为 IMPLEMENTED 但阈值 %s 未配置（TBD）"
                                  % (name, label))
            if oracle not in ORACLE_RECIPES:
                errors.append("族 `%s` 的 oracle `%s` 不是已登记的配方" % (name, oracle))
            if not call_list:
                errors.append("族 `%s` 状态为 IMPLEMENTED 但没有调用模板（call）" % name)
            if order is not None and (order_eps is None or len(levels) < 3):
                errors.append("族 `%s` 声明了收敛阶 %g，但 order_eps/加密序列不完整"
                              "（收敛阶检验至少要 3 个层级）" % (name, order))
        if status == STATUS_IMPLEMENTED and not note:
            errors.append("族 `%s` 的备注为空：阈值必须写明出处（容差没有出处 = 没有断言）"
                          % name)
        families.append(Family(name, status, pats, oracle, call_list, tol_rel, kref,
                                stab, ulp_n, order, order_eps, tuple(levels), note, lineno))

    names = [f.name for f in families]
    for name in sorted(set(names)):
        if names.count(name) > 1:
            errors.append("族名重复：`%s`（族名必须唯一）" % name)
    return families, errors, version


def scan_src_definitions(src_dir: str) -> Dict[str, str]:
    """扫 src/ 下的函数定义，返回 {函数名: 相对路径}。

    用途：**核验族状态是否陈旧**。族登记表的 SKELETON 意思是"公共头已声明、
    实现还没落地"；若 src/ 下已经出现该函数的定义，说明状态该更新了——报告警，
    不判红（状态陈旧由人裁定，门禁不替人改登记表）。
    """
    out: Dict[str, str] = {}
    if not os.path.isdir(src_dir):
        return out
    re_def = re.compile(r"^[ \t]*(?:XM_API\s+)?XmStatus\s+([A-Za-z_]\w*)\s*\(", re.M)
    for dirpath, dirs, files in os.walk(src_dir):
        dirs.sort()
        for name in sorted(files):
            if not name.endswith((".cpp", ".cxx", ".cc")):
                continue
            full = os.path.join(dirpath, name)
            try:
                with open(full, "r", encoding="utf-8", errors="replace") as f:
                    text = f.read()
            except OSError:
                continue
            for m in re_def.finditer(text):
                out.setdefault(m.group(1), os.path.relpath(full, src_dir).replace("\\", "/"))
    return out


def _match_pattern(pattern: str, name: str) -> bool:
    """匹配模式：精确名，或前缀通配（结尾一个 `*`）。"""
    if pattern.endswith("*"):
        return name.startswith(pattern[:-1])
    return name == pattern


def check_coverage(funcs: Sequence[FuncDecl], families: Sequence[Family],
                   src_defs: Optional[Dict[str, str]] = None
                   ) -> Tuple[List[str], List[str], Dict[str, List[str]]]:
    """段 1 的比对。返回 (错误, 警告, 函数 -> 族名列表)。"""
    errors: List[str] = []
    warns: List[str] = []
    owner: Dict[str, List[str]] = {}

    for fn in funcs:
        matched = [f for f in families
                   if any(_match_pattern(p, fn.name) for p in f.patterns)]
        owner[fn.name] = [f.name for f in matched]
        if not matched:
            errors.append("公共函数 %s（%s:%d）带 XmErrBound 出参（数值函数）但族登记表里"
                          "没有对应族：新增一个族却没纳入审计"
                          % (fn.name, fn.header, fn.line))
            continue
        if len(matched) > 1:
            errors.append("数值函数 %s 同时落在多个族：%s（归属必须唯一）"
                          % (fn.name, "、".join(f.name for f in matched)))
            continue
        fam = matched[0]
        if fam.status == STATUS_PLANNED:
            errors.append("族 `%s` 状态为 PLANNED，但公共头已声明其函数 %s：族状态未更新"
                          % (fam.name, fn.name))

    for fam in families:
        declared = [fn for fn in funcs
                    if any(_match_pattern(p, fn.name) for p in fam.patterns)]
        if not declared:
            if fam.status == STATUS_IMPLEMENTED:
                warns.append("族 `%s` 标为 IMPLEMENTED，但公共头尚无对应声明（状态可能未更新）"
                             % fam.name)
            continue
        if fam.status == STATUS_IMPLEMENTED:
            called = set()
            for tpl in fam.calls:
                m = RE_CALL_HEAD.match(tpl)
                if not m:
                    errors.append("族 `%s` 的调用模板 `%s` 解析不出函数名" % (fam.name, tpl))
                    continue
                called.add(m.group(1))
            declared_names = set(fn.name for fn in declared)
            for fn_name in sorted(declared_names - called):
                errors.append("族 `%s` 匹配到公共函数 %s 但没有对应的调用模板："
                              "该函数逃过了动态对账" % (fam.name, fn_name))
            for fn_name in sorted(called - declared_names):
                errors.append("族 `%s` 的调用模板指向 %s，但它既未声明也不在本族匹配范围内"
                              % (fam.name, fn_name))
        if fam.status == STATUS_SKELETON and src_defs:
            for fn in declared:
                if fn.name in src_defs:
                    warns.append("族 `%s` 状态为 SKELETON，但 src/%s 已有 %s 的定义："
                                 "状态可能陈旧（登记表只由人手改，门禁不替人改）"
                                 % (fam.name, src_defs[fn.name], fn.name))
    return errors, warns, owner


# ── oracle 配方（21 篇 §4.1 的分级）──────────────────────────────────────────

_MPFR_HEAD = (
    "mpfr_t nm_o;\n"
    "mpfr_init2(nm_o, 256);\n"
    "mpfr_set_d(nm_o, (double)(x), MPFR_RNDN);\n"
)
_MPFR_TAIL = (
    "long double oracle_val = (long double)mpfr_get_d(nm_o, MPFR_RNDN);\n"
    "mpfr_clear(nm_o);"
)

ORACLE_RECIPES: Dict[str, Dict] = {
    "none": {
        "desc": "无 oracle（本族尚未配对账判据）",
        "impl": {},
        "x": None,
        "y": None,
    },
    "ld_exp": {
        "desc": "exp：O1 = MPFR 正确舍入；O2 = long double expl",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_exp(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = expl((long double)x);",
        },
        "x": (-4.0, 4.0),
        "y": None,
    },
    "ld_log": {
        "desc": "log：O1 = MPFR 正确舍入；O2 = long double logl",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_log(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = logl((long double)x);",
        },
        "x": (0.05, 4.0),
        "y": None,
    },
    "ld_sin": {
        "desc": "sin：O1 = MPFR 正确舍入；O2 = long double sinl",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_sin(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = sinl((long double)x);",
        },
        "x": (-6.283185307179586, 6.283185307179586),
        "y": None,
    },
    "ld_cos": {
        "desc": "cos：O1 = MPFR 正确舍入；O2 = long double cosl",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_cos(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = cosl((long double)x);",
        },
        "x": (-6.283185307179586, 6.283185307179586),
        "y": None,
    },
    "ld_tan": {
        "desc": "tan：O1 = MPFR 正确舍入；O2 = long double tanl",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_tan(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = tanl((long double)x);",
        },
        "x": (-1.5, 1.5),
        "y": None,
    },
    "ld_sqrt": {
        "desc": "sqrt：O1 = MPFR 正确舍入；O2 = long double sqrtl",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_sqrt(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = sqrtl((long double)x);",
        },
        "x": (0.0, 4.0),
        "y": None,
    },
    "ld_tgamma": {
        "desc": "Gamma：O1 = MPFR 正确舍入；O2 = long double tgamma（估计值，非认证）",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_gamma(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = tgamma((long double)x);",
        },
        "x": (0.05, 6.0),
        "y": None,
    },
    "ld_pow": {
        "desc": "pow：O1 = MPFR 正确舍入；O2 = long double powl",
        "impl": {
            LEVEL_O1: ("mpfr_t nm_o;\n"
                       "mpfr_t nm_b;\n"
                       "mpfr_init2(nm_o, 256);\n"
                       "mpfr_init2(nm_b, 256);\n"
                       "mpfr_set_d(nm_o, (double)(x), MPFR_RNDN);\n"
                       "mpfr_set_d(nm_b, (double)(y), MPFR_RNDN);\n"
                       "mpfr_pow(nm_o, nm_o, nm_b, MPFR_RNDN);\n"
                       "long double oracle_val = (long double)mpfr_get_d(nm_o, MPFR_RNDN);\n"
                       "mpfr_clear(nm_b);\n"
                       "mpfr_clear(nm_o);"),
            LEVEL_O2: "long double oracle_val = powl((long double)x, (long double)y);",
        },
        "x": (0.05, 4.0),
        "y": (0.5, 3.0),
    },
    "ld_atan2": {
        "desc": "atan2：O1 = MPFR 正确舍入；O2 = long double atan2l",
        "impl": {
            LEVEL_O1: ("mpfr_t nm_o;\n"
                       "mpfr_t nm_b;\n"
                       "mpfr_init2(nm_o, 256);\n"
                       "mpfr_init2(nm_b, 256);\n"
                       "mpfr_set_d(nm_o, (double)(x), MPFR_RNDN);\n"
                       "mpfr_set_d(nm_b, (double)(y), MPFR_RNDN);\n"
                       "mpfr_atan2(nm_o, nm_b, nm_o, MPFR_RNDN);\n"
                       "long double oracle_val = (long double)mpfr_get_d(nm_o, MPFR_RNDN);\n"
                       "mpfr_clear(nm_b);\n"
                       "mpfr_clear(nm_o);"),
            LEVEL_O2: "long double oracle_val = atan2l((long double)y, (long double)x);",
        },
        "x": (-4.0, 4.0),
        "y": (-4.0, 4.0),
    },
    "identity_sin_odd": {
        "desc": "O4 自洽：奇对称 f(-x) = -f(x)（零依赖兜底，非绝对正确性）",
        "impl": {
            LEVEL_O4: ("double nm_vneg = 0.0;\n"
                       "XmErrBound nm_ebneg;\n"
                       "nm_ebneg.abs = 0.0;\n"
                       "nm_ebneg.rel = 0.0;\n"
                       "XmStatus nm_stneg = %(call_neg)s;\n"
                       "long double oracle_val = (nm_stneg == XM_OK)\n"
                       "    ? (-(long double)nm_vneg) : ((long double)v);"),
        },
        "x": (-6.283185307179586, 6.283185307179586),
        "y": None,
    },
    "identity_cos_even": {
        "desc": "O4 自洽：偶对称 f(-x) = f(x)（零依赖兜底，非绝对正确性）",
        "impl": {
            LEVEL_O4: ("double nm_vneg = 0.0;\n"
                       "XmErrBound nm_ebneg;\n"
                       "nm_ebneg.abs = 0.0;\n"
                       "nm_ebneg.rel = 0.0;\n"
                       "XmStatus nm_stneg = %(call_neg)s;\n"
                       "long double oracle_val = (nm_stneg == XM_OK)\n"
                       "    ? ((long double)nm_vneg) : ((long double)v);"),
        },
        "x": (-6.283185307179586, 6.283185307179586),
        "y": None,
    },
}


def pick_oracle(oracle_id: str, mpfr_ok: bool) -> Tuple[Optional[str], Optional[str]]:
    """按可用性挑最强的 oracle 实现。返回 (级别, C++ 代码块)；不可用返回 (None, None)。"""
    recipe = ORACLE_RECIPES.get(oracle_id)
    if not recipe:
        return None, None
    impl = recipe["impl"]
    if mpfr_ok and LEVEL_O1 in impl:
        return LEVEL_O1, impl[LEVEL_O1]
    if LEVEL_O2 in impl:
        return LEVEL_O2, impl[LEVEL_O2]
    if LEVEL_O4 in impl:
        return LEVEL_O4, impl[LEVEL_O4]
    return None, None


# ── 探针生成（现场生成在系统临时目录，绝不写仓库内）──────────────────────────

RE_IDENT = re.compile(r"\b(x|y|v|eb|h)\b")

PROBE_PRELUDE = r"""
/* 由 tools/gates/numcheck.py 生成：一次性探针（系统临时目录内，勿手改、勿入库） */
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdio>

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#ifdef NUMCHECK_WITH_MPFR
#include <mpfr.h>
#endif

static double nm_lcg(unsigned long long* s)
{
    *s = (*s) * 6364136223846793005ULL + 1442695040888963407ULL;
    unsigned long long v = (*s >> 11) | 1ULL;
    return (double)v / 9007199254740992.0;
}

static void nm_emit(const char* fam, const char* fname, int idx, double computed, double oracle)
{
    std::printf("S\t%s\t%s\t%d\t%a\t%a\n", fam, fname, idx, computed, oracle);
}

static void nm_emit_err(const char* fam, const char* fname, int idx, int status)
{
    std::printf("E\t%s\t%s\t%d\t%d\n", fam, fname, idx, status);
}

static void nm_emit_conv(const char* fam, const char* fname, int lvl, double h, double err)
{
    std::printf("C\t%s\t%s\t%d\t%a\t%a\n", fam, fname, lvl, h, err);
}
"""


def _rewrite_call(tpl: str, mapping: Dict[str, str]) -> str:
    """把调用模板里的标识符（x/y/v/eb/h）按映射改写。"""
    return RE_IDENT.sub(lambda m: mapping.get(m.group(1), m.group(1)), tpl)


def _fixed_values(rng: Optional[Tuple[float, float]], n: int) -> List[float]:
    """在区间内取 n 个固定输入（不含端点，避免定义域边界）。"""
    if not rng:
        return []
    lo, hi = rng
    return [lo + (hi - lo) * float(i + 1) / float(n + 1) for i in range(n)]


def _fmt(v: float) -> str:
    """C++ 双精度字面量。"""
    return repr(float(v))


class ProbeEntry(NamedTuple):
    """探针里的一个被测入口。"""

    family: str
    func: str
    call: str
    oracle_block: str
    x_range: Optional[Tuple[float, float]]
    y_range: Optional[Tuple[float, float]]
    levels: Tuple[float, ...]


def _probe_function(idx: int, entry: ProbeEntry) -> str:
    """生成一个被测入口的探针函数。"""
    ns = PROBE_SAMPLES_FIXED
    nr = PROBE_SAMPLES_RANDOM
    xs = _fixed_values(entry.x_range, ns)
    ys = _fixed_values(entry.y_range, ns)
    lines: List[str] = []
    lines.append("static void nm_probe_%d(const char* fam, const char* fname)" % idx)
    lines.append("{")
    lines.append("    const int nm_ns = %d;" % ns)
    lines.append("    const int nm_nr = %d;" % nr)
    lines.append("    const double nm_xs[%d] = {%s};" % (ns, ", ".join(_fmt(v) for v in xs)))
    if ys:
        lines.append("    const double nm_ys[%d] = {%s};" % (ns, ", ".join(_fmt(v) for v in ys)))
    lines.append("    unsigned long long nm_seed = 0x%016XULL;" % PROBE_SEED)
    lines.append("    for (int nm_i = 0; nm_i < nm_ns + nm_nr; ++nm_i) {")
    lines.append("        double x = 0.0;")
    lines.append("        if (nm_i < nm_ns) {")
    lines.append("            x = nm_xs[nm_i];")
    lines.append("        } else {")
    xlo, xhi = entry.x_range if entry.x_range else (0.0, 1.0)
    lines.append("            x = %s + (%s - %s) * nm_lcg(&nm_seed);"
                 % (_fmt(xlo), _fmt(xhi), _fmt(xlo)))
    lines.append("        }")
    if ys:
        lines.append("        double y = 0.0;")
        lines.append("        if (nm_i < nm_ns) {")
        lines.append("            y = nm_ys[nm_i];")
        lines.append("        } else {")
        ylo, yhi = entry.y_range if entry.y_range else (0.0, 1.0)
        lines.append("            y = %s + (%s - %s) * nm_lcg(&nm_seed);"
                     % (_fmt(ylo), _fmt(yhi), _fmt(ylo)))
        lines.append("        }")
    lines.append("        double v = 0.0;")
    lines.append("        XmErrBound eb;")
    lines.append("        eb.abs = 0.0;")
    lines.append("        eb.rel = 0.0;")
    lines.append("        XmStatus nm_st = %s;" % entry.call)
    lines.append("        if (nm_st != XM_OK) {")
    lines.append("            nm_emit_err(fam, fname, nm_i, (int)nm_st);")
    lines.append("            continue;")
    lines.append("        }")
    lines.append("        " + entry.oracle_block.replace("\n", "\n        "))
    lines.append("        nm_emit(fam, fname, nm_i, v, (double)oracle_val);")
    lines.append("    }")
    if entry.levels:
        lines.append("    {")
        lines.append("        const double nm_hs[%d] = {%s};"
                     % (len(entry.levels), ", ".join(_fmt(h) for h in entry.levels)))
        lines.append("        for (int nm_k = 0; nm_k < %d; ++nm_k) {" % len(entry.levels))
        lines.append("            double h = nm_hs[nm_k];")
        lines.append("            double x = nm_xs[0];")
        if ys:
            lines.append("            double y = nm_ys[0];")
        lines.append("            double v = 0.0;")
        lines.append("            XmErrBound eb;")
        lines.append("            eb.abs = 0.0;")
        lines.append("            eb.rel = 0.0;")
        lines.append("            XmStatus nm_st = %s;" % entry.call)
        lines.append("            if (nm_st != XM_OK) { continue; }")
        lines.append("            " + entry.oracle_block.replace("\n", "\n            "))
        lines.append("            nm_emit_conv(fam, fname, nm_k, h,"
                     " std::fabs((double)oracle_val - v));")
        lines.append("        }")
        lines.append("    }")
    lines.append("}")
    return "\n".join(lines)


def build_probe_source(entries: Sequence[ProbeEntry], use_mpfr: bool,
                       extra_code: str = "") -> str:
    """生成完整探针源码。"""
    parts: List[str] = [PROBE_PRELUDE]
    if use_mpfr:
        parts.append("#define NUMCHECK_WITH_MPFR 1")
    if extra_code:
        parts.append(extra_code)
    for i, entry in enumerate(entries):
        parts.append(_probe_function(i, entry))
    main: List[str] = []
    main.append("int main(void)")
    main.append("{")
    main.append('    std::printf("H\\tLDBL_MANT_DIG\\t%d\\n", (int)LDBL_MANT_DIG);')
    for i, entry in enumerate(entries):
        main.append('    nm_probe_%d("%s", "%s");' % (i, entry.family, entry.func))
    main.append("    return 0;")
    main.append("}")
    parts.append("\n".join(main))
    return "\n".join(parts)


# ── 环境探测 ─────────────────────────────────────────────────────────────────

def _run(cmd: Sequence[str], timeout: int = 60) -> Tuple[Optional[int], str]:
    """跑一条命令，返回 (退出码, 输出文本)；跑不了返回 (None, "")。"""
    try:
        proc = subprocess.run(list(cmd), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              timeout=timeout)
    except (OSError, subprocess.SubprocessError):
        return None, ""
    return proc.returncode, proc.stdout.decode("utf-8", "replace")


def detect_compiler() -> Optional[Dict[str, object]]:
    """找可用的 C++ 编译器。旗串与 cmake/XMathOptions.cmake 同口径。"""
    candidates = ["c++", "g++", "clang++"]
    if os.name == "nt":
        candidates.append("cl")
    for name in candidates:
        rc, out = _run([name, "--version"], timeout=20)
        if rc is None and name != "cl":
            continue
        if rc is None:
            continue
        first = out.split("\n")[0].strip() if out else name
        is_msvc = os.path.basename(name).lower().startswith("cl")
        if is_msvc:
            flags = ["/std:c++20", "/EHs-c-", "/GR-", "/fp:strict",
                     "/permissive-", "/Zc:__cplusplus", "/utf-8"]
        else:
            flags = ["-std=c++20", "-fno-exceptions", "-fno-rtti", "-ffp-contract=off",
                     "-fno-fast-math"]
            machine = (os.uname().machine if hasattr(os, "uname") else "").lower()
            if machine in ("x86_64", "amd64", "i386", "i686"):
                flags += ["-msse2", "-mfpmath=sse"]
        return {"name": name, "version": first, "msvc": is_msvc, "flags": flags}
    return None


def _find_file(names: Sequence[str], dirs: Sequence[str]) -> Optional[str]:
    for d in dirs:
        for n in names:
            p = os.path.join(d, n)
            if os.path.isfile(p):
                return p
    return None


def detect_mpfr(root: str) -> Dict[str, object]:
    """探测 MPFR（O1 oracle）：pkg-config -> 头文件+库文件 -> 构建缓存。"""
    info: Dict[str, object] = {"available": False, "detail": "未探测到", "cflags": [], "libs": []}
    rc, out = _run(["pkg-config", "--cflags", "--libs", "mpfr"], timeout=20)
    if rc == 0 and out.strip():
        info["available"] = True
        info["detail"] = "pkg-config 命中 mpfr"
        info["cflags"] = [t for t in out.split() if t.startswith("-I")]
        info["libs"] = [t for t in out.split() if t.startswith("-l")]
        return info
    hdr = _find_file(["mpfr.h"], ["/usr/include", "/usr/local/include", "/opt/homebrew/include"])
    lib = _find_file(["libmpfr.so", "libmpfr.so.6", "libmpfr.dylib", "libmpfr.a", "mpfr.lib"],
                     ["/usr/lib", "/usr/local/lib", "/usr/lib/x86_64-linux-gnu",
                      "/opt/homebrew/lib"])
    if hdr and lib:
        info["available"] = True
        info["detail"] = "文件系统命中 mpfr.h + %s" % os.path.basename(lib)
        info["cflags"] = ["-I", os.path.dirname(hdr)]
        info["libs"] = ["-lmpfr", "-lgmp"]
        return info
    for cfg in scan_build_configs(root):
        if cfg.get("XM_WITH_MPFR") == "ON":
            info["detail"] = ("构建缓存里 XM_WITH_MPFR=ON，但本机找不到 mpfr 头/库"
                              "（按保守一侧处理：当作不可用）")
            return info
    info["detail"] = "未发现 MPFR（pkg-config / 文件系统 / 构建缓存均无）"
    return info


def detect_o3_sources() -> List[str]:
    """探测 O3 级外部参照源（GSL / Boost.Math / SciPy）。

    O3 **仅作差分参考，不得作为唯一判据**（21 篇 §4.1），故这里只报可用性。
    """
    found: List[str] = []
    rc, _out = _run(["pkg-config", "--exists", "gsl"], timeout=20)
    if rc == 0:
        found.append("GSL(pkg-config)")
    hdr = _find_file(["gsl/gsl_sf_gamma.h"], ["/usr/include", "/usr/local/include"])
    if hdr:
        found.append("GSL(头文件)")
    boost = _find_file(["boost/math/special_functions/gamma.hpp"],
                       ["/usr/include", "/usr/local/include"])
    if boost:
        found.append("Boost.Math(头文件)")
    rc, _out = _run([sys.executable, "-c", "import scipy"], timeout=30)
    if rc == 0:
        found.append("SciPy(本机 python)")
    return found


def scan_build_configs(root: str) -> List[Dict[str, str]]:
    """扫 build/*/CMakeCache.txt，取构建构型（构型名 + 关键选项）。"""
    out: List[Dict[str, str]] = []
    build = os.path.join(root, "build")
    if not os.path.isdir(build):
        return out
    for name in sorted(os.listdir(build)):
        cache = os.path.join(build, name, "CMakeCache.txt")
        if not os.path.isfile(cache):
            continue
        cfg: Dict[str, str] = {"preset": name}
        try:
            with open(cache, "r", encoding="utf-8", errors="replace") as f:
                for line in f:
                    if ":" not in line or "=" not in line:
                        continue
                    key, val = line.strip().split("=", 1)
                    key = key.split(":")[0]      # CMakeCache 的键带类型后缀（如 CMAKE_BUILD_TYPE:STRING）
                    if key in ("CMAKE_BUILD_TYPE", "XM_FP_FAST", "XM_WITH_MPFR",
                               "XM_WITH_FLINT", "XM_WITH_GMP", "XM_WITH_LAPACK"):
                        cfg[key] = val
        except OSError:
            continue
        out.append(cfg)
    return out


def find_static_libs(root: str) -> List[str]:
    """找已构建的静态库（探针要链接它们）。"""
    libs: List[str] = []
    build = os.path.join(root, "build")
    if not os.path.isdir(build):
        return libs
    for dirpath, dirs, files in os.walk(build):
        dirs.sort()
        for name in sorted(files):
            if name.startswith("libxmath") and name.endswith(".a"):
                libs.append(os.path.join(dirpath, name))
    return libs


# ── 探针编译 / 运行 / 解析 ──────────────────────────────────────────────────

def compile_probe(src: str, out: str, include_dir: str, compiler: Dict[str, object],
                  libs: Sequence[str], mpfr: Dict[str, object],
                  use_mpfr: bool) -> Tuple[bool, str]:
    """编译探针。返回 (是否成功, 输出文本)。"""
    flags = list(compiler["flags"])
    cmd: List[str] = []
    if compiler["msvc"]:
        cmd.append(str(compiler["name"]))
        cmd += flags
        cmd += ["/I", include_dir, src, "/Fe:" + out]
        cmd += list(libs)
        if use_mpfr:
            cmd += list(mpfr.get("cflags", [])) + list(mpfr.get("libs", []))
    else:
        cmd.append(str(compiler["name"]))
        cmd += flags
        cmd += ["-I", include_dir]
        if use_mpfr:
            cmd += list(mpfr.get("cflags", []))
            cmd += ["-D", "NUMCHECK_WITH_MPFR=1"]
        cmd += [src, "-o", out]
        cmd += list(libs)
        if use_mpfr:
            cmd += list(mpfr.get("libs", []))
        cmd += ["-lm"]
    rc, text = _run(cmd, timeout=300)
    if rc is None:
        return False, "编译器无法执行：%s" % compiler["name"]
    if rc != 0:
        return False, text
    return True, text


class Sample(NamedTuple):
    family: str
    func: str
    idx: int
    computed: float
    oracle: float


class ConvSample(NamedTuple):
    family: str
    func: str
    level: int
    h: float
    err: float


def parse_probe_output(text: str) -> Tuple[List[Sample], List[Tuple[str, str, int, int]],
                                           List[ConvSample], List[str]]:
    """解析探针输出。返回 (样本, 调用失败, 收敛层级, 解析错误)。"""
    samples: List[Sample] = []
    failures: List[Tuple[str, str, int, int]] = []
    convs: List[ConvSample] = []
    problems: List[str] = []
    for line in text.split("\n"):
        if not line:
            continue
        parts = line.split("\t")
        tag = parts[0]
        try:
            if tag == "S" and len(parts) >= 6:
                samples.append(Sample(parts[1], parts[2], int(parts[3]),
                                      float.fromhex(parts[4]), float.fromhex(parts[5])))
            elif tag == "E" and len(parts) >= 5:
                failures.append((parts[1], parts[2], int(parts[3]), int(parts[4])))
            elif tag == "C" and len(parts) >= 6:
                convs.append(ConvSample(parts[1], parts[2], int(parts[3]),
                                        float.fromhex(parts[4]), float.fromhex(parts[5])))
            elif tag == "H":
                continue
            else:
                problems.append("探针输出出现未登记的行：%s" % line[:80])
        except (ValueError, IndexError):
            problems.append("探针输出有一行解析不出来：%s" % line[:80])
    return samples, failures, convs, problems


# ── 逐族判定 ─────────────────────────────────────────────────────────────────

class FamilyResult(NamedTuple):
    family: str
    samples: int
    max_rel: float
    max_ulps: float
    order: Optional[float]
    verdict: str
    oracle_level: str
    notes: List[str]


def evaluate_family(fam: Family, level: str, samples: Sequence[Sample],
                    failures: Sequence[Tuple[str, str, int, int]],
                    convs: Sequence[ConvSample]) -> FamilyResult:
    """按族判定：双阈值 + ULP + 收敛阶。"""
    notes: List[str] = []
    verdict = "GREEN"
    max_rel = 0.0
    max_ulps = 0.0

    if not samples and not convs:
        return FamilyResult(fam.name, 0, 0.0, 0.0, None, "RED", level,
                            ["探针输出解析为空：没有任何可判定样本"
                             "（解析器或输出格式变了是事故，不是通过）"])

    for fail in failures:
        verdict = "RED"
        notes.append("调用失败：%s 的第 %d 个样本返回状态码 %d（对账无从谈起）"
                     % (fail[1], fail[2], fail[3]))

    for s in samples:
        j = dual_threshold_verdict(s.computed, s.oracle,
                                   fam.tol_rel if fam.tol_rel is not None else 0.0,
                                   fam.kref if fam.kref is not None else 0.0,
                                   fam.stab if fam.stab is not None else 0.0)
        u = ulp_verdict(s.computed, s.oracle, fam.ulp_n if fam.ulp_n is not None else 0.0)
        max_rel = max(max_rel, j.value if math.isfinite(j.value) else math.inf)
        max_ulps = max(max_ulps, u.value if math.isfinite(u.value) else math.inf)
        if j.verdict == "RED":
            verdict = "RED"
            notes.append("双阈值判红：%s 的第 %d 个样本 rel=%.3e：%s"
                         % (s.func, s.idx, j.value, j.reason))
        if u.verdict == "RED":
            # ULP 档位 0 要求"正确舍入"的参照；弱 oracle 下只报告不判红。
            if (fam.ulp_n or 0.0) >= 1.0 or level == LEVEL_O1:
                verdict = "RED"
                notes.append("ULP 判红：%s 的第 %d 个样本 %s" % (s.func, s.idx, u.reason))
            else:
                notes.append("ULP 偏差超档位（仅报告不判红，弱 oracle 下 ULP 计数会被参照"
                             "自身的舍入污染）：%s 的第 %d 个样本 %s"
                             % (s.func, s.idx, u.reason))

    order_value: Optional[float] = None
    if fam.levels:
        levels = [(c.h, c.err) for c in sorted(convs, key=lambda c: c.level)]
        cv = convergence_verdict(levels, fam.order, fam.order_eps)
        order_value = cv.value if math.isfinite(cv.value) else None
        if cv.verdict == "RED":
            verdict = "RED"
            notes.append("收敛阶判红：%s" % cv.reason)
        else:
            notes.append("收敛阶：%s" % cv.reason)

    return FamilyResult(fam.name, len(samples), max_rel, max_ulps, order_value,
                        verdict, level, notes)


# ── 报告 ─────────────────────────────────────────────────────────────────────

def _fmt_float(v: float) -> str:
    if v is None:
        return "-"
    if math.isinf(v):
        return "inf"
    return "%.3e" % v


def print_family_table(results: Sequence[FamilyResult]) -> None:
    """逐族一行：族名 | 样本数 | 最大相对误差 | 最大 ULP 偏差 | 实测收敛阶 | 判定。"""
    print("  族名 | 样本数 | 最大相对误差 | 最大 ULP 偏差 | 实测收敛阶 | 判定")
    for r in results:
        print("  %s | %d | %s | %s | %s | %s"
              % (r.family, r.samples, _fmt_float(r.max_rel), _fmt_float(r.max_ulps),
                 ("%.3f" % r.order) if r.order is not None else "-", r.verdict))


# ── 主流程 ───────────────────────────────────────────────────────────────────

def run_gate(root: str, registry_path: str) -> int:
    """跑一次完整门禁。返回退出码（0 通过 / 1 判红 / 2 跳过）。"""
    print("numcheck: 数值正确性门禁 G7（覆盖面 + oracle 对账 + ULP + 收敛阶）")
    print("  根目录: %s" % root)

    errors: List[str] = []
    warns: List[str] = []

    # ── 段 0：环境与构建构型 ──
    configs = scan_build_configs(root)
    if configs:
        for cfg in configs:
            print("  构建构型: build/%s  类型=%s  FP_FAST=%s  MPFR=%s  FLINT=%s  GMP=%s"
                  % (cfg.get("preset", "?"), cfg.get("CMAKE_BUILD_TYPE", "?"),
                     cfg.get("XM_FP_FAST", "?"), cfg.get("XM_WITH_MPFR", "?"),
                     cfg.get("XM_WITH_FLINT", "?"), cfg.get("XM_WITH_GMP", "?")))
    else:
        print("  构建构型: 未找到 build/*/CMakeCache.txt（未构建或构型目录不在 build/ 下）")

    compiler = detect_compiler()
    if compiler is None:
        print("  编译器: 未找到（c++/g++/clang++/cl 均不可用）")
    else:
        print("  编译器: %s  版本=%s" % (compiler["name"], compiler["version"]))
        print("           旗串=%s（与 cmake/XMathOptions.cmake 同口径）"
              % " ".join(compiler["flags"]))

    mpfr = detect_mpfr(root)
    o3 = detect_o3_sources()
    print("  oracle 可用性: O1(MPFR)=%s [%s]；O2(long double)=待探针实测；"
          "O3(外部库)=%s；O4(库内恒等式)=可用"
          % ("是" if mpfr["available"] else "否", mpfr["detail"],
             "、".join(o3) if o3 else "无"))
    print("           注：O3 外部库仅作差分参考，不得作为唯一判据（21 篇 §4.1）")

    # ── 段 1：静态覆盖面 ──
    families, reg_errors, version = load_registry(registry_path)
    errors += reg_errors
    if version is None:
        errors.append("族登记表缺少版本行（`# version: N`）：登记表必须版本化")
    elif version != REGISTRY_FORMAT_VERSION:
        errors.append("族登记表版本 %d 与门禁期望的格式版本 %d 不一致"
                      % (version, REGISTRY_FORMAT_VERSION))

    include_dir = os.path.join(root, "include")
    all_funcs = scan_public_functions(include_dir, root)
    funcs = [d for d in all_funcs if d.has_errbound]
    src_defs = scan_src_definitions(os.path.join(root, "src"))
    cov_errors, cov_warns, _owner = check_coverage(funcs, families, src_defs)
    errors += cov_errors
    warns += cov_warns

    n_planned = len([f for f in families if f.status == STATUS_PLANNED])
    n_impl = len([f for f in families if f.status == STATUS_IMPLEMENTED])
    n_skel = len([f for f in families if f.status == STATUS_SKELETON])
    print("  族登记表: %s（版本 %s）族 %d 条：已实现 %d / 骨架 %d / 规划中 %d"
          % (os.path.relpath(registry_path, root).replace("\\", "/"),
             version if version is not None else "缺", len(families),
             n_impl, n_skel, n_planned))
    print("  扫描面: include/XMath 下公共函数声明 %d 个，其中带 XmErrBound 出参"
          "（数值函数）%d 个" % (len(all_funcs), len(funcs)))
    print("  段 1 静态覆盖面: 判红 %d 条，告警 %d 条" % (len(cov_errors) + len(reg_errors),
                                                 len(cov_warns)))
    for w in cov_warns:
        print("  [WARN] %s" % w)

    # ── 段 2：动态对账 ──
    results: List[FamilyResult] = []
    dynamic_state = "SKIPPED"
    dynamic_reason = ""

    impl_families = [f for f in families if f.status == STATUS_IMPLEMENTED]
    if not impl_families:
        dynamic_reason = ("当前无已实现数值函数（族登记表中状态为 IMPLEMENTED 的族为 0）："
                          "未跑不等于通过")
        print("  段 2 动态对账: SKIPPED —— %s" % dynamic_reason)
    elif compiler is None:
        dynamic_reason = "找不到可用的 C++ 编译器：未跑不等于通过"
        print("  段 2 动态对账: SKIPPED —— %s" % dynamic_reason)
    else:
        entries: List[ProbeEntry] = []
        levels_by_family: Dict[str, str] = {}
        build_errors: List[str] = []
        for fam in impl_families:
            recipe = ORACLE_RECIPES.get(fam.oracle)
            if recipe is None:
                build_errors.append("族 `%s` 的 oracle `%s` 未登记"
                                    % (fam.name, fam.oracle))
                continue
            level, block = pick_oracle(fam.oracle, bool(mpfr["available"]))
            if level is None or block is None:
                build_errors.append("族 `%s` 的 oracle `%s` 在本机没有可用实现"
                                    % (fam.name, fam.oracle))
                continue
            levels_by_family[fam.name] = level
            for tpl in fam.calls:
                m = RE_CALL_HEAD.match(tpl)
                if not m:
                    build_errors.append("族 `%s` 的调用模板 `%s` 解析不出函数名"
                                        % (fam.name, tpl))
                    continue
                func = m.group(1)
                neg_block = block
                if "%(call_neg)s" in block:
                    neg_block = block % {"call_neg": _rewrite_call(
                        tpl, {"x": "(-x)", "v": "nm_vneg", "eb": "nm_ebneg"})}
                if re.search(r"\by\b", tpl) and not recipe["y"]:
                    build_errors.append("族 `%s` 的调用模板用到入参 y，但 oracle 配方 `%s`"
                                        "没给 y 的取值域" % (fam.name, fam.oracle))
                    continue
                entries.append(ProbeEntry(fam.name, func, tpl, neg_block,
                                          recipe["x"], recipe["y"], fam.levels))
        if build_errors:
            errors += build_errors
            dynamic_state = "RED"
            dynamic_reason = "探针生成失败（见判红条目）"
        else:
            tmpdir = tempfile.mkdtemp(prefix="xmath_numcheck_")
            try:
                src_path = os.path.join(tmpdir, "numcheck_probe.cpp")
                bin_path = os.path.join(tmpdir, "numcheck_probe")
                with open(src_path, "w", encoding="utf-8", newline="\n") as f:
                    f.write(build_probe_source(entries, bool(mpfr["available"])))
                libs = find_static_libs(root)
                if not libs:
                    dynamic_state = "SKIPPED"
                    dynamic_reason = ("未找到已构建的静态库（build/ 下无 libxmath*.a）："
                                      "无法链接探针，未跑不等于通过")
                else:
                    ok, out = compile_probe(src_path, bin_path, include_dir, compiler,
                                            libs, mpfr, bool(mpfr["available"]))
                    if not ok:
                        errors.append("探针编译失败：%s" % out.strip()[:600])
                        dynamic_state = "RED"
                        dynamic_reason = "探针编译失败"
                    else:
                        rc, run_out = _run([bin_path], timeout=300)
                        if rc is None:
                            errors.append("探针无法运行")
                            dynamic_state = "RED"
                            dynamic_reason = "探针无法运行"
                        else:
                            samples, failures, convs, problems = parse_probe_output(run_out)
                            for p in problems:
                                errors.append("探针输出解析问题：%s" % p)
                            mant = None
                            for line in run_out.split("\n"):
                                if line.startswith("H\tLDBL_MANT_DIG\t"):
                                    mant = int(line.split("\t")[2])
                            if mant is not None and mant <= 53:
                                print("  [WARN] 本机 long double 只有 %d 位尾数（与 double 同精度）："
                                      "O2 oracle 在本平台**没有额外精度**，相关族只能退到 O4"
                                      % mant)
                            for fam in impl_families:
                                level = levels_by_family.get(fam.name, "O4")
                                fam_samples = [s for s in samples if s.family == fam.name]
                                fam_fail = [f for f in failures if f[0] == fam.name]
                                fam_convs = [c for c in convs if c.family == fam.name]
                                results.append(evaluate_family(fam, level, fam_samples,
                                                              fam_fail, fam_convs))
                            dynamic_state = "OK"
                            dynamic_reason = ""
            finally:
                _cleanup(tmpdir)

    # ── 段 3：报告 ──
    print("  段 3 逐族结果:")
    if results:
        print_family_table(results)
        used_levels = sorted(set(r.oracle_level for r in results))
        print("  本次使用的 oracle 强度: %s" % "、".join(used_levels))
        if LEVEL_O1 not in used_levels:
            print("  [注意] 本次**没有使用 O1 强 oracle**（MPFR/Arb 不可得）："
                  "本次使用的是弱 oracle（%s），"
                  "通过结论的强度受此限制" % "、".join(used_levels))
    else:
        print_family_table([FamilyResult(f.name, 0, 0.0, 0.0, None,
                                         f.status if f.status != STATUS_IMPLEMENTED
                                         else "RED", "n/a", [])
                            for f in families])

    for e in errors:
        print("  [ERROR] %s" % e)

    if errors:
        print("numcheck FAILED: 判红 %d 条" % len(errors))
        return 1
    if dynamic_state != "OK":
        print("numcheck SKIPPED: %s（**未跑不等于通过**）" % dynamic_reason)
        return 2
    if any(r.verdict == "RED" for r in results):
        print("numcheck FAILED: 有族判红")
        return 1
    print("numcheck OK: 族 %d 个全部对账通过（oracle 强度 %s）"
          % (len(results), "、".join(sorted(set(r.oracle_level for r in results)))))
    return 0


def _cleanup(path: str) -> None:
    """清理临时目录（探针源码与产物全部落系统临时目录，跑完即清）。"""
    try:
        import shutil
        if os.path.isdir(path):
            shutil.rmtree(path, ignore_errors=True)
    except Exception:                                   # pragma: no cover - 清理失败不掩盖主结论
        pass


# ── 判据自测 ─────────────────────────────────────────────────────────────────

def _write_text(path: str, text: str) -> None:
    d = os.path.dirname(path)
    if d and not os.path.isdir(d):
        os.makedirs(d)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)


SYNTH_HEADER = """#ifndef XMATH_TEST_NUMCHECK_H
#define XMATH_TEST_NUMCHECK_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#ifdef __cplusplus
extern "C" {
#endif

XmStatus XmTest_Sqrt(double x, double* v, XmErrBound* err);
XmStatus XmTest_Add(double a, double b, double* v, XmErrBound* err);
XmStatus XmTest_NotNumeric(double x, double* v);

#ifdef __cplusplus
}
#endif

#endif
"""


def _synth_registry(lines: Sequence[str], version: int = 1) -> str:
    head = ["# 合成用例登记表", "# version: %d" % version]
    return "\n".join(head + list(lines)) + "\n"


def selftest(root: str) -> int:
    """判据自测：正例必须命中、反例必须不命中。跑的是**真实的判据函数**。

    覆盖（21 篇 §4.2–§4.5 的每条判据）：
      NC01 双阈值判据分支一（rel <= tol_rel => 绿）
      NC02 双阈值判据分支二（rel > kref*stab => 红）
      NC03 双阈值判据分支三（落在参照噪声带内 => 绿）
      NC04 非有限值 => 红
      NC05 ULP 档位内 => 绿
      NC06 ULP 档位外 => 红
      NC07 收敛阶正例（阶数足够 => 绿）
      NC08 收敛阶反例（阶数退化 => 红）
      NC09 覆盖面缺失（公共函数无族登记 => 判红）
      NC10 族状态未更新（PLANNED 却已声明 => 判红）
      NC11 族已登记未声明（只报计数，不判红）
      NC12 IMPLEMENTED 族阈值未配置 => 判红
      NC13 登记表版本不匹配 => 判红
      NC14 探针输出解析为空 => 判红
      NC15 oracle 为精确 0 时改用绝对判据
      NC16 端到端（条件执行）：生成探针 -> 编译 -> 运行 -> 解析 -> 判定
    """
    cases: List[Tuple[str, str, bool, str]] = []

    def case(cid: str, desc: str, ok: bool, detail: str = "") -> None:
        cases.append((cid, desc, bool(ok), detail))

    # NC01 双阈值分支一
    unit = ulp_size(1.0)
    j = dual_threshold_verdict(1.0 + 0.5 * unit, 1.0, 1e-15, 3.0, 1e-16)
    case("NC01", "双阈值分支一：rel <= tol_rel => 绿",
         j.verdict == "GREEN" and "tol_rel" in j.reason, j.reason)

    # NC02 双阈值分支二
    j = dual_threshold_verdict(1.0 + 1e-6, 1.0, 1e-15, 3.0, 1e-16)
    case("NC02", "双阈值分支二：rel > kref*stab => 红",
         j.verdict == "RED" and "真缺陷" in j.reason, j.reason)

    # NC03 双阈值分支三（噪声带内）
    j = dual_threshold_verdict(1.0 + 2.0 * unit, 1.0, 1e-18, 30.0, 1e-16)
    case("NC03", "双阈值分支三：tol_rel < rel <= kref*stab => 绿（不可区分）",
         j.verdict == "GREEN" and "不可区分" in j.reason, j.reason)

    # NC04 非有限
    j = dual_threshold_verdict(float("nan"), 1.0, 1e-15, 3.0, 1e-16)
    j2 = dual_threshold_verdict(1.0, float("inf"), 1e-15, 3.0, 1e-16)
    case("NC04", "computed / oracle 非有限 => 红",
         j.verdict == "RED" and j2.verdict == "RED", j.reason)

    # NC05 / NC06 ULP 分档
    unit = ulp_size(1.0)
    j = ulp_verdict(1.0 + 2.5 * unit, 1.0, 4.0)
    case("NC05", "ULP 档位内（2.5 ULP <= 4）=> 绿",
         j.verdict == "GREEN", j.reason)
    j = ulp_verdict(1.0 + 6.0 * unit, 1.0, 4.0)
    case("NC06", "ULP 档位外（6 ULP > 4）=> 红",
         j.verdict == "RED", j.reason)

    # NC07 / NC08 收敛阶正反例
    lv = [(1.0, 1e-2), (0.5, 2.5e-3), (0.25, 6.25e-4)]
    j = convergence_verdict(lv, 2.0, 0.2)
    case("NC07", "收敛阶正例（二阶法实测 2.0 >= 声明阶 2 - 0.2）=> 绿",
         j.verdict == "GREEN" and abs(j.value - 2.0) < 1e-9, j.reason)
    lv_bad = [(1.0, 1e-2), (0.5, 5e-3), (0.25, 2.5e-3)]
    j = convergence_verdict(lv_bad, 2.0, 0.2)
    case("NC08", "收敛阶反例（退化到一阶）=> 红",
         j.verdict == "RED" and abs(j.value - 1.0) < 1e-9, j.reason)

    # 段 1 的合成仓（真实扫描 + 真实比对）
    with tempfile.TemporaryDirectory(prefix="xmath_numcheck_selftest_") as tmp:
        inc = os.path.join(tmp, "include", "XMath")
        _write_text(os.path.join(inc, "Test.h"), SYNTH_HEADER)
        reg_path = os.path.join(tmp, "families.txt")

        # NC09 覆盖面缺失：登记表里只有 Sqrt，没有 Add
        _write_text(reg_path, _synth_registry([
            "TestSqrt | IMPLEMENTED | XmTest_Sqrt* | ld_sqrt | XmTest_Sqrt(x, &v, &eb)"
            " | 1e-15 | 3 | 1e-16 | 2 | - | - | - | 合成用例",
        ]))
        fams, errs, _ver = load_registry(reg_path)
        funcs = scan_numeric_functions(os.path.join(tmp, "include"), tmp)
        cov_e, cov_w, _own = check_coverage(funcs, fams)
        case("NC09", "覆盖面缺失：公共函数 XmTest_Add 没有族登记 => 判红",
             any("XmTest_Add" in e for e in cov_e)
             and not any("XmTest_Sqrt" in e for e in cov_e),
             "；".join(cov_e))

        # NC10 族状态未更新：族标 PLANNED 但公共头已声明
        _write_text(reg_path, _synth_registry([
            "TestSqrt | PLANNED | XmTest_Sqrt* | none | - | TBD | TBD | TBD | TBD"
            " | - | - | - | 合成用例",
        ]))
        fams, errs, _ver = load_registry(reg_path)
        funcs = scan_numeric_functions(os.path.join(tmp, "include"), tmp)
        cov_e, cov_w, _own = check_coverage(funcs, fams)
        case("NC10", "族状态未更新（PLANNED 却已声明）=> 判红",
             any("PLANNED" in e for e in cov_e), "；".join(cov_e))

        # NC11 族已登记未声明：只报计数，不判红
        _write_text(reg_path, _synth_registry([
            "TestSqrt | IMPLEMENTED | XmTest_Sqrt* | ld_sqrt | XmTest_Sqrt(x, &v, &eb)"
            " | 1e-15 | 3 | 1e-16 | 2 | - | - | - | 合成用例",
            "TestAdd | IMPLEMENTED | XmTest_Add* | ld_exp | XmTest_Add(x, y, &v, &eb)"
            " | 1e-15 | 3 | 1e-16 | 2 | - | - | - | 合成用例",
            "Ghost | PLANNED | XmGhost_* | none | - | TBD | TBD | TBD | TBD"
            " | - | - | - | 合成用例",
        ]))
        fams, errs, _ver = load_registry(reg_path)
        funcs = scan_numeric_functions(os.path.join(tmp, "include"), tmp)
        cov_e, cov_w, _own = check_coverage(funcs, fams)
        case("NC11", "族已登记但公共头未声明 => 只报计数不判红",
             not cov_e and len(cov_w) == 0 and len(fams) == 3,
             "errors=%d warns=%d families=%d" % (len(cov_e), len(cov_w), len(fams)))

        # NC12 IMPLEMENTED 族阈值未配置
        _write_text(reg_path, _synth_registry([
            "TestSqrt | IMPLEMENTED | XmTest_Sqrt* | ld_sqrt | XmTest_Sqrt(x, &v, &eb)"
            " | TBD | TBD | TBD | TBD | - | - | - | 合成用例",
        ]))
        fams, errs, _ver = load_registry(reg_path)
        case("NC12", "IMPLEMENTED 族阈值未配置 => 判红",
             any("tol_rel" in e for e in errs), "；".join(errs))

        # NC13 登记表版本不匹配
        _write_text(reg_path, _synth_registry([
            "TestSqrt | PLANNED | XmTest_Sqrt* | none | - | TBD | TBD | TBD | TBD"
            " | - | - | - | 合成用例",
        ], version=REGISTRY_FORMAT_VERSION + 1))
        fams, errs, ver = load_registry(reg_path)
        case("NC13", "登记表版本与门禁格式版本不一致 => 判红",
             ver == REGISTRY_FORMAT_VERSION + 1, "version=%s" % ver)

        # NC14 探针输出解析为空 => 判红
        fam = Family("Empty", STATUS_IMPLEMENTED, ("X*",), "ld_sqrt",
                     ("XmTest_Sqrt(x, &v, &eb)",), 1e-15, 3.0, 1e-16, 2.0,
                     None, None, (), "合成用例", 1)
        r = evaluate_family(fam, LEVEL_O2, [], [], [])
        case("NC14", "探针输出解析为空 => 判红",
             r.verdict == "RED" and r.samples == 0, "；".join(r.notes))

        # NC15 oracle 为精确 0 时改用绝对判据
        j = dual_threshold_verdict(0.0, 0.0, 1e-15, 3.0, 1e-16)
        j2 = dual_threshold_verdict(1e-18, 0.0, 1e-15, 3.0, 1e-16)
        case("NC15", "oracle 为精确 0 时改用绝对判据（只有精确 0 才算通过）",
             j.verdict == "GREEN" and j2.verdict == "RED",
             "%s；%s" % (j.reason, j2.reason))

        # NC16 端到端（条件执行）：生成探针 -> 编译 -> 运行 -> 解析 -> 判定
        e2e_ran, e2e_ok, e2e_detail = _selftest_end_to_end(root)
        if e2e_ran:
            case("NC16", "端到端：探针生成/编译/运行/解析/判定全链通过",
                 e2e_ok, e2e_detail)
        else:
            print("selftest NC16 SKIPPED: %s（未跑，不是通过）" % e2e_detail)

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


def _selftest_end_to_end(root: str) -> Tuple[bool, bool, str]:
    """端到端自测：用本地 stub 函数跑通探针全链（不链接被测库）。

    返回 (是否执行, 是否通过, 说明)。找不到编译器时返回 (False, False, 说明)。
    """
    compiler = detect_compiler()
    if compiler is None:
        return False, False, "本机没有可用的 C++ 编译器（c++/g++/clang++/cl 均不可用）"
    include_dir = os.path.join(root, "include")
    if not os.path.isdir(include_dir):
        return False, False, "找不到 include/ 目录（仓库根不对？）"
    stub = ("static XmStatus XmTest_Sqrt(double x, double* v, XmErrBound* err)\n"
            "{\n"
            "    *v = std::sqrt(x);\n"
            "    err->abs = 0.0;\n"
            "    err->rel = 0.0;\n"
            "    return XM_OK;\n"
            "}\n")
    entry = ProbeEntry("SelfTest", "XmTest_Sqrt", "XmTest_Sqrt(x, &v, &eb)",
                       "long double oracle_val = sqrtl((long double)x);",
                       (0.0, 4.0), None, ())
    tmpdir = tempfile.mkdtemp(prefix="xmath_numcheck_e2e_")
    try:
        src_path = os.path.join(tmpdir, "probe.cpp")
        bin_path = os.path.join(tmpdir, "probe")
        _write_text(src_path, build_probe_source([entry], False, stub))
        ok, out = compile_probe(src_path, bin_path, include_dir, compiler, [], {}, False)
        if not ok:
            return True, False, "探针编译失败：%s" % out.strip()[:400]
        rc, run_out = _run([bin_path], timeout=120)
        if rc is None:
            return True, False, "探针无法运行"
        samples, failures, convs, problems = parse_probe_output(run_out)
        if problems:
            return True, False, "探针输出解析问题：%s" % problems[0]
        fam = Family("SelfTest", STATUS_IMPLEMENTED, ("XmTest_Sqrt*",), "ld_sqrt",
                     ("XmTest_Sqrt(x, &v, &eb)",), 1e-15, 3.0, 1e-16, 2.0,
                     None, None, (), "端到端自测族", 1)
        r = evaluate_family(fam, LEVEL_O2, samples, failures, convs)
        if r.verdict != "GREEN":
            return True, False, "端到端判定为红：%s" % "；".join(r.notes)
        if r.samples <= 0:
            return True, False, "端到端没有解析出样本"
        return True, True, "样本 %d 个，最大相对误差 %.3e，最大 ULP 偏差 %.3e" \
            % (r.samples, r.max_rel, r.max_ulps)
    finally:
        _cleanup(tmpdir)


# ── 入口 ─────────────────────────────────────────────────────────────────────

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
    ap = argparse.ArgumentParser(
        description="XMath 数值正确性门禁 G7（覆盖面 + oracle 对账 + ULP + 收敛阶）")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--families", default=None,
                    help="族登记表路径（默认 %s）" % REGISTRY_RELPATH)
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（正反例），不做全仓扫描")
    args = ap.parse_args(list(argv) if argv is not None else None)

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        print("ERROR: 仓库根不存在: %s" % root)
        return 3

    if args.selftest:
        return selftest(root)

    registry = args.families or os.path.join(root, REGISTRY_RELPATH)
    return run_gate(root, registry)


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
