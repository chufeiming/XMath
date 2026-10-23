#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/asan_gate.py
模块:   门禁 G2（消毒器）
职责:   在 ASan / UBSan / TSan 三个消毒器构型下真跑测试套件，并自证消毒器旗串真的落进了目标码
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **本门禁只回答一件事**：在 ASan / UBSan / TSan 三个消毒器构型下，本仓的测试套件
   是否**全绿且无运行时错误**。它不判数值正确性（numcheck）、ABI 漂移（abi）、
   位级复现（bitwise）、性能（bench）、结构（plancheck / lint）——那些各有各的门禁。

   **为什么必须有这道门禁**：消毒器能力（CMakePresets 的 asan/ubsan/tsan 预设 +
   cmake/XMathOptions.cmake 里 XM_SAN_FLAGS 的目录级下发）**早就具备**，但"能力具备"
   与"能力被用上了"是两件事。此前**没有任何门禁真跑过消毒器构型** ⇒ 一次旗串写错
   （下发位置不对 / XM_SANITIZE 取值没被识别 / 构建缓存了旧对象）就能让整个消毒器
   **静默失效**，而 CI 依然全绿 ⇒ **假绿**。

   **三道自证（缺一不可，缺任一即判红）**：
     ① **旗串落地自证**：旗串侧（compile_commands.json 里每条编译条目都带
        -fsanitize=<x>）**加**产物侧（目标码里有消毒器运行时的特征符号）—— 只做
        旗串侧只能证明"旗串下发了"，不能证明"旗串落到了目标码"；两者**一起**才算自证。
     ② **量具自检（阳性对照）**：故意造一个**必然触发**该消毒器的最小样例，确认它
        **确实报错**——一台没装/装坏消毒器的机器也会让"全绿"成立 ⇒ 没资格说
        "它没抓到错"。
     ③ **阴性对照**：一个不含任何运行时错误的样例必须**安静通过**——证明本门禁
        不是"见红就红"。

   **构建纪律**：① 共享工作树里有六名组员的在途产物 ⇒ 测试可执行会链接他们的
   半成品 ⇒ 因此**从 git archive HEAD 导出隔离副本**再构建（HEAD = 已入库状态，
   也是 CI 检出的那一份）；② 构建目录独占 build/gate-*，**不得**占用 build/dev、
   别的组员的隔离副本目录，也**不得**与 CMakePresets.json 里任何 binaryDir 撞名
   （脚本强制校验这一条）；③ 只构建 ctest 真正需要的可执行目标，不构建 bench。

   **退出码（负责人裁定，四种结局互斥）**：
     0 = 三构型全绿；1 = 有构型跑挂 / 报了运行时错误 / 自证失败；
     2 = 有构型 SKIPPED（**未跑，不等于通过**）；3 = 工具自身出错（cmake 或 git
     不可用、预设缺失、脚本内部异常）。
     ⇒ "跑不了"与"跑过了且全绿"**必须可分**（本仓铁律：跑不了 ≠ 通过）。

   **覆盖边界（诚实登记）**：本门禁量的是 **HEAD 的已入库状态**（隔离副本），
   工作树里**未提交**的改动不在测量面内。
依赖:   Python 3.8+（仅标准库 argparse/json/os/re/shutil/subprocess/sys/tarfile/
        tempfile/time/typing）+ 同仓 tools/xmfs.py（抗 TOCTOU 读点基元，只用标准库）
导出:   CLI：asan_gate.py --root <目录> [--selftest] [--jobs N] [--keep]
                     [--cfg address|undefined|thread]...
不变量: 1) 退出码 0=全绿 / 1=判红 / 2=未跑(SKIPPED) / 3=工具出错，四者互斥；
        2) 旗串落地自证 + 量具自检（阳性对照）+ 阴性对照**缺一不可**：缺任一即判红，
           **绝不**在"消毒器没生效"时误报通过；
        3) 构建在**隔离副本**（git archive HEAD）里做，构建目录独占 build/gate-*，
           **不得**与 CMakePresets.json 的 binaryDir 撞名；
        4) 子进程的非零退出码**显式**转成门禁结论，不做事后替换、不做 A||B 回退；
        5) 判据自测跑的是**主流程用的同一批判定函数**，不复制第二份实现；
        6) 临时文件落 TMPDIR（**不得**落 /tmp 共享 tmpfs），仓库源码目录零残留；
        7) 「跑不动」与「跑过且全绿」在输出与退出码上都**可分**。
线程:   单线程（离线工具；内含 cmake 子进程）
变更:
   2026-10-23  rev1  初版（G2 落地）：隔离副本导出 + 三构型构建 + ctest +
                       旗串落地自证（旗串侧 + 产物侧）+ 阳性/阴性对照量具自检 +
                       判据自测全链路。
==============================================================================*/
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
from typing import Dict, List, NamedTuple, Optional, Sequence, Set, Tuple

# dont_write_bytecode：门禁跑完不该在仓里落下 __pycache__（构建产物不入源码树）。
sys.dont_write_bytecode = True

# 共享的文件访问基元（读点缓存 + 消失文件台账）：只用标准库，是依赖图的叶子。
_HERE = os.path.dirname(os.path.abspath(__file__))
_TOOLS = os.path.dirname(_HERE)
if _TOOLS not in sys.path:
    sys.path.insert(0, _TOOLS)
import xmfs  # noqa: E402  (路径已就位)

# ── 退出码（与 tools/README.md §2 的统一语义一致）────────────────────────────
# ⚠ **3 的语义按负责人裁定细化**：3 = 工具自身出错（cmake / ctest / git 不可用、
#   CMakePresets.json 缺失、脚本内部异常）——**不等于通过**，也不等于"判红"。
EXIT_PASS = 0
EXIT_FAIL = 1
EXIT_SKIP = 2
EXIT_USAGE = 3

# 逐构型结论（与整件门禁的退出码分开：状态说"哪个构型怎么样"）。
ST_PASS = "PASS"
ST_FAIL = "FAIL"
ST_SKIP = "SKIPPED"

# 量具自检的结局：OK=会抓错 / BROKEN=抓不到（仪器坏了） / UNAVAILABLE=跑不动。
INSTR_OK = "OK"
INSTR_BROKEN = "BROKEN"
INSTR_UNAVAILABLE = "UNAVAILABLE"


class SanConfig(NamedTuple):
    """一个消毒器构型的全部判据常量。"""

    name: str                     # 构型简称（决定构建目录名 gate-<name>）
    value: str                    # XM_SANITIZE 的取值
    flag: str                     # 期望出现在编译旗串里的旗
    sample_flags: Tuple[str, ...]  # 量具自检样例用的旗（与 cmake/XMathOptions.cmake 同口径）
    markers: Tuple[str, ...]      # 目标码特征标记（任一命中即认"消毒器运行时在目标码里"）
    sample: str                   # 阳性对照样例类型
    label: str                    # 人类可读名


CONFIGS: Tuple[SanConfig, ...] = (
    SanConfig(
        name="address",
        value="address",
        flag="-fsanitize=address",
        sample_flags=("-fsanitize=address", "-fno-omit-frame-pointer", "-g"),
        markers=("__asan_init", "__asan_report_store1", "libasan.so"),
        sample="oob",
        label="地址消毒 ASan",
    ),
    SanConfig(
        name="undefined",
        value="undefined",
        flag="-fsanitize=undefined",
        sample_flags=("-fsanitize=undefined", "-fno-sanitize-recover=all", "-g"),
        markers=("__ubsan_handle_", "libubsan.so"),
        sample="overflow",
        label="未定义行为消毒 UBSan",
    ),
    SanConfig(
        name="thread",
        value="thread",
        flag="-fsanitize=thread",
        sample_flags=("-fsanitize=thread", "-g"),
        markers=("__tsan_init", "libtsan.so"),
        sample="race",
        label="线程消毒 TSan",
    ),
)

# 消毒器在**输出**里的特征串（用于扫 ctest 日志与样例输出）。
SAN_SIGNATURES: Dict[str, Tuple[str, ...]] = {
    "oob": ("AddressSanitizer", "LeakSanitizer",
            "heap-buffer-overflow", "stack-buffer-overflow", "global-buffer-overflow"),
    "overflow": ("runtime error:", "UndefinedBehaviorSanitizer"),
    "race": ("ThreadSanitizer", "data race"),
}

# 全部消毒器特征串（扫 ctest 日志用）。
ALL_SIGNATURES: Tuple[str, ...] = tuple(
    sorted(set(s for sigs in SAN_SIGNATURES.values() for s in sigs)))

# 「本机跑不动这个消毒器」的判据特征串 → 判 SKIPPED（不是判红，也不是通过）。
UNAVAILABLE_MARKERS: Tuple[str, ...] = (
    "cannot be built with -fsanitize",
    "unable to find runtime library",
    "runtime library not found",
    "libclang_rt",
    "unexpected memory mapping",
    "ASan runtime does not come first",
    "Shadow memory range interleaves",
    "failed to reserve shadow memory",
    "ThreadSanitizer is not supported",
    "AddressSanitizer is not supported",
    "UndefinedBehaviorSanitizer is not supported",
    "undefined reference to __asan",
    "undefined reference to __ubsan",
    "undefined reference to __tsan",
)

# 阳性对照样例（**必然触发**该消毒器）。
POSITIVE_SAMPLE: Dict[str, str] = {
    "oob": r"""
// 阳性对照：堆缓冲区越界写（ASan 必然报 heap-buffer-overflow）。
// 指针放在全局，避免被优化器整对消除 malloc/free。
#include <cstdlib>
char* g_buf = 0;
int main() {
    g_buf = static_cast<char*>(std::malloc(8));
    if (g_buf == 0) { return 2; }
    g_buf[8] = 'A';
    return 0;
}
""",
    "overflow": r"""
// 阳性对照：有符号整数溢出（UBSan 必然报 signed integer overflow）。
// 操作数取自 volatile，编译器不会在编译期折叠掉这次溢出。
#include <climits>
#include <cstdio>
volatile int g_max = INT_MAX;
int main() {
    int v = g_max + 1;
    std::printf("%d\n", v);
    return 0;
}
""",
    "race": r"""
// 阳性对照：两个线程无同步地改同一全局量（TSan 必然报 data race）。
#include <thread>
int g_counter = 0;
static void bump() {
    for (int i = 0; i < 1000000; ++i) { g_counter += 1; }
}
int main() {
    std::thread t(bump);
    bump();
    t.join();
    return 0;
}
""",
}

# 阴性对照样例（**不含任何运行时错误**）。
NEGATIVE_SAMPLE = r"""
// 阴性对照：一个不含任何运行时错误的最小程序：必须安静通过（rc=0、无特征串）。
#include <cstdio>
int main() {
    double a = 1.0;
    double b = 2.0;
    std::printf("%f\n", a + b);
    return 0;
}
"""

# 构建目录命名前缀（与 CMakePresets.json 的 binaryDir 强制不撞名）。
BUILD_PREFIX = "gate-"
# 隔离副本目录名（相对 <root>/build/）。
ISO_DIRNAME = "gate-iso"
# ctest 的 JSON 不可用时的兜底目标名（本仓的五个测试可执行）。
KNOWN_TEST_TARGETS = ("xmath_tests", "xmath_special_ref_tests",
                       "xmath_special_ref_adv_tests", "xmath_geometry_ref_tests",
                       "xmath_numeric_ref_tests")

RE_SUITE_FAIL = re.compile(r"^(\S+)\s+FAIL\b")
RE_CPP_ENTRY = re.compile(r"\.(c|cc|cpp|cxx|C)$")


def failed_suites(output: str) -> List[str]:
    """从测试输出里取出失败的套件名（形如 `NumberTheoryPoly    FAIL   0.0`）。"""
    out: List[str] = []
    for line in output.split("\n"):
        m = RE_SUITE_FAIL.match(line.strip())
        if m:
            out.append(m.group(1))
    return out


def pending_slots(output: str) -> List[str]:
    """测试输出里的 `[PENDING] … 槽位未交付` 标记。

    负责人预登记的**占位桩**恒红是**设计如此**（未交付必须可见，不得假绿）⇒
    判红时必须把它们**单独点名**，否则读者会把"占位桩红"误读成"消毒器抓到错"。
    """
    out: List[str] = []
    for line in output.split("\n"):
        if "[PENDING]" in line:
            out.append(line.strip())
    return out


# ── 基础工具 ────────────────────────────────────────────────────────────────

class StepResult(NamedTuple):
    """一步命令的结果（rc 就是判定依据，不做事后替换）。"""

    name: str
    argv: List[str]
    rc: int
    output: str
    seconds: float


def decode(raw: bytes) -> str:
    """子进程输出的解码阶梯：UTF-8 -> GBK -> latin-1（门禁不因编码崩掉）。"""
    for enc in ("utf-8", "gbk", "latin-1"):
        try:
            return raw.decode(enc)
        except UnicodeDecodeError:
            continue
    return raw.decode("utf-8", errors="replace")


def run_cmd(argv: Sequence[str], cwd: Optional[str] = None,
            env: Optional[Dict[str, str]] = None, name: str = "") -> StepResult:
    """跑一条命令，合并 stdout/stderr 收回来。

    返回的 rc 就是判定依据：**不做事后替换、不做 A||B 回退**（01 篇 §9）。
    """
    cmd = [str(a) for a in argv]
    t0 = time.time()
    try:
        proc = subprocess.Popen(cmd, cwd=cwd, stdin=subprocess.DEVNULL,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                env=env)
    except OSError as exc:
        return StepResult(name or (cmd[0] if cmd else "?"), cmd, 127,
                          "无法启动进程: %s" % exc, time.time() - t0)
    chunks: List[bytes] = []
    while True:
        raw = proc.stdout.readline()
        if not raw:
            break
        chunks.append(raw)
    proc.stdout.close()
    rc = proc.wait()
    return StepResult(name or os.path.basename(cmd[0]), cmd, rc,
                      decode(b"".join(chunks)), time.time() - t0)


def tail(text: str, n: int = 12) -> List[str]:
    """取输出尾部 n 行（用于失败诊断）。"""
    lines = text.split("\n")
    while lines and not lines[-1].strip():
        lines.pop()
    return lines[-n:]


def signature_lines(text: str, sigs: Sequence[str], n: int = 4) -> List[str]:
    """挑出含消毒器特征串的行（最多 n 行）——阳性对照的证据行。"""
    out = []
    for line in text.split("\n"):
        if any(s in line for s in sigs):
            out.append(line.rstrip())
            if len(out) >= n:
                break
    return out


def which(name: str) -> Optional[str]:
    """在 PATH 上找可执行文件（找不到返回 None）。"""
    return shutil.which(name)


def work_tmp_dir(root: str) -> str:
    """临时目录：**不落 /tmp**（共享 tmpfs，见 26 篇 A-037 的实测事故）。

    优先用 TMPDIR；TMPDIR 缺失或指向 /tmp 时退回仓内 build/wave/tmp（大盘）。
    """
    cand = os.environ.get("TMPDIR", "")
    if cand:
        cand_abs = os.path.abspath(cand)
        if cand_abs != "/tmp" and os.path.isdir(cand_abs):
            return cand_abs
    return os.path.join(root, "build", "wave", "tmp")


# ── 判定基元（主流程与判据自测**共用同一批实现**）──────────────────────────

def decide_verdict(statuses: Sequence[str]) -> int:
    """逐构型状态 -> 整件门禁的退出码（0/1/2）。

    规则：**FAIL 优先**（有构型跑挂就是红）；没有 FAIL 但有 SKIPPED ⇒ 2（未跑，
    不等于通过）；全 PASS ⇒ 0。**一个构型都没跑** ⇒ 2（绝不当成通过）。
    """
    if not statuses:
        return EXIT_SKIP
    if ST_FAIL in statuses:
        return EXIT_FAIL
    if ST_SKIP in statuses:
        return EXIT_SKIP
    return EXIT_PASS


def compile_flag_stats(entries: Sequence[dict], expected_flag: str
                       ) -> Tuple[int, int, List[str]]:
    """旗串侧自证：编译条目里带期望消毒器旗的有多少。

    返回 (编译条目总数, 带旗条目数, 缺旗条目样例)。
    """
    total = 0
    flagged = 0
    missing: List[str] = []
    for entry in entries:
        path = str(entry.get("file", ""))
        if not RE_CPP_ENTRY.search(path):
            continue
        total += 1
        command = entry.get("command")
        if not command:
            command = " ".join(str(a) for a in (entry.get("arguments") or []))
        if expected_flag in command:
            flagged += 1
        elif len(missing) < 5:
            missing.append(path)
    return total, flagged, missing


def scan_binary_markers(path: str, markers: Sequence[str]) -> Tuple[List[str], List[str]]:
    """产物侧自证：按**字节**扫描二进制里的特征标记。

    ⚠ 产物是二进制：不能按文本 grep（行边界/编码都不成立）⇒ 按字节串匹配。
    返回 (命中列表, 未命中列表)。
    """
    if not os.path.isfile(path):
        return [], list(markers)
    needles = [(m, m.encode("utf-8", "replace")) for m in markers]
    if not needles:
        return [], []
    overlap = max(len(n) for _m, n in needles)
    found = set()
    prev = b""
    try:
        with open(path, "rb") as fh:
            while True:
                chunk = fh.read(1 << 20)
                if not chunk:
                    break
                buf = prev + chunk
                for m, needle in needles:
                    if m not in found and needle in buf:
                        found.add(m)
                prev = buf[-overlap:]
    except OSError:
        return [], list(markers)
    hits = [m for m, _n in needles if m in found]
    missing = [m for m, _n in needles if m not in found]
    return hits, missing


def detect_runtime_signatures(text: str) -> List[str]:
    """文本里出现的消毒器运行时特征串（扫 ctest 日志用）。"""
    return [s for s in ALL_SIGNATURES if s in text]


def classify_instrument(rc: int, output: str, sample: str) -> str:
    """量具自检的结局判定。

    OK = 样例被消毒器抓住（**仪器可用**）；UNAVAILABLE = 本机跑不动这个消毒器
    （⇒ 该构型 SKIPPED，写明原因）；BROKEN = 样例跑完了却没人报错
    （⇒ 仪器坏了，**必须判红**，绝不能当成"没抓到错"）。

    ⚠ **UNAVAILABLE 必须先判**：TSan 跑不动时的原文是
    "FATAL: ThreadSanitizer: unexpected memory mapping" ⇒ 它**含**特征串
    "ThreadSanitizer" ⇒ 若先判特征串，会把"跑不动"误读成"抓到了错"⇒ 假绿。
    凡是"仪器起不来"的原文都不含任何真正的错误报告特征 ⇒ 先判它是安全的。
    """
    if any(m in output for m in UNAVAILABLE_MARKERS):
        return INSTR_UNAVAILABLE
    sigs = SAN_SIGNATURES.get(sample, ())
    if any(s in output for s in sigs):
        return INSTR_OK
    return INSTR_BROKEN


def preset_binary_dirs(root: str) -> List[str]:
    """CMakePresets.json 里全部 configurePresets 的 binaryDir（构建目录口径的真值源）。"""
    raw = xmfs.read_text_or_none(os.path.join(root, "CMakePresets.json"))
    if raw is None:
        return []
    try:
        data = json.loads(raw)
    except ValueError:
        return []
    src = os.path.abspath(root)
    out: List[str] = []
    for preset in data.get("configurePresets", []):
        bdir = preset.get("binaryDir")
        if not bdir:
            continue
        bdir = str(bdir).replace("${sourceDir}", src)
        out.append(os.path.normpath(os.path.abspath(bdir)))
    return out


def find_dir_conflicts(build_dirs: Sequence[str], preset_dirs: Sequence[str]
                       ) -> List[str]:
    """构建目录与预设目录撞名的清单（撞名 = 会踩别人的构建目录 ⇒ 判红）。"""
    out: List[str] = []
    for mine in build_dirs:
        mine_abs = os.path.normcase(os.path.abspath(mine))
        for theirs in preset_dirs:
            if mine_abs == os.path.normcase(os.path.abspath(theirs)):
                out.append("%s 与预设目录 %s 撞名" % (mine, theirs))
    return out


def read_cmake_cache(path: str) -> Dict[str, str]:
    """读 CMakeCache.txt 的键值。

    ⚠ **键名带类型后缀**（`XM_SANITIZE:STRING=address`、`CMAKE_HOME_DIRECTORY:INTERNAL=...`）
    ⇒ 必须把 `:TYPE` 去掉再存，否则按裸键名查会**全部查不到**（读数变成空值 ⇒
    判据变成"永远不一致"的假红）。
    """
    out: Dict[str, str] = {}
    if not os.path.isfile(path):
        return out
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line or line.startswith("//") or line.startswith("#"):
                    continue
                if "=" not in line:
                    continue
                key, _sep, value = line.partition("=")
                key = key.strip()
                if ":" in key:
                    key = key.split(":", 1)[0]
                out[key] = value.strip()
    except OSError:
        return out
    return out


def check_cache(cache: Dict[str, str], build_dir: str, iso_dir: str,
                expected_value: str) -> List[str]:
    """CMakeCache 校验：构建目录口径 + 消毒器取值。

    写错目录口径的典型症状是"configure 报 OK、随后 build 报 *not a CMake build
    directory*" ⇒ 必须强制校验缓存确实落在我指定的目录里。
    """
    problems: List[str] = []
    if not cache:
        return ["CMakeCache.txt 不存在或读不出"]
    home = cache.get("CMAKE_HOME_DIRECTORY", "")
    if os.path.normpath(home) != os.path.normpath(iso_dir):
        problems.append("CMAKE_HOME_DIRECTORY = %s，与隔离副本 %s 不一致"
                        % (home, iso_dir))
    cachedir = cache.get("CMAKE_CACHEFILE_DIR", "")
    if cachedir and os.path.normpath(cachedir) != os.path.normpath(build_dir):
        problems.append("CMAKE_CACHEFILE_DIR = %s，与本构型的构建目录 %s 不一致"
                        % (cachedir, build_dir))
    got = cache.get("XM_SANITIZE", "")
    if got != expected_value:
        problems.append("XM_SANITIZE = %r，不是预期的 %r" % (got, expected_value))
    return problems


def extract_json(text: str) -> Optional[dict]:
    """从可能夹带前置行的输出里取出第一个 JSON 对象。

    用 raw_decode 而不是 json.loads：loads 遇到 JSON 之后的任何多余数据就抛异常
    （ctest 的输出后面若跟了一行别的东西，整条判据就会崩）。
    """
    idx = text.find("{")
    if idx < 0:
        return None
    try:
        data, _end = json.JSONDecoder().raw_decode(text[idx:])
    except ValueError:
        return None
    return data if isinstance(data, dict) else None


# ── 隔离副本（git archive HEAD）──────────────────────────────────────────────

def export_head_snapshot(root: str, dest: str, tmp_dir: str) -> Tuple[str, str]:
    """把 HEAD 导出成隔离副本。返回 (commit sha, 错误信息)。

    为什么用 git archive 而不是拷工作树：共享工作树里有六名组员的**在途**产物
    ⇒ 测试可执行会链接半成品 ⇒ 读数不是"本仓的读数"。HEAD = 已入库状态，
    也是 CI 检出的那一份。
    """
    sha_res = run_cmd(["git", "-C", root, "rev-parse", "HEAD"], name="git rev-parse")
    if sha_res.rc != 0:
        return "", "git rev-parse 失败 (rc=%d): %s" % (sha_res.rc,
                                                      " / ".join(tail(sha_res.output, 3)))
    sha = sha_res.output.strip()
    tar_path = os.path.join(tmp_dir, "xmath_gate_head.tar")
    arc = run_cmd(["git", "-C", root, "archive", "--format=tar", "-o", tar_path, "HEAD"],
                  name="git archive")
    if arc.rc != 0:
        return sha, "git archive 失败 (rc=%d): %s" % (arc.rc,
                                                     " / ".join(tail(arc.output, 3)))
    try:
        os.makedirs(dest, exist_ok=True)
        with tarfile.open(tar_path, "r") as tf:
            try:
                tf.extractall(dest, filter="tar")
            except TypeError:                       # Python 3.11 及更早没有 filter
                tf.extractall(dest)
    except (OSError, tarfile.TarError) as exc:
        return sha, "解包 git archive 失败: %r" % (exc,)
    finally:
        try:
            os.remove(tar_path)
        except OSError:
            pass
    if not os.path.isfile(os.path.join(dest, "CMakeLists.txt")):
        return sha, "隔离副本里没有 CMakeLists.txt（导出内容不对）"
    return sha, ""


def ensure_build_dir(build_dir: str, sha: str) -> None:
    """构建目录的复用策略：commit 变了就**整个重建**，否则增量复用。

    为什么必须按 commit 判：git archive 把文件 mtime 设成**提交时间** ⇒ 若 HEAD
    在两个提交间来回走，mtime 可能**变旧** ⇒ 构建系统认为"没变" ⇒ 复用旧目标码
    ⇒ 假读数（AGENTS.md §5 记的同一类坑：保留旧 mtime ⇒ 不重编）。
    """
    state_path = os.path.join(build_dir, ".xmath-gate-state.json")
    old = None
    try:
        with open(state_path, "r", encoding="utf-8") as fh:
            old = json.load(fh).get("commit")
    except (OSError, ValueError):
        old = None
    if old != sha and os.path.isdir(build_dir):
        shutil.rmtree(build_dir, ignore_errors=True)
    os.makedirs(build_dir, exist_ok=True)


def write_state(build_dir: str, sha: str) -> None:
    """记录本次构建对应的 commit（供下次决定要不要整个重建）。"""
    try:
        with open(os.path.join(build_dir, ".xmath-gate-state.json"), "w",
                  encoding="utf-8") as fh:
            json.dump({"commit": sha}, fh)
    except OSError:
        pass


# ── 量具自检（阳性对照 + 阴性对照）──────────────────────────────────────────

class InstrResult(NamedTuple):
    """量具自检的结论。"""

    verdict: str                   # OK / BROKEN / UNAVAILABLE
    detail: str                    # 一句话结论
    evidence: List[str]            # 证据行（阳性对照的实测输出）
    negative_ok: bool              # 阴性对照是否安静通过


def compile_sample(compiler: str, src: str, exe: str, flags: Sequence[str],
                   extra: Sequence[str] = ()) -> StepResult:
    """编译一个样例程序（-w 关警告：样例是一次性产物，警告归门禁 G1 管）。"""
    argv = [compiler, "-std=c++20", "-w", "-g"]
    argv += list(flags)
    argv += list(extra)
    argv += ["-o", exe, src]
    return run_cmd(argv, name="编译样例")


def instrument_check(cfg: SanConfig, compiler: str, work_dir: str,
                      env: Dict[str, str]) -> InstrResult:
    """量具自检：阳性对照（必然触发）+ 阴性对照（必须安静）。

    这一步是"量具自检"：证明**这台机器上的消毒器确实会抓错**，本门禁才有资格
    说"它没抓到错"。
    """
    pos_src = os.path.join(work_dir, "pos_%s.cpp" % cfg.name)
    pos_exe = os.path.join(work_dir, "pos_%s" % cfg.name)
    neg_src = os.path.join(work_dir, "neg_%s.cpp" % cfg.name)
    neg_exe = os.path.join(work_dir, "neg_%s" % cfg.name)
    with open(pos_src, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(POSITIVE_SAMPLE[cfg.sample])
    with open(neg_src, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(NEGATIVE_SAMPLE)

    extra = ["-pthread"] if cfg.sample == "race" else []
    pos_build = compile_sample(compiler, pos_src, pos_exe, cfg.sample_flags, extra)
    if pos_build.rc != 0:
        verdict = classify_instrument(pos_build.rc, pos_build.output, cfg.sample)
        return InstrResult(verdict, "阳性对照样例**编译失败**（仪器无法验证）",
                            tail(pos_build.output, 4), False)
    pos_run = run_cmd([pos_exe], cwd=work_dir, env=env, name="运行阳性样例")
    verdict = classify_instrument(pos_run.rc, pos_run.output, cfg.sample)
    sigs = SAN_SIGNATURES.get(cfg.sample, ())
    evidence = signature_lines(pos_run.output, sigs, 4)

    neg_build = compile_sample(compiler, neg_src, neg_exe, cfg.sample_flags, extra)
    neg_ok = False
    if neg_build.rc == 0:
        neg_run = run_cmd([neg_exe], cwd=work_dir, env=env, name="运行阴性样例")
        neg_ok = (neg_run.rc == 0
                  and not detect_runtime_signatures(neg_run.output))
    if verdict == INSTR_OK:
        detail = "消毒器确实会抓错（本机量具可用）"
    elif verdict == INSTR_UNAVAILABLE:
        detail = "本机跑不动该消毒器（仪器无法验证）"
    else:
        detail = "样例跑完了却**没人报错** → 仪器坏了 → 不得据此说『没抓到错』"
    return InstrResult(verdict, detail, evidence, neg_ok)


# ── 单个构型的完整流程 ──────────────────────────────────────────────────────

class ConfigResult(NamedTuple):
    """一个构型的结论。"""

    name: str
    status: str
    reasons: List[str]
    lines: List[str]


def sanitizer_env(cfg: SanConfig) -> Dict[str, str]:
    """构型的消毒器环境变量（显式写出来，避免"默认值因机器而异"）。"""
    env = dict(os.environ)
    if cfg.name == "address":
        env["ASAN_OPTIONS"] = "detect_leaks=1:exitcode=1:print_stacktrace=1"
    elif cfg.name == "undefined":
        env["UBSAN_OPTIONS"] = "print_stacktrace=1:halt_on_error=1"
    elif cfg.name == "thread":
        env["TSAN_OPTIONS"] = "halt_on_error=1:exitcode=66"
    return env


def find_executable(build_dir: str, name: str) -> Optional[str]:
    """在构建目录里找名为 name 的可执行文件（ctest 的 JSON 不含命令行时兜底用）。"""
    for candidate in (os.path.join(build_dir, "tests", name),
                      os.path.join(build_dir, name)):
        if os.path.isfile(candidate):
            return candidate
    for dirpath, dirs, files in os.walk(build_dir):
        dirs.sort()
        for fname in sorted(files):
            if fname == name or fname == name + ".exe":
                return os.path.join(dirpath, fname)
    return None


def ctest_targets(ctest: str, cmake: str, build_dir: str) -> Tuple[List[str], List[str]]:
    """从 ctest 的 JSON 清单里取出**要构建的可执行目标**（不构建 bench）。

    ⚠ CMake 4.x 的 `ctest --show-only=json-v1` **不含 command 字段** ⇒ 可执行
    路径由测试的 WORKING_DIRECTORY 属性 + 测试名推出（add_test(NAME x COMMAND x)
    的可执行就在该工作目录里）。
    """
    res = run_cmd([ctest, "--show-only=json-v1"], cwd=build_dir, name="ctest --show-only")
    targets: List[str] = []
    exes: List[str] = []
    if res.rc == 0:
        data = extract_json(res.output)
        if data:
            for test in data.get("tests", []):
                name = str(test.get("name", ""))
                if not name:
                    continue
                workdir = build_dir
                for prop in test.get("properties", []) or []:
                    if prop.get("name") == "WORKING_DIRECTORY":
                        workdir = str(prop.get("value", build_dir))
                exe = find_executable(build_dir, name)
                if exe is None:
                    exe = os.path.join(workdir, name)
                target = os.path.basename(exe)
                if target.lower().endswith(".exe"):
                    target = target[:-4]
                if target and target not in targets:
                    targets.append(target)
                    exes.append(exe)
    if not targets:
        # ctest 的 JSON 不可用时的兜底：用构建系统自己列出的目标名来挑，
        # **不得**硬编一个不存在的目标（不存在的目标 ⇒ --target 直接失败）。
        available = build_system_targets(cmake, build_dir)
        targets = [t for t in KNOWN_TEST_TARGETS
                   if not available or t in available]
        exes = [find_executable(build_dir, t) or os.path.join(build_dir, "tests", t)
                for t in targets]
    return targets, exes


def build_system_targets(cmake: str, build_dir: str) -> Set[str]:
    """问构建系统"有哪些目标"（`--target help`）⇒ 避免硬编不存在的目标名。"""
    res = run_cmd([cmake, "--build", build_dir, "--target", "help"],
                  cwd=build_dir, name="cmake --build --target help")
    out: Set[str] = set()
    for line in res.output.split("\n"):
        line = line.strip()
        if not line or line.endswith(":") or " " in line:
            continue
        if line.startswith("-"):
            continue
        out.add(line)
    return out


def parse_ctest_project(output: str) -> str:
    """从 ctest 输出里取 "Test project <路径>"。

    ⚠ ctest 的首行是 `Test project /path/to/build`，**中间没有冒号** ⇒ 不能按
    ":" 切（切了会 IndexError ⇒ 门禁自己崩掉 ⇒ 读数全丢）。
    """
    for line in output.split("\n"):
        stripped = line.strip()
        if stripped.startswith("Test project "):
            return stripped[len("Test project "):].strip()
    return ""


def run_config(cfg: SanConfig, ctx: "Context") -> ConfigResult:
    """跑完一个消毒器构型：configure -> 旗串自证 -> 量具自检 -> 构建 -> ctest。"""
    lines: List[str] = []
    reasons: List[str] = []
    build_dir = os.path.join(ctx.build_root, "%s%s" % (BUILD_PREFIX, cfg.name))
    work_dir = os.path.join(ctx.tmp_dir, "cfg-%s" % cfg.name)
    os.makedirs(work_dir, exist_ok=True)
    env = sanitizer_env(cfg)

    def bail(new_status: str, reason: str) -> ConfigResult:
        reasons.append(reason)
        lines.append("  构型结论: %s（%s）" % (new_status, reason))
        return ConfigResult(cfg.name, new_status, reasons, lines)

    # ── ① configure ────────────────────────────────────────────────────────
    ensure_build_dir(build_dir, ctx.sha)
    cmake_argv = [ctx.cmake, "-S", ctx.iso, "-B", build_dir,
                  "-DXM_SANITIZE=%s" % cfg.value,
                  "-DCMAKE_BUILD_TYPE=Dev",
                  "-DXM_BUILD_BENCH=OFF",
                  "-DXM_WITH_GTEST=OFF",
                  "-DXM_WERROR=ON",
                  "-DCMAKE_EXPORT_COMPILE_COMMANDS=ON"]
    if ctx.ninja:
        cmake_argv = [ctx.cmake, "-G", "Ninja"] + cmake_argv[1:]
    lines.append("  configure: %s" % " ".join(cmake_argv))
    cfg_res = run_cmd(cmake_argv, name="cmake configure")
    lines.append("  configure: rc=%d（用时 %.1fs）" % (cfg_res.rc, cfg_res.seconds))
    if cfg_res.rc != 0:
        for line in tail(cfg_res.output, 6):
            lines.append("    | %s" % line)
        unavailable = any(m in cfg_res.output for m in UNAVAILABLE_MARKERS)
        if unavailable:
            return bail(ST_SKIP, "本机构型 %s 不可用（configure 报消毒器不可用）" % cfg.value)
        return bail(ST_FAIL, "configure 失败 (rc=%d)" % cfg_res.rc)
    write_state(build_dir, ctx.sha)

    # ── ② 构建目录口径校验（CMakeCache 必须落在我指定的目录里）────────────
    cache = read_cmake_cache(os.path.join(build_dir, "CMakeCache.txt"))
    problems = check_cache(cache, build_dir, ctx.iso, cfg.value)
    if problems:
        for p in problems:
            lines.append("  构建目录校验: %s" % p)
        return bail(ST_FAIL, "构建目录口径校验失败")
    lines.append("  构建目录校验: CMakeCache.txt 落在 %s；CMAKE_HOME_DIRECTORY 与隔离副本一致；"
                 "XM_SANITIZE=%s" % (os.path.basename(build_dir), cfg.value))

    # ── ③ 旗串落地自证（旗串侧）────────────────────────────────────────────
    cc_path = os.path.join(build_dir, "compile_commands.json")
    raw_cc = xmfs.read_text_or_none(cc_path)
    entries: List[dict] = []
    if raw_cc is not None:
        try:
            parsed = json.loads(raw_cc)
            entries = parsed if isinstance(parsed, list) else []
        except ValueError:
            entries = []
    if not entries:
        return bail(ST_FAIL, "读不到 compile_commands.json（旗串落地无法自证）")
    total, flagged, missing = compile_flag_stats(entries, cfg.flag)
    lines.append("  旗串落地自证（旗串侧）: compile_commands.json 共 %d 条编译条目，"
                 "%d 条含 %s，%d 条缺" % (total, flagged, cfg.flag, total - flagged))
    if total == 0 or flagged != total:
        for m in missing:
            lines.append("    缺旗条目: %s" % m)
        return bail(ST_FAIL, "旗串落地自证失败（旗串侧）")

    # ── ④ 量具自检（阳性对照 + 阴性对照）──────────────────────────────────
    compiler = cache.get("CMAKE_CXX_COMPILER", "") or ctx.compiler
    if not compiler:
        return bail(ST_FAIL, "取不到 C++ 编译器（量具自检无法进行）")
    instr = instrument_check(cfg, compiler, work_dir, env)
    lines.append("  量具自检（阳性对照）: 样例 = %s；%s" % (cfg.sample, instr.detail))
    for line in instr.evidence:
        lines.append("    | %s" % line)
    if instr.verdict == INSTR_UNAVAILABLE:
        return bail(ST_SKIP, "本机构型 %s 跑不动（消毒器运行时不可用）" % cfg.value)
    if instr.verdict != INSTR_OK:
        return bail(ST_FAIL, "量具自检失败（消毒器抓不到已知错误 → 不得据此报通过）")
    if not instr.negative_ok:
        return bail(ST_FAIL, "阴性对照失败（无运行时错误的样例没安静通过 → 仪器在乱报）")
    lines.append("  量具自检（阴性对照）: 无运行时错误的样例安静通过（rc=0、无特征串）")

    # ── ⑤ 构建（只构建 ctest 需要的可执行目标）──────────────────────────
    targets, exes = ctest_targets(ctx.ctest, ctx.cmake, build_dir)
    if not targets:
        targets = ["xmath_tests"]
        exes = []
    build_argv = [ctx.cmake, "--build", build_dir, "--target"] + targets + \
                 ["--parallel", str(ctx.jobs)]
    lines.append("  build: 目标 = %s" % " ".join(targets))
    build_res = run_cmd(build_argv, name="cmake --build")
    lines.append("  build: rc=%d（用时 %.1fs）" % (build_res.rc, build_res.seconds))
    if build_res.rc != 0:
        for line in tail(build_res.output, 8):
            lines.append("    | %s" % line)
        unavailable = any(m in build_res.output for m in UNAVAILABLE_MARKERS)
        if unavailable:
            return bail(ST_SKIP, "本机构型 %s 不可用（链接期报消毒器不可用）" % cfg.value)
        return bail(ST_FAIL, "构建失败 (rc=%d)" % build_res.rc)

    # ── ⑥ 旗串落地自证（产物侧）────────────────────────────────────────────
    scan_paths = list(exes)
    if not scan_paths:
        guess = os.path.join(build_dir, "tests", "xmath_tests")
        scan_paths = [guess] if os.path.isfile(guess) else []
    missing_files = [p for p in scan_paths if not os.path.isfile(p)]
    present = [p for p in scan_paths if os.path.isfile(p)]
    hit_count = 0
    hit_detail: List[str] = []
    for path in present:
        hits, missing_m = scan_binary_markers(path, cfg.markers)
        if hits:
            hit_count += 1
            hit_detail.append("%s -> 命中 %s" % (os.path.basename(path), ",".join(hits)))
        else:
            hit_detail.append("%s -> 未命中（缺 %s）" % (os.path.basename(path),
                                                        ",".join(missing_m)))
    if not scan_paths:
        return bail(ST_FAIL, "找不到测试可执行文件（产物侧自证无法进行）")
    lines.append("  旗串落地自证（产物侧）: %d 个测试可执行，%d 个含消毒器运行时特征符号"
                 % (len(scan_paths), hit_count))
    for line in hit_detail:
        lines.append("    | %s" % line)
    if missing_files:
        for path in missing_files:
            lines.append("    | 缺可执行文件: %s" % path)
        return bail(ST_FAIL, "产物侧自证失败：%d 个测试可执行没构建出来" % len(missing_files))
    if hit_count != len(scan_paths):
        return bail(ST_FAIL, "旗串落地自证失败（产物侧：有可执行里没有消毒器运行时）")

    # ── ⑦ ctest ───────────────────────────────────────────────────────────
    test_res = run_cmd([ctx.ctest, "--output-on-failure"], cwd=build_dir, env=env,
                       name="ctest")
    lines.append("  ctest: rc=%d（用时 %.1fs）" % (test_res.rc, test_res.seconds))
    summary = ""
    for line in test_res.output.split("\n"):
        if "tests passed" in line or "tests failed" in line:
            summary = line.strip()
    if summary:
        lines.append("    %s" % summary)
    # ctest 跑的必须是**我指定的构建目录**（否则读数不是本构型的读数）。
    project = parse_ctest_project(test_res.output)
    if project:
        lines.append("    ctest 工作目录: %s" % project)
        if os.path.normpath(project) != os.path.normpath(build_dir):
            return bail(ST_FAIL, "ctest 跑的不是本构型的构建目录（%s）" % project)
    sigs = detect_runtime_signatures(test_res.output)
    lines.append("  ctest 输出里的消毒器运行时特征串: %d 处%s"
                 % (len(sigs), ("（%s）" % ",".join(sigs)) if sigs else ""))
    if sigs:
        for line in signature_lines(test_res.output, sigs, 4):
            lines.append("    | %s" % line)
        return bail(ST_FAIL, "ctest 输出里出现消毒器运行时错误")
    if test_res.rc != 0:
        suites = failed_suites(test_res.output)
        pend = pending_slots(test_res.output)
        lines.append("  ctest 失败套件（%d 个）: %s"
                     % (len(suites), "、".join(suites) if suites else "（未解析出套件名）"))
        for p in pend:
            lines.append("    | %s" % p)
        if suites and len(pend) >= len(suites):
            lines.append("    | ⇒ 全部失败套件都是负责人预登记的**占位桩**（[PENDING]）："
                         "**不是消毒器异常**；但测试套件**不是全绿** ⇒ 本门禁仍判红"
                         "（全绿是本门禁的判据之一）")
        for line in tail(test_res.output, 6):
            lines.append("    | %s" % line)
        return bail(ST_FAIL, "ctest 失败 (rc=%d)：%d 个套件红" % (test_res.rc, len(suites)))

    lines.append("  构型结论: %s" % ST_PASS)
    return ConfigResult(cfg.name, ST_PASS, reasons, lines)


# ── 上下文 ──────────────────────────────────────────────────────────────────

class Context(NamedTuple):
    """一次门禁运行的全部外部依赖与路径。"""

    root: str
    iso: str
    build_root: str
    tmp_dir: str
    sha: str
    cmake: str
    ctest: str
    compiler: str
    ninja: bool
    jobs: int


# ── 判据自测（阳性 / 阴性对照，全部在临时目录上做）──────────────────────────

def expect(cond: bool, msg: str, results: List[Tuple[str, str]]) -> None:
    """自测断言：失败记进 results（不抛异常 ⇒ 一次跑完所有用例）。"""
    results.append(("PASS" if cond else "FAIL", msg))


def selftest(root: str) -> int:
    """判据自测：跑的是**主流程用的同一批判定函数**，不复制第二份实现。

    覆盖：① 退出码映射（0/1/2/3 四种结局互斥）；② 旗串落地自证（旗串侧 +
    产物侧）；③ 量具自检三态（OK / BROKEN / UNAVAILAILABLE）；④ ctest 日志里的
    运行时特征串识别；⑤ 构建目录与预设目录撞名；⑥ 端到端阳性对照（真编译、
    真触发）与阴性对照（无错程序必须安静）。
    """
    results: List[Tuple[str, str]] = []
    tmp_dir = work_tmp_dir(root)
    os.makedirs(tmp_dir, exist_ok=True)
    work = tempfile.mkdtemp(prefix="asan_gate_selftest_", dir=tmp_dir)
    try:
        # ── S1 退出码映射 ──────────────────────────────────────────────────
        expect(decide_verdict([ST_PASS, ST_PASS, ST_PASS]) == EXIT_PASS,
               "S1：三构型全绿 => 0", results)
        expect(decide_verdict([ST_PASS, ST_FAIL, ST_PASS]) == EXIT_FAIL,
               "S1：有构型判红 => 1", results)
        expect(decide_verdict([ST_PASS, ST_SKIP, ST_PASS]) == EXIT_SKIP,
               "S1：有构型未跑 => 2（不等于通过）", results)
        expect(decide_verdict([]) == EXIT_SKIP,
               "S1：一个构型都没跑 => 2（绝不当成通过）", results)
        expect(decide_verdict([ST_FAIL, ST_SKIP]) == EXIT_FAIL,
               "S1：判红优先于未跑 => 1", results)
        expect(decide_verdict([ST_PASS, ST_PASS, ST_PASS]) != EXIT_SKIP,
               "S1：全绿与未跑可分", results)

        # ── S2 旗串侧自证 ──────────────────────────────────────────────────
        good = [{"file": "a.cpp", "command": "g++ -fsanitize=address -c a.cpp"},
                {"file": "b.cpp", "command": "g++ -fsanitize=address -c b.cpp"}]
        expect(compile_flag_stats(good, "-fsanitize=address") == (2, 2, []),
               "S2：全部编译条目带旗 => 通过", results)
        bad = [{"file": "a.cpp", "command": "g++ -fsanitize=address -c a.cpp"},
               {"file": "b.cpp", "command": "g++ -c b.cpp"}]
        total, flagged, missing = compile_flag_stats(bad, "-fsanitize=address")
        expect(total == 2 and flagged == 1 and len(missing) == 1,
               "S2：有条目缺旗 => 被抓出来", results)
        expect(compile_flag_stats([], "-fsanitize=address")[0] == 0,
               "S2：扫描面为空 => 条目数 0（不得当成通过）", results)

        # ── S3 产物侧自证（按字节扫二进制）────────────────────────────────
        fake_ok = os.path.join(work, "fake_ok.bin")
        fake_bad = os.path.join(work, "fake_bad.bin")
        with open(fake_ok, "wb") as fh:
            fh.write(b"\x7fELF" + b"\x00" * 16 + b"__asan_init\x00" + b"\x00" * 16)
        with open(fake_bad, "wb") as fh:
            fh.write(b"\x7fELF" + b"\x00" * 64)
        hits, missing_m = scan_binary_markers(fake_ok, ("__asan_init", "libasan.so"))
        expect(hits == ["__asan_init"] and missing_m == ["libasan.so"],
               "S3：含特征符号的产物 => 命中", results)
        hits2, missing2 = scan_binary_markers(fake_bad, ("__asan_init", "libasan.so"))
        expect(hits2 == [] and len(missing2) == 2,
               "S3：不含特征符号的产物 => 抓出来（否则是假绿）", results)
        expect(scan_binary_markers(os.path.join(work, "no_such.bin"),
                                    ("__asan_init",))[0] == [],
               "S3：产物不存在 => 不得当成命中", results)

        # ── S4 量具自检三态 ────────────────────────────────────────────────
        expect(classify_instrument(1, "ERROR: AddressSanitizer: heap-buffer-overflow",
                                    "oob") == INSTR_OK,
               "S4：消毒器报了错 => OK（仪器可用）", results)
        expect(classify_instrument(0, "all good", "oob") == INSTR_BROKEN,
               "S4：样例跑完却没人报错 => BROKEN（仪器坏了，必须判红）", results)
        expect(classify_instrument(1, "FATAL: ThreadSanitizer: unexpected memory mapping",
                                    "race") == INSTR_UNAVAILABLE,
               "S4：消毒器跑不动 => UNAVAILABLE（判 SKIPPED，不当成通过）", results)
        expect(classify_instrument(1, "ERROR: ThreadSanitizer: unexpected memory mapping",
                                    "race") == INSTR_UNAVAILABLE,
               "S4：消毒器起不来的原文含特征串，仍必须判 UNAVAILABLE（不得误读成抓到错）",
               results)
        expect(classify_instrument(1, "runtime error: signed integer overflow",
                                    "overflow") == INSTR_OK,
               "S4：UBSan 的 runtime error => OK", results)

        # ── S5 ctest 日志里的运行时特征串 ──────────────────────────────────
        expect(detect_runtime_signatures("==1==ERROR: AddressSanitizer: heap-buffer-overflow")
               != [], "S5：ctest 日志里的 ASan 报错必须被抓出来", results)
        expect(detect_runtime_signatures("100% tests passed, 0 tests failed out of 5") == [],
               "S5：干净的 ctest 日志不得误报", results)
        expect(detect_runtime_signatures("tests/Unit/Foo.cpp: runtime error: ...")
               != [], "S5：UBSan 的 runtime error 必须被抓出来", results)
        expect(parse_ctest_project("Test project /mnt/e/XMath/build/gate-address\n"
                                   "    Start 1: xmath_tests\n") == "/mnt/e/XMath/build/gate-address",
               "S5：ctest 的 'Test project <路径>' 行必须能解析（该行**没有冒号**）",
               results)
        expect(parse_ctest_project("") == "",
               "S5：没有该行时返回空串（不得崩）", results)
        sample_out = ("Headers: asserts=58 failed=0\n"
                      "Headers PASS 0.0\n"
                      "[PENDING] R7-WA 槽位未交付：TestNumberTheoryPoly（占位桩）\n"
                      "NumberTheoryPoly     FAIL            0.0\n"
                      "CoreLayout           PASS            0.0\n")
        expect(failed_suites(sample_out) == ["NumberTheoryPoly"],
               "S5：失败套件名必须能解析出来（判红要指出**谁**红了）", results)
        expect(len(pending_slots(sample_out)) == 1,
               "S5：[PENDING] 占位桩标记必须能单独取出（不得与真失败混淆）", results)
        expect(failed_suites("") == [] and pending_slots("") == [],
               "S5：空输出不得崩、不得凭空造出失败套件", results)

        # ── S6 构建目录撞名 ────────────────────────────────────────────────
        conflicts = find_dir_conflicts([os.path.join(root, "build", "dev")],
                                       [os.path.join(root, "build", "dev")])
        expect(len(conflicts) == 1,
               "S6：构建目录与预设目录撞名 => 抓出来（不得占用别人的构建目录）", results)
        expect(find_dir_conflicts([os.path.join(root, "build", "gate-asan")],
                                  [os.path.join(root, "build", "dev")]) == [],
               "S6：独占构建目录 => 无冲突", results)

        # ── S7 CMakeCache 解析与校验（键名带 :TYPE 后缀）────────────────────
        cache_path = os.path.join(work, "CMakeCache.txt")
        with open(cache_path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("// comment\n")
            fh.write("# comment\n")
            fh.write("XM_SANITIZE:STRING=address\n")
            fh.write("CMAKE_HOME_DIRECTORY:INTERNAL=/iso\n")
            fh.write("CMAKE_CACHEFILE_DIR:INTERNAL=/bld\n")
            fh.write("CMAKE_CXX_COMPILER:FILEPATH=/usr/bin/c++\n")
        cache = read_cmake_cache(cache_path)
        expect(cache.get("XM_SANITIZE") == "address",
               "S7：CMakeCache 的键名带 :TYPE 后缀，必须剥掉才查得到", results)
        expect(cache.get("CMAKE_HOME_DIRECTORY") == "/iso",
               "S7：CMAKE_HOME_DIRECTORY 必须能被裸键名查到", results)
        expect(cache.get("CMAKE_CXX_COMPILER") == "/usr/bin/c++",
               "S7：编译器路径必须能被裸键名查到", results)
        expect(check_cache(cache, "/bld", "/iso", "address") == [],
               "S7：口径与取值都对 ⇒ 校验通过", results)
        expect(check_cache(cache, "/bld", "/iso", "thread") != [],
               "S7：消毒器取值不符 ⇒ 必须被校验抓出来", results)
        expect(check_cache(cache, "/other", "/iso", "address") != [],
               "S7：缓存落在别的目录 ⇒ 必须被校验抓出来（写错目录口径的典型症状）",
               results)
        expect(check_cache({}, "/bld", "/iso", "address") != [],
               "S7：读不到缓存 ⇒ 必须判红（不得当成通过）", results)

        # ── S8 端到端阳性对照 + 阴性对照（真编译、真运行）──────────────────
        compiler = None
        for name in ("c++", "g++", "clang++"):
            found = which(name)
            if found:
                compiler = found
                break
        if not compiler:
            results.append(("SKIP", "S8：本机找不到 C++ 编译器 => 端到端对照未跑"
                                  "（未跑不等于通过；主流程的量具自检会另行报告）"))
        else:
            cfg = CONFIGS[0]
            env = sanitizer_env(cfg)
            instr = instrument_check(cfg, compiler, work, env)
            expect(instr.verdict == INSTR_OK,
                   "S8：阳性对照（必然触发 ASan 的越界写）必须被抓到；实得 %s"
                   % instr.verdict, results)
            expect(bool(instr.evidence),
                   "S8：阳性对照必须留下实测证据行", results)
            expect(instr.negative_ok,
                   "S8：阴性对照（无运行时错误）必须安静通过", results)
    finally:
        shutil.rmtree(work, ignore_errors=True)

    n_fail = sum(1 for st, _m in results if st == "FAIL")
    print("── 判据自测（阳性对照 / 阴性对照，全部在临时目录上做）──")
    for st, msg in results:
        print("  [%s] %s" % (st, msg))
    print("自检结论: %d 项，其中 FAIL %d 项" % (len(results), n_fail))
    return 1 if n_fail else 0


# ── CLI ─────────────────────────────────────────────────────────────────────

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
        description="消毒器门禁（ASan / UBSan / TSan 三构型真跑 + 旗串落地自证）")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--selftest", action="store_true", help="只跑判据自测")
    ap.add_argument("--jobs", type=int, default=0, help="并行构建的作业数（默认取 CPU 数）")
    ap.add_argument("--keep", action="store_true", help="保留本次的临时目录（默认清理）")
    ap.add_argument("--cfg", action="append", default=[], metavar="NAME",
                    help="只跑指定构型（address/undefined/thread，可重复；默认三个全跑）")
    args = ap.parse_args(list(argv) if argv is not None else None)

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        sys.stderr.write("asan_gate: 仓库根不存在: %s\n" % root)
        return EXIT_USAGE
    if args.selftest:
        return selftest(root)

    # 选构型
    wanted = [c.strip() for c in args.cfg if c.strip()]
    known = {c.name for c in CONFIGS}
    unknown = [w for w in wanted if w not in known]
    if unknown:
        sys.stderr.write("asan_gate: 未知构型名: %s（已知: %s）\n"
                         % ("、".join(unknown), "、".join(sorted(known))))
        return EXIT_USAGE
    configs = [c for c in CONFIGS if not wanted or c.name in wanted]

    # ── 工具链自检（工具自身出错 ⇒ 3）────────────────────────────────────
    cmake = which("cmake")
    ctest = which("ctest")
    git = which("git")
    if not cmake or not ctest or not git:
        sys.stderr.write("asan_gate ERROR: 工具链不可用（cmake=%s ctest=%s git=%s）"
                         % (cmake, ctest, git))
        sys.stderr.write("             本门禁必须在装有 GCC/CMake 的环境里跑"
                         "（本机工具链在 WSL）\u21d2 退出码 3（工具出错，不等于通过）\n")
        return EXIT_USAGE
    compiler = which("c++") or which("g++") or which("clang++") or ""

    # ── 目录纪律：构建目录不得与 CMakePresets.json 的 binaryDir 撞名 ──────
    build_root = os.path.join(root, "build")
    iso = os.path.join(build_root, ISO_DIRNAME)
    build_dirs = [os.path.join(build_root, "%s%s" % (BUILD_PREFIX, c.name))
                  for c in configs]
    presets = preset_binary_dirs(root)
    if not presets:
        sys.stderr.write("asan_gate ERROR: 读不到 CMakePresets.json \u21d2 无法校验构建目录"
                         "口径（构建目录口径的唯一真值源缺失）\u21d2 退出码 3\n")
        return EXIT_USAGE
    conflicts = find_dir_conflicts(build_dirs + [iso], presets)
    if conflicts:
        sys.stderr.write("asan_gate ERROR: 构建目录与预设目录撞名: %s\n"
                         % "；".join(conflicts))
        return EXIT_USAGE

    tmp_root = work_tmp_dir(root)
    os.makedirs(tmp_root, exist_ok=True)
    tmp_dir = tempfile.mkdtemp(prefix="asan_gate-", dir=tmp_root)
    jobs = args.jobs if args.jobs > 0 else (os.cpu_count() or 4)

    print("asan_gate: 仓库根 %s" % root)
    print("asan_gate: 隔离副本 = git archive HEAD -> %s（共享工作树零构建）"
          % os.path.relpath(iso, root).replace("\\", "/"))
    print("asan_gate: 构建目录 = %s（独占；已校验不与 CMakePresets.json 的 binaryDir 撞名）"
          % "、".join(os.path.relpath(d, root).replace("\\", "/") for d in build_dirs))
    print("asan_gate: 临时目录 = %s（不落 /tmp 共享 tmpfs）" % tmp_dir)
    print("asan_gate: 工具链 cmake=%s ctest=%s git=%s 编译器=%s 生成器=%s 作业数=%d"
          % (cmake, ctest, git, compiler or "?", "Ninja" if which("ninja") else "默认",
             jobs))

    results: List[ConfigResult] = []
    try:
        sha, err = export_head_snapshot(root, iso, tmp_dir)
        if err:
            sys.stderr.write("asan_gate ERROR: 隔离副本导出失败: %s\n" % err)
            return EXIT_USAGE
        print("asan_gate: 隔离副本 commit = %s" % sha[:12])
        n_files = sum(len(files) for _r, _d, files in os.walk(iso))
        print("asan_gate: 隔离副本文件数 = %d（git archive HEAD 的展开结果；"
              "工作树的未提交改动不在测量面内）" % n_files)
        ctx = Context(root=root, iso=iso, build_root=build_root, tmp_dir=tmp_dir,
                      sha=sha, cmake=cmake, ctest=ctest, compiler=compiler,
                      ninja=bool(which("ninja")), jobs=jobs)
        for i, cfg in enumerate(configs, 1):
            print("")
            print("=== 构型 %d/%d: %s（%s，XM_SANITIZE=%s）==="
                  % (i, len(configs), cfg.name, cfg.label, cfg.value))
            res = run_config(cfg, ctx)
            for line in res.lines:
                print(line)
            results.append(res)
    except Exception as exc:                        # pragma: no cover - 工具自身异常
        import traceback
        sys.stderr.write("asan_gate ERROR: 内部异常: %r（工具出错 ⇒ 退出码 3，"
                         "不等于通过）\n" % (exc,))
        for tl in traceback.format_exc().split("\n")[-10:]:
            sys.stderr.write("  %s\n" % tl)
        return EXIT_USAGE
    finally:
        if not args.keep:
            shutil.rmtree(tmp_dir, ignore_errors=True)

    rc = decide_verdict([r.status for r in results])
    print("")
    print("=== 汇总 ===")
    for res in results:
        note = ("；".join(res.reasons) if res.reasons else "全绿")
        print("  %-9s %s（%s）" % (res.name, res.status, note))
    if rc == EXIT_PASS:
        print("asan_gate exit=0  结论：%d 个消毒器构型全绿且旗串落地自证通过"
              % len(results))
    elif rc == EXIT_FAIL:
        print("asan_gate exit=1  结论：有构型判红（有构型跑挂 / 报了运行时错误 / 自证失败）")
    elif rc == EXIT_SKIP:
        print("asan_gate exit=2  结论：有构型未跑（SKIPPED）——未跑不等于通过")
    else:
        print("asan_gate exit=3  结论：工具自身出错")
    return rc


if __name__ == "__main__":
    sys.exit(main())
