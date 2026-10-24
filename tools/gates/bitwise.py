#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/bitwise.py
模块:   门禁 G8（位级可复现 / 一致性）
职责:   跨构型的位级可复现比对：固定输入集探针 -> 十六进制位模式 dump -> 逐字节 diff
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **本门禁证明 03 篇 §6 的承诺，不重新定义它。**
   承诺范围（03 篇 §6.1）：同一输入、同一构建配置下，同一函数在 x86-64 与 ARM64、
   Windows / Linux / macOS 上给出**逐位相同**的结果。承诺不覆盖不同构建配置之间
   （XM_FP_FAST 开/关、优化级别不同、有无 FMA 硬件），**不覆盖** long double 档。

   **为什么必须有这道门禁**：位级可复现是一条**会漂移**的承诺——编译器版本、优化
   级别、FMA 收缩、libm 实现任一变化都会动末位。承诺没有门禁就只能靠嘴说。

   **三道关键机制**（照 XK 的教训，但按 XMath 规格）：
   ① **旗串落地自证**：比对之前必须证明两份构建**真的**用了不同旗串（旗串不同 +
      目标码不同），否则"两份其实是同一份构建" => 比对恒等 => **假绿**。这正是 XK
      在消毒器与 perf 两个 job 上都栽过的坑。
   ② **探针产物落系统临时目录**，跑完清理，**仓库内零残留**。
   ③ **"缺后端"不豁免**：无 MPFR/FLINT 时用 f64 路径，同样要比对。

   **合规比对与对照是两件事**（不可混同）：
   - 合规比对 = 两个 **-ffp-contract=off**、**不同优化级别**的构型之间（-O1 vs -O3）
     => 必须**逐字节相同**；
   - 对照 = **-ffp-contract=on** 的构型（FMA 收缩会改末位）=> **本来就该不同**，
     它证明的是因果链"关掉收缩则一致、打开收缩则可能不一致"，**不是**合规判据。

   **允许差异清单**（tools/gates/bitwise-allow.txt）是**人可手工更新的版本化资产**：
   本工具对清单**只读不写**（清单自 rewrite 即假绿）。清单初始为空。
   **基线（docs/BITWISE/*.txt）则相反**：它是门禁自己的比对对象，工具**只在
   「合规比对通过」（A 与 B 逐字节一致）时**按 `--write` 写——基线缺失 ⇒ 新建；
   基线已存在且与本次构建有差异 ⇒ **重写**（"有意变更 ⇒ 重拍基线"是唯一合法
   路径）；**合规比对失败 ⇒ 拒绝写**（不把"两份构型不一致"的状态固化成基线）。

   **测量面的口径（两条，缺一不可）**：① 公共头（include/XMath/**/*.h）里**声明**的
   数值函数；② 在 src/**/*.cpp 里有**定义**的同一函数（口径与 plancheck.py 的镜像
   判据一致）。头内 inline 定义的契约谓词（如 NaN 判定）**不算**库函数——它们不是
   本仓编译出来的库目标码，而本门禁测的正是库目标码的位级可复现。形态按 03 篇
   §8.1：XmStatus 返回 + 一个 double 值出参 + 至少一个 double 入参 + 可选一个
   XmErrBound 误差界出参；形态不符者**全量列出来**（一行一个，**不截断**；
   不许静默漏测）。

   **探针编译关警告（-w）**：探针是一次性临时产物，警告归门禁 G1 管；本门禁只
   关心位模式，警告噪音会淹没报告。

   **不承诺的诚实出口**（兜底，不是今天的常态）：扫描面为空（公共头里声明的数值
   函数在 src/ 里都没有定义）=> **SKIPPED（退出码 2）**，并明写"不是通过"
   （03 篇 §6 的承诺那天还**测不到**）。**当前仓库实测**（2026-10-24）：公共头
   **105** 个、已实现数值函数 **42** 个、形态不支持 **59** 个 => 扫描面**非空**
   ⇒ 门禁走真实比对路径；这条出口只是给"测量面被清空"留的诚实兜底。

   **抗 TOCTOU（rev2）**：门禁与并行组员同时跑在同一棵树上，组员删文件会让
   "列目录 -> 读文件"之间的窗口里文件消失 => 未捕获的 FileNotFoundError =>
   **门禁崩掉**（退出码非 0、无任何报告）。故读点统一走 tools/xmfs.py 的缓存
   （**只吞 FileNotFoundError**，权限/编码错误照旧抛出），消失的文件被记进
   台账并在汇总里报出来。**测量面（公共头集合 + 定义集合）本身是集合类判据**，
   已消失的文件不进集合 ⇒ 测量面按**新集合**重新发现，不是"少一个文件所以
   少测一个还更绿"。
依赖:   Python 3.8+（仅标准库 argparse/contextlib/difflib/fnmatch/io/os/platform/
        re/shutil/struct/subprocess/sys/tempfile/zlib）+ 同仓 tools/xmfs.py（抗
        TOCTOU 读点基元，只用标准库）
导出:   CLI：bitwise.py --root <目录> [--write] [--selftest] [--keep-temp]
不变量: 1) 0 = 全部一致；1 = 出现位模式差异（或旗串落地自证失败）；2 = SKIPPED
        （无可测函数 / 找不到编译器 / 扫描面为空 / 探针构建失败）；3 = 基线缺失且
        未允许 --write（**不许静默创建基线**）；
        2) 探针源码与产物**只落系统临时目录**，仓库内零残留；
        3) 允许差异清单**只读**；基线**只写**于显式 --write，且**合规比对失败时拒绝写**
        （不把"两份构型不一致"的状态固化成基线）；且**全部校验通过后才落盘**
        （判红档里**不改**版本化资产）；
        4) 探针输入集固定（常量 + 定种子伪随机），**不使用任何系统随机源**；
        5) 列举后文件消失 => 跳过该文件并计数，**不得崩**（其它 IO 错误照旧抛出）。
线程:   单线程（离线工具）
变更:
   2026-10-20  rev1  初版（G8）：探针生成/构建/比对/基线/允许清单/自测全链路。
   2026-10-21  rev2  读点统一走 tools/xmfs.py（抗 TOCTOU：文件消失即跳过并
                  计数、不崩；测量面按新集合发现）+ 端到端自测。
   2026-10-24  rev3  复核整改：写盘移到**全部校验通过之后**（判红档不改资产）、
                  自测补齐「只读 + 无差异」格（杀死 n_kept==0 变异）、删除死代码
                  decide_baseline、形态不支持清单**全量列出**、盒式头与实现对齐。
==============================================================================*/
"""

import argparse
import contextlib
import difflib
import fnmatch
import io
import os
import platform
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import zlib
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
EXIT_PASS = 0
EXIT_FAIL = 1
EXIT_SKIP = 2
EXIT_USAGE = 3

# 允许差异清单与基线目录（相对仓库根，正斜杠）。
ALLOW_REL = "tools/gates/bitwise-allow.txt"
BASELINE_REL = "docs/BITWISE"

# 构型表：A/B 是合规比对的两端，C 是 FMA 对照（不参与合规判定）。
CONFIG_KEYS = ("A", "B", "C")
COMPLIANCE_PAIR = ("A", "B")
CONTROL_PAIR = ("A", "C")

# ── 固定输入集（常量 + 定种子伪随机；**不使用系统随机源**）────────────────────
CONST_INPUTS = (0.0, -0.0, 1.0, 0.5, -3.75, 0.125, 3.141592653589793, 1e-8)
PRNG_SEED = 0x5851F42D4C957F2D
N_RANDOM_TUPLES = 3
NAN_INPUT = float("nan")

# ── 编译旗串（与 cmake/XMathOptions.cmake + 顶层 CMakeLists.txt 同口径）────────
# GCC/Clang 族：-std=c++20 -fno-exceptions -fno-rtti（内核纪律）+ 浮点纪律旗。
GCC_COMMON = ["-std=c++20", "-fno-exceptions", "-fno-rtti", "-fno-fast-math", "-w"]
GCC_CFG = {
    "A": ["-O1", "-ffp-contract=off"],
    "B": ["-O3", "-ffp-contract=off"],
    "C": ["-O3", "-ffp-contract=on"],
}
# MSVC 族：/std:c++20 /EHs-c- /GR- + /fp:strict（等价于关收缩）/fp:fast（开收缩）。
MSVC_COMMON = ["/std:c++20", "/EHs-c-", "/GR-", "/W0"]
MSVC_CFG = {
    "A": ["/O1", "/fp:strict"],
    "B": ["/O2", "/fp:strict"],
    "C": ["/O2", "/fp:fast"],
}
# x86 上的扩展精度纪律（顶层 CMakeLists.txt：-msse2 -mfpmath=sse）。
GCC_FP_X86 = ["-msse2", "-mfpmath=sse"]
X86_NAMES = ("x86_64", "amd64", "i386", "i686", "x86")

BASELINE_NAMES = {"A": "opt1-strict", "B": "opt3-strict", "C": "opt3-fma"}
CONFIG_LABELS = {
    "A": "opt1-strict（合规比对左端）",
    "B": "opt3-strict（合规比对右端）",
    "C": "opt3-fma（对照构型，不参与合规判定）",
}

# ── 源码扫描基元 ───────────────────────────────────────────────────────────
RE_DECL = re.compile(r"\b(Xm[A-Za-z0-9_]*)\s*\(([^;()]*)\)\s*;")
RE_DEF = re.compile(r"\b(Xm[A-Za-z0-9_]*)\s*\([^;{]*\)\s*(?:const\s*)?(?:noexcept\s*)?\{")
RE_RET = re.compile(r"([A-Za-z_][A-Za-z0-9_]*)\s*$")
CPP_EXTS = (".cpp", ".cc", ".cxx")
HDR_EXTS = (".h", ".hpp", ".hh")

DOUBLE_TYPES = ("double", "XmReal")
INT_TYPES = ("int", "int32_t", "uint32_t", "int64_t", "uint64_t",
             "long", "unsigned", "size_t", "bool")


def read_text(path: str) -> str:
    """读文件（UTF-8，坏字节替换）。门禁不因编码问题崩掉。

    抗 TOCTOU 的读点走 tools/xmfs.py 的 XmSourceCache.get（只吞
    FileNotFoundError）；本函数保留为**低层读**，自测靠替换它来模拟"列举后、
    读取前被并行删除"。
    """
    return xmfs.read_text(path)


def new_cache() -> xmfs.XmSourceCache:
    """本门禁的读点缓存（读点经 tools/xmfs.py 的统一安全入口）。"""
    return xmfs.XmSourceCache(tool="bitwise", reader=lambda path: read_text(path))


def _blank(chunk: str) -> str:
    """把一段文本挖成等长空白（保留换行以维持行号）。"""
    return "".join("\n" if c == "\n" else " " for c in chunk)


def mask_code(text: str) -> str:
    """把注释与字符串字面量挖空（保留行号与列位置）。

    为什么：诊断文案里的 "XmFoo" 不是声明，字符串里的 "XmFoo" 也不是。
    挖空后判据只看得见真代码。
    """
    out: List[str] = []
    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
        nxt = text[i + 1] if i + 1 < n else ""
        if ch == "/" and nxt == "*":
            j = text.find("*/", i + 2)
            j = n if j < 0 else j + 2
            out.append(_blank(text[i:j]))
            i = j
            continue
        if ch == "/" and nxt == "/":
            j = text.find("\n", i)
            j = n if j < 0 else j
            out.append(_blank(text[i:j]))
            i = j
            continue
        if ch == "\"" or ch == "'":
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
            out.append(_blank(text[i:j]))
            i = j
            continue
        out.append(ch)
        i += 1
    return "".join(out)


# ── 候选函数模型 ───────────────────────────────────────────────────────────

class Param(NamedTuple):
    """一个形参的分类结果。"""

    kind: str        # double_in / double_out / err / int_in / unsupported
    name: str
    base: str


class Candidate(NamedTuple):
    """一个可探测的已实现数值函数。"""

    name: str
    header: str      # 相对 include/ 的头文件路径（正斜杠）
    ret: str
    params: Tuple[Param, ...]

    @property
    def n_double_in(self) -> int:
        return len([p for p in self.params if p.kind == "double_in"])

    @property
    def has_err(self) -> bool:
        return any(p.kind == "err" for p in self.params)

    @property
    def n_double_out(self) -> int:
        return len([p for p in self.params if p.kind == "double_out"])


def classify_param(text: str) -> Param:
    """把一个形参文本归类。"""
    raw = text.strip()
    if not raw:
        return Param("unsupported", "", "")
    ptr = "*" in raw
    base = raw.replace("const", " ").replace("*", " ").strip()
    parts = " ".join(base.split()).split(" ")
    name = ""
    if len(parts) >= 2:
        name = parts[-1]
        base = " ".join(parts[:-1])
    if ptr:
        if base in DOUBLE_TYPES:
            return Param("double_out", name, base)
        if base == "XmErrBound":
            return Param("err", name, base)
        return Param("unsupported", name, base)
    if base in DOUBLE_TYPES:
        return Param("double_in", name, base)
    if base in INT_TYPES:
        return Param("int_in", name, base)
    return Param("unsupported", name, base)


def iter_files(root: str, base: str, exts: Sequence[str]) -> List[str]:
    """列出某树下的文件（绝对路径，排序）。"""
    out: List[str] = []
    base_dir = os.path.join(root, base.replace("/", os.sep))
    if not os.path.isdir(base_dir):
        return out
    for dirpath, dirs, files in os.walk(base_dir):
        dirs.sort()
        for name in sorted(files):
            if name.endswith(tuple(exts)):
                out.append(os.path.join(dirpath, name))
    return out


def collect_defined(root: str, cache: Optional[xmfs.XmSourceCache] = None
                   ) -> Dict[str, str]:
    """src/ 下**有定义**的公共函数名 -> 定义所在文件。

    口径与 plancheck.py 的镜像判据一致：定义形如 `名字(...) {`。
    ⚠ 只认 src/ 下的定义：头内 inline 定义（契约谓词）不是"库函数"，
    不在本门禁的测量面内（那是头文件契约，不是本仓编译出来的库目标码）。

    **集合类判据按新集合判断**：已消失的实现文件不进定义集合（测量面按
    **新集合**重新发现）。
    """
    if cache is None:
        cache = new_cache()
    defined: Dict[str, str] = {}
    for full in iter_files(root, "src", CPP_EXTS):
        rel = os.path.relpath(full, root).replace("\\", "/")
        raw = cache.get(rel, full)
        if raw is None:
            continue                            # 文件已消失：不进定义集合
        masked = mask_code(raw)
        for m in RE_DEF.finditer(masked):
            name = m.group(1)
            if name not in defined:
                defined[name] = rel
    return defined


def discover(root: str, cache: Optional[xmfs.XmSourceCache] = None
            ) -> Tuple[List[Candidate], List[str], int]:
    """发现可探测的已实现数值函数。

    返回 (可探测候选, 已实现但形态不支持的函数名, 公共头个数)。

    **集合类判据按新集合判断**：公共头集合本身是测量面的一半，已消失的公共头
    不进集合（它已经不在那棵树里了）。
    """
    if cache is None:
        cache = new_cache()
    headers = iter_files(root, "include/XMath", HDR_EXTS)
    defined = collect_defined(root, cache)
    cand_map: Dict[str, Candidate] = {}
    unsupported: List[str] = []
    n_headers = 0
    for full in headers:
        rel_inc = os.path.relpath(full, os.path.join(root, "include")).replace("\\", "/")
        raw = cache.get(rel_inc, full)
        if raw is None:
            continue                            # 文件已消失：不进头集合
        n_headers += 1
        masked = mask_code(raw)
        for m in RE_DECL.finditer(masked):
            name = m.group(1)
            if name in cand_map or name not in defined:
                continue
            prefix = masked[:m.start(1)]
            cut = max(prefix.rfind(";"), prefix.rfind("}"), prefix.rfind("{"))
            stmt = prefix[cut + 1:]
            rm = RE_RET.search(stmt)
            ret = rm.group(1) if rm else ""
            params = tuple(classify_param(p) for p in m.group(2).split(","))
            cand = Candidate(name=name, header=rel_inc, ret=ret, params=params)
            numeric = any(p.kind in ("double_in", "double_out") for p in params)
            # 可探测形态：03 篇 §8.1 的规范形态——XmStatus 返回、恰好一个 double
            # 值出参、至少一个 double 入参、可选一个 XmErrBound 误差界出参。
            shape_ok = (ret == "XmStatus" and cand.n_double_out == 1
                        and cand.n_double_in >= 1
                        and len([p for p in params if p.kind == "err"]) <= 1
                        and all(p.kind != "unsupported" for p in params))
            if not numeric:
                continue
            if not shape_ok:
                unsupported.append(name)
                continue
            cand_map[name] = cand
    cands = [cand_map[k] for k in sorted(cand_map)]
    return cands, sorted(unsupported), n_headers


# ── 固定输入集 ─────────────────────────────────────────────────────────────

def splitmix64(state: int) -> Tuple[int, int]:
    """splitmix64：定种子伪随机源（不读系统随机源，跨平台可复现）。"""
    state = (state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    z = z ^ (z >> 31)
    return state, z


def f64_bits(x: float) -> int:
    """double 的 64 位位模式（小端序打包，跨平台一致）。"""
    return struct.unpack("<Q", struct.pack("<d", x))[0]


def random_values(seed: int, count: int) -> List[float]:
    """定种子伪随机 double 序列（区间 [-8, 8)）。"""
    state = seed
    out: List[float] = []
    for _ in range(count):
        state, z = splitmix64(state)
        mant = z >> 11
        out.append((mant * (2.0 ** -53)) * 16.0 - 8.0)
    return out


def double_inputs(cand: Candidate, t_index: int) -> List[int]:
    """第 t_index 个调用元组里，各 double 入参的位模式。"""
    n = cand.n_double_in
    if t_index == 0:
        return [f64_bits(CONST_INPUTS[j % len(CONST_INPUTS)]) for j in range(n)]
    if t_index <= N_RANDOM_TUPLES:
        seed = PRNG_SEED ^ zlib.crc32(cand.name.encode("utf-8"))
        rnd = random_values(seed, N_RANDOM_TUPLES * n)
        base = (t_index - 1) * n
        return [f64_bits(rnd[base + j]) for j in range(n)]
    # 末位元组：NaN 入参（03 篇 §5.1 要求判坏参数，路径必须是确定的）
    return [f64_bits(NAN_INPUT if j == 0 else 1.0) for j in range(n)]


def arg_tuples(cand: Candidate) -> List[List[int]]:
    """该函数的全部调用元组；每个元组按**标量入参声明顺序**给出取值。

    double 入参给位模式，int 入参给整数值（都写进 dump 行，dump 自描述）。
    """
    out: List[List[int]] = []
    n_tuples = 1 + N_RANDOM_TUPLES + 1
    for t in range(n_tuples):
        dbl = double_inputs(cand, t)
        args: List[int] = []
        d_idx = 0
        i_idx = 0
        for p in cand.params:
            if p.kind == "double_in":
                args.append(dbl[d_idx])
                d_idx += 1
            elif p.kind == "int_in":
                args.append((i_idx + t) % 4)
                i_idx += 1
        out.append(args)
    return out


# ── 探针源码生成 ───────────────────────────────────────────────────────────

def gen_probe(cands: Sequence[Candidate]) -> str:
    """生成探针源码（现场生成到临时目录，**绝不写仓库内**）。

    位模式一律 memcpy 到 uint64_t 再按 %016llx 打印（**不用 %a**：%a 的实现差异
    比我们要测的东西还大）。
    """
    heads: List[str] = []
    for c in cands:
        if c.header not in heads:
            heads.append(c.header)
    has_err = any(c.has_err for c in cands)
    out: List[str] = []
    out.append("// 自动生成（tools/gates/bitwise.py，门禁 G8）：请勿手改。")
    out.append("// 输入集固定：常量 + 定种子伪随机；位模式以 16 进制常量内嵌，跨平台逐位一致。")
    out.append("#include <cstdint>")
    out.append("#include <cstdio>")
    out.append("#include <cstring>")
    out.append("")
    out.append("#ifndef XM_OK")
    out.append("#define XM_OK 0")
    out.append("#endif")
    out.append("")
    for h in heads:
        out.append('#include "%s"' % h)
    out.append("")
    out.append("namespace {")
    out.append("inline uint64_t xm_bits(double v)")
    out.append("{")
    out.append("    uint64_t u = 0;")
    out.append("    std::memcpy(&u, &v, sizeof u);")
    out.append("    return u;")
    out.append("}")
    out.append("inline double xm_from(uint64_t u)")
    out.append("{")
    out.append("    double v = 0.0;")
    out.append("    std::memcpy(&v, &u, sizeof v);")
    out.append("    return v;")
    out.append("}")
    out.append("inline void xm_emit(const char* fn, const uint64_t* a, int n, int st,")
    if has_err:
        out.append("                  const double* v, const XmErrBound* e)")
    else:
        out.append("                  const double* v)")
    out.append("{")
    out.append("    std::printf(\"%s|\", fn);")
    out.append("    for (int i = 0; i < n; ++i) {")
    out.append("        if (i > 0) { std::printf(\",\"); }")
    out.append("        std::printf(\"%016llx\", static_cast<unsigned long long>(a[i]));")
    out.append("    }")
    out.append("    std::printf(\"|st=%d\", st);")
    out.append("    if (st == XM_OK) {")
    if has_err:
        out.append("        std::printf(\"|v=%016llx|a=%016llx|r=%016llx\",")
        out.append("                    static_cast<unsigned long long>(xm_bits(*v)),")
        out.append("                    static_cast<unsigned long long>(xm_bits(e->abs)),")
        out.append("                    static_cast<unsigned long long>(xm_bits(e->rel)));")
    else:
        out.append("        std::printf(\"|v=%016llx\", static_cast<unsigned long long>(xm_bits(*v)));")
    out.append("    }")
    out.append("    std::printf(\"\\n\");")
    out.append("}")
    out.append("}  // namespace")
    out.append("")
    out.append("int main()")
    out.append("{")
    for c in cands:
        for t_index, args in enumerate(arg_tuples(c)):
            call_args: List[str] = []
            a_idx = 0
            for p in c.params:
                if p.kind == "double_in":
                    call_args.append("xm_from(a[%d])" % a_idx)
                    a_idx += 1
                elif p.kind == "int_in":
                    call_args.append("%d" % args[a_idx])
                    a_idx += 1
                elif p.kind == "double_out":
                    call_args.append("&v")
                elif p.kind == "err":
                    call_args.append("&e")
            out.append("    // %s #%d" % (c.name, t_index))
            out.append("    {")
            if args:
                vals = ", ".join("0x%016xULL" % v for v in args)
                out.append("        const uint64_t a[%d] = { %s };" % (len(args), vals))
                a_ref = "a"
            else:
                a_ref = "0"
            out.append("        double v = -1.0;")
            if c.has_err:
                out.append("        XmErrBound e; e.abs = -1.0; e.rel = -1.0;")
            elif has_err:
                # 该函数没有误差界出参，但本 TU 用了带误差界的 emit => 给一个哨兵。
                out.append("        XmErrBound e0; e0.abs = -1.0; e0.rel = -1.0;")
            out.append("        XmStatus st = %s(%s);" % (c.name, ", ".join(call_args)))
            if c.has_err:
                out.append("        xm_emit(\"%s\", %s, %d, static_cast<int>(st), &v, &e);"
                           % (c.name, a_ref, len(args)))
            elif has_err:
                out.append("        xm_emit(\"%s\", %s, %d, static_cast<int>(st), &v, &e0);"
                           % (c.name, a_ref, len(args)))
            else:
                out.append("        xm_emit(\"%s\", %s, %d, static_cast<int>(st), &v);"
                           % (c.name, a_ref, len(args)))
            out.append("    }")
    out.append("    return 0;")
    out.append("}")
    return "\n".join(out) + "\n"


CANARY_SRC = r"""
// 旗串落地自证用（固定内容）：证明优化级别 / 收缩旗串**真的**改变了目标码。
// 若两份构型的这份代码生成的目标码逐字节相同 => 比对必然恒等 => 假绿。
double xm_canary_reduce(const double* a, int n)
{
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
        s += a[i] * a[i] + 0.5 * (double)(i & 3);
    }
    return s;
}

double xm_canary_branch(double x)
{
    double y = 0.0;
    for (int i = 0; i < 8; ++i) {
        if (x > (double)i) {
            y += x * (double)i;
        } else {
            y -= x / (double)(i + 1);
        }
    }
    return y;
}

double xm_canary_fma(double a, double b, double c)
{
    return a * b + c;
}
"""


# ── 编译器与构型 ───────────────────────────────────────────────────────────

class Compiler(NamedTuple):
    exe: str
    family: str        # gcc | msvc


def run_cmd(argv: Sequence[str], cwd: Optional[str] = None,
            timeout: int = 900) -> Tuple[int, str]:
    """跑一条命令，返回 (退出码, 合并后的输出)。"""
    try:
        proc = subprocess.run(list(argv), cwd=cwd, stdin=subprocess.DEVNULL,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              timeout=timeout)
        return proc.returncode, proc.stdout.decode("utf-8", errors="replace")
    except OSError as exc:
        return -1, "无法执行: %s" % exc
    except subprocess.TimeoutExpired:
        return -2, "超时（%d 秒）" % timeout


def find_compiler() -> Optional[Compiler]:
    """找一个可用的 C++ 编译器。找不到 ⇒ 门禁 SKIPPED（不是通过）。"""
    names: List[str] = []
    env = os.environ.get("XM_CXX") or os.environ.get("CXX")
    if env:
        names.append(env)
    if os.name == "nt":
        names += ["cl", "clang-cl", "g++", "clang++"]
    else:
        names += ["g++", "clang++", "c++"]
    for name in names:
        exe = shutil.which(name)
        if not exe:
            continue
        base = os.path.basename(exe).lower()
        if base in ("cl", "cl.exe", "clang-cl", "clang-cl.exe"):
            rc, out = run_cmd([exe], timeout=120)
            low = out.lower()
            if rc not in (0, 2) or ("compiler" not in low and "clang" not in low):
                continue
            return Compiler(exe, "msvc")
        rc, out = run_cmd([exe, "--version"], timeout=120)
        if rc != 0:
            continue
        return Compiler(exe, "gcc")
    return None


def compiler_candidates() -> List[str]:
    """打印用的候选编译器名（诊断用）。"""
    names: List[str] = []
    env = os.environ.get("XM_CXX") or os.environ.get("CXX")
    if env:
        names.append(env)
    if os.name == "nt":
        names += ["cl", "clang-cl", "g++", "clang++"]
    else:
        names += ["g++", "clang++", "c++"]
    return names


def common_flags(family: str) -> List[str]:
    if family == "msvc":
        return list(MSVC_COMMON)
    flags = list(GCC_COMMON)
    if platform.machine().lower() in X86_NAMES:
        flags += GCC_FP_X86
    return flags


def config_flags(family: str, key: str) -> List[str]:
    table = MSVC_CFG if family == "msvc" else GCC_CFG
    return list(table[key])


def config_all_flags(family: str, key: str) -> List[str]:
    return common_flags(family) + config_flags(family, key)


class BuildResult(NamedTuple):
    ok: bool
    lines: List[str]
    obj_sizes: Dict[str, int]
    asm_text: str
    commands: List[str]
    log: str


def find_asm(directory: str) -> str:
    """找出 canary 的汇编文本（GCC 出 .s，MSVC 出 .asm）。"""
    for dirpath, _dirs, files in os.walk(directory):
        for name in sorted(files):
            if name.lower().endswith((".s", ".asm")):
                try:
                    with open(os.path.join(dirpath, name), "r",
                              encoding="utf-8", errors="replace") as f:
                        return f.read()
                except OSError:
                    return ""
    return ""


def build_config(root: str, tmp: str, key: str, comp: Compiler,
                 srcs: Sequence[str], probe_text: str) -> BuildResult:
    """构建一个构型：canary（自证）+ 库源文件 + 探针，跑出 dump。"""
    cfg_dir = os.path.join(tmp, "cfg_%s" % key)
    os.makedirs(cfg_dir, exist_ok=True)
    inc = os.path.join(root, "include")
    # ⚠ **私有头的 include 路径**（2026-10-21 补）：本门禁**直接编译库源文件**
    #   （不链接预构建的静态库）⇒ 源文件里 `#include "Arith/Internal/Types.hpp"`
    #   这类**层内私有头**的路径是相对 `src/` 的 ⇒ 只给 `-I include` 会报
    #   "Arith/Internal/Types.hpp: No such file or directory" ⇒ **探针构建失败**
    #   ⇒ 本门禁 SKIPPED（"探针构建失败——无法测量"）⇒ **位级可复现这件事根本没测**。
    #   ⇒ 补 `-I <root>/src`（与仓内 CMake 对测试目标的做法一致：
    #   `target_include_directories(xmath_tests PRIVATE ${CMAKE_SOURCE_DIR}/src)`）。
    src_inc = os.path.join(root, "src")
    common = common_flags(comp.family)
    cfgf = config_flags(comp.family, key)
    commands: List[str] = []

    canary_cpp = os.path.join(cfg_dir, "canary.cpp")
    with open(canary_cpp, "w", encoding="utf-8", newline="\n") as f:
        f.write(CANARY_SRC)
    probe_cpp = os.path.join(cfg_dir, "probe.cpp")
    with open(probe_cpp, "w", encoding="utf-8", newline="\n") as f:
        f.write(probe_text)

    # ① canary：编译成汇编，用于旗串落地自证。
    if comp.family == "msvc":
        argv = [comp.exe, "/nologo", "/FA", "/c", canary_cpp,
                "/Fo" + os.path.join(cfg_dir, "canary.obj")]
    else:
        argv = [comp.exe, "-S", "-o", os.path.join(cfg_dir, "canary.s"),
                canary_cpp, "-I", inc, "-I", src_inc] + common + cfgf
    commands.append(" ".join(argv))
    rc, out = run_cmd(argv, cwd=cfg_dir)
    if rc != 0:
        return BuildResult(False, [], {}, "", commands, out)
    asm_text = find_asm(cfg_dir)

    # ② 库源文件 -> 目标文件（**逐字节的构型差异就发生在这里**）。
    objs: List[str] = []
    obj_sizes: Dict[str, int] = {}
    for i, src in enumerate(srcs):
        obj = os.path.join(cfg_dir, "src_%03d%s" % (i, ".obj" if comp.family == "msvc" else ".o"))
        if comp.family == "msvc":
            argv = [comp.exe, "/nologo", "/c", src, "/Fo" + obj, "/I" + inc, "/I" + src_inc] + common + cfgf
        else:
            argv = [comp.exe, "-c", src, "-o", obj, "-I", inc, "-I", src_inc] + common + cfgf
        commands.append(" ".join(argv))
        rc, out = run_cmd(argv, cwd=cfg_dir)
        if rc != 0:
            return BuildResult(False, [], obj_sizes, asm_text, commands, out)
        objs.append(obj)
        try:
            rel_src = os.path.relpath(src, root).replace("\\", "/")
            obj_sizes[rel_src] = os.path.getsize(obj)
        except OSError:
            pass

    # ③ 探针 -> 目标文件。
    probe_obj = os.path.join(cfg_dir, "probe.obj" if comp.family == "msvc" else "probe.o")
    if comp.family == "msvc":
        argv = [comp.exe, "/nologo", "/c", probe_cpp, "/Fo" + probe_obj, "/I" + inc, "/I" + src_inc] + common + cfgf
    else:
        argv = [comp.exe, "-c", probe_cpp, "-o", probe_obj, "-I", inc, "-I", src_inc] + common + cfgf
    commands.append(" ".join(argv))
    rc, out = run_cmd(argv, cwd=cfg_dir)
    if rc != 0:
        return BuildResult(False, [], obj_sizes, asm_text, commands, out)

    # ④ 链接。
    exe_path = os.path.join(cfg_dir, "probe.exe" if os.name == "nt" else "probe")
    if comp.family == "msvc":
        argv = [comp.exe, "/nologo"] + objs + [probe_obj, "/Fe:" + exe_path]
    else:
        argv = [comp.exe] + objs + [probe_obj, "-o", exe_path, "-lm"]
    commands.append(" ".join(argv))
    rc, out = run_cmd(argv, cwd=cfg_dir)
    if rc != 0:
        return BuildResult(False, [], obj_sizes, asm_text, commands, out)

    # ⑤ 跑探针，取 dump。
    rc, out = run_cmd([exe_path], cwd=cfg_dir)
    if rc != 0:
        return BuildResult(False, [], obj_sizes, asm_text, commands, out)
    lines = [ln for ln in out.split("\n") if ln.strip()]
    return BuildResult(True, lines, obj_sizes, asm_text, commands, out)


# ── 允许差异清单 ───────────────────────────────────────────────────────────

class AllowRule(NamedTuple):
    pair: str        # A-B / A-C / B-C / *
    glob: str        # 函数名通配（fnmatch）
    reason: str


def load_allow(path: str, cache: Optional[xmfs.XmSourceCache] = None
               ) -> Tuple[List[AllowRule], List[str]]:
    """读允许差异清单（**只读**）。返回 (规则, 格式错误)。

    **抗 TOCTOU**：清单在 isfile 检查之后被并行删掉时，与"文件不存在"同义 ⇒
    返回空规则集（不崩）。
    """
    if cache is None:
        cache = new_cache()
    rules: List[AllowRule] = []
    errors: List[str] = []
    if not os.path.isfile(path):
        return rules, errors
    text = cache.get(os.path.basename(path), path)
    if text is None:
        return rules, errors
    for lineno, raw in enumerate(text.split("\n"), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 2)
        if len(parts) < 3 or not parts[2].strip():
            errors.append("允许差异清单 %s:%d 格式错误"
                          "（须为 <构型对> <函数名通配> <理由>）：%s" % (path, lineno, line))
            continue
        rules.append(AllowRule(parts[0], parts[1], parts[2].strip()))
    return rules, errors


def match_allow_index(rules: Sequence[AllowRule], pair: str, func: str) -> Optional[int]:
    """某条差异是否被允许清单命中；命中则返回规则序号。"""
    for i, r in enumerate(rules):
        if r.pair not in ("*", pair):
            continue
        if fnmatch.fnmatchcase(func, r.glob):
            return i
    return None


def match_allow(rules: Sequence[AllowRule], pair: str, func: str) -> Optional[AllowRule]:
    """某条差异是否被允许清单命中（自测用）。"""
    idx = match_allow_index(rules, pair, func)
    return None if idx is None else rules[idx]


# ── 比对 ───────────────────────────────────────────────────────────────────

class DiffItem(NamedTuple):
    """一条差异。kind: changed（两侧都有，内容不同）/ only_a / only_b。"""

    kind: str
    a: str
    b: str

    def text(self) -> str:
        if self.kind == "changed":
            return "A=%s  B=%s" % (self.a, self.b)
        if self.kind == "only_a":
            return "仅 A 有: %s" % self.a
        return "仅 B 有: %s" % self.b

    def func(self) -> str:
        """差异涉及的函数名（dump 行首）。"""
        src = self.a or self.b
        return src.split("|", 1)[0]


class DiffResult(NamedTuple):
    common: int
    items: List[DiffItem]                          # 全部差异
    kept: List[DiffItem]                           # 未被豁免的差异
    exempt: List[Tuple[DiffItem, str]]             # (差异, 豁免理由)
    used: List[int]                                # 命中的允许清单条目序号


def diff_items(lines_a: Sequence[str], lines_b: Sequence[str]) -> List[DiffItem]:
    """两份 dump 的差异项（排序后按行对齐）。

    为什么排序：dump 的行序由生成顺序决定，比对的是**内容集合**；排序让
    "同一组结果、不同生成顺序"不会被误判为差异。
    为什么用行对齐（difflib）而不是多重集差：改一行在多重集差里表现为
    "删一行 + 增一行"（两条差异），而人读报告要的是"这一行变了"（一条差异）。
    """
    a = sorted(lines_a)
    b = sorted(lines_b)
    items: List[DiffItem] = []
    matcher = difflib.SequenceMatcher(a=a, b=b, autojunk=False)
    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        if tag == "equal":
            continue
        if tag == "replace":
            n = min(i2 - i1, j2 - j1)
            for k in range(n):
                items.append(DiffItem("changed", a[i1 + k], b[j1 + k]))
            for k in range(i1 + n, i2):
                items.append(DiffItem("only_a", a[k], ""))
            for k in range(j1 + n, j2):
                items.append(DiffItem("only_b", "", b[k]))
        elif tag == "delete":
            for k in range(i1, i2):
                items.append(DiffItem("only_a", a[k], ""))
        elif tag == "insert":
            for k in range(j1, j2):
                items.append(DiffItem("only_b", "", b[k]))
    return items


def compare_dumps(lines_a: Sequence[str], lines_b: Sequence[str], pair: str,
                  rules: Sequence[AllowRule]) -> DiffResult:
    """两份 dump 的逐字节比对（差异项 + 允许清单豁免）。"""
    items = diff_items(lines_a, lines_b)
    kept: List[DiffItem] = []
    exempt: List[Tuple[DiffItem, str]] = []
    used: List[int] = []
    for item in items:
        idx = match_allow_index(rules, pair, item.func())
        if idx is not None:
            exempt.append((item, rules[idx].reason))
            used.append(idx)
        else:
            kept.append(item)
    common = len(set(lines_a) & set(lines_b))
    return DiffResult(common, items, kept, exempt, used)


def flip_one_bit(line: str) -> str:
    """把一行 dump 的十六进制位模式翻一位（自测用的反例构造）。"""
    m = re.search(r"\|v=([0-9a-f]{16})", line)
    if m is None:
        m = re.search(r"([0-9a-f]{16})", line)
    if m is None:
        return line + "|flipped=1"
    digits = list(m.group(1))
    pos = 0
    for i, ch in enumerate(digits):
        if ch != "0":
            pos = i
            break
    digits[pos] = "0" if digits[pos] != "0" else "1"
    return line[:m.start(1)] + "".join(digits) + line[m.end(1):]


# ── 判定辅助（**不许留死代码**：下面每个函数都被主流程或自测真实调用）──────
#
# ⚠ **2026-10-24 复核整改**：本段落原来还有一个 decide_baseline（把"基线缺失
#   且未 --write"映射成退出码 3），而**主流程一次都不调它** ⇒ 它只被自测 S5
#   引用 ⇒ **S5 钉的是死代码** ⇒ 一段"看起来被测、其实没生效"的判据。
#   **教训**：自测断言钉住的是**函数**，不是**行为**——断言必须落在主流程真正
#   走的路径上，否则门禁可以在"被测的是死代码"的状态下全绿。
#   ⇒ 该函数已删除；基线处置的**唯一真源**是 decide_baseline_action（见下）。

def decide_scan_surface(n_probeable: int) -> Optional[int]:
    """扫描面为空 ⇒ 退出码 2（SKIPPED，**不等于通过**）。"""
    return EXIT_SKIP if n_probeable == 0 else None


def decide_selfproof(flags_a: Sequence[str], flags_b: Sequence[str],
                     asm_differs: bool, obj_sizes_differ: bool) -> int:
    """旗串落地自证：两份构型必须是**不同的构建**，否则比对恒等 => 假绿。

    返回 0 = 旗串已落地；1 = 落地自证失败（判红）。
    """
    if list(flags_a) == list(flags_b):
        return EXIT_FAIL
    if asm_differs or obj_sizes_differ:
        return EXIT_PASS
    return EXIT_FAIL


# ── 基线 ───────────────────────────────────────────────────────────────────

def baseline_path(root: str, key: str) -> str:
    return os.path.join(root, BASELINE_REL.replace("/", os.sep),
                        "%s.txt" % BASELINE_NAMES[key])


def write_baseline(path: str, lines: Sequence[str]) -> None:
    """写基线（**只在显式 --write 时调用**）。排序后写入，保证逐字节可比。"""
    parent = os.path.dirname(path)
    if parent and not os.path.isdir(parent):
        os.makedirs(parent, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(sorted(lines)))
        f.write("\n")


def decide_baseline_action(write: bool, compliance_ok: bool, baseline_exists: bool,
                           n_kept: int) -> str:
    """基线处置决策（**纯函数**；主流程与自测共用同一份判定）。

    返回值：
      ``"create"``    基线不存在 + 允许写 + 合规比对通过 ⇒ 新建基线；
      ``"refuse"``    基线不存在 + 允许写 + **合规比对失败** ⇒ 拒绝建
                      （不把「两份构型不一致」的状态固化成基线）；
      ``"missing"``   基线不存在 + 不允许写 ⇒ 报缺失（退出码 3）；
      ``"same"``      基线存在 + 无差异 ⇒ 一致；
      ``"overwrite"`` 基线存在 + 有差异 + 允许写 + 合规比对通过 ⇒ **重写基线**
                      （这是「有意变更 ⇒ 重拍基线」的唯一合法路径）；
      ``"diff"``      基线存在 + 有差异 + 不可重写 ⇒ 保留旧基线并判红。

    **为什么合规比对通过是重写的前置条件**：若 A 与 B 两个合规构型本身就逐字节
    不一致，则位级可复现承诺已被打破（03 篇 §6）⇒ 此时任何基线都是「把缺陷
    固化成基线」⇒ 拒写。反之，若合规比对通过而基线有差异，则差异只可能来自
    **测量面本身的变化**（例如新增了已实现的公共数值函数 ⇒ 候选集变大）⇒
    基线落后于真相 ⇒ 必须允许重写，否则基线永远追不上，门禁永远红。

    ⚠ **历史缺陷（2026-10-23 修）**：本函数之前不存在，主流程用
    「基线文件存在 ⇒ 走比对分支 ⇒ 只判红、从不写盘」⇒ **`--write` 永远无法
    更新已存在的基线**；而门禁自己的报错文案却写着「若为有意变更，请用
    --write 重写基线」⇒ **文案承诺的流程不可达** ⇒ 有意变更会让门禁永久判红。
    （本仓实测：2026-10-23 的 R8 波，候选集因 `XmVerify_RoundDown/Up` 落进
    实现集而从 40 涨到 42 ⇒ 基线 200 行 vs 本次 210 行 ⇒ 三构型两两差异 0 ⇒
    合规比对通过 ⇒ 属「有意变更」⇒ 必须能重写。）
    """
    if not baseline_exists:
        if not write:
            return "missing"
        return "create" if compliance_ok else "refuse"
    if n_kept == 0:
        return "same"
    if write and compliance_ok:
        return "overwrite"
    return "diff"


# ── 主流程 ─────────────────────────────────────────────────────────────────

def run_gate(root: str, write: bool, keep_temp: bool,
             cache: Optional[xmfs.XmSourceCache] = None) -> int:
    """跑一次门禁，返回退出码。"""
    if cache is None:
        cache = new_cache()
    print("bitwise G8 位级可复现门禁")
    print("  根目录: %s" % root)
    cands, unsupported, n_headers = discover(root, cache)
    # 已消失文件的汇总提示（**在结论之前打**：读者先知道"哪些文件没查"，
    # 再看结论，才不会把"没查"误读成"通过"）。
    hint = cache.hint()
    if hint:
        print("  %s" % hint)
    print("  扫描面: 公共头 %d 个；已实现数值函数 %d 个（形态不支持 %d 个）"
          % (n_headers, len(cands), len(unsupported)))
    if unsupported:
        # ⚠ **全量列出，一行一个**（2026-10-24 修）：旧写法用 `unsupported[:20]`
        #   **截断** ⇒ 实测「形态不支持 59 个」只列出 20 个 ⇒ **39 个静默未列**
        #   ⇒ 与盒式头「形态不符者**列出来**（不许静默漏测）」直接冲突。
        #   承诺是"不许静默漏测" ⇒ 那就**全列**（不许"清单被截断却声称列全"）。
        print("  形态不支持（**全量列出**以免静默漏测，共 %d 个）:" % len(unsupported))
        for name in unsupported:
            print("    - %s" % name)
    skip = decide_scan_surface(len(cands))
    if skip is not None:
        if unsupported:
            print("  bitwise SKIPPED: 扫描面为空——已实现数值函数 %d 个，但形态不支持探针调用"
                  % len(unsupported))
        else:
            print("  bitwise SKIPPED: 当前无已实现数值函数"
                  "（公共头声明的数值函数尚无 src/ 定义，探针跑不出任何数值）")
        print("              未跑不等于通过：本门禁当前什么都没检查")
        return skip

    comp = find_compiler()
    if comp is None:
        print("  bitwise SKIPPED: 找不到 C++ 编译器（试过 %s）"
              % "、".join(compiler_candidates()))
        print("              未跑不等于通过：本门禁当前什么都没检查")
        return EXIT_SKIP

    allow_path = os.path.join(root, ALLOW_REL.replace("/", os.sep))
    rules, allow_errors = load_allow(allow_path, cache)
    for err in allow_errors:
        print("  ERROR %s" % err)
    print("  编译器: %s（族 %s）" % (comp.exe, comp.family))
    print("  允许差异清单: %s（%d 条；本工具**只读**，不自动改写）"
          % (ALLOW_REL, len(rules)))

    probe_text = gen_probe(cands)
    # ⚠ **集合类输入按新集合判断**（2026-10-21 补）：源文件清单是在**扫描时**取的，
    #   而构型 A 与构型 B **分两趟编译** ⇒ 中途并行组员删掉某个源文件（实测：
    #   L10 按 D-25 删掉 `src/Geometry/Internal/Angle.cpp`）⇒ 第二趟编译那个文件
    #   就是 "No such file or directory" ⇒ 探针构建失败 ⇒ 本门禁 SKIPPED
    #   ⇒ **位级可复现这件事根本没测**（而且失败原因指向"某个文件不见了"，
    #   极具误导性）。
    # ⇒ 每次构建前**重新按新集合过滤**，并把跳过的数量**报出来**
    #   （"没查"必须与"通过"可区分，01 篇 §9 第 5 条）。
    all_srcs = iter_files(root, "src", CPP_EXTS)
    print("  探针: %d 个已实现数值函数，%d 个调用元组/函数；源码落系统临时目录"
          % (len(cands), 1 + N_RANDOM_TUPLES + 1))
    tmp = tempfile.mkdtemp(prefix="xmath_bitwise_")
    try:
        builds: Dict[str, BuildResult] = {}
        for key in CONFIG_KEYS:
            alive = [s for s in all_srcs if os.path.isfile(s)]
            gone = len(all_srcs) - len(alive)
            if gone:
                print("  构型 %s：源文件清单按新集合过滤（跳过 %d 个已消失的文件，"
                      "不判红）" % (key, gone))
            res = build_config(root, tmp, key, comp, alive, probe_text)
            builds[key] = res
            flags = " ".join(config_all_flags(comp.family, key))
            print("  构型 %s: %s" % (key, CONFIG_LABELS[key]))
            print("    旗串: %s" % flags)
            if res.commands:
                print("    自证（实际执行的命令，末两条）:")
                for cmd in res.commands[-2:]:
                    print("      %s" % cmd)
            if not res.ok:
                print("    构建失败（输出前 20 行）:")
                for ln in res.log.split("\n")[:20]:
                    if ln.strip():
                        print("      %s" % ln)
                print("  bitwise SKIPPED: 探针构建失败——无法测量")
                print("              未跑不等于通过：本门禁当前什么都没检查")
                return EXIT_SKIP
            if not res.lines:
                print("  bitwise SKIPPED: 探针未产出任何位模式行——扫描面为空")
                print("              未跑不等于通过：本门禁当前什么都没检查")
                return EXIT_SKIP
            print("    dump 行数: %d" % len(res.lines))

        # ── 旗串落地自证（比对之前必须做，否则"两份其实是同一份构建"就是假绿）──
        flags_a = config_all_flags(comp.family, "A")
        flags_b = config_all_flags(comp.family, "B")
        asm_ab = builds["A"].asm_text != builds["B"].asm_text
        asm_ac = builds["A"].asm_text != builds["C"].asm_text
        sizes_ab = builds["A"].obj_sizes != builds["B"].obj_sizes
        verdict = decide_selfproof(flags_a, flags_b, asm_ab, sizes_ab)
        print("  旗串落地自证:")
        print("    A 与 B 旗串相同? %s" % ("是" if flags_a == flags_b else "否"))
        print("    canary 目标码 A vs B: %s" % ("不同" if asm_ab else "相同"))
        print("    库目标码尺寸 A vs B: %s" % ("不同" if sizes_ab else "相同"))
        if verdict != EXIT_PASS:
            print("  ERROR 旗串落地自证失败：两份构型产出的目标码完全相同")
            print("        => 合规比对必然恒等 => **假绿** => 判红（不是通过）")
            return EXIT_FAIL
        print("    结论: 旗串已落地（两份构建确实不同，比对有意义）")
        print("    对照自证: canary 目标码 A vs C: %s%s"
              % ("不同" if asm_ac else "相同",
                 "" if asm_ac else "（本机目标可能不含 FMA 指令，收缩无可观测效应）"))

        # ── 合规比对（A vs B：两个 -ffp-contract=off，不同优化级别）─────────
        used_rules: Set[int] = set()
        pair_ab = "%s-%s" % COMPLIANCE_PAIR
        diff_ab = compare_dumps(builds["A"].lines, builds["B"].lines, pair_ab, rules)
        used_rules.update(diff_ab.used)
        print("  合规比对 A vs B（-ffp-contract=off，-O1 vs -O3）: 共同行 %d，差异 %d"
              % (diff_ab.common, len(diff_ab.items)))
        for item in diff_ab.kept[:10]:
            print("    差异: %s" % item.text())
        for item, reason in diff_ab.exempt[:10]:
            print("    差异（已按允许清单豁免）: %s  理由: %s" % (item.text(), reason))

        # ── 对照（A vs C：FMA 收缩构型，**不参与合规判定**）──────────────────
        pair_ac = "%s-%s" % CONTROL_PAIR
        diff_ac = compare_dumps(builds["A"].lines, builds["C"].lines, pair_ac, rules)
        used_rules.update(diff_ac.used)
        print("  对照 A vs C（-ffp-contract=on，**非合规判据**）: 共同行 %d，差异 %d"
              % (diff_ac.common, len(diff_ac.items)))
        if diff_ac.items:
            print("    对照出现差异 => 收缩旗串确实改变了末位（因果链自证成立）")
            for item in diff_ac.items[:5]:
                print("    对照差异: %s" % item.text())
        else:
            print("    对照无差异 => 本机目标上收缩无可观测效应"
                  "（**不是**「收缩不影响结果」的证据）")

        # ── 基线比对（基线默认只读；缺失且未 --write ⇒ 退出码 3）──────────
        baseline_missing: List[str] = []      # 缺失且**未给** --write ⇒ 退出码 3
        baseline_refused: List[str] = []      # 缺失但**拒绝**写（合规比对失败）
        baseline_diff: List[str] = []
        # ⚠ **写盘延后**（2026-10-24 修）：旧次序是「比对 ⇒ **立刻写盘** ⇒ 再
        #   判红」⇒ 「允许清单格式错误 + --write + 基线有差异」时，**rc=1
        #   （判红）但基线文件已被改写** ⇒ 判红档里动了版本化资产（而且那次
        #   改写**没人要**——判红已经说明这次结果不可信）。
        #   ⇒ 现在只**收集**待写项；**全部校验通过后**才落盘。
        pending_baseline: List[Tuple[str, str, Sequence[str], str]] = []
        # 合规比对（A vs B）通过与否，是「能否重写基线」的前置条件：
        # 合规比对失败 ⇒ 位级可复现承诺已破 ⇒ 任何基线都是「把缺陷固化」⇒ 拒写。
        compliance_ok = not diff_ab.kept
        for key in CONFIG_KEYS:
            path = baseline_path(root, key)
            base_exists = os.path.isfile(path)
            base_text = None
            if base_exists:
                # **抗 TOCTOU**：基线在 isfile 检查之后被并行删掉时，与"基线缺失"
                # 同义 ⇒ 按缺失处理（判据不因别人删了文件而假绿）。
                base_text = cache.get(os.path.basename(path), path)
                if base_text is None:
                    base_exists = False
            if not base_exists:
                act = decide_baseline_action(write, compliance_ok, False, 0)
                if act == "create":
                    pending_baseline.append(
                        (BASELINE_NAMES[key], path, builds[key].lines, "create"))
                    print("  基线 %s: **缺失** \u21d2 合规比对通过 \u21d2 将按 --write 新建"
                          "（全部校验通过后才落盘）" % BASELINE_NAMES[key])
                elif act == "refuse":
                    # 合规比对已经失败 ⇒ 不许把"两份构型不一致"的状态固化成基线。
                    baseline_refused.append(BASELINE_NAMES[key])
                    print("  基线 %s: **缺失**；合规比对已失败，拒绝 --write"
                          "（不把不一致状态固化成基线）" % BASELINE_NAMES[key])
                else:
                    baseline_missing.append(BASELINE_NAMES[key])
                    print("  基线 %s: **缺失**（未给 --write）%s"
                          % (BASELINE_NAMES[key], path))
                continue
            base_lines = [ln for ln in base_text.split("\n") if ln.strip()]
            d = compare_dumps(base_lines, builds[key].lines,
                              "baseline-%s" % key, rules)
            used_rules.update(d.used)
            act = decide_baseline_action(write, compliance_ok, True, len(d.kept))
            if act == "same":
                print("  基线 %s: 与基线一致" % BASELINE_NAMES[key])
            elif act == "overwrite":
                # 有意变更：合规比对通过 ⇒ 基线落后于真相 ⇒ 重写并留审计痕迹。
                pending_baseline.append(
                    (BASELINE_NAMES[key], path, builds[key].lines, "overwrite"))
                print("  基线 %s: 与基线不一致（差异 %d 项）\u21d2 合规比对通过 \u21d2"
                      "将按 --write 重写基线（全部校验通过后才落盘）"
                      % (BASELINE_NAMES[key], len(d.kept)))
                for item in d.kept[:10]:
                    print("    基线差异（重写前）: %s" % item.text())
            else:
                baseline_diff.append(BASELINE_NAMES[key])
                print("  基线 %s: 与基线**不一致**（差异 %d 项）"
                      % (BASELINE_NAMES[key], len(d.kept)))
                for item in d.kept[:10]:
                    print("    基线差异: %s" % item.text())
            for item, reason in d.exempt[:10]:
                print("    基线差异（已按允许清单豁免）: %s  理由: %s"
                      % (item.text(), reason))

        # ── 判定 ───────────────────────────────────────────────────────────
        for i, rule in enumerate(rules):
            if i not in used_rules:
                print("  提示: 允许清单条目本次**未触发**（可能已过时，请人工复核）："
                      "%s %s" % (rule.pair, rule.glob))
        n_viol = len(diff_ab.kept)
        if n_viol:
            print("  bitwise FAILED: 合规比对出现 %d 行位模式差异" % n_viol)
            print("        （03 篇 §6：同一构建配置下的位级可复现承诺被打破）")
            return EXIT_FAIL
        if baseline_diff:
            print("  bitwise FAILED: 相对基线发生变化（%s）" % "、".join(baseline_diff))
            print("        若为有意变更，请用 --write 重写基线并提交（基线是版本化资产）")
            print("        ★ 只有**合规比对通过**时 --write 才会重写；"
                  "合规比对失败说明库本身位级不一致，须先修库")
            return EXIT_FAIL
        if allow_errors:
            print("  bitwise FAILED: 允许差异清单格式错误 %d 处" % len(allow_errors))
            print("        \u21d2 基线**未改动**（写盘只在全部校验通过后才发生）")
            return EXIT_FAIL
        if baseline_refused:
            # 「缺失 + 给了 --write 但被拒」与「缺失 + 没给 --write」是**两回事**
            # ⇒ 措辞必须分开（否则一句"未允许 --write"会说错事实）。
            print("  bitwise FAILED: 基线拒绝写入（合规比对失败，不把不一致状态"
                  "固化成基线）: %s" % "、".join(baseline_refused))
            print("        \u21d2 基线**未改动**（合规比对失败 \u21d2 位级可复现承诺已破，"
                  "须先修库）")
            return EXIT_FAIL
        if baseline_missing:
            print("  bitwise ERROR: 基线缺失且未允许 --write（不许静默创建基线）: %s"
                  % "、".join(baseline_missing))
            print("        确认后用 --write 生成基线并提交")
            return EXIT_USAGE
        # ── 写盘（**全部校验通过之后**才做；判红档里不改版本化资产）────────
        created: List[str] = []
        rewritten: List[str] = []
        for name, path, lines, kind in pending_baseline:
            write_baseline(path, lines)
            (created if kind == "create" else rewritten).append(name)
            print("  基线 %s: 已%s（--write）%s"
                  % (name, "新建" if kind == "create" else "重写", path))
        if created or rewritten:
            print("        \u21d2 请把本次新建/重写后的基线文件一并提交（基线是版本化资产）")
            print("  bitwise OK: 合规比对逐字节一致（%d 行），基线已更新"
                  "（新建 %d 个、重写 %d 个）"
                  % (diff_ab.common, len(created), len(rewritten)))
            return EXIT_PASS
        print("  bitwise OK: 合规比对逐字节一致（%d 行），基线一致" % diff_ab.common)
        return EXIT_PASS
    finally:
        if keep_temp:
            print("  临时目录（--keep-temp，未清理）: %s" % tmp)
        else:
            shutil.rmtree(tmp, ignore_errors=True)


# ── 自测 ───────────────────────────────────────────────────────────────────

def _write(path: str, text: str) -> None:
    parent = os.path.dirname(path)
    if parent and not os.path.isdir(parent):
        os.makedirs(parent, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)


MINI_HEADER = r"""
#ifndef XMATH_DEMO_DEMO_H
#define XMATH_DEMO_DEMO_H

#include <stdint.h>

typedef int32_t XmStatus;
typedef struct XmErrBound { double abs; double rel; } XmErrBound;
#define XM_OK 0
#define XM_BAD_PARAM 1

XmStatus XmDemo_Square(double x, double* value, XmErrBound* err);
XmStatus XmDemo_Cube(double x, double y, double* value, XmErrBound* err);

#endif
"""

MINI_SOURCE = r"""
#include "XMath/Demo/Demo.h"

XmStatus XmDemo_Square(double x, double* value, XmErrBound* err)
{
    if (x != x) {
        return XM_BAD_PARAM;
    }
    *value = x * x + 1.0;
    err->abs = 0.0;
    err->rel = 0.0;
    return XM_OK;
}

XmStatus XmDemo_Cube(double x, double y, double* value, XmErrBound* err)
{
    if (x != x || y != y) {
        return XM_BAD_PARAM;
    }
    *value = x * y * (x + y) / 3.0;
    err->abs = 0.0;
    err->rel = 0.0;
    return XM_OK;
}
"""


def _make_mini_repo(root: str) -> str:
    """造一个微型库（公共头 + 实现）当端到端夹具，返回其根目录。

    **为什么单独抽出来**：S5（退出码语义）与 S9/S10（端到端 / 抗 TOCTOU）用的
    是**同一个**微型库 ⇒ 夹具只有一份 ⇒ 改夹具不会让三个用例各说各话。
    """
    mini = os.path.join(root, "mini")
    _write(os.path.join(mini, "include", "XMath", "Demo", "Demo.h"), MINI_HEADER)
    _write(os.path.join(mini, "src", "Demo", "Demo.cpp"), MINI_SOURCE)
    return mini


def selftest() -> int:
    """判据自测：正例必须符合预期、反例必须被抓住。

    跑的是**真实实现**（同一套发现/比对/判定函数），不是复制的假版本。
    """
    failures = 0
    total = 0

    def expect(cond: bool, desc: str) -> None:
        nonlocal failures, total
        total += 1
        if not cond:
            failures += 1
            print("selftest FAILED %s" % desc)

    # 编译器探测**提前**（2026-10-24）：S5 现在走**真实主流程**（微型库 +
    # run_gate 看退出码），需要编译器；S9 复用同一个探测结果，不重复探测。
    comp = find_compiler()

    # ── S1 正例：两份相同输入 ⇒ 判定一致 ────────────────────────────────
    d1 = ["F|0000000000000000|st=0|v=3ff0000000000000",
          "G|0000000000000000|st=0|v=4000000000000000"]
    r1 = compare_dumps(d1, list(d1), "A-B", [])
    expect(r1.kept == [] and r1.exempt == [], "S1 正例：相同 dump 判为一致")
    expect(r1.common == 2, "S1 正例：共同行数正确")

    # ── S2 反例：人为翻转一个位 ⇒ 必须报差异 ────────────────────────────
    flipped = flip_one_bit(d1[0])
    expect(flipped != d1[0], "S2 反例：翻转构造确实改了内容")
    r2 = compare_dumps(d1, [flipped] + d1[1:], "A-B", [])
    expect(len(r2.kept) == 1, "S2 反例：翻转一位必须报差异（实得 %d）" % len(r2.kept))
    expect(r2.kept and r2.kept[0].kind == "changed" and r2.kept[0].func() == "F",
           "S2 反例：差异项定位正确（函数名 + 改写型）")

    # ── S3 反例：空扫描面 ⇒ 退出码 2 ───────────────────────────────────
    expect(decide_scan_surface(0) == EXIT_SKIP, "S3 反例：空扫描面必须退出码 2")
    expect(decide_scan_surface(3) is None, "S3 反例：非空扫描面不得判跳过")

    # ── S4 允许差异清单：命中即豁免、未命中即判红 ───────────────────────
    rules = [AllowRule("A-B", "F*", "自测用豁免理由")]
    r4 = compare_dumps(d1, [flipped] + d1[1:], "A-B", rules)
    expect(r4.kept == [] and len(r4.exempt) == 1, "S4：允许清单命中即豁免")
    r4b = compare_dumps(d1, [flipped] + d1[1:], "A-C", rules)
    expect(len(r4b.kept) == 1, "S4：构型对不匹配的豁免不得生效")
    # ── S5 基线缺失的退出码：未给 --write ⇒ 3；--write ⇒ 0 ──────────────
    # ★ 2026-10-24 复核整改：原 S5 钉的是 decide_baseline 辅助函数，而那个
    #   函数**主流程一次都不调** ⇒ S5 钉的是**死代码**（"看起来被测、其实没
    #   生效"的判据，工具里最容易骗过人的一种）⇒ 该函数已删除。
    #   本例改钉**主流程真正走的路径**：拿微型库跑 run_gate，直接看退出码。
    expect(EXIT_USAGE == 3, "S5：基线缺失且未 --write ⇒ 退出码必须是 3")
    expect(decide_baseline_action(False, True, False, 0) == "missing",
           "S5：基线缺失且未 --write ⇒ 处置决策为 missing（主流程据此返回 3）")
    if comp is None:
        print("selftest SKIPPED S5 端到端：找不到 C++ 编译器（未跑，不是通过）")
    else:
        with tempfile.TemporaryDirectory(prefix="xmath_bitwise_s5_") as tmp:
            mini = _make_mini_repo(tmp)
            with contextlib.redirect_stdout(io.StringIO()):
                rc_missing = run_gate(mini, False, False)
                rc_write = run_gate(mini, True, False)
                rc_exist = run_gate(mini, False, False)
            expect(rc_missing == EXIT_USAGE,
                   "S5：基线缺失且未 --write ⇒ 退出码 3（实得 %d）" % rc_missing)
            expect(rc_write == EXIT_PASS,
                   "S5：允许 --write 时不因缺基线判红（实得 %d）" % rc_write)
            expect(rc_exist == EXIT_PASS,
                   "S5：基线存在且一致时不判红（实得 %d）" % rc_exist)

    # ── S6 旗串落地自证：两份旗串相同 ⇒ 判红（假绿防护）────────────────
    expect(decide_selfproof(["-O1"], ["-O1"], True, True) == EXIT_FAIL,
           "S6：两份构型旗串相同必须判红（比对恒等 = 假绿）")
    expect(decide_selfproof(["-O1"], ["-O3"], False, True) == EXIT_PASS,
           "S6：目标码不同即视为旗串已落地")
    expect(decide_selfproof(["-O1"], ["-O3"], False, False) == EXIT_FAIL,
           "S6：目标码完全相同必须判红")

    # ── S7 排序无关：同样的集合、不同行序 ⇒ 判定一致 ───────────────────
    r7 = compare_dumps(d1, list(reversed(d1)), "A-B", [])
    expect(r7.kept == [] and r7.common == 2, "S7：行序不同不得判为差异")

    # ── S8 清单格式错误必须被抓住 ──────────────────────────────────────
    with tempfile.TemporaryDirectory(prefix="xmath_bitwise_selftest_") as tmp:
        bad = os.path.join(tmp, "allow.txt")
        _write(bad, "# 注释\nA-B XmFoo\n")
        _rules, errors = load_allow(bad)
        expect(len(errors) == 1, "S8：允许清单格式错误必须被抓住")

    # ── S9 端到端（需要编译器）：微型库跑真实流水线 ─────────────────────
    if comp is None:
        print("selftest SKIPPED S9 端到端：找不到 C++ 编译器（未跑，不是通过）")
    else:
        with tempfile.TemporaryDirectory(prefix="xmath_bitwise_e2e_") as tmp:
            mini = _make_mini_repo(tmp)
            cands, unsup, _n = discover(mini)
            expect(len(cands) == 2, "S9：微型库的已实现数值函数应被发现（实得 %d）"
                   % len(cands))
            expect(unsup == [], "S9：微型库不应有形态不支持的函数")
            probe_text = gen_probe(cands)
            srcs = iter_files(mini, "src", CPP_EXTS)
            ba = build_config(mini, tmp, "A", comp, srcs, probe_text)
            bb = build_config(mini, tmp, "B", comp, srcs, probe_text)
            expect(ba.ok and bb.ok, "S9：微型库两个构型都应构建成功")
            if ba.ok and bb.ok:
                expect(len(ba.lines) > 0, "S9：探针应产出位模式行")
                d9 = compare_dumps(ba.lines, bb.lines, "A-B", [])
                expect(d9.kept == [],
                       "S9：同一算法的两个优化级别应逐字节一致（实得差异 %d）"
                       % len(d9.kept))
                expect(decide_selfproof(config_all_flags(comp.family, "A"),
                                        config_all_flags(comp.family, "B"),
                                        ba.asm_text != bb.asm_text,
                                        ba.obj_sizes != bb.obj_sizes) == EXIT_PASS,
                       "S9：旗串落地自证应通过")
                bad_lines = list(bb.lines)
                if bad_lines:
                    bad_lines[0] = flip_one_bit(bad_lines[0])
                d9b = compare_dumps(ba.lines, bad_lines, "A-B", [])
                expect(len(d9b.kept) >= 1, "S9：翻转一位必须被端到端比对抓住")

    # ── S10 TOCTOU 端到端：文件在"列举后、读取前"被并行删掉 => 不得崩溃 ──
    # 为什么要专门造这个场景：门禁与并行组员同时跑在同一棵树上，组员删文件会让
    # "列目录 -> 读文件"之间的窗口里文件消失 => 未捕获的 FileNotFoundError =>
    # **门禁崩掉**（退出码非 0、无任何报告）。上层看到的是"门禁红了"，却分不清
    # 是"判据失败"还是"工具崩了"——那是最坏的一类不可诊断失败。
    with tempfile.TemporaryDirectory(prefix="xmath_bitwise_vanish_") as tmp:
        mini = _make_mini_repo(tmp)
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
                discover(mini, cache)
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

    # ── S11 基线处置决策：真值表全覆盖（含「有意变更 ⇒ 可重写」与
    #     「只读 + 无差异 ⇒ 一致」这两条）──────────────────────────────
    # ★ 这条是 2026-10-23 修的工具缺陷的**回归夹具**：修复前主流程根本没有
    #   「重写已存在基线」这条路径（--write 只在基线缺失时创建）⇒ 而门禁的报错
    #   文案却让使用者「用 --write 重写基线」⇒ 文案承诺的流程不可达。
    #   本例把该路径钉成可测判据，避免它再次退化。
    expect(decide_baseline_action(False, True, False, 0) == "missing",
           "S11：基线缺失且未 --write ⇒ 报缺失")
    expect(decide_baseline_action(True, True, False, 0) == "create",
           "S11：基线缺失 + 允许写 + 合规通过 ⇒ 新建")
    expect(decide_baseline_action(True, False, False, 0) == "refuse",
           "S11：基线缺失 + 合规比对失败 ⇒ 拒绝新建（不固化不一致态）")
    expect(decide_baseline_action(True, True, True, 0) == "same",
           "S11：基线存在且无差异 ⇒ 一致")
    expect(decide_baseline_action(True, True, True, 10) == "overwrite",
           "S11：★ 基线存在 + 有差异 + 允许写 + 合规通过 ⇒ **重写**（修复点）")
    expect(decide_baseline_action(True, False, True, 10) == "diff",
           "S11：基线存在 + 合规比对失败 ⇒ 判红且不重写")
    expect(decide_baseline_action(False, True, True, 10) == "diff",
           "S11：只读模式下不得重写基线")
    # ★ 2026-10-24 补的**两个格**（复核 V-1 的变异实测发现输入空间有洞）：
    #   「基线**存在** + **无差异** + **只读模式**」这一格之前**没有任何断言
    #   覆盖** ⇒ 变异「`if n_kept == 0:` ⇒ `if n_kept == 0 and write:`」**存活**
    #   （只读模式下把"无差异"误判成"有差异"）⇒ 主流程会打印「与基线**不一致**
    #   （差异 0 项）」并返回 EXIT_FAIL ⇒ **假红**（没有真差异却判红）。
    expect(decide_baseline_action(False, True, True, 0) == "same",
           "S11：基线存在 + 无差异 + 只读模式 ⇒ 一致（不得误判成有差异）")
    expect(decide_baseline_action(False, False, True, 0) == "same",
           "S11：基线存在 + 无差异 + 只读模式 + 合规失败 ⇒ 仍是一致（无差异即无差异）")
    # **阳性对照**：只读模式下「无差异」与「有差异」必须给出**不同**判定 ⇒
    # 证明这两个格不是恒返回同一个值（否则上面两条断言可能一起"假绿"）。
    expect(decide_baseline_action(False, True, True, 0)
           != decide_baseline_action(False, True, True, 10),
           "S11 阳性对照：只读模式下「无差异」与「有差异」必须给出不同判定")
    # **阳性对照**：把「合规比对通过」这一前置条件去掉后，判定必须翻转 ⇒
    # 证明这条判据真的在起作用（而不是恒返回同一个值）。
    _ov_ok = decide_baseline_action(True, True, True, 10)
    _ov_bad = decide_baseline_action(True, False, True, 10)
    expect(_ov_ok != _ov_bad,
           "S11 阳性对照：合规比对这一前置条件必须真的改变判定结果")

    if failures:
        print("selftest FAILED: %d/%d 例失败" % (failures, total))
        return 1
    print("selftest OK: %d 例全部符合预期（正例必须符合 / 反例必须被抓住）" % total)
    return 0


# ── 入口 ───────────────────────────────────────────────────────────────────

def _fix_stdio() -> None:
    """把 stdout/stderr 钉成 UTF-8（管道场景），控制台保留本机编码。

    这本身是规避手段之一：即便源码里出现了非 GBK 字符，管道下也不会崩。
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
        description="XMath 位级可复现门禁（G8）：跨优化级别 / 跨 FMA 收缩构型的位模式比对")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--write", action="store_true",
                    help="写/重写基线到 %s（默认只读；基线缺失且未给本开关 \u21d2 退出码 3）。"
                         "**只在合规比对通过（A 与 B 逐字节一致）时**写：合规比对失败 \u21d2 "
                         "拒绝写（不把不一致状态固化成基线）。已存在的基线在合规通过"
                         "且与本次构建有差异时会被**覆盖重写**（有意变更 \u21d2 重拍基线，"
                         "是唯一合法路径）" % BASELINE_REL)
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（正反例），不构建探针")
    ap.add_argument("--keep-temp", action="store_true",
                    help="保留临时目录（调试用；默认跑完清理，仓库内零残留）")
    args = ap.parse_args(list(argv) if argv is not None else None)

    if args.selftest:
        return selftest()

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        print("ERROR: 仓库根不存在: %s" % root)
        return EXIT_USAGE
    return run_gate(root, args.write, args.keep_temp)


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
