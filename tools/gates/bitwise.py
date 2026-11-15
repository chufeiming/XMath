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
   基线已存在且与本次构建有差异 ⇒ **重写**（"有意变更 \u21d2 重拍基线"是唯一合法
   路径）；**合规比对失败 ⇒ 拒绝写**（不把"两份构型不一致"的状态固化成基线）。

   **测量面的口径（两条，缺一不可）**：① 公共头（include/XMath/**/*.h）里**声明**的
   数值函数；② 在 src/**/*.cpp 里有**定义**的同一函数（口径与 plancheck.py 的镜像
   判据一致）。头内 inline 定义的契约谓词（如 NaN 判定）**不算**库函数——它们不是
   本仓编译出来的库目标码，而本门禁测的正是库目标码的位级可复现。形态按 03 篇
   §8.1：XmStatus 返回 + 一个 double 值出参 + 至少一个 double 入参 + 可选一个
   XmErrBound 误差界出参；形态不符者**全量列出来**（一行一个，**不截断**；
   不许静默漏测）。

   **f32 档档位（rev4 补）**：本门禁**同时**测量 **f64 档**与 **f32 档**公共入口。
   ① **f32 档的值位串用 8 位十六进制**（f32 位模式 32 位 = 8 个 hex 字符）；f32 档的
      **值出参**是 float，而**误差界出参**（XmErrBound）与**f64 参考值**仍是 double
      ⇒ 那两项仍用 16 位十六进制（dump 自描述：字段名即宽度）。
   ② **f32 与 f64 两档同源**：f32 档入口与 f64 档入口**成对存在**（如
      `XmSpecial_Sin` / `XmSpecial_SinF`）⇒ 门禁**不**把 f32 当成"另一个独立函数
      各自比基线"，而是**在同一个输入上**同时调用 f64 档兄弟入口，把它的 double
      结果**正确舍入到 f32**（单次舍入、平局取偶；Python 侧用精确有理数**独立**
      实现，不复用被测代码）作为 f32 档结果的**参考值**⇒ 逐点判据 =
      「f32 位模式 == 参考位模式，或相差 ≤ 1 ulp32」。
   ③ **为什么容得下 1 ulp32**：公开头声明「双重舍入（f64→f32）会在 f32 全域上
      产生约 2^-29 概率的错舍入」⇒ 「位模式恒等」在**全域上不成立**⇒ 逐位恒等
      会**假红**⇒ 逐点硬判据取 **≤ 1 ulp32**；另加**偏离预算**（Δ>0 的点数上限）
      抓「系统性 1 ulp 偏差」（那类缺陷逐点都只是 1 ulp，逐点判据看不见）。
   ④ **静默丢弃必须消除**：rev3 之前 `discover()` 用「形参里有没有 double」判
      「是不是数值入口」⇒ **带 float 形参的 f32 档入口被判 False 并被 `continue`
      静默丢弃**（2026-10-25 实测：公共头里 20 个 f32 档入口，**测量面 0 个、
      形态不支持清单 0 个** ⇒ 两处都没有 ⇒ 静默漏测）⇒ 与盒式头「形态不符者
      **全量列出来**（不许静默漏测）」直接冲突 ⇒ rev4 改为：**f32 档入口要么进
      测量面，要么进「形态不支持」清单**（全量列出），**两者都不许静默跳过**。

   **探针编译关警告（-w）**：探针是一次性临时产物，警告归门禁 G1 管；本门禁只
   关心位模式，警告噪音会淹没报告。

   **rev5 的三件事（都是「把承诺变成可查事实」的方向）**：
   ① **对照构型必须真的有 FMA**（A-024）：`-ffp-contract=on` 只是**允许**收缩，
      **能不能发出 FMA 指令**取决于目标指令集 ⇒ GCC 默认 `-march=x86-64`
      **不含 FMA** ⇒ 实测「`-O3 -ffp-contract=on`（不带 `-mfma`）」的汇编与
      `-ffp-contract=off` **逐字节相同** ⇒ **旧版 `opt3-fma` 对照构型没有
      FMA** ⇒ 对照恒等 ⇒ **假绿** ⇒ ⇒ 对照构型改为**显式** `-mfma`（x86）/
      `/arch:AVX2`（MSVC x86），并**扫 canary 汇编**证明 FMA 已落地
      （没落地 ⇒ 判红，不是"没差异 \u21d2 通过"）。
   ② **覆盖面审计机械化**：每个已实现的公共数值入口**必须**落在「测量面」或
      「形态不支持清单」之一 ⇒ `n_silent_drops` **恒为 0** ⇒ 静默丢弃不可能
      复活；形态不支持者**全量列出并附理由**。
   ③ **逐族读数**：合规/对照/同源三类比对都给出**逐族**读数（差异点数、
      受影响函数数、最大 ulp 距离）⇒ 可直接回答「哪些族一致、哪些不一致、
      差多少 ulp」。

   **rev6 的三件事（都是「让门禁还能测」的方向）**：
   ① **构建期编译定义镜像**：探针**直接编译库源文件** ⇒ 构建系统下发的编译期宏
      （`XM_HAVE_*` / `XM_FP_FAST` / …）**在探针侧也必须存在** ⇒ 否则探针编译失败
      ⇒ 门禁 SKIPPED ⇒ **什么都没测**。★ **实测失效案例（2026-11-15）**：R11 合入
      GPU 层后 `src/Gpu/BackendCpu.cpp` 的 `static_assert(XM_HAVE_CUDA == 0 ||
      XM_HAVE_CUDA == 1)` ⇒ 探针**硬编译错误** ⇒ 门禁自 GPU 层落地起 **rc=2
      SKIPPED（哑火）** ⇒ ⇒ rev6 镜像构建下发的宏（取值口径见 `BUILD_DEF_VALUES`）。
   ② **镜像漂移检查**：构建期宏一漂移，门禁就可能再次哑火，而 SKIPPED 在
      `required=false` 下**不阻断** ⇒ 故障可潜伏很久（本次潜伏了整整一个波次）
      ⇒ ⇒ 每次跑都对照 `cmake/**/*.cmake` 检查一遍，漂移即报出来。
   ③ **端到端夹具**：新增「源文件 `static_assert` 构建期宏」的微型库夹具 ⇒
      钉住"镜像生效 ⇒ 探针仍能编过 ⇒ 门禁仍能测"这一**行为**（不是钉实现细节）。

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
        5) 列举后文件消失 => 跳过该文件并计数，**不得崩**（其它 IO 错误照旧抛出）；
        6) **f64 档与 f32 档是两条独立的测量流**（两个探针、两个基线集）：f64 档
        的基线文件与 dump 格式**逐字节不变**（rev4 不许动 f64 路径）；
        7) **f32 档入口不许静默丢弃**：已实现的 f32 档入口要么进 f32 测量面、
        要么进「形态不支持」清单（**全量列出**）；
        9) **探针构建必须带上镜像的构建期编译定义**（rev6）：否则探针编译失败 ⇒
           门禁 SKIPPED ⇒ **什么都没测** ⇒ 「跑不了」必须与「跑过且一致」可分
           （01 篇 §9 第 11 条）；
        8) **f32 基线只写于「合规比对通过 ∧ f32 同源比对通过」**：f32 档有系统性
        偏差时**拒绝**把结果固化成基线（否则会把缺陷拍成"标准答案"）。
线程:   单线程（离线工具）
变更:
   2026-10-20  rev1  初版（G8）：探针生成/构建/比对/基线/允许清单/自测全链路。
   2026-10-21  rev2  读点统一走 tools/xmfs.py（抗 TOCTOU：文件消失即跳过并
                  计数、不崩；测量面按新集合发现）+ 端到端自测。
   2026-10-24  rev3  复核整改：写盘移到**全部校验通过之后**（判红档不改资产）、
                  自测补齐「只读 + 无差异」格（杀死 n_kept==0 变异）、删除死代码
                  decide_baseline、形态不支持清单**全量列出**、盒式头与实现对齐。
   2026-10-25  rev4  补 f32 测量面（D-104 ②）：① 消除静默丢弃——f32 档入口不再
                  被 `continue` 跳过，改为「进测量面」或「进形态不支持清单（全量
                  列出）」；② f32 档值位串改 **8 位十六进制**，f64 档保持 **16 位**
                  （**f64 路径逐字节不变**，旧基线不受影响）；③ 新增「f32 与 f64
                  两档同源」判据——同一输入上同时调 f64 兄弟入口，把其 double 结果
                  **正确舍入到 f32** 作参考，逐点判据「相等或 ≤ 1 ulp32」，另加
                  偏离预算抓系统性 1 ulp 偏差；④ f32 走**独立探针 + 独立基线集**
                  （docs/BITWISE/f32-*.txt），f32 探针构建失败**不牵连** f64 测量；
                  ⑤ f32 允许差异清单独立成文件；⑥ 自测补 f32 三类对照 + 变异自证
                  + f32 正确舍入已知答案。
   2026-11-15  rev6  修「门禁哑火」（R12 波 W-BIT2 组员实测）：R11 合入 GPU 层后
                  `src/Gpu/BackendCpu.cpp` 的 `static_assert(XM_HAVE_CUDA == 0 ||
                  XM_HAVE_CUDA == 1)` 令探针**硬编译失败** ⇒ 门禁 rc=2 SKIPPED
                  ⇒ 什么都没测 ⇒ rev6 ① 镜像构建期编译定义（`BUILD_DEF_VALUES`：
                  取值 = 本门禁测量构型的实情 ⇒ 无可选后端 ⇒ XM_HAVE_*/XM_BACKEND_*=0、
                  XM_FP_FAST=0；`XM_BUILD_TYPE` 显式豁免并写明理由）；
                  ② 新增镜像漂移检查（对照 `cmake/**/*.cmake` 的行首 `XM_NAME=`）；
                  ③ 新增 S24–S26 自测（旗串镜像 / 漂移检查 / 端到端夹具）。
   2026-10-25  rev5  提级三件套（R11 位级组员单）：
                  ① **A-024 闭合动作**：对照构型显式落地 FMA（x86 加 `-mfma` /
                  MSVC 加 `/arch:AVX2`；aarch64 的 FMA 是基线指令故不加），
                  并新增**对照构型 FMA 落地自证**（扫 canary 汇编里的 FMA 助记符
                  ⇒ 没落地即判红）⇒ 旧版「opt3-fma 实为无 FMA」的**假绿**被堵死；
                  ② **覆盖面审计机械化**：指针形参按 C ABI 约定细分为「标量值出参」
                  与「数组形参」（有歧义就不测），形态不支持者**全量列出并附理由**，
                  非数值入口**另列**（也不静默），`Discovery.n_silent_drops` 恒为 0；
                  ③ **逐族读数**：合规/对照/同源三类比对都输出逐族表（差异点数 /
                  受影响函数数 / 最大 ulp），f32 同源另给「本样本集上『单次舍入』
                  是否成立」的逐族判定；④ 自测补 S20–S23（FMA 落地检测 / 落地自证
                  判定 / 逐族聚合 / 归属完备性夹具）。
==============================================================================*/
"""

import argparse
import contextlib
import difflib
import fnmatch
import fractions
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
F32_ALLOW_REL = "tools/gates/bitwise-f32-allow.txt"
BASELINE_REL = "docs/BITWISE"

# ── f32 档（rev4）───────────────────────────────────────────────────────────
#
# **为什么要 f32 独立一档**：f64 档走 DdToDouble、f32 档走 DdToFloat ⇒ 两条路径
#   的末位行为**不同**⇒ 同一个缺陷只在一档出现（实测：f32 档的 DdToFloat 错了
#   49.4% 的 f32 点，而 f64 档**位级基线全绿**）⇒ ⇒ f32 档必须**独立测量**。
#
# **f32 允许差异清单单独成文件**：f64 档的豁免**不自动覆盖** f32 档 ⇒ f32 档的
#   豁免必须**单独登记**（否则 f64 档的一条宽 glob 会静默地把 f32 档也豁免掉）。
F32_BASELINE_NAMES = {"A": "f32-opt1-strict", "B": "f32-opt3-strict",
                      "C": "f32-opt3-fma"}

# **f32 开关（自测用）**：置 False 等价于「把 f32 支持从门禁里拿掉」这个变异 ⇒
#   自测用它证明「门禁真的在测 f32」（变异后读数**必须变化**）。
#   ⚠ 生产路径恒为 True；它存在的唯一理由是让变异自证能跑在**真实实现**上。
ENABLE_F32 = True

# **f32 同源比对的偏离预算**（Δ>0 ulp32 的点数上限）。
#
# 依据：公开头 `include/XMath/Special/Elementary.h` 声明「双重舍入（f64→f32）
#   会在 f32 全域上产生约 2^-29 概率的错舍入」⇒ 单点偏离的**期望**概率 2^-29 ⇒
#   n=90 时的期望命中数 ≈ 1.6e-7 ⇒ 取 2^-20 作阈值（= 2^9 倍余量）⇒ 预算
#   = max(1, floor(n × 2^-20)) = 1（n=90 时）。
# 「至少 1」的含义：容得下**一处**双重舍入命中，但**不容忍**系统性 1 ulp 偏差
#   （那类缺陷命中 ~50% 的点 ⇒ 远超预算 ⇒ 必被抓）。
F32_DEVIATION_BUDGET_EXP = -20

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

# ── 构建期编译定义镜像（rev6）────────────────────────────────────────────────
#
# ★ **为什么必须镜像构建期编译定义（rev6；实测失效案例见下）**：本门禁**直接
#   编译库源文件**（不链接预构建的静态库）⇒ 凡是由构建系统下发（
#   `add_compile_definitions` / `target_compile_definitions`）的编译期宏，
#   **在探针侧也必须存在** ⇒ 否则探针**编译失败** ⇒ 门禁 SKIPPED ⇒ **什么都没测**
#   （"跑不了"≠"通过"，01 篇 §9 第 11 条）。
#
#   ★ **实测失效案例（2026-11-15，R12 波 W-BIT2 实测）**：R11 合入 GPU 层后，
#     `src/Gpu/BackendCpu.cpp` 里有一行
#     `static_assert(XM_HAVE_CUDA == 0 || XM_HAVE_CUDA == 1, ...)`
#     ⇒ `XM_HAVE_CUDA` **只**由 `cmake/XMathOptions.cmake` 的
#     `add_compile_definitions` 下发 ⇒ 探针编译该文件时**硬编译错误**
#     （未定义标识符）⇒ 门禁 **rc=2 SKIPPED** ⇒ **门禁自 GPU 层落地起就"哑火"**
#     ⇒（"没差异"与"什么都没测"是两件事，见"不承诺的诚实出口"）。
#   ⚠ **为什么此前无人察觉**：`#if XM_HAVE_CUDA` 遇未定义标识符求值为 0（**不报错**）
#     ⇒ 只有 `static_assert` 这种"要求宏存在"的写法才会炸 ⇒ 这类写法一进仓，
#     门禁就可能**静默哑火** ⇒ ⇒ rev6 加了镜像漂移检查（check_build_defs_mirror）。
#
# ★ **取值口径（必须写清，否则就是"随手换个数字"）**：本门禁的基线是**它自己的**
#   比对对象（`docs/BITWISE/<config>.txt`），构型旗串由本门禁自定 ⇒ 这里镜像的是
#   「**该宏存在**」，取值取「**本门禁测量构型的实情**」：
#   - `XM_HAVE_*` / `XM_BACKEND_*` = **0**：本门禁在**无任何可选后端**的构型下
#     测量（历史基线即如此：GMP/MPFR/FLINT/LAPACK/MKL/CUDA 全部缺席）⇒ 与
#     `cmake/XMathOptions.cmake` 的**默认 OFF** 口径一致。⚠ MPFR 在本机虽可用，
#     但历史基线从未在 MPFR 构型下拍 ⇒ 改口径即作废全部基线 ⇒ 本波**不改**。
#   - `XM_FP_FAST=0`：严格浮点模式（与 A/B 两个 `-ffp-contract=off` 构型同口径）。
#   - `XM_NO_EXCEPTIONS=1` / `XM_NO_RTTI=1`：与 `cmake/XMathOptions.cmake` 同值。
BUILD_DEF_VALUES = (
    ("XM_NO_EXCEPTIONS", "1"),
    ("XM_NO_RTTI", "1"),
    ("XM_HAVE_GMP", "0"),
    ("XM_HAVE_MPFR", "0"),
    ("XM_HAVE_FLINT", "0"),
    ("XM_HAVE_LAPACK", "0"),
    ("XM_HAVE_MKL", "0"),
    ("XM_HAVE_CUDA", "0"),
    ("XM_FP_FAST", "0"),
    ("XM_BACKEND_GMP", "0"),
    ("XM_BACKEND_MPFR", "0"),
    ("XM_BACKEND_FLINT", "0"),
    ("XM_BACKEND_LAPACK", "0"),
    ("XM_BACKEND_MKL", "0"),
    ("XM_BACKEND_CUDA", "0"),
)

# ★ **明确「不镜像」的构建期宏 + 理由**（rev6）：镜像清单与豁免清单都**写死**
#   ⇒ 漂移检查不会把"故意不镜像"误报成漂移 ⇒ 也不会把"忘了镜像"藏起来。
BUILD_DEFS_NOT_MIRRORED = {
    "XM_BUILD_TYPE": "只喂给**非数值**入口 `XmVersion_AskBuild` 的诊断串"
                     "（src/Core/Base/Version.cpp 自带 `#ifndef` 兜底）⇒ 不在测量面"
                     "⇒ 镜像它只会把某个具体构建的名字写死进门禁，制造新的漂移面。",
}


def build_def_flags(family: str) -> List[str]:
    """构建期编译定义的旗串形态（GCC: `-DX=1`；MSVC: `/DX=1`）。"""
    prefix = "/D" if family == "msvc" else "-D"
    return ["%s%s=%s" % (prefix, name, val) for name, val in BUILD_DEF_VALUES]


BUILD_DEF_NAMES = tuple(name for name, _ in BUILD_DEF_VALUES)

# 构建系统里"形如 XM_NAME=..."的定义行（`add_compile_definitions` /
# `target_compile_definitions` 的实参）。★ **只认行首的 `XM_<NAME>=`**：这样
# `set(...)` / `if(...)` / `option(...)` 这三类
# **不是定义**的行不会被误收（实测：整个 cmake/ 树里按此式只收到 16 个真定义）。
RE_CMAKE_DEF = re.compile(r"(?m)^[ \t]*(XM_[A-Z0-9_]+)[ \t]*=")
# ── FMA **指令集**落地旗串（rev5，A-024）────────────────────────────────────
#
# ★ **为什么必须显式打开 FMA 指令集**：`-ffp-contract=on` 只表示**允许**编译器
#   把 `a*b+c` 收缩成 FMA ⇒ 但**能不能发出** FMA 指令取决于**目标指令集**。
#   GCC 的默认 `-march=x86-64`（SSE2）**不含 FMA** ⇒ **实测**（2026-10-25，
#   GCC 15.2.0）：`-O3 -ffp-contract=on`（**不带** `-mfma`）生成的 canary 汇编
#   与 `-O3 -ffp-contract=off` **逐字节相同**（只有 `mulsd/addsd`，一条
#   `vfmadd*` 都没有）⇒ ⇒ **旧版 `opt3-fma` 对照构型根本没有 FMA** ⇒
#   对照恒等 ⇒ **假绿**（正是盒式头「旗串落地自证」要防的那一类）。
#   ⇒ 对照构型必须**显式**加 `-mfma`（GCC）/ `/arch:AVX2`（MSVC）。
#   ⚠ **aarch64 不加**：FMA 是 AArch64 **基线**指令 ⇒ `-ffp-contract=on` 即生效
#   ⇒ 加了反而是非法选项（`-mfma` 在 aarch64 GCC 上不被接受）。
GCC_FMA_X86 = ["-mfma"]
MSVC_FMA_X86 = ["/arch:AVX2"]

# FMA 助记符族（**汇编扫描**用；按目标架构分列，避免互相误命中：
# x86 的 `vfmadd132sd` 里含有子串 `fmadd` ⇒ 若不分列，x86 上会误判为 ARM 命中）。
FMA_MNEMONICS_X86 = ("vfmadd", "vfnmadd", "vfmsub", "vfnmsub")
FMA_MNEMONICS_ARM = ("fmadd", "fmla", "fmsub", "fnmadd", "fnmul")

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
FLOAT_TYPES = ("float",)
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

    kind: str        # double_in / double_out / float_in / float_out / err /
                     # int_in / unsupported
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

    @property
    def n_float_in(self) -> int:
        return len([p for p in self.params if p.kind == "float_in"])

    @property
    def n_float_out(self) -> int:
        return len([p for p in self.params if p.kind == "float_out"])

    @property
    def n_int_in(self) -> int:
        return len([p for p in self.params if p.kind == "int_in"])

    @property
    def n_array_params(self) -> int:
        """**数组形参**个数（`T*` / `const T*`）。

        ★ rev5：数组形参**不是**标量形态 ⇒ 任何带数组形参的入口都**不进**
          测量面（旧写法把 `const double*` 当成标量值出参 ⇒ 形如
          `F(double x, const double* a)` 的入口会被**误判为合规** ⇒ 探针会把
          单个 `double v` 的地址当数组传进去 ⇒ **探针自身越界**）。
        """
        return len([p for p in self.params
                    if p.kind in ("double_array_in", "double_array_out",
                                  "float_array_in", "float_array_out")])

    @property
    def is_f32(self) -> bool:
        """该入口是不是 **f32 档**（有 float 形参）。"""
        return self.n_float_in > 0 or self.n_float_out > 0

    @property
    def precision(self) -> str:
        """档位标签：f32 / f64。混合档（既有 double 又有 float）在 discover 里
        会被判为形态不支持 ⇒ 不会进测量面 ⇒ 不会走到这里。"""
        return "f32" if self.is_f32 else "f64"


def refine_params(params: Sequence[Param]) -> Tuple[Param, ...]:
    """把「指针形参」细分为「**标量值出参**」与「**数组形参**」（rev5）。

    ★ **为什么必须细分**：本库的 C ABI 约定是「标量值出参 = `double*`」⇒
      ⇒ **有指针不等于数组**。旧写法把所有 `double*` 一律当 `double_out` ⇒
      形如 `F(double x, const double* a)` 的入口会被**误判为合规** ⇒ 探针把
      单个 `double v` 的地址当数组传进去 ⇒ **探针自身越界写** ⇒ 测出来的
      位模式是垃圾。
    ★ **判据（保守优先）**：当且仅当「**没有** `const T*` 形参」**且**「**恰好
      一个** `T*` 形参」时，才把那个 `T*` 当作**标量值出参**；否则**全部**按
      数组处理 ⇒ ⇒ **有歧义就不测**（宁可列进「形态不支持」，也不测出垃圾读数）。
    ★ `XmErrBound*`（唯一的诊断出参形态）不参与该判定，始终是 `err`。
    """
    n_double_ptr = len([p for p in params if p.kind == "double_ptr"])
    n_double_cptr = len([p for p in params if p.kind == "double_cptr"])
    n_float_ptr = len([p for p in params if p.kind == "float_ptr"])
    n_float_cptr = len([p for p in params if p.kind == "float_cptr"])
    promote_double = (n_double_cptr == 0 and n_double_ptr == 1)
    promote_float = (n_float_cptr == 0 and n_float_ptr == 1)
    out: List[Param] = []
    for p in params:
        if p.kind == "double_ptr":
            out.append(Param("double_out" if promote_double else "double_array_out",
                             p.name, p.base))
        elif p.kind == "double_cptr":
            out.append(Param("double_array_in", p.name, p.base))
        elif p.kind == "float_ptr":
            out.append(Param("float_out" if promote_float else "float_array_out",
                             p.name, p.base))
        elif p.kind == "float_cptr":
            out.append(Param("float_array_in", p.name, p.base))
        else:
            out.append(p)
    return tuple(out)


def classify_param(text: str) -> Param:
    """把一个形参文本归类。

    **f32 档形参（rev4）**：`float` 形参归 float_in / float_out ⇒ f32 档入口
    不再被「有没有 double」这一条判据排除（那正是静默丢弃的根因）。

    ★ **rev5：区分「数组形参」与「标量形参」**（口径修正，不是风格问题）：
      旧写法只看「有没有 `*`」⇒ `const double*`（**数组入参**）被归成
      `double_out`（**标量**值出参）⇒
      ① 形态不支持的**理由**会写错（把「1 个数组入参 + 1 个数组出参」说成
         「double 值出参 2 个」）；
      ② 更危险：形如 `XmStatus F(double x, const double* a)` 的入口会被
         **误判为合规** ⇒ 探针把单个 `double v` 的地址当数组传进去 ⇒
         **探针自身越界写** ⇒ 测出来的位模式是垃圾。
      ⇒ 现在按 `const` 区分：`const T*` = 数组入参、`T*` = 数组出参；两者
      **都不是**标量形态 ⇒ 一律进「形态不支持」清单（**列出来**，不许静默）。
      ⇒ `XmErrBound*` 例外：它是**唯一的诊断出参**形态（不是数组）⇒ 仍归 err。
    """
    raw = text.strip()
    if not raw:
        return Param("unsupported", "", "")
    ptr = "*" in raw
    is_const = "const" in raw
    base = raw.replace("const", " ").replace("*", " ").strip()
    parts = " ".join(base.split()).split(" ")
    name = ""
    if len(parts) >= 2:
        name = parts[-1]
        base = " ".join(parts[:-1])
    if ptr:
        if base == "XmErrBound":
            return Param("err", name, base)
        # ★ **rev5：指针形参先标成「待定角色」**（`double_ptr` / `double_cptr` …）
        #   ⇒ 由 refine_params 统一决定它是「标量值出参」还是「数组形参」
        #   （本库的 C ABI 约定「标量值出参 = `double*`」⇒ **有指针不等于数组**）。
        if base in DOUBLE_TYPES:
            return Param("double_cptr" if is_const else "double_ptr", name, base)
        if base in FLOAT_TYPES:
            return Param("float_cptr" if is_const else "float_ptr", name, base)
        return Param("unsupported", name, base)
    if base in DOUBLE_TYPES:
        return Param("double_in", name, base)
    if base in FLOAT_TYPES:
        return Param("float_in", name, base)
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


class Discovery(NamedTuple):
    """发现结果（**测量面 + 全量形态不支持清单 + 审计口径计数**）。"""

    cands: List[Candidate]          # 测量面（形态合规的已实现公共入口）
    unsupported: List[str]          # **数值入口**中形态不支持者（全量，去重）
    non_numeric: List[str]          # 已实现但**无数值形参**的入口（全量，去重）
    reasons: Dict[str, str]         # 形态不支持**逐条理由**（两类都有）
    n_headers: int                  # 公共头**文件**数
    n_declared: int                 # 公共头声明的 Xm* 函数（去重）
    n_implemented: int              # 其中在 src/ 有定义的
    n_numeric: int                  # 已实现公共入口中「含 double/float 形参」者
    n_ghost: int                    # 声明了但 src/ 无定义（幽灵 API；ghostapi 门禁覆盖）

    @property
    def n_measured(self) -> int:
        return len(self.cands)

    @property
    def n_non_numeric(self) -> int:
        return len(self.non_numeric)

    @property
    def n_silent_drops(self) -> int:
        """**静默丢弃**：已实现数值入口中**既不在测量面、也不在形态不支持清单**者。

        ★ 必须恒为 **0**（A-172 的纪律：形态不支持者**全量列出**，不许静默漏测）。
          本式是**可证的**：分子 = 「含 double/float 形参的已实现公共入口」，
          分母 = 「测量面 ∪ 形态不支持清单」⇒ 两者相等 ⇒ 每个数值入口都**有归属**
          ⇒ 静默丢弃不可能复活（除非有人改分类逻辑 ⇒ 自测有变异夹具钉住）。
        """
        return self.n_numeric - self.n_measured - len(self.unsupported)


def shape_reasons(cand: Candidate) -> List[str]:
    """该入口**为何**进不了测量面（**逐条**理由；空列表 = 形态合规）。

    ★ 为什么要逐条理由：盒式头承诺「形态不符者**全量列出来**」⇒ 只列名字
      不说理由 ⇒ 读者无法判断「这是设计如此（数组/矩阵/句柄形态）还是缺陷」
      ⇒ ⇒ 理由是**义务**的一部分，不是注释。
    """
    reasons: List[str] = []
    params = cand.params
    n_err = len([p for p in params if p.kind == "err"])
    bad = sorted(set(p.base for p in params if p.kind == "unsupported"))
    has_d = any(p.kind in ("double_in", "double_out",
                            "double_array_in", "double_array_out")
                for p in params)
    has_f = any(p.kind in ("float_in", "float_out",
                            "float_array_in", "float_array_out")
                for p in params)
    if cand.ret != "XmStatus":
        reasons.append("返回类型不是 XmStatus（实际 `%s`）"
                       % (cand.ret or "（未识别）"))
    if bad:
        reasons.append("形参类型不支持：%s" % "、".join(bad))
    if n_err > 1:
        reasons.append("XmErrBound 出参 %d 个（须 ≤ 1）" % n_err)
    if cand.n_array_params:
        reasons.append("含数组形参 %d 个（数组不是标量形态）" % cand.n_array_params)
    if has_d and has_f:
        reasons.append("混档（同时含 double 与 float 形参）\u21d2 两档都不合规")
    elif has_d:
        if cand.n_double_out != 1:
            reasons.append("f64 档 double 标量值出参 %d 个（须恰好 1 个）"
                           % cand.n_double_out)
        if cand.n_double_in < 1:
            reasons.append("f64 档无 double 入参（须 ≥ 1 个同档入参）")
    elif has_f:
        if cand.n_float_out != 1:
            reasons.append("f32 档 float 标量值出参 %d 个（须恰好 1 个）"
                           % cand.n_float_out)
        if cand.n_float_in < 1:
            reasons.append("f32 档无 float 入参（须 ≥ 1 个同档入参）")
    else:
        reasons.append("无数值形参（形参仅 int/句柄/结构体等）\u21d2 非数值入口")
    return reasons


def discover(root: str, cache: Optional[xmfs.XmSourceCache] = None) -> Discovery:
    """发现可探测的已实现数值函数（**测量面 + 全量形态不支持清单 + 审计口径**）。

    **集合类判据按新集合判断**：公共头集合本身是测量面的一半，已消失的公共头
    不进集合（它已经不在那棵树里了）。

    ★ **不许静默丢弃（rev4 修）**：旧写法用「形参里有没有 double」判「是不是
    数值入口」⇒ **带 float 形参的 f32 档入口被判 False** ⇒ `if not numeric:
    continue` 把它们**静默丢掉**（2026-10-25 实测：公共头里 20 个 f32 档入口，
    测量面 0 个、形态不支持清单 0 个 ⇒ 两处都没有 ⇒ 静默漏测）⇒ 与盒式头
    「形态不符者**全量列出来**（不许静默漏测）」直接冲突。
    ⇒ 现在 `numeric` **同时**认 double 与 float 形参 ⇒ f32 档入口只可能落在
    **两处之一**：进测量面（形态合规）或进「形态不支持」清单（形态不合规），
    **两者都不许静默跳过**。
    ⇒ `ENABLE_F32=False`（自测用的「拿掉 f32 支持」变异）⇒ f32 档入口全部落到
    「形态不支持」清单 ⇒ **可见但不被测量** ⇒ 读数必然变化 ⇒ 变异被杀死。

    ★ **rev5：数值入口的归属是**完备**的**（把覆盖面审计从「嘴说」变成「可证」）：
    每个「含 double/float 形参的已实现公共入口」**必须**落在「测量面」或
    「形态不支持清单」之一 ⇒ `Discovery.n_silent_drops` 恒为 0 ⇒
    **静默丢弃不可能复活**（除非有人改分类逻辑 ⇒ 自测有变异夹具钉住）。
    ⇒ 非数值入口（int/句柄/结构体形态）**也进清单**（附理由）⇒
    「没进清单的」这一类**不存在** ⇒ 审计无死角。
    """
    if cache is None:
        cache = new_cache()
    headers = iter_files(root, "include/XMath", HDR_EXTS)
    defined = collect_defined(root, cache)
    cand_map: Dict[str, Candidate] = {}
    unsupported: List[str] = []
    non_numeric: List[str] = []
    reasons: Dict[str, str] = {}
    seen: Set[str] = set()
    n_headers = 0
    n_declared = 0
    n_impl = 0
    n_numeric = 0
    for full in headers:
        rel_inc = os.path.relpath(full, os.path.join(root, "include")).replace("\\", "/")
        raw = cache.get(rel_inc, full)
        if raw is None:
            continue                            # 文件已消失：不进头集合
        n_headers += 1
        masked = mask_code(raw)
        for m in RE_DECL.finditer(masked):
            name = m.group(1)
            if name in seen:
                continue                        # 同一入口已在别的头里见过（去重）
            seen.add(name)
            n_declared += 1
            if name not in defined:
                continue                        # 幽灵 API（ghostapi 门禁覆盖）
            n_impl += 1
            prefix = masked[:m.start(1)]
            cut = max(prefix.rfind(";"), prefix.rfind("}"), prefix.rfind("{"))
            stmt = prefix[cut + 1:]
            rm = RE_RET.search(stmt)
            ret = rm.group(1) if rm else ""
            params = refine_params(tuple(classify_param(p)
                                         for p in m.group(2).split(",")))
            cand = Candidate(name=name, header=rel_inc, ret=ret, params=params)
            # ★ 「是不是数值入口」：double **或** float 形参都算（rev4 修静默丢弃）
            numeric = any(p.kind in ("double_in", "double_out",
                                      "float_in", "float_out",
                                      "double_array_in", "double_array_out",
                                      "float_array_in", "float_array_out")
                          for p in params)
            if not numeric:
                # ★ **rev5：非数值入口也要有归属**（不静默）⇒ 进清单并写明理由。
                non_numeric.append(name)
                reasons[name] = "；".join(shape_reasons(cand))
                continue
            n_numeric += 1
            # 可探测形态：03 篇 §8.1 的规范形态——XmStatus 返回、恰好一个**同档**
            # 值出参、至少一个**同档**入参、可选一个 XmErrBound 误差界出参。
            # ★ **不得混档**：一个入口若同时有 double 与 float 形参 ⇒ 两档都不合
            #   规 ⇒ 归「形态不支持」（**列出来**），不许塞进任一档凑数。
            n_err = len([p for p in params if p.kind == "err"])
            no_unsupported = all(p.kind != "unsupported" for p in params)
            shape_f64 = (ret == "XmStatus" and cand.n_double_out == 1
                         and cand.n_double_in >= 1
                         and cand.n_float_in == 0 and cand.n_float_out == 0
                         and cand.n_array_params == 0
                         and n_err <= 1 and no_unsupported)
            shape_f32 = (ENABLE_F32 and ret == "XmStatus" and cand.n_float_out == 1
                         and cand.n_float_in >= 1
                         and cand.n_double_in == 0 and cand.n_double_out == 0
                         and cand.n_array_params == 0
                         and n_err <= 1 and no_unsupported)
            shape_ok = shape_f64 or shape_f32
            if not shape_ok:
                unsupported.append(name)
                reasons[name] = "；".join(shape_reasons(cand))
                continue
            cand_map[name] = cand
    cands = [cand_map[k] for k in sorted(cand_map)]
    return Discovery(cands, sorted(unsupported), sorted(non_numeric), reasons,
                     n_headers, n_declared, n_impl, n_numeric, n_declared - n_impl)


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


# ── f32 位模式与「正确舍入到 f32」（rev4）──────────────────────────────────
#
# ★ **为什么要自己实现**：本门禁要判「f32 档结果 == f64 档结果**正确舍入到
#   f32**」⇒ 参考值必须**独立于被测代码**⇒ 不能用「先转 float 再看位模式」这种
#   双重舍入路径（那正是公开头声明的全域 ~2^-29 错舍入的来源）⇒ 这里用
#   **精确有理数 + 整数运算**做**单次**舍入（平局取偶）。
# ★ **为什么不用 struct.pack('f')**：那是 C 的 (float)double 转换，行为依赖
#   平台/libm ⇒ 不是「可复核的参考」⇒ 自证无法钉住 ⇒ 改用纯整数有理数算术。

F32_SIGN = 0x80000000
F32_INF = 0x7F800000
F32_QUIET_NAN = 0x7FC00000
F32_MAX = 0x7F7FFFFF
F32_MIN_NORMAL = 0x00800000


def f64_bits_to_fraction(bits: int) -> Optional[fractions.Fraction]:
    """f64 位模式 -> 精确有理数；Inf / NaN 返回 None。"""
    sign = -1 if (bits >> 63) else 1
    exp = (bits >> 52) & 0x7FF
    man = bits & ((1 << 52) - 1)
    if exp == 0x7FF:
        return None                            # Inf / NaN 不是有限有理数
    if exp == 0:
        if man == 0:
            return fractions.Fraction(0)
        val = fractions.Fraction(man, 1 << 1074)
    else:
        val = fractions.Fraction(man + (1 << 52)) * fractions.Fraction(2) ** (exp - 1075)
    return -val if sign < 0 else val


def _odd_int_exp(fr: fractions.Fraction) -> Tuple[int, int]:
    """Fraction -> (M, E)，值 = M * 2^E，M 为**奇**整数（fr != 0）。"""
    num, den = fr.numerator, fr.denominator
    e = 0
    while den % 2 == 0:
        den //= 2
        e += 1
    assert den == 1, "分母必须是 2 的幂（IEEE 二进分数）"
    m = num
    ex = -e
    while m % 2 == 0:
        m //= 2
        ex += 1
    return m, ex


def f64_bits_to_f32_bits(bits: int) -> int:
    """f64 位模式 -> **正确舍入到 f32** 的位模式（单次舍入，平局取偶）。

    契约（写死并由自测的已知答案钉住）：
      * ±Inf -> 同号 ±Inf（0x7F800000 / 0xFF800000）；
      * NaN   -> 同号**安静 NaN**（0x7FC00000 / 0xFFC00000），**丢弃 payload**
        （payload 不可移植 ⇒ 跨平台不可复现 ⇒ 不进位级基线）；
      * 有限值上溢 -> 同号 ±Inf（round-to-nearest 溢出到无穷）；
      * 有限值下溢 -> ±0 或次正规数（平局取偶）；
      * ±0 -> 同号 ±0（**不**把 -0 归一成 +0）。
    """
    sign = (bits >> 63) << 31
    exp = (bits >> 52) & 0x7FF
    man = bits & ((1 << 52) - 1)
    if exp == 0x7FF:
        if man == 0:
            return sign | F32_INF
        return sign | F32_QUIET_NAN
    val = f64_bits_to_fraction(bits)
    if val is None or val == 0:
        return sign
    neg = val < 0
    av = -val if neg else val
    m, ex = _odd_int_exp(av)
    # 无偏指数 E：值 = M * 2^ex，M 有 L 位 ⇒ 值 ∈ [2^(ex+L-1), 2^(ex+L))
    L = m.bit_length()
    e_unbiased = ex + L - 1
    if e_unbiased > 127:
        return sign | F32_INF                 # 上溢 -> 无穷
    if e_unbiased >= -126:
        # 正规数：取 24 位有效数（平局取偶）
        shift = L - 24
        if shift > 0:
            q = m >> shift
            rem = m - (q << shift)
            half = 1 << (shift - 1)
            if rem > half or (rem == half and (q & 1)):
                q += 1
            if q == (1 << 24):
                q >>= 1
                e_unbiased += 1
                if e_unbiased > 127:
                    return sign | F32_INF
        else:
            q = m << (-shift)
        return sign | ((e_unbiased + 127) << 23) | (q - (1 << 23))
    # 次正规数：格点 2^-149
    sh = ex + 149
    if sh >= 0:
        q = m << sh
    else:
        s = -sh
        q = m >> s
        rem = m - (q << s)
        half = 1 << (s - 1)
        if rem > half or (rem == half and (q & 1)):
            q += 1
    if q >= (1 << 23):
        return sign | F32_MIN_NORMAL          # 进位到最小正规数
    return sign | q


def f32_bits(x: float) -> int:
    """double 值 -> 正确舍入到 f32 的位模式（供**输入**生成用）。"""
    return f64_bits_to_f32_bits(f64_bits(x))


def is_f32_nan(bits: int) -> bool:
    """该 f32 位模式是不是 NaN。"""
    return (bits & 0x7F800000) == 0x7F800000 and (bits & 0x007FFFFF) != 0


def f32_ordinal(bits: int) -> int:
    """f32 位模式 -> 单调整数序（负数取负的幅值）。

    为什么这样映射：浮点位模式的**幅值序**在同号内与整数码同序 ⇒ 差值即
    ulp 距离；跨号时符号相反 ⇒ 距离必然巨大 ⇒ 正确地判为「差很远」。
    ±0 都映射到 0 ⇒ ±0 之间的距离是 0（正确：它们数值相等）。
    """
    mag = bits & 0x7FFFFFFF
    return -mag if (bits >> 31) else mag


def f32_ulp_distance(a: int, b: int) -> Optional[int]:
    """两个 f32 位模式的 ulp 距离；任一为 NaN 则不可比 => None。"""
    if is_f32_nan(a) or is_f32_nan(b):
        return None
    return abs(f32_ordinal(a) - f32_ordinal(b))


def decide_f32_deviation_budget(n_pairs: int) -> int:
    """f32 同源比对的**偏离预算**（Δ>0 ulp32 的点数上限）。

    依据：公开头 `include/XMath/Special/Elementary.h` 声明「双重舍入（f64→f32）
    会在 f32 全域上产生约 2^-29 概率的错舍入」⇒ 单点偏离的期望概率 2^-29 ⇒
    阈值取 2^-20（= 2^9 倍余量）⇒ 预算 = max(1, floor(n × 2^-20))。
    「至少 1」：容得下**一处**双重舍入命中（n=90 时期望 1.6e-7），但**不容忍**
    系统性 1 ulp 偏差（那类缺陷命中 ~50% 的点 ⇒ 远超预算 ⇒ 必被抓）。
    """
    if n_pairs <= 0:
        return 0
    return max(1, int(n_pairs * (2.0 ** F32_DEVIATION_BUDGET_EXP)))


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


# ── f32 档的输入集与调用元组（rev4）────────────────────────────────────────

def float_inputs(cand: Candidate, t_index: int, seed_name: str) -> List[int]:
    """第 t_index 个调用元组里，各 **float** 入参的 32 位位模式。

    `seed_name`：PRNG 的种子名。**成对入口用 f64 兄弟的名字**⇒ f32 档与 f64 档
    采样**同一批点**（f32 档先把点舍入到 f32）⇒ 「两档同源」在原始 dump 里
    也看得见（不是两套互不相干的随机点）。
    """
    n = cand.n_float_in
    if t_index == 0:
        return [f32_bits(CONST_INPUTS[j % len(CONST_INPUTS)]) for j in range(n)]
    if t_index <= N_RANDOM_TUPLES:
        seed = PRNG_SEED ^ zlib.crc32(seed_name.encode("utf-8"))
        rnd = random_values(seed, N_RANDOM_TUPLES * n)
        base = (t_index - 1) * n
        return [f32_bits(rnd[base + j]) for j in range(n)]
    # 末位元组：NaN 入参（03 篇 §5.1 要求判坏参数，路径必须是确定的）
    return [f32_bits(NAN_INPUT if j == 0 else 1.0) for j in range(n)]


def arg_tuples32(cand: Candidate, seed_name: str) -> List[List[int]]:
    """f32 档入口的全部调用元组（float 入参给 32 位位模式，int 入参给整数值）。"""
    out: List[List[int]] = []
    n_tuples = 1 + N_RANDOM_TUPLES + 1
    for t in range(n_tuples):
        flt = float_inputs(cand, t, seed_name)
        args: List[int] = []
        f_idx = 0
        i_idx = 0
        for p in cand.params:
            if p.kind == "float_in":
                args.append(flt[f_idx])
                f_idx += 1
            elif p.kind == "int_in":
                args.append((i_idx + t) % 4)
                i_idx += 1
        out.append(args)
    return out


def sibling_of(cand: Candidate, cands64: Dict[str, Candidate]) -> Optional[Candidate]:
    """f32 档入口的 **f64 档兄弟入口**（命名约定：去掉结尾的 'F'）。

    判据：兄弟存在 ∧ double 入参个数 == float 入参个数 ∧ int 入参个数相同 ∧
    兄弟是「单 double 值出参」⇒ 才能在**同一个输入**上对照。
    找不到兄弟 ⇒ 该 f32 入口**仍然进测量面**（测跨构型位级可复现），只是
    **没有同源参考**⇒ 门禁会**把它列出来**（不许静默）。
    """
    if not cand.name.endswith("F"):
        return None
    sib = cands64.get(cand.name[:-1])
    if sib is None:
        return None
    if sib.n_double_in != cand.n_float_in:
        return None
    if sib.n_int_in != cand.n_int_in:
        return None
    if sib.n_double_out != 1:
        return None
    return sib


# ── 探针源码生成 ───────────────────────────────────────────────────────────

def gen_probe(cands: Sequence[Candidate]) -> str:
    """生成 **f64 档**探针源码（现场生成到临时目录，**绝不写仓库内**）。

    ★ **只取 f64 档候选**（rev4）：f32 档走**独立的探针**（gen_probe32）⇒ ⇒
    本函数产出的源码与 dump **逐字节不变**（f64 路径零回归的硬保证）。

    位模式一律 memcpy 到 uint64_t 再按 %016llx 打印（**不用 %a**：%a 的实现差异
    比我们要测的东西还大）。
    """
    cands = [c for c in cands if not c.is_f32]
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


def gen_probe32(cands32: Sequence[Candidate],
                cands64: Dict[str, Candidate]) -> str:
    """生成 **f32 档**探针源码（独立 TU、独立可执行文件）。

    ★ **为什么独立于 f64 探针**（两条理由，都是硬的）：
      ① **f64 dump 零扰动**：f64 探针的源码与 dump 逐字节不变 ⇒ 旧基线不受影响；
      ② **故障隔离**：f32 入口若在某个输入上崩溃 / 构建失败，**不得**拖垮 f64
      测量（否则新增一个档位就会把旧档位的覆盖也弄没）。

    ★ **dump 行格式**（字段名即宽度，自描述）：
        <函数名>|<入参位模式 8 位十六进制,逗号分隔>|st=<状态码>
        |v=<f32 值 8 位十六进制>|a=<误差界 abs 16 位>|r=<误差界 rel 16 位>
        |ref=<f64 兄弟入口在同一输入上的 double 结果 16 位 | NA>
      `v` / `a` / `r` 只在 st==XM_OK 时出现（与 f64 探针同口径）。
      `ref` 是**同源参考**：f64 档兄弟入口在**同一个 f32 输入**上的 double 结果
      ⇒ 门禁在 Python 侧把它**正确舍入到 f32**（单次舍入）后与 `v` 比对。
    """
    heads: List[str] = []
    for c in cands32:
        if c.header not in heads:
            heads.append(c.header)
    sibs: Dict[str, Optional[Candidate]] = {}
    for c in cands32:
        sib = sibling_of(c, cands64)
        sibs[c.name] = sib
        if sib is not None and sib.header not in heads:
            heads.append(sib.header)
    has_err = any(c.has_err for c in cands32)
    out: List[str] = []
    out.append("// 自动生成（tools/gates/bitwise.py，门禁 G8 f32 档）：请勿手改。")
    out.append("// 输入集固定：常量 + 定种子伪随机；f32 位模式以 8 位十六进制常量内嵌。")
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
    out.append("inline uint64_t xm_bits64(double v)")
    out.append("{")
    out.append("    uint64_t u = 0;")
    out.append("    std::memcpy(&u, &v, sizeof u);")
    out.append("    return u;")
    out.append("}")
    out.append("inline uint32_t xm_bits32(float v)")
    out.append("{")
    out.append("    uint32_t u = 0;")
    out.append("    std::memcpy(&u, &v, sizeof u);")
    out.append("    return u;")
    out.append("}")
    out.append("inline float xm_from32(uint32_t u)")
    out.append("{")
    out.append("    float v = 0.0f;")
    out.append("    std::memcpy(&v, &u, sizeof v);")
    out.append("    return v;")
    out.append("}")
    out.append("inline void xm_emit32(const char* fn, const uint32_t* a, int n, int st,")
    out.append("                     const float* v, const double* ea, const double* er,")
    out.append("                     const double* v64, int st64)")
    out.append("{")
    out.append("    std::printf(\"%s|\", fn);")
    out.append("    for (int i = 0; i < n; ++i) {")
    out.append("        if (i > 0) { std::printf(\",\"); }")
    out.append("        std::printf(\"%08x\", a[i]);")
    out.append("    }")
    out.append("    std::printf(\"|st=%d\", st);")
    out.append("    if (st == XM_OK) {")
    out.append("        std::printf(\"|v=%08x\", xm_bits32(*v));")
    out.append("        if (ea != 0) {")
    out.append("            std::printf(\"|a=%016llx|r=%016llx\",")
    out.append("                        static_cast<unsigned long long>(xm_bits64(*ea)),")
    out.append("                        static_cast<unsigned long long>(xm_bits64(*er)));")
    out.append("        }")
    out.append("    }")
    out.append("    if (v64 != 0 && st64 == XM_OK) {")
    out.append("        std::printf(\"|ref=%016llx\", static_cast<unsigned long long>(xm_bits64(*v64)));")
    out.append("    } else {")
    out.append("        std::printf(\"|ref=NA\");")
    out.append("    }")
    out.append("    std::printf(\"\\n\");")
    out.append("}")
    out.append("}  // namespace")
    out.append("")
    out.append("int main()")
    out.append("{")
    for c in cands32:
        sib = sibs[c.name]
        seed_name = sib.name if sib is not None else c.name
        for t_index, args in enumerate(arg_tuples32(c, seed_name)):
            out.append("    // %s #%d" % (c.name, t_index))
            out.append("    {")
            if args:
                vals = ", ".join("0x%08xU" % v for v in args)
                out.append("        const uint32_t a[%d] = { %s };" % (len(args), vals))
                a_ref = "a"
            else:
                a_ref = "0"
            out.append("        float v = -1.0f;")
            if c.has_err:
                out.append("        XmErrBound e; e.abs = -1.0; e.rel = -1.0;")
                err_args = "&e.abs, &e.rel"
            elif has_err:
                # 该函数没有误差界出参，但本 TU 用了带误差界的 emit => 给一个哨兵。
                out.append("        XmErrBound e0; e0.abs = -1.0; e0.rel = -1.0;")
                err_args = "0, 0"
            else:
                err_args = "0, 0"
            # 本函数自己的调用：float 入参 / float 值出参。
            call_args: List[str] = []
            float_pos: List[int] = []
            int_pos: List[int] = []
            arg_vals: List[int] = []
            for p in c.params:
                if p.kind == "float_in":
                    float_pos.append(len(arg_vals))
                    call_args.append("xm_from32(a[%d])" % len(arg_vals))
                    arg_vals.append(0)
                elif p.kind == "int_in":
                    int_pos.append(len(arg_vals))
                    call_args.append("%d" % args[len(arg_vals)])
                    arg_vals.append(0)
                elif p.kind == "float_out":
                    call_args.append("&v")
                elif p.kind == "err":
                    call_args.append("&e" if c.has_err else "&e0")
            out.append("        XmStatus st = %s(%s);" % (c.name, ", ".join(call_args)))
            # 同源参考：f64 档兄弟入口，在**同一个 f32 输入**上再算一遍。
            if sib is not None:
                out.append("        double v64 = -1.0;")
                if sib.has_err:
                    out.append("        XmErrBound e64; e64.abs = -1.0; e64.rel = -1.0;")
                    sib_err = "&e64"
                else:
                    sib_err = "0"
                sib_args: List[str] = []
                f_i = 0
                i_i = 0
                for p in sib.params:
                    if p.kind == "double_in":
                        sib_args.append("(double)xm_from32(a[%d])" % float_pos[f_i])
                        f_i += 1
                    elif p.kind == "int_in":
                        sib_args.append("%d" % args[int_pos[i_i]])
                        i_i += 1
                    elif p.kind == "double_out":
                        sib_args.append("&v64")
                    elif p.kind == "err":
                        sib_args.append(sib_err)
                out.append("        XmStatus st64 = %s(%s);" % (sib.name, ", ".join(sib_args)))
                ref_expr = "&v64, static_cast<int>(st64)"
            else:
                ref_expr = "0, 0"
            out.append("        xm_emit32(\"%s\", %s, %d, static_cast<int>(st), &v, %s, %s);"
                       % (c.name, a_ref, len(args), err_args, ref_expr))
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
    """找一个可用的 C++ 编译器。找不到 \u21d2 门禁 SKIPPED（不是通过）。"""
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
    """公共旗串（语言/纪律/浮点纪律旗 + **构建期编译定义镜像**，rev6）。

    ★ **rev6**：构建期编译定义镜像**必须**在公共旗串里 ⇒ 三个构型（A/B/C）
      拿到**完全相同**的定义 ⇒ 定义不是变量 ⇒ 不会污染 A vs B 的合规比对，
      也不会让 A vs C 的对照差异"多出与 FMA 无关的一项"。
    """
    if family == "msvc":
        return list(MSVC_COMMON) + build_def_flags("msvc")
    flags = list(GCC_COMMON) + build_def_flags("gcc")
    if platform.machine().lower() in X86_NAMES:
        flags += GCC_FP_X86
    return flags


def fma_flags(family: str) -> List[str]:
    """**显式**打开 FMA 指令集的旗串（**按目标架构**；非 x86 返回空）。

    ★ 为什么按架构分列（rev5，A-024）：
      - **x86**（x86_64/amd64/i386/i686/x86）：FMA **不在**基线指令集里 ⇒
        必须显式加 `-mfma`（GCC）/ `/arch:AVX2`（MSVC）⇒ 否则
        `-ffp-contract=on` 是**空旗**（实测：汇编与 `-ffp-contract=off` 逐字节相同）。
      - **aarch64 等**：FMA 是**基线**指令 ⇒ `-ffp-contract=on` 即生效 ⇒
        **不加**（`-mfma` 在 aarch64 GCC 上是非法选项）。
    """
    if platform.machine().lower() not in X86_NAMES:
        return []
    return list(MSVC_FMA_X86) if family == "msvc" else list(GCC_FMA_X86)


def config_flags(family: str, key: str) -> List[str]:
    """某个构型的**专属**旗串（不含公共旗串）。

    ★ **rev5（A-024）**：对照构型（C）追加**显式**的 FMA 指令集旗串 ⇒
      否则对照构型**没有 FMA** ⇒ 对照恒等 ⇒ **假绿**。
    """
    table = MSVC_CFG if family == "msvc" else GCC_CFG
    flags = list(table[key])
    if key == "C":
        flags += fma_flags(family)
    return flags


def config_all_flags(family: str, key: str) -> List[str]:
    return common_flags(family) + config_flags(family, key)


def collect_cmake_defined_macros(root: str) -> Set[str]:
    """扫出**构建系统下发**的编译期宏名（`cmake/**/*.cmake` 里形如 `XM_NAME=` 的行）。

    ★ **口径**：`add_compile_definitions` / `target_compile_definitions` 的实参
      形如 `XM_<NAME>=...` 且**位于行首** ⇒ 用 `RE_CMAKE_DEF` 收取。
      ⇒ `set(...)` / `if(...)` / `option(...)` 这三类
      **不是定义**的行不会被误收（实测：整个 cmake/ 树按此式收到 16 个真定义）。
    """
    names: Set[str] = set()
    cmake_dir = os.path.join(root, "cmake")
    for dirpath, _dirs, files in os.walk(cmake_dir):
        for fname in sorted(files):
            if not fname.endswith(".cmake"):
                continue
            try:
                text = xmfs.read_text(os.path.join(dirpath, fname))
            except OSError:
                continue
            for m in RE_CMAKE_DEF.finditer(text):
                names.add(m.group(1))
    return names


def check_build_defs_mirror(defined: Set[str]) -> List[str]:
    """构建期宏**镜像漂移**检查：返回「构建下发、但本门禁既未镜像也未显式豁免」的宏名。

    ★ **为什么要有这道检查（rev6）**：rev6 的实测失效案例证明——**构建期宏一漂移，
      门禁就可能"哑火"**（探针编译失败 ⇒ SKIPPED ⇒ 什么都没测）⇒ 而 SKIPPED 在
      `required=false` 下**不阻断** ⇒ 故障可以潜伏很久（本次潜伏了整整一个波次：
      R11 合入 GPU 层 ⇒ R12 波开工时门禁已在 SKIPPED 状态）。
      ⇒ 这道检查把"哑火"变成"**每次跑都报出来的漂移告警**"。

    ★ **返回空 = 无漂移**（不是"没查过"）：扫描面 = `cmake/**/*.cmake` 全树。
    """
    known = set(BUILD_DEF_NAMES) | set(BUILD_DEFS_NOT_MIRRORED)
    return sorted(defined - known)


class BuildResult(NamedTuple):
    ok: bool
    lines: List[str]
    obj_sizes: Dict[str, int]
    asm_text: str
    commands: List[str]
    log: str
    # ── rev4：f32 档（**独立探针**；失败**不牵连** f64 测量）──────────────
    ok32: bool = False
    lines32: Sequence[str] = ()
    log32: str = ""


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
                 srcs: Sequence[str], probe_text: str,
                 probe_text32: str = "") -> BuildResult:
    """构建一个构型：canary（自证）+ 库源文件 + 探针，跑出 dump。

    ★ **rev4：两个探针**：`probe_text`（f64 档）与 `probe_text32`（f32 档）
      **各自独立编译、链接、运行**（共用同一批库目标文件）⇒
      ① f64 dump 的内容与行序**零扰动**；
      ② **f32 探针构建失败或运行崩溃不牵连 f64 测量**（否则新增一个档位就会
      把旧档位的覆盖也一起弄没——那正是本单要消除的那类盲区）。
    """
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

    # ── ⑥ f32 档探针（rev4）：**独立**编译 / 链接 / 运行；失败只记 f32 的账 ──
    if not probe_text32:
        return BuildResult(True, lines, obj_sizes, asm_text, commands, out,
                           True, (), "")
    probe32_cpp = os.path.join(cfg_dir, "probe32.cpp")
    with open(probe32_cpp, "w", encoding="utf-8", newline="\n") as f:
        f.write(probe_text32)
    probe32_obj = os.path.join(cfg_dir, "probe32.obj" if comp.family == "msvc"
                               else "probe32.o")
    if comp.family == "msvc":
        argv = [comp.exe, "/nologo", "/c", probe32_cpp, "/Fo" + probe32_obj,
                "/I" + inc, "/I" + src_inc] + common + cfgf
    else:
        argv = [comp.exe, "-c", probe32_cpp, "-o", probe32_obj,
                "-I", inc, "-I", src_inc] + common + cfgf
    commands.append(" ".join(argv))
    rc, out = run_cmd(argv, cwd=cfg_dir)
    if rc != 0:
        return BuildResult(True, lines, obj_sizes, asm_text, commands, "",
                           False, (), out)
    exe32_path = os.path.join(cfg_dir, "probe32.exe" if os.name == "nt" else "probe32")
    if comp.family == "msvc":
        argv = [comp.exe, "/nologo"] + objs + [probe32_obj, "/Fe:" + exe32_path]
    else:
        argv = [comp.exe] + objs + [probe32_obj, "-o", exe32_path, "-lm"]
    commands.append(" ".join(argv))
    rc, out = run_cmd(argv, cwd=cfg_dir)
    if rc != 0:
        return BuildResult(True, lines, obj_sizes, asm_text, commands, "",
                           False, (), out)
    rc, out = run_cmd([exe32_path], cwd=cfg_dir)
    if rc != 0:
        return BuildResult(True, lines, obj_sizes, asm_text, commands, "",
                           False, (), out)
    lines32 = [ln for ln in out.split("\n") if ln.strip()]
    return BuildResult(True, lines, obj_sizes, asm_text, commands, out,
                       True, lines32, "")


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


# ── 逐族读数（rev5）：把「差异」翻译成「哪个族、差多少 ulp」────────────────
#
# ★ **为什么需要**：对照（A vs C）的差异若只报「共 N 行不同」，读者无法回答
#   派工单的问题「**哪些族**位级一致、哪些不一致、**差多少 ulp**、为什么」⇒
#   ⇒ 必须**逐族**聚合（且 ulp 距离要**按档位**算：f64 用 64 位、f32 用 32 位）。

RE_VALUE_FIELD = re.compile(r"\|v=([0-9a-f]+)")


def family_of(func_name: str) -> str:
    """函数名 -> **族**（前缀到首个下划线；如 `XmSpecial_Sin` -> `XmSpecial`）。"""
    return func_name.split("_", 1)[0] if "_" in func_name else func_name


def is_f64_nan(bits: int) -> bool:
    """该 f64 位模式是不是 NaN。"""
    return ((bits & 0x7FF0000000000000) == 0x7FF0000000000000
            and (bits & 0x000FFFFFFFFFFFFF) != 0)


def f64_ordinal(bits: int) -> int:
    """f64 位模式 -> 单调整数序（负数取负的幅值；与 f32 同款口径）。"""
    mag = bits & 0x7FFFFFFFFFFFFFFF
    return -mag if (bits >> 63) else mag


def f64_ulp_distance(a: int, b: int) -> Optional[int]:
    """两个 f64 位模式的 ulp 距离；NaN 不可比 => None。"""
    if is_f64_nan(a) or is_f64_nan(b):
        return None
    return abs(f64_ordinal(a) - f64_ordinal(b))


def value_ulp_distance(a_line: str, b_line: str, width: int) -> Optional[int]:
    """两侧 dump 行的 `v=` 字段之间的 ulp 距离（不可比 => None）。

    `width`：64 = f64 档（16 位十六进制）；32 = f32 档（8 位十六进制）。
    """
    ma = RE_VALUE_FIELD.search(a_line)
    mb = RE_VALUE_FIELD.search(b_line)
    if ma is None or mb is None:
        return None
    ha, hb = ma.group(1), mb.group(1)
    if width == 32:
        if len(ha) != 8 or len(hb) != 8:
            return None
        return f32_ulp_distance(int(ha, 16), int(hb, 16))
    if len(ha) != 16 or len(hb) != 16:
        return None
    return f64_ulp_distance(int(ha, 16), int(hb, 16))


class FamilyDiff(NamedTuple):
    """一个族在对照比对里的差异读数。"""

    family: str
    n_points: int             # 差异点数
    n_funcs: int              # 受影响的函数数
    max_ulp: Optional[int]    # 最大 ulp 距离（None = 无可比的值位）
    funcs: List[str]          # 受影响的函数（去重、排序）


def aggregate_by_family(items: Sequence[DiffItem], width: int) -> List[FamilyDiff]:
    """把差异项**逐族**聚合（width = 64 \u21d2 f64 档；32 \u21d2 f32 档）。"""
    n_points: Dict[str, int] = {}
    funcs: Dict[str, Set[str]] = {}
    max_ulp: Dict[str, Optional[int]] = {}
    for item in items:
        if item.kind != "changed":
            continue
        fn = item.func()
        fam = family_of(fn)
        n_points[fam] = n_points.get(fam, 0) + 1
        funcs.setdefault(fam, set()).add(fn)
        d = value_ulp_distance(item.a, item.b, width)
        if d is None:
            max_ulp.setdefault(fam, None)
            continue
        cur = max_ulp.get(fam)
        max_ulp[fam] = d if cur is None else max(cur, d)
    return [FamilyDiff(fam, n_points[fam], len(funcs[fam]), max_ulp.get(fam),
                       sorted(funcs[fam])) for fam in sorted(n_points)]


def print_family_table(title: str, rows: Sequence[FamilyDiff]) -> None:
    """打印逐族差异表（**族 / 差异点数 / 受影响函数数 / 最大 ulp**）。"""
    if not rows:
        print("    %s: 无差异" % title)
        return
    print("    %s:" % title)
    for r in rows:
        ulp = "不可比" if r.max_ulp is None else "%d ulp" % r.max_ulp
        print("      %-14s 差异点 %3d；受影响函数 %2d；最大偏离 %s；函数: %s"
              % (r.family, r.n_points, r.n_funcs, ulp,
                 "、".join(r.funcs[:6]) + ("…" if len(r.funcs) > 6 else "")))


def flip_one_bit(line: str) -> str:
    """把一行 dump 的十六进制位模式翻一位（自测用的反例构造）。

    ★ **宽度自适应**（rev4）：f64 档的 `v=` 是 16 位十六进制、f32 档是 8 位 ⇒
      判据必须**按实际宽度**取字段，否则 f32 行会被误翻到误差界字段上去。
    """
    m = re.search(r"\|v=([0-9a-f]+)", line)
    if m is not None and len(m.group(1)) in (8, 16):
        digits = list(m.group(1))
        pos = 0
        for i, ch in enumerate(digits):
            if ch != "0":
                pos = i
                break
        digits[pos] = "0" if digits[pos] != "0" else "1"
        return line[:m.start(1)] + "".join(digits) + line[m.end(1):]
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


# ── f32 档：「同源」比对（rev4）────────────────────────────────────────────
#
# ★ **判据的口径与依据**：
#   ① **逐点硬判据（T1）**：f32 位模式与「f64 档结果**正确舍入到 f32**」的位模式
#      **相同**，或相差 **≤ 1 ulp32**。
#      为什么容得下 1 ulp32：公开头 `include/XMath/Special/Elementary.h` 声明
#      「双重舍入（f64→f32）会在 f32 全域上产生约 2^-29 概率的错舍入」⇒
#      「位模式恒等」在**全域上不成立**⇒ 逐位恒等会**假红**⇒ 取 ≤ 1 ulp32。
#      （W-N5b 实测：17623 个样本上「双重舍入 vs 单次舍入」的差异点数 = 0，期望
#      命中 ≈ 3.3e-5 ⇒ 样本量不足以证实全域等价 ⇒ 不能用恒等。）
#   ② **偏离预算（T2）**：Δ>0 的点数 ≤ 预算（max(1, floor(n×2^-20))）。
#      为什么需要它：T1 **看不见**「系统性 1 ulp 偏差」（DdToFloat 那类缺陷逐点
#      都只有 1 ulp）⇒ 只看 T1 的话，一个 49.4% 的 f32 档舍入缺陷会**全绿**
#      ⇒ ⇒ 必须另有一条能抓「系统性」的判据。预算取 2^-20（= 2^9 倍于文档声明
#      的 2^-29）⇒ 双重舍入几乎不可能超预算，而系统性偏差必然超。
#
# ★ **参考值是独立实现的**：参考位模式 = f64 参考值（探针在**同一输入**上取到的
#   double 结果）经 `f64_bits_to_f32_bits` **单次正确舍入**（精确有理数 + 整数
#   运算）⇒ **不复用被测代码**⇒ 不是自证循环。

RE_F32_LINE = re.compile(
    r"^(?P<fn>[^|]+)\|(?P<args>[^|]*)\|st=(?P<st>-?\d+)"
    r"(?:\|v=(?P<v>[0-9a-f]{8}))?"
    r"(?:\|a=(?P<a>[0-9a-f]{16})\|r=(?P<r>[0-9a-f]{16}))?"
    r"(?:\|ref=(?P<ref>[0-9a-f]{16}|NA))?$")


class F32SrcResult(NamedTuple):
    """f32「同源」比对结果。"""

    n_lines: int
    n_pairs: int                     # 可比点（f32 值与参考值都在）
    n_exact: int                     # 逐位全等
    n_ulp1: int                      # 差 1 ulp32
    violations: List[Tuple[str, int, int, int]]   # (函数名, f32位, 参考位, 距离)
    n_no_ref: int                    # 没有同源参考（无兄弟 / 兄弟调用失败）
    n_no_value: int                  # f32 调用本身返回非 OK
    n_nan: int                       # 参考值是 NaN ⇒ 不可比
    budget: int                      # 偏离预算（Δ>0 的点数上限）
    per_func: Dict[str, int]         # 逐函数偏离点数
    # ★ **rev5：逐族读数**——族 -> (可比点, 逐位全等, 偏离点数)
    #   为什么按族分列：派工单问的是「**哪些族**能证到 ≤ 1 ulp32、哪些族
    #   因二次舍入**不能**证『单次舍入』」⇒ 逐函数太散、总数太粗 ⇒ 按族分列。
    per_family: Dict[str, Tuple[int, int, int]]

    @property
    def n_deviating(self) -> int:
        return self.n_ulp1 + len(self.violations)

    @property
    def t1_ok(self) -> bool:
        """逐点硬判据：不得有 Δ>1 ulp32 的点。"""
        return not self.violations

    @property
    def t2_ok(self) -> bool:
        """偏离预算：Δ>0 的点数不得超预算。"""
        return self.n_deviating <= self.budget


def check_f32_source(lines: Sequence[str]) -> F32SrcResult:
    """f32 dump 行 -> 「f32 与 f64 同源」比对结果。"""
    n_lines = 0
    n_pairs = 0
    n_exact = 0
    n_ulp1 = 0
    violations: List[Tuple[str, int, int, int]] = []
    n_no_ref = 0
    n_no_value = 0
    n_nan = 0
    per_func: Dict[str, int] = {}
    per_family: Dict[str, Tuple[int, int, int]] = {}
    for raw in lines:
        ln = raw.strip()
        if not ln:
            continue
        n_lines += 1
        m = RE_F32_LINE.match(ln)
        if m is None:
            n_no_ref += 1
            continue
        fn = m.group("fn")
        vhex = m.group("v")
        refhex = m.group("ref")
        if vhex is None:
            n_no_value += 1
            continue
        if refhex is None or refhex == "NA":
            n_no_ref += 1
            continue
        v_bits = int(vhex, 16)
        if is_f32_nan(v_bits):
            n_nan += 1
            continue
        ref_bits = f64_bits_to_f32_bits(int(refhex, 16))
        if is_f32_nan(ref_bits):
            n_nan += 1
            continue
        dist = f32_ulp_distance(v_bits, ref_bits)
        if dist is None:
            n_nan += 1
            continue
        n_pairs += 1
        fam = family_of(fn)
        fp = per_family.get(fam, (0, 0, 0))
        if dist == 0:
            n_exact += 1
            per_family[fam] = (fp[0] + 1, fp[1] + 1, fp[2])
        elif dist == 1:
            n_ulp1 += 1
            per_func[fn] = per_func.get(fn, 0) + 1
            per_family[fam] = (fp[0] + 1, fp[1], fp[2] + 1)
        else:
            violations.append((fn, v_bits, ref_bits, dist))
            per_func[fn] = per_func.get(fn, 0) + 1
            per_family[fam] = (fp[0] + 1, fp[1], fp[2] + 1)
    budget = decide_f32_deviation_budget(n_pairs)
    return F32SrcResult(n_lines, n_pairs, n_exact, n_ulp1, violations,
                         n_no_ref, n_no_value, n_nan, budget, per_func,
                         per_family)


# ── 判定辅助（**不许留死代码**：下面每个函数都被主流程或自测真实调用）──────
#
# ⚠ **2026-10-24 复核整改**：本段落原来还有一个 decide_baseline（把"基线缺失
#   且未 --write"映射成退出码 3），而**主流程一次都不调它** ⇒ 它只被自测 S5
#   引用 ⇒ **S5 钉的是死代码** ⇒ 一段"看起来被测、其实没生效"的判据。
#   **教训**：自测断言钉住的是**函数**，不是**行为**——断言必须落在主流程真正
#   走的路径上，否则门禁可以在"被测的是死代码"的状态下全绿。
#   ⇒ 该函数已删除；基线处置的**唯一真源**是 decide_baseline_action（见下）。

def decide_scan_surface(n_probeable: int) -> Optional[int]:
    """扫描面为空 \u21d2 退出码 2（SKIPPED，**不等于通过**）。"""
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


# ── 对照构型的 **FMA 落地自证**（rev5，A-024）──────────────────────────────
#
# ★ **为什么必须单独设一道自证**：合规自证（A vs B）只证明「两份构建**不是**
#   同一份」⇒ 它**无法**证明对照构型（C）**真的有 FMA**。旧版对照构型正是
#   栽在这里：`-ffp-contract=on` 是**空旗**（目标指令集不含 FMA）⇒ C 与 B
#   的目标码**逐字节相同** ⇒ 对照恒等 ⇒ **假绿**，而门禁当时**照样绿灯**
#   （合规比对 A vs B 通过 ⇒ 判 OK）。
#   ⇒ 判据必须是**机械的**：**扫描 canary 汇编里有没有 FMA 指令**。
#   ⇒ 没有 ⇒ 对照**无意义** ⇒ 判红（不是"没差异 \u21d2 通过"）。

def detect_fma(asm_text: str, machine: Optional[str] = None) -> bool:
    """汇编文本里**有没有** FMA 指令（对照构型落地的机械判据）。

    助记符按目标架构分列（FMA_MNEMONICS_X86 / FMA_MNEMONICS_ARM）：
    x86 的 `vfmadd132sd` **含有**子串 `fmadd` ⇒ 不分列就会在 x86 上误命中
    ARM 的键（反之亦然）⇒ 分列是**必需**的，不是风格问题。
    """
    if not asm_text:
        return False
    mach = (machine or platform.machine()).lower()
    keys = FMA_MNEMONICS_X86 if mach in X86_NAMES else FMA_MNEMONICS_ARM
    low = asm_text.lower()
    for key in keys:
        # `\b` + 键 ⇒ 命中 `vfmadd132sd` / `fmadd` 等助记符前缀。
        if re.search(r"\b%s" % re.escape(key), low):
            return True
    return False


def decide_fma_selfproof(fma_landed: bool) -> int:
    """对照构型的 FMA 落地自证：没有 FMA 指令 ⇒ 对照无意义 ⇒ 判红。

    返回 0 = FMA 已落地（对照有意义）；1 = 未落地（**假绿**防护 ⇒ 判红）。
    """
    return EXIT_PASS if fma_landed else EXIT_FAIL


# ── 基线 ───────────────────────────────────────────────────────────────────

def baseline_path(root: str, key: str) -> str:
    return os.path.join(root, BASELINE_REL.replace("/", os.sep),
                        "%s.txt" % BASELINE_NAMES[key])


def f32_baseline_path(root: str, key: str) -> str:
    """f32 档基线路径（rev4）：**独立文件** \u21d2 不污染 f64 档三份基线的语义。"""
    return os.path.join(root, BASELINE_REL.replace("/", os.sep),
                        "%s.txt" % F32_BASELINE_NAMES[key])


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


class BaselineOutcome(NamedTuple):
    """一批基线的处置结果。"""

    pending: List[Tuple[str, str, Sequence[str], str]]   # 待落盘（name, path, lines, 动作）
    missing: List[str]
    refused: List[str]
    diff: List[str]


def process_baselines(root: str, cache: xmfs.XmSourceCache,
                      names: Dict[str, str], paths: Dict[str, str],
                      lines_by_key: Dict[str, Sequence[str]],
                      rules: Sequence[AllowRule], pair_prefix: str,
                      write: bool, compliance_ok: bool,
                      used_rules: Set[int], label: str,
                      write_gate_ok: bool = True,
                      write_gate_reason: str = "") -> BaselineOutcome:
    """处理一批基线（f64 档与 f32 档共用本实现 ⇒ 两档的处置口径一致）。

    `write_gate_ok`：**额外的写入门禁**（rev4 用）。f32 档额外要求「f32 同源
    比对通过」才允许写 ⇒ **f32 档有系统性偏差时拒绝把结果拍成基线**
    （否则会把缺陷固化成"标准答案"）。
    """
    pending: List[Tuple[str, str, Sequence[str], str]] = []
    missing: List[str] = []
    refused: List[str] = []
    diff: List[str] = []
    for key in CONFIG_KEYS:
        name = names[key]
        path = paths[key]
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
            if act == "create" and not write_gate_ok:
                act = "refuse"
                refused.append(name)
                print("  基线 %s: **缺失**；%s，拒绝 --write"
                      "（不把有缺陷的状态固化成基线）" % (name, write_gate_reason))
                continue
            if act == "create":
                pending.append((name, path, lines_by_key[key], "create"))
                print("  基线 %s: **缺失** \u21d2 合规比对通过 \u21d2 将按 --write 新建"
                      "（全部校验通过后才落盘）" % name)
            elif act == "refuse":
                refused.append(name)
                print("  基线 %s: **缺失**；合规比对已失败，拒绝 --write"
                      "（不把不一致状态固化成基线）" % name)
            else:
                missing.append(name)
                print("  基线 %s: **缺失**（未给 --write）%s" % (name, path))
            continue
        base_lines = [ln for ln in base_text.split("\n") if ln.strip()]
        d = compare_dumps(base_lines, lines_by_key[key],
                          "%s%s" % (pair_prefix, key), rules)
        used_rules.update(d.used)
        act = decide_baseline_action(write, compliance_ok, True, len(d.kept))
        if act == "same":
            print("  基线 %s: 与基线一致" % name)
        elif act == "overwrite" and not write_gate_ok:
            refused.append(name)
            print("  基线 %s: 与基线不一致（差异 %d 项）\u21d2 %s，拒绝 --write"
                  % (name, len(d.kept), write_gate_reason))
            for item in d.kept[:10]:
                print("    基线差异: %s" % item.text())
        elif act == "overwrite":
            pending.append((name, path, lines_by_key[key], "overwrite"))
            print("  基线 %s: 与基线不一致（差异 %d 项）\u21d2 合规比对通过 \u21d2"
                  "将按 --write 重写基线（全部校验通过后才落盘）"
                  % (name, len(d.kept)))
            for item in d.kept[:10]:
                print("    基线差异（重写前）: %s" % item.text())
        else:
            diff.append(name)
            print("  基线 %s: 与基线**不一致**（差异 %d 项）" % (name, len(d.kept)))
            for item in d.kept[:10]:
                print("    基线差异: %s" % item.text())
        for item, reason in d.exempt[:10]:
            print("    基线差异（已按允许清单豁免）: %s  理由: %s"
                  % (item.text(), reason))
    return BaselineOutcome(pending, missing, refused, diff)


# ── 主流程 ─────────────────────────────────────────────────────────────────

def run_gate(root: str, write: bool, keep_temp: bool,
             cache: Optional[xmfs.XmSourceCache] = None) -> int:
    """跑一次门禁，返回退出码。"""
    if cache is None:
        cache = new_cache()
    print("bitwise G8 位级可复现门禁")
    print("  根目录: %s" % root)
    # ★ **rev6：构建期编译定义镜像漂移检查**（先口径、再数字）。
    #   探针**直接编译库源文件** ⇒ 构建系统下发的编译期宏在探针侧也必须存在
    #   ⇒ 未镜像 ⇒ 探针可能编译失败 ⇒ 门禁 SKIPPED ⇒ 什么都没测（2026-11-15 实测形态）。
    cmake_defined = collect_cmake_defined_macros(root)
    drift = check_build_defs_mirror(cmake_defined)
    print("  构建期编译定义镜像: 构建下发 %d 个宏；本门禁未镜像且未豁免 %d 个"
          % (len(cmake_defined), len(drift)))
    if drift:
        print("    ★ **镜像漂移告警**: %s" % ", ".join(drift))
        print("    \u21d2 探针直接编译库源文件 \u21d2 未镜像的宏可能让探针编译失败 \u21d2 门禁 SKIPPED")
        print("    \u21d2 请在 tools/gates/bitwise.py 的 BUILD_DEF_VALUES 补镜像，"
              "或写进 BUILD_DEFS_NOT_MIRRORED 并写明理由")
    disc = discover(root, cache)
    cands = disc.cands
    unsupported = disc.unsupported
    n_headers = disc.n_headers
    cands64 = [c for c in cands if not c.is_f32]
    cands32 = [c for c in cands if c.is_f32]
    cands64_by_name = {c.name: c for c in cands64}
    # 已消失文件的汇总提示（**在结论之前打**：读者先知道"哪些文件没查"，
    # 再看结论，才不会把"没查"误读成"通过"）。
    hint = cache.hint()
    if hint:
        print("  %s" % hint)
    print("  扫描面: 公共头 %d 个；已实现数值函数 %d 个（f64 档 %d + f32 档 %d）；"
          "形态不支持 %d 个"
          % (n_headers, len(cands), len(cands64), len(cands32), len(unsupported)))
    # ★ **rev5：覆盖面审计（先口径、再数字）**——每个数字都写明口径 ⇒ 可复核。
    print("  覆盖面审计:")
    print("    口径：公共头 include/XMath/**/*.h 声明的 Xm* 函数（**去重**）；"
          "「数值入口」= 含 double/float 形参者（含数组形参）")
    print("    声明总数 %d；已实现 %d；声明未实现（幽灵 API，另由 ghostapi 门禁覆盖）%d"
          % (disc.n_declared, disc.n_implemented, disc.n_ghost))
    print("    数值入口 %d = 测量面 %d（f64 档 %d + f32 档 %d）+ 形态不支持 %d"
          % (disc.n_numeric, disc.n_measured, len(cands64), len(cands32),
             disc.n_numeric - disc.n_measured))
    print("    非数值入口（无数值形参 \u21d2 不在数值测量口径内）%d（**同样全量列出**）"
          % disc.n_non_numeric)
    print("    ★ 静默丢弃 %d 个（数值入口 − 测量面 − 形态不支持）\u21d2 %s"
          % (disc.n_silent_drops,
             "合格（必须为 0）" if disc.n_silent_drops == 0 else "**不合格**"))
    if unsupported:
        # ⚠ **全量列出，一行一个**（2026-10-24 修）：旧写法用 `unsupported[:20]`
        #   **截断** ⇒ 实测「形态不支持 59 个」只列出 20 个 ⇒ **39 个静默未列**
        #   ⇒ 与盒式头「形态不符者**列出来**（不许静默漏测）」直接冲突。
        #   承诺是"不许静默漏测" ⇒ 那就**全列**（不许"清单被截断却声称列全"）。
        # ★ **rev5：附理由**——只列名字不列理由 ⇒ 读者分不清「设计如此」与「缺陷」。
        print("  形态不支持（数值入口，**全量列出**以免静默漏测，共 %d 个）:"
              % len(unsupported))
        for name in unsupported:
            print("    - %s  —— %s" % (name, disc.reasons.get(name, "（无理由）")))
    if disc.non_numeric:
        print("  非数值入口（**全量列出**，共 %d 个）:" % len(disc.non_numeric))
        for name in disc.non_numeric:
            print("    - %s  —— %s" % (name, disc.reasons.get(name, "（无理由）")))
    if cands32:
        # ★ **f32 档测量面必须列出来**（rev4）：f32 档入口**不再被静默丢弃** ⇒
        #   每个 f32 入口要么在这里（可探测），要么在上面的「形态不支持」清单里。
        print("  f32 档测量面（%d 个；值位串 **8 位**十六进制）:" % len(cands32))
        for c in cands32:
            sib = sibling_of(c, cands64_by_name)
            if sib is not None:
                print("    - %s  （同源参考: %s）" % (c.name, sib.name))
            else:
                print("    - %s  （★ 无 f64 同源兄弟 \u21d2 只测跨构型位级可复现）"
                      % c.name)
    else:
        print("  f32 档测量面: 0 个")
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
    # ★ f32 档的允许差异清单**独立成文件**（rev4）：f64 档的一条宽 glob 不得
    #   静默地把 f32 档也豁免掉 ⇒ 两档的豁免必须**分别登记**。
    f32_allow_path = os.path.join(root, F32_ALLOW_REL.replace("/", os.sep))
    f32_rules, f32_allow_errors = load_allow(f32_allow_path, cache)
    for err in f32_allow_errors:
        print("  ERROR %s" % err)
    print("  编译器: %s（族 %s）" % (comp.exe, comp.family))
    print("  允许差异清单: %s（%d 条；本工具**只读**，不自动改写）"
          % (ALLOW_REL, len(rules)))
    print("  f32 允许差异清单: %s（%d 条；本工具**只读**，不自动改写）"
          % (F32_ALLOW_REL, len(f32_rules)))

    probe_text = gen_probe(cands)
    probe_text32 = gen_probe32(cands32, cands64_by_name) if cands32 else ""
    # ⚠ **集合类输入按新集合判断**（2026-10-21 补）：源文件清单是在**扫描时**取的，
    #   而构型 A 与构型 B **分两趟编译** ⇒ 中途并行组员删掉某个源文件（实测：
    #   L10 按 D-25 删掉 `src/Geometry/Internal/Angle.cpp`）⇒ 第二趟编译那个文件
    #   就是 "No such file or directory" ⇒ 探针构建失败 ⇒ 本门禁 SKIPPED
    #   ⇒ **位级可复现这件事根本没测**（而且失败原因指向"某个文件不见了"，
    #   极具误导性）。
    # ⇒ 每次构建前**重新按新集合过滤**，并把跳过的数量**报出来**
    #   （"没查"必须与"通过"可区分，01 篇 §9 第 5 条）。
    all_srcs = iter_files(root, "src", CPP_EXTS)
    print("  探针: f64 档 %d 个入口 + f32 档 %d 个入口，%d 个调用元组/函数；"
          "源码落系统临时目录"
          % (len(cands64), len(cands32), 1 + N_RANDOM_TUPLES + 1))
    tmp = tempfile.mkdtemp(prefix="xmath_bitwise_")
    try:
        builds: Dict[str, BuildResult] = {}
        f32_build_failed = False
        for key in CONFIG_KEYS:
            alive = [s for s in all_srcs if os.path.isfile(s)]
            gone = len(all_srcs) - len(alive)
            if gone:
                print("  构型 %s：源文件清单按新集合过滤（跳过 %d 个已消失的文件，"
                      "不判红）" % (key, gone))
            res = build_config(root, tmp, key, comp, alive, probe_text, probe_text32)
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
            # ★ **f32 探针失败不牵连 f64 测量**（rev4）：f32 档是**新增**的覆盖 ⇒
            #   它坏了不许把 f64 档的覆盖也一起弄没（那正是本单要消除的盲区）。
            if probe_text32 and not res.ok32:
                f32_build_failed = True
                print("    **f32 探针构建/运行失败**（f64 档测量继续；输出前 10 行）:")
                for ln in res.log32.split("\n")[:10]:
                    if ln.strip():
                        print("      %s" % ln)
            elif probe_text32:
                print("    f32 dump 行数: %d" % len(res.lines32))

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
        # ── 对照构型的 **FMA 落地自证**（rev5，A-024）────────────────────────
        # ★ 合规自证只证明「A 与 B 不是同一份构建」⇒ **证明不了 C 真的有 FMA**。
        #   旧版对照构型正栽在这里（`-ffp-contract=on` 在默认 x86-64 目标上是
        #   **空旗** ⇒ C 与 B 的目标码逐字节相同 ⇒ 对照恒等 ⇒ **假绿**）。
        fma_landed = detect_fma(builds["C"].asm_text)
        print("  对照构型 FMA 落地自证（**对照有没有意义**的前提）:")
        print("    C 构型 canary 汇编含 FMA 指令: %s"
              % ("是" if fma_landed else "否"))
        print("    C 构型旗串: %s" % " ".join(config_all_flags(comp.family, "C")))
        if decide_fma_selfproof(fma_landed) != EXIT_PASS:
            print("  ERROR 对照构型未落地 FMA \u21d2 对照恒等 \u21d2 **假绿** \u21d2 判红（不是通过）")
            print("        \u21d2 对照构型必须**显式**打开 FMA 指令集"
                  "（x86: -mfma / /arch:AVX2；aarch64: FMA 是基线指令）")
            return EXIT_FAIL
        print("    结论: FMA 已落地（对照构型有意义）")
        print("    对照自证: canary 目标码 A vs C: %s"
              % ("不同" if asm_ac else "相同"))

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
        # ★ **rev5：逐族读数**（派工单问的是「哪些族一致 / 哪些不一致 / 差多少 ulp」）
        print_family_table("f64 档对照逐族读数（A vs C，FMA 收缩构型）",
                           aggregate_by_family(diff_ac.items, 64))

        # ── f32 档：合规比对 + 对照 + **同源比对**（rev4）────────────────────
        f32_lines: Dict[str, Sequence[str]] = {k: builds[k].lines32
                                                for k in CONFIG_KEYS}
        diff32_ab = compare_dumps([], [], pair_ab, [])
        diff32_ac = compare_dumps([], [], pair_ac, [])
        src = F32SrcResult(0, 0, 0, 0, [], 0, 0, 0, 0, {}, {})
        if probe_text32 and not f32_build_failed:
            diff32_ab = compare_dumps(f32_lines["A"], f32_lines["B"], pair_ab,
                                      f32_rules)
            diff32_ac = compare_dumps(f32_lines["A"], f32_lines["C"], pair_ac,
                                      f32_rules)
            src = check_f32_source(f32_lines["A"])
            print("  f32 合规比对 A vs B（-ffp-contract=off，-O1 vs -O3）: "
                  "共同行 %d，差异 %d"
                  % (diff32_ab.common, len(diff32_ab.items)))
            for item in diff32_ab.kept[:10]:
                print("    f32 差异: %s" % item.text())
            for item, reason in diff32_ab.exempt[:10]:
                print("    f32 差异（已按允许清单豁免）: %s  理由: %s"
                      % (item.text(), reason))
            print("  f32 对照 A vs C（-ffp-contract=on，**非合规判据**）: "
                  "共同行 %d，差异 %d"
                  % (diff32_ac.common, len(diff32_ac.items)))
            print("  f32 同源比对（f32 结果 vs f64 档结果**正确舍入到 f32**）:")
            print("    dump 行数 %d；可比点 %d；逐位全等 %d；差 1 ulp32 %d；"
                  "差 >1 ulp32 %d"
                  % (src.n_lines, src.n_pairs, src.n_exact, src.n_ulp1,
                     len(src.violations)))
            print("    无同源参考 %d 行；f32 调用非 OK %d 行；参考为 NaN %d 行"
                  % (src.n_no_ref, src.n_no_value, src.n_nan))
            print("    偏离预算 %d 点（Δ>0 的点数上限）\u21d2 实际偏离 %d 点 \u21d2 %s"
                  % (src.budget, src.n_deviating,
                     "在预算内" if src.t2_ok else "**超预算**"))
            if src.per_func:
                print("    逐函数偏离点数: %s"
                      % "、".join("%s=%d" % (k, v)
                                  for k, v in sorted(src.per_func.items())))
            # ★ **rev5：f32 逐族读数**——「哪些族能证到 ≤ 1 ulp32、哪些族只能到
            #   ≤ 1 ulp32 但**不能**证『单次舍入』」的机械读数：
            #   偏离点数 = 0 的族 ⇒ 在本样本集上 f32 位模式 == 单次正确舍入的
            #   参考位模式 ⇒ **本样本集上**「单次舍入」成立（全局仍是 2^-29 概率
            #   的双重舍入风险 ⇒ 不等于全局可证）；偏离点数 > 0 的族 ⇒ 只能证到
            #   「≤ 1 ulp32」。
            if src.per_family:
                print("    f32 逐族读数（族: 可比点 / 逐位全等 / 偏离(Δ=1) / Δ>1 违反）:")
                for fam in sorted(src.per_family):
                    n_p, n_e, n_d = src.per_family[fam]
                    verdict = ("**本样本集上『单次舍入』成立**" if n_d == 0
                               else "只能证到 ≤ 1 ulp32（不能证『单次舍入』）")
                    print("      %-14s 可比点 %3d；逐位全等 %3d；偏离 %d；%s"
                          % (fam, n_p, n_e, n_d, verdict))
            print_family_table("f32 档对照逐族读数（A vs C，FMA 收缩构型）",
                               aggregate_by_family(diff32_ac.items, 32))
            for fn, v, ref, d in src.violations[:10]:
                print("    ★ 同源违反: %s  f32=%08x  参考=%08x  距离 %d ulp32"
                      % (fn, v, ref, d))

        # ── 基线比对（基线默认只读；缺失且未 --write ⇒ 退出码 3）──────────
        # ⚠ **写盘延后**（2026-10-24 修）：旧次序是「比对 ⇒ **立刻写盘** ⇒ 再
        #   判红」⇒ 「允许清单格式错误 + --write + 基线有差异」时，**rc=1
        #   （判红）但基线文件已被改写** ⇒ 判红档里动了版本化资产（而且那次
        #   改写**没人要**——判红已经说明这次结果不可信）。
        #   ⇒ 现在只**收集**待写项；**全部校验通过后**才落盘。
        pending_baseline: List[Tuple[str, str, Sequence[str], str]] = []
        # 合规比对（A vs B）通过与否，是「能否重写基线」的前置条件：
        # 合规比对失败 ⇒ 位级可复现承诺已破 ⇒ 任何基线都是「把缺陷固化」⇒ 拒写。
        compliance_ok = not diff_ab.kept
        used_f32_rules: Set[int] = set()
        # ── f64 档基线：处置口径与 rev3 **完全一致**（逐字节不变）────────────
        out64 = process_baselines(
            root, cache, BASELINE_NAMES,
            {k: baseline_path(root, k) for k in CONFIG_KEYS},
            {k: builds[k].lines for k in CONFIG_KEYS},
            rules, "baseline-", write, compliance_ok, used_rules, "f64")
        pending_baseline.extend(out64.pending)
        baseline_missing: List[str] = list(out64.missing)
        baseline_refused: List[str] = list(out64.refused)
        baseline_diff: List[str] = list(out64.diff)
        # ── f32 档基线：**独立文件**（不污染 f64 三份基线的语义）──────────
        #   且只有「f32 同源比对通过」才允许写 ⇒ f32 档有系统性偏差时**拒绝**
        #   把结果拍成基线（否则会把缺陷固化成"标准答案"）。
        f32_src_ok = src.t1_ok and src.t2_ok
        f32_compliance_ok = compliance_ok and not diff32_ab.kept
        out32 = process_baselines(
            root, cache, F32_BASELINE_NAMES,
            {k: f32_baseline_path(root, k) for k in CONFIG_KEYS},
            {k: f32_lines[k] for k in CONFIG_KEYS},
            f32_rules, "f32-baseline-", write, f32_compliance_ok,
            used_f32_rules, "f32",
            write_gate_ok=f32_src_ok,
            write_gate_reason="f32 同源比对未通过")
        pending_baseline.extend(out32.pending)
        f32_baseline_missing: List[str] = list(out32.missing)
        f32_baseline_refused: List[str] = list(out32.refused)
        f32_baseline_diff: List[str] = list(out32.diff)

        # ── 判定 ───────────────────────────────────────────────────────────
        for i, rule in enumerate(rules):
            if i not in used_rules:
                print("  提示: 允许清单条目本次**未触发**（可能已过时，请人工复核）："
                      "%s %s" % (rule.pair, rule.glob))
        for i, rule in enumerate(f32_rules):
            if i not in used_f32_rules:
                print("  提示: f32 允许清单条目本次**未触发**（可能已过时，请人工复核）："
                      "%s %s" % (rule.pair, rule.glob))
        n_viol = len(diff_ab.kept)
        if n_viol:
            print("  bitwise FAILED: 合规比对出现 %d 行位模式差异" % n_viol)
            print("        （03 篇 §6：同一构建配置下的位级可复现承诺被打破）")
            return EXIT_FAIL
        # ── f32 档的判定（rev4）：**缺陷优先于行政问题**────────────────────
        if f32_build_failed:
            print("  bitwise FAILED: f32 探针构建/运行失败——f32 档位级可复现**没测到**")
            print("        （f64 档测量已完成并已报出；f32 档不许静默跳过）")
            return EXIT_FAIL
        if diff32_ab.kept:
            print("  bitwise FAILED: f32 合规比对出现 %d 行位模式差异"
                  % len(diff32_ab.kept))
            print("        （03 篇 §6：f32 档的位级可复现承诺被打破）")
            return EXIT_FAIL
        if not src.t1_ok:
            print("  bitwise FAILED: f32 同源比对出现 %d 个点相差 > 1 ulp32"
                  % len(src.violations))
            print("        （f32 与 f64 两档同源：f32 位模式应等于「f64 档结果正确舍入到 f32」"
                  "的位模式，或相差 ≤ 1 ulp32）")
            return EXIT_FAIL
        if not src.t2_ok:
            print("  bitwise FAILED: f32 同源偏离 %d 点，超出偏离预算 %d 点"
                  % (src.n_deviating, src.budget))
            print("        （系统性 1 ulp 偏差：逐点判据「≤ 1 ulp32」看不见它 \u21d2 另设偏离预算）")
            return EXIT_FAIL
        if baseline_diff:
            print("  bitwise FAILED: 相对基线发生变化（%s）" % "、".join(baseline_diff))
            print("        若为有意变更，请用 --write 重写基线并提交（基线是版本化资产）")
            print("        ★ 只有**合规比对通过**时 --write 才会重写；"
                  "合规比对失败说明库本身位级不一致，须先修库")
            return EXIT_FAIL
        if f32_baseline_diff:
            print("  bitwise FAILED: f32 相对基线发生变化（%s）" % "、".join(f32_baseline_diff))
            print("        若为有意变更，请用 --write 重写基线并提交（基线是版本化资产）")
            print("        ★ f32 基线只有在**合规比对 ∧ 同源比对**都通过时才允许写")
            return EXIT_FAIL
        if allow_errors:
            print("  bitwise FAILED: 允许差异清单格式错误 %d 处" % len(allow_errors))
            print("        \u21d2 基线**未改动**（写盘只在全部校验通过后才发生）")
            return EXIT_FAIL
        if f32_allow_errors:
            print("  bitwise FAILED: f32 允许差异清单格式错误 %d 处" % len(f32_allow_errors))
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
        if f32_baseline_refused:
            print("  bitwise FAILED: f32 基线拒绝写入（合规比对或同源比对失败，"
                  "不把有缺陷的状态固化成基线）: %s" % "、".join(f32_baseline_refused))
            print("        \u21d2 基线**未改动**")
            return EXIT_FAIL
        if baseline_missing:
            print("  bitwise ERROR: 基线缺失且未允许 --write（不许静默创建基线）: %s"
                  % "、".join(baseline_missing))
            print("        确认后用 --write 生成基线并提交")
            return EXIT_USAGE
        if f32_baseline_missing:
            print("  bitwise ERROR: f32 基线缺失且未允许 --write: %s"
                  % "、".join(f32_baseline_missing))
            print("        ★ f32 档位级基线**待重拍**：f32 舍入修复合入后由负责人统一重拍")
            print("        \u21d2 这里的红是**预期的、有意的**：f32 档从此**可见**"
                  "（不再被静默丢弃）")
            print("        \u21d2 不得为了让门禁此刻变绿而放弃 f32 测量面")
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
            print("  bitwise OK: 合规比对逐字节一致（f64 %d 行 / f32 %d 行），基线已更新"
                  "（新建 %d 个、重写 %d 个）"
                  % (diff_ab.common, diff32_ab.common, len(created), len(rewritten)))
            return EXIT_PASS
        print("  bitwise OK: 合规比对逐字节一致（f64 %d 行 / f32 %d 行），基线一致"
              "；f32 同源比对：%d 个可比点（逐位全等 %d，Δ=1 ulp32 %d，预算 %d）"
              % (diff_ab.common, diff32_ab.common, src.n_pairs, src.n_exact,
                 src.n_ulp1, src.budget))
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


# ── 「构建期宏」夹具（rev6）：源文件**要求**构建期宏存在（static_assert）─────
#
# ★ **为什么要单独造（rev6）**：2026-11-15 实测的失效案例正是这一形态——
#   `src/Gpu/BackendCpu.cpp` 里的 `static_assert(XM_HAVE_CUDA == 0 || ...)`
#   ⇒ 探针**直接编译库源文件** ⇒ 探针侧没有这个宏 ⇒ **硬编译错误**
#   ⇒ 门禁 SKIPPED ⇒ **什么都没测**。
#   ⇒ 这个夹具钉的是**行为**：「镜像生效 ⇒ 探针仍能编过 ⇒ 门禁仍能测」
#   （而不是钉"旗串里有没有某个字符串"这种实现细节）。
MINI_BUILDDEF_SOURCE = r"""
#include "XMath/Demo/Demo.h"

/* ★ 复刻 2026-11-15 实测的失效形态（src/Gpu/BackendCpu.cpp）：源文件**要求**
   构建期宏存在 ⇒ 探针侧没镜像这个宏 ⇒ **硬编译错误** ⇒ 门禁 SKIPPED
   ⇒ 什么都没测。 */
static_assert(XM_HAVE_CUDA == 0 || XM_HAVE_CUDA == 1,
              "XM_HAVE_CUDA 必须是 0/1（03 篇 §3.5）");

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


def _make_mini_builddef_repo(root: str) -> str:
    """造一个「源文件要求构建期宏存在」的微型库（rev6 夹具），返回其根目录。"""
    mini = os.path.join(root, "mini_builddef")
    _write(os.path.join(mini, "include", "XMath", "Demo", "Demo.h"), MINI_HEADER)
    _write(os.path.join(mini, "src", "Demo", "Demo.cpp"), MINI_BUILDDEF_SOURCE)
    return mini


# ── 「形态」夹具（rev5）：把**四种落选/入选形态**放在一个微型库里 ──────────
#
# ★ **为什么要单独的夹具**：既有 MINI / MINI_F32 夹具**全是**合规形态 ⇒ 改它们
#   会让 S5/S9/S10/S12… 的读数全变 ⇒ ⇒ 另立一份（互不影响）。
# ★ **这个夹具钉的是「归属完备性」**：四种入口分别落在
#   「测量面」/「形态不支持（数值）」/「非数值入口」三处 ⇒
#   **每一种都必须有归属且带理由** ⇒ 静默丢弃不可能复活。

MINI_SHAPE_HEADER = r"""
#ifndef XMATH_DEMO_DEMOSHAPE_H
#define XMATH_DEMO_DEMOSHAPE_H

#include <stdint.h>

typedef int32_t XmStatus;
typedef struct XmErrBound { double abs; double rel; } XmErrBound;
#define XM_OK 0
#define XM_BAD_PARAM 1

/* ① 规范形态 ⇒ 测量面 */
XmStatus XmDemo_Square(double x, double* value, XmErrBound* err);
/* ② 无数值形参 ⇒ 非数值入口 */
XmStatus XmDemo_Count(int n, int* out);
/* ③ 数组形参 ⇒ 形态不支持（**不得**进测量面：探针会把 double 的地址当数组传） */
XmStatus XmDemo_Scale(const double* src, int n, double* dst);
/* ④ 混档（double + float）⇒ 形态不支持 */
XmStatus XmDemo_Mixed(double x, float y, double* value);
/* ⑤ 标量入参 + 数组入参 ⇒ **旧分类会误判为合规** ⇒ 必须落选 */
XmStatus XmDemo_ArrayMix(double x, const double* a, double* value);

#endif
"""

MINI_SHAPE_SOURCE = r"""
#include "XMath/Demo/DemoShape.h"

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

XmStatus XmDemo_Count(int n, int* out)
{
    *out = n;
    return XM_OK;
}

XmStatus XmDemo_Scale(const double* src, int n, double* dst)
{
    for (int i = 0; i < n; ++i) {
        dst[i] = src[i] * 2.0;
    }
    return XM_OK;
}

XmStatus XmDemo_Mixed(double x, float y, double* value)
{
    *value = x + (double)y;
    return XM_OK;
}

XmStatus XmDemo_ArrayMix(double x, const double* a, double* value)
{
    *value = x + a[0];
    return XM_OK;
}
"""


def _make_mini_shape_repo(root: str, name: str = "mini_shape") -> str:
    """造一个含「四种形态」的微型库（归属完备性夹具），返回其根目录。"""
    mini = os.path.join(root, name)
    _write(os.path.join(mini, "include", "XMath", "Demo", "DemoShape.h"),
           MINI_SHAPE_HEADER)
    _write(os.path.join(mini, "src", "Demo", "DemoShape.cpp"), MINI_SHAPE_SOURCE)
    return mini


# ── f32 档的微型夹具（rev4）────────────────────────────────────────────────
#
# **为什么要单独的夹具**：既有 MINI_HEADER/MINI_SOURCE **一个 f32 形参都没有**
# ⇒ 把它改出 f32 入口 ⇒ S5/S9/S10 的读数全变 ⇒ 那三个用例钉的就不是原来
# 的东西了 ⇒ ⇒ f32 夹具**另立一份**（互不影响）。
#
# ★ 夹具里 f32 与 f64 是**同一算式**（f32 版先算 double 再转 float）⇒
#   「f32 结果 == f64 结果正确舍入到 f32」在夹具里**必然成立**⇒ 同源比对在
#   夹具上应当**逐位全等** ⇒ 这就是端到端用例的期望读数。

MINI_F32_HEADER = r"""
#ifndef XMATH_DEMO_DEMOF32_H
#define XMATH_DEMO_DEMOF32_H

#include <stdint.h>

typedef int32_t XmStatus;
typedef struct XmErrBound { double abs; double rel; } XmErrBound;
#define XM_OK 0
#define XM_BAD_PARAM 1

XmStatus XmDemo_Square(double x, double* value, XmErrBound* err);
XmStatus XmDemo_SquareF(float x, float* value, XmErrBound* err);

#endif
"""

# 「声明了但 src/ 没有定义」的 f32 入口（**幽灵**）：门禁**必须跳过**它，
# 不得编造读数（保守对照用例）。
MINI_F32_GHOST_DECL = "XmStatus XmDemo_GhostF(float x, float* value, XmErrBound* err);\n"

MINI_F32_SOURCE = r"""
#include "XMath/Demo/DemoF32.h"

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

XmStatus XmDemo_SquareF(float x, float* value, XmErrBound* err)
{
    if (x != x) {
        return XM_BAD_PARAM;
    }
    double d = (double)x * (double)x + 1.0;
    *value = (float)d;
    err->abs = 0.0;
    err->rel = 0.0;
    return XM_OK;
}
"""


def _make_mini_f32_repo(root: str, name: str = "mini_f32",
                        ghost: bool = False) -> str:
    """造一个带 f32 档入口的微型库，返回其根目录。

    `ghost=True` ⇒ 公共头**声明**了 XmDemo_GhostF 但 src/ **没有定义**它
    ⇒ 门禁**必须跳过**它（不许编造读数）。
    """
    mini = os.path.join(root, name)
    header = MINI_F32_HEADER + (MINI_F32_GHOST_DECL if ghost else "")
    _write(os.path.join(mini, "include", "XMath", "Demo", "DemoF32.h"), header)
    _write(os.path.join(mini, "src", "Demo", "DemoF32.cpp"), MINI_F32_SOURCE)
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
    expect(EXIT_USAGE == 3, "S5：基线缺失且未 --write \u21d2 退出码必须是 3")
    expect(decide_baseline_action(False, True, False, 0) == "missing",
           "S5：基线缺失且未 --write \u21d2 处置决策为 missing（主流程据此返回 3）")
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
                   "S5：基线缺失且未 --write \u21d2 退出码 3（实得 %d）" % rc_missing)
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
            d9 = discover(mini)
            cands, unsup = d9.cands, d9.unsupported
            expect(len(cands) == 2, "S9：微型库的已实现数值函数应被发现（实得 %d）"
                   % len(cands))
            expect(unsup == [], "S9：微型库不应有形态不支持的函数")
            expect(d9.n_silent_drops == 0,
                   "S9：微型库的静默丢弃必须为 0（实得 %d）" % d9.n_silent_drops)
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
           "S11：基线缺失且未 --write \u21d2 报缺失")
    expect(decide_baseline_action(True, True, False, 0) == "create",
           "S11：基线缺失 + 允许写 + 合规通过 \u21d2 新建")
    expect(decide_baseline_action(True, False, False, 0) == "refuse",
           "S11：基线缺失 + 合规比对失败 \u21d2 拒绝新建（不固化不一致态）")
    expect(decide_baseline_action(True, True, True, 0) == "same",
           "S11：基线存在且无差异 \u21d2 一致")
    expect(decide_baseline_action(True, True, True, 10) == "overwrite",
           "S11：★ 基线存在 + 有差异 + 允许写 + 合规通过 \u21d2 **重写**（修复点）")
    expect(decide_baseline_action(True, False, True, 10) == "diff",
           "S11：基线存在 + 合规比对失败 \u21d2 判红且不重写")
    expect(decide_baseline_action(False, True, True, 10) == "diff",
           "S11：只读模式下不得重写基线")
    # ★ 2026-10-24 补的**两个格**（复核 V-1 的变异实测发现输入空间有洞）：
    #   「基线**存在** + **无差异** + **只读模式**」这一格之前**没有任何断言
    #   覆盖** ⇒ 变异「`if n_kept == 0:` ⇒ `if n_kept == 0 and write:`」**存活**
    #   （只读模式下把"无差异"误判成"有差异"）⇒ 主流程会打印「与基线**不一致**
    #   （差异 0 项）」并返回 EXIT_FAIL ⇒ **假红**（没有真差异却判红）。
    expect(decide_baseline_action(False, True, True, 0) == "same",
           "S11：基线存在 + 无差异 + 只读模式 \u21d2 一致（不得误判成有差异）")
    expect(decide_baseline_action(False, False, True, 0) == "same",
           "S11：基线存在 + 无差异 + 只读模式 + 合规失败 \u21d2 仍是一致（无差异即无差异）")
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

    # ══ f32 档（rev4）═════════════════════════════════════════════════════
    with tempfile.TemporaryDirectory(prefix="xmath_bitwise_f32_") as tmp:
        # ── S12 阳性对照：确实存在 f32 入口的夹具 ⇒ 门禁**必须**发现它 ─────
        # ★ 这条杀死的就是「静默丢弃」那个变异：若 discover 又把 f32 入口
        #   `continue` 掉，f32 读数会是 0 ⇒ 本断言失败。
        mini = _make_mini_f32_repo(tmp)
        d12 = discover(mini)
        cands, unsup = d12.cands, d12.unsupported
        f32c = [c for c in cands if c.is_f32]
        f64c = [c for c in cands if not c.is_f32]
        expect(len(f32c) == 1,
               "S12 阳性对照：f32 入口必须进测量面（实得 %d）" % len(f32c))
        expect(bool(f32c) and f32c[0].name == "XmDemo_SquareF",
               "S12 阳性对照：f32 入口名正确")
        expect(len(f64c) == 1,
               "S12：f64 入口仍进 f64 测量面（实得 %d）" % len(f64c))
        expect(unsup == [], "S12：f32 夹具不应有形态不支持的函数")
        # 同源兄弟必须被认出来（f64 档 XmDemo_Square）
        sib = sibling_of(f32c[0], {c.name: c for c in f64c}) if f32c else None
        expect(sib is not None and sib.name == "XmDemo_Square",
               "S12：f32 入口的 f64 同源兄弟必须被认出来")

        # ── S13 阴性对照：没有 f32 入口的夹具 ⇒ f32 读数必须为 0 ─────────
        mini64 = _make_mini_repo(os.path.join(tmp, "only64"))
        d13 = discover(mini64)
        cands64, unsup64 = d13.cands, d13.unsupported
        f32b = [c for c in cands64 if c.is_f32]
        expect(len(f32b) == 0,
               "S13 阴性对照：无 f32 入口的夹具 \u21d2 f32 读数必须为 0（实得 %d）"
               % len(f32b))

        # ── S14 保守对照：夹具不可定位（声明了但无实现）⇒ 跳过而非编造 ────
        minigh = _make_mini_f32_repo(tmp, name="mini_ghost", ghost=True)
        d14 = discover(minigh)
        candsg, unsupg = d14.cands, d14.unsupported
        f32g = [c for c in candsg if c.is_f32]
        expect(len(f32g) == 1,
               "S14 保守对照：只有**已实现**的 f32 入口进测量面（实得 %d）"
               % len(f32g))
        expect("XmDemo_GhostF" not in [c.name for c in f32g],
               "S14 保守对照：未实现的 f32 入口必须被跳过（不许编造读数）")

        # ── S15 变异自证：拿掉 f32 支持 ⇒ 读数**必须变化** ────────────────
        # ★ 这是「门禁真的在测 f32」的**直接证据**：把 f32 支持关掉后，
        #   测量面读数必须从 1 变成 0，且该入口必须**仍然可见**（进
        #   「形态不支持」清单）⇒ 「静默丢弃」不可能复活。
        globals()["ENABLE_F32"] = False
        try:
            d15 = discover(mini)
            cm, um = d15.cands, d15.unsupported
            f32m = [c for c in cm if c.is_f32]
        finally:
            globals()["ENABLE_F32"] = True
        expect(len(f32m) == 0,
               "S15 变异自证：关掉 f32 支持 \u21d2 f32 测量面读数必须变为 0（实得 %d）"
               % len(f32m))
        expect("XmDemo_SquareF" in um,
               "S15 变异自证：关掉 f32 支持 \u21d2 该入口必须落到「形态不支持」清单"
               "（可见，不得静默丢弃）")
        # 阳性对照：打开时读数**非零** ⇒ 上面那条不是恒真
        expect(len(f32c) != len(f32m),
               "S15 阳性对照：开关 f32 支持必须真的改变 f32 测量面读数")

    # ── S16 已知答案：f64 → f32 的**正确舍入**（单次舍入，平局取偶）────
    # ⚠ **期望值是手写的位模式**，不是「用被测代码算出来的」（那是自证循环）。
    known_f32 = [
        ("1.0", 0x3FF0000000000000, 0x3F800000),
        ("-1.0", 0xBFF0000000000000, 0xBF800000),
        ("+0.0", 0x0000000000000000, 0x00000000),
        ("-0.0", 0x8000000000000000, 0x80000000),
        ("0.5", 0x3FE0000000000000, 0x3F000000),
        ("0.1", 0x3FB999999999999A, 0x3DCCCCCD),
        ("中点 1+2^-24（平局取偶 -> 1.0）", 0x3FF0000010000000, 0x3F800000),
        ("中点 1+3*2^-24（平局取偶 -> 1+2^-22）", 0x3FF0000030000000, 0x3F800002),
        ("最小正规数 2^-126", 0x3810000000000000, 0x00800000),
        ("2^127（f32 上精确可表示）", 0x47E0000000000000, 0x7F000000),
        ("最小次正规数 2^-149", 0x36A0000000000000, 0x00000001),
        ("半个最小次正规 2^-150（平局取偶 -> +0）", 0x3690000000000000, 0x00000000),
        ("1.5 个最小次正规 3*2^-150（平局取偶 -> 2）", 0x36A8000000000000, 0x00000002),
        ("+Inf", 0x7FF0000000000000, 0x7F800000),
        ("-Inf", 0xFFF0000000000000, 0xFF800000),
        ("NaN（安静 NaN 约定）", 0x7FF8000000000000, 0x7FC00000),
        ("最大 f64（溢出 -> +Inf）", 0x7FEFFFFFFFFFFFFF, 0x7F800000),
        ("2^128（溢出 -> +Inf）", 0x47F0000000000000, 0x7F800000),
        ("f32 溢出中点 2^128-2^103（平局取偶 -> +Inf）", 0x47EFFFFFF0000000, 0x7F800000),
        ("最大 f64 < 2^128（2^128-2^75，在中点之上 -> +Inf）",
         0x47EFFFFFFFFFFFFF, 0x7F800000),
        ("溢出中点下一格 2^128-2^103-2^75（-> 最大 f32）",
         0x47EFFFFFEFFFFFFF, 0x7F7FFFFF),
    ]
    n_known_bad = 0
    for desc, b64, want in known_f32:
        got = f64_bits_to_f32_bits(b64)
        if got != want:
            n_known_bad += 1
            print("selftest FAILED S16 已知答案：%s  期望 %08x 实得 %08x"
                  % (desc, want, got))
    expect(n_known_bad == 0,
           "S16：f64→f32 正确舍入的 %d 条已知答案必须全对（错 %d 条）"
           % (len(known_f32), n_known_bad))

    # ── S17 交叉验证：与 **C 库**的 (float) 转换逐位互校（第二条独立实现）──
    # ★ 这不是「已知答案」，是**另一条独立实现**的互校：两者都是正确舍入 ⇒
    #   必须逐位相同 ⇒ 手写期望值与本实现都不会一起跑偏。
    n_cross = 0
    n_cross_bad = 0
    state = 0x5851F42D4C957F2D
    for _ in range(3000):
        state, z = splitmix64(state)
        e = (z >> 52) & 0x7FF
        if e == 0x7FF:
            e = 0x7FE                          # 排除 NaN/Inf（payload 约定不同）
        b64 = ((z >> 63) << 63) | (e << 52) | (z & ((1 << 52) - 1))
        x = struct.unpack("<d", struct.pack("<Q", b64))[0]
        mine = f64_bits_to_f32_bits(b64)
        try:
            cconv = struct.unpack("<I", struct.pack("<f", x))[0]
        except OverflowError:
            # C 库对「转换后溢出成 inf」的输入抛 OverflowError ⇒ 按 IEEE 的
            # round-to-nearest 约定取同号 Inf（与本实现一致）。
            cconv = 0xFF800000 if x < 0 else 0x7F800000
        n_cross += 1
        if mine != cconv:
            n_cross_bad += 1
            if n_cross_bad <= 3:
                print("selftest FAILED S17 互校：b64=%016x 本实现=%08x C库=%08x"
                      % (b64, mine, cconv))
    expect(n_cross_bad == 0,
           "S17：与 C 库 (float) 转换互校 %d 点必须全等（不等 %d 点）"
           % (n_cross, n_cross_bad))

    # ── S18 已知答案：ulp 距离 + 同源判据（T1/T2）的真值表 ───────────────
    expect(f32_ulp_distance(0x3F800000, 0x3F800000) == 0, "S18：相同位模式距离 0")
    expect(f32_ulp_distance(0x3F800000, 0x3F800001) == 1, "S18：相邻 f32 距离 1")
    expect(f32_ulp_distance(0x3F800000, 0x3F800002) == 2, "S18：隔一个 f32 距离 2")
    expect(f32_ulp_distance(0x00000000, 0x80000000) == 0,
           "S18：+0 与 -0 的距离必须是 0（数值相等）")
    expect(f32_ulp_distance(0x7F7FFFFF, 0x7F800000) == 1,
           "S18：最大 f32 与 +Inf 距离 1")
    expect(f32_ulp_distance(0x00000000, 0x00000001) == 1,
           "S18：+0 与最小次正规数距离 1")
    expect(f32_ulp_distance(0x3F800000, 0xBF800000) == 0x7F000000,
           "S18：跨符号距离必须巨大")
    expect(f32_ulp_distance(0x7FC00000, 0x3F800000) is None,
           "S18：NaN 不可比 => None")
    expect(decide_f32_deviation_budget(0) == 0, "S18：n=0 \u21d2 预算 0")
    expect(decide_f32_deviation_budget(90) == 1, "S18：n=90 \u21d2 预算 1")
    expect(decide_f32_deviation_budget(10 ** 9) == 953,
           "S18：n=10^9 \u21d2 预算 953（= floor(n×2^-20)）")

    def _mk32(fn: str, vhex: str, refhex: str) -> str:
        return ("%s|3f800000|st=0|v=%s|a=0000000000000000|r=0000000000000000"
                "|ref=%s" % (fn, vhex, refhex))

    ref1 = "3ff0000000000000"                  # 1.0 的 f64 位模式
    r_exact = check_f32_source([_mk32("F", "3f800000", ref1)])
    expect(r_exact.n_pairs == 1 and r_exact.n_exact == 1 and r_exact.t1_ok
           and r_exact.t2_ok, "S18：逐位全等 \u21d2 T1/T2 都通过")
    r_ulp1 = check_f32_source([_mk32("F", "3f800001", ref1)])
    expect(r_ulp1.n_ulp1 == 1 and r_ulp1.t1_ok,
           "S18：Δ=1 ulp32 不违反 T1（容得下双重舍入）")
    expect(r_ulp1.t2_ok,
           "S18：n=1 时 1 个偏离点仍在预算 1 内 \u21d2 T2 通过")
    r_two = check_f32_source([_mk32("F", "3f800001", ref1),
                              _mk32("G", "3f800001", ref1)])
    expect(not r_two.t2_ok,
           "S18：2 个偏离点超出预算 1 \u21d2 T2 判红（抓系统性偏差）")
    r_far = check_f32_source([_mk32("F", "3f800005", ref1)])
    expect(not r_far.t1_ok and len(r_far.violations) == 1,
           "S18：Δ=5 ulp32 \u21d2 T1 判红")
    r_noref = check_f32_source([_mk32("F", "3f800000", "NA")])
    expect(r_noref.n_no_ref == 1 and r_noref.n_pairs == 0,
           "S18：没有同源参考 \u21d2 记为不可比，不编造读数")

    # ── S19 f32 端到端（需要编译器）：夹具的 f32 与 f64 **必然同源** ──────
    if comp is None:
        print("selftest SKIPPED S19 f32 端到端：找不到 C++ 编译器（未跑，不是通过）")
    else:
        with tempfile.TemporaryDirectory(prefix="xmath_bitwise_f32e2e_") as tmp:
            mini = _make_mini_f32_repo(tmp, name="mini_f32_e2e")
            d19 = discover(mini)
            cands, unsup = d19.cands, d19.unsupported
            f64m = {c.name: c for c in cands if not c.is_f32}
            f32m = [c for c in cands if c.is_f32]
            probe32_text = gen_probe32(f32m, f64m)
            srcs = iter_files(mini, "src", CPP_EXTS)
            b32 = build_config(mini, tmp, "A", comp, srcs, gen_probe(cands),
                               probe32_text)
            expect(b32.ok and b32.ok32, "S19：f32 探针应构建并跑通")
            if b32.ok and b32.ok32 and b32.lines32:
                vlines = [ln for ln in b32.lines32 if "|v=" in ln]
                expect(bool(vlines) and
                       all(re.search(r"\|v=[0-9a-f]{8}\|", ln) for ln in vlines),
                       "S19：f32 dump 的**值位串必须是 8 位**十六进制")
                expect(any(re.search(r"\|v=[0-9a-f]{8}\|a=[0-9a-f]{16}"
                                     r"\|r=[0-9a-f]{16}\|ref=[0-9a-f]{16}", ln)
                           for ln in b32.lines32),
                       "S19：f32 dump 行格式（v 8 位 / a,r,ref 16 位）")
                expect(any("|ref=NA" in ln for ln in b32.lines32),
                       "S19：无可用参考的行必须显式写 ref=NA（不得静默）")
                r19 = check_f32_source(b32.lines32)
                expect(r19.n_pairs >= 1, "S19：f32 同源比对应有可比点")
                expect(r19.t1_ok, "S19：夹具的 f32 与 f64 同源应成立（逐点）")
                expect(r19.t2_ok, "S19：夹具的 f32 与 f64 同源应成立（预算）")

    # ══ rev5：FMA 落地自证 + 逐族读数 + 覆盖面归属完备性 ═════════════════════
    # ── S20 FMA 落地检测（对照构型有没有 FMA 的**机械判据**）───────────────
    # ★ 这条钉的是「A-024 的根因」：`-ffp-contract=on` 在默认 x86-64 目标上
    #   是**空旗** ⇒ 汇编与 `-ffp-contract=off` **逐字节相同** ⇒ 对照恒等 ⇒
    #   **假绿** ⇒ ⇒ 判据必须**扫汇编**，不能靠旗串字面。
    expect(detect_fma("\tvfmadd132sd %xmm1, %xmm2, %xmm0\n", "x86_64"),
           "S20：x86 汇编里的 vfmadd 必须被认出来")
    expect(detect_fma("\tvfmadd213pd %xmm0, %xmm1, %xmm2\n", "x86_64"),
           "S20：x86 汇编里的 vfmadd213pd 必须被认出来")
    expect(not detect_fma("\tmulsd %xmm1, %xmm0\n\taddsd %xmm2, %xmm0\n",
                          "x86_64"),
           "S20：只有 mulsd/addsd 的汇编**不得**被认成有 FMA（旧对照构型的真相）")
    expect(detect_fma("\tfmadd %s0, %s1, %s2\n", "aarch64"),
           "S20：aarch64 汇编里的 fmadd 必须被认出来")
    expect(not detect_fma("\tfmul %s0, %s1, %s2\n", "aarch64"),
           "S20：aarch64 的 fmul 不是 FMA")
    expect(not detect_fma("", "x86_64"),
           "S20：空汇编不得被认成有 FMA")
    # ★ **分列的必要性**：x86 的 `vfmadd132sd` **含有**子串 `fmadd` ⇒ 若不分列，
    #   x86 上会误命中 ARM 的键 ⇒ 反向也要钉住。
    expect(not detect_fma("\tvfmadd132sd %xmm1, %xmm2, %xmm0\n", "aarch64"),
           "S20：x86 的 vfmadd 不得被当成 aarch64 的 fmadd（助记符必须分列）")

    # ── S21 FMA 落地自证的判定：没落地 ⇒ 判红（假绿防护）─────────────────
    expect(decide_fma_selfproof(True) == EXIT_PASS,
           "S21：FMA 已落地 \u21d2 对照有意义 \u21d2 判据通过")
    expect(decide_fma_selfproof(False) == EXIT_FAIL,
           "S21：FMA 未落地 \u21d2 对照恒等（假绿）\u21d2 必须判红")

    # ── S22 逐族读数：族归并 + ulp 距离 + 聚合表 ───────────────────────────
    expect(family_of("XmSpecial_Sin") == "XmSpecial",
           "S22：族归并取首个下划线前缀")
    expect(family_of("XmSpecial") == "XmSpecial",
           "S22：无下划线的名字归到自身")
    la = "XmSpecial_Sin|3ff0000000000000|st=0|v=3ff0000000000000|a=0|r=0"
    lb = "XmSpecial_Sin|3ff0000000000000|st=0|v=3ff0000000000001|a=0|r=0"
    lc = "XmVerify_RoundUp|3ff0000000000000|st=0|v=4000000000000000|a=0|r=0"
    lc2 = "XmVerify_RoundUp|3ff0000000000000|st=0|v=4000000000000001|a=0|r=0"
    expect(value_ulp_distance(la, lb, 64) == 1,
           "S22：f64 档相邻位模式的 ulp 距离为 1")
    expect(value_ulp_distance("X|v=3f800000", "X|v=3f800001", 32) == 1,
           "S22：f32 档相邻位模式的 ulp 距离为 1")
    expect(value_ulp_distance(la, lb, 32) is None,
           "S22：位宽不符 \u21d2 不可比（不得硬算）")
    rows = aggregate_by_family([DiffItem("changed", la, lb),
                                DiffItem("changed", lc, lc2)], 64)
    expect(len(rows) == 2, "S22：两个族 \u21d2 两行读数（实得 %d）" % len(rows))
    expect(any(r.family == "XmSpecial" and r.n_points == 1 and r.n_funcs == 1
               and r.max_ulp == 1 for r in rows),
           "S22：XmSpecial 行的点数/函数数/最大 ulp 正确")
    expect(any(r.family == "XmVerify" and r.n_points == 1 for r in rows),
           "S22：XmVerify 行正确（逐族不混）")
    expect(aggregate_by_family([], 64) == [],
           "S22：无差异 \u21d2 空表（不得凭空造族）")

    # ── S23 覆盖面归属**完备性**：每个入口都必须有归属 + 理由 ───────────────
    # ★ 这条是「静默丢弃必须为 0」的**回归夹具**：若有人把「无数值形参」或
    #   「数组形参」的入口重新 `continue` 掉 ⇒ 本组断言失败。
    with tempfile.TemporaryDirectory(prefix="xmath_bitwise_shape_") as tmp:
        mini = _make_mini_shape_repo(tmp)
        ds = discover(mini)
        names = [c.name for c in ds.cands]
        expect(names == ["XmDemo_Square"],
               "S23：只有规范形态的入口进测量面（实得 %s）" % names)
        expect("XmDemo_Scale" in ds.unsupported,
               "S23：数组形参入口必须落「形态不支持」（不得进测量面）")
        expect("XmDemo_Mixed" in ds.unsupported,
               "S23：混档入口必须落「形态不支持」")
        expect("XmDemo_ArrayMix" in ds.unsupported,
               "S23：标量入参 + 数组入参的入口必须落选（旧分类会误判为合规）")
        expect("XmDemo_Count" in ds.non_numeric,
               "S23：无数值形参的入口必须落「非数值入口」（**不得**静默丢弃）")
        expect("XmDemo_Count" not in ds.unsupported,
               "S23：非数值入口不得混进「数值入口形态不支持」清单")
        expect(ds.n_silent_drops == 0,
               "S23：静默丢弃必须为 0（实得 %d）" % ds.n_silent_drops)
        expect(ds.n_numeric == 4 and ds.n_non_numeric == 1,
               "S23：数值入口 %d / 非数值入口 %d（口径正确性）"
               % (ds.n_numeric, ds.n_non_numeric))
        for nm in ds.unsupported + ds.non_numeric:
            expect(bool(ds.reasons.get(nm)),
                   "S23：%s 必须有落选理由（不许空理由）" % nm)
        # ★ **阳性对照**：理由文本必须真的指向落选原因（不许空串或占位）。
        expect("数组" in ds.reasons.get("XmDemo_Scale", ""),
               "S23：数组入口的理由必须点明「数组」（实得 %r）"
               % ds.reasons.get("XmDemo_Scale"))
        expect("混档" in ds.reasons.get("XmDemo_Mixed", ""),
               "S23：混档入口的理由必须点明「混档」（实得 %r）"
               % ds.reasons.get("XmDemo_Mixed"))

    # ── S24 构建期编译定义镜像（rev6）：探针侧必须拿到构建下发的宏 ───────
    #   ★ 钉的是**实测失效的那一个宏**（2026-11-15：缺 XM_HAVE_CUDA ⇒ 探针
    #     编译 src/Gpu/BackendCpu.cpp 失败 ⇒ 门禁 SKIPPED ⇒ 什么都没测）。
    expect("XM_HAVE_CUDA" in BUILD_DEF_NAMES,
           "S24：镜像清单必须含 XM_HAVE_CUDA（缺它门禁会哑火 ⇒ SKIPPED ≠ 通过）")
    expect("XM_FP_FAST" in BUILD_DEF_NAMES,
           "S24：镜像清单必须含 XM_FP_FAST（公共头按它封顶认证级别）")
    expect("-DXM_HAVE_CUDA=0" in common_flags("gcc"),
           "S24：GCC 公共旗串必须带 -DXM_HAVE_CUDA=0")
    expect("/DXM_HAVE_CUDA=0" in common_flags("msvc"),
           "S24：MSVC 公共旗串必须带 /DXM_HAVE_CUDA=0")
    expect("-DXM_HAVE_CUDA=0" in config_all_flags("gcc", "A"),
           "S24：构型 A 必须带上构建定义（否则探针编译失败 ⇒ 门禁哑火）")
    # ★ 三个构型的构建定义必须**完全相同**（定义不是变量 ⇒ 不污染 A vs B 比对）
    for _key in CONFIG_KEYS:
        _fx = [f for f in config_all_flags("gcc", _key) if f.startswith("-DXM_")]
        _fa = [f for f in config_all_flags("gcc", "A") if f.startswith("-DXM_")]
        expect(_fx == _fa,
               "S24：构型 %s 的构建定义必须与 A 完全相同（定义不是变量）" % _key)

    # ── S25 镜像漂移检查：构建下发但未镜像的宏必须被抓出来 ─────────────
    _known = set(BUILD_DEF_NAMES) | set(BUILD_DEFS_NOT_MIRRORED)
    expect(check_build_defs_mirror(set(_known)) == [],
           "S25：无漂移时不得报漂移")
    expect(check_build_defs_mirror(set(_known) | {"XM_HAVE_NEWBACKEND"})
           == ["XM_HAVE_NEWBACKEND"],
           "S25：新增的未镜像宏必须被抓出来（否则门禁会再次哑火）")
    expect(check_build_defs_mirror({"XM_BUILD_TYPE"}) == [],
           "S25：显式豁免的宏不得被误报成漂移（豁免要写在表里才作数）")
    _repo_root = os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__))))
    _real_defs = collect_cmake_defined_macros(_repo_root)
    expect(len(_real_defs) >= 16,
           "S25：真实 cmake 树里的构建定义应 ≥ 16 个（实得 %d）" % len(_real_defs))
    expect(check_build_defs_mirror(_real_defs) == [],
           "S25：真实 cmake 树不得有镜像漂移（实得 %s）"
           % check_build_defs_mirror(_real_defs))

    # ── S26 端到端（需要编译器）：源文件 static_assert 构建期宏 ⇒ 必须仍能跑 ─
    #   ★ 这是**行为**断言（门禁仍能测），不是"旗串里有某个字符串"的实现断言。
    if comp is None:
        print("selftest SKIPPED S26 端到端：找不到 C++ 编译器（未跑，不是通过）")
    else:
        with tempfile.TemporaryDirectory(prefix="xmath_bitwise_s26_") as tmp:
            mini_bd = _make_mini_builddef_repo(tmp)
            with contextlib.redirect_stdout(io.StringIO()):
                rc_bd = run_gate(mini_bd, True, False)
            expect(rc_bd == EXIT_PASS,
                   "S26：源文件 static_assert 构建期宏时门禁必须仍能跑（实得 %d）"
                   % rc_bd)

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
                         "是唯一合法路径）。**f32 档基线另有一道写入门禁**：只有"
                         "「f32 同源比对通过」才允许写 \u21d2 f32 档有系统性偏差时拒绝"
                         "把结果拍成基线。" % BASELINE_REL)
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
