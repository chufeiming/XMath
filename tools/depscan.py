#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/depscan.py
模块:   门禁 G3（依赖方向）
职责:   层间依赖只向下：模块 A 不得包含层号高于 A 的模块 B
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **模块名 = 目录名**：include/XMath/<Mod>/ 与 src/<Mod>/ 同名即同一模块。
   **层号表按 00 篇 §3.1 的 12 层 + 2 横切层**：层号即依赖序，只向下。
   同层内自由；Core（层号 0）人人可用。
   **私有头纳入同一套裁定**：src/<Mod>/Internal/*.h 与公共头走同一张层号表。
   （XK 的 rev3 声称"私有头另由 lint 处理"，而其 lint 里零处私有头逻辑——
     那个洞真实存在，XMath 不复制。）
   **未登记的目录判红**：新模块目录不进层号表就整目录静默逃逸，必须当场发现。
   **伞头 XMath.h 只许被实现文件包含**：公共头包含伞头会把全部公共面拖进
   每个 TU，破坏"逐公共头自足"这条编译期契约。
   **抗 TOCTOU（rev3）**：门禁与并行组员同时跑在同一棵树上，组员删文件会让
   "列目录 -> 读文件"之间的窗口里文件消失 => 未捕获的 FileNotFoundError =>
   **门禁崩掉**（退出码非 0、无任何报告）。故读点统一走 tools/xmfs.py 的缓存
   （**只吞 FileNotFoundError**，权限/编码错误照旧抛出），消失的文件被记进
   台账并在汇总里报出来。文件集合本身是判据的一部分（"扫描面为空"、模块
   归属），故消失的文件**不进集合**——集合类判据按**新集合**重新判断。
依赖:   Python 3.8+（仅标准库 argparse/os/re/sys/tempfile）+ 同仓 tools/xmfs.py
        （抗 TOCTOU 读点基元，只用标准库；**本门禁不得 import tools/gates/
        ghostapi.py**——那会与 ghostapi -> depscan 形成环）
导出:   CLI：depscan.py --root <源码根> [--selftest]
不变量: 1) 扫描面为空时退出码 2（未跑不等于通过）；2) 私有头与公共头同一裁定；
        3) 未登记目录一律判红，不做静默放行；
        4) 列举后文件消失 => 跳过该文件并计数，**不得崩**（其它 IO 错误照旧抛出）。
线程:   单线程（离线工具）
变更:
   2026-10-20  rev1  初版（门禁体系第一批骨架）。
   2026-10-20  rev2  白名单新增「L8 统计检验用 Γ/erf」（Stats → Special）：
                       24 篇 §3 同步登记（负责人裁定），两处条数仍相等。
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

# dont_write_bytecode：门禁跑完不该在仓里落下 __pycache__（构建产物不入源码树）。
sys.dont_write_bytecode = True

# 共享的文件访问基元（读点缓存 + 消失文件台账）：本门禁**绝不能** import
# tools/gates/ghostapi.py（那会与 ghostapi -> depscan 形成环），故共享基元
# 放在依赖图的叶子 tools/xmfs.py 上（只用标准库）。
_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import xmfs  # noqa: E402  (路径已就位)

# ── 层号表（00 篇 §3.1：12 层 + 2 横切层，数字越小层级越低）────────────────
LAYERS: Dict[str, int] = {
    "Core": 0,
    "Arith": 0,
    "Verify": 0,
    "Gpu": 0,
    "NumberTheory": 1,
    "Symbolic": 2,
    "Linalg": 3,
    "Sparse": 4,
    "Optim": 5,
    "Numeric": 6,
    "Special": 7,
    "Stats": 8,
    "Autodiff": 9,
    "Geometry": 10,
    "Platform": 11,
}

UMBRELLA = "XMath"          # 伞头 include/XMath/XMath.h
CPP_EXTS = (".h", ".hpp", ".hh", ".cpp", ".cc", ".cxx")

# ── "向下但跨层"在册登记表（白名单） ───────────────────────────────────────
# 与 `txt/XMath/24_内核边界评审与模块归属.md §3` 的在册例外表**逐条对应**：
# 24 篇 §3 登记理由，本表登记机器可核对的那一份；**两处数量相等由 plancheck 校验**
# （24 篇 §6 验收锚点明文：两处不一致 ⇒ plancheck 判红）。
#
# 两种条目：
#   kind="allow"：**允许的向下跨层依赖**（24 篇 §3 的"到"列是路径）。
#               "到"可以是模块（`Special`）也可以是模块下子目录
#               （`Special/Gamma`、`NumberTheory/NumTheory`、`Numeric/Interpolation`）。
#   kind="deny" ：**登记为"不依赖/不跨层"的禁止对**（24 篇 §3 的"到"列是括注，
#               如"（层内私有，不跨层）""（不依赖 L9）"）。这类不是许可，是
#               **明确不依赖的裁定**（D-15）：它让"这里为什么没有依赖"成为在册
#               事实，而不是等着被后人"顺手补上"。
#
# **方向性**：本仓层号"数字大 = 依赖小"，故 allow 条目全是**合法的向下依赖**——
# 白名单**不放行向上依赖**（向上永远判红，24 篇 §4 越界清单）。
# 白名单的作用是三件事：
#   ① **在册可见**：树里真出现该跨层边时，每次运行复现一行（零与没跑可分）；
#   ② **牵引登记**：向下但**跳层**（层差 ≥ 2）且未登记的依赖 ⇒ WARN 点名，
#      把 24 篇 §3 的"例外必须登记"从口头纪律变成每次运行都会冒头的牵引力；
#      deny 条目则让"登记为不依赖"的对给出更精确的判红理由；
#   ③ **两处一致**：plancheck 核对本表与 24 篇 §3 逐条对齐、数量相等。
#
# ⚠ 为什么"未登记的跳层"只是 WARN 而不是判红：向下依赖在架构上本就是常态
# （如 L6 Numeric → L3 Linalg：00 篇 §3.2 明写 ODE 隐式格式要解线性方程组），
# 那些**不是例外**，不在 24 篇 §3 的例外表里。判红会把架构常规依赖一并判红，
# 那是假红不是门禁。**真越界（向上）才是 ERROR。**
class CrossLayerEntry(NamedTuple):
    """在册表的一条。"""

    kind: str          # "allow" | "deny"
    frm: str           # 从模块
    to: str            # 到：allow 时为模块或模块内路径前缀；deny 时为目标模块
    reason: str


CROSS_LAYER_REGISTER: Tuple[CrossLayerEntry, ...] = (
    CrossLayerEntry(
        "allow", "Platform", "Core",
        "平台层调用底座设施是**角色使然**（28 篇 D-42 ②）：24 篇 §2 的 Platform 行"
        "本就写明依赖面 = Core/（平台层不实现数学）⇒ 内存分配等底座设施正是 Core 的"
        "职责、而平台层正是调用它的那个层 ⇒ 与数学层的「只取类型与宏、不调用 Core "
        "函数」**不同类**（两类例外在册文本里可区分）"),
    CrossLayerEntry(
        "allow", "Stats", "Special/Gamma",
        "分布采样用 Γ：伽马/卡方/二项的精确采样需要 Γ 与 Lanczos 级数（24 篇 §3）"),
    CrossLayerEntry(
        "allow", "Autodiff", "Special",
        "AD 覆盖 L7 全族：导数规则属于算子，不属类型（24 篇 §3；21 篇）"),
    CrossLayerEntry(
        "allow", "Special", "NumberTheory",
        "L7 调用 L1 的数论原语（28 篇 D-13）：ζ/η/L 的函数实现全在 L7，"
        "L1 只出数论原语（Bernoulli 模算法 / Dirichlet 字符算术 / 整数级数工具）"
        "⇒ 原语供给，不是同一函数两处实现"),
    CrossLayerEntry(
        "deny", "Linalg", "Stats",
        "L3 使用层内私有伪随机源（24 篇 §3；28 篇 D-15）：公开 PRNG 族在 L8，"
        "L3 不得依赖 ⇒ L3 自持确定性的 counter-based 生成器（不对外暴露随机数能力）"),
    CrossLayerEntry(
        "deny", "Optim", "Autodiff",
        "L5 的自动微分梯度模式不实现（24 篇 §3；28 篇 D-15）：AD 在 L9，L5 不得依赖 "
        "⇒ XM_GRAD_AUTO 恒返回 XM_UNSUPPORTED（不静默回退到数值微分）"),
    CrossLayerEntry(
        "allow", "Special", "Verify",
        "L7 用球/区间包围产出可证误差界（24 篇 §3；28 篇 D-16）：L7 的高精度实现要"
        "给出**可证**（而非声明）的误差界 ⇒ 需球/区间算术；横切层被上层反向使用是正常的"),
    CrossLayerEntry(
        "allow", "Autodiff", "Verify",
        "L9 的导数自带误差界（24 篇 §3；28 篇 D-16）：微分语义在球/区间下才有意义"
        "（导数带包围）"),
    CrossLayerEntry(
        "allow", "Numeric", "Verify",
        "L6 的区间求积/区间求根是认证路径（24 篇 §3；28 篇 D-16）：认证路径必须有"
        "区间实现，否则「可认证」只是声明"),
    CrossLayerEntry(
        "allow", "Geometry", "Verify",
        "可判定谓词用区间算术：横切层的正常反向使用（24 篇 §3）"),
    CrossLayerEntry(
        "allow", "Numeric", "Numeric/Interpolation",
        "ODE 的稠密输出用插值：同层内自由（24 篇 §3）"),
    CrossLayerEntry(
        "allow", "Stats", "Special",
        "L8 的统计检验用 Γ/erf（24 篇 §3；负责人裁定新增 2026-10-20）："
        "KS 检验的 p 值需正则化不完全 Γ、正态 CDF 需 erf ⇒ L8 实际依赖 L7 "
        "⇒ 依赖方向向下（层号大 = 依赖小，8 > 7），合法"),
    # ── 基座类型依赖（各层 → Core）：只取**类型与错误码宏**，不调用 Core 的**算法**函数。
    #    登记理由（负责人裁定 2026-10-22）：各层公共头 include `XMath/Core/Status.h`
    #    （`XmStatus` 与错误码宏）与 `Core/Precision.h`（精度常量）⇒ 这是**基座类型
    #    依赖**而非能力依赖。
    #    ★ **2026-10-23 订正**：本块原写「实测：L8 的 `src/Stats/**` 对 `XmMem_*` /
    #    `XmArena_*` / `XmStatus_Text` / `XmVersion_*` 命中 0 ⇒ 未调用 Core 的任何函数」
    #    ⇒ **该句已陈旧**（L8 rev2 起两处排序副本走 `XmMem_Alloc` ⇒ 命中 **1** 个 TU）
    #    ⇒ ⇒ 各层的**分配原语调用一律在下方各条 `（层） → Core` 条目里单独登记**，
    #    **不**由这条泛化登记覆盖。
    #    **若将来某层开始调用 Core 的函数** ⇒ 该调用须**单独登记**（并触发 D-13
    #    的单一实现点审查），不得借这条泛化登记蒙混。
    CrossLayerEntry(
        "allow", "Linalg", "Core",
        "L3 公共头取 Core 的 XmStatus / 错误码宏 / 精度常量（**类型与宏依赖**，"
        "不调用 Core 的任何**算法**函数），并调用其**分配原语** XmMem_Alloc / "
        "XmMem_Free（实测 src/Linalg/Internal/XmI_Linalg.h 1 个 TU）⇒ 让分配失败"
        "可报告为 XM_OOM（28 篇 D-45 ④ / D-47 ⑦：原文本「不调用 Core 的任何函数」"
        "**与事实不符**，已订正）"),
    CrossLayerEntry(
        "allow", "Numeric", "Core",
        "L6 公共头取 Core 的 XmStatus / 错误码宏 / 精度常量（**类型与宏依赖**，"
        "不调用 Core 的任何**算法**函数），并调用其**分配原语** XmMem_Alloc / "
        "XmMem_Free（实测 src/Numeric/** 共 2 个 TU）⇒ 让分配失败可报告为 XM_OOM"
        "（28 篇 D-45 ④：原文本「不调用 Core 的任何函数」**与事实不符**，已订正）"),
    CrossLayerEntry(
        "allow", "Special", "Core",
        "L7 公共头取 Core 的 XmStatus / 错误码宏 / 精度常量（**类型与宏依赖**，"
        "不调用 Core 的任何函数；负责人裁定 2026-10-22 登记）"),
    CrossLayerEntry(
        "allow", "Sparse", "Core",
        "L4 公共头取 Core 的 XmStatus / 错误码宏 / 精度常量（**类型与宏依赖**，"
        "不调用 Core 的任何**算法**函数），并调用其**分配原语** XmMem_Alloc / "
        "XmMem_Free / XmArena_*（实测 src/Sparse/** 共 7 个 TU）⇒ 让分配失败可报告为 "
        "XM_OOM（28 篇 D-45 ④：原文本「不调用 Core 的任何函数」**与事实不符**，已订正）"),
    CrossLayerEntry(
        "allow", "Autodiff", "Core",
        "L9 公共头取 Core 的 XmStatus / 错误码宏 / 精度常量（**类型与宏依赖**，"
        "不调用 Core 的任何**算法**函数），并为让不透明对象与求值临时缓冲的分配失败"
        "可报告为 XM_OOM 而调用 Core 的**分配原语** XmMem_Alloc / XmMem_Free / "
        "XmMem_Realloc（实测 src/Autodiff/** 共 3 个 TU = **直接调用点**，代码口径；"
        "另有 7 个 TU 经层内 AdBuf 助手**传递**经 Core 分配 ⇒ 登记口径取直接调用点，"
        "与 Sparse 7 / Numeric 2 / Linalg 1 / Optim 1 同口径；28 篇 D-45 ④ / D-46 ② / "
        "D-51：原文本「2 个 TU」**与事实不符**，已订正）"),
    CrossLayerEntry(
        "allow", "Optim", "Core",
        "L5 公共头取 Core 的 XmStatus / 错误码宏 / 精度常量（**类型与宏依赖**，"
        "不调用 Core 的任何**算法**函数），并为让层内临时缓冲的分配失败可报告为 XM_OOM "
        "而调用其**分配原语** XmArena_Create / XmArena_Alloc / XmArena_Destroy"
        "（实测 src/Optim/** 共 1 个 TU）⇒（28 篇 D-45 ④：原文本「不调用 Core 的任何函数」"
        "**与事实不符**，已订正）"),
    CrossLayerEntry(
        "allow", "Stats", "Core",
        "L8 公共头取 Core 的 XmStatus / 错误码宏 / 精度常量（**类型与宏依赖**，"
        "不调用 Core 的任何**算法**函数），并为让**样本排序副本**的分配失败可报告为 "
        "XM_OOM 而调用 Core 的**分配原语** XmMem_Alloc / XmMem_Free（实测 "
        "src/Stats/** 共 **1 个 TU = 直接调用点**（代码口径）："
        "src/Stats/Internal/XmI_SampleBuf.hpp；另有 **2 个 TU** 经层内自有的 "
        "SampleBuf 助手**传递**经 Core 分配：src/Stats/Description/Quantile.cpp / "
        "src/Stats/Test/KsOneSample.cpp ⇒ 登记口径取直接调用点，与 Sparse 7 / "
        "Numeric 2 / Linalg 1 / Optim 1 同口径，传递口径另列以免被读成直接依赖）"
        "⇒（28 篇 D-45 ④：原文本「不调用 Core 的任何函数」**与事实不符**，已订正）"),
    CrossLayerEntry(
        "allow", "Geometry", "Core",
        "L10 公共头取 Core 的 XmStatus / 错误码宏 / 精度常量（**类型与宏依赖**，"
        "不调用 Core 的任何**算法**函数），并为让**凸包 / Delaunay / 包围球 / 裁剪**"
        "四处工作区的分配失败可报告为 XM_OOM 而调用 Core 的**分配原语** "
        "XmMem_Realloc / XmMem_Free（实测 src/Geometry/** 共 1 个 TU = **直接调用点**，"
        "代码口径：src/Geometry/Internal/XmI_Alloc.h；**不调用** XmMem_Alloc（首分配也走 "
        "XmMem_Realloc）；另有 4 个 TU 经层内 GeomBuf 助手**传递**经 Core 分配 ⇒ "
        "登记口径取直接调用点，与 Sparse 7 / Numeric 2 / Linalg 1 / Optim 1 / "
        "Autodiff 3 / Stats 1 同口径；28 篇 D-45 ④）"
        "⇒（28 篇 D-45 ④：原文本「不调用 Core 的任何函数」**与事实不符**，已订正）"),
    CrossLayerEntry(
        "allow", "Geometry", "Special",
        "28 篇 D-25 裁定的 L10 → L7 向下依赖：Delaunay 的最小内角量改调 "
        "XmSpecial_Atan2（层内**不另造**一份超越函数 ⇒ D-13）；"
        "负责人裁定 2026-10-22 登记（此前只在 28 篇有、24 篇未登记 ⇒ 每次运行被点名）"),
)

# 24 篇 §3 在册例外表的位置（两处一致的核对基准）。
CROSS_LAYER_DOC_REL = "txt/XMath/24_内核边界评审与模块归属.md"

# 引号形与尖括号形同等对待：两种写法表达同一条依赖，只认一种等于把另一种
# 变成免检区。组 1 = 引号形，组 2 = 尖括号形。
RE_INCLUDE = re.compile(r'^[ \t]*#[ \t]*include[ \t]*(?:"([^"]+)"|<([^>\s]+)>)', re.M)


class Finding(NamedTuple):
    rel: str
    line: int
    rule: str
    detail: str

    def text(self) -> str:
        return "%s:%d %s %s" % (self.rel, self.line, self.rule, self.detail)


def layer_of(module: str) -> Optional[int]:
    """模块层号；伞头按 0 层计（人人可包含实现文件）。"""
    if module == UMBRELLA:
        return 0
    return LAYERS.get(module)


def own_module(rel: str) -> Optional[str]:
    """由仓库相对路径取**自身**模块名；无归属返回 None。

    include/XMath/Core/Status.h → "Core"
    include/XMath/XMath.h       → "XMath"（伞头）
    src/Core/Base/Status.cpp    → "Core"
    src/Loose.cpp               → None（无归属：必须放进已登记的模块目录）
    include/XMath/Loose.h       → None（伞头只有 XMath.h 一个）

    **"无归属"必须显式返回 None，不能退回低层模块**——那等于给散文件开了
    全部豁免的免检证，规则形同虚设。
    """
    parts = rel.split("/")
    if parts[0] == "include":
        if len(parts) >= 4 and parts[1] == "XMath":
            return parts[2]
        if len(parts) == 3 and parts[1] == "XMath":
            return UMBRELLA
        return None
    if parts[0] == "src":
        if len(parts) >= 3:
            return parts[1]
        return None
    return None


def module_of_path(rel: str) -> Optional[str]:
    """由仓内文件的相对路径取它**属于哪个模块**（与 own_module 同口径）。"""
    return own_module(rel)


def read_text(path: str) -> str:
    """严格读（UTF-8，坏字节替换）。门禁不因编码问题崩掉。

    抗 TOCTOU 的读点走 tools/xmfs.py 的 XmSourceCache.get（只吞
    FileNotFoundError）；本函数保留为**低层读**，自测靠替换它来模拟"列举后、
    读取前被并行删除"。
    """
    return xmfs.read_text(path)


def new_cache() -> xmfs.XmSourceCache:
    """本门禁的读点缓存（读点经 tools/xmfs.py 的统一安全入口）。"""
    return xmfs.XmSourceCache(tool="depscan", reader=lambda path: read_text(path))


def collect_files(root: str, cache: xmfs.XmSourceCache) -> List[Tuple[str, str]]:
    """列出参与扫描的源文件：(相对路径, 绝对路径)。

    **集合类判据按新集合判断**：已消失的文件（列举与读取之间被并行删掉）不进
    集合——文件集合本身就是判据的一部分，留着它会造假红。
    """
    out: List[Tuple[str, str]] = []
    for base in ("include", "src"):
        base_dir = os.path.join(root, base)
        if not os.path.isdir(base_dir):
            continue
        for dirpath, dirs, files in os.walk(base_dir):
            dirs.sort()
            for name in sorted(files):
                if not name.endswith(CPP_EXTS):
                    continue
                full = os.path.join(dirpath, name)
                rel = os.path.relpath(full, root).replace("\\", "/")
                out.append((rel, full))
    return cache.existing_set(out)


def resolve_include(root: str, inc: str, from_rel: str, own_mod: Optional[str]) -> Optional[str]:
    """把一条包含绑到仓内实际文件；返回仓内相对路径，找不到返回 None。

    候选顺序按"编译器实际会找到谁"的常见约定排：公共面（include/XMath/...）
    → 私有面（src/<模块>/...）→ 包含者同目录 → 模块根。
    取第一个存在的候选；模块归属由**解析出来的路径**决定，不由候选表决定。
    """
    inc = inc.replace("\\", "/")
    cands: List[str] = []
    if inc.startswith("XMath/"):
        cands.append("include/" + inc)
    else:
        cands.append("include/XMath/" + inc)
        cands.append("include/" + inc)
        cands.append("src/" + inc)
        if own_mod:
            cands.append("src/" + own_mod + "/" + inc)
        cands.append(os.path.dirname(from_rel) + "/" + inc)
    for cand in cands:
        norm = os.path.normpath(cand).replace("\\", "/")
        if os.path.isfile(os.path.join(root, norm.replace("/", os.sep))):
            return norm
    return None


def module_rel_path(rel: str) -> str:
    """仓内路径去掉 include/XMath/ 或 src/ 前缀后的**模块内相对路径**。

    include/XMath/Special/Gamma/Gamma.h → Special/Gamma/Gamma.h
    src/NumberTheory/NumTheory/Bernoulli.cpp → NumberTheory/NumTheory/Bernoulli.cpp
    """
    parts = rel.split("/")
    if parts[0] == "include" and len(parts) > 2 and parts[1] == "XMath":
        return "/".join(parts[2:])
    if parts[0] == "src":
        return "/".join(parts[1:])
    return rel


def cross_layer_match(from_module: str,
                      target_rel: str) -> Optional[CrossLayerEntry]:
    """该跨层边是否在 24 篇 §3 登记为**允许**（allow 条目命中）。

    **最长前缀优先**：同一"从"模块可能登记多条（如 Autodiff → Special 与
    Autodiff → Verify），命中以**最具体**（前缀最长）的那条为准，避免
    "Special" 抢走 "Special/Gamma" 的归属。
    """
    best: Optional[CrossLayerEntry] = None
    for entry in CROSS_LAYER_REGISTER:
        if entry.kind != "allow" or entry.frm != from_module:
            continue
        if target_rel != entry.to and not target_rel.startswith(entry.to + "/"):
            continue
        if best is None or len(entry.to) > len(best.to):
            best = entry
    return best


def cross_layer_deny(from_module: str,
                     target_module: str) -> Optional[CrossLayerEntry]:
    """该模块对是否在 24 篇 §3 登记为**不依赖**（deny 条目命中）。"""
    for entry in CROSS_LAYER_REGISTER:
        if entry.kind == "deny" and entry.frm == from_module and entry.to == target_module:
            return entry
    return None


def scan_tree(root: str, cache: Optional[xmfs.XmSourceCache] = None
              ) -> Tuple[List[Finding], List[Finding], List[str]]:
    """扫整棵树。返回 (违规清单, 告警清单, 说明行)。

    **抗 TOCTOU**：文件在"列举 -> 读取"之间被并行组员删掉时**跳过该文件**并
    记进 cache 的消失台账（报告里会有一条汇总提示），**不得崩**——崩掉的话上层
    只看到"门禁红了"，分不清是判据失败还是工具崩了。
    """
    if cache is None:
        cache = new_cache()
    errors: List[Finding] = []
    warns: List[Finding] = []
    notes: List[str] = []
    seen_exceptions: Set[Tuple[str, str]] = set()
    files = collect_files(root, cache)

    # ── 未登记的模块目录 ──────────────────────────────────────────────────
    # 只看第一级：src/Core/Base 里的 "Base" 是子目录，不是模块。
    for base in ("include/XMath", "src"):
        base_dir = os.path.join(root, base.replace("/", os.sep))
        if not os.path.isdir(base_dir):
            continue
        for name in sorted(os.listdir(base_dir)):
            full = os.path.join(base_dir, name)
            if not os.path.isdir(full):
                continue
            if base == "include/XMath" and name == UMBRELLA:
                continue
            if name not in LAYERS:
                errors.append(Finding(base + "/" + name, 1, "DEP001",
                                      "模块目录 `%s` 未登记层号表（层号表：%s）"
                                      % (name, "、".join(sorted(LAYERS)))))

    unresolved = 0
    for rel, full in files:
        mod = own_module(rel)
        if mod is None:
            errors.append(Finding(rel, 1, "DEP002",
                                  "文件不在任何已登记模块目录下（模块名 = 目录名）"))
            continue
        if mod != UMBRELLA and mod not in LAYERS:
            errors.append(Finding(rel, 1, "DEP002",
                                  "所属模块 `%s` 未登记层号表" % mod))
            continue
        own_layer = layer_of(mod)
        text = cache.get(rel, full)
        if text is None:
            continue                            # 文件已消失：跳过（内容类判据），不崩
        for m in RE_INCLUDE.finditer(text):
            inc = m.group(1) or m.group(2) or ""
            if not inc:
                continue
            lineno = text.count("\n", 0, m.start()) + 1
            target = resolve_include(root, inc, rel, mod)
            if target is None:
                if inc.startswith("XMath/"):
                    errors.append(Finding(rel, lineno, "DEP003",
                                          "内部包含 `%s` 无法解析到仓内文件" % inc))
                else:
                    unresolved += 1
                continue
            dep_mod = module_of_path(target)
            if dep_mod is None:
                continue                      # 仓外/无归属目标，不归本门禁判
            if dep_mod == UMBRELLA:
                if rel.endswith((".h", ".hpp", ".hh")):
                    errors.append(Finding(rel, lineno, "DEP004",
                                          "公共头包含伞头 `XMath.h`（伞头只许被实现文件包含）"))
                continue
            dep_layer = layer_of(dep_mod)
            if dep_layer is None:
                continue
            if own_layer is None:
                continue
            if dep_layer > own_layer:
                denied = cross_layer_deny(mod, dep_mod)
                if denied is not None:
                    errors.append(Finding(
                        rel, lineno, "DEP007",
                        "模块 `%s`（层 %d）不得包含模块 `%s`（层 %d）："
                        "24 篇 §3 登记为「不依赖」——%s"
                        % (mod, own_layer, dep_mod, dep_layer, denied.reason)))
                    continue
                errors.append(Finding(
                    rel, lineno, "DEP005",
                    "模块 `%s`（层 %d）不得包含模块 `%s`（层 %d）：依赖只向下"
                    % (mod, own_layer, dep_mod, dep_layer)))
                continue
            # 向下但**跳层**（层差 ≥ 2）：须在 24 篇 §3 登记在册（allow 条目）。
            # 未登记 ⇒ 点名（WARN）：把"例外必须登记"变成每次运行都会冒头的牵引力，
            # 而不把架构常规的向下依赖（如 L6 Numeric → L3 Linalg）误判成越界。
            if own_layer - dep_layer >= 2:
                target_rel = module_rel_path(target)
                entry = cross_layer_match(mod, target_rel)
                if entry is not None:
                    seen_exceptions.add((mod, entry.to))
                else:
                    warns.append(Finding(
                        rel, lineno, "DEP006",
                        "向下但跳层的依赖（层差 %d）未在 24 篇 §3 登记：%s → %s；"
                        "若它是长期依赖，请在 24 篇 §3 登记理由并同步本文件白名单"
                        % (own_layer - dep_layer, mod, dep_mod)))
    if unresolved:
        notes.append("未解析包含 %d 条（外部/系统头，不归本门禁判定）" % unresolved)
    for frm, to_prefix in sorted(seen_exceptions):
        reason = ""
        for entry in CROSS_LAYER_REGISTER:
            if entry.kind == "allow" and entry.frm == frm and entry.to == to_prefix:
                reason = entry.reason
                break
        notes.append("在册跨层例外：%s → %s（24 篇 §3：%s）" % (frm, to_prefix, reason))
    return errors, warns, notes


# ── 自测 ───────────────────────────────────────────────────────────────────

def _write(path: str, content: str) -> None:
    parent = os.path.dirname(path)
    if parent and not os.path.isdir(parent):
        os.makedirs(parent)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(content)


def selftest() -> int:
    """判据自测：正例必须命中、反例必须不命中。跑的是**真实的 scan_tree**。

    关键反例是**私有头跨层**那条：XK 的 rev3 声称私有头另由 lint 处理，
    而其 lint 里零处私有头逻辑——那个洞真实存在。本门禁把私有头纳入同一
    套层号裁定，故必须有一条例外来钉住它。
    """
    failures = 0
    total = 0

    with tempfile.TemporaryDirectory(prefix="xmath_depscan_selftest_") as tmp:
        # 正例 1：Linalg(3) 包含 Special(7) —— 向上依赖
        _write(os.path.join(tmp, "include", "XMath", "Linalg", "A.h"),
               "#include \"XMath/Special/B.h\"\n")
        _write(os.path.join(tmp, "include", "XMath", "Special", "B.h"), "\n")
        total += 1
        errs, _w, _n = scan_tree(tmp)
        if not any(e.rule == "DEP005" for e in errs):
            failures += 1
            print("selftest FAILED DEP005-P1：向上依赖未被判红")

        # 反例 1：Special(7) 包含 Linalg(3) —— 向下依赖合法
    with tempfile.TemporaryDirectory(prefix="xmath_depscan_selftest2_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "Special", "B.h"),
               "#include \"XMath/Linalg/A.h\"\n")
        _write(os.path.join(tmp, "include", "XMath", "Linalg", "A.h"), "\n")
        total += 1
        errs, _w, _n = scan_tree(tmp)
        if any(e.rule == "DEP005" for e in errs):
            failures += 1
            print("selftest FAILED DEP005-N1：向下依赖被误判红")

    # 反例 2：同层自由（Arith(0) 含 Verify(0)）
    with tempfile.TemporaryDirectory(prefix="xmath_depscan_selftest3_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "Arith", "A.h"),
               "#include \"XMath/Verify/V.h\"\n")
        _write(os.path.join(tmp, "include", "XMath", "Verify", "V.h"), "\n")
        total += 1
        errs, _w, _n = scan_tree(tmp)
        if any(e.rule == "DEP005" for e in errs):
            failures += 1
            print("selftest FAILED DEP005-N2：同层依赖被误判红")

    # 正例 2：未登记的模块目录
    with tempfile.TemporaryDirectory(prefix="xmath_depscan_selftest4_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "Foo", "A.h"), "\n")
        total += 1
        errs, _w, _n = scan_tree(tmp)
        if not any(e.rule == "DEP001" for e in errs):
            failures += 1
            print("selftest FAILED DEP001-P1：未登记模块目录未被判红")

    # 正例 3：公共头包含伞头
    with tempfile.TemporaryDirectory(prefix="xmath_depscan_selftest5_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "XMath.h"), "\n")
        _write(os.path.join(tmp, "include", "XMath", "Core", "A.h"),
               "#include \"XMath/XMath.h\"\n")
        total += 1
        errs, _w, _n = scan_tree(tmp)
        if not any(e.rule == "DEP004" for e in errs):
            failures += 1
            print("selftest FAILED DEP004-P1：公共头包含伞头未被判红")

    # 反例 3：实现文件包含伞头合法
    with tempfile.TemporaryDirectory(prefix="xmath_depscan_selftest6_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "XMath.h"), "\n")
        _write(os.path.join(tmp, "src", "Core", "A.cpp"),
               "#include \"XMath/XMath.h\"\n")
        total += 1
        errs, _w, _n = scan_tree(tmp)
        if any(e.rule == "DEP004" for e in errs):
            failures += 1
            print("selftest FAILED DEP004-N1：实现文件包含伞头被误判红")

    # 正例 4：私有头跨层（XK 那个洞）
    with tempfile.TemporaryDirectory(prefix="xmath_depscan_selftest7_") as tmp:
        _write(os.path.join(tmp, "src", "Special", "Internal", "P.h"), "\n")
        _write(os.path.join(tmp, "src", "Linalg", "A.cpp"),
               "#include \"Special/Internal/P.h\"\n")
        total += 1
        errs, _w, _n = scan_tree(tmp)
        if not any(e.rule == "DEP005" for e in errs):
            failures += 1
            print("selftest FAILED DEP005-P2：私有头跨层未被判红（XK 那个洞）")

    # 反例 4：同模块私有头合法
    with tempfile.TemporaryDirectory(prefix="xmath_depscan_selftest8_") as tmp:
        _write(os.path.join(tmp, "src", "Special", "Internal", "P.h"), "\n")
        _write(os.path.join(tmp, "src", "Special", "A.cpp"),
               "#include \"Internal/P.h\"\n")
        total += 1
        errs, _w, _n = scan_tree(tmp)
        if any(e.rule == "DEP005" for e in errs):
            failures += 1
            print("selftest FAILED DEP005-N3：同模块私有头被误判红")

    # 正例 5：在册跨层例外（Special L7 → NumberTheory/NumTheory L1，D-13）：
    # 合法向下依赖，不得判红，且必须复现一行"在册例外"。
    with tempfile.TemporaryDirectory(prefix="xmath_depscan_selftest9_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "NumberTheory", "NumTheory",
                            "Bernoulli.h"), "\n")
        _write(os.path.join(tmp, "include", "XMath", "Special", "Zeta.h"),
               "#include \"XMath/NumberTheory/NumTheory/Bernoulli.h\"\n")
        total += 1
        errs, warns, notes = scan_tree(tmp)
        if any(e.rule in ("DEP005", "DEP006") for e in errs + warns):
            failures += 1
            print("selftest FAILED EXC-N1：在册跨层例外（D-13）不应被判红或告警")
        if not any("在册跨层例外" in n for n in notes):
            failures += 1
            print("selftest FAILED EXC-N2：在册跨层例外每次运行必须复现一行")

    # 正例 6：未登记的跳层依赖 ⇒ 告警点名（不判红：架构常规向下依赖不是例外）
    with tempfile.TemporaryDirectory(prefix="xmath_depscan_selftest10_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "Linalg", "A.h"), "\n")
        _write(os.path.join(tmp, "include", "XMath", "Special", "B.h"),
               "#include \"XMath/Linalg/A.h\"\n")
        total += 1
        errs, warns, notes = scan_tree(tmp)
        if not any(w.rule == "DEP006" for w in warns):
            failures += 1
            print("selftest FAILED DEP006-P1：未登记的跳层依赖应被点名告警")
        if any(e.rule == "DEP005" for e in errs):
            failures += 1
            print("selftest FAILED DEP006-P2：向下跳层不得判红（只向下原则）")

    # 反例 5：相邻层向下依赖（Stats L8 → Special L7）不告警
    with tempfile.TemporaryDirectory(prefix="xmath_depscan_selftest11_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "Special", "Gamma", "Gamma.h"), "\n")
        _write(os.path.join(tmp, "include", "XMath", "Stats", "Dist.h"),
               "#include \"XMath/Special/Gamma/Gamma.h\"\n")
        total += 1
        errs, warns, notes = scan_tree(tmp)
        if any(w.rule == "DEP006" for w in warns) or any(e.rule == "DEP005" for e in errs):
            failures += 1
            print("selftest FAILED DEP006-N1：相邻层向下依赖不应被点名")

    # 反例 6：白名单不放行向上依赖
    total += 1
    if cross_layer_match("Special", "Autodiff/Auto.cpp") is not None:
        failures += 1
        print("selftest FAILED EXC-N3：白名单不得命中向上依赖")

    # 正例 7：登记为"不依赖"的禁止对（D-15）⇒ 给出更精确的判红理由
    with tempfile.TemporaryDirectory(prefix="xmath_depscan_selftest12_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "Stats", "Rng.h"), "\n")
        _write(os.path.join(tmp, "include", "XMath", "Linalg", "Svd.h"),
               "#include \"XMath/Stats/Rng.h\"\n")
        total += 1
        errs, _w, _n = scan_tree(tmp)
        if not any(e.rule == "DEP007" for e in errs):
            failures += 1
            print("selftest FAILED DEP007-P1：登记为「不依赖」的模块对应判红")

    # 正例 8：负责人裁定新增的「L8 统计检验用 Γ/erf」（Stats → Special）已登记，
    # 且**只**放行这一对——白名单不得因此放宽任何向上依赖。
    total += 1
    if cross_layer_match("Stats", "Special/ErrorFunction.h") is None:
        failures += 1
        print("selftest FAILED EXC-P1：Stats → Special 的在册例外未登记")
    if cross_layer_match("Stats", "Autodiff/Auto.cpp") is not None:
        failures += 1
        print("selftest FAILED EXC-P2：白名单不得因新增例外而放行 Stats 的向上依赖")

    # ── TOCTOU 端到端：文件在"列举后、读取前"被并行删掉 => 不得崩溃 ──
    # 为什么要专门造这个场景：门禁与并行组员同时跑在同一棵树上，组员删文件会让
    # "列目录 -> 读文件"之间的窗口里文件消失 => 未捕获的 FileNotFoundError =>
    # **门禁崩掉**（退出码非 0、无任何报告）。上层看到的是"门禁红了"，却分不清
    # 是"判据失败"还是"工具崩了"——那是最坏的一类不可诊断失败。
    with tempfile.TemporaryDirectory(prefix="xmath_depscan_vanish_") as tmp:
        _write(os.path.join(tmp, "include", "XMath", "Linalg", "A.h"),
               "#include \"XMath/Special/B.h\"\n")
        _write(os.path.join(tmp, "include", "XMath", "Special", "B.h"), "\n")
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
                scan_tree(tmp, cache)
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
        description="XMath 依赖方向门禁（只向下）")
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

    cache = new_cache()
    files = collect_files(root, cache)
    if not files:
        print("depscan SKIPPED: 扫描面为空（include/ 与 src/ 下无源文件）")
        print("            未跑不等于通过：本门禁当前什么都没检查")
        return 2

    errors, warns, notes = scan_tree(root, cache)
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
        print("depscan: %s" % n)
    print("depscan: 扫描 %d 个源文件，层号表 %d 个模块，在册跨层例外 %d 条；"
          "违规 %d 条、告警 %d 条"
          % (len(files), len(LAYERS), len(CROSS_LAYER_REGISTER), len(errors), len(warns)))
    if errors:
        print("depscan FAILED: %d 条违规" % len(errors))
        return 1
    print("depscan OK: 违规 0 条")
    return 0


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
