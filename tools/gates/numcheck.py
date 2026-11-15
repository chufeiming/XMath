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

   **判据形状不能只看签名**：03 篇 §8 范式 1 只对"近似值入口"要求误差界出参，
   而**矩阵型入口把误差界放进结果结构**（XmLinalgLuResult.err 等）⇒ 只按
   "带 XmErrBound* 出参"筛会**漏掉整族 L3**（132 个公共声明里只认出 3 个），
   那些函数就"逃过审计"了。故登记表新增**入口集 / 豁免集**两列：族显式声明
   "本族哪些入口受数值对账、哪些入口按哪一类理由豁免"，段 1 按**族表的声明**
   核对，并要求**族作用域内的每个公共函数**都落在"受测 ∪ 豁免"里 ⇒ 判据
   **变严不变松**（豁免必须带类别码，类别含义由本脚本的闭集登记）。

   **段 2（动态对账）的判据逐字实现 21 篇 §4.3 / §4.4 / §4.5**：双阈值判据用
   "参照噪声"这把尺子避免假红；ULP 用 nextafter 语义（不用 2^(e-52)，后者在
   次正规数与负数上都是错的）；收敛阶每族必须同时有正例与反例，否则这道判据
   极易恒绿（21 篇 §4.5 的原话）。

   **探针有两种形态**：标量形（`Func(x, &v, &eb)`，探针绑定 x/y/v/eb）与**矩阵
   形**（`@mat:<结果类型>:<查询入口>:<主调用>:<oracle>`，探针绑定矩阵视图 a/b/x、
   选项 opts、工作区 work、两段式查询结构 q 与结果结构 res）。矩阵形走**两段式**
   （先 Query 查容量、再 Factor 填充），并遵守 22 篇 §3.1（XM_OVERFLOW 写需求数、
   其余失败不写出参）。

   **标量形再分两个"档位"**：f64 形（`double x` + `Func(x, &v, &eb)`）与 **f32 形**
   （`float x` + `Func(x, &v, &eb)`，调用模板写成 `@f32:<oracle 配方>:<调用>`）。
   f32 形**不是"把 float 喂成 double"**：探针的入参与出参**都是 float**，参照侧
   走 `mpfr_set_flt` / `mpfr_get_flt`（256 位结果**一次**舍入到 f32 ⇒ 参照噪声
   恒为 0），ULP 判据走 **f32 单调序键距离**（21 篇 §4.4 的逐位口径在 f32 档的落法）。
   ⚠ **为什么不许用 double 语义冒充 f32**：f32 的 ulp 比 f64 大 2^29 倍 ⇒ 拿
   double 的 ulp 口径度量 f32 偏差，会让「≤ 1 ulp32」这类档位**恒红**（R11
   W-L7MP 实测到的教训）⇒ f32 入口用**独立的度量与独立的阈值**。

   **矩阵形的 oracle 不用"另一个 double 实现"**（那只是 O3 弱参照）：矩阵参照
   只能是①**可解析的已知谱/已知解**（精确参照，如 A = Q·Λ·Qᵀ 且 Q 精确正交 ⇒
   奇异值精确等于 Λ）或②**MPFR 逐元素高精度参照**（256 位 ⇒ 转 double 后
   参照自身误差 ≤ 0.5 ulp）。两类参照的配方登记在 MATRIX_ORACLE_RECIPES 里，
   配方自带"输入生成 + 参照计算"（输入与参照必须同源，否则参照无效）。

   **oracle 强度必须写在报告里**（21 篇 §4.1：量具必须说自己是什么）：O1 = MPFR
   正确舍入 / Arb 严格包围球；O2 = long double + 解析恒等式；O3 = 外部库（仅差分
   参考，**不得作为唯一判据**）；O4 = 库内恒等式（零依赖兜底）。O1 不可得时退到
   O2/O4，并在报告里明写"本次使用的是弱 oracle"。矩阵形的解析参照另标
   **O1-解析**（参照本身精确 ⇒ 参照噪声为 0）。

   **退出码 2 = SKIPPED，绝不等于通过**：扫描面为空、找不到编译器、或当前没有
   已实现数值函数（只有 L0 契约底座）时，一律返回 2 并写明"未跑不等于通过"。

   **抗 TOCTOU（rev3）**：门禁与并行组员同时跑在同一棵树上，组员删文件会让
   "列目录 -> 读文件"之间的窗口里文件消失 ⇒ 未捕获的 FileNotFoundError ⇒
   **门禁崩掉**（退出码非 0、无任何报告）。故读点统一走 tools/xmfs.py 的缓存
   （**只吞 FileNotFoundError**，权限/编码错误照旧抛出——此前本门禁 catch 的是
   整个 OSError，那会把"读不到"伪装成"读过了"，比崩掉更坏），消失的文件被记进
   台账并在汇总里报出来。**公共头集合与实现集合都是集合类判据**（覆盖面判据
   以公共头集合为分母），已消失的文件不进集合 ⇒ 按**新集合**重新判断。
依赖:   Python 3.8+（仅标准库 argparse/math/os/re/struct/subprocess/sys/tempfile）
        + 同仓 tools/xmfs.py（抗 TOCTOU 读点基元，只用标准库）
导出:   CLI：numcheck.py --root <目录> [--families <登记表>] [--selftest]
不变量: 1) 族登记表只由人手改，本脚本**永不写它**；
        2) 退出码 2 = SKIPPED（未跑不等于通过）；1 = 有判红；0 = 全绿；
        3) 报告必须写明本次使用的 oracle 强度级别；
        4) 阈值按族配置，无全局常量；
        5) 探针源码与产物全部落系统临时目录，跑完清理，**绝不写仓库内**；
        6) 族作用域内的每个公共函数必须落在"受测入口集 ∪ 豁免集"里，否则判红；
        7) 列举后文件消失 => 跳过该文件并计数，**不得崩**（其它 IO 错误照旧抛出）；
        8) **f32 档入口必须走 f32 探针形态**（float 入参/出参 + mpfr_set_flt/
           mpfr_get_flt 的参照 + f32 单调序键 ULP 口径）：f64 形态模板若指向
           f32 档入口（值出参是 float*）=> **判红**，不许静默放行（否则测的是
           double 语义）；f32 档的参照**一次**舍入到 f32（参照噪声恒为 0）。
线程:   单线程（离线工具）
变更:
   2026-11-15  rev4  ★ **f32 标量探针形态**（2026-11-15，W-R12-NC32）：本门禁
                  原先只有 f64 的标量探针 ⇒ f32 档入口（`XmSpecial_*F`，值出参是
                  `float*`）**装不进探针模型** ⇒ f32 档**至今零动态对账**
                  （R11 W-L7MP 的实测结论）。rev4 补三件事：
                  ① **探针形态**：新增 `@f32:<oracle 配方 id>:<调用表达式>` 的调用
                     模板形态（与矩阵形态同理：参照配方随调用模板走）⇒ 探针生成
                     `float x` / `float v` 并**真的调用 float 入口**（不是把 f32
                     入口喂成 double 再比）。
                  ② **oracle 侧**：f32 参照走 `mpfr_set_flt` / `mpfr_get_flt`
                     （f64 路径的 `mpfr_set_d` / `mpfr_get_d` **一字未改**）⇒ 参照
                     是「256 位结果**一次**舍入到 f32」⇒ 参照噪声恒为 0。
                  ③ **ULP 判据**：f32 入口走 **f32 单调序键 ULP 距离**（21 篇
                     §4.4 的逐位口径在 f32 档的落法）⇒ 「≤ 1 ulp32」这类档位
                     在 f32 档**可判定**（用 double 语义度量会让它恒红）。
                  配套：族表登记形态（`oracle = f32` + `@f32:` 模板）+ **防恒绿**
                  自测（故意写坏 f32 参照 ⇒ 必须判红）。
   2026-10-23  rev3  ★ 修「函数指针 typedef 被抽成公共函数声明」的判据缺陷：
                  本脚本的正则 `\b(Xm...)\s*\(([^;{}]*?)\)\s*([;{])` 遇到
                  `typedef XmStatus (*XmFoo)(...);` 会把**返回类型 `XmStatus`**
                  当成函数名、把 `*XmFoo)(...)` 整段当成参数表 ⇒ 产出**幻影
                  声明**（本仓实测 **16 条**，名字全叫 `XmStatus`）⇒ 扫描面
                  490 ⇒ **474**。危害不只计数：若某回调 typedef 的参数里出现
                  `XmErrBound*` ⇒ 幻影的 has_errbound 会是 True ⇒ 它被当成
                  **数值函数** ⇒ 触发「族登记表里没有对应族」的**假红**
                  （本仓当前 16 条恰好都不带 ⇒ **尚未触发**，属**潜伏地雷**）。
                  修法：命中位置所在**语句**（回溯到上一个 `;`/`}`/`{`）里出现
                  `typedef` ⇒ 跳过。配套加判据自测 **NC23**（25 ⇒ **26 例**）。
   2026-10-20  rev1  初版（G7 落地）：覆盖面 + 双阈值 + ULP + 收敛阶 + 判据自测。
   2026-10-21  rev2  补**矩阵型探针形态**：登记表升 v2（新增入口集/豁免集两列），
                段 1 判据按族表的声明核对（不再只看签名形状），段 2 新增矩阵
                形态（两段式 + 解析已知谱 / MPFR 逐元素参照）。
   2026-10-21  rev3  读点统一走 tools/xmfs.py（抗 TOCTOU：文件消失即跳过并
                计数、不崩；覆盖面按新集合判断）+ 端到端自测。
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

# dont_write_bytecode：门禁跑完不该在仓里落下 __pycache__（构建产物不入源码树）。
sys.dont_write_bytecode = True

# 共享的文件访问基元（读点缓存 + 消失文件台账）：只用标准库，是依赖图的叶子。
_HERE = os.path.dirname(os.path.abspath(__file__))
_TOOLS = os.path.dirname(_HERE)
if _TOOLS not in sys.path:
    sys.path.insert(0, _TOOLS)
import xmfs  # noqa: E402  (路径已就位)

GATE_NAME = "numcheck"
REGISTRY_RELPATH = "tools/gates/numcheck-families.txt"
# 登记表格式版本：rev2 起新增"入口集 / 豁免集"两列（族显式声明本族的可测入口）。
REGISTRY_FORMAT_VERSION = 2
FAMILY_FIELDS = 15

STATUS_PLANNED = "PLANNED"
STATUS_IMPLEMENTED = "IMPLEMENTED"
STATUS_SKELETON = "SKELETON"
# REFERENCED：已实现、但**不进本门禁的标量点值动态对账**，因为它的 O1 参照由
# **层内的 MPFR 参照测试**承担。
# 为什么需要这个状态（2026-10-21 补）：本门禁的动态探针是**标量点值**模型
# （`Func(x, &v, &eb)` ⇒ oracle 是一个逐点的值）。而有两类入口**形状上就装不进去**：
#   ① 误差界**在结果结构体里**（`XmNumeric_SolveOde` / `XmGeometry_Aabb` …）
#      ⇒ 探针拿不到"值出参 + 界出参"这一对；
#   ② 入口**写入数组**（节点生成器 `XmNumeric_ChebyshevNodesGauss(n, x[], &err)`）
#      ⇒ 判据是**求和恒等式**（Σw = π / 2），不是逐点值。
# ⇒ 把它们标成 PLANNED 是**撒谎**（"已登记未实现"而它们已实现）⇒ 必然长期报红；
#   标成 IMPLEMENTED 是**强迫它们用弱参照**（"另一个 double 实现" = O3，
#   21 篇 §4.1 明写 O3 **不得作为唯一判据**）⇒ 判据被放宽。
# ⇒ 第三条路：REFERENCED。**它必须自证不是逃逸口**：
#   ① 备注里必须写明**层内参照测试的仓内路径**，且该路径**必须存在**
#      （门禁逐个 stat ⇒ "随手写个 REFERENCED 逃掉审计"会被当场抓出来）；
#   ② 模式互斥、入口登记完整等**其余判据照旧适用**（该豁免的入口仍须显式豁免）。
STATUS_REFERENCED = "REFERENCED"
FAMILY_STATUS = (STATUS_PLANNED, STATUS_IMPLEMENTED, STATUS_SKELETON,
                 STATUS_REFERENCED)

# 入口集的"自动"取值：按签名形状（带 XmErrBound 出参）判定该族的数值函数。
ENTRY_AUTO = "auto"

# 豁免类别的闭集：每个豁免入口必须带一个类别码，类别含义由本表登记。
# 为什么要有闭集：豁免是"这一族里哪些入口不做逐点浮点对账"的**书面裁定**，
# 若允许自由文本，豁免就退化成"随手写个理由把函数踢出审计"⇒ 判据形同虚设。
EXEMPT_CATEGORIES: Dict[str, str] = {
    "config": "选项/查询结构的初始化与校验：非数值入口（不产出浮点结果）",
    "view": "矩阵视图与存储工具：精确操作或纯元数据，误差恒为 0",
    "capability": "后端能力查询：返回实现标识与维度上限，非数值结果",
    "skeleton": "骨架期入口：恒返回 XM_NOT_IMPLEMENTED，无数值结果可对账",
    "sampling": "采样/随机化入口：样本无固定真值，按 03 篇 §8 范式 1 的采样例外",
    "estimate": "只给估计值、不给上界的量：无可认证的逐点参照",
    "unsupported": "显式拒绝的入口：恒返回 XM_UNSUPPORTED，不产出结果",
    "todo": "已实现但本轮未建立参照口径：登记为待补（不得静默留空）",
}

# 探针采样规模（固定输入 + 可复现随机输入）。固定输入保证每次跑的样本集完全一致。
PROBE_SAMPLES_FIXED = 12
PROBE_SAMPLES_RANDOM = 12
PROBE_SEED = 0x9E3779B97F4A7C15

LEVEL_O1 = "O1"
LEVEL_O2 = "O2"
LEVEL_O3 = "O3"
LEVEL_O4 = "O4"

# 族级 oracle 的"矩阵形态"声明：真正的参照配方由每个矩阵调用模板自带
# （见 MATRIX_ORACLE_RECIPES）；族级只声明"本族走矩阵形态"。
ORACLE_MATRIX = "matrix"

# 族级 oracle 的"f32 标量形态"声明：与矩阵形态同理，真正的参照配方由**每个
# f32 调用模板自带**（见 ORACLE_RECIPES 里的 `f32_*` 配方）⇒ 为什么必须自带：
# f32 档的参照与 f64 档**不是同一个东西**（MPFR 侧必须走 mpfr_set_flt /
# mpfr_get_flt ⇒ 参照是"256 位结果**一次**舍入到 f32"）⇒ 共用 f64 配方就等于
# 用 double 语义冒充 f32（21 篇 §4.4）。
ORACLE_F32 = "f32"

# 标量档位（探针形态按**被测入口的公共声明**逐入口选择）。
KIND_F64 = "f64"
KIND_F32 = "f32"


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


# ── f32 档的位级原语（21 篇 §4.4 的逐位口径在 f32 档的落法）─────────────────
#
# 为什么必须单列一套：f32 的 ulp 是 f64 的 2^29 倍 ⇒ **用 double 语义度量 f32
# 偏差**（拿 f64 的 ulp_size 去算）会让「≤ 1 ulp32」这类档位**恒红**
# （R11 W-L7MP 实测到的教训：判据恒红 ⇒ 门禁要么假红要么被"放宽"掉 ⇒ 两种
# 都比"没有 f32 对账"更坏）。
#
# 为什么用**单调序键**而不是"逐段算 ulp 再累加"：f32 的 ulp 随二进制阶跳变
# （阶 e 处的 ulp = 2^(e-23)），且有符号零点、次正规数、±Inf/NaN ⇒ 逐段累加
# 极易错（负数区的 ulp 方向、次正规数区的跨段都会算错）⇒ 改用**单调序键**：
# 把 32 位模式映射成数轴上**单调递增**的整数 ⇒ 两个 f32 的 ULP 距离 = 序键之差
# （相邻可表示数的序键差恰为 1 ⇒ 差值本身就是"差几个 ulp32"）。

def f32_order_key(bits: int) -> int:
    """f32 位模式 → **单调序键**（数轴上单调递增的整数）。

    正数：键 = 位模式本身（IEEE-754 正浮点的位序与数值序一致）；
    负数：键 = −(去掉符号位的模式)（⇒ 负数区单调**递减**，与数轴一致）；
    ±0：键都取 0（⇒ −0 与 +0 的距离为 0，符合"它们是同一个数"的语义）。
    """
    bits &= 0xFFFFFFFF
    if bits & 0x80000000:
        return -(bits & 0x7FFFFFFF)
    return bits


def f32_ulp_distance(bits_a: int, bits_b: int) -> int:
    """两个 f32 之间的 ULP32 距离（单调序键之差，绝对值）。"""
    return abs(f32_order_key(bits_a) - f32_order_key(bits_b))


def f32_is_finite(bits: int) -> bool:
    """位模式是否表示有限 f32（排除 Inf / NaN）。"""
    return (bits & 0x7F800000) != 0x7F800000


def ulp_verdict_f32(computed_bits: int, oracle_bits: int,
                    n_ulp: float) -> Judgement:
    """f32 档的 ULP 判据（**f32 口径**：单调序键距离）。

    与 f64 的 ulp_verdict 同形，但**度量口径不同**：距离的单位是 **ulp32**，
    不是 f64 的 ulp64 ⇒ 阈值独立于 f64 族（f32 档用 ≤ 1 ulp32，见 11 篇 §4.15.1）。
    """
    if not f32_is_finite(computed_bits) or not f32_is_finite(oracle_bits):
        return Judgement("RED", math.inf, "f32 值非有限：ULP32 判据不适用")
    dist = f32_ulp_distance(computed_bits, oracle_bits)
    if dist <= n_ulp:
        return Judgement("GREEN", float(dist), "%d ULP32 <= 档位 %.1f" % (dist, n_ulp))
    return Judgement("RED", float(dist), "%d ULP32 > 档位 %.1f" % (dist, n_ulp))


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
    entries: Tuple[str, ...]     # 受测入口集（("auto",) = 按签名形状自动判定）
    exempt: Tuple[str, ...]      # 豁免入口集（"函数名#类别码"）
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
    """从已挖空注释的源码里取公共函数声明（排除类/结构体内的成员声明）。

    ★ **函数指针 typedef 必须排除**（2026-10-23 修）：本函数的正则
    `\\b(Xm[A-Za-z0-9_]*)\\s*\\(([^;{}]*?)\\)\\s*([;{])` 遇到
    `typedef XmStatus (*XmNumericEval)(const double* x, ..., void* userData);`
    时，会把 **`XmStatus`（返回类型）当成函数名**、把
    `*XmNumericEval)(...)` 整段当成参数表 ⇒ 产出一条**幻影声明**
    （本仓实测 16 条，名字全叫 `XmStatus`）。
    ⇒ 危害：① 扫描面计数被注水（实测 490 vs 真实 474）；
    ② **更危险**：若某条回调 typedef 的参数里出现 `XmErrBound*`
    ⇒ 这条幻影的 `has_errbound` 会是 **True** ⇒ 它会被当成**数值函数**
    ⇒ 触发「族登记表里没有对应族」的**假红**（本仓当前 16 条恰好都不带
    `XmErrBound*` ⇒ **尚未触发**，属**潜伏地雷**）。
    ⇒ 判据：**函数指针 typedef 不是公共函数声明** ⇒ 命中位置所在的**语句**
    （回溯到上一个 `;` / `}`）里出现 `typedef` ⇒ 跳过。
    """
    out: List[FuncDecl] = []
    bodies = _type_body_ranges(code)
    for m in RE_DECL.finditer(code):
        pos = m.start()
        if any(lo <= pos <= hi for lo, hi in bodies):
            continue                      # 类/结构体内的成员声明不是公共 ABI 面
        if m.group(3) == "{":
            continue                      # 定义，不是声明
        stmt_start = max(code.rfind(";", 0, pos), code.rfind("}", 0, pos),
                         code.rfind("{", 0, pos)) + 1
        if "typedef" in code[stmt_start:pos]:
            continue                      # 函数指针 typedef：不是公共函数声明
        args = m.group(2)
        line = code.count("\n", 0, pos) + 1
        out.append(FuncDecl(m.group(1), rel, line, " ".join(args.split()),
                            bool(RE_CERT_PTR.search(args)),
                            bool(RE_ERRBOUND_PTR.search(args))))
    return out


def read_text(path: str) -> str:
    """严格读（UTF-8，坏字节替换）。门禁不因编码问题崩掉。

    抗 TOCTOU 的读点走 tools/xmfs.py 的 XmSourceCache.get（只吞
    FileNotFoundError）；本函数保留为**低层读**，自测靠替换它来模拟"列举后、
    读取前被并行删除"。
    """
    return xmfs.read_text(path)


def new_cache() -> xmfs.XmSourceCache:
    """本门禁的读点缓存（读点经 tools/xmfs.py 的统一安全入口）。"""
    return xmfs.XmSourceCache(tool="numcheck", reader=lambda path: read_text(path))


def scan_public_functions(include_dir: str, root: str,
                           cache: Optional[xmfs.XmSourceCache] = None) -> List[FuncDecl]:
    """扫 include/XMath 下所有公共头，取全部公共函数声明。

    **集合类判据按新集合判断**：已消失的公共头不进声明集合（覆盖面判据以公共
    头集合为分母，消失的头已经不在那棵树里了）。
    """
    if cache is None:
        cache = new_cache()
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
            text = cache.get(rel, full)
            if text is None:
                continue                        # 文件已消失：不进声明集合
            out += _decls_in(strip_comments(text), rel)
    return out


def scan_numeric_functions(include_dir: str, root: str,
                           cache: Optional[xmfs.XmSourceCache] = None) -> List[FuncDecl]:
    """扫 include/XMath 下所有公共头，取带 XmErrBound 出参的公共函数。

    "数值函数"的判据形状就是**带误差界出参**（出处 03 篇 §3 / §8 范式 1）：
    没有误差界出参的入口要么是精确算术（误差恒为 0，带界是伪信息），要么是
    资源/能力类接口，不进数值对账。
    """
    return [d for d in scan_public_functions(include_dir, root, cache) if d.has_errbound]


def decl_scalar_kind(decl: FuncDecl) -> Optional[str]:
    """判定公共声明的**标量档位**（f32 / f64 / None = 标量探针装不下）。

    判据形状（03 篇 §8 范式 1 + f32 档的 ABI 形状）：
      · **值出参**必须是 `float*`（f32 档）或 `double*`（f64 档），且有且只有一个；
      · **标量入参**必须与值出参**同档**（全 float 或全 double）；
      · 带数组入参 / 枚举首参 / 整型首参的入口**装不进**标量探针
        （例：`XmSpecial_OrthoEvalF(uint8_t family, int32_t n, const float* params,`
        `float x, float* value, XmErrBound* err)` ⇒ 返回 None）⇒ **不得**把它
        当成 f64 入口去喂 double。
    """
    args = decl.args
    parts: List[str] = []
    depth = 0
    cur = ""
    for ch in args:
        if ch == "," and depth == 0:
            parts.append(cur)
            cur = ""
            continue
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        cur += ch
    if cur.strip():
        parts.append(cur)

    out_kind: Optional[str] = None
    in_kind: Optional[str] = None
    n_value_out = 0
    for raw in parts:
        p = " ".join(raw.split())
        if not p:
            continue
        # ⚠ 指针星在**类型与名字之间**（`float* value`）⇒ 不能用 endswith("*")
        #   判定（那只会命中 `float*value` 这种没空格的写法）⇒ 按"整段里有没有星"判。
        is_ptr = "*" in p
        toks = [t for t in p.replace("*", " ").split() if t]
        if not toks:
            continue
        base = [t for t in toks[:-1] if t != "const"]
        if not base:
            continue
        if base == ["XmErrBound"]:
            continue                     # 误差界出参（22 篇 §3.1 的唯一诊断出参）
        if is_ptr:
            if (len(base) == 1 and base[0] in ("float", "double")
                    and "const" not in p.split()):
                n_value_out += 1
                out_kind = KIND_F32 if base[0] == "float" else KIND_F64
                continue
            return None                  # 数组入参 / 其它指针：标量探针装不下
        if len(base) != 1 or base[0] not in ("float", "double"):
            return None                  # 整型 / 枚举首参：标量探针装不下
        k = KIND_F32 if base[0] == "float" else KIND_F64
        if in_kind is None:
            in_kind = k
        elif in_kind != k:
            return None                  # 入参档位不一致：装不下
    if n_value_out != 1 or out_kind is None:
        return None
    if in_kind is not None and in_kind != out_kind:
        return None                      # 入参与出参档位不一致：装不下
    return out_kind


def _to_float(text: str) -> Optional[float]:
    """把阈值字段解析成数值；TBD / 空 / 非法一律返回 None（= 未配置）。"""
    t = text.strip()
    if t in ("", "-", "TBD", "tbd", "none", "None"):
        return None
    try:
        return float(t)
    except ValueError:
        return None


def load_registry(path: str, cache: Optional[xmfs.XmSourceCache] = None,
                 root: Optional[str] = None
                 ) -> Tuple[List[Family], List[str], Optional[int]]:
    """读族登记表。返回 (族列表, 格式错误, 版本号)。

    登记表**只读**：本函数不写回任何内容（族登记表由人手改，见盒式头不变量）。

    **抗 TOCTOU**：登记表在读取时被并行删掉 ⇒ 与"读不到"同义（判据无扫描面，
    报出来而不是崩）；权限/编码等其它 IO 错误**照旧抛出**。

    `root` 供 REFERENCED 族校验"层内参照测试路径"是否存在；缺省时按登记表路径
    （`<root>/tools/gates/numcheck-families.txt`）反推。
    """
    if cache is None:
        cache = new_cache()
    if root is None:
        root = os.path.dirname(os.path.dirname(
            os.path.dirname(os.path.abspath(path))))
    families: List[Family] = []
    errors: List[str] = []
    version: Optional[int] = None
    raw = cache.get(os.path.basename(path), path)
    if raw is None:
        return [], ["族登记表读不到：%s（不存在或已被并行删除）" % path], None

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
        entry_text = parts[5]
        exempt_text = parts[6]
        tol_rel = _to_float(parts[7])
        kref = _to_float(parts[8])
        stab = _to_float(parts[9])
        ulp_n = _to_float(parts[10])
        order = _to_float(parts[11])
        order_eps = _to_float(parts[12])
        levels: List[float] = []
        for item in parts[13].split(","):
            item = item.strip()
            if item in ("", "-", "TBD"):
                continue
            val = _to_float(item)
            if val is None:
                errors.append("族登记表第 %d 行的加密序列项 `%s` 不是数值" % (lineno, item))
            else:
                levels.append(val)
        note = parts[14]

        if not name:
            errors.append("族登记表第 %d 行族名为空" % lineno)
        if status not in FAMILY_STATUS:
            errors.append("族登记表第 %d 行族 `%s` 的状态 `%s` 非法（合法值 %s）"
                          % (lineno, name, status, "/".join(FAMILY_STATUS)))
        pats = tuple(p.strip() for p in patterns.split(",") if p.strip())
        if not pats:
            errors.append("族登记表第 %d 行族 `%s` 没有匹配模式" % (lineno, name))
        call_list = tuple(c.strip() for c in calls.split(";") if c.strip() and c.strip() != "-")

        # 入口集：`auto` = 按签名形状自动判定；否则是显式受测入口名单。
        if entry_text.strip() == ENTRY_AUTO:
            entries: Tuple[str, ...] = (ENTRY_AUTO,)
        else:
            entries = tuple(e.strip() for e in entry_text.split(";")
                            if e.strip() and e.strip() != "-")
            if not entries:
                errors.append("族登记表第 %d 行族 `%s` 的入口集为空（写 `auto` 或列出受测入口）"
                              % (lineno, name))

        # 豁免集：`函数名#类别码`；类别码必须在闭集里（豁免要有可核对的类别）。
        exempt: List[str] = []
        for item in exempt_text.split(";"):
            item = item.strip()
            if not item or item == "-":
                continue
            if "#" not in item:
                errors.append("族登记表第 %d 行族 `%s` 的豁免项 `%s` 缺类别码"
                              "（格式 `函数名#类别`，类别见 EXEMPT_CATEGORIES）"
                              % (lineno, name, item))
                continue
            fname, cat = item.rsplit("#", 1)
            fname = fname.strip()
            cat = cat.strip()
            if cat not in EXEMPT_CATEGORIES:
                errors.append("族登记表第 %d 行族 `%s` 的豁免项 `%s` 的类别 `%s` 不在闭集里"
                              "（合法类别：%s）"
                              % (lineno, name, fname, cat, "/".join(sorted(EXEMPT_CATEGORIES))))
                continue
            exempt.append("%s#%s" % (fname, cat))

        if status == STATUS_REFERENCED:
            # REFERENCED 必须**自证不是逃逸口**：备注里写明层内参照测试的仓内路径，
            # 门禁**逐个 stat 它** ⇒ "随手写个 REFERENCED 把族踢出审计"会被当场抓出。
            cand = re.findall(r"[\w./-]*tests/[\w./-]*[\w./-]", note)
            cand = [c.rstrip(".,;:)）】") for c in cand]
            cand = [c for c in cand if c]
            if not cand:
                errors.append("族 `%s` 状态为 REFERENCED，但备注里没有写明层内参照测试的"
                              "仓内路径（须形如 tests/Unit/... ⇒ 门禁会 stat 它，"
                              "路径不存在即判红）" % name)
            else:
                missing = [c for c in cand
                           if not os.path.exists(os.path.join(root, c))]
                if missing:
                    errors.append("族 `%s` 状态为 REFERENCED，但备注里指明的层内参照测试"
                              "路径在仓内不存在：%s（REFERENCED 不是逃逸口："
                              "参照测试必须真的在仓里）"
                              % (name, "、".join(missing)))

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
        families.append(Family(name, status, pats, oracle, call_list, entries,
                                tuple(exempt), tol_rel, kref, stab, ulp_n, order,
                                order_eps, tuple(levels), note, lineno))

    names = [f.name for f in families]
    for name in sorted(set(names)):
        if names.count(name) > 1:
            errors.append("族名重复：`%s`（族名必须唯一）" % name)
    return families, errors, version


def scan_src_definitions(src_dir: str, cache: Optional[xmfs.XmSourceCache] = None
                         ) -> Dict[str, str]:
    """扫 src/ 下的函数定义，返回 {函数名: 相对路径}。

    用途：**核验族状态是否陈旧**。族登记表的 SKELETON 意思是"公共头已声明、
    实现还没落地"；若 src/ 下已经出现该函数的定义，说明状态该更新了——报告警，
    不判红（状态陈旧由人裁定，门禁不替人改登记表）。

    **集合类判据按新集合判断**：已消失的实现文件不进定义集合。
    """
    if cache is None:
        cache = new_cache()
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
            rel = os.path.relpath(full, src_dir).replace("\\", "/")
            text = cache.get(rel, full)
            if text is None:
                continue                        # 文件已消失：不进定义集合
            for m in re_def.finditer(text):
                out.setdefault(m.group(1), rel)
    return out


def _match_pattern(pattern: str, name: str) -> bool:
    """匹配模式：精确名，或前缀通配（结尾一个 `*`）。"""
    if pattern.endswith("*"):
        return name.startswith(pattern[:-1])
    return name == pattern


# f32 标量形态的调用模板：`@f32:<oracle 配方 id>:<调用表达式>`
RE_F32_TPL = re.compile(r"^@f32:([^:]*):(.*)$", re.S)


class F32Template(NamedTuple):
    """f32 标量形态的一条调用模板。"""

    oracle_id: str
    call: str
    func: str


def parse_f32_template(tpl: str) -> Optional[F32Template]:
    """解析 `@f32:<oracle 配方 id>:<调用表达式>`。

    为什么要有这个形态（2026-11-15，W-R12-NC32）：f32 档的**参照**与 f64 档
    **不是同一个东西**（MPFR 侧必须走 mpfr_set_flt / mpfr_get_flt ⇒ 参照是
    「256 位结果**一次**舍入到 f32」）⇒ f32 入口**不能共用** f64 的 oracle 配方
    ⇒ 参照配方随调用模板走（与矩阵形态同理）。

    畸形模板**返回 None**（由调用方判红并说明），**不抛异常**：f32 形态的模板
    少一段只会让该入口无参照 ⇒ 判红即可，不必中断整族。
    """
    m = RE_F32_TPL.match(tpl.strip())
    if not m:
        return None
    oracle_id = m.group(1).strip()
    call = m.group(2).strip()
    fm = RE_CALL_HEAD.match(call)
    if not fm:
        return None
    return F32Template(oracle_id, call, fm.group(1))


def template_func_name(tpl: str) -> Optional[str]:
    """取调用模板的被测函数名（标量形态 / f32 形态 / 矩阵形态都支持）。"""
    stripped = tpl.strip()
    if stripped.startswith("@mat:"):
        try:
            mt = parse_matrix_template(stripped)
        except ValueError:
            return None
        return mt.func if mt is not None else None
    if stripped.startswith("@f32:"):
        ft = parse_f32_template(stripped)
        return ft.func if ft is not None else None
    m = RE_CALL_HEAD.match(stripped)
    return m.group(1) if m else None


def check_coverage(all_funcs: Sequence[FuncDecl], families: Sequence[Family],
                   src_defs: Optional[Dict[str, str]] = None
                   ) -> Tuple[List[str], List[str], Dict[str, List[str]]]:
    """段 1 的比对。返回 (错误, 警告, 函数 -> 族名列表)。

    **判据形状按族配置**（不比"只看签名"更松）：
      · 入口集 = `auto` 的族：沿用"带 XmErrBound 出参"作数值函数判据（rev1 口径）；
      · 入口集 = 显式名单的族：**族作用域内的每个公共函数**必须落在
        "受测入口 ∪ 豁免入口"里 —— 既不在受测名单也不在豁免名单 ⇒ 判红
        （新增公共函数必须显式登记，否则它逃过了动态对账）。

    为什么必须显式登记：03 篇 §8 范式 1 只对"近似值入口"要求误差界出参，
    而矩阵型入口把误差界放进**结果结构**（XmLinalgLuResult.err 等）⇒ 只按
    签名形状筛会把整族矩阵型入口漏出审计面。
    """
    errors: List[str] = []
    warns: List[str] = []
    owner: Dict[str, List[str]] = {}
    errbound = [d for d in all_funcs if d.has_errbound]

    for fn in errbound:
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
        scope = [fn for fn in all_funcs
                 if any(_match_pattern(p, fn.name) for p in fam.patterns)]
        declared_names = set(fn.name for fn in scope)
        if fam.entries == (ENTRY_AUTO,):
            audited = set(fn.name for fn in scope if fn.has_errbound)
        else:
            audited = set(fam.entries)
            exempt_names = set(e.rsplit("#", 1)[0] for e in fam.exempt)
            for fn_name in sorted(declared_names - audited - exempt_names):
                errors.append("族 `%s` 的公共函数 %s 既不在受测入口集也不在豁免集："
                              "它逃过了动态对账（新增公共函数必须显式登记）"
                              % (fam.name, fn_name))
            for fn_name in sorted(audited - declared_names):
                errors.append("族 `%s` 的受测入口 %s 不在公共头的声明里（登记陈旧？）"
                              % (fam.name, fn_name))
            for fn_name in sorted(exempt_names - declared_names):
                errors.append("族 `%s` 的豁免入口 %s 不在公共头的声明里（登记陈旧？）"
                              % (fam.name, fn_name))
            for fn_name in sorted(audited & exempt_names):
                errors.append("族 `%s` 的入口 %s 同时登记为受测与豁免：裁定矛盾"
                              % (fam.name, fn_name))

        if not scope:
            if fam.status == STATUS_IMPLEMENTED:
                warns.append("族 `%s` 标为 IMPLEMENTED，但公共头尚无对应声明（状态可能未更新）"
                             % fam.name)
            continue
        if fam.status == STATUS_IMPLEMENTED:
            called = set()
            for tpl in fam.calls:
                fname = template_func_name(tpl)
                if fname is None:
                    errors.append("族 `%s` 的调用模板 `%s` 解析不出函数名" % (fam.name, tpl))
                    continue
                called.add(fname)
            for fn_name in sorted(audited - called):
                errors.append("族 `%s` 的受测入口 %s 没有对应的调用模板："
                              "该函数逃过了动态对账" % (fam.name, fn_name))
            for fn_name in sorted(called - audited):
                errors.append("族 `%s` 的调用模板指向 %s，但它不在本族的受测入口集里"
                              % (fam.name, fn_name))
        if fam.status == STATUS_SKELETON and src_defs:
            for fn in scope:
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

# f32 档的 MPFR 载体：**入参**用 mpfr_set_flt（取的是探针那个 float 本身，
# 与被测逐位同源）、**出参**用 mpfr_get_flt（256 位结果**一次**舍入到 f32 ⇒
# 参照噪声恒为 0）。若沿用 f64 的 mpfr_set_d/mpfr_get_d，参照会多带一次舍入 ⇒
# 参照噪声不再为 0 ⇒ 判据被污染（21 篇 §4.1）。
_F32_MPFR_HEAD = (
    "mpfr_t nm_o;\n"
    "mpfr_init2(nm_o, 256);\n"
    "mpfr_set_flt(nm_o, (float)(x), MPFR_RNDN);\n"
)
_F32_MPFR_TAIL = (
    "float oracle_val = mpfr_get_flt(nm_o, MPFR_RNDN);\n"
    "mpfr_clear(nm_o);"
)

ORACLE_RECIPES: Dict[str, Dict] = {
    "none": {
        "desc": "无 oracle（本族尚未配对账判据）",
        "impl": {},
        "x": None,
        "y": None,
    },
    ORACLE_MATRIX: {
        "desc": "矩阵形态：参照由每个调用模板自带的矩阵 oracle 配方给出"
                "（O1-解析 = 可解析的已知谱/已知解；O1-MPFR = 256 位逐元素重算）",
        "impl": {},
        "x": None,
        "y": None,
    },
    ORACLE_F32: {
        "desc": "f32 标量形态：参照由每个 @f32 调用模板自带的 f32 配方给出"
                "（O1 = MPFR 256 位算完**一次**舍入到 f32）",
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
    # ── L7 特殊函数缺的标量配方（2026-10-21 补）─────────────────────────────
    # 为什么补：L7 交付了 Elementary/Gamma/ErrorFunction 三族共 13 个可对账入口，
    # 但本表原先只有 exp/log/sin/cos/tan/sqrt/gamma/pow/atan2 八个配方 ⇒ 其余入口
    # 在 numcheck 侧**没有可用参照**（不是"没测"，是"测不了"）。补齐后这 13 个入口
    # 才能进动态对账（21 篇 §4.2 的 O1 逐点对账）。
    # **为什么不用 long double 当唯一参照**：各家 libm 的末位差异是常态（03 篇 §6.2），
    # long double 只在本机 x86-64 上是 80 位扩展，跨平台还会退化 ⇒ O2 只能做**兜底**
    # （MPFR 不可用时降级），**O1-MPFR 才是判据本体**。
    "mpfr_asin": {
        "desc": "asin：O1 = MPFR 256 位正确舍入；O2 = long double asinl",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_asin(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = asinl((long double)x);",
        },
        "x": (-1.0, 1.0),
        "y": None,
    },
    "mpfr_acos": {
        "desc": "acos：O1 = MPFR 256 位正确舍入；O2 = long double acosl",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_acos(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = acosl((long double)x);",
        },
        "x": (-1.0, 1.0),
        "y": None,
    },
    "mpfr_atan": {
        "desc": "atan：O1 = MPFR 256 位正确舍入；O2 = long double atanl",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_atan(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = atanl((long double)x);",
        },
        "x": (-10.0, 10.0),
        "y": None,
    },
    "mpfr_sinh": {
        "desc": "sinh：O1 = MPFR 256 位正确舍入；O2 = long double sinhl",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_sinh(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = sinhl((long double)x);",
        },
        "x": (-20.0, 20.0),
        "y": None,
    },
    "mpfr_cosh": {
        "desc": "cosh：O1 = MPFR 256 位正确舍入；O2 = long double coshl",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_cosh(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = coshl((long double)x);",
        },
        "x": (-20.0, 20.0),
        "y": None,
    },
    "mpfr_tanh": {
        "desc": "tanh：O1 = MPFR 256 位正确舍入；O2 = long double tanhl",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_tanh(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = tanhl((long double)x);",
        },
        "x": (-20.0, 20.0),
        "y": None,
    },
    "mpfr_erf": {
        "desc": "erf：O1 = MPFR 256 位正确舍入；O2 = long double erfl",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_erf(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = erfl((long double)x);",
        },
        "x": (-6.0, 6.0),
        "y": None,
    },
    "mpfr_erfc": {
        "desc": "erfc：O1 = MPFR 256 位正确舍入；O2 = long double erfcl",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_erfc(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = erfcl((long double)x);",
        },
        "x": (-6.0, 6.0),
        "y": None,
    },
    "mpfr_lngamma": {
        "desc": "log|Γ|：O1 = MPFR 256 位正确舍入（mpfr_lngamma，x > 0）；"
                "O2 = long double lgammal",
        "impl": {
            LEVEL_O1: _MPFR_HEAD + "mpfr_lngamma(nm_o, nm_o, MPFR_RNDN);\n" + _MPFR_TAIL,
            LEVEL_O2: "long double oracle_val = lgammal((long double)x);",
        },
        "x": (1.0e-8, 1.0e4),
        "y": None,
    },
    "mpfr_gamma_inc_p": {
        "desc": "正则化下不完全 Γ P(a,x)：O1 = MPFR 256 位；"
                "P(a,x) = 1 − Γ(a,x)/Γ(a)（mpfr_gamma_inc 给的是**未正则化的上**不完全 Γ，"
                "已在 MPFR 4.2.2 上实测判定）",
        "impl": {
            LEVEL_O1: ("mpfr_t nm_o;\n"
                       "mpfr_t nm_b;\n"
                       "mpfr_t nm_g;\n"
                       "mpfr_init2(nm_o, 256);\n"
                       "mpfr_init2(nm_b, 256);\n"
                       "mpfr_init2(nm_g, 256);\n"
                       "mpfr_set_d(nm_o, (double)(x), MPFR_RNDN);\n"
                       "mpfr_set_d(nm_b, (double)(y), MPFR_RNDN);\n"
                       "mpfr_gamma_inc(nm_g, nm_o, nm_b, MPFR_RNDN);\n"
                       "mpfr_gamma(nm_o, nm_o, MPFR_RNDN);\n"
                       "mpfr_div(nm_g, nm_g, nm_o, MPFR_RNDN);\n"
                       "mpfr_ui_sub(nm_o, 1, nm_g, MPFR_RNDN);\n"
                       "long double oracle_val = (long double)mpfr_get_d(nm_o, MPFR_RNDN);\n"
                       "mpfr_clear(nm_g);\n"
                       "mpfr_clear(nm_b);\n"
                       "mpfr_clear(nm_o);"),
        },
        "x": (0.1, 10.0),     # 形状参数 a
        "y": (0.0, 60.0),     # 自变量 x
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
    # ── f32 档的标量配方（2026-11-15，W-R12-NC32）────────────────────────────
    # 为什么必须单列一套（**不是**把 f64 配方换个名字）：
    #   ① **参照侧**：f32 档的参照是「MPFR 256 位算完**一次**舍入到 f32」
    #      ⇒ MPFR 侧必须用 mpfr_set_flt / mpfr_get_flt；若沿用 f64 的
    #      mpfr_set_d / mpfr_get_d，参照会变成「先舍入到 double 再当 f32」
    #      ⇒ 参照自身带上一次多余舍入 ⇒ 参照噪声不再为 0 ⇒ 判据被污染。
    #   ② **入参侧**：f32 探针的入参是 float 变量 ⇒ mpfr_set_flt 取到的就是
    #      **探针喂进去的那个 float**（与被测逐位同源）⇒ 无双重舍入歧义。
    #   ③ **度量侧**：f32 档的 ULP 走 f32 单调序键（见 ulp_verdict_f32）。
    # ⚠ O2（long double）只能做**兜底**：它是 O1 不可得时的降级，且经
    #   long double → float 的舍入仍可能与正确舍入差 1 ulp32 ⇒ 报告里必须
    #   写明「本次用的是弱 oracle」（21 篇 §4.1 的纪律，本脚本已强制打印）。
    "f32_exp": {
        "desc": "f32 exp：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double expl",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_exp(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)expl((long double)x);",
        },
        "x": (-4.0, 4.0),
        "y": None,
    },
    "f32_log": {
        "desc": "f32 log：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double logl",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_log(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)logl((long double)x);",
        },
        "x": (0.05, 4.0),
        "y": None,
    },
    "f32_sin": {
        "desc": "f32 sin：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double sinl",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_sin(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)sinl((long double)x);",
        },
        "x": (-6.283185307179586, 6.283185307179586),
        "y": None,
    },
    "f32_cos": {
        "desc": "f32 cos：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double cosl",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_cos(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)cosl((long double)x);",
        },
        "x": (-6.283185307179586, 6.283185307179586),
        "y": None,
    },
    "f32_tan": {
        "desc": "f32 tan：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double tanl",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_tan(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)tanl((long double)x);",
        },
        "x": (-1.5, 1.5),
        "y": None,
    },
    "f32_asin": {
        "desc": "f32 asin：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double asinl",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_asin(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)asinl((long double)x);",
        },
        "x": (-1.0, 1.0),
        "y": None,
    },
    "f32_acos": {
        "desc": "f32 acos：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double acosl",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_acos(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)acosl((long double)x);",
        },
        "x": (-1.0, 1.0),
        "y": None,
    },
    "f32_atan": {
        "desc": "f32 atan：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double atanl",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_atan(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)atanl((long double)x);",
        },
        "x": (-10.0, 10.0),
        "y": None,
    },
    "f32_sinh": {
        "desc": "f32 sinh：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double sinhl",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_sinh(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)sinhl((long double)x);",
        },
        "x": (-20.0, 20.0),
        "y": None,
    },
    "f32_cosh": {
        "desc": "f32 cosh：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double coshl",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_cosh(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)coshl((long double)x);",
        },
        "x": (-20.0, 20.0),
        "y": None,
    },
    "f32_tanh": {
        "desc": "f32 tanh：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double tanhl",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_tanh(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)tanhl((long double)x);",
        },
        "x": (-20.0, 20.0),
        "y": None,
    },
    "f32_erf": {
        "desc": "f32 erf：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double erfl",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_erf(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)erfl((long double)x);",
        },
        "x": (-6.0, 6.0),
        "y": None,
    },
    "f32_erfc": {
        "desc": "f32 erfc：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double erfcl",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_erfc(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)erfcl((long double)x);",
        },
        "x": (-6.0, 6.0),
        "y": None,
    },
    "f32_gamma": {
        "desc": "f32 Γ：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double tgamma（估计值）",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_gamma(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)tgamma((long double)x);",
        },
        "x": (0.05, 6.0),
        "y": None,
    },
    "f32_lngamma": {
        "desc": "f32 log|Γ|：O1 = MPFR 256 位算完一次舍入到 f32（mpfr_lngamma，x > 0）；"
                "O2 = long double lgammal",
        "impl": {
            LEVEL_O1: _F32_MPFR_HEAD + "mpfr_lngamma(nm_o, nm_o, MPFR_RNDN);\n" + _F32_MPFR_TAIL,
            LEVEL_O2: "float oracle_val = (float)lgammal((long double)x);",
        },
        "x": (1.0e-8, 1.0e4),
        "y": None,
    },
    "f32_pow": {
        "desc": "f32 pow：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double powl",
        "impl": {
            LEVEL_O1: ("mpfr_t nm_o;\n"
                       "mpfr_t nm_b;\n"
                       "mpfr_init2(nm_o, 256);\n"
                       "mpfr_init2(nm_b, 256);\n"
                       "mpfr_set_flt(nm_o, (float)(x), MPFR_RNDN);\n"
                       "mpfr_set_flt(nm_b, (float)(y), MPFR_RNDN);\n"
                       "mpfr_pow(nm_o, nm_o, nm_b, MPFR_RNDN);\n"
                       "float oracle_val = mpfr_get_flt(nm_o, MPFR_RNDN);\n"
                       "mpfr_clear(nm_b);\n"
                       "mpfr_clear(nm_o);"),
            LEVEL_O2: "float oracle_val = (float)powl((long double)x, (long double)y);",
        },
        "x": (0.05, 4.0),
        "y": (0.5, 3.0),
    },
    "f32_atan2": {
        "desc": "f32 atan2：O1 = MPFR 256 位算完一次舍入到 f32；O2 = long double atan2l",
        "impl": {
            LEVEL_O1: ("mpfr_t nm_o;\n"
                       "mpfr_t nm_b;\n"
                       "mpfr_init2(nm_o, 256);\n"
                       "mpfr_init2(nm_b, 256);\n"
                       "mpfr_set_flt(nm_o, (float)(x), MPFR_RNDN);\n"
                       "mpfr_set_flt(nm_b, (float)(y), MPFR_RNDN);\n"
                       "mpfr_atan2(nm_o, nm_b, nm_o, MPFR_RNDN);\n"
                       "float oracle_val = mpfr_get_flt(nm_o, MPFR_RNDN);\n"
                       "mpfr_clear(nm_b);\n"
                       "mpfr_clear(nm_o);"),
            LEVEL_O2: "float oracle_val = (float)atan2l((long double)y, (long double)x);",
        },
        "x": (-4.0, 4.0),
        "y": (-4.0, 4.0),
    },
    "f32_gamma_inc_p": {
        "desc": "f32 正则化下不完全 Γ P(a,x)：O1 = MPFR 256 位算完一次舍入到 f32"
                "（P(a,x) = 1 − Γ(a,x)/Γ(a)，mpfr_gamma_inc 给的是**未正则化的上**"
                "不完全 Γ）；⚠ 无 O2 兜底（libm 无对应函数）⇒ MPFR 不可得时本配方"
                "**判为不可用**（未跑不等于通过，不许拿弱参照顶替）",
        "impl": {
            LEVEL_O1: ("mpfr_t nm_o;\n"
                       "mpfr_t nm_b;\n"
                       "mpfr_t nm_g;\n"
                       "mpfr_init2(nm_o, 256);\n"
                       "mpfr_init2(nm_b, 256);\n"
                       "mpfr_init2(nm_g, 256);\n"
                       "mpfr_set_flt(nm_o, (float)(x), MPFR_RNDN);\n"
                       "mpfr_set_flt(nm_b, (float)(y), MPFR_RNDN);\n"
                       "mpfr_gamma_inc(nm_g, nm_o, nm_b, MPFR_RNDN);\n"
                       "mpfr_gamma(nm_o, nm_o, MPFR_RNDN);\n"
                       "mpfr_div(nm_g, nm_g, nm_o, MPFR_RNDN);\n"
                       "mpfr_ui_sub(nm_o, 1, nm_g, MPFR_RNDN);\n"
                       "float oracle_val = mpfr_get_flt(nm_o, MPFR_RNDN);\n"
                       "mpfr_clear(nm_g);\n"
                       "mpfr_clear(nm_b);\n"
                       "mpfr_clear(nm_o);"),
        },
        "x": (0.1, 10.0),     # 形状参数 a
        "y": (0.0, 60.0),     # 自变量 x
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


# ── 矩阵形态：oracle 配方（21 篇 §4.1 的 O1-解析 / O1-MPFR）──────────────────
#
# 为什么矩阵参照不能是"另一个 double 实现"：那只是 O3 弱参照（21 篇 §4.1 明写
# O3 **不得作为唯一判据**）。矩阵形态只接受两类参照：
#   ① O1-解析：参照由**可解析的已知谱/已知解**给出，且**输入本身精确可表示**
#      ⇒ 参照是**精确值**，参照噪声为 0（比 O1-MPFR 还强一档）；
#   ② O1-MPFR：用 MPFR 256 位逐元素重算同一输入的高精度结果 ⇒ 参照自身误差
#      ≤ 0.5 ulp（转 double 的一次舍入）。
#
# 每个配方自带"输入生成 + 参照计算"两段：**输入与参照必须同源**，否则参照无效
# （拿 A 的谱去对 B 的结果是"另一个实现"而不是参照）。

MATRIX_MAX_ELEMS = 256        # 矩阵型探针的缓冲区上限（16×16 个 double）
MATRIX_MAX_SCALARS = 64       # 标量数组通道的缓冲区上限
MATRIX_SAMPLES_FIXED = 6      # 固定输入样本数
MATRIX_SAMPLES_RANDOM = 6     # 可复现随机输入样本数

LEVEL_O1_ANALYTIC = "O1-解析"  # 解析已知谱/已知解（参照精确）
LEVEL_O1_MPFR = "O1-MPFR"      # MPFR 256 位逐元素参照

# 矩阵形态的公共 C++ 前奏（MPFR 高精度参照的载体）
MATRIX_MPFR_PRELUDE = r"""
#ifdef NUMCHECK_WITH_MPFR
/* MPFR 矩阵（行主序，256 位）：矩阵型 oracle 的高精度参照载体 */
typedef struct {
    mpfr_t* v;
    int64_t rows;
    int64_t cols;
} NmMpMatrix;

static void nm_mp_alloc(NmMpMatrix* M, int64_t rows, int64_t cols)
{
    M->rows = rows;
    M->cols = cols;
    const size_t n = (size_t)(((rows > 0) && (cols > 0)) ? (rows * cols) : 1);
    M->v = (mpfr_t*)std::malloc(n * sizeof(mpfr_t));
    for (size_t i = 0; i < n; ++i) {
        mpfr_init2(M->v[i], 256);
    }
}

static void nm_mp_free(NmMpMatrix* M)
{
    if (M->v == nullptr) {
        return;
    }
    const size_t n = (size_t)(((M->rows > 0) && (M->cols > 0)) ? (M->rows * M->cols) : 1);
    for (size_t i = 0; i < n; ++i) {
        mpfr_clear(M->v[i]);
    }
    std::free(M->v);
    M->v = nullptr;
}

static void nm_mp_set_d(NmMpMatrix* M, const double* d)
{
    const size_t n = (size_t)(((M->rows > 0) && (M->cols > 0)) ? (M->rows * M->cols) : 1);
    for (size_t i = 0; i < n; ++i) {
        mpfr_set_d(M->v[i], d[i], MPFR_RNDN);
    }
}

/* MPFR Cholesky（LLT）：求 A = L·Lᵀ 的精确因子（256 位） */
static void nm_mp_chol(NmMpMatrix* A, NmMpMatrix* L)
{
    const int64_t n = A->rows;
    mpfr_t d, s, p;
    mpfr_init2(d, 256);
    mpfr_init2(s, 256);
    mpfr_init2(p, 256);
    for (int64_t j = 0; j < n; ++j) {
        mpfr_set(d, A->v[(j * n) + j], MPFR_RNDN);
        for (int64_t k = 0; k < j; ++k) {
            mpfr_mul(p, L->v[(j * n) + k], L->v[(j * n) + k], MPFR_RNDN);
            mpfr_sub(d, d, p, MPFR_RNDN);
        }
        mpfr_sqrt(L->v[(j * n) + j], d, MPFR_RNDN);
        for (int64_t i = j + 1; i < n; ++i) {
            mpfr_set(s, A->v[(i * n) + j], MPFR_RNDN);
            for (int64_t k = 0; k < j; ++k) {
                mpfr_mul(p, L->v[(i * n) + k], L->v[(j * n) + k], MPFR_RNDN);
                mpfr_sub(s, s, p, MPFR_RNDN);
            }
            mpfr_div(L->v[(i * n) + j], s, L->v[(j * n) + j], MPFR_RNDN);
        }
    }
    mpfr_clear(d);
    mpfr_clear(s);
    mpfr_clear(p);
}

/* MPFR LU（无主元）：只用于**严格对角占优**矩阵
   （该类矩阵的部分主元恒选对角 ⇒ 置换为恒等 ⇒ 无主元 LU 即精确 LU） */
static void nm_mp_lu(NmMpMatrix* A, NmMpMatrix* LU)
{
    const int64_t m = A->rows;
    const int64_t n = A->cols;
    const int64_t mn = (m < n) ? m : n;
    mpfr_t p;
    mpfr_init2(p, 256);
    for (int64_t k = 0; k < mn; ++k) {
        for (int64_t i = k + 1; i < m; ++i) {
            mpfr_div(LU->v[(i * n) + k], A->v[(i * n) + k], A->v[(k * n) + k], MPFR_RNDN);
            for (int64_t j = k + 1; j < n; ++j) {
                mpfr_mul(p, LU->v[(i * n) + k], A->v[(k * n) + j], MPFR_RNDN);
                mpfr_sub(A->v[(i * n) + j], A->v[(i * n) + j], p, MPFR_RNDN);
            }
        }
    }
    mpfr_clear(p);
}
#endif /* NUMCHECK_WITH_MPFR */
"""


def _mp_chol_ref() -> str:
    """MPFR Cholesky 参照（C++）。"""
    return r"""
    {
        const int64_t nn = nm_rows;
        NmMpMatrix nm_ma;
        NmMpMatrix nm_ml;
        nm_mp_alloc(&nm_ma, nn, nn);
        nm_mp_alloc(&nm_ml, nn, nn);
        nm_mp_set_d(&nm_ma, nm_a);
        nm_mp_chol(&nm_ma, &nm_ml);
        for (int64_t i = 0; i < (nn * nn); ++i) {
            nm_ref_mat[i] = mpfr_get_d(nm_ml.v[i], MPFR_RNDN);
        }
        /* LLT 路径把严格上三角写成 0 ⇒ 参照的对应位置同样置 0（该区域契约未定义） */
        for (int64_t r = 0; r < nn; ++r) {
            for (int64_t c = r + 1; c < nn; ++c) {
                nm_ref_mat[(r * nn) + c] = 0.0;
            }
        }
        nm_mp_free(&nm_ma);
        nm_mp_free(&nm_ml);
    }
"""


def _mp_lu_ref() -> str:
    """MPFR LU 参照（C++）：按库的打包布局组装（L 在严格下三角，U 在对角与上三角）。"""
    return r"""
    {
        const int64_t nn = nm_rows;
        NmMpMatrix nm_ma;
        NmMpMatrix nm_mlu;
        nm_mp_alloc(&nm_ma, nn, nn);
        nm_mp_alloc(&nm_mlu, nn, nn);
        nm_mp_set_d(&nm_ma, nm_a);
        nm_mp_lu(&nm_ma, &nm_mlu);
        for (int64_t r = 0; r < nn; ++r) {
            for (int64_t c = 0; c < nn; ++c) {
                const int64_t idx = (r * nn) + c;
                nm_ref_mat[idx] = (c < r) ? mpfr_get_d(nm_mlu.v[idx], MPFR_RNDN)
                                          : mpfr_get_d(nm_ma.v[idx], MPFR_RNDN);
            }
        }
        nm_mp_free(&nm_ma);
        nm_mp_free(&nm_mlu);
    }
"""


MATRIX_ORACLE_RECIPES: Dict[str, Dict] = {
    "svd_known_spectrum": {
        "desc": "O1-解析：对称矩阵 A = Q·Λ·Qᵀ，Q = I−(2/n)·J（n 为 2 的幂 ⇒ Q 精确正交、"
                "A 的元素精确可表示）⇒ A 的奇异值**精确等于** Λ（参照噪声为 0）",
        "level": LEVEL_O1_ANALYTIC,
        "kind": "analytic",
        "out": "sv",
        "query": "XmLinalg_SvdQuery(&nm_va, &nm_opts, &nm_qy)",
        "setup": "nm_res.u = nm_vfac;\nnm_res.v = nm_vsec;\n"
                 "nm_res.singularValues = nm_scalbuf.data();",
        "gen": r"""
    {
        static const int64_t nm_sz[3] = {2, 4, 8};
        const int64_t nn = nm_sz[nm_i % 3];
        const double c = 2.0 / (double)nn;
        /* Λ：严格降序且全正（Λ 的元素是 1/4 的倍数 ⇒ 与 Q 的元素相乘后仍是精确二进制） */
        for (int64_t t = 0; t < nn; ++t) {
            nm_spec[t] = (double)(nn - t) + 0.25;
        }
        /* A = Q·Λ·Qᵀ，Q = I − (2/nn)·J：Q·Qᵀ = I 精确成立（2/nn 是 2 的幂） */
        for (int64_t r = 0; r < nn; ++r) {
            for (int64_t k = 0; k < nn; ++k) {
                double acc = 0.0;
                for (int64_t j = 0; j < nn; ++j) {
                    const double qr = ((r == j) ? 1.0 : 0.0) - c;
                    const double qk = ((k == j) ? 1.0 : 0.0) - c;
                    acc += qr * nm_spec[j] * qk;
                }
                nm_a[(r * nn) + k] = acc;
            }
        }
        nm_rows = nn;
        nm_cols = nn;
    }
""",
        "ref": r"""
    {
        /* 参照：A 的精确奇异值 = Λ（Q 精确正交 ⇒ A 的谱精确等于 Λ，无舍入） */
        for (int64_t t = 0; t < nm_scal_count; ++t) {
            nm_ref_sv[t] = nm_spec[t];
        }
    }
""",
        "sv_access": "nm_res.singularValues",
    },
    "chol_mpfr": {
        "desc": "O1-MPFR：MPFR 256 位逐元素重算同一输入的精确 Cholesky 因子"
                "（参照自身误差 ≤ 0.5 ulp）",
        "level": LEVEL_O1_MPFR,
        "kind": "mpfr",
        "out": "mat",
        "query": "XmLinalg_CholQuery(&nm_va, &nm_opts, &nm_qy)",
        "setup": "nm_res.l = nm_vfac;",
        "gen": r"""
    {
        const int64_t nn = 2 + (nm_i % 5);
        /* 上三角填确定性小整数，再镜像 ⇒ 严格对称（对称性检查的容差必过） */
        for (int64_t r = 0; r < nn; ++r) {
            for (int64_t k = r; k < nn; ++k) {
                nm_a[(r * nn) + k] = (double)(((r * 7 + k * 3 + nm_i) % 5) + 1);
            }
        }
        for (int64_t r = 0; r < nn; ++r) {
            for (int64_t k = 0; k < r; ++k) {
                nm_a[(r * nn) + k] = nm_a[(k * nn) + r];
            }
        }
        /* 随机段：非对角元整体缩放（矩阵仍是同一个确定性族，条件数受控） */
        if (nm_i >= nm_ns) {
            const double s = 0.5 + nm_lcg(&nm_seed);
            for (int64_t r = 0; r < nn; ++r) {
                for (int64_t k = 0; k < nn; ++k) {
                    if (k != r) {
                        nm_a[(r * nn) + k] *= s;
                    }
                }
            }
        }
        /* 严格对角占优 ⇒ 对称正定且良态（条件数受控 ⇒ 固定 ULP 档位适用） */
        for (int64_t r = 0; r < nn; ++r) {
            double acc = 0.0;
            for (int64_t k = 0; k < nn; ++k) {
                if (k != r) {
                    acc += std::fabs(nm_a[(r * nn) + k]);
                }
            }
            nm_a[(r * nn) + r] = acc + 1.0 + (double)r;
        }
        nm_rows = nn;
        nm_cols = nn;
    }
""",
        "ref": _mp_chol_ref(),
        "dims": "nm_res.l",
        "cmp": "nm_res.l.data[(r) * nm_res.l.rowStride + (c) * nm_res.l.colStride]",
    },
    "lu_mpfr": {
        "desc": "O1-MPFR：MPFR 256 位逐元素重算同一输入的精确 LU"
                "（输入取严格对角占优 ⇒ 部分主元恒选对角 ⇒ 无主元 LU 即精确 LU）",
        "level": LEVEL_O1_MPFR,
        "kind": "mpfr",
        "out": "mat",
        "query": "XmLinalg_LuQuery(&nm_va, &nm_opts, &nm_qy)",
        "setup": "nm_res.lu = nm_vfac;\nnm_res.pivot = nm_pivbuf.data();",
        "gen": r"""
    {
        const int64_t nn = 2 + (nm_i % 5);
        for (int64_t r = 0; r < nn; ++r) {
            for (int64_t k = 0; k < nn; ++k) {
                nm_a[(r * nn) + k] = (double)((r * 5 + k * 3 + nm_i) % 7) - 3.0;
            }
        }
        if (nm_i >= nm_ns) {
            const double s = 0.5 + nm_lcg(&nm_seed);
            for (int64_t r = 0; r < nn; ++r) {
                for (int64_t k = 0; k < nn; ++k) {
                    if (k != r) {
                        nm_a[(r * nn) + k] *= s;
                    }
                }
            }
        }
        /* 严格对角占优：|a_rr| > Σ_{k≠r}|a_rk| ⇒ 部分主元在每一步都选对角行
           ⇒ 置换恒为恒等（严格对角占优矩阵的 Schur 补仍严格对角占优） */
        for (int64_t r = 0; r < nn; ++r) {
            double acc = 0.0;
            for (int64_t k = 0; k < nn; ++k) {
                if (k != r) {
                    acc += std::fabs(nm_a[(r * nn) + k]);
                }
            }
            nm_a[(r * nn) + r] = acc + 2.0;
        }
        nm_rows = nn;
        nm_cols = nn;
    }
""",
        "ref": _mp_lu_ref(),
        "dims": "nm_res.lu",
        "cmp": "nm_res.lu.data[(r) * nm_res.lu.rowStride + (c) * nm_res.lu.colStride]",
    },
    "tri_known_solution": {
        "desc": "O1-解析：下三角 A 的对角元取 2 的幂、右端项 b = A·x₀ 的每一项都是"
                "整数 ⇒ b 与 A·x₀ **精确相等**、回代结果**精确等于** x₀（参照噪声为 0）",
        "level": LEVEL_O1_ANALYTIC,
        "kind": "analytic",
        "out": "mat",
        "query": "",
        "setup": "",
        "gen": r"""
    {
        const int64_t nn = 2 + (nm_i % 5);
        /* A：下三角，非对角元与对角元都取 2 的幂 ⇒ 乘积与求和全为精确整数 */
        for (int64_t r = 0; r < nn; ++r) {
            for (int64_t k = 0; k < nn; ++k) {
                nm_a[(r * nn) + k] = (k <= r) ? (double)(1 << ((r + k) % 3)) : 0.0;
            }
        }
        /* x₀ 与 b = A·x₀（x₀ 取 1/2 的倍数 ⇒ 乘积、求和、整除全为精确二进制）
           b_r = Σ_{k≤r} a_rk·x_k ⇒ 必须用**各列自己的** x_k（nm_spec[k]），
           不能用当前行的 x_r（那会算成 b_r = x_r·Σ a_rk，参照与真解不符） */
        for (int64_t r = 0; r < nn; ++r) {
            double x0 = 1.0 + 0.5 * (double)((r + nm_i) % 5);
            if (nm_i >= nm_ns) {
                x0 = 1.0 + 0.5 * (double)((int)(nm_lcg(&nm_seed) * 5.0));
            }
            nm_spec[r] = x0;
            double acc = 0.0;
            for (int64_t k = 0; k <= r; ++k) {
                acc += nm_a[(r * nn) + k] * nm_spec[k];
            }
            nm_b[r] = acc;
        }
        nm_rows = nn;
        nm_cols = nn;
        nm_rows2 = nn;
        nm_cols2 = 1;
    }
""",
        "ref": r"""
    {
        /* 参照：精确解 x₀（构造保证回代逐项整除且精确） */
        for (int64_t r = 0; r < (nm_rows2 * nm_cols2); ++r) {
            nm_ref_mat[r] = nm_spec[r];
        }
    }
""",
        "dims": "nm_vx",
        "cmp": "nm_vx.data[(r) * nm_vx.rowStride + (c) * nm_vx.colStride]",
    },
}


# ── 探针生成（现场生成在系统临时目录，绝不写仓库内）──────────────────────────

RE_IDENT = re.compile(r"\b(x|y|v|eb|h)\b")

PROBE_PRELUDE = r"""
/* 由 tools/gates/numcheck.py 生成：一次性探针（系统临时目录内，勿手改、勿入库） */
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>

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

/* f32 档的样本：**直接吐 32 位位模式**（不是先转 double 再转回来）。
   为什么：f32 的 ULP 距离要用**单调序键**算 ⇒ 位模式是最直接的输入；
   若经 double 中转，读者无法一眼看出"比较的是 f32 还是 f64 的位"。 */
static void nm_emit_f32(const char* fam, const char* fname, int idx, float computed, float oracle)
{
    uint32_t cb = 0;
    uint32_t ob = 0;
    std::memcpy(&cb, &computed, sizeof(cb));
    std::memcpy(&ob, &oracle, sizeof(ob));
    std::printf("F\t%s\t%s\t%d\t%08x\t%08x\n", fam, fname, idx, cb, ob);
}

static void nm_emit_err(const char* fam, const char* fname, int idx, int status)
{
    std::printf("E\t%s\t%s\t%d\t%d\n", fam, fname, idx, status);
}

/* 矩阵型样本：elem 是被比较的元素序号（矩阵按行主序展平，或标量数组的下标） */
static void nm_emit_mat(const char* fam, const char* fname, int idx, int elem,
                         double computed, double oracle)
{
    std::printf("M\t%s\t%s\t%d\t%d\t%a\t%a\n", fam, fname, idx, elem, computed, oracle);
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


def _fmt_f32(v: float) -> str:
    """C++ **float** 字面量（十进制 + f 后缀）。

    为什么用十进制而不是十六进制字面量：float 字面量的值由编译器按「最近可
    表示 float」舍入（IEEE-754 就近舍入，与硬件一致）⇒ 探针喂给被测的与喂给
    oracle 的**是同一个 float 变量 x** ⇒ 两边逐位同源（oracle 侧 mpfr_set_flt(x)
    取的就是它）⇒ 无双重舍入歧义。
    """
    return repr(float(v)) + "f"


class ProbeEntry(NamedTuple):
    """探针里的一个被测入口。"""

    family: str
    func: str
    call: str
    oracle_block: str
    x_range: Optional[Tuple[float, float]]
    y_range: Optional[Tuple[float, float]]
    levels: Tuple[float, ...]
    # 声明该入口的公共头（仓内相对路径，如 include/XMath/Special/Elementary.h）。
    # 为什么必须有它：探针的默认前奏只 include 了 Core 的两个头 ⇒ 跨层入口
    # （XmSpecial_* / XmGeometry_* …）在探针里**未声明** ⇒ 探针编译失败
    # （实测："XmSpecial_Exp was not declared in this scope"）⇒ 该族的动态对账
    # **根本没跑** ⇒ 覆盖率上显示"已实现"却零样本 ⇒ 假绿。
    header: str = ""
    # 标量档位（f32 / f64）：决定探针生成的入参/出参**类型**与 ULP 度量口径。
    # f32 档必须**真的用 float 变量**（不是把 f32 入口喂成 double 再比）⇒
    # 参照侧的 oracle 块也必须产出 float（mpfr_get_flt 一次舍入到 f32）。
    kind: str = KIND_F64


def _probe_function(idx: int, entry: ProbeEntry) -> str:
    """生成一个被测入口的探针函数。

    **f32 档的探针形态**（2026-11-15，W-R12-NC32）：入参 / 出参**都是 float**
    ⇒ 探针**真的在调 float 入口**（不是把 f32 入口喂成 double 再比）⇒ oracle
    块产出 `float oracle_val`（MPFR 256 位**一次**舍入到 f32）⇒ 样本走 "F" 行
    （吐 32 位位模式）⇒ Python 侧按 **f32 单调序键**算 ULP 距离。
    """
    ns = PROBE_SAMPLES_FIXED
    nr = PROBE_SAMPLES_RANDOM
    xs = _fixed_values(entry.x_range, ns)
    ys = _fixed_values(entry.y_range, ns)
    is_f32 = entry.kind == KIND_F32
    ctype = "float" if is_f32 else "double"
    zlit = "0.0f" if is_f32 else "0.0"
    fmt = _fmt_f32 if is_f32 else _fmt
    lines: List[str] = []
    lines.append("static void nm_probe_%d(const char* fam, const char* fname)" % idx)
    lines.append("{")
    lines.append("    const int nm_ns = %d;" % ns)
    lines.append("    const int nm_nr = %d;" % nr)
    lines.append("    const %s nm_xs[%d] = {%s};"
                 % (ctype, ns, ", ".join(fmt(v) for v in xs)))
    if ys:
        lines.append("    const %s nm_ys[%d] = {%s};"
                     % (ctype, ns, ", ".join(fmt(v) for v in ys)))
    lines.append("    unsigned long long nm_seed = 0x%016XULL;" % PROBE_SEED)
    lines.append("    for (int nm_i = 0; nm_i < nm_ns + nm_nr; ++nm_i) {")
    lines.append("        %s x = %s;" % (ctype, zlit))
    lines.append("        if (nm_i < nm_ns) {")
    lines.append("            x = nm_xs[nm_i];")
    lines.append("        } else {")
    xlo, xhi = entry.x_range if entry.x_range else (0.0, 1.0)
    if is_f32:
        lines.append("            x = (float)(%s + (%s - %s) * nm_lcg(&nm_seed));"
                     % (_fmt(xlo), _fmt(xhi), _fmt(xlo)))
    else:
        lines.append("            x = %s + (%s - %s) * nm_lcg(&nm_seed);"
                     % (_fmt(xlo), _fmt(xhi), _fmt(xlo)))
    lines.append("        }")
    if ys:
        lines.append("        %s y = %s;" % (ctype, zlit))
        lines.append("        if (nm_i < nm_ns) {")
        lines.append("            y = nm_ys[nm_i];")
        lines.append("        } else {")
        ylo, yhi = entry.y_range if entry.y_range else (0.0, 1.0)
        if is_f32:
            lines.append("            y = (float)(%s + (%s - %s) * nm_lcg(&nm_seed));"
                         % (_fmt(ylo), _fmt(yhi), _fmt(ylo)))
        else:
            lines.append("            y = %s + (%s - %s) * nm_lcg(&nm_seed);"
                         % (_fmt(ylo), _fmt(yhi), _fmt(ylo)))
        lines.append("        }")
    lines.append("        %s v = %s;" % (ctype, zlit))
    lines.append("        XmErrBound eb;")
    lines.append("        eb.abs = 0.0;")
    lines.append("        eb.rel = 0.0;")
    lines.append("        XmStatus nm_st = %s;" % entry.call)
    lines.append("        if (nm_st != XM_OK) {")
    lines.append("            nm_emit_err(fam, fname, nm_i, (int)nm_st);")
    lines.append("            continue;")
    lines.append("        }")
    lines.append("        " + entry.oracle_block.replace("\n", "\n        "))
    if is_f32:
        lines.append("        nm_emit_f32(fam, fname, nm_i, v, oracle_val);")
    else:
        lines.append("        nm_emit(fam, fname, nm_i, v, (double)oracle_val);")
    lines.append("    }")
    if entry.levels:
        lines.append("    {")
        lines.append("        const double nm_hs[%d] = {%s};"
                     % (len(entry.levels), ", ".join(_fmt(h) for h in entry.levels)))
        lines.append("        for (int nm_k = 0; nm_k < %d; ++nm_k) {" % len(entry.levels))
        lines.append("            double h = nm_hs[nm_k];")
        lines.append("            %s x = nm_xs[0];" % ctype)
        if ys:
            lines.append("            %s y = nm_ys[0];" % ctype)
        lines.append("            %s v = %s;" % (ctype, zlit))
        lines.append("            XmErrBound eb;")
        lines.append("            eb.abs = 0.0;")
        lines.append("            eb.rel = 0.0;")
        lines.append("            XmStatus nm_st = %s;" % entry.call)
        lines.append("            if (nm_st != XM_OK) { continue; }")
        lines.append("            " + entry.oracle_block.replace("\n", "\n            "))
        lines.append("            nm_emit_conv(fam, fname, nm_k, h,"
                     " std::fabs((double)oracle_val - (double)v));")
        lines.append("        }")
        lines.append("    }")
    lines.append("}")
    return "\n".join(lines)


# ── 矩阵形态：模板解析与探针生成 ─────────────────────────────────────────────

RE_MATRIX_TPL = re.compile(r"^@mat:([^:]*):([^:]*):([^:]*)$")


class MatrixTemplate(NamedTuple):
    """矩阵形态的调用模板。

    语法：`@mat:<结果类型>:<主调用表达式>:<oracle 配方 id>`
      · **结果类型**：结果结构的 C 类型名（`-` = 本入口无结果结构，例如三角求解）；
      · **主调用表达式**：被测入口的调用。探针提供的绑定名固定为
        `nm_va`（输入矩阵视图）/ `nm_vb`（右端矩阵视图）/ `nm_vx`（解矩阵视图）/
        `nm_opts`（选项）/ `nm_work`（工作区）/ `nm_res`（结果结构）/ `nm_eb`（误差界）；
      · **oracle 配方 id**：MATRIX_ORACLE_RECIPES 的键（参照的生成与计算）。
    """

    res_type: str
    call_expr: str
    oracle_id: str
    func: str


def parse_matrix_template(tpl: str) -> Optional[MatrixTemplate]:
    """解析矩阵形态的调用模板。

    返回 None 表示"不是矩阵形态"；形态非法抛 ValueError（由调用方转成判红条目，
    绝不静默跳过——静默跳过等于让新增入口逃过审计）。
    """
    stripped = tpl.strip()
    if not stripped.startswith("@mat:"):
        return None
    m = RE_MATRIX_TPL.match(stripped)
    if not m:
        raise ValueError("矩阵形态的调用模板解析失败"
                         "（应为 @mat:<结果类型>:<主调用>:<oracle>）：%s" % tpl)
    res_type = m.group(1).strip()
    call_expr = m.group(2).strip()
    oracle_id = m.group(3).strip()
    if not call_expr:
        raise ValueError("矩阵形态的调用模板缺少主调用表达式：%s" % tpl)
    head = RE_CALL_HEAD.match(call_expr)
    if not head:
        raise ValueError("矩阵形态的调用模板解析不出函数名：%s" % tpl)
    if not oracle_id:
        raise ValueError("矩阵形态的调用模板缺少 oracle 配方 id：%s" % tpl)
    return MatrixTemplate(res_type, call_expr, oracle_id, head.group(1))


class MatrixProbeEntry(NamedTuple):
    """矩阵形态的探针入口。"""

    family: str
    func: str
    tpl: MatrixTemplate
    recipe: Dict


def _matrix_probe_function(idx: int, entry: MatrixProbeEntry) -> str:
    """生成一个矩阵型被测入口的探针函数（两段式 + 逐元素参照）。"""
    rec = entry.recipe
    ns = MATRIX_SAMPLES_FIXED
    nr = MATRIX_SAMPLES_RANDOM
    out: List[str] = []
    add = out.append
    add("static void nm_mprobe_%d(const char* fam, const char* fname)" % idx)
    add("{")
    add("    const int nm_ns = %d;" % ns)
    add("    const int nm_nr = %d;" % nr)
    add("    unsigned long long nm_seed = 0x%016XULL;" % PROBE_SEED)
    add("    XmLinalgOpts nm_opts;")
    add("    XmLinalg_OptsInit(&nm_opts);")
    add("    XmErrBound nm_eb;")
    add("    nm_eb.abs = 0.0;")
    add("    nm_eb.rel = 0.0;")
    add("    double nm_a[%d];" % MATRIX_MAX_ELEMS)
    add("    double nm_b[%d];" % MATRIX_MAX_ELEMS)
    add("    double nm_x[%d];" % MATRIX_MAX_ELEMS)
    add("    double nm_spec[%d];" % MATRIX_MAX_SCALARS)
    add("    double nm_ref_sv[%d];" % MATRIX_MAX_SCALARS)
    add("    double nm_ref_mat[%d];" % MATRIX_MAX_ELEMS)
    add("    for (int nm_i = 0; nm_i < nm_ns + nm_nr; ++nm_i) {")
    add("        int64_t nm_rows = 0;")
    add("        int64_t nm_cols = 0;")
    add("        int64_t nm_rows2 = 0;")
    add("        int64_t nm_cols2 = 0;")
    add("        for (int64_t nm_z = 0; nm_z < %d; ++nm_z) {"
        " nm_a[nm_z] = 0.0; nm_b[nm_z] = 0.0; nm_x[nm_z] = 0.0; }" % MATRIX_MAX_ELEMS)
    # 输入生成（配方自带 ⇒ 输入与参照同源）
    add("        " + rec["gen"].strip().replace("\n", "\n        "))
    add("        if (nm_rows2 <= 0) { nm_rows2 = 1; nm_cols2 = 1; }")
    add("        XmMatrixView nm_va;")
    add("        XmMatrixView nm_vb;")
    add("        XmMatrixView nm_vx;")
    add("        XmLinalg_MakeRowMajorView(nm_a, nm_rows, nm_cols, &nm_va);")
    add("        XmLinalg_MakeRowMajorView(nm_b, nm_rows2, nm_cols2, &nm_vb);")
    add("        XmLinalg_MakeRowMajorView(nm_x, nm_rows2, nm_cols2, &nm_vx);")
    # 两段式第一步：容量查询（失败 ⇒ 只报状态，不写出参）
    add("        XmLinalgQuery nm_qy;")
    add("        XmLinalg_QueryInit(&nm_qy);")
    if rec.get("query"):
        add("        XmStatus nm_stq = %s;" % rec["query"])
        add("        if (nm_stq != XM_OK) {")
        add("            nm_emit_err(fam, fname, nm_i, (int)nm_stq);")
        add("            continue;")
        add("        }")
    add("        const int64_t nm_ws = (nm_qy.workspaceWords > 0) ? nm_qy.workspaceWords : 1;")
    add("        std::vector<double> nm_workbuf((size_t)nm_ws, 0.0);")
    add("        void* nm_work = nm_workbuf.data();")
    add("        const int64_t nm_facR = (nm_qy.factorRows > 0) ? nm_qy.factorRows : 1;")
    add("        const int64_t nm_facC = (nm_qy.factorCols > 0) ? nm_qy.factorCols : 1;")
    add("        const int64_t nm_secR = (nm_qy.secondRows > 0) ? nm_qy.secondRows : 1;")
    add("        const int64_t nm_secC = (nm_qy.secondCols > 0) ? nm_qy.secondCols : 1;")
    add("        const int64_t nm_perm = (nm_qy.permLength > 0) ? nm_qy.permLength : 1;")
    add("        const int64_t nm_scal_count = nm_qy.scalarCount;")
    add("        std::vector<double> nm_facbuf((size_t)(nm_facR * nm_facC), 0.0);")
    add("        std::vector<double> nm_secbuf((size_t)(nm_secR * nm_secC), 0.0);")
    add("        std::vector<int64_t> nm_pivbuf((size_t)nm_perm, 0);")
    add("        std::vector<double> nm_scalbuf("
        "(size_t)((nm_scal_count > 0) ? nm_scal_count : 1), 0.0);")
    add("        XmMatrixView nm_vfac;")
    add("        XmMatrixView nm_vsec;")
    add("        XmLinalg_MakeRowMajorView(nm_facbuf.data(), nm_facR, nm_facC, &nm_vfac);")
    add("        XmLinalg_MakeRowMajorView(nm_secbuf.data(), nm_secR, nm_secC, &nm_vsec);")
    if entry.tpl.res_type and entry.tpl.res_type != "-":
        add("        %s nm_res = {};" % entry.tpl.res_type)
    if rec.get("setup"):
        add("        " + rec["setup"].strip().replace("\n", "\n        "))
    # 两段式第二步：填充
    add("        XmStatus nm_st = %s;" % entry.tpl.call_expr)
    add("        if (nm_st != XM_OK) {")
    add("            nm_emit_err(fam, fname, nm_i, (int)nm_st);")
    add("            continue;")
    add("        }")
    # 参照计算（与输入同源）
    add("        " + rec["ref"].strip().replace("\n", "\n        "))
    if rec["out"] == "sv":
        add("        for (int64_t t = 0; t < nm_scal_count; ++t) {")
        add("            nm_emit_mat(fam, fname, nm_i, (int)t,")
        add("                        %s[t], nm_ref_sv[t]);" % rec["sv_access"])
        add("        }")
    else:
        add("        const int64_t nm_mr = %s.rows;" % rec["dims"])
        add("        const int64_t nm_mc = %s.cols;" % rec["dims"])
        add("        for (int64_t r = 0; r < nm_mr; ++r) {")
        add("            for (int64_t c = 0; c < nm_mc; ++c) {")
        add("                nm_emit_mat(fam, fname, nm_i, (int)((r * nm_mc) + c),")
        add("                            %s, nm_ref_mat[(r * nm_mc) + c]);" % rec["cmp"])
        add("            }")
        add("        }")
    add("    }")
    add("}")
    return "\n".join(out)


def _decl_of(func: str, all_funcs: Sequence["FuncDecl"]) -> Optional["FuncDecl"]:
    """被测入口的**公共声明**（找不到返回 None）。

    用途：**按入口**判定它的标量档位（f32 / f64）⇒ 探针形态逐入口选，
    而不是逐族选（同一族里 f64 与 f32 入口可以并存）。
    """
    for fn in all_funcs:
        if fn.name == func:
            return fn
    return None


def f32_form_violation(fam_name: str, tpl: str, func: str,
                       all_funcs: Sequence["FuncDecl"]) -> Optional[str]:
    """f64 形态模板指向 **f32 档**入口 ⇒ 返回判红理由；不是则返回 None。

    为什么必须有一道这样的闸（2026-11-15，W-R12-NC32）：f32 入口的值出参是
    `float*` ⇒ 用 f64 形态模板时探针**编译失败**（整族无样本 ⇒ 假绿）；
    就算侥幸编过，也是「把 f32 入口喂成 double 再比」⇒ **测的是 double 语义**
    ⇒ f32 档的误差永远测不到。⇒ 这里按**入口的公共声明**核对档位，不符即判红。
    """
    decl = _decl_of(func, all_funcs)
    if decl is None or decl_scalar_kind(decl) != KIND_F32:
        return None
    return ("族 `%s` 的调用模板 `%s` 指向 **f32 档**入口 %s（值出参是 `float*`），"
            "却用了 f64 形态模板：f32 入口必须用 `@f32:<oracle 配方>:<调用>` 形态 "
            "⇒ 否则探针会把 f32 入口喂成 double（测的是 double 语义，不是 f32 口径）"
            % (fam_name, tpl, func))


def _header_of(func: str, all_funcs: Sequence["FuncDecl"]) -> str:
    """被测入口的**声明所在公共头**（仓内相对路径）。找不到返回空串。

    为什么要它：探针要在生成时 include 该头，否则跨层入口（XmSpecial_* 等）
    在探针源码里未声明 ⇒ 编译失败 ⇒ 该族的动态对账根本没跑（假绿）。
    """
    for fn in all_funcs:
        if fn.name == func:
            return fn.header
    return ""


def build_probe_source(entries: Sequence[ProbeEntry], use_mpfr: bool,
                       extra_code: str = "",
                       matrix_entries: Sequence[MatrixProbeEntry] = ()) -> str:
    """生成完整探针源码。"""
    parts: List[str] = []
    # ⚠ 宏必须**先于**前奏定义：前奏里的 `#ifdef NUMCHECK_WITH_MPFR` 守卫
    #   （mpfr.h 的引入与 MPFR 参照载体）依赖它；顺序反了 ⇒ MPFR 参照段被整段
    #   跳过 ⇒ 探针引用未声明的 mpfr_* ⇒ 编译失败（本脚本 rev1 的潜在缺陷，
    #   此前没有任何族用 O1 配方，故从未暴露）。
    if use_mpfr:
        parts.append("#define NUMCHECK_WITH_MPFR 1")
    parts.append(PROBE_PRELUDE)
    # 被测入口所在公共头的 include（否则跨层入口在探针里未声明 ⇒ 编译失败 ⇒
    # 该族的动态对账根本没跑 ⇒ 覆盖率上显示"已实现"却零样本 ⇒ 假绿）。
    hdrs: List[str] = []
    for entry in entries:
        rel = (entry.header or "").replace("\\", "/")
        if not rel:
            continue
        if rel.startswith("include/"):
            rel = rel[len("include/"):]
        inc = '#include "%s"' % rel
        if inc not in hdrs:
            hdrs.append(inc)
    for inc in hdrs:
        parts.append(inc)
    if matrix_entries:
        parts.append("#define NUMCHECK_MATRIX 1")
        parts.append('#include "XMath/Linalg/Linalg.h"')
        parts.append("#include <cstdlib>")
        parts.append("#include <vector>")
        parts.append(MATRIX_MPFR_PRELUDE)
    if extra_code:
        parts.append(extra_code)
    for i, entry in enumerate(entries):
        parts.append(_probe_function(i, entry))
    for i, entry in enumerate(matrix_entries):
        parts.append(_matrix_probe_function(i, entry))
    main: List[str] = []
    main.append("int main(void)")
    main.append("{")
    main.append('    std::printf("H\\tLDBL_MANT_DIG\\t%d\\n", (int)LDBL_MANT_DIG);')
    for i, entry in enumerate(entries):
        main.append('    nm_probe_%d("%s", "%s");' % (i, entry.family, entry.func))
    for i, entry in enumerate(matrix_entries):
        main.append('    nm_mprobe_%d("%s", "%s");' % (i, entry.family, entry.func))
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


def scan_build_configs(root: str, cache: Optional[xmfs.XmSourceCache] = None
                       ) -> List[Dict[str, str]]:
    """扫 build/*/CMakeCache.txt，取构建构型（构型名 + 关键选项）。"""
    if cache is None:
        cache = new_cache()
    out: List[Dict[str, str]] = []
    build = os.path.join(root, "build")
    if not os.path.isdir(build):
        return out
    for name in sorted(os.listdir(build)):
        cache_file = os.path.join(build, name, "CMakeCache.txt")
        if not os.path.isfile(cache_file):
            continue
        cfg: Dict[str, str] = {"preset": name}
        text = cache.get("build/%s/CMakeCache.txt" % name, cache_file)
        if text is None:
            continue                        # 文件已消失：不进构型集合
        for line in text.split("\n"):
            if ":" not in line or "=" not in line:
                continue
            key, val = line.strip().split("=", 1)
            key = key.split(":")[0]      # CMakeCache 的键带类型后缀（如 CMAKE_BUILD_TYPE:STRING）
            if key in ("CMAKE_BUILD_TYPE", "XM_FP_FAST", "XM_WITH_MPFR",
                       "XM_WITH_FLINT", "XM_WITH_GMP", "XM_WITH_LAPACK"):
                cfg[key] = val
        out.append(cfg)
    return out


def find_static_libs(root: str) -> Tuple[List[str], str]:
    """找**要链接的**已构建静态库。返回 (库列表, 选中的构型名)。

    ⚠ **为什么必须只选一个构型**（2026-10-21 修）：原实现遍历 `build/` 下**全部**
    `libxmath*.a` ⇒ 把**消毒器构型**（build/asan、build/ubsan …）的插桩对象
    也链进来，而探针自己**没有**用 `-fsanitize=...` 编译 ⇒ 链接期报
    `undefined reference to __asan_init` ⇒ **探针链接失败** ⇒ 该族的动态对账
    **根本没跑**（此前被"探针编译失败（未声明 XmSpecial_Exp）"掩盖着）。
    ⇒ 现在：**① 跳过带消毒器的构型**（CMakeCache 里有 `XM_SANITIZE`）；
    **② 优先 dev 构型**；**③ 只取一个构型的库**（混链不同构型还会引入 ODR 风险）。
    ⇒ 消毒器构型的职责是"跑消毒器下的测试"，不是"给数值 oracle 提供被测库"。
    """
    build = os.path.join(root, "build")
    if not os.path.isdir(build):
        return [], ""
    candidates: List[Tuple[str, List[str]]] = []
    for name in sorted(os.listdir(build)):
        cfg_dir = os.path.join(build, name)
        if not os.path.isdir(cfg_dir):
            continue
        cache = os.path.join(cfg_dir, "CMakeCache.txt")
        if not os.path.isfile(cache):
            continue
        try:
            with open(cache, "r", encoding="utf-8", errors="replace") as f:
                ctext = f.read()
        except OSError:
            continue
        if re.search(r"^XM_SANITIZE:[A-Z]+=\S", ctext, re.M):
            continue                              # 消毒器构型：跳过（见上）
        libs: List[str] = []
        for dirpath, dirs, files in os.walk(cfg_dir):
            dirs.sort()
            for lib in sorted(files):
                if lib.startswith("libxmath") and lib.endswith(".a"):
                    libs.append(os.path.join(dirpath, lib))
        if libs:
            candidates.append((name, libs))
    if not candidates:
        return [], ""
    for name, libs in candidates:
        if name == "dev":
            return libs, name
    return candidates[0][1], candidates[0][0]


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
        # ⚠ **静态库的链接顺序**：归档里的成员只在"当时有未定义符号需要它"时才被
        #   拉进来 ⇒ 依赖者必须排在依赖者**之前**（如 linalg 要 core 的 XmMem_Alloc，
        #   core 就必须排在 linalg **后面**）。按名字排序恰好把 core 排在前面 ⇒
        #   ld 处理 core.a 时探针还不需要它 ⇒ 整个归档被跳过 ⇒ 后来 linalg 要
        #   XmMem_Alloc 就是 `undefined reference`（实测：探针链接失败 ⇒ 该族的
        #   动态对账**根本没跑** ⇒ 覆盖率上却显示"已实现" ⇒ 假绿）。
        # ⇒ 用 `--start-group/--end-group` 让链接器在组内反复解析 ⇒ **顺序无关**。
        cmd += ["-Wl,--start-group"]
        cmd += list(libs)
        cmd += ["-Wl,--end-group"]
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
    elem: int = -1        # 矩阵型样本的元素序号（标量形态为 -1）
    kind: str = KIND_F64  # 标量档位：f32 档样本走 **f32 口径**的 ULP 判据
    bits_computed: int = 0   # f32 档：被测值的 32 位模式（f32 单调序键的输入）
    bits_oracle: int = 0     # f32 档：参照值的 32 位模式


class ConvSample(NamedTuple):
    family: str
    func: str
    level: int
    h: float
    err: float


def _f32_bits_to_float(bits: int) -> float:
    """32 位模式 → Python float（**精确**：float → double 是无损的）。

    为什么需要它：双阈值判据要的是**相对残差**（f32 值之间的相对差）⇒ 需要
    数值；而 ULP 判据要的是**位级距离** ⇒ 需要位模式 ⇒ 两者都留着。
    """
    return struct.unpack("<f", struct.pack("<I", bits & 0xFFFFFFFF))[0]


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
            elif tag == "M" and len(parts) >= 7:
                samples.append(Sample(parts[1], parts[2], int(parts[3]),
                                      float.fromhex(parts[5]), float.fromhex(parts[6]),
                                      int(parts[4])))
            elif tag == "F" and len(parts) >= 6:
                cb = int(parts[4], 16)
                ob = int(parts[5], 16)
                samples.append(Sample(parts[1], parts[2], int(parts[3]),
                                      _f32_bits_to_float(cb), _f32_bits_to_float(ob),
                                      -1, KIND_F32, cb, ob))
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
    # **逐入口**读数：(函数名, 样本数, 最大相对误差, 最大 ULP 偏差, 判定)
    detail: List[Tuple[str, int, float, float, str]] = []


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

    # **逐入口**累加（族表一个族可登记多个入口 ⇒ 报告必须能指出是哪个入口在拖后腿）
    per_func: Dict[str, Dict[str, object]] = {}
    for s in samples:
        j = dual_threshold_verdict(s.computed, s.oracle,
                                   fam.tol_rel if fam.tol_rel is not None else 0.0,
                                   fam.kref if fam.kref is not None else 0.0,
                                   fam.stab if fam.stab is not None else 0.0)
        if s.kind == KIND_F32:
            # f32 档：**f32 口径**的 ULP 距离（单调序键），不是 f64 的 ulp_size。
            # ⚠ 用 f64 口径度量 f32 偏差会让「≤ 1 ulp32」恒红（R11 W-L7MP 的教训）。
            u = ulp_verdict_f32(s.bits_computed, s.bits_oracle,
                                fam.ulp_n if fam.ulp_n is not None else 0.0)
        else:
            u = ulp_verdict(s.computed, s.oracle,
                            fam.ulp_n if fam.ulp_n is not None else 0.0)
        max_rel = max(max_rel, j.value if math.isfinite(j.value) else math.inf)
        max_ulps = max(max_ulps, u.value if math.isfinite(u.value) else math.inf)
        rec = per_func.setdefault(s.func, {"n": 0, "rel": 0.0, "ulp": 0.0, "red": False})
        rec["n"] = int(rec["n"]) + 1
        rec["rel"] = max(float(rec["rel"]),
                         j.value if math.isfinite(j.value) else math.inf)
        rec["ulp"] = max(float(rec["ulp"]),
                         u.value if math.isfinite(u.value) else math.inf)
        if j.verdict == "RED":
            verdict = "RED"
            rec["red"] = True
            notes.append("双阈值判红：%s 的第 %d 个样本%s rel=%.3e：%s"
                         % (s.func, s.idx,
                            ("（元素 %d）" % s.elem) if s.elem >= 0 else "",
                            j.value, j.reason))
        if u.verdict == "RED":
            # ULP 档位 0 要求"正确舍入"的参照；弱 oracle 下只报告不判红。
            if (fam.ulp_n or 0.0) >= 1.0 or _is_o1_level(level):
                verdict = "RED"
                rec["red"] = True
                notes.append("ULP 判红：%s 的第 %d 个样本%s %s"
                             % (s.func, s.idx,
                                ("（元素 %d）" % s.elem) if s.elem >= 0 else "",
                                u.reason))
            else:
                notes.append("ULP 偏差超档位（仅报告不判红，弱 oracle 下 ULP 计数会被参照"
                             "自身的舍入污染）：%s 的第 %d 个样本%s %s"
                             % (s.func, s.idx,
                                ("（元素 %d）" % s.elem) if s.elem >= 0 else "",
                                u.reason))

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

    detail: List[Tuple[str, int, float, float, str]] = []
    for fname in sorted(per_func):
        rec = per_func[fname]
        detail.append((fname, int(rec["n"]), float(rec["rel"]), float(rec["ulp"]),
                       "RED" if rec["red"] else "GREEN"))
    return FamilyResult(fam.name, len(samples), max_rel, max_ulps, order_value,
                        verdict, level, notes, detail)


# ── 报告 ─────────────────────────────────────────────────────────────────────

def _is_o1_level(level: str) -> bool:
    """该 oracle 强度是否属 O1 档（MPFR 正确舍入 / 解析精确参照）。

    矩阵形态的强度标签带后缀（`O1-MPFR` / `O1-解析`），它们与标量形态的 `O1`
    同属最强一档 ⇒ 不能因为标签不同就判成"弱 oracle"。
    """
    return level == LEVEL_O1 or level.startswith(LEVEL_O1 + "-")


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
        # 逐入口读数：一个族登记了多个入口时，必须能一眼看出是哪个入口在拖后腿
        for (fname, n, rel, ulp, v) in r.detail:
            print("      - %s | %d | %s | %s | %s"
                  % (fname, n, _fmt_float(rel), _fmt_float(ulp), v))


# ── 主流程 ───────────────────────────────────────────────────────────────────

def run_gate(root: str, registry_path: str,
             cache: Optional[xmfs.XmSourceCache] = None) -> int:
    """跑一次完整门禁。返回退出码（0 通过 / 1 判红 / 2 跳过）。"""
    if cache is None:
        cache = new_cache()
    print("numcheck: 数值正确性门禁 G7（覆盖面 + oracle 对账 + ULP + 收敛阶）")
    print("  根目录: %s" % root)

    errors: List[str] = []
    warns: List[str] = []

    # ── 段 0：环境与构建构型 ──
    configs = scan_build_configs(root, cache)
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
    families, reg_errors, version = load_registry(registry_path, cache, root)
    errors += reg_errors
    if version is None:
        errors.append("族登记表缺少版本行（`# version: N`）：登记表必须版本化")
    elif version != REGISTRY_FORMAT_VERSION:
        errors.append("族登记表版本 %d 与门禁期望的格式版本 %d 不一致"
                      % (version, REGISTRY_FORMAT_VERSION))

    include_dir = os.path.join(root, "include")
    all_funcs = scan_public_functions(include_dir, root, cache)
    funcs = [d for d in all_funcs if d.has_errbound]
    src_defs = scan_src_definitions(os.path.join(root, "src"), cache)
    # 已消失文件的汇总提示（**在判据结论之前打**：读者先知道"哪些文件没查"，
    # 再看结论，才不会把"没查"误读成"通过"）。
    hint = cache.hint()
    if hint:
        print("  %s" % hint)
    cov_errors, cov_warns, _owner = check_coverage(all_funcs, families, src_defs)
    errors += cov_errors
    warns += cov_warns

    n_planned = len([f for f in families if f.status == STATUS_PLANNED])
    n_impl = len([f for f in families if f.status == STATUS_IMPLEMENTED])
    n_skel = len([f for f in families if f.status == STATUS_SKELETON])
    n_ref = len([f for f in families if f.status == STATUS_REFERENCED])
    print("  族登记表: %s（版本 %s）族 %d 条：已实现 %d / 骨架 %d / 规划中 %d / "
          "层内参照承担 %d"
          % (os.path.relpath(registry_path, root).replace("\\", "/"),
             version if version is not None else "缺", len(families),
             n_impl, n_skel, n_planned, n_ref))
    n_declared_entries = sum(len(f.entries) for f in families
                             if f.entries != (ENTRY_AUTO,))
    n_exempt_entries = sum(len(f.exempt) for f in families)
    print("  扫描面: include/XMath 下公共函数声明 %d 个，其中带 XmErrBound 出参"
          "（签名形状的数值函数）%d 个；按族表显式登记的受测入口 %d 个 / 豁免入口 %d 个"
          % (len(all_funcs), len(funcs), n_declared_entries, n_exempt_entries))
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
        matrix_entries: List[MatrixProbeEntry] = []
        levels_by_family: Dict[str, str] = {}
        build_errors: List[str] = []
        for fam in impl_families:
            recipe = ORACLE_RECIPES.get(fam.oracle)
            if recipe is None:
                build_errors.append("族 `%s` 的 oracle `%s` 未登记"
                                    % (fam.name, fam.oracle))
                continue
            if fam.oracle == ORACLE_MATRIX:
                # 矩阵形态：oracle 由**每个调用模板自带**的配方给出
                # （族级 oracle 只是"本族走矩阵形态"的声明）。
                fam_levels: List[str] = []
                for tpl in fam.calls:
                    try:
                        mt = parse_matrix_template(tpl)
                    except ValueError as exc:
                        build_errors.append("族 `%s` 的矩阵形态调用模板非法：%s"
                                            % (fam.name, exc))
                        continue
                    if mt is None:
                        build_errors.append("族 `%s` 的 oracle 声明为矩阵形态，"
                                            "但调用模板 `%s` 不是矩阵形态"
                                            % (fam.name, tpl))
                        continue
                    mrec = MATRIX_ORACLE_RECIPES.get(mt.oracle_id)
                    if mrec is None:
                        build_errors.append("族 `%s` 的矩阵模板引用了未登记的 oracle 配方 `%s`"
                                            % (fam.name, mt.oracle_id))
                        continue
                    if mrec["kind"] == "mpfr" and not mpfr["available"]:
                        build_errors.append(
                            "族 `%s` 的矩阵入口 %s 需要 MPFR 256 位参照，但本机没有 MPFR："
                            "不得用弱参照顶替（未跑不等于通过）" % (fam.name, mt.func))
                        continue
                    matrix_entries.append(MatrixProbeEntry(fam.name, mt.func, mt, mrec))
                    fam_levels.append(mrec["level"])
                if fam_levels:
                    levels_by_family[fam.name] = "、".join(sorted(set(fam_levels)))
                continue
            if fam.oracle == ORACLE_F32:
                # f32 标量形态：参照配方由**每个 @f32 调用模板自带**（与矩阵形态同理）。
                # ⚠ 这里**不**按族选一个 oracle：f32 档的参照（MPFR 一次舍入到 f32）
                #   与 f64 档的参照**不是同一个东西** ⇒ 配方必须逐入口绑定。
                fam_levels: List[str] = []
                for tpl in fam.calls:
                    ft = parse_f32_template(tpl)
                    if ft is None:
                        build_errors.append("族 `%s` 的 oracle 声明为 f32 形态，"
                                            "但调用模板 `%s` 不是 f32 形态"
                                            % (fam.name, tpl))
                        continue
                    frec = ORACLE_RECIPES.get(ft.oracle_id)
                    if frec is None:
                        build_errors.append("族 `%s` 的 f32 入口 %s 引用了未登记的 "
                                            "oracle 配方 `%s`"
                                            % (fam.name, ft.func, ft.oracle_id))
                        continue
                    level, block = pick_oracle(ft.oracle_id, bool(mpfr["available"]))
                    if level is None or block is None:
                        build_errors.append("族 `%s` 的 f32 入口 %s 的 oracle `%s` "
                                            "在本机没有可用实现（未跑不等于通过，"
                                            "不许拿弱参照顶替）"
                                            % (fam.name, ft.func, ft.oracle_id))
                        continue
                    if re.search(r"\by\b", ft.call) and not frec["y"]:
                        build_errors.append("族 `%s` 的 f32 调用模板用到入参 y，但 "
                                            "oracle 配方 `%s` 没给 y 的取值域"
                                            % (fam.name, ft.oracle_id))
                        continue
                    fam_levels.append(level)
                    entries.append(ProbeEntry(fam.name, ft.func, ft.call, block,
                                              frec["x"], frec["y"], fam.levels,
                                              _header_of(ft.func, all_funcs), KIND_F32))
                if fam_levels:
                    levels_by_family[fam.name] = "、".join(sorted(set(fam_levels)))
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
                # ⚠ **f32 档入口不许用 f64 形态模板**（2026-11-15，W-R12-NC32）：
                #   f32 入口的值出参是 `float*` ⇒ 用 f64 模板编译会失败（探针整族无样本）；
                #   就算侥幸编过，也是"把 f32 入口喂成 double 再比" ⇒ 测的是 double 语义。
                #   ⇒ 这里**按入口的公共声明**核对档位，不符即判红（不静默放行）。
                violation = f32_form_violation(fam.name, tpl, func, all_funcs)
                if violation is not None:
                    build_errors.append(violation)
                    continue
                neg_block = block
                if "%(call_neg)s" in block:
                    neg_block = block % {"call_neg": _rewrite_call(
                        tpl, {"x": "(-x)", "v": "nm_vneg", "eb": "nm_ebneg"})}
                if re.search(r"\by\b", tpl) and not recipe["y"]:
                    build_errors.append("族 `%s` 的调用模板用到入参 y，但 oracle 配方 `%s`"
                                        "没给 y 的取值域" % (fam.name, fam.oracle))
                    continue
                entries.append(ProbeEntry(fam.name, func, tpl, neg_block,
                                          recipe["x"], recipe["y"], fam.levels,
                                          _header_of(func, all_funcs)))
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
                    f.write(build_probe_source(entries, bool(mpfr["available"]),
                                               matrix_entries=matrix_entries))
                libs, lib_cfg = find_static_libs(root)
                if not libs:
                    dynamic_state = "SKIPPED"
                    dynamic_reason = ("未找到已构建的静态库（build/ 下无 libxmath*.a，"
                                      "或只有消毒器构型）：无法链接探针，未跑不等于通过")
                else:
                    print("  探针链接构型: build/%s（%d 个静态库；消毒器构型不参与数值对账）"
                          % (lib_cfg, len(libs)))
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
                            n_mat = len([e for e in matrix_entries
                                         if e.family in [f.name for f in impl_families]])
                            print("  探针形态: 标量形态 %d 个入口 / 矩阵形态 %d 个入口"
                                  "（矩阵形态走两段式：先 Query 查容量、再 Factor 填充）"
                                  % (len(entries), n_mat))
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
        if not any(_is_o1_level(lv) for lv in used_levels):
            print("  [注意] 本次**没有使用 O1 强 oracle**（MPFR/Arb 不可得）："
                  "本次使用的是弱 oracle（%s），"
                  "通过结论的强度受此限制" % "、".join(used_levels))
        for r in results:
            if r.notes:
                print("  [%s] %s" % (r.family, "；".join(r.notes)))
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
      NC17 矩阵形态模板解析正例（rev2 新增路径）
      NC18 矩阵形态模板畸形 => 必须抛 ValueError
      NC19 非矩阵形态模板 => 返回 None
      NC23 函数指针 typedef 不得被抽成公共函数声明（2026-10-23 修的判据的锁）
      NC24 公共声明的标量档位判定（float 出参 ⇒ f32 / double 出参 ⇒ f64 /
           带数组入参 ⇒ 装不下）
      NC25 f32 探针源码必须真的用 float 入参/出参（阳性：真的调 float 入口）
      NC26 f32 oracle 配方走 mpfr_set_flt/mpfr_get_flt（f64 路径一字未改）
      NC27 f32 端到端正例：参照正确 ⇒ 判绿（判据不是恒红）
      NC28 f32 端到端反例：**故意写坏 f32 参照** ⇒ 判红（**防恒绿**）
      NC29 f32 若走 double 语义度量 ⇒「≤ 1 ulp32」恒红（R11 的教训）
      NC30 f64 形态模板指向 f32 档入口 ⇒ 判红（防用 double 语义冒充 f32）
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
            "TestSqrt | IMPLEMENTED | XmTest_Sqrt* | ld_sqrt | XmTest_Sqrt(x, &v, &eb) | auto | -"
            " | 1e-15 | 3 | 1e-16 | 2 | - | - | - | 合成用例",
        ]))
        fams, errs, _ver = load_registry(reg_path, None, tmp)
        funcs = scan_numeric_functions(os.path.join(tmp, "include"), tmp)
        cov_e, cov_w, _own = check_coverage(funcs, fams)
        case("NC09", "覆盖面缺失：公共函数 XmTest_Add 没有族登记 => 判红",
             any("XmTest_Add" in e for e in cov_e)
             and not any("XmTest_Sqrt" in e for e in cov_e),
             "；".join(cov_e))

        # NC10 族状态未更新：族标 PLANNED 但公共头已声明
        _write_text(reg_path, _synth_registry([
            "TestSqrt | PLANNED | XmTest_Sqrt* | none | - | auto | - | TBD | TBD | TBD | TBD"
            " | - | - | - | 合成用例",
        ]))
        fams, errs, _ver = load_registry(reg_path, None, tmp)
        funcs = scan_numeric_functions(os.path.join(tmp, "include"), tmp)
        cov_e, cov_w, _own = check_coverage(funcs, fams)
        case("NC10", "族状态未更新（PLANNED 却已声明）=> 判红",
             any("PLANNED" in e for e in cov_e), "；".join(cov_e))

        # NC11 族已登记未声明：只报计数，不判红
        _write_text(reg_path, _synth_registry([
            "TestSqrt | IMPLEMENTED | XmTest_Sqrt* | ld_sqrt | XmTest_Sqrt(x, &v, &eb) | auto | -"
            " | 1e-15 | 3 | 1e-16 | 2 | - | - | - | 合成用例",
            "TestAdd | IMPLEMENTED | XmTest_Add* | ld_exp | XmTest_Add(x, y, &v, &eb) | auto | -"
            " | 1e-15 | 3 | 1e-16 | 2 | - | - | - | 合成用例",
            "Ghost | PLANNED | XmGhost_* | none | - | auto | - | TBD | TBD | TBD | TBD"
            " | - | - | - | 合成用例",
        ]))
        fams, errs, _ver = load_registry(reg_path, None, tmp)
        funcs = scan_numeric_functions(os.path.join(tmp, "include"), tmp)
        cov_e, cov_w, _own = check_coverage(funcs, fams)
        case("NC11", "族已登记但公共头未声明 => 只报计数不判红",
             not cov_e and len(cov_w) == 0 and len(fams) == 3,
             "errors=%d warns=%d families=%d" % (len(cov_e), len(cov_w), len(fams)))

        # NC12 IMPLEMENTED 族阈值未配置
        _write_text(reg_path, _synth_registry([
            "TestSqrt | IMPLEMENTED | XmTest_Sqrt* | ld_sqrt | XmTest_Sqrt(x, &v, &eb) | auto | -"
            " | TBD | TBD | TBD | TBD | - | - | - | 合成用例",
        ]))
        fams, errs, _ver = load_registry(reg_path, None, tmp)
        case("NC12", "IMPLEMENTED 族阈值未配置 => 判红",
             any("tol_rel" in e for e in errs), "；".join(errs))

        # NC13 登记表版本不匹配
        _write_text(reg_path, _synth_registry([
            "TestSqrt | PLANNED | XmTest_Sqrt* | none | - | auto | - | TBD | TBD | TBD | TBD"
            " | - | - | - | 合成用例",
        ], version=REGISTRY_FORMAT_VERSION + 1))
        fams, errs, ver = load_registry(reg_path, None, tmp)
        case("NC13", "登记表版本与门禁格式版本不一致 => 判红",
             ver == REGISTRY_FORMAT_VERSION + 1, "version=%s" % ver)

        # ── NC20–NC22：REFERENCED 族必须自证不是逃逸口 ───────────────────────
        # REFERENCED = 已实现、但参照由**层内**的 MPFR 参照测试承担（本门禁的标量
        # 点值探针装不下这类入口：误差界在结果结构体里 / 入口写数组）。
        # ⇒ 它的备注里必须写明**层内参照测试的仓内路径**，且门禁**逐个 stat 它**
        # ⇒ "随手写个 REFERENCED 把族踢出审计"会被当场抓出。
        _refdir = os.path.join(tmp, "tests", "Unit", "Ref")
        os.makedirs(_refdir, exist_ok=True)
        _write_text(os.path.join(_refdir, "Ref.cpp"), "/* 合成参照 */\n")

        # NC20：REFERENCED 但备注里没有路径 => 判红
        _write_text(reg_path, _synth_registry([
            "TestSqrt | REFERENCED | XmTest_Sqrt* | none | - | auto | -"
            " | TBD | TBD | TBD | TBD | - | - | - | 合成用例：备注里没有路径",
        ]))
        fams, errs, _ver = load_registry(reg_path, None, tmp)
        case("NC20", "REFERENCED 族但备注里没有层内参照测试路径 => 判红",
             any("REFERENCED" in e and "路径" in e for e in errs), "；".join(errs))

        # NC21：REFERENCED 且路径在仓内不存在 => 判红（REFERENCED 不是逃逸口）
        _write_text(reg_path, _synth_registry([
            "TestSqrt | REFERENCED | XmTest_Sqrt* | none | - | auto | -"
            " | TBD | TBD | TBD | TBD | - | - | - | 合成用例："
            "参照在 tests/Unit/Ref/Missing.cpp（该文件不存在）",
        ]))
        fams, errs, _ver = load_registry(reg_path, None, tmp)
        case("NC21", "REFERENCED 族指的层内参照测试路径不存在 => 判红",
             any("REFERENCED" in e and "不存在" in e for e in errs), "；".join(errs))

        # NC22：REFERENCED 且路径存在 => 不判红，且**不报 NC10**（族状态未更新）
        _write_text(reg_path, _synth_registry([
            "TestSqrt | REFERENCED | XmTest_Sqrt* | none | - | auto | -"
            " | TBD | TBD | TBD | TBD | - | - | - | 合成用例："
            "参照在 tests/Unit/Ref/Ref.cpp",
        ]))
        fams, errs, _ver = load_registry(reg_path, None, tmp)
        funcs = scan_numeric_functions(os.path.join(tmp, "include"), tmp)
        cov_e, cov_w, _own = check_coverage(funcs, fams)
        case("NC22", "REFERENCED 族路径存在 => 不判红，且不报「族状态未更新」",
             not errs and not any("PLANNED" in e for e in cov_e),
             "errs=%s；cov=%s" % ("；".join(errs), "；".join(cov_e)))

        # NC14 探针输出解析为空 => 判红
        fam = Family("Empty", STATUS_IMPLEMENTED, ("X*",), "ld_sqrt",
                     ("XmTest_Sqrt(x, &v, &eb)",), ("auto",), (),
                     1e-15, 3.0, 1e-16, 2.0,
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

    # NC17–NC19 矩阵形态的调用模板解析（rev2 新增路径，**必须有自测**：
    # 解析器坏了不会有任何东西抓住它 —— 矩阵判据会静默退化成"什么都没查"）
    mt_ok = parse_matrix_template(
        "@mat:XmLinalgSvdResult:XmLinalg_SvdFactor(&nm_va, &nm_opts, nm_work, &nm_res)"
        ":svd_known_spectrum")
    case("NC17", "矩阵形态模板解析正例：四段齐 ⇒ 解析出结果类型/主调用/oracle/函数名",
         mt_ok is not None
         and mt_ok.res_type == "XmLinalgSvdResult"
         and mt_ok.oracle_id == "svd_known_spectrum"
         and mt_ok.func == "XmLinalg_SvdFactor",
         "解析结果=%r" % (mt_ok,))
    raised = False
    try:
        parse_matrix_template("@mat:XmLinalgSvdResult:XmLinalg_SvdFactor(&nm_va)")
    except ValueError:
        raised = True
    case("NC18", "矩阵形态模板畸形（缺 oracle 段）=> 必须抛 ValueError（绝不静默跳过）",
         raised, "未抛异常即等于让新增入口逃过审计")
    case("NC19", "非矩阵形态模板 => 返回 None（走标量路径，不误判为矩阵）",
         parse_matrix_template("XmTest_Sqrt(x, &v, &eb)") is None,
         "标量模板被误判为矩阵形态")

    # NC20–NC22 TOCTOU 端到端：文件在"列举后、读取前"被并行删掉 => 不得崩溃。
    # 为什么要专门造这个场景：门禁与并行组员同时跑在同一棵树上，组员删文件会让
    # "列目录 -> 读文件"之间的窗口里文件消失 => 未捕获的 FileNotFoundError =>
    # **门禁崩掉**（退出码非 0、无任何报告）。上层看到的是"门禁红了"，却分不清
    # 是"判据失败"还是"工具崩了"——那是最坏的一类不可诊断失败。
    with tempfile.TemporaryDirectory(prefix="xmath_numcheck_vanish_") as vtmp:
        _write_text(os.path.join(vtmp, "include", "XMath", "Core", "V.h"),
                    "XmStatus XmTest_Vanish(double x, double* v, XmErrBound* eb);\n")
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
                scan_public_functions(os.path.join(vtmp, "include"), vtmp, vcache)
            except Exception as exc:          # 崩了就是失败（不是"没发现问题"）
                crashed = True
                detail = "实得异常 %r" % (exc,)
            else:
                detail = ""
            case("NC20", "TOCTOU：文件在列举后消失时门禁不得崩溃", not crashed, detail)
            case("NC21", "TOCTOU：消失的文件必须被跳过并记账",
                 vcache.vanished_count() >= 1,
                 "实得 vanished=%d 条" % vcache.vanished_count())
            case("NC22", "TOCTOU：汇总提示必须说明跳过了几个文件",
                 "跳过" in vcache.hint(), "实得 %r" % vcache.hint())
        finally:
            globals()["read_text"] = orig_read

    # NC23 **函数指针 typedef 不得被抽成公共函数声明**（2026-10-23 修的判据的锁）。
    # 为什么必须锁：修前 `typedef XmStatus (*XmFoo)(...);` 会被抽成
    # **一条名叫 `XmStatus` 的幻影声明** ⇒ 扫描面被注水（本仓实测 16 条）⇒
    # 且若该回调的参数里出现 `XmErrBound*` ⇒ 幻影会被当成**数值函数**
    # ⇒ 触发「没有对应族」的**假红** ⇒ 属**潜伏地雷**。
    fp_code = (
        "typedef XmStatus (*XmTest_Cb)(const double* x, int64_t n, double* out);\n"
        "XmStatus XmTest_Real(double x, double* v, XmErrBound* eb);\n"
    )
    fp_decls = _decls_in(fp_code, "fixture.h")
    case("NC23", "函数指针 typedef 不得被抽成公共函数声明（且真声明必须仍被抽到）",
         [d.name for d in fp_decls] == ["XmTest_Real"],
         "实得 %r" % ([d.name for d in fp_decls],))

    # ── NC24–NC30：f32 档的探针形态与判据（2026-11-15，W-R12-NC32）────────────
    # 为什么必须单独锁这一组：f32 档的判据**极易恒绿** ——
    #   ① 探针没真的调 float 入口（把 f32 入口喂成 double 再比）⇒ 测的是 double 语义；
    #   ② ULP 口径用 double 语义（f32 的 ulp 比 f64 小 2^29 倍）⇒ 「≤ 1 ulp32」恒红；
    #   ③ 参照与被测同源 ⇒ 自证；
    # 三种失效**都表现为"门禁绿"** ⇒ 必须有**阳性 + 阴性**对照锁住。
    with tempfile.TemporaryDirectory(prefix="xmath_numcheck_f32_") as f32tmp:
        f32_inc = os.path.join(f32tmp, "include", "XMath")
        _write_text(os.path.join(f32_inc, "TestF32.h"),
                    "XmStatus XmTest_ExpF(float x, float* value, XmErrBound* err);\n"
                    "XmStatus XmTest_Sqrt(double x, double* value, XmErrBound* err);\n"
                    "XmStatus XmTest_Vec(const float* xs, float* value, XmErrBound* err);\n")
        f32_decls = scan_public_functions(os.path.join(f32tmp, "include"), f32tmp)
        kinds = {d.name: decl_scalar_kind(d) for d in f32_decls}
        case("NC24", "公共声明的标量档位判定：float 出参 ⇒ f32；double 出参 ⇒ f64；"
             "带数组入参 ⇒ 装不下（None）",
             kinds.get("XmTest_ExpF") == KIND_F32
             and kinds.get("XmTest_Sqrt") == KIND_F64
             and kinds.get("XmTest_Vec") is None,
             "实得 %r" % (kinds,))

        # f32 探针源码自证：**真的生成 float 调用**（不是把 f32 入口喂成 double）
        f32_entry = ProbeEntry("SelfTestF32", "XmTest_ExpF", "XmTest_ExpF(x, &v, &eb)",
                                "float oracle_val = (float)exp((double)x);",
                                (0.0, 4.0), None, (), "", KIND_F32)
        f32_src = build_probe_source([f32_entry], False)
        case("NC25", "f32 探针源码必须真的用 float 入参/出参（且不混进 f64 形态）",
             ("float x = 0.0f;" in f32_src and "float v = 0.0f;" in f32_src
              and "nm_emit_f32" in f32_src and "double v = 0.0;" not in f32_src
              and "XmTest_ExpF(x, &v, &eb)" in f32_src),
             "float x=%s；float v=%s；nm_emit_f32=%s；含 f64 形态=%s"
             % ("float x = 0.0f;" in f32_src, "float v = 0.0f;" in f32_src,
                "nm_emit_f32" in f32_src, "double v = 0.0;" in f32_src))

        # oracle 侧：f32 走 mpfr_set_flt / mpfr_get_flt；f64 路径一字未改
        f32_o1 = ORACLE_RECIPES["f32_exp"]["impl"][LEVEL_O1]
        f64_o1 = ORACLE_RECIPES["ld_exp"]["impl"][LEVEL_O1]
        case("NC26", "oracle 侧：f32 配方走 mpfr_set_flt/mpfr_get_flt；f64 配方仍是 set_d/get_d",
             ("mpfr_set_flt" in f32_o1 and "mpfr_get_flt" in f32_o1
              and "mpfr_set_d" not in f32_o1
              and "mpfr_set_d" in f64_o1 and "mpfr_get_d" in f64_o1),
             "f32 配方含 set_flt=%s、get_flt=%s；f64 配方含 set_d=%s、get_d=%s"
             % ("mpfr_set_flt" in f32_o1, "mpfr_get_flt" in f32_o1,
                "mpfr_set_d" in f64_o1, "mpfr_get_d" in f64_o1))

        # NC27 端到端正例：参照正确 ⇒ 必须绿（证明判据不是恒红）
        f32_ran, f32_ok, f32_detail = _selftest_f32_end_to_end(root, False)
        if f32_ran:
            case("NC27", "f32 端到端：参照正确 ⇒ 判据必须绿（判据不是恒红）",
                 f32_ok, f32_detail)
        else:
            print("selftest NC27 SKIPPED: %s（未跑，不是通过）" % f32_detail)

        # NC28 端到端反例：**故意写坏 f32 参照** ⇒ 必须判红（**防恒绿**）
        f32_ran2, f32_ok2, f32_detail2 = _selftest_f32_end_to_end(root, True)
        if f32_ran2:
            case("NC28", "f32 端到端：故意把参照写坏 2 个 ulp32 ⇒ 门禁必须转红（防恒绿）",
                 f32_ok2, f32_detail2)
        else:
            print("selftest NC28 SKIPPED: %s（未跑，不是通过）" % f32_detail2)

        # NC29：f32 若走 double 语义度量 ⇒ 「≤ 1 ulp32」恒红（R11 的教训）
        b_one = 0x3F800000          # 1.0f
        b_next = 0x3F800001         # 1.0f 的下一个可表示 float（差 1 ulp32）
        j32 = ulp_verdict_f32(b_one, b_next, 1.0)
        j64 = ulp_verdict(_f32_bits_to_float(b_next), _f32_bits_to_float(b_one), 1.0)
        case("NC29", "f32 档必须用 f32 口径：相差 1 ulp32 的两个值在 f64 口径下判红、"
             "在 f32 口径下判绿（否则「≤ 1 ulp32」恒红）",
             j32.verdict == "GREEN" and j64.verdict == "RED",
             "f32 口径=%s（%s）；f64 口径=%s（%s）"
             % (j32.verdict, j32.reason, j64.verdict, j64.reason))

        # NC30：f64 形态模板指向 f32 档入口 ⇒ 必须判红（防"用 double 语义冒充 f32"）
        vio = f32_form_violation("FamF32", "XmTest_ExpF(x, &v, &eb)",
                              "XmTest_ExpF", f32_decls)
        vio_ok = f32_form_violation("FamF64", "XmTest_Sqrt(x, &v, &eb)",
                               "XmTest_Sqrt", f32_decls)
        case("NC30", "f64 形态模板指向 f32 档入口 ⇒ 必须判红；指向 f64 入口 ⇒ 不得误报",
             vio is not None and vio_ok is None,
             "f32 入口的判红理由=%r；f64 入口的=%r" % (vio, vio_ok))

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
                     ("XmTest_Sqrt(x, &v, &eb)",), ("auto",), (),
                     1e-15, 3.0, 1e-16, 2.0,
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


def _selftest_f32_end_to_end(root: str, corrupt: bool) -> Tuple[bool, bool, str]:
    """f32 档的端到端自测（用本地 stub，不链接被测库）。

    corrupt=False ⇒ 参照正确 ⇒ 判据必须**绿**；
    corrupt=True  ⇒ **故意把参照写坏 2 个 ulp32** ⇒ 判据必须**红**。

    为什么必须有这一条（本波最重要的一条自测）：f32 档的判据**极易恒绿** ——
    探针若没真的调 float 入口、或参照与被测同源、或 ULP 口径用错，都会表现为
    「门禁绿」⇒ **没有阴性对照就抓不住**（防恒绿是硬要求）。
    """
    compiler = detect_compiler()
    if compiler is None:
        return False, False, "本机没有可用的 C++ 编译器（c++/g++/clang++/cl 均不可用）"
    include_dir = os.path.join(root, "include")
    if not os.path.isdir(include_dir):
        return False, False, "找不到 include/ 目录（仓库根不对？）"
    stub = ("static XmStatus XmTest_ExpF(float x, float* value, XmErrBound* err)\n"
            "{\n"
            "    *value = (float)exp((double)x);\n"
            "    err->abs = 0.0;\n"
            "    err->rel = 0.0;\n"
            "    return XM_OK;\n"
            "}\n")
    oracle = "float oracle_val = (float)exp((double)x);"
    if corrupt:
        # 故意写坏参照：把 oracle 朝 +∞ 推 **2 个 ulp32**
        # （std::nextafter 对 float 有重载 ⇒ 逐次推进一格 ⇒ 距离恰为 2 ulp32）
        # ⇒ 若判据真的在比，ULP32 距离 = 2 > 1 ⇒ **必须判红**。
        oracle += ("\n        oracle_val = std::nextafter(oracle_val, 1.0e30f);"
                   "\n        oracle_val = std::nextafter(oracle_val, 1.0e30f);")
    entry = ProbeEntry("SelfTestF32", "XmTest_ExpF", "XmTest_ExpF(x, &v, &eb)",
                       oracle, (0.0, 4.0), None, (), "", KIND_F32)
    tmpdir = tempfile.mkdtemp(prefix="xmath_numcheck_f32_e2e_")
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
        if not samples:
            return True, False, "端到端没有解析出样本"
        if any(s.kind != KIND_F32 for s in samples):
            return True, False, "样本没有走 f32 档（kind 不是 f32 ⇒ 口径错了）"
        fam = Family("SelfTestF32", STATUS_IMPLEMENTED, ("XmTest_ExpF*",), "f32",
                     ("@f32:f32_exp:XmTest_ExpF(x, &v, &eb)",), ("XmTest_ExpF",), (),
                     1.1920928955078125e-07, 1.0, 0.0, 1.0,
                     None, None, (), "端到端自测族（f32 档）", 1)
        r = evaluate_family(fam, LEVEL_O2, samples, failures, convs)
        want = "RED" if corrupt else "GREEN"
        return True, (r.verdict == want), \
            ("期望 %s，实得 %s；样本 %d；最大 ULP32 = %.0f；%s"
             % (want, r.verdict, r.samples, r.max_ulps, "；".join(r.notes)))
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
