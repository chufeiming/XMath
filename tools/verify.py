#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/verify.py
模块:   门禁编排器（唯一真值源）
职责:   以 GATES 表为唯一真值源，编排执行全部门禁 + 判据自测聚合
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **唯一真值源 = 本文件的 GATES 表**。CMake 在配置期执行 `verify.py --list`
   解析出门禁名并逐件 add_test；CI 只调用 `verify.py` 一次。
     ⚠ `--list` 的输出格式 `[i/n] name required cmd` 是**被 CMake 正则依赖的契约**，
       改动即破；`required` 只能是 `true` / `false`。
     ⚠ `--list` **只输出当前实际存在的门禁**：CMake 会逐条注册 ctest，指向不存在
       的脚本会失败。"后续批次"的预留只体现在 GATES 表的 note 与 README 里。
   **门禁件数一律由 `len(GATES)` / `existing_gates()` 计算**：本文件不写死
     "共 N 件"——写死即第二份真值源，改门禁时必漏改一处（汇总行与 --list 的
     分母都取自这两个函数）。
   **交付类门禁也走同一条链路**：装没装、下游能不能用，不是"规则写没写"说了算，
     必须真装真编真跑（`installcheck` = 02 篇 M4-④ 的唯一判据）。
   **每件门禁只调一次**：判定权落在那一次的退出码上，禁 `A || B` 回退——
   回退会把"两件里有一件绿"读成"通过"，那是把判定权从门禁手里拿走。
   **前置检查 = 漂移本身的门禁**：若 GATES 表中任一件的脚本路径重新出现在
   .github/workflows/*.yml 里 ⇒ 直接判红（有人把命令列表抄回了 CI）。
   **判据自测聚合**：逐件跑 `<门禁命令行> --selftest`；用 `--help` **机械探测**
   `--selftest` 是否暴露（不靠源码文本匹配）；探测失败按**保守的一侧**记为失败，
   不按"没跑"赦免。
   **SKIPPED 必须打出来**：零与没跑必须可分（本仓铁律：跑不了 ≠ 通过）。
依赖:   Python 3.8+（仅标准库 argparse/locale/os/subprocess/sys/time）
导出:   CLI：verify.py [--root <目录>] [--list] [--only NAME ...] [--selftest]
不变量: 1) `--list` 只列存在的门禁且格式为 `[i/n] name required cmd`；
        2) 每件门禁只执行一次；3) rc != 0 且 required ⇒ 整体红（含 rc=2 的跳过）；
        4) **非 required 门禁的 rc=2 记为「已登记的门禁空洞」：报出、不阻断、
           但绝不被当作通过**（清偿条件见该门禁 note 与 26 篇台账）；
        5) 脚本不存在的**后续批次**门禁一律跳过并明确报 SKIPPED。
线程:   单线程（离线工具）
变更:
   2026-11-15  rev6  bench 门禁的**登记形态**改为**自采样**（受审计变更，负责人裁定）：
                        门禁自带 `--build-dir` 分支（自己跑基准采样），而登记命令此前
                        **从未用过它** ⇒ 门禁在任何机器上都恒 rc=2（SKIPPED）⇒
                        空洞的成因是**接线遗漏**，不是机器噪声 ⇒ 现登记
                        `--build-dir build/release --samples 3 --aggregate median`
                        （构型 release ⇒ 与基线 `build=Release/GNU` 同构型；跨采样聚合
                        median ⇒ 与基线的「逐套件中位数」同口径）；★ **阈值 0.15 与
                        required=false 均未动**（26 篇 A-242 / 28 篇 D-128）。
   2026-10-24  rev5  登记 covermatrix 门禁（required=true）⇒ 已落地门禁 16 → 17 件
                        （required 14 → 15 件）；订正 covermatrix 条目 note 里的
                        **非层区段指认**（原写 20 篇「XMath 的四条超越点」—— 实为
                        「缺口簇（C-01 …）」；前者是 4 行散文表、0 数据行）⇒ 同一错误
                        在 19 篇 §0 的 ④（第 29–30 行）与 26 篇台账两处**已同批订正**。
   2026-10-23  rev4  asan 门禁脚本已落地 ⇒ 摘掉「后续批次」预留标记（清单自测
                        此前红 1 条「标注预留但脚本已存在」）；已落地门禁 16 件。
   2026-10-23  rev3  门禁第三批：installcheck（G10 安装导出与下游可消费性）落地，
                        脚本已落地 ⇒ 摘掉预留标记语义；已落地门禁 12 件增至 13 件
   2026-10-20  rev2  门禁第二批登记：abi / headercheck / numcheck / bitwise 四件
                        脚本已落地，摘掉「后续批次」预留标记；其中 3 件标
                        required=false 并写明**空洞原因与翻转条件**（不是"不重要"）
   2026-10-20  rev1  初版（门禁体系第一批骨架）：4 件已落地 + 7 件后续批次预留。
==============================================================================*/
"""

import argparse
import locale
import os
import subprocess
import sys
import time
from typing import Dict, List, NamedTuple, Optional, Sequence, Tuple

TOOLS_DIR = "tools"
# CI 工作流目录：GATES 表的脚本路径不得出现在其中（漂移本身的门禁）。
WORKFLOW_DIR = ".github/workflows"
WORKFLOW_EXTS = (".yml", ".yaml")

# 平台键（overrides 的索引）。当前无平台差异项，机制先立住。
PLATFORMS = ("windows", "posix")


class Gate(NamedTuple):
    """门禁清单的一条条目（唯一真值源）。

    args 里只放该门禁自己的参数；脚本路径与解释器由 build_argv 统一拼接，
    这样表里不会出现"python3"这种只在某个 runner 上成立的名字。
    """

    name: str                       # 门禁名（--only 用它选择）
    script: str                     # tools/ 下的脚本路径（相对 tools/）
    args: Tuple[str, ...]           # 基线参数
    required: bool                  # 非 0 是否判整体红
    note: str                       # 这件门禁在管什么（why）
    overrides: Dict[str, Tuple[str, ...]]   # 按平台追加的参数（覆盖同名参数）


# ── 门禁清单（唯一真值源）──────────────────────────────────────────────────
# 执行顺序：**结构类 → 契约类 → 运行期类**。
#   结构类：能在"文件还没写完"时就判出问题（扇出、守卫名、文档索引）；
#   契约类：契约文本与契约代码的一致性（命名、盒式头、注释里的符号）；
#   运行期类：要真跑才有结论（数值 oracle、消毒器、性能基线）——本批尚未落地。
# note 标"后续批次"的条目是**预留位**：脚本不存在时一律跳过并报 SKIPPED，
# 且不进 --list（CMake 会按 --list 逐条注册 ctest，指向不存在的脚本会失败）。
GATES: Tuple[Gate, ...] = (
    Gate(
        name="plancheck",
        script="plancheck.py",
        args=("--root", "."),
        required=True,
        note="G4 结构检查：L007 盒式头七字段与识别串、L014 守卫名三轮判定"
             "（形态→唯一性→路径派生）、目录扇出阈值（src 软 8/硬 12、"
             "include 软 12/硬 20、tests+tools 软 8/硬 12）、"
             "**文档索引一致性**（00 篇 §7 索引表与 txt/XMath/ 实际文件逐一对齐）、"
             "**公共头↔实现镜像**（函数级：每个公开声明须有定义或标注未实现）",
        overrides={},
    ),
    Gate(
        name="depscan",
        script="depscan.py",
        args=("--root", "."),
        required=True,
        note="G3 依赖方向：模块名 = 目录名，层号表按 00 篇 §3.1 的 12 层 + 2 横切层，"
             "依赖只向下、同层自由；**私有头纳入同一套裁定**（XK 那个洞不复制）；"
             "未登记的模块目录判红；伞头 XMath.h 只许被实现文件包含",
        overrides={},
    ),
    Gate(
        name="lint",
        script="lint.py",
        args=("--root", "."),
        required=True,
        note="G3 静态规范：L002 公共头自由函数命名、L003 行宽≤120+禁 Tab、"
             "L004 禁裸 new/delete、L005 禁异常与 RTTI、L006 Doxygen 覆盖、"
             "L007 盒式头七字段、L008 空断言、L010 块注释中途闭合、"
             "L011 注释里的 XM_* 标识符必须真实存在、L012 禁文件作用域可变变量、"
             "L013 版本化结构局部裸声明未初始化；豁免台账 tools/lint-bless.txt",
        overrides={},
    ),
    Gate(
        name="gbkscan",
        script="gbkscan.py",
        args=("--root", "."),
        required=True,
        note="门禁工具自身的编码可打印性：print 字面量含 GBK 不可编码字符即红"
             "（ctest 以管道跑门禁，区域编码下一个坏字符就把整个门禁崩掉，"
             "报告为空）；规避手段：用 \\u 转义或把 stdout 钉成 UTF-8",
        overrides={},
    ),
    Gate(
        name="boxheader",
        script="gates/boxheader.py",
        args=("--root", "."),
        required=True,
        note="盒式文件头的**框线完整性**（缺左边框 / 缺右边框 / 缺横线 / 右边框"
             "错列）：lint L007 只查「识别串 + 七字段齐全」，**不查框线对齐** ⇒ "
             "框线破损可长期潜伏（A-110 的关闭条件①）。四种盒式形态：C（源文件）/"
             "U（双线盒）/ S（cmake·sh）/ P（python 文档串）；判据只用**原始字节的"
             "列位置**，不依据任何渲染后的输出；退出码 0/1/2/3。"
             "**归一化目标宽度 = 该盒顶横线的显示宽度**（负责人裁定：内容不得越框，"
             "右边框须与横线齐平）",
        overrides={},
    ),
    Gate(
        name="retvallist",
        script="gates/retvallist.py",
        args=("--root", "."),
        required=True,
        note="公共头 `@retval` 的**双向**比对（23 篇 §3 第 3 件 / 27 篇 §2.1 纪律）："
             "① 头登记的码集 ⊆ 实现能定出的码集；② 实现能定出的码集 ⊆ 头登记的码集；"
             "**「预留码写成承诺」是一类缺陷**（28 篇 D-63）⇒ 公共头承诺的每个码"
             "都必须有实现背书。**不可静态判定的返回路径只报不判红**（203 条）——"
             "宁可承认不可判定，也不把「判不出来」当「已背书」。退出码 0/1/2/3。"
             "⚠ **2026-10-24 订正（rev2，26 篇 A-144 / 28 篇 D-81）**：本注记**一直**写「双向」，"
             "但门禁 rev1 的实现**只做①**（② 从未生效）⇒ **门禁未兑现自己的注册契约** ⇒ "
             "已给脚本增补**反向判据**（②）。★ **2026-10-25 受审计变更（28 篇 D-98）**："
             "**反向判据已翻为默认** ⇒ 本条登记**无需再传参数** ⇒ ② 恒生效；"
             "弱化开关 = `--rev1`（只跑正向判据）。实测存量**已清零**："
             "**--bidir 口径 rc=0 / 反向红项 0**（95 条 A 类走门禁侧豁免 + 30 条补登记 "
             "+ 1 条根因修复 + 1 条新豁免；豁免表 96 条 / 0 错误）。"
             "★ 静态可达性是**过近似** ⇒ **命中数不是缺陷数**，须逐条人工判读",
        overrides={},
    ),
    Gate(
        name="evolving",
        script="gates/evolving.py",
        args=("--root", "."),
        required=True,
        note="G4 公共头 `[EVOLVING]` 取级理由（28 篇 D-94）：带 `[EVOLVING]` 标签的"
             "公共声明**必须**在同一 `@note` 段里给出「**当前为何不能冻结**」与"
             "「**冻结条件**」两个固定子标题（23 篇 §3 五件套第 2 件「稳定级」的"
             "可判定化）。**判据 = 口径乙（结构锚点）**：不用口径甲（关键词族）——"
             "已用构造用例证明它对「删掉任一锚点」不敏感（漏报）。**声明集合取"
             " `tools/gates/ghostapi.py`（单一真值源），Doxygen 邻接取 `tools/lint.py`"
             "（**调用**，不复制）⇒ 不自造第二套解析器。**覆盖面含类型声明**"
             "（`Xm*` 的 struct/enum），L006 只看自由函数 ⇒ 覆盖面缺一半。"
             "★ **2026-10-25 受审计变更（28 篇 D-99）**：**已翻为默认判红** —— "
             "去掉 `--report-only`。实测前置条件已满足：存量 **32 → 0 条**"
             "（全量 `[EVOLVING]` 声明 37 条 = 函数 27 + 类型 10，全部带理由；"
             "由 W-N4d / W-N4e / W-N4f / W-N4g 四路落地）⇒ ⇒ 本件**不再需要弱化参数**。"
             "★ **弱化能力保留在门禁侧**（必要时由负责人显式传 `--report-only` 应急）。"
             "退出码 0/1/2/3（未跑 ≠ 通过）",
        overrides={},
    ),
    # ── 门禁第二批（脚本已落地）──────────────────────────────────────────────
    # ⚠ **required=false 的含义**：不是"这条门禁不重要"，而是
    #   **"这条门禁当前跑不出结论（扫描面为空 / 基线未生成 / 族表待更新）"**。
    #   按 01 篇 §9 第 11 条「门禁跑不了 ≠ 通过」，这类门禁**必须**：
    #   ① 照常执行、照常报 SKIPPED/判红（不隐藏）；
    #   ② 在 26 篇台账的「已登记的门禁空洞」小节登记；
    #   ③ 写明**翻转条件**（满足什么后改为 required=true）。
    #   ⇒ 空洞期间它**不阻断**提交，但**绝不被当作通过**。
    Gate(
        name="abi",
        script="gates/abi.py",
        args=("--root", "."),
        required=True,
        note="G5 ABI 快照冻结（23 篇 §5）：宏常量/枚举值/结构体字段名与顺序/"
             "**offsetof+sizeof+alignof**/**alignas**/#pragma pack/函数签名(含 noexcept)/"
             "**constexpr 常量的十六进制位模式**；注释不进快照；排序输出可逐字节 diff；"
             "基线 docs/ABI/XMath_<版本>-abi.txt（版本由 XM_VERSION_* 宏推导）默认只读"
             "（缺失且未 --write ⇒ 2）；另有定义集基线 docs/ABI/XMath_<版本>-defs.txt "
             "钉住「已冻结 API 的定义不得消失」（⇒ 3）；退出码 0/1/2/3。"
             "**基线再生时机：每次集成点由负责人统一 --write**（01 篇 §2.1）",
        overrides={},
    ),
    Gate(
        name="headercheck",
        script="gates/headercheck.py",
        args=("--root", "."),
        required=True,
        note="G4 公共头自足性（02 篇 O-105）：逐公共头单独编译 —— HC001 不自足 / "
             "HC002 include 私有头 / HC003 using namespace / HC004 守卫名路径派生 / "
             "HC005 伞头被 include / HC006 include 顺序（22 篇 §1 契约）；"
             "退出码 2 = 扫描面为空或找不到编译器",
        overrides={},
    ),
    Gate(
        name="numcheck",
        script="gates/numcheck.py",
        args=("--root", "."),
        required=True,
        note="G7 数值正确性（21 篇 §4）：静态覆盖面（新增数值函数必须登记进族表，"
             "否则逃过审计）+ oracle 交叉校验（双阈值判据）+ ULP 分档 + 收敛阶检验；"
             "退出码 2 = SKIPPED（无可测数值函数/无编译器/扫描面为空）。"
             "**★ 2026-10-23 由 required=false 翻转为 true（旧值 false）**："
             "原空洞原因是「族表待随各层实现更新」⇒ ⇒ 族表现已与已实现函数对齐"
             "（44 族 × 474 声明，**全表规划中 0**）⇒ ⇒ 翻转条件已满足 ⇒ "
             "实测主树 rc=0 ⇒ ⇒ 本门禁自此**阻断**收口。",
        overrides={},
    ),
    Gate(
        name="bitwise",
        script="gates/bitwise.py",
        args=("--root", "."),
        required=False,
        note="G8 一致性（03 篇 §6）：固定输入集探针（常量+定种子伪随机，位模式 "
             "memcpy→uint64→%016llx）对两个 -ffp-contract=off、不同优化级别的构型"
             "（-O1 vs -O3）逐字节 diff；-ffp-contract=on 构型仅作对照（FMA 因果链），"
             "不作合规判据；旗串落地自证（旗串+目标码必须真的不同，否则比对恒等=假绿）；"
             "基线 docs/BITWISE/<config>.txt 默认只读（缺失且未 --write ⇒ 3）；"
             "退出码 0/1/2/3。"
             "**当前 required=false（旧值 false，保持不变）**：原写「尚无已实现数值函数 ⇒ 空洞」"
             "**已过期**——2026-10-23 实测可探测候选 **42** 个（40 个 XmSpecial_* + "
             "XmVerify_RoundDown/Up）、基线已重拍（三份各 210 行）、只读复跑 rc=0 且零漂移；"
             "**未翻转为 true 的真实原因**：基线是**平台相关资产**（本次在 WSL / gcc 15 / "
             "x86_64 上重拍）⇒ 换编译器或换平台会漂 ⇒ ⇒ **翻转条件 = 基线按平台分文件 + "
             "CI 固定工具链版本 + 跨平台读数已验证一致**。"
             "★ **2026-10-25 修订（负责人；D-104 ②）**：**f32 档已进入测量面** ⇒ "
             "可探测候选 **42 ⇒ 60**（f64 **42** 不变 + f32 **18**；另 **2** 个 f32 入口"
             "形态不支持、**已列入清单**——**静默丢弃 20 ⇒ 0**）⇒ "
             "f32 的位串用 **8 位**十六进制、基线另存 `docs/BITWISE/f32-*.txt`（三份）"
             "⇒ **f32 基线缺失时判红**（rc=3）并注明「待重拍」⇒ ⇒ "
             "**这是有意为之**（消除静默丢弃的直接后果）⇒ **不得**为了让门禁此刻变绿"
             "而放弃 f32 测量面。",
        overrides={},
    ),
    # ── 后续批次预留（脚本未落地时跳过并报 SKIPPED，不进 --list）────────────
    Gate(
        name="ghostapi",
        script="gates/ghostapi.py",
        args=("--root", "."),
        required=True,
        note="G4 公共面幽灵 API（23 篇 §8 验收锚第 2 条）：公共头 extern \"C\" 内声明的每个"
             "公开自由函数必须在 src/ 有**定义**（按函数名 + 参数表匹配；调用/字符串/注释/"
             "宏/tests/ 出现都不算）——头声明了却无定义即调用即链接失败。分层：负债层"
             "（Core/Arith/Linalg/Special）新增幽灵即红；预留层（NumberTheory/Symbolic/"
             "Sparse/Optim/Numeric/Stats/Autodiff/Geometry/Platform/Verify/Gpu）由基线"
             "棘轮钉住、只许减不许增；另报 UNWIRED_NOREG（src/ 有定义但零调用点）。"
             "基线 tools/gates/ghostapi-baseline.txt **只读**（--emit-baseline 只打印不写）。"
             "退出码 0/1/2/3；扫描面为空 ⇒ 2。"
             "**交底**：作者用链接器符号表（nm）独立交叉验证过（130 vs 130 零差异）"
             "⇒ 「0 幽灵」是真结论，不是解析器假绿",
        overrides={},
    ),
    Gate(
        name="deadopts",
        script="gates/deadopts.py",
        args=("--root", "."),
        required=True,
        note="G9 死选项（公共头选项结构体里调用方填了却从未被消费的字段）："
             "类型定向绑定（形参或由它派生的局部副本，同名不同型不算）+ 读写分离"
             "（`o->x = v;` 是写不算消费）+ `(void)o;` 显式丢弃不算消费；"
             "MUTATOR/COND/ESCAPE/NESTED/PENDING_IMPL 五类不确定情形降级为告警（不判红）；"
             "四张台账 tools/gates/deadopts-{baseline,reserved,escape,param}.txt（键不依赖行号），"
             "**双登记 fail-closed**：预留豁免须台账登记 + 公共头 doc 自称『预留』，"
             "缺一即照红并单列 MISMATCH；退出码 0/1/2（2 绝不等于通过）。"
             "**当前 required=true**：L3 的死选项已接线或已按双登记转为预留，"
             "台账 tools/gates/deadopts-reserved.txt 已由负责人登记（XmLinalgOpts.pivotMode / "
             "XmLinalgOpts.reserved）⇒ 实测红 0 / 警 0",
        overrides={},
    ),
    Gate(
        name="buildgraph",
        script="gates/buildgraph.py",
        args=("--root", "."),
        required=True,
        note="G4 构建图（24 篇 §2 = 模块依赖面的范围唯一事实源）："
             "BG-DEP-1 依赖只向下（每条 CMake 边须 层号(依赖) ≤ 层号(自身)，"
             "横切层 Verify/Gpu 不参与判定——00 篇 §3.2「层号不表达其依赖次序」）；"
             "BG-DEP-2 CMake 边集与 24 篇 §2 依赖表**逐条一致**（少一条/多一条都报，"
             "§3 在册 allow 例外只豁免「多一条」）；BG-DEP-3 层号表每个模块"
             "**有且仅有一个**构建目标（缺失即「文档说 12 层、构建只做 11 层」）；"
             "BG-DEP-4 构建自称的层号须等于 tools/depscan.py 的 LAYERS[模块]；"
             "BG-REG **在盘 .cpp 必须逐个登记进本层册**（禁 glob 的反面：漏登记 ⇒ "
             "该实现永不编译 ⇒ 功能静默缺失）+ BG-REG-STALE 反向查陈旧登记；"
             "判据失效（表读不出/列不齐/层号表取不到）一律**判红**不静默放过；"
             "退出码 0/1/2/3。**required=true**：本门禁报的都是真缺陷，"
             "不是「跑不出结论」的空洞（2026-10-21 实测：它当场抓出了 D-23 的"
             "L5→L6 向上依赖残留与 L1 数论无构建目标两个真缺陷）",
        overrides={},
    ),
    Gate(
        name="installcheck",
        script="gates/installcheck.py",
        args=("--root", "."),
        required=True,
        note="G10 安装导出与下游可消费性（02 篇 M4-④ 的唯一判据）：把本仓装到临时"
             "前缀（cmake --install --prefix），再在临时目录里生成**独立下游消费"
             "工程**（tests/Install/ 的副本）走 find_package(XMath CONFIG REQUIRED)"
             "-> build -> run，三步全过才绿（跑的是真实可执行文件，不是查文件在不在）；"
             "静态复核另查五项：关键文件齐全、**源树公共头集合 vs 安装树公共头集合"
             "逐个比对**（少装一个公共头即红）、包配置是否被模板重复展开（占位符写进"
             "注释 ⇒ 装出来的包配置里宏重定义）、导出目标名 XMath::xmath_core 是否"
             "存在、版本文件与包配置是否一致；退出码 0/1/2/3（**未跑不等于通过**："
             "无 cmake 或无编译器 => 2 => required 门禁整体红）。"
             "**required=true**：M4-④ 至今无读数，本件是它唯一的机器判据——"
             "安装规则「写没写」不等于「下游能不能用」（2026-10-23 实测：首跑即抓出"
             "包配置模板被重复展开的真缺陷）",
        overrides={},
    ),
    Gate(
        name="asan",
        script="gates/asan_gate.py",
        args=("--root", "."),
        required=True,
        note="G2 消毒器（ASan/UBSan/TSan 三构型全绿 + 旗串落地自证）：从 git archive "
             "HEAD 的隔离副本构建三构型，逐构型核对旗串落地（编译条目带 "
             "-fsanitize= / 产物含消毒器运行时特征符号）+ 量具自检（阳性对照必须"
             "被抓到、阴性对照必须安静通过，缺一不可）+ ctest 日志零运行时特征串；"
             "退出码 0/1/2/3（**未跑 ≠ 通过**）。"
             "⚠ 2026-10-24 订正（V-3 复核：口径错）：原写「三构型端到端约 18 分钟」"
             "—— 实测三构型 configure+build+ctest 合计 1345.9 s ≈ 22.4 分钟；"
             "18 分钟实为 ctest 三段合计 1023.7 s ≈ 17.1 分钟 ⇒ 改为「ctest 三构型"
             "合计约 17 分钟；含配置与构建端到端约 22 分钟」。"
             "**2026-10-24 实测（HEAD=3505e97）**：address 构型**判红** —— ctest "
             "rc=8（5 个套件里 1 个红），日志报 `LeakSanitizer: detected memory "
             "leaks`（505355 字节 / 19778 次分配）⇒ **真实泄漏**，不是预登记占位桩 ⇒ "
             "已归因到三处根因（L2 Symbolic 的 IR 引用计数失衡、`XmI_RationalToInt` "
             "早退路径漏释放、L1 NumberTheory 测试的 3 处 BigInt 未释放）⇒ **修复后必须"
             "复跑本件确认转绿**；undefined / thread 两构型**全绿**。",
        overrides={},
    ),
    Gate(
        name="bench",
        script="gates/benchgate.py",
        args=("--root", ".",
              "--baseline", "docs/BENCH/current-bench.txt",
              "--threshold", "0.15",
              "--build-dir", "build/release",
              "--samples", "3",
              "--aggregate", "median"),
        required=False,
        note="G6 性能回归（18 篇 §1.2/§1.4/§4.2）：解析 xmath_bench 文本表"
             "（B-xx | suite | value | unit），单位统一换算 ns 后逐套件比**回退比例**"
             "（本次/基线-1），>15% 判红、5%–15% 告警、≤5% 通过、改善>10% 提示可更新基线；"
             "多采样取 min（best-of-N）；防作弊四条（基线独有套件告警不判红、新增套件只报告、"
             "基线耗时≤0 记 missing、单位/数值不可解析记 missing）+ 零可比判红；解析为空判红；"
             "基线默认 docs/BENCH/current-bench.txt **只读**，--update 只接受单次采样；"
             "退出码 0/1/2/3（**采样文件 / --input 输入 / 基线 缺失 ⇒ 2 = 未跑不等于通过**）。"
             "**CI 只调 verify.py --only bench，不得在 workflow 里写本脚本路径**"
             "（会触发清单唯一性检查判红）。"
             "**2026-11-15 R12 收口期订正（受审计变更，负责人裁定）**：本门禁**自带采样能力**"
             "（`--build-dir` ⇒ 门禁自己跑基准采样，见 `tools/gates/benchgate.py` 的自采样"
             "分支），而**登记命令此前没有用它** ⇒ 每次都落在「缺省发现路径下无 bench-*.txt」"
             "⇒ **恒为 rc=2 SKIPPED 的空洞**（26 篇 A-113 的空洞表 bench 行）⇒ 现把登记"
             "命令**改为自采样形态**：`--build-dir build/release --samples 3 --aggregate median`。"
             "**口径（先写口径，再写数字）**：① 构型取 **release**（CMake 预设自述「性能门禁"
             "唯一有效构型」）⇒ 与基线的 `build=Release/GNU` **同构型**；② 跨采样聚合取"
             "**median** ⇒ 与基线的「逐套件中位数」**同口径**（基线 = 12 次独立进程采样的中位数）；"
             "③ 采样**串行**执行（并发会互相抢核 ⇒ 读数互相污染）。"
             "**未改的**：阈值 `0.15` 与 `required=false` **均未动**（阈值是受审计变更，且"
             "不为转绿而放宽）。"
             "**当前 required=false（受审计的空洞登记）**：基线**已在库**"
             "（docs/BENCH/current-bench.txt，**110 个套件**；R12 收口期在 master 树用"
             "release 构型重拍）⇒ 门禁在**有 build/release 的机器上可真跑出读数**"
             "（R12 实测：110 项，红 0 / 告警 8 / 通过 102，rc=0）；但本机实测**同树两次独立"
             "采样的逐键相对极差 >15% 者 110/110**（最小 24.33% / 中位 37.83% / 最大 50.94%）"
             "⇒ **机器噪声本身已超 15% 阈值** ⇒ 本机只能作「漂移告警」不能作绝对闸门 ⇒ "
             "维持 required=false；"
             "翻转条件 = 在**负载可控**的机器上取得「同树两次采样极差 < 阈值」的证据，"
             "并把该机采样接进门禁（26 篇 A-113 / §2.3.1 空洞表 bench 行）",
        overrides={},
    ),
    Gate(
        name="covermatrix",
        script="gates/covermatrix.py",
        args=("--root", "."),
        required=True,
        note="G8 覆盖矩阵一致性（19 篇 ↔ 20 篇）：逐行比对两篇的「层 → 能力」"
             "结构区（19 篇 §1..§15 与 20 篇 §2），**状态不同步 / 任一侧缺行 / "
             "配对歧义 / 疑似非法状态符号 / 表块缺分隔行** 五者任一即红"
             "（★ 2026-10-24 R9-WP 整改：后两条为新增判据 —— 状态列写成非五态"
             "符号 ⇒ 该行从扫描面消失 ⇒ 双侧同时发生时门禁恒绿（假阴性）；"
             "表块缺分隔行 ⇒ GFM 里塌成段落 ⇒ 全仓无门禁可见）；"
             "**能力名的措辞差异不算缺行**（风格差异不是腐烂）"
             "⇒ 不做逐字统一。配对按优先级：提示表 → 归一化同名（剥 `**`、剥中英文"
             "括号内注释、压空白后逐字相等）→ 层内最大权二分匹配（相似度 = 前缀占比 / "
             "包含占比 / difflib / 公共前缀占比 四者取 max，阈值 0.50）；歧义判据用"
             "**全局口径**（禁止该配对后重解：总权重下降 ⇒ 唯一；不降 ⇒ 等权次优 ⇒ "
             "判歧义）—— ★ 不采用「局部次佳拉开 ≥ 0.08」（实测 L8「PRNG 族」局部贴近度"
             "差恰为 0.000 ⇒ 局部口径会永久红）。19 篇「门禁与工程资产」与 20 篇"
             "「缺口簇（C-01 …）」两个非层区段**不参与比对**"
             "（⚠ 2026-10-24 订正：原写「XMath 的四条超越点」—— 指认错区段；"
             "该区段是 4 行散文表、0 数据行，C-01..C-10 在「缺口簇」；门禁工具"
             "本身动态识别区段、输出正确，错的是这句 note）。退出码 0/1/2/3"
             "（**未跑 ≠ 通过**：文件缺失或扫描面为空 ⇒ 2；★ 用法错 ⇒ 3"
             "（argparse 的 SystemExit 在 main() 内部被捕获归一，--help ⇒ 0）；"
             "★ 本件自带 --selftest 判据自测（89 例），verify.py 逐件聚合跑它。"
             "**本件必须与它要守的数据同批入库** ⇒ 上线前 20 篇的状态列必须已同步。",
        overrides={},
    ),
    Gate(
        name="coverneg",
        script="gates/coverneg.py",
        args=("--root", "."),
        required=True,
        note="G8 公共入口负路径覆盖（28 篇 D-85）：公共 `XmStatus` 入口在 `tests/` "
             "语料里的**零覆盖**判红 + **灰项**只报。**层 1**：入口在 tests/ 全树"
             "**零出现**（整词标识符；注释与字符串已掩掉）⇒ 确定零断言锚 ⇒ **判红**"
             "（**单向可证** ⇒ 命中即真缺陷）。**层 2**：入口**出现过** ⇒ 定位其"
             "**调用点所在 TU** ⇒ 该 TU 内无**期望失败码的断言** ⇒ 列**灰项**，"
             "**只报不红**（灰项**不是缺陷数**，须逐条人工判读后才可定性）；"
             "**定位不到调用点** ⇒ **跳过**（保守，不判红）。公共入口集合取 "
             "`gates/ghostapi.py` 的导出面抽取器、状态码集合取 `gates/retvallist.py` "
             "的自动导出 ⇒ **不新增第三套解析口径**。自带 `--selftest` 的阳性 / 阴性 / "
             "保守三组对照（缺一即失败）+ `--negative-proof` **副本沙箱负向自证**"
             "（破坏 ⇒ 转红 ⇒ 复原 ⇒ 回绿）。退出码 0/1/2/3（**未跑 ≠ 通过**：扫描面为空 ⇒ 2）。"
             "★ **本条登记带 `--report-only`**（把**层 1 也降级为只报**）⇒ 门禁"
             "★ **2026-10-25 受审计变更（28 篇 D-99）**：**已翻为默认判红** —— "
             "去掉 `--report-only` ⇒ 层 1 零覆盖**开始阻断**。实测前置条件已满足："
             "层 1 零覆盖 **26 → 0 条**、层 2 灰项 **3 → 0 条**、已覆盖 **481（全量）**"
             "（29 条负路径补断言由 W-N4d / W-N4e / W-N4g 三路落地）⇒ ⇒ 本件"
             "**不再需要弱化参数**。★ 开关原名 `--strict` 因**字面（严格）与行为"
             "（只报不红）相反**已改名 `--report-only`（28 篇 D-92）**；**弱化能力"
             "保留在门禁侧**（必要时由负责人显式传 `--report-only` 应急）。",
        overrides={},
    ),
    Gate(
        name="nonl",
        script="gates/nonl.py",
        args=("--root", "."),
        required=True,
        note="G4 文本文件卫生（28 篇 D-86）：仓内**文本文件不得含裸控制字节**"
             "（NUL 及其它 C0 控制符，CR / LF / TAB 除外）。★ **为什么要这道门禁**："
             "裸 NUL 会让 `grep` / `ripgrep` 把整个文件判为 binary ⇒ **只输出 "
             "\"binary file matches\" 而不吐行** ⇒ ⇒ **任何以 grep 输出为判据的检查，"
             "在该文件上静默失效**（不是\"红\"，是\"根本没看到\"）。实测两例：① 28 篇的 "
             "D-81 因一处真 NUL 而对 ripgrep **整篇不可见** ⇒ 负责人一度误判「D-81 "
             "不存在」；② **同族复发** —— 26 篇的 A-149 行**本身就是「记录 28 篇那处裸 "
             "NUL」的那一行** ⇒ 写盘时把转义字面量写成了**真 NUL** ⇒ ⇒ **记录缺陷的那一行"
             "自己制造了同一个缺陷** ⇒ 26 篇再次隐身 ⇒ ⇒ 「一次性修复挡不住复发」被实测证实"
             " ⇒ 候选**升为真门禁**。★ **文本性判定用内容、不用扩展名**（「能否按 UTF-8 "
             "解码」⇒ **含真 NUL 的 UTF-8 文本仍然解码成功** ⇒ ⇒ **恰恰是要抓的那类文件"
             "不会因含 NUL 而被跳过** ⇒ 真二进制解码失败 ⇒ 自动跳过 ⇒ **零误报**）；另设"
             "**强制文本扩展名白名单**防「用非 UTF-8 编码伪装成二进制」绕过。"
             "自带 `--selftest` **五组对照**（阳性 / 阴性 / 保守 / 防伪装 / 扫描面）+ "
             "`--negative-proof` **副本沙箱负向自证**（注入真 NUL ⇒ 转红 ⇒ 复原 ⇒ 回绿）。"
             "退出码 0/1/2/3（**未跑 ≠ 通过**：扫描面为空 ⇒ 2）",
        overrides={},
    ),
)

# 预留批次的门禁脚本一律落在 tools/gates/ 子目录：XK 的 tools/ 扇出已顶到硬阈 12，
# 新增门禁必须另起子目录；XMath 从一开始就这么排，避免重蹈。
RESERVED_MARK = "后续批次"


def is_reserved(gate: Gate) -> bool:
    """该条目是否"后续批次"的预留位。"""
    return RESERVED_MARK in gate.note


def platform_key() -> str:
    """当前平台键（overrides 的索引）。"""
    return "windows" if sys.platform.startswith("win") else "posix"


def script_path(root: str, gate: Gate) -> str:
    """门禁脚本的仓内相对路径（正斜杠，平台无关）。"""
    return "%s/%s" % (TOOLS_DIR, gate.script.replace("\\", "/"))


def script_exists(root: str, gate: Gate) -> bool:
    """门禁脚本是否已落地（脚本路径相对 tools/）。"""
    return os.path.isfile(os.path.join(root, TOOLS_DIR,
                                       gate.script.replace("/", os.sep)))


def build_argv(gate: Gate, root: str) -> List[str]:
    """把一条清单条目解析成真正要执行的 argv（解释器 + 脚本 + 参数 + 平台覆盖）。"""
    argv = [sys.executable, script_path(root, gate)]
    argv.extend(gate.args)
    argv.extend(gate.overrides.get(platform_key(), ()))
    return argv


def quote(argv: Sequence[str]) -> str:
    """把 argv 显示成一行命令（Windows 用 list2cmdline，POSIX 用 shlex.join）。"""
    if os.name == "nt":
        return subprocess.list2cmdline(list(argv))
    try:
        import shlex
        return shlex.join(list(argv))
    except AttributeError:                      # Python 3.7 及更早
        return " ".join(argv)


def decode_line(raw: bytes) -> str:
    """子进程输出的解码阶梯。

    管道下子进程用**区域编码**写 stdout（本机 Windows 为 gbk），两种都可能遇到，
    故按 utf-8 -> 区域编码 -> gbk 逐个试，最后 replace 兜底：解码失败不该把门禁
    崩掉，崩掉的是"报告哪件红"这件事本身。
    """
    for enc in ("utf-8", locale.getpreferredencoding(False), "gbk"):
        if not enc:
            continue
        try:
            return raw.decode(enc)
        except (UnicodeDecodeError, LookupError):
            continue
    return raw.decode("utf-8", errors="replace")


def existing_gates(root: str) -> List[Gate]:
    """当前实际存在的门禁（脚本在盘上）。"""
    return [g for g in GATES if script_exists(root, g)]


def _strip_yaml_comment(line: str) -> str:
    """剥掉 YAML/shell 的注释，只留命令部分。

    规则：① 整行注释（首个非空白字符是 `#`）⇒ 返回空；② 行内注释 ⇒ 从**前有空白、
    后有非空白**的 `#` 处截断（`#` 紧跟非空白时视为字符串的一部分，不截断）。
    """
    s = line.strip()
    if not s or s.startswith("#"):
        return ""
    out = []
    for i, ch in enumerate(line):
        if ch == "#" and i > 0 and line[i - 1] in " \t" and (i + 1 >= len(line) or line[i + 1] not in " \t"):
            break
        out.append(ch)
    return "".join(out).strip()


def check_manifest_unique(root: str) -> Tuple[int, List[str]]:
    """前置检查：CI 工作流里不得再出现清单中任一件的脚本路径（防两份清单复活）。

    这是"漂移"本身的门禁：清单已经收进本文件，若 workflow 里又出现
    `tools/lint.py` 之类，说明有人把命令列表抄了回去（或新加了一道门禁却只改了
    CI）——那正是要当场判红的事，而不是等人从 CI 日志里发现。
    workflow 不存在时跳过（不是每个检出都有它），跳过要说出来而不是静默。

    ⚠ **只匹配命令，不匹配注释**（R2 修正）：注释里提到某脚本路径是正常的说明性
    文档行为；早期实现按整行子串匹配，导致**说明性注释自己把门禁判红**。
    """
    wf_dir = os.path.join(root, WORKFLOW_DIR.replace("/", os.sep))
    if not os.path.isdir(wf_dir):
        return 0, ["未找到 %s，跳过清单唯一性检查（不是每个检出都有它）" % WORKFLOW_DIR]
    hits: List[str] = []
    names = sorted(os.listdir(wf_dir))
    for name in names:
        if not name.endswith(WORKFLOW_EXTS):
            continue
        full = os.path.join(wf_dir, name)
        rel = "%s/%s" % (WORKFLOW_DIR, name)
        with open(full, "r", encoding="utf-8", errors="replace") as f:
            lines = f.read().split("\n")
        for i, line in enumerate(lines, 1):
            # ⚠ **只扫描命令，不扫注释**（R2 修正）：本检查的目的是"发现有人把门禁
            #   命令抄回 CI"，而**注释里提到某个脚本路径是正常的文档行为**
            #   （例如"该判据由 tools/plancheck.py 负责"）。早期实现按整行子串匹配，
            #   结果**说明性注释自己把门禁判红了**——一次"越查越堵"的自我阻塞。
            #   ⇒ 跳过整行注释，并剥掉行内注释后再匹配。
            code = _strip_yaml_comment(line)
            if not code:
                continue
            for gate in GATES:
                variants = (script_path(root, gate),
                            script_path(root, gate).replace("/", "\\"))
                if any(v in code for v in variants):
                    hits.append("  %s:%d: %s（门禁 %s）" % (rel, i, variants[0], gate.name))
    if hits:
        return 1, hits
    return 0, ["%s 未内嵌门禁命令（清单 %d 件只在本文件一处）"
               % (WORKFLOW_DIR, len(GATES))]


def list_lines(root: str, gates: Sequence[Gate]) -> List[str]:
    """`--list` 的机器可读行：格式 `[i/n] name required cmd`（CMake 正则依赖）。"""
    total = len(gates)
    out: List[str] = []
    for i, gate in enumerate(gates, 1):
        out.append("[%d/%d] %s %s %s"
                   % (i, total, gate.name,
                      "true" if gate.required else "false",
                      quote(build_argv(gate, root))))
    return out


def print_list(root: str) -> None:
    """打印清单全貌：已落地门禁逐件一行（契约格式）+ 预留清单单列。"""
    gates = existing_gates(root)
    reserved = [g for g in GATES if not script_exists(root, g)]
    print("门禁清单（唯一真值源 = %s/%s）：已落地 %d 件（required %d 件），"
          "后续批次预留 %d 件"
          % (TOOLS_DIR, os.path.basename(__file__), len(gates),
             len([g for g in gates if g.required]), len(reserved)))
    for line in list_lines(root, gates):
        print(line)
    if reserved:
        print("预留（后续批次，脚本未落地：不进 --list、不注册 ctest）：")
        for gate in reserved:
            print("RESERVED %s %s" % (gate.name, gate.note))
    print("解析: python=%s root=%s 平台=%s"
          % (sys.executable, os.path.abspath(root), platform_key()))


def run_gate(gate: Gate, root: str, index: int, total: int,
             tail: int = 20) -> Tuple[int, float, List[str]]:
    """跑一件门禁。返回 (退出码, 耗时秒, 尾部输出)。

    退出码原样取回，不做任何替换或回退：判定权在这一行的返回值上。
    """
    argv = build_argv(gate, root)
    print("[%d/%d] %s  %s" % (index, total, gate.name,
                              "required" if gate.required else "advisory"))
    print("  cmd: %s" % quote(argv))          # 自证：真正执行的就是这一行
    t0 = time.time()
    proc = subprocess.Popen(argv, cwd=root, stdin=subprocess.DEVNULL,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    out: List[str] = []
    while True:
        raw = proc.stdout.readline()
        if not raw:
            break
        out.append(decode_line(raw.rstrip(b"\r\n")))
    proc.stdout.close()
    rc = proc.wait()
    dt = time.time() - t0
    verdict = {0: "PASS", 1: "FAIL", 2: "SKIPPED", 3: "ERROR"}.get(rc, "FAIL")
    print("  exit=%d  %s  %s  输出 %d 行，用时 %.1fs"
          % (rc, verdict, gate.name, len(out), dt))
    for line in out[-max(tail, 1):]:
        print("  | %s" % line)
    return rc, dt, out


def probe_selftest(root: str, gate: Gate) -> Tuple[Optional[bool], int]:
    """机械探测某脚本是否真的暴露 `--selftest`。返回 (是否暴露, --help 的退出码)。

    **为什么用 `--help` 而不是数源码里出现了几次 `--selftest`**：源码文本匹配会被
    注释、文档字符串和 help 文案里的同名字样骗到（"提到过"不等于"有"）。
    `--help` 是 argparse 自己吐出来的清单，是定义而非提及。

    **探测失败（--help 非 0）按"保守的一侧"处理**：返回 (None, 非 0)，调用方把
    它记成判红而不是 SKIPPED——判据失效时的默认方向必须是不给赦免。
    """
    argv = [sys.executable, script_path(root, gate), "--help"]
    try:
        proc = subprocess.Popen(argv, cwd=root, stdin=subprocess.DEVNULL,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    except OSError as exc:
        return None, -1
    chunks: List[str] = []
    while True:
        raw = proc.stdout.readline()
        if not raw:
            break
        chunks.append(decode_line(raw.rstrip(b"\r\n")))
    proc.stdout.close()
    rc = proc.wait()
    if rc != 0:
        return None, rc
    return any("--selftest" in line for line in chunks), rc


def run_selftests(root: str, gates: Sequence[Gate], tail: int = 20) -> Tuple[int, int, int]:
    """判据自测聚合：逐件跑 `--selftest`。返回 (失败数, 通过数, 跳过数)。

    **参数继承而不是白手起一套**：argv = 门禁自己的命令行再追加 `--selftest`，
    故自测跑的是**门禁自己在 CI 里跑的那条命令行**加上自测开关。

    **`SKIPPED` 必须打出来，不许静默跳过**：一件门禁没有判据自测，是"这一族判据
    的错没人被抓住"，与"跑过了且全对"是两件事；混进同一行汇总里会让人把 7/7
    读成 14/14。

    遍历的是**本次实际要跑的那批**（`--only` 选出的子集），不是恒定的全部。
    """
    print("verify: -- 判据自测聚合 -- 逐件跑 GATES 里各脚本暴露的 `--selftest`"
          "（判据被改坏时这一节才会红；无此开关者明写 SKIPPED）")
    failed = 0
    n_pass = 0
    n_skip = 0
    total = len(gates)
    for i, gate in enumerate(gates, 1):
        head = "[S%d/%d] %s" % (i, total, gate.name)
        has, probe_rc = probe_selftest(root, gate)
        if has is None:
            print("%s  FAIL  探测失败：--help rc=%d，无法确定该脚本是否暴露 "
                  "--selftest（按保守的一侧判红，不按「没跑」赦免）" % (head, probe_rc))
            failed += 1
            continue
        if not has:
            print("%s  SKIPPED(无 --selftest)  -- 未跑，不是通过" % head)
            n_skip += 1
            continue
        argv = build_argv(gate, root) + ["--selftest"]
        print("%s  required" % head)
        print("  cmd: %s" % quote(argv))        # 自证：跑的就是这一行
        proc = subprocess.Popen(argv, cwd=root, stdin=subprocess.DEVNULL,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        out: List[str] = []
        while True:
            raw = proc.stdout.readline()
            if not raw:
                break
            out.append(decode_line(raw.rstrip(b"\r\n")))
        proc.stdout.close()
        rc = proc.wait()
        ok = (rc == 0)
        print("  exit=%d  %s  自测 %s  输出 %d 行"
              % (rc, "PASS" if ok else "FAIL", gate.name, len(out)))
        if ok:
            n_pass += 1
        else:
            failed += 1
        for line in out[-max(tail, 1):]:
            print("  | %s" % line)
    return failed, n_pass, n_skip


def selftest(root: str) -> int:
    """verify 自身的自测：清单的可核对性质（不执行任何门禁）。

    断言的是"清单与现实一致"这一类硬事实：名字唯一、已落地门禁的脚本确实存在、
    平台键合法、至少有一件 required 门禁、**--list 的输出格式仍符合契约**。
    这几条一旦破了，verify.py 会安静地少跑一件或多跑一件。
    """
    errs: List[str] = []
    seen: Dict[str, bool] = {}
    for gate in GATES:
        if gate.name in seen:
            errs.append("门禁名重复: %s" % gate.name)
        seen[gate.name] = True
        for plat in gate.overrides:
            if plat not in PLATFORMS:
                errs.append("门禁 %s 的平台键非法: %s（合法 %s）"
                            % (gate.name, plat, "/".join(PLATFORMS)))
        if not script_exists(root, gate) and not is_reserved(gate):
            errs.append("清单指向不存在的脚本: %s（门禁 %s）"
                        % (script_path(root, gate), gate.name))
        if is_reserved(gate) and script_exists(root, gate):
            errs.append("门禁 %s 标注「后续批次」但脚本已存在：应摘掉预留标记" % gate.name)
    if not any(g.required for g in GATES):
        errs.append("没有任何 required 门禁：整体退出码将永远为 0")
    # --list 契约：逐行匹配 `[i/n] name required cmd`
    import re
    contract = re.compile(r"^\[(\d+)/(\d+)\]\s+(\S+)\s+(true|false)\s+(.+)$")
    gates = existing_gates(root)
    for line in list_lines(root, gates):
        m = contract.match(line)
        if not m:
            errs.append("--list 输出行不符合契约 `[i/n] name required cmd`: %s" % line)
    # 预留门禁不得出现在 --list 里
    listed = set(contract.match(l).group(3) for l in list_lines(root, gates)
                 if contract.match(l))
    for gate in GATES:
        if not script_exists(root, gate) and gate.name in listed:
            errs.append("预留门禁 %s 出现在 --list 里（CMake 会注册不存在的测试）" % gate.name)
    print("verify selftest: 清单 %d 件（已落地 %d 件，后续批次预留 %d 件），自测 %s"
          % (len(GATES), len(gates), len(GATES) - len(gates),
             "FAILED" if errs else "OK"))
    for e in errs:
        print("ERROR: %s" % e)
    return 1 if errs else 0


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
        description="XMath 门禁编排器（GATES 表为唯一真值源）")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--list", action="store_true",
                    help="只打印门禁清单（格式 `[i/n] name required cmd`，被 CMake 依赖）")
    ap.add_argument("--only", action="append", default=[], metavar="NAME",
                    help="只跑指定门禁（可重复）；未给则跑全部已落地门禁")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑编排器自身的清单自测（不执行门禁）")
    args = ap.parse_args(list(argv) if argv is not None else None)

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        print("ERROR: 仓库根不存在: %s" % root)
        return 3

    if args.selftest:
        return selftest(root)

    if args.list:
        print_list(root)
        return 0

    gates = existing_gates(root)
    if args.only:
        wanted = set(args.only)
        known = set(g.name for g in GATES)
        unknown = sorted(wanted - known)
        if unknown:
            print("ERROR: 未知门禁名: %s（已知: %s）"
                  % ("、".join(unknown), "、".join(sorted(known))))
            return 3
        gates = [g for g in gates if g.name in wanted]
        if not gates:
            print("ERROR: --only 指定的门禁全部尚未落地（脚本不存在）: %s"
                  % "、".join(sorted(wanted)))
            return 3

    if not gates:
        print("verify SKIPPED: 没有可执行的门禁（清单内脚本均未落地）")
        print("           未跑不等于通过：本次什么门禁都没跑")
        return 2

    print("verify: 根目录 %s" % root)
    print("verify: 解释器 %s" % sys.executable)
    print("verify: -- 前置检查：清单唯一性（漂移本身的门禁）--")
    pre_rc, pre_msgs = check_manifest_unique(root)
    for m in pre_msgs:
        print("  %s" % m)
    if pre_rc != 0:
        print("verify FAILED: 门禁清单在 CI 工作流里被复制了一份"
              "（唯一真值源 = %s/%s）" % (TOOLS_DIR, os.path.basename(__file__)))
        return 1

    print("verify: -- 执行门禁（每件只调一次，判定权在那一次的退出码上）--")
    n_fail = 0
    n_skip = 0          # **required 门禁**的跳过 ⇒ 整体红
    n_hole = 0          # **非 required 门禁**的跳过 = 已登记的门禁空洞 ⇒ 不阻断，但必须报出
    n_pass = 0
    total = len(gates)
    for i, gate in enumerate(gates, 1):
        rc, _dt, _out = run_gate(gate, root, i, total)
        if rc == 0:
            n_pass += 1
        elif rc == 2:
            if gate.required:
                n_skip += 1
                print("  | 注意：门禁 %s 返回 2 = SKIPPED（跑不了/无扫描面）——"
                      "**未跑不等于通过**" % gate.name)
            else:
                n_hole += 1
                print("  | 空洞：门禁 %s 返回 2 = SKIPPED，且本门禁为 required=false"
                      "（**已登记的门禁空洞**，见 26 篇台账）——**未跑不等于通过**；"
                      "它不阻断本次提交，但**绝不被当作通过**，清偿条件见该门禁的 note"
                      % gate.name)
        else:
            n_fail += 1

    st_fail, st_pass, st_skip = run_selftests(root, gates)

    print("verify: 汇总：门禁 %d 件（通过 %d、红 %d、跳过 %d、空洞 %d）；"
          "判据自测 %d 件（通过 %d、红 %d、跳过 %d）"
          % (total, n_pass, n_fail, n_skip, n_hole,
             st_pass + st_fail + st_skip, st_pass, st_fail, st_skip))
    if n_fail or st_fail:
        print("verify FAILED: 门禁红 %d 件、判据自测红 %d 件" % (n_fail, st_fail))
        return 1
    if n_skip:
        print("verify FAILED: %d 件 **required 门禁**返回 SKIPPED(2)——"
              "**未跑不等于通过**，required 门禁跳过即整体红" % n_skip)
        return 1
    if n_hole:
        print("verify: 提醒：%d 件门禁处于**已登记的门禁空洞**（required=false）。"
              "它们未跑 ⇒ 不等于通过；清偿条件见各自 note 与 26 篇台账。" % n_hole)
    print("verify OK: 全部门禁通过，判据自测全过")
    return 0


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
