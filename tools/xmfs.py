#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/xmfs.py
模块:   门禁公共设施 / 抗 TOCTOU 文件访问基元
职责:   门禁读文件的唯一安全入口：读点缓存、消失文件记账、集合类判据的新集合
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
    **为什么要有它（TOCTOU 崩溃是已登记的潜伏盲区）**：门禁与并行组员同时跑在
    同一棵树上，组员删文件（合并、改名）会让"列目录 -> 读文件"之间的窗口里文件
    消失；未捕获的 FileNotFoundError 让门禁**崩掉**（进程死、退出码非 0、无任何
    报告）。上层看到的是"门禁红了"，却分不清是"判据失败"还是"工具崩了"——那是
    最坏的一类不可诊断失败。tools/lint.py 与 tools/gates/ghostapi.py 已先修好，
    本文件把同一套做法**上提为共享基元**，其余门禁统一走这里，不再各写一份。

    **只吞 FileNotFoundError**：权限、编码等其它 IO 错误**照旧抛出**。吞掉它们
    等于把"读不到"伪装成"读过了"，那比崩掉更坏（崩掉至少看得见）。

    **内容类判据与集合类判据必须分开处理**：内容类（"这个头缺 @brief"）的文件
    消失，意味着它**已经不存在**，因而不再可能违反关于自身内容的规则 -> 跳过是
    安全的，但**必须报出来**（否则"没查"与"通过"不可区分，01 篇 §9 第 5 条）；
    集合类（"每个源文件必须登记进层册"、"目录扇出"、"文档索引与实际文件一致"）
    的判据**就是文件集合本身** -> 消失的文件让集合变小 -> 必须把它从集合里
    **剔除**并按**新集合**重新判断，既不能当成"少一个文件所以更绿"（那是把判据
    放宽了），也不能留在集合里造假红（"该文件未登记"，可它已经不存在了）。
    本文件给这两件事各一个入口：`get`（内容类：返回 None 即跳过）与
    `existing_set`（集合类：按新集合过滤）。

    **不依赖仓内任何其它模块**：只用标准库。tools/gates/ghostapi.py 在模块级
    import depscan，而 depscan 绝不能 import ghostapi（会成环）-> 共享基元必须是
    依赖图的叶子，任何门禁都能安全 import 它。
依赖:   Python 3.8+（仅标准库 os/sys/typing）
导出:   读点：read_text（严格读）、read_text_or_none（抗 TOCTOU 读）
        缓存：XmSourceCache（读点缓存 + 消失台账 + 新集合过滤）
        提示：vanished_hint（消失文件的汇总提示）
不变量: 1) 只吞 FileNotFoundError，其它 IO 错误照旧抛出；
        2) 消失的文件**必被记账**，且能在汇总提示里看见（不许静默跳过）；
        3) 消失的文件**不进集合**（集合类判据按新集合判断）；
        4) 本模块不 import 仓内任何其它模块（依赖图叶子 -> 不会成环）。
线程:   单线程（离线工具）
变更:
    2026-10-21  rev1  初版（抗 TOCTOU 共享基元：读点缓存 + 消失台账 + 新集合过滤）。
==============================================================================*/
"""

import os
import sys
from typing import Callable, Dict, List, Optional, Sequence, Set, Tuple

# dont_write_bytecode：门禁跑完不该在仓里落下 __pycache__（构建产物不入源码树）。
sys.dont_write_bytecode = True

# 读文件的编码：坏字节按替换处理（门禁不因编码问题崩掉）。
XM_ENCODING = "utf-8"

# 汇总提示里最多列出几个消失文件名（超过则用"等"收尾，避免刷屏）。
XM_VANISHED_MAX_SHOWN = 5


def read_text(path: str) -> str:
    """读文件（UTF-8，坏字节替换）。门禁不因编码问题崩掉。

    **本函数不吞 FileNotFoundError**（严格读）。抗 TOCTOU 的读点用
    read_text_or_none 或 XmSourceCache.get ——"读不到"绝不能被伪装成"读过了"。
    """
    with open(path, "r", encoding=XM_ENCODING, errors="replace") as f:
        return f.read()


def read_text_or_none(path: str) -> Optional[str]:
    """读文件；文件**已消失**（FileNotFoundError）时返回 None。

    **只吞 FileNotFoundError**：权限、编码等其它 IO 错误照旧抛出。
    """
    try:
        return read_text(path)
    except FileNotFoundError:
        return None


def vanished_hint(files: Sequence[str], tool: str) -> str:
    """已消失文件的汇总提示（**不判红**：并行改动中的瞬时状态，不是代码缺陷）。

    为什么只提示不判红：文件被删是**别的组员**正在干活，不是本仓的代码缺陷；
    判红会让并行期噪声淹没真违规。但也**不能一声不响**——"没查"必须与"通过"
    区分得开（01 篇 §9 第 5 条：阴性结论也占一节）。
    """
    n = len(files)
    if not n:
        return ""
    names = sorted(files)
    shown = names[:XM_VANISHED_MAX_SHOWN]
    more = " 等" if n > len(shown) else ""
    return ("%s: 跳过 %d 个已消失的文件（列举与读取之间被并行删除；"
            "按未读处理，不判红）：%s%s"
            % (tool, n, "、".join(shown), more))


class XmSourceCache:
    """门禁的读点缓存 + 消失文件台账（抗 TOCTOU 的单一实现点）。

    为什么要有它：门禁与并行组员同时跑在同一棵树上，组员删文件（合并、改名）
    会让"列目录 -> 读文件"之间的窗口里文件消失 -> 未捕获的 FileNotFoundError ->
    **门禁崩掉**（退出码非 0、无任何报告）。上层看到的是"门禁红了"，却分不清是
    "判据失败"还是"工具崩了"——那是最坏的一类不可诊断失败。

    **只吞 FileNotFoundError**：权限、编码等其它 IO 错误照旧抛出——吞掉它们
    等于把"读不到"伪装成"读过了"，那比崩掉更坏（崩掉至少看得见）。

    顺带的好处：一个文件只读一次（此前每个文件被重复读 2~5 遍）。

    reader 参数是**低层读函数**（各门禁把自己的 read_text 传进来）：门禁自测
    靠替换自己的 read_text 来模拟"列举后、读取前被并行删除"，所以读点必须
    **在调用时**解析该函数，而不是在构造时把它绑死。
    """

    def __init__(self, tool: str,
                 reader: Optional[Callable[[str], str]] = None) -> None:
        self._tool = tool
        self._reader: Callable[[str], str] = reader if reader is not None else read_text
        self._text: Dict[str, Optional[str]] = {}
        self._vanished: Set[str] = set()

    # ── 读点（内容类判据的入口）────────────────────────────────────────────

    def get(self, rel: str, full: str) -> Optional[str]:
        """取源文本；文件已消失时返回 None（并记进台账）。

        返回 None 的含义是"这个文件已经不存在"：内容类判据据此跳过关于它自身
        的规则（它已不可能违反），但**必须**在汇总里报出来——否则"没查"与
        "通过"不可区分。
        """
        if full in self._text:
            return self._text[full]
        text: Optional[str]
        try:
            text = self._reader(full)
        except FileNotFoundError:
            self.note_vanished(rel)
            text = None
        self._text[full] = text
        return text

    # ── 台账 ───────────────────────────────────────────────────────────────

    def note_vanished(self, rel: str) -> None:
        """登记一个"列举时在、现在不在"的文件。"""
        self._vanished.add(rel)

    def vanished(self) -> Tuple[str, ...]:
        """已登记的消失文件（排序，保证输出确定性）。"""
        return tuple(sorted(self._vanished))

    def vanished_count(self) -> int:
        """已登记的消失文件数。"""
        return len(self._vanished)

    def hint(self) -> str:
        """汇总提示（没有消失文件时返回空串）。"""
        return vanished_hint(self.vanished(), self._tool)

    # ── 集合类判据：按新集合判断 ───────────────────────────────────────────

    def existing_set(self, pairs: Sequence[Tuple[str, str]]) -> List[Tuple[str, str]]:
        """把文件集合过滤成**仍存在**的那些（= 新集合）。

        为什么集合类判据必须走这里：集合类判据（"每个源文件必须登记进层册"、
        "目录扇出"、"文档索引与实际文件一致"）的判据**就是文件集合本身** ->
        消失的文件让集合变小 -> 必须按**新集合**重新判断。把它留在集合里会造出
        假红（"该文件未登记"——可它已经不存在了）；把它当成"少一个文件所以更绿"
        同样是错的（那正是"判据被放宽"这种失效）。

        读过的文件按缓存判定（读时已消失 -> 直接剔除）；没读过的用存在性探针
        （廉价的一次 stat）判定，探针发现不在 -> 记台账（它列举时是在的）。

        注意：探针判据只回答"在不在"，不回答"读不读得动"；权限问题在真正的
        读点照旧抛出，不会被这里悄悄放过。
        """
        out: List[Tuple[str, str]] = []
        for rel, full in pairs:
            if full in self._text:
                if self._text[full] is None:
                    continue                       # 读时已消失：不进新集合
                out.append((rel, full))
                continue
            if os.path.isfile(full):
                out.append((rel, full))
            else:
                self.note_vanished(rel)            # 列举时在、现在不在
        return out
