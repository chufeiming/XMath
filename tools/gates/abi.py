#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/abi.py
模块:   门禁 G5（ABI 快照冻结）
职责:   从 include/XMath/** 提取 ABI 契约快照，与按版本归档的基线逐条比对
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **为什么要有这道门禁**：公共头是 ABI 的唯一事实源（23 篇 §5）。枚举值、字段
   顺序与偏移、签名、编译期常量的位模式一旦漂移，宿主按旧头编译出来的调用方
   会在链接期或运行期炸掉，而库内测试全绿——**库内绿不等于 ABI 没破**。快照把
   "头长什么样"变成可逐字节 diff 的文本，任何契约变动都在门禁上立刻显形。

   **记什么、不记什么（23 篇 §5 的冻结范围）**：
     记：宏常量（记值）、枚举值（逐值钉死）、结构体字段名与顺序、
          字段偏移 + sizeof + alignof、alignas 与 #pragma pack 状态、
          函数签名（含参数类型与 noexcept）、constexpr 常量的精确位模式（十六进制）；
     不记：注释、实现细节。**注释不进快照**是为了让无关的文字改动不造成假失败。

   **为什么布局要记偏移与位模式**：只记字段名不记偏移，则"在中间插一个字段"这种
   破坏性变更在快照里完全看不见（字段名与顺序都没变）——门禁对它假绿。数学库还有
   SIMD 对齐要求（__m256d 需 32 字节对齐），对齐变了布局就变了。constexpr 记十进制
   文本也不够：同一个字面量在不同 libstdc++/MSVC 上可能 round-trip 出不同位。

   **退出码语义（四种结局互不混淆）**：
     0 通过 / 1 快照漂移 / 2 解析缺口或基线缺失 / 3 声明与定义签名不符。
   **默认只读**：不带 --write 绝不写任何文件（XK 曾发生"不带参数直接运行把历史
   快照覆盖掉"的事故）；基线路径从版本宏推导，不手写（XK 曾因硬写版本号，长期
   拿三个版本之前的快照做比对）。

   **抗 TOCTOU（rev2）**：门禁与并行组员同时跑在同一棵树上，组员删文件会让
   "列目录 -> 读文件"之间的窗口里文件消失 => 未捕获的 FileNotFoundError =>
   **门禁崩掉**（退出码非 0、无任何报告）。故读点统一走 tools/xmfs.py 的缓存
   （**只吞 FileNotFoundError**，权限/编码错误照旧抛出），消失的文件被记进
   台账并在汇总里报出来。**公共头集合与定义集合都是集合类判据**（快照本身就
   是"头集合"的函数），已消失的文件不进集合 ⇒ 快照按**新集合**重新生成。
依赖:   Python 3.8+（仅标准库 argparse/difflib/decimal/fractions/os/re/sys/tempfile）
        + 同仓 tools/xmfs.py（抗 TOCTOU 读点基元，只用标准库）
导出:   CLI：abi.py [--root <目录>] [--write] [--baseline <路径>] [--selftest]
不变量: 1) 默认只读：没有 --write 就绝不写任何文件；
        2) 解析不了的契约不丢：记缺口、stderr 报出、退出码 2；
        3) 同头文件集合 ⇒ 快照逐字节一致（各类别排序输出）；
        4) 注释与实现细节不进快照；
        5) 扫描面为空 ⇒ 退出码 2（没扫到不等于干净）；
        6) 基线路径从公共头的版本宏推导，不手写；
        7) 列举后文件消失 => 跳过该文件并计数，**不得崩**（其它 IO 错误照旧抛出）。
线程:   单线程（离线工具）
变更:
   2026-10-23  rev3  ★ 修「不透明句柄别名被静默丢弃」的判据缺陷：
                  `_parse_typedef` 原用「body 前 3 个 token 里有没有
                  struct/union/enum」判聚合定义 ⇒ 把 `typedef struct X* Y;`
                  （**不透明句柄别名**）误判成聚合定义 ⇒ 解析失败 ⇒ 别名丢失。
                  后果有二：① 公共结构体按值持有句柄的成员布局算不出 ⇒ 快照记
                  gap ⇒ 门禁自认「结论不可信」（实测命中 XmVarBinding）；② **全仓
                  的句柄别名（XmBigInt / XmRational / XmSymExpr / …）根本没进
                  [TYPEDEF] 段** ⇒ 这类公共类型的别名漂移对 ABI 门禁**完全不可见**
                  （实测基线 [TYPEDEF] 15 条里一条句柄别名都没有 ⇒ 修后 31 条）。
                  修法：判据改为「**有没有花括号**」；无花括号时只有基类型是
                  `struct X*` 才登记为别名（`typedef struct X;` 是前置声明 ⇒
                  不登记）。配套加判据自测 A15 + C1/C2/C3（自测 28 ⇒ 31 例）。
   2026-10-20  rev1  初版（阶段三：ABI 快照冻结与 G5 门禁）。
   2026-10-21  rev2  读点统一走 tools/xmfs.py（抗 TOCTOU：文件消失即跳过并
                  计数、不崩；头集合/定义集合按新集合判断）+ 端到端自测。
==============================================================================*/
"""

import argparse
import difflib
import os
import re
import struct
import sys
import tempfile
from decimal import Decimal
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

# dont_write_bytecode：门禁跑完不该在仓里落下 __pycache__（构建产物不入源码树）。
sys.dont_write_bytecode = True

# 共享的文件访问基元（读点缓存 + 消失文件台账）：只用标准库，是依赖图的叶子。
_HERE = os.path.dirname(os.path.abspath(__file__))
_TOOLS = os.path.dirname(_HERE)
if _TOOLS not in sys.path:
    sys.path.insert(0, _TOOLS)
import xmfs  # noqa: E402  (路径已就位)

# ── 退出码（四种结局互不混淆）──────────────────────────────────────────────
EXIT_OK = 0            # 通过
EXIT_DRIFT = 1         # 快照漂移
EXIT_GAP = 2           # 解析缺口 / 基线缺失 / 扫描面为空
EXIT_SIG = 3           # 声明与定义签名不符

# ── 路径约定 ───────────────────────────────────────────────────────────────
INC_REL = "include/XMath"
SRC_REL = "src"
TEST_REL = "tests"
ABI_DIR_REL = "docs/ABI"
VERSION_HEADER_REL = "include/XMath/XMath.h"

# ── 布局模型（静态模型，非编译器实测）──────────────────────────────────────
#  **为什么是模型而不是编译器实测值**：本门禁是静态分析，不跑编译；模型固定则
#  快照在所有机器上逐字节一致 ⇒ 可 diff。若用编译器实测值，同一份头在 GCC 与
#  MSVC 下会给出不同偏移与不同 long double 大小，快照立刻失去可比性。模型名写进
#  快照头：漂移时能分清"布局变了"还是"模型变了"。
LAYOUT_MODEL = "x86_64-sysv-lp64"

# 标量类型 → (sizeof, alignof)。键是规范化后的类型文本。
SCALARS: Dict[str, Tuple[int, int]] = {
    "void": (0, 1),
    "bool": (1, 1),
    "_Bool": (1, 1),
    "char": (1, 1),
    "signed char": (1, 1),
    "unsigned char": (1, 1),
    "char8_t": (1, 1),
    "short": (2, 2),
    "short int": (2, 2),
    "unsigned short": (2, 2),
    "unsigned short int": (2, 2),
    "int": (4, 4),
    "signed": (4, 4),
    "signed int": (4, 4),
    "unsigned": (4, 4),
    "unsigned int": (4, 4),
    "long": (8, 8),
    "long int": (8, 8),
    "unsigned long": (8, 8),
    "unsigned long int": (8, 8),
    "long long": (8, 8),
    "long long int": (8, 8),
    "unsigned long long": (8, 8),
    "unsigned long long int": (8, 8),
    "float": (4, 4),
    "double": (8, 8),
    "long double": (16, 16),
    "int8_t": (1, 1),
    "int16_t": (2, 2),
    "int32_t": (4, 4),
    "int64_t": (8, 8),
    "uint8_t": (1, 1),
    "uint16_t": (2, 2),
    "uint32_t": (4, 4),
    "uint64_t": (8, 8),
    "size_t": (8, 8),
    "ptrdiff_t": (8, 8),
    "intptr_t": (8, 8),
    "uintptr_t": (8, 8),
    "wchar_t": (4, 4),
    "char16_t": (2, 2),
    "char32_t": (4, 4),
    "__m128": (16, 16),
    "__m128d": (16, 16),
    "__m128i": (16, 16),
    "__m256": (32, 32),
    "__m256d": (32, 32),
    "__m256i": (32, 32),
    "__float128": (16, 16),
}

# 整数类型的位宽（constexpr 位模式补零与整型 cast 回绕用）。
INT_WIDTHS: Dict[str, int] = {
    "bool": 8, "_Bool": 8, "char": 8, "signed char": 8, "unsigned char": 8,
    "char8_t": 8, "short": 16, "unsigned short": 16, "int": 32, "unsigned": 32,
    "unsigned int": 32, "long": 64, "unsigned long": 64, "long long": 64,
    "unsigned long long": 64, "int8_t": 8, "int16_t": 16, "int32_t": 32,
    "int64_t": 64, "uint8_t": 8, "uint16_t": 16, "uint32_t": 32, "uint64_t": 64,
    "size_t": 64, "ptrdiff_t": 64, "intptr_t": 64, "uintptr_t": 64,
    "wchar_t": 32, "char16_t": 16, "char32_t": 32,
}

# 浮点格式：类型 → (精度 p, 指数偏置, 指数位宽, 格式名)
FLOAT_FORMATS: Dict[str, Tuple[int, int, int, str]] = {
    "float": (24, 127, 8, "binary32"),
    "double": (53, 1023, 11, "binary64"),
    "long double": (64, 16383, 15, "x87-extended"),
    "__float128": (113, 16383, 15, "binary128"),
}

# 标准库常量（IEEE-754 与 x87 的标准值；用精确有理数给出，避免十进制舍入）。
STANDARD_CONSTANTS: Dict[str, Fraction] = {
    "FLT_MANT_DIG": Fraction(23),
    "DBL_MANT_DIG": Fraction(53),
    "LDBL_MANT_DIG": Fraction(64),
    "FLT_DIG": Fraction(6),
    "DBL_DIG": Fraction(15),
    "LDBL_DIG": Fraction(18),
    "DECIMAL_DIG": Fraction(21),
    "FLT_RADIX": Fraction(2),
    "FLT_EPSILON": Fraction(1, 2 ** 23),
    "DBL_EPSILON": Fraction(1, 2 ** 52),
    "LDBL_EPSILON": Fraction(1, 2 ** 63),
    "FLT_MIN": Fraction(1, 2 ** 149),
    "DBL_MIN": Fraction(1, 2 ** 1074),
    "LDBL_MIN": Fraction(1, 2 ** 16382),
    "FLT_MAX": Fraction((2 ** 24 - 1), 2 ** 104),
    "DBL_MAX": Fraction((2 ** 53 - 1), 2 ** 971),
    "LDBL_MAX": Fraction((2 ** 64 - 1), 2 ** 16364),
    "FLT_MIN_EXP": Fraction(-125),
    "DBL_MIN_EXP": Fraction(-1021),
    "LDBL_MIN_EXP": Fraction(-16381),
    "FLT_MAX_EXP": Fraction(128),
    "DBL_MAX_EXP": Fraction(1024),
    "LDBL_MAX_EXP": Fraction(16384),
    "FLT_MIN_10_EXP": Fraction(-37),
    "DBL_MIN_10_EXP": Fraction(-307),
    "LDBL_MIN_10_EXP": Fraction(-4931),
    "FLT_MAX_10_EXP": Fraction(38),
    "DBL_MAX_10_EXP": Fraction(308),
    "LDBL_MAX_10_EXP": Fraction(4932),
    "CHAR_BIT": Fraction(8),
    "SCHAR_MIN": Fraction(-128),
    "SCHAR_MAX": Fraction(127),
    "UCHAR_MAX": Fraction(255),
    "SHRT_MIN": Fraction(-32768),
    "SHRT_MAX": Fraction(32767),
    "USHRT_MAX": Fraction(65535),
    "INT_MIN": Fraction(-2147483648),
    "INT_MAX": Fraction(2147483647),
    "UINT_MAX": Fraction(4294967295),
    "LONG_MIN": Fraction(-(2 ** 63)),
    "LONG_MAX": Fraction((2 ** 63) - 1),
    "ULONG_MAX": Fraction((2 ** 64) - 1),
    "LLONG_MIN": Fraction(-(2 ** 63)),
    "LLONG_MAX": Fraction((2 ** 63) - 1),
    "ULLONG_MAX": Fraction((2 ** 64) - 1),
}

# 预处理模型：这些宏视为已定义，其余一律未定义（不含任何厂商宏）。
PREPROC_DEFINED: Dict[str, str] = {"__cplusplus": "202002L"}

# 类型关键字（判定"这个标识符是类型名还是形参名"）。
TYPE_KEYWORDS = set(SCALARS.keys()) | {
    "signed", "unsigned", "struct", "union", "enum", "class", "const",
    "volatile", "typename", "auto",
}

MAX_EXPAND_DEPTH = 24

SECTION_ORDER = ("MACRO", "ENUM", "TYPEDEF", "STRUCT", "LAYOUT", "FUNC",
                 "CONSTEXPR", "PACK")


# ═══════════════════════════════════════════════════════════════════════════
#  文本工具
# ═══════════════════════════════════════════════════════════════════════════
def flat(text: str) -> str:
    """空白归一（换行与对齐空格折叠为单空格）。"""
    return " ".join(text.split())


def blank_comments(text: str) -> str:
    """把注释替换成等长空格（保留换行与位置）。"""
    out = list(text)
    i, n = 0, len(text)
    while i < n:
        ch = text[i]
        nxt = text[i + 1] if i + 1 < n else ""
        if ch == "/" and nxt == "/":
            j = text.find("\n", i)
            j = n if j < 0 else j
            for k in range(i, j):
                out[k] = " "
            i = j
        elif ch == "/" and nxt == "*":
            j = text.find("*/", i + 2)
            j = n if j < 0 else j + 2
            for k in range(i, j):
                if out[k] != "\n":
                    out[k] = " "
            i = j
        else:
            i += 1
    return "".join(out)


def mask_code(text: str) -> str:
    """把注释与字符串/字符字面量的内容挖成空格但保留位置。"""
    out = list(text)
    i, n = 0, len(text)
    while i < n:
        ch = text[i]
        if ch == "/" and i + 1 < n and text[i + 1] == "/":
            j = text.find("\n", i)
            j = n if j < 0 else j
            for k in range(i, j):
                out[k] = " "
            i = j
        elif ch == "/" and i + 1 < n and text[i + 1] == "*":
            j = text.find("*/", i + 2)
            j = n if j < 0 else j + 2
            for k in range(i, j):
                if out[k] != "\n":
                    out[k] = " "
            i = j
        elif ch in "\"'":
            q = ch
            j = i + 1
            while j < n and text[j] != q:
                j += 2 if text[j] == "\\" else 1
            j = min(j + 1, n)
            # 只挖**内容**（range 不含闭引号）：连闭引号一起挖掉会留下一个
            # 未闭合的字符串，后面的分词器会把它一路吞到下一个引号为止
            # ——表现为"整个文件的定义都找不到了"。
            for k in range(i + 1, max(i + 1, j - 1)):
                if out[k] != "\n":
                    out[k] = " "
            i = j
        else:
            i += 1
    return "".join(out)


# ═══════════════════════════════════════════════════════════════════════════
#  词法
# ═══════════════════════════════════════════════════════════════════════════
TOK_NUM = 0
TOK_ID = 1
TOK_OP = 2
TOK_CHAR = 3
TOK_STR = 4

TOKEN_RE = re.compile(r"""
    (?P<ws>\s+)
  | (?P<fl>(?:\d+\.\d*|\.\d+)(?:[eE][+-]?\d+)?[fFlL]?)
  | (?P<fs>\d+[eE][+-]?\d+[fFlL]?)
  | (?P<hex>0[xX][0-9a-fA-F]+[uUlL]*)
  | (?P<bin>0[bB][01]+[uUlL]*)
  | (?P<oct>0[0-7]+[uUlL]*)
  | (?P<dec>\d+[uUlL]*)
  | (?P<id>[A-Za-z_]\w*)
  | (?P<chr>'(?:\\.|[^'\\])')
  | (?P<str>"(?:\\.|[^"\\])*")
  | (?P<op><<=|>>=|\.\.\.|<<|>>|<=|>=|==|!=|&&|\|\||\+\+|--|->|::|\+=|-=|\*=|/=|%=
         |&=|\|=|\^=|[-+*/%&|^~!<>=?:;,.()\[\]{}])
""", re.X)

_ESCAPES = {"n": 10, "t": 9, "r": 13, "0": 0, "\\": 92, "'": 39, '"': 34,
            "a": 7, "b": 8, "f": 12, "v": 11, "?": 63}


class Tok(object):
    """一个词法单元。"""

    __slots__ = ("kind", "text", "value", "suffix")

    def __init__(self, kind: int, text: str, value=None, suffix: str = "") -> None:
        self.kind = kind
        self.text = text
        self.value = value
        self.suffix = suffix

    def is_op(self, *ops: str) -> bool:
        return self.kind == TOK_OP and self.text in ops

    def is_id(self, *names: str) -> bool:
        return self.kind == TOK_ID and (not names or self.text in names)

    def __repr__(self) -> str:                       # pragma: no cover - 调试用
        return "Tok(%d,%r)" % (self.kind, self.text)


def _char_value(text: str) -> int:
    """字符字面量的值（只处理常见转义）。"""
    body = text[1:-1]
    if body.startswith("\\"):
        esc = body[1:]
        if len(esc) == 1 and esc[0] in _ESCAPES:
            return _ESCAPES[esc[0]]
        if esc and esc[0] == "x":
            try:
                return int(esc[1:], 16)
            except ValueError:
                return 0
        if esc and esc[0].isdigit():
            try:
                return int(esc, 8)
            except ValueError:
                return 0
        return 0
    return ord(body[0]) if body else 0


def tokenize(text: str) -> List[Tok]:
    """把文本切成 token 列表。"""
    out: List[Tok] = []
    i, n = 0, len(text)
    while i < n:
        m = TOKEN_RE.match(text, i)
        if not m:
            i += 1
            continue
        kind = m.lastgroup
        raw = m.group()
        if kind == "ws":
            i = m.end()
            continue
        if kind in ("fl", "fs"):
            body = raw.rstrip("fFlL")
            suffix = raw[len(body):]
            try:
                out.append(Tok(TOK_NUM, raw, float(body), suffix))
            except ValueError:
                out.append(Tok(TOK_NUM, raw, 0.0, suffix))
        elif kind == "hex":
            body = raw.rstrip("uUlL")
            out.append(Tok(TOK_NUM, raw, int(body, 16), raw[len(body):]))
        elif kind == "bin":
            body = raw.rstrip("uUlL")
            out.append(Tok(TOK_NUM, raw, int(body[2:], 2), raw[len(body):]))
        elif kind == "oct":
            body = raw.rstrip("uUlL")
            out.append(Tok(TOK_NUM, raw, int(body, 8), raw[len(body):]))
        elif kind == "dec":
            body = raw.rstrip("uUlL")
            out.append(Tok(TOK_NUM, raw, int(body, 10), raw[len(body):]))
        elif kind == "id":
            out.append(Tok(TOK_ID, raw))
        elif kind == "chr":
            out.append(Tok(TOK_CHAR, raw, _char_value(raw)))
        elif kind == "str":
            out.append(Tok(TOK_STR, raw))
        else:
            out.append(Tok(TOK_OP, raw))
        i = m.end()
    return out


def join_tokens(toks: Sequence[Tok]) -> str:
    """token 序列拼成可读文本（括号、逗号与指针星号不额外加空格）。"""
    out: List[str] = []
    prev: Optional[Tok] = None
    for tok in toks:
        if tok.is_op(")", ",", ";", "[", "]"):
            out.append(tok.text)
        elif tok.is_op("(", "*", "&"):
            out.append(tok.text)
        elif prev is not None and (prev.is_op("(", ",", "[")):
            out.append(tok.text)
        else:
            out.append(" " + tok.text)
        prev = tok
    return "".join(out).strip()


# ═══════════════════════════════════════════════════════════════════════════
#  表达式求值
# ═══════════════════════════════════════════════════════════════════════════
class Unknown(Exception):
    """表达式无法求值（标识符不认识、语法不支持等）。"""


class ExprParser(object):
    """C 常量表达式的递归下降求值器。

    **只求值**：整数常量表达式（含位运算、三目、cast）与浮点常量。求不出就抛
    Unknown，由调用方降级为"记展开形态"——**绝不猜**：猜错就是假红。
    """

    def __init__(self, toks: Sequence[Tok], resolve, resolve_type) -> None:
        self.toks = list(toks)
        self.pos = 0
        self.resolve = resolve
        self.resolve_type = resolve_type
        self.cast_type: Optional[str] = None

    # -- 取 token ---------------------------------------------------------
    def peek(self) -> Optional[Tok]:
        return self.toks[self.pos] if self.pos < len(self.toks) else None

    def next(self) -> Tok:
        tok = self.peek()
        if tok is None:
            raise Unknown("表达式提前结束")
        self.pos += 1
        return tok

    def accept_op(self, op: str) -> bool:
        tok = self.peek()
        if tok is not None and tok.is_op(op):
            self.pos += 1
            return True
        return False

    def expect_op(self, op: str) -> None:
        if not self.accept_op(op):
            raise Unknown("缺少 %s" % op)

    # -- 语法 -------------------------------------------------------------
    def parse(self):
        val = self.ternary()
        if self.pos != len(self.toks):
            raise Unknown("表达式尾部有多余记号")
        return val

    def ternary(self):
        cond = self.logical_or()
        if self.accept_op("?"):
            a = self.ternary()
            self.expect_op(":")
            b = self.ternary()
            return a if cond else b
        return cond

    def logical_or(self):
        left = self.logical_and()
        while self.accept_op("||"):
            right = self.logical_and()
            left = 1 if (left or right) else 0
        return left

    def logical_and(self):
        left = self.bit_or()
        while self.accept_op("&&"):
            right = self.bit_or()
            left = 1 if (left and right) else 0
        return left

    def bit_or(self):
        left = self.bit_xor()
        while True:
            tok = self.peek()
            if tok is None or not tok.is_op("|"):
                return left
            self.pos += 1
            right = self.bit_xor()
            left = self._int_op(left, right, lambda a, b: a | b, "|")

    def bit_xor(self):
        left = self.bit_and()
        while True:
            tok = self.peek()
            if tok is None or not tok.is_op("^"):
                return left
            self.pos += 1
            right = self.bit_and()
            left = self._int_op(left, right, lambda a, b: a ^ b, "^")

    def bit_and(self):
        left = self.equality()
        while True:
            tok = self.peek()
            if tok is None or not tok.is_op("&"):
                return left
            self.pos += 1
            right = self.equality()
            left = self._int_op(left, right, lambda a, b: a & b, "&")

    def equality(self):
        left = self.relational()
        while True:
            tok = self.peek()
            if tok is None or not tok.is_op("==", "!="):
                return left
            op = tok.text
            self.pos += 1
            right = self.relational()
            left = 1 if (left == right) == (op == "==") else 0

    def relational(self):
        left = self.shift()
        while True:
            tok = self.peek()
            if tok is None or not tok.is_op("<", ">", "<=", ">="):
                return left
            op = tok.text
            self.pos += 1
            right = self.shift()
            if op == "<":
                left = 1 if left < right else 0
            elif op == ">":
                left = 1 if left > right else 0
            elif op == "<=":
                left = 1 if left <= right else 0
            else:
                left = 1 if left >= right else 0

    def shift(self):
        left = self.additive()
        while True:
            tok = self.peek()
            if tok is None or not tok.is_op("<<", ">>"):
                return left
            op = tok.text
            self.pos += 1
            right = self.additive()
            if op == "<<":
                left = self._int_op(left, right, lambda a, b: a << b, "<<")
            else:
                left = self._int_op(left, right, lambda a, b: a >> b, ">>")

    def additive(self):
        left = self.multiplicative()
        while True:
            tok = self.peek()
            if tok is None or not tok.is_op("+", "-"):
                return left
            op = tok.text
            self.pos += 1
            right = self.multiplicative()
            if op == "+":
                left = left + right
            else:
                left = left - right

    def multiplicative(self):
        left = self.unary()
        while True:
            tok = self.peek()
            if tok is None or not tok.is_op("*", "/", "%"):
                return left
            op = tok.text
            self.pos += 1
            right = self.unary()
            if op == "*":
                left = left * right
            elif op == "/":
                if isinstance(left, int) and isinstance(right, int):
                    if right == 0:
                        raise Unknown("整数除零")
                    left = int(left / right) if (left < 0) != (right < 0) \
                        else left // right
                else:
                    if right == 0:
                        raise Unknown("浮点除零")
                    left = float(left) / float(right)
            else:
                if not isinstance(left, int) or not isinstance(right, int):
                    raise Unknown("取模只支持整数")
                if right == 0:
                    raise Unknown("整数取模除零")
                q = int(left / right) if (left < 0) != (right < 0) else left // right
                left = left - q * right
        return left

    def unary(self):
        tok = self.peek()
        if tok is None:
            raise Unknown("表达式为空")
        if tok.is_op("+"):
            self.pos += 1
            return self.unary()
        if tok.is_op("-"):
            self.pos += 1
            return -self.unary()
        if tok.is_op("~"):
            self.pos += 1
            return ~self._as_int(self.unary())
        if tok.is_op("!"):
            self.pos += 1
            return 0 if self.unary() else 1
        if tok.is_op("("):
            save = self.pos
            if self.try_c_cast():
                val = self.unary()
                return self.apply_cast(val)
            self.pos = save
            self.expect_op("(")
            val = self.ternary()
            self.expect_op(")")
            return val
        return self.primary()

    def primary(self):
        tok = self.next()
        if tok.kind == TOK_NUM:
            if tok.suffix in ("f", "F"):
                return struct.unpack("<f", struct.pack("<f", tok.value))[0]
            return tok.value
        if tok.kind == TOK_CHAR:
            return tok.value
        if tok.kind == TOK_ID:
            if tok.text == "static_cast":
                return self.static_cast()
            return self.resolve(tok.text)
        raise Unknown("无法求值的记号 %s" % tok.text)

    def static_cast(self):
        self.expect_op("<")
        parts: List[str] = []
        while True:
            tok = self.peek()
            if tok is None:
                raise Unknown("static_cast 类型未闭合")
            if tok.is_op(">"):
                self.pos += 1
                break
            if tok.kind == TOK_ID or tok.is_op("*", "&", "::"):
                parts.append(tok.text)
                self.pos += 1
                continue
            raise Unknown("static_cast 类型含不支持的记号")
        self.expect_op("(")
        val = self.ternary()
        self.expect_op(")")
        self.cast_type = " ".join(parts)
        return self.apply_cast(val)

    def try_c_cast(self) -> bool:
        """尝试把 "( 类型 )" 认成 C 风格 cast；不是则原样返回 False。"""
        if not (self.peek() is not None and self.peek().is_op("(")):
            return False
        j = self.pos + 1
        parts: List[str] = []
        while j < len(self.toks):
            tok = self.toks[j]
            if tok.is_op(")"):
                break
            if tok.kind == TOK_ID or tok.is_op("*", "&", "::"):
                parts.append(tok.text)
                j += 1
                continue
            return False
        if not parts or j >= len(self.toks) or j + 1 >= len(self.toks):
            return False
        type_text = " ".join(parts)
        if not self.is_type_name(type_text):
            return False
        self.pos = j + 1
        self.cast_type = type_text
        return True

    def is_type_name(self, type_text: str) -> bool:
        parts = type_text.split()
        if not parts:
            return False
        if parts[0] in TYPE_KEYWORDS:
            return True
        try:
            self.resolve_type(parts[0])
        except Unknown:
            return False
        return True

    def apply_cast(self, val):
        type_text = self.cast_type or ""
        self.cast_type = None
        if not type_text:
            return val
        canon = self.resolve_type(type_text)
        if canon in INT_WIDTHS and isinstance(val, int):
            width = INT_WIDTHS[canon]
            val &= (1 << width) - 1
            if val >= (1 << (width - 1)) and not canon.startswith("u") \
                    and canon not in ("bool", "_Bool", "size_t", "uintptr_t"):
                val -= (1 << width)
        return val

    @staticmethod
    def _as_int(val) -> int:
        if isinstance(val, int):
            return val
        raise Unknown("该运算只支持整数")

    @staticmethod
    def _int_op(left, right, fn, opname):
        if not isinstance(left, int) or not isinstance(right, int):
            raise Unknown("运算 %s 只支持整数" % opname)
        return fn(left, right)


def eval_expression(text: str, resolve, resolve_type) -> object:
    """求值一段常量表达式文本；求不出抛 Unknown。"""
    return ExprParser(tokenize(text), resolve, resolve_type).parse()


# ═══════════════════════════════════════════════════════════════════════════
#  宏：定义表与展开
# ═══════════════════════════════════════════════════════════════════════════
class MacroDef(object):
    """一条 #define。params 为 None 表示对象式宏，否则是形参名列表。"""

    __slots__ = ("name", "params", "body")

    def __init__(self, name: str, params: Optional[List[str]], body: str) -> None:
        self.name = name
        self.params = params
        self.body = body


RE_DEFINE = re.compile(r"^#\s*define\s+([A-Za-z_]\w*)(?:\(([^)]*)\))?\s*(.*)$")


def parse_define(rest: str) -> Optional[MacroDef]:
    """解析 `#define` 的右侧（名字 + 形参 + 体）。"""
    m = RE_DEFINE.match("#define " + rest.strip())
    if not m:
        return None
    name = m.group(1)
    params_raw = m.group(2)
    body = m.group(3).strip()
    if params_raw is None:
        return MacroDef(name, None, body)
    params = [p.strip() for p in params_raw.split(",") if p.strip()]
    return MacroDef(name, params, body)


def collect_args(toks: Sequence[Tok], open_idx: int
                 ) -> Optional[Tuple[List[List[Tok]], int]]:
    """从 '(' 处收集实参列表，返回 (实参 token 列表, 右括号之后的下标)。"""
    args: List[List[Tok]] = []
    cur: List[Tok] = []
    depth = 0
    i = open_idx
    while i < len(toks):
        tok = toks[i]
        if tok.is_op("(", "[", "{"):
            depth += 1
            if depth == 1:
                i += 1
                continue
        elif tok.is_op(")", "]", "}"):
            depth -= 1
            if depth == 0:
                args.append(cur)
                return (args, i + 1)
        elif tok.is_op(",") and depth == 1:
            args.append(cur)
            cur = []
            i += 1
            continue
        cur.append(tok)
        i += 1
    return None


def expand_macros(text: str, macros: Dict[str, MacroDef], depth: int = 0,
                  only_object_like: bool = False) -> str:
    """展开宏。

    only_object_like=True 时只展开对象式宏：记录"展开形态"时用这个模式，函数式
    宏保留为调用形态（把形参替成实参后形态不可读，且会丢调用关系）。
    """
    if depth > MAX_EXPAND_DEPTH:
        return text
    toks = tokenize(text)
    out: List[str] = []
    i = 0
    while i < len(toks):
        tok = toks[i]
        if tok.kind == TOK_ID and tok.text in macros:
            macro = macros[tok.text]
            if macro.params is None:
                out.append(expand_macros(macro.body, macros, depth + 1,
                                         only_object_like))
                i += 1
                continue
            if only_object_like:
                out.append(tok.text)
                i += 1
                continue
            nxt = toks[i + 1] if i + 1 < len(toks) else None
            if nxt is not None and nxt.is_op("("):
                got = collect_args(toks, i + 1)
                if got is not None:
                    args, end = got
                    body = substitute_params(macro.body, macro.params, args)
                    out.append(expand_macros(body, macros, depth + 1,
                                             only_object_like))
                    i = end
                    continue
        out.append(tok.text)
        i += 1
    return " ".join(out)


def substitute_params(body: str, params: Sequence[str],
                      args: Sequence[Sequence[Tok]]) -> str:
    """把宏体里的形参替成实参文本（token 级替换，不动字符串字面量）。"""
    pmap = {}
    for i, p in enumerate(params):
        if i < len(args):
            pmap[p] = " ".join(t.text for t in args[i])
    out: List[str] = []
    for tok in tokenize(body):
        if tok.kind == TOK_ID and tok.text in pmap:
            out.append(pmap[tok.text])
        else:
            out.append(tok.text)
    return " ".join(out)


# ═══════════════════════════════════════════════════════════════════════════
#  预处理模型：条件编译、宏表、#pragma pack
# ═══════════════════════════════════════════════════════════════════════════
RE_IF = re.compile(r"^#\s*(ifdef|ifndef|if|elif|else|endif)\b\s*(.*)$")
RE_PRAGMA_PACK = re.compile(r"^#\s*pragma\s+pack\s*\((.*)\)\s*$")


def logical_lines(text: str) -> List[Tuple[int, str]]:
    """把带续行（反斜杠）的文本切成逻辑行，返回 (起始行号, 行文本)。"""
    out: List[Tuple[int, str]] = []
    raw = text.split("\n")
    i = 0
    while i < len(raw):
        start = i + 1
        buf = raw[i].rstrip()
        while buf.endswith("\\") and i + 1 < len(raw):
            buf = buf[:-1] + " " + raw[i + 1].strip()
            i += 1
        out.append((start, buf))
        i += 1
    return out


def is_defined(name: str, macros: Dict[str, MacroDef]) -> bool:
    """该标识符在预处理模型下是否已定义（宏表 + 内建宏）。"""
    return name in macros or name in PREPROC_DEFINED


def eval_condition(text: str, macros: Dict[str, MacroDef]) -> bool:
    """求值 `#if` 条件（未知标识符按 0 处理，与 C 预处理一致）。"""
    expr = re.sub(r"defined\s*\(\s*([A-Za-z_]\w*)\s*\)",
                  lambda m: "1" if is_defined(m.group(1), macros) else "0", text)
    expr = re.sub(r"defined\s+([A-Za-z_]\w*)",
                  lambda m: "1" if is_defined(m.group(1), macros) else "0", expr)

    def resolve(name: str):
        if name in macros:
            macro = macros[name]
            if macro.params is None:
                try:
                    return eval_expression(macro.body, resolve, lambda t: t)
                except Unknown:
                    return 0
            return 0
        if name in PREPROC_DEFINED:
            try:
                return int(PREPROC_DEFINED[name])
            except ValueError:
                return 1
        return 0

    try:
        return bool(eval_expression(expr, resolve, lambda t: t))
    except Unknown:
        return False


class PreprocResult(object):
    """一个头文件预处理后的产物。"""

    __slots__ = ("lines", "macros", "pack_events", "gaps")

    def __init__(self) -> None:
        self.lines: List[Tuple[int, str]] = []        # (原始行号, 文本)
        self.macros: Dict[str, MacroDef] = {}
        self.pack_events: List[Tuple[int, str]] = []  # (原始行号, 指令文本)
        self.gaps: List[str] = []


def preprocess(text: str, rel: str) -> PreprocResult:
    """跑一遍"够用"的预处理：条件分支、宏表、#pragma pack。"""
    res = PreprocResult()
    stack: List[List[bool]] = []      # [当前是否激活, 已取到真分支, 见过 else]
    for lineno, line in logical_lines(blank_comments(text)):
        stripped = line.strip()
        active = stack[-1][0] if stack else True
        if stripped.startswith("#"):
            m = RE_IF.match(stripped)
            if m:
                kind = m.group(1)
                arg = m.group(2).strip()
                if kind in ("if", "ifdef", "ifndef"):
                    parent = stack[-1][0] if stack else True
                    if kind == "if":
                        val = parent and eval_condition(arg, res.macros)
                    elif kind == "ifdef":
                        val = parent and is_defined(arg, res.macros)
                    else:
                        val = parent and (not is_defined(arg, res.macros))
                    stack.append([val, val, False])
                elif kind == "elif":
                    if not stack:
                        res.gaps.append("%s:%d: #elif 无配对的 #if" % (rel, lineno))
                        continue
                    frame = stack[-1]
                    parent = stack[-2][0] if len(stack) > 1 else True
                    val = parent and (not frame[1]) and eval_condition(arg, res.macros)
                    frame[0] = val
                    frame[1] = frame[1] or val
                elif kind == "else":
                    if not stack:
                        res.gaps.append("%s:%d: #else 无配对的 #if" % (rel, lineno))
                        continue
                    frame = stack[-1]
                    parent = stack[-2][0] if len(stack) > 1 else True
                    val = parent and (not frame[1])
                    frame[0] = val
                    frame[1] = True
                else:                                   # endif
                    if not stack:
                        res.gaps.append("%s:%d: #endif 无配对的 #if" % (rel, lineno))
                        continue
                    stack.pop()
                continue
            pm = RE_PRAGMA_PACK.match(stripped)
            if pm:
                if active:
                    res.pack_events.append((lineno, stripped))
                continue
            if stripped.startswith("#define"):
                if active:
                    macro = parse_define(stripped[len("#define"):])
                    if macro is not None:
                        res.macros[macro.name] = macro
                continue
            if stripped.startswith("#undef"):
                if active:
                    res.macros.pop(stripped[len("#undef"):].strip(), None)
                continue
            continue
        res.lines.append((lineno, line if active else ""))
    if stack:
        res.gaps.append("%s: 条件编译指令未闭合（%d 层 #if 未 #endif）"
                        % (rel, len(stack)))
    return res


def pack_state_at(events: Sequence[Tuple[int, str]], line: int) -> int:
    """某一行处的 #pragma pack 状态（0 = 默认）。"""
    stack: List[int] = []
    cur = 0
    for lineno, text in events:
        if lineno > line:
            break
        args = text[text.find("(") + 1:text.rfind(")")].strip()
        parts = [p.strip() for p in args.split(",") if p.strip()]
        if not parts:
            cur = 0
            continue
        head = parts[0].lower()
        if head == "push":
            stack.append(cur)
            if len(parts) > 1:
                try:
                    cur = int(parts[1], 0)
                except ValueError:
                    pass
            continue
        if head == "pop":
            cur = stack.pop() if stack else 0
            continue
        try:
            cur = int(parts[0], 0)
        except ValueError:
            cur = 0
    return cur


# ═══════════════════════════════════════════════════════════════════════════
#  声明解析
# ═══════════════════════════════════════════════════════════════════════════
class Field(object):
    """结构体的一个字段。"""

    __slots__ = ("text", "type", "name", "count", "alignas", "bitfield")

    def __init__(self, text: str, type_text: str, name: str, count: int = 1,
                 alignas: int = 0, bitfield: bool = False) -> None:
        self.text = text
        self.type = type_text
        self.name = name
        self.count = count
        self.alignas = alignas
        self.bitfield = bitfield


class Aggregate(object):
    """结构体 / 联合 / 枚举的定义。"""

    __slots__ = ("kind", "name", "fields", "values", "alignas", "pack", "rel",
                 "line")

    def __init__(self, kind: str, name: str, rel: str, line: int) -> None:
        self.kind = kind
        self.name = name
        self.fields: List[Field] = []
        self.values: List[Tuple[str, str]] = []     # (枚举项, 值文本)
        self.alignas = 0
        self.pack = 0
        self.rel = rel
        self.line = line


class Decl(object):
    """一条函数声明或定义。"""

    __slots__ = ("name", "ret", "params", "noexcept", "linkage", "rel", "line",
                 "text", "is_def")

    def __init__(self, name: str, ret: str, params: List[str], noexcept: bool,
                 linkage: str, rel: str, line: int, text: str,
                 is_def: bool) -> None:
        self.name = name
        self.ret = ret
        self.params = params
        self.noexcept = noexcept
        self.linkage = linkage
        self.rel = rel
        self.line = line
        self.text = text
        self.is_def = is_def


class ConstDef(object):
    """一条 constexpr 常量。"""

    __slots__ = ("scope", "name", "type", "init")

    def __init__(self, scope: str, name: str, type_text: str, init: str) -> None:
        self.scope = scope
        self.name = name
        self.type = type_text
        self.init = init


RE_ALIGNAS_FIELD = re.compile(r"^alignas\s*\(\s*([0-9]+)\s*\)\s*")
RE_ARRAY_FIELD = re.compile(
    r"^(?P<pre>.*?)\b(?P<name>[A-Za-z_]\w*)\s*(?P<dims>(?:\[[^\]]*\])+)\s*$")
RE_PLAIN_FIELD = re.compile(r"^(?P<type>.*?)\b(?P<name>[A-Za-z_]\w*)\s*$")
# **成员初始化器**：`= <expr>` 形式（首字符非 `=` ⇒ 排除 `==`）与**纯花括号**形式
# （`XmStatsBitGenerator bitgen { }` ⇒ C++11 的 brace-initializer）。
# 两者都**不改变结构体布局** ⇒ 解析布局前剥掉（否则整条成员被记成"未建模"缺口）。
RE_FIELD_EQ_INIT = re.compile(r"^(?P<head>.*?)\s*=\s*(?P<init>[^=].*)$")
RE_FIELD_BRACE_INIT = re.compile(r"^(?P<head>.*?)\s*\{.*\}\s*$")
RE_FNPTR_FIELD = re.compile(
    r"^(?P<pre>.*?)\(\s*\*\s*(?P<name>[A-Za-z_]\w*)\s*\)\s*\((?P<args>.*)\)$")
RE_FNPTR_TYPEDEF = re.compile(
    r"^(?P<head>.*?)\(\s*\*\s*(?P<name>[A-Za-z_]\w*)\s*\)\s*\((?P<args>.*)\)$")


def split_top_level(toks: Sequence[Tok], sep: str) -> List[List[Tok]]:
    """按顶层分隔记号切分 token 序列（括号内的分隔不算）。"""
    out: List[List[Tok]] = []
    cur: List[Tok] = []
    depth = 0
    for tok in toks:
        if tok.is_op("(", "[", "{"):
            depth += 1
        elif tok.is_op(")", "]", "}"):
            depth -= 1
        if depth == 0 and tok.is_op(sep):
            out.append(cur)
            cur = []
            continue
        cur.append(tok)
    if cur:
        out.append(cur)
    return out


def match_brace(toks: Sequence[Tok], open_idx: int) -> int:
    """返回与 toks[open_idx] 处 '{' 配对的 '}' 下标；不配对返回 -1。"""
    depth = 0
    for i in range(open_idx, len(toks)):
        tok = toks[i]
        if tok.is_op("{"):
            depth += 1
        elif tok.is_op("}"):
            depth -= 1
            if depth == 0:
                return i
    return -1


def strip_alignas(toks: Sequence[Tok]) -> Tuple[List[Tok], int]:
    """去掉成员声明开头的 alignas(N)，返回 (剩余 token, N)。"""
    if not toks or not toks[0].is_id("alignas"):
        return list(toks), 0
    idx = 0
    depth = 0
    value = 0
    while idx < len(toks):
        tok = toks[idx]
        if tok.is_op("("):
            depth += 1
        elif tok.is_op(")"):
            depth -= 1
            idx += 1
            if depth == 0:
                break
            continue
        elif tok.kind == TOK_NUM and depth == 1:
            value = int(tok.value)
        idx += 1
    return list(toks[idx:]), value


def parse_field(decl: Sequence[Tok], where: str
                ) -> Tuple[Optional[Field], Optional[str]]:
    """把一条结构体成员声明解析成 Field；解析不了返回 (None, 缺口说明)。"""
    if not decl:
        return None, None
    if any(tok.is_op(":") for tok in decl):
        text = join_tokens(decl)
        return None, "%s: 位域成员未建模（位域布局与实现相关，模型不猜）：%s" \
            % (where, text)
    body, align = strip_alignas(decl)
    text = join_tokens(body)
    if not text:
        return None, None
    m = RE_FNPTR_FIELD.match(text)
    if m:
        return Field(text, "fnptr", m.group("name"), 1, align), None
    # **成员初始化器**（`= {}` / `= 0` / `= nullptr` / 纯花括号 `bitgen { }`）
    # **不改变布局** ⇒ 剥掉再解析；剥不动的（head 仍解析不了）⇒ 落回原始 text 报错
    # ⇒ 诊断信息里保留原声明。
    head = text
    m_eq = RE_FIELD_EQ_INIT.match(head)
    if m_eq:
        head = m_eq.group("head").strip()
    m_br = RE_FIELD_BRACE_INIT.match(head)
    if m_br:
        head = m_br.group("head").strip()
    m = RE_ARRAY_FIELD.match(head)
    if m:
        dims = re.findall(r"\[([^\]]*)\]", m.group("dims"))
        count = 1
        for dim in dims:
            dim = dim.strip()
            if not dim:
                continue
            try:
                count *= int(dim, 0)
            except ValueError:
                return None, "%s: 数组维度非常量，未建模：%s" % (where, text)
        return Field(text, m.group("pre").strip(), m.group("name"), count,
                     align), None
    m = RE_PLAIN_FIELD.match(head)
    if m:
        type_text = m.group("type").strip()
        if not type_text:
            return None, "%s: 成员声明无名类型，未建模：%s" % (where, text)
        return Field(text, type_text, m.group("name"), 1, align), None
    return None, "%s: 成员声明无法解析，未建模：%s" % (where, text)


def parse_aggregate(stmt: Sequence[Tok], rel: str, line: int,
                     gaps: List[str]) -> Optional[Aggregate]:
    """解析一条聚合定义（struct/union/enum）。"""
    idx = 0
    while idx < len(stmt) and not stmt[idx].is_id("struct", "union", "enum"):
        idx += 1
    if idx >= len(stmt):
        return None
    kind = stmt[idx].text
    idx += 1
    align = 0
    if idx < len(stmt) and stmt[idx].is_id("alignas"):
        rest, align = strip_alignas(stmt[idx:])
        stmt = stmt[:idx] + rest
        idx += 1
    tag = ""
    if idx < len(stmt) and stmt[idx].kind == TOK_ID:
        tag = stmt[idx].text
        idx += 1
    if idx >= len(stmt) or not stmt[idx].is_op("{"):
        return None                      # 只是类型引用（struct X 的用法）
    close = match_brace(stmt, idx)
    if close < 0:
        gaps.append("%s:%d: %s 定义的花括号不配对" % (rel, line, kind))
        return None
    body = stmt[idx + 1:close]
    alias = ""
    for tok in stmt[close + 1:]:
        if tok.kind == TOK_ID:
            alias = tok.text
        elif tok.is_op(";"):
            break
    name = alias or tag
    if not name:
        gaps.append("%s:%d: %s 定义无名（无法进快照）" % (rel, line, kind))
        return None
    agg = Aggregate(kind, name, rel, line)
    agg.alignas = align
    if kind == "enum":
        next_val = 0
        # 枚举项以**逗号**分隔（不是分号）；分号只在部分变体里出现，一并容忍。
        for item in split_top_level(body, ","):
            text = join_tokens(item)
            text = text.rstrip(";")
            if not text:
                continue
            if "=" in text:
                val_text = text.split("=", 1)[1].strip()
                name_part = text.split("=", 1)[0].strip()
            else:
                val_text = str(next_val)
                name_part = text
            pieces = name_part.split()
            if not pieces:
                gaps.append("%s:%d: 枚举项无名：%s" % (rel, line, text))
                continue
            agg.values.append((pieces[0], val_text))
            try:
                next_val = int(val_text, 0) + 1
            except ValueError:
                next_val += 1
        return agg
    for item in split_top_level(body, ";"):
        text = join_tokens(item)
        if not text:
            continue
        if text.rstrip(":") in ("public", "private", "protected"):
            continue
        field, gap = parse_field(item, "%s:%s" % (rel, name))
        if gap:
            gaps.append(gap)
        if field is not None:
            agg.fields.append(field)
    return agg


def normalize_param_type(text: str) -> str:
    """把形参声明归一成"类型"（去掉形参名、归一空白与指针写法）。"""
    text = flat(text)
    m = RE_FNPTR_TYPEDEF.match(text)
    if m:
        return "%s (*)(%s)" % (flat(m.group("head")), flat(m.group("args")))
    text = re.sub(r"\[[^\]]*\]", "", text)      # 数组形参等价于指针
    toks = text.split()
    if len(toks) > 1 and toks[-1] not in TYPE_KEYWORDS \
            and re.fullmatch(r"[A-Za-z_]\w*", toks[-1]):
        toks = toks[:-1]
    return " ".join(toks)


class HeaderParse(object):
    """一个公共头解析出来的全部实体。"""

    def __init__(self) -> None:
        self.macros: Dict[str, MacroDef] = {}
        self.aggregates: List[Aggregate] = []
        self.typedefs: List[Tuple[str, str]] = []      # (别名, 基类型文本)
        self.decls: List[Decl] = []
        self.consts: List[ConstDef] = []
        self.pack_events: List[Tuple[int, str]] = []
        self.templates = 0
        self.gaps: List[str] = []


def _take_statement(toks: Sequence[Tok], start: int) -> Tuple[List[Tok], int]:
    """取一条顶层声明。

    返回 (记号, 下一个下标)。函数**定义**在 '{' 前截断（函数体由调用方跳过）；
    聚合定义的 '{' 不截断（要连体一起吃）。
    """
    depth = 0
    saw_paren = False
    out: List[Tok] = []
    i = start
    while i < len(toks):
        tok = toks[i]
        if tok.is_op("(", "["):
            depth += 1
            saw_paren = True
        elif tok.is_op(")", "]"):
            depth -= 1
        elif tok.is_op("{"):
            if depth == 0 and saw_paren:
                return out, i
            depth += 1
        elif tok.is_op("}"):
            depth -= 1
            if depth < 0:
                return out, i
        elif tok.is_op(";") and depth == 0:
            out.append(tok)
            return out, i + 1
        out.append(tok)
        i += 1
    return out, i


def _parse_statement(stmt: Sequence[Tok], out: HeaderParse, rel: str,
                     in_extern_c: bool, line: int) -> None:
    """分类并登记一条声明。"""
    toks = list(stmt)
    while toks and toks[0].is_op(";"):
        toks = toks[1:]
    if not toks:
        return
    if toks[0].is_id("template"):
        out.templates += 1
        return
    if toks[0].is_id("static_assert") or toks[0].is_id("using"):
        return
    if toks[0].is_id("typedef"):
        _parse_typedef(toks, out, rel, line)
        return
    if any(tok.is_id("constexpr") for tok in toks[:3]):
        _parse_constexpr(toks, out, rel, line)
        return
    if any(tok.is_id("struct", "union", "enum") for tok in toks[:3]):
        agg = parse_aggregate(toks, rel, line, out.gaps)
        if agg is not None:
            out.aggregates.append(agg)
        return
    decl = _parse_function(toks, rel, line, in_extern_c)
    if decl is not None:
        out.decls.append(decl)


def _parse_statements(toks: Sequence[Tok], out: HeaderParse, rel: str,
                      in_extern_c: bool, line: int) -> None:
    """走一遍 token 序列，逐条取出声明并登记。"""
    i = 0
    while i < len(toks):
        tok = toks[i]
        if tok.is_op("{"):
            close = match_brace(toks, i)
            i = (close + 1) if close >= 0 else i + 1
            continue
        if tok.is_op("}"):
            i += 1
            continue
        if tok.is_id("extern") and i + 2 < len(toks) \
                and toks[i + 1].kind == TOK_STR \
                and toks[i + 1].text.strip('"') == "C" and toks[i + 2].is_op("{"):
            close = match_brace(toks, i + 2)
            if close < 0:
                out.gaps.append("%s: extern \"C\" 块的花括号不配对" % rel)
                return
            _parse_statements(toks[i + 3:close], out, rel, True, line)
            i = close + 1
            continue
        if tok.is_id("namespace"):
            j = i + 1
            while j < len(toks) and not toks[j].is_op("{", ";"):
                j += 1
            if j < len(toks) and toks[j].is_op("{"):
                close = match_brace(toks, j)
                i = (close + 1) if close >= 0 else j + 1
            else:
                i = j + 1
            continue
        stmt, nxt = _take_statement(toks, i)
        _parse_statement(stmt, out, rel, in_extern_c, line)
        i = nxt


def parse_header(text: str, rel: str) -> HeaderParse:
    """解析一个公共头的全部 ABI 相关实体。"""
    res = preprocess(text, rel)
    out = HeaderParse()
    out.macros = res.macros
    out.pack_events = res.pack_events
    out.gaps.extend(res.gaps)
    active = "\n".join(line for _n, line in res.lines)
    _parse_statements(tokenize(active), out, rel, False, 0)
    return out


def _parse_typedef(toks: Sequence[Tok], out: HeaderParse, rel: str,
                   line: int) -> None:
    """解析 typedef。"""
    body = list(toks)
    if body and body[-1].is_op(";"):
        body = body[:-1]
    if body and body[0].is_id("typedef"):
        body = body[1:]
    if not body:
        return
    if any(tok.is_id("struct", "union", "enum") for tok in body[:3]):
        # ★ **「有没有花括号」才是聚合定义与别名的真正判据**（2026-10-23 修）：
        #   `typedef struct X { ... } Y;`      ⇒ 聚合定义（走聚合分支）
        #   `typedef struct X;`                ⇒ **前置声明**（既不是聚合也不是别名）
        #   `typedef struct X* Y;`             ⇒ **指向不完整类型的句柄别名**
        # 原判据只看「body 前 3 个 token 里有没有 struct/union/enum」⇒ 把
        # `typedef struct X* Y;` **误判成聚合定义** ⇒ parse_aggregate 因无 `{`
        # 返回 None ⇒ **该别名被静默丢弃** ⇒ 后果有二：
        #   ① 公共结构体里**按值持有句柄**的成员（例：`XmVarBinding.value`）
        #      布局算不出 ⇒ 快照记 gap ⇒ 门禁自认「结论不可信」；
        #   ② **全仓的句柄别名（XmBigInt / XmRational / XmSymExpr / …）根本没进
        #      [TYPEDEF] 段** ⇒ 这些公共类型的别名漂移对 ABI 门禁**完全不可见**
        #      （实测：基线 [TYPEDEF] 15 条里**一条句柄别名都没有**）。
        if any(tok.is_op("{") for tok in body):
            agg = parse_aggregate(body, rel, line, out.gaps)
            if agg is not None:
                out.aggregates.append(agg)
            return
        # 无花括号：只有「基类型是指针」时才是一条**别名**（`struct X*`）；
        # `typedef struct X;`（前置声明）的基类型是裸的 `struct` ⇒ 不登记。
        ids = [tok for tok in body if tok.kind == TOK_ID]
        if len(ids) >= 2:
            alias_tok = ids[-1]
            alias_pos = len(body) - 1 - body[::-1].index(alias_tok)
            base = join_tokens(body[:alias_pos])
            if base.endswith("*"):
                out.typedefs.append((alias_tok.text, base))
        return
    text = join_tokens(body)
    m = RE_FNPTR_TYPEDEF.match(text)
    if m:
        alias = m.group("name")
        args = ", ".join(normalize_param_type(join_tokens(a))
                         for a in split_top_level(tokenize(m.group("args")), ",")
                         if a)
        base = "%s (*)(%s)" % (flat(m.group("head")), args)
        out.typedefs.append((alias, base))
        return
    ids = [tok for tok in body if tok.kind == TOK_ID]
    if not ids:
        return
    alias_tok = ids[-1]
    alias = alias_tok.text
    alias_pos = len(body) - 1 - body[::-1].index(alias_tok)
    base = join_tokens(body[:alias_pos])
    if not base:
        return
    out.typedefs.append((alias, base))


def _parse_constexpr(toks: Sequence[Tok], out: HeaderParse, rel: str,
                     line: int) -> None:
    """解析 constexpr 常量声明。"""
    body = list(toks)
    if body and body[-1].is_op(";"):
        body = body[:-1]
    idx = None
    for i, tok in enumerate(body):
        if tok.is_id("constexpr"):
            idx = i
            break
    if idx is None:
        return
    rest = body[idx + 1:]
    eq = None
    for i, tok in enumerate(rest):
        if tok.is_op("="):
            eq = i
            break
    if eq is None:
        return
    left = rest[:eq]
    ids = [tok for tok in left if tok.kind == TOK_ID]
    if not ids:
        return
    name_tok = ids[-1]
    name_pos = len(left) - 1 - left[::-1].index(name_tok)
    type_text = join_tokens(left[:name_pos])
    if not type_text:
        return
    init = join_tokens(rest[eq + 1:])
    out.consts.append(ConstDef("", name_tok.text, type_text, init))


def _parse_function(toks: Sequence[Tok], rel: str, line: int,
                    in_extern_c: bool) -> Optional[Decl]:
    """解析一条函数声明或定义（不是函数则返回 None）。"""
    body = list(toks)
    if body and body[-1].is_op(";"):
        body = body[:-1]
        is_def = False
    else:
        is_def = True
    if any(tok.is_op("=") for tok in body):
        return None                       # 变量定义
    open_idx = -1
    for i in range(len(body) - 1, -1, -1):
        if body[i].is_op("("):
            open_idx = i
            break
    if open_idx <= 0:
        return None
    depth = 0
    close_idx = -1
    for i in range(open_idx, len(body)):
        if body[i].is_op("("):
            depth += 1
        elif body[i].is_op(")"):
            depth -= 1
            if depth == 0:
                close_idx = i
                break
    if close_idx < 0:
        return None
    name_tok = body[open_idx - 1]
    if name_tok.kind != TOK_ID:
        return None
    head = list(body[:open_idx - 1])
    while head and head[0].is_id("inline", "static", "extern", "virtual",
                                 "constexpr", "friend"):
        head = head[1:]
    ret = join_tokens(head)
    if not ret:
        return None
    if ret.split()[0] in ("return", "else", "if", "while", "for", "do",
                          "goto", "switch", "case"):
        return None
    params_raw = join_tokens(body[open_idx + 1:close_idx])
    params: List[str] = []
    if params_raw and params_raw != "void":
        for part in split_top_level(tokenize(params_raw), ","):
            text = join_tokens(part)
            if text:
                params.append(text)
    tail = body[close_idx + 1:]
    noexcept = any(tok.is_id("noexcept") for tok in tail)
    inline = any(tok.is_id("inline") for tok in body)
    return Decl(name_tok.text, ret, params, noexcept,
                "c" if in_extern_c else "c++", rel, line,
                join_tokens(body), is_def or inline)


# ═══════════════════════════════════════════════════════════════════════════
#  布局计算（静态模型）
# ═══════════════════════════════════════════════════════════════════════════
class LayoutCtx(object):
    """布局计算的上下文：类型表 + 聚合定义表。"""

    def __init__(self) -> None:
        self.aliases: Dict[str, str] = {}
        self.aggs: Dict[str, Aggregate] = {}
        self.enums: set = set()


def canon_type(text: str) -> str:
    """去掉 const/volatile 与聚合关键字，得到可比对的类型文本。"""
    text = flat(text)
    text = re.sub(r"\b(const|volatile|restrict|__restrict)\b", "", text)
    text = re.sub(r"\b(struct|union|enum|class)\b", "", text)
    return flat(text)


def type_layout(type_text: str, ctx: LayoutCtx, depth: int = 0
                ) -> Tuple[Optional[int], Optional[int]]:
    """返回 (sizeof, alignof)；求不出返回 (None, None)。"""
    if depth > 12:
        return None, None
    canon = canon_type(type_text)
    if not canon:
        return None, None
    if canon == "fnptr" or canon.endswith("(*)"):
        return 8, 8
    if re.search(r"\(\*\)\s*\(.*\)$", canon):         # 函数指针类型
        return 8, 8
    if canon.endswith("*"):
        return 8, 8
    m = re.match(r"^(.*?)\s*\[\s*(\d*)\s*\]$", canon)
    if m:
        base_s, base_a = type_layout(m.group(1), ctx, depth + 1)
        if base_s is None:
            return None, None
        count = int(m.group(2)) if m.group(2) else 0
        return base_s * count, base_a
    if canon in SCALARS:
        return SCALARS[canon]
    if canon in ctx.enums:
        return 4, 4
    if canon in ctx.aliases:
        return type_layout(ctx.aliases[canon], ctx, depth + 1)
    if canon in ctx.aggs:
        agg = ctx.aggs[canon]
        if agg.kind == "enum":
            return 4, 4
        return compute_layout(agg, ctx, depth + 1)[:2]
    return None, None


def compute_layout(agg: Aggregate, ctx: LayoutCtx, depth: int = 0
                   ) -> Tuple[Optional[int], Optional[int], List[Optional[int]]]:
    """计算一个聚合的 (sizeof, alignof, 各字段偏移)。"""
    if depth > 8:
        return None, None, []
    offset = 0
    align = 1
    offsets: List[Optional[int]] = []
    for field in agg.fields:
        if field.bitfield:
            offsets.append(None)
            continue
        size, falign = type_layout(field.type, ctx, depth)
        if size is None or falign is None:
            offsets.append(None)
            continue
        if field.alignas:
            falign = max(falign, field.alignas)
        if agg.pack:
            falign = min(falign, agg.pack)
        offset = ((offset + falign - 1) // falign) * falign
        offsets.append(offset)
        offset += size * max(field.count, 0)
        align = max(align, falign)
    if agg.alignas:
        align = max(align, agg.alignas)
    total = ((offset + align - 1) // align) * align
    return total, align, offsets


# ═══════════════════════════════════════════════════════════════════════════
#  浮点位模式
# ═══════════════════════════════════════════════════════════════════════════
def _round_half_even(value: Fraction) -> int:
    """有理数的四舍六入五成双取整。"""
    floor = value.numerator // value.denominator
    rest = value - floor
    if rest < Fraction(1, 2):
        return floor
    if rest > Fraction(1, 2):
        return floor + 1
    return floor if floor % 2 == 0 else floor + 1


def _lt_pow2(num: int, den: int, k: int) -> bool:
    """num/den < 2^k ?（整数比较，避免浮点误差）。"""
    if k >= 0:
        return num < (den << k)
    return (num << (-k)) < den


def frac_to_binary(frac: Fraction, precision: int, bias: int, exp_bits: int
                    ) -> Tuple[int, int, int]:
    """把精确有理数转成 (符号, 偏置指数, 尾数整数)。

    精度 p = 有效位数（含隐含位）。先精确求出 E = floor(log2(|v|))，再按
    2^(p-1) <= |v| * 2^-(E-p+1) < 2^p 定位尾数，四舍六入五成双。
    """
    if frac == 0:
        return 0, 0, 0
    sign = 1 if frac < 0 else 0
    val = -frac if frac < 0 else frac
    num, den = val.numerator, val.denominator
    exp2 = num.bit_length() - den.bit_length()       # log2 的整数近似
    while _lt_pow2(num, den, exp2):                   # 校正到 floor(log2)
        exp2 -= 1
    while not _lt_pow2(num, den, exp2 + 1):
        exp2 += 1
    sig = _round_half_even(val * Fraction(2) ** (precision - 1 - exp2))
    if sig >= (1 << precision):                       # 进位
        sig >>= 1
        exp2 += 1
    biased = exp2 + bias
    if biased <= 0:                                   # 次正规数
        sig = _round_half_even(val * Fraction(2) ** (precision - 2 + bias))
        if sig == 0:
            return sign, 0, 0
        return sign, 0, sig
    if biased >= (1 << exp_bits):                     # 溢出 → 无穷大
        return sign, (1 << exp_bits) - 1, 0
    return sign, biased, sig


def format_bits(sign: int, biased: int, sig: int, fmt: str) -> str:
    """把 (符号, 偏置指数, 尾数) 格式化成十六进制位模式。"""
    if fmt == "binary32":
        raw = (sign << 31) | (biased << 23) | (sig & ((1 << 23) - 1))
        return "0x%08X" % raw
    if fmt == "binary64":
        raw = (sign << 63) | (biased << 52) | (sig & ((1 << 52) - 1))
        return "0x%016X" % raw
    if fmt == "x87-extended":
        raw = (sign << 79) | (biased << 64) | (sig & ((1 << 64) - 1))
        return "0x%020X" % raw
    if fmt == "binary128":
        raw = (sign << 127) | (biased << 112) | (sig & ((1 << 112) - 1))
        return "0x%032X" % raw
    return "0x?"


def literal_fraction(text: str) -> Optional[Fraction]:
    """把浮点字面量文本转成精确有理数；不是字面量返回 None。"""
    text = flat(text).rstrip("fFlL")
    if not text:
        return None
    try:
        if re.match(r"^0[xX][0-9a-fA-F]*\.?[0-9a-fA-F]*([pP][+-]?\d+)?$", text) \
                and "." in text:
            mant, _, exp = text.partition("p")
            exp_val = int(exp, 10) if exp else 0
            ip, _, fp = mant.partition(".")
            digits = (ip + fp).replace("0x", "").replace("0X", "")
            base = 16
            value = Fraction(int(digits, base) if digits else 0, base ** len(fp))
            return value * Fraction(2) ** exp_val
        if re.match(r"^\d+(\.\d*)?([eE][+-]?\d+)?$", text) \
                or re.match(r"^\.\d+([eE][+-]?\d+)?$", text):
            return Fraction(Decimal(text))
    except (ValueError, ArithmeticError, ZeroDivisionError):
        return None
    return None


def float_bits(value: Fraction, type_name: str) -> Optional[str]:
    """浮点值的精确位模式（十六进制）。"""
    fmt = FLOAT_FORMATS.get(type_name)
    if fmt is None:
        return None
    precision, bias, exp_bits, name = fmt
    sign, biased, sig = frac_to_binary(value, precision, bias, exp_bits)
    return format_bits(sign, biased, sig, name)


def double_bits(value: float) -> str:
    """double 的位模式（用于宏的浮点值）。"""
    return "0x%016X" % struct.unpack("<Q", struct.pack("<d", value))[0]


# ═══════════════════════════════════════════════════════════════════════════
#  快照构建
# ═══════════════════════════════════════════════════════════════════════════
class Snapshot(object):
    """一次扫描的结果。"""

    def __init__(self) -> None:
        self.groups: Dict[str, List[str]] = {}
        self.gaps: List[str] = []
        self.macros: Dict[str, MacroDef] = {}
        self.enum_values: Dict[str, int] = {}
        self.version = "0.0.0"
        self.headers: List[str] = []
        self.templates = 0
        self.parsed: List[Tuple[str, HeaderParse]] = []


def read_text(path: str) -> str:
    """严格读（UTF-8，坏字节替换）。门禁不因编码问题崩掉。

    抗 TOCTOU 的读点走 tools/xmfs.py 的 XmSourceCache.get（只吞
    FileNotFoundError）；本函数保留为**低层读**，自测靠替换它来模拟"列举后、
    读取前被并行删除"。
    """
    return xmfs.read_text(path)


def new_cache() -> xmfs.XmSourceCache:
    """本门禁的读点缓存（读点经 tools/xmfs.py 的统一安全入口）。"""
    return xmfs.XmSourceCache(tool="abi", reader=lambda path: read_text(path))


def read_headers(root: str, cache: Optional[xmfs.XmSourceCache] = None
                 ) -> List[Tuple[str, str]]:
    """收集 include/XMath 下的全部公共头，返回 (相对路径, 内容)。

    **集合类判据按新集合判断**：快照是"头集合"的函数，已消失的公共头不进集合
    （它已经不在那棵树里了）——快照按**新集合**重新生成，不是"少一个头所以
    更绿"，而是"新集合上的快照"。
    """
    if cache is None:
        cache = new_cache()
    inc = os.path.join(root, INC_REL.replace("/", os.sep))
    out: List[Tuple[str, str]] = []
    if not os.path.isdir(inc):
        return out
    for dirpath, dirs, files in os.walk(inc):
        dirs.sort()
        for name in sorted(files):
            if not name.endswith((".h", ".hpp", ".hh")):
                continue
            full = os.path.join(dirpath, name)
            rel = os.path.relpath(full, root).replace("\\", "/")
            text = cache.get(rel, full)
            if text is None:
                continue                        # 文件已消失：不进头集合
            out.append((rel, text))
    return out


def detect_version(root: str, headers: Sequence[Tuple[str, str]]) -> str:
    """从公共头的 XM_VERSION_* 宏推导版本（唯一事实源，路径不手写）。"""
    order = [h for h in headers if h[0] == VERSION_HEADER_REL]
    order += [h for h in headers if h[0] != VERSION_HEADER_REL]
    for _rel, text in order:
        vals = {}
        for key in ("MAJOR", "MINOR", "PATCH"):
            m = re.search(r"#\s*define\s+XM_VERSION_%s\s+(\d+)" % key, text)
            if not m:
                break
            vals[key] = m.group(1)
        else:
            return "%s.%s.%s" % (vals["MAJOR"], vals["MINOR"], vals["PATCH"])
    return "0.0.0"


def baseline_path(root: str, version: str) -> str:
    """基线文件路径（按版本归档，不就地覆盖）。"""
    return os.path.join(root, ABI_DIR_REL.replace("/", os.sep),
                        "XMath_%s-abi.txt" % version)


def param_template(macro: MacroDef, macros: Dict[str, MacroDef]) -> str:
    """函数式宏的展开模板：形参替成 ARG1..ARGn，嵌套对象式宏已展开。"""
    text = expand_macros(macro.body, macros, only_object_like=True)
    pmap = {}
    for i, p in enumerate(macro.params or []):
        pmap[p] = "ARG%d" % (i + 1)
    out: List[Tok] = []
    for tok in tokenize(text):
        if tok.kind == TOK_ID and tok.text in pmap:
            out.append(Tok(TOK_ID, pmap[tok.text]))
        else:
            out.append(tok)
    return join_tokens(out)


def eval_macro_value(macro: MacroDef, macros: Dict[str, MacroDef],
                     enum_values: Dict[str, int]) -> Tuple[Optional[object], str]:
    """求对象式宏的值。返回 (值, 展开形态)；求不出时值为 None。"""
    expanded = expand_macros(macro.body, macros)

    def resolve(name: str):
        if name in enum_values:
            return enum_values[name]
        if name in STANDARD_CONSTANTS:
            const = STANDARD_CONSTANTS[name]
            return int(const) if const.denominator == 1 else float(const)
        raise Unknown("未知标识符 %s" % name)

    try:
        return eval_expression(expanded, resolve, lambda t: t), expanded
    except Unknown:
        return None, expanded


def fold_constant(text: str, macros: Dict[str, MacroDef],
                   enum_values: Dict[str, int]) -> Optional[object]:
    """折叠一个常量表达式（用于非字面量的 constexpr 初值）。"""
    expanded = expand_macros(text, macros)

    def resolve(name: str):
        if name in enum_values:
            return enum_values[name]
        if name in STANDARD_CONSTANTS:
            const = STANDARD_CONSTANTS[name]
            return int(const) if const.denominator == 1 else float(const)
        raise Unknown("未知标识符 %s" % name)

    try:
        return eval_expression(expanded, resolve, lambda t: t)
    except Unknown:
        return None


def build_snapshot(root: str, cache: Optional[xmfs.XmSourceCache] = None) -> Snapshot:
    """扫描公共头，产出快照。"""
    if cache is None:
        cache = new_cache()
    snap = Snapshot()
    headers = read_headers(root, cache)
    snap.headers = [rel for rel, _ in headers]
    if not headers:
        snap.gaps.append("扫描面为空：%s 下没有任何公共头" % INC_REL)
        snap.version = detect_version(root, headers)
        return snap

    all_macros: Dict[str, MacroDef] = {}
    for rel, text in headers:
        hp = parse_header(text, rel)
        snap.parsed.append((rel, hp))
        snap.gaps.extend(hp.gaps)
        snap.templates += hp.templates
        for name, macro in hp.macros.items():
            all_macros.setdefault(name, macro)
    snap.macros = all_macros
    snap.version = detect_version(root, headers)

    # ── 枚举值（先算出来，宏求值要用）────────────────────────────────────
    enum_lines: List[str] = []
    enum_values: Dict[str, int] = {}
    for _rel, hp in snap.parsed:
        for agg in hp.aggregates:
            if agg.kind != "enum":
                continue
            for item, val_text in agg.values:
                value = _eval_int(val_text, all_macros, enum_values)
                if value is None:
                    enum_lines.append("%s.%s = %s" % (agg.name, item,
                                                      flat(val_text)))
                    continue
                enum_values[item] = value
                enum_lines.append("%s.%s = %d" % (agg.name, item, value))
    snap.enum_values = enum_values

    # ── 宏 ────────────────────────────────────────────────────────────────
    macro_lines: List[str] = []
    for name in sorted(all_macros):
        macro = all_macros[name]
        if name.endswith("_H") or name.endswith("_INCLUDED"):
            continue
        if macro.params is not None:
            macro_lines.append("%s(%s) = %s"
                               % (name, ", ".join(macro.params),
                                  flat(param_template(macro, all_macros))))
            continue
        value, form = eval_macro_value(macro, all_macros, enum_values)
        if value is None:
            macro_lines.append("%s = %s" % (name, flat(form)))
        elif isinstance(value, float):
            macro_lines.append("%s = %s (f64)" % (name, double_bits(value)))
        else:
            macro_lines.append("%s = %d" % (name, value))

    # ── typedef ───────────────────────────────────────────────────────────
    typedef_lines: List[str] = []
    for _rel, hp in snap.parsed:
        for alias, base in hp.typedefs:
            typedef_lines.append("%s = %s" % (alias, flat(base)))

    # ── 结构体与布局 ───────────────────────────────────────────────────────
    ctx = LayoutCtx()
    for _rel, hp in snap.parsed:
        for alias, base in hp.typedefs:
            ctx.aliases.setdefault(alias, base)
        for agg in hp.aggregates:
            ctx.aggs.setdefault(agg.name, agg)
            if agg.kind == "enum":
                ctx.enums.add(agg.name)

    struct_lines: List[str] = []
    layout_lines: List[str] = []
    for rel, hp in snap.parsed:
        for agg in hp.aggregates:
            if agg.kind == "enum":
                continue
            agg.pack = pack_state_at(hp.pack_events, agg.line)
            fields = " ; ".join(f.text for f in agg.fields)
            struct_lines.append("%s { %s }" % (agg.name, fields))
            total, align, offsets = compute_layout(agg, ctx)
            parts = ["offset(%s)=%s" % (f.name, "?" if off is None else off)
                     for f, off in zip(agg.fields, offsets)]
            layout_lines.append("%s alignof=%s sizeof=%s %s"
                                % (agg.name,
                                   "?" if align is None else align,
                                   "?" if total is None else total,
                                   " ".join(parts)))
            if total is None or align is None or any(o is None for o in offsets):
                snap.gaps.append(
                    "%s:%d: 结构体 %s 的布局未完全确定（模型 %s 覆盖不了某些成员）"
                    % (rel, agg.line, agg.name, LAYOUT_MODEL))

    # ── 函数签名 ──────────────────────────────────────────────────────────
    func_lines: List[str] = []
    for _rel, hp in snap.parsed:
        for decl in hp.decls:
            params = ", ".join(normalize_param_type(p) for p in decl.params)
            text = "%s %s(%s)" % (decl.ret, decl.name, params)
            if decl.noexcept:
                text += " noexcept"
            text += " [%s]" % decl.linkage
            func_lines.append(text)

    # ── constexpr 常量（精确位模式）────────────────────────────────────────
    const_lines: List[str] = []
    for rel, hp in snap.parsed:
        for const in hp.consts:
            canon = canon_type(const.type)
            frac = literal_fraction(const.init)
            if frac is not None:
                bits = float_bits(frac, canon)
                if bits is None:
                    snap.gaps.append("%s: constexpr 常量 %s 的类型 %s 无位模式定义"
                                     % (rel, const.name, canon))
                    continue
                const_lines.append("%s : %s = %s" % (const.name, canon, bits))
                continue
            value = fold_constant(const.init, all_macros, enum_values)
            if value is None:
                snap.gaps.append("%s: constexpr 常量 %s 的初值不是字面量，"
                                 "无法给出精确位模式：%s"
                                 % (rel, const.name, flat(const.init)))
                continue
            if isinstance(value, int):
                width = INT_WIDTHS.get(canon, 64)
                const_lines.append("%s : %s = 0x%0*X"
                                   % (const.name, canon, width // 4, value))
            else:
                const_lines.append("%s : %s = %s [folded]"
                                   % (const.name, canon, double_bits(value)))

    # ── #pragma pack ──────────────────────────────────────────────────────
    pack_lines: List[str] = []
    for rel, hp in snap.parsed:
        for _lineno, text in hp.pack_events:
            pack_lines.append("%s %s" % (rel, flat(text)))

    snap.groups = {
        "MACRO": sorted(set(macro_lines)),
        "ENUM": sorted(set(enum_lines)),
        "TYPEDEF": sorted(set(typedef_lines)),
        "STRUCT": sorted(set(struct_lines)),
        "LAYOUT": sorted(set(layout_lines)),
        "FUNC": sorted(set(func_lines)),
        "CONSTEXPR": sorted(set(const_lines)),
        "PACK": sorted(set(pack_lines)),
    }
    return snap


def _eval_int(text: str, macros: Dict[str, MacroDef],
              enum_values: Dict[str, int]) -> Optional[int]:
    """求一个整型常量表达式的值；求不出返回 None。"""
    try:
        return int(text, 0)
    except ValueError:
        pass

    def resolve(name: str):
        if name in enum_values:
            return enum_values[name]
        if name in STANDARD_CONSTANTS:
            const = STANDARD_CONSTANTS[name]
            return int(const) if const.denominator == 1 else float(const)
        raise Unknown("未知标识符 %s" % name)

    try:
        value = eval_expression(expand_macros(text, macros), resolve,
                                lambda t: t)
    except Unknown:
        return None
    return value if isinstance(value, int) else None


# ═══════════════════════════════════════════════════════════════════════════
#  渲染
# ═══════════════════════════════════════════════════════════════════════════
def render_snapshot(snap: Snapshot) -> str:
    """渲染快照文本（固定结构 + 排序 ⇒ 逐字节可 diff）。"""
    lines = [
        "XMath ABI SNAPSHOT",
        "version: %s" % snap.version,
        "generator: tools/gates/abi.py",
        "layout-model: %s" % LAYOUT_MODEL,
        "preproc-model: c++20, __cplusplus=defined, NDEBUG=undefined",
        "headers: %d" % len(snap.headers),
        "excluded-templates: %d" % snap.templates,
        "note: generated by tools/gates/abi.py; do not edit by hand",
        "",
    ]
    for kind in SECTION_ORDER:
        items = snap.groups.get(kind, [])
        lines.append("[%s] %d" % (kind, len(items)))
        lines.extend(items)
        lines.append("")
    return "\n".join(lines) + "\n"


# ═══════════════════════════════════════════════════════════════════════════
#  声明 ↔ 定义签名一致性
# ═══════════════════════════════════════════════════════════════════════════
def extern_c_spans(toks: Sequence[Tok]) -> List[Tuple[int, int]]:
    """找出所有 extern "C" { ... } 块的下标区间。"""
    spans: List[Tuple[int, int]] = []
    i = 0
    while i + 2 < len(toks):
        if toks[i].is_id("extern") and toks[i + 1].kind == TOK_STR \
                and toks[i + 1].text.strip('"') == "C" and toks[i + 2].is_op("{"):
            close = match_brace(toks, i + 2)
            if close >= 0:
                spans.append((i, close))
                i = close + 1
                continue
        i += 1
    return spans


def defs_from_text(text: str) -> List[Tuple[str, List[str]]]:
    """从实现源码文本里提取文件作用域的函数定义 → [(名字, 形参文本列表)]。"""
    toks = tokenize(mask_code(text))
    spans = extern_c_spans(toks)
    depth = 0
    depths: List[int] = []
    for tok in toks:
        depths.append(depth)
        if tok.is_op("{", "("):
            depth += 1
        elif tok.is_op("}", ")"):
            depth -= 1
    out: List[Tuple[str, List[str]]] = []
    for i, tok in enumerate(toks):
        if tok.kind != TOK_ID:
            continue
        if i + 1 >= len(toks) or not toks[i + 1].is_op("("):
            continue
        depth_here = 0
        close = -1
        for j in range(i + 1, len(toks)):
            if toks[j].is_op("("):
                depth_here += 1
            elif toks[j].is_op(")"):
                depth_here -= 1
                if depth_here == 0:
                    close = j
                    break
        if close < 0:
            continue
        k = close + 1
        while k < len(toks) and toks[k].is_id("const", "noexcept", "override",
                                              "final", "mutable"):
            k += 1
        if k >= len(toks) or not toks[k].is_op("{"):
            continue
        in_extern = any(a < i < b for a, b in spans)
        if not (depths[i] == 0 or (in_extern and depths[i] == 1)):
            continue
        params_raw = join_tokens(toks[i + 2:close])
        params: List[str] = []
        if params_raw and params_raw != "void":
            for part in split_top_level(tokenize(params_raw), ","):
                ptext = join_tokens(part)
                if ptext:
                    params.append(ptext)
        out.append((tok.text, params))
    return out


def collect_definitions(root: str, cache: Optional[xmfs.XmSourceCache] = None
                        ) -> Dict[str, List[Tuple[str, List[str]]]]:
    """扫描 src/ 与 tests/ 收集文件作用域函数定义。

    **形参在这里就归一成"类型"**（去掉形参名）：头里的声明与实现里的定义写法
    不同（头写 `int32_t* out`，实现写 `int32_t* out` 同名但也可能改名），两侧
    必须用同一把尺子量，否则每一条都会被误判成"类型不一致"。

    **集合类判据按新集合判断**：定义集合是快照的输入之一，已消失的实现文件
    不进集合（在**新集合**上该函数确实无定义 ⇒ 判"签名不符"，与重新列举后
    按新集合判断是同一结论）。
    """
    if cache is None:
        cache = new_cache()
    defs: Dict[str, List[Tuple[str, List[str]]]] = {}
    exts = (".cpp", ".c", ".cc", ".cxx", ".h", ".hpp")
    for base in (SRC_REL, TEST_REL):
        base_dir = os.path.join(root, base.replace("/", os.sep))
        if not os.path.isdir(base_dir):
            continue
        for dirpath, dirs, files in os.walk(base_dir):
            dirs[:] = sorted(d for d in dirs if d not in ("build", ".git"))
            for name in sorted(files):
                if not name.endswith(exts):
                    continue
                full = os.path.join(dirpath, name)
                rel = os.path.relpath(full, root).replace("\\", "/")
                text = cache.get(rel, full)
                if text is None:
                    continue                    # 文件已消失：不进定义集合
                for fname, params in defs_from_text(text):
                    types = [normalize_param_type(p) for p in params]
                    defs.setdefault(fname, []).append((rel, types))
    return defs


def canon_param_type(text: str, aliases: Dict[str, str],
                     drop_const: bool = False) -> str:
    """把形参类型归一（解 typedef 别名、折叠空白、按需丢 const）。"""
    s = flat(text)
    if drop_const:
        s = flat(re.sub(r"\bconst\b", "", s))
    stars = s.count("*")
    base = s.replace("*", "").strip()
    seen = set()
    while base in aliases and base not in seen:
        seen.add(base)
        base = flat(aliases[base].replace("*", ""))
    return base + "*" * stars


def check_signatures(root: str, parsed: Sequence[Tuple[str, HeaderParse]],
                     cache: Optional[xmfs.XmSourceCache] = None
                     ) -> Tuple[List[str], List[str], int, int, List[str]]:
    """声明 ↔ 定义签名一致性。

    分级：
      · 声明但全树无定义 ⇒ 跳过（幽灵 API 归 ghostapi 门禁，不重复报）；
      · 找不到形参个数一致的定义 ⇒ 硬失败（退出码 3）；
      · 个数一致但类型对不上 ⇒ 未决，只列清单不判红（别名/const 写法杂，猜错即假红）。

    返回 (硬失败, 未决, 已配对数, 声明总数, 有定义的公共 API 名单)。
    """
    if cache is None:
        cache = new_cache()
    aliases: Dict[str, str] = {}
    decls: Dict[str, List[Tuple[str, int, List[str]]]] = {}
    total = 0
    for rel, hp in parsed:
        for alias, base in hp.typedefs:
            aliases.setdefault(alias, base)
        for decl in hp.decls:
            if decl.linkage != "c":
                continue
            total += 1
            decls.setdefault(decl.name, []).append(
                (rel, len(decl.params),
                 [normalize_param_type(p) for p in decl.params]))
    defs = collect_definitions(root, cache)
    hard: List[str] = []
    undecided: List[str] = []
    paired = 0
    defined_names: List[str] = []
    for name in sorted(decls):
        entries = decls[name]
        if name not in defs:
            continue                            # 幽灵 API：不是本规则的领地
        defined_names.append(name)
        got = defs[name]
        arities = sorted({arity for _r, arity, _t in entries})
        if len(arities) > 1:
            # 重载集：只要有一个声明的元数能找到定义就算合法。
            if any(any(len(dt) == arity for _f, dt in got)
                   for _r, arity, _t in entries):
                paired += 1
                continue
            hard.append("%s：重载集（声明元数 %s）无任一成员有定义"
                        % (name, "/".join(str(a) for a in arities)))
            continue
        for rel, arity, types in entries:
            same = [(f, t) for f, t in got if len(t) == arity]
            if not same:
                where = ", ".join(sorted({"%s(%d参)" % (f, len(t))
                                         for f, t in got}))
                hard.append("%s：声明 %d 参（%s），全树无同元数的定义"
                            "（实现为 %s）" % (name, arity, rel, where))
                continue
            paired += 1
            strict = [canon_param_type(t, aliases) for t in types]
            if any([canon_param_type(x, aliases) for x in t] == strict
                   for _f, t in same):
                continue
            loose = [canon_param_type(t, aliases, drop_const=True) for t in types]
            if any([canon_param_type(x, aliases, drop_const=True) for x in t]
                   == loose for _f, t in same):
                undecided.append("%s（%s）：仅 const 限定不同" % (name, rel))
                continue
            undecided.append("%s（%s）：形参类型不一致（头 %s / 实现 %s）"
                             % (name, rel, types,
                                [t for _f, t in same][:2]))
    return hard, undecided, paired, total, defined_names


# ═══════════════════════════════════════════════════════════════════════════
#  门禁主流程
# ═══════════════════════════════════════════════════════════════════════════
def report_gaps(gaps: Sequence[str]) -> None:
    """解析缺口报到 stderr：看不见 = 不可信，不让"看不见"伪装成"无漂移"。"""
    print("ABI PARSE GAPS: %d 处契约无法完整入快照，门禁 G5 结论不可信："
          % len(gaps), file=sys.stderr)
    for gap in gaps:
        print("  %s" % gap, file=sys.stderr)


def report_signatures(hard: Sequence[str], undecided: Sequence[str],
                      paired: int, total: int) -> None:
    """签名一致性结论。未决一律列出：看不见与不存在一样不可信。"""
    print("ABI SIGNATURE GATE：核对 %d/%d 条公共头声明" % (paired, total))
    for item in hard:
        print("  ERROR: %s" % item)
    for item in undecided:
        print("  UNDECIDED: %s" % item)
    if hard:
        print("ABI SIGNATURE FAILED: %d 处声明/定义签名不一致"
              "（类型未决 %d 处，已列出未判红）" % (len(hard), len(undecided)))
    else:
        print("ABI SIGNATURE OK: 0 处签名不一致，类型未决 %d 处（已列出，未判红）"
              % len(undecided))


def defs_path_for(base_file: str) -> str:
    """定义集基线路径（与快照基线同版本、同目录）。"""
    if base_file.endswith("-abi.txt"):
        return base_file[:-len("-abi.txt")] + "-defs.txt"
    return base_file + ".defs"


def render_defs(version: str, names: Sequence[str]) -> str:
    """渲染定义集基线（已冻结的公共 API 名单）。

    **它只记"有定义的公共 API 名字"**：新增实现不会让这份基线过期（名单只增
    不减时不判红），因此骨架期并行落地实现不会带来假红；而**定义被删**会让名单
    里的名字消失 ⇒ 硬失败。这正是"删一个定义必须报签名不符"的落点。
    """
    lines = [
        "XMath ABI DEFINED SET",
        "version: %s" % version,
        "generator: tools/gates/abi.py",
        "count: %d" % len(names),
        "---",
    ]
    lines.extend(sorted(names))
    return "\n".join(lines) + "\n"


def load_defs(path: str, cache: Optional[xmfs.XmSourceCache] = None) -> List[str]:
    """读定义集基线（文件不存在时返回空列表）。

    **抗 TOCTOU**：基线在 isfile 检查之后被并行删掉时，与"文件不存在"同义 ⇒
    返回空列表（不崩）。
    """
    if cache is None:
        cache = new_cache()
    if not os.path.isfile(path):
        return []
    text = cache.get(os.path.basename(path), path)
    if text is None:
        return []
    out: List[str] = []
    for line in text.split("\n"):
        line = line.strip()
        if not line or line.startswith("#") or line.startswith("---"):
            continue
        if line.startswith(("XMath ", "version:", "generator:", "count:")):
            continue
        out.append(line)
    return out


def run_gate(root: str, write: bool = False, baseline: Optional[str] = None,
             quiet: bool = False,
             cache: Optional[xmfs.XmSourceCache] = None) -> int:
    """跑一次门禁，返回退出码。"""

    def say(*args: object) -> None:
        if not quiet:
            print(*args)

    if cache is None:
        cache = new_cache()
    root = os.path.abspath(root)
    headers = read_headers(root, cache)
    if not headers:
        say("abi SKIPPED: 未找到 %s，无扫描面" % INC_REL)
        say("          未跑不等于通过：本门禁当前什么都没检查")
        return EXIT_GAP

    snap = build_snapshot(root, cache)
    text_now = render_snapshot(snap)

    # 已消失文件的汇总提示（**在结论之前打**：读者先知道"哪些文件没查"，
    # 再看结论，才不会把"没查"误读成"通过"）。
    hint = cache.hint()
    if hint:
        say(hint)

    base_file = baseline or baseline_path(root, snap.version)
    base_rel = os.path.relpath(base_file, root).replace("\\", "/")
    defs_file = defs_path_for(base_file)
    defs_rel = os.path.relpath(defs_file, root).replace("\\", "/")
    have_base = os.path.isfile(base_file)
    drift = False

    hard, undecided, paired, total, defined_names = check_signatures(
        root, snap.parsed, cache)
    # 定义集基线对账：已冻结的公共 API 现在没有定义 ⇒ 硬失败（实现被删/改名）。
    for name in load_defs(defs_file, cache):
        if name not in defined_names:
            hard.append("%s：定义集基线里有它，现在全树无定义"
                        "（实现被删或改了名字？）" % name)

    if write:
        if snap.gaps:
            report_gaps(snap.gaps)
            say("abi FAILED: 存在解析缺口，拒绝写基线"
                "（基线会把缺口固化成'已冻结'）")
            return EXIT_GAP
        os.makedirs(os.path.dirname(base_file), exist_ok=True)
        with open(base_file, "w", encoding="utf-8", newline="\n") as f:
            f.write(text_now)
        with open(defs_file, "w", encoding="utf-8", newline="\n") as f:
            f.write(render_defs(snap.version, defined_names))
        say("abi: 已写基线 %s 与 %s" % (base_rel, defs_rel))
        for kind in SECTION_ORDER:
            say("  [%s] %d 条" % (kind, len(snap.groups.get(kind, []))))
        say("  有定义的公共 API %d 个，模板排除 %d 个，布局模型 %s"
            % (len(defined_names), snap.templates, LAYOUT_MODEL))
    else:
        if not have_base:
            say("abi: 基线缺失：%s 不存在" % base_rel)
            say("     版本 %s 由公共头的 XM_VERSION_* 宏推导；"
                "确认这是有意的版本推进后，用 --write 生成该版本的基线"
                % snap.version)
            say("     （不带 --write 绝不写文件：历史快照不会被无声覆盖）")
        else:
            # **抗 TOCTOU**：基线在 isfile 检查之后被并行删掉时，与"基线缺失"
            # 同义 ⇒ 按"基线缺失"处理（退出码 2），不得崩。
            text_base = cache.get(base_rel, base_file)
            if text_base is None:
                have_base = False
                say("abi: 基线缺失：%s 已消失（列举与读取之间被并行删除）" % base_rel)
                say("     未跑不等于通过：本门禁当前没有可比对的基线")
            elif text_base != text_now:
                drift = True
                say("abi DRIFT: 快照与基线不一致（%s）" % base_rel)
                if not quiet:
                    sys.stdout.write("".join(difflib.unified_diff(
                        text_base.splitlines(True), text_now.splitlines(True),
                        fromfile="基线 %s" % base_rel, tofile="当前")))
            else:
                say("abi OK: 快照与基线一致（%s）" % base_rel)

    if not quiet:
        report_signatures(hard, undecided, paired, total)
        if snap.gaps:
            report_gaps(snap.gaps)

    if hard:
        return EXIT_SIG
    if snap.gaps:
        return EXIT_GAP
    if drift:
        return EXIT_DRIFT
    if not have_base and not write:
        return EXIT_GAP
    return EXIT_OK


# ═══════════════════════════════════════════════════════════════════════════
#  判据自测
# ═══════════════════════════════════════════════════════════════════════════
VERSION_HDR = """#ifndef XMATH_CORE_VERSION_H
#define XMATH_CORE_VERSION_H
#define XM_VERSION_MAJOR 0
#define XM_VERSION_MINOR 1
#define XM_VERSION_PATCH 0
#endif
"""

BASE_HDR = """#ifndef XMATH_CORE_SAMPLE_H
#define XMATH_CORE_SAMPLE_H
#include "XMath/Core/Version.h"
#ifdef __cplusplus
extern "C" {
#endif
typedef enum XmSampleLevel {
    XM_SAMPLE_LOW  = 0,
    XM_SAMPLE_HIGH = 1
} XmSampleLevel;

typedef struct XmSampleInfo {
    int32_t      structSize;
    XmSampleLevel level;
    const char*  name;
} XmSampleInfo;

/* 不透明句柄别名（**不透明指针形态**）：ABI 快照必须登记它，且按值持有它的
   结构体布局必须可算 —— 否则公共结构体的 sizeof/offset 算不出来 ⇒ 门禁自认
   「结论不可信」。本夹具同时锁住这两个行为。 */
typedef struct XmSampleOpaque* XmSampleHandle;

typedef struct XmSampleBinding {
    const char*   name;
    XmSampleHandle value;
} XmSampleBinding;

#define XM_SAMPLE_OK   0
#define XM_SAMPLE_FLAG 0x0001u
#define XM_SAMPLE_MAKE(seg, no) ((seg) << 16 | (no))

XmSampleLevel XmSample_Ask(int32_t id, int32_t* out);
#ifdef __cplusplus
}
#endif
#endif
"""

BASE_SRC = """#include "XMath/Core/Sample.h"

XmSampleLevel XmSample_Ask(int32_t id, int32_t* out)
{
    (void)id;
    if (out != nullptr) {
        *out = 0;
    }
    return XM_SAMPLE_LOW;
}
"""


def _make_repo(tmp: str, header: str, source: str) -> str:
    """在临时目录里造一个最小仓库。"""
    inc = os.path.join(tmp, "include", "XMath", "Core")
    src = os.path.join(tmp, "src", "Core", "Base")
    os.makedirs(inc)
    os.makedirs(src)
    with open(os.path.join(inc, "Version.h"), "w", encoding="utf-8",
              newline="\n") as f:
        f.write(VERSION_HDR)
    with open(os.path.join(inc, "Sample.h"), "w", encoding="utf-8",
              newline="\n") as f:
        f.write(header)
    with open(os.path.join(src, "Sample.cpp"), "w", encoding="utf-8",
              newline="\n") as f:
        f.write(source)
    return tmp


def _run_case(header: str, source: str, mutate) -> int:
    """跑一个自测用例：先写基线，再施加改动，再比对。"""
    with tempfile.TemporaryDirectory(prefix="xmath_abi_selftest_") as tmp:
        root = _make_repo(tmp, BASE_HDR, BASE_SRC)
        run_gate(root, write=True, quiet=True)
        new_header, new_source = mutate(header, source)
        _write_repo(root, new_header, new_source)
        return run_gate(root, quiet=True)


def _write_repo(root: str, header: str, source: str) -> None:
    """把头与源写回临时仓库。"""
    with open(os.path.join(root, "include", "XMath", "Core", "Sample.h"),
              "w", encoding="utf-8", newline="\n") as f:
        f.write(header)
    with open(os.path.join(root, "src", "Core", "Base", "Sample.cpp"),
              "w", encoding="utf-8", newline="\n") as f:
        f.write(source)


def _mutate(header: str, source: str, h_old: Optional[str], h_new: Optional[str],
            s_old: Optional[str], s_new: Optional[str]) -> Tuple[str, str]:
    """按给定替换同时改头与源。"""
    new_header = header.replace(h_old, h_new) if h_old else header
    new_source = source.replace(s_old, s_new) if s_old else source
    return new_header, new_source


def selftest() -> int:
    """判据自测：正例必须命中、反例必须不命中。

    跑的是**真实的门禁主流程**（run_gate + build_snapshot），不是复制一份判定
    逻辑——判据有两份实现时，改一份不改另一份就是恒绿断言的温床。
    """
    cases: List[Tuple[str, str, Optional[str], Optional[str], Optional[str],
                      Optional[str], int]] = []
    # (用例号, 说明, 头旧文本, 头新文本, 源旧文本, 源新文本, 期望退出码)
    cases.append(("A1", "注释改动 ⇒ 不得报漂移（退出码 0）",
                  "    XM_SAMPLE_LOW  = 0,",
                  "    /* 只是改了注释 */ XM_SAMPLE_LOW  = 0,", None, None,
                  EXIT_OK))
    cases.append(("A2", "枚举值改动 ⇒ 必须报漂移（退出码 1）",
                  "XM_SAMPLE_HIGH = 1", "XM_SAMPLE_HIGH = 7", None, None,
                  EXIT_DRIFT))
    cases.append(("A3", "宏常量改值 ⇒ 必须报漂移",
                  "#define XM_SAMPLE_OK   0", "#define XM_SAMPLE_OK   9",
                  None, None, EXIT_DRIFT))
    cases.append(("A4", "结构体插字段 ⇒ 必须报漂移（布局变了）",
                  "    const char*  name;",
                  "    const char*  name;\n    int32_t      extra;", None, None,
                  EXIT_DRIFT))
    cases.append(("A5", "结构体字段改名 ⇒ 必须报漂移",
                  "int32_t      structSize;", "int32_t      size;", None, None,
                  EXIT_DRIFT))
    cases.append(("A6", "带参宏形态改动 ⇒ 必须报漂移",
                  "#define XM_SAMPLE_MAKE(seg, no) ((seg) << 16 | (no))",
                  "#define XM_SAMPLE_MAKE(seg, no) ((seg) << 16 | (no) | 1)",
                  None, None, EXIT_DRIFT))
    cases.append(("A7", "alignas 改动 ⇒ 必须报漂移（对齐改了布局）",
                  "typedef struct XmSampleInfo {",
                  "typedef struct alignas(32) XmSampleInfo {", None, None,
                  EXIT_DRIFT))
    cases.append(("A8", "新增 constexpr 常量 ⇒ 必须报漂移",
                  "#define XM_SAMPLE_OK   0",
                  "constexpr double XM_SAMPLE_PI = 3.14159265358979323846;\n"
                  "#define XM_SAMPLE_OK   0", None, None, EXIT_DRIFT))
    cases.append(("A9", "#pragma pack 改动 ⇒ 必须报漂移",
                  "typedef struct XmSampleInfo {",
                  "#pragma pack(push, 1)\ntypedef struct XmSampleInfo {",
                  None, None, EXIT_DRIFT))
    cases.append(("A10", "函数签名加参数（头与实现同步改）⇒ 必须报漂移",
                  "XmSample_Ask(int32_t id, int32_t* out);",
                  "XmSample_Ask(int32_t id, int32_t* out, int32_t k);",
                  "XmSample_Ask(int32_t id, int32_t* out)",
                  "XmSample_Ask(int32_t id, int32_t* out, int32_t k)",
                  EXIT_DRIFT))
    cases.append(("A11", "删除定义 ⇒ 必须报签名不符（退出码 3）",
                  None, None,
                  "XmSample_Ask(int32_t id, int32_t* out)",
                  "XmSample_Ask(int32_t id)", EXIT_SIG))
    cases.append(("A12", "定义多一个参数 ⇒ 必须判签名不符",
                  None, None,
                  "XmSample_Ask(int32_t id, int32_t* out)",
                  "XmSample_Ask(int32_t id, int32_t* out, int32_t extra)",
                  EXIT_SIG))
    cases.append(("A13", "定义少一个参数 ⇒ 必须判签名不符",
                  None, None,
                  "XmSample_Ask(int32_t id, int32_t* out)",
                  "XmSample_Ask(int32_t id)", EXIT_SIG))
    cases.append(("A14", "删掉一个已冻结 API 的定义 ⇒ 必须报签名不符",
                  None, None,
                  "XmSampleLevel XmSample_Ask(int32_t id, int32_t* out)\n"
                  "{\n    (void)id;\n    if (out != nullptr) {\n"
                  "        *out = 0;\n    }\n    return XM_SAMPLE_LOW;\n}\n",
                  "", EXIT_SIG))
    cases.append(("A15", "句柄别名的**被指类型**改名 ⇒ 必须报漂移"
                  "（修前该别名根本没进快照 ⇒ 此类漂移对门禁完全不可见）",
                  "typedef struct XmSampleOpaque* XmSampleHandle;",
                  "typedef struct XmSampleOpaqueV2* XmSampleHandle;",
                  None, None, EXIT_DRIFT))
    failures = 0
    total = 0
    for cid, desc, h_old, h_new, s_old, s_new, want in cases:
        total += 1
        mutate = lambda h, s, a=h_old, b=h_new, c=s_old, d=s_new: \
            _mutate(h, s, a, b, c, d)
        got = _run_case(BASE_HDR, BASE_SRC, mutate)
        if got != want:
            failures += 1
            print("selftest FAILED %s：期望退出码 %d，实得 %d（%s）"
                  % (cid, want, got, desc))
    # ── 回归锁：**不透明句柄别名**的登记与按值持有者的布局（2026-10-23 修的
    #    那个判据的锁；跑的是**主流程用的同一批函数**，不是复制一份实现）────
    for cid, desc, text, want_alias, want_size in (
        ("C1", "typedef struct X* Y;（不透明句柄别名）⇒ 必须登记为别名",
         "typedef struct XmSampleOpaque* XmSampleHandle;\n",
         "XmSampleHandle", None),
        ("C2", "typedef struct X;（纯前置声明）⇒ 不得登记为别名",
         "typedef struct XmSampleOpaque;\n",
         None, None),
        ("C3", "按值持有句柄的结构体 ⇒ 布局必须完全确定（sizeof=16）",
         "typedef struct XmSampleOpaque* XmSampleHandle;\n"
         "typedef struct XmSampleBinding {\n"
         "    const char*   name;\n"
         "    XmSampleHandle value;\n"
         "} XmSampleBinding;\n",
         "XmSampleHandle", 16),
    ):
        total += 1
        hp = parse_header(text, "fixture.h")
        ctx = LayoutCtx()
        for alias, base in hp.typedefs:
            ctx.aliases.setdefault(alias, base)
        for agg in hp.aggregates:
            ctx.aggs.setdefault(agg.name, agg)
        if want_alias is None:
            ok = not hp.typedefs
        else:
            ok = any(a == want_alias for a, _ in hp.typedefs)
        if ok and want_size is not None:
            agg = ctx.aggs.get("XmSampleBinding")
            got_size = compute_layout(agg, ctx)[0] if agg is not None else None
            ok = got_size == want_size
            if not ok:
                desc = "%s（实得 sizeof=%s）" % (desc, got_size)
        if not ok:
            failures += 1
            print("selftest FAILED %s：%s" % (cid, desc))
    # ── 签名规则的"不判红"用例（基线与改后一致，不产生漂移）────────────────
    no_red = [
        ("B1", "类型不符 ⇒ 未决，不判红（退出码 0）",
         None, None,
         "XmSample_Ask(int32_t id, int32_t* out)",
         "XmSample_Ask(int32_t id, double* out)", EXIT_OK),
        ("B2", "幽灵 API（声明了但全树无定义）⇒ 不判红",
         "XmSampleLevel XmSample_Ask(int32_t id, int32_t* out);",
         "XmSampleLevel XmSample_Ask(int32_t id, int32_t* out);\n"
         "void XmSample_Ghost(int32_t id);", None, None, EXIT_OK),
        ("B3", "C++ 重载合法（头两个声明，实现只给一个）⇒ 不判红",
         "XmSampleLevel XmSample_Ask(int32_t id, int32_t* out);",
         "XmSampleLevel XmSample_Ask(int32_t id);\n"
         "XmSampleLevel XmSample_Ask(int32_t id, int32_t* out);",
         None, None, EXIT_OK),
        ("B4", "模板不进快照（不得因模板而报漂移）",
         "XmSampleLevel XmSample_Ask(int32_t id, int32_t* out);",
         "XmSampleLevel XmSample_Ask(int32_t id, int32_t* out);\n"
         "template <class T> struct XmSampleTraits { T v; };", None, None,
         EXIT_OK),
    ]
    for cid, desc, h_old, h_new, s_old, s_new, want in no_red:
        total += 1
        with tempfile.TemporaryDirectory(prefix="xmath_abi_selftest_") as tmp:
            root = _make_repo(tmp, BASE_HDR, BASE_SRC)
            new_header, new_source = _mutate(BASE_HDR, BASE_SRC, h_old, h_new,
                                             s_old, s_new)
            _write_repo(root, new_header, new_source)
            run_gate(root, write=True, quiet=True)
            got = run_gate(root, quiet=True)
            if got != want:
                failures += 1
                print("selftest FAILED %s：期望退出码 %d，实得 %d（%s）"
                      % (cid, want, got, desc))
    # ── 行为类用例 ───────────────────────────────────────────────────────
    total += 1
    with tempfile.TemporaryDirectory(prefix="xmath_abi_selftest_") as tmp:
        root = _make_repo(tmp, BASE_HDR, BASE_SRC)
        rc_missing = run_gate(root, quiet=True)
        if rc_missing != EXIT_GAP:
            failures += 1
            print("selftest FAILED C1：基线缺失应退出码 2，实得 %d" % rc_missing)
    total += 1
    with tempfile.TemporaryDirectory(prefix="xmath_abi_selftest_") as tmp:
        root = _make_repo(tmp, BASE_HDR, BASE_SRC)
        run_gate(root, write=True, quiet=True)
        base_file = baseline_path(root, "0.1.0")
        before = read_text(base_file)
        run_gate(root, quiet=True)               # 不带 --write：不得改文件
        after = read_text(base_file)
        if before != after:
            failures += 1
            print("selftest FAILED C2：默认只读被破坏（不带 --write 改了基线）")
    total += 1
    with tempfile.TemporaryDirectory(prefix="xmath_abi_selftest_") as tmp:
        empty = os.path.join(tmp, "empty")
        os.makedirs(empty)
        rc_empty = run_gate(empty, quiet=True)
        if rc_empty != EXIT_GAP:
            failures += 1
            print("selftest FAILED C3：扫描面为空应退出码 2，实得 %d" % rc_empty)
    total += 1
    with tempfile.TemporaryDirectory(prefix="xmath_abi_selftest_") as tmp:
        root = _make_repo(tmp, BASE_HDR, BASE_SRC)
        run_gate(root, write=True, quiet=True)
        snap = build_snapshot(root)
        macros = "\n".join(snap.groups.get("MACRO", []))
        if "XM_SAMPLE_OK = 0" not in macros:
            failures += 1
            print("selftest FAILED C4：宏常量未记值（XM_SAMPLE_OK = 0 未出现）")
        layouts = "\n".join(snap.groups.get("LAYOUT", []))
        if "sizeof=" not in layouts or "alignof=" not in layouts:
            failures += 1
            print("selftest FAILED C5：布局（sizeof/alignof）未进快照")
        if "offset(structSize)=" not in layouts:
            failures += 1
            print("selftest FAILED C6：字段偏移未进快照")
        funcs = "\n".join(snap.groups.get("FUNC", []))
        if "XmSample_Ask(int32_t, int32_t*)" not in funcs:
            failures += 1
            print("selftest FAILED C7：函数签名未进快照")
    total += 1
    with tempfile.TemporaryDirectory(prefix="xmath_abi_selftest_") as tmp:
        header = BASE_HDR.replace(
            "#define XM_SAMPLE_OK   0",
            "constexpr double XM_SAMPLE_PI = 3.14159265358979323846;\n"
            "#define XM_SAMPLE_OK   0")
        root = _make_repo(tmp, header, BASE_SRC)
        snap = build_snapshot(root)
        consts = "\n".join(snap.groups.get("CONSTEXPR", []))
        if "XM_SAMPLE_PI : double = 0x400921FB54442D18" not in consts:
            failures += 1
            print("selftest FAILED C8：constexpr 位模式不对：%s" % consts)
    total += 1
    with tempfile.TemporaryDirectory(prefix="xmath_abi_selftest_") as tmp:
        header = BASE_HDR.replace("    int32_t      structSize;",
                                  "    int32_t      bits : 3;")
        root = _make_repo(tmp, header, BASE_SRC)
        rc = run_gate(root, quiet=True)
        if rc != EXIT_GAP:
            failures += 1
            print("selftest FAILED C9：位域未建模应判缺口（退出码 2），实得 %d"
                  % rc)
    # ── TOCTOU 端到端：文件在"列举后、读取前"被并行删掉 => 不得崩溃 ──
    # 为什么要专门造这个场景：门禁与并行组员同时跑在同一棵树上，组员删文件会让
    # "列目录 -> 读文件"之间的窗口里文件消失 => 未捕获的 FileNotFoundError =>
    # **门禁崩掉**（退出码非 0、无任何报告）。上层看到的是"门禁红了"，却分不清
    # 是"判据失败"还是"工具崩了"——那是最坏的一类不可诊断失败。
    with tempfile.TemporaryDirectory(prefix="xmath_abi_vanish_") as tmp:
        root = _make_repo(tmp, BASE_HDR, BASE_SRC)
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
                run_gate(root, quiet=True, cache=cache)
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


# ═══════════════════════════════════════════════════════════════════════════
#  CLI
# ═══════════════════════════════════════════════════════════════════════════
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
        description="XMath 门禁 G5：ABI 快照冻结（公共头契约与基线快照逐条比对）")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--write", action="store_true",
                    help="写入基线快照（默认只读；不带此开关绝不写文件）")
    ap.add_argument("--baseline", default=None,
                    help="基线文件路径（默认从版本宏推导："
                         "docs/ABI/XMath_<版本>-abi.txt）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（正反例），不扫描真实代码树")
    args = ap.parse_args(list(argv) if argv is not None else None)

    if args.selftest:
        return selftest()

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        print("ERROR: 仓库根不存在: %s" % root)
        return EXIT_GAP
    return run_gate(root, write=args.write, baseline=args.baseline)


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
