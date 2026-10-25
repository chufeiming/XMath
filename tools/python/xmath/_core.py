#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/python/xmath/_core.py
模块:   l11-platform（Python ctypes 绑定层） / core（C ABI 薄绑定）
职责:   加载已冻结的 C ABI 共享库、声明符号与结构体布局、把 XmStatus 映射为异常类
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **R1 本层只消费"已冻结"的公共头，不新增、不改签名、不暴露私有符号**：28 篇
   §2 的 **Q-01 裁定**是"零依赖的 ctypes 绑定层（纯 Python 标准库，直接消费已冻结
   的 C ABI，落在 `tools/python/`，**不进公共 ABI**）"⇒ 本文件是那"直接消费"的那一
   层：每个符号的签名**逐字抄自** `include/XMath/**`，不发明任何入口。

   **R2 公共头的 C ABI 入口普遍是"出参后置 + 返回 XmStatus"** ⇒ ctypes 的
   `restype` / `argtypes` **必须逐个显式声明**，否则结构体传参会错位（本文件把
   签名集中在 `_SIGNATURES` 一张表里，不靠"裸调"）。

   **R3 结构体布局必须与公共头逐字段一致**（含 `double` 对齐与尾部 `reserved[]`
   固定 `sizeof`）⇒ 全部结构体用 `ctypes.Structure` 的**自然对齐**声明（**不设
   `_pack_`**），字段顺序与公共头**逐字同序**；`XmArrayView` / `XmBindingLease` /
   `XmMatrixView` / `XmPlatformCaps` / `XmMathConst` / `XmBuildInfo` 皆如此。

   **R4 `XmStatus` → 每码一个异常类**：`XM_OK` **不抛**；其余每个状态码一个异常
   类，异常携带 `.status` / `.text` / `.severity` / `.segment` / `.number`，调用方
   既可按类型捕获，也可按数值判码（22 篇 §3.1 的"判码在前"义务由此可执行）。

   **R5 符号缺失在加载时一次性报告**，而不是留到运行时炸成
   `AttributeError: undefined symbol`：某个入口在某个构型里不存在是**正常**情形
   （能力边界，03 篇 §4.4）⇒ 加载时把缺失清单收齐并打印，缺失符号的绑定体被替换为
   一个**会给出明确说明**的桩（而不是 `AttributeError`）。

   **R6 加载失败的错误信息必须"可操作"**：说清**查了哪些路径**、**为什么没找到**
   （本仓当前只产**静态**归档，ctypes 只能加载**动态库**）、以及**怎么造出来**
   （`python3 tools/python/build_shared.py`）。

依赖:   Python 3.8+（仅标准库 ctypes/os/sys/platform/ctypes.util）
导出:   load_library / library / missing_symbols / LibraryError；
        XmError 及各状态码异常类；ErrBound（只读）；Cert（IntEnum）；
        XmErrBoundC / XmArrayView / XmBindingLease / XmMatrixView / XmPlatformCaps /
        XmMathConst / XmBuildInfo（ctypes 布局）；XmDType；
        check_status / raise_for_status / status_text / status_severity
不变量: 1) 只绑定 `include/XMath/**` 里已冻结的符号；
        2) 失败一律**不写**调用方出参（22 篇 §3.1）——绑定层只转发，不补写；
        3) 结构体字段顺序与公共头逐字同序；
        4) `XM_OK` 不抛异常。
线程:   加载后只读（immutable）；加载本身是进程内一次性动作
变更:
   2026-10-25  rev1  初版（28 篇 Q-01 裁定：零依赖 ctypes 绑定层）。
==============================================================================*/
"""

import ctypes
import ctypes.util
import enum
import os
import platform
import sys

# ═══════════════════════════════════════════════════════════════════════════════
# 1. 状态码（抄自 include/XMath/Core/Status.h 的宏展开）
# ═══════════════════════════════════════════════════════════════════════════════

XM_SEG_CORE = 0x0000
XM_SEG_ARITH = 0x0001
XM_SEG_SYMBOLIC = 0x0002
XM_SEG_LINALG = 0x0003
XM_SEG_SPARSE = 0x0004
XM_SEG_OPTIM = 0x0005
XM_SEG_NUMERIC = 0x0006
XM_SEG_SPECIAL = 0x0007
XM_SEG_STATS = 0x0008
XM_SEG_AUTODIFF = 0x0009
XM_SEG_GEOMETRY = 0x000A
XM_SEG_PLATFORM = 0x000B
XM_SEG_VERIFY = 0x0FFD
XM_SEG_GPU = 0x0FFE
XM_SEG_EXT = 0x0FFF


def _make_status(seg, no):
    """XM_MAKE_STATUS(seg, no) 的逐字展开（32 位有符号）。"""
    value = ((seg & 0xFFFF) << 16) | (no & 0xFFFF)
    return value - 0x100000000 if value >= 0x80000000 else value


XM_OK = 0
XM_BAD_PARAM = _make_status(XM_SEG_CORE, 1)
XM_OOM = _make_status(XM_SEG_CORE, 2)
XM_NOT_IMPLEMENTED = _make_status(XM_SEG_CORE, 3)
XM_OVERFLOW = _make_status(XM_SEG_CORE, 4)
XM_DOMAIN = _make_status(XM_SEG_CORE, 5)
XM_CONVERGENCE = _make_status(XM_SEG_CORE, 6)
XM_PRECISION = _make_status(XM_SEG_CORE, 7)
XM_NUMERIC = _make_status(XM_SEG_CORE, 8)
XM_UNSUPPORTED = _make_status(XM_SEG_CORE, 9)
XM_INVALID_STATE = _make_status(XM_SEG_CORE, 10)

#: 严重级（抄自 include/XMath/Core/Status.h 的 XmSeverity）
XM_SEV_NONE = 0
XM_SEV_MILD = 1
XM_SEV_SERIOUS = 2
XM_SEV_FATAL = 3


# ═══════════════════════════════════════════════════════════════════════════════
# 2. 异常类：每个状态码一个
# ═══════════════════════════════════════════════════════════════════════════════

class XmError(Exception):
    """所有 XMath 状态码异常的基类。

    @note 携带 `status`（原始数值状态码）⇒ 调用方既可按类型捕获，也可按数值判码
    （22 篇 §3.1："判码在前、读 `*n` 在后"是必须，不是风格偏好）。
    """

    def __init__(self, status, text=None):
        self.status = int(status)
        self.text = text if text is not None else "XM_STATUS_%d" % self.status
        super(XmError, self).__init__("%s (status=%d)" % (self.text, self.status))

    @property
    def segment(self):
        """错误码所属模块段（高 16 位）。"""
        return (self.status >> 16) & 0xFFFF

    @property
    def number(self):
        """错误码段内序号（低 16 位）。"""
        return self.status & 0xFFFF


class XmBadParamError(XmError):
    """XM_BAD_PARAM：参数非法（含空指针 / 越界 / NaN 入参）。"""


class XmOutOfMemoryError(XmError):
    """XM_OOM：内存不足或超出 Arena 配额（库状态不可信 ⇒ FATAL 级）。"""


class XmNotImplementedError(XmError):
    """XM_NOT_IMPLEMENTED：接口已声明、实现未落地（骨架期统一用它）。"""


class XmOverflowError(XmError):
    """XM_OVERFLOW：容量不足（两段式专用；**必须**伴随需求数写出）。"""


class XmDomainError(XmError):
    """XM_DOMAIN：值域外（如 gamma 在非正整数处）。"""


class XmConvergenceError(XmError):
    """XM_CONVERGENCE：迭代未收敛。"""


class XmPrecisionError(XmError):
    """XM_PRECISION：精度不足或不可判定。"""


class XmNumericError(XmError):
    """XM_NUMERIC：数值失效（运算中产生的 NaN / Inf 传播）。"""


class XmUnsupportedError(XmError):
    """XM_UNSUPPORTED：该能力在本构型未编译进来（后端缺失 / 语义不暴露）。"""


class XmInvalidStateError(XmError):
    """XM_INVALID_STATE：状态非法（前置条件不满足 / 对象已失效）。"""


class XmLibraryError(XmError):
    """共享库加载失败（**不是**库返回的状态码 ⇒ 独立基类，便于调用方区分）。"""

    def __init__(self, message):
        super(XmLibraryError, self).__init__(XM_BAD_PARAM, message)


class XmSymbolMissingError(XmError):
    """某个公共入口在当前构型的共享库里不存在（能力边界，不是运行时错误）。"""

    def __init__(self, symbol):
        super(XmSymbolMissingError, self).__init__(
            XM_UNSUPPORTED,
            "共享库缺少公共入口 %s ⇒ 该能力在本构型不可用（不是缺陷）" % symbol)
        self.symbol = symbol


#: 状态码 → 异常类（**每码一个**；XM_OK 刻意不在表内：成功不抛）
STATUS_EXCEPTIONS = {
    XM_BAD_PARAM: XmBadParamError,
    XM_OOM: XmOutOfMemoryError,
    XM_NOT_IMPLEMENTED: XmNotImplementedError,
    XM_OVERFLOW: XmOverflowError,
    XM_DOMAIN: XmDomainError,
    XM_CONVERGENCE: XmConvergenceError,
    XM_PRECISION: XmPrecisionError,
    XM_NUMERIC: XmNumericError,
    XM_UNSUPPORTED: XmUnsupportedError,
    XM_INVALID_STATE: XmInvalidStateError,
}

#: 状态码 → 短名（用于异常文本与自检报告）
STATUS_NAMES = {
    XM_OK: "XM_OK",
    XM_BAD_PARAM: "XM_BAD_PARAM",
    XM_OOM: "XM_OOM",
    XM_NOT_IMPLEMENTED: "XM_NOT_IMPLEMENTED",
    XM_OVERFLOW: "XM_OVERFLOW",
    XM_DOMAIN: "XM_DOMAIN",
    XM_CONVERGENCE: "XM_CONVERGENCE",
    XM_PRECISION: "XM_PRECISION",
    XM_NUMERIC: "XM_NUMERIC",
    XM_UNSUPPORTED: "XM_UNSUPPORTED",
    XM_INVALID_STATE: "XM_INVALID_STATE",
}


# ═══════════════════════════════════════════════════════════════════════════════
# 3. 结构体布局（字段顺序与公共头逐字同序；自然对齐，不设 _pack_）
# ═══════════════════════════════════════════════════════════════════════════════

class XmErrBoundC(ctypes.Structure):
    """include/XMath/Core/Precision.h 的 `XmErrBound`（两个 double）。"""

    _fields_ = [
        ("abs", ctypes.c_double),
        ("rel", ctypes.c_double),
    ]


class XmArrayView(ctypes.Structure):
    """include/XMath/Platform/Array.h 的 `XmArrayView`。"""

    _fields_ = [
        ("structSize", ctypes.c_uint32),
        ("dtype", ctypes.c_int32),
        ("ndim", ctypes.c_int32),
        ("dims", ctypes.c_int64 * 8),
        ("strides", ctypes.c_int64 * 8),
        ("data", ctypes.c_void_p),
        ("owner", ctypes.c_void_p),
        ("retain", ctypes.CFUNCTYPE(ctypes.c_void_p, ctypes.c_void_p)),
        ("release", ctypes.CFUNCTYPE(None, ctypes.c_void_p)),
        ("flags", ctypes.c_uint32),
        ("reserved", ctypes.c_uint8 * 4),
    ]


class XmBindingLease(ctypes.Structure):
    """include/XMath/Platform/Binding.h 的 `XmBindingLease`。"""

    _fields_ = [
        ("structSize", ctypes.c_uint32),
        ("owner", ctypes.c_void_p),
        ("expireTick", ctypes.c_uint64),
        ("reserved", ctypes.c_uint8 * 8),
    ]


class XmMatrixView(ctypes.Structure):
    """include/XMath/Linalg/Matrix.h 的 `XmMatrixView`。"""

    _fields_ = [
        ("data", ctypes.c_void_p),
        ("rows", ctypes.c_int64),
        ("cols", ctypes.c_int64),
        ("rowStride", ctypes.c_int64),
        ("colStride", ctypes.c_int64),
        ("transposed", ctypes.c_uint8),
        ("reserved", ctypes.c_uint8 * 7),
    ]


class XmPlatformCaps(ctypes.Structure):
    """include/XMath/Platform/Capability.h 的 `XmPlatformCaps`。"""

    _fields_ = [
        ("structSize", ctypes.c_uint32),
        ("version", ctypes.c_uint32),
        ("features", ctypes.c_uint32),
        ("backends", ctypes.c_uint32),
        ("tierF32", ctypes.c_uint8),
        ("tierF64", ctypes.c_uint8),
        ("tierLongDouble", ctypes.c_uint8),
        ("reserved", ctypes.c_uint8 * 5),
    ]


class XmMathConst(ctypes.Structure):
    """include/XMath/Special/Constants.h 的 `XmMathConst`。"""

    _fields_ = [
        ("structSize", ctypes.c_uint32),
        ("value", ctypes.c_double),
        ("digits", ctypes.c_char_p),
        ("reserved", ctypes.c_uint32 * 2),
    ]


class XmBuildInfo(ctypes.Structure):
    """include/XMath/Core/Version.h 的 `XmBuildInfo`。"""

    _fields_ = [
        ("structSize", ctypes.c_int32),
        ("major", ctypes.c_int32),
        ("minor", ctypes.c_int32),
        ("patch", ctypes.c_int32),
        ("abiVersion", ctypes.c_int32),
        ("fpPolicy", ctypes.c_int32),
        ("compiler", ctypes.c_char_p),
        ("buildType", ctypes.c_char_p),
        ("buildDate", ctypes.c_char_p),
    ]


# ═══════════════════════════════════════════════════════════════════════════════
# 4. 枚举与只读值对象
# ═══════════════════════════════════════════════════════════════════════════════

class Cert(enum.IntEnum):
    """`XmCert` 的四态（03 篇 §4）——`enum.IntEnum`（**标准库**，非第三方）。

    @note 成员值与 C 侧 `enum XmCert` **逐位一致**（`XmCert` 底层是 `int`）：
       EXACT=0 / BOUNDED=1 / UNVERIFIED=2 / INCONCLUSIVE=3。
    @note 命名**按 28 篇/03 篇 的四态语义**给定；与 C 枚举名的对应关系：
       `XM_CERT_EXACT` / `XM_CERT_BOUNDED` / `XM_CERT_UNVERIFIED` /
       `XM_CERT_INCONCLUSIVE`。
    @note `UNVERIFIED` 是**普通浮点路径的默认态**（无可认证依据）——本仓多数数值
       入口（C ABI 层）**不产出** `XmCert` ⇒ 绑定层对这类入口**如实**返回
       `UNVERIFIED`，**不**替调用方编造 `EXACT`。
    """

    EXACT = 0
    BOUNDED = 1
    UNVERIFIED = 2
    INCONCLUSIVE = 3

    @classmethod
    def name_of(cls, value):
        """返回 C 侧枚举名（未登记值 ⇒ `XM_CERT_UNKNOWN(<n>)`，**不抛**）。"""
        try:
            return "XM_CERT_" + cls(int(value)).name
        except (ValueError, TypeError):
            return "XM_CERT_UNKNOWN(%s)" % (value,)


class DType(object):
    """`XmDType`（include/XMath/Platform/Array.h）。

    @note `XM_DTYPE_INVALID = 5` 是**非法 / 未指定哨兵**，本仓任何入口都不接受它
    （15 篇 §2.1）。这里保留该值以便调用方**如实**表达"没有可用 dtype"。
    """

    F32 = 0
    F64 = 1
    I32 = 2
    I64 = 3
    BOOL = 4
    INVALID = 5

    WIDTHS = {0: 4, 1: 8, 2: 4, 3: 8, 4: 1}

    @classmethod
    def width(cls, dtype):
        """元素存储字节数；`INVALID` 抛 `ValueError`（本仓入口不接受它）。"""
        try:
            return cls.WIDTHS[int(dtype)]
        except KeyError:
            raise ValueError("XM_DTYPE_INVALID（哨兵）不被任何入口接受")


class ErrBound(object):
    """`XmErrBound` 的**只读** Python 视图（暴露 `abs` / `rel`）。

    @note `abs` 与 `rel` **各自独立成立**（03 篇 §3.1）：`abs` 是
       `|真值 - 近似| <= abs` 的上界，`rel` 是 `|真值 - 近似| <= rel * |值|` 的上界。
    @note `effective(value)` 按 **D-22** 取宽松者：`max(abs, rel * |value|)`
       （**不是**加法式）。
    """

    __slots__ = ("_abs", "_rel")

    def __init__(self, abs_bound, rel_bound):
        object.__setattr__(self, "_abs", float(abs_bound))
        object.__setattr__(self, "_rel", float(rel_bound))

    @property
    def abs(self):
        """绝对误差上界（`float`）。"""
        return self._abs

    @property
    def rel(self):
        """相对误差上界（`float`）。"""
        return self._rel

    def effective(self, value):
        """D-22 口径的有效上界：`max(abs, rel * |value|)`。"""
        return max(self._abs, self._rel * abs(float(value)))

    @property
    def is_exact(self):
        """是否**声明为精确**（`abs == rel == 0`）。

        @note 03 篇 §3.1：上界为 0 的**充要条件**是"可判定为精确" ⇒ 这里只是
        **如实转述**库给出的界，不做二次推断。
        """
        return self._abs == 0.0 and self._rel == 0.0

    @classmethod
    def from_c(cls, value):
        """从 ctypes 的 `XmErrBoundC` 构造只读视图。"""
        return cls(value.abs, value.rel)

    def __eq__(self, other):
        if not isinstance(other, ErrBound):
            return NotImplemented
        return self._abs == other._abs and self._rel == other._rel

    def __hash__(self):
        return hash((self._abs, self._rel))

    def __repr__(self):
        return "ErrBound(abs=%r, rel=%r)" % (self._abs, self._rel)


# ═══════════════════════════════════════════════════════════════════════════════
# 5. 符号声明表（restype / argtypes 逐个显式声明）
# ═══════════════════════════════════════════════════════════════════════════════

_c_i32 = ctypes.c_int32
_c_u32 = ctypes.c_uint32
_c_i64 = ctypes.c_int64
_c_u64 = ctypes.c_uint64
_c_f32 = ctypes.c_float
_c_f64 = ctypes.c_double
_c_sz = ctypes.c_size_t
_p_i32 = ctypes.POINTER(ctypes.c_int32)
_p_u32 = ctypes.POINTER(ctypes.c_uint32)
_p_i64 = ctypes.POINTER(ctypes.c_int64)
_p_f64 = ctypes.POINTER(ctypes.c_double)
_p_f32 = ctypes.POINTER(ctypes.c_float)
_p_sz = ctypes.POINTER(ctypes.c_size_t)
_p_void = ctypes.POINTER(ctypes.c_void_p)
_p_err = ctypes.POINTER(XmErrBoundC)
_p_view = ctypes.POINTER(XmArrayView)
_p_lease = ctypes.POINTER(XmBindingLease)
_p_matrix = ctypes.POINTER(XmMatrixView)
_p_caps = ctypes.POINTER(XmPlatformCaps)
_p_const = ctypes.POINTER(XmMathConst)
_p_build = ctypes.POINTER(XmBuildInfo)

#: 公共入口声明表：(符号名, restype, argtypes)
#: ⚠ 只收录 `include/XMath/**` 里**已冻结**的入口；本表是"绑定面"的唯一真值源。
_SIGNATURES = (
    # ── Core/Status.h ────────────────────────────────────────────────────────
    ("XmStatus_Text", ctypes.c_char_p, [_c_i32]),
    ("XmStatus_Severity", _c_i32, [_c_i32]),
    ("XmStatus_Segment", _c_i32, [_c_i32]),
    ("XmStatus_Number", _c_i32, [_c_i32]),
    # ── Core/Version.h ───────────────────────────────────────────────────────
    ("XmVersion_Ask", None, [_p_i32, _p_i32, _p_i32]),
    ("XmVersion_AskBuild", _c_i32, [_p_build]),
    # ── Platform/Capability.h ────────────────────────────────────────────────
    ("XmPlatform_Capabilities", _c_i32, [_p_caps]),
    ("XmPlatform_BackendCapability", _c_i32, [_c_u32, _p_u32]),
    # ── Platform/Array.h ─────────────────────────────────────────────────────
    ("XmPlatform_MakeArrayView", _c_i32, [_c_i32, _p_i64, _c_i32, ctypes.c_void_p, _p_view]),
    ("XmPlatform_ValidateArrayView", _c_i32, [_p_view]),
    ("XmPlatform_ArrayElementCount", _c_i32, [_p_view, _p_i64]),
    ("XmPlatform_ArrayBytes", _c_i32, [_p_view, _p_i64]),
    ("XmPlatform_ArraySlice", _c_i32, [_p_view, _p_i64, _p_i64, _p_view]),
    ("XmPlatform_ArrayPermute", _c_i32, [_p_view, _p_i32, _p_view]),
    ("XmPlatform_ArrayReshape", _c_i32, [_p_view, _p_i64, _c_i32, _p_view]),
    ("XmPlatform_ArrayExpandDims", _c_i32, [_p_view, _c_i32, _p_view]),
    ("XmPlatform_ArraySqueeze", _c_i32, [_p_view, _p_view]),
    ("XmPlatform_ArrayBroadcastTo", _c_i32, [_p_view, _p_i64, _c_i32, _p_view]),
    ("XmPlatform_ArrayAsContiguousCopy", _c_i32, [_p_view, ctypes.c_void_p, _c_i64, _p_err]),
    ("XmPlatform_ArrayCastBytes", _c_i32, [_p_view, _c_i32, _p_i64]),
    ("XmPlatform_ArrayCastCopy", _c_i32, [_p_view, _c_i32, ctypes.c_void_p, _c_i64, _p_err]),
    ("XmPlatform_ArrayViewRelease", _c_i32, [_p_view]),
    # ── Platform/Binding.h （C-09 语义接缝）────────────────────────────────
    ("XmPlatform_BindingLeaseView", _c_i32, [_p_view, _p_lease, _p_view]),
    ("XmPlatform_BindingCheckLease", _c_i32, [_p_lease]),
    ("XmPlatform_BindingRequestWrite", _c_i32, [_p_lease]),
    ("XmPlatform_BindingValueCopy", _c_i32, [_p_view, ctypes.c_void_p, _c_i64, _p_err]),
    # ── Linalg/Matrix.h ──────────────────────────────────────────────────────
    ("XmLinalg_MakeRowMajorView", _c_i32, [ctypes.c_void_p, _c_i64, _c_i64, _p_matrix]),
    ("XmLinalg_MakeColMajorView", _c_i32, [ctypes.c_void_p, _c_i64, _c_i64, _p_matrix]),
    ("XmLinalg_TransposeView", _c_i32, [_p_matrix, _p_matrix]),
    ("XmLinalg_PanelView", _c_i32, [_p_matrix, _c_i64, _c_i64, _c_i64, _c_i64, _p_matrix]),
    ("XmLinalg_ValidateView", _c_i32, [_p_matrix]),
    ("XmLinalg_ViewAt", _c_i32, [_p_matrix, _c_i64, _c_i64, _p_f64, _p_err]),
    ("XmLinalg_ViewToRowMajor", _c_i32, [_p_matrix, ctypes.c_void_p, _p_err]),
    # ── Special/Elementary.h ─────────────────────────────────────────────────
    ("XmSpecial_Exp", _c_i32, [_c_f64, _p_f64, _p_err]),
    ("XmSpecial_ExpF", _c_i32, [_c_f32, _p_f32, _p_err]),
    ("XmSpecial_Log", _c_i32, [_c_f64, _p_f64, _p_err]),
    ("XmSpecial_LogF", _c_i32, [_c_f32, _p_f32, _p_err]),
    ("XmSpecial_Sin", _c_i32, [_c_f64, _p_f64, _p_err]),
    ("XmSpecial_SinF", _c_i32, [_c_f32, _p_f32, _p_err]),
    ("XmSpecial_Cos", _c_i32, [_c_f64, _p_f64, _p_err]),
    ("XmSpecial_CosF", _c_i32, [_c_f32, _p_f32, _p_err]),
    ("XmSpecial_Tan", _c_i32, [_c_f64, _p_f64, _p_err]),
    ("XmSpecial_TanF", _c_i32, [_c_f32, _p_f32, _p_err]),
    ("XmSpecial_Pow", _c_i32, [_c_f64, _c_f64, _p_f64, _p_err]),
    ("XmSpecial_PowF", _c_i32, [_c_f32, _c_f32, _p_f32, _p_err]),
    # ── Special/ErrorFunction.h ──────────────────────────────────────────────
    ("XmSpecial_Erf", _c_i32, [_c_f64, _p_f64, _p_err]),
    ("XmSpecial_ErfF", _c_i32, [_c_f32, _p_f32, _p_err]),
    ("XmSpecial_Erfc", _c_i32, [_c_f64, _p_f64, _p_err]),
    ("XmSpecial_ErfcF", _c_i32, [_c_f32, _p_f32, _p_err]),
    # ── Special/Gamma.h ──────────────────────────────────────────────────────
    ("XmSpecial_Gamma", _c_i32, [_c_f64, _p_f64, _p_err]),
    ("XmSpecial_GammaF", _c_i32, [_c_f32, _p_f32, _p_err]),
    ("XmSpecial_LGamma", _c_i32, [_c_f64, _p_f64, _p_err]),
    ("XmSpecial_LGammaF", _c_i32, [_c_f32, _p_f32, _p_err]),
    # ── Special/Zeta.h ───────────────────────────────────────────────────────
    ("XmSpecial_Zeta", _c_i32, [_c_f64, _p_f64, _p_err]),
    ("XmSpecial_Eta", _c_i32, [_c_f64, _p_f64, _p_err]),
    # ── Special/Constants.h ──────────────────────────────────────────────────
    ("XmSpecial_ConstPi", _c_i32, [_p_const, _p_err]),
    ("XmSpecial_ConstE", _c_i32, [_p_const, _p_err]),
    ("XmSpecial_ConstEuler", _c_i32, [_p_const, _p_err]),
    # ── Arith/BigInt.h （两段式 cap 家族）───────────────────────────────────
    ("XmBigInt_FromI64", _c_i32, [_c_i64, _p_void]),
    ("XmBigInt_Release", _c_i32, [ctypes.c_void_p]),
    ("XmBigInt_ToStr", _c_i32, [ctypes.c_void_p, ctypes.c_void_p, _c_sz, _p_sz]),
    # ── Arith/Rational.h （两段式 cap 家族）──────────────────────────────────
    ("XmRational_FromInts", _c_i32, [_c_i64, _c_i64, _p_void]),
    ("XmRational_Release", _c_i32, [ctypes.c_void_p]),
    ("XmRational_ToStr", _c_i32, [ctypes.c_void_p, ctypes.c_void_p, _c_sz, _p_sz]),
)

#: 符号名清单（供自检与 README 的"已覆盖表"引用）
BOUND_SYMBOLS = tuple(name for name, _, _ in _SIGNATURES)


# ═══════════════════════════════════════════════════════════════════════════════
# 6. 共享库加载
# ═══════════════════════════════════════════════════════════════════════════════

#: 环境变量：显式指定共享库路径
ENV_LIBRARY = "XMATH_LIBRARY"
#: 环境变量：共享库搜索目录
ENV_LIBRARY_DIR = "XMATH_LIBRARY_DIR"


def _platform_lib_names():
    """本平台上的候选文件名（按优先级）。"""
    system = platform.system()
    if system == "Windows":
        return ("xmath.dll", "libxmath.dll", "xmath.pyd")
    if system == "Darwin":
        return ("libxmath.dylib", "libxmath.so")
    return ("libxmath.so", "libxmath.so.0", "libxmath.so.0.1")


def _repo_root():
    """仓库根（按本文件位置推导：tools/python/xmath/_core.py → 仓库根）。"""
    here = os.path.dirname(os.path.abspath(__file__))
    return os.path.dirname(os.path.dirname(os.path.dirname(here)))


def _search_dirs():
    """共享库搜索目录（**顺序即优先级**，逐条可查）。"""
    dirs = []
    env_dir = os.environ.get(ENV_LIBRARY_DIR)
    if env_dir:
        dirs.append(env_dir)
    root = _repo_root()
    for rel in (os.path.join("build", "shared"), os.path.join("build", "dev"),
                os.path.join("build", "release"), os.path.join("build", "base")):
        dirs.append(os.path.join(root, rel))
    dirs.append(os.path.join(root, "build"))
    dirs.append(os.getcwd())
    return dirs


def _candidates():
    """候选库路径清单（**逐条可查**，错误信息里会原样列出）。"""
    out = []
    explicit = os.environ.get(ENV_LIBRARY)
    if explicit:
        out.append(explicit)
    names = _platform_lib_names()
    for directory in _search_dirs():
        for name in names:
            out.append(os.path.join(directory, name))
    found = ctypes.util.find_library("xmath")
    if found:
        out.append(found)
    # 去重但保留顺序
    seen = set()
    unique = []
    for item in out:
        if item not in seen:
            seen.add(item)
            unique.append(item)
    return unique


def _load_error_message(candidates):
    lines = ["无法加载 XMath 共享库（ctypes 只能加载**动态库**）。"]
    lines.append("已查找的候选路径（顺序即优先级）：")
    for item in candidates:
        lines.append("  - %s%s" % (item, "" if os.path.exists(item) else "   [不存在]"))
    lines.append("")
    lines.append("为什么找不到：本仓当前的构建体系（cmake/XMathLayers.cmake）**每层一个 STATIC 归档**")
    lines.append("（libxmath_core.a / libxmath_special.a …），**没有共享库目标** ⇒ ctypes 无对象可载。")
    lines.append("")
    lines.append("怎么造出来（在本仓根目录执行，需要 cmake / g++）：")
    lines.append("    python3 tools/python/build_shared.py")
    lines.append("产出：<仓库根>/build/shared/libxmath.so（或按本机平台命名的等价物）")
    lines.append("然后设环境变量指过去：")
    lines.append("    export %s=<仓库根>/build/shared/libxmath.so" % ENV_LIBRARY)
    return "\n".join(lines)


class _Library(object):
    """已加载的共享库 + 符号绑定结果。"""

    def __init__(self, handle, path, missing):
        self.handle = handle
        self.path = path
        self.missing = missing


_LOADED = None
_MISSING = ()


def _bind_symbols(handle):
    """把 `_SIGNATURES` 里的符号绑到模块全局；缺失者收进清单并换成会说明的桩。"""
    missing = []
    module = sys.modules[__name__]
    for name, restype, argtypes in _SIGNATURES:
        if not hasattr(handle, name):
            missing.append(name)
            setattr(module, name, _missing_stub(name))
            continue
        func = getattr(handle, name)
        func.restype = restype
        func.argtypes = argtypes
        setattr(module, name, func)
    return missing


def _missing_stub(name):
    """缺失符号的桩：调用时给出**明确说明**，而不是 `AttributeError`。"""

    def _stub(*_args, **_kwargs):
        raise XmSymbolMissingError(name)

    _stub.__name__ = name
    _stub.__doc__ = "公共入口 %s 在当前共享库中不存在（能力边界）。" % name
    return _stub


#: 符号名集合（`__getattr__` 用；命中即触发懒加载）
_SYMBOL_NAMES = frozenset(name for name, _, _ in _SIGNATURES)


def __getattr__(name):
    """PEP 562：首次取用某个公共入口符号时**顺带完成加载**。

    @note 为什么需要：本包的符号是**加载时**批量绑定的（`restype`/`argtypes`
       必须逐个显式声明，R2）⇒ 若不懒加载，调用方在"取第一个符号"时就会撞上
       `AttributeError` 而不是"可操作的加载错误信息"（R5/R6）。
    @note 命中 `_SYMBOL_NAMES` ⇒ 触发加载后返回绑定好的符号；否则照常抛
       `AttributeError`（**不**把"打错字"伪装成"加载失败"）。
    """
    if name in _SYMBOL_NAMES:
        load_library()
        return globals()[name]
    raise AttributeError("module %r has no attribute %r" % (__name__, name))


def load_library(path=None):
    """加载 XMath 共享库；成功返回 `ctypes.CDLL`。

    @param[in] path 显式路径（**优先于** `XMATH_LIBRARY` 环境变量）。
    @raise XmLibraryError 加载失败（错误信息含**已查找的候选路径**与**补救办法**）。
    @note 查找顺序：`path` → `XMATH_LIBRARY` → `XMATH_LIBRARY_DIR` → 仓库内
       `build/{shared,dev,release,base}` → 当前工作目录 → 系统库搜索路径。
    """
    global _LOADED, _MISSING
    if path is None and _LOADED is not None:
        return _LOADED.handle

    candidates = [path] if path else _candidates()
    tried = []
    last_error = None
    for candidate in candidates:
        if not candidate:
            continue
        tried.append(candidate)
        try:
            handle = ctypes.CDLL(candidate)
        except OSError as exc:
            last_error = exc
            continue
        missing = _bind_symbols(handle)
        _LOADED = _Library(handle, candidate, tuple(missing))
        _MISSING = tuple(missing)
        if missing:
            sys.stderr.write(
                "[xmath] 共享库已加载：%s\n"
                "[xmath] ⚠ 以下公共入口在当前构型中不存在（能力边界，%d 件）：\n%s\n"
                % (candidate, len(missing), "".join("    - %s\n" % s for s in missing)))
        return handle

    message = _load_error_message(tried)
    if last_error is not None:
        message += "\n\n最后一次加载器的原话：%s" % last_error
    raise XmLibraryError(message)


def library():
    """取已加载的共享库（**懒加载**：首次调用时才加载，失败信息完整）。"""
    if _LOADED is None:
        return load_library()
    return _LOADED.handle


def missing_symbols():
    """当前共享库中**缺失**的公共入口清单（空元组 = 全部可用）。"""
    if _LOADED is None:
        return tuple()
    return _MISSING


def library_path():
    """已加载共享库的路径（未加载时返回 `None`）。"""
    return None if _LOADED is None else _LOADED.path


# ═══════════════════════════════════════════════════════════════════════════════
# 7. 状态码处理
# ═══════════════════════════════════════════════════════════════════════════════

def status_text(status):
    """取错误码的稳定文本（走公共入口 `XmStatus_Text`；库未加载时用本地表）。"""
    try:
        raw = XmStatus_Text(int(status))
    except (XmLibraryError, XmSymbolMissingError):
        return STATUS_NAMES.get(int(status), "XM_STATUS_UNKNOWN(%d)" % int(status))
    if raw is None:
        return STATUS_NAMES.get(int(status), "XM_STATUS_UNKNOWN(%d)" % int(status))
    return raw.decode("utf-8", "replace")


def status_severity(status):
    """取错误码严重级（0 NONE / 1 MILD / 2 SERIOUS / 3 FATAL）。"""
    try:
        return int(XmStatus_Severity(int(status)))
    except (XmLibraryError, XmSymbolMissingError):
        return XM_SEV_SERIOUS


def raise_for_status(status, context=""):
    """`XM_OK` ⇒ 原样返回；其它码 ⇒ 抛对应异常类。"""
    code = int(status)
    if code == XM_OK:
        return code
    exc_type = STATUS_EXCEPTIONS.get(code, XmError)
    text = status_text(code)
    if context:
        text = "%s: %s" % (context, text)
    raise exc_type(code, text)


def check_status(status, context=""):
    """`raise_for_status` 的别名（读起来更像断言）。"""
    return raise_for_status(status, context)
