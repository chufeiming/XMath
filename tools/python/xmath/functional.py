#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/python/xmath/functional.py
模块:   l11-platform（Python ctypes 绑定层） / functional（面向用户的函数式 API）
职责:   把冻结的 C ABI 数值入口包成 Pythonic 的函数，返回 (value, err_bound, cert)
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **R1 每个函数返回三元组 `(value, err_bound, cert)`，失败时抛对应异常**：这直接
   对应 03 篇 §8 范式 1 的"值出参 + `XmErrBound` 出参"与 §4 的"可判定性四态"，
   把**误差界与可判定性一起交到调用方手里**，而不是只给一个数（03 篇 §1 的立论）。

   **R2 `cert` 的来源必须诚实**：本仓多数数值入口的 C ABI **不产出** `XmCert`
   出参 ⇒ 绑定层对这些入口**如实返回 `Cert.UNVERIFIED`**（03 篇 §4：UNVERIFIED 是
   "普通浮点路径的默认态（无可认证依据）"）⇒ **不**由误差界反推 `EXACT`
   （那会是自己发明契约，违反 AGENTS.md 第 2 条）。产出 `XmCert` 的判定类入口
   才返回真实状态。

   **R3 f32 与 f64 **两套都暴露，不混**：公共头里 f32 入口带 `F` 后缀、f64 无后缀
   （03 篇 §2.1）⇒ 绑定层用 `foo`（f64）/ `foo_f32`（f32）成对暴露，**不自动提升**
   精度档（提升会改变数值语义）。

   **R4 两段式（Ask）模式封装成自动扩容的 helper**：公共头的两段式入口形如
   `F(..., buf, cap, len*)`，`cap` 不足 ⇒ 返回 `XM_OVERFLOW` 并**写需求数**
   （22 篇 §3.1 的 E1 例外）⇒ helper 的流程是"先查容量 → 再分配 → 再填充"，
   **`XM_OVERFLOW` 自动扩容重试**。⚠ **前缀事实如实暴露**：E1 允许库在溢出时写入
   `min(cap, 需求)` 个前缀字节，但**调用方不得依赖其内容** ⇒ helper **每次尝试
   都重新分配缓冲**，溢出那次的缓冲**直接丢弃**（`prefix_discarded=True`），
   最终返回的字节**只来自 `XM_OK` 那一次**。

   **R5 覆盖范围小而诚实**：本模块只包已冻结的、**已实现**的入口；未覆盖的入口
   **不在此处假装存在**（清单见 README 的"未覆盖清单"）。
依赖:   同仓 tools/python/xmath/_core.py（仅标准库）
导出:   NumericResult / ConstResult / TwoStageResult / TwoStageDiagnostics；
        exp/log/sin/cos/tan/pow（及 _f32）；erf/erfc（及 _f32）；gamma/lgamma（及 _f32）；
        zeta/eta；const_pi/const_e/const_euler；
        bigint_from_i64/bigint_to_str/rational_from_ints/rational_to_str；
        two_stage_bytes；version/build_info/capabilities
不变量: 1) 成功 ⇒ 返回 (value, err_bound, cert)，且 `err_bound` 恒来自库写出的出参；
        2) 失败 ⇒ 抛**对应状态码**的异常类，且**不返回任何半成品**；
        3) 不改写、也不"推断"库给出的误差界与可判定性。
线程:   只读（无共享可变状态）
变更:
   2026-10-25  rev1  初版（28 篇 Q-01 裁定：零依赖 ctypes 绑定层）。
==============================================================================*/
"""

import ctypes

from . import _core
from ._core import Cert, ErrBound, XmErrBoundC, XM_OK, XM_OVERFLOW

# ═══════════════════════════════════════════════════════════════════════════════
# 结果类型
# ═══════════════════════════════════════════════════════════════════════════════

class NumericResult(tuple):
    """数值入口的返回值：`(value, err_bound, cert)`。

    @note 用 `tuple` 子类而非 `NamedTuple`：本仓支持 Python 3.8+，`NamedTuple`
       的类型注解语法在 3.8 上对 `tuple` 子类不友好 ⇒ 直接继承 `tuple` 并暴露
       具名属性，**解包行为与普通三元组完全一致**（`v, e, c = gamma(5)` 可用）。
    """

    __slots__ = ()

    def __new__(cls, value, err, cert):
        return tuple.__new__(cls, (value, err, cert))

    @property
    def value(self):
        """近似值（f64 或 f32，取决于入口档位）。"""
        return self[0]

    @property
    def err(self):
        """误差界（`ErrBound` 只读视图）。"""
        return self[1]

    @property
    def cert(self):
        """可判定性（`Cert`；无 `XmCert` 出参的入口恒为 `UNVERIFIED`）。"""
        return self[2]

    def __repr__(self):
        return "NumericResult(value=%r, err=%r, cert=%s)" % (
            self[0], self[1], Cert.name_of(self[2]))


class ConstResult(tuple):
    """常量入口的返回值：`(value, err_bound, digits)`。

    @note `digits` 是**库拥有的十进制真值串**（≥ 100 位有效数字，只读）。
       ⚠ `digits` **不是**误差界的替代品：只取 `value` 时必须经 `err` 知道其误差
       （28 篇 D-84 ③）。
    """

    __slots__ = ()

    def __new__(cls, value, err, digits):
        return tuple.__new__(cls, (value, err, digits))

    @property
    def value(self):
        """f64 视图（正确舍入）。"""
        return self[0]

    @property
    def err(self):
        """误差界（`ErrBound`）。"""
        return self[1]

    @property
    def digits(self):
        """十进制真值串（`str`，库拥有，只读）。"""
        return self[2]

    def __repr__(self):
        return "ConstResult(value=%r, err=%r)" % (self[0], self[1])


class TwoStageDiagnostics(tuple):
    """两段式 helper 的诊断量（如实暴露 `XM_OVERFLOW` 的存在与前缀处置）。"""

    __slots__ = ()

    def __new__(cls, required_len, attempts, overflow_retries, prefix_discarded):
        return tuple.__new__(cls, (required_len, attempts, overflow_retries,
                                   prefix_discarded))

    @property
    def required_len(self):
        """库报告的需求长度（字节数，不含结尾 '\\0'）。"""
        return self[0]

    @property
    def attempts(self):
        """总尝试次数。"""
        return self[1]

    @property
    def overflow_retries(self):
        """因 `XM_OVERFLOW` 而重试的次数（0 = 一次到位）。"""
        return self[2]

    @property
    def prefix_discarded(self):
        """是否发生过"库写了前缀但我们丢弃"的溢出尝试。"""
        return self[3]

    def __repr__(self):
        return ("TwoStageDiagnostics(required_len=%d, attempts=%d, "
                "overflow_retries=%d, prefix_discarded=%s)"
                % (self[0], self[1], self[2], self[3]))


class TwoStageResult(tuple):
    """两段式 helper 的返回值：`(data, diagnostics)`。"""

    __slots__ = ()

    def __new__(cls, data, diagnostics):
        return tuple.__new__(cls, (data, diagnostics))

    @property
    def data(self):
        """**只来自 `XM_OK` 那一次**的字节。"""
        return self[0]

    @property
    def diagnostics(self):
        """诊断量（`TwoStageDiagnostics`）。"""
        return self[1]

    def __repr__(self):
        return "TwoStageResult(len=%d, %r)" % (len(self[0]), self[1])


# ═══════════════════════════════════════════════════════════════════════════════
# 内部：标量入口的通用包装
# ═══════════════════════════════════════════════════════════════════════════════

def _scalar_f64(symbol, *args):
    """f64 标量入口 → `NumericResult`。

    @note 出参在**失败时不被写入**（22 篇 §3.1）⇒ 这里每次都新建出参缓冲，
       失败即抛 ⇒ 调用方拿不到半成品。
    """
    value = ctypes.c_double(0.0)
    err = XmErrBoundC()
    status = getattr(_core, symbol)(*args, ctypes.byref(value), ctypes.byref(err))
    _core.raise_for_status(status, context=symbol)
    return NumericResult(value.value, ErrBound.from_c(err), Cert.UNVERIFIED)


def _scalar_f32(symbol, *args):
    """f32 标量入口 → `NumericResult`（值以 Python `float` 承载 f32 精度）。"""
    value = ctypes.c_float(0.0)
    err = XmErrBoundC()
    status = getattr(_core, symbol)(*args, ctypes.byref(value), ctypes.byref(err))
    _core.raise_for_status(status, context=symbol)
    return NumericResult(value.value, ErrBound.from_c(err), Cert.UNVERIFIED)


# ═══════════════════════════════════════════════════════════════════════════════
# 特殊函数（L7）
# ═══════════════════════════════════════════════════════════════════════════════

def exp(x):
    """e^x（f64）。失败抛对应状态码异常。"""
    return _scalar_f64("XmSpecial_Exp", float(x))


def exp_f32(x):
    """e^x（f32 档）。"""
    return _scalar_f32("XmSpecial_ExpF", float(x))


def log(x):
    """自然对数（f64）。"""
    return _scalar_f64("XmSpecial_Log", float(x))


def log_f32(x):
    """自然对数（f32 档）。"""
    return _scalar_f32("XmSpecial_LogF", float(x))


def sin(x):
    """正弦（f64）。"""
    return _scalar_f64("XmSpecial_Sin", float(x))


def sin_f32(x):
    """正弦（f32 档）。"""
    return _scalar_f32("XmSpecial_SinF", float(x))


def cos(x):
    """余弦（f64）。"""
    return _scalar_f64("XmSpecial_Cos", float(x))


def cos_f32(x):
    """余弦（f32 档）。"""
    return _scalar_f32("XmSpecial_CosF", float(x))


def tan(x):
    """正切（f64）。"""
    return _scalar_f64("XmSpecial_Tan", float(x))


def tan_f32(x):
    """正切（f32 档）。"""
    return _scalar_f32("XmSpecial_TanF", float(x))


def pow(x, y):
    """x^y（f64；走公共入口，**不**用 Python 的 `**` 语义）。"""
    return _scalar_f64("XmSpecial_Pow", float(x), float(y))


def pow_f32(x, y):
    """x^y（f32 档）。"""
    return _scalar_f32("XmSpecial_PowF", float(x), float(y))


def erf(x):
    """误差函数 erf（f64）。"""
    return _scalar_f64("XmSpecial_Erf", float(x))


def erf_f32(x):
    """误差函数 erf（f32 档）。"""
    return _scalar_f32("XmSpecial_ErfF", float(x))


def erfc(x):
    """互补误差函数 erfc（f64）。"""
    return _scalar_f64("XmSpecial_Erfc", float(x))


def erfc_f32(x):
    """互补误差函数 erfc（f32 档）。"""
    return _scalar_f32("XmSpecial_ErfcF", float(x))


def gamma(x):
    """Gamma 函数（f64）。"""
    return _scalar_f64("XmSpecial_Gamma", float(x))


def gamma_f32(x):
    """Gamma 函数（f32 档）。"""
    return _scalar_f32("XmSpecial_GammaF", float(x))


def lgamma(x):
    """log|Gamma|（f64）。"""
    return _scalar_f64("XmSpecial_LGamma", float(x))


def lgamma_f32(x):
    """log|Gamma|（f32 档）。"""
    return _scalar_f32("XmSpecial_LGammaF", float(x))


def zeta(s):
    """Riemann ζ（f64；公共面**只有 f64 档**，本仓未提供 ζ 的 f32 入口）。"""
    return _scalar_f64("XmSpecial_Zeta", float(s))


def eta(s):
    """Dirichlet η（f64）。"""
    return _scalar_f64("XmSpecial_Eta", float(s))


def _const(symbol):
    """常量入口（双段存储视图）。"""
    out = _core.XmMathConst()
    out.structSize = ctypes.sizeof(_core.XmMathConst)
    err = XmErrBoundC()
    status = getattr(_core, symbol)(ctypes.byref(out), ctypes.byref(err))
    _core.raise_for_status(status, context=symbol)
    digits = out.digits.decode("ascii", "replace") if out.digits else ""
    return ConstResult(out.value, ErrBound.from_c(err), digits)


def const_pi():
    """π 的双段视图（f64 视图 + ≥100 位十进制真值串）。"""
    return _const("XmSpecial_ConstPi")


def const_e():
    """e 的双段视图。"""
    return _const("XmSpecial_ConstE")


def const_euler():
    """Euler–Mascheroni 常数 γ 的双段视图。"""
    return _const("XmSpecial_ConstEuler")


# ═══════════════════════════════════════════════════════════════════════════════
# 两段式（Ask）模式
# ═══════════════════════════════════════════════════════════════════════════════

def two_stage_bytes(call, initial_cap=0, max_retries=8):
    """两段式（Ask）字节读取器：**查容量 → 分配 → 填充**，`XM_OVERFLOW` 自动扩容重试。

    @param[in] call 适配器：`call(buf, cap) -> (status, required_len)`。
           `buf` 是 `ctypes` 字符缓冲、`cap` 是 `size_t` 容量；适配器负责调用
           具体的 C 入口并把 `*len` 出参读出来。
    @param[in] initial_cap 首次尝试用的容量（**故意调小**即可观察到扩容重试）。
    @param[in] max_retries 扩容重试上限（超过 ⇒ 抛 `XmOverflowError`）。
    @return `TwoStageResult(data, diagnostics)`；`data` **只来自 `XM_OK` 那一次**。
    @note **前缀事实如实暴露**：22 篇 §3.1 的 E1 允许库在 `XM_OVERFLOW` 时写入
       `min(cap, 需求)` 个前缀字节，但调用方**不得依赖其内容** ⇒ 本 helper
       **每次尝试都重新分配缓冲**，溢出那次的缓冲直接丢弃 ⇒
       `diagnostics.prefix_discarded` 如实告知是否发生过这件事。
    @raise XmOverflowError 重试次数用尽。
    @raise XmError 其它状态码 ⇒ 对应异常类。
    """
    required = int(initial_cap)
    attempts = 0
    overflow_retries = 0
    while attempts <= max_retries:
        attempts += 1
        cap = required
        # ⚠ 每次尝试都**新分配**缓冲 ⇒ 溢出那次的字节绝不进入结果。
        buf = ctypes.create_string_buffer(cap + 1 if cap > 0 else 1)
        status, reported = call(buf, cap)
        if status == XM_OK:
            if cap == 0:
                # 形态①：容量查询 —— `reported` 是**需求长度**，本次**没写任何字节**。
                required = int(reported)
                if required == 0:
                    diagnostics = TwoStageDiagnostics(0, attempts, overflow_retries,
                                                      overflow_retries > 0)
                    return TwoStageResult(b"", diagnostics)
                continue
            data = bytes(buf.raw[:reported])
            diagnostics = TwoStageDiagnostics(reported, attempts, overflow_retries,
                                              overflow_retries > 0)
            return TwoStageResult(data, diagnostics)
        if status == XM_OVERFLOW:
            # 形态②：E1 —— 溢出**必须**写需求数（22 篇 §3.1）⇒ 缺失即契约违规。
            if reported <= 0:
                raise _core.XmOverflowError(
                    status, "两段式入口返回 XM_OVERFLOW 但未写需求数（违反 22 篇 §3.1 的 E1）")
            required = int(reported)
            overflow_retries += 1
            continue
        _core.raise_for_status(status, context="two-stage")
    raise _core.XmOverflowError(
        status, "两段式入口在 %d 次扩容重试后仍返回 XM_OVERFLOW" % overflow_retries)


def _check_int64(value, what):
    """入参必须是 **int64 可表示**的整数：ctypes 的 `c_int64` 会**静默截断**。

    @note AGENTS.md 禁"隐式窄化" ⇒ 这里在 Python 侧**先判**再传 ⇒ 越界值直接
       抛 `ValueError`，而不是被静默截断成一个"看起来合理"的错值。
    """
    ivalue = int(value)
    if not (-(2 ** 63) <= ivalue < 2 ** 63):
        raise ValueError("%s 超出 int64 可表示范围（%d）⇒ 拒绝隐式窄化"
                         % (what, ivalue))
    return ivalue


def bigint_from_i64(value):
    """由 int64 构造任意精度整数句柄（**调用方负责释放**：见 `bigint_release`）。

    @note 入参必须是 **int64 可表示**的整数；越界 ⇒ `ValueError`（拒绝隐式窄化）。
    """
    handle = ctypes.c_void_p()
    status = _core.XmBigInt_FromI64(_check_int64(value, "bigint_from_i64 的值"),
                                    ctypes.byref(handle))
    _core.raise_for_status(status, context="XmBigInt_FromI64")
    return handle


def bigint_release(handle):
    """释放任意精度整数句柄（空指针安全）。"""
    status = _core.XmBigInt_Release(handle)
    _core.raise_for_status(status, context="XmBigInt_Release")
    return None


def rational_from_ints(num, den):
    """由分子/分母构造有理数句柄（**调用方负责释放**：见 `rational_release`）。

    @note 两个入参都必须是 **int64 可表示**的整数；越界 ⇒ `ValueError`。
    """
    handle = ctypes.c_void_p()
    status = _core.XmRational_FromInts(_check_int64(num, "分子"),
                                        _check_int64(den, "分母"),
                                        ctypes.byref(handle))
    _core.raise_for_status(status, context="XmRational_FromInts")
    return handle


def rational_release(handle):
    """释放有理数句柄（空指针安全）。"""
    status = _core.XmRational_Release(handle)
    _core.raise_for_status(status, context="XmRational_Release")
    return None


def bigint_to_str_detailed(handle, initial_cap=0, max_retries=8):
    """任意精度整数 → 十进制文本（**带诊断量**，用于观察扩容重试与前缀处置）。"""
    def call(buf, cap):
        length = ctypes.c_size_t(0)
        status = _core.XmBigInt_ToStr(handle, buf, cap, ctypes.byref(length))
        return status, length.value

    return two_stage_bytes(call, initial_cap=initial_cap, max_retries=max_retries)


def bigint_to_str(handle, initial_cap=0, max_retries=8):
    """任意精度整数 → 十进制文本（`str`）。

    @note 公共面**不写结尾的 '\\0'**，需求长度**不含** '\\0' ⇒ 返回值按实际长度
       解码，不做 NUL 截断假设。
    """
    result = bigint_to_str_detailed(handle, initial_cap=initial_cap,
                                    max_retries=max_retries)
    return result.data.decode("ascii", "replace")


def rational_to_str_detailed(handle, initial_cap=0, max_retries=8):
    """有理数 → 十进制文本（**带诊断量**；格式 `分子/分母`，分母为 1 时只输出分子）。"""
    def call(buf, cap):
        length = ctypes.c_size_t(0)
        status = _core.XmRational_ToStr(handle, buf, cap, ctypes.byref(length))
        return status, length.value

    return two_stage_bytes(call, initial_cap=initial_cap, max_retries=max_retries)


def rational_to_str(handle, initial_cap=0, max_retries=8):
    """有理数 → 十进制文本（`str`）。"""
    result = rational_to_str_detailed(handle, initial_cap=initial_cap,
                                      max_retries=max_retries)
    return result.data.decode("ascii", "replace")


# ═══════════════════════════════════════════════════════════════════════════════
# 版本与能力
# ═══════════════════════════════════════════════════════════════════════════════

def version():
    """库版本三元组 `(major, minor, patch)`。"""
    major = ctypes.c_int32(0)
    minor = ctypes.c_int32(0)
    patch = ctypes.c_int32(0)
    _core.XmVersion_Ask(ctypes.byref(major), ctypes.byref(minor), ctypes.byref(patch))
    return (major.value, minor.value, patch.value)


def build_info():
    """构建信息（版本 / ABI 版本 / 浮点策略 / 编译器 / 构建类型 / 构建日期）。"""
    info = _core.XmBuildInfo()
    info.structSize = ctypes.sizeof(_core.XmBuildInfo)
    status = _core.XmVersion_AskBuild(ctypes.byref(info))
    _core.raise_for_status(status, context="XmVersion_AskBuild")
    return {
        "major": info.major,
        "minor": info.minor,
        "patch": info.patch,
        "abi_version": info.abiVersion,
        "fp_policy": int(info.fpPolicy),
        "compiler": info.compiler.decode("utf-8", "replace") if info.compiler else "",
        "build_type": info.buildType.decode("utf-8", "replace") if info.buildType else "",
        "build_date": info.buildDate.decode("utf-8", "replace") if info.buildDate else "",
    }


def capabilities():
    """运行时能力集（平台层快照）。"""
    caps = _core.XmPlatformCaps()
    caps.structSize = ctypes.sizeof(_core.XmPlatformCaps)
    status = _core.XmPlatform_Capabilities(ctypes.byref(caps))
    _core.raise_for_status(status, context="XmPlatform_Capabilities")
    return {
        "version": caps.version,
        "features": caps.features,
        "backends": caps.backends,
        "tier_f32": caps.tierF32,
        "tier_f64": caps.tierF64,
        "tier_long_double": caps.tierLongDouble,
    }
