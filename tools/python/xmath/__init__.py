r"""
XMath — 工业级数学库内核引擎
文件:   tools/python/xmath/__init__.py
模块:   l11-platform（Python ctypes 绑定层） / 包入口
职责:   对外暴露异常类、只读误差界、可判定性、函数式 API 与 C-09 语义接缝
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **R1 本包是"零依赖"的**：只用 Python 标准库（`ctypes` / `enum` / `decimal` …），
   **不引入任何第三方绑定框架**（pybind11 / nanobind / Cython 全部是第三方依赖 ⇒
   违反 ADR-3「零强制外部依赖」与 AGENTS.md 的依赖禁令；28 篇 §2 的 **Q-01 裁定**
   就是"改为提供零依赖的 ctypes 绑定层"）。

   **R2 本包**不进入公共 ABI**：它只是"已冻结 C ABI 的一个消费者"，不新增、不改
   签名、不暴露私有符号（28 篇 Q-01：落在 `tools/python/`，不进公共 ABI）。

   **R3 加载是懒的**：`import xmath` **不**碰共享库 ⇒ 没装库也能 import（例如
   只读文档、只读覆盖清单）；第一次真正调用时才加载，失败时给出**可操作**的
   错误信息（见 `_core.load_library`）。

   **R4 覆盖范围小而诚实**：本包**只**暴露已冻结且**已实现**的入口；未覆盖的
   能力**不在此处假装存在**（清单见 `tools/python/README.md` 的"未覆盖清单"）。
依赖:   同仓 tools/python/xmath/_core.py、functional.py、binding.py（仅标准库）
导出:   本模块列出的全部名字（异常类 / ErrBound / Cert / DType / 函数式 API /
        C-09 接缝 / 库加载入口）
不变量: 1) `import xmath` 不加载共享库（懒加载）；
        2) 本包不引入第三方依赖；
        3) 成功 ⇒ (value, err_bound, cert)；失败 ⇒ 对应状态码的异常类。
线程:   只读
变更:
   2026-10-25  rev1  初版（28 篇 Q-01 裁定：零依赖 ctypes 绑定层）。
==============================================================================*/
"""

from ._core import (  # noqa: F401
    Cert,
    DType,
    ErrBound,
    XmBadParamError,
    XmBindingLease,
    XmConvergenceError,
    XmDomainError,
    XmError,
    XmInvalidStateError,
    XmLibraryError,
    XmNotImplementedError,
    XmNumericError,
    XmOutOfMemoryError,
    XmOverflowError,
    XmPrecisionError,
    XmSymbolMissingError,
    XmUnsupportedError,
    load_library,
    library,
    library_path,
    missing_symbols,
    raise_for_status,
    status_severity,
    status_text,
)
from . import binding, coverage, functional  # noqa: F401
from .binding import (  # noqa: F401
    ArrayView,
    BorrowedLease,
    WriteRequestRejected,
    as_contiguous,
    lease_readonly,
    make_view,
    request_write,
    value_copy,
)
from .functional import (  # noqa: F401
    ConstResult,
    NumericResult,
    TwoStageDiagnostics,
    TwoStageResult,
    bigint_from_i64,
    bigint_release,
    bigint_to_str,
    bigint_to_str_detailed,
    build_info,
    capabilities,
    const_e,
    const_euler,
    const_pi,
    cos,
    cos_f32,
    erf,
    erf_f32,
    erfc,
    erfc_f32,
    eta,
    exp,
    exp_f32,
    gamma,
    gamma_f32,
    lgamma,
    lgamma_f32,
    log,
    log_f32,
    pow,
    pow_f32,
    rational_from_ints,
    rational_release,
    rational_to_str,
    rational_to_str_detailed,
    sin,
    sin_f32,
    tan,
    tan_f32,
    two_stage_bytes,
    version,
    zeta,
)

#: 本绑定层的版本（与库版本 `version()` 无关；本层**不进公共 ABI**）。
BINDING_VERSION = "0.1.0"

__all__ = [
    # 状态码与异常
    "XmError", "XmBadParamError", "XmOutOfMemoryError", "XmNotImplementedError",
    "XmOverflowError", "XmDomainError", "XmConvergenceError", "XmPrecisionError",
    "XmNumericError", "XmUnsupportedError", "XmInvalidStateError",
    "XmLibraryError", "XmSymbolMissingError", "WriteRequestRejected",
    # 值对象
    "ErrBound", "Cert", "DType", "NumericResult", "ConstResult",
    "TwoStageResult", "TwoStageDiagnostics", "ArrayView", "BorrowedLease",
    # 库加载
    "load_library", "library", "library_path", "missing_symbols",
    "raise_for_status", "status_text", "status_severity",
    # 函数式 API
    "exp", "exp_f32", "log", "log_f32", "sin", "sin_f32", "cos", "cos_f32",
    "tan", "tan_f32", "pow", "pow_f32", "erf", "erf_f32", "erfc", "erfc_f32",
    "gamma", "gamma_f32", "lgamma", "lgamma_f32", "zeta", "eta",
    "const_pi", "const_e", "const_euler",
    "bigint_from_i64", "bigint_release", "bigint_to_str", "bigint_to_str_detailed",
    "rational_from_ints", "rational_release", "rational_to_str",
    "rational_to_str_detailed", "two_stage_bytes",
    "version", "build_info", "capabilities",
    # C-09 语义接缝
    "make_view", "lease_readonly", "value_copy", "as_contiguous", "request_write",
    # 子模块
    "binding", "coverage", "functional", "BINDING_VERSION",
]
