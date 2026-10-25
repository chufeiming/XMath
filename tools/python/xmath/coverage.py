r"""
XMath — 工业级数学库内核引擎
文件:   tools/python/xmath/coverage.py
模块:   l11-platform（Python ctypes 绑定层） / coverage（覆盖范围自述）
职责:   绑定面的"已覆盖 / 未覆盖"清单 —— 自检报告与 README 的**唯一真值源**
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **R1 覆盖范围必须"小而诚实"**：28 篇 Q-01 裁定的是"零依赖 ctypes 绑定层"这条
   路线，**不是**"把 1052 条承诺全部包一遍"⇒ 本清单**逐条**列出已绑族与未绑族，
   未绑族**给出理由**（"没做" ≠ "做不了"）⇒ 避免"假装全覆盖"。

   **R2 清单与绑定面同源**：已覆盖族里的每个入口名都必须是 `_core._SIGNATURES`
   里真实存在的符号 ⇒ 自检会**逐条核对**（不一致即判红）⇒ 清单不会与代码漂移。

   **R3 未覆盖项一律带理由**：理由分三类——① 公共 ABI **无**此入口（绑定层不得
   自造入口，Q-01 只消费已冻结的 C ABI）；② 公共 ABI 有，但本波**未纳入**
   （覆盖面取舍）；③ 公共 ABI 有但**不适用**于本绑定层（如多精度句柄的完整算术族）。

依赖:   同仓 tools/python/xmath/_core.py（仅标准库）
导出:   COVERED / NOT_COVERED / COVERAGE_NOTES
不变量: 1) COVERED 里的入口名都在 `_core._SIGNATURES` 内；
        2) NOT_COVERED 的每一项都有理由（非空字符串）。
线程:   只读
变更:
   2026-10-25  rev1  初版（28 篇 Q-01 裁定：零依赖 ctypes 绑定层）。
==============================================================================*/
"""

from . import _core

#: 已覆盖族：(族名, 该族已绑的公共入口名列表, 说明)
COVERED = (
    ("Core/Status",
     ["XmStatus_Text", "XmStatus_Severity", "XmStatus_Segment", "XmStatus_Number"],
     "状态码自述：文本 / 严重级 / 段号 / 段内序号（异常类的信息源）。"),
    ("Core/Version",
     ["XmVersion_Ask", "XmVersion_AskBuild"],
     "版本三元组与构建信息（ABI 版本 / 浮点策略 / 编译器 / 构建类型）。"),
    ("Platform/Capability",
     ["XmPlatform_Capabilities", "XmPlatform_BackendCapability"],
     "运行时能力集（特性位 / 后端位 / 精度档）。"),
    ("Platform/Array",
     ["XmPlatform_MakeArrayView", "XmPlatform_ValidateArrayView",
      "XmPlatform_ArrayElementCount", "XmPlatform_ArrayBytes",
      "XmPlatform_ArraySlice", "XmPlatform_ArrayPermute",
      "XmPlatform_ArrayReshape", "XmPlatform_ArrayExpandDims",
      "XmPlatform_ArraySqueeze", "XmPlatform_ArrayBroadcastTo",
      "XmPlatform_ArrayAsContiguousCopy", "XmPlatform_ArrayCastBytes",
      "XmPlatform_ArrayCastCopy", "XmPlatform_ArrayViewRelease"],
     "stride 视图与容器（零拷贝视图类操作 + 名字带 `_Copy` 的必然拷贝类操作）。"),
    ("Platform/Binding",
     ["XmPlatform_BindingLeaseView", "XmPlatform_BindingCheckLease",
      "XmPlatform_BindingRequestWrite", "XmPlatform_BindingValueCopy"],
     "**C-09 语义接缝**：只读借用（零拷贝）/ 值语义副本 / 写入恒拒。"),
    ("Linalg/Matrix",
     ["XmLinalg_MakeRowMajorView", "XmLinalg_MakeColMajorView",
      "XmLinalg_TransposeView", "XmLinalg_PanelView", "XmLinalg_ValidateView",
      "XmLinalg_ViewAt", "XmLinalg_ViewToRowMajor"],
     "稠密矩阵视图（行/列主序、转置、panel、元素读取、物化）。"),
    ("Special/Elementary",
     ["XmSpecial_Exp", "XmSpecial_ExpF", "XmSpecial_Log", "XmSpecial_LogF",
      "XmSpecial_Sin", "XmSpecial_SinF", "XmSpecial_Cos", "XmSpecial_CosF",
      "XmSpecial_Tan", "XmSpecial_TanF", "XmSpecial_Pow", "XmSpecial_PowF"],
     "初等函数（f64 与 f32 **两套都暴露**，不自动提升精度档）。"),
    ("Special/ErrorFunction",
     ["XmSpecial_Erf", "XmSpecial_ErfF", "XmSpecial_Erfc", "XmSpecial_ErfcF"],
     "误差函数与互补误差函数（f64 / f32）。"),
    ("Special/Gamma",
     ["XmSpecial_Gamma", "XmSpecial_GammaF",
      "XmSpecial_LGamma", "XmSpecial_LGammaF"],
     "Gamma 与 log|Gamma|（f64 / f32）。"),
    ("Special/Zeta",
     ["XmSpecial_Zeta", "XmSpecial_Eta"],
     "Riemann ζ 与 Dirichlet η（**公共面只有 f64 档**）。"),
    ("Special/Constants",
     ["XmSpecial_ConstPi", "XmSpecial_ConstE", "XmSpecial_ConstEuler"],
     "双段常量视图（f64 视图 + ≥100 位十进制真值串）。"),
    ("Arith/BigInt",
     ["XmBigInt_FromI64", "XmBigInt_Release", "XmBigInt_ToStr"],
     "任意精度整数：**两段式（Ask）**十进制转换的完整往返（构造 / 转串 / 释放）。"),
    ("Arith/Rational",
     ["XmRational_FromInts", "XmRational_Release", "XmRational_ToStr"],
     "有理数：**两段式（Ask）**十进制转换的完整往返。"),
)

#: 未覆盖项：(项名, 理由)
NOT_COVERED = (
    ("矩阵-向量乘 / 矩阵-矩阵乘",
     "**公共 ABI 里没有这两个入口**（实测 grep `include/XMath/Linalg/**`：无 "
     "`MatVec` / `MatMul`）⇒ 绑定层**不得自造入口**（Q-01：只消费已冻结的 C ABI）。"
     " ⇒ 需要矩阵乘法的调用方目前**只能**用 Linalg 的分解入口（LU / Cholesky / QR）"
     "间接达成，或等公共面增项。"),
    ("L4 稀疏矩阵族（Sparse/*）",
     "**取舍**：本波优先保证「已绑族的正确性」⇒ 稀疏族未纳入（理由：覆盖面取舍，"
     "不是能力缺口 —— 公共 ABI 侧已实现）。"),
    ("L5 优化族（Optim/*）",
     "**取舍**：同上；且优化族的多为**请求/报告复合结构**，绑定层需另行设计"
     "复合出参的读回语义。"),
    ("L6 数值方法族（Numeric/*）",
     "**取舍**：同上。"),
    ("L8 统计族（Stats/*）",
     "**取舍**：同上。"),
    ("L9 自动微分（Autodiff/*）",
     "**取舍**：同上（且算子注册表的读回语义需要额外设计）。"),
    ("L10 计算几何（Geometry/*）",
     "**取舍**：同上；该族的 `XmCert` 判定语义需要专门的接缝设计。"),
    ("L2 符号代数（Symbolic/*）",
     "**取舍**：表达式句柄的生命周期语义（需显式释放）尚未在绑定层设计。"),
    ("横切-V 可验证计算（Verify/*）",
     "**取舍**：该族用 `XmCertResult` **复合出参**（03 篇 §8 范式 9）⇒ 需要"
     "「要么全写、要么全不写」的绑定语义，尚未设计 ⇒ 本波**不绑**。"),
    ("横切-G GPU（GPU/*）",
     "**取舍**：本机无 CUDA ⇒ 能力位恒为 0 ⇒ 本波不绑。"),
    ("Platform/Serialize（序列化）",
     "**取舍**：字节流编解码的绑定需要额外的缓冲所有权约定，尚未设计。"),
    ("Platform/Buffer（拥有型缓冲）",
     "**取舍**：引用计数 + retain/release 三元组需要 Python 侧的显式生命周期"
     "管理（本波用 Python 自有缓冲代替）。"),
    ("Platform/Interop（BLAS/LAPACK 交接）",
     "**取舍**：外部缓冲区交入的寿命约定需要额外设计。"),
    ("精确算术族的**完整算术**（BigInt/BigReal/Rational 的 Add/Sub/Mul/Div…）",
     "**取舍**：本波只绑了「两段式转串 + 构造 + 释放」这条完整往返 ⇒"
     " 算术运算族未纳入。"),
    ("L 档（long double）入口",
     "**不适用**：Q-04 裁定 L 档**暂不公开**为独立 ABI 入口（跨平台精度不一致）"
     "⇒ 公共面本就没有 ⇒ 绑定层无从绑定。"),
    ("`XmCert` 真实状态",
     "**不适用**：本波绑定的入口**均不产出** `XmCert` 出参 ⇒ 绑定层对这些入口"
     "**如实**返回 `UNVERIFIED`（03 篇 §4 的普通浮点路径默认态）⇒ "
     "**不**由误差界反推 `EXACT`。"),
    ("numpy 互操作（可选）",
     "**明确不做**：本绑定层**零第三方依赖** ⇒ 代码里**不出现** numpy import；"
     "numpy 只作为 README 里的**可选**互操作说明（用户自行 `frombuffer` 转换）。"),
    ("打包 / 安装 / wheel",
     "**不属本层**：本绑定层落在 `tools/python/`，**不进公共 ABI** ⇒ "
     "不参与 CMake 安装导出（`install(TARGETS ...)`）。"),
)

#: 覆盖范围的备注（自检报告与 README 都会引用）
COVERAGE_NOTES = (
    "覆盖口径（严格）= 「绑定层暴露了入口」**且**「自检里对该入口有断言」。",
    "⚠ `COVERED` 表按**族**列出**全部已绑**入口；其中被 `BOUND_NOT_ASSERTED` "
    "点名的那些**本波未断言** ⇒ **不计入已覆盖**。",
    "⚠ 「已覆盖」= 全部已绑入口 − 已绑但未断言 ⇒ 两者之和恒等于已绑总数（自检 G5 核对）。",
    "自检断言集中在：状态码族、版本族、能力族、Special 数值族、"
    "Arith 两段式族、Platform/Array 与 Platform/Binding（L11）。",
)

#: 已绑但**本波未逐条断言**的入口（明确点名，避免"看起来全覆盖"）
BOUND_NOT_ASSERTED = (
    "XmPlatform_ValidateArrayView", "XmPlatform_ArraySlice",
    "XmPlatform_ArrayPermute", "XmPlatform_ArrayReshape",
    "XmPlatform_ArrayExpandDims", "XmPlatform_ArraySqueeze",
    "XmPlatform_ArrayBroadcastTo", "XmPlatform_ArrayCastBytes",
    "XmPlatform_ArrayCastCopy", "XmPlatform_ArrayViewRelease",
    "XmPlatform_BackendCapability", "XmLinalg_MakeColMajorView",
    "XmLinalg_TransposeView", "XmLinalg_PanelView", "XmLinalg_ValidateView",
    "XmLinalg_ViewAt", "XmLinalg_ViewToRowMajor",
    "XmSpecial_Exp", "XmSpecial_ExpF", "XmSpecial_Log", "XmSpecial_LogF",
    "XmSpecial_Sin", "XmSpecial_SinF", "XmSpecial_Cos", "XmSpecial_CosF",
    "XmSpecial_Tan", "XmSpecial_TanF", "XmSpecial_Pow", "XmSpecial_PowF",
    "XmSpecial_ErfF", "XmSpecial_Erfc", "XmSpecial_ErfcF",
    "XmSpecial_GammaF", "XmSpecial_LGamma", "XmSpecial_LGammaF",
    "XmSpecial_Eta", "XmSpecial_ConstE", "XmSpecial_ConstEuler",
    "XmRational_FromInts", "XmRational_Release", "XmRational_ToStr",
    "XmStatus_Severity", "XmStatus_Segment", "XmStatus_Number",
)


def covered_symbols():
    """已覆盖族里出现的全部入口名（去重、保序）。"""
    seen = []
    for _, symbols, _ in COVERED:
        for name in symbols:
            if name not in seen:
                seen.append(name)
    return seen


def asserted_symbols():
    """**严格口径**的已覆盖入口 = 全部已绑 − 已绑但本波未断言。"""
    skip = set(BOUND_NOT_ASSERTED)
    return [name for name in all_bound_symbols() if name not in skip]


def all_bound_symbols():
    """绑定层声明的全部入口名（`_core._SIGNATURES` 的真值）。"""
    return list(_core.BOUND_SYMBOLS)
