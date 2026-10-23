# ==============================================================================
#  XMath — 层源文件清单：L2 符号代数对接
#  文件:   cmake/layers/L2_Symbolic.cmake
#  职责:   登记本层已实现的源文件（本层为对接层，不自研符号内核）
#  归属:   本层负责人独占维护
#  说明:   **逐个显式登记（禁 glob）**：glob 登记的后果是"实现永不编译"⇒
#          表现为"功能静默缺失"（06 篇 §3 的模块划分表；门禁 G4 的 BG-REG 强制）。
#  变更:   2026-10-20  rev1  初版（骨架期）
#          2026-10-23  rev2  登记 L2 第一批实现（私有 IR / 构造入口 / 精确求值 /
#                         XSX 交换格式 / 能力路由 / 可判定号通道骨架 / 后端桥）
# ==============================================================================

# 外部符号后端在本仓**没有**构建路径（ADR-3 零强制外部依赖）⇒ 一律视为缺席。
# ⚠ 该宏必须**下发 0/1**：`#if` 见到字符串 `ON` 时求值为 0（03 篇 §3.5）。
target_compile_definitions(xmath_symbolic PRIVATE XM_HAVE_SYMENGINE=0)

set(XM_SRC_L2_SYMBOLIC
    src/Symbolic/Internal/Ir.cpp
    src/Symbolic/Ir/Builder.cpp
    src/Symbolic/Eval/Evaluate.cpp
    src/Symbolic/Eval/EvaluateExact.cpp
    src/Symbolic/Eval/FuncRegistry.cpp
    src/Symbolic/Exchange/XsxReader.cpp
    src/Symbolic/Exchange/XsxWriter.cpp
    src/Symbolic/Query/Capability.cpp
    src/Symbolic/Decide/ExactEquality.cpp
    src/Symbolic/Bridge/SymEngineBridge.cpp
    src/Symbolic/Bridge/SymEngineInit.cpp
    )

target_sources(xmath_symbolic PRIVATE ${XM_SRC_L2_SYMBOLIC})
