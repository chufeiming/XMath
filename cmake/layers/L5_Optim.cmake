# ==============================================================================
#  XMath — 层源文件清单：L5 优化
#  文件:   cmake/layers/L5_Optim.cmake
#  职责:   登记本层已实现的源文件
#  归属:   本层负责人独占维护
#  说明:   **逐个显式登记（禁 glob）**：glob 登记的后果是"实现永不编译"⇒
#          表现为"功能静默缺失"（09 篇 §3 的模块划分表；门禁 G4 的 BG-REG 强制）。
#  变更:   2026-10-22  rev2  登记 L5 第一批实现（目标与梯度契约 / 约束统一表达 /
#                         收敛判据与停滞检测 / 残差型诊断量与 KKT 残差 / 线搜索
#                         三形态 / 求解器对接与结果校验）
#          2026-10-20  rev1  初版（骨架期）
# ==============================================================================

set(XM_SRC_L5_OPTIM
    src/Optim/Internal/XmI_Optim.cpp
    src/Optim/Objective/Objective.cpp
    src/Optim/Constraint/Problem.cpp
    src/Optim/Convergence/Criteria.cpp
    src/Optim/Convergence/Residual.cpp
    src/Optim/LineSearch/LineSearch.cpp
    src/Optim/Solver/SolverAdapter.cpp
    src/Optim/Solver/Validate.cpp
    )

target_sources(xmath_optim PRIVATE ${XM_SRC_L5_OPTIM})
