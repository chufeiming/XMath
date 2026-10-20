# ==============================================================================
#  XMath — 层源文件清单：L5 优化
#  文件:   cmake/layers/L5_Optim.cmake
#  职责:   登记本层已实现的源文件
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
# ==============================================================================

set(XM_SRC_L5_OPTIM
    # src/Optim/Objective.cpp
    # src/Optim/LineSearch.cpp
    # src/Optim/Gradient.cpp
    )

target_sources(xmath_optim PRIVATE ${XM_SRC_L5_OPTIM})
