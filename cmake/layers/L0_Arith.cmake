# ==============================================================================
#  XMath — 层源文件清单：L0 精确与任意精度算术
#  文件:   cmake/layers/L0_Arith.cmake
#  职责:   登记本层已实现的源文件（接口先行：只登记已落地的实现）
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
# ==============================================================================

set(XM_SRC_L0_ARITH
    # src/Arith/Integer.cpp
    # src/Arith/Rational.cpp
    # src/Arith/Real.cpp
    )

target_sources(xmath_arith PRIVATE ${XM_SRC_L0_ARITH})
