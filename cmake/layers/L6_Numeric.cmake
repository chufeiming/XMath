# ==============================================================================
#  XMath — 层源文件清单：L6 数值方法
#  文件:   cmake/layers/L6_Numeric.cmake
#  职责:   登记本层已实现的源文件
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
# ==============================================================================

set(XM_SRC_L6_NUMERIC
    # src/Numeric/Quadrature.cpp
    # src/Numeric/Interpolation.cpp
    # src/Numeric/RootFind.cpp
    # src/Numeric/ODE.cpp
    # src/Numeric/Differentiate.cpp
    )

target_sources(xmath_numeric PRIVATE ${XM_SRC_L6_NUMERIC})
