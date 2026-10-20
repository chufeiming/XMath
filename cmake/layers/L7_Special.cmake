# ==============================================================================
#  XMath — 层源文件清单：L7 特殊函数
#  文件:   cmake/layers/L7_Special.cmake
#  职责:   登记本层已实现的源文件
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
# ==============================================================================

set(XM_SRC_L7_SPECIAL
    # src/Special/Gamma.cpp
    # src/Special/Bessel.cpp
    # src/Special/Hypergeometric.cpp
    # src/Special/Orthogonal.cpp
    # src/Special/Elliptic.cpp
    # src/Special/ExponentialIntegral.cpp
    # src/Special/Zeta.cpp
    # src/Special/LambertW.cpp
    # src/Special/Constants.cpp
    )

target_sources(xmath_special PRIVATE ${XM_SRC_L7_SPECIAL})
