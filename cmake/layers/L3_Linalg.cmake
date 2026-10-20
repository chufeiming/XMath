# ==============================================================================
#  XMath — 层源文件清单：L3 稠密线性代数
#  文件:   cmake/layers/L3_Linalg.cmake
#  职责:   登记本层已实现的源文件
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
# ==============================================================================

set(XM_SRC_L3_LINALG
    # src/Linalg/LU.cpp
    # src/Linalg/QR.cpp
    # src/Linalg/Cholesky.cpp
    # src/Linalg/SVD.cpp
    # src/Linalg/Eigen.cpp
    )

target_sources(xmath_linalg PRIVATE ${XM_SRC_L3_LINALG})
