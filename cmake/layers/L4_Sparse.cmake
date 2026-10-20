# ==============================================================================
#  XMath — 层源文件清单：L4 稀疏与图
#  文件:   cmake/layers/L4_Sparse.cmake
#  职责:   登记本层已实现的源文件
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
# ==============================================================================

set(XM_SRC_L4_SPARSE
    # src/Sparse/CSR.cpp
    # src/Sparse/Ordering.cpp
    # src/Sparse/Graph.cpp
    )

target_sources(xmath_sparse PRIVATE ${XM_SRC_L4_SPARSE})
