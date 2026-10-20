# ==============================================================================
#  XMath — 层源文件清单：L2 符号代数对接
#  文件:   cmake/layers/L2_Symbolic.cmake
#  职责:   登记本层已实现的源文件（本层为对接占位层，不自研符号内核）
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
# ==============================================================================

set(XM_SRC_L2_SYMBOLIC
    # src/Symbolic/Bridge.cpp
    )

target_sources(xmath_symbolic PRIVATE ${XM_SRC_L2_SYMBOLIC})
