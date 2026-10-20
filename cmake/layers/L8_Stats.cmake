# ==============================================================================
#  XMath — 层源文件清单：L8 随机数与统计
#  文件:   cmake/layers/L8_Stats.cmake
#  职责:   登记本层已实现的源文件
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
# ==============================================================================

set(XM_SRC_L8_STATS
    # src/Stats/Generator.cpp
    # src/Stats/Distribution.cpp
    # src/Stats/Descriptive.cpp
    )

target_sources(xmath_stats PRIVATE ${XM_SRC_L8_STATS})
