# ==============================================================================
#  XMath — 层源文件清单：L11 数值平台与互操作
#  文件:   cmake/layers/L11_Platform.cmake
#  职责:   登记本层已实现的源文件
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
# ==============================================================================

set(XM_SRC_L11_PLATFORM
    # src/Platform/Array.cpp
    # src/Platform/Serialize.cpp
    )

target_sources(xmath_platform PRIVATE ${XM_SRC_L11_PLATFORM})
