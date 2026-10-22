# ==============================================================================
#  XMath — 层源文件清单：L11 数值平台与互操作
#  文件:   cmake/layers/L11_Platform.cmake
#  职责:   登记本层已实现的源文件
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
#          2026-10-22  rev2  L11-T1：登记本层八个实现单元（容器 / 视图 / 缓冲 /
#                            能力 / 序列化 / 绑定 / 互操作）
# ==============================================================================

set(XM_SRC_L11_PLATFORM
    src/Platform/ArrayView.cpp
    src/Platform/ArrayOps.cpp
    src/Platform/ArrayCopy.cpp
    src/Platform/Buffer.cpp
    src/Platform/Capability.cpp
    src/Platform/Serialize.cpp
    src/Platform/Binding.cpp
    src/Platform/Interop.cpp
    )

target_sources(xmath_platform PRIVATE ${XM_SRC_L11_PLATFORM})
