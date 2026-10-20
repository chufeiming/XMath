# ==============================================================================
#  XMath — 层源文件清单：横切 GPU 加速
#  文件:   cmake/layers/LGPU.cmake
#  职责:   登记本层已实现的源文件（默认不构建，需 -DXM_WITH_CUDA=ON）
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
# ==============================================================================

set(XM_SRC_LGPU
    # src/Gpu/Device.cpp
    # src/Gpu/Reduce.cpp
    )

target_sources(xmath_gpu PRIVATE ${XM_SRC_LGPU})

if(XM_WITH_CUDA)
    target_link_libraries(xmath_gpu PRIVATE CUDA::cudart)
endif()
