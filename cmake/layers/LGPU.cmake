# ==============================================================================
#  XMath — 层源文件清单：横切 GPU 加速
#  文件:   cmake/layers/LGPU.cmake
#  职责:   登记本层已实现的源文件（**逐个登记，禁 glob**）
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
#           2026-10-25  rev2  **登记横切-G 的实现源文件**（W-GPU 交卷）
# ==============================================================================

# 本层实现源文件清单（每行一个相对 src/ 的路径）。
# 纪律：**显式逐个登记，不用 glob**——glob 漏登记的后果是该实现永不编译，
#       而链接期只在"确有调用方"时才暴露，表现为"功能静默缺失"。
# 注：层内私有头 src/Gpu/Internal/XmI_GpuCommon.hpp **不是**编译单元，
#     故不登记（门禁 BG-REG 只统计 .cpp）。
set(XM_SRC_LGPU
    src/Gpu/BackendCpu.cpp
    src/Gpu/Device.cpp
    src/Gpu/Context.cpp
    src/Gpu/Precision.cpp
    src/Gpu/Policy.cpp
    src/Gpu/Reduce.cpp
    src/Gpu/Batch.cpp
    src/Gpu/Oracle.cpp
    )

target_sources(xmath_gpu PRIVATE ${XM_SRC_LGPU})

# ── CUDA 后端：**本版未实现** ⇒ **不引入**任何 CUDA 依赖 ────────────────────
# ⚠ **诚实登记**（本波的核心红线）：`XM_WITH_CUDA` 只是**构建开关**，
#   它**不等于**「本构建有可用的 GPU 后端」⇒ 能力探测（`XmGpu_Capabilities`）
#   在任何构型下都**如实报「无 GPU 后端」**，**不得**假阳性。
#   ⇒ 因此本层**不链接** CUDA 运行时（ADR-3 零强制外部依赖），
#     **也不**在此处写 `CUDA::cudart`（该目标在本仓从未探测 ⇒ 打开开关会让
#     configure 在链接期硬失败，而不是"降级并说清楚"——那正是 01 篇 §2 对
#     LAPACK 探测所记的同一个病根）。
if(XM_WITH_CUDA)
    message(WARNING
        "XMath: 请求了 XM_WITH_CUDA=ON，但**本版未实现 CUDA 后端** ⇒ "
        "本层**恒**走 CPU 参考后端（能力探测如实报「无 GPU 后端」），"
        "且**不引入**任何 CUDA 运行时依赖。这不是错误，但意味着 "
        "**本构建没有 GPU 加速路径**。")
endif()
