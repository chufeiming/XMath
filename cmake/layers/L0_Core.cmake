# ==============================================================================
#  XMath — 层源文件清单：L0 Core 底座
#  文件:   cmake/layers/L0_Core.cmake
#  职责:   登记本层已实现的源文件（接口先行：只登记已落地的实现）
#  归属:   本册由本层负责人独占维护；并行开发时其他层不得改动此文件
#  变更:   2026-10-20  rev1  初版（骨架期）
#           2026-10-20  rev2  L0-T1：登记 L0 Core 六个实现源文件；下发浮点策略
#                             与可选后端的编译期布尔宏（公共头据此分派）
#           2026-10-23  rev3  登记 src/Core/Base/Layout.cpp（W15：行 ↔ 列主序
#                             内存重排原语；L11 改为向下调用它）
# ==============================================================================

# 本层实现源文件清单（每行一个相对 src/ 的路径）。
# 纪律：**显式逐个登记，不用 glob**——glob 漏登记的后果是该实现永不编译，
#       而链接期只在"确有调用方"时才暴露，表现为"功能静默缺失"。
set(XM_SRC_L0_CORE
    src/Core/Base/Status.cpp
    src/Core/Base/Mem.cpp
    src/Core/Base/Version.cpp
    src/Core/Base/Diag.cpp
    src/Core/Base/Thread.cpp
    src/Core/Base/Class.cpp
    src/Core/Base/Layout.cpp
    )

target_sources(xmath_core PRIVATE ${XM_SRC_L0_CORE})

# ── 编译期能力宏（公共头与实现据此按构型分派）──────────────────────────────
# 为什么必须在本层下发（而不是只写在顶层）：
#   ① 浮点策略宏 XM_FP_FAST 是**公共契约**的一部分——include/XMath/Core/
#      Precision.h 用它把"可声明的最强认证级别"封顶（严格模式可给 BOUNDED，
#      快速模式只能给 EXACT/UNVERIFIED）。若头里恒为 0，快速构型下契约会
#      虚报能力。顶层 CMakeLists 只按缓存变量决定是否加 -ffp-contract=off，
#      **不会**下发 -DXM_FP_FAST=1，故此处补齐。
#   ② xmath_core 是全部 12 层的公共依赖，PUBLIC 编译定义随 target_link_libraries
#      传播到每一层与测试目标 ⇒ 一处下发，全库一致。
#   ③ 可选后端布尔宏：顶层下发的 XM_HAVE_GMP=ON/OFF 是**字符串**，而 #if 对
#      未定义标识符一律求值为 0 ⇒ "ON" 也会被判成"没有 GMP"（上游缺陷，已登记
#      报告）。此处另下发 0/1 的 XM_BACKEND_*，供能力查询按构型如实作答。
if(XM_FP_FAST)
    set(XM_FP_FAST_BOOL 1)
else()
    set(XM_FP_FAST_BOOL 0)
endif()
if(XM_WITH_GMP)
    set(XM_BACKEND_GMP 1)
else()
    set(XM_BACKEND_GMP 0)
endif()
if(XM_WITH_MPFR)
    set(XM_BACKEND_MPFR 1)
else()
    set(XM_BACKEND_MPFR 0)
endif()
if(XM_WITH_FLINT)
    set(XM_BACKEND_FLINT 1)
else()
    set(XM_BACKEND_FLINT 0)
endif()
if(XM_WITH_LAPACK)
    set(XM_BACKEND_LAPACK 1)
else()
    set(XM_BACKEND_LAPACK 0)
endif()
if(XM_WITH_MKL)
    set(XM_BACKEND_MKL 1)
else()
    set(XM_BACKEND_MKL 0)
endif()
if(XM_WITH_CUDA)
    set(XM_BACKEND_CUDA 1)
else()
    set(XM_BACKEND_CUDA 0)
endif()

target_compile_definitions(xmath_core PUBLIC
    XM_FP_FAST=${XM_FP_FAST_BOOL}
    XM_BUILD_TYPE="${CMAKE_BUILD_TYPE}"
    XM_BACKEND_GMP=${XM_BACKEND_GMP}
    XM_BACKEND_MPFR=${XM_BACKEND_MPFR}
    XM_BACKEND_FLINT=${XM_BACKEND_FLINT}
    XM_BACKEND_LAPACK=${XM_BACKEND_LAPACK}
    XM_BACKEND_MKL=${XM_BACKEND_MKL}
    XM_BACKEND_CUDA=${XM_BACKEND_CUDA})
