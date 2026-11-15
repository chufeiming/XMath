# ==============================================================================
#  XMath — 基准 harness
#  文件:   bench/CMakeLists.txt
#  职责:   构建 xmath_bench 基准可执行；源文件由基准各域自行登记
#  说明:   基准输出为**文本表**（B-xx.<suite> | suite | value | unit），供
#          tools/gates/benchgate.py 比对；报告头必须带**后端配置与硬件标识**，
#          否则基线不可解释（18 篇 §1.1）
#  变更:   2026-11-15  rev5 报告头宏补**后端配置**（XM_BENCH_BACKENDS）——
#                   18 篇 §1.1「基线文件必须记下后端配置」的落地
#          2026-10-23  rev4 登记 B-19（L9）的基准源文件并显式链接 xmath_autodiff
#          2026-10-23  rev3 登记 B-15/B-16（L8）、B-21（横切-V）、B-22（L11）三个域的基准源文件
#          2026-10-21  rev2 登记各域黄金基准源文件（B-01…B-07 / B-08…B-12 /
#                              B-13…B-14 / B-17…B-18 / B-20）
#          2026-10-20  rev1 初版（M0 骨架期：空 harness，后续按域填充）
# ==============================================================================

# ── 基准目标 ──────────────────────────────────────────────────────────────────
# ⚠ 源文件**显式逐个登记**（禁 glob）：与库层同一纪律——新基准不被察觉，
#   就等于该基准的回归永远不会被发现。
add_executable(xmath_bench
    Main.cpp
    SpecialBench.cpp
    NumericBench.cpp
    LinalgBench.cpp
    GeometryBench.cpp
    ArithBench.cpp
    StatsBench.cpp
    VerifyBench.cpp
    PlatformBench.cpp
    AutodiffBench.cpp
    )

target_link_libraries(xmath_bench PRIVATE xmath_core)

# ── 各被测层（**显式逐层链接**，与 tests/CMakeLists.txt 同一纪律）────────────
# ⚠ `xmath_core` 只是 **L0 Core**（层底座）⇒ 只链它会得到
#   "undefined reference to XmSpecial_Exp / XmGeometry_Orient2d / …"。
#   基准覆盖 L7 / L6 / L3 / L10 / L0-Arith / L8 / 横切-V / L11 八层 ⇒ 八层都要显式链接。
target_link_libraries(xmath_bench PRIVATE xmath_arith)     # L0-Arith：B-20
target_link_libraries(xmath_bench PRIVATE xmath_linalg)    # L3：B-13、B-14
target_link_libraries(xmath_bench PRIVATE xmath_numeric)   # L6：B-08…B-12
target_link_libraries(xmath_bench PRIVATE xmath_special)   # L7：B-01…B-07
target_link_libraries(xmath_bench PRIVATE xmath_geom)      # L10：B-17、B-18
target_link_libraries(xmath_bench PRIVATE xmath_stats)     # L8：B-15、B-16
target_link_libraries(xmath_bench PRIVATE xmath_verify)    # 横切-V：B-21
target_link_libraries(xmath_bench PRIVATE xmath_platform)  # L11：B-22
target_link_libraries(xmath_bench PRIVATE xmath_autodiff)  # L9：B-19

target_compile_features(xmath_bench PRIVATE cxx_std_20)

# 构建标识进宏：基准报告头必须写明构型，否则跨构型读数不可比。
target_compile_definitions(xmath_bench PRIVATE
    XM_BENCH_BUILD_TAG="${CMAKE_BUILD_TYPE}/${CMAKE_CXX_COMPILER_ID}"
    XM_BENCH_CPU_MODEL="${XM_BENCH_CPU_MODEL}"
    XM_BENCH_CPU_CORES="${XM_BENCH_CPU_CORES}"
    XM_BENCH_FREQ_POLICY="${XM_BENCH_FREQ_POLICY}"
    XM_BENCH_MEM_BW_TIER="${XM_BENCH_MEM_BW_TIER}"
    # 后端配置进报告头（18 篇 §1.1：基线文件必须记下后端配置）
    XM_BENCH_BACKENDS="mpfr=${XM_WITH_MPFR} gmp=${XM_WITH_GMP} lapack=${XM_WITH_LAPACK} mkl=${XM_WITH_MKL} flint=${XM_WITH_FLINT}")

if(NOT MSVC)
    target_compile_options(xmath_bench PRIVATE -Wall -Wextra -Werror)
else()
    target_compile_options(xmath_bench PRIVATE /W4 /WX)
endif()
