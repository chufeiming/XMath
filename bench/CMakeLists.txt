# ==============================================================================
#  XMath — 基准 harness
#  文件:   bench/CMakeLists.txt
#  职责:   构建 xmath_bench 基准可执行；源文件由基准各域自行登记
#  说明:   基准输出为**文本表**（suite | ns/op | 次数），供 tools/benchgate.py 比对；
#          报告头必须带**后端配置与硬件标识**，否则基线不可解释（18 篇 §1.1）
#  变更:   2026-10-20  rev1  初版（M0 骨架期：空 harness，后续按域填充）
# ==============================================================================

# ── 基准目标 ──────────────────────────────────────────────────────────────────
# ⚠ 源文件**显式逐个登记**（禁 glob）：与库层同一纪律——新基准不被察觉，
#   就等于该基准的回归永远不会被发现。
add_executable(xmath_bench
    Main.cpp
    )

target_link_libraries(xmath_bench PRIVATE xmath_core)
target_compile_features(xmath_bench PRIVATE cxx_std_20)

# 构建标识进宏：基准报告头必须写明构型，否则跨构型读数不可比。
target_compile_definitions(xmath_bench PRIVATE
    XM_BENCH_BUILD_TAG="${CMAKE_BUILD_TYPE}/${CMAKE_CXX_COMPILER_ID}"
    XM_BENCH_CPU_MODEL="${XM_BENCH_CPU_MODEL}"
    XM_BENCH_CPU_CORES="${XM_BENCH_CPU_CORES}"
    XM_BENCH_FREQ_POLICY="${XM_BENCH_FREQ_POLICY}"
    XM_BENCH_MEM_BW_TIER="${XM_BENCH_MEM_BW_TIER}")

if(NOT MSVC)
    target_compile_options(xmath_bench PRIVATE -Wall -Wextra -Werror)
else()
    target_compile_options(xmath_bench PRIVATE /W4 /WX)
endif()
