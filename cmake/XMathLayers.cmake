# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  XMath — 12 层库目标装配                                                      ║
# ║  文件:   cmake/XMathLayers.cmake                                            ║
# ║  职责:   逐层建立库目标；每层的源文件清单来自 cmake/layers/<层>.cmake      ║
# ║  说明:   **每层一册**是并行开发的互斥路权基础——层作者只改自己那册，      ║
# ║          顶层不集中列源文件，杜绝"改顶层导致并行冲突"                      ║
# ╚══════════════════════════════════════════════════════════════════════════╝
set(XM_EXPORT_TARGETS "")

# xmath_add_layer(<目标名> <层号> <层中文名> <下层依赖目标...>)
# 作用：建 STATIC 库、设别名、登记到导出集、按层号设 include 目录可见性。
function(xmath_add_layer TGT LAYER LAYER_CN)
    add_library(${TGT} STATIC)
    add_library(XMath::${TGT} ALIAS ${TGT})
    set(XM_EXPORT_TARGETS ${XM_EXPORT_TARGETS} ${TGT} PARENT_SCOPE)
    target_include_directories(${TGT}
        PUBLIC  $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}/include>
                $<INSTALL_INTERFACE:include>
        PRIVATE ${CMAKE_SOURCE_DIR}/src)
    target_compile_features(${TGT} PUBLIC cxx_std_20)
    set_target_properties(${TGT} PROPERTIES
        OUTPUT_NAME ${TGT}
        CXX_VISIBILITY_PRESET hidden
        VISIBILITY_INLINES_HIDDEN ON
        POSITION_INDEPENDENT_CODE ON)
    # 层号写入编译宏，供 03 篇 §7 的"层归属自检"与诊断使用
    target_compile_definitions(${TGT} PRIVATE XM_LAYER=${LAYER})
    message(STATUS "XMath: 层 ${LAYER} ${LAYER_CN} → ${TGT}")
endfunction()

# xmath_finalize_layer(<目标名>)
# 作用：若某层**尚无实现源文件**，在构建目录生成一个**空实现桩**并挂上，
#       使骨架期"目标可构建、可链接、可被下游 include"成立。
# 为什么需要桩而不是"等实现到位再建目标"：
#       接口先行（23 篇）要求**公共头先冻结**，冻结的头若没有对应目标，
#       下游 include 路径就不存在 ⇒ 冻结形同虚设；桩保证"头—目标"始终成对。
# 桩**不提供任何函数**：公共头里未实现的 API 由 src 层各自返回 XM_NOT_IMPLEMENTED
#       （23 篇 §3 冻结纪律第 3 条），空桩不参与任何语义。
function(xmath_finalize_layer TGT)
    get_target_property(_srcs ${TGT} SOURCES)
    if(_srcs)
        return()
    endif()
    set(_stub "${CMAKE_BINARY_DIR}/stubs/${TGT}_stub.cpp")
    file(WRITE "${_stub}"
"/* XMath 骨架期空实现桩（由 cmake/XMathLayers.cmake 自动生成，勿入版本库）。
 * 本层公共头已冻结（23 篇），但实现尚未开工；此桩只保证目标可构建可链接，
 * 不提供任何符号，未实现的 API 由各层源文件统一返回 XM_NOT_IMPLEMENTED。 */\n")
    target_sources(${TGT} PRIVATE "${_stub}")
endfunction()

# ── L0 底座（Core）：状态码、内存、诊断、线程、版本、精度策略 ─────────────────
xmath_add_layer(xmath_core 0 "Core 底座")
include(${CMAKE_SOURCE_DIR}/cmake/layers/L0_Core.cmake)

# ── L0 精确算术 / L1 数论（可选后端 GMP/FLINT）───────────────────────────────
xmath_add_layer(xmath_arith 0 "精确与任意精度算术")
include(${CMAKE_SOURCE_DIR}/cmake/layers/L0_Arith.cmake)
xmath_finalize_layer(xmath_arith)

# ── L1 数论·多项式·有限域（骨架期：公共头尚未冻结）─────────────────────────
# 2026-10-21 补记：此前**没有**本层目标 ⇒ 文档说 12 层、构建只做 11 层。
# 详见 cmake/layers/L1_NumberTheory.cmake 的说明段。
xmath_add_layer(xmath_numtheory 1 "数论·多项式·有限域")
include(${CMAKE_SOURCE_DIR}/cmake/layers/L1_NumberTheory.cmake)
xmath_finalize_layer(xmath_numtheory)

# ── L2 符号代数（占位与对接，不自研内核）────────────────────────────────────
xmath_add_layer(xmath_symbolic 2 "符号代数对接层")
include(${CMAKE_SOURCE_DIR}/cmake/layers/L2_Symbolic.cmake)
xmath_finalize_layer(xmath_symbolic)

# ── L3 稠密线性代数 ─────────────────────────────────────────────────────────
xmath_add_layer(xmath_linalg 3 "稠密线性代数")
include(${CMAKE_SOURCE_DIR}/cmake/layers/L3_Linalg.cmake)
xmath_finalize_layer(xmath_linalg)

# ── L4 稀疏与图 ─────────────────────────────────────────────────────────────
xmath_add_layer(xmath_sparse 4 "稀疏与图算法")
include(${CMAKE_SOURCE_DIR}/cmake/layers/L4_Sparse.cmake)
xmath_finalize_layer(xmath_sparse)

# ── L5 优化 ─────────────────────────────────────────────────────────────────
xmath_add_layer(xmath_optim 5 "优化算法")
include(${CMAKE_SOURCE_DIR}/cmake/layers/L5_Optim.cmake)
xmath_finalize_layer(xmath_optim)

# ── L6 数值方法（求积/插值/求根/ODE/数值微分）────────────────────────────────
xmath_add_layer(xmath_numeric 6 "数值方法")
include(${CMAKE_SOURCE_DIR}/cmake/layers/L6_Numeric.cmake)
xmath_finalize_layer(xmath_numeric)

# ── L7 特殊函数 ─────────────────────────────────────────────────────────────
xmath_add_layer(xmath_special 7 "特殊函数")
include(${CMAKE_SOURCE_DIR}/cmake/layers/L7_Special.cmake)
xmath_finalize_layer(xmath_special)

# ── L8 随机数/统计/分布 ─────────────────────────────────────────────────────
xmath_add_layer(xmath_stats 8 "随机数与统计")
include(${CMAKE_SOURCE_DIR}/cmake/layers/L8_Stats.cmake)
xmath_finalize_layer(xmath_stats)

# ── L9 自动微分 ─────────────────────────────────────────────────────────────
xmath_add_layer(xmath_autodiff 9 "自动微分")
include(${CMAKE_SOURCE_DIR}/cmake/layers/L9_Autodiff.cmake)
xmath_finalize_layer(xmath_autodiff)

# ── L10 计算几何 ────────────────────────────────────────────────────────────
xmath_add_layer(xmath_geom 10 "计算几何")
include(${CMAKE_SOURCE_DIR}/cmake/layers/L10_Geometry.cmake)
xmath_finalize_layer(xmath_geom)

# ── L11 数值平台与互操作 ────────────────────────────────────────────────────
xmath_add_layer(xmath_platform 11 "数值平台与互操作")
include(${CMAKE_SOURCE_DIR}/cmake/layers/L11_Platform.cmake)
xmath_finalize_layer(xmath_platform)

# ── 横切：可验证计算层（球算术/区间算术）────────────────────────────────────
xmath_add_layer(xmath_verify 0 "可验证计算（横切）")
include(${CMAKE_SOURCE_DIR}/cmake/layers/LVerify.cmake)
xmath_finalize_layer(xmath_verify)

# ── 横切：GPU 加速层 ────────────────────────────────────────────────────────
xmath_add_layer(xmath_gpu 0 "GPU 加速（横切）")
include(${CMAKE_SOURCE_DIR}/cmake/layers/LGPU.cmake)
xmath_finalize_layer(xmath_gpu)

# ── 层间依赖（只向下；由 tools/depscan.py 独立校验，此处为构建期真实约束）───
# 依赖只向下：L(n) 可依赖 L(m)，m ≤ n。
#
# ⚠ **本表必须与 `txt/XMath/24_内核边界评审与模块归属.md` §2 的依赖表逐条一致**
#   —— 24 篇 §2 是模块依赖面的**范围唯一事实源**。两者不一致时以 24 篇 §2 为准，
#   并由构建图门禁 `tools/gates/buildgraph.py` 判红（此前无门禁覆盖 CMake 层图，
#   致使 24 篇早已"R2 修正"删掉的 L5→L6 向上依赖边一直留在构建里，见 D-23）。
target_link_libraries(xmath_arith     PUBLIC xmath_core)
target_link_libraries(xmath_numtheory PUBLIC xmath_core xmath_arith)
target_link_libraries(xmath_symbolic  PUBLIC xmath_core xmath_arith)
target_link_libraries(xmath_linalg    PUBLIC xmath_core xmath_arith)
target_link_libraries(xmath_sparse    PUBLIC xmath_core xmath_linalg)
# L5 → L6 是**向上依赖**（层号大 = 依赖小）⇒ 不得出现。线搜索的抛物线插值由 L5 自实现
# （09 篇 §3 依赖纪律 / 24 篇 §2 的 `Optim/` 行）。
target_link_libraries(xmath_optim     PUBLIC xmath_core xmath_linalg xmath_sparse)
target_link_libraries(xmath_numeric   PUBLIC xmath_core xmath_arith xmath_linalg)
# L7 → L1 是 D-13 的**原语供给**（L1 出数论原语、L7 出 ζ/η/L 的函数实现）。
target_link_libraries(xmath_special   PUBLIC xmath_core xmath_arith xmath_numeric xmath_numtheory)
# L8 → L7：分布采样与统计检验需要 Γ / erf（24 篇 §3 已登记例外）。
target_link_libraries(xmath_stats     PUBLIC xmath_core xmath_special)
# L9 的算子注册表覆盖 L3 / L6 / L7 的算子（24 篇 §2 的 `Autodiff/` 行）。
target_link_libraries(xmath_autodiff  PUBLIC xmath_core xmath_linalg xmath_numeric xmath_special)
# L10 → L7：Delaunay 的最小角质量量需要 atan2（L10 不得自研第二份超越函数，
# 单一实现点原则，00 篇 §3.2 / 28 篇 D-25）⇒ L10(10) → L7(7) 是**合法的向下依赖**
# （层号大 = 依赖小）。
target_link_libraries(xmath_geom      PUBLIC xmath_core xmath_linalg xmath_special)
target_link_libraries(xmath_geom      PUBLIC xmath_core xmath_linalg)
target_link_libraries(xmath_platform  PUBLIC xmath_core)
target_link_libraries(xmath_verify    PUBLIC xmath_core xmath_arith)
target_link_libraries(xmath_gpu       PUBLIC xmath_core)
