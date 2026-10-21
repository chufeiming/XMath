# ==============================================================================
#  XMath — 层源文件清单：L1 数论·多项式·有限域
#  文件:   cmake/layers/L1_NumberTheory.cmake
#  职责:   登记本层已实现的源文件（显式逐个登记，禁 glob）
#  归属:   本层负责人独占维护
#  变更:   2026-10-21  rev1  初版（骨架期）
#  说明:
#    **本册是 2026-10-21 才补上的**：此前 12 层堆栈在**构建系统**里只有 11 层的目标
#    —— L1 数论在 00 篇 §3.1 / §5 目录树 / 05 篇设计稿 / tools/depscan.py 的 LAYERS
#    表里都存在，却**没有 cmake 分册、也没有 target** ⇒ 文档说有 12 层、构建只做 11 层。
#    那个缺口之所以长期没被发现，是因为**没有任何门禁覆盖「构建层的依赖图」**
#    （depscan 只看源码里的 include 边，不看 CMake 的 target_link_libraries 边）。
#    ⇒ 本册建立骨架目标（由 xmath_finalize_layer 生成 XM_NOT_IMPLEMENTED 空实现桩），
#      让层图从第一天起就是**完整且可被门禁核对**的；层序门禁 tools/gates/buildgraph.py
#      负责此后不再出现「文档 12 层、构建 11 层」这类偏差。
# ==============================================================================

set(XM_SRC_L1_NUMBERTHEORY
    # src/NumberTheory/Primality.cpp
    # src/NumberTheory/Factorization.cpp
    # src/NumberTheory/Polynomial.cpp
    # src/NumberTheory/FiniteField.cpp
    # src/NumberTheory/NumTheory.cpp
    )

target_sources(xmath_numtheory PRIVATE ${XM_SRC_L1_NUMBERTHEORY})
