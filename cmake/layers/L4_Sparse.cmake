# ==============================================================================
#  XMath — 层源文件清单：L4 稀疏与图
#  文件:   cmake/layers/L4_Sparse.cmake
#  职责:   登记本层已实现的源文件
#  归属:   本层负责人独占维护
#  说明:   **逐个显式登记（禁 glob）**：glob 登记的后果是"实现永不编译"⇒
#          表现为"功能静默缺失"（08 篇 §3 的模块划分表；门禁 G4 的 BG-REG 强制）。
#  变更:   2026-10-21  rev2  登记 L4 第一批实现（存储契约 / 重排 / 图算法 /
#                         最短路径 / 求解器接口）
#          2026-10-20  rev1  初版（骨架期）
#          2026-10-22  rev3  登记 `src/Sparse/Path/GraphMatching.cpp`（最大匹配的
#                         **恒定拒绝**骨架入口：恒返回 XM_NOT_IMPLEMENTED、
#                         恒不写出参；08 篇 §4.6 裁定最大匹配不在本版范围，
#                         但按 AGENTS.md §2「骨架期未实现返回 XM_NOT_IMPLEMENTED」
#                         留一个可调用的入口，避免"范围外"变成链接期错误）
#          2026-10-23  rev4  登记 `src/Sparse/Storage/Band.cpp` 与
#                         `src/Sparse/Storage/Bsr.cpp`（带状 / 块稀疏存储第一版：
#                         分配 / 释放 / 逐元素读写 / 结构校验；08 篇 §2.2 订正 ——
#                         带状 `ld` 由库计算，下界为 max(cols, lower+upper+1)）
#          2026-10-24  rev5  登记 `src/Sparse/Storage/BandBsrConvert.cpp`
#                         （带状 / 块稀疏 → CSR 的格式转换：两段式 Ask + 转换本体；
#                         08 篇 §7.4 —— 转换是位精确搬运，误差恒为 0）
#          2026-10-24  rev6  登记 `src/Sparse/Graph/GraphTransitive.cpp` 与
#                         `src/Sparse/Graph/GraphCut.cpp`（传递闭包 = 自反传递闭包，
#                         位集 Warshall 位并行；割点与桥 = 迭代式 Tarjan，禁深递归；
#                         08 篇 §7.5 —— 两项都是结构型量 ⇒ 不带 XmErrBound 出参）
# ==============================================================================

set(XM_SRC_L4_SPARSE
    src/Sparse/Status.cpp
    src/Sparse/Storage/IndexArray.cpp
    src/Sparse/Storage/Matrix.cpp
    src/Sparse/Storage/Coo.cpp
    src/Sparse/Storage/Band.cpp
    src/Sparse/Storage/Bsr.cpp
    src/Sparse/Storage/BandBsrConvert.cpp
    src/Sparse/Ordering/Ordering.cpp
    src/Sparse/Graph/Graph.cpp
    src/Sparse/Graph/GraphComponents.cpp
    src/Sparse/Graph/GraphTransitive.cpp
    src/Sparse/Graph/GraphCut.cpp
    src/Sparse/Path/GraphShortest.cpp
    src/Sparse/Path/GraphMatching.cpp
    src/Sparse/Solver/SolverIface.cpp
    )

target_sources(xmath_sparse PRIVATE ${XM_SRC_L4_SPARSE})
