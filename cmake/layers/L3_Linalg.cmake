# ==============================================================================
#  XMath — 层源文件清单：L3 稠密线性代数
#  文件:   cmake/layers/L3_Linalg.cmake
#  职责:   登记本层已实现的源文件（显式逐个登记，禁 glob）
#  归属:   本层负责人独占维护
#  变更:   2026-10-24  rev4  登记 L3 非对称特征值实现（src/Linalg/Factor/
#                             NonsymEigen.cpp：平衡 + 上 Hessenberg 化 + Francis
#                             双移位隐式 QR 迭代 ⇒ 实 Schur 形式；D-73）
#           2026-10-20  rev1  初版（骨架期）
#           2026-10-20  rev2  L3-T1：登记 L3 稠密线性代数的十四个实现源文件
#                             （存储与视图 / 选项 / LU / QR / Cholesky / SVD /
#                              秩判定 / 三角与带状求解 / 条件数 / 随机化 SVD /
#                              特征值桩 / 误差界 / 后端查询 / 块内核辅助）
#           2026-10-20  rev3  按门禁 G-plancheck 的目录扇出硬阈（src 同类文件
#                             ≤ 12）建聚合子目录 Factor/：五个分解类实现
#                             （LU / QR / Cholesky / SVD / Eigen）迁入
# ==============================================================================

# 本层实现源文件清单（每行一个相对 src/ 的路径）。
# 纪律：**显式逐个登记，不用 glob**——glob 漏登记的后果是该实现永不编译，
#       而链接期只在"确有调用方"时才暴露，表现为"功能静默缺失"。
set(XM_SRC_L3_LINALG
    src/Linalg/MatrixView.cpp
    src/Linalg/Opts.cpp
    src/Linalg/Rank.cpp
    src/Linalg/TriSolve.cpp
    src/Linalg/Cond.cpp
    src/Linalg/Randomized.cpp
    src/Linalg/ErrBound.cpp
    src/Linalg/BackendLapack.cpp
    src/Linalg/Factor/LU.cpp
    src/Linalg/Factor/QR.cpp
    src/Linalg/Factor/Cholesky.cpp
    src/Linalg/Factor/SVD.cpp
    src/Linalg/Factor/Eigen.cpp
    src/Linalg/Factor/NonsymEigen.cpp
    src/Linalg/Internal/BlockOps.cpp
    )

target_sources(xmath_linalg PRIVATE ${XM_SRC_L3_LINALG})
