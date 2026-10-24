# ==============================================================================
#  XMath — 层源文件清单：L1 数论·多项式·有限域
#  文件:   cmake/layers/L1_NumberTheory.cmake
#  职责:   登记本层已实现的源文件（显式逐个登记，禁 glob）
#  归属:   本层负责人独占维护
#  变更:   2026-10-21  rev1  初版（骨架期）
#           2026-10-21  rev2  登记 L1 第一批切片的源文件（Bernoulli / 素性 / 分解）
#  说明:
#    **本清单是 2026-10-21 补登上的**：此前 12 层目标在**构建系统**里只有 11 层的
#    目标——L1 数论在 00 篇 §3.1 / §5 目录树 / 05 篇设计稿 / tools/depscan.py 的
#    LAYERS 表里都存在，**但没有 cmake 分册、没有 target**。那个缺口之所以长期没被
#    发现，是因为**没有任何门禁覆盖**：构建层的依赖图（tools/gates/buildgraph.py）
#    负责该层后不再出现，文档有 12 层、构建只 11 层。这类"文档与构建只差一层"的
#    偏置不会自己冒出来。
#    **rev2 的登记与目录结构**：本层按「实现目录 = 职责语族」的混合式布局，
#    每个源文件**显式逐个登记**（**禁 glob**：glob 会让"漏登记某文件案"这件事
#    只在"确有调用者"时才暴露，漏登记的人自己不会发现）。
#      Internal/BigInt.cpp      —— 内部任意精度整数与模运算核
#      Internal/PrimeKernel.cpp —— 强 Miller–Rabin / Lucas 判据 / Pollard rho
#      Bernoulli/BernoulliExact.cpp —— Bernoulli 数精确有理（主路径 + 第二路径）
#      Bernoulli/BernoulliF64.cpp   —— Bernoulli 数的 f64 视图与误差界
#      Prime/Primality.cpp      —— 素性判定公共入口
#      Prime/Factorization.cpp  —— 整数分解公共入口
#
#    **下一批尚未落地**（05 篇 §3 的其余文件：Polynomial / FiniteField /
#    Dirichlet 特征 / 线性同余 / FLINT-PARI 后端对接）**未落地 ⇒ 不登记**，
#    以免"登记了却不存在"或"存在却没登记"两种偏置同时发生。
#
#    **rev3 的登记（R7-WA：L1 数论第二批切片）**：新增多项式与有限域两族。
#      Internal/PolyCore.cpp —— 多项式的共享算术原语（有理系数加减乘除、
#                        清分母、本原部分、带内容约除 Euclid 的 GCD）
#      Poly/PolyOps.cpp     —— Poly.h 的公共入口（构造、算术、求导、幂、求值）
#      Poly/Content.cpp     —— 内容 / 本原部分 / 符号归一
#      Poly/Gcd.cpp         —— GCD / LCM / 结果式
#      Poly/Factor/SquareFree.cpp —— 平方自由分解（Yun）与有理根
#      Field/Fp.cpp         —— 域上下文、`F_p` 与 `F_{p^k}` 的算术、模逆、幂
#      Field/Dlog.cpp       —— 受限离散对数（BSGS + 阶上界 2²⁰）
#      Field/FpPoly.cpp     —— `F_p[x]` 的多项式算术与不可约性判定
#
#    **rev4 的登记（W-I：L1 完整不可约因式分解）**：新增因式分解的实现 TU。
#      Poly/Factor/Factor.cpp —— 完整不可约因式分解（Berlekamp + Cantor–Zassenhaus；
#                        平方自由分解复用 Poly/Factor/SquareFree.cpp，
#                        `F_p[x]` 的算术复用 Field/FpPoly.cpp 的公共面）
#
#    **rev5 的登记（W-NB：L1 数论原语第三批切片）**：新增「数论原语」三族。
#      NumTheory/DirichletChar.cpp —— 实 Dirichlet 特征的构造 / 取值 / Dirichlet 卷积
#      NumTheory/BernoulliExact.cpp —— 广义 Bernoulli 数 B_{n,χ} 与精确闭式值
#                        （ζ(1-n) 与 L(1-n,χ)）
#      NumTheory/SeriesSum.cpp —— 整数级数工具（精确幂级数部分和 / 分块边界 /
#                        Euler–Maclaurin 修正项）
#      ⚠ 这三个 TU 的出参**恒为精确类型**（`XmRational` / 整数）⇒ 落在
#        `src/NumberTheory/NumTheory/` 下**不违反** 05 篇 §6 锚点 37
#        （该目录只允许数论原语）。
# ==============================================================================

set(XM_SRC_L1_NUMBERTHEORY
    src/NumberTheory/Internal/BigInt.cpp
    src/NumberTheory/Internal/PrimeKernel.cpp
    src/NumberTheory/Internal/PolyCore.cpp
    src/NumberTheory/Bernoulli/BernoulliExact.cpp
    src/NumberTheory/Bernoulli/BernoulliF64.cpp
    src/NumberTheory/Prime/Primality.cpp
    src/NumberTheory/Prime/Factorization.cpp
    src/NumberTheory/Poly/PolyOps.cpp
    src/NumberTheory/Poly/Content.cpp
    src/NumberTheory/Poly/Gcd.cpp
    src/NumberTheory/Poly/Factor/SquareFree.cpp
    src/NumberTheory/Poly/Factor/Factor.cpp
    src/NumberTheory/Field/Fp.cpp
    src/NumberTheory/Field/Dlog.cpp
    src/NumberTheory/Field/FpPoly.cpp
    src/NumberTheory/NumTheory/DirichletChar.cpp
    src/NumberTheory/NumTheory/BernoulliExact.cpp
    src/NumberTheory/NumTheory/SeriesSum.cpp
    )

target_sources(xmath_numtheory PRIVATE ${XM_SRC_L1_NUMBERTHEORY})
