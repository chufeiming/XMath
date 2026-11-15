# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  XMath — 工业级数学库内核引擎                                            ║
# ║  文件:   tests/CMakeLists.txt                                            ║
# ║  职责:   建 xmath_tests 可执行 + 注册 ctest                              ║
# ║  说明:   源文件**显式逐个登记**（不用 glob）——漏登记的后果是该用例永不   ║
# ║          编译，且只在"确有调用方"时才暴露，表现为"覆盖悄悄消失"          ║
# ║  变更:   2026-10-21  rev2  登记 L7 进阶七族套件 + 新增独立可执行文件     ║
# ║          xmath_special_ref_adv_tests（进阶七族的 MPFR 逐点对账）         ║
# ║          2026-10-22  rev3  登记 L1 / L4 / L8 的 12 个套件并链接三个新层  ║
# ║          （三层的套件文件此前已在盘上但**未登记**⇒ 覆盖从未执行）        ║
# ║          2026-10-22  rev4  预登记 M4 波次九个套件（L5/L9/L11）并链接三层 ║
# ║          2026-10-22  rev5  登记 L0-Core 的 CoreLayout 套件（W15 交卷）   ║
# ║          （文件名与入口符号由层负责人先冻结 ⇒ 组员只交付套件文件本体）   ║
# ║          2026-10-23  rev6  R7 波次预登记五个套件槽位（L1 Poly/Field、    ║
# ║                    L6 TanhSinh/Spline、L3 Eigen）—— 槽位是恒红占位桩     ║
# ║          2026-10-24  rev7  登记 R12 波次 L0-Arith 两个新套件             ║
# ║                    （多精度实数 / 跨类型转换，W-L1 交付）—— 入口不带     ║
# ║                    C 链接 ⇒ Main.cpp 前置声明同规格（不加 extern）       ║
# ╚══════════════════════════════════════════════════════════════════════════╝

add_executable(xmath_tests
    Unit/Main.cpp
    Unit/Base/TestHeaders.cpp
    Unit/Base/TestNegPath.cpp
    Unit/Base/TestPrecision.cpp
    Unit/Core/TestCoreLayout.cpp
    Unit/Arith/TestArithHeaders.cpp
    Unit/Arith/TestArithNegPath.cpp
    Unit/Arith/TestArithProperties.cpp
    Unit/Linalg/TestLinalgLu.cpp
    Unit/Linalg/TestLinalgQr.cpp
    Unit/Linalg/TestLinalgCholesky.cpp
    Unit/Linalg/TestLinalgBand.cpp
    Unit/Linalg/TestLinalgSvd.cpp
    Unit/Linalg/TestLinalgRank.cpp
    Unit/Linalg/TestLinalgRandomized.cpp
    Unit/Linalg/Contract/TestLinalgContract.cpp
    Unit/Linalg/Contract/TestLinalgStructure.cpp
    Unit/Special/TestElementary.cpp
    Unit/Special/TestGamma.cpp
    Unit/Special/TestOrthogonal.cpp
    Unit/Special/TestErrorFunction.cpp
    Unit/Special/TestBessel.cpp
    Unit/Special/TestConstants.cpp
    Unit/Special/TestElliptic.cpp
    Unit/Special/TestExponentialIntegral.cpp
    Unit/Special/TestHypergeometric.cpp
    Unit/Special/TestLambertW.cpp
    Unit/Special/Zeta/TestZeta.cpp
    Unit/Special/Zeta/TestDirichletL.cpp
    Unit/Special/Zeta/TestZetaClosedForm.cpp
    Unit/Numeric/TestNumericChebyshev.cpp
    Unit/Numeric/TestNumericQuadrature.cpp
    Unit/Numeric/TestNumericInterpolation.cpp
    Unit/Numeric/TestNumericRoot.cpp
    Unit/Numeric/TestNumericOde.cpp
    Unit/Numeric/TestNumericDifferentiate.cpp
    Unit/Numeric/TestNumericSeries.cpp
    Unit/Numeric/TestNumericContract.cpp
    Unit/Numeric/Bounds/TestNumericBounds.cpp
    Unit/Geometry/TestGeometryPredicate.cpp
    Unit/Geometry/TestGeometryShape.cpp
    Unit/Geometry/TestGeometryConstruction.cpp
    Unit/Geometry/TestGeometryAllocFailure.cpp
    Unit/NumberTheory/TestNumberTheoryContract.cpp
    Unit/NumberTheory/TestNumberTheoryBernoulli.cpp
    Unit/NumberTheory/TestNumberTheoryPrimality.cpp
    Unit/NumberTheory/TestNumberTheoryFactor.cpp
    Unit/NumberTheory/TestNumberTheoryAllocFailure.cpp
    Unit/NumberTheory/TestNumberTheoryNumTheory.cpp
    Unit/Sparse/TestSparseContract.cpp
    Unit/Sparse/TestSparseStorage.cpp
    Unit/Sparse/TestSparseGraph.cpp
    Unit/Sparse/TestSparseOrdering.cpp
    Unit/Stats/TestStatsContract.cpp
    Unit/Stats/TestStatsPrng.cpp
    Unit/Stats/TestStatsStream.cpp
    Unit/Stats/TestStatsDistribution.cpp
    Unit/Optim/TestOptimContract.cpp
    Unit/Optim/TestOptimLineSearch.cpp
    Unit/Optim/TestOptimSolver.cpp
    Unit/Optim/TestOptimAllocFailure.cpp
    Unit/Autodiff/TestAutodiffForward.cpp
    Unit/Autodiff/TestAutodiffReverse.cpp
    Unit/Autodiff/TestAutodiffOperator.cpp
    Unit/Autodiff/TestAutodiffAllocFailure.cpp
    Unit/Platform/TestPlatformArray.cpp
    Unit/Platform/TestPlatformSerialize.cpp
    Unit/Platform/TestPlatformProbe.cpp
    Unit/Verify/TestVerifyBall.cpp
    Unit/Verify/TestVerifyInterval.cpp
    Unit/Verify/TestVerifyCertify.cpp
    Unit/Stats/TestStatsDescriptive.cpp
    Unit/Stats/TestStatsStatTest.cpp
    Unit/Stats/TestStatsAllocFailure.cpp
    Unit/Arith/TestArithBigIntWide.cpp
    Unit/Arith/TestArithBigIntProps.cpp
    # ── R12 波次：L0-Arith 多精度实数 + 跨类型转换（W-L1 交付，04 篇 rev4/rev5）──
    Unit/Arith/TestArithBigReal.cpp
    Unit/Arith/TestArithConvert.cpp
    # ── R7 波次预登记槽位（负责人冻结；组员只交付套件文件本体）────────────────
    # 机制沿用本文件 rev4 的既有做法：**文件名与入口符号由层负责人先冻结并登记**，
    # 组员不碰本登记表 ⇒ 消除并行期的多人写冲突，并杜绝「漏登记 ⇒ 覆盖悄悄消失」
    # （台账 A-057 的教训：12 个套件曾长期在盘上却从未接进本登记表）。
    # 槽位文件当前是**占位桩**（恒返回 1 ⇒ 判红）⇒ 未交付必须可见，不得假绿。
    Unit/NumberTheory/TestNumberTheoryPoly.cpp
    Unit/NumberTheory/TestNumberTheoryField.cpp
    Unit/Numeric/Extended/TestNumericTanhSinh.cpp
    Unit/Numeric/Extended/TestNumericSpline.cpp
    Unit/Linalg/Eigen/TestLinalgEigen.cpp
    Unit/Sparse/TestSparseBandBsr.cpp
    Unit/Sparse/TestSparseBandBsrConvert.cpp
    # ── R7 波次第五路预登记槽位（L2 符号代数；机制同上）──────────────────────
    Unit/Symbolic/TestSymbolic.cpp
    Unit/Symbolic/TestSymbolicDecide.cpp
    # ── 横切-G GPU 加速层（R11 交卷 W-GPU；2026-11-15 负责人补登记）──────────
    # ⚠ **A-057 的教训在此重演过一次**：12 个套件曾长期在盘上却从未接进本登记表
    #   ⇒「漏登记 ⇒ 覆盖悄悄消失」。本套件在 R11 交卷时**未登记** ⇒ 679 行断言
    #   **从未编译、从未运行**（台账 A-228）⇒ GPU 层的公共面**零执行证据**。
    #   本次由负责人补登记（跨路权：层负责人登记机制）。
    Unit/Gpu/TestGpu.cpp
)

# 框架头在 tests/ 下，测试源以 "Framework/xxx.h" 引用
target_include_directories(xmath_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

# xmath_core 的 PUBLIC include 目录（include/）随之传递，公共头无需再声明
target_link_libraries(xmath_tests PRIVATE xmath_core)

# L0-Arith 套件要链接精确算术层
target_link_libraries(xmath_tests PRIVATE xmath_arith)

# L3-Linalg 套件要链接稠密线性代数层
target_link_libraries(xmath_tests PRIVATE xmath_linalg)

# L7-特殊函数套件（Elementary / Gamma / Orthogonal / ErrorFunction）要链接特殊函数层
target_link_libraries(xmath_tests PRIVATE xmath_special)

# L6-数值方法套件（求积 / 插值 / 求根 / ODE / 微分 / 级数 / Chebyshev）要链接数值方法层
target_link_libraries(xmath_tests PRIVATE xmath_numeric)

# L10-计算几何套件（谓词 / 形状 / 构造）要链接计算几何层
target_link_libraries(xmath_tests PRIVATE xmath_geom)

# L1-数论套件（契约 / Bernoulli / 素性 / 分解）要链接数论层
target_link_libraries(xmath_tests PRIVATE xmath_numtheory)

# L4-稀疏与图套件（契约 / 存储 / 图 / 排序）要链接稀疏与图层
target_link_libraries(xmath_tests PRIVATE xmath_sparse)

# L2-符号代数套件（构造 / XSX 交换格式 / 能力路由 / 可判定号通道）要链接符号代数层。
# ⚠ 本层源文件由层负责人登记（cmake/layers/L2_Symbolic.cmake）；本行只是**链接**，
#   与「谁实现该层」无关 ⇒ 属负责人共享点，不构成路权越界。
target_link_libraries(xmath_tests PRIVATE xmath_symbolic)

# L8-随机数与统计套件（契约 / PRNG / 流分离 / 分布）要链接随机数与统计层
target_link_libraries(xmath_tests PRIVATE xmath_stats)

# M4 波次（L5 优化 / L9 自动微分 / L11 平台）的套件链接对应层。
# ⚠ **文件名与入口符号由层负责人预先冻结并登记**（接口先行）：组员只交付套件
#   文件本体，不碰本登记表——否则多人改同一张表 ⇒ 并行写冲突；漏登记 ⇒
#   「覆盖悄悄消失」（台账 A-057 的教训：12 个套件曾长期在盘上却从未执行）。
target_link_libraries(xmath_tests PRIVATE xmath_optim)
target_link_libraries(xmath_tests PRIVATE xmath_autodiff)
target_link_libraries(xmath_tests PRIVATE xmath_platform)

# 横切-V（可验证计算）套件要链接横切层；L0-Arith / L8 的补全套件链接已有层。
target_link_libraries(xmath_tests PRIVATE xmath_verify)

# 横切-G（GPU 加速层）套件要链接 GPU 层。
# ⚠ 本层在 `XM_WITH_CUDA=OFF` 时也有 **CPU 参考后端 + 透明回退** ⇒ 套件在默认
#   构型下**必须能编译能跑**（它验的是契约面与回退语义，不是真 GPU 加速）。
target_link_libraries(xmath_tests PRIVATE xmath_gpu)

# ── L7 特殊函数的 O1 逐点对账（MPFR 参照，21 篇 §4.1 的 O1 强 oracle）─────────
# MPFR **不是**本库的运行时依赖（ADR-3：零强制外部依赖）⇒ 参照测试是**独立**
# 可执行文件，主测试二进制不链接 MPFR。MPFR 缺失时参照测试**不构建**（并在
# 构建日志中显式说明），**不得**静默当作通过。
find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
    pkg_check_modules(XM_MPFR QUIET mpfr)
endif()
if(XM_MPFR_FOUND)
    add_executable(xmath_special_ref_tests
        Unit/Special/Reference/SpecialRef.cpp
        Unit/Special/Reference/SpecialRefAdv.cpp
        Unit/Special/Reference/TestSpecialRef.cpp
    )
    target_include_directories(xmath_special_ref_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_include_directories(xmath_special_ref_tests PRIVATE ${XM_MPFR_INCLUDE_DIRS})
    target_link_directories(xmath_special_ref_tests PRIVATE ${XM_MPFR_LIBRARY_DIRS})
    target_link_libraries(xmath_special_ref_tests PRIVATE xmath_special ${XM_MPFR_LIBRARIES})
    add_test(NAME xmath_special_ref_tests COMMAND xmath_special_ref_tests)
    message(STATUS "XMath: L7 的 MPFR 参照对账已启用（MPFR ${XM_MPFR_VERSION}）")

    # L7 进阶七族（Bessel / Elliptic / Hypergeometric / LambertW / ExpIntegral /
    # Zeta / Constants）的 MPFR 参照对账。
    # **独立可执行文件**（自带 main）⇒ 与 xmath_special_ref_tests 分开建：
    # 前者对账"核心四族"，后者对账"进阶七族" ⇒ 两族各自可单独直跑定位。
    # MPFR 缺这些族的同名函数（实测 mpfr.h 无 ei/e1/si/ci/hyp1f1/hyp2f1/
    # lambert_w/bessel_*/ellint_*）⇒ 参照侧用 MPFR 的**算术基元**自写。
    add_executable(xmath_special_ref_adv_tests
        Unit/Special/Reference/SpecialRefAdv.cpp
        Unit/Special/Reference/TestSpecialRefAdv.cpp
    )
    target_include_directories(xmath_special_ref_adv_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_include_directories(xmath_special_ref_adv_tests PRIVATE ${XM_MPFR_INCLUDE_DIRS})
    target_link_directories(xmath_special_ref_adv_tests PRIVATE ${XM_MPFR_LIBRARY_DIRS})
    target_link_libraries(xmath_special_ref_adv_tests PRIVATE xmath_special ${XM_MPFR_LIBRARIES})
    add_test(NAME xmath_special_ref_adv_tests COMMAND xmath_special_ref_adv_tests)
    message(STATUS "XMath: L7 进阶七族的 MPFR 参照对账已启用")

    # L7 的 Dirichlet L（ζ 族第三支）的 MPFR 256 位逐点对账。
    # **独立可执行文件**（自带 main）⇒ 与前两个参照可执行文件分开建：
    # 前者对账「核心四族」、其二对账「进阶七族」、本个对账「Dirichlet L 族」⇒
    # 三族各自可单独直跑定位。
    # ★ 源文件放在 `Unit/Special/Zeta/Reference/`（与被测同族）⇒ 既保持
    #   「同族聚在一处」的目录形态，又避开 `Unit/Special/` 的同类文件硬阈。
    add_executable(xmath_special_ref_dirichletl_tests
        Unit/Special/Zeta/Reference/SpecialRefDirichletL.cpp
        Unit/Special/Zeta/Reference/TestSpecialRefDirichletL.cpp
    )
    target_include_directories(xmath_special_ref_dirichletl_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_include_directories(xmath_special_ref_dirichletl_tests PRIVATE ${XM_MPFR_INCLUDE_DIRS})
    target_link_directories(xmath_special_ref_dirichletl_tests PRIVATE ${XM_MPFR_LIBRARY_DIRS})
    target_link_libraries(xmath_special_ref_dirichletl_tests PRIVATE xmath_special ${XM_MPFR_LIBRARIES})
    add_test(NAME xmath_special_ref_dirichletl_tests COMMAND xmath_special_ref_dirichletl_tests)
    message(STATUS "XMath: L7 Dirichlet L 族的 MPFR 参照对账已启用")

    # L10 计算几何的谓词 oracle（MPFR 8192 位字面齐次行列式，结构独立于被测）
    add_executable(xmath_geometry_ref_tests
        Unit/Geometry/Reference/GeometryRef.cpp
        Unit/Geometry/Reference/TestGeometryRef.cpp
    )
    target_include_directories(xmath_geometry_ref_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_include_directories(xmath_geometry_ref_tests PRIVATE ${XM_MPFR_INCLUDE_DIRS})
    target_link_directories(xmath_geometry_ref_tests PRIVATE ${XM_MPFR_LIBRARY_DIRS})
    target_link_libraries(xmath_geometry_ref_tests PRIVATE xmath_geom ${XM_MPFR_LIBRARIES})
    add_test(NAME xmath_geometry_ref_tests COMMAND xmath_geometry_ref_tests)
    message(STATUS "XMath: L10 的 MPFR 谓词对账已启用（MPFR ${XM_MPFR_VERSION}）")

    # L6 数值方法的层内 MPFR 参照（求积 / 插值 / 求根 / ODE / 微分 / 级数 /
    # Chebyshev 节点：参照侧用解析可算的闭式值与自写高精度递推）
    add_executable(xmath_numeric_ref_tests
        Unit/Numeric/Reference/NumericRef.cpp
        Unit/Numeric/Reference/TestNumericRef.cpp
    )
    target_include_directories(xmath_numeric_ref_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_include_directories(xmath_numeric_ref_tests PRIVATE ${XM_MPFR_INCLUDE_DIRS})
    target_link_directories(xmath_numeric_ref_tests PRIVATE ${XM_MPFR_LIBRARY_DIRS})
    target_link_libraries(xmath_numeric_ref_tests PRIVATE xmath_numeric ${XM_MPFR_LIBRARIES})
    add_test(NAME xmath_numeric_ref_tests COMMAND xmath_numeric_ref_tests)
    message(STATUS "XMath: L6 的 MPFR 参照对账已启用（MPFR ${XM_MPFR_VERSION}）")
else()
    message(STATUS "XMath: 未找到 MPFR ⇒ L6/L7/L10 的 O1 逐点对账**不构建**（不是通过）")
endif()

# L3 的结构纪律断言（07 篇 §6 锚点 27–29）要扫描源码目录 ⇒ 注入源码根目录
target_compile_definitions(xmath_tests PRIVATE XM_TEST_SOURCE_ROOT="${CMAKE_SOURCE_DIR}")

# L0-Arith 的内部表示头（src/Arith/Internal/）供白盒断言使用：
# 04 篇 §6 锚点 8 要求直接检查 XmBigIntRep 的不变量，公共面看不到 Rep。
target_include_directories(xmath_tests PRIVATE ${CMAKE_SOURCE_DIR}/src)

add_test(NAME xmath_tests COMMAND xmath_tests)
