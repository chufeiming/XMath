# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  XMath — 工业级数学库内核引擎                                                ║
# ║  文件:   tests/CMakeLists.txt                                               ║
# ║  职责:   建 xmath_tests 可执行 + 注册 ctest                                   ║
# ║  说明:   源文件**显式逐个登记**（不用 glob）——漏登记的后果是该用例永不   ║
# ║          编译，且只在"确有调用方"时才暴露，表现为"覆盖悄悄消失"             ║
# ╚══════════════════════════════════════════════════════════════════════════╝

add_executable(xmath_tests
    Unit/Main.cpp
    Unit/Base/TestHeaders.cpp
    Unit/Base/TestNegPath.cpp
    Unit/Base/TestPrecision.cpp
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
    Unit/Numeric/TestNumericChebyshev.cpp
    Unit/Numeric/TestNumericQuadrature.cpp
    Unit/Numeric/TestNumericInterpolation.cpp
    Unit/Numeric/TestNumericRoot.cpp
    Unit/Numeric/TestNumericOde.cpp
    Unit/Numeric/TestNumericDifferentiate.cpp
    Unit/Numeric/TestNumericSeries.cpp
    Unit/Numeric/TestNumericContract.cpp
    Unit/Geometry/TestGeometryPredicate.cpp
    Unit/Geometry/TestGeometryShape.cpp
    Unit/Geometry/TestGeometryConstruction.cpp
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
