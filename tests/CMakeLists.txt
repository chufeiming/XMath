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
)

# 框架头在 tests/ 下，测试源以 "Framework/xxx.h" 引用
target_include_directories(xmath_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

# xmath_core 的 PUBLIC include 目录（include/）随之传递，公共头无需再声明
target_link_libraries(xmath_tests PRIVATE xmath_core)

# L0-Arith 套件要链接精确算术层
target_link_libraries(xmath_tests PRIVATE xmath_arith)

# L3-Linalg 套件要链接稠密线性代数层
target_link_libraries(xmath_tests PRIVATE xmath_linalg)

# L3 的结构纪律断言（07 篇 §6 锚点 27–29）要扫描源码目录 ⇒ 注入源码根目录
target_compile_definitions(xmath_tests PRIVATE XM_TEST_SOURCE_ROOT="${CMAKE_SOURCE_DIR}")

# L0-Arith 的内部表示头（src/Arith/Internal/）供白盒断言使用：
# 04 篇 §6 锚点 8 要求直接检查 XmBigIntRep 的不变量，公共面看不到 Rep。
target_include_directories(xmath_tests PRIVATE ${CMAKE_SOURCE_DIR}/src)

add_test(NAME xmath_tests COMMAND xmath_tests)
