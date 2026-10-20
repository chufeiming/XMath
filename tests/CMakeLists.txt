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
)

# 框架头在 tests/ 下，测试源以 "Framework/xxx.h" 引用
target_include_directories(xmath_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

# xmath_core 的 PUBLIC include 目录（include/）随之传递，公共头无需再声明
target_link_libraries(xmath_tests PRIVATE xmath_core)

add_test(NAME xmath_tests COMMAND xmath_tests)
