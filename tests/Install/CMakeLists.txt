# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  XMath — 下游消费样例工程（M4-④ 验收物）                                    ║
# ║  文件:   tests/Install/CMakeLists.txt                                      ║
# ║  职责:   以**外部工程**身份 find_package(XMath CONFIG) 并链接导入目标      ║
# ║  说明:   **本工程与主构建无关**：不被主 CMakeLists.txt include，           ║
# ║            只由 tools/gates/installcheck.py 在临时目录里独立 configure      ║
# ║  变更:   2026-10-23  rev1  初版（M4-④「安装导出可被下游消费」的验收物）   ║
# ╚══════════════════════════════════════════════════════════════════════════╝
cmake_minimum_required(VERSION 3.20)

project(XMathInstallConsumer VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# ── 找包：CONFIG 模式 ────────────────────────────────────────────────────────
# ⚠ **CONFIG 是判据本身**：只认包配置文件（XMathConfig.cmake），不认
#   FindXMath.cmake 这类查找模块。后者由调用方自己写 ⇒ 查得到 Find 模块
#   **不能证明本仓可安装**；只有 CONFIG 模式能证明。
find_package(XMath CONFIG REQUIRED)

# ⚠ 包配置必须自报版本：没有 XMath_VERSION ⇒ 下游无法做版本对账，
#   这正是"包配置不完整"的典型形态 ⇒ 当场判红，不留到运行期。
if(NOT XMath_VERSION)
    message(FATAL_ERROR
        "XMathConfig.cmake 未设置 XMath_VERSION ⇒ 包配置不完整（安装/导出链有缺陷）")
endif()
message(STATUS "XMathInstallConsumer: 找到 XMath ${XMath_VERSION}（${XMath_DIR}）")

# ⚠ **再查一次，且带上版本号** ⇒ 顺带验证 XMathConfigVersion.cmake 可用、
#   且与 XMathConfig.cmake 自报的版本一致（版本文件缺失或错配 ⇒ 此处即红）。
#   版本号取**装出来的那个**，故本检查与本仓版本号演进无关（不会因升版假红）。
find_package(XMath "${XMath_VERSION}" CONFIG REQUIRED)

# ── 消费面：链接 install(EXPORT) 生成的导入目标 ──────────────────────────────
# 目标名是 `XMath::<目标名>`：install(EXPORT ... NAMESPACE XMath::) 的直接产物。
# 名字对不上 ⇒ configure 期即 "Target ... not found" ⇒ 门禁红。
add_executable(xmath_install_consumer Main.cpp)
target_link_libraries(xmath_install_consumer PRIVATE XMath::xmath_core)

enable_testing()
add_test(NAME xmath_install_consumer COMMAND xmath_install_consumer)
