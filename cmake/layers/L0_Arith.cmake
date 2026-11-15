# ==============================================================================
#  XMath — 层源文件清单：L0 精确与任意精度算术
#  文件:   cmake/layers/L0_Arith.cmake
#  职责:   登记本层已实现的源文件（接口先行：只登记已落地的实现）
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
#           2026-10-20  rev2  W2-O201/O202/O203：登记内置回退整数后端、整数 /
#                             有理数 / 定标数三个公共 API 实现
#           2026-10-22  rev3  台账 A-049：登记多字文本化底座（BigIntDecimal.cpp）
#           2026-10-23  rev4  W-F：两个「精确值 → f64」公共入口
#                             （XmBigInt_ToDouble / XmRational_ToDouble）**追加在既有
#                             TU 内** ⇒ 源文件清单**零变更**（BigInt.cpp 与
#                             Rational.cpp 已在册；双向核对通过）
#           2026-10-24  rev5  W-L1：登记多精度实数的两个实现 TU
#                             （BigReal.cpp：类型本体；Convert.cpp：跨类型转换族）
#                             —— 04 篇 §3 的文件规划表同步补这两行
# ==============================================================================

# 本层实现源文件清单（每行一个相对 src/ 的路径）。
# 纪律：**显式逐个登记，不用 glob**——glob 漏登记的后果是该实现永不编译，
#       而链接期只在"确有调用方"时才暴露，表现为"功能静默缺失"。
set(XM_SRC_L0_ARITH
    src/Arith/Backend/BigIntBuiltin.cpp
    src/Arith/Backend/BigIntDecimal.cpp
    src/Arith/Backend/BigRealMpfr.cpp
    src/Arith/Types/BigInt.cpp
    src/Arith/Types/Rational.cpp
    src/Arith/Types/Fixed.cpp
    src/Arith/Types/BigReal.cpp
    src/Arith/Types/Convert.cpp
    )

target_sources(xmath_arith PRIVATE ${XM_SRC_L0_ARITH})

# ── MPFR 后端（可选；缺后端时 L0 退化为内置的 53 位实现）────────────────────
# 为什么探测落在这里（而不是顶层 cmake/XMathOptions.cmake）：顶层的
#   `option(XM_WITH_MPFR ...)` **只下发编译期宏** `XM_HAVE_MPFR=1`，**不链接**
#   MPFR ⇒ 「开了开关却没有库」会在链接期表现为 undefined reference（而不是
#   configure 期报错）⇒ 那是最难定位的失败形态。本册是 L0-Arith 的路权文件，
#   探测与链接落在这里；**跨层文件（顶层 CMakeLists.txt / XMathOptions.cmake）
#   未动**（已写进交卷报告第 7 节交负责人裁定）。
#
# 纪律：探测不到 ⇒ **明确失败**（不静默降级）——降级会让「以为自己在用 MPFR」的
#   调用方拿到 53 位的结果而毫不知情（03 篇 §7 要求降级**可预知**）。
if(XM_WITH_MPFR)
    find_package(PkgConfig QUIET)
    if(NOT PKG_CONFIG_FOUND)
        message(FATAL_ERROR
            "XMath: XM_WITH_MPFR=ON 但找不到 pkg-config ⇒ 无法探测 MPFR。\n"
            "       请安装 pkg-config 与 libmpfr-dev，或把 XM_WITH_MPFR 置回 OFF\n"
            "       （**不得**静默降级为 53 位：那会让调用方误以为自己在用多精度）")
    endif()
    pkg_check_modules(XM_MPFR REQUIRED mpfr)
    target_include_directories(xmath_arith PRIVATE ${XM_MPFR_INCLUDE_DIRS})
    target_link_directories(xmath_arith PRIVATE ${XM_MPFR_LIBRARY_DIRS})
    target_link_libraries(xmath_arith PRIVATE ${XM_MPFR_LIBRARIES})
    message(STATUS "XMath: L0-Arith 的 MPFR 后端已启用（MPFR ${XM_MPFR_VERSION}）")
endif()
