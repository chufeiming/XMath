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
    src/Arith/Types/BigInt.cpp
    src/Arith/Types/Rational.cpp
    src/Arith/Types/Fixed.cpp
    src/Arith/Types/BigReal.cpp
    src/Arith/Types/Convert.cpp
    )

target_sources(xmath_arith PRIVATE ${XM_SRC_L0_ARITH})
