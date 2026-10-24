# ==============================================================================
#  XMath — 层源文件清单：L7 特殊函数
#  文件:   cmake/layers/L7_Special.cmake
#  职责:   登记本层已实现的源文件（显式逐个登记，禁 glob）
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
#           2026-10-21  rev2  **登记 L7 的实现源文件**（本层此前一直是空册 ⇒
#                             整个 L7 层**没有被编译进库** ⇒ 链接期报
#                             `undefined reference to XmSpecial_Erfc`；
#                             这正是「禁 glob」要防的反面：漏登记的实现永不编译，
#                             而链接期只在确有调用方时才暴露，表现为功能静默缺失。
#                             由构建图门禁 tools/gates/buildgraph.py 的 BG-REG
#                             规则强制「在盘 .cpp 必须逐个登记」）
#           2026-10-24  rev3  **登记 `src/Special/Zeta/DirichletL.cpp`**
#                             （Dirichlet L 的 f64 数值入口；L7 → L1 的字符取值
#                             原语消费点）⇒ 逐个列名，禁 glob（沿用 rev2 的理由）
#           2026-10-24  rev4  **登记 `src/Special/Zeta/ClosedForm.cpp`**
#                             （ζ(1−n) 与 L(1−n,χ) 的**精确闭式值**入口；L7 → L1
#                             的精确闭式值原语消费点，**薄封装：只转发 L1**）
#                             ⇒ 逐个列名，禁 glob（沿用 rev2 的理由）
# ==============================================================================

# 本层实现源文件清单（每行一个相对 src/ 的路径）。
# 纪律：**显式逐个登记，不用 glob**——glob 漏登记的后果是该实现永不编译，
#       而链接期只在"确有调用方"时才暴露，表现为"功能静默缺失"。
set(XM_SRC_L7_SPECIAL
    src/Special/Elementary/ExpLog.cpp
    src/Special/Elementary/Hyperbolic.cpp
    src/Special/Elementary/Pow.cpp
    src/Special/Elementary/SinCos.cpp
    src/Special/Gamma/Gamma.cpp
    src/Special/Gamma/GammaInc.cpp
    src/Special/Gamma/LGamma.cpp
    src/Special/Orthogonal/Ortho.cpp
    src/Special/ErrorFunction/Erf.cpp
    src/Special/ErrorFunction/Erfc.cpp
    src/Special/Constants/Constants.cpp
    src/Special/Constants/CatalanGlaisher.cpp
    src/Special/Zeta/Zeta.cpp
    src/Special/Zeta/DirichletL.cpp
    src/Special/Zeta/ClosedForm.cpp
    src/Special/Bessel/BesselJ.cpp
    src/Special/Bessel/BesselI.cpp
    src/Special/Bessel/BesselK.cpp
    src/Special/Bessel/BesselY.cpp
    src/Special/Elliptic/Elliptic.cpp
    src/Special/Elliptic/Carlson.cpp
    src/Special/Hypergeometric/Hypergeometric.cpp
    src/Special/LambertW/LambertW.cpp
    src/Special/ExponentialIntegral/ExponentialIntegral.cpp
    )

target_sources(xmath_special PRIVATE ${XM_SRC_L7_SPECIAL})
