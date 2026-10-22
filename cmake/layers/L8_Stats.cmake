# ==============================================================================
#  XMath — 层源文件清单：L8 随机数与统计
#  文件:   cmake/layers/L8_Stats.cmake
#  职责:   登记本层已实现的源文件
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
#           2026-10-22  rev2  **登记 L8 的实现源文件**（本层此前一直是空册 ⇒
#                             整个 L8 层**没有被编译进库** ⇒ 链接期报
#                             `undefined reference to XmStats_BitGenNext64`）。
#                             由构建图门禁 tools/gates/buildgraph.py 的 BG-REG
#                             规则强制「在盘 .cpp 必须逐个登记」。
#                             目录划分照 12 篇 §3：Generator（比特层）/ Distribution
#                             （分布层）/ Security（OS CSPRNG，**与 PRNG 物理
#                             分开**，12 篇 §4.6 的可检查落点）。
#           2026-10-23  rev3  **登记职责 4 的实现源文件**（描述统计与统计检验，
#                             12 篇 §1.1 的第四条职责此前一直是空的）：
#                             Description（描述统计：汇总 / 分位数 / 协方差）
#                             与 Test（统计检验：卡方拟合优度 / 单样本 KS）。
#                             目录划分照 12 篇 §3 的职责分栏。
# ==============================================================================

# 本层实现源文件清单（每行一个相对 src/ 的路径）。
# 纪律：**显式逐个登记，不用 glob**——glob 漏登记的后果是该实现永不编译，
#       而链接期只在确有调用方时才暴露，表现为功能静默缺失。
set(XM_SRC_L8_STATS
    src/Stats/Generator/BitGenerator.cpp
    src/Stats/Generator/Pcg64.cpp
    src/Stats/Generator/Philox4x64.cpp
    src/Stats/Generator/SeedSequence.cpp
    src/Stats/Generator/SplitMix64.cpp
    src/Stats/Generator/StreamSeparation.cpp
    src/Stats/Generator/Xoshiro256pp.cpp
    src/Stats/Distribution/Discrete.cpp
    src/Stats/Distribution/Exponential.cpp
    src/Stats/Distribution/Gamma.cpp
    src/Stats/Distribution/Normal.cpp
    src/Stats/Distribution/Uniform.cpp
    src/Stats/Distribution/Ziggurat.cpp
    src/Stats/Security/Csprng.cpp
    src/Stats/Description/Covariance.cpp
    src/Stats/Description/Describe.cpp
    src/Stats/Description/Quantile.cpp
    src/Stats/Test/ChiSquareGof.cpp
    src/Stats/Test/KsOneSample.cpp
    )

target_sources(xmath_stats PRIVATE ${XM_SRC_L8_STATS})

# Windows 的 OS CSPRNG 走 BCryptGenRandom（在 bcrypt.dll 里）⇒ 条件链接。
# ⚠ 这只是**平台 API 的链接依赖**，不是第三方库依赖（ADR-3 的零外部依赖
#   指的是"不引入第三方数学/工具库"；系统 CSPRNG 正是 12 篇 §4.6 指定的实现
#   方式："调用 OS 提供的 CSPRNG（BCryptGenRandom / getrandom(2) / arc4random_buf）
#   ⇒ 不自己实现加密算法"）。
if(WIN32)
    target_link_libraries(xmath_stats PRIVATE bcrypt)
endif()
