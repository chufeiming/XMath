# ==============================================================================
#  XMath — 层源文件清单：L9 自动微分
#  文件:   cmake/layers/L9_Autodiff.cmake
#  职责:   登记本层已实现的源文件
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
#           2026-10-23  rev2  **登记 L9 的实现源文件**（本层此前一直是空册 ⇒
#                             整个 L9 层**没有被编译进库** ⇒ 公共头冻结的入口
#                             全部没有定义；这正是「禁 glob」要防的反面：漏登记的
#                             实现永不编译，而链接期只在确有调用方时才暴露，
#                             表现为"功能静默缺失"。由构建图门禁
#                             tools/gates/buildgraph.py 的 BG-REG 规则强制
#                             「在盘 .cpp 必须逐个登记」）
#             登记清单按 13 篇 §3 的模块划分给出：一个文件恰好一个可陈述的职责。
#             13 篇 §3 列出的 ErrorProp / Nondiff / BranchSense / VerifyBall /
#             BackendEnzyme 五个文件**未登记**：它们的职责在本层落地时被并入了
#             求值内核（GraphEval.cpp）与高阶路径（HighOrder.cpp）——不可微点与
#             分支标记是求值过程中就地产生的状态，单独成文件反而会引入第二处
#             状态源；VerifyBall 依赖横切-V，尚未落地；BackendEnzyme 是 M4+ 的
#             可选对接，默认不编译。详见 13 篇的"文档不再承诺"节。
#             2026-10-23  rev3  登记 `src/Autodiff/Taylor.cpp`（泰勒模式：单次扫描
#                             携带截断泰勒级数 ⇒ 1..k 阶方向导数；L9-T7）
# ==============================================================================

# 本层实现源文件清单（每行一个相对 src/ 的路径）。
# 纪律：**显式逐个登记，不用 glob**——glob 漏登记的后果是该实现永不编译，
#       而链接期只在"确有调用方"时才暴露，表现为"功能静默缺失"。
set(XM_SRC_L9_AUTODIFF
    src/Autodiff/Forward.cpp
    src/Autodiff/Graph.cpp
    src/Autodiff/GraphEval.cpp
    src/Autodiff/HighOrder.cpp
    src/Autodiff/OpCatalog.cpp
    src/Autodiff/Registry.cpp
    src/Autodiff/Reverse.cpp
    src/Autodiff/ReverseTapeFree.cpp
    src/Autodiff/Taylor.cpp
    )

target_sources(xmath_autodiff PRIVATE ${XM_SRC_L9_AUTODIFF})
