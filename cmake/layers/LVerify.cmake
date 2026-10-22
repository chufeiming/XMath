# ==============================================================================
#  XMath — 层源文件清单：横切 可验证计算
#  文件:   cmake/layers/LVerify.cmake
#  职责:   登记本层已实现的源文件（球算术 / 区间算术 / 误差认证）
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
#           2026-10-22  rev2  **登记横切-V 的实现源文件**（本层此前一直是空册 ⇒
#                             整个横切-V 层**没有被编译进库** ⇒ 链接期报
#                             `undefined reference to XmVerify_BallAdd`；
#                             这正是「禁 glob」要防的反面：漏登记的实现永不编译，
#                             而链接期只在"确有调用方"时才暴露，表现为功能静默缺失。
#                             由构建图门禁 tools/gates/buildgraph.py 的 BG-REG
#                             规则强制「在盘 .cpp 必须逐个登记」）
# ==============================================================================

# 本层实现源文件清单（每行一个相对 src/ 的路径）。
# 纪律：**显式逐个登记，不用 glob**——glob 漏登记的后果是该实现永不编译，
#       而链接期只在"确有调用方"时才暴露，表现为"功能静默缺失"。
# 注：层内私有头 src/Verify/Internal/XmI_VerifyCommon.h **不是**编译单元，
#     故不登记（门禁 BG-REG 只统计 .cpp）。
set(XM_SRC_LVERIFY
    src/Verify/Ball.cpp
    src/Verify/BallFunc.cpp
    src/Verify/BallSign.cpp
    src/Verify/Interval.cpp
    src/Verify/IntervalFunc.cpp
    src/Verify/IntervalRound.cpp
    src/Verify/Certify.cpp
    src/Verify/Exact.cpp
    src/Verify/Backend.cpp
    )

target_sources(xmath_verify PRIVATE ${XM_SRC_LVERIFY})
