# ==============================================================================
#  XMath — 层源文件清单：横切 可验证计算
#  文件:   cmake/layers/LVerify.cmake
#  职责:   登记本层已实现的源文件（球算术 / 区间算术 / 可判定性）
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
# ==============================================================================

set(XM_SRC_LVERIFY
    # src/Verify/Ball.cpp
    # src/Verify/Interval.cpp
    # src/Verify/Predicate.cpp
    )

target_sources(xmath_verify PRIVATE ${XM_SRC_LVERIFY})
