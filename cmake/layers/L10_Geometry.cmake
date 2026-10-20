# ==============================================================================
#  XMath — 层源文件清单：L10 计算几何
#  文件:   cmake/layers/L10_Geometry.cmake
#  职责:   登记本层已实现的源文件
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
# ==============================================================================

set(XM_SRC_L10_GEOMETRY
    # src/Geometry/Predicate.cpp
    # src/Geometry/ConvexHull.cpp
    # src/Geometry/Delaunay.cpp
    # src/Geometry/Bounding.cpp
    )

target_sources(xmath_geom PRIVATE ${XM_SRC_L10_GEOMETRY})
