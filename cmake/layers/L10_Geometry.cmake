# ==============================================================================
#  XMath — 层源文件清单：L10 计算几何
#  文件:   cmake/layers/L10_Geometry.cmake
#  职责:   登记本层已实现的源文件（显式逐个登记，禁 glob）
#  归属:   本层负责人独占维护
#  说明:   漏登记的后果是该实现**永不编译**，且只在"确有调用方"时才暴露，
#          表现为"功能静默缺失"（01 篇 §1 的纪律）。
#  变更:   2026-10-20  rev1  初版（骨架期）
#          2026-10-21  rev2  L10-T1：登记 L10 计算几何的实现源文件（谓词内核 /
#                            凸包 / Delaunay / 包围体 / 鲁棒构造）
#          2026-10-21  rev3  按 28 篇 D-25 去掉层内自研 atan2（Angle.cpp）：
#                            最小内角改调 L7 的 XmSpecial_Atan2
# ==============================================================================

# 本层实现源文件清单（每行一个相对 src/ 的路径）。
# 纪律：**显式逐个登记，不用 glob**——glob 漏登记的后果是该实现永不编译，
#       而链接期只在"确有调用方"时才暴露，表现为"功能静默缺失"。
#
# 目录布局说明：按 01 篇 §7.3「同目录同类实现 >= 6 文件 ⇒ 建聚合子目录」与
# 门禁 G4 的目录扇出阈值（src 软 8 / 硬 12），本层按职责分四个聚合子目录：
#   Predicate/   —— 鲁棒谓词（三段结构与四谓词）
#   Shape/       —— 组合结构（凸包 / Delaunay / 包围体）
#   Construction/—— 鲁棒构造（求交 / 包含 / 多边形）
#   Internal/    —— 层内私有实现（展开算术内核与共用基元）
#
# 登记纪律（01 篇 §7.1）：**逐个显式登记，禁 glob**；**册里有、盘上没有**
# 同样判红（门禁 BG-REG-STALE）—— "漏登记"会让实现永不编译（功能静默缺失），
# "悬空登记"会让全仓 configure 直接失败 ⇒ 两者都必须归零。
#
# ⚠ **跨层链接边（28 篇 D-25）**：本层的 Delaunay 质量量调用 L7 的
#   `XmSpecial_Atan2`（L10 → L7 是向下依赖 ⇒ 合法）⇒ 链接 `xmath_geom` 的
#   目标必须同时链接 `xmath_special`。该边写在 `cmake/XMathLayers.cmake`
#   （`target_link_libraries(xmath_geom PUBLIC xmath_special)`，由负责人维护）；
#   **缺这条边 ⇒ 链接期报 undefined reference to `XmSpecial_Atan2`**。
set(XM_SRC_L10_GEOMETRY
    src/Geometry/Internal/Expansion.cpp
    src/Geometry/Internal/ExpansionArith.cpp
    src/Geometry/Predicate/ExpoGuard.cpp
    src/Geometry/Predicate/PredicateCommon.cpp
    src/Geometry/Predicate/Orient2d.cpp
    src/Geometry/Predicate/Orient3d.cpp
    src/Geometry/Predicate/InCircle.cpp
    src/Geometry/Predicate/InSphere.cpp
    src/Geometry/Shape/ConvexHull.cpp
    src/Geometry/Shape/Delaunay.cpp
    src/Geometry/Shape/Bounding.cpp
    src/Geometry/Construction/Intersect.cpp
    src/Geometry/Construction/Containment.cpp
    src/Geometry/Construction/Polygon.cpp
    )

target_sources(xmath_geom PRIVATE ${XM_SRC_L10_GEOMETRY})
