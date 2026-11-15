# ==============================================================================
#  XMath — 层源文件清单：L6 数值方法
#  文件:   cmake/layers/L6_Numeric.cmake
#  职责:   登记本层已实现的源文件（显式逐个登记，禁 glob）
#  归属:   本层负责人独占维护
#  变更:   2026-10-20  rev1  初版（骨架期）
#           2026-10-21  rev2  W6-O601/O602：登记第一批实现（Chebyshev 节点生成器 /
#                             求积四件 / 插值四件）
#           2026-10-21  rev3  W6-O603/O604/O605：登记第二批实现（求根 / ODE 五件 /
#                             数值微分四件 / 级数加速两件），本层 21 个实现 TU
#                             全部登记完毕
#           2026-10-23  rev4  R7-WB（L6 补齐 tanh-sinh 与 B 样条）：登记两个新
#                             实现 TU（双指数求积 / B 样条插值），本层 23 个实现 TU
#           2026-10-24  rev5  W-K1（DOP853 落地）：登记新实现 TU
#                             src/Numeric/Ode/Dop853.cpp（12 级显式 RK 8(5,3)
#                             + 7 阶稠密输出），本层 24 个实现 TU
#           2026-11-15  rev6  W-R12-ARK（ARK/IMEX 落地）：登记新实现 TU
#                             src/Numeric/Ode/ArkImex.cpp（线性隐式型基对：
#                             步首 Jacobian + 稠密 LU + 步长加倍误差估计
#                             + 求解循环），本层 25 个实现 TU
# ==============================================================================

# 本层实现源文件清单（每行一个相对 src/ 的路径）。
# 纪律：**显式逐个登记，不用 glob**——glob 漏登记的后果是该实现永不编译，
#       而链接期只在"确有调用方"时才暴露，表现为"功能静默缺失"（门禁
#       tools/gates/buildgraph.py 的 BG-REG 判据据此设立）。
# 说明:
#       **本册是本层「实现 ↔ 公共头」的映射表**：每条登记都对应公共头里的一族
#       声明（门禁 plancheck 的 MIRROR 判据按函数级核对"每个公开声明在
#       src/<模块>/ 下有定义"，二者合起来保证"头—实现"既不悬空也不遗漏）。
#
#       **登记纪律**：新增 .cpp 必须**同一次提交**登记进本册；删除 .cpp 必须
#       **同一次提交**从本册移除（陈旧登记会被 BG-REG-STALE 判红）。注释掉的
#       登记行**不算**登记（骨架期的 `# src/...` 行）。
#
#       私有头 src/Numeric/Internal/XmI_Numeric.h 不是编译单元，不登记于此。
set(XM_SRC_L6_NUMERIC
    src/Numeric/Chebyshev/ChebyshevNodes.cpp
    src/Numeric/Quadrature/GLRule.cpp
    src/Numeric/Quadrature/Adaptive.cpp
    src/Numeric/Quadrature/ClenshawCurtis.cpp
    src/Numeric/Quadrature/TanhSinh.cpp
    src/Numeric/Quadrature/Integrate.cpp
    src/Numeric/Interpolation/Pchip.cpp
    src/Numeric/Interpolation/CubicSpline.cpp
    src/Numeric/Interpolation/ChebyshevInterp.cpp
    src/Numeric/Interpolation/BSpline.cpp
    src/Numeric/Interpolation/Interp.cpp
    src/Numeric/Root/Brent.cpp
    src/Numeric/Ode/StepControl.cpp
    src/Numeric/Ode/Rk45.cpp
    src/Numeric/Ode/Dop853.cpp
    src/Numeric/Ode/ArkImex.cpp
    src/Numeric/Ode/DenseOutput.cpp
    src/Numeric/Ode/Events.cpp
    src/Numeric/Ode/Solve.cpp
    src/Numeric/Diff/ComplexStep.cpp
    src/Numeric/Diff/Richardson.cpp
    src/Numeric/Diff/ChebyshevFit.cpp
    src/Numeric/Diff/Derivative.cpp
    src/Numeric/Series/Wynn.cpp
    src/Numeric/Series/EulerMaclaurin.cpp
    )

target_sources(xmath_numeric PRIVATE ${XM_SRC_L6_NUMERIC})
