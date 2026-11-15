/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Main.cpp
 *  模块:   tests（T1 断言层） / runner 入口
 *  职责:   套件中心登记表 + xmt::RunAll 执行
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **单一 main**：多 .cpp 各带 main 会在链接期冲突；套件以中心登记表注册
 *      （表驱动），新增套件只改一处。
 *
 *      **支持子串过滤与列表**：
 *          xmath_tests                全量
 *          xmath_tests --filter Pre   子串过滤
 *          xmath_tests --list         列表
 *      过滤命中 0 个套件时 Runner 返回 2（空跑判红，见 Framework/Runner.h）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Runner.h + 各套件 Run 入口
 *  导出:   main
 *  不变量: 任一套件失败 ⇒ 退出码非 0；无套件被执行 ⇒ 退出码 2
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *      2026-10-21  rev2  登记 L7 进阶七族套件（Bessel / Constants / Elliptic /
 *                         ExponentialIntegral / Hypergeometric / LambertW / Zeta）
 *                         —— 套件文件由 L7 组员产出，**中心登记表由层负责人登记**
 *                         （组员不碰本文件）⇒ 否则新套件永不执行，表现为
 *                         "覆盖悄悄消失"。
 *      2026-10-22  rev3  登记 L1 / L4 / L8 的 12 个套件（三个 lost 组员的套件
 *                         文件已在盘上，但**从未接进本登记表**⇒ 它们的覆盖从未
 *                         真正执行过，表现为"层看起来有测试，跑起来一条没有"）。
 *                         L8 四个入口带 C 链接 ⇒ 前置声明同规格。
 *      2026-10-22  rev4  预登记 M4 波次的九个套件（L5 优化 3 / L9 自动微分 3 /
 *                         L11 平台 3）——**文件名与入口符号由层负责人先冻结**，
 *                         组员只交付套件文件本体⇒ 消除并行期"多人改同一张
 *                         登记表"的写冲突，并杜绝"漏登记 ⇒ 覆盖悄悄消失"。
 *      2026-10-24  rev5  登记 R12 波次 L0-Arith 的两个新套件（多精度实数
 *                         `XmTest_ArithBigReal_Run` + 跨类型转换
 *                         `XmTest_ArithConvert_Run`，W-L1 交付，04 篇 rev4/rev5）
 *                         —— ⚠ 这两个入口**不带 C 链接** ⇒ 前置声明**不加**
 *                         `extern "C"`（与上面那批带 C 链接的入口规格不同）。
 *============================================================================*/

#include "Framework/Runner.h"

int XmTest_Headers_Run(void);
int XmTest_NegPath_Run(void);
int XmTest_Precision_Run(void);
int XmTest_ArithHeaders_Run(void);
int XmTest_ArithNegPath_Run(void);
int XmTest_ArithProperties_Run(void);
int XmTest_LinalgLu_Run(void);
int XmTest_LinalgQr_Run(void);
int XmTest_LinalgCholesky_Run(void);
int XmTest_LinalgBand_Run(void);
int XmTest_LinalgSvd_Run(void);
int XmTest_LinalgRank_Run(void);
int XmTest_LinalgRandomized_Run(void);
int XmTest_LinalgContract_Run(void);
int XmTest_LinalgStructure_Run(void);
int XmTest_SpecialElementary_Run(void);
int XmTest_SpecialGamma_Run(void);
int XmTest_SpecialOrthogonal_Run(void);
int XmTest_SpecialErrorFunction_Run(void);
int XmTest_SpecialBessel_Run(void);
int XmTest_SpecialConstants_Run(void);
int XmTest_SpecialElliptic_Run(void);
int XmTest_SpecialExponentialIntegral_Run(void);
int XmTest_SpecialHypergeometric_Run(void);
int XmTest_SpecialLambertW_Run(void);
int XmTest_SpecialZeta_Run(void);
int XmTest_SpecialDirichletL_Run(void);
int XmTest_SpecialZetaClosedForm_Run(void);
int XmTest_NumericChebyshev_Run(void);
int XmTest_NumericQuadrature_Run(void);
int XmTest_NumericInterpolation_Run(void);
int XmTest_NumericRoot_Run(void);
int XmTest_NumericOde_Run(void);
int XmTest_NumericDifferentiate_Run(void);
int XmTest_NumericSeries_Run(void);
int XmTest_NumericContract_Run(void);
int XmTest_NumericBounds_Run(void);
int XmTest_GeometryPredicate_Run(void);
int XmTest_GeometryShape_Run(void);
int XmTest_GeometryConstruction_Run(void);
int XmTest_GeometryAllocFailure_Run(void);
int XmTest_NumberTheoryContract_Run(void);
int XmTest_NumberTheoryBernoulli_Run(void);
int XmTest_NumberTheoryPrimality_Run(void);
int XmTest_NumberTheoryFactor_Run(void);
int XmTest_NumberTheoryAllocFailure_Run(void);
int XmTest_SparseContract_Run(void);
int XmTest_SparseStorage_Run(void);
int XmTest_SparseGraph_Run(void);
int XmTest_SparseOrdering_Run(void);
/* L8 的四个套件入口带 C 链接（组员在头文件里用 extern "C" 声明）⇒
   此处的前置声明必须同规格，否则链接期符号不匹配（表现为 undefined reference）。 */
extern "C" int XmTest_StatsContract_Run(void);
extern "C" int XmTest_StatsPrng_Run(void);
extern "C" int XmTest_StatsStream_Run(void);
extern "C" int XmTest_StatsDistribution_Run(void);
/* M4 波次（L5 优化 / L9 自动微分 / L11 平台）的十一个套件入口。
   ⚠ **由层负责人预先冻结并登记**（接口先行）：组员只交付套件文件本体，
   不碰本登记表——否则并行写冲突，且漏登记表现为「覆盖悄悄消失」。 */
extern "C" int XmTest_OptimContract_Run(void);
extern "C" int XmTest_OptimLineSearch_Run(void);
extern "C" int XmTest_OptimSolver_Run(void);
extern "C" int XmTest_OptimAllocFailure_Run(void);
extern "C" int XmTest_AutodiffForward_Run(void);
extern "C" int XmTest_AutodiffReverse_Run(void);
extern "C" int XmTest_AutodiffOperator_Run(void);
extern "C" int XmTest_AutodiffAllocFailure_Run(void);
extern "C" int XmTest_PlatformArray_Run(void);
extern "C" int XmTest_PlatformSerialize_Run(void);
extern "C" int XmTest_PlatformProbe_Run(void);
/* 第二批预登记：横切-V 三个套件 + L8 补全两个 + L0-Arith 多字大整数两个。 */
extern "C" int XmTest_VerifyBall_Run(void);
extern "C" int XmTest_VerifyInterval_Run(void);
extern "C" int XmTest_VerifyCertify_Run(void);
extern "C" int XmTest_StatsDescriptive_Run(void);
extern "C" int XmTest_StatsStatTest_Run(void);
extern "C" int XmTest_StatsAllocFailure_Run(void);
extern "C" int XmTest_ArithBigIntWide_Run(void);
extern "C" int XmTest_ArithBigIntProps_Run(void);
/* 第三批预登记：L0-Core 的行 ↔ 列主序重排原语（W15 交卷）。
   入口符号由层负责人预先冻结并登记（接口先行）；组员只交付套件文件本体。 */
extern "C" int XmTest_CoreLayout_Run(void);
/* 第四批预登记（R7 波次）：L1 数论第二批 / L6 数值方法补齐 / L3 特征值。
   同上：**入口符号与文件名由负责人先冻结并登记**（接口先行）；组员只交付套件
   文件本体，不碰本登记表 ⇒ 消除并行期"多人改同一张登记表"的写冲突。
   当前槽位文件是**占位桩**（恒返回 1）⇒ 未交付必然判红，不会出现"跑得通但
   什么都没断言"的假绿（01 篇 §9 第 11 条）。 */
extern "C" int XmTest_NumberTheoryPoly_Run(void);
extern "C" int XmTest_NumberTheoryField_Run(void);
/* R9 收官期新增：L1 数论原语与精确闭式（R9-WNB 交付，05 篇 §2.4 ②③）。
   入口带 C 链接（组员在套件文件里用 extern "C" 定义）⇒ 此处前置声明必须同规格，
   否则链接期符号不匹配（表现为 undefined reference）。 */
extern "C" int XmTest_NumberTheoryNumTheory_Run(void);
extern "C" int XmTest_NumericTanhSinh_Run(void);
extern "C" int XmTest_NumericSpline_Run(void);
extern "C" int XmTest_LinalgEigen_Run(void);
extern "C" int XmTest_SparseBandBsr_Run(void);
extern "C" int XmTest_SparseBandBsrConvert_Run(void);
extern "C" int XmTest_Symbolic_Run(void);
extern "C" int XmTest_SymbolicDecide_Run(void);
/* R12 波次：L0-Arith 多精度实数与跨类型转换（W-L1 交付，04 篇 rev4 / rev5）。
   ⚠ 这两个套件的入口**不带 C 链接**（组员在套件文件里用普通 C++ 链接定义）
   ⇒ 此处前置声明**必须同规格**（不加 extern "C"），否则链接期符号不匹配
   （表现为 undefined reference）——与上面那批带 C 链接的入口**不同**，勿混。 */
int XmTest_ArithBigReal_Run(void);
int XmTest_ArithConvert_Run(void);

/* 横切-G（GPU 加速层）：入口**带 C 链接**（`tests/Unit/Gpu/TestGpu.cpp` 侧用
   `extern "C" int XmTest_Gpu_Run(void)` 定义）⇒ 此处前置声明**必须同规格**
   （加 `extern "C"`），否则链接期符号不匹配（undefined reference）。
   ⚠ 2026-11-15 负责人补登记：R11 交卷时本套件**未进本表** ⇒ 679 行断言
     **从未执行**（台账 A-228；A-057 同款病灶）。 */
extern "C" int XmTest_Gpu_Run(void);

int main(int argc, char** argv)
{
    static const xmt::Suite kSuites[] = {
        {"Headers",   XmTest_Headers_Run},
        {"NegPath",   XmTest_NegPath_Run},
        {"Precision", XmTest_Precision_Run},
        {"ArithHeaders",   XmTest_ArithHeaders_Run},
        {"ArithNegPath",   XmTest_ArithNegPath_Run},
        {"ArithProperties", XmTest_ArithProperties_Run},
        {"LinalgLu", XmTest_LinalgLu_Run},
        {"LinalgQr", XmTest_LinalgQr_Run},
        {"LinalgCholesky", XmTest_LinalgCholesky_Run},
        {"LinalgBand", XmTest_LinalgBand_Run},
        {"LinalgSvd", XmTest_LinalgSvd_Run},
        {"LinalgRank", XmTest_LinalgRank_Run},
        {"LinalgRandomized", XmTest_LinalgRandomized_Run},
        {"LinalgContract", XmTest_LinalgContract_Run},
        {"LinalgStructure", XmTest_LinalgStructure_Run},
        {"SpecialElementary", XmTest_SpecialElementary_Run},
        {"SpecialGamma", XmTest_SpecialGamma_Run},
        {"SpecialOrthogonal", XmTest_SpecialOrthogonal_Run},
        {"SpecialErrorFunction", XmTest_SpecialErrorFunction_Run},
        {"SpecialBessel", XmTest_SpecialBessel_Run},
        {"SpecialConstants", XmTest_SpecialConstants_Run},
        {"SpecialElliptic", XmTest_SpecialElliptic_Run},
        {"SpecialExponentialIntegral", XmTest_SpecialExponentialIntegral_Run},
        {"SpecialHypergeometric", XmTest_SpecialHypergeometric_Run},
        {"SpecialLambertW", XmTest_SpecialLambertW_Run},
        {"SpecialZeta", XmTest_SpecialZeta_Run},
        {"SpecialDirichletL", XmTest_SpecialDirichletL_Run},
        {"SpecialZetaClosedForm", XmTest_SpecialZetaClosedForm_Run},
        {"NumericChebyshev", XmTest_NumericChebyshev_Run},
        {"NumericQuadrature", XmTest_NumericQuadrature_Run},
        {"NumericInterpolation", XmTest_NumericInterpolation_Run},
        {"NumericRoot", XmTest_NumericRoot_Run},
        {"NumericOde", XmTest_NumericOde_Run},
        {"NumericDifferentiate", XmTest_NumericDifferentiate_Run},
        {"NumericSeries", XmTest_NumericSeries_Run},
        {"NumericContract", XmTest_NumericContract_Run},
        {"NumericBounds", XmTest_NumericBounds_Run},
        {"GeometryPredicate", XmTest_GeometryPredicate_Run},
        {"GeometryShape", XmTest_GeometryShape_Run},
        {"GeometryConstruction", XmTest_GeometryConstruction_Run},
        {"GeometryAllocFailure", XmTest_GeometryAllocFailure_Run},
        {"NumberTheoryContract", XmTest_NumberTheoryContract_Run},
        {"NumberTheoryBernoulli", XmTest_NumberTheoryBernoulli_Run},
        {"NumberTheoryPrimality", XmTest_NumberTheoryPrimality_Run},
        {"NumberTheoryFactor", XmTest_NumberTheoryFactor_Run},
        {"NumberTheoryAllocFailure", XmTest_NumberTheoryAllocFailure_Run},
        {"SparseContract", XmTest_SparseContract_Run},
        {"SparseStorage", XmTest_SparseStorage_Run},
        {"SparseGraph", XmTest_SparseGraph_Run},
        {"SparseOrdering", XmTest_SparseOrdering_Run},
        {"StatsContract", XmTest_StatsContract_Run},
        {"StatsPrng", XmTest_StatsPrng_Run},
        {"StatsStream", XmTest_StatsStream_Run},
        {"StatsDistribution", XmTest_StatsDistribution_Run},
        {"OptimContract", XmTest_OptimContract_Run},
        {"OptimLineSearch", XmTest_OptimLineSearch_Run},
        {"OptimSolver", XmTest_OptimSolver_Run},
        {"OptimAllocFailure", XmTest_OptimAllocFailure_Run},
        {"AutodiffForward", XmTest_AutodiffForward_Run},
        {"AutodiffReverse", XmTest_AutodiffReverse_Run},
        {"AutodiffOperator", XmTest_AutodiffOperator_Run},
        {"AutodiffAllocFailure", XmTest_AutodiffAllocFailure_Run},
        {"PlatformArray", XmTest_PlatformArray_Run},
        {"PlatformSerialize", XmTest_PlatformSerialize_Run},
        {"PlatformProbe", XmTest_PlatformProbe_Run},
        {"VerifyBall", XmTest_VerifyBall_Run},
        {"VerifyInterval", XmTest_VerifyInterval_Run},
        {"VerifyCertify", XmTest_VerifyCertify_Run},
        {"StatsDescriptive", XmTest_StatsDescriptive_Run},
        {"StatsStatTest", XmTest_StatsStatTest_Run},
        {"StatsAllocFailure", XmTest_StatsAllocFailure_Run},
        {"ArithBigIntWide", XmTest_ArithBigIntWide_Run},
        {"ArithBigIntProps", XmTest_ArithBigIntProps_Run},
        {"CoreLayout", XmTest_CoreLayout_Run},
        /* R7 波次预登记槽位（占位桩 ⇒ 交付前恒红；交付后由真实套件整体替换）。 */
        {"NumberTheoryPoly", XmTest_NumberTheoryPoly_Run},
        {"NumberTheoryField", XmTest_NumberTheoryField_Run},
        /* R9 收官期：L1 数论原语与精确闭式（R9-WNB 交付）。已由占位桩替换为真实套件
           ⇒ 登记后该槽位不再是「交付前恒红」的占位。 */
        {"NumberTheoryNumTheory", XmTest_NumberTheoryNumTheory_Run},
        {"NumericTanhSinh", XmTest_NumericTanhSinh_Run},
        {"NumericSpline", XmTest_NumericSpline_Run},
        {"LinalgEigen", XmTest_LinalgEigen_Run},
        {"SparseBandBsr", XmTest_SparseBandBsr_Run},
        {"SparseBandBsrConvert", XmTest_SparseBandBsrConvert_Run},
        {"Symbolic", XmTest_Symbolic_Run},
        {"SymbolicDecide", XmTest_SymbolicDecide_Run},
        /* R12 波次：L0-Arith 多精度实数 + 跨类型转换（W-L1 交付）。
           入口不带 C 链接 ⇒ 前置声明同上，必须同规格。 */
        {"ArithBigReal", XmTest_ArithBigReal_Run},
        {"ArithConvert", XmTest_ArithConvert_Run},
        /* 横切-G GPU 加速层（R11 交卷 W-GPU；2026-11-15 负责人补登记）。
           入口带 C 链接 ⇒ 前置声明同上，必须同规格。
           ⚠ 登记前本套件从未编译、从未运行 ⇒ GPU 公共面零执行证据（A-228）。 */
        {"Gpu", XmTest_Gpu_Run},
    };
    return xmt::RunAll(kSuites, static_cast<int>(sizeof(kSuites) / sizeof(kSuites[0])), argc,
                       argv);
}
