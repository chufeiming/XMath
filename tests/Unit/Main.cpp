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
int XmTest_NumericChebyshev_Run(void);
int XmTest_NumericQuadrature_Run(void);
int XmTest_NumericInterpolation_Run(void);
int XmTest_NumericRoot_Run(void);
int XmTest_NumericOde_Run(void);
int XmTest_NumericDifferentiate_Run(void);
int XmTest_NumericSeries_Run(void);
int XmTest_NumericContract_Run(void);
int XmTest_GeometryPredicate_Run(void);
int XmTest_GeometryShape_Run(void);
int XmTest_GeometryConstruction_Run(void);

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
        {"NumericChebyshev", XmTest_NumericChebyshev_Run},
        {"NumericQuadrature", XmTest_NumericQuadrature_Run},
        {"NumericInterpolation", XmTest_NumericInterpolation_Run},
        {"NumericRoot", XmTest_NumericRoot_Run},
        {"NumericOde", XmTest_NumericOde_Run},
        {"NumericDifferentiate", XmTest_NumericDifferentiate_Run},
        {"NumericSeries", XmTest_NumericSeries_Run},
        {"NumericContract", XmTest_NumericContract_Run},
        {"GeometryPredicate", XmTest_GeometryPredicate_Run},
        {"GeometryShape", XmTest_GeometryShape_Run},
        {"GeometryConstruction", XmTest_GeometryConstruction_Run},
    };
    return xmt::RunAll(kSuites, static_cast<int>(sizeof(kSuites) / sizeof(kSuites[0])), argc,
                       argv);
}
