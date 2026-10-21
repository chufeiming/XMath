/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Eigen.cpp
 *  模块:   linalg（L3 稠密线性代数） / eigen（特征值）
 *  职责:   特征值入口的实现占位（恒返回 XM_NOT_IMPLEMENTED，绝不冒充实现）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 骨架期不伪成功**：非对称 / 复特征值路径**在范围内**（20 篇 §2.5）但
 *      本版不实现 ⇒ 按 00 篇 §2 P1 返回 `XM_NOT_IMPLEMENTED`，**不得**用实对称
 *      路径冒充，也**不得**返回假结果（07 篇 §4.5、§6 验收锚点 23）。
 *
 *      **R2 实对称路径本轮同样留桩**：07 篇 §4.5 规划"第一版只实现实对称路径"，
 *      但本轮任务书的范围清单未列入特征值 ⇒ 两条路径都留桩。**留桩优于"实现一半"**：
 *      半成品的对称特征值会把未验证的数值结论交给调用方。偏差已登记。
 *
 *      **R3 留桩入口不带选项**：三条入口恒返回 `XM_NOT_IMPLEMENTED`、不做任何计算
 *      ⇒ 选项形参永远不会被消费（死配置指针形参）⇒ 公共面上删掉该形参
 *      （骨架期，公共面越小越好）。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/eigen、linalg/internal/XmI_Linalg.h
 *  导出:   XmLinalg_EigenQuery、XmLinalg_SymEigen、XmLinalg_NonsymEigen
 *  不变量: 三条入口在实现落地前恒返回 XM_NOT_IMPLEMENTED 且不写出参
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev2  三条入口去掉未被消费的配置指针形参
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Eigen.h"

#include "../Internal/XmI_Linalg.h"

XmStatus XmLinalg_EigenQuery(const XmMatrixView* a, XmLinalgQuery* q)
{
    (void)a;
    (void)q;
    return XM_NOT_IMPLEMENTED;
}

XmStatus XmLinalg_SymEigen(const XmMatrixView* a, void* work,
                            XmLinalgEigenResult* result)
{
    (void)a;
    (void)work;
    (void)result;
    return XM_NOT_IMPLEMENTED;
}

XmStatus XmLinalg_NonsymEigen(const XmMatrixView* a, void* work,
                               XmLinalgEigenResult* result)
{
    (void)a;
    (void)work;
    (void)result;
    return XM_NOT_IMPLEMENTED;
}
