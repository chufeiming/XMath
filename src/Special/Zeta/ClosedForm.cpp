/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ClosedForm.cpp
 *  模块:   special（L7 特殊函数） / zeta（ζ / Dirichlet L 的精确闭式值）
 *  职责:   ζ(1−n) 与 L(1−n,χ) 的精确闭式值入口（**薄封装：只转发 L1**）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本 TU 是薄封装：参数前置检查 + 委托转发**（05 篇 §4.4 纪律 15 / D-13
 *      的单一实现点）：ζ(1−n) 与 L(1−n,χ) 的**数学**全部由 L1 的
 *      `XmNumberTheory_ZetaClosedForm` / `XmNumberTheory_DirichletLClosedForm`
 *      承担 ⇒ 本 TU 内**没有**第二份 Bernoulli 表、**没有**字符算术、**没有**
 *      有理数算术 ⇒ 「两个层各有一份实现」在源码级**不可能出现**。
 *
 *      **R2 失败码原样透传**：L1 的失败码（XM_UNSUPPORTED / XM_OOM …）**原样**
 *      返回，**不吞掉、不改写**（尤其**不得**把 XM_UNSUPPORTED 改写成
 *      XM_NOT_IMPLEMENTED —— 那会把"能力边界"谎报成"未实现"，掩盖真实原因）。
 *
 *      **R3 失败不写出参**：任何非 XM_OK 的返回都**不写** `*out`（22 篇 §3.1 /
 *      03 篇 §3.3）⇒ `*out` 保持调用方传入的原值。⚠ **"不写"不是"写零"**：本 TU
 *      **不**在失败路径上给 `*out` 赋任何值（含 0 / nullptr）。
 *
 *      **R4 精确型入口不带误差界与证书**：输出恒为**精确有理数** ⇒ 误差恒为 0
 *      ⇒ 按 03 篇 §8 范式 1 的例外**不带** `XmErrBound`；精确值没有可信度不确定性
 *      ⇒ **不带** `XmCert`（**契约的有意取舍**，见 11 篇 §4.17 的「精确型入口」行）。
 *
 *      **R5 前置检查只覆盖机械可判的四件事**：`out` 为空 / `n < 0` / `n == 0` /
 *      `chi` 为空 ⇒ 其余语义（复字符、能力边界、结果是否装得下）**全部由 L1 判定**
 *      ⇒ 本层**不重复实现**任何数论判定（字符算术归 L1，05 篇 §4.4 纪律 17）。
 *------------------------------------------------------------------------------
 *  依赖:   special/zeta（公共头）、numbertheory/numtheory（L1 的精确闭式值原语）
 *  导出:   XmSpecial_ZetaClosedForm、XmSpecial_DirichletLClosedForm
 *  不变量: 失败路径不写出参；成功路径的 `*out` 是**新建**句柄（调用方负责释放）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（L7：ζ / Dirichlet L 的精确闭式值入口；R5）
 *============================================================================*/

#include "XMath/Special/Zeta.h"

#include "XMath/NumberTheory/NumTheory.h"

XmStatus XmSpecial_ZetaClosedForm(int32_t n, XmRational* out)
{
    /* 前置检查只覆盖机械可判的四件事（R5）；失败路径**不写** `*out`（R3） */
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (n < 0) {
        return XM_BAD_PARAM;
    }
    if (n == 0) {
        /* ζ(1) 是**极点**（11 篇 §4.11.5）⇒ 值不存在，不返回 ±inf */
        return XM_DOMAIN;
    }
    /* 委托 L1：失败码**原样透传**（R2）；成功时 L1 写出的就是**新建**句柄 */
    return XmNumberTheory_ZetaClosedForm(n, out);
}

XmStatus XmSpecial_DirichletLClosedForm(const XmDirichletChar chi, int32_t n, XmRational* out)
{
    /* 同上：前置检查只覆盖机械可判的四件事（R5）；失败路径**不写** `*out`（R3） */
    if ((out == nullptr) || (chi == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (n < 0) {
        return XM_BAD_PARAM;
    }
    if (n == 0) {
        /* 闭式公式含 1/n ⇒ n = 0 不在适用范围（11 篇 §4.17） */
        return XM_DOMAIN;
    }
    /* 委托 L1：失败码**原样透传**（R2）；L7 只读消费字符句柄，不释放、不缓存 */
    return XmNumberTheory_DirichletLClosedForm(chi, n, out);
}
