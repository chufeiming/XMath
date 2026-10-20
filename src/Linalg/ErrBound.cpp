/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ErrBound.cpp
 *  模块:   linalg（L3 稠密线性代数） / errbound（误差界归算）
 *  职责:   后向误差界归算、误差界出参填法（可计算上界 / 未知）与可判定性判定
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 只有可计算的量才是界**：本文件只提供"由输入与分解结果直接算出"的
 *      后向界（γ_n·scale）。凡是依赖"对未知真值的估计"的量（条件数、由此导出的
 *      前向界），**不得**经由本文件进入 `XmErrBound`（07 篇 §4.8）。
 *
 *      **R2 "误差界未知"是诚实的出口**：无法给出上界时填 `abs = +inf`，**不**填 0
 *      （填 0 等于宣称"精确"，03 篇 §3.1 明确禁止）。残差型诊断量另立类型
 *      （`XmLinalgResidual`），不塞进 `XmErrBound`（28 篇 D-14、03 篇 §3.4）。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/internal/XmI_Linalg.h
 *  导出:   xm::linalg::BackwardBound、FillUnknownBound、FillAbsBound、CertForBackwardError
 *  不变量: FillAbsBound 填入的 abs 恒为有限非负；FillUnknownBound 填入 +inf
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "Internal/XmI_Linalg.h"

#include <limits>

namespace xm {
namespace linalg {

double BackwardBound(int64_t n, double scale)
{
    return GammaN(n) * scale;
}

void FillUnknownBound(XmErrBound* err)
{
    if (err == nullptr) {
        return;
    }
    err->abs = std::numeric_limits<double>::infinity();
    err->rel = 0.0;
}

void FillAbsBound(XmErrBound* err, double absBound)
{
    if (err == nullptr) {
        return;
    }
    err->abs = absBound;
    err->rel = 0.0;
}

XmCert CertForBackwardError()
{
    return XM_CERT_BOUNDED;
}

} /* namespace linalg */
} /* namespace xm */
