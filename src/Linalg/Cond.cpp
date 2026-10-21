/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Cond.cpp
 *  模块:   linalg（L3 稠密线性代数） / cond（条件数估计）
 *  职责:   1-范数条件数估计（1/cond₁ 的估计）与 2-范数真值请求的显式拒绝
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 只给估计、不给上界**：本层**不提供**条件数的上界 ⇒ 由它导出的任何
 *      前向误差界都只能是估计 ⇒ `err.abs` 恒为 +inf、`cert` 恒为
 *      `XM_CERT_UNVERIFIED`（07 篇 §4.8 的硬纪律）。
 *
 *      **R2 复用 LU 路径**：条件数估计走同一套分块 LU（部分主元），由三角因子
 *      逐列解 `A·x = e_j` 累加出 `‖A⁻¹‖₁` 的估计（`?GECON` 的语义）。
 *
 *      **R3 2-范数真值显式不支持**：调用方若要 2-范数条件数**真值**，返回
 *      `XM_UNSUPPORTED`——**不**用 1-范数代理冒充（07 篇 §4.8、§5）。
 *
 *      **R4 恒失败的入口不带选项**：`XmLinalg_Condition2Norm` 恒失败、不做任何计算
 *      ⇒ 传进来的选项永远不会被消费（死配置指针形参）⇒ 公共面上删掉该形参
 *      （骨架期，公共面越小越好）。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/condition、linalg/lu、linalg/internal/XmI_Linalg.h
 *  导出:   XmLinalg_ConditionQuery、XmLinalg_ConditionEstimate、
 *          XmLinalg_Condition2Norm
 *  不变量: 成功时 result->rcond > 0 且 <= 1；result->err.abs 恒为 +inf
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev2  XmLinalg_Condition2Norm 去掉未被消费的配置指针形参
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Condition.h"

#include "XMath/Linalg/LU.h"
#include "Internal/XmI_Linalg.h"

#include <cmath>

namespace {

using xm::linalg::Workspace;

/// 视图的 1-范数（逐列绝对值之和的最大者；**按视图步距**取值，不假设行主序）
/// @note 为什么不用 `xm::linalg::NormOne`：那个函数吃的是行主序连续缓冲，而
///       本入口的输入是任意步距的视图（列主序视图按行主序解释会取错元素）。
double ViewNormOne(const XmMatrixView* v)
{
    double best = 0.0;
    for (int64_t c = 0; c < v->cols; ++c) {
        double sum = 0.0;
        for (int64_t r = 0; r < v->rows; ++r) {
            const double x = v->data[(r * v->rowStride) + (c * v->colStride)];
            sum += (x < 0.0) ? -x : x;
        }
        if (sum > best) {
            best = sum;
        }
    }
    return best;
}

} /* namespace */

XmStatus XmLinalg_ConditionQuery(const XmMatrixView* a, const XmLinalgOpts* opts,
                                  XmLinalgQuery* q)
{
    if (q == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = xm::linalg::PrecheckSquare(a, opts, XM_LINALG_MAX_DIM_F64);
    if (st != XM_OK) {
        return st;
    }
    const int64_t n = a->rows;
    XmLinalg_QueryInit(q);
    /* 工作区 = LU 的内部工作区（n²+2n）+ LU 的因子缓冲（n²）+ 主元数组（n） */
    q->workspaceWords = (2 * n * n) + (3 * n);
    q->factorRows = 0;
    q->factorCols = 0;
    q->permLength = 0;
    q->secondRows = 0;
    q->secondCols = 0;
    q->scalarCount = 3;
    return XM_OK;
}

XmStatus XmLinalg_ConditionEstimate(const XmMatrixView* a, const XmLinalgOpts* opts, void* work,
                                     XmLinalgCondResult* result)
{
    if (result == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = xm::linalg::PrecheckSquare(a, opts, XM_LINALG_MAX_DIM_F64);
    if (st != XM_OK) {
        return st;
    }
    const int64_t n = a->rows;

    Workspace ws;
    const XmStatus wsSt = ws.Init(work, (2 * n * n) + (3 * n));
    if (wsSt != XM_OK) {
        return wsSt;
    }
    double* luWork = ws.Alloc((n * n) + (2 * n));
    double* luBuf = ws.Alloc(n * n);
    int64_t* pivotBuf = ws.AllocInts(n);
    if ((luWork == nullptr) || (luBuf == nullptr) || (pivotBuf == nullptr)) {
        return XM_OOM;
    }

    XmMatrixView luView;
    const XmStatus mk = XmLinalg_MakeRowMajorView(luBuf, n, n, &luView);
    if (mk != XM_OK) {
        return mk;
    }
    XmLinalgLuResult lu;
    lu.lu = luView;
    lu.pivot = pivotBuf;
    lu.pivotCount = 0;
    lu.growthUpper = 0.0;
    lu.rcond = 0.0;
    lu.err.abs = 0.0;
    lu.err.rel = 0.0;
    lu.cert = XM_CERT_UNVERIFIED;

    const XmStatus luSt = XmLinalg_LuFactor(a, opts, luWork, &lu);
    if (luSt != XM_OK) {
        return luSt;
    }

    const double normA1 = ViewNormOne(a);
    double normInvA1 = 0.0;
    if ((lu.rcond > 0.0) && (normA1 > 0.0)) {
        normInvA1 = 1.0 / (lu.rcond * normA1);
    }
    result->rcond = lu.rcond;
    result->condEstimate = (lu.rcond > 0.0) ? (1.0 / lu.rcond) : std::numeric_limits<double>::infinity();
    result->normA1 = normA1;
    result->normInvA1 = normInvA1;
    /* 条件数只给估计 ⇒ 无误差上界 ⇒ 诚实的 +inf */
    xm::linalg::FillUnknownBound(&result->err);
    result->cert = XM_CERT_UNVERIFIED;
    return XM_OK;
}

XmStatus XmLinalg_Condition2Norm(const XmMatrixView* a, void* work,
                                  double* value, XmErrBound* err)
{
    (void)a;
    (void)work;
    (void)value;
    (void)err;
    /* 必填出参为空 ⇒ 坏参数（先于"本层不支持"判定，07 篇 §6 锚点 19） */
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 2-范数条件数不可直接计算；本层只给 1-范数代理估计 ⇒ 显式拒绝（不冒充） */
    return XM_UNSUPPORTED;
}
