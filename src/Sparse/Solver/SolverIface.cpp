/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SolverIface.cpp
 *  模块:   sparse（L4 稀疏与图） / solver（求解器接口与统一诊断）
 *  职责:   能力探测、两段式调度、四类失败语义映射与独立残差计算
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本层不含求解器**：能力探测恒返回 `XM_UNSUPPORTED`（后端缺失），
 *      没有 vtable 时 `XmSparse_Solve` 恒返回 `XM_NOT_IMPLEMENTED` —— **绝不
 *      返回伪成功**（23 篇 §4 第 3 条）。求解器由调用方链接后端并提供 vtable。
 *
 *      **R2 残差由 XMath 独立重算**：后端自报的残差**不被采信**（08 篇 §4.7）——
 *      后端算的是"它自己的"残差，量纲 / 范数 / 归一化都可能不同 ⇒ 成功路径上
 *      本层用**无穷范数**重算并**覆写** `residualNorm`。
 *
 *      **R3 失败时本层不写 `x` 与 `r`**（22 篇 §3.1）：后端在失败前写进报告的
 *      诊断量本层**不擦除**也不保证其内容（调用方不得依赖）—— 这条同时保住了
 *      "填充超限 ⇒ `fillActual` / `fillLimit` 可读"（08 篇 §6 锚点 20）与
 *      "奇异 ⇒ 报告不被写入"（锚点 19）两者的区分。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、sparse/formats、sparse/solver
 *  导出:   XmSparse_SolverCapability、XmSparse_Solve
 *  不变量: ① 成功时 `residualNorm` 恒等于 XMath 实测值；② 失败时本层不写
 *          `x` 与 `r`；③ `query` 判不支持 ⇒ `solve` 返回 XM_UNSUPPORTED
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 求解器接口）
 *============================================================================*/
#include "XMath/Sparse/Solver.h"

#include "Sparse/Internal/XmI_Sparse.h"

#include <cmath>
#include <limits>

namespace {

/// 无穷范数残差 ‖A x − b‖∞（按行内列序升序累加 ⇒ 求和顺序固定）
/// @note 仅结构矩阵（values == NULL）没有可算的残差 ⇒ 调用方须先判掉。
XmStatus ComputeResidual(const XmSparseMatrix& a, const double* x, const double* b, double* out)
{
    double res = 0.0;
    for (int64_t r = 0; r < a.rows; ++r) {
        double acc = 0.0;
        const int64_t beg = xm::sparse::IndexGet(a.rowPtr, r);
        const int64_t end = xm::sparse::IndexGet(a.rowPtr, r + 1);
        for (int64_t k = beg; k < end; ++k) {
            const int64_t c = xm::sparse::IndexGet(a.colIdx, k);
            acc += a.values[k] * x[c];
        }
        const double d = acc - b[r];
        const double ad = std::fabs(d);
        if (ad > res) {
            res = ad;
        }
    }
    if (!Xm_IsFinite(res)) {
        return XM_NUMERIC;   // 残差溢出 / NaN（03 篇 §5）
    }
    *out = res;
    return XM_OK;
}

} // namespace

XmStatus XmSparse_SolverCapability(XmSparseSolverQuery* q)
{
    if (q == nullptr) {
        return XM_BAD_PARAM;
    }
    // 本层**不把任何求解器编进默认目标**（00 篇 §1.3）⇒ 恒为"后端缺失"。
    // 失败不写出参（22 篇 §3.1）⇒ q 保持调用方原值。
    return XM_UNSUPPORTED;
}

XmStatus XmSparse_Solve(const XmSparseSolverVtable* vt, const XmSparseProblem* p,
                         const XmSparseSolverOpts* o, double* x, XmSparseSolveReport* r)
{
    if ((vt == nullptr) || (p == nullptr) || (o == nullptr) || (x == nullptr) || (r == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (r->err == nullptr) {
        return XM_BAD_PARAM;   // 误差界出参必须提供（03 篇 §3.3）
    }
    if (p->structSize != sizeof(XmSparseProblem)) {
        return XM_BAD_PARAM;
    }
    if (o->structSize != sizeof(XmSparseSolverOpts)) {
        return XM_BAD_PARAM;
    }
    if (r->structSize != sizeof(XmSparseSolveReport)) {
        return XM_BAD_PARAM;
    }
    // 保留字段必须为 0（22 篇 §2.1）。读点放在**顶层**（不进分支体）⇒ 门禁
    // G9 的死选项判据能直接看到"该字段被读过"，不落进"只在备用分支读到"的告警。
    const uint8_t* reservedBytes = o->reserved;
    for (int64_t i = 0; i < 8; ++i) {
        if (reservedBytes[i] != 0) {
            return XM_BAD_PARAM;
        }
    }
    const uint8_t* problemReserved = p->reserved;
    for (int64_t i = 0; i < 7; ++i) {
        if (problemReserved[i] != 0) {
            return XM_BAD_PARAM;
        }
    }
    if (vt->structSize != sizeof(XmSparseSolverVtable)) {
        return XM_BAD_PARAM;
    }
    if ((vt->query == nullptr) || (vt->solve == nullptr)) {
        return XM_NOT_IMPLEMENTED;   // 本层不含求解器（绝不返回伪成功）
    }
    if ((p->matrix == nullptr) || (p->rhs == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateMatrix(p->matrix);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    if (p->matrix->rows != p->matrix->cols) {
        return XM_BAD_PARAM;   // 求解问题要求方阵
    }
    if (p->matrix->values == nullptr) {
        return XM_BAD_PARAM;   // 仅结构矩阵没有可算的残差
    }

    // 选项的读取（消费 opts：填充上限与容差都要真正参与本次求解）
    const int64_t fillLimit = o->fillLimit;
    const double  tolerance = o->tolerance;

    // ── 两段式第一段：查询能力 ────────────────────────────────────────────
    XmSparseSolverQuery q = {};
    q.structSize = sizeof(XmSparseSolverQuery);
    const XmStatus qst = vt->query(p, &q);
    if (!XM_SUCCEEDED(qst)) {
        return qst;
    }
    if (q.supported == 0) {
        return XM_UNSUPPORTED;   // 两段式一致：query 说不支持 ⇒ solve 也不支持
    }

    // ── 两段式第二段：求解（报告由后端写，本层失败时不写）─────────────────
    const XmStatus sst = vt->solve(p, o, x, r);
    if (!XM_SUCCEEDED(sst)) {
        return sst;   // 后端直接失败 ⇒ 本层不写 x 与 r
    }
    switch (r->status) {
    case XM_SOLVE_OK:
        break;
    case XM_SOLVE_SINGULAR:
        return XM_SPARSE_SINGULAR;
    case XM_SOLVE_FILL_LIMIT:
        return XM_SPARSE_FILL_LIMIT;
    case XM_SOLVE_NOT_CONVERGED:
        return XM_SPARSE_NOT_CONVERGED;
    default:
        return XM_UNSUPPORTED;   // 未知语义：不得当作成功
    }

    // ── 成功：独立重算残差并统一诊断口径 ──────────────────────────────────
    double residual = 0.0;
    const XmStatus rst = ComputeResidual(*p->matrix, x, p->rhs, &residual);
    if (!XM_SUCCEEDED(rst)) {
        return rst;
    }
    r->residualNorm = residual;   // 覆写后端自报值（08 篇 §4.7）
    r->fillLimit    = fillLimit;
    r->tolerance    = tolerance;
    // 误差界口径：**未知**（+Inf）—— 稀疏直接法给不出可计算上界（条件数只有
    // 估计）⇒ 不把不可验证的界当作已验证的界（03 篇 §3.1）；该口径的最终裁定
    // 见 08 篇 §6.1 第 3 条（待澄清项）。
    r->err->abs = std::numeric_limits<double>::infinity();
    r->err->rel = std::numeric_limits<double>::infinity();
    r->cert     = XM_CERT_UNVERIFIED;
    return XM_OK;
}
