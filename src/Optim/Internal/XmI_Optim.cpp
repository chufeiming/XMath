/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Optim.cpp
 *  模块:   optim（L5 优化） / internal（层内共享基元实现）
 *  职责:   有限性判定、无穷范数、稀疏矩阵读取、复步长与中心差分梯度
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 复步长必须保留虚部的符号与量级**：复步长的全部优势来自"虚部不做相消"
 *      （09 篇 §4.2）⇒ 虚部注入后**不得**做任何绝对值 / 取整操作，求值回调拿到的是
 *      原样的 `(xr, xi)`。
 *
 *      **R2 中心差分只用于"探测不可解析"**：它自身的截断误差 O(h²) 与舍入误差
 *      O(eps/h) 都比复步长大一个量级 ⇒ 它**不是**梯度来源，只用来与复步长对照，
 *      发现"复步长与实步长不一致"（`abs` / `max` / `min` / 比较 / 分支）时**显式
 *      拒绝**而不是给出错误导数。它的舍入噪声 ≈ eps·|f|/h **与梯度大小无关** ⇒
 *      调用方在比对时必须带上这条**噪声地板**，否则在驻点（梯度 ≈ 0）处，纯噪声会被
 *      误判成"目标函数不可解析"。
 *
 *      **R3 稀疏矩阵只消费 L4 已有的存储**：本层不实现新格式，也不缓存矩阵 ⇒
 *      CSC 的行取值是 O(nnz) 扫描（已知局限，如实登记）。
 *
 *      **R4 复步长 / 中心差分的两个探测向量取自 Arena**：两者的长度都等于问题维数
 *      n（调用方给定，**无固定上界** ⇒ 不能靠"限死维度"让分配失败不可达）⇒ 只能走
 *      28 篇 D-45 ③：经 Core 的分配原语取内存、显式判失败、返回 `XM_OOM`。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/precision、core/status、sparse/formats、optim/internal
 *  导出:   xm::optim 命名空间下的层内共享助手（非公共面）
 *  不变量: ① 复步长的虚部步长恒为 kComplexStepH；② 稀疏矩阵行取值只累加到 out 的
 *          前 n 个元素；③ 分配失败恒返回 XM_OOM（绝不终止进程），且不写 g
 *  线程:   immutable（纯函数；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev2  复步长 / 中心差分的探测缓冲改走 Core 的作用域 Arena
 *                        （分配失败 ⇒ XM_OOM，绝不终止进程）
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第一批 —— 层内共享基元实现）
 *============================================================================*/
#include "Optim/Internal/XmI_Optim.h"

#include <cmath>

namespace xm {
namespace optim {

bool AllFinite(const double* v, int64_t n)
{
    for (int64_t i = 0; i < n; ++i) {
        if (!Xm_IsFinite(v[i])) {
            return false;
        }
    }
    return true;
}

double InfNorm(const double* v, int64_t n)
{
    double m = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        const double a = std::fabs(v[i]);
        if (a > m) {
            m = a;
        }
    }
    return m;
}

namespace {

/// 取索引数组的第 i 个元素（I32 / I64 两种宽度）
int64_t IndexAt(const XmIndexArray& arr, int64_t i)
{
    if (arr.data == nullptr) {
        return 0;
    }
    if (arr.indexType == XM_INDEX_I32) {
        return static_cast<int64_t>(static_cast<const int32_t*>(arr.data)[i]);
    }
    return static_cast<const int64_t*>(arr.data)[i];
}

} /* namespace */

bool SparseRow(const XmSparseMatrix* a, int64_t row, double* out, int64_t n)
{
    if ((a == nullptr) || (a->values == nullptr) || (out == nullptr)) {
        return false;
    }
    if ((row < 0) || (row >= a->rows)) {
        return false;
    }
    if (a->kind == XM_SPARSE_CSR) {
        const int64_t begin = IndexAt(a->rowPtr, row);
        const int64_t end = IndexAt(a->rowPtr, row + 1);
        for (int64_t k = begin; k < end; ++k) {
            const int64_t col = IndexAt(a->colIdx, k);
            if ((col >= 0) && (col < n)) {
                out[col] += a->values[k];
            }
        }
        return true;
    }
    if (a->kind == XM_SPARSE_CSC) {
        /* CSC 的行取值必须扫全列（O(nnz)）：本层不为此另建转置索引（已知局限） */
        const int64_t ncols = a->cols;
        for (int64_t col = 0; col < ncols; ++col) {
            const int64_t begin = IndexAt(a->rowPtr, col);
            const int64_t end = IndexAt(a->rowPtr, col + 1);
            for (int64_t k = begin; k < end; ++k) {
                if (IndexAt(a->colIdx, k) == row) {
                    out[col] += a->values[k];
                }
            }
        }
        return true;
    }
    return false;
}

bool SparseMatVec(const XmSparseMatrix* a, const double* x, double* c, int64_t m, int64_t n)
{
    if ((a == nullptr) || (a->values == nullptr) || (x == nullptr) || (c == nullptr)) {
        return false;
    }
    for (int64_t i = 0; i < m; ++i) {
        c[i] = 0.0;
    }
    if (a->kind == XM_SPARSE_CSR) {
        for (int64_t row = 0; row < m; ++row) {
            const int64_t begin = IndexAt(a->rowPtr, row);
            const int64_t end = IndexAt(a->rowPtr, row + 1);
            double acc = 0.0;
            for (int64_t k = begin; k < end; ++k) {
                const int64_t col = IndexAt(a->colIdx, k);
                if ((col >= 0) && (col < n)) {
                    acc += a->values[k] * x[col];
                }
            }
            c[row] = acc;
        }
        return true;
    }
    if (a->kind == XM_SPARSE_CSC) {
        for (int64_t col = 0; col < n; ++col) {
            const double xv = x[col];
            if (xv == 0.0) {
                continue;
            }
            const int64_t begin = IndexAt(a->rowPtr, col);
            const int64_t end = IndexAt(a->rowPtr, col + 1);
            for (int64_t k = begin; k < end; ++k) {
                const int64_t row = IndexAt(a->colIdx, k);
                if ((row >= 0) && (row < m)) {
                    c[row] += a->values[k] * xv;
                }
            }
        }
        return true;
    }
    return false;
}

XmStatus ComplexStepGradient(const XmOptimObjective* obj, const double* x, int64_t n, double* g,
                              int64_t* evals)
{
    if ((obj == nullptr) || (obj->evaluateC == nullptr) || (x == nullptr) || (g == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 探测缓冲取自 Arena：分配失败 ⇒ XM_OOM（**不写 g**，22 篇 §3.1） */
    TempArena arena;
    double* xr = nullptr;
    double* xi = nullptr;
    XmStatus st = arena.AllocDoubles(n, &xr);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = arena.AllocDoubles(n, &xi);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t i = 0; i < n; ++i) {
        xr[static_cast<size_t>(i)] = x[i];
    }
    for (int64_t j = 0; j < n; ++j) {
        /* 虚部只注入第 j 个分量，其余保持 0（复步长的标准做法） */
        for (int64_t i = 0; i < n; ++i) {
            xi[static_cast<size_t>(i)] = 0.0;
        }
        xi[static_cast<size_t>(j)] = kComplexStepH;
        double fr = 0.0;
        double fi = 0.0;
        st = obj->evaluateC(xr, xi, n, &fr, &fi, obj->userData);
        if (st != XM_OK) {
            return st;
        }
        if (evals != nullptr) {
            ++(*evals);
        }
        g[j] = fi / kComplexStepH;
    }
    return XM_OK;
}

XmStatus CentralDiffGradient(const XmOptimObjective* obj, const double* x, int64_t n, double* g,
                              int64_t* evals, double* valueScale)
{
    if ((obj == nullptr) || (obj->evaluate == nullptr) || (x == nullptr) || (g == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 探测缓冲取自 Arena：分配失败 ⇒ XM_OOM（**不写 g**，22 篇 §3.1） */
    TempArena arena;
    double* xp = nullptr;
    double* xm = nullptr;
    XmStatus st = arena.AllocDoubles(n, &xp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = arena.AllocDoubles(n, &xm);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    double vscale = 0.0;
    for (int64_t j = 0; j < n; ++j) {
        for (int64_t i = 0; i < n; ++i) {
            xp[static_cast<size_t>(i)] = x[i];
            xm[static_cast<size_t>(i)] = x[i];
        }
        xp[static_cast<size_t>(j)] = x[j] + kCentralDiffH;
        xm[static_cast<size_t>(j)] = x[j] - kCentralDiffH;
        double fp = 0.0;
        double fm = 0.0;
        st = obj->evaluate(xp, n, &fp, obj->userData);
        if (st != XM_OK) {
            return st;
        }
        if (evals != nullptr) {
            ++(*evals);
        }
        st = obj->evaluate(xm, n, &fm, obj->userData);
        if (st != XM_OK) {
            return st;
        }
        if (evals != nullptr) {
            ++(*evals);
        }
        /* 探测点上的 |f| 量级：中心差分自身的舍入噪声 ≈ eps·|f|/h（与梯度大小无关）*/
        const double afp = std::fabs(fp);
        const double afm = std::fabs(fm);
        if (afp > vscale) {
            vscale = afp;
        }
        if (afm > vscale) {
            vscale = afm;
        }
        g[j] = (fp - fm) / (2.0 * kCentralDiffH);
    }
    if (valueScale != nullptr) {
        *valueScale = vscale;
    }
    return XM_OK;
}

XmStatus ConstraintValuesOf(const XmOptimProblem* p, const double* x, double* c, int64_t* evals)
{
    switch (p->constraintKind) {
    case XM_CONSTR_NONE:
    case XM_CONSTR_BOUNDS:
        return XM_OK;
    case XM_CONSTR_LINEAR:
        if (!SparseMatVec(p->A, x, c, p->m, p->n)) {
            /* 只支持 CSR / CSC 且必须有值（pattern-only 不参与数值计算） */
            return XM_UNSUPPORTED;
        }
        return XM_OK;
    case XM_CONSTR_GENERAL: {
        const XmStatus st = p->constraint.evaluate(x, p->n, c, p->constraint.userData);
        if (st != XM_OK) {
            return st;
        }
        if (evals != nullptr) {
            ++(*evals);
        }
        return XM_OK;
    }
    default:
        return XM_UNSUPPORTED;
    }
}

double ViolationOf(const XmOptimProblem* p, const double* x, const double* c)
{
    double v = 0.0;
    if (p->constraintKind == XM_CONSTR_BOUNDS) {
        /* 归一口径：边界约束的 c 就是 x 本身 */
        for (int64_t i = 0; i < p->n; ++i) {
            if (p->lb != nullptr) {
                const double d = p->lb[i] - x[i];
                if (d > v) {
                    v = d;
                }
            }
            if (p->ub != nullptr) {
                const double d = x[i] - p->ub[i];
                if (d > v) {
                    v = d;
                }
            }
        }
        return v;
    }
    if ((p->constraintKind != XM_CONSTR_LINEAR) && (p->constraintKind != XM_CONSTR_GENERAL)) {
        return 0.0;
    }
    for (int64_t k = 0; k < p->m; ++k) {
        const double ck = c[k];
        if (p->cl != nullptr) {
            const double d = p->cl[k] - ck;
            if (d > v) {
                v = d;
            }
        }
        if (p->cu != nullptr) {
            const double d = ck - p->cu[k];
            if (d > v) {
                v = d;
            }
        }
    }
    return v;
}

} /* namespace optim */
} /* namespace xm */
