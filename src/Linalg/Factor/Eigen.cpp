/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Eigen.cpp
 *  模块:   linalg（L3 稠密线性代数） / eigen（特征值）
 *  职责:   实对称矩阵特征值分解（Householder 三对角化 + 隐式移位 QL 迭代）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 实对称路径已落地，非对称路径仍诚实地留桩**：07 篇 §4.5 规定第一版只
 *      实现实对称路径 ⇒ 本文件实现 `XmLinalg_SymEigen`；而 `XmLinalg_NonsymEigen`
 *      仍恒返回 `XM_NOT_IMPLEMENTED` —— **不得**用实对称路径冒充非对称路径
 *      （复特征值需要复数值的布局变更，属下一波裁决；07 篇 §6 验收锚点 23）。
 *
 *      **R2 特征向量的符号约定是位级可复现的前提**：特征向量的符号在数学上不确定
 *      （± 等价）⇒ 每个特征向量按「首个达到最大绝对值的分量非负」归一
 *      （07 篇 §4.4）⇒ 同一输入两次调用逐位相同（03 篇 §6）。
 *
 *      **R3 误差界取后向稳定性界**：Householder 三对角化与隐式移位 QL 迭代均为
 *      后向稳定算法（特征值扰动 ≤ ‖E‖₂）；实对称矩阵是正规矩阵 ⇒ Weyl 不等式给出
 *      「前向误差 = 后向误差」，**无需条件数因子**；又 ‖E‖₂ ≲ c·n·eps·‖A‖₂
 *      ⇒ 误差上界取 `c·n·eps·‖A‖₂`，c = 32（保守整数，公共头注释给出出处）。
 *
 *      **R4 未收敛 ⇒ XM_CONVERGENCE 且不写出参**（D-71 裁定，订正 D-66 第 ⑤ 条）：
 *      QL 迭代预算耗尽时，块尚未分开 ⇒ `e[i] ≠ 0` ⇒ 三对角阵的对角元 `d[i]` **不是**
 *      特征值（只有 `e` 全为 0 时 `d` 才是谱）⇒ 那组 `d` 是**未完成的中间量**，
 *      不是"近似特征值" ⇒ 按 03 篇 §5.1.1 必须返回 `XM_CONVERGENCE`（迭代未收敛 /
 *      超限中止）且**一个字段都不写**；**不可**写成 `XM_OK` + `XM_CERT_INCONCLUSIVE`
 *      （后者语义是"调用成功、结果有效、只是判定不充分"，03 篇 §4.2）。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/eigen、linalg/internal/XmI_Linalg.h
 *  导出:   XmLinalg_EigenQuery、XmLinalg_SymEigen、XmLinalg_NonsymEigen；
 *          层内私有：xm::linalg::SymEigenImpl（迭代预算可注入，白盒测试用）
 *  不变量: T = qᵀ·A·q（T 三对角）；q 的列 2-范数为 1 且两两正交；特征值升序；
 *          每个特征向量的首个最大绝对值分量非负；失败路径不写出参；
 *          QL 未完全收敛 ⇒ 返回 XM_CONVERGENCE 且不写出参
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev4  D-71 裁定落地：QL 迭代未完全收敛 ⇒ 返回 XM_CONVERGENCE
 *                      且不写出参（原为 XM_OK + XM_CERT_INCONCLUSIVE + err.abs=+inf）；
 *                      迭代预算改为层内私有形参（公共入口用层内默认预算），
 *                      公共面零变化（ABI 零漂移）
 *      2026-10-23  rev3  实对称路径落地（Householder 三对角化 + 隐式移位 QL 迭代）；
 *                      非对称路径仍诚实地留桩
 *      2026-10-21  rev2  三条入口去掉未被消费的配置指针形参
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Eigen.h"

#include "../Internal/XmI_Linalg.h"

#include <cmath>

namespace {

using xm::linalg::IsZero;
using xm::linalg::Workspace;

/// 误差界的保守常数 c：err.abs = c·n·eps·‖A‖₂（见文件头 R3 与公共头注释）
const double kEigenBoundC = 32.0;

/// 分裂判据：|e[i]| ≤ tol·(|d[i]| + |d[i+1]|) ⇒ 该耦合可忽略（块在此处分开）
/// @note tol = 4·eps：取 eps 的 4 倍以吸收 QL 迭代末期 e 的舍入噪声；
///       过紧会不收敛，过松会把未收敛的耦合当成零。
const double kEigenSplitTol = 4.0 * XM_REAL_EPSILON;

/// 每个特征值的 QL 步数上限（超出 ⇒ 判未完全收敛）
/// @note **层内私有默认预算**：预算不进公共面（D-71）⇒ 白盒测试经层内私有入口
///       `xm::linalg::SymEigenImpl` 注入更小的预算以确定性触发未收敛路径。
const int64_t kEigenMaxStepsPerValue = 60;

/// 对称性校验容差：|A_ij − A_ji| ≤ 100·eps·max|A_ij|
/// @note 容差来源与 Cholesky 路径同口径（07 篇 §5 要求对称性容差显式给出）：
///       Cholesky 后向稳定界 γ_n 的保守取用，n 的上界取 100。
const double kEigenSymTolFactor = 100.0;

/// 缩放求 2-范数：‖x‖₂ = scale·√(Σ(x_i/scale)²)
/// @param[in] x      首元素地址
/// @param[in] count  元素个数
/// @param[in] stride 相邻元素的间隔（元素个数；1 = 连续）
/// @note **为什么要缩放**（03 篇 §5.1 的「可缩放则缩放」裁定）：直接累加 x_i² 在
///       |x_i| ≳ 1e154 时会溢出成 Inf ⇒ 良态矩阵被误判成「数值失效」。
/// @note 归约顺序固定为下标递增（03 篇 §6.2）⇒ 位级可复现。
double ScaledNorm2(const double* x, int64_t count, int64_t stride)
{
    double scale = 0.0;
    for (int64_t i = 0; i < count; ++i) {
        const double v = std::fabs(x[i * stride]);
        if (v > scale) {
            scale = v;
        }
    }
    if (IsZero(scale)) {
        return 0.0;
    }
    double sum = 0.0;
    for (int64_t i = 0; i < count; ++i) {
        const double t = x[i * stride] / scale;
        sum += t * t;
    }
    return scale * std::sqrt(sum);
}

/// 缩放求 √(a² + b²)（口径同 ScaledNorm2：避免 a²+b² 中间量溢出）
double ScaledHypot(double a, double b)
{
    const double aa = std::fabs(a);
    const double ab = std::fabs(b);
    const double scale = (aa > ab) ? aa : ab;
    if (IsZero(scale)) {
        return 0.0;
    }
    const double ta = a / scale;
    const double tb = b / scale;
    return scale * std::sqrt((ta * ta) + (tb * tb));
}

/// Householder 三对角化：mat（n×n 行主序工作副本）→ 三对角 T；q 累积正交阵
/// @param[in,out] mat 工作副本（就地三对角化）
/// @param[out]    q   正交阵（n×n 行主序）；完成后满足 T = qᵀ·A·q
/// @param[out]    d   T 的对角元（长度 n）
/// @param[out]    e   T 的次对角元（长度 n−1；e[i] 耦合下标 i 与 i+1）
/// @param[out]    v   Householder 向量工作区（长度 n）
/// @param[out]    w   Householder 工作区（长度 n）
/// @note **归约顺序固定**（全部按下标递增串行累加，03 篇 §6.2）⇒ 位级可复现。
/// @note 反射向量取 `v = x − β·e₁`（β = −sign(x₀)·‖x‖₂）后归一化 ⇒ H = I − 2vvᵀ；
///       ‖v‖ = ‖x‖·√(2(1+|x₀|/‖x‖)) ≥ √2·‖x‖ ⇒ **无相消**，H 是良态的正交阵。
void Tridiagonalize(double* mat, double* q, int64_t n, double* d, double* e, double* v, double* w)
{
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            q[(i * n) + j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int64_t k = 0; k + 2 < n; ++k) {
        const int64_t m = n - k - 1;
        const double normCol = ScaledNorm2(&mat[((k + 1) * n) + k], m, n);
        if (IsZero(normCol)) {
            continue; /* 该列下方已是零 ⇒ 无需反射 */
        }
        const double alpha = mat[((k + 1) * n) + k];
        /* 稳定符号约定：β = −sign(α)·‖x‖₂（α >= 0 取负号）⇒ α 与 β 异号，无相消 */
        const double beta = (alpha >= 0.0) ? -normCol : normCol;
        for (int64_t i = 0; i < m; ++i) {
            const double xi = mat[((k + 1 + i) * n) + k];
            v[i] = (i == 0) ? (xi - beta) : xi;
        }
        const double vnorm = ScaledNorm2(v, m, 1);
        if (IsZero(vnorm)) {
            continue;
        }
        for (int64_t i = 0; i < m; ++i) {
            v[i] /= vnorm;
        }
        /* 左乘 H：mat[k+1..n−1, :] := H·mat[k+1..n−1, :] */
        for (int64_t j = 0; j < n; ++j) {
            double s = 0.0;
            for (int64_t i = 0; i < m; ++i) {
                s += v[i] * mat[((k + 1 + i) * n) + j];
            }
            w[j] = s;
        }
        for (int64_t i = 0; i < m; ++i) {
            const double vi = v[i];
            for (int64_t j = 0; j < n; ++j) {
                mat[((k + 1 + i) * n) + j] -= 2.0 * vi * w[j];
            }
        }
        /* 右乘 H：mat[:, k+1..n−1] := mat[:, k+1..n−1]·H */
        for (int64_t i = 0; i < n; ++i) {
            double s = 0.0;
            for (int64_t j = 0; j < m; ++j) {
                s += mat[(i * n) + (k + 1 + j)] * v[j];
            }
            for (int64_t j = 0; j < m; ++j) {
                mat[(i * n) + (k + 1 + j)] -= 2.0 * s * v[j];
            }
        }
        /* q := q·H（累积正交阵：最终 T = qᵀ·A·q） */
        for (int64_t i = 0; i < n; ++i) {
            double s = 0.0;
            for (int64_t j = 0; j < m; ++j) {
                s += q[(i * n) + (k + 1 + j)] * v[j];
            }
            for (int64_t j = 0; j < m; ++j) {
                q[(i * n) + (k + 1 + j)] -= 2.0 * s * v[j];
            }
        }
        /* 次对角线写成精确值：反射后的该元素理论值就是 β，写精确值可少带一份舍入 */
        mat[((k + 1) * n) + k] = beta;
        mat[(k * n) + (k + 1)] = beta;
        for (int64_t i = k + 2; i < n; ++i) {
            mat[(i * n) + k] = 0.0;
            mat[(k * n) + i] = 0.0;
        }
    }
    for (int64_t i = 0; i < n; ++i) {
        d[i] = mat[(i * n) + i];
    }
    for (int64_t i = 0; i + 1 < n; ++i) {
        e[i] = mat[((i + 1) * n) + i];
    }
    e[n - 1] = 0.0; /* 末位占位：保持 e 的长度与 d 一致，便于有限性检查 */
}

/// 隐式移位 QL 迭代（对称三对角）：d/e 就地更新，q 累积特征向量
/// @param[in,out] d 三对角对角元（长度 n）
/// @param[in,out] e 三对角次对角元（长度 n；e[i] 耦合下标 i 与 i+1）
/// @param[in,out] q 正交阵（n×n 行主序，列 = 特征向量）
/// @param[in] maxStepsPerValue 每个特征值的 QL 步数上限（< 0 视作 0）
/// @return true = 全部特征值已收敛（块已分开）；false = 未完全收敛
/// @note **追赶 bulge 的机制**：QL 步在活动块 [l, m] 上从下往上追：先在 (m−1, m)
///       上作一次移位旋转，它在 (m, m−2) 处留下一个 bulge；随后每次旋转都把 bulge
///       向上赶一格，直到 (l+2, l) 处被消掉 ⇒ 结果仍是三对角。
/// @note **移位取 Wilkinson 型**：活动块首 2×2 块离 d[l] 最近的特征值
///       （QL 视角下的 Wilkinson 移位；07 篇 §4.5 的「隐式移位 QL 迭代」）。
/// @note **预算耗尽 ⇒ 返回 false**（不是"收敛"）：块未分开时 e[i] ≠ 0，三对角矩阵的
///       对角元 d[i] **不是**特征值（只有 e 全为 0 时 d 才是谱）⇒ 该组 d 是**未完成的
///       中间量**，按 03 篇 §5.1.1 不得当作近似结果交出。
bool QlIterate(double* d, double* e, double* q, int64_t n, int64_t maxStepsPerValue)
{
    int64_t l = 0;
    int64_t steps = 0;
    int64_t stepsAtDeflate = 0;
    while (l < n) {
        /* 找分裂点：块 [l, m] 与 [m+1, n−1] 由 e[m] 隔开（e[m] 可忽略） */
        int64_t m = n - 1;
        for (int64_t i = l; i + 1 < n; ++i) {
            const double dd = std::fabs(d[i]) + std::fabs(d[i + 1]);
            if (std::fabs(e[i]) <= kEigenSplitTol * dd) {
                m = i;
                break;
            }
        }
        if (m == l) {
            ++l;          /* d[l] 已孤立 ⇒ 该特征值收敛 */
            stepsAtDeflate = steps;
            continue;
        }
        if ((steps - stepsAtDeflate) >= maxStepsPerValue) {
            return false; /* 迭代预算耗尽 ⇒ 判未完全收敛（绝不当作已收敛） */
        }
        ++steps;
        /* Wilkinson 型移位：活动块首 2×2 块离 d[l] 最近的特征值 */
        const double delta = 0.5 * (d[l + 1] - d[l]);
        const double rad = ScaledHypot(delta, e[l]);
        const double sgn = (delta >= 0.0) ? 1.0 : -1.0;
        const double mu = d[l] + delta - (sgn * rad);
        /* 首个旋转（作用于 (m−1, m)）：由移位量决定 */
        const double x = d[m] - mu;
        const double y = e[m - 1];
        double r = ScaledHypot(x, y);
        if (!(r > 0.0)) {
            return false; /* 退化：无法构造首个旋转 ⇒ 判未完全收敛 */
        }
        double c = x / r;
        double s = y / r;
        double bulge = 0.0;
        for (int64_t j = m - 1; j >= l; --j) {
            if (j != m - 1) {
                /* 后续旋转：由当前 bulge 与相邻耦合定出（消去 bulge 的条件） */
                const double gg = e[j + 1];
                const double bb = bulge;
                r = ScaledHypot(gg, bb);
                if (!(r > 0.0)) {
                    break; /* 耦合与 bulge 同时为零 ⇒ 此处已分开，无需再追 */
                }
                c = gg / r;
                s = bb / r;
            }
            /* 就地施加 2×2 相似变换（对称块的三条更新式；顺序固定 ⇒ 可复现） */
            const double dj = d[j];
            const double dj1 = d[j + 1];
            const double fj = e[j];
            d[j] = ((c * c) * dj) - ((2.0 * c * s) * fj) + ((s * s) * dj1);
            d[j + 1] = ((s * s) * dj) + ((2.0 * c * s) * fj) + ((c * c) * dj1);
            e[j] = (c * s * (dj - dj1)) + (((c * c) - (s * s)) * fj);
            if (j + 1 <= m - 1) {
                e[j + 1] = (s * bulge) + (c * e[j + 1]);
            }
            if (j - 1 >= l) {
                const double bOld = e[j - 1];
                e[j - 1] = c * bOld;
                bulge = s * bOld;
            } else {
                bulge = 0.0;
            }
            /* 特征向量累积：q := q·G（第 j 列与第 j+1 列混成） */
            for (int64_t i = 0; i < n; ++i) {
                const double qj = q[(i * n) + j];
                const double qj1 = q[(i * n) + (j + 1)];
                q[(i * n) + j] = (c * qj) - (s * qj1);
                q[(i * n) + (j + 1)] = (s * qj) + (c * qj1);
            }
        }
    }
    return true;
}

/// 特征值升序排序（同步置换 q 的列 ⇒ 列与特征值的对应关系保持不变）
void SortAscending(double* d, double* q, int64_t n)
{
    for (int64_t i = 0; i + 1 < n; ++i) {
        int64_t best = i;
        for (int64_t j = i + 1; j < n; ++j) {
            if (d[j] < d[best]) {
                best = j;
            }
        }
        if (best == i) {
            continue;
        }
        const double td = d[i];
        d[i] = d[best];
        d[best] = td;
        for (int64_t r = 0; r < n; ++r) {
            const double tq = q[(r * n) + i];
            q[(r * n) + i] = q[(r * n) + best];
            q[(r * n) + best] = tq;
        }
    }
}

/// 特征向量 2-范数归一 + 符号约定（首个达到最大绝对值的分量非负，07 篇 §4.4）
void NormalizeAndFixSign(double* q, int64_t n)
{
    for (int64_t j = 0; j < n; ++j) {
        const double nrm = ScaledNorm2(&q[j], n, n);
        if (nrm > 0.0) {
            for (int64_t i = 0; i < n; ++i) {
                q[(i * n) + j] /= nrm;
            }
        }
        int64_t best = 0;
        double bestAbs = -1.0;
        for (int64_t i = 0; i < n; ++i) {
            const double a = std::fabs(q[(i * n) + j]);
            if (a > bestAbs) {
                bestAbs = a;
                best = i;
            }
        }
        if (q[(best * n) + j] < 0.0) {
            for (int64_t i = 0; i < n; ++i) {
                q[(i * n) + j] = -q[(i * n) + j];
            }
        }
    }
}

} /* namespace */

XmStatus XmLinalg_EigenQuery(const XmMatrixView* a, XmLinalgQuery* q)
{
    if (q == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = xm::linalg::PrecheckSquare(a, nullptr, XM_LINALG_MAX_DIM_F64);
    if (st != XM_OK) {
        return st;
    }
    const int64_t n = a->rows;
    XmLinalg_QueryInit(q);
    /* 工作区：工作副本（n×n）+ 正交阵（n×n）+ 三对角对角元（n）+ 次对角元（n）
     *       + Householder 向量（n）+ Householder 工作（n） */
    q->workspaceWords = (2 * n * n) + (4 * n);
    q->factorRows = n;
    q->factorCols = n;   /* 特征向量矩阵：n 列，第 j 列 = 第 j 个特征向量 */
    q->permLength = 0;
    q->secondRows = 0;
    q->secondCols = 0;
    q->scalarCount = n;  /* 特征值个数 */
    return XM_OK;
}

namespace xm {
namespace linalg {

XmStatus SymEigenImpl(const XmMatrixView* a, void* work, XmLinalgEigenResult* result,
                       int64_t maxStepsPerValue)
{
    if (result == nullptr) {
        return XM_BAD_PARAM;
    }
    if (maxStepsPerValue < 0) {
        maxStepsPerValue = 0; /* 负预算视作 0 ⇒ 必然触发未收敛路径 */
    }
    const XmStatus pre = xm::linalg::PrecheckSquare(a, nullptr, XM_LINALG_MAX_DIM_F64);
    if (pre != XM_OK) {
        return pre;
    }
    const int64_t n = a->rows;
    if ((result->vectors.data == nullptr) || (result->values == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (xm::linalg::ViewsOverlap(a, &result->vectors)) {
        /* 输入输出别名：结果未定义 ⇒ 拒绝（07 篇 §2.1 的别名规则） */
        return XM_BAD_PARAM;
    }
    if ((result->vectors.rows < n) || (result->vectors.cols < n)) {
        result->vectors.rows = n; /* XM_OVERFLOW 写需求数（22 篇 §3.1） */
        result->vectors.cols = n;
        return XM_OVERFLOW;
    }

    Workspace ws;
    const XmStatus wsSt = ws.Init(work, (2 * n * n) + (4 * n));
    if (wsSt != XM_OK) {
        return wsSt;
    }
    double* mat = ws.Alloc(n * n);
    double* q = ws.Alloc(n * n);
    double* d = ws.Alloc(n);
    double* e = ws.Alloc(n);
    double* v = ws.Alloc(n);
    double* w = ws.Alloc(n);
    if ((mat == nullptr) || (q == nullptr) || (d == nullptr) || (e == nullptr) || (v == nullptr) ||
        (w == nullptr)) {
        return XM_OOM;
    }

    /* 工作副本：按行优先、列序递增的固定顺序拷贝（03 篇 §6.2 的归约顺序纪律） */
    xm::linalg::Dense src;
    src.data = mat;
    src.rows = n;
    src.cols = n;
    const XmStatus cp = xm::linalg::CopyViewToDense(a, src);
    if (cp != XM_OK) {
        return cp;
    }

    /* 对称性校验：超差即「不在定义域内」（07 篇 §5）⇒ XM_DOMAIN */
    double maxAbs = 0.0;
    double maxDiff = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            const double av = std::fabs(mat[(i * n) + j]);
            if (av > maxAbs) {
                maxAbs = av;
            }
        }
    }
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = i + 1; j < n; ++j) {
            const double df = mat[(i * n) + j] - mat[(j * n) + i];
            const double ad = (df < 0.0) ? -df : df;
            if (ad > maxDiff) {
                maxDiff = ad;
            }
        }
    }
    if (maxDiff > (kEigenSymTolFactor * XM_REAL_EPSILON * maxAbs)) {
        return XM_DOMAIN; /* 非对称：不是「参数错」，是「不在定义域内」 */
    }

    Tridiagonalize(mat, q, n, d, e, v, w);
    const bool converged = QlIterate(d, e, q, n, maxStepsPerValue);
    if (!xm::linalg::AllFinite(d, n) || !xm::linalg::AllFinite(e, n) ||
        !xm::linalg::AllFinite(q, n * n)) {
        /* 运算中产生 NaN / ±Inf ⇒ 数值失效（03 篇 §5.1） */
        return XM_NUMERIC;
    }
    if (!converged) {
        /* 未完全收敛 ⇒ **在写出任何字段之前**返回（D-71 裁定；03 篇 §5.1.1）：
         * 块未分开时 e[i] ≠ 0 ⇒ 三对角阵的对角元 d[i] **不是**特征值（只有 e 全为 0
         * 时 d 才是谱）⇒ 这组 d 是未完成的中间量，不是"近似特征值" ⇒ 必须走
         * XM_CONVERGENCE（迭代未收敛 / 超限中止），**不交出任何结果**。
         * ⚠ 绝不可写成 XM_OK + XM_CERT_INCONCLUSIVE：后者语义是"调用成功、结果有效、
         *   只是判定不充分"，与"迭代没收敛 ⇒ 结果不可信"不同类（03 篇 §4.2）。 */
        return XM_CONVERGENCE;
    }
    SortAscending(d, q, n);
    NormalizeAndFixSign(q, n);

    /* 误差上界：c·n·eps·‖A‖₂；实对称矩阵的谱半径恰为 2-范数 ⇒ ‖A‖₂ = max|λ| */
    double scale = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        const double av = std::fabs(d[i]);
        if (av > scale) {
            scale = av;
        }
    }
    const double bound = kEigenBoundC * static_cast<double>(n) * XM_REAL_EPSILON * scale;

    /* ── 提交（全部结果就绪后一次性写入，07 篇 §5 的事务性） ── */
    for (int64_t j = 0; j < n; ++j) {
        result->values[j] = d[j];
    }
    result->valueCount = n;
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            result->vectors.data[(i * result->vectors.rowStride) + (j * result->vectors.colStride)] =
                q[(i * n) + j];
        }
    }
    result->err.abs = bound;
    result->err.rel = 0.0; /* 只承诺绝对上界：相对界需按 |λ| 逐点给，此处不作承诺 */
    result->cert = XM_CERT_BOUNDED;
    return XM_OK;
}

} /* namespace linalg */
} /* namespace xm */

XmStatus XmLinalg_SymEigen(const XmMatrixView* a, void* work, XmLinalgEigenResult* result)
{
    /* 公共入口 = 层内私有实现 + 层内默认迭代预算（预算不进公共面，D-71） */
    return xm::linalg::SymEigenImpl(a, work, result, kEigenMaxStepsPerValue);
}

XmStatus XmLinalg_NonsymEigen(const XmMatrixView* a, void* work, XmLinalgEigenResult* result)
{
    (void)a;
    (void)work;
    (void)result;
    /* 非对称 / 复特征值路径：在范围内（20 篇 §2.5）但本版不实现 ⇒ 恒返回
     * XM_NOT_IMPLEMENTED 且**不写出参**；**不得**用实对称路径冒充（07 篇 §4.5、
     * §6 验收锚点 23）。 */
    return XM_NOT_IMPLEMENTED;
}
