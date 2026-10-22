/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ChebyshevInterp.cpp
 *  模块:   numeric（L6 数值方法） / interp（Chebyshev 谱逼近）
 *  职责:   Chebyshev 基下的最小二乘拟合（改进 Gram–Schmidt）与求值/求导
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 用最小二乘而非插值，避免「数据点个数 = 系数个数」的病态**：调用方
 *      给的是**任意节点上的数据**，若强行做插值（Vandermonde 求解），节点分布
 *      不均时条件数会急剧恶化。最小二乘拟合 + **改进 Gram–Schmidt 正交化**
 *      是这类问题的稳健做法：先把基正交化再回代 ⇒ 条件数只影响残差，不影响
 *      解的稳定性。
 *
 *      **R2 导数由逼近多项式解析求导**：与 PCHIP 的「构造出来的导数」不同，
 *      Chebyshev 的导数是**拟合多项式的精确导数**⇒ 对解析函数与原函数导数以
 *      谱精度一致（10 篇 §4.4 的导数一致性分级）。导数用系数映射实现
 *      （T_j' = j·U_{j−1}，U 在 Chebyshev 基下的显式展开）。
 *
 *      **R3 节点映射到 [−1,1] 后再做基函数**：Chebyshev 基的定义域是 [−1,1]，
 *      ⇒ 数据先线性映射到 [−1,1]、系数在该域上定义，求值时再映回（头部注释
 *      已说明映射关系）。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/interpolation、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::ChebyshevFit、xm::numeric::ChebyshevFitEval
 *  不变量: 拟合残差在正交化意义下最小；系数按 Chebyshev 基的升幂排列
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O602：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：拟合与求值入口加点数上界
 *                      判红（三块 O(n²) 工作区 ⇒ 分配量有可证上界 ⇒ 分配失败
 *                      被限制在**有界的小额申请**上，25 篇 §3）
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_NODES（唯一公共定义点 numeric/chebyshev）⇒ 只留
 *                      一份数字；并按裁定二订正「分配失败不可达」措辞（① **不承诺**
 *                      字面返回 XM_OOM）
 *============================================================================*/

#include "XMath/Numeric/Interpolation.h"


#include <cmath>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"

namespace xm {
namespace numeric {

bool ChebyshevFit(const double* x, const double* y, int64_t n, double* coef)
{
    if ((x == nullptr) || (y == nullptr) || (coef == nullptr) || (n < 2)) {
        return false;
    }
    /* D-45 ①「有界分配」：本函数有三块 **O(n²)** 的工作区（基矩阵 V、正交基 Q、
     * 上三角 R）⇒ n 越界在**分配之前**就被判红 ⇒ 分配量有可证上界 ⇒ 分配失败
     * 不可达（25 篇 §3：分配失败必须被处理，XM_OOM 是正常返回码）。 */
    if (n > XM_NUMERIC_MAX_NODES) {
        return false;
    }
    const double span = x[n - 1] - x[0];
    if (!(span > 0.0)) {
        return false;
    }
    const double x0 = x[0];
    const double invSpan = 2.0 / span;
    /* 映射到 [−1,1] 并构造基矩阵 V（行 = 基次数 j，列 = 数据点 k） */
    std::vector<double> t(static_cast<size_t>(n), 0.0);
    for (int64_t k = 0; k < n; ++k) {
        const double tk = (x[k] - x0) * invSpan - 1.0;
        if (!Xm_IsFinite(tk)) {
            return false;
        }
        t[static_cast<size_t>(k)] = tk;
    }
    std::vector<double> v(static_cast<size_t>(n * n), 0.0);
    std::vector<double> tj(static_cast<size_t>(n), 0.0);
    for (int64_t k = 0; k < n; ++k) {
        ChebyshevT(n - 1, t[static_cast<size_t>(k)], tj.data());
        for (int64_t j = 0; j < n; ++j) {
            v[static_cast<size_t>((j * n) + k)] = tj[static_cast<size_t>(j)];
        }
    }
    /* 改进 Gram–Schmidt：把基矩阵 A[k][j] = T_j(t_k) 的列正交化
     * （A 的第 j 列 = 第 j 个基函数在全部数据点的取值）。
     * ⚠ 正交基 q_j 与上三角 R **必须分两个数组存**：此前把 q_j 的分量写回
     * 同一个数组，覆盖了 R 的对角元（‖v_j‖）⇒ 消元因子的分母取错 ⇒ 拟合结果
     * 完全错误（2026-10-21 修）。 */
    std::vector<double> b(static_cast<size_t>(n), 0.0);
    std::vector<double> q(static_cast<size_t>(n * n), 0.0);  /* 正交基（行 = q_j） */
    std::vector<double> r(static_cast<size_t>(n * n), 0.0);  /* R：r[i][j] = 投影系数 */
    for (int64_t j = 0; j < n; ++j) {
        /* 列 j 的当前向量；正交化后归一化存入 q 的第 j 行 */
        std::vector<double> col(static_cast<size_t>(n), 0.0);
        for (int64_t k = 0; k < n; ++k) {
            col[static_cast<size_t>(k)] = v[static_cast<size_t>((j * n) + k)];
        }
        for (int64_t i = 0; i < j; ++i) {
            double dot = 0.0;
            for (int64_t k = 0; k < n; ++k) {
                dot += q[static_cast<size_t>((i * n) + k)] * col[static_cast<size_t>(k)];
            }
            if (r[static_cast<size_t>((i * n) + i)] == 0.0) {
                return false;  /* 基退化（节点重复或分布退化） */
            }
            /* q_i 是**单位**向量 ⇒ 投影系数就是内积本身（不能再除以范数，
             * 否则投影既不是 q_i 的正交投影、也不是 R 的元素 ⇒ 解错）。 */
            r[static_cast<size_t>((i * n) + j)] = dot;
            for (int64_t k = 0; k < n; ++k) {
                col[static_cast<size_t>(k)] -= dot * q[static_cast<size_t>((i * n) + k)];
            }
        }
        double norm = 0.0;
        for (int64_t k = 0; k < n; ++k) {
            norm += col[static_cast<size_t>(k)] * col[static_cast<size_t>(k)];
        }
        norm = std::sqrt(norm);
        if (!(norm > 0.0)) {
            return false;
        }
        r[static_cast<size_t>((j * n) + j)] = norm;
        double bj = 0.0;
        for (int64_t k = 0; k < n; ++k) {
            q[static_cast<size_t>((j * n) + k)] = col[static_cast<size_t>(k)] / norm;
            bj += q[static_cast<size_t>((j * n) + k)] * y[k];
        }
        /* b_j = (Qᵀy)_j：用**正交化后的** q_j 与**原始** y 作内积
         * （把右端一起正交化 ⇒ 等价于在正交基上解最小二乘） */
        b[static_cast<size_t>(j)] = bj;
    }
    /* 回代：R c = b（R 上三角；存储约定 r[(i*n)+j] = R[i][j] = q_i·A[:,j]，
     * 即 A[:,j] = Σ_i R[i][j]·q_i ⇒ 回代取的是**行 j** 的元素 r[(j*n)+k]） */
    for (int64_t j = n - 1; j >= 0; --j) {
        double s = b[static_cast<size_t>(j)];
        for (int64_t k = j + 1; k < n; ++k) {
            s -= r[static_cast<size_t>((j * n) + k)] * coef[k];
        }
        coef[j] = s / r[static_cast<size_t>((j * n) + j)];
    }
    return true;
}

void ChebyshevFitEval(const double* coef, int64_t n, double t, double* v, double* v1, double* v2)
{
    if (v != nullptr) {
        double value = 0.0;
        ClenshawEval(n, coef, t, &value);
        *v = value;
    }
    if ((v1 == nullptr) && (v2 == nullptr)) {
        return;
    }
    /* D-45 ①：导数系数缓冲 `d1` / `d2` 是 O(n) ⇒ 上界先判红 */
    if ((n < 1) || (n > XM_NUMERIC_MAX_NODES)) {
        return;
    }
    std::vector<double> d1(static_cast<size_t>(n), 0.0);
    ChebyshevDerivativeCoeffs(n, coef, 1, d1.data());
    if (v1 != nullptr) {
        double value = 0.0;
        ClenshawEval(n, d1.data(), t, &value);
        *v1 = value;
    }
    if (v2 != nullptr) {
        std::vector<double> d2(static_cast<size_t>(n), 0.0);
        ChebyshevDerivativeCoeffs(n, coef, 2, d2.data());
        double value = 0.0;
        ClenshawEval(n, d2.data(), t, &value);
        *v2 = value;
    }
}

} /* namespace numeric */
} /* namespace xm */
