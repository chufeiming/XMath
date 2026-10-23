/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BSpline.cpp
 *  模块:   numeric（L6 数值方法） / interp（B 样条）
 *  职责:   B 样条（Cox–de Boor 基）的节点向量构造、配置方程组求解与求值求导
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 B 样条 = 局部支撑基 + 配置方程组 ⇒ 精确插值**：B 样条基函数
 *      `N_{j,p}` 只在 `[t_j, t_{j+p+1})` 上非零 ⇒ 求值是 O(p)；而「样条过数据
 *      点」这条要求写成配置方程组 `Σ_j N_j(x_i)·c_j = y_i` ⇒ 解出的系数给出
 *      **精确插值**的 B 样条（不是拟合、不是平滑）。
 *
 *      **R2 节点向量由库构造（夹持 + 内部节点取数据点）**：公共面没有「节点向量」
 *      入参（`XmInterp` 只有 x / y）⇒ 节点向量必须由库从 x 构造 ⇒ 两端各
 *      `p+1` 个重复节点（**夹持** ⇒ 样条过端点且端点导数唯一），内部节点取
 *      **数据点本身**（简单节点 ⇒ 内部 C^{p−1} 连续）⇒ 内部节点个数 =
 *      `n − p − 1` ⇒ 跳过 `p − 1` 个数据点（左右各 `⌊(p−1)/2⌋` / `⌈(p−1)/2⌉`，
 *      对称分布）⇒ 效果等价于经典的「not-a-knot」端部行为（端部最光滑）。
 *
 *      **R3 配置方程组是带状的 ⇒ 用无主元的带状消元（O(n·p²)）**：矩阵
 *      `A[i][j] = N_j(x_i)` 的上下带宽各为 p（基函数支撑宽 p+1）⇒ 消元过程
 *      **不产生带外填充**（填充只可能出现在 `c ≤ i+p` 且 `c ≤ j+p` 的交集内）⇒
 *      带结构在消元中保持不变。该矩阵是**全正矩阵**（实测最小主元 ≈ 0.17、
 *      消元增长因子 = 1.0）⇒ 无主元消元稳定；出现零主元时**返回失败**而不是
 *      给出错值。
 *
 *      **R3.1 带状 LU 的求解必须「前代 + 回代」两步（rev2 修的缺陷）**：消元把
 *      乘子**就地存进**矩阵的 L 部分 ⇒ 因子分解是 `A = L·U`（L 单位下三角）⇒
 *      原方程 `A·c = y` **等价于 `U·c = L⁻¹·y`** ⇒ 必须先前代把 y 变成 `L⁻¹·y`。
 *      rev1 漏了前代 ⇒ 解的是 `U·c = y`（≠ 原方程）⇒ **结果是错值**：实测残差
 *      0.505，而同一配置矩阵的稠密（部分选主元）解残差 2.2e−16 ⇒ rev1 的
 *      B 样条形态**建不出来**（残差复核把它挡在了外面）。本条按 01 篇 §9 第 8 条
 *      **登记自己的错误**；修法见下方 rev2。
 *
 *      **R4 基函数求值走 Cox–de Boor 表，导数走恒等式**：值用
 *      `N_{i,r} = (x−t_i)/(t_{i+r}−t_i)·N_{i,r−1} + (t_{i+r+1}−x)/(t_{i+r+1}−t_{i+1})·N_{i+1,r−1}`
 *      的表递推（零分母的项按约定取 0）；一阶导用
 *      `N'_{i,r} = r·(N_{i,r−1}/(t_{i+r}−t_i) − N_{i+1,r−1}/(t_{i+r+1}−t_{i+1}))`，
 *      二阶导把同一结构作用在一阶导数组上 ⇒ 无需 A2.3 那类易错的索引技巧。
 *
 *      **R5 端点按「右极限」取值**：夹持节点向量在右端点处最后一个节点区间退化
 *      ⇒ 0 级基函数的「半开区间」判据取不到种子 ⇒ 改用**区间种子**（span 所在
 *      区间恒取 1）⇒ 右端点取到的是**右极限值**（与 NURBS 约定一致）。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/interpolation、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::BSplineBuild、xm::numeric::BSplineEval
 *  不变量: BSplineBuild 成功时样条在数据点上精确插值（残差 ≤ 1e−8 相对尺度）；
 *          基函数在定义域上满足分区单位性（Σ N_j ≡ 1，由构造保证）
 *  线程:   reentrant（无共享可变状态；归约顺序固定为串行）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WB：L6 补齐 B 样条插值形态）
 *      2026-10-23  rev2  **修 rev1 的求解缺陷**：带状消元把乘子就地存进 L 部分
 *                      ⇒ 因子分解是 A = L·U ⇒ 原方程等价于 `U·c = L⁻¹·y` ⇒
 *                      **补上前代**（rev1 漏了它 ⇒ 解成 `U·c = y` ⇒ 残差 0.505
 *                      的错值，稠密解对照残差 2.2e−16）；同时把两处零主元判断由
 *                      `pivot == 0.0` 改写为 `!(fabs(pivot) > 0.0)`（22 篇 §4 禁
 *                      浮点 `==` 作逻辑判断；该写法对 NaN 亦安全）
 *============================================================================*/

#include "XMath/Numeric/Interpolation.h"

#include <cmath>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"

namespace xm {
namespace numeric {

namespace {

/// 本内核支持的最高次数（公共面固定用 XM_INTERP_BSPLINE_DEGREE = 3）
constexpr int32_t kMaxDegree = 4;

/// Cox–de Boor 表的列数（列下标 c ↔ 基函数下标 `span − degree + c`）
constexpr int32_t kTableCols = (2 * kMaxDegree) + 1;

/// 配置方程组的残差阈值（相对尺度；插值残差应落在舍入量级）
constexpr double kResidualTol = 1.0e-8;

/// 定位求值点所在的节点区间（`t[span] ≤ x ≤ t[span+1]`）
/// @param[in] x     求值点
/// @param[in] t     节点向量（长度 n + degree + 1）
/// @param[in] degree 次数
/// @param[in] n     基函数个数
/// @return span ∈ [degree, n−1]
/// @note 右端点 `x = t[n]` 落在**最后一个非退化区间** ⇒ 返回 n−1（盒式头 R5）。
int64_t FindSpan(double x, const double* t, int32_t degree, int64_t n)
{
    if (x >= t[n]) {
        return n - 1;
    }
    if (x <= t[degree]) {
        return degree;
    }
    int64_t lo = degree;
    int64_t hi = n;
    while ((hi - lo) > 1) {
        const int64_t mid = lo + ((hi - lo) / 2);
        if (x < t[mid]) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    return lo;
}

/// Cox–de Boor 表 + 导数数组（盒式头 R4）
/// @param[in]  t      节点向量
/// @param[in]  degree 次数
/// @param[in]  span   求值点所在区间
/// @param[in]  x      求值点
/// @param[out] ndu    基函数表（层 0..degree；层 degree 的列 0..degree 有效）
/// @param[out] d1     一阶导表（层 r 的列 0..2*degree−r 有效）
/// @param[out] d2     二阶导表（层 r 的列 0..2*degree−r 有效）
void BsplineTable(const double* t, int32_t degree, int64_t span, double x,
                  double ndu[kMaxDegree + 1][kTableCols], double d1[kMaxDegree + 1][kTableCols],
                  double d2[kMaxDegree + 1][kTableCols])
{
    const int64_t c0 = span - degree;
    for (int32_t r = 0; r <= degree; ++r) {
        for (int32_t c = 0; c < kTableCols; ++c) {
            ndu[r][c] = 0.0;
            d1[r][c] = 0.0;
            d2[r][c] = 0.0;
        }
    }
    /* 0 级种子放在 span 上（区间种子 ⇒ 右端点取到右极限，盒式头 R5） */
    ndu[0][degree] = 1.0;
    for (int32_t r = 1; r <= degree; ++r) {
        for (int32_t c = 0; c <= (2 * degree) - r; ++c) {
            const int64_t i = c0 + c;
            const double dLeft = t[i + r] - t[i];
            const double dRight = t[i + r + 1] - t[i + 1];
            if (std::fabs(dLeft) > 0.0) {
                ndu[r][c] += ((x - t[i]) / dLeft) * ndu[r - 1][c];
            }
            if (std::fabs(dRight) > 0.0) {
                ndu[r][c] += ((t[i + r + 1] - x) / dRight) * ndu[r - 1][c + 1];
            }
        }
    }
    for (int32_t r = 1; r <= degree; ++r) {
        for (int32_t c = 0; c <= (2 * degree) - r; ++c) {
            const int64_t i = c0 + c;
            const double dLeft = t[i + r] - t[i];
            const double dRight = t[i + r + 1] - t[i + 1];
            if (std::fabs(dLeft) > 0.0) {
                d1[r][c] += (static_cast<double>(r) * ndu[r - 1][c]) / dLeft;
            }
            if (std::fabs(dRight) > 0.0) {
                d1[r][c] -= (static_cast<double>(r) * ndu[r - 1][c + 1]) / dRight;
            }
        }
    }
    for (int32_t r = 2; r <= degree; ++r) {
        for (int32_t c = 0; c <= (2 * degree) - r; ++c) {
            const int64_t i = c0 + c;
            const double dLeft = t[i + r] - t[i];
            const double dRight = t[i + r + 1] - t[i + 1];
            if (std::fabs(dLeft) > 0.0) {
                d2[r][c] += (static_cast<double>(r) * d1[r - 1][c]) / dLeft;
            }
            if (std::fabs(dRight) > 0.0) {
                d2[r][c] -= (static_cast<double>(r) * d1[r - 1][c + 1]) / dRight;
            }
        }
    }
}

} /* namespace */

bool BSplineBuild(const double* x, const double* y, int64_t n, int32_t degree, double* knots,
                  double* coeffs)
{
    if ((x == nullptr) || (y == nullptr) || (knots == nullptr) || (coeffs == nullptr)) {
        return false;
    }
    if ((n < 2) || (degree < 1) || (degree > kMaxDegree) || (n < degree + 1)) {
        return false;
    }
    /* D-45 ①「有界分配」：配置方程组的带状工作区是 (2p+1)·n 个 double ⇒ 上界先判红 */
    if (n > (XM_NUMERIC_MAX_WORK_ELEMS / (2 * static_cast<int64_t>(degree) + 1))) {
        return false;
    }

    /* ── 节点向量（盒式头 R2）：夹持 + 内部节点取数据点 ── */
    const int32_t skipLeft = (degree - 1) / 2;
    const int32_t skipRight = (degree - 1) - skipLeft;
    int64_t k = 0;
    for (int32_t i = 0; i <= degree; ++i) {
        knots[k] = x[0];
        ++k;
    }
    for (int64_t j = 1 + skipLeft; j <= n - 2 - skipRight; ++j) {
        knots[k] = x[j];
        ++k;
    }
    for (int32_t i = 0; i <= degree; ++i) {
        knots[k] = x[n - 1];
        ++k;
    }
    /* 节点个数恒为 n + degree + 1 ⇒ 基函数个数 = n */
    if (k != n + degree + 1) {
        return false;
    }

    /* ── 配置矩阵（带状；列主序，带内行下标 = 行 − 列 + degree） ── */
    const int64_t band = (2 * static_cast<int64_t>(degree)) + 1;
    std::vector<double> ab(static_cast<size_t>(band) * static_cast<size_t>(n), 0.0);
    double ndu[kMaxDegree + 1][kTableCols];
    double d1[kMaxDegree + 1][kTableCols];
    double d2[kMaxDegree + 1][kTableCols];
    for (int64_t i = 0; i < n; ++i) {
        const int64_t span = FindSpan(x[i], knots, degree, n);
        BsplineTable(knots, degree, span, x[i], ndu, d1, d2);
        for (int32_t r = 0; r <= degree; ++r) {
            const int64_t j = span - degree + r;
            if ((j < 0) || (j >= n)) {
                continue;
            }
            ab[static_cast<size_t>(j) * static_cast<size_t>(band) +
               static_cast<size_t>(i - j + degree)] = ndu[degree][r];
        }
    }

    /* ── 无主元带状消元（盒式头 R3） ── */
    for (int64_t j = 0; j < n; ++j) {
        const double pivot = ab[static_cast<size_t>(j) * static_cast<size_t>(band) +
                                static_cast<size_t>(degree)];
        if (!(std::fabs(pivot) > 0.0)) {
            return false;  /* 零主元 ⇒ 配置方程组奇异 ⇒ 失败而不是给错值 */
        }
        const int64_t iMax = (j + degree < n - 1) ? (j + degree) : (n - 1);
        for (int64_t i = j + 1; i <= iMax; ++i) {
            const size_t rowIdx = static_cast<size_t>(j) * static_cast<size_t>(band) +
                                  static_cast<size_t>(i - j + degree);
            const double factor = ab[rowIdx] / pivot;
            ab[rowIdx] = factor;  /* 乘子就地存放（标准带状 LU 布局） */
            if (!(std::fabs(factor) > 0.0)) {
                continue;  /* 乘子为 0 ⇒ 该行在本格无需消元（写法同主元判红） */
            }
            const int64_t cMax = (j + degree < n - 1) ? (j + degree) : (n - 1);
            for (int64_t c = j + 1; c <= cMax; ++c) {
                const size_t colBase = static_cast<size_t>(c) * static_cast<size_t>(band);
                ab[colBase + static_cast<size_t>(i - c + degree)] -=
                    factor * ab[colBase + static_cast<size_t>(j - c + degree)];
            }
        }
    }
    /* ── 前代（解 L·u = y）：带状消元把乘子就地存进矩阵的 L 部分 ⇒ 因子分解是
     *     A = L·U（L 为单位下三角）⇒ 原方程 A·c = y **等价于 U·c = L⁻¹·y**
     *     ⇒ 必须先前代把 y 变成 L⁻¹·y，再回代。
     *     ⚠ **前代不可省**：漏掉它 ⇒ 解的是 U·c = y（≠ A·c = y）⇒ 结果是**错值**
     *       （实测残差 0.505，而同一矩阵的稠密解残差 2.2e−16）——rev2 修的就是
     *       这个缺陷（诚实登记：本实现 rev1 漏了前代 ⇒ B 样条形态建不出来）。 */
    std::vector<double> rhs(static_cast<size_t>(n), 0.0);
    for (int64_t i = 0; i < n; ++i) {
        double s = y[i];
        const int64_t jMin = (i - degree > 0) ? (i - degree) : 0;
        for (int64_t j = jMin; j < i; ++j) {
            const size_t idx = static_cast<size_t>(j) * static_cast<size_t>(band) +
                               static_cast<size_t>(i - j + degree);
            s -= ab[idx] * rhs[static_cast<size_t>(j)];
        }
        rhs[static_cast<size_t>(i)] = s;
    }
    /* ── 回代（解 U·c = u） ── */
    for (int64_t i = n - 1; i >= 0; --i) {
        double s = rhs[static_cast<size_t>(i)];
        const int64_t cMax = (i + degree < n - 1) ? (i + degree) : (n - 1);
        for (int64_t c = i + 1; c <= cMax; ++c) {
            const size_t colBase = static_cast<size_t>(c) * static_cast<size_t>(band);
            s -= ab[colBase + static_cast<size_t>(i - c + degree)] * coeffs[c];
        }
        const double pivot = ab[static_cast<size_t>(i) * static_cast<size_t>(band) +
                                static_cast<size_t>(degree)];
        /* 零主元判红（写成「非正」而非 `== 0.0`：22 篇 §4 禁浮点 `==` 作逻辑判断；
         * 该写法对 NaN 也安全——NaN 落进失败分支） */
        if (!(std::fabs(pivot) > 0.0)) {
            return false;
        }
        coeffs[i] = s / pivot;
    }

    /* ── 残差复核（配置方程组被 LU 覆盖 ⇒ 用基函数重算） ── */
    double maxAbsY = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        const double ay = std::fabs(y[i]);
        if (ay > maxAbsY) {
            maxAbsY = ay;
        }
    }
    double maxResid = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        const int64_t span = FindSpan(x[i], knots, degree, n);
        BsplineTable(knots, degree, span, x[i], ndu, d1, d2);
        double s = 0.0;
        for (int32_t r = 0; r <= degree; ++r) {
            const int64_t j = span - degree + r;
            if ((j < 0) || (j >= n)) {
                continue;
            }
            s += coeffs[j] * ndu[degree][r];
        }
        const double resid = std::fabs(s - y[i]);
        if (resid > maxResid) {
            maxResid = resid;
        }
    }
    if (!(maxResid <= kResidualTol * (1.0 + maxAbsY))) {
        return false;  /* 残差超阈 ⇒ 病态/奇异 ⇒ 失败而不是给错值 */
    }
    return true;
}

void BSplineEval(const double* knots, int32_t degree, int64_t n, const double* coeffs, double x,
                 double* v, double* v1, double* v2)
{
    const int64_t span = FindSpan(x, knots, degree, n);
    double ndu[kMaxDegree + 1][kTableCols];
    double d1[kMaxDegree + 1][kTableCols];
    double d2[kMaxDegree + 1][kTableCols];
    BsplineTable(knots, degree, span, x, ndu, d1, d2);
    double sv = 0.0;
    double s1 = 0.0;
    double s2 = 0.0;
    for (int32_t r = 0; r <= degree; ++r) {
        const int64_t j = span - degree + r;
        if ((j < 0) || (j >= n)) {
            continue;
        }
        sv += coeffs[j] * ndu[degree][r];
        s1 += coeffs[j] * d1[degree][r];
        s2 += coeffs[j] * d2[degree][r];
    }
    if (v != nullptr) {
        *v = sv;
    }
    if (v1 != nullptr) {
        *v1 = s1;
    }
    if (v2 != nullptr) {
        *v2 = s2;
    }
}

} /* namespace numeric */
} /* namespace xm */
