/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   CubicSpline.cpp
 *  模块:   numeric（L6 数值方法） / interp（自然三次样条）
 *  职责:   自然边界三次样条的节点二阶导数（Thomas 三对角求解）与分段求值
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 自然边界 ⇒ 端点二阶导为零**：这是「经典参照基线」的选型理由——它
 *      的边界行为最简单、最可预期，便于与其它形态对照；代价是端点附近的精度
 *      低于「not-a-knot」。头注释已声明该形态是**参照基线**（10 篇 §4.4）。
 *
 *      **R2 三对角系统用 Thomas 算法而非稠密求逆**：自然样条的方程组是严格对角
 *      占优的三对角系统 ⇒ O(n) 求解，既快又不会引入不必要的舍入。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/interpolation、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::CubicSplineSecondDerivs、xm::numeric::CubicSplineEval
 *  不变量: 端点二阶导恒为 0；样条在节点处严格等于数据值
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O602：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：加点数上界判红（五块 O(n)
 *                      工作区 ⇒ 分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上，25 篇 §3）
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_WORK_ELEMS（唯一公共定义点 numeric/chebyshev）
 *                      ⇒ 只留一份数字；并按裁定二订正「分配失败不可达」措辞
 *                      （① **不承诺**字面返回 XM_OOM）
 *============================================================================*/

#include "XMath/Numeric/Interpolation.h"


#include <cmath>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"

namespace xm {
namespace numeric {

bool CubicSplineSecondDerivs(const double* x, const double* y, int64_t n, double* m)
{
    if ((x == nullptr) || (y == nullptr) || (m == nullptr) || (n < 2)) {
        return false;
    }
    /* D-45 ①「有界分配」：五块 O(n) 工作区（lo / di / up / rhs / sol）⇒ 上界
     * 先判红 ⇒ 分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上（25 篇 §3）。 */
    if (n > XM_NUMERIC_MAX_WORK_ELEMS) {
        return false;
    }
    for (int64_t i = 0; i < n; ++i) {
        m[i] = 0.0;
    }
    if (n == 2) {
        return true;  /* 线性段：二阶导恒 0 */
    }
    const int64_t k = n - 2;  /* 内部未知量个数 */
    std::vector<double> lo(static_cast<size_t>(k), 0.0);
    std::vector<double> di(static_cast<size_t>(k), 0.0);
    std::vector<double> up(static_cast<size_t>(k), 0.0);
    std::vector<double> rhs(static_cast<size_t>(k), 0.0);
    for (int64_t i = 0; i < k; ++i) {
        const double hPrev = x[i + 1] - x[i];
        const double hNext = x[i + 2] - x[i + 1];
        if (!(hPrev > 0.0) || !(hNext > 0.0)) {
            return false;
        }
        const double slopePrev = (y[i + 1] - y[i]) / hPrev;
        const double slopeNext = (y[i + 2] - y[i + 1]) / hNext;
        di[static_cast<size_t>(i)] = 2.0 * (hPrev + hNext);
        up[static_cast<size_t>(i)] = hNext;
        lo[static_cast<size_t>(i)] = hPrev;
        rhs[static_cast<size_t>(i)] = 6.0 * (slopeNext - slopePrev);
    }
    /* 自然边界：m[0] = m[n−1] = 0 ⇒ 首行/末行的相应项移出右端 */
    rhs[0] -= (lo[0] * m[0]);
    rhs[static_cast<size_t>(k - 1)] -= (up[static_cast<size_t>(k - 1)] * m[n - 1]);
    std::vector<double> sol(static_cast<size_t>(k), 0.0);
    if (!SolveTridiagonal(k, lo.data(), di.data(), up.data(), rhs.data(), sol.data())) {
        return false;
    }
    for (int64_t i = 0; i < k; ++i) {
        m[i + 1] = sol[static_cast<size_t>(i)];
    }
    return true;
}

void CubicSplineEval(const double* x, const double* y, const double* m, int64_t n, double t,
                     double* v, double* v1, double* v2)
{
    int64_t lo = 0;
    int64_t hi = n - 1;
    while ((hi - lo) > 1) {
        const int64_t mid = lo + ((hi - lo) / 2);
        if (t < x[mid]) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    const double a = x[lo + 1] - x[lo];
    const double b = t - x[lo];
    const double mk = m[lo];
    const double mk1 = m[lo + 1];
    if (v != nullptr) {
        /* 标准自然样条段公式：S(x) = M_k(a−b)³/(6a) + M_{k+1}b³/(6a)
         *                        + (y_k − M_k a²/6)(a−b)/a + (y_{k+1} − M_{k+1} a²/6)b/a */
        *v = (mk * ((a - b) * (a - b) * (a - b)) / (6.0 * a)) + (mk1 * (b * b * b) / (6.0 * a)) +
              ((y[lo] - ((mk * a * a) / 6.0)) * (a - b) / a) +
              ((y[lo + 1] - ((mk1 * a * a) / 6.0)) * b / a);
    }
    if (v1 != nullptr) {
        /* S'(x) = [−M_k(a−b)² + M_{k+1}b²]/(2a) + (y_{k+1}−y_k)/a − (M_{k+1}−M_k)a/6 */
        *v1 = ((-mk * (a - b) * (a - b)) + (mk1 * b * b)) / (2.0 * a) +
              ((y[lo + 1] - y[lo]) / a) - ((mk1 - mk) * a / 6.0);
    }
    if (v2 != nullptr) {
        *v2 = (((a - b) * mk) + (b * mk1)) / a;
    }
}

} /* namespace numeric */
} /* namespace xm */
