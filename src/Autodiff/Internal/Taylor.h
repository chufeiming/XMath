/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Taylor.h
 *  模块:   autodiff（L9 自动微分） / internal（截断泰勒级数代数）
 *  职责:   泰勒模式的标量代数：截断级数的四则运算与初等函数的截断复合
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 泰勒模式承载的是"沿一个方向的截断泰勒级数"**：把 f(x + t·v) 关于
 *      标量参数 t 展开成 Σ c_m·t^m（截断到 k 阶）⇒ c_m·m! 就是 m 阶方向导数。
 *      为什么只沿一个方向而不是承载全张量：k 阶全张量的规模是 n^k（k = 4、
 *      n = 10 ⇒ 10⁴ 个系数/节点），而方向级数只要 (k+1) 个系数 ⇒ **单次扫描**
 *      即可给出 1..k 阶方向导数（13 篇 §4.6 的"单次扫描携带截断泰勒级数"）。
 *
 *      **R2 每个系数的求法只依赖更低阶的系数**：第 m 个系数的算式里求和区间
 *      只由 m 决定、**与截断阶数 k 无关** ⇒ 同一函数在 k = 2 与 k = 4 两次
 *      求值下，前两阶系数**逐位相同** ⇒ 13 篇 §7 锚点第 8 条的"k ≥ 4 与
 *      k = 2 泰勒模式数值上一致"是**构造性成立**的，不靠容差蒙混。
 *
 *      **R3 初等函数的截断复合走"线性递推"**：对 Y(t) = f(A(t)) 有
 *      Y' = f'(A)·A'；把 f'(A) 写成 A 的级数的函数后即得形如 Y' = R·S 的
 *      递推 ⇒ 系数按 m 递增逐个解出（m·y_m = Σ_{j<m} r_j·s_{m−1−j}）。
 *      为什么不用"Taylor 公式 + 逐阶导数"：那要每个函数手写到 k 阶的导数
 *      （sin 要 sin/cos 交替、tan 要非线性递推、pow 要二项式展开）⇒ 公式会
 *      分散成多份、彼此漂移；线性递推对 exp/sin/cos/tan/sinh/cosh/tanh
 *      **同构** ⇒ 一份递推覆盖全部（公式的"唯一来源"纪律，13 篇 §3）。
 *
 *      **R4 不可微点由扫描器在调用前拦截**：`abs` 的截断复合只处理 c_0 ≠ 0
 *      的情形（c_0 = 0 ⇒ 导数不存在 ⇒ 由 `detail::CheckDiffDomain` 判
 *      `XM_DOMAIN`；13 篇 §4.5：**不得**用子梯度顶替）。
 *------------------------------------------------------------------------------
 *  依赖:   无（纯标量代数；只依赖标准库 <cmath>）
 *  导出:   xm::ad（内部 C++ 面；不承诺 ABI）：XmITaylor、IsTaylor、
 *           kTaylorMaxOrder、kTaylorFactorial
 *  不变量: ① c[0] 恒为函数值，c[m]·m! 为 m 阶方向导数；
 *          ② c[k+1..] 恒为 0（超出有效阶数的系数必须为零）；
 *          ③ c[m] 只依赖 c[0..m−1]（⇒ 换 k 不改变前 k 阶系数）
 *  线程:   immutable（全部为纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（L9-T7：泰勒模式 k ≥ 4 的截断级数代数）
 *============================================================================*/
#ifndef XMATH_AUTODIFF_INTERNAL_TAYLOR_H
#define XMATH_AUTODIFF_INTERNAL_TAYLOR_H

#include <cmath>
#include <cstdint>

namespace xm {
namespace ad {

/// 泰勒模式的最高阶（运行期阶数上界；order 超过它 ⇒ XM_UNSUPPORTED）
constexpr int32_t kTaylorMaxOrder = 8;

/// 阶乘表（m!，m = 0..kTaylorMaxOrder；方向导数 = m!·c[m]）
constexpr double kTaylorFactorial[kTaylorMaxOrder + 1] = {1.0,  1.0,  2.0,   6.0,   24.0,
                                                             120.0, 720.0, 5040.0, 40320.0};

/// 是否为截断泰勒级数（`Ops.h` 的泛型分派用）
template <class T>
struct IsTaylor {
    static constexpr bool value = false;
};

/**
 * @brief 截断泰勒级数：c[0] = 函数值，c[m] = 参数 t^m 的系数。[INTERNAL]
 * @note m 阶方向导数 = m!·c[m]（沿方向 v：f(x + t·v) = Σ c[m]·t^m）。
 * @note `k` 是有效阶数（系数的最高下标）；`c[k+1..]` 恒为 0（不变式 ②）。
 */
template <class T>
struct XmITaylor {
    using Scalar = T; ///< 系数标量类型
    int32_t       k{0}; ///< 有效阶数（系数的最高下标）
    T            c[kTaylorMaxOrder + 1]{}; ///< 系数（c[0] = 值）
};

template <class T>
struct IsTaylor<XmITaylor<T>> {
    static constexpr bool value = true;
};

/* ── 基本代数 ───────────────────────────────────────────────────────────── */

/**
 * @brief 两个级数运算后的有效阶数（取较大者）。[INTERNAL]
 * @note 常量级数的 k = 0（`ConstOne` 等助手）⇒ 与之运算后阶数不降。
 */
template <class T>
inline int32_t TaylorOrder(const XmITaylor<T>& a, const XmITaylor<T>& b)
{
    return (a.k > b.k) ? a.k : b.k;
}

/// 级数加法
template <class T>
inline XmITaylor<T> operator+(const XmITaylor<T>& a, const XmITaylor<T>& b)
{
    XmITaylor<T> out{};
    out.k = TaylorOrder(a, b);
    for (int32_t m = 0; m <= out.k; ++m) {
        out.c[m] = a.c[m] + b.c[m];
    }
    return out;
}

/// 级数减法
template <class T>
inline XmITaylor<T> operator-(const XmITaylor<T>& a, const XmITaylor<T>& b)
{
    XmITaylor<T> out{};
    out.k = TaylorOrder(a, b);
    for (int32_t m = 0; m <= out.k; ++m) {
        out.c[m] = a.c[m] - b.c[m];
    }
    return out;
}

/// 级数取负
template <class T>
inline XmITaylor<T> operator-(const XmITaylor<T>& a)
{
    XmITaylor<T> out{};
    out.k = a.k;
    for (int32_t m = 0; m <= out.k; ++m) {
        out.c[m] = -a.c[m];
    }
    return out;
}

/// 级数乘法（截断卷积；求和次序固定 ⇒ 逐位可复现）
template <class T>
inline XmITaylor<T> operator*(const XmITaylor<T>& a, const XmITaylor<T>& b)
{
    XmITaylor<T> out{};
    out.k = TaylorOrder(a, b);
    for (int32_t m = 0; m <= out.k; ++m) {
        T acc = T{};
        for (int32_t i = 0; i <= m; ++i) {
            acc = acc + (a.c[i] * b.c[m - i]);
        }
        out.c[m] = acc;
    }
    return out;
}

/// 级数的导数（c' = Σ (m+1)·c[m+1]·t^m）
template <class T>
inline XmITaylor<T> TaylorDerivative(const XmITaylor<T>& a)
{
    XmITaylor<T> out{};
    out.k = (a.k > 0) ? (a.k - 1) : 0;
    for (int32_t m = 0; m <= out.k; ++m) {
        out.c[m] = static_cast<T>(m + 1) * a.c[m + 1];
    }
    return out;
}

/**
 * @brief 线性递推 Y' = R·S 的第 m 步系数（m ≥ 1）。[INTERNAL]
 * @note m·y_m = Σ_{j=0}^{m−1} r_j·s_{m−1−j}；求和区间只由 m 决定 ⇒ 与截断
 *       阶数 k 无关（盒式头 R2：前 k 阶系数逐位可复现）。
 */
template <class T>
inline T TaylorConvStep(const XmITaylor<T>& r, const XmITaylor<T>& s, int32_t m)
{
    T acc = T{};
    for (int32_t j = 0; j < m; ++j) {
        acc = acc + (r.c[j] * s.c[m - 1 - j]);
    }
    return acc / static_cast<T>(m);
}

/// 级数的平方在第 j 阶的系数（(t²)_j = Σ_{i=0}^{j} t_i·t_{j−i}）
template <class T>
inline T TaylorSquareCoef(const XmITaylor<T>& t, int32_t j)
{
    T acc = T{};
    for (int32_t i = 0; i <= j; ++i) {
        acc = acc + (t.c[i] * t.c[j - i]);
    }
    return acc;
}

/**
 * @brief 级数的倒数（c[0] ≠ 0）。[INTERNAL]
 * @note 由 b·(1/b) = 1 逐阶解出：y_0 = 1/b_0；y_m = −(Σ_{i=1}^{m} b_i·y_{m−i})/b_0。
 */
template <class T>
inline XmITaylor<T> TaylorInverse(const XmITaylor<T>& b)
{
    XmITaylor<T> out{};
    out.k = b.k;
    out.c[0] = static_cast<T>(1) / b.c[0];
    for (int32_t m = 1; m <= out.k; ++m) {
        T acc = T{};
        for (int32_t i = 1; i <= m; ++i) {
            acc = acc + (b.c[i] * out.c[m - i]);
        }
        out.c[m] = -acc / b.c[0];
    }
    return out;
}

/**
 * @brief 级数的平方根（c[0] > 0）。[INTERNAL]
 * @note 由 q² = a 逐阶解出：q_0 = √a_0；q_m = (a_m − Σ_{i=1}^{m−1} q_i·q_{m−i})/(2q_0)。
 */
template <class T>
inline XmITaylor<T> TaylorSqrt(const XmITaylor<T>& a)
{
    XmITaylor<T> out{};
    out.k = a.k;
    out.c[0] = std::sqrt(a.c[0]);
    for (int32_t m = 1; m <= out.k; ++m) {
        T acc = T{};
        for (int32_t i = 1; i < m; ++i) {
            acc = acc + (out.c[i] * out.c[m - i]);
        }
        out.c[m] = (a.c[m] - acc) / (static_cast<T>(2) * out.c[0]);
    }
    return out;
}

/**
 * @brief 级数除法（a / b；b 的 c[0] ≠ 0 由定义域检查保证）。[INTERNAL]
 * @note 走"先求倒数再相乘"：1/b 的系数由 b·(1/b) = 1 逐阶解出（见 TaylorInverse）。
 */
template <class T>
inline XmITaylor<T> operator/(const XmITaylor<T>& a, const XmITaylor<T>& b)
{
    return a * TaylorInverse(b);
}

/* ── 初等函数的截断复合 ─────────────────────────────────────────────────── */

/**
 * @brief exp 的截断复合。.[INTERNAL]
 * @note E' = A'·E ⇒ m·e_m = Σ_{j<m} a'_j·e_{m−1−j}（盒式头 R3 的线性递推）。
 */
template <class T>
inline XmITaylor<T> TaylorExp(const XmITaylor<T>& a)
{
    XmITaylor<T> out{};
    out.k = a.k;
    out.c[0] = std::exp(a.c[0]);
    const XmITaylor<T> d = TaylorDerivative(a);
    for (int32_t m = 1; m <= out.k; ++m) {
        out.c[m] = TaylorConvStep(d, out, m);
    }
    return out;
}

/**
 * @brief sin / cos 的截断复合（**联立**求解）。[INTERNAL]
 * @note S' = A'·C、C' = −A'·S ⇒ 两个方程只互相用到对方**更低阶**的系数
 *       ⇒ 可按 m 递增同步解出（不需要 sin/cos 的逐阶导数表）。
 */
template <class T>
inline void TaylorSinCos(const XmITaylor<T>& a, XmITaylor<T>& s, XmITaylor<T>& c)
{
    s.k = a.k;
    c.k = a.k;
    s.c[0] = std::sin(a.c[0]);
    c.c[0] = std::cos(a.c[0]);
    const XmITaylor<T> d = TaylorDerivative(a);
    for (int32_t m = 1; m <= a.k; ++m) {
        T ss = T{};
        T cc = T{};
        for (int32_t j = 0; j < m; ++j) {
            ss = ss + (d.c[j] * c.c[m - 1 - j]);
            cc = cc + (d.c[j] * s.c[m - 1 - j]);
        }
        s.c[m] = ss / static_cast<T>(m);
        c.c[m] = -cc / static_cast<T>(m);
    }
}

/// sin 的截断复合
template <class T>
inline XmITaylor<T> TaylorSin(const XmITaylor<T>& a)
{
    XmITaylor<T> s{};
    XmITaylor<T> c{};
    TaylorSinCos(a, s, c);
    return s;
}

/// cos 的截断复合
template <class T>
inline XmITaylor<T> TaylorCos(const XmITaylor<T>& a)
{
    XmITaylor<T> s{};
    XmITaylor<T> c{};
    TaylorSinCos(a, s, c);
    return c;
}

/**
 * @brief sinh / cosh 的截断复合（与 sin/cos 同构，符号相反）。[INTERNAL]
 */
template <class T>
inline void TaylorSinhCosh(const XmITaylor<T>& a, XmITaylor<T>& s, XmITaylor<T>& c)
{
    s.k = a.k;
    c.k = a.k;
    s.c[0] = std::sinh(a.c[0]);
    c.c[0] = std::cosh(a.c[0]);
    const XmITaylor<T> d = TaylorDerivative(a);
    for (int32_t m = 1; m <= a.k; ++m) {
        T ss = T{};
        T cc = T{};
        for (int32_t j = 0; j < m; ++j) {
            ss = ss + (d.c[j] * c.c[m - 1 - j]);
            cc = cc + (d.c[j] * s.c[m - 1 - j]);
        }
        s.c[m] = ss / static_cast<T>(m);
        c.c[m] = cc / static_cast<T>(m);
    }
}

/// sinh 的截断复合
template <class T>
inline XmITaylor<T> TaylorSinh(const XmITaylor<T>& a)
{
    XmITaylor<T> s{};
    XmITaylor<T> c{};
    TaylorSinhCosh(a, s, c);
    return s;
}

/// cosh 的截断复合
template <class T>
inline XmITaylor<T> TaylorCosh(const XmITaylor<T>& a)
{
    XmITaylor<T> s{};
    XmITaylor<T> c{};
    TaylorSinhCosh(a, s, c);
    return c;
}

/**
 * @brief tan 的截断复合。.[INTERNAL]
 * @note T' = A'·(1 + T²) ⇒ m·t_m = Σ_{j<m} (1+T²)_j·a'_{m−1−j}；第 m 步只需
 *       (1+T²) 的 0..m−1 阶（其中 t_j（j ≤ m−1）已算出 ⇒ 无循环依赖）。
 */
template <class T>
inline XmITaylor<T> TaylorTan(const XmITaylor<T>& a)
{
    XmITaylor<T> out{};
    out.k = a.k;
    out.c[0] = std::tan(a.c[0]);
    const XmITaylor<T> d = TaylorDerivative(a);
    for (int32_t m = 1; m <= out.k; ++m) {
        XmITaylor<T> p{};
        p.k = m - 1;
        p.c[0] = static_cast<T>(1) + TaylorSquareCoef(out, 0);
        for (int32_t j = 1; j < m; ++j) {
            p.c[j] = TaylorSquareCoef(out, j);
        }
        out.c[m] = TaylorConvStep(p, d, m);
    }
    return out;
}

/**
 * @brief tanh 的截断复合。.[INTERNAL]
 * @note T' = A'·(1 − T²)（与 tan 同构，平方项取负）。
 */
template <class T>
inline XmITaylor<T> TaylorTanh(const XmITaylor<T>& a)
{
    XmITaylor<T> out{};
    out.k = a.k;
    out.c[0] = std::tanh(a.c[0]);
    const XmITaylor<T> d = TaylorDerivative(a);
    for (int32_t m = 1; m <= out.k; ++m) {
        XmITaylor<T> p{};
        p.k = m - 1;
        p.c[0] = static_cast<T>(1) - TaylorSquareCoef(out, 0);
        for (int32_t j = 1; j < m; ++j) {
            p.c[j] = -TaylorSquareCoef(out, j);
        }
        out.c[m] = TaylorConvStep(p, d, m);
    }
    return out;
}

/**
 * @brief log 的截断复合（a 的 c[0] > 0）。[INTERNAL]
 * @note 由 L'·A = A' 逐阶解出：m·l_m·a_0 = m·a_m − Σ_{i=0}^{m−2}(i+1)·l_{i+1}·a_{m−1−i}。
 */
template <class T>
inline XmITaylor<T> TaylorLog(const XmITaylor<T>& a)
{
    XmITaylor<T> out{};
    out.k = a.k;
    out.c[0] = std::log(a.c[0]);
    for (int32_t m = 1; m <= out.k; ++m) {
        T acc = T{};
        for (int32_t i = 0; i <= m - 2; ++i) {
            acc = acc + (static_cast<T>(i + 1) * out.c[i + 1] * a.c[m - 1 - i]);
        }
        const T mm = static_cast<T>(m);
        out.c[m] = (mm * a.c[m] - acc) / (mm * a.c[0]);
    }
    return out;
}

/**
 * @brief asin 的截断复合（|a 的 c[0]| < 1）。[INTERNAL]
 * @note As' = A'/√(1−A²) ⇒ 先算 S = √(1−A²)、R = A'·(1/S)，再走线性递推。
 */
template <class T>
inline XmITaylor<T> TaylorAsin(const XmITaylor<T>& a)
{
    XmITaylor<T> u{};
    u.k = a.k;
    u.c[0] = static_cast<T>(1) - TaylorSquareCoef(a, 0);
    for (int32_t j = 1; j <= a.k; ++j) {
        u.c[j] = -TaylorSquareCoef(a, j);
    }
    const XmITaylor<T> s = TaylorSqrt(u);
    const XmITaylor<T> r = TaylorDerivative(a) * TaylorInverse(s);
    XmITaylor<T> out{};
    out.k = a.k;
    out.c[0] = std::asin(a.c[0]);
    for (int32_t m = 1; m <= out.k; ++m) {
        out.c[m] = TaylorConvStep(r, out, m);
    }
    return out;
}

/**
 * @brief acos 的截断复合（|a 的 c[0]| < 1）。[INTERNAL]
 * @note Ac' = −A'/√(1−A²)（与 asin 同构，导数项取负）。
 */
template <class T>
inline XmITaylor<T> TaylorAcos(const XmITaylor<T>& a)
{
    XmITaylor<T> u{};
    u.k = a.k;
    u.c[0] = static_cast<T>(1) - TaylorSquareCoef(a, 0);
    for (int32_t j = 1; j <= a.k; ++j) {
        u.c[j] = -TaylorSquareCoef(a, j);
    }
    const XmITaylor<T> s = TaylorSqrt(u);
    const XmITaylor<T> r = TaylorDerivative(a) * TaylorInverse(s);
    XmITaylor<T> out{};
    out.k = a.k;
    out.c[0] = std::acos(a.c[0]);
    for (int32_t m = 1; m <= out.k; ++m) {
        out.c[m] = -TaylorConvStep(r, out, m);
    }
    return out;
}

/**
 * @brief atan 的截断复合。.[INTERNAL]
 * @note At' = A'/(1+A²) ⇒ R = A'·(1/(1+A²))，再走线性递推。
 */
template <class T>
inline XmITaylor<T> TaylorAtan(const XmITaylor<T>& a)
{
    XmITaylor<T> v{};
    v.k = a.k;
    v.c[0] = static_cast<T>(1) + TaylorSquareCoef(a, 0);
    for (int32_t j = 1; j <= a.k; ++j) {
        v.c[j] = TaylorSquareCoef(a, j);
    }
    const XmITaylor<T> r = TaylorDerivative(a) * TaylorInverse(v);
    XmITaylor<T> out{};
    out.k = a.k;
    out.c[0] = std::atan(a.c[0]);
    for (int32_t m = 1; m <= out.k; ++m) {
        out.c[m] = TaylorConvStep(r, out, m);
    }
    return out;
}

/**
 * @brief abs 的截断复合（c[0] ≠ 0；c[0] = 0 由扫描器拦为 XM_DOMAIN）。[INTERNAL]
 * @note |x| 在 x ≠ 0 处局部等于 ±x ⇒ 截断级数就是 ±A 本身（盒式头 R4）。
 */
template <class T>
inline XmITaylor<T> TaylorAbs(const XmITaylor<T>& a)
{
    return (a.c[0] > static_cast<T>(0)) ? a : (-a);
}

/**
 * @brief 幂的截断复合（a 的 c[0] > 0；b 可为级数）。[INTERNAL]
 * @note a^b = exp(b·ln a) ⇒ 复用 exp / log 的截断复合（不另写二项式展开）。
 */
template <class T>
inline XmITaylor<T> TaylorPow(const XmITaylor<T>& a, const XmITaylor<T>& b)
{
    return TaylorExp(b * TaylorLog(a));
}

} /* namespace ad */
} /* namespace xm */

#endif /* XMATH_AUTODIFF_INTERNAL_TAYLOR_H */
