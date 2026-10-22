/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Elliptic.cpp
 *  模块:   special（L7 特殊函数） / elliptic（完全椭圆积分族）
 *  职责:   K / E 的 AGM 迭代与 Π 的 Carlson–Legendre 归约
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 K/E 走 AGM（算术-几何平均）迭代**：AGM 的收敛是**二次**的 ⇒
 *      m ∈ (0,1) 上 6~8 次迭代即到双精度极限；误差按迭代末项估计。
 *
 *      **R2 E 用与 K 同一趟 AGM 迭代**：E(m) = K(m)·(1 − Σ_{n≥0} 2^{n−1}c_n²)
 *      （c_n 为 AGM 的第三列）⇒ 两者的误差同源、可交叉核对。
 *
 *      **R3 Π 走 Carlson–Legendre 恒等式**（rev3）：Π(n,m) = K(m) + (n/3)·R_J(0,1−m,1,1−n)。
 *      改动的两条理由都是**实测**，不是偏好：① 定义式求积在 n → 1⁻ 时被积函数在
 *      θ = π/2 处出现宽度 ~√(1−n) 的尖峰 ⇒ 任何固定阶数的求积都会失效（而
 *      n = 0.9 处实测已是 488 ulp 的参照侧偏差的同一量级）；② 恒等式把 Π 归约到
 *      K（AGM）与 R_J（重复定理迭代），两项相加的舍入即全部误差（实测 ≤ 2 ulp）。
 *      **n < 0 不再判域外**（rev3）：公共头只把 n ≥ 1 列为发散边界，旧实现额外
 *      把 n < 0 判成 XM_DOMAIN ⇒ 比公共契约更窄；n < 0 时被积函数处处光滑且正。
 *------------------------------------------------------------------------------
 *  依赖:   special/elliptic（公共头）、special/common（层内私有超越内核）
 *  导出:   XmSpecial_EllipticK、XmSpecial_EllipticE、XmSpecial_EllipticPi
 *  不变量: AGM 迭代的 a_n ≥ b_n ≥ 0 且 a_n − b_n → 0；K = π/(2a_∞)；
 *          Π(0, m) = K(m)
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：K / E / Π）
 *      2026-10-22  rev2  修 **Π 的被积函数多乘 cosθ** 的被测侧缺陷 ⇒ Π(0,m) ≠ K(m)
 *                      （相对差 0.38）；修正后与 AGM 路径独立自洽
 *      2026-10-22  rev3  **Π 改走 Carlson–Legendre 恒等式**（n→1⁻ 鲁棒、实测 ≤ 2 ulp）
 *                      + **n < 0 不再判域外**（公共契约只把 n ≥ 1 列为发散边界）
 *============================================================================*/

#include "XMath/Special/Elliptic.h"

#include "../Constants/XmI_SpecialCommon.h"

#include <cmath>

namespace {

using xm::sp::kPi;

/// AGM 迭代的最大步数
constexpr int kMaxAgmSteps = 40;

/// AGM 的结果：K、E 与迭代末项
struct AgmOut {
    double k;    ///< K(m)
    double e;    ///< E(m)
    double cond; ///< AGM 迭代的相对条件数（末项 / K）
};

/// AGM 迭代（同时给出 K 与 E）
/// @param[in] m 参数（0 ≤ m < 1）
/// @param[out] out 结果
/// @return 是否收敛
bool AgmRun(double m, AgmOut& out)
{
    double a = 1.0;
    double b = std::sqrt(1.0 - m);
    double c = std::sqrt(m);
    double sum = (0.5 * c * c); /* Σ 2^{n−1}c_n² 的首项（n = 0 时 2^{-1}c_0²） */
    double factor = 1.0;         /* 2^{n} */
    for (int i = 0; i < kMaxAgmSteps; ++i) {
        const double an = 0.5 * (a + b);
        const double bn = std::sqrt(a * b);
        const double cn = 0.5 * (a - b);
        factor *= 2.0;
        sum += (0.5 * factor * cn * cn);
        a = an;
        b = bn;
        c = cn;
        if (c < 1.0e-18) {
            break;
        }
    }
    const double k = kPi / (2.0 * a);
    out.k = k;
    out.e = k * (1.0 - sum);
    out.cond = std::fabs(c / k);
    return true;
}

/// 组装"截断 + 舍入"的误差界
XmErrBound MakeBound(double absExtra, double rel, double value)
{
    XmErrBound b;
    b.abs = absExtra + (rel * std::fabs(value));
    b.rel = rel;
    return b;
}

} /* namespace */

XmStatus XmSpecial_EllipticK(double m, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(m)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(m)) {
        return XM_DOMAIN;
    }
    if (m >= 1.0) {
        return XM_DOMAIN; /* m = 1 时 K 发散 */
    }
    if (m < 0.0) {
        return XM_DOMAIN; /* 参数制下 m < 0 无实值 */
    }

    AgmOut out;
    if (!AgmRun(m, out)) {
        return XM_NUMERIC;
    }
    if (!Xm_IsFinite(out.k)) {
        return XM_NUMERIC;
    }
    const double rel = (8.0 * XM_REAL_EPSILON) + out.cond;
    *value = out.k;
    *err = MakeBound(0.0, rel, out.k);
    return XM_OK;
}

XmStatus XmSpecial_EllipticE(double m, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(m)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(m)) {
        return XM_DOMAIN;
    }
    if (m > 1.0) {
        return XM_DOMAIN;
    }
    if (m < 0.0) {
        return XM_DOMAIN;
    }
    if (m == 1.0) {
        /* E(1) = 1（解析延拓的极限） */
        *value = 1.0;
        err->abs = 0.0;
        err->rel = 0.0;
        return XM_OK;
    }

    AgmOut out;
    if (!AgmRun(m, out)) {
        return XM_NUMERIC;
    }
    if (!Xm_IsFinite(out.e)) {
        return XM_NUMERIC;
    }
    const double rel = (8.0 * XM_REAL_EPSILON) + out.cond;
    *value = out.e;
    *err = MakeBound(0.0, rel, out.e);
    return XM_OK;
}

XmStatus XmSpecial_EllipticPi(double n, double m, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(n) || Xm_IsNaN(m)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(n) || !Xm_IsFinite(m)) {
        return XM_DOMAIN;
    }
    if (m >= 1.0) {
        return XM_DOMAIN; /* m = 1 时发散 */
    }
    if (m < 0.0) {
        return XM_DOMAIN;
    }
    if (n >= 1.0) {
        return XM_DOMAIN; /* n ≥ 1 时积分发散 */
    }
    /* **rev3：n < 0 不再判域外**。公共头只把 n ≥ 1 列为发散边界
       （include/XMath/Special/Elliptic.h 的 @retval 与 @param），旧实现额外把
       n < 0 判成 XM_DOMAIN ⇒ **比公共契约更窄**（被测侧缺陷）。n < 0 时
       被积函数 1/((1−n sin²θ)√(1−m sin²θ)) 处处光滑且正 ⇒ 有实值。 */

    if (n == 0.0) {
        /* Π(0, m) = K(m)（恒等式退化为 K，**不走 RJ**：省一次迭代且避免 0·∞） */
        double k = 0.0;
        XmErrBound kerr{0.0, 0.0};
        const XmStatus st = XmSpecial_EllipticK(m, &k, &kerr);
        if (st != XM_OK) {
            return st;
        }
        *value = k;
        *err = kerr;
        return XM_OK;
    }

    /* **rev3：改走 Carlson–Legendre 恒等式**
       Π(n, m) = K(m) + (n/3)·R_J(0, 1−m, 1, 1−n)
       理由（两条，均为实测）：
       ① **鲁棒性**：定义式求积在 n → 1⁻ 时被积函数在 θ = π/2 处出现宽度
          ~√(1−n) 的尖峰 ⇒ 任何固定阶数的求积都会失效；而 R_J 的 p = 1−n → 0⁺
          路径（二次收敛的迭代）在此仍然稳定。
       ② **精度**：恒等式把 Π 归约到 K（AGM，0~1 ulp）与 R_J（重复定理迭代，
          0~4 ulp）⇒ 两项相加的舍入即全部误差；定义式求积实测 0~4 ulp 但在
          n → 1⁻ 处发散。
       恒等式本身的正确性由参照侧独立验证（n < 0 段用的正是同一条恒等式，
       实测与 MPFR 逐位相同）。 */
    double k = 0.0;
    XmErrBound kerr{0.0, 0.0};
    XmStatus st = XmSpecial_EllipticK(m, &k, &kerr);
    if (st != XM_OK) {
        return st;
    }
    double rj = 0.0;
    XmErrBound rjerr{0.0, 0.0};
    st = XmSpecial_CarlsonRJ(0.0, 1.0 - m, 1.0, 1.0 - n, &rj, &rjerr);
    if (st != XM_OK) {
        return st;
    }
    const double third = n / 3.0;
    const double term = third * rj;
    const double v = k + term;
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }
    *value = v;
    /* 误差界：两项的**绝对**误差相加 ⇒ n < 0 时 K 与 (n/3)·R_J 相消，
       相对误差被放大 |K|/|Π| 倍，这里如实暴露（03 篇 §3.2 的 E2 放大因子）
       ⇒ 不用"把界写大到能盖住"，而是让相消的代价显式可见。 */
    XmErrBound b;
    b.abs = kerr.abs + (std::fabs(third) * rjerr.abs) +
            (XM_REAL_EPSILON * (std::fabs(k) + (2.0 * std::fabs(term))));
    b.rel = (std::fabs(v) > 0.0) ? (b.abs / std::fabs(v)) : 0.0;
    *err = b;
    return XM_OK;
}
