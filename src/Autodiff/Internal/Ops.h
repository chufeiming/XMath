/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Ops.h
 *  模块:   autodiff（L9 自动微分） / internal（内建算子实现·对偶数代数）
 *  职责:   内建算子的**单一公式源**：对偶数（Jet）代数、泛型标量函数、算子的值与
 *          偏导（注册表规则与高阶路径共用同一份公式）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 公式只有一份，注册表与高阶都从它派生**：算子的值与偏导写在一组泛型
 *      函数里（`OpValue` / `OpPartials`），注册表的 f64 规则、f32 规则、方向导数、
 *      反向规则与高阶路径**全部**由它实例化而来。若各路径各写一份公式，"前向与
 *      反向必须逐点一致"这条断言就退化成"两份副本碰巧相等"——那不是校验，是巧合。
 *
 *      **R2 对偶数代数是"嵌套"的**：Jet<X> = {值, 切向量}，两字段同型；嵌套一层
 *      得二阶，嵌套两层得三阶。嵌套之所以成立，是因为算子的公式只用**泛型标量
 *      函数**（sin/cos/exp/…）与 Jet 代数 ⇒ 同一份公式在任意嵌套深度上语义一致。
 *
 *      **R3 族级算子（L7 的 Γ / 贝塞尔 / 超几何 / 椭圆 / ζ / erf）没有对偶数实例
 *      化**：它们的值由 L7 的公共入口给出，而 L7 的贝塞尔 / 超几何 / 椭圆三族**没有
 *      f32 入口** ⇒ f32 档用 f64 入口求值再降到 float 精度（**精度档只约束 AD 的
 *      中间量**）。族级算子**不做对偶数的对偶数实例化** ⇒ 高阶路径对它们返回
 *      `XM_UNSUPPORTED`（不假装支持）。
 *
 *      **R4 不可微点不得用子梯度顶替**：`abs` 在 0、`max/min` 在相等、`sqrt` 在 0 处
 *      直接判**值域外**（`XM_DOMAIN`）⇒ 导数在该点不存在（13 篇 §4.5）。
 *------------------------------------------------------------------------------
 *  依赖:   autodiff/registry、core/status、special（族级算子的双精度入口）
 *  导出:   xm::ad（内部 C++ 面；不承诺 ABI）
 *  不变量: ① 值与偏导只由本文件的泛型函数给出（唯一公式源）；
 *          ② 失败时调用方不得使用未写入的值
 *  线程:   immutable（全部为纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L9-T1：L9 自动微分层）
 *      2026-10-24  rev2  **L7 常量入口签名变更的调用点适配**（28 篇 D-84：
 *                      `XmSpecial_ConstPi` 增必填 `XmErrBound* err` 出参）⇒
 *                      `TwoOverSqrtPi()` 补一个局部 `XmErrBound` 并传入
 *                      （**数值行为不变**：该处只取 `value`，误差界不被使用）
 *============================================================================*/
#ifndef XMATH_AUTODIFF_INTERNAL_OPS_H
#define XMATH_AUTODIFF_INTERNAL_OPS_H

#include "Autodiff/Internal/Taylor.h"

#include "XMath/Autodiff/Registry.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/Bessel.h"
#include "XMath/Special/Constants.h"
#include "XMath/Special/Elementary.h"
#include "XMath/Special/Elliptic.h"
#include "XMath/Special/ErrorFunction.h"
#include "XMath/Special/Gamma.h"
#include "XMath/Special/Hypergeometric.h"
#include "XMath/Special/Zeta.h"

#include <cmath>
#include <cstdint>
#include <type_traits>

namespace xm {
namespace ad {

/// 取 Jet 的内层标量类型（double / float ⇒ 自身）
template <class T>
struct Inner {
    using Type = T;
};

template <class T>
struct IsJet {
    static constexpr bool value = false;
};

template <class D>
struct Jet {
    D v{}; ///< 值
    D d{}; ///< 切向量
};

template <class D>
struct Inner<Jet<D>> {
    using Type = D;
};

template <class D>
struct IsJet<Jet<D>> {
    static constexpr bool value = true;
};

/*
 * 常量助手：标量档给出标量常量，Jet 档给出「值 = 常量、切向量 = 0」的对偶数。
 *
 * 为什么用 if constexpr 而不是函数模板特化：C++ 不允许函数模板的**偏特化**
 * （只允许全特化）⇒ `template <class D> Jet<D> ConstZero<Jet<D>>()` 是**非法构造**
 * （GCC：non-class, non-variable partial specialization is not allowed）。
 * if constexpr 是唯一既能按类型分派、又只实例化一次的写法。
 */
template <class T>
inline T ConstZero()
{
    if constexpr (IsJet<T>::value) {
        using S = typename Inner<T>::Type;
        return T{ConstZero<S>(), ConstZero<S>()};
    } else if constexpr (IsTaylor<T>::value) {
        T r{};
        r.c[0] = static_cast<typename T::Scalar>(0);
        return r;
    } else {
        return static_cast<T>(0);
    }
}

template <class T>
inline T ConstOne()
{
    if constexpr (IsJet<T>::value) {
        using S = typename Inner<T>::Type;
        return T{ConstOne<S>(), ConstZero<S>()};
    } else if constexpr (IsTaylor<T>::value) {
        T r{};
        r.c[0] = static_cast<typename T::Scalar>(1);
        return r;
    } else {
        return static_cast<T>(1);
    }
}

template <class T>
inline T ConstTwo()
{
    if constexpr (IsJet<T>::value) {
        using S = typename Inner<T>::Type;
        return T{ConstTwo<S>(), ConstZero<S>()};
    } else if constexpr (IsTaylor<T>::value) {
        T r{};
        r.c[0] = static_cast<typename T::Scalar>(2);
        return r;
    } else {
        return static_cast<T>(2);
    }
}

/* ── Jet 代数 ───────────────────────────────────────────────────────────── */

template <class D>
Jet<D> operator+(const Jet<D>& a, const Jet<D>& b)
{
    return Jet<D>{a.v + b.v, a.d + b.d};
}

template <class D>
Jet<D> operator-(const Jet<D>& a, const Jet<D>& b)
{
    return Jet<D>{a.v - b.v, a.d - b.d};
}

template <class D>
Jet<D> operator-(const Jet<D>& a, const D& s)
{
    return Jet<D>{a.v - s, a.d - ConstZero<D>()};
}

template <class D>
Jet<D> operator*(const Jet<D>& a, const Jet<D>& b)
{
    return Jet<D>{a.v * b.v, a.v * b.d + a.d * b.v};
}

template <class D>
Jet<D> operator/(const Jet<D>& a, const Jet<D>& b)
{
    const D inv = ConstOne<D>() / b.v;
    return Jet<D>{a.v * inv, (a.d - a.v * b.d * inv) * inv};
}

template <class D>
Jet<D> operator-(const Jet<D>& a)
{
    return Jet<D>{-a.v, -a.d};
}

template <class D>
Jet<D> operator*(const D& s, const Jet<D>& a)
{
    return Jet<D>{s * a.v, s * a.d};
}

template <class D>
Jet<D> operator*(const Jet<D>& a, const D& s)
{
    return Jet<D>{a.v * s, a.d * s};
}

/*
 * 标量在左的对偶数运算。
 *
 * 为什么必须有：asin / acos 的导数含 `1 - x^2`、atan 的导数含 `1 + x^2`，其中
 * 常数 1 在**左**、对偶数在右 ⇒ 没有 operator-(D, Jet<D>) / operator+(D, Jet<D>)
 * 就**编译不过**（前一位留下的缺口）。
 */
template <class D>
Jet<D> operator-(const D& s, const Jet<D>& a)
{
    return Jet<D>{s - a.v, -a.d};
}

template <class D>
Jet<D> operator+(const D& s, const Jet<D>& a)
{
    return Jet<D>{s + a.v, a.d};
}

/* 标量除以对偶数（asin / acos / atan 的导数形态 `x.d / SqrtS(...)` 需要） */
template <class D>
Jet<D> operator/(const D& s, const Jet<D>& a)
{
    return Jet<D>{s / a.v, -a.d / (a.v * a.v)};
}

/* ── 泛型标量函数：对 double / float 用标准库，对 Jet 用链式法则 ─────────── */

/// 取标量的**值**部分（Jet 取其内层值；分支判定只看原值）
template <class T>
double ValueOf(const T& x);

template <class T> T SinS(const T& x);
template <class T> T CosS(const T& x);
template <class T> T TanS(const T& x);
template <class T> T ExpS(const T& x);
template <class T> T LogS(const T& x);
template <class T> T SqrtS(const T& x);
template <class T> T SinhS(const T& x);
template <class T> T CoshS(const T& x);
template <class T> T TanhS(const T& x);
template <class T> T AsinS(const T& x);
template <class T> T AcosS(const T& x);
template <class T> T AtanS(const T& x);
template <class T> T AbsS(const T& x);
template <class T> T PowS(const T& a, const T& b);

template <class T>
T SinS(const T& x)
{
    if constexpr (std::is_same_v<T, double>) {
        return std::sin(x);
    } else if constexpr (std::is_same_v<T, float>) {
        return std::sin(x);
    } else if constexpr (IsTaylor<T>::value) {
        return TaylorSin(x);
    } else {
        return T{SinS(x.v), CosS(x.v) * x.d};
    }
}

template <class T>
T CosS(const T& x)
{
    if constexpr (std::is_same_v<T, double>) {
        return std::cos(x);
    } else if constexpr (std::is_same_v<T, float>) {
        return std::cos(x);
    } else if constexpr (IsTaylor<T>::value) {
        return TaylorCos(x);
    } else {
        return T{CosS(x.v), -SinS(x.v) * x.d};
    }
}

template <class T>
T TanS(const T& x)
{
    if constexpr (std::is_same_v<T, double>) {
        return std::tan(x);
    } else if constexpr (std::is_same_v<T, float>) {
        return std::tan(x);
    } else if constexpr (IsTaylor<T>::value) {
        return TaylorTan(x);
    } else {
        return T{TanS(x.v), CosS(x.v) * CosS(x.v) * x.d};
    }
}

template <class T>
T ExpS(const T& x)
{
    if constexpr (std::is_same_v<T, double>) {
        return std::exp(x);
    } else if constexpr (std::is_same_v<T, float>) {
        return std::exp(x);
    } else if constexpr (IsTaylor<T>::value) {
        return TaylorExp(x);
    } else {
        return T{ExpS(x.v), ExpS(x.v) * x.d};
    }
}

template <class T>
T LogS(const T& x)
{
    if constexpr (std::is_same_v<T, double>) {
        return std::log(x);
    } else if constexpr (std::is_same_v<T, float>) {
        return std::log(x);
    } else if constexpr (IsTaylor<T>::value) {
        return TaylorLog(x);
    } else {
        return T{LogS(x.v), x.d / x.v};
    }
}

template <class T>
T SqrtS(const T& x)
{
    if constexpr (std::is_same_v<T, double>) {
        return std::sqrt(x);
    } else if constexpr (std::is_same_v<T, float>) {
        return std::sqrt(x);
    } else if constexpr (IsTaylor<T>::value) {
        return TaylorSqrt(x);
    } else {
        using X = typename Inner<T>::Type;
        return T{SqrtS(x.v), x.d / (ConstTwo<X>() * SqrtS(x.v))};
    }
}

template <class T>
T SinhS(const T& x)
{
    if constexpr (std::is_same_v<T, double>) {
        return std::sinh(x);
    } else if constexpr (std::is_same_v<T, float>) {
        return std::sinh(x);
    } else if constexpr (IsTaylor<T>::value) {
        return TaylorSinh(x);
    } else {
        return T{SinhS(x.v), CoshS(x.v) * x.d};
    }
}

template <class T>
T CoshS(const T& x)
{
    if constexpr (std::is_same_v<T, double>) {
        return std::cosh(x);
    } else if constexpr (std::is_same_v<T, float>) {
        return std::cosh(x);
    } else if constexpr (IsTaylor<T>::value) {
        return TaylorCosh(x);
    } else {
        return T{CoshS(x.v), SinhS(x.v) * x.d};
    }
}

template <class T>
T TanhS(const T& x)
{
    if constexpr (std::is_same_v<T, double>) {
        return std::tanh(x);
    } else if constexpr (std::is_same_v<T, float>) {
        return std::tanh(x);
    } else if constexpr (IsTaylor<T>::value) {
        return TaylorTanh(x);
    } else {
        return T{TanhS(x.v), x.d / (CoshS(x.v) * CoshS(x.v))};
    }
}

template <class T>
T AsinS(const T& x)
{
    if constexpr (std::is_same_v<T, double>) {
        return std::asin(x);
    } else if constexpr (std::is_same_v<T, float>) {
        return std::asin(x);
    } else if constexpr (IsTaylor<T>::value) {
        return TaylorAsin(x);
    } else {
        using X = typename Inner<T>::Type;
        /*
         * 切向量取**值层**（x.v）而非对偶数层（x）：asin 的一阶导是
         * `x.d / sqrt(1 - x.v^2)` —— 分母只吃**值**。
         * 前一位写成 `x * x` ⇒ 结果类型成了 Jet ⇒ 无法填进 T 的 X 型成员
         * （编译期报 "cannot convert Jet<double> to double"）。
         */
        return T{AsinS(x.v), x.d / SqrtS(ConstOne<X>() - x.v * x.v)};
    }
}

template <class T>
T AcosS(const T& x)
{
    if constexpr (std::is_same_v<T, double>) {
        return std::acos(x);
    } else if constexpr (std::is_same_v<T, float>) {
        return std::acos(x);
    } else if constexpr (IsTaylor<T>::value) {
        return TaylorAcos(x);
    } else {
        using X = typename Inner<T>::Type;
        return T{AcosS(x.v), -(x.d / SqrtS(ConstOne<X>() - x.v * x.v))};
    }
}

template <class T>
T AtanS(const T& x)
{
    if constexpr (std::is_same_v<T, double>) {
        return std::atan(x);
    } else if constexpr (std::is_same_v<T, float>) {
        return std::atan(x);
    } else if constexpr (IsTaylor<T>::value) {
        return TaylorAtan(x);
    } else {
        using X = typename Inner<T>::Type;
        return T{AtanS(x.v), x.d / (ConstOne<X>() + x.v * x.v)};
    }
}

template <class T>
T AbsS(const T& x)
{
    if constexpr (std::is_same_v<T, double>) {
        return std::fabs(x);
    } else if constexpr (std::is_same_v<T, float>) {
        return std::fabs(x);
    } else if constexpr (IsTaylor<T>::value) {
        return TaylorAbs(x);
    } else {
        return T{AbsS(x.v), (ValueOf(x.v) > 0.0) ? x.d : -x.d};
    }
}

template <class T>
T PowS(const T& a, const T& b)
{
    if constexpr (std::is_same_v<T, double>) {
        return std::pow(a, b);
    } else if constexpr (std::is_same_v<T, float>) {
        return std::pow(a, b);
    } else if constexpr (IsTaylor<T>::value) {
        return TaylorPow(a, b);
    } else {
        /*
         * 一阶对偶数的链式法则：d(a^b) = (b*a^(b-1))*da + (a^b*ln a)*db。
         *
         * 关键：**两个偏导系数取"值层"（类型 X），不取 Jet**。
         * 前一位把系数写成 `const T da{..., ConstZero<X>()}`（Jet 且切向量恒 0），
         * 于是乘积 `da * a.d` 走 operator*(Jet<D>, D) ⇒ 切向量分量 = da.d*a.d = 0
         * ⇒ **a^b 的切向量恒为 0**（前向模式对幂函数完全失效）。
         * 正确写法：系数取 X（值层），切向量的全部贡献由 a.d / b.d 承担。
         */
        using X = typename Inner<T>::Type;
        const X av = a.v;
        const X bv = b.v;
        const X pw = PowS(av, bv);                             // a^b 的值
        const X av1 = PowS(av, bv - ConstOne<X>());            // a^(b-1)
        const X da = bv * av1;                                 // df/da 的值
        const X db = pw * LogS(av);                            // df/db 的值
        return T{pw, da * a.d + db * b.d};
    }
}

/// 取标量的**值**部分（Jet 取其内层值；分支判定只看原值）
template <class T>
double ValueOf(const T& x)
{
    if constexpr (std::is_same_v<T, double>) {
        return x;
    } else if constexpr (std::is_same_v<T, float>) {
        return static_cast<double>(x);
    } else if constexpr (IsTaylor<T>::value) {
        return x.c[0];
    } else {
        return ValueOf(x.v);
    }
}

/* ── 族级算子的 L7 入口（双精度；f32 档降精度后使用） ───────────────────── */

/// 2 / sqrt(pi)：由 L7 的常量表给出（单一实现点，24 篇 §3.2）
/// @note D-84：L7 的常量入口带**必填** `XmErrBound* err` 出参 ⇒ 此处补一个局部
///       误差界并传入；该函数只取 `value`（π 的 f64 视图），**数值行为不变**。
inline double TwoOverSqrtPi()
{
    XmMathConst c{};
    c.structSize = sizeof(XmMathConst);
    XmErrBound err{};
    if (!XM_SUCCEEDED(XmSpecial_ConstPi(&c, &err))) {
        return 0.0;
    }
    return 2.0 / std::sqrt(c.value);
}

/* ───────────────────────────────────────────────────────────────────────────
 * 算子的值与偏导（**唯一公式源**）
 *
 * 约定：
 *   · 一元算子：argc = 1，偏导写在 partials[0]。
 *   · 二元算子：argc = 2，偏导写在 partials[0] / partials[1]。
 *   · 变元算子（SUM）：argc = n，偏导 partials[i] = 1。
 *   · 族级算子（BESSEL / HYPER / ELLIP）：**被微变量恒为最后一个入参**；
 *     其余入参是族参数（偏导为 0）。
 *   · POW 的定义域取 a > 0（实指数）；a <= 0 ⇒ XM_DOMAIN。
 *   · 族选择子（BESSEL / HYPER / ELLIP 的第 0 个入参）是整数编码的 double。
 * ──────────────────────────────────────────────────────────────────────── */

/// 算子所需的入参元数（-1 = 变元；族级算子返回其元数区间）
template <class T>
XmStatus OpArity(XmAdOp op, int32_t* argcMin, int32_t* argcMax);

/// 算子的**值**
template <class T>
XmStatus OpValue(XmAdOp op, int32_t argc, const T* args, T* value);

/// 算子的**偏导**（partials 长度 = argc；族级算子仅最后一个分量非零）
template <class T>
XmStatus OpPartials(XmAdOp op, int32_t argc, const T* args, T* partials);

} /* namespace ad */
} /* namespace xm */

/*
 * 实现段随本头一并可见（模板实现必须在实例化点可见）。
 * 包含顺序自洽：OpsImpl.h 也 include 本头 ⇒ 双向包含由两枚 include guard 化解
 * （谁先被包含都成立，不会递归展开）。
 */
#include "Autodiff/Internal/OpsImpl.h"

#endif /* XMATH_AUTODIFF_INTERNAL_OPS_H */
