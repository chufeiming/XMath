/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   OpsImpl.h
 *  模块:   autodiff（L9 自动微分） / internal（内建算子实现·模板实现）
 *  职责:   算子的值与偏导的**模板实现**（OpValue / OpPartials / OpArity）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本文件是 Ops.h 的实现段（模板 ⇒ 必须随头可见）**：它把"算子 → 值 / 偏导"
 *      的映射写成**唯一一份**，由 Ops.h 末尾包含。注册表的 f64 / f32 规则、方向导数、
 *      反向规则与高阶路径全部实例化自这里 ⇒ 不存在第二份公式副本。
 *
 *      **R2 族级算子统一走双精度入口**：L7 的贝塞尔 / 超几何 / 椭圆三族没有 f32 入口
 *      ⇒ 族级算子的**值与偏导**都在 f64 上求值再降到当前精度档（**精度档只约束 AD
 *      的中间量**，13 篇 §2.1）。这样"族级值"在两档上**逐位相同**，档位差异只体现在
 *      AD 的中间运算上。
 *
 *      **R3 定义域与不可微点是两件事**：值不存在（log 的非正参数、sqrt 的负参数）
 *      ⇒ 值与偏导都判 `XM_DOMAIN`；值存在但导数不存在（`abs(0)`、`max(0,0)`、
 *      `sqrt(0)`）⇒ **只有偏导**判 `XM_DOMAIN`（13 篇 §4.5：不得用子梯度顶替）。
 *------------------------------------------------------------------------------
 *  依赖:   autodiff/internal/ops、special（族级算子的双精度入口）
 *  导出:   xm::ad（内部 C++ 面；不承诺 ABI）
 *  不变量: ① 值与偏导的公式只此一份；
 *          ② 失败时不得使用未写入的值
 *  线程:   immutable（全部为纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L9-T1：L9 自动微分层）
 *      2026-10-25  rev2  **椭圆第三类 Pi 对特征 n 的偏导改为诚实失败**：删除旧式
 *                       dPi/dn = (E+(m-n)K)/(n-m)^2（与数值微分参照偏 2.6~22 倍 ⇒
 *                       是错值）；完全 Pi 的该偏导在 {K,E,Pi} 基下不可约、无可证闭式
 *                       ⇒ 显式返回 XM_UNSUPPORTED（不写出参）。**值路径不变**；
 *                       公共面零变更（ABI 不漂移）。详见 13 篇 §7.13。
 *============================================================================*/
#ifndef XMATH_AUTODIFF_INTERNAL_OPSIMPL_H
#define XMATH_AUTODIFF_INTERNAL_OPSIMPL_H

#include "Autodiff/Internal/Ops.h"

namespace xm {
namespace ad {
namespace detail {

/// 族级算子的入参元数上界（L7 族入口的实参上限：ELLIP 3 / BESSEL 3 / HYPER 6）
constexpr int32_t kFamilyMaxArgs = 6;

/// 族选择子是否是合法整数编码
inline bool KindOk(double kind)
{
    return (kind == std::floor(kind)) && (kind >= 0.0) && (kind <= 8.0);
}

/// 族级算子的**值**（双精度入口；L7 的族入口都是双精度）
inline XmStatus FamilyValueD(XmAdOp op, int32_t argc, const double* args, double* value)
{
    XmErrBound err{};
    switch (op) {
    case XM_AD_OP_ERF:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        return XmSpecial_Erf(args[0], value, &err);
    case XM_AD_OP_GAMMA:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        return XmSpecial_Gamma(args[0], value, &err);
    case XM_AD_OP_LGAMMA:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        return XmSpecial_LGamma(args[0], value, &err);
    case XM_AD_OP_ZETA:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        return XmSpecial_Zeta(args[0], value, &err);
    case XM_AD_OP_BESSEL: {
        if (argc != 3) {
            return XM_BAD_PARAM;
        }
        if (!KindOk(args[0])) {
            return XM_BAD_PARAM;
        }
        const int kind = static_cast<int>(args[0]);
        const double nu = args[1];
        const double x = args[2];
        switch (kind) {
        case 0:
            return XmSpecial_BesselJ(nu, x, value, &err);
        case 1:
            return XmSpecial_BesselI(nu, x, value, &err);
        case 2:
            return XmSpecial_BesselK(nu, x, value, &err);
        case 3:
            return XmSpecial_BesselY(nu, x, value, &err);
        default:
            return XM_BAD_PARAM;
        }
    }
    case XM_AD_OP_HYPER: {
        if ((argc < 4) || (argc > 6)) {
            return XM_BAD_PARAM;
        }
        if (!KindOk(args[0])) {
            return XM_BAD_PARAM;
        }
        const int kind = static_cast<int>(args[0]);
        switch (kind) {
        case 0:
            return XmSpecial_Hyp1F1(args[1], args[2], args[3], value, &err);
        case 1:
            return XmSpecial_Hyp2F1(args[1], args[2], args[3], args[4], value, &err);
        case 2:
            return XmSpecial_Hyp2F2(args[1], args[2], args[3], args[4], args[5], value, &err);
        default:
            return XM_BAD_PARAM;
        }
    }
    case XM_AD_OP_ELLIP: {
        if ((argc < 2) || (argc > 3)) {
            return XM_BAD_PARAM;
        }
        if (!KindOk(args[0])) {
            return XM_BAD_PARAM;
        }
        const int kind = static_cast<int>(args[0]);
        switch (kind) {
        case 0:
            return XmSpecial_EllipticK(args[1], value, &err);
        case 1:
            return XmSpecial_EllipticE(args[1], value, &err);
        case 2:
            if (argc != 3) {
                return XM_BAD_PARAM;
            }
            /* 入参约定：kind, m, n ⇒ 被微变量恒为最后一个入参（n） */
            return XmSpecial_EllipticPi(args[2], args[1], value, &err);
        default:
            return XM_BAD_PARAM;
        }
    }
    default:
        return XM_UNSUPPORTED;
    }
}

/// 族级算子的**偏导**（双精度入口；被微变量恒为最后一个入参）
inline XmStatus FamilyPartialsD(XmAdOp op, int32_t argc, const double* args, double* partials)
{
    XmErrBound err{};
    switch (op) {
    case XM_AD_OP_ERF: {
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        /* d/dx erf(x) = 2/sqrt(pi) * exp(-x^2) */
        partials[0] = TwoOverSqrtPi() * std::exp(-args[0] * args[0]);
        return XM_OK;
    }
    case XM_AD_OP_GAMMA:
    case XM_AD_OP_LGAMMA:
    case XM_AD_OP_ZETA:
        /* Γ' = Γ·ψ、ψ = d/dx log Γ、ζ' 无闭式：均需 L7 的 digamma / zeta' 入口
         * （当前构型缺失 ⇒ 如实判不支持，**不得**用数值差分顶替） */
        return XM_UNSUPPORTED;
    case XM_AD_OP_BESSEL: {
        if (argc != 3) {
            return XM_BAD_PARAM;
        }
        if (!KindOk(args[0])) {
            return XM_BAD_PARAM;
        }
        const int kind = static_cast<int>(args[0]);
        const double nu = args[1];
        const double x = args[2];
        double lo = 0.0;
        double hi = 0.0;
        XmStatus st = XM_OK;
        switch (kind) {
        case 0:
            st = XmSpecial_BesselJ(nu - 1.0, x, &lo, &err);
            if (XM_SUCCEEDED(st)) {
                st = XmSpecial_BesselJ(nu + 1.0, x, &hi, &err);
            }
            if (XM_SUCCEEDED(st)) {
                partials[2] = 0.5 * (lo - hi);
            }
            break;
        case 1:
            st = XmSpecial_BesselI(nu - 1.0, x, &lo, &err);
            if (XM_SUCCEEDED(st)) {
                st = XmSpecial_BesselI(nu + 1.0, x, &hi, &err);
            }
            if (XM_SUCCEEDED(st)) {
                partials[2] = 0.5 * (lo + hi);
            }
            break;
        case 2:
            st = XmSpecial_BesselK(nu - 1.0, x, &lo, &err);
            if (XM_SUCCEEDED(st)) {
                st = XmSpecial_BesselK(nu + 1.0, x, &hi, &err);
            }
            if (XM_SUCCEEDED(st)) {
                partials[2] = -0.5 * (lo + hi);
            }
            break;
        case 3:
            st = XmSpecial_BesselY(nu - 1.0, x, &lo, &err);
            if (XM_SUCCEEDED(st)) {
                st = XmSpecial_BesselY(nu + 1.0, x, &hi, &err);
            }
            if (XM_SUCCEEDED(st)) {
                partials[2] = 0.5 * (lo - hi);
            }
            break;
        default:
            return XM_BAD_PARAM;
        }
        partials[0] = 0.0;
        partials[1] = 0.0;
        return st;
    }
    case XM_AD_OP_HYPER: {
        if ((argc < 4) || (argc > 6)) {
            return XM_BAD_PARAM;
        }
        if (!KindOk(args[0])) {
            return XM_BAD_PARAM;
        }
        const int kind = static_cast<int>(args[0]);
        double d = 0.0;
        XmStatus st = XM_OK;
        switch (kind) {
        case 0:
            /* d/dx 1F1(a,b;x) = (a/b) * 1F1(a+1,b+1;x) */
            st = XmSpecial_Hyp1F1(args[1] + 1.0, args[2] + 1.0, args[3], &d, &err);
            if (XM_SUCCEEDED(st)) {
                d *= args[1] / args[2];
            }
            break;
        case 1:
            /* d/dx 2F1(a,b,c;x) = (a*b/c) * 2F1(a+1,b+1,c+1;x) */
            st = XmSpecial_Hyp2F1(args[1] + 1.0, args[2] + 1.0, args[3] + 1.0, args[4], &d, &err);
            if (XM_SUCCEEDED(st)) {
                d *= (args[1] * args[2]) / args[3];
            }
            break;
        case 2:
            /* d/dx 2F2(a,b,c,d;x) = (a*b/(c*d)) * 2F2(a+1,b+1,c+1,d+1;x) */
            st = XmSpecial_Hyp2F2(args[1] + 1.0, args[2] + 1.0, args[3] + 1.0, args[4] + 1.0, args[5], &d,
                                  &err);
            if (XM_SUCCEEDED(st)) {
                d *= (args[1] * args[2]) / (args[3] * args[4]);
            }
            break;
        default:
            return XM_BAD_PARAM;
        }
        for (int32_t i = 0; i < argc - 1; ++i) {
            partials[i] = 0.0;
        }
        partials[argc - 1] = d;
        return st;
    }
    case XM_AD_OP_ELLIP: {
        if ((argc < 2) || (argc > 3)) {
            return XM_BAD_PARAM;
        }
        if (!KindOk(args[0])) {
            return XM_BAD_PARAM;
        }
        const int kind = static_cast<int>(args[0]);
        if (kind == 2 && (argc != 3)) {
            return XM_BAD_PARAM;
        }
        if (kind == 0) {
            /* dK/dm = E/(2m(1-m)) - K/(2m) */
            double k = 0.0;
            double e = 0.0;
            XmStatus st = XmSpecial_EllipticK(args[1], &k, &err);
            if (XM_SUCCEEDED(st)) {
                st = XmSpecial_EllipticE(args[1], &e, &err);
            }
            if (XM_SUCCEEDED(st)) {
                partials[0] = e / (2.0 * args[1] * (1.0 - args[1])) - k / (2.0 * args[1]);
            }
            return st;
        }
        if (kind == 1) {
            /* dE/dm = (E - K)/(2m) */
            double k = 0.0;
            double e = 0.0;
            XmStatus st = XmSpecial_EllipticK(args[1], &k, &err);
            if (XM_SUCCEEDED(st)) {
                st = XmSpecial_EllipticE(args[1], &e, &err);
            }
            if (XM_SUCCEEDED(st)) {
                partials[0] = (e - k) / (2.0 * args[1]);
            }
            return st;
        }
        /* dPi/dn：**无闭式可证 ⇒ 显式失败**（2026-10-25 rev2：删除已知错误的旧式）
         *
         * 旧实现 (E + (m-n)K) / (n-m)^2 已被对账证伪：与数值微分参照相比偏
         * 5.2 ~ 9.6 倍（3 个断言参考点；另 3 个探索点的区间为 2.6 ~ 22 倍），
         * 13 篇 §7.13 已登记。
         *
         * 为什么给不出闭式：完全 Pi 对特征 n 的偏导
         *     dPi(n,m)/dn = ∫_0^{pi/2} sin^2 t / ((1-n sin^2 t)^2 sqrt(1-m sin^2 t)) dt
         * 的被积函数含**二重极点**；在基 {K, E, Pi} 下做代数化简会多出一个
         * 1/((1-n sin^2 t)^2) 型基元 ⇒ 该偏导不是 {K, E, Pi} 的有理组合。
         * 数值参照进一步显示：该偏导在 n = m 处**解析**（无 1/(n-m) 奇性），
         * 而经典候选式 [nE + (m-n)K - mPi] / [2(n-1)(n-m)] 在 n = m 处有假极点，
         * 且与真值之比落在 0.05 ~ 0.35（不是 1）⇒ 对**完全** Pi 不成立。
         *
         * 契约：宁可显式不支持，也不给一个已知错误的数（13 篇 §4.4 禁止改走
         * 数值差分；22 篇 §3.1：失败不写出参）。**Pi 的值路径不受影响**——值
         * 仍可求出，被诚实地拒绝的只有"对 n 的偏导"这一入口。
         */
        return XM_UNSUPPORTED;
    }
    default:
        return XM_UNSUPPORTED;
    }
}

/// 值的存在域检查（值不存在 ⇒ 值与偏导都判 XM_DOMAIN）
inline XmStatus CheckValueDomain(XmAdOp op, int32_t argc, const double* args)
{
    switch (op) {
    case XM_AD_OP_DIV:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        return (args[1] == 0.0) ? XM_DOMAIN : XM_OK;
    case XM_AD_OP_RECP:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        return (args[0] == 0.0) ? XM_DOMAIN : XM_OK;
    case XM_AD_OP_LOG:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        return (args[0] > 0.0) ? XM_OK : XM_DOMAIN;
    case XM_AD_OP_SQRT:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        return (args[0] >= 0.0) ? XM_OK : XM_DOMAIN;
    case XM_AD_OP_ASIN:
    case XM_AD_OP_ACOS:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        return ((args[0] > -1.0) && (args[0] < 1.0)) ? XM_OK : XM_DOMAIN;
    case XM_AD_OP_POW:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        return (args[0] > 0.0) ? XM_OK : XM_DOMAIN;
    default:
        return XM_OK;
    }
}

/// 导数的存在性检查（值存在但导数不存在 ⇒ 只有偏导判 XM_DOMAIN）
inline XmStatus CheckDiffDomain(XmAdOp op, int32_t argc, const double* args)
{
    switch (op) {
    case XM_AD_OP_ABS:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        return (args[0] != 0.0) ? XM_OK : XM_DOMAIN;
    case XM_AD_OP_MAX:
    case XM_AD_OP_MIN:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        return (args[0] != args[1]) ? XM_OK : XM_DOMAIN;
    case XM_AD_OP_SQRT:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        return (args[0] > 0.0) ? XM_OK : XM_DOMAIN;
    default:
        return XM_OK;
    }
}

} /* namespace detail */

template <class T>
XmStatus OpArity(XmAdOp op, int32_t* argcMin, int32_t* argcMax)
{
    switch (op) {
    case XM_AD_OP_ADD:
    case XM_AD_OP_SUB:
    case XM_AD_OP_MUL:
    case XM_AD_OP_DIV:
    case XM_AD_OP_POW:
    case XM_AD_OP_MAX:
    case XM_AD_OP_MIN:
        *argcMin = 2;
        *argcMax = 2;
        return XM_OK;
    case XM_AD_OP_NEG:
    case XM_AD_OP_RECP:
    case XM_AD_OP_EXP:
    case XM_AD_OP_LOG:
    case XM_AD_OP_SQRT:
    case XM_AD_OP_SIN:
    case XM_AD_OP_COS:
    case XM_AD_OP_TAN:
    case XM_AD_OP_SINH:
    case XM_AD_OP_COSH:
    case XM_AD_OP_TANH:
    case XM_AD_OP_ASIN:
    case XM_AD_OP_ACOS:
    case XM_AD_OP_ATAN:
    case XM_AD_OP_ABS:
    case XM_AD_OP_ERF:
    case XM_AD_OP_GAMMA:
    case XM_AD_OP_LGAMMA:
    case XM_AD_OP_ZETA:
        *argcMin = 1;
        *argcMax = 1;
        return XM_OK;
    case XM_AD_OP_LERP:
        *argcMin = 3;
        *argcMax = 3;
        return XM_OK;
    case XM_AD_OP_SUM:
        *argcMin = 1;
        *argcMax = -1;
        return XM_OK;
    case XM_AD_OP_BESSEL:
        *argcMin = 3;
        *argcMax = 3;
        return XM_OK;
    case XM_AD_OP_HYPER:
        *argcMin = 4;
        *argcMax = 6;
        return XM_OK;
    case XM_AD_OP_ELLIP:
        *argcMin = 2;
        *argcMax = 3;
        return XM_OK;
    case XM_AD_OP_MATMUL:
    case XM_AD_OP_LU:
    case XM_AD_OP_CHOL:
    case XM_AD_OP_SVD:
    case XM_AD_OP_QUAD:
    case XM_AD_OP_ROOT:
    case XM_AD_OP_ODE:
        /* 本构型不支持 ⇒ 元数不约束（求值时判 XM_UNSUPPORTED） */
        *argcMin = 0;
        *argcMax = -1;
        return XM_OK;
    default:
        return XM_BAD_PARAM;
    }
}

template <class T>
XmStatus OpValue(XmAdOp op, int32_t argc, const T* args, T* value)
{
    switch (op) {
    case XM_AD_OP_ADD:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        *value = args[0] + args[1];
        return XM_OK;
    case XM_AD_OP_SUB:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        *value = args[0] - args[1];
        return XM_OK;
    case XM_AD_OP_MUL:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        *value = args[0] * args[1];
        return XM_OK;
    case XM_AD_OP_DIV:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double b = ValueOf(args[1]);
            const double d[2] = {a, b};
            const XmStatus st = detail::CheckValueDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            *value = args[0] / args[1];
        }
        return XM_OK;
    case XM_AD_OP_NEG:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        *value = -args[0];
        return XM_OK;
    case XM_AD_OP_RECP:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double d[1] = {a};
            const XmStatus st = detail::CheckValueDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            *value = ConstOne<T>() / args[0];
        }
        return XM_OK;
    case XM_AD_OP_POW:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double d[1] = {a};
            const XmStatus st = detail::CheckValueDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            *value = PowS(args[0], args[1]);
        }
        return XM_OK;
    case XM_AD_OP_EXP:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        *value = ExpS(args[0]);
        return XM_OK;
    case XM_AD_OP_LOG:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double d[1] = {a};
            const XmStatus st = detail::CheckValueDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            *value = LogS(args[0]);
        }
        return XM_OK;
    case XM_AD_OP_SQRT:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double d[1] = {a};
            const XmStatus st = detail::CheckValueDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            *value = SqrtS(args[0]);
        }
        return XM_OK;
    case XM_AD_OP_SIN:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        *value = SinS(args[0]);
        return XM_OK;
    case XM_AD_OP_COS:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        *value = CosS(args[0]);
        return XM_OK;
    case XM_AD_OP_TAN:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        *value = TanS(args[0]);
        return XM_OK;
    case XM_AD_OP_SINH:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        *value = SinhS(args[0]);
        return XM_OK;
    case XM_AD_OP_COSH:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        *value = CoshS(args[0]);
        return XM_OK;
    case XM_AD_OP_TANH:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        *value = TanhS(args[0]);
        return XM_OK;
    case XM_AD_OP_ASIN:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double d[1] = {a};
            const XmStatus st = detail::CheckValueDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            *value = AsinS(args[0]);
        }
        return XM_OK;
    case XM_AD_OP_ACOS:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double d[1] = {a};
            const XmStatus st = detail::CheckValueDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            *value = AcosS(args[0]);
        }
        return XM_OK;
    case XM_AD_OP_ATAN:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        *value = AtanS(args[0]);
        return XM_OK;
    case XM_AD_OP_ABS:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        *value = AbsS(args[0]);
        return XM_OK;
    case XM_AD_OP_MAX:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        *value = (ValueOf(args[0]) >= ValueOf(args[1])) ? args[0] : args[1];
        return XM_OK;
    case XM_AD_OP_MIN:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        *value = (ValueOf(args[0]) <= ValueOf(args[1])) ? args[0] : args[1];
        return XM_OK;
    case XM_AD_OP_LERP:
        if (argc != 3) {
            return XM_BAD_PARAM;
        }
        *value = args[0] + args[2] * (args[1] - args[0]);
        return XM_OK;
    case XM_AD_OP_SUM: {
        if (argc < 1) {
            return XM_BAD_PARAM;
        }
        T acc = args[0];
        for (int32_t i = 1; i < argc; ++i) {
            acc = acc + args[i];
        }
        *value = acc;
        return XM_OK;
    }
    case XM_AD_OP_ERF:
    case XM_AD_OP_GAMMA:
    case XM_AD_OP_LGAMMA:
    case XM_AD_OP_ZETA:
    case XM_AD_OP_BESSEL:
    case XM_AD_OP_HYPER:
    case XM_AD_OP_ELLIP: {
        if constexpr (std::is_same_v<T, double>) {
            return detail::FamilyValueD(op, argc, args, value);
        } else if constexpr (std::is_same_v<T, float>) {
            /*
             * f32 档：L7 的族入口**只有双精度** ⇒ 入参升到双精度、算完再降回 f32
             * （**精度档只约束 AD 的中间量**，13 篇 §2.1）。
             * ⚠ 前一位用 `reinterpret_cast<const double*>(args)` 把 float 数组当
             *   double 数组读 ⇒ 读到的根本不是入参（越界 + 严格别名式未定义）。
             *   正确做法是**逐元素转换**。
             */
            double dbuf[detail::kFamilyMaxArgs];
            if (argc > detail::kFamilyMaxArgs) {
                return XM_BAD_PARAM;
            }
            for (int32_t i = 0; i < argc; ++i) {
                dbuf[i] = static_cast<double>(args[i]);
            }
            double tmp = 0.0;
            const XmStatus st = detail::FamilyValueD(op, argc, dbuf, &tmp);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            *value = static_cast<float>(tmp);
            return XM_OK;
        } else {
            /* 族级算子无对偶数实例化 ⇒ 高阶路径判不支持（不假装支持） */
            return XM_UNSUPPORTED;
        }
    }
    default:
        return XM_UNSUPPORTED;
    }
}

template <class T>
XmStatus OpPartials(XmAdOp op, int32_t argc, const T* args, T* partials)
{
    switch (op) {
    case XM_AD_OP_ADD:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        partials[0] = ConstOne<T>();
        partials[1] = ConstOne<T>();
        return XM_OK;
    case XM_AD_OP_SUB:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        partials[0] = ConstOne<T>();
        partials[1] = -ConstOne<T>();
        return XM_OK;
    case XM_AD_OP_MUL:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        partials[0] = args[1];
        partials[1] = args[0];
        return XM_OK;
    case XM_AD_OP_DIV:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double b = ValueOf(args[1]);
            const double d[2] = {a, b};
            const XmStatus st = detail::CheckValueDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            partials[0] = ConstOne<T>() / args[1];
            partials[1] = -args[0] / (args[1] * args[1]);
        }
        return XM_OK;
    case XM_AD_OP_NEG:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        partials[0] = -ConstOne<T>();
        return XM_OK;
    case XM_AD_OP_RECP:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double d[1] = {a};
            const XmStatus st = detail::CheckValueDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            partials[0] = -ConstOne<T>() / (args[0] * args[0]);
        }
        return XM_OK;
    case XM_AD_OP_POW:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double d[1] = {a};
            const XmStatus st = detail::CheckValueDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            const T value = PowS(args[0], args[1]);
            partials[0] = args[1] * PowS(args[0], args[1] - ConstOne<T>());
            partials[1] = value * LogS(args[0]);
        }
        return XM_OK;
    case XM_AD_OP_EXP:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        partials[0] = ExpS(args[0]);
        return XM_OK;
    case XM_AD_OP_LOG:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double d[1] = {a};
            const XmStatus st = detail::CheckValueDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            partials[0] = ConstOne<T>() / args[0];
        }
        return XM_OK;
    case XM_AD_OP_SQRT:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double d[1] = {a};
            const XmStatus st = detail::CheckDiffDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            partials[0] = ConstOne<T>() / (ConstTwo<T>() * SqrtS(args[0]));
        }
        return XM_OK;
    case XM_AD_OP_SIN:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        partials[0] = CosS(args[0]);
        return XM_OK;
    case XM_AD_OP_COS:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        partials[0] = -SinS(args[0]);
        return XM_OK;
    case XM_AD_OP_TAN:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        partials[0] = ConstOne<T>() / (CosS(args[0]) * CosS(args[0]));
        return XM_OK;
    case XM_AD_OP_SINH:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        partials[0] = CoshS(args[0]);
        return XM_OK;
    case XM_AD_OP_COSH:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        partials[0] = SinhS(args[0]);
        return XM_OK;
    case XM_AD_OP_TANH:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        partials[0] = ConstOne<T>() / (CoshS(args[0]) * CoshS(args[0]));
        return XM_OK;
    case XM_AD_OP_ASIN:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double d[1] = {a};
            const XmStatus st = detail::CheckValueDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            partials[0] = ConstOne<T>() / SqrtS(ConstOne<T>() - args[0] * args[0]);
        }
        return XM_OK;
    case XM_AD_OP_ACOS:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double d[1] = {a};
            const XmStatus st = detail::CheckValueDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            partials[0] = -ConstOne<T>() / SqrtS(ConstOne<T>() - args[0] * args[0]);
        }
        return XM_OK;
    case XM_AD_OP_ATAN:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        partials[0] = ConstOne<T>() / (ConstOne<T>() + args[0] * args[0]);
        return XM_OK;
    case XM_AD_OP_ABS:
        if (argc != 1) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double d[1] = {a};
            const XmStatus st = detail::CheckDiffDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            partials[0] = (a > 0.0) ? ConstOne<T>() : -ConstOne<T>();
        }
        return XM_OK;
    case XM_AD_OP_MAX:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double b = ValueOf(args[1]);
            const double d[2] = {a, b};
            const XmStatus st = detail::CheckDiffDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            partials[0] = (a >= b) ? ConstOne<T>() : ConstZero<T>();
            partials[1] = (a >= b) ? ConstZero<T>() : ConstOne<T>();
        }
        return XM_OK;
    case XM_AD_OP_MIN:
        if (argc != 2) {
            return XM_BAD_PARAM;
        }
        {
            const double a = ValueOf(args[0]);
            const double b = ValueOf(args[1]);
            const double d[2] = {a, b};
            const XmStatus st = detail::CheckDiffDomain(op, argc, d);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            partials[0] = (a <= b) ? ConstOne<T>() : ConstZero<T>();
            partials[1] = (a <= b) ? ConstZero<T>() : ConstOne<T>();
        }
        return XM_OK;
    case XM_AD_OP_LERP:
        if (argc != 3) {
            return XM_BAD_PARAM;
        }
        partials[0] = ConstOne<T>() - args[2];
        partials[1] = args[2];
        partials[2] = args[1] - args[0];
        return XM_OK;
    case XM_AD_OP_SUM: {
        if (argc < 1) {
            return XM_BAD_PARAM;
        }
        for (int32_t i = 0; i < argc; ++i) {
            partials[i] = ConstOne<T>();
        }
        return XM_OK;
    }
    case XM_AD_OP_ERF:
    case XM_AD_OP_GAMMA:
    case XM_AD_OP_LGAMMA:
    case XM_AD_OP_ZETA:
    case XM_AD_OP_BESSEL:
    case XM_AD_OP_HYPER:
    case XM_AD_OP_ELLIP: {
        if constexpr (std::is_same_v<T, double>) {
            return detail::FamilyPartialsD(op, argc, args, partials);
        } else if constexpr (std::is_same_v<T, float>) {
            /* 同上：逐元素转换（禁 reinterpret_cast 跨类型读数组） */
            double dbuf[detail::kFamilyMaxArgs];
            double pbuf[detail::kFamilyMaxArgs];
            if (argc > detail::kFamilyMaxArgs) {
                return XM_BAD_PARAM;
            }
            for (int32_t i = 0; i < argc; ++i) {
                dbuf[i] = static_cast<double>(args[i]);
                pbuf[i] = 0.0;
            }
            const XmStatus st = detail::FamilyPartialsD(op, argc, dbuf, pbuf);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            for (int32_t i = 0; i < argc; ++i) {
                partials[i] = static_cast<float>(pbuf[i]);
            }
            return XM_OK;
        } else {
            return XM_UNSUPPORTED;
        }
    }
    default:
        return XM_UNSUPPORTED;
    }
}

} /* namespace ad */
} /* namespace xm */

#endif /* XMATH_AUTODIFF_INTERNAL_OPSIMPL_H */
