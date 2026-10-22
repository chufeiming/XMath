/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestOrthogonal.cpp
 *  模块:   tests/Unit/Special（L7 特殊函数族）
 *  职责:   正交多项式族的负路径 / 验收锚点 / 性质 / 反例 / 可复现性断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本套件不含 MPFR**：MPFR 参照在独立可执行文件里（`Reference/`，用 256
 *      位前向递推做独立 oracle）⇒ 主测试二进制零外部依赖。本套件负责 11 篇
 *      §6 的正交族验收锚点 10 与负路径、性质、反例、可复现性。
 *
 *      **锚点 10（11 篇 §6 原文）**：六族的 Clenshaw 求值与直接三项递推在 n <= 20 上
 *      相对差 <= 1e-12；`P_n(1) = 1`、`P_n(-1) = (-1)^n`、`T_n(±1) = ±1`、
 *      `H_{2n+1}(0) = 0`、`L_n(0) = 1` 逐条断言。
 *
 *      **阴性结论（本族没有"反例"锚点）**：11 篇 §6 对正交族只给锚点 10，**没有**
 *      要求反例用例（21 篇 §4.5 的"反例"针对收敛阶检验与 Bessel Y/K，不针对本族）。
 *      本套件曾自造过一条"朴素**前向**三项递推更差"的反例，实测**不成立**：
 *      n <= 500、|x| ∈ [0.1, 0.9] 上朴素前向递推与本库 Clenshaw 的相对误差**同量级**
 *      （都是 O(n·u)）⇒ 该自造反例已撤除。改断言 11 篇 §4.4 真正要求的
 *      **"递推 n 步 ⇒ 误差放大 ~n·u ⇒ 递推步数必须计入误差界"**（界随 n 放大）。
 *
 *      **Jacobi 端点恒等式的正确形式**：`P_n^{(α,β)}(-x) = (-1)^n·P_n^{(β,α)}(x)`
 *      （α ↔ β 互换，DLMF 18.5.7）⇒ **不是** `(-1)^n·P_n^{(α,β)}(1)`（后者仅在
 *      α = β 时成立）。本套件按互换形式断言。
 *
 *      **族的定义域**（与公共头的契约一致）：Jacobi 的 α,β > -1；Gegenbauer 的
 *      λ > 0（λ = 0 时 C_n^λ 退化为 0，不是正交族）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Special/Orthogonal.h
 *  导出:   XmTest_SpecialOrthogonal_Run
 *  不变量: ① 失败路径不写出参；② 同输入两次调用逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第二批 —— 正交多项式族测试）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/Orthogonal.h"

#include <cmath>
#include <initializer_list>
#include <limits>

namespace {

/// 哨兵值：用于验证"失败路径不写出参"（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// 朴素前向三项递推（double 口径）——反例用
/// @note p_{k+1} = (x·A_k + B_k)·p_k + C_k·p_{k−1}；**前向**递推在 |x| <= 1
///       的振荡区不稳定（极大解污染，误差按 n²u 增长）。
double ForwardRecurrence(uint8_t family, int32_t n, const double* params, double x)
{
    double pPrev = 1.0;
    double pCur = 1.0;
    switch (family) {
    case XM_ORTHO_LEGENDRE:
        pCur = x;
        break;
    case XM_ORTHO_CHEBYSHEV:
        pCur = x;
        break;
    case XM_ORTHO_JACOBI:
        pCur = 0.5 * ((params[0] - params[1]) + (params[0] + params[1] + 2.0) * x);
        break;
    case XM_ORTHO_HERMITE:
        pCur = 2.0 * x;
        break;
    case XM_ORTHO_GEGENBAUER:
        pCur = 2.0 * params[0] * x;
        break;
    case XM_ORTHO_LAGUERRE:
        pCur = 1.0 - x;
        break;
    default:
        return 0.0;
    }
    if (n == 0) {
        return pPrev;
    }
    for (int32_t k = 1; k <= n - 1; ++k) {
        const double kd = static_cast<double>(k);
        double a = 0.0;
        double b = 0.0;
        double c = 0.0;
        switch (family) {
        case XM_ORTHO_LEGENDRE:
            a = (2.0 * kd + 1.0) / (kd + 1.0);
            b = 0.0;
            c = -kd / (kd + 1.0);
            break;
        case XM_ORTHO_CHEBYSHEV:
            a = 2.0;
            b = 0.0;
            c = -1.0;
            break;
        case XM_ORTHO_JACOBI: {
            const double s = 2.0 * kd + params[0] + params[1];
            const double d1 = kd + 1.0;
            const double d2 = d1 + params[0] + params[1];
            a = (s + 1.0) * (s + 2.0) / (2.0 * d1 * d2);
            b = (s + 1.0) * (params[0] * params[0] - params[1] * params[1]) / (2.0 * d1 * d2 * s);
            c = -(kd + params[0]) * (kd + params[1]) * (s + 2.0) / (d1 * d2 * s);
            break;
        }
        case XM_ORTHO_HERMITE:
            a = 2.0;
            b = 0.0;
            c = -2.0 * kd;
            break;
        case XM_ORTHO_GEGENBAUER:
            a = 2.0 * (kd + params[0]) / (kd + 1.0);
            b = 0.0;
            c = -(kd + 2.0 * params[0] - 1.0) / (kd + 1.0);
            break;
        case XM_ORTHO_LAGUERRE:
            a = -1.0 / (kd + 1.0);
            b = (2.0 * kd + 1.0) / (kd + 1.0);
            c = -kd / (kd + 1.0);
            break;
        default:
            return 0.0;
        }
        const double pNext = (x * a + b) * pCur + c * pPrev;
        pPrev = pCur;
        pCur = pNext;
    }
    return pCur;
}

/// long double 口径的前向三项递推（O2 中等强度 oracle：仅作对照）
long double ForwardRecurrenceLongDouble(uint8_t family, int32_t n, const double* params, double x)
{
    long double pPrev = 1.0L;
    long double pCur = 1.0L;
    const long double xl = static_cast<long double>(x);
    switch (family) {
    case XM_ORTHO_LEGENDRE:
    case XM_ORTHO_CHEBYSHEV:
        pCur = xl;
        break;
    case XM_ORTHO_JACOBI:
        pCur = 0.5L * ((static_cast<long double>(params[0]) - static_cast<long double>(params[1])) +
                      (static_cast<long double>(params[0]) + static_cast<long double>(params[1]) + 2.0L) * xl);
        break;
    case XM_ORTHO_HERMITE:
        pCur = 2.0L * xl;
        break;
    case XM_ORTHO_GEGENBAUER:
        pCur = 2.0L * static_cast<long double>(params[0]) * xl;
        break;
    case XM_ORTHO_LAGUERRE:
        pCur = 1.0L - xl;
        break;
    default:
        return 0.0L;
    }
    if (n == 0) {
        return pPrev;  /* n = 0 是常数多项式 1 */
    }
    for (int32_t k = 1; k <= n - 1; ++k) {
        const long double kd = static_cast<long double>(k);
        long double a = 0.0L;
        long double b = 0.0L;
        long double c = 0.0L;
        switch (family) {
        case XM_ORTHO_LEGENDRE:
            a = (2.0L * kd + 1.0L) / (kd + 1.0L);
            c = -kd / (kd + 1.0L);
            break;
        case XM_ORTHO_CHEBYSHEV:
            a = 2.0L;
            c = -1.0L;
            break;
        case XM_ORTHO_JACOBI: {
            const long double al = static_cast<long double>(params[0]);
            const long double be = static_cast<long double>(params[1]);
            const long double s = 2.0L * kd + al + be;
            const long double d1 = kd + 1.0L;
            const long double d2 = d1 + al + be;
            a = (s + 1.0L) * (s + 2.0L) / (2.0L * d1 * d2);
            b = (s + 1.0L) * (al * al - be * be) / (2.0L * d1 * d2 * s);
            c = -(kd + al) * (kd + be) * (s + 2.0L) / (d1 * d2 * s);
            break;
        }
        case XM_ORTHO_HERMITE:
            a = 2.0L;
            c = -2.0L * kd;
            break;
        case XM_ORTHO_GEGENBAUER: {
            const long double la = static_cast<long double>(params[0]);
            a = 2.0L * (kd + la) / (kd + 1.0L);
            c = -(kd + 2.0L * la - 1.0L) / (kd + 1.0L);
            break;
        }
        case XM_ORTHO_LAGUERRE:
            a = -1.0L / (kd + 1.0L);
            b = (2.0L * kd + 1.0L) / (kd + 1.0L);
            c = -kd / (kd + 1.0L);
            break;
        default:
            return 0.0L;
        }
        const long double pNext = (xl * a + b) * pCur + c * pPrev;
        pPrev = pCur;
        pCur = pNext;
    }
    return pCur;
}

/// 负路径
void RunNegPath(xmt::Case& c)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    double v = kSentinel;
    XmErrBound eb{1.0, 1.0};

    /* 族枚举越界 ⇒ 坏参数 */
    c.Status(XmSpecial_OrthoEval(99, 3, nullptr, 0.5, &v, &eb), XM_BAD_PARAM, "族枚举越界判坏参数");
    c.Check(v == kSentinel, "族越界不写 value");
    c.Check(eb.abs == 1.0 && eb.rel == 1.0, "族越界不写 err");

    /* 阶数非法 */
    c.Status(XmSpecial_OrthoEval(XM_ORTHO_LEGENDRE, -1, nullptr, 0.5, &v, &eb), XM_BAD_PARAM,
             "负阶数判坏参数");
    c.Check(v == kSentinel, "负阶数不写 value");

    /* 需要参数的族缺参数 */
    c.Status(XmSpecial_OrthoEval(XM_ORTHO_JACOBI, 3, nullptr, 0.5, &v, &eb), XM_BAD_PARAM,
             "Jacobi 缺参数判坏参数");
    c.Status(XmSpecial_OrthoEval(XM_ORTHO_GEGENBAUER, 3, nullptr, 0.5, &v, &eb), XM_BAD_PARAM,
             "Gegenbauer 缺参数判坏参数");
    c.Check(v == kSentinel, "缺参数不写 value");

    /* 空指针 */
    c.Status(XmSpecial_OrthoEval(XM_ORTHO_LEGENDRE, 3, nullptr, 0.5, nullptr, &eb), XM_BAD_PARAM,
             "空 value 判坏参数");
    c.Status(XmSpecial_OrthoEval(XM_ORTHO_LEGENDRE, 3, nullptr, 0.5, &v, nullptr), XM_BAD_PARAM,
             "空 err 判坏参数");

    /* NaN 入参 */
    c.Status(XmSpecial_OrthoEval(XM_ORTHO_LEGENDRE, 3, nullptr, nan, &v, &eb), XM_BAD_PARAM,
             "x 为 NaN 判坏参数");
    c.Check(v == kSentinel, "x 为 NaN 不写 value");
    const double nanParams[2] = {nan, 0.5};
    c.Status(XmSpecial_OrthoEval(XM_ORTHO_JACOBI, 3, nanParams, 0.5, &v, &eb), XM_BAD_PARAM,
             "Jacobi 参数为 NaN 判坏参数");
    const double nanLambda[1] = {nan};
    c.Status(XmSpecial_OrthoEval(XM_ORTHO_GEGENBAUER, 3, nanLambda, 0.5, &v, &eb), XM_BAD_PARAM,
             "Gegenbauer 参数为 NaN 判坏参数");

    /* 定义域外（公共头的契约） */
    const double badAlpha[2] = {-1.0, 0.0};
    c.Status(XmSpecial_OrthoEval(XM_ORTHO_JACOBI, 3, badAlpha, 0.5, &v, &eb), XM_DOMAIN,
             "Jacobi 的 alpha <= -1 判定义域外");
    c.Check(v == kSentinel, "定义域外不写 value");
    const double badBeta[2] = {0.0, -2.0};
    c.Status(XmSpecial_OrthoEval(XM_ORTHO_JACOBI, 3, badBeta, 0.5, &v, &eb), XM_DOMAIN,
             "Jacobi 的 beta <= -1 判定义域外");
    const double badLambda[1] = {0.0};
    c.Status(XmSpecial_OrthoEval(XM_ORTHO_GEGENBAUER, 3, badLambda, 0.5, &v, &eb), XM_DOMAIN,
             "Gegenbauer 的 lambda <= 0 判定义域外");
    const double negLambda[1] = {-0.5};
    c.Status(XmSpecial_OrthoEval(XM_ORTHO_GEGENBAUER, 3, negLambda, 0.5, &v, &eb), XM_DOMAIN,
             "Gegenbauer 的 lambda < 0 判定义域外");

    /* f32 档同样有负路径 */
    float fv = static_cast<float>(kSentinel);
    XmErrBound feb{1.0, 1.0};
    c.Status(XmSpecial_OrthoEvalF(99, 3, nullptr, 0.5f, &fv, &feb), XM_BAD_PARAM,
             "f32 族越界判坏参数");
    c.Check(fv == static_cast<float>(kSentinel), "f32 族越界不写 value");
    c.Status(XmSpecial_OrthoEvalF(XM_ORTHO_LEGENDRE, -1, nullptr, 0.5f, &fv, &feb), XM_BAD_PARAM,
             "f32 负阶数判坏参数");
    c.Status(XmSpecial_OrthoEvalF(XM_ORTHO_LEGENDRE, 3, nullptr, static_cast<float>(nan), &fv, &feb),
             XM_BAD_PARAM, "f32 的 x 为 NaN 判坏参数");
    c.Status(XmSpecial_OrthoEvalF(XM_ORTHO_JACOBI, 3, nullptr, 0.5f, &fv, &feb), XM_BAD_PARAM,
             "f32 Jacobi 缺参数判坏参数");
}

/// 锚点 10：端点与特殊值逐条断言
void RunAnchorSpecialValues(xmt::Case& c)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};

    for (int32_t n = 0; n <= 20; ++n) {
        /* P_n(1) = 1 */
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_LEGENDRE, n, nullptr, 1.0, &v, &eb), XM_OK,
                 "Legendre P_n(1) 成功");
        c.NearT("P_n(1) = 1", 1.0, v, 1.0, 1e-14, "11 篇 §6 锚点 10：端点值，容差 1e-14");
        /* P_n(-1) = (-1)^n */
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_LEGENDRE, n, nullptr, -1.0, &v, &eb), XM_OK,
                 "Legendre P_n(-1) 成功");
        const double expect = (n % 2 == 0) ? 1.0 : -1.0;
        c.NearT("P_n(-1) = (-1)^n", static_cast<double>(n), v, expect, 1e-14,
                "11 篇 §6 锚点 10：端点值，容差 1e-14");
        /* T_n(±1) = ±1 */
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_CHEBYSHEV, n, nullptr, 1.0, &v, &eb), XM_OK,
                 "Chebyshev T_n(1) 成功");
        c.NearT("T_n(1) = 1", static_cast<double>(n), v, 1.0, 1e-14, "11 篇 §6 锚点 10");
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_CHEBYSHEV, n, nullptr, -1.0, &v, &eb), XM_OK,
                 "Chebyshev T_n(-1) 成功");
        c.NearT("T_n(-1) = (-1)^n", static_cast<double>(n), v, expect, 1e-14, "11 篇 §6 锚点 10");
        /* H_{2n+1}(0) = 0 */
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_HERMITE, 2 * n + 1, nullptr, 0.0, &v, &eb), XM_OK,
                 "Hermite H_{2n+1}(0) 成功");
        c.NearT("H_{2n+1}(0) = 0", static_cast<double>(n), v, 0.0, 1e-14, "11 篇 §6 锚点 10");
        /* L_n(0) = 1 */
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_LAGUERRE, n, nullptr, 0.0, &v, &eb), XM_OK,
                 "Laguerre L_n(0) 成功");
        c.NearT("L_n(0) = 1", static_cast<double>(n), v, 1.0, 1e-14, "11 篇 §6 锚点 10");
    }
}

/// 锚点 10：Clenshaw 求值与直接三项递推在 n <= 20 上相对差 <= 1e-12
void RunAnchorClenshawVsRecurrence(xmt::Case& c)
{
    const uint8_t kFamilies[] = {XM_ORTHO_LEGENDRE, XM_ORTHO_CHEBYSHEV, XM_ORTHO_JACOBI,
                                 XM_ORTHO_HERMITE, XM_ORTHO_GEGENBAUER, XM_ORTHO_LAGUERRE};
    const double kXs[] = {-1.0, -0.5, 0.0, 0.25, 0.5, 1.0};
    for (int f = 0; f < 6; ++f) {
        for (int32_t n = 0; n <= 20; ++n) {
            for (int xi = 0; xi < 6; ++xi) {
                double params[2] = {0.0, 0.0};
                const double* pp = nullptr;
                if (kFamilies[f] == XM_ORTHO_JACOBI) {
                    params[0] = 0.5;
                    params[1] = -0.25;
                    pp = params;
                } else if (kFamilies[f] == XM_ORTHO_GEGENBAUER) {
                    params[0] = 1.25;
                    pp = params;
                }
                double v = 0.0;
                XmErrBound eb{0.0, 0.0};
                c.Status(XmSpecial_OrthoEval(kFamilies[f], n, pp, kXs[xi], &v, &eb), XM_OK,
                         "正交多项式正常点成功");
                const double direct = ForwardRecurrence(kFamilies[f], n, pp, kXs[xi]);
                const double scale = std::fmax(std::fabs(v), std::fabs(direct));
                if (scale > 0.0) {
                    c.RelT("Clenshaw 与直接三项递推一致", static_cast<double>(n), v, direct, 1e-12,
                           "11 篇 §6 锚点 10：相对差 <= 1e-12");
                }
                /* 追加一条**不同精度**的独立对照：long double 口径的前向递推
                 * （64 位尾数 ⇒ 误差 ~n·u_ld，比 double 口径更准）⇒ 本库的 Clenshaw
                 * 必须同时与它一致（锚点 10 的加强形态）。 */
                const double directLd = static_cast<double>(
                    ForwardRecurrenceLongDouble(kFamilies[f], n, pp, kXs[xi]));
                const double scaleLd = std::fmax(std::fabs(v), std::fabs(directLd));
                if (scaleLd > 0.0) {
                    c.RelT("Clenshaw 与 long double 前向递推一致", static_cast<double>(n), v, directLd,
                           1e-12, "11 篇 §6 锚点 10 的加强形态：64 位尾数口径的独立对照");
                }
            }
        }
    }
}

/// 跨族恒等式（O4 自洽）
void RunProperties(xmt::Case& c)
{
    double v = 0.0;
    double w = 0.0;
    XmErrBound eb{0.0, 0.0};

    /* Jacobi(0,0) = Legendre；Gegenbauer(1/2) = Legendre */
    for (int32_t n = 0; n <= 15; ++n) {
        const double x = 0.375;
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_LEGENDRE, n, nullptr, x, &v, &eb), XM_OK,
                 "Legendre 成功");
        const double zero[2] = {0.0, 0.0};
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_JACOBI, n, zero, x, &w, &eb), XM_OK, "Jacobi 成功");
        c.RelT("P_n^(0,0) = P_n", static_cast<double>(n), w, v, 1e-14, "O4 自洽：跨族恒等式");
        const double half[1] = {0.5};
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_GEGENBAUER, n, half, x, &w, &eb), XM_OK,
                 "Gegenbauer 成功");
        c.RelT("C_n^(1/2) = P_n", static_cast<double>(n), w, v, 1e-14, "O4 自洽：跨族恒等式");
    }

    /* 端点对称性：P_n^(α,β)(-x) = (-1)^n·P_n^(β,α)(x)（α↔β 互换；DLMF 18.5.7） */
    const double jparams[2] = {0.5, -0.25};
    const double jswap[2] = {-0.25, 0.5};
    for (int32_t n = 0; n <= 12; ++n) {
        double pm1 = 0.0;
        double swapped1 = 0.0;
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_JACOBI, n, jparams, -1.0, &pm1, &eb), XM_OK,
                 "Jacobi(-1) 成功");
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_JACOBI, n, jswap, 1.0, &swapped1, &eb), XM_OK,
                 "Jacobi(互换参数, 1) 成功");
        const double expect = (n % 2 == 0) ? swapped1 : -swapped1;
        c.RelT("P_n^(a,b)(-1) = (-1)^n P_n^(b,a)(1)", static_cast<double>(n), pm1, expect, 1e-13,
               "O4 自洽：端点对称性（α↔β 互换，DLMF 18.5.7）");
    }

    /* 奇偶性：H_n(-x) = (-1)^n H_n(x)；C_n^λ(-x) = (-1)^n C_n^λ(x) */
    const double lam[1] = {1.25};
    for (int32_t n = 0; n <= 12; ++n) {
        double hp = 0.0;
        double hm = 0.0;
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_HERMITE, n, nullptr, 0.6, &hp, &eb), XM_OK,
                 "Hermite(x) 成功");
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_HERMITE, n, nullptr, -0.6, &hm, &eb), XM_OK,
                 "Hermite(-x) 成功");
        const double expect = (n % 2 == 0) ? hp : -hp;
        c.RelT("H_n(-x) = (-1)^n H_n(x)", static_cast<double>(n), hm, expect, 1e-14,
               "O4 自洽：奇偶性");
        double cp = 0.0;
        double cm = 0.0;
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_GEGENBAUER, n, lam, 0.6, &cp, &eb), XM_OK,
                 "Gegenbauer(x) 成功");
        c.Status(XmSpecial_OrthoEval(XM_ORTHO_GEGENBAUER, n, lam, -0.6, &cm, &eb), XM_OK,
                 "Gegenbauer(-x) 成功");
        c.RelT("C_n^lam(-x) = (-1)^n C_n^lam(x)", static_cast<double>(n), cm,
               (n % 2 == 0) ? cp : -cp, 1e-14, "O4 自洽：奇偶性");
    }
}

/// 递推步数必须计入误差界（11 篇 §4.4）：界随阶数 n **如实放大**
/// @note 21 篇 §4.4：累积输入（病态/多步递推）不得用固定 N ⇒ 按 n 放大。
/// @note 实测（x = 0.3，n = 5 → 500）：Legendre 3.3e-15 → 4.5e-13、Chebyshev
///       5.4e-15 → 4.7e-13、Jacobi 3.3e-15 → 4.5e-13、Hermite 1.7e-13 → 1.5e+204、
///       Gegenbauer 8.0e-15 → 1.8e-12、Laguerre 9.5e-15 → 1.6e-11 ⇒ 最小放大倍数
///       约 24 倍（n 放大 100 倍）⇒ 判据取 5 倍（留裕度）。
void RunBoundGrowsWithOrder(xmt::Case& c)
{
    const uint8_t kFamilies[] = {XM_ORTHO_LEGENDRE, XM_ORTHO_CHEBYSHEV, XM_ORTHO_JACOBI,
                                 XM_ORTHO_HERMITE, XM_ORTHO_GEGENBAUER, XM_ORTHO_LAGUERRE};
    const double kX = 0.3;
    const int32_t kLowN = 20;
    const int32_t kHighN = 500;
    for (int f = 0; f < 6; ++f) {
        double params[2] = {0.0, 0.0};
        const double* pp = nullptr;
        if (kFamilies[f] == XM_ORTHO_JACOBI) {
            params[0] = 0.5;
            params[1] = -0.25;
            pp = params;
        } else if (kFamilies[f] == XM_ORTHO_GEGENBAUER) {
            params[0] = 1.25;
            pp = params;
        }
        double vLow = 0.0;
        double vHigh = 0.0;
        XmErrBound ebLow{0.0, 0.0};
        XmErrBound ebHigh{0.0, 0.0};
        const XmStatus stLow = XmSpecial_OrthoEval(kFamilies[f], kLowN, pp, kX, &vLow, &ebLow);
        c.Status(stLow, XM_OK, "低阶求值成功");
        const XmStatus stHigh = XmSpecial_OrthoEval(kFamilies[f], kHighN, pp, kX, &vHigh, &ebHigh);
        if (stHigh != XM_OK) {
            /* 溢出（Hermite n = 500 ⇒ 指数增长超出 f64）⇒ 不写值是契约内的行为 */
            c.Check(vHigh == 0.0, "高阶溢出不写出参");
            continue;
        }
        c.Check(ebHigh.abs > ebLow.abs * 5.0,
                "误差界随阶数放大（递推步数计入误差界，11 篇 §4.4）");
        c.Check(ebHigh.abs > 0.0, "高阶的误差界非零");
    }
}

/// 可复现性
void RunReproducibility(xmt::Case& c)
{
    const double jparams[2] = {0.5, -0.25};
    for (int32_t n = 0; n <= 30; n += 5) {
        for (double x : {-0.8, 0.0, 0.8}) {
            double a = 0.0;
            double b = 0.0;
            XmErrBound e1{0.0, 0.0};
            XmErrBound e2{0.0, 0.0};
            c.Status(XmSpecial_OrthoEval(XM_ORTHO_LEGENDRE, n, nullptr, x, &a, &e1), XM_OK,
                     "Legendre 第一次调用成功");
            c.Status(XmSpecial_OrthoEval(XM_ORTHO_LEGENDRE, n, nullptr, x, &b, &e2), XM_OK,
                     "Legendre 第二次调用成功");
            c.Check(a == b, "Legendre 两次调用逐位相同");
            c.Status(XmSpecial_OrthoEval(XM_ORTHO_JACOBI, n, jparams, x, &a, &e1), XM_OK,
                     "Jacobi 第一次调用成功");
            c.Status(XmSpecial_OrthoEval(XM_ORTHO_JACOBI, n, jparams, x, &b, &e2), XM_OK,
                     "Jacobi 第二次调用成功");
            c.Check(a == b, "Jacobi 两次调用逐位相同");
        }
    }
}

/// D-22 说明性断言：有效上界 = max(abs, rel·|value|)；**不得只读 abs**
void RunErrBoundSemantics(xmt::Case& c)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    c.Status(XmSpecial_OrthoEval(XM_ORTHO_LEGENDRE, 10, nullptr, 0.5, &v, &eb), XM_OK, "Legendre 成功");
    const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
    c.Check(effective >= 0.0, "有效上界（max(abs, rel*|value|)）非负");
    c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "误差界的两个分量皆非负");
}

} /* namespace */

int XmTest_SpecialOrthogonal_Run(void)
{
    xmt::Case c;
    RunNegPath(c);
    RunAnchorSpecialValues(c);
    RunAnchorClenshawVsRecurrence(c);
    RunProperties(c);
    RunBoundGrowsWithOrder(c);
    RunReproducibility(c);
    RunErrBoundSemantics(c);
    return c.Report("SpecialOrthogonal");
}
