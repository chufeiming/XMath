/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Carlson.cpp
 *  模块:   special（L7 特殊函数） / elliptic（Carlson 对称形式）
 *  职责:   RF / RD / RJ 三个入口（共享同一"降维 + 抽取平方根"迭代内核）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 用 Carlson 的重复定理（duplication theorem）迭代，不是定义式求积**：
 *      重复定理给出 R_F(x,y,z) = 2·R_F(x+λ, y+λ, z+λ)，其中 λ = √x√y + √y√z + √z√x；
 *      迭代把三个参数驱向它们的公共极限 A，而 R_F(A,A,A) = 1/√A ⇒ 一次换元即得
 *      （**二次收敛**，6~8 步到双精度极限）。R_D 与 R_J 用同一"降维 + 抽取平方根"步
 *      （各自带一条累加级数），三个入口共享 `CarlsonDup` 这一步 ⇒ 同一件事只写一遍
 *      （11 篇 §4.8 的要求）。
 *
 *      **R2 为什么弃用定义式求积（rev2 的实测依据，不是偏好）**：定义式求积的
 *      双精度精度被 L6 的 Gauss–Legendre 规则**权相对误差**卡死——实测该误差随
 *      阶数单调变差（n=8: 2.9e−15、n=16: 6.7e−15、n=24: 1.8e−14、n=32: 7.5e−14、
 *      n=48: 1.5e−13、n=64: 5.4e−13）⇒ Carlson 族在 θ 形求积下实测 10~15 ulp，
 *      **达不到公共头承诺的 8 ulp 档**；重复定理迭代不依赖任何求积规则。
 *
 *      **R3 数值主干借自 Boost.Math 的 Carlson 实现**（Carlson 2002 的重复定理与
 *      末级展开；11 篇 §4.8「可借算法结构、不借精度承诺」）：本文件**不引入**
 *      Boost 的策略 / 错误处理框架，只保留数值主干，精度由本库自己的 MPFR
 *      逐点对账独立验证。超越函数一律走层内自研内核（D-04：禁调 libm）⇒ RC 的
 *      闭式用自研 Atan / Log 与本文件内的局部 Atanh（层内共享头无 Atanh ⇒ 局部
 *      自带，不动共享头）。
 *
 *      **R4 误差界的诚实口径**：重复定理迭代的末级截断**不可证** ⇒ 认证级别
 *      XM_CERT_UNVERIFIED（11 篇 §4.17）。自报界 = 迭代步数放大的舍入项 + 累加
 *      级数的尾项估计 + 末级展开的残差估计；**不用"把界写大"掩盖精度不足**
 *      （03 篇 §3.1）。
 *
 *      **R5 迭代状态改用 DD（rev3，实测依据）**：rev2 的迭代状态（x/y/z/λ/累加
 *      级数）是双精度 ⇒ 其舍入在末级被 an^{−3/2} 放大，实测 R_D 在 120 个可复现
 *      随机点上对**独立 512 位 MPFR θ 形真值**的偏差 max 3 ulp / mean 0.90 ulp。
 *      rev3 把共享降维核与累加级数改走 DD（`XmI_Elementary.hpp` 的 Dekker 拆分，
 *      无 FMA 依赖）⇒ 实测同一组点 max **1 ulp / mean 0.008 ulp**（近乎正确舍入）。
 *      **DD 的前提是正规数**（Dekker 拆分对次正规数失效）⇒ 迭代前用 **2 的幂**
 *      把参数缩放到安全带（`MakeScale`）；缩放因子是 2^{2m} ⇒ 回缩因子 2^{−m} /
 *      2^{−3m} 也都是 2 的幂 ⇒ **缩放与回缩都精确**（不引入任何额外舍入）。
 *------------------------------------------------------------------------------
 *  依赖:   special/elliptic（公共头）、special/common（层内私有超越内核）、
 *          special/elementary（层内共享 DD 算术）
 *  导出:   XmSpecial_CarlsonRF、XmSpecial_CarlsonRD、XmSpecial_CarlsonRJ
 *  不变量: RF(1,1,1) = RD(1,1,1) = RJ(1,1,1,1) = 1；重复定理使三族的值在
 *          迭代（降维）下不变；缩放对三族**齐次**（R_F ~ c^{−1/2}、R_D/R_J ~ c^{−3/2}）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：Carlson 对称形式，定义式求积）
 *      2026-10-22  rev2  **改走 Carlson 重复定理迭代**：定义式求积达不到公共头
 *                      的 8 ulp 档（受 L6 的 GL 规则权相对误差限制，见 R2 实测）
 *      2026-10-22  rev3  **共享降维核与累加级数改走 DD**（R5）+ 参数按 2 的幂
 *                      缩放到安全带（次正规数会让 Dekker 拆分失效）
 *============================================================================*/

#include "XMath/Special/Elliptic.h"

#include "Special/Elementary/Internal/XmI_Elementary.hpp"

#include "../Constants/XmI_SpecialCommon.h"

#include <cfloat>
#include <cmath>

namespace {

using xm::sp::Atan;
using xm::sp::kHalfPi;
using xm::sp::Log;
using xm::special::Dd;
using xm::special::ddAdd;
using xm::special::ddDiv;
using xm::special::ddMul;
using xm::special::ddMulDouble;
using xm::special::ddQuickTwoSum;
using xm::special::ddSub;
using xm::special::ddTwoProd;
using xm::special::DdSqrt;
using xm::special::DdToDouble;

/// 迭代步数上限（重复定理二次收敛 ⇒ 实测 ≤ 8 步即到双精度极限）
constexpr int kMaxDupSteps = 64;

/// 终止阈值（与 Carlson / Boost 同口径；由离线脚本按 IEEE 双精度 eps 算出）
/// @note 这些是**无量纲**常数，只决定"何时停止迭代"，不进入结果值。
constexpr double kRfQ0 = 0x1.3b9578eb0bf54p+6; ///< (3ε)^{−1/8}
constexpr double kRdQ0 = 0x1.ae89f995ad3adp+6; ///< (ε/4)^{−1/8}
constexpr double kRjQ0 = 0x1.bab78e4d1420dp+6; ///< (5/ε)^{1/8}

/// 缩放后的参数下界（二进制指数）：2^{−300}
/// @note 下界取 −300 而不是更小：R_J 的迭代要算 delta = (p−x)(p−y)(p−z) 与
///       dn²（两者都 ~A³）⇒ A < 2^{−340} 时 A³ 下溢 ⇒ en = delta/dn² 变成 0/0。
///       取 −300 ⇒ A³ ≥ 2^{−900}，delta 与 dn² 都留在正规数区间。
constexpr int kScaleLoExp = -300;

/// 缩放后的参数上界（二进制指数）：2^{200}
/// @note 上界留足余量：R_J 的 dn = (√p+√x)(√p+√y)(√p+√z) ~ 27·A^{3/2}，而 dn²
///       出现在分母里 ⇒ A ≤ 2^{200} 时 dn² ≤ 2^{610}，远小于溢出线。
constexpr int kScaleHiExp = 200;

/// atanh(u)（|u| < 1）
/// @param[in] u 自变量（|u| < 1）
/// @return atanh(u)
/// @note **为什么局部自带**：层内共享头只有 Atan（无 Atanh），而 RC 在 y < x 侧的
///       闭式必须用 atanh（用 log 会在 u → 0 处相消，把相对误差放大 1/u 倍）。
///       小 |u| 走级数（无相消），其余走自研 Log（自变量 ≥ 1 ⇒ 无相消）。
double Atanh(double u)
{
    const double au = std::fabs(u);
    if (au < 0.25) {
        const double u2 = u * u;
        double term = u;
        double sum = u;
        for (int k = 3; k <= 41; k += 2) {
            term *= u2;
            const double add = term / static_cast<double>(k);
            sum += add;
            if (std::fabs(add) < 1.0e-18) {
                break;
            }
        }
        return sum;
    }
    /* atanh(u) = ½·ln((1+u)/(1−u)) = ½·ln(1 + 2u/(1−u))：先算 2u/(1−u) 再加 1
       ⇒ 避免"两个接近 1 的数相除"造成的相消 */
    const double t = (2.0 * u) / (1.0 - u);
    return 0.5 * Log(1.0 + t);
}

/// 缩放计划：把参数乘以 2^{2m} 后落到 DD 友好量级
/// @note 三族的齐次性：R_F(c·x) = c^{−1/2}R_F(x)、R_D(c·x) = c^{−3/2}R_D(x)、
///       R_J(c·x) = c^{−3/2}R_J(x) ⇒ 取 c = 2^{2m} ⇒ 回缩因子 2^{−m} / 2^{−3m}
///       也都是 2 的幂 ⇒ **缩放与回缩都精确**（无额外舍入）。
struct ScalePlan {
    int m = 0;           ///< 缩放指数（参数乘以 2^{2m}）
    double factor = 1.0; ///< 2^{2m}
};

/// 计算缩放计划
/// @param[in] v 参与缩放的参数（非负）
/// @param[in] n 参数个数
/// @return 缩放计划
/// @note 目标带 [2^{kScaleLoExp}, 2^{kScaleHiExp}]：下限保证全部正规数（DD 的
///       Dekker 拆分前提），上限保证 λ 与 R_J 的 dn² 不溢出。
/// @note 参数的**跨度**超过 2^{600}（如 x = 1e300 且 y = 1e−300）时无解 ⇒ 此时
///       退到"只压住上界"（最小参数可能下溢到 0）。该区间的真值本身已被
///       重复定理迭代放大到不适用的量级（实测跨度每步只缩 1/4）⇒ 不承诺精度。
ScalePlan MakeScale(const double* v, int n)
{
    ScalePlan p;
    int eMax = 0;
    int eMin = 0;
    bool any = false;
    for (int i = 0; i < n; ++i) {
        const double a = v[i];
        if (!(a > 0.0)) {
            continue;
        }
        int e = 0;
        std::frexp(a, &e); /* a = m·2^e，m ∈ [0.5,1) */
        if (!any) {
            eMax = e;
            eMin = e;
            any = true;
        } else {
            if (e > eMax) {
                eMax = e;
            }
            if (e < eMin) {
                eMin = e;
            }
        }
    }
    if (!any) {
        return p;
    }
    /* 合法指数区间：2m ∈ [kScaleLoExp − eMin, kScaleHiExp − eMax]（2m 取偶数） */
    const int twoMHi = kScaleHiExp - eMax;
    const int twoMLo = kScaleLoExp - eMin;
    int twoM = 0;
    if (twoMHi < twoMLo) {
        twoM = twoMHi & ~1; /* 跨度装不下 ⇒ 退到上界端（最小参数可能下溢） */
    } else if (twoMHi < 0) {
        twoM = twoMHi & ~1; /* 全部偏大 ⇒ 缩小到上界（2m 取偶） */
    } else if (twoMLo > 0) {
        twoM = (twoMLo + 1) & ~1; /* 全部偏小 ⇒ 放大到下界（2m 取偶） */
    } else {
        twoM = 0; /* 已在带内 ⇒ 不缩放 */
    }
    p.m = twoM / 2;
    p.factor = std::ldexp(1.0, twoM);
    return p;
}

/// Carlson R_C(x, y) = R_F(x, y, y)（退化对称形式）
/// @param[in] x 第一参数（≥ 0）
/// @param[in] y 第二参数（> 0；**允许为负** ⇒ 取 Cauchy 主值）
/// @return R_C(x, y)
/// @note 闭式（对称写法，**两侧都无相消**）：
///       y > x：R_C = atan(√((y−x)/x)) / √(y−x)；
///       y < x：R_C = atanh(√(x−y)/√x) / √(x−y)；
///       两侧都是"分子分母同阶趋零"的形式 ⇒ 相对误差不随 y → x 放大。
/// @note y < 0 时积分在 y 处有奇点 ⇒ 取 Cauchy 主值：R_C(x, y) = √(x/(x−y))·R_C(x−y, −y)。
double CarlsonRC(double x, double y)
{
    if (y < 0.0) {
        const double prefix = std::sqrt(x / (x - y));
        return prefix * CarlsonRC(x - y, -y);
    }
    if (x == 0.0) {
        return kHalfPi / std::sqrt(y);
    }
    if (x == y) {
        return 1.0 / std::sqrt(x);
    }
    if (y > x) {
        const double d = std::sqrt(y - x);
        return Atan(d / std::sqrt(x)) / d;
    }
    const double d = std::sqrt(x - y);
    return Atanh(d / std::sqrt(x)) / d;
}

/// 重复定理的一步"降维 + 抽取平方根"（RF / RD / RJ **共享**这一步）
/// @param[in] x 第一参数（DD）
/// @param[in] y 第二参数（DD）
/// @param[in] z 第三参数（DD）
/// @param[out] lambdaOut λ = √x√y + √y√z + √z√x（DD）
/// @param[out] xOut 降维后的第一参数（DD）
/// @param[out] yOut 降维后的第二参数（DD）
/// @param[out] zOut 降维后的第三参数（DD）
/// @note **为什么 λ 用 DD 算**：λ 进入每个累加项 t = 1/(√z(z+λ))，而 t 又进入
///       结果的 98% ⇒ λ 的 1 ulp 误差几乎原样传到结果；DD 把它压到 2^{−105}。
inline void CarlsonDup(const Dd& x, const Dd& y, const Dd& z, Dd* lambdaOut, Dd* xOut, Dd* yOut,
                        Dd* zOut)
{
    const Dd rx = DdSqrt(x);
    const Dd ry = DdSqrt(y);
    const Dd rz = DdSqrt(z);
    const Dd lambda = ddAdd(ddMul(rx, ry), ddAdd(ddMul(ry, rz), ddMul(rz, rx)));
    *lambdaOut = lambda;
    *xOut = ddMulDouble(ddAdd(x, lambda), 0.25);
    *yOut = ddMulDouble(ddAdd(y, lambda), 0.25);
    *zOut = ddMulDouble(ddAdd(z, lambda), 0.25);
}

/// RF / RD / RJ 共用的末级展开（Carlson 2002 的 E2..E5 修正级数）
/// @param[in] e2 一阶不变量
/// @param[in] e3 二阶不变量
/// @param[in] e4 三阶不变量
/// @param[in] e5 四阶不变量
/// @return 末级修正因子（≈ 1）
double TerminalSeries(double e2, double e3, double e4, double e5)
{
    return 1.0 - ((3.0 * e2) / 14.0) + (e3 / 6.0) + ((9.0 * e2 * e2) / 88.0) -
           ((3.0 * e4) / 22.0) - ((9.0 * e2 * e3) / 52.0) + ((3.0 * e5) / 26.0) -
           ((e2 * e2 * e2) / 16.0) + ((3.0 * e3 * e3) / 40.0) + ((3.0 * e2 * e4) / 20.0) +
           ((45.0 * e2 * e2 * e3) / 272.0) -
           ((9.0 * ((e3 * e4) + (e2 * e5))) / 68.0);
}

/// 公共的入参守卫：三个**非负**参数（至多一个为 0）+ 出参
/// @note x、y、z 至多一个为 0（两个为 0 ⇒ 定义式积分发散 ⇒ 域外）；
///       RJ 的 p 另需 > 0。
XmStatus GuardNonNegative(double* value, XmErrBound* err, double x, double y, double z)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x) || Xm_IsNaN(y) || Xm_IsNaN(z)) {
        return XM_BAD_PARAM;
    }
    if ((x < 0.0) || (y < 0.0) || (z < 0.0)) {
        return XM_DOMAIN;
    }
    int zeros = 0;
    if (x == 0.0) {
        ++zeros;
    }
    if (y == 0.0) {
        ++zeros;
    }
    if (z == 0.0) {
        ++zeros;
    }
    if (zeros > 1) {
        return XM_DOMAIN;
    }
    return XM_OK;
}

/// 组装误差界（相对口径）
/// @param[in] steps 迭代步数（每步 O(10) 次舍入 ⇒ 误差按步数放大）
/// @param[in] tail 累加级数 / 末级展开的截断估计（相对口径）
/// @param[in] value 求得的值
/// @return 误差界
/// @note rev3：迭代状态与累加级数已改走 DD（舍入 ~2^{−105}）⇒ 此项只覆盖**末级
///       不变量、末级展开与最终舍入**这几处仍在双精度下做的算术 ⇒ 仍按步数给出
///       一个**保守**量级（03 篇 §3.1：宁可略松，不可漏报）。
XmErrBound IterationBound(int steps, double tail, double value)
{
    const double rel = (XM_REAL_EPSILON * static_cast<double>(steps) * 8.0) + tail;
    XmErrBound b;
    b.abs = rel * std::fabs(value);
    b.rel = rel;
    return b;
}

/// RF 的内部实现（返回 false 表示未收敛）
/// @param[in] x 第一参数（≥ 0）
/// @param[in] y 第二参数（≥ 0）
/// @param[in] z 第三参数（≥ 0）
/// @param[out] value 结果
/// @param[out] relTail 累加级数尾项的相对估计
/// @param[out] stepsOut 迭代步数
/// @return 是否收敛
bool CarlsonRFCore(double x, double y, double z, double* value, double* relTail, int* stepsOut)
{
    *stepsOut = 1; /* 闭式特殊情形：一步的舍入量级 */
    /* 特殊情形（闭式，避免迭代在这些点上的相消） */
    if (x == y) {
        if (x == z) {
            *value = 1.0 / std::sqrt(x);
            *relTail = 0.0;
            return true;
        }
        if (z == 0.0) {
            *value = kHalfPi / std::sqrt(x);
            *relTail = 0.0;
            return true;
        }
        *value = CarlsonRC(z, x);
        *relTail = 0.0;
        return true;
    }
    if (x == z) {
        if (y == 0.0) {
            *value = kHalfPi / std::sqrt(x);
            *relTail = 0.0;
            return true;
        }
        *value = CarlsonRC(y, x);
        *relTail = 0.0;
        return true;
    }
    if (y == z) {
        if (x == 0.0) {
            *value = kHalfPi / std::sqrt(y);
            *relTail = 0.0;
            return true;
        }
        *value = CarlsonRC(x, y);
        *relTail = 0.0;
        return true;
    }
    /* 零参数换到 z 位（重复定理对三参数对称 ⇒ 不影响结果） */
    if (x == 0.0) {
        const double t = x;
        x = z;
        z = t;
    } else if (y == 0.0) {
        const double t = y;
        y = z;
        z = t;
    }

    /* 缩放到 DD 友好量级（R5：次正规数会让 Dekker 拆分失效） */
    const double args[3] = {x, y, z};
    const ScalePlan sc = MakeScale(args, 3);
    x *= sc.factor;
    y *= sc.factor;
    z *= sc.factor;

    Dd xn{x, 0.0};
    Dd yn{y, 0.0};
    Dd zn{z, 0.0};
    const double a0 = (x + y + z) / 3.0;
    Dd an{a0, 0.0};
    double spread = std::fabs(a0 - x);
    const double d1 = std::fabs(a0 - y);
    const double d2 = std::fabs(a0 - z);
    if (d1 > spread) {
        spread = d1;
    }
    if (d2 > spread) {
        spread = d2;
    }
    double q = kRfQ0 * spread;
    double fn = 1.0;
    int steps = 0;
    for (; steps < kMaxDupSteps; ++steps) {
        Dd lambda;
        Dd nx;
        Dd ny;
        Dd nz;
        CarlsonDup(xn, yn, zn, &lambda, &nx, &ny, &nz);
        an = ddMulDouble(ddAdd(an, lambda), 0.25);
        xn = nx;
        yn = ny;
        zn = nz;
        q *= 0.25;
        fn *= 4.0;
        if (q < std::fabs(an.hi)) {
            break;
        }
    }
    if (steps >= kMaxDupSteps) {
        return false;
    }
    *stepsOut = steps;
    /* 末级不变量：X = (a0 − x)/(an·fn)（等价于末级迭代点相对 an 的偏差） */
    const Dd anfn = ddMulDouble(an, fn);
    const Dd xxd = ddDiv(ddSub(Dd{a0, 0.0}, Dd{x, 0.0}), anfn);
    const Dd yyd = ddDiv(ddSub(Dd{a0, 0.0}, Dd{y, 0.0}), anfn);
    const double xx = xxd.hi;
    const double yy = yyd.hi;
    const double zz = -xx - yy;
    const double e2 = (xx * yy) - (zz * zz);
    const double e3 = (xx * yy) * zz;
    const double corr = 1.0 + (e3 * ((1.0 / 14.0) + ((3.0 * e3) / 104.0))) +
                         (e2 * ((-1.0 / 10.0) + (e2 / 24.0) - ((3.0 * e3) / 44.0) -
                                ((5.0 * e2 * e2) / 208.0) + ((e2 * e3) / 16.0)));
    const Dd sqrtAn = DdSqrt(an);
    *value = DdToDouble(ddDiv(Dd{corr, 0.0}, sqrtAn));
    /* 回缩（R_F 齐次 c^{−1/2} ⇒ 原值 = 2^{+m}·缩放值） */
    *value = std::ldexp(*value, sc.m);
    /* 末级展开的截断估计：保留项的最高阶量级（E2 ~ E3 的高次幂） */
    *relTail = 8.0 * ((std::fabs(e2) + std::fabs(e3)) * (std::fabs(e2) + std::fabs(e3)) *
                      (std::fabs(e2) + std::fabs(e3)));
    return true;
}

/// RD 的内部实现
/// @param[in] x 第一参数（≥ 0）
/// @param[in] y 第二参数（≥ 0）
/// @param[in] z 第三参数（> 0）
/// @param[out] value 结果
/// @param[out] relTail 累加级数尾项的相对估计
/// @param[out] stepsOut 迭代步数
/// @return 是否收敛
bool CarlsonRDCore(double x, double y, double z, double* value, double* relTail, int* stepsOut)
{
    *stepsOut = 1; /* 闭式特殊情形：一步的舍入量级 */
    /* 特殊情形 */
    if (x == z) {
        const double t = x;
        x = y;
        y = t;
    }
    if (y == z) {
        if (x == y) {
            *value = 1.0 / (x * std::sqrt(x));
            *relTail = 0.0;
            return true;
        }
        if (x == 0.0) {
            *value = (3.0 * kHalfPi) / (4.0 * y * std::sqrt(y));
            *relTail = 0.0;
            return true;
        }
    }
    if (x == 0.0) {
        /* 零参数：R_D(0, y, z) 用 AGM 闭式（Carlson 1995 eq.47） */
        double xn = std::sqrt(y);
        double yn = std::sqrt(z);
        const double x0 = xn;
        const double y0 = yn;
        double sum = 0.0;
        double sumPow = 0.25;
        while (std::fabs(xn - yn) >= (2.7 * std::sqrt(XM_REAL_EPSILON)) * std::fabs(xn)) {
            const double t = std::sqrt(xn * yn);
            xn = 0.5 * (xn + yn);
            yn = t;
            sumPow *= 2.0;
            const double diff = xn - yn;
            sum += sumPow * diff * diff;
        }
        const double rf = kHalfPi / (xn + yn);
        /* ( ((x0+y0)/2)² − z ) / (z(y−z)) 的**无相消**改写 */
        double pt = (x0 + (3.0 * y0)) / (4.0 * z * (x0 + y0));
        pt -= sum / (z * (y - z));
        *value = pt * rf * 3.0;
        *relTail = 0.0;
        return true;
    }

    /* 缩放到 DD 友好量级（R5） */
    const double args[3] = {x, y, z};
    const ScalePlan sc = MakeScale(args, 3);
    x *= sc.factor;
    y *= sc.factor;
    z *= sc.factor;

    Dd xn{x, 0.0};
    Dd yn{y, 0.0};
    Dd zn{z, 0.0};
    const double a0 = (x + y + (3.0 * z)) / 5.0;
    Dd an{a0, 0.0};
    double spread = std::fabs(a0 - x);
    const double d1 = std::fabs(a0 - y);
    const double d2 = a0 - z;
    if (d1 > spread) {
        spread = d1;
    }
    if (d2 > spread) {
        spread = d2;
    }
    double q = kRdQ0 * spread * 1.2;
    double fn = 1.0;
    Dd sum{0.0, 0.0};
    Dd last{0.0, 0.0};
    int steps = 0;
    for (; steps < kMaxDupSteps; ++steps) {
        const Dd rz = DdSqrt(zn);
        Dd lambda;
        Dd nx;
        Dd ny;
        Dd nz;
        CarlsonDup(xn, yn, zn, &lambda, &nx, &ny, &nz);
        /* 累加项 t = fn/(√z (z+λ))：fn 是 2 的幂（精确），分母在 DD 里 */
        const Dd den = ddMul(rz, ddAdd(zn, lambda));
        last = ddDiv(Dd{fn, 0.0}, den);
        sum = ddAdd(sum, last);
        an = ddMulDouble(ddAdd(an, lambda), 0.25);
        xn = nx;
        yn = ny;
        zn = nz;
        fn *= 0.25;
        q *= 0.25;
        if (q < an.hi) {
            break;
        }
    }
    if (steps >= kMaxDupSteps) {
        return false;
    }
    *stepsOut = steps;
    /* 末级不变量 */
    const Dd xxd = ddDiv(ddMulDouble(ddSub(Dd{a0, 0.0}, Dd{x, 0.0}), fn), an);
    const Dd yyd = ddDiv(ddMulDouble(ddSub(Dd{a0, 0.0}, Dd{y, 0.0}), fn), an);
    const double xx = xxd.hi;
    const double yy = yyd.hi;
    const double zz = -(xx + yy) / 3.0;
    const double e2 = (xx * yy) - (6.0 * zz * zz);
    const double e3 = (((3.0 * xx * yy) - (8.0 * zz * zz)) * zz);
    const double e4 = 3.0 * ((xx * yy) - (zz * zz)) * zz * zz;
    const double e5 = xx * yy * zz * zz * zz;
    const double series = TerminalSeries(e2, e3, e4, e5);
    const Dd sqrtAn = DdSqrt(an);
    /* 末级主项：4^{−s}·R_D(x_s,y_s,z_s) ≈ fn·series/(an^{3/2}) */
    const Dd main = ddDiv(ddMulDouble(Dd{fn, 0.0}, series), ddMul(an, sqrtAn));
    *value = DdToDouble(ddAdd(main, ddMulDouble(sum, 3.0)));
    /* 回缩（R_D 齐次 c^{−3/2} ⇒ 原值 = 2^{+3m}·缩放值） */
    *value = std::ldexp(*value, 3 * sc.m);
    /* 尾项估计：累加级数按 4^{−n} 收敛 ⇒ 尾 ≈ 末项 / 3 */
    const double mainAbs = std::fabs(DdToDouble(main));
    const double lastAbs = std::fabs(DdToDouble(last));
    *relTail = (mainAbs + (3.0 * lastAbs)) > 0.0 ? ((3.0 * lastAbs) / (mainAbs + (3.0 * lastAbs)))
                                                   : 0.0;
    return true;
}

/// RJ 的 RC(1, 1+e) 辅助（RJ 迭代的累加项）
/// @param[in] e 增量（−1 < e；由 |E| < 1 的结构保证）
/// @return R_C(1, 1+e)
double RC1p(double e)
{
    if (e == 0.0) {
        return 1.0;
    }
    if (e > 0.0) {
        const double r = std::sqrt(e);
        return Atan(r) / r;
    }
    /* e ∈ (−1, 0)：R_C(1, 1+e) = atanh(√(−e)) / √(−e) */
    const double r = std::sqrt(-e);
    return Atanh(r) / r;
}

/// R_C(1, 1+E) 的**自适应**级数：1 − E/3 + E²/5 − E³/7 + …
/// @param[in] e 增量（|e| < 1 ⇒ 级数收敛）
/// @return R_C(1, 1+e)
/// @note 交替级数且项单调递减 ⇒ 无相消；求到末项 < 1e−18 为止（截断 < 0.01 ulp）。
double RC1pSeries(double e)
{
    double term = 1.0;
    double sum = 1.0;
    for (int k = 1; k <= 60; ++k) {
        term *= -e;
        const double add = term / static_cast<double>((2 * k) + 1);
        sum += add;
        if (std::fabs(add) < 1.0e-18) {
            break;
        }
    }
    return sum;
}

/// RJ 的内部实现
/// @param[in] x 第一参数（≥ 0）
/// @param[in] y 第二参数（≥ 0）
/// @param[in] z 第三参数（≥ 0）
/// @param[in] p 第四参数（> 0）
/// @param[out] value 结果
/// @param[out] relTail 累加级数尾项的相对估计
/// @param[out] stepsOut 迭代步数
/// @return 是否收敛
bool CarlsonRJCore(double x, double y, double z, double p, double* value, double* relTail,
                   int* stepsOut)
{
    *stepsOut = 1; /* 闭式特殊情形：一步的舍入量级 */
    /* 特殊情形（DLMF 19.20 §iii） */
    if (y == z) {
        if (y == p) {
            return CarlsonRDCore(x, y, y, value, relTail, stepsOut);
        }
    }
    if (z == p) {
        return CarlsonRDCore(x, y, z, value, relTail, stepsOut);
    }

    /* 缩放到 DD 友好量级（R5） */
    const double args[4] = {x, y, z, p};
    const ScalePlan sc = MakeScale(args, 4);
    x *= sc.factor;
    y *= sc.factor;
    z *= sc.factor;
    p *= sc.factor;

    Dd xn{x, 0.0};
    Dd yn{y, 0.0};
    Dd zn{z, 0.0};
    Dd pn{p, 0.0};
    const double a0 = (x + y + z + (2.0 * p)) / 5.0;
    Dd an{a0, 0.0};
    Dd delta = ddMul(ddMul(ddSub(pn, xn), ddSub(pn, yn)), ddSub(pn, zn));
    double spread = std::fabs(a0 - x);
    const double d1 = std::fabs(a0 - y);
    const double d2 = std::fabs(a0 - z);
    const double d3 = std::fabs(a0 - p);
    if (d1 > spread) {
        spread = d1;
    }
    if (d2 > spread) {
        spread = d2;
    }
    if (d3 > spread) {
        spread = d3;
    }
    const double q0 = kRjQ0 * spread;
    double fmn = 1.0;
    Dd sum{0.0, 0.0};
    Dd last{0.0, 0.0};
    int steps = 0;
    for (; steps < kMaxDupSteps; ++steps) {
        const Dd rx = DdSqrt(xn);
        const Dd ry = DdSqrt(yn);
        const Dd rz = DdSqrt(zn);
        const Dd rp = DdSqrt(pn);
        const Dd dn = ddMul(ddMul(ddAdd(rp, rx), ddAdd(rp, ry)), ddAdd(rp, rz));
        /* en = delta/dn²：写成 (delta/dn)/dn ⇒ 避免 dn² 自身下溢时出现 0/0
           （dn² 与 delta 都 ~A³；A 极小时两者可同时下溢 ⇒ 0/0 = NaN）。 */
        const Dd en = ddDiv(ddDiv(delta, dn), dn);
        const double enh = en.hi;
        double term = 0.0;
        if (enh < -0.5) {
            /* 1+E 接近 0（甚至为负）⇒ 直接算会相消 ⇒ 用无相消的等价式
               1+E = 2√p·(p + √x(√y+√z) + √y√z) / ((√p+√x)(√p+√y)(√p+√z)) */
            const Dd inner =
                ddAdd(pn, ddAdd(ddMul(rx, ddAdd(ry, rz)), ddMul(ry, rz)));
            const Dd b = ddDiv(ddMul(ddMulDouble(rp, 2.0), inner), dn);
            term = CarlsonRC(1.0, b.hi);
        } else if (std::fabs(enh) < 0.25) {
            /* |E| 小时用自适应级数 R_C(1,1+E) = 1 − E/3 + E²/5 − E³/7 + …（无相消） */
            term = RC1pSeries(enh);
        } else {
            term = RC1p(enh);
        }
        last = ddMulDouble(ddDiv(Dd{fmn, 0.0}, dn), term);
        sum = ddAdd(sum, last);
        Dd lambda;
        Dd nx;
        Dd ny;
        Dd nz;
        CarlsonDup(xn, yn, zn, &lambda, &nx, &ny, &nz);
        an = ddMulDouble(ddAdd(an, lambda), 0.25);
        fmn *= 0.25;
        if (fmn * q0 < an.hi) {
            break;
        }
        xn = nx;
        yn = ny;
        zn = nz;
        pn = ddMulDouble(ddAdd(pn, lambda), 0.25);
        delta = ddMulDouble(delta, 0.015625); /* /64 */
    }
    if (steps >= kMaxDupSteps) {
        return false;
    }
    *stepsOut = steps;
    const Dd xxd = ddDiv(ddMulDouble(ddSub(Dd{a0, 0.0}, Dd{x, 0.0}), fmn), an);
    const Dd yyd = ddDiv(ddMulDouble(ddSub(Dd{a0, 0.0}, Dd{y, 0.0}), fmn), an);
    const Dd zzd = ddDiv(ddMulDouble(ddSub(Dd{a0, 0.0}, Dd{z, 0.0}), fmn), an);
    const double xx = xxd.hi;
    const double yy = yyd.hi;
    const double zz = zzd.hi;
    const double pp = (-xx - yy - zz) / 2.0;
    const double e2 = (xx * yy) + (xx * zz) + (yy * zz) - (3.0 * pp * pp);
    const double e3 = (xx * yy * zz) + (2.0 * e2 * pp) + (4.0 * pp * pp * pp);
    const double e4 = ((2.0 * xx * yy * zz) + (e2 * pp) + (3.0 * pp * pp * pp)) * pp;
    const double e5 = xx * yy * zz * pp * pp;
    const double series = TerminalSeries(e2, e3, e4, e5);
    const Dd sqrtAn = DdSqrt(an);
    /* 末级主项：4^{−s}·R_J(x_s,y_s,z_s,p_s) ≈ (fmn/(an^{3/2}))·series */
    const Dd main = ddMulDouble(ddDiv(Dd{fmn, 0.0}, ddMul(an, sqrtAn)), series);
    *value = DdToDouble(ddAdd(main, ddMulDouble(sum, 6.0)));
    /* 回缩（R_J 齐次 c^{−3/2} ⇒ 原值 = 2^{+3m}·缩放值） */
    *value = std::ldexp(*value, 3 * sc.m);
    const double mainAbs = std::fabs(DdToDouble(main));
    const double lastAbs = std::fabs(DdToDouble(last));
    *relTail = (mainAbs + (6.0 * lastAbs)) > 0.0 ? ((6.0 * lastAbs) / (mainAbs + (6.0 * lastAbs)))
                                                  : 0.0;
    return true;
}

} /* namespace */

XmStatus XmSpecial_CarlsonRF(double x, double y, double z, double* value, XmErrBound* err)
{
    const XmStatus pre = GuardNonNegative(value, err, x, y, z);
    if (pre != XM_OK) {
        return pre;
    }
    double v = 0.0;
    double tail = 0.0;
    int steps = 0;
    if (!CarlsonRFCore(x, y, z, &v, &tail, &steps)) {
        return XM_NUMERIC;
    }
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }
    *value = v;
    *err = IterationBound(steps, tail, v);
    return XM_OK;
}

XmStatus XmSpecial_CarlsonRD(double x, double y, double z, double* value, XmErrBound* err)
{
    const XmStatus pre = GuardNonNegative(value, err, x, y, z);
    if (pre != XM_OK) {
        return pre;
    }
    if (z == 0.0) {
        return XM_DOMAIN; /* R_D 的 z 有 3/2 次幂 ⇒ z = 0 时被积函数不可积 */
    }
    double v = 0.0;
    double tail = 0.0;
    int steps = 0;
    if (!CarlsonRDCore(x, y, z, &v, &tail, &steps)) {
        return XM_NUMERIC;
    }
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }
    *value = v;
    *err = IterationBound(steps, tail, v);
    return XM_OK;
}

XmStatus XmSpecial_CarlsonRJ(double x, double y, double z, double p, double* value, XmErrBound* err)
{
    const XmStatus pre = GuardNonNegative(value, err, x, y, z);
    if (pre != XM_OK) {
        return pre;
    }
    if (Xm_IsNaN(p) || !(p > 0.0)) {
        return (Xm_IsNaN(p)) ? XM_BAD_PARAM : XM_DOMAIN;
    }
    double v = 0.0;
    double tail = 0.0;
    int steps = 0;
    if (!CarlsonRJCore(x, y, z, p, &v, &tail, &steps)) {
        return XM_NUMERIC;
    }
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }
    *value = v;
    *err = IterationBound(steps, tail, v);
    return XM_OK;
}
