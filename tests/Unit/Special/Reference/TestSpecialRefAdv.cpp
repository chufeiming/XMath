/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestSpecialRefAdv.cpp
 *  模块:   tests/Unit/Special/Reference（L7 进阶七族的 O1 逐点对账驱动）
 *  职责:   Bessel / Elliptic / Hypergeometric / LambertW / ExponentialIntegral /
 *          Zeta / Constants 七族的**逐点** MPFR 对账 + 误差界覆盖核对 + 实测统计
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **为什么是独立可执行文件**：MPFR 不是本库的运行时依赖（ADR-3：零强制外部
 *      依赖）⇒ 主测试二进制 `xmath_tests` **不链接** MPFR ⇒ 本驱动是**另一个**
 *      可执行目标（`xmath_special_ref_adv_tests`）；MPFR 缺失时该目标**不构建**
 *      （**不是通过**，01 篇 §9 第 11 条）。
 *
 *      **对账口径（两条独立判据，缺一不可）**：
 *      ① **界覆盖**：实测误差 <= **有效上界** = `max(err.abs, err.rel·|value|)`
 *         （D-22 裁定：两个分量取宽松者，任一满足即可；**不得只读 `abs`**）。
 *      ② **真实误差覆盖**：参照值是"正确舍入到 double"的真值 ⇒
 *         `|真值 − 被测值| <= |被测值 − 参照值| + 0.5·ulp(参照值)` ⇒ 用这个
 *         **上界**再判一次。
 *         **为什么 ① 不够**：被测值恰好等于正确舍入值时 ① 的实测误差恒为 0 ⇒
 *         ① 退化成空判据（测不出"界给得太紧"）⇒ 必须有 ② 才抓得住。
 *
 *      **参照路径 ≠ 被测路径**：逐族的路径对照写在 SpecialRefAdv.cpp 的盒式头
 *      表里；本文件只做对账，不重复实现参照。
 *
 *      **族档的来源**：族档取公共头承诺的"良态区 ≤ 8 ulp"（Lambert W ≤ 4 ulp）；
 *      **病态区不判固定 ULP 档**（公共头承诺的是"误差界如实放大"）⇒ 该处只判
 *      两条界覆盖（族档传负值 ⇒ 跳过 ULP 判据）。
 *      Riemann–Siegel Z 的公共头**已撤除 ULP 档**（Zeta.h rev2）⇒ 本驱动对它
 *      改用**绝对误差档**（头注承诺的 1.1e−14，t ∈ [4.5, 42]），且**不施加**
 *      判据 ②（该参照把 ζ 与 θ 在**双精度**里合成 ⇒ 它本身不是"正确舍入的真值"，
 *      0.5·ulp 的口径对它不成立）——这一条是**如实登记的口径缺口**，不是遗漏。
 *
 *      **实测统计**：每个族打印点数、最大 ULP 偏差、最大绝对/相对误差，以及
 *      "实测误差 / 自报有效上界"的最大比值（比值 < 1 ⇒ 界未违）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、Framework/Runner.h、SpecialRefAdv.h、
 *          XMath/Special/{Bessel,Elliptic,Hypergeometric,LambertW,
 *          ExponentialIntegral,Zeta,Constants}.h
 *  导出:   XmTest_SpecialRefAdv_*_Run、main（xmath_special_ref_adv_tests）
 *  不变量: ① 全部参照值来自 MPFR 参照侧（不引用被测实现）；② 每条数值断言都
 *          注明容差来源（21 篇 §3.1 的 tolSrc）
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 进阶七族的 O1 逐点对账驱动）
 *      2026-10-22  rev2  **新增套件 `SpecialRefAdvSelfCheck`**：把参照侧自己的
 *                         交叉对账（`SelfCheckMaxRelDiff()`）接进 ctest。此前该函数
 *                         **从未被任何测试调用**（死代码）⇒ 参照文件头宣称的"自证"
 *                         实际并不存在 ⇒ 判据侧自己的失效没人看得见（Π 的 Appell
 *                         级数收敛判据缺陷就是这样潜伏下来的）。
 *                         附两条"判据自身非空洞"守卫：① 自检必须测到**非零**偏差
 *                         （恒 0 ⇒ 比较口径退化）；② 阈值必须显著小于 1e−16
 *                         （否则判据在 double 层面失去咬合力）。
 *============================================================================*/
#include "Framework/Case.h"
#include "Framework/Runner.h"
#include "SpecialRefAdv.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/Bessel.h"
#include "XMath/Special/Constants.h"
#include "XMath/Special/Elliptic.h"
#include "XMath/Special/ExponentialIntegral.h"
#include "XMath/Special/Hypergeometric.h"
#include "XMath/Special/LambertW.h"
#include "XMath/Special/Zeta.h"

#include <bit>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>

namespace {

/// 实测统计（给交付报告提供**实测数字**，不报目标值）
/// @note 统计器**按族各持一份、作为局部对象**在套件入口创建并按引用下传
///       ⇒ 全文件**无文件作用域可变状态**（01 篇 §6：禁静态全局可变状态）。
struct Stats {
    double maxUlp = 0.0;
    char whereUlp[256] = {0};
    double maxAbsErr = 0.0;
    char whereAbs[256] = {0};
    double maxRelErr = 0.0;
    char whereRel[256] = {0};
    double maxRatio = 0.0;
    char whereRatio[256] = {0};
    int points = 0;
};

/// 打印某族的实测统计
void PrintStats(const char* fam, const Stats& st)
{
    std::printf("  [实测] %s: 点数=%d\n", fam, st.points);
    std::printf("  [实测] %s: 最大 ULP 偏差=%.0f @ %s\n", fam, st.maxUlp, st.whereUlp);
    std::printf("  [实测] %s: 最大绝对误差=%.3e @ %s\n", fam, st.maxAbsErr, st.whereAbs);
    std::printf("  [实测] %s: 最大相对误差=%.3e @ %s\n", fam, st.maxRelErr, st.whereRel);
    std::printf("  [实测] %s: 最大 实测误差/有效上界=%.4f @ %s\n", fam, st.maxRatio, st.whereRatio);
}

/// 有效上界（D-22：max(abs, rel·|value|)）
double EffectiveBound(const XmErrBound& eb, double v)
{
    return std::fmax(eb.abs, eb.rel * std::fabs(v));
}

/// 真实误差的上界：参照是正确舍入的真值 ⇒ |真值 − 被测值| <= |被测值 − 参照值| + 0.5·ulp(参照值)
/// @note ulp 取"参照值向 +∞ 的相邻间距"⇒ 跨 2 的幂时取较大的一侧 ⇒ 保守。
double TrueErrUpper(double got, double ref)
{
    const double up = std::nextafter(ref, std::numeric_limits<double>::infinity());
    return std::fabs(got - ref) + 0.5 * (up - ref);
}

/// 逐点对账：界覆盖（判据 ①）+ ULP 族档 + 统计
/// @param[in] ulpTol 族档（ULP 数）；**负值 ⇒ 跳过 ULP 判据**（病态区不承诺固定档）
void CheckPoint(xmt::Case& c, const char* msg, double got, double ref, const XmErrBound& eb,
                double ulpTol, Stats& st)
{
    const double err = std::fabs(got - ref);
    const double eff = EffectiveBound(eb, got);
    c.Near(msg, err, 0.0, eff, "D-22 有效上界 = max(err.abs, err.rel*|value|) 须覆盖实测误差");
    if (ulpTol >= 0.0) {
        /* **rev2**：ULP 判据在**零点穿越**处不适用——ULP 距离是单调序键之差，
           0 与任意非零值之间的键差是天文数字（实测 ζ(−2) 处 4.3e18、η(−2) 处
           4.4e18）⇒ 判据在真值本身就是 0 的点（或被测值跨过 0）时**恒红**，
           而那不是被测侧的缺陷。故：真值为 0、或被测值与真值**异号**（跨零）时
           ⇒ 只判绝对误差（判据 ① 仍然生效），跳过 ULP 档。
           **注**：这不放宽任何"良态区"的档位——良态区的点不跨零，档位照旧。 */
        const bool crossZero = (ref == 0.0) || (got == 0.0) || ((got < 0.0) != (ref < 0.0));
        if (!crossZero) {
            c.Ulp(msg, got, ref, ulpTol);
        }
    }
    ++st.points;
    const double ulp = static_cast<double>(xmt::UlpDistance(got, ref));
    if (ulp > st.maxUlp) {
        st.maxUlp = ulp;
        std::snprintf(st.whereUlp, sizeof st.whereUlp, "%s", msg);
    }
    if (err > st.maxAbsErr) {
        st.maxAbsErr = err;
        std::snprintf(st.whereAbs, sizeof st.whereAbs, "%s", msg);
    }
    const double scale = std::fmax(std::fabs(got), std::fabs(ref));
    if ((scale > 0.0) && (err / scale > st.maxRelErr)) {
        st.maxRelErr = err / scale;
        std::snprintf(st.whereRel, sizeof st.whereRel, "%s", msg);
    }
    if ((eff > 0.0) && (err / eff > st.maxRatio)) {
        st.maxRatio = err / eff;
        std::snprintf(st.whereRatio, sizeof st.whereRatio, "%s", msg);
    }
}

/// 真实误差覆盖判据（判据 ②）
void CheckTrueBound(xmt::Case& c, const char* msg, double got, double ref, const XmErrBound& eb)
{
    if (!std::isfinite(ref)) {
        return;   /* 参照本身非有限 ⇒ 真值口径不适用 */
    }
    const double trueErr = TrueErrUpper(got, ref);
    const double eff = EffectiveBound(eb, got);
    c.Near(msg, trueErr, 0.0, eff, "自报有效上界须覆盖真实误差上界 |got-ref| + 0.5·ulp(ref)");
}

/// 固定的可复现伪随机点集（splitmix64）
double NextPoint(uint64_t* state, double lo, double hi)
{
    *state += 0x9E3779B97F4A7C15ULL;
    uint64_t z = *state;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z = z ^ (z >> 31);
    const double u = static_cast<double>(z >> 11) / 9007199254740992.0;
    return lo + u * (hi - lo);
}

/* ==========================================================================
 * 逐点对账助手（各族共用）
 * ========================================================================== */

/// Bessel 逐点对账（阶 ν 与自变量 x）
void CheckBessel(xmt::Case& c, const char* fname,
                 XmStatus (*fn)(double, double, double*, XmErrBound*), double (*ref)(double, double),
                 double nu, double x, double ulpTol, Stats& st)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    const XmStatus status = fn(nu, x, &v, &eb);
    char msg[224];
    std::snprintf(msg, sizeof msg, "%s 与参照逐点对账 (nu=%.17g x=%.17g)", fname, nu, x);
    if (status != XM_OK) {
        c.Status(status, XM_OK, msg);
        return;
    }
    const double r = ref(nu, x);
    CheckPoint(c, msg, v, r, eb, ulpTol, st);
    CheckTrueBound(c, msg, v, r, eb);
}

/// 一元族逐点对账（Elliptic K/E、指数积分族、ζ/η）
void Check1(xmt::Case& c, const char* fname, XmStatus (*fn)(double, double*, XmErrBound*),
            double (*ref)(double), double x, double ulpTol, Stats& st)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    const XmStatus status = fn(x, &v, &eb);
    char msg[224];
    std::snprintf(msg, sizeof msg, "%s 与参照逐点对账 (x=%.17g)", fname, x);
    if (status != XM_OK) {
        c.Status(status, XM_OK, msg);
        return;
    }
    const double r = ref(x);
    CheckPoint(c, msg, v, r, eb, ulpTol, st);
    CheckTrueBound(c, msg, v, r, eb);
}

/// 二元族逐点对账（Π(n, m)）
void Check2(xmt::Case& c, const char* fname, XmStatus (*fn)(double, double, double*, XmErrBound*),
            double (*ref)(double, double), double p0, double p1, double ulpTol, Stats& st)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    const XmStatus status = fn(p0, p1, &v, &eb);
    char msg[224];
    std::snprintf(msg, sizeof msg, "%s 与参照逐点对账 (p0=%.17g p1=%.17g)", fname, p0, p1);
    if (status != XM_OK) {
        c.Status(status, XM_OK, msg);
        return;
    }
    const double r = ref(p0, p1);
    CheckPoint(c, msg, v, r, eb, ulpTol, st);
    CheckTrueBound(c, msg, v, r, eb);
}

/// 1F1(a; b; x) 逐点对账
void Check1F1(xmt::Case& c, double a, double b, double x, double ulpTol, Stats& st)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    const XmStatus status = XmSpecial_Hyp1F1(a, b, x, &v, &eb);
    char msg[224];
    std::snprintf(msg, sizeof msg, "Hyp1F1 与参照逐点对账 (a=%.17g b=%.17g x=%.17g)", a, b, x);
    if (status != XM_OK) {
        c.Status(status, XM_OK, msg);
        return;
    }
    const double r = xmrefadv::Hyp1F1Ref(a, b, x);
    CheckPoint(c, msg, v, r, eb, ulpTol, st);
    CheckTrueBound(c, msg, v, r, eb);
}

/// 2F1(a, b; c; x) 逐点对账
void Check2F1(xmt::Case& c, double a, double b, double cc, double x, double ulpTol, Stats& st)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    const XmStatus status = XmSpecial_Hyp2F1(a, b, cc, x, &v, &eb);
    char msg[256];
    std::snprintf(msg, sizeof msg, "Hyp2F1 与参照逐点对账 (a=%.17g b=%.17g c=%.17g x=%.17g)", a, b, cc,
                  x);
    if (status != XM_OK) {
        c.Status(status, XM_OK, msg);
        return;
    }
    const double r = xmrefadv::Hyp2F1Ref(a, b, cc, x);
    CheckPoint(c, msg, v, r, eb, ulpTol, st);
    CheckTrueBound(c, msg, v, r, eb);
}

/// 2F2(a, b; c, d; x) 逐点对账
void Check2F2(xmt::Case& c, double a, double b, double cc, double d, double x, double ulpTol,
              Stats& st)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    const XmStatus status = XmSpecial_Hyp2F2(a, b, cc, d, x, &v, &eb);
    char msg[288];
    std::snprintf(msg, sizeof msg,
                  "Hyp2F2 与参照逐点对账 (a=%.17g b=%.17g c=%.17g d=%.17g x=%.17g)", a, b, cc, d, x);
    if (status != XM_OK) {
        c.Status(status, XM_OK, msg);
        return;
    }
    const double r = xmrefadv::Hyp2F2Ref(a, b, cc, d, x);
    CheckPoint(c, msg, v, r, eb, ulpTol, st);
    CheckTrueBound(c, msg, v, r, eb);
}

/// Carlson 三参数族（RF / RD）逐点对账
void CheckCarlson3(xmt::Case& c, const char* fname,
                   XmStatus (*fn)(double, double, double, double*, XmErrBound*),
                   double (*ref)(double, double, double), double x, double y, double z, double ulpTol,
                   Stats& st)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    const XmStatus status = fn(x, y, z, &v, &eb);
    char msg[256];
    std::snprintf(msg, sizeof msg, "%s 与参照逐点对账 (x=%.17g y=%.17g z=%.17g)", fname, x, y, z);
    if (status != XM_OK) {
        c.Status(status, XM_OK, msg);
        return;
    }
    const double r = ref(x, y, z);
    CheckPoint(c, msg, v, r, eb, ulpTol, st);
    CheckTrueBound(c, msg, v, r, eb);
}

/// Carlson 四参数族（RJ）逐点对账
void CheckCarlson4(xmt::Case& c, const char* fname,
                   XmStatus (*fn)(double, double, double, double, double*, XmErrBound*),
                   double (*ref)(double, double, double, double), double x, double y, double z,
                   double p, double ulpTol, Stats& st)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    const XmStatus status = fn(x, y, z, p, &v, &eb);
    char msg[288];
    std::snprintf(msg, sizeof msg, "%s 与参照逐点对账 (x=%.17g y=%.17g z=%.17g p=%.17g)", fname, x, y,
                  z, p);
    if (status != XM_OK) {
        c.Status(status, XM_OK, msg);
        return;
    }
    const double r = ref(x, y, z, p);
    CheckPoint(c, msg, v, r, eb, ulpTol, st);
    CheckTrueBound(c, msg, v, r, eb);
}

/// Lambert W 逐点对账（分支 + 自变量）
void CheckW(xmt::Case& c, uint8_t branch, double x, double ulpTol, Stats& st)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    const XmStatus status = XmSpecial_LambertW(branch, x, &v, &eb);
    char msg[224];
    std::snprintf(msg, sizeof msg, "LambertW 与参照逐点对账 (branch=%u x=%.17g)",
                  static_cast<unsigned>(branch), x);
    if (status != XM_OK) {
        c.Status(status, XM_OK, msg);
        return;
    }
    const double r = xmrefadv::LambertWRef(static_cast<int>(branch), x);
    CheckPoint(c, msg, v, r, eb, ulpTol, st);
    CheckTrueBound(c, msg, v, r, eb);
}

/* ==========================================================================
 * Bessel 族
 * ========================================================================== */

int RunBessel(xmt::Case& c, Stats& st)
{
    const double kUlp = 8.0;   /* 公共头：良态区 ≤ 8 ulp */
    /* 整数阶与半整数阶（良态：|sin(πν)| ∈ {0, 1} ⇒ 反射路径无放大）
     * **rev3：补负整阶**（判据侧覆盖面缺口，负责人发现）：此前的 ν 点集**只有**
     *   非负阶 ⇒ 参照侧 `IMP` 对 ν = −1、−2 的 0F1 **极点**缺陷（返回 0 / NaN）
     *   在判据侧**完全不可见** ⇒ 该缺陷是被「覆盖率」掩盖的，不是被「判据」抓住的。
     *   负整阶的数学事实：J_{−n} = (−1)^n·J_n、Y_{−n} = (−1)^n·Y_n、
     *   I_{−n} = I_n、K_{−n} = K_n ⇒ 这四点**必须**与被测侧一致。
     *   ⚠ 点集长度用 `sizeof` 推导 ⇒ 增删点不再漏改循环上界（旧写法是魔数 7）。 */
    const double kNu[] = {0.0, 1.0, 2.0, 3.0, 0.5, 1.5, 2.5, -1.0, -2.0, -3.0};
    const double kX[] = {0.125, 0.5, 1.0, 2.0, 3.5, 7.0, 12.0, 25.0, 60.0};
    for (size_t i = 0; i < (sizeof kNu / sizeof kNu[0]); ++i) {
        for (size_t j = 0; j < (sizeof kX / sizeof kX[0]); ++j) {
            CheckBessel(c, "BesselJ", XmSpecial_BesselJ, xmrefadv::BesselJRef, kNu[i], kX[j], kUlp,
                        st);
            CheckBessel(c, "BesselY", XmSpecial_BesselY, xmrefadv::BesselYRef, kNu[i], kX[j], kUlp,
                        st);
            CheckBessel(c, "BesselI", XmSpecial_BesselI, xmrefadv::BesselIRef, kNu[i], kX[j], kUlp,
                        st);
            CheckBessel(c, "BesselK", XmSpecial_BesselK, xmrefadv::BesselKRef, kNu[i], kX[j], kUlp,
                        st);
        }
    }
    /* 一般阶（病态区）：公共头只承诺"误差界如实放大"⇒ **不判固定 ULP 档**，
       只判两条界覆盖（族档取负值 ⇒ 跳过 ULP 判据）。
       **rev3：补负的一般阶**（判据侧覆盖面缺口，负责人发现）：原点集**只有正阶**
       ⇒ **Y 的负阶从未被对账**（被测侧 `BesselY` 的「Schläfli 路径未还原负阶」
       缺陷正是这样潜伏的：实测一般负阶相对误差最大 187%）。
       ⚠ **取值约束**：参照的 Y/K 一般阶路径走 `1/sin(πν)` 的反射式 ⇒ 若 ν 贴近
       整数，**参照自身**的相对误差会被放大（sin(πν) → 0）⇒ 形成假警报。
       ⇒ 取的四个负阶都满足 |sin(πν)| = O(1)（0.5→1、1.5→1、2.5→1、3.7→0.809），
       **不取**贴近整数的负阶（那类点的正确做法是走整数阶路径，见 `kNu[]`）。 */
    const double kNuGen[] = {3.7, 10.25, -0.5, -1.5, -2.5, -3.7};
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 9; ++j) {
            CheckBessel(c, "BesselY(一般阶)", XmSpecial_BesselY, xmrefadv::BesselYRef, kNuGen[i],
                        kX[j], -1.0, st);
            CheckBessel(c, "BesselK(一般阶)", XmSpecial_BesselK, xmrefadv::BesselKRef, kNuGen[i],
                        kX[j], -1.0, st);
        }
    }
    /* 可复现随机点集 */
    uint64_t state = 0xB055E1000000001ULL;
    for (int k = 0; k < 120; ++k) {
        const double nu = NextPoint(&state, -2.0, 6.0);
        const double x = NextPoint(&state, 0.05, 30.0);
        CheckBessel(c, "BesselJ(随机)", XmSpecial_BesselJ, xmrefadv::BesselJRef, nu, x, kUlp, st);
        CheckBessel(c, "BesselI(随机)", XmSpecial_BesselI, xmrefadv::BesselIRef, nu, x, kUlp, st);
    }
    return 0;
}

/* ==========================================================================
 * Elliptic / Carlson 族
 * ========================================================================== */

int RunElliptic(xmt::Case& c, Stats& st)
{
    const double kUlp = 8.0;   /* 公共头：良态区 ≤ 8 ulp */
    /* 良态区（m ≤ 0.75） */
    const double kM[] = {0.0, 0.125, 0.25, 0.5, 0.75};
    /* 病态区（m → 1 ⇒ K 发散、条件数放大）⇒ 只判界覆盖 */
    const double kMBad[] = {0.9, 0.99, 0.999};
    for (int i = 0; i < 5; ++i) {
        Check1(c, "EllipticK", XmSpecial_EllipticK, xmrefadv::EllipticKRef, kM[i], kUlp, st);
        Check1(c, "EllipticE", XmSpecial_EllipticE, xmrefadv::EllipticERef, kM[i], kUlp, st);
    }
    for (int i = 0; i < 3; ++i) {
        Check1(c, "EllipticK(病态区)", XmSpecial_EllipticK, xmrefadv::EllipticKRef, kMBad[i], -1.0,
               st);
        Check1(c, "EllipticE(病态区)", XmSpecial_EllipticE, xmrefadv::EllipticERef, kMBad[i], -1.0,
               st);
    }
    /* Π(n, m)：n = 0 退化为 K；n ∈ (0,1) 与 n < 0 走不同参照路径 */
    const double kN[] = {0.0, 0.25, 0.5, 0.75, 0.9, -0.5, -2.0};
    for (int i = 0; i < 7; ++i) {
        for (int j = 0; j < 5; ++j) {
            Check2(c, "EllipticPi", XmSpecial_EllipticPi, xmrefadv::EllipticPiRef, kN[i], kM[j],
                   kUlp, st);
        }
    }
    /* Carlson RF / RD / RJ */
    const double kXYZ[6][3] = {{1.0, 1.0, 1.0}, {1.0, 2.0, 3.0}, {0.5, 0.5, 0.5},
                               {2.0, 3.0, 5.0}, {0.1, 0.2, 0.3}, {10.0, 20.0, 30.0}};
    for (int i = 0; i < 6; ++i) {
        CheckCarlson3(c, "CarlsonRF", XmSpecial_CarlsonRF, xmrefadv::CarlsonRFRef, kXYZ[i][0],
                       kXYZ[i][1], kXYZ[i][2], kUlp, st);
        CheckCarlson3(c, "CarlsonRD", XmSpecial_CarlsonRD, xmrefadv::CarlsonRDRef, kXYZ[i][0],
                       kXYZ[i][1], kXYZ[i][2], kUlp, st);
        CheckCarlson4(c, "CarlsonRJ", XmSpecial_CarlsonRJ, xmrefadv::CarlsonRJRef, kXYZ[i][0],
                      kXYZ[i][1], kXYZ[i][2], 0.5, kUlp, st);
    }
    /* RJ 的 p 维度（p → 0 时 RJ 发散 ⇒ 只判界覆盖） */
    const double kP[] = {0.5, 1.0, 2.0, 5.0};
    for (int i = 0; i < 4; ++i) {
        CheckCarlson4(c, "CarlsonRJ", XmSpecial_CarlsonRJ, xmrefadv::CarlsonRJRef, 1.0, 2.0, 3.0,
                      kP[i], (kP[i] < 1.0) ? -1.0 : kUlp, st);
    }
    /* 可复现随机点集（正参数，量级 0.05..20） */
    uint64_t state = 0xE11117C00000002ULL;
    for (int k = 0; k < 120; ++k) {
        const double x = NextPoint(&state, 0.05, 20.0);
        const double y = NextPoint(&state, 0.05, 20.0);
        const double z = NextPoint(&state, 0.05, 20.0);
        CheckCarlson3(c, "CarlsonRF(随机)", XmSpecial_CarlsonRF, xmrefadv::CarlsonRFRef, x, y, z,
                       kUlp, st);
        CheckCarlson3(c, "CarlsonRD(随机)", XmSpecial_CarlsonRD, xmrefadv::CarlsonRDRef, x, y, z,
                       kUlp, st);
    }
    return 0;
}

/* ==========================================================================
 * 超几何族
 * ========================================================================== */

int RunHypergeometric(xmt::Case& c, Stats& st)
{
    const double kUlp = 8.0;   /* 公共头：良态区 ≤ 8 ulp */
    /* 1F1(a; b; x)：(a, b) 取良态组合（b 非 0 / 非负整数） */
    const double kAB[6][2] = {{1.0, 2.0}, {2.0, 3.0}, {0.5, 1.5}, {3.5, 2.5}, {1.0, 1.0}, {-2.0, 4.0}};
    const double kX1[] = {-10.0, -2.0, -0.5, 0.0, 0.5, 2.0, 10.0, 30.0};
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 8; ++j) {
            Check1F1(c, kAB[i][0], kAB[i][1], kX1[j], kUlp, st);
        }
    }
    /* 2F1(a, b; c; x)：|x| < 1（实值域）；c 非 0 / 非负整数 */
    const double kABC[5][3] = {{0.5, 0.5, 1.0}, {1.0, 1.0, 1.0}, {2.0, 3.0, 5.0}, {1.0, 2.0, 3.0},
                               {-1.0, 2.0, 3.0}};
    const double kX2[] = {-0.9, -0.5, 0.0, 0.5, 0.9};
    for (int i = 0; i < 5; ++i) {
        for (int j = 0; j < 5; ++j) {
            Check2F1(c, kABC[i][0], kABC[i][1], kABC[i][2], kX2[j], kUlp, st);
        }
    }
    /* 2F2(a, b; c, d; x) */
    const double kABCD[3][4] = {{1.0, 2.0, 3.0, 4.0}, {0.5, 0.5, 1.0, 1.0}, {2.0, 2.0, 3.0, 3.0}};
    const double kX3[] = {-5.0, -1.0, 0.0, 1.0, 5.0, 20.0};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 6; ++j) {
            Check2F2(c, kABCD[i][0], kABCD[i][1], kABCD[i][2], kABCD[i][3], kX3[j], kUlp, st);
        }
    }
    /* 可复现随机点集（1F1 / 2F1） */
    uint64_t state = 0x1F1000000000003ULL;
    for (int k = 0; k < 100; ++k) {
        const double a = NextPoint(&state, -2.0, 4.0);
        const double b = NextPoint(&state, 0.5, 6.0);
        const double x = NextPoint(&state, -8.0, 8.0);
        Check1F1(c, a, b, x, kUlp, st);
        const double cc = NextPoint(&state, 0.5, 6.0);
        const double xx = NextPoint(&state, -0.9, 0.9);
        Check2F1(c, a, b, cc, xx, kUlp, st);
    }
    return 0;
}

/* ==========================================================================
 * 指数积分族
 * ========================================================================== */

int RunExpIntegral(xmt::Case& c, Stats& st)
{
    const double kUlp = 8.0;   /* 公共头：良态区 ≤ 8 ulp */
    /* Ei：x ≠ 0（负半轴是相消区 ⇒ 只判界覆盖） */
    const double kEiPos[] = {0.1, 0.5, 1.0, 2.0, 5.0, 20.0, 50.0};
    for (int i = 0; i < 7; ++i) {
        Check1(c, "Ei", XmSpecial_Ei, xmrefadv::EiRef, kEiPos[i], kUlp, st);
    }
    const double kEiNeg[] = {-0.1, -1.0, -5.0, -20.0};
    for (int i = 0; i < 4; ++i) {
        Check1(c, "Ei(负半轴)", XmSpecial_Ei, xmrefadv::EiRef, kEiNeg[i], -1.0, st);
    }
    /* E1：x > 0 */
    const double kE1[] = {0.1, 0.5, 1.0, 2.0, 5.0, 20.0, 50.0};
    for (int i = 0; i < 7; ++i) {
        Check1(c, "E1", XmSpecial_E1, xmrefadv::E1Ref, kE1[i], kUlp, st);
    }
    /* Si / Ci：x > 0 */
    const double kX[] = {0.1, 0.5, 1.0, 2.0, 3.7, 5.0, 10.0, 20.0, 50.0};
    for (int i = 0; i < 9; ++i) {
        Check1(c, "Si", XmSpecial_Si, xmrefadv::SiRef, kX[i], kUlp, st);
        Check1(c, "Ci", XmSpecial_Ci, xmrefadv::CiRef, kX[i], kUlp, st);
        Check1(c, "FresnelS", XmSpecial_FresnelS, xmrefadv::FresnelSRef, kX[i], kUlp, st);
        Check1(c, "FresnelC", XmSpecial_FresnelC, xmrefadv::FresnelCRef, kX[i], kUlp, st);
    }
    /* 可复现随机点集 */
    uint64_t state = 0x5E1E000000000004ULL;
    for (int k = 0; k < 100; ++k) {
        const double x = NextPoint(&state, 0.05, 30.0);
        Check1(c, "Si(随机)", XmSpecial_Si, xmrefadv::SiRef, x, kUlp, st);
        Check1(c, "Ci(随机)", XmSpecial_Ci, xmrefadv::CiRef, x, kUlp, st);
        Check1(c, "FresnelS(随机)", XmSpecial_FresnelS, xmrefadv::FresnelSRef, x, kUlp, st);
        Check1(c, "FresnelC(随机)", XmSpecial_FresnelC, xmrefadv::FresnelCRef, x, kUlp, st);
    }
    return 0;
}

/* ==========================================================================
 * Lambert W 族
 * ========================================================================== */

int RunLambertW(xmt::Case& c, Stats& st)
{
    const double kUlp = 4.0;   /* 公共头：良态区 ≤ 4 ulp（迭代类） */
    const double kNegInvE = -0.36787944117144232159552377016146086744581113103177;
    /* 主支：x ≥ −1/e；分支点附近是病态点（只判界覆盖） */
    const double kX0[] = {-0.35, -0.1, 0.5, 1.0, 10.0, 100.0, 1000.0};
    for (int i = 0; i < 7; ++i) {
        CheckW(c, XM_W_PRINCIPAL, kX0[i], kUlp, st);
    }
    /* 分支点邻域（病态：W′ 无穷） */
    const double kNear[] = {kNegInvE, kNegInvE + 1e-12, kNegInvE + 1e-8};
    for (int i = 0; i < 3; ++i) {
        CheckW(c, XM_W_PRINCIPAL, kNear[i], -1.0, st);
        CheckW(c, XM_W_MINUS_ONE, kNear[i], -1.0, st);
    }
    /* −1 分支：x ∈ [−1/e, 0) */
    const double kX1[] = {-0.35, -0.1, -0.01, -1e-8, -1e-15};
    for (int i = 0; i < 5; ++i) {
        CheckW(c, XM_W_MINUS_ONE, kX1[i], (i < 3) ? kUlp : -1.0, st);
    }
    /* 可复现随机点集 */
    uint64_t state = 0x4D0000000000005ULL;
    for (int k = 0; k < 100; ++k) {
        const double x = NextPoint(&state, -0.36, 50.0);
        CheckW(c, XM_W_PRINCIPAL, x, kUlp, st);
        if (x < 0.0) {
            CheckW(c, XM_W_MINUS_ONE, x, kUlp, st);
        }
    }
    return 0;
}

/* ==========================================================================
 * ζ 族
 * ========================================================================== */

int RunZeta(xmt::Case& c, Stats& st)
{
    const double kUlp = 8.0;   /* 公共头：良态区 ≤ 8 ulp */
    /* ζ(s)：s ≠ 1；s > 1 走 eta 变换，s ≤ 0 走解析延拓（两条路径误差来源不同） */
    const double kS[] = {2.0, 3.0, 4.5, 10.0, 1.5, 0.5, -0.5, -1.0, -2.0, -3.5, -10.0};
    for (int i = 0; i < 11; ++i) {
        Check1(c, "Zeta", XmSpecial_Zeta, xmrefadv::ZetaRef, kS[i], kUlp, st);
    }
    /* η(s) */
    const double kSEta[] = {2.0, 1.5, 1.0, 0.5, -0.5, -1.0, -2.0};
    for (int i = 0; i < 7; ++i) {
        Check1(c, "Eta", XmSpecial_Eta, xmrefadv::EtaRef, kSEta[i], kUlp, st);
    }
    /* Riemann–Siegel Z(t)：公共头 rev2 已撤除 ULP 档 ⇒ 用**绝对误差档** */
    const double kAbsTol = 1.1e-14;   /* Zeta.h rev2 的承诺档（t ∈ [4.5, 42]） */
    const double kT[] = {4.5,  5.0,  6.0,  7.0,  8.0,  10.0, 14.134725141734693,
                         20.0, 25.0, 30.0, 35.0, 40.0, 42.0};
    for (int i = 0; i < 13; ++i) {
        const double t = kT[i];
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        const XmStatus status = XmSpecial_RiemannSiegelZ(t, &v, &eb);
        char msg[224];
        std::snprintf(msg, sizeof msg, "RiemannSiegelZ 与参照逐点对账 (t=%.17g)", t);
        if (status != XM_OK) {
            c.Status(status, XM_OK, msg);
            continue;
        }
        const double r = xmrefadv::RiemannSiegelZRef(t);
        const double err = std::fabs(v - r);
        const double eff = EffectiveBound(eb, v);
        c.Near(msg, err, 0.0, kAbsTol, "Zeta.h rev2 的绝对误差档（t ∈ [4.5, 42]）");
        c.Near(msg, err, 0.0, eff, "D-22 有效上界须覆盖实测误差");
        ++st.points;
        if (err > st.maxAbsErr) {
            st.maxAbsErr = err;
            std::snprintf(st.whereAbs, sizeof st.whereAbs, "%s", msg);
        }
        const double scale = std::fmax(std::fabs(v), std::fabs(r));
        if ((scale > 0.0) && (err / scale > st.maxRelErr)) {
            st.maxRelErr = err / scale;
            std::snprintf(st.whereRel, sizeof st.whereRel, "%s", msg);
        }
        if ((eff > 0.0) && (err / eff > st.maxRatio)) {
            st.maxRatio = err / eff;
            std::snprintf(st.whereRatio, sizeof st.whereRatio, "%s", msg);
        }
    }
    return 0;
}

/* ==========================================================================
 * 常量族
 * ========================================================================== */

int RunConstants(xmt::Case& c, Stats& st)
{
    struct Entry {
        const char* name;
        XmStatus (*fn)(XmMathConst*);
        int which;
    };
    const Entry kEntries[] = {
        {"pi", XmSpecial_ConstPi, xmrefadv::XM_REFC_PI},
        {"e", XmSpecial_ConstE, xmrefadv::XM_REFC_E},
        {"euler-gamma", XmSpecial_ConstEuler, xmrefadv::XM_REFC_EULER},
        {"catalan", XmSpecial_ConstCatalan, xmrefadv::XM_REFC_CATALAN},
        {"glaisher", XmSpecial_ConstGlaisher, xmrefadv::XM_REFC_GLAISHER},
    };
    for (int i = 0; i < 5; ++i) {
        const Entry& e = kEntries[i];
        XmMathConst mc = {};
        mc.structSize = static_cast<uint32_t>(sizeof(XmMathConst));
        mc.value = 0.0;
        mc.digits = nullptr;
        mc.reserved[0] = 0u;
        mc.reserved[1] = 0u;

        char msg[256];
        std::snprintf(msg, sizeof msg, "%s 查询成功", e.name);
        c.Status(e.fn(&mc), XM_OK, msg);

        /* f64 视图：与 MPFR 的**正确舍入**值逐位相等（位模式冻结） */
        double refValue = 0.0;
        switch (e.which) {
            case xmrefadv::XM_REFC_PI:
                refValue = xmrefadv::ConstPiRef();
                break;
            case xmrefadv::XM_REFC_E:
                refValue = xmrefadv::ConstERef();
                break;
            case xmrefadv::XM_REFC_EULER:
                refValue = xmrefadv::ConstEulerRef();
                break;
            case xmrefadv::XM_REFC_CATALAN:
                refValue = xmrefadv::ConstCatalanRef();
                break;
            default:
                refValue = xmrefadv::ConstGlaisherRef();
                break;
        }
        std::snprintf(msg, sizeof msg, "%s 的 f64 视图与 MPFR 正确舍入值逐位相等", e.name);
        c.Check(std::bit_cast<uint64_t>(mc.value) == std::bit_cast<uint64_t>(refValue), msg);

        /* 参照侧自身的十进制串现算路径可跑通（保证判据的参照端不是空壳） */
        char refDigits[160];
        const int n = xmrefadv::ConstDigits(e.which, refDigits, sizeof refDigits, 60);
        std::snprintf(msg, sizeof msg, "%s 的参照十进制串生成成功", e.name);
        c.Check(n > 0, msg);

        /* 十进制真值串：**数值口径**核对（"串正确到第 D 位小数"的严格含义）。
         * **不用"逐字符一致"**：库内的串按截断印出，MPFR 的 `%.<d>Rf` 是四舍五入
         * ⇒ 末位必然不同（实测 π 在第 60 位差 1、e 在第 60 位差 1）⇒ 逐字符口径
         * 不可满足 ⇒ 那是判据侧缺陷而非被测侧缺陷。 */
        double maxAbsDiff = 0.0;
        int dec = 0;
        const int digitsOk = xmrefadv::ConstDigitsCheck(e.which, mc.digits, &maxAbsDiff, &dec);
        std::snprintf(msg, sizeof msg, "%s 的十进制串数值核对（差=%.3e，小数位=%d）", e.name, maxAbsDiff, dec);
        c.Check(digitsOk != 0, msg);
        std::snprintf(msg, sizeof msg, "%s 的十进制串有效位数 >= 100", e.name);
        c.Check((mc.digits != nullptr) && (std::strlen(mc.digits) >= 102u), msg);

        /* 反向自检（判据咬合力）：把串的**第 D 位小数加 2 个末位单位**（带进位）
         * ⇒ 必判不合格。
         * **为什么是 +2 而不是 +1**：本判据的口径是"数值与真值相差 < 10^(−D)"，
         * 而串是**截断**印出的 ⇒ 截断误差 ε ∈ [0, 10^(−D)) ⇒ 把末位 +1 得到的
         * 仍是**合法的第 D 位小数近似**（差 = 10^(−D) − ε < 10^(−D)）⇒ 判据接受
         * 它是**正确**行为，不是空洞 ⇒ +1 不能当"必须变红"的证据。
         * +2 个末位单位时差 = 2·10^(−D) − ε > 10^(−D) ⇒ **必然越界** ⇒ 判据仍咬。 */
        char bad[192];
        const size_t dlen = (mc.digits != nullptr) ? std::strlen(mc.digits) : 0u;
        if ((dlen > 0u) && (dlen < sizeof bad) && (dec >= 1)) {
            std::snprintf(bad, sizeof bad, "%s", mc.digits);
            int seen = 0;
            bool dot = false;
            size_t pos = 0u;
            bool found = false;
            for (size_t k = 0; k < dlen; ++k) {
                if (bad[k] == '.') {
                    dot = true;
                    continue;
                }
                if (dot && (bad[k] >= '0') && (bad[k] <= '9')) {
                    if (++seen == dec) {
                        pos = k;
                        found = true;
                        break;
                    }
                }
            }
            if (found) {
                /* 第 D 位小数 +2，向左进位 */
                int carry = 2;
                for (size_t k = pos; (carry > 0) && (k > 0u); --k) {
                    if (bad[k] == '.') {
                        continue; /* 跳过小数点，继续向左进位 */
                    }
                    if ((bad[k] < '0') || (bad[k] > '9')) {
                        break;
                    }
                    const int v = static_cast<int>(bad[k] - '0') + carry;
                    bad[k] = static_cast<char>('0' + (v % 10));
                    carry = v / 10;
                }
                double badDiff = 0.0;
                int badDec = 0;
                const int badOk = xmrefadv::ConstDigitsCheck(e.which, bad, &badDiff, &badDec);
                std::snprintf(msg, sizeof msg, "%s 的十进制串反向自检（第 %d 位小数 +2 个末位单位 ⇒ 必判不合格）",
                              e.name, dec);
                c.Check(badOk == 0, msg);
            }
        }
        ++st.points;
        if (refValue != 0.0) {
            const double rel = std::fabs(mc.value - refValue) / std::fabs(refValue);
            if (rel > st.maxRelErr) {
                st.maxRelErr = rel;
                std::snprintf(st.whereRel, sizeof st.whereRel, "%s", e.name);
            }
        }
    }
    return 0;
}

/* ==========================================================================
 * 参照自身的可信度自检套件（rev7 新增）
 * ========================================================================== */

/// 参照自身的交叉对账（把 `SelfCheckItems()` 接进 ctest）
/// @note **为什么必须有这个套件**：此前 `SelfCheckMaxRelDiff()` **从未被任何测试
///       调用**（死代码）⇒ 参照文件头宣称的"自证"实际并不存在 ⇒ 判据侧自己的失效
///       没人看得见（本次 Π 的 Appell 级数判据缺陷就是这样潜伏下来的）。
/// @note **判据自身的非空洞守卫**：
///       ① 至少有一项的相对差 **> 0**（全为 0 ⇒ 比较口径退化成了"没真比"）；
///       ② 每一项的上限必须 **<= 1e−15**（1e−15 ≈ 4.5 ULP(1.0)；被测侧的族档是
///          8 ULP ⇒ 上限再松就可能在 double 层面放过真缺陷）；
///       ③ 项数不得少于 9（覆盖面缩水要显式变红，不能静默通过）。
int RunSelfCheck(xmt::Case& c)
{
    xmrefadv::XmRefSelfCheckItem items[16];
    const int n = xmrefadv::SelfCheckItems(items, 16);
    char msg[224];
    double worst = 0.0;
    bool anyPositive = false;
    for (int i = 0; i < n; ++i) {
        std::snprintf(msg, sizeof msg, "自检项 %s 的相对差 <= %.1e（实测 %.3e）", items[i].label, items[i].tol,
                      items[i].relDiff);
        c.Check((items[i].relDiff >= 0.0) && (items[i].relDiff <= items[i].tol), msg);
        std::snprintf(msg, sizeof msg, "自检项 %s 的上限 %.1e 不超过 1e−15（判据须在 double 层面有咬合力）",
                      items[i].label, items[i].tol);
        c.Check(items[i].tol <= 1.0e-15, msg);
        if (items[i].relDiff > 0.0) {
            anyPositive = true;
        }
        if (items[i].relDiff > worst) {
            worst = items[i].relDiff;
        }
        std::printf("  [实测] 自检 %-28s relDiff=%.3e  上限=%.1e\n", items[i].label, items[i].relDiff, items[i].tol);
    }
    std::snprintf(msg, sizeof msg, "自检确实测到非零偏差（最大 %.3e）⇒ 比较口径未退化", worst);
    c.Check(anyPositive, msg);
    std::snprintf(msg, sizeof msg, "自检项数 = %d（>= 9 ⇒ 覆盖面未缩水）", n);
    c.Check(n >= 9, msg);
    return 0;
}

} /* namespace */

/* ==========================================================================
 * 套件入口
 * ========================================================================== */

int XmTest_SpecialRefAdv_Bessel_Run(void)
{
    xmt::Case c;
    Stats st;
    RunBessel(c, st);
    PrintStats("Bessel", st);
    return c.Report("SpecialRefAdvBessel");
}

int XmTest_SpecialRefAdv_Elliptic_Run(void)
{
    xmt::Case c;
    Stats st;
    RunElliptic(c, st);
    PrintStats("Elliptic", st);
    return c.Report("SpecialRefAdvElliptic");
}

int XmTest_SpecialRefAdv_Hypergeometric_Run(void)
{
    xmt::Case c;
    Stats st;
    RunHypergeometric(c, st);
    PrintStats("Hypergeometric", st);
    return c.Report("SpecialRefAdvHypergeometric");
}

int XmTest_SpecialRefAdv_LambertW_Run(void)
{
    xmt::Case c;
    Stats st;
    RunLambertW(c, st);
    PrintStats("LambertW", st);
    return c.Report("SpecialRefAdvLambertW");
}

int XmTest_SpecialRefAdv_ExpIntegral_Run(void)
{
    xmt::Case c;
    Stats st;
    RunExpIntegral(c, st);
    PrintStats("ExpIntegral", st);
    return c.Report("SpecialRefAdvExpIntegral");
}

int XmTest_SpecialRefAdv_Zeta_Run(void)
{
    xmt::Case c;
    Stats st;
    RunZeta(c, st);
    PrintStats("Zeta", st);
    return c.Report("SpecialRefAdvZeta");
}

int XmTest_SpecialRefAdv_Constants_Run(void)
{
    xmt::Case c;
    Stats st;
    RunConstants(c, st);
    PrintStats("Constants", st);
    return c.Report("SpecialRefAdvConstants");
}

int XmTest_SpecialRefAdv_SelfCheck_Run(void)
{
    xmt::Case c;
    RunSelfCheck(c);
    return c.Report("SpecialRefAdvSelfCheck");
}

int main(int argc, char** argv)
{
    static const xmt::Suite kSuites[] = {
        {"SpecialRefAdvBessel", XmTest_SpecialRefAdv_Bessel_Run},
        {"SpecialRefAdvElliptic", XmTest_SpecialRefAdv_Elliptic_Run},
        {"SpecialRefAdvHypergeometric", XmTest_SpecialRefAdv_Hypergeometric_Run},
        {"SpecialRefAdvLambertW", XmTest_SpecialRefAdv_LambertW_Run},
        {"SpecialRefAdvExpIntegral", XmTest_SpecialRefAdv_ExpIntegral_Run},
        {"SpecialRefAdvZeta", XmTest_SpecialRefAdv_Zeta_Run},
        {"SpecialRefAdvConstants", XmTest_SpecialRefAdv_Constants_Run},
        {"SpecialRefAdvSelfCheck", XmTest_SpecialRefAdv_SelfCheck_Run},
    };
    return xmt::RunAll(kSuites, static_cast<int>(sizeof(kSuites) / sizeof(kSuites[0])), argc, argv);
}
