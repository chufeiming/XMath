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
 *
 *      **★ 参照非有限 ⇒ 显式失败（rev12）**：`CheckTrueBound`（判据 ②）**不再**
 *      在参照非有限时静默 `return` ⇒ 改为**判红**。**为什么**：旧版的"跳过"让
 *      "真实误差覆盖"这一条判据在参照坏掉的点上**静默失效** ⇒ 判据口径退化 ⇒
 *      假绿（实测：上一轮修的 Hankel 渐近路径全 NaN，正是这样在 5 个点上被
 *      跳过的）。**合法奇异点不靠通用分支跳过**：它们由新套件
 *      `SpecialRefAdvSingular`（奇异点契约）**逐点显式登记**并各自断言
 *      （被测侧报 XM_DOMAIN + 参照侧报**非有限且形态正确**）。
 *
 *      **★ NaN 感知的聚合（rev12）**：`std::fmax(x, NaN) == x` ⇒ NaN 被**静默
 *      吞掉** ⇒ "取宽者"的界聚合会把 NaN 分量悄悄换成另一分量（界被**收紧**
 *      ⇒ 假绿方向）⇒ 判据侧全部聚合改用 `MaxNaNAware`（**传播** NaN）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、Framework/Runner.h、SpecialRefAdv.h、
 *          XMath/Special/{Bessel,Elliptic,Hypergeometric,LambertW,
 *          ExponentialIntegral,Zeta,Constants}.h
 *  导出:   XmTest_SpecialRefAdv_*_Run、main（xmath_special_ref_adv_tests）
 *  不变量: ① 全部参照值来自 MPFR 参照侧（不引用被测实现）；② 每条数值断言都
 *          注明容差来源（21 篇 §3.1 的 tolSrc）；③ **判据链上不存在"静默跳过"**
 *          （参照非有限 ⇒ 显式失败）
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
 *      2026-10-23  rev10 **新增套件 `SpecialRefAdvBesselRedLine`**（11 篇 §4.5
 *                         第 8 条的红线项）：网格 ν∈{0,±1e-3,±0.1,±1} ×
 *                         x∈10^{−8…3} 的对数网格（每十倍频程 2 点 ⇒ 161 点），
 *                         逐点与 MPFR 参照对账；**断言 ③**（相消区按
 *                         XM_ULP_ILLCOND ⇒ 判误差界：① 界覆盖真实误差、
 *                         ② 界不得虚松（≤ κ + 2×族档 ulp，κ 由参照侧独立算）、
 *                         ③ 非空洞守卫）；**断言 ④**（朴素反射反例必须被同一条
 *                         判据抓住 ⇒ 判据咬合力的证明）。
 *      2026-10-23  rev11 **补两条「补强」断言**（把红线原文的隐含要求显式化，
 *                         **只加严不放宽**）：**断言 ④-b**「反例必须打在**相消区**」
 *                         （原 `naiveHits > 0` 可被整数阶的 sin(πn)≈0 命中白拿 ⇒
 *                         相消区一个点没打到也照样绿 ⇒ 红线原文「否则说明测试没
 *                         打到相消区」没有落地）；**断言 ③-d**「误差界必须**随 κ
 *                         放大**」（原 ③-a 界覆盖 + ③-b 不虚松 ⇒ 一条**常数**界
 *                         也能同时满足 ⇒ "如实放大"未被证明）。
 *      2026-10-23  rev12 **判据级改造（负责人第二轮裁定）**：
 *                         ① **`CheckTrueBound` 的"参照非有限 ⇒ 静默跳过"改为
 *                         **显式失败**（判据链上不再有跳过口子）；合法奇异点改由
 *                         新套件 `SpecialRefAdvSingular` **逐点显式登记**并断言。
 *                         ② **全部聚合改 NaN 感知**（`MaxNaNAware`，传播 NaN）：
 *                         `EffectiveBound`、三处统计尺度 ⇒ NaN 界不再被"悄悄收紧"。
 *                         ③ **新套件 `SpecialRefAdvSingular`**：**33 条**奇异点契约
 *                         （被测侧 XM_DOMAIN + 参照侧非有限且形态正确；覆盖**全部
 *                         八族**：Bessel 5 / 椭圆 6 / Carlson 2 / 超几何 10 /
 *                         指数积分 5 / ζ 1 / Lambert W 4 + 1）、4 条"有定义但易被
 *                         误判为奇异"的反向守卫、**负控制**（NaN 参照 ⇒ 恰好 1 条
 *                         失败且恰好 1 条断言 ⇒ 证明判据不空洞）、NaN 处理自检。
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

/// NaN 感知的"取大者"（**显式传播 NaN**）
/// @param[in] a 左值
/// @param[in] b 右值
/// @return 任一操作数为 NaN ⇒ 返回 NaN；否则返回 `max(a,b)`
/// @note **为什么不能用 `std::fmax`**：IEEE 754 的 `fmax(x, NaN) == x` ⇒ NaN 被
///       **静默吞掉** ⇒ ① "取宽者"的界聚合会把 NaN 分量悄悄换成另一个分量 ⇒ 界被
///       **悄悄收紧** ⇒ **假绿方向**（被测实现若自报 NaN 界，判据反而更容易过）；
///       ② 统计用的尺度也会失真。⇒ 本助手**传播** NaN ⇒ 任何 NaN 都会一路传到
///       断言并**变红**（`!(x <= NaN)` 恒真 ⇒ `Near`/`Check` 必判失败）。
double MaxNaNAware(double a, double b)
{
    if (std::isnan(a) || std::isnan(b)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return std::fmax(a, b);
}

/// 有效上界（D-22：max(abs, rel·|value|)）
/// @note **NaN 显式处理（rev12）**：旧版 `std::fmax(eb.abs, eb.rel·|v|)` ⇒ 若
///       `eb.abs` 是 NaN（被测实现自报了 NaN 界），`fmax` 会把它换成 rel 分量 ⇒
///       **界被悄悄收紧** ⇒ 判据更可能"通过" ⇒ **假绿方向**。
///       ⇒ 现在任一分量为 NaN ⇒ 有效上界就是 NaN ⇒ 断言 `err <= NaN` **必判失败**。
double EffectiveBound(const XmErrBound& eb, double v)
{
    return MaxNaNAware(eb.abs, eb.rel * std::fabs(v));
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
    const double scale = MaxNaNAware(std::fabs(got), std::fabs(ref));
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
/// @note ★ **rev12：不再有"静默跳过"的口子**。旧版在参照非有限时直接
///       `return`（跳过该断言）⇒ 参照一旦在某个对账点上坏掉（返回 NaN/Inf），
///       "真实误差覆盖"这一条判据就在那一点**静默失效** ⇒ 判据口径退化 ⇒ 假绿。
///       **实测**：上一轮修的 Hankel 渐近路径（累加器未清零 ⇒ 全 NaN）正是这样
///       在 5 个点上被"跳过"的（断言数 1866 → 1872 的 +6 就是那 5 个跳过）。
///       ⇒ 现改为**显式失败**：参照非有限 ⇒ 该点判红，并指明"这是参照侧缺陷或
///       该点未被显式处置"。**合法奇异点的处置不在这里**：它们由
///       `RunSingularContract`（奇异点契约套件）**逐点显式登记**并各自断言，
///       不靠这里的通用分支跳过。
void CheckTrueBound(xmt::Case& c, const char* msg, double got, double ref, const XmErrBound& eb)
{
    if (!std::isfinite(ref)) {
        char m2[384];
        std::snprintf(m2, sizeof m2,
                      "%s：参照值非有限（NaN/Inf）⇒ 真值口径不适用 ⇒ 判红。"
                      "合法奇异点必须走奇异点契约套件显式登记，不得在此静默跳过",
                      msg);
        c.Check(false, m2);
        return;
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
 * Bessel Y —— **红线项专项**（11 篇 §4.5 第 8 条）
 * --------------------------------------------------------------------------
 * 红线原文（逐字）：「逐点对 MPFR（≥200 位）比对（O1 强 oracle，21 篇 §4.1）：
 *   在 (ν, x) 网格上**逐点**比较，网格必须覆盖 ν → 0 的邻域（含 ν = 0, ±1e-3,
 *   ±0.1）、x 的对数尺度（1e−8 … 1e3）、以及 x → 0+ 的对数尺度。」
 *   「判据用双阈值（21 篇 §4.3）而不是固定 ULP：相消区按 XM_ULP_ILLCOND 处理
 *     ⇒ 断言"误差界如实放大"，不设固定 N。」
 *   「必须有一条"反例"用例：构造一个朴素实现（直接用反射公式）在同一网格上
 *     ⇒ 断言它必然超标（否则说明测试没打到相消区）。」
 * ========================================================================== */

/// 红线网格的 **x 列表**：10^{−8…3} 的对数网格（每十倍频程 **2 点**：
/// 10^k 与 10^{k+0.5}）⇒ 23 个点。
/// @note **为什么加密到每十倍频程 2 点**：红线只要求"至少一个点"；加密是为了
///       让"相消区"与"大 x 区"都被扫到（10^{k+0.5} 让每档 ν 都落在**相位不同的**
///       位置 ⇒ 不会因为恰好落在零点附近而掩盖缺陷）。
const double kRedX[] = {
    1.0e-8,                  3.1622776601683794e-8,
    1.0e-7,                  3.1622776601683794e-7,
    1.0e-6,                  3.1622776601683794e-6,
    1.0e-5,                  3.1622776601683794e-5,
    1.0e-4,                  3.1622776601683794e-4,
    1.0e-3,                  3.1622776601683795e-3,
    1.0e-2,                  3.1622776601683795e-2,
    1.0e-1,                  3.1622776601683795e-1,
    1.0,                     3.1622776601683795,
    10.0,                    31.622776601683793,
    100.0,                   316.22776601683796,
    1000.0};

/// 红线网格的 **ν 列表**：{0, ±1e-3, ±0.1, ±1}（11 篇 §4.5 第 8 条点名的四档）
const double kRedNu[] = {0.0, 1.0e-3, -1.0e-3, 0.1, -0.1, 1.0, -1.0};

/// 双精度 π（朴素反例用；**故意**取 double 而不是长 π精度 ⇒ 反例贴近真实手写实现）
constexpr double kRedPi = 3.14159265358979323846;

/// **朴素反射实现**（红线的反例）：Y_ν = (cos(πν)·J_ν − J_{−ν})/sin(πν)，全程 double
/// @param[in] nu 阶
/// @param[in] x  自变量
/// @return 朴素实现给出的值（可能非有限：ν = 0 时 sin(πν) = 0 ⇒ 除零）
/// @note **为什么 J 取自库而反射用 double**：这样反例的误差**只**来自反射式
///       本身的相消（分子是两个相近量之差）⇒ "反例超标"归因清楚，不会与
///       "J 算不准"混淆 ⇒ 反例因此是**判据咬合力**的证明，不是凑数。
/// @note **ν = 整数时的失败形态**：double 的 sin(πn) 是 ~1.2e−16 的残差而不是 0
///       ⇒ 分子恰为 0 ⇒ 反例给出 **0**（真值 Y_n(x) 有限且非 0）⇒ "悄悄给错值"
///       的教科书形态（11 篇 §4.5 引的研究陷阱①）。
double NaiveYReflect(double nu, double x)
{
    double j1 = 0.0;
    double j2 = 0.0;
    XmErrBound e1{0.0, 0.0};
    XmErrBound e2{0.0, 0.0};
    if (XmSpecial_BesselJ(nu, x, &j1, &e1) != XM_OK) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (XmSpecial_BesselJ(-nu, x, &j2, &e2) != XM_OK) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double sn = std::sin(kRedPi * nu);
    const double cs = std::cos(kRedPi * nu);
    return ((cs * j1) - j2) / sn;
}

/// 红线专项：逐点对账 + 断言 ③（误差界判据）+ 断言 ④（反例必须命中）
int RunBesselRedLine(xmt::Case& c, Stats& st)
{
    /* ── 判据常量（每个都有出处）────────────────────────────────────────────
     * ① 族档 8 ulp（公共头 Bessel.h 的"良态区 ≤ 8 ulp"；21 篇 §4.4 的族档表）。
     * ② 相对容差 tol_rel = 8·ε（与族档同源；21 篇 §4.3 的 tol_rel 按族配置）。
     * ③ 参照可信倍数 kref = 3（21 篇 §4.3；XK 先例取 3）。
     * ④ 参照自身噪声 stab = 1e−30（**实测**：参照侧三条路径互相对账到 ≤1e−40，
     *    见 SpecialRefAdv 的自检第 ⑩–⑫ 项 ⇒ 取 1e−30 作保守上界）。
     * ⑤ 相消放大因子 κ 的上界帽 = κ + 16 ulp（16 = 2×族档；见断言 ③-b）。
     */
    const double kUlp = 8.0;
    const double kTolRel = 8.0 * 2.220446049250313e-16;
    const double kKref = 3.0;
    const double kStab = 1.0e-30;
    const double kCondCap = 16.0;

    int points = 0;          /* 对账点数 */
    int illPoints = 0;       /* 相消区（ν 一般阶）点数 */
    int boundOk = 0;         /* 误差界覆盖通过数 */
    int naiveHits = 0;       /* 反例超标的点数 */
    int naiveFinite = 0;     /* 反例有限的点数 */
    int illNaiveHits = 0;    /* **相消区**里反例超标的点数（断言 ④-b 的量） */
    int nonzeroMeasured = 0; /* 实测误差非零的点数（非空洞守卫） */
    double maxNaiveUlp = 0.0;
    double maxNaiveRatio = 0.0;   /* 反例误差 / 被测的有效上界 */
    double maxNaiveRatioIll = 0.0; /* 相消区里的同一比值 */
    double maxKappa = 0.0;
    double maxBoundUlp = 0.0;
    double maxBoundUlpWell = 0.0;  /* 良态区的最大有效上界（ulp）⇒ 与相消区对比 */
    double boundUlpAtMaxKappa = 0.0; /* κ 最大的那一点的界（ulp）⇒ 界须随 κ 放大 */
    char whereNaive[80] = {0};
    char whereBound[80] = {0};
    char whereKappa[80] = {0};

    for (size_t i = 0; i < (sizeof kRedNu / sizeof kRedNu[0]); ++i) {
        const double nu = kRedNu[i];
        /* 相消区的判据：ν 一般阶（sin(πν) ≠ ±1 ⇒ 反射式有相消）⇒ 按
         * XM_ULP_ILLCOND 处理 ⇒ **不判固定 ULP**，改判误差界（21 篇 §4.4）。*/
        const bool illCond = !xmrefadv::IsIntOrder(nu);
        for (size_t j = 0; j < (sizeof kRedX / sizeof kRedX[0]); ++j) {
            const double x = kRedX[j];
            char msg[256];
            std::snprintf(msg, sizeof msg, "红线 BesselY 逐点对账 (nu=%.17g x=%.17g)", nu, x);
            double v = 0.0;
            XmErrBound eb{0.0, 0.0};
            const XmStatus status = XmSpecial_BesselY(nu, x, &v, &eb);
            c.Status(status, XM_OK, msg);
            if (status != XM_OK) {
                continue;
            }
            const double r = xmrefadv::BesselYRef(nu, x);
            /* ⚠ **参照值必须有限（rev11 补强）**：参照若返回 NaN/Inf ⇒ 本点的
             *   "界覆盖"与"ULP"判据全部失去意义（实测：修前参照的 Hankel 渐近
             *   路径对非整数阶返回 NaN ⇒ 通用对账助手 `CheckTrueBound` 在参照
             *   非有限时**直接 return（跳过该断言）** ⇒ "界覆盖"这一条被**静默
             *   跳过** ⇒ 只有另外两条断言报红 ⇒ 判据口径缺口）。
             *   ⇒ 本红线显式断言参照有限 ⇒ 参照一旦坏掉，**第一眼**就红。 */
            c.Check(std::isfinite(r), "红线 BesselY 的参照值必须有限（否则对账判据无效）");
            const double err = std::fabs(v - r);
            const double eff = EffectiveBound(eb, v);
            const double scale = MaxNaNAware(std::fabs(v), std::fabs(r));
            const double rel = (scale > 0.0) ? (err / scale) : 0.0;
            const double up = std::nextafter(r, std::numeric_limits<double>::infinity());
            const double ulpRef = up - r;
            ++points;
            if (err > 0.0) {
                ++nonzeroMeasured;
            }

            /* ── 判据 ①：双阈值（21 篇 §4.3）────────────────────────────────
             *   良态区（整数阶）：族档 8 ulp + 相对容差 tol_rel。
             *   相消区（一般阶）：不设固定 N ⇒ 改判误差界（见判据 ②）。 */
            if (!illCond) {
                const bool crossZero = (r == 0.0) || (v == 0.0) || ((v < 0.0) != (r < 0.0));
                if (!crossZero) {
                    c.Ulp(msg, v, r, kUlp);
                }
                c.Check((rel <= kTolRel) || (rel <= (kKref * kStab)),
                        "红线 BesselY 良态点的残差须落在族档 tol_rel 或参照噪声量级内（21 篇 §4.3）");
            }

            /* ── 判据 ②：误差界覆盖（D-22 有效上界 = max(abs, rel·|value|)）── */
            const double trueErr = err + (0.5 * ulpRef);
            c.Check(trueErr <= eff,
                    "红线 BesselY 的有效上界须覆盖真实误差上界（|got-ref| + 0.5·ulp(ref)）");

            /* ── 断言 ③：误差界"如实"（21 篇 §4.4「病态输入：按条件数放大」）──
             * ③-a 界覆盖（上方判据 ②）：界不得**小于**真实误差。
             * ③-b 界不得**虚松**：有效上界（以 ulp 计）不得超过"相消放大因子 κ
             *      + 2×族档" ⇒ 实现不得躲在一条宽得没边的界后面蒙混过关。
             *      κ 由**参照侧**独立算（SpecialRefAdv.h 的 BesselYCondFactor）
             *      ⇒ 不依赖被测实现的自报量 ⇒ 判据独立。
             * ③-c 非空洞：实测误差必须在该区**非零**（否则"界覆盖一切"是空判据）。 */
            if (illCond) {
                ++illPoints;
                const double kappa = xmrefadv::BesselYCondFactor(nu, x);
                const double boundUlp = (ulpRef > 0.0) ? (eff / ulpRef) : 0.0;
                if (kappa > maxKappa) {
                    maxKappa = kappa;
                    boundUlpAtMaxKappa = boundUlp;
                    std::snprintf(whereKappa, sizeof whereKappa, "nu=%.17g x=%.17g", nu, x);
                }
                if (boundUlp > maxBoundUlp) {
                    maxBoundUlp = boundUlp;
                    std::snprintf(whereBound, sizeof whereBound, "nu=%.17g x=%.17g", nu, x);
                }
                c.Check(boundUlp <= (kappa + kCondCap),
                        "红线 BesselY 相消区的有效上界不得虚松（须 ≤ κ + 2×族档 ulp）");
                c.Check(eff > 0.0, "红线 BesselY 相消区的有效上界必须为正（不得填 0 冒充精确）");
            } else {
                /* 良态区的界（以 ulp 计）⇒ 与相消区对比，验证"如实放大" */
                const double boundUlp = (ulpRef > 0.0) ? (eff / ulpRef) : 0.0;
                if (boundUlp > maxBoundUlpWell) {
                    maxBoundUlpWell = boundUlp;
                }
            }
            if (trueErr <= eff) {
                ++boundOk;
            }

            /* ── 断言 ④：反例（朴素反射实现）必须被同一判据抓住 ─────────── */
            const double naive = NaiveYReflect(nu, x);
            std::snprintf(msg, sizeof msg, "红线 BesselY 朴素反射反例 (nu=%.17g x=%.17g)", nu, x);
            if (!std::isfinite(naive)) {
                /* 非有限 ⇒ 按 21 篇 §4.3「computed 非有限 ⇒ 红」判超标 */
                ++naiveHits;
                if (illCond) {
                    ++illNaiveHits;
                }
                continue;
            }
            ++naiveFinite;
            const double naiveErr = std::fabs(naive - r);
            const double naiveUlp = (ulpRef > 0.0) ? (naiveErr / ulpRef) : 0.0;
            const double naiveRatio = (eff > 0.0) ? (naiveErr / eff) : 0.0;
            if (naiveUlp > maxNaiveUlp) {
                maxNaiveUlp = naiveUlp;
                std::snprintf(whereNaive, sizeof whereNaive, "nu=%.17g x=%.17g", nu, x);
            }
            if (naiveRatio > maxNaiveRatio) {
                maxNaiveRatio = naiveRatio;
            }
            /* 反例必须**违反被测实现所通过的同一条判据**：
             *   良态区 ⇒ 违反族档 8 ulp；相消区 ⇒ 违反被测自己的有效上界。 */
            const bool exceeds = illCond ? (naiveErr > eff) : (naiveUlp > kUlp);
            if (exceeds) {
                ++naiveHits;
                if (illCond) {
                    ++illNaiveHits;
                }
            }
            if (illCond && (naiveRatio > maxNaiveRatioIll)) {
                maxNaiveRatioIll = naiveRatio;
            }
        }
    }

    /* ── 汇总级断言（保证 ③ 与 ④ 不是"恒真"）────────────────────────────── */
    char msg[256];
    std::snprintf(msg, sizeof msg,
                  "红线 BesselY：对账点数=%d（相消区 %d 点）⇒ 网格覆盖 ν∈{0,±1e-3,±0.1,±1} "
                  "× x∈10^{−8…3} 对数网格",
                  points, illPoints);
    c.Check((points == 161) && (illPoints == 92), msg);
    std::snprintf(msg, sizeof msg,
                  "红线 BesselY：实测误差非零的点数=%d（> 0 ⇒ 误差界判据非空洞）", nonzeroMeasured);
    c.Check(nonzeroMeasured > 0, msg);
    std::snprintf(msg, sizeof msg,
                  "红线 BesselY：误差界覆盖通过 %d/%d 点（failed=0 ⇒ 全覆盖）", boundOk, points);
    c.Check(boundOk == points, msg);
    std::snprintf(msg, sizeof msg,
                  "红线 BesselY 反例：朴素反射在 %d/%d 点被同一判据抓住（有限点 %d 个，"
                  "最大 ULP 偏差=%.1f @ %s，最大 误差/有效上界=%.2f）",
                  naiveHits, points, naiveFinite, maxNaiveUlp, whereNaive, maxNaiveRatio);
    c.Check(naiveHits > 0, msg);
    std::snprintf(msg, sizeof msg,
                  "红线 BesselY 反例：最大 ULP 偏差=%.1f（须 ≥ 8 ulp 族档的 10 倍 ⇒ "
                  "反例确实被打到相消区）",
                  maxNaiveUlp);
    c.Check(maxNaiveUlp >= (10.0 * kUlp), msg);
    /* ── 断言 ④-b（补强，rev11）：反例必须打在**相消区** ────────────────────
     * **为什么必须补这一条**：上面的 `naiveHits > 0` 只要求"反例至少有一处超标"
     * ⇒ **整数阶**（ν = 0、±1）的朴素实现因为 sin(πn) ≈ 1.2e−16 而给出 0/非有限值
     * ⇒ **必然命中** ⇒ 即便**相消区一个点都没打到**，那条断言照样绿
     * ⇒ 红线原文「断言它必然超标（**否则说明测试没打到相消区**）」就没有落地。
     * ⇒ 追加：**相消区**必须有反例命中，且相消区里的最大「误差/有效上界」> 1。
     */
    std::snprintf(msg, sizeof msg,
                  "红线 BesselY 反例：**相消区**命中 %d 点（须 > 0 ⇒ 判据确实打到相消区，"
                  "相消区最大 误差/有效上界=%.2f）",
                  illNaiveHits, maxNaiveRatioIll);
    c.Check(illNaiveHits > 0, msg);
    c.Check(maxNaiveRatioIll > 1.0, msg);
    /* ── 断言 ③-d（补强，rev11）：误差界必须**随 κ 放大**（"如实放大"）─────
     * **为什么必须补这一条**：③-a（界覆盖）与 ③-b（不虚松）合起来只保证
     * "界落在 [真实误差, κ + 2×族档] 这个区间里" ⇒ 一条**常数**界（例如固定
     * 1e−15）也能同时满足两条 ⇒ **"如实放大"没有被证明**。
     * ⇒ 追加两条：① 相消区的最大界（ulp）必须**显著大于**良态区的最大界；
     * ② κ 最大的那一点的界（ulp）必须 **≥ κ/4** ⇒ 界与 κ **同阶**。
     */
    std::snprintf(msg, sizeof msg,
                  "红线 BesselY 断言③-d：相消区最大界=%.1f ulp vs 良态区最大界=%.1f ulp"
                  "（须前者 > 后者 ⇒ 界如实放大）",
                  maxBoundUlp, maxBoundUlpWell);
    c.Check(maxBoundUlp > maxBoundUlpWell, msg);
    std::snprintf(msg, sizeof msg,
                  "红线 BesselY 断言③-d：κ 最大处（κ=%.1f @ %s）的界=%.1f ulp（须 ≥ κ/4 = %.1f ⇒ "
                  "界与条件数同阶）",
                  maxKappa, whereKappa, boundUlpAtMaxKappa, 0.25 * maxKappa);
    c.Check(boundUlpAtMaxKappa >= (0.25 * maxKappa), msg);
    std::printf("  [实测] 红线 BesselY: 点数=%d 相消区=%d 最大κ=%.4g @ %s\n", points, illPoints,
                maxKappa, whereKappa);
    std::printf("  [实测] 红线 BesselY: 最大有效上界=%.2f ulp @ %s（良态区最大=%.2f ulp；"
                "κ 最大处的界=%.2f ulp）\n",
                maxBoundUlp, whereBound, maxBoundUlpWell, boundUlpAtMaxKappa);
    std::printf("  [实测] 红线 BesselY: 反例命中=%d/%d（有限 %d；**相消区**命中 %d，"
                "相消区最大 误差/有效上界=%.2f）最大ULP=%.1f @ %s\n",
                naiveHits, points, naiveFinite, illNaiveHits, maxNaiveRatioIll, maxNaiveUlp, whereNaive);
    std::printf("  [实测] 红线 BesselY: 反例最大 误差/有效上界=%.2f\n", maxNaiveRatio);
    ++st.points;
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
        const double scale = MaxNaNAware(std::fabs(v), std::fabs(r));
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
        XmStatus (*fn)(XmMathConst*, XmErrBound*);   ///< D-84：带必填 err 出参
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
        XmErrBound err = {};   ///< D-84：误差界为必填出参（本处只做透传，不参与判据）

        char msg[256];
        std::snprintf(msg, sizeof msg, "%s 查询成功", e.name);
        c.Status(e.fn(&mc, &err), XM_OK, msg);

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
    std::snprintf(msg, sizeof msg, "自检项数 = %d（>= 12 ⇒ 覆盖面未缩水）", n);
    c.Check(n >= 12, msg);
    return 0;
}

/* ==========================================================================
 * 奇异点契约套件（rev12 新增）
 * --------------------------------------------------------------------------
 * **为什么必须有这个套件**：`CheckTrueBound` 的"参照非有限 ⇒ 静默跳过"已改成
 * **显式失败**（rev12）⇒ 那么"数学上确实奇异、参照合法地报非有限"的那些点
 * 就**不能再靠通用分支跳过** ⇒ 必须**逐点显式登记**并各自断言：
 *   ① **被测侧**必须报 XM_DOMAIN（**依据 = 公共头的 `@retval XM_DOMAIN` 行**，
 *      逐字抄录，不另立标准）；
 *   ② **参照侧**必须报**非有限**且**形态正确**（+∞ = 发散；NaN = 无定义 /
 *      复值 / 无实解）⇒ 有限值即"**静默给错值**"（实测 13 处，见
 *      SpecialRefAdv.cpp 的 rev12 变更记录）。
 * **为什么②要判"形态"而不只是"非有限"**：旧参照把"无实解"写成 −∞（W₀(−1)）、
 * 把"无定义"写成有限数（2F1(c=−1)=0.5）⇒ 只判"非有限"会放过前者。
 * ========================================================================== */

/// 参照在奇异点上应当给出的**形态**
enum class RefKind {
    kPosInf,  ///< +∞（发散）
    kNegInf,  ///< −∞（发散）
    kNan      ///< NaN（无定义 / 复值 / 无实解）
};

/// 判定参照值是否符合期望形态
/// @param[in] v    参照值
/// @param[in] kind 期望形态
/// @return 符合 ⇒ true
bool MatchesRefKind(double v, RefKind kind)
{
    switch (kind) {
        case RefKind::kPosInf:
            return std::isinf(v) && (v > 0.0);
        case RefKind::kNegInf:
            return std::isinf(v) && (v < 0.0);
        case RefKind::kNan:
        default:
            /* ⚠ `std::isnan` 对 **−NaN** 也为真（实测 E1(−1) 的参照给的是 −nan）*/
            return std::isnan(v);
    }
}

/// 奇异点契约的一条：**被测侧报 XM_DOMAIN**（公共头契约）**且参照侧报非有限**
/// @param[in] c      台账
/// @param[in] msg    失败文本（**必须含族名与参数**）
/// @param[in] status 被测侧状态码
/// @param[in] ref    参照值
/// @param[in] kind   参照期望形态
void CheckSingularDomain(xmt::Case& c, const char* msg, XmStatus status, double ref, RefKind kind)
{
    c.Status(status, XM_DOMAIN, msg);
    char m2[384];
    std::snprintf(m2, sizeof m2,
                  "%s：参照必须按数学事实报非有限（实测 %.17g）⇒ 给出有限值即'静默给错值'",
                  msg, ref);
    c.Check(MatchesRefKind(ref, kind), m2);
}

/// 奇异点契约套件：逐点登记 + 负控制 + NaN 处理自检
int RunSingularContract(xmt::Case& c)
{
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    XmStatus status = XM_OK;
    char msg[256];

    /* ── Bessel 族（公共头 Bessel.h）────────────────────────────────────── */
    status = XmSpecial_BesselJ(0.5, -1.0, &v, &eb);
    CheckSingularDomain(c, "BesselJ(nu=0.5,x=-1)：x<0 且 ν 非整数 ⇒ 复值（公共头：⇒ XM_DOMAIN）",
                        status, xmrefadv::BesselJRef(0.5, -1.0), RefKind::kNan);

    status = XmSpecial_BesselI(0.5, -1.0, &v, &eb);
    CheckSingularDomain(c, "BesselI(nu=0.5,x=-1)：x<0 且 ν 非整数 ⇒ 复值（公共头：⇒ XM_DOMAIN）",
                        status, xmrefadv::BesselIRef(0.5, -1.0), RefKind::kNan);

    status = XmSpecial_BesselK(0.5, 0.0, &v, &eb);
    CheckSingularDomain(c, "BesselK(nu=0.5,x=0)：K_ν(x) ~ x^{−|ν|} ⇒ +∞（公共头：x ≤ 0）", status,
                        xmrefadv::BesselKRef(0.5, 0.0), RefKind::kPosInf);

    status = XmSpecial_BesselK(0.5, -1.0, &v, &eb);
    CheckSingularDomain(c, "BesselK(nu=0.5,x=-1)：实轴外 ⇒ 复值（公共头：x ≤ 0）", status,
                        xmrefadv::BesselKRef(0.5, -1.0), RefKind::kNan);

    status = XmSpecial_BesselY(0.0, 0.0, &v, &eb);
    CheckSingularDomain(c, "BesselY(nu=0,x=0)：Y_0(x) ~ (2/π)ln(x/2) ⇒ −∞（公共头：x ≤ 0）",
                        status, xmrefadv::BesselYRef(0.0, 0.0), RefKind::kNegInf);

    /* ── 椭圆族（公共头 Elliptic.h）────────────────────────────────────── */
    status = XmSpecial_EllipticK(1.0, &v, &eb);
    CheckSingularDomain(c, "EllipticK(m=1)：K 发散（公共头：m ≥ 1 ⇒ XM_DOMAIN）", status,
                        xmrefadv::EllipticKRef(1.0), RefKind::kPosInf);

    status = XmSpecial_EllipticK(1.5, &v, &eb);
    CheckSingularDomain(c, "EllipticK(m=1.5)：实域之外（公共头：m ≥ 1 ⇒ XM_DOMAIN）", status,
                        xmrefadv::EllipticKRef(1.5), RefKind::kNan);

    status = XmSpecial_EllipticE(1.5, &v, &eb);
    CheckSingularDomain(c, "EllipticE(m=1.5)：实域之外（公共头：m > 1 ⇒ XM_DOMAIN）", status,
                        xmrefadv::EllipticERef(1.5), RefKind::kNan);

    status = XmSpecial_EllipticPi(1.0, 1.0, &v, &eb);
    CheckSingularDomain(c, "EllipticPi(n=1,m=1)：双重发散（公共头：m ≥ 1 或 n ≥ 1）", status,
                        xmrefadv::EllipticPiRef(1.0, 1.0), RefKind::kPosInf);

    status = XmSpecial_EllipticPi(1.0, 0.5, &v, &eb);
    CheckSingularDomain(c, "EllipticPi(n=1,m=0.5)：n=1 时**与 m 无关地**发散（∫sec²θ）", status,
                        xmrefadv::EllipticPiRef(1.0, 0.5), RefKind::kPosInf);

    status = XmSpecial_EllipticPi(1.5, 0.5, &v, &eb);
    CheckSingularDomain(c, "EllipticPi(n=1.5,m=0.5)：内点极点 ⇒ 无实值（NaN）", status,
                        xmrefadv::EllipticPiRef(1.5, 0.5), RefKind::kNan);

    /* ── Carlson 族（公共头 Elliptic.h）────────────────────────────────── */
    status = XmSpecial_CarlsonRJ(1.0, 2.0, 3.0, 0.0, &v, &eb);
    CheckSingularDomain(c, "CarlsonRJ(p=0)：定义式积分对数发散（公共头：p ≤ 0）", status,
                        xmrefadv::CarlsonRJRef(1.0, 2.0, 3.0, 0.0), RefKind::kPosInf);

    status = XmSpecial_CarlsonRJ(1.0, 2.0, 3.0, -1.0, &v, &eb);
    CheckSingularDomain(c, "CarlsonRJ(p=-1)：积分路径上有极点 ⇒ 无实值（NaN）", status,
                        xmrefadv::CarlsonRJRef(1.0, 2.0, 3.0, -1.0), RefKind::kNan);

    /* ── 超几何族（公共头 Hypergeometric.h）────────────────────────────── */
    status = XmSpecial_Hyp1F1(1.0, 0.0, 1.0, &v, &eb);
    CheckSingularDomain(c, "Hyp1F1(b=0)：下参数在 0 处有极点（公共头：b 为 0 或负整数）", status,
                        xmrefadv::Hyp1F1Ref(1.0, 0.0, 1.0), RefKind::kNan);

    status = XmSpecial_Hyp1F1(1.0, -1.0, 1.0, &v, &eb);
    CheckSingularDomain(c, "Hyp1F1(b=-1)：下参数在 −1 处有极点", status,
                        xmrefadv::Hyp1F1Ref(1.0, -1.0, 1.0), RefKind::kNan);

    status = XmSpecial_Hyp1F1(1.0, -2.0, 1.0, &v, &eb);
    CheckSingularDomain(c, "Hyp1F1(b=-2)：下参数在 −2 处有极点", status,
                        xmrefadv::Hyp1F1Ref(1.0, -2.0, 1.0), RefKind::kNan);

    status = XmSpecial_Hyp2F1(1.0, 2.0, 0.0, 0.5, &v, &eb);
    CheckSingularDomain(c, "Hyp2F1(c=0)：下参数在 0 处有极点（公共头：c 为 0 或负整数）", status,
                        xmrefadv::Hyp2F1Ref(1.0, 2.0, 0.0, 0.5), RefKind::kNan);

    status = XmSpecial_Hyp2F1(1.0, 2.0, -1.0, 0.5, &v, &eb);
    CheckSingularDomain(c, "Hyp2F1(c=-1)：下参数在 −1 处有极点", status,
                        xmrefadv::Hyp2F1Ref(1.0, 2.0, -1.0, 0.5), RefKind::kNan);

    status = XmSpecial_Hyp2F1(1.0, 2.0, -2.0, 0.5, &v, &eb);
    CheckSingularDomain(c, "Hyp2F1(c=-2)：下参数在 −2 处有极点", status,
                        xmrefadv::Hyp2F1Ref(1.0, 2.0, -2.0, 0.5), RefKind::kNan);

    status = XmSpecial_Hyp2F1(1.0, 2.0, 3.0, 1.0, &v, &eb);
    CheckSingularDomain(c, "Hyp2F1(x=1,c-a-b=0)：级数发散（公共头：x=1 且 c−a−b ≤ 0）", status,
                        xmrefadv::Hyp2F1Ref(1.0, 2.0, 3.0, 1.0), RefKind::kPosInf);

    status = XmSpecial_Hyp2F2(1.0, 2.0, 0.0, 3.0, 1.0, &v, &eb);
    CheckSingularDomain(c, "Hyp2F2(c=0)：下参数在 0 处有极点（公共头：c 或 d 为 0 或负整数）",
                        status, xmrefadv::Hyp2F2Ref(1.0, 2.0, 0.0, 3.0, 1.0), RefKind::kNan);

    status = XmSpecial_Hyp2F2(1.0, 2.0, 3.0, 0.0, 1.0, &v, &eb);
    CheckSingularDomain(c, "Hyp2F2(d=0)：下参数在 0 处有极点", status,
                        xmrefadv::Hyp2F2Ref(1.0, 2.0, 3.0, 0.0, 1.0), RefKind::kNan);

    status = XmSpecial_Hyp2F2(1.0, 2.0, -2.0, -3.0, 1.0, &v, &eb);
    CheckSingularDomain(c, "Hyp2F2(c=-2,d=-3)：两个下参数都在极点位置", status,
                        xmrefadv::Hyp2F2Ref(1.0, 2.0, -2.0, -3.0, 1.0), RefKind::kNan);

    /* ── 指数积分族（公共头 ExponentialIntegral.h）─────────────────────── */
    status = XmSpecial_Ei(0.0, &v, &eb);
    CheckSingularDomain(c, "Ei(x=0)：对数奇点 ⇒ −∞（公共头：x = 0 ⇒ XM_DOMAIN）", status,
                        xmrefadv::EiRef(0.0), RefKind::kNegInf);

    status = XmSpecial_E1(0.0, &v, &eb);
    CheckSingularDomain(c, "E1(x=0)：对数奇点 ⇒ +∞（公共头：x ≤ 0 ⇒ XM_DOMAIN）", status,
                        xmrefadv::E1Ref(0.0), RefKind::kPosInf);

    status = XmSpecial_E1(-1.0, &v, &eb);
    CheckSingularDomain(c, "E1(x=-1)：实域之外（公共头：x ≤ 0）", status, xmrefadv::E1Ref(-1.0),
                        RefKind::kNan);

    status = XmSpecial_Ci(0.0, &v, &eb);
    CheckSingularDomain(c, "Ci(x=0)：对数奇点 ⇒ −∞（公共头：x ≤ 0 ⇒ XM_DOMAIN）", status,
                        xmrefadv::CiRef(0.0), RefKind::kNegInf);

    status = XmSpecial_Ci(-1.0, &v, &eb);
    CheckSingularDomain(c, "Ci(x=-1)：实域之外（公共头：x ≤ 0）", status, xmrefadv::CiRef(-1.0),
                        RefKind::kNan);

    /* ── ζ 族（公共头 Zeta.h）────────────────────────────────────────── */
    status = XmSpecial_Zeta(1.0, &v, &eb);
    CheckSingularDomain(c, "Zeta(s=1)：单极点 ⇒ +∞（公共头：s = 1 ⇒ XM_DOMAIN）", status,
                        xmrefadv::ZetaRef(1.0), RefKind::kPosInf);

    /* ── Lambert W 族（公共头 LambertW.h）──────────────────────────────── */
    status = XmSpecial_LambertW(XM_W_PRINCIPAL, -1.0, &v, &eb);
    CheckSingularDomain(c, "LambertW(W0,x=-1)：x < −1/e ⇒ 无实解（NaN，不是 −∞）", status,
                        xmrefadv::LambertWRef(0, -1.0), RefKind::kNan);

    status = XmSpecial_LambertW(XM_W_MINUS_ONE, -1.0, &v, &eb);
    CheckSingularDomain(c, "LambertW(W-1,x=-1)：x < −1/e ⇒ 无实解（NaN）", status,
                        xmrefadv::LambertWRef(-1, -1.0), RefKind::kNan);

    status = XmSpecial_LambertW(XM_W_MINUS_ONE, 0.0, &v, &eb);
    CheckSingularDomain(c, "LambertW(W-1,x=0)：W₋₁ 分支的实域只在 [−1/e, 0)（NaN）", status,
                        xmrefadv::LambertWRef(-1, 0.0), RefKind::kNan);

    status = XmSpecial_LambertW(XM_W_PRINCIPAL, -0.4, &v, &eb);
    CheckSingularDomain(c, "LambertW(W0,x=-0.4)：x < −1/e ⇒ 无实解（NaN）", status,
                        xmrefadv::LambertWRef(0, -0.4), RefKind::kNan);

    /* ── 「有定义但易被误判为奇异」的点（反向守卫）──────────────────────
     * **为什么也要登记**：这些点**在定义域内**（公共头允许）⇒ 参照与被测都必须
     * 给出**有限**值 ⇒ 若参照在那里变成非有限（例如守卫写得太宽），对账就会
     * 整体失效 ⇒ 必须显式钉住。 */
    v = 0.0;   /* 失败路径不写出参（22 篇 §3.1）⇒ 每次调用前清零，避免读到陈旧值 */
    status = XmSpecial_EllipticE(1.0, &v, &eb);
    std::snprintf(msg, sizeof msg,
                  "EllipticE(m=1)：**在定义域内**（公共头 m ≤ 1）⇒ E(1) = ∫cosθ dθ = 1（精确）");
    c.Status(status, XM_OK, msg);
    c.Check(v == 1.0, msg);
    c.Check(xmrefadv::EllipticERef(1.0) == 1.0, msg);

    v = 0.0;   /* 同上：失败路径不写出参 ⇒ 调用前清零 */
    status = XmSpecial_LambertW(XM_W_PRINCIPAL,
                                 -0.36787944117144232159552377016146086744581113103177, &v, &eb);
    std::snprintf(msg, sizeof msg, "LambertW(W0,x=-1/e)：分支点 ⇒ W = −1（精确可表示）");
    c.Status(status, XM_OK, msg);
    c.Check(v == -1.0, msg);
    c.Check(std::isfinite(xmrefadv::LambertWRef(
                  0, -0.36787944117144232159552377016146086744581113103177)),
            "LambertW(W0,x=-1/e)：参照必须有限（分支点病态但**有定义**）");

    v = 0.0;   /* 同上：失败路径不写出参 ⇒ 调用前清零 */
    status = XmSpecial_Eta(1.0, &v, &eb);
    std::snprintf(msg, sizeof msg, "Eta(s=1)：η(1) = ln 2（**有定义**，与 ζ 的极点不同）");
    c.Status(status, XM_OK, msg);
    c.Check(v == xmrefadv::EtaRef(1.0), msg);

    v = 0.0;   /* 同上：失败路径不写出参 ⇒ 调用前清零 */
    status = XmSpecial_CarlsonRF(0.0, 1.0, 1.0, &v, &eb);
    std::snprintf(msg, sizeof msg, "CarlsonRF(0,1,1)：至多一个参数为 0 ⇒ 在定义域内 ⇒ π/2");
    c.Status(status, XM_OK, msg);
    c.Check(v == xmrefadv::CarlsonRFRef(0.0, 1.0, 1.0), msg);

    /* ── 负控制：判据「参照非有限 ⇒ 显式失败」**不空洞**──────────────────
     * **为什么必须做**：把 `CheckTrueBound` 从"跳过"改成"显式失败"之后，
     * 若实现里还残留着某种跳过路径（例如某个 early-return），这条判据就会
     * **永远绿** ⇒ 等于没改。⇒ 喂一个 NaN 参照进去，断言它**恰好产生 1 条失败**
     * 且**恰好执行 1 条断言**（不是 0 ⇒ 没被跳过）。 */
    {
        xmt::Case ctrl;
        ctrl.quiet = true;   /* 反向自检：预期失败不打印（框架的既定用途）*/
        const XmErrBound ebCtrl{0.0, 0.0};
        CheckTrueBound(ctrl, "负控制：参照 NaN", 1.0, std::numeric_limits<double>::quiet_NaN(),
                       ebCtrl);
        std::snprintf(msg, sizeof msg,
                      "负控制：CheckTrueBound 遇 NaN 参照须**恰好 1 条失败**（实测 %d）", ctrl.failed);
        c.Check(ctrl.failed == 1, msg);
        std::snprintf(msg, sizeof msg,
                      "负控制：CheckTrueBound 遇 NaN 参照须**恰好执行 1 条断言**（实测 %d ⇒ "
                      "不得被跳过）",
                      ctrl.asserts);
        c.Check(ctrl.asserts == 1, msg);
    }

    /* ── NaN 处理的非空洞自检（判据侧自己的聚合）──────────────────────── */
    {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        std::snprintf(msg, sizeof msg, "MaxNaNAware 遇 NaN 必须传播 NaN（不得静默取另一侧）");
        c.Check(std::isnan(MaxNaNAware(nan, 1.0)), msg);
        c.Check(std::isnan(MaxNaNAware(1.0, nan)), msg);
        std::snprintf(msg, sizeof msg, "EffectiveBound 遇 NaN 界分量必须返回 NaN（不得收紧界）");
        const XmErrBound ebNan{nan, 0.0};
        c.Check(std::isnan(EffectiveBound(ebNan, 1.0)), msg);
        std::snprintf(msg, sizeof msg, "MaxNaNAware 对有限值仍取大者（NaN 处理未改变正常语义）");
        c.Check(MaxNaNAware(1.0, 2.0) == 2.0, msg);
        c.Check(MaxNaNAware(2.0, 1.0) == 2.0, msg);
    }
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

int XmTest_SpecialRefAdv_BesselRed_Run(void)
{
    xmt::Case c;
    Stats st;
    RunBesselRedLine(c, st);
    PrintStats("BesselRedLine", st);
    return c.Report("SpecialRefAdvBesselRedLine");
}

int XmTest_SpecialRefAdv_Singular_Run(void)
{
    xmt::Case c;
    RunSingularContract(c);
    return c.Report("SpecialRefAdvSingular");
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
        {"SpecialRefAdvBesselRedLine", XmTest_SpecialRefAdv_BesselRed_Run},
        {"SpecialRefAdvSingular", XmTest_SpecialRefAdv_Singular_Run},
    };
    return xmt::RunAll(kSuites, static_cast<int>(sizeof(kSuites) / sizeof(kSuites[0])), argc, argv);
}
