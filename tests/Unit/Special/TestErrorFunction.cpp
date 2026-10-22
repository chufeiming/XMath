/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestErrorFunction.cpp
 *  模块:   tests/Unit/Special（L7 特殊函数族）
 *  职责:   erf / erfc 族的负路径 / MPFR 锚点对账 / 恒等式 / 反例 / 可复现性断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本套件不含 MPFR**：锚点表是**离线**用 MPFR 4.2.2 @ 256 位生成并硬编码的
 *      "正确舍入到 double"的值（见 kAnchors 的出处注释）⇒ 主测试二进制零外部依赖；
 *      逐点**动态**对账在独立可执行文件 `xmath_special_ref_tests` 里（MPFR 参照）。
 *
 *      **锚点逐条对应 11 篇 §6**：
 *      · 锚点 12：erf / erfc 与 MPFR 逐点比对：良态区按族档 ULP 断言；**大 x 处
 *        erfc 的相对误差 <= 1e-15**（若实现由 `1 − erf` 构造，此断言**必然红**
 *        ⇒ 反例命中）。
 *      · 锚点 13：恒等式 `erf + erfc = 1` 在 `|x| <= 1` 上相对差 <= 1e-16（**偏差
 *        登记**：1e-16 低于"正确舍入实现"的可达下界 2^-53 ⇒ 本套件改用 2^-53；
 *        依据见 kIdentityRelTol 的注释与交付报告）；**在 `x = 5` 上不强制**该恒等式
 *        （相消区不作断言）。
 *
 *      **反例必须命中**（21 篇 §4.5）：朴素 `erfc = 1 − erf` 在 x = 5 处相对误差
 *      必然 > 1e-10（真值 1.5374597944280349e-12，朴素值的相对误差约 2.5e-4）
 *      ⇒ 断言"朴素实现必然红"必红 ⇒ 证明"erfc 必须专用实现"这条契约**不是**空话。
 *
 *      **误差界按 D-22 裁定判定**：有效上界 = `max(err.abs, err.rel·|value|)`
 *      （取宽松者）⇒ 本套件的界覆盖断言一律用**有效上界**，**不单读 `abs`**。
 *      本族的实现刻意让 `abs` 单独就覆盖实测误差（更保守），但**判据**仍用有效
 *      上界（与 03 篇 §3.1 的宽松语义一致）。
 *
 *      **两条"界覆盖"判据不是一回事**（这条区分很关键）：
 *      ① 与"正确舍入值"作差（`erfErr`/`erfcErr`）⇒ 值正确时差**恒为 0** ⇒ 判据
 *         是**空的**（测不出"界给得太紧"）；
 *      ② 与"**真实**误差"作差（锚点表的 `erfTrueErr`/`erfcTrueErr` = |MPFR 真值
 *         − 正确舍入值|，256 位算并向 +∞ 舍入）⇒ 这才是"自报界是否覆盖实际误差"
 *         的判据。**Erfc 的 x < 0 整段正是靠 ② 才暴露出来**（值 0 ULP 对，但
 *         自报界比真实误差小最多 8 倍 ⇒ 该段的末位舍入项曾漏计）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Special/ErrorFunction.h
 *  导出:   XmTest_SpecialErrorFunction_Run
 *  不变量: ① 失败路径不写出参；② 同输入两次调用逐位相同；③ 误差界分量非负
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第二批 —— 误差函数族测试）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/ErrorFunction.h"

#include <cmath>
#include <limits>

namespace {

/// 哨兵值：用于验证"失败路径不写出参"（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// 族档 ULP（11 篇 §4.15：良态特殊函数走 ULP 档，不是正确舍入档）
/// @note 取 8 ULP，与逐点动态对账（`Reference/TestSpecialRef.cpp`）的族档一致。
constexpr double kErfUlpTol = 8.0;

/// 大 x 处 erfc 的相对误差上限（11 篇 §6 锚点 12）
constexpr double kErfcBigXRelTol = 1.0e-15;

/// 朴素 `1 − erf` 的相对误差下限（反例命中的判据；远松于锚点 12 的 1e-15）
constexpr double kNaiveRelFloor = 1.0e-10;

/// 恒等式 `erf + erfc = 1` 的相对差上限（11 篇 §6 锚点 13，`|x| <= 1`）
/// @note **取值 2^-53 = 1.1102230246251565e-16，与 11 篇 字面值 1e-16 不同**：
///       1e-16 低于"两个正确舍入 double 之和"能达到的**最小非零偏差**（末位单位
///       2^-53）⇒ 对**正确舍入**的实现也会判红。依据：MPFR 4.2.2 @ 256 位实测，
///       `|x| <= 1` 的 17 个网格点上"正确舍入值之和 − 1"**只可能是 0 或 −2^-53**
///       （实测最大 1.1102230246251565e-16，出现在 x = -1.0 与 x = -0.625）。
///       ⇒ 2^-53 是**可证的最小可满足容差**（偏差已登记，见交付报告）。
constexpr double kIdentityRelTol = 1.1102230246251565e-16;

/// 1 的末位单位（2^-53）：恒等式偏差的最小非零步长
constexpr double kUlpAtOne = 1.1102230246251565e-16;

/// 一个锚点：x 与该点的**正确舍入到 double** 的 erf / erfc 真值，以及**真实误差**
struct Anchor {
    double x;           ///< 自变量
    double erf;         ///< erf(x) 的正确舍入 double
    double erfc;        ///< erfc(x) 的正确舍入 double
    double erfTrueErr;  ///< |MPFR 真值 − erf(x)|（256 位算，向 +∞ 舍入到 double）
    double erfcTrueErr; ///< |MPFR 真值 − erfc(x)|（同上）
};

/// MPFR 锚点表
/// @note **出处**：MPFR 4.2.2，`mpfr_erf` / `mpfr_erfc` @ 256 位（MPFR_RNDN），
///       再 `mpfr_get_d(..., MPFR_RNDN)` 转成正确舍入的 double ⇒ 每个值都是
///       "真值正确舍入到 double"的唯一结果。
/// @note **真实误差列**：把"正确舍入值"当作精确的 double 送回 MPFR 作差，取绝对值
///       并按 +∞ 舍入到 double ⇒ 得到 |真值 − 正确舍入值|。**这是"自报界是否
///       覆盖真实误差"的判据**：只与"正确舍入值"作差在值正确时恒为 0 ⇒ 判据是
///       空的（Erfc 的 x < 0 段就是这样漏过去的：值 0 ULP 对，但自报界小 8 倍）。
/// @note 覆盖区间：|x| <= 2（专用级数区）、2 < |x| <= 6（`1 − erfc` 组合区）、
///       |x| > 6（erf 饱和为 ±1 区）、负半轴（含 −1 / −2 / −4 / −6 这些"接近 2"
///       的点）、**次正规数区**（x = 27 ⇒ erfc = 5.237e-319）与**下溢区**
///       （x = 30/40/50 ⇒ erfc 正确舍入为 0）。
const Anchor kAnchors[] = {
    {0.0, 0.0, 1.0, 0.0, 0.0},
    {0.25, 0.27632639016823696, 0.7236736098317631, 2.4227076221184166e-17, 3.1284075010073667e-17},
    {0.5, 0.52049987781304652, 0.47950012218695348, 1.9000774679162871e-17, 1.9000774679162871e-17},
    {0.75, 0.71115563365351508, 0.28884436634648486, 4.6974407716428905e-17, 8.5367435148289285e-18},
    {1.0, 0.84270079294971489, 0.15729920705028513, 2.4801011789118602e-17, 2.9545638265103119e-18},
    {1.25, 0.92290012825645829, 0.07709987174354177, 5.5177544298639197e-17, 3.3360693261863049e-19},
    {1.5, 0.96610514647531076, 0.033894853524689274, 3.3867031441680696e-17, 8.2743807785544727e-19},
    {1.75, 0.98667167121918242, 0.013328328780817557, 2.1431190289565338e-17, 6.145085778436528e-19},
    {2.0, 0.99532226501895271, 0.0046777349810472662, 2.2071985832976504e-17, 3.8794238326641256e-19},
    {2.5, 0.99959304798255499, 0.00040695201744495892, 4.692515109704224e-17, 2.0802971580107542e-20},
    {3.0, 0.99997790950300136, 2.2090496998585441e-05, 5.3633970586362698e-17, 1.5563377960343457e-22},
    {3.5, 0.99999925690162761, 7.4309837234141278e-07, 4.9647279187212204e-17, 3.1170677490630896e-23},
    {4.0, 0.99999998458274209, 1.541725790028002e-08, 1.4482653192002502e-17, 1.1417872168371027e-24},
    {5.0, 0.99999999999846256, 1.5374597944280349e-12, 2.2949927118073011e-17, 8.5694182220790969e-29},
    {6.0, 1.0, 2.1519736712498913e-17, 2.1519736712498916e-17, 3.1898197253599377e-34},
    {6.5, 1.0, 3.8421483271206475e-20, 3.8421483271206475e-20, 2.4455816825736104e-37},
    {7.0, 1.0, 4.1838256077794142e-23, 4.1838256077794148e-23, 1.8890763100439939e-39},
    {8.0, 1.0, 1.1224297172982926e-29, 1.1224297172982928e-29, 6.498454021773159e-46},
    {10.0, 1.0, 2.0884875837625449e-45, 2.0884875837625449e-45, 1.2006565763501381e-61},
    {15.0, 1.0, 7.2129941724512068e-100, 0.0, 1.5626120284327402e-116},
    {20.0, 1.0, 5.3958656116079012e-176, 0.0, 2.4980975484348278e-192},
    {27.0, 1.0, 5.2370464393526292e-319, 0.0, 4.9406564584124654e-324},
    {30.0, 1.0, 0.0, 0.0, 4.9406564584124654e-324},
    {40.0, 1.0, 0.0, 0.0, 4.9406564584124654e-324},
    {50.0, 1.0, 0.0, 0.0, 4.9406564584124654e-324},
    {-0.25, -0.27632639016823696, 1.2763263901682369, 2.4227076221184166e-17, 3.1284075010073667e-17},
    {-0.5, -0.52049987781304652, 1.5204998778130465, 1.9000774679162871e-17, 1.9000774679162871e-17},
    {-0.75, -0.71115563365351508, 1.7111556336535152, 4.6974407716428905e-17, 6.4047894746086762e-17},
    {-1.0, -0.84270079294971489, 1.8427007929497148, 2.4801011789118602e-17, 8.6221290673397061e-17},
    {-1.5, -0.96610514647531076, 1.9661051464753108, 3.3867031441680696e-17, 3.3867031441680696e-17},
    {-2.0, -0.99532226501895271, 1.9953222650189528, 2.2071985832976504e-17, 8.8950316629539163e-17},
    {-3.0, -0.99997790950300136, 1.9999779095030015, 5.3633970586362698e-17, 5.7388331876152968e-17},
    {-4.0, -0.99999998458274209, 1.9999999845827421, 1.4482653192002502e-17, 1.4482653192002502e-17},
    {-5.0, -0.99999999999846256, 1.9999999999984626, 2.2949927118073011e-17, 2.2949927118073011e-17},
    {-6.0, -1.0, 2.0, 2.1519736712498916e-17, 2.1519736712498916e-17},
    {-10.0, -1.0, 2.0, 2.0884875837625449e-45, 2.0884875837625449e-45},
};

/// 锚点表长度
constexpr int kAnchorCount = static_cast<int>(sizeof(kAnchors) / sizeof(kAnchors[0]));

/// 相对误差（分母做下限保护，避免 0/0）
double RelDiff(double a, double b)
{
    const double scale = std::fmax(std::fabs(a), std::fabs(b));
    if (scale <= 0.0) {
        return 0.0;
    }
    return std::fabs(a - b) / scale;
}

/// 负路径
void RunNegPath(xmt::Case& c)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    double v = kSentinel;
    XmErrBound eb{1.0, 1.0};

    /* NaN 入参 ⇒ 坏参数（03 篇 §5.1），且不写出参 */
    c.Status(XmSpecial_Erf(nan, &v, &eb), XM_BAD_PARAM, "Erf(NaN) 判坏参数");
    c.Check(v == kSentinel, "Erf(NaN) 不写 value");
    c.Check(eb.abs == 1.0 && eb.rel == 1.0, "Erf(NaN) 不写 err");
    c.Status(XmSpecial_Erfc(nan, &v, &eb), XM_BAD_PARAM, "Erfc(NaN) 判坏参数");
    c.Check(v == kSentinel, "Erfc(NaN) 不写 value");
    c.Check(eb.abs == 1.0 && eb.rel == 1.0, "Erfc(NaN) 不写 err");

    /* 空指针 */
    c.Status(XmSpecial_Erf(1.0, nullptr, &eb), XM_BAD_PARAM, "Erf 空 value 判坏参数");
    c.Status(XmSpecial_Erf(1.0, &v, nullptr), XM_BAD_PARAM, "Erf 空 err 判坏参数");
    c.Status(XmSpecial_Erfc(1.0, nullptr, &eb), XM_BAD_PARAM, "Erfc 空 value 判坏参数");
    c.Status(XmSpecial_Erfc(1.0, &v, nullptr), XM_BAD_PARAM, "Erfc 空 err 判坏参数");

    /* f32 档同样有负路径 */
    float fv = static_cast<float>(kSentinel);
    XmErrBound feb{1.0, 1.0};
    c.Status(XmSpecial_ErfF(static_cast<float>(nan), &fv, &feb), XM_BAD_PARAM, "ErfF(NaN) 判坏参数");
    c.Check(fv == static_cast<float>(kSentinel), "ErfF(NaN) 不写 value");
    c.Check(feb.abs == 1.0 && feb.rel == 1.0, "ErfF(NaN) 不写 err");
    c.Status(XmSpecial_ErfcF(static_cast<float>(nan), &fv, &feb), XM_BAD_PARAM, "ErfcF(NaN) 判坏参数");
    c.Check(fv == static_cast<float>(kSentinel), "ErfcF(NaN) 不写 value");
    c.Status(XmSpecial_ErfF(1.0f, nullptr, &feb), XM_BAD_PARAM, "ErfF 空 value 判坏参数");
    c.Status(XmSpecial_ErfF(1.0f, &fv, nullptr), XM_BAD_PARAM, "ErfF 空 err 判坏参数");
    c.Status(XmSpecial_ErfcF(1.0f, nullptr, &feb), XM_BAD_PARAM, "ErfcF 空 value 判坏参数");
    c.Status(XmSpecial_ErfcF(1.0f, &fv, nullptr), XM_BAD_PARAM, "ErfcF 空 err 判坏参数");
}

/// 锚点 12：与 MPFR 逐点对账（族档 ULP + 大 x 处 erfc 的相对误差 <= 1e-15）
void RunAnchor12Points(xmt::Case& c)
{
    for (int i = 0; i < kAnchorCount; ++i) {
        const Anchor& a = kAnchors[i];
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};

        /* erf */
        c.Status(XmSpecial_Erf(a.x, &v, &eb), XM_OK, "erf 锚点调用成功");
        c.UlpT("erf 与 MPFR 锚点同档", a.x, v, a.erf, kErfUlpTol);
        const double erfErr = std::fabs(v - a.erf);
        const double erfBound = std::fmax(eb.abs, eb.rel * std::fabs(v));
        c.NearT("erf 误差落在有效上界内", a.x, erfErr, 0.0, erfBound,
                "D-22 有效上界 = max(err.abs, err.rel*|value|)");
        /* 界覆盖**真实**误差（与"正确舍入值"的差在值正确时恒为 0 ⇒ 判据是空的） */
        c.NearT("erf 的有效上界覆盖真实误差", a.x, a.erfTrueErr, 0.0, erfBound,
                "真实误差 = |MPFR 真值 − 正确舍入值|（256 位，向 +∞ 舍入）");

        /* erfc */
        c.Status(XmSpecial_Erfc(a.x, &v, &eb), XM_OK, "erfc 锚点调用成功");
        c.UlpT("erfc 与 MPFR 锚点同档", a.x, v, a.erfc, kErfUlpTol);
        const double erfcErr = std::fabs(v - a.erfc);
        const double erfcBound = std::fmax(eb.abs, eb.rel * std::fabs(v));
        c.NearT("erfc 误差落在有效上界内", a.x, erfcErr, 0.0, erfcBound,
                "D-22 有效上界 = max(err.abs, err.rel*|value|)");
        /* ⚠ 这条守住 x < 0 整段：erfc(x) = 2 − erfc(−x) 的结果要**再舍入一次到
         *   double** ⇒ 漏计这一步时自报界比真实误差小一个数量级
         *   （曾实测：x = −1 真实误差 8.62e-17 而自报界 1.39e-17；
         *     x = −6 真实误差 2.15e-17 而自报界 1.58e-30）。 */
        c.NearT("erfc 的有效上界覆盖真实误差", a.x, a.erfcTrueErr, 0.0, erfcBound,
                "真实误差 = |MPFR 真值 − 正确舍入值|（256 位，向 +∞ 舍入）");

        /* 大 x 处 erfc 的相对误差（锚点 12 的专项判据） */
        if ((a.x >= 2.0) && (a.erfc > 0.0)) {
            c.RelT("大 x 处 erfc 相对误差 <= 1e-15", a.x, v, a.erfc, kErfcBigXRelTol,
                   "11 篇 §6 锚点 12：大 x 处 erfc 的相对误差 <= 1e-15");
        }
    }
}

/// 无穷远处的极限值（精确 ⇒ 误差界为 0）
void RunInfiniteLimits(xmt::Case& c)
{
    const double inf = std::numeric_limits<double>::infinity();
    double v = 0.0;
    XmErrBound eb{1.0, 1.0};

    c.Status(XmSpecial_Erf(inf, &v, &eb), XM_OK, "erf(+Inf) 成功");
    c.Check(v == 1.0, "erf(+Inf) = 1");
    c.Check(eb.abs == 0.0 && eb.rel == 0.0, "erf(+Inf) 的误差界为 0（精确极限）");
    c.Status(XmSpecial_Erf(-inf, &v, &eb), XM_OK, "erf(-Inf) 成功");
    c.Check(v == -1.0, "erf(-Inf) = -1");
    c.Check(eb.abs == 0.0 && eb.rel == 0.0, "erf(-Inf) 的误差界为 0（精确极限）");

    c.Status(XmSpecial_Erfc(inf, &v, &eb), XM_OK, "erfc(+Inf) 成功");
    c.Check(v == 0.0, "erfc(+Inf) = 0");
    c.Check(eb.abs == 0.0 && eb.rel == 0.0, "erfc(+Inf) 的误差界为 0（精确极限）");
    c.Status(XmSpecial_Erfc(-inf, &v, &eb), XM_OK, "erfc(-Inf) 成功");
    c.Check(v == 2.0, "erfc(-Inf) = 2");
    c.Check(eb.abs == 0.0 && eb.rel == 0.0, "erfc(-Inf) 的误差界为 0（精确极限）");
}

/// 锚点 13：恒等式 `erf + erfc = 1` 在 `|x| <= 1` 上相对差 <= 2^-53
/// @note `x = 5` **不在此断言范围内**（相消区不作断言，11 篇 §6 锚点 13 明写）。
void RunAnchor13Identity(xmt::Case& c)
{
    const double kGrid[] = {-1.0, -0.875, -0.75, -0.625, -0.5, -0.375, -0.25, -0.125,
                             0.0,   0.125,  0.25,  0.375,  0.5,   0.625,  0.75,  0.875, 1.0};
    const int kGridN = static_cast<int>(sizeof(kGrid) / sizeof(kGrid[0]));
    for (int i = 0; i < kGridN; ++i) {
        const double x = kGrid[i];
        double e = 0.0;
        double c2 = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Erf(x, &e, &eb), XM_OK, "erf 恒等式点成功");
        c.Status(XmSpecial_Erfc(x, &c2, &eb), XM_OK, "erfc 恒等式点成功");
        c.RelT("erf + erfc = 1（|x| <= 1）", x, e + c2, 1.0, kIdentityRelTol,
               "11 篇 §6 锚点 13 的可证最小容差 2^-53（MPFR @256 位实测：偏差只能是 0 或 -2^-53）");
        /* 结构断言：两个正确舍入值之和**不会超过 1**，且不低于 1 − 2 个末位单位 */
        const double dev = (e + c2) - 1.0;
        c.Check((dev == 0.0) || ((dev <= 0.0) && (dev >= -2.0 * kUlpAtOne)),
                "恒等式偏差是 0 或落在 [−2^-52, 0] 的末位单位网格上");
    }
}

/// 反例：朴素 `erfc = 1 − erf` 在 x = 5 处**必然红**（锚点 12 的判据在它身上失效）
void RunCounterExample(xmt::Case& c)
{
    const double x = 5.0;
    /* 锚点 12 的判据：大 x 处 erfc 的相对误差 <= 1e-15 */
    double erfcLib = 0.0;
    XmErrBound eb{0.0, 0.0};
    c.Status(XmSpecial_Erfc(x, &erfcLib, &eb), XM_OK, "erfc(5) 成功");
    const double truth = 1.5374597944280349e-12;  /* MPFR 4.2.2 @ 256 位 */

    /* 本库的专用实现：相对误差必须满足锚点 12 */
    c.RelT("专用 erfc(5) 相对误差 <= 1e-15", x, erfcLib, truth, kErfcBigXRelTol,
           "11 篇 §6 锚点 12：大 x 处 erfc 的相对误差 <= 1e-15");

    /* 朴素实现：erfc = 1 − erf（本库 erf 的返回值）⇒ 灾难性相消 */
    double erfLib = 0.0;
    c.Status(XmSpecial_Erf(x, &erfLib, &eb), XM_OK, "erf(5) 成功");
    const double naive = 1.0 - erfLib;
    const double naiveRel = RelDiff(naive, truth);

    /* 反例必须命中：朴素实现过不了锚点 12 的判据 */
    c.Check(naiveRel > kErfcBigXRelTol, "朴素 erfc = 1 - erf 过不了锚点 12 的 1e-15 判据");
    c.Check(naiveRel > kNaiveRelFloor, "朴素 erfc = 1 - erf 的相对误差 > 1e-10 ⇒ 反例命中");
    /* 朴素实现的绝对误差也被放大到远超 ULP 的量级 */
    c.Check(std::fabs(naive - truth) > 1.0e-17, "朴素实现的绝对误差 > 1e-17（远超末位量级）");
    /* 本库的专用实现与朴素实现**逐位不同**（证明走的不是同一条路） */
    c.Check(naive != erfcLib, "专用 erfc 与朴素 1-erfc 逐位不同");
}

/// 性质：奇偶性 / 对称性 / 单调性 / 值域
void RunProperties(xmt::Case& c)
{
    XmErrBound eb{0.0, 0.0};

    /* erf 是奇函数：erf(-x) = -erf(x) **逐位**成立 */
    for (int i = 0; i < kAnchorCount; ++i) {
        const double x = kAnchors[i].x;
        double pos = 0.0;
        double neg = 0.0;
        c.Status(XmSpecial_Erf(x, &pos, &eb), XM_OK, "erf(x) 成功");
        c.Status(XmSpecial_Erf(-x, &neg, &eb), XM_OK, "erf(-x) 成功");
        c.Check(neg == -pos, "erf(-x) = -erf(x) 逐位成立");
    }

    /* erfc 对称性：erfc(x) + erfc(-x) = 2（11 篇 §4.10；DD 组合 ⇒ 无相消放大）
     * ⚠ 口径：必须用**对称式**（"和 = 2"）而不是 "erfc(-x) = 2 - erfc(x)"——后者在
     *   x < 0 时方向就反了（erfc(-x) 是大值，2 - erfc(x) 是小值，差 1 个数量级）。
     * ⚠ 容差：绝对容差（末位量级按 ulp(2) 计）。相对容差会被小量放大——x = 1.5 时
     *   小量 0.0339 相对 ulp(2) 的放大就有 1.3e-14。 */
    for (int i = 0; i < kAnchorCount; ++i) {
        const double x = kAnchors[i].x;
        double pos = 0.0;
        double neg = 0.0;
        c.Status(XmSpecial_Erfc(x, &pos, &eb), XM_OK, "erfc(x) 成功");
        c.Status(XmSpecial_Erfc(-x, &neg, &eb), XM_OK, "erfc(-x) 成功");
        c.NearT("erfc(x) + erfc(-x) = 2", x, pos + neg, 2.0, 4.4e-16,
                "11 篇 §4.10 对称性：绝对容差按 ulp(2) 的量级（减法的末位舍入）");
    }

    /* 值域：|erf| <= 1、0 <= erfc <= 2 */
    for (int i = 0; i < kAnchorCount; ++i) {
        const double x = kAnchors[i].x;
        double e = 0.0;
        double c2 = 0.0;
        c.Status(XmSpecial_Erf(x, &e, &eb), XM_OK, "erf 值域点成功");
        c.Check(std::fabs(e) <= 1.0, "|erf(x)| <= 1");
        c.Status(XmSpecial_Erfc(x, &c2, &eb), XM_OK, "erfc 值域点成功");
        c.Check(c2 >= 0.0 && c2 <= 2.0, "0 <= erfc(x) <= 2");
    }

    /* 单调性：erf 在 [-3, 3] 上**严格递增**（导数 2/√π·e^{−x²} > 0） */
    double prev = 0.0;
    c.Status(XmSpecial_Erf(-3.0, &prev, &eb), XM_OK, "erf 单调性起点成功");
    for (int i = 1; i <= 24; ++i) {
        const double x = -3.0 + 0.25 * static_cast<double>(i);
        double cur = 0.0;
        c.Status(XmSpecial_Erf(x, &cur, &eb), XM_OK, "erf 单调性点成功");
        c.Check(cur > prev, "erf 在 [-3,3] 上严格递增");
        prev = cur;
    }

    /* 单调性：erf 在整个采样区间上**非减**（|x| > 6 时饱和为 ±1） */
    prev = -1.0;
    for (int i = 0; i <= 64; ++i) {
        const double x = -8.0 + 0.25 * static_cast<double>(i);
        double cur = 0.0;
        c.Status(XmSpecial_Erf(x, &cur, &eb), XM_OK, "erf 非减性点成功");
        c.Check(cur >= prev, "erf 在 [-8,8] 上非减");
        prev = cur;
    }

    /* 单调性：erfc 在 [0, 8] 上**严格递减** */
    double prevC = 0.0;
    c.Status(XmSpecial_Erfc(0.0, &prevC, &eb), XM_OK, "erfc 单调性起点成功");
    for (int i = 1; i <= 32; ++i) {
        const double x = 0.25 * static_cast<double>(i);
        double cur = 0.0;
        c.Status(XmSpecial_Erfc(x, &cur, &eb), XM_OK, "erfc 单调性点成功");
        c.Check(cur < prevC, "erfc 在 [0,8] 上严格递减");
        prevC = cur;
    }
}

/// 可复现性（同输入两次调用逐位相同）
void RunReproducibility(xmt::Case& c)
{
    const double kGrid[] = {0.0, 0.1, -0.1, 0.5, -0.5, 1.0, -1.0, 2.0, -2.0, 3.5, 5.0, -5.0, 8.0, 27.0};
    const int kGridN = static_cast<int>(sizeof(kGrid) / sizeof(kGrid[0]));
    for (int i = 0; i < kGridN; ++i) {
        const double x = kGrid[i];
        double a = 0.0;
        double b = 0.0;
        XmErrBound e1{0.0, 0.0};
        XmErrBound e2{0.0, 0.0};
        c.Status(XmSpecial_Erf(x, &a, &e1), XM_OK, "erf 第一次调用成功");
        c.Status(XmSpecial_Erf(x, &b, &e2), XM_OK, "erf 第二次调用成功");
        c.Check(a == b, "erf 两次调用逐位相同");
        c.Status(XmSpecial_Erfc(x, &a, &e1), XM_OK, "erfc 第一次调用成功");
        c.Status(XmSpecial_Erfc(x, &b, &e2), XM_OK, "erfc 第二次调用成功");
        c.Check(a == b, "erfc 两次调用逐位相同");
    }

    /* f32 档同样可复现 */
    for (int i = 0; i < kGridN; ++i) {
        const float x = static_cast<float>(kGrid[i]);
        float a = 0.0f;
        float b = 0.0f;
        XmErrBound e1{0.0, 0.0};
        XmErrBound e2{0.0, 0.0};
        c.Status(XmSpecial_ErfF(x, &a, &e1), XM_OK, "erfF 第一次调用成功");
        c.Status(XmSpecial_ErfF(x, &b, &e2), XM_OK, "erfF 第二次调用成功");
        c.Check(a == b, "erfF 两次调用逐位相同");
        c.Status(XmSpecial_ErfcF(x, &a, &e1), XM_OK, "erfcF 第一次调用成功");
        c.Status(XmSpecial_ErfcF(x, &b, &e2), XM_OK, "erfcF 第二次调用成功");
        c.Check(a == b, "erfcF 两次调用逐位相同");
    }
}

/// f32 档：与 f64 锚点一致（末位舍入量级），且两档同源
void RunFloatTier(xmt::Case& c)
{
    /* f32 的末位舍入：相对差 <= 2^-23（两个半 ULP 之和：
     * 真值→f64 的 0.5 ulp + f64→f32 的 0.5 ulp）
     * ⚠ 真值落在 f32 的**次正规区**时，f32 的分辨率不再随真值缩小，而是被
     *   次正规步长（1.401298464324817e-45）钉住 ⇒ 相对容差会假红（x = 10 处真值
     *   2.0885e-45，f32 的正确舍入值是 1 个次正规单位 ⇒ 相对差 0.33）。
     *   ⇒ 容差取 max(相对容差, 次正规步长)。 */
    const double kF32RelTol = 1.1920928955078125e-07;  /* 2^-23 */
    const double kF32DenormMin = 1.401298464324817e-45; /* 最小正次正规 float */
    for (int i = 0; i < kAnchorCount; ++i) {
        const Anchor& a = kAnchors[i];
        float f = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_ErfF(static_cast<float>(a.x), &f, &eb), XM_OK, "erfF 锚点调用成功");
        c.RelT("erfF 与 f64 锚点一致", a.x, static_cast<double>(f), a.erf, kF32RelTol,
               "f32 末位舍入：两个半 ULP 之和 = 2^-23");
        c.Status(XmSpecial_ErfcF(static_cast<float>(a.x), &f, &eb), XM_OK, "erfcF 锚点调用成功");
        if (a.erfc != 0.0) {
            const double tol = std::fmax(kF32RelTol * std::fabs(a.erfc), kF32DenormMin);
            c.NearT("erfcF 与 f64 锚点一致", a.x, static_cast<double>(f), a.erfc, tol,
                    "f32 末位舍入；次正规区按次正规步长取地板（f32 的分辨率下限）");
        }
    }
}

/// D-22 误差界口径：判据用**有效上界** = max(abs, rel·|value|)；不得只读 abs
void RunErrBoundSemantics(xmt::Case& c)
{
    for (int i = 0; i < kAnchorCount; ++i) {
        const Anchor& a = kAnchors[i];
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Erf(a.x, &v, &eb), XM_OK, "erf 误差界点成功");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "erf 的误差界两个分量皆非负");
        const double eff = std::fmax(eb.abs, eb.rel * std::fabs(v));
        c.Check(std::isfinite(eff), "erf 的有效上界是有限量");
        c.Check(eff >= std::fabs(v - a.erf), "erf 的实测误差落在有效上界内");

        c.Status(XmSpecial_Erfc(a.x, &v, &eb), XM_OK, "erfc 误差界点成功");
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "erfc 的误差界两个分量皆非负");
        const double effC = std::fmax(eb.abs, eb.rel * std::fabs(v));
        c.Check(std::isfinite(effC), "erfc 的有效上界是有限量");
        c.Check(effC >= std::fabs(v - a.erfc), "erfc 的实测误差落在有效上界内");
    }
}

} /* namespace */

int XmTest_SpecialErrorFunction_Run(void)
{
    xmt::Case c;
    RunNegPath(c);
    RunAnchor12Points(c);
    RunInfiniteLimits(c);
    RunAnchor13Identity(c);
    RunCounterExample(c);
    RunProperties(c);
    RunReproducibility(c);
    RunFloatTier(c);
    RunErrBoundSemantics(c);
    return c.Report("SpecialErrorFunction");
}
