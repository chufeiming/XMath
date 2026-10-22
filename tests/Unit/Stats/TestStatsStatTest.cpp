/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestStatsStatTest.cpp
 *  模块:   tests/Unit/Stats（L8 随机数与统计） / 统计检验套件
 *  职责:   卡方检验与 KS 检验的断言（含 p 值与临界值语义）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **oracle 必须与被测实现走不同的路径**，否则是"自己验自己"：
 *      ① 卡方 p 值的参照用**偶数自由度下的闭式**（`P(χ²_{2m} >= x) =
 *         e^{−x/2}·Σ_{j=0}^{m−1}(x/2)^j/j!`）—— 被测实现走 **L7 的正则化不完全
 *         Γ** ⇒ 两条**结构独立**的路径；
 *      ② KS 的 p 值参照用**独立重写的级数**（不提前退出、不用补偿求和）；
 *      ③ KS 的**统计量 D** 用**构造样本**给出**解析可算**的期望值
 *         （`x_i = F⁻¹((i+0.5)/n)` ⇒ `D = 0.5/n`）⇒ 这一条同时**交叉验证了
 *         参考分布 CDF 的实现**（被测走 L7 的 erfc，构造走 L7 的 erf ⇒ 两条路
 *         径）。
 *
 *      **正例与反例同权重**（12 篇 §6 锚点 20）：期望频数完全正确 ⇒ **不拒绝**；
 *      期望频数明显错误 ⇒ **拒绝**。只测正例的检验等于没测。
 *
 *      **自由度必须被断言**（12 篇 §6 锚点 22）："3 个箱 + 1 个拟合参数" ⇒
 *      `dof == 3 − 1 − 1`。扣错自由度会让 p 值偏大、检验变钝 ⇒ 这是最难发现的
 *      一类缺陷。
 *
 *      **枚举子集合之外的取值用 memcpy 构造**（21 篇 §3.2 的唯一公认写法）：直接写
 *      `static_cast<XmStatsRefDist>(3)` 会被 `-Wconversion` 判红，而本用例要测的
 *      正是"运行期拿到不支持的参考分布时的行为"。⚠ 取值用 **3**（**不是 99**）：
 *      3 落在该枚举的取值域 [0,3] 内 ⇒ 读它是**良定义**的；99 落在取值域之外 ⇒
 *      按 C++17 [dcl.enum]/8 读它是**未定义行为**（UBSan 实测判红）⇒ 不用。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、XMath/Core/Precision.h、XMath/Core/Status.h、
 *          XMath/Stats/Test.h、XMath/Stats/Distribution.h、
 *          unit/stats/statstestsupport
 *  导出:   XmTest_StatsStatTest_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-23  rev2  填充真实断言（W13-L8c：L8 统计检验套件）
 *      2026-10-23  rev3  越界枚举取值由 99 改为 3（99 落在枚举取值域之外 ⇒ 读它是
 *                      未定义行为 ⇒ UBSan 的 enum 检查判红；3 在取值域内 ⇒ 良定义）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Stats/Distribution.h"
#include "XMath/Stats/Test.h"

#include "Unit/Stats/StatsTestSupport.hpp"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

namespace {

/// 套件用的熵
const uint64_t kEntropy[2] = {UINT64_C(0x0F1E2D3C4B5A6978), UINT64_C(0x13579BDF2468ACE0)};

/// 建一个已播种的分布层发生器
bool MakeGen(XmStatsGenerator* g)
{
    g->structSize = static_cast<uint32_t>(sizeof(XmStatsGenerator));
    for (int i = 0; i < 3; ++i) {
        g->reserved[i] = 0U;
    }
    g->bitgen.structSize = static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
    g->bitgen.kind = 0U;
    for (int i = 0; i < 7; ++i) {
        g->bitgen.reserved[i] = 0U;
    }
    for (int i = 0; i < 8; ++i) {
        g->bitgen.state[i] = 0ULL;
    }
    for (int i = 0; i < 4; ++i) {
        g->bitgen.aux[i] = 0ULL;
    }
    return XmStats_GeneratorCreate(g, XM_BITGEN_PCG64DXSM, kEntropy, 2U) == XM_OK;
}

/// 卡方上尾概率的**参照实现**（偶数自由度下的闭式；与被测的 L7 Γ 路径独立）
/// @param[in] statistic 检验统计量
/// @param[in] dof       自由度（**必须是偶数**）
/// @return `P(χ²_dof >= statistic)`
double ChiSquareUpperTailRef(double statistic, int64_t dof)
{
    const int64_t m = dof / 2;
    const double t = 0.5 * statistic;
    double term = 1.0;
    double sum = 1.0;
    for (int64_t j = 1; j < m; ++j) {
        term = term * t / static_cast<double>(j);
        sum += term;
    }
    return std::exp(-t) * sum;
}

/// Kolmogorov 上尾概率的**参照实现**（独立重写的级数；不提前退出）
/// @param[in] lambda 标准化统计量（> 0）
/// @return `2·Σ_{k≥1} (−1)^{k−1}·exp(−2k²λ²)`
double KolmogorovUpperTailRef(double lambda)
{
    const double l2 = 2.0 * lambda * lambda;
    double sum = 0.0;
    for (int k = 1; k <= 20000; ++k) {
        const double kd = static_cast<double>(k);
        const double term = std::exp(-l2 * kd * kd);
        sum += (((k % 2) == 1) ? term : -term);
    }
    return 2.0 * sum;
}

/// 构造"恰好来自参考分布"的样本：`x_i = F⁻¹((i+0.5)/n)`
/// @param[in] dist 参考分布
/// @param[in] n    样本数
/// @return 样本值
std::vector<double> MakeExactQuantileSample(XmStatsRefDist dist, int64_t n)
{
    std::vector<double> v;
    v.reserve(static_cast<size_t>(n));
    for (int64_t i = 0; i < n; ++i) {
        const double p = (static_cast<double>(i) + 0.5) / static_cast<double>(n);
        double x = 0.0;
        if (dist == XM_REFDIST_UNIFORM) {
            x = p;
        } else if (dist == XM_REFDIST_EXPONENTIAL) {
            x = -std::log1p(-p);  ///< Exp(1) 的分位数：F⁻¹(p) = −ln(1−p)
        } else {
            x = xmt::stats::NormalQuantile(p);  ///< 走 L7 的 erf（二分反解）
        }
        v.push_back(x);
    }
    return v;
}

/// 填一份哨兵检验结果（供负路径复用）
XmStatsTestResult MakeSentinelResult()
{
    XmStatsTestResult r = {};
    r.structSize = static_cast<uint32_t>(sizeof(XmStatsTestResult));
    r.statistic = -1.2345678901234567e-301;
    r.pValue = -1.2345678901234567e-301;
    r.dof = static_cast<int64_t>(0x5A5A5A5A);
    r.rejected = 0x5AU;
    for (int i = 0; i < 7; ++i) {
        r.reserved[i] = 0x5AU;
    }
    return r;
}

/// 填一份哨兵误差界
XmErrBound MakeSentinelBound()
{
    XmErrBound e = {};
    e.abs = -1.2345678901234567e-301;
    e.rel = -1.2345678901234567e-301;
    return e;
}

/// 断言"失败路径没有写任何出参"
/// @param[in,out] c   用例台账
/// @param[in]     tag 用例标签
/// @param[in]     r   检验结果（失败后应逐位未变）
/// @param[in]     e   误差界（失败后应逐位未变）
void CheckUntouched(xmt::Case& c, const char* tag, const XmStatsTestResult& r, const XmErrBound& e)
{
    c.Ulp(tag, r.statistic, -1.2345678901234567e-301, 0.0);
    c.Ulp(tag, r.pValue, -1.2345678901234567e-301, 0.0);
    c.Check(r.dof == static_cast<int64_t>(0x5A5A5A5A), tag);
    c.Check(r.rejected == 0x5AU, tag);
    c.Ulp(tag, e.abs, -1.2345678901234567e-301, 0.0);
    c.Ulp(tag, e.rel, -1.2345678901234567e-301, 0.0);
}

/// ── 判据一：卡方 —— 期望频数完全正确 ⇒ 不拒绝 ──────────────────────────────
void RunChiSquarePerfectFit(xmt::Case& c)
{
    const int64_t obs[5] = {20, 20, 20, 20, 20};
    const double exp[5] = {20.0, 20.0, 20.0, 20.0, 20.0};
    XmStatsChiSquareSpec spec = {};
    spec.structSize = static_cast<uint32_t>(sizeof(XmStatsChiSquareSpec));
    spec.binCount = 5;
    spec.observed = obs;
    spec.expected = exp;
    spec.fittedParams = 0;
    spec.alpha = 0.05;
    XmStatsTestResult r = MakeSentinelResult();
    XmErrBound e = MakeSentinelBound();
    XmCert cert = XM_CERT_EXACT;

    c.Status(XmStats_ChiSquareGof(&spec, &r, &e, &cert), XM_OK, "卡方：完全匹配应成功");
    c.Check(r.statistic == 0.0, "卡方：完全匹配 ⇒ 统计量恰为 0（每项 (O−E)²/E 都为 0）");
    c.Rel("卡方：完全匹配 ⇒ p 值 = 1", r.pValue, 1.0, 1.0e-12,
          "P(χ²_4 >= 0) = 1（χ² 分布的支持在 [0,∞)）");
    c.Check(r.dof == 4, "卡方：完全匹配 ⇒ 自由度 = 箱数 − 1 − 拟合参数数 = 5 − 1 − 0");
    c.Check(r.rejected == 0U, "卡方：完全匹配 ⇒ 不拒绝原假设（12 篇 §6 锚点 20 的正例）");
    c.Check(cert == XM_CERT_UNVERIFIED, "卡方：前提充分 ⇒ 判定为 UNVERIFIED（渐近近似，非认证）");
    c.Check(e.abs >= 0.0, "卡方：err.abs 恒非负");
    c.Check(e.rel >= 0.0, "卡方：err.rel 恒非负");
    c.Check(r.pValue >= 0.0 && r.pValue <= 1.0, "卡方：p 值恒在 [0,1] 内");
}

/// ── 判据二：卡方 —— 期望频数明显错误 ⇒ 拒绝 ────────────────────────────────
void RunChiSquareReject(xmt::Case& c)
{
    const int64_t obs[5] = {20, 20, 20, 20, 20};
    const double exp[5] = {10.0, 10.0, 10.0, 10.0, 60.0};
    XmStatsChiSquareSpec spec = {};
    spec.structSize = static_cast<uint32_t>(sizeof(XmStatsChiSquareSpec));
    spec.binCount = 5;
    spec.observed = obs;
    spec.expected = exp;
    spec.fittedParams = 0;
    spec.alpha = 0.05;
    XmStatsTestResult r = MakeSentinelResult();
    XmErrBound e = MakeSentinelBound();
    XmCert cert = XM_CERT_EXACT;

    c.Status(XmStats_ChiSquareGof(&spec, &r, &e, &cert), XM_OK, "卡方：错误期望应成功");
    /* χ² = 4·(10²/10) + (40²/60) = 40 + 26.6667 = 66.6667 */
    c.Rel("卡方：错误期望 ⇒ 统计量 = 400/6", r.statistic, 400.0 / 6.0, 1.0e-13,
          "解析值：Σ(O−E)²/E = 4×(10²/10) + 40²/60 = 40 + 26.6667");
    c.Check(r.dof == 4, "卡方：错误期望 ⇒ 自由度仍为 4（拟合参数数为 0）");
    /* ⚠ **用绝对容差而不是相对容差**：被测实现的 p 值走 `1 − P(a,x)`（L7 的 Γ
     * 路径）⇒ 远尾处的**绝对**精度下限 ≈ u（1.1e-16）⇒ 相对精度按 u/p 退化
     * （此处 p ≈ 1.15e-13 ⇒ 相对误差约 3e-4）。参照用偶数自由度下的闭式
     * （结构独立的路径）⇒ 二者的**绝对**差 <= 1e-15。 */
    c.Near("卡方：错误期望 ⇒ p 值与闭式参照一致（绝对容差 1e-15）", r.pValue,
           ChiSquareUpperTailRef(r.statistic, r.dof), 1.0e-15,
           "参照：偶数自由度下的闭式 P(χ²_{2m} >= x) = e^{−x/2}·Σ(x/2)^j/j!；被测走 `1 − P` ⇒ 远尾的绝对精度下限 ≈ u（12 篇 §4.8 的 p 值渐近语义）");
    c.Check(r.pValue < 0.01, "卡方：错误期望 ⇒ 拒绝原假设（12 篇 §6 锚点 20 的反例）");
    c.Check(r.rejected == 1U, "卡方：错误期望 ⇒ rejected 标志置位");
}

/// ── 判据三：卡方 —— 自由度扣除拟合参数（12 篇 §6 锚点 22） ─────────────────
void RunChiSquareDegreesOfFreedom(xmt::Case& c)
{
    const int64_t obs[3] = {20, 20, 20};
    const double exp[3] = {20.0, 20.0, 20.0};
    XmStatsChiSquareSpec spec = {};
    spec.structSize = static_cast<uint32_t>(sizeof(XmStatsChiSquareSpec));
    spec.binCount = 3;
    spec.observed = obs;
    spec.expected = exp;
    spec.fittedParams = 1;
    spec.alpha = 0.05;
    XmStatsTestResult r = MakeSentinelResult();
    XmErrBound e = MakeSentinelBound();
    XmCert cert = XM_CERT_EXACT;

    c.Status(XmStats_ChiSquareGof(&spec, &r, &e, &cert), XM_OK, "卡方：3 箱 + 1 拟合参数应成功");
    c.Check(r.dof == 1, "卡方：3 个箱 + 1 个拟合参数 ⇒ dof == 3 − 1 − 1 == 1（防止 p 值偏大）");
    c.Check(cert == XM_CERT_INCONCLUSIVE, "卡方：有效箱数 < 5 ⇒ 判定不充分（INCONCLUSIVE）");
    c.Check(r.rejected == 0U, "卡方：判定不充分 ⇒ 不给决策（rejected 恒为 0）");
}

/// ── 判据四：卡方 —— 期望频数 < 5 的箱不参与统计量也不计入自由度 ────────────
void RunChiSquareSmallExpectedBins(xmt::Case& c)
{
    const int64_t obs[5] = {10, 10, 10, 10, 2};
    const double exp[5] = {10.0, 10.0, 10.0, 10.0, 2.0};
    XmStatsChiSquareSpec spec = {};
    spec.structSize = static_cast<uint32_t>(sizeof(XmStatsChiSquareSpec));
    spec.binCount = 5;
    spec.observed = obs;
    spec.expected = exp;
    spec.fittedParams = 0;
    spec.alpha = 0.05;
    XmStatsTestResult r = MakeSentinelResult();
    XmErrBound e = MakeSentinelBound();
    XmCert cert = XM_CERT_EXACT;

    c.Status(XmStats_ChiSquareGof(&spec, &r, &e, &cert), XM_OK, "卡方：含小期望频数的箱应成功");
    c.Check(r.statistic == 0.0, "卡方：期望频数 < 5 的箱被剔除 ⇒ 统计量仍为 0");
    c.Check(r.dof == 3, "卡方：被剔除的箱不计入自由度 ⇒ dof == 4 − 1 == 3");
}

/// ── 判据五：卡方 —— 确定性 ──────────────────────────────────────────────────
void RunChiSquareDeterminism(xmt::Case& c)
{
    const int64_t obs[4] = {15, 25, 30, 30};
    const double exp[4] = {20.0, 20.0, 30.0, 30.0};
    XmStatsChiSquareSpec spec = {};
    spec.structSize = static_cast<uint32_t>(sizeof(XmStatsChiSquareSpec));
    spec.binCount = 4;
    spec.observed = obs;
    spec.expected = exp;
    spec.fittedParams = 0;
    spec.alpha = 0.05;
    XmStatsTestResult a = MakeSentinelResult();
    XmStatsTestResult b = MakeSentinelResult();
    XmErrBound ea = MakeSentinelBound();
    XmErrBound eb = MakeSentinelBound();
    XmCert ca = XM_CERT_EXACT;
    XmCert cb = XM_CERT_EXACT;

    c.Status(XmStats_ChiSquareGof(&spec, &a, &ea, &ca), XM_OK, "卡方（第一次）应成功");
    c.Status(XmStats_ChiSquareGof(&spec, &b, &eb, &cb), XM_OK, "卡方（第二次）应成功");
    c.Ulp("卡方：同一输入两次调用 ⇒ 统计量逐位相同", a.statistic, b.statistic, 0.0);
    c.Ulp("卡方：同一输入两次调用 ⇒ p 值逐位相同", a.pValue, b.pValue, 0.0);
    c.Ulp("卡方：同一输入两次调用 ⇒ 误差界逐位相同", ea.abs, eb.abs, 0.0);
    c.Check(a.dof == b.dof, "卡方：同一输入两次调用 ⇒ 自由度相同");
    c.Check(a.rejected == b.rejected, "卡方：同一输入两次调用 ⇒ 决策相同");
}

/// ── 判据六：KS —— 统计量 D 的解析可算值（三个内置参考分布） ────────────────
void RunKsStatisticAnalytic(xmt::Case& c)
{
    const int64_t n = 100;
    const XmStatsRefDist dists[3] = {XM_REFDIST_UNIFORM, XM_REFDIST_NORMAL, XM_REFDIST_EXPONENTIAL};
    for (int k = 0; k < 3; ++k) {
        const XmStatsRefDist dist = dists[k];
        const std::vector<double> v = MakeExactQuantileSample(dist, n);
        XmStatsKsSpec spec = {};
        spec.structSize = static_cast<uint32_t>(sizeof(XmStatsKsSpec));
        spec.count = n;
        spec.values = v.data();
        spec.refDist = dist;
        spec.alpha = 0.05;
        XmStatsTestResult r = MakeSentinelResult();
        XmErrBound e = MakeSentinelBound();
        XmCert cert = XM_CERT_EXACT;

        c.Status(XmStats_KsOneSample(&spec, &r, &e, &cert), XM_OK, "KS：构造样本应成功");
        c.Near("KS：统计量 D = 0.5/n（构造样本 x_i = F⁻¹((i+0.5)/n)）", r.statistic, 0.5 / 100.0,
               1.0e-13, "解析值：D⁺ = D⁻ = 0.5/n（n = 100）⇒ D = 0.005");
        c.Check(r.pValue > 0.05, "KS：来自参考分布的样本 ⇒ 不拒绝（p > 0.05）");
        c.Check(r.rejected == 0U, "KS：来自参考分布的样本 ⇒ rejected = 0");
        c.Check(cert == XM_CERT_UNVERIFIED, "KS：样本量充分 ⇒ 判定为 UNVERIFIED（渐近近似）");
        c.Check(r.dof == 1, "KS：单样本 KS 的渐近分布无参数 ⇒ 自由度记 1");
        c.Check(r.pValue >= 0.0 && r.pValue <= 1.0, "KS：p 值恒在 [0,1] 内");
        c.Check(e.abs >= 0.0, "KS：err.abs 恒非负");
    }
}

/// ── 判据七：KS —— 平移后的样本 ⇒ 拒绝 ──────────────────────────────────────
void RunKsRejectShifted(xmt::Case& c)
{
    const int64_t n = 200;
    std::vector<double> v = MakeExactQuantileSample(XM_REFDIST_NORMAL, n);
    for (size_t i = 0; i < v.size(); ++i) {
        v[i] += 0.5;  ///< 整体平移 0.5 个标准差
    }
    XmStatsKsSpec spec = {};
    spec.structSize = static_cast<uint32_t>(sizeof(XmStatsKsSpec));
    spec.count = n;
    spec.values = v.data();
    spec.refDist = XM_REFDIST_NORMAL;
    spec.alpha = 0.05;
    XmStatsTestResult r = MakeSentinelResult();
    XmErrBound e = MakeSentinelBound();
    XmCert cert = XM_CERT_EXACT;

    c.Status(XmStats_KsOneSample(&spec, &r, &e, &cert), XM_OK, "KS：平移样本应成功");
    /* 平移 0.5σ ⇒ 经验 CDF 与参考 CDF 的最大差 ≈ 0.5·φ(0) + 0.5/n
     * （φ(0) = 0.3989422804014327；n = 200 ⇒ 0.5/n = 0.0025） */
    c.Near("KS：平移 0.5σ ⇒ 统计量 D ≈ 0.5·φ(0) + 0.5/n", r.statistic,
           0.5 * 0.39894228040143267794 + 0.5 / 200.0, 5.0e-3,
           "解析值：平移量 0.5 ⇒ CDF 差 ≈ 0.5·φ(x)；φ 的最大值在 x = 0 ⇒ 0.5·φ(0)（网格取样有 1e-3 级偏差）");
    c.Check(r.pValue < 0.01, "KS：平移样本 ⇒ 拒绝原假设（p < 0.01）");
    c.Check(r.rejected == 1U, "KS：平移样本 ⇒ rejected 标志置位");
    c.Rel("KS：p 值与独立级数参照一致", r.pValue,
          KolmogorovUpperTailRef((std::sqrt(static_cast<double>(n)) + 0.12
                                  + (0.11 / std::sqrt(static_cast<double>(n))))
                                 * r.statistic),
          1.0e-9, "参照：独立重写的 Kolmogorov 级数（不提前退出、不用补偿求和）");
}

/// ── 判据八：KS —— 小样本 ⇒ 判定不充分；样本量不足 ⇒ 域外 ──────────────────
void RunKsSmallSample(xmt::Case& c)
{
    const std::vector<double> tiny = {0.1, 0.2, 0.3, 0.4};
    XmStatsKsSpec spec = {};
    spec.structSize = static_cast<uint32_t>(sizeof(XmStatsKsSpec));
    spec.count = 4;
    spec.values = tiny.data();
    spec.refDist = XM_REFDIST_UNIFORM;
    spec.alpha = 0.05;
    XmStatsTestResult r = MakeSentinelResult();
    XmErrBound e = MakeSentinelBound();
    XmCert cert = XM_CERT_EXACT;

    c.Status(XmStats_KsOneSample(&spec, &r, &e, &cert), XM_DOMAIN, "KS：样本量 < 5 ⇒ 域外");
    CheckUntouched(c, "KS：域外失败后出参未被写入", r, e);

    const std::vector<double> small = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0};
    spec.count = 10;
    spec.values = small.data();
    c.Status(XmStats_KsOneSample(&spec, &r, &e, &cert), XM_OK, "KS：样本量 = 10 应成功");
    c.Check(cert == XM_CERT_INCONCLUSIVE, "KS：样本量 < 20 ⇒ 判定不充分（INCONCLUSIVE）");
    c.Check(r.rejected == 0U, "KS：判定不充分 ⇒ 不给决策（rejected 恒为 0）");
    c.Check(r.statistic >= 0.0, "KS：统计量非负");
}

/// ── 判据九：KS —— 确定性 ────────────────────────────────────────────────────
void RunKsDeterminism(xmt::Case& c)
{
    const int64_t n = 60;
    const std::vector<double> v = MakeExactQuantileSample(XM_REFDIST_UNIFORM, n);
    XmStatsKsSpec spec = {};
    spec.structSize = static_cast<uint32_t>(sizeof(XmStatsKsSpec));
    spec.count = n;
    spec.values = v.data();
    spec.refDist = XM_REFDIST_UNIFORM;
    spec.alpha = 0.05;
    XmStatsTestResult a = MakeSentinelResult();
    XmStatsTestResult b = MakeSentinelResult();
    XmErrBound ea = MakeSentinelBound();
    XmErrBound eb = MakeSentinelBound();
    XmCert ca = XM_CERT_EXACT;
    XmCert cb = XM_CERT_EXACT;

    c.Status(XmStats_KsOneSample(&spec, &a, &ea, &ca), XM_OK, "KS（第一次）应成功");
    c.Status(XmStats_KsOneSample(&spec, &b, &eb, &cb), XM_OK, "KS（第二次）应成功");
    c.Ulp("KS：同一输入两次调用 ⇒ 统计量逐位相同", a.statistic, b.statistic, 0.0);
    c.Ulp("KS：同一输入两次调用 ⇒ p 值逐位相同", a.pValue, b.pValue, 0.0);
    c.Ulp("KS：同一输入两次调用 ⇒ 误差界逐位相同", ea.abs, eb.abs, 0.0);
    c.Check(a.rejected == b.rejected, "KS：同一输入两次调用 ⇒ 决策相同");
}

/// ── 判据十：KS —— 正态样本（真实采样）不拒绝 ────────────────────────────────
void RunKsRealNormalSample(xmt::Case& c)
{
    XmStatsGenerator g{};
    if (!MakeGen(&g)) {
        c.Check(false, "KS 正态样本判据：发生器应可创建");
        return;
    }
    const int64_t n = 1000;
    std::vector<double> v;
    v.reserve(static_cast<size_t>(n));
    for (int64_t i = 0; i < n; ++i) {
        double s = 0.0;
        if (XmStats_StandardNormal(&g, &s) != XM_OK) {
            c.Check(false, "KS 正态样本判据：采样应成功");
            return;
        }
        v.push_back(s);
    }
    XmStatsKsSpec spec = {};
    spec.structSize = static_cast<uint32_t>(sizeof(XmStatsKsSpec));
    spec.count = n;
    spec.values = v.data();
    spec.refDist = XM_REFDIST_NORMAL;
    spec.alpha = 0.05;
    XmStatsTestResult r = MakeSentinelResult();
    XmErrBound e = MakeSentinelBound();
    XmCert cert = XM_CERT_EXACT;

    c.Status(XmStats_KsOneSample(&spec, &r, &e, &cert), XM_OK, "KS：真实正态样本应成功");
    c.Check(r.statistic < 0.1, "KS：真实正态样本 ⇒ 统计量 D 很小（n = 1000 时 D 的量级 ~1/√n）");
    c.Check(r.pValue > 0.01, "KS：真实正态样本 ⇒ 不拒绝（p > 0.01；固定种子 ⇒ 结果确定）");
    c.Check(r.rejected == 0U, "KS：真实正态样本 ⇒ rejected = 0");
}

/// ── 判据十一：负路径 ────────────────────────────────────────────────────────
void RunNegativePaths(xmt::Case& c)
{
    const int64_t obs[4] = {10, 10, 10, 10};
    const double exp[4] = {10.0, 10.0, 10.0, 10.0};
    XmStatsChiSquareSpec spec = {};
    spec.structSize = static_cast<uint32_t>(sizeof(XmStatsChiSquareSpec));
    spec.binCount = 4;
    spec.observed = obs;
    spec.expected = exp;
    spec.fittedParams = 0;
    spec.alpha = 0.05;
    XmStatsTestResult r = MakeSentinelResult();
    XmErrBound e = MakeSentinelBound();
    XmCert cert = XM_CERT_EXACT;

    c.Status(XmStats_ChiSquareGof(nullptr, &r, &e, &cert), XM_BAD_PARAM, "卡方：空 spec ⇒ 坏参数");
    c.Status(XmStats_ChiSquareGof(&spec, nullptr, &e, &cert), XM_BAD_PARAM, "卡方：空 out ⇒ 坏参数");
    c.Status(XmStats_ChiSquareGof(&spec, &r, nullptr, &cert), XM_BAD_PARAM, "卡方：空 err ⇒ 坏参数");
    c.Status(XmStats_ChiSquareGof(&spec, &r, &e, nullptr), XM_BAD_PARAM, "卡方：空 cert ⇒ 坏参数");
    CheckUntouched(c, "卡方：空指针失败后出参未被写入", r, e);

    XmStatsChiSquareSpec bad = spec;
    bad.structSize = static_cast<uint32_t>(sizeof(XmStatsChiSquareSpec)) + 1U;
    c.Status(XmStats_ChiSquareGof(&bad, &r, &e, &cert), XM_BAD_PARAM, "卡方：structSize 不匹配 ⇒ 坏参数");
    bad = spec;
    bad.binCount = 1;
    c.Status(XmStats_ChiSquareGof(&bad, &r, &e, &cert), XM_BAD_PARAM, "卡方：binCount < 2 ⇒ 坏参数");
    bad = spec;
    bad.fittedParams = -1;
    c.Status(XmStats_ChiSquareGof(&bad, &r, &e, &cert), XM_BAD_PARAM, "卡方：fittedParams < 0 ⇒ 坏参数");
    bad = spec;
    bad.alpha = 0.0;
    c.Status(XmStats_ChiSquareGof(&bad, &r, &e, &cert), XM_BAD_PARAM, "卡方：alpha = 0 ⇒ 坏参数");
    bad = spec;
    bad.alpha = 1.0;
    c.Status(XmStats_ChiSquareGof(&bad, &r, &e, &cert), XM_BAD_PARAM, "卡方：alpha = 1 ⇒ 坏参数");
    bad = spec;
    bad.alpha = std::nan("");
    c.Status(XmStats_ChiSquareGof(&bad, &r, &e, &cert), XM_BAD_PARAM, "卡方：alpha 为 NaN ⇒ 坏参数");
    bad = spec;
    bad.expected = nullptr;
    c.Status(XmStats_ChiSquareGof(&bad, &r, &e, &cert), XM_BAD_PARAM, "卡方：空 expected ⇒ 坏参数");
    CheckUntouched(c, "卡方：非法入参失败后出参未被写入", r, e);

    /* 期望频数为负 ⇒ 坏参数 */
    const double negExp[4] = {10.0, -1.0, 10.0, 10.0};
    XmStatsChiSquareSpec negSpec = spec;
    negSpec.expected = negExp;
    c.Status(XmStats_ChiSquareGof(&negSpec, &r, &e, &cert), XM_BAD_PARAM, "卡方：期望频数为负 ⇒ 坏参数");

    /* 有效箱数不足 ⇒ 域外 */
    const double tinyExp[4] = {1.0, 1.0, 1.0, 1.0};
    XmStatsChiSquareSpec tinySpec = spec;
    tinySpec.expected = tinyExp;
    c.Status(XmStats_ChiSquareGof(&tinySpec, &r, &e, &cert), XM_DOMAIN, "卡方：有效箱数 < 2 ⇒ 域外");
    CheckUntouched(c, "卡方：域外失败后出参未被写入", r, e);

    /* 自由度不足 ⇒ 域外 */
    const int64_t three[3] = {10, 10, 10};
    const double threeExp[3] = {10.0, 10.0, 10.0};
    XmStatsChiSquareSpec dofSpec = spec;
    dofSpec.binCount = 3;
    dofSpec.observed = three;
    dofSpec.expected = threeExp;
    dofSpec.fittedParams = 5;
    c.Status(XmStats_ChiSquareGof(&dofSpec, &r, &e, &cert), XM_DOMAIN, "卡方：自由度 <= 0 ⇒ 域外");

    /* KS 的负路径 */
    const std::vector<double> v = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0};
    XmStatsKsSpec kspec = {};
    kspec.structSize = static_cast<uint32_t>(sizeof(XmStatsKsSpec));
    kspec.count = 10;
    kspec.values = v.data();
    kspec.refDist = XM_REFDIST_UNIFORM;
    kspec.alpha = 0.05;

    c.Status(XmStats_KsOneSample(nullptr, &r, &e, &cert), XM_BAD_PARAM, "KS：空 spec ⇒ 坏参数");
    c.Status(XmStats_KsOneSample(&kspec, nullptr, &e, &cert), XM_BAD_PARAM, "KS：空 out ⇒ 坏参数");
    c.Status(XmStats_KsOneSample(&kspec, &r, nullptr, &cert), XM_BAD_PARAM, "KS：空 err ⇒ 坏参数");
    c.Status(XmStats_KsOneSample(&kspec, &r, &e, nullptr), XM_BAD_PARAM, "KS：空 cert ⇒ 坏参数");
    CheckUntouched(c, "KS：空指针失败后出参未被写入", r, e);

    XmStatsKsSpec kbad = kspec;
    kbad.structSize = static_cast<uint32_t>(sizeof(XmStatsKsSpec)) + 1U;
    c.Status(XmStats_KsOneSample(&kbad, &r, &e, &cert), XM_BAD_PARAM, "KS：structSize 不匹配 ⇒ 坏参数");
    kbad = kspec;
    kbad.count = 0;
    c.Status(XmStats_KsOneSample(&kbad, &r, &e, &cert), XM_BAD_PARAM, "KS：count = 0 ⇒ 坏参数");
    kbad = kspec;
    kbad.values = nullptr;
    c.Status(XmStats_KsOneSample(&kbad, &r, &e, &cert), XM_BAD_PARAM, "KS：空 values ⇒ 坏参数");
    kbad = kspec;
    kbad.alpha = 1.5;
    c.Status(XmStats_KsOneSample(&kbad, &r, &e, &cert), XM_BAD_PARAM, "KS：alpha 不在 (0,1) ⇒ 坏参数");
    CheckUntouched(c, "KS：非法入参失败后出参未被写入", r, e);

    /* 不受支持的参考分布枚举值（21 篇 §3.2 的 memcpy 构造手法） */
    {
        /* NOTE: 用 memcpy 造一个**枚举子集合之外**的取值 —— 直接写
         * `static_cast<XmStatsRefDist>(3)` 会被 -Wconversion 判红（值超出枚举子
         * 集合），而本用例要测的正是"运行期拿到不支持的参考分布时的行为"。
         *
         * ⚠ 取值为什么是 **3 而不是 99**：`XmStatsRefDist` 没有固定底层类型 ⇒ 按
         * C++17 [dcl.enum]/8，它的**取值域**是能装下 {0,1,2} 的最小位域 ⇒ [0,3]
         * ⇒ **3 是该枚举类型的合法值**（只是不属于枚举子集合）⇒ 读它**不是**未定义
         * 行为（UBSan 的 enum 检查也不会判红）；而 **99 落在取值域之外** ⇒ 按标准
         * 读它是未定义行为 ⇒ 2026-10-23 实测 UBSan 判红
         * （`load of value 99, which is not a valid value for type 'XmStatsRefDist'`）
         * ⇒ 改用 3：既触达库的 default 分支，又不引入未定义行为。 */
        int32_t rawDist = 3;
        XmStatsRefDist badDist = XM_REFDIST_UNIFORM;
        std::memcpy(&badDist, &rawDist, sizeof badDist);
        XmStatsKsSpec kbadDist = kspec;
        kbadDist.refDist = badDist;
        c.Status(XmStats_KsOneSample(&kbadDist, &r, &e, &cert), XM_DOMAIN,
                 "KS：越界的参考分布枚举值 ⇒ 域外（不静默替换成默认分布）");
        CheckUntouched(c, "KS：越界枚举失败后出参未被写入", r, e);
    }

    /* 样本含 NaN / ±Inf */
    const double nanValue = std::nan("");
    const std::vector<double> withNan = {0.1, 0.2, 0.3, 0.4, 0.5, nanValue, 0.7, 0.8, 0.9, 1.0};
    XmStatsKsSpec knan = kspec;
    knan.values = withNan.data();
    c.Status(XmStats_KsOneSample(&knan, &r, &e, &cert), XM_BAD_PARAM, "KS：样本含 NaN ⇒ 坏参数");
    const double infValue = std::numeric_limits<double>::infinity();
    const std::vector<double> withInf = {0.1, 0.2, 0.3, 0.4, 0.5, infValue, 0.7, 0.8, 0.9, 1.0};
    XmStatsKsSpec kinf = kspec;
    kinf.values = withInf.data();
    c.Status(XmStats_KsOneSample(&kinf, &r, &e, &cert), XM_DOMAIN, "KS：样本含 +Inf ⇒ 域外");
    CheckUntouched(c, "KS：异常值失败后出参未被写入", r, e);
}

} /* namespace */

extern "C" int XmTest_StatsStatTest_Run(void)
{
    xmt::Case c;
    RunChiSquarePerfectFit(c);
    RunChiSquareReject(c);
    RunChiSquareDegreesOfFreedom(c);
    RunChiSquareSmallExpectedBins(c);
    RunChiSquareDeterminism(c);
    RunKsStatisticAnalytic(c);
    RunKsRejectShifted(c);
    RunKsSmallSample(c);
    RunKsDeterminism(c);
    RunKsRealNormalSample(c);
    RunNegativePaths(c);
    return c.Report("StatsStatTest");
}
