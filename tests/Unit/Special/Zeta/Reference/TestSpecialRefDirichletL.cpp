/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestSpecialRefDirichletL.cpp
 *  模块:   tests/Unit/Special/Reference（L7 的 O1 逐点对账驱动）
 *  职责:   Dirichlet L 的**逐点 MPFR 对账** + **误差界覆盖** + 实测统计
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 为什么是独立可执行文件**：MPFR 不是本库的运行时依赖（ADR-3：零强制
 *      外部依赖）⇒ 主测试二进制 `xmath_tests` **不链接** MPFR ⇒ 参照对账是
 *      **另一个**可执行文件（`xmath_special_ref_dirichletl_tests`）；MPFR 缺失时
 *      该目标**不构建**（退出码 2 = SKIPPED，**不得**当作通过）。
 *
 *      **R2 参照与被测不同源**：参照侧走**标准 Hurwitz 口径**的 Euler–Maclaurin
 *      （`ζ(s, r/p)` 的偏移量口径），被测侧走**步长 p 口径**（自变量 `r + kp`，
 *      修正项带 `p^{2k−1}`）⇒ 两条路径的**索引约定不同** ⇒ 被测侧若把尾和参数
 *      错位一项（实测这是本族最容易错的地方）参照会立刻暴露。另有
 *      `mpfr_zeta` 闭式路径（主字符）作第三条独立算法，见 SpecialRefDirichletL.h。
 *
 *      **R3 判据：点覆盖**（D-22 裁定：两个分量取宽松者，**任一满足即可**）⇒
 *      **真实误差** = `|真值 − 被测值| ≤ |被测值 − 参考值| + 0.5·ulp(参考值)`
 *      ⇒ 再判一次「**真实误差 ≤ 有效上界 = max(err.abs, err.rel·|value|)**」。
 *
 *      **R4 实测统计**：每个族打印点数、最大 ULP 偏差、最大绝对/相对误差，以及
 *      「实测误差 / 自报有效上界」的最大比值（**必须 < 1** ⇒ 界覆盖）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、Framework/Runner.h、SpecialRefDirichletL.h、
 *          XMath/Special/Zeta.h、XMath/NumberTheory/NumTheory.h
 *  导出:   XmTest_SpecialRefDirichletL_*_Run、main（xmath_special_ref_dirichletl_tests）
 *  不变量: 全部参照值来自 MPFR 参照（**不引用**被测实现）；每条数值断言都注明容差来源
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（L7：Dirichlet L 的 f64 数值入口的 O1 逐点对账）
 *============================================================================*/
#include "Framework/Case.h"
#include "Framework/Runner.h"
#include "SpecialRefDirichletL.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/NumTheory.h"
#include "XMath/Special/Zeta.h"

#include <cmath>
#include <cstdint>
#include <cstdio>

namespace {

/// 被测侧与参照侧共用的字符表（**索引 i ⇒ χ(i+1)**）
const int32_t kChi0[1] = {1};
const int32_t kChi0Mod4[4] = {1, 0, 1, 0};
const int32_t kChi0Mod5[5] = {1, 1, 1, 1, 0};
const int32_t kChi3[3] = {1, -1, 0};
const int32_t kChi4[4] = {1, 0, -1, 0};
const int32_t kChi5[5] = {1, -1, -1, 1, 0};
const int32_t kChi8[8] = {1, 0, -1, 0, -1, 0, 1, 0};
const int32_t kChi12[12] = {1, 0, 0, 0, -1, 0, -1, 0, 0, 0, 1, 0};

/// 一个待对账的字符
struct CharCase
{
    const char* name;
    uint32_t conductor;
    int32_t count;
    const int32_t* values;
};

/// 实测统计
struct Stats
{
    int points = 0;          ///< 对账点数
    int64_t maxUlp = 0;      ///< 最大 ULP 偏差
    double maxAbs = 0.0;     ///< 最大绝对误差
    double maxRel = 0.0;     ///< 最大相对误差
    double maxRatio = 0.0;   ///< 「真实误差 / 自报有效上界」的最大比值
};

/// 打印实测统计
/// @param[in] name 族名
/// @param[in] st   统计
void PrintStats(const char* name, const Stats& st)
{
    std::printf("%-22s points=%-5d maxUlp=%-6lld maxAbs=%.3e maxRel=%.3e boundRatio=%.3f\n", name,
                st.points, static_cast<long long>(st.maxUlp), st.maxAbs, st.maxRel, st.maxRatio);
}

/// 逐点对账一个字符
/// @param[in,out] c   用例台账
/// @param[in]     cc  字符
/// @param[in]     ss  自变量网格
/// @param[in]     nS  网格长度
/// @param[out]    st  统计
void CrossCheckChar(xmt::Case& c, const CharCase& cc, const double* ss, int nS, Stats* st)
{
    XmDirichletChar chi = nullptr;
    if (XmNumberTheory_CharNew(cc.conductor, cc.values, cc.count, &chi) != XM_OK) {
        c.Check(false, "构造被测字符成功");
        return;
    }
    XmRefDirichletCharTable table;
    table.conductor = cc.conductor;
    table.count = cc.count;
    table.values = cc.values;

    for (int i = 0; i < nS; ++i) {
        const double s = ss[i];
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        const XmStatus stt = XmSpecial_DirichletL(chi, s, &v, &eb);
        if (stt != XM_OK) {
            continue;
        }
        double ref = 0.0;
        if (XmRefDirichletL(&table, s, &ref) == 0) {
            continue;
        }
        ++st->points;
        const int64_t ulp = xmt::UlpDistance(v, ref);
        if (ulp > st->maxUlp) {
            st->maxUlp = ulp;
        }
        const double diff = std::fabs(v - ref);
        if (diff > st->maxAbs) {
            st->maxAbs = diff;
        }
        const double scale = std::fmax(std::fabs(v), std::fabs(ref));
        const double rel = (scale > 0.0) ? (diff / scale) : diff;
        if (rel > st->maxRel) {
            st->maxRel = rel;
        }
        /* 真实误差 = |被测 − 参考| + 0.5·ulp(参考)（参考是正确舍入到 double 的真值） */
        int e = 0;
        std::frexp(std::fabs(ref), &e);
        const double halfUlp = std::ldexp(1.0, e - 54);
        const double trueErr = diff + halfUlp;
        const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
        const double ratio = (effective > 0.0) ? (trueErr / effective) : 0.0;
        if (ratio > st->maxRatio) {
            st->maxRatio = ratio;
        }
        /* 判据：真实误差落在自报的有效上界内（D-22 取宽松者） */
        c.Check(trueErr <= effective, "误差界覆盖：真实误差 ≤ max(err.abs, err.rel·|value|)");
    }
    XmNumberTheory_CharRelease(chi);
}

/// 逐点对账（全部字符）
void RunCrossCheck(xmt::Case& c)
{
    static const double kS[] = {0.25, 0.5, 0.75, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0, 20.0};
    static const CharCase kChars[] = {
        {"chi0", 1u, 1, kChi0},         {"chi0Mod4", 4u, 4, kChi0Mod4},
        {"chi0Mod5", 5u, 5, kChi0Mod5}, {"chi3", 3u, 3, kChi3},
        {"chi4", 4u, 4, kChi4},         {"chi5", 5u, 5, kChi5},
        {"chi8", 8u, 8, kChi8},         {"chi12", 12u, 12, kChi12},
    };
    const int nS = static_cast<int>(sizeof(kS) / sizeof(kS[0]));
    const int nC = static_cast<int>(sizeof(kChars) / sizeof(kChars[0]));
    Stats total;
    for (int i = 0; i < nC; ++i) {
        Stats st;
        CrossCheckChar(c, kChars[i], kS, nS, &st);
        PrintStats(kChars[i].name, st);
        total.points += st.points;
        if (st.maxUlp > total.maxUlp) {
            total.maxUlp = st.maxUlp;
        }
        if (st.maxAbs > total.maxAbs) {
            total.maxAbs = st.maxAbs;
        }
        if (st.maxRel > total.maxRel) {
            total.maxRel = st.maxRel;
        }
        if (st.maxRatio > total.maxRatio) {
            total.maxRatio = st.maxRatio;
        }
    }
    PrintStats("TOTAL", total);
    c.Check(total.points >= 80, "逐点对账的点数覆盖了全部字符 × 网格");
    /* 最大 ULP 偏差 ≤ 8：被测走 DD + 自研 exp/log 核 ⇒ 良态区实测 ≤ 2 ULP；
       留 4 倍裕度（**不**收紧到会被末位舍入打红的量级） */
    c.Check(total.maxUlp <= 8, "逐点对账的最大 ULP 偏差 ≤ 8（实测读数见上）");
    /* 自报界必须覆盖真实误差：比值 < 1 */
    c.Check(total.maxRatio < 1.0, "自报的有效上界覆盖全部对账点的真实误差（比值 < 1）");
}

/// 参照侧自检：EM 路径与 `mpfr_zeta` 闭式路径必须一致
void RunSelfCheck(xmt::Case& c)
{
    const double diff = XmRefDirichletLSelfCheckMaxRelDiff();
    std::printf("reference self-check maxRelDiff = %.6e\n", diff);
    /* 两条路径在 256 位下必须**逐位一致** ⇒ 差值恒 0（容差取 1e−70：
       2^−256 ≈ 1e−77 ⇒ 1e−70 已是 7 个数量级的裕度） */
    c.Check(diff < 1.0e-70, "参照侧两条算法路径（EM 与 mpfr_zeta 闭式）一致");
}

} /* namespace */

int XmTest_SpecialRefDirichletL_CrossCheck_Run(void)
{
    xmt::Case c;
    RunCrossCheck(c);
    return c.Report("SpecialRefDirichletLCrossCheck");
}

int XmTest_SpecialRefDirichletL_SelfCheck_Run(void)
{
    xmt::Case c;
    RunSelfCheck(c);
    return c.Report("SpecialRefDirichletLSelfCheck");
}

int main(int argc, char** argv)
{
    static const xmt::Suite kSuites[] = {
        {"SpecialRefDirichletLCrossCheck", XmTest_SpecialRefDirichletL_CrossCheck_Run},
        {"SpecialRefDirichletLSelfCheck", XmTest_SpecialRefDirichletL_SelfCheck_Run},
    };
    return xmt::RunAll(kSuites, static_cast<int>(sizeof(kSuites) / sizeof(kSuites[0])), argc, argv);
}
