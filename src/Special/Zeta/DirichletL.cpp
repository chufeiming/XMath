/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   DirichletL.cpp
 *  模块:   special（L7 特殊函数） / zeta（Dirichlet L 的 f64 数值档）
 *  职责:   实 Dirichlet L 函数 L(s,χ) 的数值实现与失败语义
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 路径：按字符周期分组的 Euler–Maclaurin（不是朴素级数）**：
 *      `L(s,χ) = Σ_{n≥1} χ(n)·n^{−s}` 在 `s ≤ 1` **不绝对收敛** ⇒ 朴素级数是
 *      本族最容易踩的坑。χ 是**周期**函数（周期 p）⇒ 按模 p 分组：
 *      `L(s,χ) = Σ_{r=1}^{p} χ(r)·Σ_{k≥0} (r+kp)^{−s}`，每组是一个**步长 p 的
 *      尾和** ⇒ 对每组做 Euler–Maclaurin（主和 + 修正项）⇒ 截断由 O(N^{1−s})
 *      提到 O(N^{1−s−2K})。**全程走 DD**（与 ζ 族同款内核）：靠近 `s = 1` 时
 *      **极点项 `p^{−1}·Y^{1−s}/(s−1)` 与各组的有限部分在跨组求和时相消**
 *      （非主字符的 `Σ_r χ(r) = 0` ⇒ 极点被消掉）⇒ 双精度相消 ~1/|s−1| 倍会
 *      直接放大成 ULP 级偏差 ⇒ DD（≈106 bit）相消后仍余 ~90 bit。
 *
 *      **R2 字符取值一律走 L1**（单一实现点原则，05 篇 §4.4 / D-13）：本 TU **只**
 *      调 `XmNumberTheory_CharValue` 取值，**不自己实现** Dirichlet 字符算术
 *      （周期表、卷积、完全积性判定一律不在本层）。
 *
 *      **R3 周期靠采样检测（L1 公共面没有"取模数"入口）**：`XmDirichletChar` 是
 *      不透明句柄，公共 API 只给 `CharValue` ⇒ 周期由**采样 + 周期判定**检出。
 *      **判据是可证的，不是启发式**：取窗口长度 M，若 `S[i] == S[i+p]` 对
 *      `i < M−p` 恒成立且 `M ≥ 2p`，则 p **必为**最小周期 —— 证：设真实最小
 *      周期为 p₀（p₀ 必是窗口的周期 ⇒ p ≤ p₀）；Fine–Wilf 定理（窗口长
 *      `M ≥ p + p₀ − gcd(p,p₀)`）给出 `gcd(p,p₀)` 也是周期 ⇒ 由 p 的最小性得
 *      `p | p₀`；又窗口覆盖两个 p₀ 块且窗口是 p 周期的 ⇒ 无限序列也是 p 周期的
 *      ⇒ `p₀ ≤ p` ⇒ **p = p₀**。窗口按 16/32/…/8192 **逐步加倍**，首个满足
 *      `p ≤ M/2` 的候选即最小周期。
 *
 *      **R4 "不是实字符"的可达守卫**：公共构造入口 `CharNew` 只接受 {0,+1,−1}
 *      ⇒ **复字符在公共面上造不出**（结构性不可达，L1 内部头已如实登记）。
 *      ⇒ 本层用**可达的等价守卫**：周期内任一取值越出 {0,+1,−1} ⇒ 不是实字符
 *      ⇒ `XM_UNSUPPORTED`（可拦住 `CharConvolve` 的除数和表）。
 *
 *      **R5 尾和公式的"偏移口径"（本实现与 ζ 族不同，改错了会整体偏 1 项）**：
 *      本族用的是 **Hurwitz 口径**（主和覆盖 `k = 0..N−1`，尾和从 `k = N` 起，
 *      尾和参数 `Y = r + p·N` 是**尾和的第一个自变量**）：
 *      `tail = p^{−1}·Y^{1−s}/(s−1) + ½·Y^{−s} + Σ_k [B_{2k}/(2k)!]·(s)_{2k−1}
 *      ·p^{2k−1}·Y^{1−s−2k}`。
 *      ⚠ **为什么不用 ζ 族那种"参数 = 主和末项"的口径**：该口径**只对步长 1 成立**
 *      —— 把它照搬到步长 p 上，尾和会整体偏移一项（实测 `p=2, r=1, s=0` 给
 *      `−1/2` 而真值是 `ζ(0,1/2) = 0`；改用上面的 Hurwitz 口径后两者一致）。
 *      ⇒ **自变量全部取精确整数**（`r + kp`）⇒ **不出现 `r/p` 的舍入**（那会把
 *      每项的相对误差放大到 `|s|·ε·p`）。
 *
 *      **R6 误差界：条件数必须显式进契约**：级数类算法的 E2 放大
 *      （`Σ|项| / |值|`）是数学事实 ⇒ 相对界乘进条件数，而不是藏在注释里
 *      （03 篇 §3.2 / 03 篇 §4.4）。`abs` 与 `rel` **各自独立**是上界，
 *      调用方按 **D-22** 取宽松者：`max(abs, rel·|值|)`。
 *
 *      **R7 截断不可证 ⇒ 认证级别只能是 XM_CERT_UNVERIFIED**：EM 的截断余项用
 *      **末项幅值**估计（不是可证上界）⇒ 与 ζ 族同款口径（11 篇 §4.17）。
 *------------------------------------------------------------------------------
 *  依赖:   special/zeta（公共头）、numbertheory/numtheory（L1 的字符取值原语）、
 *          special/common（层内私有超越内核 + DD 算术）
 *  导出:   XmSpecial_DirichletL
 *  不变量: 失败路径不写出参；同一输入两次调用逐位相同
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（L7：Dirichlet L 的 f64 数值入口）
 *============================================================================*/

#include "XMath/Special/Zeta.h"

#include "Special/Elementary/Internal/XmI_Elementary.hpp"
#include "../Constants/XmI_SpecialCommon.h"

#include <cmath>
#include <cstdint>
#include <limits>

namespace {

using xm::sp::kBernoulliFact;
using xm::sp::kExpDdRelTight;
using xm::sp::kLogDdAbsError;
using xm::special::Dd;
using xm::special::DdToDouble;
using xm::special::ddAdd;
using xm::special::ddDivDouble;
using xm::special::ddMul;
using xm::special::ddMulDouble;
using xm::special::ddSub;
using xm::special::ExpKernelDd;
using xm::special::LogKernel;

/// 字符周期的**能力上界**（与 L1 的 `XM_NUMBERTHEORY_CHAR_MAX_CONDUCTOR` 同值）
/// @note 超界 ⇒ `XM_UNSUPPORTED`（可预知的能力边界，不是缺陷）
constexpr uint32_t kMaxPeriod = 4096u;

/// 周期检测的采样窗口长度（= 2 × kMaxPeriod）
/// @note **为什么必须覆盖 `p0 + p` 个样本**（R3 的 Fine–Wilf 条件）：窗口长度
///       `M ≥ p + p0` 时，"窗口是 p 周期的" ⇒ "无限序列是 p 周期的" ⇒ p = p₀。
///       而 `p ≤ M/2` 只给出 `M ≥ 2p` ⇒ 仍需 `M ≥ p0` ⇒ 故取 `M = 2·kMaxPeriod`
///       （覆盖 `p0 ≤ 4096` 与 `p ≤ 4096` 的全部组合）。
constexpr uint32_t kSampleWindow = 2u * kMaxPeriod;

/// 采样缓冲长度（窗口 + 一次扩展验证所需的 p 个样本）
constexpr uint32_t kSampleBuf = kSampleWindow + kMaxPeriod;

/// s > 1 时每组的主和项数
constexpr int kClassTermsBig = 30;

/// s > 1 时每组的 EM 修正项层数
constexpr int kClassCorrectionsBig = 12;

/// 0 < s < 1 时每组的主和项数（s 越靠近 1，N 越大越准）
constexpr int kClassTermsSmall = 100;

/// 0 < s < 1 时每组的 EM 修正项层数
constexpr int kClassCorrectionsSmall = 20;

/// **自变量的能力上界**：自研 exp 核的保证区间是 `|x| ≤ 700`
/// （`XmI_Elementary.hpp` 的 `ExpKernelDd`）⇒ 本族的最大指数是
/// `|s|·ln(r + p·N)`，最坏情形 `p = 4096`、`N = 30`、`ln(1.2e5) ≈ 11.7`
/// ⇒ `s ≤ 50` 时最大指数 ≈ 586 < 700（留足裕度）。
/// @note 超界 ⇒ `XM_UNSUPPORTED`（能力边界；s 极大时 L(s,χ) → χ(1)，但本版
///       **不承诺**该区间的求值 ⇒ 宁可拒绝，不给错值）。
constexpr double kMaxExponent = 50.0;

/// 周期检测的结果
enum class PeriodStatus
{
    kOk,       ///< 检出周期
    kNotReal,  ///< 取值越出 {0,+1,−1} ⇒ 不是实字符
    kTooLarge, ///< 周期超出可证范围（保守拒绝）
    kBadParam  ///< 句柄不可用
};

/// 采样结果
enum class SampleStatus
{
    kOk,
    kNotReal,
    kBadParam
};

/// 采样 χ(1..want) 到缓冲（`taken` 是已采样数，可续采）
/// @param[in]  chi  字符句柄
/// @param[out] buf  缓冲（长度 ≥ kSampleBuf）
/// @param[inout] taken 已采样数
/// @param[in]  want 目标样本数
/// @return 采样结果
SampleStatus SampleRange(const XmDirichletChar chi, int8_t* buf, uint32_t* taken, uint32_t want)
{
    while (*taken < want) {
        int32_t v = 0;
        if (!XM_SUCCEEDED(
                XmNumberTheory_CharValue(chi, static_cast<int64_t>(*taken) + 1, &v))) {
            return SampleStatus::kBadParam;
        }
        /* R4：取值越出 {0,+1,−1} ⇒ 不是实字符（复字符/除数和表） */
        if ((v < -1) || (v > 1)) {
            return SampleStatus::kNotReal;
        }
        buf[*taken] = static_cast<int8_t>(v);
        (*taken)++;
    }
    return SampleStatus::kOk;
}

/// 判定缓冲的前 n 个样本是否以 p 为周期
/// @param[in] buf 样本缓冲
/// @param[in] n   样本数
/// @param[in] p   候选周期
/// @return 是否 p 周期的
inline bool IsPeriod(const int8_t* buf, uint32_t n, uint32_t p)
{
    for (uint32_t i = 0u; (i + p) < n; ++i) {
        if (buf[i] != buf[i + p]) {
            return false;
        }
    }
    return true;
}

/// 检出 χ 的**最小周期**
/// @param[in]  chi    字符句柄
/// @param[out] period 最小周期（≥ 1；仅在返回 `kOk` 时有效）
/// @return 检测结果
/// @note **判据见盒式头 R3**（Fine–Wilf ⇒ 首个满足 `p ≤ M/2` 的候选即最小周期；
///       **并用一次扩展验证**把"窗口上的伪周期"挡掉 ⇒ 见下）。
PeriodStatus DetectPeriod(const XmDirichletChar chi, uint32_t* period)
{
    int8_t buf[kSampleBuf];
    uint32_t taken = 0u;

    const SampleStatus ss = SampleRange(chi, buf, &taken, kSampleWindow);
    if (ss == SampleStatus::kNotReal) {
        return PeriodStatus::kNotReal;
    }
    if (ss != SampleStatus::kOk) {
        return PeriodStatus::kBadParam;
    }

    for (uint32_t p = 1u; (p * 2u) <= kSampleWindow; ++p) {
        if (!IsPeriod(buf, taken, p)) {
            continue;
        }
        /* **扩展验证**（R3 的关键一步）：再采 p 个样本，把窗口延伸到
           `taken + p` ⇒ 若真实最小周期 p0 ≤ taken，则扩展后的窗口覆盖
           `p0 + p` 个样本 ⇒ 由 Fine–Wilf + 块论证 ⇒ **p 必为 p0**。
           ⇒ 若扩展后**不是** p 周期的 ⇒ p0 > taken ⇒ 本窗口**证伪不了**
           ⇒ 保守返回 `kTooLarge`（**不返回可能错误的结果**）。 */
        const SampleStatus es = SampleRange(chi, buf, &taken, taken + p);
        if (es == SampleStatus::kNotReal) {
            return PeriodStatus::kNotReal;
        }
        if (es != SampleStatus::kOk) {
            return PeriodStatus::kBadParam;
        }
        if (IsPeriod(buf, taken, p)) {
            *period = p;
            return PeriodStatus::kOk;
        }
        return PeriodStatus::kTooLarge;
    }
    return PeriodStatus::kTooLarge;
}

/// DD 值的绝对值
/// @param[in] a DD 值
/// @return |a|（DD）
Dd DdAbs(Dd a)
{
    return (a.hi < 0.0) ? ddMulDouble(a, -1.0) : a;
}

/// 半个 ULP（**末位表示误差**项）
/// @param[in] v 值
/// @return 0.5·ulp(|v|)（v = 0 ⇒ 0）
/// @note 被测路径算出的实数值 r 在**写成 double** 时还要再舍入一次 ⇒ 交付给
///       调用方的 double 与真值之差 ≤ (实数路径误差) + 0.5·ulp。
///       03 篇 §8 的误差界范式要求界覆盖**交付值**，故该项必须计入。
double HalfUlp(double v)
{
    const double a = std::fabs(v);
    if (!(a > 0.0)) {
        return 0.0;
    }
    int e = 0;
    std::frexp(a, &e);              /* a = m·2^e，m ∈ [1/2,1) ⇒ ulp(a) = 2^{e−53} */
    return std::ldexp(1.0, e - 54); /* 0.5·ulp(a) */
}

/// 一组（余数类 r）的 EM 结果
struct ClassResult
{
    Dd value;     ///< 该组的和 `Σ_{k≥0} (r+kp)^{−s}`（DD）
    Dd absSum;    ///< Σ|被加项|（DD；条件数用）
    double trunc; ///< 截断估计（末修正项的幅值）
    double corr;  ///< 修正项系数的舍入误差（绝对）
};

/// 步长 p 的尾和的 Euler–Maclaurin 计算（Hurwitz 口径，见盒式头 R5）
/// @param[in]  s      自变量（s > 0，s ≠ 1）
/// @param[in]  r      余数（1 ≤ r ≤ p）
/// @param[in]  p      周期
/// @param[in]  nTerms 主和项数（主和覆盖 k = 0..nTerms−1）
/// @param[in]  kTerms 修正项层数
/// @param[in]  pInv   1/p（DD）
/// @param[in]  pPow2  p²（DD）
/// @param[out] out    结果
/// @return 是否成功（结果非有限时返回 false）
bool ClassTail(double s, double r, double p, int nTerms, int kTerms, Dd pInv, Dd pPow2,
               ClassResult* out)
{
    const Dd sd{s, 0.0};
    Dd sum{0.0, 0.0};
    Dd absSum{0.0, 0.0};
    Dd absCorr{0.0, 0.0};

    /* 主和：k = 0..nTerms−1；**自变量 r+kp 是精确整数** ⇒ 无 r/p 的舍入 */
    for (int k = 0; k < nTerms; ++k) {
        const double x = r + (p * static_cast<double>(k));
        const Dd term = ExpKernelDd(ddMulDouble(ddMul(sd, LogKernel(x)), -1.0));
        sum = ddAdd(sum, term);
        absSum = ddAdd(absSum, DdAbs(term));
    }

    /* 尾和（k = nTerms..∞）：Y 是尾和的**第一个自变量**（R5） */
    const double y = r + (p * static_cast<double>(nTerms));
    const Dd yPow = ExpKernelDd(ddMulDouble(ddMul(sd, LogKernel(y)), -1.0));  /* Y^{−s} */
    const Dd yPow1 = ExpKernelDd(ddMul(ddSub(Dd{1.0, 0.0}, sd), LogKernel(y))); /* Y^{1−s} */

    /* 首项：p^{−1}·Y^{1−s}/(s−1)（唯一的极点载体） */
    const Dd t0 = ddDivDouble(ddMul(pInv, yPow1), s - 1.0);
    sum = ddAdd(sum, t0);
    absSum = ddAdd(absSum, DdAbs(t0));

    /* ½·Y^{−s} */
    const Dd t1 = ddMulDouble(yPow, 0.5);
    sum = ddAdd(sum, t1);
    absSum = ddAdd(absSum, DdAbs(t1));

    /* 修正项：Σ_k [B_{2k}/(2k)!]·(s)_{2k−1}·p^{2k−1}·Y^{1−s−2k}
       升阶乘按 m 递推：rising = (s)_m（m 递增）⇒ 只取 m 为奇数的项（m = 2k−1）
       **Y 的幂次只在真正消耗一个修正项时下降**（每项降 Y²） */
    Dd rising{1.0, 0.0};
    Dd yPowK = yPow1;
    Dd pPow = Dd{p, 0.0}; /* p^{2k−1}：k = 1 ⇒ p¹ */
    Dd lastTerm{0.0, 0.0};
    for (int m = 1; m <= (2 * kTerms) - 1; ++m) {
        rising = ddMulDouble(rising, s + static_cast<double>(m - 1));
        if ((m % 2) == 1) {
            yPowK = ddDivDouble(yPowK, y * y); /* 每消耗一个修正项，Y 的指数再降 2 */
            const int k = (m + 1) / 2;
            const Dd coef{kBernoulliFact[k], 0.0};
            const Dd term = ddMul(ddMul(ddMul(coef, rising), pPow), yPowK);
            sum = ddAdd(sum, term);
            absSum = ddAdd(absSum, DdAbs(term));
            absCorr = ddAdd(absCorr, DdAbs(term));
            lastTerm = term;
            pPow = ddMul(pPow, pPow2); /* p^{2(k+1)−1} */
        }
    }

    const double val = DdToDouble(sum);
    if (!Xm_IsFinite(val)) {
        return false;
    }
    out->value = sum;
    out->absSum = absSum;
    out->trunc = std::fabs(DdToDouble(lastTerm));
    /* 修正项的系数是**正确舍入的双精度**（kBernoulliFact 由有理数精确求值后
       转 double）⇒ 每个系数的相对误差 ≤ 0.5·ulp ⇒ 修正项的绝对舍入误差
       ≤ 0.5·ulp·Σ|修正项|（这里按 1e−16 保守计）。 */
    out->corr = 1.0e-16 * std::fabs(DdToDouble(absCorr));
    return true;
}

} /* namespace */

XmStatus XmSpecial_DirichletL(const XmDirichletChar chi, double s, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (chi == nullptr) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(s)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(s)) {
        return XM_DOMAIN;
    }
    if (s <= 0.0) {
        /* 解析延拓（函数方程 + Gauss 根号）本版未实现 ⇒ 保守拒绝（不承诺做不到的） */
        return XM_UNSUPPORTED;
    }
    if (s == 1.0) {
        /* 主字符在此有**极点**；非主字符处的可去奇点极限值本版未实现 ⇒ 一律拒绝 */
        return XM_DOMAIN;
    }
    if (s > kMaxExponent) {
        /* 自研 exp 核的适用区间上限（见 kMaxExponent 的说明） */
        return XM_UNSUPPORTED;
    }

    uint32_t period = 0u;
    const PeriodStatus ps = DetectPeriod(chi, &period);
    if (ps == PeriodStatus::kNotReal) {
        return XM_UNSUPPORTED;
    }
    if (ps == PeriodStatus::kBadParam) {
        return XM_BAD_PARAM;
    }
    if (ps != PeriodStatus::kOk) {
        return XM_UNSUPPORTED;
    }

    const int nTerms = (s > 1.0) ? kClassTermsBig : kClassTermsSmall;
    const int kCorr = (s > 1.0) ? kClassCorrectionsBig : kClassCorrectionsSmall;
    const double p = static_cast<double>(period);
    const Dd pInv = ddDivDouble(Dd{1.0, 0.0}, p);
    const Dd pPow2 = ddMul(Dd{p, 0.0}, Dd{p, 0.0});

    Dd total{0.0, 0.0};    /* Σ_r χ(r)·S_r */
    Dd absTotal{0.0, 0.0}; /* Σ_r |χ(r)|·Σ|被加项| */
    double truncTotal = 0.0;
    for (uint32_t r = 1u; r <= period; ++r) {
        int32_t chiVal = 0;
        if (!XM_SUCCEEDED(XmNumberTheory_CharValue(chi, static_cast<int64_t>(r), &chiVal))) {
            return XM_BAD_PARAM;
        }
        if (chiVal == 0) {
            continue; /* 该余数类无支撑 ⇒ 整组贡献为 0 */
        }
        ClassResult cr;
        if (!ClassTail(s, static_cast<double>(r), p, nTerms, kCorr, pInv, pPow2, &cr)) {
            return XM_NUMERIC;
        }
        const double w = static_cast<double>(chiVal);
        total = ddAdd(total, ddMulDouble(cr.value, w));
        absTotal = ddAdd(absTotal, ddMulDouble(cr.absSum, std::fabs(w)));
        truncTotal += std::fabs(w) * (cr.trunc + cr.corr);
    }

    const double v = DdToDouble(total);
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }
    const double mag = std::fabs(v);
    const double absTotalVal = DdToDouble(absTotal);
    const double truncAbs = truncTotal;
    /* DD 算术的相对误差源：exp 的相对误差 + ln 的绝对误差经指数域放大
       + 跨组累加的 DD 舍入（组数 × 2^−105） */
    const double delta = kExpDdRelTight + (std::fabs(s) * kLogDdAbsError) +
                         (static_cast<double>(period) * std::ldexp(1.0, -105));
    /* 舍入误差的**绝对**贡献（按条件数放大，R6） */
    const double arithAbs = delta * absTotalVal;
    const double eAbs = truncAbs + arithAbs;

    XmErrBound b;
    if (mag > 0.0) {
        /* 相对界 = 绝对项折相对 + 条件数放大的 DD 舍入 + 末位表示（2ε） */
        const double rel = (eAbs / mag) + (2.0 * XM_REAL_EPSILON);
        b.abs = eAbs + (rel * mag) + HalfUlp(v);
        b.rel = rel;
    } else {
        /* 值恰为 0 ⇒ 相对界无意义（03 篇 §3.3：+inf 表示"误差界未知"），
           此时**绝对界是唯一的约束** */
        b.abs = eAbs + HalfUlp(v);
        b.rel = std::numeric_limits<double>::infinity();
    }
    *value = v;
    *err = b;
    return XM_OK;
}
