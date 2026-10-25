/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ExponentialIntegral.cpp
 *  模块:   special（L7 特殊函数） / expint（指数积分与三角积分族）
 *  职责:   Ei / E1 / Si / Ci / Fresnel S / Fresnel C 的路径选择与失败语义
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 Ei 与 E1 的依赖方向是单向的**：E1 **不**由 −Ei(−x) 构造（11 篇 §4.9）
 *      ——Ei 的幂级数在大 |x| 时项的峰值指数增长（峰值 ~e^x/x），互调会把相消带
 *      进 E1 的尾部。反向（Ei 的负半轴借用 E1 的**连分数**内核）是有意的：Ei 的
 *      级数在负半轴是**交错**的（Σ(−x)^k/(k·k!)），x = −50 时 |级数| ≈ 4.5 而
 *      |Ei(−50)| ≈ 4e−24 ⇒ 相消 24 位 ⇒ 负半轴必须走无相消的连分数路径。
 *
 *      **R2 三角积分走"分段 Gauss–Legendre 求积"**：Si / Ci 的幂级数在 |x| > 4
 *      后项的峰值指数增长（峰值 ~e^{x²/2}/x²，x = 6 时已比结果大 6 个数量级）
 *      ⇒ 级数在中量级不可用；而渐近展开要到 x ≳ 40 才达到 double 精度 ⇒ 中量级
 *      只能靠**求积**。求积把被积函数按振荡周期分段（每段 ≤ π/2 ⇒ 每段相位不
 *      超过四分之一周期），段内用 Gauss–Legendre ⇒ 被积函数在段内解析 ⇒ 谱收敛
 *      ⇒ **全量程无相消**（这是与"级数 + 渐近"路线最本质的差别）。
 *
 *      **R3 Fresnel 走"求积 + 渐近"**：|x| ≤ 6 走分段求积（分段边界取 t_k = √k，
 *      使相位 πt²/2 每段恰好前进 π/2）；|x| > 6 走渐近展开（其最优截断误差在
 *      x = 6 时约 1e−23、x = 8 时约 1e−51 ⇒ 大于 6 已进入 double 精度）。
 *
 *      **R4 渐近路径的截断不可证 ⇒ 给估计值**：末项幅值作为截断估计写入
 *      `err.abs`（11 篇 §4.17），不冒充可证上界。
 *
 *      **R5 三角归约有效域的守卫（W-N7c-fix，2026-10-25）**：本 TU 有**五处**
 *      直接调 `SinCosKernel`（`FresnelPanelDd` / `FresnelPhaseDd` ×2 /
 *      `CiPanelDd` ×2 / `CiAsymptoticDd`），而 `XmI_Elementary.hpp` 的前置
 *      条件写的是「**|x| <= 2^53**，调用方**必须**先判」⇒ ⇒ **本 TU 此前违反
 *      了同层私有头的前置条件**（无任何守卫）⇒ 实测 `Ci(1e18)` 返回 `XM_OK`
 *      且值 0.7756（真值 −9.93e−19，自报界 3.44e−16 ⇒ 绝对误差 0.776）、
 *      `FresnelS(1e9)` 得 0.46045（真值 0.5）、`FresnelS(1e10)` 得 **−7.21e72**、
 *      `Si(1e15)` 得 **0.0** 且自报界 **abs = 0**（谎称精确）⇒ ⇒ **静默错值**。
 *      ⇒ 现在每个入口都在**喂给三角核的那个自变量**上判域：
 *      `Ci` 判 **x**（|x| > 2^53）、`Si` 判 **|x|**（被积函数 sin(t)/t 的最大
 *      自变量，|x| > 2^53）、`Fresnel` 判**相位** p = (π/2)·x²（|p| > 2^53
 *      ⇔ |x| > sqrt(2^54/π) ≈ 7.5726e7）⇒ 复用仓内已有的**位级**判据
 *      `TrigArgOutOfDomain`（**零新增状态码**）⇒ 越界返回 `XM_UNSUPPORTED`
 *      （**能力边界**，不是数值失效）⇒ **失败路径不写** value 与 err
 *      （22 篇 §3.1）。
 *      ★ **判据施加在"真正喂给三角核的值"上**是关键：`Fresnel` 的自变量是
 *      **相位**而非 x ⇒ 若照抄 sin/cos 的 |x| > 2^53 门限，`FresnelS(1e9)` 与
 *      `FresnelS(1e10)`（两个都在 2^53 以内）**仍会吐错值** ⇒ 该门限是
 *      **按各入口的实际机制分别导出**的，不是照抄。
 *------------------------------------------------------------------------------
 *  依赖:   special/expint（公共头）、special/common（层内私有超越内核）、
 *          special/elementary/internal（DD 内核 + 位级判据）
 *  导出:   XmSpecial_Ei、XmSpecial_E1、XmSpecial_Si、XmSpecial_Ci、
 *          XmSpecial_FresnelS、XmSpecial_FresnelC
 *  不变量: 失败路径不写出参；渐近路径的截断估计 = 末项幅值；同一输入两次调用逐位相同；
 *          三角归约有效域外的 Si / Ci / FresnelS / FresnelC ⇒ XM_UNSUPPORTED
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：指数/三角积分族）
 *      2026-10-21  rev2  修正级数递推下标/比值；E1 改用 Laplace 连分数；
 *                     Si/Ci 改走分段求积；Fresnel C 首项修正为 x
 *      2026-10-21  rev3  **三处被测侧缺陷**（负责人 A-043 归因后动手）：
 *                     ① **FresnelQuad 的段右界从不截到 x**（段数取 (int)(x²)+1、
 *                     右界恒取 √(i+1)）⇒ x = 0.1 实际积 [0,1]（实测 0.438259 =
 *                     S(1) 的真值），x = 10 越界 ⇒ 现取 ceil(x²) 且**末段截到 x**；
 *                     ② **Ci 的 1/t 奇点被抓不住**（0 < x ≤ 1 走 ∫_x^1 cos t/t）
 *                     ⇒ 与 MPFR 参照差 1.13e7 ULP（x = 0.1）⇒ 改走
 *                     `Ci(x) = γ + ln x + ∫_0^x (cos t−1)/t dt`（被积函数可去奇点）；
 *                     ③ **Ei/E1 的条件数漏统计 γ 与 ln|x|** ⇒ 自报界比实测误差
 *                     小约 1.25 倍（Ei(−1) 实测 2.22e−16 vs 界 1.78e−16 ⇒ 违界）
 *                     ⇒ 条件数改为 (|γ| + |ln x| + Σ|项|)/|v|。
 *      2026-10-25  rev6  **三角归约有效域的守卫 + 一处 UB 消除**（W-N7c-fix）：
 *                     ① **域守卫**：Si / Ci / FresnelS / FresnelC 在**喂给三角核的
 *                        自变量**上判域（Ci 判 x、Si 判 |x|、Fresnel 判相位
 *                        (π/2)x²）⇒ 越界返回 `XM_UNSUPPORTED`（**零新增状态码**，
 *                        复用仓内已有的 `TrigArgOutOfDomain`）⇒ **失败路径不写**
 *                        value 与 err（22 篇 §3.1）⇒ 关闭「返回 `XM_OK` 但值彻底
 *                        错」的敞口（实测 `Ci(1e18)` = 0.7756 / `FresnelS(1e9)`
 *                        = 0.46045 / `FresnelS(1e10)` = −7.21e72 / `Si(1e15)`
 *                        = 0.0 且自报界 abs = 0）。
 *                     ② **`SegmentedQuad` 的越界窄化**：`static_cast<int>(span/segMax)`
 *                        在段数超出 int32 范围时是 **UB** ⇒ 旧实现里 Si 的段数是
 *                        未定义值 ⇒ 段循环可能一次都不执行 ⇒ 静默返回 0.0 ⇒
 *                        改为**先判后转**：段数超出 int32 范围 ⇒ `XM_UNSUPPORTED`。
 *                     ★ **公共 API 签名与 ABI 零漂移**（只复用已有状态码；公共头
 *                        只补 `@retval` 注释）。
 *============================================================================*/

#include "XMath/Special/ExponentialIntegral.h"

#include "Special/Elementary/Internal/XmI_Elementary.hpp"
#include "../Constants/XmI_SpecialCommon.h"

#include <cmath>

namespace {

using xm::sp::Cos;
using xm::sp::Exp;
using xm::sp::kEulerGamma;
using xm::sp::kPi;
using xm::sp::Log;
using xm::sp::QuadGaussLegendre;
using xm::sp::Sin;
using xm::special::Dd;
using xm::special::DdToDouble;
using xm::special::ddAdd;
using xm::special::ddDiv;
using xm::special::ddDivDouble;
using xm::special::ddMul;
using xm::special::ddMulDouble;
using xm::special::ddSub;
using xm::special::LogKernel;
using xm::special::SinCosKernel;
using xm::special::TrigArgOutOfDomain;

/// 级数项数上限
constexpr int kMaxTerms = 400;

/// 级数收敛判据（相对当前部分和）
constexpr double kSeriesEps = 1.0e-18;

/// Ei / E1 的"级数 → 连分数"切换点
constexpr double kSeriesSwitch = 1.0;

/// Ei / E1 的"连分数 → 渐近"切换点
constexpr double kAsymSwitch = 40.0;

/// Laplace 连分数的深度（浅层用于估计收敛，深层用于取值）
constexpr int kCfDepth = 220;
constexpr int kCfDepthFine = 320;

/// 求积分段的最大长度（π/2 ⇒ 每段相位不超过四分之一周期）
constexpr double kSegLength = 1.57079632679489661923;

/// 求积每段的 Gauss–Legendre 节点数（粗档；细档用 2 倍）
constexpr int kQuadNodes = 8;

/// Fresnel 的"求积 → 渐近"切换点
constexpr double kFresnelSwitch = 6.0;

/* ── Fresnel 的新路径参数（rev5）：Taylor 面板法 ───────────────────────────
 * **为什么换路径（rev5 的根因）**：旧的"分段 Gauss–Legendre 求积"有**两个
 * 同量级的双精度舍入源**，实测在 3.7 ≤ |x| ≤ 5.73 的求积区给出 10–25 ULP
 * 的偏差（判据档是 8 ULP）：
 *   ① **相位舍入**：被积函数 `sin(0.5·π·t²)` 的相位在 double 里只有 1 ulp
 *      ⇒ x = 5 处相位的绝对误差 ~2ε·(πx²/2) ≈ 1.7e−14 rad ⇒ 被积值误差同量级；
 *   ② **求积节点舍入**：GL 节点 `lo + h·ξ_i` 舍入到 double（误差 ~ε·|t|）
 *      ⇒ 被积函数的导数 ~πt ⇒ 被积值误差 ~|f'|·ε·t ≈ 1.5e−14。
 * 两者各贡献 ~2.4e−15 的**绝对**积分误差（合计 ~3.3e−15 ≈ 30 ULP）。
 * ⇒ **只修其中一个无效**（实测：相位改 DD 后仍 ~2.4e−15）。
 *
 * **新路径：Taylor 面板法**（与 Ci 的面板法同构）：把 [0, x] 切成若干
 * **中心 c、半宽 h 的面板**，在面板内把 `cos(π(c+s)²/2)` / `sin(π(c+s)²/2)`
 * 对 s 做 Taylor 展开，积分用**解析矩** `∫_{−h}^h s^n ds`（n 偶 = 2h^{n+1}/(n+1)，
 * n 奇 = 0）⇒ **没有求积节点、没有节点舍入**；相位与系数全在 DD 里 ⇒ 误差
 * 只剩"截断"与"DD 舍入"两项。
 *
 * **实测（探针 build/wave/w2probe7.cpp，对照 MPFR 2048 位级数）**：x = 0.1 / 1 /
 * 3.7 / 4.07 / 5 / 5.73 / 6 上 C 与 S **全部逐位命中**（误差 0.000e+00）。
 */

/** Fresnel 面板法的"相位变化尺度" ρ = 2c·h
 *  @note 面板内 Taylor 展开的项比 = 2c·h（系数 ~ (2c)^n、项 ~ (2c·h)^n）；
 *        收敛条件 h < 1/(2c) ⇔ ρ < 1 ⇒ 取 0.5（留一倍余量）。
 *  @note ρ 越大 ⇒ 面板越少、每面板项数越多；ρ = 0.5 时总步数最少
 *        （面板数 ∝ x²/ρ、项数 ∝ 1/log(1/ρ²)）。
 */
constexpr double kFresnelPanelRho = 0.5;

/// Fresnel 面板法的偶数项个数（系数保留到 c_{2n}）
/// @note 实测（探针）：nEven = 8 时误差 1.1e−16（1 ULP）、nEven ≥ 10 时
///       **逐位命中** MPFR 参照 ⇒ 取 12 留余量。
constexpr int kFresnelPanelEven = 12;

/// Fresnel 面板法的 DD 舍入相对误差上界
/// @note 面板法的 DD 运算次数 ~ 面板数(≤ 4x²) × 项数(≤ 2·nEven+4) ≈ 3e3 次
///       ⇒ 累加舍入 ~3e3·2^−106 ≈ 4e−29；再加上"系数递推"的放大 ⇒ 取 1e−25
///       覆盖（实测：x = 0.1…6 上与 MPFR 2048 位参照**逐位一致** ⇒ 实际误差
///       低于 double 的 0.5 ulp）。
constexpr double kFresnelDdRel = 1.0e-25;

/* ── Ci 的新路径参数（rev5）────────────────────────────────────────────
 * **为什么换路径**：`Ci(x) = γ + ln x + ∫_0^x (cos t−1)/t dt` 这条式子的**被加项
 * 都是 O(1)**（γ + ln x 与积分本身），而 `Ci(x)` 在大 x 处是 **O(1/x)** ⇒ 两者相消
 * ⇒ **绝对误差恒为 O(ε) 的算法在 x = 30 处就是 ~900 ULP**（实测：x = 28.41 处
 * 883 ULP）。⇒ 大 x 必须走**直接产出 O(1/x) 的路径**：尾部积分
 * `Ci(x) = −∫_x^∞ cos t/t dt`。
 */

//// Ci 的"幂级数 → 尾部积分"切换点（x ≤ 该点走幂级数）
/// @note 幂级数 `Σ (−1)^k x^{2k}/((2k)(2k)!)` 的项峰值 ~ e^{x²/2}，在 DD 里
///       要到 x ≈ 7 才把相消吃干净（x = 7：峰值 ~4.4e10 ⇒ 39 bit 相消 ⇒ DD 尚余
///       67 bit ⇒ 相对误差 ~1e−20）⇒ 切换点取 7。
constexpr double kCiSeriesMax = 7.0;

/// Ci 尾部积分的"渐近切换点" T（x < T 时算到 T 再用渐近接上）
/// @note 渐近的最优截断误差 ~ e^{−T}·√(2πT) ⇒ T = 60 时 ~2.8e−27，
///       远低于 8 ulp 档（8·ε·|Ci| ≥ 1e−18 量级）。
constexpr double kCiTailSplit = 60.0;

/// Ci 尾部积分的面板半宽（面板 [c−h, c+h]）
/// @note 面板内的 `1/(c+s)` 用几何级数展开（收敛比 h/c）；c ≥ kCiSeriesMax ⇒
///       h/c ≤ 0.25/7 = 0.036 ⇒ 24 项的截断 < 1e−54（可忽略）。
constexpr double kCiPanelHalf = 0.25;

/// Ci 面板内 `1/(c+s)` 几何级数的项数
constexpr int kCiPanelTerms = 24;

/// DD 累加的相对误差上界（DD 约 106 bit ⇒ 单次 ~1.2e−32；面板法最多几千次
/// 运算 ⇒ 取 1e−29 覆盖）
constexpr double kDdRelError = 1.0e-29;

/// Ci 幂级数的截断判据（相对当前部分和）
constexpr double kCiSeriesEps = 1.0e-25;

/// Euler–Mascheroni 常数 γ 的**低位段**（DD γ = kEulerGamma + kCiGammaLo）
/// @note **为什么 Ci 的幂级数路径必须用 DD γ（rev5 的第二处精度漏洞）**：
///       `Ci(x) = γ + ln x + Σ (…)` 里 **γ 是一个 O(1) 的加数**，而 `Ci(x)` 在
///       **零点附近**（Ci 的第一个根 ≈ 3.3636、第二个根 ≈ 6.4288）是 O(1e−4) 甚至
///       更小 ⇒ **双精度 γ 的 0.5 ulp（= 5.5e−17）直接成为 Ci 的绝对误差地板**。
/// @note **实测（MPFR 256 位探针，build/wave/w2probe5.cpp）**：`Ci` 的库值与真值之差
///       在 x = 1 / 3.7 / 5 / 6.43 上分别是 +2.15e−17 / +2.58e−18 / +2.65e−18 /
///       +4.94e−18 ⇒ **恒等于 `(double)γ − γ_true = +4.9429151524306451e−18`**
///       ⇒ 根因是 γ 的表示误差，不是级数本身的相消。
/// @note **取值来源**：γ_true = 0.57721566490153286060651209008240243104215933593992359880576723…；
///       hi = `xm::sp::kEulerGamma`（0x1.2788cfc6fb619p-1，MPFR 实测
///       0.577215664901532865549427242513047531247138977050781）；
///       lo = γ_true − hi = −4.94291515243064510020497964111085765119e−18。
///       **重构自检**：(hi + lo) 与 γ_true 之差 = 2.32e−34（MPFR 256 位实测）。
/// @note **为什么只在 Ci 路径用 DD γ**：Ei / E1 的取值在本层承诺的量级上从不贴近 0
///       （|Ei| ≥ 0.1、|E1| ≥ 0.1），且它们自报界的条件数里**已含 |γ| 项**
///       （`absTotal = Σ|项| + |γ| + |ln x|`）⇒ γ 的 4.9e−18 绝对误差**被界覆盖**；
///       只有 Ci 会穿过零点 ⇒ 只有 Ci 需要把 γ 提到 DD。
constexpr double kCiGammaLo = -4.942915152430645100204979641111e-18;

/// 组装"截断 + 舍入"的误差界
/// @param[in] absExtra 绝对误差项（截断余项或求积差）
/// @param[in] rel 相对误差项
/// @param[in] value 求得的值
/// @return 误差界（`abs` 与 `rel` **各自独立**是上界：`abs` 界 `|真值 − 值| ≤ abs`、
///         `rel` 界 `|真值 − 值| ≤ rel·|值|`；调用方判定按 **D-22** **取宽松者**
///         ⇒ **有效上界 = max(abs, rel·|值|)**，03 篇 §3.1）
/// ⚠ 2026-10-24 订正（V-7 复核：原式与 D-22 组合语义冲突）：原写
///   `|真值 − 值| ≤ abs + rel·|值|`（**加法式**）—— 加法式比 D-22 的 max 式**更严**，
///   把它写成"本库承诺的精度"会与 03 篇 §3.1 的组合语义相悖 ⇒ ⇒ **改为 D-22 口径**。
XmErrBound MakeBound(double absExtra, double rel, double value)
{
    XmErrBound b;
    b.abs = absExtra + (rel * std::fabs(value));
    b.rel = rel;
    return b;
}

/// Laplace 连分数：E1(x) = e^{−x}/(x·W)，W = 1 + 1/(x + 1/(1 + 2/(x + 2/(1 + …))))
/// @param[in] x 正实数
/// @param[in] depth 连分数深度（层数）
/// @return W
/// @note 收敛结构 b_k = (k 偶 ? 1 : x)、a_k = (k+1)/2（整除）；层数越多越准，
///       但**收敛速度随 x 变小而变慢** ⇒ 调用方必须保证 x > kSeriesSwitch。
double LaplaceContinuedFraction(double x, int depth)
{
    double tk = ((depth % 2) == 0) ? 1.0 : x; /* T_depth = b_depth */
    for (int k = depth - 1; k >= 0; --k) {
        const double ak1 = static_cast<double>((k + 2) / 2);
        const double bk = ((k % 2) == 0) ? 1.0 : x;
        tk = bk + (ak1 / tk);
    }
    return tk;
}

/// E1(x)（x > 0）的内部实现：级数 / 连分数 / 渐近
/// @param[in] x 正实数
/// @param[out] value E1(x)
/// @param[out] err 误差界
/// @return 是否成功
bool E1Positive(double x, double* value, XmErrBound* err)
{
    if (x <= kSeriesSwitch) {
        /* E1(x) = −γ − ln x − Σ_{k≥1} (−x)^k/(k·k!)
           逐项：t_k = (−x)^k/(k·k!) ⇒ t_{k+1} = t_k·(−x)·k/(k+1)² */
        const double lx = Log(x);
        double term = -x;
        double sum = term;
        double absSum = x;
        bool ok = false;
        double trunc = 0.0;
        for (int k = 1; k < kMaxTerms; ++k) {
            const double kk = static_cast<double>(k);
            const double next = -(term * x * kk) / ((kk + 1.0) * (kk + 1.0));
            if (!(std::fabs(next) < 1.0e250)) {
                break;
            }
            term = next;
            sum += term;
            absSum += std::fabs(term);
            if (std::fabs(term) <= (kSeriesEps * std::fabs(sum))) {
                trunc = std::fabs(term);
                ok = true;
                break;
            }
        }
        if (!ok) {
            return false;
        }
        const double v = -kEulerGamma - lx - sum;
        /* rev2: the condition number must also count gamma and ln(x) in the
           absolute-value sum (the original counted only the series terms =>
           the cancellation between (-gamma - ln x) and the series was missed =>
           the self-reported bound was ~1.25x too small). */
        const double absTotal = absSum + std::fabs(kEulerGamma) + std::fabs(lx);
        const double cond = absTotal / ((std::fabs(v) > 0.0) ? std::fabs(v) : 1.0);
        *value = v;
        *err = MakeBound(trunc, XM_REAL_EPSILON * (cond + 2.0), v);
        return true;
    }

    if (x < kAsymSwitch) {
        /* Laplace 连分数：E1(x) = e^{−x}/(x·W) */
        const double wCoarse = LaplaceContinuedFraction(x, kCfDepth);
        const double wFine = LaplaceContinuedFraction(x, kCfDepthFine);
        const double v = Exp(-x) / (x * wFine);
        if (!Xm_IsFinite(v)) {
            return false;
        }
        const double cfErr = std::fabs(Exp(-x) / (x * wCoarse) - v);
        *value = v;
        *err = MakeBound(cfErr, 8.0 * XM_REAL_EPSILON, v);
        return true;
    }

    /* 渐近：E1(x) ~ (e^{−x}/x)·Σ_{k≥0} (−1)^k k!/x^k（最优截断，误差不可证 ⇒ 估计） */
    const double invx = 1.0 / x;
    double sum = 1.0;
    double term = 1.0;
    double last = 1.0;
    for (int k = 1; k < 400; ++k) {
        const double next = -(term * static_cast<double>(k) * invx);
        if (!(std::fabs(next) <= std::fabs(term))) {
            break; /* 最优截断：项开始变大 */
        }
        term = next;
        sum += term;
        last = term;
    }
    const double lead = Exp(-x) * invx;
    const double v = lead * sum;
    if (!Xm_IsFinite(v)) {
        return false;
    }
    const double trunc = std::fabs(lead * last);
    *value = v;
    *err = MakeBound(trunc, (8.0 * XM_REAL_EPSILON) + (trunc / std::fabs(v)), v);
    return true;
}

/// Ei 的渐近展开：Ei(x) ~ (e^x/x)·Σ_{k≥0} k!/x^k
/// @param[in] x 非零实数
/// @param[out] value Ei(x)
/// @param[out] trunc 截断估计（末项幅值 × 前因子）
/// @return 是否成功
bool EiAsymptotic(double x, double* value, double* trunc)
{
    const double invx = 1.0 / x;
    double sum = 1.0;
    double term = 1.0;
    double last = 1.0;
    for (int k = 1; k < 400; ++k) {
        const double next = term * static_cast<double>(k) * invx;
        if (!(std::fabs(next) <= std::fabs(term))) {
            break;
        }
        term = next;
        sum += term;
        last = term;
    }
    const double lead = Exp(x) * invx;
    const double v = lead * sum;
    if (!Xm_IsFinite(v)) {
        return false;
    }
    *value = v;
    *trunc = std::fabs(lead * last);
    return true;
}

/// 分段 Gauss–Legendre 求积（被积函数在每段上解析）
/// @tparam F 被积函数类型
/// @param[in] f 被积函数
/// @param[in] a 区间左端
/// @param[in] b 区间右端
/// @param[in] segMax 每段最大长度
/// @param[in] nodes 每段节点数（粗档）
/// @param[out] errEst 两档之差（截断误差的估计值）
/// @param[out] value 积分近似值（细档）
/// @return 状态码（XM_OK / 求积失败的状态码）
template <class F>
XmStatus SegmentedQuad(F f, double a, double b, double segMax, int nodes, double* value,
                        double* errEst)
{
    const double span = b - a;
    int nSeg = 1;
    if (span > segMax) {
        const double nSegReal = span / segMax;
        /* ★ **越界窄化必须消除**（W-N7c-fix；22 篇 §4 禁隐式/越界窄化）：
         *   `static_cast<int>(nSegReal)` 在 nSegReal 超出 int32 范围时是
         *   **未定义行为**（C++ [conv.fpint]/1：实数到整数的转换，若目标类型无法
         *   表示该值 ⇒ 结果未定义）⇒ ⇒ 旧实现里 `Si` 的大自变量端
         *   （|x| > 3.4e9 ⇒ 段数 > 2^31）的段数是**未定义值** ⇒ 段循环可能
         *   **一次都不执行** ⇒ `Si` 静默返回 **0.0** 且自报界 **abs = 0**
         *   （谎称精确；真值 π/2 ≈ 1.5708）⇒ **静默错值**。
         *   ⇒ 这里**先判后转**：段数超出 int32 范围 ⇒ 该路径**能力不足**
         *   （分段求积的段数本来就放不进 int32）⇒ 返回 `XM_UNSUPPORTED`
         *   （**能力边界**，不是数值失效）⇒ 失败路径**不写** value 与 err
         *   （22 篇 §3.1）。判据写成 `!(nSegReal < 2147483647.0)` ⇒ NaN 也被拦下
         *   （**只用 < 判定**，22 篇 §4 禁浮点 == 作逻辑判断）。 */
        if (!(nSegReal < 2147483647.0)) {
            return XM_UNSUPPORTED;
        }
        nSeg = static_cast<int>(nSegReal) + 1;
    }
    const double step = span / static_cast<double>(nSeg);
    double coarse = 0.0;
    double fine = 0.0;
    double lo = a;
    for (int i = 0; i < nSeg; ++i) {
        const double hi = (i == (nSeg - 1)) ? b : (lo + step);
        double segCoarse = 0.0;
        double segFine = 0.0;
        XmStatus st = QuadGaussLegendre(f, lo, hi, nodes, &segCoarse);
        if (st != XM_OK) {
            return st;
        }
        st = QuadGaussLegendre(f, lo, hi, 2 * nodes, &segFine);
        if (st != XM_OK) {
            return st;
        }
        coarse += segCoarse;
        fine += segFine;
        lo = hi;
    }
    *value = fine;
    *errEst = std::fabs(fine - coarse);
    return XM_OK;
}

/// Si 的被积函数：sin(t)/t（t = 0 处的可去奇点取极限 1）
struct SiIntegrand {
    double operator()(double t) const
    {
        if (t == 0.0) {
            return 1.0;
        }
        return Sin(t) / t;
    }
};

/// Fresnel 面板 [c−h, c+h] 上的 `∫cos(πt²/2)dt` 与 `∫sin(πt²/2)dt`（**DD**）
/// @param[in]  c      面板中心（**DD**）
/// @param[in]  h      面板半宽（**DD**）
/// @param[in]  nEven  保留的偶数项个数（系数到 c_{2·nEven}）
/// @param[out] cosInt 面板的 cos 积分（DD）
/// @param[out] sinInt 面板的 sin 积分（DD）
/// @param[out] trunc  截断余项的**绝对**上界（首个被舍去的偶数项 ÷ (1−比)）
/// @note **算法**：令 `ψ(s) = πc·s + (π/2)s²`，则
///       `cos(π(c+s)²/2) = cos(Φ + ψ(s))`（`Φ = (π/2)c²`）。记
///       `C(s) = Σ c_n s^n`、`S(s) = Σ s_n s^n`，由
///       `C' = −(πc + πs)·S`、`S' = (πc + πs)·C` 得递推
///       `(n+1)c_{n+1} = −πc·s_n − π·s_{n−1}`、
///       `(n+1)s_{n+1} =  πc·c_n + π·c_{n−1}`，
///       初值 `c_0 = cos Φ`、`s_0 = sin Φ`、`c_{−1} = s_{−1} = 0`。
/// @note **积分用解析矩**：`∫_{−h}^h s^n ds = 0`（n 奇）/ `2h^{n+1}/(n+1)`（n 偶）
///       ⇒ 面板积分 = `Σ_{n 偶} c_n·2h^{n+1}/(n+1)`（cos）与同形的 sin 式。
///       **没有求积节点** ⇒ 没有"节点位置舍入"这一误差源。
/// @note **相位必须 DD**：`Φ = (π/2)c²` 在 c = 5 处是 39.3 ⇒ double 的相位误差
///       ~4.4e−15 ⇒ 被积值误差同量级 ⇒ 积分误差 ~1e−15（30 ULP）。
void FresnelPanelDd(Dd c, Dd h, int nEven, Dd* cosInt, Dd* sinInt, double* trunc)
{
    const Dd halfPi = ddAdd(ddAdd(Dd{xm::special::kPi2Hi, 0.0}, Dd{xm::special::kPi2Lo, 0.0}),
                             Dd{xm::special::kPi2Tail, 0.0});
    const Dd pi = ddMulDouble(halfPi, 2.0);
    /* 相位 Φ = (π/2)·c²（DD） */
    const Dd phase = ddMul(ddMul(c, c), halfPi);
    Dd s0{0.0, 0.0};
    Dd c0{0.0, 0.0};
    SinCosKernel(phase.hi, &s0, &c0);
    const Dd sc = ddAdd(s0, ddMulDouble(c0, phase.lo)); /* sin Φ */
    const Dd cc = ddSub(c0, ddMulDouble(s0, phase.lo)); /* cos Φ */

    const Dd piC = ddMul(pi, c); /* π·c（DD：π 的 double 表示误差 1.1e−17 会被
                                   递推放大 ~n 倍 ⇒ 必须 DD） */
    Dd cn = cc;
    Dd sn = sc;
    Dd cnPrev{0.0, 0.0};
    Dd snPrev{0.0, 0.0};
    Dd hj1{0.0, 0.0};  /* h^{n+1}（循环前先置成 h¹） */
    Dd sumC{0.0, 0.0};
    Dd sumS{0.0, 0.0};
    double lastEven = 0.0;  /* 末两个偶数项的幅值（用于尾巴的几何比） */
    double prevEven = 0.0;
    double omitted = 0.0;  /* 首个被舍去的偶数项的幅值 */
    const int nMax = 2 * nEven;
    hj1 = h; /* h¹ */
    for (int n = 0; n <= nMax + 2; ++n) {
        if ((n % 2) == 0) {
            const Dd moment = ddDivDouble(ddMulDouble(hj1, 2.0), static_cast<double>(n + 1));
            const Dd termC = ddMul(cn, moment);
            if (n <= nMax) {
                sumC = ddAdd(sumC, termC);
                sumS = ddAdd(sumS, ddMul(sn, moment));
                prevEven = lastEven;
                lastEven = std::fabs(DdToDouble(termC));
            } else if (n == nMax + 2) {
                omitted = std::fabs(DdToDouble(termC));
            }
        }
        if (n < nMax + 2) {
            const Dd cNew = ddDivDouble(
                ddMulDouble(ddAdd(ddMul(piC, sn), ddMul(pi, snPrev)), -1.0),
                static_cast<double>(n + 1));
            const Dd sNew = ddDivDouble(ddAdd(ddMul(piC, cn), ddMul(pi, cnPrev)),
                                        static_cast<double>(n + 1));
            cnPrev = cn;
            snPrev = sn;
            cn = cNew;
            sn = sNew;
            hj1 = ddMul(hj1, h); /* h^{n+2} */
        }
    }
    /* 尾巴是几何级数：比取**末两个偶数项之比**（与超几何族 R7 同款取法：
     * 不用"全程最大比"，因为级数的项可以先增后减） */
    double ratio = 0.0;
    if (prevEven > 0.0) {
        ratio = lastEven / prevEven;
    }
    if (!(ratio < 1.0)) {
        ratio = 0.0;
    }
    *trunc = omitted / (1.0 - ratio);
    *cosInt = sumC;
    *sinInt = sumS;
}

/// Fresnel 积分（**Taylor 面板法**，DD）
/// @param[in]  x     正的自变量（绝对值）
/// @param[out] cosVal `∫_0^x cos(πt²/2)dt`（DD）
/// @param[out] sinVal `∫_0^x sin(πt²/2)dt`（DD）
/// @param[out] trunc  截断余项的**绝对**上界（各面板之和）
/// @return 状态码
/// @note **面板的划分**：从左边界 `lo` 出发，选半宽 h 使 `2c·h = ρ`（c = lo + h）
///       ⇒ `h² + lo·h − ρ/2 = 0` ⇒ `h = (√(lo² + 2ρ) − lo)/2`；末段截到 x。
/// @note **几何必须 DD**：面板是**首尾相接**地铺满 [0, x] 的 ⇒ 中心与半宽若在
///       double 里舍入，铺出来的就不是 [0, x]（误差 ~ε·x/2）⇒ 积分误差
///       ~1e−15（与旧路径同量级）⇒ 中心/半宽/矩全在 DD 里组装。
XmStatus FresnelPanelIntegral(double x, Dd* cosVal, Dd* sinVal, double* trunc)
{
    Dd sumC{0.0, 0.0};
    Dd sumS{0.0, 0.0};
    double truncSum = 0.0;
    double lo = 0.0;
    int panels = 0;
    while (lo < x) {
        const double disc = (lo * lo) + (2.0 * kFresnelPanelRho);
        double h = 0.5 * (std::sqrt(disc) - lo);
        if (!(h > 0.0)) {
            h = 0.5 * (x - lo);
        }
        double hi = lo + h;
        if (hi > x) {
            hi = x;
            h = hi - lo;
        }
        if (!(hi > lo)) {
            break;
        }
        const Dd cd = ddMulDouble(ddAdd(Dd{lo, 0.0}, Dd{hi, 0.0}), 0.5);
        const Dd hd = ddMulDouble(ddSub(Dd{hi, 0.0}, Dd{lo, 0.0}), 0.5);
        Dd pc{0.0, 0.0};
        Dd ps{0.0, 0.0};
        double pt = 0.0;
        FresnelPanelDd(cd, hd, kFresnelPanelEven, &pc, &ps, &pt);
        sumC = ddAdd(sumC, pc);
        sumS = ddAdd(sumS, ps);
        truncSum += pt;
        lo = hi;
        ++panels;
        if (panels > 100000) {
            return XM_NUMERIC; /* 面板数异常（理论上不会发生） */
        }
    }
    *cosVal = sumC;
    *sinVal = sumS;
    *trunc = truncSum;
    return XM_OK;
}

/// Fresnel 的渐近辅助：f(x) 与 g(x)
/// @param[in] x 正的自变量
/// @param[out] f f 值
/// @param[out] g g 值
/// @param[out] trunc 截断估计
void FresnelAsymptotic(double x, double* f, double* g, double* trunc)
{
    const double pi2 = kPi * kPi;
    const double x2 = x * x;
    const double x4 = x2 * x2;
    const double denom = pi2 * x4;

    double fTerm = 1.0;
    double fSum = 1.0;
    double fLast = 1.0;
    double gTerm = 1.0;
    double gSum = 1.0;
    double gLast = 1.0;
    for (int k = 1; k < 200; ++k) {
        const double kk = static_cast<double>(k);
        const double fNext = -(fTerm * (4.0 * kk - 1.0) * (4.0 * kk - 3.0)) / denom;
        const double gNext = -(gTerm * (4.0 * kk + 1.0) * (4.0 * kk - 1.0)) / denom;
        if (!((std::fabs(fNext) <= std::fabs(fTerm)) && (std::fabs(gNext) <= std::fabs(gTerm)))) {
            break; /* 两组级数同时到达最优截断点 */
        }
        fTerm = fNext;
        fSum += fTerm;
        fLast = fTerm;
        gTerm = gNext;
        gSum += gTerm;
        gLast = gTerm;
    }
    *f = (1.0 / (kPi * x)) * fSum;
    *g = (1.0 / (pi2 * x2 * x)) * gSum;
    *trunc = std::fabs(fLast / (kPi * x)) + std::fabs(gLast / (pi2 * x2 * x));
}

/// Fresnel 的相位 (π/2)·x²（**DD**）
/// @param[in]  x 正的自变量
/// @param[out] s sin(phase) 的 DD 值
/// @param[out] c cos(phase) 的 DD 值
/// @return 状态码（`XM_UNSUPPORTED` ⇒ 相位超出三角归约的有效域）
/// @note **rev4 为什么相位必须走 DD**：Fresnel 的渐近项是
///       f(x)·cos(πx²/2) + g(x)·sin(πx²/2)，而相位的**量级是 x²** ⇒ 相位在
///       double 里的**表示误差**是 u·|phase|（x = 28.7 时 |phase| ≈ 1296 ⇒
///       绝对误差 1.4e−13 rad）⇒ 三角函数的误差 1.4e−13 ⇒ 乘上 f ≈ 0.011
///       ⇒ **S/C 的绝对误差 ~1.6e−15**（实测 x = 28.725 时 2.55e−15 ⇒ 23 ulp）。
///       相位在 DD 里组装（误差 ~1e−28）后该项消失。
/// @note 相位的高位字交给层内的 DD 正弦余弦核（归约误差 |x|·2^−158），
///       再用低位字做一阶修正 sin(p_hi+p_lo) = sin p_hi + p_lo·cos p_hi。
/// @note ★ **相位必须先判归约有效域**（W-N7c-fix）：真正喂给三角核的是
///       **相位** `p = (π/2)·x²`（不是 x）⇒ 三角核的有效域 `|p| <= 2^53`
///       对应的自变量上限是 `|x| <= sqrt(2^54/π) ≈ 7.5726e7` ⇒ **Fresnel 的
///       能力边界比 sin/cos 早得多**（旧实现对 |x| > 2^53 之外**无任何守卫**
///       ⇒ 实测 `FresnelS(1e9)` 得 0.46045（真值 0.5）、`FresnelS(1e10)` 得
///       **−7.21e72**（完全崩坏）⇒ **静默错值**）⇒ 这里用**同一条位级判据**
///       `TrigArgOutOfDomain`（复用仓内已有的实现，零新增状态码）⇒ 越界返回
///       `XM_UNSUPPORTED`（**能力边界**）⇒ 失败路径**不写** value 与 err
///       （22 篇 §3.1）。判据施加在**喂给三角核的那个值**（`phase.hi`）上
///       ⇒ 与三角核自身的边界**逐位同口径**。
XmStatus FresnelPhaseDd(double x, Dd* s, Dd* c)
{
    const Dd xd{x, 0.0};
    const Dd x2 = ddMulDouble(xd, x); /* x² 精确 */
    const Dd halfPi = ddAdd(ddAdd(Dd{xm::special::kPi2Hi, 0.0}, Dd{xm::special::kPi2Lo, 0.0}),
                             Dd{xm::special::kPi2Tail, 0.0});
    const Dd phase = ddMul(x2, halfPi);
    if (TrigArgOutOfDomain(phase.hi)) {
        /* 相位超出三角归约的有效域（|p| > 2^53）⇒ 归约失真 ⇒ 显式失败 */
        return XM_UNSUPPORTED;
    }
    Dd s0{0.0, 0.0};
    Dd c0{0.0, 0.0};
    SinCosKernel(phase.hi, &s0, &c0);
    /* 一阶修正（p_lo² ~ 1e−24 ⇒ 二阶项可略） */
    *s = ddAdd(s0, ddMulDouble(c0, phase.lo));
    *c = ddSub(c0, ddMulDouble(s0, phase.lo));
    return XM_OK;
}

/* ───────────────────────────────────────────────────────────────────────────
 * Ci 的新路径（rev5）：幂级数（DD）/ 尾部积分（DD 面板 + 渐近）
 * ─────────────────────────────────────────────────────────────────────────── */

/// 面板 [c−h, c+h] 上 `∫ cos t/t dt` 的 DD 近似（**"Taylor 面板"法**）
/// @param[in]  c    面板中心（**DD**）
/// @param[in]  h    面板半宽（**DD**）
/// @param[in]  jMax 几何级数项数
/// @param[out] out  面板积分（DD）
/// @note **算法**：`t = c+s` ⇒
///       `∫_{c−h}^{c+h} cos t/t dt = (1/c)·Σ_j (−1/c)^j·[cos c·A_j − sin c·B_j]`，
///       其中 `A_j = ∫_{−h}^{h} s^j cos s ds`、`B_j = ∫_{−h}^{h} s^j sin s ds`，
///       两者由分部积分得**闭式递推**（矩的解析式，无需求积节点）：
///       `A_0 = 2 sin h`、`A_j = (j 偶 ? 2h^j sin h : 0) − j·B_{j−1}`；
///       `B_0 = 0`、`B_j = (j 奇 ? −2h^j cos h : 0) + j·A_{j−1}`。
/// @note **为什么中心/半宽必须走 DD（rev5 的最后一处精度漏洞）**：面板是
///       **首尾相接**地铺满 `[x, T]` 的 ⇒ 若中心 `c = 0.5·(lo+hi)` 在 double
///       里舍入（误差 ~ε·T/2 ≈ 3e−15），铺出来的区间就不是 `[x, T]` 而是
///       `[x−δ, T+δ]` ⇒ 积分误差 ~|f|·δ ≈ 5e−17（实测 x = 28.41 处 22 ulp、
///       x = 59.9 处 4 ulp，其余点恰好为 0 —— 正是"δ 随机取值"的指纹）。
///       ⇒ 中心与半宽都在 DD 里组装 ⇒ 铺区误差降到 ~1e−32。
/// @note **为什么不用 Gauss–Legendre 求积**：GL 的**节点位置**在 double 里只有
///       1 ulp 精度 ⇒ 被积函数 `cos t/t` 的导数 ~1/t ⇒ 节点舍入 ⇒ 被积值误差
///       ~ε/t ⇒ 积分的绝对误差 ~ε·ln(T/x)；更要命的是面板法**没有节点**，
///       误差只来自几何级数的截断（比值 h/c ≤ 0.036 ⇒ 24 项后 < 1e−54）。
/// @note **矩递推的稳定性陷阱**：`A_j/B_j` 的递推把初值误差放大 **j! 倍**
///       ⇒ `sin h / cos h` **必须走 DD**（double 的 sin 只准 1 ulp ⇒ 放大到
///       j = 24 时误差 ~0.7 ⇒ 面板值全废；这是 rev5 原型实测到的 1.1e−6 偏差
///       的真正来源）。
void CiPanelDd(Dd c, Dd h, int jMax, Dd* out)
{
    /* sin/cos of the DD center：高位字走层内 DD 正弦余弦核，低位字做一阶修正
       （二阶项 ~ (c_lo)²/2 ≤ 1e−29 相对，在 DD 误差预算内） */
    Dd s0{0.0, 0.0};
    Dd c0{0.0, 0.0};
    SinCosKernel(c.hi, &s0, &c0);
    Dd sc = ddAdd(s0, ddMulDouble(c0, c.lo));
    Dd cc = ddSub(c0, ddMulDouble(s0, c.lo));

    Dd sh{0.0, 0.0};
    Dd ch{0.0, 0.0};
    SinCosKernel(h.hi, &sh, &ch);
    if (h.lo != 0.0) {
        const Dd sh0 = sh;
        sh = ddAdd(sh0, ddMulDouble(ch, h.lo));
        ch = ddSub(ch, ddMulDouble(sh0, h.lo));
    }

    /* **所有"倒数/幂"因子都必须走 DD**：double 的 1/c 只准 1 ulp ⇒ 面板值
       带上 ~1 ulp 的相对误差 ⇒ 几十个面板累加后是 ~3 ulp（实测 2.1 ulp 的
       偏差全部来自这里）⇒ 必须用 DD 的 1/c 与 DD 的 h^j。 */
    const Dd invc = ddDiv(Dd{1.0, 0.0}, c);
    const Dd negInvc = ddMulDouble(invc, -1.0);

    Dd a = ddMulDouble(sh, 2.0); /* A_0 = 2 sin h */
    Dd b{0.0, 0.0};             /* B_0 = 0 */
    Dd sum{0.0, 0.0};
    Dd pw{1.0, 0.0}; /* (−1/c)^j */
    Dd hj{1.0, 0.0}; /* h^j */
    for (int j = 0; j <= jMax; ++j) {
        if (j > 0) {
            hj = ddMul(hj, h);
            const Dd aPrev = a;
            Dd lead{0.0, 0.0};
            if ((j % 2) == 0) {
                lead = ddMul(ddMulDouble(hj, 2.0), sh);
            }
            a = ddSub(lead, ddMulDouble(b, static_cast<double>(j)));
            Dd lead2{0.0, 0.0};
            if ((j % 2) == 1) {
                lead2 = ddMul(ddMulDouble(hj, -2.0), ch);
            }
            b = ddAdd(lead2, ddMulDouble(aPrev, static_cast<double>(j)));
            pw = ddMul(pw, negInvc);
        }
        const Dd term = ddMul(pw, ddSub(ddMul(cc, a), ddMul(sc, b)));
        sum = ddAdd(sum, term);
    }
    *out = ddMul(sum, invc);
}

/// 两个 DD 值的绝对值比较（|a| ≤ |b|）
/// @param[in] a 左操作数
/// @param[in] b 右操作数
/// @return |a| ≤ |b|
bool ddAbsLe(Dd a, Dd b)
{
    const double ha = std::fabs(a.hi + a.lo);
    const double hb = std::fabs(b.hi + b.lo);
    return ha <= hb;
}

/// Ci 的渐近展开（**DD**）：`Ci(x) ~ (sin x)/x·A(x) − (cos x)/x²·B(x)`
/// @param[in]  x     正的自变量
/// @param[out] value Ci(x) 的渐近值
/// @param[out] trunc 截断余项的**绝对**上界（末项幅值）
/// @return 是否成功
/// @note `A = Σ_k (−1)^k (2k)!/x^{2k}`、`B = Σ_k (−1)^k (2k+1)!/x^{2k}`，
///       两级数在**最优截断**处结束（项开始变大）⇒ 截断估计 = 末项幅值
///       （11 篇 §4.9 的"渐近路径截断不可证 ⇒ 给估计值"）。
/// @note 相位（sin x / cos x）走 DD ⇒ 归约误差 |x|·2^−158。
bool CiAsymptoticDd(double x, Dd* value, double* trunc)
{
    Dd s{0.0, 0.0};
    Dd c{0.0, 0.0};
    SinCosKernel(x, &s, &c);

    const Dd invx = ddDivDouble(Dd{1.0, 0.0}, x);
    const Dd invx2 = ddMul(invx, invx); /* 1/x²（DD：double 的 1/x 只准 1 ulp
                                       ⇒ 会给渐近值注入 ~1 ulp 的相对误差） */

    /* A = Σ_k (−1)^k (2k)!/x^{2k}：a_k/a_{k−1} = −(2k)(2k−1)/x² */
    Dd aSum{1.0, 0.0};
    Dd aTerm{1.0, 0.0};
    Dd aLast{1.0, 0.0};
    for (int k = 1; k < 400; ++k) {
        const Dd mag = ddMul(ddMulDouble(ddMulDouble(aTerm, static_cast<double>(2 * k - 1)),
                                        static_cast<double>(2 * k)),
                             invx2);
        if (!ddAbsLe(mag, aTerm)) {
            break; /* 最优截断：项不再变小（开始变大） */
        }
        aTerm = ddMulDouble(mag, -1.0);
        aSum = ddAdd(aSum, aTerm);
        aLast = aTerm;
    }

    /* B = Σ_k (−1)^k (2k+1)!/x^{2k}：b_k/b_{k−1} = −(2k+1)(2k)/x² */
    Dd bSum{1.0, 0.0};
    Dd bTerm{1.0, 0.0};
    Dd bLast{1.0, 0.0};
    for (int k = 1; k < 400; ++k) {
        const Dd mag = ddMul(ddMulDouble(ddMulDouble(bTerm, static_cast<double>(2 * k)),
                                        static_cast<double>(2 * k + 1)),
                             invx2);
        if (!ddAbsLe(mag, bTerm)) {
            break; /* 最优截断：项不再变小 */
        }
        bTerm = ddMulDouble(mag, -1.0);
        bSum = ddAdd(bSum, bTerm);
        bLast = bTerm;
    }

    const Dd leadA = ddMul(s, invx);       /* sin x / x */
    const Dd leadB = ddMul(c, invx2);      /* cos x / x² */
    const Dd v = ddSub(ddMul(leadA, aSum), ddMul(leadB, bSum));
    const double magA = std::fabs(DdToDouble(ddMul(leadA, aLast)));
    const double magB = std::fabs(DdToDouble(ddMul(leadB, bLast)));
    *value = v;
    *trunc = magA + magB;
    return true;
}

/// Ci 的幂级数路径（**DD**）：`Ci(x) = γ + ln x + Σ_{k≥1} (−1)^k x^{2k}/((2k)(2k)!)`
/// @param[in]  x     正的自变量
/// @param[out] value Ci(x)
/// @param[out] err   误差界
/// @return 是否成功
/// @note **相消分析**：`x = 7` 时项峰值 ~4.4e10 而结果 ~0.077 ⇒ 相消 ~39 bit
///       ⇒ DD（~106 bit）尚余 ~67 bit ⇒ 相对误差 ~1e−20 ⇒ 远低于 8 ulp 档。
///       条件数 `Σ|项|/|和|` 如实登记（E2 暴露），并按它放大 DD 的舍入项。
bool CiSeriesDd(double x, double* value, XmErrBound* err)
{
    const Dd lg = xm::special::LogKernel(x);
    const Dd x2 = ddMulDouble(Dd{x, 0.0}, x);
    Dd term = ddMulDouble(x2, -0.25); /* t_1 = −x²/4 */
    Dd sum = term;
    Dd absSum = ddMulDouble(x2, 0.25); /* Σ|项| 的初值 = |t_1| */
    bool ok = false;
    double trunc = 0.0;
    for (int k = 1; k < 400; ++k) {
        const double kk = static_cast<double>(k);
        /* t_{k+1} = t_k·(−x²)·(2k)/((2k+1)(2k+2)²) */
        Dd next = ddMulDouble(term, -1.0);
        next = ddMul(next, x2);
        next = ddMulDouble(next, 2.0 * kk); /* 因子 (2k) */
        next = ddDivDouble(next, 2.0 * kk + 1.0);
        next = ddDivDouble(next, 2.0 * kk + 2.0);
        next = ddDivDouble(next, 2.0 * kk + 2.0);
        const double mag = std::fabs(next.hi + next.lo);
        if (mag > 1.0e250) {
            break;
        }
        term = next;
        sum = ddAdd(sum, term);
        absSum = ddAdd(absSum, Dd{mag, 0.0});
        const double sMag = std::fabs(sum.hi + sum.lo);
        if (mag <= (kCiSeriesEps * sMag)) {
            trunc = mag;
            ok = true;
            break;
        }
    }
    if (!ok) {
        return false;
    }
    /* **γ 必须走 DD**（见 kCiGammaLo 的说明）：双精度 γ 的 5.5e−17 绝对误差
       会在 Ci 的零点附近变成"相对误差爆炸"（实测 x = 6.4288 处 91 ULP）。 */
    const Dd gammaDd = ddAdd(Dd{kEulerGamma, 0.0}, Dd{kCiGammaLo, 0.0});
    const Dd gammaPlusLog = ddAdd(gammaDd, lg);
    const Dd v = ddAdd(gammaPlusLog, sum);
    const double val = DdToDouble(v);
    if (!Xm_IsFinite(val)) {
        return false;
    }
    const double sMag = std::fabs(sum.hi + sum.lo);
    const double aMag = std::fabs(absSum.hi + absSum.lo);
    const double cond = (sMag > 0.0) ? (aMag / sMag) : 1.0;
    const double rel = (kDdRelError * cond) + (XM_REAL_EPSILON * 2.0);
    *value = val;
    err->abs = trunc + (rel * std::fabs(val));
    err->rel = rel;
    return true;
}

/// Ci 的尾部积分路径（**DD 面板 + 渐近**）：`Ci(x) = −∫_x^∞ cos t/t dt`
/// @param[in]  x     正的自变量
/// @param[out] value Ci(x)
/// @param[out] err   误差界
/// @return 是否成功
/// @note **为什么这条路径能拿到 8 ulp 档**：它**直接产出 O(1/x) 的量**
///       （`∫_x^∞ cos t/t dt` 本身就是 O(1/x)）⇒ **没有 O(1) 与 O(1/x) 的相消**
///       ⇒ 绝对误差随 x 下降 ⇒ ULP 数不随 x 增长（旧路径 x = 28.4 处 883 ULP）。
/// @note 面板法算 `[x, T]` 的一段，`T` 处用渐近接上（渐近的最优截断误差
///       ~e^{−T}√(2πT)）；两段都在 DD 里累加 ⇒ 绝对误差 ~1e−30。
bool CiTailDd(double x, double* value, XmErrBound* err)
{
    const double tSplit = (x > kCiTailSplit) ? x : kCiTailSplit;
    Dd tail{0.0, 0.0}; /* ∫_x^{T} cos t/t dt */
    if (tSplit > x) {
        double lo = x;
        while (lo < tSplit) {
            double hi = lo + 2.0 * kCiPanelHalf;
            if (hi > tSplit) {
                hi = tSplit;
            }
            /* **面板几何必须走 DD（rev5 的最后一处精度漏洞）**：
               面板是**首尾相接**地铺满 [x, T] 的 ⇒ 若中心 c = 0.5·(lo+hi) 在
               double 里舍入（误差 ~ε·T/2 ≈ 3e−15），铺出来的区间就不是 [x, T]
               而是 [x−δ, T+δ] ⇒ 积分误差 ~|f|·δ ≈ 5e−17（实测 x = 28.41 处
               22 ulp、x = 59.9 处 4 ulp，其余点恰好为 0 —— 正是"δ 随机取值"的
               指纹）。⇒ 中心与半宽都在 DD 里组装（lo+hi、hi−lo 在 DD 里是**精确**
               的 ⇒ c−h ≡ lo、c+h ≡ hi ⇒ 铺区误差降到 0）。 */
            const Dd c = ddMulDouble(ddAdd(Dd{lo, 0.0}, Dd{hi, 0.0}), 0.5);
            const Dd hh = ddMulDouble(ddSub(Dd{hi, 0.0}, Dd{lo, 0.0}), 0.5);
            Dd panel{0.0, 0.0};
            CiPanelDd(c, hh, kCiPanelTerms, &panel);
            tail = ddAdd(tail, panel);
            lo = hi;
        }
    }
    Dd asym{0.0, 0.0};
    double asymTrunc = 0.0;
    if (!CiAsymptoticDd(tSplit, &asym, &asymTrunc)) {
        return false;
    }
    /* Ci(x) = −∫_x^T − ∫_T^∞ = −tail + CiAsym(T) */
    const Dd v = ddSub(asym, tail);
    const double val = DdToDouble(v);
    if (!Xm_IsFinite(val)) {
        return false;
    }
    const double rel = kDdRelError + (XM_REAL_EPSILON * 2.0);
    *value = val;
    err->abs = asymTrunc + (rel * std::fabs(val));
    err->rel = rel;
    return true;
}

} /* namespace */

XmStatus XmSpecial_Ei(double x, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(x)) {
        return XM_DOMAIN;
    }
    if (x == 0.0) {
        return XM_DOMAIN; /* 对数奇点：Ei(0) 无定义 */
    }

    if (x > 0.0) {
        if (x <= kSeriesSwitch) {
            /* Ei(x) = γ + ln x + Σ_{k≥1} x^k/(k·k!)；全部项同号 ⇒ 无相消 */
            const double lx = Log(x);
            double term = x;
            double sum = term;
            double absSum = x;
            bool ok = false;
            double trunc = 0.0;
            for (int k = 1; k < kMaxTerms; ++k) {
                const double kk = static_cast<double>(k);
                const double next = (term * x * kk) / ((kk + 1.0) * (kk + 1.0));
                if (!(std::fabs(next) < 1.0e250)) {
                    break;
                }
                term = next;
                sum += term;
                absSum += std::fabs(term);
                if (std::fabs(term) <= (kSeriesEps * std::fabs(sum))) {
                    trunc = std::fabs(term);
                    ok = true;
                    break;
                }
            }
            if (!ok) {
                return XM_NUMERIC;
            }
            const double v = kEulerGamma + lx + sum;
            /* **rev2**：条件数必须把 γ 与 ln|x| 也计入"绝对值和"——原实现只统计
               **级数项** ⇒ **漏掉了 (γ + ln|x|) 与级数之间的相消** ⇒ 自报界比实测
               误差小约 1.25 倍（实测 Ei(−1) 偏差 2.22e−16，而自报界只有 1.78e−16
               ⇒ 违界）。修正后 cond = (|γ| + |ln x| + Σ|项|) / |v|（03 篇 §3.1：
               自报界必须是**真实上界**）。 */
            const double absTotal = absSum + std::fabs(kEulerGamma) + std::fabs(lx);
            const double cond = absTotal / ((std::fabs(v) > 0.0) ? std::fabs(v) : 1.0);
            *value = v;
            *err = MakeBound(trunc, XM_REAL_EPSILON * (cond + 2.0), v);
            return XM_OK;
        }
        if (x < kAsymSwitch) {
            /* 正半轴的中量级：Ei 的幂级数**全部同号** ⇒ 没有相消，项的峰值
               ~e^x/x（x = 40 时 ≈ 6e15，可表示）⇒ 舍入误差 ~ u·Σ|项|/|和| ≈ u。
               （负半轴相反：交错 ⇒ 必须换路径，见下。） */
            double term = x;
            double sum = term;
            double absSum = x;
            bool ok = false;
            double trunc = 0.0;
            for (int k = 1; k < kMaxTerms; ++k) {
                const double kk = static_cast<double>(k);
                const double next = (term * x * kk) / ((kk + 1.0) * (kk + 1.0));
                if (!(std::fabs(next) < 1.0e250)) {
                    break;
                }
                term = next;
                sum += term;
                absSum += std::fabs(term);
                if (std::fabs(term) <= (kSeriesEps * std::fabs(sum))) {
                    trunc = std::fabs(term);
                    ok = true;
                    break;
                }
            }
            if (!ok) {
                return XM_NUMERIC;
            }
            const double v2 = kEulerGamma + Log(x) + sum;
            /* rev2: count gamma and ln(x) in the absolute-value sum (see E1Positive) */
            const double absTotal = absSum + std::fabs(kEulerGamma) + std::fabs(Log(x));
            const double cond = absTotal / ((std::fabs(v2) > 0.0) ? std::fabs(v2) : 1.0);
            *value = v2;
            *err = MakeBound(trunc, XM_REAL_EPSILON * (cond + 2.0), v2);
            return XM_OK;
        }
        double v = 0.0;
        double trunc = 0.0;
        if (!EiAsymptotic(x, &v, &trunc)) {
            return XM_NUMERIC;
        }
        *value = v;
        *err = MakeBound(trunc, (8.0 * XM_REAL_EPSILON) + (trunc / std::fabs(v)), v);
        return XM_OK;
    }

    /* 负半轴：级数是交错的 ⇒ |x| > 1 时相消严重 ⇒ 借用 E1 的连分数核 */
    const double ax = -x;
    if (ax <= kSeriesSwitch) {
        const double lx = Log(ax);
        double term = -ax;
        double sum = term;
        double absSum = ax;
        bool ok = false;
        double trunc = 0.0;
        for (int k = 1; k < kMaxTerms; ++k) {
            const double kk = static_cast<double>(k);
            const double next = -(term * ax * kk) / ((kk + 1.0) * (kk + 1.0));
            if (!(std::fabs(next) < 1.0e250)) {
                break;
            }
            term = next;
            sum += term;
            absSum += std::fabs(term);
            if (std::fabs(term) <= (kSeriesEps * std::fabs(sum))) {
                trunc = std::fabs(term);
                ok = true;
                break;
            }
        }
        if (!ok) {
            return XM_NUMERIC;
        }
        const double v = kEulerGamma + lx + sum;
        /* rev2: count gamma and ln(|x|) in the absolute-value sum (see E1Positive) */
        const double absTotal = absSum + std::fabs(kEulerGamma) + std::fabs(lx);
        const double cond = absTotal / ((std::fabs(v) > 0.0) ? std::fabs(v) : 1.0);
        *value = v;
        *err = MakeBound(trunc, XM_REAL_EPSILON * (cond + 2.0), v);
        return XM_OK;
    }
    double v = 0.0;
    XmErrBound inner;
    if (!E1Positive(ax, &v, &inner)) {
        return XM_NUMERIC;
    }
    const double res = -v;
    *value = res;
    *err = inner;
    return XM_OK;
}

XmStatus XmSpecial_E1(double x, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(x)) {
        return XM_DOMAIN;
    }
    if (x <= 0.0) {
        return XM_DOMAIN;
    }
    double v = 0.0;
    XmErrBound b;
    if (!E1Positive(x, &v, &b)) {
        return XM_NUMERIC;
    }
    *value = v;
    *err = b;
    return XM_OK;
}

XmStatus XmSpecial_Si(double x, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(x)) {
        return XM_DOMAIN;
    }
    /* ★ **三角归约有效域守卫**（W-N7c-fix）：`Si` 的被积函数是 `sin(t)/t`
     *   （t ∈ [0, |x|]）⇒ 真正喂给三角核的自变量最大是 **|x|** ⇒ 与
     *   `sin` / `cos` / `tan` 同一条边界（|x| > 2^53 ⇒ 归约失真 ⇒ 结果彻底
     *   错误）⇒ 复用仓内已有的**位级**判据 `TrigArgOutOfDomain`（零新增状态码）
     *   ⇒ 越界返回 `XM_UNSUPPORTED`（**能力边界**，不是数值失效）⇒ 失败路径
     *   **不写** value 与 err（22 篇 §3.1）。
     *   ⇒ 旧实现对这条带**无任何守卫** ⇒ 实测 `Si(1e15)` 得 **0.0** 且自报界
     *   **abs = 0**（谎称精确；真值 π/2 ≈ 1.5708）⇒ **静默错值**。 */
    if (TrigArgOutOfDomain(x)) {
        return XM_UNSUPPORTED;
    }

    const double ax = std::fabs(x);
    double quadErr = 0.0;
    double q = 0.0;
    const XmStatus qst = SegmentedQuad(SiIntegrand{}, 0.0, ax, kSegLength, kQuadNodes, &q, &quadErr);
    if (qst != XM_OK) {
        return qst;
    }
    const double v = (x < 0.0) ? -q : q;
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }
    *value = v;
    *err = MakeBound(quadErr, 8.0 * XM_REAL_EPSILON, v);
    return XM_OK;
}

XmStatus XmSpecial_Ci(double x, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(x)) {
        return XM_DOMAIN;
    }
    if (x <= 0.0) {
        return XM_DOMAIN;
    }
    /* ★ **三角归约有效域守卫**（W-N7c-fix）：`Ci` 的尾部积分路径把 **x** 喂给
     *   三角核（`CiAsymptoticDd` 里的 `sin x` / `cos x`）⇒ 与 `sin` / `cos` /
     *   `tan` 同一条边界（|x| > 2^53 ⇒ 归约失真）⇒ 复用仓内已有的**位级**判据
     *   `TrigArgOutOfDomain`（零新增状态码）⇒ 越界返回 `XM_UNSUPPORTED`
     *   （**能力边界**）⇒ 失败路径**不写** value 与 err（22 篇 §3.1）。
     *   ⇒ 旧实现对这条带**无任何守卫** ⇒ 实测 `Ci(1e18)` 返回 `XM_OK` 且值
     *   **0.7756**（真值 −9.93e−19）、自报界 **3.44e−16** ⇒ **绝对误差 0.776**
     *   （超界 2e15 倍）⇒ **静默错值**。 */
    if (TrigArgOutOfDomain(x)) {
        return XM_UNSUPPORTED;
    }

    /* **rev5 重写路径**：旧路径（`γ + ln x + ∫_0^x (cos t−1)/t dt`）在**大 x**
       处必然违 8 ulp 档：被加项都是 O(1)，而 `Ci(x)` 是 O(1/x) ⇒ 相消 ⇒ 绝对误差
       恒为 O(ε) ⇒ x = 28.4 处实测 883 ULP。⇒ 改为两条新路径：
       ① `x ≤ kCiSeriesMax`：**幂级数**（DD 累加，x ≤ 7 时相消 ~39 bit ⇒ 余 67 bit）；
       ② `x > kCiSeriesMax`：**尾部积分** `Ci(x) = −∫_x^∞ cos t/t dt`
          （DD 面板 + 渐近接尾）⇒ 直接产出 O(1/x) 的量 ⇒ **无相消**。
       两条路径都覆盖旧的"x → 0+ 的对数奇点"语义（幂级数含 `ln x`）。 */
    if (x <= kCiSeriesMax) {
        double v = 0.0;
        XmErrBound b{0.0, 0.0};
        if (!CiSeriesDd(x, &v, &b)) {
            return XM_NUMERIC;
        }
        *value = v;
        *err = b;
        return XM_OK;
    }
    double v = 0.0;
    XmErrBound b{0.0, 0.0};
    if (!CiTailDd(x, &v, &b)) {
        return XM_NUMERIC;
    }
    *value = v;
    *err = b;
    return XM_OK;
}

XmStatus XmSpecial_FresnelS(double x, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(x)) {
        return XM_DOMAIN;
    }

    const double ax = std::fabs(x);
    if (ax <= kFresnelSwitch) {
        Dd qc{0.0, 0.0};
        Dd qs{0.0, 0.0};
        double trunc = 0.0;
        const XmStatus qst = FresnelPanelIntegral(ax, &qc, &qs, &trunc);
        if (qst != XM_OK) {
            return qst;
        }
        const double q = DdToDouble(qs);
        const double v = (x < 0.0) ? -q : q;
        if (!Xm_IsFinite(v)) {
            return XM_NUMERIC;
        }
        *value = v;
        *err = MakeBound(trunc, (8.0 * XM_REAL_EPSILON) + kFresnelDdRel, v);
        return XM_OK;
    }

    double f = 0.0;
    double g = 0.0;
    double trunc = 0.0;
    FresnelAsymptotic(ax, &f, &g, &trunc);
    Dd ps{0.0, 0.0};
    Dd pc{0.0, 0.0};
    const XmStatus pst = FresnelPhaseDd(ax, &ps, &pc);
    if (pst != XM_OK) {
        return pst;  /* 相位超出三角归约的有效域 ⇒ 能力边界（失败不写出参） */
    }
    const Dd vdd = ddSub(Dd{0.5, 0.0}, ddAdd(ddMul(Dd{f, 0.0}, pc), ddMul(Dd{g, 0.0}, ps)));
    double v = DdToDouble(vdd);
    if (x < 0.0) {
        v = -v;
    }
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }
    *value = v;
    *err = MakeBound(trunc, (8.0 * XM_REAL_EPSILON) + (trunc / std::fabs(v)), v);
    return XM_OK;
}

XmStatus XmSpecial_FresnelC(double x, double* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(x)) {
        return XM_DOMAIN;
    }

    const double ax = std::fabs(x);
    if (ax <= kFresnelSwitch) {
        Dd qc{0.0, 0.0};
        Dd qs{0.0, 0.0};
        double trunc = 0.0;
        const XmStatus qst = FresnelPanelIntegral(ax, &qc, &qs, &trunc);
        if (qst != XM_OK) {
            return qst;
        }
        const double v = DdToDouble(qc);
        if (!Xm_IsFinite(v)) {
            return XM_NUMERIC;
        }
        *value = v;
        *err = MakeBound(trunc, (8.0 * XM_REAL_EPSILON) + kFresnelDdRel, v);
        return XM_OK;
    }

    double f = 0.0;
    double g = 0.0;
    double trunc = 0.0;
    FresnelAsymptotic(ax, &f, &g, &trunc);
    Dd ps{0.0, 0.0};
    Dd pc{0.0, 0.0};
    const XmStatus pst = FresnelPhaseDd(ax, &ps, &pc);
    if (pst != XM_OK) {
        return pst;  /* 相位超出三角归约的有效域 ⇒ 能力边界（失败不写出参） */
    }
    const Dd vdd = ddAdd(Dd{0.5, 0.0}, ddSub(ddMul(Dd{f, 0.0}, ps), ddMul(Dd{g, 0.0}, pc)));
    const double v = DdToDouble(vdd);
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }
    *value = v;
    *err = MakeBound(trunc, (8.0 * XM_REAL_EPSILON) + (trunc / std::fabs(v)), v);
    return XM_OK;
}
