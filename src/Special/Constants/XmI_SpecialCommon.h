/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_SpecialCommon.h
 *  模块:   special（L7 特殊函数） / common（层内私有超越函数内核与共享助手）
 *  职责:   自研 exp/log/sin/cos/atan 内核（D-04）、数学常量位模式、误差界助手
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 超越函数必须自研（D-04 / 03 篇 §6.2）**：本库承诺"同一输入、同一构建
 *      配置下跨平台逐位相同"，而各家 libm 的末位 1–2 ulp 差异是常态 ⇒ 直接调用
 *      `std::sin/std::exp/std::log` 即破坏该承诺。故本头提供**自研**的 exp / log /
 *      sin / cos / atan：参数归约 + 切比雪夫多项式 + Clenshaw 求值。
 *
 *      **R2 系数由高精度离线生成，不是手抄**：系数表由一次性脚本（decimal 60 位
 *      算术、DCT-I 离散正交、cos(kθ) 用切比雪夫递推算）在归约后的**归一化区间**
 *      w ∈ [-1,1] 上做切比雪夫插值生成，重构残差实测 ≤ 3.4e-23（远低于双精度
 *      eps）⇒ 多项式截断误差不是精度瓶颈，**Clenshaw 递推的舍入**才是（O(n·u)）。
 *
 *      **R3 归约常量的高低分解是精度的一部分**：`kLn2Hi/kLn2Lo` 与 `kPi2Hi/kPi2Lo`
 *      用 Cody–Waite 方式拆分，使 `fn·HI` 在 |fn| < 2^20 时**精确**（HI 的低位
 *      被清零）⇒ 归约误差只剩 LO 项的舍入。
 *
 *      **R4 本头是"层内共享件"而非某个族的私有件**：11 篇 §4.15 把
 *      exp/log/sin/cos/pow 的正确舍入实现划给 `src/Special/Elementary/`（另一位
 *      组员的路权），本批次的路径授权只覆盖七个族目录 ⇒ 共享内核**只能**落在其中
 *      之一。本批次把它放在 `Constants/`（族内文件数最少、耦合最浅），并由各族
 *      以 `../Constants/XmI_SpecialCommon.h` 相对包含。**待 Elementary 族的公共
 *      API 落地后，应由负责人统一收敛到公共实现**，本文件届时删除。
 *
 *      **R5 误差界助手把"条件数"显式带进契约**：级数类算法的 E2 放大（Σ|项|/|值|）
 *      是数学事实，不是实现瑕疵 ⇒ `SeriesBound` 把它乘进相对界，而不是藏在注释里
 *      （03 篇 §3.2 / §4.4）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、**numeric/quadrature（L6，层号 6）**、
 *          **special/elementary（DD 算术 + 正确舍入 exp 公共入口）**、
 *          **special/gamma（DD 路径的 log|Γ|）**
 *          （仅标准整型与标准库 <cmath>/<cstdint>/<limits>）
 *  导出:   xm::sp::Exp、xm::sp::Log、xm::sp::Sin、xm::sp::Cos、xm::sp::Atan、
 *          xm::sp::Asinh、xm::sp::Gamma、
 *          xm::sp::ExpFromDd、xm::sp::GammaPrecise、
 *          xm::sp::RoundNearest、xm::sp::ChebEval、xm::sp::SeriesBound、
 *          xm::sp::RecurBound、xm::sp::TruncBound、xm::sp::QuadGaussLegendre、
 *          xm::sp::kPi、xm::sp::kE、xm::sp::kEulerGamma、xm::sp::kLn2、xm::sp::kHalfPi、
 *          xm::sp::kLogDdAbsError、xm::sp::kGammaDdRelError、xm::sp::kExpDdRelError
 *  不变量: ChebEval 的约定为 g(w) = c[0]/2 + Σ_{k≥1} c[k]·T_k(w)；
 *          kPi/kE/kEulerGamma/kLn2 的位模式为写死的十六进制位
 *  线程:   immutable（全部为纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：自研初等内核 + 共享助手）
 *      2026-10-21  rev2  **D-26：删除层内的 Gauss–Legendre 生成器模板**
 *                      （`GaussLegendre`），改为**向下调用 L6 的公共入口**
 *                      `XmNumeric_GaussLegendreRule`；本头只保留区间映射的薄
 *                      适配层 `QuadGaussLegendre`（**层内无第二份节点生成
 *                      实现** ⇒ 10 篇锚点 20 后半闭合）。
 *      2026-10-22  rev3  **Γ 改走 DD 路径**（`Gamma` / `GammaSigned`）：旧路径是
 *                      double 的 Stirling 乘积形式，实测 `Gamma(1.0)` 给的是
 *                      0.99999999999999734（**偏 12 ulp**）⇒ 贝塞尔四族的每一个
 *                      值都继承了那 12 ulp（实测 BesselJ(0,0.125) 偏 24 ulp）。
 *                      新增 `ExpFromDd`（DD 指数拆 hi/lo + 正确舍入 exp ⇒
 *                      **log 域的指数放大被消除**）与 `GammaPrecise`。
 *      2026-10-22  rev4  **删除本层的 double Γ 阶梯与 Bernoulli 副本**
 *                      （D-13 单一实现点 / D-30 的目标达成）：
 *                      ① **删除** 4 个**无任何调用者**的层内函数
 *                         —— `StirlingLogGamma`（double logΓ）、`StirlingGamma`
 *                         （double Γ 的 Stirling 乘积形式）、`LogGamma`、
 *                         `GammaSigned`，以及**只被前两者使用**的
 *                         `TwoProd` / `TwoSum` 两个无进位助手；
 *                      ② **删除** `kBernoulli2[9]`（B_2…B_16 的 L7 本地副本）
 *                         —— 它的唯一消费者就是上面那两个已删函数；
 *                      ③ **理由**：
 *                         (a) **D-13**：同层内 `StirlingLogGamma`(double logΓ)
 *                         与 `ddStirlingLGamma`(DD logΓ)、`StirlingGamma`(double Γ)
 *                         与 `GammaPrecise`(DD Γ) 是**同一数学函数的两套实现**
 *                         ⇒ 保留 double 档即构成 D-13 违反；
 *                         (b) **死代码**：实测全仓（含 bench / tests）**零调用点**
 *                         ⇒ L7 的 Γ 族现已**全部**走 DD 路径；
 *                         (c) **精度**：double 版 `LogGamma` 实测（对 MPFR
 *                         `mpfr_lngamma`）在 x = 1.5 处相对误差 1.275e−14
 *                         （**111 ulp**）、x = 1 处绝对误差 7.105e−15
 *                         ⇒ 一个无人调用、精度又差的函数，留着只会误导后人；
 *                      ④ **对 D-30 rev2 ① 的影响（诚实登记）**：该条裁定的
 *                         **替调对象已随本次删除而消亡** ⇒ 记为**「已消亡
 *                         （比替调更彻底地达成目标：L7 内不再存在 Bernoulli
 *                         数的副本）」**，而非"漏执行"；**副作用**：L7 → L1 的
 *                         跨层包含**没有落地** ⇒ 11 篇 §4.11.3 锚点 17 的
 *                         前半句（「depscan 断言 L7 → L1 的依赖存在」）**仍未闭**，
 *                         原因已查明（见 26 篇 A-068）。
 *============================================================================*/
#ifndef XMATH_SPECIAL_CONSTANTS_XMI_SPECIALCOMMON_H
#define XMATH_SPECIAL_CONSTANTS_XMI_SPECIALCOMMON_H

#include "Special/Elementary/Internal/XmI_Elementary.hpp"
#include "Special/Gamma/Internal/XmI_Gamma.hpp"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Quadrature.h"
#include "XMath/Special/Elementary.h"

#include <cmath>
#include <cstdint>
#include <limits>

namespace xm {
namespace sp {

/* ───────────────────────────────────────────────────────────────────────────
 * 数学常量：**以精确位模式存储**（十六进制浮点字面量，位模式唯一确定）
 *
 * 为什么不用十进制文本：ABI 门禁会记录 constexpr 常量的十六进制位模式，而
 * 十进制文本在不同 libstdc++/MSVC 上的 round-trip 结果可能给出不同位 ⇒ 常量
 * 的位模式必须是"写死的位"，不是"某次转换的结果"。
 * 十进制真值（110 位）由高精度离线脚本算出，见 src/Special/Constants/Constants.cpp。
 * ──────────────────────────────────────────────────────────────────────── */

/// π（十六进制浮点字面量 ⇒ 位模式唯一） [INTERNAL]
constexpr double kPi = 0x1.921fb54442d18p+1;
/// π/2 [INTERNAL]
constexpr double kHalfPi = 0x1.921fb54442d18p+0;
/// e [INTERNAL]
constexpr double kE = 0x1.5bf0a8b145769p+1;
/// Euler–Mascheroni 常数 γ [INTERNAL]
constexpr double kEulerGamma = 0x1.2788cfc6fb619p-1;
/// ln 2 [INTERNAL]
constexpr double kLn2 = 0x1.62e42fefa39efp-1;

/// +Inf（用 limits 取，不用 min() 当哨兵——22 篇 §4） [INTERNAL]
inline constexpr double Inf()
{
    return std::numeric_limits<double>::infinity();
}

/* ───────────────────────────────────────────────────────────────────────────
 * 归约常量（Cody–Waite 高低分解）
 *
 * kLn2Hi/kLn2Lo：ln2/2 的两段。kLn2Hi 的低位被清零 ⇒ `k * kLn2Hi` 在
 *   |k| < 2^20 时**精确**（这是 Cody–Waite 归约成立的前提）。
 * kPi2Hi/kPi2Lo：π/2 的两段，kPi2Hi = 0x3FF921FB54400000（低 33 位为零）。
 * ──────────────────────────────────────────────────────────────────────── */

/// ln2/2 的高位段 [INTERNAL]
constexpr double kLn2Hi = 0x1.62e42fec00000p-2;
/// ln2/2 的低位段 [INTERNAL]
constexpr double kLn2Lo = 2.11826068290464199454e-10;
/// 1/(ln2/2) = 2/ln2 [INTERNAL]
constexpr double kInvLn2Half = 0x1.71547652b82fep+1;
/// √2（exp 的奇数 kd 拆分用） [INTERNAL]
constexpr double kSqrt2 = 0x1.6a09e667f3bcdp+0;
/// π/2 的高位段（低 33 位为零） [INTERNAL]
constexpr double kPi2Hi = 0x1.921fb54400000p+0;
/// π/2 的低位段 [INTERNAL]
constexpr double kPi2Lo = 6.07710050650619224932e-11;
/// 2/π [INTERNAL]
constexpr double kInvPi2 = 0x1.45f306dc9c883p-1;
/// 4/π（sin/cos 多项式的归一化尺度：r = w·(π/4)） [INTERNAL]
constexpr double kInvQuarterPi = 0x1.45f306dc9c883p+0;
/// √2/2（log 归约的判据） [INTERNAL]
constexpr double kSqrtHalf = 0x1.6a09e667f3bcdp-1;
/// log 归约的 s 上界 s_max = 3 − 2√2 [INTERNAL]
constexpr double kLogSMax = 0x1.5f619980c4330p-3;
/// 1/s_max [INTERNAL]
constexpr double kInvLogSMax = 0x1.7504f333f9deep+2;
/// atan 的直接域上界 1/3 [INTERNAL]
constexpr double kAtanDirectLimit = 0x1.5555555555555p-2;
/// atan 多项式的归一化尺度（s = w/2 ⇒ w = 2s） [INTERNAL]
constexpr double kAtanScale = 2.0;
/// exp 的溢出门限（ln(DBL_MAX)） [INTERNAL]
constexpr double kExpOverflow = 709.782712893384;
/// exp 的下溢门限（ln(最小次正规数)） [INTERNAL]
constexpr double kExpUnderflow = -745.1332191019411;

/* ───────────────────────────────────────────────────────────────────────────
 * 切比雪夫系数表（离线生成；残差 ≤ 3.4e-23，见 R2）
 *
 * 约定：g(w) = c[0]/2 + Σ_{k≥1} c[k]·T_k(w)，w ∈ [-1,1]。
 * 生成脚本用 60 位 decimal 算术；系数表中被清零的奇次/偶次项在拟合区间上
 * 解析地为零（偶函数 / 奇函数），不是舍入噪声。
 * ──────────────────────────────────────────────────────────────────────── */

/// exp(w)，w ∈ [-1,1]（19 项，生成残差 3.3e-23） [INTERNAL]
constexpr double kExpCheb[19] = {
    2.53213175550401681235E+00, 1.13031820798497006919E+00, 2.71495339534076562948E-01,
    4.43368498486638035194E-02, 5.47424044209373229092E-03, 5.42926311913943782615E-04,
    4.49773229542951491684E-05, 3.19843646240199047710E-06, 1.99212480667279577240E-07,
    1.10367717255173438420E-08, 5.50589607967374744813E-10, 2.49795661698498246405E-11,
    1.03915223067857000685E-12, 3.99126335641440153379E-14, 1.42375801082565697623E-15,
    4.74092610256056437048E-17, 1.48018005677943015839E-18, 4.34991760699576585764E-20,
    1.20663556008258902648E-21
};

/// atanh(s)/s（s = w·s_max，s_max = 3−2√2；27 项，残差 2.3e-31） [INTERNAL]
constexpr double kLogCheb[27] = {
    2.00994472416198810549E+00, 1.58787638950370368649E-49, 4.99460929703109818290E-03,
    5.39563738395777801604E-49, 2.23658033419178461324E-05, 3.25601396498592575220E-49,
    1.19275852102742219173E-07, 4.47145225712592558187E-49, 6.92753587231874592303E-10,
    -2.54554063968148157853E-48, 4.23291471883351180139E-12, -7.79618355820977816675E-48,
    2.67500048797821279746E-14, -3.75538027720103674218E-48, 1.73151621868253259394E-16,
    1.72410324052444427344E-49, 1.14111698900317808194E-18, 2.05795647029518523980E-48,
    7.62595744136636766982E-21, 5.67131456660007383635E-48, 5.15351087844513227042E-23,
    8.93414683483474063399E-48, 3.51458010327024410068E-25, 1.81733376226525935713E-48,
    2.41514518625697720839E-27, -2.15729693555822233410E-48, 1.65872208782496987367E-29
};

/// sin(r)/r（r = w·(π/4)；19 项，残差 5.9e-28） [INTERNAL]
constexpr double kSinCheb[19] = {
    1.89954088313748958861E+00, -7.37807702628421007446E-50, -4.98404113370366635971E-02,
    -1.14900540278494729939E-48, 3.87713436152827320945E-04, -3.28476520931610496154E-48,
    -1.43058009193208966839E-06, -8.57899075365778907067E-48, 3.07365115544856712750E-09,
    -1.75625329174110529743E-47, -4.31836597422905919207E-12, -2.71527692697971558697E-47,
    4.27564995057781140227E-15, -3.12323661440651575684E-47, -3.14360719958006954471E-18,
    -3.47158114676302094241E-47, 1.78399682973605447659E-21, -3.74021029391411564147E-47,
    -8.05347184428281232675E-25
};

/// cos(r)（r = w·(π/4)；21 项，残差 4.1e-30） [INTERNAL]
constexpr double kCosCheb[21] = {
    1.70326382740961612683E+00, -1.22542523316761909210E-49, -1.46436644390836867569E-01,
    -1.41668536072676193889E-48, 1.92144931181464678933E-03, -3.98009649466314298244E-48,
    -9.96496848982930013270E-06, -8.75611711007057167234E-48, 2.75765956071873950115E-08,
    -1.27906716915402860045E-47, -4.73994980816484393614E-11, -1.93921956663683803954E-47,
    5.54954854148518295010E-14, -2.27461014729220022278E-47, -4.70970490651755622208E-17,
    -3.13314769686380955358E-47, 3.02989760807937337653E-20, -3.61667065014134283840E-47,
    -1.52841493427256909016E-23, -4.09086474001247602006E-47, 6.20952487430125824461E-27
};

/// atan(s)/s（s = w/2，w ∈ [-1,1] ⇒ |s| ≤ 1/2；41 项，残差 4.1e-28） [INTERNAL]
constexpr double kAtanCheb[41] = {
    1.92484730023841388302E+00, -7.77988441028780454337E-50, -3.63034802400962197666E-02,
    -1.67261047598536590315E-49, 1.22183358296331485114E-03, -7.30310919525365811549E-49,
    -4.88136855914671579618E-05, -2.46565222499302449971E-48, 2.12071529609869276832E-06,
    -5.24989250812682909253E-48, -9.68519230777710294315E-08, -9.32665023030248806109E-48,
    4.57243564049430203780E-09, -6.36585001210448821179E-48, -2.21039071840718670636E-10,
    -5.96528534829975575871E-48, 1.08767215144105943440E-11, -5.03624172641653688700E-48,
    -5.42651184611049995097E-13, -3.82833148294107325058E-48, 2.73740254510730532173E-14,
    -5.88705113068170713449E-48, -1.39341468346093024431E-15, -3.28905195539219502688E-48,
    7.14648522513403517244E-17, -3.03027212340580487653E-48, -3.68869221471506348346E-18,
    -3.10528128157156108670E-48, 1.91436708759071178484E-19, 3.23079118513097581801E-48,
    -9.98239913907018823064E-21, 9.95674863501892701122E-48, 5.22690725240432983913E-22,
    1.69149766344800972205E-47, -2.74690301836072091666E-23, 1.22455854917715599801E-47,
    1.44828638089084005231E-24, 1.32123402084533178804E-47, -7.65939217744796793676E-26,
    1.51003352137405895320E-47, 4.27591352904834410593E-27
};

/* ───────────────────────────────────────────────────────────────────────────
 * 基础助手
 * ──────────────────────────────────────────────────────────────────────── */

/// 就近取整（四舍六入五成双，**不依赖浮点环境**——不调用 nearbyint）
/// @param[in] v 待取整的实数
/// @return 最接近 v 的整数（半整数取偶）
/// @note 用 floor + 比较实现，避免 nearbyint 随舍入模式变化（03 篇 §6.2 的
///       "位级可复现"要求不依赖外部状态）。
inline double RoundNearest(double v)
{
    const double f = std::floor(v);
    const double diff = v - f;
    if (diff > 0.5) {
        return f + 1.0;
    }
    if (diff < 0.5) {
        return f;
    }
    const double half = f * 0.5;
    return (half == std::floor(half)) ? f : (f + 1.0);
}

/// Clenshaw 递推求切比雪夫级数
/// @param[in] c   系数表（约定 g = c[0]/2 + Σ_{k≥1} c[k]·T_k(w)）
/// @param[in] n   系数个数 − 1
/// @param[in] w   归一化变量 ∈ [-1,1]
/// @return g(w)
/// @note 递推的中间量 b_k 随系数衰减 ⇒ 求值舍入误差 ~ O(n·u·Σ|b|)。
inline double ChebEval(const double* c, int n, double w)
{
    double b1 = 0.0;
    double b2 = 0.0;
    for (int k = n; k >= 1; --k) {
        const double b0 = c[k] + ((2.0 * w) * b1) - b2;
        b2 = b1;
        b1 = b0;
    }
    return ((w * b1) - b2) + (0.5 * c[0]);
}

/// 由"条件数 + 截断余项"构造误差界
/// @param[in] cond  级数条件数 Σ|项| / |和|（E2 放大因子）
/// @param[in] trunc 截断余项的绝对上界
/// @param[in] value 求得的值
/// @return 误差界（`abs` 与 `rel` **各自独立**是上界：`abs` 界 `|真值 − 值| ≤ abs`、
///         `rel` 界 `|真值 − 值| ≤ rel·|值|`；调用方判定按 **D-22** **取宽松者**
///         ⇒ **有效上界 = max(abs, rel·|值|)**，03 篇 §3.1）
/// ⚠ 2026-10-24 订正（V-7 复核：原式与 D-22 组合语义冲突）：原写
///   `|真值 − 值| ≤ abs + rel·|值|`（**加法式**）—— 加法式比 D-22 的 max 式**更严**，
///   把它写成"本库承诺的精度"会与 03 篇 §3.1 的组合语义相悖 ⇒ ⇒ **改为 D-22 口径**。
/// @note 相对界 = u·cond：舍入误差按条件数放大后如实暴露（03 篇 §3.2 的 E2）。
inline XmErrBound SeriesBound(double cond, double trunc, double value)
{
    XmErrBound b;
    b.abs = trunc + (XM_REAL_EPSILON * cond * std::fabs(value));
    b.rel = XM_REAL_EPSILON * cond;
    return b;
}

/// 迭代/递推类算法的误差界（步数放大）
/// @param[in] steps 递推步数
/// @param[in] growth 每步的相对放大上界（≥ 1）
/// @param[in] value 结果
/// @return 误差界
/// @note 递推 n 步 ⇒ 误差放大 ~ n·u（11 篇 §4.4 的"递推步数必须计入误差界"）。
inline XmErrBound RecurBound(int steps, double growth, double value)
{
    const double g = XM_REAL_EPSILON * static_cast<double>(steps) * growth;
    XmErrBound b;
    b.abs = g * std::fabs(value);
    b.rel = g;
    return b;
}

/// 截断型（渐近展开）误差界：截断不可证 ⇒ 给估计量
/// @param[in] trunc 末项幅值（截断量的估计）
/// @param[in] value 结果
/// @return 误差界
/// @note 渐近路径的截断**不可证**（11 篇 §4.17）⇒ 该路径的认证级别只能是
///       XM_CERT_UNVERIFIED。
inline XmErrBound TruncBound(double trunc, double value)
{
    XmErrBound b;
    b.abs = trunc + (XM_REAL_EPSILON * std::fabs(value));
    b.rel = XM_REAL_EPSILON;
    return b;
}

/* ───────────────────────────────────────────────────────────────────────────
 * 自研超越函数内核
 * ──────────────────────────────────────────────────────────────────────── */

/// e^x（自研内核，禁调 libm——D-04）
/// @param[in] x 指数
/// @return e^x；x 超出双精度可表示范围时返回 +Inf / 0（溢出/下溢按 03 篇 §5.1）
/// @note 归约：k = round(x/(ln2/2))，r = x − k·(ln2/2)（Cody–Waite 高低分解）；
///       exp(r) 用 19 项切比雪夫多项式。
/// @note **2^(k/2) 的整数次幂问题**：归约以 ln2/2 为步长 ⇒ e^x = e^r·2^(k/2)，
///       而 k 为奇数时 2^(k/2) 不是 2 的整数次幂 ⇒ 拆成 2^((k−1)/2)·√2。
///       （少了这一拆分，exp 在 k 为奇数时会差一个 2^(1/2) 的因子。）
inline double Exp(double x)
{
    if (x > kExpOverflow) {
        return Inf();
    }
    if (x < kExpUnderflow) {
        return 0.0;
    }
    const double kd = RoundNearest(x * kInvLn2Half);
    const double r = (x - (kd * kLn2Hi)) - (kd * kLn2Lo);
    /* 系数表拟合的是 e^w（w ∈ [−1,1]）⇒ 直接以 r 代值（|r| ≤ ln2/4 ⊂ [−1,1]） */
    const double p = ChebEval(kExpCheb, 18, r);
    const int ki = static_cast<int>(kd);
    if ((ki % 2) == 0) {
        return std::ldexp(p, ki / 2);
    }
    return std::ldexp(p * kSqrt2, (ki - 1) / 2);
}

/// ln x（自研内核，禁调 libm——D-04）
/// @param[in] x 正实数
/// @return ln x；x ≤ 0 时返回 NaN（调用方须先做定义域判定）
/// @note 归约：frexp 得 m ∈ [1/2,1)，再折到 [√2/2, √2] ⇒ s = (m−1)/(m+1) 的
///       |s| ≤ 3−2√2 ≈ 0.1716 ⇒ atanh 级数的归一化多项式在该区间上残差 2.3e-31。
inline double Log(double x)
{
    int e = 0;
    double m = std::frexp(x, &e);
    if (m < kSqrtHalf) {
        m *= 2.0;
        e -= 1;
    }
    const double s = (m - 1.0) / (m + 1.0);
    const double w = s * kInvLogSMax;
    const double psi = ChebEval(kLogCheb, 26, w);
    const double lnM = (2.0 * s) * psi;
    return lnM + (static_cast<double>(e) * kLn2);
}

/// 三角归约的结果：余数 r 与象限
struct TrigArgs {
    double r;     ///< 归约到 [-π/4, π/4] 的余数
    int quadrant; ///< 象限（0..3）
};

/// 把 x 归约到 [-π/4, π/4] 并给出象限（Cody–Waite 两段 π/2）
/// @param[in] x 弧度
/// @return 归约结果
/// @note |x| < 2^20·(π/2) 时 `fn·kPi2Hi` 精确；更大时用两级归约（2^20 拆分）
///       ⇒ 覆盖 |x| ≲ 7e15；超出部分的精度按 03 篇 §5.1 由调用方通过误差界感知。
inline TrigArgs ReduceTrig(double x)
{
    const double fn = RoundNearest(x * kInvPi2);
    double r = 0.0;
    double quad = fn;
    if (std::fabs(fn) < 1048576.0) {
        r = (x - (fn * kPi2Hi)) - (fn * kPi2Lo);
    } else {
        const double n2 = RoundNearest(fn * 5.9604644775390625e-08); /* 2^-20 */
        const double f1 = fn - (n2 * 1048576.0);
        const double hi = x - (n2 * (1048576.0 * kPi2Hi));
        const double mid = hi - (n2 * (1048576.0 * kPi2Lo));
        r = ((mid - (f1 * kPi2Hi)) - (f1 * kPi2Lo));
        quad = f1;
    }
    TrigArgs out;
    out.r = r;
    const double q = quad - (4.0 * std::floor(quad * 0.25));
    out.quadrant = static_cast<int>(q);
    return out;
}

/// sin(x)（自研内核，禁调 libm——D-04）
/// @param[in] x 弧度
/// @return sin(x)
inline double Sin(double x)
{
    const TrigArgs a = ReduceTrig(x);
    const double w = a.r * kInvQuarterPi;
    const double s = a.r * ChebEval(kSinCheb, 18, w);
    switch (a.quadrant) {
    case 0:
        return s;
    case 1:
        return ChebEval(kCosCheb, 20, w);
    case 2:
        return -s;
    default:
        return -ChebEval(kCosCheb, 20, w);
    }
}

/// cos(x)（自研内核，禁调 libm——D-04）
/// @param[in] x 弧度
/// @return cos(x)
/// @note 象限 1/3 需要 sin(r) ⇒ **必须乘回 r**（kSinCheb 拟合的是 sin(r)/r，
///       不是 sin(r)）；象限 0/2 的 kCosCheb 拟合的已是 cos(r) ⇒ 不乘。
inline double Cos(double x)
{
    const TrigArgs a = ReduceTrig(x);
    const double w = a.r * kInvQuarterPi;
    const double c = ChebEval(kCosCheb, 20, w);
    switch (a.quadrant) {
    case 0:
        return c;
    case 1:
        return -(a.r * ChebEval(kSinCheb, 18, w));
    case 2:
        return -c;
    default:
        return a.r * ChebEval(kSinCheb, 18, w);
    }
}

/// atan(x)（自研内核，禁调 libm——D-04）
/// @param[in] x 实数
/// @return atan(x) ∈ [-π/2, π/2]
/// @note 归约分三档，**保证多项式自变量恒落在拟合区间 |w| ≤ 1**：
///       ① |x| ≤ 1/3：直接用 atan(x)/x 的拟合；
///       ② 1/3 < |x| ≤ 1：s = (x−1)/(x+1) ⇒ |s| ≤ 1/2；
///       ③ |x| > 1：atan(x) = ±(π/2 − atan(1/|x|))，落到 ②。
///       （②若不先对 |x| > 1 取倒数，s 会超出 1/2 ⇒ 多项式被外插，误差 ~1e-6。）
inline double Atan(double x)
{
    const double ax = std::fabs(x);
    double a = 0.0;
    if (ax <= kAtanDirectLimit) {
        a = ax * ChebEval(kAtanCheb, 40, kAtanScale * ax);
    } else if (ax <= 1.0) {
        const double s = (ax - 1.0) / (ax + 1.0);
        a = kHalfPi * 0.5 + (s * ChebEval(kAtanCheb, 40, kAtanScale * s));
    } else {
        a = kHalfPi - Atan(1.0 / ax);
    }
    return (x < 0.0) ? -a : a;
}

/* ───────────────────────────────────────────────────────────────────────────
 * Γ 函数族（Stirling 展开 + 递推平移）
 *
 * **为什么要自研**：贝塞尔 I/K 的级数、超几何的参数化简都要 Γ；调用 libm 的
 * `tgamma` 既破坏位级可复现（D-04），也不给出可陈述的误差来源。
 *
 * **算法**：平移到 z ≥ 20 后用 Stirling 展开
 *   logΓ(z) = (z−½)ln z − z + ½ln(2π) + Σ_{k≥1} B_{2k}/(2k(2k−1) z^{2k−1})
 * 截断到 B₁₆ 时首项被略项 ~1.4e-23（z = 20）⇒ 截断余项**远低于**双精度 eps。
 * Γ(x) 用**乘积形式** Γ(x) = Γ(z)/Π(x+k) 而非"log 域相减"——后者在
 * x → 0 时会做两个 O(40) 的数相减（相对精度掉到 ~1e-14），乘积形式没有这个问题。
 * ──────────────────────────────────────────────────────────────────────── */

/// B_{2k}/(2k)!（k = 1..20）[INTERNAL]
/// @note Euler–Maclaurin 修正项的系数：ζ(s) 的展开里出现的是 `B_{2k}/(2k)!` 而不是
///       `B_{2k}` 本身 ⇒ 直接存商，调用方无需再除阶乘（省一次溢出风险）。
/// @note **精确来源**：由 B_n 的递推 `B_n = −(1/(n+1))·Σ_{k<n} C(n+1,k)·B_k` 在
///       **有理数（fractions）** 上精确求值后再转 double ⇒ 每个值都是该有理数的
///       **正确舍入 double**（不是十进制文本的转换结果）。
/// @note ⚠ **这不是 Bernoulli 数的副本**（28 篇 D-30 rev2 ②）：本表是**派生系数**
///       `B_{2k}/(2k)!`，不是 `B_{2k}` 本身；且 k = 18、20 对应的 B₃₆、B₄₀ **超出
///       L1 当前可表示范围** ⇒ 替调要么给 L1 新增公共入口（违反 D-32「不得扩公共面」）、
///       要么在 L7 现场折算（双舍入 ⇒ 实测 9 项中 2 项差 1 ULP ⇒ 位级结果会变）
///       ⇒ **保留在 L7**，且**不得**再当"Bernoulli 数副本"收敛。
constexpr double kBernoulliFact[21] = {
    0.0,
    8.33333333333333287e-02,  -1.38888888888888894e-03, 3.30687830687830710e-05,
    -8.26719576719576754e-07, 2.08767569878681002e-08, -5.28419013868749322e-10,
    1.33825365306846789e-11,  -3.38968029632258272e-13, 8.58606205627784517e-15,
    -2.17486869855806192e-16, 5.50900282836022953e-18, -1.39544646858125223e-19,
    3.53470703962946728e-21,  -8.95351742703754628e-23, 2.26795245233768293e-24,
    -5.74479066887220246e-26, 1.45517247561486496e-27,  -3.68599494066531029e-29,
    9.33673425709504507e-31,  -2.36502241570062995e-32};

/* ───────────────────────────────────────────────────────────────────────────
 * DD 指数 / Γ 助手（**Bessel / Hypergeometric / 椭圆 / 指数积分共用**）
 *
 * **为什么要 DD**：本层最深的一处精度陷阱是"log 域的指数放大"——
 * 若先把 log 取整到 double 再取指数，指数的**绝对**舍入误差 |e|·u 会被 exp
 * 原样放大成**相对**误差（e = 39 时约 39u ≈ 20 ulp）。实测：旧的 double 路径
 * 下 `Gamma(1.0)` 给的是 0.99999999999999734（**偏 12 ulp**）⇒ 贝塞尔四族的
 * 每一个值都继承了这 12 ulp（实测 BesselJ(0, 0.125) 偏 24 ulp）。
 * ⇒ 走 DD 路径（log|Γ| 在 DD 里算 ⇒ 绝对误差 1e−30 量级）后，放大消失。
 * ──────────────────────────────────────────────────────────────────────── */

/// DD 对数的**绝对**误差上界
/// @note **推导**（不是拍脑袋的常数）：LogKernel 的级数在 |s| <= 0.1716 上截断于
///       s^45/45 <= 1.1e−35；DD 运算的舍入 ~|log x|·2^−105；e·ln2 用三段 ln2
///       （合计 159 位）⇒ 归约误差 |e|·2^−158。三项合起来 <= 1e−30。
///       **实测**：MPFR 256 位逐点，最大绝对误差 9.07e−32 @ x=168。
constexpr double kLogDdAbsError = 1.0e-30;

/// DD Γ 的相对误差上界
/// @note **来源**：Γ 族的 log Γ 级数系数 ζ(k) 的 lo 段只到 2^−58 量级 ⇒
///       log|Γ| 的绝对误差 ~1e−18 ⇒ Γ 的相对误差同量级。
///       **实测**：MPFR 256 位逐点，最大相对误差 3.41e−18 @ x=0.4。
constexpr double kGammaDdRelError = 1.0e-17;

/// "DD 指数 + 正确舍入 exp"的相对误差上界
/// @note 正确舍入 exp 的界是 0.5·ulp（相对 <= 2^−53）+ 末位一次舍入 (u)
///       + (1+lo) 的一次舍入（|lo|·u <= 1e−32）⇒ 取 4u 覆盖。
constexpr double kExpDdRelError = 4.0 * XM_REAL_EPSILON;

/// DD exp 核在 **|x| <= 700** 上的相对误差上界
/// @note **推导**：归约用三段 ln2（合计 159 位）⇒ 误差 |x|·2^−158 <= 2.6e−45；
///       Taylor 截断 (ln2/2)^25/25! = 1.9e−37；DD 舍入 ~100 次 × 2^−105 ≈ 3e−29。
///       三项合起来 <= 1e−28。**实测**：MPFR 256 位逐点，最大相对误差 4.11e−30。
/// @note 与 `XmI_Elementary.hpp` 的不变量（"|x| <= 2^60 上 <= 2^−30"）**不矛盾**：
///       那是**总线级**的宽区间数字，本处是**窄区间**上的更紧推导。
constexpr double kExpDdRelTight = 1.0e-28;

/// exp(e)：e 为 **DD 指数**
/// @param[in]  e        DD 指数
/// @param[out] value    结果（成功时写入；失败时不写）
/// @param[out] relUpper 相对误差上界（成功时写入；失败时不写）
/// @return 状态码
/// @retval XM_OK        成功
/// @retval XM_NUMERIC   结果溢出
/// @note **拆 hi/lo 的理由**：exp(e) = exp(e_hi)·exp(e_lo) ≈ exp(e_hi)·(1 + e_lo)，
///       而 |e_lo| <= 2^−53·|e_hi| ⇒ 被丢掉的是 e_lo²/2 <= 1e−32（相对）⇒
///       **log 域的指数放大被彻底消除**。exp(e_hi) 走公共入口 `XmSpecial_Exp`
///       （正确舍入档，界 0.5·ulp）。
inline XmStatus ExpFromDd(const xm::special::Dd& e, double* value, double* relUpper)
{
    const double hi = e.hi + e.lo;
    const double lo = (e.hi - hi) + e.lo;
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};
    const XmStatus st = XmSpecial_Exp(hi, &v, &eb);
    if (st != XM_OK) {
        return st;
    }
    *value = v * (1.0 + lo);
    *relUpper = kExpDdRelError;
    return XM_OK;
}

/// Γ(x)：**DD 路径**（log|Γ(x)| 在 DD 里算 ⇒ 无 log 域的指数放大）
/// @param[in]  x        自变量（**不得**为 0 或负整数——Γ 在那里有极点）
/// @param[out] value    结果（含符号；成功时写入；失败时不写）
/// @param[out] relUpper 相对误差上界（成功时写入；失败时不写）
/// @return 状态码
/// @retval XM_OK        成功
/// @retval XM_BAD_PARAM x 为 NaN
/// @retval XM_DOMAIN    x 为 0 或负整数（Γ 的极点）
/// @retval XM_NUMERIC   结果溢出或中间量非有限
/// @note 相对误差 = 正确舍入 exp 的 0.5 ulp + DD 对数的绝对误差（经指数放大后
///       仍 <= |log Γ|·1e−30，可忽略）+ ζ 系数表的 1e−17。
inline XmStatus GammaPrecise(double x, double* value, double* relUpper)
{
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(x)) {
        return (x > 0.0) ? XM_NUMERIC : XM_DOMAIN;
    }
    if ((x <= 0.0) && (RoundNearest(x) == x)) {
        return XM_DOMAIN;  /* Γ 的极点：值不存在（03 篇 §5.1） */
    }
    int sign = 1;
    double amp = 1.0;
    const xm::special::Dd lg = xm::special::ddLGammaAny(x, &sign, &amp);
    if (!Xm_IsFinite(lg.hi) || !Xm_IsFinite(lg.lo)) {
        return XM_NUMERIC;
    }
    double g = 0.0;
    double rel = 0.0;
    const XmStatus st = ExpFromDd(lg, &g, &rel);
    if (st != XM_OK) {
        return st;
    }
    *value = (sign < 0) ? -g : g;
    *relUpper = rel + kGammaDdRelError;
    return XM_OK;
}

/// Γ(x)（x > 0）[INTERNAL]
/// @param[in] x 正实数
/// @return Γ(x)；上溢时返回 +Inf（由调用方按 03 篇 §5.1 判 XM_NUMERIC）
/// @note **rev3：改走 DD 路径**（旧路径是 double 的 Stirling 乘积形式，实测
///       Γ(1.0) 给的是 0.99999999999999734 ⇒ **偏 12 ulp** ⇒ 贝塞尔四族的
///       每一个值都继承了那 12 ulp）。新路径的相对误差 ~1e−16 量级。
inline double Gamma(double x)
{
    double v = 0.0;
    double rel = 0.0;
    if (GammaPrecise(x, &v, &rel) != XM_OK) {
        return Inf();
    }
    return v;
}

/// asinh(x) = ln(x + √(x²+1)) [INTERNAL]
/// @param[in] x 实数
/// @return arcsinh(x)
/// @note **实现**：单次 `Log` + `std::sqrt`（**允许**：`std::sqrt` 是 03 篇 §6.2
///       的白名单函数；`std::log` **禁** ⇒ 用层内自研 `Log`）。
/// @warning **精度：绝对误差 ≤ 1 ulp（实测）**，**不是**高精度函数。
///       实测（负责人独立探针 `build/wave/owner/lggamma_probe.cpp`，对 MPFR
///       `mpfr_asinh`，探针自带已知答案自检 + 1 ulp 阴性对照）：x ∈ {0, 0.25,
///       0.5, 1, 2, 5, 10, 50, 100} 上的绝对误差为 **0…1.110e−16**
///       （x = 0.25 处 2.776e−17，x = 1.0 处 1.110e−16，其余点**逐位相同**）。
///       ⇒ **用法约束**：本函数只可作 ① **初值**（后续须用 DD 牛顿精化，
///       见 `BesselAsinhDd`）② **界/截断点**（如 Bessel 尾项的 `t_max`）
///       ③ **相消量**（如 K 族的峰值标定，误差在装配时相消）。
///       ⚠ **不得**把本函数的输出直接送进**乘性链路**：`asinh` 的绝对误差 δt
///       经 `e^{2νt}` 放大成 `2ν·δt` 的相对误差（ν = 3、x = 1 处实测
///       2ν·δt = 6.66e−16 ≈ **6 ulp**）⇒ 必须走 DD 路径。
inline double Asinh(double x)
{
    return Log(x + std::sqrt((x * x) + 1.0));
}

/* ───────────────────────────────────────────────────────────────────────────
 * Gauss–Legendre 求积（**L6 公共入口的薄适配层**，D-26）
 *
 * **为什么不再自带一份生成器**（D-26 裁定）：Gauss–Legendre 规则属"通用数值方法"
 * ⇒ 归 L6；L7 只是使用者 ⇒ 层内**不得**有第二份节点生成实现（10 篇锚点 20 后半
 * 「L7 内无第二份节点生成实现」；00 篇 §3.2 的单一实现点原则）。
 * ⇒ 本适配层只做一件事：把 L6 给出的 **[−1,1] 上的节点与权**映射到任意区间
 *   [a,b]：`∫_a^b f(t)dt = (b−a)/2 · Σ_i w_i·f(mid + (b−a)/2·x_i)`。
 *   **节点与权本身由 L6 生成**（`XmNumeric_GaussLegendreRule`）⇒ 层内无第二份。
 *
 * **节点现算、不做全局缓存**：静态可变状态被禁（22 篇 §5）⇒ 每次调用现算
 * 节点（代价与一次求积同量级，可忽略）。
 *
 * **误差用"两个阶数的差"估计**：Gauss–Legendre 对解析被积函数是谱收敛 ⇒
 * |I_{2n} − I_n| 是截断误差的可靠**估计**（不是可证上界）⇒ 认证级别只能是
 * XM_CERT_UNVERIFIED（11 篇 §4.17）。
 * ──────────────────────────────────────────────────────────────────────── */

/// 本适配层的节点数上限（栈上定长缓冲；超过即判坏参数，**不静默截断**）
/// @note L6 公共入口的上限是 1024（O(n²) 特征向量工作区），本层取 64：
///       本层的调用点只用 8 / 16 阶（粗档与细档），64 已是 4 倍余量；
///       再大则栈上缓冲无谓地变大（热路径）。
constexpr int kQuadMaxNodes = 64;

/// Gauss–Legendre 求积（L6 公共入口的适配层）
/// @tparam F 被积函数类型（可调用对象）
/// @param[in] f 被积函数
/// @param[in] a 区间左端
/// @param[in] b 区间右端
/// @param[in] n 节点数（1 ≤ n ≤ kQuadMaxNodes）
/// @param[out] integral 积分近似值（成功时写入；**失败时不写**，22 篇 §3.1）
/// @return 状态码
/// @retval XM_OK         成功
/// @retval XM_BAD_PARAM  出参为空指针，或 n 越界
/// @retval XM_NUMERIC    L6 侧节点生成失败（特征分解未收敛）
template <class F>
XmStatus QuadGaussLegendre(F f, double a, double b, int n, double* integral)
{
    if ((integral == nullptr) || (n < 1) || (n > kQuadMaxNodes)) {
        return XM_BAD_PARAM;
    }
    double x[kQuadMaxNodes];
    double w[kQuadMaxNodes];
    XmErrBound err{0.0, 0.0};
    /* 节点与权由 L6 生成（D-26 的唯一实现点）；失败时**不写**本函数的出参 */
    const XmStatus st = XmNumeric_GaussLegendreRule(static_cast<int32_t>(n), x, w, &err);
    if (st != XM_OK) {
        return st;
    }
    const double half = 0.5 * (b - a);
    const double mid = 0.5 * (b + a);
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        sum += w[i] * f(mid + (half * x[i]));
    }
    *integral = half * sum;
    return XM_OK;
}

/// 两阶 Gauss–Legendre 之差给出的截断误差**估计**
/// @param[in] coarse n 阶结果
/// @param[in] fine   2n 阶结果
/// @return |fine − coarse|（估计值，非可证上界）
inline double QuadErrorEstimate(double coarse, double fine)
{
    return std::fabs(fine - coarse);
}

} /* namespace sp */
} /* namespace xm */

#endif /* XMATH_SPECIAL_CONSTANTS_XMI_SPECIALCOMMON_H */
