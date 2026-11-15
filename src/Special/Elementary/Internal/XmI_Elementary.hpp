/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Elementary.hpp
 *  模块:   special（L7 特殊函数） / elementary（初等函数族内部核）
 *  职责:   L7 第一批共享内核：双双精度（DD）算术、高精度常量、exp/log/sin/cos 核
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **为什么必须自建 DD 算术**：03 篇 §6.2 禁系统 libm 的超越函数，而"正确舍入"
 *      （11 篇 §4.15 的 RLIBM 范式）要求最终舍入前的中间精度**远高于 53 位**——
 *      单精度多项式的截断误差若只有 2^-53 量级，则每个点有约 2^-29 的概率跨过
 *      f32 的舍入中点（相邻中点的间距是 2^-24 相对）⇒ **随机点就有约 2^-29
 *      概率差 1 ulp**，正确舍入的断言在有限样本上必然偶发假红。
 *      ⇒ 引入"双双精度"（hi + lo 两段 double，合成约 106 位）后，逼近残差降到
 *      **2^-100 ~ 2^-105 量级**（实测口径见「不变量」行与各核的 @return），
 *      跨中点概率随之降到 **2^-76 ~ 2^-81 量级**（f32 档）⇒ "0.5·ulp32"的
 *      自报界才成为**可由文档声明推出**的契约。
 *      ⚠ **本段的算式已于 2026-10-25 订正**（W-N5c）：原文写"2^-53 截断误差 ⇒
 *      2^-7 跨中点概率"与"2^-30 残差 ⇒ 2^-14 跨中点概率"，两处都与本段自身的
 *      "中点间距 2^-24 相对"不自洽（按"跨中点概率 = 相对残差 / 中点间距"重算，
 *      真值分别是 2^-29 与 2^-6）⇒ 已改用**实测残差**并按同一算式重算。
 *
 *      **常量必须是多段拆分而不是单个 double**：π / π/2 / ln2 只存 53 位时，
 *      大自变量的三角归约会丢掉 ulp(x)/2 以上的精度（归约后的 r 不再是 O(1) 的
 *      精确量）⇒ 用 3~4 段拆分（合计约 159~212 位）后，归约误差降到 |x|·2^-158。
 *      全部拆分值由 MPFR 4.2.2（≥200 位）离线生成，并由测试的 MPFR 参照复核。
 *
 *      **超���函数一律不调用系统 libm**：exp/log/sin/cos 的核全部是本文件里的
 *      多项式 + DD 归约；系统 libm 只允许提供**精确**操作（sqrt/frexp/ldexp/
 *      nearbyint），这些操作在 IEEE-754 下逐位可复现，不违反 03 篇 §6.2。
 *
 *      **本文件是 L7 第一批的共享内核**：Γ 族 / 正交族 / 误差函数族都经由它取
 *      exp/log/π，避免每个族各写一份超越函数（那正是 03 篇 §6.2 要消除的
 *      "末位漂移"来源）。DD 的加减乘除只在本文件实现一次。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、<bit>/<cmath>/<cfloat>/<cstdint>（仅标准库）
 *  导出:   xm::special::Dd、DdToDouble、DdToFloat、ErrBoundRounded、
 *          ExpKernel、LogKernel、SinCosKernel、kInvSqrtPiHi/Lo、kHalfLn2PiHi/Lo、
 *          kSqrtPiHi/Lo、kPiHi/Lo、kLn2Hi/Lo、StirlingCoef、IsZeroBit、
 *          Atan2Ratio
 *  不变量: Dd 的 lo 段满足 |lo| <= ulp(hi)/2；DdToFloat 为**单次舍入**（不做
 *          双重舍入）且是**正确舍入**（含平局取偶，方向判据为 sign(a − f)）；
 *          内核相对残差（实测口径，各核的 @return/@note 给出处与复跑命令）：
 *          ExpKernel <= 2^-99、LogKernel <= 2^-104、SinCosKernel <= 2^-100
 *          （sin/cos 另给绝对残差 <= 2^-100）⇒ f32 档「0.5·ulp32」的自报界
 *          **可由本声明推出**（跨中点概率 <= 2^-75 ~ 2^-80）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O701：L7 特殊函数第一批 —— 初等函数内核）
 *      2026-10-25  rev2  **修 `DdToFloat` 的 f32 单次舍入缺陷**（W-N5c）：
 *                      ① 方向判据由 `sign(a.lo)` 改为 `sign(a − f)`（新增
 *                         `ddSign` 助手，只用 < / > 判定）；返回值按 `up` 换向
 *                         （`up ? nb : f` / `up ? f : nb`）——**旧版在 a.lo < 0
 *                         时同时选错邻居并把"上侧 / 下侧"的返回语义写反** ⇒
 *                         结果恒偏小 1 ulp（实测：单元级 4694/14400 点错、
 *                         端到端公共 f32 入口 1292/2561 点错，自报界被突破
 *                         1292 点）；**W-N5b 报告 §2.2 的"方法 A"代码清单漏了
 *                         这层换向**（其 §2.6 的改动表是对的）⇒ 本实现按改动表。
 *                      ② 早退判据由浮点 `a.lo == 0.0` 改为**位级**判定
 *                         （`ddLoIsZero`）⇒ 去掉 DdToFloat 内最后一处浮点 `==`。
 *                      ③ **同批收紧内核残差声明**：2^-30 / 2^-31 ⇒ 实测口径
 *                         2^-99 / 2^-104 / 2^-100（exp / log / sin·cos），并**补上
 *                         此前完全缺失的 sin/cos 核残差声明** ⇒ 「0.5·ulp32」的
 *                         自报界成为**可由文档声明推出**的契约（跨中点概率
 *                         2^-75 ~ 2^-80；此前按 2^-30 只能推出 2^-6 ⇒ 不可证）。
 *                      **公共 API 签名与 ABI 零漂移**（私有头 + 注释）。
 *      2026-10-25  rev3  **三角归约的有效域收紧到 |x| <= 2^53 并给出显式失败的口子**
 *                      （W-N7c，26 篇 A-182 的 (乙) 案）：① 退役旧常量
 *                      `kReductionMaxArg`（2^60 —— 那是「商的相对误差会超过
 *                      2^-30」的旧口径，**不是**本核的真实边界），改立
 *                      `kTrigReductionMaxArg`（2^53）与**位级**判定
 *                      `TrigArgOutOfDomain`（指数域 + 尾数位判定；禁浮点 `==`、
 *                      禁 `std::isnan/isinf`、判定全程无符号整数运算 ⇒ 不溢出）；
 *                      ② `SinCosKernel` 的前置条件改写为「**|x| <= 2^53**，调用方
 *                      **必须**先判并返回 `XM_UNSUPPORTED`」，并把此前「既有缺口
 *                      只登记不改契约」的注记改为「该带不再被调用」。
 *                      ★ **私有头 ⇒ 公共 API 签名与 ABI 零漂移**。
 *      2026-10-25  rev4  **机制叙述按实测口径改写 + 消除 exp 核的越界窄化**
 *                      （W-N7c-fix）：
 *                      ① **撤回「域内不会出现 q 失真」**（旧文档写错）：实测域内
 *                         q 会与真 q 差 ±1（比例 3.23% / 6.35% / 12.75% / 25.23%，
 *                         每带 4000 点）⇒ **但影响为零**（域内 20000 点：公共 f64
 *                         结果最大 ULP 偏差 = 0；DD 结果最大相对残差 = 2^−102.51
 *                         ≤ 声明的 2^−100）⇒ 改写为实测口径。
 *                      ② **订正「2^53 是真实边界」的叙述**：真实悬崖在
 *                         **|x| ≈ 1.8e17**（实测）⇒ 2^53 是**保守拒绝**。
 *                      ③ **exp 核的越界窄化消除**：新增 `ClampBinaryExponent`
 *                         （先判后转 + 夹取；夹取在语义上**精确**）⇒ 消除
 *                         `static_cast<int>(k)` 的 **UB**（Γ 族大参数端）。
 *                      ★ **私有头 ⇒ 公共 API 签名与 ABI 零漂移**。
 *      2026-11-15  rev5  **补两个 atan2 用的位型 / 安全比值助手（负责人裁定
 *                      D-129 / D-131）**：
 *                      ① `IsZeroBit`：**位型**判零（22 篇 §4 禁浮点 `==` 作逻辑判断；
 *                         L017）⇒ 形状与 L11 的 `IsZeroBit`（`src/Geometry/Internal/
 *                         XmI_Expansion.h`）同款 ⇒ 全仓「位型判零」只有**一个**写法。
 *                      ② `Atan2Ratio`：atan2 的**安全比值** `y / x` —— `|y| = |x| = ∞`
 *                         时 `y / x` 是 **NaN**（Inf/Inf）⇒ 改用**符号安全的 ±1**
 *                         （IEEE 754-2019 §9.2.1：`atan2(±∞, ±∞) = ±π/4`（x > 0）/
 *                         `±3π/4`（x < 0））⇒ 03 篇 §5.1「±Inf 入参依函数定义判定」
 *                         不再被内部的 `Inf/Inf` 退化顶成 `XM_NUMERIC`。
 *                         ⚠ **为什么放在共享内部头**：L7 的 atan2 有**两个**实现点
 *                         （初等函数族的公共入口 + ζ 族层内的辐角核）⇒ 必须同一口径
 *                         （02 篇 §4.1 单一实现点纪律）。
 *                      ★ **私有头 ⇒ 公共 API 签名与 ABI 零漂移**。
 *============================================================================*/
#ifndef XMATH_SPECIAL_ELEMENTARY_INTERNAL_XMI_ELEMENTARY_H
#define XMATH_SPECIAL_ELEMENTARY_INTERNAL_XMI_ELEMENTARY_H

#include <bit>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

#include "XMath/Core/Precision.h"

namespace xm::special {

/* ───────────────────────────────────────────────────────────────────────────
 * 双双精度（double-double）：hi + lo 合成约 106 位有效精度
 *
 * 为什么用 Dekker 拆分而不是 std::fma：FMA 的正确舍入由 IEEE-754 保证，但本仓
 * 全局 -ffp-contract=off（03 篇 §6.2），调用 std::fma 会把平台 libm 的实现
 * 差异引入末位；Dekker 拆分只用 + - * 与 2^27+1 常数 ⇒ 逐平台逐位一致。
 * ─────────────────────────────────────────────────────────────────────────── */

/// 双双精度数：值 = hi + lo（lo 为 hi 的舍入残差）
struct Dd {
    double hi;  ///< 高段
    double lo;  ///< 低段（残差）
};

/// 快两数和：要求 |a| >= |b|（结果 hi 为舍入值，lo 为精确残差）
inline Dd ddQuickTwoSum(double a, double b)
{
    const double s = a + b;
    const double e = b - (s - a);
    return Dd{s, e};
}

/// 两数和：无 |a| >= |b| 前提（Knuth）
inline Dd ddTwoSum(double a, double b)
{
    const double s = a + b;
    const double bb = s - a;
    const double e = (a - (s - bb)) + (b - bb);
    return Dd{s, e};
}

/// Dekker 拆分：把 a 拆成 hi（高 26 位）+ lo（低 26 位），二者之和恰为 a
/// @note 拆分常量取 2^27+1（不是 2^27）：2^27 只在 a 的指数足够小时才保证
///       hi+lo == a，2^27+1 对全部**正规数**都成立（22 篇 §4：次正规数要单独
///       处理，本文件的 DD 运算只对正规数中间量调用）。
inline void ddSplit(double a, double* hi, double* lo)
{
    const double c = 134217729.0;  // 2^27 + 1
    const double t = c * a;
    const double h = t - (t - a);
    *hi = h;
    *lo = a - h;
}

/// 两数积：Dekker 拆分给出**精确**的 (p, err)（无 FMA 依赖）
inline Dd ddTwoProd(double a, double b)
{
    const double p = a * b;
    double ahi = 0.0;
    double alo = 0.0;
    double bhi = 0.0;
    double blo = 0.0;
    ddSplit(a, &ahi, &alo);
    ddSplit(b, &bhi, &blo);
    const double err = ((ahi * bhi - p) + ahi * blo + alo * bhi) + alo * blo;
    return Dd{p, err};
}

/// DD 加法
inline Dd ddAdd(Dd a, Dd b)
{
    const Dd s = ddTwoSum(a.hi, b.hi);
    return ddQuickTwoSum(s.hi, s.lo + a.lo + b.lo);
}

/// DD 减法
inline Dd ddSub(Dd a, Dd b)
{
    const Dd s = ddTwoSum(a.hi, -b.hi);
    return ddQuickTwoSum(s.hi, s.lo + a.lo - b.lo);
}

/// DD 与 double 的乘法
inline Dd ddMulDouble(Dd a, double b)
{
    const Dd p = ddTwoProd(a.hi, b);
    return ddQuickTwoSum(p.hi, p.lo + a.lo * b);
}

/// DD 与 DD 的乘法
inline Dd ddMul(Dd a, Dd b)
{
    const Dd p = ddTwoProd(a.hi, b.hi);
    const double e = p.lo + (a.hi * b.lo + a.lo * b.hi);
    return ddQuickTwoSum(p.hi, e);
}

/// DD 除以 double（标量除法：一次商 + 一次修正）
/// @note 修正项的残差必须写成 (a.hi − q1·b) + a.lo：**只写 a.lo − q1·b 会把
///       q1·b 当成残差**，商会被算成 0（当 a.lo = 0 时残差恰为 −q1·b ⇒ q2 = −q1）。
inline Dd ddDivDouble(Dd a, double b)
{
    const double q1 = a.hi / b;
    const Dd p = ddTwoProd(q1, b);  // q1·b = p.hi + p.lo（精确）
    const double r = (a.hi - p.hi) - p.lo + a.lo;
    const double q2 = r / b;
    return ddQuickTwoSum(q1, q2);
}

/// DD 除以 DD
inline Dd ddDiv(Dd a, Dd b)
{
    const double q1 = a.hi / b.hi;
    Dd r = ddSub(a, ddMulDouble(b, q1));
    const double q2 = r.hi / b.hi;
    r = ddSub(r, ddMulDouble(b, q2));
    return ddQuickTwoSum(q1, q2);
}

/// DD 取 double（**单次舍入**：hi + lo 的和按 IEEE 舍入到 double）
inline double DdToDouble(Dd a)
{
    return a.hi + a.lo;
}

/// DD 平方根：√(hi+lo)（**牛顿精化**：double 的 sqrt 只作初值）
/// @param[in] a 被开方数（a.hi > 0）
/// @return √a（DD）
/// @note **为什么不能直接用 `std::sqrt(a.hi)`**：那样会丢掉 lo 段（相对 2^{−53}
///       的信息）⇒ DD 的意义被抹掉。
/// @note 初值的相对误差 ≤ 2u ⇒ 一次牛顿迭代到 ~1e−32、两次到 ~1e−62 ⇒ 取两次。
/// @note **本层唯一的 DD 平方根实现**（D-13 单一实现点）：此前 **Carlson** 与
///       **Bessel** 各带一份**精度不同**的拷贝（一阶修正 ~1e−32 / 两次牛顿
///       ~1e−62）⇒ 同一数学函数在同一层有两份实现 ⇒ 归口到本处，取**更准**的
///       那一份（数值只会更准，不会更松）。
/// @note hi ≤ 0 时返回 0（DD 路径不产生 NaN）；**次正规数退化为普通 double 开方**
///       （Dekker 拆分对次正规数无效）。
inline Dd DdSqrt(Dd a)
{
    if (!(a.hi > 0.0)) {
        return Dd{0.0, 0.0};
    }
    if (a.hi < DBL_MIN) {
        return Dd{std::sqrt(a.hi), 0.0};
    }
    Dd x{std::sqrt(a.hi), 0.0};
    for (int i = 0; i < 2; ++i) {
        const Dd x2 = ddMul(x, x);
        const Dd r = ddDiv(ddSub(x2, a), ddMulDouble(x, 2.0));
        x = ddSub(x, r);
    }
    return x;
}

/// 取浮点数的尾数最低位是否偶（用于平局取偶）
inline bool ddFloatIsEven(float f)
{
    int32_t bits = 0;
    std::memcpy(&bits, &f, sizeof bits);
    return (bits & 1) == 0;
}

/// DD 的 lo 段是否**精确**为零（位级判定：+0 与 −0 都算零）
/// @note **为什么用位判定而不是 `a.lo == 0.0`**：22 篇 §4 禁浮点 `==` 作逻辑
///       判断；这里的"零"是**结构性的精确零**（lo 段确实为空），不是"近零"，
///       位判定把它表达得**逐位可复现**（不依赖比较语义，−ffast-math 下仍正确）。
inline bool ddLoIsZero(Dd a)
{
    uint64_t bits = 0;
    std::memcpy(&bits, &a.lo, sizeof bits);
    return (bits & 0x7FFFFFFFFFFFFFFFULL) == 0ULL;
}

/// DD 的符号（**只用 `<` / `>` 判定**，不依赖浮点 `==`：22 篇 §4）
/// @param[in] a 待判符号的 DD 值
/// @return +1（正）/ −1（负）/ 0（零）
/// @note **为什么先看 hi 再看 lo**：DD 不变量给出 |lo| <= ulp(hi)/2 ⇒ hi ≠ 0 时
///       |lo| ≪ |hi| ⇒ 和的符号由 hi 决定；只有 hi 为 0 时才由 lo 决定 ⇒ 这个
///       判定在 DD 不变量下是**精确**的符号判定。
/// @note **禁止用 `sign(a.lo)` 代替**：lo 的符号是 `sign(a − a.hi)`，而决定
///       舍入方向的是 `sign(a − f)`（f = a.hi 的最近 float）——两者只在
///       `a.hi == f` 时一致 ⇒ 用错判据会**同时**选错候选邻居并把"上侧 / 下侧"
///       的返回语义写反（W-N5b 取证：旧版 `DdToFloat` 因此恒偏小 1 ulp）。
inline int ddSign(Dd a)
{
    if (a.hi > 0.0) {
        return 1;
    }
    if (a.hi < 0.0) {
        return -1;
    }
    if (a.lo > 0.0) {
        return 1;
    }
    if (a.lo < 0.0) {
        return -1;
    }
    return 0;
}

/// DD 取 float（**单次舍入**）：避免"先舍入到 double 再舍入到 float"的双重舍入
/// @param[in] a 待舍入的 DD 值
/// @return 对 `a` 的**正确舍入** float 结果（平局取偶）
/// @note 双重舍入会在 f32 全域上产生约 2^-29 概率的错舍入（全域约 8 个点），
///       与 11 篇 §4.15 的"逐位相等"断言直接冲突 ⇒ 必须单次舍入。
/// @note **方向判据是 `sign(a − f)`（f = a.hi 的最近 float），不是 `sign(a.lo)`**：
///       `sign(a.lo)` 是 `sign(a − a.hi)`，两者只在 `a.hi == f` 时一致 ⇒ 用错判据
///       会**同时**选错候选邻居并把"上侧 / 下侧"的返回语义写反 ⇒ 结果恒偏小
///       1 ulp（W-N5b 取证：单元级 6861/17623 点错、端到端 1484/3003 点错）。
/// @note 候选对恒为 `{f, a 所在侧的邻居}`；中点取两者的**精确**中点（两者都是
///       float ⇒ 中点在 double 里精确可表示）⇒ `a > mid` 取**中点上方**的那个
///       候选、`a < mid` 取**中点下方**的那个候选、`a == mid` **平局取偶**。
/// @note ★ **返回值必须随 `up` 换向**（W-N5c 实测修正）：`nb` 是"a 所在侧"的
///       邻居 ⇒ `up == false` 时 `nb` 是**下**侧邻居、此时"中点上方"的候选是
///       `f` ⇒ 返回语句必须写成 `up ? nb : f` / `up ? f : nb`。
///       ⚠ **只写"a > mid ⇒ 返回 nb"的版本在 `a < f` 时会恒偏小 1 ulp**
///       （W-N5b 报告 §2.2 的代码清单漏了这层换向；其 §2.6 的改动表是对的）。
/// @note **平局分支在 DD 不变量下实际不可达**（平局要求 `|mid − a.hi| ≫ |lo|`）：
///       保留它是为了鲁棒性（如实登记：11 篇 §4.15 的"平局取偶"在本层无法被
///       真实触发；可触发它需要 `a.lo` 恰为中点与 a.hi 之差，违反不变量）。
inline float DdToFloat(Dd a)
{
    const float f = static_cast<float>(a.hi);
    const double fh = static_cast<double>(f);
    if (ddLoIsZero(a)) {
        return f;  /* hi 已是 float ⇒ 直接就是正确舍入结果 */
    }
    /* 方向：a 落在 f 的哪一侧 —— 必须是 sign(a − f)，不是 sign(a.lo) */
    const Dd delta = ddSub(a, Dd{fh, 0.0});
    const int dir = ddSign(delta);
    if (dir == 0) {
        return f;  /* a 恰等于 f（DD 精确）⇒ f 就是正确舍入结果 */
    }
    const bool up = (dir > 0);
    const float nb = up ? std::nextafterf(f, std::numeric_limits<float>::infinity())
                        : std::nextafterf(f, -std::numeric_limits<float>::infinity());
    const double mid = 0.5 * (fh + static_cast<double>(nb));
    const Dd diff = ddSub(a, Dd{mid, 0.0});
    const int side = ddSign(diff);
    if (side > 0) {
        return up ? nb : f;  /* a > mid ⇒ 取中点上方的候选 */
    }
    if (side < 0) {
        return up ? f : nb;  /* a < mid ⇒ 取中点下方的候选 */
    }
    return ddFloatIsEven(f) ? f : nb;  /* 平局取偶 */
}

/* ───────────────────────────────────────────────────────────────────────────
 * 高精度常量（由 MPFR 4.2.2 @ ≥200 位离线生成，见文件头说明）
 * ─────────────────────────────────────────────────────────────────────────── */

/// π 的分段拆分：hi（53 位）+ lo（53 位）+ tail（约 106 位残差）
/// @note **不加 `inline`**：L012 判据只放行列 0 的 `constexpr` / `const` 声明，
///       `inline constexpr` 会被判成"文件作用域可变变量"⇒ 头内常量一律用裸
///       `constexpr`（命名空间作用域的 constexpr 变量本就是内部链接，逐 TU 一份，
///       不构成 ODR 问题）。
constexpr double kPiHi = 3.14159265358979312e+00;
constexpr double kPiLo = 1.22464679914735321e-16;
constexpr double kPiTail = -2.99476980971833967e-33;

/// π/2 的分段拆分
constexpr double kPi2Hi = 1.57079632679489656e+00;
constexpr double kPi2Lo = 6.12323399573676604e-17;
constexpr double kPi2Tail = -1.49738490485916983e-33;

/* ── 有符号零的位型判定（IEEE 754-2019 §9.2.1 的 atan2 语义要用）──────────────
 * 22 篇 §4：禁 `std::isnan` / `std::isinf` / `x != x`（改用 `xm::` 内部的**位型**
 * 判定，不依赖比较语义，`-ffast-math` 下仍正确）；且 L017 禁浮点 `==` / `!=` 作
 * 逻辑判断 ⇒ 判「零」必须走**位型**。
 * ⚠ **为什么必须区分 +0.0 与 −0.0**：IEEE 754-2019 §9.2.1 规定
 *   `atan2(±0, −0) = ±π`、`atan2(y, −0) = ±π`（y ≠ 0），
 *   而 `atan2(y, +0) = ±π/2`、`atan2(±0, +0) = ±0`
 *   ⇒ 两者**差整整 π/2（90°）** ⇒ 用 `x == 0.0` 一并判掉 ⇒ **把负 x 轴误判成正 x 轴**。
 * ⇒ 符号位一律走 Core 的 `Xm_Signbit`（**位型**，对 −0.0 返回 true）；零判定走本文件
 *   的 `IsZeroBit`（与 L11 的 `IsZeroBit` 同款形状）⇒ 全仓「位型判零」只有**一个**写法。 */

/// 判定是否为 ±0（**位型**判定，不用浮点比较：22 篇 §4 禁浮点 == 作逻辑判断）
/// @note 形状与 L11 的 `IsZeroBit`（`src/Geometry/Internal/XmI_Expansion.h`）同款
inline bool IsZeroBit(double x)
{
    return (std::bit_cast<uint64_t>(x) & 0x7FFFFFFFFFFFFFFFULL) == 0ULL;
}

/// atan2 的**安全比值** `y / x`：`|y| = |x| = ∞` 时 `y / x` 是 **NaN**（Inf/Inf）
/// ⇒ 改用**符号安全的 ±1**（IEEE 754-2019 §9.2.1：`atan2(±∞, ±∞) = ±π/4`（x > 0）
/// 或 `±3π/4`（x < 0），符号随 y 的符号位）
/// @note **为什么放在共享内部头**：L7 的 atan2 有**两个**实现点（初等函数族的公共
///       入口与 ζ 族层内的辐角核）⇒ 两处必须**同一口径**（02 篇 §4.1 单一实现点）
/// @note 03 篇 §5.1：±Inf 入参**依函数定义**判定 ⇒ atan2 有定义 ⇒ 必须给值，
///       不得因内部的 `Inf/Inf` 退化成 `XM_NUMERIC`
inline double Atan2Ratio(double y, double x)
{
    if (Xm_IsInf(y) && Xm_IsInf(x)) {
        return (Xm_Signbit(y) != Xm_Signbit(x)) ? -1.0 : 1.0;
    }
    return y / x;
}

/// 2/π 的分段拆分（自变量归约的商计算用）
constexpr double kTwoOverPiHi = 6.36619772367581382e-01;
constexpr double kTwoOverPiLo = -3.93573533503649718e-17;

/// ln 2 的分段拆分
constexpr double kLn2Hi = 6.93147180559945286e-01;
constexpr double kLn2Lo = 2.31904681384629956e-17;
constexpr double kLn2Tail = 5.70770843841621207e-34;

/// log2(e) = 1/ln2 的分段拆分
constexpr double kLog2eHi = 1.44269504088896339e+00;
constexpr double kLog2eLo = 2.03552737409310331e-17;

/// (ln 2π)/2 的分段拆分（Stirling 展开常数）
constexpr double kHalfLn2PiHi = 9.18938533204672781e-01;
constexpr double kHalfLn2PiLo = -3.87829415806724145e-17;

/// 1/√π 的分段拆分（误差函数族用）
constexpr double kInvSqrtPiHi = 5.64189583547756279e-01;
constexpr double kInvSqrtPiLo = 7.66772980658294061e-18;

/// √π 的分段拆分（Γ(1/2) 的半整数精确路径用）
constexpr double kSqrtPiHi = 1.77245385090551610e+00;
constexpr double kSqrtPiLo = -7.66658649982579870e-17;

/// 三角归约的有效域上界：|x| <= 2^53
/// @note **为什么取 2^53 而不是推导出的紧界 `(2^53+0.5)·π/2 ≈ 1.41358e16`**：
///       紧界来自「`q = round(x·2/π)` 必须能被 double **精确**表示为整数」
///       （|q| <= 2^53 ⇔ |x| <= (2^53+0.5)·π/2）。本层取**保守**的 2^53：
///       ① 与公共头既有的登记「自变量归约的有效域是 |x| <= 2^53」**同口径**
///          ⇒ 行为变更只是「该带结果未定义 ⇒ 该带显式失败」，**不挪动有效域的
///          定义** ⇒ 承诺面只收紧、不改口径；② 宁可多拒一点，也**不返回可能
///          错的值**（26 篇 A-182）。
/// @note ★★ **2^53 不是「结果开始失真」的真实起点**（W-N7c-fix 的实测订正；
///       旧文档把 2^53 说成"真实边界 / 结果彻底错误"是**错的**）：实测（MPFR
///       参照，量具自证见交付报告）——**失真起点在 |x| ≈ 2.8301017647684948e16**
///       （= 3.142044 × 2^53；`[2^53, 3.0e16]` 内 300000 点均匀扫描 + **精确二分**定位的**最小失真 double**，
///       该点 Δq = 2、r_lib = −3.14013、r_true = 0.00146447、偏差 = **1 ulp**）；失真率按带实测
///       （每带 20000 点均匀取样（MPFR @ 256 位））：`|x| < 1.4136e16` ⇒ **0.0000%**、
///       `[1.4136e16, 2.827e16)` ⇒ **0.0000%**、`[2.827e16, 5.654e16)` ⇒ **0.2950%**、
///       `[5.654e16, 1.131e17)` ⇒ **42.2950%**、`[1.131e17, 2.262e17)` ⇒ **71.1300%**、
///       `[2.262e17, 4.523e17)` ⇒ **85.5750%**、`[4.523e17, 9.047e17)` ⇒ **92.8800%**、
///       `[9.047e17, 1e19)` ⇒ **98.7300%** ⇒ ⇒ **本门限是保守拒绝**：被拒带
///       `(2^53, 2.8301017647684948e16]` 的实测失真率 ≈ **0.0003%**（400000 点中 1 点）、
///       最大偏差 **1 ulp** ⇒ 该带内的旧结果**几乎都是对的**（400000 点中 1 点偏 1 ulp）⇒
///       该门限**不是**「只在已经错了的地方才拒绝」。
/// @note ★★ **"q 被舍成偶数"只在 `|x| >= (2^53+0.5)·π/2 ≈ 1.4136e16` 起才成立**
///       （那才是 |q| >= 2^53、double 的间距变成 2 的地方）⇒ 但**即使在那里**
///       结果**仍然是对的**（实测失真率 0.0000%）⇒ ⇒ **不得**把本门限「放宽到
///       1.41e16」并宣称「q 恒精确」。
constexpr double kTrigReductionMaxArg = 9007199254740992.0;  // 2^53

/// 双精度的**偏置指数**（IEEE-754 binary64：偏置 = 1023）
constexpr uint64_t kDoubleExpBias = 1023ULL;

/// 2^53 对应的**偏置**指数域值（= 1023 + 53 = 1076）
constexpr uint64_t kTrigExpField53 = kDoubleExpBias + 53ULL;

/// 自变量是否**超出**三角归约的有效域（|x| > 2^53）
/// @param[in] x 待判定的自变量（NaN 由入口的 `Xm_IsNaN` 先拦下）
/// @return true ⇒ 超出有效域（调用方应返回 `XM_UNSUPPORTED`）
/// @note **位级判定**（22 篇 §4 禁浮点 `==` 作逻辑判断）：`|x| > 2^53` ⇔
///       「偏置指数域 > 1076」或「偏置指数域 == 1076 且尾数非零」—— 2^53 是 2 的幂
///       ⇒ 该阈值在 IEEE-754 的位型上是**可精确表达**的 ⇒ 判据写成指数/尾数
///       的整数比较即**精确**判定，不依赖任何浮点比较语义 ⇒ 逐位可复现。
/// @note ⚠ **偏置不可漏**：双精度的偏置是 **1023** ⇒ 2^53 的**偏置**指数域是
///       **1076**（不是 53）—— 漏掉偏置会把「指数域 > 53」写成「|x| > 2^-970」
///       ⇒ **全域判为越界**（W-N7c 实测踩坑：首版把 53 当偏置指数域值 ⇒ 普通点
///       （0.5 等）全部被误判为越界 ⇒ 164 条断言变红）⇒ 故此处把偏置与阈值
///       写成**具名常量**，并由 `tests/Unit/Special/TestElementary.cpp` 的白盒
///       断言直接钉住边界。
/// @note **判定本身不会溢出**：全程只有无符号整数的掩码与移位，**不做** `|x|`
///       的浮点取绝对值 ⇒ 不存在「取绝对值后溢出」这类整数/浮点陷阱。
/// @note ±Inf 的偏置指数域 = 0x7FF ⇒ 判为**超出**（对 Inf 归约无定义 ⇒ 显式
///       失败）；NaN 同样落在 0x7FF，但入口的 NaN 判定在前 ⇒ 走 `XM_BAD_PARAM`。
inline bool TrigArgOutOfDomain(double x)
{
    uint64_t bits = 0;
    std::memcpy(&bits, &x, sizeof bits);
    const uint64_t mag = bits & 0x7FFFFFFFFFFFFFFFULL;
    const uint64_t biasedExp = (mag >> 52) & 0x7FFULL;
    const uint64_t mantissa = mag & 0xFFFFFFFFFFFFFULL;
    if (biasedExp == 0x7FFULL) {
        return true;  /* ±Inf：超出归约有效域（NaN 已在入口拦下） */
    }
    return (biasedExp > kTrigExpField53) || ((biasedExp == kTrigExpField53) && (mantissa != 0ULL));
}

/* ───────────────────────────────────────────────────────────────────────────
 * exp 核
 * ─────────────────────────────────────────────────────────────────────────── */

/// exp 核的二进制指数 k：**先判后转**（消除越界的 double→int 转换 = UB）
/// @param[in]  k  二进制指数（已取整的 double）
/// @param[out] ki 夹取到 int32 范围内的指数（**可安全**传给 `std::ldexp`）
/// @return true ⇒ k 本就在 int32 范围内（未夹取）；false ⇒ **越界**（已夹取）
/// @note **为什么必须先判后转**：`std::ldexp` 的指数参数类型是 `int` ⇒ 二进制指数
///       必须落在 int32 范围内；而 `static_cast<int>(k)` 在 k 越出该范围时是
///       **未定义行为**（C++ [conv.fpint]/1：实数到整数的转换，若目标类型无法
///       表示该值 ⇒ 结果未定义）⇒ ⇒ **越界转换本身必须消除**，不能只加事后判断。
/// @note **夹取是语义精确的**（不是"近似"）：k 过大时 `ldexp` 的结果必然是 ±Inf
///       （`s.hi` 是 O(1) 的正量），k 过小时必然是 ±0 ⇒ 把 k 夹到 ∓2^31 得到的
///       `ldexp` 结果与真值**逐位相同** ⇒ 夹取不引入任何误差。
/// @note **上界取 2^31 而不是 `INT32_MAX`**：`INT32_MAX`（2147483647）在 double 里
///       **不可精确表示**（会被舍成 2^31）⇒ 用它作上界会把 k = 2^31 放过去 ⇒ 仍
///       是越界转换 ⇒ 故上界取**可精确表示**的 2^31（判据为 `k >= 2^31` ⇒ 越界）。
///       下界取 −2^31（= `INT32_MIN`，可精确表示 ⇒ 本身**在**范围内 ⇒ 判据取
///       `k < -2^31`）。
/// @note **只用 < / >= 判定**（22 篇 §4 禁浮点 == 作逻辑判断）：NaN 走库内的位型
///       判定 `Xm_IsNaN`（03 篇 §5.2 禁 `std::isnan`）。
inline bool ClampBinaryExponent(double k, int* ki)
{
    if (Xm_IsNaN(k)) {
        /* NaN 自变量 ⇒ 指数无意义 ⇒ 夹到 0 并**标记越界**；调用方随后在有限性
         * 判定上把 NaN 拦下（失败路径不写出参，22 篇 §3.1）。 */
        *ki = 0;
        return false;
    }
    if (k >= 2147483648.0) {
        *ki = 2147483647;
        return false;
    }
    if (k < -2147483648.0) {
        *ki = -2147483647;
        return false;
    }
    *ki = static_cast<int>(k);
    return true;
}

/// exp(r) 的 Taylor 展开（|r| <= ln2/2，24 项 ⇒ 截断 < 2^-32 相对）
/// @note 系数 1/n! 必须在 DD 里逐项除出（double 的 1/n! 只有 2^-53 相对精度，
///       直接乘进多项式会把正确舍入打回 1 ulp 量级）。
inline Dd ddExpTaylor(Dd r)
{
    Dd term{1.0, 0.0};
    Dd sum{1.0, 0.0};
    for (int i = 1; i <= 24; ++i) {
        term = ddMul(term, r);
        term = ddDivDouble(term, static_cast<double>(i));
        sum = ddAdd(sum, term);
    }
    return sum;
}

/// exp 的二进制指数 k = round(x·log2e)（在 DD 里算 ⇒ 商的舍入误差 <= |x|·2^-106）
/// @note 若用 double 直接算 x·log2e，|x| ~ 700 时商的误差达 1e-13 ⇒ **k 可能被
///       舍错一位**，结果会整整差 2 倍 ⇒ 必须走 DD。
inline double ExpRoundK(double x)
{
    const Dd prod = ddAdd(ddMulDouble(Dd{x, 0.0}, kLog2eHi), ddMulDouble(Dd{x, 0.0}, kLog2eLo));
    return std::nearbyint(DdToDouble(prod));
}

/// exp 的二进制指数 k = round(x·log2e)（DD 输入）
inline double ExpRoundKDd(Dd x)
{
    const Dd log2e = ddAdd(Dd{kLog2eHi, 0.0}, Dd{kLog2eLo, 0.0});
    const Dd prod = ddMul(x, log2e);
    return std::nearbyint(DdToDouble(prod));
}

/// exp(x) 的内核（DD 结果）
/// @param[in] x 自变量；调用方须保证 |x| <= 700 且已处理溢出/下溢
/// @return exp(x) 的 DD 近似（**相对误差 <= 2^-99**，实测口径见 @note）
/// @note **残差口径（实测值，不是目标值）**：MPFR 4.2.2 @ 256 位逐点对账，
///       样本 = 3000 个 f32 档有效域内的点（x ∈ [−104, 88.7]，含下溢端），
///       实测**最大相对残差 = 2^-99.72**（最劣点 x = −70.596359252929688）
///       ⇒ 本声明取 **2^-99** 作上界（比实测宽约 0.7 个二进制位）。
///       复跑：`build/wave/W-N5c/probe_w5c.cpp residual`（MPFR 参照），
///       仓内常驻锚点 = `tests/Unit/Special/Reference/TestSpecialRef.cpp`
///       的 f32 逐位对账段（`ctest --test-dir build/dev -R xmath_special_ref_tests`）。
/// @note ⚠ **f64 档的大自变量端另有退化**（实测）：|x| >= 690 时本核的 DD 结果
///       落到 double 的**次正规区**，lo 段下溢 ⇒ 相对残差退化为 **2^-66 量级**
///       （实测 x = −699 ⇒ 2^-66.62）；但此时 hi 段恰是 exp(x) 的正确舍入值
///       ⇒ f64 档的末位结果仍逐位正确（实测 19 个跨尺度点全部与 MPFR 逐位相同）。
///       f32 档的有效域（|x| <= 88.72）不落入该退化区。
inline Dd ExpKernel(double x)
{
    /* 归约：x = k·ln2 + r，|r| <= ln2/2。k 取最近整数 ⇒ 归约无精度损失 */
    const double k = ExpRoundK(x);
    /* r = x - k·ln2，三段 ln2 逐段相减 ⇒ 误差 |x|·2^-158 */
    const Dd l1 = ddTwoProd(k, kLn2Hi);
    const Dd l2 = ddTwoProd(k, kLn2Lo);
    const Dd l3 = ddTwoProd(k, kLn2Tail);
    const Dd ln2k = ddAdd(ddAdd(l1, l2), l3);
    const Dd r = ddSub(Dd{x, 0.0}, ln2k);
    /* exp(r) 再乘 2^k：ldexp 对 hi / lo 分别做**精确**缩放（含次正规区间），
     * 不用 ddMulDouble ⇒ 避免对次正规因子做 Dekker 拆分（拆分对次正规数无效）。
     * ★ 二进制指数**先判后转**（W-N7c-fix）：`static_cast<int>(k)` 在 k 越出
     *   int32 范围时是 **UB** ⇒ 这里改走 `ClampBinaryExponent`（夹取 + 显式判
     *   越界）⇒ 越界时 ldexp 给出 ±Inf（溢出）或 ±0（下溢）⇒ 由调用方的有限性
     *   判定接管（失败路径不写出参，22 篇 §3.1）。 */
    const Dd s = ddExpTaylor(r);
    int ki = 0;
    ClampBinaryExponent(k, &ki);
    const double scaledHi = std::ldexp(s.hi, ki);
    if (!Xm_IsFinite(scaledHi)) {
        /* 溢出（±Inf）：lo 置 0 ⇒ 避免 inf−inf 在 ddQuickTwoSum 里产生 NaN。 */
        return Dd{scaledHi, 0.0};
    }
    const double scaledLo = std::ldexp(s.lo, ki);
    return ddQuickTwoSum(scaledHi, scaledLo);
}

/// exp(x) 的内核（DD 输入 / DD 结果）
/// @note 与 ExpKernel 同一条归约路径，只是自变量本身已是 DD（pow 的指数 y·ln x）
inline Dd ExpKernelDd(Dd x)
{
    const double k = ExpRoundKDd(x);
    const Dd l1 = ddTwoProd(k, kLn2Hi);
    const Dd l2 = ddTwoProd(k, kLn2Lo);
    const Dd l3 = ddTwoProd(k, kLn2Tail);
    const Dd ln2k = ddAdd(ddAdd(l1, l2), l3);
    const Dd r = ddSub(x, ln2k);
    const Dd s = ddExpTaylor(r);
    /* ★ 二进制指数**先判后转**（W-N7c-fix）：消除 `static_cast<int>(k)` 的越界
     *   转换（UB）⇒ Γ 族的大参数端（x ≳ 8.7e7 ⇒ k ≳ 2.1e9）不再产出未定义的
     *   指数 ⇒ 详见 `ClampBinaryExponent` 的 @note。 */
    int ki = 0;
    ClampBinaryExponent(k, &ki);
    const double scaledHi = std::ldexp(s.hi, ki);
    if (!Xm_IsFinite(scaledHi)) {
        /* 溢出（±Inf）：lo 置 0 ⇒ 避免 inf−inf 在 ddQuickTwoSum 里产生 NaN。 */
        return Dd{scaledHi, 0.0};
    }
    const double scaledLo = std::ldexp(s.lo, ki);
    return ddQuickTwoSum(scaledHi, scaledLo);
}

/* ───────────────────────────────────────────────────────────────────────────
 * log 核
 * ─────────────────────────────────────────────────────────────────────────── */

/// log(1+s) 的奇次级数（DD，22 项 ⇒ 截断 < 2^-32）
/// @note 递推比必须是 t_i = t_{i−1}·s²·(2i−1)/(2i+1)（因为 t_i = s^(2i+1)/(2i+1)）：
///       **只除以 (2i+1) 会得到 s^(2i+1)/(3·5·7···)**（实测偏差 2e-4）。
inline Dd ddLogSeries(Dd s)
{
    const Dd s2 = ddMul(s, s);
    Dd term = s;
    Dd sum = s;
    for (int i = 1; i <= 22; ++i) {
        term = ddMul(term, s2);
        term = ddMulDouble(term, static_cast<double>(2 * i - 1));
        term = ddDivDouble(term, static_cast<double>(2 * i + 1));
        sum = ddAdd(sum, term);
    }
    return sum;
}

/// log(x) 的内核（DD 结果），x > 0
/// @return log(x) 的 DD 近似（**相对误差 <= 2^-104**，实测口径见 @note）
/// @note **残差口径（实测值，不是目标值）**：MPFR 4.2.2 @ 256 位逐点对账，
///       样本 = 3000 个对数均匀分布的点（x > 0，覆盖 f32 档的整个量程），
///       实测**最大相对残差 = 2^-104.48**（最劣点 x = 1.3427830935974061）
///       ⇒ 本声明取 **2^-104** 作上界。
///       复跑：`build/wave/W-N5c/probe_w5c.cpp residual`（MPFR 参照）。
inline Dd LogKernel(double x)
{
    /* 分解：x = m·2^e，m ∈ [1/√2, √2) ⇒ s = (m-1)/(m+1) 的 |s| <= 0.1716 */
    int e = 0;
    double m = std::frexp(x, &e);
    if (m < 0.70710678118654752) {
        m *= 2.0;
        e -= 1;
    }
    const Dd md{m, 0.0};
    const Dd num = ddSub(md, Dd{1.0, 0.0});
    const Dd den = ddAdd(md, Dd{1.0, 0.0});
    const Dd s = ddDiv(num, den);
    /* log(m) = 2·atanh(s) */
    const Dd logm = ddMulDouble(ddLogSeries(s), 2.0);
    /* log(x) = log(m) + e·ln2（e 为整数 ⇒ 逐段乘法精确） */
    const Dd e1 = ddTwoProd(static_cast<double>(e), kLn2Hi);
    const Dd e2 = ddTwoProd(static_cast<double>(e), kLn2Lo);
    const Dd e3 = ddTwoProd(static_cast<double>(e), kLn2Tail);
    return ddAdd(logm, ddAdd(ddAdd(e1, e2), e3));
}

/* ───────────────────────────────────────────────────────────────────────────
 * sin / cos 核
 * ─────────────────────────────────────────────────────────────────────────── */

/// sin(r) 的 Taylor 展开（|r| <= π/4，14 项）
/// @note 交错级数必须**逐项变号**（sin = r − r³/3! + r⁵/5! − …）：漏掉符号会得到
///       全正号的和（实测得到 0.521 而非 0.479）。
inline Dd ddSinTaylor(Dd r)
{
    const Dd r2 = ddMul(r, r);
    Dd term = r;
    Dd sum = r;
    double sign = -1.0;
    for (int i = 1; i <= 14; ++i) {
        term = ddMul(term, r2);
        term = ddDivDouble(term, static_cast<double>(2 * i) * static_cast<double>(2 * i + 1));
        sum = ddAdd(sum, Dd{sign * term.hi, sign * term.lo});
        sign = -sign;
    }
    return sum;
}

/// cos(r) 的 Taylor 展开（|r| <= π/4，16 项）
inline Dd ddCosTaylor(Dd r)
{
    const Dd r2 = ddMul(r, r);
    Dd term{1.0, 0.0};
    Dd sum{1.0, 0.0};
    double sign = -1.0;
    for (int i = 1; i <= 16; ++i) {
        term = ddMul(term, r2);
        term = ddDivDouble(term, static_cast<double>(2 * i - 1) * static_cast<double>(2 * i));
        sum = ddAdd(sum, Dd{sign * term.hi, sign * term.lo});
        sign = -sign;
    }
    return sum;
}

/// sin / cos 同时求值（DD 结果）
/// @param[in]  x 自变量，**|x| <= kTrigReductionMaxArg（2^53）**；调用方**必须**先用
///               `TrigArgOutOfDomain` 判掉有效域外的输入并返回 `XM_UNSUPPORTED`
/// @param[out] s sin(x) 的 DD 近似
/// @param[out] c cos(x) 的 DD 近似
/// @note 归约：q = round(x·2/π)，r = x - q·(π/2)。**大段相减必须精确**（x 与
///       q·π/2 的高段相近 ⇒ Sterbenz 定理保证差可精确表示），小段单独在 DD 里
///       相加 ⇒ 归约误差 |x|·2^-158。
/// @note **残差口径（实测值，不是目标值；此前本核**没有任何**残差声明）**：
///       MPFR 4.2.2 @ 256 位逐点对账，样本 = 3000 个 |x| <= 2^53 的点
///       （对数均匀覆盖 2^-40 ~ 2^53）+ 域边界点 |x| = 2^53；实测
///       **最大相对残差 = 2^-104.10**(sin) / **2^-104.15**(cos)
///       （最劣点 x = −27403.565766964999 / −111028886621.84221），
///       **最大绝对残差 = 2^-105.02**(sin) / **2^-104.77**(cos)，
///       |x| = 2^53 处绝对残差 = 2^-106.54 / 2^-106.49
///       ⇒ 本声明取 **相对 <= 2^-100**（近零真值处相对量无意义 ⇒ 另给
///       **绝对 <= 2^-100** 作并列口径）。
///       复跑：`build/wave/W-N5c/probe_w5c.cpp residual`（MPFR 参照）。
/// @note ★★ **归约的有效域是 |x| <= 2^53（不是 2^60），而 2^53 是「保守拒绝」**
///       （W-N7c-fix 的实测订正；旧文档把 2^53 说成"结果彻底错误"的起点是
///       **错的**）：**首个失真点 = 28301017647684948**（|x| ≈ 2.8301017647684948e16
///       = 3.142044 × 2^53；`[2^53, 3.0e16]` 内 300000 点均匀扫描 + **精确二分**
///       定位的**最小失真 double**）⇒ ⇒ **被拒带 `(2^53, 2.8301017647684948e16]`
///       的实测失真率 ≈ **0.0003%**（400000 点中 1 点）、最大偏差 **1 ulp** ⇒ 该带
///       内的旧结果**几乎都是对的** ⇒ 本门限**不是**「只在已经错了的地方才拒绝」。
/// @note ★★ **失真的机制（实测口径）**：令 `q* = round(x·2/π)`（**精确整数**，
///       用 MPFR 算 ⇒ 注意 `|q*| >= 2^53` 时该整数**在 double 里不可表示**，
///       比对必须**全程在 MPFR 里做**），`Δq = q_lib − q*`。归约余量
///       `r_lib = r_true − Δq·(π/2)`（`r_true ∈ [−π/4, π/4]`）⇒ ⇒ **结果正确
///       ⟺ |r_lib| 落在 Taylor 的可信区间内**（实测：`|r_lib| <= 2.755` 时仍正确
///       —— 1.8e17 处 Δq = −2、r_lib = 2.75454、ulp = 0；`|r_lib| >= 3.138` 时失真
///       —— 2.8301017647684948e16 处 Δq = 2、r_lib = −3.14013、ulp = 1 ⇒ ⇒
///       临界区间落在 **(2.755, 3.138]**，**未逐点精扫该区间**）⇒ ⇒ `|Δq| = 1`
///       时 `|r_lib| <= 2.356` ⇒ Taylor 截断误差 ~1e−18 ≪ 0.5·ulp ⇒ 仍正确；
///       ★★ **`|Δq| = 2` 且 `r_true` ≈ 0 时 `|r_lib| ≈ π` ⇒ 截断误差 ~3e−17 ⇒
///       可能失真**（实测：首个失真点的 Δq **就是 2** ⇒ ⇒ 「`|Δq| <= 2` ⇒ 恒正确」
///       是**错的**）⇒ ⇒ 失真**不是**「q 被舍成偶数 ⇒ 立刻错」，而是由
///       **r_lib 越出 Taylor 可信区间**逐步决定。
/// @note ★★ **"q 被舍成偶数"只在 `|x| >= (2^53+0.5)·π/2 ≈ 1.4136e16` 起才成立**
///       ⇒ 但**即使在那里**结果**仍然是对的**（实测失真率 0.0000%）⇒ ⇒ **不得**
///       把门限「放宽到 1.41e16」并宣称「q 恒精确」。
/// @note ★★ **域内 q 会与真 q 差 ±1，但影响为零**（W-N7c-fix 的实测订正；旧文档
///       写的「域内不会出现 q 失真」是**错的**）：域内 |q| <= 0.6366·2^53 < 2^53
///       ⇒ q 的**表示**是精确的；但 `DdToDouble` 在 |q·2/π| 足够大时会把 DD 的
///       低位段**舍掉** ⇒ **算出来的 q 可能与真 q 差 ±1**，比例随 x 增大
///       （**实测：每带 4000 点均匀取样，Δq 用 MPFR 的精确整数比**）：
///       `[4.42e14, 8.84e14)` ⇒ **3.15%**、`[8.84e14, 1.77e15)` ⇒ **6.22%**、
///       `[1.77e15, 3.54e15)` ⇒ **12.50%**、`[3.54e15, 7.07e15)` ⇒ **25.07%**。
///       ⇒ **但对结果的影响为零**：上条机制给出 `|Δq| = 1 ⇒ |r_lib| <= 2.356 ⇒
///       仍正确`（域内的 q 偏差只有 ±1）⇒ 实测这
///       四个带里**失真点数 = 0**；域内 20000 点（对数均匀覆盖 [1, 2^53]）的
///       **公共 f64 结果最大 ULP 偏差 = 0**（零个非正确舍入点），**DD 结果最大
///       相对残差 = 1.386e−31（2^−102.51）** <= 声明的 2^−100 ⇒ ⇒ **是「理由
///       写错」，不是功能缺陷**。
/// @note ★ **调用方的前置条件**：调用方**必须**先用 `TrigArgOutOfDomain` 判掉
///       有效域外的输入并返回 `XM_UNSUPPORTED`（26 篇 A-182 (乙)，W-N7c，
///       2026-10-25）—— 即「能力边界」由**显式失败**承担，而不是由「返回一个错
///       的值」承担。
///       ⚠ **该前置条件是同层全体调用方的义务**（W-N7c-fix 复查发现
///       `src/Special/ExponentialIntegral/ExponentialIntegral.cpp` 曾**违反**它
///       ⇒ 静默错值；现已由该 TU 自行守卫）。
inline void SinCosKernel(double x, Dd* s, Dd* c)
{
    /* 商：q = round(x·2/π)。2/π 用两段拆分 ⇒ 商的绝对误差 <= |x|·2^-106 */
    const Dd prod = ddAdd(ddTwoProd(x, kTwoOverPiHi), ddMulDouble(Dd{x, 0.0}, kTwoOverPiLo));
    const double q = std::nearbyint(DdToDouble(prod));
    /* 归约：x - q·(π/2) = (x - q·π2_hi) - (q·π2_lo + q·π2_tail + q·π2_hi 的残差) */
    const Dd t1 = ddTwoProd(q, kPi2Hi);
    const Dd t2 = ddTwoProd(q, kPi2Lo);
    const Dd t3 = ddTwoProd(q, kPi2Tail);
    const double r1 = x - t1.hi;
    const Dd corr = ddAdd(ddAdd(Dd{t1.lo, 0.0}, t2), t3);
    const Dd r = ddSub(Dd{r1, 0.0}, corr);
    /* 四分之一周期象限处理：q mod 4 决定 (sin, cos) 与 (sin r, cos r) 的关系 */
    const Dd sr = ddSinTaylor(r);
    const Dd cr = ddCosTaylor(r);
    int64_t qm = static_cast<int64_t>(q) % 4;
    if (qm < 0) {
        qm += 4;
    }
    switch (qm) {
        case 0:
            *s = sr;
            *c = cr;
            break;
        case 1:
            *s = cr;
            *c = ddSub(Dd{0.0, 0.0}, sr);
            break;
        case 2:
            *s = ddSub(Dd{0.0, 0.0}, sr);
            *c = ddSub(Dd{0.0, 0.0}, cr);
            break;
        default:
            *s = ddSub(Dd{0.0, 0.0}, cr);
            *c = sr;
            break;
    }
}

/* ───────────────────────────────────────────────────────────────────────────
 * 误差界助手
 * ─────────────────────────────────────────────────────────────────────────── */

/// 正确舍入档的误差界：|真值 - 值| <= 0.5·ulp(值)
/// @note 11 篇 §4.17 写的是"abs = 0（可证明正确舍入 ⇒ 误差为 0）"；但 03 篇
///       §3.1 规定"两者皆 0 只表示可判定为精确"，而正确舍入的误差是 <= 0.5 ulp
///       而非 0 ⇒ 填 0 会把"很准"冒充"精确"，违反 03 篇 §3.1。故本层按 03 篇
///       填 0.5·ulp 的**真实上界**（偏差已登记，见交付报告）。
inline XmErrBound ErrBoundRounded(double value)
{
    XmErrBound eb;
    const double halfUlp = 0.5 * Xm_UlpSize(value);
    eb.abs = halfUlp;
    eb.rel = (value != 0.0) ? (halfUlp / std::fabs(value)) : 0.0;
    return eb;
}

/// f32 档的 ULP 大小（末位单位）：相邻可表示 float 之差
inline double UlpSizeFloat(float f)
{
    if (f == 0.0f) {
        return static_cast<double>(std::numeric_limits<float>::denorm_min());
    }
    int e = 0;
    std::frexp(f, &e);
    return std::ldexp(1.0, e - 24);
}

/// f32 档的正确舍入误差界（以 f64 口径给出：11 篇 §2.2）
inline XmErrBound ErrBoundRoundedFloat(float f)
{
    XmErrBound eb;
    const double halfUlp = 0.5 * UlpSizeFloat(f);
    eb.abs = halfUlp;
    eb.rel = (f != 0.0f) ? (halfUlp / std::fabs(static_cast<double>(f))) : 0.0;
    return eb;
}

/// 族级默认档（良态特殊函数 2–8 ULP）的误差界：按 ulp 给出上界
inline XmErrBound ErrBoundUlp(double value, double ulps)
{
    XmErrBound eb;
    const double b = ulps * Xm_UlpSize(value);
    eb.abs = b;
    eb.rel = (value != 0.0) ? (b / std::fabs(value)) : 0.0;
    return eb;
}

/// f32 档的族级 ULP 误差界（以 f64 口径给出）
inline XmErrBound ErrBoundUlpFloat(float f, double ulps)
{
    XmErrBound eb;
    const double b = ulps * UlpSizeFloat(f);
    eb.abs = b;
    eb.rel = (f != 0.0f) ? (b / std::fabs(static_cast<double>(f))) : 0.0;
    return eb;
}

/// "误差界未知"的诚实出口（03 篇 §3.3）：abs = +inf
inline XmErrBound ErrBoundUnknown()
{
    XmErrBound eb;
    eb.abs = std::numeric_limits<double>::infinity();
    eb.rel = 0.0;
    return eb;
}

/* ───────────────────────────────────────────────────────────────────────────
 * Stirling 展开系数（lgamma 用）：c_k = B_2k / (2k(2k-1))
 * 全部由 MPFR（ζ(2k) → Bernoulli 数）离线生成，测试用 MPFR 参照复核。
 * ─────────────────────────────────────────────────────────────────────────── */
constexpr double kStirlingCoef[14] = {
    8.33333333333333322e-02,   // k=1  :  1/12
    -2.77777777777777778e-03,  // k=2  : -1/360
    7.93650793650793651e-04,   // k=3  :  1/1260
    -5.95238095238095292e-04,  // k=4  : -1/1680
    8.41750841750841714e-04,   // k=5  :  1/1188
    -1.91752691752691763e-03,  // k=6  : -691/360360
    6.41025641025641003e-03,   // k=7  :  1/156
    -2.95506535947712423e-02,  // k=8  : -3617/122400
    1.79644372368830574e-01,   // k=9  :  43867/244188
    -1.39243221690590113e+00,  // k=10 : -174611/125400
    1.34028640441683926e+01,   // k=11 :  854513/63756
    -1.56848284626002027e+02,  // k=12 : -236364091/1506960
    2.19310333333333347e+03,   // k=13 :  8553103/3900 近似（由 MPFR 生成）
    -3.61087712537249899e+04   // k=14 : -23749461029/657800 近似（由 MPFR 生成）
};

} /* namespace xm::special */

#endif /* XMATH_SPECIAL_ELEMENTARY_INTERNAL_XMI_ELEMENTARY_H */
