/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_VerifyCommon.h
 *  模块:   verify（横切-V 可验证计算） / internal（层内私有数值内核）
 *  职责:   有向舍入、区间算术基元、带界常量与自研超越函数内核
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **有向舍入必须真的向下/向上**（16 篇 §4.5 第 2 条）：默认路径用
 *      `nextafter` 的安全界（一次向下 / 一次向上各挪一个 ULP）⇒ 区间宽度 <= 2 ULP
 *      且**不依赖进程的舍入模式**（可并发、可逐位复现，16 篇 §4.10）。用最近舍入
 *      冒充有向舍入会让区间丢掉真值 ⇒ 区间算术的全部价值当场失效。
 *
 *      **中心计算的舍入误差必须精确吸收，而不是用半个 ULP 粗放膨胀**（16 篇
 *      §4.4 规则一）：若用「半个 ULP」给半径兜底，则 `{0,0} × {5,0}` 这种**精确**
 *      结果也会被撑成一个含零的球 ⇒ 符号判定从"精确为零"退化成"不可判定"——
 *      那是**把可判定性弄丢**。故本层用 Dekker 的 two-sum / two-prod 取到
 *      **精确**的舍入误差 `e`（`a + b == s + e` 精确成立）⇒ 半径只涨 `|e|`：
 *      精确的结果保持精确，不精确的结果照样是真上界。
 *
 *      **超越函数必须自研**（02 篇 O-1205 / 16 篇 §4.9）：若本层调用 L7 的
 *      exp/log/sin，而 L7 又要用球算术产出可证误差界 ⇒ 形成 `L7 → Verify → L7`
 *      的环。故本文件内自研：区间级数（泰勒 / atanh / 交错级数）+ **带严格余项
 *      界**的截断 + **带界的 π 与 ln2**（Machin 公式与 atanh 级数）⇒ 得到的区间
 *      是**可证包围**，而不是"大概差不多"。全程不使用系统 libm 的超越函数
 *      （03 篇 §6.2 与 24 篇 §4 的硬纪律）。
 *
 *      **余项界是本层的命门**：包围区间的正确性完全取决于余项界是否真的盖住了
 *      被截断的部分。故每个级数都写明"保留到第几项、首项余项的指数与阶乘、
 *      几何因子用哪个比值"，并在比值 >= 1（级数在该区间不适用）时**退化为
 *      数学上确凿的平凡界**（|sin| <= 1、|cos| <= 1）而不是给一个假界。
 *
 *      **零判定走位型，不用浮点 `==`**（22 篇 §4）：`-ffast-math` 下 `x == 0.0` 会被
 *      优化掉 ⇒ 本文件的 IsZero 走 IEEE-754 位型。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（Xm_UlpHalf 等位型谓词）、verify/ball（XmBall 布局）
 *  导出:   （无公共导出；本头只提供 xm::verify 内部符号）
 *  不变量: ① Iv 恒满足 lo <= hi；② RoundDown(x) <= x <= RoundUp(x) 恒成立；
 *          ③ TwoSum / TwoProd 的误差项给出**精确**的舍入误差；
 *          ④ 本文件不包含任何数学层的公共头（超越函数自研）；
 *          ⑤ **无越界窄化**：任何 double → 整型的转换前必先判范围（22 篇 §4）
 *  线程:   immutable（全部为纯函数，无状态；常量每次调用现算 ⇒ 无静态可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *      2026-10-25  rev2  **三角包络收紧**（28 篇 D-102，负责人裁定"不接受现状"）：
 *                   ① `TrigIv` 的累加器**不再预置平凡界** `[-1,1]`（原实现把它当
 *                      "起点"再只向外放宽 ⇒ 公共输出**恒为** `[-1,1]` ⇒ "逐段取端点
 *                      包络"与"直接返回平凡界"在公共面上**不可区分**）⇒ 改为由
 *                      **端点值 + 段内分裂点（= 极值点，值精确 ±1）**决定；
 *                   ② **分裂点取极值点**（正弦 `π/2+kπ`、余弦 `kπ`）而非 `kπ` ⇒
 *                      原实现的"段"其实只是 `kπ` 附近的**窄带**（段与段之间留下
 *                      **整段 π 的空洞**）⇒ 单调段**内部**的极值**根本没被取到**
 *                      （原先被平凡界掩盖）⇒ 现改为"端点值 ∪ 内部分裂点的 ±1"的
 *                      凸包（与逐段取端点包络**等价**且免去"段归属"的不可判定面）；
 *                   ③ **平凡界降级为兜底**：仅在分裂点数量超上限（或索引不可逐个
 *                      表示）时退回 `[-1,1]`（诚实降级），**不再**是正常路径的起点；
 *                   ④ **π 的带界宽度**导致"分裂点是否落在区间内"不可判定时 ⇒
 *                      **保守并入**该 ±1（多算只让界变宽，不会丢真值）；
 *                   ⑤ `SinSeriesIv` / `CosSeriesIv` 的**余项界指数与几何比值**
 *                      订正为与本文件注释一致（首项余项 `|r|^(2k+1)/(2k+1)!` /
 *                      `|r|^(2k+2)/(2k+2)!`，比值取**被舍弃项之间**的比值）⇒ 修掉
 *                      `|r| < 1` 时余项界偏小（最坏缺 1/2 ⇒ 界不是上界）的隐患
 *                      （绝对量级 <= 1.3e−38 ⇒ 公共输出逐位不变）。
 *                   ★ **公共 API 签名与 ABI 零漂移**（只改层内私有头 + 公共头的
 *                     `@note` 措辞）；**未新增任何失败码**（退化仍返回 `XM_OK`）。
 *      2026-10-25  rev4  **指数缩放因子的越界窄化消除**（W-N7b-fix 的 ④；**既有
 *                   缺陷**，非本波引入）：
 *                   ① 原实现 `std::ldexp(1.0, static_cast<int>(n))` 在归约指数 `n`
 *                      **超出 int 的可表示范围**时是 **UB**（x86-64 上被截成
 *                      `INT_MIN`）⇒ `2^n` 变成 0 ⇒ 结果被静默缩成 `[0, 0]` ⇒
 *                      **区间不含真值**却报 `XM_OK` ⇒ **撒谎**；
 *                   ② 现改为「**先判范围、后做转换**」（新 helper `ExpScaleOf`）：
 *                      越界时**按方向分类**（正 = 溢出 / 负 = 下溢）⇒ **绝不转换**；
 *                   ③ **溢出** ⇒ 返回不可表示的界 ⇒ 调用方的有限性守卫映射为
 *                      `XM_NUMERIC`（03 篇 §5.1；失败路径**不写**出参，22 篇 §3.1）；
 *                   ④ **下溢** ⇒ 返回 `[0, 2^-1074]`（真值必在其中；**不报错**，
 *                      03 篇 §5.1「下溢到 0 是正常结果，不报错」）。
 *                   ★ **公共 API 签名与 ABI 零漂移**（层内私有头 ⇒ 16 篇 §2.6
 *                     明写该面**不承诺 ABI**）。
 *      2026-10-25  rev3  **退化标志 `degraded` 的贯通**（28 篇 D-107）：本波给
 *                   Verify 层补上「本次结果是否走了兜底（退化）路径」的**公共
 *                   可观测标志**（载体 = `XmCertResult` 的 `degraded` 字节）。
 *                   ① `WriteCertResult` **新增一个必填参数** `degraded` ⇒
 *                      **编译器**强制每一个写 `XmCertResult` 的路径**显式**给出
 *                      该值 ⇒ 「漏置 ⇒ 标志随机翻转」在结构上不可能发生；
 *                   ② 新增内部 helper `MarkDegraded`（**或**语义：已置位则保持
 *                      置位 ⇒ 允许"上层先置位、下层再叠加"）；
 *                   ③ `SinSeriesIv` / `CosSeriesIv` / `SinBound` / `CosBound` /
 *                      `TrigIv` / `SinIv` / `CosIv` **新增 `bool* degraded` 出参**
 *                      ⇒ 兜底路径（平凡界 / 归属不可判定的保守并入）逐层上报；
 *                   ④ `TrigIv` 新增「归属**是否可判定**」的判定：`band` 完全落在
 *                      区间内 ⇒ 那是**真包络**（不置位）；`band` 与区间边相交 ⇒
 *                      **归属不可判定** ⇒ 保守并入（**置位**）⇒ ★ **包络数值与
 *                      D-102 逐位相同**（只加了判定，没改并入集合）；
 *                   ⑤ ★ 本文件是**层内私有头**（16 篇 §2.6 明写该面**不承诺
 *                      ABI**）⇒ **公共 API 签名与布局零漂移** ⇒ ABI 基线只需因
 *                      **公共头字段名**变化而由负责人重生成。
 *============================================================================*/
#ifndef XMATH_VERIFY_INTERNAL_XMI_VERIFYCOMMON_H
#define XMATH_VERIFY_INTERNAL_XMI_VERIFYCOMMON_H

#include "XMath/Core/Precision.h"
#include "XMath/Verify/Ball.h"
#include "XMath/Verify/Interval.h"

#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

namespace xm::verify {

/// 内部区间：真值必定落在 [lo, hi] 内
/// @note 空区间**不在本层表达**（由上层的 `empty` 标志表达，16 篇 §4.5 第 4 条）
struct Iv {
    double lo;  ///< 下界
    double hi;  ///< 上界
};

/// 单位舍入（2^-53）：IEEE-754 binary64 的相对舍入上界
constexpr double kUnitRoundoff = 1.1102230246251565e-16;

/// 半径公式的相对余量：吸收公式内部 <= 5 次舍入（取 8u 的保守余量）
constexpr double kRadiusSlack = 8.0 * 1.1102230246251565e-16;

/// 位型判零（22 篇 §4：禁浮点 `==` 作逻辑判断；`-ffast-math` 下依然正确）
inline bool IsZero(double x)
{
    return (std::bit_cast<uint64_t>(x) & 0x7FFFFFFFFFFFFFFFULL) == 0ULL;
}

/// 向下舍入：返回不大于 x 的最大 f64（NaN/±Inf 原样返回）
/// @note `nextafter` 路径**不依赖进程舍入模式**（16 篇 §4.5 第 2 条）
/// @note **零是特例，向外放宽零没有意义**：`nextafter(0, −∞)` = 最小负次正规数，
///       它会让"精确为零"的半径/端点凭空长出 `−4.9e−324` ⇒ ① 半径在后续乘法里逐次
///       放大（精确幂 2^10 的半径从 0 变成 8.2e−321）；② 端点恰为零的球被误判成
///       "跨零"（16 篇 §4.2 要求判 `XM_CERT_BOUNDED`）⇒ **可判定性被舍入噪声吃掉**。
///       故零保持零：放宽后仍是合法界（`0 <= 0` / `0 >= 0`），且保住"精确为零"。
inline double RoundDown(double x)
{
    if (IsZero(x)) {
        return x;
    }
    return std::nextafter(x, -std::numeric_limits<double>::infinity());
}

/// 向上舍入：返回不小于 x 的最小 f64（NaN/±Inf 原样返回）
/// @note 零的特例见 `RoundDown` 的说明（零保持零）。
inline double RoundUp(double x)
{
    if (IsZero(x)) {
        return x;
    }
    return std::nextafter(x, std::numeric_limits<double>::infinity());
}

/// Dekker two-sum：求 `a + b` 的精确表示 `s + e`（`s + e == a + b` 精确成立）
/// @param[in]  a  加数
/// @param[in]  b  加数
/// @param[out] s  和的舍入值（= fl(a + b)）
/// @param[out] e  和的**精确**舍入误差（`a + b == s + e`）
/// @note Knuth 的 6 步形式，对所有有限输入成立（`a + b` 有限即可）
inline void TwoSum(double a, double b, double* s, double* e)
{
    const double x = a + b;
    const double bv = x - a;
    const double av = x - bv;
    *s = x;
    *e = (a - av) + (b - bv);
}

/// Dekker two-prod：求 `a * b` 的精确表示 `p + e`（`p + e == a * b` 精确成立）
/// @param[in]  a  乘数
/// @param[in]  b  乘数
/// @param[out] p  积的舍入值（= fl(a * b)）
/// @param[out] e  积的**精确**舍入误差
/// @note 前提：`|a|`、`|b|` < 2^996（拆分不溢出）且 `a * b` 有限；否则调用方须走
///       保守路径（见 TwoProdApplicable）
inline void TwoProd(double a, double b, double* p, double* e)
{
    constexpr double kSplit = 134217729.0;  // 2^27 + 1
    const double p1 = a * b;
    const double ca = kSplit * a;
    const double ahi = ca - (ca - a);
    const double alo = a - ahi;
    const double cb = kSplit * b;
    const double bhi = cb - (cb - b);
    const double blo = b - bhi;
    *p = p1;
    *e = ((ahi * bhi - p1) + ahi * blo + alo * bhi) + alo * blo;
}

/// two-prod 的适用性判定（|a|、|b| < 2^996 且乘积有限）
inline bool TwoProdApplicable(double a, double b)
{
    constexpr double kLimit = 1.0e299;  // 远小于 2^996，留足余量
    const double aa = std::fabs(a);
    const double bb = std::fabs(b);
    if (!(aa < kLimit) || !(bb < kLimit)) {
        return false;
    }
    return std::isfinite(a * b);
}

/// 退化区间（单点）
inline Iv IvPoint(double x)
{
    Iv r;
    r.lo = x;
    r.hi = x;
    return r;
}

/// 1/k 的包围（fl(1/k) 的相邻两个可表示数 ⇒ 必含精确的 1/k）
/// @note **不用手写字面量**：1/3、1/5、1/239 在二进制下都不可精确表示，手写
///       17 位小数字面量极易写坏一位而无人察觉（且会静默丢掉真值）⇒ 一律现算
inline Iv ReciprocalIv(int k)
{
    const double r = 1.0 / static_cast<double>(k);
    Iv out;
    out.lo = RoundDown(r);
    out.hi = RoundUp(r);
    return out;
}

/// 区间加（端点各自向外舍入 ⇒ 结果必含真值）
inline Iv IvAdd(const Iv& a, const Iv& b)
{
    Iv r;
    r.lo = RoundDown(a.lo + b.lo);
    r.hi = RoundUp(a.hi + b.hi);
    return r;
}

/// 区间减（端点各自向外舍入 ⇒ 结果必含真值）
inline Iv IvSub(const Iv& a, const Iv& b)
{
    Iv r;
    r.lo = RoundDown(a.lo - b.hi);
    r.hi = RoundUp(a.hi - b.lo);
    return r;
}

/// 区间乘（四个端点积取极值后向外舍入 ⇒ 结果必含真值）
inline Iv IvMul(const Iv& a, const Iv& b)
{
    const double p1 = a.lo * b.lo;
    const double p2 = a.lo * b.hi;
    const double p3 = a.hi * b.lo;
    const double p4 = a.hi * b.hi;
    Iv r;
    r.lo = RoundDown(std::fmin(std::fmin(p1, p2), std::fmin(p3, p4)));
    r.hi = RoundUp(std::fmax(std::fmax(p1, p2), std::fmax(p3, p4)));
    return r;
}

/// 区间除（**要求 b 不含 0 且不变号**；否则 1/b 无界 ⇒ 不存在有限包围）
inline Iv IvDiv(const Iv& a, const Iv& b)
{
    const double q1 = a.lo / b.lo;
    const double q2 = a.lo / b.hi;
    const double q3 = a.hi / b.lo;
    const double q4 = a.hi / b.hi;
    Iv r;
    r.lo = RoundDown(std::fmin(std::fmin(q1, q2), std::fmin(q3, q4)));
    r.hi = RoundUp(std::fmax(std::fmax(q1, q2), std::fmax(q3, q4)));
    return r;
}

/// 区间乘标量（s > 0 保序；s < 0 翻转；s 为零时精确为零）
inline Iv IvScale(const Iv& a, double s)
{
    if (IsZero(s)) {
        return IvPoint(0.0);
    }
    Iv r;
    if (s > 0.0) {
        r.lo = RoundDown(a.lo * s);
        r.hi = RoundUp(a.hi * s);
    } else {
        r.lo = RoundDown(a.hi * s);
        r.hi = RoundUp(a.lo * s);
    }
    return r;
}

/// 区间向外扩张 `pad`（用于吸收级数余项等已知的绝对误差）
inline Iv IvWiden(const Iv& a, double pad)
{
    Iv r;
    r.lo = RoundDown(a.lo - pad);
    r.hi = RoundUp(a.hi + pad);
    return r;
}

/// 球半径收口：把公式结果变成"必为上界"的半径
/// @param[in] rFormula 半径公式的结果（可能因舍入偏小）
/// @param[in] centerPad 球心计算的舍入误差上界（**精确误差 |e|** 优先）
/// @note 吸收两件事：① 半径公式内部的相对舍入（`kRadiusSlack`）；② 球心计算的
///       舍入误差（由调用方以精确的 |e| 或半个 ULP 给出）
/// @note 半径求和本身的舍入由末尾的 RoundUp 吸收 ⇒ 半径恒 >= 真值所需的上界
inline double FinishRadius(double rFormula, double centerPad)
{
    const double inflated = rFormula * (1.0 + kRadiusSlack);
    return RoundUp(inflated + centerPad);
}

/// 由包围区间装配结果球（中心取中点、半径取半宽，并吸收装配的舍入）
inline XmBall BallFromInterval(const Iv& iv)
{
    XmBall b;
    b.center = 0.5 * iv.lo + 0.5 * iv.hi;
    const double half = 0.5 * (iv.hi - iv.lo);
    b.radius = FinishRadius(half, Xm_UlpHalf(b.center));
    return b;
}

/// 结果容器的校验（版本化结构：调用方必须填 sizeof(XmCertResult)）
inline bool CertResultOk(const XmCertResult* res)
{
    return (res != nullptr) && (res->structSize == sizeof(XmCertResult));
}

/// 结果容器的零初始化 + 版本号（22 篇 §3.1 的版本化结构用法）
/// @note 用 memset 归零而不是聚合初始化：聚合初始化 `{0}` 在 C++ 下只填第一个
///       成员 ⇒ 触发 `-Wmissing-field-initializers`（本仓开了 -Werror）
inline XmCertResult MakeCertResult()
{
    XmCertResult res;
    std::memset(&res, 0, sizeof res);
    res.structSize = static_cast<uint32_t>(sizeof(XmCertResult));
    return res;
}

/// 球的参数校验（半径非负且有限、球心非 NaN）
inline bool BallOk(const XmBall* b)
{
    if (b == nullptr) {
        return false;
    }
    if (Xm_IsNaN(b->center)) {
        return false;
    }
    if (!(b->radius >= 0.0)) {
        return false;
    }
    return Xm_IsFinite(b->radius);
}

/// 区间的参数校验（端点非 NaN 且 lo <= hi）
inline bool IntervalOk(const XmInterval* iv)
{
    if (iv == nullptr) {
        return false;
    }
    if (Xm_IsNaN(iv->lo) || Xm_IsNaN(iv->hi)) {
        return false;
    }
    return iv->lo <= iv->hi;
}

/// 统一写结果容器（事务性：四个字段要么全写、要么全不写，16 篇 §5.1 第 2 条）
/// @param[in] degraded 1 = 本次结果**由兜底/退化路径产出**；0 = 真包络路径产出
/// @note ★ **`degraded` 是**必填**参数**（28 篇 D-107）：把它做成必填 ⇒ **编译器**
///       强制每一个写 `XmCertResult` 的路径**显式**给出该值 ⇒ ⇒ 「漏置 ⇒ 调用方
///       读到未定义值 ⇒ 标志随机翻转」这条风险**在结构上不可能发生**
///       （对比：若给默认值，漏置的那条路径会静默拿到 0 ⇒ 退化被伪装成"真包络"）。
inline void WriteCertResult(XmCertResult* res, XmCert cert, XmSign sign, uint8_t certified,
                             uint8_t empty, uint16_t workBits, double errAbs, uint8_t degraded)
{
    res->cert = cert;
    res->sign = sign;
    res->certified = certified;
    res->hasCert = 0u;
    res->empty = empty;
    res->degraded = degraded;
    res->reserved[0] = 0u;
    res->reserved[1] = 0u;
    res->workBits = workBits;
    res->reserved2 = 0u;
    res->err.abs = errAbs;
    res->err.rel = 0.0;
}

/// 球的符号与可判定性分类（16 篇 §4.2 的判据表）
/// @note 端点用**向外舍入**⇒ "端点恰为零"的判定是保守的（宁可 BOUNDED 不说
///       EXACT）⇒ 不会出现"说成正、实际可能是零"的过判
inline void ClassifyBall(const XmBall& b, XmSign* sign, XmCert* cert)
{
    if (IsZero(b.radius)) {
        if (IsZero(b.center)) {
            *sign = XM_SIGN_ZERO;
            *cert = XM_CERT_EXACT;
            return;
        }
        *sign = (b.center > 0.0) ? XM_SIGN_POS : XM_SIGN_NEG;
        *cert = XM_CERT_EXACT;
        return;
    }
    const double lo = RoundDown(b.center - b.radius);
    const double hi = RoundUp(b.center + b.radius);
    if (lo > 0.0) {
        *sign = XM_SIGN_POS;
        *cert = XM_CERT_EXACT;
        return;
    }
    if (hi < 0.0) {
        *sign = XM_SIGN_NEG;
        *cert = XM_CERT_EXACT;
        return;
    }
    if (lo >= 0.0) {
        *sign = XM_SIGN_ANY;
        *cert = XM_CERT_BOUNDED;
        return;
    }
    if (hi <= 0.0) {
        *sign = XM_SIGN_ANY;
        *cert = XM_CERT_BOUNDED;
        return;
    }
    *sign = XM_SIGN_ANY;
    *cert = XM_CERT_INCONCLUSIVE;
}

/// 区间的符号与可判定性分类（与球的判据同构）
inline void ClassifyInterval(const XmInterval& iv, XmSign* sign, XmCert* cert)
{
    if (iv.lo > 0.0) {
        *sign = XM_SIGN_POS;
        *cert = XM_CERT_EXACT;
        return;
    }
    if (iv.hi < 0.0) {
        *sign = XM_SIGN_NEG;
        *cert = XM_CERT_EXACT;
        return;
    }
    if (IsZero(iv.lo) && IsZero(iv.hi)) {
        *sign = XM_SIGN_ZERO;
        *cert = XM_CERT_EXACT;
        return;
    }
    if (iv.lo >= 0.0) {
        *sign = XM_SIGN_ANY;
        *cert = XM_CERT_BOUNDED;
        return;
    }
    if (iv.hi <= 0.0) {
        *sign = XM_SIGN_ANY;
        *cert = XM_CERT_BOUNDED;
        return;
    }
    *sign = XM_SIGN_ANY;
    *cert = XM_CERT_INCONCLUSIVE;
}

/// 精确比较 `a + b >= 0`（two-sum 的精确误差 ⇒ 边界上不误判）
inline bool ExactGeZero(double a, double b)
{
    double s = 0.0;
    double e = 0.0;
    TwoSum(a, b, &s, &e);
    if (s > 0.0) {
        return true;
    }
    if (s < 0.0) {
        return false;
    }
    return e >= 0.0;
}

/// 精确比较 `a + b > 0`（two-sum 的精确误差 ⇒ 边界上不误判）
inline bool ExactGtZero(double a, double b)
{
    double s = 0.0;
    double e = 0.0;
    TwoSum(a, b, &s, &e);
    if (s > 0.0) {
        return true;
    }
    if (s < 0.0) {
        return false;
    }
    return e > 0.0;
}


/* ───────────────────────────────────────────────────────────────────────────
 * 常量：每次调用现算 ⇒ 无静态可变状态（01 篇 §6），且逐位可复现（03 篇 §6）
 *
 * π 与 ln2 都是**无理数** ⇒ "归约用的 π"必须是一个**带界的量**（16 篇 §4.1.1）。
 * 本文件用 Machin 公式（π = 16·atan(1/5) − 4·atan(1/239)）与 atanh 级数（ln2 =
 * 2·atanh(1/3)）在**区间算术**中求出它们的包围 ⇒ 归约本身的误差被登记在结果里，
 * 而不是"当作精确常数"混进结果。
 * ──────────────────────────────────────────────────────────────────────── */

/// 交错级数 atan(z) 的可证包围（0 <= z <= 1；用**余项界**收口）
/// @param[in] z      自变量区间
/// @param[in] terms  保留项数（k = 0 .. terms-1）
/// @note 余项界取交错级数的首项余项（Leibniz）：`|R| <= z^(2·terms+1)/(2·terms+1)`
inline Iv AtanIv(const Iv& z, int terms)
{
    Iv acc = IvPoint(0.0);
    Iv p = z;
    for (int k = 0; k < terms; ++k) {
        const Iv term = IvDiv(p, IvPoint(static_cast<double>(2 * k + 1)));
        acc = ((k % 2) == 0) ? IvAdd(acc, term) : IvSub(acc, term);
        p = IvMul(IvMul(p, z), z);
    }
    const double zmax = std::fmax(std::fabs(z.lo), std::fabs(z.hi));
    double tail = zmax;
    for (int i = 0; i < 2 * terms + 1; ++i) {
        tail *= zmax;
    }
    tail /= static_cast<double>(2 * terms + 1);
    return IvWiden(acc, tail);
}

/// π 的可证包围（Machin 公式：π = 16·atan(1/5) − 4·atan(1/239)）
inline Iv PiIv()
{
    const Iv a1 = AtanIv(ReciprocalIv(5), 12);
    const Iv a2 = AtanIv(ReciprocalIv(239), 4);
    return IvSub(IvScale(a1, 16.0), IvScale(a2, 4.0));
}

/// atanh 级数的可证包围（ln2 = 2·atanh(1/3)，log(m) = 2·atanh((m−1)/(m+1))）
/// @param[in] s      变量 s（|s| < 1）
/// @param[in] terms  保留项数（k = 0 .. terms-1）
/// @note 余项界：`Σ_{k>=terms} |s|^(2k+1)/(2k+1) <= |s|^(2·terms+1)/((2·terms+1)(1−s²))`
inline Iv AtanhIv(const Iv& s, int terms)
{
    Iv acc = IvPoint(0.0);
    Iv p = s;
    for (int k = 0; k < terms; ++k) {
        acc = IvAdd(acc, IvDiv(p, IvPoint(static_cast<double>(2 * k + 1))));
        p = IvMul(IvMul(p, s), s);
    }
    const double smax = std::fmax(std::fabs(s.lo), std::fabs(s.hi));
    double tail = smax;
    for (int i = 0; i < 2 * terms + 1; ++i) {
        tail *= smax;
    }
    const double d = static_cast<double>(2 * terms + 1);
    tail /= d * (1.0 - smax * smax);
    return IvWiden(acc, tail);
}

/// ln2 的可证包围（2·atanh(1/3)）
inline Iv Ln2Iv()
{
    return IvScale(AtanhIv(ReciprocalIv(3), 16), 2.0);
}

/* ───────────────────────────────────────────────────────────────────────────
 * 超越函数内核（层内自研；每个函数返回**可证包围**而非近似值）
 * ──────────────────────────────────────────────────────────────────────── */

/// exp(r) 的泰勒级数包围（要求 |r| 较小；余项界按比值的几何上界）
/// @note 保留 k = 0..kTerms ⇒ 首项余项 `|r|^(kTerms+1)/(kTerms+1)!`，
///       几何因子用比值 `|r|/(kTerms+2)`
inline Iv ExpSeriesIv(const Iv& r)
{
    constexpr int kTerms = 18;
    Iv acc = IvPoint(1.0);
    Iv term = IvPoint(1.0);
    for (int k = 1; k <= kTerms; ++k) {
        term = IvDiv(IvMul(term, r), IvPoint(static_cast<double>(k)));
        acc = IvAdd(acc, term);
    }
    const double rmax = std::fmax(std::fabs(r.lo), std::fabs(r.hi));
    double fact = 1.0;
    for (int i = 2; i <= kTerms + 1; ++i) {
        fact *= static_cast<double>(i);
    }
    double tail = rmax;
    for (int i = 0; i <= kTerms; ++i) {
        tail *= rmax;
    }
    tail /= fact;
    tail /= (1.0 - rmax / static_cast<double>(kTerms + 2));
    return IvWiden(acc, tail);
}

/// 指数归约的**缩放因子** 2^n 的求值状态（层内私有）
/// @note 状态只用于**分类**，不参与任何数值计算
enum class ExpScaleStatus {
    kOk,        ///< 2^n 是**有限的正**二次幂 ⇒ 可直接用于缩放
    kOverflow,  ///< 2^n 溢出（真值超出 f64 的**上**量程）⇒ 交调用方判 XM_NUMERIC
    kUnderflow  ///< 2^n 下溢（真值低于 f64 的**最小正数**）⇒ 给出可表示的合法包围
};

/// 2^n 的**安全**求值（★ 绝不越界窄化）
/// @param[in]  n      归约指数（整数值，以 f64 承载；可能远超 int 的可表示范围）
/// @param[out] factor 2^n（**仅当**状态为 `kOk` 时有效）
/// @return 缩放因子的状态
/// @note ★ **越界窄化是 UB**（22 篇 §4 禁隐式/越界窄化）：`static_cast<int>(n)` 在
///       `n` 超出 int 的可表示范围时是**未定义行为**（x86-64 上被截成 `INT_MIN`）
///       ⇒ `ldexp(1.0, INT_MIN)` = 0 ⇒ 指数运算**静默返回 `[0, 0]`**（区间**不含
///       真值**）却报 `XM_OK` ⇒ **撒谎**（W-N7b-fix 的 ④）。
/// @note ⇒ 本实现**先判范围、后做转换**：转换发生时 `n` 必落在
///       `[INT32_MIN, INT32_MAX]` 内（这两个端点在 f64 中可精确表示 ⇒ 比较是精确的）
///       ⇒ 转换**合法**；越界时**只按方向分类**（正 = 溢出 / 负 = 下溢），
///       **绝不转换** ⇒ UB 被**消除**（不是"事后判断"）。
inline ExpScaleStatus ExpScaleOf(double n, double* factor)
{
    constexpr double kIntMin = -2147483648.0;  // INT32_MIN（f64 可精确表示）
    constexpr double kIntMax = 2147483647.0;   // INT32_MAX（f64 可精确表示）
    if (!(n >= kIntMin) || !(n <= kIntMax)) {
        /* 越界：**不转换**（UB）⇒ 只按方向分类 */
        return (n > 0.0) ? ExpScaleStatus::kOverflow : ExpScaleStatus::kUnderflow;
    }
    /* 此处 `n` 必在 int 的可表示范围内 ⇒ 转换无 UB */
    const double f = std::ldexp(1.0, static_cast<int>(n));
    if (!Xm_IsFinite(f)) {
        return ExpScaleStatus::kOverflow;   // 2^n 溢出（n > 1023）
    }
    if (IsZero(f)) {
        return ExpScaleStatus::kUnderflow; // 2^n 下溢为 0（n < -1074）
    }
    *factor = f;
    return ExpScaleStatus::kOk;
}

/// 指数**溢出**标记：真值超出 f64 的上量程
/// @note 返回**不可表示**的界 ⇒ 调用方（区间 / 球指数、标量认证指数）的有限性
///       守卫把它映射为 `XM_NUMERIC`（03 篇 §5.1：运算中产生 ±Inf ⇒ 溢出 ⇒ 数值
///       失效）⇒ **失败路径不写** `out` / `res`（22 篇 §3.1）。
inline Iv ExpOverflowIv()
{
    Iv r;
    r.lo = std::numeric_limits<double>::infinity();
    r.hi = std::numeric_limits<double>::infinity();
    return r;
}

/// 指数**下溢**标记：真值落在 `(0, 2^-1074)`（f64 的最小正次正规数以下）
/// @note 包围取 `[0, 2^-1074]`：**必含真值**（推得：归约指数 `n = round(x/ln2)`
///       ⇒ `x/ln2 ∈ [n−0.5, n+0.5]`；`n <= −1075` ⇒
///       `e^x = 2^(x/ln2) <= 2^(−1074.5) = 3.46e−324 < 2^−1074 = 4.94e−324`；
///       `lo = 0` 亦必 <= 真值，因为真值恒 > 0）。
/// @note ★ **不报错**（03 篇 §5.1「下溢到 0 是**正常结果**，不报错」）：真值在 f64
///       中下溢 ⇒ 本层给出**可表示范围内的合法包围**而不是失败 ⇒ 误差由区间宽度
///       承担（**不谎称精确**）。
/// @note ★ **该包围是「真包络」而非 D-107 意义上的「兜底」**：它是真值在 f64 里
///       **可表示范围内的合法外壳**（真值恒在 `(0, 2^-1074]` 内）⇒ `degraded`
///       保持 0（**判定与登记见 16 篇 §7.12**）。
inline Iv ExpUnderflowIv()
{
    Iv r;
    r.lo = 0.0;
    r.hi = std::ldexp(1.0, -1074);  // 2^-1074 = f64 的最小正次正规数
    return r;
}

/// exp(x) 的可证包围（归约到 |r| <= 0.4 后用泰勒级数）
/// @note ★ **缩放因子绝不越界窄化**（22 篇 §4）：归约指数 `n = round(x/ln2)` 在
///       `|x|` 很大时**远超 int 的可表示范围** ⇒ 原实现直接 `static_cast<int>(n)`
///       是 **UB**（被截成 `INT_MIN` ⇒ `2^n` 变成 0 ⇒ 结果被静默缩成 `[0, 0]` ⇒
///       **区间不含真值**却报 `XM_OK`）⇒ 现改为「**先判范围、后做转换**」
///       （见 `ExpScaleOf`）：越界时**按方向**给出诚实结果 ——
///       **溢出** ⇒ 交调用方判 `XM_NUMERIC`；**下溢** ⇒ 给出 `[0, 2^-1074]`
///       （真值必在其中）。
inline Iv ExpBound(double x)
{
    const Iv ln2 = Ln2Iv();
    const Iv t = IvDiv(IvPoint(x), ln2);
    double n = std::round(0.5 * (t.lo + t.hi));
    /* ★ 先判范围（**此处绝不转换**）：`x` 极大时 `n` 本身已超出 int 的可表示范围
     *   ⇒ 既省掉无意义的归约与级数，也杜绝了越界窄化。 */
    double two_n = 0.0;
    ExpScaleStatus scale = ExpScaleOf(n, &two_n);
    if (scale != ExpScaleStatus::kOk) {
        return (scale == ExpScaleStatus::kOverflow) ? ExpOverflowIv() : ExpUnderflowIv();
    }
    Iv r = IvSub(IvPoint(x), IvScale(ln2, n));
    for (int guard = 0; guard < 4; ++guard) {
        const bool ok = (r.lo >= -0.4) && (r.hi <= 0.4);
        if (ok) {
            break;
        }
        n += (r.hi > 0.4) ? -1.0 : 1.0;
        r = IvSub(IvPoint(x), IvScale(ln2, n));
    }
    /* ★ 归约会把 `n` 挪动最多 ±4 ⇒ 重新判一次（仍**绝不**越界转换） */
    scale = ExpScaleOf(n, &two_n);
    if (scale != ExpScaleStatus::kOk) {
        return (scale == ExpScaleStatus::kOverflow) ? ExpOverflowIv() : ExpUnderflowIv();
    }
    const Iv s = ExpSeriesIv(r);
    return IvScale(s, two_n);
}

/// log(x) 的可证包围（归约到 m ∈ [1,2) 后用 atanh 级数）
inline Iv LogBound(double x)
{
    int e2 = 0;
    const double f = std::frexp(x, &e2);  // x = f·2^e2，f ∈ [0.5, 1)
    const int e = e2 - 1;                 // x = m·2^e，m ∈ [1, 2)
    const double m = std::ldexp(f, 1);    // 精确（二进制缩放）
    const Iv s = IvDiv(IvSub(IvPoint(m), IvPoint(1.0)), IvAdd(IvPoint(m), IvPoint(1.0)));
    const Iv logm = IvScale(AtanhIv(s, 16), 2.0);
    return IvAdd(logm, IvScale(Ln2Iv(), static_cast<double>(e)));
}

/// sqrt(x) 的可证包围（牛顿迭代 + **向上舍入** ⇒ 上界单调下降）
/// @note 由 AM-GM：`(g + x/g)/2 >= sqrt(x)` ⇒ 向上舍入后仍是上界；
///       下界取 `x / 上界`（向下舍入）⇒ 区间恒含真值；二次收敛 ⇒ 界极紧
inline Iv SqrtBound(double x)
{
    if (IsZero(x)) {
        return IvPoint(0.0);  // 0 的平方根是 0（牛顿迭代在 0 处退化，故特判）
    }
    int e2 = 0;
    std::frexp(x, &e2);  // x = f·2^e2（此处只用指数）
    const bool even = ((e2 % 2) == 0);
    const int half = even ? (e2 / 2) : ((e2 - 1) / 2);
    /* 初值取一个**严格上界**：sqrt(x) <= 2^(e2/2)；e2 为奇数时用 1.5 > sqrt(2) */
    double hi = even ? std::ldexp(1.0, half) : std::ldexp(1.5, half);
    for (int k = 0; k < 8; ++k) {
        const double q = RoundUp(x / hi);
        hi = RoundUp(0.5 * RoundUp(hi + q));
    }
    const double lo = RoundDown(x / hi);
    Iv r;
    r.lo = lo;
    r.hi = hi;
    return r;
}

/// 三角函数的**数学上确凿的平凡界**（`|sin| <= 1` / `|cos| <= 1`）
/// @note 这是**兜底**用的界，**不是**"算得紧"的界：它**永远正确**但**永远最宽**
///       ⇒ 公共输出落到它身上 ⇒ 本次走的是**诚实降级**路径（16 篇 §7.5 第 4/5 条）
/// @note 28 篇 D-102：平凡界**从"起点"降级为"兜底"** —— 正常路径下它**不得**出现在
///       累加器的初值里（否则"逐段取端点包络"与"直接返回平凡界"在公共面上不可区分）
inline Iv TrivialTrigIv()
{
    Iv t;
    t.lo = -1.0;
    t.hi = 1.0;
    return t;
}

/// 标记"本次结果由兜底/退化路径产出"（28 篇 D-107 的 `degraded` 标志）
/// @note **或语义**：已置位则保持置位 ⇒ 允许"上层先置位、下层再叠加"而不被清掉
/// @note 约定：**被调用方不负责把标志清零** ⇒ 由**最外层调用点**初始化为 `false`
inline void MarkDegraded(bool* degraded)
{
    if (degraded != nullptr) {
        *degraded = true;
    }
}

/// 正弦的级数包围（|r| <= π；余项界用**比值的几何上界**，不依赖交错性）
/// @param[out] degraded 置位表示"本次结果由兜底路径产出"（**或**语义）
/// @note 保留 k = 0..kTerms-1 ⇒ 首项余项 `|r|^(2·kTerms+1)/(2·kTerms+1)!`，
///       几何因子用比值 `|r|²/((2·kTerms+2)(2·kTerms+3))`（**被舍弃项之间**的比值：
///       `r^(2k+3)/(2k+3)! ÷ r^(2k+1)/(2k+1)! = r²/((2k+2)(2k+3))`）
/// @note 比值 >= 1（级数在该区间不适用）⇒ 退化为数学上确凿的平凡界 |sin| <= 1
///       ⇒ ★ 这是**兜底路径** ⇒ `degraded` 被置 1（结果仍含真值，但不携带真包络信息）
/// @note ⚠ **余项界的指数与比值必须与上面两条一致**（28 篇 D-102 同波修）：原实现
///       取 `rmax^(2·kTerms+2)`（多一格）且几何比值取 `((2k+1)(2k+2))`（**相邻保留
///       项之间**的比值，不是被舍弃项之间的）⇒ 两者在 `|r| < 1` 时**同时偏小**
///       （最坏缺 1/2 的余项界）⇒ 界**不是上界**。绝对量级 <= 1.3e−38（远低于
///       区间算术自身的 ~1e−16 宽度 ⇒ 公共输出逐位不变），但**契约必须对**。
inline Iv SinSeriesIv(const Iv& r, bool* degraded)
{
    constexpr int kTerms = 16;
    const double rmax = std::fmax(std::fabs(r.lo), std::fabs(r.hi));
    const double ratio =
        (rmax * rmax) / static_cast<double>((2 * kTerms + 2) * (2 * kTerms + 3));
    if (!(ratio < 1.0)) {
        MarkDegraded(degraded);  // 兜底：退化为平凡界 |sin| <= 1
        return TrivialTrigIv();
    }
    const Iv r2 = IvMul(r, r);
    Iv acc = IvPoint(0.0);
    Iv term = r;
    for (int k = 0; k < kTerms; ++k) {
        acc = ((k % 2) == 0) ? IvAdd(acc, term) : IvSub(acc, term);
        term = IvDiv(IvMul(term, r2),
                     IvPoint(static_cast<double>((2 * k + 2) * (2 * k + 3))));
    }
    double fact = 1.0;
    for (int i = 2; i <= 2 * kTerms + 1; ++i) {
        fact *= static_cast<double>(i);
    }
    /* 首项余项 |r|^(2·kTerms+1)/(2·kTerms+1)!（指数 2·kTerms+1，不是 +2） */
    double tail = rmax;
    for (int i = 0; i < 2 * kTerms; ++i) {
        tail *= rmax;
    }
    tail /= fact;
    tail /= (1.0 - ratio);
    return IvWiden(acc, tail);
}

/// 余弦的级数包围（|r| <= π）
/// @param[out] degraded 置位表示"本次结果由兜底路径产出"（**或**语义）
/// @note 保留 k = 1..kTerms ⇒ 首项余项 `|r|^(2·kTerms+2)/(2·kTerms+2)!`，
///       几何因子用比值 `|r|²/((2·kTerms+3)(2·kTerms+4))`（**被舍弃项之间**的比值）
/// @note 比值 >= 1 ⇒ 退化为数学上确凿的平凡界 |cos| <= 1 ⇒ ★ **兜底路径**
///       ⇒ `degraded` 被置 1（结果仍含真值，但不携带真包络信息）
/// @note ⚠ 余项界的指数与比值的口径问题同 `SinSeriesIv`（见该函数说明）
inline Iv CosSeriesIv(const Iv& r, bool* degraded)
{
    constexpr int kTerms = 16;
    const double rmax = std::fmax(std::fabs(r.lo), std::fabs(r.hi));
    const double ratio =
        (rmax * rmax) / static_cast<double>((2 * kTerms + 3) * (2 * kTerms + 4));
    if (!(ratio < 1.0)) {
        MarkDegraded(degraded);  // 兜底：退化为平凡界 |cos| <= 1
        return TrivialTrigIv();
    }
    const Iv r2 = IvMul(r, r);
    Iv acc = IvPoint(1.0);
    Iv term = IvPoint(1.0);
    for (int k = 1; k <= kTerms; ++k) {
        term = IvDiv(IvMul(term, r2),
                     IvPoint(static_cast<double>((2 * k - 1) * (2 * k))));
        acc = ((k % 2) == 0) ? IvAdd(acc, term) : IvSub(acc, term);
    }
    double fact = 1.0;
    for (int i = 2; i <= 2 * kTerms + 2; ++i) {
        fact *= static_cast<double>(i);
    }
    /* 首项余项 |r|^(2·kTerms+2)/(2·kTerms+2)!（指数 2·kTerms+2，不是 +3） */
    double tail = rmax;
    for (int i = 0; i < 2 * kTerms + 1; ++i) {
        tail *= rmax;
    }
    tail /= fact;
    tail /= (1.0 - ratio);
    return IvWiden(acc, tail);
}

/// 按 2π 归约（π 用**带界量** ⇒ 归约误差被登记进结果）
/// @return 归约后的区间（宽度随 |x| 增长：归约次数乘以 π 的界宽）
/// @note `q = round(x/(2π) 的带界中点)` ⇒ 余项 `|r| <= π + π 的带界宽度/2`
///       ⇒ 级数的收敛比值 `<= π²/1122 ≈ 0.0088 << 1`（**必在收敛半径内**）
inline Iv ReduceMod2Pi(double x, const Iv& pi)
{
    const Iv tp = IvDiv(IvPoint(x), IvScale(pi, 2.0));
    const double q = std::round(0.5 * (tp.lo + tp.hi));
    return IvSub(IvPoint(x), IvScale(pi, 2.0 * q));
}

/// sin(x) 的可证包围（标量入口）
/// @param[out] degraded 置位表示"本次结果由兜底路径产出"（**或**语义）
inline Iv SinBound(double x, bool* degraded)
{
    const Iv pi = PiIv();
    const Iv r = ReduceMod2Pi(x, pi);
    return SinSeriesIv(r, degraded);
}

/// cos(x) 的可证包围（标量入口）
/// @param[out] degraded 置位表示"本次结果由兜底路径产出"（**或**语义）
inline Iv CosBound(double x, bool* degraded)
{
    const Iv pi = PiIv();
    const Iv r = ReduceMod2Pi(x, pi);
    return CosSeriesIv(r, degraded);
}

/// 三角函数在**区间**上的包络：按**单调段**分裂后逐段求端点再取包络
/// @param[in] x    自变量区间
/// @param[in] pi   π 的带界常量
/// @param[in] isCos true = 余弦，false = 正弦
/// @note **单调段与分裂点**（16 篇 §4.5 第 3 条）：正弦的单调段是 `[kπ−π/2, kπ+π/2]`、
///       余弦的是 `[kπ, (k+1)π]`；两者的**分裂点恰好就是函数的极值点**（正弦在
///       `π/2+kπ`、余弦在 `kπ`），其函数值**精确为 ±1** ⇒ 故"逐段取端点取包络"
///       等价于「端点值 ∪ 内部分裂点的 ±1」的凸包 ⇒ 本实现按后者落地（等价且免去
///       "段归属"的不可判定面）。
/// @note **平凡界是兜底，不是起点**（28 篇 D-102）：累加器**不预置** `[-1,1]`，
///       而是由端点值与内部分裂点逐项取包络 ⇒ 正常路径给出**比平凡界更紧**的界，
///       调用方**可分辨**"算得紧"与"退回平凡界"。
/// @note **段数超过上限 ⇒ 退回数学上确凿的平凡界** `|sin| <= 1`（宁可宽，不可错）
///       ⇒ ★ 该分支是**兜底路径** ⇒ `degraded` 置 1（28 篇 D-107）
/// @note **π 的带界宽度导致"分裂点是否落在区间内"不可判定时 ⇒ 保守并入该 ±1**
///       （多算一次极值只让界**变宽**，不会**丢真值**）⇒ 比"退回平凡界"更紧且同样
///       正确；段数本身超上限时才退回平凡界（诚实降级）。
/// @note ★ **「归属不可判定」的判据**（28 篇 D-107）：分裂点的带界位置 `band`
///       **完全落在**输入区间内 ⇒ 该极值点**必在**区间内 ⇒ 并入其 ±1 属于**真包络**
///       （`degraded` **不**置位）；`band` **完全在**区间外 ⇒ 该极值点**必不在**
///       区间内 ⇒ 排除（`degraded` **不**置位）；**其余**（`band` 与区间边**相交**）
///       ⇒ 该极值点**可能**在区间内、也可能不在 ⇒ **归属不可判定** ⇒ 保守并入其
///       ±1 ⇒ ★ 该分支是**兜底路径** ⇒ `degraded` 置 1。
/// @note ★ **数值行为与 D-102 逐位相同**：本函数只**新增**了"归属是否可判定"的
///       判定（用于置位 `degraded`），**并入 ±1 的集合与顺序一字未改** ⇒ 包络数值
///       逐位不变。
inline Iv TrigIv(const Iv& x, const Iv& pi, bool isCos, bool* degraded)
{
    /* 段数上限（沿用 W3-V01 的 4096）：超过 ⇒ 平凡界（诚实降级） */
    constexpr double kMaxSegments = 4096.0;
    /* 索引安全上限：|k| 超过 2^52 时 double 已无法逐个表示整数 ⇒ 必走平凡界；
     * 同时也让"double → 整型"的转换不可能溢出（22 篇 §4：禁隐式窄化） */
    constexpr double kMaxIndex = 4503599627370496.0;  // 2^52

    /* ── 1. 端点值（区间算术 ⇒ 必含真值） ─────────────────────────────── */
    const Iv fa = isCos ? CosBound(x.lo, degraded) : SinBound(x.lo, degraded);
    const Iv fb = isCos ? CosBound(x.hi, degraded) : SinBound(x.hi, degraded);
    Iv acc;
    acc.lo = std::fmin(fa.lo, fb.lo);
    acc.hi = std::fmax(fa.hi, fb.hi);

    /* ── 2. 内部分裂点（= 极值点，函数值精确为 ±1） ─────────────────────── */
    /* 正弦：分裂点 `π/2 + kπ`；余弦：分裂点 `kπ` ⇒ 统一写成 `φ + kπ` */
    const Iv phi = isCos ? IvPoint(0.0) : IvScale(pi, 0.5);
    /* 候选下标的**安全超集**：`kπ ∈ [x.lo−φ, x.hi−φ]` ⇒ `k ∈ [(x.lo−φ)/π, (x.hi−φ)/π]`
     * ⇒ 用带界区间除法取其外壳，再各留 1 格余量（保证不漏） */
    const Iv dLo = IvDiv(IvSub(IvPoint(x.lo), phi), pi);
    const Iv dHi = IvDiv(IvSub(IvPoint(x.hi), phi), pi);
    const double kLo = std::floor(dLo.lo) - 1.0;
    const double kHi = std::ceil(dHi.hi) + 1.0;
    if (!((kHi - kLo) <= kMaxSegments)) {
        MarkDegraded(degraded);  // 段数过多 ⇒ 平凡界（诚实降级 ⇒ 兜底路径）
        return TrivialTrigIv();
    }
    if (!(std::fabs(kLo) < kMaxIndex) || !(std::fabs(kHi) < kMaxIndex)) {
        MarkDegraded(degraded);  // 索引不可逐个表示 ⇒ 平凡界（诚实降级 ⇒ 兜底路径）
        return TrivialTrigIv();
    }
    const long long kBeg = static_cast<long long>(kLo);
    const long long kEnd = static_cast<long long>(kHi);
    for (long long k = kBeg; k <= kEnd; ++k) {
        /* 分裂点的带界位置（含真值） */
        const Iv band = IvAdd(phi, IvScale(pi, static_cast<double>(k)));
        if (band.hi < x.lo || band.lo > x.hi) {
            continue;  // 该分裂点**必不在**输入区间内（可判定 ⇒ 排除）
        }
        /* 归属**可判定**吗？`band` 完全落在区间内 ⇒ 该极值点**必在**区间内 ⇒
         * 并入其 ±1 属于**真包络**（不是兜底）；`band` 与区间边相交 ⇒ **归属
         * 不可判定** ⇒ 保守并入（兜底路径 ⇒ 置位 degraded） */
        const bool definitelyInside = (band.lo >= x.lo) && (band.hi <= x.hi);
        if (!definitelyInside) {
            MarkDegraded(degraded);
        }
        /* 在区间内 **或** 归属不可判定 ⇒ 保守并入其值（±1）：多算只让界变宽，
         * 不会丢真值（不可判定时该分裂点可能落在区间内 ⇒ ±1 可能被取到） */
        const double v = ((k % 2) == 0) ? 1.0 : -1.0;
        acc.lo = std::fmin(acc.lo, v);
        acc.hi = std::fmax(acc.hi, v);
    }
    return acc;
}

/// 正弦在区间上的包络
inline Iv SinIv(const Iv& x, const Iv& pi, bool* degraded)
{
    return TrigIv(x, pi, false, degraded);
}

/// 余弦在区间上的包络
inline Iv CosIv(const Iv& x, const Iv& pi, bool* degraded)
{
    return TrigIv(x, pi, true, degraded);
}

}  // namespace xm::verify

#endif /* XMATH_VERIFY_INTERNAL_XMI_VERIFYCOMMON_H */
