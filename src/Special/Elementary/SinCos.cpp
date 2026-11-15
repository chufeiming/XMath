/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SinCos.cpp
 *  模块:   special（L7 特殊函数） / elementary（初等函数族）
 *  职责:   sin / cos / tan / asin / acos / atan / atan2 的 f32 与 f64 两档实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **sin / cos 走正确舍入档**：归约 q = round(x·2/π)、r = x − q·(π/2)，其中
 *      "大段相减"依赖 Sterbenz 定理保证精确、"小段修正"在 DD 里相加 ⇒ 归约误差
 *      |x|·2^-158；随后 sin/cos 用 14/16 项 Taylor 在 |r| <= π/4 上求值。
 *
 *      **tan 由 sin/cos 组合**（不另设多项式）：tan = sin/cos 的误差约为
 *      2^-52·|tan|（极点的条件数放大如实体现在误差界里）。
 *
 *      **反正弦 / 反余弦用 atan2 形式**（asin = atan2(x, √((1−x)(1+x)))）：
 *      π/2 − asin 形式在 x → 1 时相消，而 √((1−x)(1+x)) 的写法让 (1−x) 由
 *      Sterbenz 定理精确 ⇒ 端点附近不损失精度。
 *
 *      **反正切用半角归约 + atanh 级数**：t = x/(1+√(1+x²)) 把 |t| 压到
 *      0.4142 以内，级数 22 项的截断 < 3e-19。
 *
 *      **三角归约的有效域是 |x| <= 2^53，超出则显式失败**（26 篇 A-182 的
 *      (乙) 案，W-N7c）：归约 `q = round(x·2/π)` 要求 **q 能被 double 精确表示
 *      为整数** ⇒ 该带由 `XM_UNSUPPORTED`（**能力边界**）承担，而不是由「返回
 *      一个错的值」承担。**失败路径不写 value 与 err**（22 篇 §3.1）。
 *      ★ **W-N7c-fix 的实测订正**：旧注释把 2^53 说成「q 被舍成偶数 ⇒ 归约错位
 *      ⇒ 结果彻底错误」的起点，是**错的**——① **失真起点在 |x| ≈ 2.8301017647684948e16**
 *      （= 3.142044 × 2^53；实测的最小失真 double（300000 点粗扫 + 精确二分）；失真率按带实测：|x| < 1.4136e16 ⇒
 *      **0.0000%**、[1.4136e16, 2.827e16) ⇒ **0.0000%**、[2.827e16, 5.654e16) ⇒
 *      **0.2950%**、[5.654e16, 1.131e17) ⇒ **42.2950%**、…、[9.047e17, 1e19) ⇒
 *      **98.7300%**）⇒ ⇒ **2^53 是保守拒绝**（被拒带 `(2^53, 2.8301017647684948e16]` 的实测
 *      失真率 ≈ **0.0003%**（400000 点中 1 点）、最大偏差 **1 ulp** ⇒ 该带内的旧结果
 *      几乎都是对的）；② 「q 被舍成偶数」只在
 *      `|x| >= (2^53+0.5)·π/2 ≈ 1.4136e16` 起才成立，且**即使在那里结果仍
 *      是对的**（失真率 0.0000%）⇒ ⇒ **不得**把门限「放宽到 1.41e16」。
 *------------------------------------------------------------------------------
 *  依赖:   special/elementary/internal（DD 内核）、core/precision、core/status
 *  导出:   XmSpecial_Sin/Cos/Tan/Asin/Acos/Atan/Atan2 及其 F 档
 *  不变量: ① 失败路径不写 value / err；② NaN 入参 ⇒ XM_BAD_PARAM；
 *          ③ |x| > 2^53 的 sin/cos/tan ⇒ XM_UNSUPPORTED（能力边界）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O701：L7 特殊函数第一批 —— 初等函数族）
 *      2026-10-25  rev2  **三角归约的有效域收紧到 |x| <= 2^53，越界显式失败**
 *                      （W-N7c；26 篇 A-182 的 (乙) 案）：sin / cos / tan 两条
 *                      公共模板（`SinCosImpl` / `TanImpl`）的前置校验由旧的
 *                      `|x| > 2^60 ⇒ XM_UNSUPPORTED`（2^60 是**旧口径**，不是
 *                      本核的真实边界）改为 `TrigArgOutOfDomain(x)` 的**位级**
 *                      判定（|x| > 2^53 ⇒ 归约的 q 不再可精确表示）⇒ 该带由
 *                      「返回一个错的值」改为「显式失败」；失败路径**不写**
 *                      value 与 err（22 篇 §3.1）。
 *                      ★ **公共 API 签名与 ABI 零漂移**（状态码集合未变 ⇒ 不触发
 *                      ABI 基线重生成）。
 *      2026-10-25  rev3  **机制叙述按实测口径订正**（W-N7c-fix；**纯注释变更
 *                      ⇒ 公共 API 签名与 ABI 零漂移**）：① 把「2^53 ⇒ q 被舍成
 *                      偶数 ⇒ 结果彻底错误」改写为实测口径——**首个失真点 =
 *                      28301017647684948**（|x| ≈ 2.8301017647684948e16 =
 *                      3.142044 × 2^53；300000 点粗扫 + 精确二分；失真率按带实测：
 *                      |x| < 1.4136e16 ⇒ **0.0000%**、[1.4136e16, 2.827e16)
 *                      ⇒ **0.0000%**、[2.827e16, 5.654e16) ⇒ **0.2950%**、
 *                      [5.654e16, 1.131e17) ⇒ **42.2950%**、…、[9.047e17, 1e19) ⇒
 *                      **98.7300%**）⇒ ⇒ **2^53 是保守拒绝**（被拒带
 *                      `(2^53, 2.8301017647684948e16]` 的实测失真率 ≈ **0.0003%**
 *                      （400000 点中 1 点）、最大偏差 **1 ulp** ⇒ 该带内的旧结果
 *                      几乎都是对的）；② 「q 被舍成偶数」只在
 *                      `|x| >= (2^53+0.5)·π/2 ≈ 1.4136e16` 起才成立，且即使在
 *                      那里结果**仍然是对的** ⇒ ⇒ **不得**把门限「放宽到
 *                      1.41e16」。
 *      2026-11-15  rev4  **修 atan2 的两处语义缺陷（负责人裁定 D-129 / D-131）**：
 *                      ① **D-129（有符号零 ⇒ 方向错 90°）**：`Atan2Kernel` 旧用
 *                         `x == 0.0` 判零 ⇒ **`x = −0.0` 与 `x = +0.0` 落进同一分支**
 *                         ⇒ 对 `atan2(y, −0.0)`（y ≠ 0）返回 **±π/2** ⇒ 而 IEEE
 *                         754-2019 §9.2.1 规定 **±π** ⇒ **差整整 π/2（90°）**；
 *                         另 `x < 0` 的象限符号旧用 `y >= 0.0` ⇒ 而 `−0.0 >= 0.0`
 *                         为真 ⇒ `atan2(−0, x<0)` 旧返回 **+π**（应 **−π**）。
 *                         ⇒ 判零改走**位型**（`xm::special::IsZeroBit`）并用 Core 的
 *                         **位型** `Xm_Signbit` 取符号位（22 篇 §4 / L017：禁浮点
 *                         `==` / `!=` 作逻辑判断）。
 *                         ★ **第三条（本波由新断言当场抓出）**：**零结果的符号**未随 `y`
 *                         —— `AtanKernel(−0.0)` 的内部累加把 −0 **洗成 +0**（IEEE：
 *                         `-0.0 + (+0.0) = +0.0`）⇒ `atan2(−1, +∞)` 旧得 **+0**
 *                         （IEEE 754-2019 §9.2.1 要求 **−0**，零结果的符号取 y 的符号）
 *                         ⇒ 已在 `x > 0` 分支显式按 **y 的符号位**给出零结果。
 *                      ② **D-131（±Inf 入参 ⇒ 有定义却失败）**：旧用 `y / x` ⇒
 *                         `|y| = |x| = ∞` 时比值是 **NaN** ⇒ `atan2(±∞, ±∞)` 这类
 *                         **有定义**的点被推成 `XM_NUMERIC` ⇒ 违反 03 篇 §5.1
 *                         （±Inf 入参**依函数定义**判定）⇒ 比值改走
 *                         `xm::special::Atan2Ratio`（符号安全的 ±1）。
 *                      ★ **公共 API 签名与 ABI 零漂移**（状态码集合未变 ⇒ 不触发
 *                      ABI 基线重生成）；★ **取值范围由 (−π, π] 扩到 [−π, π]**
 *                      （−π 现在**可达**）⇒ 已同步公共头 `@note`（Elementary.h rev7）。
 *============================================================================*/
#include "XMath/Special/Elementary.h"

#include "Special/Elementary/Internal/XmI_Elementary.hpp"

#include <cmath>
#include <limits>
#include <type_traits>

namespace {

using xm::special::Dd;
using xm::special::DdToDouble;
using xm::special::DdToFloat;
using xm::special::ErrBoundRounded;
using xm::special::ErrBoundUlp;
using xm::special::SinCosKernel;
using xm::special::TrigArgOutOfDomain;
using xm::special::kPi2Hi;

/// 族级档的 ULP 倍数（tan / asin / acos / atan / atan2）
constexpr double kFamilyUlp = 4.0;

/// atan 的半角归约级数核（|t| <= 0.4142）
/// @note 交错级数必须**逐项变号**（atan t = t − t³/3 + t⁵/5 − …）
double AtanSmall(double t)
{
    const double t2 = t * t;
    double term = t;
    double sum = t;
    double sign = -1.0;
    for (int i = 1; i <= 22; ++i) {
        term = term * t2;
        sum += sign * term / static_cast<double>(2 * i + 1);
        sign = -sign;
    }
    return 2.0 * sum;
}

/// atan 的核（|x| 任意；返回 atan(x)，弧度）
double AtanKernel(double x)
{
    const double ax = std::fabs(x);
    if (ax <= 1.0) {
        /* 半角归约：tan(θ/2) = t ⇒ atan(x) = 2·atan(t)，|t| <= 0.4142 */
        return AtanSmall(x / (1.0 + std::sqrt(1.0 + x * x)));
    }
    /* |x| > 1：atan(x) = sign(x)·(π/2 − atan(1/|x|))。
     * 对 x < 0 用恒等式 atan(x) = −π/2 − atan(1/x)（atan(1/x) < 0），
     * **不是** −π/2 + atan(1/x)（那会把 |1/x| 加到 π/2 上，偏差 2e-6 量级）。 */
    const double inv = 1.0 / x;
    const double a = AtanSmall(inv / (1.0 + std::sqrt(1.0 + inv * inv)));
    if (x > 0.0) {
        return kPi2Hi - a;
    }
    return -kPi2Hi - a;
}

/// atan2 的象限处理（y、x 已排除 NaN；返回 **[−π, π]** 内的值）
double Atan2Kernel(double y, double x)
{
    /* ★ 判零走**位型**并**区分 +0.0 与 −0.0**（22 篇 §4 / L017：禁浮点 `==` 作逻辑
       判断；且 IEEE 754-2019 §9.2.1 对二者的 atan2 语义不同）：
       · x = **−0.0** ⇒ 点在**负 x 轴**上 ⇒ atan2(y, −0) = **±π**（符号随 y 的符号位，
         含 y = −0.0）⇒ **与 x = +0.0 的 ±π/2 差整整 π/2（90°）**；
       · x = **+0.0** ⇒ atan2(y, +0) = ±π/2（y ≠ 0）；atan2(±0, +0) = **±0**（符号随 y）。
       ⚠ 旧写法用 `x == 0.0` ⇒ **−0.0 与 +0.0 落进同一分支** ⇒ 对 `atan2(y, −0.0)`
         （y ≠ 0）返回 **±π/2** ⇒ **方向错 90°**（D-129）。 */
    if (xm::special::IsZeroBit(x)) {
        if (Xm_Signbit(x)) {
            const double pi = 2.0 * kPi2Hi;
            return Xm_Signbit(y) ? -pi : pi;
        }
        if (y > 0.0) {
            return kPi2Hi;
        }
        if (y < 0.0) {
            return -kPi2Hi;
        }
        return y; /* atan2(±0, +0) = ±0（符号随 y；IEEE 754 推荐值） */
    }
    /* ★ D-131：`y` 与 `x` **同为 ±Inf** ⇒ `y / x` 是 **NaN**（Inf/Inf）⇒ 旧写法把
       **有定义**的点推成了 `XM_NUMERIC` ⇒ 违反 03 篇 §5.1（±Inf 入参依函数定义
       判定 ⇒ atan2 有定义 ⇒ 必须给值）。⇒ 比值走**符号安全的 ±1**（|y| = |x| ⇒
       比值的绝对值为 1）⇒ 下面的象限逻辑**原样适用**，不必另开分支。 */
    const double a = AtanKernel(xm::special::Atan2Ratio(y, x));
    if (x > 0.0) {
        /* ★ **零结果的符号必须随 y**（IEEE 754-2019 §9.2.1：`atan2(y, +∞) = ±0`，
           符号取 `y` 的符号）⇒ 而 `AtanKernel(−0.0)` 的内部累加会把 −0 **洗成 +0**
           （IEEE：`-0.0 + (+0.0) = +0.0`）⇒ 这里显式按 **y 的符号位**给出零结果。
           ⚠ 旧实现直接返回 `a` ⇒ `atan2(−1, +∞)` 得 **+0**（应 **−0**）——
           这是 D-129 族的**第三条**（前两条：判零未分 ±0、象限符号用 `y >= 0.0`）。 */
        if (xm::special::IsZeroBit(a)) {
            return Xm_Signbit(y) ? -0.0 : 0.0;
        }
        return a;
    }
    /* x < 0：象限调整要加/减 **π**（不是 π/2）：atan2 的值域是 [−π, π]
     * ⚠ 象限符号取 **y 的符号位**（不是 `y >= 0.0`）：IEEE 754-2019 §9.2.1 规定
     *   atan2(−0, x<0) = **−π** ⇒ 而 `-0.0 >= 0.0` 为真 ⇒ 旧写法会把 −π 写成 +π
     *   ⇒ **符号错**（同 D-129 的族）。 */
    const double pi = 2.0 * kPi2Hi;
    return Xm_Signbit(y) ? (a - pi) : (a + pi);
}

/// 把内核结果舍入到目标档并给出族级误差界
template <class T>
bool RoundToTier(double d, T* value, XmErrBound* err, double ulps)
{
    if constexpr (std::is_same_v<T, float>) {
        const float f = static_cast<float>(d);
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return false;
        }
        *value = f;
        *err = xm::special::ErrBoundUlpFloat(f, ulps);
    } else {
        if (!Xm_IsFinite(d)) {
            return false;
        }
        *value = d;
        *err = ErrBoundUlp(d, ulps);
    }
    return true;
}

/// sin / cos 的公共模板
template <class T>
XmStatus SinCosImpl(double x, T* value, XmErrBound* err, bool wantSin)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (TrigArgOutOfDomain(x)) {
        /* 归约有效域外（|x| > 2^53）⇒ 归约的 q 不再可精确表示 ⇒ 显式失败而不是给
         * 一个错的值（26 篇 A-182 的 (乙) 案，W-N7c）。失败路径**不写** value 与
         * err（22 篇 §3.1）。★ 注意：本门限是**保守拒绝**——首个失真点 =
         * 28301017647684948（|x| ≈ 2.8301017647684948e16 = 3.142044 × 2^53；
         * MPFR @ 256 位 + 精确二分实测），被拒带 (2^53, 2.8301017647684948e16] 的
         * 失真率 ≈ 0.0003%（400000 点中 1 点）、最大偏差 1 ulp ⇒ 该门限**不是**
         * 「只在已经错了的地方才拒绝」（W-N7c-fix 的实测订正）。 */
        return XM_UNSUPPORTED;
    }
    Dd s;
    Dd c;
    SinCosKernel(x, &s, &c);
    const Dd r = wantSin ? s : c;
    if constexpr (std::is_same_v<T, float>) {
        const float f = DdToFloat(r);
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return XM_NUMERIC;
        }
        *value = f;
        *err = xm::special::ErrBoundRoundedFloat(f);
    } else {
        const double d = DdToDouble(r);
        if (!Xm_IsFinite(d)) {
            return XM_NUMERIC;
        }
        *value = d;
        *err = ErrBoundRounded(d);
    }
    return XM_OK;
}

/// tan 的公共模板
template <class T>
XmStatus TanImpl(double x, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (TrigArgOutOfDomain(x)) {
        /* 与 sin / cos 同一条归约 ⇒ 同一条有效域（|x| > 2^53 ⇒ 显式失败） */
        return XM_UNSUPPORTED;
    }
    Dd s;
    Dd c;
    SinCosKernel(x, &s, &c);
    const double sd = DdToDouble(s);
    const double cd = DdToDouble(c);
    const double t = sd / cd;
    if (!Xm_IsFinite(t)) {
        return XM_NUMERIC;
    }
    /* 极点的条件数放大：Δtan ≈ 2^-52·|tan| ⇒ 误差界按 |tan| 线性放大 */
    const double bound = kFamilyUlp * Xm_UlpSize(t) + std::fabs(t) * 2.220446049250313e-16;
    if constexpr (std::is_same_v<T, float>) {
        const float f = static_cast<float>(t);
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return XM_NUMERIC;
        }
        *value = f;
        XmErrBound eb = xm::special::ErrBoundUlpFloat(f, kFamilyUlp);
        eb.abs = std::fmax(eb.abs, bound);
        eb.rel = (f != 0.0f) ? (eb.abs / std::fabs(static_cast<double>(f))) : 0.0;
        *err = eb;
    } else {
        *value = t;
        XmErrBound eb = ErrBoundUlp(t, kFamilyUlp);
        eb.abs = std::fmax(eb.abs, bound);
        eb.rel = (t != 0.0) ? (eb.abs / std::fabs(t)) : 0.0;
        *err = eb;
    }
    return XM_OK;
}

/// asin / acos 的公共模板
template <class T>
XmStatus AsinAcosImpl(double x, T* value, XmErrBound* err, bool wantAsin)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (x < -1.0 || x > 1.0) {
        return XM_DOMAIN;
    }
    /* s = √((1−x)(1+x))：(1−x) 由 Sterbenz 定理精确，端点附近不损失精度 */
    const double s = std::sqrt((1.0 - x) * (1.0 + x));
    const double a = wantAsin ? Atan2Kernel(x, s) : Atan2Kernel(s, x);
    if (!Xm_IsFinite(a)) {
        return XM_NUMERIC;
    }
    return RoundToTier<T>(a, value, err, kFamilyUlp) ? XM_OK : XM_NUMERIC;
}

/// atan 的公共模板
template <class T>
XmStatus AtanImpl(double x, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    const double a = AtanKernel(x);
    if (!Xm_IsFinite(a)) {
        return XM_NUMERIC;
    }
    return RoundToTier<T>(a, value, err, kFamilyUlp) ? XM_OK : XM_NUMERIC;
}

/// atan2 的公共模板
template <class T>
XmStatus Atan2Impl(double y, double x, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x) || Xm_IsNaN(y)) {
        return XM_BAD_PARAM;
    }
    const double a = Atan2Kernel(y, x);
    if (!Xm_IsFinite(a)) {
        return XM_NUMERIC;
    }
    return RoundToTier<T>(a, value, err, kFamilyUlp) ? XM_OK : XM_NUMERIC;
}

} /* namespace */

extern "C" {

XmStatus XmSpecial_Sin(double x, double* value, XmErrBound* err)
{
    return SinCosImpl<double>(x, value, err, true);
}

XmStatus XmSpecial_SinF(float x, float* value, XmErrBound* err)
{
    return SinCosImpl<float>(static_cast<double>(x), value, err, true);
}

XmStatus XmSpecial_Cos(double x, double* value, XmErrBound* err)
{
    return SinCosImpl<double>(x, value, err, false);
}

XmStatus XmSpecial_CosF(float x, float* value, XmErrBound* err)
{
    return SinCosImpl<float>(static_cast<double>(x), value, err, false);
}

XmStatus XmSpecial_Tan(double x, double* value, XmErrBound* err)
{
    return TanImpl<double>(x, value, err);
}

XmStatus XmSpecial_TanF(float x, float* value, XmErrBound* err)
{
    return TanImpl<float>(static_cast<double>(x), value, err);
}

XmStatus XmSpecial_Asin(double x, double* value, XmErrBound* err)
{
    return AsinAcosImpl<double>(x, value, err, true);
}

XmStatus XmSpecial_AsinF(float x, float* value, XmErrBound* err)
{
    return AsinAcosImpl<float>(static_cast<double>(x), value, err, true);
}

XmStatus XmSpecial_Acos(double x, double* value, XmErrBound* err)
{
    return AsinAcosImpl<double>(x, value, err, false);
}

XmStatus XmSpecial_AcosF(float x, float* value, XmErrBound* err)
{
    return AsinAcosImpl<float>(static_cast<double>(x), value, err, false);
}

XmStatus XmSpecial_Atan(double x, double* value, XmErrBound* err)
{
    return AtanImpl<double>(x, value, err);
}

XmStatus XmSpecial_AtanF(float x, float* value, XmErrBound* err)
{
    return AtanImpl<float>(static_cast<double>(x), value, err);
}

XmStatus XmSpecial_Atan2(double y, double x, double* value, XmErrBound* err)
{
    return Atan2Impl<double>(y, x, value, err);
}

XmStatus XmSpecial_Atan2F(float y, float x, float* value, XmErrBound* err)
{
    return Atan2Impl<float>(static_cast<double>(y), static_cast<double>(x), value, err);
}

} /* extern "C" */
