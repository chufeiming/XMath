/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Ortho.cpp
 *  模块:   special（L7 特殊函数） / orthogonal（正交多项式族）
 *  职责:   六族正交多项式的 Clenshaw 三步递推求值（f32 与 f64 两档同源）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **Clenshaw 骨架：本文件自写**（L7 第一批的 `XmI_Elementary.hpp` 与
 *      `XmI_Gamma.hpp` 内**没有**可复用的 Clenshaw；另一路权的
 *      `XmI_SpecialCommon.h` 里那个是"切比雪夫级数求值"，与本处要的"三项
 *      递推的后向递推"**不是同一件事**，且该文件属他人路权 ⇒ 不可复用）。
 *      本文件用**单项式归一化**的通用形式自写并逐点用 MPFR 复核。
 *
 *      **归一化形式**：把六族的三项递推统一写成
 *          p_{k+1} = (x·A_k + B_k)·p_k + C_k·p_{k−1}
 *      （"单项式归一化"：x 的系数单独成一项 A_k，常数项 B_k 不含 x）⇒ 六族
 *      共用**同一个** Clenshaw 递推骨架，只有 A/B/C 的解析公式不同。
 *
 *      **Clenshaw 后向递推的推导**（自写，已代数验证）：设
 *      p_n = r_k·p_k + s_k·p_{k−1}，由 p_k = (x·A_{k−1}+B_{k−1})·p_{k−1}
 *      + C_{k−1}·p_{k−2} 消去 p_k 得
 *          r_{k−1} = r_k·(x·A_{k−1}+B_{k−1}) + s_k
 *          s_{k−1} = r_k·C_{k−1}
 *      初值 r_{n−1} = x·A_{n−1}+B_{n−1}、s_{n−1} = C_{n−1}，倒推到 k = 1 后
 *      取 p_n = r_1·p_1 + s_1·p_0。（Legendre n = 3 已手算复核 ⇒
 *      P_3 = (5x³−3x)/2 ✓）
 *
 *      **为什么必须分两条路径**（这是本文件最关键的数值事实）：三项递推有
 *      **极大解**与**极小解**两个方向。
 *      · |x| ≤ 1（Legendre/Chebyshev/Jacobi/Gegenbauer 的支撑区间）：多项式
 *        是**极小解**（有界振荡）⇒ **前向**递推不稳定（误差按 n²u 放大并被
 *        极大解污染）⇒ 必须走 **Clenshaw 后向递推**（后向稳定）。
 *      · |x| > 1：多项式是**极大解**（指数增长）⇒ 前向递推稳定，而 Clenshaw
 *        后向递推对应**退化解**（指数级病态）⇒ 必须走**前向递推**。
 *      ⇒ 逐族给出切换点（见 UseClenshaw），并用 MPFR 逐点复核。
 *      11 篇 §4.7 只说"六族都用 Clenshaw"，未区分这两个区 ⇒ 偏差已登记。
 *
 *      **溢出用"尾数 + 二进制指数"处理**：Hermite / Laguerre 在大 n、大 x 时
 *      指数增长 ⇒ 内部把工作量表示成 (尾数, 指数) ⇒ 不依赖任何单一 double 的
 *      量程；只有最终结果超出 f64 范围时才返回 XM_NUMERIC。
 *
 *      **误差界**：|真值 − 值| <= 8·n·u·(工作区最大量级) + 8·u·|值|，其中 u
 *      为 double 的单位舍入；n 越大越宽（n 步递推的舍入累积 + 递推系数的
 *      舍入）—— 如实反映，不假装精确（11 篇 §4.7）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、core/status（XmStatus）
 *  导出:   XmSpecial_OrthoEval、XmSpecial_OrthoEvalF
 *  不变量: ① 失败路径不写 value / err；② NaN 入参 ⇒ XM_BAD_PARAM；
 *          ③ 定义域外（Jacobi 的 α/β、Gegenbauer 的 λ）⇒ XM_DOMAIN；
 *          ④ 结果溢出 ⇒ XM_NUMERIC；⑤ 同输入两次调用逐位相同
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第二批 —— 正交多项式族）
 *      2026-11-15  rev2  **修 f32 档末位舍入项的单侧间距缺陷**（R12 波 W-L7F32）：
 *                      旧写法 `nextafterf(f, +∞) − f` 对**负** f 取的是**向零**
 *                      方向的邻居 ⇒ 在 **2 的幂**处（IEEE-754 的间距单侧）把末位
 *                      舍入项**算小一倍** ⇒ `err.abs` 小于真实可能的舍入误差
 *                      ⇒ 违反 D-22（界必须是上界）⇒ 改为按「远离零」的邻居取间距。
 *                      ★ **公共 API 签名与 ABI 零漂移**（只改误差界的**取值**，
 *                      不改任何声明与状态码集合 ⇒ 不触发 ABI 基线重生成）。
 *============================================================================*/
#include "XMath/Special/Orthogonal.h"

#include <cmath>
#include <limits>

namespace {

/// double 的单位舍入（u = 2^-53）
constexpr double kUnitRoundoff = 1.11022302462515654e-16;

/// 误差界里的安全系数（递推系数本身的舍入 + 递推步数的累积）
constexpr double kBoundSafety = 8.0;

/// 工作区归一化的阈值（|r|,|s| 超过 2^±400 时做一次精确的二进制缩放）
constexpr int kNormalizeLimit = 400;

/// 三项递推的单项式归一化系数
/// @note 统一形态：p_{k+1} = (x·a + b)·p_k + c·p_{k−1}
struct Coef {
    double a;  ///< x 的系数
    double b;  ///< 常数项
    double c;  ///< p_{k−1} 的系数
};

/// 第 k 步（p_k → p_{k+1}）的三项递推系数
/// @param[in]  family 族
/// @param[in]  k      步号（k >= 1）
/// @param[in]  params 族参数（Jacobi 2 个 / Gegenbauer 1 个 / 其余不用）
/// @param[out] out    系数
/// @return true 表示该族有定义
bool FamilyCoef(uint8_t family, int32_t k, const double* params, Coef* out)
{
    const double kd = static_cast<double>(k);
    switch (family) {
    case XM_ORTHO_LEGENDRE:
        /* (k+1)P_{k+1} = (2k+1)x·P_k − k·P_{k−1} */
        out->a = (2.0 * kd + 1.0) / (kd + 1.0);
        out->b = 0.0;
        out->c = -kd / (kd + 1.0);
        return true;
    case XM_ORTHO_CHEBYSHEV:
        /* T_{k+1} = 2x·T_k − T_{k−1} */
        out->a = 2.0;
        out->b = 0.0;
        out->c = -1.0;
        return true;
    case XM_ORTHO_JACOBI: {
        /* 2(k+1)(k+1+α+β)(2k+α+β)P_{k+1}
         *   = (2k+α+β+1)[(2k+α+β+1)(2k+α+β+2)x + α²−β²]P_k
         *     − 2(k+α)(k+β)(2k+α+β+2)P_{k−1} */
        const double alpha = params[0];
        const double beta = params[1];
        const double s = 2.0 * kd + alpha + beta;
        const double d1 = kd + 1.0;
        const double d2 = d1 + alpha + beta;
        out->a = (s + 1.0) * (s + 2.0) / (2.0 * d1 * d2);
        out->b = (s + 1.0) * (alpha * alpha - beta * beta) / (2.0 * d1 * d2 * s);
        out->c = -(kd + alpha) * (kd + beta) * (s + 2.0) / (d1 * d2 * s);
        return true;
    }
    case XM_ORTHO_HERMITE:
        /* H_{k+1} = 2x·H_k − 2k·H_{k−1}（物理学家定义） */
        out->a = 2.0;
        out->b = 0.0;
        out->c = -2.0 * kd;
        return true;
    case XM_ORTHO_GEGENBAUER: {
        /* (k+1)C_{k+1}^λ = 2(k+λ)x·C_k^λ − (k+2λ−1)C_{k−1}^λ */
        const double lam = params[0];
        out->a = 2.0 * (kd + lam) / (kd + 1.0);
        out->b = 0.0;
        out->c = -(kd + 2.0 * lam - 1.0) / (kd + 1.0);
        return true;
    }
    case XM_ORTHO_LAGUERRE:
        /* (k+1)L_{k+1} = (2k+1−x)·L_k − k·L_{k−1}（α = 0 的标准型） */
        out->a = -1.0 / (kd + 1.0);
        out->b = (2.0 * kd + 1.0) / (kd + 1.0);
        out->c = -kd / (kd + 1.0);
        return true;
    default:
        return false;
    }
}

/// 各族的 p_0 与 p_1
/// @note p_0 ≡ 1（全部六族）；p_1 逐族不同
bool FamilyInit(uint8_t family, const double* params, double x, double* p0, double* p1)
{
    switch (family) {
    case XM_ORTHO_LEGENDRE:
        *p0 = 1.0;
        *p1 = x;
        return true;
    case XM_ORTHO_CHEBYSHEV:
        *p0 = 1.0;
        *p1 = x;
        return true;
    case XM_ORTHO_JACOBI: {
        const double alpha = params[0];
        const double beta = params[1];
        *p0 = 1.0;
        *p1 = 0.5 * ((alpha - beta) + (alpha + beta + 2.0) * x);
        return true;
    }
    case XM_ORTHO_HERMITE:
        *p0 = 1.0;
        *p1 = 2.0 * x;
        return true;
    case XM_ORTHO_GEGENBAUER:
        *p0 = 1.0;
        *p1 = 2.0 * params[0] * x;
        return true;
    case XM_ORTHO_LAGUERRE:
        *p0 = 1.0;
        *p1 = 1.0 - x;
        return true;
    default:
        return false;
    }
}

/// 求值路径的选择：Clenshaw 后向递推（极小解区）/ 前向递推（极大解区）
/// @note 依据见文件头说明"为什么必须分两条路径"。切换点逐族不同：
///       · Legendre / Chebyshev / Jacobi / Gegenbauer：|x| = 1（支撑区间端点）
///       · Hermite：|x| = √(2n)（振荡区的转折点）
///       · Laguerre：x ∈ [0, 4n+2]（最大零点的渐近位置）
bool UseClenshaw(uint8_t family, int32_t n, double x)
{
    const double ax = std::fabs(x);
    const double nd = static_cast<double>(n);
    switch (family) {
    case XM_ORTHO_LEGENDRE:
    case XM_ORTHO_CHEBYSHEV:
    case XM_ORTHO_JACOBI:
    case XM_ORTHO_GEGENBAUER:
        return ax <= 1.0;
    case XM_ORTHO_HERMITE:
        return ax <= std::sqrt(2.0 * nd);
    case XM_ORTHO_LAGUERRE:
        return (x >= 0.0) && (x <= 4.0 * nd + 2.0);
    default:
        return true;
    }
}

/// 把 (r, s) 归一到 O(1) 的量级（精确的二进制缩放）
/// @return 需要累加到二进制指数上的量（0 表示未缩放）
int NormalizePair(double* r, double* s)
{
    const double m = std::fmax(std::fabs(*r), std::fabs(*s));
    if (!(m > 0.0) || !Xm_IsFinite(m)) {
        return 0;
    }
    int e = 0;
    std::frexp(m, &e);
    if ((e > kNormalizeLimit) || (e < -kNormalizeLimit)) {
        *r = std::ldexp(*r, -e);
        *s = std::ldexp(*s, -e);
        return e;
    }
    return 0;
}

/// 求值结果
struct EvalResult {
    double value;     ///< 结果
    double absBound;  ///< 绝对误差上界
    bool ok;          ///< false 表示结果溢出（调用方判 XM_NUMERIC）
};

/// Clenshaw 后向递推求值
/// @note 递推骨架见文件头；工作区以 (尾数, 二进制指数) 表示 ⇒ 大 n 不溢出
EvalResult EvalClenshaw(uint8_t family, int32_t n, const double* params, double x, double p0, double p1)
{
    EvalResult out{0.0, 0.0, true};
    Coef co{};
    if (!FamilyCoef(family, n - 1, params, &co)) {
        out.ok = false;
        return out;
    }
    double r = x * co.a + co.b;
    double s = co.c;
    int expo = 0;
    double magAcc = 0.0;
    for (int32_t k = n - 2; k >= 1; --k) {
        if (!FamilyCoef(family, k, params, &co)) {
            out.ok = false;
            return out;
        }
        const double rNew = r * (x * co.a + co.b) + s;
        const double sNew = r * co.c;
        r = rNew;
        s = sNew;
        if (!Xm_IsFinite(r) || !Xm_IsFinite(s)) {
            out.ok = false;
            return out;
        }
        const double m = std::fmax(std::fabs(r), std::fabs(s));
        const double scaled = std::ldexp(m, expo);
        if (scaled > magAcc) {
            magAcc = scaled;
        }
        expo += NormalizePair(&r, &s);
    }
    const double combo = r * p1 + s * p0;
    if (!Xm_IsFinite(combo)) {
        out.ok = false;
        return out;
    }
    const double value = std::ldexp(combo, expo);
    if (!Xm_IsFinite(value)) {
        out.ok = false;
        return out;
    }
    const double comboMag = std::ldexp(std::fabs(combo), expo);
    if (comboMag > magAcc) {
        magAcc = comboMag;
    }
    out.value = value;
    /* 误差界：n 步递推的舍入累积（8·n·u·工作区量级）+ 末位舍入 */
    const double nd = static_cast<double>(n);
    out.absBound = kBoundSafety * nd * kUnitRoundoff * magAcc +
                    kBoundSafety * kUnitRoundoff * std::fabs(value) +
                    0.5 * Xm_UlpSize(value);
    return out;
}

/// 前向递推求值（极大解区：|x| 超出振荡区时前向递推才是稳定方向）
EvalResult EvalForward(uint8_t family, int32_t n, const double* params, double x, double p0, double p1)
{
    EvalResult out{0.0, 0.0, true};
    Coef co{};
    double pPrev = p0;
    double pCur = p1;
    int expo = 0;
    double magAcc = 0.0;
    for (int32_t k = 1; k <= n - 1; ++k) {
        if (!FamilyCoef(family, k, params, &co)) {
            out.ok = false;
            return out;
        }
        /* 预缩放：避免下一次乘法溢出（缩放是精确的，指数另行记账） */
        const double m = std::fmax(std::fabs(pPrev), std::fabs(pCur));
        if (m > 1.0e250) {
            int e = 0;
            std::frexp(m, &e);
            pPrev = std::ldexp(pPrev, -e);
            pCur = std::ldexp(pCur, -e);
            expo += e;
        }
        const double pNext = (x * co.a + co.b) * pCur + co.c * pPrev;
        if (!Xm_IsFinite(pNext)) {
            out.ok = false;
            return out;
        }
        pPrev = pCur;
        pCur = pNext;
        const double scaled = std::ldexp(std::fabs(pCur), expo);
        if (scaled > magAcc) {
            magAcc = scaled;
        }
    }
    const double value = std::ldexp(pCur, expo);
    if (!Xm_IsFinite(value)) {
        out.ok = false;
        return out;
    }
    out.value = value;
    /* 前向递推的舍入累积按 n²u 增长（极大解区的经典结论） */
    const double nd = static_cast<double>(n);
    out.absBound = kBoundSafety * nd * nd * kUnitRoundoff * std::fabs(value) +
                    kBoundSafety * kUnitRoundoff * magAcc +
                    0.5 * Xm_UlpSize(value);
    return out;
}

/// 正交多项式求值的公共模板（f32 / f64 同源）
/// @note 内部一律用 double 递推，最终**单次**舍入到目标档（不引入双重舍入）
template <class T>
XmStatus OrthoImpl(uint8_t family, int32_t n, const T* params, T x, T* value, XmErrBound* err)
{
    if ((value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (family > XM_ORTHO_LAGUERRE) {
        return XM_BAD_PARAM;  // 族枚举越界
    }
    if (n < 0) {
        return XM_BAD_PARAM;  // 阶数非法
    }
    const double xd = static_cast<double>(x);
    if (Xm_IsNaN(xd)) {
        return XM_BAD_PARAM;  // 03 篇 §5.1：NaN 入参是坏参数
    }

    /* 族参数：数量与含义逐族写死（11 篇 §2.4） */
    const bool needsParams = (family == XM_ORTHO_JACOBI) || (family == XM_ORTHO_GEGENBAUER);
    double pAlpha = 0.0;
    double pBeta = 0.0;
    double pLambda = 0.0;
    if (needsParams) {
        if (params == nullptr) {
            return XM_BAD_PARAM;  // 该族必须传参数
        }
        if (family == XM_ORTHO_JACOBI) {
            pAlpha = static_cast<double>(params[0]);
            pBeta = static_cast<double>(params[1]);
            if (Xm_IsNaN(pAlpha) || Xm_IsNaN(pBeta)) {
                return XM_BAD_PARAM;
            }
            if ((pAlpha <= -1.0) || (pBeta <= -1.0)) {
                return XM_DOMAIN;  // 正交性条件 α,β > -1 不满足
            }
        } else {
            pLambda = static_cast<double>(params[0]);
            if (Xm_IsNaN(pLambda)) {
                return XM_BAD_PARAM;
            }
            if (pLambda <= 0.0) {
                return XM_DOMAIN;  // λ <= 0 时 C_n^λ 退化（λ = 0 时恒为 0）
            }
        }
    }
    const double pd[2] = {pAlpha, pBeta};
    const double* pdUse = needsParams ? pd : nullptr;
    const double pl[1] = {pLambda};
    const double* paramsUse = (family == XM_ORTHO_JACOBI) ? pdUse : ((family == XM_ORTHO_GEGENBAUER) ? pl : nullptr);

    if (n == 0) {
        /* p_0 ≡ 1：双精度精确 ⇒ 误差界为 0（真精确，不是"算得很准"） */
        *value = static_cast<T>(1.0);
        err->abs = 0.0;
        err->rel = 0.0;
        return XM_OK;
    }

    double p0 = 1.0;
    double p1 = 0.0;
    if (!FamilyInit(family, paramsUse, xd, &p0, &p1)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(p1)) {
        return XM_NUMERIC;  // p_1 已溢出（如 Hermite 的 2x 在 |x| 极大时）
    }

    EvalResult res{0.0, 0.0, true};
    if (n == 1) {
        res.value = p1;
        /* p_1 由 1~2 次四则运算得到 ⇒ 界取 4u|p_1| + 末位舍入 */
        res.absBound = 4.0 * kUnitRoundoff * std::fabs(p1) + 0.5 * Xm_UlpSize(p1);
    } else if (UseClenshaw(family, n, xd)) {
        res = EvalClenshaw(family, n, paramsUse, xd, p0, p1);
    } else {
        res = EvalForward(family, n, paramsUse, xd, p0, p1);
    }
    if (!res.ok || !Xm_IsFinite(res.value)) {
        return XM_NUMERIC;  // 结果溢出：失败路径不写 value / err
    }

    if constexpr (std::is_same_v<T, float>) {
        const float f = static_cast<float>(res.value);
        if (!Xm_IsFinite(static_cast<double>(f))) {
            return XM_NUMERIC;
        }
        *value = f;
        /* ⚠ **末位舍入项必须按「远离零的方向」取邻居**（R12 波 W-L7F32 实测修）：
         *   旧写法 `nextafterf(f, +∞) − f` 对 **负** f 取到的是**向零方向**的邻居
         *   ⇒ 而 IEEE-754 里 **2 的幂处的间距是单侧的**：f = −2 的上邻居
         *   （−2 + 2^-23）落在**更小**的 binade [1, 2) ⇒ 该间距是 2^-23，而 f 自身
         *   所在 binade [2, 4) 的间距是 2^-22 ⇒ 旧写法在该点把末位舍入项**算小了
         *   一倍**（得 2^-24，而真值上界是 2^-23）⇒ **自报界小于真实可能的舍入
         *   误差** ⇒ 违反 03 篇 §8 / D-22（`XmErrBound` 必须是误差的**上界**）。
         *   实测取证（R12 波 W-L7F32，2026-11-15）：旧写法下 `OrthoEvalF` 的
         *   f32 档在 f = −2 / −1 / −0.5 处 `err.abs` 分别只有
         *   5.96e-08 / 2.98e-08 / 1.49e-08，而末位舍入项的真值上界是
         *   1.19e-07 / 5.96e-08 / 2.98e-08 ⇒ 逐点对账在 **45 个点**上判红。
         *   ⇒ 改为按「远离零」的邻居取间距：正数取 +∞ 方向、负数取 −∞ 方向
         *   （该方向落在**更大**的 binade ⇒ 间距是**保守的上界**）。
         *   ★ 对 f = 0（含 −0）：`(f < 0.0f)` 为假 ⇒ 取 +∞ 方向 ⇒ 间距 = 最小
         *   次正规数 ⇒ 末位项 = 0.5·denorm_min（与 `Xm_UlpSize(0)` 的口径一致）。 */
        const float away = (f < 0.0f) ? std::nextafterf(f, -std::numeric_limits<float>::infinity())
                                     : std::nextafterf(f, std::numeric_limits<float>::infinity());
        const double halfUlp =
            0.5 * static_cast<double>(std::fabs(static_cast<double>(away) - static_cast<double>(f)));
        err->abs = res.absBound + halfUlp;
        err->rel = (f != 0.0f) ? (err->abs / std::fabs(static_cast<double>(f))) : 0.0;
    } else {
        *value = res.value;
        err->abs = res.absBound;
        err->rel = (res.value != 0.0) ? (res.absBound / std::fabs(res.value)) : 0.0;
    }
    return XM_OK;
}

} /* namespace */

extern "C" {

XmStatus XmSpecial_OrthoEval(uint8_t family, int32_t n, const double* params, double x, double* value,
                              XmErrBound* err)
{
    return OrthoImpl<double>(family, n, params, x, value, err);
}

XmStatus XmSpecial_OrthoEvalF(uint8_t family, int32_t n, const float* params, float x, float* value,
                               XmErrBound* err)
{
    return OrthoImpl<float>(family, n, params, x, value, err);
}

} /* extern "C" */
