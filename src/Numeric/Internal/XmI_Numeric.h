/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Numeric.h
 *  模块:   numeric（L6 数值方法） / internal（层内私有数值内核）
 *  职责:   本层共用的数值原语：对称三对角特征分解、Gauss–Legendre 与 Chebyshev
 *          节点生成、Chebyshev 递推与离散余弦变换、E1 舍入上界、三对角求解
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 节点生成一律走「Jacobi 矩阵 + QL 隐式移位」，不引入三角函数**：
 *      Chebyshev 节点与 Gauss–Legendre 节点在数学上分别是各自 Jacobi 矩阵的
 *      特征值（Golub–Welsch）。走特征值路线 ⇒ 节点生成**只用四则运算与开方**，
 *      既满足 03 篇 §6.2「超越函数必须自研、不得依赖系统 libm」，也免去
 *      「自研 cos 的最后 1–2 ulp 误差会污染节点」的二次误差源。代价是本文件
 *      需要一份对称三对角 QL 特征分解（约 60 行），这是**一次性**代价。
 *
 *      **R2 误差界只承载「可算的 E1 舍入部分」，估计一律走独立字段**：
 *      10 篇 §4.9 的映射表规定，本层唯一能给出**真上界**的是 E1（舍入）部分：
 *      对固定规则 `|fl(I) − I| ≤ γ_{2n}·Σ|f_i|·w_i`（γ_k = k·u/(1−k·u)）。
 *      本文件提供 `E1Bound` 作为该口径的**唯一实现**，避免各 TU 各算一遍
 *      系数而漂移；离散化误差（规则差）由各算法自己产出为**估计**。
 *
 *      **R3 插值型求积的权由「矩条件 + DCT 结构」闭式给出，不做稠密求逆**：
 *      Clenshaw–Curtis 的权满足 `V·w = μ`（V 为 Chebyshev 基下的 Vandermonde，
 *      μ_j = ∫T_j dx）。V 是离散余弦变换结构，其逆为 `(2/N)·M·V·M`（M 为
 *      首末行折半的对角阵）⇒ 权可 O(N²) 直接算出，**不需要 O(N³) 的稠密
 *      求逆**（后者在 N=32 时条件数已把权精度压到 1e-14，谱精度插值会被它吃掉）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、numeric/chebyshev（三个上界宏的**唯一
 *          公共定义点**）、numeric/quadrature、numeric/interpolation、numeric/root、
 *          numeric/differentiate、numeric/ode
 *  导出:   xm::numeric 命名空间内的层内原语（TridiagEigen、GaussLegendreRule、
 *          ChebyshevNodesGauss、ChebyshevNodesLobatto、ChebyshevT、ChebyshevU、
 *          ChebyshevDctTransform、ChebyshevDerivativeCoeffs、ClenshawEval、
 *          E1Bound、SolveTridiagonal、NonFinite）
 *  不变量: E1Bound 返回值恒非负且有限（入参有限时）；ChebyshevT/U 的输出长度
 *          恒为 n+1；TridiagEigen 成功时特征值按升序返回
 *  线程:   reentrant（全部为无状态纯函数；局部缓冲不入共享状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O601：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：新增层内上界三元组
 *                      （kMaxNodes / kMaxWorkElems / kMaxSegments）并给每个
 *                      内部缓冲的分配点加上界判红 —— 分配量从此有**可证上界**，
 *                      越界在**分配之前**就被拒（25 篇 §3：分配失败必须被处理）
 *      2026-10-23  rev3  W18（负责人裁定二 / 三）：层内上界常量**删除**，改为
 *                      **直接引用公共宏** XM_NUMERIC_MAX_NODES / _WORK_ELEMS /
 *                      _SEGMENTS（定义在 numeric/chebyshev）⇒ 公共面与实现面
 *                      只留一份数字；并修掉 `GammaK(2 * maxTerms)` 形态的
 *                      **有符号溢出 UB**（运算次数改在 double 上算）
 *      2026-10-25  rev4  W-N6g（求根诊断出参撒谎整改）：`BrentOutcome` 增内部
 *                      判别位 `reasonSet`（「`reason` 是否被写」）⇒ 回调失败
 *                      （`f` 返回非 `XM_OK`）时**不写** `reason`、不置判别位
 *                      （22 篇 §3.1 的 E2③「无意义时不写」）⇒ 消除「失败调用里
 *                      收到『找到根』」的撒谎。**内部结构** ⇒ 公共 ABI 零漂移
 *============================================================================*/
#ifndef XMATH_NUMERIC_INTERNAL_XMI_NUMERIC_H
#define XMATH_NUMERIC_INTERNAL_XMI_NUMERIC_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Chebyshev.h"
#include "XMath/Numeric/Quadrature.h"
#include "XMath/Numeric/Interpolation.h"
#include "XMath/Numeric/Root.h"
#include "XMath/Numeric/Differentiate.h"
#include "XMath/Numeric/Ode.h"

#include <cmath>
#include <cstdint>
#include <vector>

namespace xm {
namespace numeric {

/// 单位舍入（half ulp）：f64 档的 u = 2^-53
/// @note 03 篇 §3.2 的 E1 分类以「每次四则运算舍入一次」为前提；本库的
///       构建旗串关闭 FMA 收缩（-ffp-contract=off）⇒ 一次运算恰好舍入一次。
constexpr double kUnitRoundoff = 1.1102230246251565e-16;

/// E1 舍入上界（γ_k = k·u/(1−k·u)）
/// @param[in] kOps  参与累加的运算次数上界（k ≥ 0；**实数**口径）
/// @return γ_k（k = 0 时为 0）
/// @note **入参取 `double` 而不是整型**：γ_k 只用到 k 的**数值**，而整型口径会
///       让调用方的 `2 * maxTerms` / `4 * maxTerms` 这类**倍数表达式在整型上先
///       算完** ⇒ `maxTerms` 很大时**有符号溢出**（UB；22 篇 §4 禁 int 参与尺寸
///       计算）。改成实数口径后倍数在实数上算 ⇒ 不存在溢出路径。
/// @note 语义未变：k·u ≥ 1 ⇒ 理论上界发散 ⇒ 返回 `+inf`（表示「该量级的界
///       不可用」）；k < 0 或 NaN ⇒ 返回 0（γ_k 的定义域是 k ≥ 0）。
inline double GammaK(double kOps)
{
    if (!(kOps >= 0.0)) {
        return 0.0;
    }
    const double ku = kOps * kUnitRoundoff;
    const double denom = 1.0 - ku;
    if (denom <= 0.0) {
        /* k·u ≥ 1 ⇒ 理论上界发散；返回 +inf 表示「该量级的界不可用」 */
        return HUGE_VAL;
    }
    return ku / denom;
}

/// 固定求积规则的 E1 舍入上界（10 篇 §4.2 的口径）
/// @param[in] nOps  规则点数（权累加的运算次数按 2n 估）
/// @param[in] absSum Σ|f_i|·w_i（绝对值和；公式用绝对值和 ⇒ 端点强相消时仍成立）
/// @return 误差上界（恒非负）
inline double E1Bound(int64_t nOps, double absSum)
{
    if (!(absSum >= 0.0)) {
        return 0.0;
    }
    /* 倍数在**实数**上算 ⇒ `2 * nOps` 不会在整型上溢出（UB） */
    return GammaK(2.0 * static_cast<double>(nOps)) * absSum;
}

/* ───────────────────────────────────────────────────────────────────────────
 * 本层的三个上界：**不在本文件另立数字**
 *
 * 它们是**公共宏**，唯一公共定义点在 `XMath/Numeric/Chebyshev.h`：
 *   · XM_NUMERIC_MAX_NODES      —— 节点数 / 规则阶数（进入 O(n²) 工作区的那族量）
 *   · XM_NUMERIC_MAX_WORK_ELEMS  —— 层内**线性**工作区的元素数（8 MiB / 缓冲）
 *   · XM_NUMERIC_MAX_SEGMENTS   —— 分治子区间数 / 奇点个数 / 级数项数（计数）
 *
 * 理由：**公共面与实现面只留一份数字**（两处各写一遍必然漂移，而漂移在公共面
 * 表现为「文档说的上限」与「代码真正拒收的上限」不一致）；且公共宏可被调用方
 * 直接引用（28 篇 D-45 ① 要求上界**写在公共头**且可被测试断言）。
 *
 * 下面各处落点**直接引用宏**，不再有 `kMaxNodes` / `kMaxWorkElems` /
 * `kMaxSegments` / `kMaxGaussOrder` 这样的层内别名。
 * ──────────────────────────────────────────────────────────────────────── */

/// Gauss 规则生成的 E1 表示误差上界（节点与权；**不是**求积误差界）
/// @param[in] n     节点数（≥ 1）
/// @param[in] wMax  最大的权（≥ 0）
/// @param[out] abs  绝对表示误差上界（节点与权共用一个标量）
/// @param[out] rel  **权**的相对表示误差上界
/// @note **出处**：QL 隐式移位特征分解的后向稳定性 —— 计算所得的特征值是某个
///       扰动矩阵 J+ΔJ 的精确特征值，‖ΔJ‖ ≤ c·n²·u·‖J‖（c 取 10，u = 2⁻⁵³）；
///       Legendre 的 Jacobi 矩阵 ‖J‖₂ < 1（特征值在 (−1,1)、非对角元 β_i < 1）
///       ⇒ 节点的绝对误差 ≤ γ_K（K = 10n²）。权 w = 2·v²，特征向量的相对误差
///       ≤ c₂·n·u ⇒ 权的相对误差 ≤ 2·γ_{2K}。
/// @note 该界**保守**：实测误差在 1e-16 量级（见层内 MPFR 参照对账），而本界
///       在 n = 32 时约 1e-12 ⇒ 界覆盖真误差但很宽松（宁可宽松也不给窄界：窄界
///       一旦不覆盖真误差就是**假绿**）。
inline void GaussRuleErrBound(int64_t n, double wMax, double* abs, double* rel)
{
    const double ops = 10.0 * static_cast<double>(n) * static_cast<double>(n);
    const double gk = GammaK(ops);
    const double g2k = GammaK(2.0 * ops);
    const double wm = (wMax > 0.0) ? wMax : 0.0;
    if (abs != nullptr) {
        const double scale = (1.0 > (2.0 * wm)) ? 1.0 : (2.0 * wm);
        *abs = gk * scale;
    }
    if (rel != nullptr) {
        *rel = 2.0 * g2k;
    }
}

/// 判定是否为有限值（走库内位型实现，不用 std::isnan / std::isinf —— 03 篇 §5.2）
inline bool NonFinite(double x)
{
    return !Xm_IsFinite(x);
}

/* ───────────────────────────────────────────────────────────────────────────
 * 对称三对角矩阵的 QL 隐式移位特征分解
 *
 * 矩阵形如：对角 d[0..n-1]、次对角 e[0..n-2]（e[i] 连接 i 与 i+1）。
 * 实现口径： Wilkinson 移位的 QL 迭代（Golub–Welsch 的标准配套）。
 * 特征值按升序返回；可选累积特征向量（行主序 z[k*n + i]，第 k 列是第 i 个
 * 特征向量）——Gauss 型求积的权需要它。
 * ──────────────────────────────────────────────────────────────────────── */

/// 对称三对角矩阵特征分解（QL 隐式移位）
/// @param[in]  n    矩阵阶数（1 ≤ n ≤ XM_NUMERIC_MAX_NODES）
/// @param[in,out] d 对角（输入）；输出为特征值（升序）
/// @param[in]  e    次对角（长度 n-1；n == 1 时可为空）
/// @param[out] z    特征向量矩阵（行主序，长度 n*n）；可为 nullptr（不计算）
/// @return true 成功；false 表示迭代未收敛或阶数越界
/// @note **n 的上界是 D-45 ① 的落点**：本函数与它的三个调用者（Gauss 规则、
///       Chebyshev 两型节点）共处同一族 O(n²) 工作区 ⇒ 统一按 `XM_NUMERIC_MAX_NODES`
///       封顶；越界在**分配之前**就被判红（内部缓冲 `ev(n)` 与调用者的 `z(n²)`）。
inline bool TridiagEigen(int64_t n, double* d, const double* e, double* z)
{
    if ((n < 1) || (n > XM_NUMERIC_MAX_NODES)) {
        return false;
    }
    if (n == 1) {
        if (z != nullptr) {
            z[0] = 1.0;
        }
        return true;
    }
    std::vector<double> ev(static_cast<size_t>(n), 0.0);
    for (int64_t i = 0; i < n - 1; ++i) {
        ev[static_cast<size_t>(i)] = e[i];
    }
    if (z != nullptr) {
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                z[(i * n) + j] = (i == j) ? 1.0 : 0.0;
            }
        }
    }
    for (int64_t l = 0; l < n; ++l) {
        int iter = 0;
        int64_t m = l;
        do {
            for (m = l; m < n - 1; ++m) {
                const double dd = std::fabs(d[m]) + std::fabs(d[m + 1]);
                if (std::fabs(ev[static_cast<size_t>(m)]) <= (DBL_EPSILON * dd)) {
                    break;
                }
            }
            if (m != l) {
                if (iter > 50) {
                    return false;
                }
                ++iter;
                double g = (d[l + 1] - d[l]) / (2.0 * ev[static_cast<size_t>(l)]);
                double r = std::sqrt((g * g) + 1.0);
                g = d[m] - d[l] + (ev[static_cast<size_t>(l)] / (g + ((g >= 0.0) ? r : -r)));
                double s = 1.0;
                double c = 1.0;
                double p = 0.0;
                for (int64_t i = m - 1; i >= l; --i) {
                    const double f = s * ev[static_cast<size_t>(i)];
                    const double b = c * ev[static_cast<size_t>(i)];
                    if (std::fabs(f) >= std::fabs(g)) {
                        c = g / f;
                        r = std::sqrt((c * c) + 1.0);
                        ev[static_cast<size_t>(i + 1)] = f * r;
                        s = 1.0 / r;
                        c *= s;
                    } else {
                        s = f / g;
                        r = std::sqrt((s * s) + 1.0);
                        ev[static_cast<size_t>(i + 1)] = g * r;
                        c = 1.0 / r;
                        s *= c;
                    }
                    g = d[i + 1] - p;
                    r = ((d[i] - g) * s) + (2.0 * c * b);
                    p = s * r;
                    d[i + 1] = g + p;
                    g = (c * r) - b;
                    if (z != nullptr) {
                        for (int64_t k = 0; k < n; ++k) {
                            const double zk = z[(k * n) + i + 1];
                            z[(k * n) + i + 1] = (s * z[(k * n) + i]) + (c * zk);
                            z[(k * n) + i] = (c * z[(k * n) + i]) - (s * zk);
                        }
                    }
                }
                d[l] -= p;
                ev[static_cast<size_t>(l)] = g;
                ev[static_cast<size_t>(m)] = 0.0;
            }
        } while (m != l);
    }
    /* 升序排序（QL 的输出顺序不保证单调；排序是确定性的，代价 O(n log n)） */
    for (int64_t i = 0; i < n - 1; ++i) {
        int64_t kmin = i;
        for (int64_t j = i + 1; j < n; ++j) {
            if (d[j] < d[kmin]) {
                kmin = j;
            }
        }
        if (kmin != i) {
            const double td = d[i];
            d[i] = d[kmin];
            d[kmin] = td;
            if (z != nullptr) {
                for (int64_t k = 0; k < n; ++k) {
                    const double tz = z[(k * n) + i];
                    z[(k * n) + i] = z[(k * n) + kmin];
                    z[(k * n) + kmin] = tz;
                }
            }
        }
    }
    return true;
}

/// 生成 Gauss–Legendre 规则（Golub–Welsch：Legendre 的 Jacobi 矩阵）
/// @param[in]  n 节点数（1 ≤ n ≤ XM_NUMERIC_MAX_NODES）
/// @param[out] x 节点（升序，长度 n）
/// @param[out] w 权（长度 n；Σw = 2）
/// @return true 成功；false 表示特征分解未收敛或阶数越界
/// @note **n ≤ `XM_NUMERIC_MAX_NODES` 是 D-45 ① 的落点**：特征向量工作区是 O(n²)
///       （n = XM_NUMERIC_MAX_NODES ⇒ 8 MiB）⇒ 上界写在公共头 `XmNumeric_GaussLegendreRule`
///       并由该入口先行判红。
inline bool GaussLegendreRule(int64_t n, double* x, double* w)
{
    if ((n < 1) || (n > XM_NUMERIC_MAX_NODES)) {
        return false;
    }
    std::vector<double> d(static_cast<size_t>(n), 0.0);
    std::vector<double> e(static_cast<size_t>(n > 1 ? n - 1 : 1), 0.0);
    for (int64_t i = 1; i < n; ++i) {
        /* Legendre 的 Jacobi 矩阵：α_i = 0、β_i = i/√(4i²−1) */
        const double bi = static_cast<double>(i);
        e[static_cast<size_t>(i - 1)] = bi / std::sqrt((4.0 * bi * bi) - 1.0);
    }
    std::vector<double> z(static_cast<size_t>(n * n), 0.0);
    if (!TridiagEigen(n, d.data(), e.data(), z.data())) {
        return false;
    }
    for (int64_t i = 0; i < n; ++i) {
        x[i] = d[static_cast<size_t>(i)];
        /* 权 = μ₀·v_{1,i}²（μ₀ = ∫_{-1}^{1}1 dx = 2） */
        const double v = z[static_cast<size_t>(i)];
        w[i] = 2.0 * v * v;
    }
    return true;
}

/// 生成 Gauss–Chebyshev(I) 节点与权（T_n 的零点；权为 π/n 的等权）
/// @param[in]  n 节点数（1 ≤ n ≤ XM_NUMERIC_MAX_NODES）
/// @param[out] x 节点（升序，长度 n）
/// @param[out] w 权（长度 n；Σw = π）
/// @return true 成功；false 表示特征分解未收敛或阶数越界
/// @note **n ≤ `XM_NUMERIC_MAX_NODES` 是 D-45 ① 的落点**：与 Gauss 规则同族的 O(n²)
///       特征向量工作区（n = XM_NUMERIC_MAX_NODES ⇒ 8 MiB）。
inline bool ChebyshevNodesGauss(int64_t n, double* x, double* w)
{
    if ((n < 1) || (n > XM_NUMERIC_MAX_NODES)) {
        return false;
    }
    std::vector<double> d(static_cast<size_t>(n), 0.0);
    std::vector<double> e(static_cast<size_t>(n > 1 ? n - 1 : 1), 0.0);
    if (n > 1) {
        /* 第一类 Chebyshev 的 Jacobi 矩阵：β₁ = 1/√2、β_i = 1/2（i ≥ 2） */
        e[0] = 1.0 / std::sqrt(2.0);
        for (int64_t i = 2; i < n; ++i) {
            e[static_cast<size_t>(i - 1)] = 0.5;
        }
    }
    std::vector<double> z(static_cast<size_t>(n * n), 0.0);
    if (!TridiagEigen(n, d.data(), e.data(), z.data())) {
        return false;
    }
    for (int64_t i = 0; i < n; ++i) {
        x[i] = d[static_cast<size_t>(i)];
        const double v = z[static_cast<size_t>(i)];
        w[i] = 3.14159265358979323846 * v * v;
    }
    return true;
}

/// 生成 Chebyshev–Lobatto 节点（T_{n-1} 的极值点 = ±1 与 U_{n-2} 的零点）
/// @param[in]  n 节点数（2 ≤ n ≤ XM_NUMERIC_MAX_NODES）
/// @param[out] x 节点（升序，长度 n；x[0] = −1、x[n−1] = 1）
/// @return true 成功；false 表示特征分解未收敛或阶数越界
/// @note **n ≤ `XM_NUMERIC_MAX_NODES` 是 D-45 ① 的落点**：内部 Jacobi 矩阵工作区为
///       O(n)（n = XM_NUMERIC_MAX_NODES ⇒ 16 KiB），与同族的 O(n²) 入口共用一个上界 ⇒ 封顶
///       全族、避免两处上限漂移。
inline bool ChebyshevNodesLobatto(int64_t n, double* x)
{
    if ((n < 2) || (n > XM_NUMERIC_MAX_NODES)) {
        return false;
    }
    if (n == 2) {
        x[0] = -1.0;
        x[1] = 1.0;
        return true;
    }
    const int64_t m = n - 2;  /* 内部节点数 = U_{n-2} 的零点数 */
    std::vector<double> d(static_cast<size_t>(m), 0.0);
    std::vector<double> e(static_cast<size_t>(m > 1 ? m - 1 : 1), 0.0);
    for (int64_t i = 1; i < m; ++i) {
        /* 第二类 Chebyshev 的 Jacobi 矩阵：α_i = 0、β_i = 1/2 */
        e[static_cast<size_t>(i - 1)] = 0.5;
    }
    if (!TridiagEigen(m, d.data(), e.data(), nullptr)) {
        return false;
    }
    x[0] = -1.0;
    x[n - 1] = 1.0;
    for (int64_t i = 0; i < m; ++i) {
        x[i + 1] = d[static_cast<size_t>(i)];
    }
    return true;
}

/// Chebyshev 第一类多项式的递推求值：T_j(x)，j = 0..n
/// @param[in]  n 最高次数（≥ 0）
/// @param[in]  x 求值点
/// @param[out] t 输出（长度 n+1）
inline void ChebyshevT(int64_t n, double x, double* t)
{
    if (n < 0) {
        return;
    }
    t[0] = 1.0;
    if (n == 0) {
        return;
    }
    t[1] = x;
    for (int64_t j = 2; j <= n; ++j) {
        t[j] = (2.0 * x * t[j - 1]) - t[j - 2];
    }
}

/// Chebyshev 第二类多项式的递推求值：U_j(x)，j = 0..n
/// @param[in]  n 最高次数（≥ 0）
/// @param[in]  x 求值点
/// @param[out] u 输出（长度 n+1）
inline void ChebyshevU(int64_t n, double x, double* u)
{
    if (n < 0) {
        return;
    }
    u[0] = 1.0;
    if (n == 0) {
        return;
    }
    u[1] = (2.0 * x);
    for (int64_t j = 2; j <= n; ++j) {
        u[j] = ((2.0 * x) * u[j - 1]) - u[j - 2];
    }
}

/// Clenshaw 求值：Σ_{j=0}^{n-1} c_j·T_j(x)
/// @param[in]  n     项数（≥ 1）
/// @param[in]  c     系数（长度 n）
/// @param[in]  x     求值点
/// @param[out] value 结果
inline void ClenshawEval(int64_t n, const double* c, double x, double* value)
{
    double b1 = 0.0;
    double b2 = 0.0;
    for (int64_t j = n - 1; j >= 1; --j) {
        const double b0 = ((2.0 * x) * b1) - b2 + c[j];
        b2 = b1;
        b1 = b0;
    }
    *value = (x * b1) - b2 + c[0];
}

/// 离散余弦变换（DCT-I 结构）的矩阵–向量积：out_j = Σ_k in_k·T_j(x_k)
/// @param[in]  n  节点数（1 ≤ n ≤ XM_NUMERIC_MAX_NODES）；节点须按 x_0 = 1 … x_{n−1} = −1 降序
/// @param[in]  x  节点（长度 n，降序）
/// @param[in]  in 输入向量（长度 n）
/// @param[out] out 输出向量（长度 n）
/// @note **n ≤ `XM_NUMERIC_MAX_NODES` 是 D-45 ① 的落点**：内部递推缓冲 `t(n)` 的分配量有
///       可证上界 ⇒ 分配失败被限制在**有界的小额申请**上。
inline void ChebyshevDctTransform(int64_t n, const double* x, const double* in, double* out)
{
    if ((n < 1) || (n > XM_NUMERIC_MAX_NODES)) {
        return;
    }
    for (int64_t j = 0; j < n; ++j) {
        out[j] = 0.0;
    }
    std::vector<double> t(static_cast<size_t>(n), 0.0);
    for (int64_t k = 0; k < n; ++k) {
        ChebyshevT(n - 1, x[k], t.data());
        for (int64_t j = 0; j < n; ++j) {
            out[j] += in[k] * t[static_cast<size_t>(j)];
        }
    }
}

/// Chebyshev 基下的离散变换（Fejér 权 + 首末折半）：coef = (2/N)·M·V·M·in
/// @param[in]  n    节点数（2 ≤ n ≤ XM_NUMERIC_MAX_NODES）
/// @param[in]  x    节点（长度 n，降序：x[0] = 1 … x[n−1] = −1）
/// @param[in]  in   输入向量（长度 n）
/// @param[out] coef 输出系数（长度 n；已含首末折半 ⇒ Σ coef_j·T_j(x) 即插值式）
/// @note **n ≤ `XM_NUMERIC_MAX_NODES` 是 D-45 ① 的落点**：两个 O(n) 内部缓冲的分配量有
///       可证上界 ⇒ 分配失败被限制在**有界的小额申请**上。
inline void ChebyshevTransform(int64_t n, const double* x, const double* in, double* coef)
{
    if ((n < 2) || (n > XM_NUMERIC_MAX_NODES)) {
        return;
    }
    const double scale = 2.0 / static_cast<double>(n - 1);
    std::vector<double> halfIn(static_cast<size_t>(n), 0.0);
    for (int64_t k = 0; k < n; ++k) {
        const bool edge = (k == 0) || (k == n - 1);
        halfIn[static_cast<size_t>(k)] = edge ? (0.5 * in[k]) : in[k];
    }
    std::vector<double> v(static_cast<size_t>(n), 0.0);
    ChebyshevDctTransform(n, x, halfIn.data(), v.data());
    for (int64_t j = 0; j < n; ++j) {
        const bool edge = (j == 0) || (j == n - 1);
        coef[j] = edge ? (scale * 0.5 * v[static_cast<size_t>(j)]) : (scale * v[static_cast<size_t>(j)]);
    }
}

/// Chebyshev 基下的离散逆变换：in = V·M·coef（M 为首末折半）
/// @param[in]  n    节点数（2 ≤ n ≤ XM_NUMERIC_MAX_NODES）
/// @param[in]  x    节点（长度 n，降序）
/// @param[in]  coef 系数（长度 n）
/// @param[out] in   输出向量（长度 n）
/// @note **n ≤ `XM_NUMERIC_MAX_NODES` 是 D-45 ① 的落点**：内部 O(n) 缓冲的分配量有可证
///       上界 ⇒ 分配失败被限制在**有界的小额申请**上。
inline void ChebyshevInverseTransform(int64_t n, const double* x, const double* coef, double* in)
{
    if ((n < 2) || (n > XM_NUMERIC_MAX_NODES)) {
        return;
    }
    std::vector<double> halfCoef(static_cast<size_t>(n), 0.0);
    for (int64_t j = 0; j < n; ++j) {
        const bool edge = (j == 0) || (j == n - 1);
        halfCoef[static_cast<size_t>(j)] = edge ? (0.5 * coef[j]) : coef[j];
    }
    ChebyshevDctTransform(n, x, halfCoef.data(), in);
}

/// 导数系数映射：把 Σ a_j·T_j(x) 的系数映射为其 k 阶导数的系数
/// @note 恒等式：T_j'(x) = j·U_{j−1}(x)；而 U_m 在 Chebyshev 基下为
///       · m 偶：U_m = 2(T_m + T_{m−2} + … + T_2) + T_0
///       · m 奇：U_m = 2(T_m + T_{m−2} + … + T_1)
///       ⇒ j 偶时 T_j' = 2j·(T_{j−1} + T_{j−3} + …)；j 奇时 T_j' = 2j·(T_{j−1} + … + T_2) + j·T_0
/// @param[in]  n      系数个数（1 ≤ n ≤ XM_NUMERIC_MAX_NODES）
/// @param[in]  a      原系数（长度 n）
/// @param[in]  order  导数阶数（0 ≤ order ≤ 3）
/// @param[out] out    导数系数（长度 n；order = 0 时与 a 相同）
/// @note **n ≤ `XM_NUMERIC_MAX_NODES` 是 D-45 ① 的落点**：内部滚动缓冲 `tmp(n)` 的分配量
///       有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上。
inline void ChebyshevDerivativeCoeffs(int64_t n, const double* a, int32_t order, double* out)
{
    if ((n < 1) || (n > XM_NUMERIC_MAX_NODES)) {
        return;
    }
    for (int64_t j = 0; j < n; ++j) {
        out[j] = a[j];
    }
    if (order <= 0) {
        return;
    }
    /* 逐阶求导：每阶的输出成为下一阶的输入（两块缓冲轮换） */
    std::vector<double> tmp(static_cast<size_t>(n), 0.0);
    double* cur = out;
    double* nxt = tmp.data();
    for (int32_t k = 0; k < order; ++k) {
        for (int64_t j = 0; j < n; ++j) {
            nxt[j] = 0.0;
        }
        for (int64_t j = 1; j < n; ++j) {
            const double aj = cur[j];
            if (aj == 0.0) {
                continue;
            }
            const double jj = static_cast<double>(j);
            if ((j % 2) == 1) {
                /* j 奇：常数项 j·T_0 与 2j·(T_{j−1} + T_{j−3} + … + T_2) */
                nxt[0] += jj * aj;
                for (int64_t m = j - 1; m >= 2; m -= 2) {
                    nxt[m] += (2.0 * jj) * aj;
                }
            } else {
                /* j 偶：2j·(T_{j−1} + T_{j−3} + … + T_1) */
                for (int64_t m = j - 1; m >= 1; m -= 2) {
                    nxt[m] += (2.0 * jj) * aj;
                }
            }
        }
        double* swap = cur;
        cur = nxt;
        nxt = swap;
    }
    if (cur != out) {
        for (int64_t j = 0; j < n; ++j) {
            out[j] = cur[j];
        }
    }
}

/* ───────────────────────────────────────────────────────────────────────────
 * 自适应求积（Adaptive.cpp 实现；Integrate.cpp 调用）
 * ──────────────────────────────────────────────────────────────────────── */

/// 自适应求积的选项
struct AdaptiveOptions {
    int64_t order;     ///< 高阶规则的点数（偶数，≥ 4）
    int64_t maxSubdiv; ///< 最大分治子区间数
    int64_t maxEvals;  ///< 最大函数求值次数
    double absTol;     ///< 绝对容差
    double relTol;     ///< 相对容差
};

/// 自适应求积的结果
struct AdaptiveResult {
    double value;       ///< 积分值
    double absSum;      ///< Σ|f_i|·w_i（E1 舍入上界的口径）
    double errEst;      ///< 离散化误差**估计**（非上界）
    int64_t evals;      ///< 函数求值次数
    int64_t subdivisions;///< 最终子区间数
};

/// 全局自适应求积（最大误差优先分治）
/// @param[in]  opt 选项
/// @param[in]  f   被积函数回调
/// @param[in]  ud  回调上下文
/// @param[in]  a   区间下端点
/// @param[in]  b   区间上端点
/// @param[out] out 结果
/// @return XM_OK 成功并收敛；XM_CONVERGENCE 分治触顶或单点区间不收敛；
///         回调的非 XM_OK 原样传播；出现非有限值 ⇒ XM_NUMERIC
XmStatus AdaptiveIntegrate(const AdaptiveOptions& opt, XmNumericEval f, void* ud, double a,
                            double b, AdaptiveResult* out);

/* ───────────────────────────────────────────────────────────────────────────
 * 求根内核（Root/Brent.cpp 实现；Ode/Events.cpp 复用 ⇒ 提升到层内私有头）
 * ──────────────────────────────────────────────────────────────────────── */

/// 一元函数求值（Brent 核心用；与公共面的向量化回调解耦）
typedef XmStatus (*XmScalarEval)(double x, void* ud, double* fx);

/// Brent 迭代的结果
/// @note **`reasonSet` 是「`reason` 是否被写」的判别位**（2026-10-25 W-N6g 增补）：
///       `reason` 是**诊断出参**，按 22 篇 §3.1 的 **E2③**「该诊断量在本次失败中
///       **无意义时不写**」⇒ 回调失败（`f` 返回非 `XM_OK`）时**不写** `reason`。
///       若不设判别位，零初始化的 `reason` 恒为枚举值 **0 = `XM_ROOT_BRACKET_ZERO`**
///       （语义是「**找到根**」）⇒ 调用方会在一次**失败**调用里读到「找到根」⇒
///       **诊断出参撒谎**。判别位是**内部**结构字段 ⇒ **不影响公共 ABI**。
struct BrentOutcome {
    double root;          ///< 估计根
    double bracketWidth;  ///< 终止时的维持区间宽度
    double residual;      ///< |f(root)|
    int64_t iterations;    ///< 迭代次数
    XmRootStopReason reason; ///< 停止原因（**仅在 `reasonSet` 为真时有意义**）
    bool reasonSet;       ///< `reason` 是否已被写入（零初始化 ⇒ 初值 false）
};

/// Brent 求根核心（反插值 + 二分 + 割线的混合，维持区间不变量）
/// @param[in]  f       一元函数
/// @param[in]  ud      回调上下文
/// @param[in]  a       区间下端点
/// @param[in]  b       区间上端点
/// @param[in]  tol     维持区间宽度的目标容差
/// @param[in]  maxIter 迭代上限
/// @param[out] out     结果；**`reason` 只在 `out->reasonSet` 为真时有意义**
/// @return XM_OK 成功；XM_DOMAIN 端点同号；XM_CONVERGENCE 未收敛；
///         XM_NUMERIC 非有限值；回调的非 XM_OK 原样传播
/// @note **回调失败 ⇒ 既不写 `reason` 也不置 `reasonSet`**（22 篇 §3.1 的 E2③）：
///       回调码被**原样传播** ⇒ 调用方已精确知道失败原因 ⇒ `reason` 在此**无信息
///       增量** ⇒ 写任何一个现有枚举值都是**编造诊断信息**（`XM_ROOT_BRACKET_ZERO`
///       的语义是「找到根」，与事实相反）⇒ **不写才是诚实的**。
XmStatus BrentSolve(XmScalarEval f, void* ud, double a, double b, double tol, int64_t maxIter,
                    BrentOutcome* out);

/* ───────────────────────────────────────────────────────────────────────────
 * ODE 内核（Rk45.cpp / StepControl.cpp / DenseOutput.cpp / Events.cpp 实现）
 * ──────────────────────────────────────────────────────────────────────── */

/// Dormand–Prince 5(4) 的单步推进
/// @param[in]  t        步起点
/// @param[in]  y        步起点状态（长度 n）
/// @param[in]  h        步长（可有符号）
/// @param[in]  rhs      右端项回调
/// @param[in]  ud       回调上下文
/// @param[in]  n        分量数
/// @param[out] yOut     5 阶解（长度 n）
/// @param[out] kOut     各阶段的导数（长度 7n；用于稠密输出）
/// @param[out] errOut   4 阶解与 5 阶解之差（长度 n；误差**估计**）
/// @return XM_OK 成功；回调的非 XM_OK 原样传播；非有限值 ⇒ XM_NUMERIC
XmStatus Rk45Step(double t, const double* y, double h, XmOdeRhs rhs, void* ud, int64_t n,
                  double* yOut, double* kOut, double* errOut);

/// PI 步长控制因子（**接受步**路径；结构约束：两指数之和 = 1/p，
/// p = 误差估计阶 5 ⇒ 0.2）
/// @param[in]  err     当前步的**归一化**误差范数（|Δy|/(atol+rtol·|y|) 的
///                     无穷范数；> 0）
/// @param[in]  errPrev 上一步的**归一化**误差范数（<= 0 表示无历史 ⇒ 退化为
///                     比例控制）
/// @param[out] factor   步长因子（> 0）
/// @note 因子 = safety · err^(−k1) · errPrev^(−k2)，k1 = 0.16、k2 = 0.04
///       （和为 0.2 = 1/p）：k1 略小于理想阶 1/p，k2 项引入上一步的惯性 ⇒
///       抑制误差刚下降时的激进步长跃升；**历史项取负指数**（PI 标准形，
///       10 篇 §4.6 的公式）。
/// @note safety = 0.9：没有安全因子时 PI 的不动点恰是 err = 1（骑在容差线上）
///       ⇒ 误差估计的相位调制会把几乎每一步推到线外 ⇒ 拒步率畸高；取 0.9 后
///       不动点移到 err = 0.9⁵ = 0.59，留出余量。
void StepControlFactor(double err, double errPrev, double* factor);

/// 拒步路径的步长缩放因子（**满阶**指数 1/(p+1) = 1/5）
/// @param[in]  err    被拒步的**归一化**误差范数（> 1）
/// @param[out] factor 步长因子（> 0）
/// @note 误差估计 O(h⁵) ⇒ 步长按 err^(−1/5) 缩放才能**一次**把估计拉回 1
///       以下；若沿用接受步路径拆分后的 0.16，只消掉 80% 的超出量
///       （err ↦ err^0.2）⇒ 连续拒步，且在历史项取负指数的 PI 形下拒步循环
///       永不终止（不动点 err = 1 从下方逼近）。满阶指数使拒步后误差直接落到
///       safety⁵ = 0.59 ⇒ 下一次尝试必被接受。
void StepControlRejectFactor(double err, double* factor);

/// 稠密输出状态（**形态标签 + 形态相关的数据块**）
/// @note 形态 0 = 三次 Hermite（RK45 路径；用前 4 块）；形态 1 = DOP853 的
///       7 阶连续延拓（用全部 8 块：`y0`…`f1` 装 C₁…C₄，`c5`…`c8` 装 C₅…C₈）。
/// @note ⚠ 新字段**追加在尾部** ⇒ 既有偏移（`t0`/`h`/`n`/`y0`）不变 ⇒
///       `Events.cpp` 的读取路径不受影响（无需改动该文件）。
/// @note `scratch` = **求值工作区**（长度 n）：`OdeDenseEval` 先把插值结果写进
///       它，全部算完、确认不会再失败后才一次性提交到调用方的 `y`
///       （22 篇 §3.1「内部工作区算完 → 最后一次性提交」；P2 型整改）。
struct OdeDenseState {
    double t0;   ///< 步起点时刻
    double h;    ///< 步长
    int64_t n;   ///< 分量数
    double* y0;  ///< 步起点状态（Hermite）／系数块 C₁（DOP853）（长度 n）
    double* f0;  ///< 步起点导数（Hermite）／系数块 C₂（DOP853）（长度 n）
    double* y1;  ///< 步末状态（Hermite）／系数块 C₃（DOP853）（长度 n）
    double* f1;  ///< 步末导数（Hermite）／系数块 C₄（DOP853）（长度 n）
    int32_t kind;///< 形态标签：0 = 三次 Hermite；1 = DOP853 的 7 阶连续延拓
    double* c5;  ///< 系数块 C₅（仅 DOP853 形态；长度 n）
    double* c6;  ///< 系数块 C₆（仅 DOP853 形态；长度 n）
    double* c7;  ///< 系数块 C₇（仅 DOP853 形态；长度 n）
    double* c8;  ///< 系数块 C₈（仅 DOP853 形态；长度 n）
    double* scratch; ///< 求值工作区（长度 n；**非**调用方出参）
};

/// 分配稠密输出状态
/// @param[in]  n     分量数
/// @param[out] state 状态指针（失败时不写）
/// @return XM_OK 成功；XM_OOM 分配失败
XmStatus OdeDenseCreate(int64_t n, void** state);

/// 分配指定**形态**的稠密输出状态
/// @param[in]  n     分量数
/// @param[in]  kind  形态：0 = 三次 Hermite（4 个数据块）；1 = DOP853 的
///                   7 阶连续延拓（8 个数据块）；**另加 1 块求值工作区**
/// @param[out] state 状态指针（失败时不写）
/// @return XM_OK 成功；XM_BAD_PARAM 形态未知；XM_OOM 分配失败
XmStatus OdeDenseCreateKind(int64_t n, int32_t kind, void** state);

/// 释放稠密输出状态（NULL 安全）
void OdeDenseDestroy(void* state);

/// 写入稠密输出状态（步首/步末的值与导数）
void OdeDenseSet(void* state, double t0, double h, const double* y0, const double* f0,
                 const double* y1, const double* f1);

/// 写入 DOP853 形态的稠密输出状态（7 阶连续延拓的 8 个系数块）
/// @param[in] state 状态（须由 `OdeDenseCreateKind(n, 1, …)` 创建）
/// @param[in] t0    步起点时刻
/// @param[in] h     步长
/// @param[in] src   8 个系数块（长度 8n，连续存放：C₁…C₈）
void OdeDenseSet7(void* state, double t0, double h, const double* src);

/// 稠密输出求值（Hermite 插值）
/// @param[in]  state 稠密输出状态（**可写**：求值会用到状态自带的工作区）
/// @param[in]  t     求值时刻（须在步内）
/// @param[out] y     插值结果（长度 n）；**失败时不写**（22 篇 §3.1）
/// @return XM_OK 成功；XM_DOMAIN t 不在步内；XM_NUMERIC 非有限值
XmStatus OdeDenseEval(void* state, double t, double* y);

/// 稠密输出求值的 E1 舍入上界（只含插值运算的舍入；不含插值截断误差）
/// @param[in]  state 稠密输出状态
/// @param[in]  t     求值时刻（须在步内）
/// @param[out] bound 上界（恒非负）
/// @return XM_OK 成功；XM_DOMAIN t 不在步内
XmStatus OdeDenseErrBound(const void* state, double t, double* bound);

/// 事件零点的定位（Events.cpp 实现；Solve.cpp 调用）
/// @param[in]  dense  稠密输出状态（步内的 Hermite 插值；**可写**）
/// @param[in]  event  事件函数回调
/// @param[in]  ud     事件函数上下文
/// @param[in]  n      分量数
/// @param[out] time   事件时刻（落在稠密输出覆盖的步内）
/// @return XM_OK 成功；XM_DOMAIN 步内无符号变化；XM_NUMERIC 非有限值；
///         回调的非 XM_OK 原样传播
XmStatus LocateEvent(void* dense, XmOdeEventFn event, void* ud, int64_t n, double* time);

/* ───────────────────────────────────────────────────────────────────────────
 * 数值微分内核（Diff 各 TU 实现）
 * ──────────────────────────────────────────────────────────────────────── */

/// 复步长求导
/// @param[in]  opt     选项（含 h / fdddBound / analytic）
/// @param[in]  fc      复数求值回调
/// @param[in]  ud      回调上下文
/// @param[in]  x       求导点（长度 n）
/// @param[in]  n       点数
/// @param[out] deriv   导数（长度 n）；**失败时不写**（22 篇 §3.1）
/// @param[out] errAbs  误差**上界**（E1 + 可选的截断真上界）；失败时不写
/// @param[out] errEst  截断误差**估计**；失败时不写
/// @param[out] cert    可判定性；失败时不写
/// @return XM_OK 成功；XM_UNSUPPORTED 非解析函数；XM_NUMERIC 非有限值
XmStatus ComplexStepDeriv(const XmDiffOptions* opt, XmNumericEvalC fc, void* ud, const double* x,
                           int64_t n, double* deriv, double* errAbs, double* errEst, XmCert* cert);

/// Richardson 外推求导（实值前向差分 + 多级外推）
/// @param[out] deriv 导数（长度 n）；**失败时不写**（22 篇 §3.1）
/// @return XM_OK 成功；XM_NUMERIC 非有限值
XmStatus RichardsonDeriv(const XmDiffOptions* opt, XmNumericEval f, void* ud, const double* x,
                          int64_t n, double* deriv, double* errAbs, double* errEst, XmCert* cert);

/// Chebyshev 拟合求导
/// @param[out] deriv 导数（长度 n）；**失败时不写**（22 篇 §3.1）
/// @return XM_OK 成功；XM_NUMERIC 非有限值
XmStatus ChebyshevFitDeriv(const XmDiffOptions* opt, XmNumericEval f, void* ud, const double* x,
                           int64_t n, double* deriv, double* errAbs, double* errEst, XmCert* cert);

/* ───────────────────────────────────────────────────────────────────────────
 * 求积规则求值（GLRule.cpp 实现；Adaptive.cpp / Integrate.cpp / ClenshawCurtis.cpp
 * 共用 ⇒ 按 01 篇 §7.2 提升到层内私有头，不在各 TU 私持重复实现）
 * ──────────────────────────────────────────────────────────────────────── */

/// 一条求积规则在区间上的求值结果
struct RuleEval {
    double value;  ///< 加权和 Σ f(x_i)·w_i
    double absSum; ///< Σ|f(x_i)|·w_i（E1 舍入上界的口径，03 篇 §3.2）
    int64_t evals; ///< 本次消耗的函数求值次数
};

/// 在区间 [a,b] 上用 n 点 Gauss–Legendre 规则求值
/// @param[in]  n     节点数（≥ 1）
/// @param[in]  a     区间下端点
/// @param[in]  b     区间上端点
/// @param[in]  f     被积函数回调
/// @param[in]  ud    回调上下文
/// @param[out] out   求值结果
/// @return XM_OK 成功；回调的非 XM_OK **原样传播**；出现非有限值 ⇒ XM_NUMERIC
XmStatus GaussLegendreOnInterval(int64_t n, double a, double b, XmNumericEval f, void* ud,
                                 RuleEval* out);

/// Clenshaw-Curtis 插值型规则在区间 [a,b] 上的求值
/// @param[in]  n   节点数（>= 2）
/// @param[in]  a   区间下端点
/// @param[in]  b   区间上端点
/// @param[in]  f   被积函数回调
/// @param[in]  ud  回调上下文
/// @param[out] out 求值结果
/// @return XM_OK 成功；回调的非 XM_OK 原样传播；出现非有限值则 XM_NUMERIC
XmStatus ClenshawCurtisRule(int64_t n, double a, double b, XmNumericEval f, void* ud,
                            RuleEval* out);

/// 双指数（tanh-sinh）求积的对外内核（层内私有；TanhSinh.cpp 实现）
/// @param[in]  opt    选项（区间端点 a / b、容差、层数 `order`、奇点列表）
/// @param[in]  f      被积函数回调
/// @param[in]  ud     回调上下文
/// @param[out] result 结果；失败时**不写任何字段**
/// @return XM_OK 成功；XM_CONVERGENCE 层数用尽仍未收敛；XM_NUMERIC 出现非有限值
/// @note **无穷区间不走有理变换**：双指数的指数映射原生覆盖 ±∞（见 TanhSinh.cpp
///       盒式头 R5）⇒ 本内核自带无穷区间与奇点分段。
/// @note `opt.order` 在本规则下的语义是**层数**（<= 0 用默认 6；上限 16）。
XmStatus TanhSinhIntegrate(const XmQuadOptions& opt, XmNumericEval f, void* ud,
                            XmQuadResult* result);

/// 升腾度（ascariance，QUADPACK 的 resasc 口径）
/// @note 定义：取过 3 点 Gauss 核的二次插值 p₂，在规则节点上求
///       `Σ w_i·|f(x_i) − p₂(x_i)|`。光滑函数上它远小于 `Σ|f_i|w_i`（⇒ 误差
///       放大因子接近 1）；函数有折点时它与 `Σ|f_i|w_i` 同量级（⇒ 放大因子
///       变大 ⇒ 触发更多细分）。这正是「误差估计要反映非光滑性」的用意。
/// @param[in]  xs  规则节点（已映射到目标区间；长度 n）
/// @param[in]  ws  规则权（已映射到目标区间；长度 n）
/// @param[in]  n   节点数（≥ 4）
/// @param[in]  fx  节点上的函数值（长度 n）
/// @param[in]  f   被积函数回调（用于取 3 点 Gauss 核）
/// @param[in]  ud  回调上下文
/// @param[out] out 升腾度
/// @return XM_OK 成功；回调的非 XM_OK **原样传播**；出现非有限值 ⇒ XM_NUMERIC
XmStatus Ascrance(const double* xs, const double* ws, int64_t n, const double* fx, XmNumericEval f,
                   void* ud, double* out);

/* ───────────────────────────────────────────────────────────────────────────
 * 插值内核（Pchip.cpp / CubicSpline.cpp / ChebyshevInterp.cpp 实现；Interp.cpp
 * 分派 ⇒ 按 01 篇 §7.2 提升到层内私有头）
 * ──────────────────────────────────────────────────────────────────────── */

/// 插值对象的内部表示（公共面 `XmInterp` 必须是**第一个成员** ⇒ 句柄可反推实现）
struct XmInterpImpl {
    XmInterp pub = {};    ///< 公共面（x / y 指向自有副本）
    int64_t n;          ///< 数据点数
    double* x;          ///< 自有节点副本（升序）
    double* y;          ///< 自有数据副本
    double* coeffs;     ///< 系数缓冲（PCHIP：节点导数；样条：二阶导；Cheb：系数；
                        ///< **B 样条：B 样条系数**）
    int64_t coeffsCap;  ///< coeffs 容量
    int32_t kind;       ///< XmInterpKind
    double x0;          ///< 映射到 [−1,1] 的左端（Chebyshev 用）
    double invSpan;     ///< 2/(x_{n−1} − x_0)（Chebyshev 用）
    double* knots;      ///< 节点向量（**仅 B 样条形态分配**；长度 n + degree + 1；
                        ///< 其余形态恒为 nullptr）
    int32_t degree;     ///< B 样条的次数（其余形态恒为 0）
};

/// PCHIP：Fritsch–Carlson 保形三次 Hermite 的节点导数
/// @param[in]  x 节点（升序；长度 n）
/// @param[in]  y 数据（长度 n）
/// @param[in]  n 点数（≥ 2）
/// @param[out] d 节点导数（长度 n）
/// @return true 成功；false 表示节点非严格递增或数据非有限
bool PchipDerivatives(const double* x, const double* y, int64_t n, double* d);

/// PCHIP 求值（Hermite 形）
/// @param[out] v  函数值（可为 NULL）
/// @param[out] v1 一阶导（可为 NULL）
/// @param[out] v2 二阶导（可为 NULL）
void PchipEval(const double* x, const double* y, const double* d, int64_t n, double t, double* v,
               double* v1, double* v2);

/// 自然三次样条：节点二阶导数（自然边界 M₀ = M_{n−1} = 0）
/// @return true 成功；false 表示节点非严格递增或三对角系统奇异
bool CubicSplineSecondDerivs(const double* x, const double* y, int64_t n, double* m);

/// 自然三次样条求值
/// @param[out] v  函数值（可为 NULL）
/// @param[out] v1 一阶导（可为 NULL）
/// @param[out] v2 二阶导（可为 NULL）
void CubicSplineEval(const double* x, const double* y, const double* m, int64_t n, double t,
                     double* v, double* v1, double* v2);

/// Chebyshev 基下的最小二乘拟合（改进 Gram–Schmidt 正交化 ⇒ 条件数友好）
/// @param[in]  x 节点（升序；长度 n）
/// @param[in]  y 数据（长度 n）
/// @param[in]  n 点数（≥ 2）
/// @param[out] coef Chebyshev 系数（长度 n；定义域为映射后的 [−1,1]）
/// @return true 成功；false 表示节点非法或基退化
bool ChebyshevFit(const double* x, const double* y, int64_t n, double* coef);

/// Chebyshev 拟合求值（Clenshaw + 导数系数映射）
/// @param[in]  coef 系数（长度 n）
/// @param[in]  n    系数个数
/// @param[in]  t    求值点（映射后的 [−1,1]）
/// @param[out] v    函数值（可为 NULL）
/// @param[out] v1   一阶导（可为 NULL）
/// @param[out] v2   二阶导（可为 NULL）
void ChebyshevFitEval(const double* coef, int64_t n, double t, double* v, double* v1, double* v2);

/// B 样条：构造节点向量并解配置方程组（**精确插值**的 B 样条系数）
/// @param[in]  x      数据节点（升序、严格递增；长度 n）
/// @param[in]  y      数据值（长度 n）
/// @param[in]  n      数据点数（≥ 2）
/// @param[in]  degree 次数（1 ≤ degree ≤ 4；公共面固定用 XM_INTERP_BSPLINE_DEGREE）
/// @param[out] knots  节点向量输出（长度 n + degree + 1；**夹持**构造）
/// @param[out] coeffs B 样条系数输出（长度 n）
/// @return true 成功；false 表示节点非法、配置方程组奇异或残差超阈
/// @note **节点向量是「夹持 + 内部节点取数据点」**：两端各 degree+1 个重复节点
///       （夹持 ⇒ 样条过端点且端点导数唯一），内部节点取数据点本身（简单节点 ⇒
///       样条在内部 C^{degree−1} 连续）⇒ 内部节点个数 = n − degree − 1。
/// @note **配置方程组 `N_j(x_i)·c_j = y_i` 是带状（上下带宽各 degree）** ⇒ 用
///       **无主元的带状消元**求解（该矩阵是全正矩阵，实测最小主元 ~0.17、
///       消元增长因子 1.0 ⇒ 无主元消元稳定）；奇异时返回 false。
bool BSplineBuild(const double* x, const double* y, int64_t n, int32_t degree, double* knots,
                  double* coeffs);

/// B 样条求值（Cox–de Boor 表 + 导数恒等式）
/// @param[in]  knots 节点向量（长度 n + degree + 1）
/// @param[in]  degree 次数
/// @param[in]  n     基函数个数（= 数据点数）
/// @param[in]  coeffs B 样条系数（长度 n）
/// @param[in]  x     求值点（落在 [knots[degree], knots[n]] 内）
/// @param[out] v     函数值（可为 NULL）
/// @param[out] v1    一阶导（可为 NULL）
/// @param[out] v2    二阶导（可为 NULL）
void BSplineEval(const double* knots, int32_t degree, int64_t n, const double* coeffs, double x,
                 double* v, double* v1, double* v2);

/// 三对角方程组求解（Thomas 算法；对称正定的自然样条用）
/// @param[in]  n  阶数（1 ≤ n ≤ XM_NUMERIC_MAX_WORK_ELEMS）
/// @param[in]  a  次对角下（长度 n-1）
/// @param[in]  b  对角（长度 n）
/// @param[in]  c  次对角上（长度 n-1）
/// @param[in]  d  右端（长度 n）
/// @param[out] x 解（长度 n）
/// @return true 成功；false 表示某个主元为 0（奇异）或阶数越界
/// @note **n ≤ `XM_NUMERIC_MAX_WORK_ELEMS` 是 D-45 ① 的落点**：三个 O(n) 内部缓冲
///       （dd / piv / mult）的分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上。
inline bool SolveTridiagonal(int64_t n, const double* a, const double* b, const double* c,
                             const double* d, double* x)
{
    if ((n < 1) || (n > XM_NUMERIC_MAX_WORK_ELEMS)) {
        return false;
    }
    /* 消元因子、修改后的右端、修改后的对角**分三个数组**：
     * 消元因子在回代时要单独用，而修改后的对角是回代的除数 ⇒ 复用同一块
     * 缓冲会让回代除以「因子」而不是「主元」（2026-10-21 修：此前把 bb[i−1]
     * 原地改成因子，回代又拿它当除数 ⇒ 样条解错）。 */
    std::vector<double> dd(static_cast<size_t>(n), 0.0);
    std::vector<double> piv(static_cast<size_t>(n), 0.0);
    std::vector<double> mult(static_cast<size_t>(n > 1 ? n - 1 : 1), 0.0);
    for (int64_t i = 0; i < n; ++i) {
        dd[static_cast<size_t>(i)] = d[i];
        piv[static_cast<size_t>(i)] = b[i];
    }
    for (int64_t i = 1; i < n; ++i) {
        const double p = piv[static_cast<size_t>(i - 1)];
        if (p == 0.0) {
            return false;
        }
        const double m = a[i - 1] / p;
        mult[static_cast<size_t>(i - 1)] = m;
        dd[static_cast<size_t>(i)] -= m * d[static_cast<size_t>(i - 1)];
        piv[static_cast<size_t>(i)] -= m * c[i - 1];
    }
    if (piv[static_cast<size_t>(n - 1)] == 0.0) {
        return false;
    }
    x[n - 1] = dd[static_cast<size_t>(n - 1)] / piv[static_cast<size_t>(n - 1)];
    for (int64_t i = n - 2; i >= 0; --i) {
        x[i] = (dd[static_cast<size_t>(i)] - (c[i] * x[i + 1])) / piv[static_cast<size_t>(i)];
    }
    return true;
}

} /* namespace numeric */
} /* namespace xm */

#endif /* XMATH_NUMERIC_INTERNAL_XMI_NUMERIC_H */
