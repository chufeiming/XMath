/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ArkImex.cpp
 *  模块:   numeric（L6 数值方法） / ode（ARK/IMEX 线性隐式型基对内核）
 *  职责:   ARK/IMEX 基对的单步推进（Jacobian + 稠密 LU + 逐级推进）与求解循环
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 系数唯一真值源是生成文件 ArkImexCoeffs.inc（禁手抄）**：本文件**不含
 *      任何手抄系数**——γ / α / b / a 全部取自生成器（GenArkImexCoeffs.py）产出
 *      的 .inc（10 篇 §4.6.2 (3)：系数闭式可推导 ⇒ 无「解不出来」的风险；19 篇
 *      §8 的 DOP853 教训：手抄一次 tableau ⇒ 阶从 8 掉到 1）。
 *
 *      **R2 误差估计是「嵌入对」：2 阶解 − 一阶嵌入解 ⇒ O(h²)，是估计不是上界**：
 *      本格式的基对（α = b = (1/2,1/2)）只给一个 2 阶解 ⇒ 取**第一级的 k₁** 组成
 *      一阶嵌入解 ŷ = y_n + h·k₁（局部误差 O(h²)）⇒ Δ = h·Σ_i (b_i − e_i)·k_i 是
 *      **O(h²)** 的量 ⇒ **与方法的全局误差（O(h²)）同阶** ⇒ 步长控制的阶标度取
 *      **1/2** ⇒ 容差语义与 RK45 / DOP853 路径一致（rtol ⇒ 全局误差 ~ rtol）。
 *      ⚠ **曾用「步长减半（Richardson）」的阶 3 估计量，并被实测否掉**：阶 3 的
 *      **局部**估计量配 2 阶**全局**误差 ⇒ 控制器把 h 钉在 tol^(1/3) ⇒ 全局误差
 *      ≈ tol^(2/3) ≫ tol（实测：相对差 1.4e−08 vs rtol 1e−10）⇒ 与另两条路径
 *      **不一致** ⇒ 改为嵌入对（登记见交卷报告第 6 节「自己的错误」）。
 *      ⇒ 全局截断误差走 errEstimateAbs（**估计**），cert 恒为 UNVERIFIED
 *      （03 篇 §3.2 的 E1 / E4 分离纪律）。
 *
 *      **R3 Jacobian 冻结在步首**：J = ∂f/∂y(t_n, y_n) 用中心差分算一次（步长
 *      √ε·max(|y|,1)）⇒ 步内两级共用同一个 (I − hγJ)（只做一次 LU 分解）。
 *      差分误差的相对量级 O(√u) ⇒ 引入的解误差 O(√u·h²)，相对 2 阶截断误差
 *      O(h³) 的比值是 √u/h ⇒ 在 h ≫ √u（≈1.5e−8）时**不主导**；但对**刚性**
 *      问题，Jacobian 的相对误差 ε_J 会放大为解的相对误差 ≈ |λ|·T·ε_J ⇒ 需要
 *      精确 Jacobian 的场景**不可**直接用本路径（登记见 10 篇 §4.6.3）。
 *
 *      **R4 失败不写调用方出参（22 篇 §3.1）**：本路径的所有中间量都算在**层内
 *      工作区**里 ⇒ 失败时 result 的任何字段都不被改写（唯一例外：公共入口的
 *      XM_OVERFLOW 写需求数）⇒ 停止原因只走独立诊断出参 reason。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/ode、core/mem、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::ArkImexWorkspaceCreate、ArkImexWorkspaceDestroy、
 *          ArkImexStep、SolveOdeArkImex
 *  不变量: 成功时 result->steps > 0 且 result->rhsEvals 恒等于
 *          1 + (2n+2)·(接受步 + 拒步) + 2（稠密输出的两次端点求值）；
 *          result->cert 恒为 XM_CERT_UNVERIFIED；失败时 result 不被改写
 *  线程:   confined（求解循环的状态在本次求解的局部缓冲里；工作区由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev1  初版（W-R12-ARK：ARK/IMEX 基对路径落地；阶 2 / L-稳定；
 *                      误差估计 = **嵌入对**（2 阶解 − 一阶嵌入解），O(h²)，
 *                      步长控制的阶标度 1/2 ⇒ 容差语义与 RK45 / DOP853 一致）
 *============================================================================*/

#include "XMath/Numeric/Ode.h"

#include "XMath/Core/Mem.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include "../Internal/XmI_Numeric.h"
#include "ArkImexCoeffs.inc"
#include "XmI_OdeArkImex.h"
#include "XmI_OdeDop853.h"

namespace xm {
namespace numeric {

namespace {

/// ARK/IMEX 的级数与系数（唯一真值源：ArkImexCoeffs.inc）
using arkimex::kAlpha;
using arkimex::kCouple;
using arkimex::kGamma;
using arkimex::kStageCount;
using arkimex::kWeight;

/// 中心差分的步长系数（√ε = 1.4901161193847656e−08）
/// @note 差分截断误差 O(d²) 与相消舍入 O(u/d) 的折中点（d = √u）；
///       与生成器探针 GenArkImexCoeffs.py 的 jac_central **同口径**。
constexpr double kJacStep = 1.4901161193847656e-08;

/// 奇异判定的相对阈值（主元 ≤ 该倍数 × 矩阵范数 ⇒ 判奇异）
constexpr double kSingularRelTol = 1.0e-14;

/// 初始步长启发式的下限阈值（Hairer 口径；同 RK45 / DOP853 路径）
constexpr double kTinyNorm = 1.0e-5;

/// 初始步长系数（Hairer 口径：h₀ = 0.01·d₀/d₁；同 RK45 / DOP853 路径）
constexpr double kInitStepFactor = 0.01;

/// 终点判定的舍入容差（4 个 ulp 量级；同 RK45 / DOP853 路径）
constexpr double kEndTolFactor = 4.0;

/// ARK/IMEX 路径的步长控制指数档
/// @note 误差估计 = **一阶嵌入解与 2 阶解之差**（O(h²)）⇒ 阶标度 **1/2**
///       = (2 + 1)/6；6 次根已存在（纯算术，无超越函数；03 篇 §6.2）。
/// @note **为什么不是「步长减半」的阶 3 估计量**：估计量的阶若**不等于**方法的
///       **全局**误差阶，容差语义就断了——阶 3 的局部估计量配 2 阶全局误差 ⇒
///       控制器把 h 钉在 tol^(1/3) ⇒ 全局误差 ≈ tol^(2/3) ≫ tol（实测：相对差
///       1.4e−08 vs rtol 1e−10）⇒ 与 RK45 / DOP853 的「rtol ⇒ 全局误差 ~ rtol」
///       **不一致** ⇒ 故改用嵌入对（估计量阶 2 = 全局阶 2）⇒ 语义一致。
constexpr StepExponents kStepExponents = {6, 2, 1, 3};

/// 阶标度的结构约束（10 篇 §4.6：两个指数之和 = 满阶指数）
static_assert(kStepExponents.currentPow + kStepExponents.historyPow ==
                  kStepExponents.fullOrderPow,
              "ARK/IMEX 的两个指数之和必须等于满阶指数（10 篇 §4.6）");

/// 一阶嵌入解的权（ŷ_{n+1} = y_n + h·Σ_i e_i·k_i）
/// @note 取 e = (1, 0) ⇒ ŷ 用**第一级的 k₁** ⇒ 该嵌入解是**一阶**解（局部误差
///       O(h²)）⇒ 它与 2 阶解之差 Δ = h·Σ_i (b_i − e_i)·k_i 是 **O(h²)** 的量
///       ⇒ 与方法的**全局**误差（O(h²)）**同阶** ⇒ 步长控制的阶标度取 1/2
///       ⇒ 容差语义与 RK45 / DOP853 路径一致（盒式头 R2）。
constexpr double kEmbeddedWeight[kStageCount] = {
    1.0,  // e1（一阶嵌入解只用第一级）
    0.0,  // e2
};

/// 「恰为零」的判定（用符号实现，避开浮点等值比较；22 篇 §4）
/// @param[in] v 待判定的值
/// @return v 是有限值且既不正也不负 ⇒ 真
bool IsExactZero(double v)
{
    return Xm_IsFinite(v) && !(v > 0.0) && !(v < 0.0);
}

/// 一次尝试（3 个子步）的浮点运算次数上界（E1 舍入上界的口径；03 篇 §3.2）
/// @param[in] n 分量数
/// @return 运算次数上界
/// @note 逐子步计：LU 分解 ≈ n³/3；中心差分 2n 次求值 × n 个分量 ≈ 2n²；
///       回代 ≈ n²；级点装配与解更新 O(n) ⇒ 取 n³/3 + 3n²；一次尝试 3 个子步
///       ⇒ 3 倍 ⇒ n³ + 9n²。
double ArkOpsPerAttempt(int64_t n)
{
    const double dn = static_cast<double>(n);
    return (dn * dn * dn) + (9.0 * dn * dn);
}

/// 稠密 LU 分解（部分主元；**就地**分解 A）
/// @param[in,out] ws   工作区（矩阵在 mat 里）
/// @param[in]     n    阶数（> 0）
/// @param[in]     norm 矩阵的最大元绝对值（奇异判定的相对基准）
/// @return XM_OK 成功；XM_NUMERIC 矩阵奇异（主元过小）
XmStatus LuFactor(ArkImexWorkspace* ws, int64_t n, double norm)
{
    const double tiny = kSingularRelTol * norm;
    for (int64_t k = 0; k < n; ++k) {
        int64_t pivotRow = k;
        double best = std::fabs(ws->mat[(k * n) + k]);
        for (int64_t i = k + 1; i < n; ++i) {
            const double v = std::fabs(ws->mat[(i * n) + k]);
            if (v > best) {
                best = v;
                pivotRow = i;
            }
        }
        if (!(best > tiny)) {
            return XM_NUMERIC;  /* 奇异：(I − hγJ) 不可逆 ⇒ 步进失败 */
        }
        ws->piv[k] = static_cast<int32_t>(pivotRow);
        if (pivotRow != k) {
            for (int64_t j = 0; j < n; ++j) {
                const double tmp = ws->mat[(k * n) + j];
                ws->mat[(k * n) + j] = ws->mat[(pivotRow * n) + j];
                ws->mat[(pivotRow * n) + j] = tmp;
            }
        }
        const double inv = 1.0 / ws->mat[(k * n) + k];
        for (int64_t i = k + 1; i < n; ++i) {
            ws->mat[(i * n) + k] *= inv;
            const double f = ws->mat[(i * n) + k];
            for (int64_t j = k + 1; j < n; ++j) {
                ws->mat[(i * n) + j] -= (f * ws->mat[(k * n) + j]);
            }
        }
    }
    return XM_OK;
}

/// 用已分解的 LU 求解 A·x = b
/// @param[in,out] ws 工作区（已分解的矩阵与置换）
/// @param[in]     n  阶数（> 0）
/// @param[in,out] b  右端（**就地**按置换重排）
/// @param[out]    x  解（长度 n）
/// @note b 的置换必须与分解时的行交换**同序**应用 ⇒ 前代得 L·y = P·b、回代得
///       U·x = y（标准部分主元 LU 的求解口径）。
void LuSolve(const ArkImexWorkspace* ws, int64_t n, double* b, double* x)
{
    for (int64_t k = 0; k < n; ++k) {
        const int64_t p = ws->piv[k];
        if (p != k) {
            const double tmp = b[k];
            b[k] = b[p];
            b[p] = tmp;
        }
    }
    for (int64_t i = 0; i < n; ++i) {
        double sum = b[i];
        for (int64_t j = 0; j < i; ++j) {
            sum -= (ws->mat[(i * n) + j] * x[j]);
        }
        x[i] = sum;
    }
    for (int64_t i = n - 1; i >= 0; --i) {
        double sum = x[i];
        for (int64_t j = i + 1; j < n; ++j) {
            sum -= (ws->mat[(i * n) + j] * x[j]);
        }
        x[i] = sum / ws->mat[(i * n) + i];
    }
}

/// 构造本步的三次 Hermite 稠密输出（**2 次额外 RHS**：步首 / 步末导数）
/// @param[in,out] dense 稠密输出状态（Hermite 形态）
/// @param[in]     t0    步起点时刻
/// @param[in]     h     步长
/// @param[in]     y0    步首状态（长度 n）
/// @param[in]     y1    步末状态（长度 n）
/// @param[in]     rhs   右端项回调
/// @param[in]     ud    回调上下文
/// @param[in]     n     分量数（> 0）
/// @param[out]    f0    步首导数（长度 n；工作区）
/// @param[out]    f1    步末导数（长度 n；工作区）
/// @return XM_OK 成功；回调的非 XM_OK 原样传播；非有限值 ⇒ XM_NUMERIC
XmStatus BuildDense(void* dense, double t0, double h, const double* y0, const double* y1,
                    XmOdeRhs rhs, void* ud, int64_t n, double* f0, double* f1)
{
    XmStatus st = rhs(t0, y0, f0, ud);
    if (st != XM_OK) {
        return st;
    }
    st = rhs(t0 + h, y1, f1, ud);
    if (st != XM_OK) {
        return st;
    }
    for (int64_t i = 0; i < n; ++i) {
        if (!Xm_IsFinite(f0[i]) || !Xm_IsFinite(f1[i])) {
            return XM_NUMERIC;
        }
    }
    OdeDenseSet(dense, t0, h, y0, f0, y1, f1);
    return XM_OK;
}

} /* namespace */
XmStatus ArkImexWorkspaceCreate(int64_t n, ArkImexWorkspace* ws)
{
    if ((ws == nullptr) || (n < 1)) {
        return XM_BAD_PARAM;
    }
    /* D-45 ①「有界分配」：本工作区是 **O(n²)**（矩阵 n² + 8n 个 double）⇒ 上界
     * 先判红 ⇒ 分配量有可证上界（n = XM_NUMERIC_MAX_NODES 时约 8 MiB）
     * ⇒ 分配失败被限制在有界的小额申请上（25 篇 §3）。 */
    if (n > XM_NUMERIC_MAX_NODES) {
        return XM_BAD_PARAM;
    }
    const size_t nn = static_cast<size_t>(n);
    void* raw = nullptr;
    XmStatus st = XmMem_Alloc(((nn * nn) + (10U * nn)) * sizeof(double), &raw);
    if (st != XM_OK) {
        return st;
    }
    void* praw = nullptr;
    st = XmMem_Alloc(nn * sizeof(int32_t), &praw);
    if (st != XM_OK) {
        XmMem_Free(raw);
        return st;
    }
    double* const buf = static_cast<double*>(raw);
    ws->mat = buf;
    ws->yPlus = buf + (nn * nn);
    ws->yMinus = ws->yPlus + nn;
    ws->fPlus = ws->yMinus + nn;
    ws->fMinus = ws->fPlus + nn;
    ws->stage = ws->fMinus + nn;
    ws->rhsVec = ws->stage + nn;
    ws->kStage = ws->rhsVec + nn;
    ws->yTmp = ws->kStage + (static_cast<size_t>(kStageCount) * nn);
    ws->yErr = ws->yTmp + nn;
    ws->piv = static_cast<int32_t*>(praw);
    ws->n = n;
    return XM_OK;
}

void ArkImexWorkspaceDestroy(ArkImexWorkspace* ws)
{
    if (ws == nullptr) {
        return;
    }
    if (ws->mat != nullptr) {
        XmMem_Free(ws->mat);
    }
    if (ws->piv != nullptr) {
        XmMem_Free(ws->piv);
    }
    ws->mat = nullptr;
    ws->piv = nullptr;
    ws->n = 0;
}

XmStatus ArkImexStep(double t, const double* y, double h, XmOdeRhs rhs, void* ud, int64_t n,
                     ArkImexWorkspace* ws, double* yOut, double* errOut)
{
    if ((y == nullptr) || (yOut == nullptr) || (errOut == nullptr) || (rhs == nullptr) ||
        (ws == nullptr) || (n < 1)) {
        return XM_BAD_PARAM;
    }
    if (ws->n != n) {
        return XM_BAD_PARAM;
    }
    const size_t nn = static_cast<size_t>(n);

    /* ── ① 构造 A = I − h·γ·J（**逐列**：中心差分给出 J 的第 j 列 ⇒ 不另存 J）── */
    double norm = 0.0;
    for (int64_t j = 0; j < n; ++j) {
        const double d = kJacStep * std::fmax(std::fabs(y[j]), 1.0);
        for (int64_t i = 0; i < n; ++i) {
            ws->yPlus[i] = y[i];
            ws->yMinus[i] = y[i];
        }
        ws->yPlus[j] += d;
        ws->yMinus[j] -= d;
        XmStatus st = rhs(t, ws->yPlus, ws->fPlus, ud);
        if (st != XM_OK) {
            return st;
        }
        st = rhs(t, ws->yMinus, ws->fMinus, ud);
        if (st != XM_OK) {
            return st;
        }
        const double inv2d = 1.0 / (2.0 * d);
        for (int64_t i = 0; i < n; ++i) {
            const double jij = (ws->fPlus[i] - ws->fMinus[i]) * inv2d;
            const double aij = ((i == j) ? 1.0 : 0.0) - ((h * kGamma) * jij);
            if (!Xm_IsFinite(aij)) {
                return XM_NUMERIC;
            }
            ws->mat[(static_cast<size_t>(i) * nn) + static_cast<size_t>(j)] = aij;
            const double mag = std::fabs(aij);
            if (mag > norm) {
                norm = mag;
            }
        }
    }

    /* ── ② 就地 LU 分解（部分主元；两级共用同一个 A）── */
    XmStatus status = LuFactor(ws, n, norm);
    if (status != XM_OK) {
        return status;
    }

    /* ── ③ 逐级推进（A 严格下三角 ⇒ 无 Newton；级点只依赖先前的级）── */
    for (int32_t s = 0; s < kStageCount; ++s) {
        for (int64_t j = 0; j < n; ++j) {
            double zeta = 0.0;
            for (int32_t l = 0; l < s; ++l) {
                zeta += (kCouple[s][l] *
                         ws->kStage[(static_cast<size_t>(l) * nn) + static_cast<size_t>(j)]);
            }
            ws->stage[j] = y[j] + (h * zeta);
        }
        status = rhs(t + (kAlpha[s] * h), ws->stage, ws->rhsVec, ud);
        if (status != XM_OK) {
            return status;
        }
        LuSolve(ws, n, ws->rhsVec, ws->kStage + (static_cast<size_t>(s) * nn));
        for (int64_t j = 0; j < n; ++j) {
            const double kj =
                ws->kStage[(static_cast<size_t>(s) * nn) + static_cast<size_t>(j)];
            if (!Xm_IsFinite(kj)) {
                return XM_NUMERIC;
            }
        }
    }

    /* ── ④ 解更新 y_{n+1} = y_n + h·Σ_i b_i·k_i，并给出**嵌入对误差估计** ── */
    for (int64_t j = 0; j < n; ++j) {
        double inc = 0.0;
        double emb = 0.0;
        for (int32_t s = 0; s < kStageCount; ++s) {
            const double kj =
                ws->kStage[(static_cast<size_t>(s) * nn) + static_cast<size_t>(j)];
            inc += (kWeight[s] * kj);
            emb += (kEmbeddedWeight[s] * kj);
        }
        const double v = y[j] + (h * inc);
        /* Δ = 2 阶解 − 一阶嵌入解 = h·Σ_i (b_i − e_i)·k_i（O(h²)；**估计**、
         * **非上界**）⇒ 与方法的**全局**误差（O(h²)）同阶 ⇒ 容差语义与
         * RK45 / DOP853 一致（盒式头 R2）。 */
        const double err = h * (inc - emb);
        if (!Xm_IsFinite(v) || !Xm_IsFinite(err)) {
            return XM_NUMERIC;
        }
        ws->yTmp[j] = v;
        ws->yErr[j] = err;
    }
    for (int64_t j = 0; j < n; ++j) {
        yOut[j] = ws->yTmp[j];
    }
    for (int64_t j = 0; j < n; ++j) {
        errOut[j] = ws->yErr[j];
    }
    return XM_OK;
}

XmStatus SolveOdeArkImex(const XmOdeOptions* opt, XmOdeResult* result, XmOdeStopReason* reason)
{
    const int64_t n = opt->n;
    const size_t nn = static_cast<size_t>(n);

    /* ── 工作区（一次性有界申请；失败按 XM_OOM 处理，25 篇 §3）──────────────── */
    ArkImexWorkspace ws = {};
    XmStatus status = ArkImexWorkspaceCreate(n, &ws);
    if (status != XM_OK) {
        if (reason != nullptr) {
            *reason = XM_ODE_SOLVER_FAIL;
        }
        return status;
    }

    /* 状态缓冲：y / yPrev / yHalf（步末解）/ yTmp（中间量）/ delta / f0 / f1
     * （各 n 元） */
    void* raw = nullptr;
    status = XmMem_Alloc((7U * nn) * sizeof(double), &raw);
    if (status != XM_OK) {
        ArkImexWorkspaceDestroy(&ws);
        if (reason != nullptr) {
            *reason = XM_ODE_SOLVER_FAIL;
        }
        return status;
    }
    double* const buf = static_cast<double*>(raw);
    double* const y = buf;                   /* 当前状态 */
    double* const yPrev = buf + nn;          /* 上一接受步的步首状态（稠密输出用） */
    double* const yHalf = buf + (2U * nn);   /* 本步的 2 阶解（被接受的解） */
    double* const yTmp = buf + (3U * nn);    /* 中间量（事件时刻的取值） */
    double* const delta = buf + (4U * nn);   /* 嵌入对误差估计 */
    double* const f0 = buf + (5U * nn);      /* 稠密输出的步首导数 */
    double* const f1 = buf + (6U * nn);      /* 稠密输出的步末导数 */

    for (int64_t i = 0; i < n; ++i) {
        y[i] = opt->y0[i];
        yPrev[i] = opt->y0[i];
    }

    /* 稠密输出状态（三次 Hermite 形态；与 RK45 路径同形态） */
    void* dense = nullptr;
    status = OdeDenseCreate(n, &dense);
    if (status != XM_OK) {
        XmMem_Free(raw);
        ArkImexWorkspaceDestroy(&ws);
        if (reason != nullptr) {
            *reason = XM_ODE_SOLVER_FAIL;
        }
        return status;
    }

    /* ── 初始求值（1 次 RHS；兼作初始步长启发式的 f₀）───────────────────────── */
    status = opt->rhs(opt->t0, y, f0, opt->rhsData);
    int64_t rhsEvals = 1;
    if (status != XM_OK) {
        XmMem_Free(raw);
        ArkImexWorkspaceDestroy(&ws);
        OdeDenseDestroy(dense);
        if (reason != nullptr) {
            *reason = XM_ODE_SOLVER_FAIL;
        }
        return status;
    }
    for (int64_t i = 0; i < n; ++i) {
        if (!Xm_IsFinite(f0[i])) {
            XmMem_Free(raw);
            ArkImexWorkspaceDestroy(&ws);
            OdeDenseDestroy(dense);
            if (reason != nullptr) {
                *reason = XM_ODE_NONFINITE;
            }
            return XM_NUMERIC;
        }
    }

    /* ── 初始步长（Hairer 启发式；与 RK45 / DOP853 路径同口径）──────────────── */
    double d0 = 0.0;
    double d1 = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        const double sc = opt->atol + (opt->rtol * std::fabs(y[i]));
        const double e0 = std::fabs(y[i]) / sc;
        const double e1 = std::fabs(f0[i]) / sc;
        if (e0 > d0) {
            d0 = e0;
        }
        if (e1 > d1) {
            d1 = e1;
        }
    }
    double h0 = 0.0;
    if ((d0 < kTinyNorm) || (d1 < kTinyNorm)) {
        h0 = 1.0e-6;
    } else {
        h0 = kInitStepFactor * d0 / d1;
    }
    const double span = opt->tEnd - opt->t0;
    if (h0 > std::fabs(span)) {
        h0 = std::fabs(span);
    }
    double h = ((opt->tEnd > opt->t0) ? 1.0 : -1.0) * h0;

    double t = opt->t0;
    double tLast = opt->t0;   /* 最后一个接受步的起点 */
    double hLast = h;         /* 最后一个接受步的步长 */
    int64_t steps = 0;
    int64_t rejected = 0;
    double errPrev = 0.0;     /* 上一步的归一化误差（<= 0 表示无历史） */
    double errAccum = 0.0;    /* 局部 E1 舍入的累加 */
    double truncAccum = 0.0;  /* 局部截断误差估计的累加 */
    double eventTime = std::numeric_limits<double>::quiet_NaN();
    bool eventFound = false;
    bool denseReady = false;  /* 稠密输出是否已构造（事件路径已构造 ⇒ 收尾不重复） */
    XmOdeStopReason stopReason = XM_ODE_END_TIME;
    status = XM_OK;

    while (true) {
        if ((steps + rejected) >= opt->maxSteps) {
            stopReason = XM_ODE_MAX_STEPS;
            status = XM_CONVERGENCE;
            break;
        }
        double hAbs = std::fabs(h);
        const double remain = std::fabs(opt->tEnd - t);
        bool clipped = false;
        if (hAbs > remain) {
            /* 末步：精确取剩余距离（避免越过终点） */
            h = opt->tEnd - t;
            hAbs = remain;
            clipped = true;
        }
        if (!clipped && (hAbs < opt->minStep)) {
            stopReason = XM_ODE_MIN_STEP;
            status = XM_CONVERGENCE;
            break;
        }

        /* ── 单步推进（2n + 2 次 RHS：Jacobian 2n + 两级级点 2）────────────── */
        status = ArkImexStep(t, y, h, opt->rhs, opt->rhsData, n, &ws, yHalf, delta);
        rhsEvals += (2 * n) + 2;
        if (status != XM_OK) {
            stopReason = (status == XM_NUMERIC) ? XM_ODE_NONFINITE : XM_ODE_SOLVER_FAIL;
            break;
        }

        /* 归一化误差范数：逐分量混合容差下的**无穷范数**（口径同 DOP853 路径） */
        double errNorm = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            const double sc =
                opt->atol + (opt->rtol * std::fmax(std::fabs(y[i]), std::fabs(yHalf[i])));
            const double e = std::fabs(delta[i]) / sc;
            if (e > errNorm) {
                errNorm = e;
            }
        }
        if (!Xm_IsFinite(errNorm)) {
            stopReason = XM_ODE_NONFINITE;
            status = XM_NUMERIC;
            break;
        }

        if (errNorm > 1.0) {
            /* 拒步：按**满阶**指数 1/3 缩短步长（同 RK45 / DOP853 路径的结构） */
            double factor = 0.0;
            StepControlRejectFactorEx(errNorm, kStepExponents, &factor);
            h = h * factor;
            ++rejected;
            continue;
        }

        /* 接受本步：步首状态留档（稠密输出与事件检测都要用） */
        for (int64_t i = 0; i < n; ++i) {
            yPrev[i] = y[i];
        }

        /* 局部 E1 舍入上界：|y| + |增量| 的量级（增量 = 步末解 − 步首解） */
        double local = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            local += std::fabs(yPrev[i]) + std::fabs(yHalf[i] - yPrev[i]);
        }
        errAccum += GammaK(ArkOpsPerAttempt(n)) * local;
        for (int64_t i = 0; i < n; ++i) {
            truncAccum += std::fabs(delta[i]);
        }

        /* 事件检测（只认符号变化；切向零点不被检出，10 篇 §4.6 的明确限制） */
        if (opt->event != nullptr) {
            double gStart = 0.0;
            double gEnd = 0.0;
            status = opt->event(t, yPrev, n, &gStart, opt->eventData);
            if (status != XM_OK) {
                stopReason = XM_ODE_SOLVER_FAIL;
                break;
            }
            status = opt->event(t + h, yHalf, n, &gEnd, opt->eventData);
            if (status != XM_OK) {
                stopReason = XM_ODE_SOLVER_FAIL;
                break;
            }
            bool signChange = false;
            if (IsExactZero(gStart)) {
                eventTime = t;
                eventFound = true;
            } else if (IsExactZero(gEnd)) {
                eventTime = t + h;
                eventFound = true;
            } else if ((gStart > 0.0) != (gEnd > 0.0)) {
                signChange = true;
                eventFound = true;
            }
            if (eventFound) {
                /* 本步的稠密输出（**端点事件也必须构造**：否则状态未初始化 ⇒
                 * OdeDenseEval 判 XM_BAD_PARAM ⇒ 整条求解失败） */
                status =
                    BuildDense(dense, t, h, yPrev, yHalf, opt->rhs, opt->rhsData, n, f0, f1);
                rhsEvals += 2;
                if (status != XM_OK) {
                    stopReason =
                        (status == XM_NUMERIC) ? XM_ODE_NONFINITE : XM_ODE_SOLVER_FAIL;
                    break;
                }
                denseReady = true;
                if (signChange) {
                    /* 步内零点 ⇒ Brent 定位（Events.cpp；括号收敛到步长的 1e-8） */
                    status = LocateEvent(dense, opt->event, opt->eventData, n, &eventTime);
                    if (status != XM_OK) {
                        stopReason = XM_ODE_SOLVER_FAIL;
                        break;
                    }
                }
                /* 事件时刻的解 = 稠密输出在该时刻的取值 */
                status = OdeDenseEval(dense, eventTime, yTmp);
                if (status != XM_OK) {
                    stopReason = XM_ODE_SOLVER_FAIL;
                    break;
                }
                for (int64_t i = 0; i < n; ++i) {
                    y[i] = yTmp[i];
                }
                tLast = t;
                hLast = h;
                t = eventTime;
                ++steps;
                stopReason = XM_ODE_EVENT;
                status = XM_OK;
                break;
            }
        }

        /* 推进到步末 */
        for (int64_t i = 0; i < n; ++i) {
            y[i] = yHalf[i];
        }
        tLast = t;
        hLast = h;
        t += h;
        ++steps;

        double factor = 0.0;
        StepControlFactorEx(errNorm, errPrev, kStepExponents, &factor);
        errPrev = errNorm;
        h = h * factor;

        /* 终点判定：落在终点的浮点邻域内即算到达 */
        const double endTol =
            kEndTolFactor * kUnitRoundoff * std::fmax(1.0, std::fabs(opt->tEnd));
        if (std::fabs(opt->tEnd - t) <= endTol) {
            t = opt->tEnd;
            stopReason = XM_ODE_END_TIME;
            status = XM_OK;
            break;
        }
    }

    if (status != XM_OK) {
        XmMem_Free(raw);
        ArkImexWorkspaceDestroy(&ws);
        OdeDenseDestroy(dense);
        if (reason != nullptr) {
            *reason = stopReason;
        }
        return status;
    }

    /* 求解成功 ⇒ 稠密输出：① 事件路径已构造 ⇒ 沿用（不重复构造）；② 否则为
     * **最后一步**构造（10 篇 §4.6：不作每步默认成本）⇒ RHS 计数恒为
     * 「初始 1 + (6n+6)·(接受步 + 拒步) + 2」。 */
    if (!denseReady) {
        status = BuildDense(dense, tLast, hLast, yPrev, y, opt->rhs, opt->rhsData, n, f0, f1);
        rhsEvals += 2;
        if (status != XM_OK) {
            XmMem_Free(raw);
            ArkImexWorkspaceDestroy(&ws);
            OdeDenseDestroy(dense);
            if (reason != nullptr) {
                *reason = (status == XM_NUMERIC) ? XM_ODE_NONFINITE : XM_ODE_SOLVER_FAIL;
            }
            return status;
        }
    }

    for (int64_t i = 0; i < n; ++i) {
        result->y[i] = y[i];
    }
    XmOdeResult out = {};
    out.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    out.y = result->y;
    out.yCap = result->yCap;
    out.n = n;
    out.err.abs = errAccum;          /* E1 舍入累积上界（**不含**截断误差） */
    out.err.rel = 0.0;
    out.errEstimateAbs = truncAccum; /* 各步局部估计之累加 */
    out.tEnd = t;
    out.eventTime = eventTime;
    out.steps = steps;
    out.rejected = rejected;
    out.rhsEvals = rhsEvals;
    out.reason = stopReason;
    out.cert = XM_CERT_UNVERIFIED;    /* 全局误差不可认证（盒式头 R2） */
    out.dense = dense;
    for (int32_t i = 0; i < 4; ++i) {
        out.reserved[i] = 0;
    }
    *result = out;
    XmMem_Free(raw);
    ArkImexWorkspaceDestroy(&ws);
    if (reason != nullptr) {
        *reason = stopReason;
    }
    return XM_OK;
}

} /* namespace numeric */
} /* namespace xm */
