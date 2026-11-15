/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ArkImexCoeffs.inc
 *  模块:   src/Numeric/Ode（ARK/IMEX 路径）
 *  职责:   ARK/IMEX（线性隐式型）格式的**生成系数**（禁手抄）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **生成器**：`src/Numeric/Ode/GenArkImexCoeffs.py`（进仓，可复现）。
 *      **唯一合法链路**：脚本求解阶条件 → 精确有理数级数引擎逐项复核 →
 *      生成本文件。**任何手抄都不允许**（19 篇 §8 的 DOP853 教训）。
 *
 *      **格式**（s = 2 级，逐级顺序推进；A 严格下三角 ⇒ 无需 Newton）：
 *          (I − h·γ·J)·k_i = f(t_n + α_i·h, y_n + h·Σ_j a_ij·k_j)
 *          y_{n+1}        = y_n + h·Σ_i b_i·k_i
 *      **显式-隐式配对**：隐式部分 = 步首 Jacobian 线性化项（(I − hγJ) 求解）；
 *      显式部分 = 同右端项在级点处的非线性余项（显式求值）。
 *
 *      **阶**：2 阶（级数引擎复核 h¹/h² 缺陷系数 = 0；h³ 缺陷系数**非** 0
 *      ⇒ 阶**恰为 2**、不是 3 阶）。
 *      **稳定性**：R(∞) = 0（L-稳定）。
 *============================================================================*/

namespace xm {
namespace numeric {
namespace arkimex {

/// ARK/IMEX 级数（s = 2；隐式部分 = 步首 Jacobian 线性化）
constexpr int32_t kStageCount = 2;

/// γ：(I − h·γ·J) 的系数（L-稳定的来源；γ = 1 − 1/√2）
constexpr double kGamma = 0.2928932188134525;

/// α_i：第 i 级的时刻偏移（h 的倍数）
constexpr double kAlpha[kStageCount] = {
    0.5,  // α1
    0.5,  // α2
};

/// b_i：增量权
constexpr double kWeight[kStageCount] = {
    0.5,  // b1
    0.5,  // b2
};

/// a_ij：级点耦合系数（严格下三角 ⇒ 顺序推进，无需 Newton）
constexpr double kCouple[kStageCount][kStageCount] = {
    { 0.0, 0.0 },  // 第 1 级
    { 0.41421356237309503, 0.0 },  // 第 2 级
};

} /* namespace arkimex */
} /* namespace numeric */
} /* namespace xm */
