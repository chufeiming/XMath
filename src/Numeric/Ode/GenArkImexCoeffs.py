#!/usr/bin/env python3
# ==============================================================================
#  XMath — 工业级数学库内核引擎
# ------------------------------------------------------------------------------
#  文件:   GenArkImexCoeffs.py
#  模块:   src/Numeric/Ode（ARK/IMEX 路径）
#  职责:   **生成并审计** ARK/IMEX（线性隐式型显式-隐式耦合 RK）格式的系数
#  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
# ------------------------------------------------------------------------------
#  说明:
#      **为什么必须是脚本生成**：19 篇 §8 已登记 DOP853 的教训——「手抄一遍 tableau
#      ⇒ 收敛阶从 8 阶掉到 1 阶；手抄第二遍 ⇒ 稠密输出误差大 10 个数量级」。
#      本脚本是 ARK/IMEX 系数的**唯一合法来源**（生成器进仓、可复现），
#      一次性探针脚本不进仓（01 篇 §10）。
#
#      **格式（ARK/IMEX，本层的线性隐式型）**：s = 2 级，逐级顺序推进（无 Newton）：
#          (I − h·γ·J)·k_i = f(t_n + α_i·h, y_n + h·Σ_j a_ij·k_j)      i = 1..s
#          y_{n+1}        = y_n + h·Σ_i b_i·k_i
#      其中 J = ∂f/∂y 在步首 (t_n, y_n) 的值（层内用中心差分计算）。
#      A 严格下三角 ⇒ 第 i 级只依赖 k_1..k_{i−1} ⇒ **无需 Newton 迭代**
#      ⇒ 无迭代预算 ⇒ 确定性可复现。
#
#      **显式/隐式的配对口径**：隐式部分 = 以步首 Jacobian 线性化的线性项
#      （经 (I − h·γ·J) 求解）；显式部分 = 同一右端项在级点处的**非线性余项**
#      （显式求值）。即「显式-隐式耦合」在**单个右端项回调**下成立 ⇒
#      公共面**零新增**（不改签名、不加枚举、不加结构体字段）。
#
#      **阶条件的推导（脚本内以精确有理数复核，不靠手抄）**：把方案的增量展开成
#      h 的幂级数，与真解的 Taylor 展开逐项比对 ⇒ 得独立条件 C0..C6；
#      稳定性函数 R(z) 的 R(∞) = 0（L-稳定）给出 L-稳定条件。
#      脚本用**有理数级数引擎**把这两套判据**交叉验证**（互为独立实现）。
# ------------------------------------------------------------------------------
#  依赖:   python3 标准库（fractions）+ numpy（仅用于数值求解初值）
#  导出:   ArkImexCoeffs.inc（生成的 C++ 系数块）
#  不变量: 生成物逐项通过级数引擎复核（h¹/h² 缺陷系数 = 0；h³ 缺陷系数**非** 0
#            ⇒ 阶**恰为 2**、不是 3 阶）
#  线程:   单线程（一次性系数生成器）
# ------------------------------------------------------------------------------
#  变更:
#      2026-10-25  rev1  初版（W-ODE：ARK/IMEX 系数生成与审计）
# ==============================================================================
"""ARK/IMEX（线性隐式型）格式的系数生成 + 逐项审计。

用法（在仓库根下）：
    python3 src/Numeric/Ode/GenArkImexCoeffs.py            # 生成 .inc
    python3 src/Numeric/Ode/GenArkImexCoeffs.py --check    # 只审计（不写文件）

判据来源：
  * 阶条件 C0..C6 —— 本脚本用**有理数级数引擎**从「方案增量 ≡ 真解 Taylor 展开」
    独立推导并复核（见 ORDER_CONDITIONS 与 engine 段）。
  * L-稳定条件 —— 稳定性函数 R(z) = 1 + z·bᵀ(I − zB)⁻¹e，B = γI + A，
    R(∞) = 0 ⇔ bᵀB⁻¹e = 1（与 `l_stability_inner` 的实现同口径；s = 2 时
    即 1 − (b₁+b₂)/γ + b₂a₂₁/γ² = 0）。
"""

from __future__ import annotations

import sys
from fractions import Fraction as F

import numpy as np

# ------------------------------------------------------------------------------
# 1. 有理数截断幂级数引擎（精确：全部用 Fraction，无浮点误差）
#    级数用列表表示，索引 = h 的幂次。
# ------------------------------------------------------------------------------


def s_const(value: F, k: int) -> list:
    return [value] + [F(0)] * k


def s_add(a: list, b: list, k: int) -> list:
    out = []
    for i in range(k + 1):
        x = a[i] if i < len(a) else F(0)
        y = b[i] if i < len(b) else F(0)
        out.append(x + y)
    return out


def s_scale(a: list, c, k: int) -> list:
    out = [(a[i] if i < len(a) else F(0)) * c for i in range(k + 1)]
    return out


def s_mul(a: list, b: list, k: int) -> list:
    out = [F(0)] * (k + 1)
    for i in range(k + 1):
        ai = a[i] if i < len(a) else F(0)
        if ai == 0:
            continue
        for j in range(k + 1 - i):
            bj = b[j] if j < len(b) else F(0)
            out[i + j] += ai * bj
    return out


def s_inv(a: list, k: int) -> list:
    """1/a 的截断级数（要求 a[0] ≠ 0）"""
    a0 = a[0]
    if a0 == 0:
        raise ValueError("s_inv: 常数项为 0")
    out = [F(0)] * (k + 1)
    out[0] = 1 / a0
    for n in range(1, k + 1):
        acc = F(0)
        for i in range(1, min(n, len(a) - 1) + 1):
            acc += a[i] * out[n - i]
        out[n] = -acc / a0
    return out


def s_shift(a: list, k: int) -> list:
    """h·a（幂次整体上移一位）"""
    return [F(0)] + [(a[i] if i < len(a) else F(0)) for i in range(k)]


# ------------------------------------------------------------------------------
# 2. 方案级数：给定系数与测试问题的导数数据，算出方案增量的级数
#    测试问题（标量）的数据：
#      f0   = f(t0, y0)
#      f1   = ∂f/∂t,  f2 = ∂f/∂y,  f11 = ∂²f/∂t²,
#      f12  = ∂²f/∂t∂y, f22 = ∂²f/∂y²   （均在基点处）
#      y1 = y'(t0), y2 = y''(t0), y3 = y'''(t0)
# ------------------------------------------------------------------------------


def scheme_increment(coef: dict, prob: dict, k: int) -> list:
    """方案增量 y_n+1 − y_n 的 h 级数（精确有理数）"""
    s = len(coef["b"])
    stages = [None] * s
    for i in range(s):
        # ζ_i = Σ_{j<i} a_ij k_j（级点偏移 / h）
        zeta = [F(0)] * (k + 1)
        for j in range(i):
            zeta = s_add(zeta, s_scale(stages[j], coef["a"][i][j], k), k)
        hz = s_shift(zeta, k)                      # h·ζ
        alpha = coef["alpha"][i]
        # f(t0 + αh, y0 + hζ) 展开到 h²
        fs = s_const(F(prob["f0"]), k)
        fs = s_add(fs, s_scale(s_const(F(0), k), 0, k), k)
        fs = s_add(fs, _mono1(alpha * prob["f1"], k), k)             # f1·αh
        fs = s_add(fs, s_scale(hz, prob["f2"], k), k)                # f2·hζ
        fs = s_add(fs, _mono2(F(prob["f11"]) * alpha * alpha / 2, k), k)
        fs = s_add(fs, s_scale(s_mul(_mono1(alpha, k), hz, k), prob["f12"], k), k)
        fs = s_add(fs, s_scale(s_mul(hz, hz, k), F(prob["f22"]) / 2, k), k)
        # k_i = f_series / (1 − γ·f2·h)
        denom = [F(1), -F(prob["f2"]) * coef["gamma"]]
        stages[i] = s_mul(fs, s_inv(denom, k), k)
    inc = [F(0)] * (k + 1)
    for i in range(s):
        inc = s_add(inc, s_scale(s_shift(stages[i], k), coef["b"][i], k), k)
    return inc


def _mono1(c, k: int) -> list:
    out = [F(0)] * (k + 1)
    if k >= 1:
        out[1] = F(c)
    return out


def _mono2(c, k: int) -> list:
    out = [F(0)] * (k + 1)
    if k >= 2:
        out[2] = F(c)
    return out


def exact_increment(prob: dict, k: int) -> list:
    """真解增量 y(t0+h) − y(t0) 的 h 级数（到 h³）"""
    out = [F(0)] * (k + 1)
    if k >= 1:
        out[1] = F(prob["y1"])
    if k >= 2:
        out[2] = F(prob["y2"]) / 2
    if k >= 3:
        out[3] = F(prob["y3"]) / 6
    return out


def defect_coeffs(coef: dict, prob: dict, k: int = 3) -> list:
    """缺陷级数的 h¹/h²/h³ 系数（必须全为 0 ⇒ 阶条件成立）
    缺陷 = 方案增量 − 真解增量（**相减**）"""
    scheme = scheme_increment(coef, prob, k)
    exact = exact_increment(prob, k)
    d = []
    for i in range(k + 1):
        d.append(scheme[i] - (exact[i] if i < len(exact) else F(0)))
    return [d[1], d[2], d[3]]


# ------------------------------------------------------------------------------
# 3. 测试问题族（标量；基点处取值）
#    覆盖 f_t / f_y / f_tt / f_ty / f_yy 五类导数 ⇒ 阶条件被充分激励
# ------------------------------------------------------------------------------


def problem_set(t0: F, y0: F) -> list:
    probs = []
    # P1: y' = y            （纯线性）
    probs.append(dict(name="y'=y", f0=y0, f1=F(0), f2=F(1), f11=F(0), f12=F(0), f22=F(0),
                      y1=y0, y2=y0, y3=y0))
    # P2: y' = t            （纯非自治）
    probs.append(dict(name="y'=t", f0=t0, f1=F(1), f2=F(0), f11=F(0), f12=F(0), f22=F(0),
                      y1=t0, y2=F(1), y3=F(0)))
    # P3: y' = y²           （非线性 f_yy）
    probs.append(dict(name="y'=y^2", f0=y0 * y0, f1=F(0), f2=2 * y0, f11=F(0), f12=F(0), f22=F(2),
                      y1=y0 * y0, y2=2 * y0 ** 3, y3=6 * y0 ** 4))
    # P4: y' = t·y          （交叉项 f_ty）—— y = y0·e^{t²/2}
    #     y' = t·y ⇒ y'' = y + t·y' ⇒ y''' = 2y' + t·y''
    probs.append(dict(name="y'=t*y", f0=t0 * y0, f1=y0, f2=t0, f11=F(0), f12=F(1), f22=F(0),
                      y1=t0 * y0, y2=y0 + t0 * (t0 * y0), y3=2 * (t0 * y0) + t0 * (y0 + t0 * (t0 * y0))))
    # P5: y' = y + t²       （非自治 + 线性）—— y'' = y' + 2t ⇒ y''' = y'' + 2
    probs.append(dict(name="y'=y+t^2", f0=y0 + t0 * t0, f1=2 * t0, f2=F(1), f11=F(2), f12=F(0),
                      f22=F(0), y1=y0 + t0 * t0, y2=y0 + t0 * t0 + 2 * t0,
                      y3=y0 + t0 * t0 + 4 * t0 + 2))
    return probs


# ------------------------------------------------------------------------------
# 4. 阶条件（独立于级数引擎的解析式；脚本用级数引擎交叉验证）
#    C0: Σb = 1
#    C1: Σb·α = 1/2
#    C2: Σb·(ρ + γ) = 1/2           （ρ_i = Σ_j a_ij）
#    C3: Σb·α² = 1/3
#    C4: Σb·α·ρ = 1/3
#    C5: Σb·ρ² = 1/3
#    C6: γ·Σb·α = 1/6
#    C7（依赖 C1/C6，不独立）: γ·Σb·(ρ+γ) = 1/6
# ------------------------------------------------------------------------------


def order_conditions(coef: dict) -> dict:
    b = coef["b"]
    al = coef["alpha"]
    rho = [sum(coef["a"][i]) for i in range(len(b))]
    g = coef["gamma"]
    return {
        "C0": sum(b) - F(1),
        "C1": sum(b[i] * al[i] for i in range(len(b))) - F(1, 2),
        "C2": sum(b[i] * (rho[i] + g) for i in range(len(b))) - F(1, 2),
        "C3": sum(b[i] * al[i] * al[i] for i in range(len(b))) - F(1, 3),
        "C4": sum(b[i] * al[i] * rho[i] for i in range(len(b))) - F(1, 3),
        "C5": sum(b[i] * rho[i] * rho[i] for i in range(len(b))) - F(1, 3),
        "C6": g * sum(b[i] * al[i] for i in range(len(b))) - F(1, 6),
    }


def l_stability_inner(b, a, g):
    """bᵀ·B⁻¹·e，其中 B = γI + A（B 为下三角 ⇒ 前代可解）。

    稳定性函数：R(z) = 1 + z·bᵀ(I − zB)⁻¹·e ⇒ lim_{z→∞} R(z) = 1 − bᵀB⁻¹e
    ⇒ **L-稳定 ⇔ bᵀB⁻¹e = 1**。
    """
    s = len(b)
    x = [g * 0] * s
    for i in range(s):
        acc = g * 0
        for j in range(i):
            acc = acc + a[i][j] * x[j]
        # 右端是**单位向量 e** ⇒ 每一行的右端都是 1
        x[i] = (1 - acc) / g
    return sum(b[i] * x[i] for i in range(s))


def l_stability_residual(coef: dict) -> F:
    """R(∞) 的残差（= 1 − bᵀB⁻¹e；L-稳定 ⇒ 0）"""
    b = coef["b"]
    g = coef["gamma"]
    a = coef["a"]
    return F(1) - l_stability_inner(b, a, g)


# ------------------------------------------------------------------------------
# 5. 数值求解（初值 + Gauss-Newton 最小范数步）
#    未知量：b1, b2（b3 = 1 − b1 − b2）, α2, α3, a21, a31, a32, γ
#    ⚠ **历史遗留**：`S` / `pack` / `residuals` 这条 3 级数值求解路径**没有任何
#    调用点**（现行系数由下方 `solve_coefficients()` 的**闭式解**给出，s = 2）
#    ⇒ 留档仅为可追溯，**不得**据此判断本格式的级数（那是 2 级）。
#    归一化：α1 = 0（第 1 级取在步首）
#    残差：C1, C2, C3, C4, C5, C6, L-稳定
# ------------------------------------------------------------------------------

S = 3


def pack(theta: np.ndarray) -> dict:
    b1, b2, al1, al2, al3, a21, a31, a32, g = [float(v) for v in theta]
    return {
        "b": [b1, b2, 1.0 - b1 - b2],
        "alpha": [al1, al2, al3],
        "a": [[0.0, 0.0, 0.0], [a21, 0.0, 0.0], [a31, a32, 0.0]],
        "gamma": g,
    }


def residuals(theta: np.ndarray) -> np.ndarray:
    coef = pack(theta)
    b, al, a, g = coef["b"], coef["alpha"], coef["a"], coef["gamma"]
    rho = [sum(a[i]) for i in range(S)]
    res = [
        sum(b[i] * al[i] for i in range(S)) - 0.5,
        sum(b[i] * (rho[i] + g) for i in range(S)) - 0.5,
        sum(b[i] * al[i] * al[i] for i in range(S)) - 1.0 / 3.0,
        sum(b[i] * al[i] * rho[i] for i in range(S)) - 1.0 / 3.0,
        sum(b[i] * rho[i] * rho[i] for i in range(S)) - 1.0 / 3.0,
        g * sum(b[i] * al[i] for i in range(S)) - 1.0 / 6.0,
        1.0 - l_stability_inner(b, a, g) / g,
    ]
    return np.array(res, dtype=float)


def solve_coefficients() -> dict:
    """**闭式解**（不数值求解 ⇒ 无「解不出来」的风险）。

    阶条件（s = 2，ρ₁ = 0 ⇒ a₁₁ = 0，α₁ = α₂ = 1/2，b₁ = b₂ = 1/2）：
        C0: b₁ + b₂ = 1                                   （满足）
        C1: b₁α₁ + b₂α₂ = 1/2                             （满足）
        C2: b₁γ + b₂(ρ₂ + γ) = 1/2   ⇒  γ + b₂ρ₂ = 1/2
    L-稳定（R(∞) = 1 − bᵀB⁻¹e = 0，B = γI + A）：
        bᵀB⁻¹e = b₁/γ − b₂ρ₂/γ² = 1     ⇒  γ² − γ + b₂ρ₂ = 0
    两式联立：  γ + b₂ρ₂ = 1/2  与  γ² − γ + b₂ρ₂ = 0
        ⇒ γ² − 2γ + 1/2 = 0  ⇒  γ = 1 − 1/√2（取 < 1 的根）
        ⇒ b₂ρ₂ = 1/2 − γ = 1/√2 − 1/2   ⇒  ρ₂ = √2 − 1（b₂ = 1/2）
    """
    from decimal import Decimal, getcontext

    getcontext().prec = 50
    two = Decimal(2)
    sqrt2 = two.sqrt()
    gamma = Decimal(1) - Decimal(1) / sqrt2
    rho2 = sqrt2 - Decimal(1)

    def f(d: Decimal) -> float:
        return float(d)

    return {
        "b": [0.5, 0.5],
        "alpha": [0.5, 0.5],
        "a": [[0.0, 0.0], [f(rho2), 0.0]],
        "gamma": f(gamma),
    }


# ------------------------------------------------------------------------------
# 6. 审计：用精确有理数级数引擎复核阶条件
# ------------------------------------------------------------------------------


def to_rational(coef: dict, limit_den: int = 0) -> dict:
    """把浮点解转成有理数。
    limit_den > 0 ⇒ 用 limit_denominator 找「小分母」的有理数（若存在精确有理解，
    转换后残差应**恰为 0**）；limit_den = 0 ⇒ 用 Decimal 高精度字符串转换。
    """
    from decimal import Decimal, getcontext

    getcontext().prec = 60

    def q(x: float) -> F:
        if limit_den > 0:
            return F(float(x)).limit_denominator(limit_den)
        return F(Decimal(repr(float(x))))

    return {
        "b": [q(v) for v in coef["b"]],
        "alpha": [q(v) for v in coef["alpha"]],
        "a": [[q(v) for v in row] for row in coef["a"]],
        "gamma": q(coef["gamma"]),
    }


def audit(coef: dict) -> list:
    """逐项审计：返回 (名称, 残差, 判据) 列表；残差为精确有理数。

    判据：
      * "zero"    —— 必须为 0（h¹/h² 缺陷系数 ⇒ 阶 ≥ 2；L-稳定残差 ⇒ R(∞) = 0）
      * "nonzero" —— 必须**非** 0（h³ 缺陷系数 ⇒ 阶**恰为** 2，不是 3 阶）
    """
    rows = []
    conds = order_conditions(coef)
    # C0/C1/C2 是**二阶**条件（必须为 0）；C3..C6 是**三阶**条件（本格式声明二阶
    # ⇒ 它们必须**非** 0 ⇒ 证明「阶恰为 2，不是 3」）
    for key in ("C0", "C1", "C2"):
        rows.append((key, conds[key], "zero"))
    for key in ("C3", "C4", "C5", "C6"):
        rows.append((key, conds[key], "nonzero"))
    rows.append(("L-stable (R_inf=0)", l_stability_residual(coef), "zero"))
    probs = problem_set(F(1, 2), F(1))
    for prob in probs:
        d = defect_coeffs(coef, prob, 3)
        rows.append((f"defect[{prob['name']}] h1", d[0], "zero"))
        rows.append((f"defect[{prob['name']}] h2", d[1], "zero"))
        rows.append((f"defect[{prob['name']}] h3", d[2], "h3"))
    return rows


# ------------------------------------------------------------------------------
# 7. 输出
# ------------------------------------------------------------------------------

HEADER = """/*==============================================================================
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
"""


def fmt(x: float) -> str:
    """17 位有效数字 ⇒ 双精度往返精确"""
    return repr(float(x))


def emit(coef: dict, path: str) -> None:
    b = coef["b"]
    al = coef["alpha"]
    a = coef["a"]
    g = coef["gamma"]
    stages = len(b)
    lines = [HEADER]
    lines.append("namespace xm {")
    lines.append("namespace numeric {")
    lines.append("namespace arkimex {")
    lines.append("")
    lines.append(f"/// ARK/IMEX 级数（s = {stages}；隐式部分 = 步首 Jacobian 线性化）")
    lines.append(f"constexpr int32_t kStageCount = {stages};")
    lines.append("")
    lines.append("/// γ：(I − h·γ·J) 的系数（L-稳定的来源；γ = 1 − 1/√2）")
    lines.append(f"constexpr double kGamma = {fmt(g)};")
    lines.append("")
    lines.append("/// α_i：第 i 级的时刻偏移（h 的倍数）")
    lines.append("constexpr double kAlpha[kStageCount] = {")
    for i in range(stages):
        lines.append(f"    {fmt(al[i])},  // α{i + 1}")
    lines.append("};")
    lines.append("")
    lines.append("/// b_i：增量权")
    lines.append("constexpr double kWeight[kStageCount] = {")
    for i in range(stages):
        lines.append(f"    {fmt(b[i])},  // b{i + 1}")
    lines.append("};")
    lines.append("")
    lines.append("/// a_ij：级点耦合系数（严格下三角 ⇒ 顺序推进，无需 Newton）")
    lines.append("constexpr double kCouple[kStageCount][kStageCount] = {")
    for i in range(stages):
        row = ", ".join(fmt(a[i][j]) for j in range(stages))
        lines.append(f"    {{ {row} }},  // 第 {i + 1} 级")
    lines.append("};")
    lines.append("")
    lines.append("} /* namespace arkimex */")
    lines.append("} /* namespace numeric */")
    lines.append("} /* namespace xm */")
    lines.append("")
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines))


def order_probe(coef: dict) -> None:
    """**收敛阶实测**（探针）：用与 C++ 路径**同一份系数表**实现方案，
    在多个问题 × 多个步长序列上测全局误差的收敛阶 p。

    ⚠ 本探针是**独立实现**（Python + numpy）：它验证的是**方法的阶**，
    与 C++ 实现是否落地无关；C++ 路径落地后必须由 `tests/Unit/Numeric/`
    的阶数检验**独立复测**（C++ 侧才是交付口径）。
    """
    import math

    b = coef["b"]
    al = coef["alpha"]
    a = coef["a"]
    g = coef["gamma"]
    s = len(b)

    def jac_central(f, t, y):
        n = len(y)
        j = np.zeros((n, n))
        for i in range(n):
            d = math.sqrt(2.220446049250313e-16) * max(abs(y[i]), 1.0)
            yp = list(y)
            ym = list(y)
            yp[i] += d
            ym[i] -= d
            fp = np.array(f(t, yp))
            fm = np.array(f(t, ym))
            j[:, i] = (fp - fm) / (2.0 * d)
        return j

    def step(f, t, y, h):
        n = len(y)
        j = jac_central(f, t, y)
        mat = np.eye(n) - (h * g) * j
        ks = []
        for i in range(s):
            zeta = np.zeros(n)
            for jj in range(i):
                zeta = zeta + a[i][jj] * ks[jj]
            ys = [y[q] + h * zeta[q] for q in range(n)]
            rhs = np.array(f(t + al[i] * h, ys))
            ks.append(np.linalg.solve(mat, rhs))
        out = list(y)
        for i in range(s):
            for q in range(n):
                out[q] += h * b[i] * ks[i][q]
        return out

    def integrate(f, t0, tend, y0, h):
        steps = int(round((tend - t0) / h))
        y = list(y0)
        t = t0
        for _ in range(steps):
            y = step(f, t, y, h)
            t += h
        return y

    def f_neg_exp(t, y):
        return [-y[0]]

    def f_square(t, y):
        return [y[0] * y[0]]

    cases = [
        # 终点必须被步长整除（否则比较的是「不同终点」的解 ⇒ 假误差）
        ("y'=-y (解 e^-t, T=2)", f_neg_exp, 0.0, 2.0, [1.0], lambda y: math.exp(-2.0),
         [[0.4, 0.2, 0.1], [0.2, 0.1, 0.05]]),
        ("y'=y^2 (解 1/(1-t), T=0.4)", f_square, 0.0, 0.4, [1.0], lambda y: 1.0 / (1.0 - 0.4),
         [[0.2, 0.1, 0.05], [0.1, 0.05, 0.025]]),
    ]
    print("=== 收敛阶实测（探针；与 C++ 路径同一份系数表） ===")
    for name, f, t0, tend, y0, exact, seqs in cases:
        for hs in seqs:
            errs = []
            for h in hs:
                y = integrate(f, t0, tend, y0, h)
                errs.append(abs(y[0] - exact(y)))
            orders = []
            for i in range(len(errs) - 1):
                if errs[i] > 0.0 and errs[i + 1] > 0.0:
                    orders.append(math.log(errs[i] / errs[i + 1]) / math.log(2.0))
            print(f"  {name}: h = {hs} ⇒ 误差 {['%.3e' % e for e in errs]} ⇒ "
                  f"实测阶 p = {['%.3f' % p for p in orders]}")


def main(argv: list) -> int:
    check_only = "--check" in argv
    do_order = "--order" in argv
    coef = solve_coefficients()
    print("=== ARK/IMEX 系数（闭式解） ===")
    print("  b     =", coef["b"])
    print("  alpha =", coef["alpha"])
    print("  a     =", coef["a"])
    print("  gamma =", coef["gamma"])

    # ── 审计档 1：高精度有理数（Decimal → Fraction）──
    exact = to_rational(coef, limit_den=0)
    rows = audit(exact)
    print("=== 逐项审计（高精度有理数） ===")
    worst_zero = F(0)
    min_nonzero = None
    h3_nonzero = 0
    ok = True
    for name, value, kind in rows:
        print(f"  {name:34s} {value}   [{kind}]")
        if kind == "zero":
            worst_zero = max(worst_zero, abs(value))
        elif kind == "nonzero":
            if value == 0:
                ok = False
            elif min_nonzero is None or abs(value) < min_nonzero:
                min_nonzero = abs(value)
        else:  # "h3"
            if value != 0:
                h3_nonzero += 1
    limit = F(1, 10 ** 8)
    if worst_zero > limit:
        print(f"!! 审计未通过：应为零的最大残差 {worst_zero} > {limit}")
        ok = False
    if h3_nonzero == 0:
        print("!! 审计未通过：h³ 缺陷系数全为零 ⇒ 声明阶（2）与实测阶不符")
        ok = False
    if not ok:
        return 1
    print(f"  审计通过：应为零的残差最大 {worst_zero}（上限 {limit}）；"
          f"三阶条件最小非零残差 {min_nonzero}；h³ 缺陷非零的问题数 {h3_nonzero}"
          f" ⇒ 阶**恰为 2**（不是 3）")

    # ── 审计档 2：以**实际发射的双精度字面量**复核 ──
    dbl = {
        "b": [F(repr(float(v))) for v in coef["b"]],
        "alpha": [F(repr(float(v))) for v in coef["alpha"]],
        "a": [[F(repr(float(v))) for v in row] for row in coef["a"]],
        "gamma": F(repr(float(coef["gamma"]))),
    }
    worst_d = F(0)
    for _, value, kind in audit(dbl):
        if kind == "zero":
            worst_d = max(worst_d, abs(value))
    print(f"=== 双精度字面量档审计：应为零的残差最大 {worst_d}（上限 1e-13） ===")
    if worst_d > F(1, 10 ** 13):
        print("!! 双精度字面量档审计未通过")
        return 1

    if not check_only:
        path = "src/Numeric/Ode/ArkImexCoeffs.inc"
        emit(coef, path)
        print(f"=== 已生成 {path} ===")
    if do_order:
        order_probe(coef)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
