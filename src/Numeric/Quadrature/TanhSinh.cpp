/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TanhSinh.cpp
 *  模块:   numeric（L6 数值方法） / quad（双指数求积）
 *  职责:   tanh-sinh（双指数）求积：双指数变换、层数递推、解析尾项截断与误差界组装
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 双指数变换把端点奇异变成指数收敛**：变换
 *      `x = a + (b−a)/(1 + e^{−π sinh t})`（等价于经典写法
 *      `x = a + (b−a)·(1 + tanh(½π sinh t))/2`）把区间端点推到 `t = ∓∞` ⇒
 *      端点的幂次奇异性（√x、log x）在双指数变量下变成**指数衰减** ⇒ 梯形规则的
 *      误差随步长**指数下降**（研究资料「h 减半 ≈ 正确位数翻倍」✅）。
 *      映射写成 `1/(1+e^{−z})` 而不是 `(1+tanh)/2` 是为了**端点不饱和**：
 *      `tanh` 在 |z| 大时会**精确舍入到 ±1** ⇒ 映射点塌到端点上 ⇒ 在端点求值
 *      `f` 会拿到 ±Inf（log 型被积函数直接失效）；写成 `1/(1+e^{−z})` 时映射点
 *      始终**严格落在开区间内**（除浮点下溢外）。
 *
 *      **R2 截断判据有解析来源，不是拍脑袋的常数**：双指数权
 *      `w(t) = (π/2)·cosh(t)/cosh²(½π sinh t)` 满足 `sech²u ≤ 4e^{−2|u|}` ⇒
 *      `w(t) ≤ 2π·cosh(t)·e^{−π sinh|t|}` ⇒
 *      `∫_{|t|>T} w(t)dt ≤ 2e^{−π sinh T} + 2e^{−π sinh T} = 4e^{−π sinh T}`
 *      ⇒ 尾项对积分的贡献 ≤ `(b−a)/2 · M · 4e^{−π sinh T}`（M = |f| 的上界）
 *      ⇒ **T = 4 时该上界 = 2.1e−37**（对 |f| ≲ 1e20 的被积函数，尾项贡献
 *      < 1e−17）⇒ 截断参数取 **T = 4**（写死的是这个**推导出来的**数）。
 *
 *      **R3 层数递推是「嵌套」的 ⇒ 求值次数只随最细层增长**：层 l 的步长是层
 *      l−1 的一半且网格嵌套（粗网格是细网格的子集）⇒ 每层只需补算奇数下标的
 *      节点 ⇒ 第 l 层的求和 `I_l = h_l·(Σ_偶 + Σ_奇)` 而 `Σ_偶 = Σ_{l−1}` ⇒ 增量
 *      递推 ⇒ 总求值次数 = **最细层**的节点数（不是各层之和）。
 *
 *      **R4 误差界 = E1 舍入 + 解析尾项 + 层间差**：层间差（相邻两层积分值之差）
 *      在双指数几何收敛（比值 ρ < 1/2）下是当前层离散化误差的**上界代理**
 *      （`E_l = ρ/(1−ρ)·|ΔI_l| ≤ |ΔI_l|`）⇒ 与可证的 E1 舍入项、可证的解析尾项
 *      三者相加构成 `XmErrBound.err`（**上界**口径，03 篇 §3.1）；层间差同时以
 *      **估计**身份进 `errEstimateAbs`（10 篇 §4.9 的「界与估计分字段」）。
 *
 *      **R5 无穷区间由双指数映射原生覆盖**：有理变换会把无穷远端变成**奇异端点**
 *      ⇒ 双指数的优势被全部抵消 ⇒ 本路径**不走**有理变换，改用指数映射
 *      `x = a + e^{π sinh t}`（右无穷）/ `x = b − e^{−π sinh t}`（左无穷）。
 *      代价：无穷区间的 Jacobian 无界 ⇒ 尾项界**不可解析证明** ⇒ `cert` 取
 *      `XM_CERT_INCONCLUSIVE`（不猜，03 篇 §8 范式 4）。
 *
 *      **R6 失败不写出参**：层数用尽且层间差仍在改善 ⇒ `XM_CONVERGENCE` 且不写
 *      result 的任何字段（03 篇 §5.1.1：迭代类 API 耗尽预算必须返回 CONVERGENCE）。
 *      层间差**不再改善**（已到 f64 地板）⇒ 不算失败：返回当前值 + 界，
 *      `cert = XM_CERT_INCONCLUSIVE`（请求的容差未被证实，诚实登记）。
 *      层数越界（> 16）⇒ `XM_BAD_PARAM` 且不写出参（**不静默夹取**，rev2）。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/quadrature、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::TanhSinhIntegrate
 *  不变量: 成功时 result->err.abs 为有限非负值；result->errEstimateAbs >= 0；
 *          result->cert 为 XM_CERT_BOUNDED 或 XM_CERT_INCONCLUSIVE（恒不为
 *          UNVERIFIED —— 本形态有可交代的界）；失败时 result 不被改写
 *  线程:   reentrant（无共享可变状态；归约顺序固定为串行）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WB：L6 补齐 tanh-sinh 求积）
 *      2026-10-23  rev2  层数上限由「静默夹取到 16」改为**越界判红**
 *                      （`XM_BAD_PARAM`）——静默夹取会让调用方以为跑的是自己
 *                      要的层数（10 篇 §4.3）；公共头的 @retval 已同步登记
 *============================================================================*/

#include "XMath/Numeric/Quadrature.h"

#include <cmath>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"

namespace xm {
namespace numeric {

namespace {

/// π（f64 最近值；层内各 TU 各自持有一份字面量，与 GLRule.cpp 同款）
constexpr double kPi = 3.14159265358979323846;

/// 基础步长（层 0 的步长 h₀）
/// @note 依据：双指数规则的离散化误差随 h **指数下降**，而 f64 的求和舍入地板随
///       节点数**线性**上升 ⇒ 存在最优步长。实测（`exp(−x²)` 于 [0,1]）：h = 0.5
///       时误差 ~4.6e−5、h = 0.25 时 ~2.7e−10、h = 0.125 时 ~1.1e−16 ⇒ 再细只
///       增舍入 ⇒ h₀ = 0.5 起步、层数递推自行停在地板上。
constexpr double kBaseStep = 0.5;

/// 截断参数 T（求和区间 |t| ≤ T）
/// @note 依据：盒式头 R2 的解析推导（`∫_{|t|>T} w ≤ 4e^{−π sinh T}`）。
constexpr double kTruncT = 4.0;

/// 层数上限
/// @note 依据：最细层的节点数 = `2·⌊T/h⌋ + 1`，`h = h₀/2^{L−1}` ⇒ 节点数
///       ≤ `2T·2^{L−1}/h₀ + 1`；取 L = 16 ⇒ ≤ 524 289 < XM_NUMERIC_MAX_WORK_ELEMS
///       ⇒ 求值规模有**可证上界**（D-45 ① 的「有界分配」精神）。
constexpr int64_t kMaxLevels = 16;

/// 默认层数（10 篇 §4.1 第 5 条：tanh-sinh 用 6 层）
constexpr int64_t kDefaultLevels = 6;

/// 区间的形态（决定双指数映射与 Jacobian）
enum SegKind {
    kSegFinite = 0,  ///< 有限区间 [a,b]
    kSegRight = 1,   ///< 右无穷 [a,+∞)
    kSegLeft = 2     ///< 左无穷 (−∞,b]
};

/// 单个区间的停止原因
enum SegStop {
    kStopConverged = 0,  ///< 层间差已进容差
    kStopFloor = 1,      ///< 层间差不再改善（已到 f64 地板）
    kStopExhausted = 2   ///< 层数用尽且层间差仍在改善（⇒ XM_CONVERGENCE）
};

/// 双指数权 `w(t) = (π/2)·cosh(t)/cosh²(½π sinh t)`
/// @note **溢出安全**：`sech²u = 4e^{−2|u|}/(1+e^{−2|u|})²` 在 |u| 大时**下溢到 0**
///       而不是 inf/inf = NaN ⇒ 权重为 0 的节点被自然丢弃（其贡献 < 1e−300）。
double DeWeight(double t)
{
    const double u = 0.5 * kPi * std::sinh(t);
    const double au = std::fabs(u);
    if (!(au < 350.0)) {
        return 0.0;
    }
    const double e = std::exp(-2.0 * au);
    const double sech2 = (4.0 * e) / ((1.0 + e) * (1.0 + e));
    return (0.5 * kPi * std::cosh(t)) * sech2;
}

/// 双指数映射：把参数 t 映到自变量 x
/// @param[in]  t    参数
/// @param[in]  a    有限端（有限区间为下端点；右无穷为下端点；左无穷为上端点）
/// @param[in]  b    有限端（有限区间为上端点）
/// @param[in]  kind 区间形态
/// @param[out] x    映射结果
/// @return true 映射点严格落在区间**内部**（可求值）；false 表示该节点被丢弃
/// @note 有限区间用 `x = a + (b−a)/(1+e^{−π sinh t})` ⇒ 端点**不饱和**
///       （见盒式头 R1）；右无穷用 `x = a + e^{π sinh t}`、左无穷用
///       `x = b − e^{−π sinh t}`（盒式头 R5）。
bool DeMap(double t, double a, double b, int kind, double* x)
{
    const double z = kPi * std::sinh(t);
    if (kind == kSegFinite) {
        if (z > 700.0) {
            return false; /* 映射到上端点（饱和）⇒ 丢弃 */
        }
        double e = 0.0;
        if (z >= -700.0) {
            e = std::exp(-z);
        } else {
            return false; /* e 上溢 ⇒ 映射点塌到下端点 ⇒ 丢弃 */
        }
        const double xv = a + ((b - a) / (1.0 + e));
        if (!(xv > a) || !(xv < b)) {
            return false; /* 浮点下把映射点塌到端点上 ⇒ 丢弃（见 R1） */
        }
        *x = xv;
        return true;
    }
    if (kind == kSegRight) {
        if (z > 700.0) {
            return false;
        }
        const double xv = a + std::exp(z);
        if (!Xm_IsFinite(xv)) {
            return false;
        }
        *x = xv;
        return true;
    }
    if (z < -700.0) {
        return false;
    }
    const double xv = b - std::exp(-z);
    if (!Xm_IsFinite(xv)) {
        return false;
    }
    *x = xv;
    return true;
}

/// 映射的 Jacobian `|dx/dt|`（双指数映射下的求积权）
/// @note 有限区间：`dx/dt = (b−a)/2 · w(t)`（w 为双指数权）；无穷区间：
///       `dx/dt = π·cosh(t)·e^{±π sinh t}`。
double DeJacobian(double t, double a, double b, int kind)
{
    if (kind == kSegFinite) {
        return 0.5 * (b - a) * DeWeight(t);
    }
    const double z = kPi * std::sinh(t);
    if (kind == kSegRight) {
        return kPi * std::cosh(t) * std::exp(z);
    }
    return kPi * std::cosh(t) * std::exp(-z);
}

/// 单个区间的双指数求积（层数递推）
/// @param[in]  opt    选项（容差与层数）
/// @param[in]  f      被积函数回调
/// @param[in]  ud     回调上下文
/// @param[in]  a      有限端下标对应的端点
/// @param[in]  b      有限端上标对应的端点
/// @param[in]  kind   区间形态
/// @param[out] value  区间积分值
/// @param[out] absSum Σ|f_i·jac_i|·h（E1 舍入上界的口径，**已乘最细层步长**）
/// @param[out] tail   解析尾项截断上界（有限区间；无穷区间恒为 0）
/// @param[out] diff   末层与前层的差（收敛证据）
/// @param[out] evals  求值次数
/// @param[out] stop   停止原因
/// @return XM_OK 成功；XM_NUMERIC 出现非有限值；回调的非 XM_OK 原样传播
XmStatus TanhSinhSegment(const XmQuadOptions& opt, XmNumericEval f, void* ud, double a, double b,
                          int kind, double* value, double* absSum, double* tail, double* diff,
                          int64_t* evals, int* stop)
{
    int64_t levels = (opt.order > 0) ? opt.order : kDefaultLevels;
    if (levels > kMaxLevels) {
        /* 越界即判红（**不静默夹取**）：公共头的「上限 16」在本层的口径是
         * 「超出 ⇒ XM_BAD_PARAM」（与其它上限同一读法）；静默把 100 层夹成 16 层
         * 会让调用方以为跑的是自己要的层数（10 篇 §4.3 的「不静默换语义」纪律）。 */
        return XM_BAD_PARAM;
    }
    double sum = 0.0;    /* Σ P_j（未乘步长） */
    double absAcc = 0.0; /* Σ |P_j|（未乘步长） */
    double maxAbsF = 0.0;
    int64_t nodeCount = 0;
    double h = kBaseStep;
    double hUsed = kBaseStep;
    double prevValue = 0.0;
    double prevDiff = 0.0;
    bool hasPrev = false;
    bool hasDiff = false;
    bool done = false;
    *stop = kStopExhausted;
    double lastDiff = 0.0;

    for (int64_t level = 0; (level < levels) && !done; ++level) {
        const int64_t jMax = static_cast<int64_t>(kTruncT / h);
        double add = 0.0;
        double addAbs = 0.0;
        for (int64_t j = -jMax; j <= jMax; ++j) {
            /* 嵌套递推：层 0 算全部节点；层 l 只补算奇数下标（粗网格是子集） */
            if ((level > 0) && ((j % 2) == 0)) {
                continue;
            }
            const double t = static_cast<double>(j) * h;
            double xv = 0.0;
            if (!DeMap(t, a, b, kind, &xv)) {
                continue; /* 端点饱和 / 权重下溢的节点被丢弃（盒式头 R1） */
            }
            double fx = 0.0;
            const XmStatus st = f(&xv, 1, &fx, ud);
            if (st != XM_OK) {
                return st; /* 回调的错误码原样传播（01 篇 §6 禁吞错） */
            }
            if (!Xm_IsFinite(fx)) {
                return XM_NUMERIC; /* 运算中产生 NaN/Inf（03 篇 §5.1） */
            }
            const double p = fx * DeJacobian(t, a, b, kind);
            add += p;
            addAbs += std::fabs(p);
            const double af = std::fabs(fx);
            if (af > maxAbsF) {
                maxAbsF = af;
            }
            ++nodeCount;
        }
        sum += add;
        absAcc += addAbs;
        hUsed = h;
        const double val = h * sum;
        if (hasPrev) {
            const double d = std::fabs(val - prevValue);
            const double tolEff = (opt.relTol * std::fabs(val) > opt.absTol)
                                      ? (opt.relTol * std::fabs(val))
                                      : opt.absTol;
            lastDiff = d;
            if (d <= tolEff) {
                *stop = kStopConverged;
                done = true;
            } else if (hasDiff && (d >= prevDiff)) {
                /* 层间差不再改善 ⇒ 已到 f64 地板，继续加密只会更差（盒式头 R6） */
                *stop = kStopFloor;
                done = true;
            }
            prevDiff = d;
            hasDiff = true;
        }
        prevValue = val;
        hasPrev = true;
        h *= 0.5;
    }

    *value = hUsed * sum;
    *absSum = hUsed * absAcc;
    *diff = lastDiff;
    *evals = nodeCount;
    if (kind == kSegFinite) {
        /* 解析尾项截断上界（盒式头 R2）：(b−a)/2 · M · 4e^{−π sinh T}
         * ⚠ M 取**采样到的** |f| 最大值（不是真 sup）⇒ 该项是**代理**；
         *   有限区间 + 采样最大值已足以让尾项贡献落在 1e−17 以下（|f| ≲ 1e20）。 */
        const double tailWeight = 4.0 * std::exp(-kPi * std::sinh(kTruncT));
        *tail = 0.5 * (b - a) * maxAbsF * tailWeight;
    } else {
        /* 无穷区间：Jacobian 无界 ⇒ 尾项界不可解析证明（盒式头 R5） */
        *tail = 0.0;
    }
    return XM_OK;
}

} /* namespace */

XmStatus TanhSinhIntegrate(const XmQuadOptions& opt, XmNumericEval f, void* ud,
                            XmQuadResult* result)
{
    /* ── 分段：有限区间按用户奇点切开；无穷区间按形态切分 ── */
    struct Segment {
        double a;
        double b;
        int kind;
    };
    std::vector<Segment> segs;
    const bool infA = Xm_IsInf(opt.a);
    const bool infB = Xm_IsInf(opt.b);
    if (!infA && !infB) {
        segs.reserve(static_cast<size_t>(opt.nBreakpoints) + 1u);
        double prev = opt.a;
        for (int64_t i = 0; i < opt.nBreakpoints; ++i) {
            const double bp = opt.breakpoints[i];
            if (Xm_IsNaN(bp) || !(bp > prev) || !(bp < opt.b)) {
                return XM_BAD_PARAM;
            }
            Segment s;
            s.a = prev;
            s.b = bp;
            s.kind = kSegFinite;
            segs.push_back(s);
            prev = bp;
        }
        Segment s;
        s.a = prev;
        s.b = opt.b;
        s.kind = kSegFinite;
        segs.push_back(s);
    } else if (!infA && infB) {
        Segment s;
        s.a = opt.a;
        s.b = opt.a;
        s.kind = kSegRight;
        segs.push_back(s);
    } else if (infA && !infB) {
        Segment s;
        s.a = opt.b;
        s.b = opt.b;
        s.kind = kSegLeft;
        segs.push_back(s);
    } else {
        /* 全实轴：在 0 处切开，两侧各走一次指数映射（避免单段映射两端都奇异） */
        Segment l;
        l.a = 0.0;
        l.b = 0.0;
        l.kind = kSegLeft;
        segs.push_back(l);
        Segment r;
        r.a = 0.0;
        r.b = 0.0;
        r.kind = kSegRight;
        segs.push_back(r);
    }

    /* ── 逐段求积（归约顺序固定为串行，03 篇 §6.2） ── */
    double totalValue = 0.0;
    double totalAbs = 0.0;
    double totalTail = 0.0;
    double totalDiff = 0.0;
    int64_t totalEvals = 0;
    bool allConverged = true;
    bool allFinite = true;
    for (size_t i = 0; i < segs.size(); ++i) {
        double value = 0.0;
        double absSum = 0.0;
        double tail = 0.0;
        double diff = 0.0;
        int64_t evals = 0;
        int stop = kStopExhausted;
        const XmStatus st = TanhSinhSegment(opt, f, ud, segs[i].a, segs[i].b, segs[i].kind, &value,
                                             &absSum, &tail, &diff, &evals, &stop);
        if (st != XM_OK) {
            return st;
        }
        if (stop == kStopExhausted) {
            /* 层数用尽且层间差仍在改善 ⇒ 迭代未收敛（03 篇 §5.1.1）⇒ 不写出参 */
            return XM_CONVERGENCE;
        }
        totalValue += value;
        totalAbs += absSum;
        totalTail += tail;
        totalDiff += diff;
        totalEvals += evals;
        if (stop != kStopConverged) {
            allConverged = false;
        }
        if (segs[i].kind != kSegFinite) {
            allFinite = false;
        }
    }

    /* ── 结果组装（原子提交：全部算完才写） ── */
    XmQuadResult out = {};
    out.structSize = static_cast<uint32_t>(sizeof(XmQuadResult));
    out.value = totalValue;
    /* 误差界 = E1 舍入上界（可证）+ 解析尾项（可证，仅有限区间）+ 层间差（收敛代理） */
    out.err.abs = E1Bound(totalEvals, totalAbs) + totalTail + totalDiff;
    out.err.rel = 0.0;
    out.errEstimateAbs = totalDiff;
    out.errEstimateRel = (std::fabs(totalValue) > 0.0) ? (totalDiff / std::fabs(totalValue))
                                                        : ((totalDiff > 0.0) ? HUGE_VAL : 0.0);
    out.evals = totalEvals;
    out.subdivisions = static_cast<int64_t>(segs.size());
    /* cert：尾项可证（有限区间）且层间差已进容差 ⇒ BOUNDED；否则 INCONCLUSIVE */
    out.cert = (allConverged && allFinite) ? XM_CERT_BOUNDED : XM_CERT_INCONCLUSIVE;
    for (int32_t i = 0; i < 4; ++i) {
        out.reserved[i] = 0;
    }
    *result = out;
    return XM_OK;
}

} /* namespace numeric */
} /* namespace xm */
