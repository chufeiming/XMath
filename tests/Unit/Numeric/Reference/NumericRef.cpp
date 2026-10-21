/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   NumericRef.cpp
 *  模块:   tests/Unit/Numeric/Reference（L6 七族的 O1 逐点对账）
 *  职责:   MPFR 256 位的独立参照实现（**零 XMath 实现依赖**）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **算法路径与被测不同是本文件存在的全部理由**：逐族对照见 NumericRef.h
 *      的路径表。要点是——若参照只是"把被测的公式再写一遍"，对账全绿却查不出
 *      公式错（L10 组员踩过这个坑：初版参照复刻了被测的代数式 ⇒ 改成字面行
 *      列式才发现真实数学错误）⇒ 本文件每个族都刻意选了另一条路。
 *
 *      **真实绝对误差的口径**：参照值是"正确舍入到 double"⇒ 与被测值之差恒为 0
 *      ⇒ 验不了"自报界是否覆盖误差"。`TrueAbsErr*` 把被测值当**精确 double**
 *      送进 MPFR 作差并**向上舍入**（MPFR_RNDU）⇒ 结果是真误差的上界。
 *
 *      **为什么用定长本地数组**：`mpfr_t` 是数组类型（`__mpfr_struct[1]`）⇒ 不能
 *      放进 `std::vector`（数组不可拷贝赋值）⇒ 本文件用定长的局部 `mpfr_t` 数组
 *      （容量 kMaxRefNodes）⇒ 零动态分配、零异常。
 *------------------------------------------------------------------------------
 *  依赖:   NumericRef.h、MPFR
 *  导出:   xmref 命名空间的全部参照函数
 *  不变量: 参照侧不引用 XMath 的任何实现（零循环依赖）
 *  线程:   immutable（每次调用独立取用的 MPFR 变量）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev2  修四处参照侧实现错误（详见 NumericRef.h 的 rev2 说明）：
 *                   GL 初值公式、Chebyshev–Gauss 权、三次方程的 f、差商分母；
 *                   另加 ln 2 参照。
 *      2026-10-21  rev1  初版（W6-O608：L6 层内 MPFR 参照对账）
 *============================================================================*/
#include "NumericRef.h"

#include <mpfr.h>

#include <cstring>

namespace xmref {
namespace {

/// 参照变量的精度（位）
constexpr int kPrec = kRefPrec;

/// 参照侧一次能持有的节点数上限（定长本地数组的容量）
constexpr int kMaxRefNodes = 64;

/// double → MPFR（double 在 256 位下**精确**可表示）
void SetDouble(mpfr_ptr out, double v)
{
    mpfr_set_d(out, v, MPFR_RNDN);
}

/// MPFR → double（正确舍入）
double ToDouble(mpfr_srcptr v)
{
    return mpfr_get_d(v, MPFR_RNDN);
}

/// |真值 − 被测值| 的真实绝对误差（被测值当**精确的 double** 参与运算）
/// @note 向上舍入到 double（MPFR_RNDU = 向 +∞）⇒ 结果是真误差的上界（不低估）。
///       ⚠ 不能用 mpfr_ceil（那是"取整到整数"，1e-17 会被取成 1）。
double AbsDiffRoundedUp(mpfr_srcptr truth, double got)
{
    mpfr_t g;
    mpfr_t d;
    mpfr_init2(g, kPrec);
    mpfr_init2(d, kPrec);
    mpfr_set_d(g, got, MPFR_RNDN);
    mpfr_sub(d, truth, g, MPFR_RNDN);
    mpfr_abs(d, d, MPFR_RNDN);
    const double out = mpfr_get_d(d, MPFR_RNDU);
    mpfr_clear(g);
    mpfr_clear(d);
    return out;
}

/// Legendre 多项式 P_n(x) 与其导数 P_n'(x)（**前向三项递推**，256 位）
/// @note 这是参照侧的「多项式路径」；被测走的是「三对角矩阵特征值路径」。
void LegendreAt(mpfr_ptr pn, mpfr_ptr dpn, int n, mpfr_srcptr x)
{
    mpfr_t pm1;
    mpfr_t p;
    mpfr_t dpm1;
    mpfr_t dp;
    mpfr_t pnew;
    mpfr_t dpnew;
    mpfr_t aux;
    mpfr_inits2(kPrec, pm1, p, dpm1, dp, pnew, dpnew, aux, nullptr);
    mpfr_set_ui(pm1, 1, MPFR_RNDN);   /* P_0 */
    mpfr_set_ui(dpm1, 0, MPFR_RNDN);  /* P'_0 */
    if (n == 0) {
        mpfr_set(pn, pm1, MPFR_RNDN);
        mpfr_set(dpn, dpm1, MPFR_RNDN);
        mpfr_clears(pm1, p, dpm1, dp, pnew, dpnew, aux, nullptr);
        return;
    }
    mpfr_set(p, x, MPFR_RNDN);    /* P_1 */
    mpfr_set_ui(dp, 1, MPFR_RNDN); /* P'_1 */
    for (int k = 2; k <= n; ++k) {
        const unsigned kk = static_cast<unsigned>(k);
        /* P_k = ((2k−1)·x·P_{k−1} − (k−1)·P_{k−2}) / k */
        mpfr_mul_ui(pnew, p, (2U * kk) - 1U, MPFR_RNDN);
        mpfr_mul(pnew, pnew, x, MPFR_RNDN);
        mpfr_mul_ui(aux, pm1, kk - 1U, MPFR_RNDN);
        mpfr_sub(pnew, pnew, aux, MPFR_RNDN);
        mpfr_div_ui(pnew, pnew, kk, MPFR_RNDN);
        /* P'_k = ((2k−1)·(P_{k−1} + x·P'_{k−1}) − (k−1)·P'_{k−2}) / k
         * ⚠ 中间量必须另开变量：复用 pnew 会把刚算出的 P_k 覆盖掉（曾如此，
         *   递推随即发散 ⇒ 参考值全错）。 */
        mpfr_mul(dpnew, dp, x, MPFR_RNDN);
        mpfr_add(dpnew, dpnew, p, MPFR_RNDN);
        mpfr_mul_ui(dpnew, dpnew, (2U * kk) - 1U, MPFR_RNDN);
        mpfr_mul_ui(aux, dpm1, kk - 1U, MPFR_RNDN);
        mpfr_sub(dpnew, dpnew, aux, MPFR_RNDN);
        mpfr_div_ui(dpnew, dpnew, kk, MPFR_RNDN);
        /* 轮换 */
        mpfr_set(pm1, p, MPFR_RNDN);
        mpfr_set(p, pnew, MPFR_RNDN);
        mpfr_set(dpm1, dp, MPFR_RNDN);
        mpfr_set(dp, dpnew, MPFR_RNDN);
    }
    mpfr_set(pn, p, MPFR_RNDN);
    mpfr_set(dpn, dp, MPFR_RNDN);
    mpfr_clears(pm1, p, dpm1, dp, pnew, dpnew, aux, nullptr);
}

/// Gauss–Legendre 规则的**参照**节点（Newton 路径）
/// @note 牛顿迭代的收敛判据用「步长 < 1e-70」⇒ 远严于 double 的 53 位 ⇒
///       参照节点是 256 位真值的正确舍入。
/// @param[out] nodes 已初始化的 mpfr_t 数组（长度 ≥ n）
void GaussLegendreNodes(int n, mpfr_t* nodes)
{
    mpfr_t pi;
    mpfr_t x;
    mpfr_t p;
    mpfr_t dp;
    mpfr_t step;
    mpfr_t tmp;
    mpfr_t aux;
    mpfr_inits2(kPrec, pi, x, p, dp, step, tmp, aux, nullptr);
    mpfr_const_pi(pi, MPFR_RNDN);
    for (int i = 0; i < n; ++i) {
        /* 初始猜测：Chebyshev 型 cos(π·(j+0.75)/(n+0.5))，j = n−1−i ⇒ 升序
         * ⚠ 必须用 `mpfr_add_d` 加 0.75 / 0.5：早先用「先加 3 再除 4」凑 0.75
         *   ⇒ 实际得到 (j+3)/4，「先加 1 再除 2」凑 0.5 ⇒ 实际得到 (n+1)/2
         *   ⇒ 初值整体错位 ⇒ 牛顿迭代发散（参考值跑到 1e+69）且节点上下颠倒。 */
        const int j = n - 1 - i;
        mpfr_set_ui(tmp, static_cast<unsigned>(j), MPFR_RNDN);
        mpfr_add_d(tmp, tmp, 0.75, MPFR_RNDN);  /* j + 0.75 */
        mpfr_set_ui(aux, static_cast<unsigned>(n), MPFR_RNDN);
        mpfr_add_d(aux, aux, 0.5, MPFR_RNDN);   /* n + 0.5 */
        mpfr_div(tmp, tmp, aux, MPFR_RNDN);
        mpfr_mul(tmp, tmp, pi, MPFR_RNDN);
        mpfr_cos(x, tmp, MPFR_RNDN);
        for (int it = 0; it < 200; ++it) {
            LegendreAt(p, dp, n, x);
            mpfr_div(step, p, dp, MPFR_RNDN);
            mpfr_sub(x, x, step, MPFR_RNDN);
            mpfr_abs(tmp, step, MPFR_RNDN);
            if (mpfr_sgn(tmp) == 0) {
                break;
            }
            if (mpfr_get_d(tmp, MPFR_RNDU) < 1.0e-70) {
                break;  /* 步长已远小于 2^{−(kPrec−16)} ⇒ 收敛 */
            }
        }
        mpfr_set(nodes[i], x, MPFR_RNDN);
    }
    mpfr_clears(pi, x, p, dp, step, tmp, aux, nullptr);
}

/// Gauss 规则的参照权（闭式 w = 2/((1−x²)·P_n'(x)²)）
void GaussLegendreWeight(mpfr_ptr wout, int n, mpfr_srcptr node)
{
    mpfr_t p;
    mpfr_t dp;
    mpfr_t t;
    mpfr_inits2(kPrec, p, dp, t, nullptr);
    LegendreAt(p, dp, n, node);
    mpfr_mul(t, node, node, MPFR_RNDN);
    mpfr_ui_sub(t, 1, t, MPFR_RNDN);
    mpfr_mul(t, t, dp, MPFR_RNDN);
    mpfr_mul(t, t, dp, MPFR_RNDN);
    mpfr_ui_div(wout, 2, t, MPFR_RNDN);
    mpfr_clears(p, dp, t, nullptr);
}

/// Newton 差商的**原地**算法（单数组，产出 Newton 形式系数 c_0…c_{n−1}）
/// @param[in,out] c 已初始化的 mpfr_t 数组（长度 ≥ n；初值 = 数据 y_i）
/// @note 原地法：k 轮后 c[k] = f[x_0..x_k]（k 阶差商）⇒ 即 Newton 系数。
void NewtonCoefficients(int n, const double* xs, mpfr_t* c)
{
    mpfr_t num;
    mpfr_t den;
    mpfr_t q;
    mpfr_inits2(kPrec, num, den, q, nullptr);
    for (int k = 1; k < n; ++k) {
        for (int i = n - 1; i >= k; --i) {
            mpfr_sub(num, c[i], c[i - 1], MPFR_RNDN);
            /* 分母在 MPFR 里作差：double 相减会引入 1 ulp 的误差，
             * 使「精确插值」的参照值带上额外噪声。 */
            mpfr_set_d(den, xs[i], MPFR_RNDN);
            mpfr_sub_d(den, den, xs[i - k], MPFR_RNDN);
            mpfr_div(q, num, den, MPFR_RNDN);
            mpfr_set(c[i], q, MPFR_RNDN);
        }
    }
    mpfr_clears(num, den, q, nullptr);
}

/// Newton 形式求值 p(x) = Σ_k c_k·Π_{j<k}(x − x_j)
double NewtonEval(int n, const double* xs, mpfr_t* c, double x)
{
    mpfr_t xv;
    mpfr_t prod;
    mpfr_t acc;
    mpfr_t term;
    mpfr_t q;
    mpfr_inits2(kPrec, xv, prod, acc, term, q, nullptr);
    mpfr_set_d(xv, x, MPFR_RNDN);
    mpfr_set_ui(acc, 0, MPFR_RNDN);
    for (int k = 0; k < n; ++k) {
        mpfr_set_ui(prod, 1, MPFR_RNDN);
        for (int j = 0; j < k; ++j) {
            mpfr_sub_d(q, xv, xs[j], MPFR_RNDN);
            mpfr_mul(prod, prod, q, MPFR_RNDN);
        }
        mpfr_mul(term, prod, c[k], MPFR_RNDN);
        mpfr_add(acc, acc, term, MPFR_RNDN);
    }
    const double out = ToDouble(acc);
    mpfr_clears(xv, prod, acc, term, q, nullptr);
    return out;
}

/// x³ − 2x − 5 的根（MPFR 牛顿 + 二分保护），写到 out
/// @note **被求的函数是 f(x) = x³ − 2x − 5**：早先把「2x」误算成「2x³」
///   （`mpfr_mul_ui(f, f, 2U)` 用在了已经乘过 x 的量上）⇒ 牛顿迭代收敛到
///   别的点（参考值 2.5，而真根是 2.0945514815423265）。
/// @note 牛顿步出区间时退回二分 ⇒ 区间 [lo, hi] 始终夹住根 ⇒ 不会跑到别的根上。
void CubicRootInto(mpfr_ptr out)
{
    mpfr_t x;
    mpfr_t lo;
    mpfr_t hi;
    mpfr_t f;
    mpfr_t df;
    mpfr_t step;
    mpfr_t mid;
    mpfr_inits2(kPrec, x, lo, hi, f, df, step, mid, nullptr);
    mpfr_set_d(lo, 2.0, MPFR_RNDN);  /* f(2) = −1 < 0 */
    mpfr_set_d(hi, 3.0, MPFR_RNDN);  /* f(3) = 16 > 0 */
    mpfr_set_d(x, 2.5, MPFR_RNDN);
    for (int it = 0; it < 200; ++it) {
        /* f(x) = x³ − 2x − 5 */
        mpfr_mul(f, x, x, MPFR_RNDN);
        mpfr_mul(f, f, x, MPFR_RNDN);        /* x³ */
        mpfr_mul_ui(mid, x, 2U, MPFR_RNDN);  /* 2x */
        mpfr_sub(f, f, mid, MPFR_RNDN);      /* x³ − 2x */
        mpfr_sub_ui(f, f, 5, MPFR_RNDN);     /* x³ − 2x − 5 */
        /* f'(x) = 3x² − 2 */
        mpfr_mul(df, x, x, MPFR_RNDN);
        mpfr_mul_ui(df, df, 3U, MPFR_RNDN);
        mpfr_sub_ui(df, df, 2, MPFR_RNDN);
        /* 区间更新（用当前点的符号；f 在 [2,3] 上单调增） */
        if (mpfr_sgn(f) < 0) {
            mpfr_set(lo, x, MPFR_RNDN);
        } else {
            mpfr_set(hi, x, MPFR_RNDN);
        }
        mpfr_sub(mid, hi, lo, MPFR_RNDN);
        if (mpfr_get_d(mid, MPFR_RNDU) < 1.0e-40) {
            break;  /* 区间已收得比 1e-40 窄 ⇒ 根已定位到远高于 double 的精度 */
        }
        /* 牛顿步；出区间则退回二分 */
        mpfr_div(step, f, df, MPFR_RNDN);
        mpfr_sub(mid, x, step, MPFR_RNDN);
        if ((mpfr_cmp(mid, lo) > 0) && (mpfr_cmp(mid, hi) < 0)) {
            mpfr_set(x, mid, MPFR_RNDN);
        } else {
            mpfr_add(mid, lo, hi, MPFR_RNDN);
            mpfr_div_ui(mid, mid, 2U, MPFR_RNDN);
            mpfr_set(x, mid, MPFR_RNDN);
        }
    }
    mpfr_set(out, x, MPFR_RNDN);
    mpfr_clears(x, lo, hi, f, df, step, mid, nullptr);
}

/// 单调序键（把 double 的位型映射到单调的整数序）
int64_t OrderedKey(double v)
{
    int64_t bits = 0;
    std::memcpy(&bits, &v, sizeof(bits));
    /* 负数段映射到正数段之上：key(−x) = INT64_MIN − bits ⇒ 序单调且
     * key(−0.0) = key(+0.0) = 0 */
    return (bits < 0) ? (static_cast<int64_t>(INT64_MIN) - bits) : bits;
}

/// Newton 差商插值多项式在 x 处的**导数**（写入 out）
/// @note p(t) = Σ_k c_k·P_k(t)，P_k(t) = Π_{j<k}(t − x_j) ⇒
///       p'(t) = Σ_{k≥1} c_k·P_k'(t)，递推 P_k' = P_{k−1} + (t − x_{k−1})·P_{k−1}'
/// @note 这是**差商路径**的导数（与被测的「Chebyshev 谱拟合求导」异路）：
///       参照用差商表的解析求导，被测用 Chebyshev 基下的系数映射 + Clenshaw。
void NewtonInterpDerivInto(const double* xs, const double* ys, int n, double x, mpfr_ptr out)
{
    mpfr_t c[kMaxRefNodes];
    for (int i = 0; i < n; ++i) {
        mpfr_init2(c[i], kPrec);
        SetDouble(c[i], ys[i]);
    }
    NewtonCoefficients(n, xs, c);
    mpfr_t xv;
    mpfr_t p;
    mpfr_t dp;
    mpfr_t acc;
    mpfr_t t;
    mpfr_t q;
    mpfr_inits2(kPrec, xv, p, dp, acc, t, q, nullptr);
    SetDouble(xv, x);
    mpfr_set_ui(p, 1, MPFR_RNDN);   /* P_0 = 1 */
    mpfr_set_ui(dp, 0, MPFR_RNDN);  /* P'_0 = 0 */
    mpfr_set_ui(acc, 0, MPFR_RNDN);
    for (int k = 1; k < n; ++k) {
        mpfr_sub_d(q, xv, xs[k - 1], MPFR_RNDN);  /* t − x_{k−1} */
        mpfr_mul(t, q, p, MPFR_RNDN);            /* P_k */
        mpfr_mul(dp, q, dp, MPFR_RNDN);          /* (t − x_{k−1})·P'_{k−1} */
        mpfr_add(dp, dp, p, MPFR_RNDN);         /* P'_k */
        mpfr_set(p, t, MPFR_RNDN);
        mpfr_mul(t, c[k], dp, MPFR_RNDN);        /* c_k·P'_k */
        mpfr_add(acc, acc, t, MPFR_RNDN);
    }
    mpfr_set(out, acc, MPFR_RNDN);
    mpfr_clears(xv, p, dp, acc, t, q, nullptr);
    for (int i = 0; i < n; ++i) {
        mpfr_clear(c[i]);
    }
}

} /* namespace */

void GaussLegendreRef(int n, double* x, double* w)
{
    if ((n < 1) || (n > kMaxRefNodes) || (x == nullptr) || (w == nullptr)) {
        return;
    }
    mpfr_t nodes[kMaxRefNodes];
    for (int i = 0; i < n; ++i) {
        mpfr_init2(nodes[i], kPrec);
    }
    GaussLegendreNodes(n, nodes);
    mpfr_t wv;
    mpfr_inits2(kPrec, wv, nullptr);
    for (int i = 0; i < n; ++i) {
        x[i] = ToDouble(nodes[i]);
        GaussLegendreWeight(wv, n, nodes[i]);
        w[i] = ToDouble(wv);
    }
    mpfr_clears(wv, nullptr);
    for (int i = 0; i < n; ++i) {
        mpfr_clear(nodes[i]);
    }
}

double ExpIntegralRef(double a, double b)
{
    mpfr_t ea;
    mpfr_t eb;
    mpfr_t r;
    mpfr_inits2(kPrec, ea, eb, r, nullptr);
    SetDouble(ea, a);
    SetDouble(eb, b);
    mpfr_exp(ea, ea, MPFR_RNDN);
    mpfr_exp(eb, eb, MPFR_RNDN);
    mpfr_sub(r, eb, ea, MPFR_RNDN);
    const double out = ToDouble(r);
    mpfr_clears(ea, eb, r, nullptr);
    return out;
}

double SqrtIntegralRef()
{
    mpfr_t two;
    mpfr_t three;
    mpfr_t r;
    mpfr_inits2(kPrec, two, three, r, nullptr);
    mpfr_set_ui(two, 2, MPFR_RNDN);
    mpfr_set_ui(three, 3, MPFR_RNDN);
    mpfr_div(r, two, three, MPFR_RNDN);
    const double out = ToDouble(r);
    mpfr_clears(two, three, r, nullptr);
    return out;
}

double SinIntegralRef(double a, double b)
{
    mpfr_t ca;
    mpfr_t cb;
    mpfr_t r;
    mpfr_inits2(kPrec, ca, cb, r, nullptr);
    SetDouble(ca, a);
    SetDouble(cb, b);
    mpfr_cos(ca, ca, MPFR_RNDN);
    mpfr_cos(cb, cb, MPFR_RNDN);
    mpfr_sub(r, ca, cb, MPFR_RNDN);
    const double out = ToDouble(r);
    mpfr_clears(ca, cb, r, nullptr);
    return out;
}

double TailIntegralRef()
{
    mpfr_t one;
    mpfr_inits2(kPrec, one, nullptr);
    mpfr_set_ui(one, 1, MPFR_RNDN);
    const double out = ToDouble(one);
    mpfr_clears(one, nullptr);
    return out;
}

double NewtonInterpDerivRef(const double* xs, const double* ys, int n, double x)
{
    if ((xs == nullptr) || (ys == nullptr) || (n < 1) || (n > kMaxRefNodes)) {
        return 0.0;
    }
    mpfr_t d;
    mpfr_init2(d, kPrec);
    NewtonInterpDerivInto(xs, ys, n, x, d);
    const double out = ToDouble(d);
    mpfr_clear(d);
    return out;
}

double NewtonInterpDerivTrueAbsErr(const double* xs, const double* ys, int n, double x, double got)
{
    if ((xs == nullptr) || (ys == nullptr) || (n < 1) || (n > kMaxRefNodes)) {
        return 0.0;
    }
    mpfr_t d;
    mpfr_init2(d, kPrec);
    NewtonInterpDerivInto(xs, ys, n, x, d);
    const double out = AbsDiffRoundedUp(d, got);
    mpfr_clear(d);
    return out;
}

double NewtonInterpRef(const double* xs, const double* ys, int n, double x)
{
    if ((xs == nullptr) || (ys == nullptr) || (n < 1) || (n > kMaxRefNodes)) {
        return 0.0;
    }
    mpfr_t c[kMaxRefNodes];
    for (int i = 0; i < n; ++i) {
        mpfr_init2(c[i], kPrec);
        SetDouble(c[i], ys[i]);
    }
    NewtonCoefficients(n, xs, c);
    const double out = NewtonEval(n, xs, c, x);
    for (int i = 0; i < n; ++i) {
        mpfr_clear(c[i]);
    }
    return out;
}

double CubicRootRef()
{
    mpfr_t root;
    mpfr_inits2(kPrec, root, nullptr);
    CubicRootInto(root);
    const double out = ToDouble(root);
    mpfr_clears(root, nullptr);
    return out;
}

double SinDerivRef(double x)
{
    mpfr_t v;
    mpfr_inits2(kPrec, v, nullptr);
    SetDouble(v, x);
    mpfr_cos(v, v, MPFR_RNDN);
    const double out = ToDouble(v);
    mpfr_clears(v, nullptr);
    return out;
}

double SinSecondDerivRef(double x)
{
    mpfr_t v;
    mpfr_inits2(kPrec, v, nullptr);
    SetDouble(v, x);
    mpfr_sin(v, v, MPFR_RNDN);
    mpfr_neg(v, v, MPFR_RNDN);
    const double out = ToDouble(v);
    mpfr_clears(v, nullptr);
    return out;
}

double Zeta2Ref()
{
    mpfr_t z;
    mpfr_inits2(kPrec, z, nullptr);
    mpfr_set_ui(z, 2, MPFR_RNDN);
    mpfr_zeta(z, z, MPFR_RNDN);
    const double out = ToDouble(z);
    mpfr_clears(z, nullptr);
    return out;
}

double Log2Ref()
{
    mpfr_t v;
    mpfr_inits2(kPrec, v, nullptr);
    mpfr_const_log2(v, MPFR_RNDN);
    const double out = ToDouble(v);
    mpfr_clears(v, nullptr);
    return out;
}

double ExpDecayRef(double t)
{
    mpfr_t v;
    mpfr_inits2(kPrec, v, nullptr);
    SetDouble(v, t);
    mpfr_neg(v, v, MPFR_RNDN);
    mpfr_exp(v, v, MPFR_RNDN);
    const double out = ToDouble(v);
    mpfr_clears(v, nullptr);
    return out;
}

void ChebyshevGaussRef(int n, double* x, double* w)
{
    if ((n < 1) || (x == nullptr) || (w == nullptr)) {
        return;
    }
    mpfr_t pi;
    mpfr_t v;
    mpfr_t twoN;
    mpfr_t nVal;
    mpfr_inits2(kPrec, pi, v, twoN, nVal, nullptr);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_set_ui(twoN, static_cast<unsigned>(n), MPFR_RNDN);
    mpfr_mul_ui(twoN, twoN, 2U, MPFR_RNDN);
    mpfr_set_ui(nVal, static_cast<unsigned>(n), MPFR_RNDN);
    for (int i = 0; i < n; ++i) {
        /* 升序：k = n − i ⇒ x_i = cos((2k−1)π/(2n)) */
        const int k = n - i;
        mpfr_mul_ui(v, pi, static_cast<unsigned>(2 * k - 1), MPFR_RNDN);
        mpfr_div(v, v, twoN, MPFR_RNDN);
        mpfr_cos(v, v, MPFR_RNDN);
        x[i] = ToDouble(v);
        mpfr_div(v, pi, nVal, MPFR_RNDN);  /* 权：π/n（等权；⚠ 不是 π/(2n)） */
        w[i] = ToDouble(v);
    }
    mpfr_clears(pi, v, twoN, nVal, nullptr);
}

void ChebyshevLobattoRef(int n, double* x)
{
    if ((n < 2) || (x == nullptr)) {
        return;
    }
    mpfr_t pi;
    mpfr_t v;
    mpfr_t nm1;
    mpfr_inits2(kPrec, pi, v, nm1, nullptr);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_set_ui(nm1, static_cast<unsigned>(n - 1), MPFR_RNDN);
    for (int i = 0; i < n; ++i) {
        /* 升序：k = n−1−i ⇒ x_i = cos(kπ/(n−1)) */
        mpfr_mul_ui(v, pi, static_cast<unsigned>(n - 1 - i), MPFR_RNDN);
        mpfr_div(v, v, nm1, MPFR_RNDN);
        mpfr_cos(v, v, MPFR_RNDN);
        x[i] = ToDouble(v);
    }
    mpfr_clears(pi, v, nm1, nullptr);
}

int64_t UlpDistance(double a, double b)
{
    const int64_t ka = OrderedKey(a);
    const int64_t kb = OrderedKey(b);
    return (ka >= kb) ? (ka - kb) : (kb - ka);
}

double GaussRuleTrueAbsErr(int n, int index, double got, bool isWeight)
{
    if ((n < 1) || (n > kMaxRefNodes) || (index < 0) || (index >= n)) {
        return 0.0;
    }
    mpfr_t nodes[kMaxRefNodes];
    for (int i = 0; i < n; ++i) {
        mpfr_init2(nodes[i], kPrec);
    }
    GaussLegendreNodes(n, nodes);
    mpfr_t wv;
    mpfr_inits2(kPrec, wv, nullptr);
    mpfr_srcptr truth = nodes[index];
    if (isWeight) {
        GaussLegendreWeight(wv, n, nodes[index]);
        truth = wv;
    }
    const double out = AbsDiffRoundedUp(truth, got);
    mpfr_clears(wv, nullptr);
    for (int i = 0; i < n; ++i) {
        mpfr_clear(nodes[i]);
    }
    return out;
}

double ChebGaussTrueAbsErr(int n, int index, double got, bool isWeight)
{
    if ((n < 1) || (index < 0) || (index >= n)) {
        return 0.0;
    }
    mpfr_t pi;
    mpfr_t v;
    mpfr_t twoN;
    mpfr_t nVal;
    mpfr_inits2(kPrec, pi, v, twoN, nVal, nullptr);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_set_ui(twoN, static_cast<unsigned>(n), MPFR_RNDN);
    mpfr_mul_ui(twoN, twoN, 2U, MPFR_RNDN);
    mpfr_set_ui(nVal, static_cast<unsigned>(n), MPFR_RNDN);
    if (isWeight) {
        mpfr_div(v, pi, nVal, MPFR_RNDN);  /* 权：π/n */
    } else {
        const int k = n - index;
        mpfr_mul_ui(v, pi, static_cast<unsigned>(2 * k - 1), MPFR_RNDN);
        mpfr_div(v, v, twoN, MPFR_RNDN);
        mpfr_cos(v, v, MPFR_RNDN);
    }
    const double out = AbsDiffRoundedUp(v, got);
    mpfr_clears(pi, v, twoN, nVal, nullptr);
    return out;
}

double ChebLobattoTrueAbsErr(int n, int index, double got)
{
    if ((n < 2) || (index < 0) || (index >= n)) {
        return 0.0;
    }
    mpfr_t pi;
    mpfr_t v;
    mpfr_t nm1;
    mpfr_inits2(kPrec, pi, v, nm1, nullptr);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_set_ui(nm1, static_cast<unsigned>(n - 1), MPFR_RNDN);
    mpfr_mul_ui(v, pi, static_cast<unsigned>(n - 1 - index), MPFR_RNDN);
    mpfr_div(v, v, nm1, MPFR_RNDN);
    mpfr_cos(v, v, MPFR_RNDN);
    const double out = AbsDiffRoundedUp(v, got);
    mpfr_clears(pi, v, nm1, nullptr);
    return out;
}

double NewtonInterpTrueAbsErr(const double* xs, const double* ys, int n, double x, double got)
{
    if ((xs == nullptr) || (ys == nullptr) || (n < 1) || (n > kMaxRefNodes)) {
        return 0.0;
    }
    mpfr_t c[kMaxRefNodes];
    for (int i = 0; i < n; ++i) {
        mpfr_init2(c[i], kPrec);
        SetDouble(c[i], ys[i]);
    }
    NewtonCoefficients(n, xs, c);
    mpfr_t xv;
    mpfr_t prod;
    mpfr_t acc;
    mpfr_t term;
    mpfr_t q;
    mpfr_inits2(kPrec, xv, prod, acc, term, q, nullptr);
    SetDouble(xv, x);
    mpfr_set_ui(acc, 0, MPFR_RNDN);
    for (int k = 0; k < n; ++k) {
        mpfr_set_ui(prod, 1, MPFR_RNDN);
        for (int j = 0; j < k; ++j) {
            mpfr_sub_d(q, xv, xs[j], MPFR_RNDN);
            mpfr_mul(prod, prod, q, MPFR_RNDN);
        }
        mpfr_mul(term, prod, c[k], MPFR_RNDN);
        mpfr_add(acc, acc, term, MPFR_RNDN);
    }
    const double out = AbsDiffRoundedUp(acc, got);
    mpfr_clears(xv, prod, acc, term, q, nullptr);
    for (int i = 0; i < n; ++i) {
        mpfr_clear(c[i]);
    }
    return out;
}

double CubicRootTrueAbsErr(double got)
{
    mpfr_t root;
    mpfr_inits2(kPrec, root, nullptr);
    CubicRootInto(root);
    const double out = AbsDiffRoundedUp(root, got);
    mpfr_clears(root, nullptr);
    return out;
}

double SinDerivTrueAbsErr(double x, double got)
{
    mpfr_t v;
    mpfr_inits2(kPrec, v, nullptr);
    SetDouble(v, x);
    mpfr_cos(v, v, MPFR_RNDN);
    const double out = AbsDiffRoundedUp(v, got);
    mpfr_clears(v, nullptr);
    return out;
}

double Zeta2TrueAbsErr(double got)
{
    mpfr_t z;
    mpfr_inits2(kPrec, z, nullptr);
    mpfr_set_ui(z, 2, MPFR_RNDN);
    mpfr_zeta(z, z, MPFR_RNDN);
    const double out = AbsDiffRoundedUp(z, got);
    mpfr_clears(z, nullptr);
    return out;
}

double Log2TrueAbsErr(double got)
{
    mpfr_t v;
    mpfr_inits2(kPrec, v, nullptr);
    mpfr_const_log2(v, MPFR_RNDN);
    const double out = AbsDiffRoundedUp(v, got);
    mpfr_clears(v, nullptr);
    return out;
}

double ExpDecayTrueAbsErr(double t, double got)
{
    mpfr_t v;
    mpfr_inits2(kPrec, v, nullptr);
    SetDouble(v, t);
    mpfr_neg(v, v, MPFR_RNDN);
    mpfr_exp(v, v, MPFR_RNDN);
    const double out = AbsDiffRoundedUp(v, got);
    mpfr_clears(v, nullptr);
    return out;
}

} /* namespace xmref */
