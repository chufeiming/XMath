/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SpecialRef.cpp
 *  模块:   tests/Unit/Special/Reference（O1 强 oracle：MPFR 参照实现）
 *  职责:   L7 四族的 MPFR 256 位参照实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **参照侧不引用 XMath 的任何实现**（零循环依赖）⇒ 参照与被测实现之间
 *      没有"共用的错误"可以互相掩盖。
 *
 *      **为什么每个函数都现算而不是查表**：11 篇 §4.16 明写"参考实现不是
 *      '期望值表'：它是被**调用**的 oracle"⇒ 避免 oracle 退化成快照。
 *
 *      **正交多项式**：MPFR 无相应函数（实测头文件无这些符号）⇒ 用 256 位的
 *      前向三项递推做参照；这与被测的 Clenshaw 后向递推是两条独立路径。
 *------------------------------------------------------------------------------
 *  依赖:   tests/Unit/Special/Reference/SpecialRef.h、MPFR（>=200 位）
 *  导出:   xmref::*（见 SpecialRef.h）
 *  不变量: ① 全部返回"正确舍入到 double"的值；② 不引用 XMath 实现
 *  线程:   immutable（MPFR 变量为栈上局部，每次调用独立）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第二批 —— MPFR 参照）
 *      2026-10-26  rev2  **f32 档的二次舍入档参照 + f32 的 ULP 距离**（W-L7MP）：
 *                      新增 `ErfRefF` / `ErfcRefF`（MPFR 256 位**直接**舍入到
 *                      float）与 `UlpDistanceF32`（f32 的 ULP 距离）⇒ erf / erfc
 *                      的 f32 档第一次有**不同源**的逐点参照，且「≤ 1 ulp32」
 *                      这一档可被**机械判定**。
 *============================================================================*/
#include "SpecialRef.h"

#include <mpfr.h>

#include <bit>
#include <cmath>

namespace xmref {

namespace {

/// 参照精度（≥200 位；21 篇 §4.1 的 O1 强 oracle 口径）
constexpr mpfr_prec_t kRefPrec = 256;

/// 把 MPFR 变量转成正确舍入的 double
double ToDouble(mpfr_srcptr v)
{
    return mpfr_get_d(v, MPFR_RNDN);
}

/// 把 MPFR 变量转成正确舍入的 float（**一次**舍入 ⇒ 无双重舍入）
float ToFloat(mpfr_srcptr v)
{
    return mpfr_get_flt(v, MPFR_RNDN);
}

/// 单参 MPFR 函数的统一包装
template <class F>
double Apply1(F fn, double x)
{
    mpfr_t a;
    mpfr_t r;
    mpfr_init2(a, kRefPrec);
    mpfr_init2(r, kRefPrec);
    mpfr_set_d(a, x, MPFR_RNDN);
    fn(r, a, MPFR_RNDN);
    const double out = ToDouble(r);
    mpfr_clear(a);
    mpfr_clear(r);
    return out;
}

/// 双参 MPFR 函数的统一包装
template <class F>
double Apply2(F fn, double x, double y)
{
    mpfr_t a;
    mpfr_t b;
    mpfr_t r;
    mpfr_init2(a, kRefPrec);
    mpfr_init2(b, kRefPrec);
    mpfr_init2(r, kRefPrec);
    mpfr_set_d(a, x, MPFR_RNDN);
    mpfr_set_d(b, y, MPFR_RNDN);
    fn(r, a, b, MPFR_RNDN);
    const double out = ToDouble(r);
    mpfr_clear(a);
    mpfr_clear(b);
    mpfr_clear(r);
    return out;
}

/// |真值 − 被测值| 的真实绝对误差（被测值当作**精确的 double** 参与运算）
/// @note 向上取整 ⇒ 结果是真误差的上界（不低估）。
double AbsDiffRoundedUp(mpfr_srcptr truth, double got)
{
    mpfr_t g;
    mpfr_t d;
    mpfr_init2(g, kRefPrec);
    mpfr_init2(d, kRefPrec);
    mpfr_set_d(g, got, MPFR_RNDN);  // double 在 256 位下**精确**可表示
    mpfr_sub(d, truth, g, MPFR_RNDN);
    mpfr_abs(d, d, MPFR_RNDN);
    /* 向上舍入到 double（MPFR_RNDU = 向 +∞）⇒ 结果是真误差的上界（不低估）。
     * ⚠ 不能用 mpfr_ceil（那是"取整到整数"，1e-17 会被取成 1）。 */
    const double out = mpfr_get_d(d, MPFR_RNDU);
    mpfr_clear(g);
    mpfr_clear(d);
    return out;
}

/// 正则化下不完全 Γ P(a,x) 的 MPFR 值（写进 out）
/// @note mpfr_gamma_inc 给的是**未正则化**的上不完全 gamma ⇒ 在 256 位里做除法
///       与相减 ⇒ 不引入二次舍入。
void GammaIncMpfr(mpfr_ptr out, double a, double x)
{
    mpfr_t aa;
    mpfr_t xx;
    mpfr_t upper;
    mpfr_t gamma;
    mpfr_t q;
    mpfr_inits2(kRefPrec, aa, xx, upper, gamma, q, nullptr);
    mpfr_set_d(aa, a, MPFR_RNDN);
    mpfr_set_d(xx, x, MPFR_RNDN);
    mpfr_gamma_inc(upper, aa, xx, MPFR_RNDN);  /* Γ(a,x) */
    mpfr_gamma(gamma, aa, MPFR_RNDN);          /* Γ(a) */
    mpfr_div(q, upper, gamma, MPFR_RNDN);       /* Q(a,x) */
    mpfr_ui_sub(out, 1, q, MPFR_RNDN);          /* P(a,x) */
    mpfr_clears(aa, xx, upper, gamma, q, nullptr);
}

} /* namespace */

double ExpRef(double x)
{
    return Apply1([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_exp(r, a, rnd); }, x);
}

double LogRef(double x)
{
    return Apply1([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_log(r, a, rnd); }, x);
}

double SinRef(double x)
{
    return Apply1([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_sin(r, a, rnd); }, x);
}

double CosRef(double x)
{
    return Apply1([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_cos(r, a, rnd); }, x);
}

double TanRef(double x)
{
    return Apply1([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_tan(r, a, rnd); }, x);
}

double AsinRef(double x)
{
    return Apply1([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_asin(r, a, rnd); }, x);
}

double AcosRef(double x)
{
    return Apply1([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_acos(r, a, rnd); }, x);
}

double AtanRef(double x)
{
    return Apply1([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_atan(r, a, rnd); }, x);
}

double Atan2Ref(double y, double x)
{
    return Apply2([](mpfr_ptr r, mpfr_srcptr a, mpfr_srcptr b, mpfr_rnd_t rnd) { mpfr_atan2(r, a, b, rnd); },
                  y, x);
}

double SinhRef(double x)
{
    return Apply1([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_sinh(r, a, rnd); }, x);
}

double CoshRef(double x)
{
    return Apply1([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_cosh(r, a, rnd); }, x);
}

double TanhRef(double x)
{
    return Apply1([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_tanh(r, a, rnd); }, x);
}

double PowRef(double x, double y)
{
    return Apply2([](mpfr_ptr r, mpfr_srcptr a, mpfr_srcptr b, mpfr_rnd_t rnd) { mpfr_pow(r, a, b, rnd); },
                  x, y);
}

double GammaRef(double x)
{
    return Apply1([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_gamma(r, a, rnd); }, x);
}

double LGammaRef(double x)
{
    /* ⚠ mpfr_lngamma 在 x < 0 时返回 NaN ⇒ 必须用 mpfr_lgamma（给 log|Γ| 与符号） */
    mpfr_t a;
    mpfr_t r;
    int sign = 1;
    mpfr_init2(a, kRefPrec);
    mpfr_init2(r, kRefPrec);
    mpfr_set_d(a, x, MPFR_RNDN);
    mpfr_lgamma(r, &sign, a, MPFR_RNDN);
    const double out = ToDouble(r);
    mpfr_clear(a);
    mpfr_clear(r);
    return out;
}

double GammaIncRef(double a, double x)
{
    mpfr_t p;
    mpfr_init2(p, kRefPrec);
    GammaIncMpfr(p, a, x);
    const double out = ToDouble(p);
    mpfr_clear(p);
    return out;
}

double ErfRef(double x)
{
    return Apply1([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_erf(r, a, rnd); }, x);
}

double ErfcRef(double x)
{
    return Apply1([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_erfc(r, a, rnd); }, x);
}

/* ── f32 档的参照（直接正确舍入到 float；口径说明见 SpecialRef.h）─────────── */

namespace {

/// 单参 MPFR 函数的 f32 统一包装（输入按 f32 口径设置，输出**一次**舍入到 float）
template <class F>
float Apply1F(F fn, float x)
{
    mpfr_t a;
    mpfr_t r;
    mpfr_init2(a, kRefPrec);
    mpfr_init2(r, kRefPrec);
    mpfr_set_flt(a, x, MPFR_RNDN);  /* float 在 256 位下精确可表示 */
    fn(r, a, MPFR_RNDN);
    const float out = ToFloat(r);
    mpfr_clear(a);
    mpfr_clear(r);
    return out;
}

} /* namespace */

float ExpRefF(float x)
{
    return Apply1F([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_exp(r, a, rnd); }, x);
}

float LogRefF(float x)
{
    return Apply1F([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_log(r, a, rnd); }, x);
}

float SinRefF(float x)
{
    return Apply1F([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_sin(r, a, rnd); }, x);
}

float CosRefF(float x)
{
    return Apply1F([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_cos(r, a, rnd); }, x);
}

float GammaRefF(float x)
{
    return Apply1F([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_gamma(r, a, rnd); }, x);
}

float LGammaRefF(float x)
{
    /* ⚠ 与 LGammaRef 同理：负半轴必须用 mpfr_lgamma（给 log|Γ| 与符号） */
    mpfr_t a;
    mpfr_t r;
    int sign = 1;
    mpfr_init2(a, kRefPrec);
    mpfr_init2(r, kRefPrec);
    mpfr_set_flt(a, x, MPFR_RNDN);
    mpfr_lgamma(r, &sign, a, MPFR_RNDN);
    const float out = ToFloat(r);
    mpfr_clear(a);
    mpfr_clear(r);
    return out;
}

float GammaIncRefF(float a, float x)
{
    mpfr_t ma;
    mpfr_t mx;
    mpfr_t upper;
    mpfr_t gamma;
    mpfr_t q;
    mpfr_t p;
    mpfr_init2(ma, kRefPrec);
    mpfr_init2(mx, kRefPrec);
    mpfr_init2(upper, kRefPrec);
    mpfr_init2(gamma, kRefPrec);
    mpfr_init2(q, kRefPrec);
    mpfr_init2(p, kRefPrec);
    mpfr_set_flt(ma, a, MPFR_RNDN);
    mpfr_set_flt(mx, x, MPFR_RNDN);
    mpfr_gamma_inc(upper, ma, mx, MPFR_RNDN);  /* 未正则化的 Γ(a,x) */
    mpfr_gamma(gamma, ma, MPFR_RNDN);          /* Γ(a) */
    mpfr_div(q, upper, gamma, MPFR_RNDN);       /* Q(a,x) */
    mpfr_ui_sub(p, 1UL, q, MPFR_RNDN);          /* P(a,x) = 1 − Q(a,x) */
    const float out = ToFloat(p);
    mpfr_clear(ma);
    mpfr_clear(mx);
    mpfr_clear(upper);
    mpfr_clear(gamma);
    mpfr_clear(q);
    mpfr_clear(p);
    return out;
}

/* erf / erfc 的 f32 档参照（**二次舍入档**：被测走 f64 → f32 ⇒ 与本参照可差 1 ulp32） */
float ErfRefF(float x)
{
    return Apply1F([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_erf(r, a, rnd); }, x);
}

float ErfcRefF(float x)
{
    return Apply1F([](mpfr_ptr r, mpfr_srcptr a, mpfr_rnd_t rnd) { mpfr_erfc(r, a, rnd); }, x);
}

/* ───────────────────────────────────────────────────────────────────────────
 * 正交多项式的 MPFR 参照（256 位前向三项递推）
 * -------------------------------------------------------------------------- */

namespace {

/// 在 MPFR 里算第 k 步的三项递推系数：p_{k+1} = (x·A + B)·p_k + C·p_{k−1}
void MpfrCoef(uint8_t family, long k, mpfr_srcptr alpha, mpfr_srcptr beta, mpfr_srcptr lambda,
              mpfr_t a, mpfr_t b, mpfr_t c)
{
    mpfr_t kd;
    mpfr_t t1;
    mpfr_t t2;
    mpfr_t tmp;
    mpfr_inits2(kRefPrec, kd, t1, t2, tmp, nullptr);
    mpfr_set_si(kd, k, MPFR_RNDN);

    switch (family) {
    case XM_ORTHO_LEGENDRE:
        /* A = (2k+1)/(k+1)，B = 0，C = −k/(k+1) */
        mpfr_mul_ui(t1, kd, 2, MPFR_RNDN);
        mpfr_add_ui(t1, t1, 1, MPFR_RNDN);
        mpfr_add_ui(t2, kd, 1, MPFR_RNDN);
        mpfr_div(a, t1, t2, MPFR_RNDN);
        mpfr_set_zero(b, 0);
        mpfr_div(c, kd, t2, MPFR_RNDN);
        mpfr_neg(c, c, MPFR_RNDN);
        break;
    case XM_ORTHO_CHEBYSHEV:
        mpfr_set_ui(a, 2, MPFR_RNDN);
        mpfr_set_zero(b, 0);
        mpfr_set_si(c, -1, MPFR_RNDN);
        break;
    case XM_ORTHO_JACOBI: {
        /* s = 2k+α+β；A = (s+1)(s+2)/(2(k+1)(k+1+α+β))；
         * B = (s+1)(α²−β²)/(2(k+1)(k+1+α+β)s)；
         * C = −(k+α)(k+β)(s+2)/((k+1)(k+1+α+β)s) */
        mpfr_t s;
        mpfr_t d1;
        mpfr_t d2;
        mpfr_t num;
        mpfr_t den;
        mpfr_inits2(kRefPrec, s, d1, d2, num, den, nullptr);
        mpfr_mul_ui(s, kd, 2, MPFR_RNDN);
        mpfr_add(s, s, alpha, MPFR_RNDN);
        mpfr_add(s, s, beta, MPFR_RNDN);
        mpfr_add_ui(d1, kd, 1, MPFR_RNDN);   /* k+1 */
        mpfr_add(d2, d1, alpha, MPFR_RNDN);  /* k+1+α */
        mpfr_add(d2, d2, beta, MPFR_RNDN);   /* k+1+α+β */
        /* 分母族：2(k+1)(k+1+α+β) 与 (k+1)(k+1+α+β)s */
        mpfr_mul(den, d1, d2, MPFR_RNDN);
        mpfr_mul_ui(t2, den, 2, MPFR_RNDN);  /* 2(k+1)(k+1+α+β) */
        /* A = (s+1)(s+2) / 2(k+1)(k+1+α+β) */
        mpfr_add_ui(num, s, 1, MPFR_RNDN);
        mpfr_add_ui(t1, s, 2, MPFR_RNDN);
        mpfr_mul(num, num, t1, MPFR_RNDN);
        mpfr_div(a, num, t2, MPFR_RNDN);
        /* B = (s+1)(α²−β²) / [2(k+1)(k+1+α+β)s] */
        mpfr_mul(t1, alpha, alpha, MPFR_RNDN);
        mpfr_mul(tmp, beta, beta, MPFR_RNDN);
        mpfr_sub(t1, t1, tmp, MPFR_RNDN);    /* α²−β² */
        mpfr_add_ui(num, s, 1, MPFR_RNDN);
        mpfr_mul(num, num, t1, MPFR_RNDN);
        mpfr_mul(den, t2, s, MPFR_RNDN);     /* 2(k+1)(k+1+α+β)s */
        mpfr_div(b, num, den, MPFR_RNDN);
        /* C = −(k+α)(k+β)(s+2) / [(k+1)(k+1+α+β)s] */
        mpfr_add(t1, kd, alpha, MPFR_RNDN);
        mpfr_add(tmp, kd, beta, MPFR_RNDN);
        mpfr_mul(t1, t1, tmp, MPFR_RNDN);
        mpfr_add_ui(num, s, 2, MPFR_RNDN);
        mpfr_mul(t1, t1, num, MPFR_RNDN);
        mpfr_mul(den, d1, d2, MPFR_RNDN);   /* (k+1)(k+1+α+β) */
        mpfr_mul(den, den, s, MPFR_RNDN);    /* × s */
        mpfr_div(c, t1, den, MPFR_RNDN);
        mpfr_neg(c, c, MPFR_RNDN);
        mpfr_clears(s, d1, d2, num, den, nullptr);
        break;
    }
    case XM_ORTHO_HERMITE:
        mpfr_set_ui(a, 2, MPFR_RNDN);
        mpfr_set_zero(b, 0);
        mpfr_mul_ui(c, kd, 2, MPFR_RNDN);
        mpfr_neg(c, c, MPFR_RNDN);
        break;
    case XM_ORTHO_GEGENBAUER:
        /* A = 2(k+λ)/(k+1)；B = 0；C = −(k+2λ−1)/(k+1) */
        mpfr_add(t1, kd, lambda, MPFR_RNDN);
        mpfr_mul_ui(t1, t1, 2, MPFR_RNDN);
        mpfr_add_ui(t2, kd, 1, MPFR_RNDN);
        mpfr_div(a, t1, t2, MPFR_RNDN);
        mpfr_set_zero(b, 0);
        mpfr_add(t1, kd, lambda, MPFR_RNDN);
        mpfr_add(t1, t1, lambda, MPFR_RNDN);   /* k + 2λ */
        mpfr_sub_ui(t1, t1, 1, MPFR_RNDN);      /* k + 2λ − 1 */
        mpfr_div(c, t1, t2, MPFR_RNDN);
        mpfr_neg(c, c, MPFR_RNDN);
        break;
    case XM_ORTHO_LAGUERRE:
        /* A = −1/(k+1)；B = (2k+1)/(k+1)；C = −k/(k+1) */
        mpfr_add_ui(t2, kd, 1, MPFR_RNDN);
        mpfr_ui_div(a, 1, t2, MPFR_RNDN);
        mpfr_neg(a, a, MPFR_RNDN);
        mpfr_mul_ui(t1, kd, 2, MPFR_RNDN);
        mpfr_add_ui(t1, t1, 1, MPFR_RNDN);
        mpfr_div(b, t1, t2, MPFR_RNDN);
        mpfr_div(c, kd, t2, MPFR_RNDN);
        mpfr_neg(c, c, MPFR_RNDN);
        break;
    default:
        mpfr_set_zero(a, 0);
        mpfr_set_zero(b, 0);
        mpfr_set_zero(c, 0);
        break;
    }
    mpfr_clears(kd, t1, t2, tmp, nullptr);
}

/// 正交多项式的 MPFR 值（写进 out；256 位前向三项递推）
void OrthoMpfr(mpfr_ptr out, uint8_t family, int32_t n, const double* params, double x)
{
    mpfr_t alpha;
    mpfr_t beta;
    mpfr_t lambda;
    mpfr_t xv;
    mpfr_t p0;
    mpfr_t p1;
    mpfr_t pc;
    mpfr_t pn;
    mpfr_t a;
    mpfr_t b;
    mpfr_t c;
    mpfr_t tmp;
    mpfr_t tmp2;
    mpfr_inits2(kRefPrec, alpha, beta, lambda, xv, p0, p1, pc, pn, a, b, c, tmp, tmp2, nullptr);

    mpfr_set_zero(alpha, 0);
    mpfr_set_zero(beta, 0);
    mpfr_set_zero(lambda, 0);
    if (params != nullptr) {
        if (family == XM_ORTHO_JACOBI) {
            mpfr_set_d(alpha, params[0], MPFR_RNDN);
            mpfr_set_d(beta, params[1], MPFR_RNDN);
        } else if (family == XM_ORTHO_GEGENBAUER) {
            mpfr_set_d(lambda, params[0], MPFR_RNDN);
        }
    }
    mpfr_set_d(xv, x, MPFR_RNDN);

    /* p_0 与 p_1 */
    mpfr_set_ui(p0, 1, MPFR_RNDN);
    switch (family) {
    case XM_ORTHO_JACOBI:
        /* (α−β+(α+β+2)x)/2 */
        mpfr_sub(tmp, alpha, beta, MPFR_RNDN);
        mpfr_add(tmp2, alpha, beta, MPFR_RNDN);
        mpfr_add_ui(tmp2, tmp2, 2, MPFR_RNDN);
        mpfr_mul(tmp2, tmp2, xv, MPFR_RNDN);
        mpfr_add(tmp, tmp, tmp2, MPFR_RNDN);
        mpfr_div_ui(p1, tmp, 2, MPFR_RNDN);
        break;
    case XM_ORTHO_HERMITE:
        mpfr_mul_ui(p1, xv, 2, MPFR_RNDN);
        break;
    case XM_ORTHO_GEGENBAUER:
        mpfr_mul(p1, lambda, xv, MPFR_RNDN);
        mpfr_mul_ui(p1, p1, 2, MPFR_RNDN);
        break;
    case XM_ORTHO_LAGUERRE:
        mpfr_ui_sub(p1, 1, xv, MPFR_RNDN);
        break;
    default:
        mpfr_set(p1, xv, MPFR_RNDN);
        break;
    }

    if (n == 0) {
        mpfr_set(out, p0, MPFR_RNDN);
        mpfr_clears(alpha, beta, lambda, xv, p0, p1, pc, pn, a, b, c, tmp, tmp2, nullptr);
        return;
    }
    if (n == 1) {
        mpfr_set(out, p1, MPFR_RNDN);
        mpfr_clears(alpha, beta, lambda, xv, p0, p1, pc, pn, a, b, c, tmp, tmp2, nullptr);
        return;
    }

    /* 前向递推：pc = p_{k−1}，pn = p_k */
    mpfr_set(pc, p0, MPFR_RNDN);
    mpfr_set(pn, p1, MPFR_RNDN);
    for (long k = 1; k <= static_cast<long>(n) - 1; ++k) {
        MpfrCoef(family, k, alpha, beta, lambda, a, b, c);
        /* p_{k+1} = (x·A + B)·p_k + C·p_{k−1} */
        mpfr_mul(tmp, xv, a, MPFR_RNDN);
        mpfr_add(tmp, tmp, b, MPFR_RNDN);
        mpfr_mul(tmp, tmp, pn, MPFR_RNDN);
        mpfr_mul(tmp2, c, pc, MPFR_RNDN);
        mpfr_add(p1, tmp, tmp2, MPFR_RNDN);
        mpfr_set(pc, pn, MPFR_RNDN);
        mpfr_set(pn, p1, MPFR_RNDN);
    }
    mpfr_set(out, pn, MPFR_RNDN);
    mpfr_clears(alpha, beta, lambda, xv, p0, p1, pc, pn, a, b, c, tmp, tmp2, nullptr);
}

} /* namespace */

double OrthoRef(uint8_t family, int32_t n, const double* params, double x)
{
    mpfr_t v;
    mpfr_init2(v, kRefPrec);
    OrthoMpfr(v, family, n, params, x);
    const double out = ToDouble(v);
    mpfr_clear(v);
    return out;
}

double OrthoTrueAbsErr(uint8_t family, int32_t n, const double* params, double x, double got)
{
    mpfr_t v;
    mpfr_init2(v, kRefPrec);
    OrthoMpfr(v, family, n, params, x);
    const double out = AbsDiffRoundedUp(v, got);
    mpfr_clear(v);
    return out;
}

double TrueAbsErr(XmRefFamily fam, double a, double b, double got)
{
    mpfr_t x;
    mpfr_t y;
    mpfr_t r;
    mpfr_init2(x, kRefPrec);
    mpfr_init2(y, kRefPrec);
    mpfr_init2(r, kRefPrec);
    mpfr_set_d(x, a, MPFR_RNDN);
    mpfr_set_d(y, b, MPFR_RNDN);
    switch (fam) {
    case XM_REF_EXP:
        mpfr_exp(r, x, MPFR_RNDN);
        break;
    case XM_REF_LOG:
        mpfr_log(r, x, MPFR_RNDN);
        break;
    case XM_REF_SIN:
        mpfr_sin(r, x, MPFR_RNDN);
        break;
    case XM_REF_COS:
        mpfr_cos(r, x, MPFR_RNDN);
        break;
    case XM_REF_TAN:
        mpfr_tan(r, x, MPFR_RNDN);
        break;
    case XM_REF_ASIN:
        mpfr_asin(r, x, MPFR_RNDN);
        break;
    case XM_REF_ACOS:
        mpfr_acos(r, x, MPFR_RNDN);
        break;
    case XM_REF_ATAN:
        mpfr_atan(r, x, MPFR_RNDN);
        break;
    case XM_REF_ATAN2:
        mpfr_atan2(r, x, y, MPFR_RNDN);
        break;
    case XM_REF_SINH:
        mpfr_sinh(r, x, MPFR_RNDN);
        break;
    case XM_REF_COSH:
        mpfr_cosh(r, x, MPFR_RNDN);
        break;
    case XM_REF_TANH:
        mpfr_tanh(r, x, MPFR_RNDN);
        break;
    case XM_REF_POW:
        mpfr_pow(r, x, y, MPFR_RNDN);
        break;
    case XM_REF_GAMMA:
        mpfr_gamma(r, x, MPFR_RNDN);
        break;
    case XM_REF_LGAMMA: {
        int sign = 1;
        mpfr_lgamma(r, &sign, x, MPFR_RNDN);
        break;
    }
    case XM_REF_GAMMAINC:
        GammaIncMpfr(r, a, b);
        break;
    case XM_REF_ERF:
        mpfr_erf(r, x, MPFR_RNDN);
        break;
    case XM_REF_ERFC:
        mpfr_erfc(r, x, MPFR_RNDN);
        break;
    default:
        mpfr_set_zero(r, 0);
        break;
    }
    const double out = AbsDiffRoundedUp(r, got);
    mpfr_clear(x);
    mpfr_clear(y);
    mpfr_clear(r);
    return out;
}

int64_t UlpDistance(double a, double b)
{
    if (a == b) {
        return 0;
    }
    const uint64_t ua = std::bit_cast<uint64_t>(a);
    const uint64_t ub = std::bit_cast<uint64_t>(b);
    const uint64_t ka = ((ua & 0x8000000000000000ULL) != 0ULL) ? ~ua : (ua | 0x8000000000000000ULL);
    const uint64_t kb = ((ub & 0x8000000000000000ULL) != 0ULL) ? ~ub : (ub | 0x8000000000000000ULL);
    return static_cast<int64_t>((ka >= kb) ? (ka - kb) : (kb - ka));
}

int64_t UlpDistanceF32(float a, float b)
{
    if (a == b) {
        return 0;
    }
    const uint32_t ua = std::bit_cast<uint32_t>(a);
    const uint32_t ub = std::bit_cast<uint32_t>(b);
    /* 单调序键：负数取反（⇒ 负零排在负有限之下）、正数置符号位（⇒ 正零排在正数之下） */
    const uint32_t ka = ((ua & 0x80000000U) != 0U) ? ~ua : (ua | 0x80000000U);
    const uint32_t kb = ((ub & 0x80000000U) != 0U) ? ~ub : (ub | 0x80000000U);
    return static_cast<int64_t>((ka >= kb) ? (ka - kb) : (kb - ka));
}

} /* namespace xmref */
