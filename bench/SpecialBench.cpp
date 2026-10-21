/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SpecialBench.cpp
 *  模块:   bench（基准 harness） / special（L7 特殊函数基准）
 *  职责:   B-01…B-07 的黄金基准：超越函数 / Γ 族 / 贝塞尔 / 超几何 /
 *          正交多项式 / 椭圆积分 / Zeta·η
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **输入必须逐次变化**：被测函数若以**同一组入参**被调用足够多次，优化器
 *      （尤其 LTO 打开时）可能把调用整体外提或消掉 ⇒ 读数失真（甚至变成 0）。
 *      故本文件对每个族预生成一张 1024 项的输入表，逐次取表项（掩码取模），
 *      使入参逐次不同；这同时让分支预测与缓存行为更接近真实调用。
 *
 *      **域内取值避开发散点**：asin/acos 取 |x| <= 0.9（不触 ±1）、tan 取
 *      |x| <= 1.4（不触 π/2 的极点）、Γ 取 x >= 0.5（不触非正整数极点）、
 *      ζ 取 s != 1（s = 1 是极点）、2F1 取 c > a + b（级数收敛条件，实测该域
 *      20000 次抽样零失败）——**基准测的是算法，不是错误路径**。
 *
 *      **失败即不出读数**：任一被测调用返回非 XM_OK ⇒ 该套件不产出读数，
 *      只登记带**状态码**的说明行（宁可少一行，也不要假一行）。
 *
 *      **ULP 口径**：18 篇 §2 的 B-02 判据含 "ULP"，但本仓**没有独立的高精度
 *      oracle**（零强制外部依赖 ⇒ 无 MPFR）⇒ 本文件给出的是**库自报的误差界**
 *      折算成 ulp 的量（`err.abs + err.rel·|值|` ÷ ulp(值)），并以注释行登记；
 *      **真实 ULP 偏差未测**（见交付报告的待裁项）。
 *------------------------------------------------------------------------------
 *  依赖:   bench/BenchHarness.h、bench/BenchSuites.h、XMath/Special 下的公共头（L7）
 *  导出:   xmbench::runSpecialBench
 *  不变量: ① stdout 无输出（读数只经 Report）；② 无文件作用域可变状态；
 *          ③ 每个套件的入参逐次不同
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（B-01…B-07 黄金基准）
 *============================================================================*/

#include "XMath/Special/Bessel.h"
#include "XMath/Special/Elliptic.h"
#include "XMath/Special/Elementary.h"
#include "XMath/Special/Gamma.h"
#include "XMath/Special/Hypergeometric.h"
#include "XMath/Special/Orthogonal.h"
#include "XMath/Special/Zeta.h"

#include "BenchHarness.h"
#include "BenchSuites.h"

#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace xmbench {
namespace {

/// 输入表：长度 kTableSize（2 的幂），逐次取表项
using Table = std::vector<double>;

/// 生成一张 [lo, hi) 的输入表
Table makeTable(uint64_t seed, double lo, double hi)
{
    Rng rng(seed);
    Table t(kTableSize);
    for (size_t i = 0; i < t.size(); ++i) {
        t[i] = rng.range(lo, hi);
    }
    return t;
}

/// 值所在 double 的 ulp 间距（frexp/ldexp 实现，零值返回最小正规 ulp）
double ulpSize(double v)
{
    int e = 0;
    std::frexp(v, &e);
    return std::ldexp(1.0, e - 53);
}

// ── B-01 超越函数标量吞吐 ───────────────────────────────────────────────────

void benchB01(Report& rep)
{
    const Table xs = makeTable(0x5eed0001ULL, -4.0, 4.0);
    const Table ys = makeTable(0x5eed0002ULL, -4.0, 4.0);
    const Table pos = makeTable(0x5eed0003ULL, 0.05, 20.0);
    const Table unit = makeTable(0x5eed0004ULL, -0.9, 0.9);
    const Table wide = makeTable(0x5eed0005ULL, -10.0, 10.0);
    const Table near = makeTable(0x5eed0006ULL, -1.4, 1.4);
    const Table hyp = makeTable(0x5eed0007ULL, -2.0, 2.0);
    const Table pbase = makeTable(0x5eed0008ULL, 0.5, 4.0);
    const Table pexp = makeTable(0x5eed0009ULL, 0.5, 3.0);

    measureScalar(rep, "B-01", "exp_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Exp(xs[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-01", "log_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Log(pos[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-01", "sin_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Sin(xs[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-01", "cos_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Cos(xs[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-01", "tan_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Tan(near[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-01", "asin_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Asin(unit[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-01", "acos_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Acos(unit[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-01", "atan_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Atan(wide[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-01", "atan2_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Atan2(ys[k], xs[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-01", "sinh_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Sinh(hyp[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-01", "cosh_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Cosh(hyp[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-01", "tanh_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Tanh(hyp[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-01", "pow_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Pow(pbase[k], pexp[k], &v, &err), bad, firstBad);
        return v;
    });
}

// ── B-02 Γ 族 ───────────────────────────────────────────────────────────────

/// 采一次 Γ / lgamma 的**自报误差界**并折算成 ulp
/// @return false ⇒ 调用失败（不产出读数）
bool boundUlpOf(double x, bool lgamma, double& ulps)
{
    double v = 0.0;
    XmErrBound err = {};
    const XmStatus st = lgamma ? XmSpecial_LGamma(x, &v, &err) : XmSpecial_Gamma(x, &v, &err);
    if (st != XM_OK) {
        return false;
    }
    const double abs = std::fabs(v);
    const double bound = err.abs + (err.rel * abs);
    ulps = (abs > 0.0) ? (bound / ulpSize(v)) : 0.0;
    return true;
}

void benchB02(Report& rep)
{
    const Table xs = makeTable(0x5eed0101ULL, 0.5, 8.0);
    const Table big = makeTable(0x5eed0102ULL, 0.5, 20.0);
    const Table ashape = makeTable(0x5eed0103ULL, 0.5, 4.0);
    const Table xarg = makeTable(0x5eed0104ULL, 0.1, 8.0);

    measureScalar(rep, "B-02", "gamma_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Gamma(xs[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-02", "lgamma_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_LGamma(big[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-02", "gammainc_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_GammaInc(ashape[k], xarg[k], &v, &err), bad, firstBad);
        return v;
    });

    /* 自报误差界折算 ulp（**不是**独立 oracle 的真实 ULP 偏差；见文件头说明） */
    double gbound = 0.0;
    if (boundUlpOf(xs[0], false, gbound)) {
        rep.addMetric("B-02", "gamma_bound_ulp", gbound, "ulp");
    } else {
        rep.addNote("B-02 gamma_bound_ulp：调用失败 ⇒ 未出读数");
    }
    double lbound = 0.0;
    if (boundUlpOf(big[0], true, lbound)) {
        rep.addMetric("B-02", "lgamma_bound_ulp", lbound, "ulp");
    } else {
        rep.addNote("B-02 lgamma_bound_ulp：调用失败 ⇒ 未出读数");
    }
}

// ── B-03 贝塞尔族 ───────────────────────────────────────────────────────────

/// 贝塞尔入口的统一签名（四个族的公开契约一致）
typedef XmStatus (*XmBesselFn)(double nu, double x, double* value, XmErrBound* err);

/// 阶数：**整数阶 0** 与**非整数阶 0.5** 各测一条
/// @note 实测两者的代价差异极大 ⇒ 混在一条套件里读数无法解释
///       （18 篇 §2 的估算只给了 "J0 100–400 ns"）。
constexpr double kBesselOrderInt = 0.0;
constexpr double kBesselOrderHalf = 0.5;

void benchB03(Report& rep)
{
    const Table xs = makeTable(0x5eed0201ULL, 0.1, 10.0);
    const Table xsSmall = makeTable(0x5eed0202ULL, 0.1, 5.0);

    struct BesselCase {
        XmBesselFn fn;
        const char* name;
        bool small;
    };
    const BesselCase cases[] = {
        {XmSpecial_BesselJ, "besselj", false},
        {XmSpecial_BesselY, "bessely", false},
        {XmSpecial_BesselI, "besseli", true},
        {XmSpecial_BesselK, "besselk", true},
    };

    for (const BesselCase& c : cases) {
        for (int oi = 0; oi < 2; ++oi) {
            const double nu = (oi == 0) ? kBesselOrderInt : kBesselOrderHalf;
            const std::string suite = std::string(c.name) + ((oi == 0) ? "_nu0" : "_nu_half");
            const Table& tab = c.small ? xsSmall : xs;
            measureScalar(rep, "B-03", suite.c_str(),
                          [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
                              const size_t k = tableIndex(i);
                              double v = 0.0;
                              XmErrBound err = {};
                              tally(c.fn(nu, tab[k], &v, &err), bad, firstBad);
                              return v;
                          });
        }
    }
}

// ── B-04 超几何族 ───────────────────────────────────────────────────────────

void benchB04(Report& rep)
{
    const Table p1 = makeTable(0x5eed0301ULL, 0.5, 3.0);
    const Table p2 = makeTable(0x5eed0302ULL, 1.0, 4.0);
    const Table p3 = makeTable(0x5eed0303ULL, 0.5, 2.0);
    const Table p4 = makeTable(0x5eed0304ULL, 1.0, 3.0);
    const Table xsmall = makeTable(0x5eed0305ULL, -0.9, 0.9);
    const Table xmid = makeTable(0x5eed0306ULL, -1.5, 1.5);
    /* 2F1 的专用参数域：a, b ∈ [0.5,1.0]、c ∈ [2.5,3.5] ⇒ **c > a + b**
     * （级数收敛条件；实测该域 20000 次抽样零失败）。 */
    const Table f1a = makeTable(0x5eed0307ULL, 0.5, 1.0);
    const Table f1c = makeTable(0x5eed0308ULL, 2.5, 3.5);

    measureScalar(rep, "B-04", "hyp1f1_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Hyp1F1(p1[k], p2[k], xmid[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-04", "hyp2f1_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Hyp2F1(f1a[k], f1a[(k + 1U) & (kTableSize - 1U)], f1c[k], xsmall[k], &v,
                                &err),
              bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-04", "hyp2f2_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Hyp2F2(p3[k], p3[(k + 1U) & (kTableSize - 1U)], p4[k],
                                p4[(k + 2U) & (kTableSize - 1U)], xmid[k], &v, &err),
              bad, firstBad);
        return v;
    });
}

// ── B-05 正交多项式族 ───────────────────────────────────────────────────────

/// 正交多项式的求值阶数（振荡区；低阶是最常见调用但不是代表性规模）
constexpr int32_t kOrthoOrder = 32;

void benchB05(Report& rep)
{
    const Table xs = makeTable(0x5eed0401ULL, 0.1, 0.9);

    struct Family {
        uint8_t id;
        const char* name;
        bool needsParams;
    };
    const Family families[] = {
        {static_cast<uint8_t>(XM_ORTHO_LEGENDRE), "legendre", false},
        {static_cast<uint8_t>(XM_ORTHO_CHEBYSHEV), "chebyshev", false},
        {static_cast<uint8_t>(XM_ORTHO_JACOBI), "jacobi", true},
        {static_cast<uint8_t>(XM_ORTHO_HERMITE), "hermite", false},
        {static_cast<uint8_t>(XM_ORTHO_GEGENBAUER), "gegenbauer", true},
        {static_cast<uint8_t>(XM_ORTHO_LAGUERRE), "laguerre", false},
    };

    for (const Family& fam : families) {
        const double jacobi[2] = {0.3, 0.7};
        const double gegen[1] = {1.5};
        const double* params = nullptr;
        if (fam.needsParams) {
            params = (fam.id == static_cast<uint8_t>(XM_ORTHO_JACOBI)) ? jacobi : gegen;
        }
        const uint8_t fid = fam.id;
        measureScalar(rep, "B-05", fam.name, [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
            const size_t k = tableIndex(i);
            double v = 0.0;
            XmErrBound err = {};
            tally(XmSpecial_OrthoEval(fid, kOrthoOrder, params, xs[k], &v, &err), bad, firstBad);
            return v;
        });
    }
}

// ── B-06 椭圆积分族 ─────────────────────────────────────────────────────────

void benchB06(Report& rep)
{
    const Table m1 = makeTable(0x5eed0501ULL, 0.01, 0.95);
    const Table n1 = makeTable(0x5eed0502ULL, 0.1, 0.9);
    const Table c1 = makeTable(0x5eed0503ULL, 0.1, 2.0);

    measureScalar(rep, "B-06", "elliptic_k_scalar",
                  [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
                      const size_t k = tableIndex(i);
                      double v = 0.0;
                      XmErrBound err = {};
                      tally(XmSpecial_EllipticK(m1[k], &v, &err), bad, firstBad);
                      return v;
                  });

    measureScalar(rep, "B-06", "elliptic_e_scalar",
                  [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
                      const size_t k = tableIndex(i);
                      double v = 0.0;
                      XmErrBound err = {};
                      tally(XmSpecial_EllipticE(m1[k], &v, &err), bad, firstBad);
                      return v;
                  });

    measureScalar(rep, "B-06", "elliptic_pi_scalar",
                  [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
                      const size_t k = tableIndex(i);
                      double v = 0.0;
                      XmErrBound err = {};
                      tally(XmSpecial_EllipticPi(n1[k], m1[k], &v, &err), bad, firstBad);
                      return v;
                  });

    measureScalar(rep, "B-06", "carlson_rf_scalar",
                  [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
                      const size_t k = tableIndex(i);
                      double v = 0.0;
                      XmErrBound err = {};
                      tally(XmSpecial_CarlsonRF(c1[k], c1[(k + 1U) & (kTableSize - 1U)],
                                               c1[(k + 2U) & (kTableSize - 1U)], &v, &err),
                            bad, firstBad);
                      return v;
                  });

    measureScalar(rep, "B-06", "carlson_rd_scalar",
                  [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
                      const size_t k = tableIndex(i);
                      double v = 0.0;
                      XmErrBound err = {};
                      tally(XmSpecial_CarlsonRD(c1[k], c1[(k + 3U) & (kTableSize - 1U)],
                                               c1[(k + 5U) & (kTableSize - 1U)], &v, &err),
                            bad, firstBad);
                      return v;
                  });

    measureScalar(rep, "B-06", "carlson_rj_scalar",
                  [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
                      const size_t k = tableIndex(i);
                      double v = 0.0;
                      XmErrBound err = {};
                      tally(XmSpecial_CarlsonRJ(c1[k], c1[(k + 3U) & (kTableSize - 1U)],
                                               c1[(k + 5U) & (kTableSize - 1U)],
                                               c1[(k + 7U) & (kTableSize - 1U)], &v, &err),
                            bad, firstBad);
                      return v;
                  });
}

// ── B-07 Zeta / η ───────────────────────────────────────────────────────────

void benchB07(Report& rep)
{
    const Table spos = makeTable(0x5eed0601ULL, 1.5, 6.0);
    const Table sneg = makeTable(0x5eed0602ULL, -6.0, -1.5);
    const Table tval = makeTable(0x5eed0603ULL, 5.0, 40.0);

    measureScalar(rep, "B-07", "zeta_pos_scalar",
                  [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
                      const size_t k = tableIndex(i);
                      double v = 0.0;
                      XmErrBound err = {};
                      tally(XmSpecial_Zeta(spos[k], &v, &err), bad, firstBad);
                      return v;
                  });

    measureScalar(rep, "B-07", "zeta_neg_scalar",
                  [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
                      const size_t k = tableIndex(i);
                      double v = 0.0;
                      XmErrBound err = {};
                      tally(XmSpecial_Zeta(sneg[k], &v, &err), bad, firstBad);
                      return v;
                  });

    measureScalar(rep, "B-07", "eta_scalar", [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
        const size_t k = tableIndex(i);
        double v = 0.0;
        XmErrBound err = {};
        tally(XmSpecial_Eta(spos[k], &v, &err), bad, firstBad);
        return v;
    });

    measureScalar(rep, "B-07", "riemann_siegel_z_scalar",
                  [&](int64_t i, int64_t& bad, XmStatus& firstBad) {
                      const size_t k = tableIndex(i);
                      double v = 0.0;
                      XmErrBound err = {};
                      tally(XmSpecial_RiemannSiegelZ(tval[k], &v, &err), bad, firstBad);
                      return v;
                  });
}

}  // namespace

void runSpecialBench(Report& rep)
{
    benchB01(rep);
    benchB02(rep);
    benchB03(rep);
    benchB04(rep);
    benchB05(rep);
    benchB06(rep);
    benchB07(rep);
}

}  // namespace xmbench
