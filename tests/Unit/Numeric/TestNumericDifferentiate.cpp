/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumericDifferentiate.cpp
 *  模块:   tests/Unit/Numeric（L6 数值方法层） / differentiate
 *  职责:   数值微分三后端的精度、可判定性升级与负路径断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **复步长的参照路径必须传播虚部**：被测回调拿到的是复数入参，测试侧
 *      用「实部传播」算出虚部（对 f(x)=x²：Im = 2·xr·xi）⇒ 若测试侧用
 *      `Im = f(x+h)−f(x)` 的相消方式，复步长「无相消」的优势就被测试本身
 *      抹掉了 ⇒ 断言会失去意义。
 *
 *      **三后端的精度量级不同，容差必须分别给**：复步长 ~u、Richardson ~1e-10、
 *      Chebyshev 拟合 ~1e-10 ⇒ 拿同一个容差套三者会让断言名不副实。
 *
 *      **可判定性的升级必须被断言**：给了 |f''| 界 ⇒ `cert = XM_CERT_BOUNDED`
 *      （真上界）；没给 ⇒ `XM_CERT_UNVERIFIED`（只有估计）⇒ 二者不可混同。
 *
 *      **出参的失败契约必须被断言（22 篇 §3.1）**：失败路径**一个字节都不许写**
 *      调用方出参 ⇒ 断言「失败后出参**逐位**等于调用方原值」。触发方式是**回调
 *      真的给出非有限值**（库因此真的判 `XM_NUMERIC`）⇒ **不是**注入返回码。
 *      比较走 `xmt::UlpDistance(...) == 0`（逐位相同）⇒ **无容差**；容差来源：
 *      22 篇 §3.1 的判据本身是**字节级等同**（不是数值近似）⇒ 无「近似相等」
 *      的容差可言。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric/Differentiate.h
 *  导出:   XmTest_NumericDifferentiate_Run
 *  不变量: 失败路径不写 result
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O607：L6 数值方法层单元测试）
 *      2026-10-25  rev2  W-N6a（22 篇 §3.1 出参失败契约）：补三后端的负路径断言
 *                      ——触发 `XM_NUMERIC` 后，`deriv` 的每个元素与 `err` /
 *                      `errEstimateAbs` / `cert` **逐位**等于调用方原值
 *                      （修前 Richardson / 复步长两条路径留**半成品**）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Differentiate.h"

#include <cmath>
#include <cstdint>
#include <limits>

namespace {

/// 哨兵值：验证「失败路径不写出参」（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// 逐元素哨兵：每个元素一个**不同**的值 ⇒ 能分辨「被覆盖」与「保持原值」
/// @note 半成品的形态是「前若干元素是新值、其余仍是旧值」⇒ 单一哨兵值只能
///       看出「有没有被写」，看不出「写了几个」⇒ 这里用逐元素不同的哨兵。
double SentinelAt(int64_t i)
{
    return kSentinel + (static_cast<double>(i) * 1.0e-3);
}

/// 两个双精度是否**逐位**相同（走 ULP 距离，不做浮点 `==` 比较）
/// @note 容差：**无**（ULP 距离必须恰为 0 ⇒ 逐位相同）；来源：22 篇 §3.1 的
///       判据是「出参保持调用方原值」⇒ 字节级等同，不是数值近似。
bool Exact(double a, double b)
{
    return (xmt::UlpDistance(a, b) == 0);
}

/// 复值求值：f(z) = z²（虚部按复数乘法传播，不做实部相减）
XmStatus EvalComplexSquare(const double* xr, const double* xi, int64_t n, double* fr, double* fi,
                            void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fr[i] = (xr[i] * xr[i]) - (xi[i] * xi[i]);
        fi[i] = 2.0 * xr[i] * xi[i];
    }
    return XM_OK;
}

/// 实值求值：f(x) = x²
XmStatus EvalSquare(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = x[i] * x[i];
    }
    return XM_OK;
}

/// 实值求值：f(x) = sin(x)
XmStatus EvalSin(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::sin(x[i]);
    }
    return XM_OK;
}

/// 实值求值：f(x) = exp(x)
XmStatus EvalExp(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = std::exp(x[i]);
    }
    return XM_OK;
}

/// 回调失败 ⇒ 库须原样传播
XmStatus EvalFail(const double* x, int64_t n, double* fx, void* userData)
{
    (void)x;
    (void)n;
    (void)fx;
    (void)userData;
    return XM_BAD_PARAM;
}

/// 实值求值：f(x) = sin(x)，但**求导点 >= 1.0 时给 +Inf**
/// @note 这是 `XM_NUMERIC` 的**真实**触发源：外推值真的变成非有限 ⇒ 库真的
///       判数值失效 ⇒ **不是**注入返回码。取「尾部非有限」是为了让失败发生在
///       **第 1 个求导点**上（修前该路径会留下半成品：第 0 点是新值）。
XmStatus EvalSinInfTail(const double* x, int64_t n, double* fx, void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = (x[i] >= 1.0) ? std::numeric_limits<double>::infinity() : std::sin(x[i]);
    }
    return XM_OK;
}

/// 复值求值：f(z) = z²（虚部按复数乘法传播，不做实部相减）；实部 >= 1.0 时给 +Inf
/// @note 同 `EvalSinInfTail`：尾部非有限 ⇒ 失败落在**第 1 个求导点**上。
XmStatus EvalComplexInfTail(const double* xr, const double* xi, int64_t n, double* fr, double* fi,
                             void* userData)
{
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        if (xr[i] >= 1.0) {
            fr[i] = 0.0;
            fi[i] = std::numeric_limits<double>::infinity();
        } else {
            fr[i] = (xr[i] * xr[i]) - (xi[i] * xi[i]);
            fi[i] = 2.0 * xr[i] * xi[i];
        }
    }
    return XM_OK;
}

/// 实值求值：给**巨大但有限**的值（Chebyshev 谱路径的溢出触发源）
/// @note 谱路径的链式因子 `chain = 2/(hi−lo)` 在拟合区间极窄时极大 ⇒ 谱导数
///       真的溢出 ⇒ 库真的判 `XM_NUMERIC`。
XmStatus EvalHuge(const double* x, int64_t n, double* fx, void* userData)
{
    (void)x;
    (void)userData;
    for (int64_t i = 0; i < n; ++i) {
        fx[i] = 1.0e300;
    }
    return XM_OK;
}

/// 造一份微分选项
void MakeOpts(XmDiffOptions* opt, uint8_t method, const double* x, int64_t n)
{
    opt->structSize = static_cast<uint32_t>(sizeof(XmDiffOptions));
    opt->h = 0.0;
    opt->fddBound = 0.0;
    opt->fdddBound = 0.0;
    opt->x = x;
    opt->levels = 0;
    opt->chebNodes = 0;
    opt->n = n;
    opt->method = method;
    opt->analytic = 1;
    for (int32_t i = 0; i < 6; ++i) {
        opt->reserved[i] = 0;
    }
}

/// 复步长：单次求值取虚部
void RunComplexStep(xmt::Case& c)
{
    const double xs[3] = {3.0, -2.0, 0.5};
    XmDiffOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_DIFF_COMPLEX_STEP), xs, 3);
    double deriv[3] = {kSentinel, kSentinel, kSentinel};
    XmDiffResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    res.deriv = deriv;
    res.derivCap = 3;
    res.n = 3;
    c.Status(XmNumeric_DerivativeC(&opt, &EvalComplexSquare, nullptr, &res), XM_OK,
             "复步长求导成功");
    c.Near("d(x²)/dx at 3", deriv[0], 6.0, 1.0e-14,
           "复步长无相消：导数的相对误差 ~u（虚部直接含一阶导）");
    c.Near("d(x²)/dx at −2", deriv[1], -4.0, 1.0e-14, "同上");
    c.Near("d(x²)/dx at 0.5", deriv[2], 1.0, 1.0e-14, "同上");
    c.Check(res.err.abs >= 0.0 && Xm_IsFinite(res.err.abs), "误差上界是有限非负值");
    c.Check(res.errEstimateAbs >= 0.0, "截断估计非负");

    /* 给了 |f''| 界 ⇒ 真上界 ⇒ cert 升级为 BOUNDED */
    XmDiffOptions bounded = opt;
    bounded.fddBound = 2.0;  /* |f''| = 2 */
    c.Status(XmNumeric_DerivativeC(&bounded, &EvalComplexSquare, nullptr, &res), XM_OK,
             "给了 |f''| 界的复步长成功");
    c.Check(res.cert == XM_CERT_BOUNDED, "给了对应导数界 ⇒ cert 升级为 BOUNDED");
    c.Check(res.err.abs > 0.0, "BOUNDED 时误差上界为正（真上界）");

    /* 未声明解析性 ⇒ 拒绝（不静默换后端） */
    XmDiffOptions nonAnalytic = opt;
    nonAnalytic.analytic = 0;
    c.Status(XmNumeric_DerivativeC(&nonAnalytic, &EvalComplexSquare, nullptr, &res),
             XM_UNSUPPORTED, "未声明解析性 ⇒ 复步长判不支持");
}

/// Richardson 外推
void RunRichardson(xmt::Case& c)
{
    const double xs[2] = {0.5, 1.0};
    XmDiffOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_DIFF_RICHARDSON), xs, 2);
    opt.levels = 4;
    double deriv[2] = {kSentinel, kSentinel};
    XmDiffResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    res.deriv = deriv;
    res.derivCap = 2;
    res.n = 2;
    c.Status(XmNumeric_Derivative(&opt, &EvalSin, nullptr, &res), XM_OK, "Richardson 求导成功");
    c.Near("d(sin)/dx at 0.5", deriv[0], std::cos(0.5), 1.0e-10,
           "4 级 Richardson 的前向差商截断 ~h^5；默认步长 ~6.06e-6·|x| ⇒ 实测残差 ~1e-11");
    c.Near("d(sin)/dx at 1.0", deriv[1], std::cos(1.0), 1.0e-10, "同上");
    c.Check(res.cert == XM_CERT_UNVERIFIED, "外推后无更高阶导数界 ⇒ cert 为 UNVERIFIED");

    /* 多项式的差商：Richardson 收敛到机器精度（截断是 h 的幂次 ⇒ 外推消掉） */
    const double qx[2] = {1.0, 2.0};
    XmDiffOptions poly = {};
    MakeOpts(&poly, static_cast<uint8_t>(XM_DIFF_RICHARDSON), qx, 2);
    poly.levels = 4;
    double pderiv[2] = {kSentinel, kSentinel};
    XmDiffResult pres = {};
    pres.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    pres.deriv = pderiv;
    pres.derivCap = 2;
    pres.n = 2;
    c.Status(XmNumeric_Derivative(&poly, &EvalSquare, nullptr, &pres), XM_OK,
             "Richardson 求多项式导数成功");
    c.Near("d(x²)/dx at 1", pderiv[0], 2.0, 1.0e-9,
           "多项式的差商截断是 h 的多项式 ⇒ Richardson 可消到高阶；残差受舍入支配");
    c.Near("d(x²)/dx at 2", pderiv[1], 4.0, 1.0e-9, "同上");

    /* 未外推（levels = 1）+ 给了 |f''| 界 ⇒ 真上界 */
    XmDiffOptions single = opt;
    single.levels = 1;
    single.fddBound = 1.0;
    c.Status(XmNumeric_Derivative(&single, &EvalSin, nullptr, &res), XM_OK,
             "未外推的差商 + |f''| 界成功");
    c.Check(res.cert == XM_CERT_BOUNDED, "未外推差商 + |f''| 界 ⇒ cert 为 BOUNDED");
    c.Check(res.err.abs > 0.0, "BOUNDED 时误差上界为正");
}

/// Chebyshev 拟合求导
void RunChebyshevFit(xmt::Case& c)
{
    const double xs[3] = {0.25, 0.5, 0.75};
    XmDiffOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_DIFF_CHEBYSHEV), xs, 3);
    opt.chebNodes = 32;
    double deriv[3] = {kSentinel, kSentinel, kSentinel};
    XmDiffResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    res.deriv = deriv;
    res.derivCap = 3;
    res.n = 3;
    c.Status(XmNumeric_Derivative(&opt, &EvalExp, nullptr, &res), XM_OK, "Chebyshev 拟合求导成功");
    c.Near("d(exp)/dx at 0.25", deriv[0], std::exp(0.25), 1.0e-9,
           "32 点谱逼近 exp：截断 ~ (e/2)^{32}/32! ≈ 1e-25；残差来自 MGS 与求和的舍入");
    c.Near("d(exp)/dx at 0.5", deriv[1], std::exp(0.5), 1.0e-9, "同上");
    c.Near("d(exp)/dx at 0.75", deriv[2], std::exp(0.75), 1.0e-9, "同上");
    c.Check(res.cert == XM_CERT_UNVERIFIED, "谱逼近误差不可认证 ⇒ cert 为 UNVERIFIED");
    c.Check(res.errEstimateAbs > 0.0, "谱尾指示为正（估计非上界）");
}

/// 负路径与后端不匹配
void RunNegPath(xmt::Case& c)
{
    const double xs[2] = {0.5, 1.0};
    XmDiffOptions opt = {};
    MakeOpts(&opt, static_cast<uint8_t>(XM_DIFF_RICHARDSON), xs, 2);
    double deriv[2] = {kSentinel, kSentinel};
    XmDiffResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    res.deriv = deriv;
    res.derivCap = 2;
    res.n = 2;

    c.Status(XmNumeric_Derivative(nullptr, &EvalSin, nullptr, &res), XM_BAD_PARAM,
             "空选项判坏参数");
    c.Status(XmNumeric_Derivative(&opt, nullptr, nullptr, &res), XM_BAD_PARAM, "空回调判坏参数");
    c.Status(XmNumeric_Derivative(&opt, &EvalSin, nullptr, nullptr), XM_BAD_PARAM,
             "空 result 判坏参数");
    c.Check(deriv[0] == kSentinel, "失败不写 deriv");

    XmDiffOptions badSize = opt;
    badSize.structSize = 11U;
    c.Status(XmNumeric_Derivative(&badSize, &EvalSin, nullptr, &res), XM_BAD_PARAM,
             "structSize 不匹配判坏参数");

    XmDiffOptions badMethod = opt;
    badMethod.method = 55U;
    c.Status(XmNumeric_Derivative(&badMethod, &EvalSin, nullptr, &res), XM_BAD_PARAM,
             "未知后端判坏参数");

    XmDiffOptions badN = opt;
    badN.n = 0;
    c.Status(XmNumeric_Derivative(&badN, &EvalSin, nullptr, &res), XM_BAD_PARAM, "点数非正判坏参数");

    XmDiffOptions noX = opt;
    noX.x = nullptr;
    c.Status(XmNumeric_Derivative(&noX, &EvalSin, nullptr, &res), XM_BAD_PARAM, "空求导点判坏参数");

    /* 容量不足 ⇒ XM_OVERFLOW 并写需求数 */
    XmDiffResult small = res;
    small.derivCap = 1;
    small.n = 0;
    c.Status(XmNumeric_Derivative(&opt, &EvalSin, nullptr, &small), XM_OVERFLOW, "容量不足判溢出");
    c.Check(small.n == 2, "溢出时写入所需元素数");

    /* 后端与入口不匹配：明确拒绝，不静默换后端 */
    XmDiffOptions cs = opt;
    cs.method = static_cast<uint8_t>(XM_DIFF_COMPLEX_STEP);
    c.Status(XmNumeric_Derivative(&cs, &EvalSin, nullptr, &res), XM_UNSUPPORTED,
             "实值入口请求复步长 ⇒ 判不支持");
    c.Status(XmNumeric_DerivativeC(&opt, &EvalComplexSquare, nullptr, &res), XM_UNSUPPORTED,
             "复值入口请求非复步长后端 ⇒ 判不支持");

    /* 回调失败原样传播 */
    c.Status(XmNumeric_Derivative(&opt, &EvalFail, nullptr, &res), XM_BAD_PARAM,
             "回调失败原样传播");
}

/// 出参的失败契约（22 篇 §3.1）：失败路径**一个字节都不写**调用方出参
/// @note 触发方式是**回调真的给出非有限值** ⇒ 库因此真的返回 `XM_NUMERIC`
///       ⇒ **不是**注入返回码（不伪造返回码、不塞假失败）。
/// @note 比较用 `xmt::UlpDistance(...) == 0`（逐位相同）⇒ **无容差**；来源：
///       22 篇 §3.1 的判据是「出参保持调用方原值」⇒ 字节级等同，不是数值近似。
/// @note ★ **修前读数**：Richardson 与复步长两条路径在失败时会留下**半成品**
///       （第 0 个元素是新值、第 1 个元素仍是哨兵）⇒ 本组断言是这两处的
///       **缺陷回归锚**；Chebyshev 路径的可达失败落在**第 0 个元素**上
///       （拟合区间对称 ⇒ 谱值在两端同量级 ⇒ 首个分量就非有限）⇒ 修前亦不留
///       半成品 ⇒ 那一条是**契约断言**（不是缺陷回归锚），已在注释里写明。
void RunOutParamContract(xmt::Case& c)
{
    /* ── ① Richardson 后端（`XmNumeric_Derivative`） ── */
    {
        const double xs[2] = {0.5, 1.0};
        XmDiffOptions opt = {};
        MakeOpts(&opt, static_cast<uint8_t>(XM_DIFF_RICHARDSON), xs, 2);
        opt.levels = 4;
        double deriv[2] = {SentinelAt(0), SentinelAt(1)};
        XmDiffResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
        res.deriv = deriv;
        res.derivCap = 2;
        res.n = 2;
        res.err.abs = 1.5;
        res.err.rel = 2.5;
        res.errEstimateAbs = 3.5;
        res.cert = XM_CERT_BOUNDED;
        c.Status(XmNumeric_Derivative(&opt, &EvalSinInfTail, nullptr, &res), XM_NUMERIC,
                 "Richardson：回调给出非有限值 ⇒ 判数值失效");
        c.Check(Exact(deriv[0], SentinelAt(0)) && Exact(deriv[1], SentinelAt(1)),
                "Richardson：失败后 deriv 逐位等于调用方原值（22 篇 §3.1；无容差：ULP 距离 = 0）");
        c.Check(Exact(res.err.abs, 1.5) && Exact(res.err.rel, 2.5) &&
                    Exact(res.errEstimateAbs, 3.5) && (res.cert == XM_CERT_BOUNDED),
                "Richardson：失败后 err / errEstimateAbs / cert 逐位不变（22 篇 §3.1；无容差：ULP 距离 = 0）");
    }

    /* ── ② 复步长后端（`XmNumeric_DerivativeC`） ── */
    {
        const double xs[2] = {0.5, 1.0};
        XmDiffOptions opt = {};
        MakeOpts(&opt, static_cast<uint8_t>(XM_DIFF_COMPLEX_STEP), xs, 2);
        double deriv[2] = {SentinelAt(0), SentinelAt(1)};
        XmDiffResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
        res.deriv = deriv;
        res.derivCap = 2;
        res.n = 2;
        res.err.abs = 4.5;
        res.err.rel = 5.5;
        res.errEstimateAbs = 6.5;
        res.cert = XM_CERT_BOUNDED;
        c.Status(XmNumeric_DerivativeC(&opt, &EvalComplexInfTail, nullptr, &res), XM_NUMERIC,
                 "复步长：回调给出非有限值 ⇒ 判数值失效");
        c.Check(Exact(deriv[0], SentinelAt(0)) && Exact(deriv[1], SentinelAt(1)),
                "复步长：失败后 deriv 逐位等于调用方原值（22 篇 §3.1；无容差：ULP 距离 = 0）");
        c.Check(Exact(res.err.abs, 4.5) && Exact(res.err.rel, 5.5) &&
                    Exact(res.errEstimateAbs, 6.5) && (res.cert == XM_CERT_BOUNDED),
                "复步长：失败后 err / errEstimateAbs / cert 逐位不变（22 篇 §3.1；无容差：ULP 距离 = 0）");
    }

    /* ── ③ Chebyshev 拟合后端（`XmNumeric_Derivative`） ──
     * ⚠ **契约断言**（非缺陷回归锚）：谱路径的可达失败落在**第 0 个分量**上 ⇒
     *    修前亦不留半品 ⇒ 本条锁的是「失败不写任何出参」这条契约本身。 */
    {
        const double xs[3] = {-1.0e-300, 0.0, 1.0e-300};
        XmDiffOptions opt = {};
        MakeOpts(&opt, static_cast<uint8_t>(XM_DIFF_CHEBYSHEV), xs, 3);
        opt.chebNodes = 8;
        double deriv[3] = {SentinelAt(0), SentinelAt(1), SentinelAt(2)};
        XmDiffResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
        res.deriv = deriv;
        res.derivCap = 3;
        res.n = 3;
        c.Status(XmNumeric_Derivative(&opt, &EvalHuge, nullptr, &res), XM_NUMERIC,
                 "Chebyshev：谱导数溢出 ⇒ 判数值失效");
        c.Check(Exact(deriv[0], SentinelAt(0)) && Exact(deriv[1], SentinelAt(1)) &&
                    Exact(deriv[2], SentinelAt(2)),
                "Chebyshev：失败后 deriv 逐位等于调用方原值（22 篇 §3.1；无容差：ULP 距离 = 0）");
    }
}

} /* namespace */

int XmTest_NumericDifferentiate_Run(void)
{
    xmt::Case c;
    RunComplexStep(c);
    RunRichardson(c);
    RunChebyshevFit(c);
    RunNegPath(c);
    RunOutParamContract(c);
    return c.Report("NumericDifferentiate");
}
