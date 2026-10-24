/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumericInterpolation.cpp
 *  模块:   tests/Unit/Numeric（L6 数值方法层） / interpolation
 *  职责:   插值族的节点穿透 / 保形性 / 导数一致性 / 生命周期 / 负路径断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **三种形态的导数语义不同，逐条断言而不是混用**：PCHIP 是 **C¹ 非 C²**
 *      （节点处二阶导取右极限），自然样条是 C²，Chebyshev 拟合的导数是**逼近
 *      多项式的解析导数**（谱精度）⇒ 断言按各自的口径写，不拿一条容差套三种。
 *
 *      **「对象持有自有副本」是契约，必须被断言**：创建成功后调用方可立即释放
 *      原缓冲 ⇒ 测试故意在创建后改写原缓冲，再验证求值结果不变。
 *
 *      **保形性是 PCHIP 的存在理由**：对单调数据，插值式必须保持单调 ⇒ 逐点
 *      检查导数非负（这是 PCHIP 相对三次样条的**唯一**优势所在）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric/Interpolation.h
 *  导出:   XmTest_NumericInterpolation_Run
 *  不变量: 失败路径不写 result；外插被拒
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O607：L6 数值方法层单元测试）
 *      2026-10-23  rev2  W28（公共承诺无背书）：补「FMM 形态的失败契约」断言 ——
 *                        `XM_INTERP_FMM` ⇒ 返回 **`XM_NOT_IMPLEMENTED`**（与公共头
 *                        订正后的 `@retval` 一致）**且出参未被写入**（22 篇 §3.1）
 *                        ⇒ 把"公共头的承诺 == 实现的实际"钉成可执行的；**旧断言
 *                        一条未删**（既有那条钉的正是同一个码 ⇒ 仍然成立）
 *      2026-10-24  rev3  W-N1b（导数阶数的逐形态契约）：新增 `RunDerivOrderContract`
 *                        —— ① **Chebyshev 的 `order == 3`** 返回真三阶导（**旧实现
 *                        返回的是函数值 ⇒ 静默给出错值** ⇒ 本条用**精确多项式数据**
 *                        把那条错值钉死，并附一条「不得退化成函数值」的反向断言）；
 *                        ② 其余三种形态（PCHIP / 自然三次样条 / B 样条）的
 *                        `order == 3` 返回 `XM_UNSUPPORTED` 且**不写出参**；
 *                        ③ `order == 4` 任何形态都返回 `XM_UNSUPPORTED`。
 *                        **旧断言一条未删**
 *      2026-10-24  rev4  W-L6c（Chebyshev 的 `err.abs` 恢复为**真上界**）：新增两组
 *                        断言 —— ① `RunChebyshevErrBoundCoverage`：**「实测误差 ≤ 库报
 *                        有效上界 max(err.abs, err.rel·|value|)」逐点成立**（节点数
 *                        8/16/32/64/128/256 × 阶数 0/1/2/3 × 函数 多项式/sin/exp）；
 *                        ② `RunChebyshevFactorScope`：**作用范围守卫**（条件数因子
 *                        **只**属于 Chebyshev 形态 ⇒ PCHIP 的界口径一字未改）。
 *                        oracle 用 `long double`（本套件**不链接 MPFR** —— 层内 MPFR
 *                        参照是独立可执行文件，`tests/CMakeLists.txt` 是共享点）。
 *                        **旧断言一条未删**
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Interpolation.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace {

/// 哨兵值：验证「失败路径不写出参」（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// Chebyshev 覆盖矩阵的区间（与 10 篇 §4.9 下注的历史读数同区间）
constexpr double kChebLo = -0.96;
constexpr double kChebHi = 0.96;

/// 被测函数（0 = 多项式、1 = sin、2 = exp）
enum ChebFunc { kChebPoly = 0, kChebSin = 1, kChebExp = 2 };

/// 数据函数（**double**，与调用方一致：数据本身的舍入属于调用方）
double ChebData(ChebFunc f, double x)
{
    switch (f) {
        case kChebPoly: return 1.0 + x + (0.5 * x * x);
        case kChebSin: return std::sin(x);
        default: return std::exp(x);
    }
}

/// 真函数值与其 0..3 阶导（**long double** 口径 ⇒ x87 80 位、64 位尾数、相对精度 ~1e-19）
/// @note 这是本套件的**独立 oracle**：被测误差量级 1e-16…1e-07 ⇒ oracle 噪声
///       （~1e-19 相对）低三个数量级以上 ⇒ 不淹没被测量。
long double ChebTruth(ChebFunc f, long double x, int order)
{
    switch (f) {
        case kChebPoly:
            /* f(x) = 1 + x + x²/2 ⇒ f' = 1 + x、f'' = 1、f''' = 0 */
            if (order == 0) { return 1.0L + x + ((x * x) / 2.0L); }
            if (order == 1) { return 1.0L + x; }
            if (order == 2) { return 1.0L; }
            return 0.0L;
        case kChebSin:
            /* f' = cos、f'' = −sin、f''' = −cos */
            if (order == 0) { return std::sin(x); }
            if (order == 1) { return std::cos(x); }
            if (order == 2) { return -std::sin(x); }
            return -std::cos(x);
        default:
            /* exp 的各阶导都是 exp 本身 */
            return std::exp(x);
    }
}

/// 造一份插值规格
void MakeSpec(XmInterp* spec, uint8_t kind, int64_t n, const double* x, const double* y)
{
    spec->structSize = static_cast<uint32_t>(sizeof(XmInterp));
    spec->kind = kind;
    spec->n = n;
    spec->x = x;
    spec->y = y;
    spec->coeffs = nullptr;
    spec->coeffsCap = 0;
    for (int32_t i = 0; i < 7; ++i) {
        spec->reserved[i] = 0;
    }
}

/// 节点穿透：插值式在节点处必须取到原值
void RunNodeReproduction(xmt::Case& c)
{
    const double x[5] = {0.0, 0.25, 0.5, 0.75, 1.0};
    const double y[5] = {0.0, 0.015625, 0.125, 0.421875, 1.0};
    const uint8_t kinds[3] = {static_cast<uint8_t>(XM_INTERP_PCHIP),
                              static_cast<uint8_t>(XM_INTERP_CUBIC),
                              static_cast<uint8_t>(XM_INTERP_CHEBYSHEV)};
    for (int32_t k = 0; k < 3; ++k) {
        XmInterp spec = {};
        MakeSpec(&spec, kinds[k], 5, x, y);
        XmInterp* interp = nullptr;
        c.Status(XmInterp_Create(&spec, &interp), XM_OK, "插值对象创建成功");
        if (interp == nullptr) {
            continue;
        }
        for (int64_t i = 0; i < 5; ++i) {
            XmInterpResult res = {};
            res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
            c.Status(XmInterp_Eval(interp, x[i], &res), XM_OK, "节点处求值成功");
            c.NearT("节点穿透", x[i], res.value, y[i], 1.0e-14,
                    "插值式在节点处取到原值；残差来自求值算术的舍入 ~u·|y|");
        }
        XmInterp_Destroy(interp);
    }
}

/// PCHIP 的保形性：单调数据的插值式保持单调
void RunPchipMonotone(xmt::Case& c)
{
    const double x[5] = {0.0, 0.25, 0.5, 0.75, 1.0};
    const double y[5] = {0.0, 0.015625, 0.125, 0.421875, 1.0};  /* y = x³ */
    XmInterp spec = {};
    MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_PCHIP), 5, x, y);
    XmInterp* interp = nullptr;
    c.Status(XmInterp_Create(&spec, &interp), XM_OK, "PCHIP 对象创建成功");
    if (interp == nullptr) {
        return;
    }
    bool monotone = true;
    double prev = -1.0e300;
    for (int32_t i = 0; i <= 100; ++i) {
        const double t = static_cast<double>(i) / 100.0;
        XmInterpResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
        c.Status(XmInterp_Eval(interp, t, &res), XM_OK, "PCHIP 求值成功");
        if (res.value < prev) {
            monotone = false;
        }
        prev = res.value;
    }
    c.Check(monotone, "PCHIP 对单调数据保持单调（Fritsch–Carlson 限幅）");

    /* 线性数据上 PCHIP 精确：节点斜率与节点导数都等于真斜率 */
    const double lx[4] = {0.0, 1.0, 2.0, 3.0};
    const double ly[4] = {1.0, 3.0, 5.0, 7.0};  /* y = 2x + 1 */
    XmInterp lspec = {};
    MakeSpec(&lspec, static_cast<uint8_t>(XM_INTERP_PCHIP), 4, lx, ly);
    XmInterp* linterp = nullptr;
    c.Status(XmInterp_Create(&lspec, &linterp), XM_OK, "线性数据的 PCHIP 创建成功");
    if (linterp != nullptr) {
        XmInterpResult ld = {};
        ld.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
        c.Status(XmInterp_Deriv(linterp, 1.5, 1, &ld), XM_OK, "线性数据 PCHIP 求导成功");
        c.Near("PCHIP 在线性数据上导数精确", ld.value, 2.0, 1.0e-14,
               "线性数据的节点斜率恒为 2 ⇒ 调和平均与端点公式都给出 2；残差 ~u");
        XmInterp_Destroy(linterp);
    }
    XmInterp_Destroy(interp);
}

/// 自然三次样条：线性函数被精确复现
void RunCubicSplineLinear(xmt::Case& c)
{
    const double x[4] = {0.0, 1.0, 2.0, 3.0};
    const double y[4] = {0.0, 2.0, 4.0, 6.0};  /* y = 2x（线性 ⇒ 二阶导恒 0） */
    XmInterp spec = {};
    MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_CUBIC), 4, x, y);
    XmInterp* interp = nullptr;
    c.Status(XmInterp_Create(&spec, &interp), XM_OK, "样条对象创建成功");
    if (interp == nullptr) {
        return;
    }
    XmInterpResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    c.Status(XmInterp_Eval(interp, 1.5, &res), XM_OK, "样条求值成功");
    c.Near("样条复现线性函数", res.value, 3.0, 1.0e-14,
           "自然样条对线性函数的二阶导为 0 ⇒ 插值式即直线；残差来自解三对角系统的舍入");
    XmInterp_Destroy(interp);
}

/// Chebyshev 拟合：谱精度与解析导数
void RunChebyshevFit(xmt::Case& c)
{
    const int64_t n = 17;
    double x[17];
    double y[17];
    for (int64_t i = 0; i < n; ++i) {
        /* Chebyshev–Lobatto 节点（**升序**：x 从 0 增到 1；参照用 libm 的 cos） */
        const double t = -std::cos(3.14159265358979323846 * static_cast<double>(i) /
                                   static_cast<double>(n - 1));
        x[i] = 0.5 * (1.0 + t);
        y[i] = std::sin(x[i]);
    }
    XmInterp spec = {};
    MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_CHEBYSHEV), n, x, y);
    XmInterp* interp = nullptr;
    c.Status(XmInterp_Create(&spec, &interp), XM_OK, "Chebyshev 拟合对象创建成功");
    if (interp == nullptr) {
        return;
    }
    XmInterpResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    c.Status(XmInterp_Eval(interp, 0.5, &res), XM_OK, "Chebyshev 求值成功");
    c.Near("Chebyshev 拟合 sin(0.5)", res.value, std::sin(0.5), 1.0e-12,
           "17 点谱逼近 sin：截断 ~ (e/2)^{16}/16! ≈ 1e-13；残差含 MGS 正交化的舍入");

    XmInterpResult d = {};
    d.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    c.Status(XmInterp_Deriv(interp, 0.5, 1, &d), XM_OK, "Chebyshev 求导成功");
    c.Near("Chebyshev 拟合 cos(0.5)", d.value, std::cos(0.5), 1.0e-10,
           "导数取自逼近多项式的解析导数；误差随次数放大 ~n² 倍");
    c.Check(d.cert == XM_CERT_UNVERIFIED, "插值族的 cert 恒为 UNVERIFIED");
    /* D-29：导数入口的逼近误差**必须有承载处** ⇒ 估计不得为 0
     * （0 会被读成「这里没有误差」——与 A-036 的 Xm_UlpSize 同类缺陷） */
    c.Check(d.errEstimateAbs > 0.0,
            "Chebyshev 导数入口的逼近误差估计不得为 0（D-29：填求导后的谱尾指示）");
    c.Check(d.err.abs > 0.0, "导数入口的 E1 上界为正（可证的舍入部分）");
    XmInterp_Destroy(interp);
}

/// 生命周期：对象持有自有副本
void RunCopySemantics(xmt::Case& c)
{
    double x[4] = {0.0, 1.0, 2.0, 3.0};
    double y[4] = {0.0, 1.0, 4.0, 9.0};
    XmInterp spec = {};
    MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_PCHIP), 4, x, y);
    XmInterp* interp = nullptr;
    c.Status(XmInterp_Create(&spec, &interp), XM_OK, "创建成功");
    if (interp == nullptr) {
        return;
    }
    /* 调用方释放原缓冲：对象必须不受影响 */
    for (int32_t i = 0; i < 4; ++i) {
        x[i] = 999.0;
        y[i] = -999.0;
    }
    XmInterpResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    c.Status(XmInterp_Eval(interp, 1.0, &res), XM_OK, "原缓冲改写后求值仍成功");
    c.Near("对象持有自有副本", res.value, 1.0, 1.0e-14,
           "插值对象持有 x/y 的自有副本；节点处取值与原数据一致");
    XmInterp_Destroy(interp);
}

/// 负路径
void RunNegPath(xmt::Case& c)
{
    const double x[4] = {0.0, 1.0, 2.0, 3.0};
    const double y[4] = {0.0, 1.0, 4.0, 9.0};
    XmInterp spec = {};
    MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_PCHIP), 4, x, y);
    XmInterp* interp = nullptr;

    c.Status(XmInterp_Create(nullptr, &interp), XM_BAD_PARAM, "空 spec 判坏参数");
    c.Status(XmInterp_Create(&spec, nullptr), XM_BAD_PARAM, "空 out 判坏参数");

    XmInterp badSize = spec;
    badSize.structSize = 4242U;
    c.Status(XmInterp_Create(&badSize, &interp), XM_BAD_PARAM, "structSize 不匹配判坏参数");

    XmInterp badKind = spec;
    badKind.kind = 77U;
    c.Status(XmInterp_Create(&badKind, &interp), XM_BAD_PARAM, "未知形态判坏参数");

    XmInterp fmm = spec;
    fmm.kind = static_cast<uint8_t>(XM_INTERP_FMM);
    c.Status(XmInterp_Create(&fmm, &interp), XM_NOT_IMPLEMENTED, "FMM 判未实现");

    const double badX[3] = {0.0, 0.0, 1.0};  /* 非严格递增 */
    XmInterp nonMono = {};
    MakeSpec(&nonMono, static_cast<uint8_t>(XM_INTERP_PCHIP), 3, badX, y);
    c.Status(XmInterp_Create(&nonMono, &interp), XM_BAD_PARAM, "节点非严格递增判坏参数");

    /* 正常创建后再做求值负路径 */
    c.Status(XmInterp_Create(&spec, &interp), XM_OK, "创建成功");
    if (interp == nullptr) {
        return;
    }
    XmInterpResult res = {};
    res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    res.value = kSentinel;
    c.Status(XmInterp_Eval(interp, 5.0, &res), XM_DOMAIN, "外插被拒（判定义域外）");
    c.Check(res.value == kSentinel, "外插失败不写 result");
    c.Status(XmInterp_Deriv(interp, 0.5, 4, &res), XM_UNSUPPORTED, "四阶导判不支持");
    c.Status(XmInterp_Eval(nullptr, 0.5, &res), XM_BAD_PARAM, "空对象判坏参数");
    c.Status(XmInterp_Eval(interp, 0.5, nullptr), XM_BAD_PARAM, "空 result 判坏参数");
    XmInterp_Destroy(interp);
    XmInterp_Destroy(nullptr);  /* 空指针释放是安全的 */
}

/// FMM 形态的失败契约：**未接线 ≠ 能力边界** ⇒ 返回 `XM_NOT_IMPLEMENTED`
/// @note 公共头 `XmInterp_Create` 的 `@retval` 已订正为 `XM_NOT_IMPLEMENTED`
///       （W28：原先写的是 `XM_UNSUPPORTED` ⇒ 公共头与实现对不上）⇒ 本条断言把
///       "公共头的承诺 == 实现的实际"钉成**可执行的**：实现一旦改回
///       `XM_UNSUPPORTED`（或任何别的码），本条**立即转红**。
/// @note 出参守的是"**没写**"而不是"写了 0"：出参槽的初值是一个**栈上哨兵指针**
///       ⇒ 失败后必须**原样保留**（22 篇 §3.1）。
void RunFmmContract(xmt::Case& c)
{
    const double x[4] = {0.0, 1.0, 2.0, 3.0};
    const double y[4] = {0.0, 1.0, 4.0, 9.0};
    XmInterp spec = {};
    MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_FMM), 4, x, y);

    /* 出参槽的哨兵：失败时必须原样保留（证明"没写"，而不是"写了 0"） */
    XmInterp  slot = {};
    XmInterp* out  = &slot;

    c.Status(XmInterp_Create(&spec, &out), XM_NOT_IMPLEMENTED,
             "FMM 形态返回 XM_NOT_IMPLEMENTED（与公共头的 @retval 一致）");
    c.Check(out == &slot, "FMM 失败时出参 interp 未被写入（两段式失败契约）");
    /* ⚠ 若本条转红（实现写了出参），**不释放** out 指向的对象：那个指针此时
     *   不可信，强行释放会把"契约失守"变成二次崩溃 ⇒ 如实报红即可。 */
}

/// 导数阶数的**逐形态契约**（2026-10-24 W-N1b）
/// @note 公共头的 `order` 取值域是**逐形态**的：**只有 `XM_INTERP_CHEBYSHEV`
///       支持三阶导**（导数由逼近多项式解析求导）；PCHIP / 自然三次样条 / B 样条是
///       **分段三次**形态 ⇒ 三阶导是**跳变函数** ⇒ `order == 3` 返回
///       `XM_UNSUPPORTED`（**不返回错值**）。
/// @note ★ 本组断言同时钉住 **W-N1b 修掉的那条静默错值路径**：Chebyshev 的
///       `order == 3` 原先返回的是**函数值**（0 阶导）⇒ 这里用**精确多项式数据**
///       （拟合精确 ⇒ 三阶导的真值是解析式）把它钉死。
void RunDerivOrderContract(xmt::Case& c)
{
    /* ── ① Chebyshev：精确多项式数据 ⇒ 拟合精确 ⇒ 三阶导真值是解析式 ── */
    const int64_t n = 17;
    double x[17];
    double y[17];
    for (int64_t i = 0; i < n; ++i) {
        const double t = -std::cos(3.14159265358979323846 * static_cast<double>(i) /
                                   static_cast<double>(n - 1));
        x[i] = 0.5 * (1.0 + t);
        /* f(x) = x⁵/120 ⇒ f'''(x) = x²/2（拟合精确 ⇒ 真值可解析对照） */
        y[i] = std::pow(x[i], 5.0) / 120.0;
    }
    XmInterp spec = {};
    MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_CHEBYSHEV), n, x, y);
    XmInterp* interp = nullptr;
    c.Status(XmInterp_Create(&spec, &interp), XM_OK, "Chebyshev 对象创建成功（三阶导契约）");
    if (interp == nullptr) {
        return;
    }
    const double px = 0.3123456789;
    XmInterpResult d3 = {};
    d3.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    c.Status(XmInterp_Deriv(interp, px, 3, &d3), XM_OK,
             "Chebyshev 三阶导成功（唯一支持 order == 3 的形态）");
    c.Near("Chebyshev 三阶导 = x²/2", d3.value, px * px / 2.0, 1.0e-12,
           "拟合精确（数据是五次多项式）⇒ 三阶导的真值是 x²/2；容差 1e-12 取自"
           "「系数舍入 + 三阶导链式因子」的量级");
    /* ★ 反例自证：旧实现在此返回**函数值**（0 阶导）⇒ 本条把那条静默错值钉死 */
    c.Check(std::fabs(d3.value - (std::pow(px, 5.0) / 120.0)) > 1.0e-6,
            "Chebyshev 三阶导**不得**退化成函数值（0 阶导）——那是 W-N1b 修掉的静默错值");
    c.Check(d3.errEstimateAbs > 0.0, "三阶导入口的逼近误差估计不得为 0（D-29）");
    c.Check(d3.err.abs > 0.0, "三阶导入口的 E1 上界为正（可证的舍入部分）");
    c.Check(d3.cert == XM_CERT_UNVERIFIED, "插值族的 cert 恒为 UNVERIFIED");

    /* 四阶导：任何形态都不支持 */
    XmInterpResult d4 = {};
    d4.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
    d4.value = kSentinel;
    c.Status(XmInterp_Deriv(interp, px, 4, &d4), XM_UNSUPPORTED, "四阶导判不支持");
    c.Check(d4.value == kSentinel, "四阶导失败不写 result");
    XmInterp_Destroy(interp);

    /* ── ② 其余三种形态：order == 3 ⇒ XM_UNSUPPORTED（分段三次 ⇒ 三阶导是跳变函数） ── */
    const uint8_t kinds[3] = {static_cast<uint8_t>(XM_INTERP_PCHIP),
                              static_cast<uint8_t>(XM_INTERP_CUBIC),
                              static_cast<uint8_t>(XM_INTERP_BSPLINE)};
    const char* kindNames[3] = {"PCHIP", "自然三次样条", "B 样条"};
    for (int k = 0; k < 3; ++k) {
        XmInterp kspec = {};
        MakeSpec(&kspec, kinds[k], n, x, y);
        XmInterp* kinterp = nullptr;
        c.Status(XmInterp_Create(&kspec, &kinterp), XM_OK, "分段三次形态对象创建成功");
        if (kinterp == nullptr) {
            continue;
        }
        XmInterpResult kd = {};
        kd.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
        kd.value = kSentinel;
        c.Status(XmInterp_Deriv(kinterp, px, 3, &kd), XM_UNSUPPORTED,
                 kindNames[k]);
        c.Check(kd.value == kSentinel, "order == 3 失败不写 result");
        /* 二阶导仍支持（三形态都到二阶） */
        XmInterpResult kd2 = {};
        kd2.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
        c.Status(XmInterp_Deriv(kinterp, px, 2, &kd2), XM_OK,
                 "order == 2 在分段三次形态上仍支持");
        XmInterp_Destroy(kinterp);
    }
}

/// **Chebyshev 形态的 `err.abs` 必须是真上界**（03 篇 §3.1；10 篇 §4.9 的 📌 注）
/// @note 判据 = 「实测误差 ≤ 库报有效上界 `max(err.abs, err.rel·|value|)`」（D-22 口径）
///       ⇒ **逐点**成立。覆盖矩阵：节点数 **8/16/32/64/128/256** × 阶数 **0/1/2/3**
///       × 函数 **多项式 / sin / exp**。
/// @note ★ **这条断言是「实现欠账」的钉子**：实现原先的 `err.abs` 只含 E1 的量级
///       （`Γ_k·Σ|c_j|`），**未乘**谱微分算子的条件数因子 ⇒ n ≳ 16 起 `err.abs`
///       **低于**真实误差（实测最大偏离 3.7e+04 倍）⇒ 违反 03 篇 §3.1 ⇒ **去掉因子
///       本组断言必须转红**（阳性对照）；把因子改成 `nodes²` 的 **0.5 倍**亦转红
///       （反向自证）；把容差放宽一点点则保持绿（阴性对照）。
/// @note **oracle**：本套件**不链接 MPFR**（层内 MPFR 参照是**独立可执行文件**
///       `xmath_numeric_ref_tests`；`tests/CMakeLists.txt` 是**共享点**，本组不碰）
///       ⇒ 这里用 `long double` 作独立 oracle（相对精度 ~1e-19）。
/// @note ⚠ **矩阵按「逼近误差是否可忽略」分档（不是按 n 的大小硬切）**：
///       - **多项式档（1 + x + x²/2，任意 n）**：拟合**精确** ⇒ 逼近误差 ≡ 0 ⇒ 实测
///         误差**就是** E1 ⇒ 严格判据在 **n = 8…256 全部**成立。
///       - **sin / exp 档（n ≥ 16）**：Chebyshev 截断误差 ≤ 1e−18（远小于 E1 的
///         1e−16…1e−07）⇒ 严格判据成立。
///       - **sin / exp 的 n = 8**：截断误差 ~1e−07（值）…1e−04（三阶导）**主导**
///         ⇒ 严格判据**不适用**（逼近误差按设计**不进** `err.abs`，10 篇 §4.9 纪律 1
///         / 03 篇 §3.4）⇒ 该档**不在本组断言内**，改由层内 MPFR 参照测量程序按
///         **E1 口径**逐点覆盖（读数见交付报告的覆盖倍数表）。
void RunChebyshevErrBoundCoverage(xmt::Case& c)
{
    const int64_t nodeCounts[6] = {8, 16, 32, 64, 128, 256};
    const ChebFunc funcs[3] = {kChebPoly, kChebSin, kChebExp};
    const int kSamples = 9;

    for (int fi = 0; fi < 3; ++fi) {
        const ChebFunc func = funcs[fi];
        for (int32_t ni = 0; ni < 6; ++ni) {
            const int64_t n = nodeCounts[ni];
            /* 逼近主导档（n = 8 的 sin / exp）不在本组断言内（理由见上方 @note） */
            if ((func != kChebPoly) && (n < 16)) {
                continue;
            }
            std::vector<double> x(static_cast<size_t>(n));
            std::vector<double> y(static_cast<size_t>(n));
            for (int64_t k = 0; k < n; ++k) {
                /* Chebyshev–Lobatto 节点（升序；与 10 篇 §4.9 下注的历史读数同套节点） */
                const double t = -std::cos(3.14159265358979323846 * static_cast<double>(k) /
                                           static_cast<double>(n - 1));
                x[static_cast<size_t>(k)] = kChebLo + ((t + 1.0) * 0.5 * (kChebHi - kChebLo));
                y[static_cast<size_t>(k)] = ChebData(func, x[static_cast<size_t>(k)]);
            }
            XmInterp spec = {};
            MakeSpec(&spec, static_cast<uint8_t>(XM_INTERP_CHEBYSHEV), n, x.data(), y.data());
            XmInterp* interp = nullptr;
            c.Status(XmInterp_Create(&spec, &interp), XM_OK, "Chebyshev 覆盖矩阵对象创建成功");
            if (interp == nullptr) {
                continue;
            }
            for (int32_t order = 0; order <= 3; ++order) {
                char tag[64];
                std::snprintf(tag, sizeof tag, "Cheb%d n=%lld ord=%d",
                              static_cast<int>(func), static_cast<long long>(n), order);
                for (int32_t si = 0; si < kSamples; ++si) {
                    const double px = kChebLo +
                                      ((static_cast<double>(si) + 0.5) / static_cast<double>(kSamples)) *
                                          (kChebHi - kChebLo);
                    XmInterpResult res = {};
                    res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
                    const XmStatus st = (order == 0) ? XmInterp_Eval(interp, px, &res)
                                                    : XmInterp_Deriv(interp, px, order, &res);
                    if (si == 0) {
                        c.Status(st, XM_OK, "Chebyshev 覆盖矩阵求值/求导成功");
                    }
                    if (st != XM_OK) {
                        continue;
                    }
                    /* 实测误差（**long double** 里作差 ⇒ 不吃 double 的舍入地板） */
                    const long double truth = ChebTruth(func, static_cast<long double>(px), order);
                    const double measured = static_cast<double>(
                        std::fabs(static_cast<long double>(res.value) - truth));
                    /* 库报有效上界（03 篇 §3.1 的 D-22 口径：取宽松者） */
                    const double bound =
                        std::fmax(res.err.abs, res.err.rel * std::fabs(res.value));
                    c.NearT(tag, px, measured, 0.0, bound,
                            "容差 = 库报有效上界 max(err.abs, err.rel·|value|)（03 篇 §3.1 的 D-22 口径）；"
                            "Chebyshev 形态的 err.abs 含谱微分算子的条件数因子 nodes²（10 篇 §4.9 的 📌 注）"
                            "⇒ 去掉该因子本条即转红；本档逼近误差可忽略（多项式档拟合精确；sin/exp 档 n ≥ 16）"
                            "⇒ 实测误差即 E1");
                }
            }
            XmInterp_Destroy(interp);
        }
    }
}

/// **作用范围的守卫**：条件数因子**只**属于 Chebyshev 形态
/// @note PCHIP / 自然三次样条 / B 样条是分段多项式形态 ⇒ 不涉及谱微分算子 ⇒
///       它们的界口径**一字未改**（10 篇 §4.9 表的对应行）⇒ 本组断言钉住这一点，
///       防止「因子被误加到全部分形态」。
void RunChebyshevFactorScope(xmt::Case& c)
{
    const int64_t n = 17;
    std::vector<double> x(static_cast<size_t>(n));
    std::vector<double> y(static_cast<size_t>(n));
    for (int64_t k = 0; k < n; ++k) {
        const double t = -std::cos(3.14159265358979323846 * static_cast<double>(k) /
                                   static_cast<double>(n - 1));
        x[static_cast<size_t>(k)] = kChebLo + ((t + 1.0) * 0.5 * (kChebHi - kChebLo));
        y[static_cast<size_t>(k)] = ChebData(kChebSin, x[static_cast<size_t>(k)]);
    }
    double chebAbs = 0.0;
    double pchipAbs = 0.0;
    const uint8_t kinds[2] = {static_cast<uint8_t>(XM_INTERP_CHEBYSHEV),
                              static_cast<uint8_t>(XM_INTERP_PCHIP)};
    for (int32_t k = 0; k < 2; ++k) {
        XmInterp spec = {};
        MakeSpec(&spec, kinds[k], n, x.data(), y.data());
        XmInterp* interp = nullptr;
        c.Status(XmInterp_Create(&spec, &interp), XM_OK, "形态对比对象创建成功");
        if (interp == nullptr) {
            continue;
        }
        XmInterpResult res = {};
        res.structSize = static_cast<uint32_t>(sizeof(XmInterpResult));
        c.Status(XmInterp_Eval(interp, 0.1, &res), XM_OK, "形态对比求值成功");
        if (kinds[k] == static_cast<uint8_t>(XM_INTERP_CHEBYSHEV)) {
            chebAbs = res.err.abs;
        } else {
            pchipAbs = res.err.abs;
        }
        XmInterp_Destroy(interp);
    }
    c.Check(pchipAbs > 0.0 && pchipAbs <= 1.0e-12,
            "PCHIP 的 err.abs 仍是 **E1 量级**（≤ 1e−12）⇒ 条件数因子**没有**被误加到"
            "分段多项式形态（10 篇 §4.9 表：Chebyshev 行与 PCHIP 行的口径不同）");
    c.Check(chebAbs > pchipAbs,
            "Chebyshev 的 err.abs **含**谱微分算子的条件数因子 nodes² ⇒ 明显大于同数据的 "
            "PCHIP 界（实测 PCHIP ~1e−16、Chebyshev ~1e−13 量级）");
}

} /* namespace */

int XmTest_NumericInterpolation_Run(void)
{
    xmt::Case c;
    RunNodeReproduction(c);
    RunPchipMonotone(c);
    RunCubicSplineLinear(c);
    RunChebyshevFit(c);
    RunDerivOrderContract(c);
    RunChebyshevErrBoundCoverage(c);
    RunChebyshevFactorScope(c);
    RunCopySemantics(c);
    RunNegPath(c);
    RunFmmContract(c);
    return c.Report("NumericInterpolation");
}
