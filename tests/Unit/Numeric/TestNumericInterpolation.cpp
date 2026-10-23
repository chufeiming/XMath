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
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Interpolation.h"

#include <cmath>
#include <cstdint>

namespace {

/// 哨兵值：验证「失败路径不写出参」（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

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

} /* namespace */

int XmTest_NumericInterpolation_Run(void)
{
    xmt::Case c;
    RunNodeReproduction(c);
    RunPchipMonotone(c);
    RunCubicSplineLinear(c);
    RunChebyshevFit(c);
    RunCopySemantics(c);
    RunNegPath(c);
    RunFmmContract(c);
    return c.Report("NumericInterpolation");
}
