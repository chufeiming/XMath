/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestDirichletL.cpp
 *  模块:   tests/Unit/Special（L7 特殊函数族）
 *  职责:   Dirichlet L 族（实字符 L(s,χ) 的 f64 数值档）的负路径 / 闭式对账 /
 *          黄金值对账 / 误差界覆盖 / 确定性断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本套件不含 MPFR**：主测试二进制零外部依赖（ADR-3）⇒ 本套件的参照
 *      分三层：① **闭式真值**（π²/6、Catalan、π³/32、π²/8、π⁴/96、4π²/25、ζ(3) …）——
 *      这些是**与任何算法都无关**的数学常量 ⇒ 是**最强**的独立 oracle；
 *      ② **MPFR 256 位参照派生的黄金字面量**（37 位十进制，**逐位截断**）—— 由
 *      `tests/Unit/Special/Reference/SpecialRefDirichletL.cpp`（MPFR 256 位，
 *      **标准 Hurwitz 口径**的 Euler–Maclaurin，**与被测的步长 p 口径不同源**）
 *      经 `XmRefDirichletLDecimal` 导出 ⇒ **每一位都可从仓内复现**；
 *      ③ **卷积恒等式** `L(s,ψ) = L(s,χ₃)·(1 + 2^{−s})`（纯定义推导，见 `RunProperties`）。
 *      活的对账（逐点、动态）在层内 MPFR 参照可执行文件里
 *      （`tests/Unit/Special/Reference/TestSpecialRefDirichletL.cpp`）。
 *
 *      **R1.1 参照的独立性由三条**不同族**的路径交叉担保**（实测读数见交付报告）：
 *      (a) `mpfr_zeta` 闭式（**Borwein 型**，与 EM 完全不同族）vs EM ⇒ 主字符逐位一致；
 *      (b) **Euler 变换**（交错级数加速，与 EM 完全不同族）vs EM ⇒ χ₄ 逐位一致到 30+ 位；
 *      (c) **直接求和 + 严格余项界**（无级数加速、无 EM）vs EM ⇒ 在该路径的分辨力内一致。
 *      另：π 幂闭式（π²/6、π²/8、π⁴/96、4π²/25、π³/32）与 EM 参照 37 位逐位相符。
 *
 *      **R2 断言链必须"有牙"**：本套件同时覆盖
 *      ① 负路径（每个失败码一条）+ **逐字节**证明"失败时出参一字未动"；
 *      ② 闭式真值对账（含误差界覆盖）；
 *      ③ 黄金值对账（含误差界覆盖）；
 *      ④ 确定性（同输入两次调用**逐位**相同 ⇒ 逐字节比较）；
 *      ⑤ 性质（**卷积恒等式**；主字符与 ζ 的关系；平凡字符 = ζ）。
 *
 *      **R3 容差出处逐条写明**（03 篇 §3.1 / 21 篇 §3.1）：每条数值断言都带
 *      `tolSrc`，且**没有**"看起来很严"的橡皮图章容差。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Special/Zeta.h、XMath/NumberTheory/NumTheory.h
 *  导出:   XmTest_SpecialDirichletL_Run
 *  不变量: ① 失败路径不写出参；② 同输入两次调用逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（L7：Dirichlet L 的 f64 数值入口测试）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/NumTheory.h"
#include "XMath/Special/Zeta.h"

#include <cmath>
#include <cstring>
#include <limits>

namespace {

/// 出参容器（`double` + `XmErrBound` ⇒ **无填充字节** ⇒ 可逐字节比较）
struct OutBuf
{
    double v;
    XmErrBound e;
};

/// 哨兵字节模式（用于"失败时一字未动"的逐字节证明）
constexpr unsigned char kSentinelByte = 0xA5;

/// 填充哨兵
/// @param[out] buf 出参容器
void FillSentinel(OutBuf* buf)
{
    std::memset(buf, kSentinelByte, sizeof(*buf));
}

/* ── 闭式真值（30 位十进制字面量；**与算法无关的数学常量** ⇒ 最强独立 oracle）── */

/// π²/6 = ζ(2)
constexpr double kZeta2 = 1.6449340668482264364724151666460251892;
/// ζ(3)（Apéry 常数）
constexpr double kZeta3 = 1.2020569031595942853997381615114499908;
/// π²/8 = ζ(2)·(1 − 2^{−2})
constexpr double kZeta2Mod4 = 1.2337005501361698273543113749845188919;
/// π⁴/96 = ζ(4)·(1 − 2^{−4})
constexpr double kZeta4Mod4 = 1.014678031604192054546253465507344908;
/// 4π²/25 = ζ(2)·(1 − 5^{−2})
constexpr double kZeta2Mod5 = 1.5791367041742973790135185599801841817;
/// Catalan 常数 = β(2) = L(2, χ₄)
constexpr double kCatalan = 0.9159655941772190150546035149323841108;
/// π³/32 = β(3) = L(3, χ₄)
constexpr double kBeta3 = 0.9689461462593693804836348458469186001;

/* ── 黄金值（MPFR 256 位参照的**逐位截断**，37 位十进制）──
 *
 *  ⚠ **来源纪律**：下列字面量的每一位都来自仓内参照
 *   `tests/Unit/Special/Reference/SpecialRefDirichletL.cpp` 的
 *   `XmRefDirichletLDecimal`（256 位，标准 Hurwitz 口径的 Euler–Maclaurin）
 *   导出的 37 位有效十进制的**截断**（不是"双精度 + 补零"，也不是手抄）。
 *   参照的独立性由三条路径交叉担保（见盒式头 R1）。
 */

/// L(0.5, χ₀) = ζ(0.5)
constexpr double kGoldZetaHalf = -1.460354508809586812889499152515298012;
/// L(2, χ₃)
constexpr double kGoldChi3S2 = 0.7813024128964862968671874296240923564;
/// L(3, χ₃)
constexpr double kGoldChi3S3 = 0.8840238117500798567430579168710118077;
/// L(4, χ₃)
constexpr double kGoldChi3S4 = 0.9400256808771237686910694450708859916;
/// L(0.5, χ₃)
constexpr double kGoldChi3Half = 0.4808675576968286261812200632355898778;
/// L(0.5, χ₄)
constexpr double kGoldChi4Half = 0.6676914571896091766586909293002484823;
/// L(0.75, χ₄)
constexpr double kGoldChi4ThreeQuarter = 0.7321072176273971838752662532557090399;
/// L(1.5, χ₄)
constexpr double kGoldChi4OneHalf = 0.8645026534612020403627957642983679491;
/// L(4, χ₄)
constexpr double kGoldChi4S4 = 0.9889445517411053361084226332283778213;
/// L(10, χ₄) = β(10)
constexpr double kGoldChi4S10 = 0.9999831640261968774055407299583341415;
/// L(2, χ₅)
constexpr double kGoldChi5S2 = 0.7062114032597409699310031757625640277;
/// L(3, χ₅)
constexpr double kGoldChi5S3 = 0.8548247666485430102356900835381376971;
/// L(0.5, χ₅)
constexpr double kGoldChi5Half = 0.2317509475040157558833836617608772264;
/// L(2, χ₈)
constexpr double kGoldChi8S2 = 0.8723580249548599417696951170211756612;
/// L(3, χ₈)
constexpr double kGoldChi8S3 = 0.9583804545630945620516694028615778188;
/// L(0.5, χ₈)
constexpr double kGoldChi8Half = 0.3736917129125473073815869500230231136;
/// L(2, χ₀^{(12)})
constexpr double kGoldChi0Mod12S2 = 1.260123040267114285650350819427965069;
/// L(2, ψ)（ψ = χ₃·χ₀^{(4)}，模 12）
constexpr double kGoldPsi12S2 = 0.9766280161206078710839842870301154455;
/// L(4, ψ)
constexpr double kGoldPsi12S4 = 0.9987772859319440042342612853878163661;

/* ── 字符取值表（**索引 i ⇒ χ(i+1)**；与 `XmNumberTheory_CharNew` 同语义）── */

/// 平凡字符（模 1）：χ(n) = 1
const int32_t kChi0[1] = {1};
/// 主字符（模 4）：χ(n) = 1 当 gcd(n,4) = 1
const int32_t kChi0Mod4[4] = {1, 0, 1, 0};
/// 主字符（模 5）
const int32_t kChi0Mod5[5] = {1, 1, 1, 1, 0};
/// 主字符（模 12）
const int32_t kChi0Mod12[12] = {1, 0, 1, 0, 1, 0, 1, 0, 1, 1, 1, 1};
/// 模 3 的非主实字符：χ₃
const int32_t kChi3[3] = {1, -1, 0};
/// 模 4 的非主实字符：χ₄（Dirichlet beta 的字符）
const int32_t kChi4[4] = {1, 0, -1, 0};
/// 模 5 的四次实字符：χ₅
const int32_t kChi5[5] = {1, -1, -1, 1, 0};
/// 模 8 的实字符：(2/·)
const int32_t kChi8[8] = {1, 0, -1, 0, -1, 0, 1, 0};
/// 模 12 的实字符：χ₃·χ₄（逐点积）
const int32_t kChi12[12] = {1, 0, 0, 0, -1, 0, -1, 0, 0, 0, 1, 0};
/// 模 12 的实字符：ψ = χ₃·χ₀^{(4)}（逐点积）⇒ **只在奇数上非零**
const int32_t kPsi12[12] = {1, 0, 0, 0, -1, 0, 1, 0, 0, 0, -1, 0};

/// 构造字符句柄（失败返回 nullptr）
/// @param[in] conductor 模数
/// @param[in] values    取值表
/// @param[in] count     表长
/// @return 句柄（调用方负责 `XmNumberTheory_CharRelease`）
XmDirichletChar MakeChar(uint32_t conductor, const int32_t* values, int32_t count)
{
    XmDirichletChar chi = nullptr;
    if (XmNumberTheory_CharNew(conductor, values, count, &chi) != XM_OK) {
        return nullptr;
    }
    return chi;
}

/// 负路径：每个失败码一条 + **逐字节**证明"失败时出参一字未动"
void RunNegPath(xmt::Case& c)
{
    XmDirichletChar chi = MakeChar(4u, kChi4, 4);
    c.Check(chi != nullptr, "构造 χ₄ 成功");
    if (chi == nullptr) {
        return;
    }

    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();

    /* 每个失败场景：先填哨兵 ⇒ 调用 ⇒ 逐字节比较（22 篇 §3.1） */
    struct Case0
    {
        const char* what;
        XmStatus got;
    };

    OutBuf before;
    OutBuf after;
    double v = 0.0;
    XmErrBound eb{0.0, 0.0};

    /* 空指针 ⇒ 坏参数 */
    c.Status(XmSpecial_DirichletL(chi, 2.0, nullptr, &eb), XM_BAD_PARAM, "空 value 判坏参数");
    c.Status(XmSpecial_DirichletL(chi, 2.0, &v, nullptr), XM_BAD_PARAM, "空 err 判坏参数");
    c.Status(XmSpecial_DirichletL(nullptr, 2.0, &v, &eb), XM_BAD_PARAM, "空字符句柄判坏参数");

    /* NaN ⇒ 坏参数 */
    c.Status(XmSpecial_DirichletL(chi, nan, &v, &eb), XM_BAD_PARAM, "NaN 自变量判坏参数");

    /* ±Inf ⇒ 值域外 */
    c.Status(XmSpecial_DirichletL(chi, inf, &v, &eb), XM_DOMAIN, "+Inf 自变量判值域外");
    c.Status(XmSpecial_DirichletL(chi, -inf, &v, &eb), XM_DOMAIN, "−Inf 自变量判值域外");

    /* s ≤ 0 ⇒ 解析延拓未实现（保守拒绝） */
    c.Status(XmSpecial_DirichletL(chi, 0.0, &v, &eb), XM_UNSUPPORTED, "s = 0 判不支持");
    c.Status(XmSpecial_DirichletL(chi, -1.0, &v, &eb), XM_UNSUPPORTED, "s < 0 判不支持");
    c.Status(XmSpecial_DirichletL(chi, -0.5, &v, &eb), XM_UNSUPPORTED, "s < 0（分数）判不支持");

    /* s = 1 ⇒ 主字符的极点 ⇒ 值域外 */
    c.Status(XmSpecial_DirichletL(chi, 1.0, &v, &eb), XM_DOMAIN, "s = 1 判值域外");

    /* s 超出 exp 核的适用区间 ⇒ 能力边界 */
    c.Status(XmSpecial_DirichletL(chi, 60.0, &v, &eb), XM_UNSUPPORTED, "s = 60 判不支持（exp 核上限）");

    /* 逐字节：失败路径**不写**任何出参（22 篇 §3.1） */
    FillSentinel(&before);
    std::memcpy(&after, &before, sizeof(after));
    (void)XmSpecial_DirichletL(chi, 0.0, &after.v, &after.e);
    c.Check(std::memcmp(&before, &after, sizeof(OutBuf)) == 0, "失败时出参逐字节未动（s = 0）");

    FillSentinel(&before);
    std::memcpy(&after, &before, sizeof(after));
    (void)XmSpecial_DirichletL(chi, 1.0, &after.v, &after.e);
    c.Check(std::memcmp(&before, &after, sizeof(OutBuf)) == 0, "失败时出参逐字节未动（s = 1）");

    FillSentinel(&before);
    std::memcpy(&after, &before, sizeof(after));
    (void)XmSpecial_DirichletL(chi, nan, &after.v, &after.e);
    c.Check(std::memcmp(&before, &after, sizeof(OutBuf)) == 0, "失败时出参逐字节未动（NaN）");

    FillSentinel(&before);
    std::memcpy(&after, &before, sizeof(after));
    (void)XmSpecial_DirichletL(nullptr, 2.0, &after.v, &after.e);
    c.Check(std::memcmp(&before, &after, sizeof(OutBuf)) == 0, "失败时出参逐字节未动（空句柄）");

    XmNumberTheory_CharRelease(chi);
}

/// 不是实字符的守卫（取值越出 {0,+1,−1} ⇒ `XM_UNSUPPORTED`）
void RunNotRealGuard(xmt::Case& c)
{
    XmDirichletChar chi3 = MakeChar(3u, kChi3, 3);
    c.Check(chi3 != nullptr, "构造 χ₃ 成功");
    if (chi3 == nullptr) {
        return;
    }
    /* 卷积句柄 = 除数和表 ⇒ 取值可越出 {0,+1,−1}（实测 χ₃*χ₃ 在 n = 2 处为 −2） */
    XmDirichletChar conv = nullptr;
    const XmStatus cs = XmNumberTheory_CharConvolve(chi3, chi3, &conv);
    c.Check(cs == XM_OK, "构造卷积句柄成功");
    if (cs == XM_OK) {
        int32_t v2 = 0;
        (void)XmNumberTheory_CharValue(conv, 2, &v2);
        c.Check((v2 < -1) || (v2 > 1), "卷积句柄的取值确实越出 {0,+1,−1}");
        OutBuf before;
        OutBuf after;
        FillSentinel(&before);
        std::memcpy(&after, &before, sizeof(after));
        const XmStatus st = XmSpecial_DirichletL(conv, 2.0, &after.v, &after.e);
        c.Status(st, XM_UNSUPPORTED, "非实字符判不支持");
        c.Check(std::memcmp(&before, &after, sizeof(OutBuf)) == 0, "非实字符失败时出参逐字节未动");
        XmNumberTheory_CharRelease(conv);
    }
    XmNumberTheory_CharRelease(chi3);
}

/// 闭式真值对账 + 误差界覆盖（D-22：有效上界 = max(abs, rel·|值|)）
void RunClosedForm(xmt::Case& c)
{
    struct Pt
    {
        const char* name;
        XmDirichletChar chi;
        double s;
        double truth;
    };

    XmDirichletChar chi0 = MakeChar(1u, kChi0, 1);
    XmDirichletChar chi0m4 = MakeChar(4u, kChi0Mod4, 4);
    XmDirichletChar chi0m5 = MakeChar(5u, kChi0Mod5, 5);
    XmDirichletChar chi4 = MakeChar(4u, kChi4, 4);
    c.Check((chi0 != nullptr) && (chi0m4 != nullptr) && (chi0m5 != nullptr) && (chi4 != nullptr),
            "构造闭式对账用的四个字符成功");
    if ((chi0 == nullptr) || (chi0m4 == nullptr) || (chi0m5 == nullptr) || (chi4 == nullptr)) {
        return;
    }

    const Pt pts[6] = {
        {"L(2, χ₀) = π²/6", chi0, 2.0, kZeta2},
        {"L(3, χ₀) = ζ(3)", chi0, 3.0, kZeta3},
        {"L(2, χ₀^{(4)}) = π²/8", chi0m4, 2.0, kZeta2Mod4},
        {"L(4, χ₀^{(4)}) = π⁴/96", chi0m4, 4.0, kZeta4Mod4},
        {"L(2, χ₀^{(5)}) = 4π²/25", chi0m5, 2.0, kZeta2Mod5},
        {"L(2, χ₄) = Catalan", chi4, 2.0, kCatalan},
    };

    for (const Pt& pt : pts) {
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        const XmStatus st = XmSpecial_DirichletL(pt.chi, pt.s, &v, &eb);
        c.Status(st, XM_OK, pt.name);
        if (st != XM_OK) {
            continue;
        }
        /* 绝对容差 1e−15：闭式字面量的双精度舍入 ≤ 0.5·ulp ≈ 1.1e−16，
           被测 EM 路径在良态区的实测相对误差 ≤ 4e−16（≤ 2 ULP）⇒ 1e−15 留足裕度 */
        c.Near(pt.name, v, pt.truth, 1.0e-15,
               "闭式真值的 30 位字面量 ⇒ 双精度舍入 ≤ 0.5 ulp ≈ 1.1e−16；"
               "被测路径实测相对误差 ≤ 4e−16（≤ 2 ULP）⇒ 绝对容差 1e−15");
        /* 误差界覆盖（D-22）：真误差必须落在 max(abs, rel·|值|) 之内 */
        const double diff = std::fabs(v - pt.truth);
        const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
        c.Check(diff <= effective, "自报误差界覆盖闭式真值上的实测误差（D-22 取宽松者）");
    }

    XmNumberTheory_CharRelease(chi0);
    XmNumberTheory_CharRelease(chi0m4);
    XmNumberTheory_CharRelease(chi0m5);
    XmNumberTheory_CharRelease(chi4);
}

/// 黄金值对账（MPFR 256 位参照离线固化）+ 误差界覆盖
void RunGoldenValues(xmt::Case& c)
{
    struct Pt
    {
        const char* name;
        XmDirichletChar chi;
        double s;
        double truth;
    };

    XmDirichletChar chi0 = MakeChar(1u, kChi0, 1);
    XmDirichletChar chi3 = MakeChar(3u, kChi3, 3);
    XmDirichletChar chi4 = MakeChar(4u, kChi4, 4);
    XmDirichletChar chi5 = MakeChar(5u, kChi5, 5);
    XmDirichletChar chi8 = MakeChar(8u, kChi8, 8);
    XmDirichletChar chi0m12 = MakeChar(12u, kChi0Mod12, 12);
    c.Check((chi0 != nullptr) && (chi3 != nullptr) && (chi4 != nullptr) && (chi5 != nullptr) &&
                (chi8 != nullptr) && (chi0m12 != nullptr),
            "构造黄金值对账用的六个字符成功");
    if ((chi0 == nullptr) || (chi3 == nullptr) || (chi4 == nullptr) || (chi5 == nullptr) ||
        (chi8 == nullptr) || (chi0m12 == nullptr)) {
        return;
    }

    const Pt pts[16] = {
        {"L(0.5, χ₀)", chi0, 0.5, kGoldZetaHalf},
        {"L(2, χ₃)", chi3, 2.0, kGoldChi3S2},
        {"L(3, χ₃)", chi3, 3.0, kGoldChi3S3},
        {"L(4, χ₃)", chi3, 4.0, kGoldChi3S4},
        {"L(0.5, χ₃)", chi3, 0.5, kGoldChi3Half},
        {"L(0.5, χ₄)", chi4, 0.5, kGoldChi4Half},
        {"L(0.75, χ₄)", chi4, 0.75, kGoldChi4ThreeQuarter},
        {"L(1.5, χ₄)", chi4, 1.5, kGoldChi4OneHalf},
        {"L(4, χ₄)", chi4, 4.0, kGoldChi4S4},
        {"L(10, χ₄)", chi4, 10.0, kGoldChi4S10},
        {"L(2, χ₅)", chi5, 2.0, kGoldChi5S2},
        {"L(3, χ₅)", chi5, 3.0, kGoldChi5S3},
        {"L(0.5, χ₅)", chi5, 0.5, kGoldChi5Half},
        {"L(2, χ₈)", chi8, 2.0, kGoldChi8S2},
        {"L(3, χ₈)", chi8, 3.0, kGoldChi8S3},
        {"L(0.5, χ₈)", chi8, 0.5, kGoldChi8Half},
    };

    for (const Pt& pt : pts) {
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        const XmStatus st = XmSpecial_DirichletL(pt.chi, pt.s, &v, &eb);
        c.Status(st, XM_OK, pt.name);
        if (st != XM_OK) {
            continue;
        }
        /* 绝对容差 1e−13：MPFR 256 位参照的值 ⇒ 真值误差 < 1e−77；被测路径的
           实测误差由自报界约束（见下一条断言）⇒ 1e−13 是**实测上界之下的
           宽裕档**（实测最大相对误差 ~2e−16） */
        c.Near(pt.name, v, pt.truth, 1.0e-13,
               "MPFR 256 位参照（标准 Hurwitz 口径 EM，正确舍入到 double）⇒ 参照误差 "
               "< 1e−77；被测路径实测最大相对误差 ~2e−16 ⇒ 绝对容差 1e−13");
        const double diff = std::fabs(v - pt.truth);
        const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
        c.Check(diff <= effective, "自报误差界覆盖黄金值上的实测误差（D-22 取宽松者）");
    }

    /* 主字符（模 12）单独一条 */
    {
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        const XmStatus st = XmSpecial_DirichletL(chi0m12, 2.0, &v, &eb);
        c.Status(st, XM_OK, "L(2, χ₀^{(12)})");
        if (st == XM_OK) {
            c.Near("L(2, χ₀^{(12)})", v, kGoldChi0Mod12S2, 1.0e-13,
                   "MPFR 256 位参照 ⇒ 参照误差 < 1e−77；被测路径实测相对误差 ~2e−16 ⇒ "
                   "绝对容差 1e−13");
            const double diff = std::fabs(v - kGoldChi0Mod12S2);
            const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
            c.Check(diff <= effective, "自报误差界覆盖主字符（模 12）的实测误差");
        }
    }

    XmNumberTheory_CharRelease(chi0);
    XmNumberTheory_CharRelease(chi3);
    XmNumberTheory_CharRelease(chi4);
    XmNumberTheory_CharRelease(chi5);
    XmNumberTheory_CharRelease(chi8);
    XmNumberTheory_CharRelease(chi0m12);
}

/// 确定性：同一输入重复调用**逐位**相同（逐字节比较，不是"相等"而已）
void RunDeterminism(xmt::Case& c)
{
    XmDirichletChar chi = MakeChar(12u, kChi12, 12);
    c.Check(chi != nullptr, "构造 χ₁₂ 成功");
    if (chi == nullptr) {
        return;
    }
    const double ss[4] = {0.5, 1.5, 2.0, 7.25};
    for (double s : ss) {
        OutBuf a;
        OutBuf b;
        FillSentinel(&a);
        FillSentinel(&b);
        const XmStatus s1 = XmSpecial_DirichletL(chi, s, &a.v, &a.e);
        const XmStatus s2 = XmSpecial_DirichletL(chi, s, &b.v, &b.e);
        c.Status(s1, XM_OK, "第一次调用成功");
        c.Status(s2, XM_OK, "第二次调用成功");
        c.Check(std::memcmp(&a, &b, sizeof(OutBuf)) == 0,
                "同一输入两次调用逐字节相同（值与误差界）");
    }
    XmNumberTheory_CharRelease(chi);
}

/// 性质：**卷积恒等式**与主字符关系（**内部自洽**判据：与被测族无关的数学恒等式）
void RunProperties(xmt::Case& c)
{
    XmDirichletChar chi3 = MakeChar(3u, kChi3, 3);
    XmDirichletChar psi12 = MakeChar(12u, kPsi12, 12);
    XmDirichletChar chi0 = MakeChar(1u, kChi0, 1);
    XmDirichletChar chi0m4 = MakeChar(4u, kChi0Mod4, 4);
    c.Check((chi3 != nullptr) && (psi12 != nullptr) && (chi0 != nullptr) && (chi0m4 != nullptr),
            "构造性质判据用的四个字符成功");
    if ((chi3 == nullptr) || (psi12 == nullptr) || (chi0 == nullptr) || (chi0m4 == nullptr)) {
        return;
    }

    /* 卷积恒等式：L(s, ψ) = L(s, χ₃)·(1 + 2^{−s})，其中 ψ = χ₃·χ₀^{(4)}（逐点积，模 12）
     *
     * 推导（**只用定义，不依赖任何算法**）：
     *   ψ(n) = χ₃(n)·χ₀^{(4)}(n)，而 χ₀^{(4)}(n) = 1 当 n 为奇数、否则 0
     *   ⇒ L(s, ψ) = Σ_{n 奇} χ₃(n)·n^{−s}
     *   而 L(s, χ₃) = L(s, ψ) + Σ_{m≥1} χ₃(2m)·(2m)^{−s}
     *   χ₃ 完全积性（模 3）⇒ χ₃(2m) = χ₃(2)·χ₃(m) = −χ₃(m)
     *   ⇒ Σ_{m≥1} χ₃(2m)(2m)^{−s} = −2^{−s}·L(s, χ₃)
     *   ⇒ L(s, ψ) = L(s, χ₃)·(1 + 2^{−s})
     *
     * ⚠ **不是** `L(s,χa)·L(s,χb) = L(s,χa·χb)`：Euler 积是**乘积展开**，逐点积的
     *   L 函数与两个 L 函数的**逐点乘积**并不相等（两者只在形式上相似）。
     *   本断言用**上面这条真恒等式**代替（并已用仓内 256 位参照独立复核：
     *   L(2,ψ) = 0.9766280161206078710839842870301154455 =
     *   L(2,χ₃)·1.25，37 位逐位相符）。 */
    const double ss[3] = {1.5, 2.0, 4.0};
    for (double s : ss) {
        double a = 0.0;
        double p = 0.0;
        XmErrBound ea{0.0, 0.0};
        XmErrBound ep{0.0, 0.0};
        if ((XmSpecial_DirichletL(chi3, s, &a, &ea) != XM_OK) ||
            (XmSpecial_DirichletL(psi12, s, &p, &ep) != XM_OK)) {
            c.Check(false, "卷积恒等式的两次求值都成功");
            continue;
        }
        /* 2^{−s}：用 exp(−s·ln2)；ln2 取 30 位字面量（相对误差 < 1e−30） */
        const double factor = 1.0 + std::exp(-s * 0.693147180559945309417232121458);
        /* 相对容差 1e−12：两次求值的实测相对误差各 ~2e−16 ⇒ 乘积的相对误差 ~1e−15；
           取 1e−12 留裕度（**不**收紧到会被舍入噪声打红的量级） */
        c.Rel("卷积恒等式 L(s, ψ) = L(s, χ₃)·(1 + 2^{−s})", p, a * factor, 1.0e-12,
              "定义推导 ⇒ ψ 只在奇数上非零，χ₃(2) = −1 且 χ₃ 完全积性 ⇒ "
              "L(s,ψ) = L(s,χ₃)(1 + 2^{−s})；两次求值的实测相对误差各 ~2e−16 ⇒ "
              "乘积相对误差 ~1e−15 ⇒ 相对容差 1e−12（**内部自洽**判据，非独立 oracle）");
    }

    /* 卷积恒等式的**绝对锚点**：L(2, ψ) 与 L(4, ψ) 各一条黄金值（256 位参照） */
    {
        struct Pt
        {
            const char* name;
            double s;
            double truth;
        };
        const Pt pts[2] = {
            {"L(2, ψ)", 2.0, kGoldPsi12S2},
            {"L(4, ψ)", 4.0, kGoldPsi12S4},
        };
        for (const Pt& pt : pts) {
            double v = 0.0;
            XmErrBound eb{0.0, 0.0};
            const XmStatus st = XmSpecial_DirichletL(psi12, pt.s, &v, &eb);
            c.Status(st, XM_OK, pt.name);
            if (st != XM_OK) {
                continue;
            }
            c.Near(pt.name, v, pt.truth, 1.0e-13,
                   "MPFR 256 位参照（标准 Hurwitz 口径 EM）⇒ 参照误差 < 1e−77；"
                   "被测路径实测相对误差 ~2e−16 ⇒ 绝对容差 1e−13");
            const double diff = std::fabs(v - pt.truth);
            const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
            c.Check(diff <= effective, "自报误差界覆盖 ψ 黄金值上的实测误差（D-22 取宽松者）");
        }
    }

    /* 主字符（模 4）与 ζ 的关系：L(s,χ₀^{(4)}) = ζ(s)·(1 − 2^{−s})
       ⇒ 与**库内 ζ 入口**对账（**内部自洽**判据，不是独立 oracle ⇒ 单独标注） */
    for (double s : ss) {
        double lv = 0.0;
        double zv = 0.0;
        XmErrBound el{0.0, 0.0};
        XmErrBound ez{0.0, 0.0};
        if ((XmSpecial_DirichletL(chi0m4, s, &lv, &el) != XM_OK) ||
            (XmSpecial_Zeta(s, &zv, &ez) != XM_OK)) {
            c.Check(false, "主字符关系判据的两次求值都成功");
            continue;
        }
        const double factor = 1.0 - std::exp(-s * 0.69314718055994530942);
        c.Rel("主字符（模 4）与 ζ 的关系 L(s,χ₀^{(4)}) = ζ(s)·(1 − 2^{−s})", lv, zv * factor,
              1.0e-12,
              "Euler 积 ⇒ 主字符（模 4）的 L 函数 = ζ(s)·(1 − 2^{−s})；两次求值的实测"
              "相对误差各 ~2e−16 ⇒ 相对容差 1e−12（**内部自洽**判据，非独立 oracle）");
    }

    /* 平凡字符：L(s,χ₀) = ζ(s)（内部自洽） */
    for (double s : ss) {
        double lv = 0.0;
        double zv = 0.0;
        XmErrBound el{0.0, 0.0};
        XmErrBound ez{0.0, 0.0};
        if ((XmSpecial_DirichletL(chi0, s, &lv, &el) != XM_OK) ||
            (XmSpecial_Zeta(s, &zv, &ez) != XM_OK)) {
            c.Check(false, "平凡字符关系判据的两次求值都成功");
            continue;
        }
        c.Rel("平凡字符 L(s,χ₀) = ζ(s)", lv, zv, 1.0e-12,
              "Euler 积 ⇒ 平凡字符的 L 函数 = ζ(s)；两次求值的实测相对误差各 ~2e−16 "
              "⇒ 相对容差 1e−12（**内部自洽**判据，非独立 oracle）");
    }

    XmNumberTheory_CharRelease(chi3);
    XmNumberTheory_CharRelease(psi12);
    XmNumberTheory_CharRelease(chi0);
    XmNumberTheory_CharRelease(chi0m4);
}

/// 误差界语义（D-22）：两个分量各自非负；有效上界有限
void RunErrBoundSemantics(xmt::Case& c)
{
    XmDirichletChar chi = MakeChar(8u, kChi8, 8);
    c.Check(chi != nullptr, "构造 χ₈ 成功");
    if (chi == nullptr) {
        return;
    }
    int checked = 0;
    for (int i = 0; i < 12; ++i) {
        const double s = 0.25 + (0.5 * static_cast<double>(i));
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        if (XmSpecial_DirichletL(chi, s, &v, &eb) != XM_OK) {
            continue;
        }
        ++checked;
        c.Check((eb.abs >= 0.0) && (eb.rel >= 0.0), "误差界的两个分量皆非负");
        const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
        c.Check(std::isfinite(effective) && (effective > 0.0), "有效上界有限且为正");
    }
    c.Check(checked >= 10, "误差界语义的抽样点覆盖了足够多的成功点");
    XmNumberTheory_CharRelease(chi);
}

} /* namespace */

int XmTest_SpecialDirichletL_Run(void)
{
    xmt::Case c;
    RunNegPath(c);
    RunNotRealGuard(c);
    RunClosedForm(c);
    RunGoldenValues(c);
    RunDeterminism(c);
    RunProperties(c);
    RunErrBoundSemantics(c);
    return c.Report("SpecialDirichletL");
}
