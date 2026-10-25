/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestSpecialRef.cpp
 *  模块:   tests/Unit/Special/Reference（L7 四族的 O1 逐点对账）
 *  职责:   用 MPFR（≥200 位）参照对 Elementary / Gamma / Orthogonal /
 *          ErrorFunction 四族做**逐点**动态对账，并核对实现给出的误差界
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **为什么参照是独立可执行文件**：MPFR 不是本库的运行时依赖（ADR-3：
 *      零强制外部依赖）⇒ 主测试二进制 `xmath_tests` **不链接** MPFR（本文件
 *      同级的 SpecialRef.cpp 只在本可执行文件里编译）⇒ 没装 MPFR 的机器仍能
 *      构建并运行本仓的测试，而本文件在 MPFR 缺失时**返回退出码 2 = SKIPPED**
 *      （01 篇 §9 第 11 条：**退出码 2 = SKIPPED，绝不等于通过**）。
 *
 *      **对账口径（21 篇 §4.3 的双阈值）**：每点断言两条
 *      ① **界覆盖**：实测误差 <= **有效上界** = `max(err.abs, err.rel·|value|)`
 *         （D-22 裁定：调用方判定"误差是否落在界内"时二者取宽松者、任一满足
 *         即可；**不得只读 `abs`**）；
 *      ② **档位**：实测误差 <= 该族的 ULP 档（21 篇 §4.4，逐族配置，不使用
 *         全局常量）。
 *      参照自身的噪声在 1e-77 量级（MPFR 256 位），远低于被测误差 ⇒ 不会被
 *      "参照噪声"淹没。
 *
 *      **正交多项式的参照**：MPFR 无相应函数 ⇒ 参照侧用 256 位的**前向**三项
 *      递推，被测侧用 **Clenshaw 后向**递推 ⇒ 两条独立算法路径（11 篇 §4.16
 *      的三件套精神）。
 *------------------------------------------------------------------------------
 *  依赖:   tests/Unit/Special/Reference/SpecialRef.h、tests/Framework、
 *          XMath/Special/{Elementary,Gamma,Orthogonal,ErrorFunction}.h、MPFR
 *  导出:   main（xmath_special_ref_tests）
 *  不变量: ① 参照值一律来自 MPFR（不引用被测实现）；② 每条数值断言都注明
 *          容差来源（21 篇 §3.1 的 tolSrc）
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第二批 —— O1 逐点对账）
 *      2026-10-23  rev2 **判据级改造（负责人第二轮裁定，NaN 口径）**：
 *                         ① 全部"有效上界"聚合改用 `MaxNaNAware`（**传播** NaN）
 *                         —— 旧版 `std::fmax(eb.abs, eb.rel·|got|)` 在 `eb.abs`
 *                         为 NaN 时会**悄悄收紧界** ⇒ **假绿方向**；
 *                         ② **修掉一条空洞断言**：`CheckBound` 原用
 *                         `c.Near(what, effective, 0.0, +∞, "…须为有限非负量")`
 *                         ⇒ `|effective| <= +∞` **恒真** ⇒ 断言与它的 tolSrc
 *                         文本**自相矛盾** ⇒ 改为显式断言**有限且非负**。
 *      2026-10-26  rev3 **f32 档的二次舍入档入账**（W-L7MP）：① 新增
 *                         `CheckPointF32Ulp`：**ULP32 <= 1** 的档位判据（用
 *                         **f32 的 ULP 距离**，不是 double 的）+ **自报界覆盖 MPFR
 *                         实测真实误差**；② erf / erfc 的 f32 档纳入逐点对账
 *                         （此前 f32 档只有 7 个入口有参照）；③ ULP32 统计改用
 *                         `UlpDistanceF32`（旧版用 double 的 ULP 口径 ⇒ f32 的
 *                         1 ulp 会被放大成约 2^29）；④ 套件输出**逐档**读数。
 *============================================================================*/
#include "Framework/Case.h"
#include "Framework/Runner.h"
#include "SpecialRef.h"

#include "XMath/Special/Elementary.h"
#include "XMath/Special/ErrorFunction.h"
#include "XMath/Special/Gamma.h"
#include "XMath/Special/Orthogonal.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>

namespace {

/// 实测 ULP 偏差的跟踪器（给交付报告提供**实测数字**，不报目标值）
/// @note 统计器**按族各持一份、作为局部对象**在套件入口创建并按引用下传
///       ⇒ 全文件**无文件作用域可变状态**（01 篇 §6：禁静态全局可变状态；
///       lint L012 为必须级）。
struct UlpStats {
    double maxUlp = 0.0;
    char where[256] = {0};
};

/// NaN 感知的"取大者"（**显式传播 NaN**）
/// @param[in] a 左值
/// @param[in] b 右值
/// @return 任一操作数为 NaN ⇒ 返回 NaN；否则返回 `max(a,b)`
/// @note **为什么不能用 `std::fmax`**：IEEE 754 的 `fmax(x, NaN) == x` ⇒ NaN 被
///       **静默吞掉** ⇒ "取宽者"的界聚合会把 NaN 分量悄悄换成另一分量 ⇒ 界被
///       **悄悄收紧** ⇒ **假绿方向**。⇒ 本助手**传播** NaN。
double MaxNaNAware(double a, double b)
{
    if (std::isnan(a) || std::isnan(b)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return std::fmax(a, b);
}

/// 有效上界（D-22：max(abs, rel·|value|)）
/// @note **NaN 显式处理（rev12）**：任一分量为 NaN ⇒ 有效上界即 NaN ⇒
///       `err <= NaN` **必判失败**（不再被 `fmax` 悄悄收紧成另一个分量）。
double EffectiveBound(const XmErrBound& eb, double got)
{
    return MaxNaNAware(eb.abs, eb.rel * std::fabs(got));
}

/// 实测误差与**有效上界**（D-22：max(abs, rel·|value|)）的核对
/// @note 这里的"有效上界"是调用方的判定口径；**只读 `abs` 是不够的**
///       （D-22 的推论：`abs` 单独可能小于实际误差）。
/// @note ★ **rev12：修掉一条"空洞断言"**。旧版用
///       `c.Near(what, effective, 0.0, +∞, "…须为有限非负量")` ⇒
///       `|effective − 0| <= +∞` **恒真** ⇒ 这条断言**永远通过** ⇒ 而它的
///       tolSrc 文本却宣称"须为**有限**非负量" ⇒ **判据与声明不一致**。
///       ⇒ 改为显式断言**有限且非负**（并让 NaN 必然失败）。
void CheckBound(xmt::Case& c, const char* what, double got, const XmErrBound& eb)
{
    const double effective = EffectiveBound(eb, got);
    c.Check(std::isfinite(effective), what);
    c.Check(effective >= 0.0, what);
}

/// 记录实测 ULP 偏差的最大值（写入本族的统计器）
void TrackUlp(UlpStats& stats, double got, double ref, const char* where)
{
    const double d = static_cast<double>(xmref::UlpDistance(got, ref));
    if (d > stats.maxUlp) {
        stats.maxUlp = d;
        std::snprintf(stats.where, sizeof(stats.where), "%s", where);
    }
}

/// 逐点对账（消息已含参数值）：实测误差 <= 有效上界（界覆盖）且 <= 族档
/// @param[in] msg    失败文本（**必须含参数值**，否则失败行无法定位）
/// @param[in] ulpTol 该族的 ULP 档（21 篇 §4.4；逐族配置）
/// @param[out] stats 本族的 ULP 偏差统计器（就地更新）
void CheckPointMsg(xmt::Case& c, const char* msg, double got, double ref, const XmErrBound& eb,
                   double ulpTol, UlpStats& stats)
{
    const double err = std::fabs(got - ref);
    const double effective = EffectiveBound(eb, got);
    c.Near(msg, err, 0.0, effective, "D-22 有效上界 = max(err.abs, err.rel*|value|)");
    c.Ulp(msg, got, ref, ulpTol);
    TrackUlp(stats, got, ref, msg);
}

/// 逐点对账：同上，但自动把参数值编进失败文本
void CheckPoint(xmt::Case& c, const char* tag, double param, double got, double ref,
                const XmErrBound& eb, double ulpTol, UlpStats& stats)
{
    char msg[224];
    std::snprintf(msg, sizeof msg, "%s (x=%.17g)", tag, param);
    CheckPointMsg(c, msg, got, ref, eb, ulpTol, stats);
}

/// 界覆盖的**真实口径**判据：自报有效上界 >= |真值 − 被测值|（MPFR 256 位，向上取整）
/// @note 这条**不是** CheckPointMsg 里那条"界覆盖"的重复：后者拿"正确舍入到
///       double"的参照值作差 ⇒ 被测值也正确舍入时差**恒为 0** ⇒ 那条判据是**空
///       的**（测不出"界给得太紧"——Erfc 的 x < 0 段就是这样漏过去的：值 0 ULP
///       对，但自报界比真实误差小 8 倍）。本条把被测值当**精确的 double** 送进
///       MPFR 作差 ⇒ 得到的才是真实误差量级。
/// @param[in] fam 参照族
/// @param[in] a   第一入参（atan2 用 y、pow 用 x、GammaInc 用 α）
/// @param[in] b   第二入参（atan2 用 x、pow 用 y、GammaInc 用 x；其余族忽略）
void CheckTrueBound(xmt::Case& c, const char* what, xmref::XmRefFamily fam, double a, double b,
                    double got, const XmErrBound& eb)
{
    const double trueErr = xmref::TrueAbsErr(fam, a, b, got);
    const double effective = EffectiveBound(eb, got);
    c.Near(what, trueErr, 0.0, effective,
           "自报有效上界须覆盖 MPFR 实测的真实误差（256 位，向上取整）");
}

/// 正交族的"界覆盖真实误差"判据（口径同 CheckTrueBound）
void CheckTrueBoundOrtho(xmt::Case& c, const char* what, uint8_t family, int32_t n,
                         const double* params, double x, double got, const XmErrBound& eb)
{
    const double trueErr = xmref::OrthoTrueAbsErr(family, n, params, x, got);
    const double effective = EffectiveBound(eb, got);
    c.Near(what, trueErr, 0.0, effective,
           "自报有效上界须覆盖 MPFR 实测的真实误差（256 位，向上取整）");
}

/// 固定的可复现伪随机点集（21 篇 §4.2：固定输入集 + 可复现种子的随机集）
double NextPoint(uint64_t* state, double lo, double hi)
{
    /* splitmix64 ⇒ 可复现、与实现无关 */
    *state += 0x9E3779B97F4A7C15ULL;
    uint64_t z = *state;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z = z ^ (z >> 31);
    const double u = static_cast<double>(z >> 11) / 9007199254740992.0;  /* [0,1) */
    return lo + u * (hi - lo);
}

/* ───────────────────────────────────────────────────────────────────────────
 * f32 档的逐位对账（7 个公共 f32 入口）
 * -------------------------------------------------------------------------- */

/// float 的位模式（逐位比较用；**不用**浮点 == 作逻辑判断：22 篇 §4）
uint32_t FloatBits(float f)
{
    uint32_t b = 0;
    std::memcpy(&b, &f, sizeof b);
    return b;
}

/// f32 档的半个 ulp（末位舍入项的尺度；f32 == 0 时取最小次正规数）
double HalfUlpF32(float f)
{
    if (f == 0.0f) {
        return static_cast<double>(std::numeric_limits<float>::denorm_min()) * 0.5;
    }
    int e = 0;
    std::frexp(f, &e);
    return std::ldexp(1.0, e - 25);
}

/// x 是否是**整数**（有界零判定：trunc 精确 ⇒ 整数的差恰为 0；22 篇 §4）
bool IsIntegralArg(double x)
{
    return std::fabs(x - std::trunc(x)) <= 0.0;
}

/// x 是否落在 Γ 的 f32 档"真精确"区间（整数 1..11）⇒ 该区间的误差界合法地是 {0,0}
bool IsExactFactorialArgF32(double x)
{
    if ((x < 1.0) || (x > 11.0)) {
        return false;
    }
    return IsIntegralArg(x);
}

/// f32 档的逐入口 ULP32 偏差统计（**按入口各持一份**；就地更新；无文件作用域可变状态）
/// @note **为什么要逐入口而不是只留一个总最大值**：交付报告必须**逐族**给出实测
///       读数（"哪个入口差几个 ulp32"）⇒ 一个总最大值回答不了"是不是只有 erf 差"。
struct F32TierStats {
    UlpStats expS;
    UlpStats logS;
    UlpStats sinS;
    UlpStats cosS;
    UlpStats gammaS;
    UlpStats lgammaS;
    UlpStats gammaincS;
    UlpStats erfS;
    UlpStats erfcS;
};

/// f32 档的逐点对账：逐位相等 + 自报界口径
/// @note **逐位相等**是 f32 档的正确舍入判据（11 篇 §4.15）：参照值由 MPFR 256 位
///       **直接**舍入到 float（`mpfr_get_flt(RNDN)`）⇒ 不存在双重舍入的歧义。
/// @note 另断言**末位舍入项必须计入自报界**：`err.abs >= 0.5·ulp32(值)`
///       （D-22 的有效上界 = max(abs, rel·|value|)；rel 分量是 f64 口径的 8u，
///       对 f32 值比 0.5·ulp32 小约 2^24 倍 ⇒ 舍入项若不补，界就不成立）。
///       ⚠ 例外：Γ 的 f32 档"真精确"区间（整数 1..11）误差界**合法地**是 {0, 0}
///       ⇒ 该处由 `roundingTermRequired = false` 豁免。
void CheckPointF32(xmt::Case& c, const char* what, float got, float ref, const XmErrBound& eb,
                   UlpStats& stats, bool roundingTermRequired = true)
{
    c.Check(FloatBits(got) == FloatBits(ref), what);
    if (roundingTermRequired) {
        const double halfUlp = HalfUlpF32(got);
        c.Check(eb.abs >= halfUlp, "f32 档的自报界含末位舍入项（>= 0.5·ulp32）");
    }
    const double effective = EffectiveBound(eb, static_cast<double>(got));
    c.Check(std::isfinite(effective), "f32 档的有效上界有限");
    c.Check(effective >= 0.0, "f32 档的有效上界非负");
    const double d = static_cast<double>(xmref::UlpDistanceF32(got, ref));
    if (d > stats.maxUlp) {
        stats.maxUlp = d;
        std::snprintf(stats.where, sizeof stats.where, "%s", what);
    }
}

/// f32 档的**二次舍入档**（族级 ULP 档）逐点对账：**ULP32 <= tol**（不是逐位相等）
/// @param[in] tol 该档的 ULP32 档位（21 篇 §4.4：逐族配置，禁全局常量）
/// @note ★ **为什么这一档只能到「≤ 1 ulp32」而不是「单次舍入」**：f32 档的族级 ULP
///       档入口（erf / erfc）实现侧走 `DdToFloat(Dd{result, 0.0})`
///       （`src/Special/ErrorFunction/Erf.cpp` / `Erfc.cpp`）⇒ `result` 已是**舍入过
///       的 f64** 且 lo 恒为 0 ⇒ 走 `ddLoIsZero` 早退 ⇒ 等价于「**f64 → f32 的
///       二次舍入**」⇒ 真值落在 f32 的舍入中点邻域时，「先舍到 f64 再舍到 f32」与
///       「直接舍到 f32」**可以差 1 个 ulp32** ⇒ 「单次舍入」承诺在该档**不成立**
///       （11 篇 §4.15.1 已登记该事实；公共头的表述按档位收窄）。
/// @note 另断言**自报界覆盖 MPFR 实测的真实误差**（把被测的 f32 值当**精确值**
///       送进 MPFR 作差 ⇒ 得到的才是真实误差量级，而非"两个都正确舍入 ⇒ 差恒为 0"
///       的空洞判据）。
void CheckPointF32Ulp(xmt::Case& c, const char* what, float got, float ref, const XmErrBound& eb,
                       UlpStats& stats, xmref::XmRefFamily fam, double x, int64_t tol)
{
    const int64_t d = xmref::UlpDistanceF32(got, ref);
    c.Check(d <= tol, what);
    const double halfUlp = HalfUlpF32(got);
    c.Check(eb.abs >= halfUlp, "f32 档的自报界含末位舍入项（>= 0.5·ulp32）");
    const double effective = EffectiveBound(eb, static_cast<double>(got));
    c.Check(std::isfinite(effective), "f32 档的有效上界有限");
    c.Check(effective >= 0.0, "f32 档的有效上界非负");
    const double trueErr = xmref::TrueAbsErr(fam, x, 0.0, static_cast<double>(got));
    c.Near("f32 档的自报界覆盖 MPFR 实测的真实误差", trueErr, 0.0, effective,
           "D-22 有效上界 = max(err.abs, err.rel*|value|)；MPFR 256 位，向上取整");
    if (static_cast<double>(d) > stats.maxUlp) {
        stats.maxUlp = static_cast<double>(d);
        std::snprintf(stats.where, sizeof stats.where, "%s", what);
    }
}

/// f32 档的 9 个公共入口的逐点对账（W-N5c：修 `DdToFloat` 的单次舍入缺陷后，
/// f32 档由"单次舍入"升级为**正确舍入** ⇒ 判据是逐位相等）
/// @note 样本域**刻意避开**已登记的既有缺口（11 篇与交付报告）：sin/cos 的归约
///       有效域是 |x| <= 2^53；exp 的 f32 溢出门限约 88.7；Γ 的 f32 量程上限约 35。
/// @note ★ **本函数同时覆盖两档**（W-L7MP 补齐 A-172 的盲区）：
///       ① **单次舍入档**（正确舍入档：exp / log / sin / cos；Γ 族三入口）：
///          被测把**真 DD** 直接舍入到 f32 ⇒ 判据是**逐位相等**（ULP32 = 0）⇒
///          七者的**合计**最大 ULP32 为 0 即蕴含**逐个**为 0；
///       ② **二次舍入档**（族级 ULP 档：erf / erfc）：被测走 f64 → f32 的二次舍入
///          ⇒ 判据是 **ULP32 ≤ 1**（**不能**声称单次舍入）⇒ 两者**各自**统计。
void RunF32Tier(xmt::Case& c, UlpStats& stats, UlpStats& erfStats, UlpStats& erfcStats)
{
    const float kGrid[] = {0.5f,   -0.5f,  0.25f,   1.0f,   -1.0f,   0.1f,    -0.1f,
                           3.0f,   -3.0f,  0.75f,   2.5f,   -2.5f,  1.0e-3f, -1.0e-3f,
                           1.0e3f, -1.0e3f, 1.0e6f,  -1.0e6f, 1.0e15f, -1.0e15f};
    const int kGridN = static_cast<int>(sizeof kGrid / sizeof kGrid[0]);

    for (int i = 0; i < kGridN; ++i) {
        const float x = kGrid[i];
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};

        c.Status(XmSpecial_SinF(x, &v, &eb), XM_OK, "SinF 正常点成功");
        CheckPointF32(c, "SinF 与 MPFR 正确舍入的 f32 逐位相同", v, xmref::SinRefF(x), eb, stats);

        c.Status(XmSpecial_CosF(x, &v, &eb), XM_OK, "CosF 正常点成功");
        CheckPointF32(c, "CosF 与 MPFR 正确舍入的 f32 逐位相同", v, xmref::CosRefF(x), eb, stats);

        if (x > 0.0f) {
            c.Status(XmSpecial_LogF(x, &v, &eb), XM_OK, "LogF 正常点成功");
            CheckPointF32(c, "LogF 与 MPFR 正确舍入的 f32 逐位相同", v, xmref::LogRefF(x), eb,
                          stats);
        }
        if (x > -87.0f && x < 88.0f) {
            c.Status(XmSpecial_ExpF(x, &v, &eb), XM_OK, "ExpF 正常点成功");
            CheckPointF32(c, "ExpF 与 MPFR 正确舍入的 f32 逐位相同", v, xmref::ExpRefF(x), eb,
                          stats);
        }
        if (x > 0.0f && x < 35.0f) {
            c.Status(XmSpecial_GammaF(x, &v, &eb), XM_OK, "GammaF 正常点成功");
            CheckPointF32(c, "GammaF 与 MPFR 正确舍入的 f32 逐位相同", v, xmref::GammaRefF(x), eb,
                          stats, !IsExactFactorialArgF32(static_cast<double>(x)));
        }
        if (x != 0.0f && x > -20.0f && x < 1.0e6f &&
            !(x < 0.0f && IsIntegralArg(static_cast<double>(x)))) {
            c.Status(XmSpecial_LGammaF(x, &v, &eb), XM_OK, "LGammaF 正常点成功");
            CheckPointF32(c, "LGammaF 与 MPFR 正确舍入的 f32 逐位相同", v, xmref::LGammaRefF(x), eb,
                          stats);
        }
        if (x > 0.0f && x <= 100.0f) {
            c.Status(XmSpecial_GammaIncF(2.0f, x, &v, &eb), XM_OK, "GammaIncF 正常点成功");
            CheckPointF32(c, "GammaIncF 与 MPFR 正确舍入的 f32 逐位相同", v,
                          xmref::GammaIncRefF(2.0f, x), eb, stats);
        }
        /* ★ 二次舍入档（族级 ULP 档）：erf / erfc 的 f32 档走 f64 → f32 ⇒ 判据是
         *   「ULP32 ≤ 1」，**不是**逐位相等（11 篇 §4.15.1 已登记该事实）。 */
        c.Status(XmSpecial_ErfF(x, &v, &eb), XM_OK, "ErfF 正常点成功");
        CheckPointF32Ulp(c, "ErfF 与 MPFR 的 f32 真值相差不超过 1 ulp32", v, xmref::ErfRefF(x), eb,
                         erfStats, xmref::XM_REF_ERF, static_cast<double>(x), 1);
        c.Status(XmSpecial_ErfcF(x, &v, &eb), XM_OK, "ErfcF 正常点成功");
        CheckPointF32Ulp(c, "ErfcF 与 MPFR 的 f32 真值相差不超过 1 ulp32", v, xmref::ErfcRefF(x), eb,
                         erfcStats, xmref::XM_REF_ERFC, static_cast<double>(x), 1);
    }

    /* 可复现随机点集（splitmix64；与实现无关） */
    uint64_t state = 0xF32C0FFEE0000001ULL;
    for (int i = 0; i < 120; ++i) {
        const float x = static_cast<float>(NextPoint(&state, -100.0, 100.0));
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_SinF(x, &v, &eb), XM_OK, "SinF 随机点成功");
        CheckPointF32(c, "SinF 随机点与 MPFR 正确舍入的 f32 逐位相同", v, xmref::SinRefF(x), eb,
                      stats);
        c.Status(XmSpecial_CosF(x, &v, &eb), XM_OK, "CosF 随机点成功");
        CheckPointF32(c, "CosF 随机点与 MPFR 正确舍入的 f32 逐位相同", v, xmref::CosRefF(x), eb,
                      stats);
        if (x > 0.0f) {
            c.Status(XmSpecial_LogF(x, &v, &eb), XM_OK, "LogF 随机点成功");
            CheckPointF32(c, "LogF 随机点与 MPFR 正确舍入的 f32 逐位相同", v, xmref::LogRefF(x),
                          eb, stats);
        }
        if (x > -87.0f && x < 88.0f) {
            c.Status(XmSpecial_ExpF(x, &v, &eb), XM_OK, "ExpF 随机点成功");
            CheckPointF32(c, "ExpF 随机点与 MPFR 正确舍入的 f32 逐位相同", v, xmref::ExpRefF(x),
                          eb, stats);
        }
        if (x > 0.0f && x < 35.0f) {
            c.Status(XmSpecial_GammaF(x, &v, &eb), XM_OK, "GammaF 随机点成功");
            CheckPointF32(c, "GammaF 随机点与 MPFR 正确舍入的 f32 逐位相同", v,
                          xmref::GammaRefF(x), eb, stats, !IsExactFactorialArgF32(static_cast<double>(x)));
            c.Status(XmSpecial_LGammaF(x, &v, &eb), XM_OK, "LGammaF 随机点成功");
            CheckPointF32(c, "LGammaF 随机点与 MPFR 正确舍入的 f32 逐位相同", v,
                          xmref::LGammaRefF(x), eb, stats);
            c.Status(XmSpecial_GammaIncF(x, x, &v, &eb), XM_OK, "GammaIncF 随机点成功");
            CheckPointF32(c, "GammaIncF 随机点与 MPFR 正确舍入的 f32 逐位相同", v,
                          xmref::GammaIncRefF(x, x), eb, stats);
        }
        c.Status(XmSpecial_ErfF(x, &v, &eb), XM_OK, "ErfF 随机点成功");
        CheckPointF32Ulp(c, "ErfF 随机点与 MPFR 的 f32 真值相差不超过 1 ulp32", v,
                         xmref::ErfRefF(x), eb, erfStats, xmref::XM_REF_ERF, static_cast<double>(x), 1);
        c.Status(XmSpecial_ErfcF(x, &v, &eb), XM_OK, "ErfcF 随机点成功");
        CheckPointF32Ulp(c, "ErfcF 随机点与 MPFR 的 f32 真值相差不超过 1 ulp32", v,
                         xmref::ErfcRefF(x), eb, erfcStats, xmref::XM_REF_ERFC,
                         static_cast<double>(x), 1);
    }
}

/* ───────────────────────────────────────────────────────────────────────────
 * Elementary 族
 * -------------------------------------------------------------------------- */

int RunElementary(xmt::Case& c, UlpStats& stats)
{
    /* 正确舍入档（11 篇 §4.15）：exp / log / sin / cos 的断言形式是"逐位相等"
     * ⇒ ULP 档取 0。 */
    const double kExactUlp = 0.0;

    const double kGrid[] = {0.0,   0.5,   -0.5,  1.0,   -1.0,   1.5,   -1.5,  2.0,
                             -2.0,  3.14159265358979, -3.14159265358979, 10.0, -10.0, 100.0,
                             -100.0, 1000.0, -1000.0, 1.0e6, -1.0e6, 1.0e10, -1.0e10};
    const int kGridN = static_cast<int>(sizeof(kGrid) / sizeof(kGrid[0]));

    for (int i = 0; i < kGridN; ++i) {
        const double x = kGrid[i];
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};

        const XmStatus st = XmSpecial_Exp(x, &v, &eb);
        if (st == XM_OK) {
            CheckPoint(c, "exp 与 MPFR 逐位相等", x, v, xmref::ExpRef(x), eb, kExactUlp, stats);
            CheckBound(c, "exp 误差界有效", v, eb);
            CheckTrueBound(c, "exp 的界覆盖真实误差", xmref::XM_REF_EXP, x, 0.0, v, eb);
        } else {
            /* exp 在 x > 709.78 处溢出 ⇒ XM_NUMERIC（负路径另测） */
            c.Status(st, XM_NUMERIC, "exp 溢出点返回 XM_NUMERIC");
        }

        const XmStatus stc = XmSpecial_Cos(x, &v, &eb);
        c.Status(stc, XM_OK, "cos 正常点成功");
        CheckPoint(c, "cos 与 MPFR 逐位相等", x, v, xmref::CosRef(x), eb, kExactUlp, stats);
        CheckBound(c, "cos 误差界有效", v, eb);
        CheckTrueBound(c, "cos 的界覆盖真实误差", xmref::XM_REF_COS, x, 0.0, v, eb);

        const XmStatus sts = XmSpecial_Sin(x, &v, &eb);
        c.Status(sts, XM_OK, "sin 正常点成功");
        CheckPoint(c, "sin 与 MPFR 逐位相等", x, v, xmref::SinRef(x), eb, kExactUlp, stats);
        CheckBound(c, "sin 误差界有效", v, eb);
        CheckTrueBound(c, "sin 的界覆盖真实误差", xmref::XM_REF_SIN, x, 0.0, v, eb);

        if (x > 0.0) {
            const XmStatus stl = XmSpecial_Log(x, &v, &eb);
            c.Status(stl, XM_OK, "log 正常点成功");
            CheckPoint(c, "log 与 MPFR 逐位相等", x, v, xmref::LogRef(x), eb, kExactUlp, stats);
            CheckBound(c, "log 误差界有效", v, eb);
            CheckTrueBound(c, "log 的界覆盖真实误差", xmref::XM_REF_LOG, x, 0.0, v, eb);
        }
    }

    /* 随机点集（可复现种子） */
    uint64_t state = 0x5EED1234ABCD0001ULL;
    for (int i = 0; i < 200; ++i) {
        const double x = NextPoint(&state, -100.0, 100.0);
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Exp(x, &v, &eb), XM_OK, "exp 随机点成功");
        CheckPoint(c, "exp 随机点与 MPFR 逐位相等", x, v, xmref::ExpRef(x), eb, kExactUlp, stats);
        CheckTrueBound(c, "exp 随机点的界覆盖真实误差", xmref::XM_REF_EXP, x, 0.0, v, eb);
        c.Status(XmSpecial_Sin(x, &v, &eb), XM_OK, "sin 随机点成功");
        CheckPoint(c, "sin 随机点与 MPFR 逐位相等", x, v, xmref::SinRef(x), eb, kExactUlp, stats);
        CheckTrueBound(c, "sin 随机点的界覆盖真实误差", xmref::XM_REF_SIN, x, 0.0, v, eb);
        c.Status(XmSpecial_Cos(x, &v, &eb), XM_OK, "cos 随机点成功");
        CheckPoint(c, "cos 随机点与 MPFR 逐位相等", x, v, xmref::CosRef(x), eb, kExactUlp, stats);
        CheckTrueBound(c, "cos 随机点的界覆盖真实误差", xmref::XM_REF_COS, x, 0.0, v, eb);
        const double p = 1.0 + NextPoint(&state, 0.0, 10.0);
        c.Status(XmSpecial_Log(p, &v, &eb), XM_OK, "log 随机点成功");
        CheckPoint(c, "log 随机点与 MPFR 逐位相等", x, v, xmref::LogRef(p), eb, kExactUlp, stats);
        CheckTrueBound(c, "log 随机点的界覆盖真实误差", xmref::XM_REF_LOG, p, 0.0, v, eb);
    }

    /* pow：族级档（头文件写 <= 8·ulp） */
    for (int i = 0; i < kGridN; ++i) {
        const double x = kGrid[i];
        for (int e = -3; e <= 3; ++e) {
            const double y = static_cast<double>(e);
            double v = 0.0;
            XmErrBound eb{0.0, 0.0};
            const XmStatus st = XmSpecial_Pow(x, y, &v, &eb);
            if (st != XM_OK) {
                continue;  // 负底数 + 非整数指数是定义域外（负路径另测）
            }
            CheckPoint(c, "pow 与 MPFR 逐点对账", x, v, xmref::PowRef(x, y), eb, 8.0, stats);
            CheckBound(c, "pow 误差界有效", v, eb);
            CheckTrueBound(c, "pow 的界覆盖真实误差", xmref::XM_REF_POW, x, y, v, eb);
        }
    }

    /* 其余族级档函数（<= 4·ulp，头注释声明） */
    for (int i = 0; i < kGridN; ++i) {
        const double x = kGrid[i];
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        if (XmSpecial_Tan(x, &v, &eb) == XM_OK) {
            CheckPoint(c, "tan 与 MPFR 逐点对账", x, v, xmref::TanRef(x), eb, 4.0, stats);
            CheckBound(c, "tan 误差界有效", v, eb);
            CheckTrueBound(c, "tan 的界覆盖真实误差", xmref::XM_REF_TAN, x, 0.0, v, eb);
        }
        if (XmSpecial_Atan(x, &v, &eb) == XM_OK) {
            CheckPoint(c, "atan 与 MPFR 逐点对账", x, v, xmref::AtanRef(x), eb, 4.0, stats);
            CheckBound(c, "atan 误差界有效", v, eb);
            CheckTrueBound(c, "atan 的界覆盖真实误差", xmref::XM_REF_ATAN, x, 0.0, v, eb);
        }
        if (XmSpecial_Sinh(x, &v, &eb) == XM_OK) {
            CheckPoint(c, "sinh 与 MPFR 逐点对账", x, v, xmref::SinhRef(x), eb, 4.0, stats);
            CheckBound(c, "sinh 误差界有效", v, eb);
            CheckTrueBound(c, "sinh 的界覆盖真实误差", xmref::XM_REF_SINH, x, 0.0, v, eb);
        }
        if (XmSpecial_Cosh(x, &v, &eb) == XM_OK) {
            CheckPoint(c, "cosh 与 MPFR 逐点对账", x, v, xmref::CoshRef(x), eb, 4.0, stats);
            CheckBound(c, "cosh 误差界有效", v, eb);
            CheckTrueBound(c, "cosh 的界覆盖真实误差", xmref::XM_REF_COSH, x, 0.0, v, eb);
        }
        if (XmSpecial_Tanh(x, &v, &eb) == XM_OK) {
            CheckPoint(c, "tanh 与 MPFR 逐点对账", x, v, xmref::TanhRef(x), eb, 4.0, stats);
            CheckBound(c, "tanh 误差界有效", v, eb);
            CheckTrueBound(c, "tanh 的界覆盖真实误差", xmref::XM_REF_TANH, x, 0.0, v, eb);
        }
        if (std::fabs(x) <= 1.0) {
            if (XmSpecial_Asin(x, &v, &eb) == XM_OK) {
                CheckPoint(c, "asin 与 MPFR 逐点对账", x, v, xmref::AsinRef(x), eb, 4.0, stats);
                CheckBound(c, "asin 误差界有效", v, eb);
                CheckTrueBound(c, "asin 的界覆盖真实误差", xmref::XM_REF_ASIN, x, 0.0, v, eb);
            }
            if (XmSpecial_Acos(x, &v, &eb) == XM_OK) {
                CheckPoint(c, "acos 与 MPFR 逐点对账", x, v, xmref::AcosRef(x), eb, 4.0, stats);
                CheckBound(c, "acos 误差界有效", v, eb);
                CheckTrueBound(c, "acos 的界覆盖真实误差", xmref::XM_REF_ACOS, x, 0.0, v, eb);
            }
        }
        if (XmSpecial_Atan2(x, 0.5, &v, &eb) == XM_OK) {
            CheckPoint(c, "atan2 与 MPFR 逐点对账", x, v, xmref::Atan2Ref(x, 0.5), eb, 4.0, stats);
            CheckBound(c, "atan2 误差界有效", v, eb);
            CheckTrueBound(c, "atan2 的界覆盖真实误差", xmref::XM_REF_ATAN2, x, 0.5, v, eb);
        }
    }
    return 0;
}

/* ───────────────────────────────────────────────────────────────────────────
 * Gamma 族
 * -------------------------------------------------------------------------- */

int RunGamma(xmt::Case& c, UlpStats& stats)
{
    /* Γ / lgamma 是**正确舍入档**（头注释：误差 <= 0.5·ulp）⇒ ULP 档取 1。 */
    const double kGammaUlp = 1.0;
    /* 不完全 Γ 走族级档（头注释未逐条声明 ⇒ 取 8·ulp 的族档） */
    const double kGammaIncUlp = 8.0;

    const double kGrid[] = {0.1,   0.5,   1.0,   1.5,   2.0,   3.0,   4.5,   7.0,
                             10.0,  20.0,  50.0,  100.0,  170.0,  -0.5,  -1.5,  -2.5,
                             -3.7,  -10.25, 0.001, 100.125};
    const int kGridN = static_cast<int>(sizeof(kGrid) / sizeof(kGrid[0]));

    for (int i = 0; i < kGridN; ++i) {
        const double x = kGrid[i];
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        if (XmSpecial_Gamma(x, &v, &eb) == XM_OK) {
            CheckPoint(c, "Gamma 与 MPFR 逐点对账", x, v, xmref::GammaRef(x), eb, kGammaUlp, stats);
            CheckBound(c, "Gamma 误差界有效", v, eb);
            CheckTrueBound(c, "Gamma 的界覆盖真实误差", xmref::XM_REF_GAMMA, x, 0.0, v, eb);
        }
        if (XmSpecial_LGamma(x, &v, &eb) == XM_OK) {
            CheckPoint(c, "LGamma 与 MPFR 逐点对账", x, v, xmref::LGammaRef(x), eb, kGammaUlp, stats);
            CheckBound(c, "LGamma 误差界有效", v, eb);
            CheckTrueBound(c, "LGamma 的界覆盖真实误差", xmref::XM_REF_LGAMMA, x, 0.0, v, eb);
        }
    }

    /* 不完全 Γ：a > 0，x >= 0 */
    const double kA[] = {0.5, 1.0, 2.0, 3.5, 10.0};
    const double kX[] = {0.0, 0.1, 1.0, 2.5, 10.0, 40.0};
    for (int i = 0; i < 5; ++i) {
        for (int j = 0; j < 6; ++j) {
            double v = 0.0;
            XmErrBound eb{0.0, 0.0};
            if (XmSpecial_GammaInc(kA[i], kX[j], &v, &eb) == XM_OK) {
                char msg[224];
                std::snprintf(msg, sizeof msg, "GammaInc 与 MPFR 逐点对账 (a=%.17g x=%.17g)", kA[i],
                              kX[j]);
                CheckPointMsg(c, msg, v, xmref::GammaIncRef(kA[i], kX[j]), eb, kGammaIncUlp, stats);
                CheckBound(c, "GammaInc 误差界有效", v, eb);
                CheckTrueBound(c, "GammaInc 的界覆盖真实误差", xmref::XM_REF_GAMMAINC, kA[i], kX[j], v, eb);
            }
        }
    }
    return 0;
}

/* ───────────────────────────────────────────────────────────────────────────
 * 正交多项式族
 * -------------------------------------------------------------------------- */

int RunOrthogonal(xmt::Case& c, UlpStats& stats)
{
    /* 族档：**随阶数放大**（21 篇 §4.4：病态/累积输入不得用固定 N）。
     * n 步 Clenshaw 的舍入累积为 O(n·u) ⇒ 档取 8·n（n = 0/1 时另有精确路径）。 */
    const uint8_t kFamilies[] = {XM_ORTHO_LEGENDRE, XM_ORTHO_CHEBYSHEV, XM_ORTHO_JACOBI,
                                 XM_ORTHO_HERMITE, XM_ORTHO_GEGENBAUER, XM_ORTHO_LAGUERRE};
    const int32_t kOrders[] = {0, 1, 2, 3, 5, 10, 20, 40};
    const double kXs[] = {-1.0, -0.75, -0.5, -0.1, 0.0, 0.1, 0.3, 0.5, 0.75, 1.0};

    for (int f = 0; f < 6; ++f) {
        for (int o = 0; o < 8; ++o) {
            const int32_t n = kOrders[o];
            for (int xi = 0; xi < 10; ++xi) {
                const double x = kXs[xi];
                double params[2] = {0.0, 0.0};
                const double* pp = nullptr;
                if (kFamilies[f] == XM_ORTHO_JACOBI) {
                    params[0] = 0.5;
                    params[1] = -0.25;
                    pp = params;
                } else if (kFamilies[f] == XM_ORTHO_GEGENBAUER) {
                    params[0] = 1.25;
                    pp = params;
                }
                double v = 0.0;
                XmErrBound eb{0.0, 0.0};
                const XmStatus st = XmSpecial_OrthoEval(kFamilies[f], n, pp, x, &v, &eb);
                c.Status(st, XM_OK, "正交多项式正常点成功");
                if (st != XM_OK) {
                    continue;
                }
                const double ref = xmref::OrthoRef(kFamilies[f], n, pp, x);
                /* 档位：8·n（n 步递推的舍入累积）；n = 0 是精确路径 ⇒ 0 ULP */
                const double ulpTol = (n == 0) ? 0.0 : (4.0 + 8.0 * static_cast<double>(n));
                char msg[224];
                std::snprintf(msg, sizeof msg, "正交多项式与 MPFR 逐点对账 (fam=%u n=%d x=%.17g)",
                              static_cast<unsigned>(kFamilies[f]), static_cast<int>(n), x);
                CheckPointMsg(c, msg, v, ref, eb, ulpTol, stats);
                CheckBound(c, "正交多项式误差界有效", v, eb);
                CheckTrueBoundOrtho(c, "正交多项式的界覆盖真实误差", kFamilies[f], n, pp, x, v, eb);
            }
        }
    }

    /* 支撑区间外（|x| > 1）：前向递推路径，仍须对账 */
    const double kOut[] = {1.5, 2.0, 5.0, -1.5, -2.0};
    for (int f = 0; f < 6; ++f) {
        for (int o = 3; o < 8; ++o) {
            const int32_t n = kOrders[o];
            for (int xi = 0; xi < 5; ++xi) {
                const double x = kOut[xi];
                double params[2] = {0.0, 0.0};
                const double* pp = nullptr;
                if (kFamilies[f] == XM_ORTHO_JACOBI) {
                    params[0] = 0.5;
                    params[1] = -0.25;
                    pp = params;
                } else if (kFamilies[f] == XM_ORTHO_GEGENBAUER) {
                    params[0] = 1.25;
                    pp = params;
                }
                double v = 0.0;
                XmErrBound eb{0.0, 0.0};
                if (XmSpecial_OrthoEval(kFamilies[f], n, pp, x, &v, &eb) == XM_OK) {
                    const double ref = xmref::OrthoRef(kFamilies[f], n, pp, x);
                    const double ulpTol = 64.0 * static_cast<double>(n);
                    char msg[224];
                    std::snprintf(msg, sizeof msg,
                                  "正交多项式（|x|>1）与 MPFR 逐点对账 (fam=%u n=%d x=%.17g)",
                                  static_cast<unsigned>(kFamilies[f]), static_cast<int>(n), x);
                    CheckPointMsg(c, msg, v, ref, eb, ulpTol, stats);
                    CheckBound(c, "正交多项式（|x|>1）误差界有效", v, eb);
                    CheckTrueBoundOrtho(c, "正交多项式（|x|>1）的界覆盖真实误差", kFamilies[f], n, pp, x,
                                        v, eb);
                }
            }
        }
    }
    return 0;
}

/* ───────────────────────────────────────────────────────────────────────────
 * 误差函数族
 * -------------------------------------------------------------------------- */

int RunErrorFunction(xmt::Case& c, UlpStats& stats)
{
    /* 族档：良态特殊函数 2–8 ULP（21 篇 §4.4）⇒ 取 8 ULP */
    const double kErfUlp = 8.0;

    const double kGrid[] = {0.0,   0.1,   -0.1,  0.25,  -0.25, 0.5,   -0.5,  1.0,
                             -1.0,  1.5,   -1.5,  2.0,   -2.0,  2.5,   -2.5,  3.0,
                             -3.0,  4.0,   -4.0,  5.0,   -5.0,  6.0,   -6.0,  8.0,
                             10.0,  -10.0, 15.0,  20.0,  -20.0, 26.0,  -26.0};
    const int kGridN = static_cast<int>(sizeof(kGrid) / sizeof(kGrid[0]));

    for (int i = 0; i < kGridN; ++i) {
        const double x = kGrid[i];
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        const XmStatus ste = XmSpecial_Erf(x, &v, &eb);
        c.Status(ste, XM_OK, "erf 正常点成功");
        if (ste == XM_OK) {
            CheckPoint(c, "erf 与 MPFR 逐点对账", x, v, xmref::ErfRef(x), eb, kErfUlp, stats);
            CheckBound(c, "erf 误差界有效", v, eb);
            CheckTrueBound(c, "erf 的界覆盖真实误差", xmref::XM_REF_ERF, x, 0.0, v, eb);
        }
        const XmStatus stc = XmSpecial_Erfc(x, &v, &eb);
        c.Status(stc, XM_OK, "erfc 正常点成功");
        if (stc == XM_OK) {
            const double ref = xmref::ErfcRef(x);
            if (std::fabs(ref) > 1.0e-300) {
                CheckPoint(c, "erfc 与 MPFR 逐点对账", x, v, ref, eb, kErfUlp, stats);
                CheckBound(c, "erfc 误差界有效", v, eb);
            }
            /* ⚠ x < 0 的整段必须单独守住"界覆盖真实误差"：erfc(x) = 2 − erfc(−x)
             * 的结果要**再舍入一次到 double** ⇒ 这一步的舍入误差若漏计，自报界
             * 会比真实误差小一个数量级（曾实测：x = −1 时真实误差 8.62e-17 而
             * 自报界 1.39e-17；x = −6 时真实误差 2.15e-17 而自报界 1.58e-30）。 */
            CheckTrueBound(c, "erfc 的界覆盖真实误差", xmref::XM_REF_ERFC, x, 0.0, v, eb);
        }
    }

    /* 随机点集 */
    uint64_t state = 0xC0FFEE0000ABCDEFULL;
    for (int i = 0; i < 300; ++i) {
        const double x = NextPoint(&state, -6.0, 6.0);
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Erf(x, &v, &eb), XM_OK, "erf 随机点成功");
        CheckPoint(c, "erf 随机点与 MPFR 逐点对账", x, v, xmref::ErfRef(x), eb, kErfUlp, stats);
        CheckTrueBound(c, "erf 随机点的界覆盖真实误差", xmref::XM_REF_ERF, x, 0.0, v, eb);
        c.Status(XmSpecial_Erfc(x, &v, &eb), XM_OK, "erfc 随机点成功");
        CheckPoint(c, "erfc 随机点与 MPFR 逐点对账", x, v, xmref::ErfcRef(x), eb, kErfUlp, stats);
        CheckTrueBound(c, "erfc 随机点的界覆盖真实误差", xmref::XM_REF_ERFC, x, 0.0, v, eb);
    }
    return 0;
}

} /* namespace */

int XmTest_SpecialRef_Elementary_Run(void)
{
    xmt::Case c;
    UlpStats stats;
    RunElementary(c, stats);
    std::printf("  [实测] Elementary 最大 ULP 偏差 = %.0f @ %s\n", stats.maxUlp, stats.where);
    return c.Report("SpecialRefElementary");
}

int XmTest_SpecialRef_Gamma_Run(void)
{
    xmt::Case c;
    UlpStats stats;
    RunGamma(c, stats);
    std::printf("  [实测] Gamma 最大 ULP 偏差 = %.0f @ %s\n", stats.maxUlp, stats.where);
    return c.Report("SpecialRefGamma");
}

int XmTest_SpecialRef_Orthogonal_Run(void)
{
    xmt::Case c;
    UlpStats stats;
    RunOrthogonal(c, stats);
    std::printf("  [实测] Orthogonal 最大 ULP 偏差 = %.0f @ %s\n", stats.maxUlp, stats.where);
    return c.Report("SpecialRefOrthogonal");
}

int XmTest_SpecialRef_ErrorFunction_Run(void)
{
    xmt::Case c;
    UlpStats stats;
    RunErrorFunction(c, stats);
    std::printf("  [实测] ErrorFunction 最大 ULP 偏差 = %.0f @ %s\n", stats.maxUlp, stats.where);
    return c.Report("SpecialRefErrorFunction");
}

int XmTest_SpecialRef_F32_Run(void)
{
    xmt::Case c;
    UlpStats stats;
    UlpStats erfStats;
    UlpStats erfcStats;
    RunF32Tier(c, stats, erfStats, erfcStats);
    /* ★ 两档分开报（交付报告要**逐族**读数，不能只报一个总最大值）：
     *   ① 单次舍入档（exp / log / sin / cos / Γ / lΓ / Γinc）：逐位相等 ⇒ ULP32 = 0；
     *   ② 二次舍入档（erf / erfc，f64 → f32）：判据是 ULP32 <= 1。 */
    std::printf("  [实测] f32 单次舍入档（exp/log/sin/cos/Γ/lΓ/Γinc）最大 ULP32 = %.0f @ %s\n",
                stats.maxUlp, stats.where);
    std::printf("  [实测] f32 二次舍入档 ErfF 最大 ULP32 = %.0f @ %s\n", erfStats.maxUlp,
                erfStats.where);
    std::printf("  [实测] f32 二次舍入档 ErfcF 最大 ULP32 = %.0f @ %s\n", erfcStats.maxUlp,
                erfcStats.where);
    return c.Report("SpecialRefF32");
}

int main(int argc, char** argv)
{
    static const xmt::Suite kSuites[] = {
        {"SpecialRefElementary", XmTest_SpecialRef_Elementary_Run},
        {"SpecialRefGamma", XmTest_SpecialRef_Gamma_Run},
        {"SpecialRefOrthogonal", XmTest_SpecialRef_Orthogonal_Run},
        {"SpecialRefErrorFunction", XmTest_SpecialRef_ErrorFunction_Run},
        {"SpecialRefF32", XmTest_SpecialRef_F32_Run},
    };
    return xmt::RunAll(kSuites, static_cast<int>(sizeof(kSuites) / sizeof(kSuites[0])), argc, argv);
}
