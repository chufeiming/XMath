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
 *      2026-11-15  rev4 **L7 剩余 10 个 f32 入口的参照对账**（R12 波 W-L7F32）：
 *                         ① 新增套件 `SpecialRefF32Remainder`：acos / asin /
 *                         atan / atan2 / cosh / OrthoEval / pow / sinh / tan /
 *                         tanh 十个 f32 入口的 **MPFR 逐点对账**（判据
 *                         **ULP32 ≤ 1**，二次舍入档）+ **域边界**（|x| > 1 的
 *                         XM_DOMAIN、归约有效域外的 XM_UNSUPPORTED、f32 溢出域的
 *                         XM_NUMERIC、负底数非整数指数的 XM_DOMAIN）+ **失败不
 *                         写出参**的哨兵法 + NaN 入参的 XM_BAD_PARAM；
 *                         ② 新增 `CheckPointF32Ulp2`（**支持双参族** atan2 /
 *                         pow ⇒ R11 版本的 b 恒为 0，对双参族会取到错的真值）
 *                         与 `CheckPointF32UlpOrtho`（真值取自**显式求和**
 *                         oracle）；③ 新增**逐位相等的精确点**一组 ⇒ 把判别力
 *                         钉在 **1 ulp32 级别**（容差判据「≤ 1 ulp32」按定义
 *                         吸收 1 ulp32 ⇒ 只靠容差测不出 1 ulp 的错误）。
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

/* ═══════════════════════════════════════════════════════════════════════════
 * R12 波（W-L7F32）：L7 剩余 10 个 f32 入口的逐点对账
 *
 * **判据**：本组 10 个入口的被测实现**全部**把已舍入的 f64 中间结果再舍入到
 * f32（11 篇 §4.15.1 的 X 类残留扫描：SinCos.cpp 的 2 处 + Hyperbolic.cpp 的
 * 1 处 + Pow.cpp 的 1 处 + Ortho.cpp 的 1 处）⇒ 属**二次舍入档** ⇒
 * **ULP32 ≤ 1**（**不是**逐位相等）。
 *
 * ★ **判别力的结构性事实（必须写清楚，否则会被误读为"测不严"）**：
 *   「ULP32 ≤ 1」这一容差**按定义**吸收 1 个 ulp32 的偏差 ⇒ 只靠容差判据
 *   **测不出**"结果差 1 个 ulp"的错误 ⇒ 本组另立一组**逐位相等**的断言，
 *   钉在"真值在 f32 中可精确表示"的点上（asin(0)=0、acos(1)=0、atan(0)=0、
 *   atan2(0,0)=0、cosh(0)=1、sinh(0)=0、tanh(0)=0、tan(0)=0、
 *   pow(2,10)=1024、P_n(1)=1 …）⇒ 判别力被钉在 **1 ulp32 级别**
 *   （变异测试的 1-ulp 变异体正是靠这一组转红）。
 *
 * **参照路径（不同源）**：九个初等入口走 MPFR 的**同名超越函数**；正交多项式
 * 走**显式有限和** oracle（六族闭式）⇒ 与被测的 Clenshaw / 三项递推**无共用
 * 公式**（详见 `SpecialRef.cpp` 的文件头说明）。
 * ========================================================================== */

/// f32 档剩余 10 个入口的**逐入口**读数（ULP32 偏差 + 覆盖点数）
struct F32EntryReading {
    UlpStats ulp;     ///< 实测 ULP32 偏差（最大）
    int points = 0;   ///< 覆盖点数
};

/// 10 个入口的逐入口读数容器（**按入口各持一份**；无文件作用域可变状态）
struct F32RemainderStats {
    F32EntryReading acosS;
    F32EntryReading asinS;
    F32EntryReading atanS;
    F32EntryReading atan2S;
    F32EntryReading coshS;
    F32EntryReading orthoS;
    F32EntryReading powS;
    F32EntryReading sinhS;
    F32EntryReading tanS;
    F32EntryReading tanhS;
};

/// 值是否为**零**（**带符号零都算**；IEEE 754 的 ±0 是同一个数学值 0）
/// @note **为什么不能逐位比 0**：被测的多项式求值会自然地产生 **−0**（例如
///       H_3(0) 的 Clenshaw 工作区里 `s = r·c` 得到 −0 ⇒ 最终 `combo = −0 + −0`）
///       ⇒ 而 MPFR 参照给 +0 ⇒ 逐位比较会把"符号不同的同一个零"判成不一致
///       ⇒ 零值断言一律用本助手（数学值相同 ⇒ 判通过）。
bool IsZeroF32(float f)
{
    const uint32_t b = FloatBits(f);
    return (b == 0U) || (b == 0x80000000U);
}

/// double 的位模式（哨兵法比较用；**禁**浮点 `==` 作逻辑判断：22 篇 §4）
uint64_t DoubleBits(double d)
{
    uint64_t b = 0;
    std::memcpy(&b, &d, sizeof b);
    return b;
}

/// f32 档「二次舍入档」的逐点判据：**ULP32 ≤ tol** + 自报界覆盖真实误差
/// @param[in] fam 参照族（决定 MPFR 的真值算法）
/// @param[in] a   第一入参（atan2 用 y、pow 用 x）
/// @param[in] b   第二入参（atan2 用 x、pow 用 y；其余族忽略）
/// @note 与 R11 的 `CheckPointF32Ulp` 同形，但**支持双参族**（atan2 / pow）
///       ⇒ R11 版本的 b 恒为 0 ⇒ 对双参族会取到**错的**真值。
void CheckPointF32Ulp2(xmt::Case& c, const char* tag, float got, float ref, const XmErrBound& eb,
                        F32EntryReading& st, xmref::XmRefFamily fam, double a, double b, int64_t tol)
{
    const int64_t d = xmref::UlpDistanceF32(got, ref);
    char msg[224];
    std::snprintf(msg, sizeof msg, "%s (a=%.9g b=%.9g ulp32=%lld)", tag, a, b,
                  static_cast<long long>(d));
    c.Check(d <= tol, msg);
    const double halfUlp = HalfUlpF32(got);
    /* ★ 「自报界含末位舍入项」**或**「该点是真精确点」：
     *   实现对**真精确**的结果（如 pow(x,0)=1、pow(1,y)=1、正交 n=0）合法地给
     *   err = {0, 0}（03 篇 §3.1：用 0 冒充"精确"是错的，但**真精确**时 0 是对的）
     *   ⇒ 不能无条件要求 abs >= 0.5·ulp32。
     *   ⇒ 放行条件是**两个同时成立**：err.abs == 0 **且** 被测值与参照**逐位相同**
     *   ⇒ 一旦值算错，第一条即假 ⇒ 第二条仍要求 abs >= 0.5·ulp32 ⇒ **不放松**。 */
    const bool exactPoint = (eb.abs == 0.0) && (FloatBits(got) == FloatBits(ref));
    char bmsg[224];
    std::snprintf(bmsg, sizeof bmsg, "%s：自报界含末位舍入项（>= 0.5·ulp32），或该点为真精确点", tag);
    c.Check(exactPoint || (eb.abs >= halfUlp), bmsg);
    const double effective = EffectiveBound(eb, static_cast<double>(got));
    c.Check(std::isfinite(effective), "f32 档的有效上界有限");
    c.Check(effective >= 0.0, "f32 档的有效上界非负");
    const double trueErr = xmref::TrueAbsErr(fam, a, b, static_cast<double>(got));
    c.Near("f32 档的自报界覆盖 MPFR 实测的真实误差", trueErr, 0.0, effective,
           "D-22 有效上界 = max(err.abs, err.rel*|value|)；MPFR 256 位，向上取整");
    if (static_cast<double>(d) > st.ulp.maxUlp) {
        st.ulp.maxUlp = static_cast<double>(d);
        std::snprintf(st.ulp.where, sizeof st.ulp.where, "%s", msg);
    }
    ++st.points;
}

/// 正交族的 f32 档逐点判据（真值取自**显式求和** oracle；1024 位）
void CheckPointF32UlpOrtho(xmt::Case& c, const char* tag, float got, float ref, const XmErrBound& eb,
                            F32EntryReading& st, uint8_t family, int32_t n, const float* params,
                            float x, int64_t tol)
{
    const int64_t d = xmref::UlpDistanceF32(got, ref);
    char msg[224];
    std::snprintf(msg, sizeof msg, "%s (fam=%u n=%d x=%.9g ulp32=%lld)", tag,
                  static_cast<unsigned>(family), static_cast<int>(n), static_cast<double>(x),
                  static_cast<long long>(d));
    c.Check(d <= tol, msg);
    {
        const double halfUlp = HalfUlpF32(got);
        const bool exactPoint = (eb.abs == 0.0) && (FloatBits(got) == FloatBits(ref));
        char bmsg[320];
        std::snprintf(bmsg, sizeof bmsg,
                      "%s：自报界含末位舍入项（>= 0.5·ulp32），或该点为真精确点（fam=%u n=%d x=%.9g "
                      "got=%.9g ref=%.9g eb.abs=%.17g halfUlp=%.17g)",
                      tag, static_cast<unsigned>(family), static_cast<int>(n), static_cast<double>(x),
                      static_cast<double>(got), static_cast<double>(ref), eb.abs, halfUlp);
        c.Check(exactPoint || (eb.abs >= halfUlp), bmsg);
    }
    const double effective = EffectiveBound(eb, static_cast<double>(got));
    c.Check(std::isfinite(effective), "f32 档的有效上界有限");
    c.Check(effective >= 0.0, "f32 档的有效上界非负");
    const double trueErr = xmref::OrthoTrueAbsErrF(family, n, params, x, static_cast<double>(got));
    c.Near("f32 档的自报界覆盖 MPFR 实测的真实误差", trueErr, 0.0, effective,
           "D-22 有效上界 = max(err.abs, err.rel*|value|)；MPFR 1024 位显式求和，向上取整");
    if (static_cast<double>(d) > st.ulp.maxUlp) {
        st.ulp.maxUlp = static_cast<double>(d);
        std::snprintf(st.ulp.where, sizeof st.ulp.where, "%s", msg);
    }
    ++st.points;
}

/// 失败不写出参的**哨兵法**（22 篇 §3.1）：预置哨兵 ⇒ 调用失败后核对未被动
/// @note 出参**不得**在失败时被写（唯一例外是 `XM_OVERFLOW` 写"需求数"）；
///       本组入口**无** `XM_OVERFLOW` 语义 ⇒ 一律按"不写"判定。
void CheckFailNoWrite(xmt::Case& c, const char* what, XmStatus got, XmStatus expect, float vBefore,
                       float vAfter, const XmErrBound& ebBefore, const XmErrBound& ebAfter)
{
    c.Status(got, expect, what);
    c.Check(FloatBits(vAfter) == FloatBits(vBefore), "失败路径不写 value（哨兵法）");
    c.Check((DoubleBits(ebAfter.abs) == DoubleBits(ebBefore.abs)) &&
                (DoubleBits(ebAfter.rel) == DoubleBits(ebBefore.rel)),
            "失败路径不写 err（哨兵法）");
}

/// L7 剩余 10 个 f32 入口的逐点对账（R12 波 W-L7F32）
void RunF32RemainingTier(xmt::Case& c, F32RemainderStats& st)
{
    /* ── acos / asin：定义域 |x| <= 1（域外必须**诚实失败** XM_DOMAIN）───── */
    const float kUnit01[] = {-1.0f,  -0.999f, -0.9f,  -0.5f,  -0.25f, -0.1f,  -0.001f,
                             0.0f,   0.001f,  0.1f,   0.25f,  0.5f,   0.9f,   0.999f, 1.0f};
    const int kUnit01N = static_cast<int>(sizeof kUnit01 / sizeof kUnit01[0]);
    for (int i = 0; i < kUnit01N; ++i) {
        const float x = kUnit01[i];
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_AcosF(x, &v, &eb), XM_OK, "AcosF 域内点成功");
        CheckPointF32Ulp2(c, "AcosF 与 MPFR 的 f32 真值相差不超过 1 ulp32", v, xmref::AcosRefF(x),
                          eb, st.acosS, xmref::XM_REF_ACOS, static_cast<double>(x), 0.0, 1);
        c.Status(XmSpecial_AsinF(x, &v, &eb), XM_OK, "AsinF 域内点成功");
        CheckPointF32Ulp2(c, "AsinF 与 MPFR 的 f32 真值相差不超过 1 ulp32", v, xmref::AsinRefF(x),
                          eb, st.asinS, xmref::XM_REF_ASIN, static_cast<double>(x), 0.0, 1);
    }
    {
        uint64_t seed = 0xA50F1E0000000001ULL;
        for (int i = 0; i < 150; ++i) {
            const float x = static_cast<float>(NextPoint(&seed, -1.0, 1.0));
            float v = 0.0f;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_AcosF(x, &v, &eb), XM_OK, "AcosF 随机点成功");
            CheckPointF32Ulp2(c, "AcosF 随机点与 MPFR 的 f32 真值相差不超过 1 ulp32", v,
                              xmref::AcosRefF(x), eb, st.acosS, xmref::XM_REF_ACOS,
                              static_cast<double>(x), 0.0, 1);
            c.Status(XmSpecial_AsinF(x, &v, &eb), XM_OK, "AsinF 随机点成功");
            CheckPointF32Ulp2(c, "AsinF 随机点与 MPFR 的 f32 真值相差不超过 1 ulp32", v,
                              xmref::AsinRefF(x), eb, st.asinS, xmref::XM_REF_ASIN,
                              static_cast<double>(x), 0.0, 1);
        }
    }
    /* 域外：|x| > 1 ⇒ XM_DOMAIN 且**不写**出参（不得返回 NaN 充数） */
    {
        const float kOut[] = {1.0000001f, -1.0000001f, 2.0f, -2.0f, 1.0e6f, -1.0e6f};
        const int kOutN = static_cast<int>(sizeof kOut / sizeof kOut[0]);
        for (int i = 0; i < kOutN; ++i) {
            float v = 12345.0f;
            XmErrBound eb{7.0, 9.0};
            const XmErrBound ebBefore = eb;
            const float vBefore = v;
            CheckFailNoWrite(c, "AcosF 域外（|x| > 1）返回 XM_DOMAIN", XmSpecial_AcosF(kOut[i], &v, &eb),
                             XM_DOMAIN, vBefore, v, ebBefore, eb);
            v = 12345.0f;
            eb = XmErrBound{7.0, 9.0};
            CheckFailNoWrite(c, "AsinF 域外（|x| > 1）返回 XM_DOMAIN", XmSpecial_AsinF(kOut[i], &v, &eb),
                             XM_DOMAIN, vBefore, v, ebBefore, eb);
        }
    }

    /* ── atan：定义域 = 全实数 ────────────────────────────────────────────── */
    const float kAtanGrid[] = {-1.0e6f, -1.0e4f, -100.0f, -10.0f, -1.0f,  -0.5f, -0.1f, 0.0f,
                               0.1f,    0.5f,   1.0f,   10.0f,  100.0f, 1.0e4f, 1.0e6f};
    const int kAtanGridN = static_cast<int>(sizeof kAtanGrid / sizeof kAtanGrid[0]);
    for (int i = 0; i < kAtanGridN; ++i) {
        const float x = kAtanGrid[i];
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_AtanF(x, &v, &eb), XM_OK, "AtanF 正常点成功");
        CheckPointF32Ulp2(c, "AtanF 与 MPFR 的 f32 真值相差不超过 1 ulp32", v, xmref::AtanRefF(x), eb,
                          st.atanS, xmref::XM_REF_ATAN, static_cast<double>(x), 0.0, 1);
    }
    {
        uint64_t seed = 0xA50F1E0000000002ULL;
        for (int i = 0; i < 150; ++i) {
            const float x = static_cast<float>(NextPoint(&seed, -1.0e6, 1.0e6));
            float v = 0.0f;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_AtanF(x, &v, &eb), XM_OK, "AtanF 随机点成功");
            CheckPointF32Ulp2(c, "AtanF 随机点与 MPFR 的 f32 真值相差不超过 1 ulp32", v,
                              xmref::AtanRefF(x), eb, st.atanS, xmref::XM_REF_ATAN,
                              static_cast<double>(x), 0.0, 1);
        }
    }

    /* ── atan2：象限 + 原点 + 带符号零 ───────────────────────────────────── */
    const float kAtan2Grid[][2] = {
        {1.0f, 1.0f},    {-1.0f, 1.0f},   {1.0f, -1.0f},    {-1.0f, -1.0f},
        {3.0f, 4.0f},    {-3.0f, 4.0f},   {3.0f, -4.0f},    {-3.0f, -4.0f},
        {1.0f, 0.0f},    {-1.0f, 0.0f},   {0.0f, 1.0f},     {0.0f, -1.0f},
        {1.0e6f, 1.0e-6f}, {-1.0e6f, 1.0e-6f}, {1.0e-6f, 1.0e6f}, {1.0f, 1.0e-7f}};
    const int kAtan2GridN = static_cast<int>(sizeof kAtan2Grid / sizeof kAtan2Grid[0]);
    for (int i = 0; i < kAtan2GridN; ++i) {
        const float y = kAtan2Grid[i][0];
        const float x = kAtan2Grid[i][1];
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Atan2F(y, x, &v, &eb), XM_OK, "Atan2F 正常点成功");
        CheckPointF32Ulp2(c, "Atan2F 与 MPFR 的 f32 真值相差不超过 1 ulp32", v,
                          xmref::Atan2RefF(y, x), eb, st.atan2S, xmref::XM_REF_ATAN2,
                          static_cast<double>(y), static_cast<double>(x), 1);
    }
    {
        uint64_t seed = 0xA50F1E0000000003ULL;
        for (int i = 0; i < 150; ++i) {
            const float y = static_cast<float>(NextPoint(&seed, -1.0e6, 1.0e6));
            const float x = static_cast<float>(NextPoint(&seed, -1.0e6, 1.0e6));
            float v = 0.0f;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_Atan2F(y, x, &v, &eb), XM_OK, "Atan2F 随机点成功");
            CheckPointF32Ulp2(c, "Atan2F 随机点与 MPFR 的 f32 真值相差不超过 1 ulp32", v,
                              xmref::Atan2RefF(y, x), eb, st.atan2S, xmref::XM_REF_ATAN2,
                              static_cast<double>(y), static_cast<double>(x), 1);
        }
    }
    /* 原点语义：公共头明写「原点 (0, 0) 的返回值取 0」⇒ 逐位断言 0 */
    {
        float v = 1.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Atan2F(0.0f, 0.0f, &v, &eb), XM_OK, "Atan2F(0,0) 成功");
        c.Check(IsZeroF32(v), "Atan2F(0,0) = 0（零值：±0 皆可）（公共头契约：原点取 0）");
        v = 1.0f;
        eb = XmErrBound{0.0, 0.0};
        c.Status(XmSpecial_Atan2F(-0.0f, 0.0f, &v, &eb), XM_OK, "Atan2F(-0,+0) 成功");
        c.Check(IsZeroF32(v), "Atan2F(-0,+0) = 0（零值：±0 皆可）（公共头契约：原点取 0）");
    }
    /* atan2(±0, −0)：IEEE 754-2019 §9.2.1 给 **±π**（象限符号取 y 的符号位）。
     *   ★ 2026-11-15 订正（负责人裁定 D-129）：本组**原先钉住的是旧契约**
     *   （公共头只写「原点 (0,0) 取 0」⇒ 实现给 0，并把与 IEEE 的差异登记为
     *   「契约缺口」）⇒ D-129 已把公共头改成**可判定契约**（`x = −0.0` ⇒ ±π）
     *   并改了实现 ⇒ ⇒ 本组断言随之改为**逐位等于 ±(float)π**（与 11 篇 §4.15.2 一致）。
     *   ⇒ ★ 旧断言「= 0」在 D-129 落地后**必红**（R12 收口期 ctest 实测
     *   `SpecialRefF32Remainder` failed = 2 ⇒ 抓到）⇒ ⇒ 这正是「**契约变更 ⇒
     *   层内参照装置必须同批更新**」的实例。 */
    {
        constexpr float kPiF32 = 3.14159274101257324e+00f;  /* (float)π */
        float v = 1.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_Atan2F(0.0f, -0.0f, &v, &eb), XM_OK, "Atan2F(+0,-0) 成功");
        c.Check(v == kPiF32,
                "Atan2F(+0,-0) 逐位等于 +(float)π（IEEE 754 §9.2.1；公共头 rev7：x = −0.0 ⇒ ±π）");
        v = 1.0f;
        eb = XmErrBound{0.0, 0.0};
        c.Status(XmSpecial_Atan2F(-0.0f, -0.0f, &v, &eb), XM_OK, "Atan2F(-0,-0) 成功");
        c.Check(v == -kPiF32,
                "Atan2F(-0,-0) 逐位等于 -(float)π（象限符号取 y 的符号位）");
    }

    /* ── sinh / cosh / tanh ─────────────────────────────────────────────── */
    const float kHyperGrid[] = {-88.0f, -20.0f, -5.0f, -2.0f, -1.0f, -0.5f, -0.1f, 0.0f,
                                0.1f,   0.5f,   1.0f,  2.0f,  5.0f,  20.0f, 88.0f};
    const int kHyperGridN = static_cast<int>(sizeof kHyperGrid / sizeof kHyperGrid[0]);
    for (int i = 0; i < kHyperGridN; ++i) {
        const float x = kHyperGrid[i];
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_SinhF(x, &v, &eb), XM_OK, "SinhF 正常点成功");
        CheckPointF32Ulp2(c, "SinhF 与 MPFR 的 f32 真值相差不超过 1 ulp32", v, xmref::SinhRefF(x), eb,
                          st.sinhS, xmref::XM_REF_SINH, static_cast<double>(x), 0.0, 1);
        c.Status(XmSpecial_CoshF(x, &v, &eb), XM_OK, "CoshF 正常点成功");
        CheckPointF32Ulp2(c, "CoshF 与 MPFR 的 f32 真值相差不超过 1 ulp32", v, xmref::CoshRefF(x), eb,
                          st.coshS, xmref::XM_REF_COSH, static_cast<double>(x), 0.0, 1);
        c.Status(XmSpecial_TanhF(x, &v, &eb), XM_OK, "TanhF 正常点成功");
        CheckPointF32Ulp2(c, "TanhF 与 MPFR 的 f32 真值相差不超过 1 ulp32", v, xmref::TanhRefF(x), eb,
                          st.tanhS, xmref::XM_REF_TANH, static_cast<double>(x), 0.0, 1);
    }
    {
        uint64_t seed = 0xA50F1E0000000004ULL;
        for (int i = 0; i < 150; ++i) {
            const float x = static_cast<float>(NextPoint(&seed, -88.0, 88.0));
            float v = 0.0f;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_SinhF(x, &v, &eb), XM_OK, "SinhF 随机点成功");
            CheckPointF32Ulp2(c, "SinhF 随机点与 MPFR 的 f32 真值相差不超过 1 ulp32", v,
                              xmref::SinhRefF(x), eb, st.sinhS, xmref::XM_REF_SINH,
                              static_cast<double>(x), 0.0, 1);
            c.Status(XmSpecial_CoshF(x, &v, &eb), XM_OK, "CoshF 随机点成功");
            CheckPointF32Ulp2(c, "CoshF 随机点与 MPFR 的 f32 真值相差不超过 1 ulp32", v,
                              xmref::CoshRefF(x), eb, st.coshS, xmref::XM_REF_COSH,
                              static_cast<double>(x), 0.0, 1);
            c.Status(XmSpecial_TanhF(x, &v, &eb), XM_OK, "TanhF 随机点成功");
            CheckPointF32Ulp2(c, "TanhF 随机点与 MPFR 的 f32 真值相差不超过 1 ulp32", v,
                              xmref::TanhRefF(x), eb, st.tanhS, xmref::XM_REF_TANH,
                              static_cast<double>(x), 0.0, 1);
        }
    }
    /* 溢出边界：f32 档的 |x| > 89.4 ⇒ XM_NUMERIC（实现侧 kHyperOverflowHiF）
     * ⇒ 失败不写出参；89.4 本身仍在域内（cosh(89.4) ≈ 2.4e38 < FLT_MAX） */
    {
        const float kOver[] = {89.5f, -89.5f, 100.0f, -100.0f, 1.0e6f};
        const int kOverN = static_cast<int>(sizeof kOver / sizeof kOver[0]);
        for (int i = 0; i < kOverN; ++i) {
            float v = 12345.0f;
            XmErrBound eb{7.0, 9.0};
            const XmErrBound ebBefore = eb;
            const float vBefore = v;
            CheckFailNoWrite(c, "SinhF 溢出域（|x| > 89.4）返回 XM_NUMERIC",
                             XmSpecial_SinhF(kOver[i], &v, &eb), XM_NUMERIC, vBefore, v, ebBefore, eb);
            v = 12345.0f;
            eb = XmErrBound{7.0, 9.0};
            CheckFailNoWrite(c, "CoshF 溢出域（|x| > 89.4）返回 XM_NUMERIC",
                             XmSpecial_CoshF(kOver[i], &v, &eb), XM_NUMERIC, vBefore, v, ebBefore, eb);
        }
        /* ⚠ **tanh 与 sinh / cosh 共用同一条溢出门限**（公共头 `Elementary.h` 的
         *   `XmSpecial_TanhF` @retval 明写：「实现与 sinh / cosh **共用同一条**溢出
         *   门限 ⇒ tanh 在 |x| > 89.4 时同样判 XM_NUMERIC」）⇒ 这是**契约明写**的
         *   **保守拒绝**（真值 tanh(89.5) = 1 在 f32 内完全可表示）⇒ 按契约断言，
         *   并在交卷报告登记为"保守拒绝（契约如此，非缺陷）"。 */
        float v = 12345.0f;
        XmErrBound eb{7.0, 9.0};
        const XmErrBound ebBefore = eb;
        const float vBefore = v;
        CheckFailNoWrite(c, "TanhF 与 sinh/cosh 共用溢出门限 ⇒ |x| > 89.4 返回 XM_NUMERIC",
                         XmSpecial_TanhF(89.5f, &v, &eb), XM_NUMERIC, vBefore, v, ebBefore, eb);
    }

    /* ── tan：含极点邻域（病态区）与归约有效域边界 ───────────────────────── */
    const float kTanGrid[] = {-6.5f,  -3.2f, -1.5707964f, -1.5f, -0.75f, -0.1f, 0.0f,
                              0.1f,   0.75f,  1.5f,       1.5707964f, 3.2f,  6.5f,  100.0f};
    const int kTanGridN = static_cast<int>(sizeof kTanGrid / sizeof kTanGrid[0]);
    for (int i = 0; i < kTanGridN; ++i) {
        const float x = kTanGrid[i];
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_TanF(x, &v, &eb), XM_OK, "TanF 正常点成功");
        CheckPointF32Ulp2(c, "TanF 与 MPFR 的 f32 真值相差不超过 1 ulp32", v, xmref::TanRefF(x), eb,
                          st.tanS, xmref::XM_REF_TAN, static_cast<double>(x), 0.0, 1);
    }
    {
        uint64_t seed = 0xA50F1E0000000005ULL;
        for (int i = 0; i < 150; ++i) {
            const float x = static_cast<float>(NextPoint(&seed, -20.0, 20.0));
            float v = 0.0f;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_TanF(x, &v, &eb), XM_OK, "TanF 随机点成功");
            CheckPointF32Ulp2(c, "TanF 随机点与 MPFR 的 f32 真值相差不超过 1 ulp32", v,
                              xmref::TanRefF(x), eb, st.tanS, xmref::XM_REF_TAN,
                              static_cast<double>(x), 0.0, 1);
        }
    }
    /* 归约有效域边界：|x| = 2^53 仍成功；下一个 float（2^53 + 2^30）⇒ XM_UNSUPPORTED */
    {
        const float kEdge = 9007199254740992.0f;  /* 2^53（f32 可精确表示） */
        const float kEdgeOut = 9007199254740992.0f + 1073741824.0f;  /* 2^53 + 2^30 */
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_TanF(kEdge, &v, &eb), XM_OK, "TanF(|x| = 2^53) 仍成功（边界不误拒）");
        c.Check(Xm_IsFinite(static_cast<double>(v)), "TanF(|x| = 2^53) 结果有限");
        v = 12345.0f;
        eb = XmErrBound{7.0, 9.0};
        const XmErrBound ebBefore = eb;
        const float vBefore = v;
        CheckFailNoWrite(c, "TanF 归约有效域外（|x| > 2^53）返回 XM_UNSUPPORTED",
                         XmSpecial_TanF(kEdgeOut, &v, &eb), XM_UNSUPPORTED, vBefore, v, ebBefore, eb);
    }

    /* ── pow：整数指数（连乘路径）/ 一般指数（exp-log 路径）/ 负底数 / 域 ── */
    const float kPowGrid[][2] = {
        {2.0f, 10.0f},   {2.0f, 0.5f},    {2.0f, -1.0f},  {0.5f, 2.0f},  {10.0f, 0.1f},
        {1.5f, -0.25f},  {3.0f, 16.0f},   {3.0f, 17.0f},  {3.0f, -16.0f}, {7.0f, 0.3333333f},
        {0.5f, -3.0f},   {4.0f, 0.25f},   {1.0e-3f, 2.0f}, {1.0e3f, 3.0f}, {-2.0f, 3.0f},
        {-2.0f, -3.0f},  {-2.0f, 4.0f},   {-0.5f, 2.0f},  {-2.0f, 20.0f}, {2.0f, 0.0f}};
    const int kPowGridN = static_cast<int>(sizeof kPowGrid / sizeof kPowGrid[0]);
    for (int i = 0; i < kPowGridN; ++i) {
        const float x = kPowGrid[i][0];
        const float y = kPowGrid[i][1];
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_PowF(x, y, &v, &eb), XM_OK, "PowF 正常点成功");
        CheckPointF32Ulp2(c, "PowF 与 MPFR 的 f32 真值相差不超过 1 ulp32", v, xmref::PowRefF(x, y), eb,
                          st.powS, xmref::XM_REF_POW, static_cast<double>(x), static_cast<double>(y), 1);
    }
    {
        uint64_t seed = 0xA50F1E0000000006ULL;
        for (int i = 0; i < 150; ++i) {
            const float x = static_cast<float>(NextPoint(&seed, 0.01, 100.0));
            const float y = static_cast<float>(NextPoint(&seed, -10.0, 10.0));
            float v = 0.0f;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_PowF(x, y, &v, &eb), XM_OK, "PowF 随机点成功");
            CheckPointF32Ulp2(c, "PowF 随机点与 MPFR 的 f32 真值相差不超过 1 ulp32", v,
                              xmref::PowRefF(x, y), eb, st.powS, xmref::XM_REF_POW, static_cast<double>(x),
                              static_cast<double>(y), 1);
        }
        /* 负底数 + 整数指数（域内）：符号按指数奇偶 */
        for (int i = 0; i < 40; ++i) {
            const float x = -static_cast<float>(NextPoint(&seed, 0.5, 10.0));
            const float y = static_cast<float>(static_cast<int>(NextPoint(&seed, -8.0, 8.99)));
            float v = 0.0f;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_PowF(x, y, &v, &eb), XM_OK, "PowF 负底数 + 整数指数成功");
            CheckPointF32Ulp2(c, "PowF 负底数 + 整数指数与 MPFR 的 f32 真值相差不超过 1 ulp32", v,
                              xmref::PowRefF(x, y), eb, st.powS, xmref::XM_REF_POW, static_cast<double>(x),
                              static_cast<double>(y), 1);
        }
    }
    /* 域外：负底数 + 非整数指数 ⇒ XM_DOMAIN（**不得**返回 NaN 充数） */
    {
        const float kDom[][2] = {{-2.0f, 2.5f}, {-2.0f, 0.5f}, {-0.5f, 1.25f}, {-2.0f, 0.3333333f}};
        const int kDomN = static_cast<int>(sizeof kDom / sizeof kDom[0]);
        for (int i = 0; i < kDomN; ++i) {
            float v = 12345.0f;
            XmErrBound eb{7.0, 9.0};
            const XmErrBound ebBefore = eb;
            const float vBefore = v;
            CheckFailNoWrite(c, "PowF 负底数 + 非整数指数返回 XM_DOMAIN",
                             XmSpecial_PowF(kDom[i][0], kDom[i][1], &v, &eb), XM_DOMAIN, vBefore, v,
                             ebBefore, eb);
        }
    }
    /* 0 的幂：0^0 = 1（IEEE 约定）、0^正 = 0、0^负 ⇒ 溢出 ⇒ XM_NUMERIC */
    {
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_PowF(0.0f, 0.0f, &v, &eb), XM_OK, "PowF(0,0) 成功");
        c.Check(FloatBits(v) == FloatBits(1.0f), "PowF(0,0) = 1 逐位相等（IEEE 754 约定）");
        v = 0.0f;
        eb = XmErrBound{0.0, 0.0};
        c.Status(XmSpecial_PowF(0.0f, 3.0f, &v, &eb), XM_OK, "PowF(0,3) 成功");
        c.Check(IsZeroF32(v), "PowF(0,3) = 0（零值：±0 皆可）");
        v = 12345.0f;
        eb = XmErrBound{7.0, 9.0};
        const XmErrBound ebBefore = eb;
        const float vBefore = v;
        CheckFailNoWrite(c, "PowF(0, 负指数) 返回 XM_NUMERIC（0 的负次幂溢出）",
                         XmSpecial_PowF(0.0f, -1.0f, &v, &eb), XM_NUMERIC, vBefore, v, ebBefore, eb);
    }
    /* 溢出：底数过大 ⇒ 结果超出 f32 量程 ⇒ XM_NUMERIC */
    {
        float v = 12345.0f;
        XmErrBound eb{7.0, 9.0};
        const XmErrBound ebBefore = eb;
        const float vBefore = v;
        CheckFailNoWrite(c, "PowF 结果溢出 f32 量程返回 XM_NUMERIC",
                         XmSpecial_PowF(1.0e30f, 10.0f, &v, &eb), XM_NUMERIC, vBefore, v, ebBefore, eb);
    }

    /* ── OrthoEvalF：六族 × 阶数 × 求值点（Clenshaw 区与前向递推区都覆盖）── */
    {
        const float kLegX[] = {-2.0f, -1.0f, -0.5f, 0.0f, 0.5f, 1.0f, 2.0f};
        const float kHerX[] = {-3.0f, -1.0f, -0.5f, 0.0f, 0.5f, 1.0f, 3.0f};
        const float kLagX[] = {-1.0f, 0.0f, 0.5f, 1.0f, 2.0f, 4.0f};
        for (uint8_t fam = 0; fam <= XM_ORTHO_LAGUERRE; ++fam) {
            const int32_t nmax = (fam == XM_ORTHO_HERMITE) ? 8 : 12;
            const float* xs = (fam == XM_ORTHO_HERMITE) ? kHerX
                             : (fam == XM_ORTHO_LAGUERRE) ? kLagX
                                                          : kLegX;
            const int xn = static_cast<int>((fam == XM_ORTHO_HERMITE) ? (sizeof kHerX / sizeof kHerX[0])
                                       : (fam == XM_ORTHO_LAGUERRE)
                                           ? (sizeof kLagX / sizeof kLagX[0])
                                           : (sizeof kLegX / sizeof kLegX[0]));
            for (int32_t n = 0; n <= nmax; ++n) {
                for (int xi = 0; xi < xn; ++xi) {
                    const float x = xs[xi];
                    float params[2] = {0.0f, 0.0f};
                    const float* p = nullptr;
                    if (fam == XM_ORTHO_JACOBI) {
                        params[0] = 0.5f;
                        params[1] = -0.25f;
                        p = params;
                    } else if (fam == XM_ORTHO_GEGENBAUER) {
                        params[0] = 1.5f;
                        p = params;
                    }
                    float v = 0.0f;
                    XmErrBound eb{0.0, 0.0};
                    c.Status(XmSpecial_OrthoEvalF(fam, n, p, x, &v, &eb), XM_OK, "OrthoEvalF 正常点成功");
                    CheckPointF32UlpOrtho(c, "OrthoEvalF 与显式求和 oracle 的 f32 真值相差不超过 1 ulp32",
                                          v, xmref::OrthoRefF(fam, n, p, x), eb, st.orthoS, fam, n, p, x,
                                          1);
                }
            }
        }
    }
    /* 正交族的域边界：Jacobi 的 α/β <= −1、Gegenbauer 的 λ <= 0 ⇒ XM_DOMAIN；
     * n < 0 与族枚举越界 ⇒ XM_BAD_PARAM；NaN 求值点 ⇒ XM_BAD_PARAM。 */
    {
        float v = 12345.0f;
        XmErrBound eb{7.0, 9.0};
        const XmErrBound ebBefore = eb;
        const float vBefore = v;
        float pbad[2] = {-1.0f, 0.0f};
        CheckFailNoWrite(c, "OrthoEvalF Jacobi 的 α <= −1 返回 XM_DOMAIN",
                         XmSpecial_OrthoEvalF(XM_ORTHO_JACOBI, 3, pbad, 0.5f, &v, &eb), XM_DOMAIN, vBefore,
                         v, ebBefore, eb);
        v = 12345.0f;
        eb = XmErrBound{7.0, 9.0};
        float pbad2[1] = {0.0f};
        CheckFailNoWrite(c, "OrthoEvalF Gegenbauer 的 λ <= 0 返回 XM_DOMAIN",
                         XmSpecial_OrthoEvalF(XM_ORTHO_GEGENBAUER, 3, pbad2, 0.5f, &v, &eb), XM_DOMAIN,
                         vBefore, v, ebBefore, eb);
        v = 12345.0f;
        eb = XmErrBound{7.0, 0.0};
        const XmErrBound ebBefore2 = eb;
        CheckFailNoWrite(c, "OrthoEvalF 阶数 < 0 返回 XM_BAD_PARAM",
                         XmSpecial_OrthoEvalF(XM_ORTHO_LEGENDRE, -1, nullptr, 0.5f, &v, &eb),
                         XM_BAD_PARAM, vBefore, v, ebBefore2, eb);
        v = 12345.0f;
        eb = XmErrBound{7.0, 0.0};
        CheckFailNoWrite(c, "OrthoEvalF 族枚举越界返回 XM_BAD_PARAM",
                         XmSpecial_OrthoEvalF(static_cast<uint8_t>(XM_ORTHO_LAGUERRE + 1), 3, nullptr,
                                              0.5f, &v, &eb),
                         XM_BAD_PARAM, vBefore, v, ebBefore2, eb);
        v = 12345.0f;
        eb = XmErrBound{7.0, 0.0};
        const float nanx = std::numeric_limits<float>::quiet_NaN();
        CheckFailNoWrite(c, "OrthoEvalF 求值点为 NaN 返回 XM_BAD_PARAM",
                         XmSpecial_OrthoEvalF(XM_ORTHO_LEGENDRE, 3, nullptr, nanx, &v, &eb),
                         XM_BAD_PARAM, vBefore, v, ebBefore2, eb);
    }

    /* ── NaN 入参 ⇒ XM_BAD_PARAM（初等九入口） ──────────────────────────── */
    {
        const float nanx = std::numeric_limits<float>::quiet_NaN();
        float v = 12345.0f;
        XmErrBound eb{7.0, 9.0};
        const XmErrBound ebBefore = eb;
        const float vBefore = v;
        CheckFailNoWrite(c, "AcosF(NaN) 返回 XM_BAD_PARAM", XmSpecial_AcosF(nanx, &v, &eb), XM_BAD_PARAM,
                         vBefore, v, ebBefore, eb);
        v = 12345.0f;
        eb = XmErrBound{7.0, 9.0};
        CheckFailNoWrite(c, "AsinF(NaN) 返回 XM_BAD_PARAM", XmSpecial_AsinF(nanx, &v, &eb), XM_BAD_PARAM,
                         vBefore, v, ebBefore, eb);
        v = 12345.0f;
        eb = XmErrBound{7.0, 9.0};
        CheckFailNoWrite(c, "AtanF(NaN) 返回 XM_BAD_PARAM", XmSpecial_AtanF(nanx, &v, &eb), XM_BAD_PARAM,
                         vBefore, v, ebBefore, eb);
        v = 12345.0f;
        eb = XmErrBound{7.0, 9.0};
        CheckFailNoWrite(c, "Atan2F(NaN, 1) 返回 XM_BAD_PARAM",
                         XmSpecial_Atan2F(nanx, 1.0f, &v, &eb), XM_BAD_PARAM, vBefore, v, ebBefore, eb);
        v = 12345.0f;
        eb = XmErrBound{7.0, 9.0};
        CheckFailNoWrite(c, "SinhF(NaN) 返回 XM_BAD_PARAM", XmSpecial_SinhF(nanx, &v, &eb), XM_BAD_PARAM,
                         vBefore, v, ebBefore, eb);
        v = 12345.0f;
        eb = XmErrBound{7.0, 9.0};
        CheckFailNoWrite(c, "CoshF(NaN) 返回 XM_BAD_PARAM", XmSpecial_CoshF(nanx, &v, &eb), XM_BAD_PARAM,
                         vBefore, v, ebBefore, eb);
        v = 12345.0f;
        eb = XmErrBound{7.0, 9.0};
        CheckFailNoWrite(c, "TanhF(NaN) 返回 XM_BAD_PARAM", XmSpecial_TanhF(nanx, &v, &eb), XM_BAD_PARAM,
                         vBefore, v, ebBefore, eb);
        v = 12345.0f;
        eb = XmErrBound{7.0, 9.0};
        CheckFailNoWrite(c, "TanF(NaN) 返回 XM_BAD_PARAM", XmSpecial_TanF(nanx, &v, &eb), XM_BAD_PARAM,
                         vBefore, v, ebBefore, eb);
        v = 12345.0f;
        eb = XmErrBound{7.0, 9.0};
        CheckFailNoWrite(c, "PowF(NaN, 2) 返回 XM_BAD_PARAM", XmSpecial_PowF(nanx, 2.0f, &v, &eb),
                         XM_BAD_PARAM, vBefore, v, ebBefore, eb);
    }

    /* ── 逐位相等的**精确点**（真值在 f32 中可精确表示 ⇒ 必须逐位相等）─────
     * ★ 判别力的关键一组：容差判据「ULP32 ≤ 1」**按定义**吸收 1 ulp32 ⇒
     *   只靠容差**测不出**"差 1 个 ulp"的错误 ⇒ 这一组把判别力钉在 1 ulp32。 */
    {
        float v = 0.0f;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_AcosF(1.0f, &v, &eb), XM_OK, "AcosF(1) 成功");
        c.Check(IsZeroF32(v), "AcosF(1) = 0（零值：±0 皆可）（真值可精确表示）");
        v = 0.0f;
        eb = XmErrBound{0.0, 0.0};
        c.Status(XmSpecial_AsinF(0.0f, &v, &eb), XM_OK, "AsinF(0) 成功");
        c.Check(IsZeroF32(v), "AsinF(0) = 0（零值：±0 皆可）（真值可精确表示）");
        v = 0.0f;
        eb = XmErrBound{0.0, 0.0};
        c.Status(XmSpecial_AtanF(0.0f, &v, &eb), XM_OK, "AtanF(0) 成功");
        c.Check(IsZeroF32(v), "AtanF(0) = 0（零值：±0 皆可）（真值可精确表示）");
        v = 0.0f;
        eb = XmErrBound{0.0, 0.0};
        c.Status(XmSpecial_CoshF(0.0f, &v, &eb), XM_OK, "CoshF(0) 成功");
        c.Check(FloatBits(v) == FloatBits(1.0f), "CoshF(0) = 1 逐位相等（真值可精确表示）");
        v = 0.0f;
        eb = XmErrBound{0.0, 0.0};
        c.Status(XmSpecial_SinhF(0.0f, &v, &eb), XM_OK, "SinhF(0) 成功");
        c.Check(IsZeroF32(v), "SinhF(0) = 0（零值：±0 皆可）（真值可精确表示）");
        v = 0.0f;
        eb = XmErrBound{0.0, 0.0};
        c.Status(XmSpecial_TanhF(0.0f, &v, &eb), XM_OK, "TanhF(0) 成功");
        c.Check(IsZeroF32(v), "TanhF(0) = 0（零值：±0 皆可）（真值可精确表示）");
        v = 0.0f;
        eb = XmErrBound{0.0, 0.0};
        c.Status(XmSpecial_TanF(0.0f, &v, &eb), XM_OK, "TanF(0) 成功");
        c.Check(IsZeroF32(v), "TanF(0) = 0（零值：±0 皆可）（真值可精确表示）");
        v = 0.0f;
        eb = XmErrBound{0.0, 0.0};
        c.Status(XmSpecial_PowF(2.0f, 10.0f, &v, &eb), XM_OK, "PowF(2,10) 成功");
        c.Check(FloatBits(v) == FloatBits(1024.0f), "PowF(2,10) = 1024 逐位相等（真值可精确表示）");
        v = 0.0f;
        eb = XmErrBound{0.0, 0.0};
        c.Status(XmSpecial_OrthoEvalF(XM_ORTHO_LEGENDRE, 5, nullptr, 1.0f, &v, &eb), XM_OK,
                 "OrthoEvalF(P_5, 1) 成功");
        c.Check(FloatBits(v) == FloatBits(1.0f), "OrthoEvalF(P_5, 1) = 1 逐位相等（真值可精确表示）");
        v = 0.0f;
        eb = XmErrBound{0.0, 0.0};
        c.Status(XmSpecial_OrthoEvalF(XM_ORTHO_LEGENDRE, 5, nullptr, -1.0f, &v, &eb), XM_OK,
                 "OrthoEvalF(P_5, −1) 成功");
        c.Check(FloatBits(v) == FloatBits(-1.0f), "OrthoEvalF(P_5, −1) = −1 逐位相等（真值可精确表示）");
        v = 0.0f;
        eb = XmErrBound{0.0, 0.0};
        c.Status(XmSpecial_OrthoEvalF(XM_ORTHO_LAGUERRE, 4, nullptr, 0.0f, &v, &eb), XM_OK,
                 "OrthoEvalF(L_4, 0) 成功");
        c.Check(FloatBits(v) == FloatBits(1.0f), "OrthoEvalF(L_4, 0) = 1 逐位相等（真值可精确表示）");
        v = 0.0f;
        eb = XmErrBound{0.0, 0.0};
        c.Status(XmSpecial_OrthoEvalF(XM_ORTHO_HERMITE, 3, nullptr, 0.0f, &v, &eb), XM_OK,
                 "OrthoEvalF(H_3, 0) 成功");
        c.Check(IsZeroF32(v), "OrthoEvalF(H_3, 0) = 0（零值：±0 皆可）（奇数阶在 0 处为零）");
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

int XmTest_SpecialRef_F32Remaining_Run(void)
{
    xmt::Case c;
    F32RemainderStats st;
    RunF32RemainingTier(c, st);
    /* ★ **逐入口**报读数（交付报告要**逐条**给读数，不能只报一个总最大值） */
    std::printf("  [实测] f32 剩余档 AcosF     最大 ULP32 = %.0f（覆盖 %d 点）\n", st.acosS.ulp.maxUlp,
                st.acosS.points);
    std::printf("  [实测] f32 剩余档 AsinF     最大 ULP32 = %.0f（覆盖 %d 点）\n", st.asinS.ulp.maxUlp,
                st.asinS.points);
    std::printf("  [实测] f32 剩余档 AtanF     最大 ULP32 = %.0f（覆盖 %d 点）\n", st.atanS.ulp.maxUlp,
                st.atanS.points);
    std::printf("  [实测] f32 剩余档 Atan2F    最大 ULP32 = %.0f（覆盖 %d 点）\n", st.atan2S.ulp.maxUlp,
                st.atan2S.points);
    std::printf("  [实测] f32 剩余档 CoshF     最大 ULP32 = %.0f（覆盖 %d 点）\n", st.coshS.ulp.maxUlp,
                st.coshS.points);
    std::printf("  [实测] f32 剩余档 OrthoEvalF 最大 ULP32 = %.0f（覆盖 %d 点）\n", st.orthoS.ulp.maxUlp,
                st.orthoS.points);
    std::printf("  [实测] f32 剩余档 PowF      最大 ULP32 = %.0f（覆盖 %d 点）\n", st.powS.ulp.maxUlp,
                st.powS.points);
    std::printf("  [实测] f32 剩余档 SinhF     最大 ULP32 = %.0f（覆盖 %d 点）\n", st.sinhS.ulp.maxUlp,
                st.sinhS.points);
    std::printf("  [实测] f32 剩余档 TanF      最大 ULP32 = %.0f（覆盖 %d 点）\n", st.tanS.ulp.maxUlp,
                st.tanS.points);
    std::printf("  [实测] f32 剩余档 TanhF     最大 ULP32 = %.0f（覆盖 %d 点）\n", st.tanhS.ulp.maxUlp,
                st.tanhS.points);
    return c.Report("SpecialRefF32Remainder");
}

int main(int argc, char** argv)
{
    static const xmt::Suite kSuites[] = {
        {"SpecialRefElementary", XmTest_SpecialRef_Elementary_Run},
        {"SpecialRefGamma", XmTest_SpecialRef_Gamma_Run},
        {"SpecialRefOrthogonal", XmTest_SpecialRef_Orthogonal_Run},
        {"SpecialRefErrorFunction", XmTest_SpecialRef_ErrorFunction_Run},
        {"SpecialRefF32", XmTest_SpecialRef_F32_Run},
        {"SpecialRefF32Remainder", XmTest_SpecialRef_F32Remaining_Run},
    };
    return xmt::RunAll(kSuites, static_cast<int>(sizeof(kSuites) / sizeof(kSuites[0])), argc, argv);
}
