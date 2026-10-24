/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestZetaClosedForm.cpp
 *  模块:   tests/Unit/Special（L7 特殊函数族）
 *  职责:   ζ / Dirichlet L 的**精确闭式值**入口的精确值对账 / 负路径 /
 *          失败不写出参 / 跨层转发对账 / ABI 形状断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 全部断言都是精确整数 / 有理数比较，不经浮点**：ζ(1−n) 与 L(1−n,χ)
 *      的真值是**有理数** ⇒ 取 `XmRational_NumDen` 的分子分母后按 **int64 逐位
 *      相等**判定 ⇒ **不涉及任何容差**（框架的 `Near` / `Rel` / `Ulp` 才需要容差
 *      来源，布尔判据 `Check` 与状态码判据 `Status` 不需要）⇒ ⇒ 也**不存在**
 *      "浮点 == 当逻辑判断"这一禁项在本套件的**精确型**断言上被触发（23 篇 §3.1）。
 *      ★ **rev2 增补（来源等级的写法）**：新增断言组按**仓库通用写法**（见 L1 套件
 *      `tests/Unit/NumberTheory/TestNumberTheoryNumTheory.cpp` 的 `CheckExact` /
 *      `CheckStatus`）在**失败文本内嵌 `[tolSrc: …]` 标注** ⇒ ⇒ **无容差**的判据
 *      也要写清"凭什么判"（判据来源 + **来源等级**：数学事实 / 本仓契约）⇒ ⇒
 *      本套件唯一的**数值**断言（f64 入口在"取值域盲区"里的取值）走 `Near` 口径并
 *      **显式**传 `tolSrc`（21 篇 §3.1）⇒ ⇒ 见 R6 ⑥。
 *
 *      **R2 参照分两类，逐条标注来源**：
 *      ① **与算法无关的数学常量**（最强独立 oracle）：ζ(0) = −1/2、ζ(−1) = −1/12、
 *      ζ(−2) = 0、ζ(−3) = 1/120、ζ(−5) = −1/252、ζ(−7) = 1/240、ζ(−9) = −1/132、
 *      ζ(−11) = 691/32760、ζ(−13) = −1/12；L(0,χ₃) = 1/3、L(−1,χ₃) = 0、
 *      L(−2,χ₃) = −2/9、L(−3,χ₃) = 0；L(0,χ₄) = 1/2、L(−1,χ₄) = 0、
 *      L(−2,χ₄) = −1/2、L(−3,χ₄) = 0、L(−4,χ₄) = 5/2。
 *      ★ 这些常量由 **Hurwitz ζ 的 Bernoulli 多项式表示**独立推出（与被测的
 *      实现路径完全不同）：`L(s,χ) = f^{−s}·Σ_{a=1}^{f} χ(a)·ζ(s, a/f)` 且
 *      `ζ(−m, x) = −B_{m+1}(x)/(m+1)`、`ζ(0, x) = 1/2 − x` ⇒ 例如
 *      `L(0,χ₄) = (1/2 − 1/4) − (1/2 − 3/4) = 1/2`、
 *      `L(−2,χ₃) = 9·[−B_3(1/3)/3 + B_3(2/3)/3] = −2/9`。
 *      ② **跨层自洽判据**（**不是**独立 oracle）：L7 入口 vs L1 原语
 *      （`XmNumberTheory_ZetaClosedForm` / `XmNumberTheory_DirichletLClosedForm` /
 *      `XmNumberTheory_GeneralizedBernoulli` 的 `−b/n` 关系）⇒ 只证明"转发无损"，
 *      **不**证明"值对"（值对由 ① 承担）。
 *
 *      **R3 负路径覆盖每个公共 API 的每个失败码**（21 篇 §10 准出第④条）：空出参 /
 *      负下标 / n = 0（ζ(1) 是极点）/ 超出能力边界 ⇒ 并**逐位**证明"失败时出参
 *      一字未动"（哨兵法，见 `RunNoWriteOnFailure`）。
 *
 *      **R4 ABI 形状断言是编译期的**（不依赖 `tools/abi.py` 的快照）：把两个入口赋给
 *      **精确类型**的函数指针 ⇒ 参数个数 / 类型一旦变动（例如误加 `XmErrBound*`）
 *      即 **编译失败** ⇒ 这是"该符号无第三个参数"的**可执行**断言。
 *
 *      **R5 资源纪律**：本套件创建的每个 `XmRational` / `XmBigInt` / `XmDirichletChar`
 *      句柄都被释放 ⇒ 无泄漏（asan 门禁可抓）。
 *
 *      **R6 跨层联动：卷积句柄 ⇒ XM_UNSUPPORTED**（2026-10-24 rev2 补测）：L1 的
 *      `XmNumberTheory_CharConvolve` 把**除数和表**标记为**非实字符**（`real = 0`
 *      ⇒ 公共 API 签名不变 ⇒ ABI 零漂移）⇒ L1 与 L7 的「非实字符 ⇒ XM_UNSUPPORTED」
 *      守卫**可达** ⇒ 本组逐条断言：
 *      ① **前置事实**（数学事实）：卷积句柄的取值**越出 {0,+1,−1}** ⇒ 它不是字符；
 *      ② **本仓契约**：L7 闭式入口对该句柄判 **XM_UNSUPPORTED** 且**不写** `*out`；
 *      ③ **失败码原样透传**：L1 原语**同码**；
 *      ④ **同源守卫**：L1 的广义 Bernoulli 原语**同码**；
 *      ⑤ **f64 入口的守卫是取值域判定**（不是来源标记）⇒ 对越界表**也**拒绝；
 *      ⑥ **两入口不对称（已知局限，如实登记）**：取值**恰好都在 {0,+1,−1}** 的除数和表
 *      **仍被 f64 入口接受**、**被闭式入口拒绝** ⇒ ⇒ 该条数值断言走 `Near` 口径并
 *      **带 `tolSrc`**（21 篇 §3.1）⇒ ⇒ 精确型断言**无容差可言**（R1）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Special/Zeta.h、XMath/NumberTheory/NumTheory.h、
 *          XMath/NumberTheory/Bernoulli.h、XMath/Arith/Rational.h、XMath/Arith/BigInt.h
 *  导出:   XmTest_SpecialZetaClosedForm_Run
 *  不变量: ① 失败路径不写出参；② 同输入两次调用逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（L7：ζ / Dirichlet L 的精确闭式值入口的测试）
 *      2026-10-24  rev2  **补测跨层联动**：L1 的 `XmNumberTheory_CharConvolve` 已把
 *                      **除数和表**标记为**非实字符** ⇒ L1 / L7 的「非实字符 ⇒
 *                      XM_UNSUPPORTED」守卫**可达** ⇒ 新增「卷积句柄 ⇒
 *                      XM_UNSUPPORTED（且不写出参）+ 失败码透传 + f64 取值域守卫 +
 *                      两入口不对称（已知局限）」断言组（R6）。
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Rational.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Bernoulli.h"
#include "XMath/NumberTheory/NumTheory.h"
#include "XMath/Special/Zeta.h"

#include <cstdint>
#include <cstdio>

namespace {

/* ── 字符取值表（**索引 i ⇒ χ(i+1)**；与 `XmNumberTheory_CharNew` 同语义）── */

/// 平凡字符（模 1）：χ(n) = 1（**偶**字符 ⇒ L(s,χ₀) = ζ(s)）
const int32_t kChi0[1] = {1};
/// 模 3 的非主实字符 χ₃（**奇**字符：χ₃(−1) = −1）
const int32_t kChi3[3] = {1, -1, 0};
/// 模 4 的非主实字符 χ₄（Dirichlet beta 的字符；**奇**字符）
const int32_t kChi4[4] = {1, 0, -1, 0};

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

/// **状态码断言（tolSrc 内嵌）**：无容差的判据也写清"凭什么判"
/// @param[in,out] c    用例台账
/// @param[in]     got  实测状态码
/// @param[in]     want 期望状态码
/// @param[in]     what 断言说明
/// @param[in]     level **来源等级**（"数学事实" / "本仓契约"）
/// @note 写法沿用 L1 套件（`tests/Unit/NumberTheory/TestNumberTheoryNumTheory.cpp` 的
///       `CheckStatus`）：`[tolSrc: …]` 标注**内嵌在失败文本里** ⇒ 失败行自带出处。
void CheckStatusTol(xmt::Case& c, XmStatus got, XmStatus want, const char* what, const char* level)
{
    char msg[420];
    std::snprintf(msg, sizeof msg, "%s [tolSrc: 状态码逐位相等（无容差）；来源等级：%s]", what, level);
    c.Status(got, want, msg);
}

/// **精确判据断言（tolSrc 内嵌）**：整数 / 句柄的逐位判据
/// @param[in,out] c    用例台账
/// @param[in]     cond 判据结果
/// @param[in]     what 断言说明
/// @param[in]     level **来源等级**（"数学事实" / "本仓契约"）
/// @note 同上（写法沿用 L1 套件的 `CheckExact`）⇒ 容差恒为 0（逐位相等）。
void CheckExactTol(xmt::Case& c, bool cond, const char* what, const char* level)
{
    char msg[420];
    std::snprintf(msg, sizeof msg, "%s [tolSrc: 精确判据（容差 0；逐位相等）；来源等级：%s]", what, level);
    c.Check(cond, msg);
}

/// 判定有理数是否**逐位**等于期望的分子 / 分母（整数比较 ⇒ 无舍入、无容差）
/// @param[in]  v       有理数句柄
/// @param[in]  en      期望分子
/// @param[in]  ed      期望分母
/// @param[out] got_num 实际分子（取不到时写 INT64_MIN）
/// @param[out] got_den 实际分母（取不到时写 INT64_MIN）
/// @return true = 逐位相等
bool RationalIsExactly(const XmRational v, int64_t en, int64_t ed, int64_t* got_num, int64_t* got_den)
{
    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    *got_num = INT64_MIN;
    *got_den = INT64_MIN;
    if (XmRational_NumDen(v, &num, &den) != XM_OK) {
        return false;
    }
    int64_t n = INT64_MIN;
    int64_t d = INT64_MIN;
    const bool ok_num = (XmBigInt_ToI64(num, &n) == XM_OK);
    const bool ok_den = (XmBigInt_ToI64(den, &d) == XM_OK);
    if (ok_num) {
        *got_num = n;
    }
    if (ok_den) {
        *got_den = d;
    }
    XmBigInt_Release(num);
    XmBigInt_Release(den);
    return ok_num && ok_den && (n == en) && (d == ed);
}

/// 一个精确值测试点
struct ExactPt
{
    int32_t n;        ///< 下标（入口参数 n）
    int64_t num;      ///< 期望分子
    int64_t den;      ///< 期望分母
    const char* name; ///< 测试点名称（出现在失败行里）
};

/// **ABI 形状断言（编译期）**：入口的函数指针类型写死 ⇒ 参数个数 / 类型一旦变动
/// 即**编译失败** ⇒ 这是"该符号无第三参数（无 `XmErrBound`）"的可执行断言。
void RunAbiShape(xmt::Case& c)
{
    XmStatus (*fn)(int32_t, XmRational*) = &XmSpecial_ZetaClosedForm;
    XmStatus (*fn2)(const XmDirichletChar, int32_t, XmRational*) = &XmSpecial_DirichletLClosedForm;
    c.Check(fn != nullptr,
            "ABI 形状：XmSpecial_ZetaClosedForm 的类型恰为 (int32_t, XmRational*) —— 无第三参数");
    c.Check(fn2 != nullptr,
            "ABI 形状：XmSpecial_DirichletLClosedForm 的类型恰为 "
            "(const XmDirichletChar, int32_t, XmRational*) —— 无第三参数");
    /* 经函数指针真调一次 ⇒ 证明符号确实可链接（非仅取址） */
    XmRational r = nullptr;
    c.Status(fn(2, &r), XM_OK, "ABI 形状：经函数指针调用 XmSpecial_ZetaClosedForm 成功");
    XmRational_Release(r);
}

/// ζ(1−n) 的精确值对账（**独立 oracle**：Hurwitz ζ 表示推出的数学常量）
void RunZetaExactValues(xmt::Case& c)
{
    /* ★ 出处：ζ(1−n) = −B_n/n（n ≥ 2，第一约定 B_1 = −1/2）；n = 1 取 ζ(0) = −1/2。
     *   B_2 = 1/6、B_4 = −1/30、B_6 = 1/42、B_8 = −1/30、B_10 = 5/66、
     *   B_12 = −691/2730、B_14 = 7/6（经典 Bernoulli 数）。 */
    const ExactPt pts[12] = {
        {1, -1, 2, "ζ(0) = −1/2"},
        {2, -1, 12, "ζ(−1) = −1/12"},
        {3, 0, 1, "ζ(−2) = 0"},
        {4, 1, 120, "ζ(−3) = 1/120"},
        {5, 0, 1, "ζ(−4) = 0"},
        {6, -1, 252, "ζ(−5) = −1/252"},
        {7, 0, 1, "ζ(−6) = 0"},
        {8, 1, 240, "ζ(−7) = 1/240"},
        {9, 0, 1, "ζ(−8) = 0"},
        {10, -1, 132, "ζ(−9) = −1/132"},
        {12, 691, 32760, "ζ(−11) = 691/32760"},
        {14, -1, 12, "ζ(−13) = −1/12"},
    };
    for (const ExactPt& pt : pts) {
        XmRational r = nullptr;
        const XmStatus st = XmSpecial_ZetaClosedForm(pt.n, &r);
        c.Status(st, XM_OK, pt.name);
        if (st != XM_OK) {
            continue;
        }
        int64_t gn = 0;
        int64_t gd = 0;
        char msg[192];
        /* 先取实际值再判（失败行里要能看到实际分子分母） */
        const bool exact = RationalIsExactly(r, pt.num, pt.den, &gn, &gd);
        std::snprintf(msg, sizeof msg,
                      "%s：分子分母逐位相等（实际 %lld/%lld，期望 %lld/%lld）", pt.name,
                      static_cast<long long>(gn), static_cast<long long>(gd),
                      static_cast<long long>(pt.num), static_cast<long long>(pt.den));
        c.Check(exact, msg);
        XmRational_Release(r);
    }
}

/// L(1−n,χ) 的精确值对账（**独立 oracle**：Hurwitz ζ 表示推出的数学常量）
void RunDirichletLExactValues(xmt::Case& c)
{
    XmDirichletChar chi3 = MakeChar(3u, kChi3, 3);
    XmDirichletChar chi4 = MakeChar(4u, kChi4, 4);
    c.Check((chi3 != nullptr) && (chi4 != nullptr), "构造 χ₃ / χ₄ 成功");
    if ((chi3 == nullptr) || (chi4 == nullptr)) {
        XmNumberTheory_CharRelease(chi3);
        XmNumberTheory_CharRelease(chi4);
        return;
    }

    /* ★ 出处（Hurwitz ζ 口径：`L(s,χ) = f^{−s}·Σ_a χ(a)·ζ(s, a/f)`，
     *   `ζ(−m,x) = −B_{m+1}(x)/(m+1)`、`ζ(0,x) = 1/2 − x`）：
     *   χ₃（模 3，奇）：L(0) = 1/3；L(−1) = 0；L(−2) = −2/9；L(−3) = 0。
     *   χ₄（模 4，奇）：L(0) = 1/2；L(−1) = 0；L(−2) = −1/2；L(−3) = 0；L(−4) = 5/2。
     *   （**奇**字符在 s = −1, −3, −5, … 处有平凡零点 ⇒ 奇数下标的负整点恒为 0。） */
    const ExactPt chi3Pts[4] = {
        {1, 1, 3, "L(0, χ₃) = 1/3"},
        {2, 0, 1, "L(−1, χ₃) = 0"},
        {3, -2, 9, "L(−2, χ₃) = −2/9"},
        {4, 0, 1, "L(−3, χ₃) = 0"},
    };
    const ExactPt chi4Pts[5] = {
        {1, 1, 2, "L(0, χ₄) = 1/2"},
        {2, 0, 1, "L(−1, χ₄) = 0"},
        {3, -1, 2, "L(−2, χ₄) = −1/2"},
        {4, 0, 1, "L(−3, χ₄) = 0"},
        {5, 5, 2, "L(−4, χ₄) = 5/2"},
    };

    for (const ExactPt& pt : chi3Pts) {
        XmRational r = nullptr;
        const XmStatus st = XmSpecial_DirichletLClosedForm(chi3, pt.n, &r);
        c.Status(st, XM_OK, pt.name);
        if (st != XM_OK) {
            continue;
        }
        int64_t gn = 0;
        int64_t gd = 0;
        const bool exact = RationalIsExactly(r, pt.num, pt.den, &gn, &gd);
        char msg[192];
        std::snprintf(msg, sizeof msg,
                      "%s：分子分母逐位相等（实际 %lld/%lld，期望 %lld/%lld）", pt.name,
                      static_cast<long long>(gn), static_cast<long long>(gd),
                      static_cast<long long>(pt.num), static_cast<long long>(pt.den));
        c.Check(exact, msg);
        XmRational_Release(r);
    }

    for (const ExactPt& pt : chi4Pts) {
        XmRational r = nullptr;
        const XmStatus st = XmSpecial_DirichletLClosedForm(chi4, pt.n, &r);
        c.Status(st, XM_OK, pt.name);
        if (st != XM_OK) {
            continue;
        }
        int64_t gn = 0;
        int64_t gd = 0;
        const bool exact = RationalIsExactly(r, pt.num, pt.den, &gn, &gd);
        char msg[192];
        std::snprintf(msg, sizeof msg,
                      "%s：分子分母逐位相等（实际 %lld/%lld，期望 %lld/%lld）", pt.name,
                      static_cast<long long>(gn), static_cast<long long>(gd),
                      static_cast<long long>(pt.num), static_cast<long long>(pt.den));
        c.Check(exact, msg);
        XmRational_Release(r);
    }

    XmNumberTheory_CharRelease(chi3);
    XmNumberTheory_CharRelease(chi4);
}

/// **平凡字符 ⇒ L(1−n,χ₀) 与 ζ(1−n) 逐位相等**（11 篇 §2.6 / L1 公共头的承诺）
void RunTrivialCharEqualsZeta(xmt::Case& c)
{
    XmDirichletChar chi0 = MakeChar(1u, kChi0, 1);
    c.Check(chi0 != nullptr, "构造平凡字符 χ₀ 成功");
    if (chi0 == nullptr) {
        return;
    }
    for (int32_t n = 1; n <= 12; ++n) {
        XmRational z = nullptr;
        XmRational l = nullptr;
        const XmStatus sz = XmSpecial_ZetaClosedForm(n, &z);
        const XmStatus sl = XmSpecial_DirichletLClosedForm(chi0, n, &l);
        char msg[160];
        std::snprintf(msg, sizeof msg, "平凡字符：n = %d 时 ζ 与 L 的状态码相同", static_cast<int>(n));
        c.Check(sz == sl, msg);
        if ((sz != XM_OK) || (sl != XM_OK)) {
            XmRational_Release(z);
            XmRational_Release(l);
            continue;
        }
        int32_t sign = 0;
        const XmStatus sc = XmRational_Cmp(z, l, &sign);
        std::snprintf(msg, sizeof msg, "平凡字符：n = %d 时 ζ(1−n) 与 L(1−n,χ₀) 逐位相等",
                      static_cast<int>(n));
        c.Check((sc == XM_OK) && (sign == 0), msg);
        XmRational_Release(z);
        XmRational_Release(l);
    }
    XmNumberTheory_CharRelease(chi0);
}

/// **跨层自洽**：L(1−n,χ) ≡ −B_{n,χ}/n（B_{n,χ} 取自 L1 的广义 Bernoulli 原语）
/// @note 这是**自洽判据**（同一实现点）⇒ 只证明"转发无损"，**不**证明"值对"
///       （值对由 `RunZetaExactValues` / `RunDirichletLExactValues` 承担）。
void RunGeneralizedBernoulliRelation(xmt::Case& c)
{
    XmDirichletChar chi3 = MakeChar(3u, kChi3, 3);
    XmDirichletChar chi4 = MakeChar(4u, kChi4, 4);
    XmDirichletChar chi0 = MakeChar(1u, kChi0, 1);
    c.Check((chi3 != nullptr) && (chi4 != nullptr) && (chi0 != nullptr),
            "构造广义 Bernoulli 对账用的三个字符成功");
    if ((chi3 == nullptr) || (chi4 == nullptr) || (chi0 == nullptr)) {
        XmNumberTheory_CharRelease(chi3);
        XmNumberTheory_CharRelease(chi4);
        XmNumberTheory_CharRelease(chi0);
        return;
    }

    const XmDirichletChar chars[3] = {chi0, chi3, chi4};
    for (const XmDirichletChar chi : chars) {
        for (int32_t n = 1; n <= 8; ++n) {
            XmRational b = nullptr;
            XmRational nb = nullptr;
            XmRational q = nullptr;
            XmRational l = nullptr;
            if (XmNumberTheory_GeneralizedBernoulli(n, chi, &b) != XM_OK) {
                c.Check(false, "广义 Bernoulli 原语取 B_{n,χ} 成功");
                continue;
            }
            XmRational nn = nullptr;
            if (XmRational_FromInts(static_cast<int64_t>(n), 1LL, &nn) != XM_OK) {
                c.Check(false, "构造整数 n 的有理数形式成功");
                XmRational_Release(b);
                continue;
            }
            if ((XmRational_Neg(b, &nb) != XM_OK) || (XmRational_Div(nb, nn, &q) != XM_OK)) {
                c.Check(false, "计算 −b/n 成功");
                XmRational_Release(b);
                XmRational_Release(nn);
                continue;
            }
            XmRational_Release(nn);
            const XmStatus sl = XmSpecial_DirichletLClosedForm(chi, n, &l);
            int32_t sign = 0;
            const XmStatus sc = XmRational_Cmp(q, l, &sign);
            char msg[192];
            std::snprintf(msg, sizeof msg,
                          "广义 Bernoulli 关系：L(1−n,χ) ≡ −B_{n,χ}/n（n = %d）",
                          static_cast<int>(n));
            c.Check((sl == XM_OK) && (sc == XM_OK) && (sign == 0), msg);
            XmRational_Release(b);
            XmRational_Release(nb);
            XmRational_Release(q);
            XmRational_Release(l);
        }
    }

    XmNumberTheory_CharRelease(chi3);
    XmNumberTheory_CharRelease(chi4);
    XmNumberTheory_CharRelease(chi0);
}

/// **失败码原样透传**：同一 (χ, n) 下 L7 入口与 L1 原语的状态码**逐码相同**
void RunStatusPassthrough(xmt::Case& c)
{
    XmDirichletChar chi3 = MakeChar(3u, kChi3, 3);
    c.Check(chi3 != nullptr, "构造透传对账用的 χ₃ 成功");
    if (chi3 == nullptr) {
        return;
    }

    /* n = 0（极点）、n = −1（坏参数）、n = 1（成功）、n = 65（超能力边界） */
    const int32_t ns[4] = {0, -1, 1, 65};
    for (int32_t n : ns) {
        XmRational l = nullptr;
        XmRational r1 = nullptr;
        const XmStatus sl = XmSpecial_DirichletLClosedForm(chi3, n, &l);
        const XmStatus s1 = XmNumberTheory_DirichletLClosedForm(chi3, n, &r1);
        char msg[160];
        std::snprintf(msg, sizeof msg, "失败码透传：n = %d 时 L7 与 L1 的状态码相同",
                      static_cast<int>(n));
        c.Check(sl == s1, msg);
        XmRational_Release(l);
        XmRational_Release(r1);
    }

    const int32_t zns[4] = {0, -1, 2, 36};
    for (int32_t n : zns) {
        XmRational l = nullptr;
        XmRational r1 = nullptr;
        const XmStatus sl = XmSpecial_ZetaClosedForm(n, &l);
        const XmStatus s1 = XmNumberTheory_ZetaClosedForm(n, &r1);
        char msg[160];
        std::snprintf(msg, sizeof msg, "失败码透传：ζ 入口 n = %d 时 L7 与 L1 的状态码相同",
                      static_cast<int>(n));
        c.Check(sl == s1, msg);
        XmRational_Release(l);
        XmRational_Release(r1);
    }

    XmNumberTheory_CharRelease(chi3);
}

/// 负路径：每个公共 API 的每个失败码各一条
void RunNegPath(xmt::Case& c)
{
    XmDirichletChar chi4 = MakeChar(4u, kChi4, 4);
    c.Check(chi4 != nullptr, "构造负路径用的 χ₄ 成功");
    if (chi4 == nullptr) {
        return;
    }

    int32_t max_index = 0;
    c.Status(XmNumberTheory_BernoulliMaxIndex(&max_index), XM_OK, "查询 Bernoulli 能力边界成功");
    c.Check(max_index > 0, "Bernoulli 能力边界为正");

    XmRational r = nullptr;

    /* ζ 闭式入口 */
    c.Status(XmSpecial_ZetaClosedForm(2, nullptr), XM_BAD_PARAM, "ζ 闭式：空出参判坏参数");
    c.Status(XmSpecial_ZetaClosedForm(-1, &r), XM_BAD_PARAM, "ζ 闭式：负下标判坏参数");
    c.Status(XmSpecial_ZetaClosedForm(0, &r), XM_DOMAIN, "ζ 闭式：n = 0（ζ(1) 是极点）判值域外");
    c.Status(XmSpecial_ZetaClosedForm(max_index + 1, &r), XM_UNSUPPORTED,
             "ζ 闭式：下标超出 Bernoulli 能力边界判不支持");

    /* L 闭式入口 */
    c.Status(XmSpecial_DirichletLClosedForm(chi4, 2, nullptr), XM_BAD_PARAM,
             "L 闭式：空出参判坏参数");
    c.Status(XmSpecial_DirichletLClosedForm(nullptr, 2, &r), XM_BAD_PARAM,
             "L 闭式：空字符句柄判坏参数");
    c.Status(XmSpecial_DirichletLClosedForm(chi4, -1, &r), XM_BAD_PARAM,
             "L 闭式：负下标判坏参数");
    c.Status(XmSpecial_DirichletLClosedForm(chi4, 0, &r), XM_DOMAIN,
             "L 闭式：n = 0（闭式含 1/n）判值域外");
    c.Status(XmSpecial_DirichletLClosedForm(chi4, XM_NUMBERTHEORY_CHAR_MAX_BERNULLI_INDEX + 1, &r),
             XM_UNSUPPORTED, "L 闭式：下标超出广义 Bernoulli 能力边界判不支持");

    XmNumberTheory_CharRelease(chi4);
}

/// **失败不写出参**：失败后 `*out` 仍是调用方预置的值（哨兵法）
/// @note 哨兵取「**已释放**的有理数句柄值」：`XmRational` 是不透明句柄，解引用会崩
///       ⇒ 失败路径**不解引用**它 ⇒ 只比较句柄值本身（逐位）即可。
void RunNoWriteOnFailure(xmt::Case& c)
{
    /* ζ 闭式：n = 0 ⇒ XM_DOMAIN */
    XmRational sentinel = nullptr;
    c.Status(XmSpecial_ZetaClosedForm(2, &sentinel), XM_OK, "哨兵准备：先取一个成功的有理数句柄");
    c.Check(sentinel != nullptr, "哨兵准备：句柄非空");
    XmRational_Release(sentinel);
    const XmRational before = sentinel;
    c.Status(XmSpecial_ZetaClosedForm(0, &sentinel), XM_DOMAIN, "ζ 闭式：n = 0 判值域外");
    c.Check(sentinel == before, "ζ 闭式：失败时出参一字未动（句柄值逐位未变）");

    /* ζ 闭式：负下标 ⇒ XM_BAD_PARAM */
    c.Status(XmSpecial_ZetaClosedForm(-1, &sentinel), XM_BAD_PARAM, "ζ 闭式：负下标判坏参数");
    c.Check(sentinel == before, "ζ 闭式：坏参数失败时出参一字未动");

    /* L 闭式：n = 0 ⇒ XM_DOMAIN */
    XmDirichletChar chi4 = MakeChar(4u, kChi4, 4);
    c.Check(chi4 != nullptr, "构造哨兵对账用的 χ₄ 成功");
    if (chi4 == nullptr) {
        return;
    }
    c.Status(XmSpecial_DirichletLClosedForm(chi4, 2, &sentinel), XM_OK,
             "哨兵准备：先取一个成功的 L 闭式句柄");
    const XmRational beforeL = sentinel;
    c.Status(XmSpecial_DirichletLClosedForm(chi4, 0, &sentinel), XM_DOMAIN,
             "L 闭式：n = 0 判值域外");
    c.Check(sentinel == beforeL, "L 闭式：失败时出参一字未动（句柄值逐位未变）");
    c.Status(XmSpecial_DirichletLClosedForm(nullptr, 2, &sentinel), XM_BAD_PARAM,
             "L 闭式：空字符句柄判坏参数");
    c.Check(sentinel == beforeL, "L 闭式：坏参数失败时出参一字未动");
    /* ★ 释放上面那次**成功**调用拿到的 L 闭式句柄（否则泄漏 32 字节句柄 + 8 字节尾数）。
     * ⚠ **只能释放一次**：`XmRational` 是**不透明指针句柄**
     *   （`include/XMath/Arith/Rational.h`：`typedef struct XmRationalOpaque* XmRational;`）
     *   ⇒ `const XmRational beforeL = sentinel;` 拷的是**指针值**，`beforeL` 与 `sentinel`
     *   指向**同一块**分配 ⇒ 对两者都调 `XmRational_Release` = **双重释放**。
     *   ⇒ 这里只释放 `sentinel`（持有活句柄的那一份）；`beforeL` 仅作**逐位比较**用，
     *   从不解引用、也不释放（与本函数上半段 ζ 闭式的哨兵法同款）。
     *   位置：本段**最后一条断言之后**（`beforeL` 的最后一次使用在此之前）。 */
    XmRational_Release(sentinel);
    XmNumberTheory_CharRelease(chi4);
}

/// 确定性：同一输入两次调用**逐位**相同（分子分母逐位相等）
void RunDeterminism(xmt::Case& c)
{
    XmDirichletChar chi3 = MakeChar(3u, kChi3, 3);
    c.Check(chi3 != nullptr, "构造确定性对账用的 χ₃ 成功");
    if (chi3 == nullptr) {
        return;
    }
    for (int32_t n = 1; n <= 6; ++n) {
        XmRational a = nullptr;
        XmRational b = nullptr;
        c.Status(XmSpecial_DirichletLClosedForm(chi3, n, &a), XM_OK, "确定性：第一次调用成功");
        c.Status(XmSpecial_DirichletLClosedForm(chi3, n, &b), XM_OK, "确定性：第二次调用成功");
        int32_t sign = 0;
        const XmStatus sc = XmRational_Cmp(a, b, &sign);
        char msg[160];
        std::snprintf(msg, sizeof msg, "确定性：n = %d 时两次调用逐位相同", static_cast<int>(n));
        c.Check((sc == XM_OK) && (sign == 0), msg);
        XmRational_Release(a);
        XmRational_Release(b);
    }
    XmNumberTheory_CharRelease(chi3);
}

/// **卷积句柄 ⇒ XM_UNSUPPORTED**（跨层联动：L1 的来源标记 ⇒ L1 / L7 的守卫可达）
/// @note **参照分级（逐条标注来源等级）**：
///   · **数学事实**：Dirichlet 卷积的定义 `(χ₁*χ₂)(n) = Σ_{d|n} χ₁(d)·χ₂(n/d)`；
///     取 χ₃（模 3：χ₃(1) = 1、χ₃(2) = −1、χ₃(3) = 0）自卷积 ⇒
///     `(χ₃*χ₃)(1) = 1`、`(χ₃*χ₃)(2) = χ₃(1)χ₃(2) + χ₃(2)χ₃(1) = −2`、
///     `(χ₃*χ₃)(3) = χ₃(1)χ₃(3) + χ₃(3)χ₃(1) = 0` ⇒ **取值越出 {0,+1,−1}**
///     ⇒ 该表**不是字符**（它是**除数和表**）。
///   · **本仓契约**：L1 把卷积输出句柄标记为**非实字符**（`real = 0`）⇒
///     `XmNumberTheory_GeneralizedBernoulli` / `XmNumberTheory_DirichletLClosedForm`
///     的「非实字符 ⇒ XM_UNSUPPORTED」守卫**可达** ⇒ L7 入口**原样透传**该码、
///     **不写** `*out`（22 篇 §3.1）。
void RunConvolveHandleRejected(xmt::Case& c)
{
    /* 来源等级常量（逐条标注 ⇒ 失败行自带出处，01 篇 §9 第 7 条） */
    const char* kFact = "数学事实";
    const char* kContract = "本仓契约";

    XmDirichletChar chi3 = MakeChar(3u, kChi3, 3);
    CheckExactTol(c, chi3 != nullptr, "卷积句柄：构造 χ₃ 成功", kContract);
    if (chi3 == nullptr) {
        return;
    }

    /* ── 构造卷积句柄（χ₃ ⊛ χ₃ ⇒ 除数和表）── */
    XmDirichletChar conv = nullptr;
    const XmStatus sc = XmNumberTheory_CharConvolve(chi3, chi3, &conv);
    CheckStatusTol(c, sc, XM_OK, "卷积句柄：χ₃ ⊛ χ₃ 构造成功", kContract);
    CheckExactTol(c, (sc == XM_OK) && (conv != nullptr), "卷积句柄：输出句柄非空", kContract);
    if ((sc != XM_OK) || (conv == nullptr)) {
        XmNumberTheory_CharRelease(chi3);
        return;
    }

    /* ── 前置事实：该表**越出 {0,+1,−1}** ⇒ 它不是字符（数学事实）── */
    int32_t v1 = 0;
    int32_t v2 = 0;
    int32_t v3 = 0;
    CheckStatusTol(c, XmNumberTheory_CharValue(conv, 1, &v1), XM_OK, "卷积句柄：取 (χ₃*χ₃)(1)", kFact);
    CheckStatusTol(c, XmNumberTheory_CharValue(conv, 2, &v2), XM_OK, "卷积句柄：取 (χ₃*χ₃)(2)", kFact);
    CheckStatusTol(c, XmNumberTheory_CharValue(conv, 3, &v3), XM_OK, "卷积句柄：取 (χ₃*χ₃)(3)", kFact);
    CheckExactTol(c, v1 == 1, "卷积句柄：(χ₃*χ₃)(1) = 1", kFact);
    CheckExactTol(c, v2 == -2, "卷积句柄：(χ₃*χ₃)(2) = −2（χ₃(1)χ₃(2) + χ₃(2)χ₃(1) = −1 − 1）", kFact);
    CheckExactTol(c, v3 == 0, "卷积句柄：(χ₃*χ₃)(3) = 0（χ₃(3) = 0）", kFact);
    CheckExactTol(c, (v2 < -1) || (v2 > 1),
                  "卷积句柄：取值越出 {0,+1,−1} ⇒ 该表不是字符（本组其余断言的前置事实）", kFact);

    /* ── 哨兵：一个**已释放**的有理数句柄值（失败路径不解引用它，只比句柄值）── */
    XmRational sentinel = nullptr;
    CheckStatusTol(c, XmSpecial_DirichletLClosedForm(chi3, 2, &sentinel), XM_OK,
                    "哨兵准备：先取一个成功的有理数句柄", kContract);
    CheckExactTol(c, sentinel != nullptr, "哨兵准备：句柄非空", kContract);
    XmRational_Release(sentinel);
    const XmRational before = sentinel;

    const int32_t ns[3] = {1, 2, 3};
    for (int32_t n : ns) {
        char msg[192];
        std::snprintf(msg, sizeof msg, "卷积句柄：L7 闭式入口 n = %d ⇒ XM_UNSUPPORTED",
                      static_cast<int>(n));
        XmRational r = before;
        const XmStatus sl7 = XmSpecial_DirichletLClosedForm(conv, n, &r);
        CheckStatusTol(c, sl7, XM_UNSUPPORTED, msg, kContract);
        CheckExactTol(c, r == before, "卷积句柄：XM_UNSUPPORTED 时出参一字未动（句柄值逐位未变）",
                      kContract);

        /* L1 侧的同一守卫 + 失败码原样透传 */
        XmRational r1 = before;
        const XmStatus sl1 = XmNumberTheory_DirichletLClosedForm(conv, n, &r1);
        std::snprintf(msg, sizeof msg, "卷积句柄：L1 原语 n = %d 同样判 XM_UNSUPPORTED",
                      static_cast<int>(n));
        CheckStatusTol(c, sl1, XM_UNSUPPORTED, msg, kContract);
        std::snprintf(msg, sizeof msg, "卷积句柄：n = %d 时 L7 与 L1 的状态码相同（失败码原样透传）",
                      static_cast<int>(n));
        CheckExactTol(c, sl7 == sl1, msg, kContract);

        /* L1 的另一条同源守卫：广义 Bernoulli */
        XmRational b = nullptr;
        std::snprintf(msg, sizeof msg, "卷积句柄：L1 的广义 Bernoulli 原语 n = %d 判 XM_UNSUPPORTED",
                      static_cast<int>(n));
        CheckStatusTol(c, XmNumberTheory_GeneralizedBernoulli(n, conv, &b), XM_UNSUPPORTED, msg,
                       kContract);
    }

    /* ── f64 入口的守卫是**取值域**判定（不是来源标记）⇒ 对越界表**也**拒绝 ── */
    double fv = 0.0;
    XmErrBound eb;
    CheckStatusTol(c, XmSpecial_DirichletL(conv, 2.0, &fv, &eb), XM_UNSUPPORTED,
                   "卷积句柄：f64 入口按取值域守卫判 XM_UNSUPPORTED（取值越出 {0,+1,−1}）", kContract);

    XmNumberTheory_CharRelease(conv);
    XmNumberTheory_CharRelease(chi3);
}

/// **两入口的不对称（已知局限，如实登记）**：f64 入口按**取值域**判定 ⇒ 取值**恰好
/// 都在 {0,+1,−1}** 的**除数和表**仍可能被接受；闭式入口按**来源标记**判定 ⇒
/// **一律拒绝** ⇒ ⇒ **闭式入口更严格**（公共头的「已知局限」条对应的可执行断言）
/// @note **参照分级**：`(χ₀*χ₀)(n) = 1`（数学事实：Dirichlet 卷积定义 + χ₀ ≡ 1）；
///       `L(2, χ₀) = ζ(2) = π²/6`（数学事实：Euler 的 ζ(2) 公式）；
///       「闭式入口拒绝、f64 入口接受」是**本仓契约**（来源标记 vs 取值域判定）。
void RunRealGuardAsymmetry(xmt::Case& c)
{
    const char* kFact = "数学事实";
    const char* kContract = "本仓契约";

    XmDirichletChar chi0 = MakeChar(1u, kChi0, 1);
    CheckExactTol(c, chi0 != nullptr, "不对称性：构造平凡字符 χ₀ 成功", kContract);
    if (chi0 == nullptr) {
        return;
    }
    XmDirichletChar conv0 = nullptr;
    const XmStatus sc = XmNumberTheory_CharConvolve(chi0, chi0, &conv0);
    CheckStatusTol(c, sc, XM_OK, "不对称性：χ₀ ⊛ χ₀ 构造成功", kContract);
    CheckExactTol(c, (sc == XM_OK) && (conv0 != nullptr), "不对称性：卷积句柄非空", kContract);
    if ((sc != XM_OK) || (conv0 == nullptr)) {
        XmNumberTheory_CharRelease(chi0);
        return;
    }

    /* 取值恰好都在 {0,+1,−1} ⇒ 落在 f64 入口「取值域」判定的盲区里 */
    int32_t v = 0;
    CheckStatusTol(c, XmNumberTheory_CharValue(conv0, 1, &v), XM_OK, "不对称性：取 (χ₀*χ₀)(1)", kFact);
    CheckExactTol(c, v == 1, "不对称性：(χ₀*χ₀)(1) = 1 ⇒ 取值落在 {0,+1,−1} 内", kFact);

    /* f64 入口：**接受**（取值域判定的盲区 ⇒ 已知局限） */
    double lv = 0.0;
    XmErrBound eb;
    const XmStatus sd = XmSpecial_DirichletL(conv0, 2.0, &lv, &eb);
    CheckStatusTol(c, sd, XM_OK, "不对称性：f64 入口接受取值域盲区里的卷积句柄（已知局限）", kContract);
    if (sd == XM_OK) {
        c.Near("不对称性：L(2, χ₀ ⊛ χ₀) = ζ(2) = π²/6", lv, 1.64493406684822643647, 1.0e-13,
               "ζ(2) = π²/6 = 1.6449340668482264364724151666460251892…（数学事实：Euler 的 "
               "ζ(2) 公式）；字面量的双精度舍入 ≤ 0.5 ulp ≈ 1.1e−16；被测 f64 路径在良态区"
               "（s = 2）的实测相对误差 ≤ 4e−16（≤ 2 ULP，11 篇 §4.11.7）⇒ 绝对容差 1e−13"
               "（留裕度；**内部自洽**判据，非独立 oracle）");
    }

    /* 闭式入口：**拒绝**（来源标记 ⇒ 更严格） */
    XmRational r = nullptr;
    CheckStatusTol(c, XmSpecial_DirichletLClosedForm(conv0, 2, &r), XM_UNSUPPORTED,
                   "不对称性：闭式入口拒绝同一张表（来源标记 ⇒ 更严格）", kContract);

    XmNumberTheory_CharRelease(conv0);
    XmNumberTheory_CharRelease(chi0);
}

} /* namespace */

int XmTest_SpecialZetaClosedForm_Run(void)
{
    xmt::Case c;
    RunAbiShape(c);
    RunZetaExactValues(c);
    RunDirichletLExactValues(c);
    RunTrivialCharEqualsZeta(c);
    RunGeneralizedBernoulliRelation(c);
    RunStatusPassthrough(c);
    RunNegPath(c);
    RunNoWriteOnFailure(c);
    RunDeterminism(c);
    RunConvolveHandleRejected(c);
    RunRealGuardAsymmetry(c);
    return c.Report("SpecialZetaClosedForm");
}
