/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumberTheoryNumTheory.cpp
 *  模块:   tests/Unit/NumberTheory（L1 数论套件） / numtheory
 *  职责:   Dirichlet 特征（构造 / 取值 / 卷积）、广义 Bernoulli 数与精确闭式值
 *          （ζ(1-n)、L(1-n,χ)）、整数级数工具（精确部分和 / 分块边界 /
 *          Euler–Maclaurin 修正项）的契约断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 判据一律是「精确相等」，不用浮点 `==`**：本层的原语输出恒为精确有理数
 *      或整数下标 ⇒ 判据用**交叉相乘**（`XmRational_Cmp`）或**逐位比较**
 *      ⇒ 容差恒为 0（每条断言的 tolSrc 内嵌在失败文本里）。
 *
 *      **R2 参照必须与被测「不同算法」**：① 精确部分和的参照走「**lcm 累积**」
 *      （分母恒为最小公倍数 ⇒ 中间量恒不超界），被测走「通分 + 逐步约分」的层内
 *      大整数 ⇒ 失效模式不同源；② 卷积的参照走「**枚举因子**」，被测走「除数和筛」
 *      ⇒ 两边的错误不会同时发生；③ 广义 Bernoulli 数与闭式值用**手算金标准**
 *      （由定义 B_{n,χ} = f^{n-1}·Σ_{a=1}^{f} χ(a)·B_n(a/f) 逐项推出，写在用例表的
 *      注释里）。
 *
 *      **R3 失败路径必须「出参逐字节未变」**：所有负向用例都先把出参填成 0xA5
 *      哨兵，再逐字节（`memcmp`）确认**一个字节都没被碰过**⇒ 能分辨「写了 0」与
 *      「根本没写」（22 篇 §3.1）。`XM_OVERFLOW` 是**唯一**例外：它**只**写需求数。
 *
 *      **R4 确定性要单独断言**：同一输入重复调用 ⇒ 输出**逐字节相同**（不是「相等」
 *      而已——本层的输出是句柄/数组，逐字节相同才排除"内部次序漂移"）。
 *
 *      **R5 白盒只用于「公共面造不出的状态」**：公共构造入口只接受 {0,+1,-1} 的取值
 *      ⇒ **复字符在公共面上不可构造** ⇒ 「复字符 ⇒ XM_UNSUPPORTED」这条契约用
 *      **层内构造入口**（`XmI_CharNewRaw`）造出来断言 ⇒ 这是**结构性不可达**的
 *      诚实登记（公共头已写明），不是把公共面放宽。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、numtheory/numtheory（公共头）、numtheory/bernoulli、
 *          numtheory/internal/char（白盒复字符入口）、arith/bigint
 *  导出:   XmTest_NumberTheoryNumTheory_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；② 失败数 > 0 ⇒ 返回码非 0；
 *          ③ 本套件不持有全局可变状态；④ 本套件创建的每个句柄都被释放
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（L1 数论第三批切片：数论原语套件）
 *============================================================================*/
#include "Framework/Case.h"
#include "NumberTheoryTestUtil.hpp"

/* ⚠ 伞头**故意**放在最前：本 TU 用的 `XmDirichletChar` 与 10 个 `XmNumberTheory_*`
 *   入口的声明**只能**从伞头这条路径拿到 ⇒ 若伞头 `NumberTheory.h` 与
 *   `NumTheory.h` 用了**同名 include 守卫**，后者的内容会被**静默吞掉**
 *   （伞头先 #define，后 include ⇒ 后者的 #ifndef 恒假）⇒ 本 TU **编译期**即炸
 *   ⇒ 这是一道**编译期回归护栏**，不是运行时断言。
 *   （实测踩过：首版误用 `XMATH_NUMBERTHEORY_NUMBERTHEORY_H` ⇒ 被 plancheck 的
 *    L014 抓出，见 05 篇 §7.13 缺陷 D23。） */
#include "XMath/NumberTheory/NumberTheory.h"

#include "NumberTheory/Internal/Char.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/Core/Precision.h"
#include "XMath/NumberTheory/Bernoulli.h"
#include "XMath/NumberTheory/NumTheory.h"

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>

namespace {

using xmnumtest::RefNextRange;

/* ── 哨兵与断言助手 ────────────────────────────────────────────────────────── */

/// 哨兵位型（出参按字节填 0xA5；**永不解引用**）
constexpr uintptr_t kSentinelBits = 0xA5A5A5A5A5A5A5A5ULL;

/// 哨兵有理数句柄（只比较字节，不解引用）
XmRational MakeRatSentinel()
{
    return reinterpret_cast<XmRational>(kSentinelBits);
}

/// 哨兵字符句柄（只比较字节，不解引用）
XmDirichletChar MakeCharSentinel()
{
    return reinterpret_cast<XmDirichletChar>(kSentinelBits);
}

/// 出参是否**逐字节**仍等于哨兵（能分辨「写了 0」与「根本没写」）
template <class T>
bool Unchanged(const T& v, const T& sentinel)
{
    return memcmp(&v, &sentinel, sizeof(T)) == 0;
}

/// 精确相等断言（容差恒为 0；tolSrc 内嵌在失败文本里）
void CheckExact(xmt::Case& c, bool cond, const char* what)
{
    char msg[400];
    std::snprintf(msg, sizeof msg, "%s [tolSrc: 精确判据（容差 0；逐位/交叉相乘相等）]", what);
    c.Check(cond, msg);
}

/// 状态码断言（tolSrc 内嵌）
void CheckStatus(xmt::Case& c, XmStatus got, XmStatus want, const char* what)
{
    char msg[400];
    std::snprintf(msg, sizeof msg, "%s [tolSrc: 状态码逐位相等（无容差）]", what);
    c.Status(got, want, msg);
}

/// 精确比较两个有理数（交叉相乘；**不用**浮点 `==`）
bool RatEq(XmRational a, XmRational b)
{
    int32_t sign = 0;
    if (XmRational_Cmp(a, b, &sign) != XM_OK) {
        return false;
    }
    return sign == 0;
}

/// 有理数与「整数对」的精确比较
bool RatEqInts(XmRational v, int64_t num, int64_t den)
{
    XmRational g = nullptr;
    if (XmRational_FromInts(num, den, &g) != XM_OK) {
        return false;
    }
    const bool eq = RatEq(v, g);
    XmRational_Release(g);
    return eq;
}

/// 有理数的可读文本（用于失败诊断）
std::string RatStr(XmRational v)
{
    char buf[128];
    size_t len = 0;
    if (XmRational_ToStr(v, buf, sizeof buf, &len) != XM_OK) {
        return std::string("<overflow>");
    }
    buf[len] = '\0'; /* ⚠ `XmRational_ToStr` **不写**结尾的 '\0'（公共头约定） */
    return std::string(buf);
}

/* ── 参照实现（与被测不同算法）───────────────────────────────────────────── */

/// 参照：最大公约数（**Euclid 口径**；与被测的二进制 gcd 不同族）
int64_t RefGcdI64(int64_t a, int64_t b)
{
    if (a < 0) {
        a = -a;
    }
    if (b < 0) {
        b = -b;
    }
    while (b != 0) {
        const int64_t t = a % b;
        a = b;
        b = t;
    }
    return (a == 0) ? 1 : a;
}

/// 参照：χ(n)（表 + 周期延拓；表长不足按 0）
/// @param[in] v     取值表（v[i] = χ(i+1)）
/// @param[in] count 表长
/// @param[in] f     模数
/// @param[in] n     自变量
/// @return χ(n)
int32_t RefCharValue(const int32_t* v, uint32_t count, uint32_t f, int64_t n)
{
    int64_t r = n % static_cast<int64_t>(f);
    if (r < 0) {
        r += static_cast<int64_t>(f);
    }
    const int64_t idx = (r == 0) ? (static_cast<int64_t>(f) - 1) : (r - 1);
    if (idx >= static_cast<int64_t>(count)) {
        return 0;
    }
    return v[idx];
}

/// 参照：Dirichlet 卷积的除数和（**枚举因子**；与被测的「筛」不同算法）
int32_t RefConvolveValue(const int32_t* va, uint32_t ca, uint32_t fa, const int32_t* vb,
                          uint32_t cb, uint32_t fb, int64_t n)
{
    int32_t acc = 0;
    for (int64_t d = 1; d <= n; ++d) {
        if ((n % d) != 0) {
            continue;
        }
        const int64_t m = n / d;
        acc += RefCharValue(va, ca, fa, d) * RefCharValue(vb, cb, fb, m);
    }
    return acc;
}

/// 参照：Σ_{n=n0}^{n1} n^{-s} 的**逐项精确求和**（int64 域；**lcm 累积**口径）
/// @note 与被测**不同算法**：被测走「通分 + 逐步约分」（层内大整数），本参照走
///       「lcm 累积」（分母恒为各 n^s 的最小公倍数 ⇒ 中间量恒不超界）⇒ 失效模式
///       不同源（A-043 的教训：同源参照等于自己验自己）。
/// @param[in]  s   指数
/// @param[in]  n0  左端
/// @param[in]  n1  右端
/// @param[out] num 分子（已约分）
/// @param[out] den 分母（已约分、> 0）
void RefSumInversePower(int32_t s, int64_t n0, int64_t n1, int64_t* num, int64_t* den)
{
    int64_t acc_num = 0;
    int64_t acc_den = 1;
    for (int64_t n = n0; n <= n1; ++n) {
        int64_t t = 1;
        for (int32_t i = 0; i < s; ++i) {
            t *= n; /* 测试域内 n ≤ 1000、s ≤ 3 ⇒ t ≤ 10^9 ⇒ 不溢出 */
        }
        const int64_t g = RefGcdI64(acc_den, t);
        const int64_t tg = t / g;
        const int64_t dg = acc_den / g;
        /* acc/den + 1/t = (acc·(t/g) + den/g) / lcm(den, t) */
        acc_num = acc_num * tg + dg;
        acc_den = acc_den * tg;
    }
    const int64_t g = RefGcdI64(acc_num, acc_den);
    *num = acc_num / g;
    *den = acc_den / g;
}

/* ── 字符用例表 ────────────────────────────────────────────────────────────── */

/// 模 5 的**二次**（Legendre）实字符：χ(1..5) = 1, -1, -1, 1, 0
constexpr int32_t kQuad5[5] = {1, -1, -1, 1, 0};

/// 模 3 的**二次**实字符：χ(1..3) = 1, -1, 0
constexpr int32_t kQuad3[3] = {1, -1, 0};

/// 平凡字符（模 1）：χ(n) = 1
constexpr int32_t kTrivial1[1] = {1};

/// 广义 Bernoulli 数的**手算金标准**（由定义 B_{n,χ} = f^{n-1}·Σ_{a=1}^{f} χ(a)·B_n(a/f)
/// 逐项推出；分母恒正、已约分）
struct ChiGolden {
    int32_t n;    ///< 下标
    int64_t num;  ///< 分子
    int64_t den;  ///< 分母
};

/// 平凡字符（f = 1）：B_{n,χ} = B_n(1)（= B_n（n ≠ 1）；B_1(1) = +1/2）
constexpr ChiGolden kGoldenTrivial[] = {
    {1, 1, 2},   /* B_1(1) = 1 - 1/2 = +1/2（注意：**不是** B_1 = -1/2） */
    {2, 1, 6},   /* B_2(1) = B_2 = 1/6 */
    {3, 0, 1},   /* B_3(1) = 0 */
    {4, -1, 30}, /* B_4(1) = B_4 = -1/30 */
    {6, 1, 42},  /* B_6(1) = B_6 = 1/42 */
};

/// 模 5 二次字符：S_k = Σ_{a=1}^{5} χ(a)a^k ⇒ S_0 = S_1 = 0、S_2 = 4、S_3 = 30、S_4 = 160
/// ⇒ B_{1,χ} = 0、B_{2,χ} = 4/5、B_{3,χ} = 0、B_{4,χ} = -8、B_{5,χ} = 0
constexpr ChiGolden kGoldenQuad5[] = {
    {1, 0, 1}, {2, 4, 5}, {3, 0, 1}, {4, -8, 1}, {5, 0, 1},
};

/// 模 3 二次字符：S_0 = 0、S_1 = -1、S_2 = -3、S_3 = -7
/// ⇒ B_{1,χ} = -1/3、B_{2,χ} = 0、B_{3,χ} = 2/3、B_{4,χ} = 0
constexpr ChiGolden kGoldenQuad3[] = {
    {1, -1, 3}, {2, 0, 1}, {3, 2, 3}, {4, 0, 1},
};

/* ── 段落 ──────────────────────────────────────────────────────────────────── */

/// ① 构造入口的校验口径（负向 + 出参逐字节未变）
void SectionCharNew(xmt::Case& c)
{
    CheckStatus(c, XmNumberTheory_CharNew(5u, kQuad5, 5, nullptr), XM_BAD_PARAM,
                "CharNew: out 为空 ⇒ XM_BAD_PARAM");

    /* 逐个负向用例（哨兵 + 逐字节核对） */
    {
        const XmDirichletChar sentinel = MakeCharSentinel();
        XmDirichletChar out = sentinel;
        CheckStatus(c, XmNumberTheory_CharNew(0u, kTrivial1, 1, &out), XM_BAD_PARAM,
                    "CharNew: 模数为 0 ⇒ XM_BAD_PARAM");
        CheckExact(c, Unchanged(out, sentinel), "CharNew 失败时 out 逐字节未变（模数为 0）");
    }
    {
        const XmDirichletChar sentinel = MakeCharSentinel();
        XmDirichletChar out = sentinel;
        CheckStatus(c, XmNumberTheory_CharNew(5u, kQuad5, -1, &out), XM_BAD_PARAM,
                    "CharNew: 表长为负 ⇒ XM_BAD_PARAM");
        CheckExact(c, Unchanged(out, sentinel), "CharNew 失败时 out 逐字节未变（表长为负）");
    }
    {
        const XmDirichletChar sentinel = MakeCharSentinel();
        XmDirichletChar out = sentinel;
        CheckStatus(c, XmNumberTheory_CharNew(3u, kQuad5, 5, &out), XM_BAD_PARAM,
                    "CharNew: 表长超过模数 ⇒ XM_BAD_PARAM");
        CheckExact(c, Unchanged(out, sentinel), "CharNew 失败时 out 逐字节未变（表长超过模数）");
    }
    {
        const XmDirichletChar sentinel = MakeCharSentinel();
        XmDirichletChar out = sentinel;
        CheckStatus(c, XmNumberTheory_CharNew(5u, nullptr, 3, &out), XM_BAD_PARAM,
                    "CharNew: 表非空但指针为空 ⇒ XM_BAD_PARAM");
        CheckExact(c, Unchanged(out, sentinel), "CharNew 失败时 out 逐字节未变（表指针为空）");
    }
    {
        const int32_t bad[3] = {1, 2, -1};
        const XmDirichletChar sentinel = MakeCharSentinel();
        XmDirichletChar out = sentinel;
        CheckStatus(c, XmNumberTheory_CharNew(5u, bad, 3, &out), XM_BAD_PARAM,
                    "CharNew: 取值含 2 ⇒ XM_BAD_PARAM");
        CheckExact(c, Unchanged(out, sentinel), "CharNew 失败时 out 逐字节未变（取值含 2）");
    }
    {
        const int32_t bad[3] = {1, -1, -2};
        const XmDirichletChar sentinel = MakeCharSentinel();
        XmDirichletChar out = sentinel;
        CheckStatus(c, XmNumberTheory_CharNew(5u, bad, 3, &out), XM_BAD_PARAM,
                    "CharNew: 取值含 -2 ⇒ XM_BAD_PARAM");
        CheckExact(c, Unchanged(out, sentinel), "CharNew 失败时 out 逐字节未变（取值含 -2）");
    }

    /* 正例：模 5 二次字符 */
    XmDirichletChar chi5 = nullptr;
    CheckStatus(c, XmNumberTheory_CharNew(5u, kQuad5, 5, &chi5), XM_OK,
                "CharNew: 模 5 二次字符构造成功");
    CheckExact(c, chi5 != nullptr, "CharNew: 成功时 out 是非空句柄");

    /* 平凡字符（模 1） */
    XmDirichletChar triv = nullptr;
    CheckStatus(c, XmNumberTheory_CharNew(1u, kTrivial1, 1, &triv), XM_OK,
                "CharNew: 平凡字符（模 1）构造成功");

    /* 释放：空指针安全 + 正常释放 */
    CheckStatus(c, XmNumberTheory_CharRelease(nullptr), XM_OK, "CharRelease: 空指针安全");
    CheckStatus(c, XmNumberTheory_CharRelease(chi5), XM_OK, "CharRelease: 正常释放");
    CheckStatus(c, XmNumberTheory_CharRelease(triv), XM_OK, "CharRelease: 正常释放（平凡字符）");
}

/// ② 取值：手算表 / 周期性 / χ(-1) / 负自变量 / 失败路径
void SectionCharValue(xmt::Case& c)
{
    XmDirichletChar chi = nullptr;
    CheckStatus(c, XmNumberTheory_CharNew(5u, kQuad5, 5, &chi), XM_OK, "取值段: 构造成功");

    /* 手算表：χ(1..5) = 1, -1, -1, 1, 0 */
    const int32_t expect[5] = {1, -1, -1, 1, 0};
    for (int32_t a = 1; a <= 5; ++a) {
        int32_t v = 0;
        CheckStatus(c, XmNumberTheory_CharValue(chi, a, &v), XM_OK, "取值段: CharValue 成功");
        char msg[160];
        std::snprintf(msg, sizeof msg, "字符取值: χ(%d) = %d（判据：手算表）", static_cast<int>(a),
                      static_cast<int>(expect[a - 1]));
        CheckExact(c, v == expect[a - 1], msg);
    }

    /* 周期性：χ(n + 5) = χ(n)（1000 个随机 n） */
    uint64_t rng = 0x5EED1234ABCDEF01ULL;
    for (int32_t i = 0; i < 1000; ++i) {
        const int64_t n = RefNextRange(&rng, -100000, 100000);
        int32_t v1 = 0;
        int32_t v2 = 0;
        CheckStatus(c, XmNumberTheory_CharValue(chi, n, &v1), XM_OK, "周期性段: 取值成功");
        CheckStatus(c, XmNumberTheory_CharValue(chi, n + 5, &v2), XM_OK, "周期性段: 取值成功");
        char msg[160];
        std::snprintf(msg, sizeof msg, "字符周期性: χ(%lld) = χ(%lld)",
                      static_cast<long long>(n), static_cast<long long>(n + 5));
        CheckExact(c, v1 == v2, msg);
    }

    /* χ(-1) ∈ {+1, -1}（实字符的非退化性） */
    int32_t vneg1 = 0;
    CheckStatus(c, XmNumberTheory_CharValue(chi, -1, &vneg1), XM_OK, "χ(-1): 取值成功");
    CheckExact(c, (vneg1 == 1) || (vneg1 == -1), "字符正性: χ(-1) ∈ {+1, -1}");

    /* 负自变量与 0：χ(-1) = χ(4) = 1（周期性）；χ(0) = χ(5) = 0 */
    int32_t vz = 0;
    int32_t vm1 = 0;
    CheckStatus(c, XmNumberTheory_CharValue(chi, 0, &vz), XM_OK, "χ(0): 取值成功");
    CheckStatus(c, XmNumberTheory_CharValue(chi, -1, &vm1), XM_OK, "χ(-1): 取值成功");
    CheckExact(c, vz == 0, "字符取值: χ(0) = χ(f) = 0");
    CheckExact(c, vm1 == 1, "字符取值: χ(-1) = χ(f-1) = 1");

    /* 失败路径：空句柄 / 空出参；出参逐字节未变 */
    {
        const int32_t sentinel = static_cast<int32_t>(0xA5A5A5A5u);
        int32_t v = sentinel;
        CheckStatus(c, XmNumberTheory_CharValue(nullptr, 3, &v), XM_BAD_PARAM,
                    "CharValue: 句柄为空 ⇒ XM_BAD_PARAM");
        CheckExact(c, Unchanged(v, sentinel), "CharValue 失败时出参逐字节未变（句柄为空）");
    }
    {
        CheckStatus(c, XmNumberTheory_CharValue(chi, 3, nullptr), XM_BAD_PARAM,
                    "CharValue: 出参为空 ⇒ XM_BAD_PARAM");
    }

    XmNumberTheory_CharRelease(chi);
}

/// ③ Dirichlet 卷积：参照对拍 + 手算金标准 + 模数口径
void SectionCharConvolve(xmt::Case& c)
{
    XmDirichletChar q5 = nullptr;
    XmDirichletChar q3 = nullptr;
    XmDirichletChar triv = nullptr;
    CheckStatus(c, XmNumberTheory_CharNew(5u, kQuad5, 5, &q5), XM_OK, "卷积段: 构造模 5");
    CheckStatus(c, XmNumberTheory_CharNew(3u, kQuad3, 3, &q3), XM_OK, "卷积段: 构造模 3");
    CheckStatus(c, XmNumberTheory_CharNew(1u, kTrivial1, 1, &triv), XM_OK, "卷积段: 构造平凡字符");

    /* ③.1 自卷积（**除数和不是 {0,±1}** ⇒ 不得钳位）：手算金标准 */
    {
        XmDirichletChar res = nullptr;
        CheckStatus(c, XmNumberTheory_CharConvolve(q5, q5, &res), XM_OK, "卷积: 模 5 自卷积成功");
        const int32_t golden[5] = {1, -2, -2, 3, 0};
        for (int32_t i = 0; i < 5; ++i) {
            int32_t v = 0;
            CheckStatus(c, XmNumberTheory_CharValue(res, i + 1, &v), XM_OK, "卷积: 取值成功");
            char msg[200];
            std::snprintf(msg, sizeof msg, "卷积金标准: (χ*χ)(%d) = %d（判据：除数和手算表）",
                          static_cast<int>(i + 1), static_cast<int>(golden[i]));
            CheckExact(c, v == golden[i], msg);
        }
        XmNumberTheory_CharRelease(res);
    }

    /* ③.2 与平凡字符卷积：模 5（lcm(5,1) = 5）
     *     手算：1(m) ≡ 1（一切 m ≥ 1）⇒ (χ*1)(n) = Σ_{d|n} χ(d)：
     *       n=1: χ(1) = 1；n=2: χ(1)+χ(2) = 1-1 = 0；n=3: χ(1)+χ(3) = 0；
     *       n=4: χ(1)+χ(2)+χ(4) = 1-1+1 = 1；n=5: χ(1)+χ(5) = 1+0 = **1**。
     *     ⚠ n = 5 这一项**不是** 0：因子 5 的贡献是 χ(5)·1(1) = 0，但因子 1 的
     *       贡献是 χ(1)·1(5) = **1** ⇒ 首版金标准把它写成 0（手算错，实测抓出，
     *       见 05 篇 §7.13 缺陷 D21；实现侧一直是对的）。 */
    {
        XmDirichletChar res = nullptr;
        CheckStatus(c, XmNumberTheory_CharConvolve(q5, triv, &res), XM_OK,
                    "卷积: 模 5 与平凡字符卷积成功");
        const int32_t golden[5] = {1, 0, 0, 1, 1};
        for (int32_t i = 0; i < 5; ++i) {
            int32_t v = 0;
            CheckStatus(c, XmNumberTheory_CharValue(res, i + 1, &v), XM_OK, "卷积: 取值成功");
            char msg[200];
            std::snprintf(msg, sizeof msg, "卷积金标准: (χ*1)(%d) = %d（判据：除数和手算表）",
                          static_cast<int>(i + 1), static_cast<int>(golden[i]));
            CheckExact(c, v == golden[i], msg);
        }
        XmNumberTheory_CharRelease(res);
    }

    /* ③.3 与参照实现对拍（模 3 × 模 5 ⇒ 模 15） */
    {
        XmDirichletChar res = nullptr;
        CheckStatus(c, XmNumberTheory_CharConvolve(q3, q5, &res), XM_OK,
                    "卷积: 模 3 × 模 5 卷积成功");
        for (int32_t n = 1; n <= 15; ++n) {
            int32_t v = 0;
            CheckStatus(c, XmNumberTheory_CharValue(res, n, &v), XM_OK, "卷积: 取值成功");
            const int32_t want = RefConvolveValue(kQuad3, 3u, 3u, kQuad5, 5u, 5u, n);
            char msg[200];
            std::snprintf(msg, sizeof msg, "卷积参照对拍: (χ₃*χ₅)(%d) = %d（判据：枚举因子的参照）",
                          static_cast<int>(n), static_cast<int>(want));
            CheckExact(c, v == want, msg);
        }
        XmNumberTheory_CharRelease(res);
    }

    /* ③.4 与参照实现对拍（自卷积，100 个随机下标） */
    {
        XmDirichletChar res = nullptr;
        CheckStatus(c, XmNumberTheory_CharConvolve(q5, q5, &res), XM_OK, "卷积: 自卷积成功");
        uint64_t rng = 0xC0FFEE1234567890ULL;
        for (int32_t i = 0; i < 100; ++i) {
            const int64_t n = RefNextRange(&rng, 1, 5);
            int32_t v = 0;
            CheckStatus(c, XmNumberTheory_CharValue(res, n, &v), XM_OK, "卷积: 取值成功");
            const int32_t want = RefConvolveValue(kQuad5, 5u, 5u, kQuad5, 5u, 5u, n);
            char msg[200];
            std::snprintf(msg, sizeof msg, "卷积参照对拍: (χ₅*χ₅)(%lld) = %d（判据：枚举因子的参照）",
                          static_cast<long long>(n), static_cast<int>(want));
            CheckExact(c, v == want, msg);
        }
        XmNumberTheory_CharRelease(res);
    }

    /* ③.5 失败路径：空参数 ⇒ XM_BAD_PARAM；出参逐字节未变 */
    {
        const XmDirichletChar sentinel = MakeCharSentinel();
        XmDirichletChar res = sentinel;
        CheckStatus(c, XmNumberTheory_CharConvolve(nullptr, q5, &res), XM_BAD_PARAM,
                    "CharConvolve: 左句柄为空 ⇒ XM_BAD_PARAM");
        CheckExact(c, Unchanged(res, sentinel), "CharConvolve 失败时 out 逐字节未变（左句柄为空）");
    }
    {
        const XmDirichletChar sentinel = MakeCharSentinel();
        XmDirichletChar res = sentinel;
        CheckStatus(c, XmNumberTheory_CharConvolve(q5, nullptr, &res), XM_BAD_PARAM,
                    "CharConvolve: 右句柄为空 ⇒ XM_BAD_PARAM");
        CheckExact(c, Unchanged(res, sentinel), "CharConvolve 失败时 out 逐字节未变（右句柄为空）");
    }
    {
        CheckStatus(c, XmNumberTheory_CharConvolve(q5, q5, nullptr), XM_BAD_PARAM,
                    "CharConvolve: 出参为空 ⇒ XM_BAD_PARAM");
    }

    XmNumberTheory_CharRelease(q5);
    XmNumberTheory_CharRelease(q3);
    XmNumberTheory_CharRelease(triv);
}

/// ④ 广义 Bernoulli 数与 L 闭式（锚点 29 / 30）
void SectionGeneralizedBernoulli(xmt::Case& c)
{
    struct ChiCase {
        const char* name;
        uint32_t conductor;
        const int32_t* values;
        uint32_t count;
        const ChiGolden* golden;
        int32_t goldenCount;
    };
    const ChiCase cases[] = {
        {"平凡字符(f=1)", 1u, kTrivial1, 1u, kGoldenTrivial,
         static_cast<int32_t>(sizeof(kGoldenTrivial) / sizeof(kGoldenTrivial[0]))},
        {"模5二次字符", 5u, kQuad5, 5u, kGoldenQuad5,
         static_cast<int32_t>(sizeof(kGoldenQuad5) / sizeof(kGoldenQuad5[0]))},
        {"模3二次字符", 3u, kQuad3, 3u, kGoldenQuad3,
         static_cast<int32_t>(sizeof(kGoldenQuad3) / sizeof(kGoldenQuad3[0]))},
    };

    for (const ChiCase& cc : cases) {
        XmDirichletChar chi = nullptr;
        CheckStatus(
            c, XmNumberTheory_CharNew(cc.conductor, cc.values, static_cast<int32_t>(cc.count), &chi),
            XM_OK, "广义 Bernoulli 段: 构造字符");
        for (int32_t gi = 0; gi < cc.goldenCount; ++gi) {
            const ChiGolden& g = cc.golden[gi];
            XmRational b = nullptr;
            CheckStatus(c, XmNumberTheory_GeneralizedBernoulli(g.n, chi, &b), XM_OK,
                        "广义 Bernoulli 段: 计算成功");
            char msg[300];
            std::snprintf(msg, sizeof msg,
                          "广义 Bernoulli 金标准: B_{%d,%s} = %lld/%lld（实际 %s；判据：定义手算表）",
                          static_cast<int>(g.n), cc.name, static_cast<long long>(g.num),
                          static_cast<long long>(g.den), RatStr(b).c_str());
            CheckExact(c, RatEqInts(b, g.num, g.den), msg);

            /* 锚点 29：L(1-n,χ) = -B_{n,χ}/n ⇒ 分子分母逐位相等 */
            XmRational l = nullptr;
            CheckStatus(c, XmNumberTheory_DirichletLClosedForm(chi, g.n, &l), XM_OK,
                        "L 闭式段: 计算成功");
            CheckExact(c, RatEqInts(l, -g.num, static_cast<int64_t>(g.den) * g.n),
                       "锚点 29: L(1-n,χ) = -B_{n,χ}/n（分子分母逐位相等）");

            XmRational_Release(b);
            XmRational_Release(l);
        }
        XmNumberTheory_CharRelease(chi);
    }

    /* 锚点 29（续）：随机下标上的自洽（l = -b/n，用公共有理数算术独立复算） */
    {
        XmDirichletChar chi = nullptr;
        CheckStatus(c, XmNumberTheory_CharNew(5u, kQuad5, 5, &chi), XM_OK, "自洽段: 构造字符");
        uint64_t rng = 0x13579BDF2468ACE0ULL;
        for (int32_t i = 0; i < 40; ++i) {
            const int32_t n = static_cast<int32_t>(RefNextRange(&rng, 1, 12));
            XmRational b = nullptr;
            XmRational l = nullptr;
            CheckStatus(c, XmNumberTheory_GeneralizedBernoulli(n, chi, &b), XM_OK,
                        "自洽段: 广义 Bernoulli 计算成功");
            CheckStatus(c, XmNumberTheory_DirichletLClosedForm(chi, n, &l), XM_OK,
                        "自洽段: L 闭式计算成功");
            XmRational want = nullptr;
            XmRational neg = nullptr;
            XmRational nnum = nullptr;
            CheckStatus(c, XmRational_Neg(b, &neg), XM_OK, "自洽段: 取负");
            CheckStatus(c, XmRational_FromInts(static_cast<int64_t>(n), 1, &nnum), XM_OK,
                        "自洽段: 构造 n");
            CheckStatus(c, XmRational_Div(neg, nnum, &want), XM_OK, "自洽段: 求 -b/n");
            int32_t sign = 0;
            CheckStatus(c, XmRational_Cmp(l, want, &sign), XM_OK, "自洽段: 比较");
            char msg[200];
            std::snprintf(msg, sizeof msg, "锚点 29: n = %d 时 L(1-n,χ) = -B_{n,χ}/n",
                          static_cast<int>(n));
            CheckExact(c, sign == 0, msg);
            XmRational_Release(b);
            XmRational_Release(l);
            XmRational_Release(neg);
            XmRational_Release(nnum);
            XmRational_Release(want);
        }
        XmNumberTheory_CharRelease(chi);
    }

    /* 锚点 30：复字符 ⇒ XM_UNSUPPORTED（白盒构造；公共面**造不出**复字符） */
    {
        XmDirichletChar cx = nullptr;
        CheckStatus(c, xm::numtheory::XmI_CharNewRaw(5u, kQuad5, 5, 0, &cx), XM_OK,
                    "白盒: 构造复字符");
        const XmRational sentinel = MakeRatSentinel();
        XmRational out = sentinel;
        CheckStatus(c, XmNumberTheory_DirichletLClosedForm(cx, 2, &out), XM_UNSUPPORTED,
                    "锚点 30: 复字符 ⇒ XM_UNSUPPORTED（L 闭式）");
        CheckExact(c, Unchanged(out, sentinel), "锚点 30: 失败时出参逐字节未变（复字符，L 闭式）");
        XmRational out2 = sentinel;
        CheckStatus(c, XmNumberTheory_GeneralizedBernoulli(2, cx, &out2), XM_UNSUPPORTED,
                    "锚点 30: 复字符 ⇒ XM_UNSUPPORTED（广义 Bernoulli）");
        CheckExact(c, Unchanged(out2, sentinel),
                   "锚点 30: 失败时出参逐字节未变（复字符，广义 Bernoulli）");
        XmNumberTheory_CharRelease(cx);
    }

    /* 锚点 30：下标越界 ⇒ XM_DOMAIN（n = 0）/ XM_BAD_PARAM（n < 0）；出参未变 */
    {
        XmDirichletChar chi = nullptr;
        CheckStatus(c, XmNumberTheory_CharNew(5u, kQuad5, 5, &chi), XM_OK, "越界段: 构造字符");
        const XmRational sentinel = MakeRatSentinel();
        XmRational out = sentinel;
        CheckStatus(c, XmNumberTheory_DirichletLClosedForm(chi, 0, &out), XM_DOMAIN,
                    "锚点 30: n = 0 ⇒ XM_DOMAIN（L 闭式）");
        CheckExact(c, Unchanged(out, sentinel), "锚点 30: 失败时出参逐字节未变（n = 0）");
        XmRational out2 = sentinel;
        CheckStatus(c, XmNumberTheory_GeneralizedBernoulli(0, chi, &out2), XM_DOMAIN,
                    "锚点 30: n = 0 ⇒ XM_DOMAIN（广义 Bernoulli）");
        CheckExact(c, Unchanged(out2, sentinel),
                   "锚点 30: 失败时出参逐字节未变（n = 0，广义 Bernoulli）");
        XmRational out3 = sentinel;
        CheckStatus(c, XmNumberTheory_DirichletLClosedForm(chi, -1, &out3), XM_BAD_PARAM,
                    "锚点 30: n < 0 ⇒ XM_BAD_PARAM（L 闭式）");
        CheckExact(c, Unchanged(out3, sentinel), "锚点 30: 失败时出参逐字节未变（n < 0）");
        XmRational out4 = sentinel;
        CheckStatus(c, XmNumberTheory_DirichletLClosedForm(nullptr, 2, &out4), XM_BAD_PARAM,
                    "锚点 30: 句柄为空 ⇒ XM_BAD_PARAM");
        CheckExact(c, Unchanged(out4, sentinel), "锚点 30: 失败时出参逐字节未变（句柄为空）");
        CheckStatus(c, XmNumberTheory_DirichletLClosedForm(chi, 2, nullptr), XM_BAD_PARAM,
                    "锚点 30: 出参为空 ⇒ XM_BAD_PARAM");
        XmNumberTheory_CharRelease(chi);
    }

    /* 能力边界：下标超出上限 ⇒ XM_UNSUPPORTED；出参未变 */
    {
        XmDirichletChar chi = nullptr;
        CheckStatus(c, XmNumberTheory_CharNew(1u, kTrivial1, 1, &chi), XM_OK, "边界段: 构造字符");
        const XmRational sentinel = MakeRatSentinel();
        XmRational out = sentinel;
        CheckStatus(c, XmNumberTheory_GeneralizedBernoulli(
                          XM_NUMBERTHEORY_CHAR_MAX_BERNULLI_INDEX + 1, chi, &out),
                    XM_UNSUPPORTED, "能力边界: 下标超上限 ⇒ XM_UNSUPPORTED");
        CheckExact(c, Unchanged(out, sentinel),
                   "能力边界: 失败时出参逐字节未变（下标超上限）");
        XmNumberTheory_CharRelease(chi);
    }

    /* ★ **2026-10-24 负责人复核新增**：**卷积句柄必须被「只支持实字符」的入口拒绝**。
     *   背景：`XmNumberTheory_CharConvolve` 的输出是**除数和表**（**不是**字符）⇒
     *   它的句柄被标记为**非实字符**（`real = 0`）⇒ 本层与 L7 的「实字符专用」入口
     *   必须对它返回 `XM_UNSUPPORTED`，**而不是**拿除数和表当字符算出貌似合理的错值。
     *   （此前 `real` 被硬写成 1 ⇒ 该守卫**结构性不可达** ⇒ 这是本断言要钉死的回归点。） */
    {
        XmDirichletChar q5 = nullptr;
        CheckStatus(c, XmNumberTheory_CharNew(5u, kQuad5, 5, &q5), XM_OK,
                    "卷积守卫段: 构造模 5 二次字符");
        XmDirichletChar conv = nullptr;
        CheckStatus(c, XmNumberTheory_CharConvolve(q5, q5, &conv), XM_OK,
                    "卷积守卫段: 自卷积成功（除数和表）");
        /* 前提自证：除数和表的取值**确实越出 {0,+1,−1}** ⇒ 它确实不是实字符 */
        {
            int32_t v = 0;
            CheckStatus(c, XmNumberTheory_CharValue(conv, 2, &v), XM_OK,
                        "卷积守卫段: 取值成功");
            CheckExact(c, (v == -2), "卷积守卫段: 取值确实越出 {0,+1,−1}（n=2 处为 −2）");
        }
        {
            const XmRational sentinel = MakeRatSentinel();
            XmRational out = sentinel;
            CheckStatus(c, XmNumberTheory_GeneralizedBernoulli(2, conv, &out), XM_UNSUPPORTED,
                        "卷积守卫段: 非实字符 ⇒ XM_UNSUPPORTED（广义 Bernoulli）");
            CheckExact(c, Unchanged(out, sentinel),
                       "卷积守卫段: 失败时出参逐字节未变（广义 Bernoulli）");
        }
        {
            const XmRational sentinel = MakeRatSentinel();
            XmRational out = sentinel;
            CheckStatus(c, XmNumberTheory_DirichletLClosedForm(conv, 2, &out), XM_UNSUPPORTED,
                        "卷积守卫段: 非实字符 ⇒ XM_UNSUPPORTED（L 闭式）");
            CheckExact(c, Unchanged(out, sentinel),
                       "卷积守卫段: 失败时出参逐字节未变（L 闭式）");
        }
        XmNumberTheory_CharRelease(conv);
        XmNumberTheory_CharRelease(q5);
    }
}

/// ⑤ ζ 的精确闭式值（锚点 31）
void SectionZetaClosedForm(xmt::Case& c)
{
    struct ZetaCase {
        int32_t n;
        int64_t num;
        int64_t den;
    };
    /* ζ(1-n) = -B_n/n；n = 1 是**唯一例外**（ζ(0) = -1/2；第一约定下 -B_1/1 = +1/2）*/
    const ZetaCase cases[] = {
        {1, -1, 2},   /* ζ(0) = -1/2 */
        {2, -1, 12},  /* ζ(-1) = -1/12 */
        {3, 0, 1},    /* ζ(-2) = 0 */
        {4, 1, 120},  /* ζ(-3) = 1/120 */
        {5, 0, 1},    /* ζ(-4) = 0 */
        {6, -1, 252}, /* ζ(-5) = -1/252 */
        {8, 1, 240},  /* ζ(-7) = 1/240 */
    };
    for (const ZetaCase& z : cases) {
        XmRational v = nullptr;
        CheckStatus(c, XmNumberTheory_ZetaClosedForm(z.n, &v), XM_OK, "ζ 闭式段: 计算成功");
        char msg[220];
        std::snprintf(msg, sizeof msg, "锚点 31: ζ(1-%d) = %lld/%lld（判据：-B_n/n 的精确值）",
                      static_cast<int>(z.n), static_cast<long long>(z.num),
                      static_cast<long long>(z.den));
        CheckExact(c, RatEqInts(v, z.num, z.den), msg);
        XmRational_Release(v);
    }

    /* 与公共 Bernoulli 入口的交叉互校：ζ(1-n) = -B_n/n（逐位） */
    {
        uint64_t rng = 0x2468ACE013579BDFULL;
        for (int32_t i = 0; i < 20; ++i) {
            const int32_t n = static_cast<int32_t>(RefNextRange(&rng, 2, 20));
            XmRational z = nullptr;
            XmRational b = nullptr;
            CheckStatus(c, XmNumberTheory_ZetaClosedForm(n, &z), XM_OK, "ζ 交叉互校: 计算成功");
            CheckStatus(c, XmNumberTheory_BernoulliNum(n, &b), XM_OK, "ζ 交叉互校: Bernoulli 成功");
            XmRational want = nullptr;
            XmRational neg = nullptr;
            XmRational nnum = nullptr;
            CheckStatus(c, XmRational_Neg(b, &neg), XM_OK, "ζ 交叉互校: 取负");
            CheckStatus(c, XmRational_FromInts(static_cast<int64_t>(n), 1, &nnum), XM_OK,
                        "ζ 交叉互校: 构造 n");
            CheckStatus(c, XmRational_Div(neg, nnum, &want), XM_OK, "ζ 交叉互校: 相除");
            int32_t sign = 0;
            CheckStatus(c, XmRational_Cmp(z, want, &sign), XM_OK, "ζ 交叉互校: 比较");
            char msg[200];
            std::snprintf(msg, sizeof msg, "ζ 闭式交叉互校: ζ(1-%d) = -B_%d/%d", static_cast<int>(n),
                          static_cast<int>(n), static_cast<int>(n));
            CheckExact(c, sign == 0, msg);
            XmRational_Release(z);
            XmRational_Release(b);
            XmRational_Release(neg);
            XmRational_Release(nnum);
            XmRational_Release(want);
        }
    }

    /* 与平凡字符的 L 闭式逐位相等（含 n = 1 ⇒ 都是 -1/2） */
    {
        XmDirichletChar triv = nullptr;
        CheckStatus(c, XmNumberTheory_CharNew(1u, kTrivial1, 1, &triv), XM_OK,
                    "ζ 交叉互校: 构造平凡字符");
        for (int32_t n = 1; n <= 12; ++n) {
            XmRational z = nullptr;
            XmRational l = nullptr;
            CheckStatus(c, XmNumberTheory_ZetaClosedForm(n, &z), XM_OK, "ζ 交叉互校: 计算成功");
            CheckStatus(c, XmNumberTheory_DirichletLClosedForm(triv, n, &l), XM_OK,
                        "ζ 交叉互校: L 闭式成功");
            int32_t sign = 0;
            CheckStatus(c, XmRational_Cmp(z, l, &sign), XM_OK, "ζ 交叉互校: 比较");
            char msg[200];
            std::snprintf(msg, sizeof msg, "ζ 与 L(1-n, χ₀) 逐位相等（n = %d）", static_cast<int>(n));
            CheckExact(c, sign == 0, msg);
            XmRational_Release(z);
            XmRational_Release(l);
        }
        XmNumberTheory_CharRelease(triv);
    }

    /* 失败路径：n = 0 ⇒ XM_DOMAIN（ζ(1) 是极点）；n < 0 ⇒ XM_BAD_PARAM；出参未变 */
    {
        const XmRational sentinel = MakeRatSentinel();
        XmRational out = sentinel;
        CheckStatus(c, XmNumberTheory_ZetaClosedForm(0, &out), XM_DOMAIN,
                    "锚点 30: ζ 闭式 n = 0 ⇒ XM_DOMAIN（ζ(1) 是极点）");
        CheckExact(c, Unchanged(out, sentinel), "ζ 闭式失败时出参逐字节未变（n = 0）");
    }
    {
        const XmRational sentinel = MakeRatSentinel();
        XmRational out = sentinel;
        CheckStatus(c, XmNumberTheory_ZetaClosedForm(-1, &out), XM_BAD_PARAM,
                    "ζ 闭式 n < 0 ⇒ XM_BAD_PARAM");
        CheckExact(c, Unchanged(out, sentinel), "ζ 闭式失败时出参逐字节未变（n < 0）");
    }
    {
        CheckStatus(c, XmNumberTheory_ZetaClosedForm(2, nullptr), XM_BAD_PARAM,
                    "ζ 闭式出参为空 ⇒ XM_BAD_PARAM");
    }
    /* 能力边界：下标超出 Bernoulli 的连续前缀 ⇒ XM_UNSUPPORTED */
    {
        int32_t max_index = 0;
        CheckStatus(c, XmNumberTheory_BernoulliMaxIndex(&max_index), XM_OK,
                    "能力边界: 读 Bernoulli 上界");
        const XmRational sentinel = MakeRatSentinel();
        XmRational out = sentinel;
        CheckStatus(c, XmNumberTheory_ZetaClosedForm(max_index + 1, &out), XM_UNSUPPORTED,
                    "能力边界: ζ 闭式下标超上界 ⇒ XM_UNSUPPORTED");
        CheckExact(c, Unchanged(out, sentinel),
                   "能力边界: ζ 闭式失败时出参逐字节未变（下标超上界）");
    }
}

/// ⑥ 精确幂级数部分和（锚点 32 的一半）
void SectionSumInversePower(xmt::Case& c)
{
    /* ⑥.1 随机区间 × s ∈ {0,1,2,3}：与「逐项精确求和」参照逐位相等 */
    struct Scase {
        int32_t s;
        int64_t hi;   /* 区间上界（保证 lcm(n^s) 装得进 int64 ⇒ 参照也可算） */
    };
    const Scase cases[] = {
        {0, 1000}, {1, 40}, {2, 20}, {3, 16},
    };
    const size_t ncases = sizeof(cases) / sizeof(cases[0]);
    for (size_t ci = 0; ci < ncases; ++ci) {
        const Scase& sc = cases[ci];
        const uint64_t seed = 0x51ED0000ULL;
        uint64_t rng = seed + static_cast<uint64_t>(ci);
        for (int32_t i = 0; i < 250; ++i) {
            const int64_t n0 = RefNextRange(&rng, 1, sc.hi);
            const int64_t n1 = RefNextRange(&rng, n0, sc.hi);
            XmRational got = nullptr;
            CheckStatus(c, XmNumberTheory_SumInversePower(sc.s, n0, n1, &got), XM_OK,
                        "部分和段: 计算成功");
            int64_t want_num = 0;
            int64_t want_den = 1;
            RefSumInversePower(sc.s, n0, n1, &want_num, &want_den);
            char msg[240];
            std::snprintf(msg, sizeof msg,
                          "锚点 32: Σ_{n=%lld}^{%lld} n^{-%d} = %lld/%lld（判据：逐项精确求和参照）",
                          static_cast<long long>(n0), static_cast<long long>(n1),
                          static_cast<int>(sc.s), static_cast<long long>(want_num),
                          static_cast<long long>(want_den));
            CheckExact(c, RatEqInts(got, want_num, want_den), msg);
            XmRational_Release(got);
        }
    }

    /* ⑥.2 s = 0 ⇒ 结果是项数（精确整数） */
    {
        XmRational got = nullptr;
        CheckStatus(c, XmNumberTheory_SumInversePower(0, 3, 10, &got), XM_OK, "s = 0: 计算成功");
        CheckExact(c, RatEqInts(got, 8, 1), "s = 0: Σ_{n=3}^{10} 1 = 8（精确整数）");
        XmRational_Release(got);
    }

    /* ⑥.3 空区间 ⇒ 0 */
    {
        XmRational got = nullptr;
        CheckStatus(c, XmNumberTheory_SumInversePower(1, 10, 3, &got), XM_OK, "空区间: 计算成功");
        CheckExact(c, RatEqInts(got, 0, 1), "空区间: Σ_{n=10}^{3} = 0");
        XmRational_Release(got);
    }

    /* ⑥.4 区间含 n ≤ 0 ⇒ XM_DOMAIN；出参未变 */
    {
        const XmRational sentinel = MakeRatSentinel();
        XmRational out = sentinel;
        CheckStatus(c, XmNumberTheory_SumInversePower(1, 0, 5, &out), XM_DOMAIN,
                    "区间含 0 ⇒ XM_DOMAIN");
        CheckExact(c, Unchanged(out, sentinel), "部分和失败时出参逐字节未变（含 0）");
    }
    {
        const XmRational sentinel = MakeRatSentinel();
        XmRational out = sentinel;
        CheckStatus(c, XmNumberTheory_SumInversePower(2, -3, 5, &out), XM_DOMAIN,
                    "区间含负数 ⇒ XM_DOMAIN");
        CheckExact(c, Unchanged(out, sentinel), "部分和失败时出参逐字节未变（含负数）");
    }

    /* ⑥.5 s < 0 ⇒ XM_BAD_PARAM；出参为空 ⇒ XM_BAD_PARAM；出参未变 */
    {
        const XmRational sentinel = MakeRatSentinel();
        XmRational out = sentinel;
        CheckStatus(c, XmNumberTheory_SumInversePower(-1, 1, 5, &out), XM_BAD_PARAM,
                    "s < 0 ⇒ XM_BAD_PARAM");
        CheckExact(c, Unchanged(out, sentinel), "部分和失败时出参逐字节未变（s < 0）");
    }
    {
        CheckStatus(c, XmNumberTheory_SumInversePower(1, 1, 5, nullptr), XM_BAD_PARAM,
                    "部分和出参为空 ⇒ XM_BAD_PARAM");
    }

    /* ⑥.6 能力边界：项数超上限 ⇒ XM_UNSUPPORTED；出参未变 */
    {
        const XmRational sentinel = MakeRatSentinel();
        XmRational out = sentinel;
        const int64_t n1 = static_cast<int64_t>(XM_NUMBERTHEORY_SUM_MAX_TERMS) + 1;
        CheckStatus(c, XmNumberTheory_SumInversePower(1, 1, n1, &out), XM_UNSUPPORTED,
                    "能力边界: 项数超上限 ⇒ XM_UNSUPPORTED");
        CheckExact(c, Unchanged(out, sentinel),
                   "能力边界: 部分和失败时出参逐字节未变（项数超上限）");
    }
}

/// ⑦ 分块边界（锚点 32 的另一半）
void SectionSumBlockBoundaries(xmt::Case& c)
{
    struct Bcase {
        int64_t terms;
        int64_t block;
    };
    const Bcase cases[] = {
        {10, 3}, {10, 5}, {10, 1}, {7, 7}, {1, 1}, {100, 7}, {0, 4}, {13, 4}, {5, 8}, {64, 16},
    };
    for (const Bcase& bc : cases) {
        const int64_t want_count = (bc.terms / bc.block) + (((bc.terms % bc.block) != 0) ? 1 : 0);
        int64_t buf[64];
        for (int32_t i = 0; i < 64; ++i) {
            buf[i] = static_cast<int64_t>(kSentinelBits);
        }
        int32_t count = 0;
        CheckStatus(c, XmNumberTheory_SumBlockBoundaries(bc.terms, bc.block, buf, 64, &count), XM_OK,
                    "分块段: 计算成功");
        char msg[220];
        std::snprintf(msg, sizeof msg, "分块边界: 需求数 = %lld（判据：ceil(terms/block)）",
                      static_cast<long long>(want_count));
        CheckExact(c, static_cast<int64_t>(count) == want_count, msg);

        /* 无缝、无重叠、末块可短 */
        int64_t prev = 0;
        bool seamless = true;
        for (int32_t i = 0; i < count; ++i) {
            const int64_t width = buf[i] - prev;
            if ((width <= 0) || (width > bc.block)) {
                seamless = false;
            }
            prev = buf[i];
        }
        CheckExact(c, seamless, "分块边界: 每块宽度 ∈ (0, block]（无缝、无重叠）");
        const int64_t last = (count > 0) ? buf[count - 1] : 0;
        CheckExact(c, last == bc.terms, "分块边界: 末块右端点 = terms（末块可短）");
        if (count > 0) {
            const int64_t prev_edge = (count >= 2) ? buf[count - 2] : 0;
            const int64_t want_last = (bc.terms % bc.block == 0) ? bc.block : (bc.terms % bc.block);
            CheckExact(c, (buf[count - 1] - prev_edge) == want_last,
                       "分块边界: 末块长度 = terms mod block（可短）");
        }
    }

    /* 查询模式：cap == 0 ⇒ 只回需求数；out 不动 */
    {
        int64_t buf[4] = {11, 22, 33, 44};
        const int64_t snapshot[4] = {11, 22, 33, 44};
        int32_t count = 0;
        CheckStatus(c, XmNumberTheory_SumBlockBoundaries(10, 3, buf, 0, &count), XM_OK,
                    "分块段: 查询模式成功");
        CheckExact(c, count == 4, "分块段: 查询模式返回需求数 4");
        CheckExact(c, memcmp(buf, snapshot, sizeof snapshot) == 0, "分块段: 查询模式不写 out");
    }

    /* 容量不足 ⇒ XM_OVERFLOW：只写需求数，out 一个都不写 */
    {
        int64_t buf[4];
        for (int32_t i = 0; i < 4; ++i) {
            buf[i] = static_cast<int64_t>(kSentinelBits);
        }
        const int64_t snapshot[4] = {static_cast<int64_t>(kSentinelBits),
                                     static_cast<int64_t>(kSentinelBits),
                                     static_cast<int64_t>(kSentinelBits),
                                     static_cast<int64_t>(kSentinelBits)};
        int32_t count = 0;
        CheckStatus(c, XmNumberTheory_SumBlockBoundaries(10, 3, buf, 2, &count), XM_OVERFLOW,
                    "分块段: 容量不足 ⇒ XM_OVERFLOW");
        CheckExact(c, count == 4, "分块段: XM_OVERFLOW 时写需求数");
        CheckExact(c, memcmp(buf, snapshot, sizeof snapshot) == 0,
                   "分块段: XM_OVERFLOW 时 out 一个都不写");
    }

    /* 失败路径：block ≤ 0 / terms < 0 / count 为空 / cap > 0 而 out 为空 ⇒ XM_BAD_PARAM */
    {
        int64_t buf[4] = {0, 0, 0, 0};
        const int32_t sentinel = static_cast<int32_t>(0xA5A5A5A5u);
        int32_t count = sentinel;
        CheckStatus(c, XmNumberTheory_SumBlockBoundaries(10, 0, buf, 4, &count), XM_BAD_PARAM,
                    "分块段: block = 0 ⇒ XM_BAD_PARAM");
        CheckExact(c, Unchanged(count, sentinel), "分块段: 失败时 count 逐字节未变（block = 0）");
    }
    {
        int64_t buf[4] = {0, 0, 0, 0};
        int32_t count = 0;
        CheckStatus(c, XmNumberTheory_SumBlockBoundaries(10, -2, buf, 4, &count), XM_BAD_PARAM,
                    "分块段: block < 0 ⇒ XM_BAD_PARAM");
    }
    {
        int64_t buf[4] = {0, 0, 0, 0};
        int32_t count = 0;
        CheckStatus(c, XmNumberTheory_SumBlockBoundaries(-1, 3, buf, 4, &count), XM_BAD_PARAM,
                    "分块段: terms < 0 ⇒ XM_BAD_PARAM");
    }
    {
        int64_t buf[4] = {0, 0, 0, 0};
        CheckStatus(c, XmNumberTheory_SumBlockBoundaries(10, 3, buf, 4, nullptr), XM_BAD_PARAM,
                    "分块段: count 为空 ⇒ XM_BAD_PARAM");
    }
    {
        CheckStatus(c, XmNumberTheory_SumBlockBoundaries(10, 3, nullptr, 4, nullptr), XM_BAD_PARAM,
                    "分块段: count 与 out 均为空 ⇒ XM_BAD_PARAM");
    }
}

/// ⑧ Euler–Maclaurin 修正项（锚点 32 的第三半）
void SectionEulerMaclaurin(xmt::Case& c)
{
    /* ⑧.1 与公共 Bernoulli 入口逐位相同（B_2, B_4, …, B_{2k}） */
    for (int32_t order = 1; order <= 8; ++order) {
        XmRational buf[16];
        for (int32_t i = 0; i < 16; ++i) {
            buf[i] = MakeRatSentinel();
        }
        CheckStatus(c, XmNumberTheory_EulerMaclaurinTerms(order, buf), XM_OK,
                    "Euler–Maclaurin 段: 计算成功");
        for (int32_t j = 1; j <= order; ++j) {
            XmRational b = nullptr;
            CheckStatus(c, XmNumberTheory_BernoulliNum(2 * j, &b), XM_OK,
                        "Euler–Maclaurin 段: Bernoulli 成功");
            int32_t sign = 0;
            CheckStatus(c, XmRational_Cmp(buf[j - 1], b, &sign), XM_OK,
                        "Euler–Maclaurin 段: 比较");
            char msg[200];
            std::snprintf(msg, sizeof msg, "锚点 32: Euler–Maclaurin 第 %d 项 = B_%d（逐位相同）",
                          static_cast<int>(j), static_cast<int>(2 * j));
            CheckExact(c, sign == 0, msg);
            XmRational_Release(b);
        }
        for (int32_t j = 0; j < order; ++j) {
            XmRational_Release(buf[j]);
        }
    }

    /* ⑧.2 order = 0 ⇒ XM_OK 且不写任何出参 */
    {
        const XmRational sentinel = MakeRatSentinel();
        XmRational buf[2] = {sentinel, sentinel};
        CheckStatus(c, XmNumberTheory_EulerMaclaurinTerms(0, buf), XM_OK,
                    "Euler–Maclaurin 段: order = 0 ⇒ XM_OK");
        CheckExact(c, Unchanged(buf[0], sentinel) && Unchanged(buf[1], sentinel),
                   "Euler–Maclaurin 段: order = 0 时不写任何出参");
    }

    /* ⑧.3 失败路径：order < 0 / out 为空 ⇒ XM_BAD_PARAM；超上界 ⇒ XM_UNSUPPORTED */
    {
        const XmRational sentinel = MakeRatSentinel();
        XmRational buf[4] = {sentinel, sentinel, sentinel, sentinel};
        CheckStatus(c, XmNumberTheory_EulerMaclaurinTerms(-1, buf), XM_BAD_PARAM,
                    "Euler–Maclaurin 段: order < 0 ⇒ XM_BAD_PARAM");
        CheckExact(c, Unchanged(buf[0], sentinel) && Unchanged(buf[1], sentinel) &&
                             Unchanged(buf[2], sentinel) && Unchanged(buf[3], sentinel),
                   "Euler–Maclaurin 段: 失败时出参逐字节未变（order < 0）");
    }
    {
        CheckStatus(c, XmNumberTheory_EulerMaclaurinTerms(2, nullptr), XM_BAD_PARAM,
                    "Euler–Maclaurin 段: out 为空 ⇒ XM_BAD_PARAM");
    }
    {
        XmRational buf[64];
        for (int32_t i = 0; i < 64; ++i) {
            buf[i] = MakeRatSentinel();
        }
        const XmRational sentinel = MakeRatSentinel();
        CheckStatus(c, XmNumberTheory_EulerMaclaurinTerms(64, buf), XM_UNSUPPORTED,
                    "Euler–Maclaurin 段: 超出上界 ⇒ XM_UNSUPPORTED");
        bool unchanged = true;
        for (int32_t i = 0; i < 64; ++i) {
            if (!Unchanged(buf[i], sentinel)) {
                unchanged = false;
            }
        }
        CheckExact(c, unchanged, "Euler–Maclaurin 段: 失败时出参逐字节未变（超上界）");
    }
}

/// ⑨ 确定性：同一输入重复调用 ⇒ 输出逐字节相同
void SectionDeterminism(xmt::Case& c)
{
    /* ⑨.1 广义 Bernoulli 数：重复 10 次 ⇒ 分子分母逐位相同 */
    {
        XmDirichletChar chi = nullptr;
        CheckStatus(c, XmNumberTheory_CharNew(5u, kQuad5, 5, &chi), XM_OK, "确定性段: 构造字符");
        int64_t first_num = 0;
        int64_t first_den = 0;
        bool first = true;
        bool same = true;
        for (int32_t i = 0; i < 10; ++i) {
            XmRational b = nullptr;
            CheckStatus(c, XmNumberTheory_GeneralizedBernoulli(4, chi, &b), XM_OK,
                        "确定性段: 计算成功");
            XmBigInt bn = nullptr;
            XmBigInt bd = nullptr;
            CheckStatus(c, XmRational_NumDen(b, &bn, &bd), XM_OK, "确定性段: 取分子分母");
            int64_t n64 = 0;
            int64_t d64 = 0;
            CheckStatus(c, XmBigInt_ToI64(bn, &n64), XM_OK, "确定性段: 分子转 i64");
            CheckStatus(c, XmBigInt_ToI64(bd, &d64), XM_OK, "确定性段: 分母转 i64");
            if (first) {
                first_num = n64;
                first_den = d64;
                first = false;
            } else if ((n64 != first_num) || (d64 != first_den)) {
                same = false;
            }
            XmBigInt_Release(bn);
            XmBigInt_Release(bd);
            XmRational_Release(b);
        }
        CheckExact(c, same, "确定性: 广义 Bernoulli 数重复 10 次逐位相同");
        XmNumberTheory_CharRelease(chi);
    }

    /* ⑨.2 卷积表：重复 10 次 ⇒ 整表逐字节相同 */
    {
        XmDirichletChar q5 = nullptr;
        CheckStatus(c, XmNumberTheory_CharNew(5u, kQuad5, 5, &q5), XM_OK, "确定性段: 构造字符");
        int32_t first[5] = {0, 0, 0, 0, 0};
        bool firstFlag = true;
        bool same = true;
        for (int32_t i = 0; i < 10; ++i) {
            XmDirichletChar res = nullptr;
            CheckStatus(c, XmNumberTheory_CharConvolve(q5, q5, &res), XM_OK, "确定性段: 卷积成功");
            int32_t cur[5] = {0, 0, 0, 0, 0};
            for (int32_t k = 0; k < 5; ++k) {
                CheckStatus(c, XmNumberTheory_CharValue(res, k + 1, &cur[k]), XM_OK,
                            "确定性段: 取值成功");
            }
            if (firstFlag) {
                memcpy(first, cur, sizeof first);
                firstFlag = false;
            } else if (memcmp(first, cur, sizeof first) != 0) {
                same = false;
            }
            XmNumberTheory_CharRelease(res);
        }
        CheckExact(c, same, "确定性: 卷积表重复 10 次逐字节相同");
        XmNumberTheory_CharRelease(q5);
    }

    /* ⑨.3 分块边界：重复 10 次 ⇒ 数组逐字节相同 */
    {
        int64_t first[16];
        bool firstFlag = true;
        bool same = true;
        for (int32_t i = 0; i < 10; ++i) {
            int64_t buf[16];
            for (int32_t k = 0; k < 16; ++k) {
                buf[k] = static_cast<int64_t>(kSentinelBits);
            }
            int32_t count = 0;
            CheckStatus(c, XmNumberTheory_SumBlockBoundaries(100, 7, buf, 16, &count), XM_OK,
                        "确定性段: 分块成功");
            if (firstFlag) {
                memcpy(first, buf, sizeof first);
                firstFlag = false;
            } else if (memcmp(first, buf, sizeof first) != 0) {
                same = false;
            }
        }
        CheckExact(c, same, "确定性: 分块边界重复 10 次逐字节相同");
    }
}

} /* namespace */

extern "C" int XmTest_NumberTheoryNumTheory_Run(void)
{
    xmt::Case c;
    SectionCharNew(c);
    SectionCharValue(c);
    SectionCharConvolve(c);
    SectionGeneralizedBernoulli(c);
    SectionZetaClosedForm(c);
    SectionSumInversePower(c);
    SectionSumBlockBoundaries(c);
    SectionEulerMaclaurin(c);
    SectionDeterminism(c);
    return c.Report("NumberTheoryNumTheory");
}
