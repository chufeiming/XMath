/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestArithProperties.cpp
 *  模块:   tests/Unit/Arith（性质与边界）
 *  职责:   L0-Arith 的性质测试：约分不变量、分母恒正、代数律、溢出边界、
 *          溢出检测三档一致性，以及"判据本身有效"的自检反例
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **性质测试用确定性伪随机源**：同一组种子必须给出同一组用例，否则回归失败
 *      无法复现。故不用 <random> 的实现相关引擎，改用显式的 xorshift64（位级
 *      可复现，03 篇 §6）。
 *
 *      **代数律是精确类型的"精确性"证据**：整数与有理数的加乘满足交换律、结合律、
 *      分配律——这在浮点上不成立（结合律与分配律会因舍入而破）。故这些性质是
 *      "本层确实是精确值语义"的可判定证据，而不是走过场的断言。
 *
 *      **"判据本身有效"必须被验证**：一条恒真的断言看起来是绿的。故本文件用
 *      独立台账跑一条**故意失败**的断言，再断言该台账确实记了失败——把"断言
 *      有效"这件事本身变成被断言的对象（自检反例）。
 *
 *      **溢出检测的三档必须给出相同判定**（04 篇 §6 锚点 5）：本文件对同一批
 *      操作数分别走标准函数档、编译器内建档与纯 64 位恒等式档，比对"是否溢出"。
 *      任一档的判定漂移，都会被这条断言抓住。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Arith 公共头、Arith 内部头
 *  导出:   XmTest_ArithProperties_Run
 *  不变量: 本套件全绿 ⇒ 约分/分母不变量成立、代数律成立、溢出边界判定正确、
 *          三档溢出判定一致
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O201/O202/O203：L0-Arith 性质与边界断言）
 *      2026-10-22  rev2  补多字有理数的约分不变量与构造入口的输入上界断言
 *                    （台账 A-049 的连带面）
 *============================================================================*/

#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Fixed.h"
#include "XMath/Arith/Rational.h"

#include <cstddef>
#include <cstdint>
#include <string>

#include "Framework/Assert.h"
#include "Framework/Case.h"

#include "Arith/Internal/CheckedInt.hpp"

namespace {

/// xorshift64：确定性伪随机源（位级可复现，03 篇 §6）
uint64_t NextU64(uint64_t& state)
{
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return state;
}

/// 取一个幅度受限的 int64（避免性质测试本身先溢出）
int64_t NextSmall(uint64_t& state)
{
    const uint64_t r = NextU64(state);
    const int64_t v = static_cast<int64_t>(r & 0xFFFFFFFFFFULL); /* 40 位 */
    return ((r & 0x10000000000ULL) != 0ULL) ? -v : v;
}

/// 取一个幅度**受本构型能力边界约束**的 int64（bits 位）
/// 为什么要有界：能力边界虽已上移到 65536 位（台账 A-049），但本文件判的是
/// **64 位范围内的代数律**，且要与 int64 参考值逐位对照 ⇒ 取值仍限制在 64 位内
/// （整数性质用 18 位、有理数用 12 位：乘积与通分中间量都留在 64 位内）。
/// ⚠ 若性质测试自己先越过能力边界，失败原因就是"超能力"而不是"性质被违反"
/// ——那样的红是噪声。
int64_t NextBounded(uint64_t& state, int32_t bits)
{
    const uint64_t mask = (1ULL << bits) - 1ULL;
    const uint64_t r = NextU64(state);
    const int64_t v = static_cast<int64_t>(r & mask);
    return ((r & (1ULL << bits)) != 0ULL) ? -v : v;
}

/// 64 位整数的最大公约数（测试侧独立实现：不复用被测代码）
int64_t GcdI64(int64_t a, int64_t b)
{
    uint64_t ua = (a < 0) ? (~static_cast<uint64_t>(a) + 1ULL) : static_cast<uint64_t>(a);
    uint64_t ub = (b < 0) ? (~static_cast<uint64_t>(b) + 1ULL) : static_cast<uint64_t>(b);
    while (ub != 0ULL) {
        const uint64_t t = ua % ub;
        ua = ub;
        ub = t;
    }
    return static_cast<int64_t>(ua);
}

/// 两个整数是否相等（精确比较）
bool BigIntEqual(const XmBigInt a, const XmBigInt b)
{
    int32_t sign = 0;
    if (!XM_SUCCEEDED(XmBigInt_Cmp(a, b, &sign))) {
        return false;
    }
    return sign == 0;
}

/// 两个有理数是否相等（精确比较）
bool RationalEqual(const XmRational a, const XmRational b)
{
    int32_t sign = 0;
    if (!XM_SUCCEEDED(XmRational_Cmp(a, b, &sign))) {
        return false;
    }
    return sign == 0;
}

/// 取整数的 int64 值（失败时返回 0）
int64_t BigIntValue(const XmBigInt v)
{
    int64_t out = 0;
    if (!XM_SUCCEEDED(XmBigInt_ToI64(v, &out))) {
        return 0;
    }
    return out;
}

/// 取有理数的分子（失败时返回 0）
int64_t RationalNum(const XmRational v)
{
    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    if (!XM_SUCCEEDED(XmRational_NumDen(v, &num, &den))) {
        return 0;
    }
    int64_t out = BigIntValue(num);
    XmBigInt_Release(den);
    XmBigInt_Release(num);
    return out;
}

/// 取有理数的分母（失败时返回 0）
int64_t RationalDen(const XmRational v)
{
    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    if (!XM_SUCCEEDED(XmRational_NumDen(v, &num, &den))) {
        return 0;
    }
    int64_t out = BigIntValue(den);
    XmBigInt_Release(den);
    XmBigInt_Release(num);
    return out;
}

} /* namespace */

int XmTest_ArithProperties_Run(void)
{
    xmt::Case c;
    uint64_t state = 0x9E3779B97F4A7C15ULL;

    /* ══ 1. 有理数的约分不变量与分母恒正（04 篇 §6 锚点 7）══════════════════ */
    int32_t reduceViolations = 0;
    int32_t signViolations = 0;
    for (int32_t i = 0; i < 1000; ++i) {
        const int64_t num = NextBounded(state, 31);
        int64_t den = NextBounded(state, 31);
        if (den == 0) {
            den = 1;
        }
        XmRational r = nullptr;
        if (!XM_SUCCEEDED(XmRational_FromInts(num, den, &r))) {
            ++reduceViolations;
            continue;
        }
        const int64_t rn = RationalNum(r);
        const int64_t rd = RationalDen(r);
        if ((rd <= 0) || (GcdI64(rn, rd) != 1)) {
            ++reduceViolations;
        }
        if ((rd < 0) || ((rn < 0) && (rd < 0))) {
            ++signViolations;
        }
        XmRational_Release(r);
    }
    c.Check(reduceViolations == 0, "1000 组随机有理数全部满足 gcd(|分子|,分母)==1 且 分母>0");
    c.Check(signViolations == 0, "1000 组随机有理数的分母恒正（符号不外泄）");

    /* ══ 2. 整数与有理数的代数律（精确性的可判定证据）═══════════════════════ */
    int32_t commViolations = 0;
    int32_t assocViolations = 0;
    int32_t distViolations = 0;
    for (int32_t i = 0; i < 200; ++i) {
        const int64_t va = NextBounded(state, 18);
        const int64_t vb = NextBounded(state, 18);
        const int64_t vc = NextBounded(state, 18);
        XmBigInt a = nullptr;
        XmBigInt b = nullptr;
        XmBigInt c3 = nullptr;
        XmBigInt sum1 = nullptr;
        XmBigInt sum2 = nullptr;
        XmBigInt sum3 = nullptr;
        XmBigInt sum4 = nullptr;
        XmBigInt prod1 = nullptr;
        XmBigInt prod2 = nullptr;
        XmBigInt prod3 = nullptr;
        XmBigInt prod4 = nullptr;
        XmBigInt total = nullptr;
        XmBigInt_FromI64(va, &a);
        XmBigInt_FromI64(vb, &b);
        XmBigInt_FromI64(vc, &c3);
        /* 交换律：a+b == b+a（两个输出句柄各自新建，不可复用已持有值的句柄） */
        XmBigInt_Add(a, b, &sum1);
        XmBigInt_Add(b, a, &sum2);
        if (!BigIntEqual(sum1, sum2)) {
            ++commViolations;
        }
        /* 结合律：(a+b)+c == a+(b+c) */
        XmBigInt_Add(sum1, c3, &sum3);
        XmBigInt_Add(b, c3, &sum4);
        XmBigInt_Add(a, sum4, &prod1);
        if (!BigIntEqual(sum3, prod1)) {
            ++assocViolations;
        }
        /* 分配律：a*(b+c) == a*b + a*c */
        XmBigInt_Mul(a, sum4, &prod2);
        XmBigInt_Mul(a, b, &prod3);
        XmBigInt_Mul(a, c3, &prod4);
        XmBigInt_Add(prod3, prod4, &total);
        if (!BigIntEqual(prod2, total)) {
            ++distViolations;
        }
        XmBigInt_Release(total);
        XmBigInt_Release(prod4);
        XmBigInt_Release(prod3);
        XmBigInt_Release(prod2);
        XmBigInt_Release(prod1);
        XmBigInt_Release(sum4);
        XmBigInt_Release(sum3);
        XmBigInt_Release(sum2);
        XmBigInt_Release(sum1);
        XmBigInt_Release(c3);
        XmBigInt_Release(b);
        XmBigInt_Release(a);
    }
    c.Check(commViolations == 0, "整数加法交换律成立（200 组）");
    c.Check(assocViolations == 0, "整数加法结合律成立（200 组）");
    c.Check(distViolations == 0, "整数乘法分配律成立（200 组）");

    int32_t rComm = 0;
    int32_t rAssoc = 0;
    int32_t rDist = 0;
    for (int32_t i = 0; i < 200; ++i) {
        const int64_t na = NextBounded(state, 12);
        const int64_t da = NextBounded(state, 12);
        const int64_t nb = NextBounded(state, 12);
        const int64_t db = NextBounded(state, 12);
        const int64_t nc = NextBounded(state, 12);
        const int64_t dc = NextBounded(state, 12);
        XmRational ra = nullptr;
        XmRational rb = nullptr;
        XmRational rc = nullptr;
        XmRational sum1 = nullptr;
        XmRational sum2 = nullptr;
        XmRational sum3 = nullptr;
        XmRational sum4 = nullptr;
        XmRational prod1 = nullptr;
        XmRational prod2 = nullptr;
        XmRational prod3 = nullptr;
        XmRational prod4 = nullptr;
        XmRational total = nullptr;
        XmRational_FromInts(na, (da == 0) ? 1 : da, &ra);
        XmRational_FromInts(nb, (db == 0) ? 1 : db, &rb);
        XmRational_FromInts(nc, (dc == 0) ? 1 : dc, &rc);
        XmRational_Add(ra, rb, &sum1);
        XmRational_Add(rb, ra, &sum2);
        if (!RationalEqual(sum1, sum2)) {
            ++rComm;
        }
        XmRational_Add(sum1, rc, &sum3);
        XmRational_Add(rb, rc, &sum4);
        XmRational_Add(ra, sum4, &prod1);
        if (!RationalEqual(sum3, prod1)) {
            ++rAssoc;
        }
        XmRational_Mul(ra, sum4, &prod2);
        XmRational_Mul(ra, rb, &prod3);
        XmRational_Mul(ra, rc, &prod4);
        XmRational_Add(prod3, prod4, &total);
        if (!RationalEqual(prod2, total)) {
            ++rDist;
        }
        XmRational_Release(total);
        XmRational_Release(prod4);
        XmRational_Release(prod3);
        XmRational_Release(prod2);
        XmRational_Release(prod1);
        XmRational_Release(sum4);
        XmRational_Release(sum3);
        XmRational_Release(sum2);
        XmRational_Release(sum1);
        XmRational_Release(rc);
        XmRational_Release(rb);
        XmRational_Release(ra);
    }
    c.Check(rComm == 0, "有理数加法交换律成立（200 组）");
    c.Check(rAssoc == 0, "有理数加法结合律成立（200 组）");
    c.Check(rDist == 0, "有理数乘法分配律成立（200 组）");

    /* ══ 3. 整数结果与 int64 参考值逐位一致（降级稳定，04 篇 §6 锚点 15）═════ */
    int32_t refViolations = 0;
    int32_t roundTripViolations = 0;
    for (int32_t i = 0; i < 500; ++i) {
        const int64_t va = NextBounded(state, 18);
        const int64_t vb = NextBounded(state, 18);
        XmBigInt a = nullptr;
        XmBigInt b = nullptr;
        XmBigInt sum = nullptr;
        XmBigInt prod = nullptr;
        XmBigInt_FromI64(va, &a);
        XmBigInt_FromI64(vb, &b);
        XmBigInt_Add(a, b, &sum);
        XmBigInt_Mul(a, b, &prod);
        if (BigIntValue(sum) != (va + vb)) {
            ++refViolations;
        }
        if (BigIntValue(prod) != (va * vb)) {
            ++refViolations;
        }
        /* 文本往返：十进制串 → 整数 → 同一串（两段式契约，04 篇 §6 锚点 19） */
        size_t len = 0u;
        if (XM_SUCCEEDED(XmBigInt_ToStr(a, nullptr, 0u, &len)) && (len < 32u)) {
            char text[32];
            size_t got = 0u;
            XmBigInt_ToStr(a, text, len, &got);
            text[len] = '\0';
            XmBigInt back = nullptr;
            if (!XM_SUCCEEDED(XmBigInt_FromStr(text, 10, &back)) || !BigIntEqual(a, back)) {
                ++roundTripViolations;
            }
            XmBigInt_Release(back);
        }
        XmBigInt_Release(prod);
        XmBigInt_Release(sum);
        XmBigInt_Release(b);
        XmBigInt_Release(a);
    }
    c.Check(refViolations == 0, "整数加乘结果与 int64 参考值逐位一致（500 组）");
    c.Check(roundTripViolations == 0, "整数十进制串往返一致（500 组）");

    /* 两段式的两趟结果必须**逐字节相同**（04 篇 §6 锚点 19） */
    int32_t twoPhaseViolations = 0;
    for (int32_t i = 0; i < 64; ++i) {
        const int64_t v = NextBounded(state, 31);
        XmBigInt a = nullptr;
        XmBigInt_FromI64(v, &a);
        size_t need = 0u;
        if (!XM_SUCCEEDED(XmBigInt_ToStr(a, nullptr, 0u, &need)) || (need >= 64u)) {
            ++twoPhaseViolations;
            XmBigInt_Release(a);
            continue;
        }
        char first[64];
        char second[64];
        size_t len1 = 0u;
        size_t len2 = 0u;
        XmBigInt_ToStr(a, first, need, &len1);
        XmBigInt_ToStr(a, second, 64u, &len2);
        if ((len1 != len2) || (len1 != need)) {
            ++twoPhaseViolations;
        } else {
            for (size_t k = 0u; k < len1; ++k) {
                if (first[k] != second[k]) {
                    ++twoPhaseViolations;
                    break;
                }
            }
        }
        XmBigInt_Release(a);
    }
    c.Check(twoPhaseViolations == 0, "两段式两趟结果逐字节相同（64 组）");

    /* ══ 4. 溢出边界（INT64_MAX 附近，04 篇 §6 锚点 1..4）════════════════════ */
    int64_t out = 0;
    c.Status(XmArith_AddI64(INT64_MAX, 0, &out), XM_OK, "AddI64 边界内成功");
    c.Check(out == INT64_MAX, "AddI64 边界内结果正确");
    c.Status(XmArith_AddI64(INT64_MAX, -1, &out), XM_OK, "AddI64 负向边界内成功");
    c.Check(out == INT64_MAX - 1, "AddI64 负向边界内结果正确");
    c.Status(XmArith_SubI64(INT64_MIN, 0, &out), XM_OK, "SubI64 边界内成功");
    c.Check(out == INT64_MIN, "SubI64 边界内结果正确");
    c.Status(XmArith_SubI64(INT64_MIN, -1, &out), XM_OK, "SubI64 极值内成功");
    c.Check(out == (INT64_MIN + 1), "SubI64 极值内结果正确（INT64_MIN - (-1) = INT64_MIN+1）");
    c.Status(XmArith_MulI64(INT64_MAX, 1, &out), XM_OK, "MulI64 边界内成功");
    c.Check(out == INT64_MAX, "MulI64 边界内结果正确");
    c.Status(XmArith_MulI64(INT64_MIN, 1, &out), XM_OK, "MulI64 负向边界内成功");
    c.Check(out == INT64_MIN, "MulI64 负向边界内结果正确");
    c.Status(XmArith_MulI64(0, INT64_MIN, &out), XM_OK, "MulI64 零乘极值成功");
    c.Check(out == 0, "MulI64 零乘极值结果正确");
    c.Status(XmArith_DivI64(INT64_MAX, 1, &out), XM_OK, "DivI64 边界内成功");
    c.Check(out == INT64_MAX, "DivI64 边界内结果正确");

    /* ══ 5. 溢出检测三档判定一致（04 篇 §6 锚点 5，10000 组）═════════════════ */
    int32_t tierMismatch = 0;
    int32_t tierMismatchSamples = 0;
    const int64_t kEdge[] = {0,
                             1,
                             -1,
                             INT64_MAX,
                             INT64_MIN,
                             INT64_MAX - 1,
                             INT64_MIN + 1,
                             3037000499LL,
                             -3037000499LL,
                             4294967296LL,
                             -4294967296LL};
    const int32_t kEdgeCount = static_cast<int32_t>(sizeof(kEdge) / sizeof(kEdge[0]));
    for (int32_t i = 0; i < 10000; ++i) {
        int64_t a = NextU64(state) == 0ULL ? 0 : NextSmall(state);
        int64_t b = NextU64(state) == 0ULL ? 0 : NextSmall(state);
        if ((i % 3) == 0) { /* 三分之一用边界值覆盖极值附近 */
            a = kEdge[i % kEdgeCount];
            b = kEdge[(i * 7) % kEdgeCount];
        }
        const bool sAdd = xm::arith::XmI_AddOverflowStd(a, b, nullptr);
        const bool bAdd = xm::arith::XmI_AddOverflowBuiltin(a, b, nullptr);
        const bool mAdd = xm::arith::XmI_AddOverflowManual(a, b, nullptr);
        const bool sSub = xm::arith::XmI_SubOverflowStd(a, b, nullptr);
        const bool bSub = xm::arith::XmI_SubOverflowBuiltin(a, b, nullptr);
        const bool mSub = xm::arith::XmI_SubOverflowManual(a, b, nullptr);
        const bool sMul = xm::arith::XmI_MulOverflowStd(a, b, nullptr);
        const bool bMul = xm::arith::XmI_MulOverflowBuiltin(a, b, nullptr);
        const bool mMul = xm::arith::XmI_MulOverflowManual(a, b, nullptr);
        if ((sAdd != bAdd) || (bAdd != mAdd) || (sSub != bSub) || (bSub != mSub) ||
            (sMul != bMul) || (bMul != mMul)) {
            ++tierMismatch;
            if (tierMismatchSamples < 3) {
                ++tierMismatchSamples;
            }
        }
    }
    c.Check(tierMismatch == 0, "三档溢出检测对 10000 组操作数给出相同判定");

    /* ══ 6. 自检反例：确认判据本身有效（不是恒真的橡皮章）══════════════════ */
    xmt::Tracker probe;
    probe.quiet = true;
    probe.Check(false, "自检反例：这条断言故意失败");
    c.Check(probe.failed == 1, "自检：判据能识别失败（探针台账 failed=1）");
    c.Check(probe.asserts == 1, "自检：判据对断言计数正确（探针台账 asserts=1）");
    /* 溢出判定同样要"非恒真"：INT64_MAX+1 的回绕值与正确值不同 */
    c.Check(xm::arith::XmI_AddOverflowManual(INT64_MAX, 1, nullptr), "自检：INT64_MAX+1 必判溢出");
    c.Check(xm::arith::XmI_MulOverflowManual(INT64_MIN, -1, nullptr), "自检：INT64_MIN*-1 必判溢出");
    const int64_t wrapped =
        static_cast<int64_t>(static_cast<uint64_t>(INT64_MAX) + 1ULL);
    c.Check(wrapped != INT64_MAX, "自检：回绕值与正确值不同（溢出判定非恒真）");

    /* ══ 7. 定标数的位宽不变与溢出可检测 ═══════════════════════════════════ */    XmFixed fx = nullptr;
    c.Status(XmFixed_FromI64(3, 4, &fx), XM_OK, "构造 3（4 位小数）的定标数");
    int64_t units = 0;
    c.Status(XmFixed_Units(fx, &units), XM_OK, "取定标数单位数");
    c.Check(units == 48, "3 × 2^4 = 48 单位");
    int64_t trunc = 0;
    c.Status(XmFixed_ToI64(fx, &trunc), XM_OK, "取定标数整数部分");
    c.Check(trunc == 3, "整数部分 = 3（4 位小数下该值恰为 3）");
    XmFixed fy = nullptr;
    c.Status(XmFixed_FromI64(-3, 4, &fy), XM_OK, "构造 -3（4 位小数）的定标数");
    c.Status(XmFixed_ToI64(fy, &trunc), XM_OK, "取负定标数整数部分");
    c.Check(trunc == -3, "负值的整数部分 = -3（向零截断）");
    /* 带小数部分的值：原始单位数构造 ⇒ 可表达 0.75 这类非整数值 */
    XmFixed frac = nullptr;
    c.Status(XmFixed_FromUnits(-3, 2, &frac), XM_OK, "构造 -3/4 的定标数");
    c.Status(XmFixed_Units(frac, &units), XM_OK, "取带小数部分的单位数");
    c.Check(units == -3, "-3/4 的原始单位数 = -3");
    c.Status(XmFixed_ToI64(frac, &trunc), XM_OK, "取 -3/4 的整数部分");
    c.Check(trunc == 0, "-3/4 的整数部分 = 0（向零截断）");
    int32_t fsign = 0;
    c.Status(XmFixed_Sign(frac, &fsign), XM_OK, "取 -3/4 的符号");
    c.Check(fsign == -1, "-3/4 的符号 = -1");
    /* 不同小数位的比较：必须按数学值精确比较（不引入舍入） */
    XmFixed one = nullptr;
    XmFixed quarter = nullptr;
    XmFixed threeQuarters = nullptr;
    int32_t fc = 0;
    int32_t ffrac = 0;
    c.Status(XmFixed_FromUnits(4, 2, &one), XM_OK, "构造 1.00（2 位小数）");
    c.Status(XmFixed_FromUnits(1, 2, &quarter), XM_OK, "构造 0.25（2 位小数）");
    c.Status(XmFixed_FromUnits(3, 2, &threeQuarters), XM_OK, "构造 0.75（2 位小数）");
    c.Status(XmFixed_Cmp(one, quarter, &fc), XM_OK, "比较 1.00 与 0.25");
    c.Check(fc == 1, "1.00 > 0.25");
    c.Status(XmFixed_Cmp(quarter, threeQuarters, &fc), XM_OK, "比较 0.25 与 0.75");
    c.Check(fc == -1, "0.25 < 0.75");
    XmFixed fsum = nullptr;
    c.Status(XmFixed_Add(quarter, threeQuarters, &fsum), XM_OK, "0.25 + 0.75");
    c.Status(XmFixed_Units(fsum, &units), XM_OK, "取和的单位数");
    c.Check(units == 4, "0.25 + 0.75 = 1.00 = 4 × 2^-2");
    c.Status(XmFixed_FracBits(fsum, &ffrac), XM_OK, "取和的小数位");
    c.Check(ffrac == 2, "和的小数位 = 2（与操作数相同）");
    XmFixed_Release(fsum);
    XmFixed_Release(threeQuarters);
    XmFixed_Release(quarter);
    XmFixed_Release(one);
    XmFixed_Release(frac);
    int32_t cmp = 0;
    c.Status(XmFixed_Cmp(fx, fy, &cmp), XM_OK, "比较两个定标数");
    c.Check(cmp == 1, "3/16 > -3/16");
    XmFixed sum = nullptr;
    c.Status(XmFixed_Add(fx, fy, &sum), XM_OK, "定标数相加");
    c.Status(XmFixed_IsZero(sum, &cmp), XM_OK, "判定和是否为零");
    c.Check(cmp == 1, "3/16 + (-3/16) = 0");
    XmFixed_Release(sum);
    XmFixed_Release(fy);
    XmFixed_Release(fx);

    /* ══ 8. 整数的规范化不变量在运算后仍成立（04 篇 §6 锚点 8）══════════════ */
    {
        XmBigInt a = nullptr;
        XmBigInt b = nullptr;
        XmBigInt r = nullptr;
        XmBigInt_FromI64(0, &a);
        XmBigInt_FromI64(0, &b);
        XmBigInt_Add(a, b, &r);
        int32_t sign = 7;
        XmBigInt_Sign(r, &sign);
        c.Check(sign == 0, "零 + 零 = 零（符号为 0）");
        XmBigInt_Release(r);
        XmBigInt_Release(b);
        XmBigInt_Release(a);
    }

    /* ══ 9. 多字有理数：既有的约分 / 分母恒正不变量在**宽输入**下仍成立 ═════
       ⚠ 台账 A-049 的连带面：整数放宽到 65536 位后，有理数的构造入口必须对
       **输入幅值**设上界（128 位），否则欧几里得规约的步数不可预知。断言：
       ① 128 位输入可构造且仍恒约分、分母恒正；② 超过上界的输入被**显式拒绝**
       （XM_UNSUPPORTED，不写出参）⇒ 能力边界是**可判定**的，不是"碰巧没崩"。 */
    {
        /* 分子 = 分母 = 2^127（十六进制 0x8 + 31 个 0 ⇒ 128 位）⇒ 既约后 1/1 */
        std::string hex127 = "8";
        hex127.append(31u, '0');
        XmBigInt wide = nullptr;
        c.Status(XmBigInt_FromStr(hex127.c_str(), 16, &wide), XM_OK, "构造 128 位整数");
        XmRational r1 = nullptr;
        c.Status(XmRational_FromBigInts(wide, wide, &r1), XM_OK, "由 128 位整数对构造有理数");
        if (r1 != nullptr) {
            XmBigInt rn = nullptr;
            XmBigInt rd = nullptr;
            c.Status(XmRational_NumDen(r1, &rn, &rd), XM_OK, "取有理数的分子分母");
            int64_t nv = 0;
            int64_t dv = 0;
            c.Status(XmBigInt_ToI64(rn, &nv), XM_OK, "分子转 int64");
            c.Status(XmBigInt_ToI64(rd, &dv), XM_OK, "分母转 int64");
            c.Check((nv == 1) && (dv == 1), "2^127 / 2^127 既约为 1/1（多字规约路径）");
            c.Check(dv > 0, "多字规约后分母恒正");
            XmBigInt_Release(rd);
            XmBigInt_Release(rn);
            XmRational_Release(r1);
        }
        /* 超过 128 位的输入 ⇒ 显式拒绝（能力边界可判定） */
        std::string hexWide = "1";
        hexWide.append(40u, '0'); /* 2^160 ⇒ 161 位 > 128 位 */
        XmBigInt tooWide = nullptr;
        c.Status(XmBigInt_FromStr(hexWide.c_str(), 16, &tooWide), XM_OK, "构造 161 位整数");
        XmRational sentinel = nullptr;
        c.Status(XmRational_FromInts(1, 2, &sentinel), XM_OK, "准备：有理数哨兵 1/2");
        XmRational rOut = sentinel;
        c.Status(XmRational_FromBigInts(tooWide, tooWide, &rOut), XM_UNSUPPORTED,
                 "有理数构造入口拒绝超输入上界的分子分母");
        c.Check(rOut == sentinel, "有理数构造失败不写出参");
        XmBigInt_Release(tooWide);
        XmBigInt_Release(wide);
        XmRational_Release(sentinel);
    }

    return c.Report("ArithProperties");
}
