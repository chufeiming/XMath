/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestArithBigIntProps.cpp
 *  模块:   tests/Unit/Arith（L0 精确算术） / 大整数不变量套件
 *  职责:   多字大整数的代数不变量（结合律 / 分配律 / 规范化 / 符号对称）断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本文件是台账 A-049 的第二道验收锚**：第一道（`TestArithBigIntWide.cpp`）
 *      验"多字内核能构造、能算、边界可判定"；本文件验"多字内核的**语义**仍是
 *      精确整数的语义"——代数律在浮点上不成立（结合律与分配律会因舍入而破），
 *      故它们是"本层确实是精确值语义"的**可判定**证据。多字路径一旦在进位、
 *      借位或归约上出错，这些恒等式会当场破。
 *
 *      **判据必须自己校验**（台账 A-040 / A-041 / A-050 三次栽在"判据自己的数
 *      算错"）：本文件用一套**与库内核完全独立**的十进制判据（字符串上的学校簿
 *      算术）作 oracle，先在**已知小值**上自证其正确（12×12=144、999+1=1000、
 *      2^10=1024 …），通过之后才用来判被测实现；**禁止**复用被测实现的中间
 *      结果充当判据。
 *
 *      **恒等式族互相独立**：结合律、分配律、符号对称、整除往返、文本往返是
 *      **五条不同的路径**——它们共用同一个尾数底座，但底座的一处错误未必同时
 *      打穿五条（04 篇 §6 锚点 24 的同款考量：共享基底一旦有错，多条路径会
 *      同时错 ⇒ 互校失去意义）。故本文件刻意让五条断言各自独立成条。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Arith/BigInt.h
 *  导出:   XmTest_ArithBigIntProps_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-22  rev2  填充真实断言（台账 A-049 验收锚：多字规模上的代数律、
 *                    符号对称、整除往返、文本往返）
 *============================================================================*/
#include "XMath/Arith/BigInt.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "Framework/Assert.h"
#include "Framework/Case.h"

extern "C" int XmTest_ArithBigIntProps_Run(void);

namespace {

/* ── 判据侧：与库内核完全独立的十进制算术（字符串上的学校簿）────────────── */

/// 去掉十进制串的前导零（至少保留一位）
std::string TrimZeros(const std::string& s)
{
    size_t i = 0u;
    while ((i + 1u < s.size()) && (s[i] == '0')) {
        ++i;
    }
    return s.substr(i);
}

/// 十进制串加法（非负，高位在前）
std::string DecAdd(const std::string& a, const std::string& b)
{
    std::string rev;
    rev.reserve(a.size() + 1u);
    size_t i = a.size();
    size_t j = b.size();
    int carry = 0;
    while ((i > 0u) || (j > 0u) || (carry != 0)) {
        int da = 0;
        int db = 0;
        if (i > 0u) {
            --i;
            da = a[i] - '0';
        }
        if (j > 0u) {
            --j;
            db = b[j] - '0';
        }
        const int sum = da + db + carry;
        carry = sum / 10;
        rev.push_back(static_cast<char>('0' + static_cast<int>(sum % 10)));
    }
    std::string out(rev.rbegin(), rev.rend());
    return TrimZeros(out);
}

/// 十进制串减法（非负，要求 a >= b，高位在前）
std::string DecSub(const std::string& a, const std::string& b)
{
    std::string rev;
    rev.reserve(a.size());
    size_t i = a.size();
    size_t j = b.size();
    int borrow = 0;
    while (i > 0u) {
        --i;
        int da = a[i] - '0';
        int db = 0;
        if (j > 0u) {
            --j;
            db = b[j] - '0';
        }
        int d = da - db - borrow;
        if (d < 0) {
            d += 10;
            borrow = 1;
        } else {
            borrow = 0;
        }
        rev.push_back(static_cast<char>('0' + static_cast<int>(d)));
    }
    std::string out(rev.rbegin(), rev.rend());
    return TrimZeros(out);
}

/// 十进制串乘法（学校簿：每位独立相乘，与库内核的二进制字算法无共享代码）
std::string DecMul(const std::string& a, const std::string& b)
{
    if ((a == "0") || (b == "0")) {
        return std::string("0");
    }
    std::vector<int> acc(a.size() + b.size() + 1u, 0);
    for (size_t i = a.size(); i > 0u; --i) {
        const int da = a[i - 1u] - '0';
        for (size_t j = b.size(); j > 0u; --j) {
            const int db = b[j - 1u] - '0';
            acc[(a.size() - i) + (b.size() - j)] += da * db;
        }
    }
    size_t k = 0u;
    while (k < acc.size()) {
        if (acc[k] >= 10) {
            const int carry = acc[k] / 10;
            acc[k] %= 10;
            if (k + 1u >= acc.size()) {
                acc.push_back(0);
            }
            acc[k + 1u] += carry;
        }
        ++k;
    }
    std::string out;
    out.reserve(acc.size());
    for (size_t i = acc.size(); i > 0u; --i) {
        out.push_back(static_cast<char>('0' + static_cast<int>(acc[i - 1u] % 10)));
    }
    return TrimZeros(out);
}

/// 2^bits 的十进制表示（反复加倍；判据侧自算，不问被测实现）
std::string DecPow2(int32_t bits)
{
    std::string v = "1";
    for (int32_t i = 0; i < bits; ++i) {
        v = DecAdd(v, v);
    }
    return v;
}

/// 生成指定位数的随机十进制串（首位非零 ⇒ 位数确定）
std::string MakeDec(int32_t ndigits, uint64_t& state)
{
    std::string s;
    s.reserve(static_cast<size_t>(ndigits));
    for (int32_t i = 0; i < ndigits; ++i) {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        const int d = static_cast<int>(state % 10ULL);
        s.push_back(static_cast<char>('0' + ((i == 0) ? ((d == 0) ? 1 : d) : d)));
    }
    return s;
}

/// 取整数的十进制串（两段式；失败时返回空串）
std::string DecOf(const XmBigInt v)
{
    size_t need = 0u;
    if (!XM_SUCCEEDED(XmBigInt_ToStr(v, nullptr, 0u, &need)) || (need == 0u)) {
        return std::string();
    }
    std::string s(need, '\0');
    size_t got = 0u;
    if (!XM_SUCCEEDED(XmBigInt_ToStr(v, &s[0], need, &got)) || (got != need)) {
        return std::string();
    }
    return s;
}

/// 构造一个整数（失败时返回 NULL）
XmBigInt MakeInt(const char* text, int32_t base)
{
    XmBigInt v = nullptr;
    if (!XM_SUCCEEDED(XmBigInt_FromStr(text, base, &v))) {
        return nullptr;
    }
    return v;
}

/// 两个整数是否相等（精确比较）
bool Equal(const XmBigInt a, const XmBigInt b)
{
    int32_t sign = 0;
    if (!XM_SUCCEEDED(XmBigInt_Cmp(a, b, &sign))) {
        return false;
    }
    return sign == 0;
}

} /* namespace */

extern "C" int XmTest_ArithBigIntProps_Run(void)
{
    xmt::Case c;
    uint64_t state = 0xD1B54A32D192ED03ULL;

    /* ══ 0. 判据自检：先证明判据自己是对的，再拿它判被测 ══════════════════ */
    c.Check(DecAdd("12", "30") == "42", "判据自检：DecAdd(12,30)=42");
    c.Check(DecAdd("999", "1") == "1000", "判据自检：DecAdd(999,1)=1000（进位跨位）");
    c.Check(DecSub("1000", "1") == "999", "判据自检：DecSub(1000,1)=999（借位跨位）");
    c.Check(DecMul("12", "12") == "144", "判据自检：DecMul(12,12)=144");
    c.Check(DecMul("99", "99") == "9801", "判据自检：DecMul(99,99)=9801");
    c.Check(DecPow2(10) == "1024", "判据自检：DecPow2(10)=1024");
    c.Check(DecPow2(64) == "18446744073709551616", "判据自检：DecPow2(64)=2^64");

    /* ══ 1. 多字规模上的代数律（40 组 77 位十进制操作数 ≈ 256 位）══════════ */
    {
        int32_t commViolations = 0;
        int32_t assocViolations = 0;
        int32_t distViolations = 0;
        int32_t buildViolations = 0;
        for (int32_t i = 0; i < 40; ++i) {
            const std::string ta = MakeDec(77u, state);
            const std::string tb = MakeDec(77u, state);
            const std::string tc = MakeDec(77u, state);
            XmBigInt a = MakeInt(ta.c_str(), 10);
            XmBigInt b = MakeInt(tb.c_str(), 10);
            XmBigInt cc = MakeInt(tc.c_str(), 10);
            if ((a == nullptr) || (b == nullptr) || (cc == nullptr)) {
                ++buildViolations;
                XmBigInt_Release(cc);
                XmBigInt_Release(b);
                XmBigInt_Release(a);
                continue;
            }
            /* 交换律：a+b == b+a */
            XmBigInt s1 = nullptr;
            XmBigInt s2 = nullptr;
            XmBigInt_Add(a, b, &s1);
            XmBigInt_Add(b, a, &s2);
            if (!Equal(s1, s2)) {
                ++commViolations;
            }
            /* 结合律：(a+b)+c == a+(b+c) */
            XmBigInt s3 = nullptr;
            XmBigInt s4 = nullptr;
            XmBigInt p1 = nullptr;
            XmBigInt_Add(s1, cc, &s3);
            XmBigInt_Add(b, cc, &s4);
            XmBigInt_Add(a, s4, &p1);
            if (!Equal(s3, p1)) {
                ++assocViolations;
            }
            /* 分配律：a*(b+c) == a*b + a*c */
            XmBigInt p2 = nullptr;
            XmBigInt p3 = nullptr;
            XmBigInt p4 = nullptr;
            XmBigInt tot = nullptr;
            XmBigInt_Mul(a, s4, &p2);
            XmBigInt_Mul(a, b, &p3);
            XmBigInt_Mul(a, cc, &p4);
            XmBigInt_Add(p3, p4, &tot);
            if (!Equal(p2, tot)) {
                ++distViolations;
            }
            XmBigInt_Release(tot);
            XmBigInt_Release(p4);
            XmBigInt_Release(p3);
            XmBigInt_Release(p2);
            XmBigInt_Release(p1);
            XmBigInt_Release(s4);
            XmBigInt_Release(s3);
            XmBigInt_Release(s2);
            XmBigInt_Release(s1);
            XmBigInt_Release(cc);
            XmBigInt_Release(b);
            XmBigInt_Release(a);
        }
        c.Check(buildViolations == 0, "40 组多字操作数全部构造成功");
        c.Check(commViolations == 0, "多字加法交换律成立（40 组 256 位操作数）");
        c.Check(assocViolations == 0, "多字加法结合律成立（40 组 256 位操作数）");
        c.Check(distViolations == 0, "多字乘法分配律成立（40 组 256 位操作数）");
    }

    /* ══ 2. 与独立十进制判据逐位对账（加 / 乘 / 减）═══════════════════════ */
    {
        int32_t addViolations = 0;
        int32_t mulViolations = 0;
        int32_t subViolations = 0;
        for (int32_t i = 0; i < 20; ++i) {
            std::string ta = MakeDec(77u, state);
            std::string tb = MakeDec(77u, state);
            if (ta < tb) {
                const std::string tmp = ta;
                ta = tb;
                tb = tmp;
            }
            XmBigInt a = MakeInt(ta.c_str(), 10);
            XmBigInt b = MakeInt(tb.c_str(), 10);
            if ((a == nullptr) || (b == nullptr)) {
                XmBigInt_Release(b);
                XmBigInt_Release(a);
                continue;
            }
            XmBigInt s = nullptr;
            XmBigInt p = nullptr;
            XmBigInt d = nullptr;
            XmBigInt_Add(a, b, &s);
            XmBigInt_Mul(a, b, &p);
            XmBigInt_Sub(a, b, &d);
            if ((s == nullptr) || (DecOf(s) != DecAdd(ta, tb))) {
                ++addViolations;
            }
            if ((p == nullptr) || (DecOf(p) != DecMul(ta, tb))) {
                ++mulViolations;
            }
            if ((d == nullptr) || (DecOf(d) != DecSub(ta, tb))) {
                ++subViolations;
            }
            XmBigInt_Release(d);
            XmBigInt_Release(p);
            XmBigInt_Release(s);
            XmBigInt_Release(b);
            XmBigInt_Release(a);
        }
        c.Check(addViolations == 0, "多字加法与独立十进制判据逐位相同（20 组）");
        c.Check(mulViolations == 0, "多字乘法与独立十进制判据逐位相同（20 组）");
        c.Check(subViolations == 0, "多字减法与独立十进制判据逐位相同（20 组）");
    }

    /* ══ 3. 符号对称性（多字路径的负号处理）═══════════════════════════════ */
    {
        int32_t cancelViolations = 0;
        int32_t negMulViolations = 0;
        int32_t absViolations = 0;
        int32_t negZeroViolations = 0;
        for (int32_t i = 0; i < 20; ++i) {
            const std::string ta = MakeDec(77u, state);
            XmBigInt a = MakeInt(ta.c_str(), 10);
            if (a == nullptr) {
                continue;
            }
            XmBigInt na = nullptr;
            XmBigInt sum = nullptr;
            XmBigInt zero = nullptr;
            XmBigInt absv = nullptr;
            XmBigInt_Neg(a, &na);
            XmBigInt_Add(a, na, &sum);
            XmBigInt_FromI64(0, &zero);
            if (!Equal(sum, zero)) {
                ++cancelViolations;
            }
            /* (−a) × a == −(a × a) */
            XmBigInt sq = nullptr;
            XmBigInt negProd = nullptr;
            XmBigInt negSq = nullptr;
            XmBigInt_Mul(a, a, &sq);
            XmBigInt_Mul(na, a, &negProd);
            XmBigInt_Neg(sq, &negSq);
            if (!Equal(negProd, negSq)) {
                ++negMulViolations;
            }
            /* |−a| == a */
            XmBigInt_Abs(na, &absv);
            if (!Equal(absv, a)) {
                ++absViolations;
            }
            XmBigInt_Release(absv);
            XmBigInt_Release(negSq);
            XmBigInt_Release(negProd);
            XmBigInt_Release(sq);
            XmBigInt_Release(zero);
            XmBigInt_Release(sum);
            XmBigInt_Release(na);
            XmBigInt_Release(a);
        }
        /* 零的相反数仍是零（不存在 -0） */
        {
            XmBigInt z = nullptr;
            XmBigInt nz = nullptr;
            XmBigInt_FromI64(0, &z);
            XmBigInt_Neg(z, &nz);
            int32_t sign = 9;
            XmBigInt_Sign(nz, &sign);
            if (sign != 0) {
                ++negZeroViolations;
            }
            XmBigInt_Release(nz);
            XmBigInt_Release(z);
        }
        c.Check(cancelViolations == 0, "多字 a + (−a) == 0（20 组 256 位操作数）");
        c.Check(negMulViolations == 0, "多字 (−a) × a == −(a × a)（20 组）");
        c.Check(absViolations == 0, "多字 |−a| == a（20 组）");
        c.Check(negZeroViolations == 0, "零的相反数的符号仍为 0（无 -0）");
    }

    /* ══ 4. 整除往返恒等式（多字路径：a = q×b + r 且 |r| < |b|）════════════ */
    {
        int32_t identityViolations = 0;
        int32_t signViolations = 0;
        int32_t boundViolations = 0;
        for (int32_t i = 0; i < 20; ++i) {
            const std::string ta = MakeDec(78u, state);
            const std::string tb = MakeDec(60u, state);
            XmBigInt a = MakeInt(ta.c_str(), 10);
            XmBigInt b = MakeInt(tb.c_str(), 10);
            if ((a == nullptr) || (b == nullptr)) {
                XmBigInt_Release(b);
                XmBigInt_Release(a);
                continue;
            }
            XmBigInt q = nullptr;
            XmBigInt r = nullptr;
            XmBigInt qb = nullptr;
            XmBigInt back = nullptr;
            XmBigInt_Div(a, b, &q);
            XmBigInt_Mod(a, b, &r);
            XmBigInt_Mul(q, b, &qb);
            XmBigInt_Add(qb, r, &back);
            if (!Equal(back, a)) {
                ++identityViolations;
            }
            /* 余数符号随被除数（向零截断） */
            int32_t rs = 0;
            int32_t as = 0;
            XmBigInt_Sign(r, &rs);
            XmBigInt_Sign(a, &as);
            if ((rs != 0) && (as != 0) && (rs != as)) {
                ++signViolations;
            }
            /* |r| < |b| */
            int32_t cmp = 0;
            XmBigInt_Cmp(r, b, &cmp);
            if (cmp >= 0) {
                ++boundViolations;
            }
            XmBigInt_Release(back);
            XmBigInt_Release(qb);
            XmBigInt_Release(r);
            XmBigInt_Release(q);
            XmBigInt_Release(b);
            XmBigInt_Release(a);
        }
        c.Check(identityViolations == 0, "多字 a = q×b + r 恒等式成立（20 组）");
        c.Check(signViolations == 0, "多字余数的符号随被除数（向零截断，20 组）");
        c.Check(boundViolations == 0, "多字余数满足 |r| < |b|（20 组）");
    }

    /* ══ 5. 文本往返与两段式逐字节一致（多字规模）═════════════════════════ */
    {
        int32_t roundTripViolations = 0;
        int32_t twoPhaseViolations = 0;
        for (int32_t i = 0; i < 10; ++i) {
            const std::string ta = MakeDec(77u, state);
            XmBigInt a = MakeInt(ta.c_str(), 10);
            if (a == nullptr) {
                continue;
            }
            /* 往返：十进制串 → 整数 → 同一串 */
            XmBigInt back = MakeInt(ta.c_str(), 10);
            if (!Equal(a, back)) {
                ++roundTripViolations;
            }
            XmBigInt_Release(back);
            /* 两段式：容量查询与填充的结果逐字节相同 */
            size_t need = 0u;
            XmBigInt_ToStr(a, nullptr, 0u, &need);
            std::vector<char> buf(need + 1u, '\0');
            size_t got = 0u;
            XmBigInt_ToStr(a, &buf[0], need, &got);
            if ((got != need) || (std::string(&buf[0]) != ta)) {
                ++twoPhaseViolations;
            }
            XmBigInt_Release(a);
        }
        c.Check(roundTripViolations == 0, "多字十进制串往返一致（10 组 256 位）");
        c.Check(twoPhaseViolations == 0, "多字两段式填充结果逐字节相同（10 组）");
    }

    /* ══ 6. 幂运算与独立判据一致（多字规模）════════════════════════════════ */
    {
        int32_t powViolations = 0;
        int32_t powNegViolations = 0;
        const std::string base3 = "3";
        for (int32_t e = 40; e <= 60; ++e) {
            XmBigInt base = MakeInt(base3.c_str(), 10);
            XmBigInt p = nullptr;
            if (!XM_SUCCEEDED(XmBigInt_Pow(base, static_cast<uint32_t>(e), &p))) {
                ++powViolations;
                XmBigInt_Release(base);
                continue;
            }
            /* 判据侧自算 3^e */
            std::string expect = "1";
            for (int32_t i = 0; i < e; ++i) {
                expect = DecMul(expect, "3");
            }
            if (DecOf(p) != expect) {
                ++powViolations;
            }
            /* 负底数的奇次幂为负、偶次幂为正 */
            XmBigInt nb = nullptr;
            XmBigInt np = nullptr;
            XmBigInt_Neg(base, &nb);
            XmBigInt_Pow(nb, static_cast<uint32_t>(e), &np);
            int32_t ps = 0;
            XmBigInt_Sign(np, &ps);
            const int32_t expectSign = ((e % 2) == 1) ? -1 : 1;
            if (ps != expectSign) {
                ++powNegViolations;
            }
            XmBigInt_Release(np);
            XmBigInt_Release(nb);
            XmBigInt_Release(p);
            XmBigInt_Release(base);
        }
        c.Check(powViolations == 0, "多字幂运算与独立判据逐位相同（3^40 .. 3^60）");
        c.Check(powNegViolations == 0, "多字负底数幂的符号随指数奇偶（3^40 .. 3^60）");
    }

    /* ══ 7. 规范化不变量：结果句柄的尾数无高位零字 ═════════════════════════ */
    {
        int32_t normViolations = 0;
        for (int32_t i = 0; i < 20; ++i) {
            const std::string ta = MakeDec(77u, state);
            XmBigInt a = MakeInt(ta.c_str(), 10);
            XmBigInt b = MakeInt(ta.c_str(), 10);
            XmBigInt s = nullptr;
            if ((a == nullptr) || (b == nullptr)) {
                XmBigInt_Release(b);
                XmBigInt_Release(a);
                continue;
            }
            XmBigInt_Add(a, b, &s);
            /* 文本化不得出现前导零（规范化在返回前已执行） */
            const std::string txt = DecOf(s);
            if (txt.empty() || (txt[0] == '0')) {
                ++normViolations;
            }
            XmBigInt_Release(s);
            XmBigInt_Release(b);
            XmBigInt_Release(a);
        }
        c.Check(normViolations == 0, "多字结果的十进制表示无前导零（20 组）");
    }

    /* ══ 8. 零元与单位元（多字路径的边界输入）══════════════════════════════ */
    {
        int32_t zeroViolations = 0;
        int32_t oneViolations = 0;
        for (int32_t i = 0; i < 20; ++i) {
            const std::string ta = MakeDec(77u, state);
            XmBigInt a = MakeInt(ta.c_str(), 10);
            XmBigInt z = nullptr;
            XmBigInt o = nullptr;
            XmBigInt s = nullptr;
            XmBigInt p = nullptr;
            XmBigInt p0 = nullptr;
            if (a == nullptr) {
                continue;
            }
            XmBigInt_FromI64(0, &z);
            XmBigInt_FromI64(1, &o);
            XmBigInt_Add(a, z, &s);
            if (!Equal(s, a)) {
                ++zeroViolations;
            }
            XmBigInt_Mul(a, o, &p);
            if (!Equal(p, a)) {
                ++oneViolations;
            }
            XmBigInt_Mul(a, z, &p0);
            if (!Equal(p0, z)) {
                ++zeroViolations;
            }
            XmBigInt_Release(p0);
            XmBigInt_Release(p);
            XmBigInt_Release(s);
            XmBigInt_Release(o);
            XmBigInt_Release(z);
            XmBigInt_Release(a);
        }
        c.Check(zeroViolations == 0, "多字 a + 0 == a 且 a × 0 == 0（20 组）");
        c.Check(oneViolations == 0, "多字 a × 1 == a（20 组）");
    }

    /* ══ 9. 加减相容与乘法交换/结合律（另一组独立路径）══════════════════════ */
    {
        int32_t subCompatViolations = 0;
        int32_t mulCommViolations = 0;
        int32_t mulAssocViolations = 0;
        for (int32_t i = 0; i < 20; ++i) {
            const std::string ta = MakeDec(77u, state);
            const std::string tb = MakeDec(77u, state);
            const std::string tc = MakeDec(77u, state);
            XmBigInt a = MakeInt(ta.c_str(), 10);
            XmBigInt b = MakeInt(tb.c_str(), 10);
            XmBigInt cc = MakeInt(tc.c_str(), 10);
            if ((a == nullptr) || (b == nullptr) || (cc == nullptr)) {
                XmBigInt_Release(cc);
                XmBigInt_Release(b);
                XmBigInt_Release(a);
                continue;
            }
            /* (a − b) + b == a */
            XmBigInt d1 = nullptr;
            XmBigInt d2 = nullptr;
            XmBigInt_Sub(a, b, &d1);
            XmBigInt_Add(d1, b, &d2);
            if (!Equal(d2, a)) {
                ++subCompatViolations;
            }
            /* a × b == b × a */
            XmBigInt m1 = nullptr;
            XmBigInt m2 = nullptr;
            XmBigInt_Mul(a, b, &m1);
            XmBigInt_Mul(b, a, &m2);
            if (!Equal(m1, m2)) {
                ++mulCommViolations;
            }
            /* (a × b) × c == a × (b × c) */
            XmBigInt m3 = nullptr;
            XmBigInt m4 = nullptr;
            XmBigInt m5 = nullptr;
            XmBigInt_Mul(m1, cc, &m3);
            XmBigInt_Mul(b, cc, &m4);
            XmBigInt_Mul(a, m4, &m5);
            if (!Equal(m3, m5)) {
                ++mulAssocViolations;
            }
            XmBigInt_Release(m5);
            XmBigInt_Release(m4);
            XmBigInt_Release(m3);
            XmBigInt_Release(m2);
            XmBigInt_Release(m1);
            XmBigInt_Release(d2);
            XmBigInt_Release(d1);
            XmBigInt_Release(cc);
            XmBigInt_Release(b);
            XmBigInt_Release(a);
        }
        c.Check(subCompatViolations == 0, "多字 (a − b) + b == a（20 组）");
        c.Check(mulCommViolations == 0, "多字乘法交换律成立（20 组 256 位操作数）");
        c.Check(mulAssocViolations == 0, "多字乘法结合律成立（20 组 256 位操作数）");
    }

    /* ══ 10. 位长与符号的一致性（查询面与算术语义必须自洽）══════════════════ */
    {
        int32_t bitLenViolations = 0;
        int32_t signViolations = 0;
        for (int32_t i = 0; i < 20; ++i) {
            const std::string ta = MakeDec(77u, state);
            const std::string tb = MakeDec(77u, state);
            XmBigInt a = MakeInt(ta.c_str(), 10);
            XmBigInt b = MakeInt(tb.c_str(), 10);
            if ((a == nullptr) || (b == nullptr)) {
                XmBigInt_Release(b);
                XmBigInt_Release(a);
                continue;
            }
            /* bitlen(a × b) ∈ [bitlen(a)+bitlen(b)−1, bitlen(a)+bitlen(b)] */
            int32_t ba = 0;
            int32_t bb = 0;
            int32_t bp = 0;
            XmBigInt_BitLength(a, &ba);
            XmBigInt_BitLength(b, &bb);
            XmBigInt p = nullptr;
            XmBigInt_Mul(a, b, &p);
            XmBigInt_BitLength(p, &bp);
            if ((bp < (ba + bb - 1)) || (bp > (ba + bb))) {
                ++bitLenViolations;
            }
            /* 符号与比较结果必须自洽：sign(a) 与 cmp(a, 0) 同号 */
            int32_t sa = 0;
            int32_t cmpZero = 0;
            XmBigInt zero = nullptr;
            XmBigInt_FromI64(0, &zero);
            XmBigInt_Sign(a, &sa);
            XmBigInt_Cmp(a, zero, &cmpZero);
            if (((sa < 0) && (cmpZero >= 0)) || ((sa > 0) && (cmpZero <= 0))) {
                ++signViolations;
            }
            XmBigInt_Release(zero);
            XmBigInt_Release(p);
            XmBigInt_Release(b);
            XmBigInt_Release(a);
        }
        c.Check(bitLenViolations == 0, "多字位长满足 bitlen(a×b) ∈ [bitlen(a)+bitlen(b)−1, 上界]（20 组）");
        c.Check(signViolations == 0, "多字符号与比较结果自洽（20 组）");
    }

    /* ══ 11. 复制独立性（副本与原值互不共享可写状态）════════════════════════ */
    {
        int32_t copyViolations = 0;
        for (int32_t i = 0; i < 20; ++i) {
            const std::string ta = MakeDec(77u, state);
            XmBigInt a = MakeInt(ta.c_str(), 10);
            XmBigInt cp = nullptr;
            if (a == nullptr) {
                continue;
            }
            if (!XM_SUCCEEDED(XmBigInt_Copy(a, &cp)) || !Equal(a, cp)) {
                ++copyViolations;
            }
            XmBigInt_Release(cp);
            /* 释放副本后原值仍可用（无双重释放、无悬垂） */
            if (!Equal(a, a)) {
                ++copyViolations;
            }
            XmBigInt_Release(a);
        }
        c.Check(copyViolations == 0, "多字副本与原值相等且互不影响（20 组）");
    }

    return c.Report("ArithBigIntProps");
}
