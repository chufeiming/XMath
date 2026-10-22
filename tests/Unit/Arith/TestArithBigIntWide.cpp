/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestArithBigIntWide.cpp
 *  模块:   tests/Unit/Arith（L0 精确算术） / 多字大整数套件
 *  职责:   内置后端多字大整数的构造、运算与幅值上限断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本文件是台账 A-049 的验收锚**：A-049 登记的现状是「内置后端幅值上限
 *      只有 64 位」⇒ 构造 256/1024 位整数直接返回 `XM_UNSUPPORTED` ⇒「任意精度
 *      算术」层在内置后端下实际只支持 64 位。补齐多字内核后，256/1024 位的
 *      构造必须**成功**，且幅值边界必须**可查**（`XmBigInt_MaxBits`）、
 *      **可判定**（超界时输入侧 `XM_UNSUPPORTED` / 运算侧 `XM_NUMERIC`，两者
 *      可区分，04 篇 §4.3 纪律 5 第 5 条）。
 *
 *      **判据自己先被校验**：本文件用一套**与库内核完全独立**的十进制判据
 *      （字符串上的学校簿算术，见 DecAdd / DecMul / DecSub / DecPow2）作为
 *      oracle ⇒ 它先在**已知小值**上被验证（12×12=144、999+1=1000、
 *      2^10=1024 …），通过之后才用来判被测实现。
 *      ⚠ 这是对台账 A-040 / A-041 / A-050 三次"判据自己的数算错"的直接回应：
 *      **禁止**复用被测实现的中间结果充当判据。
 *
 *      **能力边界两侧都要测**：边界**之内**（256 位 / 1024 位 / 恰好 65536 位）
 *      必须成功；边界**之外**（输入侧 65537 位、运算侧溢出）必须失败且
 *      **不写出参**（22 篇 §3.1）——只测成功侧会把"能算大数"误当成"没有边界"。
 *      ⚠ 边界附近的大值用**十六进制**构造（2^65535 = 0x8 + 16383 个 0）：
 *      判据侧若用十进制重算 2^65535 需要 65535 次加倍（O(位数²)）⇒ 判据自己
 *      就成了测例的瓶颈；十六进制串让边界测试的开销与被测实现同量级。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Arith/BigInt.h
 *  导出:   XmTest_ArithBigIntWide_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-22  rev2  填充真实断言（台账 A-049 验收锚：256/1024 位构造、
 *                    幅值边界的可查与可判定、失败不写出参）
 *============================================================================*/
#include "XMath/Arith/BigInt.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "Framework/Assert.h"
#include "Framework/Case.h"

extern "C" int XmTest_ArithBigIntWide_Run(void);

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

/// 十六进制串：2^k 的表示（首位为 2^(k mod 4)，其后 k/4 个 0）
std::string HexPow2(int32_t k)
{
    const char lead[4] = {'1', '2', '4', '8'};
    std::string s;
    s.reserve(static_cast<size_t>(k / 4 + 1));
    s.push_back(lead[k % 4]);
    s.append(static_cast<size_t>(k / 4), '0');
    return s;
}

} /* namespace */

extern "C" int XmTest_ArithBigIntWide_Run(void)
{
    xmt::Case c;

    /* ══ 0. 判据自检：先证明判据自己是对的，再拿它判被测 ══════════════════ */
    c.Check(DecAdd("12", "30") == "42", "判据自检：DecAdd(12,30)=42");
    c.Check(DecAdd("999", "1") == "1000", "判据自检：DecAdd(999,1)=1000（进位跨位）");
    c.Check(DecSub("1000", "1") == "999", "判据自检：DecSub(1000,1)=999（借位跨位）");
    c.Check(DecMul("12", "12") == "144", "判据自检：DecMul(12,12)=144");
    c.Check(DecMul("0", "12345") == "0", "判据自检：DecMul(0,12345)=0");
    c.Check(DecPow2(10) == "1024", "判据自检：DecPow2(10)=1024");
    c.Check(DecPow2(64) == "18446744073709551616", "判据自检：DecPow2(64)=2^64");
    c.Check(DecPow2(128) == "340282366920938463463374607431768211456",
            "判据自检：DecPow2(128)=2^128");

    /* ══ 1. 能力边界可查（降级必须"可预知"，04 篇 §4.3 纪律 5）═════════════ */
    int32_t maxBits = -1;
    c.Status(XmBigInt_MaxBits(&maxBits), XM_OK, "能力查询成功");
    c.Check(maxBits == 65536, "内置后端的幅值能力边界 = 65536 位（1024 个 64 位字）");
    c.Check(maxBits >= 1024, "能力边界 ≥ 1024 位（台账 A-049 的验收下限）");

    /* ══ 2. 256 位构造必须成功（A-049 的核心验收点）═════════════════════════ */
    const std::string pow255 = DecPow2(255); /* 2^255 ⇒ 恰 256 位 */
    XmBigInt v256 = MakeInt(pow255.c_str(), 10);
    c.Check(v256 != nullptr, "256 位十进制串构造成功（2^255）");
    if (v256 != nullptr) {
        int32_t bits = 0;
        c.Status(XmBigInt_BitLength(v256, &bits), XM_OK, "取 256 位整数的位长");
        c.Check(bits == 256, "2^255 的位长 = 256");
        int32_t sign = 0;
        c.Status(XmBigInt_Sign(v256, &sign), XM_OK, "取 256 位整数的符号");
        c.Check(sign == 1, "2^255 的符号 = +1");
        c.Check(DecOf(v256) == pow255, "256 位整数的十进制往返逐字节相同");
        /* 256 位负数 */
        XmBigInt n256 = nullptr;
        std::string negText = "-";
        negText += pow255;
        c.Status(XmBigInt_FromStr(negText.c_str(), 10, &n256), XM_OK, "256 位负数构造成功");
        if (n256 != nullptr) {
            c.Status(XmBigInt_Sign(n256, &sign), XM_OK, "取负数的符号");
            c.Check(sign == -1, "负数的符号 = -1");
            c.Check(DecOf(n256) == negText, "负数的十进制往返逐字节相同");
            XmBigInt_Release(n256);
        }
        XmBigInt_Release(v256);
    }

    /* ══ 3. 1024 位构造必须成功 ═══════════════════════════════════════════ */
    const std::string pow1023 = DecPow2(1023); /* 2^1023 ⇒ 恰 1024 位 */
    XmBigInt v1024 = MakeInt(pow1023.c_str(), 10);
    c.Check(v1024 != nullptr, "1024 位十进制串构造成功（2^1023）");
    if (v1024 != nullptr) {
        int32_t bits = 0;
        c.Status(XmBigInt_BitLength(v1024, &bits), XM_OK, "取 1024 位整数的位长");
        c.Check(bits == 1024, "2^1023 的位长 = 1024");
        c.Check(DecOf(v1024) == pow1023, "1024 位整数的十进制往返逐字节相同");
        XmBigInt_Release(v1024);
    }

    /* 十六进制入口：同一内核的另一条解析路径（恰 256 位） */
    {
        XmBigInt hv = MakeInt(HexPow2(255).c_str(), 16);
        c.Check(hv != nullptr, "256 位十六进制串构造成功（0x8 + 63 个 0）");
        if (hv != nullptr) {
            int32_t bits = 0;
            c.Status(XmBigInt_BitLength(hv, &bits), XM_OK, "取十六进制整数的位长");
            c.Check(bits == 256, "0x8 与 63 个 0 的位长 = 256");
            XmBigInt_Release(hv);
        }
    }

    /* ══ 4. 多字算术：与独立十进制判据逐位对账 ═════════════════════════════ */
    {
        uint64_t state = 0x9E3779B97F4A7C15ULL;
        std::string aText = MakeDec(77u, state); /* ≈ 256 位 */
        std::string bText = MakeDec(77u, state);
        if (aText < bText) { /* 减法判据要求 a >= b ⇒ 交换（位数相同，比字典序即可） */
            const std::string tmp = aText;
            aText = bText;
            bText = tmp;
        }
        XmBigInt a = MakeInt(aText.c_str(), 10);
        XmBigInt b = MakeInt(bText.c_str(), 10);
        c.Check((a != nullptr) && (b != nullptr), "两个 77 位十进制操作数构造成功");
        if ((a != nullptr) && (b != nullptr)) {
            XmBigInt sum = nullptr;
            c.Status(XmBigInt_Add(a, b, &sum), XM_OK, "多字加法成功");
            if (sum != nullptr) {
                c.Check(DecOf(sum) == DecAdd(aText, bText), "多字加法与独立判据逐位相同");
                XmBigInt_Release(sum);
            }
            XmBigInt prod = nullptr;
            c.Status(XmBigInt_Mul(a, b, &prod), XM_OK, "多字乘法成功");
            if (prod != nullptr) {
                c.Check(DecOf(prod) == DecMul(aText, bText), "多字乘法与独立判据逐位相同");
                XmBigInt_Release(prod);
            }
            XmBigInt diff = nullptr;
            c.Status(XmBigInt_Sub(a, b, &diff), XM_OK, "多字减法成功");
            if (diff != nullptr) {
                c.Check(DecOf(diff) == DecSub(aText, bText), "多字减法与独立判据逐位相同");
                XmBigInt_Release(diff);
            }
            /* 除法：商与余数都必须是多字路径 */
            XmBigInt quot = nullptr;
            XmBigInt rem = nullptr;
            c.Status(XmBigInt_Div(a, b, &quot), XM_OK, "多字整除成功");
            c.Status(XmBigInt_Mod(a, b, &rem), XM_OK, "多字取余成功");
            if ((quot != nullptr) && (rem != nullptr)) {
                int32_t rbits = 0;
                c.Status(XmBigInt_BitLength(rem, &rbits), XM_OK, "取余数的位长");
                int32_t bbits = 0;
                c.Status(XmBigInt_BitLength(b, &bbits), XM_OK, "取除数的位长");
                c.Check(rbits <= bbits, "余数的位长不大于除数的位长（|r| < |b|）");
                /* 商 × 除数 + 余数 == 被除数（多字路径的往返恒等式） */
                XmBigInt back = nullptr;
                XmBigInt qb = nullptr;
                c.Status(XmBigInt_Mul(quot, b, &qb), XM_OK, "商 × 除数成功");
                c.Status(XmBigInt_Add(qb, rem, &back), XM_OK, "商 × 除数 + 余数成功");
                if (back != nullptr) {
                    int32_t cmp = 0;
                    c.Status(XmBigInt_Cmp(back, a, &cmp), XM_OK, "比较往返结果与被除数");
                    c.Check(cmp == 0, "商 × 除数 + 余数 == 被除数（多字往返恒等式）");
                    XmBigInt_Release(back);
                }
                XmBigInt_Release(qb);
            }
            XmBigInt_Release(rem);
            XmBigInt_Release(quot);
            XmBigInt_Release(b);
            XmBigInt_Release(a);
        }
    }

    /* ══ 5. 边界之内：恰好 65536 位必须成功 ═════════════════════════════════ */
    {
        XmBigInt v = MakeInt(HexPow2(65535).c_str(), 16);
        c.Check(v != nullptr, "恰好 65536 位的整数构造成功（2^65535）");
        if (v != nullptr) {
            int32_t bits = 0;
            c.Status(XmBigInt_BitLength(v, &bits), XM_OK, "取边界内整数的位长");
            c.Check(bits == 65536, "2^65535 的位长 = 65536（恰在能力边界上）");
            XmBigInt_Release(v);
        }
    }

    /* ══ 6. 边界之外：输入侧超界 ⇒ XM_UNSUPPORTED 且不写出参 ══════════════ */
    {
        XmBigInt sentinel = MakeInt("7", 10);
        XmBigInt out = sentinel;
        /* 十六进制：2^65536 ⇒ 65537 位 ⇒ 恰好越过边界一位 */
        c.Status(XmBigInt_FromStr(HexPow2(65536).c_str(), 16, &out), XM_UNSUPPORTED,
                 "输入侧超能力边界判不支持（十六进制，65537 位）");
        c.Check(out == sentinel, "输入侧超界时不写出参（22 篇 §3.1）");
        /* 十进制：20001 位 ⇒ 远超边界（解析在越界处即刻中止） */
        std::string overText;
        overText.reserve(20001u);
        overText.push_back('1');
        overText.append(20000u, '0');
        c.Status(XmBigInt_FromStr(overText.c_str(), 10, &out), XM_UNSUPPORTED,
                 "输入侧超能力边界判不支持（十进制，20001 位）");
        c.Check(out == sentinel, "十进制输入侧超界时不写出参");
        XmBigInt_Release(sentinel);
    }

    /* ══ 7. 边界之外：运算侧超界 ⇒ XM_NUMERIC 且不写出参 ═══════════════════ */
    {
        /* 2^65535 与自身相加 ⇒ 2^65536 ⇒ 65537 位 ⇒ 超边界 */
        XmBigInt a = MakeInt(HexPow2(65535).c_str(), 16);
        XmBigInt sentinel = MakeInt("7", 10);
        XmBigInt out = sentinel;
        c.Status(XmBigInt_Add(a, a, &out), XM_NUMERIC, "运算侧超能力边界判数值失效");
        c.Check(out == sentinel, "运算侧超界时不写出参（22 篇 §3.1）");
        /* 2^32768 × 2^32768 = 2^65536 ⇒ 同样超界 */
        XmBigInt h = MakeInt(HexPow2(32768).c_str(), 16);
        c.Status(XmBigInt_Mul(h, h, &out), XM_NUMERIC, "多字乘法结果超边界判数值失效");
        c.Check(out == sentinel, "多字乘法超界时不写出参");
        /* 幂运算的位数下界估计：注定越界即刻拒绝（不空转） */
        c.Status(XmBigInt_Pow(h, 2u, &out), XM_NUMERIC, "幂运算结果超边界判数值失效");
        c.Check(out == sentinel, "幂运算超界时不写出参");
        XmBigInt_Release(h);
        XmBigInt_Release(a);
        XmBigInt_Release(sentinel);
    }

    return c.Report("ArithBigIntWide");
}
