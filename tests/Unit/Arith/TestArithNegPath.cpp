/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestArithNegPath.cpp
 *  模块:   tests/Unit/Arith（负路径清扫）
 *  职责:   L0-Arith 每个公共 API 的非法输入用例，以及"失败不写出参"的实测验证
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **哨兵而不是零**：零是合法的业务值（"长度为 0"、"值为 0"），用它做哨兵，
 *      断言会把"恰好写了 0"误判为"没写"。本文件对整型出参用 0x5A5A5A5A5A5A5A5A
 *      （04 篇 §6 锚点 1 指定的值），对句柄出参用**一个真实存在的句柄**——若失败
 *      路径写坏了它，断言立刻发现，且不依赖"指针是否为 null"这种弱判据。
 *
 *      **失败不写出参是契约，不是风格**：22 篇 §3.1 的两段式失败契约规定，除
 *      XM_OVERFLOW（必须写需求数）外，一切失败路径都**不得**改写出参——因为
 *      "写 0"与"合法空结果"不可区分，调用方无从分辨。故每条失败用例都同时断言
 *      返回码**与**出参未变。
 *
 *      **错误码必须可区分**：表示能力边界（XM_UNSUPPORTED）、值域外
 *      （XM_DOMAIN）、数值失效（XM_NUMERIC）三类各有处置动作（换后端 / 改参数 /
 *      改算法），混成一个码调用方只能猜。故断言的是**具体**错误码，不是
 *      "非 OK"。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Arith 公共头
 *  导出:   XmTest_ArithNegPath_Run
 *  不变量: 本套件全绿 ⇒ 每个公共 API 的失败路径都按契约作答，且不写坏出参
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O201/O202/O203：L0-Arith 负路径与失败契约）
 *      2026-10-22  rev2  能力边界订正（台账 A-049）：超界算例改用 65536 位边界，
 *                    并补「64 位不再是边界」的落地证据
 *============================================================================*/

#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Fixed.h"
#include "XMath/Arith/Rational.h"

#include <cstddef>
#include <cstdint>
#include <string>

#include "Framework/Assert.h"
#include "Framework/Case.h"

namespace {

/// 整型出参的哨兵值（04 篇 §6 锚点 1 指定）
constexpr int64_t kSentinel64 = 0x5A5A5A5A5A5A5A5ALL;

} /* namespace */

int XmTest_ArithNegPath_Run(void)
{
    xmt::Case c;

    /* ── 准备：一批真实的句柄（既作被测对象，也作句柄出参的哨兵）────────── */
    XmBigInt one = nullptr;
    XmBigInt big = nullptr;
    XmBigInt zero = nullptr;
    c.Status(XmBigInt_FromI64(1, &one), XM_OK, "准备：整数 1");
    c.Status(XmBigInt_FromI64(4611686018427387904LL, &big), XM_OK, "准备：2^62");
    c.Status(XmBigInt_FromI64(0, &zero), XM_OK, "准备：整数 0");
    XmRational half = nullptr;
    XmRational zeroRat = nullptr;
    c.Status(XmRational_FromInts(1, 2, &half), XM_OK, "准备：有理数 1/2");
    c.Status(XmRational_FromInts(0, 1, &zeroRat), XM_OK, "准备：有理数 0");
    XmFixed fx = nullptr;
    XmFixed fy = nullptr;
    XmFixed f8 = nullptr;
    c.Status(XmFixed_New(16, &fx), XM_OK, "准备：16 位小数定标数");
    c.Status(XmFixed_New(16, &fy), XM_OK, "准备：另一个 16 位小数定标数");
    c.Status(XmFixed_New(8, &f8), XM_OK, "准备：8 位小数定标数");

    /* ══ BigInt：空参数 ═══════════════════════════════════════════════════ */
    XmBigInt bigOut = one; /* 句柄哨兵：失败时必须仍是 one */
    c.Status(XmBigInt_Copy(nullptr, &bigOut), XM_BAD_PARAM, "BigInt_Copy 空源判坏参数");
    c.Check(bigOut == one, "BigInt_Copy 失败不写出参");
    c.Status(XmBigInt_Copy(one, nullptr), XM_BAD_PARAM, "BigInt_Copy 空出参判坏参数");
    c.Status(XmBigInt_FromI64(1, nullptr), XM_BAD_PARAM, "BigInt_FromI64 空出参判坏参数");
    c.Status(XmBigInt_FromU64(1u, nullptr), XM_BAD_PARAM, "BigInt_FromU64 空出参判坏参数");
    c.Status(XmBigInt_FromStr(nullptr, 10, &bigOut), XM_BAD_PARAM, "BigInt_FromStr 空串判坏参数");
    c.Check(bigOut == one, "BigInt_FromStr 失败不写出参");
    c.Status(XmBigInt_FromStr("1", 1, &bigOut), XM_BAD_PARAM, "BigInt_FromStr 进制过小判坏参数");
    c.Status(XmBigInt_FromStr("1", 37, &bigOut), XM_BAD_PARAM, "BigInt_FromStr 进制过大判坏参数");
    c.Status(XmBigInt_FromStr("12a", 10, &bigOut), XM_DOMAIN, "BigInt_FromStr 非法字符判值域外");
    c.Check(bigOut == one, "BigInt_FromStr 值域外不写出参");
    /* rev5 V2-001：空串从「值域外」改判「坏参数」（空串既非非法字符、也非「只有符号」
     *   ⇒ 属「参数脏」而非「数学上不存在」）—— 期望值变更，断言位保留（见报告「旧→新」对照）。 */
    c.Status(XmBigInt_FromStr("", 10, &bigOut), XM_BAD_PARAM, "BigInt_FromStr 空串内容判坏参数（V2-001）");
    c.Check(bigOut == one, "BigInt_FromStr 空串失败不写出参（V2-001）");
    c.Status(XmBigInt_FromStr("-", 10, &bigOut), XM_DOMAIN, "BigInt_FromStr 只有符号判值域外");
    /* 输入侧超能力边界（65536 位 ⇒ 65537 位即越界）：2^65536 = 0x1 + 16384 个 0 */
    {
        std::string overHex;
        overHex.push_back('1');
        overHex.append(16384u, '0');
        c.Status(XmBigInt_FromStr(overHex.c_str(), 16, &bigOut), XM_UNSUPPORTED,
                 "BigInt_FromStr 超能力边界判不支持");
        c.Check(bigOut == one, "BigInt_FromStr 不支持时不写出参");
    }

    int32_t i32 = 0;
    c.Status(XmBigInt_Sign(nullptr, &i32), XM_BAD_PARAM, "BigInt_Sign 空句柄判坏参数");
    c.Status(XmBigInt_Sign(one, nullptr), XM_BAD_PARAM, "BigInt_Sign 空出参判坏参数");
    c.Status(XmBigInt_IsZero(nullptr, &i32), XM_BAD_PARAM, "BigInt_IsZero 空句柄判坏参数");
    c.Status(XmBigInt_IsZero(one, nullptr), XM_BAD_PARAM, "BigInt_IsZero 空出参判坏参数");
    c.Status(XmBigInt_BitLength(nullptr, &i32), XM_BAD_PARAM, "BigInt_BitLength 空句柄判坏参数");
    c.Status(XmBigInt_BitLength(one, nullptr), XM_BAD_PARAM, "BigInt_BitLength 空出参判坏参数");
    c.Status(XmBigInt_MaxBits(nullptr), XM_BAD_PARAM, "BigInt_MaxBits 空出参判坏参数");

    int64_t i64 = kSentinel64;
    c.Status(XmBigInt_ToI64(nullptr, &i64), XM_BAD_PARAM, "BigInt_ToI64 空句柄判坏参数");
    c.Check(i64 == kSentinel64, "BigInt_ToI64 失败不写出参");
    c.Status(XmBigInt_ToI64(one, nullptr), XM_BAD_PARAM, "BigInt_ToI64 空出参判坏参数");
    uint64_t u64 = 0u;
    c.Status(XmBigInt_ToU64(nullptr, &u64), XM_BAD_PARAM, "BigInt_ToU64 空句柄判坏参数");
    c.Check(u64 == 0u, "BigInt_ToU64 失败不写出参");
    c.Status(XmBigInt_ToU64(one, nullptr), XM_BAD_PARAM, "BigInt_ToU64 空出参判坏参数");
    XmBigInt huge = nullptr;
    c.Status(XmBigInt_FromU64(0xFFFFFFFFFFFFFFFFULL, &huge), XM_OK, "准备：uint64 最大值");
    c.Status(XmBigInt_ToI64(huge, &i64), XM_NUMERIC, "BigInt_ToI64 超 int64 判数值失效");
    c.Check(i64 == kSentinel64, "BigInt_ToI64 溢出不写出参");
    c.Status(XmBigInt_ToU64(zero, &u64), XM_OK, "BigInt_ToU64 零可转换");
    c.Check(u64 == 0u, "BigInt_ToU64 零 = 0");

    /* ══ BigInt：算术负路径 ═══════════════════════════════════════════════ */
    c.Status(XmBigInt_Add(nullptr, one, &bigOut), XM_BAD_PARAM, "BigInt_Add 空左操作数判坏参数");
    c.Check(bigOut == one, "BigInt_Add 失败不写出参");
    c.Status(XmBigInt_Add(one, nullptr, &bigOut), XM_BAD_PARAM, "BigInt_Add 空右操作数判坏参数");
    c.Status(XmBigInt_Add(one, one, nullptr), XM_BAD_PARAM, "BigInt_Add 空出参判坏参数");
    c.Status(XmBigInt_Sub(nullptr, one, &bigOut), XM_BAD_PARAM, "BigInt_Sub 空左操作数判坏参数");
    c.Status(XmBigInt_Sub(one, one, nullptr), XM_BAD_PARAM, "BigInt_Sub 空出参判坏参数");
    c.Status(XmBigInt_Mul(nullptr, one, &bigOut), XM_BAD_PARAM, "BigInt_Mul 空左操作数判坏参数");
    c.Status(XmBigInt_Mul(one, one, nullptr), XM_BAD_PARAM, "BigInt_Mul 空出参判坏参数");
    c.Status(XmBigInt_Neg(nullptr, &bigOut), XM_BAD_PARAM, "BigInt_Neg 空句柄判坏参数");
    c.Check(bigOut == one, "BigInt_Neg 失败不写出参");
    c.Status(XmBigInt_Abs(nullptr, &bigOut), XM_BAD_PARAM, "BigInt_Abs 空句柄判坏参数");
    c.Status(XmBigInt_Pow(nullptr, 2u, &bigOut), XM_BAD_PARAM, "BigInt_Pow 空句柄判坏参数");
    c.Status(XmBigInt_Pow(one, 2u, nullptr), XM_BAD_PARAM, "BigInt_Pow 空出参判坏参数");
    c.Status(XmBigInt_Cmp(nullptr, one, &i32), XM_BAD_PARAM, "BigInt_Cmp 空左操作数判坏参数");
    c.Status(XmBigInt_Cmp(one, one, nullptr), XM_BAD_PARAM, "BigInt_Cmp 空出参判坏参数");

    /* 除零：值域外（XM_DOMAIN），不是数值失效 */
    c.Status(XmBigInt_Div(one, zero, &bigOut), XM_DOMAIN, "BigInt_Div 除零判值域外");
    c.Check(bigOut == one, "BigInt_Div 失败不写出参");
    c.Status(XmBigInt_Mod(one, zero, &bigOut), XM_DOMAIN, "BigInt_Mod 除零判值域外");
    c.Check(bigOut == one, "BigInt_Mod 失败不写出参");
    c.Status(XmBigInt_Div(one, nullptr, &bigOut), XM_BAD_PARAM, "BigInt_Div 空除数判坏参数");

    /* 运算侧溢出 = 算得动但溢出 ⇒ XM_NUMERIC（与输入侧 XM_UNSUPPORTED 可区分）
       ⚠ rev2（台账 A-049）：能力边界由 64 位上移到 65536 位 ⇒ 越界算例必须
       **真的**越过边界（2^65535 + 2^65535 = 2^65536 ⇒ 65537 位）。 */
    {
        std::string hexLimit;
        hexLimit.push_back('8');
        hexLimit.append(16383u, '0'); /* 2^65535：恰好 65536 位 */
        XmBigInt atLimit = nullptr;
        c.Status(XmBigInt_FromStr(hexLimit.c_str(), 16, &atLimit), XM_OK,
                 "准备：恰好 65536 位的整数");
        c.Status(XmBigInt_Add(atLimit, atLimit, &bigOut), XM_NUMERIC, "BigInt_Add 溢出判数值失效");
        c.Check(bigOut == one, "BigInt_Add 溢出不写出参");
        std::string hexHalf;
        hexHalf.push_back('1');
        hexHalf.append(8192u, '0'); /* 2^32768 */
        XmBigInt halfWide = nullptr;
        c.Status(XmBigInt_FromStr(hexHalf.c_str(), 16, &halfWide), XM_OK, "准备：2^32768");
        c.Status(XmBigInt_Mul(halfWide, halfWide, &bigOut), XM_NUMERIC, "BigInt_Mul 溢出判数值失效");
        c.Check(bigOut == one, "BigInt_Mul 溢出不写出参");
        c.Status(XmBigInt_Pow(halfWide, 2u, &bigOut), XM_NUMERIC, "BigInt_Pow 结果溢出判数值失效");
        c.Check(bigOut == one, "BigInt_Pow 溢出不写出参");
        XmBigInt_Release(halfWide);
        XmBigInt_Release(atLimit);
    }

    /* 64 位不再是能力边界：2^63 + 2^63 = 2^64 必须成功（多字内核的落地证据） */
    {
        XmBigInt half2 = nullptr;
        c.Status(XmBigInt_FromU64(1ULL << 63, &half2), XM_OK, "准备：2^63");
        XmBigInt sum64 = nullptr;
        c.Status(XmBigInt_Add(half2, half2, &sum64), XM_OK, "BigInt_Add 2^63+2^63 成功");
        int32_t bits64 = 0;
        if (sum64 != nullptr) {
            c.Status(XmBigInt_BitLength(sum64, &bits64), XM_OK, "取 2^64 的位长");
            c.Check(bits64 == 65, "2^63+2^63 的位长 = 65（已跨过 64 位）");
        }
        XmBigInt_Release(sum64);
        XmBigInt_Release(half2);
    }

    /* ══ BigInt：文本化两段式 ═══════════════════════════════════════════════ */
    size_t len = 12345u;
    c.Status(XmBigInt_ToStr(one, nullptr, 0u, nullptr), XM_BAD_PARAM, "BigInt_ToStr 空长度出参判坏参数");
    c.Status(XmBigInt_ToStr(nullptr, nullptr, 0u, &len), XM_BAD_PARAM, "BigInt_ToStr 空句柄判坏参数");
    c.Check(len == 12345u, "BigInt_ToStr 失败不写长度出参");
    c.Status(XmBigInt_ToStr(one, nullptr, 8u, &len), XM_BAD_PARAM, "BigInt_ToStr 空缓冲判坏参数");
    c.Check(len == 12345u, "BigInt_ToStr 空缓冲失败不写长度出参");
    char small[2] = {'\0', '\0'};
    len = 0u;
    c.Status(XmBigInt_ToStr(big, small, 1u, &len), XM_OVERFLOW, "BigInt_ToStr 容量不足判溢出");
    c.Check(len == 19u, "BigInt_ToStr 溢出写需求长度（2^62 的十进制为 19 位）");

    /* ══ Rational ═══════════════════════════════════════════════════════════ */
    XmRational rOut = half; /* 句柄哨兵 */
    c.Status(XmRational_Copy(nullptr, &rOut), XM_BAD_PARAM, "Rational_Copy 空源判坏参数");
    c.Check(rOut == half, "Rational_Copy 失败不写出参");
    c.Status(XmRational_Copy(half, nullptr), XM_BAD_PARAM, "Rational_Copy 空出参判坏参数");
    c.Status(XmRational_FromInts(1, 0, &rOut), XM_DOMAIN, "Rational_FromInts 分母为零判值域外");
    c.Check(rOut == half, "Rational_FromInts 失败不写出参");
    c.Status(XmRational_FromInts(1, 1, nullptr), XM_BAD_PARAM, "Rational_FromInts 空出参判坏参数");
    c.Status(XmRational_FromBigInts(nullptr, nullptr, &rOut), XM_BAD_PARAM,
             "Rational_FromBigInts 空句柄判坏参数");
    c.Status(XmRational_FromBigInts(one, zero, &rOut), XM_DOMAIN,
             "Rational_FromBigInts 零分母判值域外");
    c.Check(rOut == half, "Rational_FromBigInts 失败不写出参");
    XmBigInt bOut = one;
    c.Status(XmRational_NumDen(nullptr, &bOut, &bOut), XM_BAD_PARAM, "Rational_NumDen 空句柄判坏参数");
    c.Status(XmRational_NumDen(half, nullptr, &bOut), XM_BAD_PARAM, "Rational_NumDen 空出参判坏参数");
    c.Status(XmRational_Sign(nullptr, &i32), XM_BAD_PARAM, "Rational_Sign 空句柄判坏参数");
    c.Status(XmRational_IsZero(nullptr, &i32), XM_BAD_PARAM, "Rational_IsZero 空句柄判坏参数");
    c.Status(XmRational_Add(nullptr, half, &rOut), XM_BAD_PARAM, "Rational_Add 空左操作数判坏参数");
    c.Check(rOut == half, "Rational_Add 失败不写出参");
    c.Status(XmRational_Sub(half, half, nullptr), XM_BAD_PARAM, "Rational_Sub 空出参判坏参数");
    c.Status(XmRational_Mul(half, nullptr, &rOut), XM_BAD_PARAM, "Rational_Mul 空右操作数判坏参数");
    c.Status(XmRational_Neg(nullptr, &rOut), XM_BAD_PARAM, "Rational_Neg 空句柄判坏参数");
    c.Status(XmRational_Abs(nullptr, &rOut), XM_BAD_PARAM, "Rational_Abs 空句柄判坏参数");
    c.Status(XmRational_Cmp(nullptr, half, &i32), XM_BAD_PARAM, "Rational_Cmp 空左操作数判坏参数");
    c.Status(XmRational_Cmp(half, half, nullptr), XM_BAD_PARAM, "Rational_Cmp 空出参判坏参数");
    c.Status(XmRational_Div(half, zeroRat, &rOut), XM_DOMAIN, "Rational_Div 除以零判值域外");
    c.Check(rOut == half, "Rational_Div 失败不写出参");
    c.Status(XmRational_MaxBits(nullptr), XM_BAD_PARAM, "Rational_MaxBits 空出参判坏参数");
    c.Status(XmRational_FromStr(nullptr, &rOut), XM_BAD_PARAM, "Rational_FromStr 空串判坏参数");
    c.Check(rOut == half, "Rational_FromStr 失败不写出参");
    c.Status(XmRational_FromStr("1/0", &rOut), XM_DOMAIN, "Rational_FromStr 零分母判值域外");
    c.Status(XmRational_FromStr("1/2/3", &rOut), XM_DOMAIN, "Rational_FromStr 多分隔符判值域外");
    c.Status(XmRational_FromStr("abc", &rOut), XM_DOMAIN, "Rational_FromStr 非法字符判值域外");
    /* rev5 V2-002：空串从「值域外」改判「坏参数」（与 V2-001 同款）—— **新增断言**（此前无覆盖）。 */
    c.Status(XmRational_FromStr("", &rOut), XM_BAD_PARAM, "Rational_FromStr 空串内容判坏参数（V2-002）");
    c.Check(rOut == half, "Rational_FromStr 空串失败不写出参（V2-002）");
    len = 999u;
    c.Status(XmRational_ToStr(half, nullptr, 0u, nullptr), XM_BAD_PARAM, "Rational_ToStr 空长度判坏参数");
    c.Status(XmRational_ToStr(half, nullptr, 4u, &len), XM_BAD_PARAM, "Rational_ToStr 空缓冲判坏参数");
    c.Check(len == 999u, "Rational_ToStr 失败不写长度出参");
    char rsmall[2] = {'\0', '\0'};
    len = 0u;
    c.Status(XmRational_ToStr(half, rsmall, 1u, &len), XM_OVERFLOW, "Rational_ToStr 容量不足判溢出");
    c.Check(len == 3u, "Rational_ToStr 溢出写需求长度（1/2 共 3 字符）");

    /* ══ Fixed ══════════════════════════════════════════════════════════════ */
    XmFixed fOut = fx; /* 句柄哨兵 */
    c.Status(XmFixed_Copy(nullptr, &fOut), XM_BAD_PARAM, "Fixed_Copy 空源判坏参数");
    c.Check(fOut == fx, "Fixed_Copy 失败不写出参");
    c.Status(XmFixed_Copy(fx, nullptr), XM_BAD_PARAM, "Fixed_Copy 空出参判坏参数");
    c.Status(XmFixed_New(16, nullptr), XM_BAD_PARAM, "Fixed_New 空出参判坏参数");
    c.Status(XmFixed_New(-1, &fOut), XM_UNSUPPORTED, "Fixed_New 小数位为负判不支持");
    c.Check(fOut == fx, "Fixed_New 失败不写出参");
    c.Status(XmFixed_New(64, &fOut), XM_UNSUPPORTED, "Fixed_New 小数位过大判不支持");
    c.Status(XmFixed_FromI64(1, 16, nullptr), XM_BAD_PARAM, "Fixed_FromI64 空出参判坏参数");
    c.Status(XmFixed_FromI64(1, 64, &fOut), XM_UNSUPPORTED, "Fixed_FromI64 小数位过大判不支持");
    c.Status(XmFixed_FromI64(INT64_MAX, 16, &fOut), XM_NUMERIC, "Fixed_FromI64 缩放溢出判数值失效");
    c.Check(fOut == fx, "Fixed_FromI64 失败不写出参");
    c.Status(XmFixed_FromUnits(1, 16, nullptr), XM_BAD_PARAM, "Fixed_FromUnits 空出参判坏参数");
    c.Status(XmFixed_FromUnits(1, 64, &fOut), XM_UNSUPPORTED, "Fixed_FromUnits 小数位过大判不支持");
    c.Status(XmFixed_FromUnits(INT64_MIN, 0, &fOut), XM_NUMERIC,
             "Fixed_FromUnits 幅值超上限判数值失效（INT64_MIN 不可表示）");
    c.Check(fOut == fx, "Fixed_FromUnits 失败不写出参");
    c.Status(XmFixed_Units(nullptr, &i64), XM_BAD_PARAM, "Fixed_Units 空句柄判坏参数");
    c.Check(i64 == kSentinel64, "Fixed_Units 失败不写出参");
    c.Status(XmFixed_Units(fx, nullptr), XM_BAD_PARAM, "Fixed_Units 空出参判坏参数");
    c.Status(XmFixed_FracBits(nullptr, &i32), XM_BAD_PARAM, "Fixed_FracBits 空句柄判坏参数");
    c.Status(XmFixed_FracBits(fx, nullptr), XM_BAD_PARAM, "Fixed_FracBits 空出参判坏参数");
    c.Status(XmFixed_Sign(nullptr, &i32), XM_BAD_PARAM, "Fixed_Sign 空句柄判坏参数");
    c.Status(XmFixed_IsZero(nullptr, &i32), XM_BAD_PARAM, "Fixed_IsZero 空句柄判坏参数");
    c.Status(XmFixed_MaxFracBits(nullptr), XM_BAD_PARAM, "Fixed_MaxFracBits 空出参判坏参数");
    c.Status(XmFixed_Add(nullptr, fy, &fOut), XM_BAD_PARAM, "Fixed_Add 空左操作数判坏参数");
    c.Check(fOut == fx, "Fixed_Add 失败不写出参");
    c.Status(XmFixed_Add(fx, fy, nullptr), XM_BAD_PARAM, "Fixed_Add 空出参判坏参数");
    c.Status(XmFixed_Sub(fx, fy, nullptr), XM_BAD_PARAM, "Fixed_Sub 空出参判坏参数");
    c.Status(XmFixed_Mul(fx, nullptr, &fOut), XM_BAD_PARAM, "Fixed_Mul 空右操作数判坏参数");
    c.Status(XmFixed_Cmp(nullptr, fy, &i32), XM_BAD_PARAM, "Fixed_Cmp 空左操作数判坏参数");
    c.Status(XmFixed_Cmp(fx, fy, nullptr), XM_BAD_PARAM, "Fixed_Cmp 空出参判坏参数");
    c.Status(XmFixed_ToI64(nullptr, &i64), XM_BAD_PARAM, "Fixed_ToI64 空句柄判坏参数");
    c.Check(i64 == kSentinel64, "Fixed_ToI64 失败不写出参");
    c.Status(XmFixed_ToI64(fx, nullptr), XM_BAD_PARAM, "Fixed_ToI64 空出参判坏参数");

    /* 小数位不同的加减：参数不兼容 ⇒ XM_BAD_PARAM（本层不自带舍入模式） */
    c.Status(XmFixed_Add(fx, f8, &fOut), XM_BAD_PARAM, "Fixed_Add 小数位不同判坏参数");
    c.Check(fOut == fx, "Fixed_Add 小数位不同不写出参");
    c.Status(XmFixed_Sub(fx, f8, &fOut), XM_BAD_PARAM, "Fixed_Sub 小数位不同判坏参数");
    c.Check(fOut == fx, "Fixed_Sub 小数位不同不写出参");
    /* 乘法的小数位之和超出范围 ⇒ XM_UNSUPPORTED（32 + 32 = 64 > 63） */
    XmFixed f32a = nullptr;
    XmFixed f32b = nullptr;
    c.Status(XmFixed_New(32, &f32a), XM_OK, "准备：32 位小数定标数");
    c.Status(XmFixed_New(32, &f32b), XM_OK, "准备：另一个 32 位小数定标数");
    c.Status(XmFixed_Mul(f32a, f32b, &fOut), XM_UNSUPPORTED, "Fixed_Mul 小数位之和超界判不支持");
    c.Check(fOut == fx, "Fixed_Mul 失败不写出参");
    XmFixed_Release(f32b);
    XmFixed_Release(f32a);

    /* ══ 定长整数溢出契约（04 篇 §6 锚点 1..4）══════════════════════════════ */
    i64 = kSentinel64;
    c.Status(XmArith_AddI64(INT64_MAX, 1, &i64), XM_NUMERIC, "AddI64 溢出判数值失效");
    c.Check(i64 == kSentinel64, "AddI64 溢出时出参保持哨兵值不变");
    c.Status(XmArith_AddI64(1, 2, nullptr), XM_BAD_PARAM, "AddI64 空出参判坏参数");
    i64 = kSentinel64;
    c.Status(XmArith_SubI64(INT64_MIN, 1, &i64), XM_NUMERIC, "SubI64 溢出判数值失效");
    c.Check(i64 == kSentinel64, "SubI64 溢出时出参保持哨兵值不变");
    c.Status(XmArith_SubI64(1, 2, nullptr), XM_BAD_PARAM, "SubI64 空出参判坏参数");
    i64 = kSentinel64;
    c.Status(XmArith_MulI64(INT64_MIN, -1, &i64), XM_NUMERIC, "MulI64 溢出判数值失效");
    c.Check(i64 == kSentinel64, "MulI64 溢出时出参保持哨兵值不变");
    c.Status(XmArith_MulI64(1, 2, nullptr), XM_BAD_PARAM, "MulI64 空出参判坏参数");
    i64 = kSentinel64;
    c.Status(XmArith_DivI64(1, 0, &i64), XM_DOMAIN, "DivI64 除零判值域外");
    c.Check(i64 == kSentinel64, "DivI64 除零时出参保持哨兵值不变");
    c.Status(XmArith_DivI64(1, 2, nullptr), XM_BAD_PARAM, "DivI64 空出参判坏参数");
    i64 = kSentinel64;
    c.Status(XmArith_DivI64(INT64_MIN, -1, &i64), XM_NUMERIC, "DivI64 极值商溢出判数值失效");
    c.Check(i64 == kSentinel64, "DivI64 极值商溢出时出参保持哨兵值不变");

    /* ── 空指针安全：释放空句柄一律无操作，不崩溃 ───────────────────────── */
    c.Status(XmBigInt_Release(nullptr), XM_OK, "释放空整数句柄无操作");
    c.Status(XmRational_Release(nullptr), XM_OK, "释放空有理数句柄无操作");
    c.Status(XmFixed_Release(nullptr), XM_OK, "释放空定标数句柄无操作");

    /* ── 清理 ─────────────────────────────────────────────────────────────── */
    XmBigInt_Release(huge);
    XmBigInt_Release(big);
    XmBigInt_Release(zero);
    XmBigInt_Release(one);
    XmRational_Release(zeroRat);
    XmRational_Release(half);
    XmFixed_Release(f8);
    XmFixed_Release(fy);
    XmFixed_Release(fx);

    return c.Report("ArithNegPath");
}
