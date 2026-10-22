/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestConstants.cpp
 *  模块:   tests/Unit/Special（L7 特殊函数族）
 *  职责:   常量族（π / e / γ / Catalan / Glaisher）的负路径 / 位模式契约 /
 *          十进制串契约 / 确定性断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本套件不含 MPFR**：MPFR 参照在独立可执行文件里（`Reference/`）⇒ 主
 *      测试二进制零外部依赖。本套件负责**契约面**（位模式 / 版本化 / 只读串 /
 *      失败不写出参），逐点对账在 `Reference/TestSpecialRefAdv.cpp`。
 *
 *      **R2 参照路径 ≠ 被测路径**（11 篇 §4.16 的三件套精神）：
 *      - 被测路径：f64 视图是**写死的十六进制浮点字面量**（位模式唯一，ABI 门禁
 *        可直接记录）；十进制串是**离线高精度脚本**生成的静态只读存储。
 *      - 参照路径：MPFR 2048 位**现场算**（π / e / γ / Catalan 用 MPFR 内建常量；
 *        Glaisher 由 ζ′(2) 经函数方程导出）⇒ 一边"查表"、一边"现算"，两条路径
 *        互不依赖 ⇒ 能查出表里的抄写错误。
 *      ⇒ 本文件里的十进制串断言是**对公开文献里的常量真值**的断言（不抄库内的
 *        表）⇒ 抄错表会红；参照驱动里的十进制串断言是**对 MPFR 现算值**的断言。
 *
 *      **R3 位模式断言 = ABI 冻结**：公共面承诺 value 的位模式唯一 ⇒ 断言写成
 *      "逐位等于某个十六进制浮点字面量的位模式"（字面量 ⇒ 位模式无歧义）；
 *      任何改动都会红 ⇒ 位模式变更必须走契约变更流程。
 *
 *      **R4 structSize 是版本化机制**（22 篇 §2.1 / 23 篇 §4）：调用方必须填
 *      `sizeof(XmMathConst)`；不匹配 ⇒ XM_BAD_PARAM 且**不写出参** ⇒ 本文件
 *      用"预填哨兵 + 失败后逐字段核对"来断言失败路径没有写任何字段。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Special/Constants.h
 *  导出:   XmTest_SpecialConstants_Run
 *  不变量: ① 失败路径不写出参；② 同一常量两次查询返回**同一 digits 指针**；
 *          ③ value 的位模式与十进制串的有效数字相符
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第三批 —— 常量族测试）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/Constants.h"

#include <bit>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>

namespace {

/// 哨兵值：用于验证"失败路径不写出参"（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// 常量表的描述项：查询入口 + 期望位模式 + 期望十进制前缀
/// @note 期望位模式写成**十六进制浮点字面量**（位模式唯一、可直接抄进 ABI 记录）；
///       期望前缀是**公开文献里的常量真值**的前 36 位有效数字（**截断取前缀，不是
///       四舍五入**——前缀必须是串的连续开头）。
struct ConstSpec {
    const char* name;                       ///< 常量名（失败文本用）
    XmStatus (*query)(XmMathConst*);        ///< 查询入口
    double expected;                        ///< 期望的 f64 视图（十六进制浮点字面量）
    const char* prefix;                     ///< 期望的十进制真值前缀
};

/// 五个常量的规格表
/// @note 位模式来源：π = 0x1.921fb54442d18p+1、e = 0x1.5bf0a8b145769p+1、
///       γ = 0x1.2788cfc6fb619p−1、G = 0x1.d4f9713e8135dp−1、
///       A = 0x1.484d24f2fd873p+0（与公共头的写死值一致）。
const ConstSpec kSpecs[] = {
    {"pi", XmSpecial_ConstPi, 0x1.921fb54442d18p+1,
     "3.141592653589793238462643383279502884"},
    {"e", XmSpecial_ConstE, 0x1.5bf0a8b145769p+1,
     "2.718281828459045235360287471352662497"},
    {"euler-gamma", XmSpecial_ConstEuler, 0x1.2788cfc6fb619p-1,
     "0.577215664901532860606512090082402431"},
    {"catalan", XmSpecial_ConstCatalan, 0x1.d4f9713e8135dp-1,
     "0.915965594177219015054603514932384110"},
    {"glaisher", XmSpecial_ConstGlaisher, 0x1.484d24f2fd873p+0,
     "1.282427129100622636875342568869791727"},
};
constexpr int kSpecN = static_cast<int>(sizeof(kSpecs) / sizeof(kSpecs[0]));

/// 把结构体填成"哨兵状态"：用于验证失败路径不写任何字段
void FillSentinel(XmMathConst* c, uint32_t structSize)
{
    c->structSize = structSize;
    c->value = kSentinel;
    c->digits = nullptr;
    c->reserved[0] = 0xA5A5A5A5u;
    c->reserved[1] = 0x5A5A5A5Au;
}

/// 结构体是否仍处于哨兵状态（失败路径必须原样保留）
bool IsSentinel(const XmMathConst* c, uint32_t structSize)
{
    return (c->structSize == structSize) && (c->value == kSentinel) && (c->digits == nullptr) &&
           (c->reserved[0] == 0xA5A5A5A5u) && (c->reserved[1] == 0x5A5A5A5Au);
}

/// 十进制串的小数位数（有效数字位数 = 整数位 1 位 + 小数位数）
/// @return 小数位数；串格式非法（非数字 / 无小数点）时返回 −1
int FractionDigits(const char* s)
{
    if ((s == nullptr) || (s[0] == '\0')) {
        return -1;
    }
    int digits = 0;
    bool dot = false;
    for (const char* p = s; *p != '\0'; ++p) {
        if (*p == '.') {
            if (dot) {
                return -1;   /* 两个小数点 ⇒ 非法 */
            }
            dot = true;
            continue;
        }
        if ((*p < '0') || (*p > '9')) {
            return -1;       /* 非数字字符 ⇒ 非法 */
        }
        if (dot) {
            ++digits;
        }
    }
    return dot ? digits : -1;
}

/// 取十进制串的前 16 位有效数字（跳过整数位的前导 0 与小数点）
/// @note 小数位上的 0 **算有效数字**（"0.0577…" 的有效数字是 577…）
/// @return 取满 16 位返回 true
bool SigDigitsOfString(const char* s, char out[17])
{
    int n = 0;
    bool dot = false;
    bool intSeen = false;
    for (const char* p = s; (p != nullptr) && (*p != '\0') && (n < 16); ++p) {
        const char ch = *p;
        if (ch == '.') {
            dot = true;
            continue;
        }
        if ((ch < '0') || (ch > '9')) {
            break;
        }
        if (!dot) {
            if ((ch == '0') && !intSeen) {
                continue;   /* 整数位的前导 0（"0.xxx"）不算有效数字 */
            }
            intSeen = true;
        }
        out[n++] = ch;
    }
    out[n] = '\0';
    return (n == 16);
}

/// 取 double 的前 16 位有效数字（十进制串，不含符号与指数）
/// @note 用 `%.15e`（16 位有效数字，正确舍入）⇒ 前 15 位必然与真值一致，
///       第 16 位可能因 0.5 ulp 舍入而差 1（断言按 ±1 放行）。
bool SigDigitsOfValue(double v, char out[17])
{
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.15e", v);
    int n = 0;
    for (const char* p = buf; (*p != '\0') && (n < 16); ++p) {
        if ((*p >= '0') && (*p <= '9')) {
            out[n++] = *p;
        } else if ((*p == 'e') || (*p == 'E')) {
            break;
        }
    }
    out[n] = '\0';
    return (n == 16);
}

/// 负路径：空指针 / structSize 不匹配 ⇒ XM_BAD_PARAM，且**不写出参**
void RunNegPath(xmt::Case& c)
{
    const uint32_t kSize = static_cast<uint32_t>(sizeof(XmMathConst));

    for (int i = 0; i < kSpecN; ++i) {
        const ConstSpec& s = kSpecs[i];

        /* 空指针 */
        c.Status(s.query(nullptr), XM_BAD_PARAM, "常量查询空指针判坏参数");

        /* structSize 不匹配：小于 / 大于 / 为 0（三个最坏用例） */
        const uint32_t kBad[3] = {kSize - 1u, kSize + 1u, 0u};
        for (int b = 0; b < 3; ++b) {
            XmMathConst mc = {};
            FillSentinel(&mc, kBad[b]);
            char msg[128];
            std::snprintf(msg, sizeof msg, "%s 的 structSize=%u 判坏参数", s.name, kBad[b]);
            c.Status(s.query(&mc), XM_BAD_PARAM, msg);
            std::snprintf(msg, sizeof msg, "%s 的 structSize=%u 失败时不写出参", s.name, kBad[b]);
            c.Check(IsSentinel(&mc, kBad[b]), msg);
        }
    }
}

/// 位模式契约：f64 视图逐位等于期望值（ABI 冻结）
void RunBitPattern(xmt::Case& c)
{
    for (int i = 0; i < kSpecN; ++i) {
        const ConstSpec& s = kSpecs[i];
        XmMathConst mc = {};
        FillSentinel(&mc, static_cast<uint32_t>(sizeof(XmMathConst)));

        char msg[128];
        std::snprintf(msg, sizeof msg, "%s 查询成功", s.name);
        c.Status(s.query(&mc), XM_OK, msg);

        const uint64_t got = std::bit_cast<uint64_t>(mc.value);
        const uint64_t want = std::bit_cast<uint64_t>(s.expected);
        std::snprintf(msg, sizeof msg, "%s 的 f64 视图位模式逐位相等", s.name);
        c.Check(got == want, msg);
    }
}

/// 十进制串契约：格式合法 / 位数 ≥ 100 / 前缀与公开真值一致 / 与 f64 视图相符
void RunDigitsContract(xmt::Case& c)
{
    for (int i = 0; i < kSpecN; ++i) {
        const ConstSpec& s = kSpecs[i];
        XmMathConst mc = {};
        FillSentinel(&mc, static_cast<uint32_t>(sizeof(XmMathConst)));
        if (s.query(&mc) != XM_OK) {
            continue;
        }

        char msg[160];

        /* 串非空 */
        std::snprintf(msg, sizeof msg, "%s 的 digits 非空", s.name);
        c.Check(mc.digits != nullptr, msg);
        if (mc.digits == nullptr) {
            continue;
        }

        /* 格式合法（纯数字 + 一个小数点） */
        const int frac = FractionDigits(mc.digits);
        std::snprintf(msg, sizeof msg, "%s 的 digits 格式合法（纯数字 + 一个小数点）", s.name);
        c.Check(frac > 0, msg);

        /* 位数 ≥ 100（公共头承诺：≥ 100 位有效数字） */
        std::snprintf(msg, sizeof msg, "%s 的 digits 有效位数 >= 100（实测 %d 位小数）", s.name, frac);
        c.Check(frac >= 100, msg);

        /* 前缀与公开文献里的真值逐字符一致 */
        const size_t plen = std::strlen(s.prefix);
        std::snprintf(msg, sizeof msg, "%s 的 digits 前缀与常量真值一致", s.name);
        c.Check((std::strlen(mc.digits) >= plen) && (std::strncmp(mc.digits, s.prefix, plen) == 0), msg);

        /* f64 视图与十进制串相符：前 15 位有效数字必须一致，第 16 位允许 ±1 */
        char sigStr[17];
        char sigVal[17];
        if (SigDigitsOfString(mc.digits, sigStr) && SigDigitsOfValue(mc.value, sigVal)) {
            std::snprintf(msg, sizeof msg, "%s 的 f64 视图与十进制串前 15 位有效数字一致", s.name);
            c.Check(std::strncmp(sigStr, sigVal, 15) == 0, msg);
            const int d16 = std::abs(static_cast<int>(sigStr[15]) - static_cast<int>(sigVal[15]));
            std::snprintf(msg, sizeof msg, "%s 的 f64 视图与十进制串第 16 位有效数字相差 <= 1", s.name);
            c.Check(d16 <= 1, msg);
        } else {
            std::snprintf(msg, sizeof msg, "%s 的有效数字提取成功", s.name);
            c.Check(false, msg);
        }

        /* reserved[] 必须为 0（22 篇 §2.1 的布局稳定槽位） */
        std::snprintf(msg, sizeof msg, "%s 的 reserved[0] 为 0", s.name);
        c.Check(mc.reserved[0] == 0u, msg);
        std::snprintf(msg, sizeof msg, "%s 的 reserved[1] 为 0", s.name);
        c.Check(mc.reserved[1] == 0u, msg);
    }
}

/// 确定性：同一常量两次查询给出**同一 digits 指针**与**逐位相同的 value**
void RunDeterminism(xmt::Case& c)
{
    for (int i = 0; i < kSpecN; ++i) {
        const ConstSpec& s = kSpecs[i];
        XmMathConst a = {};
        XmMathConst b = {};
        FillSentinel(&a, static_cast<uint32_t>(sizeof(XmMathConst)));
        FillSentinel(&b, static_cast<uint32_t>(sizeof(XmMathConst)));

        char msg[128];
        std::snprintf(msg, sizeof msg, "%s 第一次查询成功", s.name);
        c.Status(s.query(&a), XM_OK, msg);
        std::snprintf(msg, sizeof msg, "%s 第二次查询成功", s.name);
        c.Status(s.query(&b), XM_OK, msg);

        std::snprintf(msg, sizeof msg, "%s 两次查询返回同一 digits 指针", s.name);
        c.Check(a.digits == b.digits, msg);
        std::snprintf(msg, sizeof msg, "%s 两次查询的 value 逐位相同", s.name);
        c.Check(std::bit_cast<uint64_t>(a.value) == std::bit_cast<uint64_t>(b.value), msg);
        std::snprintf(msg, sizeof msg, "%s 两次查询的 digits 串逐字符相同", s.name);
        c.Check((a.digits != nullptr) && (b.digits != nullptr) &&
                    (std::strcmp(a.digits, b.digits) == 0),
                msg);
    }
}

} /* namespace */

int XmTest_SpecialConstants_Run(void)
{
    xmt::Case c;
    RunNegPath(c);
    RunBitPattern(c);
    RunDigitsContract(c);
    RunDeterminism(c);
    return c.Report("SpecialConstants");
}
