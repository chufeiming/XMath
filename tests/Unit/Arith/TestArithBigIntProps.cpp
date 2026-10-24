/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestArithBigIntProps.cpp
 *  模块:   tests/Unit/Arith（L0 精确算术） / 大整数不变量套件
 *  职责:   多字大整数的代数不变量（结合律 / 分配律 / 规范化 / 符号对称）断言，
 *          以及「精确值 → double」转换底座的正确舍入判据（黄金表逐位对照）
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
 *
 *      **§12 段的「精确值 → double」用**独立参照**判正确舍入**：黄金表由
 *      **Python `fractions.Fraction` 的 `float()`**（CPython 对有理数 → double 用
 *      精确整数除法 + **正确舍入**）离线生成 ⇒ 参照的算法路径（有理数除法）与
 *      被测实现（整数取最高 53 位 + sticky 位 + 中点取偶）**完全不同** ⇒ 不是
 *      自证。复算命令（单条，落在 `build/wave/tmp/gen_golden.py` 的同一口径）：
 *          python3 -c "from fractions import Fraction; print(float(Fraction(2**53+1, 3)).hex())"
 *      黄金表里的输入写成**十六进制**串（喂 `XmBigInt_FromStr(s, 16, &v)`）⇒ 长串
 *      不越 120 列；期望值写成**十六进制位模式**⇒ 比的是**位**，不是浮点相等。
 *
 *      **§12 段的三条"反自证"设计**（为什么这几条断言有判别力）：① 黄金表里**故意
 *      放进朴素做法 `double(num)/double(den)` 与正确舍入**逐位不同**的行（1/(2^53+1)
 *      与一个 64 位分母的样例）⇒ 若实现偷懒走朴素路径，这两行当场红；② 相对误差
 *      用**纯整数判据**（把结果拆成 ±m·2^k 后比较 |A|·2^51 ≤ B）⇒ 没有浮点判据
 *      误差，也不复用被测的转换路径；③ 「零分配」用**注入失败分配器**实测 ⇒ 若转换
 *      路径偷偷分配过内存，它会返回 XM_OOM ⇒ 断言当场红。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、XMath/Arith/BigInt.h、
 *          XMath/Arith/Rational.h、XMath/Core/Mem.h
 *  导出:   XmTest_ArithBigIntProps_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-22  rev2  填充真实断言（台账 A-049 验收锚：多字规模上的代数律、
 *                    符号对称、整除往返、文本往返）
 *      2026-10-23  rev3  追加 §12 段「精确值 → double」断言：黄金表（Python
 *                    `fractions` 正确舍入）逐位对照 41 项 + 溢出与失败守值 +
 *                    零分配注入 + 判别力用例 + 相对误差整数判据
 *============================================================================*/
#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Rational.h"
#include "XMath/Core/Mem.h"

#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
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

/* ── 精确值 → double：位模式判据、哨兵与注入分配器 ────────────────────────── */

/// double 的位模式（黄金表逐位比对用；**不做浮点相等比较**）
uint64_t BitsOf(double v)
{
    return std::bit_cast<uint64_t>(v);
}

/// 出参的哨兵字节模式：`0xA5` ⇒ 与"全 0"可区分（能分辨"写了 0"与"根本没写"）
const unsigned char kSentinelByte = 0xA5u;

/// 哨兵 double 的位模式（8 个字节全填 0xA5）
constexpr uint64_t kSentinelBits = 0xA5A5A5A5A5A5A5A5ULL;

/// 2^-60（相对误差 × 2^60 的整数口径 ⇒ 换算回相对误差的标度）
constexpr double kTwoPowMinus60 = 8.673617379884035472e-19;

/// 2^-51（本层对有理数 → double 的相对误差契约上界）
constexpr double kTwoPowMinus51 = 4.4408920985006262e-16;

/// 把一块内存**逐字节**填成哨兵模式
void FillSentinel(void* dst, size_t bytes)
{
    std::memset(dst, static_cast<int>(kSentinelByte), bytes);
}

/// 伪随机 64 位数（xorshift64；与既有 MakeDec 同一状态机风格）
uint64_t NextU64(uint64_t& state)
{
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return state;
}

/// 最大公约数（欧几里得；判据侧自算，不问被测实现）
uint64_t GcdU64(uint64_t a, uint64_t b)
{
    while (b != 0ULL) {
        const uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

/* ── 注入分配器（造"任何分配都失败"的唯一手段）─────────────────────────────
 * Core 的分配器**可注入**（`XmMem_SetAllocator`）⇒ 注入一个"任何分配都失败"的
 * 分配器即可把"零分配"这条断言变成**可执行**的：若转换路径偷偷分配过内存，它
 * 就会返回 XM_OOM ⇒ 断言当场红。
 * ⚠ **分配器是进程级写**（Core 盒式头：切换前须保证无存活内存）⇒ 必须用 RAII
 *   守卫还原（不用裸 `if` ⇒ 断言失败时也不把失败分配器留在全局）。
 * ⚠ 策略开关放在**调用方的栈上**、经 `user` 传给分配器 ⇒ **无文件作用域可变状态**。
 */

/// 注入分配器的行为策略（只服务"任何分配都失败"这一种）
struct F64AllocPolicy {
    bool failAll; ///< true = 任何分配都失败
};

/// 注入的分配器：释放路径（size == 0）**照常放行**，分配路径一律失败
/// @note 释放必须放行：否则失败路径上"释放已分配的块"会变成泄漏（ASan 当场判红）。
void* F64TestAlloc(void* ptr, size_t size, void* user)
{
    const F64AllocPolicy* pol = static_cast<const F64AllocPolicy*>(user);
    if (size == 0u) {
        std::free(ptr);
        return nullptr;
    }
    if ((pol != nullptr) && pol->failAll) {
        return nullptr;
    }
    if (ptr != nullptr) {
        return std::realloc(ptr, size);
    }
    return std::malloc(size);
}

/// 分配器守卫：RAII ⇒ 离开作用域必还原（`XmMem_SetAllocator` 是进程级写）
class F64AllocGuard {
public:
    explicit F64AllocGuard(F64AllocPolicy& policy) : policy_(&policy)
    {
        XmMem_SetAllocator(&F64TestAlloc, policy_);
    }
    ~F64AllocGuard()
    {
        XmMem_SetAllocator(nullptr, nullptr); /* 还原默认分配器（并清掉 user 上下文） */
    }
    F64AllocGuard(const F64AllocGuard&) = delete;
    F64AllocGuard& operator=(F64AllocGuard&) = delete;

private:
    F64AllocPolicy* policy_;
};

/// 构造有理数（分子幅值 / 分母 / 符号）；失败返回 nullptr
XmRational MakeRat(uint64_t numMag, uint64_t den, bool neg)
{
    XmBigInt n = nullptr;
    XmBigInt d = nullptr;
    if (!XM_SUCCEEDED(XmBigInt_FromU64(numMag, &n))) {
        return nullptr;
    }
    if (!XM_SUCCEEDED(XmBigInt_FromU64(den, &d))) {
        XmBigInt_Release(n);
        return nullptr;
    }
    if (neg) {
        XmBigInt negN = nullptr;
        if (!XM_SUCCEEDED(XmBigInt_Neg(n, &negN))) {
            XmBigInt_Release(d);
            XmBigInt_Release(n);
            return nullptr;
        }
        XmBigInt_Release(n);
        n = negN;
    }
    XmRational r = nullptr;
    const XmStatus st = XmRational_FromBigInts(n, d, &r);
    XmBigInt_Release(d);
    XmBigInt_Release(n);
    return XM_SUCCEEDED(st) ? r : nullptr;
}

/* ── 黄金表（**正确舍入**；由 Python `fractions` 离线生成，见盒式头）───────── */

/// 大整数 → double 的黄金表项（输入是**十六进制**串）
struct GoldenBigInt {
    const char* hex;  ///< 十六进制输入（喂 `XmBigInt_FromStr(s, 16, &v)`）
    uint64_t bits;    ///< 期望的 double 位模式（正确舍入）
    const char* what; ///< 用例说明
};

/// 有理数 → double 的黄金表项
struct GoldenRational {
    uint64_t numMag;  ///< 分子幅值
    uint64_t den;     ///< 分母（恒 > 0）
    bool neg;         ///< 分子是否为负
    uint64_t bits;    ///< 期望的 double 位模式（正确舍入）
    uint64_t naive;   ///< **朴素做法** `double(num)/double(den)` 的位模式（判别力对照）
    const char* what; ///< 用例说明
};

/* 黄金表 ①：大整数 → double（正确舍入）。输入是**十六进制**串（喂 FromStr(s, 16)）。 */
const GoldenBigInt kGoldenBigInt[] = {
    {"0", 0x0000000000000000, "零 ⇒ +0.0（正零；位模式全 0，非 -0）"},
    {"1", 0x3FF0000000000000, "1"},
    {"-1", 0xBFF0000000000000, "-1"},
    {"2", 0x4000000000000000, "2"},
    {"3", 0x4008000000000000, "3"},
    {"a", 0x4024000000000000, "10"},
    {"-2", 0xC000000000000000, "-2"},
    {"-3", 0xC008000000000000, "-3"},
    {"-a", 0xC024000000000000, "-10"},
    {"20000000000000", 0x4340000000000000, "2^53（尾数恰 53 位 ⇒ 精确可表示）"},
    {"20000000000001", 0x4340000000000000, "2^53+1（恰在半 ulp 上 ⇒ 中点取偶 ⇒ 落到 2^53）"},
    {"20000000000002", 0x4340000000000001, "2^53+2（超过半 ulp ⇒ 进位）"},
    {"8000000000000000", 0x43E0000000000000, "2^63"},
    {"10000000000000000", 0x43F0000000000000, "2^64"},
    {"10000000000000000000000000", 0x4630000000000000, "2^100（跨 limb）"},
    {"10000000000000000000000001", 0x4630000000000000, "2^100+1（余数远小于半 ulp ⇒ 不进位）"},
    {"40000000000004", 0x4350000000000001, "2^54+4（ulp = 2 ⇒ 精确可表示）"},
    {"40000000000005", 0x4350000000000001, "2^54+5（半 ulp 之下 ⇒ 不进位）"},
    {"40000000000006", 0x4350000000000002, "2^54+6（恰在半 ulp 上且尾数为奇 ⇒ 中点取偶 ⇒ 进位）"},
    {"40000000000007", 0x4350000000000002, "2^54+7（超过半 ulp ⇒ 进位）"},
    {"-20000000000000", 0xC340000000000000, "-2^53"},
    {"-20000000000001", 0xC340000000000000, "-(2^53+1)（中点取偶 ⇒ 落到 -2^53）"},
    {"-40000000000006", 0xC350000000000002, "-(2^54+6)（负数的中点取偶 ⇒ 进位）"},
    {"-40000000000005", 0xC350000000000001, "-(2^54+5)（不进位）"},
    {
        "1000000000000000000000000000000000000000000000000000000000000000"
        "00000000000000000000000000000000000000000000000000000000000001",
        0x5F30000000000000, "2^500+1（多 limb 的大尾数）"},
    {
        "1000000000000000000000000000000000000000000000000000000000000000"
        "0000000000000000000000000000000000000000000000000000000000000000"
        "0000000000000000000000000000000000000000000000000000000000000000"
        "000000000000000000000000000000000000000000000000000075bcd15",
        0x7E70000000000000, "2^1000+123456789（多 limb 大尾数）"},
    {
        "8000000000000000000000000000000000000000000000000000000000000000"
        "0000000000000000000000000000000000000000000000000000000000000000"
        "0000000000000000000000000000000000000000000000000000000000000000"
        "0000000000000000000000000000000000000000000000000000000000000000",
        0x7FE0000000000000, "2^1023（E = 1023 ⇒ 规格化上界附近）"},
    {
        "fffffffffffff800000000000000000000000000000000000000000000000000"
        "0000000000000000000000000000000000000000000000000000000000000000"
        "0000000000000000000000000000000000000000000000000000000000000000"
        "0000000000000000000000000000000000000000000000000000000000000000",
        0x7FEFFFFFFFFFFFFF, "DBL_MAX 本身（= (2^53-1)·2^971）"},
    {
        "fffffffffffff800000000000000000000000000000000000000000000000000"
        "0000000000000000000000000000000000000000000000000000000000000000"
        "0000000000000000000000000000000000000000000000000000000000000000"
        "0000000000000000000000000000000000000000000000000000000000000001",
        0x7FEFFFFFFFFFFFFF, "DBL_MAX+1（超过半 ulp ⇒ 舍入到 DBL_MAX，不溢出）"},
};

/* 溢出用例：正确舍入后不是有限 double ⇒ XM_DOMAIN 且不写出参。 */
const GoldenBigInt kGoldenOverflow[] = {
    {
        "1000000000000000000000000000000000000000000000000000000000000000"
        "0000000000000000000000000000000000000000000000000000000000000000"
        "0000000000000000000000000000000000000000000000000000000000000000"
        "0000000000000000000000000000000000000000000000000000000000000000"
        "0",
        0ULL, "2^1024（超出 DBL_MAX ⇒ 溢出 ⇒ XM_DOMAIN）"},
    {
        "ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff"
        "ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff"
        "ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff"
        "ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff",
        0ULL, "2^1024-1（舍入到 2^1024 ⇒ 溢出 ⇒ XM_DOMAIN）"},
};

/* 黄金表 ②：有理数 → double（正确舍入）。naive 列是 `double(num)/double(den)` 的结果。 */
const GoldenRational kGoldenRational[] = {
    {0ULL, 1ULL, false, 0x0000000000000000, 0x0000000000000000, "零 ⇒ +0.0（正零）"},
    {1ULL, 1ULL, false, 0x3FF0000000000000, 0x3FF0000000000000, "1（精确）"},
    {1ULL, 2ULL, false, 0x3FE0000000000000, 0x3FE0000000000000, "1/2（精确）"},
    {1ULL, 3ULL, false, 0x3FD5555555555555, 0x3FD5555555555555, "1/3"},
    {2ULL, 7ULL, false, 0x3FD2492492492492, 0x3FD2492492492492, "2/7"},
    {1ULL, 3ULL, true, 0xBFD5555555555555, 0xBFD5555555555555, "-1/3"},
    {7ULL, 5ULL, true, 0xBFF6666666666666, 0xBFF6666666666666, "-7/5"},
    {1ULL, 9007199254740993ULL, false, 0x3C9FFFFFFFFFFFFF, 0x3CA0000000000000,
     "1/(2^53+1)【判别力】朴素做法给 0x3CA0000000000000，正确舍入给 0x3C9FFFFFFFFFFFFF"},
    {1ULL, 18446744073709551615ULL, false, 0x3BF0000000000000, 0x3BF0000000000000,
     "1/(2^64-1)：分母取到本层幅值边界"},
    {18446744073709551615ULL, 9223372036854775809ULL, false, 0x4000000000000000, 0x4000000000000000,
     "(2^64-1)/(2^63+1)"},
    {10574288274960901979ULL, 6507664784821727613ULL, false, 0x3FF9FF9486D20937, 0x3FF9FF9486D20938,
     "【判别力·64 位分母】朴素做法给 0x3FF9FF9486D20938，正确舍入给 0x3FF9FF9486D20937"},
    {9007199254740993ULL, 1ULL, false, 0x4340000000000000, 0x4340000000000000,
     "2^53+1（分子越过 53 位 ⇒ 中点取偶 ⇒ 落到 2^53）"},
};

/**
 * 精确相对误差的**整数判据**：rel ≤ 2^-51 ⟺ |A|·2^51 ≤ B
 * @param[in]  pMag  分子幅值（正）
 * @param[in]  den   分母（正）
 * @param[in]  out   被测结果
 * @param[out] relQ60 相对误差 × 2^60 的整数部分（报告用；可为 nullptr）
 * @return true = 相对误差 ≤ 2^-51
 * @note `out` 被拆成 ±m·2^k（**精确**，来自位模式）⇒ |out·den − p| 的精确分数是
 *       |A|/B（k ≥ 0 时 A = m·den·2^k − p、B = p；k < 0 时 A = m·den − p·2^(−k)、
 *       B = p·2^(−k)）⇒ 判据是**纯整数比较** ⇒ 无浮点判据误差。
 * @note 算术用**库自己的精确整数运算**（Mul/Sub/Pow/Cmp/Div）⇒ **不复用**被测的
 *       转换路径（不是自证）；主判据仍是 Python `fractions` 生成的黄金表。
 */
bool RelErrLe2Pow51(uint64_t pMag, uint64_t den, double out, uint64_t* relQ60)
{
    const uint64_t u = BitsOf(out);
    const uint64_t expoField = (u >> 52) & 0x7FFULL;
    if ((expoField == 0ULL) || (expoField == 0x7FFULL)) {
        return false; /* 次正规 / 非有限：不在本判据的适用域内（另有断言覆盖） */
    }
    const uint64_t mant = (u & 0xFFFFFFFFFFFFFULL) | (1ULL << 52);
    const int32_t k = static_cast<int32_t>(expoField) - 1023 - 52;
    XmBigInt m = nullptr;
    XmBigInt q = nullptr;
    XmBigInt p = nullptr;
    XmBigInt two = nullptr;
    XmBigInt twoBase = nullptr;
    XmBigInt mq = nullptr;
    XmBigInt scaled = nullptr;
    XmBigInt a = nullptr;
    XmBigInt absA = nullptr;
    XmBigInt lhs = nullptr;
    XmBigInt rhs = nullptr;
    XmBigInt two51 = nullptr;
    XmBigInt two60 = nullptr;
    XmBigInt quot = nullptr;
    /* 统一清理：每条失败路径都走这里（不漏释放 ⇒ ASan 干净） */
    const auto cleanup = [&]() {
        XmBigInt_Release(quot);
        XmBigInt_Release(two60);
        XmBigInt_Release(two51);
        XmBigInt_Release(lhs);
        XmBigInt_Release(rhs);
        XmBigInt_Release(absA);
        XmBigInt_Release(a);
        XmBigInt_Release(scaled);
        XmBigInt_Release(mq);
        XmBigInt_Release(two);
        XmBigInt_Release(twoBase);
        XmBigInt_Release(p);
        XmBigInt_Release(q);
        XmBigInt_Release(m);
    };
    bool ok = false;
    if (!XM_SUCCEEDED(XmBigInt_FromU64(mant, &m)) ||
        !XM_SUCCEEDED(XmBigInt_FromU64(den, &q)) ||
        !XM_SUCCEEDED(XmBigInt_FromU64(pMag, &p)) ||
        !XM_SUCCEEDED(XmBigInt_FromU64(2ULL, &twoBase)) ||
        !XM_SUCCEEDED(XmBigInt_Pow(twoBase, (k >= 0) ? static_cast<uint32_t>(k)
                                                     : static_cast<uint32_t>(-k), &two))) {
        cleanup();
        return false;
    }
    if (!XM_SUCCEEDED(XmBigInt_Mul(m, q, &mq))) {
        cleanup();
        return false;
    }
    if (k >= 0) {
        if (!XM_SUCCEEDED(XmBigInt_Mul(mq, two, &scaled)) ||
            !XM_SUCCEEDED(XmBigInt_Sub(scaled, p, &a)) ||
            !XM_SUCCEEDED(XmBigInt_Copy(p, &rhs))) {
            cleanup();
            return false;
        }
    } else {
        if (!XM_SUCCEEDED(XmBigInt_Mul(p, two, &scaled)) ||
            !XM_SUCCEEDED(XmBigInt_Sub(mq, scaled, &a)) ||
            !XM_SUCCEEDED(XmBigInt_Copy(scaled, &rhs))) {
            cleanup();
            return false;
        }
    }
    if (!XM_SUCCEEDED(XmBigInt_Abs(a, &absA)) ||
        !XM_SUCCEEDED(XmBigInt_Pow(twoBase, 51u, &two51)) ||
        !XM_SUCCEEDED(XmBigInt_Mul(absA, two51, &lhs))) {
        cleanup();
        return false;
    }
    {
        int32_t cmp = 1;
        if (!XM_SUCCEEDED(XmBigInt_Cmp(lhs, rhs, &cmp))) {
            cleanup();
            return false;
        }
        ok = (cmp <= 0);
    }
    if (relQ60 != nullptr) {
        uint64_t q60 = 0ULL;
        XmBigInt lhs60 = nullptr;
        if (XM_SUCCEEDED(XmBigInt_Pow(twoBase, 60u, &two60)) &&
            XM_SUCCEEDED(XmBigInt_Mul(absA, two60, &lhs60)) &&
            XM_SUCCEEDED(XmBigInt_Div(lhs60, rhs, &quot))) {
            if (XM_SUCCEEDED(XmBigInt_ToU64(quot, &q60))) {
                *relQ60 = q60;
            }
        }
        XmBigInt_Release(lhs60); /* 出参是新建句柄 ⇒ 本层不释放旧句柄 ⇒ 这里必须自己释放 */
    }
    cleanup();
    return ok;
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

    /* ══ 12. 精确值 → double：正确舍入（黄金表逐位对照）══════════════════ */
    /* 12.1 大整数：黄金表逐项**逐位**比对（参照 = Python `fractions` 的正确舍入） */
    {
        char msg[256];
        for (const GoldenBigInt& g : kGoldenBigInt) {
            XmBigInt v = MakeInt(g.hex, 16);
            double out = 0.0;
            bool ok = false;
            if (v != nullptr) {
                XmErrBound err = {0.0, 0.0};
                const XmStatus st = XmBigInt_ToDouble(v, &out, &err);
                ok = XM_SUCCEEDED(st) && (BitsOf(out) == g.bits);
                XmBigInt_Release(v);
            }
            std::snprintf(msg, sizeof msg, "大整数 0x%s → double 与黄金表**逐位相同**（%s）", g.hex,
                          g.what);
            c.Check(ok, msg);
        }
    }

    /* 12.2 溢出：正确舍入后不是有限 double ⇒ XM_DOMAIN，且**不写出参** */
    {
        char msg[256];
        for (const GoldenBigInt& g : kGoldenOverflow) {
            XmBigInt v = MakeInt(g.hex, 16);
            double out = 0.0;
            FillSentinel(&out, sizeof out);
            XmStatus st = XM_BAD_PARAM;
            if (v != nullptr) {
                XmErrBound err = {0.0, 0.0};
                st = XmBigInt_ToDouble(v, &out, &err);
                XmBigInt_Release(v);
            }
            std::snprintf(msg, sizeof msg, "大整数 0x%s 溢出 ⇒ XM_DOMAIN（%s）", g.hex, g.what);
            c.Status(st, XM_DOMAIN, msg);
            std::snprintf(msg, sizeof msg, "大整数 0x%s 溢出时**不写出参**（哨兵位模式不变）", g.hex);
            c.Check(BitsOf(out) == kSentinelBits, msg);
        }
    }

    /* 12.3 非法入参 ⇒ XM_BAD_PARAM，且**不写出参**（字节级守值） */
    {
        XmBigInt v = MakeInt("a", 16);
        double out = 0.0;
        FillSentinel(&out, sizeof out);
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigInt_ToDouble(nullptr, &out, &err), XM_BAD_PARAM, "空句柄 ⇒ XM_BAD_PARAM");
        c.Check(BitsOf(out) == kSentinelBits, "空句柄时**不写出参**（哨兵位模式不变）");
        FillSentinel(&out, sizeof out);
        c.Status(XmBigInt_ToDouble(v, nullptr, &err), XM_BAD_PARAM, "空出参 ⇒ XM_BAD_PARAM");
        c.Check(BitsOf(out) == kSentinelBits, "空出参时**不写出参**（哨兵位模式不变）");
        XmBigInt_Release(v);
    }

    /* 12.4 交叉一致性：int64 精确可表示时，(double)ToI64 与 ToDouble 必须**逐位相同** */
    {
        const char* const kI64Cases[] = {"0",     "1",           "-1",
                                         "7",     "-7",          "3b9aca00",
                                         "1fffffffffffff", "20000000000000", "1b69b4bacd05f15"};
        char msg[192];
        for (const char* h : kI64Cases) {
            XmBigInt v = MakeInt(h, 16);
            int64_t i64 = 0;
            double out = 0.0;
            bool ok = false;
            XmErrBound err = {0.0, 0.0};
            if ((v != nullptr) && XM_SUCCEEDED(XmBigInt_ToI64(v, &i64)) &&
                XM_SUCCEEDED(XmBigInt_ToDouble(v, &out, &err))) {
                ok = (BitsOf(out) == BitsOf(static_cast<double>(i64)));
            }
            std::snprintf(msg, sizeof msg,
                          "ToI64 与 ToDouble 在 0x%s 上**逐位相同**（两侧都是同一整数的**正确舍入** ⇒ "
                          "必须相等；超过 2^53 时相对差为 0 ≤ 2^-52）",
                          h);
            c.Check(ok, msg);
            XmBigInt_Release(v);
        }
    }

    /* 12.5 确定性：同一输入连续两次调用 ⇒ 位模式完全相同（03 篇 §6） */
    {
        XmBigInt v = MakeInt("40000000000006", 16);
        double a = 0.0;
        double b = 0.0;
        XmErrBound err = {0.0, 0.0};
        const XmStatus stA = XmBigInt_ToDouble(v, &a, &err);
        const XmStatus stB = XmBigInt_ToDouble(v, &b, &err);
        c.Check(XM_SUCCEEDED(stA) && XM_SUCCEEDED(stB) && (BitsOf(a) == BitsOf(b)),
                "ToDouble 连续两次调用位模式**完全相同**（03 篇 §6 确定性）");
        XmBigInt_Release(v);
    }

    /* 12.6 零分配：注入"任何分配都失败"的分配器 ⇒ 转换仍必须成功 */
    {
        XmBigInt v = MakeInt("20000000000001", 16);
        XmRational r = MakeRat(1ULL, 3ULL, false);
        F64AllocPolicy policy;
        policy.failAll = true;
        double out = 0.0;
        XmStatus stBig = XM_BAD_PARAM;
        XmStatus stRat = XM_BAD_PARAM;
        {
            const F64AllocGuard guard(policy);
            XmErrBound err = {0.0, 0.0};
            stBig = XmBigInt_ToDouble(v, &out, &err);
            stRat = XmRational_ToDouble(r, &out, &err);
        }
        c.Status(stBig, XM_OK,
                 "注入失败分配器后 ToDouble 仍返回 XM_OK ⇒ **零分配**（公共面因此不承诺 XM_OOM）");
        c.Status(stRat, XM_OK,
                 "注入失败分配器后 Rational_ToDouble 仍返回 XM_OK ⇒ **零分配**（无 XM_OOM 路径）");
        XmBigInt_Release(v);
        XmRational_Release(r);
    }

    /* 12.7 有理数：黄金表逐项**逐位**比对（参照 = Python `fractions` 的正确舍入） */
    {
        char msg[256];
        for (const GoldenRational& g : kGoldenRational) {
            XmRational r = MakeRat(g.numMag, g.den, g.neg);
            double out = 0.0;
            bool ok = false;
            if (r != nullptr) {
                XmErrBound err = {0.0, 0.0};
                const XmStatus st = XmRational_ToDouble(r, &out, &err);
                ok = XM_SUCCEEDED(st) && (BitsOf(out) == g.bits);
                XmRational_Release(r);
            }
            std::snprintf(msg, sizeof msg, "有理数 %s%llu/%llu → double 与黄金表**逐位相同**（%s）",
                          g.neg ? "-" : "", static_cast<unsigned long long>(g.numMag),
                          static_cast<unsigned long long>(g.den), g.what);
            c.Check(ok, msg);
        }
    }

    /* 12.8 判别力：朴素做法与正确舍入**逐位不同**的用例必须在册且必须走对 */
    {
        int32_t discriminating = 0;
        for (const GoldenRational& g : kGoldenRational) {
            if (g.naive != g.bits) {
                ++discriminating;
            }
        }
        c.Check(discriminating >= 2, "黄金表里至少 2 行**朴素做法与正确舍入逐位不同**（判别力在册）");
        /* 64 位分母的判别力用例：朴素做法给 0x3FF9FF9486D20938，正确舍入给 0x3FF9FF9486D20937 */
        XmRational r = MakeRat(10574288274960901979ULL, 6507664784821727613ULL, false);
        double out = 0.0;
        bool ok = false;
        if (r != nullptr) {
            XmErrBound err = {0.0, 0.0};
            const XmStatus st = XmRational_ToDouble(r, &out, &err);
            ok = XM_SUCCEEDED(st) && (BitsOf(out) == 0x3FF9FF9486D20937ULL) &&
                 (BitsOf(out) != 0x3FF9FF9486D20938ULL);
            XmRational_Release(r);
        }
        c.Check(ok,
                 "64 位分母的判别力用例：实现给**正确舍入** 0x3FF9FF9486D20937（朴素做法给 "
                 "0x3FF9FF9486D20938）");
    }

    /* 12.9 有理数的实测相对误差（**整数判据**，覆盖 64 位幅值边界） */
    {
        int32_t violations = 0;
        int32_t samples = 0;
        uint64_t worstQ60 = 0ULL;
        for (int32_t i = 0; i < 1000; ++i) {
            uint64_t p = (NextU64(state) >> 1) | 1ULL;
            uint64_t q = (NextU64(state) >> 1) | 1ULL;
            if (GcdU64(p, q) != 1ULL) {
                --i; /* 只取互素对（规约后的有理数形态） */
                continue;
            }
            const bool neg = (NextU64(state) & 1ULL) != 0ULL;
            XmRational r = MakeRat(p, q, neg);
            double out = 0.0;
            if (r == nullptr) {
                continue;
            }
            ++samples;
            XmErrBound err = {0.0, 0.0};
            const XmStatus st = XmRational_ToDouble(r, &out, &err);
            uint64_t relQ60 = 0ULL;
            if (!XM_SUCCEEDED(st) || !RelErrLe2Pow51(p, q, out, &relQ60)) {
                ++violations;
            }
            if (relQ60 > worstQ60) {
                worstQ60 = relQ60;
            }
            XmRational_Release(r);
        }
        c.Check(samples == 1000, "有理数 → double 的误差样本取满 1000 组（判据面未被裁剪）");
        c.Check(violations == 0, "有理数 → double 的实测相对误差全部 ≤ 2^-51（1000 组随机互素对）");
        const double worstRel = static_cast<double>(worstQ60) * kTwoPowMinus60; /* × 2^-60 */
        c.Near("有理数 → double 的实测最坏相对误差 ≤ 2^-51（绝对上界）", worstRel, 0.0,
               kTwoPowMinus51,
               "契约上界 2^-51 = 4.4408920985006262e-16（Rational.h 的 @note）；实测最坏由本套件 "
               "1000 组随机互素对的整数判据给出");
    }

    /* 12.10 有理数的零与负号：位模式判定（**不是**浮点相等比较） */
    {
        XmRational z = MakeRat(0ULL, 1ULL, false);
        double out = 0.0;
        bool okZero = false;
        if (z != nullptr) {
            XmErrBound err = {0.0, 0.0};
            const XmStatus st = XmRational_ToDouble(z, &out, &err);
            okZero = XM_SUCCEEDED(st) && (BitsOf(out) == 0ULL); /* 正零：位模式全 0 */
            XmRational_Release(z);
        }
        c.Check(okZero, "有理数 0/1 → **+0.0**（位模式 0x0000000000000000，不是 -0.0）");
        XmRational neg = MakeRat(1ULL, 3ULL, true);
        double nout = 0.0;
        bool okNeg = false;
        if (neg != nullptr) {
            XmErrBound err = {0.0, 0.0};
            const XmStatus st = XmRational_ToDouble(neg, &nout, &err);
            okNeg = XM_SUCCEEDED(st) && (BitsOf(nout) == 0xBFD5555555555555ULL); /* 符号位为 1 */
            XmRational_Release(neg);
        }
        c.Check(okNeg, "有理数 -1/3 → 符号位为 1（位模式 0xBFD5555555555555）");
    }

    /* 12.11 有理数的非法入参 ⇒ XM_BAD_PARAM，且**不写出参** */
    {
        XmRational r = MakeRat(1ULL, 3ULL, false);
        double out = 0.0;
        FillSentinel(&out, sizeof out);
        XmErrBound err = {0.0, 0.0};
        c.Status(XmRational_ToDouble(nullptr, &out, &err), XM_BAD_PARAM, "空句柄 ⇒ XM_BAD_PARAM");
        c.Check(BitsOf(out) == kSentinelBits, "空句柄时**不写出参**（哨兵位模式不变）");
        FillSentinel(&out, sizeof out);
        c.Status(XmRational_ToDouble(r, nullptr, &err), XM_BAD_PARAM, "空出参 ⇒ XM_BAD_PARAM");
        c.Check(BitsOf(out) == kSentinelBits, "空出参时**不写出参**（哨兵位模式不变）");
        XmRational_Release(r);
    }

    /* 12.12 能力边界的诚实登记：1/10^400 与 10^400/1 **构造不出来** */
    {
        /* 本层的有理数幅值边界是「分子/分母各 ≤ 64 位」⇒ 10^400（1330 位）超界 ⇒
           构造入口即拒（XM_UNSUPPORTED）⇒ 上溢 / 下溢两条 XM_DOMAIN 分支在**当前**
           能力边界下**不可达**（04 篇 §5「未覆盖」的诚实登记）。 */
        std::string big(400u, '0');
        big[0] = '1';
        const std::string frac = "1/" + big;
        const std::string over = big + "/1";
        XmRational r = nullptr;
        c.Status(XmRational_FromStr(frac.c_str(), &r), XM_UNSUPPORTED,
                 "1/10^400 超有理数幅值边界 ⇒ 构造即拒（XM_UNSUPPORTED）");
        c.Status(XmRational_FromStr(over.c_str(), &r), XM_UNSUPPORTED,
                 "10^400/1 超有理数幅值边界 ⇒ 构造即拒（XM_UNSUPPORTED）");
        XmRational_Release(r); /* 失败不写出参 ⇒ r 仍是空句柄（释放是空操作） */
    }

    /* ══ 13. V2-001 / V2-002：空串的状态码归类（**坏参数**，不是值域外）═════ */
    /* 契约：`include/XMath/Arith/BigInt.h` 的 `@retval XM_BAD_PARAM s 为空…`
     *   与 `include/XMath/Arith/Rational.h` 的 `@retval XM_BAD_PARAM s 为空…`
     *   ⇒ 空串**既不是**非法数字字符、**也不是**「只有符号没有数字」⇒ 属
     *   `XM_BAD_PARAM`（参数脏了）而非 `XM_DOMAIN`（数学上不存在）。
     *   理由（03 篇 §5.1 的区分意图）：调用方若按 `XM_DOMAIN` 分支处理空串，
     *   会把**数据问题**误判成**数学问题**。 */
    {
        XmBigInt v = nullptr;
        c.Status(XmBigInt_FromStr("", 10, &v), XM_BAD_PARAM, "空串 ⇒ XM_BAD_PARAM（V2-001）");
        c.Check(v == nullptr, "空串失败**不写出参**（句柄仍为空）");

        /* 「只有符号没有数字」与空串是**两回事** ⇒ 前者仍判 XM_DOMAIN */
        XmBigInt signOnly = nullptr;
        c.Status(XmBigInt_FromStr("+", 10, &signOnly), XM_DOMAIN,
                 "只有符号没有数字 ⇒ XM_DOMAIN（与空串的归类不同）");
        XmBigInt_Release(signOnly);

        XmRational r = nullptr;
        c.Status(XmRational_FromStr("", &r), XM_BAD_PARAM, "空串 ⇒ XM_BAD_PARAM（V2-002）");
        c.Check(r == nullptr, "空串失败**不写出参**（句柄仍为空）");
        XmRational_Release(r);
    }

    /* ══ 14. V2-003：「精确」的判据 = **有效位长** ≤ 53（充要）════════════ */
    /* 旧的并列两条表述（`|v| ≤ 2^53` 与 `L ≤ 53`）在 `v = ±2^53` 处分岔，且**各自
     *   都不成立**：`|v| ≤ 2^53` 不充分（`3·2^52` 精确可表示却大于 2^53）也不必要
     *   （`2^54` 精确可表示）；`L ≤ 53` 漏掉一整类精确值（`2^53`、`2^54`、
     *   `3·2^52`、`5·2^52` …）。f64 有 53 位有效尾数 ⇒ 「整数能在 f64 中精确表示」
     *   ⟺「剥掉尾随零后的有效位长 ≤ 53」⇒ 本块逐点断言该充要判据。 */
    {
        struct ExactCase {
            const char* hex;
            double expect;   ///< 期望的 double（十六进制浮点字面量 ⇒ 逐位精确）
            const char* what;
        };
        /* 有效位 ≤ 53 ⇒ 精确可表示 ⇒ err = {0, 0} */
        const ExactCase exactCases[] = {
            {"1FFFFFFFFFFFFF", 0x1.fffffffffffffp+52, "2^53−1"},
            {"20000000000000", 0x1p+53, "2^53"},
            {"30000000000000", 0x1.8p+53, "3·2^52"},
            {"40000000000000", 0x1p+54, "2^54"},
            {"50000000000000", 0x1.4p+54, "5·2^52"},
            {"60000000000000", 0x1.8p+54, "2^54+2^52"},
            /* ⚠ **非回文的奇数部分**（1953125 = 0x1DCD65）：必须用它才能暴露
             *   「奇数部分提取时位序颠倒」这类缺陷（1、3、5 是回文 ⇒ 恰好看不出来） */
            {"3B9ACA00", 1.0e9, "10^9（奇数部分 1953125，非回文）"},
        };
        char msg[192];
        for (const ExactCase& ec : exactCases) {
            XmBigInt v = MakeInt(ec.hex, 16);
            double out = 0.0;
            XmErrBound err = {0.0, 0.0};
            const XmStatus st = (v != nullptr) ? XmBigInt_ToDouble(v, &out, &err) : XM_OOM;
            c.Status(st, XM_OK, "精确点转换成功");
            std::snprintf(msg, sizeof msg, "%s → double 的值逐位正确", ec.what);
            c.Check(BitsOf(out) == BitsOf(ec.expect), msg);
            std::snprintf(msg, sizeof msg, "%s 有效位 ≤ 53 ⇒ err = {0,0}（精确信号不丢）", ec.what);
            c.Check((BitsOf(err.abs) == 0ULL) && (BitsOf(err.rel) == 0ULL), msg);
            XmBigInt_Release(v);
        }
        /* 有效位 > 53 ⇒ 发生舍入 ⇒ 非零界（且值仍与 Python 的正确舍入逐位相同） */
        {
            XmBigInt v = MakeInt("20000000000001", 16); /* 2^53+1 */
            double out = 0.0;
            XmErrBound err = {0.0, 0.0};
            const XmStatus st = (v != nullptr) ? XmBigInt_ToDouble(v, &out, &err) : XM_OOM;
            c.Status(st, XM_OK, "2^53+1 转换成功");
            c.Check(BitsOf(out) == BitsOf(0x1p+53),
                    "2^53+1 的值 = 正确舍入 0x1p+53（与 Python 逐位相同）");
            c.Check(err.abs > 0.0, "2^53+1 有效位 > 53 ⇒ 误差界的 abs 分量非零（不是 {0,0}）");
            c.Ulp("2^53+1 的相对误差界 = 2^-53", err.rel, 0x1p-53, 0.0);
            c.Ulp("2^53+1 的绝对误差界 = ½·ulp = 1（真误差 = 1）", err.abs, 1.0, 0.0);
            XmBigInt_Release(v);
        }
    }

    /* ══ 15. M1/M3：误差界出参**必填** + 失败时**逐字节未变** ══════════════ */
    {
        /* 15.1 成功 ⇒ err 被写且满足该档口径（整数：小值 ⇒ 精确 ⇒ {0,0}） */
        XmBigInt small = MakeInt("7", 16);
        double out = 0.0;
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigInt_ToDouble(small, &out, &err), XM_OK, "小整数 → double 成功");
        c.Check((BitsOf(err.abs) == 0ULL) && (BitsOf(err.rel) == 0ULL),
                "成功时 err 被写且落在「精确」档（{0,0}）");
        XmBigInt_Release(small);

        /* 15.2 失败（溢出 ⇒ XM_DOMAIN）⇒ err **逐字节未变**（哨兵 + memcmp） */
        XmBigInt huge = MakeInt("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"
                                "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"
                                "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"
                                "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
                                16);
        double hout = 0.0;
        XmErrBound herr;
        FillSentinel(&herr, sizeof herr);
        XmErrBound herrBefore = herr;
        c.Status(XmBigInt_ToDouble(huge, &hout, &herr), XM_DOMAIN, "超幅值整数 ⇒ XM_DOMAIN");
        c.Check(std::memcmp(&herr, &herrBefore, sizeof herr) == 0,
                "失败时 err **逐字节未变**（22 篇 §3.1）");
        XmBigInt_Release(huge);

        /* 15.3 err == NULL ⇒ XM_BAD_PARAM，且其它出参**逐字节未变**（M1 的锚点） */
        XmBigInt v = MakeInt("7", 16);
        double vout = 0.0;
        FillSentinel(&vout, sizeof vout);
        const uint64_t before = BitsOf(vout);
        c.Status(XmBigInt_ToDouble(v, &vout, nullptr), XM_BAD_PARAM,
                 "err 为空 ⇒ XM_BAD_PARAM（误差界出参必填）");
        c.Check(BitsOf(vout) == before, "err 为空时其它出参**逐字节未变**");
        XmBigInt_Release(v);

        /* 15.4 有理数：成功 ⇒ err 被写（零 ⇒ 精确档；非零且不可精确 ⇒ 有限界） */
        XmRational z = MakeRat(0ULL, 1ULL, false);
        double zout = 0.0;
        XmErrBound zerr = {0.0, 0.0};
        c.Status(XmRational_ToDouble(z, &zout, &zerr), XM_OK, "零有理数 → double 成功");
        c.Check((BitsOf(zerr.abs) == 0ULL) && (BitsOf(zerr.rel) == 0ULL),
                "零有理数 ⇒ err = {0,0}（精确档）");
        XmRational_Release(z);

        XmRational third = MakeRat(1ULL, 3ULL, false);
        double tout = 0.0;
        XmErrBound terr = {0.0, 0.0};
        c.Status(XmRational_ToDouble(third, &tout, &terr), XM_OK, "1/3 → double 成功");
        c.Check(terr.rel > 0.0, "1/3 不可精确表示 ⇒ 相对误差界非零（有限界档）");
        c.Ulp("1/3 的相对误差界 = 2^-51（rev3 已承诺的上界）", terr.rel, 0x1p-51, 0.0);
        XmRational_Release(third);

        /* 有理数里**精确可表示**的一档（分母是 2 的幂且分子有效位 ≤ 53）⇒ {0,0} */
        XmRational half = MakeRat(1ULL, 2ULL, false);
        double hout2 = 0.0;
        XmErrBound herr2 = {0.0, 0.0};
        c.Status(XmRational_ToDouble(half, &hout2, &herr2), XM_OK, "1/2 → double 成功");
        c.Check((BitsOf(herr2.abs) == 0ULL) && (BitsOf(herr2.rel) == 0ULL),
                "1/2 精确可表示（分母是 2 的幂且分子有效位 ≤ 53）⇒ err = {0,0}");
        XmRational_Release(half);

        /* 15.5 有理数：err == NULL ⇒ XM_BAD_PARAM，其它出参逐字节未变 */
        XmRational r = MakeRat(1ULL, 3ULL, false);
        double rout = 0.0;
        FillSentinel(&rout, sizeof rout);
        const uint64_t rbefore = BitsOf(rout);
        c.Status(XmRational_ToDouble(r, &rout, nullptr), XM_BAD_PARAM,
                 "err 为空 ⇒ XM_BAD_PARAM（误差界出参必填）");
        c.Check(BitsOf(rout) == rbefore, "err 为空时其它出参**逐字节未变**");
        XmRational_Release(r);
    }

    return c.Report("ArithBigIntProps");
}
