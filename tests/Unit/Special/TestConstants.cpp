/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestConstants.cpp
 *  模块:   tests/Unit/Special（L7 特殊函数族）
 *  职责:   常量族（π / e / γ / Catalan / Glaisher）的负路径 / 位模式契约 /
 *          十进制串契约 / 确定性断言 / **误差界契约（D-84）**
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本套件不含 MPFR**：MPFR 参照在独立可执行文件里（`Reference/`）⇒ 主
 *      测试二进制零外部依赖。本套件负责**契约面**（位模式 / 版本化 / 只读串 /
 *      失败不写出参 / 误差界口径），逐点对账在 `Reference/TestSpecialRefAdv.cpp`。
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
 *
 *      **R5 rev2：D-84 的误差界口径必须**可机械判定**（28 篇 D-84 ④）**：断言
 *      「|value − 真值| ≤ 0.5·ulp(value)」的真值取自 `digits` 的**精确十进制**
 *      （分子 M / 分母 10^D），用**精确整数算术**（L0 的 `XmBigInt`）判定
 *      ⇒ **全程不经过任何 double 真值路径**（用 double 解析 `digits` 得到的
 *      "真值"与被测路径同源 ⇒ 同义反复，判据会失效）。
 *      另：`err.abs` 的期望值用 `nextafter` **独立**求出 ulp（不依赖库内
 *      `Xm_UlpSize`）⇒ 库内口径若被改宽/改窄，本断言立刻转红。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Arith/BigInt.h（精确整数算术，仅用于**判定**）、
 *          XMath/Core/Precision.h、XMath/Core/Status.h、XMath/Special/Constants.h
 *  导出:   XmTest_SpecialConstants_Run
 *  不变量: ① 失败路径不写出参（`out` 与 `err` 都不写）；② 同一常量两次查询返回
 *          **同一 digits 指针**；③ value 的位模式与十进制串的有效数字相符；
 *          ④ 成功时 `err` 恒填 `{ abs = 0.5·ulp(value), rel = 0 }`
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第三批 —— 常量族测试）
 *      2026-10-24  rev2  **D-84 落地**：5 个入口加必填 `XmErrBound* err` ⇒ 增
 *                      ①「err 必填」负路径；②「成功时 err = {0.5·ulp, 0}」逐位
 *                      断言；③「用 digits 精确十进制真值独立验算
 *                      |value − 真值| ≤ 0.5·ulp」（精确整数算术，非 double 路径）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Arith/BigInt.h"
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

/// 误差界的哨兵值：用于验证"失败路径不写 `err`"（22 篇 §3.1）
constexpr double kErrSentinelAbs = 12345.6789;
constexpr double kErrSentinelRel = 0.98765;

/// D-84 契约限的倍数：1 = 恰为「0.5·ulp(value)」（契约口径）；
/// 2 = 容差放宽一倍（**仅**用于阴性对照自证，见交付报告）
constexpr int kHalfUlpLimitMul = 1;

/// 常量表的描述项：查询入口 + 期望位模式 + 期望十进制前缀
/// @note 期望位模式写成**十六进制浮点字面量**（位模式唯一、可直接抄进 ABI 记录）；
///       期望前缀是**公开文献里的常量真值**的前 36 位有效数字（**截断取前缀，不是
///       四舍五入**——前缀必须是串的连续开头）。
struct ConstSpec {
    const char* name;                              ///< 常量名（失败文本用）
    XmStatus (*query)(XmMathConst*, XmErrBound*);  ///< 查询入口（D-84：带必填 err）
    double expected;                               ///< 期望的 f64 视图（十六进制浮点字面量）
    const char* prefix;                            ///< 期望的十进制真值前缀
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

/// 误差界是否仍处于哨兵状态（失败路径必须原样保留）
bool IsErrSentinel(const XmErrBound* e)
{
    return (e->abs == kErrSentinelAbs) && (e->rel == kErrSentinelRel);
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

/// 该量级处的 ULP（**独立**求法：相邻可表示实数之差）
/// @note 对**正规数**，`nextafter(v, +inf) − v` **精确**等于该量级处的 ulp
///       （相邻数之差可精确表示）⇒ 与库内 `Xm_UlpSize` 的求法**互相独立**，
///       可用于交叉核对 D-84 的「0.5·ulp」口径。
double UlpByNextafter(double v)
{
    return std::nextafter(v, std::numeric_limits<double>::infinity()) - v;
}

/// 大整数句柄的 RAII 包装（测试侧自带：释放责任在析构函数 ⇒ ASan 门禁零泄漏）
/// @note 只做**精确整数**运算 ⇒ 用来判定十进制真值，不参与任何浮点路径。
class Big {
public:
    Big() = default;
    ~Big() { reset(); }
    Big(const Big&) = delete;
    Big& operator=(const Big&) = delete;

    /// 释放当前句柄（幂等）
    void reset()
    {
        if (h_ != nullptr) {
            (void)XmBigInt_Release(h_);
            h_ = nullptr;
        }
    }

    /// 由十进制串构造（base 10）
    XmStatus FromStr(const char* s)
    {
        reset();
        return XmBigInt_FromStr(s, 10, &h_);
    }

    /// 由 64 位无符号整数构造
    XmStatus FromU64(uint64_t v)
    {
        reset();
        return XmBigInt_FromU64(v, &h_);
    }

    /// 取 base^exp
    XmStatus Pow(const Big& base, uint32_t exp)
    {
        Big tmp;
        const XmStatus st = XmBigInt_Pow(base.h_, exp, &tmp.h_);
        if (st != XM_OK) {
            return st;
        }
        reset();
        h_ = tmp.h_;
        tmp.h_ = nullptr;
        return XM_OK;
    }

    /// 乘积 a·b
    XmStatus Mul(const Big& a, const Big& b)
    {
        Big tmp;
        const XmStatus st = XmBigInt_Mul(a.h_, b.h_, &tmp.h_);
        if (st != XM_OK) {
            return st;
        }
        reset();
        h_ = tmp.h_;
        tmp.h_ = nullptr;
        return XM_OK;
    }

    /// 差 a−b
    XmStatus Sub(const Big& a, const Big& b)
    {
        Big tmp;
        const XmStatus st = XmBigInt_Sub(a.h_, b.h_, &tmp.h_);
        if (st != XM_OK) {
            return st;
        }
        reset();
        h_ = tmp.h_;
        tmp.h_ = nullptr;
        return XM_OK;
    }

    /// 比较（−1 / 0 / +1）
    int32_t Cmp(const Big& b) const
    {
        int32_t sign = 0;
        (void)XmBigInt_Cmp(h_, b.h_, &sign);
        return sign;
    }

    /// 正确舍入的 double 视图（仅用于打印诊断比值，不参与判定）
    XmStatus ToDouble(double* out) const
    {
        XmErrBound e{};
        return XmBigInt_ToDouble(h_, out, &e);
    }

    /// 句柄是否有效
    bool valid() const { return h_ != nullptr; }

private:
    XmBigInt h_ = nullptr;   ///< 句柄（空 = 未构造）
};

/// 十进制串 → 精确有理数 M/10^D 的分子与小数位数
/// @param[in]  s          十进制串（形如 "3.14159…"）
/// @param[out] numBuf     去掉小数点后的数字串（缓冲）
/// @param[in]  numCap     numBuf 容量
/// @param[out] fracDigits 小数位数 D
/// @return 串格式合法（纯数字 + 至多一个小数点 + 至少一位数字）返回 true
bool SplitDecimal(const char* s, char* numBuf, size_t numCap, int* fracDigits)
{
    if ((s == nullptr) || (numBuf == nullptr) || (fracDigits == nullptr)) {
        return false;
    }
    size_t n = 0;
    int frac = 0;
    bool dot = false;
    bool anyDigit = false;
    for (const char* p = s; *p != '\0'; ++p) {
        if (*p == '.') {
            if (dot) {
                return false;   /* 两个小数点 ⇒ 非法 */
            }
            dot = true;
            continue;
        }
        if ((*p < '0') || (*p > '9')) {
            return false;       /* 非数字字符 ⇒ 非法 */
        }
        anyDigit = true;
        if (dot) {
            ++frac;
        }
        if (n + 1u >= numCap) {
            return false;       /* 缓冲不足 ⇒ 非法（本族串为 121 位，缓冲 256 足够） */
        }
        numBuf[n++] = *p;
    }
    if (!anyDigit) {
        return false;
    }
    numBuf[n] = '\0';
    *fracDigits = frac;
    return true;
}

/// 判定「|value − 真值| ≤ 限」，真值 = `digits` 的**精确十进制** M/10^D
/// @note **口径（D-84 ④：必须可判定）**：真值取自 `digits` 并用**精确整数算术**
///       判定 ⇒ 全程**不经过任何 double 真值路径**（若用 double 解析 `digits`，
///       得到的"真值"与被测路径同源 ⇒ 同义反复，判据失效）。
/// @note 推导：`value = m·2^e`（m 为 53 位整数，e = 无偏指数 − 52）⇒ 该量级处的
///       `ulp = 2^(e−52)`、`h = 0.5·ulp = 2^(e−1)`；真值 `= M/10^D` ⇒
///       `|value − M/10^D| ≤ 2^(e−1)`；两边同乘 `10^D` 再同乘 `2^(1−e)` ⇒
///       `|2·m·10^D − M·2^(1−e)| ≤ 10^D`（两边都是整数 ⇒ 比较**精确**）。
/// @param[in]  digits    十进制真值串
/// @param[in]  value     被测的 f64 视图
/// @param[in]  limitMul  限的倍数（1 = 恰为 0.5·ulp 的契约限）
/// @param[out] ratioOut  真值误差相对 0.5·ulp 的比值（诊断用，double 近似）
/// @return 判据成立返回 true
bool TruthWithinHalfUlp(const char* digits, double value, int limitMul, double* ratioOut)
{
    if ((digits == nullptr) || (ratioOut == nullptr) || (limitMul < 1)) {
        return false;
    }
    *ratioOut = 0.0;

    /* ① value 的精确二进分解：value = m·2^e（m 为 53 位整数） */
    const uint64_t bits = std::bit_cast<uint64_t>(value);
    if ((bits >> 63) != 0ULL) {
        return false;      /* 本族常量皆为正 */
    }
    const uint64_t expBits = (bits >> 52) & 0x7FFULL;
    if (expBits == 0ULL) {
        return false;      /* 次正规数不适用（本族五个常量皆为正规数） */
    }
    const uint64_t m = (bits & 0xFFFFFFFFFFFFFULL) | (1ULL << 52);
    const int e = static_cast<int>(expBits) - 1023 - 52;
    if ((e > 1) || (e < -1000)) {
        return false;      /* 2^(1−e) 须为非负指数的整数倍 */
    }

    /* ② 真值 M/10^D（精确整数，不经过 double） */
    char numBuf[256];
    int d = 0;
    if (!SplitDecimal(digits, numBuf, sizeof numBuf, &d)) {
        return false;
    }
    char denBuf[256];
    if (static_cast<size_t>(d) + 2u > sizeof denBuf) {
        return false;
    }
    denBuf[0] = '1';
    for (int i = 0; i < d; ++i) {
        denBuf[1 + i] = '0';
    }
    denBuf[1 + d] = '\0';

    Big num;
    Big den;
    Big mant;
    Big mant2;
    Big two;
    Big p2;
    Big lhs;
    Big rhs;
    Big diff;
    Big limit;
    Big mul;
    if (num.FromStr(numBuf) != XM_OK) {
        return false;
    }
    if (den.FromStr(denBuf) != XM_OK) {
        return false;
    }
    if (mant.FromU64(m) != XM_OK) {
        return false;
    }
    if (two.FromU64(2u) != XM_OK) {
        return false;
    }
    if (p2.Pow(two, static_cast<uint32_t>(1 - e)) != XM_OK) {
        return false;
    }

    /* ③ lhs = 2·m·10^D；rhs = M·2^(1−e) */
    if (mant2.Mul(mant, two) != XM_OK) {
        return false;
    }
    if (lhs.Mul(mant2, den) != XM_OK) {
        return false;
    }
    if (rhs.Mul(num, p2) != XM_OK) {
        return false;
    }

    /* ④ diff = |lhs − rhs| */
    if (lhs.Cmp(rhs) >= 0) {
        if (diff.Sub(lhs, rhs) != XM_OK) {
            return false;
        }
    } else {
        if (diff.Sub(rhs, lhs) != XM_OK) {
            return false;
        }
    }

    /* ⑤ 限 = 10^D × limitMul（limitMul = 1 ⇒ 恰是 0.5·ulp 的契约限） */
    if (mul.FromU64(static_cast<uint64_t>(limitMul)) != XM_OK) {
        return false;
    }
    if (limit.Mul(den, mul) != XM_OK) {
        return false;
    }

    /* ⑥ 诊断比值：真值误差 / (0.5·ulp)（double 近似，仅用于失败文本与报告读数） */
    double dd = 0.0;
    double ld = 0.0;
    if ((diff.ToDouble(&dd) == XM_OK) && (limit.ToDouble(&ld) == XM_OK) && (ld > 0.0)) {
        *ratioOut = dd / ld;
    }

    return diff.Cmp(limit) <= 0;
}

/// 负路径：空指针 / structSize 不匹配 ⇒ XM_BAD_PARAM，且**不写** `out` 与 `err`
void RunNegPath(xmt::Case& c)
{
    const uint32_t kSize = static_cast<uint32_t>(sizeof(XmMathConst));

    for (int i = 0; i < kSpecN; ++i) {
        const ConstSpec& s = kSpecs[i];
        char msg[160];

        /* ① `out` 为空（`err` 合法） */
        XmErrBound err0 = {};
        err0.abs = kErrSentinelAbs;
        err0.rel = kErrSentinelRel;
        std::snprintf(msg, sizeof msg, "%s 的 out 为空指针判坏参数", s.name);
        c.Status(s.query(nullptr, &err0), XM_BAD_PARAM, msg);
        std::snprintf(msg, sizeof msg, "%s 的 out 为空时不写 err", s.name);
        c.Check(IsErrSentinel(&err0), msg);

        /* ② `err` 为空 ⇒ XM_BAD_PARAM（误差界是**必填**出参，03 篇 §3.3） */
        XmMathConst mc = {};
        FillSentinel(&mc, kSize);
        std::snprintf(msg, sizeof msg, "%s 的 err 为空指针判坏参数（err 必填）", s.name);
        c.Status(s.query(&mc, nullptr), XM_BAD_PARAM, msg);
        std::snprintf(msg, sizeof msg, "%s 的 err 为空时失败不写出参", s.name);
        c.Check(IsSentinel(&mc, kSize), msg);

        /* ③ 两个都为空 */
        std::snprintf(msg, sizeof msg, "%s 的 out 与 err 同为空指针判坏参数", s.name);
        c.Status(s.query(nullptr, nullptr), XM_BAD_PARAM, msg);

        /* ④ structSize 不匹配：小于 / 大于 / 为 0（三个最坏用例） */
        const uint32_t kBad[3] = {kSize - 1u, kSize + 1u, 0u};
        for (int b = 0; b < 3; ++b) {
            XmMathConst mc2 = {};
            FillSentinel(&mc2, kBad[b]);
            XmErrBound err2 = {};
            err2.abs = kErrSentinelAbs;
            err2.rel = kErrSentinelRel;
            std::snprintf(msg, sizeof msg, "%s 的 structSize=%u 判坏参数", s.name, kBad[b]);
            c.Status(s.query(&mc2, &err2), XM_BAD_PARAM, msg);
            std::snprintf(msg, sizeof msg, "%s 的 structSize=%u 失败时不写出参", s.name, kBad[b]);
            c.Check(IsSentinel(&mc2, kBad[b]), msg);
            std::snprintf(msg, sizeof msg, "%s 的 structSize=%u 失败时不写 err", s.name, kBad[b]);
            c.Check(IsErrSentinel(&err2), msg);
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
        XmErrBound err = {};

        char msg[128];
        std::snprintf(msg, sizeof msg, "%s 查询成功", s.name);
        c.Status(s.query(&mc, &err), XM_OK, msg);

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
        XmErrBound err = {};
        if (s.query(&mc, &err) != XM_OK) {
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
        XmErrBound ea = {};
        XmErrBound eb = {};

        char msg[128];
        std::snprintf(msg, sizeof msg, "%s 第一次查询成功", s.name);
        c.Status(s.query(&a, &ea), XM_OK, msg);
        std::snprintf(msg, sizeof msg, "%s 第二次查询成功", s.name);
        c.Status(s.query(&b, &eb), XM_OK, msg);

        std::snprintf(msg, sizeof msg, "%s 两次查询返回同一 digits 指针", s.name);
        c.Check(a.digits == b.digits, msg);
        std::snprintf(msg, sizeof msg, "%s 两次查询的 value 逐位相同", s.name);
        c.Check(std::bit_cast<uint64_t>(a.value) == std::bit_cast<uint64_t>(b.value), msg);
        std::snprintf(msg, sizeof msg, "%s 两次查询的 digits 串逐字符相同", s.name);
        c.Check((a.digits != nullptr) && (b.digits != nullptr) &&
                    (std::strcmp(a.digits, b.digits) == 0),
                msg);
        std::snprintf(msg, sizeof msg, "%s 两次查询的 err 逐位相同", s.name);
        c.Check(std::bit_cast<uint64_t>(ea.abs) == std::bit_cast<uint64_t>(eb.abs), msg);
    }
}

/// 误差界口径（D-84）：成功时 `err` 恒填 `{ abs = 0.5·ulp(value), rel = 0 }`
/// @note ulp 用 `nextafter` **独立**求出 ⇒ 库内口径若被改宽/改窄，本组立刻转红。
void RunErrBoundContract(xmt::Case& c)
{
    for (int i = 0; i < kSpecN; ++i) {
        const ConstSpec& s = kSpecs[i];
        XmMathConst mc = {};
        FillSentinel(&mc, static_cast<uint32_t>(sizeof(XmMathConst)));
        XmErrBound err = {};

        char msg[192];
        std::snprintf(msg, sizeof msg, "%s 查询成功（带 err 出参）", s.name);
        c.Status(s.query(&mc, &err), XM_OK, msg);

        /* ① `err.abs` 逐位等于 0.5·ulp(value) */
        const double ulp = UlpByNextafter(mc.value);
        const double half = 0.5 * ulp;
        std::snprintf(msg, sizeof msg,
                      "%s 的 err.abs 逐位等于 0.5·ulp(value)（独立求得的 ulp=%.17g）", s.name, ulp);
        c.Check(std::bit_cast<uint64_t>(err.abs) == std::bit_cast<uint64_t>(half), msg);

        /* ② `err.rel` 恒为 0（误差完全由绝对界刻画；D-22 的 max 式在此取 abs） */
        std::snprintf(msg, sizeof msg, "%s 的 err.rel 恒为 0", s.name);
        c.Check(std::bit_cast<uint64_t>(err.rel) == std::bit_cast<uint64_t>(0.0), msg);

        /* ③ `err.abs` 必须非零：用 0 冒充"算得很准"是禁止的（03 篇 §3.1） */
        std::snprintf(msg, sizeof msg,
                      "%s 的 err.abs 非零（digits 有 120 位高精度载体也不免除 err）", s.name);
        c.Check(err.abs > 0.0, msg);

        /* ④ D-22 的有效上界 = max(abs, rel×|value|) 在此恰为 abs */
        const double effective = std::fmax(err.abs, err.rel * std::fabs(mc.value));
        std::snprintf(msg, sizeof msg, "%s 的有效上界 max(abs, rel×|value|) 恰为 err.abs", s.name);
        c.Check(std::bit_cast<uint64_t>(effective) == std::bit_cast<uint64_t>(err.abs), msg);
    }
}

/// D-84 ④：口径**必须可判定** —— 用 `digits` 的**精确十进制真值**独立验算
///         「|value − 真值| ≤ 0.5·ulp(value)」
void RunHalfUlpDecidable(xmt::Case& c)
{
    for (int i = 0; i < kSpecN; ++i) {
        const ConstSpec& s = kSpecs[i];
        XmMathConst mc = {};
        FillSentinel(&mc, static_cast<uint32_t>(sizeof(XmMathConst)));
        XmErrBound err = {};
        if (s.query(&mc, &err) != XM_OK) {
            continue;
        }

        double ratio = 0.0;
        const bool ok = TruthWithinHalfUlp(mc.digits, mc.value, kHalfUlpLimitMul, &ratio);
        char msg[224];
        std::snprintf(msg, sizeof msg,
                      "%s 的 f64 视图与 digits 精确十进制真值之差 <= %d×0.5·ulp（实测比值 %.6f）",
                      s.name, kHalfUlpLimitMul, ratio);
        c.Check(ok, msg);

        /* 被声明的界必须**覆盖**真实误差：`err.abs`（= 0.5·ulp）≥ |value − 真值| */
        std::snprintf(msg, sizeof msg,
                      "%s 的真实误差落在已声明的 err.abs 之内（比值 %.6f ≤ 1）", s.name, ratio);
        c.Check(ok && (ratio <= 1.0), msg);

        /* 实测读数（可审计）：真值误差相对 0.5·ulp 的倍数 —— 正确舍入 ⇒ 必 ≤ 1 */
        std::printf("[SpecialConstants] %s 的真值误差 = %.6f × (0.5·ulp)；判据限 = %d×(0.5·ulp)\n",
                    s.name, ratio, kHalfUlpLimitMul);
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
    RunErrBoundContract(c);
    RunHalfUlpDecidable(c);
    return c.Report("SpecialConstants");
}
