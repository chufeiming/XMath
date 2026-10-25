/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestSymbolic.cpp
 *  模块:   tests/Unit/Symbolic（L2 符号代数套件） / symbolic
 *  职责:   L2 构造入口 / 不可变性 / 精确求值 / XSX 交换格式 / 能力路由的断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 参照与被测异路**：精确求值的期望值是**手算**的既约分数（1/2+1/3
 *      = 5/6 之类），不是"再跑一遍被测"；XSX 往返的判据是**结构相等 + 导出
 *      文本逐字节相同**两条独立判据。
 *
 *      **R2 白盒断言直接查内部不变量**：n 元扁平化的孩子数与树深、节点的
 *      结构哈希都取自层内私有头（`Symbolic/Internal/Ir.hpp`）—— 这两条判据
 *      在公共面上**不可见**（公共面没有"孩子数"也没有"哈希"），不查内部就
 *      只能测到"能跑"（06 篇 §6 锚点 1、锚点 2）。
 *
 *      **R3 失败路径一律守出参**：失败时出参保持哨兵值（0xA5 字节模式）
 *      逐字节不变（22 篇 §3.1）。
 *
 *      **R4 分配失败必须"注入确实生效"**：注入"任何分配都失败"的分配器后，
 *      用**确实会分配**的路径作对照 ⇒ 防止"仍返回 XM_OK"退化成空断言。
 *
 *      **R5 f64 求值的参照必须独立**：期望值是**测试内的最小有理数运算**（手算）
 *      换算到 long double（64 位尾数）后的真值 ⇒ 参照自身的相对误差 ≤ 2^-64，
 *      比被测路径的 2^-53 小 11 个数量级 ⇒ 「实际误差 ≤ err.abs」这条判定**有
 *      判别力**；**不用**被测路径再算一遍误差（自我确认 = 零判据力）。
 *
 *      **R6 引用计数守恒必须有一条**不依赖消毒器**的判据**：引用计数失衡
 *      （父节点多持一份、或创建者 adopt 之后多留一份）在**普通构建**下是
 *      **隐形**的 —— 树照常可用、结果照常正确 ⇒ 只有消毒器档才看得见。本套件
 *      用层内的**活节点计数器**（`XmI_NodeLiveCount`）把这类缺陷变成**普通
 *      构建下就能红**的断言：「解析 N 个表达式并全部释放 ⇒ 计数回到基线」。
 *      同款手法覆盖早退路径的整数句柄（`XmI_LiveBigIntCount`）。
 *
 *      **R7 浮点相等一律走**逐字节比对**：本仓禁浮点 `==`（22 篇 §4）⇒ 期望值
 *      与实测值都用 `SameBytes` 比**位模式**（`err.abs` / `err.rel` 的期望值是
 *      契约推导出来的**常量**，位模式唯一）；「> 0」这类序关系用普通比较。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Symbolic/Symbolic.h、XMath/Arith/Rational.h、
 *           XMath/Core/Mem.h、Symbolic/Internal/Ir.hpp（白盒断言）
 *  导出:   XmTest_Symbolic_Run
 *  不变量: ① 失败路径不写任何出参；② 分配失败注入用 RAII 守卫还原；
 *          ③ 释放后**活节点计数回到基线**（引用计数配平）
 *  线程:   单线程（测试工具；`XmMem_SetAllocator` 是进程级写）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— 断言套件）
 *      2026-10-23  rev2  f64 求值用例组由「恒定拒绝」改为**真实求值**（R7-WE f64
 *                         波次）：正例（逐位 + 契约推导的误差界 + 可判定性）、
 *                         负例（逐字节守值）、1000 组性质测试
 *      2026-10-24  rev3  增补**白盒守恒守卫**（`RunAccounting`）：活节点计数与
 *                         活整数句柄计数 ⇒ 引用计数失衡 / 早退路径漏释放在
 *                         **普通构建**下即可红（R6）
 *      2026-10-24  rev4  增补 **D-72 零值 cert 档位**用例组（`RunF64CertTier`）：
 *                         零值 ⇒ EXACT（03 篇 §3.1「上界为 0 ⇒ 可判定为精确」）、
 *                         非零值 ⇒ BOUNDED、失败路径三出参**打包逐字节**守值
 *      2026-10-25  rev5  W-N6c：补 **§3.1 回归锚**（26 篇 A-171 的 L2 一条）：
 *                         `XmSym_ExportXsx` 的 `XM_OOM` 路径 ⇒ `buf` / `*len`
 *                         **逐字节**保持调用方原值（无半截文档）。注入器增补
 *                         **「第几次分配请求失败」**一维（「全部失败」只命中最早的
 *                         分配点 ⇒ 命中不到末尾那一次，而末尾那一次正是**写序**）。
 *                         **断言数净增，零删除**
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Arith/Rational.h"
#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"
#include "XMath/Symbolic/Symbolic.h"

#include "Symbolic/Internal/Ir.hpp"

#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#ifndef XM_TEST_SOURCE_ROOT
#define XM_TEST_SOURCE_ROOT "."
#endif

namespace {

/// 出参的哨兵字节模式（与"全 0"可区分：能分辨"写了 0"与"根本没写"）
const unsigned char kSentinelByte = 0xA5u;

/// 把一块内存逐字节填成哨兵模式
void FillSentinel(void* dst, size_t bytes)
{
    std::memset(dst, static_cast<int>(kSentinelByte), bytes);
}

/// 两块内存是否逐字节相同
bool SameBytes(const void* a, const void* b, size_t bytes)
{
    return std::memcmp(a, b, bytes) == 0;
}

/// 造一个有理数句柄（调用方负责释放）
XmRational MakeRat(int64_t num, int64_t den)
{
    XmRational r = nullptr;
    if (!XM_SUCCEEDED(XmRational_FromInts(num, den, &r))) {
        return nullptr;
    }
    return r;
}

/// 取有理数的分子分母（失败返回 false）
bool RatNumDen(const XmRational v, int64_t* num, int64_t* den)
{
    XmBigInt n = nullptr;
    XmBigInt d = nullptr;
    if (!XM_SUCCEEDED(XmRational_NumDen(v, &n, &d))) {
        return false;
    }
    const bool okN = XM_SUCCEEDED(XmBigInt_ToI64(n, num));
    const bool okD = XM_SUCCEEDED(XmBigInt_ToI64(d, den));
    XmBigInt_Release(n);
    XmBigInt_Release(d);
    return okN && okD;
}

/// 确定性伪随机源（xorshift32；测试内自持，不依赖被测实现）
class Rng {
public:
    explicit Rng(uint32_t seed) : state_(seed == 0u ? 1u : seed) {}

    uint32_t Next()
    {
        state_ ^= state_ << 13;
        state_ ^= state_ >> 17;
        state_ ^= state_ << 5;
        return state_;
    }

    int32_t Below(int32_t n)
    {
        if (n <= 0) {
            return 0;
        }
        return static_cast<int32_t>(Next() % static_cast<uint32_t>(n));
    }

private:
    uint32_t state_;
};

/* ── 注入分配器（造"分配失败"的唯一手段） ──────────────────────────────────────
 * Core 的分配器**可注入**（`XmMem_SetAllocator`）⇒ 用它注入一个"任何分配都
 * 失败"的分配器即可把分配失败路径变成**可执行**的。
 * ⚠ **分配器是进程级写** ⇒ 本套件**不得并行**，且**必须还原** ⇒ 用 RAII 守卫。
 */
/// 注入分配器的行为策略
struct AllocPolicy {
    bool   failAll;   ///< true = 任何分配都失败
    size_t failAbove; ///< > 此字节数的分配失败（`failAll` 为 false 时生效）
    size_t allocCount;///< 注入期间已发生的分配请求次数（**含** realloc；释放不计）
    size_t failAt;    ///< 第几次分配请求失败（0 = 不按次数失败；W-N6c 增补）
};

/// 注入的分配器：释放路径**照常放行**，否则按策略放行 / 失败
void* TestAlloc(void* ptr, size_t size, void* user)
{
    AllocPolicy* pol = static_cast<AllocPolicy*>(user);
    if (size == 0u) {
        std::free(ptr);
        return nullptr;
    }
    if (pol != nullptr) {
        ++pol->allocCount;
        if (pol->failAll || (size > pol->failAbove)) {
            return nullptr;
        }
        /* ★ W-N6c：按**次序**注入失败点（「全部失败」只命中最早的分配点，
         *   命中不到末尾那一次 ⇒ 而末尾那一次正是要钉的**写序**）。 */
        if ((pol->failAt != 0u) && (pol->allocCount == pol->failAt)) {
            return nullptr;
        }
    }
    if (ptr != nullptr) {
        return std::realloc(ptr, size);
    }
    return std::malloc(size);
}

/// 分配器守卫：RAII ⇒ 离开作用域必还原
class AllocGuard {
public:
    explicit AllocGuard(AllocPolicy& policy) : policy_(&policy)
    {
        XmMem_SetAllocator(&TestAlloc, policy_);
    }
    ~AllocGuard()
    {
        XmMem_SetAllocator(nullptr, nullptr);
    }
    AllocGuard(const AllocGuard&) = delete;
    AllocGuard& operator=(AllocGuard&) = delete;

private:
    AllocPolicy* policy_;
};

/* ── 源码树扫描（结构纪律的断言锚） ────────────────────────────────────────── */

/// 读一个文本文件（失败返回空串）
std::string ReadFileText(const std::string& path)
{
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        return std::string();
    }
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

/// 列出目录下的全部文件（递归）
std::vector<std::string> ListFiles(const std::string& dir)
{
    std::vector<std::string> out;
    std::error_code ec;
    for (std::filesystem::recursive_directory_iterator it(dir, ec), end; it != end; it.increment(ec)) {
        if (ec) {
            break;
        }
        if (it->is_regular_file(ec)) {
            out.push_back(it->path().string());
        }
    }
    return out;
}

/// 文本里出现某个子串的次数
size_t CountSub(const std::string& text, const std::string& needle)
{
    if (needle.empty()) {
        return 0u;
    }
    size_t count = 0;
    size_t pos   = 0;
    while (true) {
        const size_t hit = text.find(needle, pos);
        if (hit == std::string::npos) {
            break;
        }
        ++count;
        pos = hit + needle.size();
    }
    return count;
}

/// 去掉 C/C++ 注释（**只扫代码**；与门禁 lint L004 的 `scan_source` 同口径：
/// 注释里提到被禁的词**不算命中**，否则文档性说明会把纪律判据变成假红）
std::string StripComments(const std::string& text)
{
    std::string out;
    out.reserve(text.size());
    bool inLine   = false;
    bool inBlock  = false;
    bool inStr    = false;
    bool inChr    = false;
    for (size_t i = 0; i < text.size(); ++i) {
        const char ch = text[i];
        const char nx = (i + 1u < text.size()) ? text[i + 1u] : '\0';
        if (inLine) {
            if (ch == '\n') {
                inLine = false;
                out.push_back(ch);
            }
            continue;
        }
        if (inBlock) {
            if ((ch == '*') && (nx == '/')) {
                inBlock = false;
                ++i;
            } else if (ch == '\n') {
                out.push_back(ch);
            }
            continue;
        }
        if (inStr || inChr) {
            out.push_back(ch);
            if (ch == '\\') {
                if ((i + 1u) < text.size()) {
                    out.push_back(text[i + 1u]);
                    ++i;
                }
            } else if (inStr && (ch == '"')) {
                inStr = false;
            } else if (inChr && (ch == '\'')) {
                inChr = false;
            }
            continue;
        }
        if ((ch == '/') && (nx == '/')) {
            inLine = true;
            ++i;
            continue;
        }
        if ((ch == '/') && (nx == '*')) {
            inBlock = true;
            ++i;
            continue;
        }
        if (ch == '"') {
            inStr = true;
            out.push_back(ch);
            continue;
        }
        if (ch == '\'') {
            inChr = true;
            out.push_back(ch);
            continue;
        }
        out.push_back(ch);
    }
    return out;
}

/// `(` 之前最靠近的那个标识符（没有则返回空串）
std::string IdentBefore(const std::string& line, size_t lp)
{
    size_t beg = lp;
    while ((beg > 0u) &&
           ((std::isalnum(static_cast<unsigned char>(line[beg - 1u])) != 0) ||
            (line[beg - 1u] == '_'))) {
        --beg;
    }
    if (beg == lp) {
        return std::string();
    }
    return line.substr(beg, lp - beg);
}

/// 名字之前的前缀是否像「返回类型」（非空、无 '='、不以 ':' / '(' / '.' 结尾）
/// ⇒ 用于把**定义**（`XmStatus XmI_Foo(`）与**调用**（`x::XmI_Foo(` / `XmI_Foo(`）区分开
bool HasTypePrefix(const std::string& line, size_t namePos)
{
    const std::string prefix = line.substr(0, namePos);
    if (prefix.find('=') != std::string::npos) {
        return false;
    }
    size_t end = prefix.size();
    while ((end > 0u) && (std::isspace(static_cast<unsigned char>(prefix[end - 1u])) != 0)) {
        --end;
    }
    if (end == 0u) {
        return false;
    }
    const char last = prefix[end - 1u];
    return (last != ':') && (last != '(') && (last != '.');
}

/// 导出表达式的 XSX 文本（失败返回空串）
std::string ExportText(const XmSymExpr e)
{
    size_t need = 0;
    if (!XM_SUCCEEDED(XmSym_ExportXsx(e, nullptr, 0, &need))) {
        return std::string();
    }
    std::vector<char> buf(need + 1u, '\0');
    size_t got = 0;
    if (!XM_SUCCEEDED(XmSym_ExportXsx(e, buf.data(), buf.size(), &got))) {
        return std::string();
    }
    return std::string(buf.data(), got);
}

/* ── 测试内的最小有理数运算（只为「手算期望值」，**不依赖被测实现**） ────────── */

/// 测试内的最小有理数（分子 / 分母；分母恒正）
struct Rat {
    int64_t num;
    int64_t den;
};

/// 最大公约数（绝对值）
int64_t Gcd(int64_t a, int64_t b)
{
    a = (a < 0) ? -a : a;
    b = (b < 0) ? -b : b;
    while (b != 0) {
        const int64_t t = a % b;
        a = b;
        b = t;
    }
    return (a == 0) ? 1 : a;
}

/// 约分并把分母转正
Rat RatNorm(Rat r)
{
    if (r.den < 0) {
        r.num = -r.num;
        r.den = -r.den;
    }
    const int64_t g = Gcd(r.num, r.den);
    r.num /= g;
    r.den /= g;
    return r;
}

/// 有理数加法（手算）
Rat RatAdd(Rat a, Rat b)
{
    return RatNorm({a.num * b.den + b.num * a.den, a.den * b.den});
}

/// 有理数乘法（手算）
Rat RatMul(Rat a, Rat b)
{
    return RatNorm({a.num * b.num, a.den * b.den});
}

/// 有理数的非负整数次幂（手算）
Rat RatPow(Rat a, int64_t e)
{
    Rat acc{1, 1};
    for (int64_t i = 0; i < e; ++i) {
        acc = RatMul(acc, a);
    }
    return acc;
}

/// 随机表达式（深度受限；常量 / 变量 / 加 / 乘 / 幂）
XmSymExpr MakeRandomExpr(Rng& rng, int32_t depth)
{
    const int32_t pick = (depth <= 0) ? rng.Below(2) : rng.Below(5);
    if (pick == 0) {
        const int64_t num = static_cast<int64_t>(rng.Below(2001)) - 1000;
        const int64_t den = static_cast<int64_t>(rng.Below(100)) + 1;
        XmRational r = MakeRat(num, den);
        XmSymExpr e = nullptr;
        if ((r != nullptr) && XM_SUCCEEDED(XmSym_Const(r, &e))) {
            XmRational_Release(r);
            return e;
        }
        if (r != nullptr) {
            XmRational_Release(r);
        }
        return nullptr;
    }
    if (pick == 1) {
        char name[16];
        std::snprintf(name, sizeof(name), "v%d", static_cast<int>(rng.Below(8)));
        XmSymExpr e = nullptr;
        if (XM_SUCCEEDED(XmSym_Var(name, &e))) {
            return e;
        }
        return nullptr;
    }
    if (pick == 2 || pick == 3) {
        const int32_t n = 2 + rng.Below(3);
        std::vector<XmSymExpr> kids;
        for (int32_t i = 0; i < n; ++i) {
            XmSymExpr kid = MakeRandomExpr(rng, depth - 1);
            if (kid == nullptr) {
                return nullptr;
            }
            kids.push_back(kid);
        }
        XmSymExpr e = nullptr;
        const XmStatus st = (pick == 2) ? XmSym_Add(kids.data(), n, &e)
                                        : XmSym_Mul(kids.data(), n, &e);
        for (size_t i = 0; i < kids.size(); ++i) {
            XmSym_Release(kids[i]);
        }
        return XM_SUCCEEDED(st) ? e : nullptr;
    }
    /* 幂：底数是随机子式，指数是 0..4 的整数 */
    XmSymExpr base = MakeRandomExpr(rng, depth - 1);
    if (base == nullptr) {
        return nullptr;
    }
    XmRational exp = MakeRat(rng.Below(5), 1);
    XmSymExpr e = nullptr;
    XmStatus st = XM_BAD_PARAM;
    if (exp != nullptr) {
        st = XmSym_Pow(base, exp, &e);
        XmRational_Release(exp);
    }
    XmSym_Release(base);
    return XM_SUCCEEDED(st) ? e : nullptr;
}

/// 随机构造一个**常量子式**，并同时给出「手算期望值」（定义见文件后部）
XmSymExpr MakeRandomConstExpr(Rng& rng, int32_t depth, Rat* expect);

/* ── 用例 ────────────────────────────────────────────────────────────────── */

/// 构造入口：正常路径与失败路径
void RunConstruct(xmt::Case& c)
{
    XmRational third = MakeRat(1, 3);
    c.Check(third != nullptr, "造有理数 1/3 成功");
    XmSymExpr konst = nullptr;
    c.Status(XmSym_Const(third, &konst), XM_OK, "Const 构造成功");
    c.Check(konst != nullptr, "Const 产出非空句柄");

    XmSymExpr var = nullptr;
    c.Status(XmSym_Var("x", &var), XM_OK, "Var 构造成功");
    c.Check(var != nullptr, "Var 产出非空句柄");

    XmSymExpr terms[2] = {konst, var};
    XmSymExpr sum = nullptr;
    c.Status(XmSym_Add(terms, 2, &sum), XM_OK, "Add 构造成功（n = 2）");
    c.Check(sum != nullptr, "Add 产出非空句柄");

    XmSymExpr prod = nullptr;
    c.Status(XmSym_Mul(terms, 2, &prod), XM_OK, "Mul 构造成功（n = 2）");
    c.Check(prod != nullptr, "Mul 产出非空句柄");

    XmRational two = MakeRat(2, 1);
    XmSymExpr pw = nullptr;
    c.Status(XmSym_Pow(var, two, &pw), XM_OK, "Pow 构造成功");
    c.Check(pw != nullptr, "Pow 产出非空句柄");

    XmSymExpr args[1] = {var};
    XmSymExpr fn = nullptr;
    c.Status(XmSym_Func(XM_SYM_FUNC_SIN, args, 1, &fn), XM_OK, "Func 构造成功（一元）");
    c.Check(fn != nullptr, "Func 产出非空句柄");

    int32_t same = -1;
    c.Status(XmSym_StructuralEqual(sum, sum, &same), XM_OK, "结构相等判定成功");
    c.Check(same == 1, "同一表达式与自身结构相等");

    /* 失败路径：出参必须保持不变 */
    XmSymExpr outSentinel = nullptr;
    FillSentinel(&outSentinel, sizeof outSentinel);
    c.Status(XmSym_Const(nullptr, &konst), XM_BAD_PARAM, "Const 的常量为空判坏参数");
    c.Status(XmSym_Const(third, nullptr), XM_BAD_PARAM, "Const 的出参为空判坏参数");
    c.Status(XmSym_Var(nullptr, &var), XM_BAD_PARAM, "Var 的名字为空判坏参数");
    c.Status(XmSym_Var("", &var), XM_BAD_PARAM, "Var 的名字为空串判坏参数");
    c.Status(XmSym_Var("1abc", &var), XM_BAD_PARAM, "Var 的名字首字符是数字判坏参数");
    c.Status(XmSym_Var("a b", &var), XM_BAD_PARAM, "Var 的名字含非法字符判坏参数");
    c.Status(XmSym_Var("x", nullptr), XM_BAD_PARAM, "Var 的出参为空判坏参数");
    c.Status(XmSym_Add(nullptr, 2, &sum), XM_BAD_PARAM, "Add 的入参数组为空判坏参数");
    c.Status(XmSym_Add(terms, 1, &sum), XM_BAD_PARAM, "Add 的加数不足 2 判坏参数");
    c.Status(XmSym_Add(terms, 0, &sum), XM_BAD_PARAM, "Add 的加数为 0 判坏参数");
    c.Status(XmSym_Mul(terms, 1, &prod), XM_BAD_PARAM, "Mul 的因子不足 2 判坏参数");
    c.Status(XmSym_Mul(nullptr, 2, &prod), XM_BAD_PARAM, "Mul 的入参数组为空判坏参数");
    c.Status(XmSym_Pow(nullptr, two, &pw), XM_BAD_PARAM, "Pow 的底数为空判坏参数");
    c.Status(XmSym_Pow(var, nullptr, &pw), XM_BAD_PARAM, "Pow 的指数为空判坏参数");
    c.Status(XmSym_Pow(var, two, nullptr), XM_BAD_PARAM, "Pow 的出参为空判坏参数");
    c.Status(XmSym_Func(999, args, 1, &fn), XM_BAD_PARAM, "Func 的函数号越界判坏参数");
    c.Status(XmSym_Func(-1, args, 1, &fn), XM_BAD_PARAM, "Func 的函数号为负判坏参数");
    c.Status(XmSym_Func(XM_SYM_FUNC_SIN, args, 2, &fn), XM_BAD_PARAM, "Func 的元数不符判坏参数");
    c.Status(XmSym_Func(XM_SYM_FUNC_SIN, nullptr, 1, &fn), XM_BAD_PARAM, "Func 的实参数组为空判坏参数");
    c.Status(XmSym_StructuralEqual(nullptr, sum, &same), XM_BAD_PARAM, "结构相等的左操作数为空判坏参数");
    c.Status(XmSym_StructuralEqual(sum, nullptr, &same), XM_BAD_PARAM, "结构相等的右操作数为空判坏参数");
    c.Status(XmSym_StructuralEqual(sum, sum, nullptr), XM_BAD_PARAM, "结构相等的出参为空判坏参数");

    /* Add 的孩子里有空句柄 */
    {
        XmSymExpr mixed[2] = {konst, nullptr};
        c.Status(XmSym_Add(mixed, 2, &sum), XM_BAD_PARAM, "Add 的孩子含空句柄判坏参数");
    }
    /* Mul 的孩子里有空句柄 */
    {
        XmSymExpr mixed[2] = {nullptr, var};
        c.Status(XmSym_Mul(mixed, 2, &prod), XM_BAD_PARAM, "Mul 的孩子含空句柄判坏参数");
    }
    /* Func 的实参里有空句柄 */
    {
        XmSymExpr mixed[1] = {nullptr};
        c.Status(XmSym_Func(XM_SYM_FUNC_SIN, mixed, 1, &fn), XM_BAD_PARAM, "Func 的实参含空句柄判坏参数");
    }

    XmRational_Release(third);
    XmRational_Release(two);
    XmSym_Release(konst);
    XmSym_Release(var);
    XmSym_Release(sum);
    XmSym_Release(prod);
    XmSym_Release(pw);
    XmSym_Release(fn);
}

/// n 元扁平化（06 篇 §6 锚点 1）
void RunFlatten(xmt::Case& c)
{
    const int32_t n = 1000;
    std::vector<XmSymExpr> kids;
    kids.reserve(static_cast<size_t>(n));
    XmSymExpr leaf = nullptr;
    c.Status(XmSym_Var("u", &leaf), XM_OK, "扁平化：叶子变量构造成功");
    for (int32_t i = 0; i < n; ++i) {
        kids.push_back(leaf);
    }
    XmSymExpr add = nullptr;
    c.Status(XmSym_Add(kids.data(), n, &add), XM_OK, "扁平化：n = 1000 的 Add 构造成功");
    c.Check(add != nullptr, "扁平化：Add 产出非空句柄");
    c.Check(xm::sym::XmI_NodeChildCount(add) == 1000u, "扁平化：Add 的孩子数 = 1000（不是二叉左链）");
    c.Check(xm::sym::XmI_NodeDepth(add) <= 2u, "扁平化：Add 的树深 ≤ 2");
    XmSymExpr mul = nullptr;
    c.Status(XmSym_Mul(kids.data(), n, &mul), XM_OK, "扁平化：n = 1000 的 Mul 构造成功");
    c.Check(xm::sym::XmI_NodeChildCount(mul) == 1000u, "扁平化：Mul 的孩子数 = 1000");
    c.Check(xm::sym::XmI_NodeDepth(mul) <= 2u, "扁平化：Mul 的树深 ≤ 2");
    XmSym_Release(mul);
    XmSym_Release(add);
    XmSym_Release(leaf);
}

/// 不可变性（06 篇 §6 锚点 2）与精确常量（锚点 3）
void RunImmutable(xmt::Case& c)
{
    XmRational third = MakeRat(1, 3);
    XmSymExpr konst = nullptr;
    c.Status(XmSym_Const(third, &konst), XM_OK, "不可变性：常量构造成功");
    const uint32_t hashBefore = xm::sym::XmI_NodeHash(konst);
    const std::string textBefore = ExportText(konst);
    c.Check(textBefore.find("(const 1/3)") != std::string::npos, "锚点 3：常量 1/3 逐字写成 (const 1/3)");

    /* 一串与该子树无关的操作（构造 / 释放） */
    {
        XmSymExpr tmp = nullptr;
        XmSym_Var("z", &tmp);
        XmSymExpr other = nullptr;
        XmSym_Add(&tmp, 1, &other);
        XmSym_Release(other);
        XmSym_Release(tmp);
    }
    const uint32_t hashAfter = xm::sym::XmI_NodeHash(konst);
    const std::string textAfter = ExportText(konst);
    c.Check(hashBefore == hashAfter, "锚点 2：连续操作后节点哈希不变");
    c.Check(textBefore == textAfter, "锚点 2：连续操作后导出文本不变");

    /* 既约化：2/4 存成 1/2，导出仍是既约形式 */
    XmRational quarters = MakeRat(2, 4);
    XmSymExpr red = nullptr;
    c.Status(XmSym_Const(quarters, &red), XM_OK, "常量 2/4 构造成功");
    const std::string redText = ExportText(red);
    c.Check(redText.find("(const 1/2)") != std::string::npos, "常量以既约形式保存（2/4 ⇒ 1/2）");
    XmRational six = MakeRat(6, 1);
    XmSymExpr sixExpr = nullptr;
    c.Status(XmSym_Const(six, &sixExpr), XM_OK, "常量 6/1 构造成功");
    const std::string sixText = ExportText(sixExpr);
    c.Check(sixText.find("(const 6/1)") != std::string::npos, "分母为 1 时也写成 n/1（唯一写法）");

    XmRational_Release(third);
    XmRational_Release(quarters);
    XmRational_Release(six);
    XmSym_Release(konst);
    XmSym_Release(red);
    XmSym_Release(sixExpr);
}

/// 子树共享与引用计数语义
void RunSharing(xmt::Case& c)
{
    XmRational third = MakeRat(1, 3);
    XmSymExpr child = nullptr;
    XmSym_Const(third, &child);
    XmSymExpr other = nullptr;
    XmSym_Var("y", &other);
    XmSymExpr kids[2] = {child, other};
    XmSymExpr parent = nullptr;
    c.Status(XmSym_Add(kids, 2, &parent), XM_OK, "共享：父节点构造成功");

    const std::string parentText = ExportText(parent);
    const uint32_t parentHash = xm::sym::XmI_NodeHash(parent);

    /* 释放一个子句柄 ⇒ 父树仍可读（父节点自己持有一份引用） */
    XmSym_Release(other);
    c.Check(ExportText(parent) == parentText, "共享：释放子句柄后父树文本不变");
    c.Check(xm::sym::XmI_NodeHash(parent) == parentHash, "共享：释放子句柄后父树哈希不变");

    /* 释放父节点 ⇒ 子句柄仍可单独使用（父节点持有的那份引用在释放时归还） */
    XmSym_Release(parent);
    c.Check(ExportText(child) == "(xsx 1 (const 1/3))", "共享：释放父节点后子句柄仍可单独使用");

    /* 同一子节点在同一个父节点里出现两次（引用计数按槽位计） */
    XmSymExpr twice[2] = {child, child};
    XmSymExpr parent2 = nullptr;
    c.Status(XmSym_Add(twice, 2, &parent2), XM_OK, "共享：同一孩子出现两次的父节点构造成功");
    const std::string parent2Text = ExportText(parent2);
    XmSym_Release(child);
    c.Check(ExportText(parent2) == parent2Text, "共享：释放子句柄后父树（含重复孩子）文本不变");
    XmSym_Release(parent2);

    XmRational_Release(third);
}

/// 精确有理求值（06 篇 §6 锚点 5）与失败态可区分
void RunExactEval(xmt::Case& c)
{
    XmRational third = MakeRat(1, 3);
    XmRational half   = MakeRat(1, 2);
    XmRational two    = MakeRat(2, 1);
    XmRational three  = MakeRat(3, 1);
    XmRational root2  = MakeRat(1, 2);
    XmRational neg1   = MakeRat(-1, 1);
    XmRational zero   = MakeRat(0, 1);

    XmSymExpr cThird = nullptr;
    XmSym_Const(third, &cThird);
    XmSymExpr cHalf = nullptr;
    XmSym_Const(half, &cHalf);
    XmSymExpr cTwo = nullptr;
    XmSym_Const(two, &cTwo);
    XmSymExpr cThree = nullptr;
    XmSym_Const(three, &cThree);
    XmSymExpr cNeg1 = nullptr;
    XmSym_Const(neg1, &cNeg1);
    XmSymExpr cZero = nullptr;
    XmSym_Const(zero, &cZero);
    XmSymExpr cVar = nullptr;
    XmSym_Var("x", &cVar);

    XmRational value = nullptr;
    XmCert cert      = XM_CERT_INCONCLUSIVE;

    /* 1/3 */
    c.Status(XmSym_EvaluateRational(cThird, nullptr, 0, &value, &cert), XM_OK, "求值：常量 1/3 成功");
    c.Check(cert == XM_CERT_EXACT, "求值：常量 1/3 的可判定性是 EXACT");
    {
        int64_t n = 0;
        int64_t d = 0;
        c.Check(RatNumDen(value, &n, &d), "求值：常量 1/3 的结果可取分子分母");
        c.Check((n == 1) && (d == 3), "求值：常量 1/3 的结果是 1/3（逐位相等）");
    }
    XmRational_Release(value);

    /* 1/2 + 1/3 = 5/6 */
    {
        XmSymExpr add[2] = {cHalf, cThird};
        XmSymExpr sum = nullptr;
        XmSym_Add(add, 2, &sum);
        value = nullptr;
        cert  = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_EvaluateRational(sum, nullptr, 0, &value, &cert), XM_OK, "求值：1/2 + 1/3 成功");
        int64_t n = 0;
        int64_t d = 0;
        c.Check(RatNumDen(value, &n, &d), "求值：1/2 + 1/3 的结果可取分子分母");
        c.Check((n == 5) && (d == 6), "求值：1/2 + 1/3 = 5/6（手算逐位相等）");
        c.Check(cert == XM_CERT_EXACT, "求值：1/2 + 1/3 的可判定性是 EXACT");
        XmRational_Release(value);
        XmSym_Release(sum);
    }

    /* (2/3) * (3/4) = 1/2 */
    {
        XmRational twoThirds = MakeRat(2, 3);
        XmRational threeFourths = MakeRat(3, 4);
        XmSymExpr a = nullptr;
        XmSymExpr b = nullptr;
        XmSym_Const(twoThirds, &a);
        XmSym_Const(threeFourths, &b);
        XmSymExpr mul[2] = {a, b};
        XmSymExpr prod = nullptr;
        XmSym_Mul(mul, 2, &prod);
        value = nullptr;
        cert  = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_EvaluateRational(prod, nullptr, 0, &value, &cert), XM_OK, "求值：2/3 * 3/4 成功");
        int64_t n = 0;
        int64_t d = 0;
        c.Check(RatNumDen(value, &n, &d), "求值：2/3 * 3/4 的结果可取分子分母");
        c.Check((n == 1) && (d == 2), "求值：2/3 * 3/4 = 1/2（手算逐位相等）");
        XmRational_Release(value);
        XmSym_Release(prod);
        XmSym_Release(a);
        XmSym_Release(b);
        XmRational_Release(twoThirds);
        XmRational_Release(threeFourths);
    }

    /* 2^3 = 8；2^-1 = 1/2；2^0 = 1 */
    {
        XmSymExpr pw = nullptr;
        XmSym_Pow(cTwo, three, &pw);
        value = nullptr;
        cert  = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_EvaluateRational(pw, nullptr, 0, &value, &cert), XM_OK, "求值：2^3 成功");
        int64_t n = 0;
        int64_t d = 0;
        c.Check(RatNumDen(value, &n, &d), "求值：2^3 的结果可取分子分母");
        c.Check((n == 8) && (d == 1), "求值：2^3 = 8");
        XmRational_Release(value);
        XmSym_Release(pw);
    }
    {
        XmSymExpr pw = nullptr;
        XmSym_Pow(cTwo, neg1, &pw);
        value = nullptr;
        cert  = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_EvaluateRational(pw, nullptr, 0, &value, &cert), XM_OK, "求值：2^-1 成功");
        int64_t n = 0;
        int64_t d = 0;
        c.Check(RatNumDen(value, &n, &d), "求值：2^-1 的结果可取分子分母");
        c.Check((n == 1) && (d == 2), "求值：2^-1 = 1/2");
        XmRational_Release(value);
        XmSym_Release(pw);
    }
    {
        XmSymExpr pw = nullptr;
        XmSym_Pow(cTwo, zero, &pw);
        value = nullptr;
        cert  = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_EvaluateRational(pw, nullptr, 0, &value, &cert), XM_OK, "求值：2^0 成功");
        int64_t n = 0;
        int64_t d = 0;
        c.Check(RatNumDen(value, &n, &d), "求值：2^0 的结果可取分子分母");
        c.Check((n == 1) && (d == 1), "求值：2^0 = 1");
        XmRational_Release(value);
        XmSym_Release(pw);
    }
    /* 0 的负整数次幂 ⇒ 值域外 */
    {
        XmSymExpr pw = nullptr;
        XmSym_Pow(cZero, neg1, &pw);
        value = nullptr;
        cert  = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_EvaluateRational(pw, nullptr, 0, &value, &cert), XM_DOMAIN, "求值：0^-1 判值域外");
        c.Check(value == nullptr, "求值：0^-1 失败时不写出参");
        XmSym_Release(pw);
    }

    /* 含变量 ⇒ 坏参数（入参内容问题） */
    {
        value = nullptr;
        cert  = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_EvaluateRational(cVar, nullptr, 0, &value, &cert), XM_BAD_PARAM,
                 "求值：含变量节点判坏参数");
        c.Check(value == nullptr, "求值：含变量时不出写参");
    }
    /* 非整次幂 ⇒ 不支持（能力缺失） */
    {
        XmSymExpr pw = nullptr;
        XmSym_Pow(cTwo, root2, &pw);
        value = nullptr;
        cert  = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_EvaluateRational(pw, nullptr, 0, &value, &cert), XM_UNSUPPORTED,
                 "求值：非整次幂判不支持");
        c.Check(value == nullptr, "求值：非整次幂时不出写参");
        XmSym_Release(pw);
    }
    /* 命名函数节点 ⇒ 不支持 */
    {
        XmSymExpr args[1] = {cThird};
        XmSymExpr fn = nullptr;
        XmSym_Func(XM_SYM_FUNC_SIN, args, 1, &fn);
        value = nullptr;
        cert  = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_EvaluateRational(fn, nullptr, 0, &value, &cert), XM_UNSUPPORTED,
                 "求值：命名函数节点判不支持");
        c.Check(value == nullptr, "求值：命名函数节点时不出写参");
        XmSym_Release(fn);
    }
    /* 绑定形状校验 */
    {
        value = nullptr;
        cert  = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_EvaluateRational(cThird, nullptr, -1, &value, &cert), XM_BAD_PARAM,
                 "求值：绑定个数为负判坏参数");
        c.Status(XmSym_EvaluateRational(cThird, nullptr, 1, &value, &cert), XM_BAD_PARAM,
                 "求值：绑定个数非零而绑定数组为空判坏参数");
        c.Status(XmSym_EvaluateRational(nullptr, nullptr, 0, &value, &cert), XM_BAD_PARAM,
                 "求值：表达式为空判坏参数");
        c.Status(XmSym_EvaluateRational(cThird, nullptr, 0, nullptr, &cert), XM_BAD_PARAM,
                 "求值：结果出参为空判坏参数");
        c.Status(XmSym_EvaluateRational(cThird, nullptr, 0, &value, nullptr), XM_BAD_PARAM,
                 "求值：可判定性出参为空判坏参数");
    }

    /* 锚点 30（性质测试）：1000 组随机**常量子式**的精确求值结果与**手算**逐位相等
     * （期望值由测试内的最小有理数运算算出 ⇒ 不依赖被测实现；
     *   精确相等蕴含误差为零 ⇒ 比「误差落在界内」的属性测试**更强**） */
    {
        Rng rng(20261024u);
        int evaluated = 0;
        int mismatches = 0;
        for (int i = 0; i < 1000; ++i) {
            Rat expect{0, 1};
            XmSymExpr e = MakeRandomConstExpr(rng, 3, &expect);
            if (e == nullptr) {
                continue;
            }
            XmRational v = nullptr;
            XmCert  certOne = XM_CERT_INCONCLUSIVE;
            if (!XM_SUCCEEDED(XmSym_EvaluateRational(e, nullptr, 0, &v, &certOne))) {
                ++mismatches;
                XmSym_Release(e);
                continue;
            }
            int64_t n = 0;
            int64_t d = 0;
            if (!RatNumDen(v, &n, &d) || (n != expect.num) || (d != expect.den) ||
                (certOne != XM_CERT_EXACT)) {
                ++mismatches;
            }
            ++evaluated;
            XmRational_Release(v);
            XmSym_Release(e);
        }
        c.Check(evaluated == 1000, "锚点 30：1000 组随机常量子式全部求值成功");
        c.Check(mismatches == 0, "锚点 30：1000 组随机常量子式的精确求值结果与手算逐位相等");
    }

    XmRational_Release(third);
    XmRational_Release(half);
    XmRational_Release(two);
    XmRational_Release(three);
    XmRational_Release(root2);
    XmRational_Release(neg1);
    XmRational_Release(zero);
    XmSym_Release(cThird);
    XmSym_Release(cHalf);
    XmSym_Release(cTwo);
    XmSym_Release(cThree);
    XmSym_Release(cNeg1);
    XmSym_Release(cZero);
    XmSym_Release(cVar);
}

/// 实际误差（**独立参照**：把精确有理数换算到 long double（64 位尾数）后相减
/// ⇒ 参照自身的相对误差 ≤ 2^-64，比被测路径的 2^-53 小 11 个数量级 ⇒ 判定有判别力；
///   **不复用被测路径**：被测路径 = 精确有理 → `XmRational_ToDouble` → double）
long double ActualError(double v, const Rat& q)
{
    const long double exact = static_cast<long double>(q.num) / static_cast<long double>(q.den);
    return std::fabs(static_cast<long double>(v) - exact);
}

/// 把 f64 入口的三个出参**逐字节**打包（避开结构体填充 ⇒ 逐字节比对才有意义）
size_t PackF64Outs(const double* value, const XmErrBound* err, const XmCert* cert,
                   unsigned char* dst, size_t cap)
{
    const size_t need = sizeof(double) + sizeof(XmErrBound) + sizeof(XmCert);
    if (cap < need) {
        return 0;
    }
    std::memcpy(dst, value, sizeof(double));
    std::memcpy(dst + sizeof(double), err, sizeof(XmErrBound));
    std::memcpy(dst + sizeof(double) + sizeof(XmErrBound), cert, sizeof(XmCert));
    return need;
}

/// f64 求值（06 篇 §6 锚点 4 / 7 / 28 / 37 / 38）：正例（逐位 + 契约推导的误差界
/// + 可判定性）、负例（逐字节守值）、1000 组性质测试
void RunF64Eval(xmt::Case& c)
{
    /* ── 正例 ①：1/3（锚点 4 / 37 / 38） ── */
    {
        XmRational third = MakeRat(1, 3);
        XmSymExpr konst = nullptr;
        XmSym_Const(third, &konst);
        double    value = 0.0;
        XmErrBound err = {0.0, 0.0};
        XmCert    cert = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_Evaluate(konst, nullptr, 0, &value, &err, &cert), XM_OK,
                 "f64 求值：常量子式 1/3 求值成功");
        const double ref = 1.0 / 3.0;
        c.Check(SameBytes(&value, &ref, sizeof(double)), "锚点 4：1/3 的 f64 结果与 1.0/3.0 逐位相同");
        c.Check(cert == XM_CERT_BOUNDED, "锚点 38：可判定性是 BOUNDED（误差界可证）");
        c.Check(cert != XM_CERT_EXACT, "锚点 38：可判定性不是 EXACT（f64 结果不精确）");
        c.Check(cert != XM_CERT_UNVERIFIED, "锚点 38：可判定性不是 UNVERIFIED（本路径的界可证）");
        /* 误差界 = **契约推导值**（不是观测反推）：|v−q| ≤ |v|·2^-50 */
        const double expectAbs = std::fabs(value) * 0x1p-50;
        const double expectRel = 0x1p-50;
        c.Check(SameBytes(&err.abs, &expectAbs, sizeof(double)),
                "锚点 37：绝对误差界 = |v| · 2^-50（由转换契约推导）");
        c.Check(SameBytes(&err.rel, &expectRel, sizeof(double)),
                "锚点 37：相对误差界 = 2^-50（由转换契约推导）");
        c.Check(err.abs > 0.0, "D-72：非零值的绝对误差界 > 0（上界非零 ⇒ 不得报 EXACT）");
        const long double actual = ActualError(value, Rat{1, 3});
        c.Check(actual <= static_cast<long double>(err.abs),
                "锚点 4：实际误差落在 err.abs 界内（long double 独立参照）");
        XmRational_Release(third);
        XmSym_Release(konst);
    }

    /* ── 正例 ②：2^3 = 8（整数次幂那条修好的路径） ── */
    {
        XmRational two = MakeRat(2, 1);
        XmRational three = MakeRat(3, 1);
        XmSymExpr base = nullptr;
        XmSymExpr pw = nullptr;
        XmSym_Const(two, &base);
        XmSym_Pow(base, three, &pw);
        double    value = 0.0;
        XmErrBound err = {0.0, 0.0};
        XmCert    cert = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_Evaluate(pw, nullptr, 0, &value, &err, &cert), XM_OK, "f64 求值：2^3 求值成功");
        const double ref = 8.0;
        c.Check(SameBytes(&value, &ref, sizeof(double)), "f64 求值：2^3 = 8（逐位）");
        c.Check(cert == XM_CERT_BOUNDED, "f64 求值：2^3 的可判定性是 BOUNDED");
        XmRational_Release(two);
        XmRational_Release(three);
        XmSym_Release(pw);
        XmSym_Release(base);
    }

    /* ── 正例 ③：零 ⇒ 正零、界为 0、可判定性为 EXACT ── */
    {
        XmRational zero = MakeRat(0, 1);
        XmSymExpr konst = nullptr;
        XmSym_Const(zero, &konst);
        double    value = 1.0;
        XmErrBound err = {1.0, 1.0};
        XmCert    cert = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_Evaluate(konst, nullptr, 0, &value, &err, &cert), XM_OK, "f64 求值：零求值成功");
        const double posZero = 0.0;
        const double zeroBound = 0.0;
        c.Check(SameBytes(&value, &posZero, sizeof(double)), "f64 求值：零的结果是**正零**（位模式全 0）");
        c.Check(SameBytes(&err.abs, &zeroBound, sizeof(double)), "锚点 37：零的绝对误差界 = 0");
        c.Check(SameBytes(&err.rel, &zeroBound, sizeof(double)), "锚点 37：零的相对误差界 = 0");
        c.Check(cert == XM_CERT_EXACT, "D-72：零值的可判定性是 EXACT（上界为 0 ⇒ 可判定为精确）");
        XmRational_Release(zero);
        XmSym_Release(konst);
    }

    /* ── 负例（锚点 28）：每个都带**字节级**守值断言（03 篇 §3.3） ── */
    auto expectFail = [&c](const XmSymExpr e, XmStatus want, const char* what) {
        double    value = 0.0;
        XmErrBound err = {0.0, 0.0};
        XmCert    cert = XM_CERT_INCONCLUSIVE;
        unsigned char snap[64];
        unsigned char after[64];
        FillSentinel(&value, sizeof value);
        FillSentinel(&err, sizeof err);
        FillSentinel(&cert, sizeof cert);
        const size_t n = PackF64Outs(&value, &err, &cert, snap, sizeof snap);
        const XmStatus st = XmSym_Evaluate(e, nullptr, 0, &value, &err, &cert);
        c.Status(st, want, what);
        PackF64Outs(&value, &err, &cert, after, sizeof after);
        c.Check(SameBytes(snap, after, n), "锚点 28：失败时三个出参逐字节未动（哨兵 0xA5）");
    };
    {
        /* 含变量 ⇒ 坏参数 */
        XmSymExpr var = nullptr;
        XmSym_Var("x", &var);
        expectFail(var, XM_BAD_PARAM, "锚点 28：含变量节点判坏参数");
        XmSym_Release(var);
    }
    {
        /* 非整次幂 ⇒ 不支持 */
        XmRational two = MakeRat(2, 1);
        XmRational half = MakeRat(1, 2);
        XmSymExpr base = nullptr;
        XmSymExpr pw = nullptr;
        XmSym_Const(two, &base);
        XmSym_Pow(base, half, &pw);
        expectFail(pw, XM_UNSUPPORTED, "锚点 28：非整次幂判不支持");
        XmSym_Release(pw);
        XmSym_Release(base);
        XmRational_Release(two);
        XmRational_Release(half);
    }
    {
        /* 命名函数节点 ⇒ 不支持 */
        XmRational third = MakeRat(1, 3);
        XmSymExpr arg = nullptr;
        XmSym_Const(third, &arg);
        XmSymExpr args[1] = {arg};
        XmSymExpr fn = nullptr;
        XmSym_Func(XM_SYM_FUNC_SIN, args, 1, &fn);
        expectFail(fn, XM_UNSUPPORTED, "锚点 28：命名函数节点判不支持");
        XmSym_Release(fn);
        XmSym_Release(arg);
        XmRational_Release(third);
    }
    {
        /* 0^-1 ⇒ 值域外 */
        XmRational zero = MakeRat(0, 1);
        XmRational neg1 = MakeRat(-1, 1);
        XmSymExpr base = nullptr;
        XmSymExpr pw = nullptr;
        XmSym_Const(zero, &base);
        XmSym_Pow(base, neg1, &pw);
        expectFail(pw, XM_DOMAIN, "锚点 28：0^-1 判值域外");
        XmSym_Release(pw);
        XmSym_Release(base);
        XmRational_Release(zero);
        XmRational_Release(neg1);
    }
    {
        /* 指数 1025 ⇒ 能力边界（上限 1024） */
        XmRational two = MakeRat(2, 1);
        XmRational big = MakeRat(1025, 1);
        XmSymExpr base = nullptr;
        XmSymExpr pw = nullptr;
        XmSym_Const(two, &base);
        XmSym_Pow(base, big, &pw);
        expectFail(pw, XM_UNSUPPORTED, "锚点 28：指数幅值超上限（1025）判不支持");
        XmSym_Release(pw);
        XmSym_Release(base);
        XmRational_Release(two);
        XmRational_Release(big);
    }
    {
        /* 空入参 ⇒ 坏参数（与精确入口同口径） */
        double    value = 0.0;
        XmErrBound err = {0.0, 0.0};
        XmCert    cert = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_Evaluate(nullptr, nullptr, 0, &value, &err, &cert), XM_BAD_PARAM,
                 "锚点 28：空表达式判坏参数");
        c.Status(XmSym_Evaluate(nullptr, nullptr, 0, nullptr, nullptr, nullptr), XM_BAD_PARAM,
                 "锚点 28：全空入参判坏参数");
    }

    /* ── 性质测试（锚点 7）：1000 组随机常量子式，实际误差逐条落在 err.abs 界内 ── */
    {
        Rng rng(20261025u);
        int evaluated = 0;
        int violations = 0;
        int certViolations = 0;
        long double maxRatio = 0.0L;
        for (int i = 0; i < 1000; ++i) {
            Rat expect{0, 1};
            XmSymExpr e = MakeRandomConstExpr(rng, 3, &expect);
            if (e == nullptr) {
                continue;
            }
            double    value = 0.0;
            XmErrBound err = {0.0, 0.0};
            XmCert    cert = XM_CERT_INCONCLUSIVE;
            if (!XM_SUCCEEDED(XmSym_Evaluate(e, nullptr, 0, &value, &err, &cert))) {
                ++violations;
                XmSym_Release(e);
                continue;
            }
            /* 可判定性分两档（03 篇 §3.1）：真值为零 ⇒ EXACT（上界为 0 ⇒ 可判定
             * 为精确）；真值非零 ⇒ BOUNDED。⚠ 期望值由**手算**的有理数给出，
             * 不看被测路径的 cert ⇒ 判据有判别力。 */
            const bool   isZero = (expect.num == 0);
            const XmCert wantCert = isZero ? XM_CERT_EXACT : XM_CERT_BOUNDED;
            if (cert != wantCert) {
                ++certViolations;
            }
            const double wantRel = isZero ? 0.0 : 0x1p-50;
            if (!SameBytes(&err.rel, &wantRel, sizeof(double))) {
                ++certViolations;
            }
            if (isZero && (!SameBytes(&err.abs, &wantRel, sizeof(double)))) {
                ++certViolations;   /* 零值 ⇒ 绝对界也必须是 0 */
            }
            if ((!isZero) && (!(err.abs > 0.0))) {
                ++certViolations;   /* 非零值 ⇒ 绝对界必须为正 */
            }
            const long double actual = ActualError(value, expect);
            const long double bound = static_cast<long double>(err.abs);
            if (bound > 0.0L) {
                if (actual > bound) {
                    ++violations;
                }
                const long double ratio = actual / bound;
                if (ratio > maxRatio) {
                    maxRatio = ratio;
                }
            }
            ++evaluated;
            XmSym_Release(e);
        }
        std::printf("  [实测] f64: 随机常量子式=%d 实际误差/err.abs 最大比值=%.6Le\n",
                    evaluated, maxRatio);
        c.Check(evaluated == 1000, "锚点 7：1000 组随机常量子式全部求值成功");
        c.Check(violations == 0, "锚点 7：1000 组随机常量子式的实际误差逐条落在 err.abs 界内");
        c.Check(certViolations == 0, "锚点 7：1000 组随机常量子式的可判定性与误差界档位逐条相符");
        c.Check(maxRatio <= 1.0L, "锚点 7：实际误差与 err.abs 的最大比值不超过 1");
    }
}

/// D-72 零值 / 非零值的 `cert` 档位（03 篇 §3.1：「上界为 0 的充要条件是
/// 『可判定为精确』」⇒ 零值必须报 `XM_CERT_EXACT`，非零值报 `XM_CERT_BOUNDED`）
/// @note 三条判据各自独立：① 零值档位；② 非零值档位；③ 失败路径三出参
///       **打包逐字节**守值（22 篇 §3.1；不用「数值看起来没变」）。
void RunF64CertTier(xmt::Case& c)
{
    /* ① 真值为零 ⇒ cert == XM_CERT_EXACT 且 err.abs == 0 且 err.rel == 0 */
    {
        XmRational zero = MakeRat(0, 1);
        XmSymExpr konst = nullptr;
        XmSym_Const(zero, &konst);
        double    value = 1.0;
        XmErrBound err = {1.0, 1.0};
        XmCert    cert = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_Evaluate(konst, nullptr, 0, &value, &err, &cert), XM_OK,
                 "D-72：零值表达式求值成功");
        const double zeroBound = 0.0;
        c.Check(cert == XM_CERT_EXACT, "D-72：零值的可判定性是 EXACT");
        c.Check(SameBytes(&err.abs, &zeroBound, sizeof(double)), "D-72：零值的绝对误差界 = 0");
        c.Check(SameBytes(&err.rel, &zeroBound, sizeof(double)), "D-72：零值的相对误差界 = 0");
        c.Check(cert != XM_CERT_BOUNDED,
                "D-72：零值不得报 BOUNDED（上界为 0 ⇒ 03 篇 §3.1 强制 EXACT）");
        XmRational_Release(zero);
        XmSym_Release(konst);
    }

    /* ② 真值非零 ⇒ cert == XM_CERT_BOUNDED 且 err.abs > 0 且 err.rel == 2^-50 */
    {
        XmRational third = MakeRat(1, 3);
        XmSymExpr konst = nullptr;
        XmSym_Const(third, &konst);
        double    value = 0.0;
        XmErrBound err = {0.0, 0.0};
        XmCert    cert = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_Evaluate(konst, nullptr, 0, &value, &err, &cert), XM_OK,
                 "D-72：非零值表达式求值成功");
        const double expectRel = 0x1p-50;
        c.Check(cert == XM_CERT_BOUNDED, "D-72：非零值的可判定性是 BOUNDED");
        c.Check(cert != XM_CERT_EXACT, "D-72：非零值不得报 EXACT（f64 结果不精确）");
        c.Check(err.abs > 0.0, "D-72：非零值的绝对误差界 > 0");
        c.Check(SameBytes(&err.rel, &expectRel, sizeof(double)), "D-72：非零值的相对误差界 = 2^-50");
        XmRational_Release(third);
        XmSym_Release(konst);
    }

    /* ③ 失败路径三出参**打包逐字节**守值（哨兵 0xA5；22 篇 §3.1） */
    {
        XmRational third = MakeRat(1, 3);
        XmSymExpr var = nullptr;
        XmSym_Var("x", &var);
        double    value = 0.0;
        XmErrBound err = {0.0, 0.0};
        XmCert    cert = XM_CERT_INCONCLUSIVE;
        unsigned char snap[64];
        unsigned char after[64];
        FillSentinel(&value, sizeof value);
        FillSentinel(&err, sizeof err);
        FillSentinel(&cert, sizeof cert);
        const size_t n = PackF64Outs(&value, &err, &cert, snap, sizeof snap);
        c.Check(n > 0u, "D-72：失败路径的出参打包成功（判据自身非空）");
        const XmStatus st = XmSym_Evaluate(var, nullptr, 0, &value, &err, &cert);
        c.Status(st, XM_BAD_PARAM, "D-72：含变量节点判坏参数");
        PackF64Outs(&value, &err, &cert, after, sizeof after);
        c.Check(SameBytes(snap, after, n), "D-72：失败时三个出参打包逐字节未动");
        XmSym_Release(var);
        XmRational_Release(third);
    }
}

/// 引用计数 / 句柄守恒的**白盒守卫**（**不依赖消毒器**；文件头 R6）
/// @note 判据：解析 N 个表达式并全部 `XmSym_Release` 后，**活节点计数必须回到
///       基线** ⇒ 父节点多持一份 / 创建者 adopt 之后多留一份 ⇒ 计数回不到基线
///       ⇒ 断言红（在**普通构建**下即可红，不必等消毒器档）。
/// @note 两层基线：① `localBase` = 本组起点的计数 ⇒ 抓「本组自己」的失衡；
///       ② `suiteNodeBase` = **整个套件起点**的计数 ⇒ 抓「任何用例组」遗留的
///       节点（把本组放在套件**最后**跑，才能覆盖到前面的用例组）。
/// @note 覆盖面：XSX 的四个 adopt 点（`add` / `mul` / `func` / `call` / `pow`）
///       + 一条早退路径（`XmI_RationalToInt` 的整数句柄）。
void RunAccounting(xmt::Case& c, const uint64_t suiteNodeBase)
{
    const uint64_t localBase = xm::sym::XmI_NodeLiveCount();
    const uint64_t bigBase   = xm::sym::XmI_LiveBigIntCount();

    /* 五个文档逐一覆盖 XsxReader 的四个 adopt 点 */
    static const char* kDocs[] = {
        "(xsx 1 (add (var x) (const 1/3)))",
        "(xsx 1 (mul (var x) (const 1/3) (const 2/5)))",
        "(xsx 1 (pow (var x) (const 3/1)))",
        "(xsx 1 (func 0 (var x)))",
        "(xsx 1 (call f (var x) (var y)))",
    };
    const size_t nDocs = sizeof(kDocs) / sizeof(kDocs[0]);

    std::vector<XmSymExpr> parsed;
    parsed.reserve(nDocs);
    int importFailures = 0;
    for (size_t i = 0; i < nDocs; ++i) {
        XmSymExpr e = nullptr;
        if (!XM_SUCCEEDED(XmSym_ImportXsx(kDocs[i], std::strlen(kDocs[i]), &e))) {
            ++importFailures;
            continue;
        }
        parsed.push_back(e);
    }
    c.Check(importFailures == 0, "守恒守卫：五个 XSX 文档全部导入成功");
    c.Check(parsed.size() == nDocs, "守恒守卫：导入产出非空句柄");

    /* 判据自身可靠：解析期间活节点计数**必须涨上去**（否则「回到基线」是空断言） */
    const uint64_t nodePeak = xm::sym::XmI_NodeLiveCount();
    c.Check(nodePeak > localBase, "守恒守卫：解析期间活节点计数上涨（判据自身非空）");

    for (size_t i = 0; i < parsed.size(); ++i) {
        XmSym_Release(parsed[i]);
    }
    c.Check(xm::sym::XmI_NodeLiveCount() == localBase,
            "守恒守卫：本组的节点全部归还（父子引用计数配平）");

    /* 早退路径的整数句柄：「非整次幂」⇒ XM_UNSUPPORTED ⇒ 句柄必须已归还 */
    {
        XmRational two  = MakeRat(2, 1);
        XmRational half = MakeRat(1, 2);
        XmSymExpr base = nullptr;
        XmSymExpr pw = nullptr;
        XmSym_Const(two, &base);
        XmSym_Pow(base, half, &pw);
        double    value = 0.0;
        XmErrBound err = {0.0, 0.0};
        XmCert    cert = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_Evaluate(pw, nullptr, 0, &value, &err, &cert), XM_UNSUPPORTED,
                 "守恒守卫：非整次幂判不支持（走早退路径）");
        c.Check(xm::sym::XmI_LiveBigIntCount() == bigBase,
                "守恒守卫：早退路径不残留 XmBigInt 句柄");
        XmSym_Release(pw);
        XmSym_Release(base);
        XmRational_Release(two);
        XmRational_Release(half);
    }
    /* 早退路径之后，节点计数仍必须回到本组起点 */
    c.Check(xm::sym::XmI_NodeLiveCount() == localBase,
            "守恒守卫：早退路径之后活节点计数仍回到本组起点");
    /* 套件级终检：整个套件跑完 ⇒ 活节点计数必须回到**套件起点**的基线
     * ⇒ 前面任何用例组遗留的节点都会被这条抓住 */
    c.Check(xm::sym::XmI_NodeLiveCount() == suiteNodeBase,
            "守恒守卫：整个套件跑完后活节点计数回到套件起点基线（无任何用例组遗留节点）");
}

/// 能力归属路由表（06 篇 §6 锚点 9、锚点 10）
void RunCapability(xmt::Case& c)
{
    struct Expect {
        XmSymCapId capId;
        int32_t    internalProvider;
        int32_t    externalProvider;
        int32_t    action;
    };
    const Expect expects[] = {
        {XM_SYM_CAP_CONST_FOLD, 1, 0, XM_SYM_ACTION_INTERNAL},
        {XM_SYM_CAP_EVAL_F64, 1, 0, XM_SYM_ACTION_INTERNAL},
        {XM_SYM_CAP_EVAL_EXACT_RATIONAL, 1, 0, XM_SYM_ACTION_INTERNAL},
        {XM_SYM_CAP_EXACT_EQUALITY, 1, 1, XM_SYM_ACTION_UNSUPPORTED},
        {XM_SYM_CAP_SIMPLIFY, 0, 1, XM_SYM_ACTION_EXTERNAL},
        {XM_SYM_CAP_DIFF, 0, 1, XM_SYM_ACTION_EXTERNAL},
        {XM_SYM_CAP_INTEGRATE, 0, 1, XM_SYM_ACTION_EXTERNAL},
        {XM_SYM_CAP_SERIES, 0, 1, XM_SYM_ACTION_EXTERNAL},
        {XM_SYM_CAP_SOLVE, 0, 1, XM_SYM_ACTION_EXTERNAL},
        {XM_SYM_CAP_PRINT_LATEX, 0, 1, XM_SYM_ACTION_EXTERNAL},
        {XM_SYM_CAP_PRINT_MATHML, 0, 1, XM_SYM_ACTION_EXTERNAL},
    };
    for (size_t i = 0; i < (sizeof(expects) / sizeof(expects[0])); ++i) {
        XmSymCapability cap{};
        FillSentinel(&cap, sizeof cap);
        cap.structSize = sizeof(XmSymCapability);
        cap.capId      = static_cast<int32_t>(expects[i].capId);
        c.Status(XmSym_Capability(static_cast<int32_t>(expects[i].capId), &cap), XM_OK,
                 "能力查询成功");
        c.Check(cap.internalProvider == expects[i].internalProvider,
                "能力表：内置提供者字段逐条相等");
        c.Check(cap.externalProvider == expects[i].externalProvider,
                "能力表：外部提供者字段逐条相等");
        c.Check(cap.action == expects[i].action, "能力表：本构型下的处置逐条相等");
        c.Check(cap.capId == static_cast<int32_t>(expects[i].capId), "能力表：回填的能力标识相等");
    }
    /* 七个"外部负责"的能力：内置提供者恒为 0 */
    const XmSymCapId externalOnes[] = {XM_SYM_CAP_SIMPLIFY, XM_SYM_CAP_DIFF, XM_SYM_CAP_INTEGRATE,
                                       XM_SYM_CAP_SERIES, XM_SYM_CAP_SOLVE, XM_SYM_CAP_PRINT_LATEX,
                                       XM_SYM_CAP_PRINT_MATHML};
    for (size_t i = 0; i < (sizeof(externalOnes) / sizeof(externalOnes[0])); ++i) {
        XmSymCapability cap{};
        FillSentinel(&cap, sizeof cap);
        cap.structSize = sizeof(XmSymCapability);
        cap.capId      = static_cast<int32_t>(externalOnes[i]);
        c.Status(XmSym_Capability(static_cast<int32_t>(externalOnes[i]), &cap), XM_OK,
                 "能力查询（外部负责项）成功");
        c.Check(cap.internalProvider == 0, "能力表：外部负责项的内置提供者恒为 0");
        c.Check(cap.action == XM_SYM_ACTION_EXTERNAL, "能力表：外部负责项的处置是交给外部后端");
    }
    /* 失败路径 */
    {
        XmSymCapability cap{};
        FillSentinel(&cap, sizeof cap);
        cap.structSize = sizeof(XmSymCapability);
        c.Status(XmSym_Capability(999, &cap), XM_BAD_PARAM, "能力查询：标识越界判坏参数");
        c.Status(XmSym_Capability(XM_SYM_CAP_SIMPLIFY, nullptr), XM_BAD_PARAM,
                 "能力查询：出参为空判坏参数");
        cap.structSize = sizeof(XmSymCapability) - 1u;
        c.Status(XmSym_Capability(XM_SYM_CAP_SIMPLIFY, &cap), XM_BAD_PARAM,
                 "能力查询：结构尺寸不匹配判坏参数");
    }
}

/// 随机构造一个**常量子式**，并同时给出「手算期望值」（量级受控 ⇒ int64 不溢出）
XmSymExpr MakeRandomConstExpr(Rng& rng, int32_t depth, Rat* expect)
{
    /* 深度 0 一律是叶子 ⇒ 递归必然终止（量级随深度增长但受控在 int64 内） */
    const int32_t pick = (depth <= 0) ? 0 : rng.Below(6);
    if (pick == 0) {
        const int64_t num = static_cast<int64_t>(rng.Below(19)) - 9;
        const int64_t den = static_cast<int64_t>(rng.Below(5)) + 1;
        XmRational r = MakeRat(num, den);
        XmSymExpr e = nullptr;
        if ((r == nullptr) || !XM_SUCCEEDED(XmSym_Const(r, &e))) {
            if (r != nullptr) {
                XmRational_Release(r);
            }
            return nullptr;
        }
        XmRational_Release(r);
        *expect = RatNorm({num, den});
        return e;
    }
    if (pick == 1 || pick == 2 || pick == 3) {
        /* 幂：底数是子式，指数取 0..2（非负整次幂 ⇒ 精确有理） */
        Rat baseRat{0, 1};
        XmSymExpr base = MakeRandomConstExpr(rng, depth - 1, &baseRat);
        if (base == nullptr) {
            return nullptr;
        }
        const int64_t exp = static_cast<int64_t>(rng.Below(3));
        XmRational expRat = MakeRat(exp, 1);
        XmSymExpr e = nullptr;
        XmStatus st = XM_BAD_PARAM;
        if (expRat != nullptr) {
            st = XmSym_Pow(base, expRat, &e);
            XmRational_Release(expRat);
        }
        XmSym_Release(base);
        if (!XM_SUCCEEDED(st)) {
            return nullptr;
        }
        *expect = RatPow(baseRat, exp);
        return e;
    }
    /* 加（pick == 4）/ 乘（pick == 5）：2 个孩子（量级受控） */
    const bool isAdd = (pick == 4);
    Rat kids[2];
    XmSymExpr kidExprs[2];
    for (int32_t i = 0; i < 2; ++i) {
        kidExprs[i] = MakeRandomConstExpr(rng, depth - 1, &kids[i]);
        if (kidExprs[i] == nullptr) {
            XmSym_Release(kidExprs[0]);
            return nullptr;
        }
    }
    XmSymExpr e = nullptr;
    const XmStatus st = isAdd ? XmSym_Add(kidExprs, 2, &e) : XmSym_Mul(kidExprs, 2, &e);
    XmSym_Release(kidExprs[0]);
    XmSym_Release(kidExprs[1]);
    if (!XM_SUCCEEDED(st)) {
        return nullptr;
    }
    *expect = isAdd ? RatAdd(kids[0], kids[1]) : RatMul(kids[0], kids[1]);
    return e;
}

/// XSX 往返（锚点 15）与常量精确性（锚点 18）
void RunXsxRoundTrip(xmt::Case& c)
{
    Rng rng(20261023u);
    int failures = 0;
    int textFailures = 0;
    int decimalHits  = 0;
    for (int i = 0; i < 1000; ++i) {
        XmSymExpr e = MakeRandomExpr(rng, 3);
        if (e == nullptr) {
            ++failures;
            continue;
        }
        const std::string text = ExportText(e);
        if (text.empty()) {
            ++failures;
            XmSym_Release(e);
            continue;
        }
        /* 锚点 18：常量恒为 分子/分母，且不出现十进制浮点字面量 */
        if (text.find('.') != std::string::npos) {
            ++decimalHits;
        }
        XmSymExpr back = nullptr;
        if (!XM_SUCCEEDED(XmSym_ImportXsx(text.c_str(), text.size(), &back))) {
            ++failures;
            XmSym_Release(e);
            continue;
        }
        int32_t same = 0;
        if (!XM_SUCCEEDED(XmSym_StructuralEqual(e, back, &same)) || (same != 1)) {
            ++failures;
        }
        const std::string text2 = ExportText(back);
        if (text2 != text) {
            ++textFailures;
        }
        XmSym_Release(back);
        XmSym_Release(e);
    }
    c.Check(failures == 0, "锚点 15：1000 个随机表达式的 XSX 往返结构相等");
    c.Check(textFailures == 0, "锚点 15：1000 个随机表达式的 XSX 往返文本逐字节相同");
    c.Check(decimalHits == 0, "锚点 18：导出的 XSX 文本里不出现十进制浮点字面量");
}

/// XSX 版本不兼容与畸形输入（锚点 16、锚点 17）
void RunXsxMalformed(xmt::Case& c)
{
    struct Case1 {
        const char* text;
        const char* what;
    };
    const Case1 cases[] = {
        {"(xsx 2 (var x))", "主版本 ≠ 1"},
        {"(xsx 0 (var x))", "主版本为 0"},
        {"(xsx 1 (var x)", "括号不配对（缺右括号）"},
        {"(xsx 1 (var x)))", "括号不配对（多右括号）"},
        {"(xsx 1 (unknown x))", "未知节点种类"},
        {"(xsx 1 (const 1/0))", "分母为零"},
        {"(xsx 1 (const 1/-2))", "分母为负"},
        {"(xsx 1 (const 1))", "有理数缺分母"},
        {"(xsx 1 (const 1.5/2))", "十进制浮点字面量"},
        {"(xsx 1 (var 1x))", "非法变量名（首字符是数字）"},
        {"(xsx 1 (var x y))", "变量名含非法字符"},
        {"(xsx 1 (add (var x)))", "add 的孩子不足 2"},
        {"(xsx 1 (mul (var x)))", "mul 的孩子不足 2"},
        {"(xsx 1 (pow (var x) (var y)))", "pow 的指数不是常量节点"},
        {"(xsx 1 (func 99 (var x)))", "func 的函数号越界"},
        {"(xsx 1 (func 0 (var x) (var y)))", "func 的元数不符"},
        {"(xsx 1 (var x) trailing)", "尾部有多余内容"},
        {"(xsx 1", "文档不完整"},
    };
    for (size_t i = 0; i < (sizeof(cases) / sizeof(cases[0])); ++i) {
        XmSymExpr out = reinterpret_cast<XmSymExpr>(static_cast<uintptr_t>(0xA5A5A5A5u));
        unsigned char snapshot[sizeof(XmSymExpr)];
        std::memcpy(snapshot, &out, sizeof snapshot);
        const XmStatus st = XmSym_ImportXsx(cases[i].text, std::strlen(cases[i].text), &out);
        c.Status(st, XM_BAD_PARAM, cases[i].what);
        c.Check(SameBytes(snapshot, &out, sizeof snapshot), "畸形输入：出参保持哨兵不变（无半成品 IR）");
    }
    /* 合法的最小文档 */
    {
        const char* good = "(xsx 1 (var x))";
        XmSymExpr out = nullptr;
        c.Status(XmSym_ImportXsx(good, std::strlen(good), &out), XM_OK, "合法最小文档导入成功");
        c.Check(out != nullptr, "合法最小文档产出非空句柄");
        c.Check(ExportText(out) == good, "合法最小文档往返文本相同");
        XmSym_Release(out);
    }
    /* 空白不承载语义 */
    {
        const char* spaced = "(xsx 1\n  (add\n    (var x)\n    (const 1/3))\n)";
        XmSymExpr out = nullptr;
        c.Status(XmSym_ImportXsx(spaced, std::strlen(spaced), &out), XM_OK, "含换行与缩进的文档导入成功");
        c.Check(ExportText(out) == "(xsx 1 (add (var x) (const 1/3)))", "空白不承载语义：导出文本归一");
        XmSym_Release(out);
    }
    /* binds 段：校验但不保留 */
    {
        const char* withBinds = "(xsx 1 (var x) (binds x=1/3))";
        XmSymExpr out = nullptr;
        c.Status(XmSym_ImportXsx(withBinds, std::strlen(withBinds), &out), XM_OK, "含 binds 段的文档导入成功");
        c.Check(ExportText(out) == "(xsx 1 (var x))", "binds 段只被校验、不进入导出文本");
        XmSym_Release(out);
    }
    {
        const char* badBinds = "(xsx 1 (var x) (binds x=1/0))";
        XmSymExpr out = nullptr;
        c.Status(XmSym_ImportXsx(badBinds, std::strlen(badBinds), &out), XM_BAD_PARAM,
                 "binds 段里的分母为零判坏参数");
        c.Check(out == nullptr, "binds 段畸形时不出写参");
    }
}

/// 两段式导出（容量查询 / 溢出 / 成功）
void RunTwoStage(xmt::Case& c)
{
    XmRational third = MakeRat(1, 3);
    XmSymExpr konst = nullptr;
    XmSym_Const(third, &konst);
    const std::string text = ExportText(konst);
    c.Check(text == "(xsx 1 (const 1/3))", "导出文本形如 (xsx 1 (const 1/3))");

    /* 第一段：查询需求长度 */
    size_t need = 0;
    c.Status(XmSym_ExportXsx(konst, nullptr, 0, &need), XM_OK, "导出：容量查询成功");
    c.Check(need == text.size(), "导出：查询到的需求长度 = 实际文本长度");
    c.Check(need > 0u, "导出：需求长度 > 0");

    /* 第二段：容量不足 ⇒ 溢出并写需求数，buf 不被写 */
    {
        std::vector<char> small(need, '\0');
        FillSentinel(small.data(), small.size());
        unsigned char snapshot[sizeof(size_t)];
        size_t got = 0;
        std::memcpy(snapshot, &got, sizeof snapshot);
        c.Status(XmSym_ExportXsx(konst, small.data(), need - 1u, &got), XM_OVERFLOW,
                 "导出：容量不足判溢出");
        c.Check(got == need, "导出：溢出时写入的需求数 = 实际需求长度");
        bool untouched = true;
        for (size_t i = 0; i < small.size(); ++i) {
            if (static_cast<unsigned char>(small[i]) != kSentinelByte) {
                untouched = false;
            }
        }
        c.Check(untouched, "导出：溢出时目标缓冲逐字节未被改动");
    }

    /* 成功路径：len = 实际字符数（不含结尾的 '\0'） */
    {
        std::vector<char> buf(need + 1u, '\0');
        size_t got = 0;
        c.Status(XmSym_ExportXsx(konst, buf.data(), buf.size(), &got), XM_OK, "导出：容量足够成功");
        c.Check(got == text.size(), "导出：成功时写入长度 = 实际字符数（不含 '\\0'）");
        c.Check(std::string(buf.data(), got) == text, "导出：成功时写入内容与文本一致");
        c.Check(buf[got] == '\0', "导出：本函数不写结尾的 '\\0'（调用方自行补）");
    }

    /* 幂节点：长度计算与写入必须逐字节一致（幂的文本多一层括号，
     * 历史上出现过「少写一个收尾括号」⇒ 长度算对、写出偏短、往返失败） */
    {
        XmRational two = MakeRat(2, 1);
        XmRational three = MakeRat(3, 1);
        XmSymExpr base = nullptr;
        XmSymExpr pw = nullptr;
        XmSym_Const(two, &base);
        c.Status(XmSym_Pow(base, three, &pw), XM_OK, "导出：造幂节点成功");
        size_t needPw = 0;
        c.Status(XmSym_ExportXsx(pw, nullptr, 0, &needPw), XM_OK, "导出：幂节点的容量查询成功");
        std::vector<char> bufPw(needPw + 1u, '\0');
        size_t gotPw = 0;
        c.Status(XmSym_ExportXsx(pw, bufPw.data(), bufPw.size(), &gotPw), XM_OK,
                 "导出：幂节点的容量足够成功");
        c.Check(gotPw == needPw, "导出：幂节点写入长度 = 查询到的需求长度（两段式自洽）");
        const std::string pwText(bufPw.data(), gotPw);
        c.Check(pwText == "(xsx 1 (pow (const 2/1) (const 3/1)))", "导出：幂节点文本形态正确");
        XmSymExpr back = nullptr;
        c.Status(XmSym_ImportXsx(pwText.c_str(), pwText.size(), &back), XM_OK,
                 "导出：幂节点文本可被重新导入");
        int32_t same = 0;
        c.Status(XmSym_StructuralEqual(pw, back, &same), XM_OK, "导出：幂节点往返结构比较成功");
        c.Check(same == 1, "导出：幂节点往返结构相等");
        XmSym_Release(back);
        XmSym_Release(pw);
        XmSym_Release(base);
        XmRational_Release(two);
        XmRational_Release(three);
    }

    /* 失败路径：出参不被写 */
    {
        size_t got = 12345;
        c.Status(XmSym_ExportXsx(nullptr, nullptr, 0, &got), XM_BAD_PARAM, "导出：空表达式判坏参数");
        c.Check(got == 12345u, "导出：失败时不写需求长度出参");
        c.Status(XmSym_ExportXsx(konst, nullptr, 0, nullptr), XM_BAD_PARAM, "导出：需求长度出参为空判坏参数");
        size_t got3 = 12345;
        c.Status(XmSym_ExportXsx(konst, nullptr, 4, &got3), XM_BAD_PARAM, "导出：容量非零而缓冲为空判坏参数");
        c.Check(got3 == 12345u, "导出：失败时不写需求长度出参（容量非零）");
    }

    XmRational_Release(third);
    XmSym_Release(konst);
}

/// 分配失败注入（构造入口返回 XM_OOM 且不留半成品）
void RunAllocFailure(xmt::Case& c)
{
    /* 基线：默认分配器下构造成功 */
    {
        XmRational third = MakeRat(1, 3);
        XmSymExpr e = nullptr;
        c.Status(XmSym_Const(third, &e), XM_OK, "注入前：常量构造成功（基线读数可信）");
        c.Check(e != nullptr, "注入前：产出非空句柄");
        XmSym_Release(e);
        XmRational_Release(third);
    }

    {
        /* 有理数必须在注入**之前**造好：注入后连有理数都造不出来
         * （`MakeRat` 返回 NULL ⇒ 后续调用只会得到 XM_BAD_PARAM，测不到 XM_OOM） */
        XmRational third = MakeRat(1, 3);
        c.Check(third != nullptr, "注入前：有理数造好（注入后无法再造）");
        AllocPolicy policy{true, static_cast<size_t>(-1), 0u, 0u};
        AllocGuard guard(policy);

        /* 对照：确实会分配的路径在同一次注入下必须失败 ⇒ 证明注入**生效** */
        XmSymExpr e = nullptr;
        c.Status(XmSym_Const(third, &e), XM_OOM, "注入对照：常量构造在失败分配器下返回 XM_OOM");
        c.Check(e == nullptr, "注入对照：失败时不留下半初始化句柄");

        XmSymExpr var = nullptr;
        c.Status(XmSym_Var("x", &var), XM_OOM, "注入对照：变量构造在失败分配器下返回 XM_OOM");
        c.Check(var == nullptr, "注入对照：变量构造失败时不留下半初始化句柄");

        XmRational_Release(third);
    }

    /* 还原后行为复原（证明失败确由注入造成） */
    {
        XmRational third = MakeRat(1, 3);
        XmSymExpr e = nullptr;
        c.Status(XmSym_Const(third, &e), XM_OK, "还原分配器后：常量构造恢复成功");
        c.Check(e != nullptr, "还原分配器后：产出非空句柄");
        XmSym_Release(e);
        XmRational_Release(third);
    }
}

/// §3.1 回归锚（W-N6c；26 篇 A-171 的 L2 一条）：`XmSym_ExportXsx` 的 `XM_OOM`
/// 失败路径**不得**改写 `buf` 与 `*len`（22 篇 §3.1 通则；`XM_OOM` **不属** E1
/// 「写需求数」/ E2「唯一诊断出参」两处例外）。
/// ★ 手法：注入分配器 ⇒ **逐个分配失败点扫描** ⇒ 每个失败点都必须
///   「返回 XM_OOM 且 `buf` / `*len` 逐字节保持调用方原值」。
void RunExportXsxOomAnchor(xmt::Case& c)
{
    /* 输入必须在**默认分配器**下建好（注入后连输入都造不出来） */
    XmRational third = MakeRat(1, 3);
    XmSymExpr e = nullptr;
    c.Status(XmSym_Const(third, &e), XM_OK, "OOM 锚：常量表达式构造成功（注入前的输入）");
    if ((third == nullptr) || (e == nullptr)) {
        return; /* 输入没造出来 ⇒ 后续断言无意义（下面的 c.Check 会报红） */
    }

    /* ① 计数趟：成功一次 ⇒ 得到本次调用的分配请求总数（= 扫描范围） */
    size_t total = 0u;
    size_t need = 0u;
    {
        AllocPolicy policy{false, static_cast<size_t>(-1), 0u, 0u};
        AllocGuard guard(policy);
        c.Status(XmSym_ExportXsx(e, nullptr, 0u, &need), XM_OK, "OOM 锚：容量查询成功");
        std::vector<char> probe(need + 1u, '\0');
        size_t got = 0u;
        c.Status(XmSym_ExportXsx(e, probe.data(), probe.size(), &got), XM_OK,
                 "OOM 锚：计数趟（分配器不失败）成功");
        total = policy.allocCount;
    }
    c.Check(total > 0u, "OOM 锚：计数趟确实发生了分配请求（否则扫描是空转）");

    /* ② 扫描趟：每个分配失败点都必须「XM_OOM + `buf` / `*len` 逐字节未动」 */
    size_t hit = 0u;
    for (size_t n = 1u; n <= total; ++n) {
        AllocPolicy policy{false, static_cast<size_t>(-1), 0u, n};
        AllocGuard guard(policy);
        std::vector<char> buf(need + 8u, '\0');
        FillSentinel(buf.data(), buf.size());
        size_t got = 0u;
        FillSentinel(&got, sizeof got);
        std::vector<char> snapBuf(buf.size(), '\0');
        std::memcpy(snapBuf.data(), buf.data(), buf.size());
        unsigned char snapLen[sizeof(size_t)];
        std::memcpy(snapLen, &got, sizeof snapLen);
        const XmStatus st = XmSym_ExportXsx(e, buf.data(), buf.size(), &got);
        if (st == XM_OOM) {
            ++hit;
            char msg[420];
            std::snprintf(msg, sizeof msg,
                          "%s [tolSrc: 出参逐字节相等（无容差；整数/位精确比较）；来源等级：本仓契约 22 篇 §3.1]",
                          "ExportXsx 的 XM_OOM 路径：buf 逐字节未被改动（无半截文档）");
            c.Check(SameBytes(snapBuf.data(), buf.data(), buf.size()), msg);
            std::snprintf(msg, sizeof msg,
                          "%s [tolSrc: 出参逐字节相等（无容差；整数/位精确比较）；来源等级：本仓契约 22 篇 §3.1]",
                          "ExportXsx 的 XM_OOM 路径：*len 逐字节未被改动");
            c.Check(SameBytes(snapLen, &got, sizeof snapLen), msg);
        }
    }
    c.Check(hit > 0u, "OOM 锚：ExportXsx 的扫描**真的**触发了 XM_OOM（非空转）");

    XmSym_Release(e);
    XmRational_Release(third);
}

/// 释放语义：NULL 安全与幂等
void RunRelease(xmt::Case& c)
{
    c.Status(XmSym_Release(nullptr), XM_OK, "释放：空句柄安全（无操作）");
    c.Status(XmSym_Release(nullptr), XM_OK, "释放：空句柄重复调用仍安全");
    XmRational third = MakeRat(1, 3);
    XmSymExpr a = nullptr;
    XmSymExpr b = nullptr;
    c.Status(XmSym_Const(third, &a), XM_OK, "释放：造第一个句柄成功");
    c.Status(XmSym_Const(third, &b), XM_OK, "释放：造第二个句柄成功");
    c.Status(XmSym_Release(a), XM_OK, "释放：释放第一个句柄成功");
    c.Status(XmSym_Release(b), XM_OK, "释放：释放第二个句柄成功");
    XmRational_Release(third);
}

/// 结构纪律（06 篇 §6 锚点 23、锚点 24、锚点 26、锚点 27）
void RunStructure(xmt::Case& c)
{
    const std::string root = XM_TEST_SOURCE_ROOT;
    const std::string incDir = root + "/include/XMath/Symbolic";
    const std::string srcDir = root + "/src/Symbolic";

    /* 锚点 23：公共头全文 grep 后端库名 ⇒ 0 命中（大小写敏感：公共面冻结的
     * 枚举常量 `XM_SYM_BACKEND_SYMENGINE` 是大写形态，大小写不敏感的 grep
     * 必然命中 ⇒ 锚点只能是大小写敏感的） */
    {
        const std::vector<std::string> files = ListFiles(incDir);
        c.Check(!files.empty(), "结构纪律：扫描到公共头文件");
        size_t hits = 0;
        for (size_t i = 0; i < files.size(); ++i) {
            hits += CountSub(ReadFileText(files[i]), "symengine");
        }
        c.Check(hits == 0u, "锚点 23：公共头全文 grep 后端库名命中数 = 0");
    }

    /* 锚点 24：src 下的后端库名只允许落在两个桥文件里，且必须在守卫内 */
    {
        const std::vector<std::string> files = ListFiles(srcDir);
        c.Check(!files.empty(), "结构纪律：扫描到实现源文件");
        size_t outside = 0;
        size_t inGuard = 0;
        for (size_t i = 0; i < files.size(); ++i) {
            const std::string text = ReadFileText(files[i]);
            const size_t hits = CountSub(text, "symengine");
            if (hits == 0u) {
                continue;
            }
            const bool isBridge = (files[i].find("SymEngineBridge.cpp") != std::string::npos) ||
                                  (files[i].find("SymEngineInit.cpp") != std::string::npos);
            if (!isBridge) {
                outside += hits;
                continue;
            }
            /* 命中必须全在 `#if XM_HAVE_SYMENGINE` 守卫之后 */
            const size_t guard = text.find("#if XM_HAVE_SYMENGINE");
            const size_t first = text.find("symengine");
            if ((guard == std::string::npos) || (first == std::string::npos) || (first < guard)) {
                outside += hits;
            } else {
                inGuard += hits;
            }
        }
        c.Check(outside == 0u, "锚点 24：后端库名只出现在两个桥文件里且全在守卫内");
        c.Check(inGuard > 0u, "锚点 24：两个桥文件里确有守卫内的后端库名");
    }

    /* 锚点 25：本层**不实现**任何符号算法（06 篇 §1「本层明确不做」表）：
     * 化简 / 微分 / 积分 / 级数 / 求解的关键字在实现里命中数必须为 0
     * （大小写敏感：能力表里的 `XM_SYM_CAP_SIMPLIFY` 是**枚举名**，不算实现） */
    {
        const std::vector<std::string> files = ListFiles(srcDir);
        static const char* kAlgKeywords[5] = {"simplify", "rewrite_rule", "series_expand",
                                              "integrate_kernel", "kernel_expand"};
        size_t hits = 0;
        for (size_t i = 0; i < files.size(); ++i) {
            const std::string code = StripComments(ReadFileText(files[i]));
            for (size_t k = 0; k < 5u; ++k) {
                hits += CountSub(code, kAlgKeywords[k]);
            }
        }
        c.Check(hits == 0u, "锚点 25：实现里没有自研的符号算法（化简/微分/积分/级数/求解）");
    }

    /* 锚点 26：src 下不得出现裸 new / delete / malloc / free（词边界匹配：
     * `XmMem_Free` 这类**大写**首字母的库接口名不算命中） */
    {
        const std::vector<std::string> files = ListFiles(srcDir);
        static const char* kWords[4] = {"new", "delete", "malloc", "free"};
        size_t hits = 0;
        for (size_t i = 0; i < files.size(); ++i) {
            /* **只扫代码**：注释里提到被禁的词**不算命中**（与门禁 lint L004 的
             * `scan_source` 同口径）⇒ 否则「本仓禁裸 new」这类说明会把判据变成假红 */
            const std::string text = StripComments(ReadFileText(files[i]));
            for (size_t k = 0; k < 4u; ++k) {
                const std::string word = kWords[k];
                size_t pos = 0;
                while (true) {
                    const size_t hit = text.find(word, pos);
                    if (hit == std::string::npos) {
                        break;
                    }
                    const bool leftOk = (hit == 0u) ||
                                        (std::isalnum(static_cast<unsigned char>(text[hit - 1u])) == 0 &&
                                         text[hit - 1u] != '_');
                    const size_t end = hit + word.size();
                    const bool rightOk = (end >= text.size()) ||
                                         (std::isalnum(static_cast<unsigned char>(text[end])) == 0 &&
                                          text[end] != '_');
                    if (leftOk && rightOk) {
                        ++hits;
                    }
                    pos = hit + word.size();
                }
            }
        }
        c.Check(hits == 0u, "锚点 26：实现里没有裸 new / delete / malloc / free");
    }

    /* 锚点 27：Internal **私有头**里的共享助手一律 XmI 前缀（01 篇 §7 第 2 条），
     * 且同一助手**不得**在两个 TU 里各持一份实现（重复实现数 = 0）。
     * ⚠ 口径：文件私有的助手（`static` / 匿名命名空间）**不**归本条管 ——
     *   01 篇 §7 第 2 条只要求「被 ≥2 个文件使用」的助手升格到私有头并加前缀；
     *   本层 `Ir.cpp` 的四个哈希助手是文件私有的 ⇒ 按本仓既有惯例不加前缀。 */
    {
        const std::string internalDir = srcDir + "/Internal";
        const std::vector<std::string> files = ListFiles(internalDir);
        c.Check(!files.empty(), "结构纪律：扫描到 Internal 目录下的文件");

        /* ① 私有头（*.hpp）里声明的自由函数：一律 XmI_ 前缀 */
        std::vector<std::string> shared;
        size_t bad = 0;
        for (size_t i = 0; i < files.size(); ++i) {
            if ((files[i].size() < 4u) || (files[i].compare(files[i].size() - 4u, 4u, ".hpp") != 0)) {
                continue;
            }
            const std::string code = StripComments(ReadFileText(files[i]));
            std::istringstream lines(code);
            std::string line;
            while (std::getline(lines, line)) {
                const size_t lp = line.find('(');
                if (lp == std::string::npos) {
                    continue;
                }
                const std::string name = IdentBefore(line, lp);
                if (name.empty() || !HasTypePrefix(line, lp - name.size())) {
                    continue;
                }
                if (name.compare(0, 4, "XmI_") != 0) {
                    ++bad;
                } else {
                    shared.push_back(name);
                }
            }
        }
        c.Check(bad == 0u, "锚点 27：私有头里的共享助手一律 XmI 前缀");
        c.Check(!shared.empty(), "锚点 27：私有头里确有共享助手（扫描确实执行了）");

        /* ② 每个共享助手**恰好**在一个 .cpp 里有定义（不得两个 TU 各持一份） */
        const std::vector<std::string> cpps = ListFiles(srcDir);
        size_t duplicated = 0;
        size_t defined = 0;
        for (size_t s = 0; s < shared.size(); ++s) {
            int32_t defFiles = 0;
            for (size_t i = 0; i < cpps.size(); ++i) {
                if ((cpps[i].size() < 4u) || (cpps[i].compare(cpps[i].size() - 4u, 4u, ".cpp") != 0)) {
                    continue;
                }
                const std::string code = StripComments(ReadFileText(cpps[i]));
                std::istringstream lines(code);
                std::string line;
                while (std::getline(lines, line)) {
                    const size_t pos = line.find(shared[s] + "(");
                    if (pos == std::string::npos) {
                        continue;
                    }
                    if ((pos > 0u) &&
                        ((std::isalnum(static_cast<unsigned char>(line[pos - 1u])) != 0) ||
                         (line[pos - 1u] == '_'))) {
                        continue;   /* 名字是更长标识符的一部分 */
                    }
                    if (HasTypePrefix(line, pos)) {
                        ++defFiles;
                        break;
                    }
                }
            }
            if (defFiles == 0) {
                continue;
            }
            ++defined;
            if (defFiles > 1) {
                ++duplicated;
            }
        }
        c.Check(duplicated == 0u, "锚点 27：共享助手没有在两个 TU 里各持一份实现");
        c.Check(defined > 0u, "锚点 27：共享助手的实现被扫到（判据自身可靠）");
    }
}

} /* namespace */

/* 入口符号带 C 链接：R7 预登记槽位在 tests/Unit/Main.cpp 里以 `extern "C"` 声明
 * ⇒ 定义侧必须同款，否则链接期找不到符号（2026-10-23 实测：
 * `undefined reference to XmTest_Symbolic_Run`）。 */
extern "C" int XmTest_Symbolic_Run(void)
{
    /* 套件起点的活节点基线（守恒守卫的**套件级**判据用；见 RunAccounting） */
    const uint64_t suiteNodeBase = xm::sym::XmI_NodeLiveCount();
    xmt::Case c;
    RunConstruct(c);
    RunFlatten(c);
    RunImmutable(c);
    RunSharing(c);
    RunExactEval(c);
    RunF64Eval(c);
    RunF64CertTier(c);
    RunCapability(c);
    RunXsxRoundTrip(c);
    RunXsxMalformed(c);
    RunTwoStage(c);
    RunAllocFailure(c);
    RunExportXsxOomAnchor(c);
    RunRelease(c);
    RunStructure(c);
    /* 守恒守卫**必须最后跑**：它要覆盖前面每一个用例组留下的节点 */
    RunAccounting(c, suiteNodeBase);
    return c.Report("Symbolic");
}
