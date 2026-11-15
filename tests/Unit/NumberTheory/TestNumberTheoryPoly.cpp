/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumberTheoryPoly.cpp
 *  模块:   tests/Unit/NumberTheory（L1 数论套件） / poly
 *  职责:   精确多项式算术（Q[x] / Z[x]）的结果自证、独立参照比对与负路径契约
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 参照必须与被测走不同算法路径**：被测实现走「有理系数 + 公共 `XmBigInt`」
 *      的精确路径；若测试用同一套原语复算，等于自己验自己。故本套件自带 **int64
 *      参照**（朴素卷积 / Horner / 伪余式整除 / 暴力枚举公共因子），在数据表示与
 *      算法形态上都与被测不重合（05 篇 §6 锚点 21 的"独立验算"要求）。
 *
 *      **R2 恒等式优先于逐项比对**：代数恒等式（分配律、带余除法重建、
 *      `content × primitive = f`、`lcm × gcd = a × b`）比"和硬编码表相等"更强——
 *      它对**任意**输入成立，且不依赖我手写期望值的正确性。
 *
 *      **R3 负路径用哨兵证明"失败不写出参"**：出参先塞一个**合法**的旧句柄，失败
 *      后检查它**原封不动**（22 篇 §3.1）⇒ 只有哨兵仍在，才说明失败路径没写
 *      半成品；用空指针当哨兵测不出"写了空指针"这一类破坏。
 *
 *      **R4 OOM 注入锚要能命中"末尾那一次"分配（2026-10-25 rev2 增补）**：
 *      「全部失败」只能命中**最早**的分配点 ⇒ 命中不到**末尾**那一次 ⇒ 而末尾那
 *      一次正是要钉的**写序**（首项系数的两次复制排在「写调用方出参」**之后**）。
 *      ⇒ 本文件自带的注入器比先例多一维：**第几次分配请求失败**。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、arith/bigint、core/mem、numtheory/poly、numtheory/polyfactor
 *  导出:   XmTest_NumberTheoryPoly_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；② 失败数 > 0 ⇒ 返回码非 0；
 *          ③ 本套件不持有全局可变状态
 *  线程:   单线程（测试工具；`XmMem_SetAllocator` 是进程级写 ⇒ 不得并行）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式套件）
 *      2026-10-25  rev2  W-N6c：补 **§3.1 回归锚**（26 篇 A-171 的 L1 一条）：
 *                         `XmNumberTheory_PolyFactor` 的 `XM_OOM` 路径 ⇒
 *                         `factors[]` / `*count` / `*leadNum` / `*leadDen`
 *                         **逐字节**保持调用方原值（无半成品因子）；查询模式与
 *                         填充模式**各扫一遍**分配失败点。**断言数净增，零删除**
 *============================================================================*/
#include "Framework/Case.h"
#include "NumberTheoryTestUtil.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/Core/Mem.h"
#include "XMath/NumberTheory/Field.h"
#include "XMath/NumberTheory/Poly.h"
#include "XMath/NumberTheory/PolyFactor.h"

#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace {

/* ── 分配器注入（OOM 注入锚）────────────────────────────────────────────────
 * ★ 手法沿用仓内先例 `tests/Unit/NumberTheory/TestNumberTheoryAllocFailure.cpp`：
 *   `XmMem_SetAllocator` 是**进程级**写 ⇒ 策略开关放在**调用方的栈上**、经 `user`
 *   传给分配器 ⇒ 无文件作用域可变状态（22 篇 §5）；离开作用域由 RAII 守卫**还原**。
 * ★ 本文件比先例多一维：**第几次分配请求失败**（`failAt`）——「全部失败」只能命中
 *   **最早**的分配点，命中不到「**末尾**那一次」⇒ 而末尾那一次正是本单要钉的
 *   **写序**（首项系数的两次复制排在「写调用方出参」之后）。
 */

//// 注入分配器的行为策略（**放在调用方的栈上**；无文件作用域可变状态）
struct OomPolicy {
    size_t allocCount; ///< 注入期间已发生的分配请求次数（**含** realloc；释放不计）
    size_t failAt;     ///< 第几次分配请求失败（0 = 不按次数失败）
};

/// 注入的分配器：释放路径（size == 0）**照常放行**，否则计数并按策略失败
/// @note 释放必须放行：否则失败路径上「释放已分配的块」会变成泄漏（ASan 当场判红）。
void* OomAlloc(void* ptr, size_t size, void* user)
{
    OomPolicy* pol = static_cast<OomPolicy*>(user);
    if (size == 0u) {
        std::free(ptr);
        return nullptr;
    }
    if (pol != nullptr) {
        ++pol->allocCount;
        if ((pol->failAt != 0u) && (pol->allocCount == pol->failAt)) {
            return nullptr; /* 注入的失败点 ⇒ XmMem_Alloc / XmMem_Realloc 返回 XM_OOM */
        }
    }
    if (ptr != nullptr) {
        return std::realloc(ptr, size);
    }
    return std::malloc(size);
}

/// 分配器守卫：RAII ⇒ 离开作用域必还原（`XmMem_SetAllocator` 是进程级写）
class OomGuard {
public:
    explicit OomGuard(OomPolicy& policy) : policy_(&policy)
    {
        XmMem_SetAllocator(&OomAlloc, policy_);
    }
    ~OomGuard()
    {
        XmMem_SetAllocator(nullptr, nullptr); /* 还原默认分配器（并清掉 user 上下文） */
    }
    OomGuard(const OomGuard&) = delete;
    OomGuard& operator=(const OomGuard&) = delete;

private:
    OomPolicy* policy_;
};

/// 出参的哨兵字节模式：`0xA5` 交替 ⇒ 与「全 0」可区分（能分辨「写了 0」与「根本没写」）
const unsigned char kOutSentinelByte = 0xA5u;

/// 把一块内存**逐字节**填成哨兵模式
void FillOutSentinel(void* dst, size_t bytes)
{
    std::memset(dst, static_cast<int>(kOutSentinelByte), bytes);
}

/// 两块内存是否逐字节相同
bool OutSameBytes(const void* a, const void* b, size_t bytes)
{
    return std::memcmp(a, b, bytes) == 0;
}

/// 逐字节相等的断言（**无容差**：整数 / 位精确比较；来源等级：本仓契约）
/// @note tolSrc 内嵌在失败文本里（21 篇 §3.1 的 tolSrc 纪律：连「无容差」的判据
///       也要写清凭什么判）——判据来源 = 22 篇 §3.1「失败路径出参保持调用方原值」。
void CheckOutSameBytes(xmt::Case& c, bool cond, const char* what)
{
    char msg[420];
    std::snprintf(msg, sizeof msg,
                  "%s [tolSrc: 出参逐字节相等（无容差；整数/位精确比较）；来源等级：本仓契约 22 篇 §3.1]",
                  what);
    c.Check(cond, msg);
}

/* ── 参照一：int64 精确多项式（与被测的 BigInt 有理路径完全独立）─────────────── */

/// 参照多项式的最高次数（内部系数数组长度 = 次数 + 1）
constexpr int32_t kRefMaxDeg = 7;

/// 参照多项式（int64 系数；低次在前；`n` = 次数，-1 ⇒ 零多项式）
struct RefPoly {
    int64_t c[kRefMaxDeg + 1]; ///< 系数（低次在前）
    int32_t n;                 ///< 次数（-1 ⇒ 零多项式）
};

/// int64 的最大公约数（|a|、|b| 均为小值 ⇒ 无溢出风险）
int64_t GcdI64(int64_t a, int64_t b)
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
    return a;
}

/// int64 的最小公倍数
int64_t LcmI64(int64_t a, int64_t b)
{
    if ((a == 0) || (b == 0)) {
        return 0;
    }
    const int64_t g = GcdI64(a, b);
    return (a / g) * b;
}

/// 由系数数组造参照多项式（裁掉末尾零系数）
RefPoly RefMake(const int64_t* coeffs, int32_t count)
{
    RefPoly p;
    for (int32_t i = 0; i <= kRefMaxDeg; ++i) {
        p.c[i] = 0;
    }
    int32_t n = count;
    while ((n > 0) && (coeffs[n - 1] == 0)) {
        --n;
    }
    p.n = n - 1;
    for (int32_t i = 0; i < n; ++i) {
        p.c[i] = coeffs[i];
    }
    return p;
}

/// 参照加法
RefPoly RefAdd(const RefPoly& a, const RefPoly& b)
{
    int64_t tmp[kRefMaxDeg + 1];
    const int32_t n = (a.n > b.n) ? a.n : b.n;
    for (int32_t i = 0; i <= n; ++i) {
        const int64_t x = (i <= a.n) ? a.c[i] : 0;
        const int64_t y = (i <= b.n) ? b.c[i] : 0;
        tmp[i] = x + y;
    }
    return RefMake(tmp, n + 1);
}

/// 参照减法
RefPoly RefSub(const RefPoly& a, const RefPoly& b)
{
    int64_t tmp[kRefMaxDeg + 1];
    const int32_t n = (a.n > b.n) ? a.n : b.n;
    for (int32_t i = 0; i <= n; ++i) {
        const int64_t x = (i <= a.n) ? a.c[i] : 0;
        const int64_t y = (i <= b.n) ? b.c[i] : 0;
        tmp[i] = x - y;
    }
    return RefMake(tmp, n + 1);
}

/// 参照乘法（朴素卷积）
RefPoly RefMul(const RefPoly& a, const RefPoly& b)
{
    if ((a.n < 0) || (b.n < 0)) {
        return RefMake(nullptr, 0); /* 零多项式之积仍是零多项式 */
    }
    int64_t tmp[2 * kRefMaxDeg + 1];
    const int32_t n = a.n + b.n + 1;
    for (int32_t i = 0; i < n; ++i) {
        tmp[i] = 0;
    }
    for (int32_t i = 0; i <= a.n; ++i) {
        for (int32_t j = 0; j <= b.n; ++j) {
            tmp[i + j] += a.c[i] * b.c[j];
        }
    }
    return RefMake(tmp, n);
}

/// 参照求值（Horner；全程整数）
int64_t RefEval(const RefPoly& a, int64_t x)
{
    int64_t acc = 0;
    for (int32_t i = a.n; i >= 0; --i) {
        acc = acc * x + a.c[i];
    }
    return acc;
}

/// 参照导数（`f' = Σ i·a_i·x^(i-1)`）
RefPoly RefDeriv(const RefPoly& a)
{
    int64_t tmp[kRefMaxDeg + 1];
    for (int32_t i = 0; i <= kRefMaxDeg; ++i) {
        tmp[i] = 0;
    }
    for (int32_t i = 1; i <= a.n; ++i) {
        tmp[i - 1] = a.c[i] * i;
    }
    return RefMake(tmp, (a.n >= 1) ? a.n : 0);
}

/// 参照：伪余式整除（`a` 是否被 `b` 整除，Q[x] 意义）
///
/// **为什么用伪余式而不是整数长除法**：整数长除法的截断商会破坏"余数唯一"，
/// 伪余式（每步乘以 `lc(b)`）保证 `rem_pseudo = lc(b)^m · rem_Q` ⇒ 伪余式为零
/// **当且仅当** `Q[x]` 中的余数为零 ⇒ 判据严格。
bool RefDivisible(const int64_t* a, int32_t da, const int64_t* b, int32_t db)
{
    if (db < 0) {
        return false; /* 除以零多项式 */
    }
    if (db > da) {
        return (da < 0); /* 次数更高 ⇒ 只有零多项式才整除 */
    }
    int64_t r[kRefMaxDeg + 1];
    for (int32_t i = 0; i <= da; ++i) {
        r[i] = a[i];
    }
    const int64_t lcb = b[db];
    for (int32_t i = da; i >= db; --i) {
        if (r[i] == 0) {
            continue;
        }
        const int64_t ri = r[i];
        for (int32_t j = 0; j <= i; ++j) {
            r[j] *= lcb;
        }
        for (int32_t j = 0; j <= db; ++j) {
            r[i - db + j] -= ri * b[j];
        }
    }
    for (int32_t i = 0; i < db; ++i) {
        if (r[i] != 0) {
            return false;
        }
    }
    return true;
}

/// 两个参照多项式是否逐项相等
bool RefEq(const RefPoly& a, const RefPoly& b)
{
    if (a.n != b.n) {
        return false;
    }
    for (int32_t i = 0; i <= a.n; ++i) {
        if (a.c[i] != b.c[i]) {
            return false;
        }
    }
    return true;
}

/* ── 与被测接口的对接助手 ──────────────────────────────────────────────────── */

/// 取被测多项式的第 `index` 个系数（读成 int64 分数；失败返回 false）
bool FetchCoeff(const XmPoly p, int32_t index, int64_t* num, int64_t* den)
{
    XmBigInt n = nullptr;
    XmBigInt d = nullptr;
    if (XmNumberTheory_PolyCoeff(p, index, &n, &d) != XM_OK) {
        return false;
    }
    int64_t nv = 0;
    int64_t dv = 0;
    const bool ok = (XmBigInt_ToI64(n, &nv) == XM_OK) && (XmBigInt_ToI64(d, &dv) == XM_OK);
    (void)XmBigInt_Release(n);
    (void)XmBigInt_Release(d);
    if (!ok) {
        return false;
    }
    *num = nv;
    *den = dv;
    return true;
}

/// 被测多项式是否与期望的**整系数**数组逐项相等
bool PolyEqInt(const XmPoly p, const int64_t* coeffs, int32_t count)
{
    int32_t deg = 0;
    if (XmNumberTheory_PolyDegree(p, &deg) != XM_OK) {
        return false;
    }
    int32_t n = count;
    while ((n > 0) && (coeffs[n - 1] == 0)) {
        --n;
    }
    if (deg != (n - 1)) {
        return false;
    }
    for (int32_t i = 0; i < n; ++i) {
        int64_t num = 0;
        int64_t den = 0;
        if (!FetchCoeff(p, i, &num, &den)) {
            return false;
        }
        if ((den != 1) || (num != coeffs[i])) {
            return false;
        }
    }
    return true;
}

/// 被测多项式是否与期望的**有理系数**数组逐项相等（期望值须既约且分母为正）
bool PolyEqRat(const XmPoly p, const int64_t* nums, const int64_t* dens, int32_t count)
{
    int32_t deg = 0;
    if (XmNumberTheory_PolyDegree(p, &deg) != XM_OK) {
        return false;
    }
    int32_t n = count;
    while ((n > 0) && (nums[n - 1] == 0)) {
        --n;
    }
    if (deg != (n - 1)) {
        return false;
    }
    for (int32_t i = 0; i < n; ++i) {
        int64_t num = 0;
        int64_t den = 0;
        if (!FetchCoeff(p, i, &num, &den)) {
            return false;
        }
        int64_t en = nums[i];
        int64_t ed = dens[i];
        if (ed < 0) {
            en = -en;
            ed = -ed;
        }
        const int64_t g = GcdI64(en, ed);
        if (g > 1) {
            en /= g;
            ed /= g;
        }
        if ((num != en) || (den != ed)) {
            return false;
        }
    }
    return true;
}

/// 把被测多项式清分母成整系数（供参照的整除判据使用）；失败返回 false
bool ClearDenoms(const XmPoly p, int64_t* out, int32_t* outDeg)
{
    int32_t deg = 0;
    if (XmNumberTheory_PolyDegree(p, &deg) != XM_OK) {
        return false;
    }
    if (deg < 0) {
        *outDeg = -1;
        return true;
    }
    if (deg > kRefMaxDeg) {
        return false;
    }
    int64_t lcm = 1;
    for (int32_t i = 0; i <= deg; ++i) {
        int64_t num = 0;
        int64_t den = 0;
        if (!FetchCoeff(p, i, &num, &den)) {
            return false;
        }
        if (den <= 0) {
            return false;
        }
        lcm = LcmI64(lcm, den);
    }
    for (int32_t i = 0; i <= deg; ++i) {
        int64_t num = 0;
        int64_t den = 0;
        if (!FetchCoeff(p, i, &num, &den)) {
            return false;
        }
        out[i] = num * (lcm / den);
    }
    *outDeg = deg;
    return true;
}

/// 两条被测多项式是否成比例（比例因子非零）⇒ 交叉相乘逐项比对
bool PolyProportional(const XmPoly a, const XmPoly b)
{
    int32_t da = 0;
    int32_t db = 0;
    if ((XmNumberTheory_PolyDegree(a, &da) != XM_OK) ||
        (XmNumberTheory_PolyDegree(b, &db) != XM_OK)) {
        return false;
    }
    if (da != db) {
        return false;
    }
    if (da < 0) {
        return true; /* 两个零多项式：比例关系平凡成立 */
    }
    int64_t an = 0;
    int64_t ad = 0;
    int64_t bn = 0;
    int64_t bd = 0;
    if (!FetchCoeff(a, da, &an, &ad) || !FetchCoeff(b, db, &bn, &bd)) {
        return false;
    }
    /* 比例因子 λ = (an/ad) / (bn/bd) ⇒ 系数 i 满足
       `xn/xd = λ·(yn/yd)` ⇒ 交叉相乘得 `xn·ad·bn·yd = xd·an·bd·yn`。*/
    for (int32_t i = 0; i <= da; ++i) {
        int64_t xn = 0;
        int64_t xd = 0;
        int64_t yn = 0;
        int64_t yd = 0;
        if (!FetchCoeff(a, i, &xn, &xd) || !FetchCoeff(b, i, &yn, &yd)) {
            return false;
        }
        const int64_t lhs = xn * ad * bn * yd;
        const int64_t rhs = xd * an * bd * yn;
        if (lhs != rhs) {
            return false;
        }
    }
    return true;
}

/// 两个被测多项式是否逐项相等（分母恒为 1 的整数系数情形）
bool PolyEqPoly(const XmPoly a, const XmPoly b)
{
    int32_t da = 0;
    int32_t db = 0;
    if ((XmNumberTheory_PolyDegree(a, &da) != XM_OK) ||
        (XmNumberTheory_PolyDegree(b, &db) != XM_OK)) {
        return false;
    }
    if (da != db) {
        return false;
    }
    for (int32_t i = 0; i <= da; ++i) {
        int64_t an = 0;
        int64_t ad = 0;
        int64_t bn = 0;
        int64_t bd = 0;
        if (!FetchCoeff(a, i, &an, &ad) || !FetchCoeff(b, i, &bn, &bd)) {
            return false;
        }
        if ((an != bn) || (ad != bd)) {
            return false;
        }
    }
    return true;
}

/// 把被测多项式读成参照形式（要求分母恒为 1 且次数不超过参照上限）
bool PolyToRef(const XmPoly p, RefPoly* out)
{
    int32_t deg = 0;
    if (XmNumberTheory_PolyDegree(p, &deg) != XM_OK) {
        return false;
    }
    for (int32_t i = 0; i <= kRefMaxDeg; ++i) {
        out->c[i] = 0;
    }
    if (deg < 0) {
        out->n = -1;
        return true;
    }
    if (deg > kRefMaxDeg) {
        return false;
    }
    for (int32_t i = 0; i <= deg; ++i) {
        int64_t num = 0;
        int64_t den = 0;
        if (!FetchCoeff(p, i, &num, &den)) {
            return false;
        }
        if (den != 1) {
            return false;
        }
        out->c[i] = num;
    }
    out->n = deg;
    return true;
}

/// 被测多项式是否首一（首项系数恰为 1）
bool IsMonic(const XmPoly p)
{
    int32_t deg = 0;
    if (XmNumberTheory_PolyDegree(p, &deg) != XM_OK) {
        return false;
    }
    if (deg < 0) {
        return false; /* 零多项式不是首一多项式 */
    }
    int64_t num = 0;
    int64_t den = 0;
    if (!FetchCoeff(p, deg, &num, &den)) {
        return false;
    }
    return (num == 1) && (den == 1);
}

/// 被测多项式是否为零多项式
bool IsZeroPoly(const XmPoly p)
{
    int32_t deg = 0;
    if (XmNumberTheory_PolyDegree(p, &deg) != XM_OK) {
        return false;
    }
    return (deg == -1);
}

/// 被测多项式是否为常数 1
bool IsConstOne(const XmPoly p)
{
    int32_t deg = 0;
    if (XmNumberTheory_PolyDegree(p, &deg) != XM_OK) {
        return false;
    }
    if (deg != 0) {
        return false;
    }
    int64_t num = 0;
    int64_t den = 0;
    if (!FetchCoeff(p, 0, &num, &den)) {
        return false;
    }
    return (num == 1) && (den == 1);
}

/// 造一条测试用的多项式句柄（失败返回 false）
bool MakePoly(const int64_t* coeffs, int32_t count, XmPoly* out)
{
    return XmNumberTheory_PolyFromI64(coeffs, count, out) == XM_OK;
}

/* ── 句柄余额自检（**普通构建即可红**）──────────────────────────────────────
   判据：本文件**自己**用 `XmBigInt_FromI64` 新建的每个大整数句柄都必须被释放
   ⇒ 余额（新建 +1 / 释放 -1）恒为 0。
   为什么需要它：句柄泄漏**只在 ASan 档可见** ⇒ 只靠 ASan 覆盖等于「隐形缺陷」；
   这里把同一形态的缺陷搬到**普通构建**里，让它天天红。
   覆盖范围：**本文件自建**的句柄（`XmBigInt_FromI64`）；库接口出参句柄不在本计数内
   （那部分由 ASan 全进程兜底）。*/

/// 活句柄余额（新建 +1 / 释放 -1）
/// ★ **函数内的 `static` + 原子**（而不是文件作用域变量）：01 篇 §6 禁「静态全局可变
///   状态」；lint 的 L012 判据取**列 0 锚点**（函数体内的语句必带缩进）⇒ 函数内的
///   static 天然不误报 —— 与 L2 的 `XmI_LiveBigIntCount`（`src/Symbolic/Eval/
///   EvaluateExact.cpp`）**同款形态**。用 `std::atomic` 是因为该余额可能被不同
///   线程的用例同时加减（L2 同款亦用原子）。
/// ★ 返回类型必须是 `std::atomic<int32_t>&`（**不能**是 `int32_t&`）：`std::atomic`
///   只有**值转换** `operator int32_t()`（产生**临时值**），没有**左值引用**转换 ⇒
///   `int32_t&` 绑定失败 ⇒ `cannot bind non-const lvalue reference of type
///   'int32_t&' to an rvalue of type 'int'`（gcc 15 实测 rc=1）。读值处一律走
///   `.load()`（`++`/`--` 走 atomic 自身的 `operator++/--`）。
std::atomic<int32_t>& BigIntLive()
{
    static std::atomic<int32_t> live{0};
    return live;
}

/// 新建一个大整数句柄（登记进余额）
XmStatus MakeBigI64(int64_t v, XmBigInt* out)
{
    const XmStatus st = XmBigInt_FromI64(v, out);
    if (XM_SUCCEEDED(st)) {
        ++BigIntLive();
    }
    return st;
}

/// 释放一个大整数句柄（从余额里注销；重复释放是**空操作**）
void ReleaseBig(XmBigInt* h)
{
    if ((h != nullptr) && (*h != nullptr)) {
        --BigIntLive();
        (void)XmBigInt_Release(*h);
        *h = nullptr;
    }
}

/// 造一条测试用的**有理系数**多项式句柄（失败返回 false）
bool MakeRatPoly(const int64_t* nums, const int64_t* dens, int32_t count, XmPoly* out)
{
    XmBigInt bn[8];
    XmBigInt bd[8];
    for (int32_t i = 0; i < count; ++i) {
        if ((MakeBigI64(nums[i], &bn[i]) != XM_OK) || (MakeBigI64(dens[i], &bd[i]) != XM_OK)) {
            for (int32_t j = 0; j < count; ++j) {
                ReleaseBig(&bn[j]);
                ReleaseBig(&bd[j]);
            }
            return false;
        }
    }
    const XmStatus st = XmNumberTheory_PolyNew(bn, bd, count, out);
    for (int32_t j = 0; j < count; ++j) {
        ReleaseBig(&bn[j]);
        ReleaseBig(&bd[j]);
    }
    return st == XM_OK;
}

/// 释放并置空（避免悬垂句柄被误用）
void ReleasePoly(XmPoly* p)
{
    if ((p != nullptr) && (*p != nullptr)) {
        (void)XmNumberTheory_PolyRelease(*p);
        *p = nullptr;
    }
}

/* ── 固定用例表 ────────────────────────────────────────────────────────────── */

/// 算术用例：两条整系数多项式（低次在前）
struct ArithCase {
    int64_t a[4];      ///< 左操作数
    int32_t aCount;    ///< 左操作数的系数个数
    int64_t b[4];      ///< 右操作数
    int32_t bCount;    ///< 右操作数的系数个数
    const char* note;  ///< 用例说明
};

const ArithCase kArithCases[] = {
    {{1, 2, 3}, 3, {-1, 0, 1}, 3, "一般二次"},
    {{0, 1}, 2, {1}, 1, "x 与常数"},
    {{1}, 1, {1}, 1, "两个常数"},
    {{0}, 1, {0}, 1, "两个零"},
    {{5, -3, 2, -1}, 4, {2, 2, 1}, 3, "三次 × 二次"},
    {{-1, -2}, 2, {-3, -4}, 2, "全负系数"},
    {{0, 0, 1}, 3, {0, 0, 1}, 3, "两个 x^2"},
};

constexpr int32_t kArithCaseCount =
    static_cast<int32_t>(sizeof(kArithCases) / sizeof(kArithCases[0]));

/// GCD / LCM 用例：期望值以有理系数给出（低次在前）
struct GcdCase {
    int64_t a[4];
    int32_t aCount;
    int64_t b[4];
    int32_t bCount;
    int64_t gNum[4];  ///< 期望 GCD 的分子
    int64_t gDen[4];  ///< 期望 GCD 的分母
    int32_t gCount;   ///< 期望 GCD 的系数个数
    const char* note;
};

const GcdCase kGcdCases[] = {
    {{1, 2}, 2, {2, 4}, 2, {1, 1}, {2, 1}, 2, "gcd(2x+1, 4x+2) = x + 1/2"},
    {{-1, 0, 1}, 3, {1, -2, 1}, 3, {-1, 1}, {1, 1}, 2, "gcd(x^2-1, (x-1)^2) = x - 1"},
    {{1, 0, 1}, 3, {-1, 0, 1}, 3, {1}, {1}, 1, "gcd(x^2+1, x^2-1) = 1"},
    {{4, 6}, 2, {2, 3}, 2, {2, 1}, {3, 1}, 2, "gcd(6x+4, 3x+2) = x + 2/3"},
    {{0, 1}, 2, {0, 1}, 2, {0, 1}, {1, 1}, 2, "gcd(x, x) = x"},
    {{0, 1}, 2, {0}, 1, {0, 1}, {1, 1}, 2, "gcd(x, 0) = x"},
    {{0}, 1, {0}, 1, {0}, {1}, 1, "gcd(0, 0) = 0"},
    {{2, 0, 1}, 3, {-2, 0, 1}, 3, {1}, {1}, 1, "gcd(x^2+2, -x^2+2) = 2 的倍数 ⇒ 首一为 1"},
};

constexpr int32_t kGcdCaseCount = static_cast<int32_t>(sizeof(kGcdCases) / sizeof(kGcdCases[0]));

/// 结果式金标准（整系数输入 ⇒ 期望一个整数）
struct ResCase {
    int64_t a[4];
    int32_t aCount;
    int64_t b[4];
    int32_t bCount;
    int64_t expect;   ///< 期望结果式
    const char* note;
};

const ResCase kResCases[] = {
    {{1, 0, 1}, 3, {-1, 1}, 2, 2, "Res(x^2+1, x-1) = 2"},
    {{-1, 1}, 2, {1, 0, 1}, 3, 2, "Res(x-1, x^2+1) = 2"},
    {{1, 0, 1}, 3, {-1, 0, 1}, 3, 4, "Res(x^2+1, x^2-1) = 4"},
    {{0, 1}, 2, {1, 1}, 2, 1, "Res(x, x+1) = 1"},
    {{1, 2}, 2, {2, 3}, 2, 1, "Res(2x+1, 3x+2) = 1"},
    {{1, -2, 1}, 3, {-2, 1}, 2, 1, "Res((x-1)^2, x-2) = 1"},
    {{-1, 0, 1}, 3, {-1, 1}, 2, 0, "Res(x^2-1, x-1) = 0（有公因子）"},
    {{0, 1}, 2, {0, 1}, 2, 0, "Res(x, x) = 0"},
    {{-1, 1}, 2, {1, 1}, 2, 2, "Res(x-1, x+1) = 2"},
    {{1, 1, 1}, 3, {1, 0, 1}, 3, 1, "Res(x^2+x+1, x^2+1) = 1"},
};

constexpr int32_t kResCaseCount = static_cast<int32_t>(sizeof(kResCases) / sizeof(kResCases[0]));

/// 有理根金标准：期望根以既约分数给出（低次 ⇒ 数值升序）
struct RootCase {
    int64_t coeffs[4];        ///< 多项式系数（低次在前）
    int32_t count;            ///< 系数个数
    int64_t nums[4];          ///< 期望根的分子
    int64_t dens[4];          ///< 期望根的分母
    int32_t rootCount;        ///< 期望根的个数
    const char* note;
};

const RootCase kRootCases[] = {
    {{6, -5, 1}, 3, {2, 3}, {1, 1}, 2, "x^2-5x+6 ⇒ 2, 3"},
    {{3, -7, 2}, 3, {1, 3}, {2, 1}, 2, "2x^2-7x+3 ⇒ 1/2, 3"},
    {{-1, 0, 1}, 3, {-1, 1}, {1, 1}, 2, "x^2-1 ⇒ -1, 1"},
    {{0, -1, 0, 1}, 4, {-1, 0, 1}, {1, 1, 1}, 3, "x^3-x ⇒ -1, 0, 1"},
    {{-2, 0, 1}, 3, {0}, {1}, 0, "x^2-2 ⇒ 无有理根"},
    {{1, -2, 1}, 3, {1}, {1}, 1, "(x-1)^2 ⇒ 只报不同的根"},
    {{1, 0, 1}, 3, {0}, {1}, 0, "x^2+1 ⇒ 无有理根"},
    {{-6, 11, -6, 1}, 4, {1, 2, 3}, {1, 1, 1}, 3, "(x-1)(x-2)(x-3) ⇒ 1, 2, 3"},
};

constexpr int32_t kRootCaseCount = static_cast<int32_t>(sizeof(kRootCases) / sizeof(kRootCases[0]));

/// 平方自由分解金标准：各部分以整系数给出（低次在前）
struct SqFreeCase {
    int64_t coeffs[5];       ///< 原多项式
    int32_t count;           ///< 系数个数
    int64_t parts[3][4];     ///< 期望的各部分
    int32_t partCount[3];    ///< 各部分的系数个数
    int32_t partNum;         ///< 期望的部分个数
    const char* note;
};

const SqFreeCase kSqFreeCases[] = {
    /* ⚠ 金标准的口径 = Yun 的 `z_i` 约定：`parts[i]` = 「重数**恰为** `i+1`」的
       不可约因子之积 ⇒ `∏ parts[i]^(i+1) == a` **精确成立**（整体有理因子留在
       `parts[0]` 里，不丢）。⇒ `(x-1)²(x-2)` 的 `z_1 = x-2`、`z_2 = x-1`；
       `(x-1)³` 的 `z_1 = 1`、`z_2 = 1`、`z_3 = x-1`（**3 部分**：重数 3 的因子
       落在下标 2 ⇒ 单位部分也必须占位，否则重数信息会错位）。*/
    {{-2, 5, -4, 1}, 4, {{-2, 1}, {-1, 1}, {0}}, {2, 2, 0}, 2, "(x-1)^2(x-2) ⇒ 2 部分"},
    {{-1, 3, -3, 1}, 4, {{1}, {1}, {-1, 1}}, {1, 1, 2}, 3, "(x-1)^3 ⇒ 3 部分"},
    {{-6, 11, -6, 1}, 4, {{-6, 11, -6, 1}, {0}, {0}}, {4, 0, 0}, 1, "三个不同根 ⇒ 1 部分"},
    {{-4, 10, -8, 2}, 4, {{-4, 2}, {-1, 1}, {0}}, {2, 2, 0}, 2, "2(x-1)^2(x-2) ⇒ 2 部分"},
    {{5}, 1, {{0}, {0}, {0}}, {0, 0, 0}, 0, "常数多项式 ⇒ 空分解"},
};

constexpr int32_t kSqFreeCaseCount =
    static_cast<int32_t>(sizeof(kSqFreeCases) / sizeof(kSqFreeCases[0]));

/* ── 因式分解的参照系与独立判据（与被测**不同算法族**）────────────────────── */

/**
 * 两个被测因子的排序比较（次数升序；同次数按系数自**低次向高次**逐项比较）
 * @note 比较走**交叉相乘**（分母恒正 ⇒ 符号无需特判）；测试用例的系数很小 ⇒
 *       int64 中间量不会溢出。
 */
int32_t FactorCmp(const XmPoly a, const XmPoly b)
{
    int32_t da = 0;
    int32_t db = 0;
    if (XmNumberTheory_PolyDegree(a, &da) != XM_OK) {
        return 0;
    }
    if (XmNumberTheory_PolyDegree(b, &db) != XM_OK) {
        return 0;
    }
    if (da != db) {
        return (da < db) ? -1 : 1;
    }
    for (int32_t i = 0; i <= da; ++i) {
        int64_t an = 0;
        int64_t ad = 0;
        int64_t bn = 0;
        int64_t bd = 0;
        if (!FetchCoeff(a, i, &an, &ad) || !FetchCoeff(b, i, &bn, &bd)) {
            return 0;
        }
        const int64_t lhs = an * bd;
        const int64_t rhs = bn * ad;
        if (lhs != rhs) {
            return (lhs < rhs) ? -1 : 1;
        }
    }
    return 0;
}

/**
 * 取整数的**十进制字符串**（写入调用方缓冲；容量不足返回 false）
 * @note 两段式：先以 `cap == 0` 查询长度，再填充 ⇒ 字符串**逐位可比**。
 * @note ⚠ `XmBigInt_ToStr` **不写结尾的 '\0'**（公共头明写）⇒ 这里必须自己补，
 *       否则 `strlen` 会读到栈垃圾 ⇒ 「逐字节比较」类断言失去意义。
 */
bool BigToStr(const XmBigInt v, char* buf, size_t cap)
{
    size_t len = 0u;
    if (XmBigInt_ToStr(v, nullptr, 0u, &len) != XM_OK) {
        return false;
    }
    if ((len + 1u) > cap) {
        return false;
    }
    size_t got = 0u;
    if (XmBigInt_ToStr(v, buf, cap, &got) != XM_OK) {
        return false;
    }
    if (got != len) {
        return false;
    }
    buf[len] = '\0'; /* ⚠ `XmBigInt_ToStr` 不写结尾的 '\0' ⇒ 由调用方补 */
    return true;
}

/**
 * 参照实现的候选系数上界（Mignotte 界的保守取法：`2^deg·max|f_i|·ceil√(deg+1)`）
 * @note Mignotte 界：首一整系数多项式的任何整系数因子的系数绝对值不超过
 *       `2^deg·‖f‖₂` ⇒ 用它界定「暴力枚举」的候选范围 ⇒ **枚举不漏因子**。
 */
int64_t RefFactorBound(const RefPoly& f)
{
    int64_t maxAbs = 0;
    for (int32_t i = 0; i <= f.n; ++i) {
        const int64_t v = (f.c[i] < 0) ? -f.c[i] : f.c[i];
        if (v > maxAbs) {
            maxAbs = v;
        }
    }
    int64_t s = 0;
    while (((s + 1) * (s + 1)) <= (f.n + 1)) {
        ++s;
    }
    if ((s * s) < (f.n + 1)) {
        ++s;
    }
    int64_t bound = 1;
    for (int32_t i = 0; i < f.n; ++i) {
        bound *= 2;
    }
    return bound * maxAbs * s;
}

/// 参照：首一除数的**精确商**（整除性已由 `RefDivisible` 保证 ⇒ 商唯一）
RefPoly RefExactDivMonic(const RefPoly& f, const int64_t* b, int32_t db)
{
    int64_t q[kRefMaxDeg + 1];
    int64_t r[kRefMaxDeg + 1];
    for (int32_t i = 0; i <= kRefMaxDeg; ++i) {
        q[i] = 0;
        r[i] = 0;
    }
    for (int32_t i = 0; i <= f.n; ++i) {
        r[i] = f.c[i];
    }
    for (int32_t i = f.n; i >= db; --i) {
        const int64_t lead = r[i];
        q[i - db] = lead;
        for (int32_t j = 0; j <= db; ++j) {
            r[i - db + j] -= lead * b[j];
        }
    }
    return RefMake(q, f.n - db + 1);
}

/**
 * 参照：把**首一整系数**多项式分解成首一不可约因子（**暴力枚举**候选因子）
 * @note **参照系与被测属不同算法族**：被测走「模 p + Berlekamp/Cantor–Zassenhaus +
 *       有理重构」；本参照走「枚举全部首一整系数候选因子 + 精确整除判定」。
 * @note **完备性**：首一整系数多项式在 `Q[x]` 上的不可约因子**恒为首一整系数**
 *       （Gauss 引理）⇒ 只需枚举首一候选；系数上界取 Mignotte 界 ⇒ 不漏因子。
 * @note 适用域：`deg ≤ 4`（枚举深度 ≤ 2）且系数绝对值 ≤ 8（枚举规模可控）。
 */
void RefFactorMonic(const RefPoly& f, RefPoly* out, int32_t* count, int32_t maxCount)
{
    if ((f.n <= 0) || (*count >= maxCount)) {
        return;
    }
    if (f.n == 1) {
        out[*count] = f;
        *count += 1;
        return;
    }
    const int64_t bound = RefFactorBound(f);
    int64_t cand[kRefMaxDeg + 1];
    for (int32_t d = 1; (d * 2) <= f.n; ++d) {
        for (int32_t i = 0; i <= kRefMaxDeg; ++i) {
            cand[i] = 0;
        }
        cand[d] = 1;
        if (d == 1) {
            for (int64_t a0 = -bound; a0 <= bound; ++a0) {
                cand[0] = a0;
                if (RefDivisible(f.c, f.n, cand, d)) {
                    const RefPoly h = RefMake(cand, d + 1);
                    const RefPoly q = RefExactDivMonic(f, cand, d);
                    RefFactorMonic(h, out, count, maxCount);
                    RefFactorMonic(q, out, count, maxCount);
                    return;
                }
            }
        } else {
            for (int64_t a1 = -bound; a1 <= bound; ++a1) {
                cand[1] = a1;
                for (int64_t a0 = -bound; a0 <= bound; ++a0) {
                    cand[0] = a0;
                    if (RefDivisible(f.c, f.n, cand, d)) {
                        const RefPoly h = RefMake(cand, d + 1);
                        const RefPoly q = RefExactDivMonic(f, cand, d);
                        RefFactorMonic(h, out, count, maxCount);
                        RefFactorMonic(q, out, count, maxCount);
                        return;
                    }
                }
            }
        }
    }
    out[*count] = f;
    *count += 1;
}

/// 参照：两个参照多项式的排序比较（次数升序；同次数按系数自低次向高次逐项比较）
int32_t RefFactorCmp(const RefPoly& a, const RefPoly& b)
{
    if (a.n != b.n) {
        return (a.n < b.n) ? -1 : 1;
    }
    for (int32_t i = 0; i <= a.n; ++i) {
        if (a.c[i] != b.c[i]) {
            return (a.c[i] < b.c[i]) ? -1 : 1;
        }
    }
    return 0;
}

/// 参照：插入排序（参照结果与被测结果按同一**契约**排序 ⇒ 可逐项比对）
void RefSortFactors(RefPoly* list, int32_t count)
{
    for (int32_t i = 1; i < count; ++i) {
        const RefPoly key = list[i];
        int32_t j = i;
        while ((j > 0) && (RefFactorCmp(list[j - 1], key) > 0)) {
            list[j] = list[j - 1];
            --j;
        }
        list[j] = key;
    }
}

/// 不可约性判定的三态结论
enum IrredVerdict {
    kIrredProvedReducible = 0, ///< 已确证**可约**
    kIrredProved = 1,          ///< 已确证**不可约**
    kIrredUnknown = -1         ///< 判据不适用（无法判定；**不**当作可约）
};

/**
 * 独立不可约性判据：清分母 ⇒ **本原整系数** ⇒ 两级判据
 * @note 判据一（**充分**）：某个素数 `p` 下 `A mod p` 不可约 ⇒ `A` 在 `Q[x]` 上不可约
 *       （Gauss 引理 + 模约化定理）；Rabin 判据与被测的因式分解路径
 *       （Berlekamp / Cantor–Zassenhaus）**不同算法族** ⇒ 可作互校参照。
 * @note 判据一**不能**证「可约」：`x^4+1` 在**每个奇**素数下都分裂（Φ8 的伽罗瓦群是
 *       2-群 ⇒ `ord_8(p) ≤ 2`）⇒ **分裂形态随 `p mod 8` 变化**：`p ≡ 1 (mod 8)` ⇒
 *       4 个一次因子；`p ≡ 3, 5, 7 (mod 8)` ⇒ 2 个不可约二次因子 ⇒ 「模 `p` 可约」
 *       **不**蕴含「在 `Q[x]` 上可约」。
 * @note 判据二（**完备**，限域）：`A` 首一、系数小、`deg ≤ 4` ⇒ 暴力枚举 Mignotte 界内的
 *       全部首一整系数候选因子 ⇒ 找不到真因子 ⇒ 不可约（与判据一属**不同算法族**）。
 * @return `kIrredProved` / `kIrredProvedReducible` / `kIrredUnknown`
 */
int32_t IrreducibleVerdictOverQ(const XmPoly f)
{
    int32_t deg = 0;
    if (XmNumberTheory_PolyDegree(f, &deg) != XM_OK) {
        return kIrredUnknown;
    }
    if (deg < 1) {
        return kIrredProvedReducible; /* 常数/零多项式不算不可约 */
    }
    if (deg == 1) {
        return kIrredProved;
    }
    if (deg > kRefMaxDeg) {
        return kIrredUnknown; /* 参照实现的次数上限（超出即不判） */
    }
    int64_t nums[kRefMaxDeg + 1];
    int64_t dens[kRefMaxDeg + 1];
    int64_t lcm = 1;
    for (int32_t i = 0; i <= deg; ++i) {
        if (!FetchCoeff(f, i, &nums[i], &dens[i])) {
            return kIrredUnknown;
        }
        lcm = LcmI64(lcm, dens[i]);
    }
    int64_t a[kRefMaxDeg + 1];
    for (int32_t i = 0; i <= deg; ++i) {
        a[i] = nums[i] * (lcm / dens[i]);
    }
    int64_t cont = 0;
    for (int32_t i = 0; i <= deg; ++i) {
        const int64_t v = (a[i] < 0) ? -a[i] : a[i];
        cont = GcdI64(cont, v);
    }
    if (cont == 0) {
        cont = 1;
    }
    for (int32_t i = 0; i <= deg; ++i) {
        a[i] /= cont;
    }
    int64_t lc = a[deg];
    if (lc < 0) {
        /* 符号归一（首项系数为正；不可约性与符号无关） */
        for (int32_t i = 0; i <= deg; ++i) {
            a[i] = -a[i];
        }
        lc = -lc;
    }
    static const uint32_t kPrimes[] = {3u,  5u,  7u,  11u, 13u, 17u, 19u, 23u, 29u, 31u,
                                        37u, 41u, 43u, 47u, 53u, 59u, 61u, 67u, 71u, 73u};
    for (size_t pi = 0; pi < (sizeof(kPrimes) / sizeof(kPrimes[0])); ++pi) {
        const uint32_t p = kPrimes[pi];
        const uint64_t pl = static_cast<uint64_t>(p);
        if ((lc % static_cast<int64_t>(p)) == 0) {
            continue; /* `p | lc` ⇒ 次数会丢 ⇒ 该模数不可用 */
        }
        uint32_t mod[kRefMaxDeg + 1];
        for (int32_t i = 0; i <= deg; ++i) {
            int64_t v = a[i] % static_cast<int64_t>(p);
            if (v < 0) {
                v += static_cast<int64_t>(p);
            }
            mod[i] = static_cast<uint32_t>(v);
        }
        /* 首一化（费马小定理求逆：`p` 是素数 ⇒ `lc^(p-2)` 是逆元） */
        uint32_t inv = 1u;
        uint32_t base = mod[deg];
        uint32_t e = p - 2u;
        while (e > 0u) {
            if ((e & 1u) != 0u) {
                inv = static_cast<uint32_t>((static_cast<uint64_t>(inv) * base) % pl);
            }
            base = static_cast<uint32_t>((static_cast<uint64_t>(base) * base) % pl);
            e >>= 1u;
        }
        for (int32_t i = 0; i <= deg; ++i) {
            mod[i] = static_cast<uint32_t>((static_cast<uint64_t>(mod[i]) * inv) % pl);
        }
        XmFPolyView view = {};
        view.structSize = static_cast<int32_t>(sizeof(XmFPolyView));
        view.p = p;
        view.count = deg + 1;
        view.coeffs = mod;
        int32_t irr = 0;
        if (XmNumberTheory_FieldPolyIsIrreducible(&view, &irr) != XM_OK) {
            return kIrredUnknown;
        }
        if (irr != 0) {
            return kIrredProved; /* 判据一：模 `p` 不可约 ⇒ `Q[x]` 上不可约 */
        }
    }
    /* 判据二（完备，限域）：首一 + 小系数 ⇒ 暴力枚举候选真因子 */
    if ((lc == 1) && (deg <= kRefMaxDeg)) {
        const RefPoly rf = RefMake(a, deg + 1);
        if (RefFactorBound(rf) <= 64) {
            RefPoly out[8];
            int32_t count = 0;
            RefFactorMonic(rf, out, &count, 8);
            return (count == 1) ? kIrredProved : kIrredProvedReducible;
        }
    }
    return kIrredUnknown;
}

/// 分解结果的**字节级签名**（系数逐项的十进制字符串 + 首项系数）
bool FactorSignature(const XmPoly* factors, int32_t count, const XmBigInt leadNum, const XmBigInt leadDen,
                      char* buf, size_t cap)
{
    size_t pos = 0u;
    buf[0] = '\0';
    auto append = [&buf, &pos, cap](const char* s) -> bool {
        const size_t n = std::strlen(s);
        if ((pos + n + 1u) > cap) {
            return false;
        }
        std::memcpy(buf + pos, s, n);
        pos += n;
        buf[pos] = '\0';
        return true;
    };
    for (int32_t i = 0; i < count; ++i) {
        int32_t deg = 0;
        if (XmNumberTheory_PolyDegree(factors[i], &deg) != XM_OK) {
            return false;
        }
        for (int32_t k = 0; k <= deg; ++k) {
            XmBigInt n = nullptr;
            XmBigInt d = nullptr;
            if (XmNumberTheory_PolyCoeff(factors[i], k, &n, &d) != XM_OK) {
                return false;
            }
            char nb[128];
            char db[128];
            const bool okN = BigToStr(n, nb, sizeof nb);
            const bool okD = BigToStr(d, db, sizeof db);
            (void)XmBigInt_Release(n);
            (void)XmBigInt_Release(d);
            if (!okN || !okD) {
                return false;
            }
            if (!append(nb) || !append("/") || !append(db) || !append(";")) {
                return false;
            }
        }
        if (!append("|")) {
            return false;
        }
    }
    char nb[128];
    char db[128];
    if (!BigToStr(leadNum, nb, sizeof nb) || !BigToStr(leadDen, db, sizeof db)) {
        return false;
    }
    return append(nb) && append("/") && append(db);
}

/// 被测分解的**恒等式**自检：`a == (leadNum/leadDen) · ∏ factors[i]`（`Q[x]` 精确）
bool FactorIdentityHolds(const XmPoly a, const XmPoly* factors, int32_t count, const XmBigInt leadNum,
                          const XmBigInt leadDen)
{
    const int64_t one[1] = {1};
    XmPoly prod = nullptr;
    if (XmNumberTheory_PolyFromI64(one, 1, &prod) != XM_OK) {
        return false;
    }
    for (int32_t i = 0; i < count; ++i) {
        XmPoly next = nullptr;
        if (XmNumberTheory_PolyMul(prod, factors[i], &next) != XM_OK) {
            (void)XmNumberTheory_PolyRelease(prod);
            return false;
        }
        (void)XmNumberTheory_PolyRelease(prod);
        prod = next;
    }
    XmPoly scaled = nullptr;
    if (XmNumberTheory_PolyScale(prod, leadNum, leadDen, &scaled) != XM_OK) {
        (void)XmNumberTheory_PolyRelease(prod);
        return false;
    }
    (void)XmNumberTheory_PolyRelease(prod);
    const bool ok = PolyEqPoly(scaled, a);
    (void)XmNumberTheory_PolyRelease(scaled);
    return ok;
}

} /* namespace */

extern "C" int XmTest_NumberTheoryPoly_Run(void)
{
    xmt::Case c;
    char msg[192];

    /* ── ① 构造与基本性质 ─────────────────────────────────────────────────── */
    {
        const int64_t coeffs[3] = {1, 2, 3};
        XmPoly p = nullptr;
        std::snprintf(msg, sizeof msg, "构造: PolyFromI64 成功");
        c.Status(XmNumberTheory_PolyFromI64(coeffs, 3, &p), XM_OK, msg);
        int32_t deg = 0;
        std::snprintf(msg, sizeof msg, "构造: 1+2x+3x^2 的次数为 2");
        c.Status(XmNumberTheory_PolyDegree(p, &deg), XM_OK, msg);
        c.Check(deg == 2, "构造: 1+2x+3x^2 的次数为 2");
        std::snprintf(msg, sizeof msg, "构造: 逐项系数可取回");
        c.Check(PolyEqInt(p, coeffs, 3), "构造: 逐项系数可取回");

        /* 零多项式：次数 -1，且没有系数 */
        const int64_t zeros[3] = {0, 0, 0};
        XmPoly z = nullptr;
        std::snprintf(msg, sizeof msg, "构造: 零多项式构造成功");
        c.Status(XmNumberTheory_PolyFromI64(zeros, 3, &z), XM_OK, msg);
        deg = 0;
        std::snprintf(msg, sizeof msg, "构造: 零多项式的次数查询成功");
        c.Status(XmNumberTheory_PolyDegree(z, &deg), XM_OK, msg);
        c.Check(deg == -1, "构造: 零多项式的次数为 -1");
        XmBigInt cn = nullptr;
        XmBigInt cd = nullptr;
        std::snprintf(msg, sizeof msg, "构造: 零多项式取系数返回 BAD_PARAM");
        c.Status(XmNumberTheory_PolyCoeff(z, 0, &cn, &cd), XM_BAD_PARAM, msg);
        c.Check((cn == nullptr) && (cd == nullptr), "构造: 零多项式取系数不写出参");

        /* 末尾零系数被裁掉 */
        const int64_t pad[3] = {5, 0, 0};
        XmPoly pp = nullptr;
        std::snprintf(msg, sizeof msg, "构造: 带末尾零的构造成功");
        c.Status(XmNumberTheory_PolyFromI64(pad, 3, &pp), XM_OK, msg);
        deg = 0;
        (void)XmNumberTheory_PolyDegree(pp, &deg);
        c.Check(deg == 0, "构造: 末尾零系数被裁掉（次数降为 0）");

        /* 有理系数：约分且分母取正 */
        const int64_t rn[2] = {2, 4};
        const int64_t rd[2] = {4, -8};
        XmPoly r = nullptr;
        std::snprintf(msg, sizeof msg, "构造: 有理系数构造成功");
        c.Status(MakeRatPoly(rn, rd, 2, &r) ? XM_OK : XM_DOMAIN, XM_OK, msg);
        const int64_t expNum[2] = {1, -1};
        const int64_t expDen[2] = {2, 2};
        std::snprintf(msg, sizeof msg, "构造: 有理系数被约分且分母取正");
        c.Check(PolyEqRat(r, expNum, expDen, 2), "构造: 有理系数被约分且分母取正");

        ReleasePoly(&p);
        ReleasePoly(&z);
        ReleasePoly(&pp);
        ReleasePoly(&r);
    }

    /* ── ② 四则算术 vs 独立 int64 参照 ───────────────────────────────────── */
    {
        for (int32_t i = 0; i < kArithCaseCount; ++i) {
            const ArithCase& k = kArithCases[i];
            const RefPoly ra = RefMake(k.a, k.aCount);
            const RefPoly rb = RefMake(k.b, k.bCount);
            XmPoly a = nullptr;
            XmPoly b = nullptr;
            if (!MakePoly(k.a, k.aCount, &a) || !MakePoly(k.b, k.bCount, &b)) {
                c.Check(false, "算术: 用例多项式可构造");
                ReleasePoly(&a);
                ReleasePoly(&b);
                continue;
            }
            XmPoly sum = nullptr;
            XmPoly dif = nullptr;
            XmPoly pro = nullptr;
            std::snprintf(msg, sizeof msg, "算术(%s): 加法成功", k.note);
            c.Status(XmNumberTheory_PolyAdd(a, b, &sum), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "算术(%s): 减法成功", k.note);
            c.Status(XmNumberTheory_PolySub(a, b, &dif), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "算术(%s): 乘法成功", k.note);
            c.Status(XmNumberTheory_PolyMul(a, b, &pro), XM_OK, msg);

            const RefPoly rs = RefAdd(ra, rb);
            const RefPoly rd2 = RefSub(ra, rb);
            const RefPoly rp = RefMul(ra, rb);
            RefPoly got;
            std::snprintf(msg, sizeof msg, "算术(%s): 加法与参照一致", k.note);
            c.Check(PolyToRef(sum, &got) && RefEq(got, rs), msg);
            std::snprintf(msg, sizeof msg, "算术(%s): 减法与参照一致", k.note);
            c.Check(PolyToRef(dif, &got) && RefEq(got, rd2), msg);
            std::snprintf(msg, sizeof msg, "算术(%s): 乘法与参照一致", k.note);
            c.Check(PolyToRef(pro, &got) && RefEq(got, rp), msg);

            /* 交换律：a + b == b + a（精确恒等式） */
            XmPoly sum2 = nullptr;
            (void)XmNumberTheory_PolyAdd(b, a, &sum2);
            std::snprintf(msg, sizeof msg, "算术(%s): 加法满足交换律", k.note);
            c.Check(PolyEqPoly(sum, sum2), msg);

            /* 分配律：(a+b)·c == a·c + b·c（c 取 b 自身） */
            XmPoly lhs = nullptr;
            XmPoly rhs1 = nullptr;
            XmPoly rhs2 = nullptr;
            XmPoly rhs = nullptr;
            (void)XmNumberTheory_PolyMul(sum, b, &lhs);
            (void)XmNumberTheory_PolyMul(a, b, &rhs1);
            (void)XmNumberTheory_PolyMul(b, b, &rhs2);
            (void)XmNumberTheory_PolyAdd(rhs1, rhs2, &rhs);
            std::snprintf(msg, sizeof msg, "算术(%s): 满足分配律", k.note);
            c.Check(PolyEqPoly(lhs, rhs), msg);

            /* a + (-a) == 0 */
            XmPoly neg = nullptr;
            XmPoly back = nullptr;
            (void)XmNumberTheory_PolyNeg(a, &neg);
            (void)XmNumberTheory_PolyAdd(a, neg, &back);
            std::snprintf(msg, sizeof msg, "算术(%s): a + (-a) = 0", k.note);
            c.Check(IsZeroPoly(back), msg);

            ReleasePoly(&a);
            ReleasePoly(&b);
            ReleasePoly(&sum);
            ReleasePoly(&dif);
            ReleasePoly(&pro);
            ReleasePoly(&sum2);
            ReleasePoly(&lhs);
            ReleasePoly(&rhs1);
            ReleasePoly(&rhs2);
            ReleasePoly(&rhs);
            ReleasePoly(&neg);
            ReleasePoly(&back);
        }
    }

    /* ── ③ 带余除法：重建恒等式 + 余数次数 ───────────────────────────────── */
    {
        const int64_t av[3] = {1, 2, 3};
        const int64_t bv[3] = {-1, 0, 1};
        XmPoly a = nullptr;
        XmPoly b = nullptr;
        (void)MakePoly(av, 3, &a);
        (void)MakePoly(bv, 3, &b);
        XmPoly q = nullptr;
        XmPoly r = nullptr;
        std::snprintf(msg, sizeof msg, "除法: 带余除法成功");
        c.Status(XmNumberTheory_PolyDivMod(a, b, &q, &r), XM_OK, msg);
        /* 重建：a = q·b + r */
        XmPoly qb = nullptr;
        XmPoly sum = nullptr;
        (void)XmNumberTheory_PolyMul(q, b, &qb);
        (void)XmNumberTheory_PolyAdd(qb, r, &sum);
        std::snprintf(msg, sizeof msg, "除法: a = q·b + r 精确成立");
        c.Check(PolyEqInt(sum, av, 3), msg);
        /* 余数次数 < 除数次数 */
        int32_t dr = 0;
        int32_t db = 0;
        (void)XmNumberTheory_PolyDegree(r, &dr);
        (void)XmNumberTheory_PolyDegree(b, &db);
        std::snprintf(msg, sizeof msg, "除法: 余数次数(%d) < 除数次数(%d)", dr, db);
        c.Check(dr < db, msg);
        /* 期望值：3x^2+2x+1 = 3(x^2-1) + (2x+4) */
        const int64_t expQ[1] = {3};
        const int64_t expR[2] = {4, 2};
        std::snprintf(msg, sizeof msg, "除法: 商与余数符合参照");
        c.Check(PolyEqInt(q, expQ, 1) && PolyEqInt(r, expR, 2), msg);
        /* 除以零多项式 ⇒ XM_DOMAIN，且两个出参都不写 */
        XmPoly zero = nullptr;
        const int64_t zc[1] = {0};
        (void)MakePoly(zc, 1, &zero);
        XmPoly q2 = nullptr;
        XmPoly r2 = nullptr;
        std::snprintf(msg, sizeof msg, "除法: 除以零多项式返回 DOMAIN");
        c.Status(XmNumberTheory_PolyDivMod(a, zero, &q2, &r2), XM_DOMAIN, msg);
        std::snprintf(msg, sizeof msg, "除法: 除以零多项式不写出参");
        c.Check((q2 == nullptr) && (r2 == nullptr), msg);
        ReleasePoly(&a);
        ReleasePoly(&b);
        ReleasePoly(&q);
        ReleasePoly(&r);
        ReleasePoly(&qb);
        ReleasePoly(&sum);
        ReleasePoly(&zero);
    }

    /* ── ④ 幂、导数、求值 ─────────────────────────────────────────────────── */
    {
        const int64_t av[3] = {1, 2, 3};
        const RefPoly ra = RefMake(av, 3);
        XmPoly a = nullptr;
        (void)MakePoly(av, 3, &a);

        /* 幂：a^3 == a·a·a（用公共乘法链重建） */
        XmPoly p1 = nullptr;
        XmPoly p2 = nullptr;
        XmPoly p3 = nullptr;
        XmPoly p3ref = nullptr;
        (void)XmNumberTheory_PolyPow(a, 1, &p1);
        (void)XmNumberTheory_PolyPow(a, 2, &p2);
        (void)XmNumberTheory_PolyPow(a, 3, &p3);
        (void)XmNumberTheory_PolyMul(p2, a, &p3ref);
        std::snprintf(msg, sizeof msg, "幂: a^3 与 a^2·a 一致");
        c.Check(PolyEqPoly(p3, p3ref), msg);
        /* a^0 == 1 */
        XmPoly p0 = nullptr;
        (void)XmNumberTheory_PolyPow(a, 0, &p0);
        const int64_t one[1] = {1};
        std::snprintf(msg, sizeof msg, "幂: a^0 = 1");
        c.Check(PolyEqInt(p0, one, 1), msg);
        /* 幂与参照的乘法一致 */
        const RefPoly r2 = RefMul(ra, ra);
        const RefPoly r3 = RefMul(r2, ra);
        RefPoly got;
        std::snprintf(msg, sizeof msg, "幂: a^2 与参照一致");
        c.Check(PolyToRef(p2, &got) && RefEq(got, r2), msg);
        std::snprintf(msg, sizeof msg, "幂: a^3 与参照一致");
        c.Check(PolyToRef(p3, &got) && RefEq(got, r3), msg);

        /* 导数 */
        XmPoly d = nullptr;
        std::snprintf(msg, sizeof msg, "导数: 求导成功");
        c.Status(XmNumberTheory_PolyDerivative(a, &d), XM_OK, msg);
        const RefPoly rdv = RefDeriv(ra);
        std::snprintf(msg, sizeof msg, "导数: 与参照一致");
        c.Check(PolyEqInt(d, rdv.c, rdv.n + 1), msg);
        /* 常数的导数为零 */
        const int64_t cst[1] = {7};
        XmPoly cp = nullptr;
        XmPoly cd = nullptr;
        (void)MakePoly(cst, 1, &cp);
        (void)XmNumberTheory_PolyDerivative(cp, &cd);
        int32_t cdg = 0;
        (void)XmNumberTheory_PolyDegree(cd, &cdg);
        std::snprintf(msg, sizeof msg, "导数: 常数的导数是零多项式");
        c.Check(cdg == -1, msg);

        /* 求值（Horner） */
        XmBigInt x = nullptr;
        XmBigInt num = nullptr;
        XmBigInt den = nullptr;
        (void)MakeBigI64(2, &x);
        std::snprintf(msg, sizeof msg, "求值: Horner 求值成功");
        c.Status(XmNumberTheory_PolyEval(a, x, &num, &den), XM_OK, msg);
        int64_t nv = 0;
        int64_t dv = 0;
        (void)XmBigInt_ToI64(num, &nv);
        (void)XmBigInt_ToI64(den, &dv);
        std::snprintf(msg, sizeof msg, "求值: 1+2x+3x^2 在 x=2 处等于 17");
        c.Check((nv == 17) && (dv == 1) && (nv == RefEval(ra, 2)), msg);
        (void)XmBigInt_Release(num);
        (void)XmBigInt_Release(den);

        /* 有理系数多项式的求值 */
        const int64_t rn[2] = {1, 1};
        const int64_t rd[2] = {1, 2};
        XmPoly rp = nullptr;
        (void)MakeRatPoly(rn, rd, 2, &rp);
        /* ⚠ 覆盖前必须**先释放**旧句柄：`XmBigInt_FromI64` 不接管旧句柄 ⇒ 直接覆盖
           会让旧句柄**泄漏**（ASan 可见）⇒ 句柄余额自检也会红。*/
        ReleaseBig(&x);
        (void)MakeBigI64(4, &x);
        num = nullptr;
        den = nullptr;
        (void)XmNumberTheory_PolyEval(rp, x, &num, &den);
        (void)XmBigInt_ToI64(num, &nv);
        (void)XmBigInt_ToI64(den, &dv);
        std::snprintf(msg, sizeof msg, "求值: 1+x/2 在 x=4 处等于 3");
        c.Check((nv == 3) && (dv == 1), msg);

        (void)XmBigInt_Release(num);
        (void)XmBigInt_Release(den);
        ReleaseBig(&x);
        ReleasePoly(&a);
        ReleasePoly(&p0);
        ReleasePoly(&p1);
        ReleasePoly(&p2);
        ReleasePoly(&p3);
        ReleasePoly(&p3ref);
        ReleasePoly(&d);
        ReleasePoly(&cp);
        ReleasePoly(&cd);
        ReleasePoly(&rp);
    }

    /* ── ⑤ 内容 / 本原部分 / 符号归一 ───────────────────────────────────── */
    {
        /* content × primitive = f（恒等式），且内容带符号 */
        const int64_t av[3] = {6, -12, 18};
        XmPoly a = nullptr;
        (void)MakePoly(av, 3, &a);
        XmBigInt cnum = nullptr;
        XmBigInt cden = nullptr;
        std::snprintf(msg, sizeof msg, "内容: content(6x^2-12x+18) 成功");
        c.Status(XmNumberTheory_PolyContent(a, &cnum, &cden), XM_OK, msg);
        int64_t cn = 0;
        int64_t cdv = 0;
        (void)XmBigInt_ToI64(cnum, &cn);
        (void)XmBigInt_ToI64(cden, &cdv);
        std::snprintf(msg, sizeof msg, "内容: 6x^2-12x+18 的内容是 6");
        c.Check((cn == 6) && (cdv == 1), msg);
        XmPoly prim = nullptr;
        std::snprintf(msg, sizeof msg, "本原: 本原部分构造成功");
        c.Status(XmNumberTheory_PolyPrimitivePart(a, &prim), XM_OK, msg);
        const int64_t expPrim[3] = {1, -2, 3};
        std::snprintf(msg, sizeof msg, "本原: 本原部分是 1-2x+3x^2");
        c.Check(PolyEqInt(prim, expPrim, 3), msg);
        /* content · primitive == f */
        XmPoly prod = nullptr;
        (void)XmNumberTheory_PolyScale(prim, cnum, cden, &prod);
        std::snprintf(msg, sizeof msg, "本原: content × primitive = 原多项式");
        c.Check(PolyEqInt(prod, av, 3), msg);

        /* 负首项：内容带符号 ⇒ 恒等式仍成立 */
        const int64_t nv[2] = {-1, -2};
        XmPoly na = nullptr;
        (void)MakePoly(nv, 2, &na);
        XmBigInt nnum = nullptr;
        XmBigInt nden = nullptr;
        (void)XmNumberTheory_PolyContent(na, &nnum, &nden);
        int64_t nn = 0;
        int64_t nd = 0;
        (void)XmBigInt_ToI64(nnum, &nn);
        (void)XmBigInt_ToI64(nden, &nd);
        std::snprintf(msg, sizeof msg, "内容: 负首项的内容是 -1");
        c.Check((nn == -1) && (nd == 1), msg);
        XmPoly nprim = nullptr;
        XmPoly nprod = nullptr;
        (void)XmNumberTheory_PolyPrimitivePart(na, &nprim);
        (void)XmNumberTheory_PolyScale(nprim, nnum, nden, &nprod);
        std::snprintf(msg, sizeof msg, "本原: 负首项时 content × primitive = 原多项式");
        c.Check(PolyEqInt(nprod, nv, 2), msg);

        /* 有理系数：内容 = 1/2，本原 = 2 + x */
        const int64_t rn[2] = {1, 1};
        const int64_t rd[2] = {1, 2};
        XmPoly rp = nullptr;
        (void)MakeRatPoly(rn, rd, 2, &rp);
        XmBigInt rnum = nullptr;
        XmBigInt rden = nullptr;
        (void)XmNumberTheory_PolyContent(rp, &rnum, &rden);
        int64_t rnv = 0;
        int64_t rdv = 0;
        (void)XmBigInt_ToI64(rnum, &rnv);
        (void)XmBigInt_ToI64(rden, &rdv);
        std::snprintf(msg, sizeof msg, "内容: 1+x/2 的内容是 1/2");
        c.Check((rnv == 1) && (rdv == 2), msg);
        XmPoly rprim = nullptr;
        (void)XmNumberTheory_PolyPrimitivePart(rp, &rprim);
        const int64_t expRPrim[2] = {2, 1};
        std::snprintf(msg, sizeof msg, "本原: 1+x/2 的本原部分是 2+x");
        c.Check(PolyEqInt(rprim, expRPrim, 2), msg);

        /* 符号归一 */
        XmPoly norm = nullptr;
        std::snprintf(msg, sizeof msg, "符号: 归一成功");
        c.Status(XmNumberTheory_PolyNormalizeSign(na, &norm), XM_OK, msg);
        const int64_t expNorm[2] = {1, 2};
        std::snprintf(msg, sizeof msg, "符号: -1-2x 归一为 1+2x");
        c.Check(PolyEqInt(norm, expNorm, 2), msg);

        (void)XmBigInt_Release(cnum);
        (void)XmBigInt_Release(cden);
        (void)XmBigInt_Release(nnum);
        (void)XmBigInt_Release(nden);
        (void)XmBigInt_Release(rnum);
        (void)XmBigInt_Release(rden);
        ReleasePoly(&a);
        ReleasePoly(&prim);
        ReleasePoly(&prod);
        ReleasePoly(&na);
        ReleasePoly(&nprim);
        ReleasePoly(&nprod);
        ReleasePoly(&rp);
        ReleasePoly(&rprim);
        ReleasePoly(&norm);
    }

    /* ── ⑥ GCD / LCM：首一、整除、金标准 ──────────────────────────────────── */
    {
        for (int32_t i = 0; i < kGcdCaseCount; ++i) {
            const GcdCase& k = kGcdCases[i];
            XmPoly a = nullptr;
            XmPoly b = nullptr;
            if (!MakePoly(k.a, k.aCount, &a) || !MakePoly(k.b, k.bCount, &b)) {
                c.Check(false, "GCD: 用例多项式可构造");
                ReleasePoly(&a);
                ReleasePoly(&b);
                continue;
            }
            XmPoly g = nullptr;
            std::snprintf(msg, sizeof msg, "GCD(%s): 求 GCD 成功", k.note);
            c.Status(XmNumberTheory_PolyGcd(a, b, &g), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "GCD(%s): 与金标准一致", k.note);
            c.Check(PolyEqRat(g, k.gNum, k.gDen, k.gCount), msg);
            std::snprintf(msg, sizeof msg, "GCD(%s): 结果首一", k.note);
            /* 零多项式**没有首项系数** ⇒ 「首一」对它不适用（`gcd(0, 0) = 0`
               是约定值，不是「首一的零多项式」）⇒ 零结果单独豁免。*/
            int32_t gdeg = 0;
            (void)XmNumberTheory_PolyDegree(g, &gdeg);
            c.Check((gdeg < 0) || IsMonic(g), msg);
            ReleasePoly(&a);
            ReleasePoly(&b);
            ReleasePoly(&g);
        }

        /* GCD 整除两条输入（独立整除判据） */
        {
            const int64_t av[3] = {-1, 0, 1};
            const int64_t bv[3] = {1, -2, 1};
            XmPoly a = nullptr;
            XmPoly b = nullptr;
            XmPoly g = nullptr;
            (void)MakePoly(av, 3, &a);
            (void)MakePoly(bv, 3, &b);
            (void)XmNumberTheory_PolyGcd(a, b, &g);
            int64_t gi[kRefMaxDeg + 1];
            int32_t gid = -1;
            const bool got = ClearDenoms(g, gi, &gid);
            std::snprintf(msg, sizeof msg, "GCD: 参照整除判据取到系数");
            c.Check(got, msg);
            std::snprintf(msg, sizeof msg, "GCD: gcd 整除第一条输入");
            c.Check(RefDivisible(av, 2, gi, gid), msg);
            std::snprintf(msg, sizeof msg, "GCD: gcd 整除第二条输入");
            c.Check(RefDivisible(bv, 2, gi, gid), msg);
            ReleasePoly(&a);
            ReleasePoly(&b);
            ReleasePoly(&g);
        }

        /* LCM：lcm × gcd 与 a × b 成比例；lcm 首一 */
        {
            const int64_t av[3] = {-1, 0, 1};
            const int64_t bv[3] = {1, -2, 1};
            XmPoly a = nullptr;
            XmPoly b = nullptr;
            XmPoly g = nullptr;
            XmPoly l = nullptr;
            (void)MakePoly(av, 3, &a);
            (void)MakePoly(bv, 3, &b);
            (void)XmNumberTheory_PolyGcd(a, b, &g);
            std::snprintf(msg, sizeof msg, "LCM: 求 LCM 成功");
            c.Status(XmNumberTheory_PolyLcm(a, b, &l), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "LCM: 结果首一");
            c.Check(IsMonic(l), msg);
            XmPoly lg = nullptr;
            XmPoly ab = nullptr;
            (void)XmNumberTheory_PolyMul(l, g, &lg);
            (void)XmNumberTheory_PolyMul(a, b, &ab);
            std::snprintf(msg, sizeof msg, "LCM: lcm × gcd 与 a × b 成比例");
            c.Check(PolyProportional(lg, ab), msg);
            /* 金标准：lcm(x^2-1, (x-1)^2) = x^3 - x^2 - x + 1 */
            const int64_t expL[4] = {1, -1, -1, 1};
            std::snprintf(msg, sizeof msg, "LCM: 与金标准一致");
            c.Check(PolyEqInt(l, expL, 4), msg);
            /* 任一为零 ⇒ LCM 为零 */
            const int64_t zc[1] = {0};
            XmPoly z = nullptr;
            XmPoly lz = nullptr;
            (void)MakePoly(zc, 1, &z);
            (void)XmNumberTheory_PolyLcm(a, z, &lz);
            int32_t lzg = 0;
            (void)XmNumberTheory_PolyDegree(lz, &lzg);
            std::snprintf(msg, sizeof msg, "LCM: 与零多项式的 LCM 是零多项式");
            c.Check(lzg == -1, msg);
            ReleasePoly(&a);
            ReleasePoly(&b);
            ReleasePoly(&g);
            ReleasePoly(&l);
            ReleasePoly(&lg);
            ReleasePoly(&ab);
            ReleasePoly(&z);
            ReleasePoly(&lz);
        }
    }

    /* ── ⑦ 结果式：金标准 + 反对称 + 互素判定 ─────────────────────────────── */
    {
        for (int32_t i = 0; i < kResCaseCount; ++i) {
            const ResCase& k = kResCases[i];
            XmPoly a = nullptr;
            XmPoly b = nullptr;
            if (!MakePoly(k.a, k.aCount, &a) || !MakePoly(k.b, k.bCount, &b)) {
                c.Check(false, "结果式: 用例多项式可构造");
                ReleasePoly(&a);
                ReleasePoly(&b);
                continue;
            }
            XmBigInt res = nullptr;
            std::snprintf(msg, sizeof msg, "结果式(%s): 计算成功", k.note);
            c.Status(XmNumberTheory_PolyResultant(a, b, &res), XM_OK, msg);
            int64_t rv = 0;
            if (res != nullptr) {
                (void)XmBigInt_ToI64(res, &rv);
            }
            std::snprintf(msg, sizeof msg, "结果式(%s): 与金标准一致", k.note);
            c.Check(rv == k.expect, msg);
            /* 反对称：Res(b,a) = (-1)^(m·n) · Res(a,b) */
            XmBigInt res2 = nullptr;
            (void)XmNumberTheory_PolyResultant(b, a, &res2);
            int64_t rv2 = 0;
            if (res2 != nullptr) {
                (void)XmBigInt_ToI64(res2, &rv2);
            }
            const int32_t m = k.aCount - 1;
            const int32_t n = k.bCount - 1;
            const int64_t sign = (((m * n) % 2) == 0) ? 1 : -1;
            std::snprintf(msg, sizeof msg, "结果式(%s): 反对称关系成立", k.note);
            c.Check(rv2 == (sign * rv), msg);
            (void)XmBigInt_Release(res);
            (void)XmBigInt_Release(res2);
            ReleasePoly(&a);
            ReleasePoly(&b);
        }

        /* Res ≠ 0 ⟺ gcd = 1 */
        {
            struct PairCase {
                int64_t a[3];
                int32_t aCount;
                int64_t b[3];
                int32_t bCount;
            };
            const PairCase kPairs[6] = {
                {{1, 0, 1}, 3, {-1, 0, 1}, 3},   /* x^2+1 与 x^2-1：互素 */
                {{1, 1, 1}, 3, {1, 0, 1}, 3},    /* x^2+x+1 与 x^2+1：互素 */
                {{-1, 0, 1}, 3, {-1, 1}, 2},    /* x^2-1 与 x-1：有公因子 */
                {{0, 1}, 2, {1, 1}, 2},          /* x 与 x+1：互素 */
                {{1, -2, 1}, 3, {1, -2, 1}, 3},  /* 同一多项式：有公因子 */
                {{2, 0, 1}, 3, {0, 1}, 2},       /* 2x^2+1 与 x：互素 */
            };
            for (int32_t i = 0; i < 6; ++i) {
                XmPoly a = nullptr;
                XmPoly b = nullptr;
                (void)MakePoly(kPairs[i].a, kPairs[i].aCount, &a);
                (void)MakePoly(kPairs[i].b, kPairs[i].bCount, &b);
                XmBigInt res = nullptr;
                (void)XmNumberTheory_PolyResultant(a, b, &res);
                int64_t rv = 0;
                if (res != nullptr) {
                    (void)XmBigInt_ToI64(res, &rv);
                }
                XmPoly g = nullptr;
                (void)XmNumberTheory_PolyGcd(a, b, &g);
                const bool coprime = IsConstOne(g);
                std::snprintf(msg, sizeof msg, "结果式: 第 %d 对的 Res≠0 与 gcd=1 一致", i);
                c.Check((rv != 0) == coprime, msg);
                (void)XmBigInt_Release(res);
                ReleasePoly(&a);
                ReleasePoly(&b);
                ReleasePoly(&g);
            }
        }

        /* 有理系数输入 ⇒ XM_DOMAIN，且不写出参 */
        {
            const int64_t rn[2] = {1, 1};
            const int64_t rd[2] = {1, 2};
            XmPoly rp = nullptr;
            const int64_t ai[2] = {1, 1};
            XmPoly ip = nullptr;
            (void)MakeRatPoly(rn, rd, 2, &rp);
            (void)MakePoly(ai, 2, &ip);
            XmBigInt sentinel = nullptr;
            (void)MakeBigI64(12345, &sentinel);
            XmBigInt res = sentinel;
            std::snprintf(msg, sizeof msg, "结果式: 有理系数输入返回 DOMAIN");
            c.Status(XmNumberTheory_PolyResultant(rp, ip, &res), XM_DOMAIN, msg);
            std::snprintf(msg, sizeof msg, "结果式: 有理系数输入不写出参");
            c.Check(res == sentinel, msg);
            ReleaseBig(&sentinel);
            ReleasePoly(&rp);
            ReleasePoly(&ip);
        }
    }

    /* ── ⑧ 有理根 ────────────────────────────────────────────────────────── */
    {
        for (int32_t i = 0; i < kRootCaseCount; ++i) {
            const RootCase& k = kRootCases[i];
            XmPoly a = nullptr;
            if (!MakePoly(k.coeffs, k.count, &a)) {
                c.Check(false, "有理根: 用例多项式可构造");
                ReleasePoly(&a);
                continue;
            }
            /* 查询模式 */
            int32_t need = -1;
            std::snprintf(msg, sizeof msg, "有理根(%s): 查询模式成功", k.note);
            c.Status(XmNumberTheory_PolyRationalRoots(a, nullptr, nullptr, 0, &need), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "有理根(%s): 查询模式给出需求数 %d", k.note,
                          k.rootCount);
            c.Check(need == k.rootCount, msg);

            /* 填充模式 */
            XmBigInt nums[8];
            XmBigInt dens[8];
            for (int32_t j = 0; j < 8; ++j) {
                nums[j] = nullptr;
                dens[j] = nullptr;
            }
            int32_t cnt = -1;
            std::snprintf(msg, sizeof msg, "有理根(%s): 填充模式成功", k.note);
            c.Status(XmNumberTheory_PolyRationalRoots(a, nums, dens, 8, &cnt), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "有理根(%s): 根的个数为 %d", k.note, k.rootCount);
            c.Check(cnt == k.rootCount, msg);
            /* 逐根核对（既约分数）+ 每个根确实是根（独立有理代入验算） */
            for (int32_t j = 0; (j < cnt) && (j < k.rootCount); ++j) {
                int64_t gn = 0;
                int64_t gd = 0;
                if (nums[j] != nullptr) {
                    (void)XmBigInt_ToI64(nums[j], &gn);
                }
                if (dens[j] != nullptr) {
                    (void)XmBigInt_ToI64(dens[j], &gd);
                }
                std::snprintf(msg, sizeof msg, "有理根(%s): 第 %d 个根 = %lld/%lld", k.note, j,
                              static_cast<long long>(k.nums[j]), static_cast<long long>(k.dens[j]));
                c.Check((gn == k.nums[j]) && (gd == k.dens[j]), msg);
                /* 独立验算：把根代回清分母后的整数多项式 ⇒ 必须为 0
                   （齐次形式 Σ cl_i·p^i·q^(d-i)，全程整数，与被测的判定路径独立）*/
                int64_t cl[kRefMaxDeg + 1];
                int32_t cd = -1;
                if (ClearDenoms(a, cl, &cd)) {
                    int64_t sum = 0;
                    for (int32_t t = 0; t <= cd; ++t) {
                        int64_t term = cl[t];
                        for (int32_t u = 0; u < t; ++u) {
                            term *= gn;
                        }
                        for (int32_t u = 0; u < (cd - t); ++u) {
                            term *= gd;
                        }
                        sum += term;
                    }
                    std::snprintf(msg, sizeof msg, "有理根(%s): 第 %d 个根代回后为零", k.note, j);
                    c.Check(sum == 0, msg);
                }
            }
            /* 升序（分数比较） */
            for (int32_t j = 1; j < cnt; ++j) {
                int64_t an = 0;
                int64_t ad = 0;
                int64_t bn = 0;
                int64_t bd = 0;
                (void)XmBigInt_ToI64(nums[j - 1], &an);
                (void)XmBigInt_ToI64(dens[j - 1], &ad);
                (void)XmBigInt_ToI64(nums[j], &bn);
                (void)XmBigInt_ToI64(dens[j], &bd);
                const int64_t lhs = an * bd;
                const int64_t rhs = bn * ad;
                std::snprintf(msg, sizeof msg, "有理根(%s): 第 %d 个根不小于前一个", k.note, j);
                c.Check(lhs <= rhs, msg);
            }
            for (int32_t j = 0; j < 8; ++j) {
                if (nums[j] != nullptr) {
                    (void)XmBigInt_Release(nums[j]);
                }
                if (dens[j] != nullptr) {
                    (void)XmBigInt_Release(dens[j]);
                }
            }
            ReleasePoly(&a);
        }

        /* 溢出模式：容量不足 ⇒ XM_OVERFLOW + 需求数，且**不写**根数组 */
        {
            const int64_t av[3] = {6, -5, 1};
            XmPoly a = nullptr;
            (void)MakePoly(av, 3, &a);
            XmBigInt nums[2];
            XmBigInt dens[2];
            XmBigInt sentinelNum = nullptr;
            XmBigInt sentinelDen = nullptr;
            (void)MakeBigI64(999, &sentinelNum);
            (void)MakeBigI64(777, &sentinelDen);
            nums[0] = sentinelNum;
            nums[1] = sentinelNum;
            dens[0] = sentinelDen;
            dens[1] = sentinelDen;
            int32_t cnt = -1;
            std::snprintf(msg, sizeof msg, "有理根: 容量不足返回 OVERFLOW");
            c.Status(XmNumberTheory_PolyRationalRoots(a, nums, dens, 1, &cnt), XM_OVERFLOW, msg);
            std::snprintf(msg, sizeof msg, "有理根: 容量不足时写出需求数");
            c.Check(cnt == 2, msg);
            std::snprintf(msg, sizeof msg, "有理根: 容量不足时不写根数组");
            c.Check((nums[0] == sentinelNum) && (dens[0] == sentinelDen), msg);
            ReleaseBig(&sentinelNum);
            ReleaseBig(&sentinelDen);
            ReleasePoly(&a);
        }

        /* 零多项式 ⇒ XM_DOMAIN */
        {
            const int64_t zc[1] = {0};
            XmPoly z = nullptr;
            (void)MakePoly(zc, 1, &z);
            int32_t cnt = -1;
            std::snprintf(msg, sizeof msg, "有理根: 零多项式返回 DOMAIN");
            c.Status(XmNumberTheory_PolyRationalRoots(z, nullptr, nullptr, 0, &cnt), XM_DOMAIN, msg);
            ReleasePoly(&z);
        }
    }

    /* ── ⑨ 平方自由分解 ──────────────────────────────────────────────────── */
    {
        for (int32_t i = 0; i < kSqFreeCaseCount; ++i) {
            const SqFreeCase& k = kSqFreeCases[i];
            XmPoly a = nullptr;
            if (!MakePoly(k.coeffs, k.count, &a)) {
                c.Check(false, "平方自由: 用例多项式可构造");
                ReleasePoly(&a);
                continue;
            }
            int32_t need = -1;
            std::snprintf(msg, sizeof msg, "平方自由(%s): 查询模式成功", k.note);
            c.Status(XmNumberTheory_PolySquareFree(a, nullptr, 0, &need), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "平方自由(%s): 查询模式给出需求数 %d", k.note, k.partNum);
            c.Check(need == k.partNum, msg);

            XmPoly parts[4];
            for (int32_t j = 0; j < 4; ++j) {
                parts[j] = nullptr;
            }
            int32_t cnt = -1;
            std::snprintf(msg, sizeof msg, "平方自由(%s): 填充模式成功", k.note);
            c.Status(XmNumberTheory_PolySquareFree(a, parts, 4, &cnt), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "平方自由(%s): 部分个数为 %d", k.note, k.partNum);
            c.Check(cnt == k.partNum, msg);
            for (int32_t j = 0; (j < cnt) && (j < k.partNum); ++j) {
                std::snprintf(msg, sizeof msg, "平方自由(%s): 第 %d 部分与金标准一致", k.note, j);
                c.Check(PolyEqInt(parts[j], k.parts[j], k.partCount[j]), msg);
            }
            /* 恒等式：∏ parts[i]^(i+1) == 原多项式
               ⚠ **常数多项式的分解为空**（公共头已冻结该语义）⇒ 空乘积 = 1 ≠ 常数
               ⇒ 该恒等式**只对非常数输入成立**（常数的内容被分解丢掉了）。*/
            XmPoly acc = nullptr;
            const int64_t one[1] = {1};
            (void)MakePoly(one, 1, &acc);
            for (int32_t j = 0; j < cnt; ++j) {
                XmPoly pw = nullptr;
                XmPoly mul = nullptr;
                (void)XmNumberTheory_PolyPow(parts[j], static_cast<uint32_t>(j + 1), &pw);
                (void)XmNumberTheory_PolyMul(acc, pw, &mul);
                ReleasePoly(&acc);
                ReleasePoly(&pw);
                acc = mul;
            }
            if (k.count > 1) {
                std::snprintf(msg, sizeof msg, "平方自由(%s): ∏ parts[i]^(i+1) 复原原多项式", k.note);
                c.Check(PolyEqInt(acc, k.coeffs, k.count), msg);
            }
            /* 各部分两两互素 */
            for (int32_t j = 0; j < cnt; ++j) {
                for (int32_t m = j + 1; m < cnt; ++m) {
                    XmPoly gg = nullptr;
                    (void)XmNumberTheory_PolyGcd(parts[j], parts[m], &gg);
                    int32_t gd = 0;
                    (void)XmNumberTheory_PolyDegree(gg, &gd);
                    std::snprintf(msg, sizeof msg, "平方自由(%s): 第 %d 与第 %d 部分互素", k.note, j, m);
                    c.Check((gd == 0) && PolyEqInt(gg, one, 1), msg);
                    ReleasePoly(&gg);
                }
            }
            ReleasePoly(&acc);
            for (int32_t j = 0; j < 4; ++j) {
                ReleasePoly(&parts[j]);
            }
            ReleasePoly(&a);
        }
    }

    /* ── ⑩ 失败不写出参（哨兵：塞入合法旧句柄） ─────────────────────────── */
    {
        const int64_t av[2] = {1, 1};
        XmPoly a = nullptr;
        (void)MakePoly(av, 2, &a);
        XmPoly sentinel = nullptr;
        (void)MakePoly(av, 2, &sentinel);
        /* 真正的零多项式（**不能**拿哨兵当零用：哨兵是 1+x）*/
        const int64_t zc[1] = {0};
        XmPoly zero = nullptr;
        (void)MakePoly(zc, 1, &zero);

        /* 除以零 ⇒ 出参保持哨兵 */
        XmPoly q = sentinel;
        XmPoly r = sentinel;
        std::snprintf(msg, sizeof msg, "负路径: 除以零时出参保持哨兵");
        c.Status(XmNumberTheory_PolyDivMod(a, zero, &q, &r), XM_DOMAIN, msg);
        std::snprintf(msg, sizeof msg, "负路径: 除以零不写出参");
        c.Check((q == sentinel) && (r == sentinel), msg);

        /* 零标量 ⇒ XM_DOMAIN，出参保持哨兵 */
        XmBigInt zeroNum = nullptr;
        XmBigInt one = nullptr;
        (void)MakeBigI64(0, &zeroNum);
        (void)MakeBigI64(1, &one);
        XmPoly sc = sentinel;
        std::snprintf(msg, sizeof msg, "负路径: 零标量返回 DOMAIN");
        c.Status(XmNumberTheory_PolyScale(a, zeroNum, one, &sc), XM_DOMAIN, msg);
        std::snprintf(msg, sizeof msg, "负路径: 零标量不写出参");
        c.Check(sc == sentinel, msg);
        XmPoly sc2 = sentinel;
        std::snprintf(msg, sizeof msg, "负路径: 零分母返回 DOMAIN");
        c.Status(XmNumberTheory_PolyScale(a, one, zeroNum, &sc2), XM_DOMAIN, msg);
        std::snprintf(msg, sizeof msg, "负路径: 零分母不写出参");
        c.Check(sc2 == sentinel, msg);

        /* 零多项式求值 ⇒ XM_BAD_PARAM，出参保持哨兵 */
        XmBigInt sn = nullptr;
        XmBigInt sd = nullptr;
        (void)MakeBigI64(4242, &sn);
        (void)MakeBigI64(2424, &sd);
        XmBigInt on = sn;
        XmBigInt od = sd;
        std::snprintf(msg, sizeof msg, "负路径: 零多项式求值返回 BAD_PARAM");
        c.Status(XmNumberTheory_PolyEval(zero, one, &on, &od), XM_BAD_PARAM, msg);
        std::snprintf(msg, sizeof msg, "负路径: 零多项式求值不写出参");
        c.Check((on == sn) && (od == sd), msg);

        /* 构造失败 ⇒ 出参保持哨兵 */
        XmPoly np = sentinel;
        std::snprintf(msg, sizeof msg, "负路径: count<0 返回 BAD_PARAM");
        c.Status(XmNumberTheory_PolyFromI64(av, -1, &np), XM_BAD_PARAM, msg);
        std::snprintf(msg, sizeof msg, "负路径: 构造失败不写出参");
        c.Check(np == sentinel, msg);
        /* 分母为零 ⇒ XM_DOMAIN，出参保持哨兵 */
        XmBigInt zden = nullptr;
        XmBigInt bnum = nullptr;
        (void)MakeBigI64(0, &zden);
        (void)MakeBigI64(1, &bnum);
        XmPoly np2 = sentinel;
        std::snprintf(msg, sizeof msg, "负路径: 零分母构造返回 DOMAIN");
        c.Status(XmNumberTheory_PolyNew(&bnum, &zden, 1, &np2), XM_DOMAIN, msg);
        std::snprintf(msg, sizeof msg, "负路径: 零分母构造不写出参");
        c.Check(np2 == sentinel, msg);

        ReleaseBig(&zeroNum);
        ReleaseBig(&one);
        ReleaseBig(&sn);
        ReleaseBig(&sd);
        ReleaseBig(&zden);
        ReleaseBig(&bnum);
        ReleasePoly(&a);
        ReleasePoly(&sentinel);
        ReleasePoly(&zero);
    }

    /* ── ⑪ 小规模穷举 + 暴力公共因子参照 ────────────────────────────────── */
    {
        /* 系数网格 {-2..2}³ 的全部 125 条多项式（次数 ≤ 2）*/
        constexpr int32_t kGridCount = 125;
        int64_t grid[kGridCount][3];
        for (int32_t i = 0; i < kGridCount; ++i) {
            grid[i][0] = static_cast<int64_t>(i % 5) - 2;
            grid[i][1] = static_cast<int64_t>((i / 5) % 5) - 2;
            grid[i][2] = static_cast<int64_t>((i / 25) % 5) - 2;
        }

        int32_t checked = 0;
        int32_t skipped = 0;
        int32_t monicOk = 0;
        int32_t divOk = 0;
        int32_t lcmOk = 0;
        uint64_t state = 0x9E3779B97F4A7C15ULL;
        for (int32_t t = 0; t < 48; ++t) {
            const uint64_t ra = xmnumtest::RefNextU64(&state);
            const uint64_t rb = xmnumtest::RefNextU64(&state);
            const int32_t ia = static_cast<int32_t>(ra % static_cast<uint64_t>(kGridCount));
            const int32_t ib = static_cast<int32_t>(rb % static_cast<uint64_t>(kGridCount));
            const RefPoly pa = RefMake(grid[ia], 3);
            const RefPoly pb = RefMake(grid[ib], 3);
            if ((pa.n < 0) && (pb.n < 0)) {
                ++skipped; /* 零与零：GCD 为零多项式（非首一）⇒ 该对不参与判据 */
                continue;
            }
            XmPoly a = nullptr;
            XmPoly b = nullptr;
            if (!MakePoly(grid[ia], 3, &a) || !MakePoly(grid[ib], 3, &b)) {
                c.Check(false, "穷举: 用例多项式可构造");
                ReleasePoly(&a);
                ReleasePoly(&b);
                continue;
            }
            XmPoly g = nullptr;
            XmPoly l = nullptr;
            (void)XmNumberTheory_PolyGcd(a, b, &g);
            (void)XmNumberTheory_PolyLcm(a, b, &l);
            ++checked;

            /* ① GCD 首一 */
            if (IsMonic(g)) {
                ++monicOk;
            }
            /* ② GCD 整除两条输入（独立伪余式判据） */
            int64_t gi[kRefMaxDeg + 1];
            int32_t gid = -1;
            if (ClearDenoms(g, gi, &gid)) {
                bool ok = true;
                if (pa.n >= 0) {
                    ok = RefDivisible(pa.c, pa.n, gi, gid);
                }
                if (ok && (pb.n >= 0)) {
                    ok = RefDivisible(pb.c, pb.n, gi, gid);
                }
                if (ok) {
                    ++divOk;
                }
            }
            /* ③ lcm × gcd 与 a × b 成比例 */
            XmPoly lg = nullptr;
            XmPoly ab = nullptr;
            (void)XmNumberTheory_PolyMul(l, g, &lg);
            (void)XmNumberTheory_PolyMul(a, b, &ab);
            if (PolyProportional(lg, ab)) {
                ++lcmOk;
            }
            ReleasePoly(&lg);
            ReleasePoly(&ab);

            /* ④ 暴力枚举公共因子 h（整数候选）：每个公共因子都必须整除 GCD */
            int64_t ci[kRefMaxDeg + 1];
            int32_t cd = -1;
            const bool cleared = ClearDenoms(g, ci, &cd);
            if (cleared) {
                const int32_t maxDeg = (pa.n < pb.n) ? pa.n : pb.n;
                bool allDivide = true;
                /* 暴力枚举公共因子 h（整数候选；系数范围 ±8 覆盖整除子界）：
                   每个公共因子都必须整除 GCD（首一化前的清分母整数形式）。*/
                for (int32_t hdeg = 0; (hdeg <= maxDeg) && allDivide; ++hdeg) {
                    const int32_t nLow = (hdeg >= 1) ? -8 : 0;
                    const int32_t nHigh = (hdeg >= 1) ? 8 : 0;
                    for (int32_t lc = -8; (lc <= 8) && allDivide; ++lc) {
                        if (lc == 0) {
                            continue;
                        }
                        for (int32_t h1 = nLow; (h1 <= nHigh) && allDivide; ++h1) {
                            for (int32_t h0 = nLow; (h0 <= nHigh) && allDivide; ++h0) {
                                int64_t hc[3] = {0, 0, 0};
                                hc[0] = h0;
                                hc[1] = h1;
                                hc[2] = (hdeg >= 2) ? lc : 0;
                                if (hdeg == 0) {
                                    hc[0] = lc;
                                } else if (hdeg == 1) {
                                    hc[1] = lc;
                                }
                                const bool da = (pa.n >= 0) && RefDivisible(pa.c, pa.n, hc, hdeg);
                                const bool db = (pb.n >= 0) && RefDivisible(pb.c, pb.n, hc, hdeg);
                                if (!da || !db) {
                                    continue; /* 不是公共因子 */
                                }
                                if (!RefDivisible(ci, cd, hc, hdeg)) {
                                    allDivide = false;
                                    break;
                                }
                            }
                        }
                    }
                }
                std::snprintf(msg, sizeof msg, "穷举: 第 %d 对的每个公共因子都整除 GCD", t);
                c.Check(allDivide, msg);
            }
            ReleasePoly(&a);
            ReleasePoly(&b);
            ReleasePoly(&g);
            ReleasePoly(&l);
        }
        std::snprintf(msg, sizeof msg, "穷举: 完成 %d 对随机用例（跳过零零对 %d）", checked, skipped);
        c.Check(checked == (48 - skipped), msg);
        std::snprintf(msg, sizeof msg, "穷举: 全部 %d 对的 GCD 首一", monicOk);
        c.Check(monicOk == checked, msg);
        std::snprintf(msg, sizeof msg, "穷举: 全部 %d 对的 GCD 整除两条输入", divOk);
        c.Check(divOk == checked, msg);
        std::snprintf(msg, sizeof msg, "穷举: 全部 %d 对满足 lcm×gcd ∝ a×b", lcmOk);
        c.Check(lcmOk == checked, msg);
    }

    /* ── 完整不可约因式分解（XmNumberTheory_PolyFactor）──────────────────────── */
    {
        struct FactorCase {
            int64_t coeffs[8];   ///< 输入多项式（整系数；低次在前）
            int32_t count;       ///< 系数个数
            int32_t expectCount; ///< 期望的因子个数（含重数）
            int32_t expectX1;    ///< 期望的「`x-1` 或 `x+1`」因子个数（重数分布）
            int64_t leadNum;     ///< 期望的首项系数分子
            int64_t leadDen;     ///< 期望的首项系数分母
            const char* note;
        };
        const FactorCase kFactorCases[] = {
            {{-1, 1}, 2, 1, 1, 1, 1, "x-1 ⇒ 一个一次因子"},
            {{-1, 0, 1}, 3, 2, 2, 1, 1, "x^2-1 ⇒ (x-1)(x+1)"},
            {{-1, 3, -3, 1}, 4, 3, 3, 1, 1, "(x-1)^3 ⇒ 三个 x-1"},
            {{1, -1, -1, 1}, 4, 3, 3, 1, 1, "(x-1)^2(x+1) ⇒ 两个 x-1 + 一个 x+1"},
            {{-1, 0, 0, 1}, 4, 2, 1, 1, 1, "x^3-1 ⇒ (x-1)(x^2+x+1)"},
            {{1, 0, 1}, 3, 1, 0, 1, 1, "x^2+1 ⇒ 不可约"},
            {{-1, 0, 0, 0, 1}, 5, 3, 2, 1, 1, "x^4-1 ⇒ (x-1)(x+1)(x^2+1)"},
            {{1, 0, 0, 0, 1}, 5, 1, 0, 1, 1, "x^4+1 ⇒ 不可约"},
            {{4, 0, 0, 0, 1}, 5, 2, 0, 1, 1, "x^4+4 ⇒ (x^2-2x+2)(x^2+2x+2)"},
            {{1, 1, 0, 1}, 4, 1, 0, 1, 1, "x^3+x+1 ⇒ 不可约"},
            {{3, 0, 3}, 3, 1, 0, 3, 1, "3(x^2+1) ⇒ 首项系数 3"},
            {{-1, 0, 0, 0, 0, 1}, 6, 2, 1, 1, 1, "x^5-1 ⇒ (x-1)(x^4+x^3+x^2+x+1)"},
            {{-2, 0, 0, -2}, 4, 2, 1, -2, 1, "-2(x^3+1) ⇒ 首项系数 -2"},
        };
        constexpr int32_t kFactorCaseCount =
            static_cast<int32_t>(sizeof(kFactorCases) / sizeof(kFactorCases[0]));

        for (int32_t t = 0; t < kFactorCaseCount; ++t) {
            const FactorCase& k = kFactorCases[t];
            XmPoly a = nullptr;
            std::snprintf(msg, sizeof msg, "因式分解: 第 %d 例（%s）构造输入", t, k.note);
            c.Status(XmNumberTheory_PolyFromI64(k.coeffs, k.count, &a), XM_OK, msg);

            /* ── 查询模式（`cap == 0`）：返回 OK + 需求数 + 首项系数 ───────────── */
            int32_t need = -777;
            XmBigInt qln = nullptr;
            XmBigInt qld = nullptr;
            std::snprintf(msg, sizeof msg, "因式分解: 第 %d 例的查询模式返回 OK", t);
            c.Status(XmNumberTheory_PolyFactor(a, nullptr, 0, &need, &qln, &qld), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "因式分解: 第 %d 例的需求数 = %d", t, k.expectCount);
            c.Check(need == k.expectCount, msg);
            int64_t qlnv = 0;
            int64_t qldv = 0;
            const bool qLeadOk = (XmBigInt_ToI64(qln, &qlnv) == XM_OK) &&
                                 (XmBigInt_ToI64(qld, &qldv) == XM_OK);
            std::snprintf(msg, sizeof msg, "因式分解: 第 %d 例的查询模式给出首项系数", t);
            c.Check(qLeadOk && (qlnv == k.leadNum) && (qldv == k.leadDen), msg);

            /* ── 填充模式 ─────────────────────────────────────────────────────── */
            XmPoly factors[16];
            for (int32_t i = 0; i < 16; ++i) {
                factors[i] = nullptr;
            }
            int32_t got = -777;
            XmBigInt ln = nullptr;
            XmBigInt ld = nullptr;
            std::snprintf(msg, sizeof msg, "因式分解: 第 %d 例的填充模式返回 OK", t);
            c.Status(XmNumberTheory_PolyFactor(a, factors, 16, &got, &ln, &ld), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "因式分解: 第 %d 例的因子个数 = %d", t, k.expectCount);
            c.Check(got == k.expectCount, msg);
            int64_t lnv = 0;
            int64_t ldv = 0;
            const bool leadOk = (XmBigInt_ToI64(ln, &lnv) == XM_OK) && (XmBigInt_ToI64(ld, &ldv) == XM_OK);
            std::snprintf(msg, sizeof msg, "因式分解: 第 %d 例的首项系数 = %lld/%lld", t,
                          (long long)k.leadNum, (long long)k.leadDen);
            c.Check(leadOk && (lnv == k.leadNum) && (ldv == k.leadDen), msg);

            /* ── 锚点①：恒等式 `a == (leadNum/leadDen) · ∏ factors[i]`（精确）── */
            std::snprintf(msg, sizeof msg, "因式分解: 第 %d 例满足 a == (lead)·∏factors（Q[x] 精确）", t);
            c.Check(FactorIdentityHolds(a, factors, got, ln, ld), msg);

            /* ── 锚点②：每个因子在 `Q[x]` 上不可约（独立判据：模 p 的 Rabin 判据）── */
            bool allIrreducible = true;
            for (int32_t i = 0; i < got; ++i) {
                if (IrreducibleVerdictOverQ(factors[i]) != kIrredProved) {
                    allIrreducible = false;
                }
            }
            std::snprintf(msg, sizeof msg, "因式分解: 第 %d 例的每个因子都不可约（模 p Rabin 判据）", t);
            c.Check(allIrreducible, msg);

            /* ── 锚点④：首一 + 排序（次数升序；同次数按系数字典序）────────────── */
            bool allMonic = true;
            bool sorted = true;
            for (int32_t i = 0; i < got; ++i) {
                if (!IsMonic(factors[i])) {
                    allMonic = false;
                }
                if ((i > 0) && (FactorCmp(factors[i - 1], factors[i]) > 0)) {
                    sorted = false;
                }
            }
            std::snprintf(msg, sizeof msg, "因式分解: 第 %d 例的每个因子都首一", t);
            c.Check(allMonic, msg);
            std::snprintf(msg, sizeof msg, "因式分解: 第 %d 例的因子按次数升序 + 系数字典序排列", t);
            c.Check(sorted, msg);

            /* ── 锚点③：带重数（`(x-1)^3` ⇒ 三个 `x-1`）───────────────────────── */
            {
                int32_t ones = 0;
                int32_t plusOnes = 0;
                for (int32_t i = 0; i < got; ++i) {
                    const int64_t minusOne[2] = {-1, 1};
                    const int64_t plusOne[2] = {1, 1};
                    if (PolyEqInt(factors[i], minusOne, 2)) {
                        ++ones;
                    }
                    if (PolyEqInt(factors[i], plusOne, 2)) {
                        ++plusOnes;
                    }
                }
                std::snprintf(msg, sizeof msg, "因式分解: 第 %d 例的重数分布正确（x-1 / x+1 的个数 = %d）", t,
                              k.expectX1);
                c.Check((ones + plusOnes) == k.expectX1, msg);
            }

            for (int32_t i = 0; i < 16; ++i) {
                if (factors[i] != nullptr) {
                    (void)XmNumberTheory_PolyRelease(factors[i]);
                }
            }
            (void)XmBigInt_Release(qln);
            (void)XmBigInt_Release(qld);
            (void)XmBigInt_Release(ln);
            (void)XmBigInt_Release(ld);
            (void)XmNumberTheory_PolyRelease(a);
        }

        /* ── 有理系数输入（分母非 1 的路径）────────────────────────────────── */
        {
            const int64_t nums[3] = {1, 1, 2};  /* 2x^2 + x + 1 */
            const int64_t dens[3] = {1, 1, 1};
            XmPoly a = nullptr;
            std::snprintf(msg, sizeof msg, "因式分解: 构造有理系数输入 2x^2+x+1");
            c.Check(MakeRatPoly(nums, dens, 3, &a), msg);
            XmPoly factors[8];
            for (int32_t i = 0; i < 8; ++i) {
                factors[i] = nullptr;
            }
            int32_t got = -777;
            XmBigInt ln = nullptr;
            XmBigInt ld = nullptr;
            std::snprintf(msg, sizeof msg, "因式分解: 有理系数输入的填充模式返回 OK");
            c.Status(XmNumberTheory_PolyFactor(a, factors, 8, &got, &ln, &ld), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "因式分解: 2x^2+x+1 不可约 ⇒ 一个因子");
            c.Check(got == 1, msg);
            int64_t lnv = 0;
            int64_t ldv = 0;
            const bool leadOk = (XmBigInt_ToI64(ln, &lnv) == XM_OK) && (XmBigInt_ToI64(ld, &ldv) == XM_OK);
            std::snprintf(msg, sizeof msg, "因式分解: 2x^2+x+1 的首项系数 = 2/1");
            c.Check(leadOk && (lnv == 2) && (ldv == 1), msg);
            std::snprintf(msg, sizeof msg, "因式分解: 2x^2+x+1 满足恒等式");
            c.Check(FactorIdentityHolds(a, factors, got, ln, ld), msg);
            std::snprintf(msg, sizeof msg, "因式分解: 2x^2+x+1 的因子不可约");
            c.Check((got == 1) && (IrreducibleVerdictOverQ(factors[0]) == kIrredProved), msg);
            for (int32_t i = 0; i < 8; ++i) {
                if (factors[i] != nullptr) {
                    (void)XmNumberTheory_PolyRelease(factors[i]);
                }
            }
            (void)XmBigInt_Release(ln);
            (void)XmBigInt_Release(ld);
            (void)XmNumberTheory_PolyRelease(a);
        }
        {
            const int64_t nums[3] = {1, -5, 6}; /* 6x^2 - 5x + 1 = (3x-1)(2x-1) */
            const int64_t dens[3] = {1, 1, 1};
            XmPoly a = nullptr;
            std::snprintf(msg, sizeof msg, "因式分解: 构造有理系数输入 6x^2-5x+1");
            c.Check(MakeRatPoly(nums, dens, 3, &a), msg);
            XmPoly factors[8];
            for (int32_t i = 0; i < 8; ++i) {
                factors[i] = nullptr;
            }
            int32_t got = -777;
            XmBigInt ln = nullptr;
            XmBigInt ld = nullptr;
            std::snprintf(msg, sizeof msg, "因式分解: 6x^2-5x+1 的填充模式返回 OK");
            c.Status(XmNumberTheory_PolyFactor(a, factors, 8, &got, &ln, &ld), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "因式分解: 6x^2-5x+1 ⇒ 两个一次因子");
            c.Check(got == 2, msg);
            std::snprintf(msg, sizeof msg, "因式分解: 6x^2-5x+1 满足恒等式");
            c.Check(FactorIdentityHolds(a, factors, got, ln, ld), msg);
            std::snprintf(msg, sizeof msg, "因式分解: 6x^2-5x+1 的两个因子都不可约");
            c.Check((got == 2) && (IrreducibleVerdictOverQ(factors[0]) == kIrredProved) &&
                        (IrreducibleVerdictOverQ(factors[1]) == kIrredProved),
                    msg);
            for (int32_t i = 0; i < 8; ++i) {
                if (factors[i] != nullptr) {
                    (void)XmNumberTheory_PolyRelease(factors[i]);
                }
            }
            (void)XmBigInt_Release(ln);
            (void)XmBigInt_Release(ld);
            (void)XmNumberTheory_PolyRelease(a);
        }

        /* ── 锚点⑤：与朴素参照实现（暴力枚举候选因子）交叉互验 ───────────────── */
        {
            struct RefCase {
                int64_t coeffs[8];
                int32_t count;
                const char* note;
            };
            const RefCase kRefCases[] = {
                {{-1, 1, 1}, 3, "x^2-1"},
                {{-1, 3, -3, 1}, 4, "(x-1)^3"},
                {{1, -1, -1, 1}, 4, "(x-1)^2(x+1)"},
                {{-1, 0, 0, 1}, 4, "x^3-1"},
                {{1, 0, 1}, 3, "x^2+1"},
                {{-1, 0, 0, 0, 1}, 5, "x^4-1"},
                {{1, 0, 0, 0, 1}, 5, "x^4+1"},
                {{4, 0, 0, 0, 1}, 5, "x^4+4"},
                {{1, 1, 0, 1}, 4, "x^3+x+1"},
            };
            constexpr int32_t kRefCaseCount =
                static_cast<int32_t>(sizeof(kRefCases) / sizeof(kRefCases[0]));
            for (int32_t t = 0; t < kRefCaseCount; ++t) {
                const RefCase& k = kRefCases[t];
                /* 参照：暴力枚举 */
                RefPoly refF[8];
                int32_t refCount = 0;
                const RefPoly in = RefMake(k.coeffs, k.count);
                RefFactorMonic(in, refF, &refCount, 8);
                RefSortFactors(refF, refCount);
                /* 被测 */
                XmPoly a = nullptr;
                XmNumberTheory_PolyFromI64(k.coeffs, k.count, &a);
                XmPoly factors[16];
                for (int32_t i = 0; i < 16; ++i) {
                    factors[i] = nullptr;
                }
                int32_t got = -777;
                XmBigInt ln = nullptr;
                XmBigInt ld = nullptr;
                XmNumberTheory_PolyFactor(a, factors, 16, &got, &ln, &ld);
                std::snprintf(msg, sizeof msg, "交叉验: 第 %d 例（%s）的因子个数与朴素参照一致", t, k.note);
                c.Check(got == refCount, msg);
                bool same = (got == refCount);
                for (int32_t i = 0; (i < got) && (i < refCount); ++i) {
                    if (!PolyEqInt(factors[i], refF[i].c, refF[i].n + 1)) {
                        same = false;
                    }
                }
                std::snprintf(msg, sizeof msg, "交叉验: 第 %d 例（%s）的每个因子与朴素参照逐项相同", t, k.note);
                c.Check(same, msg);
                for (int32_t i = 0; i < 16; ++i) {
                    if (factors[i] != nullptr) {
                        (void)XmNumberTheory_PolyRelease(factors[i]);
                    }
                }
                (void)XmBigInt_Release(ln);
                (void)XmBigInt_Release(ld);
                (void)XmNumberTheory_PolyRelease(a);
            }
        }

        /* ── 锚点⑥：边界（常数 / 零多项式）─────────────────────────────────── */
        {
            const int64_t five[1] = {5};
            XmPoly a = nullptr;
            XmNumberTheory_PolyFromI64(five, 1, &a);
            int32_t count = -777;
            XmBigInt ln = nullptr;
            XmBigInt ld = nullptr;
            std::snprintf(msg, sizeof msg, "边界: 常数多项式的分解返回 OK");
            c.Status(XmNumberTheory_PolyFactor(a, nullptr, 0, &count, &ln, &ld), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "边界: 常数多项式的因子个数为 0");
            c.Check(count == 0, msg);
            int64_t lnv = 0;
            int64_t ldv = 0;
            const bool leadOk = (XmBigInt_ToI64(ln, &lnv) == XM_OK) && (XmBigInt_ToI64(ld, &ldv) == XM_OK);
            std::snprintf(msg, sizeof msg, "边界: 常数多项式的首项系数为 5/1");
            c.Check(leadOk && (lnv == 5) && (ldv == 1), msg);
            (void)XmBigInt_Release(ln);
            (void)XmBigInt_Release(ld);
            (void)XmNumberTheory_PolyRelease(a);

            /* 负常数 */
            const int64_t negThree[1] = {-3};
            XmNumberTheory_PolyFromI64(negThree, 1, &a);
            count = -777;
            ln = nullptr;
            ld = nullptr;
            std::snprintf(msg, sizeof msg, "边界: 负常数多项式的分解返回 OK");
            c.Status(XmNumberTheory_PolyFactor(a, nullptr, 0, &count, &ln, &ld), XM_OK, msg);
            lnv = 0;
            ldv = 0;
            const bool leadOk2 = (XmBigInt_ToI64(ln, &lnv) == XM_OK) && (XmBigInt_ToI64(ld, &ldv) == XM_OK);
            std::snprintf(msg, sizeof msg, "边界: 负常数多项式的首项系数为 -3/1");
            c.Check((count == 0) && leadOk2 && (lnv == -3) && (ldv == 1), msg);
            (void)XmBigInt_Release(ln);
            (void)XmBigInt_Release(ld);
            (void)XmNumberTheory_PolyRelease(a);

            /* 零多项式 ⇒ XM_DOMAIN（失败不写出参） */
            const int64_t zeros[3] = {0, 0, 0};
            XmNumberTheory_PolyFromI64(zeros, 3, &a);
            XmBigInt sentinelNum = nullptr;
            XmBigInt sentinelDen = nullptr;
            (void)MakeBigI64(987654321, &sentinelNum);
            (void)MakeBigI64(123456789, &sentinelDen);
            char sentinelNumStr[64];
            char sentinelDenStr[64];
            BigToStr(sentinelNum, sentinelNumStr, sizeof sentinelNumStr);
            BigToStr(sentinelDen, sentinelDenStr, sizeof sentinelDenStr);
            count = -777;
            ln = sentinelNum;
            ld = sentinelDen;
            std::snprintf(msg, sizeof msg, "边界: 零多项式返回 XM_DOMAIN");
            c.Status(XmNumberTheory_PolyFactor(a, nullptr, 0, &count, &ln, &ld), XM_DOMAIN, msg);
            char afterNumStr[64];
            char afterDenStr[64];
            BigToStr(ln, afterNumStr, sizeof afterNumStr);
            BigToStr(ld, afterDenStr, sizeof afterDenStr);
            std::snprintf(msg, sizeof msg, "边界: 零多项式的出参 count 未被改写");
            c.Check(count == -777, msg);
            std::snprintf(msg, sizeof msg, "边界: 零多项式的出参 leadNum 逐字节未变");
            c.Check((std::strcmp(sentinelNumStr, afterNumStr) == 0), msg);
            std::snprintf(msg, sizeof msg, "边界: 零多项式的出参 leadDen 逐字节未变");
            c.Check((std::strcmp(sentinelDenStr, afterDenStr) == 0), msg);
            ReleaseBig(&ln);
            ReleaseBig(&ld);
            (void)XmNumberTheory_PolyRelease(a);
        }

        /* ── 锚点⑦⑧⑨：查询模式 / 容量不足 / 失败不写出参 ─────────────────── */
        {
            const int64_t coeffs[4] = {-1, 0, 0, 1}; /* x^3 - 1 ⇒ 两个因子 */
            XmPoly a = nullptr;
            XmNumberTheory_PolyFromI64(coeffs, 4, &a);
            int32_t need = 0;
            XmBigInt qln = nullptr;
            XmBigInt qld = nullptr;
            XmNumberTheory_PolyFactor(a, nullptr, 0, &need, &qln, &qld);
            (void)XmBigInt_Release(qln);
            (void)XmBigInt_Release(qld);

            /* 容量不足 ⇒ XM_OVERFLOW + 需求数；`factors` 一个都不写 */
            XmPoly factors[8];
            for (int32_t i = 0; i < 8; ++i) {
                factors[i] = nullptr;
            }
            factors[0] = a; /* 哨兵：填充模式若写就会覆盖它 */
            int32_t count = -777;
            XmBigInt ln = nullptr;
            XmBigInt ld = nullptr;
            std::snprintf(msg, sizeof msg, "容量: 容量不足返回 XM_OVERFLOW");
            c.Status(XmNumberTheory_PolyFactor(a, factors, need - 1, &count, &ln, &ld), XM_OVERFLOW, msg);
            std::snprintf(msg, sizeof msg, "容量: 容量不足时 count = 需求数");
            c.Check(count == need, msg);
            std::snprintf(msg, sizeof msg, "容量: 容量不足时 factors 一个都不写");
            c.Check(factors[0] == a, msg);
            std::snprintf(msg, sizeof msg, "容量: 容量不足时 leadNum/leadDen 不写（仍为 NULL）");
            c.Check((ln == nullptr) && (ld == nullptr), msg);

            /* 查询模式 ⇒ 不写 `factors` */
            for (int32_t i = 0; i < 8; ++i) {
                factors[i] = nullptr;
            }
            factors[0] = a;
            count = -777;
            ln = nullptr;
            ld = nullptr;
            std::snprintf(msg, sizeof msg, "查询: 查询模式返回 OK");
            c.Status(XmNumberTheory_PolyFactor(a, factors, 0, &count, &ln, &ld), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "查询: 查询模式写需求数");
            c.Check(count == need, msg);
            std::snprintf(msg, sizeof msg, "查询: 查询模式不写 factors");
            c.Check(factors[0] == a, msg);

            /* 负路径：XM_BAD_PARAM（空句柄 / cap < 0 / cap > 0 而缓冲为空） */
            std::snprintf(msg, sizeof msg, "负路径: 空多项式句柄返回 XM_BAD_PARAM");
            c.Status(XmNumberTheory_PolyFactor(nullptr, factors, 8, &count, &ln, &ld), XM_BAD_PARAM, msg);
            std::snprintf(msg, sizeof msg, "负路径: 空 count 返回 XM_BAD_PARAM");
            c.Status(XmNumberTheory_PolyFactor(a, factors, 8, nullptr, &ln, &ld), XM_BAD_PARAM, msg);
            std::snprintf(msg, sizeof msg, "负路径: 空 leadNum 返回 XM_BAD_PARAM");
            c.Status(XmNumberTheory_PolyFactor(a, factors, 8, &count, nullptr, &ld), XM_BAD_PARAM, msg);
            std::snprintf(msg, sizeof msg, "负路径: 空 leadDen 返回 XM_BAD_PARAM");
            c.Status(XmNumberTheory_PolyFactor(a, factors, 8, &count, &ln, nullptr), XM_BAD_PARAM, msg);
            std::snprintf(msg, sizeof msg, "负路径: 负容量返回 XM_BAD_PARAM");
            c.Status(XmNumberTheory_PolyFactor(a, factors, -1, &count, &ln, &ld), XM_BAD_PARAM, msg);
            std::snprintf(msg, sizeof msg, "负路径: 容量 > 0 而缓冲为空返回 XM_BAD_PARAM");
            c.Status(XmNumberTheory_PolyFactor(a, nullptr, 8, &count, &ln, &ld), XM_BAD_PARAM, msg);
            /* 查询模式（上面）写出的 `ln` / `ld` 归本块所有 ⇒ 必须释放 */
            (void)XmBigInt_Release(ln);
            (void)XmBigInt_Release(ld);
            (void)XmNumberTheory_PolyRelease(a);
        }

        /* ── 确定性：同一输入重复分解 10 次 ⇒ 逐字节相同 ───────────────────── */
        {
            const int64_t coeffs[6] = {4, 0, 0, 0, 1, 1}; /* x^5 + x^4 + 4 */
            XmPoly a = nullptr;
            XmNumberTheory_PolyFromI64(coeffs, 6, &a);
            char first[8192] = {}; /* ⚠ 零初始化：逐字节比较会把**未初始化尾部**也比进去 ⇒ 必须清零 */
            bool allSame = true;
            for (int32_t rep = 0; rep < 10; ++rep) {
                XmPoly factors[16];
                for (int32_t i = 0; i < 16; ++i) {
                    factors[i] = nullptr;
                }
                int32_t got = -777;
                XmBigInt ln = nullptr;
                XmBigInt ld = nullptr;
                const XmStatus st = XmNumberTheory_PolyFactor(a, factors, 16, &got, &ln, &ld);
                char sig[8192] = {};
                const bool ok = (st == XM_OK) && FactorSignature(factors, got, ln, ld, sig, sizeof sig);
                if (!ok) {
                    allSame = false;
                } else if (rep == 0) {
                    std::memcpy(first, sig, sizeof sig);
                } else if (std::memcmp(first, sig, sizeof sig) != 0) {
                    allSame = false;
                }
                for (int32_t i = 0; i < 16; ++i) {
                    if (factors[i] != nullptr) {
                        (void)XmNumberTheory_PolyRelease(factors[i]);
                    }
                }
                (void)XmBigInt_Release(ln);
                (void)XmBigInt_Release(ld);
            }
            std::snprintf(msg, sizeof msg, "确定性: 同一输入重复分解 10 次的因子列表与首项系数逐字节相同");
            c.Check(allSame, msg);
            (void)XmNumberTheory_PolyRelease(a);
        }

        /* ── §3.1 回归锚（W-N6c；26 篇 A-171 的 L1 一条）：`XM_OOM` 失败路径
         *   **不得**改写任何调用方出参（22 篇 §3.1 通则；`XM_OOM` **不属** E1
         *   「写需求数」/ E2「唯一诊断出参」两处例外）。
         *   ★ 手法：注入分配器 ⇒ **逐个分配失败点扫描** ⇒ 每个失败点都必须
         *     「返回 XM_OOM 且出参逐字节保持调用方原值」。
         *   ★ 两种模式各扫一遍：① **查询模式**（`cap == 0`）——违规点是把
         *     `*count` 写在首项系数的复制**之前**；② **填充模式**——违规点是把
         *     `factors[i]` 写进调用方数组**之后**才复制首项系数（⇒ 半成品）。 */
        {
            const int64_t oomCoeffs[3] = {-1, 0, 1}; /* x^2-1 ⇒ 两个一次因子 */
            XmPoly a = nullptr;
            c.Status(XmNumberTheory_PolyFromI64(oomCoeffs, 3, &a), XM_OK,
                     "OOM 锚：构造输入 x^2-1");

            /* ① 查询模式（`cap == 0`）：`*count` / `*leadNum` / `*leadDen` 不得被改写 */
            {
                size_t total = 0u;
                {
                    OomPolicy policy{0u, 0u};
                    OomGuard guard(policy);
                    int32_t cnt = 0;
                    XmBigInt ln = nullptr;
                    XmBigInt ld = nullptr;
                    c.Status(XmNumberTheory_PolyFactor(a, nullptr, 0, &cnt, &ln, &ld), XM_OK,
                             "OOM 锚：PolyFactor 查询模式计数趟（分配器不失败）成功");
                    total = policy.allocCount;
                    (void)XmBigInt_Release(ln);
                    (void)XmBigInt_Release(ld);
                }
                c.Check(total > 0u, "OOM 锚：计数趟确实发生了分配请求（否则扫描是空转）");
                size_t hit = 0u;
                for (size_t n = 1u; n <= total; ++n) {
                    OomPolicy policy{0u, n};
                    OomGuard guard(policy);
                    int32_t cnt = 0;
                    FillOutSentinel(&cnt, sizeof cnt);
                    XmBigInt ln = nullptr;
                    XmBigInt ld = nullptr;
                    unsigned char snapCnt[sizeof(int32_t)];
                    unsigned char snapLn[sizeof(XmBigInt)];
                    unsigned char snapLd[sizeof(XmBigInt)];
                    std::memcpy(snapCnt, &cnt, sizeof snapCnt);
                    std::memcpy(snapLn, &ln, sizeof snapLn);
                    std::memcpy(snapLd, &ld, sizeof snapLd);
                    const XmStatus st = XmNumberTheory_PolyFactor(a, nullptr, 0, &cnt, &ln, &ld);
                    if (st == XM_OOM) {
                        ++hit;
                        CheckOutSameBytes(c, OutSameBytes(snapCnt, &cnt, sizeof snapCnt),
                                          "PolyFactor 查询模式的 XM_OOM 路径：*count 逐字节未被改动");
                        CheckOutSameBytes(c, OutSameBytes(snapLn, &ln, sizeof snapLn),
                                          "PolyFactor 查询模式的 XM_OOM 路径：*leadNum 逐字节未被改动");
                        CheckOutSameBytes(c, OutSameBytes(snapLd, &ld, sizeof snapLd),
                                          "PolyFactor 查询模式的 XM_OOM 路径：*leadDen 逐字节未被改动");
                    }
                    /* ★ 所有权归还在此（W-R12-RVF-NT 根因 B）：查询模式**成功**时
                     *   `*leadNum` / `*leadDen` 是**新建**的 `XmBigInt` 句柄（公共头
                     *   `PolyFactor.h` 的 `@warning` 写明）⇒ 调用方必须自行
                     *   `XmBigInt_Release` ⇒ 否则成功路径上每趟泄漏两个句柄。*/
                    if (ln != nullptr) {
                        (void)XmBigInt_Release(ln);
                    }
                    if (ld != nullptr) {
                        (void)XmBigInt_Release(ld);
                    }
                }
                c.Check(hit > 0u, "OOM 锚：PolyFactor 查询模式的扫描**真的**触发了 XM_OOM（非空转）");
            }

            /* ② 填充模式：`factors[]` / `*count` / `*leadNum` / `*leadDen` 不得被改写 */
            {
                size_t total = 0u;
                {
                    OomPolicy policy{0u, 0u};
                    OomGuard guard(policy);
                    XmPoly factors[8];
                    for (int32_t i = 0; i < 8; ++i) {
                        factors[i] = nullptr;
                    }
                    int32_t cnt = 0;
                    XmBigInt ln = nullptr;
                    XmBigInt ld = nullptr;
                    c.Status(XmNumberTheory_PolyFactor(a, factors, 8, &cnt, &ln, &ld), XM_OK,
                             "OOM 锚：PolyFactor 填充模式计数趟（分配器不失败）成功");
                    total = policy.allocCount;
                    for (int32_t i = 0; i < 8; ++i) {
                        if (factors[i] != nullptr) {
                            (void)XmNumberTheory_PolyRelease(factors[i]);
                        }
                    }
                    (void)XmBigInt_Release(ln);
                    (void)XmBigInt_Release(ld);
                }
                c.Check(total > 0u, "OOM 锚：计数趟确实发生了分配请求（否则扫描是空转）");
                size_t hit = 0u;
                for (size_t n = 1u; n <= total; ++n) {
                    OomPolicy policy{0u, n};
                    OomGuard guard(policy);
                    XmPoly factors[8];
                    for (int32_t i = 0; i < 8; ++i) {
                        factors[i] = nullptr;
                    }
                    int32_t cnt = 0;
                    FillOutSentinel(&cnt, sizeof cnt);
                    XmBigInt ln = nullptr;
                    XmBigInt ld = nullptr;
                    unsigned char snapF[sizeof factors];
                    unsigned char snapCnt[sizeof(int32_t)];
                    unsigned char snapLn[sizeof(XmBigInt)];
                    unsigned char snapLd[sizeof(XmBigInt)];
                    std::memcpy(snapF, factors, sizeof snapF);
                    std::memcpy(snapCnt, &cnt, sizeof snapCnt);
                    std::memcpy(snapLn, &ln, sizeof snapLn);
                    std::memcpy(snapLd, &ld, sizeof snapLd);
                    const XmStatus st = XmNumberTheory_PolyFactor(a, factors, 8, &cnt, &ln, &ld);
                    if (st == XM_OOM) {
                        ++hit;
                        CheckOutSameBytes(c, OutSameBytes(snapF, factors, sizeof snapF),
                                          "PolyFactor 填充模式的 XM_OOM 路径：factors[] 逐字节未被改动（无半成品）");
                        CheckOutSameBytes(c, OutSameBytes(snapCnt, &cnt, sizeof snapCnt),
                                          "PolyFactor 填充模式的 XM_OOM 路径：*count 逐字节未被改动");
                        CheckOutSameBytes(c, OutSameBytes(snapLn, &ln, sizeof snapLn),
                                          "PolyFactor 填充模式的 XM_OOM 路径：*leadNum 逐字节未被改动");
                        CheckOutSameBytes(c, OutSameBytes(snapLd, &ld, sizeof snapLd),
                                          "PolyFactor 填充模式的 XM_OOM 路径：*leadDen 逐字节未被改动");
                    }
                    /* ★ 所有权归还在此（W-R12-RVF-NT 根因 B）：填充模式**成功**时
                     *   `factors[i]` 是**新建**的因子句柄（公共头 `PolyFactor.h` 的
                     *   `@warning` 写明）⇒ 调用方必须逐个 `XmNumberTheory_PolyRelease`。
                     *   ⚠ 失败路径上 `factors[]` **不被写入**（本实现「内部工作区算完
                     *     → 最后一次性提交」）⇒ 数组里恒为 NULL ⇒ 统一释放是安全的
                     *     （修前实现曾把句柄**既交给调用方、又在失败路径上自己释放**
                     *       ⇒ 悬垂指针 ⇒ 当时只能不释放；今已不成立）。*/
                    for (int32_t i = 0; i < 8; ++i) {
                        if (factors[i] != nullptr) {
                            (void)XmNumberTheory_PolyRelease(factors[i]);
                        }
                    }
                    if (ln != nullptr) {
                        (void)XmBigInt_Release(ln);
                    }
                    if (ld != nullptr) {
                        (void)XmBigInt_Release(ld);
                    }
                }
                c.Check(hit > 0u, "OOM 锚：PolyFactor 填充模式的扫描**真的**触发了 XM_OOM（非空转）");
            }

            (void)XmNumberTheory_PolyRelease(a);
        }

        std::printf("  [实测] 因式分解: 用例=%d\n", kFactorCaseCount);
    }

    /* ── 句柄余额自检：本文件**自建**的大整数句柄必须全部释放 ──────────────────
       （普通构建即可红 ⇒ 不必等 ASan 档才发现同类缺陷） */
    std::snprintf(msg, sizeof msg, "句柄余额: 本文件自建的 BigInt 句柄全部释放（余额=%d）", BigIntLive().load());
    c.Check(BigIntLive().load() == 0, msg);

    std::printf("  [实测] 多项式: 算术用例=%d GCD用例=%d 结果式用例=%d 有理根用例=%d 平方自由用例=%d\n",
                kArithCaseCount, kGcdCaseCount, kResCaseCount, kRootCaseCount, kSqFreeCaseCount);
    return c.Report("NumberTheoryPoly");
}
