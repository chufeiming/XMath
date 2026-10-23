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
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、arith/bigint、numtheory/poly、numtheory/polyfactor
 *  导出:   XmTest_NumberTheoryPoly_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；② 失败数 > 0 ⇒ 返回码非 0；
 *          ③ 本套件不持有全局可变状态
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式套件）
 *============================================================================*/
#include "Framework/Case.h"
#include "NumberTheoryTestUtil.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/NumberTheory/Poly.h"
#include "XMath/NumberTheory/PolyFactor.h"

#include <cstdint>
#include <cstdio>

namespace {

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

/// 造一条测试用的**有理系数**多项式句柄（失败返回 false）
bool MakeRatPoly(const int64_t* nums, const int64_t* dens, int32_t count, XmPoly* out)
{
    XmBigInt bn[8];
    XmBigInt bd[8];
    for (int32_t i = 0; i < count; ++i) {
        if ((XmBigInt_FromI64(nums[i], &bn[i]) != XM_OK) ||
            (XmBigInt_FromI64(dens[i], &bd[i]) != XM_OK)) {
            for (int32_t j = 0; j < count; ++j) {
                if (bn[j] != nullptr) {
                    (void)XmBigInt_Release(bn[j]);
                }
                if (bd[j] != nullptr) {
                    (void)XmBigInt_Release(bd[j]);
                }
            }
            return false;
        }
    }
    const XmStatus st = XmNumberTheory_PolyNew(bn, bd, count, out);
    for (int32_t j = 0; j < count; ++j) {
        (void)XmBigInt_Release(bn[j]);
        (void)XmBigInt_Release(bd[j]);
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
        (void)XmBigInt_FromI64(2, &x);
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
        (void)XmBigInt_FromI64(4, &x);
        num = nullptr;
        den = nullptr;
        (void)XmNumberTheory_PolyEval(rp, x, &num, &den);
        (void)XmBigInt_ToI64(num, &nv);
        (void)XmBigInt_ToI64(den, &dv);
        std::snprintf(msg, sizeof msg, "求值: 1+x/2 在 x=4 处等于 3");
        c.Check((nv == 3) && (dv == 1), msg);

        (void)XmBigInt_Release(num);
        (void)XmBigInt_Release(den);
        (void)XmBigInt_Release(x);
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
            (void)XmBigInt_FromI64(12345, &sentinel);
            XmBigInt res = sentinel;
            std::snprintf(msg, sizeof msg, "结果式: 有理系数输入返回 DOMAIN");
            c.Status(XmNumberTheory_PolyResultant(rp, ip, &res), XM_DOMAIN, msg);
            std::snprintf(msg, sizeof msg, "结果式: 有理系数输入不写出参");
            c.Check(res == sentinel, msg);
            (void)XmBigInt_Release(sentinel);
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
            (void)XmBigInt_FromI64(999, &sentinelNum);
            (void)XmBigInt_FromI64(777, &sentinelDen);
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
            (void)XmBigInt_Release(sentinelNum);
            (void)XmBigInt_Release(sentinelDen);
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
        (void)XmBigInt_FromI64(0, &zeroNum);
        (void)XmBigInt_FromI64(1, &one);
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
        (void)XmBigInt_FromI64(4242, &sn);
        (void)XmBigInt_FromI64(2424, &sd);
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
        (void)XmBigInt_FromI64(0, &zden);
        (void)XmBigInt_FromI64(1, &bnum);
        XmPoly np2 = sentinel;
        std::snprintf(msg, sizeof msg, "负路径: 零分母构造返回 DOMAIN");
        c.Status(XmNumberTheory_PolyNew(&bnum, &zden, 1, &np2), XM_DOMAIN, msg);
        std::snprintf(msg, sizeof msg, "负路径: 零分母构造不写出参");
        c.Check(np2 == sentinel, msg);

        (void)XmBigInt_Release(zeroNum);
        (void)XmBigInt_Release(one);
        (void)XmBigInt_Release(sn);
        (void)XmBigInt_Release(sd);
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

    std::printf("  [实测] 多项式: 算术用例=%d GCD用例=%d 结果式用例=%d 有理根用例=%d 平方自由用例=%d\n",
                kArithCaseCount, kGcdCaseCount, kResCaseCount, kRootCaseCount, kSqFreeCaseCount);
    return c.Report("NumberTheoryPoly");
}
