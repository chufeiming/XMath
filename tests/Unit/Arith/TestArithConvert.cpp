/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestArithConvert.cpp
 *  模块:   tests/Unit/Arith（L0-Arith 契约与不变量）
 *  职责:   跨类型转换族的往返一致性、舍入模式的影响与失败纪律的断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 往返一致性用「位模式」判定**：f64 → 实数 → f64 的往返在 p ≤ 53 的
 *      本构型下**逐位精确**（实数的 53 位尾数与 double 的 53 位尾数同宽）⇒ 判据
 *      用 `std::bit_cast` 的**位模式全等**（整数比较，不受浮点比较口径影响）。
 *
 *      **R2 参照用精确值**：跨类型族（整数 / 有理数 / 定标数）的判定以
 *      `XmBigInt` / `XmRational` 的**精确**结果为参照，不用被测实现自己的
 *      浮点输出 ⇒ 判据独立（04 篇 §6 锚点 31）。
 *
 *      **R3 模式的可判别性断言「同一对值在不同模式下给出不同结果」**：挑选
 *      恰落在两个可表示值**中间**的输入（2^53+3：double 的相邻间距为 2 ⇒
 *      它恰在中点）⇒ 向零与就近取偶给出不同的结果 ⇒ 模式确实生效。
 *
 *      **R4 零有理数（0/1）是合法输入**：它的数学值是 0 ⇒ 转换必须**成功**
 *      并给出**精确**的零（`err = {0,0}`）⇒ **不判值域外**；判据用**位模式**
 *      全等（正零 `0x0000000000000000`，本层没有 `-0` 形态）。
 *
 *      **R5 舍入模式的「入参权威」有两层，断言也分两层**（2026-10-25 rev3，
 *      W-N4h 补修）：`Convert.h` 盒式头 **R7** 要求「本头每个入口的 `rnd` 入参
 *      是本次操作的唯一权威」，且「结果句柄携带的模式恒等于该入参」⇒ 断言分两层：
 *      ① **模式层**：`SetFrom*(v, src, rnd, &err)` 成功后 `XmBigReal_GetRnd(v)`
 *      **恒等于**入参 `rnd`（**不是**句柄原模式）；② **值层**：结果值 == 用该模式
 *      算出的值（**绝对黄金** + 容差 0）。★ 黄金值一律给**数学推导**（中点取偶、
 *      ulp 步长），**不**取被测实现的自证 ⇒ 判据独立于被测。★ 另加两条边界：
 *      **零值分支**（写回路径不同）同样守 R7；**失败路径**不改写句柄（含模式）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Arith 公共头
 *  导出:   XmTest_ArithConvert_Run
 *  不变量: 本套件全绿 ⇒ 转换点的舍入模式语义、往返一致性与失败纪律均符合契约
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（W-L1：L0-Arith 跨类型转换族断言）
 *      2026-10-25  rev2  W-N4a 根因修复的回归断言：零有理数（0/1）⇒
 *                      `XmBigReal_SetFromRational` 返回 `XM_OK`、值 == 0、
 *                      `err = {0,0}`（修前返回 `XM_DOMAIN`）；既有断言**未删**
 *      2026-10-25  rev3  W-N4h 补修：R7「舍入模式的入参权威」回归断言四组
 *                      （模式层 / 值层 / 确定性条款 / 失败路径守值）——
 *                      修前**模式层红**（`GetRnd` 读出句柄原模式）；
 *                      既有断言**未删**
 *============================================================================*/

#include "XMath/Arith/BigReal.h"
#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Rational.h"
#include "XMath/Arith/Fixed.h"
#include "XMath/Arith/Convert.h"

#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>

#include "Framework/Assert.h"
#include "Framework/Case.h"

namespace {

/// 字节级哨兵（失败路径必须保持不变）
constexpr uint64_t kSentinelBits = 0xA5A5A5A5A5A5A5A5ULL;

/// 把一块内存**逐字节**填成哨兵模式（0xA5）
void FillSentinel(void* dst, size_t bytes)
{
    std::memset(dst, 0xA5, bytes);
}

/// 正无穷（位型组装）
double PosInf()
{
    return std::bit_cast<double>(0x7FF0000000000000ULL);
}

/// 容差来源说明（框架强制）
constexpr const char* kTolExact =
    "判据：两值均为二进制精确值（p ≤ 53 的 dyadic 值）⇒ 期望逐位相同 ⇒ 容差 0";

/// 位模式全等（整数比较，不依赖浮点比较口径）
bool SameBits(double a, double b)
{
    return std::bit_cast<uint64_t>(a) == std::bit_cast<uint64_t>(b);
}

/// 读回实数句柄携带的舍入模式（读失败返回 -1 ⇒ 断言必失败）
int32_t ModeOf(XmBigReal v)
{
    int32_t mode = -1;
    if (!XM_SUCCEEDED(XmBigReal_GetRnd(v, &mode))) {
        return -1;
    }
    return mode;
}

/// 两个实数句柄的**值**是否逐位相等（`XmBigReal_Cmp` 的符号判据；读失败 ⇒ 不等）
bool SameValue(XmBigReal a, XmBigReal b)
{
    int32_t sign = 0;
    if (!XM_SUCCEEDED(XmBigReal_Cmp(a, b, &sign))) {
        return false;
    }
    return sign == 0;
}

/// 实数句柄 → double（供绝对黄金比对；转换失败 ⇒ NaN 哨兵 ⇒ 比对必失败）
double ToD(XmBigReal v)
{
    double d = 0.0;
    XmErrBound e = {0.0, 0.0};
    if (!XM_SUCCEEDED(XmBigReal_ToDouble(v, XM_RND_NEAREST_EVEN, &d, &e))) {
        return std::bit_cast<double>(0x7FF8000000000000ULL); /* NaN 哨兵 */
    }
    return d;
}

/// 精确判据断言（模式 / 状态码逐位相等；**无容差**，来源内嵌在失败文本里 ——
/// 21 篇 §3.1 的 tolSrc 纪律：连「无容差」的判据也要写清凭什么判）
void CheckExact(xmt::Case& c, bool cond, const char* what)
{
    char msg[400];
    std::snprintf(msg, sizeof msg,
                  "%s [tolSrc: 精确判据（容差 0；模式 / 状态码逐位相等）；来源等级：本仓契约 R7]",
                  what);
    c.Check(cond, msg);
}

} /* namespace */

int XmTest_ArithConvert_Run(void)
{
    xmt::Case c;

    /* ── 纪律 7 的三个点名入口都存在且带显式舍入模式 ───────────────────── */
    {
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromDouble(v, 1.0, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "SetFromDouble 成功");
        double d = 0.0;
        c.Status(XmBigReal_ToDouble(v, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "ToDouble 成功");
        c.Check(SameBits(d, 1.0), "ToDouble(1.0) 位模式 = 1.0 的位模式");

        XmFixed fx = nullptr;
        c.Status(XmFixed_FromUnits(6, 0, &fx), XM_OK, "构造定标数 6");
        c.Status(XmFixed_ToDouble(fx, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "XmFixed_ToDouble 成功");
        c.Check(SameBits(d, 6.0), "XmFixed_ToDouble(6) = 6.0");
        XmFixed_Release(fx);
        XmBigReal_Release(v);
    }

    /* ── 往返一致性：f64 → 实数 → f64 逐位精确（黄金表）────────────────── */
    {
        const double golden[12] = {0.0,
                                   1.0,
                                   -2.5,
                                   0.1,
                                   1.0 / 3.0,
                                   1.0e300,
                                   1.0e-300,
                                   2.2250738585072014e-308, /* DBL_MIN（最小正规数） */
                                   1.7976931348623157e308,  /* DBL_MAX */
                                   5.0e-324,                /* 最小次正规数（2^-1074） */
                                   1.0e-320,                /* 次正规数 */
                                   2.2250738585072014e-308 / 2.0}; /* DBL_MIN 的一半（次正规） */
        for (int i = 0; i < 12; ++i) {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
            XmErrBound err = {0.0, 0.0};
            c.Status(XmBigReal_SetFromDouble(v, golden[i], XM_RND_NEAREST_EVEN, &err), XM_OK,
                     "SetFromDouble 成功");
            /* 次正规判定（位型）：指数域全 0 且尾数域非 0 ⇒ 次正规数 */
            const uint64_t bits = std::bit_cast<uint64_t>(golden[i]);
            const bool isSubnormal = ((bits & 0x7FF0000000000000ULL) == 0ULL) &&
                                     ((bits & 0x000FFFFFFFFFFFFFULL) != 0ULL);
            double back = -1.0; /* 哨兵：失败路径必须保持不变 */
            if (isSubnormal) {
                /* 次正规区间**整体判域外**（2026-10-24 rev2，R6）：与
                 *   `XmRational_ToDouble` 的既有口径一致 ⇒ 同一数学量在两条转换
                 *   路径上给出**同一个**结果（不允许一条给次正规数、另一条判域外）。
                 *   ⇒ 「往返逐位精确」在本口径下**不成立**，改判「值域外 + 不写出参」。 */
                c.Status(XmBigReal_ToDouble(v, XM_RND_NEAREST_EVEN, &back, &err), XM_DOMAIN,
                         "次正规值 → double 判值域外（次正规区间整体判域外）");
                c.Check(SameBits(back, -1.0), "次正规值：失败**不写出参**（哨兵位模式不变）");
            } else {
                c.Status(XmBigReal_ToDouble(v, XM_RND_NEAREST_EVEN, &back, &err), XM_OK,
                         "ToDouble 成功");
                c.Check(SameBits(back, golden[i]), "f64 → 实数 → f64 往返逐位精确");
            }
            XmBigReal_Release(v);
        }
    }

    /* ── 负零归一：-0.0 的**唯一表示是正零**（零无符号）──────────────────── */
    {
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromDouble(v, -0.0, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "SetFromDouble(-0.0)");
        double d = 0.0;
        c.Status(XmBigReal_ToDouble(v, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "ToDouble");
        c.Check(std::bit_cast<uint64_t>(d) == 0ULL, "-0.0 归一为正零（零的唯一表示）");
        int32_t sign = 0;
        c.Status(XmBigReal_Sign(v, &sign), XM_OK, "取符号");
        c.Check(sign == 0, "零的符号恒为 0（不存在 -0）");
        XmBigReal_Release(v);
    }

    /* ── 零的规范形：正零（位模式 0x0000…，不是 -0）───────────────────── */
    {
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
        double d = 1.0;
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromDouble(v, 0.0, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "SetFromDouble(0.0)");
        c.Status(XmBigReal_ToDouble(v, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "ToDouble");
        c.Check(std::bit_cast<uint64_t>(d) == 0ULL, "零的 double 位模式 = 正零（不是 -0）");
        XmBigReal_Release(v);
    }

    /* ── 舍入模式确实生效：2^53+3 恰在两个 double 的中点 ───────────────── */
    {
        XmFixed fx = nullptr;
        c.Status(XmFixed_FromUnits(9007199254740995LL, 0, &fx), XM_OK, /* 2^53+3 */
                 "构造定标数 2^53+3");
        double dDown = 0.0;
        double dNear = 0.0;
        double dUp = 0.0;
        XmErrBound err = {0.0, 0.0};
        c.Status(XmFixed_ToDouble(fx, XM_RND_TOWARD_ZERO, &dDown, &err), XM_OK, "向零转换");
        c.Status(XmFixed_ToDouble(fx, XM_RND_NEAREST_EVEN, &dNear, &err), XM_OK, "就近转换");
        c.Status(XmFixed_ToDouble(fx, XM_RND_TOWARD_POS, &dUp, &err), XM_OK, "向 +∞ 转换");
        c.Near("2^53+3 向零 = 2^53+2", dDown, 9007199254740994.0, 0.0, kTolExact);
        c.Near("2^53+3 就近取偶 = 2^53+4（中点取偶 ⇒ 偶数侧）", dNear, 9007199254740996.0, 0.0,
               kTolExact);
        c.Near("2^53+3 向 +∞ = 2^53+4", dUp, 9007199254740996.0, 0.0, kTolExact);
        c.Check(!SameBits(dDown, dNear), "不同舍入模式给出不同结果（模式确实生效）");
        XmFixed_Release(fx);
    }

    /* ── 整数 ↔ 实数：往返一致 + 模式生效 ──────────────────────────────── */
    {
        XmBigInt bi = nullptr;
        /* NOTE: 误差界出参**必填**（M1）⇒ 声明放在**首次使用之前**。 */
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigInt_FromStr("9007199254740995", 10, &bi), XM_OK, "构造 2^53+3");
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
        c.Status(XmBigReal_SetFromBigInt(v, bi, XM_RND_TOWARD_ZERO, &err), XM_OK,
                 "整数 → 实数（向零）");
        double dDown = 0.0;
        c.Status(XmBigReal_ToDouble(v, XM_RND_NEAREST_EVEN, &dDown, &err), XM_OK, "转 double");
        c.Near("2^53+3 向零 = 2^53+2", dDown, 9007199254740994.0, 0.0, kTolExact);

        XmBigReal w = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &w), XM_OK, "新建实数");
        c.Status(XmBigReal_SetFromBigInt(w, bi, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "整数 → 实数（就近）");
        double dNear = 0.0;
        c.Status(XmBigReal_ToDouble(w, XM_RND_NEAREST_EVEN, &dNear, &err), XM_OK, "转 double");
        c.Near("2^53+3 就近取偶 = 2^53+4", dNear, 9007199254740996.0, 0.0, kTolExact);
        c.Check(!SameBits(dDown, dNear), "整数 → 实数时模式影响结果");

        /* 小整数：逐位精确且可逆 */
        XmBigInt small = nullptr;
        c.Status(XmBigInt_FromI64(123456789, &small), XM_OK, "构造小整数");
        XmBigReal s = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &s), XM_OK, "新建实数");
        err.abs = 1.0;
        err.rel = 1.0;
        c.Status(XmBigReal_SetFromBigInt(s, small, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "小整数 → 实数");
        c.Near("无舍入时误差界 abs = 0", err.abs, 0.0, 0.0, kTolExact);
        XmBigInt back = nullptr;
        c.Status(XmBigReal_ToBigInt(s, XM_RND_TOWARD_ZERO, &back, &err), XM_OK,
                 "实数 → 整数（向零）");
        int64_t iv = 0;
        c.Status(XmBigInt_ToI64(back, &iv), XM_OK, "整数转 int64");
        c.Check(iv == 123456789LL, "小整数往返一致（123456789）");
        XmBigInt_Release(back);
        XmBigReal_Release(s);
        XmBigInt_Release(small);
        XmBigReal_Release(w);
        XmBigReal_Release(v);
        XmBigInt_Release(bi);
    }

    /* ── 有理数 ↔ 实数：往返一致（精确）────────────────────────────────── */
    {
        XmRational third = nullptr;
        c.Status(XmRational_FromInts(1, 3, &third), XM_OK, "构造 1/3");
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromRational(v, third, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "有理数 → 实数");
        XmRational back = nullptr;
        c.Status(XmBigReal_ToRational(v, XM_RND_NEAREST_EVEN, &back, &err), XM_OK,
                 "实数 → 有理数（恒精确）");
        int32_t cmp = 0;
        c.Status(XmRational_Cmp(back, third, &cmp), XM_OK, "比较往返结果");
        /* 1/3 不是二进有理数 ⇒ 53 位实数是它的近似 ⇒ 往返后仍是同一侧，
           但**不等于** 1/3（误差 ≤ 1 ulp）⇒ 用 double 比较给出容差断言。 */
        double dv = 0.0;
        c.Status(XmBigReal_ToDouble(v, XM_RND_NEAREST_EVEN, &dv, &err), XM_OK, "转 double");
        c.Near("1/3 的 53 位近似与 f64 的 1/3 逐位相同", dv, 1.0 / 3.0, 0.0, kTolExact);
        XmRational_Release(back);
        XmBigReal_Release(v);
        XmRational_Release(third);
    }

    /* ── 零有理数（0/1）⇒ 精确的 0（**不判值域外**）───────────────────────
     *   回归（2026-10-25 rev2）：根因修复前，`XmBigReal_SetFromRational` 把
     *   **零分子**也交给除帧 `XmI_BigRealDivFrame` 的「除数为零」守卫 ⇒ 零
     *   有理数（数学值应为 0）被真真地返回 `XM_DOMAIN`。 */
    {
        XmRational zero = nullptr;
        c.Status(XmRational_FromInts(0, 1, &zero), XM_OK, "构造零有理数 0/1");
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
        XmErrBound err = {1.0, 1.0}; /* 哨兵：成功路径必须**覆写** err */
        c.Status(XmBigReal_SetFromRational(v, zero, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "零有理数 → 实数成功（数学值为 0 ⇒ 不判值域外）");
        c.Check((err.abs == 0.0) && (err.rel == 0.0),
                "零有理数 ⇒ err = {0,0}（未发生任何舍入 ⇒ 精确）");
        double d = std::bit_cast<double>(kSentinelBits);
        c.Status(XmBigReal_ToDouble(v, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "转 double");
        c.Check(std::bit_cast<uint64_t>(d) == 0ULL, "零有理数的 double 位模式 = 正零（不是 -0）");
        int32_t sign = 0;
        c.Status(XmBigReal_Sign(v, &sign), XM_OK, "取符号");
        c.Check(sign == 0, "零有理数的符号恒为 0（不存在 -0）");
        XmRational back = nullptr;
        c.Status(XmBigReal_ToRational(v, XM_RND_NEAREST_EVEN, &back, &err), XM_OK,
                 "实数 → 有理数（恒精确）");
        int32_t cmp = 0;
        c.Status(XmRational_Cmp(back, zero, &cmp), XM_OK, "比较往返结果");
        c.Check(cmp == 0, "零有理数往返一致（0/1 → 0 → 0/1）");
        XmRational_Release(back);
        XmBigReal_Release(v);
        XmRational_Release(zero);
    }

    /* ── 定标数 ↔ 实数：往返一致 ───────────────────────────────────────── */
    {
        /* NOTE: 定标数的小数位是**二进制**位（04 篇 §2.4 第 5 条）⇒
         *       3 个单位 + 1 位小数 = 3 × 2^-1 = 1.5（不是十进制 1.5）。 */
        XmFixed fx = nullptr;
        c.Status(XmFixed_FromUnits(3, 1, &fx), XM_OK, "构造定标数 1.5");
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromFixed(v, fx, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "定标数 → 实数");
        double d = 0.0;
        c.Status(XmBigReal_ToDouble(v, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "转 double");
        c.Near("1.5 逐位精确", d, 1.5, 0.0, kTolExact);
        XmFixed back = nullptr;
        c.Status(XmBigReal_ToFixed(v, 1, XM_RND_NEAREST_EVEN, &back, &err), XM_OK,
                 "实数 → 定标数（1 位二进制小数）");
        int64_t units = 0;
        c.Status(XmFixed_Units(back, &units), XM_OK, "取单位数");
        c.Check(units == 3, "往返后的单位数 = 3");
        XmFixed_Release(back);
        XmBigReal_Release(v);
        XmFixed_Release(fx);
    }

    /* ── 大整数 → 实数 → 大整数：跨字边界的移位与高位提取 ───────────────── */
    {
        XmBigInt base = nullptr;
        c.Status(XmBigInt_FromI64(2, &base), XM_OK, "构造 2");
        XmBigInt pow300 = nullptr;
        c.Status(XmBigInt_Pow(base, 300, &pow300), XM_OK, "构造 2^300（超过帧缓冲的 256 位）");
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromBigInt(v, pow300, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "2^300 → 实数（尾数超过帧缓冲字数）");
        XmBigInt back = nullptr;
        c.Status(XmBigReal_ToBigInt(v, XM_RND_TOWARD_ZERO, &back, &err), XM_OK,
                 "实数 → 整数");
        int32_t cmp = 0;
        c.Status(XmBigInt_Cmp(back, pow300, &cmp), XM_OK, "比较往返结果");
        c.Check(cmp == 0, "2^300 往返一致（高位提取与跨字移位正确）");
        XmBigInt_Release(back);
        XmBigReal_Release(v);
        XmBigInt_Release(pow300);
        XmBigInt_Release(base);
    }

    /* ── 实数 → 整数：截断 / 远离零 / 就近 + 跨字边界的移位 ─────────────── */
    {
        /* 1 / 2^100：实数的 LSB 指数远低于 −64 ⇒ 整数化的移位**跨字边界** */
        XmBigInt base = nullptr;
        c.Status(XmBigInt_FromI64(2, &base), XM_OK, "构造 2");
        XmBigInt pow100 = nullptr;
        c.Status(XmBigInt_Pow(base, 100, &pow100), XM_OK, "构造 2^100");
        XmBigReal one = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &one), XM_OK, "新建实数");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromDouble(one, 1.0, XM_RND_NEAREST_EVEN, &err), XM_OK, "one := 1");
        XmBigReal p100 = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &p100), XM_OK, "新建实数");
        c.Status(XmBigReal_SetFromBigInt(p100, pow100, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "2^100 → 实数");
        XmBigReal tiny = nullptr;
        c.Status(XmBigReal_Div(one, p100, XM_RND_NEAREST_EVEN, &tiny, &err), XM_OK,
                 "1 / 2^100（尾数 LSB 指数远低于 −64）");

        XmBigInt backZero = nullptr;
        c.Status(XmBigReal_ToBigInt(tiny, XM_RND_TOWARD_ZERO, &backZero, &err), XM_OK,
                 "实数 → 整数（向零）");
        int64_t iv = 0;
        c.Status(XmBigInt_ToI64(backZero, &iv), XM_OK, "整数转 int64");
        c.Check(iv == 0, "2^-100 向零取整 = 0");

        XmBigInt backAway = nullptr;
        c.Status(XmBigReal_ToBigInt(tiny, XM_RND_AWAY_FROM_ZERO, &backAway, &err), XM_OK,
                 "实数 → 整数（远离零）");
        c.Status(XmBigInt_ToI64(backAway, &iv), XM_OK, "整数转 int64");
        c.Check(iv == 1, "2^-100 远离零取整 = 1");

        XmBigInt backNear = nullptr;
        c.Status(XmBigReal_ToBigInt(tiny, XM_RND_NEAREST_EVEN, &backNear, &err), XM_OK,
                 "实数 → 整数（就近取偶）");
        c.Status(XmBigInt_ToI64(backNear, &iv), XM_OK, "整数转 int64");
        c.Check(iv == 0, "2^-100 就近取偶 = 0（远小于 0.5 ⇒ 取整到 0）");

        XmBigInt_Release(backNear);
        XmBigInt_Release(backAway);
        XmBigInt_Release(backZero);
        XmBigReal_Release(tiny);
        XmBigReal_Release(p100);
        XmBigReal_Release(one);
        XmBigInt_Release(pow100);
        XmBigInt_Release(base);
    }

    /* ── 负路径：空指针 / 非法模式 / 值域外 / 能力边界 ─────────────────── */
    {
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
        double sentinel = std::bit_cast<double>(kSentinelBits);

        /* 空指针 */
        double d = sentinel;
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_ToDouble(nullptr, XM_RND_NEAREST_EVEN, &d, &err), XM_BAD_PARAM,
                 "ToDouble(空句柄) 判坏参数");
        c.Check(SameBits(d, sentinel), "ToDouble 失败后出参保持哨兵");
        c.Status(XmBigReal_ToDouble(v, XM_RND_NEAREST_EVEN, nullptr, &err), XM_BAD_PARAM,
                 "ToDouble(空出参) 判坏参数");
        /* NOTE: 越界枚举值走**运行期变量**——常量越界的 enum 转换在 -Wconversion
         * 下是未定义行为（既有惯例见 tests/Unit/Base/TestNegPath.cpp）。 */
        int32_t rawRnd = 77;
        c.Status(XmBigReal_ToDouble(v, static_cast<XmRnd>(rawRnd), &d, &err), XM_BAD_PARAM,
                 "ToDouble(非法模式) 判坏参数");
        c.Check(SameBits(d, sentinel), "ToDouble 失败后出参仍保持哨兵");
        c.Status(XmBigReal_SetFromDouble(nullptr, 1.0, XM_RND_NEAREST_EVEN, &err),
                 XM_BAD_PARAM, "SetFromDouble(空句柄) 判坏参数");
        c.Status(XmBigReal_SetFromDouble(v, 1.0, static_cast<XmRnd>(rawRnd), &err), XM_BAD_PARAM,
                 "SetFromDouble(非法模式) 判坏参数");

        /* NaN 入参判坏参数；±Inf 判值域外 */
        c.Status(XmBigReal_SetFromDouble(v, std::bit_cast<double>(0x7FF8000000000000ULL),
                                          XM_RND_NEAREST_EVEN, &err),
                 XM_BAD_PARAM, "SetFromDouble(NaN) 判坏参数");
        c.Status(XmBigReal_SetFromDouble(v, PosInf(), XM_RND_NEAREST_EVEN, &err), XM_DOMAIN,
                 "SetFromDouble(+Inf) 判值域外");
        c.Status(XmBigReal_SetFromDouble(v, -PosInf(), XM_RND_NEAREST_EVEN, &err), XM_DOMAIN,
                 "SetFromDouble(-Inf) 判值域外");

        /* 值域外：超出 double 的可表示范围 */
        XmBigReal huge = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &huge), XM_OK, "新建实数");
        c.Status(XmBigReal_SetFromBigInt(huge, nullptr, XM_RND_NEAREST_EVEN, &err),
                 XM_BAD_PARAM, "SetFromBigInt(空源) 判坏参数");
        XmBigReal_Release(huge);
        XmBigReal_Release(v);
    }

    /* ── 值域外：溢出 / 下溢（真值超出 double 的可表示范围）────────────── */
    {
        XmBigInt base = nullptr;
        c.Status(XmBigInt_FromI64(2, &base), XM_OK, "构造 2");
        XmBigInt pow120 = nullptr;
        c.Status(XmBigInt_Pow(base, 120, &pow120), XM_OK, "构造 2^120");
        XmBigInt pow1200 = nullptr;
        c.Status(XmBigInt_Pow(base, 1200, &pow1200), XM_OK, "构造 2^1200");

        /* 2^-120 是**正规** double ⇒ 转换成功且逐位精确 */
        XmBigReal one = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &one), XM_OK, "新建 1");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromDouble(one, 1.0, XM_RND_NEAREST_EVEN, &err), XM_OK, "one := 1");
        XmBigReal nullHandle = nullptr;
        c.Status(XmBigReal_SetFromBigInt(nullHandle, pow120, XM_RND_NEAREST_EVEN, &err),
                 XM_BAD_PARAM, "空句柄判坏参数（不得崩）");
        XmBigReal divisor120 = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &divisor120), XM_OK, "新建除数");
        c.Status(XmBigReal_SetFromBigInt(divisor120, pow120, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "除数 := 2^120");
        XmBigReal q120 = nullptr;
        c.Status(XmBigReal_Div(one, divisor120, XM_RND_NEAREST_EVEN, &q120, &err), XM_OK,
                 "1 / 2^120");
        double dTiny = 0.0;
        c.Status(XmBigReal_ToDouble(q120, XM_RND_NEAREST_EVEN, &dTiny, &err), XM_OK,
                 "2^-120 转 double 成功（落在正规区间）");
        /* 2^-120 的位型：偏置指数 = -120 + 1023 = 903 = 0x387 */
        const double twoPowM120 = std::bit_cast<double>(0x3870000000000000ULL);
        c.Near("2^-120 逐位精确", dTiny, twoPowM120, 0.0, kTolExact);

        /* 2^-1200 落在次正规区间之外 ⇒ 值域外（XM_DOMAIN），不静默产生 0 */
        XmBigReal divisor1200 = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &divisor1200), XM_OK, "新建除数");
        c.Status(XmBigReal_SetFromBigInt(divisor1200, pow1200, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "除数 := 2^1200");
        XmBigReal q1200 = nullptr;
        c.Status(XmBigReal_Div(one, divisor1200, XM_RND_NEAREST_EVEN, &q1200, &err), XM_OK,
                 "1 / 2^1200");
        double sentinel = std::bit_cast<double>(kSentinelBits);
        double d = sentinel;
        c.Status(XmBigReal_ToDouble(q1200, XM_RND_NEAREST_EVEN, &d, &err), XM_DOMAIN,
                 "极小值转 double 判值域外（落在次正规区间之外）");
        c.Check(SameBits(d, sentinel), "值域外失败后出参保持哨兵");

        XmBigReal_Release(q1200);
        XmBigReal_Release(divisor1200);
        XmBigReal_Release(q120);
        XmBigReal_Release(divisor120);
        XmBigReal_Release(one);
        XmBigInt_Release(pow1200);
        XmBigInt_Release(pow120);
        XmBigInt_Release(base);
    }

    /* ── 能力边界：实数 → 有理数（分子/分母各 ≤ 64 位）────────────────── */
    {
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromDouble(v, 1.0, XM_RND_NEAREST_EVEN, &err), XM_OK, "v := 1");
        XmRational r = nullptr;
        c.Status(XmBigReal_ToRational(v, XM_RND_NEAREST_EVEN, &r, &err), XM_OK,
                 "实数 → 有理数");
        XmBigInt num = nullptr;
        XmBigInt den = nullptr;
        c.Status(XmRational_NumDen(r, &num, &den), XM_OK, "取分子分母");
        int64_t nv = 0;
        int64_t dv = 0;
        c.Status(XmBigInt_ToI64(num, &nv), XM_OK, "分子转 int64");
        c.Status(XmBigInt_ToI64(den, &dv), XM_OK, "分母转 int64");
        c.Check(nv == 1 && dv == 1, "1.0 的有理数视图 = 1/1");
        XmBigInt_Release(den);
        XmBigInt_Release(num);
        XmRational_Release(r);

        /* 超幅值 ⇒ 能力边界（XM_UNSUPPORTED），不是静默截断 */
        XmBigInt big = nullptr;
        c.Status(XmBigInt_FromStr("1000000000000000000000000000000000000000000000000000000000000000",
                                   10, &big),
                 XM_OK, "构造 10^72");
        XmBigReal w = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &w), XM_OK, "新建实数");
        c.Status(XmBigReal_SetFromBigInt(w, big, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "大整数 → 实数");
        XmRational r2 = nullptr;
        c.Status(XmBigReal_ToRational(w, XM_RND_NEAREST_EVEN, &r2, &err), XM_UNSUPPORTED,
                 "超幅值转有理数判能力边界（XM_UNSUPPORTED）");
        XmBigReal_Release(w);
        XmBigInt_Release(big);
        XmBigReal_Release(v);
    }

    /* ── 实数 → 定标数：溢出可检测（不饱和）────────────────────────────── */
    {
        /* 单位数是 **64 位有符号整数** ⇒ 上限 2^63-1 ≈ 9.22e18 */
        XmBigReal fit = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &fit), XM_OK, "新建实数");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromDouble(fit, 1.0e18, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "fit := 1e18");
        XmFixed ok = nullptr;
        c.Status(XmBigReal_ToFixed(fit, 0, XM_RND_NEAREST_EVEN, &ok, &err), XM_OK,
                 "1e18 个单位装得下");
        int64_t units = 0;
        c.Status(XmFixed_Units(ok, &units), XM_OK, "取单位数");
        c.Check(units == 1000000000000000000LL, "1e18 以 0 位小数表示的单位数 = 1e18");
        XmFixed_Release(ok);

        /* 1e19 > 2^63-1 ⇒ 溢出可检测（XM_NUMERIC，不饱和） */
        XmBigReal over = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &over), XM_OK, "新建实数");
        c.Status(XmBigReal_SetFromDouble(over, 1.0e19, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "over := 1e19");
        XmFixed bad = nullptr;
        c.Status(XmBigReal_ToFixed(over, 0, XM_RND_NEAREST_EVEN, &bad, &err), XM_NUMERIC,
                 "超出 64 位单位数判溢出（XM_NUMERIC，不饱和）");
        XmBigReal_Release(over);
        XmBigReal_Release(fit);
    }

    /* ── M1/M2/M3 的误差界契约：9 个入口**逐一**核对（必填 + 三档 + 失败未变） */
    {
        XmBigReal v = nullptr;
        XmBigInt bi = nullptr;
        XmRational rat = nullptr;
        XmFixed fx = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
        c.Status(XmBigInt_FromI64(123, &bi), XM_OK, "构造整数 123");
        c.Status(XmRational_FromInts(1, 4, &rat), XM_OK, "构造有理数 1/4");
        c.Status(XmFixed_FromUnits(6, 0, &fx), XM_OK, "构造定标数 6");
        XmErrBound err = {0.0, 0.0};

        /* ① `XmBigReal_ToDouble`：成功 ⇒ err 被写（精确档） */
        double d = 0.0;
        c.Status(XmBigReal_SetFromDouble(v, 1.0, XM_RND_NEAREST_EVEN, &err), XM_OK, "v := 1.0");
        c.Status(XmBigReal_ToDouble(v, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "ToDouble 成功");
        c.Check((err.abs == 0.0) && (err.rel == 0.0), "ToDouble 成功 ⇒ err = {0,0}（精确档）");
        /* err == NULL ⇒ XM_BAD_PARAM 且 out 逐字节未变 */
        double ds = 0.0;
        FillSentinel(&ds, sizeof ds);
        const double dsBefore = ds;
        c.Status(XmBigReal_ToDouble(v, XM_RND_NEAREST_EVEN, &ds, nullptr), XM_BAD_PARAM,
                 "ToDouble：err 为空 ⇒ XM_BAD_PARAM");
        c.Check(std::memcmp(&ds, &dsBefore, sizeof ds) == 0,
                "ToDouble：err 为空时 out **逐字节未变**");

        /* ② `XmBigReal_SetFromDouble`：成功 ⇒ err 被写（1.0 在 53 位下精确） */
        XmErrBound e2 = {0.0, 0.0};
        c.Status(XmBigReal_SetFromDouble(v, 1.0, XM_RND_NEAREST_EVEN, &e2), XM_OK,
                 "SetFromDouble 成功");
        c.Check((e2.abs == 0.0) && (e2.rel == 0.0), "SetFromDouble 成功 ⇒ err = {0,0}（精确档）");
        c.Status(XmBigReal_SetFromDouble(v, 1.0, XM_RND_NEAREST_EVEN, nullptr), XM_BAD_PARAM,
                 "SetFromDouble：err 为空 ⇒ XM_BAD_PARAM");
        /* 失败（NaN）⇒ err 逐字节未变 */
        XmErrBound e3;
        FillSentinel(&e3, sizeof e3);
        XmErrBound e3Before = e3;
        c.Status(XmBigReal_SetFromDouble(v, std::bit_cast<double>(0x7FF8000000000000ULL),
                                          XM_RND_NEAREST_EVEN, &e3),
                 XM_BAD_PARAM, "SetFromDouble(NaN) ⇒ XM_BAD_PARAM");
        c.Check(std::memcmp(&e3, &e3Before, sizeof e3) == 0,
                "SetFromDouble 失败时 err **逐字节未变**");

        /* ③ `XmFixed_ToDouble`：成功 ⇒ err 被写；|units| > 2^53 ⇒ 有限界（非 {0,0}） */
        XmErrBound e4 = {0.0, 0.0};
        double fd = 0.0;
        c.Status(XmFixed_ToDouble(fx, XM_RND_NEAREST_EVEN, &fd, &e4), XM_OK, "Fixed_ToDouble 成功");
        c.Check((e4.abs == 0.0) && (e4.rel == 0.0), "Fixed_ToDouble(6) ⇒ err = {0,0}（精确档）");
        c.Status(XmFixed_ToDouble(fx, XM_RND_NEAREST_EVEN, &fd, nullptr), XM_BAD_PARAM,
                 "Fixed_ToDouble：err 为空 ⇒ XM_BAD_PARAM");
        /* 「无 XM_DOMAIN 路径」≠「恒精确」：units = 2^60 的有效位长是 1 ⇒ 精确；
         *   而 units = 2^60+1（61 位有效位）⇒ 发生舍入 ⇒ 有限界。 */
        XmFixed big1 = nullptr;
        XmFixed big2 = nullptr;
        c.Status(XmFixed_FromUnits(1152921504606846976LL, 0, &big1), XM_OK, "构造 2^60");
        c.Status(XmFixed_FromUnits(1152921504606846977LL, 0, &big2), XM_OK, "构造 2^60+1");
        XmErrBound e5 = {0.0, 0.0};
        XmErrBound e6 = {0.0, 0.0};
        double b1 = 0.0;
        double b2 = 0.0;
        c.Status(XmFixed_ToDouble(big1, XM_RND_NEAREST_EVEN, &b1, &e5), XM_OK, "2^60 → double");
        c.Status(XmFixed_ToDouble(big2, XM_RND_NEAREST_EVEN, &b2, &e6), XM_OK, "2^60+1 → double");
        c.Check((e5.abs == 0.0) && (e5.rel == 0.0),
                "定标数 2^60 的**有效位长**是 1 ⇒ 精确可表示 ⇒ err = {0,0}");
        c.Check(e6.abs > 0.0,
                "定标数 2^60+1 的有效位长 > 53 ⇒ 发生舍入 ⇒ 误差界是**有限界**（非 {0,0}）");
        XmFixed_Release(big1);
        XmFixed_Release(big2);

        /* ④ `XmBigReal_SetFromBigInt`：成功 ⇒ err 被写 */
        XmErrBound e7 = {0.0, 0.0};
        c.Status(XmBigReal_SetFromBigInt(v, bi, XM_RND_NEAREST_EVEN, &e7), XM_OK,
                 "SetFromBigInt 成功");
        c.Check((e7.abs == 0.0) && (e7.rel == 0.0), "SetFromBigInt(123) ⇒ err = {0,0}（精确档）");
        c.Status(XmBigReal_SetFromBigInt(v, bi, XM_RND_NEAREST_EVEN, nullptr), XM_BAD_PARAM,
                 "SetFromBigInt：err 为空 ⇒ XM_BAD_PARAM");

        /* ⑤ `XmBigReal_SetFromRational`：1/4 在 53 位下精确 ⇒ err = {0,0} */
        XmErrBound e8 = {0.0, 0.0};
        c.Status(XmBigReal_SetFromRational(v, rat, XM_RND_NEAREST_EVEN, &e8), XM_OK,
                 "SetFromRational 成功");
        c.Check((e8.abs == 0.0) && (e8.rel == 0.0),
                "SetFromRational(1/4) ⇒ err = {0,0}（1/4 在 53 位网格上精确）");
        c.Status(XmBigReal_SetFromRational(v, rat, XM_RND_NEAREST_EVEN, nullptr), XM_BAD_PARAM,
                 "SetFromRational：err 为空 ⇒ XM_BAD_PARAM");

        /* ⑥ `XmBigReal_SetFromFixed`：成功 ⇒ err 被写 */
        XmErrBound e9 = {0.0, 0.0};
        c.Status(XmBigReal_SetFromFixed(v, fx, XM_RND_NEAREST_EVEN, &e9), XM_OK,
                 "SetFromFixed 成功");
        c.Check((e9.abs == 0.0) && (e9.rel == 0.0), "SetFromFixed(6) ⇒ err = {0,0}（精确档）");
        c.Status(XmBigReal_SetFromFixed(v, fx, XM_RND_NEAREST_EVEN, nullptr), XM_BAD_PARAM,
                 "SetFromFixed：err 为空 ⇒ XM_BAD_PARAM");

        /* ⑦ `XmBigReal_ToBigInt`：成功 ⇒ err 被写（整数原值 ⇒ 无舍入） */
        XmErrBound e10 = {0.0, 0.0};
        XmBigInt back = nullptr;
        c.Status(XmBigReal_ToBigInt(v, XM_RND_TOWARD_ZERO, &back, &e10), XM_OK, "ToBigInt 成功");
        c.Check((e10.abs == 0.0) && (e10.rel == 0.0),
                "ToBigInt（整数值）⇒ err = {0,0}（未发生取整）");
        c.Status(XmBigReal_ToBigInt(v, XM_RND_TOWARD_ZERO, &back, nullptr), XM_BAD_PARAM,
                 "ToBigInt：err 为空 ⇒ XM_BAD_PARAM");
        XmBigInt_Release(back);

        /* ⑦b 回归断言：整数值的取整在**所有**模式下都不该多进 1
         *   （2026-10-24 修的粘滞位缺陷：`ToBigInt(6.0, AWAY_FROM_ZERO)` 曾给 7） */
        {
            const XmRnd modes[4] = {XM_RND_TOWARD_ZERO, XM_RND_AWAY_FROM_ZERO,
                                    XM_RND_NEAREST_EVEN, XM_RND_TOWARD_POS};
            XmBigReal six = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &six), XM_OK, "新建实数");
            XmErrBound se = {0.0, 0.0};
            c.Status(XmBigReal_SetFromDouble(six, 6.0, XM_RND_NEAREST_EVEN, &se), XM_OK, "six := 6.0");
            for (int i = 0; i < 4; ++i) {
                XmBigInt b = nullptr;
                XmErrBound be = {0.0, 0.0};
                c.Status(XmBigReal_ToBigInt(six, modes[i], &b, &be), XM_OK, "ToBigInt 成功");
                int64_t iv = 0;
                c.Status(XmBigInt_ToI64(b, &iv), XM_OK, "取 int64");
                c.Check(iv == 6LL, "整数值 6.0 在任一取整模式下都给出 6（不多进 1）");
                c.Check((be.abs == 0.0) && (be.rel == 0.0),
                        "整数值取整 ⇒ err = {0,0}（未发生取整）");
                XmBigInt_Release(b);
            }
            XmBigReal_Release(six);
        }

        /* ⑧ `XmBigReal_ToRational`：恒精确 ⇒ err = {0,0} */
        XmErrBound e11 = {0.0, 0.0};
        XmRational rback = nullptr;
        c.Status(XmBigReal_ToRational(v, XM_RND_NEAREST_EVEN, &rback, &e11), XM_OK,
                 "ToRational 成功");
        c.Check((e11.abs == 0.0) && (e11.rel == 0.0),
                "ToRational ⇒ err = {0,0}（二进有理数 → 有理数**恒精确**）");
        c.Status(XmBigReal_ToRational(v, XM_RND_NEAREST_EVEN, &rback, nullptr), XM_BAD_PARAM,
                 "ToRational：err 为空 ⇒ XM_BAD_PARAM");
        XmRational_Release(rback);

        /* ⑨ `XmBigReal_ToFixed`：成功 ⇒ err 被写（整数值 ⇒ 无舍入） */
        XmErrBound e12 = {0.0, 0.0};
        XmFixed fback = nullptr;
        c.Status(XmBigReal_ToFixed(v, 0, XM_RND_NEAREST_EVEN, &fback, &e12), XM_OK,
                 "ToFixed 成功");
        c.Check((e12.abs == 0.0) && (e12.rel == 0.0),
                "ToFixed（整数值）⇒ err = {0,0}（未发生舍入）");
        c.Status(XmBigReal_ToFixed(v, 0, XM_RND_NEAREST_EVEN, &fback, nullptr), XM_BAD_PARAM,
                 "ToFixed：err 为空 ⇒ XM_BAD_PARAM");
        XmFixed_Release(fback);

        /* ⑩ 失败（ToFixed 溢出）⇒ err 逐字节未变 */
        XmBigReal over = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &over), XM_OK, "新建实数");
        c.Status(XmBigReal_SetFromDouble(over, 1.0e19, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "over := 1e19");
        XmErrBound e13;
        FillSentinel(&e13, sizeof e13);
        XmErrBound e13Before = e13;
        XmFixed bad2 = nullptr;
        c.Status(XmBigReal_ToFixed(over, 0, XM_RND_NEAREST_EVEN, &bad2, &e13), XM_NUMERIC,
                 "ToFixed 溢出 ⇒ XM_NUMERIC");
        c.Check(std::memcmp(&e13, &e13Before, sizeof e13) == 0,
                "ToFixed 失败时 err **逐字节未变**（22 篇 §3.1）");
        XmBigReal_Release(over);

        XmFixed_Release(fx);
        XmRational_Release(rat);
        XmBigInt_Release(bi);
        XmBigReal_Release(v);
    }

    /* ── R7 回归（2026-10-25 rev3，W-N4h）：舍入模式的**入参权威** ──────────
     *   缺陷（负责人已核实；本组员用**独立探针当场复现**）：四个
     *   `XmBigReal_SetFrom*` 入口在写回结果时把**句柄自己原有的模式**
     *   （`handle->rep.rnd`）写进结果句柄 ⇒ `XmBigReal_GetRnd` 读出来**不是**
     *   本次入参 ⇒ 违反 `Convert.h` 盒式头 **R7**（"结果句柄携带的模式恒等于
     *   该入参"）。
     *   ⚠ **诚实登记（把「实测到的」与「听说的」分开）**：探针实测表明，本次运算
     *   的**舍入方向本来就按入参走**（入参 TOWARD_ZERO 时结果确实是向零的值）
     *   ⇒ 缺陷**只**落在**句柄携带的模式**上，**不是**"入参被静默忽略"。
     *   ⇒ 本组断言分两层：① **模式**层（`GetRnd(v) == 入参`；修前**红**
     *   ⇒ 回归有效）；② **值**层（结果值 == 用该模式算出的值；绝对黄金 + 容差 0）。
     */
    {
        XmBigInt bi53 = nullptr;   /* 2^53+3：在 53 位网格上**恰为中点** */
        c.Status(XmBigInt_FromStr("9007199254740995", 10, &bi53), XM_OK, "构造 2^53+3");
        XmRational fifth = nullptr; /* 1/5：在 53 位网格上**不精确** ⇒ 舍入发生 */
        c.Status(XmRational_FromInts(1, 5, &fifth), XM_OK, "构造 1/5");
        XmFixed fx61 = nullptr;     /* units = 2^60+1（61 位有效位）⇒ 舍入发生 */
        c.Status(XmFixed_FromUnits(1152921504606846977LL, 0, &fx61), XM_OK, "构造 2^60+1");
        XmRational zeroRat = nullptr;
        c.Status(XmRational_FromInts(0, 1, &zeroRat), XM_OK, "构造零有理数 0/1");
        XmFixed zeroFx = nullptr;
        c.Status(XmFixed_FromUnits(0, 0, &zeroFx), XM_OK, "构造零定标数");
        /* 0.125 + 2^-27 = 2^-3·(1 + 2^-24) ⇒ 在 **prec = 24** 的网格上**恰为中点**
         *   ⇒ 舍入方向可判别（prec=53 时 double 恒精确 ⇒ 模式不可判别） */
        const double tie = 0.125 + 0x1p-27;
        XmErrBound err = {0.0, 0.0};

        /* ── ① 模式层：结果句柄携带的模式 == 本次入参（修前**红**）───────── */
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数（原模式 = 就近）");
            c.Status(XmBigReal_SetFromDouble(v, 1.0, XM_RND_TOWARD_ZERO, &err), XM_OK,
                     "SetFromDouble（入参 = 向零）");
            CheckExact(c, ModeOf(v) == static_cast<int32_t>(XM_RND_TOWARD_ZERO),
                       "SetFromDouble 后：句柄携带的模式 == 入参（向零），不是句柄原模式（就近）");
            XmBigReal_Release(v);
        }
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数（原模式 = 就近）");
            c.Status(XmBigReal_SetFromBigInt(v, bi53, XM_RND_TOWARD_ZERO, &err), XM_OK,
                     "SetFromBigInt（入参 = 向零）");
            CheckExact(c, ModeOf(v) == static_cast<int32_t>(XM_RND_TOWARD_ZERO),
                       "SetFromBigInt 后：句柄携带的模式 == 入参（向零）");
            XmBigReal_Release(v);
        }
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数（原模式 = 就近）");
            c.Status(XmBigReal_SetFromRational(v, fifth, XM_RND_TOWARD_ZERO, &err), XM_OK,
                     "SetFromRational（入参 = 向零）");
            CheckExact(c, ModeOf(v) == static_cast<int32_t>(XM_RND_TOWARD_ZERO),
                       "SetFromRational 后：句柄携带的模式 == 入参（向零）");
            XmBigReal_Release(v);
        }
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数（原模式 = 就近）");
            c.Status(XmBigReal_SetFromFixed(v, fx61, XM_RND_TOWARD_ZERO, &err), XM_OK,
                     "SetFromFixed（入参 = 向零）");
            CheckExact(c, ModeOf(v) == static_cast<int32_t>(XM_RND_TOWARD_ZERO),
                       "SetFromFixed 后：句柄携带的模式 == 入参（向零）");
            XmBigReal_Release(v);
        }
        /* 零值分支（写回路径与主路径不同 ⇒ 同样要守 R7） */
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数（原模式 = 就近）");
            c.Status(XmBigReal_SetFromRational(v, zeroRat, XM_RND_TOWARD_ZERO, &err), XM_OK,
                     "SetFromRational(0/1)（入参 = 向零）");
            CheckExact(c, ModeOf(v) == static_cast<int32_t>(XM_RND_TOWARD_ZERO),
                       "SetFromRational(0/1) 后：句柄携带的模式 == 入参（零值分支也守 R7）");
            XmBigReal_Release(v);
        }
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数（原模式 = 就近）");
            c.Status(XmBigReal_SetFromFixed(v, zeroFx, XM_RND_TOWARD_ZERO, &err), XM_OK,
                     "SetFromFixed(0)（入参 = 向零）");
            CheckExact(c, ModeOf(v) == static_cast<int32_t>(XM_RND_TOWARD_ZERO),
                       "SetFromFixed(0) 后：句柄携带的模式 == 入参（零值分支也守 R7）");
            XmBigReal_Release(v);
        }

        /* ── ② 值层：结果值 == 用该模式算出的值（绝对黄金；容差 0）──────────
         *   黄金来源是**数学推导**（不是被测实现的自证）：
         *   ① 2^53+3 在 53 位网格上**恰为中点** ⇒ 就近取偶 ⇒ 2^53+4；向零 ⇒ 2^53+2；
         *   ② 1/5 在 53 位网格上不精确 ⇒ 就近 ⇒ 0x1.999999999999ap-3；
         *      向零 ⇒ 少 1 ulp（= 0x1.9999999999999p-3，ulp = 2^-55）；
         *   ③ 2^60+1（61 位有效位）在 53 位网格上 ⇒ 网格步长 = 2^(exp2−prec)
         *      = 2^(61−53) = 2^8 ⇒ 就近 ⇒ 2^60；向 +∞ ⇒ 2^60 + 2^8；
         *   ④ 0.125 + 2^-27 在 prec = 24 的网格上**恰为中点** ⇒ 就近取偶 ⇒ 0.125；
         *      向 +∞ ⇒ 0.125 + 2^-26。 */
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
            c.Status(XmBigReal_SetFromBigInt(v, bi53, XM_RND_TOWARD_ZERO, &err), XM_OK,
                     "SetFromBigInt(2^53+3, 向零)");
            c.Near("2^53+3 向零 = 2^53+2（9007199254740994）", ToD(v), 9007199254740994.0, 0.0,
                   kTolExact);
            XmBigReal_Release(v);
        }
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
            c.Status(XmBigReal_SetFromBigInt(v, bi53, XM_RND_NEAREST_EVEN, &err), XM_OK,
                     "SetFromBigInt(2^53+3, 就近)");
            c.Near("2^53+3 就近取偶 = 2^53+4（9007199254740996）", ToD(v), 9007199254740996.0, 0.0,
                   kTolExact);
            XmBigReal_Release(v);
        }
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
            c.Status(XmBigReal_SetFromRational(v, fifth, XM_RND_NEAREST_EVEN, &err), XM_OK,
                     "SetFromRational(1/5, 就近)");
            c.Near("1/5 就近 = 0x1.999999999999ap-3（double 0.2）", ToD(v), 0x1.999999999999ap-3, 0.0,
                   kTolExact);
            XmBigReal_Release(v);
        }
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
            c.Status(XmBigReal_SetFromRational(v, fifth, XM_RND_TOWARD_ZERO, &err), XM_OK,
                     "SetFromRational(1/5, 向零)");
            c.Near("1/5 向零 = 0x1.9999999999999p-3（比就近少 1 ulp = 2^-55）", ToD(v),
                   0x1.9999999999999p-3, 0.0, kTolExact);
            XmBigReal_Release(v);
        }
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
            c.Status(XmBigReal_SetFromFixed(v, fx61, XM_RND_NEAREST_EVEN, &err), XM_OK,
                     "SetFromFixed(2^60+1, 就近)");
            c.Near("2^60+1 就近 = 2^60（1152921504606846976）", ToD(v), 0x1p+60, 0.0, kTolExact);
            XmBigReal_Release(v);
        }
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
            c.Status(XmBigReal_SetFromFixed(v, fx61, XM_RND_TOWARD_POS, &err), XM_OK,
                     "SetFromFixed(2^60+1, 向 +∞)");
            c.Near("2^60+1 向 +∞ = 2^60 + 2^8（1152921504606847232）", ToD(v),
                   0x1.0000000000001p+60, 0.0, kTolExact);
            XmBigReal_Release(v);
        }
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(24, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数（prec = 24）");
            c.Status(XmBigReal_SetFromDouble(v, tie, XM_RND_NEAREST_EVEN, &err), XM_OK,
                     "SetFromDouble(中点, 就近)");
            c.Near("中点在 prec=24 网格上就近取偶 = 0.125", ToD(v), 0x1p-3, 0.0, kTolExact);
            XmBigReal_Release(v);
        }
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(24, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数（prec = 24）");
            c.Status(XmBigReal_SetFromDouble(v, tie, XM_RND_TOWARD_POS, &err), XM_OK,
                     "SetFromDouble(中点, 向 +∞)");
            c.Near("中点在 prec=24 网格上向 +∞ = 0.125 + 2^-26", ToD(v), 0x1.000002p-3, 0.0,
                   kTolExact);
            XmBigReal_Release(v);
        }

        /* ── ③ R7 的确定性条款：句柄的**原模式不参与**本次运算 ─────────────
         *   同一输入 + 同一入参模式 ⇒ 同一结果，**与句柄原模式无关**。 */
        {
            XmBigReal a = nullptr;
            XmBigReal b = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &a), XM_OK, "新建实数 a（原模式 = 就近）");
            c.Status(XmBigReal_New(53, XM_RND_TOWARD_ZERO, &b), XM_OK, "新建实数 b（原模式 = 向零）");
            c.Status(XmBigReal_SetFromDouble(a, tie, XM_RND_TOWARD_POS, &err), XM_OK,
                     "a := 中点（向 +∞）");
            c.Status(XmBigReal_SetFromDouble(b, tie, XM_RND_TOWARD_POS, &err), XM_OK,
                     "b := 中点（向 +∞）");
            CheckExact(c, SameValue(a, b),
                       "SetFromDouble：句柄原模式不同但入参相同 ⇒ 结果逐位相同（R7 确定性条款）");
            XmBigReal_Release(a);
            XmBigReal_Release(b);
        }
        {
            XmBigReal a = nullptr;
            XmBigReal b = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &a), XM_OK, "新建实数 a（原模式 = 就近）");
            c.Status(XmBigReal_New(53, XM_RND_TOWARD_ZERO, &b), XM_OK, "新建实数 b（原模式 = 向零）");
            c.Status(XmBigReal_SetFromBigInt(a, bi53, XM_RND_TOWARD_POS, &err), XM_OK,
                     "a := 2^53+3（向 +∞）");
            c.Status(XmBigReal_SetFromBigInt(b, bi53, XM_RND_TOWARD_POS, &err), XM_OK,
                     "b := 2^53+3（向 +∞）");
            CheckExact(c, SameValue(a, b),
                       "SetFromBigInt：句柄原模式不同但入参相同 ⇒ 结果逐位相同（R7 确定性条款）");
            XmBigReal_Release(a);
            XmBigReal_Release(b);
        }
        {
            XmBigReal a = nullptr;
            XmBigReal b = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &a), XM_OK, "新建实数 a（原模式 = 就近）");
            c.Status(XmBigReal_New(53, XM_RND_TOWARD_ZERO, &b), XM_OK, "新建实数 b（原模式 = 向零）");
            c.Status(XmBigReal_SetFromRational(a, fifth, XM_RND_TOWARD_POS, &err), XM_OK,
                     "a := 1/5（向 +∞）");
            c.Status(XmBigReal_SetFromRational(b, fifth, XM_RND_TOWARD_POS, &err), XM_OK,
                     "b := 1/5（向 +∞）");
            CheckExact(c, SameValue(a, b),
                       "SetFromRational：句柄原模式不同但入参相同 ⇒ 结果逐位相同（R7 确定性条款）");
            XmBigReal_Release(a);
            XmBigReal_Release(b);
        }
        {
            XmBigReal a = nullptr;
            XmBigReal b = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &a), XM_OK, "新建实数 a（原模式 = 就近）");
            c.Status(XmBigReal_New(53, XM_RND_TOWARD_ZERO, &b), XM_OK, "新建实数 b（原模式 = 向零）");
            c.Status(XmBigReal_SetFromFixed(a, fx61, XM_RND_TOWARD_POS, &err), XM_OK,
                     "a := 2^60+1（向 +∞）");
            c.Status(XmBigReal_SetFromFixed(b, fx61, XM_RND_TOWARD_POS, &err), XM_OK,
                     "b := 2^60+1（向 +∞）");
            CheckExact(c, SameValue(a, b),
                       "SetFromFixed：句柄原模式不同但入参相同 ⇒ 结果逐位相同（R7 确定性条款）");
            XmBigReal_Release(a);
            XmBigReal_Release(b);
        }

        /* ── ④ 失败路径：句柄（含模式）**一字未改**（22 篇 §3.1）─────────── */
        {
            XmBigReal v = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
            c.Status(XmBigReal_SetFromDouble(v, 1.0, XM_RND_NEAREST_EVEN, &err), XM_OK, "v := 1.0");
            c.Status(XmBigReal_SetFromBigInt(v, nullptr, XM_RND_TOWARD_ZERO, &err), XM_BAD_PARAM,
                     "SetFromBigInt(空源) ⇒ XM_BAD_PARAM");
            CheckExact(c, ModeOf(v) == static_cast<int32_t>(XM_RND_NEAREST_EVEN),
                       "失败后：句柄携带的模式**未变**（不被入参改写）");
            c.Near("失败后：句柄的值**未变**（仍是 1.0）", ToD(v), 1.0, 0.0, kTolExact);
            XmBigReal_Release(v);
        }

        XmFixed_Release(zeroFx);
        XmRational_Release(zeroRat);
        XmFixed_Release(fx61);
        XmRational_Release(fifth);
        XmBigInt_Release(bi53);
    }

    return c.Report("ArithConvert");
}
