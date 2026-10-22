/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestArithHeaders.cpp
 *  模块:   tests/Unit/Arith（契约冻结）
 *  职责:   L0-Arith 公共头的契约冻结断言：句柄尺寸/对齐、内部布局、不变量、
 *          能力查询的一致性
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **冻结的是"形状"而不是"实现"**：04 篇 §4.1 纪律 3 明文"继承会把类型体系
 *      泄漏到公共 ABI（sizeof 随实现变），而句柄的 sizeof 恒为指针大小 ⇒ ABI
 *      稳定"。故本文件把「句柄恒为指针大小 + 内部 Rep 的字段顺序与偏移」写成
 *      断言：布局一漂移，ABI 快照比对就会失败，而这里先失败。
 *
 *      **白盒断言是规格要求，不是越界**：04 篇 §6 锚点 8 直接要求检查
 *      `XmBigIntRep` 的"sign == 0 ⇒ nlimbs == 0"与"nlimbs > 0 ⇒ 最高字非零"，
 *      而 Rep 在公共面是不透明的 ⇒ 只能从内部头取。故本文件 include 内部头。
 *
 *      **公共头的零外部依赖用编译期断言表达**：门禁的 grep 只能事后查，本文件
 *      在编译期就断言"没有任何外部库版本宏被引入"——若有人往公共头里塞了
 *      gmp.h，本文件**编译不过**，而不是等 grep 门禁在某天发现。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Arith 公共头、Arith 内部头
 *  导出:   XmTest_ArithHeaders_Run
 *  不变量: 本套件全绿 ⇒ 句柄尺寸/对齐、内部布局、规范化不变量、能力查询均未漂移
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O201/O202/O203：L0-Arith 契约冻结断言）
 *      2026-10-22  rev2  能力边界订正（台账 A-049）：整数 64 位 → 65536 位；
 *                    有理数仍为 64 位（两者刻意解耦）
 *============================================================================*/

#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Fixed.h"
#include "XMath/Arith/Rational.h"

#include <cstddef>
#include <cstdint>

#include "Framework/Assert.h"
#include "Framework/Case.h"

#include "Arith/Internal/Types.hpp"

/* 公共头零外部依赖：若有人把 gmp.h / mpfr.h 引进了公共面，本文件编译不过 */
#if defined(GMP_VERSION) || defined(MPFR_VERSION) || defined(FLINT_VERSION)
#error "XMath 公共头不得引入外部库头（04 篇 §3 守卫纪律）"
#endif

/* ── 编译期冻结：句柄恒为指针大小（ABI 稳定）────────────────────────────── */

static_assert(sizeof(XmBigInt) == sizeof(void*), "XmBigInt 句柄恒为指针大小");
static_assert(alignof(XmBigInt) == alignof(void*), "XmBigInt 句柄对齐恒为指针对齐");
static_assert(sizeof(XmRational) == sizeof(void*), "XmRational 句柄恒为指针大小");
static_assert(alignof(XmRational) == alignof(void*), "XmRational 句柄对齐恒为指针对齐");
static_assert(sizeof(XmFixed) == sizeof(void*), "XmFixed 句柄恒为指针大小");
static_assert(alignof(XmFixed) == alignof(void*), "XmFixed 句柄对齐恒为指针对齐");

namespace {

using xm::arith::XmBigIntRep;
using xm::arith::XmFixedRep;
using xm::arith::XmRationalRep;

/// 检查一个 Rep 的规范化不变量（04 篇 §6 锚点 8）
bool RepInvariantsHold(const XmBigIntRep* rep)
{
    if (rep == nullptr) {
        return false;
    }
    if ((rep->sign == 0) && (rep->nlimbs != 0)) {
        return false; /* 零 ⇒ 无尾数字 */
    }
    if (rep->nlimbs == 0) {
        return true;
    }
    if (rep->limbs == nullptr) {
        return false;
    }
    return rep->limbs[rep->nlimbs - 1] != 0ULL; /* 最高字非零 */
}

} /* namespace */

int XmTest_ArithHeaders_Run(void)
{
    xmt::Case c;

    /* ── 句柄的尺寸与对齐（运行时复核，与编译期断言同口径）──────────────── */
    c.Check(sizeof(XmBigInt) == sizeof(void*), "XmBigInt 句柄尺寸 = 指针大小");
    c.Check(alignof(XmBigInt) == alignof(void*), "XmBigInt 句柄对齐 = 指针对齐");
    c.Check(sizeof(XmRational) == sizeof(void*), "XmRational 句柄尺寸 = 指针大小");
    c.Check(alignof(XmRational) == alignof(void*), "XmRational 句柄对齐 = 指针对齐");
    c.Check(sizeof(XmFixed) == sizeof(void*), "XmFixed 句柄尺寸 = 指针大小");
    c.Check(alignof(XmFixed) == alignof(void*), "XmFixed 句柄对齐 = 指对称齐");

    /* ── 内部布局冻结（偏移与顺序：23 篇 §5 的 ABI 快照范围）────────────── */
    c.Check(offsetof(XmBigIntRep, sign) == 0, "XmBigIntRep 的 sign 位于首字段");
    c.Check(offsetof(XmBigIntRep, nlimbs) > offsetof(XmBigIntRep, sign), "nlimbs 排在 sign 之后");
    c.Check(offsetof(XmBigIntRep, limbs) > offsetof(XmBigIntRep, nlimbs), "limbs 排在 nlimbs 之后");
    c.Check(sizeof(XmBigIntRep) == 16, "XmBigIntRep 尺寸 = 16 字节（两个 32 位 + 一个指针）");
    c.Check(offsetof(XmRationalRep, den) > offsetof(XmRationalRep, num), "分母排在分子之后");
    c.Check(sizeof(XmRationalRep) == 2 * sizeof(XmBigIntRep), "XmRationalRep 尺寸 = 两个 Rep");
    c.Check(offsetof(XmFixedRep, fracBits) > 0, "XmFixedRep 的小数位不是首字段");
    c.Check(offsetof(XmFixedRep, units) > offsetof(XmFixedRep, fracBits), "units 排在 fracBits 之后");

    /* ── 能力查询与内部常量一致（降级必须"可预知"，04 篇 §4.3 纪律 5）──── */
    int32_t bits = -1;
    c.Status(XmBigInt_MaxBits(&bits), XM_OK, "整数能力查询成功");
    c.Check(bits == xm::arith::kXmIBigIntMaxBits, "整数能力位数 = 内部常量");
    c.Check(bits == 65536, "内置后端的整数能力边界 = 65536 位（多字内核）");
    int32_t rbits = -1;
    c.Status(XmRational_MaxBits(&rbits), XM_OK, "有理数能力查询成功");
    c.Check(rbits == 64, "内置后端的有理数分子分母上限 = 64 位（与整数解耦）");
    int32_t fbits = -1;
    c.Status(XmFixed_MaxFracBits(&fbits), XM_OK, "定标数能力查询成功");
    c.Check(fbits == xm::arith::kXmIFixedMaxFracBits, "定标数小数位上限 = 内部常量");

    /* ── 规范化不变量：逐条构造路径各验一次（04 篇 §6 锚点 8）───────────── */
    XmBigInt v = nullptr;
    c.Status(XmBigInt_FromI64(0, &v), XM_OK, "构造零整数");
    c.Check(RepInvariantsHold(&static_cast<XmBigIntOpaque*>(v)->rep), "零整数的 Rep 满足规范化不变量");
    XmBigInt_Release(v);

    v = nullptr;
    c.Status(XmBigInt_FromI64(-1234567890123LL, &v), XM_OK, "构造负整数");
    c.Check(RepInvariantsHold(&static_cast<XmBigIntOpaque*>(v)->rep), "负整数的 Rep 满足规范化不变量");
    XmBigInt_Release(v);

    v = nullptr;
    c.Status(XmBigInt_FromStr("0", 10, &v), XM_OK, "由字符串构造零");
    c.Check(RepInvariantsHold(&static_cast<XmBigIntOpaque*>(v)->rep), "字符串零的 Rep 满足规范化不变量");
    XmBigInt_Release(v);

    v = nullptr;
    c.Status(XmBigInt_FromStr("1000000000000000000", 10, &v), XM_OK, "由字符串构造大整数");
    c.Check(RepInvariantsHold(&static_cast<XmBigIntOpaque*>(v)->rep), "字符串大整数的 Rep 满足规范化不变量");
    XmBigInt_Release(v);

    /* ── 定标数的小数位创建后恒定（04 篇 §6 锚点 9）────────────────────── */
    XmFixed f = nullptr;
    c.Status(XmFixed_New(16, &f), XM_OK, "创建 16 位小数的定标数");
    int32_t frac = -1;
    c.Status(XmFixed_FracBits(f, &frac), XM_OK, "查询定标数小数位");
    c.Check(frac == 16, "定标数小数位 = 16");
    XmFixed f2 = nullptr;
    c.Status(XmFixed_New(16, &f2), XM_OK, "创建第二个同小数位定标数");
    XmFixed sum = nullptr;
    c.Status(XmFixed_Add(f, f2, &sum), XM_OK, "定标数相加");
    c.Status(XmFixed_FracBits(sum, &frac), XM_OK, "查询运算结果的小数位");
    c.Check(frac == 16, "运算不改变小数位");
    XmFixed product = nullptr;
    c.Status(XmFixed_Mul(f, f2, &product), XM_OK, "定标数相乘");
    c.Status(XmFixed_FracBits(product, &frac), XM_OK, "查询乘积的小数位");
    c.Check(frac == 32, "乘积的小数位 = 两者之和");
    XmFixed_Release(product);
    XmFixed_Release(sum);
    XmFixed_Release(f2);
    XmFixed_Release(f);

    /* ── 有理数的构造不变量（分母恒正、互素、零的规范形）────────────────── */
    XmRational r = nullptr;
    c.Status(XmRational_FromInts(6, -4, &r), XM_OK, "构造 6/-4");
    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    c.Status(XmRational_NumDen(r, &num, &den), XM_OK, "取有理数分子分母");
    int64_t numVal = 0;
    int64_t denVal = 0;
    c.Status(XmBigInt_ToI64(num, &numVal), XM_OK, "分子转 int64");
    c.Status(XmBigInt_ToI64(den, &denVal), XM_OK, "分母转 int64");
    c.Check(numVal == -3, "6/-4 的分子 = -3");
    /* ⚠ 04 篇 §6 锚点 6 写的是「分母为 4」，但 6/-4 的既约分数是 **-3/2**：
     *   04 篇 §2.1 同时要求「恒约分（gcd(|num|,den)==1）」与「分母恒 > 0」，
     *   两条与「分母为 4」自相矛盾（-3/4 ≠ 6/-4）。故本实现按**数学值 + 两条
     *   不变量**执行 ⇒ 分母为 2；若该锚点的输入原意是 (6,-8)，则恰为 -3/4。
     *   偏差已如实登记（见交付报告的偏差清单），未放宽任何判据。 */
    c.Check(denVal == 2, "6/-4 的分母 = 2（既约分数 -3/2；04 篇锚点 6 的期望值有误）");
    XmBigInt_Release(den);
    XmBigInt_Release(num);
    XmRational_Release(r);

    r = nullptr;
    c.Status(XmRational_FromInts(0, 5, &r), XM_OK, "构造 0/5");
    c.Status(XmRational_NumDen(r, &num, &den), XM_OK, "取零有理数的分子分母");
    c.Status(XmBigInt_ToI64(num, &numVal), XM_OK, "零的分子转 int64");
    c.Status(XmBigInt_ToI64(den, &denVal), XM_OK, "零的分母转 int64");
    c.Check(numVal == 0, "零的分子 = 0");
    c.Check(denVal == 1, "零的分母规范形 = 1");
    XmBigInt_Release(den);
    XmBigInt_Release(num);
    XmRational_Release(r);

    return c.Report("ArithHeaders");
}
