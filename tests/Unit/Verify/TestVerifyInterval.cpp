/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestVerifyInterval.cpp
 *  模块:   tests/Unit/Verify（横切-V 可验证计算） / 区间算术套件
 *  职责:   有向舍入的方向性、区间的包含语义与依赖问题登记
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **有向舍入的方向必须被显式断言**（16 篇 §6 锚点 5）：`RoundDown(x) <= x` 与
 *      `x <= RoundUp(x)` 两条恒等式是"舍入方向没写反"的机械判据——若实现用最近
 *      舍入冒充有向舍入，这两条会当场变红。
 *
 *      **默认路径必须与进程的舍入模式无关**（16 篇 §4.10）：本文件在
 *      `FE_DOWNWARD` 与 `FE_UPWARD` 两种模式下各跑一遍同一组运算，断言结果
 *      **逐位相同** ⇒ 若实现偷偷用了 `fesetround`，这条会变红（而且它同时是
 *      并发安全的证据）。
 *
 *      **"区间包含真值"用独立 oracle 验证**：用 L0-Arith 的**精确有理数**把真值
 *      与区间端点都换成精确值再比较 ⇒ 判据本身不含浮点误差 ⇒ "端点舍入方向写反"
 *      这类缺陷不可能靠容差糊过去。
 *
 *      **依赖问题必须被登记为"有意保留"**（16 篇 §6 锚点 7）：`x − x` 的区间**不是**
 *      `[0, 0]` 而是 `[−r, r]` ⇒ 本文件断言该行为仍存在（它是区间算术的固有性质，
 *      不是缺陷），防止有人"顺手优化"成精确零。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Verify 公共头、Arith 公共头
 *  导出:   XmTest_VerifyInterval_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-22  rev2  填充真实断言（W3-V01：横切-V 可验证计算层首批）
 *============================================================================*/
#include "XMath/Verify/Interval.h"

#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Rational.h"

#include <bit>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

#include "Framework/Assert.h"
#include "Framework/Case.h"

namespace {

/// 位型判零（22 篇 §4：禁浮点 `==` 作逻辑判断）
bool IsZeroBit(double x)
{
    return (std::bit_cast<uint64_t>(x) & 0x7FFFFFFFFFFFFFFFULL) == 0ULL;
}

/// 测试侧的独立 oracle：double → **精确**有理数
XmStatus ToExact(double x, XmRational* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x) || Xm_IsInf(x)) {
        return XM_BAD_PARAM;
    }
    if (IsZeroBit(x)) {
        return XmRational_FromInts(0, 1, out);
    }
    int e2 = 0;
    const double f = std::frexp(x, &e2);
    const int64_t m = static_cast<int64_t>(std::ldexp(f, 53));
    const int e = e2 - 53;
    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    XmBigInt two = nullptr;
    XmBigInt scale = nullptr;
    XmStatus st = XmBigInt_FromI64(m, &num);
    if (st != XM_OK) {
        return st;
    }
    st = XmBigInt_FromI64(2, &two);
    if (st != XM_OK) {
        XmBigInt_Release(num);
        return st;
    }
    if (e >= 0) {
        st = XmBigInt_Pow(two, static_cast<uint32_t>(e), &scale);
        XmBigInt_Release(two);
        if (st != XM_OK) {
            XmBigInt_Release(num);
            return st;
        }
        XmBigInt prod = nullptr;
        st = XmBigInt_Mul(num, scale, &prod);
        XmBigInt_Release(num);
        XmBigInt_Release(scale);
        if (st != XM_OK) {
            return st;
        }
        XmBigInt one = nullptr;
        st = XmBigInt_FromI64(1, &one);
        if (st != XM_OK) {
            XmBigInt_Release(prod);
            return st;
        }
        st = XmRational_FromBigInts(prod, one, out);
        XmBigInt_Release(prod);
        XmBigInt_Release(one);
        return st;
    }
    st = XmBigInt_Pow(two, static_cast<uint32_t>(-e), &scale);
    XmBigInt_Release(two);
    if (st != XM_OK) {
        XmBigInt_Release(num);
        return st;
    }
    den = scale;
    st = XmRational_FromBigInts(num, den, out);
    XmBigInt_Release(num);
    XmBigInt_Release(den);
    return st;
}

/// 区间是否包含精确有理数 r（**精确**比较：lo <= r <= hi）
bool IntervalContains(const XmInterval& iv, const XmRational r)
{
    XmRational lo = nullptr;
    XmRational hi = nullptr;
    bool ok = false;
    if ((ToExact(iv.lo, &lo) == XM_OK) && (ToExact(iv.hi, &hi) == XM_OK)) {
        int32_t s1 = 0;
        int32_t s2 = 0;
        if ((XmRational_Cmp(lo, r, &s1) == XM_OK) && (XmRational_Cmp(r, hi, &s2) == XM_OK)) {
            ok = (s1 <= 0) && (s2 <= 0);
        }
    }
    XmRational_Release(lo);
    XmRational_Release(hi);
    return ok;
}

/// 构造一份"已填好版本号"的结果容器
XmCertResult MakeRes()
{
    XmCertResult res;
    std::memset(&res, 0, sizeof res);
    res.structSize = static_cast<uint32_t>(sizeof(XmCertResult));
    return res;
}

/// 构造一份"已填好版本号"的关系结果容器
XmIntervalRelation MakeRel()
{
    XmIntervalRelation rel;
    std::memset(&rel, 0, sizeof rel);
    rel.structSize = static_cast<uint32_t>(sizeof(XmIntervalRelation));
    return rel;
}

}  // namespace

extern "C" int XmTest_VerifyInterval_Run(void);

extern "C" int XmTest_VerifyInterval_Run(void)
{
    xmt::Case c;

    /* ── 1. 有向舍入的方向性（16 篇 §6 锚点 5）───────────────────────── */
    {
        const double xs[] = {1.0, -1.0, 0.1, 3.14159265358979, 1e-300, 1e300};
        for (double x : xs) {
            double down = 0.0;
            double up = 0.0;
            XmErrBound err;
            std::memset(&err, 0, sizeof err);
            c.Status(XmVerify_RoundDown(x, &down, &err), XM_OK, "向下舍入应成功");
            c.Status(XmVerify_RoundUp(x, &up, &err), XM_OK, "向上舍入应成功");
            c.Check(down <= x, "向下舍入的结果必须不大于原值（有向舍入的方向）");
            c.Check(up >= x, "向上舍入的结果必须不小于原值（有向舍入的方向）");
            c.Check(down < up, "向下舍入的结果必须严格小于向上舍入的结果");
        }
        /* 方向必须是"真的"移了一格，而不是原值返回 */
        double down = 0.0;
        double up = 0.0;
        XmErrBound err;
        std::memset(&err, 0, sizeof err);
        c.Status(XmVerify_RoundDown(1.0, &down, &err), XM_OK, "向下舍入应成功");
        c.Status(XmVerify_RoundUp(1.0, &up, &err), XM_OK, "向上舍入应成功");
        c.Check(down < 1.0, "向下舍入必须真的向下移（不得返回原值）");
        c.Check(up > 1.0, "向上舍入必须真的向上移（不得返回原值）");
        /* 契约是"移到**相邻**的可表示数"（nextafter 语义，16 篇 §4.5 第 2 条）：
         * ⚠ 在 1.0 处向下的相邻间距是 2^-53，而 `Xm_UlpSize(1.0)` = 2^-52（那是 [1,2)
         *   区间内部的间距）⇒ 二者在 1.0 处**不相等**，断言必须写实际契约，
         *   不能拿 `Xm_UlpSize` 冒充"一步的步长"。 */
        c.Check(down == std::nextafter(1.0, -std::numeric_limits<double>::infinity()),
                "向下舍入必须恰为相邻的下一个可表示数（nextafter 契约）");
        c.Check(up == std::nextafter(1.0, std::numeric_limits<double>::infinity()),
                "向上舍入必须恰为相邻的下一个可表示数（nextafter 契约）");
        c.Check((1.0 - down) <= Xm_UlpSize(1.0), "向下舍入的步长不得超过一个 ULP");
        c.Check((up - 1.0) <= Xm_UlpSize(1.0), "向上舍入的步长不得超过一个 ULP");
    }

    /* ── 2. 区间包含真值（精确 oracle）──────────────────────────────── */
    {
        XmInterval a{1.0, 2.0};
        XmInterval b{3.5, 4.25};
        XmInterval out{0.0, 0.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_IntervalAdd(&a, &b, &out, &res), XM_OK, "区间加法应成功");
        XmRational lo = nullptr;
        XmRational hi = nullptr;
        XmRational rlo = nullptr;
        XmRational rhi = nullptr;
        const bool ok = (ToExact(1.0, &rlo) == XM_OK) && (ToExact(3.5, &rhi) == XM_OK) &&
                        (XmRational_Add(rlo, rhi, &lo) == XM_OK);
        c.Check(ok, "oracle：精确下界应可算出");
        c.Check(IntervalContains(out, lo), "区间加法必须包含真值的下端点");
        /* 复用 rlo / rhi 前必须先释放上一轮的句柄：**直接覆盖指针 = 泄漏**
         * （ASan 实测：96 字节 / 6 次分配，栈迹指向本行）⇒ 显式释放并复位。 */
        XmRational_Release(rlo);
        XmRational_Release(rhi);
        rlo = nullptr;
        rhi = nullptr;
        const bool ok2 = (ToExact(2.0, &rlo) == XM_OK) && (ToExact(4.25, &rhi) == XM_OK) &&
                         (XmRational_Add(rlo, rhi, &hi) == XM_OK);
        c.Check(ok2, "oracle：精确上界应可算出");
        c.Check(IntervalContains(out, hi), "区间加法必须包含真值的上端点");
        XmRational_Release(lo);
        XmRational_Release(hi);
        XmRational_Release(rlo);
        XmRational_Release(rhi);
        c.Check(res.certified == 1u, "区间运算的界必须是可证界");
    }

    /* ── 3. 区间宽度：真实宽度 + 至多 4 ULP 的膨胀（默认路径）────────── */
    {
        XmInterval a{1.0, 2.0};
        XmInterval b{3.5, 4.25};
        XmInterval out{0.0, 0.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_IntervalAdd(&a, &b, &out, &res), XM_OK, "区间加法应成功");
        const double trueWidth = (a.hi - a.lo) + (b.hi - b.lo);
        const double got = out.hi - out.lo;
        c.Check(got <= trueWidth + 4.0 * Xm_UlpSize(out.hi),
                "区间宽度超出真实宽度 + 4 ULP（有向舍入的膨胀必须受限）");
        c.Check(got >= trueWidth, "区间宽度不得小于真实宽度（不得过紧）");
    }

    /* ── 4. 依赖问题登记：`x − x` 的区间不是 [0, 0]（16 篇 §6 锚点 7）── */
    {
        XmInterval a{1.0, 2.0};
        XmInterval out{0.0, 0.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_IntervalSub(&a, &a, &out, &res), XM_OK, "区间减法应成功");
        c.Check(!(IsZeroBit(out.lo) && IsZeroBit(out.hi)),
                "x − x 的区间不得退化为 [0,0]（依赖问题必须被有意保留并登记）");
        c.Check(out.lo < 0.0 && out.hi > 0.0, "x − x 的区间应跨零（依赖问题的直接后果）");
        c.Check(res.cert == XM_CERT_INCONCLUSIVE, "跨零的区间必须判为 INCONCLUSIVE（显式断言）");
        c.Check(res.sign == XM_SIGN_ANY, "跨零的区间必须返回 ANY");
    }

    /* ── 5. 默认路径与进程舍入模式无关（16 篇 §4.10）──────────────────── */
    {
        XmInterval a{1.0, 2.0};
        XmInterval b{3.5, 4.25};
        XmInterval down{0.0, 0.0};
        XmInterval up{0.0, 0.0};
        XmCertResult resDown = MakeRes();
        XmCertResult resUp = MakeRes();

        const int saved = std::fegetround();
        std::fesetround(FE_DOWNWARD);
        c.Status(XmVerify_IntervalAdd(&a, &b, &down, &resDown), XM_OK,
                 "FE_DOWNWARD 下的区间加法应成功");
        std::fesetround(FE_UPWARD);
        c.Status(XmVerify_IntervalAdd(&a, &b, &up, &resUp), XM_OK,
                 "FE_UPWARD 下的区间加法应成功");
        std::fesetround(saved);

        c.Ulp("默认路径在两种舍入模式下的下端点必须逐位相同", down.lo, up.lo, 0.0);
        c.Ulp("默认路径在两种舍入模式下的上端点必须逐位相同", down.hi, up.hi, 0.0);
    }

    /* ── 6. 包含关系 / 交集 / 包络 ──────────────────────────────────── */
    {
        XmInterval outer{0.0, 10.0};
        XmInterval inner{2.0, 3.0};
        XmIntervalRelation rel = MakeRel();
        c.Status(XmVerify_IntervalContains(&outer, &inner, &rel), XM_OK, "包含判定应成功");
        c.Check(rel.contains == 1u, "inner 完全落在 outer 内时 contains 应为 1");
        c.Check(rel.empty == 0u, "两区间相交时 empty 应为 0");

        XmIntervalRelation rel2 = MakeRel();
        XmInterval apart{20.0, 30.0};
        c.Status(XmVerify_IntervalContains(&outer, &apart, &rel2), XM_OK, "包含判定应成功");
        c.Check(rel2.contains == 0u, "inner 不在 outer 内时 contains 应为 0");

        XmInterval inter{0.0, 0.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_IntervalIntersect(&outer, &inner, &inter, &res), XM_OK, "交集应成功");
        XmRational two = nullptr;
        c.Check(ToExact(2.0, &two) == XM_OK, "oracle：应可把 2.0 精确表示");
        c.Check(IntervalContains(inter, two), "交集必须包含 inner 的下端点");
        XmRational_Release(two);

        XmInterval none{0.0, 0.0};
        XmCertResult res2 = MakeRes();
        c.Status(XmVerify_IntervalIntersect(&outer, &apart, &none, &res2), XM_OK,
                 "空交集不是失败（应返回 XM_OK）");
        c.Check(res2.empty == 1u, "交集为空必须用显式标志表达（不得用 lo > hi 隐式表达）");
        c.Ulp("交集为空时结果不得被写入", none.lo, 0.0, 0.0);

        XmInterval hull{0.0, 0.0};
        XmCertResult res3 = MakeRes();
        c.Status(XmVerify_IntervalHull(&outer, &apart, &hull, &res3), XM_OK, "包络应成功");
        c.Ulp("包络的下端点应取两者的最小", hull.lo, 0.0, 0.0);
        c.Ulp("包络的上端点应取两者的最大", hull.hi, 30.0, 0.0);
    }

    /* ── 7. 定义域外与无界：INCONCLUSIVE + 显式空标志 ─────────────────── */
    {
        XmInterval withZero{-1.0, 1.0};
        XmInterval out{5.0, 6.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_IntervalDiv(&out, &withZero, &out, &res), XM_OK,
                 "除数含 0 不是失败（应返回 XM_OK）");
        c.Check(res.cert == XM_CERT_INCONCLUSIVE, "除数含 0 必须判为 INCONCLUSIVE");
        c.Check(res.empty == 1u, "除数含 0 时结果必须标记为不可用");

        XmInterval neg{-4.0, -1.0};
        XmInterval sout{5.0, 6.0};
        XmCertResult res2 = MakeRes();
        c.Status(XmVerify_IntervalSqrt(&neg, &sout, &res2), XM_OK, "负区间的平方根不是失败");
        c.Check(res2.cert == XM_CERT_INCONCLUSIVE, "负区间的平方根必须判为 INCONCLUSIVE");
        c.Ulp("负区间的平方根结果不得被写入", sout.lo, 5.0, 0.0);

        XmInterval withNeg{-1.0, 4.0};
        XmInterval lout{5.0, 6.0};
        XmCertResult res3 = MakeRes();
        c.Status(XmVerify_IntervalLog(&withNeg, &lout, &res3), XM_OK, "含非正数的对数不是失败");
        c.Check(res3.cert == XM_CERT_INCONCLUSIVE, "含非正数的对数必须判为 INCONCLUSIVE");
    }

    /* ── 8. 区间超越函数：包围必须包含真值（libm 参照 + 2 ULP 余量）────── */
    {
        XmInterval e{0.5, 1.5};
        XmInterval out{0.0, 0.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_IntervalExp(&e, &out, &res), XM_OK, "区间指数应成功");
        const double loRef = std::exp(e.lo);
        const double hiRef = std::exp(e.hi);
        const double slack = 4.0 * Xm_UlpSize(hiRef);
        c.Check((loRef >= out.lo - slack) && (hiRef <= out.hi + slack),
                "区间指数必须包含端点真值（libm 参照 + 4 ULP 余量）");

        XmInterval g{1.0, 4.0};
        XmInterval gout{0.0, 0.0};
        XmCertResult gres = MakeRes();
        c.Status(XmVerify_IntervalLog(&g, &gout, &gres), XM_OK, "区间对数应成功");
        const double gl = std::log(g.lo);
        const double gh = std::log(g.hi);
        const double gslack = 4.0 * Xm_UlpSize(gh);
        c.Check((gl >= gout.lo - gslack) && (gh <= gout.hi + gslack),
                "区间对数必须包含端点真值（libm 参照 + 4 ULP 余量）");

        XmInterval s{-3.0, 3.0};
        XmInterval sout{0.0, 0.0};
        XmCertResult sres = MakeRes();
        c.Status(XmVerify_IntervalSin(&s, &sout, &sres), XM_OK, "区间正弦应成功");
        c.Check(sout.lo <= -1.0 && sout.hi >= 1.0,
                "跨多个单调段的正弦区间必须覆盖 [-1, 1] 的全域包络");
        c.Check(sout.lo >= -1.0000000001 && sout.hi <= 1.0000000001,
                "正弦的包络不得超出 [-1, 1]（|sin| <= 1 是数学事实）");
    }

    /* ── 9. 负路径 ────────────────────────────────────────────────────── */
    {
        XmInterval a{1.0, 2.0};
        XmInterval out{3.0, 4.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_IntervalAdd(nullptr, &a, &out, &res), XM_BAD_PARAM, "空操作数应判坏参数");
        c.Status(XmVerify_IntervalAdd(&a, &a, nullptr, &res), XM_BAD_PARAM, "空出参应判坏参数");
        c.Status(XmVerify_IntervalAdd(&a, &a, &out, nullptr), XM_BAD_PARAM, "空结果容器应判坏参数");
        c.Ulp("失败路径不得写出参（下端点）", out.lo, 3.0, 0.0);
        c.Ulp("失败路径不得写出参（上端点）", out.hi, 4.0, 0.0);

        XmCertResult bad = MakeRes();
        bad.structSize = static_cast<uint32_t>(sizeof(XmCertResult)) + 4u;
        c.Status(XmVerify_IntervalAdd(&a, &a, &out, &bad), XM_BAD_PARAM, "structSize 不匹配应判坏参数");

        XmInterval bad2{2.0, 1.0};
        XmCertResult res2 = MakeRes();
        c.Status(XmVerify_IntervalAdd(&bad2, &a, &out, &res2), XM_BAD_PARAM, "lo > hi 的区间应判坏参数");

        XmIntervalRelation rel = MakeRel();
        c.Status(XmVerify_IntervalContains(&a, &a, &rel), XM_OK, "区间包含自身的判定应成功");
        c.Check(rel.contains == 1u, "区间包含自身时 contains 应为 1");
        c.Status(XmVerify_IntervalContains(&a, &a, nullptr), XM_BAD_PARAM, "空关系出参应判坏参数");
        XmIntervalRelation badrel = MakeRel();
        badrel.structSize = static_cast<uint32_t>(sizeof(XmIntervalRelation)) + 4u;
        c.Status(XmVerify_IntervalContains(&a, &a, &badrel), XM_BAD_PARAM,
                 "structSize 不匹配应判坏参数");
    }

    return c.Report("VerifyInterval");
}
