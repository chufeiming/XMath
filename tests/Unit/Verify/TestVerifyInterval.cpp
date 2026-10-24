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
 *      2026-10-24  rev3  增补 `XmVerify_IntervalContains` 的契约断言（V1-005）：
 *                   成功路径 `cert == XM_CERT_EXACT`、失败路径 `rel` 逐字节未变
 *                   （哨兵填充 + memcmp）、以及 `XmIntervalRelation` 的布局冻结断言
 *                   （`sizeof`=32、`err`@16、`cert`@8、`reserved`@12）。
 *      2026-10-25  rev4  补两条公共入口的**负路径断言与契约断言**（负路径补断言波次）：
 *                   ① `XmVerify_IntervalMul`：出参为空 / `res->structSize` 不匹配 ⇒
 *                      `XM_BAD_PARAM`（失败不写出参）；四个端点积取极值后向外舍入 ⇒
 *                      结果区间包含真值之积 [8, 15]、宽度只许向外膨胀 ≤ 4 ULP；
 *                      依赖性口径（x · x 不得退化为精确集合 [0,1]；x − x 不得退化为
 *                      {0,0}）被有意保留并登记；
 *                   ② `XmVerify_IntervalCos`：出参为空 / `res->structSize` 不匹配 ⇒
 *                      `XM_BAD_PARAM`（失败不写出参）；结果区间包含区间内各点的真值
 *                      余弦（libm 参照）、跨多个单调段时覆盖 [−1, 1] 的全域包络且
 *                      不超出 [−1, 1]
 *                   ⇒ **只改测试 ⇒ 公共 API 签名与 ABI 零漂移**。
 *============================================================================*/
#include "XMath/Verify/Interval.h"

#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Rational.h"

#include <bit>
#include <cfenv>
#include <cmath>
#include <cstddef>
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
        /* V1-005：判定类入口必须带 `XmCert`（03 篇 §8 范式 1 第 3 条 + 范式 9 条件①）
         * ⇒ 成功路径必须写 `rel->cert`，且本入口恒为 EXACT（精确判定，不跨零） */
        c.Check(rel.cert == XM_CERT_EXACT,
                "包含判定是精确判定：cert 必须为 XM_CERT_EXACT（不会返回 INCONCLUSIVE）");

        XmIntervalRelation rel2 = MakeRel();
        XmInterval apart{20.0, 30.0};
        c.Status(XmVerify_IntervalContains(&outer, &apart, &rel2), XM_OK, "包含判定应成功");
        c.Check(rel2.contains == 0u, "inner 不在 outer 内时 contains 应为 0");
        c.Check(rel2.cert == XM_CERT_EXACT,
                "未包含时的判定同样是精确判定：cert 必须为 XM_CERT_EXACT");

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

    /* ── 10. 关系判定容器：布局冻结 + 可判定性 + 失败不写出参（V1-005）──── */
    {
        /* 10.1 布局冻结：`cert` 是**插进去**的字段 ⇒ `sizeof` 与 `err` 的偏移必须
         *       与改前**逐位一致**（改前实测：`sizeof`=32、`err`@16） */
        c.Check(sizeof(XmIntervalRelation) == 32u,
                "XmIntervalRelation 的 sizeof 必须保持 32（ABI 冻结项：不得因插字段而变）");
        c.Check(offsetof(XmIntervalRelation, err) == 16u,
                "XmIntervalRelation 的 err 偏移必须保持 16（ABI 冻结项）");
        c.Check(offsetof(XmIntervalRelation, cert) == 8u,
                "XmIntervalRelation 的 cert 偏移必须是 8（布局冻结项）");
        c.Check(offsetof(XmIntervalRelation, reserved) == 12u,
                "XmIntervalRelation 的 reserved 偏移必须是 12（布局冻结项）");

        /* 10.2 成功路径：cert 必须是 EXACT、reserved 必须被置 0、err 必须是 {0,0} */
        {
            XmInterval outer{0.0, 10.0};
            XmInterval inner{2.0, 3.0};
            XmIntervalRelation rel = MakeRel();
            c.Status(XmVerify_IntervalContains(&outer, &inner, &rel), XM_OK, "包含判定应成功");
            c.Check(rel.cert == XM_CERT_EXACT, "成功路径必须把 cert 写成 XM_CERT_EXACT");
            c.Check(rel.reserved[0] == 0u && rel.reserved[1] == 0u,
                    "成功路径必须把 reserved 全部置 0");
            c.Ulp("关系判定的误差界恒为 0（err.abs）", rel.err.abs, 0.0, 0.0);
            c.Ulp("关系判定的误差界恒为 0（err.rel）", rel.err.rel, 0.0, 0.0);
        }

        /* 10.3 失败路径：`rel` 必须**逐字节未变**（含 `cert` 与 `err`）——
         *       22 篇 §3.1「失败不写出参」；用哨兵值填满整个结构体来抓"写了某个字段" */
        {
            XmInterval good{0.0, 1.0};
            XmInterval bad{2.0, 1.0};       // lo > hi
            XmInterval naniv{std::nan(""), 1.0};

            /* 声明**即初始化**（L013：版本化结构不得局部裸声明）⇒ 用规范写法
             * `MakeRel()`（零初始化 + 显式填版本号）；随后再 memset 成哨兵图案，
             * 让"失败路径写了任何字节"都可被 memcmp 抓到。 */
            XmIntervalRelation rel = MakeRel();
            std::memset(&rel, 0xA5, sizeof rel);
            rel.structSize = static_cast<uint32_t>(sizeof(XmIntervalRelation));
            rel.contains = 0x5Au;
            rel.empty = 0x5Au;
            /* 哨兵取 `XM_CERT_INCONCLUSIVE`：本入口**从不**写这个值（成功路径恒写
             * `XM_CERT_EXACT`）⇒ 失败路径若写了 `cert`（无论写成什么值）都会被
             * memcmp 抓到 ⇒ 断言不会因"恰好写成哨兵值"而漏网。 */
            rel.cert = XM_CERT_INCONCLUSIVE;
            rel.err.abs = 123.5;
            rel.err.rel = 456.5;
            const XmIntervalRelation before = rel;

            c.Status(XmVerify_IntervalContains(&bad, &good, &rel), XM_BAD_PARAM,
                     "lo > hi 的区间应判坏参数");
            c.Check(std::memcmp(&rel, &before, sizeof rel) == 0,
                    "失败路径不得写出参：rel 必须逐字节未变（含 cert）");

            c.Status(XmVerify_IntervalContains(&naniv, &good, &rel), XM_BAD_PARAM,
                     "NaN 端点应判坏参数");
            c.Check(std::memcmp(&rel, &before, sizeof rel) == 0,
                    "失败路径不得写出参：rel 必须逐字节未变（含 cert）");

            c.Status(XmVerify_IntervalContains(&good, &good, nullptr), XM_BAD_PARAM,
                     "空关系出参应判坏参数");

            XmIntervalRelation badsize = before;
            badsize.structSize = static_cast<uint32_t>(sizeof(XmIntervalRelation)) + 4u;
            const XmIntervalRelation badbefore = badsize;
            c.Status(XmVerify_IntervalContains(&good, &good, &badsize), XM_BAD_PARAM,
                     "structSize 不匹配应判坏参数");
            c.Check(std::memcmp(&badsize, &badbefore, sizeof badsize) == 0,
                    "structSize 不匹配时不得写出参：rel 必须逐字节未变");
        }
    }

    /* ── 11. 区间乘法：负路径 + 端点积极值 + 依赖性口径 ─────────────────── */
    {
        XmInterval a{2.0, 3.0};
        XmInterval b{4.0, 5.0};
        XmInterval out{3.0, 4.0};
        XmCertResult res = MakeRes();

        /* 11.1 负路径（照 9 号块的现成写法）：出参为空 / `res->structSize` 不匹配
         *       ⇒ `XM_BAD_PARAM`，且失败路径**不写出参**（22 篇 §3.1） */
        c.Status(XmVerify_IntervalMul(nullptr, &b, &out, &res), XM_BAD_PARAM,
                 "区间乘法：空操作数应判坏参数");
        c.Status(XmVerify_IntervalMul(&a, nullptr, &out, &res), XM_BAD_PARAM,
                 "区间乘法：空操作数应判坏参数");
        c.Status(XmVerify_IntervalMul(&a, &b, nullptr, &res), XM_BAD_PARAM,
                 "区间乘法：空出参应判坏参数");
        c.Status(XmVerify_IntervalMul(&a, &b, &out, nullptr), XM_BAD_PARAM,
                 "区间乘法：空结果容器应判坏参数");
        XmCertResult bad = MakeRes();
        bad.structSize = static_cast<uint32_t>(sizeof(XmCertResult)) + 4u;
        c.Status(XmVerify_IntervalMul(&a, &b, &out, &bad), XM_BAD_PARAM,
                 "区间乘法：structSize 不匹配应判坏参数");
        c.Ulp("区间乘法：失败路径不得写出参（下端点）", out.lo, 3.0, 0.0);
        c.Ulp("区间乘法：失败路径不得写出参（上端点）", out.hi, 4.0, 0.0);

        /* 11.2 行为契约：四个端点积取极值后向外舍入 ⇒ 结果区间包含真值之积
         *       （`[2,3] × [4,5]` 的四个端点积 = 8 / 10 / 12 / 15 ⇒ 极值 [8, 15]，
         *        而真值之积的范围恰为 [8, 15]） */
        XmInterval prod{0.0, 0.0};
        XmCertResult pres = MakeRes();
        c.Status(XmVerify_IntervalMul(&a, &b, &prod, &pres), XM_OK, "区间乘法应成功");
        c.Check(prod.lo <= 8.0, "区间乘法：下界不得高于四个端点积的最小值（8）");
        c.Check(prod.hi >= 15.0, "区间乘法：上界不得低于四个端点积的最大值（15）");
        c.Check((prod.lo <= 8.0) && (prod.hi >= 15.0),
                "区间乘法：结果区间必须包含真值之积 [8, 15]");
        const double trueWidth = 15.0 - 8.0;
        const double gotWidth = prod.hi - prod.lo;
        c.Check(gotWidth <= trueWidth + 4.0 * Xm_UlpSize(prod.hi),
                "区间乘法：区间宽度超出真实宽度 + 4 ULP（向外舍入的膨胀必须受限）");
        c.Check(gotWidth >= trueWidth, "区间乘法：区间宽度不得小于真实宽度（不得过紧）");
        c.Check(pres.certified == 1u, "区间乘法的界必须是可证界");

        /* 11.3 依赖性口径（`Interval.h` 盒式头「依赖问题必须诚实登记」+ 头内
         *       §4.5 第 1 条的明文）：**同一变量的两次出现被当成相互独立** ⇒
         *       结果区间**不是**精确答案。`x · x`（x ∈ [−1, 1]）的真值之积集合是
         *       [0, 1]，而四个端点积给出的是 [−1, 1] ⇒ 依赖性把结果**放宽**了
         *       （这是区间算术的固有性质，不是缺陷）⇒ 断言它仍存在。 */
        XmInterval sym{-1.0, 1.0};
        XmInterval symOut{0.0, 0.0};
        XmCertResult symRes = MakeRes();
        c.Status(XmVerify_IntervalMul(&sym, &sym, &symOut, &symRes), XM_OK,
                 "区间乘法：x · x 应成功");
        c.Check((symOut.lo <= 0.0) && (symOut.hi >= 1.0),
                "区间乘法：x · x 的结果区间必须包含真值之积 [0, 1]");
        c.Check(symOut.lo < 0.0,
                "区间乘法：x · x 的结果不得退化为精确集合 [0,1]（依赖性必须被有意保留）");
        c.Check((symOut.hi >= 1.0) && (symOut.hi <= 1.0000000001),
                "区间乘法：x · x 的上界仍被四个端点积的极值约束在 1 附近（只允许向外舍入）");

        /* 11.4 依赖性口径的**原句**对照（`Interval.h` 的 `XmVerify_IntervalSub`
         *       的 `@note` 明文登记）：`x − x` 的结果区间**不是** {0, 0} 而是
         *       [−r, r] ⇒ 此处复述断言一次（4 号块之外的依赖性登记锚点）。 */
        XmInterval same{1.0, 2.0};
        XmInterval subOut{0.0, 0.0};
        XmCertResult subRes = MakeRes();
        c.Status(XmVerify_IntervalSub(&same, &same, &subOut, &subRes), XM_OK,
                 "区间减法：x − x 应成功");
        c.Check(!(IsZeroBit(subOut.lo) && IsZeroBit(subOut.hi)),
                "x − x 的结果区间不得退化为 {0,0}（依赖性口径，头内明文登记）");
        c.Check(subOut.lo < 0.0 && subOut.hi > 0.0,
                "x − x 的结果区间应跨零（依赖性口径的 [−r, r] 形态）");
    }

    /* ── 12. 区间余弦：负路径 + 单调段分裂的包络 ─────────────────────────── */
    {
        /* 12.1 负路径（照 9 号块的现成写法） */
        XmInterval a{0.0, 6.5};        /* 跨越 2π（约 6.283）⇒ 含多个单调段 */
        XmInterval out{3.0, 4.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_IntervalCos(nullptr, &out, &res), XM_BAD_PARAM,
                 "区间余弦：空操作数应判坏参数");
        c.Status(XmVerify_IntervalCos(&a, nullptr, &res), XM_BAD_PARAM,
                 "区间余弦：空出参应判坏参数");
        c.Status(XmVerify_IntervalCos(&a, &out, nullptr), XM_BAD_PARAM,
                 "区间余弦：空结果容器应判坏参数");
        XmCertResult bad = MakeRes();
        bad.structSize = static_cast<uint32_t>(sizeof(XmCertResult)) + 4u;
        c.Status(XmVerify_IntervalCos(&a, &out, &bad), XM_BAD_PARAM,
                 "区间余弦：structSize 不匹配应判坏参数");
        c.Ulp("区间余弦：失败路径不得写出参（下端点）", out.lo, 3.0, 0.0);
        c.Ulp("区间余弦：失败路径不得写出参（上端点）", out.hi, 4.0, 0.0);

        /* 12.2 行为契约：结果区间**包含真值余弦**（libm 参照：区间内若干点的真值
         *       必须落在结果区间内） */
        XmInterval cosOut{0.0, 0.0};
        XmCertResult cosRes = MakeRes();
        c.Status(XmVerify_IntervalCos(&a, &cosOut, &cosRes), XM_OK, "区间余弦应成功");
        const double samples[] = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 6.5};
        bool allInside = true;
        for (double x : samples) {
            const double truth = std::cos(x);
            if (!((truth >= cosOut.lo) && (truth <= cosOut.hi))) {
                allInside = false;
            }
        }
        c.Check(allInside, "区间余弦：结果区间必须包含区间内各点的真值余弦");
        c.Check(cosRes.certified == 1u, "区间余弦的界必须是可证界");

        /* 12.3 余弦**非单调** ⇒ 按 2π 分裂单调段后逐段取端点包络：`cos` 在
         *       [0, 6.5] 上取遍 ±1（0 与 2π 处取 +1、π 处取 −1）⇒ 包络必须覆盖
         *       [−1, 1] 的全域（若实现把 cos 当成单调函数、只取整段端点，得到的是
         *       [cos 6.5, cos 0] ≈ [0.977, 1] ⇒ 这条断言当场转红） */
        c.Check((cosOut.lo <= -1.0) && (cosOut.hi >= 1.0),
                "区间余弦：跨越多个单调段的区间必须覆盖 [-1, 1] 的全域包络");
        /* |cos| <= 1 是数学事实 ⇒ 包络不得超出 [-1, 1]（只允许向外舍入的一格） */
        c.Check((cosOut.lo >= -1.0000000001) && (cosOut.hi <= 1.0000000001),
                "区间余弦：包络不得超出 [-1, 1]（|cos| <= 1 是数学事实）");
    }

    return c.Report("VerifyInterval");
}
