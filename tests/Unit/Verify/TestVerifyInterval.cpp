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
 *      2026-10-25  rev5  新增第 15 节：**退化标志 `degraded` 的契约锚**（28 篇
 *                   D-107）——① `XmCertResult` 的**布局冻结**断言（`sizeof`=40、
 *                   `degraded`@15、`reserved`@16、`workBits`@18、`reserved2`@20、
 *                   `err`@24、`reserved` 2 字节）；② 区间族**每个**带
 *                   `XmCertResult` 出参的公共入口都构造一次调用，断言 `degraded`
 *                   与该入口的语义一致（退化入口必须为 1、非退化入口必须为 0）；
 *                   ③ 退化路径两条都被钉住（分裂点超上限 ⇒ 平凡界；分裂点归属
 *                   不可判定 ⇒ 保守并入）；④ 值域兜底（degraded ∈ {0,1}）。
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

    /* ── 13. 区间三角包络：**真值包含性**（28 篇 D-102 的硬约束） ────────────
     *
     *  口径：参照点 = **高精度真值** —— 用 `fractions.Fraction` 的**精确有理数
     *        算术**算（Machin 公式求 π + 泰勒级数 + 交错级数首项余项界 ⇒ 级数
     *        误差 <= 1.8e−141，**远低于**双精度分辨率）⇒ 参照值与真值之差**只**
     *        来自「双精度舍入」（<= 0.5 ULP）⇒ 断言用 **2 ULP** 余量吸收它。
     *        （生成脚本：`build/wave/W-N5e/oracle.py`；表值逐个粘贴，勿手改。）
     *  纪律：**不许**为了让断言变绿而放宽容差 —— 余量只吸收「参照值的双精度
     *        舍入」；任何实现缺陷（漏极值点 / 归约错误 / 分裂点归属错判）产生
     *        的偏差都是 **O(1) 量级** ⇒ 必红。
     *  为什么必须先立这组断言（D-102 ③）：收紧的收益是「更紧」，代价是「可能
     *        不含真值」⇒ 没有这组断言就无法判断收紧是否安全 ⇒ 故本组断言**先**
     *        立、**先**跑过（收紧前全绿），收紧后**复跑**（必须仍全绿）。 */
    {
        struct TrigCase {
            const char* name;
            double lo;
            double hi;
        };
        const TrigCase tcases[] = {
            {"窄区间（单单调段内）", 0.1, 0.2},
            {"跨 2π（多周期）", 0.0, 7.0},
            {"负数多周期", -7.0, -0.5},
            {"负数窄区间", -3.2, -3.0},
            {"跨奇数 π（正弦零点）", 3.0, 3.3},
            {"跨 π/2（正弦极大点）", 1.4, 1.7},
            {"跨 3π/2（正弦极小点）", 4.6, 4.8},
            {"跨 π（余弦极小点）", 2.9, 3.4},
            {"|x| 较大（归约误差增长）", 1000.0, 1000.5},
            {"宽区间（|x| 大，真值本身即 ±1）", 12860.0, 12870.0},
            {"超段数上限（诚实降级）", 20000.0, 40000.0},
            {"π/2 邻域（分裂点归属不可判定）", 1.5707963267948966 - 1.0e-13, 1.5707963267948966},
            {"π 邻域（余弦极值，归属不可判定）", 3.141592653589793 - 1.0e-13, 3.141592653589793},
            {"单调段内的极窄区间", 0.5, 0.5000000000000001},
        };
        struct TrigRef {
            double x;
            double sinVal;
            double cosVal;
        };
        /* 高精度参照点表（`fractions.Fraction` 精确有理数算术生成；勿手改） */
        static const TrigRef kTrigRefs[] = {
            {0.10000000000000001, 0.099833416646828155, 0.99500416527802582},
            {0.14999999999999999, 0.14943813247359922, 0.98877107793604224},
            {0.20000000000000001, 0.19866933079506122, 0.98006657784124163},
            {0, 0, 1},
            {1.5707963267948966, 1, 6.123233995736766e-17},
            {3.1415926535897931, 1.2246467991473532e-16, -1},
            {4.7123889803846897, -1, -1.8369701987210297e-16},
            {6.2831853071795862, -2.4492935982947064e-16, 1},
            {7, 0.65698659871878906, 0.7539022543433046},
            {-7, -0.65698659871878906, 0.7539022543433046},
            {-4.7123889803846897, 1, -1.8369701987210297e-16},
            {-3.1415926535897931, -1.2246467991473532e-16, -1},
            {-1.5707963267948966, -1, 6.123233995736766e-17},
            {-0.5, -0.47942553860420301, 0.87758256189037276},
            {-3.2000000000000002, 0.058374143427580086, -0.99829477579475312},
            {-3.1000000000000001, -0.041580662433290491, -0.99913515027327948},
            {-3, -0.14112000805986721, -0.98999249660044542},
            {3, 0.14112000805986721, -0.98999249660044542},
            {3.2999999999999998, -0.15774569414324821, -0.98747976990886488},
            {1.3999999999999999, 0.98544972998846014, 0.16996714290024104},
            {1.7, 0.99166481045246857, -0.12884449429552464},
            {4.5999999999999996, -0.99369100363346441, -0.11215252693505487},
            {4.7999999999999998, -0.99616460883584068, 0.087498983439446398},
            {2.8999999999999999, 0.23924932921398243, -0.97095816514959055},
            {3.3999999999999999, -0.25554110202683122, -0.96679819257946109},
            {1000, 0.82687954053200252, 0.56237907629070294},
            {1000.25, 0.94030866815606917, 0.34032280057404229},
            {1000.5, 0.99527395710521349, 0.09710690144438526},
            {12860, -0.99400786054754398, -0.1093086143434925},
            {12865, -0.17714375836677587, -0.98418498711964375},
            {12870, 0.89350988926856534, -0.44904351434941819},
            {20000, 0.58198476199429494, 0.81319969060892039},
            {30000, -0.80266544186737399, -0.59642953350069217},
            {40000, 0.94653965678573371, 0.32258747361288764},
            {1.5707963267947966, 1, 9.9981304556221456e-14},
            {1.5707963267948466, 1, 5.0021268448089412e-14},
            {1.5707963267948866, 1, 1.0053239561583776e-14},
            {3.1415926535896932, 1.0004253689617882e-13, -1},
            {3.1415926535897429, 5.0304545392971811e-14, -1},
            {3.1415926535897829, 1.0336516506466175e-14, -1},
            {0.5, 0.47942553860420301, 0.87758256189037276},
            {0.50000000000000011, 0.47942553860420312, 0.87758256189037265},
        };

        int nPoints = 0;
        int nViolations = 0;
        for (const TrigCase& tc : tcases) {
            XmInterval in{tc.lo, tc.hi};
            XmInterval sout{0.0, 0.0};
            XmInterval cout{0.0, 0.0};
            XmCertResult sres = MakeRes();
            XmCertResult cres = MakeRes();
            c.Status(XmVerify_IntervalSin(&in, &sout, &sres), XM_OK, "区间正弦应成功");
            c.Status(XmVerify_IntervalCos(&in, &cout, &cres), XM_OK, "区间余弦应成功");
            for (const TrigRef& ref : kTrigRefs) {
                if ((ref.x < tc.lo) || (ref.x > tc.hi)) {
                    continue;
                }
                const double sSlack = 2.0 * Xm_UlpSize(ref.sinVal);
                const double cSlack = 2.0 * Xm_UlpSize(ref.cosVal);
                const bool sinOk =
                    (ref.sinVal + sSlack >= sout.lo) && (ref.sinVal - sSlack <= sout.hi);
                const bool cosOk =
                    (ref.cosVal + cSlack >= cout.lo) && (ref.cosVal - cSlack <= cout.hi);
                c.Check(sinOk, "区间正弦的包络必须包含区间内各点的真值（D-102 硬约束）");
                c.Check(cosOk, "区间余弦的包络必须包含区间内各点的真值（D-102 硬约束）");
                ++nPoints;
                if (!sinOk || !cosOk) {
                    ++nViolations;
                }
            }
        }
        /* 防空跑：样本点数量被钉死（覆盖一旦缩水 ⇒ 这里当场转红） */
        c.Check(nPoints == 82, "真值包含性断言必须覆盖到全部 82 个（输入组 × 样本点）");
        c.Check(nViolations == 0, "真值包含性不得有违例（D-102 硬约束）");
    }

    /* ── 14. 「退化 vs 真算」必须**可分辨**（28 篇 D-102 ① 的核心诉求） ────────
     *
     *  契约：调用方必须能分辨「算得紧」与「退回平凡界」⇒ 窄区间的包络宽度必须
     *  **显著窄于**平凡界的 2.0 ⇒ 否则本层没有履行公共头承诺的机制。
     *  ★ **红绿自证**：本组断言在**收紧前必然转红**（修前公共输出恒为 [-1,1]，
     *    宽度恒 = 2.0）⇒ 收紧后转绿 ⇒ 二者合起来就是「承诺已兑现」的机械证据。 */
    {
        /* 14.1 窄区间 [0.1, 0.2]：真值正弦落在 [0.0998, 0.1987] ⇒ 宽度 ≈ 0.0988
         *       ⇒ 若实现退回平凡界，宽度会是 2.0 ⇒ 断言当场转红 */
        XmInterval in{0.1, 0.2};
        XmInterval sout{0.0, 0.0};
        XmInterval cout{0.0, 0.0};
        XmCertResult sres = MakeRes();
        XmCertResult cres = MakeRes();
        c.Status(XmVerify_IntervalSin(&in, &sout, &sres), XM_OK, "区间正弦应成功");
        c.Status(XmVerify_IntervalCos(&in, &cout, &cres), XM_OK, "区间余弦应成功");
        c.Check((sout.hi - sout.lo) < 0.2,
                "窄区间的正弦包络必须显著窄于平凡界 [-1,1]（退化 vs 真算可分辨）");
        c.Check((cout.hi - cout.lo) < 0.2,
                "窄区间的余弦包络必须显著窄于平凡界 [-1,1]（退化 vs 真算可分辨）");
        /* 14.2 紧致（不只是"窄"，还要"不多余"）：包络应恰是端点值的凸包
         *       （[0.1,0.2] 内无分裂点 ⇒ 凸包 = 端点值） */
        c.Near("窄区间正弦包络下界应贴近 sin(0.1)", sout.lo, std::sin(0.1), 1.0e-14,
               "容差 = 1e-14：自研级数 + 有向舍入（每步 1 ULP）的包围宽度量级 ~1e-15；"
               "libm 参照自身的舍入 <= 0.5 ULP");
        c.Near("窄区间正弦包络上界应贴近 sin(0.2)", sout.hi, std::sin(0.2), 1.0e-14,
               "容差 = 1e-14：自研级数 + 有向舍入（每步 1 ULP）的包围宽度量级 ~1e-15；"
               "libm 参照自身的舍入 <= 0.5 ULP");
        c.Near("窄区间余弦包络下界应贴近 cos(0.2)", cout.lo, std::cos(0.2), 1.0e-14,
               "容差 = 1e-14：自研级数 + 有向舍入（每步 1 ULP）的包围宽度量级 ~1e-15；"
               "libm 参照自身的舍入 <= 0.5 ULP");
        c.Near("窄区间余弦包络上界应贴近 cos(0.1)", cout.hi, std::cos(0.1), 1.0e-14,
               "容差 = 1e-14：自研级数 + 有向舍入（每步 1 ULP）的包围宽度量级 ~1e-15；"
               "libm 参照自身的舍入 <= 0.5 ULP");

        /* 14.3 段内极值点必须被取到：sin 在 [1.4,1.7] 上取到 +1（π/2 在区间内）
         *       ⇒ 上界必须 >= 1；cos 在 [2.9,3.4] 上取到 −1（π 在区间内）
         *       ⇒ 下界必须 <= −1（若实现只在整段端点取包络 ⇒ 这两条当场转红） */
        XmInterval fin{1.4, 1.7};
        XmInterval fsout{0.0, 0.0};
        XmCertResult fres = MakeRes();
        c.Status(XmVerify_IntervalSin(&fin, &fsout, &fres), XM_OK, "区间正弦应成功");
        c.Check(fsout.hi >= 1.0, "跨极值点的正弦包络必须覆盖 +1（段内极值点必须被取到）");
        XmInterval hin{2.9, 3.4};
        XmInterval hcout{0.0, 0.0};
        XmCertResult hres = MakeRes();
        c.Status(XmVerify_IntervalCos(&hin, &hcout, &hres), XM_OK, "区间余弦应成功");
        c.Check(hcout.lo <= -1.0, "跨极值点的余弦包络必须覆盖 −1（段内极值点必须被取到）");

        /* 14.4 诚实降级：宽度超段数上限 ⇒ 退回数学上确凿的平凡界 [-1,1]
         *       （|sin| <= 1 是事实 ⇒ 平凡界永远正确；本条钉住"宁可宽，不可错"） */
        XmInterval big{20000.0, 40000.0};
        XmInterval bsout{0.0, 0.0};
        XmCertResult bres = MakeRes();
        c.Status(XmVerify_IntervalSin(&big, &bsout, &bres), XM_OK, "区间正弦应成功");
        c.Check((bsout.hi - bsout.lo) >= 1.999,
                "超段数上限时必须诚实降级为平凡界 [-1,1]（宁可宽，不可错）");
    }

    /* ── 15. 退化标志 `degraded`（28 篇 D-107）：布局冻结 + 全入口显式置位锚 ──
     *
     *  契约（`include/XMath/Verify/Contract.h` 的 `XmCertResult.degraded`）：
     *    · `1` = 本次结果**由兜底/退化路径产出**（平凡界 `[-1,1]`；或分裂点归属
     *      **不可判定**时的保守并入）⇒ 结果**仍然包含真值**（不会给错值），但
     *      **不携带真包络信息** ⇒ 调用方据此判断「结果可信但很宽」；
     *    · `0` = 真包络路径产出。
     *  ★ **本组断言是「没有入口漏置」的机械锚**：对**每个**带 `XmCertResult` 出参的
     *    区间族公共入口构造一次调用，断言 `degraded` 与**该入口的语义一致**
     *    （退化入口必须为 1、非退化入口必须为 0）⇒ ⇒ 「漏置 ⇒ 调用方读到未定义值
     *    ⇒ 标志随机翻转」这条风险被断言钉死（球族与认证族各自的锚在
     *    `TestVerifyBall.cpp` / `TestVerifyCertify.cpp`）。
     *  ★ **红绿自证**：把实现回退（`WriteCertResult` 一律写 0，即"旧行为"）⇒
     *    本组"必须为 1"的断言**全部转红** ⇒ 复原后全绿 ⇒ 断言有咬合力。 */
    {
        /* 15.1 布局冻结：`degraded` 是从 `reserved[3]` 里**拆出来**的 ⇒ `sizeof`
         *       与**所有**字段 offset 必须与改前**逐字相同**（改前实测：`sizeof`=40、
         *       `err`@24、`workBits`@18、`reserved2`@20）⇒ 只有 `reserved` 的**字节数**
         *       从 3 变 2。 */
        c.Check(sizeof(XmCertResult) == 40u,
                "XmCertResult 的 sizeof 必须保持 40（ABI 冻结项：degraded 取自 reserved[3]）");
        c.Check(offsetof(XmCertResult, degraded) == 15u,
                "XmCertResult 的 degraded 偏移必须是 15（ABI 冻结项）");
        c.Check(offsetof(XmCertResult, reserved) == 16u,
                "XmCertResult 的 reserved 偏移必须是 16（ABI 冻结项）");
        c.Check(offsetof(XmCertResult, workBits) == 18u,
                "XmCertResult 的 workBits 偏移必须是 18（ABI 冻结项）");
        c.Check(offsetof(XmCertResult, reserved2) == 20u,
                "XmCertResult 的 reserved2 偏移必须是 20（ABI 冻结项）");
        c.Check(offsetof(XmCertResult, err) == 24u,
                "XmCertResult 的 err 偏移必须是 24（ABI 冻结项）");
        c.Check(sizeof(((XmCertResult*)nullptr)->reserved) == 2u,
                "XmCertResult 的 reserved 必须是 2 字节（degraded 从 reserved[3] 拆出）");

        /* 15.2 区间族的**非退化**入口：`degraded` 必须恒为 0 */
        uint8_t degOr = 0u;
        {
            XmInterval a{1.0, 2.0};
            XmInterval b{3.5, 4.25};
            XmInterval out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_IntervalAdd(&a, &b, &out, &res), XM_OK, "区间加法应成功");
            degOr |= res.degraded;
            c.Check(res.degraded == 0u, "区间加法：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res2 = MakeRes();
            c.Status(XmVerify_IntervalSub(&a, &b, &out, &res2), XM_OK, "区间减法应成功");
            degOr |= res2.degraded;
            c.Check(res2.degraded == 0u, "区间减法：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res3 = MakeRes();
            c.Status(XmVerify_IntervalMul(&a, &b, &out, &res3), XM_OK, "区间乘法应成功");
            degOr |= res3.degraded;
            c.Check(res3.degraded == 0u, "区间乘法：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res4 = MakeRes();
            c.Status(XmVerify_IntervalDiv(&a, &b, &out, &res4), XM_OK, "区间除法应成功");
            degOr |= res4.degraded;
            c.Check(res4.degraded == 0u, "区间除法：无兜底路径 ⇒ degraded 必须为 0");

            XmInterval sq{4.0, 9.0};
            XmCertResult res5 = MakeRes();
            c.Status(XmVerify_IntervalSqrt(&sq, &out, &res5), XM_OK, "区间平方根应成功");
            degOr |= res5.degraded;
            c.Check(res5.degraded == 0u, "区间平方根：无兜底路径 ⇒ degraded 必须为 0");

            XmInterval e{0.5, 1.5};
            XmCertResult res6 = MakeRes();
            c.Status(XmVerify_IntervalExp(&e, &out, &res6), XM_OK, "区间指数应成功");
            degOr |= res6.degraded;
            c.Check(res6.degraded == 0u, "区间指数：无兜底路径 ⇒ degraded 必须为 0");

            XmInterval g{1.0, 4.0};
            XmCertResult res7 = MakeRes();
            c.Status(XmVerify_IntervalLog(&g, &out, &res7), XM_OK, "区间对数应成功");
            degOr |= res7.degraded;
            c.Check(res7.degraded == 0u, "区间对数：无兜底路径 ⇒ degraded 必须为 0");

            /* 窄区间（真包络路径）：正弦 / 余弦都必须是 0 */
            XmInterval narrow{0.1, 0.2};
            XmCertResult res8 = MakeRes();
            c.Status(XmVerify_IntervalSin(&narrow, &out, &res8), XM_OK, "区间正弦应成功");
            degOr |= res8.degraded;
            c.Check(res8.degraded == 0u, "区间正弦（窄区间，真包络路径）⇒ degraded 必须为 0");

            XmCertResult res9 = MakeRes();
            c.Status(XmVerify_IntervalCos(&narrow, &out, &res9), XM_OK, "区间余弦应成功");
            degOr |= res9.degraded;
            c.Check(res9.degraded == 0u, "区间余弦（窄区间，真包络路径）⇒ degraded 必须为 0");

            XmCertResult res10 = MakeRes();
            c.Status(XmVerify_IntervalIntersect(&a, &b, &out, &res10), XM_OK, "区间交集应成功");
            degOr |= res10.degraded;
            c.Check(res10.degraded == 0u, "区间交集：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res11 = MakeRes();
            c.Status(XmVerify_IntervalHull(&a, &b, &out, &res11), XM_OK, "区间包络应成功");
            degOr |= res11.degraded;
            c.Check(res11.degraded == 0u, "区间包络：无兜底路径 ⇒ degraded 必须为 0");
        }

        /* 15.3 **不可用结果**（`empty == 1`）不是"兜底" ⇒ degraded 仍为 0
         *       （调用方靠 `empty` 判读"没有结果"，不靠 `degraded`） */
        {
            XmInterval withZero{-1.0, 1.0};
            XmInterval out{5.0, 6.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_IntervalDiv(&out, &withZero, &out, &res), XM_OK,
                     "除数含 0 不是失败（应返回 XM_OK）");
            degOr |= res.degraded;
            c.Check(res.empty == 1u, "除数含 0 时结果必须标记为不可用");
            c.Check(res.degraded == 0u,
                    "区间除法（除数含 0 ⇒ 无结果）⇒ degraded 必须为 0（不是兜底）");

            XmInterval neg{-4.0, -1.0};
            XmCertResult res2 = MakeRes();
            c.Status(XmVerify_IntervalSqrt(&neg, &out, &res2), XM_OK, "负区间的平方根不是失败");
            degOr |= res2.degraded;
            c.Check(res2.empty == 1u, "负区间的平方根必须标记为不可用");
            c.Check(res2.degraded == 0u,
                    "区间平方根（区间含负数 ⇒ 无结果）⇒ degraded 必须为 0（不是兜底）");

            XmInterval withNeg{-1.0, 4.0};
            XmCertResult res3 = MakeRes();
            c.Status(XmVerify_IntervalLog(&withNeg, &out, &res3), XM_OK, "含非正数的对数不是失败");
            degOr |= res3.degraded;
            c.Check(res3.empty == 1u, "含非正数的对数必须标记为不可用");
            c.Check(res3.degraded == 0u,
                    "区间对数（区间含非正数 ⇒ 无结果）⇒ degraded 必须为 0（不是兜底）");
        }

        /* 15.4 区间族的**退化**入口：必须为 1
         *       ① 分裂点超上限 ⇒ 退回平凡界 `[-1,1]`；
         *       ② π 的带界宽度导致分裂点归属**不可判定** ⇒ 保守并入 ±1。 */
        {
            /* ① 段数超上限（诚实降级为平凡界） */
            XmInterval big{20000.0, 40000.0};
            XmInterval out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_IntervalSin(&big, &out, &res), XM_OK, "区间正弦应成功");
            degOr |= res.degraded;
            c.Check(res.degraded == 1u,
                    "区间正弦（分裂点超上限 ⇒ 退回平凡界）⇒ degraded 必须为 1");

            XmCertResult res2 = MakeRes();
            c.Status(XmVerify_IntervalCos(&big, &out, &res2), XM_OK, "区间余弦应成功");
            degOr |= res2.degraded;
            c.Check(res2.degraded == 1u,
                    "区间余弦（分裂点超上限 ⇒ 退回平凡界）⇒ degraded 必须为 1");

            /* ② 归属不可判定：区间端点**贴着**一个分裂点 ⇒ 该分裂点的带界位置与
             *    区间边相交 ⇒ 「是否落在区间内」不可判定 ⇒ 保守并入 ±1 ⇒ 兜底。
             *    （π/2 与 π 的双精度最近值取自 16 篇 §7.9 的同一组用例） */
            XmInterval nearHalfPi{1.5707963267948966 - 1.0e-13, 1.5707963267948966};
            XmCertResult res3 = MakeRes();
            c.Status(XmVerify_IntervalSin(&nearHalfPi, &out, &res3), XM_OK, "区间正弦应成功");
            degOr |= res3.degraded;
            c.Check(res3.degraded == 1u,
                    "区间正弦（分裂点归属不可判定 ⇒ 保守并入）⇒ degraded 必须为 1");

            XmInterval nearPi{3.141592653589793 - 1.0e-13, 3.141592653589793};
            XmCertResult res4 = MakeRes();
            c.Status(XmVerify_IntervalCos(&nearPi, &out, &res4), XM_OK, "区间余弦应成功");
            degOr |= res4.degraded;
            c.Check(res4.degraded == 1u,
                    "区间余弦（分裂点归属不可判定 ⇒ 保守并入）⇒ degraded 必须为 1");
        }

        /* 15.5 值域兜底：所有入口写出的 `degraded` 都必须落在 {0, 1}
         *       （若某条路径漏置 ⇒ 会读到未定义值 ⇒ 该断言转红）。 */
        c.Check(degOr <= 1u, "所有区间族入口写出的 degraded 都必须落在 {0,1}（不得是未定义值）");
    }

    return c.Report("VerifyInterval");
}
