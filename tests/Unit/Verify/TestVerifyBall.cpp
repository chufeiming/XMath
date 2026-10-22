/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestVerifyBall.cpp
 *  模块:   tests/Unit/Verify（横切-V 可验证计算） / 球算术套件
 *  职责:   球算术的包含语义、可判定零/号判据与负路径断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **"球包含真值"必须用独立 oracle 验证，不能自证**：本文件用 L0-Arith 的
 *      **精确有理数**把被测球的球心与半径换成精确值，再与真值的精确有理数做
 *      **精确比较**（|真值 − 球心| <= 半径）⇒ 判据本身不含任何浮点误差 ⇒
 *      "半径过紧"这类缺陷**不可能**靠容差糊过去。
 *
 *      **"半径不得过紧"是单侧断言**（16 篇 §6 锚点 2）：用精确有理数算出该运算
 *      **必需的最小半径**，断言被测半径 >= 它 ⇒ 只抓"过紧"，不因"过松"报错
 *      （过松是允许的：区间/球算术只承诺包含真值）。
 *
 *      **硬约束必须有断言钉死**：球算术的超越函数必须**自研**（02 篇 O-1205）——
 *      本文件扫描 `src/Verify/` 的全部源文件，断言其中**不出现**对
 *      `XMath/Special/` 下任何头的包含（调用 L7 会形成 `L7 → Verify → L7` 的环）。
 *
 *      **INCONCLUSIVE 必须被显式断言**（03 篇 §4.1）：跨零的球必须返回
 *      `XM_CERT_INCONCLUSIVE` + `XM_SIGN_ANY`，**禁止**用球心符号冒充真值符号。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Verify 公共头、Arith 公共头
 *  导出:   XmTest_VerifyBall_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-22  rev2  填充真实断言（W3-V01：横切-V 可验证计算层首批）
 *============================================================================*/
#include "XMath/Verify/Ball.h"

#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Rational.h"

#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>

#include "Framework/Assert.h"
#include "Framework/Case.h"

namespace {

/// 位型判零（22 篇 §4：禁浮点 `==` 作逻辑判断）
bool IsZeroBit(double x)
{
    return (std::bit_cast<uint64_t>(x) & 0x7FFFFFFFFFFFFFFFULL) == 0ULL;
}

/// 测试侧的独立 oracle：double → **精确**有理数（x = m·2^e，无任何舍入）
/// @note 与被测层的实现同法但**独立实现**（oracle 不能是被测对象自己）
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

/// 球是否包含精确有理数 r（**精确**比较：|r − 球心| <= 半径）
bool BallContains(const XmBall& b, const XmRational r)
{
    XmRational rc = nullptr;
    XmRational rr = nullptr;
    XmRational diff = nullptr;
    XmRational mag = nullptr;
    bool ok = false;
    if ((ToExact(b.center, &rc) == XM_OK) && (ToExact(b.radius, &rr) == XM_OK) &&
        (XmRational_Sub(r, rc, &diff) == XM_OK) && (XmRational_Abs(diff, &mag) == XM_OK)) {
        int32_t sign = 0;
        if (XmRational_Cmp(mag, rr, &sign) == XM_OK) {
            ok = (sign <= 0);
        }
    }
    XmRational_Release(rc);
    XmRational_Release(rr);
    XmRational_Release(diff);
    XmRational_Release(mag);
    return ok;
}

/// 乘积的绝对值 |a·b|（测试辅助）
XmRational AbsProdExact(const XmRational a, const XmRational b)
{
    XmRational prod = nullptr;
    XmRational mag = nullptr;
    if (XmRational_Mul(a, b, &prod) != XM_OK) {
        return nullptr;
    }
    const bool ok = (XmRational_Abs(prod, &mag) == XM_OK);
    XmRational_Release(prod);
    return ok ? mag : nullptr;
}

/// 构造一份"已填好版本号"的结果容器
XmCertResult MakeRes()
{
    XmCertResult res;
    std::memset(&res, 0, sizeof res);
    res.structSize = static_cast<uint32_t>(sizeof(XmCertResult));
    return res;
}

/// 扫描层内源文件，断言其中不出现对 `XMath/Special/` 下任何头的**包含指令**
/// @return 命中的文件数（应为 0）
/// @note **只认包含指令，不认正文里的路径字面**：设计说明与注释里出现
///       `XMath/Special/` 是**正常叙述**（说明"为什么不得依赖 L7"）⇒ 若按字面
///       扫描，注释本身就会把这条断言变成永假。真正的依赖只可能由
///       `#include "XMath/Special/…"` 或 `#include <XMath/Special/…>` 引入 ⇒
///       扫描这两种包含形式即可，且不会误伤叙述。
int ScanForSpecialInclude()
{
    const std::filesystem::path dir =
        std::filesystem::path(std::string(XM_TEST_SOURCE_ROOT)) / "src" / "Verify";
    int hits = 0;
    std::error_code ec;
    if (!std::filesystem::is_directory(dir, ec)) {
        return -1;
    }
    for (const auto& entry : std::filesystem::recursive_directory_iterator(dir, ec)) {
        if (!entry.is_regular_file()) {
            continue;
        }
        const std::string ext = entry.path().extension().string();
        if ((ext != ".cpp") && (ext != ".h") && (ext != ".hpp")) {
            continue;
        }
        std::ifstream in(entry.path(), std::ios::binary);
        if (!in) {
            continue;
        }
        const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        if ((text.find("#include \"XMath/Special/") != std::string::npos) ||
            (text.find("#include <XMath/Special/") != std::string::npos)) {
            ++hits;
        }
    }
    return hits;
}

/// 断言：球算术的超越函数是**自研**的（源码里没有对 L7 的包含）
void CheckNoSpecialDependency(xmt::Case& c)
{
    const int hits = ScanForSpecialInclude();
    c.Check(hits == 0, "球算术的超越函数必须自研：src/Verify/ 内不得出现对 XMath/Special/ 的包含");
}

}  // namespace

extern "C" int XmTest_VerifyBall_Run(void);

extern "C" int XmTest_VerifyBall_Run(void)
{
    xmt::Case c;

    /* ── 1. 包含语义：结果球必须包含真值（精确 oracle）────────────────── */
    {
        XmBall a{1.5, 0.25};
        XmBall b{-2.0, 0.5};
        XmBall out{0.0, 0.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_BallAdd(&a, &b, &out, &res), XM_OK, "球加法应成功");
        c.Check(res.certified == 1u, "球加法的界必须是可证界（certified == 1）");
        c.Near("误差界的绝对分量按契约等于球的半径", res.err.abs, out.radius, 0.0,
               "err.abs := 球半径（契约等式，零容差）");
        XmRational ra = nullptr;
        XmRational rb = nullptr;
        XmRational sum = nullptr;
        c.Check(ToExact(a.center, &ra) == XM_OK, "oracle：a 的球心应可精确表示");
        c.Check(ToExact(b.center, &rb) == XM_OK, "oracle：b 的球心应可精确表示");
        c.Check(XmRational_Add(ra, rb, &sum) == XM_OK, "oracle：精确和应可算出");
        c.Check(BallContains(out, sum), "球加法的结果球必须包含两球心的精确和");
        XmRational_Release(ra);
        XmRational_Release(rb);
        XmRational_Release(sum);
    }

    /* ── 2. 包含语义：结果球必须包含"全部可能真值之和"的精确端点 ────── */
    {
        XmBall a{0.75, 0.125};
        XmBall b{0.25, 0.0625};
        XmBall out{0.0, 0.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_BallAdd(&a, &b, &out, &res), XM_OK, "球加法应成功");
        /* 最小可能和 = (a.c − a.r) + (b.c − b.r)，最大可能和 = (a.c + a.r) + (b.c + b.r) */
        XmRational ac = nullptr;
        XmRational ar = nullptr;
        XmRational bc = nullptr;
        XmRational br = nullptr;
        XmRational amin = nullptr;
        XmRational bmin = nullptr;
        XmRational amax = nullptr;
        XmRational bmax = nullptr;
        XmRational lo = nullptr;
        XmRational hi = nullptr;
        const bool ok = (ToExact(a.center, &ac) == XM_OK) && (ToExact(a.radius, &ar) == XM_OK) &&
                        (ToExact(b.center, &bc) == XM_OK) && (ToExact(b.radius, &br) == XM_OK) &&
                        (XmRational_Sub(ac, ar, &amin) == XM_OK) &&
                        (XmRational_Sub(bc, br, &bmin) == XM_OK) &&
                        (XmRational_Add(ac, ar, &amax) == XM_OK) &&
                        (XmRational_Add(bc, br, &bmax) == XM_OK) &&
                        (XmRational_Add(amin, bmin, &lo) == XM_OK) &&
                        (XmRational_Add(amax, bmax, &hi) == XM_OK);
        c.Check(ok, "oracle：端点有理数应可算出");
        c.Check(BallContains(out, lo), "球加法的结果球必须包含最小可能和");
        c.Check(BallContains(out, hi), "球加法的结果球必须包含最大可能和");
        XmRational_Release(ac);
        XmRational_Release(ar);
        XmRational_Release(bc);
        XmRational_Release(br);
        XmRational_Release(amin);
        XmRational_Release(bmin);
        XmRational_Release(amax);
        XmRational_Release(bmax);
        XmRational_Release(lo);
        XmRational_Release(hi);
    }

    /* ── 3. 半径不得过紧（单侧断言：半径 >= 精确算术给出的最小必需半径）── */
    {
        XmBall a{2.0, 0.5};
        XmBall b{3.0, 0.25};
        XmBall out{0.0, 0.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_BallMul(&a, &b, &out, &res), XM_OK, "球乘法应成功");
        /* 最小必需半径 = |c1|·r2 + |c2|·r1 + r1·r2（16 篇 §4.1 的紧公式） */
        XmRational c1 = nullptr;
        XmRational r1 = nullptr;
        XmRational c2 = nullptr;
        XmRational r2 = nullptr;
        XmRational need = nullptr;
        const bool ok = (ToExact(a.center, &c1) == XM_OK) && (ToExact(a.radius, &r1) == XM_OK) &&
                        (ToExact(b.center, &c2) == XM_OK) && (ToExact(b.radius, &r2) == XM_OK);
        c.Check(ok, "oracle：乘法半径项应可算出");
        if (ok) {
            const XmRational x1 = AbsProdExact(c1, r2);
            const XmRational x2 = AbsProdExact(c2, r1);
            const XmRational x3 = AbsProdExact(r1, r2);
            XmRational s1 = nullptr;
            if ((x1 != nullptr) && (x2 != nullptr) && (x3 != nullptr) &&
                (XmRational_Add(x1, x2, &s1) == XM_OK) && (XmRational_Add(s1, x3, &need) == XM_OK)) {
                XmRational got = nullptr;
                if (ToExact(out.radius, &got) == XM_OK) {
                    int32_t sign = 0;
                    XmRational_Cmp(got, need, &sign);
                    c.Check(sign >= 0, "球乘法的半径不得小于精确算术给出的最小必需半径（不得过紧）");
                    XmRational_Release(got);
                }
            }
            XmRational_Release(s1);
            XmRational_Release(need);
            XmRational_Release(x1);
            XmRational_Release(x2);
            XmRational_Release(x3);
        }
        XmRational_Release(c1);
        XmRational_Release(r1);
        XmRational_Release(c2);
        XmRational_Release(r2);
    }

    /* ── 4. 减法 / 取负 / 除法的包含语义 ─────────────────────────────── */
    {
        XmBall a{5.0, 0.5};
        XmBall b{2.0, 0.25};
        XmBall out{0.0, 0.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_BallSub(&a, &b, &out, &res), XM_OK, "球减法应成功");
        XmRational ra = nullptr;
        XmRational rb = nullptr;
        XmRational diff = nullptr;
        c.Check(ToExact(a.center, &ra) == XM_OK, "oracle：a 的球心应可精确表示");
        c.Check(ToExact(b.center, &rb) == XM_OK, "oracle：b 的球心应可精确表示");
        c.Check(XmRational_Sub(ra, rb, &diff) == XM_OK, "oracle：精确差应可算出");
        c.Check(BallContains(out, diff), "球减法的结果球必须包含两球心的精确差");
        XmRational_Release(ra);
        XmRational_Release(rb);
        XmRational_Release(diff);

        XmBall neg{0.0, 0.0};
        XmCertResult res2 = MakeRes();
        c.Status(XmVerify_BallNeg(&a, &neg, &res2), XM_OK, "球取负应成功");
        c.Ulp("球取负不得改变半径", neg.radius, a.radius, 0.0);
        c.Ulp("球取负的球心应恰为相反数", neg.center, -a.center, 0.0);

        XmBall quot{0.0, 0.0};
        XmCertResult res3 = MakeRes();
        c.Status(XmVerify_BallDiv(&a, &b, &quot, &res3), XM_OK, "球除法应成功");
        XmRational num = nullptr;
        XmRational den = nullptr;
        XmRational q = nullptr;
        c.Check(ToExact(a.center, &num) == XM_OK, "oracle：被除球心应可精确表示");
        c.Check(ToExact(b.center, &den) == XM_OK, "oracle：除球心应可精确表示");
        c.Check(XmRational_Div(num, den, &q) == XM_OK, "oracle：精确商应可算出");
        c.Check(BallContains(quot, q), "球除法的结果球必须包含两球心的精确商");
        XmRational_Release(num);
        XmRational_Release(den);
        XmRational_Release(q);
    }

    /* ── 5. 可判定零 / 号：四种判据 + 跨零必须 INCONCLUSIVE ───────────── */
    {
        XmCertResult res = MakeRes();
        XmBall pos{2.0, 0.5};
        c.Status(XmVerify_BallSign(&pos, &res), XM_OK, "球的符号判定应成功");
        c.Check(res.cert == XM_CERT_EXACT, "全在正半轴的球应判为 EXACT");
        c.Check(res.sign == XM_SIGN_POS, "全在正半轴的球应判为正");

        XmCertResult res2 = MakeRes();
        XmBall neg{-2.0, 0.5};
        c.Status(XmVerify_BallSign(&neg, &res2), XM_OK, "球的符号判定应成功");
        c.Check(res2.cert == XM_CERT_EXACT, "全在负半轴的球应判为 EXACT");
        c.Check(res2.sign == XM_SIGN_NEG, "全在负半轴的球应判为负");

        XmCertResult res3 = MakeRes();
        XmBall zero{0.0, 0.0};
        c.Status(XmVerify_BallSign(&zero, &res3), XM_OK, "球的符号判定应成功");
        c.Check(res3.cert == XM_CERT_EXACT, "半径为零且球心为零应判为 EXACT");
        c.Check(res3.sign == XM_SIGN_ZERO, "半径为零且球心为零应判为精确零");

        XmCertResult res4 = MakeRes();
        XmBall edge{1.0, 1.0};  // 下端点恰为零
        c.Status(XmVerify_BallSign(&edge, &res4), XM_OK, "球的符号判定应成功");
        c.Check(res4.cert == XM_CERT_BOUNDED, "端点恰为零的球应判为 BOUNDED（非负但可能是零）");
        c.Check(res4.sign == XM_SIGN_ANY, "端点恰为零时符号不可判定（必须返回 ANY）");

        XmCertResult res5 = MakeRes();
        XmBall cross{0.25, 1.0};  // 跨零
        c.Status(XmVerify_BallSign(&cross, &res5), XM_OK, "球的符号判定应成功");
        c.Check(res5.cert == XM_CERT_INCONCLUSIVE, "跨零的球必须判为 INCONCLUSIVE（显式断言）");
        c.Check(res5.sign == XM_SIGN_ANY, "跨零的球必须返回 ANY，禁止用球心符号冒充（显式断言）");
        c.Check(res5.sign != XM_SIGN_POS, "跨零的球不得返回中心符号（球算术最常见的误用）");
    }

    /* ── 6. 定义域外：不是失败，而是 INCONCLUSIVE + 空结果 ─────────────── */
    {
        XmBall a{1.0, 0.5};
        XmBall zero{0.0, 0.5};  // 除球含 0
        XmBall out{123.0, 456.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_BallDiv(&a, &zero, &out, &res), XM_OK, "除球含 0 不是失败（应返回 XM_OK）");
        c.Check(res.cert == XM_CERT_INCONCLUSIVE, "除球含 0 必须判为 INCONCLUSIVE");
        c.Check(res.sign == XM_SIGN_ANY, "除球含 0 时符号必须是 ANY");
        c.Check(res.empty == 1u, "除球含 0 时结果必须标记为不可用（empty）");
        c.Ulp("除球含 0 时结果球的球心不得被写入", out.center, 123.0, 0.0);
        c.Ulp("除球含 0 时结果球的半径不得被写入", out.radius, 456.0, 0.0);

        XmBall neg{ -1.0, 0.5 };
        XmBall sout{7.0, 8.0};
        XmCertResult res2 = MakeRes();
        c.Status(XmVerify_BallSqrt(&neg, &sout, &res2), XM_OK, "跨负半轴开方不是失败（应返回 XM_OK）");
        c.Check(res2.cert == XM_CERT_INCONCLUSIVE, "跨负半轴开方必须判为 INCONCLUSIVE");
        c.Check(res2.empty == 1u, "跨负半轴开方的结果必须标记为不可用");
        c.Ulp("跨负半轴开方的结果球的球心不得被写入", sout.center, 7.0, 0.0);
        c.Ulp("跨负半轴开方的结果球的半径不得被写入", sout.radius, 8.0, 0.0);

        XmBall withzero{0.5, 0.5};  // 含 0
        XmBall lout{9.0, 10.0};
        XmCertResult res3 = MakeRes();
        c.Status(XmVerify_BallLog(&withzero, &lout, &res3), XM_OK, "含非正数的对数不是失败");
        c.Check(res3.cert == XM_CERT_INCONCLUSIVE, "含非正数的对数必须判为 INCONCLUSIVE");
        c.Ulp("含非正数的对数结果球的球心不得被写入", lout.center, 9.0, 0.0);
        c.Ulp("含非正数的对数结果球的半径不得被写入", lout.radius, 10.0, 0.0);
    }

    /* ── 7. 负路径：非法输入一律 XM_BAD_PARAM 且不写出参 ───────────────── */
    {
        XmBall a{1.0, 0.5};
        XmBall out{3.0, 4.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_BallAdd(&a, nullptr, &out, &res), XM_BAD_PARAM, "空操作数应判坏参数");
        c.Status(XmVerify_BallAdd(&a, &a, nullptr, &res), XM_BAD_PARAM, "空出参应判坏参数");
        c.Status(XmVerify_BallAdd(&a, &a, &out, nullptr), XM_BAD_PARAM, "空结果容器应判坏参数");
        c.Check(out.center == 3.0 && out.radius == 4.0, "失败路径不得写出参");

        XmCertResult bad = MakeRes();
        bad.structSize = static_cast<uint32_t>(sizeof(XmCertResult)) + 4u;
        c.Status(XmVerify_BallAdd(&a, &a, &out, &bad), XM_BAD_PARAM, "structSize 不匹配应判坏参数");

        XmBall nanball{std::nan(""), 0.5};
        XmCertResult res2 = MakeRes();
        c.Status(XmVerify_BallAdd(&nanball, &a, &out, &res2), XM_BAD_PARAM, "NaN 球心应判坏参数");

        XmBall negradius{1.0, -0.5};
        XmCertResult res3 = MakeRes();
        c.Status(XmVerify_BallAdd(&negradius, &a, &out, &res3), XM_BAD_PARAM, "负半径应判坏参数");
    }

    /* ── 8. 超越函数：自研内核的包围必须包含真值（libm 参照 + 2 ULP 余量）─ */
    {
        const double xs[] = {-2.0, -0.5, 0.0, 0.25, 1.0, 3.0};
        for (double x : xs) {
            XmBall b{x, 0.0};
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_BallExp(&b, &out, &res), XM_OK, "球的指数应成功");
            const double ref = std::exp(x);
            const double lo = out.center - out.radius;
            const double hi = out.center + out.radius;
            const double slack = 2.0 * Xm_UlpSize(ref);
            c.Check((ref >= lo - slack) && (ref <= hi + slack),
                    "球的指数包围必须包含真值（libm 参照 + 2 ULP 余量）");
            c.Check(res.certified == 1u, "球的指数界必须是可证界");
        }
    }
    {
        const double xs[] = {0.5, 1.0, 2.0, 7.5};
        for (double x : xs) {
            XmBall b{x, 0.0};
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_BallLog(&b, &out, &res), XM_OK, "球的对数应成功");
            const double ref = std::log(x);
            const double lo = out.center - out.radius;
            const double hi = out.center + out.radius;
            const double slack = 2.0 * Xm_UlpSize(ref);
            c.Check((ref >= lo - slack) && (ref <= hi + slack),
                    "球的对数包围必须包含真值（libm 参照 + 2 ULP 余量）");
        }
    }
    {
        const double xs[] = {-3.0, -0.25, 0.0, 1.0, 4.5};
        for (double x : xs) {
            XmBall b{x, 0.0};
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_BallSin(&b, &out, &res), XM_OK, "球的正弦应成功");
            const double ref = std::sin(x);
            const double lo = out.center - out.radius;
            const double hi = out.center + out.radius;
            const double slack = 2.0 * Xm_UlpSize(ref);
            c.Check((ref >= lo - slack) && (ref <= hi + slack),
                    "球的正弦包围必须包含真值（libm 参照 + 2 ULP 余量）");

            XmBall cout{0.0, 0.0};
            XmCertResult cres = MakeRes();
            c.Status(XmVerify_BallCos(&b, &cout, &cres), XM_OK, "球的余弦应成功");
            const double cref = std::cos(x);
            const double clo = cout.center - cout.radius;
            const double chi = cout.center + cout.radius;
            const double cslack = 2.0 * Xm_UlpSize(cref);
            c.Check((cref >= clo - cslack) && (cref <= chi + cslack),
                    "球的余弦包围必须包含真值（libm 参照 + 2 ULP 余量）");
        }
    }
    {
        XmBall b{2.0, 0.0};
        XmBall out{0.0, 0.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_BallSqrt(&b, &out, &res), XM_OK, "球的平方根应成功");
        const double ref = std::sqrt(2.0);
        c.Check((ref >= out.center - out.radius) && (ref <= out.center + out.radius),
                "球的平方根包围必须包含真值");
        c.Check(out.radius < 1e-12, "平方根的界应收敛到很紧（牛顿迭代 + 有向舍入）");
    }

    /* ── 9. 整数幂 ────────────────────────────────────────────────────── */
    {
        XmBall b{2.0, 0.0};
        XmBall out{0.0, 0.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_BallPowInt(&b, 10, &out, &res), XM_OK, "球的整数幂应成功");
        c.Ulp("2^10 的球心应恰为 1024（精确幂保持精确）", out.center, 1024.0, 0.0);
        c.Ulp("精确底数的精确幂应保持半径为零", out.radius, 0.0, 0.0);

        /* 负指数：走"先取倒数再幂"的分支（**另一条代码路径**，不能只测正指数） */
        XmBall nout{0.0, 0.0};
        XmCertResult nres = MakeRes();
        c.Status(XmVerify_BallPowInt(&b, -10, &nout, &nres), XM_OK, "球的负整数幂应成功");
        c.Ulp("2^-10 的球心应恰为 2^-10（负指数走除法路径）", nout.center, 9.765625e-4, 0.0);
        c.Ulp("2^-10 的半径应保持为零（倒数与幂都精确）", nout.radius, 0.0, 0.0);

        /* n == 0 ⇒ 单位球 {1, 0}（文档承诺的特例） */
        XmBall uout{0.0, 0.0};
        XmCertResult ures = MakeRes();
        c.Status(XmVerify_BallPowInt(&b, 0, &uout, &ures), XM_OK, "零次幂应成功");
        c.Ulp("零次幂的球心应恰为 1", uout.center, 1.0, 0.0);
        c.Ulp("零次幂的半径应为零", uout.radius, 0.0, 0.0);
    }

    /* ── 10. 硬约束：超越函数自研（源码不得包含 L7）────────────────────── */
    CheckNoSpecialDependency(c);

    return c.Report("VerifyBall");
}
