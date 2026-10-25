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
 *  依赖:   Framework/Assert.h、Framework/Case.h、Verify 公共头（球 + 区间）、Arith 公共头
 *  导出:   XmTest_VerifyBall_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-22  rev2  填充真实断言（W3-V01：横切-V 可验证计算层首批）
 *      2026-10-24  rev3  增补 `ClassifyBall` 的**分支穷举**与 5 个球算术入口的
 *                   cert 口径对账（V1-006）：新增测试侧的**独立**分类器 oracle
 *                   （按头注释登记的规则从**结果球**推出 cert/sign）⇒ 注释与实现
 *                   一旦漂移即刻转红；7 个分支逐个命中（半径逐位不变的入口驱动）。
 *      2026-10-24  rev4  新增第 13 节：负幂的**定义域守卫**断言（F-01）——`n < 0`
 *                   且底数球含 0 ⇒ 必须判 `XM_DOMAIN`，且 `out` / `res` **逐字节
 *                   未变**（0xA5 哨兵 + memcmp；这条断言同时是原缺陷"读未初始化
 *                   内存 ⇒ 哨兵被污染"的可观测证据）；另补**零次幂回归**（结果球
 *                   必须是单位球 `{1,0}` + `cert == EXACT` + `sign == POS`，
 *                   把 W-V1b 的订正钉死）与**正幂反例对照**（守卫不得误伤 n > 0）。
 *      2026-10-25  rev5  新增第 14 节：**退化标志 `degraded` 的契约锚**（28 篇
 *                   D-107）——球族**每个**带 `XmCertResult` 出参的公共入口都构造
 *                   一次调用，断言 `degraded` 与该入口的语义一致（退化入口必须
 *                   为 1、非退化入口必须为 0）；退化路径两条都被钉住（two-prod
 *                   不适用 ⇒ 退回半个 ULP 的保守上界；三角级数退化为平凡界）；
 *                   不可用结果（`empty == 1`）明确断言 **不是**兜底 ⇒ degraded = 0。
 *                   ⇒ **只改测试 ⇒ 公共 API 签名与 ABI 零漂移**。
 *      2026-10-25  rev6  新增第 15 节：**退化标志的「分支级」覆盖**（W-N7b-fix 的
 *                   ③）与**指数的量程外沿回归**（W-N7b-fix 的 ④）——① 上一波的
 *                   断言只覆盖「degraded ∈ {0,1}」的**值域**，**没有**覆盖
 *                   「某条具体兜底分支被走到 ⇒ degraded 必须为 1」⇒ 独立复核用
 *                   **变异体**实证：删掉负幂「取倒数」兜底标志的或合并 ⇒ 三套件
 *                   **全绿** ⇒ 该分支零覆盖；② 本节为负幂合并、正幂乘法累加、
 *                   正幂平方累加各补一条**能触发该分支**的断言（并给出实测触发
 *                   输入）；③ 指数的量程外沿（`|x| ≳ 1e10`）曾因**越界窄化（UB）**
 *                   静默返回 `[0,0]`（不含真值）却报 `XM_OK` ⇒ 本节钉死「溢出
 *                   ⇒ `XM_NUMERIC` + 失败不写出参」与「下溢 ⇒ 合法包围 `[0,2^-1074]`」。
 *                   ⇒ **只改测试 ⇒ 公共 API 签名与 ABI 零漂移**。
 *============================================================================*/
#include "XMath/Verify/Ball.h"
#include "XMath/Verify/Interval.h"

#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Rational.h"

#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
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

/// ── 测试侧的**独立**分类器（V1-006：头注释登记的 cert 规则的 oracle）──────────
/// @note 本段是 `src/Verify/Internal/XmI_VerifyCommon.h` 的 `ClassifyBall` 的**独立
///       复刻**（不调用被测对象的内部符号）：头注释登记的规则是"**cert 由结果球
///       决定**"⇒ oracle 与实现读**同一个结果球** ⇒ 两者的差异就是"注释漂移"。
/// @note 端点取**向外舍入**值：下端点 = 向下舍入的 `center − radius`，上端点 = 向上
///       舍入的 `center + radius`；**零保持零**（不向外长出次正规数）。
struct Expect {
    XmCert cert;  ///< 按注释规则推出的可判定性
    XmSign sign;  ///< 按注释规则推出的符号
};

/// 向下舍入（零保持零；否则挪一个 ULP）
double RoundDownTest(double x)
{
    if (IsZeroBit(x)) {
        return x;
    }
    return std::nextafter(x, -std::numeric_limits<double>::infinity());
}

/// 向上舍入（零保持零；否则挪一个 ULP）
double RoundUpTest(double x)
{
    if (IsZeroBit(x)) {
        return x;
    }
    return std::nextafter(x, std::numeric_limits<double>::infinity());
}

/// 按**头注释登记的规则**从结果球推出应有的 `cert` / `sign`
Expect ClassifyExpected(const XmBall& b)
{
    Expect e{XM_CERT_INCONCLUSIVE, XM_SIGN_ANY};
    if (IsZeroBit(b.radius)) {
        if (IsZeroBit(b.center)) {
            e.cert = XM_CERT_EXACT;
            e.sign = XM_SIGN_ZERO;
        } else {
            e.cert = XM_CERT_EXACT;
            e.sign = (b.center > 0.0) ? XM_SIGN_POS : XM_SIGN_NEG;
        }
        return e;
    }
    const double lo = RoundDownTest(b.center - b.radius);
    const double hi = RoundUpTest(b.center + b.radius);
    if (lo > 0.0) {
        e.cert = XM_CERT_EXACT;
        e.sign = XM_SIGN_POS;
    } else if (hi < 0.0) {
        e.cert = XM_CERT_EXACT;
        e.sign = XM_SIGN_NEG;
    } else if (lo >= 0.0) {
        e.cert = XM_CERT_BOUNDED;
        e.sign = XM_SIGN_ANY;
    } else if (hi <= 0.0) {
        e.cert = XM_CERT_BOUNDED;
        e.sign = XM_SIGN_ANY;
    }
    return e;
}

/// 把"实现给出的 cert/sign"与"按注释规则推出的 cert/sign"对账
/// @param[in] whatCert  cert 断言的失败文本
/// @param[in] whatSign  sign 断言的失败文本
void CheckCertAgainstOracle(xmt::Case& c, const XmBall& out, const XmCertResult& res,
                            const char* whatCert, const char* whatSign)
{
    const Expect e = ClassifyExpected(out);
    c.Check(res.cert == e.cert, whatCert);
    c.Check(res.sign == e.sign, whatSign);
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

    /* ── 11. ClassifyBall 的分支穷举：头注释 ↔ 实现必须逐条一致 ────────── */
    {
        /* 11.1 七个分支逐个命中（用 `XmVerify_BallNeg` 驱动：取负**逐位保留半径**，
         *       ⇒ 结果球的端点可被**精确**指定 ⇒ BOUNDED 的两个"触零"分支也可命中）。
         *       ⚠ 其它四个算术入口的半径会被 `kRadiusSlack` 放大 ⇒ "触零"分支在那里
         *       极难命中（半径略大于端点 ⇒ 变成"跨零"）⇒ 这不是缺陷，是判据本身的
         *       保守性；分支穷举因此放在半径**逐位不变**的入口上。 */
        struct BranchCase {
            XmBall out;        ///< 期望的结果球（取负后由输入决定）
            XmCert cert;        ///< 期望的 cert
            XmSign sign;        ///< 期望的 sign
            const char* what;   ///< 失败文本
        };
        const BranchCase cases[] = {
            {{0.0, 0.0}, XM_CERT_EXACT, XM_SIGN_ZERO,
             "半径 0 且球心 0：cert 必须是 EXACT、sign 必须是 ZERO"},
            {{1.0, 0.0}, XM_CERT_EXACT, XM_SIGN_POS,
             "半径 0 且球心为正：cert 必须是 EXACT、sign 必须是 POS"},
            {{-1.0, 0.0}, XM_CERT_EXACT, XM_SIGN_NEG,
             "半径 0 且球心为负：cert 必须是 EXACT、sign 必须是 NEG"},
            {{2.0, 0.5}, XM_CERT_EXACT, XM_SIGN_POS,
             "全在正半轴：cert 必须是 EXACT、sign 必须是 POS"},
            {{-2.0, 0.5}, XM_CERT_EXACT, XM_SIGN_NEG,
             "全在负半轴：cert 必须是 EXACT、sign 必须是 NEG"},
            {{1.0, 1.0}, XM_CERT_BOUNDED, XM_SIGN_ANY,
             "下端点恰为 0：cert 必须是 BOUNDED、sign 必须是 ANY"},
            {{-1.0, 1.0}, XM_CERT_BOUNDED, XM_SIGN_ANY,
             "上端点恰为 0：cert 必须是 BOUNDED、sign 必须是 ANY"},
            {{0.25, 1.0}, XM_CERT_INCONCLUSIVE, XM_SIGN_ANY,
             "跨零：cert 必须是 INCONCLUSIVE、sign 必须是 ANY"},
        };
        for (const BranchCase& bc : cases) {
            XmBall in{-bc.out.center, bc.out.radius};
            XmBall got{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_BallNeg(&in, &got, &res), XM_OK, "球取负应成功");
            c.Ulp("球取负的球心必须恰为相反数", got.center, bc.out.center, 0.0);
            c.Ulp("球取负的半径必须逐位不变", got.radius, bc.out.radius, 0.0);
            c.Check(res.cert == bc.cert, bc.what);
            c.Check(res.sign == bc.sign, bc.what);
            /* 独立 oracle：按**头注释登记的规则**从结果球推出的结论，必须与实现一致 */
            const Expect e = ClassifyExpected(got);
            c.Check(res.cert == e.cert, "oracle：cert 必须等于按注释规则从结果球推出的值");
            c.Check(res.sign == e.sign, "oracle：sign 必须等于按注释规则从结果球推出的值");
        }
    }

    /* ── 12. 5 个球算术入口的 cert 口径一致（V1-006 的注释 ↔ 实现对账）──── */
    {
        /* 12.1 球加法 */
        {
            struct AddCase {
                XmBall a;
                XmBall b;
                XmCert cert;
                XmSign sign;
            };
            const AddCase cs[] = {
                {{0.0, 0.0}, {0.0, 0.0}, XM_CERT_EXACT, XM_SIGN_ZERO},
                {{1.0, 0.0}, {0.0, 0.0}, XM_CERT_EXACT, XM_SIGN_POS},
                {{-1.0, 0.0}, {0.0, 0.0}, XM_CERT_EXACT, XM_SIGN_NEG},
                {{2.0, 0.5}, {0.0, 0.0}, XM_CERT_EXACT, XM_SIGN_POS},
                {{-2.0, 0.5}, {0.0, 0.0}, XM_CERT_EXACT, XM_SIGN_NEG},
                {{0.25, 1.0}, {0.0, 0.0}, XM_CERT_INCONCLUSIVE, XM_SIGN_ANY},
            };
            for (const AddCase& k : cs) {
                XmBall out{0.0, 0.0};
                XmCertResult res = MakeRes();
                c.Status(XmVerify_BallAdd(&k.a, &k.b, &out, &res), XM_OK, "球加法应成功");
                c.Check(res.cert == k.cert, "球加法的 cert 必须与头注释登记的规则一致");
                c.Check(res.sign == k.sign, "球加法的 sign 必须与头注释登记的规则一致");
                CheckCertAgainstOracle(c, out, res, "oracle：球加法的 cert 不得与注释漂移",
                                       "oracle：球加法的 sign 不得与注释漂移");
            }
        }
        /* 12.2 球减法 */
        {
            struct SubCase {
                XmBall a;
                XmBall b;
                XmCert cert;
                XmSign sign;
            };
            const SubCase cs[] = {
                {{0.0, 0.0}, {0.0, 0.0}, XM_CERT_EXACT, XM_SIGN_ZERO},
                {{1.0, 0.0}, {0.0, 0.0}, XM_CERT_EXACT, XM_SIGN_POS},
                {{-1.0, 0.0}, {0.0, 0.0}, XM_CERT_EXACT, XM_SIGN_NEG},
                {{2.0, 0.5}, {0.0, 0.0}, XM_CERT_EXACT, XM_SIGN_POS},
                {{-2.0, 0.5}, {0.0, 0.0}, XM_CERT_EXACT, XM_SIGN_NEG},
                {{0.25, 1.0}, {0.0, 0.0}, XM_CERT_INCONCLUSIVE, XM_SIGN_ANY},
            };
            for (const SubCase& k : cs) {
                XmBall out{0.0, 0.0};
                XmCertResult res = MakeRes();
                c.Status(XmVerify_BallSub(&k.a, &k.b, &out, &res), XM_OK, "球减法应成功");
                c.Check(res.cert == k.cert, "球减法的 cert 必须与头注释登记的规则一致");
                c.Check(res.sign == k.sign, "球减法的 sign 必须与头注释登记的规则一致");
                CheckCertAgainstOracle(c, out, res, "oracle：球减法的 cert 不得与注释漂移",
                                       "oracle：球减法的 sign 不得与注释漂移");
            }
        }
        /* 12.3 球乘法 */
        {
            struct MulCase {
                XmBall a;
                XmBall b;
                XmCert cert;
                XmSign sign;
            };
            const MulCase cs[] = {
                {{0.0, 0.0}, {0.0, 0.0}, XM_CERT_EXACT, XM_SIGN_ZERO},
                {{2.0, 0.0}, {1.0, 0.0}, XM_CERT_EXACT, XM_SIGN_POS},
                {{-2.0, 0.0}, {1.0, 0.0}, XM_CERT_EXACT, XM_SIGN_NEG},
                {{2.0, 0.5}, {1.0, 0.0}, XM_CERT_EXACT, XM_SIGN_POS},
                {{-2.0, 0.5}, {1.0, 0.0}, XM_CERT_EXACT, XM_SIGN_NEG},
                {{0.25, 1.0}, {1.0, 0.0}, XM_CERT_INCONCLUSIVE, XM_SIGN_ANY},
            };
            for (const MulCase& k : cs) {
                XmBall out{0.0, 0.0};
                XmCertResult res = MakeRes();
                c.Status(XmVerify_BallMul(&k.a, &k.b, &out, &res), XM_OK, "球乘法应成功");
                c.Check(res.cert == k.cert, "球乘法的 cert 必须与头注释登记的规则一致");
                c.Check(res.sign == k.sign, "球乘法的 sign 必须与头注释登记的规则一致");
                CheckCertAgainstOracle(c, out, res, "oracle：球乘法的 cert 不得与注释漂移",
                                       "oracle：球乘法的 sign 不得与注释漂移");
            }
        }
        /* 12.4 球取负（分支穷举见 11.1；此处只补"跨零 ⇒ INCONCLUSIVE"与 oracle 对账） */
        {
            XmBall in{0.25, 1.0};
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_BallNeg(&in, &out, &res), XM_OK, "球取负应成功");
            c.Check(res.cert == XM_CERT_INCONCLUSIVE, "球取负：结果球跨零时 cert 必须是 INCONCLUSIVE");
            c.Check(res.sign == XM_SIGN_ANY, "球取负：结果球跨零时 sign 必须是 ANY");
            CheckCertAgainstOracle(c, out, res, "oracle：球取负的 cert 不得与注释漂移",
                                   "oracle：球取负的 sign 不得与注释漂移");
        }
        /* 12.5 球的整数次幂 */
        {
            /* n == 0 ⇒ 单位球（球心 1、半径 0）⇒ EXACT + POS */
            XmBall base{2.0, 0.0};
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_BallPowInt(&base, 0, &out, &res), XM_OK, "零次幂应成功");
            c.Check(res.cert == XM_CERT_EXACT, "零次幂：结果球是单位球，cert 必须是 EXACT");
            c.Check(res.sign == XM_SIGN_POS, "零次幂：结果球是单位球，sign 必须是 POS");
            CheckCertAgainstOracle(c, out, res, "oracle：零次幂的 cert 不得与注释漂移",
                                   "oracle：零次幂的 sign 不得与注释漂移");

            /* n == 1 ⇒ 结果球 = 底数球 */
            XmBall out1{0.0, 0.0};
            XmCertResult res1 = MakeRes();
            c.Status(XmVerify_BallPowInt(&base, 1, &out1, &res1), XM_OK, "一次幂应成功");
            c.Check(res1.cert == XM_CERT_EXACT, "一次幂：结果球全在正半轴，cert 必须是 EXACT");
            c.Check(res1.sign == XM_SIGN_POS, "一次幂：结果球全在正半轴，sign 必须是 POS");
            CheckCertAgainstOracle(c, out1, res1, "oracle：一次幂的 cert 不得与注释漂移",
                                   "oracle：一次幂的 sign 不得与注释漂移");

            /* n == 2 ⇒ 结果球全在正半轴 */
            XmBall out2{0.0, 0.0};
            XmCertResult res2 = MakeRes();
            c.Status(XmVerify_BallPowInt(&base, 2, &out2, &res2), XM_OK, "二次幂应成功");
            c.Check(res2.cert == XM_CERT_EXACT, "二次幂：结果球全在正半轴，cert 必须是 EXACT");
            c.Check(res2.sign == XM_SIGN_POS, "二次幂：结果球全在正半轴，sign 必须是 POS");
            CheckCertAgainstOracle(c, out2, res2, "oracle：二次幂的 cert 不得与注释漂移",
                                   "oracle：二次幂的 sign 不得与注释漂移");

            /* n < 0 ⇒ 走除法路径（底数球必须不含 0）：结果球仍按同一规则判定 */
            XmBall negbase{2.0, 0.5};
            XmBall outn{0.0, 0.0};
            XmCertResult resn = MakeRes();
            c.Status(XmVerify_BallPowInt(&negbase, -2, &outn, &resn), XM_OK, "负二次幂应成功");
            CheckCertAgainstOracle(c, outn, resn, "oracle：负二次幂的 cert 不得与注释漂移",
                                   "oracle：负二次幂的 sign 不得与注释漂移");
        }
    }

    /* ── 13. 负幂的定义域守卫（F-01）+ 零次幂回归 ────────────────────────── */
    {
        /* 13.1 `n < 0` 且底数球含 0 ⇒ `XM_DOMAIN`（03 篇 §5.1：`x^n` 在该点
         *       **不存在** ⇒ 不是"判不出"、也不是"参数非法"），且 `out` / `res`
         *       **逐字节未变**（22 篇 §3.1「失败不写出参」）。
         *       ⚠ 哨兵图案用 0xA5：实现若写了 `out` 的任何字节或 `res` 的任何
         *       字段，memcmp 都会抓到 ⇒ 断言不会因"恰好写成哨兵值"而漏网。
         *       ★ 这条断言同时是**原缺陷（F-01）的可观测证据**：修复前该路径读
         *         **未初始化**的 `inverted`、把垃圾值写进 `out` ⇒ 哨兵被污染 ⇒
         *         本条转红（阳性对照的判据，见交付报告 §③）。 */
        struct ZeroCase {
            XmBall base;       ///< 含 0 的底数球
            int32_t n;         ///< 负指数
            const char* what;  ///< 失败文本
        };
        const ZeroCase zcases[] = {
            {{0.0, 0.0}, -1, "底数恰为 {0,0}：负幂在该点不存在，必须判 XM_DOMAIN"},
            {{1.0, 1.0}, -2, "底数下端点恰为 0：负幂在该点不存在，必须判 XM_DOMAIN"},
            {{0.5, 0.5}, -3, "底数严格跨零：负幂在该点不存在，必须判 XM_DOMAIN"},
            {{-2.0, 2.0}, -10, "含 0 的负底数球：负幂在该点不存在，必须判 XM_DOMAIN"},
        };
        for (const ZeroCase& zc : zcases) {
            /* 声明**即初始化**（L013：版本化结构不得局部裸声明）⇒ 用规范写法
             * `MakeRes()`（零初始化 + 显式填版本号）；随后再 memset 成哨兵图案，
             * 让"失败路径写了任何字节"都可被 memcmp 抓到。 */
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            std::memset(&out, 0xA5, sizeof out);
            std::memset(&res, 0xA5, sizeof res);
            res.structSize = static_cast<uint32_t>(sizeof(XmCertResult));
            const XmBall outBefore = out;
            const XmCertResult resBefore = res;

            c.Status(XmVerify_BallPowInt(&zc.base, zc.n, &out, &res), XM_DOMAIN, zc.what);
            c.Check(std::memcmp(&out, &outBefore, sizeof out) == 0,
                    "失败路径不得写出参：out 必须逐字节未变（含球心与半径）");
            c.Check(std::memcmp(&res, &resBefore, sizeof res) == 0,
                    "失败路径不得写出参：res 必须逐字节未变（含 cert / sign / err）");
        }

        /* 13.2 反例对照：同一含 0 的底数球，**正幂**仍然成功（`0^n` 对 n > 0
         *       存在）⇒ 守卫的作用域只在 `n < 0`，不得误伤正幂。 */
        {
            XmBall zeroBase{0.0, 0.0};
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_BallPowInt(&zeroBase, 2, &out, &res), XM_OK,
                     "含 0 的底数球的正幂应当成功（定义域守卫只作用于 n < 0）");
            c.Ulp("含 0 的底数球的正幂结果球心应为零", out.center, 0.0, 0.0);
            c.Ulp("含 0 的底数球的正幂结果半径应为零", out.radius, 0.0, 0.0);
            c.Check(res.cert == XM_CERT_EXACT, "含 0 的底数球的正幂结果应判为 EXACT");
            c.Check(res.sign == XM_SIGN_ZERO, "含 0 的底数球的正幂结果应判为精确零");
        }

        /* 13.3 零次幂回归（把 W-V1b 的订正钉死）：`x^0 = 1` ⇒ 结果球必须是
         *       **单位球 {球心 1, 半径 0}**（**不是** `{0,0}`）⇒ `cert == EXACT`、
         *       `sign == POS`、误差界 `{0,0}`。 */
        {
            XmBall base{2.0, 0.0};
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_BallPowInt(&base, 0, &out, &res), XM_OK, "零次幂应成功");
            c.Ulp("零次幂的结果球心必须是 1（单位球，不是 {0,0}）", out.center, 1.0, 0.0);
            c.Ulp("零次幂的结果半径必须是 0", out.radius, 0.0, 0.0);
            c.Check(res.cert == XM_CERT_EXACT, "零次幂的 cert 必须是 XM_CERT_EXACT");
            c.Check(res.sign == XM_SIGN_POS, "零次幂的 sign 必须是 XM_SIGN_POS");
            c.Ulp("零次幂的误差界的绝对分量必须是 0（精确）", res.err.abs, 0.0, 0.0);
            c.Ulp("零次幂的误差界的相对分量必须是 0（精确）", res.err.rel, 0.0, 0.0);
        }
    }

    /* ── 14. 退化标志 `degraded`（28 篇 D-107）：球族全入口的显式置位锚 ──────
     *
     *  契约（`include/XMath/Verify/Contract.h` 的 `XmCertResult.degraded`）：
     *    · `1` = 本次结果**由兜底/退化路径产出** ⇒ 结果**仍然包含真值**（不会给
     *      错值），但**不携带真包络信息**；
     *    · `0` = 真包络路径产出。
     *  ★ 本组对**每个**带 `XmCertResult` 出参的球族公共入口构造一次调用，断言
     *    `degraded` 与**该入口的语义一致**（退化入口必须为 1、非退化入口必须为 0）
     *    ⇒ 「漏置 ⇒ 标志随机翻转」这条风险被断言钉死。
     *  ★ 球族的兜底路径有两条：**三角**（平凡界 / 归属不可判定）与
     *    **two-prod 不适用 ⇒ 退回半个 ULP 的保守上界**（球乘法 / 球除法）。 */
    {
        uint8_t degOr = 0u;

        /* 14.1 非退化入口：一律 0 */
        {
            XmBall a{1.0, 0.125};
            XmBall b{-0.5, 0.0625};
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_BallAdd(&a, &b, &out, &res), XM_OK, "球加法应成功");
            degOr |= res.degraded;
            c.Check(res.degraded == 0u, "球加法：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res2 = MakeRes();
            c.Status(XmVerify_BallSub(&a, &b, &out, &res2), XM_OK, "球减法应成功");
            degOr |= res2.degraded;
            c.Check(res2.degraded == 0u, "球减法：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res3 = MakeRes();
            c.Status(XmVerify_BallMul(&a, &b, &out, &res3), XM_OK, "球乘法应成功");
            degOr |= res3.degraded;
            c.Check(res3.degraded == 0u, "球乘法（量级正常 ⇒ two-prod 适用）⇒ degraded 必须为 0");

            XmCertResult res4 = MakeRes();
            c.Status(XmVerify_BallNeg(&a, &out, &res4), XM_OK, "球取负应成功");
            degOr |= res4.degraded;
            c.Check(res4.degraded == 0u, "球取负：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res5 = MakeRes();
            c.Status(XmVerify_BallPowInt(&a, 3, &out, &res5), XM_OK, "球整数幂应成功");
            degOr |= res5.degraded;
            c.Check(res5.degraded == 0u, "球整数幂（n > 0，量级正常）⇒ degraded 必须为 0");

            XmCertResult res6 = MakeRes();
            c.Status(XmVerify_BallPowInt(&a, 0, &out, &res6), XM_OK, "球零次幂应成功");
            degOr |= res6.degraded;
            c.Check(res6.degraded == 0u, "球零次幂：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res7 = MakeRes();
            c.Status(XmVerify_BallDiv(&a, &b, &out, &res7), XM_OK, "球除法应成功");
            degOr |= res7.degraded;
            c.Check(res7.degraded == 0u, "球除法（量级正常 ⇒ 残差法适用）⇒ degraded 必须为 0");

            XmBall pos{4.0, 0.5};
            XmCertResult res8 = MakeRes();
            c.Status(XmVerify_BallSqrt(&pos, &out, &res8), XM_OK, "球平方根应成功");
            degOr |= res8.degraded;
            c.Check(res8.degraded == 0u, "球平方根：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res9 = MakeRes();
            c.Status(XmVerify_BallExp(&a, &out, &res9), XM_OK, "球指数应成功");
            degOr |= res9.degraded;
            c.Check(res9.degraded == 0u, "球指数：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res10 = MakeRes();
            c.Status(XmVerify_BallLog(&pos, &out, &res10), XM_OK, "球对数应成功");
            degOr |= res10.degraded;
            c.Check(res10.degraded == 0u, "球对数：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res11 = MakeRes();
            c.Status(XmVerify_BallSin(&a, &out, &res11), XM_OK, "球正弦应成功");
            degOr |= res11.degraded;
            c.Check(res11.degraded == 0u, "球正弦（量级正常，真包络路径）⇒ degraded 必须为 0");

            XmCertResult res12 = MakeRes();
            c.Status(XmVerify_BallCos(&a, &out, &res12), XM_OK, "球余弦应成功");
            degOr |= res12.degraded;
            c.Check(res12.degraded == 0u, "球余弦（量级正常，真包络路径）⇒ degraded 必须为 0");

            XmCertResult res13 = MakeRes();
            c.Status(XmVerify_BallSign(&a, &res13), XM_OK, "球符号判定应成功");
            degOr |= res13.degraded;
            c.Check(res13.degraded == 0u, "球符号判定：无兜底路径 ⇒ degraded 必须为 0");
        }

        /* 14.2 **不可用结果**（`empty == 1`）不是"兜底" ⇒ degraded 仍为 0 */
        {
            XmBall a{1.0, 0.125};
            XmBall withZero{0.0, 0.5};
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_BallDiv(&a, &withZero, &out, &res), XM_OK,
                     "除球含 0 不是失败（应返回 XM_OK）");
            degOr |= res.degraded;
            c.Check(res.empty == 1u, "除球含 0 时结果必须标记为不可用");
            c.Check(res.degraded == 0u,
                    "球除法（除球含 0 ⇒ 无结果）⇒ degraded 必须为 0（不是兜底）");
        }

        /* 14.3 退化入口：必须为 1
         *       ① **two-prod 不适用** ⇒ 退回半个 ULP 的保守上界（球乘法 / 球除法）；
         *       ② **三角兜底**（平凡界 / 归属不可判定）。 */
        {
            /* ① 量级达到 two-prod 的适用上限（|中心| >= 1e299）⇒ 兜底 */
            XmBall huge{1.0e299, 0.0};
            XmBall unit{1.0, 0.0};
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_BallMul(&huge, &unit, &out, &res), XM_OK, "球乘法应成功");
            degOr |= res.degraded;
            c.Check(res.degraded == 1u,
                    "球乘法（two-prod 不适用 ⇒ 退回半个 ULP 的保守上界）⇒ degraded 必须为 1");

            XmCertResult res2 = MakeRes();
            c.Status(XmVerify_BallDiv(&unit, &huge, &out, &res2), XM_OK, "球除法应成功");
            degOr |= res2.degraded;
            c.Check(res2.degraded == 1u,
                    "球除法（残差法不适用 ⇒ 退回半个 ULP 的保守上界）⇒ degraded 必须为 1");

            /* ② 三角兜底：|x| 极大 ⇒ 归约的带界宽度让级数比值 >= 1 ⇒ 退回平凡界 */
            XmBall far{1.0e17, 0.0};
            XmCertResult res3 = MakeRes();
            c.Status(XmVerify_BallSin(&far, &out, &res3), XM_OK, "球正弦应成功");
            degOr |= res3.degraded;
            c.Check(res3.degraded == 1u,
                    "球正弦（|x| 极大 ⇒ 级数退化为平凡界）⇒ degraded 必须为 1");

            XmCertResult res4 = MakeRes();
            c.Status(XmVerify_BallCos(&far, &out, &res4), XM_OK, "球余弦应成功");
            degOr |= res4.degraded;
            c.Check(res4.degraded == 1u,
                    "球余弦（|x| 极大 ⇒ 级数退化为平凡界）⇒ degraded 必须为 1");
        }

        /* 14.4 值域兜底：所有入口写出的 `degraded` 都必须落在 {0, 1} */
        c.Check(degOr <= 1u, "所有球族入口写出的 degraded 都必须落在 {0,1}（不得是未定义值）");
    }

    /* ── 15. 退化标志 `degraded` 的**分支级**覆盖 + 指数的量程外沿 ──────────
     *
     *  ★ **为什么补这一节**：第 14 节覆盖的是 degraded 的**值域**（每个入口要么 0
     *    要么 1），**没有**覆盖「某条具体的兜底分支被走到 ⇒ degraded 必须为 1」
     *    ⇒ 独立复核用**变异体**实证：把 `src/Verify/Ball.cpp` 的负幂「取倒数」
     *    兜底标志的**或合并整段删掉** ⇒ 三个套件**全绿** ⇒ 该分支**零断言覆盖**；
     *    正幂的内部乘法兜底累加同样只有「必须为 0」的断言，**无「必须为 1」**。
     *
     *  ★ **断言的构造要求**：每条都必须**只由被测分支**产生 `degraded == 1`
     *    （若别的分支也会产生 1 ⇒ 删掉被测分支仍然全绿 ⇒ 断言没有咬合力）
     *    ⇒ 每条都给出「删掉该分支 ⇒ 断言转红 ⇒ 复原 ⇒ 全绿」的实测读数。
     */
    {
        /* 15.1 **负幂的「取倒数」兜底标志合并**（`Ball.cpp` 的 `degInverted` 或合并）
         *       ★ 构造要点：让「取倒数」这一步**兜底**（残差法不适用），而**随后的
         *       幂运算本身不兜底** ⇒ `degraded == 1` **只能**来自那次合并。
         *       · 底数 `{1e299, 0}` ⇒ 倒数 `1/1e299 = 1e-299`；除法里的残差法因
         *         `|1e299|` 达到 two-prod 的适用上限而**不适用** ⇒ 兜底；
         *       · 随后的幂运算是 `1e-299` 量级 ⇒ two-prod **适用** ⇒ 不兜底。
         *       ⇒ 删掉那段「或合并」⇒ `degraded` 变回 0 ⇒ 本断言必红。 */
        XmBall base{1.0e299, 0.0};
        XmBall out{0.0, 0.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_BallPowInt(&base, -1, &out, &res), XM_OK, "球的负整数幂应成功");
        c.Check(res.degraded == 1u,
                "负幂的「取倒数」走了兜底 ⇒ 最终结果的 degraded 必须为 1（合并语义）");

        /* 15.2 **正幂的内部乘法兜底累加**（`Ball.cpp` 的乘法分支累加）
         *       ★ 构造要点：`{1e299, 0}` 的**一次幂**只做一次内部乘法，且该乘法因
         *       two-prod 不适用而兜底（`|1e299|` 达到适用上限）⇒ 结果仍有限。
         *       ⇒ 删掉那段累加 ⇒ `degraded` 变回 0 ⇒ 本断言必红。 */
        XmBall out2{0.0, 0.0};
        XmCertResult res2 = MakeRes();
        c.Status(XmVerify_BallPowInt(&base, 1, &out2, &res2), XM_OK, "球的一次整数幂应成功");
        c.Check(res2.degraded == 1u,
                "正幂的内部乘法走了兜底 ⇒ 最终结果的 degraded 必须为 1（累加语义）");

        /* 15.3 **正幂的「平方」分支兜底**（`Ball.cpp` 的平方分支累加）
         *       ★ 构造要点：`{1e200, 0}` 的**二次幂**先做一次自乘，`1e200·1e200`
         *       溢出 ⇒ two-prod 不适用 ⇒ 兜底。
         *       ⚠ **可观测性（实测）**：平方分支一旦兜底，`base` 必然变成 `inf`
         *       ⇒ 随后的乘法分支**必然也兜底** ⇒ 「删掉平方分支的累加」**不改变
         *       任何公共输出** ⇒ 该分支**不可独立观测**（登记见 16 篇 §7.12）。
         *       ⇒ 本断言只能覆盖「平方兜底 ⇒ 最终 degraded == 1」这一**合并**后果。 */
        XmBall base3{1.0e200, 0.0};
        XmBall out3{0.0, 0.0};
        XmCertResult res3 = MakeRes();
        c.Status(XmVerify_BallPowInt(&base3, 2, &out3, &res3), XM_OK, "球的二次整数幂应成功");
        c.Check(res3.degraded == 1u,
                "正幂的内部平方走了兜底 ⇒ 最终结果的 degraded 必须为 1（累加语义）");
    }

    /* 15.4 **指数的量程外沿（溢出方向）**：归约指数 `n = round(x/ln2)` 在 `|x|` 很大
     *       时**远超 int 的可表示范围** ⇒ 原实现做越界窄化（**UB**）⇒ `2^n` 被
     *       截成 0 ⇒ 结果**静默变成 `[0, 0]`**（**不含真值**）却报 `XM_OK`
     *       ⇒ 现在必须**诚实失败**（`XM_NUMERIC`），且**失败路径不写出参**
     *       （22 篇 §3.1）。 */
    {
        const double big[] = {1e10, 1e17, 1e100, 1e300, 1e308};
        for (double x : big) {
            /* 球入口 */
            XmBall b{x, 0.0};
            XmBall out{123.0, 456.0};
            XmCertResult res = MakeRes();
            const XmBall outBefore = out;
            const XmCertResult resBefore = res;
            c.Status(XmVerify_BallExp(&b, &out, &res), XM_NUMERIC,
                     "球的指数（真值超出 f64 量程）必须诚实失败（XM_NUMERIC）");
            c.Check(std::memcmp(&out, &outBefore, sizeof out) == 0,
                    "球的指数失败路径不得写出参：out 必须逐字节未变");
            c.Check(std::memcmp(&res, &resBefore, sizeof res) == 0,
                    "球的指数失败路径不得写出参：res 必须逐字节未变");

            /* 区间入口（共用同一内核 ⇒ 同样必须诚实失败） */
            XmInterval iv{x, x};
            XmInterval iout{123.0, 456.0};
            XmCertResult ires = MakeRes();
            const XmInterval ioutBefore = iout;
            const XmCertResult iresBefore = ires;
            c.Status(XmVerify_IntervalExp(&iv, &iout, &ires), XM_NUMERIC,
                     "区间的指数（真值超出 f64 量程）必须诚实失败（XM_NUMERIC）");
            c.Check(std::memcmp(&iout, &ioutBefore, sizeof iout) == 0,
                    "区间的指数失败路径不得写出参：out 必须逐字节未变");
            c.Check(std::memcmp(&ires, &iresBefore, sizeof ires) == 0,
                    "区间的指数失败路径不得写出参：res 必须逐字节未变");
        }
    }

    /* 15.5 **指数的量程外沿（下溢方向）**：真值落在 `(0, 2^-1074)`（f64 的最小正
     *       次正规数以下）⇒ **不是失败**（03 篇 §5.1「下溢到 0 是**正常结果**，
     *       不报错」）⇒ 但也**不得**返回 `[0, 0]`（那**不含真值** ⇒ 撒谎）⇒
     *       必须是**可表示范围内的合法包围** `[0, 2^-1074]`。 */
    {
        const double small[] = {-1e10, -1e17, -1e100};
        const double minPositive = std::ldexp(1.0, -1074);  // f64 的最小正次正规数
        for (double x : small) {
            XmInterval iv{x, x};
            XmInterval out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_IntervalExp(&iv, &out, &res), XM_OK,
                     "区间的指数（下溢）不是失败（03 篇 §5.1：下溢是正常结果）");
            c.Check(out.lo <= 0.0, "下溢的区间下界必须 <= 0（真值恒为极小的正数）");
            c.Check(out.hi >= minPositive,
                    "下溢的区间上界必须 >= f64 的最小正数（真值必在该区间内）");
            c.Check(out.hi > 0.0, "下溢的区间不得退化为 [0,0]（那不含真值）");

            XmBall b{x, 0.0};
            XmBall bout{0.0, 0.0};
            XmCertResult bres = MakeRes();
            c.Status(XmVerify_BallExp(&b, &bout, &bres), XM_OK,
                     "球的指数（下溢）不是失败（03 篇 §5.1：下溢是正常结果）");
            c.Check(bout.radius > 0.0, "下溢的球不得是零半径（那不含真值）");
            c.Check((bout.center - bout.radius) <= 0.0,
                    "下溢的球必须包含 0（真值是极小的正数）");
            c.Check((bout.center + bout.radius) > 0.0,
                    "下溢的球必须包含真值（上界必须 > 0）");
        }
    }

    return c.Report("VerifyBall");
}
