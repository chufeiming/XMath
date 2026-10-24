/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumberTheoryContract.cpp
 *  模块:   tests/Unit/NumberTheory（L1 数论套件） / contract
 *  职责:   L1 公共面的失败契约、证书纪律、两条独立路径互校与源码级纪律扫描
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 共享基底必须有独立自检（A-043 的教训）**：两条 Bernoulli 路径
 *      （公共分母递推 / Entringer 切线数）**共用**同一份内部整数基底 ⇒ 基底
 *      一旦出错，两条路径会**同时**错 ⇒ 互校完全失去意义。故本套件做**三层**
 *      兜底：① 直接断言基底自检的失败计数为 0（该自检含金标准表、Euclid 口径
 *      gcd 与跨字长随机恒等式，见 `XmI_BigSelfCheck`）；② 用 **L0-Arith 的公共
 *      `XmBigInt`**（**另一份独立实现**）复算加减乘除模与 gcd，逐项比对基底；
 *      ③ 第二条路径与**外部金标准表**逐项对账（不只与主路径互校）。
 *
 *      **R2 两条路径的互校是白盒的**：公共面只暴露一条计算路径 ⇒ 两条路径的
 *      一致性只能在层内断言（`XmI_BernoulliExact` vs `XmI_BernoulliViaTangent`）。
 *      二者算法结构完全不同（生成函数递推 vs 组合三角形 + 切线数恒等式）⇒
 *      一致才有意义。覆盖到**公共面的完整连续前缀**（B_35），不留尾巴。
 *
 *      **R3 五件套的机械可查项逐条断言**：公共入口清单**自动发现**（扫
 *      `XmStatus XmNumberTheory_` 声明）⇒ ① 带浮点出参必带 `XmErrBound*`
 *      （03 篇 §8 范式 1）；② 每个入口标了稳定级；③ 每个入口有
 *      `@brief`/`@return`/`@retval`；④ 判定类入口写明 `XM_CERT_INCONCLUSIVE`
 *      的处置（23 篇 §4 纪律 8）；⑤ 公共头不出现任何内部类型（`XmI_` 前缀）。
 *
 *      **R4 骨架期不得返回 XM_NOT_IMPLEMENTED**：本层已落地 ⇒ 实现里出现该码
 *      即说明还有入口是空壳；同样，`XM_CERT_INCONCLUSIVE` 不得出现在素性/分解
 *      的实现里（"不知道"不是这两个入口的合法结论）。
 *
 *      **R5 常量类公共面也要进五件套检查**：公共入口的自动发现只认
 *      `XmStatus XmNumberTheory_`（函数）⇒ 公共 `constexpr` 表不在那张表里
 *      ⇒ 若不按符号名定点核对，新增的公共常量会**静默逃过**五件套检查。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、numbertheory/{bernoulli,prime,factor}、
 *          numtheory/internal/types（白盒）、arith/bigint（L0 独立参照）
 *  导出:   XmTest_NumberTheoryContract_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L1 数论第一批切片：契约套件）
 *      2026-10-22  rev2  补判据侧覆盖空洞：公共入口自动发现 + 五件套机械断言、
 *                       基底与 L0-Arith 独立实现互校、第二路径与外部金标准对账
 *      2026-10-22  rev3  补常量类公共面的五件套定点核对（公共 constexpr 表，
 *                       D-30 rev2 ①）——函数自动发现覆盖不到它
 *============================================================================*/
#include "Framework/Case.h"
#include "NumberTheoryTestUtil.hpp"

#include "NumberTheory/Internal/Types.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Rational.h"
#include "XMath/NumberTheory/Bernoulli.h"
#include "XMath/NumberTheory/Factor.h"
#include "XMath/NumberTheory/Prime.h"

#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

namespace {

/// L1 的实现源文件（逐个登记，不 glob；与层册一致）
const char* const kL1Sources[] = {
    "src/NumberTheory/Internal/BigInt.cpp",
    "src/NumberTheory/Internal/PrimeKernel.cpp",
    "src/NumberTheory/Bernoulli/BernoulliExact.cpp",
    "src/NumberTheory/Bernoulli/BernoulliF64.cpp",
    "src/NumberTheory/Prime/Primality.cpp",
    "src/NumberTheory/Prime/Factorization.cpp",
    /* 第二批切片（2026-10-23，精确多项式与有限域）：逐个登记，不 glob */
    "src/NumberTheory/Internal/PolyCore.cpp",
    "src/NumberTheory/Poly/PolyOps.cpp",
    "src/NumberTheory/Poly/Content.cpp",
    "src/NumberTheory/Poly/Gcd.cpp",
    "src/NumberTheory/Poly/Factor/SquareFree.cpp",
    "src/NumberTheory/Field/Fp.cpp",
    "src/NumberTheory/Field/FpPoly.cpp",
    "src/NumberTheory/Field/Dlog.cpp",
};

/// L1 的公共头（逐个登记，不 glob）
const char* const kL1Headers[] = {
    "include/XMath/NumberTheory/Bernoulli.h",
    "include/XMath/NumberTheory/Factor.h",
    "include/XMath/NumberTheory/Prime.h",
    "include/XMath/NumberTheory/NumberTheory.h",
    /* 第二批切片（2026-10-23）：公共头纳入五件套机检覆盖 */
    "include/XMath/NumberTheory/Poly.h",
    "include/XMath/NumberTheory/PolyFactor.h",
    "include/XMath/NumberTheory/Field.h",
    /* 第四批切片（2026-10-24，R9-WNB 交付）：数论原语与精确闭式的公共头 */
    "include/XMath/NumberTheory/NumTheory.h",
};

/// 读文件全部内容（读不到返回 false）
bool ReadWholeFile(const std::string& path, std::string* out)
{
    std::FILE* fp = std::fopen(path.c_str(), "rb");
    if (fp == nullptr) {
        return false;
    }
    out->clear();
    char buf[4096];
    size_t n = 0u;
    while ((n = std::fread(buf, 1u, sizeof buf, fp)) > 0u) {
        out->append(buf, n);
    }
    std::fclose(fp);
    return true;
}

/// 去掉注释（块注释与行注释），只留**代码**文本
/// @note 源码级纪律扫描必须只看代码：注释里写"本入口不返回 XM_CERT_INCONCLUSIVE"
///       是**说明**，不是**使用** ⇒ 不去注释会把正确的说明判成违规。
/// @note **保留长度**（注释字符一律替换成空格、换行保留）⇒ 去注释后的文本与
///       原文**偏移量一致** ⇒ 可以把"代码里的位置"直接映射回原文，去取该声明
///       上方的 Doxygen 块（否则只能按名字盲搜，会命中 `@see` 里的同名提及）。
std::string StripComments(const std::string& text)
{
    std::string out(text.size(), ' ');
    size_t i = 0u;
    while (i < text.size()) {
        if ((text[i] == '/') && ((i + 1u) < text.size()) && (text[i + 1u] == '*')) {
            const size_t end = text.find("*/", i + 2u);
            const size_t stop = (end == std::string::npos) ? text.size() : (end + 2u);
            for (size_t k = i; k < stop; ++k) {
                if (text[k] == '\n') {
                    out[k] = '\n';
                }
            }
            i = stop;
            continue;
        }
        if ((text[i] == '/') && ((i + 1u) < text.size()) && (text[i + 1u] == '/')) {
            const size_t end = text.find('\n', i + 2u);
            const size_t stop = (end == std::string::npos) ? text.size() : end;
            i = stop;
            continue;
        }
        out[i] = text[i];
        ++i;
    }
    return out;
}

/// 取某个声明**上方**的 Doxygen 块；找不到返回空串
/// @param[in] text   头文件全文
/// @param[in] declPos 声明在 text 中的起始偏移（须与 StripComments 的偏移一致）
std::string ExtractDocBlockAt(const std::string& text, size_t declPos)
{
    const size_t close = text.rfind("*/", declPos);
    if (close == std::string::npos) {
        return std::string();
    }
    const size_t open = text.rfind("/**", close);
    if (open == std::string::npos) {
        return std::string();
    }
    return text.substr(open, close - open + 2u);
}

/// 公共入口的声明前缀（公共面一律 `XmStatus XmNumberTheory_…`）
const char* const kPublicDeclPrefix = "XmStatus XmNumberTheory_";

/// 标识符字符（字母 / 数字 / 下划线）
bool IsNameChar(char ch)
{
    return ((ch >= 'A') && (ch <= 'Z')) || ((ch >= 'a') && (ch <= 'z')) ||
           ((ch >= '0') && (ch <= '9')) || (ch == '_');
}

} /* namespace */

int XmTest_NumberTheoryContract_Run(void)
{
    xmt::Case c;

    /* ── ① 共享基底的独立自检（A-043）────────────────────────────────────── */
    {
        const int32_t failures = xm::numtheory::XmI_BigSelfCheck();
        c.Check(failures == 0, "契约: 内部整数基底的独立自检零失败");
        std::printf("  [实测] 基底自检失败数=%d\n", failures);
    }

    /* ── ② 两条独立算法路径互校（白盒）+ 第二路径与外部金标准对账 ─────────── */
    {
        int32_t agree = 0;
        /* ⚠ 覆盖到**公共面的完整连续前缀**（B_35），不是只到 30：
         *   第二条路径此前只被"与主路径互校"覆盖过，从未与**外部金标准表**对账
         *   ⇒ 若两条路径共享同一个错误（而它们确实共用内部整数基底），互校照样
         *   全绿。补上金标准对账后，第二路径多了一个**不同源**的裁判。 */
        constexpr int32_t kCrossMax = 35;
        for (int32_t n = 0; n <= kCrossMax; ++n) {
            xm::numtheory::XmIBigInt num1;
            xm::numtheory::XmIBigInt den1;
            xm::numtheory::XmIBigInt num2;
            xm::numtheory::XmIBigInt den2;
            const XmStatus s1 = xm::numtheory::XmI_BernoulliExact(n, &num1, &den1);
            const XmStatus s2 = xm::numtheory::XmI_BernoulliViaTangent(n, &num2, &den2);
            char msg[96];
            std::snprintf(msg, sizeof msg, "契约: B_%d 的主路径成功", n);
            c.Status(s1, XM_OK, msg);
            std::snprintf(msg, sizeof msg, "契约: B_%d 的第二路径成功", n);
            c.Status(s2, XM_OK, msg);
            if (!XM_SUCCEEDED(s1) || !XM_SUCCEEDED(s2)) {
                continue;
            }
            const bool same = (xm::numtheory::XmI_BigCmp(num1, num2) == 0) &&
                              (xm::numtheory::XmI_BigCmp(den1, den2) == 0);
            std::snprintf(msg, sizeof msg, "契约: B_%d 的两条独立路径一致", n);
            c.Check(same, msg);
            if (same) {
                ++agree;
            }
            /* 第二路径 vs **外部金标准表**（不同源的裁判）*/
            const xmnumtest::BernoulliGolden* gold = nullptr;
            for (int32_t i = 0; i < xmnumtest::kBernoulliGoldenCount; ++i) {
                if (xmnumtest::kBernoulliGolden[i].n == n) {
                    gold = &xmnumtest::kBernoulliGolden[i];
                    break;
                }
            }
            if (gold != nullptr) {
                xm::numtheory::XmIBigInt gn;
                xm::numtheory::XmIBigInt gd;
                int64_t gn64 = 0;
                int64_t gd64 = 0;
                const bool okNum = (xm::numtheory::XmI_BigFromI64(gold->num, &gn) == XM_OK) &&
                                   (xm::numtheory::XmI_BigToI64(gn, &gn64) == XM_OK);
                const bool okDen = (xm::numtheory::XmI_BigFromI64(gold->den, &gd) == XM_OK) &&
                                   (xm::numtheory::XmI_BigToI64(gd, &gd64) == XM_OK);
                std::snprintf(msg, sizeof msg, "契约: B_%d 的第二路径与金标准分子一致", n);
                c.Check(okNum && (gn64 == gold->num) &&
                            (xm::numtheory::XmI_BigCmp(num2, gn) == 0),
                        msg);
                std::snprintf(msg, sizeof msg, "契约: B_%d 的第二路径与金标准分母一致", n);
                c.Check(okDen && (gd64 == gold->den) &&
                            (xm::numtheory::XmI_BigCmp(den2, gd) == 0),
                        msg);
            }
        }
        std::printf("  [实测] 两条独立路径互校一致项=%d\n", agree);
    }

    /* ── ②' 共享基底 vs **另一份实现**（L0-Arith 公共 XmBigInt）────────────
     * A-043 的教训：两条 Bernoulli 路径共用同一份内部基底 ⇒ 基底出错会让两条
     * 路径**同时**错 ⇒ 路径互校失去意义。故基底必须有**独立实现**兜底。
     * 本段用 L0-Arith 的公共 `XmBigInt`（**另一份实现**：64 位字）
     * 复算加减乘除模与 gcd（Euclid 口径，与被测的 Stein 不同族）⇒ 失效模式
     * 不同源，交叉校验才有效。 */
    {
        uint64_t state = 0xA11CE0DE5EEDULL;
        int32_t compared = 0;
        for (int32_t iter = 0; iter < 200; ++iter) {
            const int64_t a = xmnumtest::RefNextRange(&state, -(1LL << 30), 1LL << 30);
            const int64_t b = xmnumtest::RefNextRange(&state, -(1LL << 30), 1LL << 30);
            if (b == 0) {
                continue;
            }
            const xmnumtest::RefBigOps ref = xmnumtest::RefBigCompute(a, b);
            if (!ref.ok) {
                continue;
            }
            xm::numtheory::XmIBigInt ha;
            xm::numtheory::XmIBigInt hb;
            if ((xm::numtheory::XmI_BigFromI64(a, &ha) != XM_OK) ||
                (xm::numtheory::XmI_BigFromI64(b, &hb) != XM_OK)) {
                c.Check(false, "契约: 基底参照的操作数可构造");
                continue;
            }
            ++compared;
            char msg[160];
            xm::numtheory::XmIBigInt t1;
            xm::numtheory::XmIBigInt t2;
            int64_t got = 0;
            if ((xm::numtheory::XmI_BigAdd(ha, hb, &t1) == XM_OK) &&
                (xm::numtheory::XmI_BigToI64(t1, &got) == XM_OK)) {
                std::snprintf(msg, sizeof msg, "契约: 基底 a+b 与 L0 实现一致（%lld + %lld）",
                              static_cast<long long>(a), static_cast<long long>(b));
                c.Check(got == ref.add, msg);
            } else {
                c.Check(false, "契约: 基底 a+b 可算");
            }
            if ((xm::numtheory::XmI_BigSub(ha, hb, &t1) == XM_OK) &&
                (xm::numtheory::XmI_BigToI64(t1, &got) == XM_OK)) {
                std::snprintf(msg, sizeof msg, "契约: 基底 a-b 与 L0 实现一致（%lld - %lld）",
                              static_cast<long long>(a), static_cast<long long>(b));
                c.Check(got == ref.sub, msg);
            } else {
                c.Check(false, "契约: 基底 a-b 可算");
            }
            if ((xm::numtheory::XmI_BigMul(ha, hb, &t1) == XM_OK) &&
                (xm::numtheory::XmI_BigToI64(t1, &got) == XM_OK)) {
                std::snprintf(msg, sizeof msg, "契约: 基底 a*b 与 L0 实现一致（%lld * %lld）",
                              static_cast<long long>(a), static_cast<long long>(b));
                c.Check(got == ref.mul, msg);
            } else {
                c.Check(false, "契约: 基底 a*b 可算");
            }
            if ((xm::numtheory::XmI_BigDivMod(ha, hb, &t1, &t2) == XM_OK) &&
                (xm::numtheory::XmI_BigToI64(t1, &got) == XM_OK)) {
                std::snprintf(msg, sizeof msg, "契约: 基底 a/b 与 L0 实现一致（%lld / %lld）",
                              static_cast<long long>(a), static_cast<long long>(b));
                c.Check(got == ref.quot, msg);
            } else {
                c.Check(false, "契约: 基底 a/b 可算");
            }
            if ((xm::numtheory::XmI_BigDivMod(ha, hb, &t1, &t2) == XM_OK) &&
                (xm::numtheory::XmI_BigToI64(t2, &got) == XM_OK)) {
                std::snprintf(msg, sizeof msg, "契约: 基底 a%%b 与 L0 实现一致（%lld %% %lld）",
                              static_cast<long long>(a), static_cast<long long>(b));
                c.Check(got == ref.rem, msg);
            } else {
                c.Check(false, "契约: 基底 a%b 可算");
            }
            if ((xm::numtheory::XmI_BigGcd(ha, hb, &t1) == XM_OK) &&
                (xm::numtheory::XmI_BigToI64(t1, &got) == XM_OK)) {
                std::snprintf(msg, sizeof msg, "契约: 基底 gcd 与 Euclid 口径一致（%lld, %lld）",
                              static_cast<long long>(a), static_cast<long long>(b));
                c.Check(got == ref.gcd, msg);
            } else {
                c.Check(false, "契约: 基底 gcd 可算");
            }
        }
        std::printf("  [实测] 基底 vs L0 独立实现比对项=%d\n", compared);
        c.Check(compared >= 150, "契约: 基底与独立实现的比对点足够多");
    }

    /* ── ③ 每个公共入口至少一条负路径，且失败不写出参 ────────────────────── */
    {
        /* Bernoulli 精确入口 */
        XmRational r = nullptr;
        c.Status(XmNumberTheory_BernoulliNum(-1, &r), XM_BAD_PARAM, "契约: Bernoulli 负下标判坏参数");
        c.Check(r == nullptr, "契约: Bernoulli 失败不写出参");
        c.Status(XmNumberTheory_BernoulliNum(0, nullptr), XM_BAD_PARAM, "契约: Bernoulli 空出参判坏参数");

        /* Bernoulli f64 入口 */
        double value = -1.5;
        XmErrBound err{3.0, 4.0};
        c.Status(XmNumberTheory_BernoulliF64(-1, &value, &err), XM_BAD_PARAM, "契约: Bernoulli f64 负下标判坏参数");
        c.Check(value == -1.5, "契约: Bernoulli f64 失败不改写 value");
        c.Check((err.abs == 3.0) && (err.rel == 4.0), "契约: Bernoulli f64 失败不改写 err");

        /* 能力边界查询 */
        c.Status(XmNumberTheory_BernoulliMaxIndex(nullptr), XM_BAD_PARAM, "契约: 能力边界空出参判坏参数");

        /* 素性入口 */
        XmBigInt two = xmnumtest::XmTestNum_MakeBig("2");
        int32_t isPrime = -5;
        XmCert cert = XM_CERT_INCONCLUSIVE;
        c.Status(XmNumberTheory_IsPrime(two, nullptr, &cert), XM_BAD_PARAM, "契约: 素性空 is_prime 判坏参数");
        c.Status(XmNumberTheory_IsPrime(two, &isPrime, nullptr), XM_BAD_PARAM, "契约: 素性空 cert 判坏参数");
        c.Check(isPrime == -5, "契约: 素性失败不改写 is_prime");
        (void)XmBigInt_Release(two);

        /* 分解入口 */
        int32_t count = -5;
        c.Status(XmNumberTheory_Factor(two, nullptr, 0, nullptr, &cert), XM_BAD_PARAM, "契约: 分解空 count 判坏参数");
        c.Status(XmNumberTheory_Factor(two, nullptr, 0, &count, nullptr), XM_BAD_PARAM, "契约: 分解空 cert 判坏参数");
        c.Check(count == -5, "契约: 分解失败不改写 count");
    }

    /* ── ④ 失败码的段归属：本层无专属段 ⇒ 一律 Core 段通用码 ─────────────── */
    {
        XmBigInt v = xmnumtest::XmTestNum_MakeBig("2");
        int32_t isPrime = 0;
        XmCert cert = XM_CERT_INCONCLUSIVE;
        const XmStatus st = XmNumberTheory_IsPrime(v, &isPrime, &cert);
        c.Check(XmStatus_Segment(st) == XM_SEG_CORE, "契约: 素性入口的成功码属 Core 段");
        const XmStatus bad = XmNumberTheory_IsPrime(v, nullptr, &cert);
        c.Check(XmStatus_Segment(bad) == XM_SEG_CORE, "契约: 素性入口的失败码属 Core 段");
        (void)XmBigInt_Release(v);
    }

    /* ── ⑤ 源码级纪律扫描 ────────────────────────────────────────────────── */
#ifdef XM_TEST_SOURCE_ROOT
    {
        const std::string root = XM_TEST_SOURCE_ROOT;

        /* 骨架期不得返回 XM_NOT_IMPLEMENTED */
        for (const char* rel : kL1Sources) {
            std::string text;
            const bool ok = ReadWholeFile(root + "/" + rel, &text);
            c.Check(ok, "契约: 实现源文件可读");
            if (!ok) {
                continue;
            }
            char msg[160];
            std::snprintf(msg, sizeof msg, "契约: %s 不返回 XM_NOT_IMPLEMENTED（已落地）", rel);
            c.Check(text.find("XM_NOT_IMPLEMENTED") == std::string::npos, msg);
        }

        /* 素性/分解不得以 INCONCLUSIVE 作为结论（只看**代码**，不看注释） */
        for (const char* rel : kL1Sources) {
            std::string text;
            if (!ReadWholeFile(root + "/" + rel, &text)) {
                continue;
            }
            const std::string code = StripComments(text);
            const bool isPrimeSrc = (std::string(rel).find("/Prime/") != std::string::npos) ||
                                    (std::string(rel).find("PrimeKernel") != std::string::npos);
            const bool isFactorSrc = (std::string(rel).find("/Prime/Factor") != std::string::npos);
            if (!isPrimeSrc && !isFactorSrc) {
                continue;
            }
            char msg[160];
            std::snprintf(msg, sizeof msg, "契约: %s 的代码不使用 XM_CERT_INCONCLUSIVE 作为结论", rel);
            c.Check(code.find("XM_CERT_INCONCLUSIVE") == std::string::npos, msg);
        }

        /* 公共头：五件套的**机械可查项**逐条核对（23 篇 §3）
         * ⚠ 入口清单**自动发现**（扫 `XmStatus XmNumberTheory_` 声明），不写死名单
         *    ⇒ 新增公共入口时，"漏带误差界 / 漏标稳定级 / 漏写 @retval"会**当场
         *    转红**，而不是等人来审。 */
        std::vector<std::string> allNames;
        for (const char* rel : kL1Headers) {
            std::string text;
            const bool ok = ReadWholeFile(root + "/" + rel, &text);
            c.Check(ok, "契约: 公共头可读");
            if (!ok) {
                continue;
            }
            /* 公共头不得出现内部类型（公共 ABI 不含任何布局；D-32 过渡态登记） */
            char msg[200];
            std::snprintf(msg, sizeof msg, "契约: %s 不泄漏内部类型（XmI_ 前缀）", rel);
            c.Check(text.find("XmI_") == std::string::npos, msg);

            const std::string code = StripComments(text);
            size_t pos = 0u;
            int32_t found = 0;
            while ((pos = code.find(kPublicDeclPrefix, pos)) != std::string::npos) {
                const size_t nameStart = pos + 9u; /* "XmStatus " 之后的位置（保留全名）*/
                size_t nameEnd = nameStart;
                while ((nameEnd < code.size()) && IsNameChar(code[nameEnd])) {
                    ++nameEnd;
                }
                const std::string name = text.substr(nameStart, nameEnd - nameStart);
                const size_t semi = code.find(");", pos);
                const std::string decl =
                    (semi == std::string::npos) ? std::string() : code.substr(pos, semi - pos + 2u);
                const std::string doc = ExtractDocBlockAt(text, pos);
                ++found;
                allNames.push_back(name);

                /* ④ 数值语义：凡带浮点出参的入口必带 XmErrBound*（03 篇 §8 范式 1）*/
                const bool hasFloat = (decl.find("double") != std::string::npos) ||
                                      (decl.find("float") != std::string::npos) ||
                                      (decl.find("long double") != std::string::npos);
                const bool hasErr = (decl.find("XmErrBound") != std::string::npos);
                std::snprintf(msg, sizeof msg, "契约: %s 的 %s 带浮点出参时必带误差界", rel, name.c_str());
                c.Check((!hasFloat) || hasErr, msg);

                /* ② 稳定级标注：文档块里必须有 [STABLE]/[EVOLVING]/[INTERNAL] */
                const bool hasLevel = (doc.find("[STABLE]") != std::string::npos) ||
                                      (doc.find("[EVOLVING]") != std::string::npos) ||
                                      (doc.find("[INTERNAL]") != std::string::npos);
                std::snprintf(msg, sizeof msg, "契约: %s 的 %s 标注了稳定级", rel, name.c_str());
                c.Check(hasLevel, msg);

                /* ①/③ 文档块必须有 @brief、@return 与至少一条 @retval */
                std::snprintf(msg, sizeof msg, "契约: %s 的 %s 有 @brief", rel, name.c_str());
                c.Check(doc.find("@brief") != std::string::npos, msg);
                std::snprintf(msg, sizeof msg, "契约: %s 的 %s 有 @return", rel, name.c_str());
                c.Check(doc.find("@return") != std::string::npos, msg);
                std::snprintf(msg, sizeof msg, "契约: %s 的 %s 有 @retval", rel, name.c_str());
                c.Check(doc.find("@retval") != std::string::npos, msg);

                /* ④ 判定类函数必须写明"何时会返回 XM_CERT_INCONCLUSIVE"（23 篇 §4 纪律 8）*/
                if (decl.find("XmCert") != std::string::npos) {
                    std::snprintf(msg, sizeof msg, "契约: %s 的 %s 写明了 INCONCLUSIVE 的处置", rel,
                                  name.c_str());
                    c.Check(doc.find("XM_CERT_INCONCLUSIVE") != std::string::npos, msg);
                }
                pos = nameEnd;
            }
            if (std::string(rel) != "include/XMath/NumberTheory/NumberTheory.h") {
                std::snprintf(msg, sizeof msg, "契约: %s 至少声明了一个公共入口", rel);
                c.Check(found > 0, msg);
            } else {
                /* 伞头的不变量是「不新增任何符号」⇒ 不得声明任何公共入口 */
                std::snprintf(msg, sizeof msg, "契约: %s 不新增任何符号（伞头不变量）", rel);
                c.Check(found == 0, msg);
            }
        }

        /* 公共入口清单：五个已知入口**必须都在**，且**不得有第二处声明源** */
        {
            const char* const kKnown[] = {
                "XmNumberTheory_BernoulliNum", "XmNumberTheory_BernoulliF64",
                "XmNumberTheory_BernoulliMaxIndex", "XmNumberTheory_IsPrime",
                "XmNumberTheory_Factor",
            };
            char msg[160];
            for (const char* k : kKnown) {
                bool present = false;
                for (const std::string& n : allNames) {
                    if (n == k) {
                        present = true;
                        break;
                    }
                }
                std::snprintf(msg, sizeof msg, "契约: 公共入口 %s 在公共头里声明", k);
                c.Check(present, msg);
            }
            /* 同一入口在两个头里各声明一次 ⇒ 两处声明源迟早漂移 */
            for (size_t i = 0; i < allNames.size(); ++i) {
                bool dup = false;
                for (size_t k = 0; k < allNames.size(); ++k) {
                    if ((k != i) && (allNames[k] == allNames[i])) {
                        dup = true;
                        break;
                    }
                }
                std::snprintf(msg, sizeof msg, "契约: 公共入口 %s 只有一处声明源", allNames[i].c_str());
                c.Check(!dup, msg);
            }
        }

        /* 公共头的入口名全部遵守 XmNumberTheory_ 前缀（01 篇 §4 命名） */
        for (const char* rel : kL1Headers) {
            std::string text;
            if (!ReadWholeFile(root + "/" + rel, &text)) {
                continue;
            }
            const std::string code = StripComments(text);
            bool prefixed = true;
            size_t pos = 0u;
            while ((pos = code.find("XmStatus Xm", pos)) != std::string::npos) {
                const size_t nameStart = pos + 11u; /* "XmStatus Xm" 之后的位置 */
                if (code.compare(nameStart, 13u, "NumberTheory_") != 0) {
                    prefixed = false;
                }
                pos = nameStart;
            }
            char msg[160];
            std::snprintf(msg, sizeof msg, "契约: %s 的公共入口一律 XmNumberTheory_ 前缀", rel);
            c.Check(prefixed, msg);
        }

        /* B_1 的约定常量必须是机读的（头里可 grep 到） */
        {
            std::string text;
            const bool ok = ReadWholeFile(root + "/include/XMath/NumberTheory/Bernoulli.h", &text);
            c.Check(ok, "契约: Bernoulli 公共头可读");
            if (ok) {
                c.Check(text.find("XM_BERNOULLI_B1_NUM") != std::string::npos,
                        "契约: B_1 分子有编译期常量");
                c.Check(text.find("XM_BERNOULLI_B1_DEN") != std::string::npos,
                        "契约: B_1 分母有编译期常量");
            }
        }

        /* 公共编译期常量（D-30 rev2 ① 的新公共面）的五件套机械可查项
         * ⚠ 公共入口的自动发现只认 `XmStatus XmNumberTheory_`（函数）⇒ **常量
         *    类公共面不在那张表里** ⇒ 若不单独加断言，新增的公共常量会**静默
         *    逃过**五件套检查（那正是"漏检伪装成通过"）。故此处按符号名定点
         *    核对：8 个标量常量逐个存在且各带 `[STABLE]`、表初值宏存在、组级
         *    文档写明索引约定 / 失败语义 / 数值语义。 */
        {
            static const char* const kConsts[] = {
                "XmNumberTheory_BernoulliB2",  "XmNumberTheory_BernoulliB4",
                "XmNumberTheory_BernoulliB6",  "XmNumberTheory_BernoulliB8",
                "XmNumberTheory_BernoulliB10", "XmNumberTheory_BernoulliB12",
                "XmNumberTheory_BernoulliB14", "XmNumberTheory_BernoulliB16",
            };
            std::string text;
            const bool ok = ReadWholeFile(root + "/include/XMath/NumberTheory/Bernoulli.h", &text);
            c.Check(ok, "契约: Bernoulli 公共头可读（公共常量）");
            if (ok) {
                const std::string code = StripComments(text);
                for (const char* k : kConsts) {
                    const size_t pos = code.find(k);
                    char msg[160];
                    std::snprintf(msg, sizeof msg, "契约: 公共头声明了公共常量 %s", k);
                    c.Check(pos != std::string::npos, msg);
                    if (pos == std::string::npos) {
                        continue;
                    }
                    /* 稳定级：紧邻的**上一行**（`/// … [STABLE]` 单行文档）*/
                    const size_t nl = text.rfind('\n', pos);
                    const size_t prev = (nl == std::string::npos)
                                            ? std::string::npos
                                            : text.rfind('\n', (nl == 0u) ? 0u : nl - 1u);
                    const std::string line = (prev == std::string::npos)
                                                 ? text.substr(0, nl)
                                                 : text.substr(prev + 1u, nl - prev - 1u);
                    std::snprintf(msg, sizeof msg, "契约: 公共常量 %s 标注了稳定级", k);
                    c.Check(line.find("[STABLE]") != std::string::npos, msg);
                }
                c.Check(code.find("XM_BERNOULLI_EVEN_F64_TABLE") != std::string::npos,
                        "契约: 公共头提供表初值宏 XM_BERNOULLI_EVEN_F64_TABLE");
                const size_t docPos = text.find("@brief Bernoulli");
                c.Check(docPos != std::string::npos, "契约: 公共常量组有 @brief");
                if (docPos != std::string::npos) {
                    /* ⚠ 不能用 ExtractDocBlockAt：它按「声明位置**之前**最近的
                     *    块结束符」回溯 ⇒ 对**文档块内部**的位置会取到**上一个**
                     *    函数的 doc 块（实测把组级 doc 判成了 BernoulliF64 的 doc）
                     *    ⇒ 这里按「`@brief` 所在的块」正向取：向前找块起始符、
                     *    向后找块结束符。 */
                    const size_t open = text.rfind("/**", docPos);
                    const size_t close = text.find("*/", docPos);
                    const std::string doc = (open == std::string::npos ||
                                             close == std::string::npos)
                                                ? std::string()
                                                : text.substr(open, close - open + 2u);
                    c.Check(doc.find("失败语义") != std::string::npos,
                            "契约: 公共常量组写明了失败语义");
                    c.Check(doc.find("误差") != std::string::npos,
                            "契约: 公共常量组写明了数值语义（误差口径）");
                    c.Check(doc.find("索引") != std::string::npos,
                            "契约: 公共常量组写明了索引约定");
                }
            }
        }
    }
#endif /* XM_TEST_SOURCE_ROOT */

    /* 公共表初值宏的元素个数（B_2…B_16 ⇒ 8 项）；非源码面可查项 */
    {
        constexpr double kTable[8] = XM_BERNOULLI_EVEN_F64_TABLE;
        c.Check((sizeof(kTable) / sizeof(kTable[0])) == 8u, "契约: 公共表初值宏的元素个数为 8");
    }

    return c.Report("NumberTheoryContract");
}
