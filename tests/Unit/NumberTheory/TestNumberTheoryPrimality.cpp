/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumberTheoryPrimality.cpp
 *  模块:   tests/Unit/NumberTheory（L1 数论套件） / primality
 *  职责:   素性判定的结论、可判定性证书、边界语义与确定性
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 结论的 oracle 是「完全试除」**：被测走 Miller–Rabin / Lucas 判据，
 *      参照走 O(√n) 的试除（见助手 R1）⇒ 两者失效模式不同源。对 n ≥ 2^32
 *      试除不经济，改用**独立因子证书**（给出一个真因子并验证整除）⇒ 合数结论
 *      同样有外部证据，不靠"被测说它是合数"。
 *
 *      **R2 必须覆盖强伪素数**：若只测随机数，被测可能只实现了底数 2 的
 *      Miller–Rabin 而照样"看起来对"。本套件固定收录
 *      341550071728321（对底数 2,3,5,7,11,13,17 都通过的第一个强伪素数）与
 *      3825123056546413051（对前 9 个底数都通过的第一个）⇒ 被测必须给合数结论。
 *
 *      **R3 证书四态必须被区分**：`XM_CERT_INCONCLUSIVE`（"不知道"）**不得**
 *      作为本入口的结论出现；可表示的 n **可以越过**确定性阈值（幅值上限由
 *      `XmBigInt_MaxBits` 报告，**远大于**该阈值）⇒ 证书**可以是**
 *      `XM_CERT_UNVERIFIED`（概率路径），**不是**恒为 `XM_CERT_EXACT`。
 *      证书与结论**分别断言**（只给结论不给证书的接口没法用）。
 *
 *      **R4 边界语义逐条钉死**：n < 2 是**输入非法**（0 与 1 既非素也非合数）
 *      ⇒ 坏参数且**不写出参**；n = 2 是最小素数 ⇒ 正常路径。
 *
 *      **R5 概率路径与确定性路径必须逐项一致（05 篇 §6 锚点 4）**：阈值内的
 *      确定性 Miller–Rabin 与阈值外的 BPSW 概率路径是**两套独立判据**；二者在
 *      阈值内必须给出同一结论。概率路径在**公共面**上**可达**（幅值上限由
 *      `XmBigInt_MaxBits` 报告，**远大于**确定性阈值 ⇒ 可表示的 n 能越过阈值），
 *      故该断言取**白盒**形态（层内核可达 ⇒ 断言可执行，不是空承诺）；取样用
 *      固定种子的伪随机，并混入 16 个已知 Carmichael 数（只测随机数会漏掉
 *      这类反例）。
 *
 *      **R6 已知反例必须落成**回归用例**（D-34 裁定）**：15841 = 7·31·73 与
 *      29341 = 13·37·61 会被**普通 Lucas 判据**放行 ⇒ 它们是弱判据的已知反例；
 *      二者都**低于确定性阈值** ⇒ 落在**公共契约域内** ⇒ 公共入口必须给出
 *      「合数 + XM_CERT_EXACT」。这两个数同时是 **Carmichael 数**（用 Korselt
 *      判据独立核对 ⇒ 机检事实，不是记忆）。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、numbertheory/prime、arith/bigint、
 *          numtheory/internal/types（白盒）
 *  导出:   XmTest_NumberTheoryPrimality_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L1 数论第一批切片：素性套件）
 *      2026-10-22  rev2  补锚点 4：概率路径（BPSW）与确定性路径的逐项互校
 *      2026-10-22  rev3  落 D-34 裁定：两个已知反例（15841 / 29341）与 14 个
 *                       Carmichael 数落成**公共面**回归用例（合数 + EXACT 证书），
 *                       并用 Korselt 判据独立核对「反例同时也是 Carmichael 数」
 *      2026-10-23  rev4  补锚点：证书取值的**两个域**都钉死——阈值内（104729）
 *                       ⇒ XM_CERT_EXACT；阈值外（M89 = 2^89-1）⇒
 *                       XM_CERT_UNVERIFIED ⇒ 把「cert 恒为 XM_CERT_EXACT」这句
 *                       **已被实测推翻**的旧说法变成**在册断言**（W22-2；
 *                       05 篇 §5 / §7.8 / §7.10.8 已按此重估）
 *============================================================================*/
#include "Framework/Case.h"
#include "NumberTheoryTestUtil.hpp"

#include "NumberTheory/Internal/Types.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/NumberTheory/Prime.h"

#include <cstdint>
#include <cstdio>

namespace {

/// 素性用例：十进制串 + 期望结论 + 独立证据
struct PrimeCase {
    const char* dec;    ///< 待判定的十进制串
    bool is_prime;      ///< 期望结论
    const char* factor; ///< 非空 ⇒ 合数的**独立因子证书**（可整除 dec）
    const char* note;    ///< 用例说明（失败时随消息打印）
};

const PrimeCase kPrimeCases[] = {
    /* ── 小素数（试除 oracle 可覆盖）──────────────────────────────────────── */
    {"2", true, nullptr, "最小素数"},
    {"3", true, nullptr, "最小奇素数"},
    {"5", true, nullptr, ""},
    {"7", true, nullptr, ""},
    {"11", true, nullptr, ""},
    {"13", true, nullptr, ""},
    {"17", true, nullptr, ""},
    {"19", true, nullptr, ""},
    {"23", true, nullptr, ""},
    {"29", true, nullptr, ""},
    {"31", true, nullptr, ""},
    {"37", true, nullptr, ""},
    {"41", true, nullptr, ""},
    {"97", true, nullptr, ""},
    {"9973", true, nullptr, ""},
    {"65537", true, nullptr, "费马素数 F4"},
    {"999983", true, nullptr, ""},
    {"1000003", true, nullptr, ""},
    {"1000033", true, nullptr, ""},
    {"2147483647", true, nullptr, "梅森素数 2^31-1"},
    {"4294967291", true, nullptr, "2^32-5"},
    {"1000000007", true, nullptr, ""},
    {"1000000009", true, nullptr, ""},
    {"999999937", true, nullptr, ""},

    /* ── 合数（小规模：因子证书 + 试除 oracle 双证）───────────────────────── */
    {"0", false, nullptr, "零：非法输入（另在边界段断言）"},
    {"1", false, nullptr, "一：非法输入（另在边界段断言）"},
    {"4", false, "2", "2^2"},
    {"6", false, "2", ""},
    {"8", false, "2", "2^3"},
    {"9", false, "3", "3^2"},
    {"10", false, "2", ""},
    {"12", false, "2", ""},
    {"15", false, "3", ""},
    {"21", false, "3", ""},
    {"25", false, "5", "5^2"},
    {"27", false, "3", "3^3"},
    {"100", false, "2", ""},
    {"1000", false, "2", ""},
    {"1000001", false, "101", "101 × 9901"},
    {"2147483649", false, "3", "2^31+1 = 3 × 715827883"},
    {"4294967295", false, "3", "2^32-1 = 3×5×17×257×65537"},
    {"1000000016000000063", false, "1000000007", "1000000007 × 1000000009"},
    {"341550071728321", false, "10670053", "对前 7 个底数都通过的第一个强伪素数"},
    {"3825123056546413051", false, "149491", "对前 9 个底数都通过的第一个强伪素数"},
    /* ── 普通 Lucas 判据的已知反例（D-34 裁定：必须登记 + 回归）────────────
     * 这两个数会被**普通 Lucas 判据**放行为 probable prime ⇒ 它们是弱判据的
     * 已知反例；但二者都**低于确定性阈值**（3.317×10²⁴）⇒ 落在**公共契约域内**
     * ⇒ 公共入口必须给出「合数 + XM_CERT_EXACT」（确定性路径的证明性结论）。
     * 附独立因子证书（试除 oracle 覆盖 n < 2^32 ⇒ 结论另有独立裁判）。 */
    {"15841", false, "7", "普通 Lucas 伪素数（已知反例）：7·31·73（Carmichael 数）"},
    {"29341", false, "13", "普通 Lucas 伪素数（已知反例）：13·37·61（Carmichael 数）"},
};

constexpr int32_t kPrimeCaseCount =
    static_cast<int32_t>(sizeof(kPrimeCases) / sizeof(kPrimeCases[0]));

/// 哨兵值（用于验证"失败不写出参"）
constexpr int32_t kSentinelPrime = -7;

} /* namespace */

int XmTest_NumberTheoryPrimality_Run(void)
{
    xmt::Case c;
    int32_t checked = 0;
    int32_t oracleChecked = 0;

    for (int32_t i = 0; i < kPrimeCaseCount; ++i) {
        const PrimeCase& k = kPrimeCases[i];
        /* 0 与 1 是**输入非法**，不是合数判定 ⇒ 单独在边界段断言 */
        if ((k.dec[0] == '0') && (k.dec[1] == '\0')) {
            continue;
        }
        if ((k.dec[0] == '1') && (k.dec[1] == '\0')) {
            continue;
        }

        XmBigInt v = xmnumtest::XmTestNum_MakeBig(k.dec);
        char msg[160];
        std::snprintf(msg, sizeof msg, "素性: %s 可构造（%s）", k.dec, k.note);
        c.Check(v != nullptr, msg);
        if (v == nullptr) {
            continue;
        }

        int32_t isPrime = kSentinelPrime;
        XmCert cert = XM_CERT_INCONCLUSIVE;
        const XmStatus st = XmNumberTheory_IsPrime(v, &isPrime, &cert);
        std::snprintf(msg, sizeof msg, "素性: %s 判定成功（%s）", k.dec, k.note);
        c.Status(st, XM_OK, msg);
        if (XM_SUCCEEDED(st)) {
            ++checked;
            std::snprintf(msg, sizeof msg, "素性: %s 的结论 = %d（期望 %d）", k.dec, isPrime,
                          static_cast<int>(k.is_prime));
            c.Check((isPrime != 0) == k.is_prime, msg);
            /* 证书：不得是"不知道"；**本表用例**全部落在确定性阈值内 ⇒ 恒 EXACT */
            std::snprintf(msg, sizeof msg, "素性: %s 的证书不是 INCONCLUSIVE", k.dec);
            c.Check(cert != XM_CERT_INCONCLUSIVE, msg);
            std::snprintf(msg, sizeof msg, "素性: %s 的证书 = EXACT", k.dec);
            c.Check(cert == XM_CERT_EXACT, msg);
        }

        /* ── 独立 oracle ─────────────────────────────────────────────────── */
        uint64_t uv = 0u;
        if (XmBigInt_ToU64(v, &uv) == XM_OK) {
            if (uv < 0x100000000ULL) {
                /* n < 2^32 ⇒ 试除 oracle 给出真值 */
                ++oracleChecked;
                const bool truth = xmnumtest::TrialDivideIsPrime(uv);
                std::snprintf(msg, sizeof msg, "素性: %s 的试除 oracle = %d", k.dec,
                              static_cast<int>(truth));
                c.Check(truth == k.is_prime, msg);
            }
        }
        if (k.factor != nullptr) {
            /* 合数的独立证据：给出真因子并验证整除 */
            XmBigInt f = xmnumtest::XmTestNum_MakeBig(k.factor);
            XmBigInt rem = nullptr;
            if ((f != nullptr) && (XmBigInt_Mod(v, f, &rem) == XM_OK) && (rem != nullptr)) {
                int32_t isZero = 0;
                (void)XmBigInt_IsZero(rem, &isZero);
                std::snprintf(msg, sizeof msg, "素性: %s 的因子证书 %s 确实整除", k.dec, k.factor);
                c.Check(isZero == 1, msg);
                (void)XmBigInt_Release(rem);
            } else {
                c.Check(false, "素性: 因子证书可计算");
            }
            if (f != nullptr) {
                (void)XmBigInt_Release(f);
            }
        }
        (void)XmBigInt_Release(v);
    }

    /* ── 已知反例的回归（D-34 裁定，2026-10-22）──────────────────────────────
     * **判据**：两个已知反例（15841 = 7·31·73、29341 = 13·37·61）都会被**普通
     * Lucas 判据**放行为 probable prime ⇒ 它们是弱判据的已知反例；但二者都
     * **低于确定性阈值**（3.317×10²⁴）⇒ 落在**公共契约域内** ⇒ 公共入口必须给出
     * 「合数 + XM_CERT_EXACT」（确定性路径的**证明性**结论），**不得**降级成
     * UNVERIFIED。
     * 14 个 Carmichael 数一并保留为回归用例（它们过任何底数的费马检验 ⇒ 也过
     * 强 Miller–Rabin ⇒ 只有确定性底数集才能拆穿）。
     * 另用 **Korselt 判据**（独立参照，与被测不同源）核对「这两个反例同时也是
     * Carmichael 数」⇒ 该登记是**机检事实**，不是记忆。 */
    {
        struct RegCase {
            const char* dec;   ///< 十进制串
            const char* note;  ///< 用例说明
        };
        const RegCase kReg[] = {
            {"15841", "普通 Lucas 伪素数 7·31·73"},
            {"29341", "普通 Lucas 伪素数 13·37·61"},
            {"561", "Carmichael 数"},
            {"1105", "Carmichael 数"},
            {"1729", "Carmichael 数"},
            {"2465", "Carmichael 数"},
            {"2821", "Carmichael 数"},
            {"6601", "Carmichael 数"},
            {"8911", "Carmichael 数"},
            {"10585", "Carmichael 数"},
            {"41041", "Carmichael 数"},
            {"62745", "Carmichael 数"},
            {"63973", "Carmichael 数"},
            {"75361", "Carmichael 数"},
            {"101101", "Carmichael 数"},
            {"115921", "Carmichael 数"},
        };
        constexpr int32_t kRegCount =
            static_cast<int32_t>(sizeof(kReg) / sizeof(kReg[0]));
        int32_t exactCert = 0;
        int32_t carmichael = 0;
        char msg[176];
        for (int32_t i = 0; i < kRegCount; ++i) {
            const RegCase& rc = kReg[i];
            XmBigInt v = xmnumtest::XmTestNum_MakeBig(rc.dec);
            std::snprintf(msg, sizeof msg, "素性回归: %s 可构造（%s）", rc.dec, rc.note);
            c.Check(v != nullptr, msg);
            if (v == nullptr) {
                continue;
            }
            int32_t isPrime = kSentinelPrime;
            XmCert cert = XM_CERT_INCONCLUSIVE;
            std::snprintf(msg, sizeof msg, "素性回归: %s 判定成功（%s）", rc.dec, rc.note);
            c.Status(XmNumberTheory_IsPrime(v, &isPrime, &cert), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "素性回归: %s 的公共结论 = 合数（%s）", rc.dec, rc.note);
            c.Check(isPrime == 0, msg);
            std::snprintf(msg, sizeof msg, "素性回归: %s 的公共证书 = XM_CERT_EXACT（%s）", rc.dec,
                          rc.note);
            c.Check(cert == XM_CERT_EXACT, msg);
            if (cert == XM_CERT_EXACT) {
                ++exactCert;
            }
            /* Korselt 判据（独立参照）：这批数同时也是 Carmichael 数 */
            uint64_t uv = 0u;
            if (XmBigInt_ToU64(v, &uv) == XM_OK) {
                const bool isCarmichael = xmnumtest::RefIsCarmichael(uv);
                std::snprintf(msg, sizeof msg, "素性回归: %s 满足 Korselt 判据（Carmichael 数）",
                              rc.dec);
                c.Check(isCarmichael, msg);
                if (isCarmichael) {
                    ++carmichael;
                }
            }
            (void)XmBigInt_Release(v);
        }
        std::printf("  [实测] 素性回归: 样本=%d 证书为 EXACT=%d Korselt 成立=%d\n", kRegCount,
                    exactCert, carmichael);
        c.Check(exactCert == kRegCount, "素性回归: 全部样本的公共证书都是 XM_CERT_EXACT");
        c.Check(carmichael == kRegCount, "素性回归: 全部样本都满足 Korselt 判据");

        /* 额外见证：分歧集合**不止**已登记的两个（05 篇 §7.8.3 实测：n ≤ 10⁶ 内
         * 分歧成员共 46 个，最小的是 2047 = 23·89 = 2¹¹−1；2047 在文献里是著名的
         * 「对底数 2 的最小强伪素数」—— 该**文献事实未直接验证**，可机检的部分是
         * 「它是本次扫描范围内的最小分歧成员」）⇒ D-34 登记的两个反例只是**其中
         * 两个**（第 6、第 7 小）。这里把**最小的五个**一并钉成回归用例（它们
         * 同样低于确定性阈值 ⇒ 同样落在公共契约域内 ⇒ 公共入口必须判合数 +
         * EXACT）。⚠ 它们**不是** Carmichael 数（Korselt 判据对其中的某个素因子
         * 不成立）⇒ 不对它们断言 Korselt 性质。 */
        const char* const kExtraWitness[] = {"2047", "3277", "4033", "4681", "8321"};
        constexpr int32_t kExtraCount =
            static_cast<int32_t>(sizeof(kExtraWitness) / sizeof(kExtraWitness[0]));
        int32_t extraExact = 0;
        for (int32_t i = 0; i < kExtraCount; ++i) {
            const char* dec = kExtraWitness[i];
            XmBigInt v = xmnumtest::XmTestNum_MakeBig(dec);
            std::snprintf(msg, sizeof msg, "素性回归(额外见证): %s 可构造", dec);
            c.Check(v != nullptr, msg);
            if (v == nullptr) {
                continue;
            }
            int32_t isPrime = kSentinelPrime;
            XmCert cert = XM_CERT_INCONCLUSIVE;
            std::snprintf(msg, sizeof msg, "素性回归(额外见证): %s 判定成功", dec);
            c.Status(XmNumberTheory_IsPrime(v, &isPrime, &cert), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "素性回归(额外见证): %s 的公共结论 = 合数", dec);
            c.Check(isPrime == 0, msg);
            std::snprintf(msg, sizeof msg, "素性回归(额外见证): %s 的公共证书 = XM_CERT_EXACT", dec);
            c.Check(cert == XM_CERT_EXACT, msg);
            if (cert == XM_CERT_EXACT) {
                ++extraExact;
            }
            (void)XmBigInt_Release(v);
        }
        std::printf("  [实测] 素性回归: 额外见证=%d 证书为 EXACT=%d\n", kExtraCount, extraExact);
        c.Check(extraExact == kExtraCount, "素性回归: 额外见证的公共证书都是 XM_CERT_EXACT");
    }

    /* ── 边界语义：n < 2 是输入非法，且不写出参 ───────────────────────────── */
    {
        const char* const kBad[] = {"0", "1", "-7"};
        for (const char* s : kBad) {
            XmBigInt v = xmnumtest::XmTestNum_MakeBig(s);
            char msg[128];
            std::snprintf(msg, sizeof msg, "素性: n=%s ⇒ 坏参数", s);
            c.Check(v != nullptr, msg);
            if (v == nullptr) {
                continue;
            }
            int32_t isPrime = kSentinelPrime;
            XmCert cert = XM_CERT_INCONCLUSIVE;
            std::snprintf(msg, sizeof msg, "素性: n=%s 判坏参数", s);
            c.Status(XmNumberTheory_IsPrime(v, &isPrime, &cert), XM_BAD_PARAM, msg);
            std::snprintf(msg, sizeof msg, "素性: n=%s 失败时不改写 is_prime", s);
            c.Check(isPrime == kSentinelPrime, msg);
            std::snprintf(msg, sizeof msg, "素性: n=%s 失败时不改写 cert", s);
            c.Check(cert == XM_CERT_INCONCLUSIVE, msg);
            (void)XmBigInt_Release(v);
        }

        /* 空出参 */
        XmBigInt two = xmnumtest::XmTestNum_MakeBig("2");
        int32_t isPrime = kSentinelPrime;
        XmCert cert = XM_CERT_INCONCLUSIVE;
        c.Status(XmNumberTheory_IsPrime(two, nullptr, &cert), XM_BAD_PARAM, "素性: 空 is_prime ⇒ 坏参数");
        c.Check(cert == XM_CERT_INCONCLUSIVE, "素性: 空 is_prime 时不改写 cert");
        c.Status(XmNumberTheory_IsPrime(two, &isPrime, nullptr), XM_BAD_PARAM, "素性: 空 cert ⇒ 坏参数");
        c.Check(isPrime == kSentinelPrime, "素性: 空 cert 时不改写 is_prime");
        (void)XmBigInt_Release(two);
    }

    /* ── 确定性：同一输入两次调用逐位相同 ─────────────────────────────────── */
    {
        const char* const kTwice[] = {"1000000007", "341550071728321", "4294967295"};
        for (const char* s : kTwice) {
            XmBigInt v = xmnumtest::XmTestNum_MakeBig(s);
            if (v == nullptr) {
                c.Check(false, "素性: 确定性用例可构造");
                continue;
            }
            int32_t p1 = kSentinelPrime;
            int32_t p2 = kSentinelPrime;
            XmCert c1 = XM_CERT_INCONCLUSIVE;
            XmCert c2 = XM_CERT_INCONCLUSIVE;
            (void)XmNumberTheory_IsPrime(v, &p1, &c1);
            (void)XmNumberTheory_IsPrime(v, &p2, &c2);
            char msg[128];
            std::snprintf(msg, sizeof msg, "素性: %s 的结论逐次相同", s);
            c.Check(p1 == p2, msg);
            std::snprintf(msg, sizeof msg, "素性: %s 的证书逐次相同", s);
            c.Check(c1 == c2, msg);
            (void)XmBigInt_Release(v);
        }
    }

    /* ── 确定性路径与概率路径的交叉验证（05 篇 §6 锚点 4）────────────────────
     * 阈值内（n < 3317044064679887385961981）的确定性 Miller–Rabin 与阈值外的
     * BPSW 概率路径是**两套独立判据**；交叉验证要回答的是"两条路径会不会打架"。
     * 本段是**白盒**断言（XmI_IsPrimeDeterministic / XmI_IsPrimeProbable 是层
     * 内核）：概率路径在**公共面**上**可达**（幅值上限由 `XmBigInt_MaxBits`
     * 报告，**远大于**确定性阈值 ⇒ 可表示的 n 能越过阈值 ⇒ 公共入口在阈值外
     * 走概率路径并给出 `XM_CERT_UNVERIFIED`），内核当然也可达 ⇒ 这条断言
     * **可执行**，不是空承诺。
     * 取样用固定种子的伪随机（逐次可复现）。
     *
     * **两个方向的不对称（关键）**：
     *   ① 概率路径把**素数**判成合数（假阴性）⇒ **绝不允许**：素数必然满足
     *      U_{n+1} ≡ 0 (mod n)（普通 Lucas 判据对素数是**可靠**的，只是**不够强**）
     *      ⇒ 这一方向必须 100% 一致，本段逐样本断言。
     *   ② 概率路径把**合数**判成素（假阳性）⇒ 本层用的是**普通** Lucas 判据
     *      （U_{n+1} ≡ 0），不是标准的**强** Lucas 判据（05 篇 §7.3 偏离 ③ 已
     *      登记该措辞偏离）⇒ 已知存在**普通 Lucas 伪素数**能被本路径放行。
     *      该方向**不断言"必须一致"**，而是把**分歧集合钉死**（见下）。 */
    {
        /* 已登记的普通 Lucas 伪素数（分歧方向的**已知成员**）
         * ⚠ 措辞更正（2026-10-22，D-34 落地轮）：原文写「分歧集合必须**恰好**是
         *   已登记的那两个」——**实测证伪**：05 篇 §7.8.3 的穷举实测给出 n ≤ 10⁶ 内
         *   分歧成员 **46 个**（最小的是 2047）⇒ 15841 / 29341 只是其中两个
         *   （第 6、第 7 小）⇒ 本块断言的**正确**方向是「已登记的两个**必须**是
         *   分歧成员」（单向），**不是**「分歧集合只有这两个」。 */
        const uint64_t kPlainLucasPseudo[] = {15841u, 29341u};
        uint64_t state = 0x9E3779B97F4A7C15ULL;
        int32_t compared = 0;
        int32_t falseComposite = 0; /* 方向 ①：素数被误判为合数（必须为 0）*/
        int32_t falsePrime = 0;     /* 方向 ②：合数被误判为素（普通 Lucas 判据的已知弱点）*/
        char msg[176];
        for (int32_t iter = 0; iter < 128; ++iter) {
            uint64_t n = xmnumtest::RefNextU64(&state);
            n = (n >> 1) | (1ULL << 63); /* 固定最高位 ⇒ 覆盖 64 位幅值 */
            n |= 1ULL;                  /* 取奇数（偶数是平凡路径）*/
            xm::numtheory::XmIBigInt v;
            if (xm::numtheory::XmI_BigFromU64(n, &v) != XM_OK) {
                c.Check(false, "素性: 概率/确定性互校的样本可构造");
                continue;
            }
            int32_t det = -1;
            int32_t prob = -1;
            const XmStatus sd = xm::numtheory::XmI_IsPrimeDeterministic(v, &det);
            const XmStatus sp = xm::numtheory::XmI_IsPrimeProbable(v, &prob);
            std::snprintf(msg, sizeof msg, "素性: 互校样本 %llu 的两条路径都给出结论",
                          static_cast<unsigned long long>(n));
            c.Check(XM_SUCCEEDED(sd) && XM_SUCCEEDED(sp), msg);
            if (!XM_SUCCEEDED(sd) || !XM_SUCCEEDED(sp)) {
                continue;
            }
            ++compared;
            if ((det == 1) && (prob == 0)) {
                ++falseComposite;
                std::snprintf(msg, sizeof msg, "素性: 概率路径不得把素数 %llu 判成合数",
                              static_cast<unsigned long long>(n));
                c.Check(false, msg);
            }
            if ((det == 0) && (prob == 1)) {
                ++falsePrime;
            }
        }
        /* 确定性路径对已知的 Carmichael 数必须判合数（证明性结论）*/
        const uint64_t kCarmichael[] = {561u,   1105u,  1729u,  2465u, 2821u, 6601u,
                                        8911u,  10585u, 41041u, 62745u, 63973u, 75361u,
                                        101101u, 115921u};
        for (const uint64_t n : kCarmichael) {
            xm::numtheory::XmIBigInt v;
            if (xm::numtheory::XmI_BigFromU64(n, &v) != XM_OK) {
                c.Check(false, "素性: Carmichael 样本可构造");
                continue;
            }
            int32_t det = -1;
            int32_t prob = -1;
            (void)xm::numtheory::XmI_IsPrimeDeterministic(v, &det);
            (void)xm::numtheory::XmI_IsPrimeProbable(v, &prob);
            std::snprintf(msg, sizeof msg, "素性: Carmichael 数 %llu 被确定性路径判为合数",
                          static_cast<unsigned long long>(n));
            c.Check(det == 0, msg);
            std::snprintf(msg, sizeof msg, "素性: Carmichael 数 %llu 被概率路径判为合数",
                          static_cast<unsigned long long>(n));
            c.Check(prob == 0, msg);
        }
        /* 分歧方向：**已登记的两个成员必须是分歧成员**（偏离 ③ 的影响面不得悄悄
         * 变小；反向——"分歧集合只有这两个"——已被 §7.8.3 的穷举实测否证）*/
        for (const uint64_t n : kPlainLucasPseudo) {
            xm::numtheory::XmIBigInt v;
            if (xm::numtheory::XmI_BigFromU64(n, &v) != XM_OK) {
                c.Check(false, "素性: 普通 Lucas 伪素数样本可构造");
                continue;
            }
            int32_t det = -1;
            int32_t prob = -1;
            (void)xm::numtheory::XmI_IsPrimeDeterministic(v, &det);
            (void)xm::numtheory::XmI_IsPrimeProbable(v, &prob);
            std::snprintf(msg, sizeof msg,
                          "素性: 普通 Lucas 伪素数 %llu 被确定性路径判为合数（公共面不受影响）",
                          static_cast<unsigned long long>(n));
            c.Check(det == 0, msg);
            std::snprintf(msg, sizeof msg,
                          "素性: 普通 Lucas 伪素数 %llu 被概率路径放行（已登记的偏离 ③）",
                          static_cast<unsigned long long>(n));
            c.Check(prob == 1, msg);
            /* 公共面走确定性路径 ⇒ 结论与证书都不受该偏离影响 */
            char dec[24];
            std::snprintf(dec, sizeof dec, "%llu", static_cast<unsigned long long>(n));
            XmBigInt pub = xmnumtest::XmTestNum_MakeBig(dec);
            if (pub != nullptr) {
                int32_t isPrime = -1;
                XmCert pc = XM_CERT_INCONCLUSIVE;
                std::snprintf(msg, sizeof msg, "素性: 公共入口对普通 Lucas 伪素数 %s 给出合数结论",
                              dec);
                c.Status(XmNumberTheory_IsPrime(pub, &isPrime, &pc), XM_OK, msg);
                std::snprintf(msg, sizeof msg, "素性: 公共入口对普通 Lucas 伪素数 %s 给出 EXACT 证书",
                              dec);
                c.Check((isPrime == 0) && (pc == XM_CERT_EXACT), msg);
                (void)XmBigInt_Release(pub);
            }
        }
        std::printf("  [实测] 素性: 概率/确定性互校样本=%d 假阴性=%d 假阳性=%d\n", compared,
                    falseComposite, falsePrime);
        c.Check(compared == 128, "素性: 概率/确定性互校的样本数足额");
        c.Check(falseComposite == 0, "素性: 概率路径未把任何素数误判为合数");
    }

    /* ── ⑧ 证书取值的**两个域**都必须钉死（05 篇 §7.10.8；W22-2，2026-10-23）───
     * ─────────────────────────────────────────────────────────────────────────
     * 背景：幅值上限由 `XmBigInt_MaxBits` 报告（**远大于**确定性阈值 3.317×10²⁴）
     * ⇒ 可表示的 n **能越过**阈值 ⇒ 公共入口在阈值外走 BPSW 概率路径 ⇒
     * `cert` **可以是 `XM_CERT_UNVERIFIED`**（05 篇 §5 / §7.8 已按此重估；原先
     * 「cert 恒为 XM_CERT_EXACT」的说法**已被实测推翻**）。
     * ⇒ 本段把**两个域**都钉死（缺一不可）：
     *   ① 阈值内（已知素数 104729）⇒ `cert = XM_CERT_EXACT`（证明性判定）；
     *   ② 阈值外（M89 = 2^89 − 1 = 618970019642690137449562111，梅森素数）
     *      ⇒ `rc = XM_OK`、`is_prime = 1`、`cert = XM_CERT_UNVERIFIED`。
     * ★ 本段是**退化实现的探测器**：把实现改回「cert 恒为 XM_CERT_EXACT」⇒ ②
     *   立刻转红（变异台账 M9）⇒ 防止有人再把那句证伪掉的断言写回公共头。
     */
    {
        struct CertDomainCase {
            const char* dec;     ///< 待判定的十进制串
            XmCert expect;        ///< 期望的**公共证书**
            const char* note;     ///< 用例说明
        };
        const CertDomainCase kCertDomains[] = {
            {"104729", XM_CERT_EXACT, "阈值内（确定性 Miller–Rabin）"},
            {"618970019642690137449562111", XM_CERT_UNVERIFIED,
             "阈值外（BPSW 概率路径，M89 = 2^89-1）"},
        };
        constexpr int32_t kCertDomainCount =
            static_cast<int32_t>(sizeof(kCertDomains) / sizeof(kCertDomains[0]));
        char msg[176];
        int32_t certDomainOk = 0;
        for (int32_t i = 0; i < kCertDomainCount; ++i) {
            const CertDomainCase& cc = kCertDomains[i];
            XmBigInt v = xmnumtest::XmTestNum_MakeBig(cc.dec);
            std::snprintf(msg, sizeof msg, "证书域: %s 可构造（%s）", cc.dec, cc.note);
            c.Check(v != nullptr, msg);
            if (v == nullptr) {
                continue;
            }
            int32_t isPrime = -1;
            XmCert cert = XM_CERT_INCONCLUSIVE;
            std::snprintf(msg, sizeof msg, "证书域: %s 判定成功（%s）", cc.dec, cc.note);
            const XmStatus st = XmNumberTheory_IsPrime(v, &isPrime, &cert);
            c.Status(st, XM_OK, msg);
            std::snprintf(msg, sizeof msg, "证书域: %s 的公共结论 = 素数（%s）", cc.dec, cc.note);
            c.Check(isPrime == 1, msg);
            std::snprintf(msg, sizeof msg, "证书域: %s 的公共证书 = %d（%s）", cc.dec,
                          static_cast<int>(cc.expect), cc.note);
            const bool certOk = (cert == cc.expect);
            c.Check(certOk, msg);
            if (certOk) {
                ++certDomainOk;
            }
            (void)XmBigInt_Release(v);
        }
        std::printf("  [实测] 素性: 证书域用例=%d 证书符合预期=%d\n", kCertDomainCount,
                    certDomainOk);
        c.Check(certDomainOk == kCertDomainCount, "素性: 证书的两个域（阈值内 EXACT / 阈值外 UNVERIFIED）都被钉死");
    }

    std::printf("  [实测] 素性: 判定用例=%d 试除 oracle 覆盖=%d\n", checked, oracleChecked);

    return c.Report("NumberTheoryPrimality");
}
