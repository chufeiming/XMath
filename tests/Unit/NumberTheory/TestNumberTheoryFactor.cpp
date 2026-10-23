/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumberTheoryFactor.cpp
 *  模块:   tests/Unit/NumberTheory（L1 数论套件） / factor
 *  职责:   整数完备分解的结果自证、两段式填充契约、边界与确定性
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 分解结果自带验证路径（05 篇 §4.1 纪律 5）**：本套件不复用被测的
 *      分解代码去验算自己，而是用 L0-Arith 的 `XmBigInt_Mul` / `XmBigInt_Mod` /
 *      `XmBigInt_Cmp` **独立复算**三件事——每个因子严格整除 n、全部因子的乘积
 *      恒等于 n、因子按数值升序 ⇒ 结果可被调用方自行验证。
 *
 *      **R2 两段式是契约，不只是用法**：查询模式（cap == 0）必须返回 XM_OK 并
 *      写出需求数（与 `XmBigInt_ToStr` 的房规一致：查询不是失败）；容量不足
 *      必须返回 XM_OVERFLOW 并写出需求数，且**不写任何因子**（避免"谁负责释放
 *      半成品"的所有权歧义）⇒ 溢出后因子数组内容必须**逐项保持调用方原值**。
 *
 *      **R3 期望因子表来自公开事实**：2^k 的因子分解、费马/梅森素数、
 *      1000000007 × 1000000009、2^32-1 的完整分解等 ⇒ 表不是被测的输出。
 *
 *      **R4 边界语义**：n = 1 的分解是**空集**（count = 0，XM_OK）；n ≤ 0 是
 *      **输入非法**（XM_BAD_PARAM），不是"分解出空集"。
 *
 *      **R5 因子必须被素性判定回验（此前缺失的判据空洞）**：分解结果"整除 n"
 *      且"乘积 == n"仍不足以证明分解**完备**——一个把 `n = p·q` 分解成 `{n}`
 *      的实现也能通过这两条。故每个因子都必须**独立地**被素性判定为素数
 *      （用公共入口 `XmNumberTheory_IsPrime`，与分解核是**两条不同路径**）。
 *
 *      **R6 随机化试验补上"固定用例"的盲区**：只测 17 个固定用例 ⇒ 分解核在
 *      别的输入上出错不会被发现。故加一段**固定种子**的随机试验（逐次可复现）：
 *      随机 64 位整数 → 分解 → 乘积回代、逐因子素性、升序、查询模式与填充模式
 *      的需求数一致。
 *
 *      **R7 rho 的迭代预算是硬上限，超限不得当成"素数"（05 篇 §6 锚点 10 的
 *      可达部分）**：公共入口的预算固定为 2^20，而**分解核走 uint64 定点**
 *      （公共入口的**输入域即 64 位**）⇒ 对该输入域而言预算**不可达**，故
 *      取**白盒**形态——直接给层内核一个极小预算，断言它**返回"没找到"**
 *      （而不是"这是素数"）。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、numbertheory/factor、arith/bigint、
 *          numtheory/prime（素性回验）、numtheory/internal/types（白盒）
 *  导出:   XmTest_NumberTheoryFactor_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L1 数论第一批切片：分解套件）
 *      2026-10-22  rev2  补判据侧覆盖空洞：因子素性回验、随机化试验、
 *                       rho 迭代预算的上限语义
 *      2026-10-23  rev3  补锚点 11：> 64 位输入的**能力边界**（`XM_UNSUPPORTED`
 *                       + 不写出参）——该锚点原先因"L0 幅值上限只有 64 位 ⇒ 造不出
 *                       这种输入"而被记为「不可达」，**多字后端落地后已可达**
 *                       （W22-2；05 篇 §5 / §7.10.8 已按此重估）
 *============================================================================*/
#include "Framework/Case.h"
#include "NumberTheoryTestUtil.hpp"

#include "NumberTheory/Internal/Types.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/NumberTheory/Factor.h"
#include "XMath/NumberTheory/Prime.h"

#include <cstdint>
#include <cstdio>

namespace {

/// 分解用例：n 与期望因子表（升序、含重数）
struct FactorCase {
    const char* dec;               ///< 待分解整数
    const char* factors[12];       ///< 期望因子（十进制串）；nullptr 结尾
    const char* note;               ///< 用例说明
};

const FactorCase kFactorCases[] = {
    {"1", {nullptr}, "一：空集分解"},
    {"2", {"2", nullptr}, "最小素数"},
    {"4", {"2", "2", nullptr}, "2^2"},
    {"6", {"2", "3", nullptr}, ""},
    {"12", {"2", "2", "3", nullptr}, ""},
    {"100", {"2", "2", "5", "5", nullptr}, ""},
    {"1024", {"2", "2", "2", "2", "2", "2", "2", "2", "2", "2", nullptr}, "2^10"},
    {"9973", {"9973", nullptr}, "素数"},
    {"65537", {"65537", nullptr}, "费马素数"},
    {"1000003", {"1000003", nullptr}, "素数"},
    {"2147483647", {"2147483647", nullptr}, "梅森素数 2^31-1"},
    {"4294967291", {"4294967291", nullptr}, "2^32-5"},
    {"1000000007", {"1000000007", nullptr}, "素数"},
    {"1000000014000000049", {"1000000007", "1000000007", nullptr}, "1000000007 的平方"},
    {"1000000016000000063", {"1000000007", "1000000009", nullptr}, "两个大素数之积"},
    {"4294967295", {"3", "5", "17", "257", "65537", nullptr}, "2^32-1 的完整分解"},
    {"3825123056546413051", {"149491", "747451", "34233211", nullptr}, "强伪素数的完整分解"},
};

constexpr int32_t kFactorCaseCount =
    static_cast<int32_t>(sizeof(kFactorCases) / sizeof(kFactorCases[0]));

/// 因子缓冲的容量（足够装下表中的最大因子数 10）
constexpr int32_t kFactorCap = 16;

/// 哨兵（用于验证"溢出路径不写因子"）
const char* const kSentinelFactor = "999999999999999999";

} /* namespace */

int XmTest_NumberTheoryFactor_Run(void)
{
    xmt::Case c;
    int32_t totalFactors = 0;

    for (int32_t i = 0; i < kFactorCaseCount; ++i) {
        const FactorCase& k = kFactorCases[i];
        XmBigInt n = xmnumtest::XmTestNum_MakeBig(k.dec);
        char msg[176];
        std::snprintf(msg, sizeof msg, "分解: %s 可构造（%s）", k.dec, k.note);
        c.Check(n != nullptr, msg);
        if (n == nullptr) {
            continue;
        }

        int32_t expected = 0;
        while ((expected < 12) && (k.factors[expected] != nullptr)) {
            ++expected;
        }

        /* ── ① 查询模式：cap == 0 ⇒ XM_OK 且写出需求数 ────────────────────── */
        int32_t needed = -1;
        XmCert cert = XM_CERT_INCONCLUSIVE;
        std::snprintf(msg, sizeof msg, "分解: %s 的查询模式成功", k.dec);
        c.Status(XmNumberTheory_Factor(n, nullptr, 0, &needed, &cert), XM_OK, msg);
        std::snprintf(msg, sizeof msg, "分解: %s 的查询模式给出需求数 %d", k.dec, expected);
        c.Check(needed == expected, msg);

        /* ── ② 填充模式：结果自证 ────────────────────────────────────────── */
        XmBigInt buf[kFactorCap];
        for (int32_t j = 0; j < kFactorCap; ++j) {
            buf[j] = nullptr;
        }
        int32_t count = -1;
        std::snprintf(msg, sizeof msg, "分解: %s 的填充模式成功", k.dec);
        const XmStatus st = XmNumberTheory_Factor(n, buf, kFactorCap, &count, &cert);
        c.Status(st, XM_OK, msg);
        if (XM_SUCCEEDED(st)) {
            std::snprintf(msg, sizeof msg, "分解: %s 的因子个数 = %d", k.dec, expected);
            c.Check(count == expected, msg);
            std::snprintf(msg, sizeof msg, "分解: %s 的证书 = EXACT", k.dec);
            c.Check(cert == XM_CERT_EXACT, msg);
            totalFactors += count;

            /* 每个因子：严格整除 n，且 1 < d < n */
            XmBigInt prod = xmnumtest::XmTestNum_MakeBig("1");
            for (int32_t j = 0; j < count; ++j) {
                XmBigInt rem = nullptr;
                int32_t isZero = 0;
                const bool modOk = (XmBigInt_Mod(n, buf[j], &rem) == XM_OK) && (rem != nullptr);
                if (modOk) {
                    (void)XmBigInt_IsZero(rem, &isZero);
                    (void)XmBigInt_Release(rem);
                }
                std::snprintf(msg, sizeof msg, "分解: %s 的第 %d 个因子整除 n", k.dec, j);
                c.Check(modOk && (isZero == 1), msg);

                /* 因子与期望值一致 */
                XmBigInt want = xmnumtest::XmTestNum_MakeBig(k.factors[j]);
                int32_t cmp = 0;
                if ((want != nullptr) && (XmBigInt_Cmp(buf[j], want, &cmp) == XM_OK)) {
                    std::snprintf(msg, sizeof msg, "分解: %s 的第 %d 个因子 = %s", k.dec, j,
                                  k.factors[j]);
                    c.Check(cmp == 0, msg);
                } else {
                    c.Check(false, "分解: 期望因子可构造");
                }
                if (want != nullptr) {
                    (void)XmBigInt_Release(want);
                }

                /* 升序（非降）：重数以同一因子重复出现体现（05 篇 R2） */
                if (j > 0) {
                    int32_t ord = 0;
                    if (XmBigInt_Cmp(buf[j - 1], buf[j], &ord) == XM_OK) {
                        std::snprintf(msg, sizeof msg, "分解: %s 的因子按升序排列", k.dec);
                        c.Check(ord <= 0, msg);
                    }
                }

                /* 因子必须是素数（**用素性判定独立回验**，与分解核是两条路径）：
                 * "整除 n" + "乘积 == n" 不足以证明分解**完备**——把 n = p·q 分解
                 * 成 {n} 也能通过那两条 ⇒ 必须逐因子回验素性。 */
                {
                    int32_t factorIsPrime = -1;
                    XmCert factorCert = XM_CERT_INCONCLUSIVE;
                    std::snprintf(msg, sizeof msg, "分解: %s 的第 %d 个因子可判素性", k.dec, j);
                    c.Status(XmNumberTheory_IsPrime(buf[j], &factorIsPrime, &factorCert), XM_OK, msg);
                    std::snprintf(msg, sizeof msg, "分解: %s 的第 %d 个因子是素数", k.dec, j);
                    c.Check(factorIsPrime == 1, msg);
                    std::snprintf(msg, sizeof msg, "分解: %s 的第 %d 个因子证书为 EXACT", k.dec, j);
                    c.Check(factorCert == XM_CERT_EXACT, msg);
                }

                /* 乘积自证 */
                XmBigInt next = nullptr;
                if (XmBigInt_Mul(prod, buf[j], &next) == XM_OK) {
                    (void)XmBigInt_Release(prod);
                    prod = next;
                } else {
                    c.Check(false, "分解: 因子乘积可计算");
                }
            }
            /* 全部因子的乘积恒等于 n */
            int32_t cmp = 0;
            const bool prodOk = (prod != nullptr) && (XmBigInt_Cmp(prod, n, &cmp) == XM_OK);
            std::snprintf(msg, sizeof msg, "分解: %s 的全部因子之积 = n", k.dec);
            c.Check(prodOk && (cmp == 0), msg);
            if (prod != nullptr) {
                (void)XmBigInt_Release(prod);
            }
        }
        for (int32_t j = 0; j < kFactorCap; ++j) {
            if (buf[j] != nullptr) {
                (void)XmBigInt_Release(buf[j]);
            }
        }
        (void)XmBigInt_Release(n);
    }

    /* ── ③ 溢出路径：XM_OVERFLOW 写需求数，且不写任何因子 ────────────────── */
    {
        XmBigInt n = xmnumtest::XmTestNum_MakeBig("1024");
        XmBigInt small[2];
        small[0] = xmnumtest::XmTestNum_MakeBig(kSentinelFactor);
        small[1] = xmnumtest::XmTestNum_MakeBig(kSentinelFactor);
        int32_t count = -1;
        XmCert cert = XM_CERT_INCONCLUSIVE;
        c.Status(XmNumberTheory_Factor(n, small, 2, &count, &cert), XM_OVERFLOW,
                 "分解: 容量不足 ⇒ XM_OVERFLOW");
        c.Check(count == 10, "分解: 溢出路径写出需求数 10");
        /* 因子必须保持调用方原值（未写入） */
        int32_t cmp = 0;
        bool untouched = true;
        for (int32_t j = 0; j < 2; ++j) {
            XmBigInt sentinel = xmnumtest::XmTestNum_MakeBig(kSentinelFactor);
            if ((sentinel == nullptr) || (XmBigInt_Cmp(small[j], sentinel, &cmp) != XM_OK) ||
                (cmp != 0)) {
                untouched = false;
            }
            if (sentinel != nullptr) {
                (void)XmBigInt_Release(sentinel);
            }
        }
        c.Check(untouched, "分解: 溢出路径不写因子（数组保持调用方原值）");
        (void)XmBigInt_Release(small[0]);
        (void)XmBigInt_Release(small[1]);
        (void)XmBigInt_Release(n);
    }

    /* ── ④ 边界与负路径 ──────────────────────────────────────────────────── */
    {
        XmBigInt one = xmnumtest::XmTestNum_MakeBig("1");
        int32_t count = -1;
        XmCert cert = XM_CERT_INCONCLUSIVE;
        c.Status(XmNumberTheory_Factor(one, nullptr, 0, &count, &cert), XM_OK, "分解: n=1 查询模式成功");
        c.Check(count == 0, "分解: n=1 的分解是空集");
        (void)XmBigInt_Release(one);

        const char* const kBad[] = {"0", "-5"};
        for (const char* s : kBad) {
            XmBigInt v = xmnumtest::XmTestNum_MakeBig(s);
            char msg[128];
            std::snprintf(msg, sizeof msg, "分解: n=%s 判坏参数", s);
            /* 每次调用前把出参重置为哨兵 ⇒ 调用后仍为哨兵才说明"失败不写出参" */
            count = -1;
            cert = XM_CERT_INCONCLUSIVE;
            c.Status(XmNumberTheory_Factor(v, nullptr, 0, &count, &cert), XM_BAD_PARAM, msg);
            std::snprintf(msg, sizeof msg, "分解: n=%s 失败时不改写 count", s);
            c.Check(count == -1, msg);
            std::snprintf(msg, sizeof msg, "分解: n=%s 失败时不改写 cert", s);
            c.Check(cert == XM_CERT_INCONCLUSIVE, msg);
            (void)XmBigInt_Release(v);
        }

        XmBigInt two = xmnumtest::XmTestNum_MakeBig("2");
        count = -1;
        c.Status(XmNumberTheory_Factor(two, nullptr, 0, nullptr, &cert), XM_BAD_PARAM,
                 "分解: 空 count ⇒ 坏参数");
        c.Status(XmNumberTheory_Factor(two, nullptr, 0, &count, nullptr), XM_BAD_PARAM,
                 "分解: 空 cert ⇒ 坏参数");
        c.Status(XmNumberTheory_Factor(two, nullptr, -1, &count, &cert), XM_BAD_PARAM,
                 "分解: 负容量 ⇒ 坏参数");
        c.Status(XmNumberTheory_Factor(two, nullptr, 1, &count, &cert), XM_BAD_PARAM,
                 "分解: 非零容量配空因子缓冲 ⇒ 坏参数");
        c.Check(count == -1, "分解: 负路径不改写 count");
        (void)XmBigInt_Release(two);

        /* ⚠ W22-2（2026-10-23）：> 64 位输入的**能力边界**（05 篇 §6 锚点 11）。
         * 该锚点原先被记为「本构型不可达」，理由是"L0 的幅值上限只有 64 位 ⇒ 造不出
         * 这种输入"——**多字后端落地后该前提已失效**（`XmBigInt_MaxBits` 实测 65536
         * 位）⇒ 现在**造得出来** ⇒ 锚点**可达**、必须被断言：分解核走 uint64 定点 ⇒
         * 幅值超出 64 位 ⇒ 返回 `XM_UNSUPPORTED`（**能力缺失**，与"分解不出来"的
         * `XM_CONVERGENCE` 可区分）且**不写任何出参**（22 篇 §3.1）。
         * 判定点在**查询模式分支之前** ⇒ cap == 0 与 cap > 0 两种模式都适用。 */
        {
            const char* const kWide[] = {
                "36893488147419103232", /* 2^65（偶数 ⇒ 合数），65 位 */
                "73786976294838206464", /* 2^66（偶数 ⇒ 合数），67 位 */
            };
            for (const char* s : kWide) {
                XmBigInt v = xmnumtest::XmTestNum_MakeBig(s);
                char msg[176];
                std::snprintf(msg, sizeof msg, "分解: n=%s（>64 位）可构造", s);
                c.Check(v != nullptr, msg);
                if (v == nullptr) {
                    continue;
                }
                count = -1;
                cert = XM_CERT_INCONCLUSIVE;
                std::snprintf(msg, sizeof msg,
                              "分解: n=%s（>64 位）⇒ 能力边界 XM_UNSUPPORTED（不是 XM_CONVERGENCE）",
                              s);
                c.Status(XmNumberTheory_Factor(v, nullptr, 0, &count, &cert), XM_UNSUPPORTED, msg);
                std::snprintf(msg, sizeof msg, "分解: n=%s（>64 位）失败时不改写 count", s);
                c.Check(count == -1, msg);
                std::snprintf(msg, sizeof msg, "分解: n=%s（>64 位）失败时不改写 cert", s);
                c.Check(cert == XM_CERT_INCONCLUSIVE, msg);
                (void)XmBigInt_Release(v);
            }
        }
    }

    /* ── ⑤ 确定性：两次调用给出逐项相同的因子序列 ────────────────────────── */
    {
        XmBigInt n = xmnumtest::XmTestNum_MakeBig("1000000016000000063");
        XmBigInt a[4];
        XmBigInt b[4];
        for (int32_t j = 0; j < 4; ++j) {
            a[j] = nullptr;
            b[j] = nullptr;
        }
        int32_t ca = -1;
        int32_t cb = -1;
        XmCert c1 = XM_CERT_INCONCLUSIVE;
        XmCert c2 = XM_CERT_INCONCLUSIVE;
        (void)XmNumberTheory_Factor(n, a, 4, &ca, &c1);
        (void)XmNumberTheory_Factor(n, b, 4, &cb, &c2);
        c.Check(ca == cb, "分解: 两次调用的因子个数相同");
        bool same = (ca == cb);
        for (int32_t j = 0; (j < ca) && same; ++j) {
            int32_t cmp = 0;
            same = (XmBigInt_Cmp(a[j], b[j], &cmp) == XM_OK) && (cmp == 0);
        }
        c.Check(same, "分解: 两次调用的因子序列逐项相同");
        for (int32_t j = 0; j < 4; ++j) {
            if (a[j] != nullptr) {
                (void)XmBigInt_Release(a[j]);
            }
            if (b[j] != nullptr) {
                (void)XmBigInt_Release(b[j]);
            }
        }
        (void)XmBigInt_Release(n);
    }

    /* ── ⑥ 随机化试验：固定种子的随机 64 位整数（逐次可复现）───────────────
     * 只测 17 个固定用例 ⇒ 分解核在别的输入上出错不会被发现。本段补上
     * "随机输入"这一维，且每一步都用**独立路径**复算：
     *   ① 查询模式的需求数 == 填充模式的因子个数；
     *   ② 全部因子的乘积恒等于 n；
     *   ③ 每个因子都是素数（素性判定独立回验）；
     *   ④ 因子按非降序排列。 */
    {
        uint64_t state = 0x0FACADE0FFEEULL;
        int32_t trials = 0;
        int32_t primesSeen = 0;
        int32_t compositesSeen = 0;
        char msg[192];
        for (int32_t iter = 0; iter < 64; ++iter) {
            uint64_t raw = xmnumtest::RefNextU64(&state);
            raw >>= 1;                              /* 落在 [0, 2^63) ⇒ 装得进 int64 幅值 */
            const uint64_t nval = (raw < 2u) ? (raw + 2u) : raw;
            char dec[24];
            std::snprintf(dec, sizeof dec, "%llu", static_cast<unsigned long long>(nval));
            XmBigInt n = xmnumtest::XmTestNum_MakeBig(dec);
            if (n == nullptr) {
                c.Check(false, "分解: 随机用例可构造");
                continue;
            }
            ++trials;
            /* 查询模式 */
            int32_t needed = -1;
            XmCert cert = XM_CERT_INCONCLUSIVE;
            std::snprintf(msg, sizeof msg, "分解: 随机用例 %s 的查询模式成功", dec);
            c.Status(XmNumberTheory_Factor(n, nullptr, 0, &needed, &cert), XM_OK, msg);
            /* 填充模式 */
            XmBigInt buf[64];
            for (int32_t j = 0; j < 64; ++j) {
                buf[j] = nullptr;
            }
            int32_t count = -1;
            std::snprintf(msg, sizeof msg, "分解: 随机用例 %s 的填充模式成功", dec);
            c.Status(XmNumberTheory_Factor(n, buf, 64, &count, &cert), XM_OK, msg);
            if (count < 0) {
                continue;
            }
            std::snprintf(msg, sizeof msg, "分解: 随机用例 %s 的需求数与因子个数一致", dec);
            c.Check(count == needed, msg);
            /* 乘积回代 */
            XmBigInt prod = xmnumtest::XmTestNum_MakeBig("1");
            bool prodOk = (prod != nullptr);
            bool allPrime = true;
            bool ascending = true;
            for (int32_t j = 0; (j < count) && prodOk; ++j) {
                XmBigInt next = nullptr;
                if (XmBigInt_Mul(prod, buf[j], &next) != XM_OK) {
                    prodOk = false;
                    break;
                }
                (void)XmBigInt_Release(prod);
                prod = next;
                int32_t fp = -1;
                XmCert fc = XM_CERT_INCONCLUSIVE;
                if ((XmNumberTheory_IsPrime(buf[j], &fp, &fc) != XM_OK) || (fp != 1)) {
                    allPrime = false;
                }
                if (j > 0) {
                    int32_t ord = 0;
                    if ((XmBigInt_Cmp(buf[j - 1], buf[j], &ord) != XM_OK) || (ord > 0)) {
                        ascending = false;
                    }
                }
            }
            std::snprintf(msg, sizeof msg, "分解: 随机用例 %s 的因子乘积恒等于 n", dec);
            c.Check(prodOk && (prod != nullptr), msg);
            if (prodOk && (prod != nullptr)) {
                int32_t cmp = 0;
                const bool eq = (XmBigInt_Cmp(prod, n, &cmp) == XM_OK) && (cmp == 0);
                std::snprintf(msg, sizeof msg, "分解: 随机用例 %s 的因子乘积 = n", dec);
                c.Check(eq, msg);
            }
            std::snprintf(msg, sizeof msg, "分解: 随机用例 %s 的每个因子都是素数", dec);
            c.Check(allPrime, msg);
            std::snprintf(msg, sizeof msg, "分解: 随机用例 %s 的因子按非降序排列", dec);
            c.Check(ascending, msg);
            if (count == 1) {
                ++primesSeen;
            } else {
                ++compositesSeen;
            }
            if (prod != nullptr) {
                (void)XmBigInt_Release(prod);
            }
            for (int32_t j = 0; j < 64; ++j) {
                if (buf[j] != nullptr) {
                    (void)XmBigInt_Release(buf[j]);
                }
            }
            (void)XmBigInt_Release(n);
        }
        std::printf("  [实测] 分解: 随机试验=%d（素数 %d / 合数 %d）\n", trials, primesSeen,
                    compositesSeen);
        c.Check(trials == 64, "分解: 随机试验数足额");
        c.Check(compositesSeen > 0, "分解: 随机试验覆盖到合数（不只测素数）");
    }

    /* ── ⑦ rho 的迭代预算：超限必须返回"没找到"，不得当成"素数"────────────
     * 05 篇 §6 锚点 10 的**可达部分**：公共入口的预算固定为 2^20，而**分解核走
     * uint64 定点**（公共入口的**输入域即 64 位**）⇒ 对该输入域而言不可达
     * ⇒ 取白盒形态，直接给层内核一个极小预算。 */
    {
        uint64_t found = 0u;
        const uint64_t n = 1000003ULL * 1000033ULL;
        const bool got = xm::numtheory::XmI_PollardRhoU64(n, 12345u, 1u, &found);
        c.Check(!got, "分解: rho 的迭代预算耗尽时返回「没找到」");
        c.Check(found == 0u, "分解: rho 的迭代预算耗尽时不写出因子");
        /* 预算充足时同一个 n 必须找出真因子（否则上面的断言可能是「恒假」）*/
        const bool got2 = xm::numtheory::XmI_PollardRhoU64(n, 12345u, 1ULL << 20, &found);
        c.Check(got2 && (found > 1u) && (found < n) && ((n % found) == 0u),
                "分解: rho 在预算充足时找出真因子");
    }

    std::printf("  [实测] 分解: 用例=%d 产出因子总数=%d\n", kFactorCaseCount, totalFactors);

    return c.Report("NumberTheoryFactor");
}
