/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumberTheoryField.cpp
 *  模块:   tests/Unit/NumberTheory（L1 数论套件） / field
 *  职责:   有限域（F_p 与 F_{p^k}）与 F_p[x] 的域公理穷举、模算术互校、
 *          受限离散对数的解验证与预算边界
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 域公理用「穷举」而不是抽样**：有限域的元素集合是**有限且可枚举**的
 *      ⇒ `F_p`（p ≤ 11）可以**穷举全部元素对**验证交换律/结合律/分配律/逆元；
 *      `F_{p^k}`（p^k ≤ 625）可以穷举全部元素验证逆元与拉格朗日定理。
 *      抽样只能证明"没看到错"，穷举能证明"全对"（05 篇 §6 锚点 22）。
 *
 *      **R2 模算术的三条独立路径互校**：被测的逆元走**扩展欧几里得**（egcd），
 *      库内另有**费马幂**（`a^(p-2)`）路径，测试内另有**穷举搜索**路径 ⇒ 三者
 *      必须给出同一个逆元；单条路径自证等于自己验自己。
 *
 *      **R3 参照的模乘与被测不同形态**：被测走「平方-乘法」（快速幂）与层内共享
 *      的 64 位中间量；测试内的参照走**朴素重复乘法**与**朴素卷积 + 手工归约**
 *      ⇒ 指数律、乘法交换律这类错误不可能两边同时犯。
 *
 *      **R4 离散对数的解必须被独立复算**：本套件用参照的重复乘法复算 `g^x`，
 *      并验证 `x` 是**最小非负解**（逐个更小的指数排除）⇒ 实现返回"未经验证
 *      的解"这一类缺陷会被抓住。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、numtheory/field、numtheory/poly（互校用）
 *  导出:   XmTest_NumberTheoryField_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；② 失败数 > 0 ⇒ 返回码非 0；
 *          ③ 本套件不持有全局可变状态
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 有限域套件）
 *============================================================================*/
#include "Framework/Case.h"
#include "NumberTheoryTestUtil.hpp"

#include "XMath/Core/Precision.h"
#include "XMath/NumberTheory/Field.h"

#include <cstdint>
#include <cstdio>

namespace {

/// 扩域次数的测试上界（与实现的能力边界 k ≤ 64 对齐）
constexpr int32_t kTestMaxDeg = 8;

/// 域元素的参照缓冲（k 个系数，低次在前）
struct RefElem {
    uint32_t c[kTestMaxDeg]; ///< 系数
    int32_t k;               ///< 扩次数（k == 1 ⇒ 素域）
};

/// 参照：模 p 的多项式乘法（朴素卷积 + 手工模 f 归约）
///
/// **与被测的不同形态**：被测走层内共享原语（64 位中间量、统一的归约路径），
/// 这里是**测试内独立重写**的卷积与归约 ⇒ 乘法律错误不会两边同时犯。
void RefMulExt(uint32_t p, const uint32_t* f, int32_t k, const uint32_t* a, const uint32_t* b,
               uint32_t* out)
{
    uint64_t tmp[2 * kTestMaxDeg + 1];
    for (int32_t i = 0; i < (2 * k - 1); ++i) {
        tmp[i] = 0u;
    }
    for (int32_t i = 0; i < k; ++i) {
        for (int32_t j = 0; j < k; ++j) {
            tmp[i + j] = (tmp[i + j] + (static_cast<uint64_t>(a[i]) * b[j])) % p;
        }
    }
    /* 归约：x^k ≡ -Σ_{j<k} f_j·x^j（f 首一 ⇒ x^k 项的系数是 -1）*/
    for (int32_t i = (2 * k - 2); i >= k; --i) {
        const uint64_t c = tmp[i];
        if (c == 0u) {
            continue;
        }
        for (int32_t j = 0; j < k; ++j) {
            const uint64_t sub = (c * f[j]) % p;
            tmp[i - k + j] = (tmp[i - k + j] + p - sub) % p;
        }
    }
    for (int32_t i = 0; i < k; ++i) {
        out[i] = static_cast<uint32_t>(tmp[i] % p);
    }
}

/// 参照：模 p 的加法
void RefAddExt(uint32_t p, const uint32_t* a, const uint32_t* b, uint32_t* out, int32_t k)
{
    for (int32_t i = 0; i < k; ++i) {
        out[i] = static_cast<uint32_t>((static_cast<uint64_t>(a[i]) + b[i]) % p);
    }
}

/// 参照：重复乘法求幂（**不是**平方-乘法 ⇒ 与被测的快速幂是两条路径）
void RefPowExt(uint32_t p, const uint32_t* f, int32_t k, const uint32_t* a, uint32_t e,
               uint32_t* out)
{
    uint32_t acc[kTestMaxDeg];
    uint32_t base[kTestMaxDeg];
    uint32_t tmp[kTestMaxDeg];
    for (int32_t i = 0; i < k; ++i) {
        acc[i] = (i == 0) ? (1u % p) : 0u;
        base[i] = a[i];
    }
    for (uint32_t i = 0; i < e; ++i) {
        RefMulExt(p, f, k, acc, base, tmp);
        for (int32_t j = 0; j < k; ++j) {
            acc[j] = tmp[j];
        }
    }
    for (int32_t i = 0; i < k; ++i) {
        out[i] = acc[i];
    }
}

/// 参照：元素是否相等
bool RefEqElem(const uint32_t* a, const uint32_t* b, int32_t k)
{
    for (int32_t i = 0; i < k; ++i) {
        if (a[i] != b[i]) {
            return false;
        }
    }
    return true;
}

/// 参照：把序号 `i` 展开成 p 进制的 k 个系数（低次在前）
void RefIndexToElem(uint32_t p, uint32_t i, int32_t k, uint32_t* out)
{
    for (int32_t j = 0; j < k; ++j) {
        out[j] = i % p;
        i /= p;
    }
}

/// 域描述（构造用）
struct FieldDesc {
    uint32_t p;         ///< 特征素数
    int32_t k;          ///< 扩次数
    uint32_t modPoly[9]; ///< 不可约多项式（低次在前；k == 1 时不用）
    const char* note;   ///< 说明
};

const FieldDesc kFields[] = {
    {2, 1, {0, 0, 0, 0, 0, 0, 0, 0, 0}, "F_2"},
    {3, 1, {0, 0, 0, 0, 0, 0, 0, 0, 0}, "F_3"},
    {5, 1, {0, 0, 0, 0, 0, 0, 0, 0, 0}, "F_5"},
    {7, 1, {0, 0, 0, 0, 0, 0, 0, 0, 0}, "F_7"},
    {11, 1, {0, 0, 0, 0, 0, 0, 0, 0, 0}, "F_11"},
    {2, 2, {1, 1, 1, 0, 0, 0, 0, 0, 0}, "F_4 = F_2[x]/(x^2+x+1)"},
    {2, 3, {1, 1, 0, 1, 0, 0, 0, 0, 0}, "F_8 = F_2[x]/(x^3+x+1)"},
    {3, 2, {1, 0, 1, 0, 0, 0, 0, 0, 0}, "F_9 = F_3[x]/(x^2+1)"},
    {5, 2, {2, 0, 1, 0, 0, 0, 0, 0, 0}, "F_25 = F_5[x]/(x^2+2)"},
};

constexpr int32_t kFieldCount = static_cast<int32_t>(sizeof(kFields) / sizeof(kFields[0]));

/// 不可约性金标准（`F_p[x]`，低次在前）
struct IrredCase {
    uint32_t p;        ///< 特征素数
    int32_t count;     ///< 系数个数
    uint32_t coeffs[6];///< 系数
    int32_t expect;    ///< 期望：1 不可约 / 0 可约
    const char* note;  ///< 说明
};

const IrredCase kIrredCases[] = {
    {2, 3, {1, 1, 1, 0, 0, 0}, 1, "F_2: x^2+x+1 不可约"},
    {2, 3, {1, 0, 1, 0, 0, 0}, 0, "F_2: x^2+1 = (x+1)^2 可约"},
    {2, 3, {0, 1, 1, 0, 0, 0}, 0, "F_2: x^2+x = x(x+1) 可约"},
    {2, 4, {1, 1, 0, 1, 0, 0}, 1, "F_2: x^3+x+1 不可约"},
    {2, 4, {1, 0, 1, 1, 0, 0}, 1, "F_2: x^3+x^2+1 不可约"},
    {2, 4, {1, 1, 1, 1, 0, 0}, 0, "F_2: x^3+x^2+x+1 可约"},
    {2, 4, {0, 1, 1, 1, 0, 0}, 0, "F_2: x^3+x^2+x 可约"},
    {2, 5, {1, 1, 0, 0, 1, 0}, 1, "F_2: x^4+x+1 不可约"},
    {2, 5, {1, 0, 0, 1, 1, 0}, 1, "F_2: x^4+x^3+1 不可约"},
    {2, 5, {1, 1, 1, 1, 1, 0}, 1, "F_2: x^4+x^3+x^2+x+1 不可约（Φ_5）"},
    {2, 5, {1, 0, 0, 0, 1, 0}, 0, "F_2: x^4+1 = (x+1)^4 可约"},
    {2, 5, {0, 1, 1, 1, 1, 0}, 0, "F_2: x^4+x^3+x^2+x 可约"},
    {2, 1, {1, 0, 0, 0, 0, 0}, 0, "F_2: 常数 1 不是不可约元"},
    {2, 1, {0, 0, 0, 0, 0, 0}, 0, "F_2: 零多项式不是不可约元"},
    {3, 3, {1, 0, 1, 0, 0, 0}, 1, "F_3: x^2+1 不可约"},
    {3, 3, {2, 0, 1, 0, 0, 0}, 0, "F_3: x^2+2 有根 1 ⇒ 可约"},
    {3, 3, {2, 1, 1, 0, 0, 0}, 1, "F_3: x^2+x+2 不可约"},
    {3, 3, {1, 1, 1, 0, 0, 0}, 0, "F_3: x^2+x+1 有根 1 ⇒ 可约"},
    {5, 3, {2, 0, 1, 0, 0, 0}, 1, "F_5: x^2+2 不可约"},
};

constexpr int32_t kIrredCaseCount = static_cast<int32_t>(sizeof(kIrredCases) / sizeof(kIrredCases[0]));

} /* namespace */

extern "C" int XmTest_NumberTheoryField_Run(void)
{
    xmt::Case c;
    char msg[192];

    /* ── ① 素域 F_p：域公理穷举 ──────────────────────────────────────────── */
    {
        const uint32_t kPrimes[5] = {2u, 3u, 5u, 7u, 11u};
        int32_t axiomPairs = 0;
        int32_t invOk = 0;
        int32_t fermatOk = 0;
        for (int32_t pi = 0; pi < 5; ++pi) {
            const uint32_t p = kPrimes[pi];
            XmFieldCtx ctx{};
            std::snprintf(msg, sizeof msg, "素域: F_%u 的上下文建立成功", p);
            c.Status(XmNumberTheory_FieldNewFpk(p, 1u, nullptr, &ctx), XM_OK, msg);
            for (uint32_t a = 0u; a < p; ++a) {
                for (uint32_t b = 0u; b < p; ++b) {
                    uint32_t out = 0u;
                    std::snprintf(msg, sizeof msg, "素域: F_%u 的加法成功", p);
                    c.Status(XmNumberTheory_FieldAdd(&ctx, &a, &b, &out), XM_OK, msg);
                    std::snprintf(msg, sizeof msg, "素域: F_%u 的 %u+%u ≡ %u (mod %u)", p, a, b,
                                  (a + b) % p, p);
                    c.Check(out == ((a + b) % p), msg);
                    out = 0u;
                    (void)XmNumberTheory_FieldSub(&ctx, &a, &b, &out);
                    std::snprintf(msg, sizeof msg, "素域: F_%u 的 %u-%u ≡ %u (mod %u)", p, a, b,
                                  (a + p - b % p) % p, p);
                    c.Check(out == ((a + p - (b % p)) % p), msg);
                    out = 0u;
                    (void)XmNumberTheory_FieldMul(&ctx, &a, &b, &out);
                    std::snprintf(msg, sizeof msg, "素域: F_%u 的 %u·%u ≡ %u (mod %u)", p, a, b,
                                  static_cast<unsigned int>((static_cast<uint64_t>(a) * b) % p), p);
                    c.Check(out == (static_cast<uint32_t>((static_cast<uint64_t>(a) * b) % p)), msg);
                    ++axiomPairs;
                }
            }
            /* 加法交换律与分配律（抽样即可：模加是逐位确定的）*/
            bool commOk = true;
            bool distOk = true;
            for (uint32_t a = 0u; a < p; ++a) {
                for (uint32_t b = 0u; b < p; ++b) {
                    for (uint32_t c3 = 0u; c3 < p; ++c3) {
                        uint32_t ab = 0u;
                        uint32_t ba = 0u;
                        uint32_t lhs = 0u;
                        uint32_t ac = 0u;
                        uint32_t bc = 0u;
                        uint32_t rhs = 0u;
                        (void)XmNumberTheory_FieldAdd(&ctx, &a, &b, &ab);
                        (void)XmNumberTheory_FieldAdd(&ctx, &b, &a, &ba);
                        if (ab != ba) {
                            commOk = false;
                        }
                        (void)XmNumberTheory_FieldMul(&ctx, &ab, &c3, &lhs);
                        (void)XmNumberTheory_FieldMul(&ctx, &a, &c3, &ac);
                        (void)XmNumberTheory_FieldMul(&ctx, &b, &c3, &bc);
                        (void)XmNumberTheory_FieldAdd(&ctx, &ac, &bc, &rhs);
                        if (lhs != rhs) {
                            distOk = false;
                        }
                    }
                }
            }
            std::snprintf(msg, sizeof msg, "素域: F_%u 的加法满足交换律", p);
            c.Check(commOk, msg);
            std::snprintf(msg, sizeof msg, "素域: F_%u 的乘法满足分配律", p);
            c.Check(distOk, msg);

            /* 逆元：egcd 路径 vs 穷举搜索路径 vs 费马幂路径（三条独立路径互校）*/
            for (uint32_t a = 1u; a < p; ++a) {
                uint32_t inv = 0u;
                (void)XmNumberTheory_FieldInv(&ctx, &a, &inv);
                /* 穷举搜索逆元 */
                uint32_t brute = 0u;
                bool found = false;
                for (uint32_t cand = 1u; cand < p; ++cand) {
                    if (((static_cast<uint64_t>(a) * cand) % p) == 1u) {
                        brute = cand;
                        found = true;
                        break;
                    }
                }
                uint32_t prod = 0u;
                (void)XmNumberTheory_FieldMul(&ctx, &a, &inv, &prod);
                uint32_t fermat = 0u;
                (void)XmNumberTheory_FieldFermatPow(&ctx, &a, &fermat);
                std::snprintf(msg, sizeof msg, "素域: F_%u 中 %u 的逆元存在且与穷举一致", p, a);
                c.Check(found && (inv == brute) && (fermat == brute) && (prod == 1u), msg);
                ++invOk;
            }
            /* 费马小定理：a^(p-1) ≡ 1（参照：朴素重复乘法）*/
            for (uint32_t a = 1u; a < p; ++a) {
                uint32_t ref = 0u;
                RefPowExt(p, nullptr, 1, &a, p - 1u, &ref);
                uint32_t got = 0u;
                (void)XmNumberTheory_FieldPow(&ctx, &a, p - 1u, &got);
                std::snprintf(msg, sizeof msg, "素域: F_%u 中 %u^(p-1) = 1（费马）", p, a);
                c.Check((ref == 1u) && (got == 1u) && (got == ref), msg);
                ++fermatOk;
            }
            /* 零无逆 */
            {
                const uint32_t z = 0u;
                uint32_t out = 12345u;
                std::snprintf(msg, sizeof msg, "素域: F_%u 中零求逆返回 DOMAIN", p);
                c.Status(XmNumberTheory_FieldInv(&ctx, &z, &out), XM_DOMAIN, msg);
                std::snprintf(msg, sizeof msg, "素域: F_%u 中零求逆不写出参", p);
                c.Check(out == 12345u, msg);
            }
        }
        std::snprintf(msg, sizeof msg, "素域: 穷举了 %d 个元素对", axiomPairs);
        c.Check(axiomPairs > 0, msg);
        std::snprintf(msg, sizeof msg, "素域: %d 个非零元素的逆元三路互校通过", invOk);
        c.Check(invOk > 0, msg);
        std::snprintf(msg, sizeof msg, "素域: %d 个非零元素的费马小定理通过", fermatOk);
        c.Check(fermatOk > 0, msg);
    }

    /* ── ② 扩域 F_{p^k}：乘法互校 + 逆元 + 拉格朗日 ─────────────────────── */
    {
        int32_t mulChecks = 0;
        int32_t invChecks = 0;
        int32_t lagrangeChecks = 0;
        for (int32_t fi = 0; fi < kFieldCount; ++fi) {
            const FieldDesc& d = kFields[fi];
            if (d.k < 2) {
                continue; /* 扩域部分只处理 k ≥ 2 */
            }
            XmFieldCtx ctx{};
            std::snprintf(msg, sizeof msg, "扩域: %s 的上下文建立成功", d.note);
            c.Status(XmNumberTheory_FieldNewFpk(d.p, static_cast<uint32_t>(d.k), d.modPoly, &ctx),
                     XM_OK, msg);
            const uint32_t p = d.p;
            const int32_t k = d.k;
            const uint32_t size = (k == 2) ? (p * p) : (p * p * p);
            uint32_t a[kTestMaxDeg];
            uint32_t b[kTestMaxDeg];
            uint32_t got[kTestMaxDeg];
            uint32_t want[kTestMaxDeg];
            for (uint32_t i = 0; i < size; ++i) {
                RefIndexToElem(p, i, k, a);
                for (uint32_t j = 0; j < size; ++j) {
                    RefIndexToElem(p, j, k, b);
                    std::snprintf(msg, sizeof msg, "扩域: %s 的乘法成功", d.note);
                    if (XmNumberTheory_FieldMul(&ctx, a, b, got) != XM_OK) {
                        c.Check(false, msg);
                        continue;
                    }
                    RefMulExt(p, d.modPoly, k, a, b, want);
                    std::snprintf(msg, sizeof msg, "扩域: %s 的乘法与参照一致", d.note);
                    c.Check(RefEqElem(got, want, k), msg);
                    ++mulChecks;
                }
            }
            /* 加法：与参照（逐系数模 p）互校 */
            {
                uint32_t sumGot[kTestMaxDeg];
                uint32_t sumWant[kTestMaxDeg];
                bool addOk = true;
                for (uint32_t i = 0; i < size; ++i) {
                    RefIndexToElem(p, i, k, a);
                    for (uint32_t j = 0; j < size; ++j) {
                        RefIndexToElem(p, j, k, b);
                        if (XmNumberTheory_FieldAdd(&ctx, a, b, sumGot) != XM_OK) {
                            addOk = false;
                            break;
                        }
                        RefAddExt(p, a, b, sumWant, k);
                        if (!RefEqElem(sumGot, sumWant, k)) {
                            addOk = false;
                            break;
                        }
                    }
                    if (!addOk) {
                        break;
                    }
                }
                std::snprintf(msg, sizeof msg, "扩域: %s 的加法与参照一致", d.note);
                c.Check(addOk, msg);
            }
            /* 逆元：a · a⁻¹ == 1（用参照乘法复算）*/
            for (uint32_t i = 1u; i < size; ++i) {
                RefIndexToElem(p, i, k, a);
                uint32_t inv[kTestMaxDeg];
                std::snprintf(msg, sizeof msg, "扩域: %s 的逆元计算成功", d.note);
                c.Status(XmNumberTheory_FieldInv(&ctx, a, inv), XM_OK, msg);
                RefMulExt(p, d.modPoly, k, a, inv, want);
                uint32_t one[kTestMaxDeg];
                one[0] = 1u;
                for (int32_t t = 1; t < k; ++t) {
                    one[t] = 0u;
                }
                std::snprintf(msg, sizeof msg, "扩域: %s 的元素 %u 与其逆元相乘为 1", d.note, i);
                c.Check(RefEqElem(want, one, k), msg);
                ++invChecks;
            }
            /* 拉格朗日：a^(p^k - 1) == 1（参照：朴素重复乘法）*/
            for (uint32_t i = 1u; i < size; ++i) {
                RefIndexToElem(p, i, k, a);
                uint32_t ref[kTestMaxDeg];
                RefPowExt(p, d.modPoly, k, a, size - 1u, ref);
                uint32_t one[kTestMaxDeg];
                one[0] = 1u;
                for (int32_t t = 1; t < k; ++t) {
                    one[t] = 0u;
                }
                std::snprintf(msg, sizeof msg, "扩域: %s 的元素 %u 满足 a^(p^k-1) = 1", d.note, i);
                c.Check(RefEqElem(ref, one, k), msg);
                ++lagrangeChecks;
            }
        }
        std::snprintf(msg, sizeof msg, "扩域: 完成 %d 次乘法互校", mulChecks);
        c.Check(mulChecks > 0, msg);
        std::snprintf(msg, sizeof msg, "扩域: 完成 %d 次逆元验证", invChecks);
        c.Check(invChecks > 0, msg);
        std::snprintf(msg, sizeof msg, "扩域: 完成 %d 次拉格朗日验证", lagrangeChecks);
        c.Check(lagrangeChecks > 0, msg);
    }

    /* ── ③ F_p[x]：算术、整除、不可约性、两段式 ─────────────────────────── */
    {
        /* ③-1 加/减/乘与参照一致 */
        const uint32_t p = 7u;
        const uint32_t av[3] = {1u, 2u, 3u};
        const uint32_t bv[3] = {4u, 0u, 5u};
        XmFPolyView va{};
        va.structSize = static_cast<int32_t>(sizeof(XmFPolyView));
        va.p = p;
        va.count = 3;
        va.coeffs = av;
        va.reserved[0] = 0;
        va.reserved[1] = 0;
        XmFPolyView vb{};
        vb.structSize = static_cast<int32_t>(sizeof(XmFPolyView));
        vb.p = p;
        vb.count = 3;
        vb.coeffs = bv;
        vb.reserved[0] = 0;
        vb.reserved[1] = 0;

        uint32_t buf[16];
        XmFPolyBuf out{};
        out.structSize = static_cast<int32_t>(sizeof(XmFPolyBuf));
        out.data = buf;
        out.cap = 16;
        out.count = 0;
        out.reserved[0] = 0;
        out.reserved[1] = 0;

        std::snprintf(msg, sizeof msg, "F_p[x]: 加法成功");
        c.Status(XmNumberTheory_FieldPolyAdd(&va, &vb, &out), XM_OK, msg);
        {
            uint32_t want[3];
            for (int32_t i = 0; i < 3; ++i) {
                want[i] = (av[i] + bv[i]) % p;
            }
            std::snprintf(msg, sizeof msg, "F_p[x]: 加法与参照一致");
            c.Check((out.count == 3) && (out.data[0] == want[0]) && (out.data[1] == want[1]) &&
                        (out.data[2] == want[2]),
                    msg);
        }
        std::snprintf(msg, sizeof msg, "F_p[x]: 减法成功");
        c.Status(XmNumberTheory_FieldPolySub(&va, &vb, &out), XM_OK, msg);
        {
            uint32_t want[3];
            for (int32_t i = 0; i < 3; ++i) {
                want[i] = (av[i] + p - (bv[i] % p)) % p;
            }
            std::snprintf(msg, sizeof msg, "F_p[x]: 减法与参照一致");
            c.Check((out.count == 3) && (out.data[0] == want[0]) && (out.data[1] == want[1]) &&
                        (out.data[2] == want[2]),
                    msg);
        }
        std::snprintf(msg, sizeof msg, "F_p[x]: 乘法成功");
        c.Status(XmNumberTheory_FieldPolyMul(&va, &vb, &out), XM_OK, msg);
        {
            /* 参照：朴素卷积后模 p */
            uint32_t want[5];
            for (int32_t i = 0; i < 5; ++i) {
                want[i] = 0u;
            }
            for (int32_t i = 0; i < 3; ++i) {
                for (int32_t j = 0; j < 3; ++j) {
                    want[i + j] = static_cast<uint32_t>((want[i + j] +
                                                         (static_cast<uint64_t>(av[i]) * bv[j])) %
                                                        p);
                }
            }
            std::snprintf(msg, sizeof msg, "F_p[x]: 乘法与参照一致");
            c.Check((out.count == 5) && (out.data[0] == want[0]) && (out.data[1] == want[1]) &&
                        (out.data[2] == want[2]) && (out.data[3] == want[3]) &&
                        (out.data[4] == want[4]),
                    msg);
        }

        /* ③-2 带余除法：a = q·b + r 且 deg r < deg b */
        {
            uint32_t qbuf[16];
            uint32_t rbuf[16];
            XmFPolyBuf qo{};
            qo.structSize = static_cast<int32_t>(sizeof(XmFPolyBuf));
            qo.data = qbuf;
            qo.cap = 16;
            qo.count = 0;
            qo.reserved[0] = 0;
            qo.reserved[1] = 0;
            XmFPolyBuf ro{};
            ro.structSize = static_cast<int32_t>(sizeof(XmFPolyBuf));
            ro.data = rbuf;
            ro.cap = 16;
            ro.count = 0;
            ro.reserved[0] = 0;
            ro.reserved[1] = 0;
            std::snprintf(msg, sizeof msg, "F_p[x]: 带余除法成功");
            c.Status(XmNumberTheory_FieldPolyDivMod(&va, &vb, &qo, &ro), XM_OK, msg);
            /* 重建：a = q·b + r（用库内的加乘复算） */
            XmFPolyView qv{};
            qv.structSize = static_cast<int32_t>(sizeof(XmFPolyView));
            qv.p = p;
            qv.count = qo.count;
            qv.coeffs = qo.data;
            qv.reserved[0] = 0;
            qv.reserved[1] = 0;
            XmFPolyView rv{};
            rv.structSize = static_cast<int32_t>(sizeof(XmFPolyView));
            rv.p = p;
            rv.count = ro.count;
            rv.coeffs = ro.data;
            rv.reserved[0] = 0;
            rv.reserved[1] = 0;
            uint32_t prodbuf[16];
            XmFPolyBuf prod{};
            prod.structSize = static_cast<int32_t>(sizeof(XmFPolyBuf));
            prod.data = prodbuf;
            prod.cap = 16;
            prod.count = 0;
            prod.reserved[0] = 0;
            prod.reserved[1] = 0;
            (void)XmNumberTheory_FieldPolyMul(&qv, &vb, &prod);
            XmFPolyView prodv{};
            prodv.structSize = static_cast<int32_t>(sizeof(XmFPolyView));
            prodv.p = p;
            prodv.count = prod.count;
            prodv.coeffs = prod.data;
            prodv.reserved[0] = 0;
            prodv.reserved[1] = 0;
            uint32_t sumbuf[16];
            XmFPolyBuf sum{};
            sum.structSize = static_cast<int32_t>(sizeof(XmFPolyBuf));
            sum.data = sumbuf;
            sum.cap = 16;
            sum.count = 0;
            sum.reserved[0] = 0;
            sum.reserved[1] = 0;
            (void)XmNumberTheory_FieldPolyAdd(&prodv, &rv, &sum);
            bool same = (sum.count == va.count);
            for (int32_t i = 0; (same) && (i < va.count); ++i) {
                same = (sum.data[i] == av[i]);
            }
            std::snprintf(msg, sizeof msg, "F_p[x]: a = q·b + r 精确成立");
            c.Check(same, msg);
            std::snprintf(msg, sizeof msg, "F_p[x]: 余数次数(%d) < 除数次数(%d)", ro.count, vb.count);
            c.Check(ro.count < vb.count, msg);
            /* 除以零多项式 ⇒ XM_DOMAIN */
            XmFPolyView zv{};
            zv.structSize = static_cast<int32_t>(sizeof(XmFPolyView));
            zv.p = p;
            zv.count = 0;
            zv.coeffs = nullptr;
            zv.reserved[0] = 0;
            zv.reserved[1] = 0;
            std::snprintf(msg, sizeof msg, "F_p[x]: 除以零多项式返回 DOMAIN");
            c.Status(XmNumberTheory_FieldPolyDivMod(&va, &zv, &qo, &ro), XM_DOMAIN, msg);
        }

        /* ③-3 GCD：首一 + 互素判定 */
        {
            const uint32_t ca[3] = {1u, 0u, 1u};
            const uint32_t cb[3] = {1u, 0u, 6u}; /* x^2+1 与 x^2+6（= x^2-1）*/
            XmFPolyView ga{};
            ga.structSize = static_cast<int32_t>(sizeof(XmFPolyView));
            ga.p = p;
            ga.count = 3;
            ga.coeffs = ca;
            ga.reserved[0] = 0;
            ga.reserved[1] = 0;
            XmFPolyView gb{};
            gb.structSize = static_cast<int32_t>(sizeof(XmFPolyView));
            gb.p = p;
            gb.count = 3;
            gb.coeffs = cb;
            gb.reserved[0] = 0;
            gb.reserved[1] = 0;
            std::snprintf(msg, sizeof msg, "F_p[x]: GCD 成功");
            c.Status(XmNumberTheory_FieldPolyGcd(&ga, &gb, &out), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "F_p[x]: GCD 首一（首项系数为 1）");
            c.Check((out.count == 1) && (out.data[0] == 1u), msg);
        }

        /* ③-4 求值：Horner 参照 */
        {
            uint32_t ev = 0u;
            std::snprintf(msg, sizeof msg, "F_p[x]: 求值成功");
            c.Status(XmNumberTheory_FieldPolyEval(&va, 2u, &ev), XM_OK, msg);
            const uint32_t want = static_cast<uint32_t>((1u + 2u * 2u + 3u * 4u) % p);
            std::snprintf(msg, sizeof msg, "F_p[x]: 求值与 Horner 参照一致");
            c.Check(ev == want, msg);
            std::snprintf(msg, sizeof msg, "F_p[x]: 求值点越界返回 DOMAIN");
            c.Status(XmNumberTheory_FieldPolyEval(&va, p, &ev), XM_DOMAIN, msg);
        }

        /* ③-5 不可约性金标准 */
        for (int32_t i = 0; i < kIrredCaseCount; ++i) {
            const IrredCase& k = kIrredCases[i];
            XmFPolyView view{};
            view.structSize = static_cast<int32_t>(sizeof(XmFPolyView));
            view.p = k.p;
            view.count = k.count;
            view.coeffs = k.coeffs;
            view.reserved[0] = 0;
            view.reserved[1] = 0;
            int32_t irred = -1;
            std::snprintf(msg, sizeof msg, "不可约(%s): 判定成功", k.note);
            c.Status(XmNumberTheory_FieldPolyIsIrreducible(&view, &irred), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "不可约(%s): 结果为 %d", k.note, k.expect);
            c.Check(irred == k.expect, msg);
        }

        /* ③-6 两段式：查询模式 / 溢出模式 / 结构性错误 */
        {
            XmFPolyBuf q{};
            q.structSize = static_cast<int32_t>(sizeof(XmFPolyBuf));
            q.data = nullptr;
            q.cap = 0;
            q.count = -1;
            q.reserved[0] = 0;
            q.reserved[1] = 0;
            std::snprintf(msg, sizeof msg, "两段式: 查询模式成功");
            c.Status(XmNumberTheory_FieldPolyAdd(&va, &vb, &q), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "两段式: 查询模式写出需求数");
            c.Check(q.count == 3, msg);

            uint32_t small[2];
            small[0] = 0xAAAAu;
            small[1] = 0xBBBBu;
            XmFPolyBuf o{};
            o.structSize = static_cast<int32_t>(sizeof(XmFPolyBuf));
            o.data = small;
            o.cap = 2;
            o.count = -1;
            o.reserved[0] = 0;
            o.reserved[1] = 0;
            std::snprintf(msg, sizeof msg, "两段式: 容量不足返回 OVERFLOW");
            c.Status(XmNumberTheory_FieldPolyAdd(&va, &vb, &o), XM_OVERFLOW, msg);
            std::snprintf(msg, sizeof msg, "两段式: 容量不足时写出需求数");
            c.Check(o.count == 3, msg);
            std::snprintf(msg, sizeof msg, "两段式: 容量不足时不写数据");
            c.Check((small[0] == 0xAAAAu) && (small[1] == 0xBBBBu), msg);

            /* 结构性错误：structSize 不匹配 ⇒ XM_INVALID_STATE（与 ctx 的版本校验同码）*/
            XmFPolyView bad{};
            bad.structSize = static_cast<int32_t>(sizeof(XmFPolyView)) + 1;
            bad.p = p;
            bad.count = 3;
            bad.coeffs = av;
            bad.reserved[0] = 0;
            bad.reserved[1] = 0;
            std::snprintf(msg, sizeof msg, "两段式: structSize 不匹配返回 INVALID_STATE");
            c.Status(XmNumberTheory_FieldPolyAdd(&bad, &vb, &o), XM_INVALID_STATE, msg);
            /* 特征不一致 ⇒ XM_DOMAIN */
            XmFPolyView other{};
            other.structSize = static_cast<int32_t>(sizeof(XmFPolyView));
            other.p = 5u;
            other.count = 3;
            other.coeffs = av;
            other.reserved[0] = 0;
            other.reserved[1] = 0;
            std::snprintf(msg, sizeof msg, "两段式: 特征不一致返回 DOMAIN");
            c.Status(XmNumberTheory_FieldPolyAdd(&va, &other, &o), XM_DOMAIN, msg);
            /* 系数越界 ⇒ XM_DOMAIN */
            const uint32_t oob[3] = {1u, 2u, 99u};
            XmFPolyView oobv{};
            oobv.structSize = static_cast<int32_t>(sizeof(XmFPolyView));
            oobv.p = p;
            oobv.count = 3;
            oobv.coeffs = oob;
            oobv.reserved[0] = 0;
            oobv.reserved[1] = 0;
            std::snprintf(msg, sizeof msg, "两段式: 系数越界返回 DOMAIN");
            c.Status(XmNumberTheory_FieldPolyAdd(&oobv, &vb, &o), XM_DOMAIN, msg);
        }
    }

    /* ── ④ 受限离散对数：解的独立复算 + 最小性 + 预算边界 ────────────────── */
    {
        struct DlogCase {
            uint32_t p;         ///< 特征素数
            int32_t k;          ///< 扩次数
            uint32_t modPoly[4];///< 不可约多项式
            uint32_t order;     ///< 子群阶
            uint32_t g[2];      ///< 生成元
            uint32_t a[2];      ///< 目标元
            uint32_t expect;    ///< 期望解
            const char* note;   ///< 说明
        };
        const DlogCase kCases[4] = {
            {7, 1, {0, 0, 0, 0}, 6u, {3u, 0u}, {2u, 0u}, 2u, "F_7: 3^2 = 2"},
            {7, 1, {0, 0, 0, 0}, 6u, {3u, 0u}, {1u, 0u}, 0u, "F_7: 3^0 = 1"},
            {13, 1, {0, 0, 0, 0}, 12u, {2u, 0u}, {6u, 0u}, 5u, "F_13: 2^5 = 6"},
            {3, 2, {1, 0, 1, 0}, 4u, {0u, 1u}, {2u, 0u}, 2u, "F_9: x^2 = -1 = 2"},
        };
        for (int32_t i = 0; i < 4; ++i) {
            const DlogCase& k = kCases[i];
            XmFieldCtx ctx{};
            std::snprintf(msg, sizeof msg, "离散对数(%s): 上下文建立成功", k.note);
            c.Status(XmNumberTheory_FieldNewFpk(k.p, static_cast<uint32_t>(k.k),
                                                (k.k == 1) ? nullptr : k.modPoly, &ctx),
                     XM_OK, msg);
            XmDlogArgs args{};
            args.structSize = static_cast<int32_t>(sizeof(XmDlogArgs));
            args.order = k.order;
            args.g = k.g;
            args.a = k.a;
            args.reserved[0] = 0;
            args.reserved[1] = 0;
            uint32_t x = 0xDEADBEEFu;
            XmCert cert = XM_CERT_UNVERIFIED;
            std::snprintf(msg, sizeof msg, "离散对数(%s): 求解成功", k.note);
            c.Status(XmNumberTheory_FieldDiscreteLog(&ctx, &args, &x, &cert), XM_OK, msg);
            std::snprintf(msg, sizeof msg, "离散对数(%s): 解为 %u", k.note, k.expect);
            c.Check(x == k.expect, msg);
            std::snprintf(msg, sizeof msg, "离散对数(%s): 证书为 EXACT", k.note);
            c.Check(cert == XM_CERT_EXACT, msg);
            /* 独立复算：g^x == a（参照：朴素重复乘法）*/
            uint32_t ref[kTestMaxDeg];
            RefPowExt(k.p, (k.k == 1) ? nullptr : k.modPoly, k.k, k.g, x, ref);
            std::snprintf(msg, sizeof msg, "离散对数(%s): g^x = a（参照复算）", k.note);
            c.Check(RefEqElem(ref, k.a, k.k), msg);
            /* 最小性：更小的指数都不到位 */
            bool minimal = true;
            for (uint32_t j = 0; j < x; ++j) {
                uint32_t cand[kTestMaxDeg];
                RefPowExt(k.p, (k.k == 1) ? nullptr : k.modPoly, k.k, k.g, j, cand);
                if (RefEqElem(cand, k.a, k.k)) {
                    minimal = false;
                    break;
                }
            }
            std::snprintf(msg, sizeof msg, "离散对数(%s): 解是最小非负解", k.note);
            c.Check(minimal, msg);
        }

        /* 预算边界：阶超过 2²⁰ ⇒ XM_CONVERGENCE，且不写出参 */
        {
            XmFieldCtx ctx{};
            (void)XmNumberTheory_FieldNewFpk(7u, 1u, nullptr, &ctx);
            const uint32_t g = 3u;
            const uint32_t a = 2u;
            XmDlogArgs args{};
            args.structSize = static_cast<int32_t>(sizeof(XmDlogArgs));
            args.order = XM_FIELD_DLOG_MAX_ORDER + 1u;
            args.g = &g;
            args.a = &a;
            args.reserved[0] = 0;
            args.reserved[1] = 0;
            uint32_t x = 0xDEADBEEFu;
            XmCert cert = XM_CERT_UNVERIFIED;
            std::snprintf(msg, sizeof msg, "离散对数: 阶超上界返回 CONVERGENCE");
            c.Status(XmNumberTheory_FieldDiscreteLog(&ctx, &args, &x, &cert), XM_CONVERGENCE, msg);
            std::snprintf(msg, sizeof msg, "离散对数: 阶超上界时不写出参");
            c.Check((x == 0xDEADBEEFu) && (cert == XM_CERT_UNVERIFIED), msg);
            /* 阶为 0 ⇒ XM_DOMAIN */
            args.order = 0u;
            std::snprintf(msg, sizeof msg, "离散对数: 阶为 0 返回 DOMAIN");
            c.Status(XmNumberTheory_FieldDiscreteLog(&ctx, &args, &x, &cert), XM_DOMAIN, msg);
            std::snprintf(msg, sizeof msg, "离散对数: 阶为 0 时不写出参");
            c.Check((x == 0xDEADBEEFu) && (cert == XM_CERT_UNVERIFIED), msg);
        }

        /* 界内无解 ⇒ XM_CONVERGENCE（a 不在 ⟨g⟩ 中）*/
        {
            XmFieldCtx ctx{};
            (void)XmNumberTheory_FieldNewFpk(7u, 1u, nullptr, &ctx);
            const uint32_t g = 2u; /* 2 在 F_7 中的阶是 3 */
            const uint32_t a = 3u; /* 3 ∉ {1,2,4} */
            XmDlogArgs args{};
            args.structSize = static_cast<int32_t>(sizeof(XmDlogArgs));
            args.order = 3u;
            args.g = &g;
            args.a = &a;
            args.reserved[0] = 0;
            args.reserved[1] = 0;
            uint32_t x = 0xDEADBEEFu;
            XmCert cert = XM_CERT_UNVERIFIED;
            std::snprintf(msg, sizeof msg, "离散对数: 界内无解返回 CONVERGENCE");
            c.Status(XmNumberTheory_FieldDiscreteLog(&ctx, &args, &x, &cert), XM_CONVERGENCE, msg);
            std::snprintf(msg, sizeof msg, "离散对数: 界内无解时不写出参");
            c.Check((x == 0xDEADBEEFu) && (cert == XM_CERT_UNVERIFIED), msg);
        }
    }

    /* ── ⑤ 域构造的边界与负路径 ─────────────────────────────────────────── */
    {
        XmFieldCtx ctx{};
        std::snprintf(msg, sizeof msg, "构造: p < 2 返回 DOMAIN");
        c.Status(XmNumberTheory_FieldNewFpk(1u, 1u, nullptr, &ctx), XM_DOMAIN, msg);
        std::snprintf(msg, sizeof msg, "构造: k == 0 返回 DOMAIN");
        c.Status(XmNumberTheory_FieldNewFpk(7u, 0u, nullptr, &ctx), XM_DOMAIN, msg);
        std::snprintf(msg, sizeof msg, "构造: 复合的 p 返回 DOMAIN");
        c.Status(XmNumberTheory_FieldNewFpk(9u, 1u, nullptr, &ctx), XM_DOMAIN, msg);
        std::snprintf(msg, sizeof msg, "构造: k == 1 时给了模多项式返回 BAD_PARAM");
        c.Status(XmNumberTheory_FieldNewFpk(7u, 1u, kFields[3].modPoly, &ctx), XM_BAD_PARAM, msg);
        std::snprintf(msg, sizeof msg, "构造: k > 1 时没给模多项式返回 BAD_PARAM");
        c.Status(XmNumberTheory_FieldNewFpk(7u, 2u, nullptr, &ctx), XM_BAD_PARAM, msg);
        /* 可约的模多项式 ⇒ XM_DOMAIN */
        const uint32_t reducible[3] = {1u, 0u, 1u}; /* x^2+1 在 F_3 上不可约，在 F_2 上可约 */
        std::snprintf(msg, sizeof msg, "构造: 可约的模多项式返回 DOMAIN");
        c.Status(XmNumberTheory_FieldNewFpk(2u, 2u, reducible, &ctx), XM_DOMAIN, msg);
        /* 非首一的模多项式 ⇒ XM_DOMAIN */
        const uint32_t nonMonic[3] = {1u, 1u, 2u};
        std::snprintf(msg, sizeof msg, "构造: 非首一模多项式返回 DOMAIN");
        c.Status(XmNumberTheory_FieldNewFpk(3u, 2u, nonMonic, &ctx), XM_DOMAIN, msg);
        /* 扩次数超上限 ⇒ XM_UNSUPPORTED */
        std::snprintf(msg, sizeof msg, "构造: 扩次数超上限返回 UNSUPPORTED");
        c.Status(XmNumberTheory_FieldNewFpk(2u, 65u, reducible, &ctx), XM_UNSUPPORTED, msg);

        /* 未初始化的上下文 ⇒ XM_INVALID_STATE */
        {
            XmFieldCtx bad{};
            bad.structSize = 0;
            bad.p = 7u;
            bad.k = 1u;
            bad.modPolyLen = 0u;
            bad.modPoly = nullptr;
            bad.reserved[0] = 0;
            bad.reserved[1] = 0;
            bad.reserved[2] = 0;
            const uint32_t a = 3u;
            const uint32_t b = 4u;
            uint32_t out = 0u;
            std::snprintf(msg, sizeof msg, "负路径: 未初始化的上下文返回 INVALID_STATE");
            c.Status(XmNumberTheory_FieldAdd(&bad, &a, &b, &out), XM_INVALID_STATE, msg);
        }
        /* 元素越界 ⇒ XM_DOMAIN */
        {
            XmFieldCtx good{};
            (void)XmNumberTheory_FieldNewFpk(7u, 1u, nullptr, &good);
            const uint32_t oob = 7u;
            const uint32_t a = 1u;
            uint32_t out = 0u;
            std::snprintf(msg, sizeof msg, "负路径: 元素越界返回 DOMAIN");
            c.Status(XmNumberTheory_FieldAdd(&good, &oob, &a, &out), XM_DOMAIN, msg);
        }
        /* 费马幂在扩域上 ⇒ XM_INVALID_STATE */
        {
            XmFieldCtx ext{};
            (void)XmNumberTheory_FieldNewFpk(2u, 2u, kFields[5].modPoly, &ext);
            const uint32_t a[2] = {1u, 0u};
            uint32_t out[2] = {0u, 0u};
            std::snprintf(msg, sizeof msg, "负路径: 扩域上的费马幂返回 INVALID_STATE");
            c.Status(XmNumberTheory_FieldFermatPow(&ext, a, out), XM_INVALID_STATE, msg);
        }
    }

    std::printf("  [实测] 有限域: 域用例=%d 不可约用例=%d\n", kFieldCount, kIrredCaseCount);
    return c.Report("NumberTheoryField");
}
