/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumberTheoryBernoulli.cpp
 *  模块:   tests/Unit/NumberTheory（L1 数论套件） / bernoulli
 *  职责:   Bernoulli 数原语的精确有理形态、f64 视图与能力边界的对账
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 精确值对的是「金标准表」，不是「另一份实现」**：表中 B_0..B_35 是
 *      DLMF 24.2 的公开值，另经外部精确有理复算（形式幂级数求逆，与本库两条
 *      C++ 路径都不同的第三个算法）逐项核对 ⇒ 表与被测**无代码共用**。
 *
 *      **R2 f64 视图对的是「正确舍入值」**：参照用纯整数二进制长除法构造 53 位
 *      有效数字（见助手 R3），**不经过浮点除法** ⇒ 与被测的硬件浮点除法在算法
 *      层面独立 ⇒ ULP 距离必须恰为 0（不是"差不多"）。
 *
 *      **R3 误差界按 03 篇 §3.1 与 D-22 口径核对**：有效上界取
 *      `max(err.abs, err.rel × |value|)`；真值用 long double 复算（比 f64 多
 *      约 11 位有效位 ⇒ 误差测量本身的相对误差约 2^-64，远小于被核对的 2^-53
 *      量级，不会掩盖越界）。**界为 0 只允许出现在真精确处**（B_0 与全部
 *      B_{2k+1} = 0）。
 *
 *      **R4 能力边界先查后用**：`XmNumberTheory_BernoulliMaxIndex` 给出的上界
 *      必须与实际行为严格一致（查表说行的下标**必须**成功，查表说超界的下标
 *      **必须**返回 XM_UNSUPPORTED）⇒ 边界不是文档承诺而是可执行事实。
 *
 *      **R5 两个入口的边界是「逐点」一致，不是「连续前缀」**：连续前缀上界
 *      （本构型 35）之外仍存在**可达的空洞**（`B_36` 装不下、`B_38` 装得下）
 *      ⇒ 公共头的承诺「同一个 n 在两个入口上要么都成功、要么都
 *      `XM_UNSUPPORTED`」必须被逐点核对（n = 0..40），否则"两个入口口径一致"
 *      只是注释里的说法。
 *
 *      **R6 公共 constexpr 表必须与 f64 视图**逐位相同**（D-30 rev2 ①）**：
 *      `XmNumberTheory_BernoulliEvenF64`（B_2…B_16 的 f64 视图）是消费方替调
 *      本地副本的来源 ⇒ 判据是**位模式完全相同**（用 `std::bit_cast` 比，不做
 *      数值比较）⇒ 8 项逐项相等才算通过。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、numbertheory/bernoulli、arith/rational
 *  导出:   XmTest_NumberTheoryBernoulli_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L1 数论第一批切片：Bernoulli 套件）
 *      2026-10-22  rev2  补判据：两个入口的能力边界**逐点**一致（含前缀之外的空洞）
 *      2026-10-22  rev3  补判据：公共 constexpr 表与 f64 视图**逐位相同**（D-30 rev2 ①）
 *============================================================================*/
#include "Framework/Case.h"
#include "NumberTheoryTestUtil.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Rational.h"
#include "XMath/NumberTheory/Bernoulli.h"

#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>

namespace {

using xmnumtest::kBernoulliGolden;
using xmnumtest::kBernoulliGoldenCount;

/// 哨兵（用于验证"失败不写出参"）
constexpr double kSentinelValue = -1.2345678901234567e-301;

/// 有理数的分子/分母（整数直读，不经浮点）
struct NumDen {
    int64_t num;
    int64_t den;
};

/// 取有理数的分子分母（失败返回 false）
bool ReadNumDen(XmRational r, NumDen* out)
{
    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    if (XmRational_NumDen(r, &num, &den) != XM_OK) {
        return false;
    }
    const bool ok = xmnumtest::XmTestNum_BigToI64(num, &out->num) &&
                    xmnumtest::XmTestNum_BigToI64(den, &out->den);
    (void)XmBigInt_Release(num);
    (void)XmBigInt_Release(den);
    return ok;
}

} /* namespace */

int XmTest_NumberTheoryBernoulli_Run(void)
{
    xmt::Case c;

    /* ── ① 精确有理形态逐项对金标准表 ─────────────────────────────────────── */
    for (int32_t i = 0; i < kBernoulliGoldenCount; ++i) {
        const xmnumtest::BernoulliGolden& g = kBernoulliGolden[i];
        XmRational r = nullptr;
        const XmStatus st = XmNumberTheory_BernoulliNum(g.n, &r);
        char msg[96];
        std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 精确值入口成功", g.n);
        c.Status(st, XM_OK, msg);
        if (!XM_SUCCEEDED(st)) {
            continue;
        }
        NumDen nd{0, 0};
        std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 可读出分子分母", g.n);
        c.Check(ReadNumDen(r, &nd), msg);
        std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 分子 = %lld（金标准 %lld）", g.n,
                      static_cast<long long>(nd.num), static_cast<long long>(g.num));
        c.Check(nd.num == g.num, msg);
        std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 分母 = %lld（金标准 %lld）", g.n,
                      static_cast<long long>(nd.den), static_cast<long long>(g.den));
        c.Check(nd.den == g.den, msg);
        /* 分母恒正、分子分母互素 ⇒ 与「未约分的同值」构造出的结果逐项相同
         * （XmRational_FromInts 构造时即约分 ⇒ 幂等） */
        XmRational again = nullptr;
        if (XmRational_FromInts(nd.num, nd.den, &again) == XM_OK) {
            NumDen nd2{0, 0};
            std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 的分子分母已互素且分母为正", g.n);
            c.Check(ReadNumDen(again, &nd2) && (nd2.num == nd.num) && (nd2.den == nd.den), msg);
            (void)XmRational_Release(again);
        }
        (void)XmRational_Release(r);
    }

    /* ── ② B_1 的约定是机读的（第一约定 = -1/2）──────────────────────────── */
    {
        XmRational r = nullptr;
        c.Status(XmNumberTheory_BernoulliNum(1, &r), XM_OK, "Bernoulli: B_1 入口成功");
        NumDen nd{0, 0};
        c.Check(ReadNumDen(r, &nd), "Bernoulli: B_1 可读出分子分母");
        c.Check(nd.num == XM_BERNOULLI_B1_NUM, "Bernoulli: B_1 分子 = XM_BERNOULLI_B1_NUM");
        c.Check(nd.den == XM_BERNOULLI_B1_DEN, "Bernoulli: B_1 分母 = XM_BERNOULLI_B1_DEN");
        (void)XmRational_Release(r);
    }

    /* ── ③ B_{2k+1} = 0（k >= 1）─────────────────────────────────────────── */
    for (int32_t n = 3; n <= 35; n += 2) {
        XmRational r = nullptr;
        if (XmNumberTheory_BernoulliNum(n, &r) != XM_OK) {
            c.Check(false, "Bernoulli: 奇数下标入口成功");
            continue;
        }
        NumDen nd{0, 0};
        char msg[96];
        std::snprintf(msg, sizeof msg, "Bernoulli: B_%d = 0/1", n);
        c.Check(ReadNumDen(r, &nd) && (nd.num == 0) && (nd.den == 1), msg);
        (void)XmRational_Release(r);
    }

    /* ── ④ f64 视图：正确舍入 + 误差界有效 ───────────────────────────────── */
    double maxAbsErr = 0.0;
    double maxRelErr = 0.0;
    int64_t maxUlp = 0;
    int32_t maxUlpAt = -1;
    for (int32_t i = 0; i < kBernoulliGoldenCount; ++i) {
        const xmnumtest::BernoulliGolden& g = kBernoulliGolden[i];
        double value = kSentinelValue;
        XmErrBound err{0.0, 0.0};
        char msg[112];
        std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 的 f64 入口成功", g.n);
        c.Status(XmNumberTheory_BernoulliF64(g.n, &value, &err), XM_OK, msg);

        /* 参照：纯整数长除法的正确舍入值（不经过浮点除法） */
        double ref = 0.0;
        const bool refOk = xmnumtest::ExactRatioToDouble(g.num, g.den, &ref);
        std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 的参照值可构造", g.n);
        c.Check(refOk, msg);
        if (!refOk) {
            continue;
        }
        const int64_t ulp = xmt::UlpDistance(value, ref);
        std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 的 f64 值 = 正确舍入值（ULP 距离 0）", g.n);
        c.Check(ulp == 0, msg);
        if ((ulp > maxUlp) || (maxUlpAt < 0)) {
            maxUlp = ulp;
            maxUlpAt = g.n;
        }

        /* 真值（long double 复算，比 f64 多约 11 位有效位） */
        const long double truth =
            (static_cast<long double>(g.num)) / (static_cast<long double>(g.den));
        const long double got = static_cast<long double>(value);
        const long double absErr = (got > truth) ? (got - truth) : (truth - got);
        const long double relErr =
            (truth == 0.0L) ? 0.0L : (absErr / ((truth < 0.0L) ? -truth : truth));
        if (static_cast<double>(absErr) > maxAbsErr) {
            maxAbsErr = static_cast<double>(absErr);
        }
        if (static_cast<double>(relErr) > maxRelErr) {
            maxRelErr = static_cast<double>(relErr);
        }

        /* D-22 有效上界 = max(err.abs, err.rel × |value|) */
        const double boundAbs = (err.abs > (err.rel * std::fabs(value))) ? err.abs
                                                                         : (err.rel * std::fabs(value));
        std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 的误差在有效上界内", g.n);
        c.Check(static_cast<double>(absErr) <= boundAbs, msg);

        /* 界为 0 只允许出现在真精确处 */
        const bool truthExact = (g.den == 1);
        std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 的零误差界只出现在真精确处", g.n);
        c.Check((err.abs == 0.0) == truthExact, msg);
        if (!truthExact) {
            std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 的相对界不超过 4×2^-53", g.n);
            c.Check((err.rel > 0.0) && (err.rel <= 4.0 * 0x1p-53), msg);
        }
    }
    std::printf("  [实测] Bernoulli f64: 最大绝对误差=%.3e 最大相对误差=%.3e 最大 ULP 偏差=%lld @ B_%d\n",
                maxAbsErr, maxRelErr, static_cast<long long>(maxUlp), maxUlpAt);

    /* ── ⑤ 能力边界：查询上界与实际行为严格一致 ───────────────────────────── */
    {
        int32_t maxIndex = -1;
        c.Status(XmNumberTheory_BernoulliMaxIndex(&maxIndex), XM_OK, "Bernoulli: 能力边界查询成功");
        c.Check(maxIndex >= 0, "Bernoulli: 能力边界上界非负");
        /* 上界至少覆盖金标准表的前缀（表内每一项都声明"可精确表示"） */
        c.Check(maxIndex >= (kBernoulliGoldenCount - 1), "Bernoulli: 能力边界上界覆盖金标准表前缀");

        /* 表内每个下标都必须成功 */
        for (int32_t i = 0; i < kBernoulliGoldenCount; ++i) {
            const int32_t n = kBernoulliGolden[i].n;
            XmRational r = nullptr;
            char msg[96];
            std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 在能力边界内可精确表示", n);
            const XmStatus st = XmNumberTheory_BernoulliNum(n, &r);
            c.Status(st, XM_OK, msg);
            if (XM_SUCCEEDED(st)) {
                (void)XmRational_Release(r);
            }
        }

        /* 边界外：两个入口都必须返回 XM_UNSUPPORTED 且不写出参 */
        const int32_t over = maxIndex + 1;
        XmRational r = nullptr;
        char msg[112];
        std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 超出能力边界 ⇒ XM_UNSUPPORTED", over);
        c.Status(XmNumberTheory_BernoulliNum(over, &r), XM_UNSUPPORTED, msg);
        c.Check(r == nullptr, "Bernoulli: 超界时精确入口不写出参");
        double value = kSentinelValue;
        XmErrBound err{7.0, 7.0};
        std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 超出能力边界 ⇒ f64 入口 XM_UNSUPPORTED", over);
        c.Status(XmNumberTheory_BernoulliF64(over, &value, &err), XM_UNSUPPORTED, msg);
        std::snprintf(msg, sizeof msg, "Bernoulli: 超界时 f64 入口不改写 value");
        c.Check(value == kSentinelValue, msg);
        std::snprintf(msg, sizeof msg, "Bernoulli: 超界时 f64 入口不改写 err");
        c.Check((err.abs == 7.0) && (err.rel == 7.0), msg);
    }

    /* ── ⑥ 负路径：坏参数不写出参 ─────────────────────────────────────────── */
    {
        XmRational r = nullptr;
        c.Status(XmNumberTheory_BernoulliNum(-1, &r), XM_BAD_PARAM, "Bernoulli: 负下标 ⇒ 坏参数");
        c.Check(r == nullptr, "Bernoulli: 负下标不写出参");
        c.Status(XmNumberTheory_BernoulliNum(0, nullptr), XM_BAD_PARAM, "Bernoulli: 空出参 ⇒ 坏参数");

        double value = kSentinelValue;
        XmErrBound err{7.0, 7.0};
        c.Status(XmNumberTheory_BernoulliF64(-1, &value, &err), XM_BAD_PARAM, "Bernoulli: f64 负下标 ⇒ 坏参数");
        c.Check(value == kSentinelValue, "Bernoulli: f64 负下标不改写 value");
        c.Check((err.abs == 7.0) && (err.rel == 7.0), "Bernoulli: f64 负下标不改写 err");
        c.Status(XmNumberTheory_BernoulliF64(0, nullptr, &err), XM_BAD_PARAM, "Bernoulli: f64 空 value ⇒ 坏参数");
        c.Status(XmNumberTheory_BernoulliF64(0, &value, nullptr), XM_BAD_PARAM, "Bernoulli: f64 空 err ⇒ 坏参数");
        c.Check(value == kSentinelValue, "Bernoulli: f64 空出参不改写 value");

        c.Status(XmNumberTheory_BernoulliMaxIndex(nullptr), XM_BAD_PARAM, "Bernoulli: 空能力边界出参 ⇒ 坏参数");
    }

    /* ── ⑥' 两个入口的**边界逐点一致**（含连续前缀之外的"空洞"）──────────────
     * `XmNumberTheory_BernoulliMaxIndex` 给的是**连续前缀**上界（本构型 35），
     * 而逐点的可达集**不连续**：`B_36` 装不下（分子超 int64）但 `B_38` 装得下。
     * ⇒ 公共头的承诺是「同一个 n 在两个入口上要么都成功、要么都
     * `XM_UNSUPPORTED`」⇒ 本段逐点核对 n = 0..40（含空洞两侧），把这条承诺
     * 变成**可执行事实**而不是文档措辞。 */
    {
        int32_t reachable = 0;
        char msg[160];
        for (int32_t n = 0; n <= 40; ++n) {
            XmRational r = nullptr;
            const XmStatus sNum = XmNumberTheory_BernoulliNum(n, &r);
            double value = kSentinelValue;
            XmErrBound err{7.0, 7.0};
            const XmStatus sF64 = XmNumberTheory_BernoulliF64(n, &value, &err);
            std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 的两个入口状态逐点一致", n);
            c.Check(sNum == sF64, msg);
            if (sNum == XM_OK) {
                ++reachable;
                std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 可表示时精确入口给出有理数", n);
                c.Check(r != nullptr, msg);
                (void)XmRational_Release(r);
            }
        }
        std::printf("  [实测] Bernoulli: n=0..40 中逐点可达的下标数=%d\n", reachable);
        /* 连续前缀之外存在"空洞"：`B_36` 不可达但 `B_38` 可达（事实登记）*/
        XmRational r36 = nullptr;
        c.Status(XmNumberTheory_BernoulliNum(36, &r36), XM_UNSUPPORTED,
                 "Bernoulli: B_36 超出连续前缀 ⇒ XM_UNSUPPORTED");
        c.Check(r36 == nullptr, "Bernoulli: B_36 超界时不写出参");
        XmRational r38 = nullptr;
        c.Status(XmNumberTheory_BernoulliNum(38, &r38), XM_OK,
                 "Bernoulli: B_38 虽在连续前缀之外但逐点可达");
        if (r38 != nullptr) {
            (void)XmRational_Release(r38);
        }
    }

    /* ── ⑦ 公共编译期常量：与 f64 视图**逐位相同**（D-30 rev2 ①）──────────────
     * `XM_BERNOULLI_EVEN_F64_TABLE` + 8 个 `XmNumberTheory_BernoulliB*` 是消费方
     * 替调本地副本的来源 ⇒ 判据是**逐位相等**（不是"接近"）：每一项必须与
     * `XmNumberTheory_BernoulliF64` 对同一下标的返回值**位模式完全相同** ⇒ 用
     * `std::bit_cast` 比对（不做数值比较 ⇒ "数值相等但位不同"的情形也抓得到）。
     * 另断言：这些数**不得**被当作精确值（f64 入口的误差界非 0 ⇒ 03 篇 §3.1）。
     * ⚠ 本段**按消费方的用法**materialize 整表（宏 ⇒ constexpr 数组）⇒ 顺带
     *   验证「消费方一行拿到零运行期开销的 constexpr 表」这条用法成立。 */
    {
        constexpr double kTable[8] = XM_BERNOULLI_EVEN_F64_TABLE;
        int32_t same = 0;
        char msg[176];
        for (int32_t j = 0; j < 8; ++j) {
            const int32_t n = 2 * (j + 1);
            double value = kSentinelValue;
            XmErrBound err{0.0, 0.0};
            std::snprintf(msg, sizeof msg, "Bernoulli: B_%d 的 f64 入口成功（表逐位比对）", n);
            c.Status(XmNumberTheory_BernoulliF64(n, &value, &err), XM_OK, msg);
            const uint64_t bitsTable = std::bit_cast<uint64_t>(kTable[j]);
            const uint64_t bitsApi = std::bit_cast<uint64_t>(value);
            std::snprintf(msg, sizeof msg, "Bernoulli: 公共表项[%d]（B_%d）与 f64 入口逐位相同", j, n);
            c.Check(bitsTable == bitsApi, msg);
            if (bitsTable == bitsApi) {
                ++same;
            }
            /* 表项不是精确值：f64 入口的误差界非 0（真值非整数 ⇒ 不可判定为精确）*/
            std::snprintf(msg, sizeof msg,
                          "Bernoulli: 公共表项[%d]（B_%d）的误差界非 0（不得当精确值用）", j, n);
            c.Check((err.abs != 0.0) || (err.rel != 0.0), msg);
            /* 表项与**对应下标**的标量常量逐位相同（宏由标量拼成 ⇒ 唯一真值源）*/
            const double scalar = (j == 0)   ? XmNumberTheory_BernoulliB2
                                  : (j == 1) ? XmNumberTheory_BernoulliB4
                                  : (j == 2) ? XmNumberTheory_BernoulliB6
                                  : (j == 3) ? XmNumberTheory_BernoulliB8
                                  : (j == 4) ? XmNumberTheory_BernoulliB10
                                  : (j == 5) ? XmNumberTheory_BernoulliB12
                                  : (j == 6) ? XmNumberTheory_BernoulliB14
                                             : XmNumberTheory_BernoulliB16;
            std::snprintf(msg, sizeof msg, "Bernoulli: 公共表项[%d] 与其标量常量逐位相同", j);
            c.Check(std::bit_cast<uint64_t>(scalar) == bitsTable, msg);
        }
        std::printf("  [实测] Bernoulli 公共 constexpr 表：逐位相同项=%d/8\n", same);
        c.Check(same == 8, "Bernoulli: 公共 constexpr 表 8 项与 f64 视图逐位相同");
    }

    return c.Report("NumberTheoryBernoulli");
}
