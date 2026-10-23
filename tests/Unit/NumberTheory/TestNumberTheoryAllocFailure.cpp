/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumberTheoryAllocFailure.cpp
 *  模块:   tests/Unit/NumberTheory（L1 数论套件） / 分配失败套件
 *  职责:   L1 的「分配失败 ⇒ XM_OOM 且逐字节不写出参」与「还原分配器 ⇒ 行为复原」
 *          断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本套件盯的是 25 篇 §3 的那条契约**：「分配失败必须被处理：`XM_OOM` 是
 *      正常返回码，不是异常（异常已禁）」。处置前 L1 用标准库动态容器
 *      （`std::vector` / `std::string`）⇒ 分配失败走 `operator new` 的失败路径 ⇒
 *      **进程直接终止**（本仓 `-fno-exceptions`）⇒ 与契约直接冲突；处置后 L1 的
 *      动态数据全部经 Core 的分配原语（`XmMem_Alloc` / `XmMem_Realloc`）申请并
 *      **显式判 NULL** ⇒ 失败返回 `XM_OOM`（28 篇 D-45 ③）。
 *
 *      **R2 怎么造出"分配失败"**：库内堆内存一律走 `XmMem_Alloc`（分配器**可注入**）
 *      ⇒ 本套件用 `XmMem_SetAllocator` 注入一个「任何分配都失败」的分配器。⚠ 分配器
 *      是**进程级**写 ⇒ 本套件**不得并行**执行（`xmath_tests` 单进程串行跑套件 ⇒
 *      符合），且**必须还原**（用 RAII 守卫，不用裸 `if`）。策略开关放在**调用方的
 *      栈上**、经 `user` 传给分配器 ⇒ **无文件作用域可变状态**（22 篇 §5）。
 *
 *      **R3 失败不写出参怎么验**：调用前把出参**逐字节**填成哨兵模式（`0xA5` 交替
 *      ⇒ 与"全 0"可区分，能分辨"写了 0"与"根本没写"），调用后 `memcmp` 逐字节比对 ⇒
 *      出参**一个字节都没被改动**（22 篇 §3.1）。
 *
 *      **R4 输入必须在「默认分配器」下建好**：注入失败分配器后，连 L0-Arith 的
 *      `XmBigInt_FromStr` 都会失败 ⇒ 输入句柄必须在注入**之前**建好（与 L9 的
 *      "图在默认分配器下建"同一手法）。
 *
 *      **R5 还原分配器后必须重新成功**：证明失败**确由分配造成**，而不是入口本身
 *      恒返回 `XM_OOM`（那是"永远红"的假绿）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Arith/BigInt.h、XMath/Arith/Rational.h、
 *           XMath/Core/Mem.h、XMath/Core/Precision.h、XMath/Core/Status.h、
 *           XMath/NumberTheory/Bernoulli.h、XMath/NumberTheory/Factor.h、
 *           XMath/NumberTheory/Prime.h
 *  导出:   XmTest_NumberTheoryAllocFailure_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）；**不得并行**（`XmMem_SetAllocator` 是进程级写）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（分配失败路径 + 还原复原的在册断言）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Rational.h"
#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Bernoulli.h"
#include "XMath/NumberTheory/Factor.h"
#include "XMath/NumberTheory/Prime.h"

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>

/* 链接规格：**纯 C++ 链接**（**不带** `extern "C"`）—— 与本目录的另外四个 L1 套件
   （Contract / Bernoulli / Primality / Factor）**完全一致**：C 链接是**整层约定**
   （Optim 层、Autodiff 层整层带 `extern "C"`；L1 层整层不带）⇒ 层内不得混用。
   ⇒ 中心登记表（tests/Unit/Main.cpp）里本套件的前置声明必须同规格，否则链接期
   符号不匹配（表现为 undefined reference）。 */
int XmTest_NumberTheoryAllocFailure_Run(void);

namespace {

/* ── 分配器注入 ─────────────────────────────────────────────────────────────
 * 策略开关放在**调用方的栈上**、经 `user` 传给分配器 ⇒ 无文件作用域可变状态（22 篇 §5）。
 */

/// 注入分配器的行为策略
struct AllocPolicy {
    bool   failAll;   ///< true = 任何分配都失败
    size_t failAbove; ///< > 此字节数的分配失败（`failAll` 为 false 时生效）
};

/// 注入的分配器：释放路径（size == 0）**照常放行**，否则按策略放行 / 失败
/// @note 释放必须放行：否则失败路径上"释放已分配的块"会变成泄漏（ASan 当场判红）。
/// @note 重分配（ptr != NULL 且 size > 0）走 `std::realloc`：失败时**原块保持有效**
///       （这正是 `XmMem_Realloc` 的契约）。
void* TestAlloc(void* ptr, size_t size, void* user)
{
    const AllocPolicy* pol = static_cast<const AllocPolicy*>(user);
    if (size == 0u) {
        std::free(ptr); /* 释放路径照常放行（默认分配器也是 malloc 家族） */
        return nullptr;
    }
    if ((pol != nullptr) && (pol->failAll || (size > pol->failAbove))) {
        return nullptr; /* 分配失败 ⇒ XmMem_Alloc / XmMem_Realloc 返回 XM_OOM */
    }
    if (ptr != nullptr) {
        return std::realloc(ptr, size);
    }
    return std::malloc(size);
}

/// 分配器守卫：RAII ⇒ 离开作用域必还原（`XmMem_SetAllocator` 是进程级写）
class AllocGuard {
public:
    explicit AllocGuard(AllocPolicy& policy) : policy_(&policy)
    {
        XmMem_SetAllocator(&TestAlloc, policy_);
    }
    ~AllocGuard()
    {
        XmMem_SetAllocator(nullptr, nullptr); /* 还原默认分配器（并清掉 user 上下文） */
    }
    AllocGuard(const AllocGuard&) = delete;
    AllocGuard& operator=(const AllocGuard&) = delete;

private:
    AllocPolicy* policy_;
};

/* ── 哨兵与逐字节比对 ───────────────────────────────────────────────────── */

/// 出参的哨兵字节模式：`0xA5` 交替 ⇒ 与"全 0"可区分（能分辨"写了 0"与"根本没写"）
const unsigned char kSentinelByte = 0xA5u;

/// 把一块内存**逐字节**填成哨兵模式
void FillSentinel(void* dst, size_t bytes)
{
    std::memset(dst, static_cast<int>(kSentinelByte), bytes);
}

/// 两块内存是否逐字节相同
bool SameBytes(const void* a, const void* b, size_t bytes)
{
    return std::memcmp(a, b, bytes) == 0;
}

/// 断言：返回码是 `XM_OOM`，且出参**逐字节**未被改动
/// @param[in,out] c      用例台账
/// @param[in]     st     被测入口的返回码
/// @param[in]     snap   调用前的出参快照
/// @param[in]     now    调用后的出参
/// @param[in]     bytes  出参字节数
/// @param[in]     what   失败文本（描述被测入口）
void ExpectOomUntouched(xmt::Case& c, XmStatus st, const void* snap, const void* now, size_t bytes,
                        const char* what)
{
    c.Status(st, XM_OOM, what);
    c.Check(SameBytes(snap, now, bytes), "XM_OOM 时出参逐字节未被改动（一个字节都没写）");
}

} /* namespace */

int XmTest_NumberTheoryAllocFailure_Run(void)
{
    xmt::Case c;

    /* ── 0. 输入准备（**默认分配器**下建 ⇒ 注入失败分配器后输入仍可用） ───── */
    XmBigInt prime = nullptr;
    c.Status(XmBigInt_FromStr("104729", 10, &prime), XM_OK, "准备输入：素数 104729");
    XmBigInt composite = nullptr;
    c.Status(XmBigInt_Mul(prime, prime, &composite), XM_OK, "准备输入：合数 104729^2");

    /* ── 1. 注入「任何分配都失败」的分配器 ⇒ 五个公共入口 ⇒ XM_OOM ────────── */
    {
        AllocPolicy policy{true, static_cast<size_t>(-1)};
        AllocGuard guard(policy);

        /* 1.1 素性判定 */
        {
            int32_t is_prime = 0;
            XmCert cert = XM_CERT_EXACT;
            FillSentinel(&is_prime, sizeof is_prime);
            FillSentinel(&cert, sizeof cert);
            unsigned char snap_p[sizeof(int32_t)];
            unsigned char snap_c[sizeof(XmCert)];
            std::memcpy(snap_p, &is_prime, sizeof snap_p);
            std::memcpy(snap_c, &cert, sizeof snap_c);
            const XmStatus st = XmNumberTheory_IsPrime(prime, &is_prime, &cert);
            ExpectOomUntouched(c, st, snap_p, &is_prime, sizeof snap_p,
                               "分配失败 ⇒ XmNumberTheory_IsPrime 返回 XM_OOM");
            c.Check(SameBytes(snap_c, &cert, sizeof snap_c), "XM_OOM 时 cert 逐字节未被改动");
        }

        /* 1.2 整数分解 */
        {
            XmBigInt factors[4];
            FillSentinel(factors, sizeof factors);
            int32_t count = 0;
            XmCert cert = XM_CERT_EXACT;
            FillSentinel(&count, sizeof count);
            FillSentinel(&cert, sizeof cert);
            unsigned char snap_f[sizeof factors];
            unsigned char snap_n[sizeof(int32_t)];
            unsigned char snap_c[sizeof(XmCert)];
            std::memcpy(snap_f, factors, sizeof snap_f);
            std::memcpy(snap_n, &count, sizeof snap_n);
            std::memcpy(snap_c, &cert, sizeof snap_c);
            const XmStatus st = XmNumberTheory_Factor(composite, factors, 4, &count, &cert);
            ExpectOomUntouched(c, st, snap_f, factors, sizeof snap_f,
                               "分配失败 ⇒ XmNumberTheory_Factor 返回 XM_OOM");
            c.Check(SameBytes(snap_n, &count, sizeof snap_n), "XM_OOM 时 count 逐字节未被改动");
            c.Check(SameBytes(snap_c, &cert, sizeof snap_c), "XM_OOM 时 cert 逐字节未被改动");
        }

        /* 1.3 Bernoulli 精确有理 */
        {
            XmRational r = nullptr;
            FillSentinel(&r, sizeof r);
            unsigned char snap_r[sizeof(XmRational)];
            std::memcpy(snap_r, &r, sizeof snap_r);
            const XmStatus st = XmNumberTheory_BernoulliNum(4, &r);
            ExpectOomUntouched(c, st, snap_r, &r, sizeof snap_r,
                               "分配失败 ⇒ XmNumberTheory_BernoulliNum 返回 XM_OOM");
        }

        /* 1.4 Bernoulli 的 f64 视图 */
        {
            double value = 0.0;
            XmErrBound err{};
            FillSentinel(&value, sizeof value);
            FillSentinel(&err, sizeof err);
            unsigned char snap_v[sizeof(double)];
            unsigned char snap_e[sizeof(XmErrBound)];
            std::memcpy(snap_v, &value, sizeof snap_v);
            std::memcpy(snap_e, &err, sizeof snap_e);
            const XmStatus st = XmNumberTheory_BernoulliF64(4, &value, &err);
            ExpectOomUntouched(c, st, snap_v, &value, sizeof snap_v,
                               "分配失败 ⇒ XmNumberTheory_BernoulliF64 返回 XM_OOM");
            c.Check(SameBytes(snap_e, &err, sizeof snap_e), "XM_OOM 时 XmErrBound 逐字节未被改动");
        }

        /* 1.5 能力边界查询 */
        {
            int32_t max_index = 0;
            FillSentinel(&max_index, sizeof max_index);
            unsigned char snap_m[sizeof(int32_t)];
            std::memcpy(snap_m, &max_index, sizeof snap_m);
            const XmStatus st = XmNumberTheory_BernoulliMaxIndex(&max_index);
            ExpectOomUntouched(c, st, snap_m, &max_index, sizeof snap_m,
                               "分配失败 ⇒ XmNumberTheory_BernoulliMaxIndex 返回 XM_OOM");
        }
    }

    /* ── 2. 还原分配器 ⇒ 同一调用重新成功 ⇒ 证明失败**确由分配造成** ──────── */
    {
        int32_t is_prime = 0;
        XmCert cert = XM_CERT_EXACT;
        c.Status(XmNumberTheory_IsPrime(prime, &is_prime, &cert), XM_OK,
                 "还原分配器后 XmNumberTheory_IsPrime 重新返回 XM_OK");
        c.Check(is_prime == 1, "104729 是素数（结论复原）");
        c.Check(cert == XM_CERT_EXACT, "确定性区间 ⇒ 证书复原为 XM_CERT_EXACT");
    }
    {
        int32_t count = 0;
        XmCert cert = XM_CERT_EXACT;
        XmBigInt factors[4] = {nullptr, nullptr, nullptr, nullptr};
        c.Status(XmNumberTheory_Factor(composite, factors, 4, &count, &cert), XM_OK,
                 "还原分配器后 XmNumberTheory_Factor 重新返回 XM_OK");
        c.Check(count == 2, "104729^2 的分解含 2 个因子（含重数）");
        c.Check(cert == XM_CERT_EXACT, "分解证书复原为 XM_CERT_EXACT");
        for (int32_t i = 0; i < count; ++i) {
            (void)XmBigInt_Release(factors[i]);
        }
    }
    {
        XmRational r = nullptr;
        c.Status(XmNumberTheory_BernoulliNum(4, &r), XM_OK,
                 "还原分配器后 XmNumberTheory_BernoulliNum 重新返回 XM_OK");
        XmBigInt num = nullptr;
        XmBigInt den = nullptr;
        int64_t num64 = 0;
        int64_t den64 = 0;
        const bool ok = (XmRational_NumDen(r, &num, &den) == XM_OK) &&
                        (XmBigInt_ToI64(num, &num64) == XM_OK) &&
                        (XmBigInt_ToI64(den, &den64) == XM_OK);
        c.Check(ok, "B_4 的分子分母可取出");
        c.Check(num64 == -1, "B_4 的分子 = -1");
        c.Check(den64 == 30, "B_4 的分母 = 30");
        (void)XmBigInt_Release(num);
        (void)XmBigInt_Release(den);
        (void)XmRational_Release(r);
    }
    {
        double value = 0.0;
        XmErrBound err{};
        c.Status(XmNumberTheory_BernoulliF64(4, &value, &err), XM_OK,
                 "还原分配器后 XmNumberTheory_BernoulliF64 重新返回 XM_OK");
        c.Ulp("B_4 的 f64 视图 = -1/30（逐位）", value, -1.0 / 30.0, 0.0);
        c.Check(err.abs >= 0.0, "误差界的绝对分量非负");
        c.Check(err.rel >= 0.0, "误差界的相对分量非负");
    }
    {
        int32_t max_index = 0;
        c.Status(XmNumberTheory_BernoulliMaxIndex(&max_index), XM_OK,
                 "还原分配器后 XmNumberTheory_BernoulliMaxIndex 重新返回 XM_OK");
        c.Check(max_index == 35, "连续前缀上界复原为 35");
    }

    (void)XmBigInt_Release(prime);
    (void)XmBigInt_Release(composite);

    return c.Report("NumberTheoryAllocFailure");
}
