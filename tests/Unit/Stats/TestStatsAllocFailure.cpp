/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestStatsAllocFailure.cpp
 *  模块:   tests/Unit/Stats（L8 随机数与统计） / 分配失败套件
 *  职责:   L8 的「分配失败 ⇒ XM_OOM 且不写出参」断言（排序副本的分配路径）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本套件盯的是 25 篇 §3 的那条契约**：「分配失败必须被处理：`XM_OOM` 是
 *      正常返回码，不是异常（异常已禁）」。rev2 之前 L8 的分位数与单样本 KS 用标准
 *      库动态容器（`std::vector`）⇒ 分配失败走 `std::terminate`（**进程终止**）⇒
 *      与契约直接冲突；rev2 起两者的**排序副本**改经 Core 的分配原语
 *      （`XmMem_Alloc`）申请并**显式判 NULL** ⇒ 失败返回 `XM_OOM`（12 篇 §7.11）。
 *
 *      **R2 怎么造出"分配失败"**：库内堆内存一律走 `XmMem_Alloc`（分配器**可注入**）
 *      ⇒ 本套件用 `XmMem_SetAllocator` 注入一个按策略失败的分配器。⚠ **分配器是
 *      进程级写** ⇒ 本套件**不得并行**执行（`xmath_tests` 单进程串行跑套件 ⇒ 符合），
 *      且**必须还原**（用 RAII 守卫的析构 ⇒ 断言失败时也不会把失败分配器留在全局）。
 *      策略开关与**申请计数**放在**调用方的栈上**、经 `user` 传给分配器 ⇒ **无文件
 *      作用域可变状态**（22 篇 §5）。
 *
 *      **R3 失败不写出参怎么验**：调用前把出参**逐字节**填成哨兵模式（`0xA5` 交替
 *      ⇒ 与"全 0"可区分，能分辨"写了 0"与"根本没写"），调用后 `memcmp` **逐字节**比对
 *      ⇒ 出参**一个字节都没被改动**（22 篇 §3.1）。
 *
 *      **R4 失败确由分配造成**（两道证据）：① 注入失败分配器时**申请计数 > 0** ⇒
 *      分配点真的被走到（不是别的分支提前返回）；② 还原分配器后同一调用重新 `XM_OK`
 *      且读数与基线**逐位相同** ⇒ 失败的那一下确实是分配。
 *
 *      **R5 "没加 `@retval XM_OOM` 的入口"也要钉住**：本层其余导出入口**不分配**
 *      ⇒ 在**失败分配器**下它们仍返回 `XM_OK`、读数与基线逐位相同、且**申请计数
 *      不增加** ⇒ 这条同时证明公共头的 `@retval` 码集与实现**一致**（23 篇 §3 五件套
 *      第 3 件）。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、XMath/Core/Mem.h、XMath/Core/Precision.h、
 *          XMath/Core/Status.h、XMath/Stats/Descriptive.h、XMath/Stats/Test.h
 *  导出:   XmTest_StatsAllocFailure_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）；**不得并行**（`XmMem_SetAllocator` 是进程级写）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev2  **补"多项分布工作区分配失败"的断言**（22 篇 §3.1；26 篇
 *                        A-171 的 **P2** 整改给 `XmStats_Multinomial` 引入了层内临时
 *                        工作区 ⇒ **新增一条可达失败码** `XM_OOM` ⇒ 公共头的
 *                        `@retval XM_OOM` 必须有在册断言支撑）⇒ 断言：失败分配器
 *                        下该入口返回 `XM_OOM`、确实申请过分配、且计数与误差界出参
 *                        **逐字节**未被改动。
 *      2026-10-23  rev1  初版（W23-L8：L8 动态内存与分配失败的处置，28 篇 D-45）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Stats/Descriptive.h"
#include "XMath/Stats/Distribution.h"
#include "XMath/Stats/Generator.h"
#include "XMath/Stats/Test.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>

extern "C" int XmTest_StatsAllocFailure_Run(void);

namespace {

/* ── 分配器注入 ─────────────────────────────────────────────────────────────
 * 策略开关与申请计数放在**调用方的栈上**、经 `user` 传给分配器 ⇒ 无文件作用域可变
 * 状态（22 篇 §5）。
 */

/// 注入分配器的行为策略
struct AllocPolicy {
    bool   failAll;    ///< true = 任何分配都失败
    size_t failAbove;  ///< > 此字节数的分配失败（`failAll` 为 false 时生效）
    size_t attempts;   ///< **申请计数**（size > 0 的申请次数；由分配器累加）
};

/// 注入的分配器：释放路径（size == 0）**照常放行**，否则按策略放行 / 失败
/// @note 释放必须放行：否则失败路径上"释放已分配的块"会变成泄漏（ASan 当场判红）。
/// @note 重分配（ptr != NULL 且 size > 0）走 `std::realloc`：失败时**原块保持有效**
///       （这正是 `XmMem_Realloc` 的契约）。
void* TestAlloc(void* ptr, size_t size, void* user)
{
    AllocPolicy* pol = static_cast<AllocPolicy*>(user);
    if (size == 0u) {
        std::free(ptr); /* 释放路径照常放行（默认分配器也是 malloc 家族） */
        return nullptr;
    }
    if (pol != nullptr) {
        ++pol->attempts;  /* 计数在**放行 / 拒绝之前**⇒ 失败路径也被计入 */
        if (pol->failAll || (size > pol->failAbove)) {
            return nullptr; /* 分配失败 ⇒ XmMem_Alloc 返回 XM_OOM */
        }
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

/// 建一个已播种的分布层发生器（**默认分配器**下建好；本入口本身不分配）
/// @note 多项分布的失败路径要用它 ⇒ 必须在**失败分配器生效之前**建好
bool MakeGenerator(XmStatsGenerator* g)
{
    const uint64_t entropy[1] = {UINT64_C(0x2468ACE013579BDF)};
    g->structSize = static_cast<uint32_t>(sizeof(XmStatsGenerator));
    for (int i = 0; i < 3; ++i) {
        g->reserved[i] = 0U;
    }
    g->bitgen.structSize = static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
    g->bitgen.kind = 0U;
    for (int i = 0; i < 7; ++i) {
        g->bitgen.reserved[i] = 0U;
    }
    for (int i = 0; i < 8; ++i) {
        g->bitgen.state[i] = 0ULL;
    }
    for (int i = 0; i < 4; ++i) {
        g->bitgen.aux[i] = 0ULL;
    }
    return XmStats_GeneratorCreate(g, XM_BITGEN_PCG64DXSM, entropy, 1U) == XM_OK;
}

/* ── 输入准备 ───────────────────────────────────────────────────────────── */

/// 样本数据（20 个互异值 ⇒ 零方差不成立；KS 的 n = 20 ⇒ 不触发 `INCONCLUSIVE`）
const double kSample[20] = {
    -2.5, -2.0, -1.8, -1.2, -0.9, -0.5, -0.1, 0.0, 0.2, 0.4,
    0.6,  0.8, 1.0,  1.1,  1.3,  1.6,  1.9, 2.1, 2.4, 2.8};

/// 第二个样本（协方差的对照；与 kSample 等长）
const double kSample2[20] = {
    1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0,
    11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0, 19.0, 20.0};

/// 卡方检验的输入（3 个箱；期望频数均 >= 5 ⇒ 有效箱数 = 3 ⇒ dof = 2）
const int64_t kObserved[3] = {10, 12, 8};
const double kExpected[3] = {10.0, 10.0, 10.0};

/// 准备 `XmStatsSampleView`（全字段都是**入参**）
void PrepareSampleView(XmStatsSampleView* view, const double* values, int64_t count)
{
    view->structSize = static_cast<uint32_t>(sizeof(XmStatsSampleView));
    view->count = count;
    view->values = values;
    for (int i = 0; i < 8; ++i) {
        view->reserved[i] = 0U;
    }
}

/// 准备 `XmStatsKsSpec`（全字段都是**入参**）
void PrepareKsSpec(XmStatsKsSpec* spec, const double* values, int64_t count, XmStatsRefDist dist,
                    double alpha)
{
    spec->structSize = static_cast<uint32_t>(sizeof(XmStatsKsSpec));
    spec->count = count;
    spec->values = values;
    spec->refDist = dist;
    spec->alpha = alpha;
    for (int i = 0; i < 8; ++i) {
        spec->reserved[i] = 0U;
    }
}

/// 准备 `XmStatsChiSquareSpec`（全字段都是**入参**）
void PrepareChiSpec(XmStatsChiSquareSpec* spec, int64_t binCount, const int64_t* observed,
                     const double* expected, int64_t fittedParams, double alpha)
{
    spec->structSize = static_cast<uint32_t>(sizeof(XmStatsChiSquareSpec));
    spec->binCount = binCount;
    spec->observed = observed;
    spec->expected = expected;
    spec->fittedParams = fittedParams;
    spec->alpha = alpha;
    for (int i = 0; i < 8; ++i) {
        spec->reserved[i] = 0U;
    }
}

/* ── 基线读数（默认分配器下算出；供"还原后逐位比对"用） ─────────────────── */
/// 各入口的基线读数
struct Baseline {
    double qValue;        ///< 分位数
    double qAbs;          ///< 分位数的误差界绝对分量
    double qRel;          ///< 分位数的误差界相对分量
    double ksStatistic;   ///< KS 统计量
    double ksPValue;      ///< KS 的 p 值
    int64_t ksDof;        ///< KS 的自由度
    uint8_t ksRejected;   ///< KS 的决策标志
    double descMean;      ///< 汇总的均值
    double covValue;      ///< 协方差
    double chiStatistic;  ///< 卡方统计量
    double chiPValue;     ///< 卡方的 p 值
    int64_t chiDof;       ///< 卡方的自由度
};

/// 用**默认分配器**算出全部基线读数
/// @param[out] b 基线读数
/// @return 全部入口都成功 ⇒ true
bool ComputeBaseline(Baseline* b)
{
    XmStatsSampleView view{};
    PrepareSampleView(&view, kSample, 20);
    double q = 0.0;
    XmErrBound qErr = XmErrBound_Abs(0.0);
    if (XmStats_Quantile(&view, 0.5, &q, &qErr) != XM_OK) {
        return false;
    }
    b->qValue = q;
    b->qAbs = qErr.abs;
    b->qRel = qErr.rel;

    XmStatsKsSpec ks{};
    PrepareKsSpec(&ks, kSample, 20, XM_REFDIST_NORMAL, 0.05);
    XmStatsTestResult ksOut{};
    ksOut.structSize = static_cast<uint32_t>(sizeof(XmStatsTestResult));
    XmErrBound ksErr = XmErrBound_Abs(0.0);
    XmCert ksCert = XM_CERT_UNVERIFIED;
    if (XmStats_KsOneSample(&ks, &ksOut, &ksErr, &ksCert) != XM_OK) {
        return false;
    }
    b->ksStatistic = ksOut.statistic;
    b->ksPValue = ksOut.pValue;
    b->ksDof = ksOut.dof;
    b->ksRejected = ksOut.rejected;

    XmStatsSummary sum{};
    sum.structSize = static_cast<uint32_t>(sizeof(XmStatsSummary));
    XmErrBound sumErr = XmErrBound_Abs(0.0);
    if (XmStats_Describe(&view, &sum, &sumErr) != XM_OK) {
        return false;
    }
    b->descMean = sum.mean;

    XmStatsSampleView view2{};
    PrepareSampleView(&view2, kSample2, 20);
    double cov = 0.0;
    XmErrBound covErr = XmErrBound_Abs(0.0);
    if (XmStats_Covariance(&view, &view2, &cov, &covErr) != XM_OK) {
        return false;
    }
    b->covValue = cov;

    XmStatsChiSquareSpec chi{};
    PrepareChiSpec(&chi, 3, kObserved, kExpected, 0, 0.05);
    XmStatsTestResult chiOut{};
    chiOut.structSize = static_cast<uint32_t>(sizeof(XmStatsTestResult));
    XmErrBound chiErr = XmErrBound_Abs(0.0);
    XmCert chiCert = XM_CERT_UNVERIFIED;
    if (XmStats_ChiSquareGof(&chi, &chiOut, &chiErr, &chiCert) != XM_OK) {
        return false;
    }
    b->chiStatistic = chiOut.statistic;
    b->chiPValue = chiOut.pValue;
    b->chiDof = chiOut.dof;
    return true;
}

} /* namespace */

extern "C" int XmTest_StatsAllocFailure_Run(void)
{
    xmt::Case c;

    XmStatsSampleView view{};
    PrepareSampleView(&view, kSample, 20);
    XmStatsKsSpec ks{};
    PrepareKsSpec(&ks, kSample, 20, XM_REFDIST_NORMAL, 0.05);
    XmStatsChiSquareSpec chi{};
    PrepareChiSpec(&chi, 3, kObserved, kExpected, 0, 0.05);

    /* 发生器（**默认分配器**下建好；多项分布的失败路径要用它 ⇒ 必须在
     *   失败分配器生效**之前**建好 —— 本入口本身不分配） */
    XmStatsGenerator gen{};
    c.Check(MakeGenerator(&gen), "基线：建立发生器（默认分配器下）");

    /* ── 1. 基线（**默认分配器**） ───────────────────────────────────────── */
    Baseline base;
    c.Check(ComputeBaseline(&base), "基线：全部入口在默认分配器下成功");
    {
        /* 基线本身必须是确定性的（否则"还原后逐位相同"这条断言无意义） */
        double q1 = 0.0;
        double q2 = 0.0;
        XmErrBound e1 = XmErrBound_Abs(0.0);
        XmErrBound e2 = XmErrBound_Abs(0.0);
        c.Status(XmStats_Quantile(&view, 0.5, &q1, &e1), XM_OK, "基线：分位数第一次调用成功");
        c.Status(XmStats_Quantile(&view, 0.5, &q2, &e2), XM_OK, "基线：分位数第二次调用成功");
        c.Ulp("基线：分位数两次调用逐位相同", q1, q2, 0.0);

        XmStatsTestResult r1{};
        XmStatsTestResult r2{};
        r1.structSize = static_cast<uint32_t>(sizeof(XmStatsTestResult));
        r2.structSize = static_cast<uint32_t>(sizeof(XmStatsTestResult));
        XmErrBound b1 = XmErrBound_Abs(0.0);
        XmErrBound b2 = XmErrBound_Abs(0.0);
        XmCert ct1 = XM_CERT_UNVERIFIED;
        XmCert ct2 = XM_CERT_UNVERIFIED;
        c.Status(XmStats_KsOneSample(&ks, &r1, &b1, &ct1), XM_OK, "基线：KS 第一次调用成功");
        c.Status(XmStats_KsOneSample(&ks, &r2, &b2, &ct2), XM_OK, "基线：KS 第二次调用成功");
        c.Ulp("基线：KS 统计量两次调用逐位相同", r1.statistic, r2.statistic, 0.0);
    }

    /* ── 2. 注入"任何分配都失败"的分配器 ⇒ 两个排序入口 ⇒ XM_OOM ───────── */
    {
        AllocPolicy policy{true, static_cast<size_t>(-1), 0U};
        AllocGuard guard(policy);

        /* 2.1 分位数 */
        {
            const size_t attemptsBefore = policy.attempts;
            double out = 0.0;
            FillSentinel(&out, sizeof out);
            unsigned char outSnap[sizeof out];
            std::memcpy(outSnap, &out, sizeof outSnap);
            XmErrBound err;
            FillSentinel(&err, sizeof err);
            unsigned char errSnap[sizeof err];
            std::memcpy(errSnap, &err, sizeof errSnap);
            unsigned char sampleSnap[sizeof kSample];
            std::memcpy(sampleSnap, kSample, sizeof sampleSnap);

            const XmStatus st = XmStats_Quantile(&view, 0.5, &out, &err);

            c.Status(st, XM_OOM, "分配失败 ⇒ XmStats_Quantile 返回 XM_OOM");
            c.Check(policy.attempts > attemptsBefore, "分配失败 ⇒ 分位数确实申请过分配");
            c.Check(SameBytes(outSnap, &out, sizeof outSnap),
                    "XM_OOM 时分位数的出参逐字节未被改动");
            c.Check(SameBytes(errSnap, &err, sizeof errSnap),
                    "XM_OOM 时分位数的误差界逐字节未被改动");
            c.Check(SameBytes(sampleSnap, kSample, sizeof sampleSnap),
                    "XM_OOM 时调用方的样本数组逐字节未被改动");
        }

        /* 2.2 单样本 KS */
        {
            const size_t attemptsBefore = policy.attempts;
            XmStatsTestResult out{};
            FillSentinel(&out, sizeof out);
            out.structSize = static_cast<uint32_t>(sizeof(XmStatsTestResult));
            unsigned char outSnap[sizeof out];
            std::memcpy(outSnap, &out, sizeof outSnap);
            XmErrBound err;
            FillSentinel(&err, sizeof err);
            unsigned char errSnap[sizeof err];
            std::memcpy(errSnap, &err, sizeof errSnap);
            XmCert cert = XM_CERT_UNVERIFIED;
            FillSentinel(&cert, sizeof cert);
            unsigned char certSnap[sizeof cert];
            std::memcpy(certSnap, &cert, sizeof certSnap);
            unsigned char sampleSnap[sizeof kSample];
            std::memcpy(sampleSnap, kSample, sizeof sampleSnap);

            const XmStatus st = XmStats_KsOneSample(&ks, &out, &err, &cert);

            c.Status(st, XM_OOM, "分配失败 ⇒ XmStats_KsOneSample 返回 XM_OOM");
            c.Check(policy.attempts > attemptsBefore, "分配失败 ⇒ KS 确实申请过分配");
            c.Check(SameBytes(outSnap, &out, sizeof outSnap),
                    "XM_OOM 时 KS 的结果结构逐字节未被改动");
            c.Check(SameBytes(errSnap, &err, sizeof errSnap),
                    "XM_OOM 时 KS 的误差界逐字节未被改动");
            c.Check(SameBytes(certSnap, &cert, sizeof certSnap),
                    "XM_OOM 时 KS 的可判定性逐字节未被改动");
            c.Check(SameBytes(sampleSnap, kSample, sizeof sampleSnap),
                    "XM_OOM 时调用方的样本数组逐字节未被改动");
        }

        /* 2.3 两个入口**各恰好一次**分配申请 ⇒ 本层无第二个隐藏分配点 */
        c.Check(policy.attempts == 2U, "两个排序入口合计恰好 2 次分配申请（无隐藏分配点）");

        /* 2.4 未加 `@retval XM_OOM` 的入口在失败分配器下**仍成功** */
        {
            XmStatsSummary sum{};
            sum.structSize = static_cast<uint32_t>(sizeof(XmStatsSummary));
            XmErrBound sumErr = XmErrBound_Abs(0.0);
            c.Status(XmStats_Describe(&view, &sum, &sumErr), XM_OK,
                     "分配失败 ⇒ XmStats_Describe 仍返回 XM_OK（本入口不分配）");
            c.Ulp("分配失败 ⇒ Describe 的均值与基线逐位相同", sum.mean, base.descMean, 0.0);

            XmStatsSampleView view2{};
            PrepareSampleView(&view2, kSample2, 20);
            double cov = 0.0;
            XmErrBound covErr = XmErrBound_Abs(0.0);
            c.Status(XmStats_Covariance(&view, &view2, &cov, &covErr), XM_OK,
                     "分配失败 ⇒ XmStats_Covariance 仍返回 XM_OK（本入口不分配）");
            c.Ulp("分配失败 ⇒ 协方差与基线逐位相同", cov, base.covValue, 0.0);

            XmStatsTestResult chiOut{};
            chiOut.structSize = static_cast<uint32_t>(sizeof(XmStatsTestResult));
            XmErrBound chiErr = XmErrBound_Abs(0.0);
            XmCert chiCert = XM_CERT_UNVERIFIED;
            c.Status(XmStats_ChiSquareGof(&chi, &chiOut, &chiErr, &chiCert), XM_OK,
                     "分配失败 ⇒ XmStats_ChiSquareGof 仍返回 XM_OK（本入口不分配）");
            c.Ulp("分配失败 ⇒ 卡方统计量与基线逐位相同", chiOut.statistic, base.chiStatistic, 0.0);

            c.Check(policy.attempts == 2U, "上述三个入口**零堆分配**（申请计数不变）");
        }

        /* 2.5 内容守卫与分配的次序（诚实登记的取舍） */
        {
            /* 排序副本的申请发生在**内容守卫之前**（与 rev1 的 `reserve` 同序）
             * ⇒ 分配失败时坏样本报 XM_OOM；还原分配器后内容守卫照旧生效。 */
            double bad[3] = {1.0, 2.0, 3.0};
            bad[1] = std::nan("");  /* NaN 样本 */
            XmStatsSampleView badView{};
            PrepareSampleView(&badView, bad, 3);
            double out = 0.0;
            XmErrBound err = XmErrBound_Abs(0.0);
            c.Status(XmStats_Quantile(&badView, 0.5, &out, &err), XM_OOM,
                     "分配失败 + NaN 样本 ⇒ 先报 XM_OOM（分配在内容守卫之前）");
        }

        /* 2.6 多项分布：内部工作区分配失败 ⇒ XM_OOM 且**不写任何出参**
         *   （22 篇 §3.1；26 篇 A-171 的 **P2** 整改引入了这层临时缓冲 ⇒
         *   它带来一条**新的**可达失败码 ⇒ 必须有在册断言钉住它，
         *   否则公共头的 `@retval XM_OOM` 是**没有测试支撑**的承诺） */
        {
            const size_t attemptsBefore = policy.attempts;
            const double pvals[3] = {0.2, 0.3, 0.5};
            int64_t counts[3];
            FillSentinel(counts, sizeof counts);
            unsigned char countsSnap[sizeof counts];
            std::memcpy(countsSnap, counts, sizeof countsSnap);
            XmErrBound err;
            FillSentinel(&err, sizeof err);
            unsigned char errSnap[sizeof err];
            std::memcpy(errSnap, &err, sizeof errSnap);

            const XmStatus st = XmStats_Multinomial(&gen, 10, pvals, 3, counts, &err);

            c.Status(st, XM_OOM, "分配失败 ⇒ XmStats_Multinomial 返回 XM_OOM");
            c.Check(policy.attempts > attemptsBefore, "分配失败 ⇒ 多项分布确实申请过分配");
            c.Check(SameBytes(countsSnap, counts, sizeof countsSnap),
                    "XM_OOM 时多项分布的计数出参逐字节未被改动");
            c.Check(SameBytes(errSnap, &err, sizeof errSnap),
                    "XM_OOM 时多项分布的误差界逐字节未被改动");
        }
    }

    /* ── 3. 还原分配器 ⇒ 行为复原（证明失败**确由分配造成**） ───────────── */
    {
        double out = 0.0;
        XmErrBound err = XmErrBound_Abs(0.0);
        c.Status(XmStats_Quantile(&view, 0.5, &out, &err), XM_OK,
                 "还原分配器后 XmStats_Quantile 重新返回 XM_OK");
        c.Ulp("还原分配器后分位数与基线逐位相同", out, base.qValue, 0.0);
        c.Ulp("还原分配器后分位数的误差界绝对分量与基线逐位相同", err.abs, base.qAbs, 0.0);
        c.Ulp("还原分配器后分位数的误差界相对分量与基线逐位相同", err.rel, base.qRel, 0.0);

        XmStatsTestResult res{};
        res.structSize = static_cast<uint32_t>(sizeof(XmStatsTestResult));
        XmErrBound ksErr = XmErrBound_Abs(0.0);
        XmCert cert = XM_CERT_UNVERIFIED;
        c.Status(XmStats_KsOneSample(&ks, &res, &ksErr, &cert), XM_OK,
                 "还原分配器后 XmStats_KsOneSample 重新返回 XM_OK");
        c.Ulp("还原分配器后 KS 统计量与基线逐位相同", res.statistic, base.ksStatistic, 0.0);
        c.Ulp("还原分配器后 KS 的 p 值与基线逐位相同", res.pValue, base.ksPValue, 0.0);
        c.Check(res.dof == base.ksDof, "还原分配器后 KS 的自由度与基线相同");
        c.Check(res.rejected == base.ksRejected, "还原分配器后 KS 的决策标志与基线相同");

        /* 内容守卫在还原后照旧生效（NaN 样本 ⇒ XM_BAD_PARAM） */
        double bad[3] = {1.0, 2.0, 3.0};
        bad[1] = std::nan("");
        XmStatsSampleView badView{};
        PrepareSampleView(&badView, bad, 3);
        double badOut = 0.0;
        XmErrBound badErr = XmErrBound_Abs(0.0);
        c.Status(XmStats_Quantile(&badView, 0.5, &badOut, &badErr), XM_BAD_PARAM,
                 "还原分配器后 NaN 样本仍报 XM_BAD_PARAM（内容守卫照旧生效）");
    }

    return c.Report("StatsAllocFailure");
}
