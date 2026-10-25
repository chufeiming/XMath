/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestGpu.cpp
 *  模块:   tests/Unit/Gpu（横切-G GPU 加速） / contract（契约与诚实性套件）
 *  职责:   能力探测、归约正确性、透明回退标注、oracle 反查、负路径与确定性的断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本套件的第一断言是「本构建没有 GPU 后端」**（本波的核心红线）：
 *      能力探测必须**如实**报「无」⇒ `hasGpuBackend == 0`、`deviceCount == 0`、
 *      后端位掩码里**只有** CPU 参考后端位。**假阳性 = 判红**。
 *
 *      **R2 归约正确性用「独立参照实现」对拍，不得自证**：本套件自写一份
 *      **朴素参照**（`long double` 累加 ⇒ **更高精度、不同算法** ⇒ 与被测的
 *      f64 归约**结构独立**），并断言「偏差落在**库自报的误差界**之内」
 *      ⇒ 这一条同时钉住「误差界是**上界**而不是估计值」（03 篇 §3.1）。
 *
 *      **R3 透明回退必须可观测**：无 GPU 时归约**成功返回**正确结果，但结果里
 *      `backend == XM_GPU_BACKEND_CPU_REF` 且 `flags` 必置 `FALLBACK_CPU`
 *      ⇒ 「以为在用 GPU、实际是 CPU」这种误判被结构上排除。
 *
 *      **R4 oracle 同源 ⇒ 判别力有限，必须如实标注**：本机构型下
 *      `sameSource == 1` 且 `XM_GPU_FLAG_ORACLE_SAME_SOURCE` 置位
 *      ⇒ **不得**让读者误以为跨后端验证已成立。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Gpu 公共头、Core 公共头
 *  导出:   XmTest_Gpu_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev1  初版（W-GPU：横切-G 契约与诚实性套件）
 *============================================================================*/
#include "XMath/Gpu/Device.h"
#include "XMath/Gpu/Reduce.h"
#include "XMath/Gpu/Verify.h"

#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>

#include "Framework/Assert.h"
#include "Framework/Case.h"

extern "C" int XmTest_Gpu_Run(void);

namespace {

/// 朴素参照：`**更高精度**`（long double）的累加 ⇒ 与被测的 f64 归约**结构独立**
/// @note 用 long double 只是为了拿到一个**独立精度**的参照；它**不**作为跨平台
///       基准（03 篇 §2.2：long double 的精度随平台变化）——本套件只把它当作
///       「一个比 f64 更准、且算法不同的参照」。
long double NaiveSum(const double* v, int64_t n)
{
    long double acc = 0.0L;
    for (int64_t i = 0; i < n; ++i) {
        acc += static_cast<long double>(v[i]);
    }
    return acc;
}

/// 朴素参照：`Σ|x_i|`（long double）⇒ 参照自身的误差量级来源
long double NaiveAbsSum(const double* v, int64_t n)
{
    long double acc = 0.0L;
    for (int64_t i = 0; i < n; ++i) {
        acc += std::fabs(static_cast<long double>(v[i]));
    }
    return acc;
}

/// 朴素参照：平方和（long double）
long double NaiveSqSum(const double* v, int64_t n)
{
    long double acc = 0.0L;
    for (int64_t i = 0; i < n; ++i) {
        const long double x = static_cast<long double>(v[i]);
        acc += x * x;
    }
    return acc;
}

/// 朴素参照：最小值 / 最大值（逐点扫描，不做任何算术）
double NaiveMin(const double* v, int64_t n)
{
    double best = v[0];
    for (int64_t i = 1; i < n; ++i) {
        if (v[i] < best) {
            best = v[i];
        }
    }
    return best;
}

double NaiveMax(const double* v, int64_t n)
{
    double best = v[0];
    for (int64_t i = 1; i < n; ++i) {
        if (v[i] > best) {
            best = v[i];
        }
    }
    return best;
}

/// 参照自身的误差裕量（**保守**：用 f64 的 u 兜底 long double 的可能差异）
/// @param[in] n 元素个数
/// @param[in] s `Σ|x_i|`（long double）
/// @return 参照的绝对误差上界（保守）
double RefTolerance(int64_t n, long double s)
{
    const double u = 1.1102230246251565404236316680908203125e-16;
    return static_cast<double>(static_cast<long double>(n) * u * s) + 1.0e-300;
}

/// 构造一份合法的策略（`structSize` 必须填，22 篇 §2.1）
XmGpuPolicy MakePolicy(XmGpuReduceOrder order)
{
    XmGpuPolicy p;
    std::memset(&p, 0, sizeof p);
    p.structSize = static_cast<uint32_t>(sizeof(XmGpuPolicy));
    p.deviceIndex = -1;
    p.batchSize = 0;
    p.determinism = XM_GPU_DET_NONE;
    p.reduceOrder = order;
    p.requireDevice = 0u;
    p.requireFullPrecision = 0u;
    for (int i = 0; i < 6; ++i) {
        p.reserved[i] = 0u;
    }
    return p;
}

/// 把一个**未登记**的整数值植入枚举字段
/// @note **不用 `static_cast`**：枚举的取值范围由其成员决定 ⇒ `static_cast` 一个
///       越界整数会被 `-Wconversion` 判红（**正确地**判红）⇒ 这里用 `memcpy`
///       直接改存储，模拟「调用方塞了脏数据」。
template <class EnumT>
void PoisonEnum(EnumT* field, int32_t bogus)
{
    std::memcpy(field, &bogus, sizeof(bogus));
}

/// 哨兵出参（用于「失败不写出参」的逐字节比对）
struct Sentinel {
    double value;
    XmErrBound err;
    XmGpuResultInfo info;
};

void FillSentinel(Sentinel* s)
{
    s->value = -1234.5678;
    s->err.abs = 9876.54321;
    s->err.rel = 0.125;
    std::memset(&s->info, 0, sizeof(s->info));
    s->info.structSize = static_cast<uint32_t>(sizeof(XmGpuResultInfo));
    s->info.flags = 0xDEADBEEFu;
    s->info.backend = XM_GPU_BACKEND_CUBLAS;
    s->info.determinism = XM_GPU_DET_VERIFIED;
    s->info.deviceIndex = 42;
    s->info.batchCount = 7;
    s->info.elementCount = 11;
    s->info.cert = XM_CERT_INCONCLUSIVE;
}

/// 失败分配器（任何非零大小的申请都失败）
void* FailingAlloc(void* ptr, size_t size, void* user)
{
    (void)ptr;
    (void)user;
    if (size == 0u) {
        return nullptr;
    }
    return nullptr;
}

/// 分配器守卫：析构时**无条件**还原默认分配器（断言失败也不污染全局）
class AllocGuard {
public:
    AllocGuard()
    {
        (void)XmMem_SetAllocator(&FailingAlloc, nullptr);
    }

    ~AllocGuard()
    {
        (void)XmMem_SetAllocator(nullptr, nullptr);
    }

    AllocGuard(const AllocGuard&) = delete;
    AllocGuard& operator=(const AllocGuard&) = delete;
};

/// 确定性伪随机（自写 LCG；**不依赖** L8 的 Stats 层 ⇒ 本层只向下依赖 Core）
struct Rng {
    uint64_t state;

    explicit Rng(uint64_t seed)
        : state(seed)
    {
    }

    double Next()
    {
        state = (state * 6364136223846793005ULL) + 1442695040888963407ULL;
        const uint64_t bits = (state >> 11) | 1ULL;
        return (static_cast<double>(bits) / 9007199254740992.0) * 2.0 - 1.0;
    }
};

}  // namespace

extern "C" int XmTest_Gpu_Run(void)
{
    xmt::Case c;

    /* ───────────────────────────────────────────────────────────────────────
     * 1. 能力探测：本构建**没有** GPU 后端（**假阳性 = 判红**）
     * ─────────────────────────────────────────────────────────────────────── */
    {
        XmGpuCapabilities caps;
        std::memset(&caps, 0, sizeof caps);
        caps.structSize = static_cast<uint32_t>(sizeof(XmGpuCapabilities));
        c.Status(XmGpu_Capabilities(&caps), XM_OK, "Capabilities：探测成功");
        c.Check(caps.hasGpuBackend == 0u,
                "Capabilities：本构建**没有** GPU 后端（hasGpuBackend 必须为 0）");
        c.Check(caps.deviceCount == 0, "Capabilities：GPU 设备数必须为 0");
        c.Check(caps.cpuFallback == 1u, "Capabilities：CPU 参考后端恒可用");
        c.Check((caps.backendMask & XM_GPU_BACKEND_MASK_CPU_REF) != 0u,
                "Capabilities：CPU 参考后端位必须在位");
        c.Check((caps.backendMask & XM_GPU_BACKEND_MASK_CUDA) == 0u,
                "Capabilities：CUDA 位**不得**在位（未实现 ⇒ 不得假阳性）");
        c.Check((caps.backendMask & XM_GPU_BACKEND_MASK_CUBLAS) == 0u,
                "Capabilities：cuBLAS 位**不得**在位");
        c.Check((caps.backendMask & XM_GPU_BACKEND_MASK_KOKKOS) == 0u,
                "Capabilities：Kokkos 位**不得**在位");

        int32_t count = -1;
        c.Status(XmGpu_DeviceCount(&count), XM_OK, "DeviceCount：查询成功");
        c.Check(count == 0, "DeviceCount：本机构型的 GPU 设备数必须为 0");
        c.Check(count == caps.deviceCount, "DeviceCount 与 Capabilities 的设备数必须一致");

        int32_t bad = 0;
        c.Status(XmGpu_DeviceCount(&bad), XM_OK, "DeviceCount：再次查询仍成功");
        c.Status(XmGpu_DeviceCount(nullptr), XM_BAD_PARAM, "DeviceCount：空指针 ⇒ XM_BAD_PARAM");

        // 设备信息：本构型无设备 ⇒ 合法下标报 XM_UNSUPPORTED（**不是** BAD_PARAM）
        XmGpuDeviceInfo info;
        std::memset(&info, 0, sizeof info);
        info.structSize = static_cast<uint32_t>(sizeof(XmGpuDeviceInfo));
        c.Status(XmGpu_DeviceInfo(0, &info), XM_UNSUPPORTED,
                 "DeviceInfo：无设备 ⇒ XM_UNSUPPORTED（下标合法但设备不存在）");
        c.Status(XmGpu_DeviceInfo(-1, &info), XM_BAD_PARAM,
                 "DeviceInfo：负下标 ⇒ XM_BAD_PARAM");
        c.Status(XmGpu_DeviceInfo(0, nullptr), XM_BAD_PARAM,
                 "DeviceInfo：空出参 ⇒ XM_BAD_PARAM");
        info.structSize = static_cast<uint32_t>(sizeof(XmGpuDeviceInfo)) - 1u;
        c.Status(XmGpu_DeviceInfo(0, &info), XM_BAD_PARAM,
                 "DeviceInfo：structSize 不匹配 ⇒ XM_BAD_PARAM");
    }

    /* ───────────────────────────────────────────────────────────────────────
     * 2. 上下文与精度自检
     * ─────────────────────────────────────────────────────────────────────── */
    {
        XmGpuContext* ctx = nullptr;
        c.Status(XmGpu_ContextCreate(-1, &ctx), XM_OK, "ContextCreate：默认设备上下文创建成功");
        c.Check(ctx != nullptr, "ContextCreate：句柄非空");

        XmGpuPrecisionStatus st;
        std::memset(&st, 0, sizeof st);
        st.structSize = static_cast<uint32_t>(sizeof(XmGpuPrecisionStatus));
        c.Status(XmGpu_PrecisionStatus(ctx, &st), XM_OK, "PrecisionStatus：查询成功");
        c.Check(st.effective == XM_GPU_PREC_FULL, "PrecisionStatus：实际生效模式为全精度");
        c.Check(st.requested == XM_GPU_PREC_FULL, "PrecisionStatus：请求模式为全精度");
        c.Check(st.verified == 1u, "PrecisionStatus：已断言（verified == 1）");
        c.Check(st.mantissaBits == 53, "PrecisionStatus：f64 的有效尾数是 53 位");

        c.Status(XmGpu_ContextDestroy(ctx), XM_OK, "ContextDestroy：销毁成功");
        c.Status(XmGpu_ContextDestroy(nullptr), XM_OK, "ContextDestroy：空句柄是空操作");

        XmGpuContext* bad = nullptr;
        c.Status(XmGpu_ContextCreate(0, &bad), XM_UNSUPPORTED,
                 "ContextCreate：点名了不存在的设备 ⇒ XM_UNSUPPORTED（**不**悄悄回退）");
        c.Check(bad == nullptr, "ContextCreate：失败路径**不写** out");
        c.Status(XmGpu_ContextCreate(-1, nullptr), XM_BAD_PARAM,
                 "ContextCreate：空出参 ⇒ XM_BAD_PARAM");
        c.Status(XmGpu_ContextCreate(-2, &bad), XM_BAD_PARAM,
                 "ContextCreate：deviceIndex < -1 ⇒ XM_BAD_PARAM");

        XmGpuPrecisionStatus pst;
        std::memset(&pst, 0, sizeof pst);
        pst.structSize = static_cast<uint32_t>(sizeof(XmGpuPrecisionStatus));
        c.Status(XmGpu_PrecisionStatus(nullptr, &pst), XM_BAD_PARAM,
                 "PrecisionStatus：空上下文 ⇒ XM_BAD_PARAM");
        XmGpuContext* ctx2 = nullptr;
        c.Status(XmGpu_ContextCreate(-1, &ctx2), XM_OK, "ContextCreate：再建一个上下文");
        pst.structSize = static_cast<uint32_t>(sizeof(XmGpuPrecisionStatus)) - 1u;
        c.Status(XmGpu_PrecisionStatus(ctx2, &pst), XM_BAD_PARAM,
                 "PrecisionStatus：structSize 不匹配 ⇒ XM_BAD_PARAM");
        c.Status(XmGpu_ContextDestroy(ctx2), XM_OK, "ContextDestroy：销毁第二个上下文");
    }

    /* ───────────────────────────────────────────────────────────────────────
     * 3. 归约正确性：与**独立朴素参照**对拍（不自证）
     * ─────────────────────────────────────────────────────────────────────── */
    {
        const int64_t n = 1000;
        double values[1000];
        Rng rng(20261025ULL);
        for (int64_t i = 0; i < n; ++i) {
            values[i] = rng.Next() * 1000.0;
        }
        const long double refSum = NaiveSum(values, n);
        const long double refAbs = NaiveAbsSum(values, n);
        const long double refTol = RefTolerance(n, refAbs);
        const long double refSq = NaiveSqSum(values, n);

        const XmGpuReduceOrder orders[3] = {XM_GPU_REDUCE_TREE, XM_GPU_REDUCE_SEQUENTIAL,
                                            XM_GPU_REDUCE_COMPENSATED};
        for (int o = 0; o < 3; ++o) {
            const XmGpuPolicy policy = MakePolicy(orders[o]);
            double value = 0.0;
            XmErrBound err;
            XmGpuResultInfo info;
            std::memset(&info, 0, sizeof info);
            c.Status(XmGpu_ReduceSum(&policy, values, n, &value, &err, &info), XM_OK,
                     "ReduceSum：求和成功");

            // 偏差必须落在「库自报的界 + 参照自身的裕量」之内 ⇒ 钉住「界是上界」
            const double dev = std::fabs(value - static_cast<double>(refSum));
            c.Check(dev <= (err.abs + static_cast<double>(refTol)),
                    "ReduceSum：偏差落在**自报误差界**之内（界必须是上界，不是估计值）");
            c.Check(err.abs >= 0.0, "ReduceSum：绝对界非负");
            c.Check(info.cert == XM_CERT_BOUNDED, "ReduceSum：可判定性为 BOUNDED（界有效）");

            // 与参照的相对偏差（口径：|偏差| / |参照|）
            const double relDev = dev / std::fabs(static_cast<double>(refSum));
            c.Check(relDev < 1.0e-12, "ReduceSum：与独立参照的相对偏差极小（f64 量级）");

            // min / max：不做算术 ⇒ **逐位**等于朴素扫描
            double mn = 0.0;
            double mx = 0.0;
            c.Status(XmGpu_ReduceMin(&policy, values, n, &mn, &err, &info), XM_OK,
                     "ReduceMin：取最小值成功");
            c.Ulp("ReduceMin：逐位等于朴素扫描", mn, NaiveMin(values, n), 0.0);
            c.Ulp("ReduceMin：误差恒为 0（不做算术）", err.abs, 0.0, 0.0);
            c.Ulp("ReduceMin：相对误差恒为 0", err.rel, 0.0, 0.0);
            c.Check(info.cert == XM_CERT_EXACT, "ReduceMin：可判定性为 EXACT");
            c.Status(XmGpu_ReduceMax(&policy, values, n, &mx, &err, &info), XM_OK,
                     "ReduceMax：取最大值成功");
            c.Ulp("ReduceMax：逐位等于朴素扫描", mx, NaiveMax(values, n), 0.0);
            c.Check(info.cert == XM_CERT_EXACT, "ReduceMax：可判定性为 EXACT");

            // norm2：与参照的偏差落在自报界内
            double nrm = 0.0;
            c.Status(XmGpu_ReduceNorm2(&policy, values, n, &nrm, &err, &info), XM_OK,
                     "ReduceNorm2：求 2-范数成功");
            const double nrmRef = static_cast<double>(std::sqrt(refSq));
            const double nrmDev = std::fabs(nrm - nrmRef);
            c.Check(nrmDev <= (err.abs + (static_cast<double>(refTol) * std::fabs(nrmRef))),
                    "ReduceNorm2：偏差落在自报误差界之内");
            c.Check(info.cert == XM_CERT_BOUNDED, "ReduceNorm2：可判定性为 BOUNDED");

            // mean：与「参照和 / n」一致
            double mean = 0.0;
            c.Status(XmGpu_ReduceMean(&policy, values, n, &mean, &err, &info), XM_OK,
                     "ReduceMean：求均值成功");
            const double meanRef = static_cast<double>(refSum) / static_cast<double>(n);
            const double meanDev = std::fabs(mean - meanRef);
            c.Check(meanDev <= (err.abs + (static_cast<double>(refTol) / static_cast<double>(n))),
                    "ReduceMean：偏差落在自报误差界之内");
        }
    }

    /* ───────────────────────────────────────────────────────────────────────
     * 4. 透明回退：无 GPU 时**成功返回**，且结果标明走的是 CPU 后端
     * ─────────────────────────────────────────────────────────────────────── */
    {
        const int64_t n = 64;
        double values[64];
        for (int64_t i = 0; i < n; ++i) {
            values[i] = static_cast<double>(i) * 0.5;
        }
        const XmGpuPolicy policy = MakePolicy(XM_GPU_REDUCE_TREE);
        double value = 0.0;
        XmErrBound err;
        XmGpuResultInfo info;
        std::memset(&info, 0, sizeof info);
        c.Status(XmGpu_ReduceSum(&policy, values, n, &value, &err, &info), XM_OK,
                 "透明回退：无 GPU 时归约**成功**（不是失败）");
        c.Check(info.backend == XM_GPU_BACKEND_CPU_REF, "回退：结果标明后端 = CPU 参考后端");
        c.Check((info.flags & XM_GPU_FLAG_FALLBACK_CPU) != 0u, "回退：FALLBACK_CPU 标志在位");
        c.Check((info.flags & XM_GPU_FLAG_REPRODUCIBLE) != 0u, "回退：REPRODUCIBLE 标志在位");
        c.Check((info.flags & XM_GPU_FLAG_NON_DETERMINISTIC) == 0u,
                "回退：CPU 参考后端**逐位可复现** ⇒ 不得置 NON_DETERMINISTIC（不谎报）");
        c.Check((info.flags & XM_GPU_FLAG_FULL_PRECISION_VERIFIED) != 0u,
                "回退：精度自检已通过（FULL_PRECISION_VERIFIED 在位）");
        c.Check(info.determinism == XM_GPU_DET_REPRODUCIBLE, "回退：实际确定性档 = REPRODUCIBLE");
        c.Check(info.deviceIndex == -1, "回退：deviceIndex = -1（无设备）");
        c.Check(info.elementCount == n, "回退：elementCount 回报元素总数");
        c.Check(info.batchCount == 1, "回退：单次归约的批次数为 1");
    }

    /* ───────────────────────────────────────────────────────────────────────
     * 5. 负路径：**失败不写出参**（22 篇 §3.1）
     * ─────────────────────────────────────────────────────────────────────── */
    {
        const int64_t n = 8;
        double values[8] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
        const XmGpuPolicy policy = MakePolicy(XM_GPU_REDUCE_TREE);

        // NaN 入参 ⇒ XM_BAD_PARAM，且出参逐字节不变
        {
            Sentinel s;
            FillSentinel(&s);
            double bad[8];
            for (int i = 0; i < 8; ++i) {
                bad[i] = values[i];
            }
            bad[3] = std::nan("");
            c.Status(XmGpu_ReduceSum(&policy, bad, n, &s.value, &s.err, &s.info), XM_BAD_PARAM,
                     "负路径：NaN 入参 ⇒ XM_BAD_PARAM");
            c.Ulp("负路径：NaN 入参时 result 逐字节未变", s.value, -1234.5678, 0.0);
            c.Ulp("负路径：NaN 入参时 err.abs 逐字节未变", s.err.abs, 9876.54321, 0.0);
            c.Check(s.info.flags == 0xDEADBEEFu, "负路径：NaN 入参时 info 逐字节未变");
            c.Check(s.info.deviceIndex == 42, "负路径：NaN 入参时 info.deviceIndex 未变");
        }
        // ±Inf 入参 ⇒ XM_DOMAIN
        {
            Sentinel s;
            FillSentinel(&s);
            double bad[8];
            for (int i = 0; i < 8; ++i) {
                bad[i] = values[i];
            }
            bad[2] = HUGE_VAL;
            c.Status(XmGpu_ReduceSum(&policy, bad, n, &s.value, &s.err, &s.info), XM_DOMAIN,
                     "负路径：±Inf 入参 ⇒ XM_DOMAIN");
            c.Ulp("负路径：±Inf 入参时 result 逐字节未变", s.value, -1234.5678, 0.0);
            c.Check(s.info.flags == 0xDEADBEEFu, "负路径：±Inf 入参时 info 逐字节未变");
        }
        // count < 0 ⇒ XM_BAD_PARAM
        {
            Sentinel s;
            FillSentinel(&s);
            c.Status(XmGpu_ReduceSum(&policy, values, -1, &s.value, &s.err, &s.info),
                     XM_BAD_PARAM, "负路径：count < 0 ⇒ XM_BAD_PARAM");
            c.Ulp("负路径：count < 0 时 result 逐字节未变", s.value, -1234.5678, 0.0);
        }
        // 空指针 ⇒ XM_BAD_PARAM
        {
            Sentinel s;
            FillSentinel(&s);
            c.Status(XmGpu_ReduceSum(&policy, values, n, nullptr, &s.err, &s.info), XM_BAD_PARAM,
                     "负路径：空 result ⇒ XM_BAD_PARAM");
            c.Status(XmGpu_ReduceSum(&policy, values, n, &s.value, nullptr, &s.info), XM_BAD_PARAM,
                     "负路径：空 err ⇒ XM_BAD_PARAM");
            c.Status(XmGpu_ReduceSum(&policy, values, n, &s.value, &s.err, nullptr), XM_BAD_PARAM,
                     "负路径：空 info ⇒ XM_BAD_PARAM");
            c.Status(XmGpu_ReduceSum(&policy, values, n, &s.value, &s.err, &s.info), XM_OK,
                     "正路径：参数齐备 ⇒ XM_OK");
        }
        // 策略非法（structSize 不匹配 / 枚举越界 / batchSize < 0）⇒ XM_BAD_PARAM
        {
            Sentinel s;
            FillSentinel(&s);
            XmGpuPolicy bad = MakePolicy(XM_GPU_REDUCE_TREE);
            bad.structSize = static_cast<uint32_t>(sizeof(XmGpuPolicy)) - 1u;
            c.Status(XmGpu_ReduceSum(&bad, values, n, &s.value, &s.err, &s.info), XM_BAD_PARAM,
                     "负路径：策略 structSize 不匹配 ⇒ XM_BAD_PARAM");
            bad = MakePolicy(XM_GPU_REDUCE_TREE);
            PoisonEnum(&bad.reduceOrder, 99);
            c.Status(XmGpu_ReduceSum(&bad, values, n, &s.value, &s.err, &s.info), XM_BAD_PARAM,
                     "负路径：归约顺序枚举越界 ⇒ XM_BAD_PARAM");
            bad = MakePolicy(XM_GPU_REDUCE_TREE);
            PoisonEnum(&bad.determinism, 77);
            c.Status(XmGpu_ReduceSum(&bad, values, n, &s.value, &s.err, &s.info), XM_BAD_PARAM,
                     "负路径：确定性枚举越界 ⇒ XM_BAD_PARAM");
            bad = MakePolicy(XM_GPU_REDUCE_TREE);
            bad.batchSize = -1;
            c.Status(XmGpu_ReduceSum(&bad, values, n, &s.value, &s.err, &s.info), XM_BAD_PARAM,
                     "负路径：batchSize < 0 ⇒ XM_BAD_PARAM");
            c.Ulp("负路径：策略非法时 result 逐字节未变", s.value, -1234.5678, 0.0);
        }
        // requireDevice = 1 且无设备 ⇒ XM_UNSUPPORTED（**不回退**）
        {
            Sentinel s;
            FillSentinel(&s);
            XmGpuPolicy strict = MakePolicy(XM_GPU_REDUCE_TREE);
            strict.requireDevice = 1u;
            c.Status(XmGpu_ReduceSum(&strict, values, n, &s.value, &s.err, &s.info),
                     XM_UNSUPPORTED, "负路径：requireDevice=1 且无设备 ⇒ XM_UNSUPPORTED");
            c.Ulp("负路径：requireDevice 失败时 result 逐字节未变", s.value, -1234.5678, 0.0);
            c.Check(s.info.flags == 0xDEADBEEFu, "负路径：requireDevice 失败时 info 未变");
        }
    }

    /* ───────────────────────────────────────────────────────────────────────
     * 6. 空归约语义（单位元）+ 均值的空集未定义
     * ─────────────────────────────────────────────────────────────────────── */
    {
        const XmGpuPolicy policy = MakePolicy(XM_GPU_REDUCE_TREE);
        double value = 0.0;
        XmErrBound err;
        XmGpuResultInfo info;
        std::memset(&info, 0, sizeof info);
        c.Status(XmGpu_ReduceSum(&policy, nullptr, 0, &value, &err, &info), XM_OK,
                 "空归约：sum ⇒ XM_OK");
        c.Ulp("空归约：sum = 0（单位元）", value, 0.0, 0.0);
        c.Status(XmGpu_ReduceMin(&policy, nullptr, 0, &value, &err, &info), XM_OK,
                 "空归约：min ⇒ XM_OK");
        c.Check(Xm_IsInf(value) && !Xm_Signbit(value), "空归约：min = +inf（单位元）");
        c.Status(XmGpu_ReduceMax(&policy, nullptr, 0, &value, &err, &info), XM_OK,
                 "空归约：max ⇒ XM_OK");
        c.Check(Xm_IsInf(value) && Xm_Signbit(value), "空归约：max = −inf（单位元）");
        c.Status(XmGpu_ReduceNorm2(&policy, nullptr, 0, &value, &err, &info), XM_OK,
                 "空归约：norm2 ⇒ XM_OK");
        c.Ulp("空归约：norm2 = 0（单位元）", value, 0.0, 0.0);
        c.Status(XmGpu_ReduceMean(&policy, nullptr, 0, &value, &err, &info), XM_DOMAIN,
                 "空归约：mean ⇒ XM_DOMAIN（空集的均值**未定义**）");
    }

    /* ───────────────────────────────────────────────────────────────────────
     * 7. 确定性：同一输入 + 同一结合序 ⇒ 重复 100 次**逐位相同**
     * ─────────────────────────────────────────────────────────────────────── */
    {
        const int64_t n = 257;
        double values[257];
        Rng rng(987654321ULL);
        for (int64_t i = 0; i < n; ++i) {
            values[i] = rng.Next() * 17.0;
        }
        const XmGpuReduceOrder orders[3] = {XM_GPU_REDUCE_TREE, XM_GPU_REDUCE_SEQUENTIAL,
                                            XM_GPU_REDUCE_COMPENSATED};
        for (int o = 0; o < 3; ++o) {
            const XmGpuPolicy policy = MakePolicy(orders[o]);
            double first = 0.0;
            double value = 0.0;
            XmErrBound err;
            XmGpuResultInfo info;
            std::memset(&info, 0, sizeof info);
            c.Status(XmGpu_ReduceSum(&policy, values, n, &first, &err, &info), XM_OK,
                     "确定性：首次求和成功");
            bool allSame = true;
            for (int rep = 0; rep < 100; ++rep) {
                c.Status(XmGpu_ReduceSum(&policy, values, n, &value, &err, &info), XM_OK,
                         "确定性：重复求和成功");
                if (std::bit_cast<uint64_t>(value) != std::bit_cast<uint64_t>(first)) {
                    allSame = false;
                }
            }
            c.Check(allSame, "确定性：同一输入重复 100 次**逐位相同**（固定结合序）");
        }
    }

    /* ───────────────────────────────────────────────────────────────────────
     * 8. oracle 反查（含**同源 ⇒ 判别力有限**的诚实标注）
     * ─────────────────────────────────────────────────────────────────────── */
    {
        const int64_t n = 512;
        double values[512];
        Rng rng(42424242ULL);
        for (int64_t i = 0; i < n; ++i) {
            values[i] = rng.Next() * 3.0;
        }
        const XmGpuPolicy policy = MakePolicy(XM_GPU_REDUCE_TREE);
        XmGpuOracleInput in;
        std::memset(&in, 0, sizeof in);
        in.structSize = static_cast<uint32_t>(sizeof(XmGpuOracleInput));
        in.kind = XM_GPU_REDUCE_KIND_SUM;
        in.values = values;
        in.count = n;
        in.biasSampleCount = 16;
        in.biasSampleLength = 16;
        XmGpuOracleReport rep;
        std::memset(&rep, 0, sizeof rep);
        rep.structSize = static_cast<uint32_t>(sizeof(XmGpuOracleReport));
        c.Status(XmGpu_OracleCheck(&policy, &in, &rep), XM_OK, "Oracle：反查成功");
        c.Check((rep.flags & XM_GPU_FLAG_CPU_ORACLE_CHECKED) != 0u, "Oracle：已反查标志在位");
        c.Check(rep.withinThreshold == 1u, "Oracle：偏差在分档阈值内");
        c.Check(rep.boundConsistent == 1u, "Oracle：自报的误差界确实包住了高精度参考值");
        c.Check(rep.sampleCount == 16, "Oracle：系统性偏差子检查的样本数回报正确");
        c.Check(rep.biasWithinThreshold == 1u, "Oracle：系统性偏差检查通过");
        // ★ **同源 ⇒ 判别力有限**（本波诚实性底座）：本机构型没有 GPU ⇒ 同源。
        c.Check(rep.sameSource == 1u, "Oracle：无 GPU 构型下**必须**标注同源（判别力有限）");
        c.Check((rep.flags & XM_GPU_FLAG_ORACLE_SAME_SOURCE) != 0u,
                "Oracle：SAME_SOURCE 标志在位（不得让读者误以为跨后端验证已成立）");

        // 调用方给的 observed 与本层复算值不一致 ⇒ 必须被检出
        double wrong = 12345.0;
        in.observed = &wrong;
        XmGpuOracleReport rep2;
        std::memset(&rep2, 0, sizeof rep2);
        rep2.structSize = static_cast<uint32_t>(sizeof(XmGpuOracleReport));
        c.Status(XmGpu_OracleCheck(&policy, &in, &rep2), XM_OK, "Oracle：带 observed 的反查成功");
        c.Check(rep2.observedMismatch == 1u, "Oracle：observed 与复算值不一致**必须**被检出");
        c.Check((rep2.flags & XM_GPU_FLAG_ORACLE_OBSERVED_MISMATCH) != 0u,
                "Oracle：OBSERVED_MISMATCH 标志在位");

        // 负路径
        XmGpuOracleInput bad = in;
        bad.structSize = static_cast<uint32_t>(sizeof(XmGpuOracleInput)) - 1u;
        c.Status(XmGpu_OracleCheck(&policy, &bad, &rep2), XM_BAD_PARAM,
                 "负路径：oracle 输入 structSize 不匹配 ⇒ XM_BAD_PARAM");
        bad = in;
        PoisonEnum(&bad.kind, 42);
        c.Status(XmGpu_OracleCheck(&policy, &bad, &rep2), XM_BAD_PARAM,
                 "负路径：归约族未登记 ⇒ XM_BAD_PARAM");
        bad = in;
        bad.count = -1;
        c.Status(XmGpu_OracleCheck(&policy, &bad, &rep2), XM_BAD_PARAM,
                 "负路径：oracle count < 0 ⇒ XM_BAD_PARAM");
        c.Status(XmGpu_OracleCheck(&policy, nullptr, &rep2), XM_BAD_PARAM,
                 "负路径：oracle 空输入 ⇒ XM_BAD_PARAM");
        c.Status(XmGpu_OracleCheck(&policy, &in, nullptr), XM_BAD_PARAM,
                 "负路径：oracle 空输出 ⇒ XM_BAD_PARAM");
    }

    /* ───────────────────────────────────────────────────────────────────────
     * 9. 批处理核（两段式容量契约 + 批内独立）
     * ─────────────────────────────────────────────────────────────────────── */
    {
        const int64_t n = 10;
        double in[10] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0};
        const XmGpuPolicy policy = MakePolicy(XM_GPU_REDUCE_SEQUENTIAL);
        int64_t capacity = 0;
        int64_t batchSize = 0;
        c.Status(XmGpu_BatchAskCapacity(&policy, n, &capacity, &batchSize), XM_OK,
                 "BatchAskCapacity：容量查询成功");
        c.Check(batchSize == 1024, "BatchAskCapacity：默认批大小是 1024（固定常量）");
        c.Check(capacity == 1, "BatchAskCapacity：10 个元素在默认批大小下切成 1 批");

        // 显式批大小 ⇒ 批次数 = ceil(count / batchSize)
        XmGpuPolicy explicitPolicy = MakePolicy(XM_GPU_REDUCE_SEQUENTIAL);
        explicitPolicy.batchSize = 4;
        c.Status(XmGpu_BatchAskCapacity(&explicitPolicy, n, &capacity, &batchSize), XM_OK,
                 "BatchAskCapacity：显式批大小的容量查询成功");
        c.Check(batchSize == 4, "BatchAskCapacity：回报显式批大小");
        c.Check(capacity == 3, "BatchAskCapacity：10 个元素按批大小 4 切成 3 批");
        c.Status(XmGpu_BatchAskCapacity(&policy, n, nullptr, &batchSize), XM_BAD_PARAM,
                 "负路径：BatchAskCapacity 空容量出参 ⇒ XM_BAD_PARAM");
        c.Status(XmGpu_BatchAskCapacity(&policy, -1, &capacity, &batchSize), XM_BAD_PARAM,
                 "负路径：BatchAskCapacity count < 0 ⇒ XM_BAD_PARAM");

        double out[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int64_t written = 0;
        XmErrBound err;
        XmGpuResultInfo info;
        std::memset(&info, 0, sizeof info);
        c.Status(XmGpu_BatchApply(&explicitPolicy, in, n, out, 8, &written, &err, &info), XM_OK,
                 "BatchApply：批处理成功");
        c.Check(written == 3, "BatchApply：写入批次数正确");
        c.Ulp("BatchApply：第 1 批的和", out[0], 10.0, 0.0);
        c.Ulp("BatchApply：第 2 批的和", out[1], 26.0, 0.0);
        c.Ulp("BatchApply：第 3 批的和（末批只有 2 个元素）", out[2], 19.0, 0.0);
        c.Check(info.batchCount == 3, "BatchApply：结果信息里的批次数正确");
        c.Check((info.flags & XM_GPU_FLAG_FALLBACK_CPU) != 0u, "BatchApply：回退标志在位");

        // 容量不足 ⇒ XM_OVERFLOW 且**写出需求数**（E1）
        int64_t need = 0;
        c.Status(XmGpu_BatchApply(&explicitPolicy, in, n, out, 2, &need, &err, &info),
                 XM_OVERFLOW, "负路径：容量不足 ⇒ XM_OVERFLOW");
        c.Check(need == 3, "负路径：XM_OVERFLOW **必须**写出需求数（E1）");
    }

    /* ───────────────────────────────────────────────────────────────────────
     * 10. 分配失败注入 ⇒ XM_OOM 且不写出参
     * ─────────────────────────────────────────────────────────────────────── */
    {
        AllocGuard guard;
        XmGpuContext* ctx = reinterpret_cast<XmGpuContext*>(0x1);
        c.Status(XmGpu_ContextCreate(-1, &ctx), XM_OOM, "分配失败：上下文创建 ⇒ XM_OOM");
        c.Check(ctx == reinterpret_cast<XmGpuContext*>(0x1), "分配失败：**不写** out（保持原值）");
    }

    return c.Report("Gpu");
}
