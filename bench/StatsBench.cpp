/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   StatsBench.cpp
 *  模块:   bench（基准 harness） / stats（L8 随机数与统计基准）
 *  职责:   B-15 的 PRNG 吞吐基准 + B-16 的分布采样基准
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **B-15 测的是「比特发生器」，不是「分布采样」**：18 篇 §2 的 B-15 写的是
 *      "PRNG 吞吐（PCG64DXSM / xoshiro256++ / Philox）"、单位是 **ns/64bit** ⇒ 被测
 *      对象必须是 `XmStats_BitGenNext64` 本身；若改测"抽一个正态分布要多久"，就把
 *      分布层的拒绝采样开销**混进了 PRNG 的读数** ⇒ 测到的就不 PRNG 了。
 *      ⇒ 吞吐另给 **MB/s**（每个 64 位值 = 8 字节）；**MB/s 走注释行**（非时间量纲，
 *      不参与 benchgate 的回退比例计算 —— 见 `BenchHarness.h` 的说明段）。
 *
 *      **B-16 的「拒绝率」在 L8 公共面上不可观测**：18 篇 §2 写「拒绝率是算法质量的
 *      真正指标」，但 L8 公共面**没有暴露任何拒绝计数**（`XmStats_*` 的分布入口只写
 *      采样值）⇒ ⇒ 本基准**不产出拒绝率读数**，只登记说明行（**不编造**）。该缺口
 *      已登记（26 篇 A-116）⇒ 要拿到它须在公共面新增计数器 ⇒ 那是 api-review 级别
 *      的事，**不在 bench 侧自行发明**。
 *
 *      **熵固定 ⇒ 跨机器逐位可复现**：种子是常量（03 篇 §6 的确定性要求）⇒ 每次跑的
 *      采样序列完全相同 ⇒ 机器间 ns 差只反映硬件，不反映输入差异。⇒ **不引入任何
 *      第三方依赖**（ADR-3 零强制外部依赖）：计时只用 `<chrono>`。
 *------------------------------------------------------------------------------
 *  依赖:   bench/BenchHarness.h、bench/BenchSuites.h、XMath/Stats/{Generator,Distribution}.h（L8）
 *  导出:   xmbench::runStatsBench
 *  不变量: ① stdout 无输出；② 无文件作用域可变状态；③ 测不到的量只登记说明行、不产出读数
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（B-15 PRNG 吞吐 + B-16 分布采样）
 *============================================================================*/

#include "XMath/Stats/Distribution.h"
#include "XMath/Stats/Generator.h"

#include "BenchHarness.h"
#include "BenchSuites.h"

#include <cstdint>
#include <string>

namespace xmbench {
namespace {

/// 固定熵（常量 ⇒ 跨机器逐位可复现；03 篇 §6）
constexpr uint64_t kEntropy[2] = {UINT64_C(0x0123456789ABCDEF), UINT64_C(0xFEDCBA9876543210)};

/// 熵的长度（元素个数）
constexpr uint32_t kEntropyLen = 2;

/// 比特发生器种类 ↔ 报告套件名（报告名用工厂名，不用枚举名）
struct BitGenEntry {
    XmStatsBitGenKind kind;
    const char* suite;
};

/// B-15 覆盖的三种发生器（18 篇 §2 点名的 PCG64DXSM / xoshiro256++ / Philox）
constexpr BitGenEntry kBitGens[3] = {
    {XM_BITGEN_PCG64DXSM, "pcg64dxsm"},
    {XM_BITGEN_XOSHIRO256PP, "xoshiro256pp"},
    {XM_BITGEN_PHILOX4X64, "philox4x64"},
};

/// 测一个比特发生器的 64 位产出吞吐
/// @return ns / 64bit；失败（创建或产出失败）返回 -1（⇒ 调用方不产出读数）
double measureBitGen64(XmStatsBitGenKind kind)
{
    XmStatsBitGenerator bg{};
    bg.structSize = static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
    if (XmStats_BitGenCreate(&bg, kind, kEntropy, kEntropyLen) != XM_OK) {
        return -1.0;
    }
    Sink sink;
    int64_t bad = 0;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            uint64_t v = 0;
            if (XmStats_BitGenNext64(&bg, &v) != XM_OK) {
                ++bad;
                continue;
            }
            sink.add(static_cast<double>(v & UINT64_C(0xFFFF)));
        }
    };
    const double ns = bestPerOpNs(fn);
    return (bad == 0) ? ns : -1.0;
}

/// 测一个分布采样器的每次采样耗时
/// @param g    发生器（值语义；按引用传入以便复用同一实例）
/// @param call 采样调用；返回采样值，失败时自行累加 bad
/// @return ns / sample；失败返回 -1
template <typename F>
double measureSampler(XmStatsGenerator& g, F& call)
{
    Sink sink;
    int64_t bad = 0;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            sink.add(call(g, bad));
        }
    };
    const double ns = bestPerOpNs(fn);
    return (bad == 0) ? ns : -1.0;
}

/// 建一个分布层发生器（固定熵）
/// @return false ⇒ 创建失败
bool makeGenerator(XmStatsGenerator& g)
{
    g.structSize = static_cast<uint32_t>(sizeof(XmStatsGenerator));
    return XmStats_GeneratorCreate(&g, XM_BITGEN_PCG64DXSM, kEntropy, kEntropyLen) == XM_OK;
}

/// 分布采样的四件套（18 篇 §2 的 B-16 点名：正态 / 伽马 / 泊松 / 二项）
struct DistEntry {
    const char* suite;
    const char* label;
};

constexpr DistEntry kDists[4] = {
    {"normal", "正态"},
    {"gamma", "伽马"},
    {"poisson", "泊松"},
    {"binomial", "二项"},
};

}  // namespace

void runStatsBench(Report& rep)
{
    /* ── B-15：PRNG 吞吐（ns/64bit + MB/s）─────────────────────────────── */
    for (const BitGenEntry& e : kBitGens) {
        const double ns = measureBitGen64(e.kind);
        if (ns <= 0.0) {
            rep.addNote(std::string("B-15 ") + e.suite +
                        "：比特发生器创建或产出失败 ⇒ 未出读数");
            continue;
        }
        rep.addTime("B-15", e.suite, ns);
        /* MB/s：每个 64 位值 = 8 字节 ⇒ 8e9 / ns 字节每秒 ⇒ 8000 / ns MB/s */
        rep.addMetric("B-15", (std::string(e.suite) + "_mbps").c_str(), 8000.0 / ns, "MB/s");
    }

    /* ── B-16：分布采样（ns/sample）───────────────────────────────────── */
    {
        XmStatsGenerator g{};
        if (!makeGenerator(g)) {
            rep.addNote("B-16：**发生器创建失败** ⇒ 四个分布族均未出读数");
        } else {
            /* 正态 */
            {
                XmStatsGenerator gen = g;
                auto call = [](XmStatsGenerator& gg, int64_t& bad) -> double {
                    double out = 0.0;
                    if (XmStats_StandardNormal(&gg, &out) != XM_OK) {
                        ++bad;
                        return 0.0;
                    }
                    return out;
                };
                const double ns = measureSampler(gen, call);
                if (ns > 0.0) {
                    rep.addTime("B-16", "normal", ns);
                } else {
                    rep.addNote("B-16 normal：采样失败 ⇒ 未出读数");
                }
            }
            /* 伽马（形状 2、尺度 1 ⇒ 落在常用的拒绝采样区间） */
            {
                XmStatsGenerator gen = g;
                auto call = [](XmStatsGenerator& gg, int64_t& bad) -> double {
                    double out = 0.0;
                    if (XmStats_Gamma(&gg, 2.0, 1.0, &out) != XM_OK) {
                        ++bad;
                        return 0.0;
                    }
                    return out;
                };
                const double ns = measureSampler(gen, call);
                if (ns > 0.0) {
                    rep.addTime("B-16", "gamma", ns);
                } else {
                    rep.addNote("B-16 gamma：采样失败 ⇒ 未出读数");
                }
            }
            /* 泊松（lambda = 4） */
            {
                XmStatsGenerator gen = g;
                auto call = [](XmStatsGenerator& gg, int64_t& bad) -> double {
                    int64_t out = 0;
                    if (XmStats_Poisson(&gg, 4.0, &out) != XM_OK) {
                        ++bad;
                        return 0.0;
                    }
                    return static_cast<double>(out);
                };
                const double ns = measureSampler(gen, call);
                if (ns > 0.0) {
                    rep.addTime("B-16", "poisson", ns);
                } else {
                    rep.addNote("B-16 poisson：采样失败 ⇒ 未出读数");
                }
            }
            /* 二项（n = 32、p = 0.5） */
            {
                XmStatsGenerator gen = g;
                auto call = [](XmStatsGenerator& gg, int64_t& bad) -> double {
                    int64_t out = 0;
                    if (XmStats_Binomial(&gg, 32, 0.5, &out) != XM_OK) {
                        ++bad;
                        return 0.0;
                    }
                    return static_cast<double>(out);
                };
                const double ns = measureSampler(gen, call);
                if (ns > 0.0) {
                    rep.addTime("B-16", "binomial", ns);
                } else {
                    rep.addNote("B-16 binomial：采样失败 ⇒ 未出读数");
                }
            }
        }
    }

    /* ── B-16 的「拒绝率」：公共面未暴露 ⇒ 如实登记，不编造 ───────────── */
    for (const DistEntry& d : kDists) {
        rep.addNote(std::string("B-16 ") + d.suite + "（" + d.label +
                    "）：**拒绝率不可观测** —— L8 公共面未暴露任何拒绝计数"
                    "（`XmStats_*` 分布入口只写采样值）⇒ 未出读数（缺口已登记：26 篇 A-118）");
    }
}

}  // namespace xmbench
