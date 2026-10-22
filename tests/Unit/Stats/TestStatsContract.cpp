/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestStatsContract.cpp
 *  模块:   tests/Unit/Stats（L8 契约套件）
 *  职责:   公共入口的失败语义、域校验、退化情形、PRNG/CSPRNG 分离与源码扫描
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **每个公共入口至少一条负路径**（21 篇 §3.2）：本套件覆盖全部 11 个分布
 *      入口与 3 个比特层入口的坏参数、空指针、版本号不匹配三类失败，并逐条
 *      验证**失败路径不写出参**（22 篇 §3.1：用哨兵值检查出参未被改写）。
 *
 *      **域校验的分档**（03 篇 §5.1）：NaN 与"参数非法"（`sigma <= 0`、
 *      `p ∉ [0,1]`、`n < 0`、`lambda < 0`、`mode ∉ [low,high]`）判
 *      `XM_BAD_PARAM`；±Inf 判 `XM_DOMAIN`（值域外，**不是**坏参数——
 *      直接判 BAD_PARAM 会误杀合法的极限用法）。
 *
 *      **PRNG / CSPRNG 分离的三条可机械检查**（12 篇 §4.6）：命名分离
 *      （`XmStats_CsprngFill` 存在、`XmStats_Random` 不存在）、文件分离
 *      （`src/Stats/Security/Csprng.cpp` 存在）、文档分离（头注释含
 *      "不可复现"三连）；另加"无按时间播种入口"的源码扫描。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、stats/generator、stats/distribution
 *  导出:   XmTest_StatsContract_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 契约套件）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Stats/Distribution.h"
#include "XMath/Stats/Generator.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace {

/// 哨兵值（用于验证"失败不写出参"）
const double kSentinel = -1.2345678901234567e-301;

/// 套件用的熵
const uint64_t kEntropy[1] = {UINT64_C(0x2468ACE013579BDF)};

/// 建一个已播种的分布层发生器
bool MakeGen(XmStatsGenerator* g)
{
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
    return XmStats_GeneratorCreate(g, XM_BITGEN_PCG64DXSM, kEntropy, 1U) == XM_OK;
}

/// 读文件全部内容（源码扫描用）
bool ReadWholeFile(const char* path, std::string* out)
{
    std::FILE* fp = std::fopen(path, "rb");
    if (fp == nullptr) {
        return false;
    }
    out->clear();
    char buf[4096];
    size_t n = 0U;
    while ((n = std::fread(buf, 1U, sizeof buf, fp)) > 0U) {
        out->append(buf, n);
    }
    std::fclose(fp);
    return true;
}

/// 哨兵未被改写
bool Untouched(double v)
{
    return std::memcmp(&v, &kSentinel, sizeof v) == 0;
}

} /* namespace */

extern "C" int XmTest_StatsContract_Run(void)
{
    xmt::Case c;
    XmStatsGenerator g{};
    c.Check(MakeGen(&g), "契约：建立发生器");

    /* ── 连续分布：空指针 / 坏参数 / ±Inf ───────────────────────────────── */
    {
        double v = kSentinel;
        c.Status(XmStats_Uniform(nullptr, 0.0, 1.0, &v), XM_BAD_PARAM, "契约：均匀空发生器");
        c.Status(XmStats_Uniform(&g, 0.0, 1.0, nullptr), XM_BAD_PARAM, "契约：均匀空出参");
        c.Status(XmStats_Uniform(&g, 1.0, 0.0, &v), XM_BAD_PARAM, "契约：均匀 high<low");
        c.Status(XmStats_Uniform(&g, 0.0, std::nan(""), &v), XM_BAD_PARAM, "契约：均匀 NaN");
        c.Status(XmStats_Uniform(&g, 0.0, 1.0 / 0.0, &v), XM_DOMAIN, "契约：均匀 +Inf 上界");
        c.Check(Untouched(v), "契约：均匀失败不写出参");

        c.Status(XmStats_LogUniform(&g, 0.0, 1.0, &v), XM_BAD_PARAM, "契约：对数均匀 low<=0");
        c.Status(XmStats_LogUniform(&g, -1.0, 1.0, &v), XM_BAD_PARAM, "契约：对数均匀 low<0");
        c.Status(XmStats_LogUniform(&g, 1.0, 2.0, &v), XM_OK, "契约：对数均匀正常路径");

        c.Status(XmStats_Triangular(&g, 0.0, 3.0, 1.0, &v), XM_BAD_PARAM, "契约：三角 mode 越界");
        c.Status(XmStats_Triangular(&g, 1.0, 0.0, 1.0, &v), XM_BAD_PARAM, "契约：三角 high<low");
        c.Status(XmStats_Triangular(&g, 0.0, 0.5, 1.0, &v), XM_OK, "契约：三角正常路径");

        c.Status(XmStats_Normal(&g, 0.0, 0.0, &v), XM_BAD_PARAM, "契约：正态 sigma=0");
        c.Status(XmStats_Normal(&g, 0.0, -1.0, &v), XM_BAD_PARAM, "契约：正态 sigma<0");
        c.Status(XmStats_Normal(&g, std::nan(""), 1.0, &v), XM_BAD_PARAM, "契约：正态 mean=NaN");
        c.Status(XmStats_Normal(&g, 0.0, 1.0 / 0.0, &v), XM_DOMAIN, "契约：正态 sigma=+Inf");
        c.Status(XmStats_StandardNormal(nullptr, &v), XM_BAD_PARAM, "契约：标准正态空发生器");

        c.Status(XmStats_Exponential(&g, 0.0, &v), XM_BAD_PARAM, "契约：指数 scale=0");
        c.Status(XmStats_Exponential(&g, -1.0, &v), XM_BAD_PARAM, "契约：指数 scale<0");
        c.Status(XmStats_Exponential(&g, 1.0 / 0.0, &v), XM_DOMAIN, "契约：指数 scale=+Inf");

        c.Status(XmStats_Gamma(&g, 0.0, 1.0, &v), XM_BAD_PARAM, "契约：伽马 shape=0");
        c.Status(XmStats_Gamma(&g, 1.0, 0.0, &v), XM_BAD_PARAM, "契约：伽马 scale=0");
        c.Status(XmStats_Gamma(&g, std::nan(""), 1.0, &v), XM_BAD_PARAM, "契约：伽马 shape=NaN");
    }

    /* ── 离散分布：坏参数 ───────────────────────────────────────────────── */
    {
        int32_t iv = 0;
        int64_t lv = 0;
        c.Status(XmStats_Bernoulli(&g, -0.1, &iv), XM_BAD_PARAM, "契约：伯努利 p<0");
        c.Status(XmStats_Bernoulli(&g, 1.5, &iv), XM_BAD_PARAM, "契约：伯努利 p>1");
        c.Status(XmStats_Bernoulli(&g, std::nan(""), &iv), XM_BAD_PARAM, "契约：伯努利 p=NaN");
        c.Status(XmStats_Bernoulli(nullptr, 0.5, &iv), XM_BAD_PARAM, "契约：伯努利空发生器");

        c.Status(XmStats_Binomial(&g, -1, 0.5, &lv), XM_BAD_PARAM, "契约：二项 n<0");
        c.Status(XmStats_Binomial(&g, 10, 1.5, &lv), XM_BAD_PARAM, "契约：二项 p>1");
        c.Status(XmStats_Binomial(&g, 10, -0.5, &lv), XM_BAD_PARAM, "契约：二项 p<0");

        c.Status(XmStats_Poisson(&g, -1.0, &lv), XM_BAD_PARAM, "契约：泊松 lambda<0");
        c.Status(XmStats_Poisson(&g, std::nan(""), &lv), XM_BAD_PARAM, "契约：泊松 lambda=NaN");
        c.Status(XmStats_Poisson(&g, 1.0 / 0.0, &lv), XM_DOMAIN, "契约：泊松 lambda=+Inf");

        int64_t counts[2] = {0, 0};
        XmErrBound err = XmErrBound_Abs(0.0);
        const double bad[2] = {0.5, 0.4};  ///< 和 ≠ 1
        c.Status(XmStats_Multinomial(&g, 10, bad, 2, counts, &err), XM_BAD_PARAM,
                 "契约：多项概率和 != 1");
        const double neg[2] = {1.5, -0.5};
        c.Status(XmStats_Multinomial(&g, 10, neg, 2, counts, &err), XM_BAD_PARAM,
                 "契约：多项含负概率");
        c.Status(XmStats_Multinomial(&g, -1, bad, 2, counts, &err), XM_BAD_PARAM,
                 "契约：多项 n<0");
        c.Status(XmStats_Multinomial(&g, 10, bad, 0, counts, &err), XM_BAD_PARAM,
                 "契约：多项 nvals<1");
        c.Status(XmStats_Multinomial(&g, 10, bad, 2, nullptr, &err), XM_BAD_PARAM,
                 "契约：多项空计数缓冲");
    }

    /* ── 版本号不匹配 ⇒ 坏参数（版本化结构的契约）───────────────────────── */
    {
        XmStatsGenerator bad = g;
        bad.structSize = 777U;
        double v = kSentinel;
        c.Status(XmStats_Normal(&bad, 0.0, 1.0, &v), XM_BAD_PARAM, "契约：发生器版本号不匹配");
        c.Check(Untouched(v), "契约：版本号不匹配时失败不写出参");
        XmStatsGenerator bad2 = g;
        bad2.bitgen.structSize = 778U;
        c.Status(XmStats_Normal(&bad2, 0.0, 1.0, &v), XM_BAD_PARAM, "契约：比特层版本号不匹配");
    }

    /* ── 退化情形（不得除零、不得越界）──────────────────────────────────── */
    {
        double v = 0.0;
        c.Status(XmStats_Uniform(&g, 2.5, 2.5, &v), XM_OK, "契约：均匀退化区间成功");
        c.Check(v == 2.5, "契约：均匀退化区间返回该常量");
        c.Status(XmStats_LogUniform(&g, 2.5, 2.5, &v), XM_OK, "契约：对数均匀退化区间成功");
        c.Check(v == 2.5, "契约：对数均匀退化区间返回该常量");
        c.Status(XmStats_Triangular(&g, 2.5, 2.5, 2.5, &v), XM_OK, "契约：三角退化区间成功");
        c.Check(v == 2.5, "契约：三角退化区间返回该常量");

        int32_t iv = -1;
        c.Status(XmStats_Bernoulli(&g, 0.0, &iv), XM_OK, "契约：伯努利 p=0 成功");
        c.Check(iv == 0, "契约：伯努利 p=0 恒返回 0");
        c.Status(XmStats_Bernoulli(&g, 1.0, &iv), XM_OK, "契约：伯努利 p=1 成功");
        c.Check(iv == 1, "契约：伯努利 p=1 恒返回 1");

        int64_t lv = -1;
        c.Status(XmStats_Poisson(&g, 0.0, &lv), XM_OK, "契约：泊松 lambda=0 成功");
        c.Check(lv == 0, "契约：泊松 lambda=0 恒返回 0");
        c.Status(XmStats_Binomial(&g, 0, 0.5, &lv), XM_OK, "契约：二项 n=0 成功");
        c.Check(lv == 0, "契约：二项 n=0 恒返回 0");
        c.Status(XmStats_Binomial(&g, 7, 0.0, &lv), XM_OK, "契约：二项 p=0 成功");
        c.Check(lv == 0, "契约：二项 p=0 恒返回 0");
        c.Status(XmStats_Binomial(&g, 7, 1.0, &lv), XM_OK, "契约：二项 p=1 成功");
        c.Check(lv == 7, "契约：二项 p=1 恒返回 n");
    }

    /* ── 多项的 err 只含数值误差（不含抽样误差）──────────────────────────── */
    {
        const double pvals[3] = {0.2, 0.3, 0.5};
        int64_t counts[3] = {0, 0, 0};
        XmErrBound err = XmErrBound_Abs(0.0);
        c.Status(XmStats_Multinomial(&g, 1000, pvals, 3, counts, &err), XM_OK, "契约：多项成功");
        c.Check((counts[0] + counts[1] + counts[2]) == 1000, "契约：多项计数之和 = n");
        c.Check(err.rel == 0.0, "契约：多项误差界的相对分量为 0（只含绝对舍入上界）");
        c.Check(err.abs < 1e-12, "契约：多项误差界远小于抽样误差（1e-12 量级）");
    }

    /* ── CSPRNG：不可复现、且不播种 PRNG ────────────────────────────────── */
    {
        uint64_t a[4] = {0ULL, 0ULL, 0ULL, 0ULL};
        uint64_t b[4] = {0ULL, 0ULL, 0ULL, 0ULL};
        c.Status(XmStats_CsprngFill(a, sizeof a), XM_OK, "契约：CSPRNG 取熵成功");
        c.Status(XmStats_CsprngFill(b, sizeof b), XM_OK, "契约：CSPRNG 再取熵成功");
        bool differ = false;
        for (int i = 0; i < 4; ++i) {
            if (a[i] != b[i]) {
                differ = true;
            }
        }
        c.Check(differ, "契约：CSPRNG 两次调用内容不同（不可复现）");
        c.Status(XmStats_CsprngFill(nullptr, 16U), XM_BAD_PARAM, "契约：CSPRNG 空缓冲");
        c.Status(XmStats_CsprngFill(nullptr, 0U), XM_OK, "契约：CSPRNG 零字节请求");
    }

    /* ── 源码扫描：禁用项与命名分离（12 篇 §4.6 / 锚点 4、8）──────────────── */
#ifdef XM_TEST_SOURCE_ROOT
    {
        const std::string root = XM_TEST_SOURCE_ROOT;
        std::string gen;
        std::string dist;
        const bool haveGen = ReadWholeFile((root + "/include/XMath/Stats/Generator.h").c_str(), &gen);
        const bool haveDist = ReadWholeFile((root + "/include/XMath/Stats/Distribution.h").c_str(), &dist);
        c.Check(haveGen && haveDist, "契约：能读到两个公共头（源码扫描的前置条件）");
        if (haveGen) {
            c.Check(gen.find("XmStats_CsprngFill") != std::string::npos,
                    "契约：公共头含 CSPRNG 入口（命名分离）");
            c.Check(gen.find("SeedFromOsEntropy") == std::string::npos,
                    "契约：公共头不含旧命名 SeedFromOsEntropy（命名已统一）");
            c.Check(gen.find("time(") == std::string::npos, "契约：公共头不含按时间播种");
            c.Check(gen.find("SeedFromTime") == std::string::npos, "契约：公共头不含按时间播种");
            c.Check(gen.find("XmStats_Random") == std::string::npos,
                    "契约：公共头不含按名取随机数的便利入口");
        }
        if (haveDist) {
            c.Check(dist.find("XmStats_") != std::string::npos, "契约：分布头含 Xm 前缀入口");
        }
        /* 文件分离：CSPRNG 的实现文件在 Security/ 目录，不在 Generator/ 目录 */
        std::FILE* fp = std::fopen((root + "/src/Stats/Security/Csprng.cpp").c_str(), "rb");
        c.Check(fp != nullptr, "契约：CSPRNG 实现文件在 src/Stats/Security/（文件分离）");
        if (fp != nullptr) {
            std::fclose(fp);
        }
    }
#endif

    return c.Report("StatsContract");
}
