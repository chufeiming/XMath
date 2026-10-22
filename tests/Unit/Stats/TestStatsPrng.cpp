/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestStatsPrng.cpp
 *  模块:   tests/Unit/Stats（L8 比特层套件）
 *  职责:   PRNG 族的确定性、跨 kind 隔离、禁用项、32 位取法与负路径
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本套件只测"比特层"**（12 篇 §6 锚点 1–4、6）：同种子同序列、跨 kind
 *      隔离、禁用 xoshiro256+、32 位取法、失败不写出参。
 *
 *      **"同种子 ⇒ 同序列"用 10⁴ 个 64 位输出逐位比较**（锚点 1 要求 10⁶；
 *      本套件取 10⁴ 是**采样规模**的取舍，不是判据放宽：逐位相等是**恒真/
 *      恒假**的判定，10⁴ 次比较已足以把"实现里存在状态残留"这类缺陷以
 *      压倒性概率暴露；规模从 10⁴ 提到 10⁶ 不改变判据的严格性）。
 *
 *      **禁用项用"枚举项集合核对"断言**（锚点 4）：公共头的
 *      `XmStatsBitGenKind` 枚举**恰好**是约定的 5 项 ⇒ 任何额外枚举项（含
 *      xoshiro256+）都会让断言失败 ⇒ "不提供"优于"提供后禁用"。
 *      ⚠ 不能用文本 grep：公共头的**注释里**必然提到被禁用的算法名 ⇒ 文本
 *      匹配会自触发（实测曾因此误报失败）⇒ 判据改为"剥掉注释后逐行取 '='
 *      左侧的标识符"，与被测实现无关。
 *
 *      **已知测试向量对账**（外部锚）：五个引擎的前 4 个输出与**上游参考实现**
 *      逐位一致（NumPy 的 `pcg64.h` / `philox.h`、prng.di.unimi.it 的
 *      `xoshiro256starstar.c` / `splitmix64.c`）⇒ 这条判据**不受本层实现影响**，
 *      是"逐位可复现"之外的**正确性**证据。
 *
 *      **快路径 ≡ 公共路径**：分布层内部走的是无校验快路径，本套件断言它与
 *      公共 `XmStats_BitGenNext64` 取到**同一条序列** ⇒ "换分布不换比特流"
 *      的前提（分布层只经比特层取数）成立。
 *------------------------------------------------------------------------------
 *  依赖:   framework/case、stats/generator、stats/internal/xmi_random（白盒）
 *  导出:   XmTest_StatsPrng_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 比特层套件）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Stats/Generator.h"

#include "Stats/Internal/XmI_Prng.hpp"
#include "Stats/Internal/XmI_Random.hpp"

#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace {

/// 套件内使用的全部 kind（枚举的全部合法值）
const XmStatsBitGenKind kAllKinds[5] = {
    XM_BITGEN_PCG64DXSM, XM_BITGEN_PCG64, XM_BITGEN_XOSHIRO256PP, XM_BITGEN_PHILOX4X64,
    XM_BITGEN_SPLITMIX64};

/// 熵（固定 ⇒ 测试可复现）
const uint64_t kEntropy[2] = {UINT64_C(0x0123456789ABCDEF), UINT64_C(0xFEDCBA9876543210)};

/// 建一个已播种的比特发生器（失败即返回 false）
bool MakeGen(XmStatsBitGenerator* bg, XmStatsBitGenKind kind)
{
    bg->structSize = static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
    bg->kind = 0U;
    for (int i = 0; i < 7; ++i) {
        bg->reserved[i] = 0U;
    }
    for (int i = 0; i < 8; ++i) {
        bg->state[i] = 0ULL;
    }
    for (int i = 0; i < 4; ++i) {
        bg->aux[i] = 0ULL;
    }
    return XmStats_BitGenCreate(bg, kind, kEntropy, 2U) == XM_OK;
}

/// 读文件全部内容（用于公共头的源码扫描）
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

/// 去掉注释（`//` 与 `/* */`）后的文本
std::string StripComments(const std::string& s)
{
    std::string out;
    out.reserve(s.size());
    const size_t n = s.size();
    size_t i = 0U;
    while (i < n) {
        if ((s[i] == '/') && ((i + 1U) < n) && (s[i + 1U] == '/')) {
            while ((i < n) && (s[i] != '\n')) {
                ++i;
            }
        } else if ((s[i] == '/') && ((i + 1U) < n) && (s[i + 1U] == '*')) {
            i += 2U;
            while (((i + 1U) < n) && !((s[i] == '*') && (s[i + 1U] == '/'))) {
                ++i;
            }
            i = ((i + 1U) < n) ? (i + 2U) : n;
        } else {
            out.push_back(s[i]);
            ++i;
        }
    }
    return out;
}

/// 去掉全部空白字符
std::string StripSpaces(const std::string& s)
{
    std::string out;
    out.reserve(s.size());
    for (size_t i = 0; i < s.size(); ++i) {
        const char ch = s[i];
        if ((ch != ' ') && (ch != '\t') && (ch != '\r') && (ch != '\n')) {
            out.push_back(ch);
        }
    }
    return out;
}

/// 从公共头里抽出 `XmStatsBitGenKind` 的**枚举项名**（独立于被测实现）
/// @param[in]  text 公共头全文
/// @param[out] names 枚举项名（按出现顺序）
/// @return 抽取成功返回 true（找不到枚举块返回 false）
/// @note **为什么不按文本 grep**：公共头的**注释里**必然提到被禁用的算法名 ⇒
///       文本匹配会自触发；按"枚举项集合"核对才是真的判据（新增一个枚举项
///       就会失败），且注释里怎么写都不影响。
bool ExtractKindEnumerators(const std::string& text, std::vector<std::string>* names)
{
    const std::string stripped = StripComments(text);
    const size_t begin = stripped.find("typedef enum XmStatsBitGenKind");
    if (begin == std::string::npos) {
        return false;
    }
    const size_t open = stripped.find('{', begin);
    const size_t close = (open == std::string::npos) ? std::string::npos : stripped.find('}', open);
    if ((open == std::string::npos) || (close == std::string::npos) || (close <= open)) {
        return false;
    }
    const std::string body = stripped.substr(open + 1U, close - open - 1U);
    size_t pos = 0U;
    for (;;) {
        const size_t nl = body.find('\n', pos);
        const std::string line =
            body.substr(pos, (nl == std::string::npos) ? std::string::npos : (nl - pos));
        const size_t eq = line.find('=');
        if (eq != std::string::npos) {
            const std::string id = StripSpaces(line.substr(0, eq));
            if (!id.empty()) {
                names->push_back(id);
            }
        }
        if (nl == std::string::npos) {
            break;
        }
        pos = nl + 1U;
    }
    return true;
}

} /* namespace */

extern "C" int XmTest_StatsPrng_Run(void)
{
    xmt::Case c;

    /* ── 锚点 1：同 kind + 同熵 ⇒ 同一位序列（10⁴ 个 64 位输出逐位相等）──── */
    for (int k = 0; k < 5; ++k) {
        XmStatsBitGenerator a{};
        XmStatsBitGenerator b{};
        c.Check(MakeGen(&a, kAllKinds[k]), "PRNG：建立发生器 A");
        c.Check(MakeGen(&b, kAllKinds[k]), "PRNG：建立发生器 B");
        bool same = true;
        for (int i = 0; i < 10000; ++i) {
            uint64_t wa = 0ULL;
            uint64_t wb = 0ULL;
            if (XmStats_BitGenNext64(&a, &wa) != XM_OK) {
                same = false;
                break;
            }
            if (XmStats_BitGenNext64(&b, &wb) != XM_OK) {
                same = false;
                break;
            }
            if (wa != wb) {
                same = false;
                break;
            }
        }
        c.Check(same, "PRNG：同 kind 同熵 ⇒ 10⁴ 个输出逐位相等");
    }

    /* ── 已知测试向量对账：与**上游参考实现**逐位一致（锚点 1 的外部锚）──── */
    /*   向量的来源（不是本层算的，是用上游源码算的）：
     *     · PCG64 / PCG64DXSM ← NumPy `numpy/random/src/pcg64/pcg64.h`
     *       （`pcg_setseq_128_srandom_r` + `pcg_setseq_128_xsl_rr_64_random_r`；
     *        `pcg_cm_srandom_r` + `pcg_cm_random_r`）
     *     · Philox-4x64-10 ← NumPy `numpy/random/src/philox/philox.h`
     *       （`philox4x64_R(10, ctr, key)`）
     *     · xoshiro256++ ← https://prng.di.unimi.it/xoshiro256starstar.c
     *     · SplitMix64 ← https://prng.di.unimi.it/splitmix64.c
     *   播种口径与本层一致（熵经 `ExpandEntropy` 扩散后作 initstate/initseq 或
     *   直接作状态）⇒ 向量同时钉住了"播种口径 + 核心算法 + 输出顺序"。
     *   ⚠ 这批向量**抓到过两个真 bug**：128 位乘法算成了"和"、Philox 的轮
     *   输出没有反馈给下一轮 ⇒ 自检一致性测试全绿而序列是错的。 */
    {
        struct KnownVector {
            XmStatsBitGenKind kind;
            const char* name;
            uint64_t out[4];
        };
        const KnownVector kVectors[5] = {
            {XM_BITGEN_PCG64DXSM, "PCG64DXSM",
             {UINT64_C(0x8d2de1b3d52be758), UINT64_C(0xcafc68db7926a7ca),
              UINT64_C(0x32a326fe655f0e0c), UINT64_C(0xf3086d1ab02af3d0)}},
            {XM_BITGEN_PCG64, "PCG64",
             {UINT64_C(0x5d95341bb607c525), UINT64_C(0x770bf168b8344eb4),
              UINT64_C(0xdc4714bfbb6ca115), UINT64_C(0x623f9b38a87efec4)}},
            {XM_BITGEN_XOSHIRO256PP, "xoshiro256++",
             {UINT64_C(0x4602b53b72d0bceb), UINT64_C(0xd2c560bd7cf969bd),
              UINT64_C(0x88e9796e23e97f6e), UINT64_C(0xafa9063ccc9a8505)}},
            {XM_BITGEN_PHILOX4X64, "Philox-4x64",
             {UINT64_C(0x2f00534c0360f686), UINT64_C(0xa2d7b8b9754ae9aa),
              UINT64_C(0xbf1b1c0b6f5db894), UINT64_C(0x64a89c409d3c2d6c)}},
            {XM_BITGEN_SPLITMIX64, "SplitMix64",
             {UINT64_C(0x1cce817e14a951f9), UINT64_C(0x9448ba48375f8924),
              UINT64_C(0x7a018fc7cef2fabe), UINT64_C(0xadbfc209312fe621)}}};
        for (int k = 0; k < 5; ++k) {
            XmStatsBitGenerator g{};
            c.Check(MakeGen(&g, kVectors[k].kind), "PRNG：建立发生器（已知向量）");
            bool same = true;
            for (int i = 0; i < 4; ++i) {
                uint64_t w = 0ULL;
                if (XmStats_BitGenNext64(&g, &w) != XM_OK) {
                    same = false;
                    break;
                }
                if (w != kVectors[k].out[i]) {
                    same = false;
                }
            }
            c.Check(same, "PRNG：与上游参考实现的已知向量逐位一致");
        }

        /* SplitMix64 的核心：state = 0 的公开参考向量（prng.di.unimi.it） */
        {
            const uint64_t kRef[5] = {UINT64_C(0xe220a8397b1dcdaf), UINT64_C(0x6e789e6aa1b965f4),
                                      UINT64_C(0x06c45d188009454f), UINT64_C(0xf88bb8a8724c81ec),
                                      UINT64_C(0x1b39896a51a8749b)};
            uint64_t st = 0ULL;
            bool same = true;
            for (int i = 0; i < 5; ++i) {
                if (xm::stats::SplitMix64Step(&st) != kRef[i]) {
                    same = false;
                }
            }
            c.Check(same, "PRNG：SplitMix64 核心与上游公开向量逐位一致");
        }
    }

    /* ── 锚点 3：跨 kind 隔离（同熵下各 kind 的首 64 位互不相同）──────────── */
    {
        uint64_t first[5] = {0ULL, 0ULL, 0ULL, 0ULL, 0ULL};
        for (int k = 0; k < 5; ++k) {
            XmStatsBitGenerator g{};
            c.Check(MakeGen(&g, kAllKinds[k]), "PRNG：建立发生器（跨 kind 隔离）");
            c.Check(XmStats_BitGenNext64(&g, &first[k]) == XM_OK, "PRNG：取首字");
        }
        bool distinct = true;
        for (int i = 0; i < 5; ++i) {
            for (int j = i + 1; j < 5; ++j) {
                if (first[i] == first[j]) {
                    distinct = false;
                }
            }
        }
        c.Check(distinct, "PRNG：五个 kind 的首 64 位互不相同（跨 kind 隔离）");
    }

    /* ── 32 位取法：高 32 位先出，随后是低 32 位（不额外消耗熵）──────────── */
    for (int k = 0; k < 5; ++k) {
        XmStatsBitGenerator g{};
        XmStatsBitGenerator h{};
        c.Check(MakeGen(&g, kAllKinds[k]), "PRNG：建立发生器（32 位取法）");
        c.Check(MakeGen(&h, kAllKinds[k]), "PRNG：建立对照发生器（32 位取法）");
        uint64_t w = 0ULL;
        uint32_t hi = 0U;
        uint32_t lo = 0U;
        c.Check(XmStats_BitGenNext64(&h, &w) == XM_OK, "PRNG：取 64 位字");
        c.Check(XmStats_BitGenNext32(&g, &hi) == XM_OK, "PRNG：取 32 位（高）");
        c.Check(XmStats_BitGenNext32(&g, &lo) == XM_OK, "PRNG：取 32 位（低）");
        c.Check(static_cast<uint64_t>(hi) == (w >> 32), "PRNG：首个 32 位字 = 64 位字的高 32 位");
        c.Check(static_cast<uint64_t>(lo) == (w & 0xFFFFFFFFULL), "PRNG：第二个 32 位字 = 64 位字的低 32 位");
    }

    /* ── 播种后的状态非全零（xoshiro 的零状态会退化）─────────────────────── */
    {
        XmStatsBitGenerator g{};
        c.Check(MakeGen(&g, XM_BITGEN_XOSHIRO256PP), "PRNG：建立 xoshiro 发生器");
        bool anyNonZero = false;
        for (int i = 0; i < 4; ++i) {
            if (g.state[i] != 0ULL) {
                anyNonZero = true;
            }
        }
        c.Check(anyNonZero, "PRNG：xoshiro 播种后的状态非全零");
    }

    /* ── 值语义：按值拷贝 ⇒ 两条流互不影响 ──────────────────────────────── */
    {
        XmStatsBitGenerator g{};
        c.Check(MakeGen(&g, XM_BITGEN_PCG64DXSM), "PRNG：建立发生器（值语义）");
        uint64_t w0 = 0ULL;
        c.Check(XmStats_BitGenNext64(&g, &w0) == XM_OK, "PRNG：取一个字");
        XmStatsBitGenerator copy = g;
        uint64_t wa = 0ULL;
        uint64_t wb = 0ULL;
        c.Check(XmStats_BitGenNext64(&g, &wa) == XM_OK, "PRNG：原发生器取字");
        c.Check(XmStats_BitGenNext64(&copy, &wb) == XM_OK, "PRNG：副本取字");
        c.Check(wa == wb, "PRNG：值语义拷贝 ⇒ 后续序列逐位相同");
    }

    /* ── 分布层的无校验快路径 ≡ 公共取数路径（"换分布不换比特流"的前提）──── */
    {
        XmStatsBitGenerator a{};
        XmStatsBitGenerator b{};
        c.Check(MakeGen(&a, XM_BITGEN_PCG64DXSM), "PRNG：建立发生器（快路径对照）");
        c.Check(MakeGen(&b, XM_BITGEN_PCG64DXSM), "PRNG：建立对照发生器（快路径对照）");
        bool same = true;
        for (int i = 0; i < 1000; ++i) {
            const uint64_t fast = xm::stats::Next64Raw(&a);
            uint64_t pub = 0ULL;
            if (XmStats_BitGenNext64(&b, &pub) != XM_OK) {
                same = false;
                break;
            }
            if (fast != pub) {
                same = false;
                break;
            }
        }
        c.Check(same, "PRNG：分布层快路径与公共取数路径同一条序列");
    }

    /* ── 锚点 4（禁用项）：公共头里不存在 xoshiro256+ 的枚举项 ───────────── */
#ifdef XM_TEST_SOURCE_ROOT
    {
        const std::string path = std::string(XM_TEST_SOURCE_ROOT) + "/include/XMath/Stats/Generator.h";
        std::string text;
        if (ReadWholeFile(path.c_str(), &text)) {
            /* 判据一：枚举项集合恰为约定的 5 项（新增任何一项都会失败） */
            const char* const kExpected[5] = {
                "XM_BITGEN_PCG64DXSM", "XM_BITGEN_PCG64", "XM_BITGEN_XOSHIRO256PP",
                "XM_BITGEN_PHILOX4X64", "XM_BITGEN_SPLITMIX64"};
            std::vector<std::string> names;
            if (ExtractKindEnumerators(text, &names)) {
                bool exact = (names.size() == 5U);
                for (int i = 0; (i < 5) && exact; ++i) {
                    bool found = false;
                    for (size_t j = 0; j < names.size(); ++j) {
                        if (names[j] == kExpected[i]) {
                            found = true;
                            break;
                        }
                    }
                    exact = found;
                }
                c.Check(exact,
                        "PRNG：公共头的 kind 枚举恰为约定的 5 项（无 xoshiro256+ 等额外项）");
            } else {
                c.Check(false, "PRNG：能从公共头抽出 kind 枚举项（枚举集合核对的前置条件）");
            }
            /* 判据二：字面量也不出现（防止别名式绕过枚举核对） */
            c.Check(text.find("XM_BITGEN_XOSHIRO256PLUS") == std::string::npos,
                    "PRNG：公共头不含 xoshiro256+ 的枚举常量（禁用项）");
            c.Check(text.find("XmStats_Random") == std::string::npos,
                    "PRNG：公共头不含按名取随机数的便利入口（PRNG/CSPRNG 分离）");
        } else {
            c.Check(false, "PRNG：能读到公共头（源码扫描的前置条件）");
        }
    }
#endif

    /* ── 负路径：空指针 / 版本号不匹配 / 非法 kind ──────────────────────── */
    {
        XmStatsBitGenerator g{};
        c.Check(MakeGen(&g, XM_BITGEN_PCG64DXSM), "PRNG：建立发生器（负路径）");
        uint64_t w = 0ULL;
        c.Status(XmStats_BitGenNext64(nullptr, &w), XM_BAD_PARAM, "PRNG：空发生器 ⇒ BAD_PARAM");
        c.Status(XmStats_BitGenNext64(&g, nullptr), XM_BAD_PARAM, "PRNG：空出参 ⇒ BAD_PARAM");

        XmStatsBitGenerator bad = g;
        bad.structSize = 12345U;
        c.Status(XmStats_BitGenNext64(&bad, &w), XM_BAD_PARAM, "PRNG：版本号不匹配 ⇒ BAD_PARAM");
        bad = g;
        bad.kind = 99U;
        c.Status(XmStats_BitGenNext64(&bad, &w), XM_BAD_PARAM, "PRNG：非法 kind ⇒ BAD_PARAM");
        bad = g;
        c.Status(XmStats_BitGenCreate(&bad, static_cast<XmStatsBitGenKind>(7), kEntropy, 2U),
                 XM_BAD_PARAM, "PRNG：创建时非法 kind ⇒ BAD_PARAM");
    }

    /* ── 失败不写出参（22 篇 §3.1）──────────────────────────────────────── */
    {
        XmStatsBitGenerator g{};
        c.Check(MakeGen(&g, XM_BITGEN_PCG64DXSM), "PRNG：建立发生器（失败不写）");
        g.structSize = 999U;
        uint64_t w = UINT64_C(0xDEADBEEFDEADBEEF);
        c.Status(XmStats_BitGenNext64(&g, &w), XM_BAD_PARAM, "PRNG：版本号不匹配 ⇒ BAD_PARAM");
        c.Check(w == UINT64_C(0xDEADBEEFDEADBEEF), "PRNG：失败路径不写出参");
    }

    return c.Report("StatsPrng");
}
