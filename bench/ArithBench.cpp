/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ArithBench.cpp
 *  模块:   bench（基准 harness） / arith（L0-Arith 任意精度基准）
 *  职责:   B-20 的黄金基准：大整数算术 + 整数加乘的溢出检测路径
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **能力边界必须先探、后测**：18 篇 §2 的 B-20 写的是"任意精度算术
 *      （**GMP 后端** 64/256/1024 位）"，但本仓**零强制外部依赖** ⇒ 默认构型
 *      没有 GMP ⇒ 用的是**内置回退**，其幅值上限是 **64 位**
 *      （`XmBigInt_MaxBits` 报 64；`src/Arith/Internal/Types.hpp` 的
 *      `kXmIBigIntMaxBits = 64`）。故本基准：
 *      · 64 位以内：**真测**（加法用 63 位操作数 ⇒ 和仍装得下；乘法用 32 位
 *        操作数 ⇒ 积为 64 位）；
 *      · 256 / 1024 位：**构造即被拒**（`XmBigInt_FromStr` 返回
 *        `XM_UNSUPPORTED`）⇒ **不出读数**，只登记说明行（**不伪造**）。
 *      待 GMP 后端编译进来后，本文件按同一口径自动补上 256/1024 位的读数。
 *
 *      **结果句柄的释放计入耗时**：本层的算术入口**每次调用都新分配一个结果
 *      句柄**（调用方拥有、须 `XmBigInt_Release`）⇒ 分配与释放是**真实调用成本**
 *      的一部分 ⇒ 计入测量（不藏起来）。这也正是"零依赖内置后端"的真实代价。
 *
 *      **入参逐次不同**：操作数对在计时区间外预建 64 组并循环取用 ⇒ 优化器
 *      无法把调用整体外提（否则测到的是"算一次"的假读数）。
 *
 *      **整数加乘的溢出检测路径**是 18 篇 §3 的 L0-Arith 微基准锚点 ⇒ 一并测，
 *      但按 §3 的口径它**不进黄金基准集** ⇒ 走注释行（读数保留、不参与回退比）。
 *------------------------------------------------------------------------------
 *  依赖:   bench/BenchHarness.h、bench/BenchSuites.h、XMath/Arith/BigInt.h（L0-Arith）
 *  导出:   xmbench::runArithBench
 *  不变量: ① stdout 无输出；② 无文件作用域可变状态；③ 超出能力边界的位宽不出读数
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（B-20 黄金基准）
 *============================================================================*/

#include "XMath/Arith/BigInt.h"

#include "BenchHarness.h"
#include "BenchSuites.h"

#include <cstdint>
#include <string>
#include <vector>

namespace xmbench {
namespace {

/// 操作数对的组数（计时区间外预建；逐次取不同组 ⇒ 防外提）
constexpr size_t kOperandPairs = 64;

/// 生成指定位宽的十六进制串（首字符给定位宽的量级）
std::string makeHex(int32_t bits, uint64_t seed, char topDigit)
{
    const size_t digits = static_cast<size_t>((bits + 3) / 4);
    std::string s(digits, '0');
    Rng rng(seed);
    for (size_t i = 0; i < digits; ++i) {
        const size_t d = static_cast<size_t>(rng.next() % 16ULL);
        s[i] = "0123456789ABCDEF"[d];
    }
    s[0] = topDigit;
    return s;
}

/// 预建若干组操作数对（成功返回 true）
bool buildPairs(const std::string& hexA, const std::string& hexB, std::vector<XmBigInt>& as,
                std::vector<XmBigInt>& bs)
{
    as.clear();
    bs.clear();
    for (size_t i = 0; i < kOperandPairs; ++i) {
        XmBigInt a = nullptr;
        XmBigInt b = nullptr;
        if (XmBigInt_FromStr(hexA.c_str(), 16, &a) != XM_OK) {
            return false;
        }
        if (XmBigInt_FromStr(hexB.c_str(), 16, &b) != XM_OK) {
            XmBigInt_Release(a);
            return false;
        }
        as.push_back(a);
        bs.push_back(b);
    }
    return true;
}

/// 释放预建的操作数对
void releasePairs(std::vector<XmBigInt>& as, std::vector<XmBigInt>& bs)
{
    for (XmBigInt v : as) {
        XmBigInt_Release(v);
    }
    for (XmBigInt v : bs) {
        XmBigInt_Release(v);
    }
    as.clear();
    bs.clear();
}

/// 大整数加法：测量加法路径并产出完整读数
/// @return false ⇒ 有调用失败 ⇒ 不产出读数
bool measureAdd(const std::vector<XmBigInt>& as, const std::vector<XmBigInt>& bs, BenchReading& rd)
{
    Sink sink;
    int64_t bad = 0;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            const size_t k = static_cast<size_t>(i) & (kOperandPairs - 1);
            XmBigInt out = nullptr;
            const XmStatus st = XmBigInt_Add(as[k], bs[k], &out);
            if (st != XM_OK) {
                ++bad;
                continue;
            }
            sink.add(1.0);
            XmBigInt_Release(out);
        }
    };
    rd = bestPerOpNs(fn);
    return bad == 0;
}

/// 大整数乘法：测量乘法路径并产出完整读数
/// @return false ⇒ 有调用失败 ⇒ 不产出读数
bool measureMul(const std::vector<XmBigInt>& as, const std::vector<XmBigInt>& bs, BenchReading& rd)
{
    Sink sink;
    int64_t bad = 0;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            const size_t k = static_cast<size_t>(i) & (kOperandPairs - 1);
            XmBigInt out = nullptr;
            const XmStatus st = XmBigInt_Mul(as[k], bs[k], &out);
            if (st != XM_OK) {
                ++bad;
                continue;
            }
            sink.add(1.0);
            XmBigInt_Release(out);
        }
    };
    rd = bestPerOpNs(fn);
    return bad == 0;
}

/// 在给定位宽上测一次加法
/// @return false ⇒ 该位宽在本构型**不可表示**（或运算失败）⇒ 不产出读数
bool measureAddAt(int32_t bits, uint64_t seed, const char* suite, Report& rep)
{
    const char top = ((bits % 4) == 0) ? '8' : '7';
    std::vector<XmBigInt> as;
    std::vector<XmBigInt> bs;
    const std::string ha = makeHex(bits, seed, top);
    const std::string hb = makeHex(bits, seed + 1ULL, top);
    if (!buildPairs(ha, hb, as, bs)) {
        return false;
    }
    BenchReading rd;
    const bool ok = measureAdd(as, bs, rd);
    releasePairs(as, bs);
    if (!ok) {
        return false;
    }
    rep.addTime("B-20", suite, rd);
    return true;
}

/// 在给定位宽上测一次乘法（操作数取一半位宽 ⇒ 积仍在能力边界内）
bool measureMulAt(int32_t bits, uint64_t seed, const char* suite, Report& rep)
{
    const int32_t half = (bits / 2 / 4) * 4;
    if (half < 4) {
        return false;
    }
    const char top = '8';
    std::vector<XmBigInt> as;
    std::vector<XmBigInt> bs;
    const std::string ha = makeHex(half, seed, top);
    const std::string hb = makeHex(half, seed + 1ULL, top);
    if (!buildPairs(ha, hb, as, bs)) {
        return false;
    }
    BenchReading rd;
    const bool ok = measureMul(as, bs, rd);
    releasePairs(as, bs);
    if (!ok) {
        return false;
    }
    rep.addTime("B-20", suite, rd);
    return true;
}

}  // namespace

void runArithBench(Report& rep)
{
    /* ① 能力边界（先探后测：超出边界的位宽不产出读数） */
    int32_t maxBits = 0;
    if (XmBigInt_MaxBits(&maxBits) != XM_OK) {
        rep.addNote("B-20：**能力探测失败**（XmBigInt_MaxBits 返回非 XM_OK）⇒ 未出读数");
        return;
    }
    rep.addMetric("B-20", "backend_max_bits", static_cast<double>(maxBits), "count");

    /* ② 大整数加法（63 位操作数 ⇒ 和仍装得进 64 位幅值） */
    if (!measureAddAt(63, 0x2a20c001ULL, "add_63bit", rep)) {
        rep.addNote("B-20 add_63bit：本构型不可表示或运算失败（幅值上限 " +
                    std::to_string(maxBits) + " 位）⇒ 未出读数");
    }

    /* ③ 大整数乘法（32 位操作数 ⇒ 积为 64 位，仍在能力边界内） */
    if (!measureMulAt(64, 0x2a20c003ULL, "mul_32bit", rep)) {
        rep.addNote("B-20 mul_32bit：本构型不可表示或运算失败 ⇒ 未出读数");
    }

    /* ④ 256 / 1024 位：构造即被拒（内置后端幅值上限 64 位）⇒ 不出读数 */
    {
        const int32_t widths[2] = {256, 1024};
        for (const int32_t w : widths) {
            const std::string suite = "add_" + std::to_string(w) + "bit";
            if (measureAddAt(w, 0x2a20c005ULL, suite.c_str(), rep)) {
                continue;
            }
            rep.addNote("B-20 " + std::to_string(w) +
                        " 位：**本构型不可表示**（内置后端幅值上限 " +
                        std::to_string(maxBits) +
                        " 位；构造返回 XM_UNSUPPORTED）⇒ 未出读数（待 GMP 后端编译进来后补测）");
        }
    }

    /* ⑤ 整数加乘的溢出检测路径（18 篇 §3 的 L0-Arith 微基准锚点） */
    {
        Sink sink;
        int64_t bad = 0;
        auto fn = [&](int64_t iters) {
            for (int64_t i = 0; i < iters; ++i) {
                const int64_t a = static_cast<int64_t>(i) * 2654435761LL;
                const int64_t b = static_cast<int64_t>(i) + 7LL;
                int64_t out = 0;
                if (XmArith_AddI64(a, b, &out) != XM_OK) {
                    ++bad;
                }
                sink.add(static_cast<double>(out));
            }
        };
        const BenchReading rd = bestPerOpNs(fn);
        if (bad == 0) {
            rep.addMetric("B-20", "checked_add_i64", rd, "ns");
        } else {
            rep.addNote("B-20 checked_add_i64：调用失败 ⇒ 未出读数");
        }
    }
    {
        Sink sink;
        int64_t bad = 0;
        auto fn = [&](int64_t iters) {
            for (int64_t i = 0; i < iters; ++i) {
                const int64_t a = static_cast<int64_t>(i) * 31LL;
                const int64_t b = static_cast<int64_t>(i) + 3LL;
                int64_t out = 0;
                if (XmArith_MulI64(a, b, &out) != XM_OK) {
                    ++bad;
                }
                sink.add(static_cast<double>(out));
            }
        };
        const BenchReading rd = bestPerOpNs(fn);
        if (bad == 0) {
            rep.addMetric("B-20", "checked_mul_i64", rd, "ns");
        } else {
            rep.addNote("B-20 checked_mul_i64：调用失败 ⇒ 未出读数");
        }
    }
}

}  // namespace xmbench
