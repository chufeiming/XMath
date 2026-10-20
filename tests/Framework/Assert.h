/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Assert.h
 *  模块:   tests/Framework（自研轻量测试框架，零第三方依赖）
 *  职责:   断言语义统一——布尔/绝对容差/相对容差/状态码/ULP 五件套
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **数值断言强制注明容差来源（tolSrc 不可省、不可为空）**：数学库的失败
 *      绝大多数不是"算错了"，而是"用了多严的容差、依据是什么"。若容差来源靠
 *      调用方自觉填写，空字符串与随手写 "eps" 会让断言退化成"看起来很严"的
 *      橡皮图章。故本框架把 tolSrc 做成**没有默认值**的参数，并在其缺失/为空时
 *      **判失败**——纪律靠机制落实，不靠自觉。
 *
 *      **禁裸相等断言**：浮点没有"相等"这回事，Near/Rel/Ulp 三种数值断言按
 *      判据的严格程度分工：Near = 绝对容差（量级接近时用）、Rel = 相对容差
 *      （量级悬殊时用）、Ulp = 末位单位（要求位级一致时用）。
 *
 *      **负路径与正路径同权重**：Status 断言让"期望某个错误码"的用例同样计入
 *      断言总数——否则负路径用例会因"没测到东西"而从台账上消失。
 *
 *      **ULP 距离用 IEEE-754 单调映射**：直接比较位模式在跨零处会算错距离
 *      （+0 与 -0 的位模式差 1 位，但它们数值相等；正负数之间的位模式差也不
 *      等于 ULP 数）。单调映射把双精度排成一条单调序列，键值差即 ULP 距离。
 *------------------------------------------------------------------------------
 *  依赖:   <bit>/<cmath>/<cstdint>/<cstdio>、XMath/Core/Status.h、
 *          XMath/Core/Precision.h（NaN 判定走库内位型实现）
 *  导出:   xmt::UlpKey、xmt::UlpDistance、xmt::TolSrcOk、xmt::Tracker
 *  不变量: 任一断言入口对 asserts 恰 +1、失败时对 failed 恰 +1；
 *          容差来源缺失（tolSrc 为空）一律判失败；quiet 模式只影响打印不影响计数
 *  线程:   单线程（测试工具；内核线程纪律不适用）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/
#ifndef XMATH_TESTS_FRAMEWORK_ASSERT_H
#define XMATH_TESTS_FRAMEWORK_ASSERT_H

#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

namespace xmt {

/// 双精度的单调序键：把 IEEE-754 位模式映射到一条单调递增的无符号序列
/// @note -0 与 +0 的键相差 1（数值相等但序不同）；跨零的键差会很大，这是正确的
inline uint64_t UlpKey(double x)
{
    const uint64_t u = std::bit_cast<uint64_t>(x);
    if ((u & 0x8000000000000000ULL) != 0ULL) {
        return ~u;
    }
    return u | 0x8000000000000000ULL;
}

/// 两个实数之间的 ULP 距离（单调序键之差）
/// @note NaN 参与时返回 INT64_MAX（必判失败，不给"近似相等"的逃逸口）
/// @note NaN 判定走库内的位型实现（Xm_IsNaN），不用 std::isnan（03 篇 §5.2）
inline int64_t UlpDistance(double a, double b)
{
    if (Xm_IsNaN(a) || Xm_IsNaN(b)) {
        return INT64_MAX;
    }
    if (a == b) {
        return 0;
    }
    const uint64_t ka = UlpKey(a);
    const uint64_t kb = UlpKey(b);
    return static_cast<int64_t>((ka >= kb) ? (ka - kb) : (kb - ka));
}

/// 容差来源是否已注明（缺失即判失败——纪律靠机制落实）
inline bool TolSrcOk(const char* tolSrc)
{
    return (tolSrc != nullptr) && (tolSrc[0] != '\0');
}

/// 断言计数器（每个用例持有一个实例）
struct Tracker {
    int failed  = 0;  ///< 失败断言数
    int asserts = 0;  ///< 断言总数
    /// 静默模式：只计数不打印失败行
    /// 用途：框架/契约的**反向自检**（"这条断言必须失败"）若照常打印，会在
    /// 全绿的运行日志里混进 FAIL 行，读日志的人无法区分真失败与预期失败。
    bool quiet  = false;

    /// 布尔断言（what 为用例描述；失败打印并计数）
    void Check(bool cond, const char* what)
    {
        ++asserts;
        if (!cond) {
            ++failed;
            if (!quiet) {
                std::printf("FAIL: %s\n", what);
            }
        }
    }

    /// 绝对容差断言：|a-b| <= tol
    /// @param tolSrc 容差来源说明（**强制**：为空则本条判失败）
    void Near(const char* what, double a, double b, double tol, const char* tolSrc)
    {
        ++asserts;
        if (!TolSrcOk(tolSrc)) {
            ++failed;
            if (!quiet) {
                std::printf("FAIL: %s (容差来源未注明：tolSrc 缺失)\n", what);
            }
            return;
        }
        const double diff = std::fabs(a - b);
        if (!(diff <= tol)) {
            ++failed;
            if (!quiet) {
                std::printf("FAIL: %s (a=%.17g b=%.17g |a-b|=%.17g tol=%.17g tolSrc=%s)\n", what, a, b,
                            diff, tol, tolSrc);
            }
        }
    }

    /// 相对容差断言：|a-b| <= relTol * max(|a|,|b|)
    /// @param tolSrc 容差来源说明（**强制**：为空则本条判失败）
    void Rel(const char* what, double a, double b, double relTol, const char* tolSrc)
    {
        ++asserts;
        if (!TolSrcOk(tolSrc)) {
            ++failed;
            if (!quiet) {
                std::printf("FAIL: %s (容差来源未注明：tolSrc 缺失)\n", what);
            }
            return;
        }
        const double scale = std::fmax(std::fabs(a), std::fabs(b));
        const double diff = std::fabs(a - b);
        const double bound = relTol * scale;
        if (!(diff <= bound)) {
            ++failed;
            if (!quiet) {
                std::printf("FAIL: %s (a=%.17g b=%.17g |a-b|=%.17g bound=%.17g tolSrc=%s)\n", what, a,
                            b, diff, bound, tolSrc);
            }
        }
    }

    /// 状态码断言：负路径与正路径同权重
    void Status(XmStatus got, XmStatus expect, const char* what)
    {
        ++asserts;
        if (got != expect) {
            ++failed;
            if (!quiet) {
                std::printf("FAIL: %s (got=%d expect=%d)\n", what, static_cast<int>(got),
                            static_cast<int>(expect));
            }
        }
    }

    /// ULP 级断言：两值的末位距离不超过 ulps
    void Ulp(const char* what, double a, double b, double ulps)
    {
        ++asserts;
        const double dist = static_cast<double>(UlpDistance(a, b));
        if (!(dist <= ulps)) {
            ++failed;
            if (!quiet) {
                std::printf("FAIL: %s (a=%.17g b=%.17g ulpDist=%.0f maxUlp=%g)\n", what, a, b, dist,
                            ulps);
            }
        }
    }
};

} /* namespace xmt */

#endif /* XMATH_TESTS_FRAMEWORK_ASSERT_H */
