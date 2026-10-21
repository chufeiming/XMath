/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestPrecision.cpp
 *  模块:   tests/Unit/Base（精度策略契约用例）
 *  职责:   NaN/Inf 判别、溢出与失效策略、可判定性状态、两段式溢出写需求数
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **NaN 输入判坏参数、运算产生的 NaN 判数值失效，二者不得混同**（Precision.h
 *      盒式头 R14）：本文件把两条路径**分别**用例会——只测其中一条，另一条被
 *      混改时不会被发现。
 *
 *      **两段式溢出必须写需求数**（Status.h 盒式头 R2）：溢出是调用方扩容的唯一
 *      依据，需求数不写则两段式退化，故实测其值。
 *
 *      **框架自检用独立探针**：本框架"NaN 不得通过数值断言""容差来源缺失必须
 *      判失败"这类性质，若直接在主台账上验证会把套件判红。故另起一个探针
 *      Tracker，验证其计数与失败数，再由主台账断言探针 behaved 如预期。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、全部公共头
 *  导出:   XmTest_Precision_Run
 *  不变量: 本套件全绿 ⇒ 精度契约按 Precision.h 声明生效
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/

#include "XMath/Core/Class.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <cmath>
#include <limits>

#include "Framework/Assert.h"
#include "Framework/Case.h"

int XmTest_Precision_Run(void)
{
    xmt::Case c;

    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();

    /* ── 输入侧：NaN 判坏参数（通用守卫）；±Inf 放行，由定义域分判 ── */
    c.Status(Xm_CheckNaNInput(nan), XM_BAD_PARAM, "NaN 输入判坏参数");
    c.Status(Xm_CheckNaNInput(-nan), XM_BAD_PARAM, "负 NaN 输入同样判坏参数");
    c.Status(Xm_CheckNaNInput(inf), XM_OK, "+Inf 在通用守卫下放行（依定义域而定）");
    c.Status(Xm_CheckNaNInput(-inf), XM_OK, "-Inf 在通用守卫下放行");
    c.Status(Xm_CheckNaNInput(0.0), XM_OK, "零是合法输入");
    c.Status(Xm_CheckNaNInput(1.0), XM_OK, "有限输入通过");
    /* 定义域排除 ±Inf 的函数用严格守卫：±Inf 判值域外 */
    c.Status(Xm_CheckFiniteInput(nan), XM_BAD_PARAM, "严格守卫：NaN 判坏参数");
    c.Status(Xm_CheckFiniteInput(inf), XM_DOMAIN, "严格守卫：+Inf 判值域外");
    c.Status(Xm_CheckFiniteInput(-inf), XM_DOMAIN, "严格守卫：-Inf 判值域外");
    c.Status(Xm_CheckFiniteInput(1.0), XM_OK, "严格守卫：有限输入通过");
    c.Check(Xm_CheckNaNInput(nan) != Xm_CheckFiniteInput(inf),
            "NaN 与 Inf 的错误码不得相同（不得混同）");

    /* ── 结果侧：运算产生的非有限结果判数值失效 ── */
    c.Status(Xm_CheckResult(nan), XM_NUMERIC, "运算产生的 NaN 判数值失效");
    c.Status(Xm_CheckResult(inf), XM_NUMERIC, "运算产生的 Inf（溢出）判数值失效");
    c.Status(Xm_CheckResult(1.0), XM_OK, "有限结果通过");
    /* 下溢到 0 是正常结果，不报错（03 篇 §5.1） */
    c.Status(Xm_CheckResult(0.0), XM_OK, "下溢到 0 是正常结果");
    c.Check(Xm_CheckResult(nan) != Xm_CheckNaNInput(nan),
            "运算产生的 NaN 与 NaN 输入的错误码不得相同（不得混同）");

    /* ── 谓词一致性 ── */
    c.Check(Xm_IsNaN(nan), "NaN 判定");
    c.Check(!Xm_IsNaN(1.0), "有限值不判 NaN");
    c.Check(Xm_IsInf(inf), "+Inf 判定");
    c.Check(Xm_IsInf(-inf), "-Inf 判定");
    c.Check(!Xm_IsInf(nan), "NaN 不判 Inf");
    c.Check(!Xm_IsInf(1.0), "有限值不判 Inf");
    c.Check(Xm_IsFinite(1.0), "有限值判定");
    c.Check(!Xm_IsFinite(nan), "NaN 不判有限");
    c.Check(!Xm_IsFinite(inf), "Inf 不判有限");
    c.Check(Xm_Signbit(-1.0), "负数符号位");
    c.Check(!Xm_Signbit(1.0), "正数符号位");
    c.Check(Xm_Signbit(-0.0), "负零符号位");
    c.Check(!Xm_Signbit(0.0), "正零符号位");

    /* ── ULP 语义 ── */
    c.Ulp("1.0 处的 ULP 大小 = 机器精度", Xm_UlpSize(1.0), XM_REAL_EPSILON, 1.0);
    c.Ulp("ULP 大小跨二进制边界为 2 倍关系", Xm_UlpSize(1.0), 2.0 * Xm_UlpSize(0.5), 1.0);
    c.Ulp("零处的 ULP = 最小非正规数", Xm_UlpSize(0.0),
          std::numeric_limits<double>::denorm_min(), 1.0);

    /* ── 次正规区的 ULP（2026-10-21 修：此前 ldexp 下溢成 0 ⇒ 误差界谎称"精确"）── */
    const double dmin = std::numeric_limits<double>::denorm_min();
    c.Check(Xm_UlpSize(dmin) == dmin, "次正规最小值的 ULP = 最小非正规数");
    c.Check(Xm_UlpSize(-dmin) == dmin, "负次正规最小值的 ULP 同值（只看量级不看符号）");
    c.Check(Xm_UlpSize(dmin * 1024.0) == dmin, "次正规区中段的 ULP 仍是 2^-1074");
    c.Check(Xm_UlpSize(std::numeric_limits<double>::min()) == dmin,
            "最小正规数的 ULP = 2^-1074（与次正规区衔接，无跳变）");
    c.Check(Xm_UlpSize(1.0e-300) > 0.0, "极小但正规的数：ULP 不得为 0");
    c.Check(0.5 * Xm_UlpSize(dmin) == 0.0,
            "次正规区的半 ULP = 2^-1075 **不可表示** ⇒ 直接乘 0.5 会下溢成 0（这是事实，不是缺陷）");
    c.Check(Xm_UlpHalf(dmin) == dmin,
            "Xm_UlpHalf 在次正规区退回整 ULP（可表示的最小非零上界）");
    c.Check(Xm_UlpHalf(1.0) == 0.5 * Xm_UlpSize(1.0),
            "Xm_UlpHalf 在正常量级 = 半 ULP");
    c.Check(Xm_UlpHalf(dmin) > 0.0,
            "Xm_UlpHalf 在次正规区不得为 0（否则误差界谎称精确）");
    c.Check(Xm_UlpHalf(0.0) > 0.0, "Xm_UlpHalf(0) 不得为 0");

    /* ── 误差界（双分量，先验） ── */
    const XmErrBound absOnly = XmErrBound_Abs(1.0e-12);
    c.Near("绝对误差界分量", absOnly.abs, 1.0e-12, 0.0, "构造值本身");
    c.Near("相对误差界分量为零", absOnly.rel, 0.0, 0.0, "构造值本身");
    const XmErrBound relOnly = XmErrBound_Rel(2.0e-15);
    c.Near("相对误差界分量", relOnly.rel, 2.0e-15, 0.0, "构造值本身");
    c.Near("绝对误差界分量为零", relOnly.abs, 0.0, 0.0, "构造值本身");
    const XmErrBound merged = XmErrBound_Merge(absOnly, relOnly);
    c.Near("合并后绝对分量为和", merged.abs, 1.0e-12, 0.0, "构造值本身");
    c.Near("合并后相对分量为和", merged.rel, 2.0e-15, 0.0, "构造值本身");

    /* ── 可判定性状态与编译期封顶 ── */
    c.Check(static_cast<int32_t>(XM_CERT_EXACT) == 0, "EXACT 取值");
    c.Check(static_cast<int32_t>(XM_CERT_BOUNDED) == 1, "BOUNDED 取值");
    c.Check(static_cast<int32_t>(XM_CERT_UNVERIFIED) == 2, "UNVERIFIED 取值");
    c.Check(static_cast<int32_t>(XM_CERT_INCONCLUSIVE) == 3, "INCONCLUSIVE 取值");
    c.Check(XmCert_Allowed(XM_CERT_EXACT), "EXACT 始终可声明");
    c.Check(XmCert_Allowed(XM_CERT_UNVERIFIED), "UNVERIFIED 始终可声明");
    c.Check(XmCert_Allowed(XM_CERT_INCONCLUSIVE), "INCONCLUSIVE 始终可声明");
    c.Check(XmCert_Allowed(XM_CERT_BOUNDED) == (XM_CERT_ALLOW_BOUNDED != 0),
            "BOUNDED 的可声明性由编译期浮点策略封顶");
    c.Check((XM_FP_FAST == 0) || (XM_CERT_ALLOW_BOUNDED == 0),
            "快速浮点模式必须封顶 BOUNDED 认证");

    /* ── 精度分档 traits（编译期常量） ── */
    c.Near("double 机器精度", XmRealTraits<double>::kEpsilon, DBL_EPSILON, 0.0, "与 <cfloat> 同源");
    c.Near("float 机器精度", XmRealTraits<float>::kEpsilon, FLT_EPSILON, 0.0, "与 <cfloat> 同源");
    c.Check(XmRealTraits<double>::kDigits > XmRealTraits<float>::kDigits,
            "double 有效位数多于 float");
    c.Check(XmRealTraits<long double>::kDigits >= XmRealTraits<double>::kDigits,
            "long double 有效位数不小于 double");
    c.Check(sizeof(XmRealL) >= sizeof(XmReal), "L 档至少不窄于 f64 档");

    /* ── 两段式溢出必须写需求数（Status.h 盒式头 R2） ── */
    XmClass buf[2];
    int32_t n = 0;
    c.Status(XmClass_List(buf, 2, &n), XM_OVERFLOW, "两段式容量不足判溢出");
    c.Check(n == XM_CLASS_COUNT, "溢出必须写入需求数");
    c.Check(n > 2, "需求数必须大于调用方给的容量（否则扩容无从下手）");

    /* ── 框架自检（用独立探针，避免把套件判红） ── */
    xmt::Tracker probe;
    probe.quiet = true; /* 预期失败不打印：否则全绿日志里会混进 FAIL 行 */
    probe.Near("自检：NaN 不得通过绝对容差断言", nan, 1.0, 1.0, "自检用例");
    probe.Near("自检：容差来源缺失必须判失败", 1.0, 1.0, 1.0, "");
    probe.Ulp("自检：远离的两个值不得通过 ULP 断言", 1.0, 2.0, 1.0);
    c.Check(probe.asserts == 3, "探针断言计数为 3");
    c.Check(probe.failed == 3, "三条自检用例都必须被判失败");

    return c.Report("Precision");
}
