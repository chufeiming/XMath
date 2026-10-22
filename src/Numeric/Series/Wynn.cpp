/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Wynn.cpp
 *  模块:   numeric（L6 数值方法） / series（Wynn ε 外推）
 *  职责:   Wynn ε（Shanks）外推：级数偏和的外推、稳定性回代检验与残差
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 ε 算法按列滚动，不留整张表**：第 k 层只用第 k−1 与 k−2 层 ⇒ 两块
 *      缓冲滚动即可（O(M) 空间）；O(M²) 时间是 ε 算法的固有代价。
 *
 *      **R2 外推必须回代检验**：ε 算法在病态输入上会「越外推越离谱」⇒ 外推
 *      值必须与相邻外推值的收敛趋势比对：若相邻两次外推的差**变大**（不是变小）
 *      ⇒ 判为发散 ⇒ 退回未外推的偏和，并把差异计入 `errEstimateAbs`
 *      （10 篇 §4.1 第 4 条、§4.8 的风险列）。
 *
 *      **R3 退化分母必须停表而不是继续**：ε 的分母 `ε_{k−1}^{(n+1)} − ε_{k−1}^{(n)}`
 *      接近 0 时，新列的量级会爆炸 ⇒ 该层及以后不可信 ⇒ 停在最后一列可用的
 *      外推值；若退化发生在**第 1 层**且分母恰为 0（偏和已停止变化 ⇒ 级数在
 *      求值范围内终止）⇒ 退回偏和并成功返回；其它退化 ⇒ `XM_CONVERGENCE`
 *      （不写结果）。
 *
 *      **R4 外推结果不是上界**：Shanks 余项依赖解析性假设 ⇒ `err` 只含 E1
 *      舍入量级，外推残差走 `errEstimateAbs`，`cert` 恒为 UNVERIFIED。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/series、numeric/internal/XmI_Numeric.h
 *  导出:   XmNumeric_SeriesWynn
 *  不变量: 成功时 result->err.abs 恒为有限非负值；result->cert 恒为
 *          XM_CERT_UNVERIFIED；失败时 result 不被改写
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O606：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：加项数上界判红（四块
 *                      maxTerms 元工作区 ⇒ 分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上，
 *                      25 篇 §3）
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_SEGMENTS（唯一公共定义点 numeric/chebyshev）
 *                      ⇒ 只留一份数字；并按裁定二订正「分配失败不可达」措辞；
 *                      `GammaK` 的倍数改在**实数**上算（免 `4 * maxTerms` 整型溢出 UB）
 *============================================================================*/

#include "XMath/Numeric/Series.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"


namespace {

using xm::numeric::GammaK;

/// 退化分母的相对阈值（分母小于相邻量级的这个倍数 ⇒ 该层不可信）
constexpr double kDegenerateRel = 1.0e-14;

} /* namespace */

XmStatus XmNumeric_SeriesWynn(const XmNumericSeriesCtx* ctx, int64_t maxTerms,
                               XmSeriesResult* result)
{
    if ((ctx == nullptr) || (result == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (ctx->structSize != static_cast<uint32_t>(sizeof(XmNumericSeriesCtx))) {
        return XM_BAD_PARAM;
    }
    if (result->structSize != static_cast<uint32_t>(sizeof(XmSeriesResult))) {
        return XM_BAD_PARAM;
    }
    if ((ctx->term == nullptr) || (maxTerms < 1)) {
        return XM_BAD_PARAM;
    }
    /* D-45 ①「有界分配」：本后端有四块 maxTerms 元的工作区（项、ε 表三列）⇒
     * 上界先判红 ⇒ 分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上（25 篇 §3：分配失败必须
     * 被处理，XM_OOM 是正常返回码）。 */
    if (maxTerms > XM_NUMERIC_MAX_SEGMENTS) {
        return XM_BAD_PARAM;
    }

    /* ── 求值偏和 ── */
    std::vector<double> terms(static_cast<size_t>(maxTerms), 0.0);
    double partial = 0.0;
    double absSum = 0.0;
    for (int64_t k = 0; k < maxTerms; ++k) {
        double t = 0.0;
        const XmStatus st = ctx->term(k, ctx->userData, &t);
        if (st != XM_OK) {
            return st;
        }
        if (!Xm_IsFinite(t)) {
            return XM_NUMERIC;
        }
        terms[static_cast<size_t>(k)] = t;
        partial += t;
        absSum += std::fabs(t);
    }

    double value = partial;
    double estimate = 0.0;
    int64_t extrapLevels = 0;
    double estCur = 0.0;
    double estPrev = 0.0;
    double estPrev2 = 0.0;
    bool haveEst = false;
    bool havePrev = false;
    bool havePrev2 = false;
    int64_t badLevel = 0;   /* 退化发生的层（0 = 未退化） */
    int64_t badPos = 0;     /* 退化发生的位置 */

    {
        /* ── ε 表（滚动两列） ── */
        std::vector<double> prevPrev(static_cast<size_t>(maxTerms), 0.0); /* ε_{−1} */
        std::vector<double> prev(static_cast<size_t>(maxTerms), 0.0);      /* ε_0 = 偏和 */
        std::vector<double> cur(static_cast<size_t>(maxTerms), 0.0);
        double running = 0.0;
        for (int64_t n = 0; n < maxTerms; ++n) {
            running += terms[static_cast<size_t>(n)];
            prev[static_cast<size_t>(n)] = running;
        }
        for (int64_t k = 1; k < maxTerms; ++k) {
            const int64_t len = maxTerms - k;
            bool bad = false;
            for (int64_t n = 0; n < len; ++n) {
                const double a = prev[static_cast<size_t>(n)];
                const double b = prev[static_cast<size_t>(n + 1)];
                const double den = b - a;
                const double scale = std::fmax(std::fabs(a), std::fabs(b));
                if ((den == 0.0) || !Xm_IsFinite(den) ||
                    (std::fabs(den) <= (kDegenerateRel * scale))) {
                    bad = true;
                    badPos = n;
                    break;
                }
                const double e = prevPrev[static_cast<size_t>(n + 1)] + (1.0 / den);
                if (!Xm_IsFinite(e)) {
                    bad = true;
                    badPos = n;
                    break;
                }
                cur[static_cast<size_t>(n)] = e;
            }
            if (bad) {
                badLevel = k;
                break;  /* 退化分母：停在最后一列可用的外推值（盒式头 R3） */
            }
            if ((k % 2) == 0) {
                /* 偶数层给出 Shanks 估计（取该层最后一个元素：最近的信息） */
                estPrev2 = estPrev;
                havePrev2 = havePrev;
                estPrev = estCur;
                havePrev = haveEst;
                estCur = cur[static_cast<size_t>(len - 1)];
                haveEst = true;
                ++extrapLevels;
            }
            std::swap(prevPrev, prev);
            std::swap(prev, cur);
        }
        if (haveEst) {
            value = estCur;
            if (havePrev) {
                estimate = std::fabs(estCur - estPrev);
            }
            /* 回代检验：相邻外推值之差变大 ⇒ 发散 ⇒ 退回未外推的偏和 */
            if (havePrev && havePrev2) {
                const double d1 = std::fabs(estCur - estPrev);
                const double d0 = std::fabs(estPrev - estPrev2);
                if (d1 > d0) {
                    estimate = std::fabs(estCur - partial);
                    value = partial;
                }
            }
        } else {
            /* 一个外推值都没产生（退化发生在第 1 层）⇒ 两种情形：
             * ① 分母恰为 0 且其后的项全为 0 ⇒ 偏和已停止变化（级数在求值范围内
             *    终止）⇒ 偏和就是全和，成功返回；
             * ② 其它退化（分母过小、病态）⇒ 外推不可用 ⇒ XM_CONVERGENCE。 */
            bool tailZero = (badLevel == 1);
            for (int64_t k = badPos + 1; (tailZero && (k < maxTerms)); ++k) {
                if (terms[static_cast<size_t>(k)] != 0.0) {
                    tailZero = false;
                }
            }
            if (!tailZero) {
                return XM_CONVERGENCE;
            }
            value = partial;
            estimate = 0.0;
        }
    }

    XmSeriesResult out = {};
    out.structSize = static_cast<uint32_t>(sizeof(XmSeriesResult));
    out.value = value;
    /* E1：求和与外推的运算量级（**不含**病态输入下的外推放大 ⇒ 见盒式头 R4） */
    /* ⚠ 倍数在**实数**上算：`4 * maxTerms` 若在整型上算，maxTerms 极大时是
     *   **有符号溢出**（UB；22 篇 §4）。本入口的 maxTerms 已被上界判红
     *   （≤ XM_NUMERIC_MAX_SEGMENTS）⇒ 不会溢出，但**写法**仍按实数口径统一。 */
    out.err.abs = GammaK(4.0 * static_cast<double>(maxTerms)) * (absSum + std::fabs(value));
    out.err.rel = 0.0;
    out.errEstimateAbs = estimate;
    out.terms = maxTerms;
    out.extrapLevels = extrapLevels;
    out.cert = XM_CERT_UNVERIFIED;
    for (int32_t i = 0; i < 4; ++i) {
        out.reserved[i] = 0;
    }
    *result = out;
    return XM_OK;
}
