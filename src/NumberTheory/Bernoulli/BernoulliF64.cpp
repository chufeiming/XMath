/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BernoulliF64.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / bernoulli（Bernoulli 数原语）
 *  职责:   Bernoulli 数 B_n 的 **f64 视图**（一次正确舍入的除法 + 误差界）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 f64 视图不是「另算一遍」，而是「同一个精确值的一次正确舍入」**：
 *      本入口先取**主路径的精确有理结果**（与 `XmNumberTheory_BernoulliNum`
 *      同一个函数、同一份数据），再把它变成 double ⇒ 精确值与近似值**不可能
 *      互相漂移**（这正是 D-13 单一实现点原则在层内的落实：同一数学量只有一处
 *      计算，只是两种载体）。
 *
 *      **R2 误差界的口径是「与数学真值之差」，且是可复算的常数**：真值是精确
 *      有理数 `num/den`。两种情形：
 *      ① 分子分母都能**精确**表示为 double（|num| ≤ 2^53 且 |den| ≤ 2^53）⇒
 *         误差**只**来自那一次除法的舍入 ⇒ IEEE-754 正确舍入保证相对误差
 *         ≤ 2^-53 ⇒ 界取 `rel = 2^-53`、`abs = 2^-53·|value|`。
 *      ② 否则，分子与分母各自的「整数→double」舍入也进误差 ⇒ 相对界取保守值
 *         `4·2^-53`（= 2^-51，覆盖两次舍入 + 一次除法舍入的上界）。
 *      **两者都是解析上界，不含任何经验修正因子** ⇒ 判据可独立复算。
 *
 *      **R3 「精确」只在真的精确时宣称**：若 B_n 恰为可精确表示的整数（含
 *      B_0 = 1 与全部 B_{2k+1} = 0），则值与真值**逐位相同** ⇒ 界取 {0, 0}
 *      （03 篇 §3.1：界为 0 的充要条件是"可判定为精确"）。反之**绝不**用 0
 *      冒充精确。
 *
 *      **R4 D-22 口径**：调用方按 `max(err.abs, err.rel × |value|)` 取**有效
 *      上界**（本入口令两者相等，故有效上界 = rel·|value|）。
 *
 *      **R5 失败不写出参**：`XM_BAD_PARAM`（n < 0 / 出参为空）与
 *      `XM_UNSUPPORTED`（精确值装不进公共表示）都**不写** value 与 err。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/types、numtheory/bernoulli（公共头）、
 *          core/precision、core/status
 *  导出:   XmNumberTheory_BernoulliF64
 *  不变量: 成功路径下 err 的两个分量皆为有限非负值；err.abs 与 err.rel 相等；
 *          失败路径不改写任何出参
 *  线程:   confined（无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L1 数论第一批切片：Bernoulli 数原语，D-30 归位点）
 *============================================================================*/
#include "NumberTheory/Internal/Types.hpp"

#include "XMath/Core/Precision.h"
#include "XMath/NumberTheory/Bernoulli.h"

#include <cmath>
#include <cstdint>

namespace {

/// 一次正确舍入的除法的相对误差上界（2^-53；IEEE-754 binary64）
constexpr double kXmRelExact = 0x1p-53;

/// 含两次「整数→double」舍入的保守相对上界（4·2^-53 = 2^-51）
constexpr double kXmRelGeneral = 4.0 * 0x1p-53;

/// 2^53（整数精确表示 double 的上界）
constexpr int64_t kXmTwoPow53 = 9007199254740992LL;

} /* namespace */

XmStatus XmNumberTheory_BernoulliF64(int32_t n, double* value, XmErrBound* err)
{
    if ((n < 0) || (value == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    xm::numtheory::XmIBigInt num;
    xm::numtheory::XmIBigInt den;
    const XmStatus st = xm::numtheory::XmI_BernoulliExact(n, &num, &den);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int64_t num64 = 0;
    int64_t den64 = 0;
    const XmStatus st2 = xm::numtheory::XmI_BigToI64(num, &num64);
    if (!XM_SUCCEEDED(st2)) {
        return XM_UNSUPPORTED;
    }
    const XmStatus st3 = xm::numtheory::XmI_BigToI64(den, &den64);
    if (!XM_SUCCEEDED(st3)) {
        return XM_UNSUPPORTED;
    }

    const double dn = static_cast<double>(num64);
    const double dd = static_cast<double>(den64);
    const double v = dn / dd;

    const int64_t abs_num = (num64 < 0) ? -num64 : num64;
    const int64_t abs_den = (den64 < 0) ? -den64 : den64;
    const bool operands_exact = (abs_num <= kXmTwoPow53) && (abs_den <= kXmTwoPow53);

    /* 「真值恰为可精确表示的整数」⇒ 值与真值逐位相同 ⇒ 界为 0（真精确） */
    bool exact = false;
    if (operands_exact && (den64 != 0)) {
        if ((num64 % den64) == 0) {
            const int64_t quot = num64 / den64;
            const int64_t abs_quot = (quot < 0) ? -quot : quot;
            exact = (abs_quot <= kXmTwoPow53);
        }
    }

    *value = v;
    if (exact) {
        err->abs = 0.0;
        err->rel = 0.0;
    } else {
        const double rel = operands_exact ? kXmRelExact : kXmRelGeneral;
        err->rel = rel;
        err->abs = rel * std::fabs(v);
    }
    return XM_OK;
}
