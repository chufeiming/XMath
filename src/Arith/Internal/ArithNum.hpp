/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ArithNum.hpp
 *  模块:   arith（L0 精确与任意精度算术） / internal（本层的共享数值助手）
 *  职责:   2 的幂的双精度取值、double 的 ulp、误差界出参的统一写法
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 用位型组装、不用 <cmath> 的 pow/ldexp**：`2^e` 与 ulp 都由 IEEE-754
 *      的位型直接算出 ⇒ **跨平台逐位一致**（03 篇 §6 位级可复现），也避免
 *      `ldexp` 在不同 libm 上的边界差异。
 *
 *      **R2 饱和而非溢出**：`2^e` 的 `e` 超出 double 的表示范围时给 **0 / +inf**
 *      而不是 UB ⇒ 误差界里「上界大到装不下」就诚实写 `+inf`（03 篇 §3.3 的
 *      「误差界未知」出口）。
 *
 *      **R3 误差界的写法集中在一处**：本层的每个近似值入口都必须写误差界
 *      （03 篇 §8 范式 1 第 2 条：**必填**，传 NULL ⇒ `XM_BAD_PARAM`）⇒ 写法的
 *      口径（精确 ⇒ `{0,0}`；有界 ⇒ 有限绝对界；退化 ⇒ `{+inf,+inf}`）只此一份
 *      ⇒ 不会出现「同一层两套写法」。
 *------------------------------------------------------------------------------
 *  依赖:   core/status（XmStatus / XmErrBound）
 *  导出:   xm::arith::XmI_Pow2Int、XmI_UlpOfDouble、XmI_WriteErrBound
 *  不变量: XmI_Pow2Int(e) 对 e > 1023 给 +inf、对 e < -1074 给 0；其余给精确的 2^e
 *  线程:   confined（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（W-L1：随 M1/M2/M3 的误差界契约整改一并落地）
 *============================================================================*/
#ifndef XMATH_ARITH_INTERNAL_ARITHNUM_H
#define XMATH_ARITH_INTERNAL_ARITHNUM_H

#include <stdint.h>

#include <bit>

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

namespace xm {
namespace arith {

/// 2^e 的 double 值（**饱和**：e > 1023 给 +inf，e < -1074 给 0）
/// @param[in] e 指数（无偏）。
/// @return 对应的 double 值（次正规区间用位型直接拼出）。
/// @note 位型组装 ⇒ 跨平台逐位一致（03 篇 §6）；不用 `ldexp`/`pow`（libm 边界差异）。
inline double XmI_Pow2Int(int64_t e)
{
    if (e > 1023) {
        return std::bit_cast<double>(0x7FF0000000000000ULL); /* +inf */
    }
    if (e < -1074) {
        return 0.0;
    }
    if (e >= -1022) {
        const uint64_t biased = static_cast<uint64_t>(e + 1023);
        return std::bit_cast<double>(biased << 52);
    }
    /* 次正规：2^e = 2^(e+1074) × 2^-1074（尾数字段即 2^(e+1074)） */
    const uint64_t frac = 1ULL << static_cast<uint32_t>(e + 1074);
    return std::bit_cast<double>(frac);
}

/// double 的 ulp（末位单位）：正规数 = 2^(E-52)；次正规数 = 2^-1074；零 = 0
/// @param[in] x 待取 ulp 的 double（**只看绝对值**）。
/// @return 该 double 所在格点的间距。
/// @note 「零的 ulp = 0」是**定义**（零没有有效位）⇒ 调用方不得用它断言零点的误差。
inline double XmI_UlpOfDouble(double x)
{
    const uint64_t bits = std::bit_cast<uint64_t>(x);
    const uint64_t frac = bits & 0x000FFFFFFFFFFFFFULL;
    const int64_t biased = static_cast<int64_t>((bits >> 52) & 0x7FFULL);
    if (biased == 0) {
        return (frac == 0ULL) ? 0.0 : XmI_Pow2Int(-1074);
    }
    return XmI_Pow2Int(biased - 1023 - 52);
}

/// 误差界出参的统一写法（03 篇 §3.1 / §3.3 / §8 范式 1）
/// @param[out] err      误差界出参（**必填**；调用方须先判非空）。
/// @param[in]  degraded 精度**退化**标志（请求 p 超过本构型上限、实际按上限算）。
/// @param[in]  exact    本次计算是否**未发生任何舍入**。
/// @param[in]  absBound 有限绝对误差上界（`degraded == false` 且 `exact == false` 时用）。
/// @note **三档口径**（与 04 篇 §5 一致）：退化 ⇒ `{+inf,+inf}`（请求的精度达不到 ⇒
///       「误差界未知」）；精确 ⇒ `{0,0}`（**只**表示精确，03 篇 §3.1）；否则 ⇒
///       `{absBound, 0}`（有限绝对界；`rel` 恒 0 —— 本层给的是**绝对**界，
///       相对界由调用方按 D-22 的 `max(abs, rel×|值|)` 口径自行折算）。
inline void XmI_WriteErrBound(XmErrBound* err, bool degraded, bool exact, double absBound)
{
    if (err == nullptr) {
        return;
    }
    if (degraded) {
        err->abs = std::bit_cast<double>(0x7FF0000000000000ULL); /* +inf */
        err->rel = std::bit_cast<double>(0x7FF0000000000000ULL); /* +inf */
        return;
    }
    if (exact) {
        err->abs = 0.0;
        err->rel = 0.0;
        return;
    }
    err->abs = absBound;
    err->rel = 0.0;
}

} /* namespace arith */
} /* namespace xm */

#endif /* XMATH_ARITH_INTERNAL_ARITHNUM_H */
