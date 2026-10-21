/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ExpoGuard.cpp
 *  模块:   geometry（L10 计算几何） / predicate（鲁棒谓词）
 *  职责:   输入指数范围检查（[-142, 201]）与越界处置
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **这是 Shewchuk 原文的盲区，必须自己补**（`txt/XMath/14_L10计算几何设计.md
 *      §1.4 / §4.3`）：原文自陈 "This article does not address issues of overflow
 *      and underflow" ⇒ 在输入指数越界时，展开算术赖以成立的"不溢出 / 不下溢"
 *      前提被破坏，算出的符号**可能无效**。不做检查就是把"可能无效的结果"当作
 *      "精确符号"交付 ⇒ 这是本层最严重的失效模式。
 *
 *      **处置是"诚实不判定"而不是"猜一个"**（14 篇 §4.3 末条）：越界时返回
 *      `XM_OK` + `XM_CERT_INCONCLUSIVE` + `XM_GEOM_FLAG_EXPO_OUT_OF_RANGE` ⇒
 *      调用成功、结果有效、但判定不充分；调用方可以据此升级精度或改走别的后端。
 *      横切-V 的球 / 区间后端可用时会接管这条路径（24 篇 §3 已登记该例外），
 *      后端不可用时语义**不随后端变化**（03 篇 §7）。
 *
 *      **安全范围 [-142, 201] 由 insphere 决定**（出处：「`01_研究/02 篇 §L10`」
 *      误差保证行，明确注明"该范围由 insphere 决定，orient2 的范围宽得多"）⇒
 *      本层对**四个谓词统一**取该范围（保守但一致），不按谓词分别放宽。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/internal/geometrycommon（层内共用基元）
 *  导出:   BinaryExponent、ExponentsInRange
 *  不变量: ① BinaryExponent(0) == kExpoMin（零恒在范围内）；
 *          ② 次正规数的指数被判为越界；③ 判定纯位型，跨编译器逐位一致
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 指数守卫）
 *============================================================================*/
#include "Geometry/Internal/XmI_GeometryCommon.h"

#include <bit>

namespace xm::geom {

int BinaryExponent(double x)
{
    const uint64_t bits = std::bit_cast<uint64_t>(x);
    const uint64_t biased = (bits >> 52) & 0x7FFULL;
    if (biased == 0ULL) {
        /* 指数全 0：零或次正规数。次正规数的真实指数 < -1022 ⇒ 落在安全范围外；
         * 零不参与任何乘积 ⇒ 视为恒在范围内。 */
        return ((bits & 0x7FFFFFFFFFFFFFFFULL) == 0ULL) ? kExpoMin : -1023;
    }
    return static_cast<int>(biased) - 1023;
}

bool ExponentsInRange(const double* values, int count)
{
    for (int i = 0; i < count; ++i) {
        const int e = BinaryExponent(values[i]);
        if ((e < kExpoMin) || (e > kExpoMax)) {
            return false;
        }
    }
    return true;
}

}  // namespace xm::geom
