/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Random.hpp
 *  模块:   stats（L8 随机数与统计） / internal（分布层的取数原语）
 *  职责:   分布层内部的取数原语：64 位字的无校验快路径、53 位均匀数、
 *          对数均匀 / 几何分布等共用的小工具
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **均匀数的公式写死且精确**（12 篇 §4.2）：`u = (bits >> 11) × 2⁻⁵³`
 *      —— 丢弃 11 个低位、保留 53 位有效位，乘以 2⁻⁵³ 是**精确**的二进制
 *      缩放（不引入任何舍入）⇒ 结果逐位可复现、跨平台一致。
 *      **禁止**改写成 `u = bits / 2⁶⁴`（会引入一次舍入）或
 *      `u × (high − low) + low`（把区间的舍入误差掺进分布）。
 *
 *      **快路径绕开公共入口的校验**：公共入口 `XmStats_BitGenNext64` 每次都要
 *      校验指针与 `structSize`（契约要求，公共面不可省）；而分布采样在热路径
 *      上每样本要取若干个字 ⇒ 层内另开一条**无校验**的直取快路径，行为与公共
 *      入口**逐位相同**（同一个引擎函数、同一条状态递推）⇒ 快路径不改变比特
 *      序列，只是省掉重复校验。
 *
 *      **"换分布不换比特流"由此成立**：所有分布都从这一条取数原语取数 ⇒
 *      同种子下换分布类型，底层比特序列完全相同（12 篇 §4.2）。
 *------------------------------------------------------------------------------
 *  依赖:   stats/generator、stats/internal/xmi_bitgen
 *  导出:   xm::stats::Next64Raw、Next32Raw、UnitFromBits、NextUnit、
 *          NextUnitOpen、GeneratorOk
 *  不变量: ① UnitFromBits 的结果恒在 [0, 1)；
 *          ② NextUnit 与公共 `XmStats_BitGenNext64` 取到的是同一条序列
 *  线程:   confined（状态由调用方持有）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 分布层取数原语）
 *      2026-10-22  rev2  补 `GeneratorOk`（分布层入口的公共守卫）
 *============================================================================*/
#ifndef XMATH_STATS_INTERNAL_XMI_RANDOM_H
#define XMATH_STATS_INTERNAL_XMI_RANDOM_H

#include "XMath/Stats/Generator.h"

#include "Stats/Internal/XmI_BitGen.hpp"

namespace xm {
namespace stats {

/// 64 位字 → [0,1) 的均匀双精度（`(bits >> 11) × 2⁻⁵³`，精确、无舍入）
inline double UnitFromBits(uint64_t bits)
{
    return static_cast<double>(bits >> 11) * 0x1.0p-53;
}

/// 无校验的 64 位取数快路径（与公共入口同一条序列）
inline uint64_t Next64Raw(XmStatsBitGenerator* bg)
{
    switch (bg->kind) {
    case XM_BITGEN_PCG64DXSM:
    case XM_BITGEN_PCG64:
        return Pcg64Next(bg);
    case XM_BITGEN_XOSHIRO256PP:
        return Xoshiro256ppNext(bg);
    case XM_BITGEN_PHILOX4X64:
        return Philox4x64Next(bg);
    default:
        return SplitMix64Next(bg);
    }
}

/// 无校验的 32 位取数快路径（高 32 位先出；与公共入口同一条序列）
inline uint32_t Next32Raw(XmStatsBitGenerator* bg)
{
    const uint64_t cached = bg->aux[layout::kHas32Slot];
    if (bg->aux[layout::kHas32Flag] != 0ULL) {
        bg->aux[layout::kHas32Flag] = 0ULL;
        return static_cast<uint32_t>(cached & 0xFFFFFFFFULL);
    }
    const uint64_t word = Next64Raw(bg);
    bg->aux[layout::kHas32Slot] = word;
    bg->aux[layout::kHas32Flag] = 1ULL;
    return static_cast<uint32_t>(word >> 32);
}

/// 取下一个 [0,1) 均匀数（消耗一个 64 位字）
inline double NextUnit(XmStatsBitGenerator* bg)
{
    return UnitFromBits(Next64Raw(bg));
}

/// 取下一个 (0,1) 均匀数（开区间；用于拒绝测试，避免 0 触发退化分支）
/// @note 实现：取 [0,1) 的值后按 `u = (raw + 0.5) × 2⁻⁵³` 平移到开区间
///       ⇒ 仍在 [2⁻⁵⁴, 1 − 2⁻⁵⁴] 内，且不引入额外舍入
inline double NextUnitOpen(XmStatsBitGenerator* bg)
{
    const uint64_t raw = Next64Raw(bg) >> 11;
    return (static_cast<double>(raw) + 0.5) * 0x1.0p-53;
}

/// 分布层入口的公共守卫：发生器指针、版本号与内嵌比特层版本号都必须合法
/// @param[in] g 待检发生器
/// @return true 表示可以安全取数
inline bool GeneratorOk(const XmStatsGenerator* g)
{
    if (g == nullptr) {
        return false;
    }
    if (g->structSize != static_cast<uint32_t>(sizeof(XmStatsGenerator))) {
        return false;
    }
    return g->bitgen.structSize == static_cast<uint32_t>(sizeof(XmStatsBitGenerator));
}

} /* namespace stats */
} /* namespace xm */

#endif /* XMATH_STATS_INTERNAL_XMI_RANDOM_H */
