/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Ziggurat.cpp
 *  模块:   stats（L8 随机数与统计） / distribution（Ziggurat 采样内核）
 *  职责:   256 步 Ziggurat 的采样实现（正态 / 指数）：区域选择、层内精确拒绝、
 *          指数提议的精确尾部
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本文件只放"怎么从表里取数"，不放"分布的语义"**：正态/指数的公共
 *      入口（参数校验、尺度变换）在 `Normal.cpp` / `Exponential.cpp`；本文件
 *      只实现与分布无关的 Ziggurat 机制 ⇒ 表与机制同处一地，便于审计
 *      "密度 ∝ u(x)"这条不变式。
 *
 *      **每次采样消耗 3 个 64 位字**：区域选择、层内位置、接受判定各要一个
 *      独立均匀数（三者若共用同一个数会引入相关性 ⇒ 密度失真）；符号位从
 *      第三个字的最低位取（与该字的其余 53 位独立）⇒ 对称分布的符号与
 *      幅度独立。
 *
 *      **拒绝时重抽整个区域**（不是只重抽位置）：层的接受概率 < 1，若只重抽
 *      位置则"落在本层的条件概率"被改变 ⇒ 密度失真；重抽整个区域后，接受
 *      条件下的密度严格 ∝ u(x)（推导见 XmI_Ziggurat.hpp 的说明段）。
 *
 *      **尾部用指数提议**：正态尾部 `z ~ Exp(r)`、接受概率 `e^{−z²/2}`；指数
 *      尾部 `z ~ Exp(1)`、接受概率恒为 1（此时提议本身就是精确逆 CDF）。
 *------------------------------------------------------------------------------
 *  依赖:   stats/generator、stats/internal/xmi_random、stats/internal/xmi_ziggurat
 *  导出:   zig::SampleNormal、zig::SampleExp
 *  不变量: ① 产出样本的密度严格 ∝ u(x)（正态：∝ e^{−x²/2}；指数：∝ e^{−x}）；
 *          ② 每次采样恰好消耗 3 个 64 位字
 *  线程:   confined（状态由调用方持有）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 Ziggurat 采样内核）
 *============================================================================*/
#include "XMath/Stats/Generator.h"

#include "Stats/Internal/XmI_Random.hpp"
#include "Stats/Internal/XmI_Ziggurat.hpp"

namespace xm {
namespace stats {
namespace zig {
namespace {

/// 从一个 64 位字里取 53 位均匀数（[0,1)）
inline double Unit53(uint64_t bits)
{
    return static_cast<double>(bits >> 11) * 0x1.0p-53;
}

/// 取 3 个独立的均匀数与 1 个符号位
/// @param[in,out] bg   比特发生器
/// @param[out]    u1   区域选择用
/// @param[out]    u2   层内位置 / 尾部提议用
/// @param[out]    u3   接受判定用
/// @param[out]    sign 符号位（0 = 正、1 = 负）
inline void Draw(XmStatsBitGenerator* bg, double* u1, double* u2, double* u3, int* sign)
{
    const uint64_t w1 = Next64Raw(bg);
    const uint64_t w2 = Next64Raw(bg);
    const uint64_t w3 = Next64Raw(bg);
    *u1 = Unit53(w1);
    *u2 = Unit53(w2);
    *u3 = Unit53(w3);
    *sign = static_cast<int>(w3 & 1ULL);
}

} /* namespace */

double SampleNormal(XmStatsBitGenerator* bg)
{
    const Table& t = kNormalTable;
    for (;;) {
        double u1 = 0.0;
        double u2 = 0.0;
        double u3 = 0.0;
        int sign = 0;
        Draw(bg, &u1, &u2, &u3, &sign);

        const int region = SelectRegion(t, u1);
        double x = 0.0;
        if (region < kZigTailRegion) {
            const double x0 = t.bound[region];
            const double x1 = t.bound[region + 1];
            x = x0 + (x1 - x0) * u2;
            /* 接受概率 = u(x)/u(x0) = exp(−(x²−x0²)/2) */
            const double ratio = ExpFast(-0.5 * (x * x - x0 * x0));
            if (u3 >= ratio) {
                continue;  ///< 层内拒绝 ⇒ 重抽整个区域
            }
        } else {
            /* 尾部：z ~ Exp(r)（速率为 r），接受概率 e^{−z²/2} */
            const double z = -LogFast(1.0 - u2) / t.lambda;
            const double ratio = ExpFast(-0.5 * z * z);
            if (u3 >= ratio) {
                continue;  ///< 尾部拒绝 ⇒ 重抽
            }
            x = t.r + z;
        }
        return (sign != 0) ? -x : x;
    }
}

double SampleExp(XmStatsBitGenerator* bg)
{
    const Table& t = kExpTable;
    for (;;) {
        double u1 = 0.0;
        double u2 = 0.0;
        double u3 = 0.0;
        int sign = 0;
        Draw(bg, &u1, &u2, &u3, &sign);
        (void)sign;  ///< 指数分布单边，无符号

        const int region = SelectRegion(t, u1);
        if (region < kZigTailRegion) {
            const double x0 = t.bound[region];
            const double x1 = t.bound[region + 1];
            const double x = x0 + (x1 - x0) * u2;
            /* 接受概率 = u(x)/u(x0) = exp(−(x−x0)) */
            const double ratio = ExpFast(-(x - x0));
            if (u3 >= ratio) {
                continue;  ///< 层内拒绝 ⇒ 重抽整个区域
            }
            return x;
        }
        /* 尾部：提议即精确逆 CDF（接受概率恒为 1） */
        return t.r - LogFast(1.0 - u2);
    }
}

} /* namespace zig */
} /* namespace stats */
} /* namespace xm */
