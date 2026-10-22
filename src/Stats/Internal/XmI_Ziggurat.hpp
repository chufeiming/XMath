/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Ziggurat.hpp
 *  模块:   stats（L8 随机数与统计） / internal（Ziggurat 表与采样内核）
 *  职责:   256 步 Ziggurat 的表结构、**编译期**表构造与区域选择
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **表由算法自身确定性生成，且在编译期完成**（12 篇 §4.4："不依赖外部
 *      文件，也不依赖任何未登记的魔数"）：本文件用 `constexpr` 把建表过程写成
 *      编译期求值 ⇒ **运行期没有任何表初始化**，也就不存在"静态全局可变状态"
 *      （AGENTS §3）⇒ 同时解决了 12 篇 §4.4 提的"缓存放哪里"的难题。
 *
 *      **为什么必须是"精确拒绝"而不是经典 ziggurat 的近似**：经典 ziggurat
 *      （Marsaglia–Tsang）用**等面积矩形**近似密度曲线；本层改用
 *      **"等矩形面积 + 层内精确拒绝"**：
 *        · 层的**选择权重** = 该层的矩形面积 `w_i = (x_{i+1}−x_i)·u(x_i)`；
 *        · 层内 `x` 在 `[x_i, x_{i+1}]` 上均匀，**接受概率 = u(x)/u(x_i)**；
 *        · 尾部单列，用"指数提议 + 精确接受"处理。
 *      于是最终密度严格 ∝ u(x)：层 i 的贡献 = `p_i·(1/宽度)·u(x)/u(x_i)`
 *      = `(w_i/Z)·u(x)/(w_i)` = `u(x)/Z`（与 i 无关）⇒ **精确无偏**。
 *
 *      **尾部为何要用指数提议**：尾部的真密度在远端衰减极快，均匀提议几乎
 *      永远被拒 ⇒ 用 `z ~ Exp(λ)` 提议、接受概率取 `(u(r+z)/u(r))·e^{λz}`
 *      （正态即 `e^{−z²/2}`、指数即 1）⇒ 尾部的接受率不塌陷，且权重
 *      `w_tail = u(r)/λ` 与层同量纲 ⇒ 整套机制统一。
 *
 *      **建表公式的来源（可复算，不是魔数）**：
 *        · 正态：`u(x) = e^{−x²/2}`，`S = ∫₀^∞ u = √(π/2)`，
 *          `A = S/256`，层界递推 `x_{i+1} = x_i + A/u(x_i)`（经典 ziggurat 的
 *          等矩形面积递推；此处只需它给出"每层矩形面积相同"即可，**不需要**
 *          它精确）。`√(π/2)` 取双精度最近值 1.2533141373155003（高斯积分
 *          的半边，出处已登记）。
 *        · 指数：`u(x) = e^{−x}`，`S = 1`，`A = 1/256`，层界取**等真实面积**
 *          的闭式 `x_i = −ln((256−i)·A)`（`T(x) = ∫_x^∞ u = e^{−x}` 的反函数）
 *          —— 指数不能用正态那条递推：那里外层层的宽度按 `e^{x}` 爆炸，矩形
 *          面积远大于真实面积 ⇒ 层内接受率塌到 0。
 *
 *      **编译期求值 ⇒ 跨平台逐位一致**：表只由 `constexpr` 表达式生成，不含
 *      任何运行期浮点搜索 ⇒ 同一份源码在任何 IEEE-754 平台上得到同一张表
 *      （12 篇 §4.9 对"表必须以精确可复现的方式生成"的要求）。
 *------------------------------------------------------------------------------
 *  依赖:   stats/generator（发生器类型）、stats/internal/xmi_fastmath
 *  导出:   xm::stats::zig::Table、kNormalTable、kExpTable、SelectRegion、
 *          SampleNormal、SampleExp
 *  不变量: ① 表的构造是纯函数（无状态、无随机性）⇒ 逐位可复现；
 *          ② `cum[255] == 1` 且 `cum` 单调不减；
 *          ③ 每层的矩形面积 = `width·uLeft`
 *  线程:   immutable（表是编译期常量）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 Ziggurat 表与区域选择）
 *      2026-10-22  rev2  补两张编译期表实例与两个采样入口的声明；超越函数
 *                        改用 XmI_FastMath.hpp 的唯一实现（删去本文件里
 *                        那份同款 exp/log）
 *============================================================================*/
#ifndef XMATH_STATS_INTERNAL_XMI_ZIGGURAT_H
#define XMATH_STATS_INTERNAL_XMI_ZIGGURAT_H

#include "XMath/Stats/Generator.h"

#include "Stats/Internal/XmI_FastMath.hpp"

#include <cstdint>

namespace xm {
namespace stats {
namespace zig {

/// 区域数：255 个层 + 1 个尾部 = 256（12 篇 §4.4 的"256 步"）
constexpr int kZigRegions = 256;

/// 尾部所在的区域下标（255）
constexpr int kZigTailRegion = 255;

/// Ziggurat 表（正态 / 指数各一张；编译期常量）
struct Table {
    double bound[kZigRegions];  ///< 层界 x_0..x_255（bound[0] = 0；bound[255] = r）
    double uLeft[kZigRegions];  ///< u(bound[i])：层 i 左端的（未归一化）密度
    double cum[kZigRegions];    ///< 累积选择概率（cum[255] = 1；区域 255 = 尾部）
    double tailProb;            ///< 尾部的选择概率
    double r;                   ///< 尾部起点
    double lambda;              ///< 尾部指数提议的速率
    double area;                ///< 每层的矩形面积 A
};

/// 正态的 Ziggurat 表（编译期构造）
/// @note `u(x) = e^{−x²/2}`；`S = √(π/2) = 1.2533141373155003`（高斯积分半边）
inline constexpr Table BuildNormalTable()
{
    Table t{};
    const double s = 1.2533141373155003;  ///< √(π/2)
    const double area = s / 256.0;
    double bound = 0.0;
    double uLeft = 1.0;  ///< u(0) = 1
    t.bound[0] = 0.0;
    t.uLeft[0] = 1.0;
    for (int i = 0; i < kZigRegions - 1; ++i) {
        const double width = area / uLeft;  ///< 等矩形面积 ⇒ 宽度 = A/u(x_i)
        bound += width;
        const double half = 0.5 * bound * bound;
        uLeft = ExpFast(-half);
        t.bound[i + 1] = bound;
        t.uLeft[i + 1] = uLeft;
    }
    t.r = t.bound[kZigRegions - 1];
    t.area = area;
    t.lambda = t.r;  ///< 正态的尾部提议速率为 r
    /* 权重：层 i 的矩形面积（= A），尾部的权重 u(r)/λ */
    double total = 0.0;
    const double tailW = t.uLeft[kZigRegions - 1] / t.lambda;
    for (int i = 0; i < kZigRegions - 1; ++i) {
        total += (t.bound[i + 1] - t.bound[i]) * t.uLeft[i];
    }
    total += tailW;
    double acc = 0.0;
    for (int i = 0; i < kZigRegions - 1; ++i) {
        acc += ((t.bound[i + 1] - t.bound[i]) * t.uLeft[i]) / total;
        t.cum[i] = acc;
    }
    t.cum[kZigRegions - 1] = 1.0;
    t.tailProb = tailW / total;
    return t;
}

/// 指数分布的 Ziggurat 表（编译期构造）
/// @note `u(x) = e^{−x}`；层界取等真实面积的闭式 `x_i = −ln((256−i)/256)`
inline constexpr Table BuildExpTable()
{
    Table t{};
    const double area = 1.0 / 256.0;
    for (int i = 0; i < kZigRegions; ++i) {
        const double v = static_cast<double>(kZigRegions - i) * area;
        t.bound[i] = -LogFast(v);  ///< −ln(v)
        t.uLeft[i] = v;            ///< u(x_i) = e^{−x_i} = v
    }
    t.r = t.bound[kZigRegions - 1];
    t.area = area;
    t.lambda = 1.0;  ///< 指数的尾部提议速率为 1（提议即精确逆 CDF）
    const double tailW = t.uLeft[kZigRegions - 1] / t.lambda;
    double total = 0.0;
    for (int i = 0; i < kZigRegions - 1; ++i) {
        total += (t.bound[i + 1] - t.bound[i]) * t.uLeft[i];
    }
    total += tailW;
    double acc = 0.0;
    for (int i = 0; i < kZigRegions - 1; ++i) {
        acc += ((t.bound[i + 1] - t.bound[i]) * t.uLeft[i]) / total;
        t.cum[i] = acc;
    }
    t.cum[kZigRegions - 1] = 1.0;
    t.tailProb = tailW / total;
    return t;
}

/// 正态的 Ziggurat 表（编译期常量；C++17 inline 变量 ⇒ 全程序唯一）
constexpr Table kNormalTable = BuildNormalTable();

/// 指数的 Ziggurat 表（编译期常量）
constexpr Table kExpTable = BuildExpTable();

/// 区域选择：按累积权重二分（`u` 落在哪个区域）
/// @param[in] t 表
/// @param[in] u 均匀数（[0,1)）
/// @return 区域下标（0..254 = 层；255 = 尾部）
inline int SelectRegion(const Table& t, double u)
{
    int lo = 0;
    int hi = kZigRegions - 1;
    while (lo < hi) {
        const int mid = (lo + hi) / 2;
        if (u < t.cum[mid]) {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    return lo;
}

/// 从 Ziggurat 取一个标准正态样本（对称：内部产出 |x|，符号在此确定）
/// @param[in,out] bg 比特发生器（状态被推进）
/// @return 标准正态样本
double SampleNormal(XmStatsBitGenerator* bg);

/// 从 Ziggurat 取一个标准指数样本（率 1）
/// @param[in,out] bg 比特发生器（状态被推进）
/// @return 标准指数样本（`E[X] = 1`、`Var = 1`）
double SampleExp(XmStatsBitGenerator* bg);

} /* namespace zig */
} /* namespace stats */
} /* namespace xm */

#endif /* XMATH_STATS_INTERNAL_XMI_ZIGGURAT_H */
