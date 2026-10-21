/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Expansion.cpp
 *  模块:   geometry（L10 计算几何） / internal（展开算术内核）
 *  职责:   误差自由变换原语：two_sum / two_diff / two_product / split
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **这四个原语是整个 L10 正确性的物理基础**：它们把"一次浮点运算的舍入
 *      误差"**完整地分离出来**（误差自由变换，error-free transformation）⇒ 上层
 *      可以把近似值与误差**分别**累加，最终得到一个**精确**的有理数表示。
 *      谓词的符号判定之所以能声称"精确"，全靠这一层。
 *
 *      **为什么自己写而不是抄现成实现**（`txt/XMath/14_L10计算几何设计.md
 *      §1.4`）：生态里主流实现（CGAL）多数包为 GPL/LGPL ⇒ 闭源嵌入有许可风险。
 *      本文件是**自建实现**：算法是 IEEE-754 的标准结果（Knuth 的 2Sum、Dekker
 *      的分裂法），推导与出处见《`01_研究/02 篇 §L10`》"必须自建 / 移植"清单。
 *
 *      **本文件的原语要求"不溢出、不下溢"**：调用方（谓词层）先做**指数范围
 *      检查**（[-142, 201]）⇒ 该前提成立。若前提被破坏，two_product 的分裂
 *      乘法会溢出 ⇒ 本层**不**静默给出错误结果，由上层改走"诚实不判定"。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/internal/expansion（误差自由变换原语）
 *  导出:   TwoSum、TwoDiff、TwoProduct、Split
 *  不变量: ① TwoSum/TwoDiff 恒满足 s + e == a + b（精确）；
 *          ② TwoProduct 恒满足 p + e == a * b（精确，前提：不溢出不下溢）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 展开算术内核）
 *============================================================================*/
#include "Geometry/Internal/XmI_Expansion.h"

namespace xm::geom {

void TwoSum(double a, double b, double* s, double* e)
{
    /* Knuth 2Sum（6 次浮点运算）：x = fl(a+b)，误差 e = (a+b) - x 精确。
     * 写法上刻意不用 "a - (s - bb)" 的简式：那种写法在 |a| 与 |b| 悬殊时
     * 会在中间量上损失精度，本实现对任意量级组合都精确。 */
    const double x = a + b;
    const double bvirt = x - a;
    const double avirt = x - bvirt;
    const double bround = b - bvirt;
    const double around = a - avirt;
    *s = x;
    *e = around + bround;
}

void TwoDiff(double a, double b, double* s, double* e)
{
    /* 差即和的特例：a - b = a + (-b)，且 -b 是精确的 ⇒ 直接复用 2Sum。 */
    TwoSum(a, -b, s, e);
}

void Split(double a, double* hi, double* lo)
{
    /* Dekker 分裂：c = (2^27 + 1)·a 精确（27 位拆分因子保证 c 的低 27 位
     * 与 a 相同），于是 c - a 与 c 的差给出高半部分。拆分后 hi 与 lo 的
     * 二进制指数相差 27 位（前提：|a|·2^27 不溢出）。 */
    constexpr double kSplitter = 134217729.0;  // 2^27 + 1
    const double c = kSplitter * a;
    const double abig = c - a;
    const double ahi = c - abig;
    const double alo = a - ahi;
    *hi = ahi;
    *lo = alo;
}

void TwoProduct(double a, double b, double* p, double* e)
{
    /* Dekker 乘积：把 a、b 各拆成高/低两半，则 a·b 的舍入误差可由
     * (ahi·bhi - a·b) + ahi·blo + alo·bhi + alo·blo 精确还原
     * （前提：拆分与乘积都不溢出、不下溢）。 */
    double ahi = 0.0;
    double alo = 0.0;
    double bhi = 0.0;
    double blo = 0.0;
    Split(a, &ahi, &alo);
    Split(b, &bhi, &blo);
    const double x = a * b;
    *p = x;
    *e = ((ahi * bhi - x) + (ahi * blo) + (alo * bhi)) + (alo * blo);
}

}  // namespace xm::geom
