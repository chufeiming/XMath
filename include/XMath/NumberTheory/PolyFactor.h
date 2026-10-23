/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   PolyFactor.h
 *  模块:   numtheory（L1 数论·多项式·有限域） / polyfactor（GCD、公因式、因式分解）
 *  职责:   `Q[x]` 上的最大公约数、最小公倍数、结果式、有理根与平方自由分解
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 GCD 首一（monic）是公共契约，不是实现口味**：`Q[x]` 上的 GCD 只在
 *      「相差一个非零有理数」的意义下唯一 ⇒ 若不钉死归一化，调用方拿到两份结果
 *      无法逐项比对，测试也只能比较「是否整除」这种弱判据。故本头规定：GCD 与 LCM
 *      **一律首一**（首项系数为 1），且恒为**有理系数**（整数输入的首一 GCD 可能
 *      带分数系数，例如 `gcd(2x+1, 4x+2) = x + 1/2`）—— 这不是缺陷，而是 `Q[x]`
 *      语义的必然结果（05 篇 §4.2 纪律 7 的「整系数算法」在**内容 + 首项分解**
 *      之后必须再首一化，否则结果不唯一）。
 *
 *      **R2 GCD 走「清分母 ⇒ 整系数 PRS ⇒ 回有理」**：05 篇 §4.2 纪律 7 明写
 *      「`Q[x]` 路径**不得**用 LCM 分数做乘法，而走『内容 + 首项分解 ⇒ `Z[x]` 的
 *      整系数算法 ⇒ 最后一次性转回有理数』」。本层的实现严格照此：清分母**只做
 *      一次**（不是每次乘法），在整系数上跑**带内容约除**的 Euclid（每步把余式
 *      拉回本原整系数 ⇒ 中间系数不膨胀），最后一次性转回有理并首一化。
 *
 *      **R3 结果式是「互素性判定」的公共底座**：`gcd(f, g) = 1 ⟺ Res(f, g) ≠ 0`
 *      （05 篇 §4.2 纪律 10）⇒ 结果式与 GCD **必须**同时提供，否则调用方只能靠
 *      反复调用 GCD 来判定互素。本接口的输入**限定为整系数多项式**（结果式对
 *      有理系数多项式不再是整数）⇒ 非整系数输入返回 `XM_DOMAIN`。
 *
 *      **R4 平方自由分解与有理根是「因式分解的前置件」**：因式分解的三步是
 *      「平方自由分解 → Berlekamp → Cantor–Zassenhaus」（05 篇 §4.2 纪律 8），
 *      而**必须先做**平方自由分解，否则后续算法的前提（无重因子）不成立 ⇒ 本头
 *      先把这一步单独暴露出来（可独立验证：各部分两两互素、乘积复原原多项式）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、arith/bigint、numtheory/poly
 *  导出:   XmNumberTheory_PolyGcd、XmNumberTheory_PolyLcm、
 *          XmNumberTheory_PolyResultant、XmNumberTheory_PolyRationalRoots、
 *          XmNumberTheory_PolySquareFree
 *  不变量: GCD / LCM 恒首一（首项系数 = 1）；平方自由分解各部分两两互素且
 *          `∏ parts[i]^(i+1)` **精确**复原原多项式；失败路径不改写任何出参
 *  线程:   immutable（无全局可变状态；句柄由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式与有限域）
 *============================================================================*/
#ifndef XMATH_NUMBERTHEORY_POLYFACTOR_H
#define XMATH_NUMBERTHEORY_POLYFACTOR_H

#include "XMath/Core/Status.h"
#include "XMath/Arith/BigInt.h"
#include "XMath/NumberTheory/Poly.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 两条多项式的最大公约数（`Q[x]`，**首一**归一）。[STABLE]
 * @param[in]  a   左操作数。
 * @param[in]  b   右操作数。
 * @param[out] out GCD（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_OOM       内存分配失败。
 * @note 结果**首一**（首项系数 = 1）⇒ 唯一；**恒为有理系数**（整数输入的首一 GCD
 *       可能带分数系数）。
 * @note 结果在 `Q[x]` 中整除 a 与 b ⇒ 调用方可独立复算「整除」这一性质。
 * @note 两条输入**全为零** ⇒ 结果为零多项式（次数 -1）。
 * @see XmNumberTheory_PolyLcm(), XmNumberTheory_PolyResultant()
 */
XmStatus XmNumberTheory_PolyGcd(const XmPoly a, const XmPoly b, XmPoly* out);

/**
 * @brief 两条多项式的最小公倍数（`Q[x]`，**首一**归一）。[STABLE]
 * @param[in]  a   左操作数。
 * @param[in]  b   右操作数。
 * @param[out] out LCM（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_OOM       内存分配失败。
 * @note 结果**首一**（首项系数 = 1）⇒ 唯一；`lcm · gcd = a · b` 在 `Q[x]` 中成立
 *       （差一个整体有理因子）⇒ 调用方可独立复算。
 * @note 任一输入为零多项式 ⇒ 结果为零多项式。
 * @see XmNumberTheory_PolyGcd()
 */
XmStatus XmNumberTheory_PolyLcm(const XmPoly a, const XmPoly b, XmPoly* out);

/**
 * @brief 结果式（Resultant）。[STABLE]
 * @param[in]  a   第一条多项式（**必须整系数**）。
 * @param[in]  b   第二条多项式（**必须整系数**）。
 * @param[out] out 结果式（**新建**句柄；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_DOMAIN    输入含非整数系数（结果式对有理系数多项式不再是整数）。
 * @retval XM_OOM       内存分配失败。
 * @note `Res(a, b) ≠ 0 ⟺ gcd(a, b) = 1`（05 篇 §4.2 纪律 10）⇒ 这是**最便宜**的
 *       互素性判定。
 * @note 结果式满足 `Res(a, b) = (-1)^(deg a · deg b) · Res(b, a)` ⇒ 调用方可据此
 *       交叉复算。
 * @see XmNumberTheory_PolyGcd()
 */
XmStatus XmNumberTheory_PolyResultant(const XmPoly a, const XmPoly b, XmBigInt* out);

/**
 * @brief 求多项式的全部有理根。[STABLE]
 * @param[in]  a    多项式句柄。
 * @param[out] nums 根的分子数组（**新建**句柄；失败时不写）。
 * @param[out] dens 根的分母数组（**新建**句柄；失败时不写）。
 * @param[in]  cap  缓冲容量（根的个数；**0 ⇒ 查询模式**）。
 * @param[out] count 根的个数（查询模式恒被写入；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / nums / dens / count 为空，或 cap < 0。
 * @retval XM_OVERFLOW   容量不足（此时 `*count` 写入**需求数**，`nums` / `dens`
 *                       **不写**）。
 * @retval XM_OOM        内存分配失败。
 * @note 查询模式（cap == 0）**不是失败**：返回 XM_OK 并写出需求数（与
 *       `XmBigInt_ToStr` 的房规一致）。
 * @note 每个**不同的**有理根报告**一次**（重数不展开 ⇒ 可用平方自由分解另行得到）。
 * @note 根以**既约分数**给出（分母 > 0 且与分子互素）⇒ 唯一表示。
 * @note 依据**有理根定理**：既约分数根 `p/q` 必满足 `p | 常数项` 且
 *       `q | 首项系数` ⇒ 候选集有限且可枚举。
 * @note 输出**按根的数值升序**排列（比较走欧几里得分数比较 ⇒ 全程整数）。
 * @see XmNumberTheory_PolySquareFree()
 */
XmStatus XmNumberTheory_PolyRationalRoots(const XmPoly a, XmBigInt* nums, XmBigInt* dens,
                                           int32_t cap, int32_t* count);

/**
 * @brief 平方自由分解（Yun 算法）。[STABLE]
 * @param[in]  a     多项式句柄。
 * @param[out] parts 各重数部分（**新建**句柄；失败时不写）。
 * @param[in]  cap   缓冲容量（部分的个数；**0 ⇒ 查询模式**）。
 * @param[out] count 部分的个数（查询模式恒被写入；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / parts / count 为空，或 cap < 0。
 * @retval XM_OVERFLOW   容量不足（此时 `*count` 写入**需求数**，`parts` **不写**）。
 * @retval XM_OOM        内存分配失败。
 * @note 查询模式（cap == 0）**不是失败**：返回 XM_OK 并写出需求数。
 * @note **语义**：`parts[i]` 是「重数**恰为** `i + 1`」的所有不可约因子的乘积
 *       （Yun 的 `z_i` 约定）⇒ **`∏ parts[i]^(i+1)` 精确等于 `a`**（整体有理因子留在
 *       `parts[0]` 里，不丢）。
 * @note **平方自由部分 = `∏ parts[i]`**（= `a / gcd(a, a')`）：⚠ **不是** `parts[0]`
 *       —— `parts[0]` 只是「重数恰为 1」的那一部分（例：`(x-1)^3` 的 `parts[0] = 1`，
 *       而它的平方自由部分是 `x-1`）；**单位部分也占位**，否则重数信息会错位。
 * @note 各 `parts[i]` **两两互素**且各自平方自由 ⇒ 后续的因式分解算法可以据此
 *       逐个处理（05 篇 §4.2 纪律 8 的第一步）。
 * @note 常数多项式 ⇒ 分解为空（count = 0）；此时恒等式 `∏ parts[i]^(i+1) == a`
 *       **不成立**（空乘积 = 1，常数的内容不在分解里）。
 * @see XmNumberTheory_PolyRationalRoots()
 */
XmStatus XmNumberTheory_PolySquareFree(const XmPoly a, XmPoly* parts, int32_t cap,
                                        int32_t* count);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_NUMBERTHEORY_POLYFACTOR_H */
