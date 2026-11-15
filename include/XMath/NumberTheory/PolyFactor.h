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
 *
 *      **R5 完整不可约因式分解按 05 篇 §4.2 纪律 8 的三步式落地**：第一步**复用**
 *      已落地的 `XmNumberTheory_PolySquareFree`（平方自由分解 ⇒ 各部分两两互素且
 *      各自平方自由）；第二步/第三步在 `F_p[x]` 上跑 **Berlekamp**（矩阵求核 ⇒ 得
 *      Berlekamp 子代数 ⇒ 其零空间维数 = 不可约因子个数）与 **Cantor–Zassenhaus**
 *      （不同次数分解 + `x+c` 平移的等次数分裂）；最后把模 `p` 的因子**有理重构**
 *      回 `Q[x]`（Mignotte 界给出分子/分母上界，有理重构在 `p > 2·A·B` 下**唯一**）
 *      ⇒ 全程**精确整数运算**，不含任何浮点。
 *
 *      **R6 模数与分裂序列都是确定性的**：模 `p` 按「从小到大取素数」逐个试
 *      （**不用任何随机源、不用系统时钟种子**），Cantor–Zassenhaus 的平移量按
 *      `c = 0, 1, 2, …` 依次试 ⇒ 同一输入必得同一分解 ⇒ **位级可复现**（03 篇 §6）。
 *      两个「试」的次数都有硬上界（见实现文件头）⇒ 超限**如实返回**（`XM_UNSUPPORTED`
 *      / `XM_CONVERGENCE`），绝不静默降级。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、arith/bigint、numtheory/poly
 *  导出:   XmNumberTheory_PolyGcd、XmNumberTheory_PolyLcm、
 *          XmNumberTheory_PolyResultant、XmNumberTheory_PolyRationalRoots、
 *          XmNumberTheory_PolySquareFree、XmNumberTheory_PolyFactor
 *  不变量: GCD / LCM 恒首一（首项系数 = 1）；平方自由分解各部分两两互素且
 *          `∏ parts[i]^(i+1)` **精确**复原原多项式；不可约因式分解的因子恒首一、
 *          按次数升序、同次数按系数字典序；失败路径不改写任何出参
 *  线程:   immutable（无全局可变状态；句柄由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式与有限域）
 *      2026-10-24  rev2  增补 `XmNumberTheory_PolyFactor`（完整不可约因式分解：
 *                     Berlekamp + Cantor–Zassenhaus；公共面**只增不改**）
 *      2026-10-24  rev3  补登记 `@retval XM_NUMERIC`（26 篇 A-144 反向判据）：逐条读
 *                     实现判读后补 3 条（含触发条件）；另 5 条判为**静态可达性过近似**
 *                     （经由层内 helper 理论可达、实际不可达）⇒ **不补**（公共承诺面不扩大）
 *      2026-11-15  rev4  **@retval 对账**（W-R12-RVF-NT：retvallist rev5 修好成员调用
 *                     解析后，长期盲区露出的本头 6 条）：补登记 4 条（`PolyRationalRoots`
 *                     的 `XM_DOMAIN` / `XM_UNSUPPORTED` / `XM_NUMERIC`，`PolySquareFree`
 *                     的 `XM_NUMERIC`），每条写清**触发条件**；另 2 条（`PolySquareFree`
 *                     的 `XM_DOMAIN` / `XM_UNSUPPORTED`）判为**静态可达性过近似** ⇒ 登记
 *                     进 `tools/gates/retvallist-exempt.txt`，**不**写进公共头（公共
 *                     承诺面不扩大）。**只改注释** ⇒ 公共面签名一字未动 ⇒ ABI 零漂移。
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
 * @retval XM_NUMERIC   清分母时的最小公倍数（或系数与倍数之积）幅值超出本构型的公共能力边界（> 65536 位）⇒ 算得动但溢出。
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
 * @retval XM_NUMERIC   中间量（GCD 与乘积）幅值超出本构型的公共能力边界（> 65536 位）⇒ 算得动但溢出。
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
 * @retval XM_NUMERIC   中间量（首项系数的幂与累乘）幅值超出本构型的公共能力边界（> 65536 位），或实现侧自检发现结果式不是整数（内部不自洽）。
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
 * @retval XM_DOMAIN     a 为**零多项式**（每个数都是根 ⇒ 无有限解；05 篇 §5 的能力
 *                       边界登记）。
 * @retval XM_UNSUPPORTED 常数项或首项系数**装不进 64 位**（有理根定理的候选集按
 *                       `int64` 枚举 ⇒ 能力边界，**不是** `XM_DOMAIN`；05 篇 §5）。
 * @retval XM_OVERFLOW   容量不足（此时 `*count` 写入**需求数**，`nums` / `dens`
 *                       **不写**）。
 * @retval XM_OOM        内存分配失败。
 * @retval XM_NUMERIC    清分母时中间量（各分母的**最小公倍数**）**超出公共整数表示
 *                       的幅值边界** ⇒ 算得动但装不下。
 * @note 查询模式（cap == 0）**不是失败**：返回 XM_OK 并写出需求数（与
 *       `XmBigInt_ToStr` 的房规一致）。
 * @note 每个**不同的**有理根报告**一次**（重数不展开 ⇒ 可用平方自由分解另行得到）。
 * @note 根以**既约分数**给出（分母 > 0 且与分子互素）⇒ 唯一表示。
 * @note 依据**有理根定理**：既约分数根 `p/q` 必满足 `p | 常数项` 且
 *       `q | 首项系数` ⇒ 候选集有限且可枚举。
 * @note 输出**按根的数值升序**排列（比较走欧几里得分数比较 ⇒ 全程整数）。
 * @warning 成功时 `nums[i]` / `dens[i]` 是**新建**的 `XmBigInt` 句柄，调用方必须
 *          自行 `XmBigInt_Release`（本层**不**接管调用方原有的句柄）。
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
 * @retval XM_NUMERIC    清分母时中间量（各分母的**最小公倍数**）**超出公共整数表示
 *                       的幅值边界** ⇒ 算得动但装不下。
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
 * @warning 成功时 `parts[i]` 是**新建**句柄；调用方必须用
 *          `XmNumberTheory_PolyRelease` 逐个释放（本层**不**释放调用方原有的句柄）。
 * @see XmNumberTheory_PolyRationalRoots()
 */
XmStatus XmNumberTheory_PolySquareFree(const XmPoly a, XmPoly* parts, int32_t cap,
                                        int32_t* count);

/**
 * @brief 不可约因式分解（`Q[x]`：**首一**不可约因子 + 首项系数）。[STABLE]
 * @param[in]  a        多项式句柄。
 * @param[out] factors  因子数组（**新建**句柄；每个是**首一**不可约因子；失败时不写）。
 * @param[in]  cap      缓冲容量（因子个数；**0 ⇒ 查询模式**）。
 * @param[out] count    因子个数（查询模式恒被写入；失败时不写）。
 * @param[out] leadNum  首项系数的分子（**新建**句柄；所有权在调用方；失败时不写）。
 * @param[out] leadDen  首项系数的分母（**新建**句柄；所有权在调用方；**恒正**；
 *                       失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM   a / count / leadNum / leadDen 为空，或 cap < 0，或
 *                        cap > 0 而 factors 为空。
 * @retval XM_DOMAIN      a 为零多项式（零多项式没有有限分解）。
 * @retval XM_OVERFLOW    容量不足（此时 `*count` 写入**需求数**，`factors` **不写**）。
 * @retval XM_CONVERGENCE 分裂阶段的试 c 次数耗尽仍不能分裂 ⇒ 不写。
 * @retval XM_UNSUPPORTED 所需模数超出 `F_p[x]` 的 32 位模数能力边界，或次数超出 32，
 *                        或候选素数 / 碎片分组的预算耗尽 ⇒ 不写。
 * @retval XM_NUMERIC     实现侧自检发现「因子之积 ≠ 首一化原式」（内部不自洽）⇒ 不写。
 * @retval XM_OOM         内存分配失败 ⇒ 不写。
 * @note 查询模式（cap == 0）**不是失败**：返回 XM_OK 并写出需求数与首项系数。
 * @note **恒等式**：`a == (leadNum/leadDen) · ∏ factors[i]`，在 `Q[x]` 上**精确**成立。
 * @note **带重数**：同一不可约因子出现 m 次 ⇒ 列出 m 次（`(x-1)^3` ⇒ 三个 `x-1`）。
 * @note **排序**：按**次数升序**；同次数按**系数字典序**（自**低次向高次**逐项比较，
 *       比较走有理数精确比较）⇒ 顺序确定 ⇒ 位级可复现。
 * @note **首一化**：每个因子在 `Q[x]` 上首一 ⇒ 因子本身唯一；整体标量由
 *       `leadNum/leadDen` 承载 ⇒ 分解整体唯一。
 * @note **两段式房规**：`cap == 0` 时 `factors` **可为 NULL**（查询模式不需要缓冲，
 *       与本层其它两段式入口同款）；`cap > 0` 时 `factors` 必须非空。
 * @note **容量不足（`XM_OVERFLOW`）时只写 `*count`**（需求数）；`factors` 与
 *       `leadNum` / `leadDen` 均**不写**。
 * @note **能力边界（可预知，非缺陷）**：模 `p` 须满足 `p > 2·A·B`（`A` = Mignotte
 *       界给出的分子绝对值上界，`B` = 分母上界）且 `p < 2^32`（`F_p[x]` 的系数是
 *       `uint32`）⇒ **系数大或次数高时本入口返回 `XM_UNSUPPORTED`**；次数另有
 *       **32** 的上限（Berlekamp 矩阵按 `O(n³)` 求解）。
 * @note **碎片分组是必要环节**：某个有理因子在模 `p` 下可能**分裂**成多片（例：
 *       `x^4+1 = Φ8` 在**每个奇素数** `p` 下都**分裂**（`ord_8(p) ≤ 2`）⇒ 但**分裂
 *       形态**随 `p mod 8` 而变：`p ≡ 1 (mod 8)` ⇒ 裂成 **4 个一次因子**；
 *       `p ≡ 3, 5, 7 (mod 8)` ⇒ 裂成 **2 个不可约二次因子**）⇒ ⇒ 「换素数重试」对它
 *       **无效**（换 `p` 只改形态、不改「必分裂」这一事实）⇒ 此时**单片**有理重构
 *       取回的是**伪因子** ⇒ 必须把碎片分组（判据：每组重构的结果**整除**原式，
 *       且各组之积**精确**等于原式）⇒ 分组搜索是**指数级**的 ⇒ 有硬预算
 *       （预算耗尽 ⇒ `XM_UNSUPPORTED`，**不**返回「猜的」分解）。
 * @note **本实现对 `x^4+1` 实际选用 `p = 97`**（`A = 2^4·1·⌈√5⌉ = 48`、`B = 1`
 *       ⇒ `2AB = 96` ⇒ 候选素数起点 97）⇒ 落在**4 个一次碎片**的形态上；模数恒为
 *       **奇素数**（`p = 2` 退化：`x^4+1 ≡ (x+1)^4 (mod 2)`，不属上述两种形态）。
 * @warning 成功时 `factors[i]` 是**新建**句柄；调用方必须用
 *          `XmNumberTheory_PolyRelease` 逐个释放（本层**不**释放调用方原有的句柄）。
 * @warning 成功时 `leadNum` / `leadDen` 是**新建**的 `XmBigInt` 句柄，调用方必须
 *          自行 `XmBigInt_Release`（本层**不**接管调用方原有的句柄）。
 * @see XmNumberTheory_PolySquareFree(), XmNumberTheory_PolyGcd()
 */
XmStatus XmNumberTheory_PolyFactor(const XmPoly a, XmPoly* factors, int32_t cap,
                                   int32_t* count, XmBigInt* leadNum, XmBigInt* leadDen);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_NUMBERTHEORY_POLYFACTOR_H */
