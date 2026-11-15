/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TriSolve.h
 *  模块:   linalg（L3 稠密线性代数） / trisolve（三角求解与带状 LU）
 *  职责:   三角求解（前代/回代、置换）、带状 LU 分解与带状回代
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 带状结构是本层要补的空白**：带状（FDM / Laplace / Toeplitz）稠密化的
 *      代价是 O(n²)，而带状 LU 是 O(n·b)。主流线性代数库**不提供带状 LU**（只覆盖
 *      带状 Cholesky）⇒ 本条是自研补位，不属"重写成熟库内核"（07 篇 §4.11）。
 *
 *      **R2 主元只在带内搜索**：带内无非零主元 ⇒ 判奇异并返回 `XM_SINGULAR`，
 *      **不可**越出带外找主元——越带即破坏 O(n·b) 的复杂度承诺（07 篇 §4.11）。
 *
 *      **R3 三角求解必须校验输入确实是三角阵**：输入不是三角阵时返回
 *      `XM_BAD_PARAM`，**不**静默按三角处理（07 篇 §4.11、§6 验收锚点 11）。
 *      对称/三角结构的判定用有界容差（`|x| <= eps·max|A|`），不用浮点 `==`
 *      （22 篇 §4）。
 *
 *      **R4 带状 LU 有两条契约不同的路径**（28 篇 D-110 丙案；07 篇 §8 ADR-13
 *      草案）：带内主元路径在「连锁换行」样本上**分解本身失真**（`P·A ≠ L·U`），
 *      现有处置是**诚实失败**（`XM_UNSUPPORTED`）⇒ 那是「不再给错值」，**不是**
 *      「已修对」；而**对角占优**样本实测**换行次数 = 0** ⇒ 「对角占优 ⇒ 无换行
 *      ⇒ 分解必成立」⇒ ⇒ 故另立**无主元**路径（`XmLinalg_BandLuFactorNoPivot`）：
 *      契约 = **对角占优 ⇒ 分解存在且不需要扩展窗口**（存储即原始带 + U 的消元
 *      填充，行宽 `2*kl+ku+1` ⇒ 内存比带内主元路径少近一半）⇒ 主流场景
 *      （FDM / Laplace / Poisson）拿到的是**无条件不产错值**的路径；**带内主元路径
 *      原样保留**（其诚实失败语义已被锚点 13 钉成断言）⇒ 两条路径**互补**。
 *
 *      **R5 ±Inf 入参口径（族级 `@note`；D-124 裁定）**：本族**不因入参含 ±Inf
 *      单独失败**（03 篇 §5.1：多数函数对 ±Inf 入参有定义，直接判 `XM_BAD_PARAM`
 *      会误杀合法的极限用法）——入参校验**只把 NaN 当坏参数**（⇒ `XM_BAD_PARAM`），
 *      **±Inf 一律放行**；**运算结果非有限** ⇒ `XM_NUMERIC`（数值失效，**不是**
 *      参数错）；结果有限 ⇒ 照常返回 `XM_OK`。⇒ 本条是**族级**约定（各入口的
 *      `@retval` 已逐条登记 `XM_NUMERIC`），**不逐入口重复刷屏**。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、linalg/matrix、linalg/opts、linalg/status
 *  导出:   XmLinalgBandLuResult、XmLinalgBandLuNoPivotResult、XmLinalg_TriSolve、
 *          XmLinalg_BandLuQuery、XmLinalg_BandLuFactor、XmLinalg_BandLuSolve、
 *          XmLinalg_BandLuNoPivotQuery、XmLinalg_BandLuFactorNoPivot、
 *          XmLinalg_BandLuNoPivotSolve
 *  不变量: 带内主元路径的行宽恒为 4*kl+ku+1、A(i,j) 存于 band[j][(2*kl+ku)+i-j]；
 *          无主元路径的行宽恒为 2*kl+ku+1、A(i,j) 存于 band[j][(kl+ku)+i-j]
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev  **族级 `@note`：±Inf 入参口径**（D-124 裁定，**只改注释**）：
 *                      本族不因入参含 ±Inf 单独失败（03 篇 §5.1）；运算结果非有限 ⇒
 *                      `XM_NUMERIC`；结果有限 ⇒ 照常返回 `XM_OK`。结构体布局与全部
 *                      入口签名**一字未动**（ABI 零漂移）。
 *      2026-10-25  rev5  **新增「无主元」带状分解路径**（28 篇 D-110 丙案；07 篇 §8
 *                      ADR-13 草案）：新增公共面 `XmLinalgBandLuNoPivotResult` /
 *                      `XmLinalg_BandLuNoPivotQuery` /
 *                      `XmLinalg_BandLuFactorNoPivot` / `XmLinalg_BandLuNoPivotSolve`
 *                      —— ★ **为什么另立一条路径而不是改现有入口**：现有入口是
 *                      `[STABLE]`，且带内主元 + 诚实失败路径**不能删**（28 篇 D-103）；
 *                      而「无主元」契约（对角占优 ⇒ 分解存在且不需要扩展窗口）的
 *                      **失败语义、存储布局、误差界形式**与它**全不相同** ⇒ 塞进
 *                      同一个入口等于让一个符号背两套契约 ⇒ 调用方无法判读失败码。
 *                      ★ **新增公共符号 ⇒ ABI 基线须由负责人重生成**
 *                      （ABI 基线目录是负责人路权 ⇒ 本波不碰；影响面清单见交卷
 *                      报告）。
 *      2026-10-25  rev4  **带宽度契约化**（07 篇 §8 / ADR-13 草案；28 篇 D-106）：
 *                      ① 订正 `XmLinalgBandLuResult` 布局说明里两处**与实现不符**
 *                      的措辞：结果缓冲的列数（`4·kl+ku+1`，原文写 `2·kl+ku+2`）
 *                      与元素寻址的带号基准（`2·kl+ku`，原文写 `kl+ku`）——
 *                      实现的行宽恒为 `4·kl+ku+1`；
 *                      ② 把「带宽承诺」与「诚实失败的触发条件」从**实现事实升为
 *                      公共契约**：显式写明扩展带窗口（下带 `2·kl`、上带
 *                      `2·kl+ku`）**只覆盖一层连锁换行**、两层及以上会越窗 ⇒
 *                      分解失真 ⇒ `XM_UNSUPPORTED` 诚实失败，并写明**何时触发**；
 *                      ③ 删去原文「换行不丢元素，分解关系保持成立」这句**过宽的
 *                      承诺**（它对两层及以上连锁**不成立** ⇒ 属承诺面撒谎）。
 *                      ★ **签名 / 稳定级 / 结构体布局 / 枚举值集合一字未改**
 *                      ⇒ **ABI 零漂移**（23 篇 §5：注释不进 ABI 快照 ⇒ 基线
 *                      **无需**重生成）。
 *      2026-10-25  rev3  `XmLinalg_BandLuFactor` 的 `@retval XM_UNSUPPORTED` 扩写：
 *                      新增「带内换行会使非零元素越过扩展带窗口 ⇒ 分解失真」这一触发
 *                      条件（28 篇 D-103：显式失败，不产出错的分解）⇒ 补一条 @note
 *                      说明失败路径不写出参；`XmLinalg_BandLuSolve` 补一条 @note（本
 *                      入口只消费成功的分解结果）。★ **签名与结构体布局一字未改**
 *                      ⇒ ABI 零漂移（23 篇 §3 五件套第 3 件：承诺面与实现同批落地）。
 *      2026-10-21  rev2  XmLinalg_BandLuSolve 去掉未被消费的配置指针形参
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_TRISOLVE_H
#define XMATH_LINALG_TRISOLVE_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 带状 LU 分解结果。[STABLE]
 * @note **带存储布局（带号布局 + 扩展带窗口）**：n 行（索引 = 矩阵的**列** j）
 *       × (4·kl+ku+1) 列（索引 = 带号 r = (2·kl+ku)+i−j）。矩阵元素 `A(i,j)` 存于
 *       `band[j][(2·kl+ku)+i−j]`，有效下标差范围
 *       `-(2·kl+ku) <= i-j <= 2·kl`。
 * @note **为什么窗口比"原始带"宽**：带内换行（主元在带内搜索）会把 L 的乘子往下
 *       搬、把 U 的填充元素往上搬 ⇒ 它们的带号会越出原始带。窗口按搬移距离扩展。
 * @note ★ **带宽承诺（本层当前实现的契约）**：扩展带窗口的**下带半宽 = `2·kl`**、
 *       **上带半宽 = `2·kl+ku`** ⇒ 结果缓冲的列数恒为 `4·kl+ku+1`（容量一律以
 *       `XmLinalg_BandLuQuery` 的 `factorCols` 为准，**调用方不得自算**）。
 * @note ★ **该窗口只覆盖「一层」连锁换行**：一次换行把乘子往下搬 `kl` ⇒ 落在
 *       `i-j = 2·kl`（**恰在窗口边缘**）；**两层及以上**的连锁换行会把乘子搬到
 *       `i-j > 2·kl` ⇒ **越出窗口** ⇒ 该元素无处可存（被丢弃）⇒ 分解关系失真
 *       （`P·A != L·U`）⇒ ⇒ `XmLinalg_BandLuFactor` 对这类输入返回
 *       `XM_UNSUPPORTED`（**诚实失败**：不产出错的分解、失败不写出参）。
 *       **触发条件**：某次带内换行会搬走一个**非零**元素、且该元素的目标槽位落在
 *       扩展带窗口之外（被搬走的元素恰为 0 时不丢信息 ⇒ 不判失败）。
 * @note 下三角存放乘子（单位对角隐含），上三角（含 kl+ku 条超对角线的填充）存放 U。
 */
typedef struct XmLinalgBandLuResult {
    XmMatrixView lu;        ///< 带存储的分解结果（n 行 × (4·kl+ku+1) 列）
    int64_t kl;             ///< 下带半宽
    int64_t ku;             ///< 上带半宽
    int64_t* pivot;         ///< 带内主元序列；长度 = n；**调用方拥有**
    int64_t pivotCount;     ///< 实际主元交换次数
    XmErrBound err;         ///< 分解结果的**相对 2-范数**后向误差界（E1 舍入）
    XmCert cert;            ///< 可判定性：成功路径为 XM_CERT_BOUNDED
} XmLinalgBandLuResult;

/**
 * @brief 残差型诊断量（**不是**误差上界）。[STABLE]
 * @note 语义：某个**可验证的残差**的大小；**不蕴含**答案的误差（残差小 ≠ 误差小）
 *       （03 篇 §3.4、28 篇 D-14）。本层用它承载"解代回原方程"的残差，与
 *       `XmErrBound` 分开。
 */
typedef struct XmLinalgResidual {
    double normInf;  ///< 残差的无穷范数
    double normFrob; ///< 残差的 Frobenius 范数
} XmLinalgResidual;

/// 三角求解所需的工作区（double 个数）：n·nr + n（解向量 + 乘积向量）[STABLE]
#define XM_LINALG_TRISOLVE_WORKSPACE(n, nr) ((n) * (nr) + (n))

/**
 * @brief 三角求解（前代 / 回代，可带行置换）。[STABLE]
 * @param[in]  a            三角矩阵视图（只读）；要求方阵
 * @param[in]  opts         选项；可为 NULL（等价全默认）
 * @param[in]  upper        非 0 = 上三角；0 = 下三角
 * @param[in]  unitDiagonal 非 0 = 对角线为 1（不读 a 的对角元）
 * @param[in]  ipiv         行置换序列（可为 NULL）；语义与 LU 结果的 `pivot` 一致
 * @param[in]  ipivCount    ipiv 的长度
 * @param[in]  b            右端项视图（只读）
 * @param[out] x            解向量视图（写入）
 * @param[out] err          解的误差界（必填出参）：**前向误差界不可得 ⇒ 恒为
 *                          `abs = +inf`**（需要 cond 的上界，本层不提供）
 * @param[out] residual     残差型诊断量（可为 NULL ⇒ 不计算）：`b − A·x` 的范数
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / x / err 为空，视图非法，维度不匹配，或 **a 不是三角阵**。
 * @retval XM_NUMERIC    运算中产生 NaN / ±Inf。
 * @retval XM_SINGULAR  非单位对角模式下对角元恰为 0 ⇒ 三角阵奇异。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @retval XM_OOM       工作区分配失败。
 * @note **a 不是三角阵 ⇒ `XM_BAD_PARAM`**：不静默按三角处理（07 篇 §6 锚点 11）。
 * @note 三角性判定容差：`|a_ij| <= 100·eps·max_ij|a_ij|`（容差来源：后向稳定界
 *       γ_n 的保守取用）。
 * @see XmLinalg_BandLuSolve
 */
XmStatus XmLinalg_TriSolve(const XmMatrixView* a, const XmLinalgOpts* opts, int32_t upper,
                            int32_t unitDiagonal, const int64_t* ipiv, int64_t ipivCount,
                            const XmMatrixView* b, XmMatrixView* x, XmErrBound* err,
                            XmLinalgResidual* residual);

/**
 * @brief 查询带状 LU 所需的工作区与结果尺寸（两段式第一步）。[STABLE]
 * @param[in]  a    输入矩阵视图（只读）；要求方阵
 * @param[in]  kl   下带半宽；>= 0
 * @param[in]  ku   上带半宽；>= 0
 * @param[in]  opts 选项；可为 NULL（等价全默认）
 * @param[out] q    容量查询结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 或 q 为空，视图非法，非方阵，kl/ku 为负，或 opts 不合规。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @note 容量口径：`factorRows/factorCols` = 结果带矩阵尺寸（n × (4·kl+ku+1)）；
 *       `permLength` = 主元数组长度（n）。
 * @see XmLinalg_BandLuFactor
 */
XmStatus XmLinalg_BandLuQuery(const XmMatrixView* a, int64_t kl, int64_t ku,
                              const XmLinalgOpts* opts, XmLinalgQuery* q);

/**
 * @brief 执行带状 LU 分解（主元只在带内搜索；两段式第二步）。[STABLE]
 * @param[in]  a      输入矩阵视图（只读）；要求方阵
 * @param[in]  kl     下带半宽；>= 0
 * @param[in]  ku     上带半宽；>= 0
 * @param[in]  opts   选项；可为 NULL（等价全默认）
 * @param[in]  work   工作区缓冲；可为 NULL（实现内部分配并在返回前释放）
 * @param[out] result 分解结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / result 为空，视图非法，非方阵，kl/ku 为负，或工作区容量不足。
 * @retval XM_SINGULAR  带内没有非零主元（**不越出带外寻找主元**）。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512），或**带内换行会让
 *                  非零元素越过扩展带窗口**（下带 `2·kl` / 上带 `2·kl+ku`）⇒ 分解会
 *                  失真（`P·A ≠ L·U`）⇒ **不产出分解**（宁可失败不可给错值，28 篇 D-103）。
 * @retval XM_NUMERIC    运算中产生 NaN / ±Inf。
 * @retval XM_OOM       工作区分配失败。
 * @retval XM_OVERFLOW  结果缓冲尺寸不足（按 22 篇 §3.1 例外 E1：写入所需行数与列数）。
 * @note 复杂度 O(n·(kl+ku)²)：主元搜索与消元都限制在带内。
 * @note ★ **带宽承诺（当前实现）**：带存储的扩展带窗口为**下带 `2·kl`、上带
 *       `2·kl+ku`** ⇒ 结果缓冲列数 = `4·kl+ku+1`（**容量一律以
 *       `XmLinalg_BandLuQuery` 的 `factorCols` 为准，调用方不得自算**）。
 * @note ★ **成功路径的契约**：返回 `XM_OK` ⇒ 带存储里的 L / U **满足
 *       `P·A = L·U`（舍入误差内）**，且全部非零元落在扩展带窗口内
 *       （`-(2*kl+ku) <= i-j <= 2*kl`）⇒ 调用方拿到的**永远不是**一个失真的分解。
 * @note **换行导致越窗 ⇒ 显式失败**：`XM_UNSUPPORTED` 路径上分解结果与主元数组**全部
 *       保持调用方的原值**（失败不写出参，core/status 盒式头 R2）⇒ 调用方拿到的
 *       **永远不是**一个失真的分解。
 * @note ★ **何时会触发越窗**：主元只在带内（`kl` 行窗口）搜索；一次换行把乘子往下
 *       搬 `kl` ⇒ 落在 `i-j = 2·kl`（窗口边缘）；**连续两次及以上**的换行会把乘子
 *       搬到 `i-j > 2·kl` ⇒ **越出扩展带窗口** ⇒ 分解会失真 ⇒ 本入口**拒绝**该
 *       输入（返回 `XM_UNSUPPORTED`）。被搬走的元素恰为 0 时不丢信息 ⇒ 不判失败。
 * @see XmLinalg_BandLuQuery
 */
XmStatus XmLinalg_BandLuFactor(const XmMatrixView* a, int64_t kl, int64_t ku,
                                const XmLinalgOpts* opts, void* work, XmLinalgBandLuResult* result);

/**
 * @brief 带状回代（用带状 LU 分解结果求解）。[STABLE]
 * @param[in]  lu       带状 LU 分解结果（只读）
 * @param[in]  b        右端项视图（只读）
 * @param[out] x        解向量视图（写入）
 * @param[out] err      解的误差界（必填出参）：**前向误差界不可得 ⇒ 恒为
 *                      `abs = +inf`**
 * @param[out] residual 残差型诊断量（可为 NULL ⇒ 不计算）：`b − P⁻¹LUx` 的范数
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM lu / b / x / err 为空，或维度与带存储不匹配。
 * @retval XM_NUMERIC    运算中产生 NaN / ±Inf。
 * @retval XM_SINGULAR  U 的对角元为 0（分解结果非法）。
 * @retval XM_OOM       工作区分配失败。
 * @note 残差按 `b − P⁻¹LUx` 计算：带状分解已覆盖原矩阵 ⇒ 无法再取原 A。
 * @note **本入口只消费成功的分解结果**：`XmLinalg_BandLuFactor` 因「带内换行会使
 *       非零元素越过扩展带窗口」而以 `XM_UNSUPPORTED` 拒绝的输入**不得**送入本入口。
 * @note **本入口消费的带存储口径**与 `XmLinalg_BandLuFactor` 产出的**完全一致**
 *       （下带 `2·kl`、上带 `2·kl+ku` ⇒ 行宽 `4·kl+ku+1`）⇒ 前代 / 回代 / 残差
 *       **一律按扩展窗口**取元素（**不是**原始带）—— 否则换行后落在
 *       `kl < i-j <= 2·kl` 的乘子会被漏掉 ⇒ 解错（28 篇 D-100 rev1 ①）。
 * @note **本入口不接收选项**：带状回代的代价由**带宽**决定（O(n·(kl+ku)²)），
 *       与分块大小无关 ⇒ 选项形参永远不会被消费（死配置指针形参）⇒ 公共面上
 *       把它去掉；分块参数留给真正分块的稠密路径。
 * @see XmLinalg_BandLuFactor
 */
XmStatus XmLinalg_BandLuSolve(const XmLinalgBandLuResult* lu,
                               const XmMatrixView* b, XmMatrixView* x, XmErrBound* err,
                               XmLinalgResidual* residual);

/**
 * @brief 无主元带状 LU 分解结果。[STABLE]
 * @note **带存储布局（原始带 + U 的消元填充）**：n 行（索引 = 矩阵的**列** j）
 *       × (2·kl+ku+1) 列（索引 = 带号 r = (kl+ku)+i−j）⇒ 可表示的下标差范围
 *       `-(kl+ku) <= i-j <= kl`。
 * @note **为什么行宽是 `2·kl+ku+1`**：无主元消元的第 k 步要更新到第 `k+kl+ku` 列
 *       ⇒ **U 的填充元素最远可达超对角线 `kl+ku`**；而 L 的乘子最远可达下带 `kl`
 *       ⇒ 二者合起来需要 `kl + (kl+ku) + 1 = 2·kl+ku+1` 个带号槽位 ⇒ **不必**为
 *       换行预留额外窗口（这正是本路径「不需要扩展窗口」的含义）。
 * @note ★ **与带内主元路径的布局不同**（那一路径的带号基准是 `2·kl+ku`、行宽是
 *       `4·kl+ku+1`）⇒ ⇒ 两条路径的结果缓冲**不可互换**，消费方必须按本结构的
 *       `kl` / `ku` 与本布局取元素。
 * @note **没有主元数组**：无主元 ⇒ 置换恒为恒等（`P = I`）⇒ 无需 `pivot` /
 *       `pivotCount` 字段（结构体因此比带内主元路径更小）。
 */
typedef struct XmLinalgBandLuNoPivotResult {
    XmMatrixView lu;   ///< 带存储的分解结果（n 行 × (2·kl+ku+1) 列）
    int64_t kl;        ///< 下带半宽（**生效值**：超过 n−1 的部分按 n−1 取）
    int64_t ku;        ///< 上带半宽（同上）
    XmErrBound err;    ///< 分解结果的**绝对**后向误差界（E1 舍入；无主元专有形式）
    XmCert cert;       ///< 可判定性：成功路径为 XM_CERT_BOUNDED
} XmLinalgBandLuNoPivotResult;

/**
 * @brief 查询无主元带状 LU 所需的工作区与结果尺寸（两段式第一步）。[STABLE]
 * @param[in]  a    输入矩阵视图（只读）；要求方阵
 * @param[in]  kl   下带半宽；>= 0（超过 n−1 的部分按 n−1 取）
 * @param[in]  ku   上带半宽；>= 0（同上）
 * @param[in]  opts 选项；可为 NULL（等价全默认）
 * @param[out] q    容量查询结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a 或 q 为空，视图非法，非方阵，kl/ku 为负，或 opts 不合规。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @note 容量口径：`factorRows/factorCols` = 结果带矩阵尺寸（n × (2·kl+ku+1)）；
 *       `workspaceWords` = 工作区 double 个数（n·(2·kl+ku+1)）；`permLength` = **0**
 *       （无主元 ⇒ 无置换数组）。
 * @note ★ **容量一律以本入口的报告为准，调用方不得自算**（07 篇 §8 ADR-13 甲案的
 *       兜底纪律；带内主元路径的 `XmLinalg_BandLuQuery` 报告的是**另一套**行宽
 *       ⇒ **两条路径的查询结果不可互换**）。
 * @see XmLinalg_BandLuFactorNoPivot
 */
XmStatus XmLinalg_BandLuNoPivotQuery(const XmMatrixView* a, int64_t kl, int64_t ku,
                                      const XmLinalgOpts* opts, XmLinalgQuery* q);

/**
 * @brief 执行**无主元**带状 LU 分解（主元恒取对角元；两段式第二步）。[STABLE]
 * @param[in]  a      输入矩阵视图（只读）；要求方阵
 * @param[in]  kl     下带半宽；>= 0（超过 n−1 的部分按 n−1 取）
 * @param[in]  ku     上带半宽；>= 0（同上）
 * @param[in]  opts   选项；可为 NULL（等价全默认）
 * @param[in]  work   工作区缓冲；可为 NULL（实现内部分配并在返回前释放），否则其
 *                    容量必须 >= `XmLinalg_BandLuNoPivotQuery` 报告的
 *                    `workspaceWords` 个 double
 * @param[out] result 分解结果（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / result 为空，视图非法，非方阵，kl/ku 为负，或 opts 不合规。
 * @retval XM_OVERFLOW 结果缓冲尺寸不足（按 22 篇 §3.1 例外 E1：写入所需行数与列数）。
 * @retval XM_DOMAIN   **输入矩阵不在声明的带内**：带外存在不可忽略的元素
 *                      （`|a_ij| > 100·eps·max|A|`）⇒ 本入口的适用域被违反。
 * @retval XM_SINGULAR 消元第 k 步的对角主元**恰为 0** ⇒ 无主元 LU 不存在。
 * @retval XM_UNSUPPORTED 维数超出内置覆盖范围（f64 档 n <= 512）。
 * @retval XM_OOM      工作区分配失败。
 * @retval XM_NUMERIC  运算中产生 NaN / ±Inf。
 * @note ★ **契约（适用域）**：**对角占优 ⇒ 分解存在且不需要扩展窗口**（存储即
 *       原始带 + U 的消元填充，行宽 `2·kl+ku+1`）⇒ `XM_OK` ⇒ **`A = L·U`**
 *       （`P = I`，无置换项）。
 * @note ★ **覆盖边界**：**非对角占优且需要主元**的样本（某个顺序主子式为 0）在本
 *       入口返回 `XM_SINGULAR`，而带内主元路径 `XmLinalg_BandLuFactor` 可能成功
 *       ⇒ ⇒ 两条路径**互补**：主流场景（FDM / Laplace / Poisson，对角占优）走本
 *       入口；需要主元的场景走带内主元路径。
 * @note ★ **`XM_SINGULAR` 的精确含义**：本码表示「**无主元 LU 的主元恰为 0**」
 *       （等价于：第 k 阶顺序主子式为 0 ⇒ 无主元 LU 不存在），**不蕴含** `A` 必
 *       奇异——`A` 非奇异但需要主元时，本入口失败而带内主元路径可成功（见上一条
 *       覆盖边界）。**极小但非零**的主元**不**按奇异处理（照常分解，误差界如实
 *       放大）⇒ 不把「数值困难」谎报成「奇异」（03 篇 §5）。
 * @note **误差界口径（无主元专有形式）**：`err.abs` = `γ_n·‖|L||U|‖_F +
 *       ‖A − A_band‖_F`（**绝对**上界，描述 `‖A − L̂Û‖_F`），其中 `γ_n =
 *       n·eps/(1−n·eps)`（E1 舍入）、`|L||U|` 是逐元素乘积矩阵（无主元消元的
 *       标准逐元素后向误差界 `|ΔA| ≤ γ_n·|L||U|`）、`A_band` 是 `A` 在声明带上的
 *       限制（带外被忽略的部分，按容差判为零）。`err.rel = 0`。
 *       **与带内主元路径的界形式不同**（那一路径用 `γ_n·‖L‖_F·‖U‖_F`）—— 无主元
 *       路径必须用**逐元素**形式，因为无主元的乘子可以任意大（`‖|L||U|‖` 会把
 *       这种增长如实计入界内，而 `‖L‖·‖U‖` 不含逐元素的增长信息）。
 * @note **失败不写出参**：失败路径上带存储、`err`、`cert` 全部保持调用方原值
 *       （22 篇 §3.1；`XM_OVERFLOW` 例外 E1 写所需尺寸）。
 * @note **复杂度**：消元与误差界归算都限制在带内 ⇒ O(n·(kl+ku)²)；输入矩阵的
 *       装载与适用域检查是 O(n²)（与带内主元路径同口径）。
 * @note **断言锚**：锚点 53（`tests/Unit/Linalg/TestLinalgBand.cpp`）。
 * @see XmLinalg_BandLuNoPivotQuery
 * @see XmLinalg_BandLuFactor
 */
XmStatus XmLinalg_BandLuFactorNoPivot(const XmMatrixView* a, int64_t kl, int64_t ku,
                                      const XmLinalgOpts* opts, void* work,
                                      XmLinalgBandLuNoPivotResult* result);

/**
 * @brief 无主元带状回代（用无主元带状 LU 分解结果求解）。[STABLE]
 * @param[in]  lu       无主元带状 LU 分解结果（只读）
 * @param[in]  b        右端项视图（只读）
 * @param[out] x        解向量视图（写入）
 * @param[out] err      解的误差界（必填出参）：**前向误差界不可得 ⇒ 恒为
 *                      `abs = +inf`**
 * @param[out] residual 残差型诊断量（可为 NULL ⇒ 不计算）：`b − L·U·x` 的范数
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM lu / b / x / err 为空，或维度与带存储不匹配。
 * @retval XM_SINGULAR U 的对角元为 0（分解结果非法）。
 * @retval XM_NUMERIC  运算中产生 NaN / ±Inf。
 * @retval XM_OOM 工作区分配失败。
 * @note **残差口径**：`b − L·U·x`（无主元 ⇒ `P = I` ⇒ 无置换项）。
 * @note **只消费本路径产出的分解结果**（带号基准 `kl+ku`、行宽 `2·kl+ku+1`）；
 *       带内主元路径的分解结果（行宽 `4·kl+ku+1`）**不得**送入本入口。
 * @note **失败不写出参**：失败路径上解向量与误差界保持调用方原值（22 篇 §3.1）。
 * @note **断言锚**：锚点 53（`tests/Unit/Linalg/TestLinalgBand.cpp`）。
 * @see XmLinalg_BandLuFactorNoPivot
 */
XmStatus XmLinalg_BandLuNoPivotSolve(const XmLinalgBandLuNoPivotResult* lu,
                                      const XmMatrixView* b, XmMatrixView* x, XmErrBound* err,
                                      XmLinalgResidual* residual);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_TRISOLVE_H */
