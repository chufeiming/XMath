/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Factor.h
 *  模块:   numtheory（L1 数论·多项式·有限域） / factor（整数分解）
 *  职责:   整数完备分解的公共 ABI：因子列表（带重数）、两段式填充与自证契约
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 分解结果是"自证"的，证书恒为 EXACT**：任何被输出的因子 `d` 都满足
 *      `d > 1 && n mod d == 0`，且**全部因子的乘积恒等于 n** ⇒ 结果
 *      本身携带可复算的验证路径（05 篇 §4.1 纪律 5）。⚠ 自证谓词是
 *      `d > 1 && n mod d == 0`，**不是** `d < n`：`n` 本身是素数时分解为单因子
 *      `{n}`，此时 `d == n` 成立（`d < n` 不成立）⇒ 把 `d < n` 写进契约会让
 *      "分解一个素数"变成违约。因此概率性只影响
 *      **运行时间**（Pollard rho 找到哪个因子、多快找到），**不影响结果的正确性**
 *      ⇒ `cert` 恒为 `XM_CERT_EXACT`，**不是** `XM_CERT_UNVERIFIED`。
 *
 *      **R2 输出按数值升序排列**：Pollard rho 含随机成分（随机多项式、随机起点），
 *      若输出顺序依赖随机，则同一输入的输出**序列**不可复现（03 篇 §6 的可复现
 *      承诺针对的是结果序列，不只是集合）⇒ 裁定：因子按**数值升序**输出，
 *      重数体现为同一因子重复出现。
 *
 *      **R3 两段式，且溢出路径只写需求数**：调用方**无法预先知道**因子个数 ⇒
 *      规定 `cap == 0` 为**查询模式**（只写所需元素个数）；带缓冲填充时若容量
 *      不足，返回 `XM_OVERFLOW` 并**写入需求数**（22 篇 §3.1：需求数是调用方扩容
 *      的唯一下一步）。⚠ 溢出路径**不写任何因子**（部分写入会让"谁负责释放"
 *      变成半成品语义）⇒ 溢出时 `factors` 数组内容保持调用方原值。
 *
 *      **R4 其余失败一律不写出参**：`XM_BAD_PARAM`（n ≤ 0、空缓冲、count 为空）、
 *      `XM_UNSUPPORTED`（幅值超出能力边界）、`XM_CONVERGENCE`（迭代预算耗尽仍未
 *      分解）都**不写** `count` 与 `factors` ⇒ 调用方可据此断言出参未变。
 *      ⚠ `XM_CONVERGENCE` **绝不**表示"这是素数"：素性判定是 `XmNumberTheory_IsPrime`
 *      的职责（05 篇 §4.1 纪律 3）。
 *
 *      **R5 因子句柄的所有权在调用方**：本层为每个因子**新建**一个 `XmBigInt`
 *      句柄并写入调用方数组 ⇒ 调用方在用完后必须逐个 `XmBigInt_Release`。
 *      调用方应把数组**预置为 NULL**（这样任何失败路径上释放数组都是安全的）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、arith/bigint
 *  导出:   XmNumberTheory_Factor
 *  不变量: 成功路径下每个因子满足 d > 1 且 n mod d == 0（n 为素数时分解为
 *          单因子 {n}，此时 d == n）；因子按数值升序；
 *          全部因子的乘积恒等于 n；count 等于因子个数（含重数）
 *  线程:   immutable（无全局可变状态；输出句柄由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L1 数论第一批切片：整数分解）
 *============================================================================*/
#ifndef XMATH_NUMBERTHEORY_FACTOR_H
#define XMATH_NUMBERTHEORY_FACTOR_H

#include "XMath/Core/Status.h"
#include "XMath/Core/Precision.h"
#include "XMath/Arith/BigInt.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 整数**完备分解**（两段式；因子带重数、按数值升序）。[STABLE]
 * @param[in]  n       待分解整数（必须 ≥ 1；n ≤ 0 ⇒ XM_BAD_PARAM）。
 * @param[out] factors 因子数组（容量 `cap`）；**查询模式**（cap == 0）时可为 NULL。
 * @param[in]  cap     数组容量（元素个数）。
 * @param[out] count   因子个数（含重数）；查询模式与溢出路径写**需求数**。
 * @param[out] cert    结果的可判定性（**必填**出参；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM n ≤ 0、count 为空、cert 为空、cap < 0，或 cap > 0 而 factors 为空。
 * @retval XM_OVERFLOW  容量不足（`cap > 0` 且小于需求数；此时 `*count` 写入**需求数**，
 *         `factors` **不写**）。
 * @retval XM_UNSUPPORTED n 的幅值超出本构型的分解能力边界（**分解核走 64 位定点**
 *         ⇒ 可分解的输入域是 64 位；⚠ 这**不是** `XmBigInt` 的幅值上限——后者由
 *         `XmBigInt_MaxBits` 报告，**远大于** 64 位）。
 * @retval XM_CONVERGENCE 迭代预算耗尽仍未分解（**不表示**"是素数"）。
 * @retval XM_OOM       内存分配失败。
 * @note **两段式用法**：先以 `cap = 0` 查询 `*count`（**查询模式返回 XM_OK**，
 *       与 `XmBigInt_ToStr` 的房规一致：查询不是失败），再按该数目分配数组
 *       （**元素预置为 NULL**），最后以足够容量调用填充。
 * @note **结果可自证**：每个因子 `d` 满足 `d > 1` 且 `n mod d == 0`，且全部
 *       因子的乘积恒等于 n ⇒ 调用方可**独立复算**（05 篇 §4.1 纪律 5）。
 *       ⚠ 自证谓词**不含** `d < n`：`n` 为素数时分解为单因子 `{n}`（`d == n`）。
 * @note **证书恒为 `XM_CERT_EXACT`**：随机性只影响"多快找到哪个因子"，不影响
 *       结果的正确性 ⇒ 不使用 `XM_CERT_UNVERIFIED`。
 * @note **本入口不返回 `XM_CERT_INCONCLUSIVE`**：分解要么给出**可自证**的因子表
 *       （`cert = XM_CERT_EXACT`），要么以失败码结束（能力边界 / 迭代预算耗尽）
 *       ⇒ 没有"不知道"的合法状态；`XM_CERT_INCONCLUSIVE` 不得被当作"这是素数"。
 * @note **确定性**：同一输入两次调用给出**逐项相同**的因子序列（Pollard rho 的
 *       种子由 `n` 派生 ⇒ 轨迹逐次一致，03 篇 §6）。
 * @note **边界语义**：n = 1 的分解为**空集**（count = 0，XM_OK）；n ≤ 0 是输入
 *       非法（XM_BAD_PARAM），**不是**"分解出空集"。
 * @note **所有权**：本层为每个因子新建 `XmBigInt` 句柄 ⇒ 调用方用完后必须逐个
 *       `XmBigInt_Release`。调用方应把因子数组**预置为 NULL**（这样任何失败路径上
 *       释放数组都是安全的）。
 * @see XmNumberTheory_IsPrime()
 */
XmStatus XmNumberTheory_Factor(const XmBigInt n, XmBigInt* factors, int32_t cap, int32_t* count,
                                XmCert* cert);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_NUMBERTHEORY_FACTOR_H */
