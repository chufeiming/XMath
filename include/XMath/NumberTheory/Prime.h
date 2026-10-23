/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Prime.h
 *  模块:   numtheory（L1 数论·多项式·有限域） / prime（素性判定）
 *  职责:   整数素性判定的公共 ABI：结论、可判定性证书与边界语义
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 结论与证书必须同时给出，且二者不可混为一谈**：`is_prime` 是**结论**
 *      （0/1），`cert` 是**该结论的可判定性**（03 篇 §4）。同一个结论可以有不同的
 *      证书（如" probable prime + UNVERIFIED"与"prime + EXACT"）⇒ 只给结论不给
 *      证书，调用方就无法区分"已证明"与"未证"，这正是 03 篇把 `XmCert` 列为
 *      一等公民的用意。本入口**恒**在成功路径上写 `cert`。
 *
 *      **R2 确定性阈值用「已知的确定性底数集」划界，而不是用"跑得够多"**：对
 *      底数集 {2,3,5,7,11,13,17,19,23,29,31,37}，区间 `n < 3317044064679887385961981`
 *      内的**强 Miller–Rabin 判定是证明性的**（复合数必有见证底数）⇒ 该区间内
 *      `cert = XM_CERT_EXACT`。阈值**以上**走概率路径（BPSW：强 Miller–Rabin
 *      底数 2 + Lucas 判据），概率方法**给不出误差上界** ⇒ 按 02 篇 §6 R-3 与
 *      03 篇 §3.1，`cert = XM_CERT_UNVERIFIED`，**不得**用 0 冒充精确。
 *      ⚠ 该阈值的**确切出处与年份未直接验证**（05 篇 §4.1 纪律 1 已作同样登记）。
 *
 *      **R3 `XM_CERT_INCONCLUSIVE` 不是本入口的结论**：03 篇 §4.1 说
 *      `INCONCLUSIVE` 是"判定失败 / 不知道"。素性判定在能力边界内**总是有结论**
 *      （要么证明为素，要么证明为合数，要么以 `UNVERIFIED` 明确降级）⇒ 本入口
 *      **不返回** `INCONCLUSIVE`；调用方**不得**把它当结论用。
 *
 *      **R4 边界语义逐条写明，不靠"调用方自己懂"**：n < 2 **不是**合数判定，
 *      而是**输入非法**（0 与 1 既非素也非合数）⇒ 返回 `XM_BAD_PARAM` 且**不写**
 *      任何出参（22 篇 §3.1）⇒ 调用方可据此断言出参仍是自己放进去的哨兵值。
 *
 *      **R5 失败不写出参**：本入口的所有失败路径（`XM_BAD_PARAM` /
 *      `XM_UNSUPPORTED` / `XM_OOM`）都**不写** `is_prime` 与 `cert`。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、arith/bigint
 *  导出:   XmNumberTheory_IsPrime
 *  不变量: 成功路径下 is_prime ∈ {0,1} 且 cert ∈ {XM_CERT_EXACT, XM_CERT_UNVERIFIED}；
 *          失败路径不改写任何出参；n < 2 恒返回 XM_BAD_PARAM
 *  线程:   immutable（无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L1 数论第一批切片：素性判定）
 *============================================================================*/
#ifndef XMATH_NUMBERTHEORY_PRIME_H
#define XMATH_NUMBERTHEORY_PRIME_H

#include "XMath/Core/Status.h"
#include "XMath/Core/Precision.h"
#include "XMath/Arith/BigInt.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 判定整数是否素数，并给出**可判定性证书**。[STABLE]
 * @param[in]  n        待判定整数（**必须 ≥ 2**；n < 2 ⇒ XM_BAD_PARAM）。
 * @param[out] is_prime 结论：0（合数）或 1（素数）（失败时不写）。
 * @param[out] cert     该结论的可判定性（**必填**出参；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM n < 2、is_prime 为空或 cert 为空。
 * @retval XM_UNSUPPORTED n 的幅值超出本构型的判定能力边界（见下）。
 * @retval XM_OOM       内存分配失败。
 * @note **确定性区间**：n < 3317044064679887385961981 时，12 底数集的强
 *       Miller–Rabin 是**证明性**判定 ⇒ `cert = XM_CERT_EXACT`（素数与合数皆然）。
 * @note **概率区间**：n 超过上述阈值时走 BPSW 概率路径（强 Miller–Rabin 底数 2
 *       + Lucas 判据）。判为合数 ⇒ `cert = XM_CERT_EXACT`（见证底数即证书）；
 *       判为 probable prime ⇒ `cert = XM_CERT_UNVERIFIED`（概率方法**无误差上界**
 *       可给，按 03 篇 §3.1 不得以 0 冒充精确）。
 * @note **本入口不返回 `XM_CERT_INCONCLUSIVE`**：在能力边界内判定必有结论，
 *       "不知道"由 `XM_CERT_UNVERIFIED` 表达。
 * @note **能力边界**：本构型的幅值上限由 L0-Arith 决定（由 `XmBigInt_MaxBits`
 *       报告）⇒ **可表示的 n 可以越过确定性阈值**（见 `@note 概率区间`）⇒
 *       越过时走 BPSW 概率路径 ⇒ 可能返回 `XM_CERT_UNVERIFIED`（**不得**假定
 *       `cert` 恒为 `XM_CERT_EXACT`）。幅值超出时返回 `XM_UNSUPPORTED`（能力
 *       缺失，**不是**"判为合数"）。
 * @note **结论与证书必须成对读**：`is_prime` 是**结论**（0/1），`cert` 是**该结论
 *       的可判定性**；二者组合起来才是完整信息（03 篇 §4）：
 *       | 结论 | 证书 | 含义 |
 *       |---|---|---|
 *       | `is_prime = 1` | `XM_CERT_EXACT` | 已**证明**是素数 |
 *       | `is_prime = 0` | `XM_CERT_EXACT` | 已**证明**是合数（见证底数即证书） |
 *       | `is_prime = 1` | `XM_CERT_UNVERIFIED` | probable prime，**未证**（概率方法无误差上界） |
 *       | — | `XM_CERT_INCONCLUSIVE` | **本入口不产生**该状态 |
 * @note **确定性**：同一输入两次调用给出**逐位相同**的结论与证书
 *       （03 篇 §6；本入口不含随机成分）。
 * @see XmNumberTheory_Factor()
 */
XmStatus XmNumberTheory_IsPrime(const XmBigInt n, int32_t* is_prime, XmCert* cert);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_NUMBERTHEORY_PRIME_H */
