/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Exact.h
 *  模块:   verify（横切-V 可验证计算） / exact（精确判定与自适应精度提升）
 *  职责:   近相消场景下的**精确符号判定**与精度阶梯（f64 → 精确有理数）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **精度提升必须是自适应的**（硬约束）：算术在 f64 上判不出来时，本层**不是**
 *      直接报错，而是**提升精度重算**——先试 f64 直算（廉价），判不出来再升级到
 *      精确有理数路径（昂贵但决定性）⇒ 只有连精确路径都判不出（触及精度预算）
 *      才返回 `XM_CERT_INCONCLUSIVE`。
 *
 *      **为什么终局是"精确有理数"而不是多精度浮点**（16 篇 §4.7）：近相消的判定
 *      需要的是**精确符号**，而"分母不参与舍入"的有理数算术给出的符号是**决定性**
 *      的——多精度浮点给不出这种保证。故本层的精度阶梯实际是两级：
 *      `53 位（f64 直算） → 精确（有理数）`；原设计的 113/226/453 位中间级在有
 *      精确有理数时**不必要**（登记为未实现，见 16 篇 §4.7 的诚实边界）。
 *
 *      **复用 L0-Arith 的精确算术，不另造第二份**（D-13 单一实现点）：有理数与
 *      多字整数由 `XMath/Arith/Rational.h` 提供 ⇒ 本层不重复实现任意精度算术。
 *
 *      **升级的"工作精度"必须可观测**：`XmCertResult.workBits` 报告本次判定实际
 *      使用的工作精度（位）⇒ 调用方与测试能区分"f64 直算就定了"与"升级后定了"。
 *------------------------------------------------------------------------------
 *  依赖:   verify/contract（XmCertResult）、core/precision、core/status
 *  导出:   XmVerify_CertifySign、XmVerify_CertifySumSign、XmVerify_CertifyRatioSign、
 *          XmVerify_MaxPrecisionBits
 *  不变量: ① 返回 XM_OK 时 res->cert == XM_CERT_EXACT（精确判定，err 恒为 {0,0}）；
 *          ② 失败路径不写 res 的任何字段；
 *          ③ res->workBits >= 53（f64 直算）或 > 53（已升级到精确路径）；
 *          ④ 触及精度预算时返回 XM_CERT_INCONCLUSIVE（**不猜**）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *============================================================================*/
#ifndef XMATH_VERIFY_EXACT_H
#define XMATH_VERIFY_EXACT_H

#include "XMath/Verify/Contract.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 精确判定 `a − b` 的符号。[STABLE]
 * @param[in]  a    左操作数（有限实数）。
 * @param[in]  b    右操作数（有限实数）。
 * @param[out] res  判定结论；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         判定完成；`res->cert == XM_CERT_EXACT`。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配、参数为 NaN 或 ±Inf。
 * @note f64 直算路径：当 `fl(a − b)` 非零时，其符号**必**是真差值的符号（舍入误差
 *       <= 半个 ULP < |fl(a − b)|）⇒ `res->workBits == 53`。
 * @note 零判定走**位型比较**（22 篇 §4 禁浮点 `==` 作逻辑判断）：两个 double 的
 *       位型相同（或都是 ±0）⇒ 差值精确为零。
 * @note `res->err` 恒为 `{0, 0}`：本接口判定的是**符号**，"精确"指的是符号结论
 *       精确（03 篇 §4：`XmCert` 描述被判定的那一个量）。
 * @see XmVerify_CertifySumSign(), XmVerify_CertifyRatioSign()
 */
XmStatus XmVerify_CertifySign(double a, double b, XmCertResult* res);

/**
 * @brief 精确判定 `(a + b) − c` 的符号（近相消的典型场景）。[STABLE]
 * @param[in]  a    第一加数（有限实数）。
 * @param[in]  b    第二加数（有限实数）。
 * @param[in]  c    减数（有限实数）。
 * @param[out] res  判定结论；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         判定完成；`res->cert == XM_CERT_EXACT`。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配、参数为 NaN 或 ±Inf。
 * @note **本接口是"自适应精度提升"的可观测样本**：`fl(fl(a+b) − c)` 为 0 或被
 *       消去误差淹没时（`|计算值| <= 2u(|a|+|b|+|c|)`），本层**升级**到精确有理数
 *       路径重算 ⇒ `res->workBits > 53`；否则 f64 直算即可判定 ⇒ `workBits == 53`。
 * @note 例：`0.1 + 0.2 − 0.3` 的 f64 直算为 0.0，但精确值为正 ⇒ 本接口返回
 *       `XM_SIGN_POS`（而不是把 0 当成"符号未定"或"精确为零"）。
 * @note 误差来源分类（03 篇 §3.2）：本接口消除 **E2 消去** ⇒ 结论是精确的。
 * @see XmVerify_CertifySign()
 */
XmStatus XmVerify_CertifySumSign(double a, double b, double c, XmCertResult* res);

/**
 * @brief 精确判定 `a/b − c/d` 的符号（比值比较，几何谓词的常用原语）。[STABLE]
 * @param[in]  a    左分子（有限实数）。
 * @param[in]  b    左分母（有限实数，须 != 0）。
 * @param[in]  c    右分子（有限实数）。
 * @param[in]  d    右分母（有限实数，须 != 0）。
 * @param[out] res  判定结论；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         判定完成；`res->cert == XM_CERT_EXACT`。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配、参数为 NaN/±Inf，
 *                        或 `b == 0` / `d == 0`。
 * @note 比值的 f64 直算在近相等时**不可靠**（两次除法的误差叠加）⇒ 本接口直接
 *       走精确有理数路径（交叉相乘后精确比较）⇒ `res->workBits > 53`。
 * @note 误差来源分类（03 篇 §3.2）：本接口消除 **E2 消去** ⇒ 结论是精确的。
 * @see XmVerify_CertifySumSign()
 */
XmStatus XmVerify_CertifyRatioSign(double a, double b, double c, double d, XmCertResult* res);

/**
 * @brief 查询本层可用的判定工作精度上限（位）。[STABLE]
 * @param[out] bits 精度上限（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         查询成功。
 * @retval XM_BAD_PARAM  出参为空。
 * @note 该上限是**精确路径的位预算**：触及上限仍不可判定 ⇒ 返回
 *       `XM_CERT_INCONCLUSIVE`（**不猜**，16 篇 §4.7）。
 * @note 上限取自 L0-Arith 的精确算术能力（`XmRational_MaxBits`）⇒ 后端缺失时
 *       能力**不变**（03 篇 §7：缺后端只允许改变性能与误差界）。
 * @see XmVerify_CertifySumSign()
 */
XmStatus XmVerify_MaxPrecisionBits(int32_t* bits);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_VERIFY_EXACT_H */
