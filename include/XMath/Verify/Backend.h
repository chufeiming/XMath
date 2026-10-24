/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Backend.h
 *  模块:   verify（横切-V 可验证计算） / backend（可选后端与能力边界）
 *  职责:   Arb / MPFR 等可选后端的**能力探测**与"认证专用接口"的缺后端行为
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **缺后端时的两档语义必须分开**（03 篇 §7 与 16 篇 §4.8）：
 *      ① **普通数值接口**（区间/球运算、标量认证）——缺后端时**照常返回**，
 *         因为本层的内置路径**自身**就是认证路径（有向舍入 + 严格余项界）⇒
 *         语义与性能都不随后端变化；
 *      ② **认证专用接口**（`XmVerify_CertifyPrecise`，其存在意义就是"按指定精度
 *         给出可证界"）——缺后端时返回 `XM_UNSUPPORTED`，因为它**承诺**的东西
 *         兑现不了（03 篇 §5.1.1 的 `XM_UNSUPPORTED` 专表"能力未编译进来"）。
 *
 *      **不得用启发式界冒充可证界**（16 篇 §4.8 的纪律）：缺后端时
 *      `certified` 位必须如实置 0。本层的内置路径不需要这个妥协——它给的就是
 *      可证界（只是比 Arb 宽），故 `certified == 1` 是如实的。
 *
 *      **能力边界必须可查询**（16 篇 §2.4 的硬声明）：调用方据此知道哪些族可以
 *      要认证、哪些不能 ⇒ 本头提供运行期能力探测，而不是让调用方去猜编译选项。
 *------------------------------------------------------------------------------
 *  依赖:   verify/ball（XmBall）、verify/contract（XmCertResult）、core/precision、
 *          core/status
 *  导出:   XmVerifyBackend、XmVerify_BackendAvailable、XmVerify_BackendId、
 *          XmVerify_CertifyPrecise
 *  不变量: ① XM_VERIFY_BACKEND_BUILTIN 恒可用（内置实现零外部依赖）；
 *          ② 缺后端时 `XmVerify_CertifyPrecise` 恒返回 XM_UNSUPPORTED 且不写出参；
 *          ③ 能力探测是纯查询，不改变任何语义
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *      2026-10-23  rev2  **撤回 `XmVerify_CertifyPrecise` 的 `XM_OK` 承诺**（公共面在
 *                        说谎 ⇒ 28 篇 D-63）：原承诺写「认证成功（**仅在编入了 MPFR/Arb
 *                        后端时可达**）」⇒ ★ 但实现里**编入后端时返回
 *                        `XM_NOT_IMPLEMENTED`**（路径未接线）、**未编入时返回
 *                        `XM_UNSUPPORTED`**（缺后端）⇒ ⇒ **`XM_OK` 在任何构型下都
 *                        不可达** ⇒ ⇒ 按 03 篇的错误码语义（`XM_NOT_IMPLEMENTED` =
 *                        接口在、逻辑未接线；`XM_UNSUPPORTED` = 能力缺失）**改承诺为
 *                        `XM_NOT_IMPLEMENTED`**（**只改注释 ⇒ ABI 零漂移**），并加一条
 *                        `@note` 明写「本接口当前没有任何构型能返回 `XM_OK`；成功路径
 *                        接通前本接口恒失败」⇒ ⇒ 另在
 *                        `tests/Unit/Verify/TestVerifyCertify.cpp` 补一条在册断言
 *                        （`XM_OK` 不可达）把该事实钉成可执行的证伪器。
 *      2026-10-24  rev3  **补登记取 `[EVOLVING]` 的理由与冻结条件**（26 篇 V1-008
 *                        契约订正；23 篇 §3 五件套第 2 件「稳定级」）：`@note` 写明
 *                        ① 当前为何不能冻结（成功路径未接线 ⇒ `XM_OK` 不可达）、
 *                        ② 冻结条件（接线 + 有可达 `XM_OK` 的构型 + 断言钉住 ⇒ 随
 *                        统一重生成 ABI 基线改标 `[STABLE]`）⇒ **只改注释 ⇒
 *                        公共 API 签名与 ABI 零漂移**。
 *============================================================================*/
#ifndef XMATH_VERIFY_BACKEND_H
#define XMATH_VERIFY_BACKEND_H

#include "XMath/Verify/Ball.h"
#include "XMath/Verify/Contract.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 可验证计算的可选后端（全部默认 OFF；零强制外部依赖，00 篇 §4）
typedef enum XmVerifyBackend {
    XM_VERIFY_BACKEND_BUILTIN = 0,  ///< 内置实现（区间算术 + 精确有理数）；恒可用
    XM_VERIFY_BACKEND_ARB    = 1,   ///< FLINT/Arb 球算术（构建开关 XM_HAVE_FLINT，默认 OFF）
    XM_VERIFY_BACKEND_MPFR   = 2    ///< MPFR 正确舍入（构建开关 XM_HAVE_MPFR，默认 OFF）
} XmVerifyBackend;

/**
 * @brief 探测某个可选后端在本构型中是否可用。[STABLE]
 * @param[in]  backend    后端标识。
 * @param[out] available  1 = 本构型已编入该后端；0 = 未编入。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         探测完成。
 * @retval XM_BAD_PARAM  出参为空或后端标识未登记。
 * @note 该查询是**运行期**能力查询（03 篇 §3.5）：回答"此刻能不能用"，而不是
 *       "这个 TU 具备何种能力"（那是编译期宏 `XM_HAVE_*` 的职责）。
 * @note 内置后端**恒可用** ⇒ 缺 Arb/MPFR 时本层的区间/球/标量认证接口照常工作
 *       （03 篇 §7：后端缺失不得改变语义）。
 * @see XmVerify_BackendId()
 */
XmStatus XmVerify_BackendAvailable(XmVerifyBackend backend, int32_t* available);

/**
 * @brief 取后端的稳定标识号（写入证书的 `backendId` 字段）。[STABLE]
 * @param[in]  backend  后端标识。
 * @param[out] id       后端标识号（成功时写入，失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         取值成功。
 * @retval XM_BAD_PARAM  出参为空或后端标识未登记。
 * @note 标识号是**稳定编号**（与枚举值同序），写入离线证书用于版本绑定校验
 *       （16 篇 §4.6 第 2 条）⇒ 编号一经发布不得重排。
 * @see XmVerify_CertificateCreate()
 */
XmStatus XmVerify_BackendId(XmVerifyBackend backend, uint32_t* id);

/**
 * @brief 按**指定精度**认证标量值（认证专用接口）。[EVOLVING]
 * @param[in]  x     自变量（有限实数）。
 * @param[in]  bits  要求的精度（位；须 > 0）。
 * @param[out] out   包围球；成功时写入，失败时不写。
 * @param[out] res   可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_NOT_IMPLEMENTED 该路径**尚未接线**（任意精度后端已编入、但本接口的
 *                           认证逻辑未接上）⇒ **不写出参**（诚实登记，不静默降级）。
 * @retval XM_UNSUPPORTED   本构型未编入任意精度后端 ⇒ **不写出参**（03 篇 §5.1.1）。
 * @retval XM_BAD_PARAM     出参为空、`res->structSize` 不匹配、`x` 为 NaN/±Inf、
 *                           `bits <= 0`。
 * @note **本接口的承诺就是"按给定位数给出可证界"** ⇒ 缺后端时兑现不了 ⇒ 只能
 *       报 `XM_UNSUPPORTED`，**不得**静默降级为 f64 界（那会让调用方以为自己拿到
 *       了 200 位的界）。
 * @note **本接口当前没有任何构型能返回 `XM_OK`** —— 任意精度后端已编入时报
 *       `XM_NOT_IMPLEMENTED`（路径未接线）、未编入时报 `XM_UNSUPPORTED`（缺后端）
 *       ⇒ ⇒ **调用方不得假定本接口会成功**；成功路径接通前，本接口恒失败。
 * @note 内置路径（`XmVerify_CertifyExp` 等）给出的是 f64 量级的可证界 ⇒ 需要
 *       更高精度时走本接口（16 篇 §4.8 的两档）。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本接口的**成功路径尚未接线**：任意精度后端已编入时
 *       返回 `XM_NOT_IMPLEMENTED`（逻辑未接线）、未编入时返回 `XM_UNSUPPORTED`（缺
 *       后端）⇒ **`XM_OK` 在任何构型下都不可达** ⇒ 被冻结的应当是**已定的行为**，
 *       而本入口的行为（含"按指定位数给出何种形式的界"）尚未定型；
 *       ② **冻结条件**——任意精度后端接入认证逻辑、**存在可返回 `XM_OK` 的构型**、
 *       且该路径的精度语义与包围球形式经单元断言钉住（可证界 + 版本绑定）后，
 *       随**负责人统一重生成 ABI 基线**（06 篇 §2.1 的"首版统一标 `[EVOLVING]`"
 *       先例）再改标 `[STABLE]`；在此之前**不得**假定本接口会成功。
 * @see XmVerify_CertifyExp(), XmVerify_BackendAvailable()
 */
XmStatus XmVerify_CertifyPrecise(double x, int32_t bits, XmBall* out, XmCertResult* res);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_VERIFY_BACKEND_H */
