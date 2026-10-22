/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Contract.h
 *  模块:   verify（横切-V 可验证计算） / contract（层内公共契约类型）
 *  职责:   XmSign（符号四态）与 XmCertResult（可判定性 + 误差界的联合出参容器）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **判定结果必须"要么全写、要么全不写"**（16 篇 §5.1 第 2 条）：本层的每个
 *      运算都要同时给出「可判定性四态」与「误差上界」两样东西。若允许调用方看到
 *      "cert 已更新、err 还是上一次的旧值"的半状态，它就无法判断手里的界是不是
 *      这次结果的界 ⇒ 半状态比没有状态更危险（它会让人拿旧界去信新值）。
 *
 *      **`XmCert` 描述的是"那一个被判定的东西"，不是"整个函数的可信度"**
 *      （03 篇 §4）：本层里被判定的东西是**符号**（球/区间跨不跨零）与**包围的
 *      有效性**（界是不是真的装住了真值）。因此同一个 `XmCertResult` 里，
 *      `cert` 说的是"符号能不能定"，`err` 说的是"包围有多宽"——两者**不是同一
 *      个量**，头注释必须写明（本头已写）。
 *
 *      **`INCONCLUSIVE` 不得被悄悄吞掉**（03 篇 §4.1）：跨零时必须显式返回
 *      `XM_CERT_INCONCLUSIVE` + `XM_SIGN_ANY`，**禁止**用球心符号冒充真值符号。
 *      这是球算术最常见的误用，也是本层把 `sign` 做成独立枚举（而不是复用
 *      `XmCert`）的原因：调用方必须显式处理"符号不可判定"这一支。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmCert / XmErrBound）、core/status（XmStatus）
 *  导出:   XmSign、XmSign 的四个枚举值、XmCertResult
 *  不变量: ① cert == XM_CERT_INCONCLUSIVE ⇒ sign == XM_SIGN_ANY；
 *          ② empty == 1 ⇒ 本次调用**没有**产出可用结果（容器保持调用方原值）；
 *          ③ cert == XM_CERT_EXACT ⇒ err 为 {0, 0}（判定精确 ⇒ 无误差）；
 *          ④ reserved / reserved2 恒为 0
 *  线程:   immutable（纯类型，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *============================================================================*/
#ifndef XMATH_VERIFY_CONTRACT_H
#define XMATH_VERIFY_CONTRACT_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 符号结论（16 篇 §2.1）
/// @note **XM_SIGN_ANY 不是"任意符号"而是"符号不可判定"**：球/区间跨零时必须
///       返回它，调用方**不得**改用球心符号代替（16 篇 §4.2 的纪律）
typedef enum XmSign {
    XM_SIGN_NEG  = -1,  ///< 真值严格为负
    XM_SIGN_ZERO = 0,   ///< 真值精确为零
    XM_SIGN_POS  = 1,   ///< 真值严格为正
    XM_SIGN_ANY  = 2    ///< 符号不可判定（球/区间跨零，或定义域外）
} XmSign;

/// 运算/判定结果的联合出参容器（可判定性 + 误差界）
/// @note **与 16 篇 §2.2 的提案同布局、同 sizeof（40 字节）**：本版只是把提案中
///       的 `reserved[6]` 拆成 `empty` + `reserved[3]` + `workBits` + `reserved2`
///       ⇒ 既有二进制布局不受影响（23 篇 §4「只追加不修改」）。
/// @note `cert` 判定的是**符号**能否被确定；`err` 描述的是**包围/结果的误差上界**
///       （两者不是同一个量，见盒式头说明）。
typedef struct XmCertResult {
    uint32_t  structSize;   ///< 调用方必须填 sizeof(XmCertResult)；不匹配判 XM_BAD_PARAM
    XmCert    cert;         ///< 可判定性（03 篇 §4 四态）
    XmSign    sign;         ///< 符号结论；cert == XM_CERT_INCONCLUSIVE 时恒为 XM_SIGN_ANY
    uint8_t   certified;    ///< 1 = err 是**可证界**（经认证路径产出）；0 = 启发式声明界
    uint8_t   hasCert;      ///< 1 = 本结果附带可复核的证书对象（XmVerify_Certificate*）
    uint8_t   empty;        ///< 1 = 本次**未产出可用结果**（定义域外 / 无界 / 不可判定）
    uint8_t   reserved[3];  ///< 保留；必须置 0
    uint16_t  workBits;     ///< 认证路径实际使用的工作精度（位）；0 = 未进入认证路径
    uint32_t  reserved2;    ///< 保留；必须置 0
    XmErrBound err;         ///< 误差上界；cert == XM_CERT_EXACT 时为 {0, 0}
} XmCertResult;

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_VERIFY_CONTRACT_H */
