/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BallSign.cpp
 *  模块:   verify（横切-V 可验证计算） / ball（球算术）
 *  职责:   球的零 / 号可判定判定（16 篇 §4.2 的判据表）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **跨零时必须显式返回"不知道"，禁止用球心符号冒充真值符号**（16 篇 §4.2
 *      的纪律）：这是球算术最常见的误用——调用方看到"中心是正的"就把结果当成
 *      正数，而真值其实可能跨过 0。03 篇 §4.1 的核心论据是"不知道"与"恰好在
 *      边界上"**必须能区分** ⇒ 本文件的判据把四种情形分开：精确点、正、负、
 *      端点恰零（BOUNDED）、跨零（INCONCLUSIVE）。
 *
 *      **端点比较用向外舍入 ⇒ 判定是保守的**（16 篇 §4.2 的注）：端点向下/
 *      向上各挪一个 ULP 后，若下界仍 > 0 才敢说"正" ⇒ 不会出现"说成正、实际
 *      可能是零"的过判。宁可少判，不可过判。
 *
 *      **零判定走位型，不用浮点 `==`**（22 篇 §4）：`-ffast-math` 下 `x == 0.0`
 *      会被优化掉 ⇒ 用 IEEE-754 位型判定（见 XmI_VerifyCommon 的 IsZero）。
 *------------------------------------------------------------------------------
 *  依赖:   verify/ball（公共契约面）、verify/internal/verifycommon（层内内核）
 *  导出:   XmVerify_BallSign
 *  不变量: ① cert == XM_CERT_INCONCLUSIVE ⇒ sign == XM_SIGN_ANY；
 *          ② 失败路径不写 res 的任何字段；
 *          ③ 半径为 0 ⇒ 符号由球心精确决定（cert == XM_CERT_EXACT）
 *          ④ res->degraded 恒为 0（本入口**无兜底路径**）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *      2026-10-25  rev2  **退化标志 `degraded` 贯通**（28 篇 D-107）：本入口**无
 *                   兜底路径** ⇒ `res->degraded` 恒为 0（**显式**写入）。
 *============================================================================*/
#include "XMath/Verify/Ball.h"

#include "Verify/Internal/XmI_VerifyCommon.h"

namespace {

using xm::verify::BallOk;
using xm::verify::CertResultOk;
using xm::verify::ClassifyBall;
using xm::verify::WriteCertResult;

}  // namespace

extern "C" {

XmStatus XmVerify_BallSign(const XmBall* b, XmCertResult* res)
{
    if (!CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!BallOk(b)) {
        return XM_BAD_PARAM;
    }
    XmSign sign = XM_SIGN_ANY;
    XmCert cert = XM_CERT_INCONCLUSIVE;
    ClassifyBall(*b, &sign, &cert);
    WriteCertResult(res, cert, sign, 0u, 0u, 53u, 0.0, 0u);  // 符号判定**无兜底路径**
    return XM_OK;
}

}  // extern "C"
