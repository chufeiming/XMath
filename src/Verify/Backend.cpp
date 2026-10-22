/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Backend.cpp
 *  模块:   verify（横切-V 可验证计算） / backend（可选后端与能力边界）
 *  职责:   Arb / MPFR 等可选后端的能力探测与"认证专用接口"的缺后端行为
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **缺后端时的两档语义必须分开**（03 篇 §7 与 16 篇 §4.8）：① 普通数值接口
 *      （区间/球运算、标量认证）——缺后端时**照常返回**，因为本层的内置路径**自身**
 *      就是认证路径（有向舍入 + 严格余项界）⇒ 语义与性能都不随后端变化；
 *      ② 认证专用接口（`XmVerify_CertifyPrecise`）——缺后端时返回
 *      `XM_UNSUPPORTED`，因为它**承诺**的东西兑现不了（03 篇 §5.1.1）。
 *
 *      **能力探测走编译期宏 `XM_HAVE_*`**（03 篇 §3.5）：编译期宏表达"这个 TU
 *      具备何种能力"，本文件把它转成运行期查询（"此刻能不能用"）⇒ 调用方不必
 *      去猜构建选项。
 *------------------------------------------------------------------------------
 *  依赖:   verify/backend（公共契约面）、verify/ball、verify/internal/verifycommon、
 *          core/status
 *  导出:   XmVerify_BackendAvailable、XmVerify_BackendId、XmVerify_CertifyPrecise
 *  不变量: ① 内置后端恒可用（零外部依赖）；
 *          ② 缺后端时 XmVerify_CertifyPrecise 恒返回 XM_UNSUPPORTED 且不写出参；
 *          ③ 能力探测是纯查询，不改变任何语义
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *============================================================================*/
#include "XMath/Verify/Backend.h"

#include "Verify/Internal/XmI_VerifyCommon.h"

namespace {

/// 某后端在当前构型中是否可用（编译期宏 ⇒ 运行期查询）
bool BackendPresent(XmVerifyBackend backend)
{
    switch (backend) {
        case XM_VERIFY_BACKEND_BUILTIN:
            return true;
        case XM_VERIFY_BACKEND_ARB:
#if XM_HAVE_FLINT
            return true;
#else
            return false;
#endif
        case XM_VERIFY_BACKEND_MPFR:
#if XM_HAVE_MPFR
            return true;
#else
            return false;
#endif
        default:
            return false;
    }
}

}  // namespace

extern "C" {

XmStatus XmVerify_BackendAvailable(XmVerifyBackend backend, int32_t* available)
{
    if (available == nullptr) {
        return XM_BAD_PARAM;
    }
    switch (backend) {
        case XM_VERIFY_BACKEND_BUILTIN:
        case XM_VERIFY_BACKEND_ARB:
        case XM_VERIFY_BACKEND_MPFR:
            break;
        default:
            return XM_BAD_PARAM;
    }
    *available = BackendPresent(backend) ? 1 : 0;
    return XM_OK;
}

XmStatus XmVerify_BackendId(XmVerifyBackend backend, uint32_t* id)
{
    if (id == nullptr) {
        return XM_BAD_PARAM;
    }
    switch (backend) {
        case XM_VERIFY_BACKEND_BUILTIN:
            *id = 0u;
            return XM_OK;
        case XM_VERIFY_BACKEND_ARB:
            *id = 1u;
            return XM_OK;
        case XM_VERIFY_BACKEND_MPFR:
            *id = 2u;
            return XM_OK;
        default:
            return XM_BAD_PARAM;
    }
}

XmStatus XmVerify_CertifyPrecise(double x, int32_t bits, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !xm::verify::CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(x)) {
        return XM_BAD_PARAM;
    }
    if (bits <= 0) {
        return XM_BAD_PARAM;
    }
    /* 任意精度后端未编入 ⇒ 本接口的承诺（按给定位数给出可证界）兑现不了
     * ⇒ 报 XM_UNSUPPORTED，**不写出参**、**不静默降级**（03 篇 §7 与 §5.1.1） */
#if (XM_HAVE_MPFR) || (XM_HAVE_FLINT)
    return XM_NOT_IMPLEMENTED;  // 后端已编入但该路径尚未接线（诚实登记）
#else
    return XM_UNSUPPORTED;
#endif
}

}  // extern "C"
