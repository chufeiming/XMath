/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Derivative.cpp
 *  模块:   numeric（L6 数值方法） / diff（数值微分对外入口）
 *  职责:   XmNumeric_Derivative / XmNumeric_DerivativeC 的校验、分派与结果组装
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 后端不匹配时明确拒绝，不静默替换**：实值回调无法承载复步长 ⇒
 *      `XM_DIFF_COMPLEX_STEP` 在实值入口返回 `XM_UNSUPPORTED`；复值回调只服务
 *      复步长 ⇒ 其它后端在复值入口返回 `XM_UNSUPPORTED`。静默换后端会让
 *      精度契约名不副实（10 篇 §4.7 的选型纪律）。
 *
 *      **R2 结果原子提交**：全部算完才写 `result`；失败时 `result` 一个字段都
 *      不写（22 篇 §3.1）；容量不足时按 `XM_OVERFLOW` 写需求数（`result->n`），
 *      调用方扩容后重试。
 *
 *      **R3 估计与上界分字段**：`err` 只承载可算的上界（E1 舍入 + 调用方
 *      导数界导出的**真**截断上界），截断的**估计**走 `errEstimateAbs`，
 *      `cert` 依「有没有可认证依据」取 BOUNDED / UNVERIFIED。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/differentiate、numeric/internal/XmI_Numeric.h
 *  导出:   XmNumeric_Derivative、XmNumeric_DerivativeC
 *  不变量: 成功时 result->err.abs 恒为有限非负值；result->cert 为
 *          XM_CERT_BOUNDED 当且仅当「调用方提供了该后端所需的导数界」
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O605：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：加求导点数与拟合节点数的
 *                      上界判红 ⇒ 层内工作区的分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上
 *                      （25 篇 §3）
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_WORK_ELEMS / _NODES（唯一公共定义点
 *                      numeric/chebyshev）⇒ 只留一份数字；并按裁定二订正「分配失败
 *                      不可达」措辞（① **不承诺**字面返回 XM_OOM）
 *============================================================================*/

#include "XMath/Numeric/Differentiate.h"

#include <cstdint>
#include "../Internal/XmI_Numeric.h"


namespace {

using xm::numeric::ChebyshevFitDeriv;
using xm::numeric::ComplexStepDeriv;
using xm::numeric::RichardsonDeriv;

/// 公共入参校验：结构合法性、点数、缓冲容量
/// @param[out] needOut 容量不足时写入所需元素数（XM_OVERFLOW 口径）
XmStatus CheckDiffCommon(const XmDiffOptions* opt, const XmDiffResult* result, int64_t* needOut)
{
    if ((opt == nullptr) || (result == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (opt->structSize != static_cast<uint32_t>(sizeof(XmDiffOptions))) {
        return XM_BAD_PARAM;
    }
    if (result->structSize != static_cast<uint32_t>(sizeof(XmDiffResult))) {
        return XM_BAD_PARAM;
    }
    if (opt->n < 1) {
        return XM_BAD_PARAM;
    }
    /* D-45 ①「有界分配」：求导点数决定层内工作区的大小（复步长 4 块 n 元缓冲；
     * Richardson 是 n·(levels+1) 块元缓冲）⇒ 上界先判红 ⇒ 分配量有可证上界 ⇒
     * 分配失败被限制在**有界的小额申请**上（25 篇 §3：分配失败必须被处理，XM_OOM 是正常返回码）。
     * 拟合节点数另有一档更严的上界（其节点生成走 O(n²) 工作区）。 */
    if (opt->n > XM_NUMERIC_MAX_WORK_ELEMS) {
        return XM_BAD_PARAM;
    }
    if (opt->chebNodes > XM_NUMERIC_MAX_NODES) {
        return XM_BAD_PARAM;
    }
    if (opt->x == nullptr) {
        return XM_BAD_PARAM;
    }
    if (result->deriv == nullptr) {
        return XM_BAD_PARAM;
    }
    if (result->derivCap < opt->n) {
        *needOut = opt->n;
        return XM_OVERFLOW;
    }
    return XM_OK;
}

} /* namespace */

XmStatus XmNumeric_Derivative(const XmDiffOptions* opt, XmNumericEval f, void* userData,
                               XmDiffResult* result)
{
    if (f == nullptr) {
        return XM_BAD_PARAM;
    }
    int64_t need = 0;
    const XmStatus chk = CheckDiffCommon(opt, result, &need);
    if (chk != XM_OK) {
        if (chk == XM_OVERFLOW) {
            result->n = need;
        }
        return chk;
    }
    if (opt->method > static_cast<uint8_t>(XM_DIFF_CHEBYSHEV)) {
        return XM_BAD_PARAM;
    }
    if (opt->method == static_cast<uint8_t>(XM_DIFF_COMPLEX_STEP)) {
        /* 复步长需要复值求值能力：实值入口不静默换后端（盒式头 R1） */
        return XM_UNSUPPORTED;
    }

    double errAbs = 0.0;
    double errEst = 0.0;
    XmCert cert = XM_CERT_UNVERIFIED;
    XmStatus st;
    if (opt->method == static_cast<uint8_t>(XM_DIFF_RICHARDSON)) {
        st = RichardsonDeriv(opt, f, userData, opt->x, opt->n, result->deriv, &errAbs, &errEst,
                              &cert);
    } else {
        st = ChebyshevFitDeriv(opt, f, userData, opt->x, opt->n, result->deriv, &errAbs, &errEst,
                               &cert);
    }
    if (st != XM_OK) {
        return st;
    }
    XmDiffResult out = {};
    out.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    out.deriv = result->deriv;
    out.derivCap = result->derivCap;
    out.n = opt->n;
    out.err.abs = errAbs;
    out.err.rel = 0.0;
    out.errEstimateAbs = errEst;
    out.cert = cert;
    for (int32_t i = 0; i < 4; ++i) {
        out.reserved[i] = 0;
    }
    *result = out;
    return XM_OK;
}

XmStatus XmNumeric_DerivativeC(const XmDiffOptions* opt, XmNumericEvalC fc, void* userData,
                                XmDiffResult* result)
{
    if (fc == nullptr) {
        return XM_BAD_PARAM;
    }
    int64_t need = 0;
    const XmStatus chk = CheckDiffCommon(opt, result, &need);
    if (chk != XM_OK) {
        if (chk == XM_OVERFLOW) {
            result->n = need;
        }
        return chk;
    }
    if (opt->method > static_cast<uint8_t>(XM_DIFF_CHEBYSHEV)) {
        return XM_BAD_PARAM;
    }
    if (opt->method != static_cast<uint8_t>(XM_DIFF_COMPLEX_STEP)) {
        /* 复值回调只服务复步长；其余后端请用实值入口（盒式头 R1） */
        return XM_UNSUPPORTED;
    }

    double errAbs = 0.0;
    double errEst = 0.0;
    XmCert cert = XM_CERT_UNVERIFIED;
    const XmStatus st = ComplexStepDeriv(opt, fc, userData, opt->x, opt->n, result->deriv, &errAbs,
                                         &errEst, &cert);
    if (st != XM_OK) {
        return st;
    }
    XmDiffResult out = {};
    out.structSize = static_cast<uint32_t>(sizeof(XmDiffResult));
    out.deriv = result->deriv;
    out.derivCap = result->derivCap;
    out.n = opt->n;
    out.err.abs = errAbs;
    out.err.rel = 0.0;
    out.errEstimateAbs = errEst;
    out.cert = cert;
    for (int32_t i = 0; i < 4; ++i) {
        out.reserved[i] = 0;
    }
    *result = out;
    return XM_OK;
}
