/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   IntervalFunc.cpp
 *  模块:   verify（横切-V 可验证计算） / interval（区间算术）
 *  职责:   区间的超越运算（平方根 / 指数 / 对数 / 正弦 / 余弦）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **单调函数端点求值、非单调函数必须分裂**（16 篇 §4.5 第 3 条）：exp /
 *      log / sqrt 在其定义域上单调 ⇒ 端点求值即得包围；sin / cos 非单调 ⇒ 按
 *      2π 的倍数把区间分裂成单调段后逐段求端点再取包络。
 *
 *      **超越函数必须自研**（02 篇 O-1205 / 16 篇 §4.9）：本文件不包含
 *      `XMath/Special/` 下任何头——否则会形成 `L7 → Verify → L7` 的环。
 *      内核是层内的区间算术（归约 + 级数 + 严格余项界 + 带界的 π 与 ln2）。
 *
 *      **不可定义的区间不得返回 `[−inf, +inf]` 冒充结果**（16 篇 §4.5 第 3 条）：
 *      log 的自变量区间含非正数、sqrt 的区间含负数 ⇒ 返回 XM_OK +
 *      `XM_CERT_INCONCLUSIVE` + `empty == 1`，且**不写** `out`。
 *------------------------------------------------------------------------------
 *  依赖:   verify/interval（公共契约面）、verify/internal/verifycommon（层内内核）
 *  导出:   XmVerify_IntervalSqrt、XmVerify_IntervalExp、XmVerify_IntervalLog、
 *          XmVerify_IntervalSin、XmVerify_IntervalCos
 *  不变量: ① 失败路径不写 out / res 的任何字段；
 *          ② 定义域外返回 XM_OK + INCONCLUSIVE + empty=1（out 未被写入）；
 *          ③ 成功路径的区间包含真值，res->certified == 1
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *============================================================================*/
#include "XMath/Verify/Interval.h"

#include "Verify/Internal/XmI_VerifyCommon.h"

#include <cmath>
#include <limits>

namespace {

using xm::verify::CertResultOk;
using xm::verify::ClassifyInterval;
using xm::verify::CosIv;
using xm::verify::ExpBound;
using xm::verify::IntervalOk;
using xm::verify::Iv;
using xm::verify::LogBound;
using xm::verify::PiIv;
using xm::verify::SinIv;
using xm::verify::SqrtBound;
using xm::verify::WriteCertResult;

/// 区间结果写回（同时给出可判定性与半宽误差界）
void WriteInterval(const XmInterval& iv, XmCertResult* res)
{
    XmSign sign = XM_SIGN_ANY;
    XmCert cert = XM_CERT_INCONCLUSIVE;
    ClassifyInterval(iv, &sign, &cert);
    const double half = 0.5 * (iv.hi - iv.lo);
    WriteCertResult(res, cert, sign, 1u, 0u, 53u, half);
}

/// 不可用结果（定义域外 / 不可判定）
void WriteUnavailable(XmCertResult* res)
{
    WriteCertResult(res, XM_CERT_INCONCLUSIVE, XM_SIGN_ANY, 0u, 1u, 0u,
                    std::numeric_limits<double>::infinity());
}

}  // namespace

extern "C" {

XmStatus XmVerify_IntervalSqrt(const XmInterval* a, XmInterval* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!IntervalOk(a)) {
        return XM_BAD_PARAM;
    }
    if (a->lo < 0.0) {
        WriteUnavailable(res);  // 区间含负数 ⇒ 平方根在该区间上不处处有定义
        return XM_OK;
    }
    const Iv lo = SqrtBound(a->lo);
    const Iv hi = SqrtBound(a->hi);
    const XmInterval iv{lo.lo, hi.hi};
    *out = iv;
    WriteInterval(iv, res);
    return XM_OK;
}

XmStatus XmVerify_IntervalExp(const XmInterval* a, XmInterval* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!IntervalOk(a)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(a->lo) || !Xm_IsFinite(a->hi)) {
        return XM_BAD_PARAM;
    }
    const Iv lo = ExpBound(a->lo);
    const Iv hi = ExpBound(a->hi);
    if (!Xm_IsFinite(lo.lo) || !Xm_IsFinite(hi.hi)) {
        return XM_NUMERIC;  // 溢出：失败路径不写 out / res（03 篇 §5.1）
    }
    const XmInterval iv{lo.lo, hi.hi};
    *out = iv;
    WriteInterval(iv, res);
    return XM_OK;
}

XmStatus XmVerify_IntervalLog(const XmInterval* a, XmInterval* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!IntervalOk(a)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(a->lo) || !Xm_IsFinite(a->hi)) {
        return XM_BAD_PARAM;
    }
    if (!(a->lo > 0.0)) {
        WriteUnavailable(res);  // 区间含非正数 ⇒ 对数无定义
        return XM_OK;
    }
    const Iv lo = LogBound(a->lo);
    const Iv hi = LogBound(a->hi);
    const XmInterval iv{lo.lo, hi.hi};
    *out = iv;
    WriteInterval(iv, res);
    return XM_OK;
}

XmStatus XmVerify_IntervalSin(const XmInterval* a, XmInterval* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!IntervalOk(a)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(a->lo) || !Xm_IsFinite(a->hi)) {
        return XM_BAD_PARAM;
    }
    const Iv pi = PiIv();
    const Iv r = SinIv(Iv{a->lo, a->hi}, pi);
    const XmInterval iv{r.lo, r.hi};
    *out = iv;
    WriteInterval(iv, res);
    return XM_OK;
}

XmStatus XmVerify_IntervalCos(const XmInterval* a, XmInterval* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!IntervalOk(a)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(a->lo) || !Xm_IsFinite(a->hi)) {
        return XM_BAD_PARAM;
    }
    const Iv pi = PiIv();
    const Iv r = CosIv(Iv{a->lo, a->hi}, pi);
    const XmInterval iv{r.lo, r.hi};
    *out = iv;
    WriteInterval(iv, res);
    return XM_OK;
}

}  // extern "C"
