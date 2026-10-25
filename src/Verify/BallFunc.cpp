/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BallFunc.cpp
 *  模块:   verify（横切-V 可验证计算） / ball（球算术）
 *  职责:   球的超越运算（平方根 / 指数 / 对数 / 正弦 / 余弦）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **超越函数必须自研**（02 篇 O-1205 / 16 篇 §4.9）：若本层调用 L7 的
 *      exp/log/sin，而 L7 又要用球算术产出可证误差界（D-16）⇒ 形成
 *      `L7 → Verify → L7` 的环 ⇒ 本文件用**层内**的区间算术内核实现
 *      （归约 + 泰勒 / atanh 级数 + 严格余项界 + 带界的 π 与 ln2）。
 *      本文件**不包含** `XMath/Special/` 下的任何头——该条由测试套件
 *      `tests/Unit/Verify/TestVerifyBall.cpp` 扫描源码钉死。
 *
 *      **单调函数用端点求值，非单调函数必须分裂**（16 篇 §4.5 第 3 条）：
 *      exp / log / sqrt 单调 ⇒ 端点求值即得包围；sin / cos 非单调 ⇒ 按 2π 的
 *      倍数把自变量区间分裂成单调段后逐段求端点再取包络。
 *
 *      **归约用的 π 是带界的量**（16 篇 §4.1.1）：π 由 Machin 公式在区间算术中
 *      求出，其区间宽度计入结果半径 ⇒ 归约本身的误差被登记，而不是当作精确
 *      常量混进结果。
 *------------------------------------------------------------------------------
 *  依赖:   verify/ball（公共契约面）、verify/internal/verifycommon（层内内核）
 *  导出:   XmVerify_BallSqrt、XmVerify_BallExp、XmVerify_BallLog、
 *          XmVerify_BallSin、XmVerify_BallCos
 *  不变量: ① 失败路径不写 out / res 的任何字段；
 *          ② 定义域外返回 XM_OK + INCONCLUSIVE + empty=1（out 未被写入）；
 *          ③ 成功路径的球包含真值，res->certified == 1
 *          ④ res->degraded ∈ {0, 1}：仅正弦 / 余弦的兜底路径为 1，其余恒 0
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *      2026-10-25  rev2  **退化标志 `degraded` 贯通**（28 篇 D-107）：球正弦 / 球
 *                   余弦的兜底路径（平凡界 / 归属不可判定的保守并入）⇒
 *                   `res->degraded == 1`；平方根 / 指数 / 对数**无兜底路径** ⇒ 恒 0。
 *                   ★ **公共 API 签名与布局零漂移**。
 *============================================================================*/
#include "XMath/Verify/Ball.h"

#include "Verify/Internal/XmI_VerifyCommon.h"

#include <cmath>
#include <limits>

namespace {

using xm::verify::BallFromInterval;
using xm::verify::BallOk;
using xm::verify::CertResultOk;
using xm::verify::ClassifyBall;
using xm::verify::CosIv;
using xm::verify::ExactGeZero;
using xm::verify::ExactGtZero;
using xm::verify::ExpBound;
using xm::verify::Iv;
using xm::verify::LogBound;
using xm::verify::PiIv;
using xm::verify::RoundDown;
using xm::verify::RoundUp;
using xm::verify::SinIv;
using xm::verify::SqrtBound;
using xm::verify::WriteCertResult;

/// 不可用结果（定义域外 / 不可判定）：按 16 篇 §5 的分档返回 XM_OK + 空结果
/// @note `degraded` 恒 0：**这不是"兜底"**——本次调用**没有产出结果**（`empty == 1`）
///       ⇒ 调用方靠 `empty` 判读，不靠 `degraded`
void WriteUnavailable(XmCertResult* res)
{
    WriteCertResult(res, XM_CERT_INCONCLUSIVE, XM_SIGN_ANY, 0u, 1u, 0u,
                    std::numeric_limits<double>::infinity(), 0u);
}

/// 写成功结果（球 + 可判定性）
/// @param[in] degraded 1 = 本次结果由兜底/退化路径产出；0 = 真包络路径产出
void WriteBall(const XmBall& ball, XmCertResult* res, uint8_t degraded)
{
    XmSign sign = XM_SIGN_ANY;
    XmCert cert = XM_CERT_INCONCLUSIVE;
    ClassifyBall(ball, &sign, &cert);
    WriteCertResult(res, cert, sign, 1u, 0u, 53u, ball.radius, degraded);
}

}  // namespace

extern "C" {

XmStatus XmVerify_BallSqrt(const XmBall* a, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!BallOk(a)) {
        return XM_BAD_PARAM;
    }
    /* 定义域：球必须全在非负半轴（用**精确**比较，边界上不误判） */
    if (!ExactGeZero(a->center, -a->radius)) {
        WriteUnavailable(res);
        return XM_OK;
    }
    const Iv lo = SqrtBound(RoundDown(a->center - a->radius));
    const Iv hi = SqrtBound(RoundUp(a->center + a->radius));
    Iv iv;
    iv.lo = lo.lo;
    iv.hi = hi.hi;
    const XmBall ball = BallFromInterval(iv);
    *out = ball;
    WriteBall(ball, res, 0u);  // 平方根**无兜底路径**
    return XM_OK;
}

XmStatus XmVerify_BallExp(const XmBall* a, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!BallOk(a)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(a->center)) {
        return XM_BAD_PARAM;
    }
    const Iv lo = ExpBound(RoundDown(a->center - a->radius));
    const Iv hi = ExpBound(RoundUp(a->center + a->radius));
    if (!Xm_IsFinite(lo.lo) || !Xm_IsFinite(hi.hi)) {
        return XM_NUMERIC;  // 溢出：失败路径不写 out / res（03 篇 §5.1）
    }
    Iv iv;
    iv.lo = lo.lo;
    iv.hi = hi.hi;
    const XmBall ball = BallFromInterval(iv);
    *out = ball;
    WriteBall(ball, res, 0u);  // 指数**无兜底路径**（溢出走失败路径 XM_NUMERIC）
    return XM_OK;
}

XmStatus XmVerify_BallLog(const XmBall* a, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!BallOk(a)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(a->center)) {
        return XM_BAD_PARAM;
    }
    /* 定义域：球必须全在正半轴（精确比较 ⇒ 边界上不误判） */
    if (!ExactGtZero(a->center, -a->radius)) {
        WriteUnavailable(res);
        return XM_OK;
    }
    const Iv lo = LogBound(RoundDown(a->center - a->radius));
    const Iv hi = LogBound(RoundUp(a->center + a->radius));
    Iv iv;
    iv.lo = lo.lo;
    iv.hi = hi.hi;
    const XmBall ball = BallFromInterval(iv);
    *out = ball;
    WriteBall(ball, res, 0u);  // 对数**无兜底路径**
    return XM_OK;
}

XmStatus XmVerify_BallSin(const XmBall* a, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!BallOk(a)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(a->center)) {
        return XM_BAD_PARAM;
    }
    const Iv pi = PiIv();
    Iv x;
    x.lo = RoundDown(a->center - a->radius);
    x.hi = RoundUp(a->center + a->radius);
    /* ★ 退化标志由内核逐层上报（28 篇 D-107） */
    bool degraded = false;
    const Iv iv = SinIv(x, pi, &degraded);
    const XmBall ball = BallFromInterval(iv);
    *out = ball;
    WriteBall(ball, res, degraded ? 1u : 0u);
    return XM_OK;
}

XmStatus XmVerify_BallCos(const XmBall* a, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!BallOk(a)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(a->center)) {
        return XM_BAD_PARAM;
    }
    const Iv pi = PiIv();
    Iv x;
    x.lo = RoundDown(a->center - a->radius);
    x.hi = RoundUp(a->center + a->radius);
    /* ★ 退化标志由内核逐层上报（28 篇 D-107） */
    bool degraded = false;
    const Iv iv = CosIv(x, pi, &degraded);
    const XmBall ball = BallFromInterval(iv);
    *out = ball;
    WriteBall(ball, res, degraded ? 1u : 0u);
    return XM_OK;
}

}  // extern "C"
