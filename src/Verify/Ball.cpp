/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Ball.cpp
 *  模块:   verify（横切-V 可验证计算） / ball（球算术）
 *  职责:   球的代数运算（加 / 减 / 乘 / 取负 / 整数幂 / 除）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **中心计算的舍入误差用 Dekker two-sum / two-prod 精确取出，不用半个 ULP
 *      粗放膨胀**（16 篇 §4.4 规则一）：粗放膨胀会让 `{0,0} + {0,0}` 这种**精确**
 *      结果也带上一个非零半径 ⇒ 符号判定从"精确为零"退化成"不可判定"——那是
 *      **把可判定性弄丢**。精确误差 `e`（`a + b == s + e` 精确成立）⇒ 半径只涨
 *      `|e|`：精确的结果保持精确，不精确的结果照样是真上界。
 *
 *      **半径公式取"紧的上界"**（16 篇 §4.1）：乘法用
 *      `|c₁|·r₂ + |c₂|·r₁ + r₁·r₂`（而非朴素界 `(|c₁|+r₁)(|c₂|+r₂)`）⇒ 包围盒
 *      收缩率更优（B-21）；公式内部的舍入由相对余量 `kRadiusSlack` 吸收。
 *
 *      **除法的前置条件是"被除球不含 0"**（16 篇 §4.1）：`|c₂| > r₂` 不成立时
 *      **不是失败**，而是 XM_OK + `XM_CERT_INCONCLUSIVE` + `XM_SIGN_ANY`
 *      （16 篇 §5 的分档）⇒ 调用方能区分"判不出"与"参数非法"。
 *------------------------------------------------------------------------------
 *  依赖:   verify/ball（公共契约面）、verify/internal/verifycommon（层内内核）
 *  导出:   XmVerify_BallAdd、XmVerify_BallSub、XmVerify_BallMul、XmVerify_BallNeg、
 *          XmVerify_BallPowInt、XmVerify_BallDiv
 *  不变量: ① 失败路径不写 out / res 的任何字段；
 *          ② 成功路径 out->radius >= 0 且球包含真值；
 *          ③ res->cert == XM_CERT_INCONCLUSIVE ⇒ res->sign == XM_SIGN_ANY；
 *          ④ 精确输入的精确运算保持精确（半径为 0）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *============================================================================*/
#include "XMath/Verify/Ball.h"

#include "Verify/Internal/XmI_VerifyCommon.h"

#include <cmath>

namespace {

using xm::verify::BallOk;
using xm::verify::CertResultOk;
using xm::verify::ClassifyBall;
using xm::verify::FinishRadius;
using xm::verify::MakeCertResult;
using xm::verify::TwoProd;
using xm::verify::TwoProdApplicable;
using xm::verify::TwoSum;
using xm::verify::WriteCertResult;

/// 不可用结果（定义域外 / 不可判定）：按 16 篇 §5 的分档返回 XM_OK + 空结果
void WriteUnavailable(XmCertResult* res)
{
    WriteCertResult(res, XM_CERT_INCONCLUSIVE, XM_SIGN_ANY, 0u, 1u, 0u,
                    std::numeric_limits<double>::infinity());
}

}  // namespace

extern "C" {

XmStatus XmVerify_BallAdd(const XmBall* a, const XmBall* b, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!BallOk(a) || !BallOk(b)) {
        return XM_BAD_PARAM;
    }
    double s = 0.0;
    double e = 0.0;
    TwoSum(a->center, b->center, &s, &e);
    XmBall r;
    r.center = s;
    r.radius = FinishRadius(a->radius + b->radius, std::fabs(e));
    *out = r;
    XmSign sign = XM_SIGN_ANY;
    XmCert cert = XM_CERT_INCONCLUSIVE;
    ClassifyBall(r, &sign, &cert);
    WriteCertResult(res, cert, sign, 1u, 0u, 53u, r.radius);
    return XM_OK;
}

XmStatus XmVerify_BallSub(const XmBall* a, const XmBall* b, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!BallOk(a) || !BallOk(b)) {
        return XM_BAD_PARAM;
    }
    double s = 0.0;
    double e = 0.0;
    TwoSum(a->center, -b->center, &s, &e);
    XmBall r;
    r.center = s;
    r.radius = FinishRadius(a->radius + b->radius, std::fabs(e));
    *out = r;
    XmSign sign = XM_SIGN_ANY;
    XmCert cert = XM_CERT_INCONCLUSIVE;
    ClassifyBall(r, &sign, &cert);
    WriteCertResult(res, cert, sign, 1u, 0u, 53u, r.radius);
    return XM_OK;
}

XmStatus XmVerify_BallMul(const XmBall* a, const XmBall* b, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!BallOk(a) || !BallOk(b)) {
        return XM_BAD_PARAM;
    }
    double p = 0.0;
    double e = 0.0;
    if (TwoProdApplicable(a->center, b->center)) {
        TwoProd(a->center, b->center, &p, &e);
    } else {
        /* 超出 two-prod 的适用前提（极端量级）⇒ 退回半个 ULP 的保守上界 */
        p = a->center * b->center;
        e = Xm_UlpHalf(p);
    }
    const double formula = std::fabs(a->center) * b->radius + std::fabs(b->center) * a->radius +
                           a->radius * b->radius;
    XmBall r;
    r.center = p;
    r.radius = FinishRadius(formula, std::fabs(e));
    *out = r;
    XmSign sign = XM_SIGN_ANY;
    XmCert cert = XM_CERT_INCONCLUSIVE;
    ClassifyBall(r, &sign, &cert);
    WriteCertResult(res, cert, sign, 1u, 0u, 53u, r.radius);
    return XM_OK;
}

XmStatus XmVerify_BallNeg(const XmBall* a, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!BallOk(a)) {
        return XM_BAD_PARAM;
    }
    /* 取负是**精确**运算：`-c` 恒可表示（IEEE-754 的取负不产生舍入）⇒ 球心直接取反，
     * 半径是**原样搬运**的量（`|−c| + r == |c| + r`）⇒ 半径必须逐位保持不变。
     * ⚠ 不得走 `FinishRadius`：那条路径会按 `kRadiusSlack` 放宽公式的相对舍入，
     *   而取负**没有任何公式需要放宽** ⇒ 放宽只会凭空把半径改掉（"取负改变了半径"
     *   是不变量违规）。 */
    XmBall r;
    r.center = -a->center;
    r.radius = a->radius;
    *out = r;
    XmSign sign = XM_SIGN_ANY;
    XmCert cert = XM_CERT_INCONCLUSIVE;
    ClassifyBall(r, &sign, &cert);
    WriteCertResult(res, cert, sign, 1u, 0u, 53u, r.radius);
    return XM_OK;
}

XmStatus XmVerify_BallDiv(const XmBall* a, const XmBall* b, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!BallOk(a) || !BallOk(b)) {
        return XM_BAD_PARAM;
    }
    const double bc = b->center;
    const double br = b->radius;
    if (!(std::fabs(bc) > br)) {
        /* 除球含 0 ⇒ 不可判定（不是失败）：16 篇 §5 的分档 */
        WriteUnavailable(res);
        return XM_OK;
    }
    const double q = a->center / bc;
    /* 商的**精确**误差：残差法（two-prod + two-sum 给出 q·bc 与 a 的精确残差） */
    double errAbs = Xm_UlpHalf(q);
    if (TwoProdApplicable(q, bc)) {
        double p = 0.0;
        double pe = 0.0;
        TwoProd(q, bc, &p, &pe);
        double s = 0.0;
        double se = 0.0;
        TwoSum(a->center, -p, &s, &se);
        const double resid = pe + se;
        const double corr = resid / bc;
        errAbs = std::fabs(corr) * (1.0 + xm::verify::kRadiusSlack) + Xm_UlpHalf(corr);
    }
    const double denom = std::fabs(bc) - br;
    const double ratio = std::fabs(a->center / bc);
    const double formula = (a->radius + ratio * br) / denom;
    XmBall r;
    r.center = q;
    r.radius = FinishRadius(formula, errAbs);
    *out = r;
    XmSign sign = XM_SIGN_ANY;
    XmCert cert = XM_CERT_INCONCLUSIVE;
    ClassifyBall(r, &sign, &cert);
    WriteCertResult(res, cert, sign, 1u, 0u, 53u, r.radius);
    return XM_OK;
}

XmStatus XmVerify_BallPowInt(const XmBall* a, int32_t n, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!BallOk(a)) {
        return XM_BAD_PARAM;
    }
    if (n == INT32_MIN) {
        return XM_BAD_PARAM;  // INT32_MIN 取负会溢出
    }
    if (n == 0) {
        XmBall unit;
        unit.center = 1.0;
        unit.radius = 0.0;
        *out = unit;
        WriteCertResult(res, XM_CERT_EXACT, XM_SIGN_POS, 1u, 0u, 53u, 0.0);
        return XM_OK;
    }
    if (n < 0) {
        const int32_t m = -n;
        XmBall one;
        one.center = 1.0;
        one.radius = 0.0;
        XmBall inverted;
        XmCertResult tmp = MakeCertResult();
        const XmStatus st = XmVerify_BallDiv(&one, a, &inverted, &tmp);
        if (st != XM_OK) {
            return st;
        }
        return XmVerify_BallPowInt(&inverted, m, out, res);
    }
    /* 重复平方：半径按 2^r·r + r·r 的递推增长（与精确幂的包含半径同阶） */
    XmBall acc;
    acc.center = 1.0;
    acc.radius = 0.0;
    XmBall base = *a;
    int32_t k = n;
    while (k > 0) {
        if ((k & 1) != 0) {
            XmCertResult tmp = MakeCertResult();
            XmBall prod;
            const XmStatus st = XmVerify_BallMul(&acc, &base, &prod, &tmp);
            if (st != XM_OK) {
                return st;
            }
            acc = prod;
        }
        k >>= 1;
        if (k > 0) {
            XmCertResult tmp = MakeCertResult();
            XmBall sq;
            const XmStatus st = XmVerify_BallMul(&base, &base, &sq, &tmp);
            if (st != XM_OK) {
                return st;
            }
            base = sq;
        }
    }
    *out = acc;
    XmSign sign = XM_SIGN_ANY;
    XmCert cert = XM_CERT_INCONCLUSIVE;
    ClassifyBall(acc, &sign, &cert);
    WriteCertResult(res, cert, sign, 1u, 0u, 53u, acc.radius);
    return XM_OK;
}

}  // extern "C"
