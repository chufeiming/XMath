/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Exact.cpp
 *  模块:   verify（横切-V 可验证计算） / exact（精确判定与自适应精度提升）
 *  职责:   近相消场景下的精确符号判定与精度阶梯（f64 → 精确有理数）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **精度提升必须是自适应的**（本层硬约束）：算术在 f64 上判不出来时，本层
 *      **不是**直接报错，而是**提升精度重算**——先试 f64 直算（廉价），判不出来
 *      再升级到精确有理数路径（昂贵但决定性）⇒ 只有连精确路径都判不出（触及
 *      精度预算）才返回 `XM_CERT_INCONCLUSIVE`。
 *
 *      **f64 路径的"判不出来"判据是误差界而非"结果是否为零"**（03 篇 §3.1）：
 *      f64 直算给出 d 与它的误差上界 `4u(|a|+|b|+|c|)`；若 `|d|` 大于该上界 ⇒
 *      d 的符号**必**是真值的符号（这是"可证界"的标准用法）；否则升级。
 *      ⇒ `0.1 + 0.2 − 0.3` 这一经典样例里 f64 直算得 0.0 ⇒ 升级 ⇒ 判出"正"。
 *
 *      **复用 L0-Arith 的精确算术，不另造第二份**（D-13 单一实现点）：有理数与
 *      多字整数由 `XMath/Arith/Rational.h` 与 `XMath/Arith/BigInt.h` 提供 ⇒ 本层
 *      只做"double → 精确有理数"的转换与符号读取。
 *
 *      **double → 有理数必须精确**（03 篇 §3.1）：double 是二进制的有限小数 ⇒
 *      `x = m·2^e`（m 为整数、|m| < 2^53、e 为整数）⇒ 该形式**无舍入**地就是
 *      它的精确值 ⇒ 不引入任何误差。
 *------------------------------------------------------------------------------
 *  依赖:   verify/exact（公共契约面）、verify/internal/verifycommon、
 *          arith/rational、arith/bigint、core/status
 *  导出:   XmVerify_CertifySign、XmVerify_CertifySumSign、XmVerify_CertifyRatioSign、
 *          XmVerify_MaxPrecisionBits
 *  不变量: ① 返回 XM_OK 时 res->cert == XM_CERT_EXACT（精确判定，err 恒为 {0,0}）；
 *          ② 失败路径不写 res 的任何字段；
 *          ③ res->workBits >= 53（f64 直算）或 > 53（已升级到精确路径）；
 *          ④ 触及精度预算时返回 XM_CERT_INCONCLUSIVE（**不猜**）
 *          ⑤ res->degraded 恒为 0（本入口**无兜底路径**）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *      2026-10-25  rev2  **退化标志 `degraded` 贯通**（28 篇 D-107）：本入口**无
 *                   兜底路径** ⇒ `res->degraded` 恒为 0（**显式**写入）。
 *============================================================================*/
#include "XMath/Verify/Exact.h"

#include "Verify/Internal/XmI_VerifyCommon.h"

#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Rational.h"

#include <cmath>
#include <cstdint>
#include <limits>

namespace {

using xm::verify::CertResultOk;
using xm::verify::IsZero;
using xm::verify::kUnitRoundoff;
using xm::verify::TwoSum;
using xm::verify::WriteCertResult;

/// f64 直算路径的工作精度（位）
constexpr uint16_t kF64Bits = 53u;

/// 写"精确判定"结论（cert == EXACT，err 恒为 {0,0}）
/// @note `degraded` 恒 0：精确判定路径**没有兜底**（要么判出来，要么显式不可判定）
void WriteExact(XmCertResult* res, XmSign sign, uint16_t workBits)
{
    WriteCertResult(res, XM_CERT_EXACT, sign, 1u, 0u, workBits, 0.0, 0u);
}

/// 写"不可判定"结论（触及预算上限 ⇒ 诚实收敛失败，不猜）
/// @note err 填 {+inf, +inf}：此时**给不出**误差上界（03 篇 §3.3）——填 0 会
///       被误读成"精确"，而 03 篇 §3.1 明文"上界为 0 的充要条件是可判定为精确"
/// @note `degraded` 恒 0：**这不是"兜底"**——本次调用**没有产出可用的符号结论**
///       （`cert == XM_CERT_INCONCLUSIVE`）⇒ 调用方靠 `cert` 判读，不靠 `degraded`
void WriteInconclusive(XmCertResult* res)
{
    WriteCertResult(res, XM_CERT_INCONCLUSIVE, XM_SIGN_ANY, 0u, 0u, 0u,
                    std::numeric_limits<double>::infinity(), 0u);
}

/// 由精确差值的符号写出四态符号
XmSign SignFromSign(int32_t s)
{
    if (s > 0) {
        return XM_SIGN_POS;
    }
    if (s < 0) {
        return XM_SIGN_NEG;
    }
    return XM_SIGN_ZERO;
}

/// 把 double 转成**精确**有理数（x = m·2^e，无任何舍入）
XmStatus DoubleToRational(double x, XmRational* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x) || Xm_IsInf(x)) {
        return XM_BAD_PARAM;
    }
    if (IsZero(x)) {
        return XmRational_FromInts(0, 1, out);
    }
    int e2 = 0;
    const double f = std::frexp(x, &e2);  // x = f·2^e2，f ∈ [0.5, 1)
    const double md = std::ldexp(f, 53);  // 精确的整数（|md| < 2^53）
    const int64_t m = static_cast<int64_t>(md);
    const int e = e2 - 53;                // x = m·2^e

    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    XmBigInt two = nullptr;
    XmBigInt scale = nullptr;
    XmStatus st = XmBigInt_FromI64(m, &num);
    if (st != XM_OK) {
        return st;
    }
    st = XmBigInt_FromI64(2, &two);
    if (st != XM_OK) {
        XmBigInt_Release(num);
        return st;
    }
    if (e >= 0) {
        st = XmBigInt_Pow(two, static_cast<uint32_t>(e), &scale);
        if (st != XM_OK) {
            XmBigInt_Release(num);
            XmBigInt_Release(two);
            return st;
        }
        XmBigInt prod = nullptr;
        st = XmBigInt_Mul(num, scale, &prod);
        XmBigInt_Release(num);
        XmBigInt_Release(two);
        XmBigInt_Release(scale);
        if (st != XM_OK) {
            return st;
        }
        /* `e >= 0` ⇒ x 是整数 ⇒ 分母恒为 1（**不可**把 nullptr 当分母传下去：
         * `XmRational_FromBigInts` 的分母是必填项，nullptr 会被判 XM_BAD_PARAM
         * ⇒ 大于等于 2^53 的量（|x| ≳ 9e15）会**静默地**丢掉精确路径）。 */
        XmBigInt one = nullptr;
        st = XmBigInt_FromI64(1, &one);
        if (st != XM_OK) {
            XmBigInt_Release(prod);
            return st;
        }
        st = XmRational_FromBigInts(prod, one, out);
        XmBigInt_Release(prod);
        XmBigInt_Release(one);
        return st;
    }
    st = XmBigInt_Pow(two, static_cast<uint32_t>(-e), &scale);
    XmBigInt_Release(two);
    if (st != XM_OK) {
        XmBigInt_Release(num);
        return st;
    }
    den = scale;
    st = XmRational_FromBigInts(num, den, out);
    XmBigInt_Release(num);
    XmBigInt_Release(den);
    return st;
}

/// 取有理数所需的位数（分母位长；即该路径达到的工作精度）
int32_t RationalBits(const XmRational v)
{
    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    if (XmRational_NumDen(v, &num, &den) != XM_OK) {
        return 0;
    }
    int32_t nb = 0;
    int32_t db = 0;
    if (XmBigInt_BitLength(num, &nb) != XM_OK) {
        nb = 0;
    }
    if (XmBigInt_BitLength(den, &db) != XM_OK) {
        db = 0;
    }
    XmBigInt_Release(num);
    XmBigInt_Release(den);
    return (nb > db) ? nb : db;
}

/// 精确路径：求 `(a + b) − c` 的符号（经 Arith 的精确有理数）
XmStatus ExactSumSign(double a, double b, double c, int32_t* sign, int32_t* bits)
{
    XmRational ra = nullptr;
    XmRational rb = nullptr;
    XmRational rc = nullptr;
    XmRational sum = nullptr;
    XmRational diff = nullptr;
    XmStatus st = DoubleToRational(a, &ra);
    if (st != XM_OK) {
        return st;
    }
    st = DoubleToRational(b, &rb);
    if (st != XM_OK) {
        XmRational_Release(ra);
        return st;
    }
    st = DoubleToRational(c, &rc);
    if (st != XM_OK) {
        XmRational_Release(ra);
        XmRational_Release(rb);
        return st;
    }
    st = XmRational_Add(ra, rb, &sum);
    if (st != XM_OK) {
        XmRational_Release(ra);
        XmRational_Release(rb);
        XmRational_Release(rc);
        return st;
    }
    st = XmRational_Sub(sum, rc, &diff);
    XmRational_Release(ra);
    XmRational_Release(rb);
    XmRational_Release(rc);
    XmRational_Release(sum);
    if (st != XM_OK) {
        return st;
    }
    st = XmRational_Sign(diff, sign);
    *bits = RationalBits(diff);
    XmRational_Release(diff);
    return st;
}

/// 精确路径：求 `a/b − c/d` 的符号（经 Arith 的精确有理数）
XmStatus ExactRatioSign(double a, double b, double c, double d, int32_t* sign, int32_t* bits)
{
    XmRational ra = nullptr;
    XmRational rb = nullptr;
    XmRational rc = nullptr;
    XmRational rd = nullptr;
    XmRational q1 = nullptr;
    XmRational q2 = nullptr;
    XmRational diff = nullptr;
    XmStatus st = DoubleToRational(a, &ra);
    if (st != XM_OK) {
        return st;
    }
    st = DoubleToRational(b, &rb);
    if (st != XM_OK) {
        XmRational_Release(ra);
        return st;
    }
    st = DoubleToRational(c, &rc);
    if (st != XM_OK) {
        XmRational_Release(ra);
        XmRational_Release(rb);
        return st;
    }
    st = DoubleToRational(d, &rd);
    if (st != XM_OK) {
        XmRational_Release(ra);
        XmRational_Release(rb);
        XmRational_Release(rc);
        return st;
    }
    st = XmRational_Div(ra, rb, &q1);
    if (st != XM_OK) {
        XmRational_Release(ra);
        XmRational_Release(rb);
        XmRational_Release(rc);
        XmRational_Release(rd);
        return st;
    }
    st = XmRational_Div(rc, rd, &q2);
    XmRational_Release(ra);
    XmRational_Release(rb);
    XmRational_Release(rc);
    XmRational_Release(rd);
    if (st != XM_OK) {
        XmRational_Release(q1);
        return st;
    }
    st = XmRational_Sub(q1, q2, &diff);
    XmRational_Release(q1);
    XmRational_Release(q2);
    if (st != XM_OK) {
        return st;
    }
    st = XmRational_Sign(diff, sign);
    *bits = RationalBits(diff);
    XmRational_Release(diff);
    return st;
}

}  // namespace

extern "C" {

XmStatus XmVerify_CertifySign(double a, double b, XmCertResult* res)
{
    if (!CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(a) || !Xm_IsFinite(b)) {
        return XM_BAD_PARAM;
    }
    /* two-sum 给出 a − b 的**精确**表示（s + e）⇒ 符号无需升级即可确定 */
    double s = 0.0;
    double e = 0.0;
    TwoSum(a, -b, &s, &e);
    if (!IsZero(s)) {
        WriteExact(res, (s > 0.0) ? XM_SIGN_POS : XM_SIGN_NEG, kF64Bits);
        return XM_OK;
    }
    if (!IsZero(e)) {
        WriteExact(res, (e > 0.0) ? XM_SIGN_POS : XM_SIGN_NEG, kF64Bits);
        return XM_OK;
    }
    WriteExact(res, XM_SIGN_ZERO, kF64Bits);
    return XM_OK;
}

XmStatus XmVerify_CertifySumSign(double a, double b, double c, XmCertResult* res)
{
    if (!CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(a) || !Xm_IsFinite(b) || !Xm_IsFinite(c)) {
        return XM_BAD_PARAM;
    }
    /* ── f64 直算路径：给出值 d 与它的误差上界（03 篇 §3.1 的上界用法）── */
    const double d = (a + b) - c;
    const double mag = std::fabs(a) + std::fabs(b) + std::fabs(c);
    const double errAbs = 4.0 * kUnitRoundoff * mag;
    if (std::fabs(d) > errAbs) {
        /* 值大于误差上界 ⇒ d 的符号**必**是真值的符号 */
        WriteExact(res, (d > 0.0) ? XM_SIGN_POS : XM_SIGN_NEG, kF64Bits);
        return XM_OK;
    }
    /* ── 升级路径：精确有理数（决定性）── */
    int32_t sign = 0;
    int32_t bits = 0;
    const XmStatus st = ExactSumSign(a, b, c, &sign, &bits);
    if (st != XM_OK) {
        /* 触及精度预算或资源上限 ⇒ 诚实收敛失败，不猜 */
        WriteInconclusive(res);
        return XM_OK;
    }
    const uint16_t work = (bits > static_cast<int32_t>(kF64Bits))
                              ? static_cast<uint16_t>(bits)
                              : static_cast<uint16_t>(kF64Bits + 1);
    WriteExact(res, SignFromSign(sign), work);
    return XM_OK;
}

XmStatus XmVerify_CertifyRatioSign(double a, double b, double c, double d, XmCertResult* res)
{
    if (!CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(a) || !Xm_IsFinite(b) || !Xm_IsFinite(c) || !Xm_IsFinite(d)) {
        return XM_BAD_PARAM;
    }
    if (IsZero(b) || IsZero(d)) {
        return XM_BAD_PARAM;
    }
    int32_t sign = 0;
    int32_t bits = 0;
    const XmStatus st = ExactRatioSign(a, b, c, d, &sign, &bits);
    if (st != XM_OK) {
        WriteInconclusive(res);
        return XM_OK;
    }
    const uint16_t work = (bits > static_cast<int32_t>(kF64Bits))
                              ? static_cast<uint16_t>(bits)
                              : static_cast<uint16_t>(kF64Bits + 1);
    WriteExact(res, SignFromSign(sign), work);
    return XM_OK;
}

XmStatus XmVerify_MaxPrecisionBits(int32_t* bits)
{
    if (bits == nullptr) {
        return XM_BAD_PARAM;
    }
    return XmRational_MaxBits(bits);
}

}  // extern "C"
