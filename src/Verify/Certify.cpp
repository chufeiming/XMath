/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Certify.cpp
 *  模块:   verify（横切-V 可验证计算） / certify（误差认证与证书）
 *  职责:   标量值的可证包围产出、离线证书对象的生成与版本绑定校验
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **认证流程的两条路都在本文件落地**（16 篇 §4.6）：① **在线认证**——用层内
 *      自研的区间算术在调用点重算并包围 ⇒ 强但慢；② **离线证书**——预先在可信
 *      环境中生成"输入 → 包围球"的证书，运行时查表 + 一次区间检查 ⇒ 快，但只对
 *      该输入族与**该版本组合**有效。
 *
 *      **版本绑定是强制的**（16 篇 §4.6 第 2/3 条）：证书记录库主/次版本与后端
 *      ID/版本；校验在**读取时**进行（而非生成时）⇒ 库升级后旧证书自动作废。
 *      本文件用**编译期版本宏**（`XM_VERSION_MAJOR` / `XM_VERSION_MINOR`）做
 *      绑定——它正是"产生该证书的这份二进制"的版本，比运行期查询更贴合绑定语义。
 *
 *      **证书作废是数据不是错误**（与 16 篇 §5 的分档一致）：`XmVerify_CertificateInfo`
 *      恒返回 XM_OK 并把 `valid` 置 0 ⇒ 不违反"失败不写出参"（22 篇 §3.1）。
 *
 *      **可证界来自自研内核**：标量认证用层内的区间算术（泰勒 / atanh 级数 +
 *      严格余项界 + 带界的 π 与 ln2）⇒ `certified == 1` 是如实的，**不依赖**
 *      Arb / MPFR 后端（03 篇 §7：缺后端只允许改变性能与误差界）。
 *------------------------------------------------------------------------------
 *  依赖:   verify/certify（公共契约面）、verify/ball、verify/internal/verifycommon、
 *          core/mem（证书对象的分配）、core/version（版本绑定宏）
 *  导出:   XmVerify_CertificateCreate、XmVerify_CertificateRelease、
 *          XmVerify_CertificateInfo、XmVerify_CertificateBound、
 *          XmVerify_CertifyExp、XmVerify_CertifyLog、XmVerify_CertifySin、
 *          XmVerify_CertifyCos、XmVerify_CertifySqrt
 *  不变量: ① 失败路径不写 out / res 的任何字段；
 *          ② 认证接口返回的球必定包含真值（certified == 1）；
 *          ③ 证书对象不可变；版本不匹配时 valid == 0；
 *          ④ XmCertificateInfo.reserved 恒为 0
 *          ⑤ res->degraded ∈ {0, 1}：仅正弦 / 余弦的兜底路径（平凡界）为 1
 *  线程:   immutable（纯函数，无状态）；证书对象创建后可被任意线程只读共享
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *      2026-10-25  rev2  **退化标志 `degraded` 贯通**（28 篇 D-107）：标量正弦 /
 *                   余弦的级数在收敛比值 >= 1 时**退化为平凡界** ⇒ 那是一条**兜底
 *                   路径** ⇒ `res->degraded == 1`；指数 / 对数 / 平方根**无兜底
 *                   路径** ⇒ 恒 0。★ **公共 API 签名与布局零漂移**。
 *============================================================================*/
#include "XMath/Verify/Certify.h"

#include "Verify/Internal/XmI_VerifyCommon.h"

#include "XMath/Core/Mem.h"
#include "XMath/Core/Version.h"

#include <cmath>

/// 证书对象的私有布局（公共头只暴露不透明句柄）
struct XmCertificate {
    uint32_t libVersionMajor;  ///< 产生该证书的库主版本
    uint32_t libVersionMinor;  ///< 产生该证书的库次版本
    uint32_t backendId;        ///< 后端标识
    uint32_t backendVersion;   ///< 后端版本
    int64_t  precisionBits;    ///< 生成时使用的精度（位）
    XmBall   bound;            ///< 被认证的包围球
};

namespace {

using xm::verify::BallFromInterval;
using xm::verify::CertResultOk;
using xm::verify::ClassifyBall;
using xm::verify::CosBound;
using xm::verify::ExpBound;
using xm::verify::Iv;
using xm::verify::LogBound;
using xm::verify::SinBound;
using xm::verify::SqrtBound;
using xm::verify::WriteCertResult;

/// 写成功结果（球 + 可判定性 + 可证界标志）
/// @param[in] degraded 1 = 本次结果由兜底/退化路径产出；0 = 真包络路径产出
void WriteCertified(const XmBall& ball, XmCertResult* res, uint8_t degraded)
{
    XmSign sign = XM_SIGN_ANY;
    XmCert cert = XM_CERT_INCONCLUSIVE;
    ClassifyBall(ball, &sign, &cert);
    WriteCertResult(res, cert, sign, 1u, 0u, 53u, ball.radius, degraded);
}

/// 证书是否与当前运行时的版本组合一致（16 篇 §4.6 第 2/3 条）
bool CertificateValid(const XmCertificate* c)
{
    if (c->libVersionMajor != static_cast<uint32_t>(XM_VERSION_MAJOR)) {
        return false;
    }
    if (c->libVersionMinor != static_cast<uint32_t>(XM_VERSION_MINOR)) {
        return false;
    }
    /* 后端绑定：内置后端的标识恒为 0、版本恒为 0；其它后端的证书在未编入该
     * 后端的构型下一律作废（16 篇 §4.6 第 2 条） */
    if (c->backendId != 0u) {
        return false;
    }
    return c->backendVersion == 0u;
}

}  // namespace

extern "C" {

XmStatus XmVerify_CertificateCreate(const XmCertificateDesc* desc, XmCertificate** out)
{
    if ((out == nullptr) || (desc == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (desc->structSize != sizeof(XmCertificateDesc)) {
        return XM_BAD_PARAM;
    }
    if (!(desc->radius >= 0.0) || !Xm_IsFinite(desc->radius)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(desc->center)) {
        return XM_BAD_PARAM;
    }
    if (desc->precisionBits <= 0) {
        return XM_BAD_PARAM;
    }
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(sizeof(XmCertificate), &raw);
    if (st != XM_OK) {
        return st;
    }
    XmCertificate* c = static_cast<XmCertificate*>(raw);
    c->libVersionMajor = desc->libVersionMajor;
    c->libVersionMinor = desc->libVersionMinor;
    c->backendId = desc->backendId;
    c->backendVersion = desc->backendVersion;
    c->precisionBits = desc->precisionBits;
    c->bound.center = desc->center;
    c->bound.radius = desc->radius;
    *out = c;
    return XM_OK;
}

XmStatus XmVerify_CertificateRelease(XmCertificate* c)
{
    if (c != nullptr) {
        XmMem_Free(c);
    }
    return XM_OK;
}

XmStatus XmVerify_CertificateInfo(const XmCertificate* c, XmCertificateInfo* out)
{
    if ((out == nullptr) || (c == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != sizeof(XmCertificateInfo)) {
        return XM_BAD_PARAM;
    }
    out->libVersionMajor = c->libVersionMajor;
    out->libVersionMinor = c->libVersionMinor;
    out->backendId = c->backendId;
    out->backendVersion = c->backendVersion;
    out->precisionBits = c->precisionBits;
    out->valid = CertificateValid(c) ? 1u : 0u;
    out->reserved[0] = 0u;
    out->reserved[1] = 0u;
    out->reserved[2] = 0u;
    out->reserved[3] = 0u;
    out->reserved[4] = 0u;
    out->reserved[5] = 0u;
    out->reserved[6] = 0u;
    return XM_OK;
}

XmStatus XmVerify_CertificateBound(const XmCertificate* c, XmBall* out)
{
    if ((out == nullptr) || (c == nullptr)) {
        return XM_BAD_PARAM;
    }
    *out = c->bound;
    return XM_OK;
}

XmStatus XmVerify_CertifyExp(double x, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(x)) {
        return XM_BAD_PARAM;
    }
    const Iv iv = ExpBound(x);
    if (!Xm_IsFinite(iv.lo) || !Xm_IsFinite(iv.hi)) {
        return XM_NUMERIC;  // 溢出：失败路径不写 out / res（03 篇 §5.1）
    }
    const XmBall ball = BallFromInterval(iv);
    *out = ball;
    WriteCertified(ball, res, 0u);  // 指数**无兜底路径**
    return XM_OK;
}

XmStatus XmVerify_CertifyLog(double x, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(x) || !(x > 0.0)) {
        return XM_BAD_PARAM;
    }
    const Iv iv = LogBound(x);
    const XmBall ball = BallFromInterval(iv);
    *out = ball;
    WriteCertified(ball, res, 0u);  // 对数**无兜底路径**
    return XM_OK;
}

XmStatus XmVerify_CertifySin(double x, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(x)) {
        return XM_BAD_PARAM;
    }
    /* ★ 退化标志由内核逐层上报（28 篇 D-107）：`|x|` 极大时归约的带界宽度会让
     *   级数的收敛比值 >= 1 ⇒ 退化为**平凡界** ⇒ `degraded == 1` */
    bool degraded = false;
    const Iv iv = SinBound(x, &degraded);
    const XmBall ball = BallFromInterval(iv);
    *out = ball;
    WriteCertified(ball, res, degraded ? 1u : 0u);
    return XM_OK;
}

XmStatus XmVerify_CertifyCos(double x, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(x)) {
        return XM_BAD_PARAM;
    }
    /* ★ 退化标志由内核逐层上报（28 篇 D-107） */
    bool degraded = false;
    const Iv iv = CosBound(x, &degraded);
    const XmBall ball = BallFromInterval(iv);
    *out = ball;
    WriteCertified(ball, res, degraded ? 1u : 0u);
    return XM_OK;
}

XmStatus XmVerify_CertifySqrt(double x, XmBall* out, XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!Xm_IsFinite(x) || (x < 0.0)) {
        return XM_BAD_PARAM;
    }
    const Iv iv = SqrtBound(x);
    const XmBall ball = BallFromInterval(iv);
    *out = ball;
    WriteCertified(ball, res, 0u);  // 平方根**无兜底路径**
    return XM_OK;
}

}  // extern "C"
