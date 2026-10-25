/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestVerifyCertify.cpp
 *  模块:   tests/Unit/Verify（横切-V 可验证计算） / 误差认证套件
 *  职责:   误差认证、可判定性四态收敛、离线证书版本绑定与后端能力边界
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **"可证界"必须真的包住真值**（16 篇 §6 锚点 11）：认证路径给出的界是
 *      **上界**不是估计 ⇒ 本文件用 L0-Arith 的**精确有理数**反查：对经典样例
 *      `0.1 + 0.2 − 0.3`，f64 直算给出 0.0（判不出符号），而精确值为正 ⇒
 *      断言本层给出的符号是"正"且 `workBits > 53` ⇒ **同时**证明了"界确实包住
 *      真值"与"精度提升是自适应的"（不是固定用某个精度）。
 *
 *      **自适应必须可观测**：`XmCertResult.workBits` 报告本次判定实际使用的
 *      工作精度 ⇒ 无相消的样例应报 53（f64 直算足够），有相消的样例应报 > 53
 *      （已升级到精确路径）。若实现永远报 53，这条会红。
 *
 *      **INCONCLUSIVE 必须被显式断言**（03 篇 §4.1）：`cert == XM_CERT_INCONCLUSIVE`
 *      时符号**必须**是 `XM_SIGN_ANY` ⇒ 本文件对每一条 INCONCLUSIVE 路径都断言
 *      这条不变量（"不知道"不得被悄悄吞掉）。
 *
 *      **证书的版本绑定必须生效**（16 篇 §6 锚点 13）：用**当前**库版本生成的
 *      证书 `valid == 1`；把次版本改成别的值后 `valid == 0` ⇒ 旧证书自动作废。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Verify 公共头、Arith 公共头
 *  导出:   XmTest_VerifyCertify_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-22  rev2  填充真实断言（W3-V01：横切-V 可验证计算层首批）
 *      2026-10-25  rev3  新增第 10 节：**退化标志 `degraded` 的契约锚**（28 篇
 *                   D-107）——认证族**每个**带 `XmCertResult` 出参的公共入口都构造
 *                   一次调用，断言 `degraded` 与该入口的语义一致（退化入口必须
 *                   为 1、非退化入口必须为 0）；退化路径被钉住（标量正弦 / 余弦在
 *                   `|x|` 极大时退化为平凡界）；失败路径（`XmVerify_CertifyPrecise`）
 *                   断言 **不写** 出参（含 `degraded`）。
 *                   ⇒ **只改测试 ⇒ 公共 API 签名与 ABI 零漂移**。
 *============================================================================*/
#include "XMath/Verify/Backend.h"
#include "XMath/Verify/Certify.h"
#include "XMath/Verify/Exact.h"

#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Rational.h"
#include "XMath/Core/Version.h"

#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>

#include "Framework/Assert.h"
#include "Framework/Case.h"

namespace {

/// 位型判零（22 篇 §4：禁浮点 `==` 作逻辑判断）
bool IsZeroBit(double x)
{
    return (std::bit_cast<uint64_t>(x) & 0x7FFFFFFFFFFFFFFFULL) == 0ULL;
}

/// 测试侧的独立 oracle：double → **精确**有理数
XmStatus ToExact(double x, XmRational* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x) || Xm_IsInf(x)) {
        return XM_BAD_PARAM;
    }
    if (IsZeroBit(x)) {
        return XmRational_FromInts(0, 1, out);
    }
    int e2 = 0;
    const double f = std::frexp(x, &e2);
    const int64_t m = static_cast<int64_t>(std::ldexp(f, 53));
    const int e = e2 - 53;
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
        XmBigInt_Release(two);
        if (st != XM_OK) {
            XmBigInt_Release(num);
            return st;
        }
        XmBigInt prod = nullptr;
        st = XmBigInt_Mul(num, scale, &prod);
        XmBigInt_Release(num);
        XmBigInt_Release(scale);
        if (st != XM_OK) {
            return st;
        }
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

/// 构造一份"已填好版本号"的结果容器
XmCertResult MakeRes()
{
    XmCertResult res;
    std::memset(&res, 0, sizeof res);
    res.structSize = static_cast<uint32_t>(sizeof(XmCertResult));
    return res;
}

/// 断言 INCONCLUSIVE 的不变量（cert == INCONCLUSIVE ⇒ sign == ANY）
void CheckInconclusiveInvariant(xmt::Case& c, const XmCertResult& res, const char* what)
{
    c.Check(res.cert == XM_CERT_INCONCLUSIVE, what);
    c.Check(res.sign == XM_SIGN_ANY, "INCONCLUSIVE 时符号必须是 ANY（不得被悄悄吞掉）");
}

}  // namespace

extern "C" int XmTest_VerifyCertify_Run(void);

extern "C" int XmTest_VerifyCertify_Run(void)
{
    xmt::Case c;

    /* ── 1. 精确符号判定：a − b ──────────────────────────────────────── */
    {
        XmCertResult res = MakeRes();
        c.Status(XmVerify_CertifySign(2.0, 1.0, &res), XM_OK, "a−b 的符号判定应成功");
        c.Check(res.cert == XM_CERT_EXACT, "a−b 的符号判定应为 EXACT");
        c.Check(res.sign == XM_SIGN_POS, "2−1 的符号应为正");

        XmCertResult res2 = MakeRes();
        c.Status(XmVerify_CertifySign(1.0, 2.0, &res2), XM_OK, "a−b 的符号判定应成功");
        c.Check(res2.sign == XM_SIGN_NEG, "1−2 的符号应为负");

        XmCertResult res3 = MakeRes();
        c.Status(XmVerify_CertifySign(1.0, 1.0, &res3), XM_OK, "a−b 的符号判定应成功");
        c.Check(res3.sign == XM_SIGN_ZERO, "1−1 的符号应精确为零");
        c.Check(res3.cert == XM_CERT_EXACT, "a−b 为零时判定应为 EXACT");
        c.Near("EXACT 判定的误差界应为 {0,0}", res3.err.abs, 0.0, 0.0, "精确判定无误差（契约等式）");

        XmCertResult res4 = MakeRes();
        c.Status(XmVerify_CertifySign(std::nan(""), 1.0, &res4), XM_BAD_PARAM, "NaN 入参应判坏参数");
    }

    /* ── 2. 自适应精度提升：f64 判不出时升级到精确路径（关键锚点）───── */
    {
        /* 经典样例：0.1 + 0.2 − 0.3 的 f64 直算恰为 0.0，精确值为正 */
        XmCertResult res = MakeRes();
        c.Status(XmVerify_CertifySumSign(0.1, 0.2, 0.3, &res), XM_OK, "和差的符号判定应成功");
        c.Check(res.cert == XM_CERT_EXACT, "升级路径给出的判定应为 EXACT");
        c.Check(res.sign == XM_SIGN_POS, "0.1+0.2−0.3 的精确符号为正（f64 直算给 0，必须升级）");
        c.Check(res.workBits > 53u, "有相消时必须升级精度（workBits > 53）");
        c.Check(res.workBits != 0u, "已执行的判定必须报告工作精度（workBits != 0）");
    }
    {
        /* 无相消：f64 直算就够 ⇒ workBits == 53（证明升级是"按需"而非固定） */
        XmCertResult res = MakeRes();
        c.Status(XmVerify_CertifySumSign(1.0, 2.0, 3.5, &res), XM_OK, "和差的符号判定应成功");
        c.Check(res.sign == XM_SIGN_NEG, "1+2−3.5 的符号应为负");
        c.Check(res.workBits == 53u, "无相消时 f64 直算足够（workBits == 53）");
    }
    {
        /* 精确为零：f64 直算即可判定 */
        XmCertResult res = MakeRes();
        c.Status(XmVerify_CertifySumSign(1.0, 2.0, 3.0, &res), XM_OK, "和差的符号判定应成功");
        c.Check(res.sign == XM_SIGN_ZERO, "1+2−3 的符号应精确为零");
    }
    {
        /* **整数量级（|x| >= 2^53）的精确路径**：2^60 + 2^60 − 2^61 在 f64 直算下
         * 得 0（判不出）⇒ 必须升级到精确路径；而 2^60 的精确形式是 `m·2^e`
         * （e >= 0 ⇒ 整数）⇒ 这一条同时钉死"double → 精确有理数"转换的
         * **e >= 0 分支**（该分支的分母恒为 1；若实现把 nullptr 当分母传下去，
         * 整数量级的精确路径会**静默失效** ⇒ 表现为"明明能判定却返回 INCONCLUSIVE"）。*/
        const double p = 1152921504606846976.0;  /* 2^60 */
        const double q = 2305843009213693952.0;  /* 2^61 */
        XmCertResult res = MakeRes();
        c.Status(XmVerify_CertifySumSign(p, p, q, &res), XM_OK, "和差的符号判定应成功");
        c.Check(res.cert == XM_CERT_EXACT, "整数量级的近相消也必须给出 EXACT 判定");
        c.Check(res.sign == XM_SIGN_ZERO, "2^60 + 2^60 − 2^61 的符号应精确为零");
        c.Check(res.workBits > 53u, "整数量级的近相消必须升级精度（workBits > 53）");
    }

    /* ── 3. 认证界必须真的包住真值（精确 oracle 反查）────────────────── */
    {
        /* 0.1 + 0.2 的精确值 > 0.3 ⇒ 认证判定的"正"与精确有理数一致 */
        XmRational r01 = nullptr;
        XmRational r02 = nullptr;
        XmRational r03 = nullptr;
        XmRational sum = nullptr;
        XmRational diff = nullptr;
        int32_t sign = 0;
        const bool ok = (ToExact(0.1, &r01) == XM_OK) && (ToExact(0.2, &r02) == XM_OK) &&
                        (ToExact(0.3, &r03) == XM_OK) && (XmRational_Add(r01, r02, &sum) == XM_OK) &&
                        (XmRational_Sub(sum, r03, &diff) == XM_OK) &&
                        (XmRational_Sign(diff, &sign) == XM_OK);
        c.Check(ok, "oracle：0.1+0.2−0.3 的精确有理数应可算出");
        c.Check(sign > 0, "oracle：0.1+0.2−0.3 的精确值应为正");
        XmCertResult res = MakeRes();
        c.Status(XmVerify_CertifySumSign(0.1, 0.2, 0.3, &res), XM_OK, "和差的符号判定应成功");
        c.Check((res.sign == XM_SIGN_POS) == (sign > 0),
                "认证给出的符号必须与精确有理数一致（界确实包住真值）");
        XmRational_Release(r01);
        XmRational_Release(r02);
        XmRational_Release(r03);
        XmRational_Release(sum);
        XmRational_Release(diff);
    }

    /* ── 4. 比值比较（几何谓词的原语）──────────────────────────────── */
    {
        XmCertResult res = MakeRes();
        c.Status(XmVerify_CertifyRatioSign(1.0, 3.0, 1.0, 3.0, &res), XM_OK, "比值符号判定应成功");
        c.Check(res.sign == XM_SIGN_ZERO, "1/3 − 1/3 的符号应精确为零");
        c.Check(res.workBits > 53u, "比值比较必须走精确路径（workBits > 53）");

        XmCertResult res2 = MakeRes();
        c.Status(XmVerify_CertifyRatioSign(1.0, 3.0, 1.0, 4.0, &res2), XM_OK, "比值符号判定应成功");
        /* 语义是 `a/b − c/d`（Exact.h 的契约）⇒ 1/3 − 1/4 = 1/12 **为正** */
        c.Check(res2.sign == XM_SIGN_POS, "1/3 − 1/4 的符号应为正（1/12 > 0）");

        XmCertResult res3 = MakeRes();
        c.Status(XmVerify_CertifyRatioSign(1.0, 0.0, 1.0, 4.0, &res3), XM_BAD_PARAM,
                 "零分母应判坏参数");
    }

    /* ── 5. 标量认证：可证界必须包含真值（libm 参照）────────────────── */
    {
        const double xs[] = {-2.0, -0.5, 0.0, 0.25, 1.0, 3.0};
        for (double x : xs) {
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_CertifyExp(x, &out, &res), XM_OK, "标量指数认证应成功");
            c.Check(res.certified == 1u, "标量指数认证的界必须是可证界");
            const double ref = std::exp(x);
            const double slack = 2.0 * Xm_UlpSize(ref);
            c.Check((ref >= out.center - out.radius - slack) &&
                        (ref <= out.center + out.radius + slack),
                    "标量指数认证的包围必须包含真值");
        }
    }
    {
        const double xs[] = {0.5, 1.0, 2.0, 7.5};
        for (double x : xs) {
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_CertifyLog(x, &out, &res), XM_OK, "标量对数认证应成功");
            const double ref = std::log(x);
            const double slack = 2.0 * Xm_UlpSize(ref);
            c.Check((ref >= out.center - out.radius - slack) &&
                        (ref <= out.center + out.radius + slack),
                    "标量对数认证的包围必须包含真值");
        }
    }
    {
        const double xs[] = {-3.0, -0.25, 0.0, 1.0, 4.5};
        for (double x : xs) {
            XmBall sout{0.0, 0.0};
            XmCertResult sres = MakeRes();
            c.Status(XmVerify_CertifySin(x, &sout, &sres), XM_OK, "标量正弦认证应成功");
            const double sref = std::sin(x);
            const double sslack = 2.0 * Xm_UlpSize(sref);
            c.Check((sref >= sout.center - sout.radius - sslack) &&
                        (sref <= sout.center + sout.radius + sslack),
                    "标量正弦认证的包围必须包含真值");

            XmBall cout{0.0, 0.0};
            XmCertResult cres = MakeRes();
            c.Status(XmVerify_CertifyCos(x, &cout, &cres), XM_OK, "标量余弦认证应成功");
            const double cref = std::cos(x);
            const double cslack = 2.0 * Xm_UlpSize(cref);
            c.Check((cref >= cout.center - cout.radius - cslack) &&
                        (cref <= cout.center + cout.radius + cslack),
                    "标量余弦认证的包围必须包含真值");
        }
    }
    {
        XmBall out{0.0, 0.0};
        XmCertResult res = MakeRes();
        c.Status(XmVerify_CertifySqrt(2.0, &out, &res), XM_OK, "标量平方根认证应成功");
        const double ref = std::sqrt(2.0);
        c.Check((ref >= out.center - out.radius) && (ref <= out.center + out.radius),
                "标量平方根认证的包围必须包含真值");
        c.Check(res.certified == 1u, "标量平方根认证的界必须是可证界");

        XmBall bad{0.0, 0.0};
        XmCertResult res2 = MakeRes();
        c.Status(XmVerify_CertifySqrt(-1.0, &bad, &res2), XM_BAD_PARAM, "负数的平方根应判坏参数");
        c.Status(XmVerify_CertifyLog(0.0, &bad, &res2), XM_BAD_PARAM, "零的对数应判坏参数");
    }

    /* ── 6. 离线证书：版本绑定（16 篇 §6 锚点 13）───────────────────── */
    {
        XmCertificateDesc desc;
        std::memset(&desc, 0, sizeof desc);
        desc.structSize = static_cast<uint32_t>(sizeof(XmCertificateDesc));
        desc.libVersionMajor = static_cast<uint32_t>(XM_VERSION_MAJOR);
        desc.libVersionMinor = static_cast<uint32_t>(XM_VERSION_MINOR);
        desc.backendId = 0u;
        desc.backendVersion = 0u;
        desc.precisionBits = 53;
        desc.center = 1.0;
        desc.radius = 0.5;

        XmCertificate* cert = nullptr;
        c.Status(XmVerify_CertificateCreate(&desc, &cert), XM_OK, "证书生成应成功");
        c.Check(cert != nullptr, "证书生成后句柄不得为空");

        XmCertificateInfo info;
        std::memset(&info, 0, sizeof info);
        info.structSize = static_cast<uint32_t>(sizeof(XmCertificateInfo));
        c.Status(XmVerify_CertificateInfo(cert, &info), XM_OK, "证书信息查询应成功");
        c.Check(info.valid == 1u, "与当前库版本一致的证书必须有效");
        c.Check(info.libVersionMajor == static_cast<uint32_t>(XM_VERSION_MAJOR),
                "证书信息应回显库主版本");

        XmBall bound{0.0, 0.0};
        c.Status(XmVerify_CertificateBound(cert, &bound), XM_OK, "证书包围球查询应成功");
        c.Ulp("证书包围球的球心应与描述符一致", bound.center, 1.0, 0.0);
        c.Ulp("证书包围球的半径应与描述符一致", bound.radius, 0.5, 0.0);

        /* 版本错配 ⇒ 证书作废（但**不是失败**：作废是数据） */
        XmCertificateDesc stale = desc;
        stale.libVersionMinor = static_cast<uint32_t>(XM_VERSION_MINOR) + 7u;
        XmCertificate* staleCert = nullptr;
        c.Status(XmVerify_CertificateCreate(&stale, &staleCert), XM_OK, "旧版本证书应能生成");
        XmCertificateInfo staleInfo;
        std::memset(&staleInfo, 0, sizeof staleInfo);
        staleInfo.structSize = static_cast<uint32_t>(sizeof(XmCertificateInfo));
        c.Status(XmVerify_CertificateInfo(staleCert, &staleInfo), XM_OK,
                 "版本错配的证书查询仍应返回 XM_OK（作废是数据不是错误）");
        c.Check(staleInfo.valid == 0u, "库次版本变更后旧证书必须作废（valid == 0）");
        XmVerify_CertificateRelease(staleCert);

        c.Status(XmVerify_CertificateRelease(cert), XM_OK, "证书释放应成功");
        c.Status(XmVerify_CertificateRelease(nullptr), XM_OK, "释放空证书应无操作");
    }

    /* ── 7. 后端能力边界（16 篇 §2.4 / §6 锚点 14）──────────────────── */
    {
        int32_t avail = 0;
        c.Status(XmVerify_BackendAvailable(XM_VERIFY_BACKEND_BUILTIN, &avail), XM_OK,
                 "内置后端的能力查询应成功");
        c.Check(avail == 1, "内置后端恒可用（零外部依赖）");

        int32_t arb = -1;
        c.Status(XmVerify_BackendAvailable(XM_VERIFY_BACKEND_ARB, &arb), XM_OK,
                 "Arb 后端的能力查询应成功");
        c.Check(arb == 0 || arb == 1, "Arb 后端的能力查询必须给出确定的 0/1（不得谎称能力）");

        int32_t mpfr = -1;
        c.Status(XmVerify_BackendAvailable(XM_VERIFY_BACKEND_MPFR, &mpfr), XM_OK,
                 "MPFR 后端的能力查询应成功");
        c.Check(mpfr == 0 || mpfr == 1, "MPFR 后端的能力查询必须给出确定的 0/1");

        uint32_t id = 99u;
        c.Status(XmVerify_BackendId(XM_VERIFY_BACKEND_BUILTIN, &id), XM_OK, "后端标识查询应成功");
        c.Check(id == 0u, "内置后端的标识号必须为 0（证书的版本绑定依赖它）");

        /* 认证专用接口：缺后端时必须报 XM_UNSUPPORTED 且不写出参 */
        XmBall out{7.0, 8.0};
        XmCertResult res = MakeRes();
        const XmStatus st = XmVerify_CertifyPrecise(1.0, 256, &out, &res);
        if (arb == 0 && mpfr == 0) {
            c.Status(st, XM_UNSUPPORTED, "缺任意精度后端时认证专用接口必须报 XM_UNSUPPORTED");
            c.Ulp("缺后端时认证专用接口不得写出参（球心）", out.center, 7.0, 0.0);
            c.Ulp("缺后端时认证专用接口不得写出参（半径）", out.radius, 8.0, 0.0);
        } else {
            c.Check(st == XM_OK || st == XM_NOT_IMPLEMENTED,
                    "有后端时认证专用接口应返回 OK 或诚实的未实现");
        }

        /* ★ 公共承诺 vs 实现：XmVerify_CertifyPrecise 的 `XM_OK` **在任何构型下都不可达**
         * —— 缺后端时返回 XM_UNSUPPORTED（能力缺失）、已编入后端时返回
         * XM_NOT_IMPLEMENTED（路径未接线）⇒ ⇒ 公共头已把成功承诺撤回，改承诺
         * XM_NOT_IMPLEMENTED（见 include/XMath/Verify/Backend.h 的 @retval 段）。
         * 本断言把「XM_OK 不可达」钉成可执行的证伪器：若将来有人把实现改成
         * 返回 XM_OK（或把公共头写回 XM_OK），本断言即转红。 */
        c.Check(st != XM_OK,
                "认证专用接口当前不得返回 XM_OK（成功路径未接通 ⇒ 公共头已撤回该承诺）");
    }

    /* ── 8. 精度预算与负路径 ─────────────────────────────────────────── */
    {
        int32_t bits = 0;
        c.Status(XmVerify_MaxPrecisionBits(&bits), XM_OK, "精度上限查询应成功");
        c.Check(bits > 0, "精度上限必须为正（否则精确路径永远不可用）");

        c.Status(XmVerify_CertifySign(1.0, 2.0, nullptr), XM_BAD_PARAM, "空结果容器应判坏参数");
        XmCertResult bad = MakeRes();
        bad.structSize = static_cast<uint32_t>(sizeof(XmCertResult)) + 4u;
        const XmCertResult before = bad;
        c.Status(XmVerify_CertifySign(1.0, 2.0, &bad), XM_BAD_PARAM, "structSize 不匹配应判坏参数");
        c.Check(std::memcmp(&bad, &before, sizeof bad) == 0,
                "坏参数路径不得写出参（容器必须保持调用方原值）");
        c.Status(XmVerify_CertifySumSign(1.0, 2.0, 3.0, nullptr), XM_BAD_PARAM,
                 "空结果容器应判坏参数");
    }

    /* ── 9. 触及能力边界 ⇒ 诚实收敛失败（"不知道"不得被吞掉）─────────── */
    {
        /* 1e-5 的精确有理数分母需要 70 位 ⇒ 超出 L0-Arith 有理数的 64 位上限
         * ⇒ 精确路径不可用 ⇒ 本层必须报 INCONCLUSIVE（**不猜**） */
        XmCertResult res = MakeRes();
        c.Status(XmVerify_CertifySumSign(1e-5, 1e-5, 2e-5, &res), XM_OK,
                 "触及精度预算时不得报失败（应返回 XM_OK + INCONCLUSIVE）");
        CheckInconclusiveInvariant(c, res, "触及精度预算时必须判为 INCONCLUSIVE");
        c.Check(res.err.abs > 0.0, "INCONCLUSIVE 时误差界必须如实填 +inf（不得填 0 冒充精确）");
    }

    /* ── 10. 退化标志 `degraded`（28 篇 D-107）：认证族全入口的显式置位锚 ────
     *
     *  契约（`include/XMath/Verify/Contract.h` 的 `XmCertResult.degraded`）：
     *    · `1` = 本次结果**由兜底/退化路径产出** ⇒ 结果**仍然包含真值**（不会给
     *      错值），但**不携带真包络信息**；
     *    · `0` = 真包络路径产出。
     *  ★ 本组对**每个**带 `XmCertResult` 出参的认证族公共入口构造一次调用，断言
     *    `degraded` 与**该入口的语义一致**（退化入口必须为 1、非退化入口必须为 0）
     *    ⇒ 「漏置 ⇒ 标志随机翻转」这条风险被断言钉死。 */
    {
        uint8_t degOr = 0u;

        /* 10.1 非退化入口：一律 0 */
        {
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_CertifyExp(1.0, &out, &res), XM_OK, "标量指数认证应成功");
            degOr |= res.degraded;
            c.Check(res.degraded == 0u, "标量指数认证：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res2 = MakeRes();
            c.Status(XmVerify_CertifyLog(2.0, &out, &res2), XM_OK, "标量对数认证应成功");
            degOr |= res2.degraded;
            c.Check(res2.degraded == 0u, "标量对数认证：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res3 = MakeRes();
            c.Status(XmVerify_CertifySqrt(2.0, &out, &res3), XM_OK, "标量平方根认证应成功");
            degOr |= res3.degraded;
            c.Check(res3.degraded == 0u, "标量平方根认证：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res4 = MakeRes();
            c.Status(XmVerify_CertifySin(1.0, &out, &res4), XM_OK, "标量正弦认证应成功");
            degOr |= res4.degraded;
            c.Check(res4.degraded == 0u, "标量正弦认证（量级正常）⇒ degraded 必须为 0");

            XmCertResult res5 = MakeRes();
            c.Status(XmVerify_CertifyCos(1.0, &out, &res5), XM_OK, "标量余弦认证应成功");
            degOr |= res5.degraded;
            c.Check(res5.degraded == 0u, "标量余弦认证（量级正常）⇒ degraded 必须为 0");

            XmCertResult res6 = MakeRes();
            c.Status(XmVerify_CertifySign(1.0, 0.5, &res6), XM_OK, "精确符号判定应成功");
            degOr |= res6.degraded;
            c.Check(res6.degraded == 0u, "精确符号判定：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res7 = MakeRes();
            c.Status(XmVerify_CertifySumSign(1.0, 2.0, 2.5, &res7), XM_OK, "精确和符号判定应成功");
            degOr |= res7.degraded;
            c.Check(res7.degraded == 0u, "精确和符号判定：无兜底路径 ⇒ degraded 必须为 0");

            XmCertResult res8 = MakeRes();
            c.Status(XmVerify_CertifyRatioSign(1.0, 3.0, 2.0, 6.0, &res8), XM_OK,
                     "精确比符号判定应成功");
            degOr |= res8.degraded;
            c.Check(res8.degraded == 0u, "精确比符号判定：无兜底路径 ⇒ degraded 必须为 0");
        }

        /* 10.2 退化入口：标量正弦 / 余弦在 `|x|` 极大时，归约的带界宽度让级数的
         *       收敛比值 >= 1 ⇒ **退化为平凡界** ⇒ 必须置 1。 */
        {
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            c.Status(XmVerify_CertifySin(1.0e17, &out, &res), XM_OK, "标量正弦认证应成功");
            degOr |= res.degraded;
            c.Check(res.degraded == 1u,
                    "标量正弦认证（|x| 极大 ⇒ 级数退化为平凡界）⇒ degraded 必须为 1");

            XmCertResult res2 = MakeRes();
            c.Status(XmVerify_CertifyCos(1.0e17, &out, &res2), XM_OK, "标量余弦认证应成功");
            degOr |= res2.degraded;
            c.Check(res2.degraded == 1u,
                    "标量余弦认证（|x| 极大 ⇒ 级数退化为平凡界）⇒ degraded 必须为 1");
        }

        /* 10.3 **失败路径不写出参** ⇒ 退化标志也**不得**被写（`XmVerify_CertifyPrecise`
         *       在缺后端 / 未接线两种构型下都返回非 XM_OK 且不写出参 ⇒ `res` 必须
         *       逐字节未变 ⇒ 这一点与本波无关，但顺带把"失败路径不写"钉住）。 */
        {
            XmBall out{0.0, 0.0};
            XmCertResult res = MakeRes();
            const XmCertResult before = res;
            const XmStatus st = XmVerify_CertifyPrecise(1.0, 64, &out, &res);
            c.Check(st != XM_OK, "认证专用接口在当前构型下不得返回 XM_OK（承诺兑现不了）");
            c.Check(std::memcmp(&res, &before, sizeof res) == 0,
                    "失败路径不得写出参：res 必须逐字节未变（含 degraded）");
        }

        /* 10.4 值域兜底：所有入口写出的 `degraded` 都必须落在 {0, 1} */
        c.Check(degOr <= 1u, "所有认证族入口写出的 degraded 都必须落在 {0,1}（不得是未定义值）");
    }

    return c.Report("VerifyCertify");
}
