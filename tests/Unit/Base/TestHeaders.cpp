/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestHeaders.cpp
 *  模块:   tests/Unit/Base（契约冻结断言）
 *  职责:   公共头契约冻结断言——版本三元组、ABI 版本、错误码值、结构体尺寸、段宏
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **枚举即 ABI**：错误码、严重级、库类型的值一旦发布就是调用方依赖的常量
 *      （调用方会存进日志、跨进程传、写进回归快照）。改值等于让所有旧记录语义
 *      错乱。故本文件把每个值**逐个钉死**——不是为了"测试覆盖率"，而是为了让
 *      任何人改动这些值时**必然**看到一条红。
 *
 *      **本文件显式包含全部公共头**：伞头只做聚合，若某个公共头自身编译不过
 *      （缺 include、守卫写错、依赖了不该依赖的头），只有"逐个显式 include"
 *      才能暴露——只 include 伞头会被聚合掩盖。
 *
 *      **编译期与运行期双保险**：static_assert 让违约在编译期就红（无法被绕过），
 *      运行期断言让违约进入台账（门禁能看见"哪一条契约破了"）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、全部公共头
 *  导出:   XmTest_Headers_Run
 *  不变量: 本套件全绿 ⇒ 公共头的冻结契约未被破坏
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/

#include "XMath/XMath.h" /* 伞头：须能独立编译通过 */

#include "XMath/Core/Class.h"
#include "XMath/Core/Diag.h"
#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Core/Thread.h"
#include "XMath/Core/Version.h"

#include <cstdint>
#include <cstring>

#include "Framework/Assert.h"
#include "Framework/Case.h"

/* ── 编译期冻结（违约即编译失败） ───────────────────────────────────────── */
static_assert(XM_VERSION_MAJOR == 0, "主版本号冻结为 0");
static_assert(XM_VERSION_MINOR == 1, "次版本号冻结为 1");
static_assert(XM_VERSION_PATCH == 0, "修订号冻结为 0");
static_assert(XMATH_ABI_VERSION == ((XM_VERSION_MAJOR << 16) | XM_VERSION_MINOR), "ABI 版本构成");
static_assert(XMATH_ABI_VERSION == 1, "ABI 版本冻结为 1");

static_assert(sizeof(XmStatus) == 4, "XmStatus 必须是 32 位");
static_assert(sizeof(XmSeverity) == 4, "XmSeverity 枚举宽度冻结为 4");
static_assert(sizeof(XmCert) == 4, "XmCert 枚举宽度冻结为 4");
static_assert(sizeof(XmErrBound) == 16, "XmErrBound 尺寸冻结为 16");
static_assert(sizeof(XmReal) == 8, "XmReal 必须是双精度");
static_assert(sizeof(XmReal32) == 4, "XmReal32 必须是单精度");

/* 段宏取值冻结（段号是编号空间，重排即破坏） */
static_assert(XM_SEG_CORE == 0x0000, "段号冻结");
static_assert(XM_SEG_ARITH == 0x0001, "段号冻结");
static_assert(XM_SEG_SYMBOLIC == 0x0002, "段号冻结");
static_assert(XM_SEG_LINALG == 0x0003, "段号冻结");
static_assert(XM_SEG_SPARSE == 0x0004, "段号冻结");
static_assert(XM_SEG_OPTIM == 0x0005, "段号冻结");
static_assert(XM_SEG_NUMERIC == 0x0006, "段号冻结");
static_assert(XM_SEG_SPECIAL == 0x0007, "段号冻结");
static_assert(XM_SEG_STATS == 0x0008, "段号冻结");
static_assert(XM_SEG_AUTODIFF == 0x0009, "段号冻结");
static_assert(XM_SEG_GEOMETRY == 0x000A, "段号冻结");
static_assert(XM_SEG_PLATFORM == 0x000B, "段号冻结");
static_assert(XM_SEG_VERIFY == 0x0FFD, "段号冻结");
static_assert(XM_SEG_GPU == 0x0FFE, "段号冻结");
static_assert(XM_SEG_EXT == 0x0FFF, "段号冻结");

/* 错误码值逐个冻结（枚举即 ABI）。Core 段号 = 0x0000，故 Core 段的码即段内序号 */
static_assert(XM_OK == 0, "XM_OK 恒为 0");
static_assert(XM_BAD_PARAM == 0x00000001, "错误码冻结");
static_assert(XM_OOM == 0x00000002, "错误码冻结");
static_assert(XM_NOT_IMPLEMENTED == 0x00000003, "错误码冻结");
static_assert(XM_OVERFLOW == 0x00000004, "错误码冻结");
static_assert(XM_DOMAIN == 0x00000005, "错误码冻结");
static_assert(XM_CONVERGENCE == 0x00000006, "错误码冻结");
static_assert(XM_PRECISION == 0x00000007, "错误码冻结");
static_assert(XM_NUMERIC == 0x00000008, "错误码冻结");
static_assert(XM_UNSUPPORTED == 0x00000009, "错误码冻结");
static_assert(XM_INVALID_STATE == 0x0000000A, "错误码冻结");
static_assert(XM_MAKE_STATUS(XM_SEG_VERIFY, 7) == 0x0FFD0007, "非零段号的组装");

/* 严重级与认证级取值冻结 */
static_assert(XM_SEV_NONE == 0, "严重级冻结");
static_assert(XM_SEV_MILD == 1, "严重级冻结");
static_assert(XM_SEV_SERIOUS == 2, "严重级冻结");
static_assert(XM_SEV_FATAL == 3, "严重级冻结");
static_assert(XM_CERT_EXACT == 0, "认证级冻结");
static_assert(XM_CERT_BOUNDED == 1, "认证级冻结");
static_assert(XM_CERT_UNVERIFIED == 2, "认证级冻结");
static_assert(XM_CERT_INCONCLUSIVE == 3, "认证级冻结");
static_assert(XM_CLASS_INVALID == 0, "库类型零值哨兵冻结");
static_assert(XM_CLASS_GPU == 14, "库类型取值冻结");
static_assert(XM_CLASS_COUNT == 15, "库类型总数冻结");

/* 浮点开关与认证封顶必须自洽（快速模式不得宣称 BOUNDED） */
static_assert((XM_CERT_ALLOW_BOUNDED == 0) || (XM_FP_FAST == 0),
              "快速浮点模式与 BOUNDED 认证互斥");

int XmTest_Headers_Run(void)
{
    xmt::Case c;

    /* ── 版本三元组与 ABI ── */
    int32_t major = -1;
    int32_t minor = -1;
    int32_t patch = -1;
    XmVersion_Ask(&major, &minor, &patch);
    c.Check(major == XM_VERSION_MAJOR, "版本主号 == 宏");
    c.Check(minor == XM_VERSION_MINOR, "版本次号 == 宏");
    c.Check(patch == XM_VERSION_PATCH, "版本修订号 == 宏");
    c.Check(XMATH_ABI_VERSION == 1, "ABI 版本 == (MAJOR<<16)|MINOR");
    c.Check(XM_SUCCEEDED(XM_OK), "XM_OK 判成功");
    c.Check(!XM_SUCCEEDED(XM_BAD_PARAM), "非 0 码不判成功");

    /* ── 错误码的段/序号分解 ── */
    c.Check(XmStatus_Segment(XM_BAD_PARAM) == XM_SEG_CORE, "错误码段号分解");
    c.Check(XmStatus_Number(XM_BAD_PARAM) == 1, "错误码段内序号分解");
    c.Check(XmStatus_Segment(XM_OK) == 0, "XM_OK 段号为 0");
    c.Check(XmStatus_Number(XM_OK) == 0, "XM_OK 段内序号为 0");
    c.Check(XM_MAKE_STATUS(XM_SEG_VERIFY, 7) == 0x0FFD0007, "错误码组装");

    /* ── 严重级分档（盒式头 R3） ── */
    c.Check(XmStatus_Severity(XM_OK) == XM_SEV_NONE, "XM_OK 严重级为 NONE");
    c.Check(XmStatus_Severity(XM_NOT_IMPLEMENTED) == XM_SEV_MILD, "未实现为 MILD");
    c.Check(XmStatus_Severity(XM_UNSUPPORTED) == XM_SEV_MILD, "后端缺失为 MILD");
    c.Check(XmStatus_Severity(XM_OVERFLOW) == XM_SEV_MILD, "容量不足为 MILD");
    c.Check(XmStatus_Severity(XM_OOM) == XM_SEV_FATAL, "内存耗尽为 FATAL");
    c.Check(XmStatus_Severity(XM_BAD_PARAM) == XM_SEV_SERIOUS, "坏参数为 SERIOUS");
    c.Check(XmStatus_Severity(XM_DOMAIN) == XM_SEV_SERIOUS, "值域外为 SERIOUS");
    c.Check(XmStatus_Severity(XM_CONVERGENCE) == XM_SEV_SERIOUS, "不收敛为 SERIOUS");
    c.Check(XmStatus_Severity(XM_PRECISION) == XM_SEV_SERIOUS, "精度不足为 SERIOUS");
    c.Check(XmStatus_Severity(XM_NUMERIC) == XM_SEV_SERIOUS, "数值失效为 SERIOUS");
    c.Check(XmStatus_Severity(XM_INVALID_STATE) == XM_SEV_SERIOUS, "状态非法为 SERIOUS");
    /* 未登记码按 SERIOUS 处理：漏登记要表现为可诊断的严重错误，而非被静默忽略 */
    c.Check(XmStatus_Severity(XM_MAKE_STATUS(XM_SEG_CORE, 999)) == XM_SEV_SERIOUS,
            "未登记码按 SERIOUS 处理");

    /* ── 文本恒非 NULL ── */
    c.Check(std::strcmp(XmStatus_Text(XM_OK), "XM_OK") == 0, "XM_OK 文本");
    c.Check(std::strcmp(XmStatus_Text(XM_BAD_PARAM), "XM_BAD_PARAM") == 0, "XM_BAD_PARAM 文本");
    c.Check(std::strcmp(XmStatus_Text(XM_INVALID_STATE), "XM_INVALID_STATE") == 0,
            "XM_INVALID_STATE 文本");
    c.Check(std::strcmp(XmStatus_Text(XM_MAKE_STATUS(XM_SEG_CORE, 999)), "XM_UNKNOWN") == 0,
            "未登记码文本为哨兵");
    c.Check(XmStatus_Text(XM_OK) != nullptr, "文本恒非 NULL");

    /* ── 构建信息 ── */
    XmBuildInfo info;
    std::memset(&info, 0, sizeof info);
    info.structSize = static_cast<int32_t>(sizeof(XmBuildInfo));
    c.Status(XmVersion_AskBuild(&info), XM_OK, "构建信息查询成功");
    c.Check(info.major == XM_VERSION_MAJOR, "构建信息主号");
    c.Check(info.minor == XM_VERSION_MINOR, "构建信息次号");
    c.Check(info.patch == XM_VERSION_PATCH, "构建信息修订号");
    c.Check(info.abiVersion == XMATH_ABI_VERSION, "构建信息 ABI 版本");
    c.Check(info.compiler != nullptr, "编译器标识非空");
    c.Check(info.buildType != nullptr, "构建类型非空");
    c.Check(info.buildDate != nullptr, "构建日期非空");
    const XmFpPolicy expectPolicy =
        (XM_FP_FAST != 0) ? XM_FP_POLICY_FAST : XM_FP_POLICY_STRICT;
    c.Check(info.fpPolicy == expectPolicy, "构建信息浮点策略与编译期一致");

    /* ── 库类型分类 ── */
    c.Check(std::strcmp(XmClass_Text(XM_CLASS_CORE), "XM_CLASS_CORE") == 0, "库类型文本");
    /* 越界枚举值：刻意走**运行期变量**——常量越界的 enum 转换在 -Wconversion 下
       是未定义行为，编译器会拒绝把它写成常量表达式 */
    int32_t rawClass = 999;
    const XmClass bogusClass = static_cast<XmClass>(rawClass);
    c.Check(std::strcmp(XmClass_Text(bogusClass), "XM_CLASS_UNKNOWN") == 0,
            "未登记库类型文本为哨兵");
    c.Check(XmClass_IsLayer(XM_CLASS_CORE), "Core 是正式层");
    c.Check(XmClass_IsLayer(XM_CLASS_PLATFORM), "Platform 是正式层");
    c.Check(!XmClass_IsLayer(XM_CLASS_VERIFY), "Verify 不是正式层");
    c.Check(!XmClass_IsLayer(XM_CLASS_INVALID), "Invalid 不是正式层");
    c.Check(XmClass_IsCrossCutting(XM_CLASS_VERIFY), "Verify 是横切层");
    c.Check(XmClass_IsCrossCutting(XM_CLASS_GPU), "GPU 是横切层");
    c.Check(!XmClass_IsCrossCutting(XM_CLASS_CORE), "Core 不是横切层");
    c.Check(XmClass_Capabilities(XM_CLASS_INVALID) == XM_CAP_NONE, "Invalid 无能力");
    c.Check(XmClass_HasCapability(XM_CLASS_SPARSE, XM_CAP_SPARSE), "稀疏层有稀疏能力");
    c.Check(!XmClass_HasCapability(XM_CLASS_SPARSE, XM_CAP_GPU), "稀疏层无 GPU 能力");
    c.Check(!XmClass_HasCapability(XM_CLASS_INVALID, XM_CAP_SPARSE), "Invalid 无任何能力");
    /* 严格模式才可宣称位级可复现（盒式头 R18：宣称不具备的能力比不宣称更糟） */
    const XmCapability libCaps = Xm_Library_Capabilities();
    c.Check((libCaps & XM_CAP_BIT_REPRODUCIBLE) != XM_CAP_NONE, "库能力含位级可复现");
    c.Check((libCaps & XM_CAP_CERTIFIED) != XM_CAP_NONE, "库能力含可验证契约");

    /* ── 精度 traits（编译期常量，公共面不产生符号） ── */
    c.Check(XmRealTraits<double>::kDigits == 53, "double 有效位数");
    c.Check(XmRealTraits<float>::kDigits == 24, "float 有效位数");
    c.Check(XmRealTraits<long double>::kDigits >= 53, "long double 有效位数不小于 double");
    c.Check(XmRealTraits<double>::kEpsilon == DBL_EPSILON, "double 机器精度取自 <cfloat>");
    c.Check(XmRealTraits<float>::kEpsilon == FLT_EPSILON, "float 机器精度取自 <cfloat>");
    c.Check(XM_REAL_EPSILON == DBL_EPSILON, "XM_REAL_EPSILON 常量");

    return c.Report("Headers");
}
