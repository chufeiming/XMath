/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Version.cpp
 *  模块:   core（L0 底座） / version
 *  职责:   版本三元组与构建信息快照的实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      版本号提供函数而非仅宏：动态加载插件时，编译期宏可能与运行时库不是同
 *      一份构建，函数查询才是可靠的对账手段。本实现**直接取宏**，故函数与宏
 *      不可能漂移（漂移只会来自"两处各写一份字面量"，此实现结构上排除）。
 *
 *      构建信息里的浮点策略是**编译期事实**（XM_FP_FAST），不是运行期猜测：
 *      快速构型下结果不可跨构建比对，而"这次跑的到底是哪套浮点语义"必须能被
 *      程序自己回答，不能靠人记。
 *------------------------------------------------------------------------------
 *  依赖:   core/version
 *  导出:   XmVersion_Ask、XmVersion_AskBuild
 *  不变量: XmVersion_Ask 的返回值恒等于同名宏；
 *          fpPolicy 恒与编译期 XM_FP_FAST 一致
 *  线程:   immutable
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/

#include "XMath/Core/Version.h"

#include "XMath/Core/Diag.h"

#if defined(__clang__)
static const char* const kCompiler = "clang " __clang_version__;
#elif defined(_MSC_VER)
static const char* const kCompiler = "msvc";
#elif defined(__GNUC__)
static const char* const kCompiler = "gcc " __VERSION__;
#else
static const char* const kCompiler = "unknown";
#endif

/* 构建类型：优先取构建系统下发的 XM_BUILD_TYPE，缺失时按 NDEBUG 推导 */
#ifndef XM_BUILD_TYPE
#if defined(NDEBUG)
#define XM_BUILD_TYPE "Release"
#else
#define XM_BUILD_TYPE "Debug"
#endif
#endif

static const char* const kBuildType = XM_BUILD_TYPE;
static const char* const kBuildDate = __DATE__ " " __TIME__;

void XmVersion_Ask(int32_t* major, int32_t* minor, int32_t* patch)
{
    if (major != nullptr) {
        *major = XM_VERSION_MAJOR;
    }
    if (minor != nullptr) {
        *minor = XM_VERSION_MINOR;
    }
    if (patch != nullptr) {
        *patch = XM_VERSION_PATCH;
    }
}

XmStatus XmVersion_AskBuild(XmBuildInfo* out)
{
    XM_CHECK(out != nullptr, XM_BAD_PARAM);
    /* structSize 校验：结构体按版本化模式演进，旧调用方须被大声拒绝而非带病读取 */
    XM_CHECK(out->structSize == static_cast<int32_t>(sizeof(XmBuildInfo)), XM_BAD_PARAM);
    out->major = XM_VERSION_MAJOR;
    out->minor = XM_VERSION_MINOR;
    out->patch = XM_VERSION_PATCH;
    out->abiVersion = XMATH_ABI_VERSION;
    out->fpPolicy = (XM_FP_FAST != 0) ? XM_FP_POLICY_FAST : XM_FP_POLICY_STRICT;
    out->compiler = kCompiler;
    out->buildType = kBuildType;
    out->buildDate = kBuildDate;
    return XM_OK;
}
