/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Version.h
 *  模块:   core（L0 底座） / version（版本与构建标识）
 *  职责:   版本三元组、ABI 版本号与运行时构建信息查询
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R16 版本三元组与 ABI 标签分开**：ABI 冻结粒度是 minor——补丁号变化不
 *      影响 ABI，minor 变化即破坏性变更（新增出参、改签名）。故 ABI 版本单独
 *      常量化（XMATH_ABI_VERSION），供门禁与 ABI 快照对账。
 *
 *      **R17 版本既有宏也有函数**：宏是编译期常量（便于 `#if` 与静态断言），
 *      函数是运行期查询（动态加载插件时，编译期宏可能与运行时库不是同一份构建）。
 *      二者**必须同源**——Version.cpp 的实现直接取宏，故不可能漂移。
 *
 *      **R18 构建信息用于复现取证，不是装饰**：位级可复现是本库的核心承诺之一，
 *      而"同一个输入在不同机器上给出不同末位"的排查，第一步就是比对编译旗与
 *      浮点策略。因此构建信息里**浮点策略（严格/快速）是一等字段**——它直接
 *      决定结果能否跨构建比对，不能只靠"用户记得自己开过 XM_FP_FAST"。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision（仅取 XM_FP_FAST 与 XmFpPolicy）
 *  导出:   XM_VERSION_MAJOR、XM_VERSION_MINOR、XM_VERSION_PATCH、XMATH_ABI_VERSION、
 *          XmBuildInfo、XmVersion_Ask、XmVersion_AskBuild
 *  不变量: XmVersion_Ask 的返回值恒等于同名宏；XmBuildInfo.structSize 必填；
 *          XmVersion_AskBuild 返回的 fpPolicy 恒与编译期 XM_FP_FAST 一致
 *  线程:   immutable（纯查表，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/
#ifndef XMATH_CORE_VERSION_H
#define XMATH_CORE_VERSION_H

#include <stdint.h>

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#ifdef __cplusplus
extern "C" {
#endif

/// 主版本号：允许不兼容变更（ABI 可破） [STABLE]
#define XM_VERSION_MAJOR 0

/// 次版本号：ABI 冻结粒度（随 minor 递增即破坏性变更） [STABLE]
#define XM_VERSION_MINOR 1

/// 修订号：仅缺陷修复与内部实现调整（不影响 ABI） [STABLE]
#define XM_VERSION_PATCH 0

/// ABI 版本常量（高 16 位主版本 + 低 16 位次版本） [STABLE]
/// 用途：插件/归档在加载时与运行时库对账，避免版本错配静默出错
#define XMATH_ABI_VERSION ((XM_VERSION_MAJOR << 16) | XM_VERSION_MINOR)

/// 构建信息快照（版本化结构体：追加字段时以 structSize 拒收旧调用方）
typedef struct XmBuildInfo {
    int32_t     structSize;  ///< 必须置为 sizeof(XmBuildInfo)，否则 XM_BAD_PARAM
    int32_t     major;       ///< 主版本号（= XM_VERSION_MAJOR）
    int32_t     minor;       ///< 次版本号（= XM_VERSION_MINOR）
    int32_t     patch;       ///< 修订号（= XM_VERSION_PATCH）
    int32_t     abiVersion;  ///< ABI 版本号（= XMATH_ABI_VERSION）
    XmFpPolicy  fpPolicy;    ///< 浮点策略：严格（位级可复现）或快速（放弃位级可复现）
    const char* compiler;    ///< 编译器标识（静态字符串，调用方禁止释放）
    const char* buildType;   ///< 构建类型（静态字符串，调用方禁止释放）
    const char* buildDate;   ///< 构建日期（静态字符串，调用方禁止释放）
} XmBuildInfo;

/**
 * @brief 查询版本三元组（三者均可空，忽略不关心的分量）。[STABLE]
 * @param[out] major 主版本号（可空）。
 * @param[out] minor 次版本号（可空）。
 * @param[out] patch 修订号（可空）。
 * @note 纯读，无副作用；可在任意线程调用。
 * @see XmVersion_AskBuild()
 */
void XmVersion_Ask(int32_t* major, int32_t* minor, int32_t* patch);

/**
 * @brief 查询构建信息快照（版本 + 编译标识 + 浮点策略）。[STABLE]
 * @param[out] out 构建信息（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空或 out->structSize != sizeof(XmBuildInfo)。
 * @note 调用方须先填 out->structSize —— 结构体按版本化模式演进（见盒式头 R18）。
 * @warning fpPolicy == XM_FP_POLICY_FAST 意味着**本结果不可跨构建比对**。
 * @see XmBuildInfo
 */
XmStatus XmVersion_AskBuild(XmBuildInfo* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_CORE_VERSION_H */
