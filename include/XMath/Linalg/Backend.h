/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Backend.h
 *  模块:   linalg（L3 稠密线性代数） / backend（后端状态查询）
 *  职责:   报告本构建实际使用的稠密分解后端（内置最小闭包 / 外部后端）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 语义不随后端变化**：03 篇 §7 的硬纪律是"后端缺失不得改变语义，只允许
 *      改变性能与误差界的保守度"。本层的内置实现是 XMath **自研的最小闭包**（07 篇
 *      §1.2 原则 1、§4.9），不是成熟库的复刻；本头让调用方能**问出**本构建实际走
 *      哪条路径，而不是靠猜。
 *
 *      **R2 公共头零后端命中**：本头**不出现任何后端库名**（07 篇 §6 验收锚点 27：
 *      对 Linalg 公共头目录的全文 grep，后端库名命中数必须为 0）——**包括注释里
 *      也不能出现**：本段刻意只说"后端适配文件"而不点名。
 *      后端的具体名字只允许出现在 `src/Linalg/` 下的后端适配文件内且受编译期守卫。
 *------------------------------------------------------------------------------
 *  依赖:   core/status
 *  导出:   XmLinalgBackend、XM_LINALG_BACKEND_BUILTIN、XM_LINALG_BACKEND_EXTERNAL、
 *          XmLinalg_CurrentBackend、XmLinalg_BackendQuery
 *  不变量: XmLinalg_CurrentBackend 恒返回本构建实际使用的后端；
 *          外部后端未编入时恒为 XM_LINALG_BACKEND_BUILTIN；
 *          外部适配落地前亦恒为 XM_LINALG_BACKEND_BUILTIN（不虚报）
 *  线程:   immutable
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *      2026-10-20  rev2  明确后端查询口径为"分解实际走的路径"；外部适配落地前
 *                      恒返回 BUILTIN（不虚报 EXTERNAL）
 *============================================================================*/
#ifndef XMATH_LINALG_BACKEND_H
#define XMATH_LINALG_BACKEND_H

#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 稠密分解后端标识 [STABLE]
typedef enum XmLinalgBackend {
    XM_LINALG_BACKEND_BUILTIN  = 0, ///< 内置自研最小闭包（本层的默认与唯一实现路径）
    XM_LINALG_BACKEND_EXTERNAL = 1  ///< 外部稠密后端（**适配落地后**才会被返回）
} XmLinalgBackend;

/**
 * @brief 查询本构建实际使用的稠密分解后端。[STABLE]
 * @return XmLinalgBackend 后端标识。
 * @note 本查询是**运行期**能力查询（回答"此刻能不能用"），与编译期能力宏不是一回事
 *       （03 篇 §3.5）。
 * @note 本查询报告的是**分解实际走的路径**：外部稠密后端的适配尚未落地 ⇒ 本轮恒返回
 *       `XM_LINALG_BACKEND_BUILTIN`，即使构建打开了外部后端选项（**不虚报后端**：
 *       虚报会让调用方误以为误差界的保守度由外部实现保证，03 篇 §7）。
 * @see XmLinalg_BackendQuery
 */
XmLinalgBackend XmLinalg_CurrentBackend(void);

/**
 * @brief 查询后端状态与内置覆盖范围（两段式第一步的配套查询）。[STABLE]
 * @param[out] backend 本构建的后端（可为 NULL）
 * @param[out] maxDim  内置实现覆盖的最大维数（可为 NULL）
 * @return XmStatus 成功返回 XM_OK。
 * @note `maxDim` 恒为 `XM_LINALG_MAX_DIM_F64`（本轮只实现 f64 档）。
 * @see XmLinalg_CurrentBackend
 */
XmStatus XmLinalg_BackendQuery(XmLinalgBackend* backend, int64_t* maxDim);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_BACKEND_H */
