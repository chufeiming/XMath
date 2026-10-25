/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Status.h
 *  模块:   linalg（L3 稠密线性代数） / status（本层段错误码与规模上限）
 *  职责:   L3 自有段（XM_SEG_LINALG）的错误码登记与内置覆盖范围常量
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 细分奇异码落在 L3 自有段，段号由 L0-Core 分配、段内序号由本层追加**：
 *      07 篇 §5 的失败语义表把"LU 检出精确零主元"判为 `XM_SINGULAR`，但 29 篇 §4
 *      的错误码全集与 L0-Core 的 `core/status` 都**没有**这个码——分给 L3 的只有段号
 *      `XM_SEG_LINALG`。故本层按 core/status 盒式头 R1（"段内序号只追加不复用"）在
 *      **自有段**内登记序号 1，并同时给出 07 篇原名与防撞别名。
 *
 *      **R2 同时给出两个名字是刻意的、不是冗余**：`XM_SINGULAR` 与 07 篇 §5 的字面
 *      一致，便于逐条对照验收锚点；`XM_LINALG_SINGULAR` 带模块前缀，若 L0-Core 日后
 *      在 core 段也登记同名码，两侧不会因宏重定义而互相破坏（宏重定义在不同取值下
 *      是编译期硬错误，会把整个仓库的构建打断）。**上游协调项见交付报告**。
 *
 *      **R3 规模上限是"能力边界"不是"精度档"**：07 篇 §4.9 裁定内置回退覆盖
 *      `n <= 512`（f64），超出即 `XM_UNSUPPORTED`（03 篇 §7：缺后端时不得静默降级
 *      改变语义）。本轮只实现 f64 档，f32/f80 档的入口尚不存在 ⇒ 调用方填
 *      `precisionTier != XM_LINALG_TIER_F64` 时按 07 篇 §5 判 `XM_BAD_PARAM`。
 *------------------------------------------------------------------------------
 *  依赖:   core/status（仅标准整型与段号宏）
 *  导出:   XM_SINGULAR、XM_LINALG_SINGULAR、XM_LINALG_MAX_DIM_F64
 *  不变量: XM_SINGULAR 恒等于 XM_LINALG_SINGULAR；二者段号恒为 XM_SEG_LINALG；
 *          XM_LINALG_MAX_DIM_F64 恒为 512
 *  线程:   immutable（全部为编译期常量）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_STATUS_H
#define XMATH_LINALG_STATUS_H

#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief L3 段专属错误码：出现**精确零主元**（**不必然意味着矩阵奇异**）或 rcond 估计判为 0。[STABLE]
 * @note 段号 XM_SEG_LINALG（由 L0-Core 分配），段内序号 1（由本层追加，只追加不复用）。
 * @note 语义见 07 篇 §5：LU 检出精确零主元、或 1-范数条件数估计给出 rcond = 0。
 * @note **失败不写出参**（core/status 盒式头 R2）：本码路径上分解结果与误差界
 *       全部保持调用方的原值。
 * @see XM_LINALG_SINGULAR
 */
#define XM_SINGULAR XM_MAKE_STATUS(XM_SEG_LINALG, 1)

/**
 * @brief `XM_SINGULAR` 的带模块前缀别名（防与 core 段同名码冲突）。[STABLE]
 * @note 与 `XM_SINGULAR` 恒等；两者可互换使用。
 * @see XM_SINGULAR
 */
#define XM_LINALG_SINGULAR XM_SINGULAR

/**
 * @brief 内置稠密实现覆盖的最大矩阵维数（f64 档）。[STABLE]
 * @note 07 篇 §4.9 裁定内置回退覆盖 `n <= 512`（f64）/ `n <= 2048`（f32）；
 *       本轮只实现 f64 档，超出覆盖范围的请求一律返回 `XM_UNSUPPORTED`，
 *       **不静默降级**（03 篇 §7：后端缺失不得改变语义）。
 * @see XM_UNSUPPORTED
 */
#define XM_LINALG_MAX_DIM_F64 512

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_STATUS_H */
