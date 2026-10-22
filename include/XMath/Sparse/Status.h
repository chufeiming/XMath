/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Status.h
 *  模块:   sparse（L4 稀疏与图） / status（本层段错误码）
 *  职责:   L4 自有段（XM_SEG_SPARSE）的错误码登记：负环 / 奇异 / 填充超限 / 未收敛
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 段号由 L0-Core 分配、段内序号由本层追加**：08 篇 §4.5 与 §4.7 要求
 *      "负环检出"与"填充超限"必须是**可区分于普通失败**的专门状态码，而 L0-Core 的
 *      `core/status` 通用码表里没有这两条（通用码只有 XM_DOMAIN / XM_CONVERGENCE
 *      等）。故本层在**自有段** XM_SEG_SPARSE 内追加段内序号 1..4，只追加不复用
 *      （core/status 盒式头 R1：段内序号是编号空间，烧掉即烧掉）。
 *
 *      **R2 同时给出带模块前缀的名字，是刻意的不是冗余**：`XM_SPARSE_SINGULAR` 与
 *      L3 的 `XM_SINGULAR`（在 LINALG 段内、稠密分解用）**语义相近但来源不同**——
 *      L3 判的是稠密 LU 的精确零主元，本层判的是**稀疏后端自报**的奇异。二者若共用
 *      一个宏，调用方按"码值相等"判断来源就会误判；而跨段复用同一个宏还会让两个
 *      模块的语义被同一个编号绑架。⇒ 本层的码一律带 `XM_SPARSE_` 前缀。
 *
 *      **R3 失败不写出参**：本段全部错误码都遵守 core/status 盒式头 R2 与
 *      22 篇 §3.1 —— 失败时结果出参**保持调用方原值**（唯一例外是 XM_OVERFLOW：
 *      它必须写需求数，且只出现在两段式容量查询上）。
 *
 *      **R4 段内码的文本由本层提供（28 篇 D-19 / 29 篇 §4）**：Core 的
 *      `XmStatus_Text` 是**底座**，绝不允许反向依赖上层（00 篇 §3.1）⇒ 它对本段
 *      四条码只能返回 "XM_UNKNOWN" 哨兵文本。故本层另出 `XmSparse_StatusText`：
 *      调用方取文本的顺序是"**先查本层，再回落 Core 通用表**"。
 *------------------------------------------------------------------------------
 *  依赖:   core/status（仅标准整型与段号宏）
 *  导出:   XM_SPARSE_FILL_LIMIT、XM_SPARSE_SINGULAR、XM_SPARSE_NEGATIVE_CYCLE、
 *          XM_SPARSE_NOT_CONVERGED、XmSparse_StatusText
 *  不变量: ① 四条码的段号恒为 XM_SEG_SPARSE；② 四条码两两不相等；
 *          ③ XM_SPARSE_NEGATIVE_CYCLE 与通用码 XM_DOMAIN 不相等（负环必须可区分）；
 *          ④ XmSparse_StatusText 对本段四码恒返回非 NULL 静态串，对段外码返回 NULL
 *  线程:   immutable（全部为编译期常量与纯查表）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：稀疏与图层第一批 —— 本层段错误码登记）
 *      2026-10-21  rev2  补 `XmSparse_StatusText`（28 篇 D-19：段内码的文本由
 *                        所属层提供；Core 不得反向依赖上层）—— 四条码本身未改动
 *============================================================================*/
#ifndef XMATH_SPARSE_STATUS_H
#define XMATH_SPARSE_STATUS_H

#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 稀疏求解的**填充量超过调用方给定的上限**。[STABLE]
 * @note 段号 XM_SEG_SPARSE（由 L0-Core 分配），段内序号 1（由本层追加，只追加不复用）。
 * @note 语义见 08 篇 §4.7：填充上限是求解接口的**一等参数**，超限必须以本码明确表达，
 *       **不得**降级为普通失败（否则调用方无法区分"矩阵难解"与"你给的预算不够"）。
 * @note 失败时结果出参不写（core/status 盒式头 R3）。
 * @see XM_SPARSE_NOT_CONVERGED
 */
#define XM_SPARSE_FILL_LIMIT XM_MAKE_STATUS(XM_SEG_SPARSE, 1)

/**
 * @brief 稀疏求解被后端判定为**奇异**。[STABLE]
 * @note 段号 XM_SEG_SPARSE，段内序号 2。
 * @note 语义见 08 篇 §4.7：`XmSparseSolveStatus` 的四类失败语义之一（奇异）。
 * @note **与 L3 的 `XM_SINGULAR` 不是同一个码**：那条判的是稠密 LU 的精确零主元
 *       （LINALG 段），本条判的是**稀疏后端自报**的奇异（SPARSE 段）——见本头 R2。
 * @see XM_SPARSE_FILL_LIMIT
 */
#define XM_SPARSE_SINGULAR XM_MAKE_STATUS(XM_SEG_SPARSE, 2)

/**
 * @brief Bellman–Ford 检出**负环**。[STABLE]
 * @note 段号 XM_SEG_SPARSE，段内序号 3。
 * @note 语义见 08 篇 §4.5：第 k 轮仍可松弛 ⇒ 图中存在负环 ⇒ 返回**专门的失败码**，
 *       且必须与通用码 XM_DOMAIN **可区分**（负环是图的性质，不是"参数越界"）。
 * @note 失败时距离 / 前驱 / 误差界出参一律不写。
 * @see XM_DOMAIN
 */
#define XM_SPARSE_NEGATIVE_CYCLE XM_MAKE_STATUS(XM_SEG_SPARSE, 3)

/**
 * @brief 迭代型求解后端**未收敛**。[STABLE]
 * @note 段号 XM_SEG_SPARSE，段内序号 4。
 * @note 语义见 08 篇 §4.7：`XmSparseSolveStatus` 的四类失败语义之一（未收敛）。
 * @note 与通用码 XM_CONVERGENCE 的区别：通用码是"迭代类算法未达容差"的**泛化**语义，
 *       本码是**稀疏求解接口**上的专用表达，二者不可互相替代（08 篇 §5 语义表）。
 * @see XM_SPARSE_FILL_LIMIT
 */
#define XM_SPARSE_NOT_CONVERGED XM_MAKE_STATUS(XM_SEG_SPARSE, 4)

/**
 * @brief 取本层段内专有错误码的人可读文本。[STABLE]
 * @param[in] st 待翻译的错误码（任意段）。
 * @return 静态字符串指针；`st` 属本段（XM_SEG_SPARSE）时返回该码的文本，
 *         `st` 属其它段时返回 **NULL**（调用方据此回落 Core 的 `XmStatus_Text`）。
 * @note 28 篇 D-19 / 29 篇 §4：段内码的文本**由所属层提供** —— Core 是底座，
 *       不得反向依赖上层（00 篇 §3.1）⇒ Core 通用表对本段四码只会给 "XM_UNKNOWN"。
 * @note 返回值是**静态常量**，调用方禁止释放；对 XM_OK 亦返回 NULL（成功不是错误码）。
 * @warning 本函数**恒不失败**：它没有状态码返回，段外码以 NULL 表示。
 * @see XmStatus_Text()
 */
const char* XmSparse_StatusText(XmStatus st);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPARSE_STATUS_H */
