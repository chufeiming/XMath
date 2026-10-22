/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Status.cpp
 *  模块:   sparse（L4 稀疏与图） / status（本层段错误码的文本翻译）
 *  职责:   L4 自有段（XM_SEG_SPARSE）错误码的人可读文本
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 段内码的文本由所属层提供**（28 篇 D-19 / 29 篇 §4）：Core 的
 *      `XmStatus_Text` 是**底座**，绝不允许反向依赖上层（00 篇 §3.1）⇒ 它对本段
 *      四条码只能返回 "XM_UNKNOWN" 哨兵文本。本层另出 `XmSparse_StatusText`：
 *      调用方取文本的顺序是"**先查本层，再回落 Core 通用表**"。
 *
 *      **R2 段外码一律返回 NULL**（而不是一段"未知"的占位文本）：调用方据此
 *      回落 Core 通用表 ⇒ 本函数不重复 Core 的职责，也就不会出现"两处文本不一致"
 *      的分叉。返回 NULL 而非空串，是为了让"本层不负责这个码"这件事**可判定**。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、sparse/status
 *  导出:   XmSparse_StatusText
 *  不变量: ① 本段四码恒返回非 NULL 静态串；② 段外码（含 XM_OK）恒返回 NULL
 *  线程:   immutable（纯查表）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：稀疏与图层第一批 —— 本层段错误码文本）
 *============================================================================*/
#include "XMath/Core/Status.h"
#include "XMath/Sparse/Status.h"

const char* XmSparse_StatusText(XmStatus st)
{
    switch (st) {
    case XM_SPARSE_FILL_LIMIT:
        return "XM_SPARSE_FILL_LIMIT: 稀疏求解的填充量超过调用方给定的上限";
    case XM_SPARSE_SINGULAR:
        return "XM_SPARSE_SINGULAR: 稀疏求解被求解后端判定为奇异";
    case XM_SPARSE_NEGATIVE_CYCLE:
        return "XM_SPARSE_NEGATIVE_CYCLE: Bellman-Ford 检出从源点可达的负环";
    case XM_SPARSE_NOT_CONVERGED:
        return "XM_SPARSE_NOT_CONVERGED: 迭代型求解后端未达容差";
    default:
        return nullptr;   // 段外码：调用方回落 Core 的 XmStatus_Text
    }
}
