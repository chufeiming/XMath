/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Opts.cpp
 *  模块:   linalg（L3 稠密线性代数） / opts（版本化选项）
 *  职责:   XmLinalgOpts 默认值填充、版本与精度档校验、分块大小越界判定
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 校验顺序是契约的一部分**：先判 `structSize`（**不读任何其它字段**就
 *      返回），再判 `version`，再判精度档，最后才判分块大小。理由：结构体是版本化
 *      的，调用方可能来自更早的版本 ⇒ 它的结构更小 ⇒ 读它没有提供的字段是越界
 *      访问。先判尺寸就把这条路径彻底堵死。
 *
 *      **R2 分块大小越界不静默钳位**：07 篇 §4.1 明文"超出返回 `XM_BAD_PARAM`，
 *      **不静默钳位**"——静默钳位会让调用方以为自己要的块大小生效了。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/opts
 *  导出:   XmLinalg_OptsInit、XmLinalg_OptsValidate、XmLinalg_QueryInit
 *  不变量: XmLinalg_OptsInit 之后 structSize == sizeof(XmLinalgOpts) 且 reserved 全 0
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Opts.h"

#include <cstddef>

void XmLinalg_OptsInit(XmLinalgOpts* opts)
{
    if (opts == nullptr) {
        return;
    }
    opts->structSize = static_cast<uint32_t>(sizeof(XmLinalgOpts));
    opts->version = XM_LINALG_OPTS_VERSION;
    opts->blockSize = 0;    /* <= 0 ⇒ 由实现按缓存启发式选取 */
    opts->maxIterations = 0; /* <= 0 ⇒ 实现默认 */
    opts->oversample = -1;  /* < 0 ⇒ 未指定（显式形参 / 实现默认兜底） */
    opts->rankDecision = 0; /* 0 = 不执行秩判定 */
    opts->precisionTier = XM_LINALG_TIER_F64;
    opts->pivotMode = 0; /* 预留（当前不生效）：本版只实现部分主元 */
    for (int i = 0; i < 5; ++i) {
        opts->reserved[i] = 0;
    }
}

XmStatus XmLinalg_OptsValidate(const XmLinalgOpts* opts, int64_t rows, int64_t cols)
{
    if (opts == nullptr) {
        return XM_OK; /* 全默认 */
    }
    /* R1：先判尺寸，且在读取任何其它字段之前返回 */
    if (opts->structSize < static_cast<uint32_t>(sizeof(XmLinalgOpts))) {
        return XM_BAD_PARAM;
    }
    if (opts->version != XM_LINALG_OPTS_VERSION) {
        return XM_BAD_PARAM;
    }
    if (opts->precisionTier != XM_LINALG_TIER_F64) {
        /* 精度由入口名决定；本字段只是入参校验镜像（07 篇 §2.2） */
        return XM_BAD_PARAM;
    }
    if (opts->blockSize > 0) {
        const int64_t limit = (rows < cols) ? rows : cols;
        if (opts->blockSize > limit) {
            /* 07 篇 §4.1：不静默钳位 */
            return XM_BAD_PARAM;
        }
    }
    return XM_OK;
}

void XmLinalg_QueryInit(XmLinalgQuery* q)
{
    if (q == nullptr) {
        return;
    }
    q->structSize = static_cast<uint32_t>(sizeof(XmLinalgQuery));
    q->workspaceWords = 0;
    q->factorRows = 0;
    q->factorCols = 0;
    q->permLength = 0;
    q->secondRows = 0;
    q->secondCols = 0;
    q->scalarCount = 0;
}
