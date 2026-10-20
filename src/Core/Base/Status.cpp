/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Status.cpp
 *  模块:   core（L0 底座） / status（错误码）
 *  职责:   错误码段/序号/严重级查询与文本化
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      文本表与严重级表分离：未知码默认 XM_SEV_SERIOUS 而不是 none，
 *      这样"忘记登记新码"表现为可诊断的严重错误，而非被静默忽略。
 *
 *      严重级按盒式头 R3 的口径分档：MILD = 可忽略的降级或调用方可自行补救；
 *      SERIOUS = 真实失败但库状态完好；FATAL = 库状态不可信（当前仅 OOM）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status
 *  导出:   XmStatus_Segment、XmStatus_Number、XmStatus_Severity、XmStatus_Text
 *  不变量: 未知码文本恒为 "XM_UNKNOWN"，永不返回 NULL；
 *          未知码严重级恒为 XM_SEV_SERIOUS
 *  线程:   immutable
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/

#include "XMath/Core/Status.h"

#include <stdint.h>

int32_t XmStatus_Segment(XmStatus st)
{
    return static_cast<int32_t>((static_cast<uint32_t>(st) >> 16) & 0xFFFFu);
}

int32_t XmStatus_Number(XmStatus st)
{
    return static_cast<int32_t>(static_cast<uint32_t>(st) & 0xFFFFu);
}

// ── 严重级查表 ─────────────────────────────────────────────────────────────
// 未登记错误码一律按 SERIOUS 处理：让"忘记登记新码"表现为可诊断的严重错误，
// 而不是被静默忽略（错误码表随 12 层增长，漏登记是常见人为失误）
XmSeverity XmStatus_Severity(XmStatus st)
{
    if (st == XM_OK) {
        return XM_SEV_NONE;
    }
    switch (st) {
    /* MILD：可忽略的降级或调用方可自行补救——不邀请调用方把它当真实失败 */
    case XM_NOT_IMPLEMENTED:
    case XM_UNSUPPORTED:
    case XM_OVERFLOW:
        return XM_SEV_MILD;
    /* FATAL：库状态不可信（当前仅内存耗尽），调用方须重新初始化 */
    case XM_OOM:
        return XM_SEV_FATAL;
    /* SERIOUS：真实失败但库状态完好，调用方可回滚或重试 */
    case XM_BAD_PARAM:
    case XM_DOMAIN:
    case XM_CONVERGENCE:
    case XM_PRECISION:
    case XM_NUMERIC:
    case XM_INVALID_STATE:
        return XM_SEV_SERIOUS;
    default:
        return XM_SEV_SERIOUS; /* 未登记一律按严重处理 */
    }
}

// ── 文本查表（仅供日志/诊断，不作为控制流依据） ───────────────────────────
const char* XmStatus_Text(XmStatus st)
{
    switch (st) {
    case XM_OK:              return "XM_OK";
    case XM_BAD_PARAM:       return "XM_BAD_PARAM";
    case XM_OOM:             return "XM_OOM";
    case XM_NOT_IMPLEMENTED: return "XM_NOT_IMPLEMENTED";
    case XM_OVERFLOW:        return "XM_OVERFLOW";
    case XM_DOMAIN:          return "XM_DOMAIN";
    case XM_CONVERGENCE:     return "XM_CONVERGENCE";
    case XM_PRECISION:       return "XM_PRECISION";
    case XM_NUMERIC:         return "XM_NUMERIC";
    case XM_UNSUPPORTED:     return "XM_UNSUPPORTED";
    case XM_INVALID_STATE:   return "XM_INVALID_STATE";
    default:                 return "XM_UNKNOWN";
    }
}
