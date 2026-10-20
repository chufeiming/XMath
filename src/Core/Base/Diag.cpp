/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Diag.cpp
 *  模块:   core（L0 底座） / diag（诊断与断言）
 *  职责:   诊断处理器注册、校验等级、最近上报快照与统一断言上报点
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **唯一的可变状态收口在本文件**：处理器注册表（进程级）与最近上报快照
 *      （线程级）是诊断系统不可回避的状态，故全部用**函数内 static**承载——既
 *      避开"文件作用域静态可变全局"（XK lint L014 的判红口径），又让状态归属
 *      一目了然（谁拥有它、它的生命周期多长）。
 *
 *      **上报路径不得再失败**：即使没有任何处理器，报告动作也只写线程内快照，
 *      不打印、不分配、不返回错误——诊断路径上抛错会把原始故障变成二次故障。
 *------------------------------------------------------------------------------
 *  依赖:   core/diag
 *  导出:   XmDiag_SetHandler、XmDiag_SetCheckLevel、XmDiag_AskCheckLevel、
 *          XmDiag_AskLast、XmDiag_ClearLast、XmDiag_Report
 *  不变量: 最近快照仅在触发线程内有效；未注册处理器时上报无其它副作用
 *  线程:   ctx-confined（处理器回调由宿主保证线程安全）；快照为 thread-local
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/

#include "XMath/Core/Diag.h"

namespace {

/// 诊断进程级状态（处理器 + 上下文 + 校验等级）
struct DiagState {
    XmDiagHandler handler;  ///< 已注册的诊断处理器（nullptr = 不处理）
    void* user;             ///< 处理器上下文
    XmCheckLevel level;     ///< 自检强度档位
};

/// 进程级诊断状态（函数内 static：避开文件作用域可变全局）
DiagState& State()
{
    static DiagState state = {nullptr, nullptr, XM_CHECK_FULL};
    return state;
}

/// 本线程最近一次上报的快照
XmDiagRecord& LastRecord()
{
    static thread_local XmDiagRecord rec = {};
    return rec;
}

/// 本线程是否存在未清除的上报
bool& HasLast()
{
    static thread_local bool has = false;
    return has;
}

} /* namespace */

XmDiagHandler XmDiag_SetHandler(XmDiagHandler fn, void* user)
{
    DiagState& state = State();
    XmDiagHandler old = state.handler;
    state.handler = fn;
    state.user = (fn != nullptr) ? user : nullptr;
    return old;
}

void XmDiag_SetCheckLevel(XmCheckLevel level)
{
    DiagState& state = State();
    /* 越界值按最强档处理：宁可多查，不可静默降档 */
    state.level = (level > XM_CHECK_FULL) ? XM_CHECK_FULL : level;
}

XmCheckLevel XmDiag_AskCheckLevel(void)
{
    return State().level;
}

bool XmDiag_AskLast(XmDiagRecord* out)
{
    if (out == nullptr) {
        return false;
    }
    if (!HasLast()) {
        return false;
    }
    *out = LastRecord();
    return true;
}

void XmDiag_ClearLast(void)
{
    HasLast() = false;
}

void XmDiag_Report(XmStatus st, const char* file, int32_t line, const char* msg)
{
    XmDiagRecord& rec = LastRecord();
    rec.st = st;
    rec.sev = XmStatus_Severity(st);
    rec.file = file;
    rec.line = line;
    rec.msg = msg;
    HasLast() = true;

    DiagState& state = State();
    if (state.handler != nullptr) {
        state.handler(&rec, state.user);
    }
}
