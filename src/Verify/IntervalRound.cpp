/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   IntervalRound.cpp
 *  模块:   verify（横切-V 可验证计算） / interval（区间算术）
 *  职责:   有向舍入原语（向下 / 向上）的公共入口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **有向舍入的方向是本层对外可观测的契约**（16 篇 §4.5 第 2 条与 §6 锚点
 *      5）：调用方可以拿到"不大于 x 的最大 f64"与"不小于 x 的最小 f64"⇒ 舍入
 *      方向写反了会被立刻发现，而不是悄悄产出不含真值的区间。
 *
 *      **默认路径不用 `fesetround`**：全局舍入模式是**进程级状态** ⇒ 在多线程
 *      库里切换它是数据竞争（16 篇 §4.5 第 2 条）⇒ 本文件走 `nextafter` 的安全
 *      界（各挪一个 ULP）⇒ 宽度 <= 2 ULP、可并发、可逐位复现（16 篇 §4.10）。
 *
 *      **NaN 判坏参数、±Inf 原样返回**（03 篇 §5.1）：±Inf 的舍入结果就是它本身，
 *      不是坏数据；而 NaN 是"调用方的数据坏了"⇒ XM_BAD_PARAM。
 *------------------------------------------------------------------------------
 *  依赖:   verify/interval（公共契约面）、verify/internal/verifycommon（层内内核）
 *  导出:   XmVerify_RoundDown、XmVerify_RoundUp
 *  不变量: ① 成功路径 out <= x <= up（两个方向恒成立）；
 *          ② 失败路径不写 out / err 的任何字段；
 *          ③ 结果与进程的舍入模式无关
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *============================================================================*/
#include "XMath/Verify/Interval.h"

#include "Verify/Internal/XmI_VerifyCommon.h"

namespace {

using xm::verify::RoundDown;
using xm::verify::RoundUp;

}  // namespace

extern "C" {

XmStatus XmVerify_RoundDown(double x, double* out, XmErrBound* err)
{
    if ((out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;  // NaN 入参是坏参数（03 篇 §5.1）
    }
    *out = RoundDown(x);
    err->abs = 0.0;
    err->rel = 0.0;
    return XM_OK;
}

XmStatus XmVerify_RoundUp(double x, double* out, XmErrBound* err)
{
    if ((out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;  // NaN 入参是坏参数（03 篇 §5.1）
    }
    *out = RoundUp(x);
    err->abs = 0.0;
    err->rel = 0.0;
    return XM_OK;
}

}  // extern "C"
