/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Case.h
 *  模块:   tests/Framework（自研轻量测试框架，零第三方依赖）
 *  职责:   用例台账与断言助手变体——计数、失败诊断格式、收尾返回码
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **计数器只有一份**：台账继承 Tracker，不再另设 g_failed/g_asserts 之类的
 *      镜像全局。镜像的本质是"快照"——每次断言都会用台账覆写镜像，于是"绕过
 *      台账直接改镜像量"的助手其增量会被下一次断言整段抹掉，表现为"上报数
 *      少于实际执行数"。继承式单一计数源让该类失真在结构上不可能发生。
 *
 *      **变体助手只做一件事：把参数编进失败文本**。数学库的失败往往发生在
 *      "第几个参数点"上，若失败行只印 "FAIL: near"，排查者还得回头读代码才知道
 *      是哪一处；变体把 t 值拼进文本，失败行即可直接定位。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h
 *  导出:   xmt::Case
 *  不变量: ① 任一断言入口对 asserts 恰 +1、失败时对 failed 恰 +1；
 *          ② failed > 0 ⇒ Report() 返回 1（门禁判定依据）
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/
#ifndef XMATH_TESTS_FRAMEWORK_CASE_H
#define XMATH_TESTS_FRAMEWORK_CASE_H

#include <cstddef>
#include <cstdio>

#include "Assert.h"

namespace xmt {

/// 用例台账：断言计数 + 参数化变体助手 + 收尾返回码
struct Case : Tracker {
    /// 解除隐藏：派生类声明 Check 重载会遮蔽基类的 Check
    using Tracker::Check;

    /// 清零台账（用例重入保护）
    void Reset()
    {
        failed = 0;
        asserts = 0;
    }

    /// 收尾：打印 asserts=/failed= 并返回 0（全绿）/ 1（有失败）
    /// @param tag 套件名前缀；空串时输出不带前缀
    int Report(const char* tag = "") const
    {
        if ((tag != nullptr) && (tag[0] != '\0')) {
            std::printf("%s: asserts=%d failed=%d\n", tag, asserts, failed);
        } else {
            std::printf("asserts=%d failed=%d\n", asserts, failed);
        }
        return (failed == 0) ? 0 : 1;
    }

    /// 参数化标签文本（各变体共用，避免多份同款 snprintf）
    static void TagMsg(char* buf, size_t cap, const char* tag, double t)
    {
        std::snprintf(buf, cap, "%s (t=%.6g)", (tag != nullptr) ? tag : "", t);
    }

    /// 环内绝对容差断言：把参数值编进失败文本
    void NearT(const char* tag, double t, double a, double b, double tol, const char* tolSrc)
    {
        char msg[160];
        TagMsg(msg, sizeof msg, tag, t);
        Near(msg, a, b, tol, tolSrc);
    }

    /// 环内相对容差断言：把参数值编进失败文本
    void RelT(const char* tag, double t, double a, double b, double relTol, const char* tolSrc)
    {
        char msg[160];
        TagMsg(msg, sizeof msg, tag, t);
        Rel(msg, a, b, relTol, tolSrc);
    }

    /// 环内状态码断言：把参数值编进失败文本
    void StatusT(const char* tag, double t, XmStatus got, XmStatus expect)
    {
        char msg[160];
        TagMsg(msg, sizeof msg, tag, t);
        Status(got, expect, msg);
    }

    /// 环内 ULP 断言：把参数值编进失败文本
    void UlpT(const char* tag, double t, double a, double b, double ulps)
    {
        char msg[160];
        TagMsg(msg, sizeof msg, tag, t);
        Ulp(msg, a, b, ulps);
    }
};

} /* namespace xmt */

#endif /* XMATH_TESTS_FRAMEWORK_CASE_H */
