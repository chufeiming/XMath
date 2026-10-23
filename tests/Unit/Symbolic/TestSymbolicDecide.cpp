/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestSymbolicDecide.cpp
 *  模块:   tests/Unit/Symbolic（L2 符号代数套件） / decide
 *  职责:   可判定号通道（后端缺席路径）与能力/后端探测的断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 缺席即拒绝，不冒充**：后端未编入时，可判定号通道恒返回
 *      `XM_UNSUPPORTED` 且**恒不写**出参 ⇒ 调用方拿到的是"不知道"，而不是
 *      「大概相等」或 `XM_CERT_UNVERIFIED`（06 篇 §6 锚点 13、锚点 14 的精神）。
 *
 *      **R2 三态必须可区分**：能力缺失（XM_UNSUPPORTED）、入参不合法
 *      （XM_BAD_PARAM）、求值失败（XM_DOMAIN）三者**不得互相冒充**
 *      （06 篇 §5 ③）—— 本套件把三者放在同一处对比断言。
 *
 *      **R3 探测恒成功**：后端缺席时 `available == 0` 而**不是**错误码
 *      （"这个构型里有没有它"是可回答的问题）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Symbolic/Symbolic.h、XMath/Arith/Rational.h
 *  导出:   XmTest_SymbolicDecide_Run
 *  不变量: ① 恒定拒绝入口不写任何出参；② 失败路径的出参逐字节保持哨兵值
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— 判定通道套件）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Arith/Rational.h"
#include "XMath/Core/Status.h"
#include "XMath/Symbolic/Symbolic.h"

#include <cstdint>
#include <cstring>
#include <string>

namespace {

/// 出参的哨兵字节模式
const unsigned char kSentinelByte = 0xA5u;

/// 把一块内存逐字节填成哨兵模式
void FillSentinel(void* dst, size_t bytes)
{
    std::memset(dst, static_cast<int>(kSentinelByte), bytes);
}

/// 两块内存是否逐字节相同
bool SameBytes(const void* a, const void* b, size_t bytes)
{
    return std::memcmp(a, b, bytes) == 0;
}

/// 造一个有理数句柄（调用方负责释放）
XmRational MakeRat(int64_t num, int64_t den)
{
    XmRational r = nullptr;
    if (!XM_SUCCEEDED(XmRational_FromInts(num, den, &r))) {
        return nullptr;
    }
    return r;
}

/// 导入一段 XSX 文本（失败返回空句柄）
XmSymExpr ImportText(const char* text)
{
    XmSymExpr e = nullptr;
    if (!XM_SUCCEEDED(XmSym_ImportXsx(text, std::strlen(text), &e))) {
        return nullptr;
    }
    return e;
}

/// 可判定号通道：后端缺席 ⇒ 恒定拒绝且恒不写出参
void RunExactEqualityReject(xmt::Case& c)
{
    XmRational third = MakeRat(1, 3);
    XmSymExpr konst = nullptr;
    c.Status(XmSym_Const(third, &konst), XM_OK, "判定通道：造常量表达式成功");

    int32_t isEqual = -1;
    XmCert  cert    = XM_CERT_EXACT;

    /* ① 有效入参 */
    isEqual = -1;
    cert    = XM_CERT_EXACT;
    unsigned char snapshot[sizeof(int32_t) + sizeof(XmCert)];
    std::memcpy(snapshot, &isEqual, sizeof(int32_t));
    std::memcpy(snapshot + sizeof(int32_t), &cert, sizeof(XmCert));
    c.Status(XmSym_ExactEquality(konst, nullptr, 0, third, &isEqual, &cert), XM_UNSUPPORTED,
             "判定通道：有效入参恒返回不支持（后端缺席）");
    {
        unsigned char after[sizeof(int32_t) + sizeof(XmCert)];
        std::memcpy(after, &isEqual, sizeof(int32_t));
        std::memcpy(after + sizeof(int32_t), &cert, sizeof(XmCert));
        c.Check(SameBytes(snapshot, after, sizeof snapshot), "判定通道：两个出参逐字节未被改动");
    }
    c.Check(cert != XM_CERT_UNVERIFIED, "判定通道：不冒充「未验证」的可判定性");

    /* ② 空表达式 */
    isEqual = 0;
    cert    = XM_CERT_EXACT;
    c.Status(XmSym_ExactEquality(nullptr, nullptr, 0, third, &isEqual, &cert), XM_UNSUPPORTED,
             "判定通道：空表达式恒返回不支持（不读入参）");
    c.Check(isEqual == 0, "判定通道：空表达式时判定出参未被改写");
    c.Check(cert == XM_CERT_EXACT, "判定通道：空表达式时可判定性出参未被改写");

    /* ③ 空出参 */
    c.Status(XmSym_ExactEquality(konst, nullptr, 0, third, nullptr, nullptr), XM_UNSUPPORTED,
             "判定通道：空出参恒返回不支持");
    c.Status(XmSym_ExactEquality(nullptr, nullptr, 0, nullptr, nullptr, nullptr), XM_UNSUPPORTED,
             "判定通道：全空入参恒返回不支持");

    XmRational_Release(third);
    XmSym_Release(konst);
}

/// 白名单外节点 ⇒ 不支持（不降级、不冒充）
void RunWhitelist(xmt::Case& c)
{
    XmRational third = MakeRat(1, 3);
    XmSymExpr konst = nullptr;
    XmSym_Const(third, &konst);

    /* 命名函数节点 */
    XmSymExpr args[1] = {konst};
    XmSymExpr fn = nullptr;
    c.Status(XmSym_Func(XM_SYM_FUNC_SIN, args, 1, &fn), XM_OK, "白名单：命名函数节点构造成功");
    {
        int32_t isEqual = -1;
        XmCert  cert    = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_ExactEquality(fn, nullptr, 0, third, &isEqual, &cert), XM_UNSUPPORTED,
                 "白名单：命名函数节点在判定通道判不支持");
        c.Check(isEqual == -1, "白名单：命名函数节点时判定出参未被改写");
        c.Check(cert == XM_CERT_INCONCLUSIVE, "白名单：命名函数节点时可判定性出参未被改写");
    }
    {
        XmRational value = nullptr;
        XmCert     cert  = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_EvaluateRational(fn, nullptr, 0, &value, &cert), XM_UNSUPPORTED,
                 "白名单：命名函数节点在精确求值判不支持");
        c.Check(value == nullptr, "白名单：命名函数节点时结果出参未被改写");
    }
    XmSym_Release(fn);

    /* 通用调用节点（公共面无构造入口 ⇒ 经交换格式构造） */
    XmSymExpr call = ImportText("(xsx 1 (call myfn (var x)))");
    c.Check(call != nullptr, "白名单：通用调用节点经交换格式构造成功");
    if (call != nullptr) {
        int32_t isEqual = -1;
        XmCert  cert    = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_ExactEquality(call, nullptr, 0, third, &isEqual, &cert), XM_UNSUPPORTED,
                 "白名单：通用调用节点在判定通道判不支持");
        c.Check(isEqual == -1, "白名单：通用调用节点时判定出参未被改写");
        XmRational value = nullptr;
        XmCert     c2    = XM_CERT_INCONCLUSIVE;
        c.Status(XmSym_EvaluateRational(call, nullptr, 0, &value, &c2), XM_UNSUPPORTED,
                 "白名单：通用调用节点在精确求值判不支持");
        c.Check(value == nullptr, "白名单：通用调用节点时结果出参未被改写");
        XmSym_Release(call);
    }

    XmRational_Release(third);
    XmSym_Release(konst);
}

/// 后端探测：缺席是"可回答的事实"，不是错误
void RunBridgeQuery(xmt::Case& c)
{
    const int32_t backends[3] = {XM_SYM_BACKEND_SYMENGINE, XM_SYM_BACKEND_FLINT,
                                  XM_SYM_BACKEND_SYMPY};
    for (size_t i = 0; i < 3u; ++i) {
        XmSymBridgeInfo info{};
        FillSentinel(&info, sizeof info);
        info.structSize = sizeof(XmSymBridgeInfo);
        c.Status(XmSym_BridgeQuery(backends[i], &info), XM_OK, "后端探测：返回成功（探测不是调用）");
        c.Check(info.available == 0, "后端探测：本机构型该后端未编入（available = 0）");
        c.Check(info.backendId == backends[i], "后端探测：回填的后端标识相等");
    }
    /* 越界的后端号 */
    {
        XmSymBridgeInfo info{};
        FillSentinel(&info, sizeof info);
        info.structSize = sizeof(XmSymBridgeInfo);
        c.Status(XmSym_BridgeQuery(999, &info), XM_BAD_PARAM, "后端探测：后端号越界判坏参数");
        c.Status(XmSym_BridgeQuery(-1, &info), XM_BAD_PARAM, "后端探测：后端号为负判坏参数");
    }
    /* 结构尺寸不匹配 */
    {
        XmSymBridgeInfo info{};
        FillSentinel(&info, sizeof info);
        info.structSize = sizeof(XmSymBridgeInfo) - 1u;
        c.Status(XmSym_BridgeQuery(XM_SYM_BACKEND_FLINT, &info), XM_BAD_PARAM,
                 "后端探测：结构尺寸不匹配判坏参数");
        info.structSize = sizeof(XmSymBridgeInfo) + 1u;
        c.Status(XmSym_BridgeQuery(XM_SYM_BACKEND_FLINT, &info), XM_BAD_PARAM,
                 "后端探测：结构尺寸偏大判坏参数");
    }
    /* 空出参 */
    c.Status(XmSym_BridgeQuery(XM_SYM_BACKEND_FLINT, nullptr), XM_BAD_PARAM,
             "后端探测：出参为空判坏参数");
    /* 失败路径不写出参（**逐字节**比对：任何字段被写都会被抓出） */
    {
        XmSymBridgeInfo info{};
        FillSentinel(&info, sizeof info);
        info.structSize = sizeof(XmSymBridgeInfo);
        const XmSymBridgeInfo snapshot = info;
        c.Status(XmSym_BridgeQuery(999, &info), XM_BAD_PARAM, "后端探测：越界时仍判坏参数");
        c.Check(SameBytes(&snapshot, &info, sizeof info),
                "后端探测：失败时出参保持哨兵值不变（逐字节）");
    }
}

/// 三态可区分：能力缺失 / 入参不合法 / 求值失败
void RunThreeStates(xmt::Case& c)
{
    /* ① 能力缺失 ⇒ XM_UNSUPPORTED */
    XmRational third = MakeRat(1, 3);
    XmSymExpr konst = nullptr;
    XmSym_Const(third, &konst);
    int32_t isEqual = -1;
    XmCert  cert    = XM_CERT_EXACT;
    const XmStatus stMissing = XmSym_ExactEquality(konst, nullptr, 0, third, &isEqual, &cert);
    c.Status(stMissing, XM_UNSUPPORTED, "三态：能力缺失判不支持");

    /* ② 入参不合法 ⇒ XM_BAD_PARAM */
    XmSymExpr var = nullptr;
    XmSym_Var("x", &var);
    XmRational value = nullptr;
    XmCert     c2    = XM_CERT_INCONCLUSIVE;
    const XmStatus stBad = XmSym_EvaluateRational(var, nullptr, 0, &value, &c2);
    c.Status(stBad, XM_BAD_PARAM, "三态：入参不合法判坏参数");

    /* ③ 求值失败 ⇒ XM_DOMAIN */
    XmRational negOne = MakeRat(-1, 1);
    XmRational zero   = MakeRat(0, 1);
    XmSymExpr cZero   = nullptr;
    XmSym_Const(zero, &cZero);
    XmSymExpr pw      = nullptr;
    c.Status(XmSym_Pow(cZero, negOne, &pw), XM_OK, "三态：造 0^-1 表达式成功");
    XmRational value2 = nullptr;
    XmCert     c3     = XM_CERT_INCONCLUSIVE;
    const XmStatus stDomain = XmSym_EvaluateRational(pw, nullptr, 0, &value2, &c3);
    c.Status(stDomain, XM_DOMAIN, "三态：求值失败判值域外");

    /* 三者互不混淆 */
    c.Check(stMissing != stBad, "三态：能力缺失与入参不合法是不同的码");
    c.Check(stBad != stDomain, "三态：入参不合法与求值失败是不同的码");
    c.Check(stMissing != stDomain, "三态：能力缺失与求值失败是不同的码");
    c.Check(stMissing == XM_UNSUPPORTED, "三态：能力缺失用的是不支持码");
    c.Check(stBad == XM_BAD_PARAM, "三态：入参不合法用的是坏参数码");
    c.Check(stDomain == XM_DOMAIN, "三态：求值失败用的是值域外码");

    XmSym_Release(pw);
    XmSym_Release(cZero);
    XmSym_Release(var);
    XmSym_Release(konst);
    XmRational_Release(third);
    XmRational_Release(negOne);
    XmRational_Release(zero);
}

/// 能力表与判定通道的一致性：通道缺席 ⇒ 能力表的处置也是"不支持"
void RunCapabilityConsistency(xmt::Case& c)
{
    XmSymCapability cap{};
    FillSentinel(&cap, sizeof cap);
    cap.structSize = sizeof(XmSymCapability);
    cap.capId      = XM_SYM_CAP_EXACT_EQUALITY;
    c.Status(XmSym_Capability(XM_SYM_CAP_EXACT_EQUALITY, &cap), XM_OK, "一致性：查询判定通道的能力");
    c.Check(cap.internalProvider == 1, "一致性：判定通道的**静态**内置提供者属性为 1");
    c.Check(cap.action == XM_SYM_ACTION_UNSUPPORTED, "一致性：后端缺席时处置为不支持");
    c.Check(cap.action != XM_SYM_ACTION_INTERNAL, "一致性：后端缺席时不得宣称「内部可用」");
}

} /* namespace */

/* 入口符号带 C 链接：R7 预登记槽位在 tests/Unit/Main.cpp 里以 `extern "C"` 声明
 * ⇒ 定义侧必须同款，否则链接期找不到符号（2026-10-23 实测：
 * `undefined reference to XmTest_SymbolicDecide_Run`）。 */
extern "C" int XmTest_SymbolicDecide_Run(void)
{
    xmt::Case c;
    RunExactEqualityReject(c);
    RunWhitelist(c);
    RunBridgeQuery(c);
    RunThreeStates(c);
    RunCapabilityConsistency(c);
    return c.Report("SymbolicDecide");
}
