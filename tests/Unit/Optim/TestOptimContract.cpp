/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestOptimContract.cpp
 *  模块:   tests/Unit/Optim（L5 优化） / contract（契约套件）
 *  职责:   L5 优化层的契约断言——版本化结构、失败语义、硬约束（AD 恒不可用 /
 *          残差型量与误差型界分离 / 不含求解器实现）与结构纪律
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本文件原先是预留骨架**：文件名与入口符号由层负责人**预先冻结并登记**
 *      （接口先行，防止并行组员各自改中心登记表造成登记冲突与覆盖静默消失）。
 *      本轮填入本层真实断言，骨架占位提示行已删除。
 *
 *      **三条硬约束在这里被钉成可判定断言**（不是文字承诺）：
 *      ① `XM_GRAD_AUTO` **恒返回 `XM_UNSUPPORTED`**，绝不静默回退到数值微分；
 *      ② 残差型诊断量与误差型界**是两个类型**（结构化 grep 断言），
 *         且 `err` 恒为 `+inf / +inf`（绝不冒充有界）；
 *      ③ 本层**不实现任何求解器**：公共头零后端名命中、`XmOptim_SolverCapability`
 *         恒返回 `XM_UNSUPPORTED`、实现里零求解器内核关键字。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Core/Precision.h、XMath/Core/Status.h、
 *          XMath/Optim/Objective.h、XMath/Optim/Constraint.h、
 *          XMath/Optim/Residual.h、XMath/Optim/Convergence.h、
 *          XMath/Optim/LineSearch.h、XMath/Optim/Solver.h、XMath/Optim/Verify.h、
 *          XMath/Optim/Optim.h
 *  导出:   XmTest_OptimContract_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev3  **补"梯度失败路径不写调用方出参"的断言**（22 篇 §3.1
 *                        通则；26 篇 A-171 的 **P2** / **P3**）：三条失败路径
 *                        （① 解析回调返回**用户自己的失败码**；② 梯度含 NaN ⇒
 *                        XM_NUMERIC；③ 复步长路径第 2 次求值失败 ⇒ 留下**半成品**）
 *                        ⇒ 断言失败后梯度出参**逐字节**保持调用方原值、误差界出参
 *                        亦未被写。
 *      2026-10-22  rev2  填入真实断言（契约 / 硬约束 / 结构纪律），删除骨架占位
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *============================================================================*/
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include "XMath/Optim/Constraint.h"
#include "XMath/Optim/Convergence.h"
#include "XMath/Optim/LineSearch.h"
#include "XMath/Optim/Objective.h"
#include "XMath/Optim/Optim.h"
#include "XMath/Optim/Residual.h"
#include "XMath/Optim/Solver.h"
#include "XMath/Optim/Verify.h"

#ifndef XM_TEST_SOURCE_ROOT
#error "XM_TEST_SOURCE_ROOT 未定义：结构纪律断言需要源码根目录（由 tests/CMakeLists.txt 注入）"
#endif

extern "C" int XmTest_OptimContract_Run(void);

namespace {

namespace fs = std::filesystem;

/// 越界枚举值的构造手法（memcpy 绕过 -Wconversion 的转换检查）依赖枚举宽度为 4 字节
static_assert(sizeof(XmConstraintKind) == sizeof(int32_t),
              "越界枚举值的构造手法要求 XmConstraintKind 的宽度为 4 字节");

/// 失败路径的"哨兵"值：用来断言"失败时出参不被写入"
constexpr double kSentinel = -12345.0;

/// 读文件全文（失败返回 false）
bool ReadFile(const fs::path& path, std::string& out)
{
    std::ifstream f(path, std::ios::binary);
    if (!f) {
        return false;
    }
    out.assign(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
    return true;
}

/// 全部转小写
std::string Lower(const std::string& s)
{
    std::string r = s;
    std::transform(r.begin(), r.end(), r.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    return r;
}

/// 统计某个子串在文本中的出现次数（大小写不敏感）
std::size_t CountHits(const std::string& text, const std::string& needle)
{
    const std::string hay = Lower(text);
    const std::string pat = Lower(needle);
    std::size_t hits = 0;
    std::size_t pos = hay.find(pat);
    while (pos != std::string::npos) {
        ++hits;
        pos = hay.find(pat, pos + pat.size());
    }
    return hits;
}

/// 取出 `typedef struct <name> {` ... `}` 之间的正文
/// @note 用**花括号配对**定位闭合，而不是找 `};` —— 公共头的写法是
///       `} XmOptimResidual;`（结构体名在括号与分号之间）⇒ 找 `};` 永远找不到。
std::string StructBody(const std::string& text, const std::string& name)
{
    const std::string anchor = "typedef struct " + name;
    const std::size_t start = text.find(anchor);
    if (start == std::string::npos) {
        return std::string();
    }
    const std::size_t bodyStart = text.find('{', start);
    if (bodyStart == std::string::npos) {
        return std::string();
    }
    int depth = 0;
    for (std::size_t i = bodyStart; i < text.size(); ++i) {
        if (text[i] == '{') {
            ++depth;
        } else if (text[i] == '}') {
            --depth;
            if (depth == 0) {
                return text.substr(bodyStart, i - bodyStart);
            }
        }
    }
    return std::string();
}

/// 去掉注释，只留代码文本
/// @note "公共头零后端名"这条断言针对的是**代码**：说明段里"IPOPT / OSQP 一律不
///       编进本仓"这句话恰恰是**排除声明**，把它算成"命中"就是把承诺读成违约。
std::string StripComments(const std::string& text)
{
    std::string out;
    out.reserve(text.size());
    bool inBlock = false;
    bool inLine = false;
    bool inStr = false;
    for (std::size_t i = 0; i < text.size(); ++i) {
        const char ch = text[i];
        const char nx = (i + 1 < text.size()) ? text[i + 1] : '\0';
        if (inLine) {
            if (ch == '\n') {
                inLine = false;
                out.push_back(ch);
            }
            continue;
        }
        if (inBlock) {
            if ((ch == '*') && (nx == '/')) {
                inBlock = false;
                ++i;
            }
            continue;
        }
        if (inStr) {
            out.push_back(ch);
            if (ch == '\\') {
                if (i + 1 < text.size()) {
                    out.push_back(text[i + 1]);
                    ++i;
                }
                continue;
            }
            if (ch == '"') {
                inStr = false;
            }
            continue;
        }
        if ((ch == '/') && (nx == '*')) {
            inBlock = true;
            ++i;
            continue;
        }
        if ((ch == '/') && (nx == '/')) {
            inLine = true;
            ++i;
            continue;
        }
        if (ch == '"') {
            inStr = true;
            out.push_back(ch);
            continue;
        }
        out.push_back(ch);
    }
    return out;
}

/// 二次目标 f(x) = Σ (0.5·q·x_i² + b·x_i) 的上下文
struct QuadCtx {
    double q = 2.0;
    double b = -3.0;
    int64_t evals = 0;
    bool failWithDomain = false;
    int gradMode = 0;  ///< 0 = 正常；1 = 写完返回 XM_DOMAIN；2 = 写完写入 NaN
};

/// 复数求值回调的上下文（记录被调了几次 ⇒ 用来在第 2 次调用时失败）
struct EvalCCtx {
    int64_t calls = 0;
};

XmStatus QuadEval(const double* x, int64_t n, double* f, void* userData)
{
    QuadCtx* c = static_cast<QuadCtx*>(userData);
    if (c->failWithDomain) {
        return XM_DOMAIN;
    }
    double s = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        s += 0.5 * c->q * x[i] * x[i] + c->b * x[i];
    }
    *f = s;
    ++c->evals;
    return XM_OK;
}

XmStatus QuadEvalC(const double* xr, const double* xi, int64_t n, double* fr, double* fi, void* userData)
{
    QuadCtx* c = static_cast<QuadCtx*>(userData);
    double re = 0.0;
    double im = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        re += 0.5 * c->q * (xr[i] * xr[i] - xi[i] * xi[i]) + c->b * xr[i];
        im += c->q * xr[i] * xi[i] + c->b * xi[i];
    }
    *fr = re;
    *fi = im;
    ++c->evals;
    return XM_OK;
}

XmStatus QuadGrad(const double* x, int64_t n, double* g, void* userData)
{
    QuadCtx* c = static_cast<QuadCtx*>(userData);
    for (int64_t i = 0; i < n; ++i) {
        g[i] = c->q * x[i] + c->b;
    }
    ++c->evals;
    if (c->gradMode == 1) {
        /* 回调**自己**返回失败码 ⇒ 本层原样传播（01 篇 §6 禁吞错）；
         *   注意：回调在返回前**已经写满了 g** ⇒ 若本层把 g 直接交给回调写，
         *   失败路径上调用方读到的是**半成品**（22 篇 §3.1 通则）。 */
        return XM_DOMAIN;
    }
    if (c->gradMode == 2) {
        /* 回调返回成功，但梯度含 NaN ⇒ 本层判 XM_NUMERIC（03 篇 §5.1）：
         *   NaN 是**数值失效**的标记，**不是**诊断 ⇒ 通则**不豁免**（22 篇 §3.1 禁则）。 */
        g[0] = std::nan("");
    }
    return XM_OK;
}

/// 复数求值回调：第 2 次调用失败 ⇒ 复步长已写下第 0 个梯度分量（**半成品**形态）
XmStatus QuadEvalCFailSecond(const double* xr, const double* xi, int64_t n, double* fr, double* fi,
                              void* userData)
{
    EvalCCtx* c = static_cast<EvalCCtx*>(userData);
    ++c->calls;
    if (c->calls == 2) {
        return XM_DOMAIN;
    }
    double re = 0.0;
    double im = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        re += 0.5 * 2.0 * (xr[i] * xr[i] - xi[i] * xi[i]) - 3.0 * xr[i];
        im += 2.0 * xr[i] * xi[i];
    }
    *fr = re;
    *fi = im;
    return XM_OK;
}

/// 梯度出参逐字节未被改写（哨兵比较）
/// @note 逐字节比较 ⇒ **无容差**：双精度是**位精确**比较（非"近似相等"）
bool GradUntouched(const double* g, int64_t n)
{
    for (int64_t i = 0; i < n; ++i) {
        if (std::memcmp(&g[i], &kSentinel, sizeof(double)) != 0) {
            return false;
        }
    }
    return true;
}

/// 目标 f(x) = Σ |x_i|（不可解析）：复延拓取模 ⇒ 虚部恒 0 ⇒ 复步长给出 0
XmStatus AbsEval(const double* x, int64_t n, double* f, void* userData)
{
    QuadCtx* c = static_cast<QuadCtx*>(userData);
    double s = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        s += std::fabs(x[i]);
    }
    *f = s;
    ++c->evals;
    return XM_OK;
}

XmStatus AbsEvalC(const double* xr, const double* xi, int64_t n, double* fr, double* fi, void* userData)
{
    QuadCtx* c = static_cast<QuadCtx*>(userData);
    double re = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        re += std::sqrt(xr[i] * xr[i] + xi[i] * xi[i]);
    }
    *fr = re;
    *fi = 0.0;
    ++c->evals;
    return XM_OK;
}

/// 填一个合法的、无约束的二次问题
void FillQuadProblem(XmOptimProblem* p, void* ctx, int64_t n)
{
    std::memset(p, 0, sizeof(*p));
    p->structSize = sizeof(XmOptimProblem);
    p->n = n;
    p->objective.structSize = sizeof(XmOptimObjective);
    p->objective.n = n;
    p->objective.evaluate = QuadEval;
    p->objective.evaluateC = QuadEvalC;
    p->objective.gradient = QuadGrad;
    p->objective.userData = ctx;
    p->objective.gradSource = XM_GRAD_ANALYTIC;
    p->constraintKind = XM_CONSTR_NONE;
    p->m = 0;
}

} /* namespace */

extern "C" int XmTest_OptimContract_Run(void)
{
    xmt::Case c;

    // ── 版本化结构与失败语义 ────────────────────────────────────────────────
    QuadCtx ctx;
    XmOptimProblem prob = {};
    FillQuadProblem(&prob, &ctx, 2);

    c.Status(XmOptim_ValidateProblem(nullptr), XM_BAD_PARAM, "契约：空指针判坏参数");
    c.Status(XmOptim_ValidateProblem(&prob), XM_OK, "契约：合法问题通过校验");

    XmOptimProblem bad = prob;
    bad.structSize = static_cast<uint32_t>(sizeof(XmOptimProblem) - 1u);
    c.Status(XmOptim_ValidateProblem(&bad), XM_BAD_PARAM, "契约：structSize 过小判坏参数");

    bad = prob;
    bad.reserved[0] = 1u;
    c.Status(XmOptim_ValidateProblem(&bad), XM_BAD_PARAM, "契约：预留区非 0 判坏参数");

    bad = prob;
    bad.objective.reserved[3] = 7u;
    c.Status(XmOptim_ValidateProblem(&bad), XM_BAD_PARAM, "契约：目标的预留区非 0 判坏参数");

    bad = prob;
    bad.objective.n = 3;
    c.Status(XmOptim_ValidateProblem(&bad), XM_BAD_PARAM, "契约：目标维数与问题不符判坏参数");

    bad = prob;
    bad.objective.evaluate = nullptr;
    c.Status(XmOptim_ValidateProblem(&bad), XM_BAD_PARAM, "契约：缺目标回调判坏参数");

    bad = prob;
    bad.constraintKind = XM_CONSTR_LINEAR;
    bad.m = 1;
    bad.A = nullptr;
    c.Status(XmOptim_ValidateProblem(&bad), XM_BAD_PARAM, "契约：线性约束缺 A 判坏参数");

    bad = prob;
    bad.constraintKind = XM_CONSTR_GENERAL;
    bad.m = 1;
    std::memset(&bad.constraint, 0, sizeof(bad.constraint));
    bad.constraint.structSize = sizeof(XmOptimConstraint);
    bad.constraint.m = 1;
    bad.constraint.evaluate = nullptr;
    c.Status(XmOptim_ValidateProblem(&bad), XM_BAD_PARAM, "契约：非线性约束缺回调判坏参数");

    bad = prob;
    /* NOTE: 用 memcpy 造一个越界约束类别 —— 直接写 `static_cast<XmConstraintKind>(99)`
     * 会被 -Wconversion 判红（值超出枚举取值域），而本用例要测的正是
     * "运行期拿到越界类别值时的行为"。 */
    int32_t rawKind = 99;
    std::memcpy(&bad.constraintKind, &rawKind, sizeof bad.constraintKind);
    c.Status(XmOptim_ValidateProblem(&bad), XM_UNSUPPORTED, "契约：非法约束类别判不支持");

    // 失败路径不写出参
    double violation = kSentinel;
    XmErrBound err = {};
    err.abs = kSentinel;
    err.rel = kSentinel;
    const double x0[2] = {0.0, 0.0};
    bad = prob;
    bad.structSize = 1u;
    c.Status(XmOptim_ConstraintViolation(&bad, x0, &violation, &err), XM_BAD_PARAM,
             "契约：非法问题下违反量求值失败");
    c.Check(violation == kSentinel, "契约：失败路径不写违反量出参");
    c.Check(err.abs == kSentinel, "契约：失败路径不写误差界出参");

    // ── 硬约束①：自动微分梯度模式恒不可用 ─────────────────────────────────
    c.Status(XmOptim_GradSourceSupported(XM_GRAD_AUTO, &prob.objective), XM_UNSUPPORTED,
             "硬约束：自动微分梯度恒不支持");
    c.Status(XmOptim_GradSourceSupported(XM_GRAD_AUTO, nullptr), XM_UNSUPPORTED,
             "硬约束：自动微分梯度与目标无关地恒不支持");

    QuadCtx ctx2;
    XmOptimProblem probAuto = {};
    FillQuadProblem(&probAuto, &ctx2, 2);
    probAuto.objective.gradSource = XM_GRAD_AUTO;
    double g[2] = {kSentinel, kSentinel};
    XmErrBound gErr = {};
    c.Status(XmOptim_Gradient(&probAuto.objective, x0, 2, g, &gErr), XM_UNSUPPORTED,
             "硬约束：请求自动微分梯度返回不支持");
    c.Check(g[0] == kSentinel, "硬约束：自动微分被拒时不写梯度出参");
    c.Check(ctx2.evals == 0, "硬约束：自动微分被拒时不做任何求值（不静默回退）");

    c.Status(XmOptim_GradSourceSupported(XM_GRAD_NUMERIC, &prob.objective), XM_OK,
             "契约：数值微分来源可用（有复数回调）");
    XmOptimProblem probNoC = prob;
    probNoC.objective.evaluateC = nullptr;
    c.Status(XmOptim_GradSourceSupported(XM_GRAD_NUMERIC, &probNoC.objective), XM_UNSUPPORTED,
             "契约：数值微分缺复数回调判不支持");
    c.Status(XmOptim_GradSourceSupported(XM_GRAD_ANALYTIC, &probNoC.objective), XM_OK,
             "契约：解析梯度来源可用");
    XmOptimProblem probNoG = prob;
    probNoG.objective.gradient = nullptr;
    c.Status(XmOptim_GradSourceSupported(XM_GRAD_ANALYTIC, &probNoG.objective), XM_BAD_PARAM,
             "契约：解析梯度缺回调判坏参数");

    // ── 梯度：解析 vs 复步长 vs 一致性自检 ─────────────────────────────────
    const double xp[2] = {0.7, -1.3};
    double gAna[2] = {0.0, 0.0};
    XmErrBound anaErr = {};
    c.Status(XmOptim_Gradient(&prob.objective, xp, 2, gAna, &anaErr), XM_OK,
             "契约：解析梯度求值成功");

    XmOptimProblem probNum = prob;
    probNum.objective.gradSource = XM_GRAD_NUMERIC;
    double gCs[2] = {0.0, 0.0};
    XmErrBound csErr = {};
    c.Status(XmOptim_Gradient(&probNum.objective, xp, 2, gCs, &csErr), XM_OK,
             "契约：复步长梯度求值成功");
    c.Near("契约：解析梯度与复步长一致", gAna[0], gCs[0], 1e-12,
           "复步长截断 O(h²)=1e-60 + 舍入 eps=2.2e-16 ⇒ 1e-12 相对余量充足");
    c.Near("契约：解析梯度与复步长一致", gAna[1], gCs[1], 1e-12,
           "复步长截断 O(h²)=1e-60 + 舍入 eps=2.2e-16 ⇒ 1e-12 相对余量充足");

    // 硬约束②：误差界恒为 +inf（绝不冒充有界）
    c.Check(Xm_IsInf(anaErr.abs) && Xm_IsInf(anaErr.rel),
            "硬约束：解析梯度的误差界恒为 +inf（双重未知）");
    c.Check(Xm_IsInf(csErr.abs) && Xm_IsInf(csErr.rel),
            "硬约束：复步长梯度的误差界恒为 +inf（双重未知）");

    // ── 失败路径不写调用方出参（22 篇 §3.1 通则；26 篇 A-171 的 P2 / P3）─────
    // 三条失败路径各自都会在"写调用方的 g"之前或之后留下半成品：
    //   ① 解析回调返回**用户自己的失败码** ⇒ 回调已写满 g（P3：把调用方缓冲
    //      交给下层写）；
    //   ② 解析回调成功但梯度含 NaN ⇒ 本层随后判 XM_NUMERIC（写 g 在前、判失败
    //      在后 ⇒ 典型的 P4「先写一个再检查另一个」）；
    //   ③ 复步长路径第 2 次求值失败 ⇒ 第 0 个梯度分量已写（第 1 个未写 ⇒ 半成品）。
    // ⇒ 三者都要求：失败后调用方的 g **逐字节**保持原值。
    {
        QuadCtx ctxFail;
        XmOptimProblem probFail = prob;
        FillQuadProblem(&probFail, &ctxFail, 2);

        // ① 用户回调返回自己的失败码（XM_DOMAIN 原样传播）
        ctxFail.gradMode = 1;
        double gFail[2] = {kSentinel, kSentinel};
        XmErrBound failErr = {};
        failErr.abs = kSentinel;
        failErr.rel = kSentinel;
        c.Status(XmOptim_Gradient(&probFail.objective, xp, 2, gFail, &failErr), XM_DOMAIN,
                 "契约：解析回调的失败码原样传播");
        c.Check(GradUntouched(gFail, 2),
                "契约：回调失败时梯度出参逐字节未被改写（逐字节比较 ⇒ 无容差：双精度位精确）");
        c.Ulp("契约：回调失败时误差界出参未被写（0 ULP ⇒ 无容差：双精度位精确）",
              failErr.abs, kSentinel, 0.0);
        c.Ulp("契约：回调失败时误差界的相对分量未被写（0 ULP ⇒ 无容差：双精度位精确）",
              failErr.rel, kSentinel, 0.0);

        // ② 梯度含 NaN ⇒ XM_NUMERIC（NaN 是数值失效，不是诊断 ⇒ 通则不豁免）
        ctxFail.gradMode = 2;
        double gNan[2] = {kSentinel, kSentinel};
        XmErrBound nanErr = {};
        nanErr.abs = kSentinel;
        nanErr.rel = kSentinel;
        c.Status(XmOptim_Gradient(&probFail.objective, xp, 2, gNan, &nanErr), XM_NUMERIC,
                 "契约：梯度含 NaN 判数值失效");
        c.Check(GradUntouched(gNan, 2),
                "契约：数值失效时梯度出参逐字节未被改写（逐字节比较 ⇒ 无容差：双精度位精确）");
        c.Ulp("契约：数值失效时误差界出参未被写（0 ULP ⇒ 无容差：双精度位精确）",
              nanErr.abs, kSentinel, 0.0);

        // ③ 复步长路径中途失败（第 0 个分量已算、第 1 个未算 ⇒ 半成品形态）
        EvalCCtx ectx;
        XmOptimProblem probCsFail = prob;
        FillQuadProblem(&probCsFail, &ectx, 2);
        probCsFail.objective.gradSource = XM_GRAD_NUMERIC;
        probCsFail.objective.evaluateC = QuadEvalCFailSecond;
        double gCsFail[2] = {kSentinel, kSentinel};
        XmErrBound csFailErr = {};
        csFailErr.abs = kSentinel;
        csFailErr.rel = kSentinel;
        c.Status(XmOptim_Gradient(&probCsFail.objective, xp, 2, gCsFail, &csFailErr), XM_DOMAIN,
                 "契约：复步长中途失败时回调码原样传播");
        c.Check(GradUntouched(gCsFail, 2),
                "契约：复步长中途失败时梯度出参逐字节未被改写（逐字节比较 ⇒ 无容差：双精度位精确）");
        c.Ulp("契约：复步长中途失败时误差界出参未被写（0 ULP ⇒ 无容差：双精度位精确）",
              csFailErr.abs, kSentinel, 0.0);
    }

    XmOptimGradientCheck chk = {};
    chk.structSize = sizeof(XmOptimGradientCheck);
    c.Status(XmOptim_CheckGradient(&prob.objective, xp, 2, 1e-6, &chk), XM_OK,
             "契约：一致的梯度通过自检");
    c.Check(chk.relDiff <= 1e-6, "契约：自检给出的相对差在容差内");

    // 人为破坏梯度 ⇒ 判坏参数（是调用方的 bug，不是求解失败）
    XmOptimProblem probBadGrad = prob;
    probBadGrad.objective.gradient = QuadGrad;
    struct BrokenGrad {
        static XmStatus Eval(const double* x, int64_t n, double* g, void* userData)
        {
            QuadGrad(x, n, g, userData);
            g[0] += 1.0;   // 破坏一个分量
            return XM_OK;
        }
    };
    probBadGrad.objective.gradient = &BrokenGrad::Eval;
    XmOptimGradientCheck chk2 = {};
    chk2.structSize = sizeof(XmOptimGradientCheck);
    c.Status(XmOptim_CheckGradient(&probBadGrad.objective, xp, 2, 1e-6, &chk2), XM_BAD_PARAM,
             "契约：梯度与函数不一致判坏参数");

    // 不可解析的目标（|x|）⇒ 显式拒绝，不给错误导数
    QuadCtx ctxAbs;
    XmOptimProblem probAbs = {};
    FillQuadProblem(&probAbs, &ctxAbs, 1);
    probAbs.objective.evaluate = AbsEval;
    probAbs.objective.evaluateC = AbsEvalC;
    probAbs.objective.gradient = QuadGrad;
    const double xAbs[1] = {1.0};
    XmOptimGradientCheck chk3 = {};
    chk3.structSize = sizeof(XmOptimGradientCheck);
    c.Status(XmOptim_CheckGradient(&probAbs.objective, xAbs, 1, 1e-6, &chk3), XM_UNSUPPORTED,
             "契约：不可解析目标显式拒绝（不给错误导数）");

    // ── 硬约束②（类型分离）：残差结构里没有误差界字段 ─────────────────────
    std::string residualHdr;
    const fs::path hdrDir = fs::path(XM_TEST_SOURCE_ROOT) / "include" / "XMath" / "Optim";
    c.Check(ReadFile(hdrDir / "Residual.h", residualHdr), "契约：可读到 Residual.h");
    const std::string resBody = StructBody(residualHdr, "XmOptimResidual");
    c.Check(!resBody.empty(), "契约：能在 Residual.h 里定位残差结构");
    c.Check(resBody.find("XmErrBound") == std::string::npos,
            "硬约束：残差结构里不出现误差界类型（两个类型不合并）");

    std::string solverHdr;
    c.Check(ReadFile(hdrDir / "Solver.h", solverHdr), "契约：可读到 Solver.h");
    const std::string resultBody = StructBody(solverHdr, "XmOptimResult");
    c.Check(resultBody.find("XmErrBound") != std::string::npos,
            "硬约束：结果结构带误差界出参（必填，恒 +inf）");
    c.Check(resultBody.find("residual") != std::string::npos,
            "硬约束：结果结构带独立的残差型诊断量");

    // ── 硬约束③：本层不实现任何求解器 ─────────────────────────────────────
    XmOptimSolverCaps caps = {};
    caps.structSize = sizeof(XmOptimSolverCaps);
    caps.supportsBounds = 1u;
    c.Status(XmOptim_SolverCapability(&caps), XM_UNSUPPORTED,
             "硬约束：本构建无优化后端（能力查询恒不支持）");
    c.Check(caps.supportsBounds == 1u, "硬约束：能力查询失败时不写能力出参");

    std::size_t backendHits = 0;
    std::vector<fs::path> hdrFiles;
    for (const fs::directory_entry& e : fs::directory_iterator(hdrDir)) {
        if (e.is_regular_file() && (e.path().extension() == ".h")) {
            hdrFiles.push_back(e.path());
        }
    }
    for (const fs::path& hp : hdrFiles) {
        std::string text;
        if (ReadFile(hp, text)) {
            const std::string code = StripComments(text);
            backendHits += CountHits(code, "ipopt") + CountHits(code, "osqp") +
                           CountHits(code, "coin-or") + CountHits(code, "coinor");
        }
    }
    c.Check(backendHits == 0u, "硬约束：公共头代码零求解器后端名命中（说明段里的排除声明不计）");

    const fs::path srcDir = fs::path(XM_TEST_SOURCE_ROOT) / "src" / "Optim";
    std::size_t solverKernelHits = 0;
    std::size_t srcFiles = 0;
    for (const fs::directory_entry& e : fs::recursive_directory_iterator(srcDir)) {
        if (!e.is_regular_file() || (e.path().extension() != ".cpp")) {
            continue;
        }
        ++srcFiles;
        std::string text;
        if (!ReadFile(e.path(), text)) {
            continue;
        }
        const std::string code = StripComments(text);
        solverKernelHits += CountHits(code, "admm") + CountHits(code, "simplex") +
                            CountHits(code, "pivot rule") + CountHits(code, "ipopt") +
                            CountHits(code, "osqp");
    }
    c.Check(srcFiles >= 6u, "契约：本层实现文件已落盘");
    c.Check(solverKernelHits == 0u, "硬约束：实现代码零求解器内核关键字命中");

    // ── 判据结构的契约 ─────────────────────────────────────────────────────
    XmOptimCriteria crit = {};
    XmOptim_CriteriaDefaults(&crit);
    c.Check(crit.structSize == sizeof(XmOptimCriteria), "契约：判据默认值填了 structSize");
    c.Status(XmOptim_CriteriaValidate(&crit), XM_OK, "契约：默认判据合法");
    crit.gradTol = 0.0;
    c.Status(XmOptim_CriteriaValidate(&crit), XM_BAD_PARAM, "契约：非正阈值判坏参数");
    crit = {};
    XmOptim_CriteriaDefaults(&crit);
    crit.maxIterations = 0;
    c.Status(XmOptim_CriteriaValidate(&crit), XM_BAD_PARAM, "契约：非正迭代上限判坏参数");
    crit = {};
    XmOptim_CriteriaDefaults(&crit);
    crit.reserved[2] = 1u;
    c.Status(XmOptim_CriteriaValidate(&crit), XM_BAD_PARAM, "契约：判据预留区非 0 判坏参数");

    // 停止原因的取值互不相同（枚举即 ABI）
    const XmOptimStopReason reasons[] = {XM_STOP_NONE,           XM_STOP_GRAD_NORM,
                                         XM_STOP_STEP_SIZE,       XM_STOP_F_OBJ_CHANGE,
                                         XM_STOP_KKT_RESIDUAL,    XM_STOP_MAX_ITER,
                                         XM_STOP_MAX_EVAL,        XM_STOP_STALLED,
                                         XM_STOP_LINE_SEARCH_FAIL, XM_STOP_INFEASIBLE,
                                         XM_STOP_USER,            XM_STOP_VERIFY_OBJECTIVE,
                                         XM_STOP_VERIFY_FEASIBILITY, XM_STOP_VERIFY_KKT,
                                         XM_STOP_VERIFY_FIRSTORDER, XM_STOP_CRITERIA_NOT_MET};
    bool distinct = true;
    for (std::size_t i = 0; i < (sizeof(reasons) / sizeof(reasons[0])); ++i) {
        for (std::size_t j = i + 1; j < (sizeof(reasons) / sizeof(reasons[0])); ++j) {
            if (reasons[i] == reasons[j]) {
                distinct = false;
            }
        }
    }
    c.Check(distinct, "契约：停止原因的取值两两不同");

    // ── 归一：同一物理约束用不同 kind 表达 ⇒ 违反量相同 ───────────────────
    // 边界形态：0 <= x0 <= 1（x0 = -0.5 ⇒ 违反 0.5）
    XmOptimProblem pb = prob;
    pb.constraintKind = XM_CONSTR_BOUNDS;
    pb.m = 0;
    const double lb[2] = {0.0, 0.0};
    const double ub[2] = {1.0, 1.0};
    pb.lb = lb;
    pb.ub = ub;
    const double xNeg[2] = {-0.5, 0.5};
    double vBounds = 0.0;
    XmErrBound vErr = {};
    c.Status(XmOptim_ConstraintViolation(&pb, xNeg, &vBounds, &vErr), XM_OK,
             "归一：边界约束的违反量可计算");
    c.Near("归一：边界约束的违反量", vBounds, 0.5, 1e-15,
           "区间比较的精确差（0.5 = 0 − (−0.5)）在双精度下是精确值");

    // 线性形态：x0 >= 0（CSR 1×2 矩阵，行 = [1 0]），x = (−0.5, 0.5) ⇒ 违反 0.5
    int64_t rowPtr[2] = {0, 1};
    int64_t colIdx[1] = {0};
    double aVal[1] = {1.0};
    XmSparseMatrix amat = {};
    amat.structSize = sizeof(XmSparseMatrix);
    amat.kind = XM_SPARSE_CSR;
    amat.rows = 1;
    amat.cols = 2;
    amat.nnz = 1;
    amat.rowPtr.data = &rowPtr[0];
    amat.rowPtr.indexType = XM_INDEX_I64;
    amat.rowPtr.count = 2;
    amat.rowPtr.owned = 0u;
    amat.colIdx.data = &colIdx[0];
    amat.colIdx.indexType = XM_INDEX_I64;
    amat.colIdx.count = 1;
    amat.colIdx.owned = 0u;
    amat.values = aVal;
    amat.sorted = 1u;
    amat.valuesOwned = 0u;

    XmOptimProblem pl = prob;
    pl.constraintKind = XM_CONSTR_LINEAR;
    pl.m = 1;
    pl.A = &amat;
    const double cl[1] = {0.0};
    pl.cl = cl;
    pl.cu = nullptr;
    double vLinear = 0.0;
    c.Status(XmOptim_ConstraintViolation(&pl, xNeg, &vLinear, &vErr), XM_OK,
             "归一：线性约束的违反量可计算");
    c.Near("归一：同一物理约束在两种 kind 下违反量相同", vBounds, vLinear, 1e-15,
           "两种表达都做同一段区间比较 ⇒ 差值应严格为 0");

    return c.Report("OptimContract");
}
