/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Registry.cpp
 *  模块:   autodiff（L9 自动微分） / registry（算子导数规则注册表）
 *  职责:   规则注册 / 查询 / 列举 / 注销、覆盖率统计，以及**内建规则表**本身
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 规则属于「算子」，不属于「类型」**：注册键是「算子 × 精度档」
 *      （`XmAdOp` × `XmAdTier`）。把规则挂在类型上（"对偶数类型知道怎么求导"）
 *      会让规则分散、无法查询覆盖率、无法对「算子 × 档」做统一审计 ⇒ 本文件
 *      把**算子**作为唯一的一等公民。
 *
 *      **R2 前向规则走对偶数代数、反向规则走解析偏导 ⇒ 两条独立推导路径**：
 *      前向规则用 `OpValue<Jet<double>>`（一次算出值与切向量，链式法则由对偶数
 *      代数承担）；反向规则用 `OpPartials<double>`（解析偏导）。二者**不是同一段
 *      公式的两次调用** ⇒ "前向与反向必须逐点一致"这条断言才有校验力（13 篇
 *      §4.7 的双证要求）。L7 的**族级算子**没有对偶数实例化 ⇒ 其前向规则退回
 *      解析偏导点积（该退化在 13 篇的锚点登记里如实写明）。
 *
 *      **R3 未注册算子必须显式失败**：求值路径遇到无规则的算子 ⇒
 *      `XM_AD_UNREGISTERED` 且不写任何出参。禁止改走数值差分或返回 0 导数
 *      （13 篇 §4.4）。重复注册同键 ⇒ `XM_INVALID_STATE`（不允许覆盖：后注册者
 *      静默改变既有语义会让"同构建逐位可复现"失效）。
 *
 *      **R4 注册表是调用方持有的对象，不是全局单例**：静态全局可变状态会破坏
 *      线程安全与确定性 ⇒ 规则表的内容是全库共享的**只读契约**，注册表**实例**
 *      由调用方持有、可自由扩展（用户自定义算子）。库内不存在任何可变的全局状态。
 *
 *      **R5 f32 与 f64 是同一份公式骨架的两次实例化**：两档的中间精度与舍入不同，
 *      共享一条规则会让误差界失去依据（13 篇 §2.2）。f32 档的中间量在 float 上
 *      计算；L7 的族入口只有双精度 ⇒ 族级算子的 f32 档在 f64 上求值再降精度
 *      （**精度档只约束 AD 的中间量**）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/mem、autodiff/registry、autodiff/internal/graphinternal、
 *           autodiff/internal/ops（内建算子的唯一公式源）
 *  导出:   XmAutodiff_CreateRegistry、XmAutodiff_DestroyRegistry、XmAutodiff_RegisterRule、
 *           XmAutodiff_UnregisterRule、XmAutodiff_QueryRule、XmAutodiff_ListRules、
 *           XmAutodiff_RegistryInfo
 *  不变量: ① 同一「算子 × 档」至多一条规则；
 *          ② `missingOps` 恒为"已声明算子（不含 XM_AD_OP_UNKNOWN）中无任何规则的种数"，
 *             内建注册表恒为 0；
 *          ③ 规则数组按「算子 × 档」升序 ⇒ 列举顺序逐位可复现
 *  线程:   reentrant（注册表实例由调用方持有；同一实例的并发写由调用方同步）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（L9 落地：注册表与内建规则表）
 *============================================================================*/
#include "Autodiff/Internal/GraphInternal.h"
#include "Autodiff/Internal/Ops.h"

#include <cstring>

namespace {

using xm::ad::AdOpArity;
using xm::ad::AdOpIsFamily;
using xm::ad::AdOpValid;
using xm::ad::AdRegistryFind;
using xm::ad::ScratchBuf;

/* ── 内建规则的实现（f64 档 / f32 档各三条） ───────────────────────────── */

/// f64 档：值规则（唯一的公式源 = OpValue）
XmStatus RuleValueF64(XmAdOp op, int32_t argc, const double* primal, double* valueOut, void* userData)
{
    (void)userData;
    return xm::ad::OpValue<double>(op, argc, primal, valueOut);
}

/// f32 档：值规则（中间量降到 f32；结果仍按公共 ABI 以双精度写出）
XmStatus RuleValueF32(XmAdOp op, int32_t argc, const double* primal, double* valueOut, void* userData)
{
    (void)userData;
    /* 暂存：变元元数算子（`XM_AD_OP_SUM`）超栈时才向 Core 申请 ⇒ 分配失败
     * 必须可报告为 `XM_OOM`（25 篇 §3；28 篇 D-45 ③）。 */
    XmStatus stScratch = XM_OK;
    ScratchBuf<float> buf(argc, stScratch);
    if (!XM_SUCCEEDED(stScratch)) {
        return stScratch;
    }
    for (int32_t i = 0; i < argc; ++i) {
        buf.data[i] = static_cast<float>(primal[i]);
    }
    float v = 0.0F;
    const XmStatus st = xm::ad::OpValue<float>(op, argc, buf.data, &v);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *valueOut = static_cast<double>(v);
    return XM_OK;
}

/// f64 档：前向规则（**对偶数代数**路径；族级算子退回解析偏导点积）
XmStatus RuleForwardF64(XmAdOp op, int32_t argc, const double* primal, const double* tangentIn,
                        double* tangentOut, void* userData)
{
    (void)userData;
    /* 不可微点先行判定：abs(0) / max(a,a) / sqrt(0) ⇒ 导数不存在（13 篇 §4.5）。
     * 值求值路径**不**做这项检查（值在 0 处存在）⇒ 前向规则必须自己判。 */
    const XmStatus dom = xm::ad::detail::CheckDiffDomain(op, argc, primal);
    if (!XM_SUCCEEDED(dom)) {
        return dom;
    }
    XmStatus stScratch = XM_OK;
    ScratchBuf<xm::ad::Jet<double>> args(argc, stScratch);
    if (!XM_SUCCEEDED(stScratch)) {
        return stScratch;
    }
    for (int32_t i = 0; i < argc; ++i) {
        args.data[i] = xm::ad::Jet<double>{primal[i], tangentIn[i]};
    }
    xm::ad::Jet<double> out{};
    const XmStatus st = xm::ad::OpValue<xm::ad::Jet<double>>(op, argc, args.data, &out);
    if (XM_SUCCEEDED(st)) {
        *tangentOut = out.d;
        return XM_OK;
    }
    if (st != XM_UNSUPPORTED) {
        return st;
    }
    /* 族级算子：对偶数代数无实例化 ⇒ 退回解析偏导点积 */
    XmStatus stScratch2 = XM_OK;
    ScratchBuf<double> p(argc, stScratch2);
    if (!XM_SUCCEEDED(stScratch2)) {
        return stScratch2;
    }
    const XmStatus st2 = xm::ad::OpPartials<double>(op, argc, primal, p.data);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    double acc = 0.0;
    for (int32_t i = 0; i < argc; ++i) {
        acc += p.data[i] * tangentIn[i];
    }
    *tangentOut = acc;
    return XM_OK;
}

/// f64 档：反向规则（**解析偏导**路径；累加语义 `+=`）
XmStatus RuleReverseF64(XmAdOp op, int32_t argc, const double* primal, const double* adjOut,
                        double* adjInAccum, void* userData)
{
    (void)userData;
    XmStatus stScratch = XM_OK;
    ScratchBuf<double> p(argc, stScratch);
    if (!XM_SUCCEEDED(stScratch)) {
        return stScratch;
    }
    const XmStatus st = xm::ad::OpPartials<double>(op, argc, primal, p.data);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < argc; ++i) {
        adjInAccum[i] += p.data[i] * (*adjOut);
    }
    return XM_OK;
}

/// f32 档：前向规则（对偶数代数在 float 上实例化）
XmStatus RuleForwardF32(XmAdOp op, int32_t argc, const double* primal, const double* tangentIn,
                        double* tangentOut, void* userData)
{
    (void)userData;
    const XmStatus dom = xm::ad::detail::CheckDiffDomain(op, argc, primal);
    if (!XM_SUCCEEDED(dom)) {
        return dom;
    }
    XmStatus stScratch = XM_OK;
    ScratchBuf<float> buf(argc, stScratch);
    if (!XM_SUCCEEDED(stScratch)) {
        return stScratch;
    }
    for (int32_t i = 0; i < argc; ++i) {
        buf.data[i] = static_cast<float>(primal[i]);
    }
    ScratchBuf<xm::ad::Jet<float>> args(argc, stScratch);
    if (!XM_SUCCEEDED(stScratch)) {
        return stScratch;
    }
    for (int32_t i = 0; i < argc; ++i) {
        args.data[i] = xm::ad::Jet<float>{buf.data[i], static_cast<float>(tangentIn[i])};
    }
    xm::ad::Jet<float> out{};
    const XmStatus st = xm::ad::OpValue<xm::ad::Jet<float>>(op, argc, args.data, &out);
    if (XM_SUCCEEDED(st)) {
        *tangentOut = static_cast<double>(out.d);
        return XM_OK;
    }
    if (st != XM_UNSUPPORTED) {
        return st;
    }
    /* 族级算子：f32 档的偏导走 f64 入口再降精度（族入口只有双精度） */
    XmStatus stScratch2 = XM_OK;
    ScratchBuf<float> p(argc, stScratch2);
    if (!XM_SUCCEEDED(stScratch2)) {
        return stScratch2;
    }
    const XmStatus st2 = xm::ad::OpPartials<float>(op, argc, buf.data, p.data);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    double acc = 0.0;
    for (int32_t i = 0; i < argc; ++i) {
        acc += static_cast<double>(p.data[i]) * tangentIn[i];
    }
    *tangentOut = acc;
    return XM_OK;
}

/// f32 档：反向规则（解析偏导在 float 上计算）
XmStatus RuleReverseF32(XmAdOp op, int32_t argc, const double* primal, const double* adjOut,
                        double* adjInAccum, void* userData)
{
    (void)userData;
    XmStatus stScratch = XM_OK;
    ScratchBuf<float> buf(argc, stScratch);
    if (!XM_SUCCEEDED(stScratch)) {
        return stScratch;
    }
    for (int32_t i = 0; i < argc; ++i) {
        buf.data[i] = static_cast<float>(primal[i]);
    }
    ScratchBuf<float> p(argc, stScratch);
    if (!XM_SUCCEEDED(stScratch)) {
        return stScratch;
    }
    const XmStatus st = xm::ad::OpPartials<float>(op, argc, buf.data, p.data);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const float adj = static_cast<float>(*adjOut);
    for (int32_t i = 0; i < argc; ++i) {
        adjInAccum[i] += static_cast<double>(p.data[i]) * static_cast<double>(adj);
    }
    return XM_OK;
}

/* ── 内建规则表（**只读**；按「算子 × 档」升序） ───────────────────────── */

/*
 * 不可微点说明（ASCII 静态串；公共面直接引用，不另存一份）。
 */
const char kNoteAbs[]    = "|a| is not differentiable at a = 0";
const char kNoteMax[]    = "max(a,b) is not differentiable at a = b";
const char kNoteMin[]    = "min(a,b) is not differentiable at a = b";
const char kNoteSqrt[]   = "sqrt(a) is not differentiable at a = 0";
const char kNoteLu[]     = "LU pivot selection: derivative is valid for the taken branch only";
const char kNoteSvd[]    = "SVD singular-value ordering: derivative is valid for the taken branch only";

#define AD_ROW_F32(OP, BRANCH, NONDIFF, NOTE)                                              \
    {                                                                                       \
        (OP), XM_AD_TIER_F32, 1u, 1u, 1u, (BRANCH), (NONDIFF), &RuleValueF32,               \
            &RuleForwardF32, &RuleReverseF32, (NOTE)                                        \
    }

#define AD_ROW_F64(OP, BRANCH, NONDIFF, NOTE)                                              \
    {                                                                                       \
        (OP), XM_AD_TIER_F64, 1u, 1u, 1u, (BRANCH), (NONDIFF), &RuleValueF64,               \
            &RuleForwardF64, &RuleReverseF64, (NOTE)                                        \
    }

const XmAdRuleEntry kBuiltinRules[] = {
    AD_ROW_F32(XM_AD_OP_ADD, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_ADD, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_SUB, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_SUB, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_MUL, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_MUL, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_DIV, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_DIV, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_NEG, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_NEG, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_RECP, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_RECP, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_POW, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_POW, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_EXP, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_EXP, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_LOG, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_LOG, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_SQRT, 0u, 1u, kNoteSqrt),
    AD_ROW_F64(XM_AD_OP_SQRT, 0u, 1u, kNoteSqrt),
    AD_ROW_F32(XM_AD_OP_SIN, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_SIN, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_COS, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_COS, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_TAN, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_TAN, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_SINH, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_SINH, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_COSH, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_COSH, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_TANH, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_TANH, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_ASIN, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_ASIN, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_ACOS, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_ACOS, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_ATAN, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_ATAN, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_ABS, 0u, 1u, kNoteAbs),
    AD_ROW_F64(XM_AD_OP_ABS, 0u, 1u, kNoteAbs),
    AD_ROW_F32(XM_AD_OP_MAX, 1u, 1u, kNoteMax),
    AD_ROW_F64(XM_AD_OP_MAX, 1u, 1u, kNoteMax),
    AD_ROW_F32(XM_AD_OP_MIN, 1u, 1u, kNoteMin),
    AD_ROW_F64(XM_AD_OP_MIN, 1u, 1u, kNoteMin),
    AD_ROW_F32(XM_AD_OP_LERP, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_LERP, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_SUM, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_SUM, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_MATMUL, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_MATMUL, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_LU, 1u, 0u, kNoteLu),
    AD_ROW_F64(XM_AD_OP_LU, 1u, 0u, kNoteLu),
    AD_ROW_F32(XM_AD_OP_CHOL, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_CHOL, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_SVD, 1u, 0u, kNoteSvd),
    AD_ROW_F64(XM_AD_OP_SVD, 1u, 0u, kNoteSvd),
    AD_ROW_F32(XM_AD_OP_QUAD, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_QUAD, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_ROOT, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_ROOT, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_ODE, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_ODE, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_GAMMA, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_GAMMA, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_LGAMMA, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_LGAMMA, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_BESSEL, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_BESSEL, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_HYPER, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_HYPER, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_ELLIP, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_ELLIP, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_ZETA, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_ZETA, 0u, 0u, nullptr),
    AD_ROW_F32(XM_AD_OP_ERF, 0u, 0u, nullptr),
    AD_ROW_F64(XM_AD_OP_ERF, 0u, 0u, nullptr),
};

#undef AD_ROW_F32
#undef AD_ROW_F64

/// 规则键的排序比较（算子升序 × 档升序）
int CompareKey(XmAdOp op, XmAdTier tier, XmAdOp op2, XmAdTier tier2)
{
    if (op != op2) {
        return (static_cast<int>(op) < static_cast<int>(op2)) ? -1 : 1;
    }
    if (tier != tier2) {
        return (static_cast<int>(tier) < static_cast<int>(tier2)) ? -1 : 1;
    }
    return 0;
}

/// 注册表规则数组扩容（失败不改变原状）
XmStatus RegistryReserve(XmAdRegistry* reg, int32_t need)
{
    if (need <= reg->cap) {
        return XM_OK;
    }
    int32_t newCap = (reg->cap > 0) ? reg->cap : 32;
    while (newCap < need) {
        if (newCap > (INT32_MAX / 2)) {
            newCap = need;
            break;
        }
        newCap *= 2;
    }
    void* raw = nullptr;
    const XmStatus st = XmMem_Realloc(reg->rules,
                                       static_cast<size_t>(newCap) * sizeof(XmAdRuleEntry), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st; /* 原数组保持有效 */
    }
    reg->rules = static_cast<XmAdRuleEntry*>(raw);
    reg->cap = newCap;
    return XM_OK;
}

/// 刷新覆盖率信息（不写出参；失败时不写）
XmStatus FillRegistryInfo(const XmAdRegistry* reg, XmAdRegistryInfo* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    int64_t opCount = 0;
    for (int32_t i = 0; i < reg->count; ++i) {
        bool first = true;
        for (int32_t j = 0; j < i; ++j) {
            if (reg->rules[j].op == reg->rules[i].op) {
                first = false;
                break;
            }
        }
        if (first) {
            ++opCount;
        }
    }
    /* missingOps = 已声明算子（**不含 XM_AD_OP_UNKNOWN**：它不是算子、是"未标识"哨兵，
     * 且公共头明文规定它不得出现在注册表里）中无任何规则的种数 */
    int64_t missing = 0;
    for (int32_t op = 1; op <= XM_AD_OP_ERF; ++op) {
        const XmAdOp cur = static_cast<XmAdOp>(op);
        bool found = false;
        for (int32_t j = 0; j < reg->count; ++j) {
            if (reg->rules[j].op == cur) {
                found = true;
                break;
            }
        }
        if (!found) {
            ++missing;
        }
    }
    out->ruleCount = static_cast<int64_t>(reg->count);
    out->opCount = opCount;
    out->missingOps = missing;
    return XM_OK;
}

} /* namespace */

/* ═══════════════════════════════════════════════════════════════════════
 * 公共面
 * ═══════════════════════════════════════════════════════════════════════ */

XmStatus XmAutodiff_CreateRegistry(XmAdRegistry** out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(sizeof(XmAdRegistry), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmAdRegistry* reg = static_cast<XmAdRegistry*>(raw);
    reg->rules = nullptr;
    reg->count = 0;
    reg->cap = 0;

    /* 预装内建规则（f32 与 f64 两档）⇒ 新建实例的 missingOps 立即为 0 */
    const int32_t n = static_cast<int32_t>(sizeof(kBuiltinRules) / sizeof(kBuiltinRules[0]));
    const XmStatus st2 = RegistryReserve(reg, n);
    if (!XM_SUCCEEDED(st2)) {
        XmMem_Free(raw);
        return st2;
    }
    for (int32_t i = 0; i < n; ++i) {
        reg->rules[i] = kBuiltinRules[i];
    }
    reg->count = n;
    *out = reg;
    return XM_OK;
}

XmStatus XmAutodiff_DestroyRegistry(XmAdRegistry* reg)
{
    if (reg == nullptr) {
        return XM_BAD_PARAM;
    }
    XmMem_Free(reg->rules);
    XmMem_Free(reg);
    return XM_OK;
}

XmStatus XmAutodiff_RegisterRule(XmAdRegistry* reg, const XmAdRule* rule, XmAdRegistryInfo* info)
{
    if ((reg == nullptr) || (rule == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (rule->structSize != static_cast<uint32_t>(sizeof(XmAdRule))) {
        return XM_BAD_PARAM;
    }
    if (!AdOpValid(rule->op)) {
        return XM_BAD_PARAM;
    }
    if ((rule->tier != XM_AD_TIER_F32) && (rule->tier != XM_AD_TIER_F64)) {
        return XM_BAD_PARAM;
    }
    if ((rule->hasValue == 0u) && (rule->hasForward == 0u) && (rule->hasReverse == 0u)) {
        return XM_BAD_PARAM;
    }
    /* 标志与函数指针必须一致（避免"声称有规则却没有函数"） */
    if (((rule->hasValue != 0u) && (rule->value == nullptr)) ||
        ((rule->hasValue == 0u) && (rule->value != nullptr)) ||
        ((rule->hasForward != 0u) && (rule->forward == nullptr)) ||
        ((rule->hasForward == 0u) && (rule->forward != nullptr)) ||
        ((rule->hasReverse != 0u) && (rule->reverse == nullptr)) ||
        ((rule->hasReverse == 0u) && (rule->reverse != nullptr))) {
        return XM_BAD_PARAM;
    }
    for (int32_t i = 0; i < reg->count; ++i) {
        if ((reg->rules[i].op == rule->op) && (reg->rules[i].tier == rule->tier)) {
            return XM_INVALID_STATE; /* 不允许覆盖 */
        }
    }
    const XmStatus st = RegistryReserve(reg, reg->count + 1);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    /* 按「算子 × 档」升序插入 ⇒ 列举顺序逐位可复现 */
    int32_t pos = reg->count;
    for (int32_t i = 0; i < reg->count; ++i) {
        if (CompareKey(rule->op, rule->tier, reg->rules[i].op, reg->rules[i].tier) < 0) {
            pos = i;
            break;
        }
    }
    for (int32_t i = reg->count; i > pos; --i) {
        reg->rules[i] = reg->rules[i - 1];
    }
    reg->rules[pos].op = rule->op;
    reg->rules[pos].tier = rule->tier;
    reg->rules[pos].hasValue = rule->hasValue;
    reg->rules[pos].hasForward = rule->hasForward;
    reg->rules[pos].hasReverse = rule->hasReverse;
    reg->rules[pos].branchSensitive = rule->branchSensitive;
    reg->rules[pos].nondiffAtZero = rule->nondiffAtZero;
    reg->rules[pos].value = rule->value;
    reg->rules[pos].forward = rule->forward;
    reg->rules[pos].reverse = rule->reverse;
    reg->rules[pos].nondiffNote = rule->nondiffNote;
    ++reg->count;
    if (info != nullptr) {
        const XmStatus st2 = FillRegistryInfo(reg, info);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
    }
    return XM_OK;
}

XmStatus XmAutodiff_UnregisterRule(XmAdRegistry* reg, XmAdOp op, XmAdTier tier)
{
    if (reg == nullptr) {
        return XM_BAD_PARAM;
    }
    if (!AdOpValid(op)) {
        return XM_BAD_PARAM;
    }
    if ((tier != XM_AD_TIER_F32) && (tier != XM_AD_TIER_F64)) {
        return XM_BAD_PARAM;
    }
    for (int32_t i = 0; i < reg->count; ++i) {
        if ((reg->rules[i].op == op) && (reg->rules[i].tier == tier)) {
            for (int32_t j = i; j + 1 < reg->count; ++j) {
                reg->rules[j] = reg->rules[j + 1];
            }
            --reg->count;
            return XM_OK;
        }
    }
    return XM_INVALID_STATE;
}

XmStatus XmAutodiff_QueryRule(const XmAdRegistry* reg, XmAdOp op, XmAdTier tier, XmAdRule* out)
{
    if ((reg == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmAdRule))) {
        return XM_BAD_PARAM;
    }
    if (!AdOpValid(op)) {
        return XM_BAD_PARAM;
    }
    if ((tier != XM_AD_TIER_F32) && (tier != XM_AD_TIER_F64)) {
        return XM_BAD_PARAM;
    }
    const XmAdRuleEntry* e = nullptr;
    const XmStatus st = AdRegistryFind(reg, op, tier, &e);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    out->op = e->op;
    out->tier = e->tier;
    out->hasValue = e->hasValue;
    out->hasForward = e->hasForward;
    out->hasReverse = e->hasReverse;
    out->branchSensitive = e->branchSensitive;
    out->nondiffAtZero = e->nondiffAtZero;
    out->reserved[0] = 0u;
    out->reserved[1] = 0u;
    out->reserved[2] = 0u;
    out->value = e->value;
    out->forward = e->forward;
    out->reverse = e->reverse;
    out->nondiffNote = e->nondiffNote;
    return XM_OK;
}

XmStatus XmAutodiff_ListRules(const XmAdRegistry* reg, XmAdRule* buffer, int32_t cap, int32_t* count)
{
    if ((reg == nullptr) || (count == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (cap < 0) {
        return XM_BAD_PARAM;
    }
    const int32_t need = reg->count;
    if (cap < need) {
        *count = need; /* 两段式：容量不足 ⇒ 写需求数（22 篇 §3.1） */
        return XM_OVERFLOW;
    }
    if ((need > 0) && (buffer == nullptr)) {
        return XM_BAD_PARAM;
    }
    for (int32_t i = 0; i < need; ++i) {
        buffer[i].structSize = static_cast<uint32_t>(sizeof(XmAdRule));
        buffer[i].op = reg->rules[i].op;
        buffer[i].tier = reg->rules[i].tier;
        buffer[i].hasValue = reg->rules[i].hasValue;
        buffer[i].hasForward = reg->rules[i].hasForward;
        buffer[i].hasReverse = reg->rules[i].hasReverse;
        buffer[i].branchSensitive = reg->rules[i].branchSensitive;
        buffer[i].nondiffAtZero = reg->rules[i].nondiffAtZero;
        buffer[i].reserved[0] = 0u;
        buffer[i].reserved[1] = 0u;
        buffer[i].reserved[2] = 0u;
        buffer[i].value = reg->rules[i].value;
        buffer[i].forward = reg->rules[i].forward;
        buffer[i].reverse = reg->rules[i].reverse;
        buffer[i].nondiffNote = reg->rules[i].nondiffNote;
    }
    *count = need;
    return XM_OK;
}

XmStatus XmAutodiff_RegistryInfo(const XmAdRegistry* reg, XmAdRegistryInfo* out)
{
    if ((reg == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmAdRegistryInfo))) {
        return XM_BAD_PARAM;
    }
    return FillRegistryInfo(reg, out);
}

/* ═══════════════════════════════════════════════════════════════════════
 * 内部工具（GraphInternal.h 声明）
 * ═══════════════════════════════════════════════════════════════════════ */

namespace xm {
namespace ad {

const XmAdRuleEntry* AdBuiltinRuleTable(int32_t* count)
{
    if (count != nullptr) {
        *count = static_cast<int32_t>(sizeof(kBuiltinRules) / sizeof(kBuiltinRules[0]));
    }
    return kBuiltinRules;
}

XmStatus AdRegistryFind(const XmAdRegistry* reg, XmAdOp op, XmAdTier tier, const XmAdRuleEntry** out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmAdRuleEntry* table = nullptr;
    int32_t n = 0;
    if (reg == nullptr) {
        table = AdBuiltinRuleTable(&n);
    } else {
        table = reg->rules;
        n = reg->count;
    }
    for (int32_t i = 0; i < n; ++i) {
        if ((table[i].op == op) && (table[i].tier == tier)) {
            *out = &table[i];
            return XM_OK;
        }
    }
    return XM_INVALID_STATE;
}

} /* namespace ad */
} /* namespace xm */
