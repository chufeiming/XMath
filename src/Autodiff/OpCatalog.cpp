/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   OpCatalog.cpp
 *  模块:   autodiff（L9 自动微分） / opcatalog（算子目录）
 *  职责:   算子目录元数据：算子标识 → 元数区间 / 实现状态 / 可微性 / 分支敏感性 /
 *          所属层 / 覆盖率对账键
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 目录与规则表是两件事**：目录（`XmAdOpInfo`）回答"这个算子属于哪一层、
 *      输入元数是多少、在哪些点不可微、是否分支敏感、当前构型是否支持"；规则
 *      （`XmAdRule`）回答"它的导数怎么算"。把两者揉在一起会让"不可微点说明"
 *      这种**元数据**跟着规则的实现细节漂移（13 篇 §3 的模块划分即按此二分）。
 *
 *      **R2 不可微点说明只存一份**：目录里的 `nondiffNote` **从内建规则表取**，
 *      不另抄一份 ⇒ 规则表与目录不可能对不上（两份说明漂移 ⇒ 调用方按目录写的
 *      提示与实际行为不符）。
 *
 *      **R3 覆盖率对账键必须是真实入口**：`coverageKeys` 里的每个键都是 L3 / L6 /
 *      L7 公共头的**真实入口名后缀**（如 `BesselJ` ⇒ `XmSpecial_BesselJ`）⇒ 键
 *      可以在公共头里逐条查实；"凭空造的算子"因此无处藏身。矩阵乘没有专属的
 *      公共入口（矩阵乘积经由矩阵视图表达）⇒ 它的键**留空**并写明理由，而不是
 *      编一个不存在的入口名。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、autodiff/registry、autodiff/internal/graphinternal
 *  导出:   XmAutodiff_OpInfo、XmAutodiff_OpCount
 *  不变量: ① 目录的元数区间与唯一的公式源 `OpArity` 一致；
 *          ② `nondiffNote` 与内建规则表同源
 *  线程:   immutable（全部为只读表）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（L9 落地：算子目录）
 *============================================================================*/
#include "Autodiff/Internal/GraphInternal.h"

namespace {

using xm::ad::AdBuiltinRuleTable;
using xm::ad::AdOpArity;

/**
 * @brief 算子目录的一行（**元数据**，不含规则本身）。[INTERNAL]
 */
struct OpRow {
    XmAdOp    op;             ///< 算子标识
    uint8_t   status;         ///< XmAdOpStatus：当前构型的实现状态
    uint8_t   branchSensitive;///< 1 = 算子含分支
    uint8_t   nondiffAtZero;  ///< 1 = 存在不可微点
    uint8_t   scalarNode;     ///< 1 = 可作为标量图节点
    const char* layerTag;     ///< 算子来源层
    const char* coverageKeys; ///< 逗号分隔的族级公共入口名后缀
    const char* statusNote;   ///< 状态说明（ASCII 静态串）
};

const char kNoteMatmul[] = "no dedicated public entry in L3 (matrix product goes through matrix views)";
const char kNoteLu[]     = "LU/CHOL/SVD are matrix-valued: no scalar AD rule in this build";
const char kNoteQuad[]   = "quadrature/root/ODE take callbacks, not scalar operands";
const char kNoteFam[]    = "family operator: derivative comes from the L7 closed-form rule";

const OpRow kRows[] = {
    {XM_AD_OP_ADD,    XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_SUB,    XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_MUL,    XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_DIV,    XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_NEG,    XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_RECP,   XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_POW,    XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_EXP,    XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_LOG,    XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_SQRT,   XM_AD_OP_STATUS_EXACT, 0u, 1u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_SIN,    XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_COS,    XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_TAN,    XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_SINH,   XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_COSH,   XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_TANH,   XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_ASIN,   XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_ACOS,   XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_ATAN,   XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_ABS,    XM_AD_OP_STATUS_EXACT, 0u, 1u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_MAX,    XM_AD_OP_STATUS_EXACT, 1u, 1u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_MIN,    XM_AD_OP_STATUS_EXACT, 1u, 1u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_LERP,   XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_SUM,    XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L9", "",      nullptr},
    {XM_AD_OP_MATMUL, XM_AD_OP_STATUS_UNSUPPORTED, 0u, 0u, 0u, "L3", "", kNoteMatmul},
    {XM_AD_OP_LU,     XM_AD_OP_STATUS_UNSUPPORTED, 1u, 0u, 0u, "L3", "LuFactor",   kNoteLu},
    {XM_AD_OP_CHOL,   XM_AD_OP_STATUS_UNSUPPORTED, 0u, 0u, 0u, "L3", "CholLlt",    kNoteLu},
    {XM_AD_OP_SVD,    XM_AD_OP_STATUS_UNSUPPORTED, 1u, 0u, 0u, "L3", "SvdFactor",  kNoteLu},
    {XM_AD_OP_QUAD,   XM_AD_OP_STATUS_UNSUPPORTED, 0u, 0u, 0u, "L6", "Integrate",  kNoteQuad},
    {XM_AD_OP_ROOT,   XM_AD_OP_STATUS_UNSUPPORTED, 0u, 0u, 0u, "L6", "RootBrent",  kNoteQuad},
    {XM_AD_OP_ODE,    XM_AD_OP_STATUS_UNSUPPORTED, 0u, 0u, 0u, "L6", "SolveOde",   kNoteQuad},
    {XM_AD_OP_GAMMA,  XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L7", "Gamma",        kNoteFam},
    {XM_AD_OP_LGAMMA, XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L7", "LGamma",       kNoteFam},
    {XM_AD_OP_BESSEL, XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L7", "BesselJ,BesselI,BesselK,BesselY",
     kNoteFam},
    {XM_AD_OP_HYPER,  XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L7", "Hyp1F1,Hyp2F1,Hyp2F2", kNoteFam},
    {XM_AD_OP_ELLIP,  XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L7", "EllipticK,EllipticE,EllipticPi",
     kNoteFam},
    {XM_AD_OP_ZETA,   XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L7", "Zeta",          kNoteFam},
    {XM_AD_OP_ERF,    XM_AD_OP_STATUS_EXACT, 0u, 0u, 1u, "L7", "Erf",           kNoteFam},
};

/// 取一行（找不到返回 NULL）
const OpRow* FindRow(XmAdOp op)
{
    for (const OpRow& r : kRows) {
        if (r.op == op) {
            return &r;
        }
    }
    return nullptr;
}

/// 取算子的不可微点说明（**从内建规则表取**，不另存一份）
const char* NondiffNoteOf(XmAdOp op)
{
    int32_t n = 0;
    const XmAdRuleEntry* table = AdBuiltinRuleTable(&n);
    for (int32_t i = 0; i < n; ++i) {
        if (table[i].op == op) {
            return table[i].nondiffNote;
        }
    }
    return nullptr;
}

} /* namespace */

XmStatus XmAutodiff_OpInfo(XmAdOp op, XmAdOpInfo* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmAdOpInfo))) {
        return XM_BAD_PARAM;
    }
    if (!xm::ad::AdOpValid(op)) {
        return XM_BAD_PARAM;
    }
    const OpRow* row = FindRow(op);
    if (row == nullptr) {
        return XM_BAD_PARAM;
    }
    int32_t argcMin = 0;
    int32_t argcMax = 0;
    const XmStatus st = AdOpArity(op, &argcMin, &argcMax);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    out->op = static_cast<int32_t>(op);
    out->argcMin = argcMin;
    out->argcMax = argcMax;
    out->status = row->status;
    out->branchSensitive = row->branchSensitive;
    out->nondiffAtZero = row->nondiffAtZero;
    out->scalarNode = row->scalarNode;
    out->nondiffNote = NondiffNoteOf(op);
    out->layerTag = row->layerTag;
    out->coverageKeys = row->coverageKeys;
    out->statusNote = row->statusNote;
    return XM_OK;
}

XmStatus XmAutodiff_OpCount(int32_t* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    *out = xm::ad::AdDeclaredOpCount();
    return XM_OK;
}
