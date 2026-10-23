/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Builder.cpp
 *  模块:   symbolic（L2 符号代数对接层） / ir（对外构造入口）
 *  职责:   表达式的构造入口（常量 / 变量 / n 元加乘 / 幂 / 命名函数）与结构相等
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 构造器不折叠**：构造入口只搭树，不做常量折叠、不做重写
 *      （06 篇 §6 锚点 25 的硬门禁）⇒ n 元加法的孩子数恒等于 n、树深 ≤ 2
 *      （锚点 1）。折叠只发生在**求值期**。
 *
 *      **R2 出参是新建句柄**：本层不释放调用方原有的句柄（与 `XmRational_*`
 *      的出参口径一致）；调用方若复用同一个出参变量，必须先释放旧句柄。
 *
 *      **R3 失败不留半成品**：任何失败路径都把已建节点释放干净，出参保持
 *      调用方原值不变（22 篇 §3.1）。
 *
 *      **R4 不可变 + 引用计数 ⇒ 子树共享零成本**：父节点持有每个孩子的一份
 *      引用（构造时 +1）⇒ 调用方释放自己的句柄后，父树仍可读。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、arith/rational、symbolic/expr、symbolic/internal（Ir.hpp）
 *  导出:   XmSym_Release、XmSym_Const、XmSym_Var、XmSym_Add、XmSym_Mul、
 *          XmSym_Pow、XmSym_Func、XmSym_StructuralEqual
 *  不变量: ① 构造出的树深度 ≤ 2（Add / Mul 的孩子是入参本身）；
 *          ② 常量节点持有精确有理数；③ 失败路径不改写任何出参
 *  线程:   reentrant（节点不可变；引用计数为原子操作）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— 对外构造入口）
 *============================================================================*/
#include "XMath/Symbolic/Expr.h"

#include "Symbolic/Internal/Ir.hpp"

namespace {

/// 申请一个节点并接管其孩子（失败时把节点释放干净）
XmStatus MakeNary(xm::sym::XmSymKind kind, const XmSymExpr* kids, int32_t n, XmSymExpr* out)
{
    XmSymExprOpaque* node = nullptr;
    XmStatus st = xm::sym::XmI_NodeAlloc(kind, &node);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = xm::sym::XmI_NodeAdoptChildren(node, kids, n);
    if (!XM_SUCCEEDED(st)) {
        xm::sym::XmI_NodeRelease(node);
        return st;
    }
    *out = node;
    return XM_OK;
}

/// 校验 n 元入参数组（空数组 / 元素为空 ⇒ 坏参数）
XmStatus CheckNary(const XmSymExpr* kids, int32_t n)
{
    if (kids == nullptr) {
        return XM_BAD_PARAM;
    }
    if (n < 2) {
        return XM_BAD_PARAM;
    }
    for (int32_t i = 0; i < n; ++i) {
        if (kids[i] == nullptr) {
            return XM_BAD_PARAM;
        }
    }
    return XM_OK;
}

/// 校验定元实参数组（**元数由函数表给定**，可以是 1）
XmStatus CheckArgs(const XmSymExpr* args, int32_t n)
{
    if (args == nullptr) {
        return XM_BAD_PARAM;
    }
    if (n < 0) {
        return XM_BAD_PARAM;
    }
    for (int32_t i = 0; i < n; ++i) {
        if (args[i] == nullptr) {
            return XM_BAD_PARAM;
        }
    }
    return XM_OK;
}

} /* namespace */

XmStatus XmSym_Release(XmSymExpr e)
{
    xm::sym::XmI_NodeRelease(e);
    return XM_OK;
}

XmStatus XmSym_Const(const XmRational c, XmSymExpr* out)
{
    if ((c == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmSymExprOpaque* node = nullptr;
    XmStatus st = xm::sym::XmI_NodeAlloc(xm::sym::XmSymKind::Const, &node);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = xm::sym::XmI_NodeSetValue(node, c);
    if (!XM_SUCCEEDED(st)) {
        xm::sym::XmI_NodeRelease(node);
        return st;
    }
    *out = node;
    return XM_OK;
}

XmStatus XmSym_Var(const char* name, XmSymExpr* out)
{
    if ((name == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!xm::sym::XmI_IsValidIdent(name)) {
        return XM_BAD_PARAM;
    }
    XmSymExprOpaque* node = nullptr;
    XmStatus st = xm::sym::XmI_NodeAlloc(xm::sym::XmSymKind::Var, &node);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = xm::sym::XmI_NodeSetName(node, name);
    if (!XM_SUCCEEDED(st)) {
        xm::sym::XmI_NodeRelease(node);
        return st;
    }
    *out = node;
    return XM_OK;
}

XmStatus XmSym_Add(const XmSymExpr* terms, int32_t n, XmSymExpr* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    XmStatus st = CheckNary(terms, n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return MakeNary(xm::sym::XmSymKind::Add, terms, n, out);
}

XmStatus XmSym_Mul(const XmSymExpr* factors, int32_t n, XmSymExpr* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    XmStatus st = CheckNary(factors, n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return MakeNary(xm::sym::XmSymKind::Mul, factors, n, out);
}

XmStatus XmSym_Pow(const XmSymExpr base, const XmRational exp, XmSymExpr* out)
{
    if ((base == nullptr) || (exp == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmSymExprOpaque* node = nullptr;
    XmStatus st = xm::sym::XmI_NodeAlloc(xm::sym::XmSymKind::Pow, &node);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = xm::sym::XmI_NodeSetValue(node, exp);
    if (!XM_SUCCEEDED(st)) {
        xm::sym::XmI_NodeRelease(node);
        return st;
    }
    const XmSymExpr baseSlot = base;
    st = xm::sym::XmI_NodeAdoptChildren(node, &baseSlot, 1);
    if (!XM_SUCCEEDED(st)) {
        xm::sym::XmI_NodeRelease(node);
        return st;
    }
    *out = node;
    return XM_OK;
}

XmStatus XmSym_Func(int32_t func_id, const XmSymExpr* args, int32_t n, XmSymExpr* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    const int32_t arity = xm::sym::XmI_FuncArity(func_id);
    if (arity < 0) {
        return XM_BAD_PARAM;
    }
    if (n != arity) {
        return XM_BAD_PARAM;
    }
    XmStatus st = CheckArgs(args, n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmSymExprOpaque* node = nullptr;
    st = xm::sym::XmI_NodeAlloc(xm::sym::XmSymKind::Func, &node);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    node->funcId = func_id;
    st = xm::sym::XmI_NodeAdoptChildren(node, args, n);
    if (!XM_SUCCEEDED(st)) {
        xm::sym::XmI_NodeRelease(node);
        return st;
    }
    *out = node;
    return XM_OK;
}

XmStatus XmSym_StructuralEqual(const XmSymExpr a, const XmSymExpr b, int32_t* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    *out = xm::sym::XmI_StructuralEqual(a, b);
    return XM_OK;
}
