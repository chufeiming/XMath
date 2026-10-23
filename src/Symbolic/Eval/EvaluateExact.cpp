/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   EvaluateExact.cpp
 *  模块:   symbolic（L2 符号代数对接层） / eval（精确有理求值）
 *  职责:   常量子式的精确有理求值（XM_CERT_EXACT 路径）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 精确算术入口不带误差界**：精确有理数的结果误差恒为 0，带上界是
 *      伪信息（03 篇 §8 范式 1）⇒ 本路径只产出 `cert == XM_CERT_EXACT`。
 *
 *      **R2 三种失败态必须可区分**（06 篇 §5 ③）：表达式含**变量节点** ⇒
 *      `XM_BAD_PARAM`（入参内容问题）；含**非整次幂**或**命名函数节点** ⇒
 *      `XM_UNSUPPORTED`（能力缺失）；负整数次幂的底数为零 ⇒ `XM_DOMAIN`
 *      （值域外）。三者**不得**互相冒充。
 *
 *      **R3 不做近似降级**：非整次幂的结果一般是无理数，本层不表示无理数 ⇒
 *      显式失败，**绝不**返回浮点近似。
 *
 *      **R4 指数幅值有显式上限**：逐次乘法的次数由指数决定 ⇒ 指数过大时
 *      代价不可预知 ⇒ 按能力边界（04 篇 §4.3 纪律 6）显式判
 *      `XM_UNSUPPORTED`，不做「跑到天荒地老」。
 *
 *      **R5 精确求值助手是**共享**的**：`XmI_EvalExact` 由文件私有**升格**到
 *      `xm::sym`（声明在 `Internal/Ir.hpp`）⇒ 精确入口与 f64 入口**共用同一份
 *      递归实现** ⇒ 两个入口的覆盖边界**不分叉**（01 篇 §7 第 2 条）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、arith/bigint、arith/rational、symbolic/eval、
 *           symbolic/internal（Ir.hpp）
 *  导出:   XmSym_EvaluateRational、xm::sym::XmI_EvalExact（内部面）
 *  不变量: ① 成功 ⇒ cert == XM_CERT_EXACT 且结果是既约分数（分母恒正）；
 *          ② 失败路径不改写任何出参（22 篇 §3.1）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— 精确有理求值）
 *      2026-10-23  rev2  `XmI_EvalExact` 升格为共享助手（R7-WE f64 波次：
 *                         精确入口与 f64 入口共用 ⇒ 覆盖边界不分叉）
 *============================================================================*/
#include "XMath/Symbolic/Eval.h"

#include "Symbolic/Internal/Ir.hpp"

#include "XMath/Arith/BigInt.h"

namespace xm::sym {

namespace {

/// 整次幂的指数幅值上限（能力边界：逐次乘法的次数由指数决定）
constexpr int64_t kMaxPowExponent = 1024;

/// 取有理数的整数值（非整数、幅值超出本版能力 ⇒ XM_UNSUPPORTED）
XmStatus XmI_RationalToInt(const XmRational v, int64_t* out)
{
    if ((v == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    XmStatus st = XmRational_NumDen(v, &num, &den);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int64_t denVal = 0;
    st = XmBigInt_ToI64(den, &denVal);
    XmBigInt_Release(den);
    if (!XM_SUCCEEDED(st)) {
        return XM_UNSUPPORTED;
    }
    if (denVal != 1) {
        return XM_UNSUPPORTED;   /* 非整次幂：结果一般是无理数 */
    }
    int64_t numVal = 0;
    st = XmBigInt_ToI64(num, &numVal);
    XmBigInt_Release(num);
    if (!XM_SUCCEEDED(st)) {
        return XM_UNSUPPORTED;   /* 指数幅值超出本版能力 */
    }
    *out = numVal;
    return XM_OK;
}

/// 有理数的整数次幂（指数可负；底数为零且指数为负 ⇒ 值域外）
XmStatus XmI_PowRational(const XmRational base, int64_t exp, XmRational* out)
{
    if ((base == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((exp > kMaxPowExponent) || (exp < -kMaxPowExponent)) {
        return XM_UNSUPPORTED;   /* 指数幅值超出本版能力（显式边界） */
    }
    if (exp == 0) {
        XmRational one = nullptr;
        const XmStatus st = XmRational_FromInts(1, 1, &one);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        *out = one;
        return XM_OK;
    }
    if (exp < 0) {
        int32_t sign = 0;
        XmStatus st = XmRational_Sign(base, &sign);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        if (sign == 0) {
            return XM_DOMAIN;   /* 0 的负整数次幂：值域外 */
        }
        XmRational positive = nullptr;
        st = XmI_PowRational(base, -exp, &positive);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmRational one = nullptr;
        st = XmRational_FromInts(1, 1, &one);
        if (!XM_SUCCEEDED(st)) {
            XmRational_Release(positive);
            return st;
        }
        XmRational inverse = nullptr;
        st = XmRational_Div(one, positive, &inverse);
        XmRational_Release(one);
        XmRational_Release(positive);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        *out = inverse;
        return XM_OK;
    }
    XmRational acc = nullptr;
    XmStatus st = XmRational_Copy(base, &acc);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t i = 1; i < exp; ++i) {
        XmRational next = nullptr;
        st = XmRational_Mul(acc, base, &next);   /* 逐次乘**底数**（不是自乘） */
        XmRational_Release(acc);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        acc = next;
    }
    *out = acc;
    return XM_OK;
}

} /* namespace */

/// 精确求值（递归；产出一个**新建**的有理数句柄）
/// @note **共享助手**（01 篇 §7 第 2 条）：精确入口与 f64 入口**共用**这一份实现
///   ⇒ 两个入口的覆盖边界**不分叉**（f64 入口只是在其后再接一次
///   `XmRational_ToDouble`）。声明在 `Symbolic/Internal/Ir.hpp`。
XmStatus XmI_EvalExact(const XmSymExprOpaque* node, XmRational* out)
{
    if ((node == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    switch (node->kind) {
        case XmSymKind::Const: {
            XmRational copy = nullptr;
            const XmStatus st = XmRational_Copy(node->value, &copy);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            *out = copy;
            return XM_OK;
        }
        case XmSymKind::Var:
            /* 本版只对**常量子式**求值 ⇒ 变量节点即自由变量（入参内容问题） */
            return XM_BAD_PARAM;
        case XmSymKind::Func:
        case XmSymKind::Call:
            /* 命名函数与通用调用的求值能力**不在本层**（不依赖 L7） */
            return XM_UNSUPPORTED;
        case XmSymKind::Add:
        case XmSymKind::Mul: {
            XmRational acc = nullptr;            XmStatus st = XmI_EvalExact(node->children[0], &acc);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            for (uint32_t i = 1; i < node->childCount; ++i) {
                XmRational next = nullptr;
                st = XmI_EvalExact(node->children[i], &next);
                if (!XM_SUCCEEDED(st)) {
                    XmRational_Release(acc);
                    return st;
                }
                XmRational combined = nullptr;
                if (node->kind == XmSymKind::Add) {
                    st = XmRational_Add(acc, next, &combined);
                } else {
                    st = XmRational_Mul(acc, next, &combined);
                }
                XmRational_Release(acc);
                XmRational_Release(next);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
                acc = combined;
            }
            *out = acc;
            return XM_OK;
        }
        case XmSymKind::Pow: {
            XmRational base = nullptr;
            XmStatus st = XmI_EvalExact(node->children[0], &base);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            int64_t exp = 0;
            st = XmI_RationalToInt(node->value, &exp);
            if (!XM_SUCCEEDED(st)) {
                XmRational_Release(base);
                return st;
            }
            XmRational result = nullptr;
            st = XmI_PowRational(base, exp, &result);
            XmRational_Release(base);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            *out = result;
            return XM_OK;
        }
    }
    return XM_UNSUPPORTED;
}

} /* namespace xm::sym */

XmStatus XmSym_EvaluateRational(const XmSymExpr e, const XmVarBinding* binds, int32_t nbind,
                                 XmRational* out, XmCert* cert)
{
    if ((e == nullptr) || (out == nullptr) || (cert == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (nbind < 0) {
        return XM_BAD_PARAM;
    }
    if ((nbind > 0) && (binds == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 本版**不做变量替换**：常量子式的定义是「不含任何变量节点」⇒ binds 只
     * 被校验形状，不参与求值（见公共头的说明段）。 */
    XmRational value = nullptr;
    const XmStatus st = xm::sym::XmI_EvalExact(e, &value);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *out  = value;
    *cert = XM_CERT_EXACT;
    return XM_OK;
}
