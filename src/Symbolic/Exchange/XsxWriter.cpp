/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XsxWriter.cpp
 *  模块:   symbolic（L2 符号代数对接层） / exchange（XSX 序列化）
 *  职责:   把表达式写成 XSX 文本（两段式：先量长度，再填充）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 两趟实现，不分配临时缓冲**：先一趟**量长度**、再一趟**写文本**
 *      ⇒ 导出路径零堆分配（除节点本身）⇒ 不会因为"缓冲不够"而失败两次，
 *      也不会把失败后的半截文本留给调用方。
 *
 *      **R2 常量恒写 `分子/分母`**：分母为 1 时也写 `n/1`（唯一写法，避免
 *      多种写法并存）；**绝不出现**十进制浮点字面量（06 篇 §6 锚点 18）。
 *
 *      **R3 本函数不写结尾的 '\0'**：与 `XmRational_ToStr` 同款口径 ⇒ 调用方
 *      自行写 `buf[len] = '\0'`。
 *
 *      **R4 失败不写 buf**：除 XM_OVERFLOW（写需求数）外的一切失败路径都不写
 *      `len` 与 `buf`（22 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、arith/rational、symbolic/expr、symbolic/ir、
 *           symbolic/internal（Ir.hpp）
 *  导出:   XmSym_ExportXsx
 *  不变量: ① 导出文本里的常量恒为 `分子/分母`（分母 > 0）；② 同一表达式的
 *          导出文本恒定；③ 失败路径不改写任何出参
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— XSX 序列化）
 *============================================================================*/
#include "XMath/Symbolic/IR.h"

#include "Symbolic/Internal/Ir.hpp"

#include <cstring>

namespace xm::sym {

namespace {

/// 文档前缀 `(xsx 1 ` 的长度
constexpr size_t kXsxPrefixLen = 7u;

/// 常量文本的固定缓冲（分子的幅值限 64 位 ⇒ 文本不超过 41 个字符）
constexpr size_t kConstTextCap = 64u;

/// 常量的 XSX 文本（`分子/分母`）；buf 为空时只报长度
XmStatus XmI_XsxConstText(const XmRational v, char* buf, size_t cap, size_t* len)
{
    if ((v == nullptr) || (len == nullptr)) {
        return XM_BAD_PARAM;
    }
    size_t need = 0;
    XmStatus st = XmRational_ToStr(v, nullptr, 0, &need);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (need >= kConstTextCap) {
        return XM_UNSUPPORTED;   /* 能力边界：文本超出本层固定缓冲（04 篇 §4.3） */
    }
    char text[kConstTextCap];
    size_t got = 0;
    st = XmRational_ToStr(v, text, sizeof(text), &got);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    bool hasSlash = false;
    for (size_t i = 0; i < got; ++i) {
        if (text[i] == '/') {
            hasSlash = true;
            break;
        }
    }
    const size_t total = hasSlash ? got : (got + 2u);
    *len = total;
    if (buf == nullptr) {
        return XM_OK;
    }
    if (cap < total) {
        return XM_OVERFLOW;
    }
    for (size_t i = 0; i < got; ++i) {
        buf[i] = text[i];
    }
    if (!hasSlash) {
        buf[got] = '/';
        buf[got + 1u] = '1';
    }
    return XM_OK;
}

/// 把一段文本追加到缓冲（容量不足 ⇒ XM_OVERFLOW）
XmStatus AppendText(char* buf, size_t cap, size_t* pos, const char* s, size_t n)
{
    if ((buf == nullptr) || (pos == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((*pos > cap) || ((cap - *pos) < n)) {
        return XM_OVERFLOW;
    }
    for (size_t i = 0; i < n; ++i) {
        buf[*pos + i] = s[i];
    }
    *pos += n;
    return XM_OK;
}

/// 32 位非负整数的十进制位数
size_t DigitCount(int32_t v)
{
    uint32_t mag = (v < 0) ? (0u - static_cast<uint32_t>(v)) : static_cast<uint32_t>(v);
    size_t n = 1u;
    while (mag >= 10u) {
        mag /= 10u;
        ++n;
    }
    return n;
}

/// 表达式的 XSX 文本长度
XmStatus XmI_XsxExprLength(const XmSymExprOpaque* node, size_t* len)
{
    if ((node == nullptr) || (len == nullptr)) {
        return XM_BAD_PARAM;
    }
    size_t total = 0;
    switch (node->kind) {
        case XmSymKind::Const: {
            size_t textLen = 0;
            const XmStatus st = XmI_XsxConstText(node->value, nullptr, 0, &textLen);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            total = 7u + textLen + 1u;   /* "(const " + 文本 + ")" */
            break;
        }
        case XmSymKind::Var: {
            total = 5u + std::strlen(node->name) + 1u;   /* "(var " + 名字 + ")" */
            break;
        }
        case XmSymKind::Add:
        case XmSymKind::Mul: {
            const char* head = (node->kind == XmSymKind::Add) ? "(add " : "(mul ";
            total = std::strlen(head);
            for (uint32_t i = 0; i < node->childCount; ++i) {
                size_t childLen = 0;
                const XmStatus st = XmI_XsxExprLength(node->children[i], &childLen);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
                total += childLen + 1u;   /* 元素 + 分隔空格 */
            }
            /* 头尾已含一个空格位与一个收尾括号：`(add e1 e2)` 的长度 = 头 + Σ元素
             * + (n−1) 个分隔空格 + 1 个收尾括号 = 头 + Σ元素 + n（上面的 +1 已计入） */
            break;
        }
        case XmSymKind::Pow: {
            size_t baseLen = 0;
            XmStatus st = XmI_XsxExprLength(node->children[0], &baseLen);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            size_t expLen = 0;
            st = XmI_XsxConstText(node->value, nullptr, 0, &expLen);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            total = 5u + baseLen + 1u + (7u + expLen + 1u) + 1u;
            /* "(pow " + 底数 + " " + "(const 指数)" + ")" */
            break;
        }
        case XmSymKind::Func: {
            total = 6u + DigitCount(node->funcId);   /* "(func " + 函数号 */
            for (uint32_t i = 0; i < node->childCount; ++i) {
                size_t childLen = 0;
                const XmStatus st = XmI_XsxExprLength(node->children[i], &childLen);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
                total += childLen + 1u;
            }
            total += 1u;   /* 收尾 ")" */
            break;
        }
        case XmSymKind::Call: {
            total = 6u + std::strlen(node->name);   /* "(call " + 名字 */
            for (uint32_t i = 0; i < node->childCount; ++i) {
                size_t childLen = 0;
                const XmStatus st = XmI_XsxExprLength(node->children[i], &childLen);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
                total += childLen + 1u;
            }
            total += 1u;   /* 收尾 ")" */
            break;
        }
    }
    *len = total;
    return XM_OK;
}

/// 表达式的 XSX 文本（写入 buf 的 pos 处）
XmStatus XmI_XsxExprWrite(const XmSymExprOpaque* node, char* buf, size_t cap, size_t* pos)
{
    if ((node == nullptr) || (buf == nullptr) || (pos == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmStatus st = XM_OK;
    switch (node->kind) {
        case XmSymKind::Const: {
            st = AppendText(buf, cap, pos, "(const ", 7u);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            size_t textLen = 0;
            st = XmI_XsxConstText(node->value, buf + *pos, cap - *pos, &textLen);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            *pos += textLen;
            st = AppendText(buf, cap, pos, ")", 1u);
            return st;
        }
        case XmSymKind::Var: {
            st = AppendText(buf, cap, pos, "(var ", 5u);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            st = AppendText(buf, cap, pos, node->name, std::strlen(node->name));
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            return AppendText(buf, cap, pos, ")", 1u);
        }
        case XmSymKind::Add:
        case XmSymKind::Mul: {
            const char* head = (node->kind == XmSymKind::Add) ? "(add " : "(mul ";
            st = AppendText(buf, cap, pos, head, std::strlen(head));
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            for (uint32_t i = 0; i < node->childCount; ++i) {
                if (i > 0u) {
                    st = AppendText(buf, cap, pos, " ", 1u);
                    if (!XM_SUCCEEDED(st)) {
                        return st;
                    }
                }
                st = XmI_XsxExprWrite(node->children[i], buf, cap, pos);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
            }
            return AppendText(buf, cap, pos, ")", 1u);
        }
        case XmSymKind::Pow: {
            st = AppendText(buf, cap, pos, "(pow ", 5u);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            st = XmI_XsxExprWrite(node->children[0], buf, cap, pos);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            st = AppendText(buf, cap, pos, " ", 1u);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            size_t expLen = 0;
            st = AppendText(buf, cap, pos, "(const ", 7u);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            st = XmI_XsxConstText(node->value, buf + *pos, cap - *pos, &expLen);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            *pos += expLen;
            st = AppendText(buf, cap, pos, ")", 1u);   /* 收尾 "(const …)" */
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            return AppendText(buf, cap, pos, ")", 1u);   /* 收尾 "(pow …)" */
        }
        case XmSymKind::Func: {
            st = AppendText(buf, cap, pos, "(func ", 6u);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            char digits[12];
            const size_t n = DigitCount(node->funcId);
            uint32_t mag = static_cast<uint32_t>(node->funcId);
            for (size_t i = 0; i < n; ++i) {
                digits[n - 1u - i] = static_cast<char>('0' + static_cast<char>(mag % 10u));
                mag /= 10u;
            }
            st = AppendText(buf, cap, pos, digits, n);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            for (uint32_t i = 0; i < node->childCount; ++i) {
                st = AppendText(buf, cap, pos, " ", 1u);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
                st = XmI_XsxExprWrite(node->children[i], buf, cap, pos);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
            }
            return AppendText(buf, cap, pos, ")", 1u);
        }
        case XmSymKind::Call: {
            st = AppendText(buf, cap, pos, "(call ", 6u);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            st = AppendText(buf, cap, pos, node->name, std::strlen(node->name));
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            for (uint32_t i = 0; i < node->childCount; ++i) {
                st = AppendText(buf, cap, pos, " ", 1u);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
                st = XmI_XsxExprWrite(node->children[i], buf, cap, pos);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
            }
            return AppendText(buf, cap, pos, ")", 1u);
        }
    }
    return XM_UNSUPPORTED;
}

/// 整篇文档的 XSX 文本
XmStatus XmI_XsxWriteDocument(const XmSymExprOpaque* node, char* buf, size_t cap, size_t* pos)
{
    XmStatus st = AppendText(buf, cap, pos, "(xsx 1 ", kXsxPrefixLen);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_XsxExprWrite(node, buf, cap, pos);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return AppendText(buf, cap, pos, ")", 1u);
}

} /* namespace */

} /* namespace xm::sym */

XmStatus XmSym_ExportXsx(const XmSymExpr e, char* buf, size_t cap, size_t* len)
{
    if ((e == nullptr) || (len == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((cap > 0u) && (buf == nullptr)) {
        return XM_BAD_PARAM;
    }
    size_t exprLen = 0;
    XmStatus st = xm::sym::XmI_XsxExprLength(e, &exprLen);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const size_t total = 7u + exprLen + 1u;   /* 前缀 + 表达式 + ")" */
    if (cap == 0u) {
        *len = total;
        return XM_OK;
    }
    if (cap < total) {
        *len = total;
        return XM_OVERFLOW;
    }
    size_t pos = 0;
    st = xm::sym::XmI_XsxWriteDocument(e, buf, cap, &pos);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *len = pos;
    return XM_OK;
}
