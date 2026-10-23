/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Ir.cpp
 *  模块:   symbolic（L2 符号代数对接层） / internal（私有 IR 的实现）
 *  职责:   IR 节点的申请、释放、引用计数、结构哈希与结构相等
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 内存只走 Core 的分配原语**：节点、孩子数组、名字副本一律经
 *      `XmMem_Alloc` 申请、`XmMem_Free` 归还 ⇒ 分配失败可报告为 XM_OOM
 *      （25 篇 §3），且宿主可注入自己的内存池。
 *
 *      **R2 引用计数用 `std::atomic_ref` 原子访问**：引用计数是 POD 节点里的
 *      一个 `uint32_t` ⇒ 无需把节点变成非 POD、无需静态全局哨兵（C++20）。
 *
 *      **R3 释放路径是迭代的**：用节点自带的 `workNext` 串成显式工作栈 ⇒
 *      深树（`Pow` / `Func` 任意嵌套）不会爆栈，也不额外分配内存。
 *
 *      **R4 结构相等走精确有理值比较**：常量的相等用 `XmRational_Cmp`（精确
 *      整数域）判定，不用浮点、不用文本 ⇒ 「1/3 == 1/3」是逐位可证的。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、arith/rational、symbolic/expr、
 *           symbolic/internal（Ir.hpp）
 *  导出:   xm::sym 的内部助手（见 Ir.hpp）
 *  不变量: ① 节点内容不可变；② 归零的节点必被释放且其孩子引用被归还；
 *          ③ 失败路径不产出半成品节点
 *  线程:   reentrant（节点不可变；引用计数为原子操作）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— 私有 IR 实现）
 *============================================================================*/
#include "Symbolic/Internal/Ir.hpp"

#include "XMath/Symbolic/Expr.h"

#include <cstring>

namespace xm::sym {

namespace {

/// FNV-1a 的初始偏移基
constexpr uint32_t kFnvOffset = 2166136261u;

/// FNV-1a 的素数
constexpr uint32_t kFnvPrime = 16777619u;

/// 有理数文本的固定缓冲（分子的幅值限 64 位 ⇒ 文本不超过 41 个字符）
constexpr size_t kRationalTextCap = 64u;

/// 把一个字节混入哈希
uint32_t MixByte(uint32_t h, uint8_t b)
{
    h ^= static_cast<uint32_t>(b);
    h *= kFnvPrime;
    return h;
}

/// 把一个 32 位量混入哈希
uint32_t MixU32(uint32_t h, uint32_t v)
{
    h = MixByte(h, static_cast<uint8_t>(v & 0xFFu));
    h = MixByte(h, static_cast<uint8_t>((v >> 8) & 0xFFu));
    h = MixByte(h, static_cast<uint8_t>((v >> 16) & 0xFFu));
    h = MixByte(h, static_cast<uint8_t>((v >> 24) & 0xFFu));
    return h;
}

/// 字符串的哈希（逐字节）
uint32_t HashText(const char* s)
{
    uint32_t h = kFnvOffset;
    if (s == nullptr) {
        return h;
    }
    for (size_t i = 0; s[i] != '\0'; ++i) {
        h = MixByte(h, static_cast<uint8_t>(s[i]));
    }
    return h;
}

/// 有理数的哈希（用其规范十进制文本；分母为 1 时文本是分子本身）
uint32_t HashRational(const XmRational v)
{
    if (v == nullptr) {
        return kFnvOffset;
    }
    size_t need = 0;
    if (!XM_SUCCEEDED(XmRational_ToStr(v, nullptr, 0, &need))) {
        return kFnvOffset;
    }
    if (need >= kRationalTextCap) {
        return kFnvOffset;   /* 能力边界之外：退化为常量种（04 篇 §4.3 纪律 6） */
    }
    char text[kRationalTextCap];
    size_t got = 0;
    if (!XM_SUCCEEDED(XmRational_ToStr(v, text, sizeof(text), &got))) {
        return kFnvOffset;
    }
    uint32_t h = kFnvOffset;
    for (size_t i = 0; i < got; ++i) {
        h = MixByte(h, static_cast<uint8_t>(text[i]));
    }
    return h;
}

} /* namespace */

XmStatus XmI_NodeAlloc(XmSymKind kind, XmSymExprOpaque** out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(sizeof(XmSymExprOpaque), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmSymExprOpaque* node = static_cast<XmSymExprOpaque*>(raw);
    node->kind       = kind;
    node->funcId     = -1;
    node->refcnt     = 1u;
    node->childCount = 0u;
    node->value      = nullptr;
    node->children   = nullptr;
    node->name       = nullptr;
    node->workNext   = nullptr;
    *out = node;
    return XM_OK;
}

XmStatus XmI_NodeSetValue(XmSymExprOpaque* node, const XmRational value)
{
    if ((node == nullptr) || (value == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmRational copy = nullptr;
    const XmStatus st = XmRational_Copy(value, &copy);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    node->value = copy;
    return XM_OK;
}

XmStatus XmI_NodeSetName(XmSymExprOpaque* node, const char* name)
{
    if ((node == nullptr) || (name == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!XmI_IsValidIdent(name)) {
        return XM_BAD_PARAM;
    }
    const size_t n = std::strlen(name);
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(n + 1u, &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    char* copy = static_cast<char*>(raw);
    std::memcpy(copy, name, n + 1u);
    node->name = copy;
    return XM_OK;
}

XmStatus XmI_NodeAdoptChildren(XmSymExprOpaque* node, const XmSymExpr* kids, int32_t n)
{
    if ((node == nullptr) || (kids == nullptr) || (n < 0)) {
        return XM_BAD_PARAM;
    }
    if (n == 0) {
        return XM_OK;
    }
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(static_cast<size_t>(n) * sizeof(XmSymExprOpaque*), &raw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmSymExprOpaque** slot = static_cast<XmSymExprOpaque**>(raw);
    for (int32_t i = 0; i < n; ++i) {
        if (kids[i] == nullptr) {
            XmMem_Free(slot);
            return XM_BAD_PARAM;
        }
    }
    for (int32_t i = 0; i < n; ++i) {
        XmI_NodeRetain(kids[i]);
        slot[i] = kids[i];
    }
    node->children   = slot;
    node->childCount = static_cast<uint32_t>(n);
    return XM_OK;
}

void XmI_NodeRetain(XmSymExprOpaque* node)
{
    if (node == nullptr) {
        return;
    }
    std::atomic_ref<uint32_t> ref(node->refcnt);
    ref.fetch_add(1u, std::memory_order_relaxed);
}

void XmI_NodeRelease(XmSymExprOpaque* node)
{
    if (node == nullptr) {
        return;
    }
    std::atomic_ref<uint32_t> ref(node->refcnt);
    if (ref.fetch_sub(1u, std::memory_order_acq_rel) != 1u) {
        return;   /* 还有别的持有者：子树仍有效 */
    }

    /* 归零 ⇒ 迭代释放整棵子树（显式工作栈，不递归 ⇒ 深树不爆栈） */
    XmSymExprOpaque* work = node;
    while (work != nullptr) {
        XmSymExprOpaque* cur = work;
        work = cur->workNext;

        for (uint32_t i = 0; i < cur->childCount; ++i) {
            XmSymExprOpaque* child = cur->children[i];
            std::atomic_ref<uint32_t> cref(child->refcnt);
            if (cref.fetch_sub(1u, std::memory_order_acq_rel) == 1u) {
                child->workNext = work;
                work = child;
            }
        }

        if (cur->value != nullptr) {
            XmRational_Release(cur->value);
            cur->value = nullptr;
        }
        if (cur->name != nullptr) {
            XmMem_Free(cur->name);
            cur->name = nullptr;
        }
        if (cur->children != nullptr) {
            XmMem_Free(cur->children);
            cur->children = nullptr;
        }
        XmMem_Free(cur);
    }
}

uint32_t XmI_NodeHash(const XmSymExprOpaque* node)
{
    if (node == nullptr) {
        return kFnvOffset;
    }
    uint32_t h = kFnvOffset;
    h = MixByte(h, static_cast<uint8_t>(node->kind));
    h = MixU32(h, static_cast<uint32_t>(node->funcId));
    h = MixU32(h, node->childCount);
    if (node->value != nullptr) {
        h = MixU32(h, HashRational(node->value));
    }
    if (node->name != nullptr) {
        h = MixU32(h, HashText(node->name));
    }
    for (uint32_t i = 0; i < node->childCount; ++i) {
        h = MixU32(h, XmI_NodeHash(node->children[i]));
    }
    return h;
}

int32_t XmI_StructuralEqual(const XmSymExprOpaque* a, const XmSymExprOpaque* b)
{
    if (a == b) {
        return 1;
    }
    if ((a == nullptr) || (b == nullptr)) {
        return 0;
    }
    if (a->kind != b->kind) {
        return 0;
    }
    if (a->funcId != b->funcId) {
        return 0;
    }
    if (a->childCount != b->childCount) {
        return 0;
    }
    if ((a->value != nullptr) || (b->value != nullptr)) {
        if ((a->value == nullptr) || (b->value == nullptr)) {
            return 0;
        }
        int32_t sign = 0;
        if (!XM_SUCCEEDED(XmRational_Cmp(a->value, b->value, &sign))) {
            return 0;
        }
        if (sign != 0) {
            return 0;
        }
    }
    if ((a->name != nullptr) || (b->name != nullptr)) {
        if ((a->name == nullptr) || (b->name == nullptr)) {
            return 0;
        }
        if (std::strcmp(a->name, b->name) != 0) {
            return 0;
        }
    }
    for (uint32_t i = 0; i < a->childCount; ++i) {
        if (XmI_StructuralEqual(a->children[i], b->children[i]) == 0) {
            return 0;
        }
    }
    return 1;
}

uint32_t XmI_NodeDepth(const XmSymExprOpaque* node)
{
    if (node == nullptr) {
        return 0u;
    }
    uint32_t best = 1u;
    for (uint32_t i = 0; i < node->childCount; ++i) {
        const uint32_t d = XmI_NodeDepth(node->children[i]);
        if (d > best) {
            best = d;
        }
    }
    return best;
}

uint32_t XmI_NodeChildCount(const XmSymExprOpaque* node)
{
    if (node == nullptr) {
        return 0u;
    }
    return node->childCount;
}

bool XmI_IsValidIdent(const char* name)
{
    if (name == nullptr) {
        return false;
    }
    const char c0 = name[0];
    if (c0 == '\0') {
        return false;
    }
    const bool headOk = ((c0 >= 'A') && (c0 <= 'Z')) || ((c0 >= 'a') && (c0 <= 'z')) ||
                        (c0 == '_');
    if (!headOk) {
        return false;
    }
    for (size_t i = 1; name[i] != '\0'; ++i) {
        const char c = name[i];
        const bool ok = ((c >= 'A') && (c <= 'Z')) || ((c >= 'a') && (c <= 'z')) ||
                        ((c >= '0') && (c <= '9')) || (c == '_');
        if (!ok) {
            return false;
        }
    }
    return true;
}

} /* namespace xm::sym */
