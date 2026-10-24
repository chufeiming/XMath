/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XsxReader.cpp
 *  模块:   symbolic（L2 符号代数对接层） / exchange（XSX 反序列化）
 *  职责:   XSX 文本的解析（含版本与语法校验）与不可变树的重建
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 解析器不容忍任何歧义**：主版本 ≠ 1、未知节点种类、括号不配对、
 *      非法有理数写法、非法变量名、`add` / `mul` 孩子不足 2 —— 一律
 *      `XM_BAD_PARAM`。**宁可报错不可误读**（交换格式的首要原则：误解析会
 *      产生静默错误）。
 *
 *      **R2 空白不承载语义**：空格 / 换行 / 缩进一律跳过 ⇒ 同一份文档的两种
 *      排版解析出**同一棵树**。
 *
 *      **R3 失败不留半成品**：任一环节失败 ⇒ 已建节点全部释放，出参保持调用方
 *      原值不变（22 篇 §3.1）。
 *
 *      **R4 零标准库动态容器**：临时的孩子数组经 Core 的分配原语增长（与 L9 的
 *      图同款纪律）⇒ 分配失败可报告为 XM_OOM，而不是进程终止。
 *
 *      **R5 adopt 是「接管」：创建者必须归还自己那一份引用**：`XmI_NodeAdoptChildren`
 *      对每个孩子 +1（那是**父节点**那一份，Ir.hpp 不变量 ③）⇒ 解析器作为
 *      **创建者**持有的那一份（`XmI_NodeAlloc` 时置 1）**必须自己归还**，否则
 *      每个孩子都多留一份引用 ⇒ 子树的引用计数永远归不了零 ⇒ 泄漏（**树照常
 *      可用、结果照常正确 ⇒ 普通构建下完全隐形**）。同理 `XmI_KidListReset` 只
 *      释放**孩子数组**，**不**释放节点本身 ⇒ 成功路径必须走
 *      `XmI_KidListReleaseAll`（释放列表里全部节点再清数组）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/mem、arith/rational、symbolic/expr、symbolic/ir、
 *           symbolic/internal（Ir.hpp）
 *  导出:   XmSym_ImportXsx
 *  不变量: ① 解析成功 ⇒ 树的结构与文本一一对应；② 失败 ⇒ 无任何节点残留；
 *          ③ 解析成功 ⇒ 解析器归还了自己持有的每个孩子的那一份引用
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— XSX 反序列化）
 *      2026-10-24  rev2  **修引用计数失衡**（ASan address 构型实测泄漏）：
 *                         四个 adopt 点（`ParseNary` / `ParseFuncNode` /
 *                         `ParseCallNode` / `ParsePowNode`）在 adopt 成功后
 *                         **没有归还创建者自己那一份引用** ⇒ 每个孩子多留一份
 *                         ⇒ 子树永不归零（R5）
 *============================================================================*/
#include "XMath/Symbolic/IR.h"

#include "Symbolic/Internal/Ir.hpp"

#include <cstring>

namespace xm::sym {

namespace {

/// 解析器状态（文本 + 长度 + 游标）
struct XmI_Parser {
    const char* text;
    size_t      len;
    size_t      pos;
};

/// 临时的孩子数组（经 Core 分配原语增长；不用标准库动态容器）
struct XmI_KidList {
    XmSymExprOpaque** items;  ///< 孩子数组
    int32_t           count;  ///< 已用元素数
    int32_t           cap;    ///< 容量
};

/// 初始化一个空的孩子数组
void XmI_KidListInit(XmI_KidList& list)
{
    list.items = nullptr;
    list.count = 0;
    list.cap   = 0;
}

/// 释放孩子数组（**不**释放节点本身）
void XmI_KidListReset(XmI_KidList& list)
{
    if (list.items != nullptr) {
        XmMem_Free(list.items);
    }
    XmI_KidListInit(list);
}

/// 追加一个孩子（容量不足时增长）
XmStatus XmI_KidListPush(XmI_KidList& list, XmSymExprOpaque* kid)
{
    if (list.count == list.cap) {
        if (list.cap > (INT32_MAX / 2)) {
            return XM_OOM;
        }
        const int32_t newCap = (list.cap == 0) ? 4 : (list.cap * 2);
        void* raw = nullptr;
        const XmStatus st = XmMem_Realloc(list.items,
                                          static_cast<size_t>(newCap) * sizeof(XmSymExprOpaque*),
                                          &raw);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        list.items = static_cast<XmSymExprOpaque**>(raw);
        list.cap   = newCap;
    }
    list.items[list.count] = kid;
    ++list.count;
    return XM_OK;
}

/// 释放孩子列表里的全部节点（失败清理用）
void XmI_KidListReleaseAll(XmI_KidList& list)
{
    for (int32_t i = 0; i < list.count; ++i) {
        XmI_NodeRelease(list.items[i]);
    }
    XmI_KidListReset(list);
}

/// 跳过空白（空格 / 制表 / 换行 / 回车）
void XmI_SkipWs(XmI_Parser& p)
{
    while (p.pos < p.len) {
        const char c = p.text[p.pos];
        if ((c == ' ') || (c == '\t') || (c == '\n') || (c == '\r')) {
            ++p.pos;
            continue;
        }
        break;
    }
}

/// 取一个字符（跳过空白；不匹配则不动游标）
bool XmI_TakeChar(XmI_Parser& p, char c)
{
    XmI_SkipWs(p);
    if ((p.pos < p.len) && (p.text[p.pos] == c)) {
        ++p.pos;
        return true;
    }
    return false;
}

/// 读一个 ASCII 标识符（首字符非数字）
bool XmI_ReadIdent(XmI_Parser& p, char* buf, size_t cap, size_t* outLen)
{
    XmI_SkipWs(p);
    if (p.pos >= p.len) {
        return false;
    }
    const char c0 = p.text[p.pos];
    const bool headOk = ((c0 >= 'A') && (c0 <= 'Z')) || ((c0 >= 'a') && (c0 <= 'z')) ||
                        (c0 == '_');
    if (!headOk) {
        return false;
    }
    size_t n = 0;
    while (p.pos < p.len) {
        const char c = p.text[p.pos];
        const bool ok = ((c >= 'A') && (c <= 'Z')) || ((c >= 'a') && (c <= 'z')) ||
                        ((c >= '0') && (c <= '9')) || (c == '_');
        if (!ok) {
            break;
        }
        ++p.pos;
        ++n;
    }
    if ((n + 1u) > cap) {
        return false;
    }
    for (size_t i = 0; i < n; ++i) {
        buf[i] = p.text[p.pos - n + i];
    }
    buf[n] = '\0';
    if (outLen != nullptr) {
        *outLen = n;
    }
    return true;
}

/// 读一个十进制整数（可带负号；溢出即失败）
bool XmI_ReadInt(XmI_Parser& p, int64_t* out)
{
    XmI_SkipWs(p);
    bool neg = false;
    if ((p.pos < p.len) && (p.text[p.pos] == '-')) {
        neg = true;
        ++p.pos;
    }
    if (p.pos >= p.len) {
        return false;
    }
    if ((p.text[p.pos] < '0') || (p.text[p.pos] > '9')) {
        return false;
    }
    uint64_t mag = 0;
    while ((p.pos < p.len) && (p.text[p.pos] >= '0') && (p.text[p.pos] <= '9')) {
        const uint64_t digit = static_cast<uint64_t>(p.text[p.pos] - '0');
        if (mag > ((UINT64_MAX - digit) / 10u)) {
            return false;   /* 溢出 */
        }
        mag = (mag * 10u) + digit;
        ++p.pos;
    }
    if (neg) {
        if (mag > 9223372036854775808ull) {
            return false;
        }
        if (mag == 9223372036854775808ull) {
            *out = INT64_MIN;
            return true;
        }
        *out = -static_cast<int64_t>(mag);
        return true;
    }
    if (mag > 9223372036854775807ull) {
        return false;
    }
    *out = static_cast<int64_t>(mag);
    return true;
}

/// 解析一个有理数的字面量（`分子/分母`；分母必须 > 0）
XmStatus XmI_ReadRational(XmI_Parser& p, XmRational* out)
{
    int64_t num = 0;
    if (!XmI_ReadInt(p, &num)) {
        return XM_BAD_PARAM;
    }
    if (!XmI_TakeChar(p, '/')) {
        return XM_BAD_PARAM;
    }
    int64_t den = 0;
    if (!XmI_ReadInt(p, &den)) {
        return XM_BAD_PARAM;
    }
    if (den <= 0) {
        return XM_BAD_PARAM;   /* 分母必须为正 */
    }
    const XmStatus st = XmRational_FromInts(num, den, out);
    return st;
}

/// 解析常量节点（`(const 分子/分母)` 的后半段）
XmStatus XmI_ParseConstNode(XmI_Parser& p, XmSymExprOpaque** out)
{
    XmRational value = nullptr;
    XmStatus st = XmI_ReadRational(p, &value);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (!XmI_TakeChar(p, ')')) {
        XmRational_Release(value);
        return XM_BAD_PARAM;
    }
    XmSymExprOpaque* node = nullptr;
    st = XmI_NodeAlloc(XmSymKind::Const, &node);
    if (!XM_SUCCEEDED(st)) {
        XmRational_Release(value);
        return st;
    }
    node->value = value;   /* 所有权转移给节点（值是新建的既约分数） */
    *out = node;
    return XM_OK;
}

/// 解析变量节点（`(var 名字)` 的后半段）
XmStatus XmI_ParseVarNode(XmI_Parser& p, XmSymExprOpaque** out)
{
    char name[128];
    size_t nameLen = 0;
    if (!XmI_ReadIdent(p, name, sizeof(name), &nameLen)) {
        return XM_BAD_PARAM;
    }
    if (!XmI_TakeChar(p, ')')) {
        return XM_BAD_PARAM;
    }
    XmSymExprOpaque* node = nullptr;
    XmStatus st = XmI_NodeAlloc(XmSymKind::Var, &node);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmI_NodeSetName(node, name);
    if (!XM_SUCCEEDED(st)) {
        XmI_NodeRelease(node);
        return st;
    }
    *out = node;
    return XM_OK;
}

/// 解析表达式（递归下降）
XmStatus XmI_ParseExpr(XmI_Parser& p, XmSymExprOpaque** out);

/// 解析 n 元节点的孩子列表（直到 ')' 为止）
XmStatus XmI_ParseArgs(XmI_Parser& p, XmI_KidList& list)
{
    while (true) {
        XmI_SkipWs(p);
        if (p.pos >= p.len) {
            return XM_BAD_PARAM;   /* 括号不配对 */
        }
        if (p.text[p.pos] == ')') {
            ++p.pos;
            return XM_OK;
        }
        XmSymExprOpaque* kid = nullptr;
        XmStatus st = XmI_ParseExpr(p, &kid);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        st = XmI_KidListPush(list, kid);
        if (!XM_SUCCEEDED(st)) {
            XmI_NodeRelease(kid);
            return st;
        }
    }
}

/// 解析 n 元加法 / 乘法节点（孩子数不得少于 2）
XmStatus XmI_ParseNary(XmI_Parser& p, XmSymKind kind, XmSymExprOpaque** out)
{
    XmI_KidList list;
    XmI_KidListInit(list);
    XmStatus st = XmI_ParseArgs(p, list);
    if (!XM_SUCCEEDED(st)) {
        XmI_KidListReleaseAll(list);
        return st;
    }
    if (list.count < 2) {
        XmI_KidListReleaseAll(list);
        return XM_BAD_PARAM;
    }
    XmSymExprOpaque* node = nullptr;
    st = XmI_NodeAlloc(kind, &node);
    if (!XM_SUCCEEDED(st)) {
        XmI_KidListReleaseAll(list);
        return st;
    }
    st = XmI_NodeAdoptChildren(node, list.items, list.count);
    if (!XM_SUCCEEDED(st)) {
        XmI_NodeRelease(node);
        XmI_KidListReleaseAll(list);
        return st;
    }
    /* adopt 是「**接管**」：每个孩子 +1（父节点那一份）⇒ 解析器自己那一份
     * **必须在此归还**，否则每个孩子都多留一份引用 ⇒ 子树永远归零不了
     * （Ir.hpp 不变量 ③「父节点持有每个孩子的一份引用」）。 */
    XmI_KidListReleaseAll(list);
    *out = node;
    return XM_OK;
}

/// 解析幂节点（`(pow 底数 (const 指数))` 的后半段）
XmStatus XmI_ParsePowNode(XmI_Parser& p, XmSymExprOpaque** out)
{
    XmSymExprOpaque* base = nullptr;
    XmStatus st = XmI_ParseExpr(p, &base);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmSymExprOpaque* exponent = nullptr;
    st = XmI_ParseExpr(p, &exponent);
    if (!XM_SUCCEEDED(st)) {
        XmI_NodeRelease(base);
        return st;
    }
    if (exponent->kind != XmSymKind::Const) {
        XmI_NodeRelease(base);
        XmI_NodeRelease(exponent);
        return XM_BAD_PARAM;   /* 指数必须是常量节点 */
    }
    if (!XmI_TakeChar(p, ')')) {
        XmI_NodeRelease(base);
        XmI_NodeRelease(exponent);
        return XM_BAD_PARAM;
    }
    XmSymExprOpaque* node = nullptr;
    st = XmI_NodeAlloc(XmSymKind::Pow, &node);
    if (!XM_SUCCEEDED(st)) {
        XmI_NodeRelease(base);
        XmI_NodeRelease(exponent);
        return st;
    }
    node->value = exponent->value;   /* 所有权转移 */
    exponent->value = nullptr;
    const XmSymExpr baseSlot = base;
    st = XmI_NodeAdoptChildren(node, &baseSlot, 1);
    if (!XM_SUCCEEDED(st)) {
        XmI_NodeRelease(node);
        XmI_NodeRelease(base);
        XmI_NodeRelease(exponent);
        return st;
    }
    /* adopt 之后归还解析器自己那一份引用（Ir.hpp 不变量 ③；理由同上）。
     * ⚠ `base` 的引用在 adopt 前是 1（解析器持有）⇒ 归还是 −1 而不是释放子树
     *   ——父节点自己那一份由父节点在释放时归还。 */
    XmI_NodeRelease(base);
    XmI_NodeRelease(exponent);
    *out = node;
    return XM_OK;
}

/// 解析命名函数节点（`(func 函数号 实参...)` 的后半段）
XmStatus XmI_ParseFuncNode(XmI_Parser& p, XmSymExprOpaque** out)
{
    int64_t funcId = 0;
    if (!XmI_ReadInt(p, &funcId)) {
        return XM_BAD_PARAM;
    }
    if ((funcId < 0) || (funcId > 2147483647LL)) {
        return XM_BAD_PARAM;
    }
    const int32_t arity = XmI_FuncArity(static_cast<int32_t>(funcId));
    if (arity < 0) {
        return XM_BAD_PARAM;   /* 未知函数号 */
    }
    XmI_KidList list;
    XmI_KidListInit(list);
    XmStatus st = XmI_ParseArgs(p, list);
    if (!XM_SUCCEEDED(st)) {
        XmI_KidListReleaseAll(list);
        return st;
    }
    if (list.count != arity) {
        XmI_KidListReleaseAll(list);
        return XM_BAD_PARAM;   /* 元数不符 */
    }
    XmSymExprOpaque* node = nullptr;
    st = XmI_NodeAlloc(XmSymKind::Func, &node);
    if (!XM_SUCCEEDED(st)) {
        XmI_KidListReleaseAll(list);
        return st;
    }
    node->funcId = static_cast<int32_t>(funcId);
    st = XmI_NodeAdoptChildren(node, list.items, list.count);
    if (!XM_SUCCEEDED(st)) {
        XmI_NodeRelease(node);
        XmI_KidListReleaseAll(list);
        return st;
    }
    /* adopt 之后归还解析器自己那一份引用（Ir.hpp 不变量 ③；理由同上） */
    XmI_KidListReleaseAll(list);
    *out = node;
    return XM_OK;
}

/// 解析通用调用节点（`(call 名字 实参...)` 的后半段）
XmStatus XmI_ParseCallNode(XmI_Parser& p, XmSymExprOpaque** out)
{
    char name[128];
    size_t nameLen = 0;
    if (!XmI_ReadIdent(p, name, sizeof(name), &nameLen)) {
        return XM_BAD_PARAM;
    }
    XmI_KidList list;
    XmI_KidListInit(list);
    XmStatus st = XmI_ParseArgs(p, list);
    if (!XM_SUCCEEDED(st)) {
        XmI_KidListReleaseAll(list);
        return st;
    }
    XmSymExprOpaque* node = nullptr;
    st = XmI_NodeAlloc(XmSymKind::Call, &node);
    if (!XM_SUCCEEDED(st)) {
        XmI_KidListReleaseAll(list);
        return st;
    }
    st = XmI_NodeSetName(node, name);
    if (!XM_SUCCEEDED(st)) {
        XmI_NodeRelease(node);
        XmI_KidListReleaseAll(list);
        return st;
    }
    st = XmI_NodeAdoptChildren(node, list.items, list.count);
    if (!XM_SUCCEEDED(st)) {
        XmI_NodeRelease(node);
        XmI_KidListReleaseAll(list);
        return st;
    }
    /* adopt 之后归还解析器自己那一份引用（Ir.hpp 不变量 ③；理由同上） */
    XmI_KidListReleaseAll(list);
    *out = node;
    return XM_OK;
}

/// 解析一个表达式节点
XmStatus XmI_ParseExpr(XmI_Parser& p, XmSymExprOpaque** out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (!XmI_TakeChar(p, '(')) {
        return XM_BAD_PARAM;
    }
    char kind[16];
    size_t kindLen = 0;
    if (!XmI_ReadIdent(p, kind, sizeof(kind), &kindLen)) {
        return XM_BAD_PARAM;
    }
    if (std::strcmp(kind, "const") == 0) {
        return XmI_ParseConstNode(p, out);
    }
    if (std::strcmp(kind, "var") == 0) {
        return XmI_ParseVarNode(p, out);
    }
    if (std::strcmp(kind, "add") == 0) {
        return XmI_ParseNary(p, XmSymKind::Add, out);
    }
    if (std::strcmp(kind, "mul") == 0) {
        return XmI_ParseNary(p, XmSymKind::Mul, out);
    }
    if (std::strcmp(kind, "pow") == 0) {
        return XmI_ParsePowNode(p, out);
    }
    if (std::strcmp(kind, "func") == 0) {
        return XmI_ParseFuncNode(p, out);
    }
    if (std::strcmp(kind, "call") == 0) {
        return XmI_ParseCallNode(p, out);
    }
    return XM_BAD_PARAM;   /* 未知节点种类 */
}

/// 解析可选的 binds 段（**校验但不保留**：绑定是求值上下文，不属表达式）
XmStatus XmI_ParseBinds(XmI_Parser& p)
{
    if (!XmI_TakeChar(p, '(')) {
        return XM_BAD_PARAM;
    }
    char head[16];
    size_t headLen = 0;
    if (!XmI_ReadIdent(p, head, sizeof(head), &headLen)) {
        return XM_BAD_PARAM;
    }
    if (std::strcmp(head, "binds") != 0) {
        return XM_BAD_PARAM;
    }
    while (true) {
        XmI_SkipWs(p);
        if (p.pos >= p.len) {
            return XM_BAD_PARAM;
        }
        if (p.text[p.pos] == ')') {
            ++p.pos;
            return XM_OK;
        }
        char name[128];
        size_t nameLen = 0;
        if (!XmI_ReadIdent(p, name, sizeof(name), &nameLen)) {
            return XM_BAD_PARAM;
        }
        if (!XmI_TakeChar(p, '=')) {
            return XM_BAD_PARAM;
        }
        XmRational value = nullptr;
        const XmStatus st = XmI_ReadRational(p, &value);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmRational_Release(value);   /* 校验通过即丢弃（本版不保留绑定） */
    }
}

/// 解析整篇文档
XmStatus XmI_ParseDocument(const char* text, size_t len, XmSymExprOpaque** out)
{
    XmI_Parser p;
    p.text = text;
    p.len  = len;
    p.pos  = 0;

    if (!XmI_TakeChar(p, '(')) {
        return XM_BAD_PARAM;
    }
    char head[16];
    size_t headLen = 0;
    if (!XmI_ReadIdent(p, head, sizeof(head), &headLen)) {
        return XM_BAD_PARAM;
    }
    if (std::strcmp(head, "xsx") != 0) {
        return XM_BAD_PARAM;
    }
    int64_t version = 0;
    if (!XmI_ReadInt(p, &version)) {
        return XM_BAD_PARAM;
    }
    if (version != 1) {
        return XM_BAD_PARAM;   /* 主版本 ≠ 1：不得猜测兼容 */
    }
    XmSymExprOpaque* root = nullptr;
    XmStatus st = XmI_ParseExpr(p, &root);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_SkipWs(p);
    if ((p.pos < p.len) && (p.text[p.pos] == '(')) {
        st = XmI_ParseBinds(p);
        if (!XM_SUCCEEDED(st)) {
            XmI_NodeRelease(root);
            return st;
        }
    }
    if (!XmI_TakeChar(p, ')')) {
        XmI_NodeRelease(root);
        return XM_BAD_PARAM;
    }
    XmI_SkipWs(p);
    if (p.pos != p.len) {
        XmI_NodeRelease(root);
        return XM_BAD_PARAM;   /* 尾部有多余内容 */
    }
    *out = root;
    return XM_OK;
}

} /* namespace */

} /* namespace xm::sym */

XmStatus XmSym_ImportXsx(const char* text, size_t len, XmSymExpr* out)
{
    if ((text == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmSymExprOpaque* root = nullptr;
    const XmStatus st = xm::sym::XmI_ParseDocument(text, len, &root);
    if (!XM_SUCCEEDED(st)) {
        return st;   /* 失败：已建节点全部释放，出参保持调用方原值 */
    }
    *out = root;
    return XM_OK;
}
