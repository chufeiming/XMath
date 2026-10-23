/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   FuncRegistry.cpp
 *  模块:   symbolic（L2 符号代数对接层） / eval（命名函数登记表）
 *  职责:   命名函数的元数表与名字表（后端挂接点）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 元数表是数据不是分支**：命名函数的参数个数固定 ⇒ 用一张**只读
 *      常量表**承载（与能力路由表同款手法：可被测试逐条断言）。
 *
 *      **R2 本版只登记元数，不挂接数值实现**：超越函数的数值实现归 L7（11 篇），
 *      而 **L2 不得依赖 L7**（层号大 = 依赖小；L2 → L7 是向上依赖，与 D-23
 *      对 L5 → L6 那条边的禁止同款）⇒ 本层**不实现**也不**调用**超越函数，
 *      求值路径遇到函数节点恒返回 `XM_UNSUPPORTED`。
 *
 *      **R3 本层不做符号算法**：本文件不含任何化简 / 重写 / 级数 / 积分实现
 *      （06 篇 §6 锚点 25 的硬门禁）；它只是"函数号 → 元数与名字"的查表。
 *------------------------------------------------------------------------------
 *  依赖:   symbolic/internal（Ir.hpp）
 *  导出:   xm::sym::XmI_FuncArity、xm::sym::XmI_FuncName
 *  不变量: 表项与公共枚举 `XmSymFuncId` **逐条对应**（个数、顺序、元数）
 *  线程:   immutable（只读常量表）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— 命名函数登记表）
 *============================================================================*/
#include "Symbolic/Internal/Ir.hpp"

#include "XMath/Symbolic/Expr.h"

namespace xm::sym {

namespace {

/// 命名函数的一行登记：函数号、元数、名字
struct FuncRow {
    int32_t     funcId; ///< 公共枚举 `XmSymFuncId` 的值
    int32_t     arity;  ///< 参数个数（本表的函数皆为一元）
    const char* name;   ///< 函数名（ASCII 静态串；仅供诊断）
};

/// 命名函数登记表（只读常量表；与 `XmSymFuncId` 逐条对应）
const FuncRow kFuncTable[] = {
    {XM_SYM_FUNC_SIN, 1, "sin"},   {XM_SYM_FUNC_COS, 1, "cos"},
    {XM_SYM_FUNC_TAN, 1, "tan"},   {XM_SYM_FUNC_ASIN, 1, "asin"},
    {XM_SYM_FUNC_ACOS, 1, "acos"}, {XM_SYM_FUNC_ATAN, 1, "atan"},
    {XM_SYM_FUNC_SINH, 1, "sinh"}, {XM_SYM_FUNC_COSH, 1, "cosh"},
    {XM_SYM_FUNC_TANH, 1, "tanh"}, {XM_SYM_FUNC_EXP, 1, "exp"},
    {XM_SYM_FUNC_LOG, 1, "log"},   {XM_SYM_FUNC_LOG10, 1, "log10"},
    {XM_SYM_FUNC_SQRT, 1, "sqrt"}, {XM_SYM_FUNC_ABS, 1, "abs"},
};

/// 登记表的长度
constexpr int32_t kFuncCount = static_cast<int32_t>(sizeof(kFuncTable) / sizeof(kFuncTable[0]));

} /* namespace */

int32_t XmI_FuncArity(int32_t func_id)
{
    for (int32_t i = 0; i < kFuncCount; ++i) {
        if (kFuncTable[i].funcId == func_id) {
            return kFuncTable[i].arity;
        }
    }
    return -1;   /* 非法函数号 */
}

const char* XmI_FuncName(int32_t func_id)
{
    for (int32_t i = 0; i < kFuncCount; ++i) {
        if (kFuncTable[i].funcId == func_id) {
            return kFuncTable[i].name;
        }
    }
    return "";
}

} /* namespace xm::sym */
